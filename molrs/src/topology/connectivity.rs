//! Kier-Hall 系: 分子連結度 χ、形状指数 κ、Hall-Kier α。

use super::mol::{outer_electrons, TopoGraph};
use super::{data, Out};

const MAX_CHI: usize = 7;

/// 連結部分グラフの型 (Kier-Hall の分類)。
#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Path = 0,
    Cluster = 1,
    PathCluster = 2,
    Chain = 3,
}

/// 型・辺数ごとの部分グラフ数と Σ Π δ^(-1/2)。
#[derive(Default)]
struct ChiSums {
    count: [[f64; MAX_CHI + 1]; 4],
    d: [[f64; MAX_CHI + 1]; 4],
    dv: [[f64; MAX_CHI + 1]; 4],
}

/// 辺数 1..=7 の連結部分グラフ (辺集合) を重複なく列挙する。
/// 線グラフ上の ESU アルゴリズム。
fn enumerate_subgraphs(g: &TopoGraph, visit: &mut impl FnMut(&[usize])) {
    let m = g.m();
    let nb: Vec<Vec<usize>> = g
        .bonds
        .iter()
        .enumerate()
        .map(|(i, b)| {
            g.adj[b.a]
                .iter()
                .chain(&g.adj[b.b])
                .map(|&(_, e)| e)
                .filter(|&e| e != i)
                .collect()
        })
        .collect();
    // blocked[e]: 部分グラフに含まれる、隣接する、または根より小さい辺
    let mut blocked = vec![false; m];
    fn extend(
        nb: &[Vec<usize>],
        sub: &mut Vec<usize>,
        mut ext: Vec<usize>,
        blocked: &mut [bool],
        visit: &mut impl FnMut(&[usize]),
    ) {
        visit(sub);
        if sub.len() == MAX_CHI {
            return;
        }
        while let Some(w) = ext.pop() {
            let mut next = ext.clone();
            let from = next.len();
            for &u in &nb[w] {
                if !blocked[u] {
                    blocked[u] = true;
                    next.push(u);
                }
            }
            let added = next[from..].to_vec();
            sub.push(w);
            extend(nb, sub, next, blocked, visit);
            sub.pop();
            for u in added {
                blocked[u] = false;
            }
        }
    }
    for root in 0..m {
        blocked[root] = true; // 以後の根からは除外されたまま残る
        let mut ext = Vec::new();
        for &u in &nb[root] {
            if !blocked[u] {
                blocked[u] = true;
                ext.push(u);
            }
        }
        let added = ext.clone();
        extend(&nb, &mut vec![root], ext, &mut blocked, visit);
        for u in added {
            blocked[u] = false;
        }
    }
}

fn chi_sums(g: &TopoGraph, d: &[f64], dv: &[f64]) -> ChiSums {
    let mut sums = ChiSums::default();
    let mut atoms: Vec<(usize, u8)> = Vec::with_capacity(MAX_CHI + 1);
    enumerate_subgraphs(g, &mut |edges| {
        atoms.clear();
        for &e in edges {
            for a in [g.bonds[e].a, g.bonds[e].b] {
                match atoms.iter_mut().find(|(x, _)| *x == a) {
                    Some((_, k)) => *k += 1,
                    None => atoms.push((a, 1)),
                }
            }
        }
        let shape = if atoms.len() <= edges.len() {
            Shape::Chain
        } else if atoms.iter().all(|&(_, k)| k <= 2) {
            Shape::Path
        } else if atoms.iter().any(|&(_, k)| k == 2) {
            Shape::PathCluster
        } else {
            Shape::Cluster
        } as usize;
        let k = edges.len();
        let product = |p: &[f64]| atoms.iter().map(|&(a, _)| p[a]).product::<f64>();
        sums.count[shape][k] += 1.0;
        sums.d[shape][k] += inv_sqrt(product(d));
        sums.dv[shape][k] += inv_sqrt(product(dv));
    });
    sums
}

/// x^(-1/2)。0 以下は未定義 (NaN)。
fn inv_sqrt(x: f64) -> f64 {
    if x > 0.0 {
        x.powf(-0.5)
    } else {
        f64::NAN
    }
}

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let d: Vec<f64> = (0..g.n).map(|i| g.delta(i)).collect();
    let dv: Vec<f64> = (0..g.n).map(|i| g.delta_v(i)).collect();
    let mut sums = chi_sums(g, &d, &dv);
    let path = Shape::Path as usize;
    sums.count[path][0] = g.n as f64;
    sums.d[path][0] = d.iter().map(|&x| inv_sqrt(x)).sum();
    sums.dv[path][0] = dv.iter().map(|&x| inv_sqrt(x)).sum();
    for (label, table) in [("d", &sums.d), ("dv", &sums.dv)] {
        for (short, shape, orders) in [
            ("p", Shape::Path, 0..=7),
            ("c", Shape::Cluster, 3..=6),
            ("pc", Shape::PathCluster, 4..=6),
            ("ch", Shape::Chain, 3..=7),
        ] {
            for k in orders {
                let v = table[shape as usize][k];
                out.push(format!("X{short}-{k}{label}"), v);
                if shape == Shape::Path {
                    out.push(format!("AX{short}-{k}{label}"), v / sums.count[path][k]);
                }
            }
        }
    }

    // ---- RDKit 流 χ: δ = 0 の原子は寄与 0、χnv は電荷を無視する ----
    let safe = |x: f64| if x == 0.0 { 0.0 } else { x.powf(-0.5) };
    let simple: Vec<f64> = d.iter().map(|&x| safe(x)).collect();
    out.push("Chi0", simple.iter().sum());
    out.push("Chi1", edge_sum(g, &simple));
    let valence = |i: usize| outer_electrons(g.z[i]).map_or(0.0, |zv| zv - g.hs[i] as f64);
    let hk: Vec<f64> = (0..g.n)
        .map(|i| match g.z[i] {
            0 | 1 => 0.0,
            z if z <= 10 => safe(valence(i)),
            z => safe(valence(i) / (z as f64 - outer_electrons(z).unwrap_or(0.0) - 1.0)),
        })
        .collect();
    let nv: Vec<f64> = (0..g.n).map(|i| safe(valence(i))).collect();
    for (label, p) in [("v", &hk), ("n", &nv)] {
        out.push(format!("Chi0{label}"), p.iter().sum());
        out.push(format!("Chi1{label}"), edge_sum(g, p));
        for k in 2..=4 {
            out.push(format!("Chi{k}{label}"), walk_chi(g, p, k));
        }
    }

    // ---- κ 形状指数 ----
    let a = g.n as f64;
    let odd = g.n % 2 == 1;
    let [p1, p2, p3] = [1, 2, 3].map(|k| sums.count[path][k]);
    out.push("Kier1", a * (a - 1.0).powi(2) / (p1 * p1));
    out.push("Kier2", (a - 1.0) * (a - 2.0).powi(2) / (p2 * p2));
    let k3 = if odd {
        (a - 1.0) * (a - 3.0).powi(2)
    } else {
        (a - 3.0) * (a - 2.0).powi(2)
    };
    out.push("Kier3", k3 / (p3 * p3));

    // α 補正版 (RDKit)。重原子数を使い、3 員環も長さ 3 の道に数える。
    let alpha: f64 = {
        let hybrid = Hybridization::perceive(g);
        (0..g.n).map(|i| hybrid.alpha(g, i)).sum()
    };
    let heavy = g.z.iter().filter(|&&z| z != 1).count();
    let ah = heavy as f64 + alpha;
    let ratio = |num: f64, p: f64| {
        if p + alpha == 0.0 {
            0.0
        } else {
            num / (p + alpha).powi(2)
        }
    };
    let p3_ring = p3 + sums.count[Shape::Chain as usize][3];
    let k1 = ratio(ah * (ah - 1.0).powi(2), p1);
    let k2 = ratio((ah - 1.0) * (ah - 2.0).powi(2), p2);
    let lead = if heavy % 2 == 1 { ah - 1.0 } else { ah - 2.0 };
    out.push("HallKierAlpha", alpha);
    out.push("Kappa1", k1);
    out.push("Kappa2", k2);
    out.push("Kappa3", ratio(lead * (ah - 3.0).powi(2), p3_ring));
    out.push("Phi", k1 * k2 / heavy as f64);
}

fn edge_sum(g: &TopoGraph, p: &[f64]) -> f64 {
    g.bonds.iter().map(|b| p[b.a] * p[b.b]).sum()
}

/// RDKit の ChiNv/ChiNn。長さ k の道に加え、最後の 1 歩だけ既訪問原子へ戻る
/// 閉路 (環、および柄付き環) も「道」に数える RDKit の仕様を再現する。
/// 環は 1 度だけ、柄付き環は分岐原子の重みを 2 回掛ける。
fn walk_chi(g: &TopoGraph, p: &[f64], k: usize) -> f64 {
    fn go(g: &TopoGraph, p: &[f64], k: usize, path: &mut Vec<usize>, w: f64) -> f64 {
        let u = path[path.len() - 1];
        let mut sum = 0.0;
        for &(v, _) in &g.adj[u] {
            let seen = path.iter().position(|&x| x == v);
            if path.len() < k {
                if seen.is_none() {
                    path.push(v);
                    sum += go(g, p, k, path, w * p[v]);
                    path.pop();
                }
                continue;
            }
            sum += match seen {
                None => w * p[v] / 2.0,                          // 両端から 2 回
                Some(0) if k > 2 => w / (2 * k) as f64,          // 始点 k 通り × 2 方向
                Some(s) if s + 2 < path.len() => w * p[v] / 2.0, // 環の 2 方向
                Some(_) => 0.0,                                  // 直前の結合を戻る
            };
        }
        sum
    }
    (0..g.n).map(|i| go(g, p, k, &mut vec![i], p[i])).sum()
}

/// RDKit 互換の共役・混成判定 (Hall-Kier α に必要な sp/sp2 の区別のみ)。
struct Hybridization {
    /// 立体数 (結合数 + 孤立電子対)。4 でも共役していれば 3 に下げてある
    orbitals: Vec<i32>,
}

impl Hybridization {
    fn perceive(g: &TopoGraph) -> Hybridization {
        // H の頂点化の有無によらない総結合数と原子価
        let hidden = |i: usize| g.hs[i] - g.adj[i].iter().filter(|&&(j, _)| g.z[j] == 1).count();
        let total_degree: Vec<i32> = (0..g.n).map(|i| (g.degree(i) + hidden(i)) as i32).collect();
        let valence: Vec<i32> = (0..g.n)
            .map(|i| {
                let order: f64 = g.adj[i].iter().map(|&(_, b)| g.bonds[b].kekule).sum();
                order as i32 + hidden(i) as i32
            })
            .collect();
        let outer: Vec<i32> =
            g.z.iter()
                .map(|&z| outer_electrons(z).unwrap_or(0.0) as i32)
                .collect();
        let radicals = |i: usize| {
            let octet = 8 - outer[i] - valence[i] + g.charge[i];
            let free = outer[i] - valence[i] - g.charge[i];
            octet.min(free).max(0)
        };

        let candidate: Vec<bool> = (0..g.n)
            .map(|i| {
                let dv = default_valence(g.z[i]);
                if g.charge[i] == 0 && dv > 0 && valence[i] > dv {
                    return false; // 超原子価は共役しない
                }
                let row = g.z[i] <= 10
                    || !matches!(outer[i], 5 | 6)
                    || (outer[i] == 6 && total_degree[i] < 2);
                let lone = (outer[i] - dv - g.charge[i]).max(0);
                let donors = dv - total_degree[i] + lone - radicals(i);
                row && dv > 1 && total_degree[i] <= 3 && donors > 0
            })
            .collect();
        let substituents = |i: usize| if candidate[i] { total_degree[i] } else { 0 };
        let mut conjugated: Vec<bool> = g.bonds.iter().map(|b| b.order == 1.5).collect();
        for i in 0..g.n {
            if !candidate[i] || !(2..=3).contains(&substituents(i)) {
                continue;
            }
            for &(j, b1) in &g.adj[i] {
                if g.bonds[b1].order < 1.5 || !candidate[j] {
                    continue;
                }
                for &(k, b2) in &g.adj[i] {
                    if b1 != b2 && candidate[k] && substituents(k) <= 3 {
                        conjugated[b1] = true;
                        conjugated[b2] = true;
                    }
                }
            }
        }

        let orbitals = (0..g.n)
            .map(|i| {
                let free = outer[i] - valence[i] - g.charge[i];
                let extra = if valence[i] + outer[i] - g.charge[i] < 8 {
                    let r = radicals(i);
                    (free - r) / 2 + r
                } else {
                    free / 2
                };
                let n = total_degree[i] + extra;
                let conj = g.adj[i].iter().any(|&(_, b)| conjugated[b]);
                if n == 4 && total_degree[i] <= 3 && conj {
                    3
                } else {
                    n
                }
            })
            .collect();
        Hybridization { orbitals }
    }

    /// Hall-Kier α (Rev. Comp. Chem. 1991, 2, 367)。表にない元素は共有結合半径比。
    fn alpha(&self, g: &TopoGraph, i: usize) -> f64 {
        let (sp, sp2) = (self.orbitals[i] == 2, self.orbitals[i] == 3);
        let pick = |a: f64, b: f64, c: f64| {
            if sp {
                a
            } else if sp2 {
                b
            } else {
                c
            }
        };
        match g.z[i] {
            0 | 1 => 0.0,
            6 => pick(-0.22, -0.13, 0.0),
            7 => pick(-0.29, -0.20, -0.04),
            8 => pick(-0.04, -0.20, -0.04),
            9 => -0.07,
            15 => pick(0.43, 0.30, 0.43),
            16 => pick(0.35, 0.22, 0.35),
            17 => 0.29,
            35 => 0.48,
            53 => 0.73,
            z => data::COVALENT_RB0[z as usize - 1] / data::COVALENT_RB0[5] - 1.0,
        }
    }
}

/// RDKit の既定原子価 (共役判定に関わる典型元素のみ。その他は 0)。
fn default_valence(z: u8) -> i32 {
    match z {
        1 | 9 | 17 | 35 | 53 => 1,
        8 | 16 | 34 | 52 | 50 | 82 => 2,
        5 | 7 | 13 | 15 | 31 | 33 | 51 | 83 => 3,
        6 | 14 | 32 => 4,
        _ => 0,
    }
}
