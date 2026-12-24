//! 距離系・離心度系・抵抗距離/迂回距離系の指数。

use super::linalg::{sym_eigen, Matrix};
use super::mol::TopoGraph;
use super::Out;

/// 結合 uv について、u 側/v 側に近い頂点数・辺数と等距離の数。
struct EdgeCut {
    du: f64,
    dv: f64,
    nu: f64,
    nv: f64,
    n0: f64,
    mu: f64,
    mv: f64,
    m0: f64,
}

fn edge_cuts(g: &TopoGraph) -> Vec<EdgeCut> {
    let d = g.dist();
    g.bonds
        .iter()
        .map(|b| {
            let (ru, rv) = (d.row(b.a), d.row(b.b));
            let split = |pairs: &mut dyn Iterator<Item = (f64, f64)>| {
                let (mut u, mut v, mut eq) = (0.0, 0.0, 0.0);
                for (x, y) in pairs {
                    if x < y {
                        u += 1.0;
                    } else if y < x {
                        v += 1.0;
                    } else {
                        eq += 1.0;
                    }
                }
                (u, v, eq)
            };
            let (nu, nv, n0) = split(&mut ru.iter().copied().zip(rv.iter().copied()));
            // 頂点と辺の距離 = 辺の両端までの距離の小さい方
            let (mu, mv, m0) = split(
                &mut g
                    .bonds
                    .iter()
                    .map(|f| (ru[f.a].min(ru[f.b]), rv[f.a].min(rv[f.b]))),
            );
            EdgeCut {
                du: g.degree(b.a) as f64,
                dv: g.degree(b.b) as f64,
                nu,
                nv,
                n0,
                mu,
                mv,
                m0,
            }
        })
        .collect()
}

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let ok = g.connected;
    let n = g.n as f64;
    let m = g.m() as f64;
    let d = g.dist();
    let deg = g.degrees();
    let pairs = |f: &dyn Fn(f64) -> f64| -> f64 { d.upper().map(|(_, _, x)| f(x)).sum() };
    let deg_pairs = |f: &dyn Fn(f64, f64, f64) -> f64| -> f64 {
        d.upper().map(|(i, j, x)| f(deg[i], deg[j], x)).sum()
    };
    let n_pairs = n * (n - 1.0) / 2.0;
    let diameter = d.upper().map(|(_, _, x)| x).fold(0.0, f64::max);
    let sigma = d.row_sums();

    // ---- Wiener 型 ----
    let w = pairs(&|x| x);
    out.push_if(ok, "WPath", w);
    out.push("WPol", pairs(&|x| f64::from(x == 3.0)));
    out.push_if(ok, "HyperWiener", 0.5 * pairs(&|x| x + x * x));
    out.push_if(ok, "AverageWiener", w / n_pairs);
    out.push_if(ok, "ReverseWiener", n_pairs * diameter - w);
    out.push_if(ok, "ComplementaryWiener", pairs(&|x| diameter + 1.0 - x));
    out.push_if(
        ok,
        "ReciprocalComplementaryWiener",
        pairs(&|x| 1.0 / (diameter + 1.0 - x)),
    );
    // 非連結対の寄与は 1/∞ = 0 として定義できる
    out.push("Harary", pairs(&|x| 1.0 / x));
    out.push("Harary2", pairs(&|x| 1.0 / (x * x)));
    out.push_if(
        ok,
        "TratchStankevichZefirov",
        pairs(&|x| x * (x + 1.0) * (x + 2.0) / 6.0),
    );
    out.push_if(ok, "WienerHalf", pairs(&f64::sqrt));
    out.push_if(ok, "WienerSquared", pairs(&|x| x * x));
    out.push_if(ok, "WienerCubed", pairs(&|x| x.powi(3)));
    out.push_if(ok, "LnMultWiener", pairs(&f64::ln));
    let pendant = |x: f64| x == 1.0;
    out.push_if(
        ok,
        "TerminalWiener",
        deg_pairs(&|a, b, x| if pendant(a) && pendant(b) { x } else { 0.0 }),
    );
    out.push_if(ok, "EdgeWiener", edge_wiener(g));
    for k in 1..=10 {
        // Hosoya (Wiener) 多項式の係数 = 距離 k の頂点対の数
        out.push(
            format!("DistanceCount{k}"),
            pairs(&|x| f64::from(x == k as f64)),
        );
    }

    // ---- 距離次数 σ ----
    let mean_sigma = 2.0 * w / n;
    let (s_min, s_max) = min_max(&sigma);
    out.push_if(ok, "Unipolarity", s_min);
    out.push_if(ok, "Centralization", 2.0 * w - n * s_min);
    out.push_if(ok, "DistanceVariation", s_max - s_min);
    out.push_if(
        ok,
        "MeanDistanceDegreeDeviation",
        sigma.iter().map(|s| (s - mean_sigma).abs()).sum::<f64>() / n,
    );
    out.push_if(
        ok,
        "MeanSquareDistance",
        (pairs(&|x| x * x) / n_pairs).sqrt(),
    );
    out.push_if(
        ok,
        "ClosenessSum",
        sigma.iter().map(|s| (n - 1.0) / s).sum(),
    );

    // ---- Balaban ----
    let cyclo = m - n + 1.0;
    let balaban = |s: &[f64], f: &dyn Fn(f64, f64) -> f64| -> f64 {
        m / (cyclo + 1.0) * g.bonds.iter().map(|b| f(s[b.a], s[b.b])).sum::<f64>()
    };
    let product = |a: f64, b: f64| (a * b).powf(-0.5);
    out.push_if(ok, "BalabanJ", balaban(&sigma, &product));
    let sigma_bo = g.weighted_dist(|b| 1.0 / b.order).row_sums();
    out.push_if(ok, "BalabanJ_BO", balaban(&sigma_bo, &product));
    out.push_if(
        ok,
        "SumBalaban",
        balaban(&sigma, &|a, b| (a + b).powf(-0.5)),
    );

    // ---- 次数-距離混合 ----
    let degree_distance = deg_pairs(&|a, b, x| (a + b) * x);
    out.push_if(
        ok,
        "SchultzMTI",
        degree_distance + deg.iter().map(|x| x * x).sum::<f64>(),
    );
    out.push_if(ok, "DegreeDistance", degree_distance);
    out.push_if(ok, "Gutman", deg_pairs(&|a, b, x| a * b * x));
    out.push("DegreeHararyAdd", deg_pairs(&|a, b, x| (a + b) / x));
    out.push("DegreeHararyMul", deg_pairs(&|a, b, x| a * b / x));

    // ---- 辺カット型 ----
    let cuts = edge_cuts(g);
    let sum = |f: &dyn Fn(&EdgeCut) -> f64| -> f64 { cuts.iter().map(f).sum() };
    out.push_if(ok, "Szeged", sum(&|c| c.nu * c.nv));
    out.push_if(
        ok,
        "RevisedSzeged",
        sum(&|c| (c.nu + c.n0 / 2.0) * (c.nv + c.n0 / 2.0)),
    );
    out.push_if(ok, "EdgeSzeged", sum(&|c| c.mu * c.mv));
    out.push_if(
        ok,
        "RevisedEdgeSzeged",
        sum(&|c| (c.mu + c.m0 / 2.0) * (c.mv + c.m0 / 2.0)),
    );
    out.push_if(
        ok,
        "EdgeVertexSzeged",
        0.5 * sum(&|c| c.nu * c.mv + c.nv * c.mu),
    );
    out.push_if(
        ok,
        "WeightedSzegedAdd",
        sum(&|c| (c.du + c.dv) * c.nu * c.nv),
    );
    out.push_if(ok, "WeightedSzegedMul", sum(&|c| c.du * c.dv * c.nu * c.nv));
    out.push_if(ok, "VertexPI", sum(&|c| c.nu + c.nv));
    out.push_if(ok, "EdgePI", sum(&|c| c.mu + c.mv));
    out.push_if(ok, "Mostar", sum(&|c| (c.nu - c.nv).abs()));
    out.push_if(ok, "EdgeMostar", sum(&|c| (c.mu - c.mv).abs()));
    out.push_if(
        ok,
        "WeightedMostarAdd",
        sum(&|c| (c.du + c.dv) * (c.nu - c.nv).abs()),
    );
    out.push_if(
        ok,
        "WeightedMostarMul",
        sum(&|c| c.du * c.dv * (c.nu - c.nv).abs()),
    );
    out.push_if(
        ok,
        "ABCGG",
        sum(&|c| ((c.nu + c.nv - 2.0) / (c.nu * c.nv)).sqrt()),
    );
    out.push_if(
        ok,
        "GA2",
        sum(&|c| 2.0 * (c.nu * c.nv).sqrt() / (c.nu + c.nv)),
    );

    // ---- 分子距離辺 (MDE) ----
    for (z, symbol, max) in [(6u8, "C", 4usize), (8, "O", 2), (7, "N", 3)] {
        for v1 in 1..=max {
            for v2 in v1..=max {
                let (mut count, mut log) = (0.0, 0.0);
                for (i, j, x) in d.upper() {
                    let (a, b) = (g.degree(i), g.degree(j));
                    if g.z[i] == z
                        && g.z[j] == z
                        && x.is_finite()
                        && (a.min(b), a.max(b)) == (v1, v2)
                    {
                        count += 1.0;
                        log += x.ln();
                    }
                }
                // n / (幾何平均距離)^2
                out.push(format!("MDE{symbol}-{v1}{v2}"), count / (log / count).exp());
            }
        }
    }
}

fn min_max(v: &[f64]) -> (f64, f64) {
    (
        v.iter().copied().fold(f64::INFINITY, f64::min),
        v.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    )
}

/// 線グラフの Wiener 指数。相異なる辺 e, f の距離 = 端点間最短距離 + 1。
fn edge_wiener(g: &TopoGraph) -> f64 {
    let d = g.dist();
    let mut w = 0.0;
    for (i, e) in g.bonds.iter().enumerate() {
        for f in &g.bonds[i + 1..] {
            w += 1.0
                + d[(e.a, f.a)]
                    .min(d[(e.a, f.b)])
                    .min(d[(e.b, f.a)])
                    .min(d[(e.b, f.b)]);
        }
    }
    w
}

pub(super) fn eccentricities(g: &TopoGraph) -> Vec<f64> {
    (0..g.n)
        .map(|i| g.dist().row(i).iter().copied().fold(0.0, f64::max))
        .collect()
}

pub(super) fn eccentricity(g: &TopoGraph, out: &mut Out) {
    let ok = g.connected;
    let n = g.n as f64;
    let e = eccentricities(g);
    let d = g.degrees();
    let sigma = g.dist().row_sums();
    let (radius, diameter) = min_max(&e);
    let atoms = |f: &dyn Fn(usize) -> f64| -> f64 { (0..g.n).map(f).sum() };
    let edges =
        |f: &dyn Fn(f64, f64) -> f64| -> f64 { g.bonds.iter().map(|b| f(e[b.a], e[b.b])).sum() };
    let nb_sum = |i: usize| -> f64 { g.adj[i].iter().map(|&(j, _)| d[j]).sum() };
    let nb_prod = |i: usize| -> f64 { g.adj[i].iter().map(|&(j, _)| d[j]).product() };
    let total = atoms(&|i| e[i]);
    let mut p = |name: &str, v: f64| out.push_if(ok, name, v);

    p("Radius", radius);
    p("Diameter", diameter);
    p("TopoShapeIndex", (diameter - radius) / radius);
    p("PetitjeanIndex", (diameter - radius) / diameter);
    p("TotalEccentricity", total);
    p("AverageEccentricity", total / n);
    p("Eccentric", atoms(&|i| (e[i] - total / n).abs()) / n);
    p("ECIndex", atoms(&|i| e[i] * d[i]));
    p("ConnectiveEccentricity", atoms(&|i| d[i] / e[i]));
    p("EccentricDistanceSum", atoms(&|i| e[i] * sigma[i]));
    p(
        "AdjacentEccentricDistanceSum",
        atoms(&|i| e[i] * sigma[i] / d[i]),
    );
    p("EccentricAdjacency", atoms(&|i| nb_sum(i) / e[i]));
    p(
        "AugmentedEccentricConnectivity",
        atoms(&|i| nb_prod(i) / e[i]),
    );
    p(
        "SuperaugmentedEccentricConnectivity",
        atoms(&|i| nb_prod(i) / (e[i] * e[i])),
    );
    p("ZagrebEccentricity1", atoms(&|i| e[i] * e[i]));
    p("ZagrebEccentricity2", edges(&|a, b| a * b));
    p("GA4", edges(&|a, b| 2.0 * (a * b).sqrt() / (a + b)));
    p("ABC5", edges(&|a, b| ((a + b - 2.0) / (a * b)).sqrt()));
    p("EccentricHarmonic", edges(&|a, b| 2.0 / (a + b)));
    p("EccentricRandic", edges(&|a, b| (a * b).powf(-0.5)));
}

/// 抵抗距離行列 (連結グラフ前提): Laplacian の擬似逆行列から求める。
pub(super) fn resistance_matrix(g: &TopoGraph) -> Matrix {
    let n = g.n;
    if !g.connected {
        return Matrix::filled(n, f64::NAN);
    }
    let eig = sym_eigen(&laplacian(g, -1.0));
    let mut inv = Matrix::zeros(n);
    for k in 1..n {
        for i in 0..n {
            let c = eig.vectors[(i, k)] / eig.values[k];
            for j in 0..n {
                inv[(i, j)] += c * eig.vectors[(j, k)];
            }
        }
    }
    let mut r = Matrix::zeros(n);
    for i in 0..n {
        for j in i + 1..n {
            r.set_sym(i, j, inv[(i, i)] + inv[(j, j)] - 2.0 * inv[(i, j)]);
        }
    }
    r
}

/// D + sign·A (sign = -1 で Laplacian、+1 で符号なし Laplacian)。
pub(super) fn laplacian(g: &TopoGraph, sign: f64) -> Matrix {
    let mut l = Matrix::zeros(g.n);
    for i in 0..g.n {
        l[(i, i)] = g.degree(i) as f64;
    }
    for b in &g.bonds {
        l.set_sym(b.a, b.b, sign);
    }
    l
}

/// 迂回距離 (最長単純道) 行列。二重連結成分ごとに全探索し、関節点で連結する。
/// 非連結、または探索量が上限を超えた場合は NaN 行列。
pub(super) fn detour_matrix(g: &TopoGraph) -> Matrix {
    let n = g.n;
    let undefined = || Matrix::filled(n, f64::NAN);
    if !g.connected {
        return undefined();
    }
    let mut budget: u64 = 50_000_000;
    let blocks = biconnected_blocks(g);
    let mut blocks_of = vec![Vec::new(); n];
    let mut local = Vec::with_capacity(blocks.len());
    for (bi, atoms) in blocks.iter().enumerate() {
        for (li, &a) in atoms.iter().enumerate() {
            blocks_of[a].push((bi, li));
        }
        let index = |a: usize| atoms.iter().position(|&x| x == a);
        // 二重連結成分は誘導部分グラフと一致する
        let adj: Vec<Vec<usize>> = atoms
            .iter()
            .map(|&a| g.adj[a].iter().filter_map(|&(b, _)| index(b)).collect())
            .collect();
        let mut longest = Matrix::zeros(atoms.len());
        for s in 0..atoms.len() {
            let mut seen = vec![false; atoms.len()];
            if !longest_paths(&adj, s, 0.0, &mut seen, longest.row_mut(s), &mut budget) {
                return undefined();
            }
        }
        local.push(longest);
    }
    let mut result = Matrix::zeros(n);
    for s in 0..n {
        let mut stack = vec![(s, usize::MAX)];
        while let Some((u, from)) = stack.pop() {
            for &(bi, lu) in &blocks_of[u] {
                if bi == from {
                    continue;
                }
                for (lv, &v) in blocks[bi].iter().enumerate() {
                    if v != u {
                        result[(s, v)] = result[(s, u)] + local[bi][(lu, lv)];
                        stack.push((v, bi));
                    }
                }
            }
        }
    }
    result
}

fn longest_paths(
    adj: &[Vec<usize>],
    u: usize,
    len: f64,
    seen: &mut [bool],
    best: &mut [f64],
    budget: &mut u64,
) -> bool {
    if *budget == 0 {
        return false;
    }
    *budget -= 1;
    seen[u] = true;
    best[u] = best[u].max(len);
    for &v in &adj[u] {
        if !seen[v] && !longest_paths(adj, v, len + 1.0, seen, best, budget) {
            return false;
        }
    }
    seen[u] = false;
    true
}

/// 二重連結成分 (橋は 2 頂点の成分) の頂点集合。
fn biconnected_blocks(g: &TopoGraph) -> Vec<Vec<usize>> {
    let n = g.n;
    let mut disc = vec![usize::MAX; n];
    let mut low = vec![0; n];
    let mut timer = 0;
    let mut blocks = Vec::new();
    let mut vertices = Vec::new();
    for root in 0..n {
        if disc[root] != usize::MAX {
            continue;
        }
        let mut stack = vec![(root, usize::MAX, 0usize)];
        disc[root] = timer;
        low[root] = timer;
        timer += 1;
        vertices.push(root);
        while let Some(&mut (u, parent, ref mut it)) = stack.last_mut() {
            if let Some(&(v, _)) = g.adj[u].get(*it) {
                *it += 1;
                if v == parent {
                    continue;
                }
                if disc[v] == usize::MAX {
                    disc[v] = timer;
                    low[v] = timer;
                    timer += 1;
                    vertices.push(v);
                    stack.push((v, u, 0));
                } else {
                    low[u] = low[u].min(disc[v]);
                }
            } else {
                stack.pop();
                if parent != usize::MAX {
                    low[parent] = low[parent].min(low[u]);
                    if low[u] >= disc[parent] {
                        let at = vertices.iter().rposition(|&x| x == u).expect("on stack");
                        let mut block = vertices.split_off(at);
                        block.push(parent);
                        blocks.push(block);
                    }
                }
            }
        }
        vertices.clear();
    }
    blocks
}

pub(super) fn resistance(g: &TopoGraph, out: &mut Out) {
    let deg = g.degrees();
    let r = resistance_matrix(g);
    let sum = |m: &Matrix, f: &dyn Fn(f64, f64, f64) -> f64| -> f64 {
        m.upper().map(|(i, j, x)| f(deg[i], deg[j], x)).sum()
    };
    let ok = g.connected;
    out.push_if(ok, "Kirchhoff", sum(&r, &|_, _, x| x));
    out.push_if(ok, "DegreeKirchhoffMul", sum(&r, &|a, b, x| a * b * x));
    out.push_if(ok, "DegreeKirchhoffAdd", sum(&r, &|a, b, x| (a + b) * x));
    out.push_if(ok, "ResistanceHarary", sum(&r, &|_, _, x| 1.0 / x));
    out.push_if(
        ok,
        "GlobalCyclicity",
        g.bonds.iter().map(|b| 1.0 / r[(b.a, b.b)] - 1.0).sum(),
    );

    let t = detour_matrix(g);
    out.push_if(ok, "DetourIndex", sum(&t, &|_, _, x| x));
    out.push_if(ok, "HyperDetour", 0.5 * sum(&t, &|_, _, x| x + x * x));
    out.push_if(ok, "DetourHarary", sum(&t, &|_, _, x| 1.0 / x));
    let d = g.dist();
    out.push_if(
        ok,
        "DistanceDetourQuotient",
        d.upper().map(|(i, j, x)| x / t[(i, j)]).sum(),
    );
}
