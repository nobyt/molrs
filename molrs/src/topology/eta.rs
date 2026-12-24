//! Extended topochemical atom (ETA) 指数 (Roy & Ghosh)。

use super::counts::min_cost_perfect_matching;
use super::mol::{outer_electrons, period, TBond, TopoGraph};
use super::{Context, Out};

/// 核計数 α = (Z - Zv) / (Zv (PN - 1))。H は 0。
fn core_count(z: u8) -> f64 {
    if z == 1 {
        return 0.0;
    }
    let zv = outer_electrons(z).unwrap_or(f64::NAN);
    (z as f64 - zv) / (zv * (period(z) - 1.0))
}

/// 電気陰性度の尺度 ε = 0.3 Zv - α。
fn epsilon(z: u8) -> f64 {
    0.3 * outer_electrons(z).unwrap_or(f64::NAN) - core_count(z)
}

/// 価電子移動計数の原子寄与 (σ, 非 σ, δ)。
fn beta(g: &TopoGraph, i: usize) -> (f64, f64, f64) {
    let e = epsilon(g.z[i]);
    let (mut sigma, mut pi) = (0.0, 0.0);
    for &(j, b) in &g.adj[i] {
        if g.z[j] == 1 {
            continue;
        }
        let diff = (epsilon(g.z[j]) - e).abs();
        sigma += if diff <= 0.3 { 0.5 } else { 0.75 };
        let bond = &g.bonds[b];
        if bond.kekule != 1.0 {
            let base = if bond.order == 1.5 {
                2.0
            } else if diff > 0.3 {
                1.5
            } else {
                1.0
            };
            pi += base * if bond.kekule == 3.0 { 2.0 } else { 1.0 };
        }
    }
    // 芳香環に付いた孤立電子対の共鳴寄与
    let hidden_h = g.hs[i] - g.adj[i].iter().filter(|&&(j, _)| g.z[j] == 1).count();
    let valence = g.adj[i]
        .iter()
        .map(|&(_, b)| g.bonds[b].kekule)
        .sum::<f64>()
        + hidden_h as f64;
    let lone_pair = outer_electrons(g.z[i]).unwrap_or(f64::NAN) - valence > 0.0;
    let conjugated = !g.aromatic[i]
        && !g.in_ring[i]
        && lone_pair
        && g.adj[i].iter().any(|&(j, _)| g.aromatic[j]);
    (sigma, pi, if conjugated { 0.5 } else { 0.0 })
}

/// ヘテロ原子を含む結合の次数を保ち、C-C 結合を全て単結合にした構造の H 数。
/// 原子価を満たせなければ NaN。
///
/// 芳香環では、どの C=C がケクレ形に現れるかで H 数が変わる (シンノリンの
/// N=N/C=N など)。一意にするため、C=C が最少のケクレ形を使う。
fn saturated_hydrogens(g: &TopoGraph) -> f64 {
    let mut total = 0;
    for i in (0..g.n).filter(|&i| g.z[i] != 1) {
        let order: f64 = g.adj[i]
            .iter()
            .filter(|&&(j, _)| g.z[j] != 1)
            .map(|&(j, b)| {
                if g.z[i] == 6 && g.z[j] == 6 {
                    1.0
                } else {
                    g.bonds[b].kekule
                }
            })
            .sum();
        match implicit_hydrogens(g.z[i], g.charge[i], order as usize) {
            Some(h) => total += h,
            None => return f64::NAN,
        }
    }
    // 上はグラフが持つケクレ形での値。C=C が 1 本減るごとに H は 2 つ減る
    let is_cc = |a: usize, b: usize| g.z[a] == 6 && g.z[b] == 6;
    let aromatic_double = |b: &&TBond| b.order == 1.5 && b.kekule == 2.0;
    let mut index = vec![usize::MAX; g.n];
    let mut count = 0;
    for b in g.bonds.iter().filter(aromatic_double) {
        for a in [b.a, b.b] {
            index[a] = count;
            count += 1;
        }
    }
    let mut adj = vec![Vec::new(); count];
    for b in g.bonds.iter().filter(|b| b.order == 1.5) {
        let (x, y) = (index[b.a], index[b.b]);
        if x != usize::MAX && y != usize::MAX {
            let cost = f64::from(is_cc(b.a, b.b));
            adj[x].push((y, cost));
            adj[y].push((x, cost));
        }
    }
    let current = g
        .bonds
        .iter()
        .filter(aromatic_double)
        .filter(|b| is_cc(b.a, b.b))
        .count() as f64;
    let fewest = min_cost_perfect_matching(&adj).unwrap_or(current);
    total as f64 - 2.0 * (current - fewest)
}

/// 最外殻が等しい元素に共通の原子価 (RDKit の周期表)。暗黙 H を持たない元素は空。
fn valences(z: i32) -> &'static [usize] {
    match z {
        1 | 3 | 11 | 19 | 37 | 55 | 87 | 9 | 17 | 35 => &[1],
        2 | 10 | 18 | 36 | 86 => &[0],
        4 | 12 | 20 | 38 | 56 | 88 | 8 => &[2],
        5 | 13 | 31 | 49 | 7 => &[3],
        6 | 14 | 32 => &[4],
        15 | 33 | 51 | 83 => &[3, 5],
        16 | 34 | 52 | 84 => &[2, 4, 6],
        50 | 82 => &[2, 4],
        53 | 85 => &[1, 3, 5],
        54 => &[0, 2, 4, 6],
        _ => &[],
    }
}

fn implicit_hydrogens(z: u8, charge: i32, order: usize) -> Option<usize> {
    // 荷電原子は等電子元素の原子価を使う (N+ → C, O- → F)
    let allowed = valences(z as i32 - charge);
    if valences(z as i32).is_empty() || allowed.is_empty() {
        return Some(0);
    }
    allowed.iter().find(|&&v| v >= order).map(|v| v - order)
}

pub(super) fn calculate(ctx: &Context, out: &mut Out) {
    let g = &ctx.heavy;
    // 重原子のない系 ([H][H], [H+]) には定義されない
    let ok = g.connected && g.z.iter().any(|&z| z != 1);
    let n = g.n as f64;
    let mut p = |name: &str, v: f64| out.push_if(ok, name, v);

    // ---- α と形状 ----
    let core: Vec<f64> = g.z.iter().map(|&z| core_count(z)).collect();
    let alpha: f64 = core.iter().sum();
    p("ETA_alpha", alpha);
    p("AETA_alpha", alpha / n);
    for (name, degree) in [("p", 1), ("y", 3), ("x", 4)] {
        let part: f64 = (0..g.n)
            .filter(|&i| g.degree(i) == degree)
            .map(|i| core[i])
            .sum();
        p(&format!("ETA_shape_{name}"), part / alpha);
    }

    // ---- β ----
    let betas: Vec<(f64, f64, f64)> = (0..g.n).map(|i| beta(g, i)).collect();
    let sigma = betas.iter().map(|b| b.0 / 2.0).sum::<f64>();
    let delta = betas.iter().map(|b| b.2).sum::<f64>();
    let non_sigma = betas.iter().map(|b| b.1 / 2.0).sum::<f64>() + delta;
    for (suffix, v) in [
        ("", sigma + non_sigma),
        ("_s", sigma),
        ("_ns", non_sigma),
        ("_ns_d", delta),
    ] {
        p(&format!("ETA_beta{suffix}"), v);
        p(&format!("AETA_beta{suffix}"), v / n);
    }

    // ---- η: 分子そのものと、全て炭素・単結合にした参照アルカン ----
    let gamma: Vec<f64> = (0..g.n)
        .map(|i| core[i] / (betas[i].0 + betas[i].1 + betas[i].2))
        .collect();
    let gamma_ref: Vec<f64> = (0..g.n)
        .map(|i| core_count(6) / (0.5 * g.degree(i) as f64))
        .collect();
    let composite = |gamma: &[f64], local: bool| -> f64 {
        g.dist()
            .upper()
            .filter(|&(_, _, d)| !local || d == 1.0)
            .map(|(i, j, d)| (gamma[i] * gamma[j]).sqrt() / d)
            .sum()
    };
    // 参照アルカンは次数 4 を超える原子があると作れない
    let has_ref = (0..ctx.full.n).all(|i| ctx.full.degree(i) <= 4);
    let reference = |local: bool| {
        if has_ref {
            composite(&gamma_ref, local)
        } else {
            f64::NAN
        }
    };
    let (eta, eta_l) = (composite(&gamma, false), composite(&gamma, true));
    let (eta_r, eta_rl) = (reference(false), reference(true));
    let normal = match g.n {
        0 | 1 => f64::NAN,
        2 => 1.0,
        _ => std::f64::consts::SQRT_2 + 0.5 * (n - 3.0),
    };
    let branching = normal - eta_rl;
    for (suffix, v) in [
        ("", eta),
        ("_L", eta_l),
        ("_R", eta_r),
        ("_RL", eta_rl),
        ("_F", eta_r - eta),
        ("_FL", eta_rl - eta_l),
        ("_B", branching),
        ("_BR", branching + 0.086 * g.n_rings as f64),
    ] {
        p(&format!("ETA_eta{suffix}"), v);
        p(&format!("AETA_eta{suffix}"), v / n);
    }

    // ---- α の参照との差 ----
    let alpha_ref = if has_ref { core_count(6) * n } else { f64::NAN };
    let diff = (alpha - alpha_ref) / n;
    let positive = |x: f64| if x.is_nan() { x } else { x.max(0.0) };
    p("ETA_dAlpha_A", positive(diff));
    p("ETA_dAlpha_B", positive(-diff));

    // ---- ε ----
    let mean_eps = |heavy: &mut dyn Iterator<Item = u8>, h: f64| {
        let (mut sum, mut count) = (h * epsilon(1), h);
        for z in heavy {
            sum += epsilon(z);
            count += 1.0;
        }
        sum / count
    };
    let full = &ctx.full;
    let e1 = mean_eps(&mut full.z.iter().copied(), 0.0);
    let e2 = mean_eps(&mut g.z.iter().copied(), 0.0);
    let heavy = || g.z.iter().copied().filter(|&z| z != 1);
    let e3 = if has_ref {
        let h = (0..g.n).map(|i| 4.0 - g.degree(i) as f64).sum();
        mean_eps(&mut heavy().map(|_| 6), h)
    } else {
        f64::NAN
    };
    let e4 = mean_eps(&mut heavy(), saturated_hydrogens(g));
    // ε5: 炭素に付いた H を除く
    let e5 = mean_eps(
        &mut (0..full.n)
            .filter(|&i| full.z[i] != 1 || full.adj[i].iter().all(|&(j, _)| full.z[j] != 6))
            .map(|i| full.z[i]),
        0.0,
    );
    for (k, e) in [e1, e2, e3, e4, e5].into_iter().enumerate() {
        p(&format!("ETA_epsilon_{}", k + 1), e);
    }
    p("ETA_dEpsilon_A", e1 - e3);
    p("ETA_dEpsilon_B", e1 - e4);
    p("ETA_dEpsilon_C", e3 - e4);
    p("ETA_dEpsilon_D", e2 - e5);

    p("ETA_dBeta", non_sigma - sigma);
    p("AETA_dBeta", (non_sigma - sigma) / n);
    let psi = alpha / (n * e2);
    p("ETA_psi_1", psi);
    p("ETA_dPsi_A", positive(0.714 - psi));
    p("ETA_dPsi_B", positive(psi - 0.714));
}
