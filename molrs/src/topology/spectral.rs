//! グラフ行列のスペクトルから得る指数。

use super::distance::{detour_matrix, laplacian, resistance_matrix};
use super::linalg::{sym_eigen, Eigen, Matrix};
use super::mol::{Prop, TopoGraph};
use super::Out;

/// 行列スペクトルの共通属性 (名前は mordred に合わせて `<属性>_<行列>`)。
/// `leading` は最大固有値の固有ベクトルを使う属性も出すかどうか。
fn attributes(g: &TopoGraph, out: &mut Out, suffix: &str, e: &Eigen, ok: bool, leading: bool) {
    let n = g.n as f64;
    let sum = |f: &dyn Fn(f64) -> f64| -> f64 { e.values.iter().map(|&x| f(x)).sum() };
    let mean = sum(&|x| x) / n;
    let deviation = sum(&|x| (x - mean).abs());
    let mut p = |name: &str, v: f64| out.push_if(ok, format!("{name}_{suffix}"), v);
    p("SpAbs", sum(&f64::abs));
    p("SpMax", e.max());
    p("SpDiam", e.max() - e.min());
    p("SpAD", deviation);
    p("SpMAD", deviation / n);
    let a = e.max().max(0.0);
    p("LogEE", a + (sum(&|x| (x - a).exp()) + (-a).exp()).ln());
    if !leading {
        return;
    }
    let v = e.leading_vector();
    // 非連結グラフでは最大固有ベクトルが一意でない
    let mut p = |name: &str, v: f64| {
        out.push_if(ok && g.connected, format!("{name}_{suffix}"), v);
    };
    let ve: f64 = v.iter().map(|x| x.abs()).sum();
    p("VE1", ve);
    p("VE2", ve / n);
    p("VE3", (0.1 * n * ve).ln());
    let vr: f64 = g.bonds.iter().map(|b| (v[b.a] * v[b.b]).powf(-0.5)).sum();
    p("VR1", vr);
    p("VR2", vr / n);
    p("VR3", (0.1 * n * vr).ln());
}

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let ok = g.connected;
    let n = g.n as f64;
    let m = g.m() as f64;
    let deg = g.degrees();

    // ---- 隣接行列 ----
    let a = g.adj_eigen();
    attributes(g, out, "A", a, true, true);
    let sum = |e: &Eigen, f: &dyn Fn(f64) -> f64| -> f64 { e.values.iter().map(|&x| f(x)).sum() };
    let estrada = sum(a, &f64::exp);
    out.push("Estrada", estrada);
    out.push("NaturalConnectivity", (estrada / n).ln());
    out.push("SpectralBipartivity", sum(a, &f64::cosh) / estrada);
    out.push("ResolventEnergy", sum(a, &|x| 1.0 / (n - x)));
    out.push("Nullity", sum(a, &|x| f64::from(x.abs() < 1e-8)));
    // 1 頂点 1 電子の Hückel グラフとしての HOMO-LUMO 差。奇数なら半占軌道で 0
    let half = g.n / 2;
    let gap = if g.n == 2 * half && half > 0 {
        a.values[half] - a.values[half - 1]
    } else {
        0.0
    };
    out.push("GraphHomoLumoGap", gap);

    // ---- Laplacian ----
    let mean = 2.0 * m / n;
    let l = sym_eigen(&laplacian(g, -1.0));
    attributes(g, out, "L", &l, true, false);
    out.push("LaplacianEnergy", sum(&l, &|x| (x - mean).abs()));
    // 連結成分の数だけある固有値 0 は、丸め誤差の平方根を拾わないよう除く
    let positive = &l.values[super::counts::n_components(g)..];
    out.push(
        "LaplacianEnergyLike",
        positive.iter().map(|x| x.sqrt()).sum(),
    );
    out.push("LaplacianEstrada", sum(&l, &|x| (x - mean).exp()));
    let fiedler = l.values.get(1).copied().unwrap_or(f64::NAN);
    out.push_if(ok, "AlgebraicConnectivity", fiedler);
    out.push_if(ok, "Mohar2", 4.0 / (n * fiedler));
    let ln_trees = l.values.iter().skip(1).map(|x| x.ln()).sum::<f64>() - n.ln();
    out.push_if(ok, "LnSpanningTrees", ln_trees);
    // 整数なので、倍精度で確定できる範囲では丸めて誤差を消す
    let trees = ln_trees.exp();
    let trees = if trees < 1e10 { trees.round() } else { trees };
    out.push_if(ok, "SpanningTrees", trees);
    let q = sym_eigen(&laplacian(g, 1.0));
    attributes(g, out, "Q", &q, true, false);
    out.push("SignlessLaplacianEnergy", sum(&q, &|x| (x - mean).abs()));

    // ---- Randić (正規化隣接) 行列 ----
    let mut randic = Matrix::zeros(g.n);
    for b in &g.bonds {
        randic.set_sym(b.a, b.b, (deg[b.a] * deg[b.b]).powf(-0.5));
    }
    let r = sym_eigen(&randic);
    attributes(g, out, "X", &r, true, true);
    // 遷移行列の Kemeny 定数 (最大固有値 1 を除く)
    let below = r.values.len().saturating_sub(1);
    out.push_if(
        ok,
        "KemenyConstant",
        r.values[..below].iter().map(|x| 1.0 / (1.0 - x)).sum(),
    );

    // ---- 距離型の行列 ----
    let d = g.dist();
    attributes(g, out, "D", &sym_eigen(d), ok, true);
    let reciprocal = d.map_off_diagonal(|x| 1.0 / x);
    attributes(g, out, "RD", &sym_eigen(&reciprocal), true, true);
    let detour = detour_matrix(g);
    attributes(g, out, "Dt", &sym_eigen(&detour), ok, true);
    let mut quotient = Matrix::zeros(g.n);
    for (i, j, x) in d.upper() {
        quotient.set_sym(i, j, x / detour[(i, j)]);
    }
    attributes(g, out, "DDt", &sym_eigen(&quotient), ok, true);
    attributes(g, out, "Om", &sym_eigen(&resistance_matrix(g)), ok, true);

    // ---- Barysz 行列: 対角 1 - Pc/Pi、結合重み Pc^2 / (Pi Pj 次数) ----
    for prop in Prop::ELEMENTAL {
        let p = prop.values(g);
        let c = prop.of_element(6);
        let defined = ok && p.iter().all(|x| x.is_finite());
        let mut b = g.weighted_dist(|b| c * c / (p[b.a] * p[b.b] * b.order));
        for i in 0..g.n {
            b[(i, i)] = 1.0 - c / p[i];
        }
        let suffix = format!("Dz{}", prop.suffix());
        attributes(g, out, &suffix, &sym_eigen(&b), defined, true);
        out.push_if(defined, format!("SM1_{suffix}"), b.trace());
    }

    // ---- BCUT: Burden 行列の最大/最小固有値 ----
    let mut burden = Matrix::filled(g.n, 0.001);
    for b in &g.bonds {
        let terminal = g.degree(b.a) == 1 || g.degree(b.b) == 1;
        burden.set_sym(b.a, b.b, b.order / 10.0 + if terminal { 0.01 } else { 0.0 });
    }
    for prop in Prop::ALL {
        for (i, x) in prop.values(g).into_iter().enumerate() {
            burden[(i, i)] = x;
        }
        let e = sym_eigen(&burden);
        out.push_if(ok, format!("BCUT{}-1h", prop.suffix()), e.max());
        out.push_if(ok, format!("BCUT{}-1l", prop.suffix()), e.min());
    }
}
