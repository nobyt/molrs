//! 次数系の指数。全て水素省略グラフの頂点次数 d から計算する。

use super::mol::TopoGraph;
use super::Out;

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let n = g.n as f64;
    let m = g.m() as f64;
    let d = g.degrees();
    let atoms = |f: &dyn Fn(f64) -> f64| -> f64 { d.iter().map(|&x| f(x)).sum() };
    let edges =
        |f: &dyn Fn(f64, f64) -> f64| -> f64 { g.bonds.iter().map(|b| f(d[b.a], d[b.b])).sum() };

    // ---- Zagreb 族 ----
    let m1 = atoms(&|x| x * x);
    let m2 = edges(&|a, b| a * b);
    let forgotten = atoms(&|x| x.powi(3));
    out.push("Zagreb1", m1);
    out.push("Zagreb2", m2);
    out.push("mZagreb1", atoms(&|x| x.powi(-2)));
    out.push("mZagreb2", edges(&|a, b| 1.0 / (a * b)));
    out.push("Forgotten", forgotten);
    out.push("YIndex", atoms(&|x| x.powi(4)));
    out.push("HyperZagreb1", edges(&|a, b| (a + b).powi(2)));
    out.push("HyperZagreb2", edges(&|a, b| (a * b).powi(2)));
    out.push("ReducedZagreb2", edges(&|a, b| (a - 1.0) * (b - 1.0)));
    out.push(
        "AugmentedZagreb",
        edges(&|a, b| (a * b / (a + b - 2.0)).powi(3)),
    );
    // 補指数: 非隣接頂点対についての和
    out.push("ZagrebCoindex1", 2.0 * m * (n - 1.0) - m1);
    out.push("ZagrebCoindex2", 2.0 * m * m - 0.5 * m1 - m2);
    out.push("ForgottenCoindex", (n - 1.0) * m1 - forgotten);
    out.push("Lanzhou", atoms(&|x| x * x * (n - 1.0 - x)));
    // 乗法的 Zagreb は桁溢れを避けて自然対数で返す
    out.push("LnMultZagreb1", atoms(&|x| 2.0 * x.ln()));
    out.push("LnMultZagreb2", edges(&|a, b| (a * b).ln()));
    out.push("LnMultSumZagreb1", edges(&|a, b| (a + b).ln()));
    out.push("LnNarumiKatayama", atoms(&f64::ln));
    out.push("NarumiGeometric", (atoms(&f64::ln) / n).exp());
    out.push("InverseDegree", atoms(&|x| 1.0 / x));

    // ---- 結合加算型 ----
    out.push("Randic", edges(&|a, b| (a * b).powf(-0.5)));
    out.push("ReciprocalRandic", edges(&|a, b| (a * b).sqrt()));
    out.push(
        "ReducedReciprocalRandic",
        edges(&|a, b| ((a - 1.0) * (b - 1.0)).sqrt()),
    );
    out.push("SumConnectivity", edges(&|a, b| (a + b).powf(-0.5)));
    out.push("Harmonic", edges(&|a, b| 2.0 / (a + b)));
    out.push("ABC", edges(&|a, b| ((a + b - 2.0) / (a * b)).sqrt()));
    out.push(
        "GeometricArithmetic",
        edges(&|a, b| 2.0 * (a * b).sqrt() / (a + b)),
    );
    out.push(
        "ArithmeticGeometric",
        edges(&|a, b| (a + b) / (2.0 * (a * b).sqrt())),
    );
    out.push("InverseSumIndeg", edges(&|a, b| a * b / (a + b)));
    out.push(
        "SymmetricDivisionDeg",
        edges(&|a, b| (a * a + b * b) / (a * b)),
    );
    out.push("Sombor", edges(&|a, b| a.hypot(b)));
    out.push("ReducedSombor", edges(&|a, b| (a - 1.0).hypot(b - 1.0)));
    let mean = 2.0 * m / n;
    out.push("AverageSombor", edges(&|a, b| (a - mean).hypot(b - mean)));
    out.push("ModifiedSombor", edges(&|a, b| 1.0 / a.hypot(b)));
    out.push("EllipticSombor", edges(&|a, b| (a + b) * a.hypot(b)));
    out.push("EulerSombor", edges(&|a, b| (a * a + b * b + a * b).sqrt()));
    out.push("Nirmala", edges(&|a, b| (a + b).sqrt()));
    out.push("Gourava1", edges(&|a, b| a + b + a * b));
    out.push("Gourava2", edges(&|a, b| (a + b) * a * b));
    out.push("HyperGourava1", edges(&|a, b| (a + b + a * b).powi(2)));
    out.push("HyperGourava2", edges(&|a, b| ((a + b) * a * b).powi(2)));
    out.push("SumConnGourava", edges(&|a, b| (a + b + a * b).powf(-0.5)));
    out.push(
        "ProductConnGourava",
        edges(&|a, b| ((a + b) * a * b).sqrt()),
    );
    out.push("Platt", edges(&|a, b| a + b - 2.0));
    out.push("GordonScantlebury", atoms(&|x| x * (x - 1.0) / 2.0));

    // ---- 不規則度 ----
    out.push("Albertson", edges(&|a, b| (a - b).abs()));
    out.push("Sigma", edges(&|a, b| (a - b).powi(2)));
    let mut total = 0.0;
    for (i, &a) in d.iter().enumerate() {
        total += d[i + 1..].iter().map(|&b| (a - b).abs()).sum::<f64>();
    }
    out.push("TotalIrregularity", total);
    out.push("DegreeVariance", m1 / n - mean * mean);
    out.push("DegreeDeviation", atoms(&|x| (x - mean).abs()));
    out.push("CollatzSinogowitz", g.adj_eigen().max() - mean);
    out.push("IRDIF", edges(&|a, b| (a / b - b / a).abs()));
    out.push("IRL", edges(&|a, b| (a.ln() - b.ln()).abs()));
    out.push("IRLU", edges(&|a, b| (a - b).abs() / a.min(b)));
    out.push("IRLF", edges(&|a, b| (a - b).abs() / (a * b).sqrt()));
    out.push("IRLA", edges(&|a, b| 2.0 * (a - b).abs() / (a + b)));
    out.push("IRA", edges(&|a, b| (a.powf(-0.5) - b.powf(-0.5)).powi(2)));
    out.push(
        "IRGA",
        edges(&|a, b| ((a + b) / (2.0 * (a * b).sqrt())).ln()),
    );
    out.push("IRB", edges(&|a, b| (a.sqrt() - b.sqrt()).powi(2)));

    // ---- 隣接次数和 S(u) = Σ_{v~u} d(v) ----
    let s: Vec<f64> = g
        .adj
        .iter()
        .map(|nb| nb.iter().map(|&(v, _)| d[v]).sum())
        .collect();
    let s_edges =
        |f: &dyn Fn(f64, f64) -> f64| -> f64 { g.bonds.iter().map(|b| f(s[b.a], s[b.b])).sum() };
    out.push("NeighborhoodZagreb1", s.iter().map(|x| x * x).sum());
    out.push("NeighborhoodZagreb2", s_edges(&|a, b| a * b));
    out.push("NeighborhoodForgotten", s.iter().map(|x| x.powi(3)).sum());
    out.push("NeighborhoodRandic", s_edges(&|a, b| (a * b).powf(-0.5)));
    out.push("NeighborhoodHarmonic", s_edges(&|a, b| 2.0 / (a + b)));
    out.push(
        "NeighborhoodSumConnectivity",
        s_edges(&|a, b| (a + b).powf(-0.5)),
    );
    out.push("ABC4", s_edges(&|a, b| ((a + b - 2.0) / (a * b)).sqrt()));
    out.push("GA5", s_edges(&|a, b| 2.0 * (a * b).sqrt() / (a + b)));
    out.push(
        "Sanskruti",
        s_edges(&|a, b| (a * b / (a + b - 2.0)).powi(3)),
    );

    let v_adj = g
        .bonds
        .iter()
        .filter(|b| g.z[b.a] != 1 && g.z[b.b] != 1)
        .count() as f64;
    out.push("VAdjMat", 1.0 + v_adj.log2());
    let hetero = g.z.iter().filter(|&&z| z != 6).count() as f64;
    out.push("fragCpx", (m * m - n * n + n).abs() + hetero / 100.0);
    out.push("Cyclomatic", m - n + super::counts::n_components(g) as f64);
}
