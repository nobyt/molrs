//! 2D 自己相関 (Moreau-Broto / Moran / Geary) と Gálvez の位相電荷指数。

use super::mol::{Prop, TopoGraph};
use super::{Context, Out};

const MAX_LAG: usize = 8;

pub(super) fn calculate(ctx: &Context, out: &mut Out) {
    for prop in Prop::ALL {
        autocorrelation(&ctx.full, prop, out);
    }
    topological_charge(&ctx.heavy, out);
}

fn autocorrelation(g: &TopoGraph, prop: Prop, out: &mut Out) {
    let p = prop.suffix();
    let x = prop.values(g);
    let n = g.n as f64;
    let mean = x.iter().sum::<f64>() / n;
    // ラグ 0 は原子自身、ラグ k は距離 k の非順序対
    let mut pairs = [0.0; MAX_LAG + 1];
    let mut raw = [0.0; MAX_LAG + 1];
    let mut centered = [0.0; MAX_LAG + 1];
    let mut squared_diff = [0.0; MAX_LAG + 1];
    for &v in &x {
        pairs[0] += 1.0;
        raw[0] += v * v;
        centered[0] += (v - mean).powi(2);
    }
    for (i, j, d) in g.dist().upper() {
        if d <= MAX_LAG as f64 {
            let k = d as usize;
            pairs[k] += 1.0;
            raw[k] += x[i] * x[j];
            centered[k] += (x[i] - mean) * (x[j] - mean);
            squared_diff[k] += (x[i] - x[j]).powi(2);
        }
    }
    for k in 0..=MAX_LAG {
        // 対のないラグの NaN 特性が 0 に化けないよう、特性の欠測を伝播させる
        let guard = mean * 0.0;
        out.push(format!("ATS{k}{p}"), raw[k] + guard);
        out.push(format!("AATS{k}{p}"), raw[k] / pairs[k] + guard);
        out.push(format!("ATSC{k}{p}"), centered[k] + guard);
        out.push(format!("AATSC{k}{p}"), centered[k] / pairs[k] + guard);
    }
    // 全原子の特性が等しいとき分散は (丸め誤差を除き) 0 で、係数は未定義
    let defined = centered[0] > 1e-20 * raw[0];
    for k in 1..=MAX_LAG {
        let moran = n * centered[k] / pairs[k] / centered[0];
        let geary = squared_diff[k] / (2.0 * pairs[k]) / (centered[0] / (n - 1.0));
        out.push_if(defined, format!("MATS{k}{p}"), moran);
        out.push_if(defined, format!("GATS{k}{p}"), geary);
    }
}

/// 位相電荷: CT_ij = m_ij - m_ji、M = A·D^(-2)。
fn topological_charge(g: &TopoGraph, out: &mut Out) {
    const MAX: usize = 10;
    let d = g.dist();
    let m = |i: usize, j: usize| -> f64 {
        g.adj[i]
            .iter()
            .filter(|&&(k, _)| k != j)
            .map(|&(k, _)| d[(k, j)].powi(-2))
            .sum()
    };
    let mut sum = [0.0; MAX + 1];
    let mut count = [0.0; MAX + 1];
    for (i, j, x) in d.upper() {
        if x <= MAX as f64 {
            sum[x as usize] += (m(i, j) - m(j, i)).abs();
            count[x as usize] += 1.0;
        }
    }
    let mut total = 0.0;
    for k in 1..=MAX {
        let mean = if count[k] > 0.0 {
            sum[k] / count[k]
        } else {
            0.0
        };
        total += mean;
        out.push(format!("GGI{k}"), sum[k]);
        out.push(format!("JGI{k}"), mean);
    }
    out.push("JGT10", total);
}
