//! 情報量に基づく指数。

use super::distance::eccentricities;
use super::mol::{Prop, TopoGraph};
use super::{Context, Out};
use std::collections::HashMap;
use std::hash::Hash;

/// 値ごとの出現数。
fn class_sizes<T: Hash + Eq>(items: impl IntoIterator<Item = T>) -> Vec<f64> {
    let mut m: HashMap<T, f64> = HashMap::new();
    for x in items {
        *m.entry(x).or_insert(0.0) += 1.0;
    }
    let mut v: Vec<f64> = m.into_values().collect();
    v.sort_by(f64::total_cmp); // 和の順序を固定して結果を決定的にする
    v
}

/// 重みを確率に正規化した Shannon エントロピー (bit)。
fn entropy(weights: &[f64]) -> f64 {
    let total: f64 = weights.iter().sum();
    -weights
        .iter()
        .filter(|&&w| w > 0.0)
        .map(|w| w / total * (w / total).log2())
        .sum::<f64>()
}

pub(super) fn calculate(ctx: &Context, out: &mut Out) {
    neighborhood(&ctx.full, out);
    let g = &ctx.heavy;
    distance_information(g, out);
    let magnitudes = characteristic_polynomial(g);
    let average = if magnitudes[0].is_nan() {
        f64::NAN
    } else {
        entropy(&magnitudes)
    };
    out.push("AvgIpc", average);
    out.push("Ipc", average * magnitudes.iter().sum::<f64>());
    out.push("BertzCT", bertz_ct(g));
}

/// 近傍情報量 (Basak): 半径 k の近傍が同じ原子を同値とみなす。
fn neighborhood(g: &TopoGraph, out: &mut Out) {
    let n = g.n as f64;
    let bond_sum: f64 = g.bonds.iter().map(|b| b.kekule).sum();
    for k in 0..=5 {
        let mut classes: HashMap<Vec<Vec<u16>>, (usize, f64)> = HashMap::new();
        for i in 0..g.n {
            let code = if k == 0 {
                vec![vec![g.z[i] as u16]]
            } else {
                neighborhood_code(g, i, k)
            };
            classes.entry(code).or_insert((i, 0.0)).1 += 1.0;
        }
        let mut classes: Vec<(usize, f64)> = classes.into_values().collect();
        classes.sort_by_key(|c| c.0);
        let weighted = |w: &dyn Fn(usize, f64) -> f64| -> f64 {
            -classes
                .iter()
                .map(|&(i, c)| w(i, c) * c / n * (c / n).log2())
                .sum::<f64>()
        };
        let ic = weighted(&|_, _| 1.0);
        out.push(format!("IC{k}"), ic);
        out.push(format!("TIC{k}"), n * ic);
        out.push(format!("SIC{k}"), ic / n.log2());
        out.push(format!("BIC{k}"), ic / bond_sum.log2());
        out.push(format!("CIC{k}"), n.log2() - ic);
        out.push(
            format!("MIC{k}"),
            weighted(&|i, _| Prop::Mass.of_element(g.z[i])),
        );
        out.push(format!("ZMIC{k}"), weighted(&|i, c| g.z[i] as f64 * c));
    }
}

/// 根から距離 k までの最短道 (途中で途切れるものを含む) を
/// (結合種, 原子番号, 次数) の列にした多重集合。
fn neighborhood_code(g: &TopoGraph, root: usize, k: usize) -> Vec<Vec<u16>> {
    fn go(
        g: &TopoGraph,
        d: &[f64],
        u: usize,
        k: usize,
        trail: &mut Vec<u16>,
        codes: &mut Vec<Vec<u16>>,
    ) {
        let len = trail.len();
        trail.extend([g.z[u] as u16, g.degree(u) as u16]);
        let mut leaf = true;
        if d[u] < k as f64 {
            for &(v, b) in &g.adj[u] {
                if d[v] == d[u] + 1.0 {
                    leaf = false;
                    trail.push((g.bonds[b].order * 2.0) as u16);
                    go(g, d, v, k, trail, codes);
                    trail.pop();
                }
            }
        }
        if leaf {
            codes.push(trail.clone());
        }
        trail.truncate(len);
    }
    let mut codes = Vec::new();
    go(g, g.dist().row(root), root, k, &mut Vec::new(), &mut codes);
    codes.sort();
    codes
}

/// Bonchev-Trinajstić 型・Balaban 型の情報指数。
fn distance_information(g: &TopoGraph, out: &mut Out) {
    let ok = g.connected;
    let n = g.n as f64;
    let m = g.m() as f64;
    let d = g.dist();
    let deg = g.degrees();
    let e = eccentricities(g);
    let xlog = |x: f64| if x > 0.0 { x * x.log2() } else { 0.0 };

    let pairs: Vec<f64> = d.upper().map(|(_, _, x)| x).collect();
    let n_pairs = pairs.len() as f64;
    let w: f64 = pairs.iter().sum();
    // 距離の等値性: 同じ距離の対を同値類とする
    let equality = entropy(&class_sizes(pairs.iter().map(|&x| x.to_bits())));
    out.push_if(ok, "MeanDistanceEqualityInfo", equality);
    out.push_if(ok, "TotalDistanceEqualityInfo", n_pairs * equality);
    // 距離の大きさ: Wiener 指数を各対の距離に分割する
    let magnitude = entropy(&pairs);
    out.push_if(ok, "MeanDistanceMagnitudeInfo", magnitude);
    out.push_if(ok, "TotalDistanceMagnitudeInfo", w * magnitude);

    let sizes = class_sizes(g.adj.iter().map(|a| a.len()));
    out.push("VertexDegreeEqualityInfo", entropy(&sizes));
    out.push("VertexDegreeMagnitudeInfo", entropy(&deg));
    let edge_classes = class_sizes(g.bonds.iter().map(|b| {
        let (x, y) = (g.degree(b.a), g.degree(b.b));
        (x.min(y), x.max(y))
    }));
    out.push("EdgeDegreeEqualityInfo", entropy(&edge_classes));
    let radial = class_sizes(e.iter().map(|x| x.to_bits()));
    out.push_if(ok, "RadialCentricInfo", entropy(&radial));
    out.push_if(ok, "EccentricityMagnitudeInfo", entropy(&e));
    let sigma = d.row_sums();
    let sigma_classes = class_sizes(sigma.iter().map(|x| x.to_bits()));
    out.push_if(ok, "DistanceDegreeEqualityInfo", entropy(&sigma_classes));
    out.push_if(ok, "DistanceDegreeMagnitudeInfo", entropy(&sigma));

    // Balaban & Balaban (1991) の局所頂点不変量 u, v, x, y と J 型の合成
    let y: Vec<f64> = (0..g.n)
        .map(|i| d.row(i).iter().map(|&x| xlog(x)).sum())
        .collect();
    let x: Vec<f64> = (0..g.n).map(|i| xlog(sigma[i]) - y[i]).collect();
    let u: Vec<f64> = (0..g.n).map(|i| x[i] / sigma[i]).collect();
    let v: Vec<f64> = (0..g.n).map(|i| xlog(sigma[i]) - u[i]).collect();
    for (name, s) in [("U", &u), ("V", &v), ("X", &x), ("Y", &y)] {
        let sum: f64 = g.bonds.iter().map(|b| (s[b.a] * s[b.b]).powf(-0.5)).sum();
        out.push_if(ok, format!("Balaban{name}"), m / (m - n + 2.0) * sum);
    }
}

/// 隣接行列の特性多項式の係数の絶対値 (最高次から)。
///
/// 係数は 100 原子程度で i128 を超え、浮動小数点では桁落ちで壊れるため、
/// Faddeev-LeVerrier 法を固定長の多倍長整数で厳密に行う (必要な演算は加算と
/// 小整数除算だけ)。計算量は O(n^4) 相当なので、上限を超える分子では NaN を返す。
fn characteristic_polynomial(g: &TopoGraph) -> Vec<f64> {
    const MAX_ATOMS: usize = 300;
    let n = g.n;
    if n > MAX_ATOMS {
        return vec![f64::NAN];
    }
    // 途中の行列要素は小行列式の和で、Hadamard の不等式から
    // 2^n · √Δ^n (Δ = 最大次数) 以下。トレースと符号の余裕に 32 bit 足す
    let max_degree = (0..n).map(|i| g.degree(i)).max().unwrap_or(0).max(1) as f64;
    let bits = n as f64 * (1.0 + 0.5 * max_degree.log2()) + 32.0;
    let w = bits as usize / 64 + 1; // 1 要素あたりの u64 数 (2 の補数、下位から)

    let mut coef = vec![1.0];
    let mut c = vec![0u64; w];
    c[0] = 1;
    let mut b = vec![0u64; n * n * w];
    for k in 1..=n {
        // B_k = A (B_{k-1} + c_{k-1} I)、c_k = -tr(B_k) / k
        for i in 0..n {
            let at = (i * n + i) * w;
            add_wide(&mut b[at..at + w], &c);
        }
        let mut next = vec![0u64; n * n * w];
        for (i, row) in next.chunks_exact_mut(n * w).enumerate() {
            for &(j, _) in &g.adj[i] {
                let source = &b[j * n * w..(j + 1) * n * w];
                for (x, y) in row.chunks_exact_mut(w).zip(source.chunks_exact(w)) {
                    add_wide(x, y);
                }
            }
        }
        b = next;
        let mut trace = vec![0u64; w];
        for i in 0..n {
            let at = (i * n + i) * w;
            add_wide(&mut trace, &b[at..at + w]);
        }
        let negative = trace[w - 1] >> 63 == 1;
        if negative {
            negate_wide(&mut trace);
        }
        // |tr| / k (割り切れる)
        let mut rem = 0u128;
        for limb in trace.iter_mut().rev() {
            let cur = rem << 64 | *limb as u128;
            *limb = (cur / k as u128) as u64;
            rem = cur % k as u128;
        }
        debug_assert_eq!(rem, 0);
        coef.push(
            trace
                .iter()
                .rev()
                .fold(0.0, |acc, &x| acc * 2f64.powi(64) + x as f64),
        );
        if !negative {
            negate_wide(&mut trace);
        }
        c = trace;
    }
    coef
}

fn add_wide(x: &mut [u64], y: &[u64]) {
    let mut carry = false;
    for (a, &b) in x.iter_mut().zip(y) {
        let (s, c1) = a.overflowing_add(b);
        let (s, c2) = s.overflowing_add(carry as u64);
        *a = s;
        carry = c1 | c2;
    }
}

fn negate_wide(x: &mut [u64]) {
    let mut carry = true;
    for a in x {
        let (s, c) = (!*a).overflowing_add(carry as u64);
        *a = s;
        carry = c;
    }
}

/// Bertz の複雑度指数 (RDKit の BertzCT と同じ定義)。
fn bertz_ct(g: &TopoGraph) -> f64 {
    const CUTOFF: usize = 100;
    if g.n < 2 {
        return 0.0;
    }
    // 結合次数加重距離のソート列が一致する原子を対称とみなす
    let d = g.weighted_dist(|b| 1.0 / b.order);
    let mut seen: HashMap<Vec<i64>, usize> = HashMap::new();
    let class: Vec<usize> = (0..g.n)
        .map(|i| {
            let mut row: Vec<i64> = d
                .row(i)
                .iter()
                .map(|x| (x.min(1e8) * 1e4).round() as i64)
                .collect();
            row.sort_unstable();
            row.truncate(CUTOFF);
            let next = seen.len();
            *seen.entry(row).or_insert(next)
        })
        .collect();

    let mut connections: HashMap<(usize, usize, usize), f64> = HashMap::new();
    for b in g.bonds.iter().filter(|b| b.order > 1.0) {
        let (x, y) = (class[b.a], class[b.b]);
        let key = (x.min(y), usize::MAX, x.max(y));
        *connections.entry(key).or_insert(0.0) += b.order * (b.order - 1.0) / 2.0;
    }
    for i in 0..g.n {
        for (t, &(j, bj)) in g.adj[i].iter().enumerate() {
            for &(k, bk) in &g.adj[i][t + 1..] {
                let (x, y) = (class[j], class[k]);
                let key = (x.min(y), class[i], x.max(y));
                *connections.entry(key).or_insert(0.0) += g.bonds[bj].order * g.bonds[bk].order;
            }
        }
    }
    let mut counts: Vec<f64> = connections.into_values().collect();
    counts.sort_by(f64::total_cmp);
    if counts.is_empty() {
        counts.push(1.0);
    }
    let total: f64 = counts.iter().sum();
    let elements = class_sizes(g.z.iter().copied());
    g.n as f64 * entropy(&elements) + total * (entropy(&counts) + total.log2())
}
