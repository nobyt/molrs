//! 依存なしの密行列と実対称固有値分解。

use std::ops::{Index, IndexMut};

/// n×n 密行列 (行優先)。
#[derive(Debug, Clone)]
pub(super) struct Matrix {
    pub n: usize,
    data: Vec<f64>,
}

impl Matrix {
    pub fn zeros(n: usize) -> Matrix {
        Matrix::filled(n, 0.0)
    }

    pub fn filled(n: usize, v: f64) -> Matrix {
        Matrix {
            n,
            data: vec![v; n * n],
        }
    }

    pub fn row(&self, i: usize) -> &[f64] {
        &self.data[i * self.n..(i + 1) * self.n]
    }

    pub fn row_mut(&mut self, i: usize) -> &mut [f64] {
        &mut self.data[i * self.n..(i + 1) * self.n]
    }

    pub fn set_sym(&mut self, i: usize, j: usize, v: f64) {
        self[(i, j)] = v;
        self[(j, i)] = v;
    }

    pub fn row_sums(&self) -> Vec<f64> {
        (0..self.n).map(|i| self.row(i).iter().sum()).collect()
    }

    pub fn trace(&self) -> f64 {
        (0..self.n).map(|i| self[(i, i)]).sum()
    }

    /// i < j の要素を順に返す。
    pub fn upper(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        (0..self.n).flat_map(move |i| (i + 1..self.n).map(move |j| (i, j, self[(i, j)])))
    }

    pub fn is_finite(&self) -> bool {
        self.data.iter().all(|v| v.is_finite())
    }

    /// 非対角要素を写像し、対角を 0 にした行列。
    pub fn map_off_diagonal(&self, f: impl Fn(f64) -> f64) -> Matrix {
        let mut m = Matrix::zeros(self.n);
        for i in 0..self.n {
            for j in 0..self.n {
                if i != j {
                    m[(i, j)] = f(self[(i, j)]);
                }
            }
        }
        m
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.data[i * self.n + j]
    }
}

impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.data[i * self.n + j]
    }
}

/// 固有値 (昇順) と固有ベクトル (`vectors` の列 k が `values[k]` に対応)。
#[derive(Debug, Clone)]
pub(super) struct Eigen {
    pub values: Vec<f64>,
    pub vectors: Matrix,
}

impl Eigen {
    pub fn min(&self) -> f64 {
        self.values.first().copied().unwrap_or(f64::NAN)
    }

    pub fn max(&self) -> f64 {
        self.values.last().copied().unwrap_or(f64::NAN)
    }

    /// 最大固有値の固有ベクトル。
    pub fn leading_vector(&self) -> Vec<f64> {
        let n = self.vectors.n;
        (0..n).map(|i| self.vectors[(i, n - 1)]).collect()
    }
}

/// 実対称行列の固有分解 (Householder 三重対角化 + 陰的 QL、EISPACK tred2/tql2)。
/// 非有限要素を含む行列や収束失敗時は全て NaN を返す。
#[allow(clippy::needless_range_loop)] // 複数の配列を同じ添字で走査する
pub(super) fn sym_eigen(a: &Matrix) -> Eigen {
    let n = a.n;
    let failed = || Eigen {
        values: vec![f64::NAN; n],
        vectors: Matrix::filled(n, f64::NAN),
    };
    if !a.is_finite() {
        return failed();
    }
    if n == 0 {
        return failed();
    }
    let mut v = a.clone();
    let mut d = v.row(n - 1).to_vec();
    let mut e = vec![0.0; n];

    // ---- 三重対角化 ----
    for i in (1..n).rev() {
        let scale: f64 = d[..i].iter().map(|x| x.abs()).sum();
        let mut h = 0.0;
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[(i - 1, j)];
                v[(i, j)] = 0.0;
                v[(j, i)] = 0.0;
            }
        } else {
            for x in &mut d[..i] {
                *x /= scale;
                h += *x * *x;
            }
            let f = d[i - 1];
            let g = if f > 0.0 { -h.sqrt() } else { h.sqrt() };
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            e[..i].fill(0.0);
            for j in 0..i {
                let f = d[j];
                v[(j, i)] = f;
                let mut g = e[j] + v[(j, j)] * f;
                for k in j + 1..i {
                    g += v[(k, j)] * d[k];
                    e[k] += v[(k, j)] * f;
                }
                e[j] = g;
            }
            let mut f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            for j in 0..i {
                let (f, g) = (d[j], e[j]);
                for k in j..i {
                    v[(k, j)] -= f * e[k] + g * d[k];
                }
                d[j] = v[(i - 1, j)];
                v[(i, j)] = 0.0;
            }
        }
        d[i] = h;
    }
    for i in 0..n - 1 {
        v[(n - 1, i)] = v[(i, i)];
        v[(i, i)] = 1.0;
        let h = d[i + 1];
        if h != 0.0 {
            for k in 0..=i {
                d[k] = v[(k, i + 1)] / h;
            }
            let mut g = vec![0.0; i + 1];
            for k in 0..=i {
                let row = v.row(k);
                let f = row[i + 1];
                for (g, x) in g.iter_mut().zip(row) {
                    *g += f * x;
                }
            }
            for k in 0..=i {
                let f = d[k];
                for (x, g) in v.row_mut(k).iter_mut().zip(&g) {
                    *x -= g * f;
                }
            }
        }
        for k in 0..=i {
            v[(k, i + 1)] = 0.0;
        }
    }
    for j in 0..n {
        d[j] = v[(n - 1, j)];
        v[(n - 1, j)] = 0.0;
    }
    v[(n - 1, n - 1)] = 1.0;

    // ---- 陰的 QL ----
    // 固有ベクトルを行に持つ転置形にして、回転を連続メモリ上で行う
    for i in 0..n {
        for j in 0..i {
            let (x, y) = (v[(i, j)], v[(j, i)]);
            v[(i, j)] = y;
            v[(j, i)] = x;
        }
    }
    e.rotate_left(1);
    e[n - 1] = 0.0;
    let mut f = 0.0;
    let mut tst1: f64 = 0.0;
    for l in 0..n {
        tst1 = tst1.max(d[l].abs() + e[l].abs());
        let m = (l..n)
            .find(|&m| e[m].abs() <= f64::EPSILON * tst1)
            .unwrap_or(n - 1);
        if m > l {
            let mut iter = 0;
            loop {
                iter += 1;
                if iter > 100 {
                    return failed();
                }
                let g = d[l];
                let mut p = (d[l + 1] - g) / (2.0 * e[l]);
                let mut r = p.hypot(1.0);
                if p < 0.0 {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let h = g - d[l];
                for x in &mut d[l + 2..n] {
                    *x -= h;
                }
                f += h;
                p = d[m];
                let (mut c, mut c2, mut c3) = (1.0, 1.0, 1.0);
                let el1 = e[l + 1];
                let (mut s, mut s2) = (0.0, 0.0);
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    let g = c * e[i];
                    let h = c * p;
                    r = p.hypot(e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    let (head, tail) = v.data.split_at_mut((i + 1) * n);
                    for (x, y) in head[i * n..].iter_mut().zip(&mut tail[..n]) {
                        let h = *y;
                        *y = s * *x + c * h;
                        *x = c * *x - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if e[l].abs() <= f64::EPSILON * tst1 {
                    break;
                }
            }
        }
        d[l] += f;
        e[l] = 0.0;
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| d[i].total_cmp(&d[j]));
    let mut vectors = Matrix::zeros(n);
    for (k, &src) in order.iter().enumerate() {
        for i in 0..n {
            vectors[(i, k)] = v[(src, i)];
        }
    }
    Eigen {
        values: order.iter().map(|&i| d[i]).collect(),
        vectors,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconstructs_matrix() {
        // 擬似乱数の対称行列で A = V Λ V^T と V^T V = I を確認
        for n in [1usize, 2, 3, 7, 25] {
            let mut a = Matrix::zeros(n);
            let mut s = 12345u64;
            for i in 0..n {
                for j in i..n {
                    s = s
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    // 縮退も混ぜるため小さな整数にする
                    a.set_sym(i, j, ((s >> 40) % 5) as f64 - 2.0);
                }
            }
            let e = sym_eigen(&a);
            assert!(e.values.windows(2).all(|w| w[0] <= w[1]));
            for i in 0..n {
                for j in 0..n {
                    let r: f64 = (0..n)
                        .map(|k| e.vectors[(i, k)] * e.values[k] * e.vectors[(j, k)])
                        .sum();
                    let o: f64 = (0..n).map(|k| e.vectors[(k, i)] * e.vectors[(k, j)]).sum();
                    assert!((r - a[(i, j)]).abs() < 1e-10, "n={n} ({i},{j})");
                    assert!((o - f64::from(i == j)).abs() < 1e-10);
                }
            }
        }
    }
}
