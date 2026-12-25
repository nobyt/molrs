//! 距離幾何の埋め込み (RUST_3D_PLAN.md C4)。
//!
//! 境界行列の範囲内で距離行列をランダムにサンプリングし、
//! 古典的 MDS (二重中心化した計量行列の固有分解) で 4 次元の初期座標を得る。
//! サンプリングされた距離集合は一般に 3 次元に埋め込み可能とは限らないので、
//! ここで得るのはあくまで初期値であり、C5 の誤差最小化で整える。

use crate::conformer::bounds::BoundsMatrix;
use crate::geometry::{jacobi_eigen, SeededRng};

/// 境界内サンプリング + 計量行列埋め込みで 4 次元の初期座標 (4 成分 × 原子) を作る。
/// 最大固有値が正でない (縮退した) 場合は None。
pub(crate) fn embed_4d(bm: &BoundsMatrix, rng: &mut SeededRng) -> Option<Vec<f64>> {
    let n = bm.n;
    if n <= 1 {
        return Some(vec![0.0; 4 * n]);
    }

    // 距離の 2 乗行列をサンプリング
    let mut d2 = vec![0.0f64; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = rng.uniform(bm.lower(i, j), bm.upper(i, j));
            d2[i * n + j] = d * d;
            d2[j * n + i] = d * d;
        }
    }

    // 古典的 MDS: G = -1/2 J D² J (二重中心化)
    let row_mean: Vec<f64> = d2
        .chunks_exact(n)
        .map(|r| r.iter().sum::<f64>() / n as f64)
        .collect();
    let total_mean = row_mean.iter().sum::<f64>() / n as f64;
    let mut gmat = d2;
    for i in 0..n {
        for j in 0..n {
            gmat[i * n + j] = -0.5 * (gmat[i * n + j] - row_mean[i] - row_mean[j] + total_mean);
        }
    }

    let (vals, vecs) = top_eigen(&gmat, n, rng);
    if vals[0] <= 1e-9 {
        return None; // 完全に縮退 (通常は起きない)
    }
    let mut x = vec![0.0; 4 * n];
    for t in 0..4 {
        for i in 0..n {
            x[4 * i + t] = match vals.get(t) {
                Some(&l) if l > 1e-6 => l.sqrt() * vecs[t][i],
                // 固有値が足りない軸は小さな乱数で埋め、平面への閉じ込めを避ける
                _ => rng.uniform(-0.1, 0.1),
            };
        }
    }
    Some(x)
}

/// 上位 (最大 4) 固有対。小さい行列は Jacobi、大きい行列は部分空間反復の近似値。
/// 初期座標にしか使わないので、反復は粗くてよい。
fn top_eigen(m: &[f64], n: usize, rng: &mut SeededRng) -> (Vec<f64>, Vec<Vec<f64>>) {
    if n <= 24 {
        return jacobi_eigen(m, n);
    }
    const BLOCK: usize = 8;
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let orthonormalize = |q: &mut Vec<Vec<f64>>| {
        for a in 0..q.len() {
            let (done, rest) = q.split_at_mut(a);
            let v = &mut rest[0];
            for u in done.iter() {
                let c = dot(u, v);
                v.iter_mut().zip(u).for_each(|(v, u)| *v -= c * u);
            }
            let norm = dot(v, v).sqrt().max(1e-300);
            v.iter_mut().for_each(|v| *v /= norm);
        }
    };
    let apply = |q: &[Vec<f64>]| -> Vec<Vec<f64>> {
        q.iter()
            .map(|v| m.chunks_exact(n).map(|r| dot(r, v)).collect())
            .collect()
    };
    let mut q: Vec<Vec<f64>> = (0..BLOCK)
        .map(|_| (0..n).map(|_| rng.uniform(-1.0, 1.0)).collect())
        .collect();
    orthonormalize(&mut q);
    for _ in 0..20 {
        q = apply(&q);
        orthonormalize(&mut q);
    }
    // 部分空間内で対角化 (Rayleigh–Ritz)
    let mq = apply(&q);
    let mut small = vec![0.0; BLOCK * BLOCK];
    for a in 0..BLOCK {
        for b in a..BLOCK {
            let v = dot(&q[a], &mq[b]);
            small[a * BLOCK + b] = v;
            small[b * BLOCK + a] = v;
        }
    }
    let (vals, w) = jacobi_eigen(&small, BLOCK);
    let vecs = w
        .iter()
        .take(4)
        .map(|w| {
            (0..n)
                .map(|i| (0..BLOCK).map(|b| w[b] * q[b][i]).sum())
                .collect()
        })
        .collect();
    (vals, vecs)
}

/// [`embed_4d`] の最初の 3 成分。
#[cfg(test)]
pub(crate) fn embed_from_bounds(
    bm: &BoundsMatrix,
    rng: &mut SeededRng,
) -> Option<Vec<crate::geometry::Vec3>> {
    embed_4d(bm, rng).map(|x| {
        x.chunks_exact(4)
            .map(|c| crate::geometry::Vec3::new(c[0], c[1], c[2]))
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformer::bounds::build_bounds;
    use crate::graph::build_molecule_graph;

    #[test]
    fn embedding_produces_finite_coords() {
        for smi in ["CC", "c1ccccc1", "CCCC", "C1CCCCC1"] {
            let g = build_molecule_graph(smi).unwrap();
            let bm = build_bounds(&g);
            let mut rng = SeededRng::new(1);
            let coords = embed_from_bounds(&bm, &mut rng).expect("embeds");
            assert_eq!(coords.len(), g.atoms.len());
            for c in &coords {
                assert!(c.x.is_finite() && c.y.is_finite() && c.z.is_finite());
            }
            // 原子が全部同一点に潰れていない
            let spread: f64 = coords
                .iter()
                .map(|c| c.distance(coords[0]))
                .fold(0.0, f64::max);
            assert!(spread > 0.5, "{smi}: spread = {spread}");
        }
    }

    #[test]
    fn embedding_is_deterministic() {
        let g = build_molecule_graph("CCO").unwrap();
        let bm = build_bounds(&g);
        let a = embed_from_bounds(&bm, &mut SeededRng::new(7)).unwrap();
        let b = embed_from_bounds(&bm, &mut SeededRng::new(7)).unwrap();
        assert_eq!(a.len(), b.len());
        for (p, q) in a.iter().zip(&b) {
            assert_eq!(p, q);
        }
    }
}
