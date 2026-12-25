//! 距離誤差の最小化 (RUST_3D_PLAN.md C5)。
//!
//! 誤差関数:
//! - 距離項: 全原子対で境界違反の 2 乗 (d > upper → (d−upper)²、d < lower → (lower−d)²)
//! - キラル体積項: 4 近傍の符号付き体積を目標範囲に (C6 が拘束を供給)
//! - 平面項: sp2 まわり 4 点の符号付き体積 → 0 (C6 が供給)
//!
//! 最小化は L-BFGS + Armijo バックトラッキング直線探索。
//! 解析勾配を使う。

use crate::conformer::bounds::BoundsMatrix;
use crate::geometry::Vec3;

/// キラル体積拘束: 4 点の符号付き体積 (p1−p4)·((p2−p4)×(p3−p4)) を
/// [lower, upper] に収める。
#[derive(Debug, Clone)]
pub(crate) struct VolumeConstraint {
    pub atoms: [usize; 4],
    pub lower: f64,
    pub upper: f64,
    pub weight: f64,
}

/// 誤差関数の定義一式。
pub(crate) struct ErrorField<'a> {
    pub bounds: &'a BoundsMatrix,
    /// キラル体積 (符号固定) と平面 (lower=upper=0) の両方をこの形で持つ
    pub volumes: Vec<VolumeConstraint>,
}

/// 4 点の符号付き体積とその勾配。
pub(crate) fn signed_volume_of(p: &[Vec3], atoms: &[usize; 4]) -> (f64, [Vec3; 4]) {
    let (a, b, c, d) = (p[atoms[0]], p[atoms[1]], p[atoms[2]], p[atoms[3]]);
    let u1 = a - d;
    let u2 = b - d;
    let u3 = c - d;
    let v = u1.dot(u2.cross(u3));
    // ∂v/∂a = u2×u3, ∂v/∂b = u3×u1, ∂v/∂c = u1×u2, ∂v/∂d = −(和)
    let ga = u2.cross(u3);
    let gb = u3.cross(u1);
    let gc = u1.cross(u2);
    let gd = -(ga + gb + gc);
    (v, [ga, gb, gc, gd])
}

impl ErrorField<'_> {
    /// エネルギーと勾配 (座標の負方向が降下方向)。
    pub(crate) fn energy_and_grad(&self, coords: &[Vec3]) -> (f64, Vec<Vec3>) {
        let n = coords.len();
        let mut e = 0.0;
        let mut grad = vec![Vec3::ZERO; n];

        // 距離項
        for i in 0..n {
            for j in (i + 1)..n {
                let diff = coords[i] - coords[j];
                let d = diff.norm().max(1e-8);
                let lo = self.bounds.lower(i, j);
                let up = self.bounds.upper(i, j);
                let viol = if d > up {
                    d - up
                } else if d < lo {
                    d - lo // 負
                } else {
                    continue;
                };
                e += viol * viol;
                // ∂e/∂coords_i = 2 viol * (diff / d)
                let gi = diff * (2.0 * viol / d);
                grad[i] = grad[i] + gi;
                grad[j] = grad[j] - gi;
            }
        }

        // 体積項
        for vc in &self.volumes {
            let (v, gs) = signed_volume_of(coords, &vc.atoms);
            let viol = if v > vc.upper {
                v - vc.upper
            } else if v < vc.lower {
                v - vc.lower
            } else {
                continue;
            };
            e += vc.weight * viol * viol;
            let scale = 2.0 * vc.weight * viol;
            for (t, &ai) in vc.atoms.iter().enumerate() {
                grad[ai] = grad[ai] + gs[t] * scale;
            }
        }
        (e, grad)
    }
}

/// 距離幾何の誤差最小化に適した反復数の既定値。
pub(crate) fn default_iterations(n_atoms: usize) -> usize {
    (200 * n_atoms).max(1000)
}

/// L-BFGS による誤差最小化。最終エネルギーを返す。
pub(crate) fn minimize(field: &ErrorField<'_>, coords: &mut [Vec3], max_iter: usize) -> f64 {
    minimize_with(&|c: &[Vec3]| field.energy_and_grad(c), coords, max_iter)
}

/// 任意のエネルギー関数に対する最小化 (UFF (C7) と共用)。
pub(crate) fn minimize_with<F>(f: &F, coords: &mut [Vec3], max_iter: usize) -> f64
where
    F: Fn(&[Vec3]) -> (f64, Vec<Vec3>),
{
    let mut x: Vec<f64> = coords.iter().flat_map(|c| [c.x, c.y, c.z]).collect();
    let mut pts = coords.to_vec();
    let e = lbfgs(
        &mut |x: &[f64], g: &mut [f64]| {
            for (p, c) in pts.iter_mut().zip(x.chunks_exact(3)) {
                *p = Vec3::new(c[0], c[1], c[2]);
            }
            let (e, grad) = f(&pts);
            for (o, v) in g.chunks_exact_mut(3).zip(&grad) {
                o[0] = v.x;
                o[1] = v.y;
                o[2] = v.z;
            }
            e
        },
        &mut x,
        max_iter,
        1e-6,
        3,
    );
    for (p, c) in coords.iter_mut().zip(x.chunks_exact(3)) {
        *p = Vec3::new(c[0], c[1], c[2]);
    }
    e
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// L-BFGS (記憶 8) + Armijo バックトラッキング。1 反復の原子変位は 0.5 Å まで。
/// 勾配が十分小さいか、1 反復の相対的な下がり方が 5 回続けて `tol` 未満なら止まる。
/// `x` は `dim` 成分ずつの原子座標。最終エネルギーを返す。
pub(crate) fn lbfgs(
    f: &mut dyn FnMut(&[f64], &mut [f64]) -> f64,
    x: &mut [f64],
    max_iter: usize,
    tol: f64,
    dim: usize,
) -> f64 {
    const MEMORY: usize = 8;
    const MAX_STEP: f64 = 0.5;
    let n = x.len();
    if n == 0 {
        return 0.0;
    }
    let mut g = vec![0.0; n];
    let mut e = f(x, &mut g);
    let mut trial = vec![0.0; n];
    let mut g_new = vec![0.0; n];
    let mut hist: std::collections::VecDeque<(Vec<f64>, Vec<f64>, f64)> = Default::default();
    let mut stalled = 0;
    for _ in 0..max_iter {
        if dot(&g, &g) < 1e-8 {
            break;
        }
        // 二重ループ再帰で探索方向 d = −H g
        let mut d: Vec<f64> = g.iter().map(|v| -v).collect();
        let mut alphas = Vec::with_capacity(hist.len());
        for (s, y, rho) in hist.iter().rev() {
            let a = rho * dot(s, &d);
            d.iter_mut().zip(y).for_each(|(d, y)| *d -= a * y);
            alphas.push(a);
        }
        if let Some((_, y, rho)) = hist.back() {
            let gamma = 1.0 / (rho * dot(y, y));
            d.iter_mut().for_each(|v| *v *= gamma);
        }
        for ((s, y, rho), a) in hist.iter().zip(alphas.iter().rev()) {
            let b = rho * dot(y, &d);
            d.iter_mut().zip(s).for_each(|(d, s)| *d += (a - b) * s);
        }
        let mut slope = dot(&g, &d);
        if slope >= 0.0 {
            hist.clear();
            d.iter_mut().zip(&g).for_each(|(d, g)| *d = -g);
            slope = -dot(&g, &g);
        }
        let longest = d
            .chunks_exact(dim)
            .map(|c| dot(c, c))
            .fold(0.0f64, f64::max)
            .sqrt();
        let mut alpha = (MAX_STEP / longest.max(1e-300)).min(1.0);
        if hist.is_empty() {
            alpha = alpha.min(0.1 / longest.max(1e-300));
        }
        let mut accepted = None;
        for _ in 0..30 {
            for ((t, x), d) in trial.iter_mut().zip(x.iter()).zip(&d) {
                *t = x + alpha * d;
            }
            let et = f(&trial, &mut g_new);
            if et <= e + 1e-4 * alpha * slope {
                accepted = Some(et);
                break;
            }
            alpha *= 0.4;
        }
        let Some(et) = accepted else {
            if hist.is_empty() {
                break; // 最急降下でも下がらない
            }
            hist.clear();
            continue;
        };
        let s: Vec<f64> = trial.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = g_new.iter().zip(&g).map(|(a, b)| a - b).collect();
        let sy = dot(&s, &y);
        if sy > 1e-12 {
            if hist.len() == MEMORY {
                hist.pop_front();
            }
            hist.push_back((s, y, 1.0 / sy));
        }
        x.copy_from_slice(&trial);
        std::mem::swap(&mut g, &mut g_new);
        let gain = e - et;
        e = et;
        stalled = if gain < tol * e.abs().max(1e-3) {
            stalled + 1
        } else {
            0
        };
        if stalled >= 5 {
            break;
        }
    }
    e
}

/// 4 次元の距離幾何の誤差場。余分な 1 次元があると、3 次元では越えられない
/// 立体中心や環の裏返りを通り抜けられる (RDKit と同じ手法)。
/// `w4` で 4 番目の座標を 0 へ引き戻し、`wv` で体積項の重みを変える。
pub(crate) fn minimize_4d(
    field: &ErrorField<'_>,
    x: &mut [f64],
    w4: f64,
    wv: f64,
    max_iter: usize,
) -> f64 {
    let n = field.bounds.n;
    // i<j の (下限, 上限, 下限², 上限²) を並べておく
    let mut lim = Vec::with_capacity(n * n / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            let (lo, up) = (field.bounds.lower(i, j), field.bounds.upper(i, j));
            lim.push([lo, up, lo * lo, up * up]);
        }
    }
    lbfgs(
        &mut |x: &[f64], g: &mut [f64]| {
            g.fill(0.0);
            let mut e = 0.0;
            let mut k = 0;
            for i in 0..n {
                let xi = [x[4 * i], x[4 * i + 1], x[4 * i + 2], x[4 * i + 3]];
                let mut gi = [0.0; 4];
                for (xj, gj) in x[4 * (i + 1)..]
                    .chunks_exact(4)
                    .zip(g[4 * (i + 1)..].chunks_exact_mut(4))
                {
                    let [lo, up, lo2, up2] = lim[k];
                    k += 1;
                    let df = [xi[0] - xj[0], xi[1] - xj[1], xi[2] - xj[2], xi[3] - xj[3]];
                    let d2 = df[0] * df[0] + df[1] * df[1] + df[2] * df[2] + df[3] * df[3];
                    if d2 >= lo2 && d2 <= up2 {
                        continue;
                    }
                    let d = d2.sqrt().max(1e-8);
                    let viol = if d > up { d - up } else { d - lo };
                    e += viol * viol;
                    let c = 2.0 * viol / d;
                    for t in 0..4 {
                        gi[t] += c * df[t];
                        gj[t] -= c * df[t];
                    }
                }
                e += w4 * xi[3] * xi[3];
                gi[3] += 2.0 * w4 * xi[3];
                for t in 0..4 {
                    g[4 * i + t] += gi[t];
                }
            }
            for vc in &field.volumes {
                let p = vc
                    .atoms
                    .map(|a| Vec3::new(x[4 * a], x[4 * a + 1], x[4 * a + 2]));
                let (v, gs) = signed_volume_of(&p, &[0, 1, 2, 3]);
                let viol = v - v.clamp(vc.lower, vc.upper);
                if viol == 0.0 {
                    continue;
                }
                let w = vc.weight * wv;
                e += w * viol * viol;
                for (&a, gv) in vc.atoms.iter().zip(&gs) {
                    g[4 * a] += 2.0 * w * viol * gv.x;
                    g[4 * a + 1] += 2.0 * w * viol * gv.y;
                    g[4 * a + 2] += 2.0 * w * viol * gv.z;
                }
            }
            e
        },
        x,
        max_iter,
        1e-3,
        4,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformer::bounds::build_bounds;
    use crate::graph::build_molecule_graph;

    /// 埋め込み + 距離最小化のスモーク。結合長が理想に近づくこと。
    #[test]
    fn minimization_restores_bond_lengths() {
        for smi in ["CC", "CCO", "c1ccccc1", "C1CCCCC1", "CC(C)C", "CCCCCC"] {
            let g = build_molecule_graph(smi).unwrap();
            let bm = build_bounds(&g);
            let iters = default_iterations(g.atoms.len());
            let (coords, maxv) =
                crate::conformer::embed_and_refine(&bm, &[], 11, 10, iters).expect("refine");
            assert!(maxv < crate::conformer::ACCEPT_MAX_VIOLATION);
            // 全結合が境界の ±0.1 Å 以内
            for b in &g.bonds {
                let d = coords[b.begin_idx].distance(coords[b.end_idx]);
                let lo = bm.lower(b.begin_idx, b.end_idx);
                let up = bm.upper(b.begin_idx, b.end_idx);
                assert!(
                    d > lo - 0.1 && d < up + 0.1,
                    "{smi}: bond ({},{}) = {d:.3}, bounds [{lo:.3},{up:.3}]",
                    b.begin_idx,
                    b.end_idx
                );
            }
        }
    }

    /// ベンゼンの粗い平面性。面外変位は距離に二次でしか効かないため、
    /// 境界のみでは強く拘束できない (厳密な平面性は C6 の平面項が担保する)。
    #[test]
    fn benzene_is_roughly_planar_from_bounds_alone() {
        let g = build_molecule_graph("c1ccccc1").unwrap();
        let bm = build_bounds(&g);
        let iters = default_iterations(g.atoms.len());
        let (coords, _) =
            crate::conformer::embed_and_refine(&bm, &[], 3, 10, iters).expect("refine");
        // 環炭素 6 つの最小二乗平面からの RMS
        let ring: Vec<Vec3> = coords[..6].to_vec();
        let centroid = ring.iter().fold(Vec3::ZERO, |a, &b| a + b) / 6.0;
        // 慣性テンソルの最小固有ベクトル = 法線
        let mut m = [0.0f64; 9];
        for p in &ring {
            let r = *p - centroid;
            let v = [r.x, r.y, r.z];
            for a in 0..3 {
                for b in 0..3 {
                    m[a * 3 + b] += v[a] * v[b];
                }
            }
        }
        let (_, vecs) = crate::geometry::jacobi_eigen(&m, 3);
        let normal = Vec3::new(vecs[2][0], vecs[2][1], vecs[2][2]);
        let rms = (ring
            .iter()
            .map(|p| (*p - centroid).dot(normal).powi(2))
            .sum::<f64>()
            / 6.0)
            .sqrt();
        assert!(rms < 0.3, "benzene planarity rms = {rms}");
    }

    /// E/Z 境界ピンが座標に反映される。
    #[test]
    fn ez_geometry_realized() {
        // E-2-ブテン: 末端炭素は遠い
        let g = build_molecule_graph("C/C=C/C").unwrap();
        let bm = build_bounds(&g);
        let iters = default_iterations(g.atoms.len());
        let (coords, _) =
            crate::conformer::embed_and_refine(&bm, &[], 5, 10, iters).expect("refine");
        let d_e = coords[0].distance(coords[3]);
        assert!(d_e > 3.5, "E-butene C1-C4 = {d_e}");

        // Z-2-ブテン: 近い
        let g = build_molecule_graph("C/C=C\\C").unwrap();
        let bm = build_bounds(&g);
        let (coords, _) =
            crate::conformer::embed_and_refine(&bm, &[], 5, 10, iters).expect("refine");
        let d_z = coords[0].distance(coords[3]);
        assert!(d_z < 3.3, "Z-butene C1-C4 = {d_z}");
    }
}
