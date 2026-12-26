//! 3D 配座生成 (RUST_3D_PLAN.md)。距離幾何法 + 知識項。
//!
//! - C2: [`params`] 理想幾何パラメータ
//! - C3: [`bounds`] 境界行列
//! - C4/C5: 埋め込みと誤差最小化 (リトライつき)
//! - C6: [`stereo3d`] キラル体積・平面知識項と 3D 立体検証
//! - C7: [`uff`] UFF 力場による仕上げ最小化
//! - C8: [`embed_molecule`] 公開 API、[`molblock`] V2000 出力

pub mod bounds;
pub(crate) mod embed;
pub(crate) mod exp_torsions;
pub(crate) mod minimize;
pub mod molblock;
pub mod params;
pub(crate) mod stereo3d;
pub(crate) mod torsion_lib;
pub(crate) mod uff;

use crate::geometry::{SeededRng, Vec3};

/// 距離違反の最大値がこの値未満なら埋め込み成功とみなす (Å)。試行ごとに緩める。
pub(crate) const ACCEPT_MAX_VIOLATION: f64 = 0.08;

/// 体積拘束の満たし方 (悪い順)。
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Volumes {
    /// 立体中心の向きが違う
    Broken,
    /// 立体は合うが、平面のはずの原子が曲がっている (フラーレンなどでは避けられない)
    Bent,
    Good,
}

/// 1 回の埋め込み + 最小化。返り値は (座標, 最大距離違反, 体積拘束の満たし方)。
///
/// 4 次元で緩和してから 3 次元へ潰し、最後に 3 次元で仕上げる。
fn embed_once(
    field: &minimize::ErrorField<'_>,
    rng: &mut SeededRng,
    max_iter: usize,
) -> Option<(Vec<Vec3>, f64, Volumes)> {
    let bm = field.bounds;
    let mut x = embed::embed_4d(bm, rng)?;
    minimize::minimize_4d(field, &mut x, 0.05, 1.0, max_iter);
    minimize::minimize_4d(field, &mut x, 2.0, 0.5, max_iter);
    let mut coords: Vec<Vec3> = x
        .chunks_exact(4)
        .map(|c| Vec3::new(c[0], c[1], c[2]))
        .collect();
    minimize::minimize(field, &mut coords, max_iter);
    let mut maxv: f64 = 0.0;
    for i in 0..coords.len() {
        for j in (i + 1)..coords.len() {
            let d = coords[i].distance(coords[j]);
            maxv = maxv.max(d - bm.upper(i, j)).max(bm.lower(i, j) - d);
        }
    }
    let kept = |vc: &&minimize::VolumeConstraint| {
        let (v, _) = minimize::signed_volume_of(&coords, &vc.atoms);
        v >= vc.lower - 0.15 && v <= vc.upper + 0.15
    };
    let planar = |vc: &&minimize::VolumeConstraint| vc.lower < 0.0 && vc.upper > 0.0;
    let volumes = if field.volumes.iter().all(|vc| kept(&vc)) {
        Volumes::Good
    } else if field
        .volumes
        .iter()
        .filter(|vc| !planar(vc))
        .all(|vc| kept(&vc))
    {
        Volumes::Bent
    } else {
        Volumes::Broken
    };
    maxv.is_finite().then_some((coords, maxv, volumes))
}

/// 埋め込み + 最小化をリトライつきで行う内部ヘルパ。
/// 成功時は (座標, 最大距離違反)。試行ごとにシードを変えて再サンプリングする。
/// 受理できる座標が無ければ、体積拘束を最もよく満たす中で違反の小さい座標を返す
/// (歪んだ多環は理想角や平面の拘束を満たせないことがあり、仕上げは UFF に任せる)。
pub(crate) fn embed_and_refine(
    bm: &bounds::BoundsMatrix,
    volumes: &[minimize::VolumeConstraint],
    seed: u64,
    max_attempts: u32,
    max_iter: usize,
) -> Option<(Vec<Vec3>, f64)> {
    let field = minimize::ErrorField {
        bounds: bm,
        volumes: volumes.to_vec(),
    };
    let mut best: Option<(Vec<Vec3>, f64, Volumes)> = None;
    for attempt in 0..max_attempts {
        let mut rng = SeededRng::new(
            seed.wrapping_add(attempt as u64)
                .wrapping_mul(0x9E3779B97F4A7C15)
                .wrapping_add(attempt as u64),
        );
        let Some((coords, maxv, volumes)) = embed_once(&field, &mut rng, max_iter) else {
            continue;
        };
        if best
            .as_ref()
            .is_none_or(|b| volumes > b.2 || (volumes == b.2 && maxv < b.1))
        {
            best = Some((coords, maxv, volumes));
        }
        // 理想角の境界を満たせない歪んだ環や、鎖が触れ合う大きな分子で粘っても
        // 改善しないので、徐々に緩める。残りは UFF が解く
        let size = (bm.n as f64 / 150.0).max(1.0);
        let accept = ACCEPT_MAX_VIOLATION * (1.0 + (attempt as f64).powi(2) * size);
        if best
            .as_ref()
            .is_some_and(|b| b.2 == Volumes::Good && b.1 < accept)
        {
            break;
        }
    }
    best.map(|b| (b.0, b.1))
}

/// 各原子が属する連結成分の番号 (付加 H を含む全原子)。
pub(crate) fn component_of(g: &crate::graph::MoleculeGraph) -> Vec<usize> {
    let mut comp = vec![usize::MAX; g.atoms.len()];
    let mut n = 0;
    for start in 0..comp.len() {
        if comp[start] != usize::MAX {
            continue;
        }
        let mut stack = vec![start];
        while let Some(u) = stack.pop() {
            if comp[u] == usize::MAX {
                comp[u] = n;
                stack.extend(&g.adjacency[u]);
            }
        }
        n += 1;
    }
    comp
}

/// 成分どうしの隙間 (Å)。どの元素の組でも結合距離より遠い。
const COMPONENT_GAP: f64 = 6.0;

/// 成分を x 軸方向に並べ、互いに [`COMPONENT_GAP`] 離す。
fn lay_out_components(coords: &mut [Vec3], members: &[Vec<usize>]) {
    if members.len() < 2 {
        return;
    }
    let mut edge = 0.0;
    for m in members {
        let mean = m.iter().fold(Vec3::ZERO, |s, &i| s + coords[i]) / m.len() as f64;
        let left = m.iter().map(|&i| coords[i].x).fold(f64::MAX, f64::min);
        let shift = Vec3::new(edge - left, -mean.y, -mean.z);
        for &i in m {
            coords[i] = coords[i] + shift;
        }
        let right = m.iter().map(|&i| coords[i].x).fold(f64::MIN, f64::max);
        edge = right + COMPONENT_GAP;
    }
}

/// 配座生成のパラメータ。
#[derive(Debug, Clone)]
pub struct EmbedParams {
    /// 乱数シード (同一シード → 同一座標が API 契約)
    pub seed: u64,
    /// 距離行列の再サンプリング試行回数の上限
    pub max_attempts: u32,
    /// UFF 力場による仕上げ最小化 (C7) を行うか
    pub optimize: bool,
    /// ETKDG 実験トーション選好 (C10) を UFF 段に適用するか
    pub use_exp_torsions: bool,
}

impl Default for EmbedParams {
    fn default() -> Self {
        EmbedParams {
            seed: 0xC0FFEE,
            max_attempts: 30,
            optimize: true,
            use_exp_torsions: true,
        }
    }
}

/// 生成された配座 (全原子分の座標、付加 H を含む)。
#[derive(Debug, Clone)]
pub struct Conformer {
    pub coords: Vec<Vec3>,
}

/// 配座生成の失敗。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EmbedError {
    /// 試行回数内に受理可能な座標が得られなかった。
    /// 再現用にシードを含む。
    Failed { seed: u64, attempts: u32 },
}

impl std::fmt::Display for EmbedError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            EmbedError::Failed { seed, attempts } => {
                write!(
                    f,
                    "3D embedding failed after {attempts} attempts (seed {seed})"
                )
            }
        }
    }
}

impl std::error::Error for EmbedError {}

/// SMILES 由来の分子グラフから 3D 座標を生成する (距離幾何 + 知識項 + UFF)。
///
/// RDKit の `EmbedMolecule` に対応する。塩や水和物の各成分は別々に作り、
/// 離して並べる。
pub fn embed_molecule(
    g: &crate::graph::MoleculeGraph,
    params: &EmbedParams,
) -> Result<Conformer, EmbedError> {
    let g = &*g.with_coordination_rings();
    let bm = bounds::build_bounds(g);
    let volumes = stereo3d::build_volume_constraints(g);
    let comp = component_of(g);
    let mut members = vec![Vec::new(); comp.iter().max().map_or(0, |m| m + 1)];
    for (i, &c) in comp.iter().enumerate() {
        members[c].push(i);
    }
    let mut field = params
        .optimize
        .then(|| uff::build_uff(g, params.use_exp_torsions))
        .flatten();
    let iters = minimize::default_iterations(g.atoms.len());
    // 立体が崩れたり、かご型の骨格が絡まって結合が伸びたりしたら、シードを変えて
    // 作り直す。どうしても残るひずみは最も小さいものを採る
    // 作り直しが効くのは小さなかご型分子なので、大きい分子では深追いしない
    let max_rounds = if g.atoms.len() < 150 { 8 } else { 2 };
    // 立体が崩れたままなら別の分子になってしまうので、もう少し粘る
    const EXTRA_FOR_STEREO: u64 = 4;
    const WRONG_STEREO: f64 = 100.0;
    const GOOD_LENGTH: f64 = 0.08;
    let mut best: Option<(f64, Vec<Vec3>)> = None;
    for round in 0..max_rounds * EXTRA_FOR_STEREO {
        if round >= max_rounds && best.as_ref().is_some_and(|b| b.0 < WRONG_STEREO) {
            break;
        }
        let seed = params.seed.wrapping_add(round * 0x5EED);
        let mut coords = vec![Vec3::ZERO; g.atoms.len()];
        for m in &members {
            let mut local = vec![usize::MAX; g.atoms.len()];
            for (k, &i) in m.iter().enumerate() {
                local[i] = k;
            }
            let vols: Vec<_> = volumes
                .iter()
                .filter(|v| local[v.atoms[0]] != usize::MAX)
                .map(|v| minimize::VolumeConstraint {
                    atoms: v.atoms.map(|a| local[a]),
                    ..v.clone()
                })
                .collect();
            let (sub, _) =
                embed_and_refine(&bm.submatrix(m), &vols, seed, params.max_attempts, iters).ok_or(
                    EmbedError::Failed {
                        seed: params.seed,
                        attempts: params.max_attempts,
                    },
                )?;
            for (&i, c) in m.iter().zip(sub) {
                coords[i] = c;
            }
        }
        // UFF 仕上げ (C7): 最適化後に有限性と立体保存を検証し、
        // 問題があれば距離幾何の座標のまま使う
        let mut score = 0.0;
        if let Some(field) = &mut field {
            let mut opt = coords.clone();
            uff::optimize(field, &mut opt, iters);
            let finite = opt
                .iter()
                .all(|c| c.x.is_finite() && c.y.is_finite() && c.z.is_finite());
            if finite && stereo3d::stereo_ok(g, &opt) {
                coords = opt;
            }
            score = field.worst_length(&coords);
        }
        if !stereo3d::stereo_ok(g, &coords) {
            score += WRONG_STEREO;
        }
        if best.as_ref().is_none_or(|b| score < b.0) {
            best = Some((score, coords));
        }
        // ひずみ自体が構造に由来することも多いので、合格の基準は徐々に緩める
        let good = GOOD_LENGTH + 0.03 * round as f64;
        if best.as_ref().is_some_and(|b| b.0 < good) {
            break;
        }
    }
    let (_, mut coords) = best.expect("at least one round ran");
    lay_out_components(&mut coords, &members);
    Ok(Conformer { coords })
}

/// 実験トーションの収集結果 (検証ゲート用)。
pub fn exp_torsions_of(g: &crate::graph::MoleculeGraph) -> Vec<exp_torsions::ExpTorsion> {
    exp_torsions::collect_exp_torsions(g)
}

/// 各結合の UFF 平衡長 (検証ゲート用)。型付け不能な分子は None。
pub fn uff_bond_rest_lengths(g: &crate::graph::MoleculeGraph) -> Option<Vec<f64>> {
    uff::bond_rest_lengths(g)
}

/// 3D 座標が入力の立体指定 (R/S, E/Z) を全て再現しているか検証する。
pub fn verify_stereo_3d(g: &crate::graph::MoleculeGraph, conf: &Conformer) -> bool {
    stereo3d::stereo_ok(g, &conf.coords)
}
