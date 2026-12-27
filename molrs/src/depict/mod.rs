//! 2D 構造式描画 (depict)。
//!
//! IUPAC Recommendations 2008 (構造式の図示、GR 規則) と 2006 (立体配置の
//! 図示) に従って 2D 座標を生成し、SVG / PNG / 2D MOL として出力する。
//! 計画: RUST_2D_PLAN.md
//!
//! パイプラインは 2 段で、既存の 3D (embed → optimize) と同型:
//! 1. [`compute_coords_2d`]: 結合長 = 1.0 の無次元レイアウト座標を生成
//! 2. [`to_svg`] / [`to_png`] / [`to_mol_block_2d`]: [`Style`] でスケールして描画
//!
//! スタイル ([`Style`]) は ChemDraw 語彙のパラメータ集合で、
//! IUPAC 既定 / ACS 1996 / Nature / RSC / Wiley のプリセットを持つ。
//! 芳香環を円で描くには [`Style::with_aromatic_circles`] を使う。

pub(crate) mod alias;
pub(crate) mod aromatic;
pub(crate) mod cage;
pub(crate) mod chain_layout;
pub(crate) mod collide;
pub(crate) mod cx;
pub(crate) mod decor;
pub(crate) mod glyph;
mod label;
pub(crate) mod macrocycle;
pub mod molblock2d;
pub(crate) mod orient;
pub(crate) mod place;
pub mod png;
pub mod point2;
pub(crate) mod project;
pub(crate) mod ring_layout;
pub(crate) mod ring_opt;
pub mod stereo2d;
pub mod style;
pub(crate) mod substituent;
pub mod svg;

pub use molblock2d::to_mol_block_2d;
pub use png::to_png;
pub use point2::Point2;
pub use stereo2d::verify_stereo_2d;
pub use style::Style;
pub use svg::to_svg;

use crate::cxsmiles::{parse_cxsmiles_lenient, CxSmiles};
use crate::graph::{build_molecule_graph, MoleculeGraph};

/// レイアウトパラメータ。
#[derive(Debug, Clone)]
pub struct LayoutParams {
    /// 乱数シード (衝突解消のタイブレークのみに使用。同一入力 → 同一座標)
    pub seed: u64,
    /// 衝突解消の反復上限
    pub max_collision_iters: usize,
    /// 最終手段としての結合伸長を許可するか
    pub allow_bond_stretch: bool,
}

impl Default for LayoutParams {
    fn default() -> LayoutParams {
        LayoutParams {
            seed: 0xD2D2_2D2D,
            max_collision_iters: 40,
            allow_bond_stretch: true,
        }
    }
}

/// くさび結合の向き。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WedgeDir {
    /// solid wedge (手前)
    Up,
    /// hashed wedge (奥)
    Down,
}

/// くさび指定。細端 (narrow) は立体中心の原子。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Wedge {
    pub dir: WedgeDir,
    /// 細端の原子インデックス
    pub narrow: usize,
}

/// 2D レイアウト結果。
///
/// `pos` は全原子分 (隠し H 含む)。隠し H は親重原子の位置を持つ
/// (NaN を避け、MOL 出力等での事故を防ぐ)。
#[derive(Debug, Clone)]
pub struct Coords2D {
    /// 原子ごとのレイアウト座標 (結合長 = 1.0 単位)
    pub pos: Vec<Point2>,
    /// 描画時に隠す原子 (ラベルに畳まれた H)
    pub hidden: Vec<bool>,
    /// 結合ごとのくさび指定 (graph.bonds と同順)
    pub wedge: Vec<Option<Wedge>>,
    /// 投影図で描いたかご型骨格の原子の奥行き (大きいほど手前)。
    /// 交差する 2 結合のどちらを切って描くかを決める
    pub depth: Vec<Option<f64>>,
}

/// 2D レイアウトのエラー。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DepictError {
    /// 不正な SMILES ([`depict_svg`] 経由のみ)
    InvalidSmiles(String),
    /// レイアウト不能 (詳細メッセージ付き)
    LayoutFailed(String),
    /// まだ移植されていない構造クラス (実装の進行に応じて縮小)
    Unsupported(String),
}

impl std::fmt::Display for DepictError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DepictError::InvalidSmiles(s) => write!(f, "invalid SMILES: {s}"),
            DepictError::LayoutFailed(s) => write!(f, "2D layout failed: {s}"),
            DepictError::Unsupported(s) => write!(f, "2D layout unsupported: {s}"),
        }
    }
}

impl std::error::Error for DepictError {}

/// 2D レイアウト座標を生成する (結合長 = 1.0 単位)。
///
/// 現在の対応範囲 (実装の進行に応じて拡大):
/// - 無環・単一フラグメント (D2)
/// - 環系は D4-D6、フラグメント並置は D7、くさびは D9 で対応
pub fn compute_coords_2d(
    g: &MoleculeGraph,
    params: &LayoutParams,
) -> Result<Coords2D, DepictError> {
    let g = &*g.with_coordination_rings();
    let coords = lay_out(g, params, true)?;
    // 3D から起こした投影図で立体が読めなくなるなら、平面図に戻す
    let wrong = verify_stereo_2d(g, &coords).len();
    if wrong > 0 {
        let flat = lay_out(g, params, false)?;
        if verify_stereo_2d(g, &flat).len() < wrong {
            return Ok(flat);
        }
    }
    Ok(coords)
}

/// `project` なら、詰まった環系を 3D から起こした投影図にしてよい。
fn lay_out(
    g: &MoleculeGraph,
    params: &LayoutParams,
    project: bool,
) -> Result<Coords2D, DepictError> {
    let hidden = chain_layout::hidden_h_flags(g);
    let vadj = chain_layout::visible_adjacency(g, &hidden);
    let place::Layout {
        pos,
        depth,
        directions,
    } = place::layout_molecule(g, &hidden, &vadj, params, project)?;

    let mut coords = Coords2D {
        pos,
        hidden,
        wedge: vec![None; g.bonds.len()],
        depth,
    };

    // 立体くさびの割当て (必要なら隠し H を再表示する)
    stereo2d::assign_wedges(g, &mut coords, &directions);

    // 残った隠し H は親重原子の位置に置く (NaN 回避)
    for i in 0..g.atoms.len() {
        if coords.hidden[i] {
            if let Some(&parent) = g.adjacency[i].iter().find(|&&nb| !coords.hidden[nb]) {
                coords.pos[i] = coords.pos[parent];
            }
        }
    }
    Ok(coords)
}

/// SMILES から SVG まで一括で行う便利関数。CXSMILES と反応 SMILES も描ける
/// ([`depict_cxsmiles_svg`])。
pub fn depict_svg(smiles: &str, style: &Style) -> Result<String, DepictError> {
    if let Some(cx) = extended(smiles)? {
        return depict_cxsmiles_svg(&cx, style);
    }
    let g = build_molecule_graph(smiles).map_err(|e| DepictError::InvalidSmiles(e.to_string()))?;
    let coords = compute_coords_2d(&g, &LayoutParams::default())?;
    Ok(to_svg(&g, &coords, style))
}

/// SMILES から PNG まで一括で行う便利関数。`dpi` は解像度 ([`to_png`])。
/// 受け付ける入力は [`depict_svg`] と同じ。
pub fn depict_png(smiles: &str, style: &Style, dpi: f64) -> Result<Vec<u8>, DepictError> {
    if let Some(cx) = extended(smiles)? {
        return depict_cxsmiles_png(&cx, style, dpi);
    }
    let g = build_molecule_graph(smiles).map_err(|e| DepictError::InvalidSmiles(e.to_string()))?;
    let coords = compute_coords_2d(&g, &LayoutParams::default())?;
    to_png(&g, &coords, style, dpi)
}

/// 拡張部・名前・反応の矢印のどれかがあれば、CXSMILES として読む。
fn extended(smiles: &str) -> Result<Option<CxSmiles>, DepictError> {
    let smiles = smiles.trim();
    if !smiles.contains(|c: char| c.is_whitespace() || c == '>') {
        return Ok(None);
    }
    let cx = parse_cxsmiles_lenient(smiles);
    cx.map(Some)
        .map_err(|e| DepictError::InvalidSmiles(e.to_string()))
}

/// CXSMILES (Markush 構造、ポリマー、反応など) を SVG にする。
///
/// ```
/// use molrs::cxsmiles::parse_cxsmiles;
/// use molrs::depict::{depict_cxsmiles_svg, Style};
/// // 環のどこかに R3 が付く 3-エチルピリジン
/// let cx = parse_cxsmiles("*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,m:1:4.5.6.7.8.9|").unwrap();
/// let svg = depict_cxsmiles_svg(&cx, &Style::acs_1996()).unwrap();
/// assert!(svg.starts_with("<svg"));
/// ```
pub fn depict_cxsmiles_svg(cx: &CxSmiles, style: &Style) -> Result<String, DepictError> {
    Ok(svg::write_svg(&cx::draw_cxsmiles(cx, style)?, style))
}

/// CXSMILES を PNG にする。`dpi` は解像度 ([`to_png`])。
pub fn depict_cxsmiles_png(cx: &CxSmiles, style: &Style, dpi: f64) -> Result<Vec<u8>, DepictError> {
    png::encode_png(&cx::draw_cxsmiles(cx, style)?, style, dpi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layout_params_default_is_deterministic() {
        assert_eq!(LayoutParams::default().seed, LayoutParams::default().seed);
        assert!(LayoutParams::default().allow_bond_stretch);
    }

    #[test]
    fn error_display() {
        let e = DepictError::LayoutFailed("x".into());
        assert_eq!(e.to_string(), "2D layout failed: x");
    }
}
