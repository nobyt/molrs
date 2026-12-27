//! CXSMILES (ChemAxon Extended SMILES) の読み書き。
//!
//! `SMILES |拡張1,拡張2,...| 名前` を [`CxSmiles`] に変換する。仕様:
//! <https://docs.chemaxon.com/display/docs/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.md>
//!
//! 拡張部の原子番号は SMILES の出現順、結合番号も出現順 (環閉じ結合は**閉じた**
//! 時点で数える; RDKit で確認済み) で、それぞれ [`ParsedMolecule`] の `atoms` / `bonds`
//! の添字にそのまま一致する。[`MoleculeGraph`] の添字とは異なるので、グラフ側から
//! 引くときは [`CxSmiles::graph_labels`] か `parser_to_graph` を使う。
//!
//! ```
//! use molrs::cxsmiles::parse_cxsmiles;
//! let cx = parse_cxsmiles("*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,m:1:4.5.6.7.8.9|").unwrap();
//! assert_eq!(cx.atom_label(0), Some("R3"));
//! assert_eq!(cx.ext.multicenters[0].atom, 1);
//! ```
//!
//! 仕様書にある項目はすべて型付きで読み、書き出しは常に仕様どおりの書式になる。
//! [`parse_cxsmiles`] は仕様どおりの書式だけを受け付け、[`parse_cxsmiles_lenient`] は
//! 実データに多い崩れ (RDKit が書く空の項目など) も読む。後者で読んで書き出せば
//! 仕様どおりの CXSMILES になる。
//!
//! CXSMARTS は [`parse_cxsmarts`] で読み、[`CxSmarts::matches`] で分子と、
//! [`CxSmarts::matches_cxsmiles`] で反応と照合する。反応のクエリは [`CxSmarts::run`] で
//! 反応物に当てはめ、生成物を組み立てられる。
//!
//! `Sg:`, `m:`, `RG:`, `o1:` のように 1 つの分子グラフでは表せない項目は
//! [`CxSmiles::to_graph`] には反映しない。[`CxSmiles::expand`] で具体的な分子に展開する。
//! 化合物が Markush 構造に含まれるかは [`CxSmiles::markush`] で調べる。

mod coords;
mod expand;
mod graph;
mod markush;
mod parser;
mod react;
mod smarts;
mod writer;

pub use expand::ExpandOptions;
pub use markush::{
    Markush, MarkushGroup, MarkushMatch, MarkushOptions, MarkushTarget, MarkushTerm,
};
pub use parser::{parse_cxsmiles, parse_cxsmiles_lenient};
pub use smarts::{
    parse_cxsmarts, parse_cxsmarts_lenient, CxMatcher, CxSmarts, CxTarget, QueryRGroup,
};

use std::ops::Range;

use crate::graph::MoleculeGraph;
use crate::smiles::ParsedMolecule;
use crate::ChemError;

/// CXSMILES 1 件。
#[derive(Debug, Clone, PartialEq)]
pub struct CxSmiles {
    /// 拡張部を除いた SMILES (入力のまま)
    pub smiles: String,
    /// `smiles` のパース結果。反応では全成分を反応物・試薬・生成物の順に並べたもの
    pub mol: ParsedMolecule,
    /// 反応 (`反応物>試薬>生成物`) なら各役割の原子範囲
    pub reaction: Option<Reaction>,
    pub ext: CxExtension,
    /// 拡張部の後ろの文字列 (分子名など)
    pub name: Option<String>,
}

/// 反応の各役割に属する [`CxSmiles::mol`] の原子範囲。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reaction {
    pub reactants: Range<usize>,
    pub agents: Range<usize>,
    pub products: Range<usize>,
}

/// 拡張部。書かれていない項目は空のまま。
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CxExtension {
    /// `(x,y,z;...)`: 空か、全原子分
    pub coords: Vec<[f64; 3]>,
    /// `$...$`: 空か、全原子分 (ラベルなしは空文字列)。エスケープは解除済み
    pub atom_labels: Vec<String>,
    /// `$_AV:...$`: 空か、全原子分
    pub atom_values: Vec<String>,
    /// `atomProp:`
    pub atom_props: Vec<AtomProp>,
    /// `^1:` - `^7:`
    pub radicals: Vec<Radical>,
    /// `LP:` 結合に使われている孤立電子対を持つ原子
    pub bonded_lone_pairs: Vec<usize>,
    /// `lp:` (原子, 孤立電子対の数)
    pub lone_pairs: Vec<(usize, u32)>,
    /// `C:` 配位結合。`atom` が供与側
    pub coordinate_bonds: Vec<AtomBond>,
    /// `H:` 水素結合
    pub hydrogen_bonds: Vec<AtomBond>,
    /// `r` / `r:`
    pub relative_stereo: Option<RelativeStereo>,
    /// `a:` / `o1:` / `&1:`
    pub stereo_groups: Vec<StereoGroup>,
    /// `w:` / `wU:` / `wD:`
    pub drawn_bonds: Vec<DrawnBond>,
    /// `c:` / `t:` / `ctu:` 環内二重結合の結合番号
    pub ring_double_bonds: Vec<RingDoubleBonds>,
    /// `f:` 1 つの成分として扱うフラグメント番号の組
    pub fragment_groups: Vec<Vec<usize>>,
    /// `m:` 位置可変結合 (Markush の環上置換基など)
    pub multicenters: Vec<Multicenter>,
    /// `Sg:` / `SgD:`。並び順が `SgH:` の番号になる
    pub sgroups: Vec<Sgroup>,
    /// `SgH:` (親, 子の列)。`sgroups` の添字
    pub sgroup_hierarchy: Vec<(usize, Vec<usize>)>,
    /// `LN:`
    pub link_nodes: Vec<LinkNode>,
    /// `RG:`
    pub r_groups: Vec<RGroup>,
    /// `LOG={...}`
    pub r_logic: Vec<RLogic>,
    /// `LO:` (中心原子, 配位子原子の順序)
    pub ligand_orders: Vec<(usize, Vec<usize>)>,
    /// `@:` / `@@:` 局所パリティ
    pub local_parities: Vec<LocalParity>,
    /// `THB:` / `TLB:` / `TEB:` ビシクロ環上の配位子の向き
    pub bicyclo_stereo: Vec<BicycloStereo>,
    /// `rb:` 環結合数のクエリ
    pub ring_bond_counts: Vec<(usize, QueryCount)>,
    /// `s:` 置換数のクエリ
    pub substitution_counts: Vec<(usize, QueryCount)>,
    /// `u:` 不飽和原子のクエリ
    pub unsaturated_atoms: Vec<usize>,
    /// `AP_1:` など 5.4 より前の結合点。種別は 1, 2, 3 (両方)
    pub legacy_attachment_points: Vec<(u8, Vec<usize>)>,
    /// 仕様書にない項目。[`parse_cxsmiles_lenient`] だけが入れる。元の文字列のまま
    pub unknown: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalParity {
    /// `@@:` なら true、`@:` なら false
    pub even: bool,
    pub atoms: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BicycloSide {
    /// `THB`
    HigherBridge,
    /// `TLB`
    LowerBridge,
    /// `TEB`
    EitherBridge,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BicycloStereo {
    pub side: BicycloSide,
    pub ligand: usize,
    /// 配位子が付いている環原子
    pub atom: usize,
    /// 配位子が付いていない 2 つの橋の原子
    pub bridges: [Vec<usize>; 2],
}

/// `rb:` / `s:` の値。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QueryCount {
    /// `*` (描かれたとおり)
    AsDrawn,
    Exactly(u32),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomProp {
    pub atom: usize,
    pub key: String,
    pub value: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Radical {
    /// `^` の後ろの数字: 1=一価, 2=二価, 3=二価一重項, 4=二価三重項,
    /// 5=三価, 6=三価二重項, 7=三価四重項
    pub kind: u8,
    pub atoms: Vec<usize>,
}

/// `原子.結合` の組。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AtomBond {
    pub atom: usize,
    pub bond: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RelativeStereo {
    /// `r`
    Molecule,
    /// `r:2,4` (反応成分の番号)
    Fragments(Vec<usize>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StereoGroupKind {
    Absolute,
    Or(u32),
    And(u32),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoGroup {
    pub kind: StereoGroupKind,
    pub atoms: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DrawnBondKind {
    Wavy,
    Up,
    Down,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DrawnBond {
    pub kind: DrawnBondKind,
    /// くさびの始点
    pub atom: usize,
    /// `w:3` のように原子だけのときは None
    pub bond: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingBondStereo {
    Cis,
    Trans,
    Unspecified,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingDoubleBonds {
    pub stereo: RingBondStereo,
    pub bonds: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Multicenter {
    /// 結合先が不定であることを表す仮想原子
    pub atom: usize,
    /// 実際の結合先の候補
    pub endpoints: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Sgroup {
    Polymer(PolymerSgroup),
    Data(DataSgroup),
}

/// `Sg:` の型。
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PolymerKind {
    /// `n` (SRU)
    #[default]
    Sru,
    /// `mon`
    Monomer,
    /// `mer`
    Mer,
    /// `co`
    Copolymer,
    /// `xl`
    Crosslink,
    /// `mod`
    Modification,
    /// `mix`
    Mixture,
    /// `f`
    Formulation,
    /// `any`
    AnyPolymer,
    /// `gen`
    Generic,
    /// `c`
    Component,
    /// `grf`
    Graft,
    /// `alt`
    Alternating,
    /// `ran`
    Random,
    /// `blk`
    Block,
}

impl PolymerKind {
    const ALL: [(PolymerKind, &'static str); 15] = [
        (PolymerKind::Sru, "n"),
        (PolymerKind::Monomer, "mon"),
        (PolymerKind::Mer, "mer"),
        (PolymerKind::Copolymer, "co"),
        (PolymerKind::Crosslink, "xl"),
        (PolymerKind::Modification, "mod"),
        (PolymerKind::Mixture, "mix"),
        (PolymerKind::Formulation, "f"),
        (PolymerKind::AnyPolymer, "any"),
        (PolymerKind::Generic, "gen"),
        (PolymerKind::Component, "c"),
        (PolymerKind::Graft, "grf"),
        (PolymerKind::Alternating, "alt"),
        (PolymerKind::Random, "ran"),
        (PolymerKind::Block, "blk"),
    ];

    /// 仕様書のキーワード (`n`, `mon`, ...)。
    pub fn keyword(self) -> &'static str {
        let found = Self::ALL.iter().find(|(k, _)| *k == self);
        found.expect("every kind is listed").1
    }

    pub fn from_keyword(s: &str) -> Option<Self> {
        Self::ALL.iter().find(|(_, w)| *w == s).map(|(k, _)| *k)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BracketStyle {
    /// `b` 波括弧
    Braces,
    /// `c` 山括弧
    Chevrons,
    /// `r` 丸括弧
    Round,
    /// `s` 角括弧
    Square,
}

/// 括弧の描画情報 `(d,s,x1,y1,...,x4,y4,)`。
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bracket {
    /// `d` なら true、`s` なら false
    pub double: bool,
    pub style: BracketStyle,
    pub corners: [[f64; 2]; 4],
}

/// `Sg:型:原子:下付き:上付き:head:tail:括弧`
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PolymerSgroup {
    pub kind: PolymerKind,
    pub atoms: Vec<usize>,
    /// 繰り返し数など。`n`, `1-3`, `m` ...。空なら型のキーワードと同じ
    pub subscript: String,
    /// 接続様式 `ht`, `hh`, `eu` と反転 `f` (`hh,f`)
    pub superscript: String,
    pub head_bonds: Vec<usize>,
    pub tail_bonds: Vec<usize>,
    pub brackets: Vec<Bracket>,
}

/// `SgD:原子:名前:値:演算子:単位:タグ:座標`
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DataSgroup {
    pub atoms: Vec<usize>,
    pub name: String,
    pub data: String,
    pub query_op: String,
    pub unit: String,
    pub tag: String,
    /// 括弧の中身をそのまま保持
    pub coords: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LinkNode {
    pub atom: usize,
    pub min: u32,
    pub max: u32,
    /// 結合が 3 本以上のときの外側 2 原子
    pub outer: Option<(usize, usize)>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RGroup {
    /// `_R1`
    pub label: String,
    pub members: Vec<CxSmiles>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RLogic {
    /// `_R2`
    pub label: String,
    /// `if R2 then ...` の相手 (なければ空)
    pub then: String,
    pub rest_h: bool,
    /// 出現数の範囲。`>0`, `0,1`
    pub range: String,
}

/// 原子ラベルの種類。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LabelKind<'a> {
    /// `_R1`
    RGroup(u32),
    /// `_AP1`。番号なしの `_AP` は None
    AttachmentPoint(Option<u32>),
    /// `X_p`
    Pseudo(&'a str),
    /// `Q_e`, `star_e`
    Query(&'a str),
    /// その他 (`R1`, `COOH` などの別名)
    Alias(&'a str),
}

impl<'a> LabelKind<'a> {
    pub fn of(label: &'a str) -> Self {
        if let Some(n) = label.strip_prefix("_R").and_then(|s| s.parse().ok()) {
            return LabelKind::RGroup(n);
        }
        if let Some(rest) = label.strip_prefix("_AP") {
            if rest.is_empty() {
                return LabelKind::AttachmentPoint(None);
            }
            if let Ok(n) = rest.parse() {
                return LabelKind::AttachmentPoint(Some(n));
            }
        }
        if let Some(s) = label.strip_suffix("_p").filter(|s| !s.is_empty()) {
            return LabelKind::Pseudo(s);
        }
        if let Some(s) = label.strip_suffix("_e").filter(|s| !s.is_empty()) {
            return LabelKind::Query(s);
        }
        LabelKind::Alias(label)
    }
}

impl CxExtension {
    pub fn is_empty(&self) -> bool {
        *self == CxExtension::default()
    }
}

impl CxSmiles {
    /// 原子 (SMILES 出現順) のラベル。なければ None。
    pub fn atom_label(&self, atom: usize) -> Option<&str> {
        self.ext
            .atom_labels
            .get(atom)
            .map(String::as_str)
            .filter(|s| !s.is_empty())
    }

    /// 骨格の分子グラフ。拡張部のうち次を反映する。
    ///
    /// - `C:`: SMILES の `->` と同じ配位結合にする ([`crate::graph::BondInfo::dative`])
    /// - `H:`: 水素結合は結合に含めない。相手は `ext` から引ける
    /// - `c:` / `t:`: 8 員環以上の環内二重結合の Z/E
    /// - 座標とくさび (`wU:` / `wD:`): 四面体中心の向きと、SMILES に `/` `\` のある
    ///   二重結合の Z/E。仕様どおり SMILES の表記より優先する。曖昧な描き方なら SMILES
    ///   の表記を残し、SMILES に向きのない二重結合は座標があっても不明のままにする
    /// - `w:` / `ctu:`: 波線の始点の中心・二重結合と、指定した二重結合の立体を外す
    ///
    /// 反応では全成分を 1 つのグラフに入れる ([`CxSmiles::reaction`] で分けられる)。
    pub fn to_graph(&self) -> Result<MoleculeGraph, ChemError> {
        graph::build(self)
    }

    /// [`CxSmiles::to_graph`] の原子順に並べ直したラベル (付加 H は None)。
    pub fn graph_labels(&self, g: &MoleculeGraph) -> Vec<Option<&str>> {
        let mut out = vec![None; g.atoms.len()];
        for (pi, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = gi {
                out[*gi] = self.atom_label(pi);
            }
        }
        out
    }
}

impl std::str::FromStr for CxSmiles {
    type Err = ChemError;
    fn from_str(s: &str) -> Result<Self, ChemError> {
        parse_cxsmiles(s)
    }
}

#[cfg(test)]
mod tests;
