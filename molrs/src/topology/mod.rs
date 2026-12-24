//! 位相指数 (topological index) — 2D グラフだけから決まる分子記述子。
//!
//! ```
//! use molrs::graph::build_molecule_graph;
//! use molrs::topology::{topological_index, topological_indices};
//!
//! let g = build_molecule_graph("CC(C)C").unwrap();
//! assert_eq!(topological_index(&g, "WPath"), Some(9.0)); // Wiener 指数
//! assert!(topological_indices(&g).len() > 1000);
//! ```
//!
//! # 規約
//!
//! - 特記しない限り**水素省略グラフ**上で計算する。情報量 (`IC` 系)、自己相関
//!   (`ATS` 系)、`ETA_epsilon_*` (2 を除く) だけは H も頂点とする。
//! - 芳香族結合の次数は 1.5。ケクレ構造の選び方や入力原子順には依存しない。
//! - 定義できない値は `None` (非連結グラフの距離系指数、特性値が欠けた元素、
//!   0 除算、計算量上限の超過など)。NaN や無限大は返さない。
//! - 返る指数の名前と順序は分子によらず一定なので、そのまま表の列にできる。
//!
//! # 名前と検証
//!
//! mordred / RDKit に同じ量がある指数はその名前 (`Xp-3dv`, `SpMax_Dt`,
//! `Chi2v`, `BertzCT` …) と定義に合わせてあり、両者をオラクルとする
//! `tests/topological_gate.rs` で照合している。それ以外は原著の定義式から実装し、
//! 独立に書いた Python 参照実装 (`tools/topological_oracle.py`) と照合している。
//! 意図的な相違点:
//!
//! - `IC` 系: mordred はケクレ形の結合次数で原子を分類するため、値がケクレ構造の
//!   選び方に依存する。ここでは芳香族結合を独立の種別として扱う
//!   (`BIC` の分母の結合次数和は、選び方に依存しないケクレ形の値)。
//! - `ETA_epsilon_4` (と `ETA_dEpsilon_B/C`): 同様の理由で、C=C が最少になる
//!   ケクレ形を選んで一意にしている。
//! - `aaSe`: RDKit の SMARTS は芳香族 Se に決して一致しないが、ここでは数える。
//! - 同位体標識された H も通常の H と同じく頂点から省く。

mod autocorrelation;
mod connectivity;
mod counts;
mod data;
mod degree;
mod distance;
mod estate;
mod eta;
mod information;
mod linalg;
mod mol;
mod spectral;

use crate::graph::MoleculeGraph;
use mol::TopoGraph;

/// 指数の族。[`topological_indices_of`] で計算対象を絞るのに使う。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Family {
    /// 次数系: Zagreb, Randić, ABC, GA, Sombor, 不規則度, 隣接次数和など
    Degree,
    /// 距離系: Wiener, Harary, Balaban J, Schultz, Szeged, PI, Mostar, MDE など
    Distance,
    /// 離心度系: 半径・直径, Petitjean, 離心連結度など
    Eccentricity,
    /// 抵抗距離・迂回距離系: Kirchhoff, detour 指数など
    Resistance,
    /// Kier-Hall 系: χ 連結度, κ 形状, Hall-Kier α, 柔軟性 Φ
    Connectivity,
    /// 数え上げ: 道, 歩道, Hosoya Z, Merrifield-Simmons, 全域木, 分子 ID
    Counts,
    /// 情報量: IC 系, Bonchev-Trinajstić, Balaban U/V/X/Y, Bertz CT, Ipc
    Information,
    /// グラフ行列のスペクトル: エネルギー, Estrada, Laplacian, Barysz, BCUT など
    Spectral,
    /// 2D 自己相関 (Moreau-Broto, Moran, Geary) と位相電荷 (GGI/JGI)
    Autocorrelation,
    /// 電子位相状態 (E-state)
    EState,
    /// Extended topochemical atom (ETA) 指数
    Eta,
}

impl Family {
    pub const ALL: [Family; 11] = [
        Family::Degree,
        Family::Distance,
        Family::Eccentricity,
        Family::Resistance,
        Family::Connectivity,
        Family::Counts,
        Family::Information,
        Family::Spectral,
        Family::Autocorrelation,
        Family::EState,
        Family::Eta,
    ];
}

/// 計算済みの指数 1 件。
#[derive(Debug, Clone, PartialEq)]
pub struct TopologicalIndex {
    pub name: String,
    pub family: Family,
    /// この分子で定義できない場合は `None`
    pub value: Option<f64>,
}

/// 全ての位相指数を計算する。
pub fn topological_indices(g: &MoleculeGraph) -> Vec<TopologicalIndex> {
    topological_indices_of(g, &Family::ALL)
}

/// 指定した族の位相指数だけを計算する。
pub fn topological_indices_of(g: &MoleculeGraph, families: &[Family]) -> Vec<TopologicalIndex> {
    let ctx = Context {
        heavy: TopoGraph::new(g, false),
        full: TopoGraph::new(g, true),
    };
    let mut items = Vec::new();
    for &family in families {
        let mut out = Out {
            family,
            items: &mut items,
        };
        match family {
            Family::Degree => degree::calculate(&ctx.heavy, &mut out),
            Family::Distance => distance::calculate(&ctx.heavy, &mut out),
            Family::Eccentricity => distance::eccentricity(&ctx.heavy, &mut out),
            Family::Resistance => distance::resistance(&ctx.heavy, &mut out),
            Family::Connectivity => connectivity::calculate(&ctx.heavy, &mut out),
            Family::Counts => counts::calculate(&ctx.heavy, &mut out),
            Family::Information => information::calculate(&ctx, &mut out),
            Family::Spectral => spectral::calculate(&ctx.heavy, &mut out),
            Family::Autocorrelation => autocorrelation::calculate(&ctx, &mut out),
            Family::EState => estate::calculate(&ctx.heavy, &mut out),
            Family::Eta => eta::calculate(&ctx, &mut out),
        }
    }
    items
}

/// 名前を指定して 1 つだけ取り出す。未知の名前・定義できない値は `None`。
///
/// 毎回計算し直すので、複数必要なら [`topological_indices`] を使うこと。
pub fn topological_index(g: &MoleculeGraph, name: &str) -> Option<f64> {
    Family::ALL
        .iter()
        .find_map(|&f| {
            topological_indices_of(g, &[f])
                .into_iter()
                .find(|x| x.name == name)
        })?
        .value
}

/// 水素省略グラフと全原子グラフの組。
struct Context {
    heavy: TopoGraph,
    full: TopoGraph,
}

/// 結果の収集先。非有限値はここで一括して `None` に落とす。
struct Out<'a> {
    family: Family,
    items: &'a mut Vec<TopologicalIndex>,
}

impl Out<'_> {
    fn push(&mut self, name: impl Into<String>, value: f64) {
        self.items.push(TopologicalIndex {
            name: name.into(),
            family: self.family,
            value: value.is_finite().then_some(value),
        });
    }

    /// `ok` が偽なら未定義として登録する。
    fn push_if(&mut self, ok: bool, name: impl Into<String>, value: f64) {
        self.push(name, if ok { value } else { f64::NAN });
    }
}
