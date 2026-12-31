//! Markush 構造の CXSMILES に化合物が含まれるかの判定と、R 基への割り当て。
//!
//! 骨格 (`*` 以外の原子) だけを化合物の中から探し、残った原子の塊を R 基に割り当てる。
//! 骨格の原子には、図にない置換基が付いていてはならない。R 基をメンバーで展開して
//! から照合するのではないので、R 基の組み合わせの数では遅くならない。

use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

use super::expand::{in_range, parse_counts, write};
use super::*;
use crate::smiles::{BondKind, BondSpec};
use crate::stereo::{cip_ranks, written_stereo, WrittenStereo};

mod formula;
mod terms;
pub use terms::MarkushTerm;

/// [`CxSmiles::markush`] の設定。
#[derive(Debug, Clone)]
pub struct MarkushOptions {
    /// 図の外で定義された R 基 (`R1` → メンバー)。[`MarkushOptions::define`] で足せる。
    /// `R1` と `_R1` は同じ名前とみなし、`RG:` より優先する
    pub definitions: HashMap<String, Vec<CxSmiles>>,
    /// 言葉で定義された R 基。[`MarkushOptions::describe`] で足せる
    pub descriptions: HashMap<String, Vec<MarkushTerm>>,
    /// `n` のような記号の回数に入れる値。書かれていない記号には 0 から `max_repeat` を試す
    pub counts: HashMap<String, Vec<u32>>,
    pub max_repeat: u32,
    /// 定義のない R 基が H でもよいか
    pub hydrogen: bool,
    /// 2 つ以上の R 基どうしがつながって環を作ってもよいか
    pub linked: bool,
    /// 2 か所でつながる基 (`-O-CO-`, `*OC(=O)*`) を、逆向きにも当てはめる。false なら左の端
    /// (1 番の結合点) は、図の CXSMILES で先に書かれた隣 (`LO:` があればその順) につながる
    pub either_direction: bool,
    /// 骨格の H が、図にない置換基に置き換わっていてもよいか (骨格検索)
    pub extra: bool,
    /// 骨格に書かれた立体が、化合物にも同じ向きで書かれていることを求めるか
    pub stereo: bool,
    /// `OMe`, `Boc` のような略号のラベルを、その基として読むか
    pub abbreviations: bool,
    /// 返す一致の数の上限
    pub max_matches: usize,
    /// 位置と回数を展開した骨格の数の上限。超えたら [`ChemError::Unsupported`]
    pub max_structures: usize,
    /// 1 化合物の探索の手数の上限。超えたら [`ChemError::Unsupported`]
    pub max_steps: usize,
}

impl Default for MarkushOptions {
    fn default() -> Self {
        MarkushOptions {
            definitions: HashMap::new(),
            descriptions: HashMap::new(),
            counts: HashMap::new(),
            max_repeat: 10,
            hydrogen: true,
            linked: false,
            either_direction: false,
            extra: false,
            stereo: true,
            abbreviations: true,
            max_matches: 1000,
            max_structures: 10_000,
            max_steps: 10_000_000,
        }
    }
}

impl MarkushOptions {
    /// R 基 `label` のメンバーを足す。結合点を `*` で書いた SMILES か CXSMILES
    /// (`*OC`, `[H]*`, 2 か所でつながる基なら `*CC*`、単結合なら `**`)。1 原子なら `*` を省ける (`O`)。
    pub fn define(&mut self, label: &str, member: &str) -> Result<(), ChemError> {
        let member = parse_cxsmiles_lenient(member)?;
        let members = self.definitions.entry(plain(label).to_string());
        members.or_default().push(member);
        Ok(())
    }

    /// R 基 `label` のメンバーを、英語か日本語の言葉で足す。
    ///
    /// ```
    /// # let mut options = molrs::cxsmiles::MarkushOptions::default();
    /// options.describe("R1", "hydrogen, halogen, C1-6 alkyl or C1-6 haloalkoxy")?;
    /// options.describe("R2", "水素; 1〜3個のハロゲンで置換されていてもよいフェニル")?;
    /// # Ok::<(), molrs::ChemError>(())
    /// ```
    ///
    /// - 種類: `alkyl`, `alkenyl`, `alkynyl`, `cycloalkyl`, `aryl`, `heteroaryl`,
    ///   `heterocyclyl`, `alkoxy`, `alkylene` など。`C1-6`、`5-10 membered` で大きさを決める
    /// - 組み合わせ: `C1-6 alkoxycarbonyl`, `di(C1-6 alkyl)amino`, `phenyl C1-4 alkyl`
    /// - 名前と略号、示性式: `methyl`, `phenyl`, `pyridyl`, `cyano`, `CF3`, `CH2CF3`
    /// - 2 か所でつながる基では `single bond`, `単結合` のほか、`O`, `NH`, `N`, `CH`,
    ///   `N-methyl`, `N-C1-6 alkyl`, `-CH2-`, `C=O`, `SO2` も使える。`-O-CO-` や
    ///   `-CONH-` の向きは [`MarkushOptions::either_direction`] を参照
    /// - 置換: `optionally substituted aryl` (任意の置換基)、`phenyl optionally substituted
    ///   with halogen`。置換基の並びは次の `;` まで続き、置換されるのは隣の基だけなので、
    ///   ほかの基とは `;` で区切る
    ///
    /// 書かれていない置換基は認めない。`aryl` は全体が芳香族の環だけ、`heterocyclyl` は
    /// ヘテロ原子を含むすべての環、`lower` は C1-6 とする。読めない語があればエラー。
    pub fn describe(&mut self, label: &str, text: &str) -> Result<(), ChemError> {
        let terms = terms::read(text)?;
        let own = self.descriptions.entry(plain(label).to_string());
        own.or_default().extend(terms);
        Ok(())
    }
}

/// 化合物 1 件との一致。原子番号は [`MarkushTarget::graph`] のもの。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MarkushMatch {
    /// Markush 側の原子 ([`CxSmiles::mol`] の順) → 化合物の原子。R 基の `*` と、
    /// `m:` の仮想原子、0 回の繰り返しは None。繰り返しの原子は最初の 1 つ
    pub atoms: Vec<Option<usize>>,
    /// 割り当て。単結合になった R 基は含まない
    pub groups: Vec<MarkushGroup>,
    /// 骨格とつながっていない重原子 (塩の対イオンなど)
    pub rest: Vec<usize>,
}

/// R 基 1 か所への割り当て。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MarkushGroup {
    /// Markush 側の `*` の番号。[`MarkushOptions::extra`] で認めた置換基と、`X` の
    /// ような環内の `*` に付いた置換基では None
    pub atom: Option<usize>,
    /// 書かれたとおりのラベル。なければ空
    pub label: String,
    /// 割り当てた原子 (H を除く)。R が H なら空
    pub atoms: Vec<usize>,
    /// (骨格側の原子, R 基側の原子)
    pub attachments: Vec<(usize, usize)>,
    /// 定義のある R 基で、当てはまった最初のメンバーの番号。言葉で定義したものは、
    /// SMILES のメンバーの後に続けて数える
    pub member: Option<usize>,
}

const NONE: usize = usize::MAX;

/// ラベルに元の原子番号を付けて、展開した後も分かるようにする。
const TAG: char = '\u{1}';

fn tagged(atom: usize, label: &str) -> String {
    format!("{atom}{TAG}{label}")
}

fn untag(label: &str) -> (Option<usize>, &str) {
    match label.split_once(TAG) {
        Some((n, label)) => (n.parse().ok(), label),
        None => (None, label),
    }
}

/// `_R1` → `R1`
fn plain(label: &str) -> &str {
    match LabelKind::of(label) {
        LabelKind::RGroup(_) => &label[1..],
        _ => label,
    }
}

fn unsupported(msg: impl std::fmt::Display) -> ChemError {
    ChemError::Unsupported(format!("Markush: {msg}"))
}

/// よく使われる略号と、結合点を `*` で書いた基。
pub(super) const ABBREVIATIONS: &[(&str, &str)] = &[
    ("H", "[H]*"),
    ("D", "[2H]*"),
    ("F Cl Br", ""),
    ("Me CH3 H3C", "*C"),
    ("Et C2H5 H5C2", "*CC"),
    ("nPr n-Pr", "*CCC"),
    ("iPr i-Pr", "*C(C)C"),
    ("nBu n-Bu", "*CCCC"),
    ("iBu i-Bu", "*CC(C)C"),
    ("sBu s-Bu", "*C(C)CC"),
    ("tBu t-Bu But", "*C(C)(C)C"),
    ("Ph C6H5", "*c1ccccc1"),
    ("Bn", "*Cc1ccccc1"),
    ("Bz", "*C(=O)c1ccccc1"),
    ("Ac", "*C(C)=O"),
    ("CF3 F3C", "*C(F)(F)F"),
    ("CHF2 F2HC", "*C(F)F"),
    ("CCl3 Cl3C", "*C(Cl)(Cl)Cl"),
    ("OH HO", "*O"),
    ("OMe MeO OCH3 CH3O H3CO", "*OC"),
    ("OEt EtO OC2H5 C2H5O", "*OCC"),
    ("OtBu tBuO", "*OC(C)(C)C"),
    ("OPh PhO", "*Oc1ccccc1"),
    ("OBn BnO", "*OCc1ccccc1"),
    ("OAc AcO", "*OC(C)=O"),
    ("OCF3 F3CO", "*OC(F)(F)F"),
    ("SH HS", "*S"),
    ("SMe MeS SCH3 CH3S H3CS", "*SC"),
    ("NH2 H2N", "*N"),
    ("NHMe MeHN NHCH3 CH3HN", "*NC"),
    ("NMe2 Me2N N(CH3)2 (CH3)2N", "*N(C)C"),
    ("NEt2 Et2N", "*N(CC)CC"),
    ("NHAc AcHN", "*NC(C)=O"),
    ("NO2 O2N", "*[N+](=O)[O-]"),
    ("N3", "*N=[N+]=[N-]"),
    ("CN NC", "*C#N"),
    ("CHO OHC", "*C=O"),
    ("COOH CO2H HOOC HO2C", "*C(=O)O"),
    ("COOMe CO2Me MeOOC MeO2C COOCH3 CO2CH3", "*C(=O)OC"),
    ("COOEt CO2Et EtOOC EtO2C", "*C(=O)OCC"),
    ("CO2tBu COOtBu", "*C(=O)OC(C)(C)C"),
    ("CONH2 H2NOC", "*C(N)=O"),
    ("Boc BOC", "*C(=O)OC(C)(C)C"),
    ("NHBoc BocHN", "*NC(=O)OC(C)(C)C"),
    ("Cbz CBZ", "*C(=O)OCc1ccccc1"),
    ("NHCbz CbzHN", "*NC(=O)OCc1ccccc1"),
    ("Fmoc", "*C(=O)OCC1c2ccccc2-c2ccccc21"),
    ("Ms", "*S(C)(=O)=O"),
    ("OMs MsO", "*OS(C)(=O)=O"),
    ("SO2Me SO2CH3 MeO2S", "*S(C)(=O)=O"),
    ("SO2NH2 H2NO2S", "*S(N)(=O)=O"),
    ("Ts Tos", "*S(=O)(=O)c1ccc(C)cc1"),
    ("OTs TsO", "*OS(=O)(=O)c1ccc(C)cc1"),
    ("Tf", "*S(=O)(=O)C(F)(F)F"),
    ("OTf TfO", "*OS(=O)(=O)C(F)(F)F"),
    ("TMS SiMe3 Me3Si", "*[Si](C)(C)C"),
    ("OTMS TMSO", "*O[Si](C)(C)C"),
    ("TBS TBDMS", "*[Si](C)(C)C(C)(C)C"),
    ("OTBS TBSO OTBDMS TBDMSO", "*O[Si](C)(C)C(C)(C)C"),
    ("TIPS", "*[Si](C(C)C)(C(C)C)C(C)C"),
    ("OTIPS TIPSO", "*O[Si](C(C)C)(C(C)C)C(C)C"),
    ("PMB", "*Cc1ccc(OC)cc1"),
    ("OPMB PMBO", "*OCc1ccc(OC)cc1"),
];

/// 結合が 1 本の `*` に付いた略号の基。
fn abbreviation(label: &str) -> Option<String> {
    let named = |(names, _): &&(&str, &str)| names.split(' ').any(|n| n == label);
    let (_, smiles) = ABBREVIATIONS.iter().find(named)?;
    Some(match *smiles {
        "" => format!("*{label}"),
        s => s.to_string(),
    })
}

/// 環や鎖の途中の `*` に書かれた元素。
fn element(label: &str) -> Option<&'static str> {
    Some(match label {
        "N" | "NH" => "N",
        "O" => "O",
        "S" => "S",
        "CH" | "CH2" => "C",
        _ => return None,
    })
}

/// 特殊原子 (`Q_e` など)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    Any,
    Hetero,
    Halogen,
    Metal,
}

impl Class {
    /// (種類, H でもよいか)
    fn of(label: &str) -> Option<(Class, bool)> {
        Some(match label {
            "A_e" | "A_p" | "star_e" => (Class::Any, false),
            "AH_p" => (Class::Any, true),
            "Q_e" | "Q_p" => (Class::Hetero, false),
            "QH_p" => (Class::Hetero, true),
            "X_p" => (Class::Halogen, false),
            "XH_p" => (Class::Halogen, true),
            "M_p" => (Class::Metal, false),
            "MH_p" => (Class::Metal, true),
            _ => return None,
        })
    }

    fn admits(self, z: u8) -> bool {
        match self {
            Class::Any => true,
            Class::Hetero => z != 6 && z != 1,
            Class::Halogen => matches!(z, 9 | 17 | 35 | 53 | 85),
            // 非金属・半金属と貴ガス以外 (CXSMARTS の `M_p` と同じ)
            Class::Metal => !matches!(
                z,
                0..=2 | 5..=10 | 14..=18 | 32..=36 | 51..=54 | 85 | 86
            ),
        }
    }
}

#[derive(Debug, Clone)]
enum Kind {
    Atom {
        z: u8,
        charge: i8,
        /// [`shared_charge`] の環の原子か
        shared: bool,
        isotope: Option<u16>,
        aromatic: bool,
        /// H と R 基を含む結合の数
        degree: usize,
        hydrogens: usize,
    },
    /// 環内の `X` のような、どれか 1 原子
    Any(Class),
    /// メンバーの結合点 (骨格側の原子)
    Anchor(usize),
}

#[derive(Debug, Clone)]
struct Node {
    kind: Kind,
    /// Markush 側の原子
    origin: Option<usize>,
    label: String,
    /// (相手の節, 結合)
    edges: Vec<(usize, Order)>,
    /// `*` を含む環など、R 基しだいで芳香環になりうるところ
    loose: bool,
    /// 単結合で描かれた R 基に `*=O` のような基が入るとき、余分に使われる H の数の上限
    slack: usize,
}

/// 結合次数の 2 倍と、ケクレ式での値。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Order {
    /// 配位結合では、持ち主の原子から見た向き ([`Order::DONATES`] / [`Order::ACCEPTS`])
    twice: u8,
    kekule: u8,
}

impl Order {
    const DONATES: u8 = 9;
    const ACCEPTS: u8 = 10;

    fn dative(self) -> bool {
        self.twice >= Order::DONATES
    }

    /// 結合の反対側の原子から見たもの。
    fn reversed(self) -> Order {
        let twice = match self.twice {
            Order::DONATES => Order::ACCEPTS,
            Order::ACCEPTS => Order::DONATES,
            twice => twice,
        };
        Order { twice, ..self }
    }

    /// 骨格の結合 `self` が化合物の結合 `t` でよいか。
    fn admits(self, t: Order, loose: bool) -> bool {
        self.twice == t.twice
            || (loose && (t.twice == 3 || self.twice == 3 || self.kekule == t.twice))
    }
}

/// 骨格に固定された R 基。
#[derive(Debug, Clone)]
struct Site {
    origin: Option<usize>,
    label: String,
    /// (骨格の節, 結合)
    bonds: Vec<(usize, Order)>,
    members: Option<usize>,
}

/// 付く位置が決まっていない R 基。
#[derive(Debug, Clone)]
struct Float {
    origin: Option<usize>,
    label: String,
    order: Order,
    nodes: Vec<usize>,
    /// H 以外の基の数。None なら何個でもよい
    counts: Option<Vec<u32>>,
    members: Option<usize>,
}

/// 位置と回数を決めた骨格 1 つ。
#[derive(Debug, Clone)]
struct Part {
    nodes: Vec<Node>,
    sites: Vec<Site>,
    floats: Vec<Float>,
    /// 節ごとの (R 基, その何本目の結合か)
    sites_at: Vec<Vec<(usize, usize)>>,
    /// 探す順: (節, 先に決まっている隣)
    plan: Vec<(usize, Option<usize>)>,
    /// 結合点の節。番号順
    anchors: Vec<usize>,
    /// 骨格のグラフでの立体と、グラフの原子が指すもの
    stereo: WrittenStereo,
    place: Vec<Place>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Place {
    Node(usize),
    Site(usize),
    Hydrogen,
}

/// R 基の定義 1 つ分。
#[derive(Debug, Clone, Default)]
struct Members {
    /// H だけのメンバーの番号
    hydrogen: Option<usize>,
    /// (メンバーの番号, 骨格)
    parts: Vec<(usize, Part)>,
    terms: Vec<(usize, MarkushTerm)>,
}

/// `m:` のうち、位置を展開せずに照合のほうで扱うもの。
struct Loose {
    /// 仮想原子と `*`
    atoms: [usize; 2],
    endpoints: Vec<usize>,
    counts: Option<Vec<u32>>,
}

/// 照合の用意をした Markush 構造。
#[derive(Debug, Clone)]
pub struct Markush {
    options: MarkushOptions,
    atoms: usize,
    parts: Vec<Part>,
    members: Vec<Members>,
    logic: Vec<RLogic>,
    ignored: Vec<String>,
}

/// 照合の用意をした化合物。
#[derive(Debug, Clone)]
pub struct MarkushTarget {
    graph: MoleculeGraph,
    isotopes: Vec<Option<u16>>,
    /// 重水素などでない H か
    hydrogen: Vec<bool>,
    bonds: Vec<Vec<(usize, Order)>>,
    /// [`shared_charge`] の環の原子か
    shared: Vec<bool>,
    stereo: WrittenStereo,
    /// CIP の順位。立体の書かれていない中心を調べるときに作る
    ranks: OnceLock<Vec<usize>>,
}

fn isotopes(g: &MoleculeGraph) -> Vec<Option<u16>> {
    let mut out = vec![None; g.atoms.len()];
    for (atom, place) in g.parsed.atoms.iter().zip(&g.parser_to_graph) {
        if let Some(i) = *place {
            out[i] = atom.isotope;
        }
    }
    out
}

/// シクロペンタジエニルの環の原子か。負電荷はどの炭素に書かれていても同じ配位子を表す。
fn shared_charge(g: &MoleculeGraph) -> Vec<bool> {
    let mut out = vec![false; g.atoms.len()];
    for ring in g.ring_atom_sets.iter().filter(|r| r.len() == 5) {
        let atoms = || ring.iter().map(|&x| &g.atoms[x]);
        let charged = atoms().filter(|a| a.formal_charge == -1).count();
        let neutral = atoms().filter(|a| a.formal_charge == 0).count();
        if charged == 1 && neutral == 4 && atoms().all(|a| a.atomic_num == 6 && a.is_aromatic) {
            ring.iter().for_each(|&x| out[x] = true);
        }
    }
    out
}

fn bond_lists(g: &MoleculeGraph) -> Vec<Vec<(usize, Order)>> {
    let mut out = vec![Vec::new(); g.atoms.len()];
    for (b, &kekule) in g.bonds.iter().zip(&g.kekule_bond_orders) {
        let order = |atom: usize| Order {
            twice: match b.dative {
                true if b.begin_idx == atom => Order::DONATES,
                true => Order::ACCEPTS,
                false => (b.bond_order * 2.0) as u8,
            },
            kekule: (kekule * 2.0) as u8,
        };
        out[b.begin_idx].push((b.end_idx, order(b.begin_idx)));
        out[b.end_idx].push((b.begin_idx, order(b.end_idx)));
    }
    out
}

impl MarkushTarget {
    pub fn new(graph: MoleculeGraph) -> MarkushTarget {
        let isotopes = isotopes(&graph);
        let plain = |(a, i): (&crate::graph::AtomInfo, &Option<u16>)| {
            a.atomic_num == 1 && i.is_none() && a.formal_charge == 0
        };
        MarkushTarget {
            hydrogen: graph.atoms.iter().zip(&isotopes).map(plain).collect(),
            bonds: bond_lists(&graph),
            shared: shared_charge(&graph),
            stereo: written_stereo(&graph),
            ranks: OnceLock::new(),
            isotopes,
            graph,
        }
    }

    /// CXSMILES で書かれた化合物。ハプト配位 (`m:` の先の `C:`) は、[`CxSmiles::to_graph`]
    /// と違い、候補の原子すべてからの配位結合に直す。
    pub fn from_cxsmiles(cx: &CxSmiles) -> Result<MarkushTarget, ChemError> {
        if !cx.ext.coordinate_bonds.iter().any(|c| haptic(cx, c.bond)) {
            return Ok(MarkushTarget::new(cx.to_graph()?));
        }
        let opened = cx.expand(&ExpandOptions::default())?;
        match &opened[..] {
            [one] if one.ext.multicenters.is_empty() => Ok(MarkushTarget::new(one.to_graph()?)),
            _ => Err(unsupported("the compound stands for several structures")),
        }
    }

    pub fn graph(&self) -> &MoleculeGraph {
        &self.graph
    }

    /// R 基の SMILES。結合点は `*`、H なら `[H]*`。立体は書かない。
    pub fn group_smiles(&self, group: &MarkushGroup) -> String {
        if group.atoms.is_empty() {
            return "[H]*".into();
        }
        let source = &self.graph.parsed;
        let mut mol = ParsedMolecule {
            atoms: Vec::new(),
            bonds: Vec::new(),
            neighbor_order: Vec::new(),
        };
        let mut number = HashMap::new();
        let star = parse_cxsmiles("*").expect("a star").mol.atoms.remove(0);
        for _ in &group.attachments {
            mol.atoms.push(star.clone());
        }
        for (i, atom) in source.atoms.iter().enumerate() {
            let Some(x) = self.graph.parser_to_graph[i].filter(|x| group.atoms.contains(x)) else {
                continue;
            };
            let mut atom = atom.clone();
            atom.chirality = None;
            atom.atom_class = None;
            if atom.bracket {
                let hydrogens = self.graph.adjacency[x].iter();
                atom.explicit_h = Some(hydrogens.filter(|&&h| self.hydrogen[h]).count() as u8);
            }
            number.insert(x, mol.atoms.len());
            mol.atoms.push(atom);
        }
        mol.neighbor_order = vec![Vec::new(); mol.atoms.len()];
        let mut join = |a: usize, b: usize, order: Order| {
            let aromatic = mol.atoms[a].aromatic && mol.atoms[b].aromatic;
            // 小文字で書かれていない芳香環はケクレ式のまま書く
            let kind = match if aromatic { order.twice } else { order.kekule } {
                3 => BondKind::Elided,
                4 => BondKind::Double,
                6 => BondKind::Triple,
                8 => BondKind::Quadruple,
                _ if order.twice == Order::DONATES => BondKind::Dative,
                _ if order.twice == Order::ACCEPTS => BondKind::DativeReverse,
                _ => BondKind::Single,
            };
            mol.neighbor_order[a].push(mol.bonds.len());
            mol.neighbor_order[b].push(mol.bonds.len());
            mol.bonds.push(BondSpec {
                a,
                b,
                kind,
                ring_closure: None,
            });
        };
        for (i, &(core, x)) in group.attachments.iter().enumerate() {
            let order = self.order(core, x).expect("attached");
            join(i, number[&x], order);
        }
        for &x in &group.atoms {
            for &(y, order) in &self.bonds[x] {
                if let (true, Some(&b)) = (x < y, number.get(&y)) {
                    join(number[&x], b, order);
                }
            }
        }
        let centers = vec![None; mol.atoms.len()];
        write::smiles(&mol, &centers).0
    }

    fn order(&self, x: usize, y: usize) -> Option<Order> {
        let found = self.bonds[x].iter().find(|b| b.0 == y);
        found.map(|b| b.1)
    }

    /// 原子 `x` に、`except` のほかに同じ置換基が 2 つ以上あるか。あれば立体は生じない。
    /// 環の両側が同じだけなら、シスとトランスの区別が残るので数えない。
    fn repeats_neighbor(&self, x: usize, except: Option<usize>) -> bool {
        let ranks = self.ranks.get_or_init(|| cip_ranks(&self.graph));
        // `[H]/C=C` のように書かれた H だけに順位が付くことがあるので、H どうしは同じとみなす
        let rank = |y: usize| ranks.get(y).filter(|_| !self.hydrogen[y]);
        let around: Vec<usize> = self.bonds[x].iter().map(|b| b.0).collect();
        let rings = &self.graph.ring_atom_sets;
        let ring = |a: usize, b: usize| {
            let all = |r: &&Vec<usize>| [x, a, b].iter().all(|y| r.contains(y));
            rings.iter().any(|r| all(&r))
        };
        around.iter().enumerate().any(|(i, &a)| {
            let same = |&b: &usize| rank(a) == rank(b) && !ring(a, b);
            Some(a) != except && around[..i].iter().filter(|b| Some(**b) != except).any(same)
        })
    }

    fn hydrogens(&self, x: usize) -> usize {
        self.bonds[x].iter().filter(|b| self.hydrogen[b.0]).count()
    }
}

impl CxSmiles {
    /// Markush 構造として、化合物と照合する用意をする。
    ///
    /// 骨格の原子は元素・電荷・同位体・結合・H の数が図のとおりでなければならず、
    /// 骨格に付いた残りの原子はすべてどれかの R 基に入らなければならない。ケクレ式で
    /// 書かれた環は芳香環として照合する。R 基を含む環は、R 基によって芳香環にも
    /// 非芳香環にもなるものとして扱う。
    ///
    /// - 環の外の `*`: 定義 (`RG:` か [`MarkushOptions::definitions`]、略号) があれば
    ///   そのメンバーのどれか。なければ任意の基か H。`L` のように 2 か所以上で
    ///   つながる `*` は、それらをつなぐ任意の基
    /// - 環の中の `*`: 定義がなければ任意の 1 原子 (置換基が付いていてもよい)。
    ///   `Q_e` などの特殊原子はその種類の 1 原子
    /// - `m:`: 候補のどれか。`Sg:n` で回数があればその数まで付く
    /// - `Sg:n` / `LN:`: 回数を変えて試す
    /// - `C:`: 配位結合。`m:` の先なら (ハプト配位) 候補の原子すべてから。照合する化合物の
    ///   ハプト配位は [`MarkushTarget::from_cxsmiles`] で読む。シクロペンタジエニルの負電荷は
    ///   どの炭素に書かれていてもよい
    /// - `LOG`: `_Rn` の出現数と「R1 があれば R2 も」
    ///
    /// 条件に使わなかった項目は [`Markush::ignored`] で分かる。反応と、`H:` を
    /// 含む構造は [`ChemError::Unsupported`]。
    pub fn markush(&self, options: &MarkushOptions) -> Result<Markush, ChemError> {
        let mut builder = Builder {
            options,
            groups: &self.ext.r_groups,
            index: HashMap::new(),
            pending: Vec::new(),
            ignored: Vec::new(),
            inner: HashMap::new(),
        };
        let mut parts = builder.parts(self, false)?;
        let mut members: Vec<Members> = Vec::new();
        // メンバーの中の R 基が次のメンバーを呼ぶ
        while let Some((label, orders)) = builder.pending.get(members.len()).cloned() {
            members.push(builder.members(&label, &orders)?);
        }
        // R 基ごとに、いちばん次数の高い結合点
        let highest = |m: &Members| {
            let points = |p: &Part| {
                let edges = p.anchors.iter().flat_map(|&a| p.nodes[a].edges.clone());
                edges.map(|e| e.1.kekule).max().unwrap_or(2)
            };
            let parts = m.parts.iter().map(|(_, p)| points(p));
            let oxo = m.terms.iter().any(|t| t.1.is_oxo()).then_some(4);
            parts.chain(oxo).max().unwrap_or(2) as usize / 2 - 1
        };
        let slack: Vec<usize> = members.iter().map(highest).collect();
        let inner = members.iter_mut().flat_map(|m| &mut m.parts);
        for part in parts.iter_mut().chain(inner.map(|p| &mut p.1)) {
            let Part {
                nodes,
                sites,
                floats,
                ..
            } = part;
            for site in sites {
                for &(q, _) in site.bonds.iter().filter(|b| b.1.kekule == 2) {
                    nodes[q].slack += site.members.map_or(0, |m| slack[m]);
                }
            }
            for float in floats.iter().filter(|f| f.order.kekule == 2) {
                for &q in &float.nodes {
                    nodes[q].slack += float.members.map_or(0, |m| slack[m]);
                }
            }
        }
        Ok(Markush {
            atoms: self.mol.atoms.len(),
            logic: self.ext.r_logic.clone(),
            options: options.clone(),
            ignored: builder.ignored,
            parts,
            members,
        })
    }
}

struct Builder<'a> {
    options: &'a MarkushOptions,
    groups: &'a [RGroup],
    /// (ラベル, 結合次数の列) → メンバーの番号
    index: HashMap<(String, Vec<u8>), usize>,
    pending: Vec<(String, Vec<u8>)>,
    ignored: Vec<String>,
    /// `N-alkyl` の `alkyl` のような、言葉の定義の中の基
    inner: HashMap<String, Vec<MarkushTerm>>,
}

impl Builder<'_> {
    fn ignore(&mut self, what: &str) {
        if !self.ignored.iter().any(|s| s == what) {
            self.ignored.push(what.to_string());
        }
    }

    /// 書かれた定義。
    fn written(&self, label: &str) -> Option<&[CxSmiles]> {
        if label.is_empty() {
            return None;
        }
        let label = plain(label);
        if self.described(label).is_some() {
            // 図の中の定義より、外から渡されたほうを優先する
            let given = self.options.definitions.iter();
            let mut given = given.filter(|(l, _)| plain(l) == label);
            return given.next().map(|(_, m)| &m[..]);
        }
        let given = self.options.definitions.iter();
        let mut given = given
            .filter(|(l, _)| plain(l) == label)
            .map(|(_, m)| &m[..]);
        let mut groups = self.groups.iter().filter(|g| plain(&g.label) == label);
        given.next().or_else(|| Some(&groups.next()?.members[..]))
    }

    /// 言葉で書かれた定義。
    fn described(&self, label: &str) -> Option<&[MarkushTerm]> {
        let mut given = self.options.descriptions.iter();
        let own = given.find(|(l, _)| !label.is_empty() && plain(l) == plain(label));
        let own = own.map(|(_, t)| t);
        own.or_else(|| self.inner.get(plain(label))).map(|t| &t[..])
    }

    fn defined(&self, label: &str, bonds: usize) -> bool {
        self.written(label).is_some()
            || self.described(label).is_some()
            || (self.options.abbreviations
                && match bonds {
                    1 => abbreviation(label).is_some() || terms::label(label).is_some(),
                    2 => element(label).is_some(),
                    _ => false,
                })
    }

    /// ラベル `label` の R 基のメンバー。
    fn members(&mut self, label: &str, orders: &[u8]) -> Result<Members, ChemError> {
        let mut words = self.described(label).unwrap_or(&[]).to_vec();
        let list: Vec<CxSmiles> = match self.written(label) {
            Some(m) => m.to_vec(),
            None if !words.is_empty() => Vec::new(),
            None => {
                let smiles = match orders.len() {
                    1 => abbreviation(label),
                    _ => element(label).map(str::to_string),
                };
                match smiles {
                    Some(s) => vec![parse_cxsmiles(&s)?],
                    None => {
                        words = terms::label(label).expect("defined label");
                        Vec::new()
                    }
                }
            }
        };
        let mut out = Members::default();
        // `O` や `N-alkyl` は構造として照合する
        let mut linkers: Vec<(usize, CxSmiles)> = Vec::new();
        for (i, term) in words.into_iter().enumerate() {
            let i = list.len() + i;
            if term.is_bond() {
                continue; // 骨格のほうで両側をつないである
            }
            if term.is_hydrogen() {
                out.hydrogen = out.hydrogen.or(Some(i));
            } else if term.ends() != orders.len() {
                self.ignore("members with a different number of attachment points");
            } else if let Some((smiles, inner)) = term.linker(orders) {
                let shapes = smiles
                    .iter()
                    .map(|s| Ok(number_attachments(&parse_cxsmiles(s)?)));
                let mut shapes = shapes.collect::<Result<Vec<_>, ChemError>>()?;
                if let (Some((label, terms)), [m]) = (inner, &mut shapes[..]) {
                    // 同じ書き方でも中身が違うことがあるので、番号で区別する
                    let label = format!("{label} #{}", self.inner.len() + 1);
                    // 3 番目の原子が内側の基
                    let end = |n: &str| n.to_string();
                    m.ext.atom_labels =
                        vec![end("_AP1"), String::new(), label.clone(), end("_AP2")];
                    self.inner.insert(label, terms.to_vec());
                }
                linkers.extend(shapes.into_iter().map(|m| (i, m)));
            } else {
                out.terms.push((i, term));
            }
        }
        for (i, m) in list
            .iter()
            .enumerate()
            .chain(linkers.iter().map(|l| (l.0, &l.1)))
        {
            if is_bond(m) {
                continue;
            }
            let heavy = |a: &&crate::smiles::AtomSpec| {
                a.symbol != "*" && (a.symbol != "H" || a.isotope.is_some())
            };
            if !m.mol.atoms.iter().any(|a| heavy(&a)) && m.mol.atoms.iter().any(|a| a.symbol == "H")
            {
                out.hydrogen = out.hydrogen.or(Some(i));
                continue;
            }
            let m = with_attachments(m, orders)
                .map_err(|e| unsupported(format_args!("member {} of {label}: {e}", i + 1)))?;
            let mut parts = self.parts(&m, true)?;
            if self.options.either_direction && orders.len() == 2 {
                let mut reversed = m;
                for l in &mut reversed.ext.atom_labels {
                    match LabelKind::of(l) {
                        LabelKind::AttachmentPoint(Some(1)) => *l = "_AP2".into(),
                        LabelKind::AttachmentPoint(Some(2)) => *l = "_AP1".into(),
                        _ => {}
                    }
                }
                parts.extend(self.parts(&reversed, true)?);
            }
            for part in parts {
                if part.anchors.len() != orders.len() {
                    // 1 か所の結合点しかない基は、2 か所でつながる位置には入らない
                    self.ignore("members with a different number of attachment points");
                    continue;
                }
                out.parts.push((i, part));
            }
        }
        Ok(out)
    }

    /// 位置と回数を決めた骨格をすべて作る。
    fn parts(&mut self, cx: &CxSmiles, member: bool) -> Result<Vec<Part>, ChemError> {
        if cx.reaction.is_some() {
            return Err(unsupported("a reaction"));
        }
        if !cx.ext.hydrogen_bonds.is_empty() {
            return Err(unsupported("H: bonds"));
        }
        // `m:` の先の `C:` (ハプト配位) は、展開で候補すべてへの `C:` になってから直す
        let mut plain;
        let cx = if cx.ext.coordinate_bonds.is_empty() {
            cx
        } else {
            plain = cx.clone();
            let haptic = |c: &AtomBond| haptic(cx, c.bond);
            let (kept, simple) = (plain.ext.coordinate_bonds.into_iter()).partition(haptic);
            plain.ext.coordinate_bonds = kept;
            let simple: Vec<AtomBond> = simple;
            graph::mark_dative(&mut plain.mol, &simple);
            &plain
        };
        if !cx.ext.legacy_attachment_points.is_empty() {
            return Err(unsupported("AP_n: attachment points"));
        }
        if !cx.ext.ring_bond_counts.is_empty()
            || !cx.ext.substitution_counts.is_empty()
            || !cx.ext.unsaturated_atoms.is_empty()
        {
            self.ignore("rb:/s:/u: query properties");
        }
        let (work, loose) = self.prepare(cx);
        // 記号 → 試す意味のある回数の上限
        let mut symbols: Vec<(String, u32)> = Vec::new();
        for s in &work.ext.sgroups {
            let Sgroup::Polymer(p) = s else { continue };
            let symbol = if p.subscript.is_empty() {
                "n"
            } else {
                &p.subscript
            };
            if p.kind != PolymerKind::Sru || parse_counts(symbol).is_some() {
                continue;
            }
            let inside = |x: usize| p.atoms.contains(&x);
            let crossing = work.mol.bonds.iter();
            let crossing = crossing.filter(|b| inside(b.a) != inside(b.b)).count();
            // 任意の基は何回繰り返しても任意の基。端の基は 2 回以上のつなぎ方が決まらない
            let free = |&x: &usize| {
                let label = untag(work.atom_label(x).unwrap_or("")).1;
                work.mol.atoms[x].symbol == "*"
                    && Class::of(label).is_none()
                    && !self.defined(label, work.mol.neighbor_order[x].len())
            };
            let most = if crossing < 2 || p.atoms.iter().all(free) {
                1
            } else {
                self.options.max_repeat
            };
            match symbols.iter_mut().find(|s| s.0 == symbol) {
                Some(s) => s.1 = s.1.max(most),
                None => symbols.push((symbol.to_string(), most)),
            }
        }
        const MAX_COMBINATIONS: usize = 1000;
        const MAX_GUESSED_ATOMS: usize = 300;
        let limit = self.options.max_structures;
        let guess: Vec<u32> = (0..=self.options.max_repeat).collect();
        let mut most = self.options.max_repeat;
        let (values, combinations) = loop {
            let list = |(s, m): &(String, u32)| {
                let guess = &guess[..=most.min(*m) as usize];
                self.options.counts.get(s).map_or(guess, |v| &v[..])
            };
            let values: Vec<&[u32]> = symbols.iter().map(list).collect();
            let n = values
                .iter()
                .map(|v| v.len())
                .fold(1, usize::saturating_mul);
            // 記号が多いときは、試す回数のほうを減らす
            if n <= MAX_COMBINATIONS.min(limit) || most <= 1 {
                break (values, n);
            }
            most -= 1;
        };
        let reduced = most < self.options.max_repeat && symbols.iter().any(|s| s.1 > most);
        if combinations > limit {
            return Err(unsupported(format_args!("more than {limit} repeat counts")));
        }
        let mut out = Vec::new();
        let mut seen = HashSet::new();
        let mut failure = None;
        for mut k in 0..combinations {
            let mut options = ExpandOptions {
                max_results: limit,
                ..Default::default()
            };
            for ((s, _), v) in symbols.iter().zip(&values) {
                options.counts.insert(s.clone(), vec![v[k % v.len()]]);
                k /= v.len();
            }
            // 記号の回数を総当たりすると、入れ子の大きな単位では際限なく大きくなる
            let small = options.counts.values().all(|v| v[0] <= 1);
            if !small && expanded_size(&work, &options.counts) > MAX_GUESSED_ATOMS {
                self.ignore(&format!(
                    "Sg:n repeats that make more than {MAX_GUESSED_ATOMS} atoms"
                ));
                continue;
            }
            // 0 回だと成り立たない単位などは、その回数だけ除く
            let expanded = match work.expand(&options) {
                Ok(e) => e,
                Err(e) => {
                    failure = Some(e);
                    continue;
                }
            };
            for mut c in expanded {
                let coordinate_bonds = std::mem::take(&mut c.ext.coordinate_bonds);
                graph::mark_dative(&mut c.mol, &coordinate_bonds);
                if c.ext
                    .sgroups
                    .iter()
                    .any(|s| matches!(s, Sgroup::Polymer(p) if p.kind == PolymerKind::Sru))
                {
                    self.ignore("Sg:n units whose connection is undefined");
                }
                if !c.ext.multicenters.is_empty() {
                    return Err(unsupported("m: atom without exactly one bond"));
                }
                if !seen.insert((c.smiles.clone(), c.ext.atom_labels.clone())) {
                    continue;
                }
                match self.part(&c, &loose, &cx.ext.ligand_orders, member) {
                    Ok(p) => out.push(p),
                    Err(e) => failure = Some(e),
                }
                if out.len() > limit {
                    return Err(unsupported(format_args!("more than {limit} structures")));
                }
            }
        }
        if reduced {
            self.ignore(&format!("Sg:n repeat counts above {most}"));
        }
        match failure {
            Some(e) if out.is_empty() => Err(e),
            _ => Ok(out),
        }
    }

    /// 展開に渡す形にし、照合のほうで扱う `m:` を抜き出す。
    fn prepare(&mut self, cx: &CxSmiles) -> (CxSmiles, Vec<Loose>) {
        let mut work = cx.clone();
        let n = cx.mol.atoms.len();
        let around = |x: usize| {
            let bonds = cx.mol.neighbor_order[x].iter();
            bonds.map(move |&b| cx.mol.bonds[b].a + cx.mol.bonds[b].b - x)
        };
        let label = |x: usize| cx.atom_label(x).unwrap_or("");
        let star = |x: usize| cx.mol.atoms[x].symbol == "*";
        let virtual_atom = |x: usize| cx.ext.multicenters.iter().any(|m| m.atom == x);
        let units: Vec<HashSet<usize>> = cx
            .ext
            .sgroups
            .iter()
            .map(|s| match s {
                Sgroup::Polymer(p) if p.kind == PolymerKind::Sru => {
                    p.atoms.iter().copied().collect()
                }
                _ => HashSet::new(),
            })
            .collect();
        let mut loose: Vec<Loose> = Vec::new();
        let mut used_units = HashSet::new();
        let mut used_centers = HashSet::new();
        for (i, m) in cx.ext.multicenters.iter().enumerate() {
            let neighbors: Vec<usize> = around(m.atom).collect();
            let &[site] = &neighbors[..] else { continue };
            if haptic(cx, cx.mol.neighbor_order[m.atom][0]) {
                continue;
            }
            let single = star(site) && around(site).count() == 1 && !virtual_atom(site);
            let point = matches!(LabelKind::of(label(site)), LabelKind::AttachmentPoint(_));
            if !single
                || point
                || Class::of(label(site)).is_some()
                || label(m.atom).starts_with("_R")
            {
                continue;
            }
            let atoms = [m.atom, site];
            let touching: Vec<usize> = (0..units.len())
                .filter(|&u| atoms.iter().any(|x| units[u].contains(x)))
                .collect();
            let whole = |u: &usize| units[*u].contains(&site) && units[*u].is_subset(&atoms.into());
            let counts = match touching[..] {
                [] => Some(vec![1]),
                [u] if whole(&u) => {
                    let Sgroup::Polymer(p) = &cx.ext.sgroups[u] else {
                        unreachable!("only polymer units have atoms")
                    };
                    let given = self.options.counts.get(&p.subscript).cloned();
                    parse_counts(&p.subscript).or(given)
                }
                _ => continue,
            };
            used_units.extend(touching);
            used_centers.insert(i);
            loose.push(Loose {
                atoms,
                endpoints: m.endpoints.clone(),
                counts,
            });
        }
        let mut i = 0;
        work.ext.multicenters.retain(|_| {
            i += 1;
            !used_centers.contains(&(i - 1))
        });
        i = 0;
        work.ext.sgroups.retain(|_| {
            i += 1;
            !used_units.contains(&(i - 1))
        });

        // 環の外の `*` どうしが隣り合うとき (`R-X-`) は、定義のあるほうを先に展開する
        let edges: Vec<(usize, usize)> = cx.mol.bonds.iter().map(|b| (b.a, b.b)).collect();
        let bridges = crate::graph::find_bridges(n, &edges);
        let in_ring = |x: usize| cx.mol.neighbor_order[x].iter().any(|&b| !bridges[b]);
        let site = |x: usize| star(x) && !in_ring(x) && Class::of(label(x)).is_none();
        let mut inline: Vec<&str> = Vec::new();
        for &(a, b) in &edges {
            if site(a) && site(b) {
                for x in [a, b] {
                    let smiles = self.written(label(x)).is_some();
                    if smiles && self.described(label(x)).is_none() && !inline.contains(&label(x)) {
                        inline.push(label(x));
                    }
                }
            }
        }
        // 単結合でもよいリンカーは、両側を直接つないだ骨格も作る
        let mut bonds: Vec<RGroup> = Vec::new();
        for x in 0..n {
            let l = label(x);
            let float = loose.iter().any(|f| f.atoms.contains(&x));
            if !star(x) || around(x).count() != 2 || float || inline.contains(&l) {
                continue;
            }
            let smiles = self.written(l).unwrap_or(&[]);
            let words = self.described(l).unwrap_or(&[]);
            let count = smiles.iter().filter(|m| is_bond(m)).count()
                + words.iter().filter(|t| t.is_bond()).count();
            if count == 0 {
                continue;
            }
            let mut members = vec![number_attachments(&parse_cxsmiles("**").expect("a bond"))];
            if count < smiles.len() + words.len() {
                let mut kept = parse_cxsmiles("***").expect("stars");
                kept.ext.atom_labels = vec!["_AP1".into(), tagged(x, l), "_AP2".into()];
                members.push(kept);
            }
            bonds.push(RGroup {
                label: tagged(x, "bond"),
                members,
            });
        }
        work.ext.atom_labels = (0..n)
            .map(|x| match label(x) {
                _ if bonds.iter().any(|g| g.label == tagged(x, "bond")) => tagged(x, "bond"),
                l if inline.contains(&l) => l.to_string(),
                l if matches!(LabelKind::of(l), LabelKind::AttachmentPoint(_)) => l.to_string(),
                l => tagged(x, l),
            })
            .collect();
        work.ext.r_groups = inline
            .iter()
            .map(|l| RGroup {
                label: l.to_string(),
                members: self
                    .written(l)
                    .expect("checked")
                    .iter()
                    .map(number_attachments)
                    .collect(),
            })
            .chain(bonds)
            .collect();
        if !work.ext.r_logic.is_empty() && !inline.is_empty() {
            self.ignore("LOG of adjacent R-groups");
        }
        work.ext.r_logic.clear();
        (work, loose)
    }

    fn part(
        &mut self,
        c: &CxSmiles,
        loose: &[Loose],
        ligands: &[(usize, Vec<usize>)],
        member: bool,
    ) -> Result<Part, ChemError> {
        let g = c.to_graph()?;
        let bonds = bond_lists(&g);
        let isotopes = isotopes(&g);
        let shared = shared_charge(&g);
        let n = g.atoms.len();
        let mut labels = vec![(None, ""); n];
        for (i, l) in c.graph_labels(&g).into_iter().enumerate() {
            labels[i] = untag(l.unwrap_or(""));
        }
        let float_of = |x: usize| {
            let origin = labels[x].0?;
            loose.iter().position(|l| l.atoms.contains(&origin))
        };
        let star = |x: usize| g.atoms[x].atomic_num == 0;
        let hydrogen = |x: usize| {
            g.atoms[x].atomic_num == 1 && isotopes[x].is_none() && g.atoms[x].formal_charge == 0
        };
        // 環の外の `*` か、定義のある `*` は R 基。残りは 1 原子
        let point = |x: usize| match LabelKind::of(labels[x].1) {
            LabelKind::AttachmentPoint(n) if star(x) && member => Some(n.unwrap_or(1)),
            _ => None,
        };
        let is_site = |x: usize| {
            star(x)
                && point(x).is_none()
                && float_of(x).is_none()
                && Class::of(labels[x].1).is_none()
                && (!g.atoms[x].in_ring || self.defined(labels[x].1, bonds[x].len()))
        };
        let sites: Vec<bool> = (0..n).map(is_site).collect();
        let mut place = vec![Place::Hydrogen; n];
        let mut nodes = Vec::new();
        for x in 0..n {
            if float_of(x).is_some() || sites[x] || hydrogen(x) {
                continue;
            }
            let atom = &g.atoms[x];
            let kind = match point(x) {
                Some(k) => Kind::Anchor(k as usize),
                None if star(x) => Kind::Any(Class::of(labels[x].1).map_or(Class::Any, |c| c.0)),
                None => Kind::Atom {
                    z: atom.atomic_num,
                    charge: atom.formal_charge,
                    shared: shared[x],
                    isotope: isotopes[x],
                    aromatic: atom.is_aromatic,
                    degree: bonds[x].len(),
                    hydrogens: bonds[x].iter().filter(|b| hydrogen(b.0)).count(),
                },
            };
            if Class::of(labels[x].1).is_some_and(|c| c.1) {
                self.ignore(&format!("hydrogen for {}", labels[x].1));
            }
            place[x] = Place::Node(nodes.len());
            nodes.push(Node {
                kind,
                origin: labels[x].0,
                label: if star(x) {
                    labels[x].1.into()
                } else {
                    String::new()
                },
                edges: Vec::new(),
                loose: false,
                slack: 0,
            });
        }
        let numbers: Vec<Option<usize>> = place
            .iter()
            .map(|p| match p {
                Place::Node(i) => Some(*i),
                _ => None,
            })
            .collect();
        let node = |x: usize| numbers[x];
        // 環を共有する環の集まりごとに、R 基しだいで芳香性が変わるか
        let mut systems: Vec<HashSet<usize>> = Vec::new();
        for ring in &g.ring_atom_sets {
            let mut merged: HashSet<usize> = ring.iter().copied().collect();
            systems.retain(|s| {
                let joined = s.iter().any(|x| merged.contains(x));
                if joined {
                    merged.extend(s);
                }
                !joined
            });
            systems.push(merged);
        }
        let open = |x: &usize| star(*x) || bonds[*x].iter().any(|b| star(b.0) && b.1.kekule == 4);
        let mut variable: HashSet<usize> = systems
            .iter()
            .filter(|s| s.iter().any(open))
            .flatten()
            .copied()
            .collect();
        let anchored: Vec<usize> = (0..n).filter(|&x| point(x).is_some()).collect();
        if anchored.len() > 1 {
            variable.extend(0..n); // 相手の骨格と環を作るかもしれない
        }
        let mut groups = Vec::new();
        for x in 0..n {
            if let Some(i) = node(x) {
                nodes[i].loose = variable.contains(&x);
                nodes[i].edges = bonds[x]
                    .iter()
                    .filter_map(|&(y, o)| Some((node(y)?, o)))
                    .collect();
            }
            if !sites[x]
                || groups
                    .iter()
                    .any(|(xs, _): &(Vec<usize>, _)| xs.contains(&x))
            {
                continue;
            }
            // 隣り合う R 基は 1 つの基として扱う
            let mut cluster = vec![x];
            let mut i = 0;
            while i < cluster.len() {
                for &(y, _) in &bonds[cluster[i]] {
                    if sites[y] && !cluster.contains(&y) {
                        cluster.push(y);
                    }
                }
                i += 1;
            }
            let mut joints = Vec::new();
            for &y in &cluster {
                // メンバーの結合点と同じ順: `LO:` か、書かれた番号の順
                let ligands = ligands.iter().find(|l| labels[y].0 == Some(l.0));
                let mut around: Vec<(usize, Order)> = bonds[y].clone();
                around.sort_by_key(|b| {
                    let origin = labels[b.0].0;
                    let listed = ligands.zip(origin);
                    let listed = listed.and_then(|(l, o)| l.1.iter().position(|&x| x == o));
                    (listed, origin, b.0)
                });
                for (z, order) in around {
                    if let Some(z) = node(z) {
                        if matches!(nodes[z].kind, Kind::Anchor(_)) {
                            return Err(unsupported("an R-group next to an attachment point"));
                        }
                        joints.push((z, order.reversed())); // 骨格の側から見る
                    }
                }
            }
            if joints.is_empty() {
                // 図の注釈などが、どこにも結合しない `*` として読まれたもの
                self.ignore("* without a bond to the structure");
                continue;
            }
            let names: Vec<&str> = cluster.iter().map(|&y| labels[y].1).collect();
            let label = names.join("-");
            let members = match cluster.len() {
                1 => self.request(&label, &joints),
                _ => {
                    if cluster
                        .iter()
                        .any(|&y| self.defined(labels[y].1, bonds[y].len()))
                    {
                        self.ignore("definitions next to another R-group");
                    }
                    None
                }
            };
            for &y in &cluster {
                place[y] = Place::Site(groups.len());
            }
            groups.push((
                cluster,
                Site {
                    origin: labels[x].0,
                    label,
                    bonds: joints,
                    members,
                },
            ));
        }
        let sites: Vec<Site> = groups.into_iter().map(|g| g.1).collect();
        let mut floats = Vec::new();
        for l in loose {
            let [center, star] = l.atoms;
            let find = |o: usize| (0..n).find(|&x| labels[x].0 == Some(o));
            let (Some(a), Some(b)) = (find(center), find(star)) else {
                continue;
            };
            let order = bonds[a].iter().find(|e| e.0 == b).expect("bonded").1;
            let ends = |x: &usize| labels[*x].0.is_some_and(|o| l.endpoints.contains(&o));
            let label = labels[b].1.to_string();
            floats.push(Float {
                origin: Some(star),
                order,
                nodes: (0..n).filter(ends).filter_map(node).collect(),
                counts: l.counts.clone(),
                members: self.request(&label, &[(0, order)]),
                label,
            });
        }
        let mut stereo = written_stereo(&g);
        let relative = |x: usize| {
            c.ext.stereo_groups.iter().any(|s| {
                s.kind != StereoGroupKind::Absolute
                    && s.atoms.iter().any(|&a| g.parser_to_graph[a] == Some(x))
            })
        };
        let before = stereo.centers.len();
        stereo.centers.retain(|s| !relative(s.0));
        if stereo.centers.len() != before {
            self.ignore("relative stereo (o1:, &1:)");
        }
        stereo.centers.retain(|s| !star(s.0));
        stereo.bonds.retain(|s| !star(s.0[1]) && !star(s.0[2]));
        let mut sites_at = vec![Vec::new(); nodes.len()];
        for (i, s) in sites.iter().enumerate() {
            for (k, b) in s.bonds.iter().enumerate() {
                sites_at[b.0].push((i, k));
            }
        }
        let mut anchors: Vec<(usize, usize)> = Vec::new();
        for (i, n) in nodes.iter().enumerate() {
            if let Kind::Anchor(k) = n.kind {
                anchors.push((k, i));
            }
        }
        anchors.sort_unstable();
        let anchors: Vec<usize> = anchors.into_iter().map(|a| a.1).collect();
        if nodes.len() == anchors.len() {
            return Err(unsupported("no fixed atom to search for"));
        }
        Ok(Part {
            plan: plan(&nodes, &anchors),
            nodes,
            sites,
            floats,
            sites_at,
            anchors,
            stereo,
            place,
        })
    }

    /// 定義のあるラベルなら、メンバーの番号。中身は後で作る。
    fn request(&mut self, label: &str, bonds: &[(usize, Order)]) -> Option<usize> {
        if !self.defined(label, bonds.len()) {
            return None;
        }
        let orders: Vec<u8> = bonds.iter().map(|b| b.1.kekule).collect();
        let key = (plain(label).to_string(), orders);
        let next = self.pending.len();
        let i = *self.index.entry(key.clone()).or_insert(next);
        if i == next {
            self.pending.push(key);
        }
        Some(i)
    }
}

/// 記号の回数を `counts` としたときの、展開後のおおよその原子数。
fn expanded_size(cx: &CxSmiles, counts: &HashMap<String, Vec<u32>>) -> usize {
    let mut copies = vec![1usize; cx.mol.atoms.len()];
    for s in &cx.ext.sgroups {
        let Sgroup::Polymer(p) = s else { continue };
        let symbol = match p.subscript.as_str() {
            "" => "n",
            s => s,
        };
        if let (PolymerKind::Sru, Some(n)) = (p.kind, counts.get(symbol)) {
            for &x in &p.atoms {
                copies[x] = copies[x].saturating_mul(n[0] as usize);
            }
        }
    }
    copies.into_iter().fold(0, usize::saturating_add)
}

/// 結合だけのメンバー (`**`) か。
fn is_bond(m: &CxSmiles) -> bool {
    let point =
        |l: &String| l.is_empty() || matches!(LabelKind::of(l), LabelKind::AttachmentPoint(_));
    m.mol.atoms.len() == 2
        && m.mol.bonds.len() == 1
        && m.mol.atoms.iter().all(|a| a.symbol == "*")
        && m.ext.atom_labels.iter().all(point)
}

/// ラベルのない `*` を結合点とみなし、`_AP1` から番号を付ける。
fn number_attachments(m: &CxSmiles) -> CxSmiles {
    let point = |l: &String| matches!(LabelKind::of(l), LabelKind::AttachmentPoint(_));
    let mut m = m.clone();
    if m.ext.atom_labels.iter().any(point) || !m.ext.legacy_attachment_points.is_empty() {
        return m;
    }
    m.ext.atom_labels.resize(m.mol.atoms.len(), String::new());
    let mut next = 1;
    for (atom, label) in m.mol.atoms.iter().zip(&mut m.ext.atom_labels) {
        if atom.symbol == "*" && label.is_empty() {
            *label = format!("_AP{next}");
            next += 1;
        }
    }
    m
}

/// 結合点のない 1 原子には、`orders` のとおりに結合点を付ける。
fn with_attachments(m: &CxSmiles, orders: &[u8]) -> Result<CxSmiles, ChemError> {
    let m = number_attachments(m);
    let point = |l: &String| matches!(LabelKind::of(l), LabelKind::AttachmentPoint(_));
    if m.ext.atom_labels.iter().any(point) {
        return Ok(m);
    }
    let [atom] = &m.mol.atoms[..] else {
        return Err(unsupported("no attachment point (write it as *)"));
    };
    if atom.bracket || atom.symbol == "*" {
        return Err(unsupported("no attachment point (write it as *)"));
    }
    let mut smiles = atom.symbol.clone();
    for order in orders {
        let bond = match order {
            4 => "=",
            6 => "#",
            _ => "",
        };
        smiles.push_str(&format!("({bond}*)"));
    }
    Ok(number_attachments(&parse_cxsmiles(&smiles)?))
}

/// 結合 `b` が `C:` で、片端が `m:` の仮想原子か。
fn haptic(cx: &CxSmiles, b: usize) -> bool {
    let bond = &cx.mol.bonds[b];
    cx.ext.coordinate_bonds.iter().any(|c| c.bond == b)
        && (cx.ext.multicenters.iter()).any(|m| m.atom == bond.a || m.atom == bond.b)
}

/// 探す順。結合点か、珍しい原子から始めて隣へ進む。
fn plan(nodes: &[Node], anchors: &[usize]) -> Vec<(usize, Option<usize>)> {
    let mut placed = vec![false; nodes.len()];
    for &a in anchors {
        placed[a] = true;
    }
    let rarity = |i: usize| match &nodes[i].kind {
        Kind::Atom { z: 6, degree, .. } => (1, *degree),
        Kind::Atom { degree, .. } => (2, *degree),
        _ => (0, 0),
    };
    let mut out = Vec::new();
    while out.len() + anchors.len() < nodes.len() {
        let known = |i: usize| nodes[i].edges.iter().filter(|e| placed[e.0]).count();
        let open = (0..nodes.len()).filter(|&i| !placed[i]);
        let next = open
            .max_by_key(|&i| (known(i), rarity(i), std::cmp::Reverse(i)))
            .expect("a node is left");
        let from = nodes[next].edges.iter().find(|e| placed[e.0]);
        out.push((next, from.map(|e| e.0)));
        placed[next] = true;
    }
    out
}

/// 化合物の塊に割り当てる先。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Slot {
    /// R 基と、その何本目の結合か
    Site(usize, usize),
    Float(usize),
    /// 節に付いた、図にない置換基
    Extra(usize),
}

/// 骨格に付いた重原子 1 つ: (骨格の節, 骨格側の原子, 付いた原子, 塊の番号)
type Joint = (usize, usize, usize, usize);

/// 1 つの骨格の探索。
struct Search<'a> {
    markush: &'a Markush,
    part: &'a Part,
    target: &'a MarkushTarget,
    /// メンバーを照合するとき、使ってよい原子
    region: Option<&'a [bool]>,
    /// 節 → 原子
    map: Vec<usize>,
    /// 原子が骨格に使われているか (結合点の相手を含む)
    used: Vec<bool>,
    steps: &'a std::cell::Cell<usize>,
    depth: usize,
}

/// 見つけた割り当て。
type Found<'a> = dyn FnMut(&Search, &[MarkushGroup]) -> bool + 'a;

impl Search<'_> {
    /// `found` が true を返すまで一致を探す。止まったら true。
    fn run(&mut self, step: usize, found: &mut Found) -> Result<bool, ChemError> {
        let left = self.steps.get();
        if left == 0 {
            return Err(unsupported("the search takes too many steps"));
        }
        self.steps.set(left - 1);
        let Some(&(q, from)) = self.part.plan.get(step) else {
            return self.finish(found);
        };
        let target = self.target;
        let candidates: Box<dyn Iterator<Item = usize>> = match from {
            Some(p) => Box::new(target.bonds[self.map[p]].iter().map(|b| b.0)),
            None => Box::new(0..target.graph.atoms.len()),
        };
        for t in candidates {
            if self.used[t] || self.region.is_some_and(|r| !r[t]) || !self.fits(q, t) {
                continue;
            }
            self.map[q] = t;
            self.used[t] = true;
            let stop = self.run(step + 1, found);
            self.map[q] = NONE;
            self.used[t] = false;
            if stop? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn fits(&self, q: usize, t: usize) -> bool {
        let node = &self.part.nodes[q];
        let atom = &self.target.graph.atoms[t];
        match node.kind {
            Kind::Atom {
                z,
                charge,
                shared,
                isotope,
                aromatic,
                degree,
                hydrogens,
            } => {
                let own = (atom.atomic_num, self.target.isotopes[t]);
                let same_charge = atom.formal_charge == charge || (shared && self.target.shared[t]);
                if own != (z, isotope)
                    || !same_charge
                    || self.target.bonds[t].len() > degree
                    || self.target.bonds[t].len() + node.slack < degree
                    || (!node.loose && atom.is_aromatic != aromatic)
                    || self.target.hydrogens(t) > hydrogens + self.part.sites_at[q].len()
                {
                    return false;
                }
            }
            Kind::Any(class) => {
                if self.target.hydrogen[t] || !class.admits(atom.atomic_num) {
                    return false;
                }
            }
            Kind::Anchor(_) => unreachable!("anchors are placed first"),
        }
        // 決まっている隣との結合は、図にあるものと過不足なく同じでなければならない
        let mut wanted = 0;
        for &(p, order) in &node.edges {
            if self.map[p] == NONE {
                continue;
            }
            wanted += 1;
            let other = &self.part.nodes[p];
            let loose = node.loose && (other.loose || matches!(other.kind, Kind::Anchor(_)));
            match self.target.order(t, self.map[p]) {
                Some(o) if order.admits(o, loose) => {}
                _ => return false,
            }
        }
        let bonded = self.target.bonds[t]
            .iter()
            .filter(|b| self.used[b.0])
            .count();
        bonded == wanted
    }

    /// 骨格が決まったので、残った原子を R 基に割り当てる。
    fn finish(&self, found: &mut Found) -> Result<bool, ChemError> {
        let target = self.target;
        // 塊を調べる手間は化合物の大きさに比例する
        let cost = 1 + target.graph.atoms.len() / 4;
        let Some(left) = self.steps.get().checked_sub(cost) else {
            return Err(unsupported("the search takes too many steps"));
        };
        self.steps.set(left);
        let mut joints: Vec<Joint> = Vec::new();
        for (q, &t) in self.map.iter().enumerate() {
            if matches!(self.part.nodes[q].kind, Kind::Anchor(_)) {
                continue;
            }
            for &(u, _) in &target.bonds[t] {
                if !self.used[u] && !target.hydrogen[u] {
                    joints.push((q, t, u, NONE));
                }
            }
        }
        // 骨格を除いてつながっている塊
        let mut group = vec![NONE; target.graph.atoms.len()];
        let mut blocks: Vec<Vec<usize>> = Vec::new();
        for joint in &mut joints {
            if group[joint.2] == NONE {
                let mut block = vec![joint.2];
                group[joint.2] = blocks.len();
                let mut i = 0;
                while i < block.len() {
                    for &(y, _) in &target.bonds[block[i]] {
                        if !self.used[y] && group[y] == NONE {
                            group[y] = blocks.len();
                            block.push(y);
                        }
                    }
                    i += 1;
                }
                blocks.push(block);
            }
            joint.3 = group[joint.2];
        }
        let mut slots = Vec::new();
        self.assign(&joints, &blocks, &mut slots, found)
    }

    fn assign(
        &self,
        joints: &[Joint],
        blocks: &[Vec<usize>],
        slots: &mut Vec<Slot>,
        found: &mut Found,
    ) -> Result<bool, ChemError> {
        let left = self.steps.get();
        if left == 0 {
            return Err(unsupported("the search takes too many steps"));
        }
        self.steps.set(left - 1);
        let options = &self.markush.options;
        let Some(&(q, t, u, block)) = joints.get(slots.len()) else {
            return self.settle(joints, blocks, slots, found);
        };
        let order = self.target.order(t, u).expect("bonded");
        let node = &self.part.nodes[q];
        // 定義のある基の結合は、メンバーのほうで調べる (`*=O` のような基がある)
        let fits = |o: Order, members: Option<usize>| {
            let plain = !o.dative() && !order.dative();
            o.admits(order, node.loose) || (members.is_some() && o.kekule == 2 && plain)
        };
        let mut choices: Vec<Slot> = Vec::new();
        for &(s, k) in &self.part.sites_at[q] {
            let site = &self.part.sites[s];
            if !slots.contains(&Slot::Site(s, k)) && fits(site.bonds[k].1, site.members) {
                choices.push(Slot::Site(s, k));
            }
        }
        for (f, float) in self.part.floats.iter().enumerate() {
            let most = float.counts.as_ref().map(|c| c.iter().max().copied());
            let placed = slots.iter().filter(|&&s| s == Slot::Float(f)).count() as u32;
            if float.nodes.contains(&q)
                && most.is_none_or(|m| placed < m.unwrap_or(0))
                && fits(float.order, float.members)
            {
                choices.push(Slot::Float(f));
            }
        }
        if options.extra || matches!(node.kind, Kind::Any(_)) {
            choices.push(Slot::Extra(q));
        }
        for slot in choices {
            // 1 つの塊が触れてよいのは 1 つの R 基だけ
            let clash = |(j, s): (&Joint, &Slot)| {
                let same = matches!((s, slot), (Slot::Site(a, _), Slot::Site(b, _)) if *a == b);
                (j.3 == block) != same
            };
            let clash = joints.iter().zip(slots.iter()).any(clash);
            if clash && !options.linked {
                continue;
            }
            slots.push(slot);
            let stop = self.assign(joints, blocks, slots, found);
            slots.pop();
            if stop? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// 割り当てが決まったので、H の数・定義・立体を調べる。
    fn settle(
        &self,
        joints: &[Joint],
        blocks: &[Vec<usize>],
        slots: &[Slot],
        found: &mut Found,
    ) -> Result<bool, ChemError> {
        let (part, target) = (self.part, self.target);
        let filled = |s: usize, k: usize| slots.contains(&Slot::Site(s, k));
        // 埋まらなかった R 基は H。その分の H が要る
        for (q, sites) in part.sites_at.iter().enumerate() {
            // 環内の `X` が O なら、そこに描かれた R 基は付きようがない
            let single = matches!(part.nodes[q].kind, Kind::Any(_));
            let empty = sites.iter().filter(|&&(s, k)| !filled(s, k)).count();
            if empty > 0 && !single && target.hydrogens(self.map[q]) < empty {
                return Ok(false);
            }
        }
        // `*=O` のような基が入った分だけ、骨格の H が減っているか
        for (q, node) in part.nodes.iter().enumerate().filter(|n| n.1.slack > 0) {
            let Kind::Atom { degree, .. } = node.kind else {
                continue;
            };
            let extra = |(j, slot): (&Joint, &Slot)| {
                let drawn = match *slot {
                    Slot::Site(s, k) if j.0 == q => part.sites[s].bonds[k].1,
                    Slot::Float(f) if j.0 == q => part.floats[f].order,
                    _ => return 0,
                };
                let order = target.order(j.1, j.2).expect("bonded");
                (order.kekule.saturating_sub(drawn.kekule) / 2) as usize
            };
            let used: usize = joints.iter().zip(slots).map(extra).sum();
            // 芳香環ではケクレ式の描き方しだいなので、数が合わなくても許す
            if !node.loose && target.bonds[self.map[q]].len() + used != degree {
                return Ok(false);
            }
        }
        let mut groups = Vec::new();
        let gather = |slot: &dyn Fn(Slot) -> bool| -> Vec<usize> {
            (0..slots.len()).filter(|&j| slot(slots[j])).collect()
        };
        let heavy = |b: usize| -> Vec<usize> {
            let mut atoms = blocks[b].clone();
            atoms.retain(|&x| !target.hydrogen[x]);
            atoms.sort_unstable();
            atoms
        };
        for (s, site) in part.sites.iter().enumerate() {
            let mut own = gather(&|x| matches!(x, Slot::Site(i, _) if i == s));
            own.sort_by_key(|&j| match slots[j] {
                Slot::Site(_, k) => k,
                _ => 0,
            });
            let Some(&first) = own.first() else {
                let Some(member) = self.hydrogen(&site.label, site.members) else {
                    return Ok(false);
                };
                if site.bonds.len() != 1 || site.bonds[0].1.twice != 2 {
                    return Ok(false);
                }
                groups.push(MarkushGroup {
                    atom: site.origin,
                    label: site.label.clone(),
                    atoms: Vec::new(),
                    attachments: Vec::new(),
                    member,
                });
                continue;
            };
            let block = joints[first].3;
            // 2 か所以上でつながる基は、1 つの塊でなければならない
            if own.len() != site.bonds.len() || own.iter().any(|&j| joints[j].3 != block) {
                return Ok(false);
            }
            let attachments: Vec<_> = own.iter().map(|&j| (joints[j].1, joints[j].2)).collect();
            let Some(member) = self.member(site.members, &blocks[block], &attachments)? else {
                return Ok(false);
            };
            groups.push(MarkushGroup {
                atom: site.origin,
                label: site.label.clone(),
                atoms: heavy(block),
                attachments,
                member,
            });
        }
        for (f, float) in part.floats.iter().enumerate() {
            let own = gather(&|x| x == Slot::Float(f));
            let n = own.len() as u32;
            let hydrogen = self.hydrogen(&float.label, float.members);
            if let (Some(counts), None) = (&float.counts, hydrogen) {
                if !counts.contains(&n) {
                    return Ok(false);
                }
            }
            for j in own {
                let (_, t, u, block) = joints[j];
                let Some(member) = self.member(float.members, &blocks[block], &[(t, u)])? else {
                    return Ok(false);
                };
                groups.push(MarkushGroup {
                    atom: float.origin,
                    label: float.label.clone(),
                    atoms: heavy(block),
                    attachments: vec![(t, u)],
                    member,
                });
            }
        }
        for j in gather(&|x| matches!(x, Slot::Extra(_))) {
            let (q, t, u, block) = joints[j];
            groups.push(MarkushGroup {
                atom: None,
                label: part.nodes[q].label.clone(),
                atoms: heavy(block),
                attachments: vec![(t, u)],
                member: None,
            });
        }
        if self.depth == 0 && !self.logic_holds(&groups)? {
            return Ok(false);
        }
        if self.markush.options.stereo && !self.stereo_agrees(joints, slots) {
            return Ok(false);
        }
        Ok(found(self, &groups))
    }

    /// R 基が H でもよいか。よければ、H を挙げたメンバーの番号。
    fn hydrogen(&self, label: &str, members: Option<usize>) -> Option<Option<usize>> {
        let Some(m) = members else {
            return self.markush.options.hydrogen.then_some(None);
        };
        if let Some(i) = self.markush.members[m].hydrogen {
            return Some(Some(i));
        }
        // 出現数の指定があれば、数は最後に調べる
        let logic = self.markush.logic.iter();
        logic
            .filter(|l| plain(&l.label) == plain(label))
            .map(|_| None)
            .next()
    }

    /// 塊 `block` がメンバーのどれかか。定義がなければ何でもよい。
    fn member(
        &self,
        members: Option<usize>,
        block: &[usize],
        attachments: &[(usize, usize)],
    ) -> Result<Option<Option<usize>>, ChemError> {
        let Some(m) = members else {
            return Ok(Some(None));
        };
        if self.depth > 50 {
            return Err(unsupported("R-group definitions are recursive"));
        }
        let mut region = vec![false; self.target.graph.atoms.len()];
        for &x in block {
            region[x] = true;
        }
        let heavy = block.iter().filter(|&&x| !self.target.hydrogen[x]).count();
        for (i, part) in &self.markush.members[m].parts {
            if part.nodes.len() - part.anchors.len() > heavy {
                continue;
            }
            let mut search = Search {
                markush: self.markush,
                part,
                target: self.target,
                region: Some(&region),
                map: vec![NONE; part.nodes.len()],
                used: vec![false; region.len()],
                steps: self.steps,
                depth: self.depth + 1,
            };
            for (&a, &(core, _)) in part.anchors.iter().zip(attachments) {
                search.map[a] = core;
                search.used[core] = true;
            }
            // 結合点の相手は、決まった原子に一致しなければならない
            let mut check = |s: &Search, _: &[MarkushGroup]| {
                part.anchors.iter().zip(attachments).all(|(&a, &(_, u))| {
                    let mut edges = part.nodes[a].edges.iter();
                    edges.any(|e| s.map[e.0] == u)
                })
            };
            if search.run(0, &mut check)? {
                return Ok(Some(Some(*i)));
            }
        }
        let terms = &self.markush.members[m].terms;
        if !terms.is_empty() {
            let (from, at): (Vec<_>, Vec<_>) = attachments.iter().copied().unzip();
            let block = terms::Block::new(self.target, block, &region, self.steps);
            for (i, term) in terms {
                if block.matches(term, &from, &at)? {
                    return Ok(Some(Some(*i)));
                }
            }
        }
        Ok(None)
    }

    fn logic_holds(&self, groups: &[MarkushGroup]) -> Result<bool, ChemError> {
        let count = |label: &str| {
            let own = groups.iter().filter(|g| plain(&g.label) == plain(label));
            let own: Vec<bool> = own.map(|g| !g.atoms.is_empty()).collect();
            (own.iter().filter(|&&x| x).count(), own.len())
        };
        for l in &self.markush.logic {
            let (n, all) = count(&l.label);
            if all == 0 {
                continue;
            }
            // 残りを H とする指定がなければ、全部埋められるときは全部埋める
            let range = l.range.as_str();
            let listed = groups.iter().any(|g| {
                plain(&g.label) == plain(&l.label) && g.atoms.is_empty() && g.member.is_some()
            });
            let full = !l.rest_h && in_range(range, all)?;
            let holds = if full {
                n == all || listed
            } else {
                in_range(range, n)?
            };
            if !holds || (!l.then.is_empty() && n > 0 && count(&l.then).0 == 0) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    // ---- 立体 ----

    /// 骨格のグラフの原子 `p` (原子 `c` の隣) に対応する化合物の原子。
    fn image(&self, c: usize, p: usize, joints: &[Joint], slots: &[Slot]) -> Option<usize> {
        let Place::Node(q) = self.part.place[c] else {
            return None;
        };
        let t = self.map[q];
        // この節に付いた R 基のうち、`s` に入った原子
        let placed = |s: usize| {
            let own = joints
                .iter()
                .zip(slots)
                .find(|(j, slot)| j.0 == q && matches!(slot, Slot::Site(i, _) if *i == s));
            own.map(|(j, _)| j.2)
        };
        match self.part.place[p] {
            Place::Node(i) => return Some(self.map[i]),
            Place::Site(s) => {
                if let Some(u) = placed(s) {
                    return Some(u);
                }
            }
            Place::Hydrogen => {}
        }
        // H の位置: 骨格にも R 基にも使われていない隣がちょうど 1 つなら、それ
        let site = |x: usize| {
            let own = joints.iter().zip(slots);
            own.filter(|(j, _)| j.0 == q && j.2 == x)
                .any(|(_, s)| matches!(s, Slot::Site(..)))
        };
        let mut free = self.target.bonds[t]
            .iter()
            .map(|b| b.0)
            .filter(|&x| !self.used[x] && !site(x));
        match (free.next(), free.next()) {
            (Some(x), None) => Some(x),
            _ => None,
        }
    }

    fn stereo_agrees(&self, joints: &[Joint], slots: &[Slot]) -> bool {
        let target = self.target;
        let center = |(c, points, sign): &(usize, [usize; 4], bool)| {
            let Place::Node(q) = self.part.place[*c] else {
                return true;
            };
            let t = self.map[q];
            let Some((_, own, other)) = target.stereo.centers.iter().find(|x| x.0 == t) else {
                return false;
            };
            let mut perm = [0; 4];
            for (i, &p) in points.iter().enumerate() {
                let x = if p == *c {
                    Some(t)
                } else {
                    self.image(*c, p, joints, slots)
                };
                match x.and_then(|x| own.iter().position(|&y| y == x)) {
                    Some(k) => perm[i] = k,
                    None => return false,
                }
            }
            let inversions = (0..4)
                .flat_map(|i| (0..i).map(move |j| (j, i)))
                .filter(|&(j, i)| perm[j] > perm[i])
                .count();
            (sign == other) == (inversions % 2 == 0)
        };
        let ends = |j: usize, k: usize| match (self.part.place[j], self.part.place[k]) {
            (Place::Node(a), Place::Node(b)) => Some((self.map[a], self.map[b])),
            _ => None,
        };
        // R 基どうしが同じになって、立体が生じなくなったのならよい
        let lost = |c: usize| match self.part.place[c] {
            Place::Node(q) => target.repeats_neighbor(self.map[q], None),
            _ => true,
        };
        self.part
            .stereo
            .centers
            .iter()
            .all(|x| center(x) || lost(x.0))
            && self.part.stereo.bonds.iter().all(|([i, j, k, l], same)| {
                let Some((a, b)) = ends(*j, *k) else {
                    return true;
                };
                let found = target.stereo.bonds.iter().find_map(|([w, x, y, z], s)| {
                    if (*x, *y) == (a, b) {
                        Some((*w, *z, *s))
                    } else if (*x, *y) == (b, a) {
                        Some((*z, *w, *s))
                    } else {
                        None
                    }
                });
                let first = self.image(*j, *i, joints, slots);
                let last = self.image(*k, *l, joints, slots);
                // 基準の置換基が違うほうを指していれば、向きは逆になる
                let agrees = match (found, first, last) {
                    (Some((w, z, s)), Some(x), Some(y)) => (*same ^ (x != w) ^ (y != z)) == s,
                    _ => false,
                };
                agrees || target.repeats_neighbor(a, Some(b)) || target.repeats_neighbor(b, Some(a))
            })
    }
}

impl Markush {
    /// 条件に使わなかった項目。空でなければ、図が求めるより広く一致することがある。
    pub fn ignored(&self) -> &[String] {
        &self.ignored
    }

    /// 位置と回数を決めた骨格の数。
    pub fn structures(&self) -> usize {
        self.parts.len()
    }

    /// 化合物が Markush 構造に含まれるか。骨格とつながっていない成分 (塩など) は問わない。
    pub fn is_match(&self, target: &MarkushTarget) -> Result<bool, ChemError> {
        self.search(target, &mut |_, _| true)
    }

    /// 骨格の置き方と R 基の割り当てが違う一致をすべて返す。骨格の対称性だけが違う
    /// ものは 1 つにまとめる。
    pub fn matches(&self, target: &MarkushTarget) -> Result<Vec<MarkushMatch>, ChemError> {
        let mut out = Vec::new();
        let mut seen = HashSet::new();
        self.search(target, &mut |s, groups| {
            let mut core: Vec<usize> = s.map.clone();
            core.sort_unstable();
            let mut key: Vec<_> = groups
                .iter()
                .map(|g| {
                    let mut attachments = g.attachments.clone();
                    attachments.sort_unstable();
                    (g.label.clone(), g.atoms.clone(), attachments)
                })
                .collect();
            key.sort_unstable();
            if !seen.insert((core, key)) {
                return false;
            }
            let mut atoms = vec![None; self.atoms];
            for (node, &t) in s.part.nodes.iter().zip(&s.map) {
                if let Some(o) = node.origin {
                    atoms[o] = atoms[o].or(Some(t));
                }
            }
            let mut covered = s.used.clone();
            for g in groups {
                g.atoms.iter().for_each(|&x| covered[x] = true);
            }
            let rest = (0..covered.len()).filter(|&x| !covered[x] && !target.hydrogen[x]);
            out.push(MarkushMatch {
                atoms,
                groups: groups.to_vec(),
                rest: rest.collect(),
            });
            out.len() >= self.options.max_matches
        })?;
        Ok(out)
    }

    fn search(&self, target: &MarkushTarget, found: &mut Found) -> Result<bool, ChemError> {
        let steps = std::cell::Cell::new(self.options.max_steps);
        let n = target.graph.atoms.len();
        let mut have = [0usize; 256];
        for a in &target.graph.atoms {
            have[a.atomic_num as usize] += 1;
        }
        for part in &self.parts {
            // 元素が足りない骨格は探すまでもない
            let mut need = [0usize; 256];
            for node in &part.nodes {
                if let Kind::Atom { z, .. } = node.kind {
                    need[z as usize] += 1;
                }
            }
            if part.nodes.len() > n || need.iter().zip(&have).any(|(q, t)| q > t) {
                continue;
            }
            let mut search = Search {
                markush: self,
                part,
                target,
                region: None,
                map: vec![NONE; part.nodes.len()],
                used: vec![false; n],
                steps: &steps,
                depth: 0,
            };
            if search.run(0, found)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
