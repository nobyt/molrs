//! 名前から得た化合物の内部表現 (フォーマット非依存)。
//!
//! - 原子はすべての水素数を明示で持つ (暗黙の原子価計算に頼らない)。
//! - mancude 環は Kekulé 形 (単結合 / 二重結合) で持つ。芳香族フラグは持たない。
//! - 立体は名前に書かれた記述子 (CIP など) のまま持つ。SMILES のような
//!   形式ごとの表現への変換は writer の役目。

/// 原子。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Atom {
    /// 元素記号 ("C", "Cl", "Na", ...)。
    pub element: String,
    pub isotope: Option<u16>,
    pub charge: i8,
    /// 結合している水素の数。
    pub hydrogens: u8,
    /// 不対電子の数。
    pub radical: u8,
    /// λ 標記で指定された結合数 (標準でない原子価)。
    pub lambda: Option<u8>,
}

/// 結合次数。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Quadruple,
}

impl BondOrder {
    pub fn from_u8(o: u8) -> BondOrder {
        match o {
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            4 => BondOrder::Quadruple,
            _ => BondOrder::Single,
        }
    }

    pub fn as_u8(self) -> u8 {
        match self {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
        }
    }
}

/// 結合 (原子番号は成分内のインデックス)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub order: BondOrder,
}

/// 立体記述子の扱い方 (絶対 / 相対 / ラセミ)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StereoMode {
    Absolute,
    /// `rel-` や `R*` (相対配置)。
    Relative,
    /// `rac-` や `RS` (ラセミ)。
    Racemic,
}

/// 名前に書かれた立体記述子。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StereoDescriptor {
    /// 四面体中心。`cip` は 'R' / 'S' / 'r' / 's'。
    Tetrahedral { atom: usize, cip: char, mode: StereoMode },
    /// 二重結合。`cip` は 'E' / 'Z'。cis/trans は `cis_trans` に元の語を残す。
    DoubleBond { a: usize, b: usize, cip: char, cis_trans: Option<String> },
    /// 環の 2 つの原子の置換基が同じ側 (cis) か反対側 (trans) か (`trans-2-methylcyclohexanol`)。
    /// 相対配置 (どちらの鏡像かは決めない)。
    RingRelative { a: usize, b: usize, cis: bool },
    /// 保持名の母体 (`uridine`, `cholestane`) に固定された空間配置。SMILES と同じ意味:
    /// `nbrs[0]` から見て残りが時計回りなら `cw`。None は水素。置換で変わらない (CIP によらない)。
    Spatial { atom: usize, nbrs: [Option<usize>; 4], cw: bool },
    /// 構造に割り当てられなかった記述子 (原文と理由)。
    Unresolved { text: String, reason: String },
}

/// 原子に付いたロカント。`parent` は母体ごとの番号
/// (0 = その成分の主母体、1 以上 = 置換基の母体)。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocantLabel {
    pub atom: usize,
    pub parent: u32,
    pub label: String,
}

/// 名前の部分文字列が表す役割。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AnnotationKind {
    /// 成分・イオン語・付加物 (`sodium`, `chloride`, `hydrate`, `hydrochloride`)。
    Component,
    /// 母体骨格 (`propan`, `benzene`, `pyridine`, `bicyclo[2.2.1]hept`)。
    Parent,
    /// 縮合環の構成成分 (`thieno`, `pyridine`, `benzo`)。
    FusionComponent,
    /// 骨格ヘテロ置換 (`oxa`, `aza`, `thia`)。
    Replacement,
    /// 橋接頭語 (`epoxy`, `methano`)。
    Bridge,
    /// 置換基 (`methyl`, `chloro`, `2-hydroxyethyl`, エステルのアルキル基)。
    Substituent,
    /// 乗法命名の連結基 (`oxy`, `methylene`)。
    Linker,
    /// 接尾語 (`ol`, `one`, `oic acid`, `amine`, `ium`, `yl`)。
    Suffix,
    /// 官能種類語 (`ether`, `ketone`, `oxide`, `oxime`, `anhydride`, `chloride`)。
    FunctionalClass,
    /// 不飽和 (`en`, `yn`, `dien`)。
    Unsaturation,
    /// 付加水素・指示水素・デヒドロ (`dihydro`, `1H`, `didehydro`, `2(1H)`)。
    Hydrogen,
    /// λ 標記 (`1lambda6`, `lambda5`)。
    Lambda,
    /// 同位体記述子 (`(13C)`, `(2H3)`, `(18O)`)。
    Isotope,
    /// 個別ロカント (`2`, `4a`, `N`, `2'`)。
    Locant,
    /// 立体記述子 (`(2R)`, `(E)`, `(1S,2R)`)。
    Stereo,
}

impl AnnotationKind {
    pub fn as_str(self) -> &'static str {
        match self {
            AnnotationKind::Component => "component",
            AnnotationKind::Parent => "parent",
            AnnotationKind::FusionComponent => "fusion_component",
            AnnotationKind::Replacement => "replacement",
            AnnotationKind::Bridge => "bridge",
            AnnotationKind::Substituent => "substituent",
            AnnotationKind::Linker => "linker",
            AnnotationKind::Suffix => "suffix",
            AnnotationKind::FunctionalClass => "functional_class",
            AnnotationKind::Unsaturation => "unsaturation",
            AnnotationKind::Hydrogen => "hydrogen",
            AnnotationKind::Lambda => "lambda",
            AnnotationKind::Isotope => "isotope",
            AnnotationKind::Locant => "locant",
            AnnotationKind::Stereo => "stereo",
        }
    }
}

/// 名前のバイト範囲と、その成分内の原子・結合の対応。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpanAnnotation {
    pub span: std::ops::Range<usize>,
    pub kind: AnnotationKind,
    pub atoms: Vec<usize>,
    pub bonds: Vec<(usize, usize)>,
}

/// 1 つの分子 (または イオン)。塩の陽イオン・陰イオン、水和水などは別の成分になる。
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Component {
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub stereo: Vec<StereoDescriptor>,
    pub locants: Vec<LocantLabel>,
    /// 名前の部分文字列とこの成分の原子・結合の対応。
    pub annotations: Vec<SpanAnnotation>,
    /// 同じ成分の個数 (`dihydrate` なら 2)。
    pub count: u32,
}

impl Component {
    pub fn charge(&self) -> i32 {
        self.atoms.iter().map(|a| a.charge as i32).sum()
    }

    /// 主母体での番号が `label` の原子。
    pub fn atom_by_locant(&self, label: &str) -> Option<usize> {
        self.locants
            .iter()
            .find(|l| l.parent == 0 && l.label == label)
            .map(|l| l.atom)
    }
}

/// 名前が表す物質全体。
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Structure {
    pub components: Vec<Component>,
}

impl Structure {
    /// 分子式 (Hill 式, 成分の個数を含む)。
    pub fn formula(&self) -> String {
        let mut counts: std::collections::BTreeMap<String, u32> = Default::default();
        for c in &self.components {
            for a in &c.atoms {
                *counts.entry(a.element.clone()).or_default() += c.count;
                if a.hydrogens > 0 {
                    *counts.entry("H".into()).or_default() += a.hydrogens as u32 * c.count;
                }
            }
        }
        let mut out = String::new();
        let mut push = |el: &str, n: u32| {
            out.push_str(el);
            if n > 1 {
                out.push_str(&n.to_string());
            }
        };
        let has_c = counts.contains_key("C");
        if has_c {
            push("C", counts["C"]);
            if let Some(&h) = counts.get("H") {
                push("H", h);
            }
        }
        for (el, &n) in &counts {
            if has_c && (el == "C" || el == "H") {
                continue;
            }
            push(el, n);
        }
        let q: i32 = self.components.iter().map(|c| c.charge() * c.count as i32).sum();
        if q != 0 {
            out.push_str(if q > 0 { "+" } else { "-" });
            if q.abs() > 1 {
                out.push_str(&q.abs().to_string());
            }
        }
        out
    }
}
