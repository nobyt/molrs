//! 語彙表。IUPAC 勧告 (1979 / 1993 / 2013) を見て書いた静的テーブル。
//!
//! 環・基・酸のテンプレートは「ロカント順に書いた SMILES」+「原子ごとのロカント」
//! で持つ。小文字 (芳香族) 原子は mancude 環の原子として扱い、Kekulé 化は
//! 置換などをすべて済ませた後で行う。

pub mod index;
mod acids;
mod groups;
pub(crate) mod ions;
pub use ions::ISOTOPIC;
pub(crate) mod rings;
mod pseudo;
pub mod steroid_mod;
mod suffixes;

pub use acids::ACIDS;
pub use groups::GROUPS;
pub use ions::IONS;
pub use rings::{rings_from, RINGS};
pub use suffixes::{AMIDO, SUFFIXES};

use std::sync::OnceLock;

use crate::dialect::DialectSet;

/// 方言検出で使う、語彙項目の性格。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LexFeature {
    /// 特記なし (どの方言でも同じ)。
    Plain,
    /// 慣用名・保持名。
    Retained,
    /// 接頭語の綴りの世代差。
    Spelling,
    /// `methylene` を =CH2 として使う。
    MethyleneYlidene,
}

/// 置換基として固定された基。
#[derive(Debug)]
pub struct GroupDef {
    pub names: &'static [&'static str],
    /// ロカント順 SMILES (最初の原子が結合点)。
    pub smiles: &'static str,
    /// 結合点 (原子, 結合次数)。
    pub attach: &'static [(usize, u8)],
    /// 原子ごとのロカント (空白区切り, "-" はなし)。None なら付けない。
    pub labels: Option<&'static str>,
    pub dialects: DialectSet,
    pub feature: LexFeature,
}

/// 保持名の環 (および官能基を含む保持母体)。
#[derive(Debug, Clone, Copy)]
pub struct RingDef {
    /// 完全な名前 (`pyridine`)。
    pub name: &'static str,
    /// 接尾語を付けるときの語幹 (`pyridin`)。名前が e で終わらなければ name と同じ。
    pub stem: &'static str,
    pub smiles: &'static str,
    /// 原子ごとのロカント (空白区切り, "-" はなし)。
    pub labels: &'static str,
    /// 指示水素の既定位置 (省略時)。
    pub default_h: Option<&'static str>,
    /// この名前そのものと両立する方言。
    pub dialects: DialectSet,
    /// 置換したときに両立する方言 (置換できない保持名は狭い)。
    pub subst_dialects: DialectSet,
    /// 置換基名 (`sulfanyl`) として使うときの方言 (母体名より広いことがある)。
    pub yl_dialects: DialectSet,
    /// 旧式の基名の語幹 (`pyrid` → `2-pyridyl`)。
    pub yl_alt: Option<&'static str>,
    /// ロカント付きで骨格原子を置き換える名前 (`1,8-naphthyridine` → (N, 2))。
    pub replace: Option<(&'static str, u32)>,
    /// 接尾語を付けられるか (phenol などは付けない)。
    pub allow_suffix: bool,
    /// 飽和の保持母体で ene/yne を付けるときの語幹 (`androstane` → `androst-4-ene`)。
    pub unsat_stem: Option<&'static str>,
}

/// 保持名の酸の派生形。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcidForm {
    Acid,
    Anion,
    Acyl,
    Amide,
    Nitrile,
    Aldehyde,
    /// `benzohydrazide` (amide の語から作る)。
    Hydrazide,
}

impl AcidForm {
    pub fn is_substituent(self) -> bool {
        matches!(self, AcidForm::Acyl)
    }
}

#[derive(Debug)]
pub struct AcidDef {
    /// `-ic acid` の語 (`acetic`)。
    pub ic: &'static str,
    pub ate: &'static str,
    pub yl: &'static str,
    pub amide: Option<&'static str>,
    pub nitrile: Option<&'static str>,
    pub aldehyde: Option<&'static str>,
    /// 酸の炭素を含む骨格 (ロカント順 SMILES)。
    pub smiles: &'static str,
    /// 酸の炭素 (カルボキシ基になる原子)。
    pub acid_atoms: &'static [usize],
    pub labels: &'static str,
    pub dialects: DialectSet,
}

impl AcidDef {
    pub fn forms(&'static self) -> impl Iterator<Item = (&'static str, AcidForm)> {
        [
            Some((self.ic, AcidForm::Acid)),
            Some((self.ate, AcidForm::Anion)),
            Some((self.yl, AcidForm::Acyl)),
            self.amide.map(|s| (s, AcidForm::Amide)),
            self.nitrile.map(|s| (s, AcidForm::Nitrile)),
            self.aldehyde.map(|s| (s, AcidForm::Aldehyde)),
        ]
        .into_iter()
        .flatten()
    }
}

/// 接尾語の付き方。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SufMode {
    /// 母体の原子に基を付ける (`ol`, `one`, `amine`)。
    OnAtom,
    /// 鎖の末端炭素を官能基の炭素にする (`oic acid`, `al`, `nitrile`)。
    Terminal,
    /// 炭素を 1 つ足して付ける (`carboxylic acid`, `carbonitrile`)。
    AddGroup,
}

#[derive(Debug)]
pub struct SuffixDef {
    pub names: &'static [&'static str],
    pub mode: SufMode,
    /// OnAtom / Terminal: 母体原子に付ける (SMILES, 次数) の列。
    /// AddGroup: 1 つだけで、その最初の原子を母体原子に単結合で付ける。
    pub groups: &'static [(&'static str, u8)],
    /// 置換基の接尾語なら結合点の次数 (yl = 1, ylidene = 2, ...)。
    pub attach_order: Option<u8>,
    /// 母体原子の電荷の変化 (ium = +1)。
    pub charge: i8,
    /// 最後の基の最後の原子に付けるロカント ("N" など)。
    pub label: Option<&'static str>,
}

/// 単原子イオン・無機の語。
#[derive(Debug, Clone, Copy)]
pub struct IonDef {
    pub names: &'static [&'static str],
    pub smiles: &'static str,
    pub kind: IonKind,
    pub dialects: DialectSet,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IonKind {
    Cation,
    /// 陰イオン。`covalent` なら置換基の語と組んで共有結合の化合物になる
    /// (`acetyl chloride`, `methyl cyanide`)。
    Anion { covalent: bool },
    /// 付加物 (`hydrochloride` → HCl)。
    Adduct,
}

/// 置換基に付ける倍数 (di, tri, ...)。
pub const BASIC_MULT: &[(&str, u32)] = &[
    ("di", 2),
    ("tri", 3),
    ("tetra", 4),
    ("penta", 5),
    ("hexa", 6),
    ("hepta", 7),
    ("octa", 8),
    ("nona", 9),
    ("deca", 10),
    ("undeca", 11),
    ("dodeca", 12),
    ("trideca", 13),
    ("tetradeca", 14),
    ("pentadeca", 15),
    ("hexadeca", 16),
    ("heptadeca", 17),
    ("octadeca", 18),
    ("nonadeca", 19),
    ("icosa", 20),
    ("eicosa", 20),
    ("henicosa", 21),
    ("docosa", 22),
    ("tricosa", 23),
    ("tetracosa", 24),
    ("pentacosa", 25),
    ("hexacosa", 26),
    ("heptacosa", 27),
    ("octacosa", 28),
    ("nonacosa", 29),
    ("triaconta", 30),
    ("hentriaconta", 31),
    ("dotriaconta", 32),
    ("tritriaconta", 33),
    ("tetratriaconta", 34),
    ("pentatriaconta", 35),
    ("hexatriaconta", 36),
    ("heptatriaconta", 37),
    ("octatriaconta", 38),
    ("nonatriaconta", 39),
    ("tetraconta", 40),
];

/// 複合基に付ける倍数 (bis, tris, ...)。
pub const COMPLEX_MULT: &[(&str, u32)] = &[
    ("bis", 2),
    ("tris", 3),
    ("tetrakis", 4),
    ("pentakis", 5),
    ("hexakis", 6),
    ("heptakis", 7),
    ("octakis", 8),
    ("nonakis", 9),
    ("decakis", 10),
    ("undecakis", 11),
    ("dodecakis", 12),
    ("tridecakis", 13),
    ("tetradecakis", 14),
    ("pentadecakis", 15),
    ("hexadecakis", 16),
    ("heptadecakis", 17),
    ("octadecakis", 18),
    ("nonadecakis", 19),
    ("icosakis", 20),
    ("henicosakis", 21),
    ("docosakis", 22),
    ("tricosakis", 23),
    ("tetracosakis", 24),
    ("pentacosakis", 25),
    ("hexacosakis", 26),
    ("heptacosakis", 27),
    ("octacosakis", 28),
    ("nonacosakis", 29),
    ("triacontakis", 30),
    ("hentriacontakis", 31),
    ("dotriacontakis", 32),
    ("tritriacontakis", 33),
    ("tetratriacontakis", 34),
    ("pentatriacontakis", 35),
    ("hexatriacontakis", 36),
    ("heptatriacontakis", 37),
    ("octatriacontakis", 38),
    ("nonatriacontakis", 39),
    ("tetracontakis", 40),
    ("hendecakis", 11),
    ("eicosakis", 20),
];

/// 骨格置換 (a 命名) の接頭語と元素。HW 名でも同じ語を使う。
/// 並びは HW の優先順 (O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Hg)。
pub const A_PREFIXES: &[(&str, &str)] = &[
    ("oxa", "O"),
    ("thia", "S"),
    ("selena", "Se"),
    ("tellura", "Te"),
    ("aza", "N"),
    ("phospha", "P"),
    ("arsa", "As"),
    ("stiba", "Sb"),
    ("bismuta", "Bi"),
    ("sila", "Si"),
    ("germa", "Ge"),
    ("stanna", "Sn"),
    ("plumba", "Pb"),
    ("bora", "B"),
    ("aluma", "Al"),
    ("galla", "Ga"),
    ("indiga", "In"),
    ("thalla", "Tl"),
    ("azonia", "N+"),
    ("phosphonia", "P+"),
    ("oxonia", "O+"),
    ("thionia", "S+"),
    ("selenonia", "Se+"),
    ("telluronia", "Te+"),
    ("iodonia", "I+"),
    ("bromonia", "Br+"),
    ("chloronia", "Cl+"),
    ("arsonia", "As+"),
    // 陰イオンの骨格置換 (`5-azonia-1-boranuidabicyclo[3.3.0]octane`, `azanida`)
    ("boranuida", "B-"),
    ("aluminuida", "Al-"),
    ("azanida", "N-"),
    ("ioda", "I"),
    ("broma", "Br"),
    ("chlora", "Cl"),
];

/// 鎖の語幹。(綴り, 炭素数, 旧綴りか)。長いものから並ぶ。
pub fn chain_stems() -> &'static [(String, u32, bool)] {
    static T: OnceLock<Vec<(String, u32, bool)>> = OnceLock::new();
    T.get_or_init(|| {
        let mut v: Vec<(String, u32, bool)> = (1..400).map(|n| (stem(n), n, false)).collect();
        v.push(("eicos".into(), 20, true));
        v.push(("heneicos".into(), 21, true));
        // `tricontane` (CAS 以前の綴り)
        for n in 30..40 {
            v.push((stem(n).replace("triacont", "tricont"), n, true));
        }
        v.sort_by(|a, b| b.0.len().cmp(&a.0.len()).then(a.1.cmp(&b.1)));
        v
    })
}

/// 炭素数 n の鎖の語幹 (`meth`, `eth`, ..., `tridec`, `henicos`, ...)。
pub fn stem(n: u32) -> String {
    match n {
        1 => "meth".into(),
        2 => "eth".into(),
        3 => "prop".into(),
        4 => "but".into(),
        5 => "pent".into(),
        6 => "hex".into(),
        7 => "hept".into(),
        8 => "oct".into(),
        9 => "non".into(),
        10 => "dec".into(),
        11 => "undec".into(),
        12 => "dodec".into(),
        20 => "icos".into(),
        21 => "henicos".into(),
        22 => "docos".into(),
        // `hectane`, `dohectane`, `undecahectane`, `octacontahectane`, `dictane`, `trictane`
        100..=399 => {
            let hundred = ["hect", "dict", "trict"][n as usize / 100 - 1];
            let head = match n % 100 {
                0 => String::new(),
                1 => "hen".into(),
                2 => "do".into(),
                k @ 3..=9 => ["tri", "tetra", "penta", "hexa", "hepta", "octa", "nona"][k as usize - 3].into(),
                k => format!("{}a", stem(k)),
            };
            format!("{head}{hundred}")
        }
        _ => {
            let unit = match n % 10 {
                0 => "",
                1 => "hen",
                2 => "do",
                3 => "tri",
                4 => "tetra",
                5 => "penta",
                6 => "hexa",
                7 => "hepta",
                8 => "octa",
                _ => "nona",
            };
            let tens = match n / 10 {
                1 => "dec",
                2 => "icos",
                3 => "triacont",
                4 => "tetracont",
                5 => "pentacont",
                6 => "hexacont",
                7 => "heptacont",
                8 => "octacont",
                _ => "nonacont",
            };
            // 母音で終わる倍数の後では icos の i を落とす (docos, tricos, tetracos)
            if tens == "icos" && unit.ends_with(['a', 'i', 'o']) {
                format!("{unit}cos")
            } else {
                format!("{unit}{tens}")
            }
        }
    }
}

/// 環の橋 (P-25.4.2.1.2, .3, .5) の名前と、1 位からの環の原子: `9,10-[1,2]benzenoanthracene`, `[3,4]epipyrrolo`。
/// 縮合の接頭語と同じ綴りになるものだけ `epi` を付ける。
pub const BRIDGE_RINGS: &[(&str, &str)] = &[
    ("benzeno", "C C C C C C"),
    ("furano", "O C C C C"),
    ("thiopheno", "S C C C C"),
    ("episelenopheno", "Se C C C C"),
    ("epipyrrolo", "N C C C C"),
    ("epipyrazolo", "N N C C C"),
    ("imidazolo", "N C N C C"),
    ("pyridino", "N C C C C C"),
    ("epipyridazino", "N N C C C C"),
    ("pyrimidino", "N C N C C C"),
    ("epipyrazino", "N C C N C C"),
    ("epipyrano", "O C C C C C"),
    ("epithiopyrano", "S C C C C C"),
    ("epi[1,3]dioxolo", "O C O C C"),
    ("epi[1,4]dioxino", "O C C O C C"),
    ("epi[1,2]oxazolo", "O N C C C"),
    ("epi[1,3]oxazolo", "O C N C C"),
    ("epi[1,3]thiazolo", "S C N C C"),
    ("epi[1,2,3]triazolo", "N N N C C"),
    ("epi[1,2,4]triazolo", "N N C N C"),
    ("epicyclopropa", "C C C"),
    ("epicyclobuta", "C C C C"),
    ("epicyclopenta", "C C C C C"),
    ("epicyclohepta", "C C C C C C C"),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stems() {
        assert_eq!(stem(13), "tridec");
        assert_eq!(stem(21), "henicos");
        assert_eq!(stem(24), "tetracos");
        assert_eq!(stem(31), "hentriacont");
        assert_eq!(stem(45), "pentatetracont");
        assert_eq!(stem(100), "hect");
        assert_eq!(stem(150), "pentacontahect");
        assert_eq!(stem(202), "dodict");
    }

    #[test]
    fn templates_parse() {
        for g in GROUPS {
            molrs::smiles::parse_smiles(g.smiles).unwrap_or_else(|e| panic!("{:?}: {e}", g.names));
        }
        for r in RINGS.iter() {
            let p = molrs::smiles::parse_smiles(r.smiles).unwrap_or_else(|e| panic!("{}: {e}", r.name));
            assert_eq!(p.atoms.len(), r.labels.split(' ').count(), "{}", r.name);
        }
        for a in ACIDS {
            let p = molrs::smiles::parse_smiles(a.smiles).unwrap_or_else(|e| panic!("{}: {e}", a.ic));
            assert_eq!(p.atoms.len(), a.labels.split(' ').count(), "{}", a.ic);
            assert!(a.acid_atoms.iter().all(|&i| i < p.atoms.len()), "{}", a.ic);
        }
    }
}
