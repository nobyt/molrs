//! 方言 (命名規約) の識別。
//!
//! 名前の表記上の特徴ひとつひとつを [`DialectFeature`] として記録し、その特徴と
//! 両立する方言の集合 ([`DialectSet`]) を付ける。名前全体として両立する方言は、
//! すべての特徴の集合の積で決まる。

use std::fmt;
use std::ops::Range;

/// 命名規約。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Dialect {
    /// IUPAC 1979 規則 (Blue Book 1979)。
    Iupac1979,
    /// IUPAC 1993 Guide。
    Iupac1993,
    /// IUPAC 2013 勧告の優先 IUPAC 名 (PIN)。
    Iupac2013Pin,
    /// IUPAC 2013 勧告で一般命名 (GIN) として許される名前。
    Iupac2013Gin,
    /// PubChem の IUPAC Name 欄 (OpenEye Lexichem 生成) の書き方。
    PubChem,
    /// CAS 索引名の書き方 (語順の倒置を除く)。
    Cas,
}

impl Dialect {
    pub const ALL: [Dialect; 6] = [
        Dialect::Iupac1979,
        Dialect::Iupac1993,
        Dialect::Iupac2013Pin,
        Dialect::Iupac2013Gin,
        Dialect::PubChem,
        Dialect::Cas,
    ];

    fn bit(self) -> u8 {
        1 << (self as u8)
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Dialect::Iupac1979 => "IUPAC-1979",
            Dialect::Iupac1993 => "IUPAC-1993",
            Dialect::Iupac2013Pin => "IUPAC-2013-PIN",
            Dialect::Iupac2013Gin => "IUPAC-2013-GIN",
            Dialect::PubChem => "PubChem",
            Dialect::Cas => "CAS",
        }
    }
}

/// 方言の集合 (ビット集合)。
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct DialectSet(pub u8);

impl DialectSet {
    pub const NONE: DialectSet = DialectSet(0);
    pub const ALL: DialectSet = DialectSet(0b11_1111);

    pub const fn of(ds: &[Dialect]) -> DialectSet {
        let mut b = 0u8;
        let mut i = 0;
        while i < ds.len() {
            b |= 1 << (ds[i] as u8);
            i += 1;
        }
        DialectSet(b)
    }

    pub fn contains(self, d: Dialect) -> bool {
        self.0 & d.bit() != 0
    }

    pub fn intersect(self, o: DialectSet) -> DialectSet {
        DialectSet(self.0 & o.0)
    }

    pub fn union(self, o: DialectSet) -> DialectSet {
        DialectSet(self.0 | o.0)
    }

    pub fn is_empty(self) -> bool {
        self.0 == 0
    }

    pub fn iter(self) -> impl Iterator<Item = Dialect> {
        Dialect::ALL.into_iter().filter(move |d| self.contains(*d))
    }
}

impl fmt::Debug for DialectSet {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{{")?;
        for (i, d) in self.iter().enumerate() {
            if i > 0 {
                write!(f, ", ")?;
            }
            write!(f, "{}", d.as_str())?;
        }
        write!(f, "}}")
    }
}

impl fmt::Display for DialectSet {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self, f)
    }
}

use Dialect::*;

/// よく使う方言の組。
pub mod sets {
    use super::*;
    /// IUPAC 1993 以降の一般的な書き方 (+ PubChem)。
    pub const MODERN: DialectSet = DialectSet::of(&[Iupac1993, Iupac2013Pin, Iupac2013Gin, PubChem]);
    /// 2013 勧告の書き方 (+ PubChem はこちらに従うことが多い)。
    pub const IUPAC2013: DialectSet = DialectSet::of(&[Iupac2013Pin, Iupac2013Gin, PubChem]);
    /// 2013 PIN を除く全部 (慣用名・一般名として許容)。
    pub const NOT_PIN: DialectSet =
        DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin, PubChem, Cas]);
    /// 旧規則 (1979 / 1993) と 2013 GIN。
    pub const TRADITIONAL: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin]);
    /// 1979 と CAS。
    pub const OLD_CAS: DialectSet = DialectSet::of(&[Iupac1979, Cas]);
    /// 旧規則と CAS。
    pub const OLD: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993, Cas]);
    /// PubChem だけ。
    pub const PUBCHEM: DialectSet = DialectSet::of(&[PubChem]);
}

/// 特徴の種類。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FeatureKind {
    /// `2-propanol` のように、接尾語・不飽和のロカントを母体名の前に置く。
    LocantBeforeParent,
    /// `propan-2-ol` のように、ロカントを接尾語・語尾の直前に置く。
    LocantBeforeSuffix,
    /// ロカントを省略し、規則で補った (値は補った位置)。
    LocantOmitted(String),
    /// 指示水素を省略し、規則で補った (値は補った位置)。
    IndicatedHydrogenOmitted(String),
    /// 慣用名・保持名を使った (値はその名前)。
    RetainedName(String),
    /// 置換を許さない (方言のある) 保持名を置換した。
    SubstitutedRetainedName(String),
    /// 接頭語の世代差 (`mercapto` / `sulfanyl` など。値は接頭語)。
    PrefixSpelling(String),
    /// 鎖の語幹の綴り (`eicosane` / `icosane`)。
    StemSpelling(String),
    /// hydro 接頭語の位置 (true = アルファベット順に混ぜる旧形式)。
    HydroAlphabetized(bool),
    /// 不飽和の置換基で、結合位置のロカントを省略 (`prop-2-enyl`)。
    YlLocantOmitted,
    /// 多成分を `;` で区切る (PubChem)。
    SemicolonComponents,
    /// 官能種類命名 (`ethyl alcohol`, `methyl chloride`, `diethyl ether`)。
    FunctionalClass(String),
    /// `methylamine` のように `amine` を母体にした名前。
    AmineParent,
    /// `hydrochloride` などの付加塩の書き方。
    AdductSalt(String),
    /// λ 標記。
    LambdaConvention,
    /// 入れ子の接頭語を括弧なしでつなげる (PubChem/Lexichem の `2-phenylethylamino`)。
    UnbracketedNesting,
    /// 接合命名 (`benzenemethanol`)。CAS と 1993 以前で使い、2013 の PIN では使わない。
    Conjunctive,
    /// `methylene` を =CH2 の意味で使う。
    MethyleneAsYlidene,
    /// 立体記述子の書き方 (値は説明)。
    StereoStyle(String),
}

/// 名前の中で見つかった、方言を識別する特徴。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DialectFeature {
    pub kind: FeatureKind,
    /// 元の入力文字列での文字位置 (char 単位)。
    pub span: Range<usize>,
    /// この特徴と両立する方言。
    pub compatible: DialectSet,
    /// 根拠となる規則番号 (確かなものだけ)。
    pub rule: Option<&'static str>,
    pub note: String,
}

/// 特徴の集合から、名前全体と両立する方言を求める。
pub fn overall(features: &[DialectFeature]) -> DialectSet {
    features
        .iter()
        .fold(DialectSet::ALL, |acc, f| acc.intersect(f.compatible))
}
