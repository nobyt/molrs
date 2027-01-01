//! 名前の構文木。入力の span (正規化後のバイト位置) を各ノードに持つ。
//!
//! 構文木は名前の書き方をそのまま残す (どの綴り・語順・ロカントの位置を使ったか)。
//! 方言の検出 ([`crate::detect`]) はこの木を見て行う。

use std::ops::Range;

use crate::lexicon::{AcidDef, AcidForm, GroupDef, IonDef, RingDef, SuffixDef};

pub type Span = Range<usize>;

/// ロカント ("2", "4a", "2'", "N", "N'", "N1")。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locant {
    pub text: String,
    pub span: Span,
    /// λ 標記 (`1lambda6` の 6)。
    pub lambda: Option<u8>,
}

/// 名前全体。
#[derive(Debug, Clone, Default)]
pub struct NameAst {
    /// `;` で区切られた部分 (PubChem 方言)。区切りがなければ 1 つ。
    pub parts: Vec<PartAst>,
    pub semicolons: Vec<Span>,
}

/// 空白で区切られた語の並び。
#[derive(Debug, Clone)]
pub struct PartAst {
    pub words: Vec<WordAst>,
    pub span: Span,
}

/// 語。
#[derive(Debug, Clone)]
#[allow(clippy::large_enum_variant)] // 語の大半は Subst なので箱にしない
pub enum WordAst {
    /// 置換命名などの語 (`propan-2-ol`, `ethyl`, `acetate`, `pyridinium`)。
    Subst(SubstAst),
    /// 官能種類語・付加語 (`ether`, `ketone`, `oxime`, `hydrate`, ...)。
    /// `locants` は `1-oxide` の 1、`prefixes` は `N-methylhydrazone` の N-methyl。
    Class { word: ClassWord, mult: u32, locants: Vec<Locant>, prefixes: Vec<PrefixAst>, span: Span },
    /// 単原子イオンなどの語 (`sodium`, `chloride`)。
    /// `charge` は `iron(3+)`, `copper(II)` のように書かれた電荷 (なければ表の値)。
    /// `stereo` は `ethyl methyl phenyl (R)-phosphate` のリンの記述子。
    Ion { def: &'static IonDef, mult: u32, charge: Option<i8>, stereo: Option<char>, iso_span: Option<Span>, span: Span },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassWord {
    Ether,
    Ketone,
    Alcohol,
    Sulfide,
    Sulfoxide,
    Sulfone,
    Anhydride,
    /// `acetic peroxyanhydride` (P-65.7.4)
    PeroxyAnhydride,
    DithioperoxyAnhydride,
    /// `acetic selenoanhydride`, `benzoic diselenoperoxyanhydride` (P-65.7.3, P-65.7.4)
    SelenoAnhydride,
    TelluroAnhydride,
    DiselenoperoxyAnhydride,
    DitelluroperoxyAnhydride,
    ThioAnhydride,
    /// `cyclohexane-1,2-dicarboxylic imide` (`-dicarboximide` を正規化したもの): 環状のイミド
    Imide,
    Oxime,
    Hydrazone,
    Semicarbazone,
    Thiosemicarbazone,
    Hydrate,
    Oxide,
    /// `1,3,2-dioxaphosphinane 2-sulfide` (位置番号付きの =S)
    OxideS,
    /// `2-selenide` (位置番号付きの =Se)
    OxideSe,
    Selenide,
    Telluride,
    Selenoxide,
    Selenone,
    Peroxide,
    Hydroperoxide,
    Isocyanate,
    Isothiocyanate,
    Isoselenocyanate,
    Cyanate,
    Thiocyanate,
    Selenocyanate,
    Hydrosulfide,
    Isocyanide,
}

/// 立体記述子 1 つ。
#[derive(Debug, Clone)]
pub struct StereoAst {
    pub locant: Option<Locant>,
    /// "R", "S", "E", "Z", "r", "s", "R*", "RS", "cis", "trans", ...
    pub desc: String,
    pub span: Span,
}

/// `rel-` / `rac-` / `(±)` のような立体の修飾。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StereoQualifier {
    None,
    Rel,
    Rac,
}

/// 置換命名の語 (置換基の名前も同じ形)。
#[derive(Debug, Clone)]
pub struct SubstAst {
    pub stereo: Vec<StereoAst>,
    pub stereo_qualifier: StereoQualifier,
    /// 語の前の倍数 (`diethyl ether` の di)。官能種類命名でだけ使う。
    pub word_mult: u32,
    /// `methyl hydrogen ethylphosphonate` の hydrogen の数 (陰イオンのうち水素を付けて残す部位)
    pub acid_h: u8,
    /// `S-hydrogen`, `O-hydrogen`: 残す水素の付く元素
    pub acid_site: Option<&'static str>,
    /// PubChem `chlorozinc(1+)`, `chloroplatinum(1+)`, `dimethylsilylidenezirconium(2+)`: 単核の金属の母体に書いた電荷
    pub charge: Option<i8>,
    pub prefixes: Vec<PrefixAst>,
    /// `2-propanol` の 2 (母体名の前に置いたロカント)。
    pub front_locants: Option<Vec<Locant>>,
    pub parent: ParentAst,
    pub suffixes: Vec<SuffixAst>,
    pub span: Span,
}

/// 倍数の書き方。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultForm {
    /// 倍数なし。
    None,
    /// di, tri, ...
    Basic,
    /// bis, tris, ...
    Complex,
}

#[derive(Debug, Clone)]
pub struct PrefixAst {
    pub locants: Vec<Locant>,
    pub mult: u32,
    pub mult_form: MultForm,
    pub body: PrefixBody,
    pub span: Span,
}

#[derive(Debug, Clone)]
pub enum PrefixBody {
    /// 置換基。
    Subst(Box<SubstAst>),
    /// hydro (付加水素)。
    Hydro,
    /// dehydro (水素を除いて結合を 1 次増やす。ロカントは 2 つずつ組)。
    Dehydro,
    /// deoxy (糖・ヌクレオシドの位置の OH を H にする)。ロカントは炭素の位置。
    Deoxy,
    /// 指示水素 (`1H-`)。ロカントは PrefixAst.locants。
    IndicatedH,
    /// λ 標記だけの接頭語 (`1lambda6-thiolane` の 1lambda6、`lambda5-phosphane` の lambda5)。
    /// ロカントがあれば値はロカント側 (Locant.lambda) にある。
    Lambda(u8),
    /// 橋の接頭語 (`4,7-epoxy`, `1,4-methano`)。橋の原子の元素の並び (二重結合は "="、
    /// 橋頭と二重結合を分け合う `metheno`, `azeno` は前に "~")。環の橋は `@O C C C C@2,3` (環の原子と、付く位置)。
    Bridge(String),
    /// 同位体の指定 (`(18F)fluoro`, `(2H3)methyl`, `(13C)methanol`)。この接頭語を持つ置換基・母体の
    /// 原子に付く: (質量数, 元素, 個数)。
    Isotope(Vec<IsotopeSpec>),
    /// `perfluoro`, `perchloro`: この接頭語を持つ置換基・母体の炭素の水素を全部ハロゲンにする。
    Perhalo(&'static str),
}

/// 同位体の指定 1 つ: (質量数, 元素, 個数)。
/// (質量数, 元素, 個数, ロカント)。ロカントがなければ既定の位置。
pub type IsotopeSpec = (u16, String, u8, Vec<String>);

/// 括弧の種類 (方言検出用)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bracket {
    None,
    Round,
    Square,
    Curly,
}

/// 骨格の種類。
#[derive(Debug, Clone)]
pub enum ParentKind {
    /// 直鎖 (炭素数)。
    Chain(u32),
    /// 単環 `cyclo` (環員数)。
    Cycle(u32),
    /// von Baeyer 二環 `bicyclo[a.b.c]`。
    Bicyclo([u32; 3]),
    /// von Baeyer 多環 `tricyclo[a.b.c.d^{x,y}]` (主環と主橋 + 副橋 (長さ, x, y))。
    Polycyclo { main: [u32; 3], sec: Vec<[u32; 3]> },
    /// 環集合 `1,4'-bipiperidine` (成分, 結合するロカントの組)。2 つ目の成分のロカントには ' が付く。
    /// `double`: `5,5'-bi(1,3-thiazolidinylidene)` (成分を二重結合でつなぐ)
    Assembly { comp: Box<SubstAst>, links: Vec<(Locant, Locant)>, double: bool },
    /// 環成分のスピロ `spiro[indene-1,4'-piperidine]` (成分と、成分 i と i+1 のスピロ原子)。
    SpiroRings { comps: Vec<SubstAst>, links: Vec<(Locant, Locant)> },
    /// モノスピロ `spiro[a.b]`。
    Spiro([u32; 2]),
    /// 単環だけのポリスピロ `dispiro[4.2.4^8.2^5]` (項ごとに原子数と戻るスピロ原子、スピロ原子の数)。
    PolySpiro { items: Vec<(u32, Option<u32>)>, k: u32 },
    /// 保持名の環・母体 (固定データ)。
    Ring(&'static RingDef),
    /// Hantzsch–Widman 名 (環員数, 飽和か, ヘテロ原子 (位置, 元素))。
    Hw { size: u32, saturated: bool },
    /// 置換基として固定された基 (`chloro`, `amino`, `phenyl`, ...)。
    Group(&'static GroupDef),
    /// 保持名の酸とその派生形 (`acetic acid`, `acetyl`, `benzamide`)。
    Acid(&'static AcidDef, AcidForm),
    /// `amine` (NH3 を母体にした旧形式)。
    Amine,
    /// 縮合命名 (`thieno[2,3-b]pyridine`)。
    Fused { prefixes: Vec<FusionPrefix>, base: FusionComp, base_span: Span },
    /// benzo + 単環ヘテロ環 (`1-benzothiepine`)。ヘテロ原子は replacements
    /// (ロカントは縮合系の番号)。
    BenzoHw { size: u32 },
    /// CAS の接合命名 `benzenemethanol`, `2-pyridineacetic acid`, `indole-3-acetic acid`
    /// (環, 接尾語を持つ鎖, 環のどこに付くか)。鎖の炭素は α, β, ... で呼ぶ。
    Conjunctive { ring: Box<ParentAst>, chain: Box<ParentAst>, at: Vec<Locant>, mult: u32 },
    /// 乗法命名 `2,2'-oxydiethanol`, `1,1'-methylenebis(benzene)` (連結基, 単位, 個数,
    /// 単位のどこに付くか (2 つ目以降は ' 付き))。
    Multiplied { linker: Box<SubstAst>, unit: Box<SubstAst>, count: u32, unit_locants: Vec<Locant> },
    /// 二価の基を順につないだ連結基 `oxymethylene`, `methylenecarbonyl`,
    /// `imino-1,4-phenylenecarbonylimino` (最初の基の端と最後の基の端が結合点)。
    LinkerChain(Vec<SubstAst>),
}

/// 縮合の成分。
#[derive(Debug, Clone)]
pub enum FusionComp {
    /// 保持名の環 (+ naphthyridine などの置き換え)。
    Ring(&'static RingDef, Vec<Replacement>),
    /// Hantzsch–Widman の不飽和環。
    Hw { size: u32, reps: Vec<Replacement> },
    /// `cyclopenta` などの炭素環 (環員数)。
    Carbo(u32),
    /// `[1,5]benzothiazepine` (benzo + 単環ヘテロ環。ロカントは置き換えの位置)。
    BenzoHw { size: u32, reps: Vec<Replacement> },
}

/// 縮合記述子の 1 組 (`2,3-b` / `b` / `1,2,3-de`)。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusionLink {
    /// 付加成分側のロカント (プライムを除いたもの)。空なら既定 (1,2,...)。
    pub locants: Vec<String>,
    /// 基本成分の周囲の結合の文字。
    pub letters: Vec<char>,
    /// 高次の縮合 `pyrido[3',2':4,5]thieno[...]`: 次の (名前で後ろの) 成分の側のロカント。
    /// 空でなければ letters は空。
    pub parent_locants: Vec<String>,
    /// `parent_locants` に付いていたプライムの数: どの次数の成分に付くか (P-25.3.4.1.1)。
    /// `letters` があるときは文字のプライムの数: 多重母体の何番目の基本成分に付くか。
    pub parent_level: usize,
}

/// 縮合接頭語 (`thieno[2,3-b]`, `dibenzo[b,d]`)。
#[derive(Debug, Clone)]
pub struct FusionPrefix {
    pub comp: FusionComp,
    pub mult: u32,
    /// 組の数は mult と同じ。
    pub links: Vec<FusionLink>,
    /// 多重母体 (`benzo[1,2-b:4,5-b']difuran`, P-25.3.7): 2 つ目からの基本成分への付き方。
    pub parents: Vec<FusionLink>,
    pub span: Span,
}

/// 骨格原子の置き換え (a 命名 / HW のヘテロ原子)。
#[derive(Debug, Clone)]
pub struct Replacement {
    pub locants: Vec<Locant>,
    pub mult: u32,
    pub element: &'static str,
    pub span: Span,
}

/// 不飽和 (`-2-en`, `-1,3-dien`, `yn`)。
#[derive(Debug, Clone)]
pub struct UnsatAst {
    pub locants: Vec<Locant>,
    pub mult: u32,
    /// 2 = ene, 3 = yne
    pub order: u8,
    pub span: Span,
    /// ロカントを除いた不飽和語本体の位置 (`en`, `dien`, `yn`)。
    pub name_span: Span,
}

#[derive(Debug, Clone)]
pub struct ParentAst {
    pub kind: ParentKind,
    pub replacements: Vec<Replacement>,
    pub unsat: Vec<UnsatAst>,
    /// 綴りの注記 (方言検出用): `eicos` など。
    pub spelling: Option<&'static str>,
    /// 母体名の直前に書かれた位置 (`1,3-thiazole` の 1,3 は replacements 側)。
    pub span: Span,
}

#[derive(Debug, Clone)]
pub struct SuffixAst {
    pub locants: Vec<Locant>,
    pub mult: u32,
    pub def: &'static SuffixDef,
    /// 付加水素 `2(1H)` の 1H。
    pub added_h: Vec<Locant>,
    /// 接尾語の原子の同位体 `propan(18O)amide`, `purin-6-(15N)amine`。
    pub isotope: Vec<IsotopeSpec>,
    /// 同位体記述子の位置 (`(18O)` など)。
    pub iso_span: Option<Span>,
    pub span: Span,
    /// ロカント・同位体を除いた接尾語本体の位置 (`ol`, `diol`, `carboxylic acid`)。
    pub name_span: Span,
}

impl SubstAst {
    /// 置換基 (yl, ylidene, oyl, ...) の語か。
    pub fn is_substituent(&self) -> bool {
        match &self.parent.kind {
            ParentKind::Group(_) => true,
            ParentKind::Acid(_, f) => f.is_substituent() || self.suffixes.iter().any(|s| s.def.attach_order.is_some()),
            ParentKind::Multiplied { unit, .. } => unit.is_substituent(),
            ParentKind::LinkerChain(_) => true,
            // CAS `1-pyrrolidineacetyl chloride`: 接合名の鎖がアシル
            ParentKind::Conjunctive { chain, .. } if matches!(chain.kind, ParentKind::Acid(_, f) if f.is_substituent()) => true,
            _ => self.suffixes.iter().any(|s| s.def.attach_order.is_some()),
        }
    }
}
