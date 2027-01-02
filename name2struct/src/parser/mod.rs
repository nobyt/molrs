//! 名前の構文解析。
//!
//! 再帰下降で、曖昧な箇所 (語幹の長さ、`tridecyl` = tri+decyl か C13 か、
//! 括弧なしの複合置換基など) は全部の解釈を候補として返す。どれを採るかは
//! 組み立て ([`crate::build`]) が、構造として成り立つ最初の候補で決める。

pub(crate) mod lexer;
mod rank;
pub(crate) use rank::ring_kind;
use rank::*;

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use crate::ast::*;
use crate::lexicon::{
    chain_stems, AcidForm, A_PREFIXES, ACIDS, BASIC_MULT, COMPLEX_MULT, GROUPS, IONS, rings_from, RINGS,
    SUFFIXES,
};

pub use lexer::Lexer;

/// 1 つの語について、可能な解釈の全部。
pub type WordAlts = Vec<WordAst>;

/// 個数とも読める、同じ元素の鎖の陰イオン。
const CHAIN_ANIONS: &[&str] = &[
    "dioxidanide", "disulfanide", "trisulfanide", "tetrasulfanide", "pentasulfanide", "diselanide", "diazanide", "diphosphanide",
    "trisulfanediide", "tetrasulfanediide", "pentasulfanediide", "hexasulfanediide",
    "disulfide", "trisulfide", "tetrasulfide", "pentasulfide", "hexasulfide", "diselenide",
];

/// 構文解析の結果 (語ごとの候補)。
#[derive(Debug, Clone)]
pub struct ParsedName {
    /// `;` で区切った部分 → 語 → 候補。
    pub parts: Vec<(Vec<WordAlts>, Span)>,
    pub semicolons: Vec<Span>,
}

thread_local! {
    /// 候補の上限を広げて読んでいる最中 ([`wide`])。
    static WIDE: std::cell::Cell<usize> = const { std::cell::Cell::new(1) };
    /// 上限で候補を捨てた (正しい読みもその中にあったかもしれない)。
    static CUT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// 括弧の中の候補の上限だけを広げて読んでいる最中 ([`wide_inner`])。
    static WIDE_INNER: std::cell::Cell<usize> = const { std::cell::Cell::new(1) };
}

thread_local! {
    /// 0 でなければ、括弧の中の読みを「それだけで組み立てられるもの」のうち順位の高いこの数だけに絞る ([`buildable_inner`])。
    static BUILDABLE: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// 括弧の中を、単独で組み立てられる読みの上位 `keep` 個だけにして読む。括弧が深く並ぶ長い系統名 (PubChem の
/// 自動生成名) では候補が括弧の数だけ掛け算で増え、正しい読みが上限で捨てられる。内側から順に絞れば増えない。
pub(crate) fn buildable_inner<T>(keep: usize, f: impl FnOnce() -> T) -> T {
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            BUILDABLE.with(|c| c.set(0));
        }
    }
    BUILDABLE.with(|c| c.set(keep));
    let _restore = Restore;
    f()
}

fn max_alts() -> usize {
    48 * WIDE.with(|c| c.get())
}

/// 括弧の中の読みがこれより多ければ順位の高いものだけを残す。
fn crowded() -> usize {
    12 * WIDE.with(|c| c.get()) * WIDE_INNER.with(|c| c.get())
}

fn cut() {
    CUT.with(|c| c.set(true));
}

/// `f` で候補を捨てたかどうかも返す。
pub(crate) fn watch_cut<T>(f: impl FnOnce() -> T) -> (T, bool) {
    // 入れ子の呼び出し (`parse` の中の `parse`) でも外側の印を消さない
    let outer = CUT.with(|c| c.replace(false));
    let r = f();
    let cut = CUT.with(|c| c.get());
    CUT.with(|c| c.set(outer || cut));
    (r, cut)
}

/// 括弧の中の候補の上限だけを広げて読む。[`wide`] は語全体の候補も増えるので、組み立ての試行の上限に
/// かかって正しい読みに届かないことがある (`2-[[3-(1H-1,2,4-triazol-5-ylsulfanylmethyl)phenyl]methylcarbamoylamino]...`)。
pub(crate) fn wide_inner<T>(times: usize, f: impl FnOnce() -> T) -> T {
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            WIDE_INNER.with(|c| c.set(1));
        }
    }
    WIDE_INNER.with(|c| c.set(times));
    let _restore = Restore;
    f()
}

/// 候補の上限を広げて読む。深い入れ子の長い名前では、ふだんの上限で正しい読みが捨てられることがある。
pub(crate) fn wide<T>(times: usize, f: impl FnOnce() -> T) -> T {
    // panic しても元の上限に戻す
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            WIDE.with(|c| c.set(1));
        }
    }
    WIDE.with(|c| c.set(times));
    let _restore = Restore;
    f()
}

/// `(tert-butoxycarbonyl)` には同じ構造になる読みが 3 つある: 基 carbonyl に tert-butoxy、`carbon` + `yl`、
/// 接尾語 carbonyl (酸素の基には付かないので組み立てられない)。括弧ごとに 3 倍になり、深い入れ子で
/// 正しい読みが押し出されるので、基 carbonyl の読みがあればそれだけを残す。
fn drop_same_carbonyl(alts: &mut Vec<SubstAst>) {
    let group = |s: &SubstAst, name: &str| matches!(&s.parent.kind, ParentKind::Group(g) if g.names.contains(&name));
    if !alts.iter().any(|s| group(s, "carbonyl") && s.suffixes.is_empty()) {
        return;
    }
    alts.retain(|s| {
        let bare = s.prefixes.is_empty() && s.stereo.is_empty();
        let oxy = matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0].ends_with("oxy"));
        match s.suffixes.as_slice() {
            [x] if x.locants.is_empty() && x.mult == 1 => {
                !(group(s, "carbon") && x.def.names.contains(&"yl") || bare && oxy && x.def.names.contains(&"carbonyl"))
            }
            _ => true,
        }
    });
}

type BodyAlt = (Vec<PrefixAst>, Option<Vec<Locant>>, ParentAst, Vec<SuffixAst>);
type Memo = HashMap<(usize, usize), Rc<Vec<BodyAlt>>>;
/// 母体の候補: (母体, 終わりの位置, 直前のロカントを使ったか)
type Cores = Vec<(ParentAst, usize, bool)>;
/// (始まり, 終わり, 縮合の入れ子の深さ, 連結基を読んでいる範囲): 母体の候補はこれらだけで決まる
type CoreKey = (usize, usize, u32, Vec<(usize, usize)>);

pub struct Parser<'a> {
    lx: Lexer<'a>,
    memo: RefCell<Memo>,
    /// 乗法命名の連結基を読んでいる範囲 (同じ範囲で再帰しない)。
    mult_busy: RefCell<Vec<(usize, usize)>>,
    linker_memo: RefCell<HashMap<(usize, usize), Rc<Linkers>>>,
    /// 直前のロカントのない母体の候補 ([`Parser::parent_core`])
    core_memo: RefCell<HashMap<CoreKey, Rc<Cores>>>,
    fusion_depth: std::cell::Cell<u32>,
    subst_depth: std::cell::Cell<u32>,
}

/// 接頭語・置換基の再帰の上限 (入れ子の括弧 1 段で 2-3、並んだ接頭語 1 つで 1 進む)。
/// 96 ではデバッグビルドのテストスレッド (2 MB) のスタックがあふれる
const MAX_DEPTH: u32 = 64;
/// `crate::parse` が用意した大きいスタックの上での上限
const MAX_DEPTH_DEEP: u32 = 640;

thread_local! {
    static DEPTH_LIMIT: std::cell::Cell<u32> = const { std::cell::Cell::new(MAX_DEPTH) };
}

/// このスレッドのスタックは大きい
pub fn allow_deep() {
    DEPTH_LIMIT.with(|c| c.set(MAX_DEPTH_DEEP));
}

/// HW 名の語尾: (綴り (末尾の e を除く), 環員数, 飽和か)。
const HW_ENDINGS: &[(&str, u32, bool)] = &[
    ("iridin", 3, true),
    ("iran", 3, true),
    ("irin", 3, false),
    ("iren", 3, false),
    ("etidin", 4, true),
    ("etan", 4, true),
    ("et", 4, false),
    ("olidin", 5, true),
    ("olan", 5, true),
    ("ol", 5, false),
    ("inan", 6, true),
    ("inin", 6, false),
    ("an", 6, true),
    ("in", 6, false),
    ("epan", 7, true),
    ("epin", 7, false),
    ("ocan", 8, true),
    ("ocin", 8, false),
    ("onan", 9, true),
    ("onin", 9, false),
    ("ecan", 10, true),
    ("ecin", 10, false),
];

/// 11 員環以上の単環ヘテロ環 (`[1,4,7]trioxacyclododecine`, P-25.2.2.1.2) の語尾を加えたもの。
fn hw_endings(cyclo: bool) -> impl Iterator<Item = (&'static str, u32, bool)> {
    static BIG: std::sync::LazyLock<Vec<(String, u32)>> =
        std::sync::LazyLock::new(|| (11..=60).map(|n| (format!("cyclo{}in", crate::lexicon::stem(n)), n)).collect());
    HW_ENDINGS.iter().copied().chain(BIG.iter().filter(move |_| cyclo).map(|(e, n)| (e.as_str(), *n, false)))
}

const CLASS_WORDS: &[(&str, ClassWord)] = &[
    ("ether", ClassWord::Ether),
    ("ketone", ClassWord::Ketone),
    ("alcohol", ClassWord::Alcohol),
    ("sulfide", ClassWord::Sulfide),
    ("sulfoxide", ClassWord::Sulfoxide),
    ("sulfone", ClassWord::Sulfone),
    ("anhydride", ClassWord::Anhydride),
    ("peroxyanhydride", ClassWord::PeroxyAnhydride),
    ("thioanhydride", ClassWord::ThioAnhydride),
    ("imide", ClassWord::Imide),
    ("dithioperoxyanhydride", ClassWord::DithioperoxyAnhydride),
    ("selenoanhydride", ClassWord::SelenoAnhydride),
    ("telluroanhydride", ClassWord::TelluroAnhydride),
    ("diselenoperoxyanhydride", ClassWord::DiselenoperoxyAnhydride),
    ("ditelluroperoxyanhydride", ClassWord::DitelluroperoxyAnhydride),
    ("oxime", ClassWord::Oxime),
    ("hydrazone", ClassWord::Hydrazone),
    ("semicarbazone", ClassWord::Semicarbazone),
    ("thiosemicarbazone", ClassWord::Thiosemicarbazone),
    ("hydrate", ClassWord::Hydrate),
    ("oxide", ClassWord::Oxide),
    ("selenide", ClassWord::Selenide),
    ("telluride", ClassWord::Telluride),
    ("selenoxide", ClassWord::Selenoxide),
    ("selenone", ClassWord::Selenone),
    ("peroxide", ClassWord::Peroxide),
    ("hydroperoxide", ClassWord::Hydroperoxide),
    ("isocyanate", ClassWord::Isocyanate),
    ("isothiocyanate", ClassWord::Isothiocyanate),
    ("isoselenocyanate", ClassWord::Isoselenocyanate),
    ("cyanate", ClassWord::Cyanate),
    ("thiocyanate", ClassWord::Thiocyanate),
    ("selenocyanate", ClassWord::Selenocyanate),
    ("hydrosulfide", ClassWord::Hydrosulfide),
    ("mercaptan", ClassWord::Hydrosulfide),
    ("isocyanide", ClassWord::Isocyanide),
];

const STEREO_DESCS: &[&str] = &[
    "trans", "cis", "R*", "S*", "r*", "s*", "RS", "SR", "Ra", "Sa", "R", "S", "E", "Z", "r", "s", "M", "P",
    // ステロイドの環の面 (`(3beta,5alpha)`)
    "alpha", "beta", "xi",
];

/// `2+`, `+`, `1-`, `II`, `0` を電荷にする (ローマ数字は酸化数 = 正の電荷)。
fn charge_text(t: &str) -> Option<i8> {
    if let Some(n) = t.strip_suffix('+') {
        return if n.is_empty() { Some(1) } else { n.parse().ok() };
    }
    if let Some(n) = t.strip_suffix('-') {
        return if n.is_empty() { Some(-1) } else { n.parse::<i8>().ok().map(|x| -x) };
    }
    if t == "0" {
        return Some(0);
    }
    let roman = ["i", "ii", "iii", "iv", "v", "vi", "vii", "viii"];
    roman.iter().position(|r| *r == t.to_ascii_lowercase()).map(|k| k as i8 + 1)
}

fn is_vowel(c: u8) -> bool {
    matches!(c, b'a' | b'e' | b'i' | b'o' | b'u' | b'y')
}

impl<'a> Parser<'a> {
    pub fn new(text: &'a str) -> Parser<'a> {
        Parser {
            lx: Lexer::new(text),
            memo: RefCell::new(HashMap::new()),
            mult_busy: RefCell::new(Vec::new()),
            linker_memo: RefCell::new(HashMap::new()),
            core_memo: RefCell::new(HashMap::new()),
            fusion_depth: std::cell::Cell::new(0),
            subst_depth: std::cell::Cell::new(0),
        }
    }

    /// 名前全体を解析する。
    pub fn parse(&self) -> ParsedName {
        let text = self.lx.text();
        let mut parts = Vec::new();
        let mut spans: Vec<Vec<(usize, usize)>> = Vec::new();
        let mut semicolons = Vec::new();
        for (ps, pe) in self.lx.split_top(0, text.len(), b';') {
            if pe < text.len() {
                semicolons.push(pe..pe + 1);
            }
            let (ps, pe) = self.lx.trim(ps, pe);
            let mut words: Vec<(usize, usize)> = self.lx.split_top(ps, pe, b' ');
            // "acid", "hydrogen ..." は前後の語とまとめる
            let mut merged: Vec<(usize, usize)> = Vec::new();
            let mut i = 0;
            while i < words.len() {
                let (s, e) = words[i];
                let w = self.lx.lo(s, e);
                let two = if i + 1 < words.len() { format!("{} {}", w, self.lx.lo(words[i + 1].0, words[i + 1].1)) } else { String::new() };
                // `(11C)carbon dioxide`
                let bare = self.lx.isotope_spec(s, e).map_or(two.as_str(), |x| two.get(x.1 - s..).unwrap_or_default());
                if !two.is_empty() && RINGS.iter().any(|r| r.name == bare) {
                    merged.push((s, words[i + 1].1));
                    i += 2;
                    continue;
                }
                if (w == "acid" || w.strip_suffix("-acid").is_some_and(|l| l.split(',').all(|x| matches!(x, "o" | "s" | "se")))) && !merged.is_empty() {
                    merged.last_mut().unwrap().1 = e;
                } else if matches!(w, "hydrogen" | "dihydrogen" | "trihydrogen" | "tetrahydrogen" | "pentahydrogen" | "hexahydrogen" | "heptahydrogen" | "s-hydrogen" | "o-hydrogen" | "o,o-dihydrogen" | "o,s-dihydrogen" | "s,s-dihydrogen" | "o'-hydrogen" | "o,o'-dihydrogen") && i + 1 < words.len() {
                    merged.push((s, words[i + 1].1));
                    i += 1;
                } else {
                    merged.push((s, e));
                }
                i += 1;
            }
            words = merged;
            let alts: Vec<WordAlts> = words.iter().map(|&(s, e)| self.word(s, e)).collect();
            parts.push((alts, ps..pe));
            spans.push(words);
        }
        let whole = semicolons.is_empty();
        for ((alts, _), spans) in parts.iter_mut().zip(&spans) {
            self.chain_or_count(alts, spans, whole);
        }
        ParsedName { parts, semicolons }
    }

    /// 個数とも同じ元素の鎖とも読める陰イオンの語の読み方を 1 つに決める。
    /// `disulfanide` は、1 価の陽イオン 1 つと (または 1 語だけ) なら HSS⁻ (`sodium disulfanide`)、ほかは 2 つの HS⁻
    /// (`calcium disulfanide`)。`tetrasulfide` は 1, 2 族の金属とだけ S₄²⁻ (`sodium tetrasulfide`; `copper indium disulfide` は個数)。
    /// `tetrasulfanediide` はいつも鎖。
    fn chain_or_count(&self, words: &mut [WordAlts], spans: &[(usize, usize)], whole: bool) {
        for i in 0..words.len() {
            let t = self.lx.lo(spans[i].0, spans[i].1);
            if !CHAIN_ANIONS.contains(&t) {
                continue;
            }
            let chain = if t.ends_with("diide") {
                true
            } else if !whole || i + 1 != words.len() || i > 1 {
                false
            } else if i == 0 {
                !t.ends_with("ide") || t.ends_with("anide")
            } else {
                // 陽イオンの語の (電荷の合計, 個数が書いてあるか, 1, 2 族か)
                let metal = words[0].iter().find_map(|a| match a {
                    WordAst::Ion { def, mult, charge, .. } if def.kind == crate::lexicon::IonKind::Cation => {
                        let q = charge.map_or_else(|| if def.smiles.ends_with("+]") { 1 } else { def.smiles.trim_end_matches(']').bytes().last().map_or(0, |c| i32::from(c) - 48) }, i32::from);
                        let s_block = ["Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr", "Ba", "NH4"].iter().any(|e| def.smiles.strip_prefix('[').is_some_and(|r| r.strip_prefix(e).is_some_and(|r| r.starts_with('+'))));
                        Some((q * i32::try_from(*mult).unwrap_or(1), *mult > 1, s_block))
                    }
                    _ => None,
                });
                let first = self.lx.lo(spans[0].0, spans[0].1);
                match metal {
                    Some((q, _, _)) if t.ends_with("anide") => q == 1,
                    Some((q, written, s_block)) => s_block && (!written || q == 2),
                    // `calcium` も `ium` で終わるので、金属でないとき
                    None => t.ends_with("anide") && first.ends_with("ium") && !["di", "tri"].iter().any(|m| first.starts_with(m)) && !["diium", "triium", "bis(", "tris("].iter().any(|m| first.contains(m)),
                }
            };
            words[i].retain(|a| match a {
                WordAst::Ion { def, mult, .. } => (*mult == 1 && def.names.contains(&t)) == chain,
                WordAst::Subst(s) => s.word_mult == 1 || !chain,
                _ => !chain,
            });
        }
    }

    // ------------------------------------------------------------------
    // 語
    // ------------------------------------------------------------------

    /// イオンの名前の前の質量数 `(18F)`, `(14C,15N)` と、その後の位置。ロカントの付いたものは読まない。
    fn ion_isotopes(&self, p: usize, en: usize) -> (Vec<(u16, String, usize)>, usize) {
        match self.lx.isotope_spec(p, en) {
            Some((specs, q)) if specs.iter().all(|x| x.3.is_empty()) => (specs.into_iter().map(|x| (x.0, x.1, x.2 as usize)).collect(), q),
            _ => (Vec::new(), p),
        }
    }

    fn word(&self, st: usize, en: usize) -> WordAlts {
        let mut out = Vec::new();
        let mut starts: Vec<(u32, usize)> = vec![(1, st)];
        for (m, p) in self.lx.mults(st, BASIC_MULT) {
            starts.push((m, p));
        }
        // CAS の `monohydrochloride`
        if self.lx.lo(st, en).starts_with("mono") {
            starts.push((1, st + 4));
        }
        // 1-oxide, 1,4-dioxide
        let mut loc_starts: Vec<(Vec<Locant>, u32, usize)> = Vec::new();
        if let Some((locs, q)) = self.lx.locant_list(st, en) {
            if self.lx.byte(q) == Some(b'-') {
                loc_starts.push((locs.clone(), 1, q + 1));
                for (m, q2) in self.lx.mults(q + 1, BASIC_MULT) {
                    loc_starts.push((locs.clone(), m, q2));
                }
            }
        }
        for (locs, m, p) in loc_starts {
            let w = match self.lx.lo(p, en) {
                "oxide" => Some(ClassWord::Oxide),
                "sulfide" => Some(ClassWord::OxideS),
                "selenide" => Some(ClassWord::OxideSe),
                _ => None,
            };
            if let Some(word) = w {
                out.push(WordAst::Class { word, mult: m, locants: locs, prefixes: vec![], span: st..en });
            }
        }
        // N-methylhydrazone, O-methyloxime
        // (`3-oxime`, `3-(N-phenylhydrazone)`, `4-[O-(4-methoxybenzoyl)oxime]`: ロカントは誘導体にする C=O の位置)
        let mut dstarts = vec![(vec![], st, en)];
        if let Some((locs, q)) = self.lx.locant_list(st, en) {
            if self.lx.byte(q) == Some(b'-') {
                let (mut a, mut b) = (q + 1, en);
                let inner = self.lx.lo(a, b);
                if inner.len() > 2 && matches!((inner.as_bytes()[0], inner.as_bytes()[inner.len() - 1]), (b'(', b')') | (b'[', b']')) {
                    // 先頭の括弧が末尾で閉じるときだけ外す
                    let mut depth = 0i32;
                    let closes_at_end = inner.bytes().enumerate().all(|(i, c)| {
                        match c {
                            b'(' | b'[' | b'{' => depth += 1,
                            b')' | b']' | b'}' => depth -= 1,
                            _ => {}
                        }
                        depth > 0 || i + 1 == inner.len()
                    });
                    if closes_at_end {
                        a += 1;
                        b -= 1;
                    }
                }
                dstarts.push((locs, a, b));
            }
        }
        for (locs, a, b) in dstarts {
            for (w, cw) in [("hydrazone", ClassWord::Hydrazone), ("oxime", ClassWord::Oxime), ("thiosemicarbazone", ClassWord::Thiosemicarbazone), ("semicarbazone", ClassWord::Semicarbazone)] {
                let lo = self.lx.lo(a, b);
                if !locs.is_empty() && lo == w {
                    out.push(WordAst::Class { word: cw, mult: 1, locants: locs.clone(), prefixes: vec![], span: st..en });
                }
                if lo.len() > w.len() && lo.ends_with(w) {
                    let cut = b - w.len();
                    for pres in self.prefix_run(a, cut) {
                        out.push(WordAst::Class { word: cw, mult: 1, locants: locs.clone(), prefixes: pres, span: st..en });
                    }
                }
            }
        }
        // `bis(phenylhydrazone)`, `bis(O-methyloxime)`, `bis(hydrazone)`, `bis(semicarbazone)`
        for (m, p) in self.lx.mults(st, COMPLEX_MULT) {
            if en < p + 2 || !matches!((self.lx.byte(p), self.lx.byte(en - 1)), (Some(b'('), Some(b')')) | (Some(b'['), Some(b']'))) {
                continue;
            }
            let (a, b) = (p + 1, en - 1);
            for (w, cw) in [("hydrazone", ClassWord::Hydrazone), ("oxime", ClassWord::Oxime), ("thiosemicarbazone", ClassWord::Thiosemicarbazone), ("semicarbazone", ClassWord::Semicarbazone)] {
                let lo = self.lx.lo(a, b);
                if lo == w {
                    out.push(WordAst::Class { word: cw, mult: m, locants: vec![], prefixes: vec![], span: st..en });
                } else if lo.ends_with(w) && matches!(cw, ClassWord::Hydrazone | ClassWord::Oxime) {
                    for pres in self.prefix_run(a, b - w.len()) {
                        out.push(WordAst::Class { word: cw, mult: m, locants: vec![], prefixes: pres, span: st..en });
                    }
                }
            }
        }
        for &(m, p) in &starts {
            for &(w, cw) in CLASS_WORDS {
                if self.lx.lo(p, en) == w {
                    out.push(WordAst::Class { word: cw, mult: m, locants: vec![], prefixes: vec![], span: st..en });
                }
            }
            // `(43K)potassium(1+)`
            // (`(18F)fluoride`, `(14C)cyanide`)
            let p0 = p;
            let (iso, p) = self.ion_isotopes(p0, en);
            let iso_span = (!iso.is_empty()).then_some(p0..p);
            let lo = self.lx.lo(p, en);
            for def in IONS.iter() {
                let Some(def) = (if iso.is_empty() { Some(def) } else { crate::lexicon::ions::isotopic(def, &iso) }) else { continue };
                if def.names.contains(&lo) {
                    out.push(WordAst::Ion { def, mult: m, charge: None, stereo: None, iso_span: iso_span.clone(), span: st..en });
                }
                // `nickel(2+)`, `copper(II)`, `iron(3+)`
                if def.kind == crate::lexicon::IonKind::Cation {
                    for n in def.names {
                        if let Some(c) = lo.strip_prefix(n).and_then(|r| r.strip_prefix('(')).and_then(|r| r.strip_suffix(')')).and_then(charge_text) {
                            out.push(WordAst::Ion { def, mult: m, charge: Some(c), stereo: None, iso_span: iso_span.clone(), span: st..en });
                        }
                    }
                }
            }
        }
        // `ethyl methyl phenyl (R)-phosphate`, `O-ethyl O-methyl O-phenyl (S)-phosphorothioate`
        for (d, c) in [("(r)-", 'R'), ("(s)-", 'S')] {
            // (`ethyl methyl hydrogen (S)-phosphate` は `hydrogen` までで 1 語)
            let lo = self.lx.lo(st, en);
            let (h, n) = ["hydrogen ", "o-hydrogen ", "s-hydrogen "].iter().find_map(|h| Some((*h, lo.strip_prefix(h)?))).unwrap_or(("", lo));
            if let Some(n) = n.strip_prefix(d).filter(|n| n.starts_with("phosph") || *n == "sulfite") {
                let n = format!("{h}{n}");
                for def in IONS.iter().filter(|x| x.names.contains(&n.as_str())) {
                    out.push(WordAst::Ion { def, mult: 1, charge: None, stereo: Some(c), iso_span: None, span: st..en });
                }
            }
        }
        // `bis(sulfate)`, `tris(iodide)`: `disulfate` や `triiodide` は 1 つの多核の陰イオンの名前でもある (IR-5.4.2.3)
        for (m, p) in self.lx.mults(st, COMPLEX_MULT) {
            // `calcium bis[(18F)fluoride]`
            if en > p + 2 && self.lx.at(p, "[(") && self.lx.byte(en - 1) == Some(b']') {
                let (iso, q) = self.ion_isotopes(p + 1, en - 1);
                let iso_span = (!iso.is_empty()).then_some((p + 1)..q);
                for def in IONS.iter().filter(|d| !iso.is_empty() && d.kind != crate::lexicon::IonKind::Cation && d.names.contains(&self.lx.lo(q, en - 1))) {
                    if let Some(def) = crate::lexicon::ions::isotopic(def, &iso) {
                        out.push(WordAst::Ion { def, mult: m, charge: None, stereo: None, iso_span: iso_span.clone(), span: st..en });
                    }
                }
            }
            let lo = self.lx.lo(p, en);
            if let Some(inner) = lo.strip_prefix('(').and_then(|x| x.strip_suffix(')')) {
                for def in IONS.iter().filter(|d| d.kind != crate::lexicon::IonKind::Cation && d.names.contains(&inner)) {
                    out.push(WordAst::Ion { def, mult: m, charge: None, stereo: None, iso_span: None, span: st..en });
                }
            }
        }
        let mut subs: Vec<SubstAst> = Vec::new();
        // `chlorozinc(1+)`, `dimethylsilylidenezirconium(2+)`, `dichloroplatinum(2+)`: 置換基の付いた単核の金属の
        // 母体に電荷 (PubChem)
        if self.lx.byte(en - 1) == Some(b')') {
            let lo = self.lx.lo(st, en);
            if let Some(k) = lo.rfind('(') {
                // (ローマ数字は配位化合物の酸化数で、配位子が陰イオンなので金属の電荷ではない)
                let ct = &lo[k + 1..lo.len() - 1];
                if let Some(c) = charge_text(ct).filter(|&c| c != 0 && (ct.ends_with('+') || ct.ends_with('-'))) {
                    for mut s in self.subst(st, st + k) {
                        let metal = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-" && d.smiles.starts_with('[') && d.smiles.ends_with(']') && d.smiles[1..d.smiles.len() - 1].chars().all(|c| c.is_ascii_alphabetic()) && !crate::lexicon::rings::is_bare_metal(d.name));
                        if !metal || s.prefixes.is_empty() || !s.suffixes.is_empty() || s.charge.is_some() {
                            continue;
                        }
                        s.charge = Some(c);
                        s.span = st..en;
                        subs.push(s);
                    }
                }
            }
        }
        // [(2E)-but-2-en-1-yl], (propan-2-yl), S-(pyridin-2-yl): 語全体の括弧
        {
            let mut q = st;
            let mut front: Option<Vec<Locant>> = None;
            if let Some((locs, q1)) = self.lx.locant_list(st, en) {
                if self.lx.byte(q1) == Some(b'-') && locs.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase())) {
                    front = Some(locs);
                    q = q1 + 1;
                }
            }
            if matches!(self.lx.byte(q), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(q, en) == Some(en - 1) {
                for mut s in self.subst(q + 1, en - 1) {
                    if !s.is_substituent() {
                        continue;
                    }
                    if let Some(fr) = &front {
                        // `1-O-(1-adamantyl)`: 置換基自身の前のロカント (元素記号でない) は後ろにつなぐ
                        match &s.front_locants {
                            Some(own) if own.iter().any(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase())) => continue,
                            Some(own) => s.front_locants = Some(fr.iter().chain(own).cloned().collect()),
                            None => s.front_locants = front.clone(),
                        }
                    }
                    s.span = st..en;
                    subs.push(s);
                }
            }
        }
        // `O,O-diethyl`, `S,S-dimethyl`, `O,O'-bis(4-methoxyphenyl)` (エステルの語): 元素のロカントの後に語の倍数
        if let Some((locs, q1)) = self.lx.locant_list(st, en) {
            // (Lexichem の `1-O,3-O-dimethyl` は O1, O3)
            let el = |l: &Locant| {
                let t = l.text.trim_end_matches('\'');
                let e = t.trim_end_matches(|c: char| c.is_ascii_digit());
                matches!(e, "O" | "S" | "Se" | "N")
            };
            if self.lx.byte(q1) == Some(b'-') && locs.len() >= 2 && locs.iter().all(el) {
                for (m, p) in self.lx.mults(q1 + 1, BASIC_MULT).into_iter().chain(self.lx.mults(q1 + 1, COMPLEX_MULT)) {
                    if m as usize != locs.len() {
                        continue;
                    }
                    let (a, b) = if matches!(self.lx.byte(p), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(p, en) == Some(en - 1) { (p + 1, en - 1) } else { (p, en) };
                    for mut s in self.subst(a, b) {
                        if !s.is_substituent() || s.front_locants.is_some() {
                            continue;
                        }
                        s.front_locants = Some(locs.clone());
                        s.word_mult = m;
                        s.span = st..en;
                        subs.push(s);
                    }
                }
            }
        }
        // (2E)-diethyl but-2-enedioate: 立体記述子が語の倍数の前
        for (stereo, sq, p1) in self.stereo_prefix(st, en) {
            if stereo.is_empty() {
                continue;
            }
            for (m, p) in self.lx.mults(p1, BASIC_MULT) {
                for mut s in self.subst(p, en) {
                    if !s.is_substituent() || !s.stereo.is_empty() {
                        continue;
                    }
                    s.stereo = stereo.clone();
                    s.stereo_qualifier = sq;
                    s.word_mult = m;
                    s.span = st..en;
                    subs.push(s);
                }
            }
        }
        // `2,2',4-trichlorodiphenyl ether`: 語の倍数の前の接頭語。プライムのロカントは 2 つ目の基のもの
        if self.lx.byte(st).is_some_and(|c| c.is_ascii_digit()) {
            let lo = self.lx.lo(st, en);
            for (i, _) in lo.match_indices("di") {
                let k = st + i;
                if i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphabetic() && lo.as_bytes()[i - 1] != b')' {
                    continue;
                }
                let tails: Vec<SubstAst> = self.subst(k + 2, en).into_iter().filter(|s| s.is_substituent() && s.prefixes.is_empty()).collect();
                if tails.is_empty() {
                    continue;
                }
                for run in self.prefix_run(st, k) {
                    // `3-bromodiphenyl ether` (プライムなし): 全部 1 つ目の基に。ロカントは必要
                    if !run.iter().any(|p| !p.locants.is_empty()) {
                        continue;
                    }
                    for t in &tails {
                        let mut s = t.clone();
                        s.prefixes = run.clone();
                        s.word_mult = 2;
                        s.span = st..en;
                        subs.push(s);
                    }
                }
            }
        }
        // `bis(4-chlorophenyl) sulfone`, `tetra(hexadecyl) …tetracarboxylate`: 語全体を括る倍数
        for (m, p) in self.lx.mults(st, COMPLEX_MULT).into_iter().chain(self.lx.mults(st, BASIC_MULT)) {
            if matches!(self.lx.byte(p), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(p, en) == Some(en - 1) {
                for mut s in self.subst(p + 1, en - 1) {
                    // 化合物の語も可 (`bis(propan-2-ol)`: 成分の数)
                    {
                        s.word_mult = m;
                        s.span = st..en;
                        subs.push(s);
                    }
                }
                // `propane-1,3-diyl bis(hydrogen methylphosphonate)`
                if self.lx.lo(p + 1, en - 1).starts_with("hydrogen ") {
                    for mut s in self.subst(p + 1 + "hydrogen ".len(), en - 1) {
                        if !s.is_substituent() {
                            s.acid_h = 1;
                            s.word_mult = m;
                            s.span = st..en;
                            subs.push(s);
                        }
                    }
                }
            }
        }
        // `methyl hydrogen ethylphosphonate`: 陰イオンの一部に水素を残す
        {
            let lo = self.lx.lo(st, en);
            for (pre, h, site) in [("hydrogen ", 1u8, None), ("dihydrogen ", 2, None), ("trihydrogen ", 3, None), ("tetrahydrogen ", 4, None), ("pentahydrogen ", 5, None), ("hexahydrogen ", 6, None), ("heptahydrogen ", 7, None), ("s-hydrogen ", 1, Some("S")), ("o-hydrogen ", 1, Some("O")), ("o'-hydrogen ", 1, Some("O'")), ("o,o-dihydrogen ", 2, Some("O")), ("o,s-dihydrogen ", 2, Some("O,S")), ("s,s-dihydrogen ", 2, Some("S")), ("o,o'-dihydrogen ", 2, Some("O,O'"))] {
                if lo.starts_with(pre) {
                    for mut s in self.subst(st + pre.len(), en) {
                        if !s.is_substituent() {
                            s.acid_h = h;
                            s.acid_site = site;
                            s.span = st..en;
                            subs.push(s);
                        }
                    }
                }
            }
        }
        // `chloroplatinum(1+)`, `dichlorozirconium(2+)`: 置換基の付いた元素名の後ろの電荷
        {
            let lo = self.lx.lo(st, en);
            if let Some((cut, c)) = lo.strip_suffix("+)").or_else(|| lo.strip_suffix("-)")).and_then(|r| r.rfind('(')).and_then(|k| Some((k, charge_text(&lo[k + 1..lo.len() - 1])?))) {
                for mut s in self.subst(st, st + cut) {
                    let metal = matches!(&s.parent.kind, ParentKind::Ring(def) if crate::lexicon::rings::is_bare_metal(def.name));
                    // 置換基のない `germanium(4+)`, `tantalum(5+)`: イオンの表にないものだけ
                    let lone = || !IONS.iter().any(|d| d.names.contains(&lo[..cut].trim()));
                    if metal && s.suffixes.is_empty() && (!s.prefixes.is_empty() || lone()) {
                        s.charge = Some(c);
                        s.span = st..en;
                        subs.push(s);
                    }
                }
            }
        }
        for &(m, p) in &starts {
            for mut s in self.subst(p, en) {
                // 語の倍数 (diethyl ether の di) は置換基の語にだけ付く。`calcium diacetate` の陰イオンの語も
                // (`ethyl trichloroacetylcarbamate` は tri(chloroacetylcarbamate) ではない: 括弧のない語の倍数は
                // 接頭語のない陰イオンの語だけ)
                let anion = matches!(s.parent.kind, ParentKind::Acid(_, AcidForm::Anion)) && s.prefixes.is_empty()
                    || s.suffixes.last().is_some_and(|x| (x.def.charge < 0 || x.def.groups.iter().any(|g| g.0.contains("-]"))) && s.prefixes.is_empty());
                // `diacetic butanedioic dianhydride` (P-65.7.6.1)
                let acid = s.prefixes.is_empty() && self.lx.lo(p, en).ends_with("ic");
                if m > 1 && !s.is_substituent() && !anion && !acid {
                    continue;
                }
                s.word_mult = m;
                s.span = st..en;
                subs.push(s);
            }
        }
        // 入れ子の接頭語 (dimethylamino) を先に試す。ただし単核の母体 (silane,
        // amine) では、全部の接頭語がその原子に付く平らな読みを先にする。
        subs.sort_by_key(|s| self.subst_rank(s));
        out.extend(subs.into_iter().map(WordAst::Subst));
        if out.len() > max_alts() {
            cut();
            out.truncate(max_alts());
        }
        out
    }

    /// 置換命名の読みの順位 (小さいほど先に試す)。
    fn subst_rank(&self, s: &SubstAst) -> (usize, usize, i32, usize, usize) {
        let top = s.prefixes.len() as i32;
        // `N-benzoylmethylbenzylamine` (PubChem, OPSIN): ロカント付きのアシルの後のロカントのないアルキルは
        // 入れ子 (N-(benzoylmethyl)) で読む
        let primary = if single_atom_parent(&s.parent.kind) && !acyl_then_alkyl(s) { -top } else { top };
        (
            basic_mult_compound(s) + flat_style_compound(s) + glued_thio(s) + alkyl_nested_before_silyl(self.lx.text(), s) + flat_hetero_alkyl_amine(s) + split_ylidene_on_metal(self.lx.text(), s) + alkyl_nested_after_n_locant(s),
            inner_front_locants(self.lx.text(), s),
            primary,
            inner_unlocanted(s),
            s.suffixes.len(),
        )
    }

    /// 置換命名の語 (立体接頭語を含む) を [p, end) 全体で解析する。
    pub fn subst(&self, p: usize, end: usize) -> Vec<SubstAst> {
        let depth = self.subst_depth.get();
        if depth >= DEPTH_LIMIT.with(|c| c.get()) {
            return Vec::new();
        }
        self.subst_depth.set(depth + 1);
        let mut out = Vec::new();
        'outer: for (stereo, q, p1) in self.stereo_prefix(p, end) {
            for (prefixes, front, parent, suffixes) in self.body(p1, end).iter().cloned() {
                out.push(SubstAst {
                    stereo: stereo.clone(),
                    stereo_qualifier: q,
                    word_mult: 1,
                    acid_h: 0,
                    acid_site: None,
                    charge: None,
                    prefixes,
                    front_locants: front,
                    parent,
                    suffixes,
                    span: p..end,
                });
                if out.len() >= max_alts() {
                    cut();
                    break 'outer;
                }
            }
        }
        self.subst_depth.set(depth);
        out
    }

    /// [p, end) をちょうど覆う接頭語の並び。
    fn prefix_run(&self, p: usize, end: usize) -> Vec<Vec<PrefixAst>> {
        if p == end {
            return vec![vec![]];
        }
        let depth = self.subst_depth.get();
        if depth >= DEPTH_LIMIT.with(|c| c.get()) {
            return Vec::new();
        }
        self.subst_depth.set(depth + 1);
        let mut out = Vec::new();
        'outer: for (pre, p1) in self.prefix(p, end) {
            if p1 > end || p1 == p {
                continue;
            }
            for rest in self.prefix_run(p1, end) {
                let mut v = vec![pre.clone()];
                v.extend(rest);
                out.push(v);
                if out.len() >= 8 {
                    break 'outer;
                }
            }
        }
        self.subst_depth.set(depth);
        out
    }

    fn body(&self, p: usize, end: usize) -> Rc<Vec<BodyAlt>> {
        if let Some(v) = self.memo.borrow().get(&(p, end)) {
            return v.clone();
        }
        let mut out: Vec<BodyAlt> = Vec::new();
        for (front, parent, sufs) in self.parent_and_suffixes(p, end) {
            out.push((vec![], front, parent, sufs));
        }
        // `perfluorooctanoic acid`, `perfluorohexane`, `perfluoromethylcyclohexane` (全体): 名前の頭の
        // perfluoro は後ろの接頭語と母体の全部に
        let mut per_whole = false;
        for (w, x) in [("perfluoro", "F"), ("perchloro", "Cl")] {
            if self.lx.at(p, w) {
                let q = self.skip_hyphen(p + w.len(), end);
                let ph = PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Perhalo(x), span: p..q };
                for (front, parent, sufs) in self.parent_and_suffixes(q, end) {
                    out.push((vec![ph.clone()], front, parent, sufs));
                    per_whole = true;
                }
                if q < end {
                    for (pres, front, parent, sufs) in self.body(q, end).iter() {
                        if pres.is_empty() || pres.iter().any(|x| matches!(x.body, PrefixBody::Perhalo(_))) {
                            continue;
                        }
                        let mut v = vec![ph.clone()];
                        v.extend(pres.iter().cloned());
                        out.push((v, front.clone(), parent.clone(), sufs.clone()));
                        per_whole = true;
                    }
                }
            }
        }
        // `(11C)cyanamide`, `(13C)methanol`: 母体の同位体
        // (`(5-14C)-1,3-dioxane`: 後ろのロカントの前のハイフンも)
        if let Some((specs, q)) = self.lx.isotope_spec(p, end) {
            for (front, parent, sufs) in self.parent_and_suffixes(self.skip_hyphen(q, end), end) {
                let iso = PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Isotope(specs.clone()), span: p..q };
                out.push((vec![iso], front, parent, sufs));
            }
        }
        let heads: Vec<(PrefixAst, Rc<Vec<BodyAlt>>)> = self
            .prefix(p, end)
            .into_iter()
            .filter(|(pre, p1)| *p1 < end && !(per_whole && pre.span.start == p))
            .map(|(pre, p1)| (pre, self.body(p1, end)))
            .collect();
        // 候補が多すぎるときは、接頭語の側も残りの側も順位の高い組から残す。書かれた順に詰めると、
        // 深い入れ子 (ペプチドの `2-[2-(...)-3-sulfanylpropanamido]-...`) で残りの側の 2 番目以降の読みがなくなる
        let room = max_alts().saturating_sub(out.len());
        let mut keep: Vec<(usize, usize)> = heads.iter().enumerate().flat_map(|(i, (_, b))| (0..b.len()).map(move |j| (i, j))).collect();
        if keep.len() > room {
            cut();
            let mut first = HashMap::new();
            let at: Vec<usize> = heads.iter().map(|(pre, _)| { let n = first.entry(pre.span.end).or_insert(0usize); *n += 1; *n - 1 }).collect();
            keep.sort_by_key(|&(i, j)| (at[i] + j, i));
            keep.truncate(room);
            keep.sort_unstable();
        }
        for (i, j) in keep {
            let (pres, front, parent, sufs) = &heads[i].1[j];
            let mut v = vec![heads[i].0.clone()];
            v.extend(pres.iter().cloned());
            out.push((v, front.clone(), parent.clone(), sufs.clone()));
        }
        let rc = Rc::new(out);
        self.memo.borrow_mut().insert((p, end), rc.clone());
        rc
    }

    // ------------------------------------------------------------------
    // 立体
    // ------------------------------------------------------------------

    fn stereo_prefix(&self, p: usize, end: usize) -> Vec<(Vec<StereoAst>, StereoQualifier, usize)> {
        let mut out = Vec::new();
        let mut q = StereoQualifier::None;
        let mut p1 = p;
        if self.lx.at(p1, "rel-") {
            q = StereoQualifier::Rel;
            p1 += 4;
        } else if self.lx.at(p1, "rac-") {
            q = StereoQualifier::Rac;
            p1 += 4;
        }
        for (lit, qq) in [("(+-)-", StereoQualifier::Rac), ("(+/-)-", StereoQualifier::Rac), ("(+)-", q), ("(-)-", q)] {
            if self.lx.at(p1, lit) {
                out.push((vec![], qq, p1 + lit.len()));
            }
        }
        for w in ["cis-", "trans-"] {
            if self.lx.at(p1, w) {
                let sa = StereoAst { locant: None, desc: w[..w.len() - 1].to_string(), span: p1..p1 + w.len() - 1 };
                out.push((vec![sa], q, p1 + w.len()));
                // `trans-(1S,2S)-`: 相対配置の後の絶対配置 (絶対配置だけで足りる)
                let p2 = p1 + w.len();
                if self.lx.byte(p2) == Some(b'(') {
                    if let Some(close) = self.lx.match_bracket(p2, end) {
                        if self.lx.byte(close + 1) == Some(b'-') {
                            if let Some(items) = self.stereo_items(p2 + 1, close) {
                                out.push((items, q, close + 2));
                            }
                        }
                    }
                }
            }
        }
        // `[1(1')E,3E]-`: 中に括弧があれば角括弧 (P-93.5.1.4.2.1)
        if matches!(self.lx.byte(p1), Some(b'(' | b'[')) {
            if let Some(close) = self.lx.match_bracket(p1, end) {
                if self.lx.byte(close + 1) == Some(b'-') {
                    if let Some(items) = self.stereo_items(p1 + 1, close) {
                        // `phenyl (R)-(1S)-1-chloroethane-1-sulfinate`: 番号のない S の記述子の後に鎖や環のもの
                        let p2 = close + 2;
                        if let ([StereoAst { locant: None, .. }], Some(b'(')) = (items.as_slice(), self.lx.byte(p2)) {
                            let more = self.lx.match_bracket(p2, end).filter(|&c| self.lx.byte(c + 1) == Some(b'-')).and_then(|c| Some((self.stereo_items(p2 + 1, c)?, c)));
                            if let Some((more, c)) = more.filter(|m| m.0.iter().all(|x| x.locant.is_some())) {
                                out.push((items.iter().cloned().chain(more).collect(), q, c + 2));
                            }
                        }
                        out.push((items, q, close + 2));
                    }
                }
            }
        }
        if q == StereoQualifier::None {
            out.push((vec![], q, p));
        } else {
            // `rac-ethyl ...`: 記述子のない rac-/rel- (立体は書かれていない)
            out.push((vec![], q, p1));
        }
        out
    }

    fn stereo_items(&self, s: usize, e: usize) -> Option<Vec<StereoAst>> {
        let mut items = Vec::new();
        for (is, ie) in self.lx.split_top(s, e, b',') {
            let raw = self.lx.raw(is, ie);
            let mut found = None;
            // ロカント + 記述子。ロカントの末尾の小文字 (1r の r) は記述子の場合もある
            let mut cands: Vec<(Option<Locant>, usize)> = vec![(None, is)];
            if let Some((l, lp)) = self.lx.locant(is, ie) {
                if l.text.len() > 1 && l.text.as_bytes()[l.text.len() - 1].is_ascii_lowercase() {
                    let short = Locant { text: l.text[..l.text.len() - 1].to_string(), span: is..lp - 1, lambda: None };
                    cands.push((Some(short), lp - 1));
                }
                // `3aR`, `7a'S`: 字母つきのロカントの後に大文字の記述子
                let bytes = self.lx.text().as_bytes();
                if lp < ie && bytes[lp].is_ascii_lowercase() && l.text.bytes().all(|c| c.is_ascii_digit()) {
                    let mut q = lp + 1;
                    while q < ie && bytes[q] == b'\'' {
                        q += 1;
                    }
                    // (`3as`: 擬似不斉の小文字)
                    if q < ie && (bytes[q].is_ascii_uppercase() || q + 1 == ie && matches!(bytes[q], b'r' | b's')) {
                        let text = self.lx.text()[is..q].to_string();
                        cands.push((Some(Locant { text, span: is..q, lambda: None }), q));
                    }
                }
                // `3a1S`: 縮合環の内部の炭素
                if lp + 1 < ie && bytes[lp].is_ascii_lowercase() && bytes[lp + 1].is_ascii_digit() {
                    let mut q = lp + 2;
                    while q < ie && bytes[q] == b'\'' {
                        q += 1;
                    }
                    cands.push((Some(Locant { text: self.lx.text()[is..q].to_string(), span: is..q, lambda: None }), q));
                }
                // `1(1')E`, `1(10)E`: 二重結合の両端
                if self.lx.byte(lp) == Some(b'(') {
                    if let Some((_, q)) = self.lx.locant(lp + 1, ie).filter(|x| self.lx.byte(x.1) == Some(b')')) {
                        cands.push((Some(l.clone()), q + 1));
                    }
                }
                cands.push((Some(l), lp));
            }
            // CAS `(alphaR)-`, `(alphaR,1S)-`: ギリシャ文字のロカント
            for gk in ["alpha", "beta", "gamma"] {
                if self.lx.raw(is, ie).starts_with(gk) && is + gk.len() < ie {
                    cands.push((Some(Locant { text: gk.to_string(), span: is..is + gk.len(), lambda: None }), is + gk.len()));
                }
            }
            // `(NE)-N-benzylidenehydroxylamine`, `(N'Z)`: 元素のロカント + E/Z
            for el in ["N", "O", "S", "P", "C"] {
                if self.lx.raw(is, ie).starts_with(el) {
                    let mut q = is + el.len();
                    while self.lx.byte(q) == Some(b'\'') {
                        q += 1;
                    }
                    if q < ie {
                        cands.push((Some(Locant { text: self.lx.text()[is..q].to_string(), span: is..q, lambda: None }), q));
                    }
                }
            }
            for (loc, lp) in cands {
                let rest = &self.lx.text()[lp..ie];
                if STEREO_DESCS.contains(&rest) {
                    found = Some(StereoAst { locant: loc, desc: rest.to_string(), span: is..ie });
                }
            }
            let _ = raw;
            items.push(found?);
        }
        if items.is_empty() {
            None
        } else {
            Some(items)
        }
    }

    // ------------------------------------------------------------------
    // 接頭語
    // ------------------------------------------------------------------

    fn prefix(&self, p: usize, end: usize) -> Vec<(PrefixAst, usize)> {
        let depth = self.subst_depth.get();
        if depth >= DEPTH_LIMIT.with(|c| c.get()) {
            return Vec::new();
        }
        self.subst_depth.set(depth + 1);
        let mut out = self.prefix_plain(p, end);
        // `2-(18F)fluoroethyl`, `(2H3)methoxy`: 同位体の記述子は直後の接頭語の基に付く
        let (locs, p1) = match self.lx.locant_list(p, end) {
            Some((l, q)) if self.lx.byte(q) == Some(b'-') => (l, q + 1),
            _ => (vec![], p),
        };
        // `perfluoro-tert-butyl`, `bis(perfluoroisopropyl)`: 直後の接頭語の基の水素を全部ハロゲンに
        for (w, x) in [("perfluoro", "F"), ("perchloro", "Cl")] {
            if !self.lx.at(p1, w) {
                continue;
            }
            let q = self.skip_hyphen(p1 + w.len(), end);
            for (pre, p2) in self.prefix_plain(q, end) {
                let PrefixBody::Subst(s) = &pre.body else { continue };
                if !pre.locants.is_empty() && !locs.is_empty() {
                    continue;
                }
                let mut s = (**s).clone();
                s.prefixes.insert(0, PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Perhalo(x), span: p1..q });
                let locants = if locs.is_empty() { pre.locants.clone() } else { locs.clone() };
                out.push((PrefixAst { locants, mult: pre.mult, mult_form: pre.mult_form, body: PrefixBody::Subst(Box::new(s)), span: p..pre.span.end }, p2));
            }
        }
        if let Some((specs, q)) = self.lx.isotope_spec(p1, end) {
            for (pre, p2) in self.prefix_plain(q, end) {
                let PrefixBody::Subst(s) = &pre.body else { continue };
                if !pre.locants.is_empty() && !locs.is_empty() {
                    continue;
                }
                let mut s = (**s).clone();
                s.prefixes.insert(0, PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Isotope(specs.clone()), span: p1..q });
                let locants = if locs.is_empty() { pre.locants.clone() } else { locs.clone() };
                out.push((PrefixAst { locants, mult: pre.mult, mult_form: pre.mult_form, body: PrefixBody::Subst(Box::new(s)), span: p..pre.span.end }, p2));
            }
        }
        self.subst_depth.set(depth);
        out
    }

    fn prefix_plain(&self, p: usize, end: usize) -> Vec<(PrefixAst, usize)> {
        let mut out = Vec::new();
        // 指示水素 1H-, 2H,4H-
        if let Some((locs, p2)) = self.lx.indicated_h(p, end) {
            out.push((
                PrefixAst { locants: locs, mult: 1, mult_form: MultForm::None, body: PrefixBody::IndicatedH, span: p..p2 },
                self.skip_hyphen(p2, end),
            ));
        }
        // λ 標記 `1lambda6-`, `lambda5-`
        if let Some((n, q)) = self.lx.lambda_at(p, end) {
            if self.lx.byte(q) == Some(b'-') {
                // `lambda4-sulfanylmethyl` (括弧なし): λ は炭素の母体でなく内側の単核の基のもの
                for (mut s, p3) in self.simple_substituent_core(q + 1, end) {
                    let mono = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-");
                    if !mono || p3 >= end || !s.is_substituent() || !s.prefixes.is_empty() {
                        continue;
                    }
                    s.prefixes.insert(0, PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Lambda(n), span: p..q });
                    s.span = p..p3;
                    out.push((
                        PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(s)), span: p..p3 },
                        self.skip_hyphen(p3, end),
                    ));
                }
                out.push((
                    PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Lambda(n), span: p..q },
                    q + 1,
                ));
            }
        }
        // 橋の接頭語 `4,7-epoxy`, `1,4-methano`, `2,3-epoxy` (CAS の鎖)
        // (`1,4:5,8-dimethano` のようにロカントの組を `:` で区切ることもある)
        if let Some((locs, q)) = self.lx.assembly_lead(p, end).or_else(|| self.lx.locant_list(p, end)) {
            if self.lx.byte(q) == Some(b'-') && locs.len() % 2 == 0 && !locs.is_empty() {
                let k = locs.len() / 2;
                let mp: &[&str] = match k {
                    1 => &[""],
                    2 => &["di", "bis"],
                    3 => &["tri", "tris"],
                    _ => &[],
                };
                for m in mp.iter().filter(|m| self.lx.at(q + 1, m)) {
                    for (atoms, q2) in self.bridge_name(q + 1 + m.len()) {
                        // `5,6-epoxyhexyltriethoxysilane` (括弧なし): 橋は内側の鎖の基のもの
                        let bridge = PrefixAst { locants: locs.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::Bridge(atoms.clone()), span: p..q2 };
                        for (mut sx, p3) in self.simple_substituent_core(q2, end) {
                            if !matches!(sx.parent.kind, ParentKind::Chain(_)) || p3 >= end || !sx.is_substituent() || !sx.prefixes.is_empty() {
                                continue;
                            }
                            sx.prefixes.push(bridge.clone());
                            sx.span = p..p3;
                            out.push((
                                PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(sx)), span: p..p3 },
                                self.skip_hyphen(p3, end),
                            ));
                        }
                        out.push((
                            PrefixAst { locants: locs.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::Bridge(atoms.clone()), span: p..q2 },
                            self.skip_hyphen(q2, end),
                        ));
                    }
                }
            }
        }
        if let Some((locs, q)) = self.lx.locant_list(p, end) {
            if self.lx.byte(q) == Some(b'-') && locs.iter().all(|l| l.lambda.is_some()) {
                // `1lambda4-thiophen-2-yloxy`, `5lambda6-dibenzothiophen-3-ylmethyl` (括弧なし): λ は内側の環の基のもの
                for (mut s, p3) in self.simple_substituent_core(q + 1, end) {
                    if !ring_kind(&s.parent.kind) || p3 >= end || !s.is_substituent() {
                        continue;
                    }
                    s.prefixes.insert(0, PrefixAst { locants: locs.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::Lambda(0), span: p..q });
                    s.span = p..p3;
                    out.push((
                        PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(s)), span: p..p3 },
                        self.skip_hyphen(p3, end),
                    ));
                }
                out.push((
                    PrefixAst { locants: locs, mult: 1, mult_form: MultForm::None, body: PrefixBody::Lambda(0), span: p..q },
                    q + 1,
                ));
            }
        }
        // `1H-pyrazol-4-ylmethyl` (括弧なし): 指示水素は内側の環の基のもの
        if let Some((hlocs, p2)) = self.lx.indicated_h(p, end) {
            let q = self.skip_hyphen(p2, end);
            for (mut s, p3) in self.simple_substituent_core(q, end) {
                if !ring_kind(&s.parent.kind) || p3 >= end || !s.is_substituent() {
                    continue;
                }
                s.prefixes.insert(0, PrefixAst { locants: hlocs.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::IndicatedH, span: p..p2 });
                s.span = p..p3;
                out.push((
                    PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(s)), span: p..p3 },
                    self.skip_hyphen(p3, end),
                ));
            }
            // `4H-1,3-benzodioxin-6-ylamino`: 元素のロカントで始まる環の基は prefix() がまとめる
            if self.lx.byte(q).is_some_and(|c| c.is_ascii_digit()) {
                for (inner, p4) in self.prefix(q, end) {
                    let PrefixBody::Subst(s0) = &inner.body else { continue };
                    if !inner.locants.is_empty() || inner.mult != 1 || p4 >= end || !ring_kind(&s0.parent.kind) || !s0.is_substituent() {
                        continue;
                    }
                    if s0.prefixes.iter().any(|x| matches!(x.body, PrefixBody::IndicatedH)) {
                        continue;
                    }
                    let mut s = (**s0).clone();
                    s.prefixes.insert(0, PrefixAst { locants: hlocs.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::IndicatedH, span: p..p2 });
                    s.span = p..inner.span.end;
                    out.push((PrefixAst { locants: vec![], mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(s)), span: p..inner.span.end }, p4));
                }
            }
        }
        // CAS `N-1H-benzimidazol-2-yl`, `2-1H-indol-3-ylethyl`: 前のロカントは外側、指示水素から後ろが環の基
        if let Some((locs, q)) = self.lx.locant_list(p, end) {
            if self.lx.byte(q) == Some(b'-') && self.lx.indicated_h(q + 1, end).is_some() {
                for (inner, p4) in self.prefix(q + 1, end) {
                    let PrefixBody::Subst(s0) = &inner.body else { continue };
                    if !inner.locants.is_empty() || inner.mult != 1 || !ring_kind(&s0.parent.kind) || !s0.prefixes.first().is_some_and(|x| matches!(x.body, PrefixBody::IndicatedH)) {
                        continue;
                    }
                    out.push((PrefixAst { locants: locs.clone(), span: p..inner.span.end, ..inner }, p4));
                }
            }
        }
        let mut lead: Vec<(Vec<Locant>, usize)> = vec![(vec![], p)];
        if let Some((locs, p1)) = self.lx.locant_list(p, end) {
            if self.lx.byte(p1) == Some(b'-') {
                lead.push((locs, p1 + 1));
            }
        }
        // `perhydroquinoline`, `2-methylperhydro-1,3-oxazine`: 環の全部を飽和にする hydro (mult = 0)
        if self.lx.at(p, "perhydro") {
            out.push((
                PrefixAst { locants: vec![], mult: 0, mult_form: MultForm::Basic, body: PrefixBody::Hydro, span: p..p + 8 },
                self.skip_hyphen(p + 8, end),
            ));
        }
        for (locs, p1) in lead {
            let mut mults: Vec<(u32, MultForm, usize)> = vec![(1, MultForm::None, p1)];
            for (m, q) in self.lx.mults(p1, BASIC_MULT) {
                mults.push((m, MultForm::Basic, q));
            }
            for (m, q) in self.lx.mults(p1, COMPLEX_MULT) {
                mults.push((m, MultForm::Complex, q));
            }
            for (m, form, p2) in mults {
                // `3,4-didehydro`, `4,5-didehydro-2,3,6,7-tetrahydro` (CAS)
                // CAS の `6a,7-dehydro` (倍数なしで 2 つのロカント) = didehydro
                let bare_pair = form == MultForm::None && locs.len() == 2;
                let md = if bare_pair { 2 } else { m };
                if (form == MultForm::Basic || bare_pair) && md % 2 == 0 && locs.len() == md as usize && self.lx.at(p2, "dehydro") {
                    let p3 = p2 + 7;
                    out.push((
                        PrefixAst { locants: locs.clone(), mult: md, mult_form: form, body: PrefixBody::Dehydro, span: p..p3 },
                        self.skip_hyphen(p3, end),
                    ));
                }
                // `2'-deoxy`, `2',3'-dideoxy`, `deoxyadenosine`
                if form != MultForm::Complex && self.lx.at(p2, "deoxy") && (locs.is_empty() || locs.len() == m as usize) {
                    let p3 = p2 + 5;
                    out.push((
                        PrefixAst { locants: locs.clone(), mult: m, mult_form: form, body: PrefixBody::Deoxy, span: p..p3 },
                        self.skip_hyphen(p3, end),
                    ));
                }
                if form != MultForm::Complex && self.lx.at(p2, "hydro") {
                    let p3 = p2 + 5;
                    // `2,3-dihydro-1H-inden-2-ylmethyl`, `2,3-dihydroindol-1-ylsulfonyl` (括弧なし):
                    // hydro は直後の環の基のもの
                    if form == MultForm::Basic {
                        let hydro = PrefixAst { locants: locs.clone(), mult: m, mult_form: form, body: PrefixBody::Hydro, span: p..p3 };
                        let q0 = self.skip_hyphen(p3, end);
                        // `1H-inden-2-yl`, `1,4-benzodioxin-6-yl`, `1-naphthalenyl` は prefix() が環の基にまとめる
                        for (inner, p4) in self.prefix(q0, end) {
                            let PrefixBody::Subst(s) = &inner.body else { continue };
                            if !inner.locants.is_empty() || inner.mult != 1 || p4 >= end || !ring_kind(&s.parent.kind) || !s.is_substituent() {
                                continue;
                            }
                            if !s.prefixes.iter().all(|x| matches!(x.body, PrefixBody::IndicatedH)) {
                                continue;
                            }
                            let mut s = (**s).clone();
                            // `1-tetrahydropyran-4-ylethyl`: ロカントの数が hydro の数と合わなければ外側の基のロカント
                            let outer = if !locs.is_empty() && locs.len() != m as usize {
                                s.prefixes.insert(0, PrefixAst { locants: vec![], ..hydro.clone() });
                                locs.clone()
                            } else {
                                s.prefixes.insert(0, hydro.clone());
                                vec![]
                            };
                            s.span = p..inner.span.end;
                            out.push((PrefixAst { locants: outer, mult: 1, mult_form: MultForm::None, body: PrefixBody::Subst(Box::new(s)), span: p..inner.span.end }, p4));
                        }
                    }
                    out.push((
                        PrefixAst { locants: locs.clone(), mult: m, mult_form: form, body: PrefixBody::Hydro, span: p..p3 },
                        self.skip_hyphen(p3, end),
                    ));
                }
                if matches!(self.lx.byte(p2), Some(b'(' | b'[' | b'{')) {
                    if let Some(close) = self.lx.match_bracket(p2, end) {
                        // `({[2-(pyridin-2-yl)thiazol-4-yl]methyl})`: 括弧の中が括弧 1 組だけなら外して読む
                        let mut inners = vec![(p2 + 1, close)];
                        if close > p2 + 2 && matches!(self.lx.byte(p2 + 1), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(p2 + 1, close) == Some(close - 1) {
                            inners.push((p2 + 2, close - 1));
                        }
                        let mut alts: Vec<SubstAst> = inners.into_iter().flat_map(|(a, b)| self.subst(a, b)).filter(|s| s.is_substituent()).collect();
                        drop_same_carbonyl(&mut alts);
                        let keep = BUILDABLE.with(|c| c.get());
                        if keep > 0 && alts.len() > keep {
                            // 母体に直に付く、ロカントのない接頭語の少ない読みから (`diethylcarbamothioylsulfanylmethyl` の diethyl や
                            // `2-ethenylsulfanyl-3-ethyl…` の sulfanyl を母体に残さない)。同じ数なら絞らないときの順
                            alts.sort_by_key(|s| s.prefixes.iter().filter(|p| p.locants.is_empty() && matches!(p.body, PrefixBody::Subst(_))).count());
                            let good: Vec<SubstAst> = alts.iter().filter(|s| crate::build::substituent_builds(s)).take(keep).cloned().collect();
                            // (外の文脈がないと組み立てられない括弧はそのまま)
                            if !good.is_empty() {
                                alts = good;
                            }
                        }
                        if alts.len() > crowded() {
                            cut();
                            // 読みが多い入れ子では、外側で上限を超えたときに残す順に並べて、下位は捨てる
                            alts.sort_by_cached_key(|s| self.subst_rank(s));
                            alts.truncate(crowded());
                        }
                        for s in alts {
                            if !s.is_substituent() {
                                continue;
                            }
                            out.push((
                                PrefixAst {
                                    locants: locs.clone(),
                                    mult: m,
                                    mult_form: form,
                                    body: PrefixBody::Subst(Box::new(s)),
                                    span: p..close + 1,
                                },
                                self.skip_hyphen(close + 1, end),
                            ));
                        }
                        // chloro(trimethyl)silane: 括弧の中が倍数付きの単純接頭語
                        if m == 1 {
                            for (pre, q) in self.prefix(p2 + 1, close) {
                                // `(dihexyloxy)methane`: 倍数の後が複合の基 (hexyloxy) の読みも (後ろの候補として)
                                let bare = matches!(&pre.body, PrefixBody::Subst(x) if x.prefixes.is_empty()
                                    || x.prefixes.iter().all(|y| y.mult == 1 && y.locants.is_empty() && matches!(&y.body, PrefixBody::Subst(z) if z.prefixes.is_empty() && matches!(z.parent.kind, ParentKind::Chain(_))))
                                        && matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "oxy" || g.names[0] == "sulfanyl" || g.names[0] == "thio"));
                                // `butyl(tridecyl)silane` は C13 の鎖 (3 つの decyl は `tri(decyl)`)
                                let long = pre.mult >= 3 && matches!(&pre.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(10)) && x.prefixes.is_empty()) && self.lx.lo(p2 + 1, close).ends_with("decyl");
                                if q != close || pre.mult < 2 || !bare || long {
                                    continue;
                                }
                                if !locs.is_empty() && !pre.locants.is_empty() {
                                    continue;
                                }
                                let mut pre = pre;
                                if pre.locants.is_empty() {
                                    pre.locants = locs.clone();
                                }
                                pre.span = p..close + 1;
                                out.push((pre, self.skip_hyphen(close + 1, end)));
                            }
                        }
                    }
                }
                // `1,2-bistrimethylsilylpropene`, `bischloroethyl` (PubChem の括弧の抜け): bis の後の複合の基
                if form == MultForm::Complex && !matches!(self.lx.byte(p2), Some(b'(' | b'[' | b'{' | b'-')) {
                    let lo = self.lx.text().as_bytes();
                    for e in p2 + 4..end {
                        let tail_ok = ["yl", "oxy", "amino", "thio"].iter().any(|x| self.lx.lo(0, e).ends_with(x));
                        if !tail_ok || lo.get(e).is_some_and(|c| *c == b'(' || *c == b'-' && e + 1 >= end) {
                            continue;
                        }
                        for sub in self.subst(p2, e) {
                            // PubChem (Lexichem) `N,N,4-tris-phenylaniline`, `2,3,4,5,6-pentakis-phenylphenyl`: ロカントが
                            // 揃っていれば単純な基でもよい
                            if !sub.is_substituent() || sub.prefixes.is_empty() && locs.len() != m as usize {
                                continue;
                            }
                            out.push((
                                PrefixAst { locants: locs.clone(), mult: m, mult_form: form, body: PrefixBody::Subst(Box::new(sub)), span: p..e },
                                self.skip_hyphen(e, end),
                            ));
                        }
                    }
                }
                // `3-pyridinylmethyl`, `1,3-dioxan-5-ylmethyl` (括弧なし): 先頭のロカントは環の基のもの。
                // CAS の `1,2-di-4-pyridinyl` は倍数の後のロカントが環の基のもの
                let inner: Option<(Vec<Locant>, Vec<Locant>, usize)> = if !locs.is_empty() && m == 1 && form == MultForm::None {
                    Some((vec![], locs.clone(), p1))
                } else if form == MultForm::Basic && self.lx.byte(p2) == Some(b'-') {
                    self.lx.locant_list(p2 + 1, end).filter(|(_, q)| self.lx.byte(*q) == Some(b'-')).map(|(l2, q)| (locs.clone(), l2, q + 1))
                } else {
                    None
                };
                if let Some((outer, locs, p1)) = inner {
                    for (parent, q, consumed) in self.parent_core(p1, end, Some(&locs)) {
                        // 環の基か、不飽和の位置を省いた鎖の基 (`2-heptynyloxy`, `7-octenyl`)
                        // CAS の `1-cyclohexen-1-yl`, `7-dodecen-9-yn-1-yl`: ロカントのない不飽和の分だけ
                        let unsat_chain = matches!(parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_))
                            && parent.unsat.iter().any(|u| u.locants.is_empty())
                            && parent.unsat.iter().filter(|u| u.locants.is_empty()).map(|u| u.mult as usize).sum::<usize>() == locs.len();
                        // CAS の `3-buten-1-yloxy`, `2-propen-1-ylamino`: 前のロカントは不飽和の位置
                        let cas_unsat = consumed && matches!(parent.kind, ParentKind::Chain(_)) && !parent.unsat.is_empty();
                        if !ring_kind(&parent.kind) && !unsat_chain && !cas_unsat {
                            continue;
                        }
                        // `2-cyclopentylpropyl`: 飽和の単環の基に結合位置のロカントは要らない
                        if !consumed && matches!(parent.kind, ParentKind::Cycle(_)) && parent.unsat.is_empty() && parent.replacements.is_empty() {
                            continue;
                        }
                        for (sufs, p3) in self.suffixes(q, end) {
                            // `1,3-thiazol-3-ium-3-ylmethyl`: 電荷の接尾語の後の基
                            let suf = match sufs.as_slice() {
                                [suf] => suf,
                                [ch, suf] if ch.def.charge != 0 && ch.def.attach_order.is_none() && ring_kind(&parent.kind) => suf,
                                _ => continue,
                            };
                            // (`2-azaspiro[3.3]heptan-6-ylidene(phenyl)methyl`: ロカントを骨格置換が使えば ylidene も)
                            let order_ok = suf.def.attach_order == Some(1) || consumed && suf.def.attach_order == Some(2);
                            if !order_ok || p3 >= end || (!consumed && !unsat_chain && !suf.locants.is_empty()) {
                                continue;
                            }
                            let sub = SubstAst {
                                stereo: vec![],
                                stereo_qualifier: StereoQualifier::None,
                                word_mult: 1,
                                acid_h: 0,
                                acid_site: None,
                                charge: None,
                                prefixes: vec![],
                                front_locants: if consumed { None } else { Some(locs.clone()) },
                                parent: parent.clone(),
                                suffixes: sufs.clone(),
                                span: p..p3,
                            };
                            out.push((
                                PrefixAst { locants: outer.clone(), mult: m, mult_form: form, body: PrefixBody::Subst(Box::new(sub)), span: p..p3 },
                                self.skip_hyphen(p3, end),
                            ));
                        }
                    }
                }
                if form != MultForm::Complex && (self.lx.byte(p2) == Some(b'[') || !matches!(self.lx.byte(p2), Some(b'(' | b'{'))) {
                    // `[2,3'-bipyridin]-5-yl` のように括弧が母体の一部のこともある
                    for (s, p3) in self.simple_substituent(p2, end) {
                        // `2-methoxyethoxy` のロカントは内側 (ethoxy の 2 位) のもの: 外側に位置が複数ある
                        // 複合置換基にロカントを付けた読みは作らない (入れ子の読みは build 側で作る)
                        // 元素記号のロカント (`N-methoxyethylurea` の N) は内側の鎖のものになれないので、外側の複合置換基に付ける
                        let elem_locs = !locs.is_empty() && locs.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
                        if !locs.is_empty() && !s.prefixes.is_empty() && multi_position(&s.parent.kind) && !elem_locs {
                            continue;
                        }
                        out.push((
                            PrefixAst {
                                locants: locs.clone(),
                                mult: m,
                                mult_form: form,
                                body: PrefixBody::Subst(Box::new(s)),
                                span: p..p3,
                            },
                            self.skip_hyphen(p3, end),
                        ));
                    }
                }
            }
        }
        out
    }

    fn skip_hyphen(&self, p: usize, end: usize) -> usize {
        if p < end && self.lx.byte(p) == Some(b'-') {
            p + 1
        } else {
            p
        }
    }

    /// 括弧なしの置換基。単純なもの (`methyl`, `chloro`, `propan-2-yl`) と、
    /// 単純な接頭語を 1 つ持つもの (`trifluoromethyl`, `pentyloxy`)。
    fn simple_substituent(&self, p: usize, end: usize) -> Vec<(SubstAst, usize)> {
        let mut out = self.simple_substituent_core(p, end);
        let n_simple = out.len();
        let mut mults: Vec<(u32, MultForm, usize)> = vec![(1, MultForm::None, p)];
        for (m, q) in self.lx.mults(p, BASIC_MULT) {
            mults.push((m, MultForm::Basic, q));
        }
        for (m, form, p1) in mults {
            for (inner, p2) in self.simple_substituent_core(p1, end) {
                if p2 >= end {
                    continue;
                }
                for (mut outer, p3) in self.simple_substituent_core(p2, end) {
                    outer.prefixes.insert(
                        0,
                        PrefixAst {
                            locants: vec![],
                            mult: m,
                            mult_form: form,
                            body: PrefixBody::Subst(Box::new(inner.clone())),
                            span: p..p2,
                        },
                    );
                    outer.span = p..p3;
                    out.push((outer, p3));
                }
            }
        }
        // 単純な解釈を先に試す
        out[n_simple..].sort_by_key(|x| std::cmp::Reverse(x.1));
        out
    }

    fn simple_substituent_core(&self, p: usize, end: usize) -> Vec<(SubstAst, usize)> {
        let mut out = Vec::new();
        for (parent, p1, _) in self.parent_core(p, end, None) {
            let mk = |parent: ParentAst, suffixes: Vec<SuffixAst>, pe: usize| SubstAst {
                stereo: vec![],
                stereo_qualifier: StereoQualifier::None,
                word_mult: 1,
                acid_h: 0,
                acid_site: None,
                charge: None,
                prefixes: vec![],
                front_locants: None,
                parent,
                suffixes,
                span: p..pe,
            };
            match parent.kind {
                ParentKind::Group(_) | ParentKind::Acid(_, AcidForm::Acyl) => {
                    out.push((mk(parent, vec![], p1), p1));
                }
                _ => {
                    // `hexoxy`, `but-2-enoxy` = (alkyl)oxy
                    if matches!(parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_)) && self.lx.at(p1, "oxy") && p1 + 3 <= end {
                        if let (Some(yl), Some(oxy)) = (
                            SUFFIXES.iter().find(|d| d.names == ["yl"]),
                            GROUPS.iter().find(|g| g.names == ["oxy"]),
                        ) {
                            let ylsuf = SuffixAst { locants: vec![], mult: 1, def: yl, added_h: vec![], isotope: vec![], iso_span: None, span: p1..p1, name_span: p1..p1 };
                            let inner = mk(parent.clone(), vec![ylsuf], p1);
                            let opar = ParentAst {
                                kind: ParentKind::Group(oxy),
                                replacements: vec![],
                                unsat: vec![],
                                spelling: None,
                                span: p1..p1 + 3,
                            };
                            let mut outer = mk(opar, vec![], p1 + 3);
                            outer.prefixes.push(PrefixAst {
                                locants: vec![],
                                mult: 1,
                                mult_form: MultForm::None,
                                body: PrefixBody::Subst(Box::new(inner)),
                                span: p..p1,
                            });
                            out.push((outer, p1 + 3));
                        }
                    }
                    for (sufs, p2) in self.suffixes(p1, end) {
                        if sufs.last().is_some_and(|s| s.def.attach_order.is_some()) {
                            out.push((mk(parent.clone(), sufs, p2), p2));
                        }
                    }
                }
            }
        }
        out
    }

    // ------------------------------------------------------------------
    // 母体 + 接尾語
    // ------------------------------------------------------------------

    fn parent_and_suffixes(&self, p: usize, end: usize) -> Vec<(Option<Vec<Locant>>, ParentAst, Vec<SuffixAst>)> {
        let mut out = Vec::new();
        let mut leads: Vec<(Option<Vec<Locant>>, usize)> = vec![(None, p)];
        // `1,1':4',1''-terphenyl`
        if let Some((locs, p1)) = self.lx.assembly_lead(p, end) {
            if self.lx.byte(p1) == Some(b'-') {
                leads.push((Some(locs), p1 + 1));
            }
        }
        if let Some((locs, p1)) = self.lx.locant_list(p, end) {
            if self.lx.byte(p1) == Some(b'-') {
                leads.push((Some(locs), p1 + 1));
            } else if self.lx.byte(p1) == Some(b'(') {
                // CAS の `4(3H)-quinazolinone`, `2,4(1H,3H)-pyrimidinedione`: 付加水素は最後のロカントの
                // 文字列に残して接尾語へ回す
                if let Some(close) = self.lx.match_bracket(p1, end) {
                    if let (Some(h), Some(b'-')) = (self.lx.added_h(p1 + 1, close), self.lx.byte(close + 1)) {
                        if !h.is_empty() {
                            let mut locs = locs.clone();
                            let l = locs.last_mut().unwrap();
                            let hs: Vec<String> = h.iter().map(|x| format!("{}H", x.text)).collect();
                            l.text = format!("{}({})", l.text, hs.join(","));
                            l.span.end = close + 1;
                            leads.push((Some(locs), close + 2));
                        }
                    }
                }
            }
        }
        for (lead, q) in leads {
            let has_added = lead.as_ref().is_some_and(|v| v.iter().any(|l| l.text.contains('(')));
            for (parent, p1, consumed) in self.parent_core(q, end, if has_added { None } else { lead.as_ref() }) {
                for (sufs, p2) in self.suffixes(p1, end) {
                    if p2 != end {
                        continue;
                    }
                    // `none`, `4-thianone`: 鎖の語幹 + 裸の e は鎖ではない (thian-4-one)
                    if sufs.is_empty() && p2 == p1 + 1 && matches!(parent.kind, ParentKind::Chain(_)) && parent.unsat.is_empty() && !self.lx.lo(0, p1).ends_with("an") {
                        continue;
                    }
                    // `1-pyrrolidyl` は pyrrolidin-1-yl (yl_alt)。pyrrol + id + yl (陰イオンの基) ではない
                    if parent.spelling.is_none()
                        && sufs.iter().any(|x| x.def.charge < 0)
                        && RINGS.iter().any(|d| d.yl_alt.is_some_and(|alt| self.lx.at(q, alt) && self.lx.at(q + alt.len(), "yl")))
                    {
                        continue;
                    }
                    let front = if consumed { None } else { lead.clone() };
                    out.push((front, parent.clone(), sufs));
                }
            }
        }
        out
    }

    /// 接尾語の並び (空も含む)。母体の末尾の e (省略可) もここで読む。
    fn suffixes(&self, p: usize, end: usize) -> Vec<(Vec<SuffixAst>, usize)> {
        let mut out = Vec::new();
        let mut starts = vec![p];
        if self.lx.lo_byte(p) == Some(b'e') && p < end {
            starts.push(p + 1);
        }
        for s in starts {
            out.push((vec![], s));
            out.extend(self.amido_suffix(s, end));
            for (suf, p1) in self.one_suffix(s, end) {
                out.push((vec![suf.clone()], p1));
                // `(piperidin-2-ide-4-carboxamido)`
                if suf.def.charge != 0 && suf.def.attach_order.is_none() {
                    out.extend(self.amido_suffix(p1, end).into_iter().map(|(v, q)| ([vec![suf.clone()], v].concat(), q)));
                }
                for (suf2, p2) in self.one_suffix(p1, end) {
                    // 結合点を作る接尾語は 1 つまで (methylsulfonyl を meth+yl+sulfonyl と読まない)
                    if suf.def.attach_order.is_some() && suf2.def.attach_order.is_some() {
                        continue;
                    }
                    // 3 つ目: `imidazol-3-ium-2-id-1-yl` (電荷の接尾語 2 つの後の基)
                    if suf.def.charge != 0
                        && suf2.def.charge != 0
                        && suf.def.charge.signum() != suf2.def.charge.signum()
                        && suf.def.attach_order.is_none()
                        && suf2.def.attach_order.is_none()
                    {
                        for (suf3, p3) in self.one_suffix(p2, end) {
                            // (`1,3-oxazol-3-ium-2-id-4-amine` も)
                            if suf3.def.charge == 0 {
                                out.push((vec![suf.clone(), suf2.clone(), suf3], p3));
                            }
                        }
                    }
                    out.push((vec![suf.clone(), suf2], p2));
                }
            }
        }
        out
    }

    /// `ethanimidamido`, `pyridine-4-carbohydrazido`, `ethanethioamido`: アミド・ヒドラジドの接尾語の e を o に
    /// 変えた基 (P-66.1.4.4, P-66.3.2.3, P-66.4.1.3.5)。接尾語と、末端の N の結合点の 2 つに分けて読む。
    fn amido_suffix(&self, p: usize, end: usize) -> Vec<(Vec<SuffixAst>, usize)> {
        let yl = |sp: std::ops::Range<usize>| SuffixAst { locants: vec![], mult: 1, def: &crate::lexicon::AMIDO, added_h: vec![], isotope: vec![], iso_span: None, span: sp.clone(), name_span: sp };
        let mut out = Vec::new();
        if p >= 8 && self.lx.at(p - 8, "hydrazido") && p < end {
            out.push((vec![yl(p - 8..p + 1)], p + 1));
        }
        let (locs, p1) = match self.lx.byte(p) {
            Some(b'-') => match self.lx.locant_list(p + 1, end) {
                Some((l, q)) if l.len() == 1 && self.lx.byte(q) == Some(b'-') => (l, q + 1),
                _ => return out,
            },
            _ => (vec![], p),
        };
        for (w, name) in [("sulfonamizo", "sulfonamide"), ("sulfinamizo", "sulfinamide"), ("carboxamizo", "carboxamide")] {
            let q = p1 + w.len();
            if q <= end && self.lx.at(p1, w) {
                if let Some(def) = SUFFIXES.iter().find(|d| d.names.contains(&name)) {
                    let suf = SuffixAst { locants: locs.clone(), mult: 1, def, added_h: vec![], isotope: vec![], iso_span: None, span: p..q, name_span: p1..q };
                    out.push((vec![suf, yl(p1..q)], q));
                }
            }
        }
        for def in SUFFIXES {
            for name in def.names {
                let Some(h) = name.strip_suffix('e').filter(|h| h.ends_with("hydrazid") || h.ends_with("amid") && !matches!(*h, "amid" | "carboxamid" | "sulfonamid" | "sulfinamid")) else { continue };
                let q = p1 + h.len();
                if q < end && self.lx.at(p1, h) && self.lx.lo_byte(q) == Some(b'o') {
                    let suf = SuffixAst { locants: locs.clone(), mult: 1, def, added_h: vec![], isotope: vec![], iso_span: None, span: p..q + 1, name_span: p1..q + 1 };
                    out.push((vec![suf, yl(p1..q + 1)], q + 1));
                }
            }
        }
        out
    }

    fn one_suffix(&self, p: usize, end: usize) -> Vec<(SuffixAst, usize)> {
        let mut out = Vec::new();
        let mut leads: Vec<(Vec<Locant>, Vec<Locant>, usize)> = vec![(vec![], vec![], p)];
        if self.lx.byte(p) == Some(b'-') {
            if let Some((locs, p1)) = self.lx.locant_list(p + 1, end) {
                let mut added = vec![];
                let mut p2 = p1;
                if self.lx.byte(p1) == Some(b'(') {
                    if let Some(close) = self.lx.match_bracket(p1, end) {
                        if let Some(h) = self.lx.added_h(p1 + 1, close) {
                            added = h;
                            p2 = close + 1;
                        }
                    }
                }
                if self.lx.byte(p2) == Some(b'-') {
                    leads.push((locs, added, p2 + 1));
                }
            }
        }
        // `propan(18O)amide`, `purin-6-(15N)amine`, `oxolan-2-(18O)one`: 接尾語の前の同位体
        type Lead = (Vec<Locant>, Vec<Locant>, usize, Vec<crate::ast::IsotopeSpec>, Option<Span>);
        let mut leads2: Vec<Lead> = Vec::new();
        for (locs, added, p1) in leads {
            if let Some((specs, q)) = self.lx.isotope_spec(p1, end) {
                leads2.push((locs.clone(), added.clone(), q, specs, Some(p1..q)));
            }
            leads2.push((locs, added, p1, vec![], None));
        }
        for (locs, added, p1, iso, iso_span) in leads2 {
            let mut mults: Vec<(u32, usize)> = vec![(1, p1)];
            mults.extend(self.lx.mults(p1, BASIC_MULT));
            // `tetrone`, `pentol`: 倍数の a を母音の前で落とす (PubChem)
            for (name, m) in BASIC_MULT {
                if *m >= 4 && name.ends_with('a') && self.lx.at(p1, &name[..name.len() - 1]) {
                    let q1 = p1 + name.len() - 1;
                    if self.lx.lo_byte(q1).is_some_and(is_vowel) {
                        mults.push((*m, q1));
                    }
                }
            }
            // `benzene-1,2-bis(thiolate)`: `dithio…` と紛れない書き方
            for (m, q1) in self.lx.mults(p1, COMPLEX_MULT) {
                if m < 2 || self.lx.byte(q1) != Some(b'(') {
                    continue;
                }
                for def in SUFFIXES.iter().filter(|d| d.names.iter().any(|n| *n == "olate" || n.ends_with("thioperoxol") || n.ends_with("selenoperoxol") || n.ends_with("peroxolate") && !n.starts_with(['-', '(']) || n.starts_with("thiol") || n.starts_with("selenol") || n.starts_with("tellurol"))) {
                    for name in def.names {
                        let q2 = q1 + 1 + name.len();
                        if self.lx.at(q1 + 1, name) && q2 < end && self.lx.byte(q2) == Some(b')') {
                            out.push((SuffixAst { locants: locs.clone(), mult: m, def, added_h: added.clone(), isotope: iso.clone(), iso_span: iso_span.clone(), span: p..q2 + 1, name_span: p1..q2 + 1 }, q2 + 1));
                        }
                    }
                }
            }
            for (m, p2) in mults {
                for &(def, name) in crate::lexicon::index::suffixes(self.lx.lo_byte(p2)) {
                    if self.lx.at(p2, name) && p2 + name.len() <= end {
                        out.push((
                            SuffixAst { locants: locs.clone(), mult: m, def, added_h: added.clone(), isotope: iso.clone(), iso_span: iso_span.clone(), span: p..p2 + name.len(), name_span: p1..p2 + name.len() },
                            p2 + name.len(),
                        ));
                    }
                }
            }
        }
        out
    }

    /// [`Parser::parent_core_at`] の結果を覚える。直前のロカントがなければ、同じ位置を何度も読む。
    fn parent_core(&self, p: usize, end: usize, lead: Option<&Vec<Locant>>) -> Cores {
        if lead.is_some() {
            return self.parent_core_at(p, end, lead);
        }
        let key = (p, end, self.fusion_depth.get(), self.mult_busy.borrow().clone());
        if let Some(v) = self.core_memo.borrow().get(&key) {
            return v.to_vec();
        }
        let (v, cut) = watch_cut(|| self.parent_core_at(p, end, None));
        // 上限で候補を捨てた結果と、深さの上限に近い所の結果は覚えない
        if !cut && self.subst_depth.get() * 2 < DEPTH_LIMIT.with(|c| c.get()) {
            self.core_memo.borrow_mut().insert(key, Rc::new(v.clone()));
        }
        v
    }

    /// 母体の骨格と不飽和語尾。`lead` は直前のロカント (HW・a 命名・
    /// naphthyridine などが使う)。戻り値の bool はそれを使ったか。
    fn parent_core_at(&self, p: usize, end: usize, lead: Option<&Vec<Locant>>) -> Cores {
        let mut out = Vec::new();
        let mk = |kind: ParentKind, reps: Vec<Replacement>, unsat: Vec<UnsatAst>, spelling: Option<&'static str>, pe: usize| ParentAst {
            kind,
            replacements: reps,
            unsat,
            spelling,
            span: p..pe,
        };
        // ---- 環集合 `1,4'-bipiperidine`, `[2,3'-bipyridin]` ----
        if let Some(locs) = lead {
            if locs.len() == 2 && self.lx.at(p, "bi") {
                for (comp, pe, double) in self.assembly_component(p + 2, end) {
                    let links = vec![(locs[0].clone(), locs[1].clone())];
                    let par = mk(ParentKind::Assembly { comp: Box::new(comp), links, double }, vec![], vec![], None, pe);
                    let q = pe + usize::from(self.lx.lo_byte(pe) == Some(b'e'));
                    out.extend(self.assembly_enes(&par, q, end).into_iter().map(|(a, q)| (a, q, true)));
                    out.push((par, pe, true));
                }
            }
            // `1,1':4',1''-terphenyl`, `2,2':6',2''-terpyridine`, `...-quaterphenyl`
            for (n, word) in [(3usize, "ter"), (4, "quater"), (5, "quinque"), (6, "sexi"), (7, "septi"), (8, "octi"), (9, "novi"), (10, "deci")] {
                if locs.len() == 2 * (n - 1) && self.lx.at(p, word) {
                    for (comp, pe, double) in self.assembly_component(p + word.len(), end) {
                        if double {
                            continue;
                        }
                        let links = locs.chunks(2).map(|c| (c[0].clone(), c[1].clone())).collect();
                        out.push((mk(ParentKind::Assembly { comp: Box::new(comp), links, double }, vec![], vec![], None, pe), pe, true));
                    }
                }
            }
        }
        if lead.is_none() && matches!(self.lx.byte(p), Some(b'[' | b'(')) {
            if let Some(close) = self.lx.match_bracket(p, end) {
                let lead2 = self.lx.assembly_lead(p + 1, close).filter(|(_, q)| self.lx.byte(*q) == Some(b'-'));
                for (locs, q) in lead2.into_iter().chain(self.lx.locant_list(p + 1, close)) {
                    if self.lx.byte(q) == Some(b'-') {
                        for (par, pe, used) in self.parent_core(q + 1, close, Some(&locs)) {
                            // `[2,2'-bithiophene]`: 語幹の後の e
                            let full = pe == close || (pe + 1 == close && self.lx.lo_byte(pe) == Some(b'e'));
                            if used && full && matches!(par.kind, ParentKind::Assembly { .. }) {
                                let mut par = par;
                                par.span = p..close + 1;
                                out.push((par.clone(), close + 1, false));
                                out.extend(self.assembly_enes(&par, close + 1, end).into_iter().map(|(a, q)| (a, q, false)));
                            }
                        }
                    }
                }
            }
        }
        // ---- 乗法命名 `2,2'-oxydiethanol`, `N,N'-(1,3-phenylene)diacetamide`, `ethylenediamine` ----
        let busy = self.mult_busy.borrow().contains(&(p, end));
        let rest = self.lx.lo(p, end);
        let has_mult = ["di", "tri", "tetra", "bis", "tris", "pentaylpenta", "hexaylhexa", "heptaylhepta", "octaylocta", "nonaylnona", "decayldeca", ")penta", ")hexa", ")hepta", ")octa", ")nona", ")deca", "]penta", "]hexa", "]hepta", "]octa", "]nona", "]deca"].iter().any(|m| rest.get(1..).is_some_and(|r| r.contains(m)));
        // `2-butyne-1,4-diylbis(diphenylphosphine)` (CAS): 前のロカント 1 つは連結基の不飽和のもの
        let diyl_lead = lead.is_some_and(|l| l.len() == 1) && (rest.contains("ne-1,") || rest.contains("ene-") || rest.contains("yne-")) && rest.contains("diyl");
        if !busy && has_mult && (lead.is_none_or(|l| l.len() >= 2) || diyl_lead) {
            let cached = self.linker_memo.borrow().get(&(p, end)).cloned();
            let linkers = match cached {
                Some(v) => v,
                None => {
                    self.mult_busy.borrow_mut().push((p, end));
                    let v = Rc::new(self.mult_linker(p, end));
                    self.mult_busy.borrow_mut().retain(|x| *x != (p, end));
                    self.linker_memo.borrow_mut().insert((p, end), v.clone());
                    v
                }
            };
            for (linker, q2) in linkers.iter().cloned() {
                let mut units: Vec<(u32, SubstAst)> = Vec::new();
                // 倍数から始まる母体の名前 (`sulfanyldibenzothiophene`, `methylsulfanyldithiepane`) は乗法にしない
                let ring_with_mult = || {
                    self.parent_and_suffixes(q2, end)
                        .iter()
                        .any(|(f, par, _)| f.is_none() && match &par.kind {
                            // 環だけ (`disulfane` のような鎖の水素化物は除く)
                            ParentKind::Ring(d) => d.smiles.bytes().any(|c| c.is_ascii_digit()),
                            ParentKind::Fused { .. } | ParentKind::Hw { size: 5.., .. } => true,
                            _ => false,
                        })
                };
                let skip_basic = !self.lx.mults(q2, BASIC_MULT).is_empty() && ring_with_mult();
                for (m, q3) in self.lx.mults(q2, BASIC_MULT).into_iter().filter(|_| !skip_basic) {
                    for (front, parent, sufs) in self.parent_and_suffixes(q3, end) {
                        if front.is_some() || matches!(parent.kind, ParentKind::Multiplied { .. }) {
                            continue;
                        }
                        let span = q3..end;
                        units.push((m, SubstAst {
                            stereo: vec![],
                            stereo_qualifier: StereoQualifier::None,
                            word_mult: 1,
                            acid_h: 0,
                            acid_site: None,
                            charge: None,
                            prefixes: vec![],
                            front_locants: None,
                            parent,
                            suffixes: sufs,
                            span,
                        }));
                    }
                }
                // 二価の基の単位 `oxydiethylene`, `oxydi-4,1-phenylene` (CAS), `oxybis(4,1-phenylene)`
                for (m, q3) in self.lx.mults(q2, BASIC_MULT) {
                    let q4 = if self.lx.byte(q3) == Some(b'-') && self.lx.byte(q3 + 1).is_some_and(|c| c.is_ascii_digit()) { q3 + 1 } else { q3 };
                    for (s, qe) in self.mult_linker(q4, end) {
                        if qe == end && (matches!(s.parent.kind, ParentKind::LinkerChain(_)) || s.prefixes.is_empty() && s.suffixes.len() == 1 && s.suffixes[0].mult == 2) {
                            units.push((m, s));
                        }
                    }
                }
                for (m, q3) in self.lx.mults(q2, COMPLEX_MULT) {
                    if matches!(self.lx.byte(q3), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(q3, end) == Some(end - 1) {
                        for (s, qe) in self.mult_linker(q3 + 1, end - 1) {
                            let chain = matches!(s.parent.kind, ParentKind::LinkerChain(_));
                            if qe == end - 1 && (chain || s.prefixes.is_empty() && s.suffixes.len() == 1 && s.suffixes[0].mult == 2 && !matches!(self.lx.byte(q3 + 1), Some(b'(' | b'[' | b'{'))) {
                                units.push((m, s));
                            }
                        }
                    }
                    if matches!(self.lx.byte(q3), Some(b'(' | b'[' | b'{')) && self.lx.match_bracket(q3, end) == Some(end - 1) {
                        // 語と同じ順位で (`bis(diethylmethylammonium)` は平らな読みを先に)
                        let mut us = self.subst(q3 + 1, end - 1);
                        us.sort_by_key(|s| self.subst_rank(s));
                        for s in us {
                            units.push((m, s));
                        }
                    }
                }
                for (m, unit) in units {
                    let unit_locants = lead.cloned().unwrap_or_default();
                    if m < 2 || (!unit_locants.is_empty() && unit_locants.len() != m as usize) {
                        continue;
                    }
                    // 二価の単位 (`bis(carbonyloxy-3,1-propanediyl)`) の結合点は単位の中で決まる
                    let divalent = matches!(unit.parent.kind, ParentKind::LinkerChain(_)) || unit.suffixes.len() == 1 && unit.suffixes[0].mult == 2 && unit.suffixes[0].def.attach_order.is_some();
                    if divalent && !unit_locants.is_empty() {
                        continue;
                    }
                    let kind = ParentKind::Multiplied { linker: Box::new(linker.clone()), unit: Box::new(unit), count: m, unit_locants };
                    out.push((mk(kind, vec![], vec![], None, end), end, lead.is_some()));
                }
            }
        }
        // ---- 環成分のスピロ `spiro[indene-1,4'-piperidine]` ----
        // (`dispiro[cyclohexane-1,3'-[1,2,4]trioxolane-5',2''-adamantane]` は直線状につながる 3 成分)
        for (w, n) in [("spiro[", 1), ("dispiro[", 2), ("trispiro[", 3), ("tetraspiro[", 4), ("pentaspiro[", 5), ("hexaspiro[", 6)] {
            if lead.is_some() || !self.lx.at(p, w) {
                continue;
            }
            if let Some(close) = self.lx.match_bracket(p + w.len() - 1, end) {
                if let Some((comps, links)) = self.spiro_components(p + w.len(), close).filter(|x| n == 1 || x.1.len() == n) {
                    let par = mk(ParentKind::SpiroRings { comps, links }, vec![], vec![], None, close + 1);
                    out.extend(self.assembly_enes(&par, close + 1, end).into_iter().map(|(a, q)| (a, q, false)));
                    out.push((par, close + 1, false));
                }
            }
        }
        // ---- 保持名の炭化水素の縮合環の a 置換 (CAS/PubChem `1,8-diazapyrene`, `4,5-diazafluorene`, `2-azaanthracene`) ----
        if lead.is_some() {
            for (reps, q) in self.a_prefix_seq(p, end, true, lead) {
                if reps.is_empty() {
                    continue;
                }
                for def in rings_from(self.lx.lo_byte(q)).filter(|d| self.lx.at(q, d.stem)) {
                    let carbo = def.smiles.contains('c') && def.smiles.chars().all(|c| !c.is_ascii_alphabetic() || c == 'c' || c == 'C');
                    let fused = def.smiles.bytes().filter(|c| c.is_ascii_digit()).count() >= 4;
                    if carbo && fused && def.replace.is_none() {
                        let pe = q + def.stem.len();
                        out.push((mk(ParentKind::Ring(def), reps.clone(), vec![], None, pe), pe, true));
                    }
                }
            }
        }
        // ---- 保持名の環 ----
        for def in rings_from(self.lx.lo_byte(p)) {
            if let Some((el, _n)) = def.replace {
                let Some(locs) = lead else { continue };
                if self.lx.at(p, def.stem) {
                    let pe = p + def.stem.len();
                    let rep = Replacement { locants: locs.clone(), mult: locs.len() as u32, element: el, span: p..pe };
                    out.push((mk(ParentKind::Ring(def), vec![rep], vec![], None, pe), pe, true));
                }
                continue;
            }
            // `tetraphenyl`, `hexaphenyl` は phenyl の倍数で、tetraphene などの基 (`tetraphen-1-yl`) ではない
            // `(…-tetrayl)tetraphenol`, `hexaphenol` も phenol の倍数
            let phenyls = matches!(def.name, "tetraphene" | "pentaphene" | "hexaphene" | "heptaphene") && (self.lx.at(p + def.stem.len(), "yl") || self.lx.at(p + def.stem.len(), "ol"));
            if self.lx.at(p, def.stem) && !phenyls {
                let pe = p + def.stem.len();
                out.push((mk(ParentKind::Ring(def), vec![], vec![], None, pe), pe, false));
            }
            // `entpimar-8(14)-ene` (normalize が `ent-` を母体の前に寄せたもの): 鏡像の母体
            if def.unsat_stem.is_some() && def.smiles.contains('@') && self.lx.at(p, "ent") {
                let q = p + 3;
                if self.lx.at(q, def.stem) {
                    let pe = q + def.stem.len();
                    out.push((mk(ParentKind::Ring(def), vec![], vec![], Some("ent"), pe), pe, false));
                }
                if let Some(u) = def.unsat_stem.filter(|u| self.lx.at(q, u)) {
                    for (unsat, q2) in self.chain_tail(q + u.len(), end) {
                        if !unsat.is_empty() {
                            out.push((mk(ParentKind::Ring(def), vec![], unsat, Some("ent"), q2), q2, false));
                        }
                    }
                }
            }
            // `androst-4-ene-3,17-dione`, `pregna-1,4-diene`, `cholest-5-en-3-ol`
            if let Some(u) = def.unsat_stem {
                if self.lx.at(p, u) {
                    for (unsat, q2) in self.chain_tail(p + u.len(), end) {
                        if !unsat.is_empty() {
                            out.push((mk(ParentKind::Ring(def), vec![], unsat, None, q2), q2, false));
                        }
                    }
                }
            }
            if let Some(alt) = def.yl_alt {
                if self.lx.at(p, alt) && self.lx.at(p + alt.len(), "yl") {
                    let pe = p + alt.len();
                    out.push((mk(ParentKind::Ring(def), vec![], vec![], Some("yl_alt"), pe), pe, false));
                }
            }
        }
        // ---- 酸 ----
        for &def in crate::lexicon::index::acids(self.lx.lo_byte(p)) {
            for (form_name, form) in def.forms() {
                let tail = if form == AcidForm::Acid { " acid" } else { "" };
                let pe = p + form_name.len() + tail.len();
                if self.lx.at(p, form_name) && self.lx.at(p + form_name.len(), tail) {
                    out.push((mk(ParentKind::Acid(def, form), vec![], vec![], None, pe), pe, false));
                }
            }
            // `benzohydrazide`, `acetohydrazide`
            if let Some(stem) = def.amide.and_then(|a| a.strip_suffix("amide")) {
                let pe = p + stem.len() + "ohydrazide".len();
                if self.lx.at(p, stem) && self.lx.at(p + stem.len(), "ohydrazide") {
                    out.push((mk(ParentKind::Acid(def, AcidForm::Hydrazide), vec![], vec![], None, pe), pe, false));
                }
                // `acetohydrazido`: 語尾の `o` は接尾語として読む (`amido_suffix`)
                if self.lx.at(p, stem) && self.lx.at(p + stem.len(), "ohydrazido") {
                    out.push((mk(ParentKind::Acid(def, AcidForm::Hydrazide), vec![], vec![], None, pe - 1), pe - 1, false));
                }
            }
            // `acetic anhydride` の acetic
            if self.lx.at(p, def.ic) && p + def.ic.len() == end {
                let pe = end;
                out.push((mk(ParentKind::Acid(def, AcidForm::Acid), vec![], vec![], Some("ic"), pe), pe, false));
            }
        }
        // ---- 基 ----
        for &(def, name) in crate::lexicon::index::groups(self.lx.lo_byte(p)) {
            if self.lx.at(p, name) {
                let pe = p + name.len();
                out.push((mk(ParentKind::Group(def), vec![], vec![], None, pe), pe, false));
            }
        }
        if self.lx.at(p, "amine") {
            out.push((mk(ParentKind::Amine, vec![], vec![], None, p + 5), p + 5, false));
        }
        // ---- 鎖・環の骨格 (a 置換を含む) ----
        let mut rep_opts: Vec<(Vec<Replacement>, usize, bool)> = vec![(vec![], p, false)];
        for (reps, q) in self.a_prefix_seq(p, end, false, lead) {
            rep_opts.push((reps, q, lead.is_some()));
        }
        for (reps, q, consumed) in rep_opts {
            for (kind, q1, spelling) in self.skeleton(q, end) {
                for (unsat, q2) in self.chain_tail(q1, end) {
                    out.push((mk(kind.clone(), reps.clone(), unsat, spelling, q2), q2, consumed));
                }
            }
        }
        // ---- 縮合炭化水素の a 置換 `8-oxa-1-thia-dibenzo[e,h]azulene` (炭化水素の番号のまま, FR-5.3) ----
        if lead.is_some() {
            for (reps, q) in self.a_prefix_seq(p, end, false, lead) {
                if reps.iter().any(|r| r.locants.len() != r.mult as usize) {
                    continue;
                }
                let q = q + usize::from(self.lx.byte(q) == Some(b'-'));
                for (prefixes, q1) in self.fusion_prefixes(q, end) {
                    for (base, q2) in self.fusion_base(q1, end) {
                        let carbo = |c: &FusionComp| match c {
                            FusionComp::Carbo(_) => true,
                            FusionComp::Ring(d, r) => r.is_empty() && d.smiles.bytes().all(|b| !b.is_ascii_alphabetic() || b == b'c' || b == b'C'),
                            _ => false,
                        };
                        if carbo(&base) && prefixes.iter().all(|x| carbo(&x.comp)) {
                            out.push((mk(ParentKind::Fused { prefixes: prefixes.clone(), base, base_span: q1..q2 }, reps.clone(), vec![], None, q2), q2, true));
                        }
                    }
                }
            }
        }
        // ---- 縮合命名 (CAS の `2-dibenzofuranamine`: 前のロカントは接尾語のもの) ----
        {
            for (prefixes, q) in self.fusion_prefixes(p, end) {
                for (base, q2) in self.fusion_parents(q, end, prefixes.last().map_or(0, |x| x.parents.len())) {
                    out.push((mk(ParentKind::Fused { prefixes: prefixes.clone(), base, base_span: q..q2 }, vec![], vec![], None, q2), q2, false));
                }
            }
        }
        // ---- `[1,5]benzothiazepine`, `[2]benzazepine` ----
        if lead.is_none() && self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                if let Some((locs, q)) = self.lx.locant_list(p + 1, close) {
                    if q == close && self.lx.at(close + 1, "benz") {
                        for (parent, q2, consumed) in self.parent_core(close + 1, end, Some(&locs)) {
                            if consumed && matches!(parent.kind, ParentKind::BenzoHw { .. }) {
                                let mut parent = parent;
                                parent.span = p..q2;
                                out.push((parent, q2, false));
                            }
                        }
                    }
                }
            }
        }
        // ---- benzo + 単環ヘテロ環 (1-benzothiepine) ----
        if let Some(locs) = lead {
            for b in ["benzo", "benz"] {
                if !self.lx.at(p, b) {
                    continue;
                }
                for (reps, q) in self.a_prefix_seq(p + b.len(), end, true, Some(locs)) {
                    for (ending, size, sat) in hw_endings(self.lx.at(q, "cyclo")) {
                        if !sat && self.lx.at(q, ending) {
                            let pe = q + ending.len();
                            out.push((mk(ParentKind::BenzoHw { size }, reps.clone(), vec![], None, pe), pe, true));
                        }
                    }
                }
            }
        }
        // ---- Hantzsch–Widman ----
        // 元素の名前 (六員環の `iod` + `ine` ではない)
        let halogen = ["iodine", "bromine", "chlorine"].iter().any(|n| self.lx.at(p, n));
        for (reps, q) in self.a_prefix_seq(p, end, true, lead).into_iter().filter(|_| !halogen) {
            // ヘテロ原子 1 つの単環は 1 位: `2-azepanone` の 2 はヘテロ原子のロカントでない
            let one_hetero = reps.iter().map(|r| r.locants.len().max(1)).sum::<usize>() == 1;
            let mut reps = reps;
            let mut consumed = lead.is_some();
            // `5-methyl-2,4-thiazolidinedione`: HW のヘテロ原子は 1 位を含む。1 のないロカントは接尾語のもの
            // (1 のない読みを先に試し、だめならヘテロ原子のロカントとして読む: CAS `2,3,5-trioxolanyl`)
            let no_one = !one_hetero && reps.iter().any(|r| !r.locants.is_empty()) && reps.iter().all(|r| r.locants.iter().all(|l| l.text != "1"));
            let keep = (consumed && no_one).then(|| reps.clone());
            if consumed && (one_hetero && reps.iter().any(|r| r.locants.iter().any(|l| l.text != "1")) || no_one) {
                for r in reps.iter_mut() {
                    r.locants.clear();
                }
                consumed = false;
            }
            let variants: Vec<(Vec<Replacement>, bool)> = std::iter::once((reps, consumed)).chain(keep.map(|k| (k, true))).collect();
            for (reps, consumed) in variants {
            for (ending, size, sat) in hw_endings(self.lx.at(q, "cyclo")) {
                // 6 員環の `-ane` は O, S, Se, Te, Bi, Hg が最後のとき (silane, siloxane は単核・鎖)
                if ending == "an" && !reps.last().is_some_and(|r| matches!(r.element, "O" | "S" | "Se" | "Te" | "Bi" | "Hg")) {
                    continue;
                }
                // `diphenyl-1-pyrenylphosphine`: P, As, Sb, B 1 つの 6 員環は `-inine` で、`-ine` は水素化物
                if ending == "in" && one_hetero && reps.last().is_some_and(|r| matches!(r.element, "P" | "As" | "Sb" | "B")) {
                    continue;
                }
                // `hexane thiol`: 語の終わりの thiol は接尾語の語で、thiole (チオフェン) ではない
                if ending == "ol" && one_hetero && reps.last().is_some_and(|r| r.element == "S") && self.lx.at(q, "ol") && matches!(self.lx.byte(q + 2), None | Some(b' ')) {
                    continue;
                }
                // `distannathiane`, `disilathiane` は Sn-S-Sn の鎖 (siloxane と同じ)
                if ending == "an" && reps.len() == 2 && reps[0].locants.is_empty() && reps[1].locants.is_empty() && (matches!(reps[0].element, "Si" | "Ge" | "Sn" | "Pb") || reps[0].mult > 1 && reps[1].mult == 1 && matches!(reps[0].element, "B" | "P" | "As" | "Sb" | "S" | "Se" | "Te")) {
                    continue;
                }
                if self.lx.at(q, ending) {
                    let pe = q + ending.len();
                    out.push((mk(ParentKind::Hw { size, saturated: sat }, reps.clone(), vec![], None, pe), pe, consumed));
                }
            }
            }
        }
        // `2-oxazolidinone` (CAS): 前のロカントは接尾語のもの。ヘテロ原子のロカントは暗黙
        if lead.is_some_and(|l| l.len() == 1) {
            for (reps, q) in self.a_prefix_seq(p, end, true, None) {
                if reps.iter().map(|r| r.locants.len().max(1)).sum::<usize>() < 2 || reps.iter().any(|r| !r.locants.is_empty()) {
                    continue;
                }
                for (ending, size, sat) in hw_endings(self.lx.at(q, "cyclo")) {
                    if self.lx.at(q, ending) {
                        let pe = q + ending.len();
                        out.push((mk(ParentKind::Hw { size, saturated: sat }, reps.clone(), vec![], None, pe), pe, false));
                    }
                }
            }
        }
        // `4,5-thiepanedione`: ヘテロ原子 1 つの単環の前の複数ロカントは接尾語のもの
        if lead.is_some_and(|l| l.len() >= 2) {
            for (reps, q) in self.a_prefix_seq(p, end, true, None) {
                if reps.len() != 1 || reps[0].mult != 1 || !reps[0].locants.is_empty() {
                    continue;
                }
                for (ending, size, sat) in hw_endings(self.lx.at(q, "cyclo")) {
                    if self.lx.at(q, ending) {
                        let pe = q + ending.len();
                        out.push((mk(ParentKind::Hw { size, saturated: sat }, reps.clone(), vec![], None, pe), pe, false));
                    }
                }
            }
        }
        // ---- CAS 接合命名 `benzenemethanol`, `indole-3-acetic acid` ----
        let rings: Vec<_> = out
            .iter()
            .filter(|(par, pe, _)| {
                *pe < end
                    && par.spelling.is_none()
                    && matches!(par.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::BenzoHw { .. })
                    || matches!(par.kind, ParentKind::Cycle(_) | ParentKind::Spiro(_) | ParentKind::Bicyclo(_)) && par.unsat.is_empty() && *pe < end
            })
            .cloned()
            .collect();
        // `cyclohex-3-ene-1-methanol`, `2-cyclohexene-1-acetic acid` (正規化後 `cyclohex-2-ene-1-...`):
        // 不飽和の単環も接合命名の環になる。語尾 `ene` の後にロカントと鎖が続くものだけ
        let mut ring_variants: Vec<(ParentAst, usize, bool, bool)> = Vec::new();
        for (ring, pe, consumed) in rings {
            // (`bicyclo[2.2.1]hept-5-ene-2-acetic acid` (CAS) も)
            if matches!(ring.kind, ParentKind::Cycle(_) | ParentKind::Bicyclo(_) | ParentKind::Spiro(_)) {
                for (unsat, q) in self.chain_tail(pe, end) {
                    if !unsat.is_empty() && self.lx.lo_byte(q) == Some(b'e') && self.lx.byte(q + 1) == Some(b'-') {
                        let mut r2 = ring.clone();
                        let mut unsat = unsat;
                        let mut used = consumed;
                        // CAS `3-cyclohexene-1-methanol`: 前のロカントは不飽和の位置
                        if let (false, Some(l), [u]) = (consumed, lead, unsat.as_mut_slice()) {
                            if u.locants.is_empty() && u.mult as usize == l.len() {
                                u.locants = l.clone();
                                used = true;
                            }
                        }
                        r2.unsat = unsat;
                        ring_variants.push((r2, q + 1, used, true));
                    }
                }
            }
            ring_variants.push((ring, pe, consumed, false));
        }
        for (ring, pe, consumed, unsat_ring) in ring_variants {
            let mut starts: Vec<(Vec<Locant>, usize)> = vec![(vec![], pe)];
            if self.lx.lo_byte(pe) == Some(b'e') {
                starts.push((vec![], pe + 1));
            }
            if unsat_ring {
                starts = vec![(vec![], pe)];
            } else if matches!(ring.kind, ParentKind::Cycle(_) | ParentKind::Spiro(_) | ParentKind::Bicyclo(_)) {
                // `cyclohexanemethanol`: 骨格 cyclohex + an + e
                starts.clear();
                for t in ["ane", "an"] {
                    if self.lx.at(pe, t) {
                        starts.push((vec![], pe + t.len()));
                    }
                }
            }
            for (_, q) in starts.clone() {
                if self.lx.byte(q) == Some(b'-') {
                    if let Some((locs, q2)) = self.lx.locant_list(q + 1, end) {
                        if self.lx.byte(q2) == Some(b'-') {
                            starts.push((locs, q2 + 1));
                        }
                    }
                }
            }
            // `benzene-1,4-diacetic acid`, `2,5-thiophenediethanol`: 同じ鎖を複数
            let mut mstarts: Vec<(Vec<Locant>, u32, usize)> = Vec::new();
            for (at, q) in starts {
                if at.len() <= 1 {
                    mstarts.push((at.clone(), 1, q));
                }
                for (m, q1) in self.lx.mults(q, BASIC_MULT) {
                    if m > 1 && (at.is_empty() || at.len() == m as usize) {
                        mstarts.push((at.clone(), m, q1));
                    }
                }
            }
            for (at, mult, q) in mstarts {
                if !self.lx.byte(q).is_some_and(|c| c.is_ascii_lowercase()) {
                    continue;
                }
                let mut chains = Vec::new();
                for (kind, q1, spelling) in self.skeleton(q, end) {
                    if matches!(kind, ParentKind::Chain(n) if n <= 8) && spelling.is_none() {
                        for (unsat, q2) in self.chain_tail(q1, end) {
                            chains.push((ParentAst { kind: kind.clone(), replacements: vec![], unsat, spelling: None, span: q..q2 }, q2));
                        }
                    }
                }
                for def in ACIDS.iter().filter(|d| d.acid_atoms.len() == 1 && !d.smiles.contains(|c: char| c.is_ascii_digit())) {
                    for (form_name, form) in def.forms() {
                        let tail = if form == AcidForm::Acid { " acid" } else { "" };
                        let q2 = q + form_name.len() + tail.len();
                        if self.lx.at(q, form_name) && self.lx.at(q + form_name.len(), tail) {
                            chains.push((ParentAst { kind: ParentKind::Acid(def, form), replacements: vec![], unsat: vec![], spelling: None, span: q..q2 }, q2));
                        }
                    }
                }
                for (chain, q2) in chains {
                    let kind = ParentKind::Conjunctive { ring: Box::new(ring.clone()), chain: Box::new(chain), at: at.clone(), mult };
                    out.push((mk(kind, vec![], vec![], None, q2), q2, consumed));
                }
            }
        }
        out
    }

    /// 乗法命名の連結基 (`oxy`, `methylene`, `ethane-1,2-diyl`, `1,3-phenylene`, `[ethane-1,2-diylbis(oxy)]`)。
    fn mult_linker(&self, p: usize, end: usize) -> Vec<(SubstAst, usize)> {
        let mut out = self.linker_piece(p, end);
        // 二価の基を連ねた連結基 `oxymethylene`, `imino-1,4-phenylenecarbonylimino`
        let mut chains = Vec::new();
        for (first, q) in out.iter() {
            if *q >= end || !self.is_divalent_piece(first) {
                continue;
            }
            let q2 = if self.lx.byte(*q) == Some(b'-') { q + 1 } else { *q };
            for (rest, qe) in self.mult_linker(q2, end) {
                // `methyleneazanetriyl`: 鎖の最後は三価の N でもよい
                let branch = rest.prefixes.is_empty() && rest.suffixes.len() == 1 && rest.suffixes[0].mult == 3 && (self.lx.at(rest.span.start, "azanetriyl") || self.lx.at(rest.span.start, "phosphanetriyl"));
                if !branch && !self.is_divalent_piece(&rest) && !matches!(rest.parent.kind, ParentKind::LinkerChain(_)) {
                    continue;
                }
                // CAS `methylenedithio` = -S-CH2-S- (dithio は 2 つの thio): 途中の dithio は -S-S- と読まない
                let head = match &rest.parent.kind {
                    ParentKind::LinkerChain(v) => &v[0],
                    _ => &rest,
                };
                if matches!(&head.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "dithio" | "trithio" | "tetrathio")) {
                    continue;
                }
                let mut parts = vec![first.clone()];
                match rest.parent.kind {
                    ParentKind::LinkerChain(v) => parts.extend(v),
                    _ => parts.push(rest),
                }
                let span = p..qe;
                let parent = ParentAst { kind: ParentKind::LinkerChain(parts), replacements: vec![], unsat: vec![], spelling: None, span: span.clone() };
                chains.push((
                    SubstAst {
                        stereo: vec![],
                        stereo_qualifier: StereoQualifier::None,
                        word_mult: 1,
                        acid_h: 0,
                        acid_site: None,
                        charge: None,
                        prefixes: vec![],
                        front_locants: None,
                        parent,
                        suffixes: vec![],
                        span,
                    },
                    qe,
                ));
            }
        }
        out.extend(chains);
        out
    }

    /// 連結基の鎖の一片になれる二価の基か (oxy, carbonyl, methylene, phenylene, ethane-1,2-diyl, (2-hydroxytrimethylene))。
    fn is_divalent_piece(&self, s: &SubstAst) -> bool {
        if matches!(s.parent.kind, ParentKind::LinkerChain(_) | ParentKind::Multiplied { .. }) {
            return false;
        }
        match &s.parent.kind {
            // `oxy(methylphosphoryl)azanediyl`: 置換基が 1 つ付いた P は二価
            ParentKind::Group(g) if matches!(g.names[0], "phosphoryl" | "phosphorothioyl") => s.suffixes.is_empty() && s.prefixes.len() == 1 && s.prefixes[0].mult == 1,
            ParentKind::Group(g) => {
                s.suffixes.is_empty()
                    && (["oxy", "thio", "imino", "carbonyl", "sulfonyl", "sulfinyl", "methylene", "carbonothioyl", "dithio", "azo", "diazenediyl", "ethenylene", "vinylene", "ethynylene", "trimethylene", "tetramethylene", "pentamethylene", "hexamethylene", "oxalyl", "malonyl", "succinyl", "terephthaloyl", "isophthaloyl", "phthaloyl"]
                        .contains(&g.names[0])
                        || g.attach.len() == 2)
            }
            _ => {
                // `pyridin-1-ium-4,1-diyl`: 電荷の接尾語の後
                let last = match s.suffixes.as_slice() {
                    [x] => x,
                    [ch, x] if ch.def.charge != 0 && ch.def.attach_order.is_none() && ring_kind(&s.parent.kind) => x,
                    _ => return false,
                };
                (last.mult == 2 || last.mult == 3 && ring_kind(&s.parent.kind)) && last.def.attach_order.is_some()
            }
        }
    }

    /// 前にヘテロ原子のロカントのある二価の複素環 (`1,3-thiazole-4,2-diyl`)。`q` はロカントの後ろ。
    fn hetero_diyl(&self, p: usize, q: usize, lead: Option<&Vec<Locant>>, end: usize) -> Vec<(ParentAst, Vec<SuffixAst>, usize)> {
        let mut out = Vec::new();
        if !self.lx.lo(q, end).contains("-diyl") {
            return out;
        }
        for (mut par, p1, used) in self.parent_core(q, end, lead) {
            // `3,8,14-triazabicyclo[8.3.1]tetradeca-1(14),10,12-triene-3,8-diyl`
            let replaced = !par.replacements.is_empty() && matches!(par.kind, ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. } | ParentKind::Cycle(_) | ParentKind::Spiro(_));
            if used != lead.is_some() || !(replaced || matches!(par.kind, ParentKind::Hw { .. } | ParentKind::Ring(_) | ParentKind::BenzoHw { .. } | ParentKind::Fused { .. })) {
                continue;
            }
            par.span = p..p1;
            for (sufs, p2) in self.suffixes(p1, end) {
                if matches!(sufs.as_slice(), [s] if s.mult == 2 && s.locants.len() == 2 && s.def.attach_order.is_some()) {
                    out.push((par.clone(), sufs, p2));
                }
            }
        }
        out
    }

    fn linker_piece(&self, p: usize, end: usize) -> Vec<(SubstAst, usize)> {
        let mut out = Vec::new();
        let bare = |parent: ParentAst, suffixes: Vec<SuffixAst>, front: Option<Vec<Locant>>, span: Span| SubstAst {
            stereo: vec![],
            stereo_qualifier: StereoQualifier::None,
            word_mult: 1,
            acid_h: 0,
            acid_site: None,
            charge: None,
            prefixes: vec![],
            front_locants: front,
            parent,
            suffixes,
            span,
        };
        let yl = SUFFIXES.iter().find(|d| d.names == ["yl"]);
        let benzene = RINGS.iter().find(|d| d.name == "benzene");
        // (1,3-)phenylene, ethylene: 二価の基の慣用名
        let mut q = p;
        let mut locs: Vec<Locant> = vec![];
        if let Some((l, q1)) = self.lx.locant_list(p, end) {
            if self.lx.byte(q1) == Some(b'-') && l.len() == 2 {
                locs = l;
                q = q1 + 1;
            }
        }
        if let (Some(yl), Some(bz)) = (yl, benzene) {
            for (name, kind, dflt) in [("phenylene", ParentKind::Ring(bz), ["1", "4"]), ("ethylene", ParentKind::Chain(2), ["1", "2"])] {
                if !self.lx.at(q, name) || (!locs.is_empty() && name == "ethylene") {
                    continue;
                }
                let pe = q + name.len();
                let ls: Vec<Locant> = if locs.is_empty() {
                    dflt.iter().map(|t| Locant { text: t.to_string(), span: q..q, lambda: None }).collect()
                } else {
                    locs.clone()
                };
                let suf = SuffixAst { locants: ls, mult: 2, def: yl, added_h: vec![], isotope: vec![], iso_span: None, span: q..pe, name_span: q..pe };
                let par = ParentAst { kind: kind.clone(), replacements: vec![], unsat: vec![], spelling: None, span: q..pe };
                out.push((bare(par, vec![suf], None, p..pe), pe));
            }
        }
        if matches!(self.lx.byte(p), Some(b'(' | b'[' | b'{')) {
            if let Some(close) = self.lx.match_bracket(p, end) {
                let mut alts = self.subst(p + 1, close);
                // 普通の名前と同じ順に試す。乗法の母体の順位は連結基の中を見ないので、ここで並べないと
                // `(1-chloro-2-ethenylpentane-1,1-diyl)dibenzene` を 1-(chloroethenyl) と読む
                alts.sort_by_cached_key(|s| self.subst_rank(s));
                for s in alts {
                    if s.is_substituent() {
                        out.push((s, close + 1));
                    }
                }
                // `(1,3-phenylene)`
                for (s, q) in self.mult_linker(p + 1, close) {
                    if q == close {
                        out.push((s, close + 1));
                    }
                }
                // `[2,2'-bithiophene]-5,5'-diyl`: 括弧は環集合の名前だけ
                if self.lx.byte(close + 1) == Some(b'-') {
                    for (s, q) in self.simple_substituent(p, end) {
                        if q > close + 1 && s.is_substituent() && s.prefixes.is_empty() && matches!(s.parent.kind, ParentKind::Assembly { .. }) {
                            out.push((s, q));
                        }
                    }
                }
            }
        } else if locs.is_empty() {
            // `bis(1H-imidazole-5,2-diylmethylene)`, `oxy-1H-1,2,4-triazole-5,3-diyl`: 指示水素から始まる環
            if let Some((h, p2)) = self.lx.indicated_h(p, end) {
                let q = self.skip_hyphen(p2, end);
                let lead = self.lx.locant_list(q, end).filter(|(l, q1)| l.len() > 1 && self.lx.byte(*q1) == Some(b'-'));
                let found = match &lead {
                    Some((l, q1)) => self.hetero_diyl(q, q1 + 1, Some(l), end),
                    None => self.hetero_diyl(q, q, None, end),
                };
                for (par, sufs, pe) in found {
                    let mut s = bare(par, sufs, None, p..pe);
                    s.prefixes.push(PrefixAst { locants: h.clone(), mult: 1, mult_form: MultForm::None, body: PrefixBody::IndicatedH, span: p..p2 });
                    out.push((s, pe));
                }
            }
            // `oxy-1,2,5-oxadiazole-4,3-diyl`
            if let Some((l, q1)) = self.lx.locant_list(p, end).filter(|(l, q1)| l.len() > 2 && self.lx.byte(*q1) == Some(b'-')) {
                out.extend(self.hetero_diyl(p, q1 + 1, Some(&l), end).into_iter().map(|(par, sufs, pe)| (bare(par, sufs, None, p..pe), pe)));
            }
            for (s, q) in self.simple_substituent(p, end) {
                if s.is_substituent() && s.prefixes.is_empty() {
                    out.push((s, q));
                }
            }
            // `2-butyne-1,4-diyl` (CAS): 前のロカントは不飽和のもの。diyl までを 1 つの置換基として読む
            if self.lx.locant_list(p, end).is_some_and(|(l, q1)| l.len() == 1 && self.lx.byte(q1) == Some(b'-')) {
                let lo = self.lx.lo(p, end);
                for (i, _) in lo.match_indices("diyl") {
                    let cut = p + i + 4;
                    if cut >= end {
                        continue;
                    }
                    for s in self.subst(p, cut) {
                        if s.is_substituent() && s.prefixes.is_empty() {
                            out.push((s, cut));
                        }
                    }
                }
            }
        } else {
            // `oxy-1,3-thiazole-4,2-diyl`: 前のロカントは複素環のもの (diyl は自分のロカントを持つ)
            out.extend(self.hetero_diyl(p, q, Some(&locs), end).into_iter().map(|(par, sufs, pe)| (bare(par, sufs, None, p..pe), pe)));
            // `1,1'-biphenyl-4,4'-diyl`: 前のロカントは環集合のもの
            for (s, q) in self.simple_substituent(p, end) {
                if s.is_substituent() && s.prefixes.is_empty() && matches!(s.parent.kind, ParentKind::Assembly { .. }) {
                    out.push((s, q));
                }
            }
            // `1,2-ethanediyl` (CAS): 前のロカントは diyl のもの
            for (mut s, q2) in self.simple_substituent_core(q, end) {
                let diyl = s.suffixes.last().is_some_and(|x| x.def.attach_order.is_some() && x.locants.is_empty() && x.mult as usize == locs.len());
                if diyl && s.prefixes.is_empty() {
                    s.front_locants = Some(locs.clone());
                    s.span = p..q2;
                    out.push((s, q2));
                }
            }
        }
        out
    }

    /// 飽和した環の環集合の不飽和語尾 `[1,1'-bi(cyclohexane)]-1,2'-diene` (P-31.1.7) と、
    /// `2,2'-spirobi[bicyclo[2.2.1]heptan]-5-ene` (P-31.1.5.3)。
    fn assembly_enes(&self, par: &ParentAst, p: usize, end: usize) -> Vec<(ParentAst, usize)> {
        let ring = |c: &SubstAst| matches!(c.parent.kind, ParentKind::Cycle(_) | ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. }) && c.parent.unsat.is_empty();
        let sat = match &par.kind {
            ParentKind::Assembly { comp, .. } => ring(comp),
            ParentKind::SpiroRings { comps, .. } => comps.iter().all(ring),
            _ => false,
        };
        if !sat || self.lx.byte(p) != Some(b'-') {
            return vec![];
        }
        let tails = self.chain_tail(p, end).into_iter().filter(|x| !x.0.is_empty() && x.0.iter().all(|u| !u.locants.is_empty()));
        tails.map(|(unsat, q)| (ParentAst { unsat, span: par.span.start..q, ..par.clone() }, q)).collect()
    }

    /// 環集合の成分 (`bi` の後): `piperidine`, `(cyclopropane)`, `-1,3-benzoxazole`。
    fn assembly_component(&self, p: usize, end: usize) -> Vec<(SubstAst, usize, bool)> {
        let mut out = Vec::new();
        let ring = |k: &ParentKind| {
            matches!(k, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::Cycle(_) | ParentKind::BenzoHw { .. } | ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. } | ParentKind::Spiro(_))
        };
        let wrap = |parent: ParentAst, s: usize, e: usize| SubstAst {
            stereo: vec![],
            stereo_qualifier: StereoQualifier::None,
            word_mult: 1,
            acid_h: 0,
            acid_site: None,
            charge: None,
            prefixes: vec![],
            front_locants: None,
            parent,
            suffixes: vec![],
            span: s..e,
        };
        if self.lx.byte(p) == Some(b'(') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                let mut cores: Vec<(ParentAst, usize, bool)> = self.parent_core(p + 1, close, None);
                // `2,7'-bi(2-azaspiro[3.5]nonane)`: 括弧の中が環の名前のロカントで始まる
                if let Some((locs, q1)) = self.lx.locant_list(p + 1, close).filter(|(_, q1)| self.lx.byte(*q1) == Some(b'-')) {
                    cores.extend(self.parent_core(q1 + 1, close, Some(&locs)).into_iter().filter(|c| c.2).map(|c| (c.0, c.1, false)));
                }
                for (par, pe, used) in cores {
                    let full = pe == close || (pe + 1 == close && self.lx.lo_byte(pe) == Some(b'e'));
                    // `bi(1,3-dithiolylidene)`, `bi(cyclohexylidene)`: 二重結合でつないだ環集合
                    let ylidene = pe + 7 == close && self.lx.at(pe, "ylidene");
                    if (full || ylidene) && !used && ring(&par.kind) {
                        out.push((wrap(par, p + 1, close), close + 1, ylidene));
                    }
                }
            }
            return out;
        }
        let mut starts: Vec<(usize, Option<Vec<Locant>>)> = vec![(p, None)];
        if self.lx.byte(p) == Some(b'-') {
            if let Some((locs, q1)) = self.lx.locant_list(p + 1, end) {
                if self.lx.byte(q1) == Some(b'-') {
                    // `2,2'-bi-1-benzothiophene`: 名前に 1- を含む環
                    starts = vec![(q1 + 1, Some(locs)), (p + 1, None)];
                }
            }
        }
        for (q, lead) in starts {
        for (par, pe, used) in self.parent_core(q, end, lead.as_ref()) {
            if used == lead.is_some() && ring(&par.kind) {
                // `2,2'-bipyridinyl` (旧形式) は環集合の母体 bipyridine
                if self.lx.at(pe, "yl") && !self.lx.at(pe, "ylidene") && pe + 2 <= end {
                    out.push((wrap(par.clone(), q, pe), pe + 2, false));
                }
                // `[5,5'-bithiazolylidene]`, `[3,3'-biindolinylidene]`
                if self.lx.at(pe, "ylidene") && pe + 7 <= end {
                    out.push((wrap(par.clone(), q, pe), pe + 7, true));
                }
                out.push((wrap(par, q, pe), pe, false));
            }
        }
        }
        out
    }

    /// `spiro[...]` の中身を成分に分ける。区切りは `-x,y'-` (後のロカントの ' が多い)。
    ///
    /// 成分は ' の数の順、k 番目のつなぎは成分 k+1 とそれより前の成分を結ぶ。分岐した形 (P-24.7) も読む:
    /// `trispiro[[1,3,5]trithiane-2,2':4,2'':6,2'''-tris(bicyclo[2.2.1]heptane)]`,
    /// `trispiro[bis(cyclohexane)-1,2':6',1''-[1,5]dithiocane-4',2'''-indene]`。
    fn spiro_components(&self, s: usize, e: usize) -> Option<SpiroParts> {
        let primes = |l: &Locant| l.text.bytes().filter(|&c| c == b'\'').count();
        let mut cuts: Vec<(usize, usize)> = Vec::new();
        let mut links: Vec<(Locant, Locant)> = Vec::new();
        let mut depth = 0i32;
        let mut i = s;
        while i < e {
            match self.lx.byte(i) {
                Some(b'(' | b'[' | b'{') => depth += 1,
                Some(b')' | b']' | b'}') => depth -= 1,
                Some(b'-') if depth == 0 => {
                    let mut pairs = Vec::new();
                    let mut p = i + 1;
                    while let Some((locs, q)) = self.lx.locant_list(p, e) {
                        if locs.len() % 2 != 0 || locs.chunks(2).any(|l| primes(&l[1]) <= primes(&l[0])) {
                            break;
                        }
                        pairs.extend(locs.chunks(2).map(|l| (l[0].clone(), l[1].clone())));
                        if self.lx.byte(q) == Some(b':') {
                            p = q + 1;
                            continue;
                        }
                        if self.lx.byte(q) == Some(b'-') {
                            cuts.push((i, q + 1));
                            links.append(&mut pairs);
                            i = q;
                        }
                        break;
                    }
                }
                _ => {}
            }
            i += 1;
        }
        if cuts.is_empty() {
            return None;
        }
        let mut parts = Vec::new();
        let mut start = s;
        for (cs, ce) in cuts.iter().copied().chain([(e, e)]) {
            let (n, from, to) = [("bis(", 2), ("tris(", 3), ("tetrakis(", 4), ("pentakis(", 5), ("hexakis(", 6)]
                .iter()
                .find(|(w, _)| self.lx.at(start, w) && self.lx.match_bracket(start + w.len() - 1, cs) == Some(cs - 1))
                .map_or((1, start, cs), |(w, n)| (*n, start + w.len(), cs - 1));
            parts.push((n, self.spiro_comp(from, to)?));
            start = ce;
        }
        // 初めの成分が 2 つ以上なら、中央の成分がその 1 つ目のすぐ後 (' が 1 つ)
        let mut comps: Vec<SubstAst> = Vec::new();
        for (k, (n, c)) in parts.iter().enumerate() {
            match k {
                0 => comps.push(c.clone()),
                1 if parts[0].0 > 1 => {
                    if *n > 1 {
                        return None;
                    }
                    comps.push(c.clone());
                    comps.extend(vec![parts[0].1.clone(); parts[0].0 - 1]);
                }
                _ => comps.extend(vec![c.clone(); *n]),
            }
        }
        links.sort_by_key(|l| primes(&l.1));
        (links.len() + 1 == comps.len() && links.iter().enumerate().all(|(k, l)| primes(&l.1) == k + 1)).then_some((comps, links))
    }

    fn spiro_comp(&self, s: usize, e: usize) -> Option<SubstAst> {
        // 成分の陽イオン (`spiro[indole-3,3'-pyrrolidin-1-ium]`) は付けてよい
        self.subst(s, e).into_iter().find(|x| {
            x.suffixes.iter().all(|sx| sx.def.charge > 0 && sx.def.attach_order.is_none() && !sx.locants.is_empty())
                && x.front_locants.is_none()
                && x.prefixes.iter().all(|p| matches!(p.body, PrefixBody::Hydro | PrefixBody::IndicatedH | PrefixBody::Bridge(_)))
        })
    }

    /// a 接頭語の並び (`dioxa`, `thiaza`)。`elide` なら母音の前で末尾の a を落とした形も読む。
    fn a_prefix_seq(&self, p: usize, end: usize, elide: bool, lead: Option<&Vec<Locant>>) -> Vec<(Vec<Replacement>, usize)> {
        let mut out = Vec::new();
        // (置き換えの並び, 位置, 次の a 接頭語に付く途中のロカント `2-thia-3-aza` の 3)
        let mut stack: Vec<(Vec<Replacement>, usize, Option<Vec<Locant>>)> = vec![(vec![], p, None)];
        while let Some((reps, q, inline)) = stack.pop() {
            if reps.len() > 4 {
                continue;
            }
            if inline.is_none() && !reps.is_empty() && self.lx.byte(q) == Some(b'-') {
                if let Some((locs, q1)) = self.lx.locant_list(q + 1, end) {
                    if self.lx.byte(q1) == Some(b'-') {
                        stack.push((reps.clone(), q1 + 1, Some(locs)));
                    }
                }
            }
            let mut mults: Vec<(u32, usize)> = vec![(1, q)];
            mults.extend(self.lx.mults(q, BASIC_MULT));
            // tetra + aza → tetraz (倍数の a を母音の前で落とす)
            for (name, m) in BASIC_MULT {
                if name.ends_with('a') && self.lx.at(q, &name[..name.len() - 1]) {
                    let q1 = q + name.len() - 1;
                    if self.lx.lo_byte(q1).is_some_and(is_vowel) {
                        mults.push((*m, q1));
                    }
                }
            }
            for (m, q1) in mults {
                for &(ap, el) in A_PREFIXES {
                    let mut forms: Vec<usize> = vec![];
                    if self.lx.at(q1, ap) {
                        forms.push(ap.len());
                    }
                    if elide && self.lx.at(q1, &ap[..ap.len() - 1]) {
                        let nxt = self.lx.lo_byte(q1 + ap.len() - 1);
                        if nxt.is_some_and(is_vowel) {
                            forms.push(ap.len() - 1);
                        }
                    }
                    for len in forms {
                        let q2 = q1 + len;
                        if q2 >= end {
                            continue;
                        }
                        let locants = inline.clone().unwrap_or_default();
                        if !locants.is_empty() && locants.len() != m as usize {
                            continue;
                        }
                        let mut r = reps.clone();
                        r.push(Replacement { locants, mult: m, element: el, span: q..q2 });
                        out.push((r.clone(), q2));
                        stack.push((r, q2, None));
                    }
                }
            }
        }
        // ロカントを前から順に配る
        if let Some(locs) = lead {
            for (reps, _) in out.iter_mut() {
                let total: u32 = reps.iter().filter(|r| r.locants.is_empty()).map(|r| r.mult).sum();
                if total as usize != locs.len() {
                    reps.clear();
                    continue;
                }
                let mut i = 0usize;
                for r in reps.iter_mut().filter(|r| r.locants.is_empty()) {
                    r.locants = locs[i..i + r.mult as usize].to_vec();
                    i += r.mult as usize;
                }
            }
            out.retain(|(r, _)| !r.is_empty());
        }
        out
    }

    /// 鎖・単環・二環・スピロの骨格 (語幹まで)。
    fn skeleton(&self, p: usize, end: usize) -> Vec<(ParentKind, usize, Option<&'static str>)> {
        let mut out = Vec::new();
        let stems = |q: usize| -> Vec<(u32, usize, bool)> {
            chain_stems()
                .iter()
                .filter(|(s, _, _)| self.lx.at(q, s) && q + s.len() <= end)
                .map(|(s, n, legacy)| (*n, q + s.len(), *legacy))
                .collect()
        };
        let sp = |legacy: bool| if legacy { Some("eicos") } else { None };
        for (n, q, legacy) in stems(p) {
            out.push((ParentKind::Chain(n), q, sp(legacy)));
        }
        if self.lx.at(p, "cyclo") {
            for (n, q, legacy) in stems(p + 5) {
                if n >= 3 {
                    out.push((ParentKind::Cycle(n), q, sp(legacy)));
                }
            }
        }
        if self.lx.at(p, "bicyclo[") {
            if let Some((nums, q)) = self.lx.bracket_numbers(p + 7, end) {
                if nums.len() == 3 {
                    for (n, q2, legacy) in stems(q) {
                        if n == nums.iter().sum::<u32>() + 2 {
                            out.push((ParentKind::Bicyclo([nums[0], nums[1], nums[2]]), q2, sp(legacy)));
                        }
                    }
                }
            }
        }
        // `tricyclo[…]` から `triacontacyclo[…]` まで
        for (rings, w) in self.lx.mults(p, BASIC_MULT) {
            if rings >= 3 && self.lx.at(w, "cyclo[") {
                for (main, sec, n, q) in self.lx.vb_descriptor(w + 5, end, rings as usize) {
                    for (m, q2, legacy) in stems(q) {
                        if m == n {
                            out.push((ParentKind::Polycyclo { main, sec: sec.clone() }, q2, sp(legacy)));
                        }
                    }
                }
            }
        }
        for (k, w) in self.lx.mults(p, BASIC_MULT) {
            if self.lx.at(w, "spiro[") {
                for (items, n, q) in self.lx.polyspiro_descriptor(w + 5, end, k) {
                    for (m, q2, legacy) in stems(q) {
                        if m == n {
                            out.push((ParentKind::PolySpiro { items: items.clone(), k }, q2, sp(legacy)));
                        }
                    }
                }
            }
        }
        if self.lx.at(p, "spiro[") {
            if let Some((nums, q)) = self.lx.bracket_numbers(p + 5, end) {
                if nums.len() == 2 {
                    for (n, q2, legacy) in stems(q) {
                        if n == nums[0] + nums[1] + 1 {
                            out.push((ParentKind::Spiro([nums[0], nums[1]]), q2, sp(legacy)));
                        }
                    }
                }
            }
        }
        out
    }

    /// 鎖の語尾 (`an`, `-2-en`, `a-1,3-dien`, `-1-en-4-yn`, 空)。
    fn chain_tail(&self, p: usize, end: usize) -> Vec<(Vec<UnsatAst>, usize)> {
        let mut out = vec![(vec![], p)];
        if self.lx.at(p, "an") {
            out.push((vec![], p + 2));
        }
        let mut starts = vec![p];
        if self.lx.lo_byte(p) == Some(b'a') {
            starts.push(p + 1);
        }
        let mut stack: Vec<(Vec<UnsatAst>, usize)> = starts.into_iter().map(|s| (vec![], s)).collect();
        while let Some((acc, q)) = stack.pop() {
            if acc.len() >= 3 {
                continue;
            }
            let mut leads: Vec<(Vec<Locant>, usize)> = vec![(vec![], q)];
            if self.lx.byte(q) == Some(b'-') {
                if let Some((locs, q1)) = self.lx.locant_list(q + 1, end) {
                    if self.lx.byte(q1) == Some(b'-') {
                        leads.push((locs, q1 + 1));
                    }
                }
            }
            for (locs, q1) in leads {
                let mut mults: Vec<(u32, usize)> = vec![(1, q1)];
                mults.extend(self.lx.mults(q1, BASIC_MULT));
                for (m, q2) in mults {
                    for (lit, order) in [("en", 2u8), ("yn", 3u8)] {
                        if self.lx.at(q2, lit) {
                            let mut a = acc.clone();
                            a.push(UnsatAst { locants: locs.clone(), mult: m, order, span: q..q2 + 2, name_span: q1..q2 + 2 });
                            out.push((a.clone(), q2 + 2));
                            stack.push((a, q2 + 2));
                        }
                    }
                }
            }
        }
        out
    }

    // ------------------------------------------------------------------
    // 縮合命名
    // ------------------------------------------------------------------

    /// 縮合接頭語の並び (今は基本成分に直接つく一次の接頭語 1 種だけ)。
    fn fusion_prefixes(&self, p: usize, end: usize) -> Vec<(Vec<FusionPrefix>, usize)> {
        let mut out = Vec::new();
        let mut mults: Vec<(u32, usize)> = vec![(1, p)];
        mults.extend(self.lx.mults(p, BASIC_MULT));
        // `bis[1,3]dioxolo[4,5-b:4',5'-d]pyran`, `bis[1,2,4]triazolo[…]`: 番号の括弧から始まる成分の倍数
        if self.lx.at(p, "bis[") {
            mults.push((2, p + 3));
        }
        for (m, p1) in mults {
            for (comp, p2) in self.fusion_prefix_name(p1, end) {
                let benzo1 = m == 1 && matches!(&comp, FusionComp::Ring(d, _) if d.name == "benzene");
                if benzo1 && self.lx.byte(p2) == Some(b'[') && !self.fusion_base(p2, end).is_empty() {
                    // benzo[7]annulene, benzo[1,3]dioxole: 記述子なし。'*' は基本成分の最初の
                    // 炭素どうしの周辺結合 (benzo[d][1,3]dioxole)
                    let links = vec![FusionLink { locants: vec![], letters: vec!['*'], parent_locants: vec![], parent_level: 0 }];
                    out.push((vec![FusionPrefix { comp: comp.clone(), mult: m, links, parents: vec![], span: p..p2 }], p2));
                }
                // 1H-cyclopenta[8]annulene (P-25.3.8.1): 単環どうしなのでどの結合でも同じ
                if m == 1 && matches!(comp, FusionComp::Carbo(_)) && self.fusion_base(p2, end).iter().any(|b| matches!(b.0, FusionComp::Carbo(_))) {
                    let links = vec![FusionLink { locants: vec![], letters: vec!['a'], parent_locants: vec![], parent_level: 0 }];
                    out.push((vec![FusionPrefix { comp: comp.clone(), mult: m, links, parents: vec![], span: p..p2 }], p2));
                }
                if self.lx.byte(p2) != Some(b'[') {
                    // dibenzofuran = dibenzo[b,d]furan (記述子の省略は dibenzo だけ)
                    let benzo = matches!(&comp, FusionComp::Ring(d, _) if d.name == "benzene");
                    if benzo && m == 1 && self.lx.at(p2, "[") {
                        // benzo[7]annulene: 記述子なし (単環なのでどの結合でも同じ)
                        let links = vec![FusionLink { locants: vec![], letters: vec!['a'], parent_locants: vec![], parent_level: 0 }];
                        out.push((vec![FusionPrefix { comp, mult: m, links, parents: vec![], span: p..p2 }], p2));
                    } else if benzo && m == 2 {
                        let links = vec![
                            FusionLink { locants: vec![], letters: vec!['b'], parent_locants: vec![], parent_level: 0 },
                            FusionLink { locants: vec![], letters: vec!['d'], parent_locants: vec![], parent_level: 0 },
                        ];
                        out.push((vec![FusionPrefix { comp, mult: m, links, parents: vec![], span: p..p2 }], p2));
                    }
                    continue;
                }
                let Some(close) = self.lx.match_bracket(p2, end) else { continue };
                if m == 1 {
                    if let Some(mut links) = parse_parents(self.lx.raw(p2 + 1, close)) {
                        let parents = links.split_off(1);
                        out.push((vec![FusionPrefix { comp: comp.clone(), mult: 1, links, parents, span: p..close + 1 }], close + 1));
                    }
                }
                let Some(links) = parse_links(self.lx.raw(p2 + 1, close), m) else { continue };
                let pre = FusionPrefix { comp, mult: m, links, parents: vec![], span: p..close + 1 };
                // 続く接頭語 (高次の縮合では必ず続く)
                let higher = pre.links.iter().any(|l| !l.parent_locants.is_empty());
                if !higher {
                    out.push((vec![pre.clone()], close + 1));
                }
                if self.fusion_depth.get() < 4 {
                    self.fusion_depth.set(self.fusion_depth.get() + 1);
                    let rest = self.fusion_prefixes(close + 1, end);
                    self.fusion_depth.set(self.fusion_depth.get() - 1);
                    for (more, q) in rest {
                        let mut v = vec![pre.clone()];
                        v.extend(more);
                        out.push((v, q));
                    }
                }
            }
        }
        out
    }

    /// 橋の名前 (P-25.4.2)。橋の原子の並びと、名前の終わりの位置。
    fn bridge_name(&self, p: usize) -> Vec<(String, usize)> {
        // 置換の二価の接頭語 `3,4-methylenedioxy` (= methylenebis(oxy)): 環は mancude のまま ('*')
        const SUBST: &[(&str, &str)] = &[
            ("methylenedioxy", "*OCO"),
            ("ethylenedioxy", "*OCCO"),
            ("(methylenedioxy)", "*OCO"),
            ("(ethylenedioxy)", "*OCCO"),
            ("methylenebis(oxy)", "*OCO"),
            ("ethylenebis(oxy)", "*OCCO"),
            ("(methylenebis(oxy))", "*OCO"),
            ("epoxymethano", "OC"),
        ];
        const SIMPLE: &[(&str, &str)] = &[
            ("epoxy", "O"),
            ("epidioxy", "OO"),
            ("epithio", "S"),
            ("sulfano", "S"),
            ("epidithio", "SS"),
            ("disulfano", "SS"),
            ("episeleno", "Se"),
            ("selano", "Se"),
            ("epitelluro", "Te"),
            ("tellano", "Te"),
            ("epimino", "N"),
            ("azano", "N"),
            ("diazano", "NN"),
            ("diazeno", "N=N"),
            ("phosphano", "P"),
            ("silano", "Si"),
            ("germano", "Ge"),
            ("stannano", "Sn"),
            ("borano", "B"),
            ("methano", "C"),
            ("ethano", "CC"),
            ("propano", "CCC"),
            ("butano", "CCCC"),
            ("pentano", "CCCCC"),
            ("hexano", "CCCCCC"),
            ("heptano", "CCCCCCC"),
            ("octano", "CCCCCCCC"),
            ("nonano", "CCCCCCCCC"),
            ("decano", "CCCCCCCCCC"),
            ("etheno", "C=C"),
            ("prop[1]eno", "C=CC"),
            ("but[1]eno", "C=CCC"),
            ("but[2]eno", "CC=CC"),
            ("buta[1,3]dieno", "C=CC=C"),
            ("metheno", "~C"),
            ("azeno", "~N"),
            ("nitrilo", "~N"),
            ("phospheno", "~P"),
        ];
        let mut out: Vec<(String, usize)> = SUBST.iter().filter(|(w, _)| self.lx.at(p, w)).map(|(w, a)| (a.to_string(), p + w.len())).collect();
        out.extend(SIMPLE.iter().filter(|(w, _)| self.lx.at(p, w)).map(|(w, a)| (a.to_string(), p + w.len())));
        // 環の橋 `[1,2]benzeno`, `[3,4]epipyrrolo`
        if self.lx.byte(p) == Some(b'[') {
            let end = p + 1 + (p + 1..p + 8).take_while(|&i| self.lx.byte(i).is_some_and(|c| c.is_ascii_digit() || c == b',')).count();
            let at = self.lx.raw(p + 1, end);
            let two = at.split(',').filter(|x| x.parse::<usize>().is_ok()).count() == 2;
            if two && self.lx.byte(end) == Some(b']') {
                for (w, ring) in crate::lexicon::BRIDGE_RINGS {
                    let bare = w.strip_prefix("epi").unwrap_or(w);
                    for form in [w.to_string(), format!("epi{bare}"), bare.to_string()].iter().take(if *w == bare { 2 } else { 1 }) {
                        if self.lx.at(end + 1, form) {
                            out.push((format!("@{ring}@{at}"), end + 1 + form.len()));
                        }
                    }
                }
            }
        }
        if self.lx.byte(p) == Some(b'(') {
            // `(metheno)`, 複合の橋 `(epoxymethano)`, `(methanooxymetheno)`: 2 つ目からは epi を省く
            let mut open = vec![(String::new(), p + 1)];
            while let Some((a, q)) = open.pop() {
                if !a.is_empty() && self.lx.byte(q) == Some(b')') {
                    out.push((a.clone(), q + 1));
                }
                // 橋頭と二重結合を分け合うのは最後の原子だけ
                if a.contains('~') {
                    continue;
                }
                for (w, x) in SIMPLE.iter().chain(if a.is_empty() { &[][..] } else { &[("oxy", "O"), ("thio", "S"), ("imino", "N")][..] }) {
                    if self.lx.at(q, w) {
                        open.push((format!("{a}{x}"), q + w.len()));
                    }
                }
            }
        }
        out
    }

    fn fusion_prefix_name(&self, p: usize, end: usize) -> Vec<(FusionComp, usize)> {
        let mut out = Vec::new();
        let benzene = RINGS.iter().find(|r| r.name == "benzene").unwrap();
        for b in ["benzo", "benz"] {
            if self.lx.at(p, b) {
                out.push((FusionComp::Ring(benzene, vec![]), p + b.len()));
            }
        }
        for (name, n) in [("cyclopropa", 3), ("cyclobuta", 4), ("cyclopenta", 5), ("cyclohepta", 7), ("cycloocta", 8), ("cyclonona", 9), ("cyclodeca", 10), ("cycloundeca", 11), ("cyclododeca", 12), ("cyclotrideca", 13), ("cyclotetradeca", 14)] {
            if self.lx.at(p, name) {
                out.push((FusionComp::Carbo(n), p + name.len()));
            }
        }
        const IRREGULAR: &[(&str, &str)] = &[
            ("pyrido", "pyridine"),
            ("pyrimido", "pyrimidine"),
            ("thieno", "thiophene"),
            ("furo", "furan"),
            ("imidazo", "imidazole"),
            ("benzimidazo", "benzimidazole"),
            ("naphtho", "naphthalene"),
            ("naphth", "naphthalene"),
            ("anthra", "anthracene"),
            // 古い CAS の `acenaphtho[1,2-b]quinoxaline`
            ("acenaphtho", "acenaphthylene"),
            ("phenanthro", "phenanthrene"),
            ("quino", "quinoline"),
            ("isoquino", "isoquinoline"),
            ("pyrano", "pyran"),
            ("thiopyrano", "thiopyran"),
            ("selenopheno", "selenophene"),
            ("telluropheno", "tellurophene"),
            ("benzofuro", "1-benzofuran"),
            ("benzothieno", "1-benzothiophene"),
            ("benzothiolo", "1-benzothiophene"),
        ];
        // [1]benzofuro, [2]benzothieno, [1]benzothiolo
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                let d = self.lx.raw(p + 1, close);
                if d.len() == 1 && d.as_bytes()[0].is_ascii_digit() {
                    for (form, name) in [("benzofuro", "benzofuran"), ("benzothieno", "benzothiophene"), ("benzothiolo", "benzothiophene"), ("benzoselenopheno", "benzoselenophene"), ("benzoselenolo", "benzoselenophene"), ("benzotelluropheno", "benzotellurophene"), ("benzopyrano", "benzopyran"), ("benzothiopyrano", "benzothiopyran")] {
                        let full = format!("{d}-{name}");
                        if self.lx.at(close + 1, form) {
                            if let Some(def) = RINGS.iter().find(|r| r.name == full) {
                                out.push((FusionComp::Ring(def, vec![]), close + 1 + form.len()));
                            }
                        }
                    }
                }
            }
        }
        for (form, name) in IRREGULAR {
            if self.lx.at(p, form) {
                if let Some(def) = RINGS.iter().find(|r| r.name == *name) {
                    out.push((FusionComp::Ring(def, vec![]), p + form.len()));
                }
            }
        }
        for def in rings_from(self.lx.lo_byte(p)) {
            // (名前の綴りを先に調べる: ほとんどの環がここで落ちる)
            let q = p + def.stem.len();
            if !self.lx.at(p, def.stem) || self.lx.lo_byte(q) != Some(b'o') || !def.smiles.bytes().any(|c| c.is_ascii_lowercase()) || def.replace.is_some() || !def.allow_suffix {
                continue;
            }
            out.push((FusionComp::Ring(def, vec![]), q + 1));
        }
        // [1,2,4]triazolo, tetrazolo, [1,3]dioxolo
        let mut leads: Vec<(Option<Vec<Locant>>, usize)> = vec![(None, p)];
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                if let Some((locs, q)) = self.lx.locant_list(p + 1, close) {
                    if q == close {
                        leads.push((Some(locs), close + 1));
                    }
                }
            }
        }
        for (lead, q) in leads {
            // `[1,3]benzodioxolo`, `[1,3]benzothiazolo`, `[1]benzoxepino`, `[1,4]benzodioxino`
            if let Some(locs) = &lead {
                for b in ["benzo", "benz"] {
                    if !self.lx.at(q, b) {
                        continue;
                    }
                    for (reps, q1) in self.a_prefix_seq(q + b.len(), end, true, Some(locs)) {
                        for (ending, size, sat) in hw_endings(self.lx.at(q1, "cyclo")) {
                            if !sat && self.lx.at(q1, ending) && self.lx.lo_byte(q1 + ending.len()) == Some(b'o') {
                                out.push((FusionComp::BenzoHw { size, reps: reps.clone() }, q1 + ending.len() + 1));
                            }
                        }
                    }
                }
            }
            for (reps, q1) in self.a_prefix_seq(q, end, true, lead.as_ref()) {
                for (ending, size, sat) in hw_endings(self.lx.at(q1, "cyclo")) {
                    if !sat && self.lx.at(q1, ending) && self.lx.lo_byte(q1 + ending.len()) == Some(b'o') {
                        out.push((FusionComp::Hw { size, reps: reps.clone() }, q1 + ending.len() + 1));
                    }
                }
            }
        }
        out
    }

    /// 基本成分。`extra` が 0 でなければ多重母体の `difuran`, `di[7]annulene`, `bis([1,3]thiazole)`。
    fn fusion_parents(&self, p: usize, end: usize, extra: usize) -> Vec<(FusionComp, usize)> {
        if extra == 0 {
            return self.fusion_base(p, end);
        }
        let words: &[&str] = match extra {
            1 => &["di", "bis"],
            2 => &["tri", "tris"],
            3 => &["tetra", "tetrakis"],
            _ => return vec![],
        };
        let mut out = Vec::new();
        for w in words.iter().filter(|w| self.lx.at(p, w)) {
            let q = p + w.len();
            // CAS の `cyclobuta[1,2-a:3,4-a']dicyclopentene`
            for n in 5..=8 {
                let form = format!("cyclo{}en", crate::lexicon::stem(n));
                if self.lx.at(q, &form) {
                    out.push((FusionComp::Carbo(n), q + form.len()));
                }
            }
            // 括弧のない `bis[1,3]thiazole`, `bisthiazole` (CAS, ACD) も読む
            out.extend(self.fusion_base(q, end));
            if self.lx.byte(q) != Some(b'(') {
                continue;
            }
            if let Some(close) = self.lx.match_bracket(q, end) {
                for (c, q2) in self.fusion_base(q + 1, close) {
                    if q2 == close || q2 + 1 == close && self.lx.at(q2, "e") {
                        out.push((c, close + 1));
                    }
                }
            }
        }
        out
    }

    fn fusion_base(&self, p: usize, end: usize) -> Vec<(FusionComp, usize)> {
        let mut out = Vec::new();
        // `dibenzo[a,e]cyclodecene` (1993 以前) = dibenzo[a,e][10]annulene
        for n in (9..=30).filter(|_| self.lx.at(p, "cyclo")) {
            let form = format!("cyclo{}en", crate::lexicon::stem(n));
            if self.lx.at(p, &form) {
                out.push((FusionComp::Carbo(n), p + form.len()));
            }
        }
        // [7]annulene
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                if let Ok(n) = self.lx.raw(p + 1, close).parse::<u32>() {
                    if self.lx.at(close + 1, "annulen") && (5..=60).contains(&n) {
                        out.push((FusionComp::Carbo(n), close + 1 + "annulen".len()));
                    }
                }
            }
        }
        let mut leads: Vec<(Option<Vec<Locant>>, usize)> = vec![(None, p)];
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                if let Some((locs, q)) = self.lx.locant_list(p + 1, close) {
                    if q == close {
                        leads.push((Some(locs), close + 1));
                    }
                }
            }
        }
        // 基本成分 `[1,5]benzothiazepine`
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                if let Some((locs, q)) = self.lx.locant_list(p + 1, close) {
                    if q == close && self.lx.at(close + 1, "benz") {
                        for (parent, q2, consumed) in self.parent_core(close + 1, end, Some(&locs)) {
                            if let (true, ParentKind::BenzoHw { size }) = (consumed, &parent.kind) {
                                out.push((FusionComp::BenzoHw { size: *size, reps: parent.replacements.clone() }, q2));
                            }
                        }
                    }
                }
            }
        }
        // 基本成分 `[1]benzofuran`, `[1]benzothiophene`, `[1]benzothiole`
        if self.lx.byte(p) == Some(b'[') {
            if let Some(close) = self.lx.match_bracket(p, end) {
                let d = self.lx.raw(p + 1, close);
                if d.len() == 1 && d.as_bytes()[0].is_ascii_digit() {
                    for (form, name) in [("benzofuran", "benzofuran"), ("benzothiophen", "benzothiophene"), ("benzothiol", "benzothiophene"), ("benzoselenophen", "benzoselenophene"), ("benzotellurophen", "benzotellurophene"), ("benzopyran", "benzopyran"), ("benzothiopyran", "benzothiopyran")] {
                        let full = format!("{d}-{name}");
                        if self.lx.at(close + 1, form) {
                            if let Some(def) = RINGS.iter().find(|r| r.name == full) {
                                out.push((FusionComp::Ring(def, vec![]), close + 1 + form.len()));
                            }
                        }
                    }
                }
            }
        }
        for (lead, q) in leads {
            for def in rings_from(self.lx.lo_byte(q)) {
                if !self.lx.at(q, def.stem) || !def.allow_suffix || !def.smiles.bytes().any(|c| c.is_ascii_lowercase()) {
                    continue;
                }
                let pe = q + def.stem.len();
                match (def.replace, &lead) {
                    (Some((el, _)), Some(locs)) => {
                        let rep = Replacement { locants: locs.clone(), mult: locs.len() as u32, element: el, span: p..pe };
                        out.push((FusionComp::Ring(def, vec![rep]), pe));
                    }
                    (None, None) => out.push((FusionComp::Ring(def, vec![]), pe)),
                    _ => {}
                }
            }
            for (reps, q1) in self.a_prefix_seq(q, end, true, lead.as_ref()) {
                for (ending, size, sat) in hw_endings(self.lx.at(q1, "cyclo")) {
                    if !sat && self.lx.at(q1, ending) {
                        out.push((FusionComp::Hw { size, reps: reps.clone() }, q1 + ending.len()));
                    }
                }
            }
        }
        out
    }
}

/// 乗法命名の連結基の候補 (基, 次の位置)。
type Linkers = Vec<(SubstAst, usize)>;

/// スピロの成分と、隣り合う成分のスピロ原子のロカント。
type SpiroParts = (Vec<SubstAst>, Vec<(Locant, Locant)>);

/// 多重母体の記述子 `1,2-b:4,5-b'`, `1,2:4,5` (炭素環の母体): 文字のプライムが 0, 1, 2, ... と増える。
fn parse_parents(inner: &str) -> Option<Vec<FusionLink>> {
    let parts: Vec<&str> = inner.split(':').collect();
    if parts.len() < 2 || parts.len() > 4 {
        return None;
    }
    let lettered = inner.contains('-');
    let mut out = Vec::new();
    for (k, part) in parts.iter().enumerate() {
        let (locs, letters) = if lettered { part.rsplit_once('-')? } else { (*part, "a") };
        let locants: Vec<String> = locs.split(',').map(str::to_string).collect();
        if locants.len() < 2 || locants.iter().any(|l| !l.starts_with(|c: char| c.is_ascii_digit()) || l.contains('\'')) {
            return None;
        }
        // プライムは文字ごとに付く (`6,5,10-d'e'f'`)。最後だけに付けた `def'` も読む
        let body: String = letters.chars().filter(|c| *c != '\'').collect();
        let primes = "'".repeat(k);
        let each: String = body.chars().map(|c| format!("{c}{primes}")).collect();
        if lettered && letters != each && letters != format!("{body}{primes}") || body.is_empty() || !body.bytes().all(|c| c.is_ascii_lowercase()) {
            return None;
        }
        out.push(FusionLink { locants, letters: body.chars().collect(), parent_locants: vec![], parent_level: 0 });
    }
    Some(out)
}

/// 縮合記述子の中身 (`2,3-b`, `b,d`, `1,2-a:4,5-a'`) を組に分ける。
fn parse_links(inner: &str, mult: u32) -> Option<Vec<FusionLink>> {
    let mut links = Vec::new();
    // 高次の縮合 `3',2':4,5` と、CAS の `benzo[4,5]imidazo...` (相手の成分のロカントだけ)
    let nums = |t: &str| -> Option<Vec<String>> {
        let v: Vec<String> = t.split(',').map(|l| l.trim_end_matches('\'').to_string()).collect();
        (v.len() >= 2 && v.iter().all(|l| !l.is_empty() && l.chars().next().is_some_and(|c| c.is_ascii_digit()))).then_some(v)
    };
    let level = |t: &str| t.split(',').next().map_or(0, |l| l.len() - l.trim_end_matches('\'').len());
    if !inner.contains('-') {
        let parts: Vec<&str> = inner.split([':', ';']).collect();
        let m = mult as usize;
        if parts.len() == m {
            // `benzo[4,5]imidazo`, `dibenzo[4,5:6,7]cycloocta`
            if let Some(v) = parts.iter().map(|t| nums(t)).collect::<Option<Vec<_>>>() {
                let link = |(t, parent_locants): (&&str, Vec<String>)| FusionLink { locants: vec![], letters: vec![], parent_locants, parent_level: level(t) };
                return Some(parts.iter().zip(v).map(link).collect());
            }
        } else if parts.len() == 2 * m {
            // `pyrido[3',2':4,5]thieno`, `dithieno[2',3':3,4;2'',3'':6,7]cyclohepta`
            let link = |c: &[&str]| Some(FusionLink { locants: nums(c[0])?, letters: vec![], parent_locants: nums(c[1])?, parent_level: level(c[1]) });
            if let Some(v) = parts.chunks(2).map(link).collect::<Option<Vec<_>>>() {
                return Some(v);
            }
        }
    }
    for part in inner.split(':') {
        if let Some((locs, letters)) = part.rsplit_once('-') {
            let locants: Vec<String> = locs.split(',').map(|l| l.trim_end_matches('\'').to_string()).collect();
            if locants.iter().any(|l| l.is_empty()) {
                return None;
            }
            let parent_level = letters.len() - letters.trim_end_matches('\'').len();
            let letters: Vec<char> = letters.chars().filter(|c| *c != '\'').collect();
            if letters.is_empty() || !letters.iter().all(|c| c.is_ascii_lowercase()) {
                return None;
            }
            links.push(FusionLink { locants, letters, parent_locants: vec![], parent_level });
        } else {
            for l in part.split(',') {
                let parent_level = l.len() - l.trim_end_matches('\'').len();
                let letters: Vec<char> = l.chars().filter(|c| *c != '\'').collect();
                if letters.is_empty() || !letters.iter().all(|c| c.is_ascii_lowercase()) {
                    return None;
                }
                links.push(FusionLink { locants: vec![], letters, parent_locants: vec![], parent_level });
            }
        }
    }
    if links.len() == mult as usize {
        Some(links)
    } else {
        None
    }
}
