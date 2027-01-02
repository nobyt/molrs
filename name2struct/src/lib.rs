//! name2struct: IUPAC 名 → フォーマット非依存の内部表現。
//!
//! IUPAC 1993 Guide・2013 勧告 (PIN / GIN)・PubChem の書き方に対応し、
//! 名前のどの特徴がどの方言に由来するかも返す。
//!
//! ```
//! let r = name2struct::parse("propan-2-ol").unwrap();
//! assert_eq!(r.to_smiles().unwrap(), "CC(C)O");
//! assert!(r.dialects.contains(name2struct::dialect::Dialect::Iupac2013Pin));
//! ```

pub mod ast;
pub mod build;
mod alditol;
mod condensed;
mod condensed_sugar;
pub mod dehyphen;
mod detect;
mod azine;
mod boron;
mod polyacid;
mod acid_lactone;
mod aldonic;
mod cyclic;
mod fallback;
mod glycoside;
mod isotope_suffix;
mod lipid;
use fallback::*;
pub mod dialect;
pub mod lexicon;
pub mod mononuclear;
pub mod normalize;
pub mod parser;
mod acetal;
mod repair;
mod phenols;
mod repair_sugar;
mod salt_words;
mod steroid_names;
mod respell;
mod silyl;
pub mod structure;
mod unread;
pub mod writers;

pub use build::BuildError;
pub use dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
pub use structure::Structure;
pub use unread::unread_part;
pub use writers::WriteError;

/// 名前の解析結果。
#[derive(Debug, Clone)]
pub struct ParseResult {
    /// 入力そのまま。
    pub name: String,
    /// 正規化した名前 (AST の span はこの文字列のバイト位置)。
    pub normalized: String,
    pub ast: ast::NameAst,
    pub structure: Structure,
    /// 方言の特徴 (span は入力の文字位置)。
    pub features: Vec<DialectFeature>,
    /// すべての特徴と両立する方言。
    pub dialects: DialectSet,
    pub warnings: Vec<String>,
}

/// 名前を解析して内部表現を作る。
///
/// 名前全体として読めなければ、空白で区切った完結した化合物名の並び (混合物の記録
/// `Diethyl ether methanol`, `Toluene isopropyl alcohol`) として読む。
/// exo/endo/syn/anti の記述子を外した名前: `(3-exo,8-syn)-`, `exo-`, `3-endo-`
fn strip_exo_endo(name: &str) -> Option<String> {
    const WORDS: &[&str] = &["exo", "endo", "syn", "anti"];
    let lc = name.to_ascii_lowercase();
    let b = lc.as_bytes();
    let is_word = |s: &str| WORDS.contains(&s);
    // `3-exo`, `exo`, `8-syn`
    let is_item = |s: &str| {
        let s = s.trim();
        let w = s.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c == '-');
        is_word(w) && (w.len() == s.len() || s[..s.len() - w.len()].ends_with('-'))
    };
    let mut out = String::new();
    let mut i = 0;
    let mut hit = false;
    while i < name.len() {
        let lead = i == 0 || matches!(b[i - 1], b'(' | b'[' | b' ' | b'-' | b',');
        // 括弧の記述子 `(3-endo)-`, `(3-exo,8-syn)-`
        if b[i] == b'(' {
            if let Some(e) = lc[i..].find(")-") {
                let inner = &lc[i + 1..i + e];
                if !inner.is_empty() && inner.split(',').all(is_item) {
                    hit = true;
                    i += e + 2;
                    continue;
                }
            }
        }
        if lead {
            // `exo-`, `endo-` (語の先頭) と `3-exo-` の exo- の部分
            if let Some(w) = WORDS.iter().find(|w| lc[i..].starts_with(&format!("{w}-")) && lc[i + w.len() + 1..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '(' || c == '[')) {
                hit = true;
                i += w.len() + 1;
                // 位置のない `exo-norbornyl` は 2 位 (橋頭に向きはない)
                if matches!(*w, "exo" | "endo") && lc[i..].starts_with("norbornyl") && (out.is_empty() || out.ends_with([' ', '(', '['])) {
                    out.push_str("2-");
                }
                continue;
            }
            // CAS の後ろの `, endo-`, `, exo-(+-)-` (名前の最後)
            if let Some(w) = WORDS.iter().find(|w| {
                let r = &lc[i..];
                r.strip_prefix(*w).is_some_and(|r| matches!(r, "-" | "-(+-)-" | "-(+/-)-" | "-(+)-" | "-(-)-")) && out.ends_with(", ")
            }) {
                let _ = w;
                hit = true;
                out.truncate(out.len() - 2);
                break;
            }
        }
        let c = name[i..].chars().next()?;
        out.push(c);
        i += c.len_utf8();
    }
    hit.then_some(out)
}

/// 名前の後ろの化合物番号 ` (10b)`, ` (IIIg)`, ` (38)` を外した残り
fn compound_label_strip(name: &str) -> Option<&str> {
    let body = name.strip_suffix(')')?;
    let open = body.rfind(" (")?;
    let label = &body[open + 2..];
    let core = name[..open].trim_end();
    if core.is_empty() || label.is_empty() || label.len() > 6 {
        return None;
    }
    // 数字 (+ 小文字/プライム) か、ローマ数字 + 小文字
    let digits = label.bytes().take_while(|c| c.is_ascii_digit()).count();
    let rest = &label[digits..];
    let num = digits > 0 && digits <= 3 && rest.bytes().all(|c| c.is_ascii_lowercase() || c == b'\'');
    let roman_len = label.bytes().take_while(|c| matches!(c, b'I' | b'V' | b'X')).count();
    let roman = roman_len > 0 && roman_len < label.len() && label[roman_len..].bytes().all(|c| c.is_ascii_lowercase()) && label.len() - roman_len <= 2;
    (num || roman).then_some(core)
}

thread_local! {
    /// 最上位の parse の開始時刻と入れ子の深さ。読み直しの経路は互いに parse を呼ぶので、長い名前が
    /// 読めないと再解析が掛け算で増える (600 文字の核酸の名前で数分): 予算を越えたら読み直しをやめる
    static PARSE_CLOCK: std::cell::Cell<(Option<std::time::Instant>, u32)> = const { std::cell::Cell::new((None, 0)) };
}

/// 1 つの名前の読み直し全体にかける時間の上限
const PARSE_BUDGET: std::time::Duration = std::time::Duration::from_secs(4);

struct ParseClockGuard;

impl ParseClockGuard {
    fn enter() -> Self {
        PARSE_CLOCK.with(|c| {
            let (start, depth) = c.get();
            c.set((if depth == 0 { Some(std::time::Instant::now()) } else { start }, depth + 1));
        });
        ParseClockGuard
    }
}

impl Drop for ParseClockGuard {
    fn drop(&mut self) {
        PARSE_CLOCK.with(|c| {
            let (start, depth) = c.get();
            c.set((if depth <= 1 { None } else { start }, depth.saturating_sub(1)));
        });
    }
}

fn over_budget() -> bool {
    PARSE_CLOCK.with(|c| c.get().0.is_some_and(|t| t.elapsed() > PARSE_BUDGET))
}

/// これより深い括弧の名前は読まない (PubChem の構造の名前で 105 段まである)
const MAX_NESTING: usize = 160;
/// 区切り (ハイフン・数字・括弧・空白) なしに続く文字の上限。実際の名前では 100 文字に届かず、
/// `methyl` を 400 回並べただけの文字列は候補の組で数 GB を使う
const MAX_LETTER_RUN: usize = 300;
/// 深い・長い名前を読むスレッドのスタック (使った分だけ実メモリになる)
const DEEP_STACK: usize = 64 << 20;

/// 括弧の入れ子の深さ
fn nesting(name: &str) -> usize {
    let (mut d, mut m) = (0usize, 0usize);
    for c in name.bytes() {
        match c {
            b'(' | b'[' | b'{' => {
                d += 1;
                m = m.max(d);
            }
            b')' | b']' | b'}' => d = d.saturating_sub(1),
            _ => {}
        }
    }
    m
}

pub fn parse(name: &str) -> Result<ParseResult, BuildError> {
    // 特殊なハイフンや空白 (`1‐methyl`, 改行しない空白): 正規化より前に元の名前を見る処理にも同じ文字で渡す
    if let Some(plain) = plain_marks(name) {
        let mut r = parse(&plain)?;
        retarget_result(&mut r, name);
        return Ok(r);
    }
    let deep = nesting(name);
    if deep > MAX_NESTING {
        return Err(BuildError::Unsupported("brackets nested too deeply".into()));
    }
    if name.split(|c: char| !c.is_alphabetic()).any(|w| w.len() > MAX_LETTER_RUN) {
        return Err(BuildError::Unsupported("word too long".into()));
    }
    // 再帰下降なので、深い・長い名前は呼び出し側のスタックの大きさによらず大きいスタックで読む。
    // (入れ子の parse はスレッドローカルの状態を使うので移さない)
    let outer = PARSE_CLOCK.with(|c| c.get().1 == 0);
    if outer && (deep > 8 || name.len() > 200) {
        let run = || {
            parser::allow_deep();
            fallback::ionize_alkali_salt(name, parse_here(name))
        };
        let done = std::thread::scope(|s| std::thread::Builder::new().stack_size(DEEP_STACK).spawn_scoped(s, run).ok().map(|h| h.join()));
        match done {
            Some(Ok(r)) => return r,
            Some(Err(e)) => std::panic::resume_unwind(e),
            // スレッドを作れない環境では浅い上限のまま読む
            None => {}
        }
    }
    let r = fallback::ionize_alkali_salt(name, parse_here(name));
    // 位置つきの語が並ぶフラボノイド (`quercetin 3-glucuronide-7-sulfate`)
    if r.is_err() {
        if let Some(mut e) = [phenols::located_tail(name), phenols::c_glycosyls(name)].into_iter().flatten().find_map(|t| parse_here(&t).ok()).filter(|e| e.structure.components.len() == 1) {
            retarget_result(&mut e, name);
            return Ok(e);
        }
    }
    if let Some(t) = r.as_ref().ok().and_then(|r| phenols::sulfate_ester(name, r)) {
        if let Ok(mut e) = parse_here(&t) {
            if e.structure.components.len() == 1 {
                retarget_result(&mut e, name);
                return Ok(e);
            }
        }
    }
    // `testosterone sulfate triethylamine salt`: 硫酸エステルとアミンの 2 成分。遊離の硫酸には分けない
    if let Some((base, amine)) = phenols::sulfate_amine_salt(name) {
        let salt = parse(base).ok().filter(|b| b.structure.components.len() == 1).and_then(|mut e| {
            e.structure.components.extend(parse(amine).ok()?.structure.components);
            Some(e)
        });
        return match salt {
            Some(mut e) => {
                retarget_result(&mut e, name);
                Ok(e)
            }
            None => Err(BuildError::Syntax("the sulfate ester would be read as free sulfuric acid".into())),
        };
    }
    if r.as_ref().is_ok_and(|r| phenols::stray_ether(name, r)) {
        return Err(BuildError::Syntax("the methyl ether would be read as a separate molecule".into()));
    }
    // `quinovic acid 3-O-alpha-L-rhamnopyranoside`: 配糖体を別々の分子に分けない
    if r.as_ref().is_ok_and(|r| !repair_sugar::one_glycoside(name, r)) {
        // 母体の系統名を使って書き直せば読めるもの
        if let Some(mut e) = repair_sugar::saponin(name).and_then(|t| parse_here(&t).ok()).filter(|e| e.structure.components.len() == 1) {
            retarget_result(&mut e, name);
            return Ok(e);
        }
        return Err(BuildError::Syntax("the glycoside would be read as separate molecules".into()));
    }
    r
}

/// ハイフン・空白・プライムの異体字を ASCII にした名前 (変わらなければ None)。
fn plain_marks(name: &str) -> Option<String> {
    if name.is_ascii() {
        return None;
    }
    let t: String = name
        .chars()
        .map(|c| match c {
            '\u{2010}'..='\u{2014}' | '\u{2212}' | '\u{FE63}' | '\u{FF0D}' => '-',
            '\u{00A0}' | '\u{2002}'..='\u{200A}' | '\u{202F}' | '\u{3000}' => ' ',
            '\u{2032}' | '\u{2018}' | '\u{2019}' | '\u{00B4}' => '\'',
            _ => c,
        })
        .collect();
    (t != name).then_some(t)
}

thread_local! {
    /// 綴りを直した名前を読んでいる間 (直した名前をさらに直さない)
    static IN_REPAIR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn parse_here(name: &str) -> Result<ParseResult, BuildError> {
    let _clock = ParseClockGuard::enter();
    if over_budget() {
        return Err(BuildError::Unsupported("parse time budget exceeded".into()));
    }
    match phenols::reading(name) {
        phenols::Reading::AsIs => {}
        phenols::Reading::Respelled(t) => {
            // 書き直しは 1 回だけ
            if !matches!(phenols::reading(&t), phenols::Reading::Respelled(_)) {
                let mut r = parse_here(&t)?;
                retarget_result(&mut r, name);
                return Ok(r);
            }
        }
        phenols::Reading::Unplaced => return Err(BuildError::Syntax("the position of the substituent is not given".into())),
    }
    // CAS の版の注記 `... ester (9CI)`, `(6CI,7CI,8CI,9CI)` は読み捨てる (後の読み直しも元の名前を見るので先に外す)
    if let Some(core) = ci_tag_strip(name) {
        let mut r = parse(core)?;
        retarget_result(&mut r, name);
        return Ok(r);
    }
    // ACD/Name の注記が塩の前にある `... (non-preferred name) formate`
    if let Some((a, b)) = name.split_once(" (non-preferred name) ") {
        let mut r = parse(&format!("{a} {b}"))?;
        retarget_result(&mut r, name);
        return Ok(r);
    }
    // 末尾の `, trans` / `, cis` (NIST): 前に置いた立体の接頭語として読む
    if let Some(t) = trailing_cis_trans(name) {
        let mut r = parse(&t)?;
        retarget_result(&mut r, name);
        return Ok(r);
    }
    // 試薬の純度 `..., 98%`, `... 99.999%`, `..., >=95%` も読み捨てる
    if let Some(core) = purity_strip(name) {
        let mut r = parse(core)?;
        retarget_result(&mut r, name);
        return Ok(r);
    }
    // `… (mixture of diastereomers)`: 立体の注記は読み捨てる
    if let Some(core) = salt_words::mixture_note(name) {
        // (`tert-butylN-(…)carbamate,Mixtureofdiastereomers`: 空白が抜けた登録名)
        let mut r = parse(&core.replace("ylN-", "yl N-"))?;
        retarget_result(&mut r, name);
        r.warnings.push("ignored a note about a mixture of isomers".into());
        return Ok(r);
    }
    if let Some(mut r) = salt_words::nucleotide(name).and_then(|t| parse(&t).ok()) {
        retarget_result(&mut r, name);
        return Ok(r);
    }
    if let Some(r) = salt_words::parse_mixt(name) {
        return Ok(r);
    }
    if fallback::chalcogen_swapped_acid(name) {
        return Err(BuildError::Unsupported("seleno/telluro amino acid without a position".into()));
    }
    if let Some(r) = azine::parse_azine(name).or_else(|| polyacid::parse_two_group_amide(name)).or_else(|| polyacid::parse_hydrazide(name, true)).or_else(|| polyacid::parse_half(name, true)) {
        return Ok(r);
    }
    if let Some(r) = boron::parse_boron(name) {
        return Ok(r);
    }
    if let Some(r) = cyclic::parse_cyclic(name) {
        return Ok(r);
    }
    if let Some(r) = fallback::parse_oxide_acid_salt(name) {
        return Ok(r);
    }
    if let Some(r) = parse_mononuclear(name, true) {
        return Ok(r);
    }
    if let Some(r) = fallback::parse_cas_hydroxy_ester(name) {
        return Ok(r);
    }
    if let Some(r) = fallback::parse_ligand_components(name) {
        return Ok(r);
    }
    if let Some(r) = parse_cas_ratio_ester(name) {
        return Ok(r);
    }
    if let Some(r) = parse_cyclic_peptide(name) {
        return Ok(r);
    }
    if let Some(r) = lipid::parse_lipid(name).or_else(|| silyl::parse_silylated(name, false)) {
        return Ok(r);
    }
    if let Some(r) = condensed::parse_condensed(name).or_else(|| condensed_sugar::parse_condensed_sugar(name)).or_else(|| aldonic::parse_aldonic(name)).or_else(|| alditol::parse_alditol(name)).or_else(|| alditol::parse_anhydro_sugar(name)) {
        return Ok(r);
    }
    let (first, cut) = parser::watch_cut(|| parse_single(name));
    let err = match first {
        // `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester`: 先頭の R/S が酸の側に立体中心を見つけられなければ、
        // エステル全体の前に置いて読み直す
        Ok(r) if (name.starts_with("(S)-") || name.starts_with("(R)-")) && name.to_ascii_lowercase().contains(" ester") && unresolved_rs(&r) => {
            normalize::LEAD_STEREO_FRONT.with(|c| c.set(true));
            let r2 = parse_single(name);
            normalize::LEAD_STEREO_FRONT.with(|c| c.set(false));
            return Ok(match r2 {
                Ok(r2) if !unresolved_rs(&r2) => r2,
                _ => r,
            });
        }
        // `(S)-benzothiazol-2-ylmethyl 2-(arylsulfonamido)propanoate`: 先頭の番号なしの記述子に合う中心がアルコールの
        // 側になければ、酸の側のもの
        Ok(r) if fallback::any_unresolved(&r) && fallback::lead_stereo_on_acid(name).is_some() => {
            let moved = fallback::lead_stereo_on_acid(name).unwrap_or_default();
            return Ok(match parse_single(&moved) {
                Ok(mut r2) if !fallback::any_unresolved(&r2) => {
                    retarget_result(&mut r2, name);
                    r2
                }
                _ => r,
            });
        }
        Ok(mut r) => {
            if name.to_ascii_lowercase().contains(" sulfoxide") {
                fallback::sulfoxide_centre(&mut r);
            }
            return Ok(r);
        }
        Err(e) => e,
    };
    // 糖の綴りの癖は、候補を広げて読み直す (遅い) 前に直して 1 回だけ読む
    if !IN_REPAIR.with(|c| c.get()) {
        for t in repair_sugar::candidates(name) {
            if let Some(mut r) = parse_single(&t).ok().filter(|r| repair_sugar::one_compound(name, r)) {
                retarget_result(&mut r, name);
                r.warnings.push("repaired the spelling".into());
                return Ok(r);
            }
        }
    }
    if cut {
        // 括弧の中を、単独で組み立てられる読みだけに絞る (候補を増やすより速く、深い入れ子でも正しい読みが残る)
        if let Ok(r) = parser::buildable_inner(1, || parse_single(name)) {
            return Ok(r);
        }
        if over_budget() {
            return Err(err);
        }
        if let Ok(r) = parser::wide(3, || parse_single(name)) {
            return Ok(r);
        }
        if over_budget() {
            return Err(err);
        }
        // (括弧の中だけを広げる。語全体の候補は増やさない)
        if let Ok(r) = parser::wide_inner(9, || parse_single(name)) {
            return Ok(r);
        }
        if over_budget() {
            return Err(err);
        }
        if let Ok(r) = parser::buildable_inner(3, || parse_single(name)) {
            return Ok(r);
        }
    }
    if over_budget() {
        return Err(err);
    }
    // `...-benzenesulfonamide (10b)`, `...oxazol-5(4H)-one (IIIg)`: 論文の化合物番号の後置は読み捨てる
    if let Some(core) = compound_label_strip(name) {
        if let Ok(mut r) = parse(core) {
            retarget_result(&mut r, name);
            r.warnings.push("ignored a trailing compound label".into());
            return Ok(r);
        }
    }
    // PubChem の登録名の 78 文字目の折り返しの空白 `...ylidene)a zamethyl]...`, `...)carboxa mide`,
    // `...methyl]pi perazinyl ketone`: 外して読み直す
    if let Some(joined) = wrapped_at_78(name) {
        if let Ok(mut r) = parse(&joined) {
            retarget_result(&mut r, name);
            r.warnings.push("joined a line-wrap space at column 78".into());
            return Ok(r);
        }
    }
    // ChEBI の電荷付きの名前 `adipate(2-)`, `L-ornithinium(2+)`: 後ろの電荷を外して読み、全体の電荷が
    // 書いたものと同じときだけ受ける
    // (`arsenic(3+); cerium(3+)` の電荷は最後の成分だけのもの)
    if let Some((core, q)) = trailing_charge(name).filter(|x| !x.0.contains(';')) {
        if let Ok(mut r) = parse(core) {
            let net: i32 = r.structure.components.iter().map(|c| c.charge() * c.count as i32).sum();
            if net == q {
                retarget_result(&mut r, name);
                return Ok(r);
            }
        }
    }
    // CAS `Benzoic acid, 2-bromo-, ion(1-)`: 中性の名前を読んで、酸性の強い H から外す
    if let Some((core, k)) = cas_ion_suffix(name) {
        if let Ok(mut r) = parse(core) {
            // (`Carbonodithioic acid, O-(3-methylbutyl) ester, ion(1-)`: 母体がもう陰イオンならそのまま)
            if r.structure.components.len() == 1 && (r.structure.components[0].charge() == -(k as i32) || deprotonate(&mut r.structure.components[0], k, true)) {
                retarget_result(&mut r, name);
                return Ok(r);
            }
        }
    }
    // CAS `Arsonic acid, (4-methylphenyl)-, monosodium salt`: 中性の名前を読んで k 個の H を金属に置き換える
    if let Some((core, k, metal)) = cas_metal_salt_suffix(name) {
        if let Ok(mut r) = parse(core) {
            if r.structure.components.len() == 1 && deprotonate(&mut r.structure.components[0], k, false) {
                retarget_result(&mut r, name);
                let mut mc = metal_cation(metal, k);
                let sp = trim_byte_span(name, core.len()..name.len());
                if sp.start < sp.end {
                    mc.annotations.push(structure::SpanAnnotation {
                        span: sp,
                        kind: structure::AnnotationKind::Component,
                        atoms: vec![0],
                        bonds: vec![],
                    });
                }
                r.structure.components.push(mc);
                return Ok(r);
            }
        }
    }
    // CAS `..., inner salt`: 陽イオンの母体なら酸の H を 1 つ外し、中性ならアミンに移す (双性イオン)
    if let Some(core) = name.strip_suffix(", inner salt") {
        if let Ok(mut r) = parse(core) {
            if r.structure.components.len() == 1 {
                let c = &mut r.structure.components[0];
                let ok = match c.charge() {
                    1 => deprotonate(c, 1, false),
                    0 => {
                        let mut c2 = c.clone();
                        let done = protonate_amine(&mut c2) && deprotonate(&mut c2, 1, false);
                        if done {
                            *c = c2;
                        }
                        done
                    }
                    _ => false,
                };
                if ok {
                    retarget_result(&mut r, name);
                    return Ok(r);
                }
            }
        }
    }
    // `trans 4-Isobutoxycyclohexanamine`: 頭の cis/trans の後の空白をハイフンに
    for w in ["cis ", "trans ", "Cis ", "Trans ", "CIS ", "TRANS "] {
        if let Some(rest) = name.strip_prefix(w) {
            if rest.starts_with(|c: char| c.is_ascii_digit()) {
                if let Ok(mut r) = parse(&format!("{}-{rest}", w.trim_end())) {
                    retarget_result(&mut r, name);
                    return Ok(r);
                }
            }
        }
    }
    // `(3-endo)-3-methoxy-8-azabicyclo[3.2.1]octane`, `exo-2-norbornanol`: 橋かけ環の exo/endo/syn/anti は
    // 立体を決めないで読む
    if let Some(core) = strip_exo_endo(name) {
        if let Ok(mut r) = parse(&core) {
            retarget_result(&mut r, name);
            r.warnings.push("exo/endo/syn/anti descriptors not applied".into());
            return Ok(r);
        }
    }
    // (`-diyl` や縮合の `furo[2,3-d]` を含むだけの長い名前では読み直さない)
    let deuterium = name.match_indices("-d").any(|(i, _)| {
        let rest = &name[i + 2..];
        let fusion = rest.starts_with([']', ':', ',', '\''])
            && name[..i].rfind('[').is_some_and(|o| name[o + 1..i].chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '\'' | ':' | '-') || c.is_ascii_lowercase()));
        !fusion && !rest.starts_with(|c: char| c.is_ascii_alphabetic())
    });
    if let Some(r) = isotope_suffix::parse_isotope_suffix(name) {
        return Ok(r);
    }
    // `3-Bromo-6-fluoro-2-methoxypyridine-4,5-d2`: 重水素の記述子を母体の直前に置き直して読む
    // (`7-Bromo-1,2,3,4-tetrahydroisoquinoline-1,1,3,3,4,4-d6`: 読めない名前も)
    if (matches!(err, BuildError::Locant(_) | BuildError::Syntax(_)) || matches!(&err, BuildError::Valence(m) if m == "no hydrogen for isotope")) && deuterium {
        normalize::DEUT_SHIFT_BARE.with(|c| c.set(matches!(err, BuildError::Valence(_))));
        for shift in 1..40 {
            normalize::DEUT_SHIFT.with(|c| c.set(shift));
            let r = parse_single(name);
            let out = normalize::DEUT_SHIFT.with(|c| c.replace(0)) == usize::MAX;
            if let Ok(r) = r {
                normalize::DEUT_SHIFT_BARE.with(|c| c.set(false));
                return Ok(r);
            }
            if out {
                break;
            }
        }
        normalize::DEUT_SHIFT_BARE.with(|c| c.set(false));
    }
    // `(Z)-N'-(p-tolyl)thiazole-2-carbohydrazonoyl cyanide`: hydrazonoyl の末端の N を N' と書いたもの
    // (`=N-` には置換できないので N' は末端の N のこと)
    if matches!(&err, BuildError::Locant(m) if m.contains("no position N'")) && name.contains("hydrazonoyl") && !name.contains("N-") {
        if let Ok(mut r) = parse_single(&name.replace("N'-", "N-")) {
            retarget_result(&mut r, name);
            r.warnings.push("read N' of a hydrazonoyl group as its terminal N".into());
            return Ok(r);
        }
    }
    // `trans-[2-(4-chloro-2-nitroanilino)-2-oxoethyl] (1S,2S)-2-methylcyclopropane-1-carboxylate`: エステルの
    // アルキルの括弧の前の cis/trans (後ろの (R,S) と同じ環の相対配置) は読み捨てる
    for p in ["cis-", "trans-", "Cis-", "Trans-"] {
        if let Some(rest) = name.strip_prefix(p).filter(|r| r.starts_with(['[', '(']) && r.contains(") ") || r.contains("] ")) {
            if let Ok(mut r) = parse_single(rest) {
                retarget_result(&mut r, name);
                r.warnings.push(format!("ignored the leading '{p}' before an ester group"));
                return Ok(r);
            }
        }
    }
    if let Some(r) = parse_inner_salt(name) {
        return Ok(r);
    }
    if let Some(r) = glycoside::parse_glycoside(name).or_else(|| boron::parse_boron_late(name)).or_else(|| polyacid::parse_polyacid(name).or_else(|| polyacid::parse_half(name, false)).or_else(|| polyacid::parse_alcohol_ester(name))) {
        return Ok(r);
    }
    if let Some(r) = silyl::parse_silylated(name, true).or_else(|| acetal::parse_acetal(name)) {
        return Ok(r);
    }
    if let Some(mut r) = repair::hetero_steroid(name) {
        retarget_result(&mut r, name);
        return Ok(r);
    }
    // 書き方の決まった癖を直して読み直す
    if !IN_REPAIR.with(|c| c.get()) {
        let sugar = repair_sugar::candidates(name);
        let n_sugar = sugar.len();
        for (i, t) in sugar.into_iter().chain(repair::candidates(name)).enumerate() {
            IN_REPAIR.with(|c| c.set(true));
            let r = parse_here(&t);
            IN_REPAIR.with(|c| c.set(false));
            if let Some(mut r) = r.ok().filter(|r| i >= n_sugar || repair_sugar::one_compound(name, r)) {
                retarget_result(&mut r, name);
                r.warnings.push("repaired the spelling".into());
                return Ok(r);
            }
            if over_budget() {
                break;
            }
        }
    }
    // 語の中に入った空白 (`cyclohexane carboxylic acid`, `hydrazine carboxylate`, `9,10-dihydro anthracene`):
    // 空白を 1 つ詰めて読めればそれ
    if let Some(r) = parse_mixture(name).or_else(|| parse_mononuclear(name, false)) {
        return Ok(r);
    }
    parse_joined(name)
        .or_else(|| parse_split_class(name))
        .or_else(|| parse_unbracketed_mult(name))
        .or_else(|| parse_ester_with(name))
        .or_else(|| parse_radical(name))
        .or_else(|| parse_cas_locant_ester(name))
        .or_else(|| parse_cas_bare_ester(name))
        .or_else(|| parse_dehyphenated(name))
        .or_else(|| parse_respelled(name))
        .or_else(|| salt_words::parse_salt_words(name))
        .or_else(|| salt_words::parse_ester_salt(name))
        .or_else(|| acid_lactone::parse_acid_lactone(name))
        .or_else(|| {
            let mut r = salt_words::tropanol_ester(name).and_then(|t| parse(&t).ok())?;
            retarget_result(&mut r, name);
            Some(r)
        })
        .ok_or(err)
}

/// 最後の書き直し (大文字、余分なハイフン、合わない括弧など) で読む
fn parse_respelled(name: &str) -> Option<ParseResult> {
    if IN_REPAIR.with(|c| c.get()) {
        return None;
    }
    for t in respell::candidates(name) {
        if over_budget() {
            return None;
        }
        IN_REPAIR.with(|c| c.set(true));
        let r = parse_here(&t);
        IN_REPAIR.with(|c| c.set(false));
        if let Ok(mut r) = r {
            retarget_result(&mut r, name);
            r.warnings.push(format!("read as `{t}`"));
            return Some(r);
        }
    }
    None
}

/// `[3,4-b]` のように両側に位置のある縮合があるか (`2-methylbenzo[h]isoquinoline` の 2 は規則の番号のまま)
fn has_located_fusion(body: &str) -> bool {
    body.split('[').skip(1).filter_map(|p| p.split(']').next()).any(|p| {
        p.split_once('-').is_some_and(|(l, r)| {
            l.starts_with(|c: char| c.is_ascii_digit()) && !r.is_empty() && r.chars().all(|c| c.is_ascii_lowercase())
        })
    })
}

/// 角括弧の外にロカントがあるか (`Indeno[1,2-c]thiophene` のような環だけの名前にはない)
fn has_outer_locant(body: &str) -> bool {
    let mut depth = 0;
    body.chars().any(|c| {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            _ => {}
        }
        depth == 0 && c.is_ascii_digit()
    })
}

fn parse_single(name: &str) -> Result<ParseResult, BuildError> {
    if over_budget() {
        return Err(BuildError::Unsupported("parse time budget exceeded".into()));
    }
    let n = normalize::normalize(name);
    if n.text.is_empty() {
        return Err(BuildError::Syntax("empty name".into()));
    }
    // 写像で ASCII にならない文字は読めない (parser はバイト位置で切るので先に断る)
    if let Some(c) = n.text.chars().find(|c| !c.is_ascii()) {
        return Err(BuildError::Syntax(format!("unsupported character '{c}'")));
    }
    // 末尾の成分比 `sulfate (2:1)`, `ethanedioate (1:3)`, `(1:1:1)`: 外して組み立て、成分の数が
    // 比の項数と同じなら各成分の個数にする
    let (body, mut ratio) = split_ratio(&n.text);
    // `Octanamide, N-hydroxy-, potassium salt`, `N-acetylmethionine magnesium salt (2:1)`:
    // 金属の塩は、中性の化合物から最も酸性の H を除いた陰イオンと金属イオン
    let (body, metal_salt) = split_metal_salt(body);
    let p = parser::Parser::new(body);
    let parsed = p.parse();
    build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
    build::IMPLIED_CH.with(|c| c.set(false));
    build::fusion::SYSTEMS.with(|c| c.borrow_mut().clear());
    let mut built = match build::build(&parsed) {
        Ok(b) => b,
        // PubChem の縮合環の番号が規則の番号と違う (`2,3a-dihydro-1H-pyrrolo[2,3-b]indole` の 8b): ロカントが
        // 見つからなければ、配向規則を満たす他の番号付けを順に試す
        // (`[1,3]thiazolo[3,2-a]benzimidazol-1-one` (Lexichem): 規則の番号では 1 が S で、接尾語の価がない)
        Err(e @ (BuildError::Locant(_) | BuildError::Valence(_)))
            if body.contains('[')
                && matches!(&e, BuildError::Locant(m) if m.starts_with("no position"))
                    | matches!(&e, BuildError::Valence(m) if m.starts_with("no valence for suffix at")
                        // (括弧の付加水素 `1(10H)-one` は Lexichem の書き方でない: 誤った名前を別の番号で読まない)
                        && !body.contains("H)"))
                    // (`1-(ethylsulfonylmethyl)-1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole`: hydro も置換基も規則の番号の S1)
                    | (matches!(&e, BuildError::Valence(m) if m.starts_with("no free valence on") || m.starts_with("no position for substituent"))
                        && build::HYDRO_ON_DIVALENT.with(|c| c.get()))
                    // (`4-methyl-4H-pyrrolo[1,2-a]indole`, `4-ethylimidazo[1,2-a]benzimidazole`: 規則の番号では 4 が縮合の N)
                    | (matches!(&e, BuildError::Valence(m) if m.starts_with("no free valence on") || m.starts_with("no position for su")) && has_located_fusion(body) && !["-g]purin", "-f]purin", "]pyrrolizin"].iter().any(|x| body.contains(x)))
                    // (`8-oxo-8H-benzo[c]indolo[3,2,1-ij][1,5]naphthyridine`: 指示水素の位置が規則の番号では縮合の N)
                    | matches!(&e, BuildError::Valence(m) if m.strip_prefix("no free valence on ").and_then(|m| m.strip_suffix(" for substituent"))
                        .is_some_and(|l| body.contains(&format!("{l}-oxo-{l}H-")))) =>
        {
            // (上の 2 つの条件で前から読んでいた名前は、規則に近い順のまま)
            let fusion_carbon_first = matches!(&e, BuildError::Valence(m) if m.starts_with("no free valence on") || m.starts_with("no position for su"))
                && !build::HYDRO_ON_DIVALENT.with(|c| c.get())
                && !matches!(&e, BuildError::Valence(m) if m.strip_prefix("no free valence on ").and_then(|m| m.strip_suffix(" for substituent")).is_some_and(|l| body.contains(&format!("{l}-oxo-{l}H-"))));
            let clash = match &e {
                BuildError::Valence(m) => m.strip_prefix("no free valence on ").and_then(|m| m.split(' ').next()).unwrap_or("").to_string(),
                _ => String::new(),
            };
            build::fusion::CLASH.with(|c| c.replace(clash));
            let mut res = Err(e);
            // 水素や置換基が合わないだけのときは、縮合炭素の番号が低い順に試す
            let ks: Vec<usize> = if fusion_carbon_first {
                (0..5).map(|k| k + build::fusion::FUSION_CARBON_FIRST).collect()
            } else {
                (1..6).chain((0..4).map(|k| k + build::fusion::CAS_ORIENTATION)).collect()
            };
            let mut on_divalent = None;
            for k in ks {
                if res.is_ok() {
                    break;
                }
                build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
                build::fusion::ALT_NUMBERING.with(|c| c.set(k));
                let r = build::build(&parsed);
                build::fusion::ALT_NUMBERING.with(|c| c.set(0));
                if let Ok(b) = r {
                    // 水素が O/S に当たる読みは、ほかになければ
                    if build::HYDRO_ON_DIVALENT.with(|c| c.get()) {
                        on_divalent = on_divalent.or(Some(b));
                    } else {
                        res = Ok(b);
                    }
                }
            }
            // 縮合環系が 2 つ以上あるとき: 1 つだけを別の番号付けで読む
            let systems = build::fusion::SYSTEMS.with(|c| c.borrow().clone());
            if res.is_err() && on_divalent.is_none() && (2..=6).contains(&systems.len()) {
                'systems: for only in systems {
                    for k in 1..6 {
                        if over_budget() {
                            break 'systems;
                        }
                        build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
                        build::fusion::ALT_ONLY.with(|c| c.set(Some(only)));
                        build::fusion::ALT_NUMBERING.with(|c| c.set(k));
                        let r = build::build(&parsed);
                        build::fusion::ALT_NUMBERING.with(|c| c.set(0));
                        build::fusion::ALT_ONLY.with(|c| c.set(None));
                        if let (Ok(b), false) = (r, build::HYDRO_ON_DIVALENT.with(|c| c.get())) {
                            res = Ok(b);
                            break 'systems;
                        }
                    }
                }
            }
            build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
            match (res, on_divalent) {
                (Err(_), Some(b)) => b,
                (r, _) => r?,
            }
        }
        // `1-sulfonylheptane`, `1,5-disulfonylnaphthalene`: 末端の sulfonyl を =S(=O)=O として読み直す
        Err(BuildError::Semantic(m)) if ["sulfonyl", "sulfinyl", "carbonyl"].iter().any(|x| m == format!("bare linker {x} as a terminal prefix")) => {
            build::BARE_LINKER_YLIDENE.with(|c| c.set(true));
            let r = build::build(&parsed);
            build::BARE_LINKER_YLIDENE.with(|c| c.set(false));
            r.map_err(|_| BuildError::Semantic(m))?
        }
        Err(e) => return Err(e),
    };
    let implied = build::IMPLIED_CH.with(|c| c.get());
    // `1-oxo-[1,3]thiazolo[3,2-a]benzimidazol-2-ylidene` (Lexichem): 規則の番号では 1 が環の S で、λ なしの
    // S=O になる。そうなるなら他の番号付けを試し、S=O のない読みがあればそれを使う
    // (hydro のある `1-oxo-2,3-dihydrothieno[3,2-b]pyridine` は Lexichem でも S-オキシド)
    let lo_body = body.to_ascii_lowercase();
    // `6-nitro-1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole` (Lexichem): 規則の番号では hydro の 1 が環の S。
    // 他の番号付けで hydro が O/S に当たらない読みがあればそれを使う
    if body.contains('[') && !lo_body.contains("lambda") && build::HYDRO_ON_DIVALENT.with(|c| c.get()) {
        for k in 1..6 {
            build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
            build::fusion::ALT_NUMBERING.with(|c| c.set(k));
            let r = build::build(&parsed);
            build::fusion::ALT_NUMBERING.with(|c| c.set(0));
            match r {
                Ok(b) if !build::HYDRO_ON_DIVALENT.with(|c| c.get()) => {
                    built = b;
                    break;
                }
                Err(BuildError::Locant(x)) if x.starts_with("no alternative") => break,
                _ => {}
            }
        }
        build::HYDRO_ON_DIVALENT.with(|c| c.set(false));
    }
    if body.contains('[') && !["lambda", "oxide", "hydro"].iter().any(|w| lo_body.contains(w)) && ring_sulfoxide(&built.structure) {
        for k in 1..6 {
            build::IMPLIED_CH.with(|c| c.set(false));
            build::fusion::ALT_NUMBERING.with(|c| c.set(k));
            let r = build::build(&parsed);
            build::fusion::ALT_NUMBERING.with(|c| c.set(0));
            match r {
                // (`5-oxo-[1]benzothiolo[3,2-d]pyrimidine`: 別の番号付けで名前にない水素を補うなら、S-オキシドのまま)
                Ok(b) if !ring_sulfoxide(&b.structure) && (implied || !build::IMPLIED_CH.with(|c| c.get())) => {
                    built = b;
                    break;
                }
                Err(BuildError::Locant(x)) if x.starts_with("no alternative") => break,
                _ => {}
            }
        }
    }
    // `[1,2,4]triazolo[3,4-b][1,3]benzothiazol-1-ylsulfanyl` (Lexichem): 規則の番号では 1 が N で、名前にない水素を
    // 炭素に補うことになる。他の番号付けで補わずに済めばそれを使う
    if implied && body.contains('[') && !body.contains("H)") && !["hydro", "-id", "lambda"].iter().any(|w| lo_body.contains(w)) && has_outer_locant(body) && has_located_fusion(body) {
        for k in 1..6 {
            build::IMPLIED_CH.with(|c| c.set(false));
            build::fusion::ALT_NUMBERING.with(|c| c.set(k));
            let r = build::build(&parsed);
            build::fusion::ALT_NUMBERING.with(|c| c.set(0));
            match r {
                Ok(b) if !build::IMPLIED_CH.with(|c| c.get()) => {
                    built = b;
                    break;
                }
                Err(BuildError::Locant(x)) if x.starts_with("no alternative") => break,
                _ => {}
            }
        }
    }
    // `4H-indeno[1,2-d][1,3]thiazole` (Lexichem; CH2 は 5 員環の側): 規則の番号では指示水素が benzo 環の
    // 1 原子に当たり、ベンゼン環が 1 か所だけ飽和した形になる。他の番号付けでそうならなければそれを使う
    if body.contains('[') && !lo_body.contains("hydro") && !body.contains("H)") && broken_benzene(&built.structure) {
        for k in 1..6 {
            build::fusion::ALT_NUMBERING.with(|c| c.set(k));
            let r = build::build(&parsed);
            build::fusion::ALT_NUMBERING.with(|c| c.set(0));
            match r {
                // (別の番号では飽和の原子が 5 員環 (indene, fluorene の側) に来るときだけ。`1H-dibenzo[b,f]oxecine` の
                // ベンゼン環の CH2 は名前どおり)
                Ok(b) if !broken_benzene(&b.structure) && saturated_in_five_ring(&b.structure) => {
                    built = b;
                    break;
                }
                Err(BuildError::Locant(x)) if x.starts_with("no alternative") => break,
                _ => {}
            }
        }
    }
    // PubChem の `...;methylidenezirconium(2+);cyclopenta-1,3-diene;dichloride` は配位子の陰イオン (-ide) を
    // 書いていない。どの炭素が負かも名前からは決まらないので、中性のジエンにせず誤りにする
    let charged_metal = built.ast.parts.iter().flat_map(|p| &p.words).any(|w| matches!(w, ast::WordAst::Subst(s) if s.charge.is_some()));
    if charged_metal
        && body.to_ascii_lowercase().split(';').any(|p| ["1,3", "1,4", "2,4"].iter().any(|l| p.contains(&format!("cyclopenta-{l}-dien"))) && !p.contains("-id"))
    {
        return Err(BuildError::Semantic("cyclopentadiene ligand of a metal cation has no charge".into()));
    }
    let body_len = body.len();
    if let Some((elem, q, mult)) = metal_salt {
        let salt_norm_span = body_len..n.text.len();
        metal_salt_components(&mut built, elem, q, mult, ratio.take(), salt_norm_span)?;
    }
    if let Some(mut r) = ratio {
        // `glycine hydrate (2:1)`, `... hydrochloride (2:1)`: 比は名前の順 (化合物 : 付加物)。水・HCl は成分の
        // 先頭に来るので、炭素のない成分が先で炭素のある成分が後なら逆にあてる
        let comps = &built.structure.components;
        let has_c = |c: &structure::Component| c.atoms.iter().any(|a| a.element == "C");
        // (`X, hydrochloride, hydrate (1:2:2)` の成分は water, HCl, X の順 = 名前の逆)
        let k = comps.len();
        if r.len() == k && k >= 2 && has_c(&comps[k - 1]) && comps[..k - 1].iter().all(|c| !has_c(c)) && comps.iter().all(|c| c.charge() == 0) {
            r.reverse();
        }
        // `... chloride hemihydrate` → `... chloride hydrate (2:1)`: 水が 1 つ、ほかの成分 (塩) は 2 倍
        let is_water = |c: &structure::Component| c.atoms.len() == 1 && c.atoms[0].element == "O" && c.atoms[0].hydrogens == 2;
        let n_water = built.structure.components.iter().filter(|c| is_water(c)).count();
        if r.len() == 2 && built.structure.components.len() > 2 && n_water == 1 {
            for c in built.structure.components.iter_mut() {
                c.count = if is_water(c) { r[1] } else { c.count * r[0] };
            }
        } else if r.len() == built.structure.components.len() {
            for (c, k) in built.structure.components.iter_mut().zip(r) {
                c.count = k;
            }
        } else if r.iter().any(|&k| k != 1) {
            built.warnings.push(format!("ratio with {} terms for {} components ignored", r.len(), built.structure.components.len()));
        }
    }
    let mut features = detect::detect(&built.ast, &n.text);
    features.extend(built.features);
    let mut seen = std::collections::HashSet::new();
    features.retain(|f| seen.insert((format!("{:?}", f.kind), f.span.clone())));
    for f in &mut features {
        f.span = n.orig_span(f.span.clone());
    }
    let char_to_byte: Vec<usize> = name.char_indices().map(|(bi, _)| bi).chain(std::iter::once(name.len())).collect();
    let trim_span = |r: std::ops::Range<usize>| -> std::ops::Range<usize> {
        let mut s = char_to_byte.get(r.start).copied().unwrap_or(name.len());
        let mut e = char_to_byte.get(r.end).copied().unwrap_or(name.len());
        if s >= e || e > name.len() {
            return s..s;
        }
        while s < e && matches!(name.as_bytes()[s], b'-' | b',' | b' ') {
            s += 1;
        }
        while s < e && matches!(name.as_bytes()[e - 1], b'-' | b',' | b' ') {
            e -= 1;
        }
        s..e
    };
    for c in &mut built.structure.components {
        for ann in &mut c.annotations {
            ann.span = trim_span(n.orig_span(ann.span.clone()));
        }
        c.annotations.retain(|ann| ann.span.start < ann.span.end);
    }
    features.sort_by_key(|f| (f.span.start, f.span.end));
    let dialects = dialect::overall(&features);
    Ok(ParseResult {
        name: name.to_string(),
        normalized: n.text,
        ast: built.ast,
        structure: built.structure,
        features,
        dialects,
        warnings: built.warnings,
    })
}

/// 末尾の `sodium salt`, `, disodium salt`, `potassium salt` を外す (元素, 電荷, 個数)。
fn split_metal_salt(t: &str) -> (&str, Option<(&'static str, i8, u32)>) {
    const METALS: &[(&str, &str, i8)] = &[
        ("sodium", "Na", 1),
        ("potassium", "K", 1),
        ("lithium", "Li", 1),
        ("cesium", "Cs", 1),
        ("caesium", "Cs", 1),
        ("rubidium", "Rb", 1),
        ("silver", "Ag", 1),
        ("calcium", "Ca", 2),
        ("magnesium", "Mg", 2),
        ("barium", "Ba", 2),
        ("strontium", "Sr", 2),
        ("zinc", "Zn", 2),
        ("aluminum", "Al", 3),
        ("aluminium", "Al", 3),
    ];
    // 電荷を書いた金属 (`silver(1+) salt`, `iron(2+) salt`): 電荷はその数
    const CHARGED: &[(&str, &str)] = &[
        ("silver", "Ag"), ("copper", "Cu"), ("iron", "Fe"), ("cobalt", "Co"), ("nickel", "Ni"), ("manganese", "Mn"), ("lead", "Pb"),
        ("tin", "Sn"), ("zinc", "Zn"), ("calcium", "Ca"), ("magnesium", "Mg"), ("barium", "Ba"), ("strontium", "Sr"), ("aluminum", "Al"),
        ("sodium", "Na"), ("potassium", "K"), ("lithium", "Li"), ("cesium", "Cs"), ("chromium", "Cr"), ("cadmium", "Cd"), ("mercury", "Hg"),
        ("thallium", "Tl"), ("lanthanum", "La"), ("cerium", "Ce"), ("titanium", "Ti"), ("zirconium", "Zr"), ("bismuth", "Bi"),
    ];
    let lo = t.to_ascii_lowercase();
    let Some(rest) = lo.strip_suffix(" salt") else { return (t, None) };
    // (`..., silver(1+) salt`: 後ろの比 `(1:1)` は split_ratio が先に外している)
    if let Some(open) = rest.strip_suffix("+)").and_then(|r| r.rfind('(').map(|k| (k, r))) {
        let (k, r) = open;
        if let Ok(q) = r[k + 1..].parse::<i8>() {
            let word_start = rest[..k].rfind(' ').map_or(0, |i| i + 1);
            let word = &rest[word_start..k];
            for (pre, mult) in [("", 1u32), ("mono", 1), ("di", 2), ("tri", 3)] {
                if let Some(&(_, el)) = word.strip_prefix(pre).and_then(|w| CHARGED.iter().find(|(nm, _)| *nm == w)) {
                    let body = t[..word_start].trim_end().trim_end_matches(',');
                    if !body.is_empty() && (1..=4).contains(&q) {
                        return (body, Some((el, q, mult)));
                    }
                }
            }
        }
    }
    for &(name, el, q) in METALS {
        for (pre, mult) in [("", 1u32), ("mono", 1), ("di", 2), ("tri", 3)] {
            let w = format!("{pre}{name}");
            if let Some(head) = rest.strip_suffix(w.as_str()) {
                if head.ends_with(' ') {
                    let body = t[..head.len()].trim_end().trim_end_matches(',');
                    if !body.is_empty() {
                        return (body, Some((el, q, mult)));
                    }
                }
            }
        }
    }
    (t, None)
}

/// 中性の成分 1 つから H+ を除き、金属イオンを加える。比 `(2:1)` は (有機, 金属) の個数。
fn metal_salt_components(built: &mut build::Built, elem: &str, q: i8, mult: u32, ratio: Option<Vec<u32>>, salt_span: std::ops::Range<usize>) -> Result<(), BuildError> {
    let comps = &mut built.structure.components;
    if comps.len() != 1 || comps[0].charge() != 0 {
        return Err(BuildError::Semantic("metal salt needs one neutral compound".into()));
    }
    let (n_org, n_metal) = match ratio.as_deref() {
        Some([a, b]) => (*a, *b),
        Some(_) => return Err(BuildError::Semantic("salt ratio".into())),
        None => (1, mult),
    };
    let total = q as u32 * n_metal;
    if n_org == 0 || !total.is_multiple_of(n_org) {
        return Err(BuildError::Semantic("salt charge does not divide".into()));
    }
    let k = (total / n_org) as usize;
    let sites = acidic_sites(&comps[0]);
    if sites.len() < k {
        return Err(BuildError::Semantic("not enough acidic hydrogens for the salt".into()));
    }
    for &a in &sites[..k] {
        comps[0].atoms[a].hydrogens -= 1;
        comps[0].atoms[a].charge -= 1;
    }
    comps[0].count = n_org;
    let annotations = if salt_span.start < salt_span.end {
        vec![structure::SpanAnnotation {
            span: salt_span,
            kind: structure::AnnotationKind::Component,
            atoms: vec![0],
            bonds: vec![],
        }]
    } else {
        vec![]
    };
    comps.push(structure::Component {
        atoms: vec![structure::Atom { element: elem.to_string(), isotope: None, charge: q, hydrogens: 0, radical: 0, lambda: None }],
        annotations,
        count: n_metal,
        ..Default::default()
    });
    Ok(())
}

/// バイト範囲の先頭・末尾の不要な区切り記号 (`-`, `,`, ` `) を除く。
pub(crate) fn trim_byte_span(s: &str, r: std::ops::Range<usize>) -> std::ops::Range<usize> {
    let mut a = r.start.min(s.len());
    let mut b = r.end.min(s.len());
    while a < b && !s.is_char_boundary(a) {
        a += 1;
    }
    while b > a && !s.is_char_boundary(b) {
        b -= 1;
    }
    let bytes = s.as_bytes();
    while a < b && matches!(bytes[a], b'-' | b',' | b' ') {
        a += 1;
    }
    while a < b && matches!(bytes[b - 1], b'-' | b',' | b' ') {
        b -= 1;
    }
    a..b
}

/// `ParseResult` の全アノテーションスパンを一定バイト数だけずらす。
pub(crate) fn shift_spans(r: &mut ParseResult, offset: usize, target: &str) {
    for c in &mut r.structure.components {
        for ann in &mut c.annotations {
            ann.span = trim_byte_span(target, (ann.span.start + offset)..(ann.span.end + offset));
        }
        c.annotations.retain(|ann| ann.span.start < ann.span.end);
    }
}

/// `;` で結合した部分文字列から元の文字列へアノテーションスパンを戻す。
/// `segs` は `(joined_start, joined_end, orig_start)` の昇順リスト。
pub(crate) fn remap_joined_spans(r: &mut ParseResult, segs: &[(usize, usize, usize)], target: &str) {
    let map_start = |pos: usize| -> Option<usize> {
        segs.iter()
            .find(|&&(js, je, _)| pos >= js && pos < je)
            .map(|&(js, _, os)| os + (pos - js))
    };
    let map_end = |pos: usize| -> Option<usize> {
        if pos == 0 {
            return None;
        }
        segs.iter()
            .find(|&&(js, je, _)| pos > js && pos <= je)
            .map(|&(js, _, os)| os + (pos - js))
    };
    for c in &mut r.structure.components {
        for ann in &mut c.annotations {
            if let (Some(s), Some(e)) = (map_start(ann.span.start), map_end(ann.span.end)) {
                ann.span = if s < e { trim_byte_span(target, s..e) } else { 0..0 };
            } else {
                ann.span = 0..0;
            }
        }
        c.annotations.retain(|ann| ann.span.start < ann.span.end);
    }
}

/// 別の文字列 `r.name` 上で組んだ `ParseResult` のアノテーションスパンを `target` 上のバイト位置へ移し替え、`r.name = target` にする。
pub(crate) fn retarget_result(r: &mut ParseResult, target: &str) {
    if r.name == target {
        return;
    }
    let from = std::mem::replace(&mut r.name, target.to_string());
    if from.is_empty() {
        return;
    }
    if let Some(off) = target.find(&from) {
        shift_spans(r, off, target);
        return;
    }
    let a: Vec<(usize, usize, char)> = from
        .char_indices()
        .map(|(i, c)| (i, i + c.len_utf8(), c.to_ascii_lowercase()))
        .collect();
    let b: Vec<(usize, usize, char)> = target
        .char_indices()
        .map(|(i, c)| (i, i + c.len_utf8(), c.to_ascii_lowercase()))
        .collect();
    let na = a.len();
    let nb = b.len();
    if na == 0 || nb == 0 || na > 1024 || nb > 1024 {
        for c in &mut r.structure.components {
            for ann in &mut c.annotations {
                ann.span = trim_byte_span(target, ann.span.clone());
            }
            c.annotations.retain(|ann| ann.span.start < ann.span.end);
        }
        return;
    }
    let w = nb + 1;
    let mut dp = vec![0u16; (na + 1) * w];
    for i in (0..na).rev() {
        let ca = a[i].2;
        let row = i * w;
        let next = (i + 1) * w;
        for j in (0..nb).rev() {
            dp[row + j] = if ca == b[j].2 {
                dp[next + j + 1] + 1
            } else {
                dp[next + j].max(dp[row + j + 1])
            };
        }
    }
    let mut map_j: Vec<Option<usize>> = vec![None; na];
    let (mut i, mut j) = (0usize, 0usize);
    while i < na && j < nb {
        if a[i].2 == b[j].2 {
            map_j[i] = Some(j);
            i += 1;
            j += 1;
        } else if dp[(i + 1) * w + j] >= dp[i * w + j + 1] {
            i += 1;
        } else {
            j += 1;
        }
    }
    let mut byte_to_char = vec![na; from.len() + 1];
    for (ci, &(bs, be, _)) in a.iter().enumerate() {
        for slot in &mut byte_to_char[bs..be] {
            *slot = ci;
        }
    }
    for c in &mut r.structure.components {
        for ann in &mut c.annotations {
            let s = ann.span.start.min(from.len());
            let e = ann.span.end.min(from.len());
            let cs = byte_to_char[s];
            let ce = byte_to_char[e];
            if cs < ce {
                let first = (cs..ce).find_map(|k| map_j[k]);
                let last = (cs..ce).rev().find_map(|k| map_j[k]);
                if let (Some(js), Some(je)) = (first, last) {
                    ann.span = trim_byte_span(target, b[js].0..b[je].1);
                } else {
                    ann.span = 0..0;
                }
            } else {
                ann.span = 0..0;
            }
        }
        c.annotations.retain(|ann| ann.span.start < ann.span.end);
    }
}

/// H を持つヘテロ原子を酸性の強い順に: S/P の酸 OH, カルボン酸 OH, ヒドロキサム酸 OH,
/// スルホンアミド・イミドの NH, sp2 炭素の OH (フェノール・エノール), SH, その他の OH。
fn acidic_sites(c: &structure::Component) -> Vec<usize> {
    let nb = |a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    let has_oxo = |x: usize| nb(x).iter().any(|&(y, o)| o == 2 && matches!(c.atoms[y].element.as_str(), "O" | "S"));
    let has_double = |x: usize| nb(x).iter().any(|&(_, o)| o == 2);
    let mut scored: Vec<(u8, usize)> = Vec::new();
    for (i, a) in c.atoms.iter().enumerate() {
        if a.hydrogens == 0 || a.charge != 0 {
            continue;
        }
        let ns = nb(i);
        let score = match a.element.as_str() {
            "O" => {
                if ns.iter().any(|&(y, _)| matches!(c.atoms[y].element.as_str(), "S" | "P" | "Se" | "As") && has_oxo(y)) {
                    1
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "C" && has_oxo(y)) {
                    2
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "N" && nb(y).iter().any(|&(z, _)| z != i && c.atoms[z].element == "C" && has_oxo(z))) {
                    3
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "C" && has_double(y)) {
                    5
                } else {
                    8
                }
            }
            "N" => {
                let acyl = ns.iter().filter(|&&(y, _)| matches!(c.atoms[y].element.as_str(), "C" | "S") && has_oxo(y)).count();
                let sulfonyl = ns.iter().any(|&(y, _)| c.atoms[y].element == "S" && has_oxo(y));
                if sulfonyl || acyl >= 2 {
                    4
                } else {
                    continue;
                }
            }
            "S" => 6,
            _ => continue,
        };
        scored.push((score, i));
    }
    scored.sort();
    scored.into_iter().map(|(_, i)| i).collect()
}

/// `... sulfate (2:1)` → (`... sulfate`, [2, 1])。比は 2 項以上で各項 1..=9。
fn split_ratio(t: &str) -> (&str, Option<Vec<u32>>) {
    let Some(inner) = t.strip_suffix(')') else { return (t, None) };
    let Some(k) = inner.rfind(" (") else { return (t, None) };
    let terms: Vec<&str> = inner[k + 2..].split(':').collect();
    if terms.len() < 2 || !terms.iter().all(|s| s.len() == 1 && s.as_bytes()[0].is_ascii_digit() && *s != "0") {
        return (t, None);
    }
    let body = t[..k].trim_end_matches(',');
    (body, Some(terms.iter().map(|s| s.parse().unwrap_or(1)).collect()))
}

impl ParseResult {
    /// SMILES (内部表現から直接書く。立体は molrs で確かめて決める)。
    pub fn to_smiles(&self) -> Result<String, WriteError> {
        writers::to_smiles(&self.structure).map(|x| x.0)
    }

    pub fn to_canonical_smiles(&self) -> Result<String, WriteError> {
        writers::to_canonical_smiles(&self.structure)
    }

    pub fn to_inchi(&self) -> Result<String, WriteError> {
        writers::to_inchi(&self.structure)
    }

    pub fn to_inchi_key(&self) -> Result<String, WriteError> {
        writers::to_inchi_key(&self.structure)
    }

    pub fn to_molfile(&self) -> Result<String, WriteError> {
        writers::to_molfile(&self.structure, &self.name)
    }

    pub fn to_json(&self) -> String {
        let mut warnings = self.warnings.clone();
        if let Ok((_, w)) = writers::to_smiles(&self.structure) {
            warnings.extend(w);
        }
        writers::to_json(&self.name, &self.structure, &self.features, self.dialects, &warnings)
    }
}

/// 環の S (λ なし、環の結合 2 本) に =O が付いているか
fn ring_sulfoxide(s: &structure::Structure) -> bool {
    s.components.iter().any(|c| {
        (0..c.atoms.len()).any(|i| {
            if c.atoms[i].element != "S" || c.atoms[i].lambda.is_some() || c.atoms[i].charge != 0 {
                return false;
            }
            let nb: Vec<(usize, &structure::BondOrder)> =
                c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, &b.order)) } else if b.b == i { Some((b.a, &b.order)) } else { None }).collect();
            let oxo = nb.iter().any(|(j, o)| matches!(o, structure::BondOrder::Double) && c.atoms[*j].element == "O" && c.bonds.iter().filter(|b| b.a == *j || b.b == *j).count() == 1);
            oxo && nb.len() == 3 && in_ring(c, i)
        })
    })
}

/// 原子 `i` が環の中にあるか (結合を 1 本ずつ外して、両端がまだつながっているか)
fn in_ring(c: &structure::Component, i: usize) -> bool {
    let adj = |x: usize, skip: usize| -> Vec<usize> {
        c.bonds.iter().enumerate().filter(|(k, _)| *k != skip).filter_map(|(_, b)| if b.a == x { Some(b.b) } else if b.b == x { Some(b.a) } else { None }).collect()
    };
    c.bonds.iter().enumerate().filter(|(_, b)| b.a == i || b.b == i).any(|(k, b)| {
        let other = if b.a == i { b.b } else { b.a };
        let mut seen = vec![false; c.atoms.len()];
        let mut stack = vec![other];
        seen[other] = true;
        while let Some(x) = stack.pop() {
            for y in adj(x, k) {
                if y == i {
                    return true;
                }
                if !seen[y] {
                    seen[y] = true;
                    stack.push(y);
                }
            }
        }
        false
    })
}

/// 炭素だけの 6 員環で、飽和の原子 (単結合だけ) がちょうど 1 つ (CH2 かスピロ) のものがあるか
fn broken_benzene(s: &structure::Structure) -> bool {
    s.components.iter().any(|c| {
        let n = c.atoms.len();
        let mut adj = vec![Vec::new(); n];
        let mut unsat = vec![false; n];
        for b in &c.bonds {
            adj[b.a].push(b.b);
            adj[b.b].push(b.a);
            if !matches!(b.order, structure::BondOrder::Single) {
                unsat[b.a] = true;
                unsat[b.b] = true;
            }
        }
        let carbon = |i: usize| c.atoms[i].element == "C" && c.atoms[i].charge == 0 && c.atoms[i].radical == 0;
        // 6 員環を列挙する (最小の原子から始め、2 番目 < 最後で向きを 1 つに)
        let mut found = false;
        for a in 0..n {
            if !carbon(a) {
                continue;
            }
            let mut path = vec![a];
            fn walk(a: usize, path: &mut Vec<usize>, adj: &[Vec<usize>], carbon: &dyn Fn(usize) -> bool, f: &mut dyn FnMut(&[usize]) -> bool) -> bool {
                let last = *path.last().unwrap();
                if path.len() == 6 {
                    return adj[last].contains(&a) && path[1] < path[5] && f(path);
                }
                for &y in &adj[last] {
                    if y > a && carbon(y) && !path.contains(&y) {
                        path.push(y);
                        if walk(a, path, adj, carbon, f) {
                            return true;
                        }
                        path.pop();
                    }
                }
                false
            }
            // (飽和の原子は CH2 かスピロの原子。置換基の付いた `7-methoxy-7H-...` の CH は名前どおり)
            if walk(a, &mut path, &adj, &carbon, &mut |r: &[usize]| {
                let sat: Vec<usize> = r.iter().copied().filter(|&i| !unsat[i]).collect();
                // 残りの 5 原子の二重結合は炭素との (C=O のある `5'-oxospiro[...]` は除く)
                let in_ring_double = |i: usize| {
                    c.bonds.iter().any(|b| matches!(b.order, structure::BondOrder::Double) && (b.a == i && c.atoms[b.b].element == "C" || b.b == i && c.atoms[b.a].element == "C"))
                };
                sat.len() == 1 && c.atoms[sat[0]].hydrogens != 1 && r.iter().filter(|&&i| i != sat[0]).all(|&i| in_ring_double(i))
            }) {
                found = true;
                break;
            }
        }
        found
    })
}

/// 二重結合のない炭素 (CH2 やスピロの原子) が 5 員環にあるか
fn saturated_in_five_ring(s: &structure::Structure) -> bool {
    s.components.iter().any(|c| {
        let n = c.atoms.len();
        let mut adj = vec![Vec::new(); n];
        let mut unsat = vec![false; n];
        for b in &c.bonds {
            adj[b.a].push(b.b);
            adj[b.b].push(b.a);
            if !matches!(b.order, structure::BondOrder::Single) {
                unsat[b.a] = true;
                unsat[b.b] = true;
            }
        }
        // (5 員環には不飽和の原子も要る: 置換基の飽和環 `cyclopentyl`, `pyrrolidin-1-yl` は数えない)
        fn cyc(a: usize, path: &mut Vec<usize>, adj: &[Vec<usize>], unsat: &[bool]) -> bool {
            let last = *path.last().unwrap();
            if path.len() == 5 {
                return adj[last].contains(&a) && path.iter().any(|&x| unsat[x]);
            }
            for &y in &adj[last] {
                if !path.contains(&y) {
                    path.push(y);
                    if cyc(a, path, adj, unsat) {
                        return true;
                    }
                    path.pop();
                }
            }
            false
        }
        (0..n).any(|a| c.atoms[a].element == "C" && !unsat[a] && adj[a].len() >= 2 && cyc(a, &mut vec![a], &adj, &unsat))
    })
}

/// 78 文字目 (0 起点) が英数字にはさまれた空白なら、それを外した名前
fn wrapped_at_78(name: &str) -> Option<String> {
    let c: Vec<char> = name.chars().collect();
    (c.len() > 80 && c[78] == ' ' && c[77].is_ascii_alphanumeric() && c[79].is_ascii_alphabetic()).then(|| c[..78].iter().chain(&c[79..]).collect())
}

/// 末尾の CAS の版の注記 ` (9CI)`, ` (6CI,7CI)` を外した名前
fn ci_tag_strip(name: &str) -> Option<&str> {
    let o = name.rfind(" (")?;
    let inner = name[o + 2..].strip_suffix(')')?;
    (!inner.is_empty() && inner.split(',').all(|x| x.strip_suffix("CI").is_some_and(|d| !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit())))).then(|| name[..o].trim_end())
}

/// 末尾の純度 `, 98%`, ` 99.999%`, `, >=95%`, `,98.00%` を外した名前
fn purity_strip(name: &str) -> Option<&str> {
    // 質量分析の注記 `...; (Acyl-CoA); [M+H]+`, `... [M+H]+` と、`..., Free acid` (遊離酸の形)
    for tag in ["; (Acyl-CoA); [M+H]+", "; [M+H]+", " [M+H]+", ", Free acid", ", free acid", ", Free"] {
        if let Some(core) = name.trim_end().strip_suffix(tag).map(str::trim_end).filter(|c| !c.is_empty()) {
            return Some(purity_strip(core).unwrap_or(core));
        }
    }
    // ACD/Name の注記と、標識試薬の注記 `..., 99 atom % 13C, 97% (CP)`, `..., >=98% (HPLC)`
    for tag in [" (non-preferred name)", " (CP)", " (HPLC)", " (GC)", " (TLC)", " (NMR)", " (w/w)"] {
        if let Some(core) = name.trim_end().strip_suffix(tag).map(str::trim_end).filter(|c| !c.is_empty() && (tag.starts_with(" (non") || c.ends_with('%'))) {
            return Some(purity_strip(core).unwrap_or(core));
        }
    }
    if let Some((core, label)) = name.trim_end().rsplit_once(" atom % ") {
        let num = core.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, '.' | '>' | '='));
        if let Some(body) = num.strip_suffix(", ").filter(|b| num.len() < core.len() && !b.is_empty() && !label.contains(' ') && label.len() <= 4) {
            return Some(purity_strip(body).unwrap_or(body));
        }
    }
    // 試薬の品目の注記 `..., AldrichCPR`, `..., powder`, `..., analytical standard` (Sigma-Aldrich)
    const GRADES: &[&str] = &["AldrichCPR", "powder", "analytical standard", "technical grade", "anhydrous", "certified reference material", "crystalline", "solid", "ACS reagent", "BioXtra", "BioReagent",
        // CAS の `..., stereoisomer` (立体を決めない注記)
        "stereoisomer"];
    for g in GRADES {
        if let Some(core) = name.trim_end().strip_suffix(g).and_then(|c| c.strip_suffix(", ")) {
            let core = core.trim_end();
            // (CAS の倒置形 `..., 1,2,3,4-tetrahydro-, stereoisomer` は `-` で終わる)
            return (!core.is_empty() && !core.ends_with(',')).then(|| purity_strip(core).unwrap_or(core));
        }
    }
    let t = name.trim_end().strip_suffix('%')?.trim_end();
    let num = t.trim_end_matches(|c: char| c.is_ascii_digit() || c == '.');
    if num.len() == t.len() || !t[num.len()..].starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let core = num.trim_end_matches(['>', '=', '\u{2265}', '~']).trim_end();
    let core = core.strip_suffix(',').unwrap_or(core).trim_end();
    // (`50%` だけの名前や、`-50%` のように語に続く数は外さない)
    (core.len() < num.len() && !core.is_empty() && !core.ends_with('-')).then_some(core)
}

/// `Cyclopentane, 1-butyl-3-methyl, trans` → `Cyclopentane, 1-butyl-3-methyl-, trans-` (CAS の倒置形)、
/// `2-Hydroxy-cycloheptanecarboxylic acid ethyl ester, trans` → `trans-2-Hydroxy-...`。
/// R/S を書いた名前 (`rac-(3R,5R)-..., trans`) では注記を外すだけ
fn trailing_cis_trans(name: &str) -> Option<String> {
    let (body, w) = name.rsplit_once(", ")?;
    if !matches!(w, "trans" | "cis") || body.is_empty() || body.ends_with(['-', ',']) {
        return None;
    }
    let lo = body.to_ascii_lowercase();
    let has_rs = lo.contains("r)") || lo.contains("s)") || lo.contains("r,") || lo.contains("s,");
    if has_rs && body.contains('(') {
        return Some(body.to_string());
    }
    if body.contains(", ") {
        return Some(format!("{body}-, {w}-"));
    }
    Some(format!("{w}-{body}"))
}

/// 条件に合う最後の文字の直後のバイト位置 (なければ 0)。`rfind(…) + 1` は `é` や `′` の途中を指してしまう
pub(crate) trait AfterLast {
    fn after_last(&self, pred: impl FnMut(char) -> bool) -> usize;
}

impl AfterLast for str {
    fn after_last(&self, mut pred: impl FnMut(char) -> bool) -> usize {
        self.char_indices().rev().find(|&(_, c)| pred(c)).map_or(0, |(i, c)| i + c.len_utf8())
    }
}
