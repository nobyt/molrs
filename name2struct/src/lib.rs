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
pub mod dehyphen;
mod detect;
pub mod dialect;
pub mod lexicon;
pub mod mononuclear;
pub mod normalize;
pub mod parser;
pub mod structure;
pub mod writers;

pub use build::BuildError;
pub use dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
pub use structure::Structure;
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

pub fn parse(name: &str) -> Result<ParseResult, BuildError> {
    let _clock = ParseClockGuard::enter();
    if over_budget() {
        return Err(BuildError::Unsupported("parse time budget exceeded".into()));
    }
    if let Some(r) = parse_mononuclear(name, true) {
        return Ok(r);
    }
    if let Some(r) = parse_cas_ratio_ester(name) {
        return Ok(r);
    }
    if let Some(r) = parse_cyclic_peptide(name) {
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
        Ok(r) => return Ok(r),
        Err(e) => e,
    };
    if cut {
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
    }
    if over_budget() {
        return Err(err);
    }
    // `...-benzenesulfonamide (10b)`, `...oxazol-5(4H)-one (IIIg)`: 論文の化合物番号の後置は読み捨てる
    if let Some(core) = compound_label_strip(name) {
        if let Ok(mut r) = parse(core) {
            r.name = name.to_string();
            r.warnings.push("ignored a trailing compound label".into());
            return Ok(r);
        }
    }
    // `trans 4-Isobutoxycyclohexanamine`: 頭の cis/trans の後の空白をハイフンに
    for w in ["cis ", "trans ", "Cis ", "Trans ", "CIS ", "TRANS "] {
        if let Some(rest) = name.strip_prefix(w) {
            if rest.starts_with(|c: char| c.is_ascii_digit()) {
                if let Ok(mut r) = parse(&format!("{}-{rest}", w.trim_end())) {
                    r.name = name.to_string();
                    return Ok(r);
                }
            }
        }
    }
    // `(3-endo)-3-methoxy-8-azabicyclo[3.2.1]octane`, `exo-2-norbornanol`: 橋かけ環の exo/endo/syn/anti は
    // 立体を決めないで読む
    if let Some(core) = strip_exo_endo(name) {
        if let Ok(mut r) = parse(&core) {
            r.name = name.to_string();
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
            r.name = name.to_string();
            r.warnings.push("read N' of a hydrazonoyl group as its terminal N".into());
            return Ok(r);
        }
    }
    // `trans-[2-(4-chloro-2-nitroanilino)-2-oxoethyl] (1S,2S)-2-methylcyclopropane-1-carboxylate`: エステルの
    // アルキルの括弧の前の cis/trans (後ろの (R,S) と同じ環の相対配置) は読み捨てる
    for p in ["cis-", "trans-", "Cis-", "Trans-"] {
        if let Some(rest) = name.strip_prefix(p).filter(|r| r.starts_with(['[', '(']) && r.contains(") ") || r.contains("] ")) {
            if let Ok(mut r) = parse_single(rest) {
                r.name = name.to_string();
                r.warnings.push(format!("ignored the leading '{p}' before an ester group"));
                return Ok(r);
            }
        }
    }
    if let Some(r) = parse_inner_salt(name) {
        return Ok(r);
    }
    // PubChem の一部の登録名は 78 文字目で折り返した空白が残っている
    // (`...methyl]pi perazinyl ketone`, `...phen yl phenyl ketone`): 語の途中のその空白を詰める
    let b = name.as_bytes();
    if b.len() > 80 && b[78] == b' ' && b[77].is_ascii_alphabetic() && b[79].is_ascii_lowercase() {
        let joined = format!("{}{}", &name[..78], &name[79..]);
        if let Ok(mut r) = parse(&joined) {
            r.name = name.to_string();
            r.warnings.push("read with a line-wrap space at column 78 removed".into());
            return Ok(r);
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
        .ok_or(err)
}

/// 3 文字略号の環状ペプチド `cyclo[Ala-Gly-D-Phe-Pro]` と、ジスルフィドの印 `H-Cys(1)-Tyr-...-Cys(1)-NH2`:
/// 直鎖のペプチド (`H-...-OH`, 印を外したもの) を組み、N 末端の N と C 末端のカルボキシ C を結ぶ (OH を外す)、
/// または 2 つの SH を結ぶ。印の組は 1 つだけ (どの残基かを並びから決めない)。
fn parse_cyclic_peptide(name: &str) -> Option<ParseResult> {
    use structure::{Bond, BondOrder};
    let (cyclo, body) = match name.strip_prefix("cyclo[").and_then(|r| r.strip_suffix(']')) {
        Some(b) => (true, b.to_string()),
        None => (false, name.to_string()),
    };
    let ss = body.matches("Cys(1)").count() + body.matches("Pen(1)").count();
    if !cyclo && ss == 0 {
        return None;
    }
    if ss != 0 && ss != 2 || body.contains("(2)") || body.matches("(1)").count() != ss {
        return None;
    }
    if body.contains(['[', ' ']) {
        return None;
    }
    let body = body.replace("Cys(1)", "Cys").replace("Pen(1)", "Pen");
    let linear = if cyclo { format!("H-{body}-OH") } else { body };
    let mut r = parse(&linear).ok()?;
    let ci = (0..r.structure.components.len()).max_by_key(|&i| r.structure.components[i].atoms.len())?;
    let c = &mut r.structure.components[ci];
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    let is_carbonyl = |c: &structure::Component, i: usize| {
        c.atoms[i].element == "C" && nb(c, i).iter().any(|&(j, o)| o == BondOrder::Double && c.atoms[j].element == "O")
    };
    let amide_n = |c: &structure::Component, i: usize| c.atoms[i].element == "N" && nb(c, i).iter().any(|&(j, _)| is_carbonyl(c, j));
    if ss == 2 {
        let sh: Vec<usize> = (0..c.atoms.len()).filter(|&i| c.atoms[i].element == "S" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nb(c, i).len() == 1).collect();
        if sh.len() != 2 {
            return None;
        }
        c.atoms[sh[0]].hydrogens -= 1;
        c.atoms[sh[1]].hydrogens -= 1;
        c.bonds.push(Bond { a: sh[0], b: sh[1], order: BondOrder::Single });
    }
    if cyclo {
        // N 末端: アミドでない NH で、隣の炭素が C(=O)N に付く
        let nt: Vec<usize> = (0..c.atoms.len())
            .filter(|&i| {
                c.atoms[i].element == "N" && c.atoms[i].hydrogens >= 1 && c.atoms[i].charge == 0 && !amide_n(c, i)
                    && nb(c, i).iter().all(|&(_, o)| o == BondOrder::Single)
                    && nb(c, i).iter().any(|&(a, _)| nb(c, a).iter().any(|&(k, _)| k != i && is_carbonyl(c, k) && nb(c, k).iter().any(|&(m, _)| amide_n(c, m))))
            })
            .collect();
        // C 末端: C(=O)OH で、隣の炭素がアミドの N に付く
        let ct: Vec<(usize, usize)> = (0..c.atoms.len())
            .filter_map(|i| {
                if !is_carbonyl(c, i) {
                    return None;
                }
                let oh = nb(c, i).into_iter().find(|&(j, o)| o == BondOrder::Single && c.atoms[j].element == "O" && c.atoms[j].hydrogens == 1 && nb(c, j).len() == 1)?.0;
                let ca = nb(c, i).into_iter().find(|&(j, _)| c.atoms[j].element == "C")?.0;
                nb(c, ca).iter().any(|&(m, _)| amide_n(c, m)).then_some((i, oh))
            })
            .collect();
        if nt.len() != 1 || ct.len() != 1 {
            return None;
        }
        let (cc, oh) = ct[0];
        let n = nt[0];
        c.atoms[n].hydrogens -= 1;
        c.bonds.push(Bond { a: cc, b: n, order: BondOrder::Single });
        // OH の O を外す (番号を詰める)
        let fix = |x: usize| if x > oh { x - 1 } else { x };
        c.atoms.remove(oh);
        c.bonds.retain(|b| b.a != oh && b.b != oh);
        for b in &mut c.bonds {
            b.a = fix(b.a);
            b.b = fix(b.b);
        }
        c.locants.retain(|l| l.atom != oh);
        for l in &mut c.locants {
            l.atom = fix(l.atom);
        }
        for d in &mut c.stereo {
            use structure::StereoDescriptor as D;
            match d {
                D::Tetrahedral { atom, .. } => *atom = fix(*atom),
                D::DoubleBond { a, b, .. } | D::RingRelative { a, b, .. } => {
                    *a = fix(*a);
                    *b = fix(*b);
                }
                D::Spatial { atom, nbrs, .. } => {
                    *atom = fix(*atom);
                    for x in nbrs.iter_mut() {
                        *x = match *x {
                            Some(y) if y == oh => None,
                            Some(y) => Some(fix(y)),
                            None => None,
                        };
                    }
                }
                D::Unresolved { .. } => {}
            }
        }
    }
    r.name = name.to_string();
    Some(r)
}

/// CAS の `1-Propanaminium, N,N,N-trimethyl-3-sulfo-, inner salt`, `..., hydroxide, inner salt`,
/// `3,5,9-Trioxa-4-phosphapentacosan-1-aminium, ..., inner salt, 4-oxide`: 双性イオン。
/// `inner salt` を除いて読み、陽電荷 1 つごとに酸の OH (C/S/P の =O の隣) の H を 1 つ外す。
fn parse_inner_salt(name: &str) -> Option<ParseResult> {
    use structure::BondOrder;
    let lo = name.to_ascii_lowercase();
    let k = lo.find("inner salt")?;
    let mut st = k;
    // 前の `, hydroxide,` / `, ` も外す
    let pre = lo[..k].trim_end_matches([' ', ',']);
    st = st.min(pre.len());
    let pre2 = pre.strip_suffix("hydroxide").map(|p| p.trim_end_matches([' ', ','])).unwrap_or(pre);
    st = st.min(pre2.len());
    let rest = &name[k + "inner salt".len()..];
    let cand = format!("{}{}", &name[..st], rest);
    let mut r = parse(&cand).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    let c = &mut r.structure.components[0];
    let mut need = c.charge();
    if need <= 0 {
        return None;
    }
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 強い酸から: S, P, C の順
    for center_el in ["S", "P", "C"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != "O" || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != center_el {
                continue;
            }
            if !nb(c, n[0].0).iter().any(|&(o, ord)| ord == BondOrder::Double && c.atoms[o].element == "O") {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    // メソイオン (`1,2,3-Oxadiazolium, 3-...-5-hydroxy-, inner salt`, `4-mercapto-...triazolium`):
    // 次は環 (または二重結合の炭素) の OH、SH
    for el in ["O", "S"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != el || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != "C" {
                continue;
            }
            if el == "O" && !nb(c, n[0].0).iter().any(|&(_, ord)| ord == BondOrder::Double) {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    if need != 0 {
        return None;
    }
    r.name = name.to_string();
    r.warnings.push("inner salt: removed an acidic H for each positive charge".into());
    Some(r)
}

/// CAS `1,2-Butanediol, 2-butoxy-, 1-acetate`, `1,3-Propanediol, 1,3-dibenzoate`, `Methanediol, 1,1-dinitrate`,
/// `5beta-Bufa-20,22-dienolide, 3beta,5,14-trihydroxy-19-oxo-, 3-acetate`: 前半のアルコールの、ロカントの位置の OH を
/// 後ろの陰イオンの酸でエステルにする。
/// 位置付きのリン酸・硫酸エステル: `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`,
/// `Adenosine, 5'-(trihydrogen diphosphate)`, `D-glucose 6-phosphate`, `..., 1,6-bis(dihydrogen phosphate)`。
/// その位置の OH に酸を付け、後ろの金属塩は酸の OH から H+ を外す
fn parse_locant_oxoacid_ester(name: &str) -> Option<ParseResult> {
    let mut body = name;
    let mut metal: Option<(&str, i8, u32)> = None;
    if let Some(k) = name.rfind(", ") {
        let tail = name[k + 2..].to_ascii_lowercase();
        if let Some(w) = tail.strip_suffix(" salt") {
            let (m, cnt) = [("tri", 3), ("di", 2), ("mono", 1), ("", 1)].iter().find_map(|(p, c)| w.strip_prefix(p).map(|r| (r, *c)))?;
            let el = match m {
                "sodium" => "Na",
                "potassium" => "K",
                "lithium" => "Li",
                _ => return None,
            };
            metal = Some((el, 1, cnt));
            body = &name[..k];
        }
    }
    // 区切り: 最後の `, ` か、括弧の外の最後の空白 (`Adenosine 5'-(tetrahydrogen triphosphate)`)
    let outer_space = || {
        let mut d = 0i32;
        let mut last = None;
        for (i, c) in body.char_indices() {
            match c {
                '(' | '[' => d += 1,
                ')' | ']' => d -= 1,
                ' ' if d == 0 => last = Some(i),
                _ => {}
            }
        }
        last
    };
    let k = body.rfind(", ").map(|k| (k, 2)).or_else(|| outer_space().map(|k| (k, 1)))?;
    let (head, tail) = (&body[..k.0], &body[k.0 + k.1..]);
    let (locs, word) = tail.split_once('-')?;
    let locs: Vec<&str> = locs.split(',').collect();
    if !locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'')) {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    let lw = lw.trim_start_matches('(').trim_end_matches(')');
    let (mult, acid_word) = match lw.strip_prefix("bis(") {
        Some(r) => (2, r.trim_end_matches(')')),
        None => (1, lw),
    };
    let (acid, het) = match acid_word {
        "dihydrogen phosphate" | "phosphate" => ("phosphoric acid", "P"),
        "trihydrogen diphosphate" | "diphosphate" | "pyrophosphate" => ("phosphono dihydrogen phosphate", "P"),
        "tetrahydrogen triphosphate" | "triphosphate" => ("[hydroxy(phosphonooxy)phosphoryl] dihydrogen phosphate", "P"),
        "hydrogen sulfate" | "sulfate" => ("sulfuric acid", "S"),
        _ => return None,
    };
    if mult != locs.len() {
        return None;
    }
    let mut r = parse(head).ok()?;
    let a = parse(acid).ok()?;
    if r.structure.components.len() != 1 || a.structure.components.len() != 1 {
        return None;
    }
    let ac = a.structure.components[0].clone();
    let mut comp = r.structure.components[0].clone();
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nbs(c, i).len() == 1;
    for l in &locs {
        // ロカントの C の OH か、`O6` のラベルの O
        let la = comp.locants.iter().filter(|x| x.label == *l).min_by_key(|x| x.parent)?.atom;
        let site = if is_oh(&comp, la) {
            la
        } else {
            let ol = format!("O{l}");
            match comp.locants.iter().find(|x| x.label == ol).map(|x| x.atom).filter(|&o| is_oh(&comp, o)) {
                Some(o) => o,
                None => nbs(&comp, la).into_iter().find(|&o| is_oh(&comp, o))?,
            }
        };
        comp = ester_join_at(&ac, &comp, het, Some(site))?;
    }
    if let Some((el, q, cnt)) = metal {
        let sites = acidic_sites(&comp);
        if sites.len() < cnt as usize {
            return None;
        }
        for &s in &sites[..cnt as usize] {
            comp.atoms[s].hydrogens -= 1;
            comp.atoms[s].charge -= 1;
        }
        r.structure.components = vec![
            comp,
            structure::Component {
                atoms: vec![structure::Atom { element: el.to_string(), isotope: None, charge: q, hydrogens: 0, radical: 0, lambda: None }],
                count: cnt,
                ..Default::default()
            },
        ];
    } else {
        r.structure.components[0] = comp;
    }
    r.name = name.to_string();
    r.warnings.push("locant oxoacid ester: esterified the OH at the given locants".into());
    Some(r)
}

/// CAS `Ethanol, 2,2,2-trichloro-, phosphate (3:1)`, `Phenol, 4-nitro-, carbonate (2:1)`,
/// `Ethanol, 2-chloro-, ethanedioate (2:1)`: アミンを含まないアルコール (フェノール) と多塩基酸の比は、
/// 酸の OH をすべてそのアルコールでエステルにしたもの。アミンを含めば塩 (`Phenol, 4-amino-, sulfate (2:1)`) なので読まない
fn parse_cas_ratio_ester(name: &str) -> Option<ParseResult> {
    use structure::BondOrder;
    let mut body = name.trim_end();
    // 末尾の索引の版 `(8CI,9CI)`
    if let Some(k) = body.rfind(" (") {
        let t = &body[k + 2..];
        if t.ends_with(')') && t[..t.len() - 1].split(',').all(|x| x.len() == 3 && x.ends_with("CI") && x.as_bytes()[0].is_ascii_digit()) {
            body = &body[..k];
        }
    }
    let r = body.strip_suffix(":1)")?;
    let (r, n) = r.rsplit_once(" (")?;
    let n: usize = n.parse().ok().filter(|&n| (2..=4).contains(&n))?;
    let (head, word) = r.rsplit_once(", ")?;
    if !head.contains(", ") || word.contains(' ') {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    let acid = match lw.as_str() {
        "phosphate" => "phosphoric acid".to_string(),
        "phosphite" => "phosphorous acid".to_string(),
        "borate" => "boric acid".to_string(),
        "sulfite" => "sulfurous acid".to_string(),
        "sulfate" => "sulfuric acid".to_string(),
        "carbonate" => "carbonic acid".to_string(),
        w => format!("{}ic acid", w.strip_suffix("ate").filter(|s| s.len() > 2)?),
    };
    let h = parse(head).ok()?;
    let a = parse(&acid).ok()?;
    let ([hc], [ac]) = (&h.structure.components[..], &a.structure.components[..]) else {
        return None;
    };
    if hc.count != 1 || ac.count != 1 || hc.charge() != 0 || hc.atoms.iter().any(|x| x.element == "N" && x.charge == 0) {
        return None;
    }
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 酸の中心 (P, S, C, B) の OH の数が比と同じ (`phosphate (2:1)` は水素エステルなので読まない)
    let center = (0..ac.atoms.len()).find(|&i| matches!(ac.atoms[i].element.as_str(), "P" | "S" | "C" | "B") && nb(ac, i).iter().filter(|&&(o, _)| ac.atoms[o].element == "O").count() >= 2 && lw != "ethanedioate" && !lw.ends_with("dioate") && !["fumarate", "maleate", "succinate", "tartrate", "phthalate", "terephthalate", "malonate", "adipate", "glutarate"].contains(&lw.as_str()));
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nb(c, i).len() == 1;
    let acid_oh: Vec<usize> = match center {
        Some(c) => nb(ac, c).into_iter().map(|x| x.0).filter(|&o| is_oh(ac, o)).collect(),
        // ジカルボン酸: カルボキシ基の OH
        None => (0..ac.atoms.len()).filter(|&o| is_oh(ac, o) && nb(ac, nb(ac, o)[0].0).iter().any(|&(x, ord)| ord == BondOrder::Double && ac.atoms[x].element == "O")).collect(),
    };
    if acid_oh.len() != n {
        return None;
    }
    // アルコールの OH はただ 1 つ (C か Si に付き、カルボキシ基でない)。立体のあるアルコールは扱わない
    let alc_oh: Vec<usize> = (0..hc.atoms.len())
        .filter(|&o| is_oh(hc, o) && matches!(hc.atoms[nb(hc, o)[0].0].element.as_str(), "C" | "Si") && !nb(hc, nb(hc, o)[0].0).iter().any(|&(x, ord)| ord == BondOrder::Double && hc.atoms[x].element == "O"))
        .collect();
    let [ao] = alc_oh[..] else {
        return None;
    };
    if !hc.stereo.is_empty() {
        return None;
    }
    let carb = nb(hc, ao)[0].0;
    // 酸の OH の O をエステルの O にし、アルコールの O を除いた写しを足す
    let mut comp = ac.clone();
    for &o in &acid_oh {
        comp.atoms[o].hydrogens = 0;
        let off = comp.atoms.len();
        let map = |i: usize| if i < ao { off + i } else { off + i - 1 };
        for (i, at) in hc.atoms.iter().enumerate() {
            if i != ao {
                comp.atoms.push(at.clone());
            }
        }
        for b in &hc.bonds {
            if b.a != ao && b.b != ao {
                comp.bonds.push(structure::Bond { a: map(b.a), b: map(b.b), order: b.order });
            }
        }
        comp.bonds.push(structure::Bond { a: o, b: map(carb), order: BondOrder::Single });
    }
    let mut out = h;
    out.structure.components = vec![comp];
    out.name = name.to_string();
    out.warnings.push(format!("CAS ratio ester: {n} esters of the alcohol with {acid}"));
    Some(out)
}

/// CAS `Ergoline-8-methanol, 6-propyl-, methanesulfonate (ester), (8beta)-`,
/// `Ammonium, (2-hydroxyphenoxymethyl)trimethyl-, chloride, dimethylcarbamate (ester)`: 位置のない
/// `X (ester)` は、その語を除いて読んだ化合物のただ 1 つの OH (複数形 `dibenzoate` なら OH の数が同じとき全部) のエステル
fn parse_cas_bare_ester(name: &str) -> Option<ParseResult> {
    let k = name.find("(ester)")?;
    let pre = name[..k].trim_end();
    let ws = pre.rfind(", ")? + 2;
    let word = &pre[ws..];
    let lw = word.to_ascii_lowercase();
    if !lw.ends_with("ate") || lw.contains(' ') || lw.starts_with("hydrogen") || lw.starts_with("mono(") || lw.starts_with("dihydrogen") {
        return None;
    }
    let base = format!("{}{}", &name[..ws - 2], &name[k + "(ester)".len()..]);
    let r0 = parse(&base).ok()?;
    // `dibenzoate` は 2 つの OH、`dimethylcarbamate` は 1 つ (OH の数の合う読み)
    let mut cands: Vec<(usize, String)> = [("tetra", 4), ("tri", 3), ("di", 2)].iter().filter_map(|(m, n)| lw.strip_prefix(m).filter(|r| r.len() > 5).map(|r| (*n, r.to_string()))).collect();
    cands.push((1, lw.clone()));
    cands.into_iter().find_map(|(mult, acyl)| bare_ester_with(name, r0.clone(), mult, &acyl))
}

fn bare_ester_with(name: &str, mut r: ParseResult, mult: usize, acyl: &str) -> Option<ParseResult> {
    let a = parse(acyl).ok()?;
    let [ac] = &a.structure.components[..] else {
        return None;
    };
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let oh_sites = |c: &structure::Component| -> Vec<usize> {
        (0..c.atoms.len())
            .filter(|&i| {
                let n = nbs(c, i);
                c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && n.len() == 1 && c.atoms[n[0]].element == "C"
                    && !c.bonds.iter().any(|b| (b.a == n[0] || b.b == n[0]) && b.order == structure::BondOrder::Double && { let o = if b.a == n[0] { b.b } else { b.a }; c.atoms[o].element == "O" })
            })
            .collect()
    };
    let with_oh: Vec<usize> = (0..r.structure.components.len()).filter(|&i| !oh_sites(&r.structure.components[i]).is_empty()).collect();
    let [ci] = with_oh[..] else {
        return None;
    };
    let mut comp = r.structure.components[ci].clone();
    if oh_sites(&comp).len() != mult || comp.count != 1 {
        return None;
    }
    for _ in 0..mult {
        let site = *oh_sites(&comp).first()?;
        comp = ester_join_at(ac, &comp, "O", Some(site))?;
    }
    r.structure.components[ci] = comp;
    r.name = name.to_string();
    r.warnings.push("CAS '(ester)': esterified the OH of the compound".into());
    Some(r)
}

fn parse_cas_locant_ester(name: &str) -> Option<ParseResult> {
    if let Some(r) = parse_locant_oxoacid_ester(name) {
        return Some(r);
    }
    let k = name.rfind(", ")?;
    let (head, tail) = (&name[..k], &name[k + 2..]);
    let (locs, word) = tail.split_once('-')?;
    let locs: Vec<&str> = locs.split(',').collect();
    if locs.is_empty() || !locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'')) {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    if !lw.ends_with("ate") || lw.contains(' ') {
        return None;
    }
    let (mult, acyl) = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find_map(|(m, n)| lw.strip_prefix(m).filter(|r| r.len() > 3).map(|r| (*n, r.to_string()))).unwrap_or((1, lw.clone()));
    if mult != locs.len() {
        return None;
    }
    let mut r = parse(head).ok()?;
    let a = parse(&acyl).ok()?;
    if r.structure.components.len() != 1 || a.structure.components.len() != 1 {
        return None;
    }
    let ac = a.structure.components[0].clone();
    let mut comp = r.structure.components[0].clone();
    let mut used: Vec<usize> = Vec::new();
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nbs(c, i).len() == 1;
    for l in &locs {
        // ロカントの原子 (母体のもの) の OH。接合名 (`2-Furanmethanol, ..., 2-acetate`) では環の 2 位から
        // いちばん近い OH。単核の母体 (`Silanetriol, 1-phenyl-, 1,1,1-triacetate`) でロカントがなければ中心の OH
        let lent = comp.locants.iter().filter(|x| x.label == *l).min_by_key(|x| x.parent);
        let la = match lent {
            Some(x) => x.atom,
            None => (0..comp.atoms.len()).find(|&i| comp.atoms[i].element != "H" && nbs(&comp, i).iter().filter(|&&o| is_oh(&comp, o)).count() >= locs.len())?,
        };
        // 探すときに通らない母体の他の位置の原子 (`2-Thiazolidinethione, 4-hydroxy-5-(2-hydroxyethyl)-, 5-acetate` は
        // 4 位の OH ではなく 5 位の置換基の OH)
        let parent_atoms: Vec<usize> = lent.map(|x| comp.locants.iter().filter(|y| y.parent == x.parent && y.atom != la && y.label.starts_with(|c: char| c.is_ascii_digit())).map(|y| y.atom).collect()).unwrap_or_default();
        let site = if is_oh(&comp, la) && !used.contains(&la) {
            la
        } else {
            // 幅優先で近い OH
            let mut dist = vec![usize::MAX; comp.atoms.len()];
            let mut q = std::collections::VecDeque::from([la]);
            dist[la] = 0;
            let mut found = None;
            while let Some(i) = q.pop_front() {
                if i != la && is_oh(&comp, i) && !used.contains(&i) {
                    found = Some(i);
                    break;
                }
                // OH は 1 つの C を越えた先まで (アルコールの C は環の外の鎖)
                if dist[i] >= 4 {
                    continue;
                }
                for j in nbs(&comp, i) {
                    if dist[j] == usize::MAX && !parent_atoms.contains(&j) {
                        dist[j] = dist[i] + 1;
                        q.push_back(j);
                    }
                }
            }
            found?
        };
        used.push(site);
        comp = ester_join_at(&ac, &comp, "O", Some(site))?;
    }
    r.structure.components[0] = comp;
    r.name = name.to_string();
    r.warnings.push("CAS locant ester: esterified the OH at the given locants".into());
    Some(r)
}

/// PubChem のハイフンの抜けた登録名 (`3(4Bromophenyl)1methylurea`): 区切りを戻した候補で読み直す。
fn parse_dehyphenated(name: &str) -> Option<ParseResult> {
    thread_local! {
        static IN_DEHYPHEN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
    // 候補をさらに戻すことはしない (区切りの増えない候補で無限に再帰しない)
    if IN_DEHYPHEN.with(|c| c.replace(true)) {
        return None;
    }
    // panic しても印を戻す
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            IN_DEHYPHEN.with(|c| c.set(false));
        }
    }
    let _reset = Reset;
    dehyphen::candidates(name).into_iter().filter(|c| c != name).find_map(|c| {
        let mut r = parse(&c).ok()?;
        r.name = name.to_string();
        r.warnings.push(format!("read with hyphens restored as `{c}`"));
        Some(r)
    })
}

/// 解決できなかった R/S があるか。
fn unresolved_rs(r: &ParseResult) -> bool {
    r.structure.components.iter().any(|c| c.stereo.iter().any(|d| matches!(d, structure::StereoDescriptor::Unresolved { text, .. } if text == "R" || text == "S")))
}

/// 1 原子だけの化学種 (`dihydridoplatinum`, `(14O)oxygen`)。`whole` なら名前全体、そうでなければ
/// `;` で区切った成分のうち 1 原子のものを別に読み、残りをふつうに読んで合わせる。
fn parse_mononuclear(name: &str, whole: bool) -> Option<ParseResult> {
    // 質量数も電荷もない元素名 (`oxygen`, `iron`) は、これまでどおりの読み方が先
    let read = |t: &str| mononuclear::read(t, !whole);
    let parts: Vec<&str> = name.split(';').collect();
    if whole && parts.len() > 1 {
        return None;
    }
    let (rest, atoms): (Vec<&str>, Vec<structure::Atom>) = parts.iter().fold(Default::default(), |mut acc: (Vec<&str>, Vec<_>), t| {
        match read(t) {
            Some(a) => acc.1.push(a),
            None => acc.0.push(t),
        }
        acc
    });
    if atoms.is_empty() {
        return None;
    }
    let mut r = if rest.is_empty() {
        ParseResult {
            name: String::new(),
            normalized: name.trim().to_string(),
            ast: Default::default(),
            structure: Default::default(),
            features: vec![],
            dialects: DialectSet::ALL,
            warnings: vec![],
        }
    } else {
        parse_single(&rest.join(";")).ok()?
    };
    r.name = name.to_string();
    // ふつうに読んでも同じ原子なら、方言の情報 (`phosphane`) があるそちらを使う
    if let (true, [a]) = (whole, &atoms[..]) {
        let same = |s: &Structure| matches!(&s.components[..], [c] if c.count == 1 && matches!(&c.atoms[..],
            [b] if (&b.element, b.isotope, b.charge, b.hydrogens) == (&a.element, a.isotope, a.charge, a.hydrogens)));
        if let Some(p) = parse_single(name).ok().filter(|p| same(&p.structure)) {
            return Some(p);
        }
    }
    for a in atoms {
        r.structure.components.push(structure::Component { atoms: vec![a], count: 1, ..Default::default() });
    }
    Some(r)
}

/// 置換基の名前だけの成分 (`(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl`, `...; boron`) をラジカルとして読む。
fn parse_radical(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    if !lc.split(';').any(|p| ["yl", "ylidene", "ylidyne", "boron", "carbon", "phosphorus", "arsenic"].iter().any(|e| p.trim_end_matches([' ', ')', ']', '}']).ends_with(e))) {
        return None;
    }
    build::RADICALS.with(|c| c.set(true));
    let r = parse_single(name);
    build::RADICALS.with(|c| c.set(false));
    r.ok()
}

/// CAS `Phosphorothioic acid, O,O-diethyl ester, O-ester with 3-hydroxycumarin`, `Carbonic acid, methyl ester,
/// ester with 4'-hydroxyacetanilide`, `..., S-ester with 2-mercaptoacetamide`: 前半の酸 (の残りの酸の OH) と後半の
/// 化合物のただ 1 つの OH (S-ester なら SH) でエステルを作る。酸の側の O (S) を外し、後半の O (S) に付ける。
fn parse_ester_with(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    let (k, kw, het) = [(", o-ester with ", "O"), (", s-ester with ", "S"), (", ester with ", "O")]
        .iter()
        .filter_map(|(w, h)| lc.rfind(w).map(|k| (k, w.len(), *h)))
        .max_by_key(|x| x.0)?;
    let (acid_name, x_name) = (&name[..k], &name[k + kw..]);
    if x_name.contains(", ") {
        return None;
    }
    let a = parse(acid_name).ok()?;
    let x = parse(x_name).ok()?;
    if a.structure.components.len() != 1 || x.structure.components.len() != 1 {
        return None;
    }
    // `Glutaric acid, 3-mercapto-, diethyl ester, S-ester with O,O-diethyl phosphorothioate`: 後半が酸
    let (comp, a, x) = match ester_join(&a.structure.components[0], &x.structure.components[0], het) {
        Some(c) => (c, a, x),
        None => (ester_join(&x.structure.components[0], &a.structure.components[0], het)?, x, a),
    };
    let mut r = x;
    r.name = name.to_string();
    r.structure.components = vec![comp];
    r.warnings.extend(a.warnings);
    r.warnings.push(format!("joined '{acid_name}' as an {het}-ester of '{x_name}'"));
    Some(r)
}

/// 酸 `ac` の OH (O-, S-ester なら SH) と `xc` のただ 1 つの OH (SH) でエステルにする。
fn ester_join(ac: &structure::Component, xc: &structure::Component, het: &str) -> Option<structure::Component> {
    ester_join_at(ac, xc, het, None)
}

/// `ester_join` で、後半の OH (SH) を `site` に決めたもの。
fn ester_join_at(ac: &structure::Component, xc: &structure::Component, het: &str, site: Option<usize>) -> Option<structure::Component> {
    use structure::{Bond, BondOrder, StereoDescriptor};
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 酸の OH / O- (S-ester なら SH / S- も): 中心原子 (C, P, S) に単結合で、中心は =O か =S を持つ
    let find_site = |el: &str| (0..ac.atoms.len()).find(|&i| {
        let at = &ac.atoms[i];
        let el_ok = at.element == el;
        let n = nb(ac, i);
        el_ok && (at.hydrogens == 1 && at.charge == 0 || at.hydrogens == 0 && at.charge == -1) && n.len() == 1 && n[0].1 == BondOrder::Single && {
            let c = n[0].0;
            matches!(ac.atoms[c].element.as_str(), "C" | "P" | "S" | "N") && nb(ac, c).iter().any(|&(o, ord)| ord == BondOrder::Double && matches!(ac.atoms[o].element.as_str(), "O" | "S"))
        }
    });
    // S-ester: 酸の SH (S-) を外す。チオ酸 (`phosphorothioic acid`) で単結合の S がなければ =S を =O にして OH を外す
    // (CAS: 成分の S が酸の S の代わり。`P(=O)(OEt)2-S-R`)
    let mut ac = ac.clone();
    let acid_site = if het == "S" {
        match find_site("S") {
            Some(i) => i,
            None => {
                let i = find_site("O")?;
                let c = nb(&ac, i)[0].0;
                let dbl = nb(&ac, c).into_iter().find(|&(o, ord)| ord == BondOrder::Double && ac.atoms[o].element == "S").map(|x| x.0)?;
                ac.atoms[dbl].element = "O".into();
                i
            }
        }
    } else {
        find_site("O")?
    };
    let ac = &ac;
    let center = nb(ac, acid_site)[0].0;
    // 後半のただ 1 つの OH (SH): 炭素に付いたもの
    let sites: Vec<usize> = (0..xc.atoms.len())
        .filter(|&i| xc.atoms[i].element == het && xc.atoms[i].hydrogens == 1 && xc.atoms[i].charge == 0 && {
            let n = nb(xc, i);
            n.len() == 1 && xc.atoms[n[0].0].element == "C" && !nb(xc, n[0].0).iter().any(|&(o, ord)| ord == BondOrder::Double && xc.atoms[o].element == "O")
        })
        .collect();
    let xs = match site {
        Some(x) => x,
        None if sites.len() == 1 => sites[0],
        None => return None,
    };
    // 成分を合わせる: 後半の原子のあとに酸の原子 (acid_site は除く)
    let mut comp = xc.clone();
    comp.atoms[xs].hydrogens = 0;
    let off = comp.atoms.len();
    let map = |i: usize| -> usize { if i < acid_site { off + i } else { off + i - 1 } };
    for (i, at) in ac.atoms.iter().enumerate() {
        if i != acid_site {
            comp.atoms.push(at.clone());
        }
    }
    for b in &ac.bonds {
        if b.a == acid_site || b.b == acid_site {
            continue;
        }
        comp.bonds.push(Bond { a: map(b.a), b: map(b.b), order: b.order });
    }
    comp.bonds.push(Bond { a: xs, b: map(center), order: BondOrder::Single });
    for st in &ac.stereo {
        let refs = |i: usize| i == acid_site;
        let s2 = match st {
            StereoDescriptor::Tetrahedral { atom, cip, mode } if !refs(*atom) => StereoDescriptor::Tetrahedral { atom: map(*atom), cip: *cip, mode: *mode },
            StereoDescriptor::DoubleBond { a, b, cip, cis_trans } if !refs(*a) && !refs(*b) => StereoDescriptor::DoubleBond { a: map(*a), b: map(*b), cip: *cip, cis_trans: cis_trans.clone() },
            StereoDescriptor::RingRelative { a, b, cis } if !refs(*a) && !refs(*b) => StereoDescriptor::RingRelative { a: map(*a), b: map(*b), cis: *cis },
            StereoDescriptor::Unresolved { .. } => st.clone(),
            _ => return None,
        };
        comp.stereo.push(s2);
    }
    Some(comp)
}

/// `4,4'-Azobisbenzoic acid`, `4,4'-methylenebisphenol`, `N,N'-ethylenebisbenzenesulfonamide` (括弧のない乗法名):
/// bis/tris の後の母体を括弧に入れて読む (`4,4'-azobis(benzoic acid)`)
fn parse_unbracketed_mult(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    // `Tetraethyl carbonylbisphosphonate`, `methylenebisphosphonic acid`: 最後の語 (陰イオン・酸) の bis の後を括る
    {
        let (w0, acid) = match lc.strip_suffix(" acid") {
            Some(h) => (h.rfind(' ').map_or(0, |k| k + 1), true),
            None => (lc.rfind(' ').map_or(0, |k| k + 1), false),
        };
        let w = &lc[w0..];
        if (acid || w.ends_with("ate")) && !w.contains('(') {
            for m in ["tris", "bis"] {
                if let Some(k) = w.find(m) {
                    let pre = &w[..k];
                    if k > 2 && (pre.ends_with("yl") || pre.ends_with("ylene") || pre.ends_with("ylidene") || pre.ends_with("oxy") || pre.ends_with("imino")) {
                        let st = w0 + k + m.len();
                        let cand = format!("{}({})", &name[..st], &name[st..]);
                        if let Ok(mut r) = parse_single(&cand) {
                            r.name = name.to_string();
                            r.warnings.push("read an unbracketed multiplied parent".into());
                            return Some(r);
                        }
                    }
                }
            }
        }
    }
    let first_end = lc.find(' ').unwrap_or(lc.len());
    let dash = lc.find('-')?;
    if !lc[..dash].contains('\'') || dash >= first_end {
        return None;
    }
    for m in ["tris", "bis"] {
        let mut from = dash + 1;
        while let Some(k) = lc[from..first_end].find(m).map(|x| x + from) {
            from = k + 1;
            let st = k + m.len();
            if st >= first_end || !lc.as_bytes()[st].is_ascii_lowercase() || !lc.as_bytes()[k - 1].is_ascii_alphabetic() {
                continue;
            }
            let rest = &name[first_end..];
            let (inner_end, tail) = match rest.strip_prefix(" acid").or_else(|| rest.strip_prefix(" Acid")) {
                Some(t) => (first_end + 5, t),
                None => (first_end, rest),
            };
            let cand = format!("{}({}){}", &name[..st], &name[st..inner_end], tail);
            if let Ok(mut r) = parse_single(&cand) {
                r.name = name.to_string();
                r.warnings.push("read an unbracketed multiplied parent".into());
                return Some(r);
            }
        }
    }
    None
}

/// `Cyclohexylmethyl-(4-(4-thiazolylmethoxy)phenyl) ketone`: 官能種類名の前の 2 つの基がハイフンで
/// つながったもの。`yl-` の所で語を分けて読めればそれ (分け目は 1 つ)。
fn parse_split_class(name: &str) -> Option<ParseResult> {
    const CLASS: &[&str] = &[" ketone", " ether", " sulfide", " sulfone", " sulfoxide"];
    let lc = name.to_ascii_lowercase();
    let cw = CLASS.iter().find(|c| lc.ends_with(*c))?;
    let head = &name[..name.len() - cw.len()];
    if head.contains(' ') || head.contains(';') || head.contains(',') && head.contains(", ") {
        return None;
    }
    let b = head.as_bytes();
    let mut depth = 0i32;
    for i in 0..b.len() {
        // `4-Butylphenyl(difluoromethyl) ether`, `Trifluoromethyl(4-phenoxybutyl) ketone`: 末尾までの括弧の基は 2 つ目の基
        if depth == 0 && matches!(b[i], b'(' | b'[') && i >= 2 && &lc[i - 2..i] == "yl" && closes_at_end(b, i) {
            let inner = &head[i + 1..head.len() - 1];
            let split = format!("{} {}{}", &head[..i], inner, cw);
            if let Ok(mut r) = parse_single(&split) {
                r.name = name.to_string();
                r.warnings.push("read a bracketed second group as a separate word".into());
                return Some(r);
            }
        }
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i >= 2 && &lc[i - 2..i] == "yl" && i + 1 < b.len() && !lc[i + 1..].starts_with("yl") => {
                // 後ろが基の名前で始まる (`2-...`, `p-...`, 英字) ときだけ。`-1-yl` のような位置番号の続きは除く
                // PubChem は `Cyclopentyl-2,5-dimethylphenyl ketone` を 1 つの基 (対称のケトン) と読むので、
                // 分けるのは後ろが括弧の基 (`Cyclohexylmethyl-(4-...phenyl) ketone`) のときだけ
                if b[i + 1] != b'(' {
                    continue;
                }
                let split = format!("{} {}{}", &head[..i], &head[i + 1..], cw);
                if let Ok(mut r) = parse_single(&split) {
                    r.name = name.to_string();
                    r.warnings.push("read with a hyphen as a word break".into());
                    return Some(r);
                }
            }
            _ => {}
        }
    }
    None
}

/// `b[open]` の括弧が文字列の最後で閉じる。
fn closes_at_end(b: &[u8], open: usize) -> bool {
    let mut depth = 0i32;
    for (k, &c) in b.iter().enumerate().skip(open) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return k == b.len() - 1;
                }
            }
            _ => {}
        }
    }
    false
}

fn parse_joined(name: &str) -> Option<ParseResult> {
    let spaces: Vec<usize> = name.match_indices(' ').map(|(i, _)| i).collect();
    if spaces.is_empty() || spaces.len() > 8 || name.contains(';') || name.contains(", ") {
        return None;
    }
    for &i in &spaces {
        let (a, b) = (&name[..i], &name[i + 1..]);
        // 語の頭が小文字か数字 (`carboxylic acid`, `anthracene`) で、前の語が完結した名前の終わりでないもの
        if !b.starts_with(|c: char| c.is_ascii_lowercase()) {
            continue;
        }
        // 官能種類命名の語 (`methyl ketone`, `ethyl ether`) を含む名前は詰めない
        const CLASS: &[&str] = &["ether", "ketone", "alcohol", "ester", "anhydride", "sulfide", "sulfone", "sulfoxide", "oxime", "hydrazone", "glycolate", "amine", "ate"];
        let lc = name.to_ascii_lowercase();
        if lc.split(' ').skip(1).any(|w| CLASS.iter().any(|c| w == *c || *c == "ate" && w.ends_with("ate") && !w.starts_with("carbox"))) {
            continue;
        }
        // 前の語が接頭語だけ (`dinitro`, `hydroxyimino`, `phenoxybutoxy`) なら位置が書かれていないので詰めない
        let last_a = a.rsplit(' ').next().unwrap_or(a).to_ascii_lowercase();
        if !last_a.contains(|c: char| c.is_ascii_digit()) && ["o", "oxy", "yl", "ino"].iter().any(|x| last_a.ends_with(x)) {
            continue;
        }
        let joined = format!("{a}{b}");
        if let Ok(mut r) = parse_single(&joined) {
            r.name = name.to_string();
            r.warnings.push("read with a space removed".into());
            return Some(r);
        }
    }
    None
}

/// 空白で区切った語を、それぞれ単独で読める化合物名のまとまりに分ける (まとまりの少ない順)。
fn parse_mixture(name: &str) -> Option<ParseResult> {
    if name.contains(',') || name.contains(';') {
        return None;
    }
    // 語の位置 (バイト)
    let mut words: Vec<(usize, usize)> = vec![];
    let mut st = None;
    for (i, c) in name.char_indices() {
        if c == ' ' {
            if let Some(s0) = st.take() {
                words.push((s0, i));
            }
        } else if st.is_none() {
            st = Some(i);
        }
    }
    if let Some(s0) = st {
        words.push((s0, name.len()));
    }
    let n = words.len();
    if !(2..=6).contains(&n) {
        return None;
    }
    // 括弧が語をまたぐなら分けない
    let balanced = |t: &str| t.chars().map(|c| matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32).sum::<i32>() == 0;
    let mut memo: std::collections::HashMap<(usize, usize), Option<ParseResult>> = Default::default();
    let mut one = |a: usize, b: usize| -> Option<ParseResult> {
        memo.entry((a, b))
            .or_insert_with(|| {
                let t = &name[words[a].0..words[b - 1].1];
                if !balanced(t) {
                    return None;
                }
                let r = parse_single(t).ok()?;
                // 置換基だけの語 (`ethyl`) や陰イオン・陽イオンだけの語は成分にしない
                (r.structure.components.iter().all(|c| c.charge() == 0) && !r.structure.components.is_empty()).then_some(r)
            })
            .clone()
    };
    // 語の間 (n-1 か所) の区切り方。まとまりの少ない順 (最大 4 つ)
    let mut masks: Vec<u32> = (1..1u32 << (n - 1)).filter(|m| m.count_ones() <= 3).collect();
    masks.sort_by_key(|m| m.count_ones());
    for m in masks {
        let bounds: Vec<usize> = std::iter::once(0).chain((1..n).filter(|g| m & (1 << (g - 1)) != 0)).chain(std::iter::once(n)).collect();
        let k = bounds.len() - 1;
        let Some(parts) = bounds.windows(2).map(|w| one(w[0], w[1])).collect::<Option<Vec<ParseResult>>>() else { continue };
        let mut out = parts[0].clone();
        out.name = name.to_string();
        for (j, r) in parts.iter().enumerate().skip(1) {
            let off = name[..words[bounds[j]].0].chars().count();
            out.normalized.push(' ');
            out.normalized.push_str(&r.normalized);
            out.ast.parts.extend(r.ast.parts.iter().cloned());
            out.structure.components.extend(r.structure.components.iter().cloned());
            out.features.extend(r.features.iter().cloned().map(|mut f| {
                f.span = f.span.start + off..f.span.end + off;
                f
            }));
            out.warnings.extend(r.warnings.iter().cloned());
        }
        out.warnings.push(format!("read as a mixture of {k} compounds (AST spans are relative to each compound)"));
        out.dialects = dialect::overall(&out.features);
        return Some(out);
    }
    None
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
                        && build::HYDRO_ON_DIVALENT.with(|c| c.get())) =>
        {
            let mut res = Err(e);
            for k in 1..6 {
                build::fusion::ALT_NUMBERING.with(|c| c.set(k));
                let r = build::build(&parsed);
                build::fusion::ALT_NUMBERING.with(|c| c.set(0));
                if let Ok(b) = r {
                    res = Ok(b);
                    break;
                }
                if matches!(&r, Err(BuildError::Locant(x)) if x.starts_with("no alternative")) {
                    break;
                }
            }
            res?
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
            build::fusion::ALT_NUMBERING.with(|c| c.set(k));
            let r = build::build(&parsed);
            build::fusion::ALT_NUMBERING.with(|c| c.set(0));
            match r {
                Ok(b) if !ring_sulfoxide(&b.structure) => {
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
    if let Some((elem, q, mult)) = metal_salt {
        metal_salt_components(&mut built, elem, q, mult, ratio.take())?;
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
fn metal_salt_components(built: &mut build::Built, elem: &str, q: i8, mult: u32, ratio: Option<Vec<u32>>) -> Result<(), BuildError> {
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
    comps.push(structure::Component {
        atoms: vec![structure::Atom { element: elem.to_string(), isotope: None, charge: q, hydrogens: 0, radical: 0, lambda: None }],
        count: n_metal,
        ..Default::default()
    });
    Ok(())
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
        fn cyc(a: usize, path: &mut Vec<usize>, adj: &[Vec<usize>]) -> bool {
            let last = *path.last().unwrap();
            if path.len() == 5 {
                return adj[last].contains(&a);
            }
            for &y in &adj[last] {
                if !path.contains(&y) {
                    path.push(y);
                    if cyc(a, path, adj) {
                        return true;
                    }
                    path.pop();
                }
            }
            false
        }
        (0..n).any(|a| c.atoms[a].element == "C" && !unsat[a] && adj[a].len() >= 2 && cyc(a, &mut vec![a], &adj))
    })
}
