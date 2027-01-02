//! 名前の文字列の組み立て: 倍数詞、括弧、アルファベット順、ハイフン。

use crate::loc::Loc;

/// 置換基の名前。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sub {
    pub text: String,
    /// 括弧なしで `di…`, `…oxy` に使える (置換されていない・ロカントのない基)。
    pub simple: bool,
    /// アシル基なら `…amido` の形 (`acetyl` → `acetamido`)。
    pub amido: Option<String>,
    /// 置換されていないが、括弧の要る基 (`propan-2-yl`)。`di(propan-2-yl)` と書く (P-16.3.4)。
    pub unit: bool,
}

impl Sub {
    pub fn simple(t: &str) -> Sub {
        Sub { text: t.into(), simple: true, amido: None, unit: false }
    }

    pub fn complex(t: String) -> Sub {
        Sub { text: t, simple: false, amido: None, unit: false }
    }

    /// 後ろに `oxy` などを続けるときの形。
    pub fn enc(&self) -> String {
        // `[(2H3)methyl]sulfanyl`
        if self.simple && !labelled(&self.text) {
            self.text.clone()
        } else {
            wrap(&self.text)
        }
    }
}

/// 置換基の位置 (`N`, `N'`, `2`)。
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum At {
    /// ロカントなし (1 原子の母体)
    None,
    Tag(String),
    Loc(Loc),
}

/// 名前の最後の括弧の中身 (`…bis[(R)-2-methylpropane-2-sulfinamide]`)。括弧で終わらなければ None。
pub(crate) fn last_group(t: &str) -> Option<&str> {
    let body = t.strip_suffix([']', ')', '}'])?;
    let mut depth = 0;
    for (i, c) in body.char_indices().rev() {
        match c {
            ']' | ')' | '}' => depth += 1,
            '[' | '(' | '{' if depth == 0 => return Some(&body[i + 1..]),
            '[' | '(' | '{' => depth -= 1,
            _ => {}
        }
    }
    None
}

/// 中身の括弧の深さを見て次の括弧で囲む。環の記述子 (`[4,5-b]`, `[2.2.1]`) は数えない。
pub fn wrap(t: &str) -> String {
    let b = t.as_bytes();
    let mut depth = 0usize;
    let mut max = 0usize;
    let mut stack: Vec<bool> = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => {
                let close = match c {
                    b'(' => ')',
                    b'[' => ']',
                    _ => '}',
                };
                let inner = t[i + 1..].split(close).next().unwrap_or("");
                let desc = !inner.chars().any(|c| c.is_ascii_alphabetic() && !matches!(c, 'a'..='z'))
                    && !inner.split(|c: char| !c.is_ascii_alphabetic()).any(|w| w.len() > 1);
                // 立体記述子 (`(2R)`, `(E)`) は 1 段に数える (`[(1R)-1-phenylethyl]`)
                // 擬不斉の `(1r,4r)` も
                let count = !desc || c == b'(' && inner.split(',').all(|w| w.ends_with(['r', 's']) && w[..w.len() - 1].bytes().all(|c| c.is_ascii_digit()));
                // 環集合とスピロの角括弧も名前の一部 (`([1,1'-biphenyl]-4-yl)methanamine`)
                let ring = c == b'[' && (t[..i].ends_with("spiro") || t[i + 1..].trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | ':' | '\'' | 'a'..='c')).strip_prefix('-').is_some_and(|x| crate::assembly::COUNT.iter().any(|w| x.starts_with(w)) && !x.starts_with("tert-") && !["bis(", "bis[", "bis{"].iter().any(|w| x.starts_with(w))));
                let count = count && !ring;
                stack.push(count);
                if count {
                    depth += 1;
                    max = max.max(depth);
                }
            }
            b')' | b']' | b'}' => {
                if stack.pop() == Some(true) {
                    depth -= 1;
                }
            }
            _ => {}
        }
    }
    match max % 3 {
        0 => format!("({t})"),
        1 => format!("[{t}]"),
        _ => format!("{{{t}}}"),
    }
}

pub fn di(n: usize) -> String {
    match n {
        0 | 1 => String::new(),
        _ => name2struct::lexicon::BASIC_MULT.iter().find(|x| x.1 == n as u32).map(|x| x.0.to_string()).unwrap_or_else(|| format!("{}a", name2struct::lexicon::stem(n as u32))),
    }
}

pub fn bis(n: usize) -> String {
    match n {
        0 | 1 => String::new(),
        2 => "bis".into(),
        3 => "tris".into(),
        _ => format!("{}kis", di(n)),
    }
}

/// 同じ基 `s` が `n` (2 以上) 個あるときの綴り (P-16.3.4〜6)。`next`: ロカントなしの 2 つ目以降の基
/// (`ethyldi(methyl)phosphane`)。
pub fn times(n: usize, s: &Sub, next: bool) -> String {
    let t = s.text.as_str();
    // `disulfanyl` は S-S、`diphosphanyl` は P-P の基の名前
    const CHAINY: &[&str] = &[
        "sulfanyl", "selanyl", "tellanyl", "phosphanyl", "arsanyl", "stibanyl", "boranyl", "silanyl", "sulfanylidene", "selanylidene", "tellanylidene", "phosphanylidene", "silanylidene", "boranylidene", "disulfanyl", "trisulfanyl", "hydrazinyl", "diazenyl", "azaniumyl", "azanidyl",
    ];
    // `di[(9Z)-octadec-9-enoate]`: 立体記述子だけが付いた、置換されていない基
    if let Some((d, rest)) = t.strip_prefix('(').and_then(|x| x.split_once(")-")).filter(|_| s.unit) {
        let ez = d.split(',').all(|x| x.trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, '\'' | 'a'..='d')).len() == 1 && x.ends_with(['E', 'Z', 'R', 'S', 'r', 's']));
        if ez && !multiplied_other(rest) {
            return format!("{}{}", di(n), wrap(t));
        }
    }
    // `di[(13C)methyl]`
    if s.simple && labelled(t) {
        return format!("{}{}", di(n), wrap(t));
    }
    if t != "hydrazinyl" && CHAINY.iter().any(|c| t.ends_with(c)) || t.ends_with("asulfanyl") || t.starts_with('(') {
        return format!("{}{}", bis(n), wrap(t));
    }
    if s.simple {
        // `tridecyl` は炭素 13 個の基なので `tri(decyl)`、`didodecyl` も `di(dodecyl)`
        return match t {
            _ if next || ["dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec"].iter().any(|w| t.starts_with(w)) => format!("{}{}", di(n), wrap(t)),
            _ if t.starts_with("tert-") => format!("{}-{t}", di(n)),
            _ => format!("{}{t}", di(n)),
        };
    }
    if s.unit && !multiplied_other(t) {
        return format!("{}{}", di(n), wrap(t));
    }
    format!("{}{}", bis(n), wrap(t))
}

/// `di` を付けると別の環の名前に見えるもの: `dioxolane`, `dibenzo…`, `ditriazole` (P-16.3.6)。
pub fn multiplied_other(t: &str) -> bool {
    if t.contains("cyclo[") || t.starts_with("spiro[") {
        return false;
    }
    let word = t.trim_start_matches(|c: char| !c.is_ascii_lowercase());
    const A: &[&str] = &["ox", "az", "thiad", "thiaz", "thiol", "thiir", "thiet", "thian", "thiep", "dith", "diox", "diaz", "tri", "tetr", "pent", "sel", "tell", "phosph", "ars", "stib", "sil", "germ", "stann", "bor", "benz", "di"];
    // 縮合の記述子 (`thieno[2,3-b]`)
    let fused = t.split('[').skip(1).any(|x| x.split(']').next().is_some_and(|d| d.contains(|c: char| c.is_ascii_lowercase()) && !["-bi", "-ter", "-quater"].iter().any(|w| d.contains(w))));
    fused || A.iter().any(|p| word.starts_with(p)) && !word.starts_with("selenophen") && !word.starts_with("tellurophen") && !word.starts_with("tetraphen-")
}

/// 並べ替えの鍵: 記述子・ロカント・括弧を除いた文字。`tert` は数えない。
pub fn alpha_key(t: &str) -> String {
    let t = t.replace("tert-", "").replace("lambda", "");
    let mut out = String::new();
    let b: Vec<char> = t.chars().collect();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c == '(' {
            // `(2R,3S)-`, `(E)-`
            if let Some(k) = b[i..].iter().position(|&x| x == ')') {
                let inner: String = b[i + 1..i + k].iter().collect();
                if !inner.is_empty() && inner.chars().any(|c| matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's')) && inner.chars().all(|c| c.is_ascii_digit() || matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's' | ',' | '\'' | 'a'..='d')) {
                    i += k + 1;
                    continue;
                }
            }
        }
        if c.is_ascii_lowercase() {
            // `4a-`, `[b]` のような 1 文字は飛ばす
            let prev = i > 0 && b[i - 1].is_ascii_alphanumeric();
            let next = i + 1 < b.len() && b[i + 1].is_ascii_lowercase();
            if prev && b[i - 1].is_ascii_lowercase() || next {
                out.push(c);
            }
        }
        i += 1;
    }
    out
}

thread_local! {
    /// [`tie_key`] を使うか。明示の書き方 (`Options::full`) では位置の順にして、別の番号付けも試す。
    pub static TIES: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

/// 文字の同じ名前を比べる鍵 (P-45.5): 先頭から順に、ロカントのないほう、小さいロカントのほうが先。
/// `1-[(cyclohexylmethoxy)methyl]-4-{[4-(…)cyclohexyl]methyl}cyclohexane`。立体の記述子は見ない。
pub fn number_key(t: &str) -> Vec<(bool, u32)> {
    let b: Vec<char> = t.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == '(' {
            if let Some(k) = b[i..].iter().position(|&x| x == ')') {
                let x = &b[i + 1..i + k];
                // `tetraconta-1(37),2,4`: 括弧の中のロカントは後で比べるもの (P-31.1.4.2.4)
                if i > 0 && b[i - 1].is_ascii_digit() && !x.is_empty() && x.iter().all(|c| c.is_ascii_digit()) {
                    i += k + 1;
                    continue;
                }
                if x.iter().any(|c| matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's')) && x.iter().all(|c| c.is_ascii_digit() || matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's' | ',' | '\'' | 'a'..='d')) {
                    i += k + 1;
                    continue;
                }
            }
        }
        let from = i;
        let mut n = 0u32;
        while i < b.len() && b[i].is_ascii_digit() {
            n = n.saturating_mul(10).saturating_add(b[i] as u32 - 48);
            i += 1;
        }
        if i > from {
            out.push((true, n));
            continue;
        }
        if b[i].is_ascii_lowercase() {
            out.push((false, b[i] as u32));
        }
        i += 1;
    }
    out
}

/// 英数字が同じ名前の順 (P-14.6): 文字と数字、`{`, `[`, `(`, `.`, `,`, `;`, `:`, `-` の順
/// (`3-[amino(methyl)silyl]-3-[(aminomethyl)silyl]`)。
fn marks(t: &str) -> Vec<(usize, char)> {
    t.chars().map(|c| ("{[(.,;:-".find(c).map_or(0, |i| i + 1), c)).collect()
}

/// 文字の同じ接頭語を並べる鍵 (P-14.5.2, P-14.5.3): 中のロカントの小さいもの、
/// 次に立体の記述子 (R, r, Z が先)。`6-(1-chloroethyl)-5-(2-chloroethyl)-`。
fn tie_key(t: &str) -> (Vec<(bool, u32, usize)>, Vec<u8>) {
    if !TIES.get() {
        return (Vec::new(), Vec::new());
    }
    let b: Vec<char> = t.replace("lambda", "").chars().collect();
    let (mut locs, mut st) = (Vec::new(), Vec::new());
    let mut i = 0;
    while i < b.len() {
        if b[i] == '(' {
            if let Some(k) = b[i..].iter().position(|&x| x == ')') {
                let x = &b[i + 1..i + k];
                if x.iter().any(|c| matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's')) && x.iter().all(|c| c.is_ascii_digit() || matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's' | ',' | '\'' | 'a'..='d')) {
                    st.extend(x.iter().filter_map(|c| match c {
                        'R' | 'r' | 'Z' => Some(0),
                        'S' | 's' | 'E' => Some(1),
                        _ => None,
                    }));
                    i += k + 1;
                    continue;
                }
            }
        }
        let from = i;
        let mut n = 0u32;
        while i < b.len() && b[i].is_ascii_digit() {
            n = n.saturating_mul(10).saturating_add(b[i] as u32 - 48);
            i += 1;
        }
        // 文字のロカント N, O, S は数字より小さい
        let letter = from == i && matches!(b[i], 'N' | 'O' | 'S' | 'P') && b.get(i + 1).is_some_and(|c| matches!(c, '-' | ',' | '\''));
        i = i.max(from + 1);
        if from + 1 < i || b[from].is_ascii_digit() || letter {
            let p = b[i..].iter().take_while(|c| **c == '\'').count();
            locs.push((!letter, n, p));
            i += p;
        }
    }
    (locs, st)
}

/// 立体の記述子を除いた文字 (`(2E)-but-2-en-1-yl` → `but-2-en-1-yl`)。
pub fn flat(t: &str) -> String {
    let mut out = String::new();
    let mut rest = t;
    while let Some(i) = rest.find('(') {
        out.push_str(&rest[..i]);
        rest = &rest[i..];
        let k = rest.find(')').unwrap_or(0);
        let x = &rest[1.min(k)..k];
        let mark = x.contains(['R', 'S', 'E', 'Z', 'r', 's']) && x.chars().all(|c| c.is_ascii_digit() || matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's' | ',' | '\'' | 'a'..='d'));
        if mark {
            rest = rest[k + 1..].strip_prefix('-').unwrap_or(&rest[k + 1..]);
        } else {
            out.push('(');
            rest = &rest[1..];
        }
    }
    out + rest
}

/// ハイフンを補ってつなぐ (後ろがロカントか `s-indacene` の `s-`, `as-` で始まるときだけ)。
pub fn glue(a: &mut String, b: &str) {
    if b.is_empty() {
        return;
    }
    let c = b.chars().next().unwrap();
    let locant = c.is_ascii_digit() || c.is_ascii_uppercase() || b.starts_with("s-") || b.starts_with("as-");
    if !a.is_empty() && !a.ends_with(['-', ' ']) && locant {
        a.push('-');
    }
    a.push_str(b);
}

/// 語幹に接尾語を付ける。母音で始まる接尾語の前では語幹の終わりの e を落とす。
pub fn attach(stem: &str, locs: &str, word: &str) -> String {
    // 倍数詞 `octa` の前では落とさない (`cyclooctane-1,2,3,4,5,6,7,8-octol`)
    // 同位体の記述子の後ろの文字を見る (`ethan(18O)amide`)
    let sound = match word.strip_prefix('(').and_then(|w| w.split_once(')')) {
        Some((i, w)) if i.starts_with(|c: char| c.is_ascii_digit()) => w,
        _ => word,
    };
    // `uide` も (`borinan-1-uide`)
    let vowel = sound.starts_with(['a', 'e', 'i', 'o', 'y']) && !sound.starts_with("oct") || sound.starts_with("uid");
    let s = if stem.ends_with('e') && vowel { &stem[..stem.len() - 1] } else { stem };
    // `[2,2'-bipyridin]-4-ol`, `spiro[indole-3,4'-piperidin]-2-one`
    let inner = ["e]", "e)]"].iter().find_map(|e| Some(format!("{}{}", stem.strip_suffix(e)?, &e[1..]))).filter(|_| s == stem && vowel && !stem.ends_with("ylidene]") && !stem.ends_with("ylidene)]"));
    let s = inner.as_deref().unwrap_or(s);
    if locs.is_empty() {
        // `methane-SO-thioperoxol`
        let dash = if word.starts_with(|c: char| c.is_ascii_uppercase()) && !s.is_empty() { "-" } else { "" };
        format!("{s}{dash}{word}")
    } else {
        format!("{s}-{locs}-{word}")
    }
}

/// 同位体の記述子 `(13C,18O2)`。`n`: 同じ基の数。なければ空。
pub fn nuclides(v: &[(String, u16)], n: usize) -> String {
    let mut by: Vec<(&(String, u16), usize)> = Vec::new();
    for x in v {
        match by.last_mut() {
            Some(l) if l.0 == x => l.1 += n,
            _ => by.push((x, n)),
        }
    }
    if by.is_empty() {
        return String::new();
    }
    let t: Vec<String> = by.iter().map(|((el, m), k)| format!("{m}{el}{}", if *k > 1 { k.to_string() } else { String::new() })).collect();
    format!("({})", t.join(","))
}

/// 同位体の記述子の後が置換されていない 1 語の基 (`(2H3)methyl`, `(2-14C)ethyl`, `(35Cl)chloro`)。
pub fn labelled(t: &str) -> bool {
    t.strip_prefix('(').and_then(|x| x.split_once(')')).is_some_and(|(i, w)| is_nuclides(i) && !w.is_empty() && w.bytes().all(|c| c.is_ascii_lowercase()))
}

/// 記述子の中身 (`2-14C`, `2H3`, `N,1-2H2,15N`) か。`(1H-indol-5-yl)` は違う。
fn is_nuclides(x: &str) -> bool {
    let nuclide = |x: &str| {
        let el = x.trim_start_matches(|c: char| c.is_ascii_digit());
        let sym = el.trim_end_matches(|c: char| c.is_ascii_digit());
        el.len() < x.len() && sym.len() <= 2 && sym.starts_with(|c: char| c.is_ascii_uppercase()) && sym[1..].bytes().all(|c| c.is_ascii_lowercase())
    };
    let locant = |x: &str| {
        let x = x.trim_end_matches('\'');
        x.trim_start_matches(|c: char| c.is_ascii_uppercase()).trim_end_matches(|c: char| c.is_ascii_lowercase()).bytes().all(|c| c.is_ascii_digit()) && x.len() <= 4 && !x.is_empty()
    };
    let v: Vec<&str> = x.split(',').collect();
    v.last().is_some_and(|x| nuclide(x.rsplit('-').next().unwrap_or(x)))
        && v.iter().all(|x| match x.split_once('-') {
            Some((l, n)) => locant(l) && nuclide(n),
            None => locant(x) || nuclide(x),
        })
}

/// 倍数詞 + 接尾語 (`tetra` + `ol` → `tetrol`)。
pub fn mult_suffix(n: usize, s: &str) -> String {
    let d = di(n);
    // `propane-1,3-bis(aminium)`
    if n > 1 && (s.ends_with("minium") || matches!(s, "aminide" | "iminide") || s.ends_with("amidium") || s.ends_with("nitrilium") || matches!(s, "ylium" | "olate" | "thiolate" | "selenolate" | "tellurolate") || s.ends_with("peroxolate")) {
        return format!("{}({s})", bis(n));
    }
    if n > 1 && s.ends_with("peroxolate)") {
        return format!("{}{s}", bis(n));
    }
    // `benzene-1,2-bis(dithioperoxol)`, `butanebis(dithioperoxoate)`
    if n > 1 && s.starts_with('(') && s.ends_with("peroxoate)") {
        return format!("{}{s}", bis(n));
    }
    if n > 1 && s.ends_with("peroxol") && s != "peroxol" {
        return format!("{}({s})", bis(n));
    }
    // `butanebis(thioic S-acid)`: `dithioic` は 1 つの基の名前でもある
    if n > 1 && s.starts_with("thio") && !["thiol", "thione", "thial", "thioamide"].iter().any(|w| s.starts_with(w)) {
        return format!("{}({s})", bis(n));
    }
    if d.ends_with('a') && s.starts_with(['a', 'o']) {
        format!("{}{}", &d[..d.len() - 1], s)
    } else {
        format!("{d}{s}")
    }
}

/// 接頭語の列 (同じ名前をまとめ、アルファベット順)。
pub struct Prefixes {
    /// (アルファベット順の鍵, 位置, 基)
    pub items: Vec<(String, Vec<At>, Sub)>,
}

impl Prefixes {
    pub fn new(list: Vec<(At, Sub)>) -> Prefixes {
        let mut items: Vec<(String, Vec<At>, Sub)> = Vec::new();
        for (at, s) in list {
            if let Some(x) = items.iter_mut().find(|x| x.2.text == s.text) {
                x.1.push(at);
            } else {
                items.push((alpha_key(&s.text), vec![at], s));
            }
        }
        // `N1,N'1,N2`: 番号、プライムの順
        let order = |a: &At| match a {
            At::Tag(t) => {
                let num: String = t.chars().filter(|c| c.is_ascii_digit()).collect();
                (t.chars().next(), num.parse().unwrap_or(0u32), t.matches('\'').count())
            }
            _ => (None, 0, 0),
        };
        for x in &mut items {
            x.1.sort_by(|a, b| match (a, b) {
                (At::Tag(_), At::Tag(_)) => order(a).cmp(&order(b)).then_with(|| a.cmp(b)),
                _ => a.cmp(b),
            });
        }
        // `7-(131I)iodo-6-iodo`: 同位体の付いた基が先 (P-82.2.2.1)
        items.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| labelled(&b.2.text).cmp(&labelled(&a.2.text))).then_with(|| tie_key(&a.2.text).cmp(&tie_key(&b.2.text))).then_with(|| (&a.1, marks(&a.2.text)).cmp(&(&b.1, marks(&b.2.text)))));
        Prefixes { items }
    }

    /// 引用順のロカント (比較用)。文字のロカント (`N1`) は数字より小さい (P-14.3.5)。
    fn cited(&self) -> Vec<Loc> {
        let f = |a: &At| match a {
            At::None => None,
            At::Loc(l) => Some(Loc { n: l.n + 100_000, ..l.clone() }),
            At::Tag(t) => {
                let num: String = t.chars().filter(|c| c.is_ascii_digit()).collect();
                Some(Loc { n: num.parse().unwrap_or(0), s: t.chars().filter(|c| c.is_ascii_alphabetic()).collect(), primes: t.matches('\'').count() as u8 })
            }
        };
        self.items.iter().flat_map(|x| x.1.iter()).filter_map(f).collect()
    }

    /// 番号の付け方を選ぶ鍵: ロカントの組が小さく、先に引用する基のロカントが小さい。
    pub fn low(&self) -> (Vec<Loc>, Vec<Loc>) {
        let c = self.cited();
        let mut s = c.clone();
        s.sort();
        (s, c)
    }

    pub fn text(&self, omit: bool) -> String {
        let mut out = String::new();
        // 水素の同位体は接頭語の後に `(N,N'-2H2)`, `trimethyl(2H)silane` (P-82.2.1)
        let heavy = |s: &Sub| ["protio", "deuterio", "tritio"].iter().position(|w| TIES.get() && s.text == *w);
        let mut marks: Vec<String> = Vec::new();
        for (_, ats, s) in &self.items {
            let n = ats.len();
            let locs: Vec<String> = ats
                .iter()
                .filter_map(|a| match a {
                    At::None => None,
                    At::Tag(t) => Some(t.clone()),
                    At::Loc(l) => (!omit).then(|| l.to_string()),
                })
                .collect();
            if let Some(k) = heavy(s) {
                let lead = if locs.is_empty() { String::new() } else { format!("{}-", locs.join(",")) };
                marks.push(format!("{lead}{}H{}", k + 1, if n > 1 { n.to_string() } else { String::new() }));
                continue;
            }
            // `[(2H2)amino]methyl`: 1 原子の母体に付くときは、母体の同位体と紛れない形に
            let bare = ats.iter().all(|a| *a == At::None) && labelled(&s.text) && s.text.split(')').next().is_some_and(|i| i.contains('H') || i.ends_with(|c: char| c == 'C' || c.is_ascii_digit()));
            let body = match n {
                // ロカントなしの 2 つ目以降の単純な基は括弧に入れる (`ethyl(methyl)amino`)
                1 if s.simple && !bare && (!locs.is_empty() || out.is_empty()) => s.text.clone(),
                1 => wrap(&s.text),
                _ => times(n, s, locs.is_empty() && !out.is_empty()),
            };
            if locs.is_empty() {
                out.push_str(&body);
            } else {
                glue(&mut out, &format!("{}-{body}", locs.join(",")));
            }
        }
        if !marks.is_empty() {
            marks.sort_by_key(|x| x.rsplit('-').next().map(str::to_string));
            out.push_str(&format!("({})", marks.join(",")));
        }
        out
    }
}
