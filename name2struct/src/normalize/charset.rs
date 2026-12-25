//! 文字の揺れ (記号・上付き・大文字小文字) を直す。

use super::Normalized;
use super::isotope::in_isotopes;
use super::rewrite::{Piece, assemble, replace_hits};

fn map_char(c: char) -> Option<&'static str> {
    Some(match c {
        '\u{2032}' | '\u{2019}' | '\u{2018}' | '\u{00B4}' | '`' => "'",
        '\u{201C}' | '\u{201D}' => "''",
        // 幅のない空白・BOM は捨てる
        '\u{200B}' | '\u{FEFF}' | '\u{200C}' | '\u{200D}' | '\u{00AD}' => "",
        // `4"-trifluoromethyl` (ASCII の二重引用符を二重プライムに)
        '\u{2033}' | '"' => "''",
        '\u{2034}' => "'''",
        '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2014}' | '\u{2212}'
        | '\u{FE63}' | '\u{FF0D}' => "-",
        '\u{00A0}' | '\u{2009}' | '\u{3000}' | '\t' | '\n' | '\r' => " ",
        '\u{00B7}' | '\u{2022}' | '\u{22C5}' => ".",
        '\u{00B1}' => "+-",
        // 糖の結合 `(1→4)`
        '\u{2192}' | '\u{27F6}' => "->",
        'α' => "alpha",
        'β' => "beta",
        'γ' => "gamma",
        'δ' => "delta",
        'ω' => "omega",
        'ξ' => "xi",
        'Λ' | 'λ' => "lambda",
        '⁰' | '₀' => "0",
        '¹' | '₁' => "1",
        '²' | '₂' => "2",
        '³' | '₃' => "3",
        '⁴' | '₄' => "4",
        '⁵' | '₅' => "5",
        '⁶' | '₆' => "6",
        '⁷' | '₇' => "7",
        '⁸' | '₈' => "8",
        '⁹' | '₉' => "9",
        _ => return None,
    })
}

/// 文字の揺れを ASCII 寄りの形にそろえ、元の文字位置への対応表を作る。
pub(super) fn fold(name: &str) -> Normalized {
    let mut text = String::new();
    let mut to_orig = Vec::new();
    let mut last_space = true; // 先頭の空白を捨てる
    let mut n_chars = 0usize;
    let chars: Vec<char> = name.chars().collect();
    let mut skip = false;
    for (ci, &c) in chars.iter().enumerate() {
        n_chars = ci + 1;
        if std::mem::take(&mut skip) {
            continue;
        }
        let mut buf = [0u8; 4];
        // PubChem の文字化け `|A-D-arabinofuranosyl` (β の崩れ; 参照構造では β が多数)。
        // `|A-Darabino` はハイフンも落ちている
        let bar_a = c == '|' && chars.get(ci + 1) == Some(&'A') && chars.get(ci + 2) == Some(&'-') && matches!(chars.get(ci + 3), Some('D' | 'L'));
        let rep: &str = if bar_a {
            skip = true;
            "beta"
        } else if let Some(r) = map_char(c) {
            r
        } else if ('\u{FF01}'..='\u{FF5E}').contains(&c) {
            // 全角 ASCII
            let a = char::from_u32(c as u32 - 0xFEE0).unwrap_or(c);
            a.encode_utf8(&mut buf)
        } else {
            c.encode_utf8(&mut buf)
        };
        let rep = rep.to_string();
        if rep == " " {
            if last_space {
                continue;
            }
            last_space = true;
        } else {
            last_space = false;
        }
        for _ in 0..rep.len() {
            to_orig.push(ci);
        }
        text.push_str(&rep);
    }
    while text.ends_with(' ') {
        text.pop();
        to_orig.pop();
    }
    fold_lambda_superscripts(&mut text, &mut to_orig);
    fold_element_superscripts(&mut text, &mut to_orig);
    to_orig.push(n_chars);
    Normalized { text, to_orig }
}

/// λ の上付き数字の書き方 `lambda~6~`, `lambda*6*`, `lambda(6)`, `lambda^6`, `lambda{6}` → `lambda6`
fn fold_lambda_superscripts(text: &mut String, to_orig: &mut Vec<usize>) {
    let mut i = 0;
    while let Some(off) = text[i..].find("lambda") {
        let p = i + off + 6;
        let b = text.as_bytes();
        let open = b.get(p).copied();
        let close = match open {
            Some(b'~') => Some(b'~'),
            Some(b'*') => Some(b'*'),
            Some(b'(') => Some(b')'),
            Some(b'{') => Some(b'}'),
            Some(b'^') => None,
            _ => {
                i = p;
                continue;
            }
        };
        let mut q = p + 1;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        if q == p + 1 {
            i = p;
            continue;
        }
        let mut del = vec![p];
        if let Some(c) = close {
            if b.get(q) != Some(&c) {
                i = p;
                continue;
            }
            del.push(q);
        }
        for &d in del.iter().rev() {
            text.remove(d);
            to_orig.remove(d);
        }
        i = p;
    }
}

/// 元素ロカントの上付き `N~1~`, `N~3a~`, `O~2~`, `N^3^` → `N1`, `N3a`, `O2`, `N3`
fn fold_element_superscripts(text: &mut String, to_orig: &mut Vec<usize>) {
    let mut i = 1;
    while i + 2 < text.len() {
        let b = text.as_bytes();
        let c = b[i];
        // `N'~1~` (hydrazide の N') も
        let mut e = i;
        while e > 1 && b[e - 1] == b'\'' {
            e -= 1;
        }
        if (c == b'~' || c == b'^') && b[e - 1].is_ascii_alphabetic() && (b[e - 1].is_ascii_uppercase() || b.get(e.wrapping_sub(2)).is_some_and(|x| x.is_ascii_uppercase())) {
            let mut q = i + 1;
            while q < b.len() && (b[q].is_ascii_alphanumeric() || b[q] == b'\'') {
                q += 1;
            }
            if q > i + 1 && b[i + 1].is_ascii_digit() && b.get(q) == Some(&c) {
                // `N~3A~`: ロカントの文字は小文字
                let low = text[i + 1..q].to_ascii_lowercase();
                text.replace_range(i + 1..q, &low);
                text.remove(q);
                to_orig.remove(q);
                text.remove(i);
                to_orig.remove(i);
                continue;
            }
        }
        i += 1;
    }
}

/// wwPDB の配位子名 `(2~{R},3~{S})-...`, `~{N}-(2-chloranyl-6-methylphenyl)`, `1~{H}-indol`: `~{...}` はイタリック。
/// 中身だけ残す (1 文字の記述子 r/s/n/e/z/h は大文字)
pub(super) fn pdb_italic_braces(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `5,1$l^{6},2-benzoxathiazepin`, `1$l^{4}-benzothiepine`: λ の標記
    if let Some(k) = t.find("$l^{") {
        if let Some(e) = t[k..].find('}').map(|e| e + k) {
            let d = &t[k + 4..e];
            if !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()) {
                let lit = format!("lambda{d}");
                return pdb_italic_braces(n.replaced(k..e + 1, &lit));
            }
        }
    }
    if !t.contains("~{") {
        return n;
    }
    let mut pieces = Vec::new();
    let mut pos = 0;
    let mut lits: Vec<(usize, String)> = Vec::new();
    while let Some(k) = t[pos..].find("~{").map(|k| k + pos) {
        let Some(e) = t[k..].find('}').map(|e| e + k) else { break };
        let inner = &t[k + 2..e];
        let rep = if inner.len() == 1 && "rsnezhRSNEZH".contains(inner) { inner.to_ascii_uppercase() } else { inner.to_string() };
        lits.push((k, rep));
        pieces.push((pos, k, e + 1));
        pos = e + 1;
    }
    let mut out = Vec::new();
    for (i, &(st, k, _)) in pieces.iter().enumerate() {
        out.push(Piece::Src(st..k));
        out.push(Piece::Lit(&lits[i].1, k));
    }
    out.push(Piece::Src(pos..t.len()));
    assemble(&n, &out)
}

/// 大文字小文字の崩れを直す (長さは変えない): `[3,4-D]` の縮合文字、`-YL`, `3AR`, `N~3A~` の
/// ロカント文字、`1h-indole` の指示水素。
pub(super) fn case_fixes(mut n: Normalized) -> Normalized {
    let mut b: Vec<u8> = n.text.clone().into_bytes();
    let len = b.len();
    // PubChem の `3'a` (プライムが文字の前) → `3a'`
    for i in 1..len {
        if !b[i - 1].is_ascii_digit() || b[i] != b'\'' {
            continue;
        }
        let mut j = i;
        while j < len && b[j] == b'\'' {
            j += 1;
        }
        // `2'h-` は小文字の指示水素 (下で 2'H にする)
        if j + 1 < len && matches!(b[j], b'a'..=b'g') && (matches!(b[j + 1], b',' | b'-' | b')' | b'R' | b'S' | b'E' | b'Z' | b'H') || b[j + 1] == b'\'') {
            let letter = b[j];
            b.copy_within(i..j, i + 1);
            b[i] = letter;
        }
    }
    // CAS の丸括弧の縮合記述子 `benzo(b)thiophene`, `thieno(2,3-b)pyridine` → 角括弧
    for i in 1..len {
        // `cyclopenta(c)pyran`, `benz(a)anthracene` も
        if b[i] != b'(' || !matches!(b[i - 1], b'o' | b'a' | b'z' | b't') {
            continue;
        }
        let Some(off) = b[i + 1..].iter().position(|&c| c == b')') else { continue };
        let j = i + 1 + off;
        let inner = std::str::from_utf8(&b[i + 1..j]).unwrap_or("");
        let (nums, letters) = match inner.rsplit_once('-') {
            Some((n, l)) => (Some(n), l),
            None => (None, inner),
        };
        let nums_ok = nums.is_none_or(|n| !n.is_empty() && n.split(',').all(|x| !x.is_empty() && x.trim_end_matches('\'').bytes().all(|c| c.is_ascii_digit())));
        let letters_ok = !letters.is_empty() && letters.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_alphabetic());
        if nums_ok && letters_ok && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b'(' | b'[') && nums.is_some()) {
            b[i] = b'[';
            b[j] = b']';
        }
    }
    // ヘテロ原子のロカントの丸括弧 `pyrido[3,2-b](1,4)benzothiazine`, `(1,2,4)triazolo(4,3-a)pyridine` → 角括弧
    for i in 0..len {
        // (`2H-(1,3)oxazino(5,6-h)quinoline`: 指示水素の後も。後ろが縮合の接頭語のときだけ)
        // `2-(4-iodobenzylidene)(1,3)thiazolo(3,2-a)benzimidazole`: 置換基の括弧の後も (後ろが縮合の接頭語のときだけ)
        let after_hyphen = i > 0 && matches!(b[i - 1], b'-' | b')');
        if b[i] != b'(' || !(i == 0 || matches!(b[i - 1], b'o' | b']' | b' ' | b'[') || after_hyphen) {
            continue;
        }
        let Some(off) = b[i + 1..].iter().position(|&c| c == b')') else { continue };
        let j = i + 1 + off;
        let inner = &b[i + 1..j];
        let ok = inner.len() >= 3 && inner.split(|&c| c == b',').all(|x| x.len() == 1 && x[0].is_ascii_digit());
        // 後ろは環の名前 (縮合の接頭語 `triazolo` か、`benzothiazine` のような語)
        let w = &b[j + 1..];
        let word_end = w.iter().position(|c| !c.is_ascii_lowercase()).unwrap_or(w.len());
        let ring = word_end >= 5
            && (w[..word_end].ends_with(b"o") && b.get(j + 1 + word_end) == Some(&b'[')
                || !after_hyphen && (w[..word_end].ends_with(b"o") || ["benz", "azin", "azol", "azep", "oxin", "thiin", "ine", "ole"].iter().any(|k| w[..word_end].windows(k.len()).any(|x| x == k.as_bytes()))));
        if ok && ring {
            b[i] = b'[';
            b[j] = b']';
        }
    }
    // 縮合記述子: 角括弧の中が数字・コンマ・プライム・ハイフン・コロン・1 文字ずつの英字だけ
    let mut i = 0;
    while i < len {
        if b[i] == b'[' {
            if let Some(off) = b[i + 1..].iter().position(|&c| c == b']') {
                let j = i + 1 + off;
                let inner = &b[i + 1..j];
                let ok = !inner.is_empty()
                    && inner.iter().all(|&c| c.is_ascii_digit() || b",'-:".contains(&c) || c.is_ascii_alphabetic())
                    // `[3,2,1-IJ]`, `[4,3-FG]`: 周辺の辺の文字は 3 つまで続く
                    && inner.windows(4).all(|w| !w.iter().all(|c| c.is_ascii_alphabetic()))
                    && inner.iter().any(|c| c.is_ascii_uppercase());
                // `4-[(hexahydropyrrolo[1,2-A]...)methyl]`: 外側の括弧なら中の記述子を見るため先へ飛ばない
                if ok {
                    for c in &mut b[i + 1..j] {
                        *c = c.to_ascii_lowercase();
                    }
                    i = j;
                }
            }
        }
        i += 1;
    }
    // `-YL`, `-YLIDENE`, `-ONE` など: 大文字だけの接尾語
    const SUFFIX_WORDS: &[&str] = &["ylidene", "ylidyne", "ylene", "yl", "ol", "one", "amine", "amide", "ium", "ide", "ate", "oate", "oic"];
    let mut i = 0;
    while i < len {
        if b[i].is_ascii_uppercase() && i > 0 && matches!(b[i - 1], b'-' | b')' | b']') {
            let mut j = i;
            while j < len && b[j].is_ascii_uppercase() {
                j += 1;
            }
            let word = String::from_utf8_lossy(&b[i..j]).to_ascii_lowercase();
            let lower_follows = j < len && b[j].is_ascii_lowercase();
            if j - i >= 2 && !lower_follows && SUFFIX_WORDS.contains(&word.as_str()) {
                for c in &mut b[i..j] {
                    *c = c.to_ascii_lowercase();
                }
            }
            i = j;
        } else {
            i += 1;
        }
    }
    // ロカントの文字 `3AR`, `3A(1H)`, `N~3A~`, `9AR,`: 数字 + 大文字 A-G + (R|S|区切り)
    for i in 1..len {
        if b[i - 1].is_ascii_digit() && matches!(b[i], b'A'..=b'D' | b'F' | b'G') {
            let before_ok = i < 2 || !b[i - 2].is_ascii_alphabetic();
            // 同位体 `(13C)`, `(18F)`, `(13C2)` はそのまま
            let mut k = i - 1;
            while k > 0 && b[k - 1].is_ascii_digit() {
                k -= 1;
            }
            // `(1-13C)`, `(2,3-13C2)`: ロカントの後ろ
            let mut open = k;
            if open > 0 && b[open - 1] == b'-' {
                open -= 1;
                while open > 0 && (b[open - 1].is_ascii_digit() || matches!(b[open - 1], b',' | b'\'')) {
                    open -= 1;
                }
            }
            let isotope = open > 0 && b[open - 1] == b'(' && b[i + 1..].iter().position(|&c| !c.is_ascii_digit()).is_some_and(|o| matches!(b[i + 1 + o], b')' | b','));
            let before_ok = before_ok && !isotope && !in_isotopes(&b, i);
            let next = b.get(i + 1).copied();
            let after_ok = match next {
                None => true,
                // `5H,5AH,6H-`: 指示水素の位置
                Some(b'H') => b.get(i + 2).is_some_and(|d| matches!(d, b',' | b'-' | b')')),
                Some(c) => matches!(c, b'R' | b'S' | b',' | b')' | b'(' | b'-' | b'~' | b'\'' | b' ') && !(matches!(c, b'R' | b'S') && b.get(i + 2).is_some_and(|d| d.is_ascii_alphabetic())),
            };
            if before_ok && after_ok {
                b[i] = b[i].to_ascii_lowercase();
            }
        }
    }
    // 小文字の N ロカント `n,n-dimethyl`, `n'-(...)`, `n,3-dimethyl`, `n-(2-hydroxyethyl)`:
    // `n-butyl` (ノルマル) と区別するため、`n,` `n'` `n-(` `n-[` の形、またはそれが名前のどこかにあるときの `n-` だけ
    {
        let boundary = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b',' | b' ');
        let strong = |i: usize| {
            b[i] == b'n'
                && boundary(i)
                && match (b.get(i + 1), b.get(i + 2)) {
                    (Some(b','), Some(c)) => c.is_ascii_digit() || matches!(c, b'n' | b'N'),
                    (Some(b'\''), Some(c)) => matches!(c, b'-' | b',' | b'\''),
                    (Some(b'-'), Some(c)) => matches!(c, b'(' | b'['),
                    _ => false,
                }
        };
        let any_strong = (0..len).any(strong);
        let hits: Vec<usize> = if any_strong {
            (0..len)
                .filter(|&i| strong(i) || b[i] == b'n' && boundary(i) && b.get(i + 1) == Some(&b'-') && b.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()))
                .collect()
        } else {
            Vec::new()
        };
        for i in hits {
            b[i] = b'N';
        }
    }
    // `1h-indole`, `4(3h)-one`, `1h,2'h-`: 指示水素
    for i in 1..len {
        let mut d = i - 1;
        while d > 0 && b[d] == b'\'' {
            d -= 1;
        }
        if b[i] == b'h' && b[d].is_ascii_digit() && b.get(i + 1).is_none_or(|&c| matches!(c, b'-' | b')' | b',')) {
            let mut k = d;
            while k > 0 && b[k - 1].is_ascii_digit() {
                k -= 1;
            }
            if k == 0 || matches!(b[k - 1], b'-' | b'(' | b',' | b' ' | b'[') {
                b[i] = b'H';
            }
        }
    }
    // 小文字にされた二重結合の記述子 `(z)-`, `(2e,4z)-`, `(e)-N'-...`: e/z に別の意味はないので大文字に
    // (r/s は擬似不斉の記述子なので触らない)
    let mut i = 0;
    while i < len {
        if b[i] == b'(' && (i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            let mut j = i + 1;
            while j < len && (b[j].is_ascii_digit() || matches!(b[j], b'e' | b'z' | b'E' | b'Z' | b',' | b'\'' | b'a'..=b'd')) {
                j += 1;
            }
            let body = &b[i + 1..j];
            let has_ez = body.iter().any(|&c| c == b'e' || c == b'z');
            // 文字は e/z か、数字の後の a-d (`4ae`) だけ
            let letters_ok = body.iter().enumerate().all(|(k, &c)| !matches!(c, b'a'..=b'd') || k > 0 && body[k - 1].is_ascii_digit());
            if j < len && b[j] == b')' && j + 1 < len && b[j + 1] == b'-' && has_ez && letters_ok {
                for c in &mut b[i + 1..j] {
                    if *c == b'e' || *c == b'z' {
                        *c = c.to_ascii_uppercase();
                    }
                }
            }
            i = j.max(i + 1);
            continue;
        }
        i += 1;
    }
    n.text = String::from_utf8(b).unwrap_or_else(|_| n.text.clone());
    n
}

/// 2 語目以降の大文字の官能種類の語 `benzoic Acid Ethyl Ester` を小文字に。末尾の `HCl`, `2HCl`, `HBr` は塩の語に。
pub(super) fn class_word_case(n: Normalized) -> Normalized {
    const WORDS: &[&str] = &[
        "acid", "ester", "ether", "ketone", "anhydride", "amide", "hydrazide", "oxime", "salt", "hydrate", "alcohol", "aldehyde",
        "hydrochloride", "hydrobromide", "dihydrochloride", "sulfide", "sulfone", "sulfoxide", "chloride", "bromide", "iodide",
    ];
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = vec![];
    let mut pos = 0;
    let words: Vec<&str> = t.split(' ').collect();
    // 前の語が ...ic (`benzoic`) か、ester/ether の前の基の語
    for (k, w) in words.iter().enumerate() {
        let start = pos;
        pos += w.len() + 1;
        if k > 0 && k + 1 == words.len() {
            let rep = match *w {
                "HCl" => "hydrochloride",
                "2HCl" | "diHCl" | "2HCL" => "dihydrochloride",
                "HCL" => "hydrochloride",
                "HBr" => "hydrobromide",
                _ => "",
            };
            if !rep.is_empty() {
                hits.push((start, start + w.len(), rep.to_string()));
                continue;
            }
        }
        if k == 0 || !w.starts_with(|c: char| c.is_ascii_uppercase()) {
            continue;
        }
        let lw = w.to_ascii_lowercase();
        if WORDS.contains(&lw.as_str()) && w[1..].bytes().all(|c| c.is_ascii_lowercase()) || WORDS.contains(&lw.as_str()) && w.bytes().all(|c| c.is_ascii_uppercase()) {
            hits.push((start, start + w.len(), lw));
        } else if k + 1 < words.len() && ["ester", "ether"].contains(&words[k + 1].to_ascii_lowercase().as_str()) && lw.ends_with("yl") && w[1..].bytes().all(|c| c.is_ascii_lowercase()) {
            // `Ethyl Ester`
            hits.push((start, start + w.len(), lw));
        }
    }
    replace_hits(n, hits)
}

/// CAS の略記 `, (3b,5a)-`, `, (11a)-`: ステロイドの α/β に戻す。
pub(super) fn greek_abbrev(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(o) = t.rfind(", (") else { return n };
    let o = o + 2;
    let Some(c) = t[o..].find(")-").map(|c| o + c) else { return n };
    if c + 2 != t.len() {
        return n;
    }
    let items: Vec<&str> = t[o + 1..c].split(',').collect();
    let abbr = |it: &str| {
        let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
        d.len() < it.len() && matches!(d, "a" | "b")
    };
    if !items.iter().all(|it| abbr(it)) {
        return n;
    }
    let out: Vec<String> = items
        .iter()
        .map(|it| {
            let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
            format!("{}{}", &it[..it.len() - d.len()], if d == "a" { "alpha" } else { "beta" })
        })
        .collect();
    let lit = out.join(",");
    n.replaced(o + 1..c, &lit)
}
