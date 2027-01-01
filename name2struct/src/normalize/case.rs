//! 大文字小文字の崩れの修正 (全部大文字・全部小文字にされた名前、Fischer の D/L)。

use super::*;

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
        if j + 1 < len && matches!(b[j], b'a'..=b'g') && (matches!(b[j + 1], b',' | b'-' | b')' | b'R' | b'S' | b'E' | b'Z' | b'H') || b[j + 1] == b'\''
                // `3a,3'a(4H,4'H)-dicarboxylate`
                || b[j + 1] == b'(' && b.get(j + 2).is_some_and(u8::is_ascii_digit)) {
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
        // `5-Methyl(1,2,4)triazolo(1,5-a)pyrimidine`: 置換基の語 (...yl) の直後も (後ろが縮合の接頭語のときだけ)
        let after_hyphen = i > 0 && matches!(b[i - 1], b'-' | b')') || b[..i].ends_with(b"yl");
        // 多重母体 `benzo[1,2-d:4,5-d']bis(1,3)dioxole`
        let multi = [&b"]bis"[..], b"]tris"].iter().any(|w| b[..i].ends_with(w));
        // `4H-Cyclopenta(4,5)thieno(2,3-d)pyrimidine`: a で終わる縮合接頭語の後の周辺ロカント
        let cyclo = [&b"cyclopenta"[..], b"cyclohepta", b"cycloocta", b"cyclopropa", b"cyclobuta"].iter().any(|w| b[..i].to_ascii_lowercase().ends_with(w));
        if b[i] != b'(' || !(i == 0 || matches!(b[i - 1], b'o' | b']' | b' ' | b'[') || after_hyphen || multi || cyclo) {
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
    // `1h-indole`, `4(3h)-one`, `1h,2'h-`, `3ah-pentalene`: 指示水素
    for i in 1..len {
        let mut d = i - 1;
        while d > 0 && b[d] == b'\'' {
            d -= 1;
        }
        // (`3ah`, `7bh`: 縮合の位置のロカント)
        if d > 0 && matches!(b[d], b'a'..=b'd') && b[d - 1].is_ascii_digit() {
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

/// 全部小文字にされた名前 (`quinolin-2(1h)-one` のような小文字の指示水素があり、大文字の指示水素がない):
/// 立体の記号 `(5r,9r,11e)`, `(z)`, `(4as,8ar)` を大文字に、`tetra-o-acetyl`, `5-o-[...]` の O、`beta-d-gluco` の D を大文字に (長さは変えない)
pub(super) fn lowercased_name(mut n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b0 = t.as_bytes();
    let low_h = (1..b0.len()).any(|i| b0[i] == b'h' && b0[i - 1].is_ascii_digit() && b0.get(i + 1).is_some_and(|c| matches!(c, b')' | b',' | b'-')));
    let up_h = (1..b0.len()).any(|i| b0[i] == b'H' && b0[i - 1].is_ascii_digit() && b0.get(i + 1).is_some_and(|c| matches!(c, b')' | b',' | b'-')));
    if !low_h || up_h {
        return n;
    }
    let mut b = t.clone().into_bytes();
    let len = b.len();
    // 立体の括弧: 中が `L?[a-g]?'*[rsez]` のコンマ区切り、後ろが `-`
    let mut i = 0;
    while i < len {
        if b[i] == b'(' && (i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            if let Some(off) = b[i + 1..].iter().position(|&c| c == b')') {
                let j = i + 1 + off;
                let inner = &t[i + 1..j];
                let item_ok = |x: &str| {
                    let xb = x.as_bytes();
                    let Some((&last, head)) = xb.split_last() else { return false };
                    let d = head.iter().take_while(|c| c.is_ascii_digit()).count();
                    let rest = &head[d..];
                    let rest_ok = rest.iter().all(|&c| c == b'\'') || rest.first().is_some_and(|c| matches!(c.to_ascii_lowercase(), b'a'..=b'g')) && rest[1..].iter().all(|&c| c == b'\'');
                    matches!(last.to_ascii_lowercase(), b'r' | b's' | b'e' | b'z') && rest_ok && (d > 0 || head.is_empty())
                };
                if b.get(j + 1) == Some(&b'-') && !inner.is_empty() && inner.split(',').all(item_ok) {
                    let mut k = i + 1;
                    for item in inner.split(',') {
                        let e = k + item.len();
                        for c in &mut b[k..e - 1] {
                            *c = c.to_ascii_lowercase();
                        }
                        b[e - 1] = b[e - 1].to_ascii_uppercase();
                        k = e + 1;
                    }
                    i = j;
                }
            }
        }
        i += 1;
    }
    // `-o-acetyl`, `5-o-[`, `tetra-o-` の O、`-d-gluco`, `beta-d-` の D/L
    for i in 1..len.saturating_sub(2) {
        if b[i - 1] == b'-' && b[i + 1] == b'-' {
            let lo_t = t.to_ascii_lowercase();
            let before = &lo_t[..i - 1];
            let after = &lo_t[i + 2..];
            if b[i] == b'o' && (before.ends_with(|c: char| c.is_ascii_digit()) || ["di", "tri", "tetra", "penta"].iter().any(|m| before.ends_with(m))) {
                b[i] = b'O';
            }
            if matches!(b[i], b'd' | b'l') && (before.ends_with("alpha") || before.ends_with("beta") || ["gluc", "galac", "manno", "ribo", "xylo", "arabino", "fructo", "sorbo", "tagato", "psico", "glycero", "erythro", "threo", "lyxo", "allo", "altro", "gulo", "ido", "talo"].iter().any(|s| after.starts_with(s))) {
                b[i] = b[i].to_ascii_uppercase();
            }
        }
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
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `d-Allylglycine, N-...`, `l-valine`: 小文字の Fischer 記号 (アミノ酸の語幹が続くときだけ) を大文字に。
pub(super) fn lowercase_fischer(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        let len = if t[i..].starts_with("dl-") {
            3
        } else if t[i..].starts_with("d-") || t[i..].starts_with("l-") {
            2
        } else {
            0
        };
        if !lead || len == 0 {
            i += 1;
            continue;
        }
        let rest = t[i + len..].to_ascii_lowercase();
        if AA.iter().any(|row| rest.starts_with(row.0) && !row.2.is_empty()) {
            hits.push((i, i + len, t[i..i + len].to_ascii_uppercase()));
        }
        i += len;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// 小文字にされた N ロカント `n-(2-bromophenyl)benzamide`, `n,n'-...`, `n-hydroxy` → `N-`
/// (`n-butyl` などの直鎖の n は残す)
pub(super) fn lower_n_locant(n: Normalized) -> Normalized {
    lower_n_locant_impl(n, false)
}

pub(super) fn lower_n_locant_impl(n: Normalized, strong_before: bool) -> Normalized {
    const CHAIN: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "eicos", "docos", "amyl", "alk", "acyl", "paraffin"];
    let t = n.text.clone();
    let b = t.as_bytes();
    // `1-dodecanaminium, n-(carboxymethyl)-n-dodecyl-n-methyl-`: 確かな小文字の N ロカント (`n,n-`, `n'-`, `n-(`)
    // があれば、`n-dodecyl` の n も N
    let strong_n = strong_before || (0..b.len()).any(|j| {
        b[j] == b'n'
            && (j == 0 || matches!(b[j - 1], b'-' | b'(' | b'[' | b'{' | b',' | b' '))
            && match (b.get(j + 1), b.get(j + 2)) {
                (Some(b','), Some(c)) => c.is_ascii_digit() || *c == b'n',
                (Some(b'\''), Some(c)) => matches!(c, b'-' | b',' | b'\''),
                (Some(b'-'), Some(c)) => matches!(c, b'(' | b'['),
                _ => false,
            }
    });
    for i in 0..b.len() {
        if b[i] != b'n' || i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',') {
            continue;
        }
        // `n-`, `n'-`, `n,n-`, `n,n'-` の並び
        let mut k = i;
        let mut ns = vec![];
        loop {
            if b.get(k) != Some(&b'n') {
                break;
            }
            ns.push(k);
            k += 1;
            while b.get(k) == Some(&b'\'') {
                k += 1;
            }
            if b.get(k) == Some(&b',') && b.get(k + 1) == Some(&b'n') {
                k += 1;
                continue;
            }
            break;
        }
        if ns.is_empty() || b.get(k) != Some(&b'-') {
            continue;
        }
        let rest = t[k + 1..].to_ascii_lowercase();
        if CHAIN.iter().any(|c| rest.starts_with(c)) && !(strong_n && i > 0) || rest.is_empty() || rest.starts_with(' ') || ns.len() == 1 && rest.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        // 括弧の基でなければ、N の付く母体のある名前だけ (`n-Methylpyridyl ether` は残す)
        const NWORDS: &[&str] = &["amide", "amin", "urea", "anilin", "carbamate", "hydrazide", "imide", "glycin", "alanin", "glutamin", "leucin", "valin", "serin", "prolin", "purin", "amidine", "guanidin"];
        let lo = t.to_ascii_lowercase();
        if !rest.starts_with(['(', '[', '{']) && !NWORDS.iter().any(|w| lo.contains(w)) {
            continue;
        }
        let mut pieces = vec![];
        let mut last = 0;
        for &q in &ns {
            pieces.push(Piece::Src(last..q));
            pieces.push(Piece::Lit("N", q));
            last = q + 1;
        }
        pieces.push(Piece::Src(last..t.len()));
        return lower_n_locant_impl(assemble(&n, &pieces), strong_n);
    }
    n
}

/// 名前の頭の `DL-2-Phenoxypropionic acid`, `dl-2,3-Dichlorobutane`, `l-1-Phenyl-2-methylaminopropanol`:
/// 位置番号の前の DL / dl / d / l はラセミ体か旋光の向き (立体の位置を指さない) なので落とす
/// (`L-3-...`, `D-2-...` の大文字は Fischer 記号のこともあるので残す)
pub(super) fn leading_racemic_tag(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let len = ["dl-", "d,l-", "(+-)-", "(+/-)-"]
        .iter()
        .find(|p| lo.starts_with(*p))
        .map(|p| p.len())
        .or_else(|| ["d-", "l-"].iter().find(|p| t.starts_with(*p)).map(|p| p.len()));
    let Some(len) = len else { return n };
    if !t[len..].starts_with(|c: char| c.is_ascii_digit()) {
        return n;
    }
    replace_hits(n, &t, vec![(0, len, String::new())])
}

/// 全部大文字の名前 `ACETOPHENONE, 2-(4-(p-METHOXYPHENYL)PIPERAZINYL)-`, `NAPHTHO(2,1-b)FURAN, 1-BUTYL-`:
/// 3 文字以上の大文字の並びを小文字に (1・2 文字の `N`, `1H`, `(R)`, `DL` と括弧の中のローマ数字 `(III)` は残す)。長さは変えない
pub(super) fn shouting_name(mut n: Normalized) -> Normalized {
    let b = n.text.as_bytes();
    let upper = b.iter().filter(|c| c.is_ascii_uppercase()).count();
    let lower = b.iter().filter(|c| c.is_ascii_lowercase()).count();
    if upper < 8 || lower * 4 > upper {
        return n;
    }
    let mut out = b.to_vec();
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_uppercase() {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_uppercase() {
            j += 1;
        }
        let roman = b[i..j].iter().all(|c| matches!(c, b'I' | b'V' | b'X')) && i > 0 && b[i - 1] == b'(';
        if j - i >= 3 && !roman {
            out[i..j].make_ascii_lowercase();
        }
        i = j;
    }
    n.text = String::from_utf8(out).unwrap_or_else(|_| n.text.clone());
    n
}

/// 残った `DL-` (ラセミ体): CAS の末尾の `, DL-` から作った `2-hydrazino-3-methyl-DL-butyric acid`,
/// `1-nitro-DL-2-piperidinecarboxylic acid`。構造には効かないので外す (糖の `DL-erythro-`, `DL-glycero-` は残す)
pub(super) fn leftover_racemic_dl(n: Normalized) -> Normalized {
    const SUGAR: &[&str] = &["gluc", "galac", "manno", "ribo", "xylo", "arabino", "fructo", "sorbo", "tagato", "psico", "glycero", "erythro", "threo", "lyxo", "allo", "altro", "gulo", "ido", "talo"];
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let hits: Vec<(usize, usize, String)> = t
        .match_indices("DL-")
        .map(|(k, _)| k)
        .filter(|&k| k == 0 || matches!(b[k - 1], b'-' | b'(' | b'[' | b' '))
        .filter(|&k| b.get(k + 3).is_some_and(|c| c.is_ascii_alphanumeric()) && !SUGAR.iter().any(|s| lo[k + 3..].starts_with(s)) && !lo[k + 3..].starts_with("phenylglycin"))
        .map(|k| (k, k + 3, String::new()))
        .collect();
    replace_hits(n, &t, hits)
}
