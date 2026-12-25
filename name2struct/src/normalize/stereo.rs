//! 立体記述子の位置と書き方。

use super::Normalized;
use super::natural::TERPENE_STEMS;
use super::rewrite::{Piece, assemble, replace_hits};

/// 名前の先頭で続く立体記述子 `(E)-(S)-ethyl ...` → `(E,S)-ethyl ...`
pub(super) fn stacked_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let is_desc = |x: &str| !x.is_empty() && x.split(',').all(|d| {
        let d = d.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
        matches!(d, "E" | "Z" | "R" | "S" | "R*" | "S*" | "alpha" | "beta")
    });
    if !t.starts_with('(') {
        return n;
    }
    let Some(c1) = t.find(")-(") else { return n };
    let Some(c2) = t[c1 + 3..].find(")-").map(|x| x + c1 + 3) else { return n };
    if !is_desc(&t[1..c1]) || !is_desc(&t[c1 + 3..c2]) {
        return n;
    }
    stacked_stereo(n.replaced(c1..c1 + 3, ","))
}

/// 業者の `Z-2-(benzoylamino)...prop-2-enoic acid`, `E-4-fluorostyryl`: 括弧のない E/Z の立体記号
/// (語頭で、後ろが数字か小文字)。`Z-Ala` (ベンジルオキシカルボニル) は大文字が続くので除く。
pub(super) fn bare_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    for i in 0..b.len().saturating_sub(2) {
        if matches!(b[i], b'E' | b'Z') && b[i + 1] == b'-' && (i == 0 || matches!(b[i - 1], b' ' | b'(' | b'[')) && (b[i + 2].is_ascii_digit() || b[i + 2].is_ascii_lowercase()) {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("(", i));
            pieces.push(Piece::Src(i..i + 1));
            pieces.push(Piece::Lit(")", i + 1));
            last = i + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `(2S,4EZ)-`, `(E/Z)-`, `(4EZ)-`: E/Z を決めない記述子は落とす (残りが空なら括弧ごと)。
pub(super) fn unspecified_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = t[i..].find('(') {
        let open = i + off;
        i = open + 1;
        let Some(close_off) = t[open..].find(')') else { break };
        let close = open + close_off;
        let inner = &t[open + 1..close];
        if !(inner.contains("EZ") || inner.contains("E/Z") || inner.contains("ZE")) || inner.contains(['(', ' ']) {
            continue;
        }
        let items: Vec<&str> = inner.split(',').collect();
        let ez = |x: &str| {
            let body = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
            let body = body.strip_prefix(|c: char| c.is_ascii_lowercase()).filter(|r| r.starts_with(['E', 'Z'])).unwrap_or(body);
            matches!(body, "EZ" | "E/Z" | "ZE" | "Z/E")
        };
        if !items.iter().any(|x| ez(x)) {
            continue;
        }
        let keep: Vec<&str> = items.iter().copied().filter(|x| !ez(x)).collect();
        if keep.is_empty() {
            // `(4EZ)-...`: 後ろのハイフンも
            let end = if b.get(close + 1) == Some(&b'-') { close + 2 } else { close + 1 };
            hits.push((open, end, String::new()));
        } else {
            hits.push((open + 1, close, keep.join(",")));
        }
        i = close;
    }
    replace_hits(n, hits)
}

/// `[2-(trimethylsilyl)-(1E)-vinyl]` → `[(1E)-2-(trimethylsilyl)vinyl]`: 括弧の中の途中の E/Z を括弧の頭へ
pub(super) fn mid_bracket_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let is_ez = |x: &str| !x.is_empty() && x.split(',').all(|d| d.len() >= 2 && d.ends_with(['E', 'Z']) && d[..d.len() - 1].bytes().all(|c| c.is_ascii_digit()));
    for i in 1..b.len() {
        if b[i] != b'(' || b[i - 1] != b'-' {
            continue;
        }
        let Some(c) = t[i..].find(')').map(|x| x + i) else { continue };
        if !is_ez(&t[i + 1..c]) || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(|x| x.is_ascii_lowercase()) {
            continue;
        }
        // 直前の開き括弧 (同じ深さ)
        let mut d = 0i32;
        let mut open = None;
        for k in (0..i - 1).rev() {
            match b[k] {
                b')' | b']' => d += 1,
                b'(' | b'[' if d == 0 => {
                    open = Some(k);
                    break;
                }
                b'(' | b'[' => d -= 1,
                b' ' => break,
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        if o + 1 >= i - 1 || t[o + 1..i].starts_with('(') && t[o + 1..i].contains(")-(") {
            continue;
        }
        let desc = &t[i..c + 2];
        let pieces = [Piece::Src(0..o + 1), Piece::Lit(desc, o + 1), Piece::Src(o + 1..i - 1), Piece::Src(c + 2..t.len())];
        return mid_bracket_ez(assemble(&n, &pieces));
    }
    n
}

/// 置換基の途中の E/Z `[2-(4-chlorophenyl)-(E)-vinyl]`: 記述子を置換基の頭へ (`[(E)-2-(4-chlorophenyl)vinyl]`)。
pub(super) fn inline_vinyl_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    for pat in ["-(e)-vinyl", "-(z)-vinyl", "-(e)-ethenyl", "-(z)-ethenyl"] {
        let Some(i) = lc.find(pat) else { continue };
        let b = t.as_bytes();
        let mut depth = 0i32;
        let mut ins = None;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => {
                    if depth == 0 {
                        ins = Some(k + 1);
                        break;
                    }
                    depth -= 1;
                }
                b' ' if depth == 0 => {
                    ins = Some(k + 1);
                    break;
                }
                _ => {}
            }
        }
        let ins = ins.unwrap_or(0);
        let d = &t[i + 1..i + 5]; // `(E)-`
        let pieces = [Piece::Src(0..ins), Piece::Lit(d, ins), Piece::Src(ins..i), Piece::Lit("-", i), Piece::Src(i + 5..t.len())];
        return inline_vinyl_stereo(assemble(&n, &pieces));
    }
    n
}

/// crotonic acid は (E)-but-2-enoic acid (OPSIN、PubChem の多く)。E/Z の書かれていない名前の
/// `croton...` の語 (接頭語を含む) の頭に `(E)-` を足す
pub(super) fn croton_e(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(i) = lo.find("croton") else { return n };
    if lo.contains("isocroton") || lo.contains("trans") || lo.contains("cis") || lo.contains("rel-") || lo.contains("crotonyl") || lo[i..].starts_with("crotonitrile") {
        return n;
    }
    let b = lo.as_bytes();
    // E/Z の記述子 `(E)`, `(2E)`, `(E,S)`, `,E)`
    for k in 0..b.len() {
        if matches!(b[k], b'e' | b'z') && k > 0 && matches!(b[k - 1], b'(' | b',' | b'0'..=b'9') && matches!(b.get(k + 1), Some(b')' | b',')) {
            return n;
        }
    }
    // 語の頭 (空白・開き括弧の直後、文字列の頭)
    let mut st = i;
    while st > 0 && !matches!(b[st - 1], b' ' | b'(' | b'[' | b'{') {
        st -= 1;
    }
    // `3-methylcrotonic acid` は立体のない二重結合
    if lo[st..i].contains("3-") || lo[st..i].contains("3,") {
        return n;
    }
    n.inserted(st, "(E)-")
}

/// 慣用名に含まれる二重結合の配置 (OPSIN・PubChem と同じ): `geranyl` = (E), `neryl` = (Z)。
/// 名前に E/Z の記述子がもうあれば付けない (`chalcone` は PubChem では立体なしが多いので付けない)。
pub(super) fn trivial_double_bond_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let has_ez = ["(e)", "(z)", "e)-", "z)-", "e,", "z,", "trans", "cis"].iter().any(|x| lo.contains(x));
    if has_ez {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (name, d) in [("geranyl", "E"), ("neryl", "Z")] {
        for (k, _) in lo.match_indices(name) {
            let before = &lo[..k];
            let after = &lo[k + name.len()..];
            // `geranylgeranyl` は別 (立体の付け方が違う)
            if before.ends_with("geranyl") || after.starts_with("geranyl") || before.ends_with(|c: char| c.is_ascii_lowercase() && name == "neryl") {
                continue;
            }
            hits.push((k, k + name.len(), format!("[({d})-{}]", &t[k..k + name.len()])));
        }
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, hits)
}

/// 複数語の名前の先頭の旋光の記号 `(+/-)-Bis(2-butyl) ether` は外す (構造には関わらない)。
pub(super) fn leading_rotation(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `(+/-)Linalool, ...`: ハイフンの抜け
    for r in ["(+)", "(-)", "(+/-)", "(+-)"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_uppercase()) && rest[1..].starts_with(|c: char| c.is_ascii_lowercase()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
        }
    }
    for r in ["(+)-", "(-)-", "(+/-)-", "(+-)-"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_alphabetic()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
            // `(+)-(5S,7S)-...`: 旋光の後に立体記述子 (rac は +/- の意味なので残す)
            if r != "(+/-)-" && r != "(+-)-" && rest.starts_with('(') {
                if let Some(c) = rest.find(")-") {
                    let inner = &rest[1..c];
                    let stereo = !inner.is_empty()
                        && inner.split(',').all(|x| {
                            let d = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c.is_ascii_lowercase() && c != 'r' && c != 's');
                            matches!(d, "R" | "S" | "E" | "Z" | "r" | "s")
                        });
                    if stereo {
                        return assemble(&n, &[Piece::Src(r.len()..t.len())]);
                    }
                }
            }
        }
    }
    n
}

/// CAS `(1R-trans)-`, `[1S-cis]-`: 1 位の絶対配置 + 環の 2 つの中心の相対配置 → `(1R,trans)`
pub(super) fn cas_abs_cis_trans(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if !matches!(b[i], b'(' | b'[') {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j == i + 1 || !matches!(b.get(j), Some(b'R' | b'S')) || b.get(j + 1) != Some(&b'-') {
            continue;
        }
        let r = &t[j + 2..];
        let close = if b[i] == b'(' { ')' } else { ']' };
        for w in ["trans", "cis"] {
            if r.starts_with(w) && r[w.len()..].starts_with(close) {
                let lit = format!("({},{w})", &t[i + 1..j + 1]);
                let e = j + 2 + w.len() + 1;
                return cas_abs_cis_trans(n.replaced(i..e, &lit));
            }
        }
    }
    n
}

/// CAS の後置の立体の部分 `(R)-`, `(3beta,5alpha)-`, `(2E,4Z)-` (置換基の部分ではない)。
pub(super) fn stereo_block(x: &str) -> bool {
    let Some(inner) = x.strip_prefix('(').and_then(|r| r.strip_suffix(")-")) else { return false };
    !inner.is_empty()
        && inner.split(',').all(|it| {
            let it = it.trim_start_matches(|c: char| c.is_ascii_digit());
            let it = it.trim_start_matches('\'');
            matches!(it, "R" | "S" | "E" | "Z" | "R*" | "S*" | "RS" | "SR" | "alpha" | "beta" | "xi" | "alphaR" | "alphaS")
        })
}

/// CAS の `[5alpha,7alpha(R)]-`, `(5-alpha,7-alpha(R))-`: 7α の置換基の α 炭素 (`7-methanol` の C) の R/S
/// → `(5alpha,7alpha,alphaR)-`
pub(super) fn greek_carbinol_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for pat in ["alpha(r)", "alpha(s)", "beta(r)", "beta(s)"] {
        let Some(k) = lo.find(pat) else { continue };
        // 前は数字 (`7alpha(R)`, `7-alpha(R)`)
        let pre = lo[..k].trim_end_matches('-');
        if !pre.ends_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let g = &pat[..pat.len() - 3];
        let e = k + pat.len();
        let cip = t[e - 2..e - 1].to_ascii_uppercase();
        let lit = format!("{g},alpha{cip}");
        let mut pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k)];
        // 外側の角括弧 `[5alpha,...]-` は丸括弧に
        let open = lo[..k].rfind('[').filter(|&o| !lo[o..k].contains(']') && lo[e..].starts_with("]"));
        if let Some(o) = open {
            pieces = vec![Piece::Src(0..o), Piece::Lit("(", o), Piece::Src(o + 1..k), Piece::Lit(&lit, k), Piece::Lit(")", e), Piece::Src(e + 1..t.len())];
            return greek_carbinol_stereo(assemble(&n, &pieces));
        }
        pieces.push(Piece::Src(e..t.len()));
        return greek_carbinol_stereo(assemble(&n, &pieces));
    }
    n
}

/// アルカロイドの母体の名前の `3-alpha-(4-chlorophenyl)tropane`, `2-beta-carbomethoxy`: ロカントと面の記述子の間の
/// ハイフンを除く (`3alpha-(4-chlorophenyl)`)。母体が面の系のときだけ
pub(super) fn hyphenated_face_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["tropan", "morphinan", "cinchonan", "ergolin", "yohimban"].iter().any(|p| lo.contains(p)) {
        return n;
    }
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    for (k, _) in lo.match_indices('-') {
        if k == 0 || !b[k - 1].is_ascii_digit() || k >= 2 && b[k - 2].is_ascii_alphabetic() {
            continue;
        }
        let Some(g) = ["alpha-", "beta-"].iter().find(|g| lo[k + 1..].starts_with(**g)) else { continue };
        // `alpha-` の後は基の名前 (文字か括弧)
        if !lo[k + 1 + g.len()..].starts_with(|c: char| c.is_ascii_alphabetic() || c == '(' || c == '[') {
            continue;
        }
        pieces.push(Piece::Src(last..k));
        last = k + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// ステロイド・モルフィナンなどの CAS・PubChem `4,5-alpha-epoxy`, `17-beta-hydroxy`, `5-alpha-pregnan`,
/// `16-alpha-YL` → `4,5alpha-epoxy`, `17beta-hydroxy` (環の立体の位置)。`1-alpha-carboxybenzyl` (α 炭素) は残す
pub(super) fn hyphen_greek_locant(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["morphinan", "pregn", "androst", "cholest", "estra", "estr-", "ergolin", "olean", "lupan", "lup-", "ursan", "urs-", "gonan", "cardanolide", "card-", "spirost", "furost", "bufa", "yohimban", "stigmast", "ergost", "campest", "lanost", "cholan", "chol-", "kauran", "gibban", "abietan", "labdan"];
    let lo = n.text.to_ascii_lowercase();
    if !STEMS.iter().chain(TERPENE_STEMS).any(|s| lo.contains(s)) {
        return n;
    }
    let b = lo.as_bytes();
    for g in ["-alpha-", "-beta-", "-alpha,", "-beta,", "-alpha)", "-beta)"] {
        let mut from = 0;
        while let Some(k) = lo[from..].find(g).map(|x| x + from) {
            from = k + 1;
            if k == 0 || !b[k - 1].is_ascii_alphanumeric() {
                continue;
            }
            // 直前はロカント (`5`, `4a`, `3,4` の 4) で、その前は語の区切り
            let mut j = k;
            while j > 0 && b[j - 1].is_ascii_alphanumeric() {
                j -= 1;
            }
            let loc = &lo[j..k];
            if !loc.starts_with(|c: char| c.is_ascii_digit()) || loc.len() > 3 || !(j == 0 || matches!(b[j - 1], b'-' | b',' | b'(' | b'[' | b' ')) {
                continue;
            }
            // `-alpha-` の後は接頭語・母体の語。`1-alpha-carboxybenzyl` のように後が置換基の語で母体でもないものは避けにくいので、
            // ロカントの前が `,` か名前の先頭・`-`・`(` で、後ろがステロイド位置らしい (数字 1-3 桁) ものに限る
            let after = &lo[k + g.len()..];
            if g.ends_with('-') && after.starts_with("carboxy") {
                continue;
            }
            return hyphen_greek_locant(n.removed(k..k + 1));
        }
    }
    n
}

/// ステロイドの名前の中の記述子 `17beta-hydroxy`, `3alpha,4beta,7alpha-trihydroxy`, `androstan-17beta-ol`:
/// ロカントから外して名前の前の立体の部分に集める (`(17beta)-17-hydroxy...`)。
pub(super) fn inline_greek_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();

    let mut found: Vec<String> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b',' | b'(' | b'[' | b' ');
        if !lead || !b[i].is_ascii_digit() || i > 0 && b[i - 1].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut q = i;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        let Some(g) = ["alpha", "beta"].iter().find(|g| t[q..].starts_with(**g)) else {
            i = q;
            continue;
        };
        let e = q + g.len();
        // 立体の部分 `(3beta,5alpha)-` の中は除く
        let in_block = t[..i].rfind('(').is_some_and(|o| t[o..].find(')').is_some_and(|c| o + c > e && t.get(o..o + c + 2).is_some_and(stereo_block)));
        if !matches!(b.get(e), Some(b'-' | b',')) || in_block {
            i = e;
            continue;
        }
        found.push(t[i..e].to_string());
        // `5alpha-androstane`, `5beta-cholan-24-oic acid`: 母体の直前なら位置ごと外す
        let next = t[e + 1..].to_ascii_lowercase();
        let parent_next = b[e] == b'-' && ["estr", "gon", "androst", "pregn", "chol", "ergost", "stigmast", "lanost", "dammar", "kaur", "abiet", "podocarp", "pimar", "isopimar", "labd", "drim", "cycloart", "cucurbit", "eudesm", "eremophil", "trichothec", "tax-", "taxa-", "taxan", "olean", "urs", "lup", "hop", "spirost", "furost", "cardenolid", "card-20", "bufadienolid", "bufa-20", "cinchonan", "morphinan", "tropan", "nortropan", "ergolin", "yohimban", "dihydrocinchonan", "10,11-dihydrocinchonan"].iter().any(|x| next.starts_with(x));
        cuts.push(if parent_next { (i, e + 1) } else { (q, e) });
        i = e;
    }
    if found.is_empty() {
        return n;
    }
    // `17alpha-vinylestradiol` (= 17alpha-vinyl ... 17beta-diol): 同じ位置の記述子は後の (接尾語の) ものを残す。
    // 環の面の規則が OH を指す基に選び、もう 1 つの基は反対の面になる
    let loc = |x: &str| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
    let found: Vec<String> = found.iter().enumerate().filter(|(i, x)| !found[i + 1..].iter().any(|y| loc(y) == loc(x))).map(|(_, x)| x.clone()).collect();
    let block = format!("({})-", found.join(","));
    let mut pieces = vec![Piece::Lit(&block, 0)];
    let mut last = 0;
    for &(st, en) in &cuts {
        pieces.push(Piece::Src(last..st));
        last = en;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `ent-3beta-hydroxypimar-8(14)-ene`, `7-oxo-ent-abieta-8,11,13-triene`: 鏡像の母体。`ent-` を母体の語幹の直前に
/// 寄せて `entpimar` とし、parser が鏡像の母体として読む (kaurane は CAS の母体が ent なので ent_to_parent で済む)
pub(super) fn ent_glue(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &[
        "isopimar", "pimar", "abiet", "podocarp", "labd", "drim", "eudesm", "eremophil", "germacr", "cycloart", "cucurbit", "trichothec", "olean", "urs", "lup", "hop",
        "lanost", "dammar",
    ];
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = lc.as_bytes();
    let Some(i) = (0..lc.len()).find(|&k| lc.is_char_boundary(k) && lc[k..].starts_with("ent-") && (k == 0 || !b[k - 1].is_ascii_alphabetic())) else { return n };
    let rest = &lc[i + 4..];
    // 語幹の最初の出現 (語の途中の `labd` などは前が英字でも置換基の後ろなので可)
    let Some((off, _)) = STEMS.iter().filter_map(|st| rest.find(st).map(|o| (o, st))).min_by_key(|x| x.0) else { return n };
    // 間に空白 (別の語) があれば対象外
    if rest[..off].contains(' ') {
        return n;
    }
    let at = i + 4 + off;
    let pieces = [Piece::Src(0..i), Piece::Src(i + 4..at), Piece::Lit("ent", at), Piece::Src(at..t.len())];
    assemble(&n, &pieces)
}

/// IUPAC の `ent-...kaurane` (`ent-6alpha,9alpha-dihydroxy-15-oxokaur-16-en-19-oic acid`, `16beta-hydroxy-ent-kauran-19-oic acid`):
/// CAS の kaurane が ent の骨格なので、`ent-` を除き番号の付いた α/β を入れ替える (R/S はそのまま)
pub(super) fn ent_to_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("kaur") {
        return n;
    }
    let Some(k) = lo.find("ent-").filter(|&k| k == 0 || matches!(lo.as_bytes()[k - 1], b'-' | b'(' | b' ')) else { return n };
    let b = lo.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if i == k {
            pieces.push(Piece::Src(last..k));
            last = k + 4;
            i = k + 4;
            continue;
        }
        let digit_before = i > 0 && (b[i - 1].is_ascii_digit() || b[i - 1] == b'-' && i >= 2 && b[i - 2].is_ascii_digit() || b[i - 1] == b',' || b[i - 1] == b'(');
        let g = if lo[i..].starts_with("alpha") { Some(("alpha", "beta")) } else if lo[i..].starts_with("beta") { Some(("beta", "alpha")) } else { None };
        // 番号の付いた記述子 (`7alpha`, `(4beta,7beta)`) だけ。糖の `beta-D-` は除く
        if let (Some((from, to)), true) = (g, digit_before) {
            let e = i + from.len();
            let sugar = lo[e..].starts_with("-d-") || lo[e..].starts_with("-l-");
            let numbered = b[i - 1].is_ascii_digit() || b[i - 1] == b'-' || lo[..i].ends_with("(") && lo[e..].starts_with([',', ')']);
            if !sugar && numbered {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit(to, i));
                last = e;
                i = e;
                continue;
            }
        }
        i += 1;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}
