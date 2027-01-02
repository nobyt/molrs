//! ロカントの書き方の揺れ (プライム・o/m/p・括弧・ハイフンの位置・元素のロカント)。

use crate::AfterLast;
use super::*;

/// `1-Monooleoylglycerol`, `2-monohexadecenoylglycerol`: ロカントの後の mono は落とす
pub(super) fn mono_after_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut from = 0;
    while let Some(k) = lo[from..].find("-mono").map(|x| x + from) {
        from = k + 1;
        if k > 0 && b[k - 1].is_ascii_digit() && lo[k + 5..].starts_with(|c: char| c.is_ascii_lowercase()) && !lo[k + 5..].starts_with("x") {
            return mono_after_locant(assemble(&n, &[Piece::Src(0..k + 1), Piece::Src(k + 5..n.text.len())]));
        }
    }
    n
}

/// エステルの語 `S-1-hexynyl`, `O-2-propenyl`, `S-9-thiabicyclo(3.3.1)non-6-en-2-yl` (CAS): 元素のロカントの後の
/// 置換基のロカントを括弧に入れる → `S-(1-hexynyl)`
pub(super) fn element_locant_word_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut start = 0;
    for w in t.split(' ') {
        let ws = start;
        start += w.len() + 1;
        let wb = w.as_bytes();
        if wb.len() < 6 || !matches!(wb[0], b'O' | b'S') || wb[1] != b'-' || !wb[2].is_ascii_digit() {
            continue;
        }
        let lo = w.to_ascii_lowercase();
        if !lo.ends_with("yl") || ws + w.len() >= b.len() {
            continue;
        }
        // ロカントの後のハイフン
        let mut j = 2;
        while j < wb.len() && (wb[j].is_ascii_digit() || wb[j] == b',' || wb[j] == b'\'') {
            j += 1;
        }
        if wb.get(j) != Some(&b'-') || !wb.get(j + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        return element_locant_word_yl(assemble(&n, &[Piece::Src(0..ws + 2), Piece::Lit("(", ws + 2), Piece::Src(ws + 2..ws + w.len()), Piece::Lit(")", ws + w.len()), Piece::Src(ws + w.len()..t.len())]));
    }
    n
}

/// `N-1,3,4-thiadiazol-2-ylpropanamide`, `N-1,3-thiazol-2-ylacetamide`: N のロカントの後のロカント付きの環の基を
/// 括弧に入れる → `N-(1,3,4-thiadiazol-2-yl)propanamide`。基の後に名前が続くときだけ
pub(super) fn n_locant_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 3 < b.len() {
        let at_start = i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[');
        // (`N-phenyl-N'-1,3-thiazol-2-ylurea`: プライム付きも)
        let h = i + 1 + b[i + 1..].iter().take_while(|&&c| c == b'\'').count();
        if !(at_start && b[i] == b'N' && b.get(h) == Some(&b'-') && b.get(h + 1).is_some_and(u8::is_ascii_digit)) {
            i += 1;
            continue;
        }
        let st = h + 1;
        // ロカントの並び `1,3,4-` (2 つ以上)
        let mut j = st;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if b.get(j) != Some(&b'-') || !t[st..j].contains(',') {
            i += 1;
            continue;
        }
        // 環の名前 (英字のみ) の後に `-\d+-yl`
        let mut k = j + 1;
        while k < b.len() && b[k].is_ascii_lowercase() {
            k += 1;
        }
        let mut m = k + 1;
        if b.get(k) == Some(&b'-') {
            while m < b.len() && b[m].is_ascii_digit() {
                m += 1;
            }
        }
        if k > j + 3 && m > k + 1 && t.get(m..m + 3) == Some("-yl") && b.get(m + 3).is_some_and(|c| c.is_ascii_lowercase()) {
            let e = m + 3;
            // `-ylidene`, `-ylene` は対象外
            if t[e..].starts_with("idene") || t[e..].starts_with("ene") {
                i += 1;
                continue;
            }
            return n_locant_ring_yl(assemble(&n, &[Piece::Src(0..st), Piece::Lit("(", st), Piece::Src(st..e), Piece::Lit(")", e), Piece::Src(e..t.len())]));
        }
        i += 1;
    }
    n
}

/// `p,p'-octylidenebisphenol`, `o,p'-DDT`: 2 つの環の o/m/p (小文字だけ。`O,O'-`, `P,P'-` は元素のロカント)
pub(super) fn primed_omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for (w, to) in [("p,p'-", "4,4'-"), ("m,m'-", "3,3'-"), ("o,o'-", "2,2'-"), ("o,p'-", "2,4'-")] {
        if let Some(k) = t.find(w) {
            if k == 0 || matches!(t.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'-') {
                return primed_omp_locants(assemble(&n, &[Piece::Src(0..k), Piece::Lit(to, k), Piece::Src(k + w.len()..t.len())]));
            }
        }
    }
    n
}

/// ステロイド・モルフィナンなどの CAS・PubChem `4,5-alpha-epoxy`, `17-beta-hydroxy`, `5-alpha-pregnan`,
/// `16-alpha-YL` → `4,5alpha-epoxy`, `17beta-hydroxy` (環の立体の位置)。`1-alpha-carboxybenzyl` (α 炭素) は残す
pub(super) fn hyphen_greek_locant(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["cevan", "corynan", "spirosol", "solanid", "picras", "cephalotaxan", "matridin", "veratraman", "hasubanan", "oxayohimban", "atisan", "thujan", "cedran", "morphinan", "pregn", "androst", "cholest", "estra", "estr-", "ergolin", "olean", "lupan", "lup-", "ursan", "urs-", "gonan", "cardanolide", "card-", "spirost", "furost", "bufa", "yohimban", "stigmast", "ergost", "campest", "lanost", "cholan", "chol-", "kauran", "gibban", "abietan", "labdan", "ajmalan", "aspidospermidin", "eburnamenin", "aconitan", "crinan", "ibogamin", "senecionan", "sarpagan", "vobasan", "strychnidin", "emetan"];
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
            return hyphen_greek_locant(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 1..n.text.len())]));
        }
    }
    n
}

/// CAS `B-(2-cyano-4-thiazolyl)boronic acid`: boronic acid の置換基の B ロカントは要らない
pub(super) fn boronic_b_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // CAS の倒置 `Boronic acid, B-(4-methylphenyl)-`
    if let Some(r) = lo.strip_prefix("boronic acid, ") {
        if r.starts_with("b-(") || r.starts_with("b-[") {
            let i = "boronic acid, ".len();
            return assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 2..n.text.len())]);
        }
        return n;
    }
    if let Some(end) = lo.find("boronamidic acid") {
        return boronamidic_methyl(&n, &lo, end);
    }
    if !lo.starts_with("b-(") && !lo.starts_with("b-[") {
        return n;
    }
    let Some(c) = match_close(&n.text, 2) else { return n };
    if !lo[c + 1..].starts_with("boronic acid") {
        return n;
    }
    assemble(&n, &[Piece::Src(2..n.text.len())])
}

/// PubChem は boronamidic acid のホウ素に付いたメチルなどにロカントを書かない:
/// `N-benzyl-methyl-N-propylboronamidic acid`, `N-dimethyl-N-phenylboronamidic acid` (B と N に 1 つずつ)。
fn boronamidic_methyl(n: &Normalized, lo: &str, end: usize) -> Normalized {
    let b = lo.as_bytes();
    let mut depth = 0;
    for i in 0..end {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i > 0 => {
                let at = i + 1;
                let last = |w: &str| lo[at..].strip_prefix(w).is_some_and(|r| r.starts_with("-n-") || r.starts_with("boronamidic"));
                if ["methyl", "ethyl", "phenyl"].iter().any(|w| last(w)) && (matches!(b[i - 1], b')' | b']' | b'}') || i > 2 && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase()) {
                    return assemble(n, &[Piece::Src(0..at), Piece::Lit("B-", at), Piece::Src(at..n.text.len())]);
                }
                if last("dimethyl") && b[i - 1] == b'n' && (i == 1 || b[i - 2] == b'-') {
                    return assemble(n, &[Piece::Src(0..i - 1), Piece::Lit("B,", i - 1), Piece::Src(i - 1..n.text.len())]);
                }
            }
            _ => {}
        }
    }
    n.clone()
}

/// `4'(3-methyl-1,2,4-oxadiazol-5-yl)-biphenyl`: プライム付きのロカントと括弧の間のハイフンの抜け
/// (`4'(1H)` のような指示水素は除く)
pub(super) fn primed_locant_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 2..b.len() {
        if b[i] != b'(' || b[i - 1] != b'\'' {
            continue;
        }
        let mut k = i - 1;
        while k > 0 && b[k] == b'\'' {
            k -= 1;
        }
        if !b[k].is_ascii_digit() || k > 0 && b[k - 1].is_ascii_alphabetic() {
            continue;
        }
        let Some(c) = match_close(&t, i) else { continue };
        let inner = &t[i + 1..c];
        let ih = inner.split(',').all(|q| q.ends_with(['H', 'h']) && q[..q.len() - 1].bytes().all(|x| x.is_ascii_digit() || x == b'\'' || x.is_ascii_lowercase()));
        if ih || !inner.bytes().next().is_some_and(|x| x.is_ascii_alphanumeric()) || inner.len() < 3 {
            continue;
        }
        return primed_locant_paren(assemble(&n, &[Piece::Src(0..i), Piece::Lit("-", i), Piece::Src(i..t.len())]));
    }
    n
}

/// `3-4-biphenylylbutan-2-ol` (`3-p-biphenylyl` から) → `3-(4-biphenylyl)butan-2-ol`
pub(super) fn locant_then_biphenylyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for (i, _) in t.match_indices("-biphenylyl") {
        if i < 3 || !matches!(b[i - 1], b'2' | b'3' | b'4') || b[i - 2] != b'-' || !b[i - 3].is_ascii_digit() {
            continue;
        }
        let s0 = i - 1;
        let e = i + "-biphenylyl".len();
        let pieces = [Piece::Src(0..s0), Piece::Lit("(", s0), Piece::Src(s0..e), Piece::Lit(")", e), Piece::Src(e..t.len())];
        return locant_then_biphenylyl(assemble(&n, &pieces));
    }
    n
}

/// o-, m-, p- のロカント (ベンゼン環の 2, 3, 4 位) を数字にする。
/// `[2,3']bipyridinyl` (ロカントだけを括弧に入れた環集合) → `2,3'-bipyridinyl`。
pub(super) fn bracket_assembly_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'[' || b[i] == b'(' || b[i] == b'{' {
            let close = match b[i] {
                b'[' => ']',
                b'{' => '}',
                _ => ')',
            };
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',' || b[j] == b'\'') {
                j += 1;
            }
            // `[2,2'-bipyridine]-4,4'-diol`, `[1,4'-bipiperidine]-1'-yl`, `(1,1'-Biphenyl)-4-yl`: 環集合の名前を囲む括弧を外す
            if j > i + 1 && j + 3 < b.len() && b[j] == b'-' && t[i + 1..j].contains(',') && (lc[j + 1..].starts_with("bi") || lc[j + 1..].starts_with("ter")) {
                if let Some(k) = t[j..].find(close).map(|k| j + k) {
                    let inner = &t[j + 1..k];
                    let after = t[k + 1..].chars().next();
                    // `(1,4'-bipiperidin-1'-yl)` は置換基の括弧なので外さない
                    let plain = close != ')' || !inner.contains('-');
                    // `methylenebis(2,2'-bipyridine)`: 倍数の括弧は残す
                    let plain = plain && !(matches!(after, None | Some(')')) && ["bis", "tris", "tetrakis"].iter().any(|m| lc[..i].ends_with(m)));
                    // `[1,1'-Biphenyl]2-yl`: 閉じ括弧の直後のロカントの前にハイフンを入れる
                    let digit_after = close != ')' && after.is_some_and(|c| c.is_ascii_digit());
                    if plain && !inner.contains(['[', '(', ' ']) && (matches!(after, None | Some('-' | ' ' | ',' | ')')) || digit_after) {
                        pieces.push(Piece::Src(last..i));
                        // `dimethoxy[1,1'-biphenyl]` → dimethoxy-1,1'-biphenyl
                        // (倍数 `Di[1,1'-biphenyl]-2-yl` の後には入れない)
                        let word = lc[..i].rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
                        let mult = ["di", "tri", "tetra", "bis", "tris", "tetrakis"].contains(&word);
                        if i > 0 && b[i - 1].is_ascii_alphabetic() && !mult {
                            pieces.push(Piece::Lit("-", i));
                        }
                        pieces.push(Piece::Src(i + 1..k));
                        if digit_after {
                            pieces.push(Piece::Lit("-", k));
                        }
                        last = k + 1;
                        i = k + 1;
                        continue;
                    }
                }
            }
            // `[2,3']bipyridinyl`, `(1,1')binaphthalenyl`
            if j > i + 1 && j + 2 < b.len() && b[j] == close as u8 && &lc[j + 1..j + 3] == "bi" && t[i + 1..j].contains(',') {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Src(i + 1..j));
                pieces.push(Piece::Lit("-", j));
                last = j + 1;
                i = j + 1;
                continue;
            }
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `o-` の後、同じ深さの括弧の外が芳香環の基を挟まずに糖に続く (`O-methyl-beta-D-glucopyranose`): オルトではなく、
/// 位置の書かれていない酸素
fn sugar_ahead(rest: &str) -> bool {
    let mut d = 0i32;
    let mut flat = String::new();
    for c in rest.chars() {
        match c {
            '(' | '[' | '{' => d += 1,
            ')' | ']' | '}' => d -= 1,
            ' ' if d == 0 => break,
            _ if d == 0 => flat.push(c),
            _ => {}
        }
        if d < 0 {
            break;
        }
    }
    let Some(k) = ["pyranos", "furanos", "pyranuron", "-d-gluco", "-d-galacto", "-d-manno", "-d-ribo"].iter().filter_map(|w| flat.find(w)).min() else { return false };
    !["phen", "benz", "tol", "anis", "pyrid", "cres", "xyl-", "aryl"].iter().any(|w| flat[..k].contains(w))
}

pub(super) fn omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    // `m-hydroxycrotonanilide` (CAS `Crotonanilide, m-hydroxy-`): 括弧の外の o/m/p はアニリドのフェニル (2'/3'/4')
    let lo = t.to_ascii_lowercase();
    let anilide = lo.rsplit([' ', '-', ',']).next().is_some_and(|w| w.ends_with("anilide") && w.len() > 7);
    // `gamma-piperidino-p-fluorobutyrophenone`: 鎖に 4 位があるので o/m/p はプライム付き
    let anilide = anilide || ["butyrophenone", "valerophenone", "hexanophenone"].iter().any(|w| lo.contains(w));
    let depth_at = |i: usize| b[..i].iter().map(|&c| match c { b'(' | b'[' | b'{' => 1i32, b')' | b']' | b'}' => -1, _ => 0 }).sum::<i32>();
    for i in 0..b.len().saturating_sub(2) {
        let lead_ok = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',');
        if lead_ok && matches!(b[i], b'o' | b'm' | b'p') && b[i + 1] == b'-' && (b[i + 2].is_ascii_alphabetic() || matches!(b[i + 2], b'(' | b'[')) && !(b[i] == b'o' && sugar_ahead(&lo[i + 2..])) {
            pieces.push(Piece::Src(last..i));
            // `p-phenylene` は二価: 1,4-phenylene
            let phenylene = t[i + 2..].to_ascii_lowercase().starts_with("phenylene");
            let primed = anilide && !phenylene && depth_at(i) == 0;
            pieces.push(Piece::Lit(
                match (b[i], phenylene) {
                    (b'o', false) if primed => "2'",
                    (b'm', false) if primed => "3'",
                    (_, false) if primed => "4'",
                    (b'o', false) => "2",
                    (b'm', false) => "3",
                    (_, false) => "4",
                    (b'o', true) => "1,2",
                    (b'm', true) => "1,3",
                    (_, true) => "1,4",
                },
                i,
            ));
            last = i + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 語頭の `di-2-thienyl ketone`, `Di-2-ethylhexyl phthalate`, `tri-4-tolyl phosphate`
/// → `bis(2-thienyl) ketone` (倍数の後にロカント付きの置換基)。
pub(super) fn di_locant_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if i > 0 && b[i - 1] != b' ' {
            continue;
        }
        let lo = t[i..].to_ascii_lowercase();
        let Some((m, rep)) = [("di-", "bis("), ("tri-", "tris("), ("tetra-", "tetrakis(")].into_iter().find(|(m, _)| lo.starts_with(m)) else { continue };
        let j = i + m.len();
        let mut k = j;
        while k < b.len() && (b[k].is_ascii_digit() || b[k] == b',' || b[k] == b'\'') {
            k += 1;
        }
        // `di-p-tolyl`
        if k == j && matches!(b.get(j), Some(b'o' | b'm' | b'p')) && b.get(j + 1) == Some(&b'-') {
            k = j + 1;
        }
        if k == j || b.get(k) != Some(&b'-') || !b.get(k + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let end = t[k..].find(' ').map_or(b.len(), |x| k + x);
        // 語の中に括弧があれば (`di-2-pyridinyl(...)`) 触らない。語が最後なら置換基ではない
        if end == b.len() || t[j..end].contains(['(', ')', '[', ']']) || !t[..end].ends_with("yl") {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(rep, i), Piece::Src(j..end), Piece::Lit(")", end), Piece::Src(end..b.len())];
        return di_locant_word(assemble(&n, &pieces));
    }
    n
}

/// 環の名前の前の角括弧のロカント `[1,3]thiazolidine`, `[2]benzopyran` (縮合名の成分の書き方)
/// を `1,3-thiazolidine` にする。縮合の接頭語の後 (`benzo[1,3]dioxole`) と環集合 (`[2,3']bi...`) はそのまま。
pub(super) fn bracketed_ring_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if b[i] != b'[' || !(i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j == i + 1 || b.get(j) != Some(&b']') || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            continue;
        }
        if t[j + 1..].starts_with("bi") || t[j + 1..].starts_with("ter") || super::ring_bridge(&t[j + 1..]) {
            continue;
        }
        // 多重母体の基本成分 `benzo[1,2-d:4,5-d']bis([1,3]thiazole)`
        if i > 0 && b[i - 1] == b'(' && ["]bis", "]tris", "]tetrakis"].iter().any(|w| t[..i - 1].ends_with(w)) {
            continue;
        }
        // 縮合の接頭語 `[1,2,4]triazolo[4,3-a]`: 語の後に縮合記述子が続く
        let w = t[j + 1..].find(|c: char| !c.is_ascii_lowercase()).map_or(b.len(), |k| j + 1 + k);
        if matches!(b.get(w), Some(b'[' | b'(')) || t[j + 1..w].ends_with('o') && w < b.len() && b[w] != b']' && b[w] != b'-' {
            continue;
        }
        // `4-[1,2,4]triazol-1-ylphenol`, `[1,2,3]triazol-1-ylbenzene`: 置換基 (`-1-yl`) なら丸括弧で囲む
        // (`4-1,2,4-triazol-1-yl` や `1,2,4-tri(azolyl)` に読まないように)
        let mut y = w;
        if b.get(y) == Some(&b'-') {
            let mut q = y + 1;
            while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',' || b[q] == b'H' || b[q] == b'\'') {
                q += 1;
            }
            if q > y + 1 && b.get(q) == Some(&b'-') {
                y = q + 1;
            }
        }
        let yl = t[y..].starts_with("yl") && y > w;
        // (`1H-[1,2,4]triazol-3-yl`: 指示水素ごと囲む)
        let mut h0 = i;
        if i >= 3 && b[i - 1] == b'-' && b[i - 2] == b'H' && b[i - 3].is_ascii_digit() {
            h0 = i - 3;
            while h0 > 0 && (b[h0 - 1].is_ascii_digit() || b[h0 - 1] == b',' || b[h0 - 1] == b'H') {
                h0 -= 1;
            }
        }
        let enclosed = h0 > 0 && b[h0 - 1] == b'(' && t.get(y + 2..).unwrap_or("").starts_with(')');
        // 前は名前の先頭・括弧か、ロカントだけ (`4-[1,2,4]triazol-1-yl`)。`3-methyl-[1,2,4]oxadiazol-5-yl` の
        // methyl はこの環の接頭語なので囲まない
        let bare_front = h0 == 0 || matches!(b[h0 - 1], b'(' | b'[' | b' ' | b'{') || b[h0 - 1] == b'-' && {
            let mut q = h0 - 1;
            while q > 0 && (b[q - 1].is_ascii_digit() || matches!(b[q - 1], b',' | b'\'')) {
                q -= 1;
            }
            q < h0 - 1 && (q == 0 || matches!(b[q - 1], b'(' | b'[' | b' ' | b'{' | b'-'))
        };
        if yl && !enclosed && bare_front {
            // `-yl` の後の `idene`, `ene` も含める
            let mut e = y + 2;
            for ext in ["idene", "idyne"] {
                if t[e..].starts_with(ext) {
                    e += ext.len();
                }
            }
            let pieces = [Piece::Src(0..h0), Piece::Lit("(", h0), Piece::Src(h0..i), Piece::Src(i + 1..j), Piece::Lit("-", j), Piece::Src(j + 1..e), Piece::Lit(")", e), Piece::Src(e..b.len())];
            return bracketed_ring_locants(assemble(&n, &pieces));
        }
        let pieces = [Piece::Src(0..i), Piece::Src(i + 1..j), Piece::Lit("-", j), Piece::Src(j + 1..b.len())];
        return bracketed_ring_locants(assemble(&n, &pieces));
    }
    n
}

/// アルカロイドの母体の名前の `3-alpha-(4-chlorophenyl)tropane`, `2-beta-carbomethoxy`: ロカントと面の記述子の間の
/// ハイフンを除く (`3alpha-(4-chlorophenyl)`)。母体が面の系のときだけ
pub(super) fn hyphenated_face_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["cevan", "corynan", "spirosol", "solanid", "picras", "cephalotaxan", "matridin", "veratraman", "hasubanan", "oxayohimban", "atisan", "thujan", "cedran", "tropan", "morphinan", "cinchonan", "ergolin", "yohimban", "ajmalan", "aspidospermidin", "eburnamenin", "aconitan", "crinan"].iter().any(|p| lo.contains(p)) {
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

/// `5-bromo-6-fluoroisatoic anhydride`: 慣用名の番号はアントラニル酸のもの (N の付く炭素が 2)。
/// 3,1-ベンゾオキサジンの番号に直す (3→8, 4→7, 5→6, 6→5)。OPSIN・PubChem と同じ。
pub(super) fn isatoic_locants(n: Normalized) -> Normalized {
    const ISATOIC: [&str; 7] = ["", "", "", "8", "7", "6", "5"];
    // `2-hexyl-3-methylmaleic anhydride`: マレイン酸の 2, 3 は furan-2,5-dione の 3, 4
    const MALEIC: [&str; 7] = ["", "", "3", "4", "", "", ""];
    let n = trivial_anhydride_locants(n, "isatoic anhydride", &ISATOIC);
    let n = trivial_anhydride_locants(n, "maleic anhydride", &MALEIC);
    // 接頭語の付いた `methylmaleic anhydride` (語の頭でないので慣用句の表では置き換わらない)
    let lo = n.text.to_ascii_lowercase();
    match lo.find("maleic anhydride") {
        Some(k) if k > 0 && n.text.as_bytes()[k - 1].is_ascii_alphabetic() || k > 0 && n.text.as_bytes()[k - 1] == b')' => {
            let e = k + "maleic anhydride".len();
            assemble(&n, &[Piece::Src(0..k), Piece::Lit("furan-2,5-dione", k), Piece::Src(e..n.text.len())])
        }
        _ => n,
    }
}

pub(super) fn trivial_anhydride_locants(n: Normalized, word: &str, map: &[&'static str; 7]) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(end) = lo.find(word) else { return n };
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let last0 = 0;
    let mut depth = 0i32;
    // 同じ語の中だけ (`3,3-dimethoxypropene maleic anhydride` の 3,3 は別の成分)
    let mut i = {
        let mut d = 0i32;
        let mut k = end;
        while k > 0 {
            match b[k - 1] {
                b')' | b']' | b'}' => d += 1,
                b'(' | b'[' | b'{' => d -= 1,
                b' ' if d == 0 => break,
                _ => {}
            }
            k -= 1;
        }
        k
    };
    let mut last = last0;
    while i < end {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // 外側の位置番号の並び `5-`, `5,6-`
        let lead = i == 0 || matches!(b[i - 1], b'-' | b' ');
        if depth == 0 && lead && b[i].is_ascii_digit() {
            let mut j = i;
            while j < end && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if b.get(j) == Some(&b'-') && t[i..j].split(',').all(|x| x.parse::<usize>().is_ok_and(|d| d < 7 && !map[d].is_empty())) {
                for (k, x) in t[i..j].split(',').enumerate() {
                    let at = i + t[i..j].split(',').take(k).map(|y| y.len() + 1).sum::<usize>();
                    pieces.push(Piece::Src(last..at));
                    pieces.push(Piece::Lit(map[x.parse::<usize>().unwrap_or(0)], at));
                    last = at + 1;
                }
            }
            i = j;
            continue;
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 括弧の中の `(1, 2, 4-triazol-1-yl)`, `(4 Cyanobenzyl)`: ロカントの間の空白を詰める
pub(super) fn spaced_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    let mut depth = 0i32;
    for i in 0..b.len() {
        // `2,2-difluorobenzo [d][1,3]dioxol-5-yl`, `imidazo [1,2-b]pyrazol-1-yl`: 縮合接頭語と縮合記述子の間の空白
        if b[i] == b' ' && i >= 4 && i + 1 < b.len() && b[i + 1] == b'[' && b[i - 1].eq_ignore_ascii_case(&b'o') && b[i - 4..i].iter().all(|c| c.is_ascii_alphabetic()) {
            let close = t[i + 1..].find(']').map(|k| i + 1 + k);
            let desc_ok = close.is_some_and(|c| {
                c > i + 2 && t[i + 2..c].bytes().all(|x| x.is_ascii_alphanumeric() || matches!(x, b',' | b'-' | b'\'' | b':')) && b.get(c + 1).is_some_and(|x| x.is_ascii_alphabetic() || *x == b'[')
            });
            if desc_ok {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        // `4,6-bis (1,1-dimethylethyl)`: 倍数と括弧の間の空白
        if b[i] == b' ' && i + 1 < b.len() && b[i + 1] == b'(' {
            let w = t[..i].rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("").to_ascii_lowercase();
            if matches!(w.as_str(), "bis" | "tris" | "tetrakis" | "pentakis" | "hexakis") {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        // `[4-(bromomethyl) benzoyl]`, `(2-isopropyl phenyl)`, `[t-butyl(dimethyl)silyl] oxybutyl` (括弧の中): 語の切れ目の空白
        if b[i] == b' ' && depth > 0 && i >= 2 && i + 1 < b.len() && b[i + 1].is_ascii_lowercase() {
            let prev_bracket = matches!(b[i - 1], b')' | b']');
            let prev_yl = t[..i].ends_with("yl") && !t[..i].ends_with("acyl");
            let next_word: String = t[i + 1..].chars().take_while(|c| c.is_ascii_lowercase()).collect();
            // 次の語全体 (空白か、この括弧の閉じまで): `pentyl prop-2-enoate` のエステルは空白のまま
            let mut d = 0i32;
            let tok: String = t[i + 1..]
                .chars()
                .take_while(|&c| {
                    match c {
                        '(' | '[' | '{' => d += 1,
                        ')' | ']' | '}' => d -= 1,
                        _ => {}
                    }
                    c != ' ' && d >= 0
                })
                .collect::<String>()
                .to_ascii_lowercase();
            let class_word = ["acid", "ester", "ether", "ketone", "salt", "and", "or", "compound", "with", "hydrochloride", "acetate", "chloride", "bromide", "iodide"].contains(&next_word.as_str())
                || ["ate", "ide", "ite"].iter().any(|x| tok.ends_with(x));
            if (prev_bracket || prev_yl) && !class_word && next_word.len() >= 3 {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth > 0 && i >= 2 && i + 1 < b.len() => {
                if b[i - 1] == b',' && b[i - 2].is_ascii_digit() && b[i + 1].is_ascii_digit() {
                    pieces.push(Piece::Src(last..i));
                    last = i + 1;
                } else if b[i - 1].is_ascii_digit() && matches!(b[i - 2], b'(' | b'[') && b[i + 1].is_ascii_alphabetic() {
                    pieces.push(Piece::Src(last..i));
                    pieces.push(Piece::Lit("-", i));
                    last = i + 1;
                }
            }
            _ => {}
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 置き換えでつながった `2-phenylamino3,4-dihydronaphthalen...`: 小文字の語の直後のロカント列 + `-` の前にハイフンを入れる。
pub(super) fn glued_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut at = vec![];
    for i in 3..b.len() {
        if !(b[i].is_ascii_digit() && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase() && b[i - 3].is_ascii_lowercase()) {
            continue;
        }
        if t[..i].ends_with("lambda") {
            continue;
        }
        let mut q = i;
        while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',') {
            q += 1;
        }
        if b.get(q) == Some(&b'-') && b.get(q + 1).is_some_and(|c| c.is_ascii_lowercase()) && b[q - 1].is_ascii_digit() {
            at.push(i);
        }
    }
    if at.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for &p in &at {
        pieces.push(Piece::Src(last..p));
        pieces.push(Piece::Lit("-", p));
        last = p;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `N-2-naphthylbenzamide`, `3-(allyloxy)-N-2-biphenylylbenzamide`: N- の後のロカント付きの基を括弧で囲む。
pub(super) fn n_locant_aryl(n: Normalized) -> Normalized {
    const ARYL: &[&str] = &[
        "biphenylyl", "naphthyl", "naphthalenyl", "pyridyl", "pyridinyl", "quinolyl", "quinolinyl", "isoquinolyl", "thienyl", "furyl", "anthryl", "phenanthryl",
        "thiazolyl", "pyrimidinyl", "pyrazinyl", "indolyl", "imidazolyl", "benzothiazolyl", "benzimidazolyl", "fluorenyl", "adamantyl", "norbornyl", "furanyl", "thiophenyl",
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = vec![];
    let mut last = 0;
    let mut i = 0;
    while i + 4 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if !(lead && t.as_bytes()[i] == b'N' && b[i + 1] == b'-' && b[i + 2].is_ascii_digit()) {
            i += 1;
            continue;
        }
        let mut q = i + 2;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        if b.get(q) != Some(&b'-') {
            i += 1;
            continue;
        }
        let Some(a) = ARYL.iter().filter(|a| lo[q + 1..].starts_with(**a)).max_by_key(|a| a.len()) else {
            i += 1;
            continue;
        };
        let e = q + 1 + a.len();
        // 後ろに母体の語が続く (`...ylbenzamide`); `N-2-naphthyl-` や語末なら不要
        // `N-3-pyridinylmethylamine` は (ピリジルメチル)アミンとも読めるので触らない
        if !b.get(e).is_some_and(|c| c.is_ascii_lowercase()) || ["methyl", "ethyl", "propyl", "butyl", "oxy", "thio", "amino", "carbonyl", "sulfonyl"].iter().any(|x| lo[e..].starts_with(x)) {
            i += 1;
            continue;
        }
        pieces.push(Piece::Src(last..i + 2));
        pieces.push(Piece::Lit("(", i + 2));
        pieces.push(Piece::Src(i + 2..e));
        pieces.push(Piece::Lit(")", e));
        last = e;
        i = e;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS `[1,1'-Biphenyl]-4-ol, 4'-fluoro-, 4-acetate` (倒置を戻すと `...biphenyl-4-ol 4-acetate`): 同じ位置の
/// OH のエステル `...biphenyl-4-yl acetate`
/// `benzo[e]1,4-thiazin-4-yl`, `chromeno[6,7-e]1,3-oxazin-8-one`: 縮合記述子の直後の複素環のロカントを括弧に
/// (`benzo[e][1,4]thiazin`)
/// `N(6)-benzoyl` → `N6-benzoyl`; CAS の `N-(9Z)-9-octadecen-1-yl-` → `N-[(9Z)-9-octadecen-1-yl]-`
/// (置換基の立体記述子が括弧なしで並びの中にある)。
pub(super) fn element_locant_parens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len().saturating_sub(3) {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if lead && matches!(b[i], b'N' | b'O' | b'S') && b[i + 1] == b'(' {
            let d = b[i + 2..].iter().take_while(|c| c.is_ascii_digit()).count();
            // (`N(3),N(5)-bis[...]`: 並びの途中の `,` も)
            if d > 0 && b.get(i + 2 + d) == Some(&b')') && (b.get(i + 3 + d) == Some(&b'-') || b.get(i + 3 + d) == Some(&b',') && t[i + 4 + d..].starts_with(['N', 'O', 'S'])) {
                let pieces = [Piece::Src(0..i + 1), Piece::Src(i + 2..i + 2 + d), Piece::Src(i + 3 + d..t.len())];
                return element_locant_parens(assemble(&n, &pieces));
            }
        }
        // `N-(9Z)-9-octadecen-1-yl`
        if b[i] == b'-' && b[i + 1] == b'(' && i >= 1 && b[i - 1].is_ascii_uppercase() {
            let Some(c) = t[i + 1..].find(')').map(|x| x + i + 1) else { continue };
            let inner = &t[i + 2..c];
            let ez = !inner.is_empty() && inner.split(',').all(|x| x.len() >= 2 && x.ends_with(['E', 'Z']) && x[..x.len() - 1].bytes().all(|c| c.is_ascii_digit()));
            if !ez || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(|x| x.is_ascii_digit()) {
                continue;
            }
            // 基の終わり: 最初の `yl` の後に `-`・大文字・語の終わりが来るところ
            let lo = t.to_ascii_lowercase();
            let mut k = c + 2;
            let mut end = None;
            while let Some(off) = lo[k..].find("yl") {
                let e = k + off + 2;
                match b.get(e) {
                    None | Some(b'-' | b' ' | b',') => {
                        end = Some(e);
                        break;
                    }
                    Some(x) if x.is_ascii_uppercase() => {
                        end = Some(e);
                        break;
                    }
                    _ => k = e,
                }
            }
            let Some(e) = end else { continue };
            let pieces = [Piece::Src(0..i + 1), Piece::Lit("[", i + 1), Piece::Src(i + 1..e), Piece::Lit("]", e), Piece::Src(e..t.len())];
            return element_locant_parens(assemble(&n, &pieces));
        }
    }
    n
}

pub(super) fn bare_fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    for i in 1..b.len() {
        if b[i - 1] != b']' || !b[i].is_ascii_digit() {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (文字で終わる: `[e]`, `[6,7-e]`, `[b]`) で、その前が `o`
        let Some(open) = t[..i - 1].rfind('[') else { continue };
        let desc = &t[open + 1..i - 1];
        if !desc.ends_with(|c: char| c.is_ascii_lowercase()) || desc.contains(['[', ']']) || !t[..open].ends_with('o') {
            continue;
        }
        let mut j = i;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j >= b.len() || b[j] != b'-' || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) || !t[i..j].contains(',') {
            continue;
        }
        hits.push((i, j + 1, format!("[{}]", &t[i..j])));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// プライムの後に語がそのまま続く `5'Bromo-2,2'-bifuran`, `2'fluoro-5-...`: ハイフンを入れる。
pub(super) fn primed_locant_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = vec![];
    let mut last = 0;
    for k in 1..b.len().saturating_sub(2) {
        if b[k] != b'\'' || !b[k - 1].is_ascii_digit() || !b[k + 1].is_ascii_alphabetic() || !b[k + 2].is_ascii_lowercase() {
            continue;
        }
        // ロカントの始まり: 語頭か区切りの後 (`1,2'...` の続きも)
        let mut st = k - 1;
        while st > 0 && (b[st - 1].is_ascii_digit() || matches!(b[st - 1], b',' | b'\'')) {
            st -= 1;
        }
        if st > 0 && !matches!(b[st - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            continue;
        }
        // 語は 3 文字以上の英字 (`1'lambda6` の λ 標記は除く)
        let run = b[k + 1..].iter().take_while(|c| c.is_ascii_alphabetic()).count();
        if run < 3 || t[k + 1..].to_ascii_lowercase().starts_with("lambda") {
            continue;
        }
        pieces.push(Piece::Src(last..k + 1));
        pieces.push(Piece::Lit("-", k + 1));
        last = k + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `4(aminomethyl)phenyl` (PubChem): ロカントと括弧の間のハイフンの抜け
pub(super) fn locant_paren_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for i in 1..b.len().saturating_sub(2) {
        if b[i] != b'(' || !b[i - 1].is_ascii_digit() || !b[i + 1].is_ascii_lowercase() {
            continue;
        }
        let ds = t[..i].after_last(|c: char| !c.is_ascii_digit());
        if ds > 0 && !matches!(b[ds - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            continue;
        }
        // 閉じ括弧の後は語が続く (接頭語)
        let mut depth = 0;
        let mut close = None;
        for (k, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(k);
                        break;
                    }
                }
                _ => {}
            }
        }
        if close.is_some_and(|c| b.get(c + 1).is_some_and(|x| x.is_ascii_lowercase())) {
            hits.push((i, i, "-".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `[(2-diethylamino)ethyl]`, `(3-trifluoromethyl)phenyl`: ロカント 1 つ + 倍数の基の括弧。
/// ロカントは外の鎖・環のもの (`2-(diethylamino)ethyl`)。
pub(super) fn misplaced_locant_bracket(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 3 < b.len() {
        // `bis(2-diphenylphosphino)ethyl` の括弧は倍数のもの
        if b[i] != b'(' || i > 0 && b[i - 1].is_ascii_alphabetic() {
            i += 1;
            continue;
        }
        let d = lo[i + 1..].bytes().take_while(|c| c.is_ascii_digit()).count();
        let q = i + 1 + d;
        if d == 0 || !lo[q..].starts_with('-') || lo[q + 1..].starts_with(|c: char| c.is_ascii_digit()) {
            i += 1;
            continue;
        }
        let w = &lo[q + 1..];
        let Some(m) = ["di", "tri", "tetra", "bis", "tris"].iter().find(|m| w.starts_with(*m)) else {
            i += 1;
            continue;
        };
        let wl = w.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let close = q + 1 + wl;
        // 倍数の後は語 (`diethylamino`)。閉じ括弧の後は鎖・環の語 (`ethyl`, `phenyl`)
        if wl <= m.len() + 3 || !lo[close..].starts_with(')') || !lo[close + 1..].starts_with(|c: char| c.is_ascii_lowercase()) {
            i += 1;
            continue;
        }
        // 中は決まった形だけ: `diethylamino`, `trifluoromethyl`, `diphenylphosphino`
        let inner = &w[m.len()..wl];
        let alk = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "benzyl", "phenyl"];
        let inner_ok = alk.iter().any(|a| inner == format!("{a}amino") || inner == format!("{a}phosphino") || inner == format!("{a}phosphanyl"))
            || ["fluoromethyl", "chloromethyl", "bromomethyl"].contains(&inner);
        if !inner_ok {
            i += 1;
            continue;
        }
        let tail = &lo[close + 1..];
        let tw = tail.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let word = &tail[..tw];
        if !["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "pentyl", "hexyl"].iter().any(|x| word.starts_with(x)) {
            i += 1;
            continue;
        }
        hits.push((i, close + 1, format!("{}-({})", &t[i + 1..q], &t[q + 1..close])));
        i = close + 1;
    }
    replace_hits(n, &t, hits)
}

/// `N'(2-chloro-4-methylphenyl)-N,N-dimethyl...`: 元素のロカントの後のハイフンの抜け。
pub(super) fn elem_locant_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b' ' | b'-' | b',');
        if !(lead && b[i] == b'N') {
            i += 1;
            continue;
        }
        let p = t[i + 1..].bytes().take_while(|&c| c == b'\'').count();
        let q = i + 1 + p;
        if p == 0 || q + 1 >= b.len() || b[q] != b'(' || !(b[q + 1].is_ascii_digit() || b[q + 1].is_ascii_lowercase()) {
            i += 1;
            continue;
        }
        hits.push((q, q, "-".to_string()));
        i = q + 1;
    }
    replace_hits(n, &t, hits)
}

/// `N,1-dimethylcyclohexylamine` (置換基 + amine の名前): N と環の位置を混ぜた倍数の接頭語は
/// `N-methyl-1-methylcyclohexylamine` に分ける (amine の N と置換基の環の位置は別の母体)。
pub(super) fn mixed_n_locant_ylamine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let body = lo.split(' ').next().unwrap_or("");
    if !body.ends_with("ylamine") {
        return n;
    }
    let b = lo.as_bytes();
    // 先頭か区切りの後の `N,1-di` / `1,N-di`
    for i in 0..b.len() {
        if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[') {
            continue;
        }
        let Some(dash) = lo[i..].find('-').map(|k| i + k) else { break };
        let locs: Vec<&str> = lo[i..dash].split(',').collect();
        if locs.len() != 2 || !locs.contains(&"n") || !locs.iter().any(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit())) {
            continue;
        }
        let rest = &lo[dash + 1..];
        let Some(x) = rest.strip_prefix("di") else { continue };
        // 単純な置換基 (methyl, ethyl, ...) だけ
        let Some(name) = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "allyl"].into_iter().find(|w| x.starts_with(w)) else { continue };
        let tail = dash + 3 + name.len();
        let l0 = &t[i..i + locs[0].len()];
        let l1 = &t[i + locs[0].len() + 1..dash];
        let x0 = &t[dash + 3..tail];
        let s = format!("{l0}-{x0}-{l1}-{x0}");
        return assemble(&n, &[Piece::Src(0..i), Piece::Lit(&s, i), Piece::Src(tail..t.len())]);
    }
    n
}

/// 縮合名の `benzo[c]-2,6-naphthyridin`, `pyrido[2,3-d]-1,3-oxazine`: 縮合記述子の後のロカントを角括弧にする。
/// `3(2H) pyridazinone`: 付加水素の後の空白をハイフンに。
pub(super) fn fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(5) {
        if b[i] == b'-' && b[i - 1] == b']' && b[i + 1].is_ascii_digit() {
            // 前の [..] は縮合記述子 (英字を含む)
            let Some(o) = t[..i - 1].rfind('[') else { continue };
            // `[c]`, `[2,3-d]`: 数字・記号と 1 文字ずつの英字だけ
            let d = &b[o + 1..i - 1];
            let desc = d.iter().any(|c| c.is_ascii_lowercase())
                && d.iter().all(|&c| c.is_ascii_digit() || b",'-:".contains(&c) || c.is_ascii_lowercase())
                && d.windows(2).all(|w| !(w[0].is_ascii_lowercase() && w[1].is_ascii_lowercase()));
            if !desc {
                continue;
            }
            let mut q = i + 1;
            while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',') {
                q += 1;
            }
            if q - (i + 1) < 3 || b.get(q) != Some(&b'-') || !b.get(q + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                continue;
            }
            let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..q), Piece::Lit("]", q), Piece::Src(q + 1..t.len())];
            return fusion_hetero_locants(assemble(&n, &pieces));
        }
        if b[i] == b')' && b[i - 1] == b'H' && b.get(i + 1) == Some(&b' ') && b.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()) {
            // `3(2H) pyridazinone` (直前が `数字(` で始まる付加水素)
            let Some(o) = t[..i].rfind('(') else { continue };
            if o == 0 || !b[o - 1].is_ascii_digit() || !t[o + 1..i - 1].bytes().all(|c| c.is_ascii_alphanumeric() || c == b',') {
                continue;
            }
            let lc = t[i + 2..].to_ascii_lowercase();
            if !(lc.contains("one") || lc.contains("ine") || lc.contains("ol")) || lc.starts_with("hydrochloride") || lc.starts_with("dihydro") {
                continue;
            }
            let pieces = [Piece::Src(0..i + 1), Piece::Lit("-", i + 1), Piece::Src(i + 2..t.len())];
            return fusion_hetero_locants(assemble(&n, &pieces));
        }
    }
    n
}

/// 接頭語の付く glycerol の O ロカント `1-O-hexadecylglycerol` → `1-hexadecylglycerol`
/// (glycerol の 1, 2, 3 は O の位置)。
pub(super) fn glycerol_o_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    let mut start = 0;
    for (w_end, _) in lc.match_indices("glycerol") {
        let end = w_end + "glycerol".len();
        if w_end == 0 || !lc.as_bytes()[w_end - 1].is_ascii_alphabetic() || lc[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        let ws = lc[..w_end].rfind(' ').map_or(0, |i| i + 1).max(start);
        let b = t.as_bytes();
        for i in ws + 1..w_end.saturating_sub(2) {
            if b[i] == b'-' && b[i + 1] == b'O' && b[i + 2] == b'-' && b[i - 1].is_ascii_digit() {
                pieces.push(Piece::Src(last..i + 1));
                last = i + 3;
            }
        }
        start = end;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `N-methyl3-oxo-...-sulfonamido`, `5-methyl2-furoate`, `ethyl5-amino-...-carboxylate`: yl の後のハイフン
/// (エステルの語なら空白) の抜け。`yl` + ロカント + `-` + 文字のときだけ
pub(super) fn yl_locant_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    let mut i = 2;
    while i < b.len() {
        // `[…-4-ylidene]amino3-(trifluoromethyl)benzoate`: オキシムのエステル
        let oxime = t[..i].ends_with("ylidene]amino");
        if !(b[i].is_ascii_digit() && (b[i - 1] == b'l' && b[i - 2] == b'y' || oxime)) {
            i += 1;
            continue;
        }
        let mut e = i;
        while e < b.len() && (b[e].is_ascii_digit() || b[e] == b',' || b[e] == b'\'') {
            e += 1;
        }
        // `2,6-dimethyl` / `4-methyl` (数字の後のハイフンと文字)、`1H-` は除く
        // (括弧の前 `(R)-ethyl2-(4-…)…carboxylate` は、エステルの語のときだけ)
        let bracket = e + 1 < b.len() && matches!(b[e + 1], b'(' | b'[' | b'{');
        if !(e + 1 < b.len() && b[e] == b'-' && (b[e + 1].is_ascii_alphabetic() || bracket) && b[e - 1].is_ascii_digit()) {
            i = e.max(i + 1);
            continue;
        }
        // 語 (空白で区切った部分) の括弧の外の yl で、語が -ate で終わればエステルの語
        // (`2-Methoxyphenyl3,4-dimethylbenzoate`, `Diethyl4-chlorobenzylphosphonate`)
        let tok_start = t[..i].rfind(' ').map_or(0, |k| k + 1);
        let depth: i32 = b[tok_start..i].iter().map(|&c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum();
        let tok_end = t[i..].find(' ').map_or(t.len(), |k| k + i);
        // (前に語があれば、その語がエステルの語: `Ethyl 4-(...)-5-methyl2-furoate` はハイフン)
        let ester = tok_start == 0 && depth == 0 && t[..tok_end].ends_with("ate");
        if (bracket || oxime) && !ester {
            i = e;
            continue;
        }
        hits.push((i, i, if ester { " " } else { "-" }.to_string()));
        i = e;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `N-` の後の 1 価の基の終わり。続けて書かれた母体の名前 (`methylpyridine-…`) とは表の語で切り分ける。
fn n_group_end(t: &str, i: usize, e: usize) -> Option<usize> {
    const WORDS: &[&str] = &[
        "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl", "phenyl", "benzyl", "hydroxy", "methoxy",
        "ethoxy", "propoxy", "phenoxy", "tert-butyl", "isopropyl", "isobutyl",
    ];
    let r = &t[i..e];
    // `N-(furan-2-yl)prop-2-enamido`, `N-[…]thiophene-2-carboxamido`
    if r.starts_with(['(', '[', '{']) {
        let mut d = 0i32;
        return r.char_indices().find(|&(_, c)| {
            d += matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32;
            d == 0
        }).map(|(k, _)| i + k + 1).filter(|&q| q < e);
    }
    let w = WORDS.iter().filter(|w| r.starts_with(**w)).max_by_key(|w| w.len())?;
    let after = &r[w.len()..];
    // (`methylsulfonyl…`, `benzyloxy…`, `ethylamino…` は 1 つの基)
    let same = ["sulf", "oxy", "amino", "idene", "sil", "ene", "sel", "carbam", "carbonyl", "az", "phos", "imino", "hydraz", "di"];
    let thio = after.starts_with("thio") && !["thiop", "thiol", "thiom", "thia"].iter().any(|x| after.starts_with(x));
    (after.starts_with(['-', '[']) || after.starts_with(|c: char| c.is_ascii_lowercase()) && !thio && !same.iter().any(|x| after.starts_with(x)) || after.starts_with("aze")).then_some(i + w.len())
}

/// `[N,3-dimethyl-2-(...)butanamido]`: N を含む接頭語を母体のすぐ前に移す (`2-(...)-N,3-dimethylbutanamido`)。
pub(super) fn n_block_last(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(e) = t[from..].find("amido").map(|x| x + from) {
        from = e + 5;
        // `N-ethylpropanamido acetate`: 括弧のないエステルの語
        let word = b.get(from) == Some(&b' ');
        if !matches!(b.get(from), Some(b')' | b']' | b'}' | b' ')) || ["sulfon", "sulphon"].iter().any(|w| t[..e].ends_with(w)) {
            continue;
        }
        // 括弧の始めと、その深さの文字の位置
        let mut depth = 0i32;
        let mut top = Vec::new();
        let mut s = e;
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => break,
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 && word => break,
                _ if depth == 0 => top.push(s - 1),
                _ => {}
            }
            s -= 1;
        }
        if (s == 0 || b[s - 1] == b' ') != word {
            continue;
        }
        top.reverse();
        let at = |i: usize| top.binary_search(&i).is_ok();
        let Some(&p) = top.iter().find(|&&i| b[i] == b'N' && matches!(b.get(i + 1), Some(b',' | b'-')) && (i == s || b[i - 1] == b'-')) else { continue };
        // ロカントの終わりのハイフン → 接頭語 → 次のロカントの前のハイフン
        let Some(h) = (p..e).find(|&i| b[i] == b'-') else { continue };
        if !t[p + 1..h].bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')) {
            continue;
        }
        // `6-chloro-N-methylpyridine-2-carboxamido`, `2-amino-N-cyclopropyl-4-methylpentanamido`: N の基の後に母体や
        // ほかの基が続き、環や鎖にも基がある → `N-methyl-N-(6-chloropyridine-2-carbonyl)amino`
        // (`N,2,7-trimethylpyrazolo…`: N の分を抜いた残りの基は環のもの)
        let own = h == p + 1;
        let count = t[p + 1..h].matches(',').count();
        let less = [("tetrakis", "tris"), ("tetra", "tri"), ("tris", "bis"), ("tri", "di"), ("bis", ""), ("di", "")];
        let drop = less.iter().find(|x| !own && count > 0 && t[h + 1..e].starts_with(x.0));
        if own || drop.is_some() {
            let g = h + 1 + drop.map_or(0, |m| m.0.len());
            if let Some(q) = n_group_end(&t, g, e) {
                let glued = b[q] != b'-';
                let rest = if glued { q } else { q + 1 };
                let tail = &t[rest..e];
                let acyl = [("-carbox", "-carbonyl"), ("anecarbox", "anecarbonyl"), ("an", "anoyl"), ("en", "enoyl"), ("yn", "ynoyl"), ("acet", "acetyl"), ("benz", "benzoyl"), ("form", "formyl")].iter().find(|x| tail.ends_with(x.0));
                // 前の接頭語があるか、続けて書かれた母体が括弧やヘテロ環の名前を含むとき
                let ring_acid = tail.contains("-carbox") || tail.ends_with("anecarbox");
                let need = word || !own || p != s || glued && (tail.contains(['[', '(', '{']) || t[..q].ends_with("oxy") || t[g..].starts_with(['(', '[', '{']) || tail.contains('-') && !ring_acid) || !glued && !ring_acid;
                if let Some(x) = acyl.filter(|_| need && (glued || tail.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '(' | '[' | '{')))) {
                    let front_end = if t[s..p].ends_with('-') { p - 1 } else { p };
                    let mut front = t[s..front_end].to_string();
                    if let Some(m) = drop {
                        let sep = if front.is_empty() { "" } else { "-" };
                        front = format!("{front}{sep}{}-{}{}", &t[p + 2..h], m.1, &t[g..q]);
                    }
                    // `(S)-N-(…)tetrahydrofuran-2-carboxamido`: 立体の記述子の後にもハイフン
                    let stereo = front.strip_prefix('(').and_then(|x| x.strip_suffix(')')).is_some_and(|x| x.bytes().all(|c| c.is_ascii_digit() || b"RSEZrsab,'".contains(&c)));
                    let mut v: Vec<Piece<'_>> = vec![Piece::Src(0..s), Piece::Lit("N-", p), Piece::Src(g..q), Piece::Lit("-N-(", p)];
                    if s < front_end {
                        v.push(Piece::Src(s..front_end));
                    }
                    if let Some(m) = drop {
                        if s < front_end {
                            v.push(Piece::Lit("-", p));
                        }
                        v.push(Piece::Src(p + 2..h));
                        v.push(Piece::Lit("-", h));
                        if !m.1.is_empty() {
                            v.push(Piece::Lit(m.1, h + 1));
                        }
                        v.push(Piece::Src(g..q));
                    }
                    if !front.is_empty() && (stereo || tail.starts_with(|c: char| c.is_ascii_digit())) {
                        v.push(Piece::Lit("-", front_end));
                    }
                    v.extend([Piece::Src(rest..e - x.0.len()), Piece::Lit(x.1, e), Piece::Lit(")amino", e), Piece::Src(e + 5..b.len())]);
                    return n_block_last(assemble(&n, &v));
                }
            }
        }
        // `1-methyl-N-phenyl-1H-indole-5-carboxamido` → `N-phenyl-N-(1-methyl-1H-indole-5-carbonyl)amino`
        let pyridine = ["isonicotin", "nicotin", "picolin"].iter().any(|w| t[..e].ends_with(w));
        if let Some(c) = t[..e].strip_suffix("-carbox").map(str::len).or(pyridine.then_some(e)) {
            // 接頭語の終わりと、残りの始め。`N-(...)thiophene-2-carboxamido` はハイフンなしで母体が続く
            let Some(q) = (h + 1..c).find(|&i| at(i) && b[i] == b'-') else { continue };
            let word = &t[h + 1..q];
            let (q, rest) = if word.ends_with("yl") || word.ends_with([')', ']', '}']) {
                (q, q + 1)
            } else if let Some(w) = (h + 2..q).find(|&i| at(i + 1) && matches!(b[i], b')' | b']' | b'}')).filter(|_| word.starts_with(['(', '[', '{'])) {
                (w + 1, w + 1)
            } else {
                continue;
            };
            // ほかの接頭語のない `N-methyl-1H-indole-5-carboxamido` は `n_alkyl_acylamino` で読む
            let single = h == p + 1;
            let bare = p == s && !t[rest..c].contains(['(', '[', '{']) && !["methyl", "ethyl", "oxy", "oxo", "fluoro", "chloro", "bromo", "iodo", "amino", "nitro", "yl"].iter().any(|w| t[rest..c].contains(w));
            if single && bare {
                continue;
            }
            let k = t[p + 1..h].matches(',').count();
            let less = [("tetrakis", "tris"), ("tetra", "tri"), ("tris", "bis"), ("tri", "di"), ("bis", ""), ("di", "")];
            let mult = less.iter().find(|x| k > 0 && t[h + 1..q].starts_with(x.0));
            if k > 0 && mult.is_none() {
                continue;
            }
            let x = h + 1 + mult.map_or(0, |m| m.0.len());
            let mut v = vec![Piece::Src(0..s), Piece::Lit("N-", p), Piece::Src(x..q), Piece::Lit("-N-(", q), Piece::Src(s..p)];
            if let Some(m) = mult {
                v.extend([Piece::Src(p + 2..h + 1), Piece::Lit(m.1, h), Piece::Src(x..q), Piece::Lit("-", q)]);
            }
            v.extend([Piece::Src(rest..c), Piece::Lit(if pyridine { "oyl)amino" } else { "-carbonyl)amino" }, c), Piece::Src(e + 5..b.len())]);
            return n_block_last(assemble(&n, &v));
        }
        let Some(q) = (h + 1..e).find(|&i| at(i) && b[i] == b'-' && b[i + 1].is_ascii_digit()) else { continue };
        // 残りの接頭語の終わり: 最後の置換基の後ろ (`)butanamido`)
        let Some(z) = (q + 1..e).rev().find(|&i| matches!(b[i], b')' | b']' | b'}')) else { continue };
        if !t[z + 1..e].bytes().all(|c| c.is_ascii_lowercase()) || z + 1 == e {
            continue;
        }
        let pieces = [Piece::Src(0..p), Piece::Src(q + 1..z + 1), Piece::Lit("-", z), Piece::Src(p..q), Piece::Src(z + 1..b.len())];
        return n_block_last(assemble(&n, &pieces));
    }
    n
}

/// `N-phenyl-N'-3-pyridinylthiourea`, `N''-2-thiazolylguanidine`: プライム付きの N のロカントの後のロカント付きの環の基を
/// 括弧に入れる → `N'-(3-pyridinyl)thiourea` (プライムなしの `N-2-pyridinyl` は別の書き換え)
pub(super) fn primed_n_locant_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..b.len() {
        if b[i] != b'N' || !(i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[')) {
            continue;
        }
        // プライム `N'-`, `N''-` か番号 `N2-`, `N4-` (`N~2~-` の正規化後)
        let mut j = i + 1;
        while b.get(j) == Some(&b'\'') {
            j += 1;
        }
        if j == i + 1 {
            while b.get(j).is_some_and(u8::is_ascii_digit) {
                j += 1;
            }
        }
        if j == i + 1 || b.get(j) != Some(&b'-') {
            continue;
        }
        let st = j + 1;
        let mut k = st;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k == st || b.get(k) != Some(&b'-') {
            continue;
        }
        let mut e = k + 1;
        while e < b.len() && b[e].is_ascii_lowercase() {
            e += 1;
        }
        let word = &t[k + 1..e];
        // 環の基の語尾 (`pyridinyl`, `thiazolyl`, `naphthyl`) の後に名前が続く。`-ylidene`, 鎖の基は除く
        let Some(cut) = ["pyridinyl", "pyridyl", "thiazolyl", "pyrimidinyl", "furyl", "furanyl", "thienyl", "naphthyl", "naphthalenyl", "quinolinyl", "quinolyl", "imidazolyl", "pyrazinyl", "benzothiazolyl", "oxazolyl", "pyrrolyl", "indolyl", "thiophenyl", "piperidinyl", "morpholinyl", "pyrazolyl", "isoxazolyl"]
            .iter()
            .filter(|r| word.contains(*r))
            .map(|r| word.find(r).unwrap() + r.len())
            .max()
        else {
            continue;
        };
        let ye = k + 1 + cut;
        if ye >= b.len() || !b[ye].is_ascii_lowercase() {
            continue;
        }
        hits.push((st, st, "(".to_string()));
        hits.push((ye, ye, ")".to_string()));
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
