//! ロカントの書き方: 元素・o/m/p のロカント、抜けた括弧とハイフン、空白。

use super::Normalized;
use super::rewrite::{Piece, assemble, match_close, replace_hits};

/// 小文字にされた N ロカント `n-(2-bromophenyl)benzamide`, `n,n'-...`, `n-hydroxy` → `N-`
/// (`n-butyl` などの直鎖の n は残す)
pub(super) fn lower_n_locant(n: Normalized) -> Normalized {
    lower_n_locant_impl(n, false)
}

fn lower_n_locant_impl(n: Normalized, strong_before: bool) -> Normalized {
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

/// `N-1,3,4-thiadiazol-2-ylpropanamide`, `N-1,3-thiazol-2-ylacetamide`: N のロカントの後のロカント付きの環の基を
/// 括弧に入れる → `N-(1,3,4-thiadiazol-2-yl)propanamide`。基の後に名前が続くときだけ
pub(super) fn n_locant_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 3 < b.len() {
        let at_start = i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[');
        if !(at_start && b[i] == b'N' && b[i + 1] == b'-' && b[i + 2].is_ascii_digit()) {
            i += 1;
            continue;
        }
        let st = i + 2;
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

/// `N(6)-benzoyl` → `N6-benzoyl`; CAS の `N-(9Z)-9-octadecen-1-yl-` → `N-[(9Z)-9-octadecen-1-yl]-`
/// (置換基の立体記述子が括弧なしで並びの中にある)。
pub(super) fn element_locant_parens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len().saturating_sub(3) {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if lead && matches!(b[i], b'N' | b'O' | b'S') && b[i + 1] == b'(' {
            let d = b[i + 2..].iter().take_while(|c| c.is_ascii_digit()).count();
            if d > 0 && b.get(i + 2 + d) == Some(&b')') && b.get(i + 3 + d) == Some(&b'-') {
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
    replace_hits(n, hits)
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
        return n.replaced(i..tail, &s);
    }
    n
}

/// `p,p'-octylidenebisphenol`, `o,p'-DDT`: 2 つの環の o/m/p (小文字だけ。`O,O'-`, `P,P'-` は元素のロカント)
pub(super) fn primed_omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for (w, to) in [("p,p'-", "4,4'-"), ("m,m'-", "3,3'-"), ("o,o'-", "2,2'-"), ("o,p'-", "2,4'-")] {
        if let Some(k) = t.find(w) {
            if k == 0 || matches!(t.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'-') {
                return primed_omp_locants(n.replaced(k..k + w.len(), to));
            }
        }
    }
    n
}

/// o-, m-, p- のロカント (ベンゼン環の 2, 3, 4 位) を数字にする。
pub(super) fn omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    // `m-hydroxycrotonanilide` (CAS `Crotonanilide, m-hydroxy-`): 括弧の外の o/m/p はアニリドのフェニル (2'/3'/4')
    let lo = t.to_ascii_lowercase();
    let anilide = lo.rsplit([' ', '-', ',']).next().is_some_and(|w| w.ends_with("anilide") && w.len() > 7);
    let depth_at = |i: usize| b[..i].iter().map(|&c| match c { b'(' | b'[' | b'{' => 1i32, b')' | b']' | b'}' => -1, _ => 0 }).sum::<i32>();
    for i in 0..b.len().saturating_sub(2) {
        let lead_ok = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',');
        if lead_ok && matches!(b[i], b'o' | b'm' | b'p') && b[i + 1] == b'-' && (b[i + 2].is_ascii_alphabetic() || matches!(b[i + 2], b'(' | b'[')) {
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
        return primed_locant_paren(n.inserted(i, "-"));
    }
    n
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
        let ds = t[..i].rfind(|c: char| !c.is_ascii_digit()).map_or(0, |k| k + 1);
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
    replace_hits(n, hits)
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
    replace_hits(n, hits)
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

/// `3(2H)pyridazinone`: 指示水素の括弧の後のハイフンの抜け → `3(2H)-pyridazinone`
pub(super) fn indicated_h_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(4) {
        if b[i] == b'(' && b[i - 1].is_ascii_digit() {
            let mut j = i + 1;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j > i + 1 && b.get(j) == Some(&b'H') && b.get(j + 1) == Some(&b')') && b.get(j + 2).is_some_and(|c| c.is_ascii_lowercase()) {
                let e = j + 2;
                // ロカントだけが前にある (`6-...-3(2H)pyridazinone`, 語頭の `3(2H)pyridazinone`)
                let mut s0 = i - 1;
                while s0 > 0 && b[s0 - 1].is_ascii_digit() {
                    s0 -= 1;
                }
                if s0 == 0 || matches!(b[s0 - 1], b'-' | b' ' | b'(') {
                    return indicated_h_hyphen(n.inserted(e, "-"));
                }
            }
        }
    }
    n
}

/// 付加水素の前の空白・ハイフン `naphthyridin-1 (2H)-one`, `3,4-dihydro-1-(2H)-naphthalenone` を詰める。
pub(super) fn added_h_gap(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(4) {
        if !(b[i] == b' ' || b[i] == b'-') || !b[i - 1].is_ascii_digit() || b[i + 1] != b'(' {
            continue;
        }
        // `(2H)`, `(4aH)` の後が `-` か `)`
        let Some(close) = t[i + 1..].find(')').map(|k| i + 1 + k) else { continue };
        let inner = &t[i + 2..close];
        let ok = inner.ends_with('H') && inner.len() >= 2 && inner[..inner.len() - 1].chars().all(|c| c.is_ascii_alphanumeric() || c == ',') && inner.starts_with(|c: char| c.is_ascii_digit());
        // ハイフンのときは前が `-1-` の形 (`1-(2H)-naphthalenone`)
        let hy_ok = b[i] == b' ' || (i >= 2 && b[i - 2] == b'-');
        if ok && hy_ok && matches!(b.get(close + 1), Some(b'-') | Some(b')') | Some(b' ')) {
            return added_h_gap(n.removed(i..i + 1));
        }
    }
    n
}

/// `pyridazin-3(2H)-on-6-yl`, `isoxazol-5-on-4-yl`: 母音の落ちた one の後の基の接尾語 → `-one-6-yl`
pub(super) fn elided_one_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = t[from..].find("-on-") {
        let i = from + off;
        from = i + 1;
        let mut j = i + 4;
        while j < b.len() && (b[j].is_ascii_digit() || matches!(b[j], b',' | b'\'') || (b[j].is_ascii_lowercase() && j > i + 4 && b[j - 1].is_ascii_digit() && b.get(j + 1) == Some(&b'-'))) {
            j += 1;
        }
        if j > i + 4 && b.get(j) == Some(&b'-') && t[j + 1..].starts_with("yl") {
            return elided_one_yl(n.inserted(i + 3, "e"));
        }
    }
    n
}
