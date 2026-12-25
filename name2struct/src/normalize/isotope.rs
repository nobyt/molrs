//! 同位体の記述。

use super::Normalized;
use super::rewrite::{Piece, assemble, replace_hits};

/// CAS の重水素 `phenyl-2,3,4,5,6-d5`, `Propane-1,1,3,3-d4`, `methyl-d3`
/// → `(2,3,4,5,6-2H5)phenyl`, `(1,1,3,3-2H4)Propane`, `(2H3)methyl`。
pub(super) fn cas_deuterium(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i] != b'd' || b[i - 1] != b'-' {
            continue;
        }
        let mut e = i + 1;
        while e < b.len() && b[e].is_ascii_digit() {
            e += 1;
        }
        // `pyrimidin-5,6-d2-2-amine`: 後ろに接尾語のロカント
        if e == i + 1 || !(e == b.len() || matches!(b[e], b')' | b']' | b',' | b' ') || b[e] == b'-' && b.get(e + 1).is_some_and(|c| c.is_ascii_digit())) {
            continue;
        }
        let count = &t[i + 1..e];
        let j = i - 1;
        let mut k = j;
        while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'\'')) {
            k -= 1;
        }
        let (locs, word_end) = if k < j && k > 0 && b[k - 1] == b'-' { (&t[k..j], k - 1) } else { ("", j) };
        let mut ws = word_end;
        while ws > 0 && b[ws - 1].is_ascii_alphabetic() {
            ws -= 1;
        }
        if ws == word_end || ws > 0 && !matches!(b[ws - 1], b'(' | b'[' | b' ' | b'-' | b')' | b']') {
            continue;
        }
        if !locs.is_empty() && locs.split(',').count() != count.parse::<usize>().unwrap_or(0) {
            continue;
        }
        let lit = if locs.is_empty() { format!("(2H{count})") } else { format!("({locs}-2H{count})") };
        // `2-methoxypyridine-4,5-d2`: 母体は語の途中から (`2-methoxy(4,5-2H2)pyridine`)。読めなければ lib.rs が
        // 挿入位置を右へずらして読み直す
        let shift = DEUT_SHIFT.with(|c| c.get());
        let at = if locs.is_empty() || shift == 0 { ws } else { ws + shift };
        if at >= word_end {
            DEUT_SHIFT.with(|c| c.set(usize::MAX));
            return n;
        }
        let pieces = [Piece::Src(0..at), Piece::Lit(&lit, at), Piece::Src(at..word_end), Piece::Src(e..b.len())];
        return cas_deuterium(assemble(&n, &pieces));
    }
    n
}

thread_local! {
    /// `cas_deuterium` の挿入位置のずれ (語頭から)。`usize::MAX` は語の外に出たしるし。
    pub static DEUT_SHIFT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// `2,2,2-tri(18F)fluoro`, `8,9-di(18F)fluoro`: 倍数の後の同位体の記述を前に (`(18F)trifluoro`)。
pub(super) fn isotope_after_mult(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || !b[i - 1].is_ascii_alphabetic();
        let Some(m) = ["di", "tri", "tetra", "penta", "hexa", "bis", "tris"].iter().filter(|m| lead && lo[i..].starts_with(*m)).max_by_key(|m| m.len()) else {
            i += 1;
            continue;
        };
        let q = i + m.len();
        // `(18F)`, `(2H)`: 数字 + 元素記号の括弧
        let iso = t[q..].strip_prefix('(').and_then(|x| {
            let d = x.bytes().take_while(|c| c.is_ascii_digit()).count();
            let e = x[d..].bytes().take_while(|c| c.is_ascii_alphabetic()).count();
            (d > 0 && (1..=2).contains(&e) && x[d..].starts_with(|c: char| c.is_ascii_uppercase()) && x[d + e..].starts_with(')')).then_some(d + e + 2)
        });
        let Some(len) = iso else {
            i += 1;
            continue;
        };
        // 後ろは元素の接頭語 (`fluoro`, `chloro`, `bromo`, `iodo`)
        if !["fluoro", "chloro", "bromo", "iodo"].iter().any(|x| lo[q + len..].starts_with(x)) {
            i += 1;
            continue;
        }
        let mm = match *m {
            "bis" => "di",
            "tris" => "tri",
            x => x,
        };
        hits.push((i, q + len, format!("{}{mm}", &t[q..q + len])));
        i = q + len;
    }
    replace_hits(n, hits)
}

/// `i` 番目の文字が、核種を並べた括弧 `(3-13C,6-14C)` の中の元素記号か。
pub(super) fn in_isotopes(b: &[u8], i: usize) -> bool {
    let Some(open) = b[..i].iter().rposition(|&c| matches!(c, b'(' | b')')).filter(|&k| b[k] == b'(') else { return false };
    let Some(close) = b[i..].iter().position(|&c| matches!(c, b'(' | b')')).map(|k| i + k).filter(|&k| b[k] == b')') else { return false };
    let Ok(t) = std::str::from_utf8(&b[open + 1..close]) else { return false };
    let mut any = false;
    for x in t.split(',') {
        let x = x.rsplit_once('-').map_or(x, |y| y.1);
        let k = x.bytes().take_while(u8::is_ascii_digit).count();
        let el = x[k..].trim_end_matches(|c: char| c.is_ascii_digit());
        if el.is_empty() {
            continue;
        }
        let known = matches!(el, "H" | "C" | "N" | "O" | "F" | "P" | "S" | "Cl" | "Br" | "I" | "Se" | "Si" | "B");
        if !known || !x[..k].parse::<u16>().is_ok_and(|m| m >= 8 || el == "H" && m > 0) {
            return false;
        }
        any = true;
    }
    any
}
