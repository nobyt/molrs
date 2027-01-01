//! `gamma-butyrolactone`, `epsilon-caprolactam` の番号と、複素環・ナフタレンの位置を言うギリシャ文字。

use super::bridged::open_of;
use super::*;

/// 環の大きさを言うギリシャ文字とその鎖の位置
const GREEK: &[(&str, usize)] = &[("beta", 3), ("gamma", 4), ("delta", 5), ("epsilon", 6)];
/// 鎖の名前と炭素の数。ギリシャ文字のないときは末端で閉じる
const CHAIN: &[(&str, usize)] = &[("propio", 3), ("butyro", 4), ("valero", 5), ("capro", 6)];

/// 語の前 (と CAS の転置の後) の、同じ深さの数字のロカント
fn outer_locants(lo: &str, from: usize, to: usize) -> Vec<usize> {
    let b = lo.as_bytes();
    let mut out = Vec::new();
    let mut depth = 0;
    let mut i = from;
    while i < to {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'0'..=b'9' if depth == 0 && (i == from || matches!(b[i - 1], b'-' | b',' | b' ')) => {
                let e = i + lo[i..to].bytes().take_while(u8::is_ascii_digit).count();
                if matches!(b.get(e), Some(b'-' | b',')) {
                    out.push(lo[i..e].parse().unwrap_or(99));
                }
                i = e;
                continue;
            }
            _ => {}
        }
        i += 1;
    }
    out
}

/// `3-acetoxy-gamma-butyrolactone`, `alpha,alpha-dimethyl-beta-propiolactone`, `3-amino-epsilon-caprolactam`:
/// 番号は酸の鎖 (カルボニルが 1、α が 2)。鎖にない番号 (`7-heptylcaprolactone`) があれば環の番号。
/// lexicon の `lactone<鎖>x<閉じる位置>` (鎖の番号)・`…r` (環の番号) に直す
pub(super) fn lactones(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (kind, tag) in [("lactone", "lactone"), ("lactam", "lactam")] {
        for (k, _) in lo.match_indices(kind) {
            let end = k + kind.len();
            if b.get(end).is_some_and(u8::is_ascii_alphanumeric) {
                continue;
            }
            let Some(&(w, len)) = CHAIN.iter().find(|(w, _)| lo[..k].ends_with(w)) else { continue };
            let mut s = k - w.len();
            // (`beta-thiopropiolactone` は環の S)
            if lo[..s].ends_with("thio") {
                continue;
            }
            let mut close = len;
            if let Some((g, p)) = GREEK.iter().find(|(g, _)| lo[..s].strip_suffix('-').is_some_and(|h| h.ends_with(g))) {
                let at = s - 1 - g.len();
                if at == 0 || !b[at - 1].is_ascii_alphabetic() && b[at - 1] != b',' {
                    if *p > len {
                        continue;
                    }
                    s = at;
                    close = *p;
                }
            } else if s >= 2 && b[s - 1] == b'-' && b[s - 2] as usize == b'0' as usize + len && (s == 2 || matches!(b[s - 3], b'-' | b' ')) && (s > 2 || len == 4) {
                // `2,2-dimethyl-4-butyrolactone`
                s -= 2;
            } else if s > 0 && b[s - 1] == b'-' && s >= 2 && b[s - 2].is_ascii_digit() {
                continue;
            }
            // 同じ深さの接頭語の並びの先頭
            let mut st = s;
            while st > 0 {
                match b[st - 1] {
                    b')' | b']' | b'}' => match open_of(b, st - 1) {
                        Some(o) => st = o,
                        None => break,
                    },
                    b'(' | b'[' | b'{' | b' ' | b';' => break,
                    _ => st -= 1,
                }
            }
            let mut locs = outer_locants(&lo, st, s);
            if lo[end..].starts_with(", ") {
                let e = lo[end + 2..].find([' ', ';']).map_or(lo.len(), |x| end + 2 + x);
                locs.extend(outer_locants(&lo, end + 2, e));
            }
            let ring = locs.iter().any(|&l| l > len || l == 1);
            hits.push((s, end, format!("{tag}{}x{}{}", ["three", "four", "five", "six"][len - 3], ["three", "four", "five", "six"][close - 3], if ring { "r" } else { "" })));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2-(alpha-furyl)`, `beta-pyridyl`, `alpha-naphthoxy`, `alpha-pyridone`: 環の位置を言うギリシャ文字
pub(super) fn greek_ring_position(n: Normalized) -> Normalized {
    const HET: &[&str] = &["furyl", "thienyl", "pyridyl", "pyrrolyl", "thenoyl", "thienoyl", "furoyl", "furoic", "thiophenecarbox", "picolyl", "pyridone", "pyrrolidone", "pyrrolidinone", "pyridinecarbox", "furanyl", "thiophenyl", "pyridinyl", "quinolyl", "chloropyridine", "bromopyridine", "aminopyridine"];
    const NAPH: &[&str] = &["naphthoxy", "naphthoyl", "naphthoic", "naphthoate", "naphthylamin", "naphthamid", "naphthonitrile", "naphthaldehyde", "naphthalenesulfon", "naphthylmethyl", "naphthoquinolin"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (g, k) in [("alpha-", 0), ("beta-", 1), ("gamma-", 2)] {
        for (i, _) in lo.match_indices(g) {
            if i > 0 && (b[i - 1].is_ascii_alphanumeric() || matches!(b[i - 1], b',' | b'\'')) {
                continue;
            }
            let r = &lo[i + g.len()..];
            // (`alpha-pyridylcinnamic acid`, `beta-furylchalcone` の α・β は母体の鎖)
            if let Some(e) = r.find("yl") {
                if ["cinnam", "chalcon", "acryl", "propion", "propen", "butyr", "styr", "croton", "alanin", "glycin", "phenethyl", "ethyl"].iter().any(|w| r[e + 2..].starts_with(w)) {
                    continue;
                }
            }
            if HET.iter().any(|w| r.starts_with(w)) && !(k == 2 && !r.starts_with("pyrid") && !r.starts_with("picol") && !r.starts_with("quinol")) {
                hits.push((i, i + g.len() - 1, (k + 2).to_string()));
            } else if k < 2 && NAPH.iter().any(|w| r.starts_with(w)) && !r.starts_with("naphthoquinolin") {
                hits.push((i, i + g.len() - 1, (k + 1).to_string()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `alpha-cyano-3-phenoxyphenylmethyl`, `alpha-(3-chlorophenyl)phenylmethoxy`: α はメチレンなので benzyl と読む
pub(super) fn alpha_phenylmethyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("phenylmeth") {
        let tail = &lo[k + 10..];
        let (len, rep) = if tail.starts_with("oxy") {
            (13, "benzyloxy")
        } else if tail.starts_with("yl") && !tail.starts_with("ylene") && !tail.starts_with("ylidene") {
            (12, "benzyl")
        } else if tail.starts_with("anol") {
            (14, "benzenemethanol")
        } else {
            continue;
        };
        // (`1-triphenylmethyl-`, `4-biphenylmethanol`)
        if ["di", "tri", "bi", "ter"].iter().any(|w| lo[..k].ends_with(w)) {
            continue;
        }
        let mut s = k;
        let mut alpha = false;
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => match open_of(b, s - 1) {
                    Some(o) => s = o,
                    None => break,
                },
                b'(' | b'[' | b'{' | b' ' | b';' => break,
                _ => s -= 1,
            }
            alpha |= (lo[s..].starts_with("alpha-") || lo[s..].starts_with("alpha,alpha-")) && (s == 0 || matches!(b[s - 1], b'-' | b' ' | b'(' | b'[' | b'{'));
        }
        if alpha {
            hits.push((k, k + len, rep.into()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
