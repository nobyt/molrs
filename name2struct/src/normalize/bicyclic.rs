//! ショウノウの仲間の慣用名: `(1S)-(+)-10-camphorsulfonic acid`, `3-bromocamphor`, `(-)-camphanic chloride`,
//! `D-camphoric acid`, `camphorsultam`, `borneol`, `menthol`。

use super::{replace_hits, Normalized};

/// 母体の前の旋光の符号と立体
#[derive(Default)]
struct Head {
    /// 置き換えの始まり
    at: usize,
    /// Some(true) = (+), D
    plus: Option<bool>,
    /// `(1S)`, `(R)` など (括弧なし)
    rs: Option<String>,
}

fn head(lo: &str, end: usize) -> Head {
    let mut h = Head { at: end, ..Head::default() };
    loop {
        let s = &lo[..h.at];
        let mut hit = false;
        for (w, p) in [
            ("(+/-)-", None), ("(+-)-", None), ("(+,-)-", None), ("dl-", None), ("rac-", None), ("(dl)-", None), ("(+)-", Some(true)), ("(-)-", Some(false)), ("(+) ", Some(true)), ("(-) ", Some(false)),
            ("(d)-", Some(true)), ("(l)-", Some(false)), ("d-(+)-", Some(true)), ("l-(-)-", Some(false)), ("d-", Some(true)), ("l-", Some(false)), ("d(+)-", Some(true)), ("l(-)-", Some(false)),
        ] {
            if let Some(r) = s.strip_suffix(w) {
                if r.is_empty() || r.ends_with([' ', '-', '(', '[']) && !(w.starts_with(['d', 'l', 'r']) && r.ends_with('-') && !r.ends_with(")-")) {
                    h.at = r.len();
                    h.plus = p;
                    hit = true;
                    break;
                }
            }
        }
        if !hit && h.rs.is_none() && s.ends_with(")-") {
            if let Some(o) = s.rfind('(') {
                let x = &s[o + 1..s.len() - 2];
                let ok = |y: &str| matches!(y, "r" | "s") || y.len() > 1 && y.ends_with(['r', 's']) && y[..y.len() - 1].bytes().all(|c| c.is_ascii_digit());
                if !x.is_empty() && x.split(',').all(ok) && (o == 0 || s[..o].ends_with([' ', '-', '('])) {
                    h.rs = Some(x.to_ascii_uppercase());
                    h.at = o;
                    hit = true;
                }
            }
        }
        if !hit {
            return h;
        }
    }
}

/// 立体の部分。符号だけなら `d` (右旋性のもの) か `l` の配置
fn block(h: &Head, first: &str, d: &str, l: &str) -> String {
    match (&h.rs, h.plus) {
        // `(S)-` は 1 位
        (Some(x), _) if x.len() == 1 => format!("({first}{x})-"),
        // `(1S)-` だけなら残りの位置も決まる
        (Some(x), _) if x.len() == 2 && d.starts_with(x.as_str()) => format!("({d})-"),
        (Some(x), _) if x.len() == 2 && l.starts_with(x.as_str()) => format!("({l})-"),
        (Some(x), _) => format!("({x})-"),
        (None, Some(true)) if !d.is_empty() => format!("({d})-"),
        (None, Some(false)) if !l.is_empty() => format!("({l})-"),
        _ => String::new(),
    }
}

/// (-)-スルタム = (1S,2R,4R)、`(1S)-` も同じ化合物。番号のない 1 文字は C2
fn sultam_block(h: &Head) -> &'static str {
    let (minus, plus) = ("(1S,2R,4R)-", "(1R,2S,4S)-");
    match (&h.rs, h.plus) {
        (Some(x), _) if matches!(x.as_str(), "R" | "1S" | "2R" | "1S,2R" | "1S,2R,4R") => minus,
        (Some(x), _) if matches!(x.as_str(), "S" | "1R" | "2S" | "1R,2S" | "1R,2S,4S") => plus,
        (None, Some(true)) => plus,
        (None, Some(false)) => minus,
        _ => "",
    }
}

pub(super) fn bicyclic_trivials(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["camph", "born", "menthol"].iter().any(|w| lo.contains(w)) {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let word_end = |e: usize| b.get(e).is_none_or(|c| !c.is_ascii_alphanumeric());
    // 前に置換基が付いているか (`3-bromocamphor`)
    let bare = |at: usize| at == 0 || matches!(b[at - 1], b' ' | b'(' | b'[');
    for (i, _) in lo.match_indices("camph") {
        let r = &lo[i..];
        if i >= 3 && lo[..i].ends_with("nor") {
            if r.starts_with("camphor") && word_end(i + 7) {
                hits.push((i, i + 7, "bornan-2-one".into()));
            }
            continue;
        }
        // スルタム
        if r.starts_with("camphorsultam") {
            let e = i + "camphorsultam".len();
            let s = ["10,2-", "2,10-"].iter().find(|w| lo[..i].ends_with(**w)).map_or(i, |w| i - w.len());
            let mut h = head(&lo, s);
            // 名前の頭の `(S)-(+)-(2-butenoyl)-2,10-camphorsultam` もスルタムの立体 (窒素の炭素 C2)
            let lead = ["(r)-", "(s)-"].iter().find(|w| lo.starts_with(**w)).filter(|_| h.at > 4 && h.rs.is_none() && word_end(e) && e == lo.len());
            if let Some(w) = lead {
                h.rs = Some(w[1..2].to_ascii_uppercase());
                let k = ["(+)-", "(-)-"].iter().find(|x| lo[4..].starts_with(**x)).map_or(4, |x| 4 + x.len());
                hits.push((0, k, String::new()));
            }
            let rs = sultam_block(&h);
            hits.push((h.at, e, format!("{rs}bornanesultam")));
            continue;
        }
        // スルホン酸
        let sulf = ["camphorsulf", "camphor-10-sulf", "camphor-8-sulf", "camphor-sulf", "camphor sulfonic", "camphor sulfonate", "camphor-10-yl-sulf", "camphor-10 sulf"].iter().find(|w| {
            let k = w.find("sulf").unwrap_or(0);
            r.starts_with(&w[..k]) && (r[k..].starts_with(&w[k..]) || w.ends_with("sulf") && r[k..].starts_with("sulph"))
        });
        if let Some(w) = sulf {
            let k = w.find("sulf").unwrap_or(0);
            if !["on", "in", "am", "hon", "hin", "ham"].iter().any(|x| r[k + 4..].starts_with(x)) {
                continue;
            }
            let (s, loc) = match lo[..i].strip_suffix('-').map(|x| (x, x.trim_end_matches(|c: char| c.is_ascii_digit()))) {
                Some((x, y)) if x.len() > y.len() && (y.is_empty() || y.ends_with([' ', '-', '(', '['])) => (y.len(), x[y.len()..].to_string()),
                _ => (i, if w.contains("-8-") { "8".into() } else { "10".into() }),
            };
            let h = head(&lo, s);
            let pre = if bare(h.at) { block(&h, "1", "1S,4R", "1R,4S") } else { block(&Head { plus: None, rs: h.rs.clone(), at: 0 }, "1", "", "") };
            let sep = if h.at > 0 && b[h.at - 1].is_ascii_alphabetic() { "-" } else { "" };
            let (e, tail) = if r[k..].starts_with("sulph") { (i + k + 5, "sulf") } else { (i + k, "") };
            hits.push((h.at, e, format!("{sep}{pre}2-oxobornane-{loc}-{tail}")));
            continue;
        }
        if r.starts_with("camphorquinone") && word_end(i + 14) {
            let h = head(&lo, i);
            hits.push((h.at, i + 14, format!("{}bornane-2,3-dione", block(&h, "1", "1S,4R", "1R,4S"))));
            continue;
        }
        let acid = [("camphoric acid", "ic acid"), ("camphorate", "ate")].iter().find(|w| r.starts_with(w.0) && word_end(i + w.0.len()));
        if let Some((w, x)) = acid {
            let h = head(&lo, i);
            // (`tris[3-(trifluoroacetyl)-d-camphorate]`: ショウノウのエノラート)
            if bare(h.at) && !lo.contains("tris") && !lo.contains("bis") && !lo.contains("oyl") && !lo.contains("methylene") {
                hits.push((h.at, i + w.len(), format!("{}1,2,2-trimethylcyclopentane-1,3-dicarboxyl{x}", block(&h, "1", "1R,3S", "1S,3R"))));
            }
            continue;
        }
        let acid = [("camphanic acid chloride", "carbonyl chloride"), ("camphanic acid", "carboxylic acid"), ("camphanic chloride", "carbonyl chloride"), ("camphanate", "carboxylate"), ("camphanoyl", "carbonyl")].iter().find(|w| r.starts_with(w.0));
        if let Some((w, x)) = acid {
            let h = head(&lo, i);
            let s = format!("{}4,7,7-trimethyl-3-oxo-2-oxabicyclo[2.2.1]heptane-1-{x}", block(&h, "1", "1R,4S", "1S,4R"));
            let acyl = *w == "camphanoyl" && !r[w.len()..].starts_with([' ', ')', ']']);
            hits.push((h.at, i + w.len(), if acyl { format!("[{s}]") } else { s }));
            continue;
        }
        if r.starts_with("camphor") && (word_end(i + 7) || r[7..].starts_with("oxime")) {
            let h = head(&lo, i);
            if bare(h.at) {
                if h.at < i {
                    hits.push((h.at, i + 7, format!("{}bornan-2-one", block(&h, "1", "1R,4R", "1S,4S"))));
                }
            } else if h.at == i && b[i - 1] != b'-' || h.at < i {
                // `3-bromocamphor`, `3-bromo-(+)-camphor`
                hits.push((h.at, i + 7, format!("{}bornan-2-one", h.rs.as_ref().filter(|x| x.len() > 1).map_or(String::new(), |x| format!("({x})-")))));
            }
        }
    }
    for w in ["bornane-10,2-sultam", "bornane-2,10-sultam"] {
        for (i, _) in lo.match_indices(w) {
            let h = head(&lo, i);
            // `N-acetyl-(2R)-bornane-10,2-sultam`: 立体は N-置換基の前に
            let b = sultam_block(&h);
            if !b.is_empty() && lo.starts_with("n-") && !lo[..h.at].contains(' ') && i + w.len() == lo.len() {
                let k = if lo[..h.at].ends_with('-') && lo[..h.at].trim_end_matches('-').ends_with(|c: char| c.is_ascii_alphabetic() || c == ']' || c == ')') { h.at - 1 } else { h.at };
                hits.push((0, 0, b.into()));
                hits.push((k, lo.len(), "bornanesultam".into()));
            } else {
                hits.push((h.at, i + w.len(), format!("{b}bornanesultam")));
            }
        }
    }
    for (w, x) in [("isoborneol", ("1S,2S,4S", "1R,2R,4R")), ("borneol", ("1R,2S,4R", "1S,2R,4S")), ("menthol", ("1S,2R,5S", "1R,2S,5R"))] {
        for (i, _) in lo.match_indices(w) {
            let h = head(&lo, i);
            // `8-phenylmenthol`
            if w == "menthol" && word_end(i + 7) && h.at == i && i > 3 && b[i - 1].is_ascii_lowercase() && b[0].is_ascii_digit() && b[1] == b'-' && !lo[..i].contains(' ') && !lo[..i].ends_with("cyclo") {
                hits.push((i, i + 7, "-p-menthan-3-ol".into()));
                continue;
            }
            if !bare(h.at) || !word_end(i + w.len()) {
                continue;
            }
            let parent = if w == "menthol" { "2-isopropyl-5-methylcyclohexan-1-ol" } else { "bornan-2-ol" };
            let s = format!("{}{parent}", block(&h, "1", x.0, x.1));
            hits.push((h.at, i + w.len(), s));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
