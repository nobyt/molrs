//! 枝分かれした糖鎖 `alpha-L-rhamnopyranosyl-(1->2)-[alpha-L-rhamnopyranosyl-(1->4)]-beta-D-glucopyranoside` (2-Carb-37)
//! を入れ子の O-グリコシルの接頭語にする。直鎖は [`super::carbohydrate::glyco_chain`]。

use crate::AfterLast;
use super::carbohydrate::glyco_linkage;
use super::*;

/// `s` の先頭の括弧の終わり (括弧を含む)
fn bracket(s: &str) -> Option<usize> {
    let mut d = 0i32;
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => d += 1,
            ')' | ']' | '}' => {
                d -= 1;
                if d == 0 {
                    return Some(i + 1);
                }
            }
            _ => {}
        }
    }
    None
}

fn is_residue(r: &str) -> bool {
    let l = r.to_ascii_lowercase();
    ["osyl", "ose", "oside", "uronic acid", "uronate", "osiduronic"].iter().any(|x| l.ends_with(x)) && ["-d-", "-l-", "hexop", "hexof", "pentop", "pentof"].iter().any(|x| l.contains(x)) | l.starts_with("d-") | l.starts_with("l-")
}

fn attach(subs: &[(String, String)], res: &str) -> Option<String> {
    let lo = res.to_ascii_lowercase();
    if subs.iter().enumerate().any(|(i, s)| subs[..i].iter().any(|t| t.0 == s.0) || lo.contains(&format!("{}-thio", s.0))) {
        return None;
    }
    let mut subs = subs.to_vec();
    subs.sort();
    Some(subs.iter().map(|(l, x)| format!("{l}-O-({x})-")).collect::<String>() + res)
}

/// 鎖を読む。`linked` なら結合 `-(1->4)` で終わり、その位置と基を返す。そうでなければ末端の残基まで。
fn chain(mut s: &str, linked: bool, depth: usize, branched: &mut bool) -> Option<(String, String)> {
    if depth > 8 {
        return None;
    }
    let mut subs: Vec<(String, String)> = Vec::new();
    loop {
        s = s.strip_prefix('-').unwrap_or(s);
        if s.starts_with("O-") {
            s = s[2..].trim_start_matches('-');
        }
        // (`-O-(beta-D-glucopyranosyl-(1->3))-`: 丸括弧の枝)
        if s.starts_with(['[', '{']) || s.starts_with('(') && bracket(s).is_some_and(|e| s[..e].ends_with("))") && chain(&s[1..e - 1], true, depth + 1, &mut false).is_some()) {
            let e = bracket(s)?;
            let inner = &s[1..e - 1];
            if let Some(x) = chain(inner, true, depth + 1, branched) {
                *branched = true;
                subs.push(x);
                s = &s[e..];
                if s.is_empty() {
                    return None;
                }
                continue;
            }
            // `{O-…-(1->2)-…-oside}` 全体の括弧
            if e == s.len() && !linked && subs.is_empty() {
                *branched = true;
                return chain(inner, false, depth + 1, branched);
            }
            return None;
        }
        // 残基: 括弧の外の次の結合か終わりまで
        let b = s.as_bytes();
        let mut d = 0i32;
        let mut hit = None;
        for i in 0..b.len() {
            if d == 0 && i > 4 && s.is_char_boundary(i) && s[..i].to_ascii_lowercase().ends_with("osyl") {
                if let Some(x) = glyco_linkage(s, i) {
                    hit = Some((i, x));
                    break;
                }
            }
            match b[i] {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => d -= 1,
                _ => {}
            }
        }
        match hit {
            Some((i, (e, loc))) => {
                if !is_residue(&s[..i]) {
                    return None;
                }
                let x = attach(&subs, &s[..i])?;
                if e == s.len() {
                    return linked.then_some((loc, x));
                }
                subs = vec![(loc, x)];
                s = &s[e..];
            }
            None => {
                if linked || !is_residue(s) || d != 0 {
                    return None;
                }
                return Some((String::new(), attach(&subs, s)?));
            }
        }
    }
}

pub(super) fn glyco_branch(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains("osyl") || !(t.contains("->") || t.contains("-(1-")) {
        return n;
    }
    // `3-{[beta-D-xylopyranosyl-(1->2)-beta-D-glucopyranosyl]oxy}…`: 括弧の中が全部糖鎖の基 (外側の括弧から)
    let mut inner: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while let Some(k) = t[i..].find(['(', '[', '{']).map(|k| i + k) {
        i = k + 1;
        let Some(e) = bracket(&t[k..]).map(|e| k + e - 1) else { continue };
        if e < i + 20 || !t[i..e].to_ascii_lowercase().ends_with("osyl") || !t[i..e].contains("-(") && !t[i..e].contains("yl(") {
            continue;
        }
        if let Some((_, x)) = chain(&t[i..e], false, 0, &mut false).filter(|x| x.1 != t[i..e]) {
            if x.contains("-O-(") {
                inner.push((i, e, x));
                i = e;
            }
        }
    }
    if !inner.is_empty() {
        return glyco_branch(replace_hits(n, &t, inner));
    }
    let b = t.as_bytes();
    // 括弧の外の語ごと
    let mut depth = 0i32;
    let mut st = 0;
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..=b.len() {
        let end = i == b.len() || depth == 0 && matches!(b[i], b' ' | b';');
        if end {
            let w = &t[st..i];
            let mut o = 0;
            // アグリコンの位置 `3-O-`, `…-3beta-ol-3-O-`
            let mut glue = None;
            let marks = ["-O-{", "-O-[", "-O-alpha-", "-O-beta-", "-O-O-"];
            for k in (0..w.len()).filter(|&k| marks.iter().any(|x| w.is_char_boundary(k) && w[k..].starts_with(x))) {
                let h = &w[..k];
                let d = h.trim_end_matches(|c: char| c.is_ascii_digit() || c == '\'');
                let aglycone = d.strip_suffix('-').filter(|a| ["ol", "one", "acid", "al", "ide"].iter().any(|x| a.ends_with(x)));
                if d.is_empty() && !h.is_empty() {
                    o = k + 3;
                } else if let Some(a) = aglycone.filter(|_| d.len() < h.len()) {
                    o = k + 3;
                    glue = Some(st + a.len());
                }
            }
            if let Some(k) = ["-yl-", "-yl--"].iter().find_map(|x| w.find(x).map(|k| k + 3)).filter(|k| o == 0 && w[*k..].starts_with("-O-")) {
                o = k + 1;
                glue = Some(st + k);
            }
            let mut br = false;
            if let Some((_, x)) = (w.len() > o + 20).then(|| chain(&w[o..], false, 0, &mut br)).flatten().filter(|_| br || glue.is_some()) {
                if let Some(g) = glue {
                    hits.push((g, g + 1, " ".into()));
                }
                hits.push((st + o, i, x));
            }
            st = i + 1;
        }
        if i < b.len() {
            match b[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `3-O-(…)(25R)-spirostan-3-ol`: 配糖体の語を前に移した後の母体の立体の部分を名前の頭へ
pub(super) fn aglycone_block(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let d = t.bytes().take_while(|c| c.is_ascii_digit() || *c == b'\'').count();
    if d == 0 || !t[d..].starts_with("-O-(") {
        return n;
    }
    let Some(e) = bracket(&t[d + 3..]).map(|e| d + 3 + e) else { return n };
    let r = &t[e..];
    let h = usize::from(r.starts_with('-'));
    let c = r[h..].find(")-").map(|c| e + h + c + 2).filter(|&c| stereo_block(&t[e + h..c]));
    let blk = c.map_or(String::new(), |c| t[e + h..c].to_string());
    let c = c.unwrap_or(e + h);
    // `3-O-(…)5alpha-spirostan`: 番号の前のハイフン
    let sep = if t[c..].starts_with(|x: char| x.is_ascii_digit()) { "-" } else { "" };
    if blk.is_empty() && (h == 1 || sep.is_empty()) {
        return n;
    }
    assemble(&n, &[Piece::Lit(&blk, 0), Piece::Src(0..e), Piece::Lit(sep, e), Piece::Src(c..t.len())])
}

/// ステロイドのサポゲニンの書き方: `(3beta,5alpha,25R)spirostan-3-ol`, `(25r)-5alpha-spirostan`,
/// `5-en-furostane-3beta,26-diol`, `5,20(22)-dien-furostane-…`
pub(super) fn sapogenins(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.is_ascii() || !["spirost", "furost", "cholest", "pregn", "androst", "ergost", "stigmast", "olean", "ursan", "lupan"].iter().any(|w| lo.contains(w)) {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (i, _) in t.match_indices('(') {
        let Some(c) = t[i..].find(')').map(|c| i + c) else { continue };
        let inner = &t[i + 1..c];
        let item = |x: &str| {
            let r = x.trim_start_matches(|c: char| c.is_ascii_digit());
            let num = x[..x.len() - r.len()].parse::<u32>().unwrap_or(0);
            (num, r.to_string())
        };
        let items: Vec<(u32, String)> = inner.split(',').map(item).collect();
        if items.iter().any(|(k, r)| *k == 0 || !matches!(r.as_str(), "R" | "S" | "E" | "Z" | "r" | "s" | "e" | "z" | "alpha" | "beta" | "xi")) {
            continue;
        }
        // 20 位以上は側鎖: 小文字の r/s は R/S の書き違い
        if items.iter().any(|(_, r)| matches!(r.as_str(), "r" | "s" | "e" | "z")) && items.iter().all(|(k, r)| *k >= 20 || r.len() > 2) {
            let up = items.iter().map(|(k, r)| if r.len() == 1 { format!("{k}{}", r.to_ascii_uppercase()) } else { format!("{k}{r}") }).collect::<Vec<_>>().join(",");
            hits.push((i + 1, c, up));
        }
        if ["spirost", "furost", "cholest", "pregn", "androst", "ergost", "olean"].iter().any(|w| lo[c + 1..].starts_with(w)) {
            hits.push((c + 1, c + 1, "-".into()));
        }
    }
    for (stem, cut) in [("furostan", 6), ("spirostan", 7)] {
        for (k, _) in lo.match_indices(stem) {
            for en in ["-en-", "-dien-", "-ene-", "-diene-"] {
                let Some(h) = lo[..k].strip_suffix(en) else { continue };
                let s = h.after_last(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | '(' | ')')));
                if s == h.len() || s > 0 && b[s - 1] != b'-' || !b[s].is_ascii_digit() {
                    continue;
                }
                hits.push((s, k, String::new()));
                let v = if en.contains("dien") { "a" } else { "" };
                hits.push((k + cut, k + stem.len(), format!("{v}-{}-{}", &lo[s..h.len()], if en.contains("di") { "dien" } else { "en" })));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
