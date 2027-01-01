//! アルカロイドの母体水素化物 (P-101.2) の CAS の書き方。

use super::*;

/// 第四級の見出し `Ajmalanium, 17,21-dihydroxy-4-propyl-` → `Ajmalan-4-ium`、`1-demethylajmalan` →
/// メチルのない母体、`N-ethylaconitane` → 20 位
pub(super) fn alkaloid_heads(n: Normalized) -> Normalized {
    const IUM: &[(&str, &str)] = &[("ajmalanium", "ajmalan-4-ium"), ("strychnidinium", "strychnidin-19-ium"), ("berbinium", "berbin-7-ium"), ("aconitanium", "aconitan-20-ium"), ("aspidofractininium", "aspidofractinin-9-ium")];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (w, to) in IUM {
        for (i, _) in lo.match_indices(w) {
            if !b.get(i + w.len()).is_some_and(u8::is_ascii_alphanumeric) {
                hits.push((i, i + w.len(), to.to_string()));
            }
        }
    }
    if let (Some(i), Some(k)) = (lo.find("1-demethyl"), lo.find("ajmalan")) {
        if i == 0 || !b[i - 1].is_ascii_digit() && b[i - 1] != b',' {
            let mut e = i + 10;
            e += usize::from(b.get(e) == Some(&b'-'));
            hits.push((i, e, String::new()));
            hits.push((k, k, "demethyl".into()));
        }
    }
    if let Some(k) = lo.find("aconitan") {
        for w in ["n-methyl", "n-ethyl"] {
            for (i, _) in lo[..k].match_indices(w) {
                if i == 0 || b[i - 1] == b'-' {
                    hits.push((i, i + 1, "20".into()));
                }
            }
        }
    }
    // `eburnamenin-14(15H)-one`: 付加水素の代わりにジヒドロ
    if let Some(k) = lo.find("eburnamenin-14(15h)-one") {
        let pre = if k > 0 && !matches!(b[k - 1], b'-' | b' ' | b'(') { "-14,15-dihydro" } else { "14,15-dihydro" };
        hits.push((k, k, pre.into()));
        hits.push((k + 14, k + 19, String::new()));
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `(6-methyl-8alpha-ergolinyl)urea`, `6-methyl-8beta-ergoline-carboxamide`: 直前の 8 位は遊離の手・接尾語の位置
pub(super) fn ergolinyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("ergolin") {
        let r = &lo[k + 7..];
        let (cut, yl) = if r.starts_with("yl") {
            (0, true)
        } else if ["e-carbox", "ecarbox", "e-methan", "emethan", "e-aceto", "eaceto", "e-carbonitrile", "ecarbonitrile"].iter().any(|w| r.starts_with(w)) {
            (1 + usize::from(r.as_bytes()[1] == b'-'), false)
        } else {
            continue;
        };
        let h = &lo[..k];
        let Some(h) = h.strip_suffix('-') else { continue };
        let body = h.strip_suffix("alpha").or_else(|| h.strip_suffix("beta")).unwrap_or(h);
        let body = body.strip_suffix('-').unwrap_or(body);
        // 8 位だけ (ほかの番号は置換基のことがある)
        if !body.ends_with('8') || body.len() > 1 && !matches!(b[body.len() - 2], b'-' | b'(' | b'[' | b' ') {
            continue;
        }
        let s = body.len() - 1;
        let loc = lo[s..k - 1].replace('-', "");
        hits.push((s, k, String::new()));
        hits.push((k + 7, k + 7 + cut, format!("{}-{loc}-", if yl { "" } else { "e" })));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}
