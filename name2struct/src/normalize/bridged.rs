//! 結合の位置の決まりを書かない、N で終わる連結基: `(benzoyl-hydrazonomethyl)` は C6H5CO-NH-N=CH-、
//! `(Boc-aminomethyl)` は Boc-NH-CH2-、`N-cyclopentylcarbamoylmethyl-` は cPent-NH-CO-CH2-N。
//! アミノ酸のアミドの `N-アシル` は α アミノ基の N。

use super::*;

/// `k` (閉じ括弧) に対応する開き括弧
fn open_of(b: &[u8], k: usize) -> Option<usize> {
    let mut d = 0;
    for i in (0..=k).rev() {
        match b[i] {
            b')' | b']' | b'}' => d += 1,
            b'(' | b'[' | b'{' => {
                d -= 1;
                if d == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// `k` の位置を囲む括弧の中の先頭
fn enclosing(b: &[u8], k: usize) -> Option<usize> {
    let mut i = k;
    while i > 0 {
        i -= 1;
        match b[i] {
            b')' | b']' | b'}' => i = open_of(b, i)?,
            b'(' | b'[' | b'{' => return Some(i + 1),
            _ => {}
        }
    }
    None
}

pub(super) fn bridged_nitrogen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (w, first) in [("-hydrazonomethyl", "-hydrazono"), ("-hydrazono-methyl", "-hydrazono"), ("-hydrazinocarbonylmethyl", "-hydrazinocarbonyl"), ("-hydrazinocarbonyl-methyl", "-hydrazinocarbonyl")] {
        for (h, _) in lo.match_indices(w) {
            let e = h + w.len();
            if h == 0 || !(b[h - 1].is_ascii_lowercase() || matches!(b[h - 1], b')' | b']' | b'}')) || !matches!(b.get(e), Some(b')' | b']' | b'}')) {
                continue;
            }
            let Some(s) = enclosing(b, h) else { continue };
            // `benzylidene-hydrazinocarbonyl`: ヒドラゾンの部分も括弧に入れる
            if first.contains("carbonyl") {
                hits.push((s, s, "((".into()));
                hits.push((h, h + 1, ")".into()));
            } else {
                hits.push((s, s, "(".into()));
            }
            hits.push((h + first.len(), e - 6, ")".into()));
        }
    }
    for g in ["boc", "cbz", "fmoc", "alloc", "z"] {
        for (k, _) in lo.match_indices(&format!("({g}-amino")) {
            let m = k + 1 + g.len() + 6;
            let Some(c) = lo[m..].find(')').map(|c| c + m) else { continue };
            if matches!(&lo[m..c], "methyl" | "ethyl" | "propyl" | "butyl" | "pentyl" | "hexyl") {
                hits.push((k + 1, k + 1, "(".into()));
                hits.push((m, m, ")".into()));
            }
        }
    }
    // `N-cyclopentylcarbamoylmethyl-N-phenyl-acetamide`: 前の N は母体のアミドのもの
    for (k, _) in lo.match_indices("carbamoylmethyl-") {
        let s = lo[..k].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |i| i + 1);
        let host = s >= 2 && &t[s - 2..s] == "N-" && (s == 2 || b[s - 3] == b'-' && s > 3 && !b[s - 4].is_ascii_digit());
        if host && s < k && lo[k..].contains("amide") {
            hits.push((s, s, "[(".into()));
            hits.push((k + 9, k + 9, ")".into()));
            hits.push((k + 15, k + 15, "]".into()));
        }
    }
    // `N,N-diethylthiophosphoramidic dichloride` = …phosphoramidothioic (エチルチオではない)
    for (k, w) in lo.match_indices("thiophosphoramidic dichloride") {
        hits.push((k, k + w.len() - 11, "phosphoramidothioic".into()));
    }
    hits.sort();
    hits.dedup();
    replace_hits(n, &t, hits)
}

/// `N-benzoyl-L-phenylalaninamide` = PhCO-Phe-NH2、`N-acetyl-N-benzyl-L-histidinamide` = Ac-His-NHBn。
/// (どちらも規則どおりならアミドの N だが、この形の名前のアシルは α アミノ基に付いている)
pub(super) fn amino_amide_acyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    const AA: &[&str] = &[
        "alan", "valin", "leucin", "isoleucin", "lysin", "ornithin", "arginin", "cystein", "serin", "threonin", "tyrosin", "tryptophan", "histidin", "glycin", "methionin", "phenylalanin", "prolin", "glutamin", "asparagin",
    ];
    let Some(head) = lo.strip_suffix("amide") else { return n };
    let Some(aa) = AA.iter().filter(|a| head.ends_with(**a)).max_by_key(|a| a.len()) else { return n };
    let aa = if *aa == "alan" && head.ends_with("alanin") { "alanin" } else { aa };
    let mut p = head.len() - aa.len();
    if aa == "alan" || lo[..p].ends_with("beta-") {
        return n;
    }
    for c in ["dl-", "l-", "d-"] {
        if lo[..p].ends_with(c) && (p == c.len() || b[p - c.len() - 1] == b'-') {
            p -= c.len();
            break;
        }
    }
    // 母体の前の `N-X-` を後ろから
    let mut subs: Vec<(usize, usize)> = Vec::new();
    let mut e = p;
    while e > 0 && b[e - 1] == b'-' {
        let close = e - 2;
        let s = if matches!(b[close], b')' | b']' | b'}') {
            let Some(s) = open_of(b, close) else { return n };
            s
        } else {
            lo[..=close].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |i| i + 1)
        };
        if s < 2 || b[s - 1] != b'-' {
            return n;
        }
        let l = lo[..s - 1].rfind(|c: char| !(c.is_ascii_alphanumeric() || c == ',')).map_or(0, |i| i + 1);
        // ペプチド (`N-Boc-L-phenylalanyl-L-leucinamide`) の残基ではない
        if !t[l..].starts_with('N') && !b[l].is_ascii_digit() {
            return n;
        }
        subs.push((l, close + 1));
        e = l;
    }
    if e != 0 {
        return n;
    }
    let acyl = |l: usize, e: usize| {
        let x = lo[l..e].trim_end_matches([')', ']', '}']);
        ["oyl", "carbonyl", "acetyl", "formyl", "propionyl", "butyryl"].iter().any(|w| x.ends_with(w))
    };
    let hits: Vec<(usize, usize, String)> =
        subs.iter().filter(|&&(l, e)| t[l..].starts_with("N-") && acyl(l, e)).map(|&(l, _)| (l, l + 1, if aa == "prolin" { "1" } else { "N2" }.to_string())).collect();
    if hits.len() != 1 {
        return n;
    }
    replace_hits(n, &t, hits)
}
