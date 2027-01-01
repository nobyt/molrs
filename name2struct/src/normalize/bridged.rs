//! 結合の位置の決まりを書かない、N で終わる連結基: `(benzoyl-hydrazonomethyl)` は C6H5CO-NH-N=CH-、
//! `(Boc-aminomethyl)` は Boc-NH-CH2-、`N-cyclopentylcarbamoylmethyl-` は cPent-NH-CO-CH2-N。
//! アミノ酸のアミドの `N-アシル` は α アミノ基の N。

use super::*;

/// `k` (閉じ括弧) に対応する開き括弧
pub(super) fn open_of(b: &[u8], k: usize) -> Option<usize> {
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

/// 位置の書き方が省かれた名前: 環に付く `2-hydroxy-4-methylphenylacetic acid`、β 位の `2-pyridylalanine`、
/// `(ethylcarbamoylmethylamino)`、`1-phenyl-prop-2-ylamine`、`beta-phenylalanine`。
pub(super) fn implied_positions(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("phenylacet") {
        if !["ic acid", "amide", "onitrile", "ate", "yl"].iter().any(|w| lo[k + 10..].starts_with(w)) {
            continue;
        }
        // 同じ深さの接頭語の並びの先頭
        let mut s = k;
        let mut locs: Vec<&str> = Vec::new();
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => match open_of(b, s - 1) {
                    Some(o) => s = o,
                    None => break,
                },
                b'(' | b'[' | b'{' | b' ' | b';' => break,
                _ => s -= 1,
            }
            if b[s].is_ascii_digit() && (s == 0 || !(b[s - 1].is_ascii_digit() || matches!(b[s - 1], b','))) {
                let e = s + lo[s..].find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(0);
                if b.get(e) == Some(&b'-') {
                    locs.extend(lo[s..e].split(','));
                }
            }
        }
        let plain = lo[s..k].starts_with(|c: char| c.is_ascii_digit());
        let mut uniq = locs.clone();
        uniq.sort();
        uniq.dedup();
        if plain && uniq.len() == locs.len() && locs.len() >= 2 && locs.contains(&"2") && locs.iter().all(|l| matches!(*l, "2" | "3" | "4" | "5" | "6")) {
            hits.push((s, s, "(".into()));
            hits.push((k + 6, k + 6, ")".into()));
        }
    }
    for w in ["alanine", "glycine"] {
        for (k, _) in lo.match_indices(w) {
            let h = lo[..k].trim_end_matches('-');
            let Some(r) = ["pyridyl", "pyridinyl", "thienyl", "furyl", "naphthyl", "quinolyl", "thiazolyl", "indolyl", "imidazolyl"].iter().find(|r| h.ends_with(**r)) else { continue };
            let s = h.len() - r.len();
            if s >= 2 && b[s - 1] == b'-' && b[s - 2].is_ascii_digit() && (s == 2 || b[s - 3] == b'-' && !lo[..s - 2].ends_with("n-") && !(s > 3 && b[s - 4].is_ascii_digit())) {
                // `1-naphthylglycine` は N-(1-naphthyl)glycine のことも多い
                if w == "glycine" && *r == "naphthyl" {
                    continue;
                }
                let at = s - 2;
                // `5-hydroxy-2-pyridylglycine` の置換基は環のもの (どこまでが環の側かは決められない)
                let w0 = lo[..at].trim_end_matches('-').trim_end_matches(|c: char| c.is_ascii_lowercase()).trim_end_matches('-');
                if w0.ends_with(|c: char| c.is_ascii_digit()) && !w0.ends_with("n2") {
                    continue;
                }
                // `L-3-pyridylalanine`, `Boc-D-2-thienylalanine`: 立体の字はアミノ酸の語の直前へ
                let dl = ["d,l-", "dl-", "l-", "d-"].iter().find(|d| lo[..at].ends_with(**d) && (at == d.len() || !b[at - d.len() - 1].is_ascii_alphanumeric()));
                let c = dl.map_or(at, |d| at - d.len());
                hits.push((c, at, if w == "alanine" { "3-(" } else { "2-(" }.into()));
                hits.push((h.len(), k, format!(")-{}", t[c..at].replace(',', "").to_ascii_uppercase())));
            }
        }
    }
    for (k, _) in lo.match_indices("carbamoylmethyl") {
        let e = k + 15;
        let a = e + usize::from(b.get(e) == Some(&b'-'));
        if !lo[a..].starts_with("amino") {
            continue;
        }
        let mut s = lo[..k].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |i| i + 1);
        if s == k && k > 0 && matches!(b[k - 1], b')' | b']' | b'}') {
            s = open_of(b, k - 1).unwrap_or(k);
        }
        hits.push((s, s, "(".into()));
        hits.push((e, a, ")".into()));
    }
    for (c, an) in [("prop", "propan"), ("but", "butan"), ("pent", "pentan"), ("hex", "hexan")] {
        for (k, _) in lo.match_indices(&format!("{c}-")) {
            let d = k + c.len() + 1;
            if b.get(d).is_some_and(|x| x.is_ascii_digit()) && &lo[d + 1..] == "-ylamine" && (k == 0 || matches!(b[k - 1], b'-' | b')' | b'l')) {
                hits.push((k, t.len(), format!("{an}-{}-amine", b[d] as char)));
            }
        }
    }
    for (k, w) in lo.match_indices("beta-phenylalanine") {
        // `2-chloro-beta-phenylalanine` の置換基は環のもの
        let x = ["chloro-", "fluoro-", "bromo-", "iodo-", "methyl-", "methoxy-", "hydroxy-", "nitro-", "cyano-"].iter().find(|x| lo[..k].ends_with(**x));
        let s = x.map(|x| k - x.len() - 2).filter(|&s| b[s + 1] == b'-' && matches!(b[s], b'2'..=b'6') && (s == 0 || b[s - 1] == b'-'));
        match s {
            Some(s) => hits.push((s, k + w.len(), format!("3-({}phenyl)-beta-alanine", &t[s..k - 1]))),
            None if x.is_none() => hits.push((k, k + w.len(), "3-phenyl-beta-alanine".into())),
            None => {}
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `hexanedioic acid bis-benzylamide`, `pyrimidine-4,6-dicarboxylic acid dibenzylamide`: 二酸の両方がアミド。
pub(super) fn diacid_bisamide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let Some(k) = lo.find("ic acid") else { return n };
    let head = &lo[..k];
    let r = lo[k + 7..].trim_start_matches([',', ' ']);
    if r.len() == lo.len() - k - 7 || head.contains(' ') || !r.trim_end_matches(')').ends_with("amide") || r.contains([' ', ';']) {
        return n;
    }
    let at = lo.len() - r.len();
    let Some(p) = ["n,n'-di", "n,n'-bis", "bis", "di"].iter().find(|p| r.starts_with(**p)) else { return n };
    let tail = at + p.len();
    let g = t[tail..].trim_start_matches('-');
    let g = match (g.starts_with('('), g.ends_with(')')) {
        (true, true) if open_of(b, lo.len() - 1) == Some(lo.len() - g.len()) => &g[1..g.len() - 1],
        _ => g,
    };
    let Some(g) = g.strip_suffix("amide").map(|g| g.trim_end_matches('-')).filter(|g| g.ends_with("yl") || g.ends_with(')')) else { return n };
    // `bis(dimethylamide)`, `thioamide`, `sulfonylamide` は別の形
    if g.starts_with("di") || g.ends_with("sulfonyl") || g.ends_with("sulphonyl") || g.ends_with("oyl") {
        return n;
    }
    let trivial = [
        ("malon", "malonamide"), ("succin", "succinamide"), ("glutar", "glutaramide"), ("adip", "hexanediamide"), ("fumar", "fumaramide"), ("isophthal", "isophthalamide"),
        ("terephthal", "terephthalamide"), ("phthal", "phthalamide"), ("oxal", "oxamide"),
    ];
    let parent = if let Some(h) = head.strip_suffix("dio") {
        format!("{}diamide", &t[..h.len()])
    } else if let Some(h) = head.strip_suffix("dicarboxyl") {
        format!("{}dicarboxamide", &t[..h.len()])
    } else if let Some((w, a)) = trivial.iter().find(|(w, _)| head.ends_with(w)) {
        format!("{}{a}", &t[..k - w.len()])
    } else {
        return n;
    };
    // `ureidosuccinic acid`: N-, N'- が接頭語の窒素に付いてしまう
    if ["ureido", "amino", "hydrazin"].iter().any(|w| parent.to_ascii_lowercase().starts_with(w)) {
        return n;
    }
    let bare = ["hexanediamide", "pentanediamide", "butanediamide", "propanediamide"].contains(&parent.as_str()) || trivial.iter().any(|x| x.1 == parent);
    let sep = if bare { "" } else { "-" };
    // `bis-(heptyl-methyl-amide)`: 2 つの基
    let cut = g.match_indices("yl-").map(|(i, _)| i + 2).find(|&i| g[i + 1..].starts_with(|c: char| c.is_ascii_alphabetic()) && !g[..i].contains(['(', '[']));
    let subs = match cut {
        Some(i) => format!("N,N'-bis({})-N,N'-bis({})", &g[..i], &g[i + 1..]),
        None => format!("N,N'-bis({g})"),
    };
    // `benzylmalonic acid N,N'-dimethylamide`: 位置のない接頭語は母体の側
    let full = match trivial.iter().find_map(|x| parent.strip_suffix(x.1).filter(|h| h.ends_with("yl")).map(|h| (h, x.1))) {
        Some((h, w)) => format!("{h}-{subs}{w}"),
        None => format!("{subs}{sep}{parent}"),
    };
    replace_hits(n, &t, vec![(0, t.len(), full)])
}

/// 塩の語・エステルの語の前の空白が抜けたもの: `...carbamatehydrochloride`, `...carboxylicacidmethylester`。
pub(super) fn glued_last_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut end = lo.len();
    for w in ["dihydrochloride", "hydrochloride", "dihydrobromide", "hydrobromide", "trifluoroacetate"] {
        if let Some(h) = lo.strip_suffix(w) {
            if ["carbamate", "acetate", "oate", "carboxylate", "ester", "acid", "amine", "amide"].iter().any(|x| h.ends_with(x)) {
                hits.push((h.len(), h.len(), " ".into()));
                end = h.len();
            }
            break;
        }
    }
    if let Some(h) = lo[..end].strip_suffix("ester") {
        let g = h.trim_end_matches([' ', '-']);
        let a = ["tert-butyl", "tertbutyl", "t-butyl", "dimethyl", "diethyl", "methyl", "isopropyl", "isobutyl", "ethyl", "propyl", "butyl", "benzyl", "allyl", "phenyl"];
        if let Some(w) = a.iter().find(|w| g.strip_suffix(**w).is_some_and(|x| x.trim_end().ends_with("icacid") || x.ends_with("ic acid"))) {
            let k = g.len() - w.len();
            let x = lo[..k].trim_end();
            if x.ends_with("icacid") {
                hits.push((x.len() - 4, x.len() - 4, " ".into()));
            }
            if x.len() == k {
                hits.push((k, k, " ".into()));
            }
            if g.len() == h.len() {
                hits.push((g.len(), g.len(), " ".into()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `tert-butyl{...}carbamate`, `diethyl(...)methylphosphonate`, `Methyl2-(...)benzoate`,
/// `docosanyl-p-toluenesulfonate`: エステルの語の後の空白が抜けたもの。
pub(super) fn squashed_ester_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let whole = t.to_ascii_lowercase();
    let lo = ["hydrochloride", "hydrobromide", "trifluoroacetate"]
        .iter()
        .find_map(|w| whole.strip_suffix(w))
        .map_or(whole.as_str(), |h| h.trim_end_matches("di").trim_end());
    if lo.contains([' ', ';']) {
        return n;
    }
    let b = lo.as_bytes();
    let mono = ["carbamate", "acetate", "oate", "carboxylate", "butyrate", "acrylate", "propionate", "glycinate", "alaninate", "malonate", "succinate"];
    let di = ["phosphonate", "phosphate", "phosphoramidate", "malonate", "dioate", "dicarboxylate", "dicarbonate", "succinate", "biscarbamate", "dicarbamate"];
    // `(S)-tert-butyl(...)carbamate`, `rac-tert-butyl...` の立体の標記
    let mut s = 0;
    for p in ["rac-", "cis-", "trans-"] {
        if lo.starts_with(p) {
            s = p.len();
        }
    }
    if lo[s..].starts_with('(') {
        s = lo[s..].find(")-").filter(|&i| lo[s + 1..s + i].chars().all(|c| c.is_ascii_digit() || "rsez,+-".contains(c))).map_or(s, |i| s + i + 2);
    }
    let r = &lo[s..];
    let a = ["tert-butyl", "tertbutyl", "tert.-butyl", "t-butyl", "n-butyl", "butyl", "isobutyl", "sec-butyl", "methyl", "ethyl", "n-propyl", "propyl", "isopropyl", "benzyl", "allyl", "phenyl"];
    let open = |x: &str| x.starts_with(['(', '[', '{']);
    // `Methyl2-(...)`, `tert-butylN-(...)`
    let loc = |x: &str| x.starts_with("n-") || x.find(|c: char| !(c.is_ascii_digit() || c == ',')).is_some_and(|i| i > 0 && x[i..].starts_with('-'));
    let split = |n: Normalized, e: usize| replace_hits(n, &t, vec![(e, e, " ".into())]);
    if mono.iter().any(|w| lo.ends_with(w)) {
        if let Some(w) = a.iter().find(|w| r.strip_prefix(**w).is_some_and(|x| open(x) || loc(x))) {
            return split(n, s + w.len());
        }
    }
    if di.iter().any(|w| lo.ends_with(w)) {
        if let Some(x) = r.strip_prefix("di") {
            let y = x.trim_start_matches('-');
            if let Some(w) = a.iter().find(|w| y.strip_prefix(**w).is_some_and(|x| open(x) || loc(x))) {
                return split(n, lo.len() - y.len() + w.len());
            }
        }
    }
    // `2-methoxyethyl[...]carbamate`, `(9H-fluoren-9-yl)methyl(...)carbamate`: 陰イオンの N,N-二置換カルバマートでなくエステル
    if lo.ends_with("carbamate") {
        let mut k = 0;
        while k < b.len() {
            if matches!(b[k], b'(' | b'[' | b'{') {
                if k >= 4 && lo[..k].ends_with("yl") {
                    return split(n, k);
                }
                let mut d = 0;
                while k < b.len() {
                    match b[k] {
                        b'(' | b'[' | b'{' => d += 1,
                        b')' | b']' | b'}' => d -= 1,
                        _ => {}
                    }
                    if d == 0 {
                        break;
                    }
                    k += 1;
                }
            }
            k += 1;
        }
    }
    for w in ["-p-toluenesulfonate", "-p-toluenesulphonate"] {
        if let Some(h) = lo.strip_suffix(w) {
            if (h.ends_with("yl") || h.ends_with("yl)")) && !h.contains([' ', ';']) {
                return replace_hits(n, &t, vec![(h.len(), h.len() + 1, " ".into())]);
            }
        }
    }
    n
}

/// 括弧の外に環の位置番号 (`-3,4-dimethoxyphenyl...`) がない。
fn ring_free(r: &str) -> bool {
    let b = r.as_bytes();
    let mut d = 0;
    for (i, c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            b'0'..=b'9' if d == 0 && b.get(i + 1) == Some(&b'-') => return false,
            _ => {}
        }
    }
    true
}

/// 保護基・α位・CAS の N-置換基の位置: `Fmoc-2-amino-4-arylbutanoic acid`、`alpha-methoxy-alpha-(trifluoromethyl)phenylacetyl`、
/// `Carbamic acid, (chloroacetyl)methyl-, ... ester`。
pub(super) fn misplaced_groups(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for w in ["fmoc-", "boc-", "cbz-", "z-", "alloc-"] {
        for (k, _) in lo.match_indices(w) {
            let d = k + w.len();
            if (k == 0 || matches!(b[k - 1], b'-' | b'(' | b'[' | b' ')) && !lo[..k].ends_with("n-") && b.get(d).is_some_and(|c| c.is_ascii_digit()) && lo[d + 1..].starts_with("-amino-") && !(k > 1 && b[k - 1] == b'-' && b[k - 2].is_ascii_digit()) {
                hits.push((k, d + 7, format!("{}-({}-amino)", b[d] as char, &t[k..d - 1])));
            }
        }
    }
    for (k, _) in lo.match_indices("phenylacet") {
        let s = lo[..k].rfind([' ', ';']).map_or(0, |i| i + 1);
        let al: Vec<usize> = lo[s..k].match_indices("alpha-").map(|(i, _)| s + i).collect();
        let [p, q] = al[..] else { continue };
        let depth = |r: &str| r.bytes().map(|c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum::<i32>();
        let edge = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b')');
        if edge(p) && edge(q) && b[q - 1] == b'-' && depth(&lo[p..q]) == 0 && depth(&lo[q..k]) == 0 && q + 6 < k && ring_free(&lo[q + 6..k]) {
            hits.push((p, p + 5, "2".into()));
            hits.push((q, q + 5, "2".into()));
            hits.push((k, k, if b[k - 1] == b'-' { "2-" } else { "-2-" }.into()));
        }
    }
    // `1-(2-naphthylazo)-2-naphthol`: 番号は N=N でなく環の位置
    for w in ["naphthyl", "naphthalenyl", "anthryl", "anthracenyl", "phenanthryl", "fluorenyl", "pyridyl", "pyridinyl", "quinolyl", "quinolinyl", "indolyl", "thienyl", "furyl", "imidazolyl"] {
        for (k, _) in lo.match_indices(w) {
            let e = k + w.len();
            if (lo[e..].starts_with("azo") || lo[e..].starts_with("diazenyl")) && k >= 2 && b[k - 1] == b'-' && matches!(b[k - 2], b'1' | b'2') && k > 2 && matches!(b[k - 3], b'(' | b'[') && lo[e..].trim_start_matches("azo").trim_start_matches("diazenyl").starts_with([')', ']']) {
                hits.push((k - 2, k - 2, "(".into()));
                hits.push((e, e, ")".into()));
            }
        }
    }
    // `phenylthiocarbamoyl` = PhNH-C(=S)- (PhS-CO- ではない)
    for (k, w) in lo.match_indices("thiocarbamoyl") {
        if lo[..k].trim_end_matches('-').ends_with("yl") {
            hits.push((k, k + w.len(), "carbamothioyl".into()));
        }
    }
    // `5'-O-toluoyl`, `(4-toluoyl)`: 糖の toluoyl は p-
    for (k, w) in lo.match_indices("toluoyl") {
        let e = k + w.len();
        let p = t[..k].trim_end_matches(['(', '[', '-']);
        if k >= 2 && b[k - 1] == b'-' && matches!(b[k - 2], b'2'..=b'4') && (k == 2 || matches!(b[k - 3], b'(' | b'[' | b'-')) {
            hits.push((k - 2, e, format!("({}-methylbenzoyl)", b[k - 2] as char)));
        } else if p.len() < k && p.ends_with('O') && p.len() >= 2 && b[p.len() - 2] == b'-' {
            hits.push((k, e, "(4-methylbenzoyl)".into()));
        }
    }
    // `[(R-carbonyl)methylamino]`, `[(R-sulfonyl)ethylamino]`: 窒素に 2 つの基
    for alk in ["methyl", "ethyl", "propyl", "butyl"] {
        let w = format!("{alk}amino");
        for (k, _) in lo.match_indices(&w) {
            let e = k + w.len();
            if k == 0 || !matches!(b[k - 1], b')' | b']' | b'}') || !matches!(b.get(e), Some(b')' | b']' | b'}')) {
                continue;
            }
            if !["sulfonyl", "sulphonyl", "carbonyl", "oyl", "acetyl", "sulfinyl", "formyl"].iter().any(|x| lo[..k - 1].ends_with(x)) {
                continue;
            }
            let mut d = 0;
            let open = (0..k).rev().find(|&i| {
                d += matches!(b[i], b')' | b']' | b'}') as i32 - matches!(b[i], b'(' | b'[' | b'{') as i32;
                d == 0
            });
            if open.is_some_and(|o| o > 0 && matches!(b[o - 1], b'(' | b'[' | b'{')) {
                hits.push((k, k + alk.len(), format!("({alk})")));
            }
        }
    }
    // AutoNom: `[1-(aryl)-meth-(E)-ylidene]`, `[2-oxo-1,2-dihydro-indol-(3Z)-ylidene]` → 立体を基の先頭へ
    for (k, _) in lo.match_indices(")-ylidene") {
        let Some(o) = lo[..k].rfind("-(") else { continue };
        let d = &lo[o + 2..k];
        let n = d.trim_end_matches(['e', 'z']);
        if o == 0 || n.len() + 1 != d.len() || !n.bytes().all(|c| c.is_ascii_digit()) || !b[o - 1].is_ascii_alphabetic() {
            continue;
        }
        let mut dep = 0;
        let s = (0..o).rev().find(|&i| {
            dep += matches!(b[i], b')' | b']' | b'}') as i32 - matches!(b[i], b'(' | b'[' | b'{') as i32;
            dep < 0 || dep == 0 && b[i] == b' '
        });
        let s = s.map_or(0, |i| i + 1);
        hits.push((s, s, format!("{}-", &t[o + 1..k + 1])));
        hits.push((o, k + 2, if n.is_empty() { String::new() } else { format!("-{n}-") }));
    }
    // `di-p-toluoyl-L-tartaric acid`, `O,O'-dibenzoyl-D-tartrate`
    for (k, _) in lo.match_indices("tartar").chain(lo.match_indices("tartrate")) {
        let end = if lo[k..].starts_with("tartaric acid") { k + 8 } else if lo[k..].starts_with("tartrate") { k + 8 } else { continue };
        let s = lo[..k].rfind([' ', ';', '[']).map_or(0, |i| i + 1);
        let mut w = lo[s..k].to_string();
        for (a, b) in [("para-", "p-"), ("di-o-", "di"), ("o,o'-", ""), ("(+)-", ""), ("(-)-", "")] {
            w = w.replace(a, b);
        }
        let Some(d) = w.find("di") else { continue };
        let (pre, w) = w.split_at(d);
        let w = w[2..].trim_start_matches('-').trim_end_matches('-');
        let (w, st) = match (w.strip_suffix("-l"), w.strip_suffix("-d")) {
            (Some(x), _) => (x, "(2R,3R)-"),
            (_, Some(x)) => (x, "(2S,3S)-"),
            _ => (w, ""),
        };
        let acyl = match w {
            "benzoyl" => "benzoyloxy",
            "p-toluoyl" | "toluoyl" | "4-toluoyl" | "(4-methylbenzoyl)" => "4-methylbenzoyloxy",
            "p-anisoyl" | "anisoyl" => "4-methoxybenzoyloxy",
            "acetyl" => "acetyloxy",
            "pivaloyl" => "2,2-dimethylpropanoyloxy",
            _ => continue,
        };
        if pre.is_empty() || pre.ends_with(")-") {
            let tail = if lo[k..].starts_with("tartrate") { "butanedioate" } else { "butanedioic" };
            hits.push((s, end, format!("{pre}{st}2,3-bis({acyl}){tail}")));
        }
    }
    if let Some(r) = lo.strip_prefix("carbamic acid, ") {
        if r.starts_with('(') && r.ends_with("ester") {
            let mut d = 0;
            for (i, c) in r.bytes().enumerate() {
                match c {
                    b'(' | b'[' | b'{' => d += 1,
                    b')' | b']' | b'}' => d -= 1,
                    _ => {}
                }
                if d == 0 {
                    if r[i + 1..].starts_with("methyl-,") {
                        hits.push((15 + i + 1, 15 + i + 7, "(methyl)".into()));
                    }
                    break;
                }
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
