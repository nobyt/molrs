//! `alpha-chlorophenylacetic acid` の α は酢酸の 2 位 (ベンゼン環のオルト位ではない) ほか、複素環の略した綴り。

use super::bridged::open_of;
use super::*;

/// α 位の基の名前 (ほかの語は環の置換基のこともあるので触らない)
const SUBS: &[&str] = &[
    "amino", "hydroxy", "chloro", "bromo", "fluoro", "iodo", "methoxy", "ethoxy", "methyl", "ethyl", "propyl", "isopropyl", "butyl", "allyl", "cyclopentyl", "cyclohexyl", "phenyl", "phenoxy", "benzyl",
    "acetoxy", "acetamido", "acetylamino", "benzoylamino", "benzamido", "formamido", "formyloxy", "formylamino", "cyano", "hydroperoxy", "methylthio", "ethylthio", "phenylthio", "mercapto", "methylamino", "dimethylamino", "ethylamino", "allylamino", "phenylamino", "anilino",
    "oxo", "keto", "methoxyimino", "ethoxyimino", "hydroxyimino", "carboxy", "sulfo", "sulfoamino", "sulfamoyl", "azido", "nitro", "trifluoromethyl", "ureido", "hydroxymethyl", "phenoxycarbonyl", "methoxycarbonyl", "ethoxycarbonyl", "benzyloxycarbonyl", "benzyloxy", "aminooxy", "aminoxy",
    "isocyano", "isocyanato", "thiocyanato", "diazo", "tosyloxy", "tosylamino", "morpholino", "piperidino", "pyrrolidino",
];

fn head(t: &str) -> Option<usize> {
    // 先頭の `(R)-`, `(S)-(+)-`, `(+-)-`
    let mut s = 0;
    while t[s..].starts_with('(') {
        let e = t[s..].find(")-")?;
        let x = &t[s + 1..s + e];
        if x.is_empty() || !x.bytes().all(|c| matches!(c, b'+' | b'-' | b'/' | b',' | b'r' | b's' | b'e' | b'z' | b'0'..=b'9' | b'*')) {
            break;
        }
        s += e + 2;
    }
    Some(s)
}

pub(super) fn alpha_phenylacetic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("phenylacet") {
        let tail = &lo[k + 10..];
        if !["ic acid", "ic-acid", "amid", "onitrile", "ate", "yl ", "yl)", "yl]", "yl-", "ylamino", "yloxy", "ylchloride", "aldehyde", "ohydrazide"].iter().any(|w| tail.starts_with(w)) && tail != "yl" {
            continue;
        }
        // 同じ深さの接頭語の並びの先頭
        let mut s = k;
        let mut a = None;
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => match open_of(b, s - 1) {
                    Some(o) => s = o,
                    None => break,
                },
                b'(' | b'[' | b'{' | b' ' | b';' => break,
                _ => s -= 1,
            }
            if a.is_none() && (lo[s..].starts_with("alpha-") || lo[s..].starts_with("a-") || lo[s..].starts_with("alpha,alpha-") || lo[s..].starts_with("a,a-")) && (s == 0 || matches!(b[s - 1], b'-' | b' ' | b'(' | b'[' | b'{' | b')' | b']')) {
                a = Some(s);
            }
        }
        let Some(a) = a else { continue };
        if hits.iter().any(|h| h.1 > s) {
            continue;
        }
        let two = lo[a..].starts_with("alpha,") || lo[a..].starts_with("a,");
        let g = a + lo[a..].find('-').unwrap_or(0) + 1;
        let w = lo[g..k].trim_end_matches('-');
        // `alpha-hydroxydiphenylacetic`: 2 つのフェニル
        let (w, di) = match w.strip_suffix("di") {
            Some(x) if !two && SUBS.contains(&x) => (x, true),
            _ => (w, false),
        };
        let known = if two { w.strip_prefix("di").is_some_and(|x| SUBS.contains(&x)) } else { SUBS.contains(&w) || w.starts_with('(') && w.ends_with(')') && open_of(w.as_bytes(), w.len() - 1) == Some(0) };
        if !known {
            continue;
        }
        let Some(h) = head(&lo[s..a]) else { continue };
        let (lead, ring) = (&t[s..s + h], &t[s + h..a]);
        let sub = &t[g..g + w.len()];
        let loc = if two { "2,2" } else { "2" };
        // 環の置換基 `4-isobutyl-alpha-methyl`
        let ringy = ring.ends_with('-') && ring.starts_with(|c: char| matches!(c, '2'..='6' | 'o' | 'm' | 'p')) && ring[1..].starts_with(['-', ',']);
        let w2 = if ring.is_empty() {
            if di { format!("{lead}{loc}-{sub}-2,2-di") } else { format!("{lead}{loc}-{sub}-2-") }
        } else if ringy && !di {
            hits.push((k, k + 6, format!("{}phenyl)", ring)));
            format!("{lead}{loc}-{sub}-2-(")
        } else {
            continue;
        };
        hits.push((s, k, w2));
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `alpha-chloro-6-methoxy-2-naphthylacetic acid`, `alpha-(4-fluorophenyl)-3-pyridylacetonitrile`: 番号つきの環の基の酢酸でも
/// α は酢酸の 2 位 → `2-chloro-2-(6-methoxy-2-naphthyl)acetic acid`
pub(super) fn alpha_ring_acetic(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &[
        "pyridyl", "pyridinyl", "thienyl", "thiophenyl", "furyl", "furanyl", "naphthyl", "naphthalenyl", "indolyl", "biphenylyl", "biphenyl", "quinolyl", "quinolinyl", "isoquinolinyl", "isothiazolyl", "thiazolyl", "isoxazolyl", "oxazolyl", "benzothienyl", "imidazolyl", "benzimidazolyl",
        "pyrimidinyl", "pyrazinyl", "pyrazolyl", "pyrrolyl", "azetidinyl", "piperidinyl", "piperidyl", "benzofuranyl", "adamantyl",
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("alpha") || !lo.contains("ylacet") {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("ylacet") {
        let k = k + 2;
        let tail = &lo[k + 4..];
        if !["ic acid", "amid", "onitrile", "ate", "yl ", "yl)", "yl]", "yl-", "ylamino", "yloxy"].iter().any(|w| tail.starts_with(w)) && tail != "yl" || tail.starts_with("amidomalon") {
            continue;
        }
        let Some(r) = RINGS.iter().filter(|r| lo[..k].ends_with(**r)).map(|r| k - r.len()).min() else { continue };
        // 環の基の位置
        if r < 2 || b[r - 1] != b'-' || !b[r - 2].is_ascii_digit() {
            continue;
        }
        // 同じ深さの接頭語の並びの先頭と α
        let (mut s, mut a) = (r, None);
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => match open_of(b, s - 1) {
                    Some(o) => s = o,
                    None => break,
                },
                b'(' | b'[' | b'{' | b' ' | b';' => break,
                _ => s -= 1,
            }
            if (lo[s..].starts_with("alpha-") || lo[s..].starts_with("alpha,alpha-di")) && (s == 0 || matches!(b[s - 1], b'-' | b' ' | b'(' | b'[' | b'{')) {
                a = Some(s);
            }
        }
        let Some(a) = a else { continue };
        // 前は立体か N- の基だけ
        let Some(h) = head(&lo[s..a]) else { continue };
        if s + h != a && !lo[s + h..].starts_with("n-") && !lo[s + h..].starts_with("n,n-") || lo[a + 5..r].contains("alpha") && !lo[a..].starts_with("alpha,") || hits.iter().any(|h| h.1 > s) {
            continue;
        }
        let two = lo[a..].starts_with("alpha,");
        let g = a + lo[a..r].find('-').unwrap_or(0) + 1;
        // 基: 括弧か、英字だけの語
        let e = if b[g] == b'(' || b[g] == b'[' {
            let Some(e) = (g..r).find(|&e| matches!(b[e], b')' | b']') && open_of(b, e) == Some(g)) else { continue };
            e + 1
        } else {
            g + lo[g..r].bytes().take_while(u8::is_ascii_alphabetic).count()
        };
        // 環の側は数字で始まる
        if e <= g + 2 || b[e] != b'-' || !b[e + 1].is_ascii_digit() {
            continue;
        }
        hits.push((a, g, if two { "2,2-" } else { "2-" }.into()));
        hits.push((e, e + 1, "-2-(".into()));
        hits.push((k, k, ")".into()));
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `fur-2-yl`, `then-2-oyl`, `(tetrazol-5-yl)-thiomethyl`
pub(super) fn short_heterocycles(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for l in ["2", "3"] {
        for (w, to) in [(format!("fur-{l}-yl"), format!("furan-{l}-yl")), (format!("fur-{l}-oyl"), format!("furan-{l}-carbonyl")), (format!("then-{l}-oyl"), format!("thiophene-{l}-carbonyl"))] {
            for (i, _) in lo.match_indices(&w) {
                let p = &lo[..i];
                if p.is_empty() || p.ends_with(|c: char| !c.is_ascii_alphabetic()) || w.starts_with("fur") && w.ends_with("-yl") && (p.ends_with("benzo") || p.ends_with("hydro") || ["methyl", "ethyl", "bromo", "chloro", "nitro", "phenyl", "cyano", "fluoro", "iodo", "formyl", "carbonyl", "methoxy", "carboxy", "butyl"].iter().any(|x| p.ends_with(x))) {
                    hits.push((i, i + w.len(), to.clone()));
                }
            }
        }
    }
    for w in ["yl-thiomethyl", "yl)-thiomethyl", "yl]-thiomethyl", "yl-thioethyl", "yl)-thioethyl"] {
        for (i, _) in lo.match_indices(w) {
            let h = i + w.find("-thio").unwrap_or(0);
            hits.push((h, h + 1, String::new()));
        }
    }
    // `cephem-4xi-carboxylic acid`: 立体を決めない記号
    let b = lo.as_bytes();
    for (i, _) in lo.match_indices("xi-") {
        let d = lo[..i].trim_end_matches(|c: char| c.is_ascii_digit()).len();
        if d < i && d > 0 && b[d - 1] == b'-' && b.get(i + 3).is_some_and(|c| c.is_ascii_alphabetic()) {
            hits.push((i, i + 2, String::new()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
