//! 系統名の綴りの揺れ: 抜けたハイフン、括弧の位置、古い基の名前、置き換えの要る酸・イオンの名前。

use super::*;

/// 順に全部かける。
pub(super) fn systematic(n: Normalized) -> Normalized {
    let n = missing_hyphens(n);
    let n = paren_alkyl(n);
    let n = old_words(n);
    let n = moved_locants(n);
    let n = glued_class_word(n);
    let n = bracketed_fusion_numbers(n);
    let n = redundant_element_locant(n);
    let n = substituted_iminodiacetic(n);
    let n = ring_yloxyacetic(n);
    let n = amino_acid_alkylamide(n);
    let n = sulfoximine(n);
    let n = nitrilium(n);
    let n = fluorenylmethyl_ester(n);
    compound_group_on_silane(n)
}

/// `i` (開き括弧) に対応する閉じ括弧。
fn close_of(b: &[u8], i: usize) -> Option<usize> {
    let mut depth = 0usize;
    for (k, c) in b.iter().enumerate().skip(i) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(k);
                }
            }
            _ => {}
        }
    }
    None
}

/// 小文字が `k` 個以上続く所がある (基の名前が入った括弧)。
fn has_word(s: &str, k: usize) -> bool {
    s.as_bytes().windows(k).any(|w| w.iter().all(u8::is_ascii_lowercase))
}

/// `1-(4chlorophenyl)`, `2-[2(4-chlorophenoxy)ethyl]`, `(4-fluorophenyl)3-pyridyl`: 番号と基のあいだのハイフン。
fn missing_hyphens(n: Normalized) -> Normalized {
    const WORDS: &[&str] = &[
        "chloro", "bromo", "fluoro", "iodo", "nitro", "amino", "cyano", "hydroxy", "methoxy", "ethoxy", "methyl", "ethyl", "phenyl", "dimethyl", "dimethoxy", "dichloro", "difluoro",
        "dibromo", "trimethyl", "trimethoxy", "trifluoro", "trichloro", "guanidino", "acetyl", "benzyl", "propyl", "butyl", "thia", "carboxy",
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = vec![];
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && !matches!(b[i - 1], b'-' | b',' | b'(' | b'[' | b'{' | b' ' | b')' | b']' | b'}') {
            i += 1;
            continue;
        }
        let st = i;
        while i < b.len() && (b[i].is_ascii_digit() || b[i] == b',' && b.get(i + 1).is_some_and(u8::is_ascii_digit)) {
            i += 1;
        }
        // 閉じ括弧の直後の番号
        if st > 0 && matches!(b[st - 1], b')' | b']' | b'}') && b.get(i) == Some(&b'-') && b.get(i + 1).is_some_and(u8::is_ascii_lowercase) {
            let mut depth = 0usize;
            let open = (0..st).rev().find(|&k| {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' => depth -= 1,
                    _ => {}
                }
                depth == 0
            });
            if open.is_some_and(|o| has_word(&t[o..st], 4)) {
                hits.push((st, st, "-".into()));
            }
        }
        let Some(&c) = b.get(i) else { break };
        if c.is_ascii_lowercase() && WORDS.iter().any(|w| lo[i..].starts_with(w)) {
            hits.push((i, i, "-".into()));
        } else if matches!(c, b'(' | b'[' | b'{') && (st == 0 || b[st - 1] != b',') && !t[st..i].contains(',') {
            // `3(2H)-one`, `2(R)-`, `1(6)` は番号の続き
            if close_of(b, i).is_some_and(|e| has_word(&t[i..e], 4) && e - i > 7) {
                hits.push((i, i, "-".into()));
            }
        }
    }
    replace_hits(n, &t, hits)
}

/// `2-[(4-tert-butyl)phenylamino]`, `5-(2-hydroxy)ethyl`: 番号付きの接頭語だけを括った括弧を、後の基まで広げる。
fn paren_alkyl(n: Normalized) -> Normalized {
    const SUBS: &[&str] = &["hydroxy", "phenyl", "tert-butyl", "t-butyl", "methoxy", "ethoxy", "chloro", "bromo", "fluoro", "iodo", "methyl", "nitro", "amino", "cyano", "trifluoromethyl"];
    const BASES: &[&str] = &["phenyl", "benzyl", "methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, _) in lo.match_indices('(') {
        if i > 0 && !matches!(b[i - 1], b'-' | b'[' | b'(' | b'{') {
            continue;
        }
        let Some(e) = close_of(b, i) else { continue };
        let inner = &lo[i + 1..e];
        let Some(w) = inner.find('-') else { continue };
        let locs = &inner[..w];
        if locs.is_empty() || !locs.bytes().all(|c| c.is_ascii_digit() || c == b',') {
            continue;
        }
        let body = &inner[w + 1..];
        let body = if locs.contains(',') { body.strip_prefix("di").or_else(|| body.strip_prefix("tri")).unwrap_or(body) } else { body };
        if !SUBS.contains(&body) {
            continue;
        }
        let Some(base) = BASES.iter().find(|x| lo[e + 1..].starts_with(**x)) else { continue };
        let end = e + 1 + base.len();
        // `(4-nitro)phenylene`, `(2-hydroxy)ethylene` などは別の基
        if lo[end..].starts_with("ene") || lo[end..].starts_with("idene") || lo[end..].starts_with("ate") {
            continue;
        }
        // `(4-methyl)phenylamine` は母体の一部
        hits.push((e, e + 1, String::new()));
        hits.push((end, end, ")".into()));
    }
    replace_hits(n, &t, hits)
}

/// 語の置き換え。`-` で始まる行は番号の直後だけ。`$` で終わる行は語の終わりだけ。
fn old_words(n: Normalized) -> Normalized {
    const ROWS: &[(&str, &str)] = &[
        ("nitroxy", "nitrooxy"),
        ("yloxyl)", "yloxy)"),
        ("2-picoline$", "2-methylpyridine"),
        ("3-picoline$", "3-methylpyridine"),
        ("4-picoline$", "4-methylpyridine"),
        ("2-pyrone$", "2h-pyran-2-one"),
        ("4-pyrone$", "4h-pyran-4-one"),
        ("quinaldine$", "-2-methylquinoline"),
        ("-2h-benzopyran", "-2h-1-benzopyran"),
        ("-4h-benzopyran", "-4h-1-benzopyran"),
        ("phosphinothious acid$", "phosphanethiol"),
        (" chlorothiophosphate$", " phosphorochloridothioate"),
        ("][1,2]benzisoxazol", "][1,2]benzoxazol"),
        ("pyromellitic acid$", "benzene-1,2,4,5-tetracarboxylic acid"),
        ("allylsulfon", "prop-2-enesulfon"),
        ("carboxyamid", "carboxamid"),
        ("caprophenone", "hexanophenone"),
        ("mono-p-toluenesulfon", "p-toluenesulfon"),
        ("yl-oxy", "yloxy"),
        ("hexafluoroisoprop", "1,1,1,3,3,3-hexafluoroisoprop"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (from, to) in ROWS {
        let (from, end) = from.strip_suffix('$').map_or((*from, false), |f| (f, true));
        for (i, _) in lo.match_indices(from) {
            let e = i + from.len();
            let next = b.get(e);
            if end && next.is_some_and(|c| !matches!(c, b' ' | b';' | b')' | b']')) {
                continue;
            }
            let prev = i.checked_sub(1).map(|k| b[k]);
            let first = from.as_bytes()[0];
            // 番号で始まる行: 番号の途中ではない
            if first.is_ascii_digit() && prev.is_some_and(|c| c != b'-' && c != b' ' && c != b'(' && c != b'[') {
                continue;
            }
            let mut to = (*to).to_string();
            match from {
                // `nitroxyl` はラジカル
                "nitroxy" if next == Some(&b'l') => continue,
                "quinaldine" => {
                    if !prev.is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b')' | b']')) {
                        to.remove(0);
                    }
                }
                "mono-p-toluenesulfon" | "allylsulfon" if prev.is_some_and(|c| c.is_ascii_alphabetic() || c == b'-') => continue,
                "phosphinothious acid" if !prev.is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b')' | b']' | b'}')) => continue,
                "hexafluoroisoprop" if prev == Some(b'-') && i >= 2 && b[i - 2].is_ascii_digit() => continue,
                "hexafluoroisoprop" if prev.is_some_and(|c| c.is_ascii_lowercase()) => continue,
                _ => {}
            }
            hits.push((i, e, to));
        }
    }
    // `4-hydroxyl-2-methyl`, `o-hydroxylbenzyl`
    for (i, _) in lo.match_indices("hydroxyl") {
        let rest = &lo[i + 8..];
        if b.get(i.wrapping_sub(1)).is_none_or(|c| matches!(c, b'-' | b'(' | b'[')) && (rest.starts_with('-') && rest.as_bytes().get(1).is_some_and(u8::is_ascii_digit) || ["benzyl", "phenyl", "methyl", "ethyl"].iter().any(|w| rest.starts_with(w))) {
            hits.push((i + 7, i + 8, String::new()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 番号の位置が変わる語: `5-phenyl-3-furonitrile` → `5-phenylfuran-3-carbonitrile`,
/// `pyrimidine-5-formamide` → `-5-carboxamide`, `2-(N-benzylimino)` → `2-(benzylimino)`。
fn moved_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, _) in lo.match_indices("-furonitrile") {
        if i == 0 || !matches!(b[i - 1], b'2' | b'3') {
            continue;
        }
        let d = b[i - 1] as char;
        let st = match i.checked_sub(2) {
            None => i - 1,
            Some(h) if b[h] == b'-' && h > 0 && (b[h - 1].is_ascii_lowercase() || matches!(b[h - 1], b')' | b']' | b'}')) => h,
            _ => continue,
        };
        hits.push((st, i + "-furonitrile".len(), format!("furan-{d}-carbonitrile")));
    }
    for (i, _) in lo.match_indices("-formamide") {
        let e = i + "-formamide".len();
        if e != lo.len() || i < 4 || !b[i - 1].is_ascii_digit() || b[i - 2] != b'-' {
            continue;
        }
        let ring = &lo[..i - 2];
        if ["ine", "ole", "furan", "thiophene", "pyran", "ene", "ane"].iter().any(|w| ring.ends_with(w)) {
            hits.push((i + 1, e, "carboxamide".into()));
        }
    }
    for (i, _) in lo.match_indices("(n-") {
        if let Some(e) = close_of(b, i) {
            let x = &lo[i + 3..e];
            if x.ends_with("ylimino") && !x.contains(['-', '(', '[', ',']) {
                hits.push((i + 1, i + 3, String::new()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `4-bromophenylisothiocyanate`, `bis(5-bromo-2,4-difluorophenyl)carbonate`: くっついた官能種類の語を離す。
fn glued_class_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for w in ["isothiocyanate", "isocyanate", "azide"] {
        let Some(head) = lo.strip_suffix(w) else { continue };
        // `phenylsulfonylazide`, `carbonylazide` は酸アジドの読みがある
        if (head.ends_with("phenyl") || head.ends_with("benzyl") || head.ends_with("ethyl") || head.ends_with("propyl")) && !head.contains(' ') {
            return replace_hits(n, &t, vec![(head.len(), head.len(), " ".into())]);
        }
    }
    for w in ["carbonate", "oxalate", "sulfoxide", "selenide", "sulfide", "disulfide"] {
        let Some(head) = lo.strip_suffix(w) else { continue };
        let first = if head.starts_with("bis(") || head.starts_with("bis[") { 3 } else if head.starts_with("bis-[") || head.starts_with("bis-(") { 4 } else { continue };
        if close_of(lo.as_bytes(), first) == Some(head.len() - 1) {
            return replace_hits(n, &t, vec![(head.len(), head.len(), " ".into())]);
        }
    }
    n
}

/// `S-methyl-S-phenylsulfoximine`, `S-methyl-S-phenyl-N-tosylsulfoximide`:
/// `imino(methyl)(phenyl)-lambda6-sulfanone`。
fn sulfoximine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(head) = ["sulfoximine", "sulfoximide"].iter().find_map(|w| lo.strip_suffix(w)) else { return n };
    let head = head.trim_end_matches([' ', '-']);
    let b = head.as_bytes();
    // 深さ 0 の `S-`, `N-` で切る
    let mut cuts = vec![];
    let mut depth = 0usize;
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth = depth.saturating_sub(1),
            b's' | b'n' if depth == 0 && b.get(i + 1) == Some(&b'-') && (i == 0 || b[i - 1] == b'-') => cuts.push(i),
            _ => {}
        }
    }
    if cuts.len() < 2 {
        return n;
    }
    let mut s = vec![];
    let mut im = vec![];
    for (k, &c) in cuts.iter().enumerate() {
        let e = cuts.get(k + 1).map_or(b.len(), |x| x - 1);
        let part = t[c + 2..e].to_string();
        if b[c] == b's' { s.push(part) } else { im.push(part) }
    }
    let (Ok([a, c]), true) = (<[String; 2]>::try_from(s), im.len() < 2) else { return n };
    let imino = im.first().map_or("imino".to_string(), |x| format!("[({x})imino]"));
    // 前に付いた立体 (`(R)-(-)-`) はそのまま残す
    replace_hits(n, &t, vec![(cuts[0], t.len(), format!("{imino}({a})({c})-lambda6-sulfanone"))])
}

/// `N-(3-chlorophenyl)acetonitrilium`: 窒素に基の付いたニトリル。
fn nitrilium(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(head) = lo.strip_suffix("acetonitrilium") else { return n };
    let Some(x) = lo.strip_prefix("n-").map(|_| &t[2..head.len()]) else { return n };
    if x.is_empty() {
        return n;
    }
    let to = format!("ethylidyne({x})azanium");
    replace_hits(n, &t, vec![(0, t.len(), to)])
}

/// `1-tert-butyl 4-(9H-fluoren-9-yl)methyl ...dicarboxylate`: 番号の付いたエステルの語を括弧に入れる。
fn fluorenylmethyl_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.ends_with("ate") {
        return n;
    }
    let mut hits = vec![];
    for w in ["-(9h-fluoren-9-yl)methyl ", "-(fluoren-9-yl)methyl "] {
        for (i, _) in lo.match_indices(w) {
            let st = lo[..i].rfind(' ').map_or(0, |k| k + 1);
            if lo[st..i].bytes().all(|c| c.is_ascii_digit() || c == b'\'' || c == b'n') && st < i {
                hits.push((i + 1, i + 1, "[".to_string()));
                hits.push((i + w.len() - 1, i + w.len() - 1, "]".to_string()));
            }
        }
    }
    replace_hits(n, &t, hits)
}

/// PubChem `1-cyclohexylethyl(dimethoxy)silane`, `dichloromethyl(phenyl)silane`: 先頭の括弧のない複合の基は 1 つの基。
fn compound_group_on_silane(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let Some(open) = lo.find('(') else { return n };
    let w = &lo[..open];
    let Some(close) = close_of(b, open) else { return n };
    if w.contains([' ', ';']) || !matches!(&lo[close + 1..], "silane" | "phosphane" | "germane" | "stannane" | "borane" | "arsane") {
        return n;
    }
    let Some(head) = ["methyl", "ethyl", "ethenyl"].iter().filter_map(|x| w.strip_suffix(x)).min_by_key(|h| h.len()) else { return n };
    let chain = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "octyl", "vinyl", "ethenyl", "allyl"];
    let compound = ["yl", "oxy", "chloro", "fluoro", "bromo", "iodo"].iter().any(|x| head.ends_with(x)) && !chain.iter().any(|x| head == *x || head.strip_prefix("di") == Some(*x));
    if !compound {
        return n;
    }
    replace_hits(n, &t, vec![(0, 0, "(".into()), (open, open, ")".into())])
}

/// `N-(1,3-oxazolo[4,5-b]pyridin-2-yl)`, `[5,4-d]1,3-thiazole`: 縮合名の成分の番号は角括弧に入れる。
fn bracketed_fusion_numbers(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &["thiazolo[", "oxazolo[", "triazolo[", "thiadiazolo[", "oxadiazolo[", "dioxolo[", "dithiolo["];
    const ENDS: &[&str] = &["thiazol", "oxazol", "triazol", "thiadiazol", "oxadiazol", "dioxol", "dithiol"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for i in 0..b.len() {
        if !b[i].is_ascii_digit() || i > 0 && !matches!(b[i - 1], b'(' | b'[' | b'{' | b' ' | b']' | b'-') {
            continue;
        }
        let e = i + lo[i..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        if b.get(e) != Some(&b'-') || !lo[i..e].contains(',') {
            continue;
        }
        let rest = &lo[e + 1..];
        // 前が縮合の `]` (`[5,4-d]`) か、後ろが縮合の接頭語
        let after_fusion = i >= 3 && b[i - 1] == b']' && b[i - 2].is_ascii_lowercase() && b[i - 3] == b'-';
        if after_fusion && ENDS.iter().any(|w| rest.strip_prefix(w).is_some_and(|r| r.starts_with('e') && !r.starts_with("en") || r.starts_with('-') || r.starts_with("yl"))) || (i == 0 || b[i - 1] != b'-' && b[i - 1] != b']') && RINGS.iter().any(|w| rest.starts_with(w)) {
            hits.push((i, e + 1, format!("[{}]", &t[i..e])));
        }
    }
    replace_hits(n, &t, hits)
}

/// 付く所が 1 つしかない元素のロカント: `N-phenyliminodiacetic acid`, `C-phenyl-methylamine`,
/// `diethyl P-methylphosphonate`。1 位と分かっている鎖の番号 `(1-pentyloxy)`。
fn redundant_element_locant(n: Normalized) -> Normalized {
    const ALKYL: &[&str] = &["propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = vec![];
    if let (Some(x), Some(y)) = (t.strip_prefix("C-("), lo.strip_suffix("methylamine").map(|h| h.trim_end_matches('-').len())) {
        if close_of(t.as_bytes(), 2) == Some(y - 1) && !x.is_empty() {
            hits.push((0, 2, String::new()));
            hits.push((y, lo.len() - "methylamine".len(), String::new()));
        }
    }
    if let Some(i) = t.find(" P-").filter(|_| lo.ends_with("phosphonate") && !lo.contains("bisphosphonate")) {
        hits.push((i + 1, i + 3, String::new()));
    }
    for (i, _) in lo.match_indices("(1-") {
        let rest = &lo[i + 3..];
        if let Some(a) = ALKYL.iter().find(|a| rest.starts_with(**a)) {
            let after = rest[a.len()..].trim_start_matches('-');
            if ["oxy)", "amino)", "sulfinyl)", "sulfonyl)", "sulfanyl)", "thio)"].iter().any(|w| after.starts_with(w)) {
                hits.push((i + 1, i + 3, String::new()));
                let gap = rest.len() - a.len() - after.len();
                if gap > 0 {
                    hits.push((i + 3 + a.len(), i + 3 + a.len() + gap, String::new()));
                }
            }
        }
    }
    // `N-tert-butyl-N'-octyl ethylenediamine`, `1,2-diphenylethylenediamine`
    if let Some(h) = lo.strip_suffix("ethylenediamine") {
        if h.ends_with(' ') && t.starts_with('N') && !h.trim_end().contains(' ') {
            hits.push((h.len() - 1, h.len(), String::new()));
        } else if h.len() > 4 && (t.starts_with("1,2-") || h.starts_with("(1") && h.contains(")-1,2-")) && !t.contains("N-") && !t.contains("N,") {
            hits.push((h.len(), lo.len(), "ethane-1,2-diamine".into()));
        }
    }
    // `3,4-methylenedioxyphenylacetamide`
    for (i, w) in lo.match_indices("3,4-methylenedioxyphenyl") {
        let e = i + w.len();
        if (i == 0 || matches!(lo.as_bytes()[i - 1], b'(' | b'[' | b' ')) && lo.as_bytes().get(e).is_some_and(u8::is_ascii_lowercase) {
            hits.push((i, e, "(1,3-benzodioxol-5-yl)".into()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-acetyl-L-leucine isopropylamide` → `Nalpha-acetyl-N-(isopropyl)-L-leucinamide`。
fn amino_acid_alkylamide(n: Normalized) -> Normalized {
    const ACIDS: &[(&str, &str)] = &[
        ("glycine", "glycinamide"), ("alanine", "alaninamide"), ("valine", "valinamide"), ("leucine", "leucinamide"), ("isoleucine", "isoleucinamide"), ("phenylalanine", "phenylalaninamide"),
        ("tyrosine", "tyrosinamide"), ("tryptophan", "tryptophanamide"), ("serine", "serinamide"), ("threonine", "threoninamide"), ("methionine", "methioninamide"), ("proline", "prolinamide"),
        ("lysine", "lysinamide"), ("histidine", "histidinamide"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some((a, w)) = lo.split_once(' ') else { return n };
    let Some(r) = w.strip_suffix("amide").filter(|r| r.ends_with("yl") && !r.contains(' ') && !r.ends_with("sulfonyl")) else { return n };
    let Some((name, amide)) = ACIDS.iter().filter(|(x, _)| a.ends_with(x)).max_by_key(|(x, _)| x.len()) else { return n };
    let st = a.len() - name.len();
    // `l-`, `d-`, `dl-` の前に基が付いていれば、その N- は α 位
    let conf = ["dl-", "l-", "d-"].iter().find(|c| a[..st].ends_with(**c) && (st == c.len() || a.as_bytes()[st - c.len() - 1] == b'-'));
    let cst = st - conf.map_or(0, |c| c.len());
    let sub = &t[..cst];
    if !(sub.is_empty() || sub.ends_with('-') && sub.starts_with("N-")) {
        return n;
    }
    let sub = sub.strip_prefix("N-").map_or(String::new(), |x| format!("Nalpha-({})-", x.trim_end_matches('-')));
    let conf = conf.map_or(String::new(), |c| c.to_ascii_uppercase());
    let r = &t[a.len() + 1..a.len() + 1 + r.len()];
    replace_hits(n, &t, vec![(0, t.len(), format!("{sub}N-({r})-{conf}{amide}"))])
}

/// `N-phenyliminodiacetic acid`, `diethyl allyliminodiacetate`: 置換基は窒素に付く
/// (`2,2'-[(allyl)azanediyl]diacetate`)。
fn substituted_iminodiacetic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("iminodiacet") else { return n };
    let st = lo[..i].rfind(' ').map_or(0, |k| k + 1);
    let x = &t[st..i];
    let x = x.strip_prefix("N-").unwrap_or(x).trim_end_matches('-');
    let tail = &lo[i + "iminodiacet".len()..];
    // 括弧の中に空白のある名前や、番号で始まる接頭語 (`2-methyliminodiacetic`) は読まない
    if x.is_empty() || x.starts_with(|c: char| c.is_ascii_digit()) || x.contains("N-") || x.contains(',') && !x.starts_with('(') && !x.starts_with('[') || !(tail == "ic acid" || tail == "ate") {
        return n;
    }
    let open = x.matches(['(', '[', '{']).count();
    if open != x.matches([')', ']', '}']).count() {
        return n;
    }
    replace_hits(n, &t, vec![(st, i + "imino".len(), format!("2,2'-[({x})azanediyl]"))])
}

/// `5-phenyl-3-isoxazolyloxyacetic acid`: 酢酸の位置は 1 つなので、前の番号は環のもの
/// (`(5-phenyl-3-isoxazolyl)oxyacetic acid`)。
fn ring_yloxyacetic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for w in ["yloxyacetic acid", "yloxyacetate", "ylthioacetic acid", "ylthioacetate"] {
        let Some(h) = lo.strip_suffix(w) else { continue };
        let st = h.rfind(' ').map_or(0, |k| k + 1);
        let ring = st + h[st..].bytes().rposition(|c| !c.is_ascii_lowercase()).map_or(0, |k| k + 1);
        if ring < st + 4 || b[ring - 1] != b'-' || !b[ring - 2].is_ascii_digit() || b[ring - 3] != b'-' || h.len() < ring + 4 || h[ring..].ends_with("phen") || !b[st].is_ascii_digit() {
            continue;
        }
        let first = &h[st..st + h[st..].find('-').unwrap_or(0)];
        if first.contains(&h[ring - 2..ring - 1]) {
            continue;
        }
        return replace_hits(n, &t, vec![(st, st, "(".into()), (h.len() + 2, h.len() + 2, ")".into())]);
    }
    n
}
