//! 系統名の綴りの揺れ: 抜けたハイフン、括弧の位置、古い基の名前、置き換えの要る酸・イオンの名前。

use super::*;

/// 順に全部かける。
pub(super) fn systematic(n: Normalized) -> Normalized {
    let n = loose_words(n);
    let n = loose_marks(n);
    let n = loose_leading_stereo(n);
    let n = split_ring_words(n);
    let n = located_acid_ester_salt(n);
    let n = located_ester_words(n);
    let n = spaced_n_prefix(n);
    let n = semicolon_locants(n);
    let n = stilbene_terphenyl(n);
    let n = located_alkylene(n);
    let n = o_compound_alkyl(n);
    let n = paren_fusion(n);
    let n = bis_fusion_prefix(n);
    // `N-methylfuran-2-amido`: N の置換基を分ける規則 (n_alkyl_acylamino など) より先に carboxamido に揃える
    let n = ring_amido(n);
    let n = missing_hyphens(n);
    let n = paren_alkyl(n);
    let n = old_words(n);
    let n = inner_stereo(n);
    let n = bicyclohexyl(n);
    let n = n_locant_phenyl(n);
    let n = para_phenyl(n);
    let n = moved_locants(n);
    let n = ring_aldoxime(n);
    let n = glued_class_word(n);
    let n = bracketed_fusion_numbers(n);
    let n = redundant_element_locant(n);
    let n = substituted_iminodiacetic(n);
    let n = ring_yloxyacetic(n);
    let n = amino_acid_alkylamide(n);
    let n = sulfoximine(n);
    let n = nitrilium(n);
    let n = sulfilimine(n);
    let n = fluorenylmethyl_ester(n);
    let n = phenoxyacetic_ring_locants(n);
    let n = whole_name_forms(n);
    let n = located_morpholinyl(n);
    let n = boc_amino(n);
    let n = n_thiocarbamoyl(n);
    let n = comma_forms(n);
    let n = oxa_chain_link(n);
    let n = n_acyl_ring_ylamino(n);
    let n = phosphorylmethyl_sides(n);
    let n = ring_yl_carbamate(n);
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
        "chloro", "bromo", "fluoro", "iodo", "nitro", "amino", "cyano", "hydroxy", "methoxy", "ethoxy", "methyl", "ethyl", "phenyl", "dimethyl", "dimethoxy", "dichloro", "difluoro", "diaza", "dioxa", "dithia", "oxaza",
        "dibromo", "trimethyl", "trimethoxy", "trifluoro", "trichloro", "guanidino", "acetyl", "benzyl", "propyl", "butyl", "thia", "carboxy",
    ];
    let t = n.text.clone();
    // ハイフンが 1 つもない題名 (`2(2methoxyphenoxy)propanoate`) は dehyphen.rs が全体を見て読む
    if !t.contains('-') {
        return n;
    }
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
    // (読み直しの途中でハイフンが一部だけ戻った題名も同じ)
    if hits.len() > t.matches('-').count() {
        return n;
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
        ("oxalamic acid", "oxamic acid"),
        ("oxalamate", "oxamate"),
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
        ("(2-naphthylacetyl)", "((naphthalen-2-yl)acetyl)"),
        ("(2-naphthylphenylamin", "((naphthalen-2-yl)(phenyl)amin"),
        ("(2h-benzopyran", "(2h-1-benzopyran"),
        ("[2h-benzopyran", "[2h-1-benzopyran"),
        ("-ortho-xylene$", "-1,2-dimethylbenzene"),
        ("-o-xylene$", "-1,2-dimethylbenzene"),
        ("-m-xylene$", "-1,3-dimethylbenzene"),
        ("-p-xylene$", "-1,4-dimethylbenzene"),
        ("benzene sulfochloride$", "benzenesulfonyl chloride"),
        ("sulfochloride$", "sulfonyl chloride"),
        ("tri-n-butyl", "tributyl"),
        ("dip-tolyl", "di-p-tolyl"),
        ("benzothioamide$", "benzenecarbothioamide"),
        ("acetoamide$", "acetamide"),
        ("3-pyrazolidone$", "pyrazolidin-3-one"),
        ("3-thiolene$", "2,5-dihydrothiophene"),
        ("2-thiolene$", "2,3-dihydrothiophene"),
        ("benzimidazoline$", "-2,3-dihydro-1h-benzimidazole"),
        ("ylaminium$", "ylammonium"),
        ("2-butylamine$", "butan-2-amine"),
        ("chinolin", "quinolin"),
        ("2(1h)-pyridone$", "pyridin-2(1h)-one"),
        ("4(1h)-pyridone$", "pyridin-4(1h)-one"),
        ("4(3h)-pyrimidone$", "pyrimidin-4(3h)-one"),
        ("4-pyrimidone$", "pyrimidin-4(3h)-one"),
        ("2(1h)-pyrimidone$", "pyrimidin-2(1h)-one"),
        ("2-pyrimidone$", "pyrimidin-2(1h)-one"),
        ("3(2h,4h)-1,2,4-triazolone$", "2,4-dihydro-3h-1,2,4-triazol-3-one"),
        ("4-chromone$", "chromone"),
        ("aceticacid$", "acetic acid"),
        ("carbamicacid$", "carbamic acid"),
        ("carbothioic acid amide$", "carbothioamide"),
        ("serineamide", "serinamide"),
        ("alpha-picoline$", "2-methylpyridine"),
        ("gamma-picoline$", "4-methylpyridine"),
        ("ortho-toluidin", "o-toluidin"),
        ("benzo-diazepin", "benzodiazepin"),
        ("picolinicacid$", "picolinic acid"),
        ("nicotinicacid$", "nicotinic acid"),
        ("benzenenitrile$", "benzonitrile"),
        ("(pentafluorosulfur)", "(pentafluoro-lambda6-sulfanyl)"),
        ("iumbromid$", "ium bromide"),
        ("iumchlorid$", "ium chloride"),
        ("iumjodid$", "ium iodide"),
        ("l-(+)-", "l-"),
        ("l-(-)-", "l-"),
        ("d-(+)-", "d-"),
        ("d-(-)-", "d-"),
        ("benzo-thiazol", "benzothiazol"),
        ("benzo-oxazol", "benzoxazol"),
        ("benzo-1,2,4-triazin", "1,2,4-benzotriazin"),
        ("benzimidate$", "benzenecarboximidate"),
        ("ethan-amine$", "ethanamine"),
        ("propan-amine$", "propanamine"),
        ("aza-adamantan", "azaadamantan"),
        ("ic acid, hydrazide$", "ic acid hydrazide"),
        ("ic methyl ester$", "ic acid methyl ester"),
        ("ic ethyl ester$", "ic acid ethyl ester"),
        ("formamidyl", "formamido"),
        ("benzamidyl", "benzamido"),
        ("acetamidyl", "acetamido"),
        ("oximino", "hydroxyimino"),
        ("1-butylamine$", "butan-1-amine"),
        ("1-propylamine$", "propan-1-amine"),
        ("1-pentylamine$", "pentan-1-amine"),
        ("2-propylamine$", "propan-2-amine"),
        ("carbimidoyl chloride$", "carboximidoyl chloride"),
        ("([e]-", "((e)-"),
        ("([z]-", "((z)-"),
        ("methoxylphen", "methoxyphen"),
        ("salicylidene", "(2-hydroxybenzylidene)"),
        ("anoamide$", "anamide"),
        ("carbamate tert-butyl ester$", "carbamic acid tert-butyl ester"),
        ("phosphonamidoate$", "phosphonamidate"),
        ("benzocyclobutane$", "benzocyclobutene"),

        ("hexafluoroisopropyl", "(1,1,1,3,3,3-hexafluoropropan-2-yl)"),
        ("hexafluoroisopropoxy", "(1,1,1,3,3,3-hexafluoropropan-2-yl)oxy"),
        ("thiophosphinate$", "phosphinothioate"),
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
                "quinaldine" | "benzimidazoline" => {
                    if !prev.is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b')' | b']')) {
                        to.remove(0);
                    }
                }
                "mono-p-toluenesulfon" | "allylsulfon" if prev.is_some_and(|c| c.is_ascii_alphabetic() || c == b'-') => continue,
                // 単独の名前はそのまま読める
                "2-butylamine" | "1-butylamine" | "1-propylamine" | "1-pentylamine" | "2-propylamine" if prev != Some(b'-') || i < 3 || !b[i - 2].is_ascii_lowercase() => continue,
                "benzothioamide" if prev.is_none() => continue,

                "sulfochloride" if prev == Some(b' ') => continue,
                // (`methyl-(+)-`, `1d-(+)-` は配置の L-/D- ではない)
                "l-(+)-" | "l-(-)-" | "d-(+)-" | "d-(-)-" if !t[i..].starts_with(['L', 'D']) || prev.is_some_and(|c| c.is_ascii_alphanumeric()) => continue,
                // `1-phenyl-3-pyrazolidone`: 前の接頭語に続ける
                "3-pyrazolidone" | "2-butylamine" | "1-butylamine" | "1-propylamine" | "1-pentylamine" | "2-propylamine" | "2(1h)-pyridone" | "4(1h)-pyridone" | "4(3h)-pyrimidone" | "4-pyrimidone" | "2(1h)-pyrimidone" | "2-pyrimidone" | "4-chromone"
                    if prev == Some(b'-') && i >= 2 && !b[i - 2].is_ascii_digit() => {
                    hits.push((i - 1, e, to));
                    continue;
                }
                "phosphinothious acid" if !prev.is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b')' | b']' | b'}')) => continue,
                // `1,1,1,3,3,3-hexafluoroisopropyl`: 前の番号ごと置き換える
                "hexafluoroisopropyl" | "hexafluoroisopropoxy" if lo[..i].ends_with("1,1,1,3,3,3-") => {
                    hits.push((i - 12, e, to));
                    continue;
                }
                "hexafluoroisopropyl" | "hexafluoroisopropoxy" if prev.is_some_and(|c| c.is_ascii_lowercase()) => continue,
                "thiophosphinate" if !prev.is_some_and(|c| c.is_ascii_lowercase() || c == b')') => continue,
                _ => {}
            }
            hits.push((i, e, to));
        }
    }
    // `4-(1-benzylpiperidin-4-oxy)benzoic`: 環の位置の `-4-oxy` は `-4-yloxy`
    for (i, _) in lo.match_indices("-oxy") {
        let at = b.get(i + 4).is_some_and(|c| matches!(c, b')' | b']'));
        if at && i > 6 && b[i - 1].is_ascii_digit() && b[i - 2] == b'-' && ["idin", "ophen", "furan", "ridin", "azin", "pyran"].iter().any(|w| lo[..i - 2].ends_with(w)) {
            hits.push((i + 1, i + 1, "yl".into()));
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
            if (x.ends_with("ylimino") || x.ends_with("oxyimino")) && !x.contains(['-', '(', '[', ',']) {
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
    // `3-(chloroacetylamino)benzoylchloride`, `N-methyl-N-phenylcarbamoylchloride`
    if let Some(h) = lo.strip_suffix("thiocarbamoylchloride").filter(|h| h.ends_with([')', 'l'])) {
        return replace_hits(n, &t, vec![(h.len(), lo.len(), "carbamothioyl chloride".into())]);
    }
    if let Some(h) = lo.strip_suffix("chloride").filter(|h| ["benzoyl", "carbamoyl", "sulfonyl", "acetyl"].iter().any(|x| h.ends_with(x)) && h.contains('-') && !h.contains(' ')) {
        return replace_hits(n, &t, vec![(h.len(), h.len(), " ".into())]);
    }
    // `2,5-dicyanobenzylbromide`
    for w in ["bromide", "chloride", "iodide"] {
        if let Some(h) = lo.strip_suffix(w).filter(|h| h.ends_with("benzyl") && h.contains('-') && !h.contains(' ')) {
            return replace_hits(n, &t, vec![(h.len(), h.len(), " ".into())]);
        }
    }
    for w in ["isothiocyanate", "isocyanate", "azide"] {
        let Some(head) = lo.strip_suffix(w) else { continue };
        // `phenylsulfonylazide`, `carbonylazide` は酸アジドの読みがある
        if (head.ends_with("phenyl") || head.ends_with("benzyl") || head.ends_with("ethyl") || head.ends_with("propyl")) && !head.contains(' ') {
            return replace_hits(n, &t, vec![(head.len(), head.len(), " ".into())]);
        }
    }
    // `thiophene-2-carbaldehyde-p-chlorophenylhydrazone`, `(phenylsulfonylmethyl)-(pyrid-2-yl)-ketone`
    if let Some(i) = lo.find("aldehyde-").filter(|i| lo.ends_with("hydrazone") && !lo[*i..].contains(' ')) {
        return replace_hits(n, &t, vec![(i + 8, i + 9, " ".into())]);
    }
    if let Some(h) = lo.strip_suffix("ketone").filter(|h| h.ends_with(")-") || h.ends_with(") ")) {
        let mut hits = vec![];
        if h.matches(")-(").count() == 1 && h.starts_with('(') {
            let i = h.find(")-(").unwrap_or(0);
            hits.push((i + 1, i + 2, String::new()));
        }
        if h.ends_with('-') {
            hits.push((h.len() - 1, h.len(), " ".into()));
        }
        return replace_hits(n, &t, hits);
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
    // CAS `Sulfoximine, N-methyl-S-phenyl-S-2-thienyl-`
    if lo.starts_with("sulfoximine, ") && lo.ends_with('-') {
        let n = replace_hits(n, &t, vec![(0, 13, String::new()), (t.len() - 1, t.len(), "sulfoximine".into())]);
        return sulfoximine(n);
    }
    let Some(head) = ["sulfoximine", "sulfoximide", "sulphoximine", "sulphoximide"].iter().find_map(|w| lo.strip_suffix(w)) else { return n };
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
        // (`S-S-…` のように中身がない)
        let Some(part) = t.get(c + 2..e).filter(|x| !x.is_empty()).map(str::to_string) else { return n };
        if b[c] == b's' { s.push(part) } else { im.push(part) }
    }
    let (Ok([a, c]), true) = (<[String; 2]>::try_from(s), im.len() < 2) else { return n };
    let imino = im.first().map_or("imino".to_string(), |x| format!("[({x})imino]"));
    // 前に付いた立体 (`(R)-(-)-`) はそのまま残す
    replace_hits(n, &t, vec![(cuts[0], t.len(), format!("{imino}({a})({c})-lambda6-sulfanone"))])
}

/// `S,S-dimethyl-N-(phenylsulfonyl)sulfilimine` → `[(phenylsulfonyl)imino](dimethyl)-lambda4-sulfane`。
fn sulfilimine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(h) = lo.strip_suffix("sulfilimine") else { return n };
    let Some((alk, x)) = t[..h.len()].trim_end_matches('-').strip_prefix("S,S-").and_then(|r| r.split_once("-N-")) else { return n };
    if !alk.starts_with("di") || !alk.ends_with("yl") || alk.contains('-') || x.is_empty() {
        return n;
    }
    replace_hits(n, &t, vec![(0, t.len(), format!("[({x})imino]({alk})-lambda4-sulfane"))])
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

/// `cyclohexylmethyl`, `1,1-diethoxyethyl`: 置換基の付いた methyl / ethyl / ethenyl (鎖のアルキル 2 つの並びは除く)。
fn is_compound_alkyl(w: &str) -> bool {
    let Some(head) = ["methyl", "ethyl", "ethenyl"].iter().filter_map(|x| w.strip_suffix(x)).min_by_key(|h| h.len()) else { return false };
    let chain = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "octyl", "vinyl", "ethenyl", "allyl"];
    ["yl", "oxy", "chloro", "fluoro", "bromo", "iodo"].iter().any(|x| head.ends_with(x)) && !chain.iter().any(|x| head == *x || head.strip_prefix("di") == Some(*x))
}

/// PubChem `1-cyclohexylethyl(dimethoxy)silane`, `dichloromethyl(phenyl)silane`: 先頭の括弧のない複合の基は 1 つの基。
fn compound_group_on_silane(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    // `1,1-diethoxyethyl-[...]silane`, `diphenylphosphanylmethyl-diphenyl-...phosphane`: ハイフンの前も 1 つの基
    if !lo.contains([' ', ';']) && (lo.ends_with("silane") || lo.ends_with("phosphane") || lo.ends_with("arsane") || lo.ends_with("stibane")) {
        let cut = (1..b.len()).find(|&i| b[i] == b'-' && b[i - 1].is_ascii_lowercase());
        // (`1-methoxyethoxy-di(propan-2-yl)silane`: 番号の付いた置換アルコキシも)
        // (`1,1-dimethoxybutyl-[…]silane`: 番号が 2 つ以上なら置換基の付いた基)
        let alkoxy = |w: &str| w.as_bytes()[0].is_ascii_digit() && w[..w.find('-').unwrap_or(0)].contains(',') && w.ends_with("yl") || w.as_bytes()[0].is_ascii_digit() && ["ethoxy", "propoxy", "butoxy"].iter().any(|x| w.strip_suffix(x).is_some_and(|h| h.ends_with(|c: char| c.is_ascii_lowercase())));
        if let Some(c) = cut.filter(|&c| !lo[..c].contains(['(', '[', '{']) && (is_compound_alkyl(&lo[..c]) || alkoxy(&lo[..c]))) {
            return replace_hits(n, &t, vec![(0, 0, "(".into()), (c, c, ")".into())]);
        }
    }
    let Some(open) = lo.find('(') else { return n };
    let w = &lo[..open];
    let Some(close) = close_of(b, open) else { return n };
    // `(4-tert-butylphenyl)methyl-dichlorosilane` (PubChem): `(環)methyl-` も 1 つの基
    if open == 0 && !lo.contains([' ', ';']) && (lo.ends_with("silane") || lo.ends_with("phosphane")) && lo[close + 1..].starts_with("methyl-") && lo[close + 8..].bytes().all(|c| c.is_ascii_lowercase()) {
        return replace_hits(n, &t, vec![(0, 0, "[".into()), (close + 7, close + 7, "]".into())]);
    }
    if w.contains([' ', ';']) || !matches!(&lo[close + 1..], "silane" | "phosphane" | "phosphanium" | "germane" | "stannane" | "borane" | "arsane") {
        return n;
    }
    // `1,1-dibutoxybutoxy(ethenyl)silane`, `1-bromoprop-2-enyl(dipropyl)silane`: 単核の母体に番号はないので、
    // 番号で始まれば 1 つの基
    let numbered = w.starts_with(|c: char| c.is_ascii_digit()) && (w.ends_with("yl") || w.ends_with("oxy"));
    if !numbered && !is_compound_alkyl(w) {
        return n;
    }
    replace_hits(n, &t, vec![(0, 0, "(".into()), (open, open, ")".into())])
}

/// `benzimidazole-2-aldoxime` → `benzimidazole-2-carbaldehyde oxime`。
fn ring_aldoxime(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let Some(h) = lo.strip_suffix("aldoxime") else { return n };
    let k = h.len();
    if k < 6 || !matches!(b[k - 1], b'-' | b' ') || !b[k - 2].is_ascii_digit() && b[k - 1] == b'-' {
        return n;
    }
    // `1,5-dimethylbenzimidazole 2-aldoxime`
    if b[k - 1] == b' ' || !(b[k - 3] == b'-' || b[k - 3] == b' ') {
        return n;
    }
    replace_hits(n, &t, vec![(k - 3, k - 2, "-".into()), (k, lo.len(), "carbaldehyde oxime".into())])
}

/// `N-(1,3-oxazolo[4,5-b]pyridin-2-yl)`, `[5,4-d]1,3-thiazole`: 縮合名の成分の番号は角括弧に入れる。
fn bracketed_fusion_numbers(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &["thiazolo[", "oxazolo[", "triazolo[", "thiadiazolo[", "oxadiazolo[", "dioxolo[", "dithiolo[", "thiazino[", "oxazino[", "dioxino[", "dithiino[", "diazepino["];
    const ENDS: &[&str] = &["thiazol", "oxazol", "triazol", "thiadiazol", "oxadiazol", "dioxol", "dithiol", "oxazin", "thiazin", "diazepin", "oxazepin", "thiazepin", "benzodiazepin", "benzoxazin", "benzothiazin"];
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
        if after_fusion && ENDS.iter().any(|w| rest.strip_prefix(w).is_some_and(|r| r.starts_with('e') && !r.starts_with("en") || r.starts_with('-') || r.starts_with("yl"))) || (i == 0 || b[i - 1] != b']') && RINGS.iter().any(|w| rest.starts_with(w)) {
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
    if let (Some(x), Some(y)) = (["C-(", "C-[", "c-(", "c-["].iter().find_map(|p| t.strip_prefix(p)), lo.strip_suffix("methylamine").map(|h| h.trim_end_matches('-').len())) {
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

/// `(+/-) 1-phenylethanol`, `(R)(+)-...`, `(+/-)-(2RS,3SR)-methyl ...`: 先頭の旋光・ラセミの印の書き方。
fn loose_leading_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for m in ["(+/-)", "(+-)", "(+)", "(-)"] {
        if let Some(r) = t.strip_prefix(m) {
            let sp = r.len() - r.trim_start_matches([' ', '-']).len();
            let rest = &r[sp..];
            // 立体の括弧が続くときは、印には情報がない
            let stereo = rest.strip_prefix('(').and_then(|x| x.split_once(')')).is_some_and(|(x, _)| x.len() < 30 && x.bytes().any(|c| c.is_ascii_digit()) && x.bytes().all(|c| c.is_ascii_digit() || matches!(c, b'R' | b'S' | b'E' | b'Z' | b',' | b'*' | b'a')));
            if stereo {
                return replace_hits(n, &t, vec![(0, m.len() + sp, String::new())]);
            }
            if r.starts_with(' ') {
                return replace_hits(n, &t, vec![(m.len(), m.len() + sp, "-".into())]);
            }
        }
    }
    for m in ["(R)(+)-", "(R)(-)-", "(S)(+)-", "(S)(-)-"] {
        if t.starts_with(m) {
            return replace_hits(n, &t, vec![(3, 6, String::new())]);
        }
    }
    n
}

/// `4-amino-trans-stilbene` → `trans-4-aminostilbene`, `[1,1':3',1'']terphenyl` → `[1,1':3',1''-terphenyl]`。
fn stilbene_terphenyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if let Some(i) = lo.find("-trans-stilbene").filter(|&i| i > 0 && !lo[..i].contains(' ')) {
        return replace_hits(n, &t, vec![(0, 0, "trans-".into()), (i, i + 7, String::new())]);
    }
    let Some(i) = lo.find("]terphenyl") else { return n };
    let e = i + "]terphenyl".len();
    let has_pair = lo[..i].rfind('[').is_some_and(|k| lo[k..i].contains(':') && lo[k..i].ends_with("''"));
    if !has_pair {
        return n;
    }
    replace_hits(n, &t, vec![(i, i + 1, "-".into()), (e, e, "]".into())])
}

/// `N,N'-(1,6-hexylene)-bis[...]` → `N,N'-(hexane-1,6-diyl)bis[...]`。
fn located_alkylene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    for a in ["prop", "but", "pent", "hex", "hept", "oct", "dec"] {
        let w = format!("{a}ylene)");
        for (i, _) in lo.match_indices(w.as_str()) {
            let Some(open) = lo[..i].rfind('(') else { continue };
            let Some(l) = lo[open + 1..i].strip_suffix('-') else { continue };
            if l.len() < 3 || !l.bytes().all(|c| c.is_ascii_digit() || c == b',') || l.matches(',').count() != 1 {
                continue;
            }
            let e = i + w.len();
            hits.push((open + 1, e - 1, format!("{a}ane-{l}-diyl")));
            if lo[e..].starts_with("-bis") {
                hits.push((e, e + 1, String::new()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2,2';6',2''-terpyridine`, `[1,1';3',1'']terphenyl`: 環の対の区切りのセミコロン。
fn semicolon_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let hits = (1..b.len().saturating_sub(1))
        .filter(|&i| b[i] == b';' && b[i - 1] == b'\'' && b[i + 1].is_ascii_digit() && t[i + 1..].trim_start_matches(|c: char| c.is_ascii_digit()).starts_with('\''))
        .map(|i| (i, i + 1, ":".to_string()))
        .collect();
    replace_hits(n, &t, hits)
}

/// `imidazo-(2,1-b)thiazole`, `1,2,4-triazolo(3,4-b)-1,3,4-thiadiazole`: 縮合の位置を角括弧にしてハイフンを取る。
fn paren_fusion(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for i in 3..b.len() {
        if !matches!(b[i], b'(' | b'[') {
            continue;
        }
        let Some(e) = close_of(b, i) else { continue };
        // 中身は `数字,数字-文字`
        let Some((num, let_)) = lo[i + 1..e].split_once('-') else { continue };
        let ok = num.contains(',') && num.bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')) && !let_.is_empty() && let_.len() < 4 && let_.bytes().all(|c| c.is_ascii_lowercase());
        if !ok {
            continue;
        }
        let dash = b[i - 1] == b'-';
        let st = if dash { i - 1 } else { i };
        if b[st - 1] != b'o' || !b[st - 2].is_ascii_lowercase() {
            continue;
        }
        let round = b[i] == b'(';
        // 後ろのハイフン: 後の成分が番号か名前で続くとき
        // (`[1,5-d]-as-triazin` の as- は残す)
        let tail = b.get(e + 1) == Some(&b'-') && !["-as-", "-s-", "-sym-", "-v-"].iter().any(|w| lo[e + 1..].starts_with(w)) && b.get(e + 2).is_some_and(|c| c.is_ascii_lowercase() || c.is_ascii_digit());
        // `thiino[6,5-d]-1,3-thiazolin-2-one`: 部分的に飽和した複素環の名前は oline.rs などが番号ごと読む
        let ring_word: String = lo[e + 1..].trim_start_matches(|c: char| c.is_ascii_digit() || c == '-' || c == ',').chars().take_while(char::is_ascii_lowercase).collect();
        let tail = tail && !["olin", "olidin", "perhydro"].iter().any(|w| ring_word.contains(w)) || tail && ring_word.contains("quinolin");
        if !(dash || round || tail) {
            continue;
        }
        hits.push((st, e + 1 + usize::from(tail), format!("[{}]", &t[i + 1..e])));
    }
    replace_hits(n, &t, hits)
}

/// 名前の途中の立体: `aryl-(S)-pyrrolidin-2-yl-methanone` の (S) は後の環の基のもの、
/// `4-chloro-trans-2-butenyloxy` の trans は後の二重結合のもの。
fn inner_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for m in ["-(R)-", "-(S)-"] {
        let Some(i) = t.find(m).filter(|&i| i > 0 && b[i - 1] == b')' && t.matches(m).count() == 1) else { continue };
        let st = i + m.len();
        let w = lo[st..].bytes().take_while(u8::is_ascii_lowercase).count();
        let rest = &lo[st + w..];
        if w > 4 && rest.len() > 6 && rest.as_bytes()[0] == b'-' && rest.as_bytes()[1].is_ascii_digit() && rest[2..].starts_with("-yl-") {
            let e = st + w + 5;
            return replace_hits(n, &t, vec![(i + 1, i + 1, "[".into()), (e, e, "]".into())]);
        }
    }
    for (m, d) in [("-trans-", 'E'), ("-cis-", 'Z')] {
        let Some(i) = lo.find(m).filter(|_| lo.matches(m).count() == 1) else { continue };
        let st = i + m.len();
        let k = lo[st..].bytes().take_while(u8::is_ascii_digit).count();
        let w = lo[st + k..].strip_prefix('-').map_or(0, |r| r.bytes().take_while(u8::is_ascii_lowercase).count());
        if k == 0 || w == 0 {
            continue;
        }
        let word = &lo[st + k + 1..st + k + 1 + w];
        if !["propenyl", "butenyl", "pentenyl", "hexenyl", "heptenyl", "octenyl", "nonenyl", "decenyl"].iter().any(|x| word.starts_with(x)) {
            continue;
        }
        // この語の入った括弧の先頭 (なければ名前の先頭) に移す
        let mut depth = 0i32;
        let mut open = 0;
        for j in (0..i).rev() {
            match b[j] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    open = j + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                _ => {}
            }
        }
        let loc = &t[st..st + k];
        let head = &t[open..i];
        // 先頭に立体の括弧があれば、その中に足す
        let (at, add) = match head.strip_prefix('(').and_then(|x| x.split_once(")-")) {
            Some((x, _)) if x.bytes().all(|c| c.is_ascii_digit() || matches!(c, b'R' | b'S' | b',' | b'*')) => (open + 1 + x.len(), format!(",{loc}{d}")),
            _ => (open, format!("({loc}{d})-")),
        };
        return replace_hits(n, &t, vec![(at, at, add), (i + 1, st, String::new())]);
    }
    n
}

/// `4-pentyl-4'-propylbicyclohexyl`, `4'-pentylbi(cyclohexane)-4-ol`: `1,1'-bi(cyclohexyl)`。
fn bicyclohexyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for w in ["bicyclohexyl", "bicyclohexane", "bi(cyclohexane)", "bi(cyclohexyl)"] {
        for (i, _) in lo.match_indices(w) {
            let prev = i.checked_sub(1).map(|k| b[k]);
            // もう `1,1'-` が付いている
            if lo[..i].ends_with("1,1'-") || lo[..i].ends_with("1'-") {
                continue;
            }
            let e = i + w.len();
            let tail = match b.get(e) {
                None => "bi(cyclohexyl)",
                Some(b'-') if b.get(e + 1).is_some_and(u8::is_ascii_digit) => "bi(cyclohexane)",
                _ => continue,
            };
            let sep = if prev.is_some_and(|c| c != b'-' && c != b'(' && c != b'[') { "-" } else { "" };
            hits.push((i, e, format!("{sep}1,1'-{tail}")));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-4-ethylphenylacetamide`, `N'-4-fluorophenylthiourea`: N の後の番号付きの置換フェニルを括弧に入れる。
fn n_locant_phenyl(n: Normalized) -> Normalized {
    const SUBS: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "methyl", "ethyl", "methoxy", "ethoxy", "nitro", "hydroxy", "cyano"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, m) in t.match_indices("N-").chain(t.match_indices("N'-")) {
        let st = i + m.len();
        if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b' ') || !b.get(st).is_some_and(u8::is_ascii_digit) || b.get(st + 1) != Some(&b'-') {
            continue;
        }
        let rest = &lo[st + 2..];
        // (`N'-2-hydroxypropylthiourea` も)
        let base = |r: &str| ["phenyl", "ethyl", "propyl"].iter().find(|b| r.starts_with(**b)).map(|b| b.len());
        let Some((s, blen)) = SUBS.iter().find_map(|s| rest.strip_prefix(*s).and_then(base).map(|l| (*s, l)).filter(|&(s, l)| l == 6 && !rest[s.len()..].starts_with("propyl") || matches!(s, "hydroxy" | "chloro" | "methoxy"))) else { continue };
        let e = st + 2 + s.len() + blen;
        if b.get(e).is_some_and(u8::is_ascii_lowercase) && !lo[e..].starts_with("ene") {
            hits.push((st, st, "(".to_string()));
            hits.push((e, e, ")".to_string()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `4,6-di-O-carboxymethyl-alpha-D-...`: O- の後の複合のアルキルは 1 つの基 (carboxy と methyl に分けない)。
fn o_compound_alkyl(n: Normalized) -> Normalized {
    const HEADS: &[&str] = &["carboxy", "hydroxy", "methoxy", "ethoxy", "benzyloxy", "cyano", "chloro", "bromo", "fluoro", "amino", "phenyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for m in ["di-O-", "tri-O-", "tetra-O-", "penta-O-", "hexa-O-"] {
        for (i, _) in t.match_indices(m) {
            if i > 0 && b[i - 1].is_ascii_alphabetic() {
                continue;
            }
            let st = i + m.len();
            let Some(r) = HEADS.iter().find_map(|h| lo[st..].strip_prefix(h)) else { continue };
            let Some(r) = ["methyl", "ethyl", "propyl"].iter().find_map(|a| r.strip_prefix(a)) else { continue };
            if r.starts_with('-') {
                let e = lo.len() - r.len();
                hits.push((st, st, "(".to_string()));
                hits.push((e, e, ")".to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2-acetylamino-4-chlorophenoxyacetate`: 酢酸の位置は 2 だけなので、後に別の番号が続けば全部がベンゼン環のもの。
fn phenoxyacetic_ring_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let Some(i) = ["phenoxyacet", "phenylthioacet", "phenylsulfanylacet"].iter().find_map(|w| lo.find(w).map(|i| i + w.len() - 4)) else { return n };
    let st = lo[..i].rfind(' ').map_or(0, |k| k + 1);
    if !lo[st..].starts_with("2-") || !["acetic acid", "acetate", "acetamide"].iter().any(|w| lo[i..].starts_with(w)) {
        return n;
    }
    // 深さ 0 の `数字-`
    let mut locs = vec![];
    let mut depth = 0i32;
    for k in st..i {
        match b[k] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() && (k == st || b[k - 1] == b'-') && b.get(k + 1) == Some(&b'-') => locs.push(c),
            // `N-`, `3,5-` などがあれば読まない
            b',' | b'\'' if depth == 0 => return n,
            _ => {}
        }
        if depth < 0 || depth == 0 && t.as_bytes()[k] == b'N' {
            return n;
        }
    }
    let distinct = locs.iter().collect::<std::collections::BTreeSet<_>>().len() == locs.len();
    if depth != 0 || locs.len() < 2 || !distinct || !locs.iter().all(|c| (b'2'..=b'6').contains(c)) {
        return n;
    }
    replace_hits(n, &t, vec![(st, st, "(".into()), (i, i, ")".into())])
}

/// 名前全体の形で決まるもの: `trifluoromethylperoxycyclohexane`, `cis-divinylthiirane`, `bis(4-bromophenyl)aniline`。
fn whole_name_forms(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `isopropyl(pyridin-2-yl)ketone` → `isopropyl (pyridin-2-yl) ketone`
    if let Some(h) = lo.strip_suffix(")ketone") {
        let mut depth = 0i32;
        let open = (0..=h.len()).rev().find(|&i| {
            match lo.as_bytes()[i] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => depth -= 1,
                _ => {}
            }
            depth == 0
        });
        if let Some(o) = open.filter(|&o| o > 0 && !lo.contains(' ') && lo[o..].ends_with("yl)ketone") && lo[..o].trim_end_matches(')').ends_with("yl")) {
            return replace_hits(n, &t, vec![(o, o, " ".into()), (h.len() + 1, h.len() + 1, " ".into())]);
        }
    }
    // `phenyl (quinoxalin-6-yl)methanone`: 2 つの基のあいだの空白
    if let Some((a, r)) = lo.split_once(' ') {
        if (a.ends_with("yl") || a.ends_with("yl)")) && r.starts_with('(') && !r.contains(' ') && close_of(r.as_bytes(), 0).is_some_and(|e| r[..e].ends_with("yl") && &r[e + 1..] == "methanone") {
            return replace_hits(n, &t, vec![(a.len(), a.len() + 1, String::new())]);
        }
    }
    // `…ethanol-HCl salt`, `…ethanol-HCl`
    if let Some(h) = lo.strip_suffix("-hcl salt").or_else(|| lo.strip_suffix("-hcl")).filter(|h| h.ends_with(|c: char| c.is_ascii_lowercase())) {
        return replace_hits(n, &t, vec![(h.len(), t.len(), " hydrochloride".into())]);
    }
    // `perfluoro(1-ethyl-1-phenylindan)`, `methyl perfluoro(2,5-dimethyl-3-oxahexanoate)`: 括弧は名前の全体
    if let Some(k) = lo.find("perfluoro(").filter(|&k| k == 0 || lo.as_bytes()[k - 1] == b' ') {
        let o = k + "perfluoro".len();
        if let Some(e) = close_of(lo.as_bytes(), o).filter(|&e| !lo[o..e].contains(' ') && (e + 1 == lo.len() || lo.as_bytes()[e + 1] == b' ')) {
            let sep = if lo.as_bytes()[o + 1].is_ascii_digit() { "-" } else { "" };
            return replace_hits(n, &t, vec![(o, o + 1, sep.into()), (e, e + 1, String::new())]);
        }
    }
    // `1,1-di-fluoro`, `di-methylamino`: 倍数と基のあいだのハイフン
    let di: Vec<(usize, usize, String)> = ["di-", "tri-"]
        .iter()
        .flat_map(|w| lo.match_indices(w).map(move |(i, w)| (i, i + w.len())))
        .filter(|&(i, e)| (i == 0 || matches!(lo.as_bytes()[i - 1], b'-' | b')' | b'(' | b'[')) && ["fluoro", "chloro", "bromo", "iodo", "methyl", "methoxy", "phenyl"].iter().any(|g| lo[e..].starts_with(g)))
        .map(|(_, e)| (e - 1, e, String::new()))
        .collect();
    if !di.is_empty() {
        return replace_hits(n, &t, di);
    }
    if let Some(r) = lo.strip_prefix("trifluoromethyl") {
        if ["peroxy", "sulfanyl", "sulfinyl", "sulfonyl", "thio"].iter().any(|w| r.starts_with(w)) {
            return replace_hits(n, &t, vec![(0, 0, "(".into()), (15, 15, ")".into())]);
        }
    }
    if let Some(r) = lo.strip_prefix("cis-di").or_else(|| lo.strip_prefix("trans-di")) {
        if ["oxirane", "thiirane", "aziridine"].iter().any(|w| r.strip_suffix(w).is_some_and(|x| x.ends_with("yl") && x.bytes().all(|c| c.is_ascii_lowercase()))) {
            let at = lo.len() - r.len() - 2;
            return replace_hits(n, &t, vec![(at, at, "2,3-".into())]);
        }
    }
    // `(phenylamino)methylenediphosphonic acid`: メチレンの炭素の置換基
    for w in ["methylenediphosphonic acid", "methylenebisphosphonic acid"] {
        if let Some(h) = lo.strip_suffix(w).filter(|h| h.ends_with("amino") || h.ends_with("amino)")) {
            return replace_hits(n, &t, vec![(0, 0, "[".into()), (h.len() + 9, lo.len(), "]bis(phosphonic acid)".into())]);
        }
    }
    // `bis(4-methoxybenzyl)-3-hydroxycyclobutane-1,1-dicarboxylate`: ジエステル
    if lo.starts_with("bis(") && lo.ends_with("dicarboxylate") && !lo.contains(' ') {
        if let Some(e) = close_of(lo.as_bytes(), 3).filter(|&e| lo[..e].ends_with("yl") && lo[e + 1..].starts_with('-') && lo.as_bytes().get(e + 2).is_some_and(u8::is_ascii_digit)) {
            return replace_hits(n, &t, vec![(e + 1, e + 2, " ".into())]);
        }
    }
    // `cyclopropylmethyl-[2-(aryl)ethyl]-amine`, `diethylaminophosphine`
    if lo.ends_with(")-amine") || lo.ends_with("]-amine") {
        let cut = (1..lo.len()).find(|&i| lo.as_bytes()[i] == b'-' && lo.as_bytes()[i - 1].is_ascii_lowercase());
        if let Some(c) = cut.filter(|&c| !lo[..c].contains(['(', '[', '{', ' ']) && is_compound_alkyl(&lo[..c]) && !lo[..c].ends_with("benzylmethyl") && !lo[..c].starts_with("di")) {
            return replace_hits(n, &t, vec![(0, 0, "(".into()), (c, c, ")".into())]);
        }
    }
    for a in ["dimethylamino", "diethylamino", "dipropylamino", "diisopropylamino", "dibutylamino"] {
        if lo.strip_prefix(a).is_some_and(|r| ["phosphine", "phosphane", "phosphanium", "phosphonium"].iter().any(|p| r == *p || r.strip_prefix(p).is_some_and(|x| x.starts_with(' ')))) {
            return replace_hits(n, &t, vec![(0, 0, "(".into()), (a.len(), a.len(), ")".into())]);
        }
    }
    // `bis(benzylidene)ethane-1,2-diamine`, `bis[1-(2-pyridyl)ethylidene]propanedihydrazide`: イリデンは窒素に付く
    if lo.starts_with("bis(") || lo.starts_with("bis[") {
        if let Some(e) = close_of(lo.as_bytes(), 3).filter(|&e| lo[..e].ends_with("ylidene") && !lo[e..].contains(' ')) {
            // (ヒドラジドは両端の炭素の番号で N' を区別する)
            let chain = [("ethane", "N'1,N'2-"), ("propane", "N'1,N'3-"), ("butane", "N'1,N'4-"), ("pentane", "N'1,N'5-"), ("hexane", "N'1,N'6-")];
            let to = if let Some((_, x)) = chain.iter().find(|(c, _)| lo[e + 1..].strip_suffix("dihydrazide") == Some(*c)) {
                x
            } else if lo[e..].ends_with("diamine") {
                "N,N'-"
            } else {
                ""
            };
            if !to.is_empty() {
                return replace_hits(n, &t, vec![(0, 0, to.into())]);
            }
        }
    }
    // トリアリールアミン
    let aryl2 = lo == "diphenylaniline" || lo.starts_with("bis(") && close_of(lo.as_bytes(), 3).is_some_and(|e| &lo[e + 1..] == "aniline" && lo[..e].ends_with("yl") && (lo[..e].ends_with("phenyl") || lo[..e].ends_with("-4-yl")));
    if aryl2 {
        return replace_hits(n, &t, vec![(0, 0, "N,N-".into())]);
    }
    n
}

/// `thieno[3,2-e]bis([1,2,4]triazolo)[4,3-a:4',3'-c]pyrimidine`: 倍数の付いた縮合接頭語の括弧を外す。
fn bis_fusion_prefix(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    for (i, m) in lo.match_indices("bis([") {
        let open = i + m.len() - 2;
        let Some(e) = close_of(lo.as_bytes(), open) else { continue };
        if lo[..e].ends_with("zolo") && lo[e + 1..].starts_with('[') {
            hits.push((open, open + 1, String::new()));
            hits.push((e, e + 1, String::new()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `…furan-3-yl-N-[(1S,2R)-…]carbamate`: 番号の付いた環の yl と N- のあいだのハイフンはエステルの切れ目。
fn ring_yl_carbamate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains([' ', ';']) || !lo.ends_with("carbamate") {
        return n;
    }
    let b = lo.as_bytes();
    let mut depth = 0i32;
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && t[i..].starts_with("-N-") && lo[..i].ends_with("-yl") => {
                return replace_hits(n, &t, vec![(i, i + 1, " ".into())]);
            }
            _ => {}
        }
    }
    n
}

/// `4-p-chlorophenyl`, `N-p-carboxyphenyl`, `5-m-methoxyphenyl`: 番号の後の o-/m-/p- は置換フェニルの中の位置。
fn para_phenyl(n: Normalized) -> Normalized {
    const SUBS: &[&str] = &["fluoro", "chloro", "bromo", "iodo", "methyl", "ethyl", "methoxy", "ethoxy", "nitro", "hydroxy", "cyano", "amino", "carboxy", "dimethylamino", "trifluoromethyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (m, d) in [("-o-", '2'), ("-m-", '3'), ("-p-", '4')] {
        for (i, _) in lo.match_indices(m) {
            if i == 0 || !(b[i - 1].is_ascii_digit() || t.as_bytes()[i - 1] == b'N') || t.as_bytes()[i + 1].is_ascii_uppercase() {
                continue;
            }
            let st = i + 1;
            let rest = &lo[st + 2..];
            let Some(s) = SUBS.iter().filter(|s| rest.strip_prefix(**s).is_some_and(|r| r.starts_with("phenyl"))).max_by_key(|s| s.len()) else { continue };
            let e = st + 2 + s.len() + 6;
            if lo[e..].starts_with("ene") || lo[e..].starts_with("idene") {
                continue;
            }
            hits.push((st, st + 2, format!("({d}-")));
            hits.push((e, e, ")".to_string()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `1-morpholinylisoquinoline`, `6-morpholinylpurine`, `2,4-dimorpholinylpyrimidine`: 1 位 (O) や 5 位以上はモルホリンの
/// yl の番号になれないので、番号は母体のもので、モルホリンは N (4 位) で付く。2, 3, 4 はどちらにも読めるので触らない。
fn located_morpholinyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, w) in lo.match_indices("morpholinyl") {
        let e = i + w.len();
        if !b.get(e).is_some_and(|c| c.is_ascii_lowercase() || *c == b'-') || lo[e..].starts_with("idene") || lo[e..].starts_with("ene") {
            continue;
        }
        let single = i >= 2 && b[i - 1] == b'-' && matches!(b[i - 2], b'1' | b'5'..=b'9') && (i == 2 || !(b[i - 3].is_ascii_digit() || b[i - 3] == b','));
        let double = lo[..i].ends_with("di") && i >= 6 && b[i - 3] == b'-' && b[i - 4].is_ascii_digit() && b[i - 5] == b',';
        if single || double {
            hits.push((i, e, "(morpholin-4-yl)".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `1-tert-butyl 3-ethyl …-1,3-dicarboxylate hydrochloride`, `1-tert-butyl 3-ethyl 2-phenylmalonate`:
/// 番号付きのエステルの語が 2 つ並ぶ名前の、後ろの塩の語と二酸の慣用名。
fn located_ester_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 深さ 0 の空白で切る
    let mut depth = 0i32;
    let mut cuts = vec![];
    for (i, c) in lo.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => cuts.push(i),
            _ => {}
        }
    }
    if cuts.len() < 2 || lo.contains(';') {
        return n;
    }
    let located = |w: &str| w.as_bytes().first().is_some_and(u8::is_ascii_digit) && w.as_bytes().get(1) == Some(&b'-') && (w.ends_with("yl") || w.ends_with(')') || w.ends_with(']'));
    if !located(&lo[..cuts[0]]) || !located(&lo[cuts[0] + 1..cuts[1]]) {
        return n;
    }
    let mut hits = vec![];
    let acid_end = cuts.get(2).copied().unwrap_or(lo.len());
    let acid = &lo[cuts[1] + 1..acid_end];
    if let Some(&c) = cuts.get(2).filter(|&&c| cuts.len() == 3 && matches!(&lo[c + 1..], "hydrochloride" | "dihydrochloride" | "hydrobromide") && acid.ends_with("ate")) {
        hits.push((c, c + 1, ";".to_string()));
    }
    for (w, to) in [("malonate", "propanedioate"), ("succinate", "butanedioate"), ("glutarate", "pentanedioate"), ("adipate", "hexanedioate"), ("pimelate", "heptanedioate"), ("suberate", "octanedioate"), ("azelate", "nonanedioate"),
        ("terephthalate", "benzene-1,4-dicarboxylate"), ("isophthalate", "benzene-1,3-dicarboxylate"), ("phthalate", "benzene-1,2-dicarboxylate")] {
        // (置換基のない酸は `locant_esters_of_trivial_diacid` が読む)
        if acid.ends_with(w) {
            if acid.len() > w.len() {
                hits.push((acid_end - w.len(), acid_end, to.to_string()));
            }
            break;
        }
    }
    // `1-benzyl 4-methyl N-acetyl-L-aspartate`: 1 と末端の番号は系統名の炭素の番号と同じ
    for (w, to) in [("aspartate", "2-aminobutanedioate"), ("glutamate", "2-aminopentanedioate")] {
        let Some(h) = acid.strip_suffix(w) else { continue };
        // (番号のない基が直接付く `isoleucylvalylglutamate` はペプチド)
        let own = h.trim_end_matches(|c: char| c.is_ascii_lowercase());
        let word = &h[own.len()..];
        let tail_ok = h.is_empty() || matches!(h, "l-" | "d-" | "dl-") || h.starts_with("n-") || h.starts_with("n,n-");
        if !tail_ok || !word.is_empty() && own.ends_with([')', ']']) {
            continue;
        }
        let st = [("l-", "(2S)-"), ("d-", "(2R)-"), ("dl-", "")].iter().rev().find(|(c, _)| h.strip_suffix(c).is_some_and(|x| x.is_empty() || x.ends_with('-')));
        let at = acid_end - w.len() - st.map_or(0, |x| x.0.len());
        hits.push((at, acid_end, to.to_string()));
        if let Some((_, c)) = st.filter(|x| !x.1.is_empty()) {
            hits.push((cuts[1] + 1, cuts[1] + 1, c.to_string()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-cyclohexyl 3-phenylbenzamide`, `N-BOC 4-fluoropiperidine`: N の置換基の後の空白はハイフンの書き違い。
fn spaced_n_prefix(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some((a, rest)) = t.split_once(' ') else { return n };
    let la = a.to_ascii_lowercase();
    let simple = a.starts_with("N-") && (la.ends_with("yl") || la.ends_with("yl)") || la == "n-boc") && !a.contains(',') && a.matches("N-").count() == 1;
    let one_word = !rest.contains(' ') && rest.as_bytes().first().is_some_and(u8::is_ascii_digit) && !rest.contains("N-");
    let lr = rest.to_ascii_lowercase();
    if !simple || !one_word || !(lr.ends_with("amide") || lr.ends_with("idine") || lr.ends_with("azine")) {
        return n;
    }
    replace_hits(n, &t, vec![(a.len(), a.len() + 1, "-".into())])
}

/// `1-(Boc-amino-acetyl)pyrrolidine`, `1-Boc-amino-3-…`: Boc は後の amino の窒素に付く (`(Boc-amino)acetyl`)。
fn boc_amino(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for w in ["boc-amino-", "fmoc-amino-", "cbz-amino-"] {
        for (i, _) in lo.match_indices(w) {
            if i > 0 && !matches!(b[i - 1], b'(' | b'[' | b'{' | b' ') && !(b[i - 1] == b'-' && i >= 2 && b[i - 2].is_ascii_digit()) {
                continue;
            }
            let e = i + w.len();
            hits.push((i, i, "(".to_string()));
            // 番号が続けばハイフンは残す
            let keep = b.get(e).is_some_and(|c| !c.is_ascii_lowercase());
            hits.push((e - 1, e, if keep { ")-".to_string() } else { ")".to_string() }));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2-(N-benzoyl-1-naphthylamino)benzoic acid`, `2-(N-methyl-2-pyridinylamino)ethanol`: N- の基と番号付きの環の yl は
/// どちらも amino の窒素に付く (`(benzoyl)(1-naphthyl)amino`)。
fn n_acyl_ring_ylamino(n: Normalized) -> Normalized {
    const SUBS: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "benzyl", "acetyl", "benzoyl", "formyl", "tosyl", "mesyl", "allyl", "phenyl"];
    const RINGS: &[&str] = &["naphthyl", "naphthalenyl", "pyridinyl", "pyridyl", "quinolinyl", "quinolyl", "thienyl", "furyl", "thiazolyl", "pyrimidinyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, _) in t.match_indices("(N-") {
        let Some(e) = close_of(b, i) else { continue };
        let Some(body) = lo[i + 3..e].strip_suffix("amino") else { continue };
        let Some((x, ring)) = body.split_once('-') else { continue };
        let Some((d, yl)) = ring.split_once('-') else { continue };
        if SUBS.contains(&x) && d.len() == 1 && d.as_bytes()[0].is_ascii_digit() && RINGS.contains(&yl) {
            hits.push((i + 1, e, format!("({x})({d}-{yl})amino")));
        }
    }
    replace_hits(n, &t, hits)
}

/// `[(3-aminobenzyl)-hydroxy-phosphinoylmethyl]`, `[benzyl(hydroxy)phosphorylmethyl]`: 2 つの基はリンに付く
/// (`[[benzyl(hydroxy)phosphoryl]methyl]`)。メチルの炭素に付けると P の結合が余る。
fn phosphorylmethyl_sides(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for w in ["-hydroxy-phosphinoylmethyl", "-hydroxy-phosphorylmethyl", "(hydroxy)phosphinoylmethyl", "(hydroxy)phosphorylmethyl"] {
        for (i, _) in lo.match_indices(w) {
            let e = i + w.len();
            if !b.get(e).is_some_and(|c| matches!(c, b')' | b']' | b'}')) {
                continue;
            }
            // この括弧の先頭
            let mut depth = 0i32;
            let Some(open) = (0..i).rev().find(|&k| {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' => depth -= 1,
                    _ => {}
                }
                depth < 0
            }) else {
                continue;
            };
            let x = &t[open + 1..i];
            let whole = x.starts_with(['(', '[', '{']) && close_of(x.as_bytes(), 0) == Some(x.len() - 1);
            if x.is_empty() || !whole && (x.contains(['(', '[', '{', ',']) || !lo[open + 1..i].ends_with("yl")) {
                continue;
            }
            let inner = if whole { x.to_string() } else { format!("({x})") };
            hits.push((open + 1, e, format!("[{inner}(hydroxy)phosphoryl]methyl")));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `…carboxylic acid, ethyl ester hydrochloride`, `Trisulfide, bis(phenylmethyl)`, `2-phenyl-(4H)-oxazol-5-one`:
/// 余分なコンマや括弧のある書き方。
fn comma_forms(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for w in ["trisulfide, ", "tetrasulfide, "] {
        if let Some(r) = lo.strip_prefix(w).filter(|r| (r.starts_with("di") || r.starts_with("bis(") || r.starts_with("bis[")) && (r.ends_with("yl") || r.ends_with([')', ']'])) && !r.contains(' ')) {
            let at = lo.len() - r.len();
            return replace_hits(n, &t, vec![(0, at, String::new()), (t.len(), t.len(), format!(" {}", w.trim_end_matches(", ")))]);
        }
    }
    let mut hits = vec![];
    if let Some(i) = lo.find("ic acid, ").map(|i| i + 7) {
        let tail = &lo[i + 2..];
        if ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "tert-butyl", "benzyl"].iter().any(|a| tail.strip_prefix(a).is_some_and(|x| matches!(x, " ester hydrochloride" | " ester hydrobromide" | " ester dihydrochloride"))) {
            hits.push((i, i + 1, String::new()));
        }
    }
    // `-(4H)-oxazol`: 指示水素の括弧。前が接頭語、後ろが環の名前
    for (i, _) in lo.match_indices("-(") {
        let ok = i > 0 && b[i - 1].is_ascii_lowercase() | matches!(b[i - 1], b')' | b']') && b.get(i + 2).is_some_and(u8::is_ascii_digit) && lo[i + 3..].starts_with("h)-") && b.get(i + 6).is_some_and(u8::is_ascii_lowercase);
        if ok {
            hits.push((i + 1, i + 5, format!("{}H", b[i + 2] as char)));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-[N-(2-pyridylmethyl)thiocarbamoyl]benzamide`: N- の付いた括弧の後の thiocarbamoyl は thio + carbamoyl ではなく
/// チオカルバモイル (`carbamothioyl`)。
fn n_thiocarbamoyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, w) in lo.match_indices("thiocarbamoyl") {
        if i == 0 || !matches!(b[i - 1], b')' | b']' | b'}') {
            continue;
        }
        let mut depth = 0i32;
        let open = (0..i).rev().find(|&k| {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => depth -= 1,
                _ => {}
            }
            depth == 0
        });
        if open.is_some_and(|o| t[..o].ends_with("N-") || t[..o].ends_with("N,N-di") || t[..o].ends_with("N,N-bis")) {
            hits.push((i, i + w.len(), "carbamothioyl".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `2-(3,6-dioxaoctyloxy)phenol`, `3,6-dioxaoctan-1-yloxybenzene`: 骨格置換の鎖の基に続けて oxy, thio, amino などを書いた形
/// → `((3,6-dioxaoctyl)oxy)`。番号は鎖のもので、外側の母体の位置ではない。
fn oxa_chain_link(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "eicos"];
    const MULTS: &[&str] = &["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for link in ["oxy", "thio", "sulfanyl", "amino", "carbonyl", "sulfonyl"] {
        for (k, _) in lo.match_indices(&format!("yl{link}")) {
            let e = k + 2;
            // 環や鎖の名前の部分 (`3,6-dioxaoct` か `3,6-dioxaoctan-1-`)
            let w = &lo[..k];
            let w = w.strip_suffix('-').and_then(|x| x.trim_end_matches(|c: char| c.is_ascii_digit()).strip_suffix("an-")).unwrap_or(w);
            let st = w.trim_end_matches(|c: char| c.is_ascii_lowercase()).len();
            let word = &w[st..];
            let Some(locs) = lo[..st].strip_suffix('-') else { continue };
            let from = locs.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len();
            if from == locs.len() || from > 0 && !matches!(b[from - 1], b'(' | b'[' | b'-' | b' ') {
                continue;
            }
            let count = locs[from..].split(',').count();
            let (m, r) = MULTS.iter().enumerate().find_map(|(i, x)| Some((i + 2, word.strip_prefix(x)?)).filter(|y| ["oxa", "thia", "aza"].iter().any(|a| y.1.starts_with(a)))).unwrap_or((1, word));
            let Some(stem) = ["oxa", "thia", "aza"].iter().find_map(|a| r.strip_prefix(a)) else { continue };
            if m == count && (STEMS.contains(&stem) || stem.ends_with("cos") || stem.ends_with("cont")) {
                hits.push((from, from, "((".to_string()));
                hits.push((e, e, ")".to_string()));
                hits.push((e + link.len(), e + link.len(), ")".to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `pyrrolidine-1,2-dicarboxylic acid 1-tert-butyl ester hydrochloride` → `1-[(tert-butyl)oxycarbonyl]pyrrolidine-2-carboxylic
/// acid hydrochloride`、`… 1-benzyl ester 2-methyl ester hydrochloride` → `1-benzyl 2-methyl pyrrolidine-1,2-dicarboxylate hydrochloride`。
fn located_acid_ester_salt(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("-dicarboxylic acid ") else { return n };
    let Some(salt) = ["hydrochloride", "dihydrochloride", "hydrobromide", "trifluoroacetate"].iter().find(|w| lo.ends_with(&format!(" ester {w}"))) else { return n };
    let num = |x: &str| x.len() == 1 && x.as_bytes()[0].is_ascii_digit();
    // 母体と番号 (`…pyrrolidine-1,2`)
    let Some((core, locs)) = t[..k].rsplit_once('-') else { return n };
    let Some((i, j)) = locs.split_once(',').filter(|(i, j)| num(i) && num(j) && i != j) else { return n };
    if core.contains(' ') || !core.ends_with(|c: char| c.is_ascii_lowercase() || c == ']') {
        return n;
    }
    let body = &t[k + "-dicarboxylic acid ".len()..t.len() - salt.len() - 1];
    // エステルの語 `1-tert-butyl ester`
    let mut groups = vec![];
    for w in body.split(" ester").filter(|w| !w.is_empty()) {
        let Some((l, g)) = w.trim_start().split_once('-').filter(|(l, g)| (l == &i || l == &j) && !g.contains(' ') && g.to_ascii_lowercase().trim_end_matches(')').ends_with("yl")) else { return n };
        groups.push((l, g));
    }
    let to = match groups.as_slice() {
        [(l, g)] => {
            let other = if l == &i { j } else { i };
            // 立体の前置き (`(S)-`) は先頭に残す
            let at = if core.starts_with('(') { close_of(core.as_bytes(), 0).filter(|&e| core[1..e].bytes().all(|c| matches!(c, b'R' | b'S' | b'E' | b'Z' | b',') || c.is_ascii_digit()) && core.as_bytes().get(e + 1) == Some(&b'-')).map_or(0, |e| e + 2) } else { 0 };
            let sep = if core.as_bytes().get(at).is_some_and(|c| c.is_ascii_digit() || *c == b'(') { "-" } else { "" };
            format!("{}{l}-[({g})oxycarbonyl]{sep}{}-{other}-carboxylic acid {salt}", &core[..at], &core[at..])
        }
        [(a, g), (b, h)] if a != b => format!("{a}-{g} {b}-{h} {core}-{locs}-dicarboxylate {salt}"),
        _ => return n,
    };
    replace_hits(n, &t, vec![(0, t.len(), to)])
}

/// `1-benzo-furan`, `iso-quinoline`, `bi-phenyl`: 1 つの環の名前の中のハイフン。
/// `3,5-bistrifluoromethylphenyl` → `bis(trifluoromethyl)`。`5-2-thienyl-`, `2-4-pyridyl-1,3-thiazole` → `5-(2-thienyl)-`。
fn split_ring_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (w, cut) in [("benzo-furan", 5), ("benzo-thiophen", 5), ("iso-quinolin", 3), ("iso-indol", 3), ("bi-phenyl", 2), ("tri-phenylen", 3)] {
        for (i, _) in lo.match_indices(w) {
            if i == 0 || !b[i - 1].is_ascii_alphabetic() {
                hits.push((i + cut, i + cut + 1, String::new()));
            }
        }
    }
    for (i, w) in lo.match_indices("bistrifluoromethyl") {
        if i > 0 && b[i - 1] == b'-' {
            hits.push((i + 3, i + 3, "(".to_string()));
            hits.push((i + w.len(), i + w.len(), ")".to_string()));
        }
    }
    // `cyclohexyltrifluoromethylsilane`: フルオロメチルが 3 つではなくトリフルオロメチル
    if let Some(h) = lo.strip_suffix("trifluoromethylsilane").filter(|h| h.ends_with("yl") && !h.contains(' ')) {
        hits.push((h.len(), h.len(), "(".to_string()));
        hits.push((h.len() + 15, h.len() + 15, ")".to_string()));
    }
    // `bis(fluorosulphonyl)imide`
    if let Some(h) = lo.strip_suffix("sulphonyl)imide") {
        hits.push((h.len() + 3, h.len() + 5, "f".to_string()));
    }
    for w in ["pyridyl", "thienyl", "furyl", "naphthyl"] {
        for (i, _) in lo.match_indices(w) {
            // `5-2-thienyl`: 前が `数字-数字-` で、その前に番号の続きがない
            let e = i + w.len();
            let two = i >= 4 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() && b[i - 3] == b'-' && b[i - 4].is_ascii_digit();
            let start = i < 5 || matches!(b[i - 5], b'(' | b'[' | b'-' | b' ');
            if two && start && b.get(e).is_none_or(|&c| c == b'-' || c.is_ascii_lowercase()) && !lo[e..].starts_with("idene") {
                hits.push((i - 2, i - 2, "(".to_string()));
                hits.push((e, e, ")".to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 記号の書き方だけの違い:
/// - `3-amino-2, 2-dimethyl`, `1, 3-thiazole`: 番号の並びの中の空白
/// - `…quinolin-2-on`: 独語の語尾
/// - `spiro{indole-3,4'-pyran}`: スピロの記述子の括弧
/// - `[…]-methylaminocarbonyl`: N-メチルカルバモイル (`[…]-methylcarbamoyl`)
/// - `(para-chlorophenyl)` → `(p-chlorophenyl)`
/// - `3(S)-3-acetamido…`: 先頭の立体記述子 (`(3S)-`)
/// - `…thiadiazol-2-yl cyclopropyl amine` → `(…)(cyclopropyl)amine`
fn loose_marks(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for (i, _) in lo.match_indices(", ") {
        let digit = |k: usize| b.get(k).is_some_and(u8::is_ascii_digit);
        // (前が番号の並び `-2, 2-`, `(1, 3-`: 語の終わりの数字ではない)
        let from = lo[..i].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',').len();
        if i > 0 && from < i && digit(i + 2) && (from == 0 || matches!(b[from - 1], b'-' | b'(' | b'[' | b' ')) {
            let e = i + 2 + lo[i + 2..].bytes().take_while(|c| c.is_ascii_digit() || matches!(c, b',' | b' ')).count();
            if b.get(e) == Some(&b'-') {
                hits.push((i + 1, i + 2, String::new()));
            }
        }
    }
    if let Some(h) = lo.strip_suffix("-on").filter(|h| h.len() > 3 && h.ends_with(|c: char| c.is_ascii_digit())) {
        let stem = h.trim_end_matches(|c: char| c.is_ascii_digit()).trim_end_matches('-');
        if stem.ends_with("in") || stem.ends_with("an") || stem.ends_with("ol") || stem.ends_with("en") {
            hits.push((lo.len(), lo.len(), "e".to_string()));
        }
    }
    for (i, _) in lo.match_indices("spiro{") {
        if let Some(e) = close_of(b, i + 5) {
            hits.push((i + 5, i + 6, "[".to_string()));
            hits.push((e, e + 1, "]".to_string()));
        }
    }
    for w in ["methyl", "ethyl"] {
        let pat = format!("-{w}aminocarbonyl");
        for (i, _) in lo.match_indices(&pat) {
            if i > 0 && matches!(b[i - 1], b')' | b']' | b'}') {
                hits.push((i + 1 + w.len(), i + pat.len(), "carbamoyl".to_string()));
            }
        }
    }
    for (w, c) in [("para-", "p"), ("meta-", "m"), ("ortho-", "o")] {
        for (i, _) in lo.match_indices(w) {
            let word = lo[i + w.len()..].split(|c: char| !c.is_ascii_lowercase()).next().unwrap_or("");
            if (i == 0 || !b[i - 1].is_ascii_alphabetic()) && word.find("phenyl").is_some_and(|k| k > 0) {
                hits.push((i, i + w.len() - 1, c.to_string()));
            }
        }
    }
    let num = lo.bytes().take_while(u8::is_ascii_digit).count();
    if num > 0 && num < 3 && (lo[num..].starts_with("(s)-") || lo[num..].starts_with("(r)-")) {
        let r = &lo[num + 4..];
        // (`2(R)-amino…` の番号は置換基のもの。ここは別の番号や N- が続くときだけ)
        let same = r.starts_with("n-") || r.starts_with(|c: char| c.is_ascii_digit()) && r.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',').starts_with('-');
        // (`15(R)-15-methyl Prostaglandin D2` は prostaglandin.rs が読む)
        if same && !r.contains("prostagl") && !r.contains(" pg") && !lo[num + 4..].contains("(s)-") && !lo[num + 4..].contains("(r)-") {
            hits.push((0, num + 1, format!("({}", &lo[..num])));
        }
    }
    if let Some(h) = lo.strip_suffix(" amine") {
        if let Some((a, g)) = h.split_once(' ').filter(|(a, g)| (a.ends_with("-yl") || a.ends_with("yl)")) && !a.contains("-n-") && g.ends_with("yl") && g.bytes().all(|c| c.is_ascii_lowercase())) {
            if a.starts_with(|c: char| c.is_ascii_digit()) && g.len() < 13 {
                hits.push((0, 0, "(".to_string()));
                hits.push((a.len(), a.len() + 1, ")(".to_string()));
                hits.push((h.len(), h.len() + 1, ")".to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 語の並びと立体の前置きの書き方だけの違い:
/// - `(2R,3R) 3-iodo…`, `[2R]-…`, `3S,4S-4-methyl…` → `(2R,3R)-…`
/// - `… Acid, 2-pentyl Ester`: 種類の語の大文字
/// - `…acid ethyl-ester`, `ethyl ester of …acid` → `…acid ethyl ester`
/// - `…carboxylic acid nitrile` → `…carbonitrile`
/// - `… x HCl`, `… (hydrochloride)` → `… hydrochloride`
fn loose_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // 立体記述子だけの並び (`2R,3aS`, `E`)
    let stereo = |x: &str| !x.is_empty() && x.split(',').all(|i| matches!(i.trim_start_matches(|c: char| c.is_ascii_digit()).trim_start_matches(|c: char| matches!(c, 'a'..='d')).trim_start_matches('\''), "R" | "S" | "E" | "Z") && (i.len() == 1 || i.as_bytes()[0].is_ascii_digit()));
    if matches!(b.first(), Some(b'(' | b'[')) {
        if let Some(e) = close_of(b, 0).filter(|&e| stereo(&t[1..e])) {
            let sq = b[0] == b'[';
            let space = b.get(e + 1) == Some(&b' ') && t[1..e].contains(|c: char| c.is_ascii_digit()) && b.get(e + 2).is_some_and(|c| c.is_ascii_alphanumeric() || matches!(c, b'(' | b'['));
            if space || sq && b.get(e + 1) == Some(&b'-') {
                return loose_words(replace_hits(n, &t, vec![(0, 1, "(".into()), (e, e + 2, ")-".into())]));
            }
        }
    }
    let run = t.find('-').unwrap_or(0);
    if run > 2 && stereo(&t[..run]) && b[0].is_ascii_digit() && b.get(run + 1).is_some_and(u8::is_ascii_digit) {
        return loose_words(replace_hits(n, &t, vec![(0, 0, "(".into()), (run, run, ")".into())]));
    }
    for (w, to) in [(" Acid", " acid"), (" Ester", " ester"), (" Salt", " salt")] {
        if let Some((i, _)) = t.match_indices(w).find(|(i, _)| b.get(i + w.len()).is_none_or(|c| matches!(c, b' ' | b',' | b';'))) {
            return loose_words(replace_hits(n, &t, vec![(i, i + w.len(), to.into())]));
        }
    }
    let lo = t.to_ascii_lowercase();
    if let Some(h) = lo.strip_suffix("-ester").filter(|h| h.ends_with("yl") && h.contains("acid ")) {
        return replace_hits(n, &t, vec![(h.len(), h.len() + 1, " ".into())]);
    }
    if let Some(i) = lo.find(" ester of ").filter(|&i| !lo[..i].contains(' ') && lo[..i].ends_with("yl") && lo.ends_with(" acid") && lo[i + 10..].matches(' ').count() == 1) {
        return replace_hits(n, &t, vec![(0, t.len(), format!("{} {} ester", &t[i + 10..], &t[..i]))]);
    }
    if let Some(h) = lo.strip_suffix("carboxylic acid nitrile") {
        return replace_hits(n, &t, vec![(h.len(), t.len(), "carbonitrile".into())]);
    }
    for (w, to) in [(" x hcl", " hydrochloride"), (" x 2hcl", " dihydrochloride"), (" x 2 hcl", " dihydrochloride"), (" (hydrochloride)", " hydrochloride"), (" (dihydrochloride)", " dihydrochloride")] {
        if let Some(h) = lo.strip_suffix(w) {
            return replace_hits(n, &t, vec![(h.len(), t.len(), to.into())]);
        }
    }
    n
}
