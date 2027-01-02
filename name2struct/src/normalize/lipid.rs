//! 脂質の略記 (LIPID MAPS の脂肪酸・グリセロ脂質・スフィンゴ脂質・カルジオリピン)。

use super::*;

/// LIPID MAPS 風の `9Z-octadecenoyl`, `11Z,14Z-eicosadienoyl`, `5Z,8Z,11Z,14Z-eicosatetraenoic acid`
/// → `((9Z)-octadec-9-enoyl)`, `((11Z,14Z)-eicosa-11,14-dienoyl)`
pub(super) fn lipid_ez_acyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'\'') {
            i += 1;
            continue;
        }
        // 位置と E/Z の並び
        let mut j = i;
        let mut locs: Vec<&str> = Vec::new();
        let mut ok = false;
        loop {
            let s0 = j;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j == s0 || j >= b.len() || !matches!(b[j], b'E' | b'Z') {
                break;
            }
            locs.push(&t[s0..j]);
            j += 1;
            if j < b.len() && b[j] == b',' {
                j += 1;
                continue;
            }
            ok = j < b.len() && b[j] == b'-';
            break;
        }
        if !ok {
            i += 1;
            continue;
        }
        let ws = j + 1;
        let we = t[ws..].find(|c: char| !c.is_ascii_alphabetic()).map_or(t.len(), |x| x + ws);
        let w = &t[ws..we];
        let lw = w.to_ascii_lowercase();
        let mult = ["", "", "di", "tri", "tetra", "penta", "hexa"].get(locs.len()).copied();
        let Some(mult) = mult else {
            i += 1;
            continue;
        };
        // 不飽和の語の位置: `dec` + `enoyl`, `eicosa` + `dienoyl`
        let key = format!("{mult}en");
        let tails = ["oyl", "oic", "oate", "yl", "e", "ol", "al", "amide", "amine"];
        let at = lw.match_indices(&key).map(|(k, _)| k).find(|&k| k >= 3 && tails.iter().any(|x| lw[k + key.len()..].starts_with(x)));
        let Some(k) = at else {
            i += 1;
            continue;
        };
        let head = &w[..k];
        // 1 つなら語幹は子音で終わる (`octadec`)、複数なら `a` で終わる (`eicosa`)
        if mult.is_empty() == head.ends_with('a') {
            i += 1;
            continue;
        }
        let ez: Vec<String> = locs.iter().zip(t[i..j].split(',')).map(|(_, d)| d.to_string()).collect();
        let desc = format!("({})-", ez.join(","));
        let body = format!("{head}-{}-{}", locs.join(","), &w[k..]);
        let wrap = !(i > 0 && b[i - 1] == b'(' && we < b.len() && b[we] == b')') && lw[k..].contains("yl");
        let lit = if wrap { format!("({desc}{body})") } else { format!("{desc}{body}") };
        return lipid_ez_acyl(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(we..t.len())]));
    }
    n
}

/// LIPID MAPS のカルジオリピン `1'-[1,2-di...-sn-glycero-3-phospho],3'-[1-...,2-...-sn-glycero-3-phospho]-sn-glycerol`
/// (`-rac-glycerol`): 2 つのジアシルグリセロリン酸を、中心のグリセロールを含む母体 (辞書の内部名) の接頭語にする。
/// 後ろの方のアシル基のロカント 1, 2 は 1'', 2''
pub(super) fn cardiolipin(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.starts_with("1'-[") || !t.contains("sn-glycero-3-phospho],3'-[") {
        return n;
    }
    let (core, rest) = if let Some(r) = t.strip_suffix("-sn-glycero-3-phospho]-sn-glycerol") {
        ("cardiolipin-sn-core", r)
    } else if let Some(r) = t.strip_suffix("-sn-glycero-3-phospho]-rac-glycerol") {
        ("cardiolipin-rac-core", r)
    } else {
        return n;
    };
    let Some((a, b)) = rest[4..].split_once("-sn-glycero-3-phospho],3'-[") else { return n };
    if a.contains('[') || b.contains('[') {
        return n;
    }
    // 深さ 0 の `,2-` (`1-pentadecanoyl,2-(...)`) はハイフンにし、b のロカント 1, 2 は 1'', 2'' にする
    let fix = |s: &str, primes: bool| -> Option<String> {
        let mut out = String::new();
        let mut depth = 0i32;
        let cs: Vec<char> = s.chars().collect();
        let mut i = 0;
        while i < cs.len() {
            let c = cs[i];
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                _ => {}
            }
            let start = i == 0 || matches!(cs[i - 1], '-' | ',');
            if depth == 0 && start && matches!(c, '1' | '2') && matches!(cs.get(i + 1), Some('-' | ',')) {
                if i > 0 && cs[i - 1] == ',' && cs.get(i + 1) == Some(&'-') && !out[..out.len() - 1].ends_with(|ch: char| ch.is_ascii_digit() || ch == '\'') {
                    // `pentadecanoyl,2-` の , は区切りのハイフン
                    out.pop();
                    out.push('-');
                }
                out.push(c);
                if primes {
                    out.push_str("''");
                }
                i += 1;
                continue;
            }
            out.push(c);
            i += 1;
        }
        (depth == 0).then_some(out)
    };
    let (Some(a), Some(b)) = (fix(a, false), fix(b, true)) else { return n };
    let text = format!("{a}-{b}-{core}");
    assemble(&n, &[Piece::Lit(&text, 0)])
}

/// 炭素数 n のアルカンの語幹 (`hexadec`, `icos`, `docos`)。
pub(super) fn alkane_stem(n: u32) -> Option<&'static str> {
    const STEMS: &[&str] = &[
        "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec",
        "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "henicos", "docos", "tricos", "tetracos", "pentacos",
        "hexacos", "heptacos", "octacos", "nonacos", "triacont", "hentriacont", "dotriacont", "tritriacont", "tetratriacont",
        "pentatriacont", "hexatriacont", "heptatriacont", "octatriacont", "nonatriacont", "tetracont",
    ];
    STEMS.get(n as usize).copied().filter(|s| !s.is_empty())
}

/// LIPID MAPS の鎖 `18:1(9Z)` → アシル名 `[(9Z)-octadec-9-enoyl]` (alkyl なら `en-1-yl`)。
/// `0:0` は None (OH のまま)。`P-` は 1 位のビニルエーテル (1Z) を足す
pub(super) fn lipid_chain(c: &str) -> Option<Option<String>> {
    if c == "0:0" {
        return Some(None);
    }
    let (kind, c) = if let Some(x) = c.strip_prefix("O-").or_else(|| c.strip_prefix("o-")) {
        (1, x)
    } else if let Some(x) = c.strip_prefix("P-") {
        (2, x)
    } else {
        (0, c)
    };
    let (head, dbs) = match c.find('(') {
        Some(k) => {
            let d = c[k + 1..].strip_suffix(')')?;
            (&c[..k], d.split(',').collect::<Vec<_>>())
        }
        None => (c, Vec::new()),
    };
    let (nc, nd) = head.split_once(':')?;
    let nc: u32 = nc.parse().ok()?;
    let nd: usize = nd.parse().ok()?;
    let mut dbs: Vec<(u32, char)> = dbs
        .iter()
        .map(|d| {
            let (l, e) = d.split_at(d.len().checked_sub(1)?);
            Some((l.parse().ok()?, e.chars().next().filter(|c| matches!(c, 'Z' | 'E'))?))
        })
        .collect::<Option<_>>()?;
    if dbs.len() != nd || nc < 2 {
        return None;
    }
    if kind == 2 {
        dbs.insert(0, (1, 'Z'));
    }
    let stem = alkane_stem(nc)?;
    let end = if kind == 0 { "oyl" } else { "yl" };
    if dbs.is_empty() {
        return Some(Some(if kind == 0 { format!("{stem}anoyl") } else { format!("{stem}yl") }));
    }
    let desc: Vec<String> = dbs.iter().map(|(l, e)| format!("{l}{e}")).collect();
    let locs: Vec<String> = dbs.iter().map(|(l, _)| l.to_string()).collect();
    let mult = match dbs.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        _ => return None,
    };
    let a = if dbs.len() > 1 { "a" } else { "" };
    let tail = if kind == 0 { format!("en{end}") } else { "en-1-yl".to_string() };
    Some(Some(format!("[({})-{stem}{a}-{}-{mult}{tail}]", desc.join(","), locs.join(","))))
}

/// LIPID MAPS の略記 `PI(16:0/18:1(9Z))` を `1-hexadecanoyl-2-[(9Z)-octadec-9-enoyl]-sn-glycero-3-phospho-(1'-myo-inositol)`
/// に。`/` は sn の位置が決まっている形。ほかのグリセロ脂質 (PC, PE, TG, ...) は `crate::lipid` が読む
pub(super) fn lipid_shorthand(n: Normalized) -> Normalized {
    let mut t = n.text.clone();
    // `TG(16:0/14:0/18:1(9Z))[iso6]`: 異性体の数の注記 (参照は書かれた並びのもの)
    if let Some(k) = t.rfind("[iso") {
        if t.ends_with(']') && t[k + 4..t.len() - 1].bytes().all(|c| c.is_ascii_digit()) {
            t.truncate(k);
        }
    }
    let Some(k) = t.find('(') else { return n };
    if &t[..k] != "PI" {
        return n;
    }
    let head = "sn-glycero-3-phospho-(1'-myo-inositol)";
    let Some(body) = t[k + 1..].strip_suffix(')') else { return n };
    // 鎖を `/` で分ける (括弧の中の , は鎖の中)
    let chains: Vec<&str> = body.split('/').collect();
    if chains.len() != 2 || body.contains('_') {
        return n;
    }
    let mut parts: Vec<String> = Vec::new();
    for (i, c) in chains.iter().enumerate() {
        let Some(acyl) = lipid_chain(c) else { return n };
        if let Some(a) = acyl {
            parts.push(format!("{}-{a}", i + 1));
        }
    }
    if parts.is_empty() {
        return n;
    }
    let out = format!("{}-{head}", parts.join("-"));
    assemble(&n, &[Piece::Lit(&out, 0)])
}

/// LIPID MAPS のスフィンゴイド塩基 `N-hexadecanoyl-15-methylhexadecasphing-4-enine`,
/// `N-(octadecanoyl)-4R-hydroxysphinganine-1-phosphocholine`, `1-O-beta-D-glucosyl-...`, `phytosphingosine`
/// を体系名 `(2S,3R,4E)-2-[(hexadecanoyl)amino]-15-methylhexadec-4-ene-1,3-diol` に (D-erythro)
fn sphingoid_name(t: &str, ammonium: bool, anion: bool) -> Option<String> {
    let si = t.find("sphing")?;
    if t.contains(' ') && !t.ends_with("sphingosine") {
        return None;
    }
    let (mut pre, q) = (&t[..si], &t[si..]);
    // 塩基の形と 1 位の頭部
    let (base, head) = {
        let (b, h) = match q.find("-1-O-[D-manno").or_else(|| q.find("-1-O-[(1-deoxy-D-manno")).or_else(|| q.find("-1-phosph")).or_else(|| q.find("-1-(2-aminoethylphosph")) {
            Some(k) => (&q[..k], &q[k + 3..]),
            None => (q, ""),
        };
        (b, h)
    };
    let head = match head {
        "" => "",
        "phosphocholine" => "2-(trimethylazaniumyl)ethyl phosphate",
        "phosphoethanolamine" => "2-aminoethyl hydrogen phosphate",
        "(2-aminoethylphosphonate)" => "hydrogen (2-aminoethyl)phosphonate",
        "phosphate" if anion => "phosphate",
        "phosphate" => "dihydrogen phosphate",
        // 1D-myo-inositol の 1 位
        "phospho-(1'-myo-inositol)" => "(1S,2R,3R,4S,5S,6R)-2,3,4,5,6-pentahydroxycyclohexyl hydrogen phosphate",
        "O-[D-mannopyranosyl-alpha1-2-myo-inositol-1-phosphate]" | "O-[(1-deoxy-D-mannopyranos-1-yl)-alpha1-2-myo-inositol-1-phosphate]" => {
            "(1S,2R,3S,4S,5R,6R)-2,3,4,5-tetrahydroxy-6-{[(2R,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}cyclohexyl hydrogen phosphate"
        }
        _ => return None,
    };
    let mut h4 = false;
    if let Some(x) = pre.strip_suffix("phyto") {
        pre = x;
        h4 = true;
    }
    let mut dbl: Vec<(u32, char)> = Vec::new();
    let mut want_dbl = 0;
    match base {
        "sphinganine" => {}
        "sphing-4-enine" => dbl.push((4, 'E')),
        "sphingosine" => {
            if h4 {
            } else {
                dbl.push((4, 'E'));
            }
        }
        // `4E-hexadecasphingenine`
        "sphingenine" => want_dbl = 1,
        "sphingadienine" => want_dbl = 2,
        // `sphinga-4E,14Z-dienine`, `sphing-4E-enine`, `sphinga-4,8-dienine`
        b => {
            let b = b.strip_prefix("sphinga-").or_else(|| b.strip_prefix("sphing-")).and_then(|x| x.strip_suffix("enine"));
            let Some((l, m)) = b.and_then(|x| x.rsplit_once('-')) else { return None };
            let Some(k) = ["", "di", "tri"].iter().position(|x| *x == m) else { return None };
            for x in l.split(',') {
                let num = x.trim_end_matches(['E', 'Z']);
                let Ok(v) = num.parse::<u32>() else { return None };
                dbl.push((v, x[num.len()..].chars().next().unwrap_or('?')));
            }
            if dbl.len() != k + 1 {
                return None;
            }
        }
    }
    if h4 && base != "sphingosine" {
        return None;
    }
    // 鎖長の語 (`hexadeca`) は塩基の直前
    const LEN: &[(&str, u32)] = &[
        ("tetradeca", 14), ("pentadeca", 15), ("hexadeca", 16), ("heptadeca", 17), ("octadeca", 18), ("nonadeca", 19),
        ("eicosa", 20), ("icosa", 20), ("heneicosa", 21), ("henicosa", 21), ("docosa", 22),
    ];
    let mut len = 18;
    if let Some(&(w, l)) = LEN.iter().filter(|(w, _)| pre.ends_with(w)).max_by_key(|x| x.0.len()) {
        len = l;
        pre = &pre[..pre.len() - w.len()];
    }
    // `N-acetyl-1-deoxysphinganine`: 1 位がメチル
    let mut deoxy1 = false;
    if let Some(x) = pre.strip_suffix("1-deoxy") {
        pre = x;
        deoxy1 = true;
    }
    // 接頭語を前から読む
    let mut acyl: Option<String> = None;
    let mut gly: Option<String> = None;
    let mut methyl: Vec<u32> = Vec::new();
    let mut oh6 = false;
    let mut oxo = false;
    let mut series = ("2S", "3R");
    let pre = pre.replace("1beta-", "1-beta-").replace("1alpha-", "1-alpha-");
    let mut r = pre.as_str();
    while !r.is_empty() {
        if let Some(x) = ["N-(", "N-[", "N-{"].iter().find_map(|p| r.strip_prefix(p)) {
            let e = sphingoid_group_end(x)?;
            acyl = Some(x[..e].to_string());
            r = x[e + 1..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("N-") {
            let e = x.find('-').unwrap_or(x.len());
            if !x[..e].ends_with("yl") {
                return None;
            }
            acyl = Some(x[..e].to_string());
            r = x[e..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("2-N-") {
            // `2-N-trifluoroacetyl-`
            r = &r[r.len() - x.len() - 2..];
        } else if let Some(x) = ["1-O-(", "1-O-[", "1-O-{"].iter().find_map(|p| r.strip_prefix(p)) {
            let e = sphingoid_group_end(x)?;
            gly = Some(x[..e].to_string());
            r = x[e + 1..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("1-O-").or_else(|| r.strip_prefix("1-").filter(|x| x.starts_with("beta-") || x.starts_with("alpha-"))) {
            // `beta-D-glucosyl-`
            let mut k = 0;
            for p in ["alpha-", "beta-"] {
                if x.starts_with(p) {
                    k = p.len();
                }
            }
            for p in ["D-", "L-"] {
                if x[k..].starts_with(p) {
                    k += p.len();
                }
            }
            let e = x[k..].find('-').map_or(x.len(), |e| k + e);
            let g = &x[..e];
            if !g.ends_with("yl") {
                return None;
            }
            gly = Some(g.to_string());
            r = x[e..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("4R-hydroxy").or_else(|| r.strip_prefix("4-hydroxy")) {
            h4 = true;
            r = x.trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("6R-hydroxy").or_else(|| r.strip_prefix("6-hydroxy")) {
            oh6 = true;
            r = x.trim_start_matches('-');
        } else if let Some(x) = ["3-oxo", "3-keto", "3-dehydro"].iter().find_map(|w| r.strip_prefix(w)) {
            oxo = true;
            r = x.trim_start_matches('-');
        } else if let Some((v, x)) = [("L-threo-", ("2S", "3S")), ("D-threo-", ("2R", "3R")), ("L-erythro-", ("2R", "3S"))].into_iter().find_map(|(w, v)| r.strip_prefix(w).map(|x| (v, x))) {
            series = v;
            r = x;
        } else if let Some(x) = r.strip_prefix("D-erythro-").or_else(|| r.strip_prefix("D-ribo-")).or_else(|| r.strip_prefix("(4R)-")) {
            r = x;
        } else {
            // `15-methyl`, `4E,6E-`
            let e = r.find('-').unwrap_or(r.len());
            let tok = &r[..e];
            if let Some(m) = tok.strip_suffix("methyl") {
                let Ok(l) = m.trim_end_matches('-').parse::<u32>() else { return None };
                methyl.push(l);
                r = r[e..].trim_start_matches('-');
                let _ = l;
                continue;
            }
            if e < r.len() && r[e + 1..].starts_with("methyl") {
                let Ok(l) = tok.parse::<u32>() else { return None };
                methyl.push(l);
                r = r[e + 1 + "methyl".len()..].trim_start_matches('-');
                continue;
            }
            let locs: Option<Vec<(u32, char)>> = tok
                .split(',')
                .map(|d| {
                    let c = d.chars().last()?;
                    // `4,8-sphingadienine`: 二重結合の向きが書かれていない
                    if c.is_ascii_digit() && want_dbl > 0 {
                        return Some((d.parse().ok()?, '?'));
                    }
                    matches!(c, 'E' | 'Z').then_some(())?;
                    Some((d[..d.len() - 1].parse().ok()?, c))
                })
                .collect();
            let Some(locs) = locs else { return None };
            dbl = locs;
            r = r[e..].trim_start_matches('-');
        }
    }
    if want_dbl > 0 && dbl.len() != want_dbl || h4 && dbl.iter().any(|x| x.0 < 7) || oh6 && (h4 || dbl.iter().any(|x| x.0 != 4)) {
        return None;
    }
    let Some(stem) = alkane_stem(len) else { return None };
    // 立体: D-erythro は (2S,3R)。4-OH があると 3 位の順位が変わって (2S,3S,4R)
    let mut desc = vec![series.0.to_string(), if h4 { "3S".into() } else { series.1.into() }];
    if series.0 != "2S" && (h4 || oh6) || series.1 != "3R" && (h4 || oh6) || oxo && (h4 || oh6 || series != ("2S", "3R") || deoxy1 || !head.is_empty() || !dbl.is_empty()) {
        return None;
    }
    if oxo {
        desc.pop();
    }
    if h4 {
        desc.push("4R".into());
    }
    if oh6 {
        desc.push("6R".into());
    }
    for (l, c) in dbl.iter().filter(|x| x.1 != '?') {
        desc.push(format!("{l}{c}"));
    }
    // `(15Z)-tetracosenoyl`, `2-hydroxy-15Z-tetracosenoyl`: 二重結合の位置を語の中に移す
    let acyl = match acyl {
        Some(a) => Some(enoyl_locants(&a)?),
        None => None,
    };
    let amino = match &acyl {
        Some(a) => format!("2-[({a})amino]"),
        None if ammonium => "2-azaniumyl".to_string(),
        None => "2-amino".to_string(),
    };
    let me = if methyl.is_empty() {
        String::new()
    } else {
        let l: Vec<String> = methyl.iter().map(|x| x.to_string()).collect();
        let m = ["", "", "di", "tri"].get(methyl.len()).copied().unwrap_or("");
        format!("{}-{m}methyl", l.join(","))
    };
    let chain = |yl: bool| -> String {
        if dbl.is_empty() {
            if yl { format!("{stem}an-1-yl") } else { format!("{stem}ane") }
        } else {
            let l: Vec<String> = dbl.iter().map(|x| x.0.to_string()).collect();
            let (a, m) = match dbl.len() { 2 => ("a", "di"), 3 => ("a", "tri"), _ => ("", "") };
            if yl { format!("{stem}{a}-{}-{m}en-1-yl", l.join(",")) } else { format!("{stem}{a}-{}-{m}ene", l.join(",")) }
        }
    };
    let pfx = |extra: &str| -> String {
        let mut v = vec![amino.clone()];
        if !extra.is_empty() {
            v.push(extra.to_string());
        }
        if !me.is_empty() {
            v.push(me.clone());
        }
        v.join("-")
    };
    let d = format!("({})", desc.join(","));
    if deoxy1 && (gly.is_some() || !head.is_empty() || !methyl.is_empty()) {
        return None;
    }
    let out = if !head.is_empty() {
        if gly.is_some() {
            return None;
        }
        let oh = if h4 { "3,4-dihydroxy" } else if oh6 { "3,6-dihydroxy" } else { "3-hydroxy" };
        format!("[{d}-{}{}] {head}", pfx(oh), chain(true))
    } else {
        let (gp, ohs): (String, Vec<&str>) = match &gly {
            Some(g) => {
                // (ピラノシルの名前のままだと、後の規則がアノマーを取り違える)
                let g = match g.replace("D-", "").replace("glucopyranosyl", "glucosyl").replace("galactopyranosyl", "galactosyl").as_str() {
                    "beta-glucosyl" => "(2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl",
                    "alpha-glucosyl" => "(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl",
                    "beta-galactosyl" => "(2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl",
                    "alpha-galactosyl" => "(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl",
                    "beta-lactosyl" => "(2R,3R,4R,5S,6R)-3,4-dihydroxy-6-(hydroxymethyl)-5-{[(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}oxan-2-yl",
                    _ => g.as_str(),
                };
                // `beta-D-glucosyl` → `beta-D-glucopyranosyl` (D がなければ D)
                let mut g = g.to_string();
                for (a, b) in [("glucosyl", "glucopyranosyl"), ("galactosyl", "galactopyranosyl"), ("mannosyl", "mannopyranosyl")] {
                    if g.ends_with(a) {
                        g = format!("{}{b}", &g[..g.len() - a.len()]);
                    }
                }
                for an in ["alpha-", "beta-"] {
                    if let Some(rest) = g.strip_prefix(an) {
                        if !rest.starts_with("D-") && !rest.starts_with("L-") {
                            g = format!("{an}D-{rest}");
                        }
                    }
                }
                // 置換された糖: アノマー位の OH が残らないよう `1-deoxy-…os-1-yl` にする
                if !g.contains("oxan-") && g.ends_with("osyl") {
                    if g.contains("lactosyl") {
                        return None;
                    }
                    let an = g.rfind("alpha-").max(g.rfind("beta-"))?;
                    let stem = g[an..].strip_suffix("osyl")?;
                    g = format!("{}1-deoxy-{stem}os-1-yl", &g[..an]);
                }
                (format!("1-[({g})oxy]"), if h4 { vec!["3", "4"] } else if oh6 { vec!["3", "6"] } else { vec!["3"] })
            }
            None => (String::new(), if h4 { vec!["1", "3", "4"] } else if oh6 { vec!["1", "3", "6"] } else { vec!["1", "3"] }),
        };
        let ohs: Vec<&str> = ohs.into_iter().filter(|x| !deoxy1 || *x != "1").collect();
        if oxo {
            // `3-oxosphinganine` = 2-アミノ-1-ヒドロキシ…-3-オン
            let first = if gly.is_some() { gp.clone() } else { "1-hydroxy".to_string() };
            return Some(format!("{d}-{}-{stem}an-3-one", pfx(&first))).filter(|_| !ammonium && !anion);
        }
        let mult = ["", "", "di", "tri"][ohs.len()];
        let c = chain(false);
        let c = if ohs.len() == 1 { c.trim_end_matches('e').to_string() } else { c };
        format!("{d}-{}{}-{}-{mult}ol", pfx(&gp), c, ohs.join(","))
    };
    Some(out).filter(|_| (!ammonium || acyl.is_none()) && (!anion || head == "phosphate"))
}

/// `(15Z)-tetracosenoyl` → `(15Z)-tetracos-15-enoyl`。位置のない `tetracosenoyl` は一般の規則 (2 位) に任せ、
/// 二重結合が 2 つ以上なら読まない
fn enoyl_locants(a: &str) -> Option<String> {
    let low = a.to_ascii_lowercase();
    // 語の直前が鎖の名前 (`-15-enoyl` でない)
    let Some((stem, tail)) = [("adienoyl", "dienoyl"), ("atrienoyl", "trienoyl"), ("enoyl", "enoyl")].iter().find_map(|(w, t)| a.strip_suffix(w).map(|h| (h, *t))) else {
        return Some(a.to_string());
    };
    let n = match tail { "enoyl" => 1, "dienoyl" => 2, _ => 3 };
    if !["cos", "dec", "cont"].iter().any(|w| stem.ends_with(w)) {
        return Some(a.to_string());
    }
    let w0 = low[..stem.len()].rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |i| i + 1);
    let (pre, chain) = (&a[..w0], &stem[w0..]);
    let pre = pre.strip_suffix('-').unwrap_or(pre);
    let open = pre.strip_suffix(')');
    let core = open.unwrap_or(pre);
    let k = core.rfind(|c: char| !(c.is_ascii_digit() || matches!(c, 'E' | 'Z' | ','))).map_or(0, |i| i + 1);
    let locs: Vec<&str> = core[k..].split(',').collect();
    if n == 1 && pre.is_empty() {
        return Some(a.to_string());
    }
    if locs.len() != n || !locs.iter().all(|l| l.ends_with(['E', 'Z']) && l.len() > 1) {
        return None;
    }
    let before = if open.is_some() { core[..k].strip_suffix('(')? } else { &core[..k] };
    let (chain, tail) = if n == 1 { (chain.to_string(), tail) } else { (format!("{chain}a"), tail) };
    // (`2-hydroxy-15Z-…` の置換基はハイフンなしで鎖につながる)
    let sub = before.strip_suffix('-').unwrap_or(before);
    // `(2R)-2-hydroxy-9Z-…`: 立体記述を 1 つの括弧にまとめる
    let (lead, sub) = match sub.strip_prefix('(').and_then(|x| x.split_once(")-")) {
        Some((d, r)) if d.len() > 1 && d[..d.len() - 1].bytes().all(|c| c.is_ascii_digit()) && d.ends_with(['R', 'S']) => (format!("{d},"), r),
        _ => (String::new(), sub),
    };
    let num: Vec<&str> = locs.iter().map(|l| &l[..l.len() - 1]).collect();
    Some(format!("({lead}{})-{sub}{chain}-{}-{tail}", locs.join(","), num.join(",")))
}

/// 開き括弧の直後から、対になる閉じ括弧の位置
fn sphingoid_group_end(x: &str) -> Option<usize> {
    let mut d = 1;
    for (k, c) in x.char_indices() {
        match c {
            '(' | '[' | '{' => d += 1,
            ')' | ']' | '}' => {
                d -= 1;
                if d == 0 {
                    return Some(k);
                }
            }
            _ => {}
        }
    }
    None
}

/// 書き方の違うスフィンゴイドの名前を [`sphingoid_name`] の読む形にそろえる:
/// `beta-D-glucosyl-N-octanoylsphingosine`, `1-(beta-D-galactosyl)-N-…`, `N-2-hydroxystearoyl…`, `C16 sphinganine`,
/// `palmitoyl sphingosine`, `dihydrosphingosine`。アノマーの書かれていない糖は天然の beta
fn sphingoid_respell(t: &str) -> Option<String> {
    const SUGARS: &[&str] = &["glucosyl", "galactosyl", "lactosyl", "glucopyranosyl", "galactopyranosyl"];
    const LEN: &[(&str, &str)] = &[("14", "tetradeca"), ("15", "pentadeca"), ("16", "hexadeca"), ("17", "heptadeca"), ("18", "octadeca"), ("19", "nonadeca"), ("20", "eicosa"), ("22", "docosa")];
    let mut s = t.to_string();
    for w in ["Glucosyl", "Galactosyl", "Lactosyl", "Glucopyranosyl", "Galactopyranosyl", "Sphing", "Phyto", "Dihydro"] {
        s = s.replace(w, &w.to_ascii_lowercase());
    }
    for w in [" sphing", " phytosphing", " dihydrosphing"] {
        s = s.replace(w, &w[1..]);
    }
    if s.contains(' ') || s.matches("sphing").count() != 1 {
        return None;
    }
    s = s.replace("dihydrosphingosine", "sphinganine");
    for w in ["sphing", "phytosphing"] {
        s = s.replace(&format!("D-{w}"), w);
    }
    // `D-glucosyl-beta1-1'-D-erythro-…`, `3-O-sulfo-D-galactosyl-beta-1,1'-N-…`
    for link in ["osyl-beta1-1'", "osyl-beta-1,1'", "osyl-beta-1-1'", "osyl-beta-1'-1", "osyl-1-1'"] {
        if let Some((g, x)) = s.split_once(link) {
            let g = g.strip_prefix("1-O-").unwrap_or(g);
            let (sub, g) = match g.rsplit_once("D-") {
                Some((sub, g)) if !sub.contains("beta") && !sub.contains("alpha") => (sub, g),
                _ => return None,
            };
            s = format!("1-O-({sub}beta-D-{g}osyl)-{}", x.trim_start_matches('-'));
            break;
        }
    }
    // `1-(3-O-sulfo-beta-D-galactosyl)-`, `N-acyl-(3-O-sulfo-D-galactosyl)sphingosine`, `N-acyl-D-galactosylsphingosine`
    if let Some(x) = s.strip_prefix("1-(").filter(|x| x.split_once(')').is_some_and(|(g, _)| g.ends_with("osyl") && g.contains("sulfo"))) {
        s = format!("1-O-({x}");
    }
    for g in ["galactosyl", "glucosyl", "lactosyl"] {
        for b in ["sphing", "phytosphing"] {
            for (w, sub) in [(format!("-(3-O-sulfo-D-{g}){b}"), "3-O-sulfo-"), (format!("-D-{g}{b}"), "")] {
                if let Some((a, x)) = s.split_once(&w).filter(|(a, _)| a.starts_with("N-")) {
                    s = format!("1-O-({sub}beta-D-{g})-{a}-{b}{x}");
                }
            }
        }
    }
    s = s.replace("-(3-O-sulfo-D-", "-(3-O-sulfo-beta-D-");
    // `N-(11Z)-icosenoylsphingosine`
    if let Some((z, x)) = s.strip_prefix("N-(").and_then(|x| x.split_once(")-")).filter(|(z, _)| z.ends_with(['E', 'Z']) && z[..z.len() - 1].bytes().all(|c| c.is_ascii_digit())) {
        if let Some(e) = x.find("enoyl").filter(|e| x[..*e].bytes().all(|c| c.is_ascii_lowercase())) {
            s = format!("N-(({z})-{}){}", &x[..e + 5], x[e + 5..].trim_start_matches('-'));
        }
    }
    // 糖
    let (mut an, mut r) = ("beta", s.as_str());
    let paren = r.strip_prefix("1-(").or_else(|| r.strip_prefix("1-O-("));
    r = paren.or_else(|| r.strip_prefix("1-O-")).or_else(|| r.strip_prefix("1-")).unwrap_or(r);
    for a in ["alpha", "beta"] {
        if let Some(x) = r.strip_prefix(a).and_then(|x| x.strip_prefix('-')) {
            (an, r) = (a, x);
        }
    }
    r = r.strip_prefix("D-").unwrap_or(r);
    if let Some(g) = SUGARS.iter().find(|g| r.starts_with(**g)) {
        let mut x = &r[g.len()..];
        if paren.is_some() {
            x = x.strip_prefix(')')?;
        }
        for link in ["-(1<->1')", "-(11')", "-(1->1')", "-(1-1')"] {
            x = x.strip_prefix(link).unwrap_or(x);
        }
        s = format!("1-O-{an}-D-{g}-{}", x.trim_start_matches('-'));
    }
    // アシル基: `N-2-hydroxystearoyl`, `N-2-hydroxy-henicosanoyl`, `N-` のない `palmitoyl`
    let at = s.find("N-2-hydroxy").filter(|i| *i == 0 || s.as_bytes()[i - 1] == b'-');
    if let Some(i) = at {
        let body = s[i + "N-2-hydroxy".len()..].trim_start_matches('-');
        let e = body.find("oyl")? + 3;
        if !body[..e].bytes().all(|c| c.is_ascii_lowercase()) {
            return None;
        }
        s = format!("{}N-(2-hydroxy{}){}", &s[..i], &body[..e], body[e..].trim_start_matches('-'));
    } else if !s.contains("N-") {
        let (st, body) = s.strip_prefix("1-O-").and_then(|x| x.find("osyl-").map(|k| k + 9)).map_or((0, s.as_str()), |k| (k, &s[k..]));
        if let Some(e) = body.find("oyl").map(|e| e + 3) {
            let w = &body[..e];
            if !w.bytes().all(|c| c.is_ascii_lowercase()) || w.contains("amino") || w.contains("hydroxy") || ["di", "tri", "tetra"].iter().any(|m| w.strip_prefix(m).is_some_and(|x| x.starts_with("benz") || x.starts_with("palm") || x.starts_with("stear") || x.starts_with("ole"))) {
                return None;
            }
            s = format!("{}N-{w}-{}", &s[..st], body[e..].trim_start_matches('-'));
        }
    }
    // `C16-sphinganine`: 塩基の鎖長
    if let Some(i) = s.find("sphing").map(|i| if s[..i].ends_with("phyto") { i - 5 } else { i }) {
        let h = s[..i].strip_suffix('-').unwrap_or(&s[..i]);
        if let Some(k) = h.rfind('C').filter(|k| *k == 0 || h.as_bytes()[k - 1] == b'-') {
            let w = LEN.iter().find(|l| l.0 == &h[k + 1..])?.1;
            s = match s[i..].strip_prefix("phyto") {
                Some(x) => format!("{}4-hydroxy{w}{}", &h[..k], x.replace("sphingosine", "sphinganine")),
                None => format!("{}{w}{}", &h[..k], &s[i..]),
            };
        }
    }
    Some(s).filter(|s| s != t)
}

/// 2-ヒドロキシアシル基の立体の書き方をそろえる
fn hydroxyacyl(t: &str) -> String {
    let mut s = t.to_string();
    // `N-(2'-(S)-hydroxyoleoyl)`, `N-((2'R)-hydroxypalmitoyl)`
    for c in ["R", "S"] {
        for w in [format!("(2'-({c})-hydroxy"), format!("(2-({c})-hydroxy"), format!("((2'{c})-hydroxy"), format!("((2{c})-hydroxy"), format!("(2{c}-hydroxy"), format!("(2'{c}-hydroxy")] {
            s = s.replace(&w, &format!("((2{c})-2-hydroxy"));
        }
        for (g, z, full) in [("oleoyl", "9Z", "octadec-9-enoyl"), ("nervonoyl", "15Z", "tetracos-15-enoyl")] {
            s = s.replace(&format!("((2{c})-2-hydroxy{g}"), &format!("((2{c},{z})-2-hydroxy{full}"));
        }
    }
    s = s.replace("(2'-hydroxy", "(2-hydroxy");
    s
}

pub(super) fn sphingoid(n: Normalized) -> Normalized {
    if !n.text.to_ascii_lowercase().contains("sphing") {
        return n;
    }
    let t = n.text.clone();
    // `(1+)`: 遊離のアミノ基、`(2-)`: リン酸エステル
    let (body, plus, minus) = match (t.strip_suffix("(1+)"), t.strip_suffix("(2-)")) {
        (Some(b), _) => (b, true, false),
        (_, Some(b)) => (b, false, true),
        _ => (t.as_str(), false, false),
    };
    // スルファチド `…(3-O-sulfo-…galactosyl)…(1-)`
    let sulfate = body.strip_suffix("(1-)").filter(|b| b.matches("-O-sulfo-").count() == 1 && b.contains("oyl"));
    let sulfated;
    let body = match sulfate {
        Some(b) => {
            sulfated = b.to_string();
            sulfated.as_str()
        }
        None => body,
    };
    let body = &hydroxyacyl(body);
    match sphingoid_name(body, plus, minus).or_else(|| sphingoid_name(&sphingoid_respell(body)?, plus, minus)) {
        Some(out) => {
            let out = if sulfate.is_some() { out.replace("-O-sulfo-", "-O-sulfonato-") } else { out };
            assemble(&n, &[Piece::Lit(&out, 0)])
        }
        None => n,
    }
}

/// LIPID MAPS の `1-X-2-Y-glycero-3-phosphocholine` (sn を書かない形) は sn の立体 (PubChem の参照も同じ)
pub(super) fn lipid_sn(n: Normalized) -> Normalized {
    // `1-O-palmityl-2-O-acyl-sn-glycero-...`: glycerol の 1, 2, 3 は O の位置なので O は書かなくてよい
    if n.text.contains("sn-glycer") || n.text.contains("rac-glycer") {
        let t = n.text.clone();
        for k in ["1-O-", "2-O-", "3-O-"] {
            if let Some(i) = t.find(k) {
                if i == 0 || matches!(t.as_bytes()[i - 1], b'-' | b'(' | b'[' | b',') {
                    let n2 = assemble(&n, &[Piece::Src(0..i + 2), Piece::Src(i + 4..t.len())]);
                    return lipid_sn(n2);
                }
            }
        }
    }
    let t = &n.text;
    let Some(i) = t.find("-glycero-3-phospho") else { return n };
    let before = &t[..i];
    if before.ends_with("sn") || before.ends_with("rac") || before.ends_with("Sn") {
        return n;
    }
    assemble(&n, &[Piece::Src(0..i + 1), Piece::Lit("sn-", i + 1), Piece::Src(i + 1..t.len())])
}

/// `octadeca-9Z,12Z-dienoic`, `prosta-5(Z),13(E)-dien`: 二重結合の接尾語の前の、どれかに E/Z の付いた位置番号の列
fn infix_ene(t: &str) -> bool {
    let e = t.find(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | 'E' | 'Z' | 'e' | 'z' | '(' | ')'))).unwrap_or(t.len());
    let Some(r) = t[e..].strip_prefix('-') else { return false };
    let r = ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa"].iter().find_map(|m| r.strip_prefix(m)).unwrap_or(r);
    t[..e].contains(['E', 'Z', 'e', 'z']) && r.strip_prefix("en").is_some_and(|x| x.is_empty() || x.starts_with(['e', 'o', 'a', 'y', 'i', '-', ' ']))
}

/// `9alpha,11alpha,15R-trihydroxy`: α/β と R/S の混じった位置番号の列
fn mixed_greek(t: &str) -> bool {
    let e = t.find('-').unwrap_or(t.len());
    let v: Vec<&str> = t[..e].split(',').collect();
    let kind = |x: &str| x.trim_start_matches(|c: char| c.is_ascii_digit()).to_string();
    v.iter().any(|x| matches!(kind(x).as_str(), "alpha" | "beta")) && v.iter().any(|x| matches!(kind(x).as_str(), "R" | "S")) && v.iter().all(|x| matches!(kind(x).as_str(), "" | "alpha" | "beta" | "R" | "S"))
}

/// LIPID MAPS 風の位置番号に付いた記述子 `2S,4S,6S-trimethyl-3S-hydroxy-tetracosanoyl`, `(2E)-docos-2-enoyl` →
/// その括弧 (か語) の先頭に集める `(2S,3S,4S,6S)-2,4,6-trimethyl-3-hydroxy-tetracosanoyl`
pub(super) fn inline_locant_descriptors(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // (位置, 終わり, 記述子の列, 書き換え後の位置番号)
    let mut toks: Vec<(usize, usize, Vec<String>, Option<String>)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ');
        if !lead || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        // 既存の `(2E)-` は括弧ごと
        let mut j = i;
        let mut locs: Vec<String> = Vec::new();
        let mut descs: Vec<String> = Vec::new();
        let ene = infix_ene(&t[i..]);
        let greek = mixed_greek(&t[i..]);
        loop {
            let st = j;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j == st {
                break;
            }
            let num = &t[st..j];
            if j < b.len() && matches!(b[j], b'R' | b'S') && b.get(j + 1).is_some_and(|c| matches!(c, b',' | b'-')) {
                descs.push(format!("{num}{}", b[j] as char));
                j += 1;
            } else if let Some(w) = ["E", "Z", "e", "z", "(E)", "(Z)"].iter().find(|w| ene && t[j..].starts_with(**w)) {
                descs.push(format!("{num}{}", w.trim_matches(['(', ')']).to_ascii_uppercase()));
                j += w.len();
            } else if let Some(w) = ["alpha", "beta"].iter().find(|w| greek && t[j..].starts_with(**w)) {
                descs.push(format!("{num}{w}"));
                j += w.len();
            }
            locs.push(num.to_string());
            if j < b.len() && b[j] == b',' && b.get(j + 1).is_some_and(|c| c.is_ascii_digit()) {
                j += 1;
                continue;
            }
            break;
        }
        let after_ok = b.get(j) == Some(&b'-') && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase());
        if descs.is_empty() || !after_ok {
            i = j.max(i + 1);
            continue;
        }
        toks.push((i, j, descs, Some(locs.join(","))));
        i = j;
    }
    if toks.is_empty() {
        return n;
    }
    // 範囲 (閉じていない括弧の直後か語の先頭) ごとにまとめる
    let scope_start = |i: usize| {
        let mut depth = 0i32;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => return k + 1,
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 => return k + 1,
                _ => {}
            }
        }
        0
    };
    let scope_end = |s0: usize| {
        let mut depth = 0i32;
        for (k, &c) in b.iter().enumerate().skip(s0) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' if depth == 0 => return k,
                b')' | b']' | b'}' => depth -= 1,
                b' ' if depth == 0 => return k,
                _ => {}
            }
        }
        b.len()
    };
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for (k, tk) in toks.iter().enumerate() {
        let s0 = scope_start(tk.0);
        match groups.iter_mut().find(|g| g.0 == s0) {
            Some(g) => g.1.push(k),
            None => groups.push((s0, vec![k])),
        }
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (s0, ks) in &groups {
        let e0 = scope_end(*s0);
        let mut all: Vec<String> = ks.iter().flat_map(|&k| toks[k].2.clone()).collect();
        // 同じ範囲の深さ 0 の `(2E)-` も取り込む
        let mut depth = 0i32;
        let mut k = *s0;
        while k < e0 {
            match b[k] {
                // `((2E)-hexacos-2-enoyl)`: 外の括弧ごと外す
                // (その括弧の中にも記述子があれば `5-((3R)-3-…-2R-hydroxybutyl)…-6R-carboxamide`、中の組が書き換える)
                b'(' if depth == 0 && b.get(k + 1) == Some(&b'(') && !groups.iter().any(|g| g.0 == k + 1) => {
                    let inner_ok = t[k + 1..e0].find(")-").is_some_and(|c| {
                        let inner = &t[k + 2..k + 1 + c];
                        !inner.is_empty() && inner.split(',').all(|x| x.len() >= 2 && x[..x.len() - 1].bytes().all(|d| d.is_ascii_digit()) && matches!(x.as_bytes()[x.len() - 1], b'E' | b'Z' | b'R' | b'S'))
                    });
                    match (inner_ok, matching_close(&t[k..e0])) {
                        (true, Some(close)) => {
                            let c = t[k + 1..e0].find(")-").unwrap();
                            all.extend(t[k + 2..k + 1 + c].split(',').map(|x| x.to_string()));
                            hits.push((k, k + 1 + c + 2, String::new()));
                            hits.push((k + close, k + close + 1, String::new()));
                            k = k + 1 + c + 2;
                            continue;
                        }
                        _ => depth += 1,
                    }
                }
                b'(' if depth == 0 => {
                    if let Some(c) = t[k..e0].find(")-") {
                        let inner = &t[k + 1..k + c];
                        let is_block = !inner.is_empty() && inner.split(',').all(|x| x.len() >= 2 && x[..x.len() - 1].bytes().all(|d| d.is_ascii_digit()) && matches!(x.as_bytes()[x.len() - 1], b'E' | b'Z' | b'R' | b'S'));
                        if is_block {
                            all.extend(inner.split(',').map(|x| x.to_string()));
                            hits.push((k, k + c + 2, String::new()));
                            k += c + 2;
                            continue;
                        }
                    }
                    depth += 1;
                }
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            k += 1;
        }
        let num = |x: &String| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).parse::<u32>().unwrap_or(0);
        all.sort_by_key(num);
        all.dedup();
        hits.push((*s0, *s0, format!("({})-", all.join(","))));
        for &k in ks {
            hits.push((toks[k].0, toks[k].1, toks[k].3.clone().unwrap_or_default()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// LIPID MAPS の TG の名前 `1-stearoyl-2-myristoyl-3-vaccenoyl-glycerol` (sn- なし): PubChem の構造は
/// sn の番号を逆にしたもの (1 の基が sn-3) と同じ。`1-C-2-B-3-A-sn-glycerol` に書き換える
pub(super) fn lipidmaps_tg(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.starts_with("1-") || !lo.ends_with("-glycerol") || lo.contains("sn-") || lo.contains(' ') {
        return n;
    }
    let body_end = t.len() - "-glycerol".len();
    // 深さ 0 の `-2-`, `-3-` で 3 つに分ける
    let b = t.as_bytes();
    let mut depth = 0i32;
    let mut cuts = Vec::new();
    for i in 0..body_end {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i + 3 <= body_end && (b[i + 1] == b'2' || b[i + 1] == b'3') && b[i + 2] == b'-' => cuts.push(i),
            _ => {}
        }
    }
    let [c2, c3] = cuts[..] else { return n };
    if b[c2 + 1] != b'2' || b[c3 + 1] != b'3' {
        return n;
    }
    let (a, bb, c) = (2..c2, c2 + 3..c3, c3 + 3..body_end);
    // 3 つとも 1 語の acyl/alkyl (ロカントや O- を含まない)
    let simple = |r: &std::ops::Range<usize>| r.start < r.end && !t[r.clone()].contains(',') && (t[r.clone()].ends_with("yl") || t[r.clone()].ends_with("yl)"));
    if !(simple(&a) && simple(&bb) && simple(&c)) {
        return n;
    }
    // LIPID MAPS の TG の名前のロカントのない acyl (PubChem の構造の二重結合の位置)。
    // この形の名前の `arachidonyl` は C20:0 (arachidoyl) の綴り違い
    const ACYL: &[(&str, &str)] = &[
        ("arachidonyl", "icosanoyl"),
        ("eicosenoyl", "((11Z)-icos-11-enoyl)"),
        ("eicosadienoyl", "((11Z,14Z)-icosa-11,14-dienoyl)"),
        ("eicsoatetraenoyl", "((8Z,11Z,14Z,17Z)-icosa-8,11,14,17-tetraenoyl)"),
        ("eicosapentaenoyl", "((5Z,8Z,11Z,14Z,17Z)-icosa-5,8,11,14,17-pentaenoyl)"),
        ("docosadienoyl", "((13Z,16Z)-docosa-13,16-dienoyl)"),
        ("docosapentaenoyl", "((7Z,10Z,13Z,16Z,19Z)-docosa-7,10,13,16,19-pentaenoyl)"),
        ("docosahexaenoyl", "((4Z,7Z,10Z,13Z,16Z,19Z)-docosa-4,7,10,13,16,19-hexaenoyl)"),
        ("stearidonoyl", "((6Z,9Z,12Z,15Z)-octadeca-6,9,12,15-tetraenoyl)"),
        ("a-linolenoyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trienoyl)"),
    ];
    let piece = |r: std::ops::Range<usize>| -> Piece {
        let w = t[r.clone()].to_ascii_lowercase();
        match ACYL.iter().find(|(k, _)| *k == w) {
            Some((_, v)) => Piece::Lit(v, r.start),
            None => Piece::Src(r),
        }
    };
    assemble(
        &n,
        &[
            Piece::Src(0..2),
            piece(c.clone()),
            Piece::Src(c2..c2 + 3),
            piece(bb),
            Piece::Src(c3..c3 + 3),
            piece(a),
            Piece::Lit("-sn", body_end),
            Piece::Src(body_end..t.len()),
        ],
    )
}

/// 脂肪酸の慣用名のアミド `stearamide`, `N-(2-hydroxyethyl)oleamide`, `3-palmitamidopropyl`:
/// 系統名の `octadecanamide`, `(9Z)-N-(2-hydroxyethyl)octadec-9-enamide`, `3-hexadecanamidopropyl`。
/// 二重結合の立体は、母体のときは語頭に、接頭語 (`amido`) のときは括弧に入れて付ける。
pub(super) fn fatty_acid_amides(n: Normalized) -> Normalized {
    const STEMS: &[(&str, &str, &str)] = &[
        ("palmitoleamid", "hexadec-9-enamid", "9Z"),
        ("linoleamid", "octadeca-9,12-dienamid", "9Z,12Z"),
        ("stearamid", "octadecanamid", ""),
        ("palmitamid", "hexadecanamid", ""),
        ("myristamid", "tetradecanamid", ""),
        ("lauramid", "dodecanamid", ""),
        ("behenamid", "docosanamid", ""),
        ("arachidamid", "icosanamid", ""),
        ("caprylamid", "octanamid", ""),
        ("erucamid", "docos-13-enamid", "13Z"),
        ("oleamid", "octadec-9-enamid", "9Z"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < lo.len() {
        let Some(&(f, to, ez)) = STEMS.iter().find(|(f, _, _)| lo[i..].starts_with(f)) else {
            i += 1;
            continue;
        };
        let e = i + f.len();
        let next = lo.as_bytes().get(e).copied();
        let prev = i.checked_sub(1).map(|k| b[k]);
        // (`linoleamid` の中の `oleamid` は前の文字で除く: 走査は左から)
        if !matches!(next, Some(b'e' | b'o')) {
            i = e;
            continue;
        }
        // INCI `Lauramidopropyl Dimethylamine`, `Stearamidoethyl(2-hydroxyethyl)amine`: 語頭の位置のない
        // `amidopropyl` / `amidoethyl` は末端 (3-, 2-) の置換
        let at_head = prev.is_none_or(|c| matches!(c, b' ' | b'(' | b'[' | b'{'));
        // INCI の `Stearamidopropyl Betaine`, `Oleamidopropylamine oxide` (= ジメチルアミン オキシド),
        // `Stearamidopropyl morpholine`
        if next == Some(b'o') && at_head && lo[e + 1..].starts_with("propyl") {
            let k = e + 1 + "propyl".len();
            let acyl = if ez.is_empty() { format!("{to}o") } else { format!("(({ez})-{to}o)") };
            let ends = |r: &str, w: &str| r.starts_with(w) && r[w.len()..].bytes().next().is_none_or(|c| !c.is_ascii_alphabetic());
            let tail = [(" betaine", "2-[dimethyl(3-{}propyl)azaniumyl]acetate"), ("betaine", "2-[dimethyl(3-{}propyl)azaniumyl]acetate"), ("amine oxide", "(3-{}propyl)dimethylamine oxide"), (" morpholine", "4-(3-{}propyl)morpholine")]
                .into_iter()
                .find(|(w, _)| ends(&lo[k..], w));
            if let Some((w, pat)) = tail {
                hits.push((i, k + w.len(), pat.replace("{}", &acyl)));
                i = k + w.len();
                continue;
            }
        }
        if next == Some(b'o') && at_head {
            for (alk, loc) in [("propyl", "3-"), ("ethyl", "2-")] {
                if lo[e + 1..].starts_with(alk) {
                    // 後ろの語のアミン `... Dimethylamine` はつなげる。`(2-hydroxyethyl)amine` も。
                    // (`Stearamidopropyl Betaine`, `... morpholine lactate` は INCI の別の約束なので触らない)
                    let k = e + 1 + alk.len();
                    if let Some(am) = ["dimethylamine", "diethylamine"].iter().find(|a| lo[k..].strip_prefix(' ').is_some_and(|r| r.starts_with(*a) && r[a.len()..].bytes().next().is_none_or(|c| !c.is_ascii_alphabetic()))) {
                        hits.push((i, i, loc.to_string()));
                        hits.push((k, k + 1 + am.len(), am.to_string()));
                    } else if lo.as_bytes().get(k) == Some(&b'(') {
                        hits.push((i, i, loc.to_string()));
                    }
                }
            }
        }
        if ez.is_empty() {
            hits.push((i, e, to.to_string()));
        } else if next == Some(b'o') {
            // 接頭語: `3-oleamidopropyl` → `3-((9Z)-octadec-9-enamido)propyl`
            hits.push((i, e + 1, format!("(({ez})-{to}o)")));
        } else {
            let plain = prev.is_none_or(|c| matches!(c, b' ' | b'(' | b'[' | b'{'));
            if plain {
                hits.push((i, e, format!("({ez})-{to}")));
            } else {
                // 語頭 (空白の後) に立体を置く。語頭がもう立体の括弧なら変えない
                let ws = lo[..i].rfind(' ').map_or(0, |k| k + 1);
                if b[ws] == b'(' && lo[ws..i].find(")-").is_some_and(|k| lo[ws + 1..ws + k].bytes().all(|c| c.is_ascii_alphanumeric() || c == b',')) {
                    i = e;
                    continue;
                }
                hits.push((ws, ws, format!("({ez})-")));
                hits.push((i, e, to.to_string()));
            }
        }
        i = e;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `4(R),5(R)-dicarboxylic` → `4R,5R-dicarboxylic`, `3(RS)-hydroxy`, `3(R,S)-hydroxy` → `3-hydroxy`。
fn listed_paren_descriptors(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ')) || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut j = i;
        let mut own: Vec<(usize, usize, String)> = Vec::new();
        let mut count = 0;
        let mut listed = false;
        loop {
            let st = j;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j == st {
                own.clear();
                break;
            }
            count += 1;
            let rest = &t[j..];
            if let Some(x) = ["(RS)", "(SR)", "(R,S)", "(S,R)", "(R/S)"].into_iter().find(|x| rest.starts_with(x)) {
                own.push((j, j + x.len(), String::new()));
                j += x.len();
            } else if rest.starts_with("(R)") || rest.starts_with("(S)") {
                own.push((j, j + 3, rest[1..2].to_string()));
                listed = true;
                j += 3;
            }
            if b.get(j) == Some(&b',') {
                j += 1;
                continue;
            }
            break;
        }
        // 1 つだけの `(R)` は呼び出し側で扱う
        if !own.is_empty() && b.get(j) == Some(&b'-') && (count > 1 || !listed) && (!listed || b.get(j + 1).is_some_and(u8::is_ascii_lowercase)) {
            hits.append(&mut own);
        }
        i = j.max(i + 1);
    }
    replace_hits(n, &t, hits)
}

/// 位置番号の後の括弧の記述子 `2-(S)-amino-3-phenylpropanoic acid`, `2-oxopyrrolidin-3-(S)-yl`,
/// `[2-(S)-fluoro-1-(R)-cyclopropyl]` → `2S-amino`, `3S-yl` (後の inline_locant_descriptors が集める)。
/// 後ろが括弧の基 `[3-(R)-(1-aminocyclopropyl)pyrrolidin-1-yl]` なら、括弧の先頭のときだけ `(3R)-3-(...)` にする
pub(super) fn locant_paren_descriptor(n: Normalized) -> Normalized {
    let n = listed_paren_descriptors(n);
    let t = n.text.clone();
    let b = t.as_bytes();
    let scope_start = |i: usize| {
        let mut depth = 0i32;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' | b' ' if depth == 0 => return k + 1,
                b'(' | b'[' | b'{' => depth -= 1,
                _ => {}
            }
        }
        0
    };
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        if !lead || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        while j < b.len() && b[j] == b'\'' {
            j += 1;
        }
        // `2-(S)-`, `6-[1(R)-hydroxyethyl]`
        let (d, open) = match (b.get(j..j + 5), b.get(j..j + 4)) {
            (Some([b'-', b'(', c @ (b'R' | b'S'), b')', b'-']), _) => (*c, j + 1),
            (_, Some([b'(', c @ (b'R' | b'S'), b')', b'-'])) => (*c, j),
            _ => {
                i = j.max(i + 1);
                continue;
            }
        };
        let after = open + 4;
        let loc = &t[i..j];
        // `5-(S)-pyrrolidin-2-yl`: 記述子は後ろの基 (自分の位置番号を持つ環の yl) のもの。
        // `2-(R)-(...)phenyl`: 芳香環の位置には立体がない。どちらも触らない
        let w: String = t[after..].chars().take_while(|c| c.is_ascii_alphanumeric() || *c == '-').collect();
        let own_yl = w.split('-').nth(1).is_some_and(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit())) && w.split('-').nth(2) == Some("yl");
        let close_tail = if matches!(b.get(after), Some(b'(' | b'[')) {
            let mut depth = 0i32;
            let mut k = after;
            while k < b.len() {
                match b[k] {
                    b'(' | b'[' | b'{' => depth += 1,
                    b')' | b']' | b'}' => {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    _ => {}
                }
                k += 1;
            }
            t[(k + 1).min(t.len())..].to_ascii_lowercase()
        } else {
            String::new()
        };
        let ct = close_tail.trim_start_matches('-');
        let aromatic_tail = ["phenyl", "pyridin", "benzen", "benzo", "naphth", "thien", "thiophen", "fur", "pyrrol", "imidazol", "oxazol", "thiazol", "indol", "quinolin", "pyrimidin"]
            .iter()
            .any(|r| ct.starts_with(r) && !ct[r.len()..].starts_with("id"));
        if own_yl || aromatic_tail {
            i = after;
            continue;
        }
        match b.get(after) {
            Some(c) if c.is_ascii_lowercase() => hits.push((j, after - 1, (d as char).to_string())),
            Some(b'(' | b'[') if i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b' ') => {
                hits.push((i, i, format!("({loc}{})-", d as char)));
                hits.push(if open == j { (j, j + 3, String::new()) } else { (j + 1, after, String::new()) });
            }
            // `4-phenyl-2(R)-[(4-oxo…)amino]butanoic acid`: 記述子は範囲の先頭へ (`3-(S)-(…)` は従来どおり触らない)
            Some(b'(' | b'[') if open == j && b[i - 1] == b'-' => {
                let s0 = scope_start(i);
                hits.push((s0, s0, format!("({loc}{})-", d as char)));
                hits.push((j, j + 3, String::new()));
            }
            _ => {}
        }
        i = after;
    }
    replace_hits(n, &t, hits)
}
