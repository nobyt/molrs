//! 読めなかった糖の名前の書き方の癖を直す (`2-o-methyl`, `(…osyl)-(1->2)-`, `erythropentofuranosyl`,
//! D/L のない `ribofuranosyl`, `…pyranosylamine`, `…pyranose 1,2,3,6-tetraacetate`)。

const MULT: &[&str] = &["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "bis", "tris", "tetrakis"];

fn closing(s: &str, open: usize) -> Option<usize> {
    let mut d = 0i32;
    for (k, c) in s[open..].char_indices() {
        match c {
            '(' | '[' | '{' => d += 1,
            ')' | ']' | '}' => {
                d -= 1;
                if d == 0 {
                    return Some(open + k);
                }
            }
            _ => {}
        }
    }
    None
}

/// `2-o-methyl`, `2,3-di-o-acetyl`, `3',5'-bis-o-(…)`: 糖の酸素の `O`
fn upper_o(s: &str) -> String {
    let mut out = s.to_string();
    for (i, _) in s.match_indices("-o-") {
        let head = s[..i].to_ascii_lowercase();
        let after = s[i + 3..].to_ascii_lowercase();
        let counted = MULT.iter().any(|m| head.strip_suffix(m).is_some_and(|h| h.ends_with('-')));
        if (head.ends_with(|c: char| c.is_ascii_digit() || c == '\'') || counted) && !["tolyl", "phenylene", "xylyl"].iter().any(|w| after.starts_with(w)) {
            out.replace_range(i + 1..i + 2, "O");
        }
    }
    out
}

/// 糖の括弧 `(2',3'-di-O-acetyl-beta-D-ribofuranosyl)` の中の位置のプライム: 括弧の外側の深さの番号がどれも
/// プライム付きのときだけ外す
fn unprimed(s: &str) -> String {
    let mut out = s.to_string();
    let opens: Vec<usize> = s.char_indices().filter(|(_, c)| matches!(c, '(' | '[' | '{')).map(|x| x.0).collect();
    for &o in opens.iter().rev() {
        let Some(e) = closing(&out, o) else { continue };
        let inner = out[o + 1..e].to_string();
        if !inner.to_ascii_lowercase().ends_with("osyl") || !inner.contains('\'') {
            continue;
        }
        let c: Vec<char> = inner.chars().collect();
        let (mut d, mut bare, mut drop) = (0i32, false, Vec::new());
        for i in 0..c.len() {
            match c[i] {
                '(' | '[' | '{' => d += 1,
                ')' | ']' | '}' => d -= 1,
                x if d == 0 && x.is_ascii_digit() => match c.get(i + 1) {
                    Some('\'') => drop.push(i + 1),
                    Some('-' | ',') => bare = true,
                    _ => {}
                },
                _ => {}
            }
        }
        if !bare && !drop.is_empty() {
            let t: String = c.iter().enumerate().filter(|(i, _)| !drop.contains(i)).map(|x| x.1).collect();
            out.replace_range(o + 1..e, &t);
        }
    }
    out
}

/// `(3,4-di-O-benzyl-alpha-L-rhamnopyranosyl)-(1->2)-…`: 結合の前の残基を囲む括弧を外す
fn unwrapped_residue(s: &str) -> String {
    let mut out = s.to_string();
    let mut from = 0;
    while let Some(k) = out[from..].find("osyl)").map(|k| k + from) {
        let close = k + 4;
        from = close;
        let link = out[close + 1..].trim_start_matches('-');
        if !(link.starts_with("(1-") || link.starts_with("(1,") || link.starts_with("(2-")) {
            continue;
        }
        let Some(open) = (0..k).rev().filter(|&i| out.as_bytes()[i] == b'(').find(|&i| closing(&out, i) == Some(close)) else { continue };
        // 鎖の頭だけ (前が空白か始め)
        if open > 0 && !out[..open].ends_with([' ', '[', '{']) {
            continue;
        }
        out.replace_range(close..close + 1, "");
        out.replace_range(open..open + 1, "");
        from = close - 1;
    }
    out
}

/// D/L のない残基 `beta-ribofuranosyl` → `beta-D-ribofuranosyl`
fn default_series(s: &str) -> String {
    const STEMS: &[(&str, char)] = &[("gluco", 'D'), ("galacto", 'D'), ("manno", 'D'), ("ribo", 'D'), ("xylo", 'D'), ("fructo", 'D'), ("rhamno", 'L'), ("fuco", 'L'), ("arabino", 'D')];
    let mut out = s.to_string();
    for &(stem, side) in STEMS {
        for ring in ["pyranos", "furanos"] {
            // D と L のどちらとも決まらない (PubChem では半々): 下で立体なしにする
            if stem == "arabino" && ring == "pyranos" {
                continue;
            }
            let w = format!("{stem}{ring}");
            let mut from = 0;
            while let Some(k) = out[from..].to_ascii_lowercase().find(&w).map(|k| k + from) {
                from = k + w.len();
                let head = out[..k].to_ascii_lowercase();
                if head.ends_with("d-") || head.ends_with("l-") || head.ends_with(|c: char| c.is_ascii_digit()) {
                    continue;
                }
                // 前の接頭語に続けて書いたもの (`tetra-O-acetylglucopyranosyl`) は切る
                let glue = if head.ends_with(|c: char| c.is_ascii_alphabetic() || matches!(c, ')' | ']')) { "-" } else { "" };
                let ins = format!("{glue}{side}-");
                out.insert_str(k, &ins);
                let st = k + ins.len();
                let low = out[st..st + 1].to_ascii_lowercase();
                out.replace_range(st..st + 1, &low);
                from += ins.len();
            }
        }
    }
    // D/L のない arabinopyranosyl は立体のない pentopyranosyl
    let mut from = 0;
    while let Some(k) = out[from..].to_ascii_lowercase().find("arabinopyranos").map(|k| k + from) {
        from = k + 12;
        let head = out[..k].to_ascii_lowercase();
        if head.ends_with("d-") || head.ends_with("l-") {
            continue;
        }
        let st = ["alpha-", "beta-"].iter().find(|a| head.ends_with(**a)).map_or(k, |a| k - a.len());
        out.replace_range(st..k + 7, "pento");
        from = st + 12;
    }
    out
}

/// 糖の環で O に付くアシルの数と位置 (`triacetylribofuranosyl`)
fn free_oxygens(stem: &str, ring: &str) -> &'static str {
    match (stem, ring) {
        ("gluco" | "galacto" | "manno", "pyranos") => "2,3,4,6",
        ("rhamno" | "fuco" | "ribo" | "xylo" | "arabino", "pyranos") => "2,3,4",
        ("ribo" | "xylo" | "arabino", "furanos") => "2,3,5",
        _ => "",
    }
}

/// `tetraacetylglucopyranosyl`, `2',3',4',6'-O-tetraacetyl-`, `tetra-O-acetylglucopyranosyl` → `2,3,4,6-tetra-O-acetyl-…`
fn acyl_oxygens(s: &str) -> String {
    let mut out = s.to_string();
    for (m, n) in [("tri", 3), ("tetra", 4)] {
        for a in ["acetyl", "benzoyl", "benzyl", "methyl"] {
            for c in [false, true] {
                // `-O-tetraacetyl-`
                let (x, y) = if c { (format!("-O-{}{}{a}", m[..1].to_uppercase(), &m[1..]), format!("-{m}-O-{a}")) } else { (format!("-O-{m}{a}"), format!("-{m}-O-{a}")) };
                out = out.replace(&x, &y);
            }
            for w in [format!("{m}{a}"), format!("{m}-O-{a}")] {
                let low = out.to_ascii_lowercase();
                let Some(k) = low.find(&w.to_ascii_lowercase()) else { continue };
                if k > 0 && !low[..k].ends_with(['(', '[', ' ']) {
                    continue;
                }
                // 続く残基 (`-beta-D-` を挟んでもよい)
                let mut r = low[k + w.len()..].trim_start_matches('-');
                for p in ["alpha-", "beta-", "d-", "l-"] {
                    r = r.strip_prefix(p).unwrap_or(r);
                }
                let locs = ["gluco", "galacto", "manno", "rhamno", "fuco", "ribo", "xylo", "arabino"].iter().find_map(|st| {
                    let q = r.strip_prefix(st)?;
                    ["pyranos", "furanos"].iter().find(|x| q.starts_with(**x)).map(|x| free_oxygens(st, x))
                });
                if let Some(l) = locs.filter(|l| l.split(',').count() == n) {
                    let hyphen = if low[k + w.len()..].starts_with('-') { "" } else { "-" };
                    out.replace_range(k..k + w.len(), &format!("{l}-{m}-O-{a}{hyphen}"));
                }
            }
        }
    }
    out
}

/// `… triphosphate` (ヌクレオシドの後の、位置のないリン酸の語): 糖の 5'-O のエステルで、リン酸の成分ではない
fn bare_phosphate_word(s: &str) -> bool {
    ["monophosphate", "diphosphate", "triphosphate", "phosphate"].iter().any(|w| s.strip_suffix(w).is_some_and(|h| h.ends_with(' ')))
}

/// 慣用名のデオキシ糖 `beta-D-cymaropyranosyl` → `2,6-dideoxy-3-O-methyl-beta-D-allopyranosyl`
fn deoxy_sugars(s: &str) -> String {
    const NAMES: &[(&str, &str, &str)] = &[
        ("digitoxo", "2,6-dideoxy-", "allo"), ("cymaro", "2,6-dideoxy-3-O-methyl-", "allo"),
        ("oleandro", "2,6-dideoxy-3-O-methyl-", "gluco"), ("canaro", "2,6-dideoxy-", "gluco"),
        ("boivino", "2,6-dideoxy-", "gulo"), ("sarmento", "2,6-dideoxy-3-O-methyl-", "gulo"),
        ("digitalo", "6-deoxy-3-O-methyl-", "galacto"), ("theveto", "6-deoxy-3-O-methyl-", "gluco"),
    ];
    let mut out = s.to_string();
    for (w, pre, stem) in NAMES {
        let mut from = 0;
        while let Some(k) = out[from..].to_ascii_lowercase().find(&format!("{w}pyranos")).map(|k| k + from) {
            from = k + w.len();
            let head = out[..k].to_ascii_lowercase();
            let Some(st) = ["alpha-d-", "beta-d-", "alpha-l-", "beta-l-", "d-", "l-"].iter().find(|a| head.ends_with(**a)).map(|a| k - a.len()) else { continue };
            out.replace_range(k..k + w.len(), stem);
            out.insert_str(st, pre);
            from = k + pre.len() + stem.len();
        }
    }
    out
}

/// 落ちたハイフン: `5-O[…]`, `3-Ophosphono`, `beta-Derythro-`, `7Hpyrrolo`
fn lost_hyphens(s: &str) -> String {
    let mut t = s.to_string();
    for (a, b) in [
        ("-O[", "-O-["), ("-O(", "-O-("), ("-O{", "-O-{"), ("-Ophosphono", "-O-phosphono"), ("-Oacetyl", "-O-acetyl"), ("-Obenzoyl", "-O-benzoyl"), ("-Omethyl", "-O-methyl"),
        ("dimethylEthyl", "dimethylethyl"), ("-|A-C-", "-C-"), ("-C-|A-", "-C-"), ("carboxylicacid", "carboxylic acid"), ("Ethyl-", "ethyl-"),
    ] {
        t = t.replace(a, b);
    }
    for c in ["erythro", "threo", "arabino", "ribo", "xylo", "lyxo", "gluco", "galacto"] {
        for side in ["D", "L"] {
            t = t.replace(&format!("-{side}{c}"), &format!("-{side}-{c}"));
        }
    }
    for w in ["pyrrolo", "pyrazolo", "purin", "imidazo", "pyrimid", "thiazolo"] {
        while let Some(k) = t.match_indices(&format!("H{w}")).map(|x| x.0).find(|&k| t[..k].ends_with(|c: char| c.is_ascii_digit())) {
            t.insert(k + 1, '-');
        }
    }
    t
}

/// `D-glycero-beta-D-gluco-heptopyranosyl` → 語彙の形 `beta-D-dgglucoheptopyranosyl`
fn heptoses(s: &str) -> String {
    let mut t = s.to_string();
    for g in ["D", "L"] {
        for st in ["gluco", "manno", "galacto"] {
            for a in ["alpha-", "beta-", ""] {
                let to = format!("{a}D-{}g{st}heptopyranos", g.to_ascii_lowercase());
                for h in ["-", ""] {
                    t = t.replace(&format!("{g}-glycero-{a}D-{st}{h}heptopyranos"), &to);
                    // `beta-L-glycero-D-manno-heptopyranosyl`
                    if !a.is_empty() {
                        t = t.replace(&format!("{a}{g}-glycero-D-{st}{h}heptopyranos"), &to);
                    }
                }
            }
        }
    }
    t
}

/// `(2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosyloxy)` → `([…osyl]oxy)`
fn glycosyloxy(s: &str) -> String {
    let mut out = s.to_string();
    let mut from = 0;
    while let Some(k) = out[from..].find("osyloxy)").map(|k| k + from) {
        let close = k + 7;
        from = close;
        let Some(open) = (0..k).rev().filter(|&i| out.as_bytes()[i] == b'(').find(|&i| closing(&out, i) == Some(close)) else { continue };
        if !out[open + 1..k].contains("-O-") {
            continue;
        }
        out.insert(k + 4, ']');
        out.insert(open + 1, '[');
        from = close + 2;
    }
    out
}

/// `4-methylumbelliferyl` = 4-methyl-2-oxo-2H-chromen-7-yl
fn umbelliferyl(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let k = low.find("umbelliferyl").filter(|&k| k == 0 || low[..k].ends_with("yl") || low[..k].ends_with('-'))?;
    // 語の頭から
    let st = name[..k].rfind([' ', '(', '[']).map_or(0, |i| i + 1);
    let pre = name[st..k].trim_end_matches('-');
    let e = k + "umbelliferyl".len();
    let sep = if pre.is_empty() { "" } else { "-" };
    let tail = &name[e..];
    // (`umbelliferylguanidinobenzoate` はどこに付くか決まらない)
    if tail.starts_with(|c: char| c.is_ascii_alphabetic()) {
        return None;
    }
    // `…umbelliferyl-beta-D-glucopyranoside` は 2 語
    let tl = tail.to_ascii_lowercase();
    let tail = match tail.strip_prefix('-') {
        Some(r) if st == 0 && (tl.starts_with("-alpha-") || tl.starts_with("-beta-") || tl.starts_with("-a-") || tl.starts_with("-b-")) => format!(" {r}"),
        _ => tail.to_string(),
    };
    Some(format!("{}{pre}{sep}2-oxo-2H-chromen-7-yl{tail}", &name[..st]))
}

/// 綴りだけの直し
fn spelling(s: &str) -> String {
    let mut t = upper_o(&lost_hyphens(s));
    for (a, b) in [
        ("?-D-", "D-"), ("?-L-", "L-"), ("beta-delta-", "beta-D-"), ("alpha-delta-", "alpha-D-"),
        ("-Di-O-", "-di-O-"), ("-Tri-O-", "-tri-O-"), ("-Tetra-O-", "-tetra-O-"), ("-Bis-O-", "-bis-O-"),
        ("D-2-deoxyribofuranos", "D-2'-deoxyribofuranos"), ("alpha-D-2'-deoxyribofuranos", "2-deoxy-alpha-D-ribofuranos"), ("beta-D-2'-deoxyribofuranos", "2-deoxy-beta-D-ribofuranos"),
        ("pentafuranos", "pentofuranos"), ("osyl(1-", "osyl-(1-"), ("osyl (1-", "osyl-(1-"),
        ("-(O-p-toluoyl)", "-O-(p-toluoyl)"), ("-(O-acetyl)", "-O-acetyl"), ("-(O-benzoyl)", "-O-benzoyl"), ("-(O-benzyl)", "-O-benzyl"),
    ] {
        t = t.replace(a, b);
    }
    for n in ["2", "3", "4", "6"] {
        t = t.replace(&format!("osyl-(1,{n})-"), &format!("osyl-(1->{n})-"));
    }
    for c in ["gluco", "galacto", "manno", "xylo", "arabino", "ribo", "rhamno"] {
        for r in ["pyranos", "furanos"] {
            t = t.replace(&format!("{c}-{r}"), &format!("{c}{r}"));
        }
    }
    // `pyrrolo[2,3 d]pyrimidine`
    for f in ["[2,3 d]", "[3,4 d]", "[3,2 d]", "[4,5 d]", "[2,3 b]"] {
        t = t.replace(f, &f.replace(' ', "-"));
    }
    t = deoxy_sugars(&t);
    // 語末のグリセロール (`1,3-bis-O-(…)glycerol`)
    if let Some(h) = t.strip_suffix("glycerol").filter(|h| h.ends_with(['-', ')', 'l', ']']) && !h.ends_with("sn-")) {
        t = format!("{}-propane-1,2,3-triol", h.trim_end_matches('-'));
    }
    for c in ["erythro", "threo", "glycero", "arabino", "lyxo", "xylo", "ribo"] {
        for h in ["pento", "hexo"] {
            t = t.replace(&format!("{c}{h}"), &format!("{c}-{h}"));
        }
    }
    // `3,5-di-(p-toluoyl)-…`: O の書かれていないアシル基
    for m in ["di", "tri", "tetra", "bis"] {
        for a in ["p-toluoyl", "4-methylbenzoyl", "4-chlorobenzoyl", "p-chlorobenzoyl"] {
            for h in ["-", ""] {
                t = t.replace(&format!("-{m}{h}({a})"), &format!("-{m}-O-({a})"));
            }
        }
    }
    // `ethyl thioarabinopyranoside` = 1-thio
    for c in ["gluco", "galacto", "manno", "xylo", "arabino", "ribo", "rhamno", "fuco"] {
        for r in ["pyranoside", "furanoside"] {
            t = t.replace(&format!(" thio{c}{r}"), &format!(" 1-thio-{c}{r}"));
        }
    }
    acyl_oxygens(&glycosyloxy(&unprimed(&unwrapped_residue(&heptoses(&t)))))
}

/// `2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosylamine` → `…-1-amino-1-deoxy-beta-D-glucopyranose` (N に付くものは除く)
fn glycosylamine(s: &str) -> Option<String> {
    let core = s.strip_suffix("ylamine").filter(|c| c.ends_with("pyranos") || c.ends_with("furanos"))?;
    if core.contains([' ', 'N']) || core.to_ascii_lowercase().contains("fructo") {
        return None;
    }
    let low = core.to_ascii_lowercase();
    let k = ["alpha-d-", "beta-d-", "alpha-l-", "beta-l-"].iter().filter_map(|a| low.rfind(a)).max()?;
    Some(format!("{}1-amino-1-deoxy-{}e", &core[..k], &core[k..]))
}

/// `…-alpha-D-glucopyranose 1,2,3,6-tetraacetate` → `1,2,3,6-tetra-O-acetyl-…`
fn located_esters(s: &str) -> Option<String> {
    let (sugar, tail) = s.rsplit_once(' ')?;
    let sugar = sugar.trim_end_matches(',');
    let low = sugar.to_ascii_lowercase();
    if !(low.ends_with("pyranose") || low.ends_with("furanose") || low.ends_with("pyranoside") || low.ends_with("furanoside")) {
        return None;
    }
    let (locs, word) = tail.split_once('-')?;
    let n = locs.split(',').filter(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit())).count();
    if n != locs.split(',').count() {
        return None;
    }
    let word = word.to_ascii_lowercase();
    let (m, acyl) = [("acetate", "acetyl"), ("benzoate", "benzoyl")].iter().find_map(|(w, a)| word.strip_suffix(w).map(|m| (m.to_string(), *a)))?;
    let want = ["", "di", "tri", "tetra", "penta", "hexa"].get(n - 1)?;
    if m != *want {
        return None;
    }
    let st = sugar.rfind(' ').map_or(0, |k| k + 1);
    let o = if m.is_empty() { "O-".to_string() } else { format!("{m}-O-") };
    Some(format!("{}{locs}-{o}{acyl}-{}", &sugar[..st], &sugar[st..]))
}

/// 位置のない残基で始まる名前 (`glucopyranosylluteolin`, `mannopyranosyl-d-glucose`): どこに付くか決まらない
fn unplaced_residue(low: &str) -> bool {
    let mut r = low;
    for p in ["alpha-", "beta-", "a-", "b-", "d-", "l-"] {
        r = r.strip_prefix(p).unwrap_or(r);
    }
    let Some(k) = r.find("osyl").filter(|&k| k < 20 && r[..k].bytes().all(|c| c.is_ascii_lowercase())) else { return false };
    let t = &r[k + 4..];
    !(t.is_empty() || t.starts_with(' ') || t.starts_with("-(") || ["benzene", "amin", "oxy", "azide", "methan", "phosph"].iter().any(|w| t.trim_start_matches('-').starts_with(w)))
}

/// `2-(acylamino)glucopyranose` で deoxy がない: OH と並べて付けることになるので読まない
fn amino_without_deoxy(low: &str) -> bool {
    !low.contains("deoxy") && ["gluco", "galacto", "manno"].iter().any(|s| ["amino)", "amino)-", "amino", "amino-", "amido)", "amido-", "amido"].iter().any(|a| low.contains(&format!("{a}{s}pyranos"))))
}

/// 候補: 綴りだけ直したもの、さらに D/L を補ったもの
pub(crate) fn candidates(name: &str) -> Vec<String> {
    if let Some(x) = umbelliferyl(name) {
        let mut out = vec![x.clone()];
        out.extend(candidates(&x));
        return out;
    }
    let low = name.to_ascii_lowercase();
    if !name.is_ascii() || !(low.contains("pyranos") || low.contains("furanos")) || bare_phosphate_word(&low) || unplaced_residue(&low) || amino_without_deoxy(&low) {
        return Vec::new();
    }
    let one = spelling(name);
    let one = located_esters(&one).unwrap_or(one);
    let one = glycosylamine(&one).unwrap_or(one);
    let two = default_series(&one);
    let two = glycosylamine(&two).unwrap_or(two);
    let mut out = vec![one];
    out.push(two);
    out.dedup();
    out.retain(|x| x != name);
    out
}
