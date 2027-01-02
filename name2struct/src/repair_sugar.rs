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
                    Some('\'') => drop.extend((i + 1..c.len()).take_while(|&j| c[j] == '\'')),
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

/// `phenyl beta-D-glucopyranoside tetraacetate` → `phenyl 2,3,4,6-tetra-O-acetyl-beta-D-glucopyranoside`
/// (置換基のない糖で、空いている OH の数と合うとき)
fn peracylated_glycoside(s: &str) -> Option<String> {
    let (h, w) = s.rsplit_once(' ')?;
    let h = h.trim_end_matches(',');
    let (m, n, a) = [("tetraacetate", "tetra", 4, "acetyl"), ("tetrabenzoate", "tetra", 4, "benzoyl"), ("triacetate", "tri", 3, "acetyl"), ("tribenzoate", "tri", 3, "benzoyl")]
        .iter()
        .find(|x| x.0 == w)
        .map(|x| (x.1, x.2, x.3))?;
    let low = h.to_ascii_lowercase();
    let core = low.strip_suffix("ide")?;
    let (ring, stem) = ["pyranos", "furanos"].iter().find_map(|r| {
        let q = core.strip_suffix(r)?;
        ["gluco", "galacto", "manno", "xylo", "arabino", "ribo", "rhamno", "fuco"].iter().find(|st| q.ends_with(**st)).map(|st| (*r, *st))
    })?;
    let locs = free_oxygens(stem, ring);
    if locs.split(',').count() != n {
        return None;
    }
    let pre = &low[..core.len() - ring.len() - stem.len()];
    let cfg = ["alpha-d-", "beta-d-", "alpha-l-", "beta-l-", "d-", "l-"].iter().find(|c| pre.ends_with(**c))?;
    let st = pre.len() - cfg.len();
    let ag = h[..st].trim_end_matches(['-', ' ']);
    // アグリコンは基 (糖の接頭語 `1-azido-1-deoxy` ではない)
    let al = ag.to_ascii_lowercase();
    if st == ag.len() || !(al.ends_with("yl") || al.ends_with("yl)")) || al.contains("osyl") || al.contains("-o-") || al.contains("deoxy") {
        return None;
    }
    Some(format!("{ag} {locs}-{m}-O-{a}-{}", &h[st..]))
}

/// 括弧の外の位置で、`w` の始まりをすべて
fn outside(s: &str, w: &str) -> Vec<usize> {
    let mut d = 0i32;
    let mut at = vec![0i32; s.len() + 1];
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => d += 1,
            ')' | ']' | '}' => d -= 1,
            _ => {}
        }
        at[i] = d;
    }
    s.match_indices(w).map(|x| x.0).filter(|&i| at[i] == 0).collect()
}

/// 1 語に書いた配糖体 `12-mercaptododecyl-beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranoside`,
/// `cholesteryl-6-O-…-glucopyranoside`: アグリコンの後で切る
fn split_aglycone(s: &str) -> Option<String> {
    if s.contains(' ') || !(s.ends_with("pyranoside") || s.ends_with("furanoside")) {
        return None;
    }
    let k = outside(s, "yl-").into_iter().find(|&k| {
        let r = &s[k + 3..];
        let n = r.bytes().take_while(u8::is_ascii_digit).count();
        !s[..k].ends_with("os") && (["alpha-", "beta-", "1-thio-alpha-", "1-thio-beta-"].iter().any(|a| r.starts_with(a)) || n > 0 && r[n..].starts_with("-O-"))
    })?;
    // (`2-O-benzyl-beta-D-…` のように糖の O に付く基ではない)
    if outside(&s[..k], "-O-").len() + outside(&s[..k], "deoxy").len() > 0 {
        return None;
    }
    Some(format!("{} {}", &s[..k + 2], &s[k + 3..]))
}

/// `3-O-(6''-O-galloyl)-beta-D-glucopyranoside` → `3-O-(6-O-galloyl-beta-D-glucopyranoside)`
fn acyl_in_brackets(s: &str) -> Option<String> {
    let k = s.find("-O-(")?;
    let open = k + 3;
    let e = closing(s, open)?;
    let inner = &s[open + 1..e];
    let n = inner.bytes().take_while(u8::is_ascii_digit).count();
    let r = inner[n..].trim_start_matches('\'').strip_prefix("-O-")?;
    let tail = s[e + 1..].strip_prefix('-')?;
    let plain = (tail.starts_with("alpha-") || tail.starts_with("beta-")) && tail.ends_with("pyranoside") && !tail.contains(['(', ' ']);
    (n > 0 && plain && !inner.contains("osyl") && r.ends_with("oyl")).then(|| format!("{}({}-O-{r}-{tail})", &s[..open], &inner[..n]))
}

/// `2,3,4,6-tetra-O-acetyl-N-phenyl-beta-D-galactopyranosylamine` → `(phenyl)[…galactopyranosyl]amine`
fn n_substituted_glycosylamine(s: &str) -> Option<String> {
    let core = s.strip_suffix("amine").filter(|c| c.ends_with("osyl") && c.contains("-O-") && !c.contains(' '))?;
    let n = outside(core, "N-").into_iter().find(|&i| i == 0 || core[..i].ends_with('-'))?;
    let r = &core[n + 2..];
    let e = match r.chars().next()? {
        '(' | '[' => closing(r, 0)? + 1,
        _ => r.find('-')?,
    };
    let (g, rest) = (&r[..e], r[e..].strip_prefix('-')?);
    if g.ends_with("ylidene") || g.ends_with("ylidene)") {
        return None;
    }
    let g = if g.starts_with(['(', '[']) { g.to_string() } else { format!("({g})") };
    Some(format!("{g}[{}{rest}]amine", &core[..n]))
}

/// `a-D-`, `b-d-`, `alpha-d-` → `alpha-D-` など (語か括弧か接頭語の始まりで)
fn anomers(s: &str) -> String {
    let mut t = s.to_string();
    for (a, b) in [("a", "alpha"), ("b", "beta"), ("A", "alpha"), ("B", "beta"), ("alpha", "alpha"), ("beta", "beta")] {
        for side in ["D", "L"] {
            for x in [side.to_string(), side.to_ascii_lowercase()] {
                for lead in ["-", "(", "[", " "] {
                    t = t.replace(&format!("{lead}{a}-{x}-"), &format!("{lead}{b}-{side}-"));
                }
            }
        }
    }
    t
}

/// 綴りだけの直し
fn spelling(s: &str) -> String {
    let mut t = anomers(&upper_o(&lost_hyphens(s)));
    for a in ["p-methoxybenzyl", "p-methoxybenzoyl", "p-nitrobenzoyl", "p-nitrobenzyl", "p-chlorobenzoyl", "p-chlorobenzyl", "p-bromobenzoyl"] {
        t = t.replace(&format!("-O-{a}-"), &format!("-O-(4-{})-", &a[2..]));
    }
    for a in ["trans-p-coumaroyl", "E-p-coumaroyl", "(E)-p-coumaroyl", "trans-caffeoyl", "E-caffeoyl", "(E)-caffeoyl", "trans-feruloyl", "E-feruloyl", "(E)-feruloyl", "trans-cinnamoyl", "(E)-cinnamoyl"] {
        t = t.replace(a, a.trim_start_matches("trans-").trim_start_matches("E-").trim_start_matches("(E)-"));
    }
    for side in ["D", "L"] {
        for a in ["alpha-", "beta-", ""] {
            for c in ["gluco", "galacto", "manno"] {
                for (th, r) in [("-", "pyranoside"), ("-1-", "pyranoside"), ("-", "furanoside"), ("-", "pyranose")] {
                    t = t.replace(&format!("{a}{side}{th}thio{c}{r}"), &format!("1-thio-{a}{side}-{c}{r}"));
                }
            }
        }
    }
    // 糖だけの `beta-D-galactopyranoside pentaacetate`
    for w in ["pentaacetate", "pentabenzoate"] {
        if let Some(h) = t.strip_suffix(w).and_then(|h| h.strip_suffix("pyranoside ")).filter(|h| !h.contains(' ') && h.len() < 20) {
            t = format!("{h}pyranose {w}");
        }
    }
    t = peracylated_glycoside(&t).unwrap_or(t);
    for (a, b) in [
        ("-4,6-(4-methoxybenzylidene)-", "-4,6-O-(4-methoxybenzylidene)-"), (" 4,6-(4-methoxybenzylidene)-", " 4,6-O-(4-methoxybenzylidene)-"),
        ("desoxy", "deoxy"), ("glucuronopyranos", "glucopyranuronos"), ("galacturonopyranos", "galactopyranuronos"),
        ("osyl amine", "osylamine"), ("cholesteryl", "cholest-5-en-3beta-yl"), ("Cholesteryl", "cholest-5-en-3beta-yl"),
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
    for f in [acyl_in_brackets, split_aglycone, n_substituted_glycosylamine] {
        t = f(&t).unwrap_or(t);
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

/// `…oside` で終わる名前が、ばらばらの中性分子の混合物に読まれていない
/// (`…-28-oic acid 3beta-O-…glucuronopyranoside`)
pub(crate) fn one_compound(name: &str, r: &crate::ParseResult) -> bool {
    let c = &r.structure.components;
    c.len() <= 1 || c.iter().any(|x| x.charge() != 0) || name.contains(';') || !name.to_ascii_lowercase().ends_with("oside")
}

/// ウロン酸の配糖体のエステルと陰イオンを `…uronic acid methyl ester` の形にする:
/// `phenyl methyl beta-D-glucopyranosiduronate`, `methyl (phenyl beta-D-glucopyranosid)uronate`,
/// `methyl 2,3,4-tri-O-acetyl-alpha-D-glucopyranosyluronate bromide`, `phenyl beta-D-glucopyranosiduronate` (陰イオン)
fn uronates(name: &str) -> Option<String> {
    const ESTER: &[&str] = &["methyl", "ethyl", "benzyl", "allyl", "tert-butyl", "propan-2-yl", "isopropyl"];
    let low = name.to_ascii_lowercase();
    // ハロゲン化グリコシル
    for (h, x) in [("bromide", "bromo"), ("chloride", "chloro"), ("fluoride", "fluoro"), ("azide", "azido")] {
        let Some(b) = low.strip_suffix(h).and_then(|b| b.strip_suffix("osyluronate ")) else { continue };
        let (e, sugar) = name[..b.len()].split_once(' ')?;
        if !ESTER.contains(&e.to_ascii_lowercase().as_str()) || sugar.contains(' ') {
            return None;
        }
        return Some(format!("1-{x}-1-deoxy-{sugar}uronic acid {} ester", e.to_ascii_lowercase()));
    }
    // `methyl (phenyl …pyranosid)uronate`
    if let Some(b) = low.strip_suffix("osid)uronate") {
        let (e, r) = name[..b.len()].split_once(' ')?;
        let r = r.strip_prefix('(')?;
        return ESTER.contains(&e.to_ascii_lowercase().as_str()).then(|| format!("{r}osiduronic acid {} ester", e.to_ascii_lowercase()));
    }
    let b = low.strip_suffix("uronate")?;
    let body = &name[..b.len()];
    let spaces: Vec<usize> = outside(body, " ");
    let sugar = &body[spaces.last().map_or(0, |k| k + 1)..];
    // (6-O の基はエステル: 陰イオンではない)
    if !(sugar.contains("pyran") || sugar.contains("furan")) || sugar.contains("6-O-") || sugar.contains("O6-") {
        return None;
    }
    let mut w: Vec<&str> = Vec::new();
    let mut st = 0;
    for &k in &spaces {
        w.push(&body[st..k]);
        st = k + 1;
    }
    let is_ester = |x: &str| ESTER.contains(&x.to_ascii_lowercase().as_str());
    if b.ends_with("osid") {
        return match w.as_slice() {
            [d] if d.eq_ignore_ascii_case("dimethyl") => Some(format!("methyl {sugar}uronic acid methyl ester")),
            [d] if d.eq_ignore_ascii_case("diethyl") => Some(format!("ethyl {sugar}uronic acid ethyl ester")),
            [a] => Some(format!("{a} {sugar}uronic acid, ion(1-)")),
            // アグリコンとエステルの基はアルファベット順: アルキルの方がエステル
            [a, e] if is_ester(e) && !is_ester(a) => Some(format!("{a} {sugar}uronic acid {} ester", e.to_ascii_lowercase())),
            [e, a] if is_ester(e) && !is_ester(a) => Some(format!("{a} {sugar}uronic acid {} ester", e.to_ascii_lowercase())),
            _ => None,
        };
    }
    match w.as_slice() {
        [e] if is_ester(e) => Some(format!("{sugar}uronic acid {} ester", e.to_ascii_lowercase())),
        [] => Some(format!("{sugar}uronic acid, ion(1-)")),
        _ => None,
    }
}

/// 二糖の配糖体 `dodecyl beta-D-maltoside` → `dodecyl 4-O-(alpha-D-glucopyranosyl)-beta-D-glucopyranoside`
fn disaccharides(name: &str) -> Option<String> {
    const TABLE: &[(&str, &str, &str)] = &[
        ("isomalto", "6-O-(alpha-D-glucopyranosyl)-", "gluco"), ("maltotri", "4-O-[4-O-(alpha-D-glucopyranosyl)-alpha-D-glucopyranosyl]-", "gluco"),
        ("malto", "4-O-(alpha-D-glucopyranosyl)-", "gluco"), ("cellobi", "4-O-(beta-D-glucopyranosyl)-", "gluco"),
        ("lacto", "4-O-(beta-D-galactopyranosyl)-", "gluco"), ("gentiobi", "6-O-(beta-D-glucopyranosyl)-", "gluco"),
        ("melibi", "6-O-(alpha-D-galactopyranosyl)-", "gluco"), ("laminaribi", "3-O-(beta-D-glucopyranosyl)-", "gluco"),
        ("nigero", "3-O-(alpha-D-glucopyranosyl)-", "gluco"), ("sophoro", "2-O-(beta-D-glucopyranosyl)-", "gluco"),
        ("rutino", "6-O-(alpha-L-rhamnopyranosyl)-", "gluco"), ("neohesperido", "2-O-(alpha-L-rhamnopyranosyl)-", "gluco"),
        ("xylobi", "4-O-(beta-D-xylopyranosyl)-", "xylo"),
    ];
    let low = name.to_ascii_lowercase();
    // 語の最後 (アグリコンの基の後)
    let core = low.strip_suffix("side")?;
    let core = core.strip_suffix("pyrano").unwrap_or(core);
    let core = core.strip_suffix('o').unwrap_or(core);
    let (w, pre, stem) = TABLE.iter().find(|t| core.ends_with(t.0.trim_end_matches('o')))?;
    let k = core.len() - w.trim_end_matches('o').len();
    let mut h = &name[..k];
    for d in ["D-", "d-"] {
        h = h.strip_suffix(d).unwrap_or(h);
    }
    let mut an = "beta";
    for (a, x) in [("alpha-", "alpha"), ("beta-", "beta"), ("a-", "alpha"), ("b-", "beta")] {
        if let Some(r) = h.strip_suffix(a).filter(|r| r.ends_with([' ', '-'])) {
            (h, an) = (r, x);
            break;
        }
    }
    let (ag, thio) = match h.strip_suffix("1-thio-") {
        Some(r) => (r, "1-thio-"),
        None => (h, ""),
    };
    let ag = ag.trim_end_matches([' ', '-']);
    // (`thiooctyl-maltoside` の S はグリコシドの O の代わり、`betulin-3-yl` は OH を除いた基: どちらも字面では誤る)
    let al = ag.to_ascii_lowercase();
    if al.starts_with("thio") || al.contains("betulin") {
        return None;
    }
    (ag.len() < h.len() && (ag.ends_with("yl") || ag.ends_with("yl)"))).then(|| format!("{ag} {pre}{thio}{an}-D-{stem}pyranoside"))
}

/// 不飽和の糖 `2,3-dideoxy-alpha-D-erythro-hex-2-enopyranosyl`, `4-deoxy-alpha-L-threo-hex-4-enopyranosyluronic acid` を
/// 語彙の名前にする (位置の deoxy は環の形に含まれるので外す)
fn enopyranoses(s: &str) -> Option<String> {
    let mut t = s.replace("betal-threo-", "beta-L-threo-").replace("alphal-threo-", "alpha-L-threo-");
    // `4-(4-deoxy-alpha-L-threo-…)-2-acetamido-2-deoxy-D-galactose`: 二糖の結合の O が書かれていない
    for n in ["3", "4"] {
        for lead in ["", "-"] {
            let w = format!("{lead}{n}-(4-deoxy-alpha-L-threo-hex-4-eno");
            if t.starts_with(&w) || !lead.is_empty() {
                t = t.replacen(&w, &format!("{lead}{n}-O-(4-deoxy-alpha-L-threo-hex-4-eno"), 1);
            }
        }
    }
    for (a, b) in [("erythrohex-", "erythro-hex-"), ("threohex-", "threo-hex-"), ("enopyranosyl uronic acid", "enopyranosyluronic acid"), ("enopyranosyluronic acid", "enopyranuronosyl")] {
        t = t.replace(a, b);
    }
    t = t.replace("pent-2-eno-furan", "pent-2-enofuran");
    let mut n = 0;
    for (w, to, drop) in [("erythro-hex-2-eno", "eryhexeno", 2u8), ("threo-hex-2-eno", "thrhexeno", 2), ("L-threo-hex-4-eno", "L-duahexeno", 4), ("glycero-pent-2-eno", "glypenteno", 2)] {
        let ring = if to == "glypenteno" { "furan" } else { "pyran" };
        while let Some(k) = t.find(&format!("{w}{ring}")) {
            // ウロン酸でない 4-エンは別の環
            if drop == 4 && !t[k..].starts_with(&format!("{w}pyranosiduron")) && !t[k..].starts_with(&format!("{w}pyranuron")) {
                return None;
            }
            // この残基の deoxy の語 (同じ括弧の中の、直前のもの)
            let (pats, new): (&[&str], &[&str]) = if drop == 2 { (&["2,3-dideoxy-", "2,3,6-trideoxy-", "2,3,4-trideoxy-", "2,3,5-trideoxy-"], &["", "6-deoxy-", "4-deoxy-", "5-deoxy-"]) } else { (&["4-deoxy-"], &[""]) };
            let hit = pats.iter().zip(new).filter_map(|(p, q)| t[..k].rfind(p).map(|i| (i, *p, *q))).max();
            t.replace_range(k..k + w.len(), to);
            match hit {
                Some((i, p, q)) => t.replace_range(i..i + p.len(), q),
                // (`4,6-O-benzylidene-alpha-D-erythro-hex-2-enopyranoside` と deoxy を書かないものもある)
                None if drop == 2 => {}
                None => return None,
            }
            n += 1;
        }
    }
    (n > 0).then_some(t)
}

/// アスパラギンの窒素の書き方 `Nomega-(…)`, `2N-Fmoc-4N-(…)` を `N4-`, `N2-` にする
fn asparagine_nitrogens(s: &str) -> Option<String> {
    let low = s.to_ascii_lowercase();
    if !low.contains("asparagine") || !low.contains("anosyl)-") {
        return None;
    }
    let mut t = s.to_string();
    for (a, b) in [("N-omega-(", "N4-("), ("Nomega-(", "N4-("), ("-4N-(", "-N4-("), ("-N-a-", "-N2-"), ("-N-alpha-", "-N2-"), ("-Nalpha-", "-N2-")] {
        t = t.replacen(a, b, 1);
    }
    if let Some(r) = t.strip_prefix("2N-") {
        t = format!("N2-{r}");
    }
    (t != s).then_some(t)
}

/// 糖アミノ酸 `2-acetamido-2-deoxy-alpha-D-galactopyranosyl-(N-Fmoc)-L-threonine tert-butyl ester`
/// → `N-Fmoc-O-(…galactopyranosyl)-L-threonine tert-butyl ester` (Ser, Thr, Tyr は O、Asn は側鎖の N)
fn glycosyl_amino_acids(s: &str) -> Option<String> {
    const ACIDS: &[(&str, &str)] = &[("serine", "O"), ("threonine", "O"), ("tyrosine", "O"), ("asparagine", "N4")];
    let low = s.to_ascii_lowercase();
    let (k, len) = ["pyranosyl", "furanosyl"].iter().filter_map(|w| outside(&low, w).last().map(|&k| (k, w.len()))).max()?;
    let (sugar, rest) = s.split_at(k + len);
    // 糖は 1 語で、名前の先頭から始まる
    if sugar.contains(' ') || sugar.starts_with("O-") || sugar.starts_with("N-") || sugar.starts_with('(') {
        return None;
    }
    let mut r = rest.strip_prefix([' ', '-'])?;
    let mut guard = None;
    for g in ["Fmoc", "Boc", "Cbz", "Z", "acetyl"] {
        for w in [format!("(N-{g})-"), format!("(N2-{g})-"), format!("(Nalpha-{g})-"), format!("N-{g}-"), format!("N2-{g}-"), format!("N-(N-{g})-"), format!("{g}-")] {
            if let Some(x) = r.strip_prefix(w.as_str()) {
                (r, guard) = (x, Some(g));
            }
        }
    }
    let (acid, tail) = r.split_once(' ').map_or((r, ""), |(a, t)| (a, t));
    let base = ["L-", "D-", "DL-"].iter().find_map(|c| acid.strip_prefix(c)).unwrap_or(acid).to_ascii_lowercase();
    let (_, at) = ACIDS.iter().find(|a| a.0 == base)?;
    if !tail.is_empty() && !tail.to_ascii_lowercase().ends_with("ester") {
        return None;
    }
    let guard = match guard {
        Some(g) if *at == "N4" => format!("N2-{g}-"),
        Some(g) => format!("N-{g}-"),
        None => String::new(),
    };
    Some(format!("{guard}{at}-({sugar})-{r}"))
}

/// `… acid 3-O-…pyranoside` が酸と糖の混合物に読まれていない
pub(crate) fn one_glycoside(name: &str, r: &crate::ParseResult) -> bool {
    let low = name.to_ascii_lowercase();
    !(low.ends_with("pyranoside") && (low.contains(" acid 3") || low.contains("cucurbitacin")) && low.contains("-o-")) || one_compound(name, r)
}

/// `2-4-6-tri-O-`, `4-6-O-benzylidene` → `2,4,6-tri-O-`, `4,6-O-benzylidene`
fn hyphenated_locants(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        let starts = b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'-' | b' ' | b'(' | b'['));
        if starts {
            // 1 桁の位置がハイフンでつながっている範囲
            let mut e = i + 1;
            while e + 1 < s.len() && matches!(b[e], b'-' | b',') && b[e + 1].is_ascii_digit() {
                e += 2;
            }
            let n = (e - i).div_ceil(2);
            let rest = &s[e..];
            let want = match n {
                2 => rest.starts_with("-di-O-") || rest.starts_with("-O-benzylidene") || rest.starts_with("-O-isopropylidene"),
                3 => rest.starts_with("-tri-O-"),
                4 => rest.starts_with("-tetra-O-"),
                _ => false,
            };
            if want {
                out.push_str(&s[i..e].replace('-', ","));
                i = e;
                continue;
            }
        }
        let c = s[i..].chars().next().unwrap_or(' ');
        out.push(c);
        i += c.len_utf8();
    }
    out
}

/// ウロン酸の残基の書き方をそろえる:
/// `3-O-(beta-D-glucopyranosyluronic acid)-`, `6-O-(methyl 2,3,4-tri-O-methyl-…-glucopyranosyluronate)-` (エステル)、
/// `sodium … 3-O-(beta-D-glucopyranosyluronate)-…` (塩)、`…pyranoside uronic acid`
fn uronosyl_words(name: &str) -> Option<String> {
    if !name.is_ascii() || !name.contains("uron") || name.contains("hex-4-en") || name.contains("hex-2-en") || name.starts_with("acetamido-") {
        return None;
    }
    let mut s = name.to_string();
    for (a, b) in [
        ("anosyl uron", "anosyluron"), ("anoside uron", "anosiduron"), ("anosideuron", "anosiduron"), ("anosid uron", "anosiduron"),
        ("anosyluronosyl", "anuronosyl"), ("anosyloxyuronic acid", "anuronosyloxy"),
    ] {
        s = s.replace(a, b);
    }
    if let Some(b) = s.strip_suffix("anosyluronic acid") {
        // (基ではなく酸そのもの)
        if b.contains("onato") {
            return None;
        }
        s = format!("{b}anuronic acid");
    }
    s = s.replace("anosyluronic acid", "anuronosyl");
    // 括弧に入った、または鎖の中の `…osyluronate`
    let mut ions = 0;
    while let Some(k) = ["anosyluronate)", "anosyluronate]", "anosyluronate-("].iter().filter_map(|w| s.find(w)).min() {
        s.replace_range(k..k + "anosyluronate".len(), "anuronosyl");
        // この残基を囲む括弧の先頭
        let mut d = 0i32;
        let open = s[..k].char_indices().rev().find(|&(_, c)| {
            match c {
                ')' | ']' | '}' => d += 1,
                '(' | '[' | '{' => d -= 1,
                _ => {}
            }
            d < 0
        }).map(|x| x.0);
        let st = open.map_or(0, |o| o + 1);
        let ester = ["methyl ", "ethyl ", "methyl-", "benzyl ", "Methyl "].iter().find(|e| s[st..].starts_with(**e) && !s[st + e.len()..k].contains(' '));
        match ester {
            Some(e) => {
                let g = e.trim_end_matches([' ', '-']).to_ascii_lowercase();
                s.replace_range(st..st + e.len(), &format!("6-O-{g}-"));
            }
            None => ions += 1,
        }
    }
    if ions > 0 {
        if s.contains("onato") || s.contains("uronate") {
            return None;
        }
        let low = s.to_ascii_lowercase();
        let cat = [("sodium ", 1, "sodium"), ("disodium ", 2, "disodium"), ("potassium ", 1, "potassium"), ("dipotassium ", 2, "dipotassium")].iter().find(|c| low.starts_with(c.0)).copied();
        s = match cat {
            Some((w, n, c)) if n == ions => format!("{} {c} salt", &s[w.len()..]),
            None if ions == 1 && !low.ends_with(" salt") => format!("{s}, ion(1-)"),
            _ => return None,
        };
    }
    // `sodium hexyl alpha-D-galactopyranosiduronate`
    if let Some(b) = s.strip_suffix("anosiduronate").and_then(|b| b.strip_prefix("sodium ").or_else(|| b.strip_prefix("Sodium "))) {
        if outside(b, " ").len() == 1 {
            s = format!("{b}anosiduronic acid sodium salt");
        }
    }
    (s != name).then(|| unprimed(&s))
}

/// 糖ヌクレオチドの CAS 名 `Uridine 5'-(trihydrogen diphosphate), P'-alpha-D-glucopyranosyl ester, disodium salt`
fn nucleotide_sugar(name: &str) -> Option<String> {
    let mut s = name.to_string();
    for (a, b) in [("5a(2)", "5'"), ("Pa(2)", "P'"), ("I+/--", "alpha-"), ("I(2)-", "beta-"), ("|A-L-", "L-"), ("|A-", "alpha-"), ("p'-", "P'-"), (" (9CI)", ""), ("Trihydrogen", "trihydrogen"), ("diphosphate) P'", "diphosphate), P'")] {
        s = s.replace(a, b);
    }
    let (base, rest) = s.split_once("5'-(trihydrogen diphosphate),")?;
    let base = base.trim_end().to_ascii_lowercase();
    if !["uridine", "guanosine", "adenosine", "cytidine", "thymidine", "inosine"].contains(&base.as_str()) {
        return None;
    }
    let (sugar, salt) = rest.split_once(" ester").or_else(|| rest.split_once(" Ester"))?;
    let sugar = sugar.trim_start();
    // (`|A` は α か β か分からないが、天然の糖ヌクレオチドは D の糖が α)
    let (sub, sugar) = match sugar.split_once("P'-") {
        Some((a, g)) => (a.trim_end(), g),
        None => ("", sugar.strip_prefix("mono-").or_else(|| sugar.strip_prefix("mono").filter(|r| r.starts_with(['[', '('])))?),
    };
    if !(sub.is_empty() || sub.ends_with("-,")) {
        return None;
    }
    let sugar = match sugar.chars().next()? {
        '(' | '[' if closing(sugar, 0) == Some(sugar.len() - 1) => &sugar[1..sugar.len() - 1],
        _ => sugar,
    };
    if !sugar.ends_with("osyl") || sugar.contains("osyl-") || sugar.contains("with ") || !sugar.contains("deoxy") && ["azido", "amino", "fluoro"].iter().any(|w| sugar.contains(w)) {
        return None;
    }
    let salt = salt.trim_start_matches([',', ' ']);
    let salt = match salt {
        "" => "",
        "sodium salt (1:2)" | "disodium salt" => " disodium salt",
        "potassium salt (1:2)" | "dipotassium salt" => " dipotassium salt",
        "sodium salt" | "monosodium salt" => " sodium salt",
        "ammonium salt (1:2)" | "diammonium salt" => " diammonium salt",
        _ => return None,
    };
    let sub = sub.trim_end_matches(',');
    Some(format!("{sub}5'-O-[({{[({sugar})oxy](hydroxy)phosphoryl}}oxy)(hydroxy)phosphoryl]{base}{salt}"))
}

/// N4 にアシル基・アルキル基をもつシトシンのヌクレオシド:
/// `N4-benzoyl-1-(…)cytosine`, `1-(…)-N4-acetylcytosine`, `Cytosine, 1-…-N(sup 4)-lauroyl-` → `4-[(benzoyl)amino]-1-(…)pyrimidin-2-one`
fn cytosine_n4(name: &str) -> Option<String> {
    const N4: &[&str] = &["N4-", "4-N-", "N(4)-", "N(sup 4)-", "N^4-", "N-"];
    let low = name.to_ascii_lowercase();
    if !low.contains("anosyl") {
        return None;
    }
    let build = |g: &str, rest: &str| {
        // (二酸のアシル基は環状イミドに読まれる)
        let diacid = ["succinyl", "glutaryl", "maleyl", "phthaloyl", "adipoyl"].iter().any(|w| g.eq_ignore_ascii_case(w));
        let plain = !diacid && !g.is_empty() && !g.contains(' ') && (g.ends_with("yl") || g.ends_with(')') || g.ends_with(']')) && outside(g, "osyl").is_empty();
        plain.then(|| format!("4-[({g})amino]-{rest}pyrimidin-2-one"))
    };
    if let Some(r) = name.strip_prefix("Cytosine, ") {
        let (rest, g, n) = N4.iter().find_map(|n| outside(r, &format!("-{n}")).first().map(|&k| (&r[..k], &r[k + 1 + n.len()..], n)))?;
        // (どの窒素か書かれていないものは読まない)
        return if *n == "N-" { None } else { build(g.strip_suffix('-')?, rest) };
    }
    let core = &name[..low.strip_suffix("cytosine")?.len()];
    if let Some(r) = N4.iter().find_map(|n| core.strip_prefix(n)) {
        let k = *outside(r, "-1-").first()?;
        return build(&r[..k], &r[k + 1..]);
    }
    let (k, n) = N4.iter().take(5).find_map(|n| outside(core, &format!("-{n}")).last().map(|&k| (k, n)))?;
    core[..k].ends_with([')', ']', 'l']).then_some(())?;
    build(&core[k + 1 + n.len()..], &core[..k])
}

/// 糖のエステルの語 `4,6-diacetate 2-benzoate`, `2,3-dibenzoate 4-p-toluenesulfonate` → `4,6-di-O-(acetyl)-2-O-(benzoyl)-`
fn ester_prefixes(words: &str) -> Option<String> {
    const ACYL: &[(&str, &str)] = &[
        ("trifluoroacetate", "trifluoroacetyl"), ("acetate", "acetyl"), ("4-nitrobenzoate", "4-nitrobenzoyl"), ("p-nitrobenzoate", "4-nitrobenzoyl"), ("4-methylbenzoate", "4-methylbenzoyl"), ("4-chlorobenzoate", "4-chlorobenzoyl"),
        ("4-hydroxybenzoate", "4-hydroxybenzoyl"), ("benzoate", "benzoyl"), ("trifluoromethanesulfonate", "trifluoromethanesulfonyl"), ("methanesulfonate", "methanesulfonyl"),
        ("4-methylbenzenesulfonate", "4-methylbenzenesulfonyl"), ("p-toluenesulfonate", "4-methylbenzenesulfonyl"), ("2-methylpropanoate", "2-methylpropanoyl"), ("2,2-dimethylpropanoate", "2,2-dimethylpropanoyl"),
        ("pivalate", "2,2-dimethylpropanoyl"), ("propanoate", "propanoyl"), ("butanoate", "butanoyl"), ("hexadecanoate", "hexadecanoyl"), ("octadecanoate", "octadecanoyl"), ("dodecanoate", "dodecanoyl"),
        ("(9z)-9-octadecenoate", "(9Z)-octadec-9-enoyl"), ("oleate", "(9Z)-octadec-9-enoyl"), ("stearate", "octadecanoyl"), ("palmitate", "hexadecanoyl"),
    ];
    let mut out = String::new();
    let mut used: Vec<u8> = Vec::new();
    for w in words.split(' ') {
        let low = w.to_ascii_lowercase();
        let (locs, r) = low.split_once('-')?;
        let n = locs.split(',').count();
        for l in locs.split(',') {
            let &[c] = l.as_bytes() else { return None };
            if !(b'2'..=b'9').contains(&c) || used.contains(&c) {
                return None;
            }
            used.push(c);
        }
        let (m, full) = match n {
            1 => (["", ""], ""),
            2 => (["di", "bis"], "di-"),
            3 => (["tri", "tris"], "tri-"),
            4 => (["tetra", "tetrakis"], "tetra-"),
            5 => (["penta", "pentakis"], "penta-"),
            _ => return None,
        };
        let acid = m.iter().filter_map(|m| r.strip_prefix(m)).find_map(|r| {
            let r = r.strip_prefix('-').unwrap_or(r);
            let r = r.strip_prefix('(').and_then(|x| x.strip_suffix(')')).filter(|x| !x.contains([')', '('])).unwrap_or(r);
            ACYL.iter().find(|a| a.0 == r)
        })?;
        out.push_str(&format!("{locs}-{full}O-({})-", acid.1));
    }
    (!out.is_empty()).then_some(out)
}

/// CAS の倒置形で、語彙の規則では読めない並び:
/// `Glucopyranoside, methyl, 2,3-dibenzoate, alpha-D-`, `a-D-Mannopyranoside,phenyl 1-thio-,2,3,4-tribenzoate`,
/// `b-D-Glucopyranoside, phenylmethyl2-(acetylamino)-2-deoxy-`
fn inverted_oside(name: &str) -> Option<String> {
    let mut s = name.to_string();
    for (a, b) in [("I(2)-", "beta-"), ("I+/--", "alpha-"), ("(9CI)", ""), ("(ester)", "")] {
        s = s.replace(a, b);
    }
    let s = s.trim_end();
    let c = *outside(s, ",").iter().find(|&&k| s[..k].to_ascii_lowercase().ends_with("oside"))?;
    let head = s[..c].to_ascii_lowercase();
    if head.contains([' ', '(', '[', ',']) || !(head.ends_with("pyranoside") || head.ends_with("furanoside")) {
        return None;
    }
    // 括弧の外のコンマで、位置番号の中でないもの
    let rest = &s[c + 1..];
    let mut seg: Vec<&str> = Vec::new();
    let mut from = 0;
    for k in outside(rest, ",") {
        let (a, b) = (rest[..k].chars().next_back(), rest[k + 1..].chars().next());
        if !(a.is_some_and(|c| c.is_ascii_digit()) && b.is_some_and(|c| c.is_ascii_digit())) {
            seg.push(rest[from..k].trim());
            from = k + 1;
        }
    }
    seg.push(rest[from..].trim());
    seg.retain(|x| !x.is_empty());
    // 末尾のアノマーと系列
    let (mut anomer, mut series) = ("", "");
    let mut stem = head.as_str();
    for (a, x) in [("alpha-", "alpha-"), ("beta-", "beta-"), ("a-", "alpha-"), ("b-", "beta-")] {
        if let Some(r) = stem.strip_prefix(a) {
            (anomer, stem) = (x, r);
            break;
        }
    }
    for (a, x) in [("d-", "D-"), ("l-", "L-")] {
        if let Some(r) = stem.strip_prefix(a) {
            (series, stem) = (x, r);
            break;
        }
    }
    if let Some(l) = seg.last().map(|l| l.to_ascii_lowercase()) {
        let (a, r) = if let Some(r) = l.strip_prefix("alpha-") { ("alpha-", r) } else if let Some(r) = l.strip_prefix("beta-") { ("beta-", r) } else { ("", l.as_str()) };
        let d = match r {
            "d-" | "d" => "D-",
            "l-" | "l" => "L-",
            "" if !a.is_empty() => "",
            _ => "?",
        };
        if d != "?" {
            if !a.is_empty() && !anomer.is_empty() || !d.is_empty() && !series.is_empty() {
                return None;
            }
            if !a.is_empty() {
                anomer = a;
            }
            if !d.is_empty() {
                series = d;
            }
            seg.pop();
        }
    }
    if series.is_empty() {
        series = if stem.starts_with("rhamno") || stem.starts_with("fuco") { "L-" } else { "D-" };
    }
    let first = seg.first()?.to_string();
    // `phenylmethyl2-(acetylamino)-`
    let first = match outside(&first, "yl").into_iter().find(|&k| first[k + 2..].starts_with(|c: char| c.is_ascii_digit())) {
        Some(k) if !first.contains(' ') => format!("{} {}", &first[..k + 2], &first[k + 2..]),
        _ => first,
    };
    let sp = outside(&first, " ");
    let (ag, mods) = match sp.as_slice() {
        [] => (first.as_str(), ""),
        [k] => (&first[..*k], &first[k + 1..]),
        _ => return None,
    };
    if !(ag.ends_with("yl") || ag.ends_with("yl)")) || !(mods.is_empty() || mods.ends_with('-')) || mods.ends_with("bis-") || mods.ends_with("tris-") {
        return None;
    }
    let (esters, word) = match &seg[1..] {
        [] => (String::new(), String::new()),
        [e] => match ester_prefixes(e) {
            Some(x) => (x, String::new()),
            // (S や N に付くエステルの語は読まれず、酸の混合物になる)
            None if !["4-thio", "5-thio", "6-thio", "amino"].iter().any(|w| mods.contains(w))
                && ["tetra", "tri", "di", "penta", "hexa"].iter().filter_map(|m| e.strip_prefix(m)).any(|a| matches!(a, "acetate" | "benzoate" | "methanesulfonate")) => (String::new(), format!(" {e}")),
            None => return None,
        },
        _ => return None,
    };
    // アノマーの書かれていない `Glucopyranoside, ethyl` は語彙の規則 (β) にまかせる
    if anomer.is_empty() && mods.is_empty() && seg.len() == 1 && name.contains("oside, ") {
        return None;
    }
    Some(format!("{ag} {esters}{mods}{anomer}{series}{stem}{word}"))
}

/// 普通の並びで、エステルの語が 2 つ以上あるか、酢酸・安息香酸以外のもの
/// `methyl alpha-D-glucopyranoside 3-benzoate 2,6-bis(4-methylbenzenesulfonate)`
fn mixed_esters(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let k = ["pyranoside ", "furanoside "].iter().filter_map(|w| low.find(w).map(|k| k + w.len())).min()?;
    let pre = ester_prefixes(name[k..].trim_start_matches(','))?;
    let sugar = name[..k].trim_end();
    let st = *outside(sugar, " ").last()? + 1;
    Some(format!("{}{pre}{}", &sugar[..st], &sugar[st..]))
}

/// 名前の中のトリテルペンの慣用名 1 つ (位置、語、系統名)
fn triterpene(low: &str) -> Option<(usize, &'static str, &'static str)> {
    crate::normalize::STEROID_TRIVIAL
        .iter()
        .filter(|t| ["olean-", "oleana-", "urs-", "ursa-", "lup-", "card-", "carda-", "bufa-", "cucurbita-"].iter().any(|p| t.1.contains(p)))
        .filter_map(|t| {
            let mut at = low.match_indices(t.0).filter(|(i, w)| !low.as_bytes().get(i + w.len()).is_some_and(|c| c.is_ascii_alphanumeric()));
            let (i, _) = at.next()?;
            at.next().is_none().then_some((i, t.0, t.1))
        })
        .max_by_key(|t| t.1.len())
}

/// `3beta,16alpha-dihydroxyolean-…` → (`3beta,16alpha`, `3,16-dihydroxyolean-…`): 糖の記述子と混ざらないように分ける
fn descriptor_block(sys: &str) -> (String, String) {
    use crate::AfterLast as _;
    let (mut block, mut plain) = (Vec::new(), String::new());
    let mut r = sys;
    // 先頭の `(23E)-`, `(3beta,13alpha)-`
    if let Some(k) = r.find(")-").filter(|_| r.starts_with('(')) {
        block.push(&r[1..k]);
        r = &r[k + 2..];
    }
    // 母体の直前の `5beta-`, `18alpha,19alpha-`: 接頭語の位置ではない
    let hydrogens = ["card-", "carda-", "bufa-", "urs-", "ursa-", "olean-", "lup-"].iter().find_map(|p| {
        let e = r.find(p).filter(|&e| r[..e].ends_with("alpha-") || r[..e].ends_with("beta-"))?;
        Some((r[..e - 1].after_last(|c: char| !(c.is_ascii_alphanumeric() || c == ',')), e))
    });
    let (front, own, back) = match hydrogens {
        Some((st, e)) => (&r[..st], &r[st..e - 1], &r[e..]),
        None => (r, "", ""),
    };
    r = front;
    while let Some(k) = ["alpha", "beta"].iter().filter_map(|g| r.find(g)).min() {
        let st = r[..k].after_last(|c: char| !c.is_ascii_digit());
        let e = k + if r[k..].starts_with("alpha") { 5 } else { 4 };
        block.push(&r[st..e]);
        plain.push_str(&r[..k]);
        r = &r[e..];
    }
    plain.push_str(r);
    if !back.is_empty() {
        block.push(own);
        let (more, rest) = descriptor_block(back);
        if plain.ends_with(|c: char| c == '-') && !plain.ends_with("-3-") {
            plain.pop();
        }
        plain.push_str(&rest);
        if !more.is_empty() {
            return (format!("{},{more}", block.join(",")), plain);
        }
    }
    (block.join(","), plain)
}

/// 誘導体の番号を持たない天然物: 名前全体が一致したときだけ、母体の表の見出しに置き換える
pub(crate) const NATURAL: &[(&str, &str)] = &[
    ("11-azaartemisinin", "oneoneazaartemisna"),
    ("9-epiartemisinin", "nineepiartemisna"),
    ("alpha-dihydroartemisinin", "alphadihydroartemisna"),
    ("artemisinin b", "artemisnab"),
    ("artemisinin g", "artemisnag"),
    ("dehydroandrographolide", "dehydroandrographlid"),
    ("deoxoartemisinin", "deoxoartemisna"),
    ("deoxyandrographolide", "deoxyandrographlid"),
    ("deoxyartemisinin", "deoxyartemisna"),
    ("gibberellin a1", "gibberellinaone"),
    ("gibberellin a10", "gibberellinaonezero"),
    ("gibberellin a111", "gibberellinaoneoneone"),
    ("gibberellin a118", "gibberellinaoneoneeight"),
    ("gibberellin a12", "gibberellinaonetwo"),
    ("gibberellin a13", "gibberellinaonethree"),
    ("gibberellin a15", "gibberellinaonefive"),
    ("gibberellin a17", "gibberellinaoneseven"),
    ("gibberellin a18", "gibberellinaoneeight"),
    ("gibberellin a19", "gibberellinaonenine"),
    ("gibberellin a2", "gibberellinatwo"),
    ("gibberellin a20", "gibberellinatwozero"),
    ("gibberellin a21", "gibberellinatwoone"),
    ("gibberellin a24", "gibberellinatwofour"),
    ("gibberellin a25", "gibberellinatwofive"),
    ("gibberellin a28", "gibberellinatwoeight"),
    ("gibberellin a29", "gibberellinatwonine"),
    ("gibberellin a32", "gibberellinathreetwo"),
    ("gibberellin a34", "gibberellinathreefour"),
    ("gibberellin a36", "gibberellinathreesix"),
    ("gibberellin a37", "gibberellinathreeseven"),
    ("gibberellin a4", "gibberellinafour"),
    ("gibberellin a40", "gibberellinafourzero"),
    ("gibberellin a43", "gibberellinafourthree"),
    ("gibberellin a44", "gibberellinafourfour"),
    ("gibberellin a46", "gibberellinafoursix"),
    ("gibberellin a49", "gibberellinafournine"),
    ("gibberellin a5", "gibberellinafive"),
    ("gibberellin a51", "gibberellinafiveone"),
    ("gibberellin a52", "gibberellinafivetwo"),
    ("gibberellin a53", "gibberellinafivethree"),
    ("gibberellin a59", "gibberellinafivenine"),
    ("gibberellin a6", "gibberellinasix"),
    ("gibberellin a60", "gibberellinasixzero"),
    ("gibberellin a63", "gibberellinasixthree"),
    ("gibberellin a67", "gibberellinasixseven"),
    ("gibberellin a68", "gibberellinasixeight"),
    ("gibberellin a7", "gibberellinaseven"),
    ("gibberellin a70", "gibberellinasevenzero"),
    ("gibberellin a8", "gibberellinaeight"),
    ("gibberellin a87", "gibberellinaeightseven"),
    ("gibberellin a9", "gibberellinanine"),
    ("gibberellin a97", "gibberellinanineseven"),
    ("ginkgolide a", "ginkgolidea"),
    ("ginkgolide b", "ginkgolideb"),
    ("ginkgolide c", "ginkgolidec"),
    ("ginkgolide j", "ginkgolidej"),
    ("ginkgolide k", "ginkgolidek"),
    ("ginkgolide l", "ginkgolidel"),
    ("ginkgolide n", "ginkgoliden"),
    ("ginkgolide p", "ginkgolidep"),
    ("ginkgolide q", "ginkgolideq"),
    ("ginkgolide x", "ginkgolidex"),
    ("neoandrographolide", "neoandrographlid"),
    ("silybin", "silybin"),
    ("withaferin a", "withaferina"),
    ("gibberellin a3", "gibberellinathree"),
    ("gibberellic acid", "gibberellinathree"),
];

/// 鎖状テルペンのアルコール (慣用名、系統名、不斉中心の位置)
const TERPENOLS: &[(&str, &str, &str)] = &[
    ("citronellol", "3,7-dimethyloct-6-en-1-ol", "3"),
    ("beta-citronellol", "3,7-dimethyloct-6-en-1-ol", "3"),
    ("nerolidol", "(6E)-3,7,11-trimethyldodeca-1,6,10-trien-3-ol", "3"),
    ("geranylgeraniol", "(2E,6E,10E)-3,7,11,15-tetramethylhexadeca-2,6,10,14-tetraen-1-ol", ""),
    ("geranyllinalool", "(6E,10E)-3,7,11,15-tetramethylhexadeca-1,6,10,14-tetraen-3-ol", "3"),
    ("geranylfarnesol", "(2E,6E,10E,14E)-3,7,11,15,19-pentamethylicosa-2,6,10,14,18-pentaen-1-ol", ""),
    ("geranylcitronellol", "(6E,10E)-3,7,11,15-tetramethylhexadeca-6,10,14-trien-1-ol", "3"),
    ("tetrahydrolinalool", "3,7-dimethyloctan-3-ol", "3"),
    ("dihydrolinalool", "3,7-dimethyloct-6-en-3-ol", "3"),
    ("dehydrolinalool", "3,7-dimethyloct-6-en-1-yn-3-ol", "3"),
    ("tetrahydrogeraniol", "3,7-dimethyloctan-1-ol", "3"),
    ("dihydrocitronellol", "3,7-dimethyloctan-1-ol", "3"),
    ("homofarnesol", "(3E,7E)-4,8,12-trimethyltrideca-3,7,11-trien-1-ol", ""),
    ("thiogeraniol", "(2E)-3,7-dimethylocta-2,6-diene-1-thiol", ""),
];

/// `Gibberellin A4`, `(S)-(+)-Nerolidol`, `Citronellol acetate, (S)-`, `all-trans-geranylgeraniol acetate`
fn natural_product(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if let Some(n) = NATURAL.iter().find(|n| n.0 == low) {
        return Some(n.1.to_string());
    }
    let mut t = low.as_str();
    let mut centre = None;
    // `X, (S)-`
    for (w, c) in [(", (s)-", 'S'), (", (r)-", 'R')] {
        if let Some(r) = t.strip_suffix(w) {
            (t, centre) = (r, Some(c));
        }
    }
    let (i, w) = TERPENOLS.iter().filter_map(|x| t.find(x.0).map(|i| (i, x))).max_by_key(|x| x.1.0.len())?;
    let (head, tail) = (&t[..i], &t[i + w.0.len()..]);
    let all_trans = matches!(head, "all-trans-" | "(e,e,e)-" | "trans-" | "(e)-") && w.1.contains("E)");
    let cen = match head {
        "(s)-" | "(s)-(+)-" | "(s)-(-)-" | "(3s)-" | "(-)-(3s)-" | "(+)-(3s)-" => Some('S'),
        "(r)-" | "(r)-(+)-" | "(r)-(-)-" | "(3r)-" | "(-)-(3r)-" | "(+)-(3r)-" => Some('R'),
        "(3s,6e)-" if w.0 == "nerolidol" => Some('S'),
        "(3r,6e)-" if w.0 == "nerolidol" => Some('R'),
        "" => None,
        _ if all_trans => None,
        _ => return None,
    };
    if cen.is_some() && centre.is_some() {
        return None;
    }
    let sys = match cen.or(centre) {
        Some(_) if w.2.is_empty() => return None,
        Some(c) => match w.1.strip_prefix('(') {
            Some(r) => format!("({}{c},{r}", w.2),
            None => format!("({}{c})-{}", w.2, w.1),
        },
        None => w.1.to_string(),
    };
    // 後ろはエステルの語 1 つだけ
    let ester = ["", " acetate", " formate", " propionate", " butyrate", " isobutyrate", " benzoate", " oleate", " palmitate", " stearate"];
    ester.contains(&tail).then(|| format!("{sys}{tail}"))
}

/// 慣用名を系統名に置き換えて、綴りの直しの最初から読み直す: `Digitoxigenin`, `steviol`, `12beta-Hydroxydigitoxigenin`
fn trivial_parent(name: &str) -> Option<String> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let low = name.to_ascii_lowercase();
    let (i, w, sys) = crate::normalize::STEROID_TRIVIAL
        .iter()
        .filter_map(|t| {
            let i = low.find(t.0)?;
            (!low.as_bytes().get(i + t.0.len()).is_some_and(|c| c.is_ascii_alphanumeric())).then_some((i, t.0, t.1))
        })
        .max_by_key(|t| t.1.len())?;
    let (head, tail) = (&name[..i], &name[i + w.len()..]);
    let bare = matches!(head, "" | "(+)-" | "(-)-") && tail.is_empty();
    if bare {
        return Some(sys.to_string());
    }
    // 接頭語は位置つきのものだけ。エステルの語、配糖体、酸の続きは別の規則
    let first = head.trim_start_matches('(').starts_with(|c: char| c.is_ascii_digit());
    if !first || !tail.is_empty() || head.contains(' ') || head.contains("osyl") || !["card-", "bufa-", "cucurbita-"].iter().any(|p| sys.contains(p)) {
        return None;
    }
    // O の書かれていないアシル基 (`3-acetyldigitoxigenin`) は炭素に付くと読まれるので、ここでは扱わない
    let h = head.trim_end_matches('-').to_ascii_lowercase();
    let known = ["hydroxy", "methoxy", "acetoxy", "oxo", "fluoro", "chloro", "bromo", "methyl", "dehydro", "deoxy"].iter().any(|p| h.ends_with(p));
    // すでに置換基のある位置 (`3beta-acetoxybufalin` の 3-OH) とアシル基は、二重に付けてしまう
    let (_, plain) = descriptor_block(sys);
    let taken: Vec<&str> = plain.split(|c: char| !c.is_ascii_digit()).filter(|x| !x.is_empty()).collect();
    if h.contains("oyl") || h.split(|c: char| !c.is_ascii_digit()).any(|x| taken.contains(&x)) {
        return None;
    }
    (known && !h.contains("-o-")).then(|| format!("{h}-{sys}"))
}

/// トリテルペンのアシル誘導体とエステル: `3-O-trans-p-coumaroyltormentic acid`, `Erythrodiol-3-caffeate`,
/// `Betulinic acid 3-O-benzoate`, `hederagenin methyl ester`, `3-epi-maslinic acid`
fn triterpene_ester(name: &str) -> Option<String> {
    const ACYL: &[(&str, &str, &str)] = &[
        ("coumaroyl", "coumarate", "4-hydroxyphenyl"), ("caffeoyl", "caffeate", "3,4-dihydroxyphenyl"), ("feruloyl", "ferulate", "4-hydroxy-3-methoxyphenyl"), ("cinnamoyl", "cinnamate", "phenyl"),
    ];
    const PLAIN: &[(&str, &str)] = &[
        ("acetyl", "acetate"), ("benzoyl", "benzoate"), ("palmitoyl", "palmitate"), ("stearoyl", "stearate"), ("myristoyl", "myristate"), ("lauroyl", "laurate"), ("butyryl", "butyrate"), ("propionyl", "propionate"),
        ("sulfo", "sulfate"), ("cerotoyl", "cerotate"), ("crotonoyl", "crotonate"), ("nicotinoyl", "nicotinate"),
    ];
    if !name.is_ascii() || name.contains("osyl") || name.contains("osid") || name.contains(';') {
        return None;
    }
    let low = name.to_ascii_lowercase();
    let (i, w, sys) = triterpene(&low)?;
    let (mut block, plain) = descriptor_block(sys);
    let mut epi = false;
    // OH の位置
    let oh: Vec<&str> = plain.split(['-', ',']).filter(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit())).filter(|x| block.split(',').any(|b| b.trim_end_matches(|c: char| c.is_ascii_alphabetic()) == *x) || matches!(*x, "23" | "24" | "27" | "28") && !plain.contains(&format!("{x}-oic")) && !plain.contains(&format!("{x}-al")) && !plain.contains("oxo") && !plain.contains("dioic")).collect();
    let mut head = low[..i].trim_end_matches([' ', '-']).to_string();
    if let Some(h) = ["3-epi", "epi"].iter().find_map(|e| head.strip_suffix(e)).filter(|h| h.is_empty() || h.ends_with('-')) {
        // (`4-epihederagenin` は別の中心)
        if !block.contains("3beta") {
            return None;
        }
        block = block.replace("3beta", "3alpha");
        epi = true;
        head = h.trim_end_matches('-').to_string();
    }
    // 三級の OH (5, 14, 20, 25) は位置の書かれていないエステルの相手に数えない: `Digitoxigenin palmitate`
    let free: Vec<&str> = oh.iter().copied().filter(|l| !matches!(*l, "5" | "14" | "20" | "25")).collect();
    let alone = free.len() == 1;
    // 位置つきのアシル基 → (位置、基の名前)
    let acyl = |t: &str, ate: bool| -> Option<(String, String)> {
        let t = t.trim_matches([' ', '-']);
        let n = t.bytes().take_while(u8::is_ascii_digit).count();
        let (l, r) = (&t[..n], t[n..].strip_prefix("beta").unwrap_or(&t[n..]));
        let l = if l.is_empty() && alone { *free.first()? } else { l };
        if !oh.contains(&l) {
            return None;
        }
        let r = r.trim_start_matches('-');
        let r = r.strip_prefix("o-").unwrap_or(r);
        let (z, r) = ["(z)-", "cis-", "z-", "(e)-", "trans-", "e-"].iter().enumerate().find_map(|(k, p)| r.strip_prefix(p).map(|x| (k < 3, x))).unwrap_or((false, r));
        let r = r.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(r);
        let (z, r) = ["cis-", "trans-"].iter().enumerate().find_map(|(k, p)| r.strip_prefix(p).map(|x| (k < 1, x))).unwrap_or((z, r));
        let r = r.strip_prefix("p-").unwrap_or(r);
        let r = if ate { r } else { r.strip_suffix("oxy").unwrap_or(r) };
        if let Some(a) = ACYL.iter().find(|a| if ate { a.1 == r } else { a.0 == r }) {
            return Some((l.to_string(), format!("(2{})-3-({})prop-2-enoyl", if z { 'Z' } else { 'E' }, a.2)));
        }
        let g = PLAIN.iter().find(|a| if ate { a.1 == r } else { a.0 == r })?.0;
        Some((l.to_string(), match g {
            "cerotoyl" => "hexacosanoyl".into(),
            "crotonoyl" => "(2E)-but-2-enoyl".into(),
            "nicotinoyl" => "pyridine-3-carbonyl".into(),
            _ => g.to_string(),
        }))
    };
    let mut groups: Vec<(String, String)> = Vec::new();
    let mut ester = None;
    if !head.is_empty() {
        groups.push(acyl(&head, false)?);
    }
    let tail = low[i + w.len()..].trim_matches([' ', '-', ',']);
    if !tail.is_empty() {
        if let Some(r) = ["methyl", "ethyl", "benzyl"].iter().find(|r| tail.strip_suffix(" ester").is_some_and(|t| t == **r)) {
            ester = Some(*r);
        } else {
            groups.push(acyl(tail, true)?);
        }
    }
    if groups.len() == 2 && groups[0].0 == groups[1].0 || groups.is_empty() && ester.is_none() && !epi {
        return None;
    }
    let plain = match ester {
        Some(_) => format!("{}-28-oate", plain.strip_suffix("-28-oic acid")?),
        None => plain,
    };
    let o: String = groups.iter().map(|(l, g)| format!("{l}-O-[{g}]-")).collect();
    Some(format!("{}{}{o}{plain}", ester.map_or(String::new(), |r| format!("{r} ")), if block.is_empty() { String::new() } else { format!("({block})-") }))
}

/// サポニンの名前の短い糖名: `3-[glucosyl-(1->4)-xyloside]`, `28-Glucosyl…`, `b-D-glucosyl`, `rhamnosyl-1,3-(…)` を
/// ピラノースの形にする (糖鎖の位置 3-O / 28-O があるとわかるものだけ)
fn short_saponin_sugars(s: &str) -> String {
    const SUGARS: [&str; 7] = ["gluco", "galacto", "xylo", "rhamno", "fuco", "quinovo", "arabino"];
    let mut s = s.replace("Beta-", "beta-").replace("Alpha-", "alpha-").replace(" O-beta-", "-O-beta-");
    for (a, b) in [("a-L-", "alpha-L-"), ("b-D-", "beta-D-")] {
        for p in [" ", "[", "-", "("] {
            s = s.replace(&format!("{p}{a}"), &format!("{p}{b}"));
        }
    }
    for l in ["3", "28"] {
        s = s.replace(&format!(" {l}-["), &format!(" {l}-O-["));
        for g in ["alpha-", "beta-"] {
            s = s.replace(&format!(" {l}-{g}"), &format!(" {l}-O-{g}"));
        }
    }
    for n in 2..=6 {
        for (t, r) in [("-", "-"), (")", ")")] {
            s = s.replace(&format!("osyl-1,{n}{t}"), &format!("osyl-(1->{n}){r}"));
        }
    }
    s = s.replace("glucuronoside", "glucuronide");
    for g in SUGARS {
        let cap = format!("{}{}", g[..1].to_ascii_uppercase(), &g[1..]);
        for (l, c) in [("3-", &cap), ("28-", &cap)] {
            if s.starts_with(&format!("{l}{c}syl")) {
                s = format!("{l}O-{}", &s[l.len()..]);
            }
        }
        for g in [g, &cap] {
            s = s.replace(&format!("{g}syl"), &format!("{}pyranosyl", g.to_ascii_lowercase()));
        }
        let stem = g;
        for l in ["3", "28"] {
            s = s.replace(&format!(" {l}-{stem}side"), &format!(" {l}-O-{stem}pyranoside"));
        }
        s = s.replace(&format!("{stem}side"), &format!("{stem}pyranoside"));
    }
    s = s.replace("glucuronide", "glucopyranuronoside").replace("4-acetyl-fuco", "4-O-acetylfuco").replace("4acetyl-fuco", "4-O-acetylfuco").replace("6-acetyl-gluco", "6-O-acetylgluco");
    // D/L の書かれていない糖: グルクロン酸は D、サポニンのフコースも D (L-フコースの既定をそのまま使わない)
    for g in ["glucopyranuronos", "fucopyranos", "4-O-acetylfucopyranos"] {
        for p in ["-", "["] {
            s = s.replace(&format!("{p}{g}"), &format!("{p}D-{g}"));
        }
    }
    s.replace("D-D-", "D-").replace("L-D-", "L-").replace("4-O-acetylfuco", "4-O-acetyl-D-fuco").replace("D-4-O-acetyl-D-", "4-O-acetyl-D-")
}

/// トリテルペンのサポニン: 3 位の配糖体と 28 位のエステルを、母体の系統名を使った形にする:
/// `3-O-alpha-L-rhamnopyranosyl-(1->3)-beta-D-glucuronopyranosyl-28-O-beta-D-glucopyranosyl hederagenin`,
/// `oleanolic acid 3-O-beta-D-glucopyranosyl(1->2)-alpha-L-arabinopyranoside`, `bayogenin 28-O-[…] ester`
pub(crate) fn saponin(name: &str) -> Option<String> {
    let mut s = name.to_string();
    for (a, b) in [
        ("-->", "->"), ("1 inverted exclamation marku", "1->"), ("1_", "1->"), ("osyl (1", "osyl-(1"), ("osyl(1", "osyl-(1"), ("] [", "]-["), ("] alpha", "]-alpha"), ("] beta", "]-beta"),
        ("]alpha", "]-alpha"), ("]beta", "]-beta"), (")alpha-", ")-alpha-"), (")beta-", ")-beta-"), (")[", ")-["), ("3beta-O-", "3-O-"), ("osylester", "osyl ester"), ("acid-", "acid "),
    ] {
        s = s.replace(a, b);
    }
    s = short_saponin_sugars(&s);
    if !s.is_ascii() || !(s.contains("2-O-") || s.contains("3-O-") || s.contains("28-O-")) {
        return None;
    }
    let s = anomers(&s).replace("glucuronopyranos", "glucopyranuronos").replace("galacturonopyranos", "galactopyranuronos");
    let low = s.to_ascii_lowercase();
    let (i, w, sys) = triterpene(&low)?;
    // (ククルビタシンの配糖体は 2 位)
    let first = if sys.contains("cucurbita-") { "2-O-" } else { "3-O-" };
    // `3-O-鎖` と `28-O-鎖` に分ける
    let chains = |part: &str| -> Option<Vec<(bool, String)>> {
        let part = part.trim_matches([' ', '-', ',']);
        if part.is_empty() {
            return Some(Vec::new());
        }
        let mut at: Vec<(usize, usize, bool)> = Vec::new();
        for (m, three) in [(first, true), ("28-O-", false)] {
            at.extend(outside(part, m).into_iter().filter(|&k| k == 0 || matches!(part.as_bytes()[k - 1], b' ' | b'-' | b',')).map(|k| (k, k + m.len(), three)));
        }
        at.sort();
        if at.first()?.0 != 0 {
            return None;
        }
        let mut out = Vec::new();
        for (n, &(_, st, three)) in at.iter().enumerate() {
            let e = at.get(n + 1).map_or(part.len(), |x| x.0);
            let c = part[st..e].trim_matches([' ', '-', ',']);
            let c = c.strip_suffix(" ester").unwrap_or(c);
            let c = match c.chars().next()? {
                '(' | '[' | '{' if closing(c, 0) == Some(c.len() - 1) => &c[1..c.len() - 1],
                _ => c,
            };
            let c = match c.strip_suffix("oside") {
                Some(h) => format!("{h}osyl"),
                None => c.to_string(),
            };
            // (`3-[5-[…-1-oxooctyl]-fucosyl`: O の書かれていないアシル基は炭素に付いてしまう)
            // (糖の鎖だけ。アシル基の付いたものや略号は読まない)
            if !c.ends_with("osyl") || c.contains(' ') || c.contains("oxo") || !(c.contains("pyran") || c.contains("furan")) || c.contains("oyl") && !c.contains("-O-") {
                return None;
            }
            out.push((three, c));
        }
        Some(out)
    };
    let mut all = chains(&s[..i])?;
    all.extend(chains(&s[i + w.len()..])?);
    let one = |three: bool| {
        let mut it = all.iter().filter(|x| x.0 == three);
        let a = it.next().map(|x| x.1.as_str());
        it.next().is_none().then_some(a)
    };
    let (c3, c28) = (one(true)?, one(false)?);
    let (block, plain) = descriptor_block(sys);
    let body = match c3 {
        Some(c) => format!("({block})-{first}[{c}]-{plain}"),
        None => format!("({block})-{plain}"),
    };
    match c28 {
        Some(c) => {
            // 二塩基酸: `…-12-ene-23,28-dioic acid` → `…-12-en-28-oate-23-oic acid`
            let other = ["23", "27"].iter().find_map(|l| body.strip_suffix(&format!("ene-{l},28-dioic acid")[..]).map(|h| format!("{c} {h}en-28-oate-{l}-oic acid")));
            match other {
                Some(t) => Some(t),
                None => Some(format!("{c} {}-28-oate", body.strip_suffix("-28-oic acid")?)),
            }
        }
        None => c3.map(|_| body),
    }
}

/// 試薬のカタログの書き方:
/// `…pyranoside-6-sulfate sodium salt` → `…6-O-sulfo-…pyranoside sodium salt`、
/// `1,3,4,6-tetra-O-benzyl-…pyranoside` (1 位も置換されていて配糖体ではない) → `…pyranose`、
/// `2,3-DI-O-`、`…pyranosyl ethylxanthate`
fn catalogue_forms(name: &str) -> Option<String> {
    if !name.is_ascii() {
        return None;
    }
    let mut s = name.to_string();
    // `alpha,beta-D-`, `a/b-D-`: アノマーの混合物 (立体なし)
    for a in ["alpha,beta-", "alpha, beta-", "alpha/beta-", "alpha-beta-", "a,b-", "a/b-"] {
        for d in ["D-", "L-", "d-", "l-"] {
            let w = format!("{a}{d}");
            while let Some(k) = s.match_indices(&w).map(|x| x.0).find(|&k| k == 0 || matches!(s.as_bytes()[k - 1], b'-' | b' ' | b'(' | b'[')) {
                s.replace_range(k..k + w.len(), &d.to_ascii_uppercase());
            }
        }
    }
    s = hyphenated_locants(&s);
    for (a, b) in [
        ("-N-phthalimido", "-phthalimido"), ("osyltrichloroacetimidate", "osyl trichloroacetimidate"), ("trichloroactimidate", "trichloroacetimidate"), ("trichloroacet imidate", "trichloroacetimidate"),
        ("N-phenyl trifluoroacetimidate", "2,2,2-trifluoro-N-phenylacetimidate"), ("N-phenyltrifluoroacetimidate", "2,2,2-trifluoro-N-phenylacetimidate"),
    ] {
        s = s.replace(a, b);
    }
    for m in ["DI", "TRI", "TETRA", "PENTA"] {
        s = s.replace(&format!("-{m}-O-"), &format!("-{}-O-", m.to_ascii_lowercase()));
    }
    let low = s.to_ascii_lowercase();
    // `6-aminobenzoyl-6-deoxy`, `1,2-ethylidene` (O なし): 付く原子が書かれていない
    let bare_ylidene = low.match_indices("ylidene").any(|(i, _)| {
        let h = low[..i].trim_end_matches(|c: char| c.is_ascii_lowercase());
        h.strip_suffix('-').is_some_and(|h| h.as_bytes().last_chunk::<3>().is_some_and(|t| t[0].is_ascii_digit() && t[1] == b',' && t[2].is_ascii_digit()))
    });
    if low.contains("-aminobenzoyl") || bare_ylidene {
        return None;
    }
    if let Some(g) = low.strip_suffix(" ethylxanthate").filter(|g| g.ends_with("pyranosyl") && !g.contains(' ')) {
        return Some(format!("O-ethyl S-({}) carbonodithioate", &s[..g.len()]));
    }
    // 糖の酸性エステル
    let mut ends = low.match_indices("anoside").map(|(i, w)| i + w.len());
    if let (Some(e), None) = (ends.next(), ends.next()) {
        let tail = &low[e..];
        let (word, salt) = match tail.split_once(' ').filter(|_| tail.starts_with('-')) {
            Some((a, b)) => (a.to_string(), format!(" {b}")),
            None if tail.starts_with(' ') => match tail[1..].split_once(' ') {
                Some((a, b)) => (format!("-{a}"), format!(" {b}")),
                None => (format!("-{}", &tail[1..]), String::new()),
            },
            None => (tail.to_string(), String::new()),
        };
        let acid = word.strip_prefix('-').and_then(|w| w.split_once('-')).and_then(|(l, w)| {
            let g = match w {
                "sulfate" | "sulphate" | "monosulfate" => "sulfo",
                "phosphate" | "monophosphate" => "phosphono",
                _ => return None,
            };
            matches!(l, "2" | "3" | "4" | "5" | "6").then_some((l.to_string(), g))
        });
        if let Some((l, g)) = acid {
            // 塩の語は `sodium salt` のように 1 つだけ
            if !salt.is_empty() && !(salt.ends_with(" salt") && salt.matches(' ').count() == 2) {
                return None;
            }
            let head = &low[..e];
            let at = ["alpha-d-", "beta-d-", "alpha-l-", "beta-l-", "a-d-", "b-d-", "a-l-"]
                .iter()
                .filter_map(|a| head.rfind(a))
                .filter(|&i| i == 0 || matches!(low.as_bytes()[i - 1], b'-' | b' '))
                .min()?;
            let sugar_at = head[..at].rfind(' ').map_or(0, |i| i + 1);
            // その位置がもう使われていない、ほかに糖がない
            let used = head[sugar_at..at].split(|c: char| !(c.is_ascii_digit() || c == ',')).any(|x| x.split(',').any(|y| y == l));
            if used || head[..at].contains("osyl") {
                return None;
            }
            return Some(format!("{}{l}-O-{g}-{}{salt}", &s[..at], &s[at..e]));
        }
    }
    // `1,2-O-isopropylidene-…furanoside`: 1 位がアセタールに入っていて配糖体ではない
    if (low.ends_with("pyranoside") || low.ends_with("furanoside")) && !low.contains(' ') && !low.contains("thio") && !low.contains("osyl") {
        let acetal = ["1,2-o-", "1,2:"].iter().any(|a| {
            let rest = low.strip_prefix(a).or_else(|| low.find(&format!("-{a}")).map(|k| &low[k + 1 + a.len()..]));
            rest.is_some_and(|r| ["isopropylidene-", "(1-methylethylidene)-", "ethylidene-", "benzylidene-", "3,", "5,", "4,"].iter().any(|x| r.starts_with(x)) && r.contains("ylidene"))
        });
        if acetal && low.as_bytes()[0].is_ascii_digit() {
            return Some(format!("{}e", &s[..s.len() - 3]));
        }
    }
    // 1 位も置換された糖
    if (low.ends_with("pyranoside") || low.ends_with("furanoside")) && !low.contains(' ') && !low.contains("thio") {
        let locs = low.split('-').next().unwrap_or("");
        let rest = &low[locs.len()..];
        let l: Vec<&str> = locs.split(',').collect();
        let n = [("-di-o-", 2), ("-tri-o-", 3), ("-tetra-o-", 4), ("-penta-o-", 5)].iter().find(|m| rest.starts_with(m.0)).map(|m| m.1);
        if l.first() == Some(&"1") && n == Some(l.len()) && l.iter().all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_digit()) {
            return Some(format!("{}e", &s[..s.len() - 3]));
        }
    }
    Some(s).filter(|s| s != name)
}

/// 候補: 綴りだけ直したもの、さらに D/L を補ったもの
pub(crate) fn candidates(name: &str) -> Vec<String> {
    if let Some(x) = crate::steroid_names::rewrite(name) {
        return vec![x];
    }
    if let Some(x) = saponin(name).or_else(|| triterpene_ester(name)).or_else(|| natural_product(name)).or_else(|| trivial_parent(name)).or_else(|| nucleotide_sugar(name)).or_else(|| uronosyl_words(name)).or_else(|| cytosine_n4(name)).or_else(|| inverted_oside(name)).or_else(|| mixed_esters(name)).or_else(|| catalogue_forms(name)) {
        let mut out = vec![x.clone()];
        out.extend(candidates(&x));
        return out;
    }
    if let Some(x) = umbelliferyl(name) {
        let mut out = vec![x.clone()];
        out.extend(candidates(&x));
        return out;
    }
    if name.is_ascii() {
        if let Some(x) = disaccharides(name) {
            return vec![x];
        }
        let sp = spelling(name);
        if let Some(x) = glycosyl_amino_acids(&sp).or_else(|| asparagine_nitrogens(&sp)) {
            return vec![x];
        }
        if let Some(x) = uronates(&enopyranoses(&sp).unwrap_or(sp)) {
            return vec![x];
        }
    }
    let low = name.to_ascii_lowercase();
    if !name.is_ascii() || !(low.contains("pyranos") || low.contains("furanos")) || bare_phosphate_word(&low) || unplaced_residue(&low) || amino_without_deoxy(&low) || low.contains("betulin-") {
        return Vec::new();
    }
    let one = spelling(name);
    let one = enopyranoses(&one).unwrap_or(one);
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
