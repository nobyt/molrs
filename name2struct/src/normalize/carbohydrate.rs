//! 糖・配糖体・フラボノイド配糖体の名前。

use crate::AfterLast;
use super::*;

/// CAS の糖・ヌクレオシド `3',5'-bis-O-[(...)silyl]`, `2',3',5'-tri-O-acetyl`: 倍数の後の `O-` を
/// ロカントに付ける (`O3',O5'-bis[...]`)。
pub(super) fn sugar_o_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // `1,2:5,6-di-O-isopropylidene` → `O1,O2-isopropylidene-O5,O6-isopropylidene`: 対ごとに橋かけの基
    for i in 0..b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' '))) {
            continue;
        }
        let r = &t[i..];
        let Some(dash) = r.find("-di-O-").or_else(|| r.find("-Di-O-")).or_else(|| r.find("-bis-O-")) else { continue };
        let pairs: Vec<Vec<&str>> = r[..dash].split(':').map(|p| p.split(',').collect()).collect();
        if pairs.len() != 2 || !pairs.iter().all(|p| p.len() == 2 && p.iter().all(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit()))) {
            continue;
        }
        let gst = i + dash + if r[dash..].starts_with("-di-") || r[dash..].starts_with("-Di-") { 6 } else { 7 };
        // 基の語: 括弧の外の次の `-` まで
        let mut d = 0i32;
        let mut ge = None;
        for (k, c) in t[gst..].char_indices() {
            match c {
                '(' | '[' | '{' => d += 1,
                ')' | ']' | '}' => d -= 1,
                '-' if d == 0 => {
                    ge = Some(gst + k);
                    break;
                }
                _ => {}
            }
        }
        let Some(ge) = ge else { continue };
        let g = &t[gst..ge];
        if !g.ends_with("ylidene") && !g.ends_with("ylidene)") {
            continue;
        }
        let lit = format!("O{},O{}-{g}-O{},O{}-{g}", pairs[0][0], pairs[0][1], pairs[1][0], pairs[1][1]);
        return sugar_o_locants(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(ge..t.len())]));
    }
    let mut pieces = vec![];
    let mut lits: Vec<(String, usize, usize)> = vec![]; // (文字列, 始め, 終わり)
    let mut i = 0;
    while i < b.len() {
        // ロカント列の始まり
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        if !lead || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut q = i;
        let mut locs: Vec<&str> = vec![];
        loop {
            let st = q;
            while q < b.len() && b[q].is_ascii_digit() {
                q += 1;
            }
            let d = q;
            while q < b.len() && b[q] == b'\'' {
                q += 1;
            }
            // 単糖 (`2,3,4,6-tetra-O-acetyl`) はプライムなし
            if d == st {
                locs.clear();
                break;
            }
            locs.push(&t[st..q]);
            if b.get(q) == Some(&b',') {
                q += 1;
                continue;
            }
            break;
        }
        if locs.len() < 2 || b.get(q) != Some(&b'-') {
            i += 1;
            continue;
        }
        let rest = &t[q + 1..];
        // `2,3-O-isopropylidene`, `4,6-O-benzylidene`: 倍数のない 2 つの O の位置 = 2 つの O を橋かけする 1 つの基
        if locs.len() == 2 && rest.starts_with("O-") && !locs.iter().any(|l| l.contains('\'')) {
            let ls = format!("O{},O{}", locs[0], locs[1]);
            lits.push((ls, i, q + 2));
            i = q + 3;
            continue;
        }
        let Some(m) = ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis"].iter().find(|m| rest.starts_with(&format!("{m}-O-"))) else {
            i = q;
            continue;
        };
        let lits_s = format!("{}-{m}", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
        let end = q + 1 + m.len() + 3;
        // `bis-O-[...]`, `di-O-acetyl`: 括弧のない倍数は続けて書く
        lits.push((lits_s, i, end));
        i = end;
    }
    if lits.is_empty() {
        return n;
    }
    let mut last = 0;
    for (k, (_, st, en)) in lits.iter().enumerate() {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(&lits[k].0, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `alpha-D-Glucopyranosyl bromide, tetraacetate`: 酢酸 (安息香酸) のエステルは糖の残りの OH の全部に付く
/// (1 位はハロゲン)。`2,3,4,6-tetra-O-acetyl-alpha-D-glucopyranosyl bromide`。
/// `hydroxyphenoxyphosphinyl` (CAS) は P に OH と OPh: `hydroxy(phenoxy)phosphinyl`
pub(super) fn glycosyl_halide_esters(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if let Some(i) = lo.find("hydroxyphenoxyphosphin").filter(|&i| i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphanumeric() && !lo[..i].ends_with("-")) {
        let (a, e) = (i + 7, i + 14);
        let len = n.text.len();
        let m = assemble(&n, &[Piece::Src(0..a), Piece::Lit("(", a), Piece::Src(a..e), Piece::Lit(")", e), Piece::Src(e..len)]);
        return glycosyl_halide_esters(m);
    }
    const FORMS: &[(&str, &str, &str)] = &[
        ("glucopyranosyl", "2,3,4,6", "tetra"), ("galactopyranosyl", "2,3,4,6", "tetra"), ("mannopyranosyl", "2,3,4,6", "tetra"),
        ("xylopyranosyl", "2,3,4", "tri"), ("arabinopyranosyl", "2,3,4", "tri"), ("ribopyranosyl", "2,3,4", "tri"), ("lyxopyranosyl", "2,3,4", "tri"),
        ("rhamnopyranosyl", "2,3,4", "tri"), ("fucopyranosyl", "2,3,4", "tri"),
        ("ribofuranosyl", "2,3,5", "tri"), ("arabinofuranosyl", "2,3,5", "tri"), ("xylofuranosyl", "2,3,5", "tri"),
    ];
    let Some((head, tail)) = lo.split_once(' ') else { return n };
    let Some(&(w, locs, m)) = FORMS.iter().find(|f| head.ends_with(f.0)) else { return n };
    // 置換基のない糖だけ
    let pre = &head[..head.len() - w.len()];
    if !matches!(pre, "alpha-d-" | "beta-d-" | "alpha-l-" | "beta-l-" | "a-d-" | "b-d-" | "a-l-" | "b-l-" | "d-" | "l-") {
        return n;
    }
    let Some((hal, ester)) = tail.split_once(' ') else { return n };
    let hal = hal.trim_end_matches(',');
    if !matches!(hal, "fluoride" | "chloride" | "bromide" | "iodide") {
        return n;
    }
    let Some(acyl) = ester.strip_prefix(m).and_then(|e| match e {
        "acetate" => Some("acetyl"),
        "benzoate" => Some("benzoyl"),
        _ => None,
    }) else { return n };
    let lit = format!("{locs}-{m}-O-{acyl}-");
    let e = head.len() + 1 + hal.len();
    assemble(&n, &[Piece::Lit(&lit, 0), Piece::Src(0..e)])
}

/// `estradiol 3-glucuronide`, `Morphine 3-O-beta-D-glucuronide`, `phenyl beta-D-glucopyranosiduronic acid`:
/// β-D-グルクロン酸の配糖体 (語のない立体は β-D、PubChem の既定)
pub(super) fn glucuronide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `R beta-D-glucopyranosiduronic acid` → `1-O-R-beta-D-glucopyranuronic acid`
    for (w, rep) in [
        ("beta-d-glucopyranosiduronic acid", "beta-D-glucopyranuronic acid"),
        ("alpha-d-glucopyranosiduronic acid", "alpha-D-glucopyranuronic acid"),
        ("beta-d-galactopyranosiduronic acid", "beta-D-galactopyranuronic acid"),
    ] {
        if let Some(k) = lo.find(w) {
            if k > 1 && matches!(lo.as_bytes()[k - 1], b' ' | b'-') && k + w.len() == lo.len() {
                let ag = &t[..k - 1];
                if !ag.contains(' ') && ag.to_ascii_lowercase().ends_with("yl") {
                    let ag_l = if ag.contains(['-', ',', '(', '[']) { format!("({ag})") } else { ag.to_string() };
                    let lit = format!("1-O-{ag_l}-{rep}");
                    return assemble(&n, &[Piece::Lit(&lit, 0)]);
                }
            }
        }
    }
    // `R 2-O-(…)-beta-D-glucopyranosiduronic acid`, `R hexopyranosiduronic acid`: 置換された糖も
    for (w, rep) in [("glucopyranosiduronic acid", "glucopyranuronic acid"), ("idopyranosiduronic acid", "idopyranuronic acid"), ("duahexenopyranosiduronic acid", "duahexenopyranuronic acid"), ("galactopyranosiduronic acid", "galactopyranuronic acid"), ("mannopyranosiduronic acid", "mannopyranuronic acid"),
        ("galactofuranosiduronic acid", "galactofuranuronic acid"), ("glucofuranosiduronic acid", "glucofuranuronic acid"), ("mannofuranosiduronic acid", "mannofuranuronic acid"), ("idofuranosiduronic acid", "idofuranuronic acid"), ("hexopyranosiduronic acid", "hexopyranuronic acid")] {
        let Some(h) = lo.strip_suffix(w) else { continue };
        let mut d = 0i32;
        let sp = h.char_indices().filter(|&(_, c)| {
            match c {
                '(' | '[' | '{' => d += 1,
                ')' | ']' | '}' => d -= 1,
                _ => {}
            }
            d == 0 && c == ' '
        }).map(|x| x.0).collect::<Vec<_>>();
        let [sp] = sp[..] else { continue };
        let (ag, pre) = (&t[..sp], &t[sp + 1..h.len()]);
        if !ag.to_ascii_lowercase().ends_with("yl") || w.starts_with("hex") != !["-d-", "-l-"].iter().any(|x| pre.to_ascii_lowercase().ends_with(x)) || !pre.is_empty() && !pre.starts_with(|c: char| c.is_ascii_digit()) && !pre.to_ascii_lowercase().starts_with("alpha-") && !pre.to_ascii_lowercase().starts_with("beta-") {
            continue;
        }
        return assemble(&n, &[Piece::Lit("1-O-(", 0), Piece::Src(0..sp), Piece::Lit(")-", sp), Piece::Src(sp + 1..h.len()), Piece::Lit(rep, h.len())]);
    }
    // `A 3-glucuronide`, `A 3-O-glucuronide`, `A 3-beta-D-glucuronide`, `A-3-glucuronide`
    if !lo.ends_with("glucuronide") {
        return n;
    }
    let cut = lo.len() - "glucuronide".len();
    let mut head = &lo[..cut];
    for p in ["beta-d-", "b-d-", "beta-", "o-"] {
        if let Some(h) = head.strip_suffix(p) {
            head = h;
        }
    }
    // `5beta-pregnan-3alpha-yl beta-D-glucuronide`, `...-YL-beta-D-glucuronide`: アルキルの語は 1-O-R
    if let Some(h1) = head.strip_suffix(' ').or_else(|| head.strip_suffix('-')).filter(|h| h.ends_with("yl") && !h.contains(' ')) {
        let ag = &t[..h1.len()];
        let ag_l = if ag.contains(['-', ',', '(', '[']) { format!("({ag})") } else { ag.to_string() };
        let lit = format!("1-O-{ag_l}-beta-D-glucopyranuronic acid");
        return assemble(&n, &[Piece::Lit(&lit, 0)]);
    }
    // 位置 `3-` / `3'-` / `17-` (前は空白かハイフン)
    let Some(h1) = head.strip_suffix('-') else { return n };
    let ls = h1.trim_end_matches(|c: char| c.is_ascii_digit() || c == '\'' || c == 'a' || c == 'b');
    let loc = &t[ls.len()..h1.len()];
    if loc.is_empty() || !loc.starts_with(|c: char| c.is_ascii_digit()) || !(ls.ends_with(' ') || ls.ends_with('-')) {
        return n;
    }
    let ag = &t[..ls.len() - 1];
    // (`Chenodeoxycholic acid 3-glucuronide`: 酸の名前の 2 語は可)
    if ag.is_empty() || ag.contains(' ') && !(ag.to_ascii_lowercase().ends_with(" acid") && ag.matches(' ').count() == 1) {
        return n;
    }
    let lit = format!("{loc}-O-(1-deoxy-beta-D-glucopyranuronos-1-yl){ag}");
    assemble(&n, &[Piece::Lit(&lit, 0)])
}

/// 糖の結合 `-(1->4)-` (`(1-4)`, `-(2->1)-` も) を `i` から読む: (終わりの位置, 受け手の位置番号)
pub(super) fn glyco_linkage(t: &str, i: usize) -> Option<(usize, String)> {
    let b = t.as_bytes();
    let mut q = i;
    if b.get(q) == Some(&b'-') {
        q += 1;
    }
    if b.get(q) != Some(&b'(') {
        return None;
    }
    q += 1;
    let a0 = q;
    while q < b.len() && b[q].is_ascii_digit() {
        q += 1;
    }
    if q == a0 || q - a0 > 1 {
        return None;
    }
    if t[q..].starts_with("->") {
        q += 2;
    } else if t[q..].starts_with("-->") {
        q += 3;
    } else if b.get(q) == Some(&b'-') {
        q += 1;
    } else {
        return None;
    }
    let b0 = q;
    while q < b.len() && b[q].is_ascii_digit() {
        q += 1;
    }
    if q == b0 || q - b0 > 1 || b.get(q) != Some(&b')') {
        return None;
    }
    let loc = t[b0..q].to_string();
    q += 1;
    if b.get(q) == Some(&b'-') {
        q += 1;
    }
    Some((q, loc))
}

/// `beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranose`, `...-(1->6)-...-(1->4)-...oside`: 直鎖の糖の結合を
/// 右から `4-O-(beta-D-galactopyranosyl)-beta-D-glucopyranose` の入れ子にする (分岐 `[...]` は扱わない)
pub(super) fn glyco_chain(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let is_link = |i: usize| lo[..i].ends_with("osyl") && glyco_linkage(&t, i).is_some();
    let Some(p1) = (4..b.len()).find(|&i| t.is_char_boundary(i) && is_link(i)) else { return n };
    // 最初の残基の始まり: 括弧の外の空白か、閉じていない括弧の直後か、頭
    let mut d = 0i32;
    let mut st = 0;
    for k in (0..p1).rev() {
        match b[k] {
            b')' | b']' | b'}' => d += 1,
            b'(' | b'[' | b'{' => {
                if d == 0 {
                    st = k + 1;
                    break;
                }
                d -= 1;
            }
            b' ' if d == 0 => {
                st = k + 1;
                break;
            }
            _ => {}
        }
    }
    // `Quercetin 3-galactosyl-(1->2)-rhamnoside`: アグリコンの位置 `3-`/`3-O-` は鎖の外に残す
    if st > 0 && b[st - 1] == b' ' {
        let mut k = st;
        while k < p1 && (b[k].is_ascii_digit() || b[k] == b'\'') {
            k += 1;
        }
        // (`octyl 2-acetamido-2-deoxy-…osyl-(1->2)-`: 糖の置換基)
        let own = lo[k..p1].contains("deoxy") || ["-acet", "-amin", "-azid", "-methyl", "-sulf", "-fluor"].iter().any(|x| lo[k..p1].starts_with(x));
        if k > st && b.get(k) == Some(&b'-') && !own {
            k += 1;
            if t[k..].starts_with("O-") {
                k += 2;
            }
            st = k;
        }
    }
    let mut residues: Vec<(usize, usize)> = vec![(st, p1)];
    let mut locs: Vec<String> = vec![];
    let mut q = p1;
    let end;
    loop {
        let (e, loc) = glyco_linkage(&t, q).unwrap();
        locs.push(loc);
        // 次の残基: 括弧の外で次の結合か終わりまで
        let rs = e;
        let mut d = 0i32;
        let mut k = rs;
        let mut next = None;
        while k < b.len() {
            match b[k] {
                b'(' | b'{' => d += 1,
                b'[' | b']' if d == 0 => return n,
                b'[' => d += 1,
                b')' | b'}' | b']' => {
                    if d == 0 {
                        break;
                    }
                    d -= 1;
                }
                b' ' if d == 0 => break,
                _ => {}
            }
            if d == 0 && t.is_char_boundary(k) && k > rs && is_link(k) {
                next = Some(k);
                break;
            }
            k += 1;
        }
        match next {
            Some(nx) => {
                residues.push((rs, nx));
                q = nx;
            }
            None => {
                residues.push((rs, k));
                end = k;
                break;
            }
        }
    }
    if residues.iter().any(|&(a, z)| a >= z) {
        return n;
    }
    // 最後の残基も糖 (`...furanosyl-hydroxyproline` は糖でない母体)、受け手の位置が `4-thio` なら S の結合で別物
    let last = lo[residues[residues.len() - 1].0..residues[residues.len() - 1].1].to_string();
    if !["ose", "oside", "osyl", "osid", "uronic acid", "uronate", "onic acid", "osiduronic"].iter().any(|x| last.ends_with(x)) {
        return n;
    }
    for (j, &(a, z)) in residues.iter().enumerate().skip(1) {
        if lo[a..z].contains(&format!("{}-thio", locs[j - 1])) {
            return n;
        }
    }
    // 立体も環も書いていない糖の語は PubChem の既定 (flavonoid_glycoside_word と同じ):
    // β-D-gluco/galacto/xylopyranosyl, α-L-rhamnopyranosyl
    let res_text = |a: usize, z: usize| -> String {
        let w = &t[a..z];
        let lw = w.to_ascii_lowercase();
        let lw = lw.strip_prefix("o-").unwrap_or(&lw);
        const DEF: &[(&str, &str)] = &[
            ("glucosyl", "beta-D-glucopyranosyl"),
            ("galactosyl", "beta-D-galactopyranosyl"),
            ("xylosyl", "beta-D-xylopyranosyl"),
            ("rhamnosyl", "alpha-L-rhamnopyranosyl"),
            ("glucoside", "beta-D-glucopyranoside"),
            ("galactoside", "beta-D-galactopyranoside"),
            ("xyloside", "beta-D-xylopyranoside"),
            ("rhamnoside", "alpha-L-rhamnopyranoside"),
        ];
        DEF.iter().find(|(k, _)| lw == *k).map_or_else(|| w.strip_prefix("O-").unwrap_or(w).to_string(), |(_, v)| v.to_string())
    };
    let mut acc = res_text(residues[0].0, residues[0].1);
    for (j, &(a, z)) in residues.iter().enumerate().skip(1) {
        acc = format!("{}-O-({acc})-{}", locs[j - 1], res_text(a, z));
    }
    glyco_chain(assemble(&n, &[Piece::Src(0..st), Piece::Lit(&acc, st), Piece::Src(end..t.len())]))
}

/// 単糖・配糖体を環形テンプレートの名前に:
/// - `alpha-D-glucopyranosyl` → `1-deoxy-alpha-D-glucopyranos-1-yl` (1 位の OH を外した所に付く; 立体はテンプレートのまま)
/// - `methyl beta-D-glucopyranoside` → `1-O-methyl-beta-D-glucopyranose`
/// - `D-glucose` → `D-glucopyranose`, `lactose` などの二糖
pub(super) fn carbohydrates(n: Normalized) -> Normalized {
    // `D-apio-beta-D-furanosyl` (CAS) → `beta-D-apiofuranosyl`
    let mut n = n;
    for a in ["alpha", "beta"] {
        let w = format!("d-apio-{a}-d-furanos");
        while let Some(i) = n.text.to_ascii_lowercase().find(&w) {
            let e = n.text.len();
            n = assemble(&n, &[Piece::Src(0..i), Piece::Lit(a, i), Piece::Lit("-D-apio", i), Piece::Src(i + w.len() - 7..e)]);
        }
    }
    // `3,5-di-(p-toluoyl)-…-D-ribofuranosyl`: O の書かれていない複数のアシル基 (糖の炭素には付かない)
    if n.text.contains("furanos") || n.text.contains("pyranos") {
        for m in ["di", "tri", "tetra", "bis"] {
            for a in ["p-toluoyl", "4-methylbenzoyl", "4-chlorobenzoyl", "p-chlorobenzoyl"] {
                for h in ["-", ""] {
                    let w = format!("-{m}{h}({a})");
                    while let Some(i) = n.text.find(&w).filter(|&i| i > 0 && n.text.as_bytes()[i - 1].is_ascii_digit() | n.text[..i].ends_with('\'')) {
                        let at = i + 1 + m.len();
                        let e = n.text.len();
                        n = assemble(&n, &[Piece::Src(0..at), Piece::Lit("-O-", at), Piece::Src(at + h.len()..e)]);
                    }
                }
            }
        }
    }
    let n = if n.text.contains("osyl-(") || n.text.contains("osyl(") { glyco_chain(n) } else { n };
    let n = glucuronide(n);
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains("pyranos") || lo.contains("furanos") {
        // `b-D-galactopyranosyl` → `beta-D-...`, `2-C-methyl` (C 上の置換 = H の置き換え) → `2-methyl`,
        // `pento-furanosyl` → `pentofuranosyl`
        let b = lo.as_bytes();
        for i in 0..b.len() {
            let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
            if lead && (lo[i..].starts_with("b-d-") || lo[i..].starts_with("b-l-") || lo[i..].starts_with("a-d-") || lo[i..].starts_with("a-l-")) {
                let w = if b[i] == b'b' { "beta" } else { "alpha" };
                return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Lit(w, i), Piece::Src(i + 1..t.len())]));
            }
            // `beta-Darabinofuranosyl` (ハイフン落ち) → `beta-D-arabinofuranosyl`
            if lo[i..].starts_with("a-d") || lo[i..].starts_with("a-l") {
                let r = &lo[i + 3..];
                if (lo[..i].ends_with("bet") || lo[..i].ends_with("alph")) && ["arabino", "ribo", "xylo", "lyxo", "gluco", "galacto", "manno", "erythro", "threo"].iter().any(|p| r.starts_with(p)) {
                    return carbohydrates(assemble(&n, &[Piece::Src(0..i + 3), Piece::Lit("-", i + 3), Piece::Src(i + 3..t.len())]));
                }
            }
            // `2,4-di-C-methyl` → `2,4-dimethyl`
            for m in ["di-c-", "tri-c-", "bis-c-"] {
                if i > 1 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() && lo[i..].starts_with(m) && lo[i + m.len()..].starts_with(|c: char| c.is_ascii_lowercase() || c == '(') {
                    let k = m.len() - 3;
                    return carbohydrates(assemble(&n, &[Piece::Src(0..i + k), Piece::Src(i + m.len()..t.len())]));
                }
            }
            if i > 0 && b[i - 1].is_ascii_digit() && lo[i..].starts_with("-c-") && lo[i + 3..].starts_with(|c: char| c.is_ascii_lowercase() || c == '(') {
                return carbohydrates(assemble(&n, &[Piece::Src(0..i + 1), Piece::Src(i + 3..t.len())]));
            }
        }
        // `9H-(2-C-methyl-beta-D-ribofuranosyl)adenine`: 指示水素の形の位置 = glycosyl の付く N
        for i in 1..b.len().saturating_sub(3) {
            if b[i - 1].is_ascii_digit() && lo[i..].starts_with("h-(") && (i < 2 || !b[i - 2].is_ascii_digit()) {
                let close = {
                    let mut d = 0;
                    let mut e = None;
                    for (k, c) in lo[i + 2..].char_indices() {
                        match c {
                            '(' | '[' => d += 1,
                            ')' | ']' => {
                                d -= 1;
                                if d == 0 {
                                    e = Some(i + 2 + k);
                                    break;
                                }
                            }
                            _ => {}
                        }
                    }
                    e
                };
                if let Some(e) = close {
                    if lo[i + 3..e].ends_with("osyl") || lo[i + 3..e].ends_with("os-1-yl") {
                        return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 1..t.len())]));
                    }
                }
            }
        }
        for w in ["pento-furanos", "pento-pyranos", "hexo-pyranos", "hexo-furanos"] {
            if let Some(i) = lo.find(w) {
                let h = w.find('-').unwrap();
                return carbohydrates(assemble(&n, &[Piece::Src(0..i + h), Piece::Src(i + h + 1..t.len())]));
            }
        }
        // デオキシ糖の立体の接頭語 (2-Carb-9): 2-deoxy の `D-erythro-pento` = D-ribo、`D-arabino-hexo` = D-gluco など
        // deoxy の位置 (`2-deoxy`, `2,6-dideoxy`, `3-amino-2,3,6-trideoxy`)
        let mut dx: Vec<u32> = vec![];
        for (k, _) in lo.match_indices("deoxy") {
            let mut h = &lo[..k];
            for m in ["di", "tri", "tetra"] {
                if let Some(x) = h.strip_suffix(m) {
                    h = x;
                    break;
                }
            }
            let Some(h) = h.strip_suffix('-') else { continue };
            let st = h.after_last(|c: char| !(c.is_ascii_digit() || c == ','));
            // (`13-deoxy` などの大きい位置はアグリコンのもの)
            if st > 0 && h.as_bytes()[st - 1].is_ascii_alphanumeric() {
                continue;
            }
            dx.extend(h[st..].split(',').filter_map(|x| x.parse::<u32>().ok()).filter(|&x| x <= 6));
        }
        let deoxy2 = dx.contains(&2);
        // 2,3-dideoxy: C3 に置換基 (`3-amino-2,3,6-trideoxy`) があれば立体中心のまま (C2 だけ外れる)
        let sub3 = ["3-amino", "3-acetamido", "3-azido", "3-fluoro", "3-c-methyl", "3-(dimethylamino)", "3-dimethylamino", "3-(methylamino)", "3-o-"].iter().any(|x| lo.contains(x)) || lo.contains("-3-(") && lo.contains("amino)") ;
        let dideoxy23 = deoxy2 && dx.contains(&3) && !sub3;
        // 3-deoxy だけ: 残る C2, C4 (, C5) の配置。erythro-pento (C2, C4 同じ側) = ribo、threo = arabino
        let deoxy3 = !deoxy2 && dx.contains(&3);
        // 4-deoxy (ピラノース) と 5-deoxy (フラノース) のヘキソース: 残る 3 つの中心の配置。同じ並びをもつ糖で書ける
        // (4 位に置換基があれば中心は残り、この書き方にはならない)
        let sub4 = ["4-amino", "4-acetamido", "4-azido", "4-fluoro", "4-c-", "4-thio", "4-chloro", "5-c-", "5-amino", "5-thio"].iter().any(|x| lo.contains(x));
        let only = |x: u32| dx.contains(&x) && !dx.iter().any(|d| *d != x && *d != 6) && !sub4;
        const CFG: &[(&str, &str, u8)] = &[
            ("erythro-pento", "ribo", 1), ("threo-pento", "xylo", 1), ("glycero-pento", "ribo", 2),
            ("arabino-hexo", "gluco", 1), ("lyxo-hexo", "galacto", 1), ("ribo-hexo", "allo", 1), ("xylo-hexo", "gulo", 1),
            ("erythro-hexo", "gluco", 2), ("threo-hexo", "galacto", 2),
            ("erythro-pento", "ribo", 3), ("threo-pento", "arabino", 3),
            ("ribo-hexo", "allo", 4), ("arabino-hexo", "altro", 4), ("xylo-hexo", "gluco", 4), ("lyxo-hexo", "manno", 4),
            ("arabino-hexo", "manno", 3), ("ribo-hexo", "gluco", 3), ("xylo-hexo", "galacto", 3), ("lyxo-hexo", "talo", 3),
        ];
        for &(w, stem, need) in CFG {
            let ok = match need {
                1 => deoxy2,
                2 => dideoxy23,
                4 => only(4) && lo.contains(&format!("{w}pyranos")) || only(5) && lo.contains(&format!("{w}furanos")),
                _ => deoxy3,
            };
            if !ok {
                continue;
            }
            for ring in ["pyranos", "furanos"] {
                let pat = format!("{w}{ring}");
                if let Some(i) = lo.find(&pat) {
                    if i >= 2 && (lo[..i].ends_with("d-") || lo[..i].ends_with("l-")) {
                        let lit = format!("{stem}{ring}");
                        return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(i + pat.len()..t.len())]));
                    }
                }
            }
        }
    }
    // 二糖の慣用名 (語全体)
    const DISACCH: &[(&str, &str)] = &[
        ("lactose", "4-O-beta-D-galactopyranosyl-D-glucopyranose"),
        ("maltose", "4-O-alpha-D-glucopyranosyl-D-glucopyranose"),
        ("cellobiose", "4-O-beta-D-glucopyranosyl-D-glucopyranose"),
        ("sucrose", "beta-D-fructofuranosyl alpha-D-glucopyranoside"),
        ("trehalose", "alpha-D-glucopyranosyl alpha-D-glucopyranoside"),
        ("d-glucosamine", "2-amino-2-deoxy-D-glucopyranose"),
        ("glucosamine", "2-amino-2-deoxy-D-glucopyranose"),
        ("n-acetyl-d-glucosamine", "2-acetamido-2-deoxy-D-glucopyranose"),
        ("n-acetylglucosamine", "2-acetamido-2-deoxy-D-glucopyranose"),
        ("d-galactosamine", "2-amino-2-deoxy-D-galactopyranose"),
        ("n-acetyl-d-galactosamine", "2-acetamido-2-deoxy-D-galactopyranose"),
        ("2-deoxy-d-ribose", "2-deoxy-D-ribopyranose"),
        ("d-glucuronic acid", "D-glucopyranuronic acid"),
        ("d-galacturonic acid", "D-galactopyranuronic acid"),
        ("d-mannosamine", "2-amino-2-deoxy-D-mannopyranose"),
        ("d-fructose", "D-fructopyranose"),
        ("lactulose", "4-O-beta-D-galactopyranosyl-beta-D-fructofuranose"),
        ("melibiose", "6-O-alpha-D-galactopyranosyl-D-glucopyranose"),
        ("isomaltose", "6-O-alpha-D-glucopyranosyl-D-glucopyranose"),
        ("raffinose", "beta-D-fructofuranosyl 6-O-alpha-D-galactopyranosyl-alpha-D-glucopyranoside"),
        // アルジトール・アルドン酸・アルダル酸 (鎖。CIP は PubChem の参照から)。xylitol, ribitol の
        // 3 位は擬似不斉 (r/s。D-キシロース・D-リボースを還元した形で確かめた)
        ("d-glucitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("sorbitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("d-sorbitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("galactitol", "(2R,3S,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("dulcitol", "(2R,3S,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("mannitol", "(2R,3R,4R,5R)-hexane-1,2,3,4,5,6-hexol"),
        ("d-mannitol", "(2R,3R,4R,5R)-hexane-1,2,3,4,5,6-hexol"),
        ("l-iditol", "(2S,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("xylitol", "(2R,3r,4S)-pentane-1,2,3,4,5-pentol"),
        ("ribitol", "(2R,3s,4S)-pentane-1,2,3,4,5-pentol"),
        ("adonitol", "(2R,3s,4S)-pentane-1,2,3,4,5-pentol"),
        ("d-arabinitol", "(2R,4R)-pentane-1,2,3,4,5-pentol"),
        ("d-arabitol", "(2R,4R)-pentane-1,2,3,4,5-pentol"),
        ("l-arabinitol", "(2S,4S)-pentane-1,2,3,4,5-pentol"),
        ("l-arabitol", "(2S,4S)-pentane-1,2,3,4,5-pentol"),
        ("d-threitol", "(2R,3R)-butane-1,2,3,4-tetrol"),
        ("l-threitol", "(2S,3S)-butane-1,2,3,4-tetrol"),
        ("erythritol", "(2R,3S)-butane-1,2,3,4-tetrol"),
        ("meso-erythritol", "(2R,3S)-butane-1,2,3,4-tetrol"),
        ("l-rhamnitol", "(2S,3S,4S,5S)-hexane-1,2,3,4,5-pentol"),
        ("gluconic acid", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid"),
        ("d-gluconic acid", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid"),
        ("glucaric acid", "(2S,3S,4S,5R)-2,3,4,5-tetrahydroxyhexanedioic acid"),
        ("d-glucaric acid", "(2S,3S,4S,5R)-2,3,4,5-tetrahydroxyhexanedioic acid"),
        ("ascorbic acid", "(2R)-2-[(1S)-1,2-dihydroxyethyl]-3,4-dihydroxy-2H-furan-5-one"),
        ("l-ascorbic acid", "(2R)-2-[(1S)-1,2-dihydroxyethyl]-3,4-dihydroxy-2H-furan-5-one"),
    ];
    for &(w, rep) in DISACCH {
        if lo == w {
            return carbohydrates(assemble(&n, &[Piece::Lit(rep, 0)]));
        }
        for tail in [" hydrochloride", " monohydrate", " hydrate"] {
            if lo.strip_suffix(tail) == Some(w) {
                return carbohydrates(assemble(&n, &[Piece::Lit(rep, 0), Piece::Src(w.len()..t.len())]));
            }
        }
    }
    let b = lo.as_bytes();
    for &(stem, keto) in SUGAR_STEMS {
        let mut from = 0;
        while let Some(k) = lo[from..].find(stem).map(|k| k + from) {
            from = k + stem.len();
            // 直前は `D-`/`L-`。`hexo`/`pento` は立体なしでも (`2,6-dideoxyhexopyranosyl`, `(pentofuranosyl)`):
            // ただし配置の接頭語 (`erythro-pento`) が前にあるものは別
            let bare_stem = matches!(stem, "hexo" | "pento");
            let plen = if k >= 2 && (lo[..k].ends_with("d-") || lo[..k].ends_with("l-")) {
                2
            } else if bare_stem
                && (lo[k + stem.len()..].starts_with("pyranos") || lo[k + stem.len()..].starts_with("furanos") || lo[k + stem.len()..].starts_with("pyranuronosyl"))
                && (!lo[..k].ends_with("o-") || lo[..k].ends_with("-o-"))
            {
                0
            } else {
                continue;
            };
            if bare_stem && plen == 2 {
                continue;
            }
            // 糖の語の前に続く `deoxy` (`2,6-dideoxyhexo...`) は別の接頭語にする
            let glue = if plen == 0 && k > 0 && (b[k - 1].is_ascii_alphabetic() || matches!(b[k - 1], b')' | b']')) { "-" } else { "" };
            let rest = &lo[k + stem.len()..];
            let pos = if keto { "2" } else { "1" };
            // glycosyl
            // (`pyranuronosyl` はウロン酸のテンプレート。アシル基 `...uronoyl` ではない)
            for ring in ["pyranosyl", "furanosyl", "pyranuronosyl", "furanuronosyl"] {
                if rest.starts_with(ring) {
                    let e = k + stem.len() + ring.len();
                    // 置換基の始まり (`alpha-`/`beta-` を含む)
                    let mut st = k - plen;
                    for an in ["alpha-", "beta-"] {
                        if lo[..st].ends_with(an) {
                            st -= an.len();
                        }
                    }
                    // `...pyranosyl` → `...pyranos`
                    let core = &t[st..e - 2];
                    let next = b.get(e).copied();
                    let bare = matches!(next, None | Some(b' ' | b')' | b']' | b'}'));
                    let lit = if bare {
                        format!("{glue}{pos}-deoxy-{core}-{pos}-yl")
                    } else {
                        format!("{glue}({pos}-deoxy-{core}-{pos}-yl)")
                    };
                    return carbohydrates(assemble(&n, &[Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(e..t.len())]));
                }
            }
            // `D-glucose` → `D-glucopyranose` (`alpha-D-glucose` も)
            if rest.starts_with("se") && !rest[2..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                let e = k + stem.len();
                return carbohydrates(assemble(&n, &[Piece::Src(0..e), Piece::Lit("pyranose", e), Piece::Src(e + 2..t.len())]));
            }
            // glycoside `methyl beta-D-glucopyranoside`
            for ring in ["pyranoside", "furanoside"] {
                if rest.starts_with(ring) && !rest[ring.len()..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                    // 前の語がアグリコン
                    let mut st = k - plen;
                    for an in ["alpha-", "beta-"] {
                        if lo[..st].ends_with(an) {
                            st -= an.len();
                        }
                    }
                    // 糖の接頭語 (`2,3,4,6-tetra-O-acetyl-`) は糖の語の頭から
                    let ws = lo[..st].rfind(' ');
                    let Some(ws) = ws else { continue };
                    let e = k + stem.len() + ring.len();
                    // `Quercetin 3-O-alpha-D-arabinopyranoside`, `Kaempferol 7-O-beta-D-glucopyranoside`:
                    // 糖の語がロカント (+ O-) で始まるならその位置の O-グリコシル → `3-O-(...pyranosyl)quercetin`
                    {
                        let w = &t[ws + 1..e];
                        let lw = w.as_bytes();
                        let mut q = 0;
                        while q < lw.len() && (lw[q].is_ascii_digit() || lw[q] == b'\'') {
                            q += 1;
                        }
                        let ag = &t[..ws];
                        if q > 0 && lw.get(q) == Some(&b'-') && !ag.contains(' ') && !ag.is_empty() && !ag.to_ascii_lowercase().ends_with("yl") && e == t.len() {
                            let loc = &w[..q];
                            let body = w[q + 1..].strip_prefix("O-").unwrap_or(&w[q + 1..]);
                            // `...pyranoside` → `...pyranosyl`
                            let gly = format!("{}yl", &body[..body.len() - 3]);
                            let lit = format!("{loc}-O-({gly})");
                            return carbohydrates(assemble(&n, &[Piece::Lit(&lit, 0), Piece::Src(0..ws)]));
                        }
                    }
                    let ag_st = lo[..ws].rfind(' ').map_or(0, |x| x + 1);
                    let ag = &t[ag_st..ws];
                    if ag.is_empty() || !ag.to_ascii_lowercase().ends_with("yl") {
                        continue;
                    }
                    // `...pyranoside` → `...pyranose`
                    let sugar = format!("{}e", &t[ws + 1..e - 3]);
                    let ag_l = if ag.contains(['-', ',', '(', '[', ' ']) { format!("({ag})") } else { ag.to_string() };
                    let lit = format!("{pos}-O-{ag_l}-{sugar}");
                    return carbohydrates(assemble(&n, &[Piece::Src(0..ag_st), Piece::Lit(&lit, ag_st), Piece::Src(e..t.len())]));
                }
            }
        }
    }
    n
}

/// フラボノイドの `luteolin 7-methyl ether`, `quercetin 3,4'-dimethyl ether`: O の位置の接頭語にする
/// (`O7-methylluteolin`, `O3,O4'-dimethylquercetin`)。
/// フラボノイドの配糖体の語 `Apigenin 7-methyl ether 4'-glucoside`, `Quercetin 3,7-diglucoside`,
/// `Myricetin 7-rhamnoside-3'-xyloside`: O-グリコシルの接頭語にする。糖は PubChem の既定
/// (β-D-gluco/galacto/xylopyranosyl, α-L-rhamnopyranosyl, β-D-glucopyranuronosyl) を系統名と CIP で書く。
pub(super) fn flavonoid_glycoside_word(n: Normalized) -> Normalized {
    const SUGARS: [(&str, &str); 5] = [
        ("glucoside", "(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("galactoside", "(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("rhamnoside", "(2S,3R,4R,5R,6S)-3,4,5-trihydroxy-6-methyloxan-2-yl"),
        ("xyloside", "(2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl"),
        ("glucuronide", "(2S,3R,4S,5S,6S)-6-carboxy-3,4,5-trihydroxyoxan-2-yl"),
    ];
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let (base, word) = (&t[..sp], &t[sp + 1..]);
    let head = base.split(' ').next().unwrap_or("").to_ascii_lowercase();
    let rest = &base[head.len()..];
    // 母体は 1 語、続いてよいのは ` 7-methyl ether` だけ
    if !FLAVONOIDS.iter().any(|x| head.ends_with(x)) || !(rest.is_empty() || rest.ends_with(" ether") && rest.matches(' ').count() == 2) {
        return n;
    }
    let lw = word.to_ascii_lowercase();
    let mut pre = String::new();
    let mut q = 0usize;
    while q < lw.len() {
        // ロカント
        let st = q;
        while q < lw.len() && (lw.as_bytes()[q].is_ascii_digit() || matches!(lw.as_bytes()[q], b'\'' | b',')) {
            q += 1;
        }
        let locs: Vec<&str> = word[st..q].split(',').collect();
        if q == st || lw.as_bytes().get(q) != Some(&b'-') || !locs.iter().all(|l| !l.is_empty() && !l.starts_with('\'') && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit())) {
            return n;
        }
        q += 1;
        if lw[q..].starts_with("o-") {
            q += 2;
        }
        let mult = match locs.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return n,
        };
        if !lw[q..].starts_with(mult) {
            return n;
        }
        q += mult.len();
        let Some(&(name, sys)) = SUGARS.iter().find(|(nm, _)| lw[q..].starts_with(nm)) else { return n };
        q += name.len();
        if q < lw.len() {
            if lw.as_bytes()[q] != b'-' {
                return n;
            }
            q += 1;
        }
        let ol = locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(",");
        let m = match locs.len() {
            1 => "",
            2 => "bis",
            _ => "tris",
        };
        pre.push_str(&format!("{ol}-{m}[{sys}]-"));
    }
    if pre.is_empty() {
        return n;
    }
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

pub(super) fn flavonoid_ether_word(n: Normalized) -> Normalized {
    const FLAV: [&str; 14] = ["chrysin", "apigenin", "luteolin", "kaempferol", "quercetin", "myricetin", "galangin", "fisetin", "baicalein", "quercetagetin", "gossypetin", "morin", "genistein", "daidzein"];
    let t = n.text.clone();
    let Some(body) = t.strip_suffix(" ether") else { return n };
    let Some(sp) = body.rfind(' ') else { return n };
    let (base, word) = (&body[..sp], &body[sp + 1..]);
    let lc = base.to_ascii_lowercase();
    if base.contains(' ') || !FLAV.iter().any(|x| lc.ends_with(x)) {
        return n;
    }
    let Some((locs, alkyl)) = word.split_once('-') else { return n };
    let locs: Vec<&str> = locs.split(',').collect();
    if !locs.iter().all(|l| !l.is_empty() && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit()) && !l.starts_with('\'')) {
        return n;
    }
    let mult = match locs.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        _ => return n,
    };
    let alkyl = alkyl.to_ascii_lowercase();
    let Some(r) = alkyl.strip_prefix(mult) else { return n };
    if !["methyl", "ethyl", "propyl", "butyl", "benzyl", "acetyl"].contains(&r) {
        return n;
    }
    let pre = format!("{}-{alkyl}-", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

pub(super) const FLAVONOIDS: [&str; 14] = ["chrysin", "apigenin", "luteolin", "kaempferol", "quercetin", "myricetin", "galangin", "fisetin", "baicalein", "quercetagetin", "gossypetin", "morin", "genistein", "daidzein"];

/// 単糖の語幹 (環形のテンプレートがあるもの)。ケトースは 2 位がアノマー炭素
pub(super) const SUGAR_STEMS: &[(&str, bool)] = &[
    ("gluco", false), ("manno", false), ("galacto", false), ("allo", false), ("altro", false), ("gulo", false), ("ido", false),
    ("talo", false), ("ribo", false), ("arabino", false), ("xylo", false), ("lyxo", false), ("fuco", false), ("rhamno", false),
    ("quinovo", false), ("fructo", true), ("sorbo", true), ("tagato", true), ("psico", true), ("threo", false), ("erythro", false), ("apio", false),
    // 立体を書かない `hexopyranosyl`, `pentofuranosyl` (D-/L- なし)
    ("hexo", false), ("pento", false),
    // `D-glycero-beta-D-gluco-heptopyranose` を書き直した形
    ("eryhexeno", false), ("thrhexeno", false), ("duahexeno", false), ("glypenteno", false),
    ("dgglucohepto", false), ("lgglucohepto", false), ("dgmannohepto", false), ("lgmannohepto", false), ("dggalactohepto", false), ("lggalactohepto", false),
];

/// 立体のないアルジトール `1-deoxy-1-(methylamino)hexitol`, `1,6-dideoxy-1,6-diiodohexitol`, `pentitol` →
/// `1-(methylamino)hexane-2,3,4,5,6-pentol` (deoxy の位置の OH を除く)。配置の語 (`D-ribo-`)・`O-`・anhydro は扱わない。
pub(super) fn bare_alditol(n: Normalized) -> Normalized {
    const ALD: &[(&str, usize, &str)] = &[("hexitol", 6, "hexan"), ("pentitol", 5, "pentan"), ("tetritol", 4, "butan")];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for &(w, nc, chain) in ALD {
        let Some(k) = lo.find(w) else { continue };
        let after = &lo[k + w.len()..];
        if !(after.is_empty() || after.starts_with(' ') || after.starts_with("--") || after.starts_with(';')) {
            continue;
        }
        // 語の頭: 括弧の外の空白か `--` の後
        let mut depth = 0i32;
        let mut s0 = 0;
        let bb = lo.as_bytes();
        for i in (0..k).rev() {
            match bb[i] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 => {
                    s0 = i + 1;
                    break;
                }
                b'-' if depth == 0 && i > 0 && bb[i - 1] == b'-' => {
                    s0 = i + 1;
                    break;
                }
                _ => {}
            }
        }
        let pre = &t[s0..k];
        // 括弧の外のハイフンで切る
        let mut toks: Vec<&str> = Vec::new();
        let mut depth = 0i32;
        let mut st = 0;
        for (i, c) in pre.char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 => {
                    toks.push(&pre[st..i]);
                    st = i + 1;
                }
                _ => {}
            }
        }
        if st < pre.len() {
            toks.push(&pre[st..]);
        }
        let bad = toks.iter().any(|x| {
            let x = x.to_ascii_lowercase();
            matches!(x.as_str(), "o" | "d" | "l" | "dl" | "meso") || x.contains("anhydro") || x.ends_with("ribo") || x.ends_with("arabino") || x.ends_with("xylo") || x.ends_with("lyxo") || x.ends_with("gluco") || x.ends_with("galacto") || x.ends_with("manno") || x.ends_with("erythro") || x.ends_with("threo")
        });
        if bad || pre.contains("O,") || pre.contains(",O") {
            continue;
        }
        let mut ols: Vec<usize> = (1..=nc).collect();
        let mut kept: Vec<&str> = Vec::new();
        let mut i = 0;
        while i < toks.len() {
            let is_locs = |x: &str| !x.is_empty() && x.split(',').all(|y| y.parse::<usize>().is_ok_and(|v| (1..=nc).contains(&v)));
            if i + 1 < toks.len() && is_locs(toks[i]) && ["deoxy", "dideoxy", "trideoxy", "tetradeoxy"].contains(&toks[i + 1].to_ascii_lowercase().as_str()) {
                for y in toks[i].split(',') {
                    let v: usize = y.parse().unwrap();
                    ols.retain(|&o| o != v);
                }
                i += 2;
                continue;
            }
            kept.push(toks[i]);
            i += 1;
        }
        if ols.is_empty() {
            continue;
        }
        let mult = ["", "", "di", "tri", "tetr", "pent", "hex"][ols.len()];
        let locs: Vec<String> = ols.iter().map(|o| o.to_string()).collect();
        let base = if ols.len() == 1 { format!("{chain}-{}-ol", locs[0]) } else { format!("{chain}e-{}-{mult}ol", locs.join(",")) };
        let mut prefix = kept.join("-");
        if !prefix.is_empty() && !prefix.ends_with(')') && !prefix.ends_with(']') && !prefix.ends_with(|c: char| c.is_ascii_alphabetic()) {
            prefix.push('-');
        }
        let new = format!("{prefix}{base}");
        let pieces = [Piece::Src(0..s0), Piece::Lit(&new, s0), Piece::Src(k + w.len()..t.len())];
        return assemble(&n, &pieces);
    }
    n
}

/// 置換した α,α-トレハロース `2-O-palmitoyl-2'-O-sulfo-3-O-X-alpha,alpha-trehalose`, `6,6'-di-O-acyl-alpha,alpha-D-trehalose` →
/// 番号に ' の付く側を glucopyranosyl、付かない側を glucopyranoside に分ける
pub(super) fn substituted_trehalose(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some((k, tail)) = ["-alpha,alpha-d-trehalose", "-alpha,alpha-trehalose"].iter().find_map(|w| lo.find(w).map(|k| (k, w.len()))) else {
        return n;
    };
    let after = &lo[k + tail..];
    if !(after.is_empty() || after.starts_with(' ')) {
        return n;
    }
    // 語の頭
    let s0 = lo[..k].rfind(' ').map_or(0, |p| p + 1);
    let pre = &t[s0..k];
    let mut toks: Vec<&str> = Vec::new();
    let mut depth = 0i32;
    let mut st = 0;
    for (i, c) in pre.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            '-' if depth == 0 => {
                toks.push(&pre[st..i]);
                st = i + 1;
            }
            _ => {}
        }
    }
    toks.push(&pre[st..]);
    let is_locs = |x: &str| !x.is_empty() && x.split(',').all(|y| !y.is_empty() && y.trim_end_matches('\'').bytes().all(|c| c.is_ascii_digit()) && y.len() - y.trim_end_matches('\'').len() <= 1 && !y.starts_with('\''));
    // (位置番号, 残りの語)
    let mut groups: Vec<(Vec<String>, Vec<String>)> = Vec::new();
    for x in toks {
        if is_locs(x) {
            groups.push((x.split(',').map(|y| y.to_string()).collect(), Vec::new()));
        } else if let Some(g) = groups.last_mut() {
            g.1.push(x.to_string());
        } else {
            return n;
        }
    }
    const MULT: &[&str] = &["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa"];
    let strip_mult = |w: &str, k: usize| -> String {
        if k < 2 {
            return w.to_string();
        }
        let lw = w.to_ascii_lowercase();
        for m in ["octa", "hepta", "hexa", "penta", "tetra", "tri", "di", "bis", "tris", "tetrakis"] {
            if let Some(r) = lw.strip_prefix(m) {
                return w[w.len() - r.len()..].to_string();
            }
        }
        w.to_string()
    };
    let mut side: [Vec<String>; 2] = [Vec::new(), Vec::new()];
    for (locs, rest) in &groups {
        if rest.is_empty() {
            return n;
        }
        let mut rest: Vec<String> = rest.clone();
        // 掛け数の語 (`hexa-O-benzyl` の hexa) か語頭の掛け数 (`dideoxy`) を外す
        if MULT.iter().skip(2).any(|m| rest[0].eq_ignore_ascii_case(m)) || ["bis", "tris", "tetrakis"].iter().any(|m| rest[0].eq_ignore_ascii_case(m)) {
            rest.remove(0);
            if rest.is_empty() {
                return n;
            }
        } else {
            rest[0] = strip_mult(&rest[0], locs.len());
        }
        // `2-octadecanoyl` (O を省いたアシル) → `2-O-octadecanoyl`
        if rest.len() == 1 && rest[0].to_ascii_lowercase().ends_with("oyl") {
            rest.insert(0, "O".into());
        }
        for (si, primed) in [(0usize, false), (1usize, true)] {
            let l: Vec<String> = locs.iter().filter(|x| x.ends_with('\'') == primed).map(|x| x.trim_end_matches('\'').to_string()).collect();
            if l.is_empty() {
                continue;
            }
            let mut r = rest.clone();
            if l.len() > 1 {
                if r[0] == "O" || r[0] == "N" {
                    r.insert(0, MULT[l.len().min(8)].to_string());
                } else {
                    r[0] = format!("{}{}", MULT[l.len().min(8)], r[0]);
                }
            }
            side[si].push(format!("{}-{}", l.join(","), r.join("-")));
        }
    }
    let part = |v: &Vec<String>| if v.is_empty() { String::new() } else { format!("{}-", v.join("-")) };
    let new = format!("{}alpha-D-glucopyranosyl {}alpha-D-glucopyranoside", part(&side[1]), part(&side[0]));
    assemble(&n, &[Piece::Src(0..s0), Piece::Lit(&new, s0), Piece::Src(k + tail..t.len())])
}

/// neuraminic acid の書き方の揺れ: `alpha-D-neuraminic acid` → `alphaneuraminic acid` (アノマーごとの母体)、
/// `5-N-acetyl` → `N-acetyl` (N は 5 位にしかない)、`D-neuraminic` の D- は外す
pub(super) fn neuraminic_forms(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(p) = lo.find("neuraminic acid") else { return n };
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // 母体の直前の `alpha-D-`, `beta-`, `D-` (と前の接頭語との間のハイフン)
    let mut st = p;
    let mut anomer = "";
    for (w, a) in [("d-", ""), ("alpha-", "alpha"), ("beta-", "beta"), ("alpha-d-", "alpha"), ("beta-d-", "beta")] {
        if lo[..p].ends_with(w) && w.len() > p - st {
            st = p - w.len();
            anomer = a;
        }
    }
    if st < p {
        hits.push((st, p, anomer.to_string()));
    }
    let mut i = 0;
    while let Some(k) = lo[i..st].find("5-n-") {
        let k = i + k;
        if k == 0 || matches!(lo.as_bytes()[k - 1], b'-' | b'(' | b' ' | b',') {
            hits.push((k, k + 4, "N-".to_string()));
        }
        i = k + 4;
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    let t = n.text.clone();
    replace_hits(n, &t, hits)
}

/// ヌクレオシドの `5'-thio` (糖の O を S に): `5'-S-methyl-5'-thioadenosine` → `5'-deoxy-5'-(methyl)sulfanyladenosine`,
/// `5'-thio-adenosine` → `5'-deoxy-5'-sulfanyladenosine`。糖のロカント (プライム付き) だけ。塩基の `4-thiouridine` はそのまま
pub(super) fn nucleoside_thio(n: Normalized) -> Normalized {
    const NUC: &[&str] = &["adenosine", "guanosine", "inosine", "uridine", "cytidine", "thymidine", "xanthosine"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("thio") {
        return n;
    }
    // 糖の thio の語 `5'-thio-` / `2',5'-dithio` の直後にヌクレオシド名
    let Some((ts, te, locs, ns)) = (|| {
        for (k, _) in lo.match_indices("thio") {
            let after = &lo[k + 4..];
            let after_d = after.strip_prefix('-').unwrap_or(after);
            let after_d = after_d.strip_prefix("2'-deoxy").map(|r| r.strip_prefix('-').unwrap_or(r)).unwrap_or(after_d);
            if !NUC.iter().any(|w| after_d.starts_with(w)) {
                continue;
            }
            let head = &lo[..k];
            let head = head.strip_suffix("tri").or_else(|| head.strip_suffix("di")).unwrap_or(head);
            let Some(h) = head.strip_suffix('-') else { continue };
            let st = h.after_last(|c: char| !(c.is_ascii_digit() || c == '\'' || c == ','));
            let locs: Vec<String> = h[st..].split(',').map(str::to_string).collect();
            // (`4'-thio` は環の O4' を S に置き換える別の意味: 扱わない)
            if locs.is_empty() || !locs.iter().all(|l| l.len() >= 2 && l != "4'" && l.ends_with('\'') && l[..l.len() - 1].bytes().all(|c| c.is_ascii_digit())) {
                continue;
            }
            if st > 0 && !lo[..st].ends_with('-') {
                continue;
            }
            let te = if after.starts_with('-') { k + 5 } else { k + 4 };
            return Some((st, te, locs, lo.len() - after_d.len()));
        }
        None
    })() else {
        return n;
    };
    let _ = ns;
    // `L-S-X-` の置換基 (X は次の括弧の外のプライム付きロカント `-N'-` まで)
    let mut out = String::new();
    let mut i = 0;
    let mut done: Vec<String> = Vec::new();
    let pre = &t[..ts];
    while i < pre.len() {
        let rest = &pre[i..];
        let hit = locs.iter().find(|l| rest.starts_with(&format!("{l}-S-")) && (i == 0 || matches!(pre.as_bytes()[i - 1], b'-' | b'(' | b' ')));
        let Some(l) = hit else {
            let c = rest.chars().next().unwrap();
            out.push(c);
            i += c.len_utf8();
            continue;
        };
        let xs = i + l.len() + 3;
        let mut d = 0i32;
        let mut xe = None;
        let pb = pre.as_bytes();
        for k in xs..pre.len() {
            match pb[k] {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => d -= 1,
                b'-' if d == 0 => {
                    let r = &pre[k + 1..];
                    let q = r.find('-').unwrap_or(r.len());
                    let loc = &r[..q];
                    let primed = !loc.is_empty() && loc.split(',').all(|x| x.ends_with('\'') && x.len() >= 2 && x[..x.len() - 1].bytes().all(|c| c.is_ascii_digit()));
                    // 次の接頭語 `-N-(3-phenylpropyl)`, `-2-chloro`: ここまでが完結した基 (`...yl`, `...)`) のとき
                    let x_done = ["yl", ")", "]", "}"].iter().any(|e| pre[xs..k].ends_with(e));
                    let locish = !loc.is_empty()
                        && loc.starts_with(|c: char| c.is_ascii_digit() || matches!(c, 'N' | 'O' | 'S' | 'C'))
                        && loc.bytes().all(|c| c.is_ascii_digit() || matches!(c, b'\'' | b',' | b'N' | b'O' | b'S' | b'C' | b'^' | b'(' | b')'));
                    if primed || x_done && locish && q < r.len() {
                        xe = Some(k);
                        break;
                    }
                }
                _ => {}
            }
        }
        let xe = xe.unwrap_or(pre.len().saturating_sub(1));
        if xe <= xs || pre.as_bytes().get(xe) != Some(&b'-') {
            return n;
        }
        let x = &pre[xs..xe];
        out.push_str(&format!("{l}-deoxy-{l}-({x})sulfanyl-"));
        done.push(l.clone());
        i = xe + 1;
    }
    for l in &locs {
        if !done.contains(l) {
            out.push_str(&format!("{l}-deoxy-{l}-sulfanyl-"));
        }
    }
    let _ = te;
    replace_hits(n, &t, vec![(0, te, out)])
}
