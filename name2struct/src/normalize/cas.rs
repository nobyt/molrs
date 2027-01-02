//! CAS の倒置名 (`Benzene, 1-chloro-`) とその修飾語。

use crate::AfterLast;
use super::*;

/// CAS・PubChem の `2-benzofuranyl`, `3-benzothienyl` は benzofuran-2-yl (`2-benzofuran` = isobenzofuran と読まない)
pub(super) fn cas_benzofuranyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for stem in ["benzofuranyl", "benzothienyl", "benzothiophenyl"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let base = &stem[..stem.len() - 2];
            let base = if base == "benzothien" { "benzothiophen" } else { base };
            let lit = format!("1-{base}-{}-yl", b[i - 2] as char);
            let pieces = [Piece::Src(0..i - 2), Piece::Lit(&lit, i - 2), Piece::Src(i + stem.len()..t.len())];
            return cas_benzofuranyl(assemble(&n, &pieces));
        }
    }
    // `2-benzofuranol`, `3-benzothiophenecarboxylic acid` (CAS): 接尾語が続く。`2-benzofuran` (isobenzofuran) ではない
    for (stem, base) in [("benzofuran", "benzofuran"), ("benzothiophene", "benzothiophen"), ("benzothiophen", "benzothiophen")] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            let j = i + stem.len();
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let rest = &lo[j..];
            if !rest.starts_with(|c: char| c.is_ascii_lowercase()) || rest.starts_with("yl") || rest.starts_with('e') || rest.starts_with("one") {
                continue;
            }
            let lit = format!("1-{base}-{}-", b[i - 2] as char);
            let pieces = [Piece::Src(0..i - 2), Piece::Lit(&lit, i - 2), Piece::Src(j..t.len())];
            return cas_benzofuranyl(assemble(&n, &pieces));
        }
    }
    n
}

/// CAS `Phosphoric acid, diethyl 2,2,2-trichloroethyl ester`, `Phosphoric acid, monooctyl ester`,
/// `Phosphonic acid, P-dodecyl-, diethyl ester`, `Sulfuric acid, monododecyl ester`: 多塩基の無機酸のエステル。
/// 残る OH は hydrogen / dihydrogen にする (`octyl dihydrogen phosphate`)
pub(super) fn cas_inorganic_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let (acid, oh, rest) = if let Some(r) = lo.strip_prefix("phosphoric acid, ") {
        ("phosphate", 3, r)
    } else if let Some(r) = lo.strip_prefix("phosphonic acid, ") {
        ("phosphonate", 2, r)
    } else if let Some(r) = lo.strip_prefix("sulfuric acid, ") {
        ("sulfate", 2, r)
    } else {
        return n;
    };
    // 後ろの `, compd. with ...`, `, dihydrate`, `, sodium salt (1:1)` はそのまま残す
    let (rest, tail) = match rest.find(" ester, ") {
        Some(k) if !rest[..k].contains(" ester") => (&rest[..k], &t[rest[k..].as_ptr() as usize - lo.as_ptr() as usize + " ester".len()..]),
        _ => match rest.strip_suffix(" ester") {
            Some(r) => (r, ""),
            None => return n,
        },
    };
    // P の置換基 `P-dodecyl-, ` / `(2-chloroethyl)-, `
    let (psub, esters) = match rest.split_once("-, ") {
        Some((p, e)) if acid == "phosphonate" && !e.contains(", ") => (Some(p.strip_prefix("p-").unwrap_or(p)), e),
        Some(_) => return n,
        None => (None, rest),
    };
    if esters.contains(", ") || esters.contains(';') || esters.is_empty() {
        return n;
    }
    // 深さ 0 の空白で語に分ける
    let mut words: Vec<&str> = Vec::new();
    let (mut depth, mut st) = (0i32, 0usize);
    for (i, c) in esters.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                words.push(&esters[st..i]);
                st = i + 1;
            }
            _ => {}
        }
    }
    words.push(&esters[st..]);
    // (`tridecyl`, `tricosyl` は鎖の名前)
    let chain_after = |w: &str| ["decyl", "cosyl", "acontyl"].contains(&w);
    let mut k = 0;
    let mut out: Vec<String> = Vec::new();
    for w in &words {
        let src = &t[w.as_ptr() as usize - lo.as_ptr() as usize..][..w.len()];
        let (m, body) = if let Some(b) = w.strip_prefix("mono") {
            (1, &src[4..][..b.len()])
        } else if let Some(b) = w.strip_prefix("bis(").or_else(|| w.strip_prefix("di")) {
            let _ = b;
            (2, src)
        } else if let Some(b) = w.strip_prefix("tris(").or_else(|| w.strip_prefix("tri")).filter(|b| !chain_after(b)) {
            let _ = b;
            (3, src)
        } else {
            (1, src)
        };
        if !body.ends_with("yl") && !body.ends_with("yl)") && !body.ends_with("ylene") {
            return n;
        }
        k += m;
        out.push(body.to_string());
    }
    if k > oh || k == 0 {
        return n;
    }
    let h = match oh - k {
        0 => "",
        1 => " hydrogen",
        _ => " dihydrogen",
    };
    let p = match psub {
        Some(p) => {
            let ps = &t[p.as_ptr() as usize - lo.as_ptr() as usize..][..p.len()];
            if ps.contains(['-', ',']) { format!("({ps})") } else { ps.to_string() }
        }
        None => String::new(),
    };
    let text = format!("{}{h} {p}{acid}{tail}", out.join(" "));
    assemble(&n, &[Piece::Lit(&text, 0)])
}

/// CAS の区切りの後の空白が落ちた形 (`...-4-piperidinyl)-,monohydrochloride`, `(E)` の後のハイフン抜け `, (E)`) を直す
pub(super) fn cas_hyphen_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for i in 1..b.len().saturating_sub(2) {
        if b[i - 1] == b'-' && b[i] == b',' && (b[i + 1].is_ascii_lowercase() || b[i + 1].is_ascii_uppercase() && b[i + 2].is_ascii_lowercase()) {
            hits.push((i + 1, i + 1, " ".to_string()));
        }
    }
    for tail in [", (E)", ", (Z)", ", (R)", ", (S)", ", (E,E)", ", (Z,Z)", ", (E,Z)", ", (Z,E)"] {
        if t.ends_with(tail) {
            hits.push((t.len(), t.len(), "-".to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// CAS の乗法の陽イオン `Ammonium, hexamethylenebis(trimethyl-, dibromide` (括弧は閉じない) →
/// `hexamethylenebis(trimethylammonium) dibromide`
pub(super) fn cas_onium_bis(n: Normalized) -> Normalized {
    // (Pyridinium, Phosphonium などは別の経路で読める)
    const HEADS: &[&str] = &["Ammonium"];
    let t = n.text.clone();
    let Some(head) = HEADS.iter().find(|h| t.starts_with(&format!("{h}, "))) else { return n };
    let body_st = head.len() + 2;
    // 本体は次の深さ 0 の `, ` まで。ただし `bis(` の括弧は閉じないので、深さは `bis(` を数えずに測る
    let rest = &t[body_st..];
    let Some(k) = rest.find("-, ") else { return n };
    let body = &rest[..k + 1];
    // 閉じていない最後の `bis(` / `tris(`
    let b = body.as_bytes();
    let mut stack: Vec<usize> = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => stack.push(i),
            b')' | b']' | b'}' => {
                stack.pop();
            }
            _ => {}
        }
    }
    if stack.len() != 1 {
        return n;
    }
    let open = stack[0];
    if !(body[..open].ends_with("bis") || body[..open].ends_with("tris")) {
        return n;
    }
    let close = match b[open] {
        b'[' => ']',
        b'{' => '}',
        _ => ')',
    };
    let tail = format!("{}{close} ", head.to_ascii_lowercase());
    // `oxalylbis(iminoethylene)bis(trimethyl-`: 括弧のない複合の連結基は括弧に入れる
    let mult_len = if body[..open].ends_with("tris") { 4 } else { 3 };
    let linker = &body[..open - mult_len];
    // (`oxydiethylene`, `thiodimethylene`, `iminoditrimethylene` も後で `oxybis(ethylene)` になる複合の連結基)
    let di_linker = linker.match_indices("di").any(|(p, _)| {
        p > 2 && linker.as_bytes()[p - 1].is_ascii_lowercase() && ["methylene", "ethylene", "trimethylene", "tetramethylene", "pentamethylene", "hexamethylene", "propylene", "phenylene"].iter().any(|w| linker[p + 2..].starts_with(w))
    });
    let wrap = (linker.contains("bis(") || di_linker) && !(linker.starts_with(['(', '[']) && matching_close(linker) == Some(linker.len() - 1));
    let link_end = body_st + open - mult_len;
    // `hexamethylenebis(1-methyl-3-(...)propyl)bis(dimethyl-`: 連結基の bis(...) の中が 1 価の基 (yl) なら、
    // それは各 N の置換基: `hexamethylenebis[(1-methyl-3-(...)propyl)dimethylammonium]`
    if wrap && linker.ends_with("yl)") {
        if let Some(bo) = linker.rfind("bis(").filter(|&p| matching_close(&linker[p + 3..]).map(|q| q + p + 3) == Some(linker.len() - 1)) {
            let x_st = body_st + bo + 4;
            let x_end = body_st + linker.len() - 1;
            let tail2 = format!("{}] ", head.to_ascii_lowercase());
            let pieces = [Piece::Src(body_st..x_st - 1), Piece::Lit("[(", x_st - 1), Piece::Src(x_st..x_end), Piece::Lit(")", x_end), Piece::Src(body_st + open + 1..body_st + k), Piece::Lit(&tail2, body_st + k), Piece::Src(body_st + k + 3..t.len())];
            return assemble(&n, &pieces);
        }
    }
    let pieces: Vec<Piece> = if wrap {
        vec![Piece::Lit("(", body_st), Piece::Src(body_st..link_end), Piece::Lit(")", link_end), Piece::Src(link_end..body_st + k), Piece::Lit(&tail, body_st + k), Piece::Src(body_st + k + 3..t.len())]
    } else {
        vec![Piece::Src(body_st..body_st + k), Piece::Lit(&tail, body_st + k), Piece::Src(body_st + k + 3..t.len())]
    };
    assemble(&n, &pieces)
}

/// CAS の陽イオンの名前のエステル修飾 `Ammonium, (2-carboxyethyl)trimethyl-, iodide, ethyl ester`:
/// 本体にひとつだけある carboxy を (ethoxycarbonyl) にする
pub(super) fn cas_onium_carboxy_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(c1) = t.find(", ") else { return n };
    let head = &t[..c1];
    if !(head.ends_with("ium") && head.starts_with(|c: char| c.is_ascii_uppercase()) && !head.contains(' ')) {
        return n;
    }
    // (word, 置き換え, 修飾の終わり k)
    let (word, rep, k) = if let Some(e) = t.strip_suffix(" ester") {
        let Some(k) = e.rfind(", ") else { return n };
        let alkyl = &e[k + 2..];
        // (`diethyl ester` は 2 つの carboxy 用なので扱わない)
        // (`hexamethylenebis((carboxymethyl)dimethyl-, dichloride, didecyl ester`: 乗法の名前なら di- の付いたエステル)
        let multi = ["di", "bis", "tri", "tetra"].iter().any(|m| alkyl.starts_with(m)) && !matches!(alkyl, "decyl" | "dodecyl" | "tridecyl" | "tetradecyl");
        let alkyl = if multi && alkyl.starts_with("di") && t[c1..k].contains("bis(") { &alkyl[2..] } else { alkyl };
        if !alkyl.ends_with("yl") || !alkyl.bytes().all(|b| b.is_ascii_lowercase()) || multi && !t[c1..k].contains("bis(") || alkyl.len() < 4 {
            return n;
        }
        let rep = match alkyl {
            "methyl" | "ethyl" | "propyl" | "butyl" => format!("({}oxycarbonyl)", alkyl.trim_end_matches("yl")),
            _ => format!("({alkyl}oxycarbonyl)"),
        };
        ("carboxy", rep, k)
    } else {
        // `Ammonium, (3-hydroxyphenyl)trimethyl-, iodide, methylcarbamate`: 陰イオンの後のアシルのエステルは hydroxy のもの
        let e = t.strip_suffix(" (ester)").unwrap_or(&t);
        let Some(k) = e.rfind(", ") else { return n };
        // (陰イオンがその前にあること: `-, iodide, acetate`。`-, acetate` だけなら陰イオン)
        if !t[..k].contains("-, ") || t[..k].ends_with('-') {
            return n;
        }
        let acyl = match &e[k + 2..] {
            "acetate" => "(acetyloxy)".to_string(),
            "benzoate" => "(benzoyloxy)".to_string(),
            "propionate" => "(propanoyloxy)".to_string(),
            "butyrate" => "(butanoyloxy)".to_string(),
            "carbamate" => "(carbamoyloxy)".to_string(),
            w => match w.strip_suffix("carbamate") {
                Some(r) if !r.is_empty() && r.bytes().all(|b| b.is_ascii_lowercase()) && !r.starts_with("bis") && !(r.starts_with("di") && !r.starts_with("dimethyl") && !r.starts_with("diethyl")) => format!("[({r}carbamoyl)oxy]"),
                _ => return n,
            },
        };
        ("hydroxy", acyl, k)
    };
    let wl = word.len();
    let Some(body_end) = t[..k].find("-, ") else { return n };
    let body = &t[c1 + 2..body_end + 1];
    let carb: Vec<usize> = body.match_indices(word).map(|(i, _)| i).filter(|&i| !matches!(body.as_bytes().get(i + wl), Some(b'l' | b'a'))).collect();
    if carb.len() != 1 || body.contains("carboxyl") || body.contains("carboxam") {
        return n;
    }
    let at = c1 + 2 + carb[0];
    // `(m-hydroxyphenyl)`: o/m/p は位置番号にする (フェニルとベンジルのときだけ。ほかは読まない)
    let omp = if word == "hydroxy" && at >= 2 && t.as_bytes()[at - 1] == b'-' && (at == 2 || !t.as_bytes()[at - 3].is_ascii_alphanumeric()) {
        match t.as_bytes()[at - 2] {
            b'o' => Some("2-"),
            b'm' => Some("3-"),
            b'p' => Some("4-"),
            _ => None,
        }
    } else {
        None
    };
    if let Some(loc) = omp {
        if !(t[at + wl..].starts_with("phenyl") || t[at + wl..].starts_with("benzyl")) {
            return n;
        }
        let pieces = [Piece::Src(0..at - 2), Piece::Lit(loc, at - 2), Piece::Lit(&rep, at), Piece::Src(at + wl..k)];
        return assemble(&n, &pieces);
    }
    // `1-carboxymethyl-` (括弧なしの複合の接頭語) は全体を括弧に入れる: `1-[(methoxycarbonyl)methyl]-`
    let tb = t.as_bytes();
    let alk = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl"].iter().find(|a| t[at + wl..].starts_with(*a)).map_or(0, |a| a.len());
    let run_end = at + wl + alk;
    // (`(2-carboxyethyl)`: 括弧の中が位置番号とこの語だけなら、もう括弧に入っている)
    let lead = t[..at].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '-' || c == '\'');
    let wrapped = lead.ends_with('(') && matches!(tb.get(run_end), Some(b')'));
    if run_end > at + wl && !wrapped {
        let open = format!("[{rep}");
        let pieces = [Piece::Src(0..at), Piece::Lit(&open, at), Piece::Src(at + wl..run_end), Piece::Lit("]", run_end), Piece::Src(run_end..k)];
        return assemble(&n, &pieces);
    }
    let pieces = [Piece::Src(0..at), Piece::Lit(&rep, at), Piece::Src(at + wl..k)];
    assemble(&n, &pieces)
}

/// CAS の古い書き方 `((3-hydroxy-4-ethyl)phenyl)`, `(5-hydroxy-2-methyl)benzyl`: 環の置換基の並びを括弧に入れたもの
/// → `3-hydroxy-4-ethylphenyl`。最後の置換基がその前の鎖の位置で読めないもの
/// (`2-methyl`, `4-ethyl`, `hydroxy`) のときだけ (`(2-hydroxy-2-propyl)phenyl` は 2-hydroxypropan-2-yl)。
pub(super) fn cas_listed_ring_prefixes(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["phenyl", "benzyl", "phenoxy", "naphthyl", "benzoyl", "anilino", "phenethyl", "pyridyl", "phenylthio"];
    const NONCHAIN: &[&str] = &["hydroxy", "chloro", "bromo", "fluoro", "iodo", "nitro", "amino", "methoxy", "ethoxy", "cyano", "carboxy", "mercapto", "tert-butyl", "trifluoromethyl", "cyclopentyl", "cyclohexyl", "phenyl", "acetyl", "benzyloxy", "dimethylamino"];
    let t = n.text.clone();
    let b = t.as_bytes();
    let cas_inverted = t.find(", ").is_some_and(|k| t[..k].starts_with(|c: char| c.is_ascii_uppercase()) && !t[..k].contains([' ', '(', '-']));
    let mut hits = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        if c != b'(' || !b.get(i + 1).is_some_and(|d| d.is_ascii_digit()) {
            continue;
        }
        let Some(rel) = t[i + 1..].find(')') else { continue };
        let close = i + 1 + rel;
        let inner = &t[i + 1..close];
        if inner.contains(['(', '[', ' ']) || !STEMS.iter().any(|s| t[close + 1..].starts_with(s)) {
            continue;
        }
        // 前は `(`、語頭、空白 (`4-(...)phenyl` のような位置の付いたものは扱わない)
        if i > 0 && !matches!(b[i - 1], b'(' | b'[' | b' ') {
            continue;
        }
        // L-w-L-w... (2 つ以上、どれも位置付き)
        let parts: Vec<&str> = inner.split('-').collect();
        if parts.len() < 4 || !parts.len().is_multiple_of(2) && !inner.contains("tert-") {
            continue;
        }
        let Some(last_dash) = inner.rfind(|ch: char| ch.is_ascii_digit()).and_then(|p| inner[p..].find('-').map(|q| p + q)) else { continue };
        let (lloc, lword) = (&inner[..last_dash], &inner[last_dash + 1..]);
        let lloc = lloc.rsplit('-').next().unwrap_or("");
        let Ok(ln) = lloc.parse::<usize>() else { continue };
        let chain_len = match lword {
            "methyl" => 1,
            "ethyl" => 2,
            "propyl" | "isopropyl" => 3,
            "butyl" => 4,
            "pentyl" => 5,
            "hexyl" => 6,
            "heptyl" => 7,
            "octyl" => 8,
            w if NONCHAIN.contains(&w) => 0,
            _ => continue,
        };
        // CAS の倒置名 (`Ammonium, ((4-hydroxy-2-butyl)phenyl)...`) の中では鎖の位置の書き方 (`2-butyl`) はしないので並び
        if chain_len > 0 && ln <= chain_len && !cas_inverted {
            continue;
        }
        let nloc = inner.bytes().filter(|ch| ch.is_ascii_digit()).count();
        if nloc < 2 {
            continue;
        }
        hits.push((i, close + 1, inner.to_string()));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// CAS の倒置名の置換基の後ろのハイフンの抜け `Benzene, 1,3-dimethoxy-5-butyl`, `Eicosane, 7-ethyl` → `...-5-butyl-`
/// (位置付きの修飾 `Erythrose, 4-phosphate`, `Pyridine, 1-oxide` は除く)
pub(super) fn cas_missing_trailing_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let (head, rest) = (&t[..k], &t[k + 2..]);
    // (`Spiro[4.5]dec-6-en-1-ol, 2,6,10,10-tetramethyl`, `1-Propanethiol, 2-methyl-1-(methylthio)`)
    if !head.starts_with(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit()) || head.contains([' ', ',']) || rest.contains(", ") || rest.contains(' ') {
        return n;
    }
    if !rest.starts_with(|c: char| c.is_ascii_digit()) || !rest.ends_with(|c: char| c.is_ascii_lowercase() || c == ')' || c == ']') {
        return n;
    }
    let lo = rest.to_ascii_lowercase();
    // 最後の語 (最後のハイフンの後) が置換基の語尾
    let last = lo.trim_end_matches([')', ']']).rsplit(['-', ')', '(', '[']).next().unwrap_or("");
    let subst_end = ["yl", "o", "oxy", "thio", "ylidene", "ylthio", "yloxy", "amino", "ene"].iter().any(|e| last.ends_with(e));
    let modifier = ["ate", "ide", "ite", "ester", "ether", "salt", "one", "ol", "amine"].iter().any(|e| last.ends_with(e));
    if !subst_end || modifier || head.eq_ignore_ascii_case("sodium") || head.eq_ignore_ascii_case("potassium") {
        return n;
    }
    // (括弧の釣り合わない `1-ethynylthio)-2-methyl` は扱わない)
    if lo.matches('(').count() != lo.matches(')').count() {
        return n;
    }
    let pieces = [Piece::Src(0..t.len()), Piece::Lit("-", t.len() - 1)];
    assemble(&n, &pieces)
}

/// オキシム・ヒドラゾンの語の綴り: `5-nitro-2-furaldehyde` → `5-nitrofuran-2-carbaldehyde`,
/// `… 1,3-thiazol-2-ylhydrazone` → `… (1,3-thiazol-2-yl)hydrazone`, `… dimethyl hydrazone` → `… dimethylhydrazone`,
/// `…carbaldehydeoxime` → `…carbaldehyde oxime`, `… O-2,3,4,5,6-pentafluorobenzyloxime` → `… O-(…benzyl)oxime`,
/// `di-2-pyridylketone` → `di-2-pyridyl ketone`。
fn derivative_spelling(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["furaldehyde", "oxime", "hydrazone", "ylketone"].iter().any(|w| lo.contains(w)) {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (i, w) in lo.match_indices("furaldehyde") {
        // `2-furaldehyde` (前に `-` が残っていれば取る)
        if i >= 2 && b[i - 1] == b'-' && matches!(b[i - 2], b'2' | b'3') && (i == 2 || matches!(b[i - 3], b'-' | b' ' | b'(' | b'[')) {
            let d = b[i - 2] as char;
            let st = if i >= 4 && b[i - 3] == b'-' && (b[i - 4].is_ascii_lowercase() || matches!(b[i - 4], b')' | b']')) { i - 3 } else { i - 2 };
            hits.push((st, i + w.len(), format!("furan-{d}-carbaldehyde")));
        }
    }
    // 括弧の外の空白で語に分ける
    let mut depth = 0i32;
    let mut st = 0;
    let mut words: Vec<(usize, usize)> = Vec::new();
    for (i, c) in lo.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                words.push((st, i));
                st = i + 1;
            }
            _ => {}
        }
    }
    words.push((st, lo.len()));
    for (k, &(s, e)) in words.iter().enumerate() {
        let w = lo[s..e].trim_end_matches([',', ';']);
        let e = s + w.len();
        // `1,3-thiazol-2-ylhydrazone`, `2-naphthylhydrazone`
        if let Some(g) = w.strip_suffix("hydrazone").filter(|_| k > 0) {
            let old = ["naphthyl", "thienyl", "furyl", "thiazolyl", "benzothiazolyl", "imidazolyl", "pyrimidinyl", "phthalazinyl", "quinoxalinyl"].iter().any(|r| g.ends_with(r));
            let located = g.strip_suffix("-yl").is_some_and(|x| x.ends_with(|c: char| c.is_ascii_digit()));
            if g.starts_with(|c: char| c.is_ascii_alphanumeric()) && !g.starts_with("n-") && !g.starts_with("n,") && (located || old && g.starts_with(|c: char| c.is_ascii_digit()) && !g[1..].contains(|c: char| c.is_ascii_digit())) {
                hits.push((s, s, "(".into()));
                hits.push((s + g.len(), s + g.len(), ")".into()));
            }
            // `benzaldehyde dimethyl hydrazone`
            if g.is_empty() && k > 1 {
                let (ps, pe) = words[k - 1];
                let p = &lo[ps..pe];
                let simple = ["phenyl", "methyl", "dimethyl", "diphenyl", "benzoyl", "tosyl", "acetyl", "dinitrophenyl"].iter().any(|r| p.ends_with(r)) || p.ends_with(')');
                if simple && !lo[words[k - 2].0..words[k - 2].1].ends_with("yl") {
                    hits.push((pe, s, String::new()));
                }
            }
        }
        if let Some(g) = w.strip_suffix("oxime") {
            let bare = g.strip_suffix('-').unwrap_or(g);
            if g.ends_with("carboxamid") {
                // `pyridine-2-carboxamidoxime`
                hits.push((s + g.len(), s + g.len(), "e ".into()));
            } else if bare.ends_with("ehyde") || bare.ends_with("one") && !bare.ends_with("bone") {
                hits.push((s + bare.len(), s + g.len(), " ".into()));
            } else if let Some(o) = ["-o-methyl", "-o-methyl-", "-o-ethyl", "-o-benzyl"].iter().find(|x| g.ends_with(**x)) {
                let h = &g[..g.len() - o.len()];
                if h.ends_with("ehyde") || h.ends_with("one") {
                    hits.push((s + h.len(), s + h.len() + 1, " ".into()));
                }
            } else if g.strip_prefix("o-").is_some_and(|x| x.starts_with(|c: char| c.is_ascii_digit()) && (x.ends_with("yl") || x.ends_with("yl-"))) {
                let x = g.trim_end_matches('-').len();
                hits.push((s + 2, s + 2, "(".into()));
                hits.push((s + x, s + g.len(), ")".into()));
            }
        }
        if let Some(g) = w.strip_suffix("ylketone").filter(|g| g.starts_with("di-") || g.starts_with("bis(")) {
            hits.push((s + g.len() + 2, s + g.len() + 2, " ".into()));
        }
        debug_assert!(e <= lo.len());
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// CAS の官能の修飾だけの倒置名 `Acetaldehyde, methylhydrazone`, `Acetophenone, oxime`, `Acetone, semicarbazone`
/// → `Acetaldehyde methylhydrazone`。ヒドラゾンの N のロカント `2-butylhydrazone`, `2,2-dimethylhydrazone` は
/// 末端の N (置換基の付く既定の位置) なので落とす。
pub(super) fn cas_bare_functional_modifier(n: Normalized) -> Normalized {
    const MODS: &[&str] = &["hydrazone", "oxime", "semicarbazone", "thiosemicarbazone", "azine", "dioxime", "bis(hydrazone)", "acetal", "o-methyloxime"];
    let n = semicarbazone_words(derivative_spelling(n));
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // ヒドラゾンの位置番号 (空白の後の `2-` / `2,2-`)
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for pat in [" 2,2-", ", 2,2-", " 2-", ", 2-"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(pat) {
            let i = from + off;
            from = i + pat.len();
            let w = &lo[i + pat.len()..];
            // (`2-(6-(4-chlorophenyl)-1,2,4-triazin-3-yl)hydrazone`: 括弧の中のコンマは語の区切りでない)
            let wend = if w.starts_with(['(', '[']) {
                matching_close(w).map(|q| q + 1 + w[q + 1..].find([' ', ',']).unwrap_or(w.len() - q - 1)).unwrap_or(w.len())
            } else {
                w.find([' ', ',']).unwrap_or(w.len())
            };
            let word = &w[..wend];
            // (`2-(2-bromophenyl)hydrazone`: 括弧の基 1 つ + hydrazone も)
            let bracket_one = word.starts_with(['(', '[']) && matching_close(word).is_some_and(|q| word[q + 1..] == *"hydrazone");
            // (カルボニルが複数の母体 `Propanetrione, 1-(2-furyl)-, 2-phenylhydrazone` の 2 はカルボニルの位置)
            let multi_co = ["dione", "trione", "dial", "dialdehyde", "oxo", "dicarbox"].iter().any(|k| lo[..i].contains(k));
            if !multi_co && word.ends_with("hydrazone") && word.len() > "hydrazone".len() && (word.bytes().all(|c| c.is_ascii_lowercase()) || bracket_one) && i + 1 >= last {
                let loc_st = i + pat.len() - pat.trim_start_matches([',', ' ']).len();
                pieces.push(Piece::Src(last..loc_st));
                last = i + pat.len();
            }
        }
    }
    let n = if pieces.is_empty() {
        n
    } else {
        pieces.push(Piece::Src(last..t.len()));
        assemble(&n, &pieces)
    };
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = t.find(", ") else { return n };
    let (head, rest) = (&t[..k], &lo[k + 2..]);
    // (`2-quinolinecarboxaldehyde, oxime`, `3,4-hexanedione, dioxime`: 位置番号や小文字で始まってもカルボニルの語尾なら)
    let carbonyl = ["ehyde", "one", "al"].iter().any(|x| head.ends_with(x));
    let comma = head.char_indices().any(|(i, c)| c == ',' && !(carbonyl && head[i + 1..].starts_with(|d: char| d.is_ascii_digit())));
    if !(carbonyl || head.starts_with(|c: char| c.is_ascii_uppercase())) || head.contains(' ') || comma || rest.contains(", ") {
        return n;
    }
    // (`O-ethyloxime`, `(2-pyridinyl)hydrazone` も。置換基の並び `4-methoxy-, oxime` は前の段で読む)
    let word_ok = MODS.iter().any(|m| rest.ends_with(m)) && rest.bytes().all(|c| c.is_ascii_alphanumeric() || b"(),'-[]{}".contains(&c)) && !rest.ends_with('-') && !rest.starts_with(|c: char| c.is_ascii_digit());
    if !word_ok {
        return n;
    }
    let pieces = [Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())];
    assemble(&n, &pieces)
}

/// 大文字小文字の崩れを直す (長さは変えない): `[3,4-D]` の縮合文字、`-YL`, `3AR`, `N~3A~` の
/// ロカント文字、`1h-indole` の指示水素。
/// CAS の転置後の `1-(2-methyl-1-naphthyl)methylTetrazol-5-amine` → `1-[(2-methyl-1-naphthyl)methyl]Tetrazol-5-amine`
pub(super) fn cas_bracket_then_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if i < 2 || b[i] != b'(' || b[i - 1] != b'-' || !b[i - 2].is_ascii_digit() {
            continue;
        }
        if i >= 3 && !matches!(b[i - 3], b'(' | b'[' | b',' | b'-' | b' ') && !b[i - 3].is_ascii_digit() {
            continue;
        }
        let mut d = 0i32;
        let mut close = None;
        for (j, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' => d += 1,
                b')' | b']' => {
                    d -= 1;
                    if d == 0 {
                        close = Some(j);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(c) = close else { continue };
        let w = b[c + 1..].iter().take_while(|x| x.is_ascii_lowercase()).count();
        let e = c + 1 + w;
        let word = &t[c + 1..e];
        if !["methyl", "ethyl", "propyl", "butyl", "carbonyl", "sulfonyl", "oxy", "thio", "amino"].contains(&word) || !b.get(e).is_some_and(|x| x.is_ascii_uppercase()) {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i..e), Piece::Lit("]", e), Piece::Src(e..t.len())];
        return cas_bracket_then_yl(assemble(&n, &pieces));
    }
    n
}

/// CAS `Benzenemethanol, ..., methanesulfonate (salt)`, `Ethanamine, ..., ethanedioate (salt)`: 中性の塩基と酸の
/// 塩 → `..., compd. with methanesulfonic acid` (成分の並び)。陽イオンの母体 (`Phosphonium, ..., formate (salt)`)
/// は陰イオンのまま。`..., acetate (+-)-` (コンマのない旋光の記号) は `..., acetate, (+-)-` に
pub(super) fn cas_salt_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for r in [" (+-)-", " (+/-)-", " (+)-", " (-)-"] {
        if let Some(body) = t.strip_suffix(r) {
            let last = body.rsplit(", ").next().unwrap_or("");
            if body.contains(", ") && !last.contains(' ') && (last.ends_with("ate") || last.ends_with("ide")) {
                let k = body.len();
                return cas_salt_word(assemble(&n, &[Piece::Src(0..k), Piece::Lit(",", k), Piece::Src(k..t.len())]));
            }
        }
    }
    let Some(body) = t.strip_suffix(" (salt)") else { return n };
    let Some(c) = body.rfind(", ") else { return n };
    let y = &body[c + 2..];
    let head = body.split(", ").next().unwrap_or("").to_ascii_lowercase();
    if head.ends_with("ium") {
        return assemble(&n, &[Piece::Src(0..body.len())]);
    }
    let ly = y.to_ascii_lowercase();
    let acid = match ly.as_str() {
        "sulfate" => "sulfuric acid".to_string(),
        "phosphate" => "phosphoric acid".to_string(),
        "tartrate" => "tartaric acid".to_string(),
        _ if !ly.contains(' ') && ly.ends_with("ate") && ly.len() > 4 => format!("{}ic acid", &y[..y.len() - 3]),
        _ => return n,
    };
    let lit = format!(", compd. with {acid}");
    assemble(&n, &[Piece::Src(0..c), Piece::Lit(&lit, c)])
}

/// 倒置を戻した後の CAS の形: 後ろに置いた `(3R,4R)-rel-` を前へ、`hydrochloride (1:2)` を
/// `dihydrochloride` に、`...dimethylPropylamine` (頭の語) を `propan-1-amine` にする。
pub(super) fn cas_after_uninvert(mut n: Normalized) -> Normalized {
    // `(3R,4R)-rel-3-methyl...` → `rel-(3R,4R)-3-methyl...`
    {
        let t = n.text.clone();
        if t.starts_with('(') {
            if let Some(c) = matching_close(&t) {
                for q in ["-rel-", "-rac-"] {
                    if t[c + 1..].starts_with(q) {
                        let pieces = [Piece::Lit(&q[1..], 0), Piece::Src(0..c + 2), Piece::Src(c + 1 + q.len()..t.len())];
                        n = assemble(&n, &pieces);
                        break;
                    }
                }
            }
        }
    }
    for (salt, mult) in [(" hydrochloride (1:2)", "di"), (" hydrochloride (1:3)", "tri"), (" hydrobromide (1:2)", "di")] {
        let t = n.text.clone();
        if let Some(k) = t.find(salt) {
            let word = &salt[1..salt.len() - 6];
            let pieces = [Piece::Src(0..k + 1), Piece::Lit(mult, k + 1), Piece::Lit(word, k + 1), Piece::Src(k + salt.len()..t.len())];
            n = assemble(&n, &pieces);
        }
    }
    for (head, to) in [("Methylamine", "methanamine"), ("Ethylamine", "ethanamine"), ("Propylamine", "propan-1-amine"), ("Butylamine", "butan-1-amine")] {
        let t = n.text.clone();
        if let Some(k) = t.find(head) {
            let end = k + head.len();
            let closed = t[end..].chars().next().is_none_or(|c| !c.is_ascii_alphanumeric());
            if k > 0 && closed {
                n = assemble(&n, &[Piece::Src(0..k), Piece::Lit(to, k), Piece::Src(end..t.len())]);
            }
        }
    }
    n
}

/// 置き換える (thiobenzamide)。`)thio-` と `-oxythio-` (`p-propoxythio-`) のときだけ。
pub(super) fn cas_thioamide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let head = &t[..k];
    let hl = head.to_ascii_lowercase();
    if !head.bytes().all(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    let new_head: String = if hl == "benzamide" {
        "benzenecarbothioamide".into()
    } else if hl == "acetamide" {
        "ethanethioamide".into()
    } else if let Some(r) = hl.strip_suffix("carboxamide") {
        format!("{r}carbothioamide")
    } else if let Some(r) = hl.strip_suffix("anamide") {
        format!("{r}anethioamide")
    } else {
        return n;
    };
    let rest = &t[k + 2..];
    let end = rest.find(", ").unwrap_or(rest.len());
    let subs = &rest[..end];
    let Some(body) = subs.strip_suffix("thio-") else { return n };
    if !(body.ends_with(')') || body.ends_with("oxy")) || body.contains(' ') {
        return n;
    }
    let s0 = k + 2;
    let pieces = vec![
        Piece::Lit(&new_head, 0),
        Piece::Src(k..s0 + body.len()),
        Piece::Lit("-", s0 + body.len()),
        Piece::Src(s0 + subs.len()..t.len()),
    ];
    assemble(&n, &pieces)
}

/// CAS の重水素 `phenyl-2,3,4,5,6-d5`, `Propane-1,1,3,3-d4`, `methyl-d3`
/// → `(2,3,4,5,6-2H5)phenyl`, `(1,1,3,3-2H4)Propane`, `(2H3)methyl`。
pub(super) fn cas_deuterium(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i] != b'd' || b[i - 1] != b'-' {
            continue;
        }
        let mut e = i + 1;
        while e < b.len() && b[e].is_ascii_digit() {
            e += 1;
        }
        // `pyrimidin-5,6-d2-2-amine`: 後ろに接尾語のロカント
        // `benzen-3,4,5,6-d4-amine`, `phen-3,5,6-d3-ol`: 語幹と接尾語の間 (ハイフンを外してつなぐ)
        // (`d-glucopyranose` の D 配置は除く: 数のある `-d4-` だけ)
        let joined_suffix = e > i + 1 && b.get(e) == Some(&b'-') && b.get(e + 1).is_some_and(|c| c.is_ascii_lowercase()) && b.get(e + 2).is_some_and(|c| c.is_ascii_lowercase());
        if !(e == b.len() || matches!(b[e], b')' | b']' | b',' | b' ') || b[e] == b'-' && b.get(e + 1).is_some_and(|c| c.is_ascii_digit()) || joined_suffix) {
            continue;
        }
        // `Difluoromethyl-d`, `1H-imidazole-4-d`: 数のない d は 1 つ
        let count = if e == i + 1 { "1" } else { &t[i + 1..e] };
        let j = i - 1;
        let mut k = j;
        while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'\'')) {
            k -= 1;
        }
        let (locs, word_end) = if k < j && k > 0 && b[k - 1] == b'-' { (&t[k..j], k - 1) } else { ("", j) };
        // 数のない d はロカントがあるか名前の最後 (`Hexanal-d`) のときだけ (`alpha-d` の D 配置は除く)
        if e == i + 1 && locs.is_empty() && e != b.len() {
            continue;
        }
        let mut ws = word_end;
        while ws > 0 && b[ws - 1].is_ascii_alphabetic() {
            ws -= 1;
        }
        if ws == word_end || ws > 0 && !matches!(b[ws - 1], b'(' | b'[' | b' ' | b'-' | b')' | b']') {
            continue;
        }
        // `(aminomethyl-d2)`, `(hydroxymethyl-d2)`: 位置のない重水素は語の最後の基のもの (`amino(2H2)methyl`)
        if locs.is_empty() && !joined_suffix {
            let w = t[ws..word_end].to_ascii_lowercase();
            if let Some(end) = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl"].iter().find(|e| w.len() > e.len() && w.ends_with(*e)) {
                let head = &w[..w.len() - end.len()];
                let mult = ["di", "tri", "tetra", "penta", "hexa", "bis", "tris", "iso", "sec-", "tert-", "neo", "cyclo", "n-", "t-", "s-", "iso-"].contains(&head) || head.ends_with("cyclo");
                // (接頭語の語尾で終わるときだけ: `amino`, `hydroxy`, `methoxy`, `chloro`)
                if !mult && (head.ends_with('o') || head.ends_with("oxy") || head.ends_with("yl")) && head.len() >= 3 {
                    ws = word_end - end.len();
                }
            }
        }
        // `thiazolo[5,4-c]pyridine-2,4,6-d3`, `imidazo[1,2-a]pyrazin-d4-6-amine`: 縮合名の括弧の前まで戻る
        // (括弧の中に入れない。`7-Bromo` の後ろには DEUT_SHIFT で動かす)
        while ws > 0 && b[ws - 1] == b']' {
            let Some(open) = t[..ws - 1].rfind('[') else { break };
            let mut w = open;
            while w > 0 && b[w - 1].is_ascii_alphabetic() {
                w -= 1;
            }
            if w == open {
                // `[1,2,4]triazolo[1,5-a]pyridine`: 語頭のロカントの括弧ごと
                if open == 0 || matches!(b[open - 1], b' ' | b'(' | b'-') {
                    ws = open;
                }
                break;
            }
            ws = w;
        }
        // `7-Bromo-1,6-naphthyridine-2,3,4,5,8-d5` → `7-Bromo-(2,3,4,5,8-2H5)-1,6-naphthyridine`: 母体の前のロカントの前に
        let mut lead_locs = false;
        // (語が接尾語なら除く: `pyrazol-1-yl-4,5-d2` は yl の重水素で、ロカント 1 は接尾語のもの)
        const SUFFIX_WORDS: &[&str] = &["yl", "ylidene", "ylium", "ol", "amine", "amin", "one", "thiol", "ium", "ide", "olate", "ylamine"];
        let suffix_word = SUFFIX_WORDS.iter().any(|w| t[ws..word_end].eq_ignore_ascii_case(w));
        if !locs.is_empty() && !suffix_word && ws > 1 && b[ws - 1] == b'-' && b[ws - 2].is_ascii_digit() {
            let mut q = ws - 1;
            while q > 0 && (b[q - 1].is_ascii_alphanumeric() && !b[q - 1].is_ascii_lowercase() || matches!(b[q - 1], b',' | b'\'' | b'a' | b'b')) {
                q -= 1;
            }
            // ロカントの前が接頭語 (`7-Bromo-`, `dimethyl-`, `)-`) のときだけ: `piperidine-1-carboxylate` の 1 は接尾語のもの
            let after_prefix = q >= 2 && b[q - 1] == b'-' && (b[q - 2] == b'o' || b[q - 2] == b')' || b[q - 2] == b']' || t[..q - 1].ends_with("yl"));
            if q == 0 || matches!(b[q - 1], b' ' | b'(' | b'[') || after_prefix {
                ws = q;
                lead_locs = true;
            }
        }
        if !locs.is_empty() && locs.split(',').count() != count.parse::<usize>().unwrap_or(0) {
            continue;
        }
        let lit = if locs.is_empty() { format!("(2H{count})") } else { format!("({locs}-2H{count})") };
        // `2-methoxypyridine-4,5-d2`: 母体は語の途中から (`2-methoxy(4,5-2H2)pyridine`)。読めなければ lib.rs が
        // 挿入位置を右へずらして読み直す
        let shift = DEUT_SHIFT.with(|c| c.get());
        let lit = if lead_locs && shift == 0 { format!("{lit}-") } else { lit };
        // (`chlorobenzene-d5` → `chloro(2H5)benzene`: 位置のない重水素も、先頭の置換基に付いて読めなければ同じ)
        let at = if shift == 0 || locs.is_empty() && !DEUT_SHIFT_BARE.with(|c| c.get()) { ws } else { ws + shift };
        if at >= word_end {
            DEUT_SHIFT.with(|c| c.set(usize::MAX));
            return n;
        }
        let tail = if joined_suffix { e + 1 } else { e };
        let pieces = [Piece::Src(0..at), Piece::Lit(&lit, at), Piece::Src(at..word_end), Piece::Src(tail..b.len())];
        return cas_deuterium(assemble(&n, &pieces));
    }
    n
}

/// CAS の縮合名 `pyrimido[5,4-e]-1,2,4-triazine` と `imidazo[5,1-f][1,2,4]-triazine` を
/// `pyrimido[5,4-e][1,2,4]triazine` にする (縮合記述子の後の基本成分の複素原子ロカント)。
pub(super) fn cas_fusion_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i - 1] != b']' {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (`5,4-e`, `1,2-a`) または複素原子ロカント (`1,2,4`)
        let Some(o) = t[..i - 1].rfind('[') else { continue };
        let inner = &t[o + 1..i - 1];
        let fusion = inner.rsplit_once('-').is_some_and(|(l, r)| {
            !l.is_empty() && !r.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'' | b':')) && r.split(',').all(|x| (1..=2).contains(&x.len()) && x.bytes().all(|c| c.is_ascii_lowercase()))
        });
        let hetero = !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',');
        if !fusion && !hetero {
            continue;
        }
        if b[i] == b'-' && fusion {
            // `]-1,2,4-triazin`
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if j > i + 1 && b.get(j) == Some(&b'-') && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..j), Piece::Lit("]", j), Piece::Src(j + 1..b.len())];
                return cas_fusion_locants(assemble(&n, &pieces));
            }
        }
        if b[i] == b'-' && fusion && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `thieno[2,3-b]-pyridine`
            let pieces = [Piece::Src(0..i), Piece::Src(i + 1..b.len())];
            return cas_fusion_locants(assemble(&n, &pieces));
        }
        if b[i] == b'-' && hetero && o > 0 && b[o - 1] == b']' && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `[5,1-f][1,2,4]-triazin`
            let pieces = [Piece::Src(0..i), Piece::Src(i + 1..b.len())];
            return cas_fusion_locants(assemble(&n, &pieces));
        }
    }
    n
}

/// CAS の見出し `Phenylacetamide, N-ethyl-N-(3-methylphenyl)-`: 元素のロカントの接頭語だけなら
/// phenyl は酢酸の 2 位 (`(3-methylphenyl)phenyl` と入れ子に読まない)。
/// 数字のロカント (`Phenylacetic acid, 4-chloro-`) は環のものなのでそのまま。
pub(super) fn cas_phenylacet_heading(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find("Phenylacet") else { return n };
    if k == 0 {
        return n;
    }
    let head = &t[..k];
    let mut depth = 0;
    let mut digit = false;
    for c in head.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() => digit = true,
            _ => {}
        }
    }
    if digit || head.contains(' ') {
        return n;
    }
    let lit = if head.ends_with('-') { "2-p" } else { "-2-p" };
    assemble(&n, &[Piece::Src(0..k), Piece::Lit(lit, k), Piece::Src(k + 1..t.len())])
}

/// CAS の `Urea, 1-phenyl-2-thio-` (= `1-phenyl-2-thiourea`), `Pseudourea, 2-ethyl-2-thio-`:
/// 2 位 (C=O の O) を S にした urea は thiourea, pseudourea は isothiourea。
pub(super) fn cas_thio_urea(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (from, to) in [("2-thiopseudourea", "isothiourea"), ("2-thiourea", "thiourea")] {
        if let Some(k) = lo.find(from) {
            if k > 0 && !matches!(t.as_bytes()[k - 1], b'-' | b' ' | b'(' | b'[') {
                continue;
            }
            // 前のハイフンも外す (`1-phenyl-2-thiourea` → `1-phenylthiourea`)
            let s0 = if k > 0 && t.as_bytes()[k - 1] == b'-' { k - 1 } else { k };
            return cas_thio_urea(assemble(&n, &[Piece::Src(0..s0), Piece::Lit(to, s0), Piece::Src(k + from.len()..t.len())]));
        }
    }
    // `1-ethyl-2-thio-1-(o-tolyl)urea` (CAS の倒置を戻したもの): 2-thio- が途中にある
    for (tail, to) in [("pseudourea", "isothiourea"), ("urea", "thiourea")] {
        if !lo.ends_with(tail) || lo.ends_with(&format!("thio{tail}")) {
            continue;
        }
        let e = t.len() - tail.len();
        let b = lo.as_bytes();
        let mut depth = 0i32;
        let mut hit = None;
        for i in 0..e {
            match b[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            if depth == 0 && lo[i..].starts_with("2-thio-") && (i == 0 || b[i - 1] == b'-') && i + 7 <= e {
                hit = Some(i);
                break;
            }
        }
        if let Some(i) = hit {
            return assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 7..e), Piece::Lit(to, e)]);
        }
    }
    n
}

/// CAS の `N-1-naphthalenyl-`, `N'-5-isoquinolinyl-` (元素のロカントの後の置換基が自分の
/// ロカントを持つ) を `N-(1-naphthalenyl)-` にする。
pub(super) fn cas_element_locant_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 4 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if !(lead && matches!(b[i], b'N' | b'O' | b'S')) {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j] == b'\'' {
            j += 1;
        }
        if b.get(j) != Some(&b'-') {
            i += 1;
            continue;
        }
        let k0 = j + 1;
        let mut k = k0;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k == k0 {
            i += 1;
            continue;
        }
        if k < b.len() && b[k].is_ascii_lowercase() && b.get(k + 1) == Some(&b'-') {
            k += 1;
        }
        if b.get(k) != Some(&b'-') {
            if b.get(k) == Some(&b',') {
                if let Some(w) = cas_yl_extent(b, k0) {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
            }
            i += 1;
            continue;
        }
        let w0 = k + 1;
        let mut w = w0;
        while w < b.len() && b[w].is_ascii_lowercase() {
            w += 1;
        }
        if w - w0 < 4 || !t[w0..w].ends_with("yl") || !matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 置換基がさらにロカントや括弧を含む `N-1-oxa-9-azaspiro[5.5]undec-5-yl-`,
            // `N-1,1'-bi(cyclopropyl)-1-yl-`: 括弧の外で最初の `yl` + 区切りまで
            match cas_yl_extent(b, k0) {
                Some(w) => {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
                None => {
                    i += 1;
                    continue;
                }
            }
        }
        let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
        return cas_element_locant_yl(assemble(&n, &pieces));
    }
    n
}

/// `cas_element_locant_yl` の長い置換基の終わり (`yl` の次)。途中に別の元素ロカント
/// (`-N-`) や空白があれば None。
pub(super) fn cas_yl_extent(b: &[u8], k0: usize) -> Option<usize> {
    let mut depth = 0i32;
    let mut w = k0;
    while w < b.len() {
        match b[w] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth < 0 {
                    return None;
                }
            }
            b' ' | b';' => return None,
            b'-' if depth == 0 && w > k0 && b.get(w + 1).is_some_and(|c| c.is_ascii_uppercase()) => return None,
            _ => {}
        }
        w += 1;
        if depth == 0 && w - k0 >= 6 && b[w - 2..w] == *b"yl" && matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 中身に英字の語と、少なくとも 1 つ内側のロカントか括弧
            let inner = &b[k0..w];
            let has_inner = inner.iter().skip_while(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')).any(|c| c.is_ascii_digit() || matches!(c, b'(' | b'['));
            return has_inner.then_some(w);
        }
    }
    None
}

/// CAS の見出しの区切りの空白の抜け `Cholestan-6-one,3-hydroxy-, (3b,5a)-`: 語 (小文字 2 字) の後の
/// `,` + 数字は区切り (ロカントの並び `3,17` や `4a,8a` は数字の後)。後の部分がハイフンで終わるときだけ。
pub(super) fn cas_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    if !t.contains(", ") {
        return n;
    }
    let mut at = vec![];
    for i in 2..b.len().saturating_sub(1) {
        let depth: i32 = b[..i].iter().map(|&c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum();
        // `alpha,3,3-trimethyl` (CAS の鎖の位置) は区切りでない
        let word_start = t[..i].after_last(|c: char| !c.is_ascii_alphabetic());
        let greek = matches!(&t[word_start..i], "alpha" | "beta" | "gamma" | "delta" | "epsilon" | "omega");
        if depth == 0 && !greek && b[i] == b',' && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase() && b[i + 1].is_ascii_digit() {
            // 次の区切りまでがハイフンで終わる部分 (置換基の部分)
            let rest = &t[i + 1..];
            let seg = rest.find(", ").map_or(rest, |e| &rest[..e]);
            if seg.ends_with('-') && !seg.contains(' ') {
                at.push(i + 1);
            }
        }
    }
    if at.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for &p in &at {
        pieces.push(Piece::Src(last..p));
        pieces.push(Piece::Lit(" ", p));
        last = p;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS の `3,4-dihydro-1(2H)-quinolinyl` = `3,4-dihydro-2H-quinolin-1-yl` (付加水素付きの環の基)。
pub(super) fn cas_added_h_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // (ロカントの始め, 付加水素, 語幹の始め, 語幹の終わり, ロカント)
    let mut edits: Vec<(usize, String, usize, usize, String)> = vec![];
    let mut skip_to: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_lowercase() && b.get(j + 1) == Some(&b'(') {
            j += 1;
        }
        let Some(rest) = t[j..].strip_prefix('(') else {
            i = j.max(i + 1);
            continue;
        };
        let Some(close) = rest.find(')') else { break };
        let h = &rest[..close];
        let hok = h.len() >= 2 && h.len() <= 4 && h.ends_with('H') && h[..h.len() - 1].bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase());
        let ws = j + 1 + close + 1;
        if !hok || b.get(ws) != Some(&b'-') {
            i = j + 1;
            continue;
        }
        let ws = ws + 1;
        let wl = t[ws..].bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let w = &t[ws..ws + wl];
        // `octahydro-1(2H)-quinolin-1-yl` → octahydro-2H-quinolin-1-yl;
        // `4-phenyl-1(2H)-phthalazinon-2-yl` → 4-phenyl-1-oxophthalazin-2(1H)-yl
        let after = &t[ws + wl..];
        let yl_loc = after.strip_prefix('-').and_then(|r| {
            let d = r.bytes().take_while(|c| c.is_ascii_digit()).count();
            (d > 0 && r[d..].starts_with("-yl") && !r[d + 3..].starts_with(|c: char| c.is_ascii_lowercase() && c != 'i' && c != 'a' && c != 'm' && c != 'o' && c != 's' && c != 'c')).then(|| &r[..d])
        });
        if let Some(m) = yl_loc {
            let loc = &t[i..j];
            if w.len() > 6 && ["in", "en", "ol"].iter().any(|e| w.ends_with(e)) && m == loc {
                edits.push((i, h.to_string() + "-", ws, ws + wl, String::new()));
                i = ws + wl;
                continue;
            }
            if w.len() > 8 && ["inon", "olon"].iter().any(|e| w.ends_with(e)) && m != loc && loc.bytes().all(|c| c.is_ascii_digit()) {
                let end = ws + wl + 1 + m.len() + 3;
                edits.push((i, format!("{loc}-oxo"), ws, ws + wl - 2, format!("-{m}({loc}H)-yl")));
                // e.3 からの残りは `-M-yl` の後ろから
                edits.last_mut().unwrap().3 = ws + wl - 2;
                skip_to.push((ws + wl - 2, end));
                i = end;
                continue;
            }
        }
        // `quinolinyl`, `naphthalenylcarbonyl`: 語幹は in/en/ol で終わり、その後ろが yl
        let cut = w.find("yl").filter(|&k| k >= 4 && ["in", "en", "ol"].iter().any(|e| w[..k].ends_with(e)) && !["carbon", "sulfon", "sulfin", "selenin", "tellurin", "phosphin", "acet"].iter().any(|x| w[..k].contains(x)));
        let Some(k) = cut else {
            i = j + 1;
            continue;
        };
        edits.push((i, h.to_string() + "-", ws, ws + k, format!("-{}-", &t[i..j])));
        i = ws + k;
    }
    if edits.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for e in &edits {
        pieces.push(Piece::Src(last..e.0));
        pieces.push(Piece::Lit(&e.1, e.0));
        pieces.push(Piece::Src(e.2..e.3));
        pieces.push(Piece::Lit(&e.4, e.3));
        last = skip_to.iter().find(|s| s.0 == e.3).map_or(e.3, |s| s.1);
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS `5-(3-heptanon-1-yl)` → `5-(3-oxoheptan-1-yl)`。
pub(super) fn cas_alkanonyl(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let d = lo[i..].bytes().take_while(|c| c.is_ascii_digit()).count();
        let q = i + d;
        let Some(rest) = lo[q..].strip_prefix('-') else {
            i += 1;
            continue;
        };
        let Some(stem) = STEMS.iter().filter(|st| rest.starts_with(&format!("{st}anon-"))).max_by_key(|st| st.len()) else {
            i += 1;
            continue;
        };
        let r2 = &rest[stem.len() + 5..];
        let d2 = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
        if d2 == 0 || !r2[d2..].starts_with("-yl") || r2[d2 + 3..].starts_with("idene") || r2[d2 + 3..].starts_with("ene") {
            i += 1;
            continue;
        }
        let end = q + 1 + stem.len() + 5 + d2 + 3;
        hits.push((i, end, format!("{}-oxo{}an-{}-yl", &lo[i..q], stem, &r2[..d2])));
        i = end;
    }
    replace_hits(n, &t, hits)
}

/// CAS の閉じていない乗法 `Ammonium, (2-butynylene)bis(triethyl-, dichloride`,
/// `Silane, 1,1'-(1,2-ethanediyl)bis(1,1-dichloro-1-methyl-`: 開いた bis( の中に母体を入れて閉じる
/// (`(2-butynylene)bis(triethylammonium) dichloride`)。後ろの語は対イオンだけ
pub(super) fn cas_open_multiplied(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts: Vec<&str> = t.split(", ").collect();
    if parts.len() < 2 {
        return n;
    }
    let parent = parts[0];
    let subs = parts[1];
    if parent.is_empty() || !parent.bytes().all(|c| c.is_ascii_alphabetic()) || !subs.ends_with('-') {
        return n;
    }
    // 閉じていない括弧が 1 つで、その前が bis/tris
    let mut stack: Vec<usize> = Vec::new();
    for (k, c) in subs.char_indices() {
        match c {
            '(' | '[' => stack.push(k),
            ')' | ']' if stack.pop().is_none() => return n,
            _ => {}
        }
    }
    let [open] = stack.as_slice() else { return n };
    let lo = subs[..*open].to_ascii_lowercase();
    if !["bis", "tris", "tetrakis"].iter().any(|m| lo.ends_with(m)) {
        return n;
    }
    let rest = &parts[2..];
    let ion = |w: &str| {
        let w = w.trim().to_ascii_lowercase();
        let w = ["di-", "tri-", "tetra-", "di", "tri", "tetra"].iter().find_map(|m| w.strip_prefix(m)).unwrap_or(&w).to_string();
        w.ends_with("ide") || w.ends_with("ate") && !w.contains(' ')
    };
    if !rest.iter().all(|w| ion(w)) {
        return n;
    }
    let close = if subs.as_bytes()[*open] == b'(' { ")" } else { "]" };
    let mut out = format!("{}{}{}", &subs[..subs.len() - 1], parent.to_ascii_lowercase(), close);
    for w in rest {
        out.push(' ');
        out.push_str(w.trim());
    }
    // 写像は全体を 1 つの置き換えにする
    replace_hits(n, &t, vec![(0, t.len(), out)])
}

/// CAS `2,4-cyclopentadien-1-ylidenemethyl` → `cyclopenta-2,4-dien-1-ylidenemethyl` (前のロカントが
/// 外の基のものと読まれないように)。括弧に入っていない入れ子のときだけ要る。
pub(super) fn cas_cycloalkenyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let ll = lo[i..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        let locs = &lo[i..i + ll];
        let q = i + ll;
        let Some(rest) = lo[q..].strip_prefix("-cyclo") else {
            i += 1;
            continue;
        };
        let stem_len = rest.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let word = &rest[..stem_len];
        let n_locs = locs.split(',').filter(|x| !x.is_empty()).count();
        let found = [("trien", 3usize), ("dien", 2), ("en", 1)].iter().find_map(|(e, k)| word.strip_suffix(e).map(|st| (st, *e, *k)));
        let Some((stem, ending, k)) = found else {
            i += 1;
            continue;
        };
        // `cyclopentadien` = cyclopenta + dien
        let stem = if k > 1 { stem.strip_suffix('a').unwrap_or(stem) } else { stem };
        // 語の後は `-1-yl` / `-1-ylidene`
        let after = &rest[stem_len..];
        let yl_ok = after.strip_prefix('-').is_some_and(|x| {
            let d = x.bytes().take_while(|c| c.is_ascii_digit()).count();
            d > 0 && x[d..].starts_with("-yl")
        });
        if k != n_locs || !yl_ok || !matches!(stem, "prop" | "but" | "pent" | "hex" | "hept" | "oct" | "non" | "dec") {
            i += 1;
            continue;
        }
        let a = if k > 1 { "a" } else { "" };
        let end = q + 6 + stem_len;
        hits.push((i, end, format!("cyclo{stem}{a}-{locs}-{ending}")));
        i = end;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (st, en, lit) in &hits {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(lit, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS のスピロの成分に付いた付加水素 `spiro[benzofuran-2(3H),1'-cycloheptane]`,
/// `spiro[isobenzofuran-1(3H),9'-[9H]xanthen]-3-one`: 括弧の付加水素を名前の頭の指示水素 `3H-spiro[...]` にする。
pub(super) fn cas_spiro_added_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("spiro[") else { return n };
    if lo[..i].ends_with("di") || lo[..i].ends_with("tri") {
        return n;
    }
    let Some(c) = matching_close(&t[i + 5..]).map(|k| i + 5 + k) else { return n };
    let b = t.as_bytes();
    let mut ind: Vec<String> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut depth = 0;
    let mut comp = 0;
    let mut k = i + 6;
    while k < c {
        match b[k] {
            b'(' | b'[' | b'{' => {
                // `-2(3H)` / `-[9H]`: 中が `数字[英字]'*H`
                let close = matching_close(&t[k..]).map(|x| k + x);
                if let Some(e) = close {
                    let inner = &t[k + 1..e];
                    let h = inner.strip_suffix(['H', 'h']).is_some_and(|x| !x.is_empty() && x.starts_with(|ch: char| ch.is_ascii_digit()) && x.chars().all(|ch| ch.is_ascii_alphanumeric() || ch == '\''));
                    let after_loc = b[k] == b'(' && k > 0 && (b[k - 1].is_ascii_digit() || b[k - 1] == b'\'') && matches!(b.get(e + 1), Some(b',' | b']' | b'-'));
                    let lead = b[k] == b'[' && k > 0 && b[k - 1] == b'-' && b.get(e + 1).is_some_and(|ch| ch.is_ascii_lowercase());
                    if h && (after_loc || lead) {
                        if after_loc {
                            let mut hh = inner.to_string();
                            if comp > 0 && !hh.contains('\'') {
                                hh.insert(hh.len() - 1, '\'');
                            }
                            ind.push(hh);
                        }
                        cuts.push((k, e + 1));
                        k = e + 1;
                        continue;
                    }
                }
                depth += 1;
            }
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 => comp += 1,
            _ => {}
        }
        k += 1;
    }
    if cuts.is_empty() {
        return n;
    }
    // 名前の頭 (spiro の前の hydro などを含む語の頭) に指示水素を置く
    let mut head = 0;
    let mut dep = 0i32;
    for (x, ch) in lo[..i].char_indices().rev() {
        match ch {
            ')' | ']' | '}' => dep += 1,
            '(' | '[' | '{' if dep == 0 => {
                head = x + 1;
                break;
            }
            '(' | '[' | '{' => dep -= 1,
            ' ' if dep == 0 => {
                head = x + 1;
                break;
            }
            _ => {}
        }
    }
    let lit = if ind.is_empty() { String::new() } else { format!("{}-", ind.join(",")) };
    let mut pieces: Vec<Piece> = vec![Piece::Src(0..head), Piece::Lit(&lit, head)];
    let mut last = head;
    for &(a, e) in &cuts {
        pieces.push(Piece::Src(last..a));
        last = e;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS `(1R-trans)-`, `[1S-cis]-`: 1 位の絶対配置 + 環の 2 つの中心の相対配置 → `(1R,trans)`
pub(super) fn cas_abs_cis_trans(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if !matches!(b[i], b'(' | b'[') {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j == i + 1 || !matches!(b.get(j), Some(b'R' | b'S')) || b.get(j + 1) != Some(&b'-') {
            continue;
        }
        let r = &t[j + 2..];
        let close = if b[i] == b'(' { ')' } else { ']' };
        for w in ["trans", "cis"] {
            if r.starts_with(w) && r[w.len()..].starts_with(close) {
                let lit = format!("({},{w})", &t[i + 1..j + 1]);
                let e = j + 2 + w.len() + 1;
                return cas_abs_cis_trans(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(e..t.len())]));
            }
        }
    }
    n
}

pub(super) fn uninvert(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts = split_top(&t, ", ");
    let mut pieces: Vec<Piece> = Vec::new();
    if parts.len() >= 2 {
        let head = parts[0].clone();
        let mut rest = &parts[1..];
        let mut subs: Option<std::ops::Range<usize>> = None;
        // `Bis(2-butyl) ether, (+/-)-`: 旋光の記号だけの部分は置換基でなく立体
        let rot = |x: &str| matches!(x, "(+)-" | "(-)-" | "(+/-)-" | "(+-)-" | "(+)/(-)-");
        // (`Tyrosine, D-`: L/D だけの部分も立体)
        let ld_only = |x: &str| matches!(x, "L-" | "D-" | "DL-");
        if t[rest[0].clone()].ends_with('-') && !t[rest[0].clone()].contains(' ') && !rot(&t[rest[0].clone()]) && !stereo_block(&t[rest[0].clone()]) && !ld_only(&t[rest[0].clone()]) {
            subs = Some(rest[0].clone());
            rest = &rest[1..];
        }
        let mut stereo = Vec::new();
        let mut esters = Vec::new();
        let mut salts = Vec::new();
        let mut mods = Vec::new();
        for r in rest {
            let x = &t[r.clone()];
            if let Some(e) = x.strip_suffix(" ester") {
                esters.push(r.start..r.start + e.len());
            } else if let Some(c) = x.strip_suffix(" salt") {
                salts.push(r.start..r.start + c.len());
            } else if x.ends_with('-') && !x.contains(' ') {
                stereo.push(r.clone());
            } else {
                mods.push(r.clone());
            }
        }
        // `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`: 位置付きのリン酸・硫酸エステルは
        // ここでは読まない (lib の parse_cas_locant_ester が読む。捨てて塩だけ読むと別物になる)
        if !salts.is_empty() && mods.iter().any(|m| {
            let x = t[m.clone()].to_ascii_lowercase();
            x.starts_with(|c: char| c.is_ascii_digit()) && (x.contains("phosphate") || x.contains("sulfate"))
        }) {
            return n;
        }
        // `Ethanethiol, 2-propylamino-, hydrogen sulfate (ester)` = R-S-SO3H (S-sulfo)、
        // `Ethanol, 2-...-, 1-(hydrogen sulfate)` = 2-...ethyl hydrogen sulfate
        if let [m] = mods.as_slice() {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            if matches!(x, "hydrogen sulfate (ester)" | "1-(hydrogen sulfate)" | "hydrogen sulfate") && stereo.is_empty() && esters.is_empty() && salts.is_empty() {
                if h.ends_with("thiol") && !h.contains(' ') {
                    pieces.push(Piece::Lit("S-sulfo-", head.start));
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.clone()));
                    }
                    pieces.push(Piece::Src(head.clone()));
                    return assemble(&n, &pieces);
                }
                if h.ends_with("anol") && !h.contains(' ') {
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.start..sb.end - 1));
                    }
                    pieces.push(Piece::Src(head.start..head.end - 2));
                    pieces.push(Piece::Lit("yl hydrogen sulfate", head.end));
                    return assemble(&n, &pieces);
                }
            }
        }
        // `1-tetradecanol, hydrogen sulfate, sodium salt`, `1-Naphthalenol, dihydrogen phosphate, disodium salt`,
        // `9-Octadecen-1-ol, hydrogen phosphate` (= ジエステル), `Cholestan-3-ol, dihydrogen phosphate`:
        // アルコールの OH のエステル → `1-tetradecanyl hydrogen sulfate sodium salt`
        if let [m] = mods.as_slice() {
            let x = t[m.clone()].to_ascii_lowercase();
            let h = t[head.clone()].to_ascii_lowercase();
            let acid = match x.trim_end_matches(" (ester)").trim_end_matches(" ester") {
                "hydrogen sulfate" => Some(("hydrogen sulfate", false)),
                "dihydrogen phosphate" => Some(("dihydrogen phosphate", false)),
                "hydrogen phosphate" => Some(("hydrogen phosphate", true)),
                _ => None,
            };
            // 1 価の金属・アンモニウムの塩だけ (2 価は酸 2 つ)
            let salt_ok = salts.len() <= 1
                && salts.iter().all(|r| {
                    let w = t[r.clone()].to_ascii_lowercase();
                    let w = w.trim_start_matches("mono").trim_start_matches("di");
                    matches!(w, "sodium" | "potassium" | "lithium" | "ammonium")
                });
            let yl_cut = if h == "phenol"
                || !h.contains(' ') && h.bytes().all(|c| c.is_ascii_alphanumeric() || b"-,()'".contains(&c)) && (h.ends_with("anol") || h.ends_with("enol") && !h.ends_with("phenol") || h.ends_with("-ol") || h.ends_with("thalenol")) {
                Some(head.end - 2)
            } else {
                None
            };
            if let (Some((aw, diester)), true, Some(cut), true) = (acid, salt_ok, yl_cut, stereo.is_empty() && esters.is_empty()) {
                if x.starts_with("hydrogen sulfate") && h.ends_with("thiol") {
                    return n;
                }
                if diester {
                    pieces.push(Piece::Lit("bis(", head.start));
                }
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                pieces.push(Piece::Src(head.start..cut));
                let tail = if diester { format!("yl) {aw}") } else { format!("yl {aw}") };
                pieces.push(Piece::Lit(&tail, head.end));
                let sw: String;
                if let Some(r) = salts.first() {
                    sw = format!(" {} salt", &t[r.clone()]);
                    pieces.push(Piece::Lit(&sw, r.start));
                    return assemble(&n, &pieces);
                }
                return assemble(&n, &pieces);
            }
        }
        // `Phenol, 2,6-dichloro-, 1-acetate`, `Ethanol, 2-chloro-, 1-benzoate`, `Benzenemethanol, 4-chloro-, 1-acetate`:
        // 位置付きの酸の陰イオン名はその OH のエステル → `2,6-dichlorophenyl acetate`
        // `Ethanol, ...-, 3,4,5-trimethoxybenzoate, dihydrochloride`:
        // 位置のない陰イオン名も (後ろの付加塩の語はそのまま残す)
        let salt_word = |x: &str| matches!(x.to_ascii_lowercase().as_str(), "hydrochloride" | "monohydrochloride" | "dihydrochloride" | "hydrobromide" | "monohydrobromide");
        let tail_salts = mods.iter().skip(1).all(|m| salt_word(&t[m.clone()]));
        if let Some(m) = mods.first().filter(|_| tail_salts) {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            // CAS `Ethanol, 2-...-, benzoate (ester)`, `..., methylcarbamate (ester)` も同じ (1 つの OH)
            let bare = |r: &str| !r.starts_with("di") && !r.starts_with("bis") && !r.starts_with("tri") && !r.contains(' ')
                // (`N-(7-chloro-4-quinolyl)anthranilate`: 酸の N の置換は可)
                && (!r.starts_with(|c: char| c.is_ascii_uppercase()) || r.starts_with("N-") || r.starts_with("N,N-"))
                // `2-acetate` は別の OH の位置。`3,4,5-trimethoxybenzoate` (複数のロカント + 置換基) は酸の側の置換
                && (!r.starts_with(|c: char| c.is_ascii_digit()) || r.split_once('-').is_some_and(|(l, _)| l.contains(',')));
            let (skip, acyl) = match x.strip_suffix(" (ester)") {
                Some(r) if bare(r) => (0, Some(r)),
                _ if x.starts_with("1-") => (2, x.strip_prefix("1-")),
                // `Benzenepropanol, ...-, alpha-acetate`: α 位 (= 1 位) の OH
                _ if x.starts_with("alpha-") && h.ends_with("anol") => (6, x.strip_prefix("alpha-")),
                // `Phenol, 4-butyl-, acetate`: CAS の索引名ではエステル (4-butylphenyl acetate)。PubChem の参照は
                // 混合物 (フェノール + 酢酸) とエステルがほぼ半々 (48:41) だが、命名の規則に従ってエステルにする
                _ if bare(x) && (h.ends_with("anol") || h == "phenol") && !salt_word(x) => (0, Some(x)),
                // ただしカルバマート・炭酸エステル・置換された酸 (`methylcarbamate`, `2-chloroethylcarbonate`,
                // `2,6-dimethylbenzoate`, `p-methoxybenzoate`) はエステル (PubChem)
                // (`diethylcarbamate` は 1 つのエステル)
                _ if h == "phenol"
                    && !x.contains(' ')
                    && (!x.starts_with("di") || ["dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diallyl", "diphenyl"].iter().any(|d| x.strip_prefix(d) == Some("carbamate")))
                    && !x.starts_with("bis")
                    && !x.starts_with("tri")
                    && !x.contains("carboxylate")
                    && (x.ends_with("carbamate") || x.ends_with("carbonate") || x.contains('-'))
                    && !salt_word(x) =>
                {
                    (0, Some(x))
                }
                _ => (2, None),
            };
            let acyl_ok = acyl.is_some_and(|r| r.ends_with("ate") && r.len() > 4 && r.bytes().all(|c| c.is_ascii_alphanumeric() || b"(),-'".contains(&c)));
            let yl: Option<(usize, &str)> = if h == "phenol" {
                Some((0, "phenyl"))
            } else if h == "benzenemethanol" || h == "benzyl alcohol" {
                Some((0, "benzyl"))
            } else if h.ends_with("anol") && h.bytes().all(|c| c.is_ascii_lowercase()) {
                Some((h.len() - 4, "yl"))
            } else {
                None
            };
            if let (true, Some((keep, lit)), true, true) = (acyl_ok, yl, stereo.is_empty(), esters.is_empty() && salts.is_empty()) {
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                if keep > 0 {
                    pieces.push(Piece::Src(head.start..head.start + keep));
                }
                pieces.push(Piece::Lit(lit, head.end));
                pieces.push(Piece::Lit(" ", m.start));
                pieces.push(Piece::Src(m.start + skip..m.start + skip + acyl.map_or(0, str::len)));
                for m2 in mods.iter().skip(1) {
                    pieces.push(Piece::Lit(" ", m2.start));
                    pieces.push(Piece::Src(m2.clone()));
                }
                return assemble(&n, &pieces);
            }
        }
        // NIST の誘導体名 `2-bromobenzyl alcohol, 3-methylbutyl ether`, `4-phenylphenol, acetate`,
        // `..., TMS`: 置換基を並べた ether に書き換える (ヒドロキシの H を置き換える)
        // (`Decylamine, acetate`, `Aniline, acetate`: OH のない塩基の後ろの -ate は塩)
        let base_head = {
            let h = t[head.clone()].to_ascii_lowercase();
            ["amine", "aniline", "pyridine", "imidazole", "piperidine", "morpholine", "guanidine", "piperazine", "quinoline"].iter().any(|e| h.ends_with(e))
        };
        if base_head && subs.is_none() && stereo.is_empty() && esters.is_empty() && salts.is_empty() && mods.len() == 1 {
            let w = &t[mods[0].clone()];
            if w.len() > 4 && w.ends_with("ate") && w.bytes().all(|c| c.is_ascii_lowercase()) {
                return assemble(&n, &[Piece::Src(head.clone()), Piece::Lit(" ", mods[0].start), Piece::Src(mods[0].clone())]);
            }
        }
        if subs.is_none() && stereo.is_empty() && esters.is_empty() && salts.is_empty() && !mods.is_empty() && !(base_head && mods.iter().all(|m| t[m.clone()].ends_with("ate"))) {
            let h_is_alcohol = t[head.clone()].ends_with(" alcohol");
            let deriv = |x: &str| -> Option<(usize, &'static str)> {
                if x.contains(' ') {
                    let r = x.strip_suffix(" ether")?;
                    return (!r.is_empty() && !r.contains(' ')).then_some((r.len(), ""));
                }
                // `2,5-difluorobenzyl alcohol, n-pentyl`: アルキルの語だけなら ether
                if h_is_alcohol && x.len() > 4 && x.ends_with("yl") && x.bytes().all(|c| c.is_ascii_lowercase() || c == b'-') && !x.ends_with("oyl") && !x.ends_with("carbonyl") {
                    return Some((x.len(), ""));
                }
                match x {
                    "TMS" | "TMS derivative" => return Some((0, "trimethylsilyl")),
                    "TBDMS" => return Some((0, "tert-butyldimethylsilyl")),
                    _ => {}
                }
                let r = x.strip_suffix("ate")?;
                (r.len() > 2 && r.chars().all(|c| c.is_ascii_alphanumeric() || "()-,'".contains(c))).then_some((r.len(), "yl"))
            };
            let ds: Vec<Option<(usize, &str)>> = mods.iter().map(|m| deriv(&t[m.clone()])).collect();
            if ds.iter().all(|d| d.is_some()) {
                let h = &t[head.clone()];
                let hend = if h.ends_with(" alcohol") { head.end - 8 } else { head.end };
                pieces.push(Piece::Src(head.start..hend));
                for (m, d) in mods.iter().zip(&ds) {
                    let (len, lit) = d.unwrap();
                    pieces.push(Piece::Lit(" ", m.start));
                    if len > 0 {
                        pieces.push(Piece::Src(m.start..m.start + len));
                    }
                    if !lit.is_empty() {
                        pieces.push(Piece::Lit(lit, m.start + len));
                    }
                }
                pieces.push(Piece::Lit(" ether", head.end));
                return assemble(&n, &pieces);
            }
        }
        // (`o-Anisic acid, 3,5-diiodo-`, `p-Cymene-2-carboxanilide, ...`: o-/m-/p- で始まる母体の前のハイフンは残す)
        let omp_head = t[head.clone()].len() > 2 && matches!(t.as_bytes()[head.start], b'o' | b'm' | b'p' | b'O' | b'M' | b'P') && t.as_bytes()[head.start + 1] == b'-';
        let head_letter = t[head.clone()].starts_with(|c: char| c.is_ascii_alphabetic())
            && !["L-", "D-", "DL-"].iter().any(|x| t[head.clone()].starts_with(x))
            && !omp_head;
        // `Benzylphenethylamine, N-methoxycarbonyl-`: 母体が置換基で始まるならハイフンを残す
        // (methoxycarbonylbenzyl とつながらないように)
        let head_is_prefixed = {
            let h = t[head.clone()].to_ascii_lowercase();
            ["benzyl", "phenethyl"].iter().any(|p| h.starts_with(p) && h.len() > p.len() + 7)
                && t[subs.clone().unwrap_or(0..0)].trim_end_matches('-').ends_with(|c: char| c.is_ascii_lowercase())
        };
        // `Glycine, N-acetyl-, L-` → N-acetyl-L-glycine: アミノ酸の L/D は母体の直前
        let is_ld = |r: &std::ops::Range<usize>| matches!(&t[r.clone()], "L-" | "D-" | "DL-");
        let front = |pieces: &mut Vec<Piece>| {
            for st in stereo.iter().filter(|r| !is_ld(r)) {
                pieces.push(Piece::Src(st.clone()));
            }
            let ld: Vec<_> = stereo.iter().filter(|r| is_ld(r)).collect();
            if let Some(sb) = &subs {
                if !ld.is_empty() {
                    pieces.push(Piece::Src(sb.clone()));
                } else if head_letter && !head_is_prefixed {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                } else {
                    pieces.push(Piece::Src(sb.clone()));
                }
            }
            for st in ld {
                pieces.push(Piece::Src(st.clone()));
            }
        };
        if esters.is_empty() && !salts.is_empty() && acid_to_ate(&t, head.clone()).is_none() {
            // 酸でない母体 `Octanamide, N-hydroxy-, potassium salt` → `N-hydroxyOctanamide potassium salt`
            // (金属の塩は組み立ての後で最も酸性の H を除く)
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
            for sl in &salts {
                pieces.push(Piece::Lit(" ", sl.start));
                pieces.push(Piece::Src(sl.start..sl.end + 5));
            }
            return assemble(&n, &pieces);
        }
        if !esters.is_empty() || !salts.is_empty() {
            let Some((keep, ending)) = acid_to_ate(&t, head.clone()) else { return n };
            for (i, e) in esters.iter().chain(salts.iter()).enumerate() {
                if i > 0 {
                    pieces.push(Piece::Lit(" ", e.start));
                }
                pieces.push(Piece::Src(e.clone()));
            }
            // `Carbamic acid, dimethyl-, 1,2-phenylene ester`: 2 価・3 価のアルコールの基は酸の数を明示する
            // (`1,2-phenylene bis(dimethylcarbamate)`; `dimethylcarbamate` の di を倍数と読まない)
            let mult = match esters.as_slice() {
                [e] if salts.is_empty() && !t[e.clone()].contains(' ') => {
                    let w = t[e.clone()].to_ascii_lowercase();
                    if w.ends_with("triyl") {
                        Some("tris(")
                    } else if w.ends_with("diyl") || w.ends_with("ylene") {
                        Some("bis(")
                    } else {
                        None
                    }
                }
                _ => None,
            };
            pieces.push(Piece::Lit(" ", head.start));
            if let Some(m) = mult {
                pieces.push(Piece::Lit(m, head.start));
            }
            front(&mut pieces);
            pieces.push(Piece::Src(keep.clone()));
            pieces.push(Piece::Lit(ending, keep.end));
            if mult.is_some() {
                pieces.push(Piece::Lit(")", keep.end));
            }
        } else if let Some((sb, close_at)) = subs.clone().and_then(|sb| closed_mult(&t[sb.clone()]).map(|c| (sb.clone(), sb.start + c))) {
            // `Piperazine, 1,1'-methylenebis(4-phenyl)-` → 1,1'-methylenebis(4-phenylpiperazine)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            pieces.push(Piece::Src(sb.start..close_at));
            pieces.push(Piece::Src(head.clone()));
            pieces.push(Piece::Src(close_at..close_at + 1));
        } else if let Some(sb) = subs.clone().filter(|sb| {
            let x = &t[sb.clone()];
            ["bis-", "tris-", "tetrakis-"].iter().any(|m| x.ends_with(m)) || open_bracket(x)
        }) {
            // CAS の乗法 `Benzene, 1,1'-methylenebis-` → 1,1'-methylenebis(benzene);
            // `Benzamide, N,N'-(...)bis(4-chloro-` → ...bis(4-chlorobenzamide)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if open_bracket(&t[sb.clone()]) {
                // 閉じる括弧は開いた括弧に合わせる (`6,6'-oxybis[2,3-diphenyl-`)
                let x = &t[sb.clone()];
                let mut depth = 0i32;
                let mut close = ")";
                for c in x.chars().rev() {
                    match c {
                        ')' | ']' | '}' => depth += 1,
                        '(' | '[' | '{' if depth == 0 => {
                            close = match c {
                                '[' => "]",
                                '{' => "}",
                                _ => ")",
                            };
                            break;
                        }
                        '(' | '[' | '{' => depth -= 1,
                        _ => {}
                    }
                }
                // `bis[trimethyl-` + Silane → bis[trimethylsilane] (語の末尾のハイフンは落とす)
                let xb = x.as_bytes();
                let drop_hy = head_letter && xb.len() >= 2 && xb[xb.len() - 1] == b'-' && xb[xb.len() - 2].is_ascii_lowercase();
                pieces.push(Piece::Src(sb.start..sb.end - usize::from(drop_hy)));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(close, head.end));
            } else {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit("(", head.start));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(")", head.end));
            }
        } else if matches!(
            t[head.clone()].to_ascii_lowercase().as_str(),
            "ether" | "ketone" | "sulfide" | "disulfide" | "sulfone" | "sulfoxide" | "peroxide" | "selenide"
        ) && (subs.is_some() || !mods.is_empty())
        {
            // `Ether, bis(m-nitrobenzyl)-` → bis(m-nitrobenzyl) ether; `Ketone, methyl phenyl`
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if let Some(sb) = &subs {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit(" ", sb.end));
            }
            for m in &mods {
                pieces.push(Piece::Src(m.clone()));
                pieces.push(Piece::Lit(" ", m.end));
            }
            pieces.push(Piece::Src(head.clone()));
            return assemble(&n, &pieces);
        } else if subs.is_some() || !stereo.is_empty() {
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
        } else if !mods.is_empty()
            && mods.iter().all(|m| {
                // `Pyridine, 1-oxide`, `1,2,3-Oxathiazin-4(3H)-one, 2,2-dioxide`: 置換基なしで N-オキシドだけ
                let x = t[m.clone()].to_ascii_lowercase();
                x.split_once('-').is_some_and(|(l, w)| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || c == b',' || c == b'\'') && matches!(w, "oxide" | "dioxide" | "trioxide" | "tetraoxide" | "sulfide" | "sulphide" | "selenide"))
            })
        {
            pieces.push(Piece::Src(head.clone()));
        } else {
            return n;
        }
        let hyd_mod = mods.len() == 1 && t[mods[0].clone()].ends_with("hydrazide");
        for m in mods {
            pieces.push(Piece::Lit(" ", m.start));
            pieces.push(Piece::Src(m));
        }
        let out = assemble(&n, &pieces);
        // `Glycine, N-methyl-, 2-(benzylidene)hydrazide`: 戻した名前をアミノ酸のヒドラジドに
        if hyd_mod && !out.text.contains(", ") {
            return uninvert(out);
        }
        return out;
    }
    // `5-ethylthiophene-2-carboxylic acid methyl ester`, `glycine ethyl ester hydrochloride`
    let salt_tail = [" hydrochloride", " hydrobromide", " monohydrochloride", " dihydrochloride", " tosylate", " p-toluenesulfonate", " trifluoroacetate"]
        .iter()
        .find(|s| t.ends_with(*s))
        .copied()
        .unwrap_or("");
    let body_end = t.len() - salt_tail.len();
    // `4-(...)butyric acid sodium salt` → sodium 4-(...)butyrate
    for cat in ["sodium", "potassium", "lithium", "disodium", "dipotassium", "calcium", "magnesium", "ammonium"] {
        let tail = format!(" {cat} salt");
        if let Some(body) = t.strip_suffix(tail.as_str()) {
            if body.ends_with(" acid") && !body[..body.len() - 5].contains(' ') {
                if let Some((keep, ending)) = acid_to_ate(&t, 0..body.len()) {
                    let cat_r = body.len() + 1..body.len() + 1 + cat.len();
                    pieces.push(Piece::Src(cat_r));
                    pieces.push(Piece::Lit(" ", 0));
                    pieces.push(Piece::Src(keep.clone()));
                    pieces.push(Piece::Lit(ending, keep.end));
                    return assemble(&n, &pieces);
                }
            }
        }
    }
    if t[..body_end].ends_with(" ester") {
        let ester_end = body_end - 6;
        let head = t.rfind(" acid ").map(|k| 0..k + 5).or_else(|| t.find(' ').map(|k| 0..k));
        if let Some(head) = head.filter(|h| h.end < ester_end) {
            let est = head.end + 1..ester_end;
            // 先頭の立体記述子 `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester` は全体の前に残す
            // (どちらの語の立体中心かは組み立てで決まる)
            // ロカントのない R/S 1 つだけ (`(2S,4R)-` は酸の側の番号、`(E)-` は酸の側の二重結合のことが多い)。
            // 酸の側で立体中心が見つからなかったときの読み直し (LEAD_STEREO_FRONT) でだけ
            let lead = if LEAD_STEREO_FRONT.with(|c| c.get()) && (t.starts_with("(S)-") || t.starts_with("(R)-")) { 4 } else { 0 };
            let head = lead..head.end;
            if let Some((keep, ending)) = acid_to_ate(&t, head) {
                if lead > 0 {
                    pieces.push(Piece::Src(0..lead));
                }
                pieces.push(Piece::Src(est));
                pieces.push(Piece::Lit(" ", 0));
                pieces.push(Piece::Src(keep.clone()));
                pieces.push(Piece::Lit(ending, keep.end));
                pieces.push(Piece::Src(body_end..t.len()));
                return assemble(&n, &pieces);
            }
        }
    }
    // `thiophene-2-carboxylic acid (2-p-tolyl-ethyl)-amide`, `benzoic acid cyclopropylamide`,
    // `propane-2-sulfonic acid phenylamide`: N 置換アミドに直す
    // `benzoic acid [benzylidene]-hydrazide`, `acetic acid 2-phenylhydrazide`: N'-置換ヒドラジド
    let hyd = t[..body_end].ends_with("hydrazide");
    if t[..body_end].ends_with("amide") || hyd {
        // `N-methylglycine 2-(benzylidene)hydrazide` → 1-(N-methylglycyl)-2-(benzylidene)hydrazine
        // (glycine の N と hydrazide の N を分けるためアシルにする)
        let aa = if hyd && !t[..body_end].contains(" acid ") {
            t.find(' ').filter(|&k| {
                let w = t[..k].to_ascii_lowercase();
                k < body_end && !t[k + 1..body_end].contains(' ') && ["glycine", "alanine", "valine", "leucine", "proline", "serine", "sarcosine"].iter().any(|a| w.ends_with(a))
            })
        } else {
            None
        };
        if let Some(k) = aa {
            let mut r0 = k + 1;
            if t[r0..].starts_with("2-") || t[r0..].starts_with("N'-") {
                r0 = t[r0..].find('-').map_or(r0, |x| r0 + x + 1);
            }
            let mut r1 = body_end - 9;
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            // 先頭の立体記述子 `(Z)-` は前に残す
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    if t[1..c].chars().all(|ch| ch.is_ascii_digit() || "RSEZrs,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            pieces.push(Piece::Lit("1-(", lead));
            pieces.push(Piece::Src(lead..k - 3));
            pieces.push(Piece::Lit("yl)", k - 3));
            if r1 > r0 {
                pieces.push(Piece::Lit("-2-(", r0));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit(")", r1));
            }
            pieces.push(Piece::Lit("hydrazine", body_end));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
        // `biphenyl-4-sulfonic acid-(4-hydroxybutyl)-methyl-amide`: acid の後の空白がハイフン
        if let Some(k) = t[..body_end].rfind(" acid ").or_else(|| t[..body_end].rfind(" acid-").filter(|&k| !hyd && t[k + 6..body_end].contains(|c: char| c.is_ascii_lowercase()))) {
            let stem = &t[..k];
            let lo = stem.to_ascii_lowercase();
            let (cut, ending) = if lo.ends_with("carboxylic") {
                if hyd { (k - 6, "ohydrazide") } else { (k - 4, "amide") }
            } else if lo.ends_with("sulfonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("oic") && !lo.ends_with("carbamic") {
                (k - 3, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("ic") && !lo.ends_with("carbamic") && !lo.ends_with("sulfamic") && !lo.ends_with("carbonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else {
                return n;
            };
            let mut r0 = k + 6;
            if hyd && t[r0..].starts_with("2-") {
                r0 += 2;
            }
            // `acetic acid N'-(3-chloro-2-methylphenyl)hydrazide`: N' は書き足すので落とす
            if hyd && t[r0..].starts_with("N'-") {
                r0 += 3;
            }
            let mut r1 = body_end - if hyd { 9 } else { 5 };
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            let r = &t[r0..r1.max(r0)];
            if r.contains(' ') {
                return n;
            }
            // 先頭の立体記述子 `(2S,5R)-` の後に N-置換基を置く
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    let inner = &t[1..c];
                    if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "RSEZrsac,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            // `acid (2-hydroxy-ethyl)-methyl-amide`, `acid isobutyl-[2-(...)ethyl]-amide`: 置換基 2 つ (N,N)
            let parts = amide_n_parts(r);
            if !hyd && parts.len() == 2 {
                for (a, b) in &parts {
                    let x = &r[*a..*b];
                    let wrapped = matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1);
                    pieces.push(Piece::Lit("N-", lead));
                    if !wrapped {
                        pieces.push(Piece::Lit("(", lead));
                    }
                    pieces.push(Piece::Src(r0 + a..r0 + b));
                    if !wrapped {
                        pieces.push(Piece::Lit(")", lead));
                    }
                    pieces.push(Piece::Lit("-", lead));
                }
            } else if !hyd && (r.starts_with("di") && !r.starts_with("diphenylmethyl") || r.starts_with("bis")) && !r[2..].contains('-') {
                // `acid dimethylamide`, `acid diethyl-amide` = N,N-
                pieces.push(Piece::Lit("N,N-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && ["N-", "N'-", "N,N-", "N',N'-", "N,N'-"].iter().any(|x| r.starts_with(x)) {
                // `quinoxaline-6-carboxylic acid N-methylhydrazide`: 自分のロカントを持つ
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && (r.contains("-N'-") || r.contains("-N-")) {
                // `benzoic acid N'-acetyl-N'-isopropyl-hydrazide`: 置換基の並びにロカントがある
                pieces.push(Piece::Lit("N'-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if !r.is_empty() {
                let wrapped = matches!(r.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(r) == Some(r.len() - 1);
                pieces.push(Piece::Lit(if hyd { "N'-" } else { "N-" }, lead));
                if !wrapped {
                    pieces.push(Piece::Lit("(", lead));
                }
                pieces.push(Piece::Src(r0..r1));
                if !wrapped {
                    pieces.push(Piece::Lit(")", lead));
                }
                pieces.push(Piece::Lit("-", lead));
            }
            pieces.push(Piece::Src(lead..cut));
            pieces.push(Piece::Lit(ending, cut));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
    }
    n
}

/// CAS の索引の版 `(9CI)`, `(8CI)` を落とす。
pub(super) fn drop_cas_index(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut pieces = Vec::new();
    let mut last = 0;
    // `(9CI)`, `(7CI,8CI)`, `(8CI,9CI)`
    let b = t.as_bytes();
    let mut k = 0;
    while let Some(off) = t[k..].find('(') {
        let st = k + off;
        let mut q = st + 1;
        let mut n = 0;
        while q + 3 <= b.len() && b[q].is_ascii_digit() && &b[q + 1..q + 3] == b"CI" {
            n += 1;
            q += 3;
            if b.get(q) == Some(&b',') {
                q += 1;
            } else {
                break;
            }
        }
        if n > 0 && b.get(q) == Some(&b')') {
            let start = if st > 0 && b[st - 1] == b' ' { st - 1 } else { st };
            if start >= last {
                pieces.push(Piece::Src(last..start));
                last = q + 1;
            }
            k = q + 1;
        } else {
            k = st + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 修飾語の語の書き換え (空白かコンマの後の 1 語):
/// - `3-thiosemicarbazone` → `thiosemicarbazone` (3 は既定の位置)
/// - `4-phenylsemicarbazone`, `4-(p-tolyl)-3-thiosemicarbazone`, `4,4-dimethylsemicarbazone` → `(phenylcarbamoyl)hydrazone`,
///   `[(p-tolyl)carbamothioyl]hydrazone`, `(dimethylcarbamoyl)hydrazone` (N4 はアミドの N)
/// - `5-chloro-2-methylphenylhydrazone` → `(5-chloro-2-methylphenyl)hydrazone` (位置付きの置換基はフェニルのもの)
/// - `o-methyloxime`, `o-(2-thenoyl)oxime` → `O-...` (オルトでない)
pub(super) fn semicarbazone_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let b = t.as_bytes();
    let mut st = 0;
    while st < t.len() {
        if st > 0 && b[st - 1] != b' ' {
            st += 1;
            continue;
        }
        let w = &t[st..];
        // 語の終わり: 括弧の外の空白かコンマ
        let mut depth = 0i32;
        let mut end = w.len();
        for (i, c) in w.char_indices() {
            match c {
                '(' | '[' => depth += 1,
                ')' | ']' => depth -= 1,
                ' ' if depth == 0 => {
                    end = i;
                    break;
                }
                ',' if depth == 0 && w[i + 1..].starts_with(' ') => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        let word = &w[..end];
        let rep = rewrite_modifier_word(word);
        if let Some(r) = rep {
            hits.push((st, st + end, r));
        }
        st += end.max(1);
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// 括弧の外の `N-` / `N,N-` (語頭か `-` の後) を `4-` / `4,4-` に。なければ None。
fn n_to_4(head: &str) -> Option<String> {
    let b = head.as_bytes();
    let mut out = String::with_capacity(head.len());
    let (mut depth, mut i, mut hit) = (0i32, 0usize, false);
    while i < b.len() {
        let at_start = i == 0 || b[i - 1] == b'-';
        if depth == 0 && at_start {
            if head[i..].starts_with("N,N-") {
                out.push_str("4,4-");
                i += 4;
                hit = true;
                continue;
            }
            if head[i..].starts_with("N-") {
                out.push_str("4-");
                i += 2;
                hit = true;
                continue;
            }
        }
        match b[i] {
            b'(' | b'[' => depth += 1,
            b')' | b']' => depth -= 1,
            _ => {}
        }
        out.push(b[i] as char);
        i += 1;
    }
    hit.then_some(out)
}

pub(super) fn rewrite_modifier_word(word: &str) -> Option<String> {
    if let Some(r) = word.strip_prefix("o-").filter(|r| r.ends_with("oxime") && !r.starts_with(|c: char| c.is_ascii_digit())) {
        return Some(format!("O-{r}"));
    }
    for (sc, acyl) in [("thiosemicarbazone", "carbamothioyl"), ("semicarbazone", "carbamoyl")] {
        let Some(head) = word.strip_suffix(sc) else { continue };
        // `-3-` / `3-` のロカント (thio の位置) を落とす
        let head = if sc.starts_with("thio") { head.strip_suffix("3-").unwrap_or(head) } else { head };
        let head = head.strip_suffix('-').unwrap_or(head);
        if head.is_empty() {
            return (word != sc).then(|| sc.to_string());
        }
        // `N-phenylsemicarbazone`, `N-(4-methylphenyl)thiosemicarbazone` (PubChem): N は末端の N4
        let n4 = n_to_4(head);
        let head = n4.as_deref().unwrap_or(head);
        // `4-phenyl`, `4-(p-tolyl)`, `4,4-dimethyl`, `4-methyl-4-phenyl`: 位置がすべて 4
        let mut rest = head;
        let mut subs = String::new();
        loop {
            let r = rest.strip_prefix("4,4-").or_else(|| rest.strip_prefix("4-"))?;
            let mul = if rest.starts_with("4,4-") { "di" } else { "" };
            // 次の `-4-` まで
            let mut depth = 0i32;
            let mut cut = r.len();
            for (i, c) in r.char_indices() {
                match c {
                    '(' | '[' => depth += 1,
                    ')' | ']' => depth -= 1,
                    '-' if depth == 0 && (r[i + 1..].starts_with("4-") || r[i + 1..].starts_with("4,4-")) => {
                        cut = i;
                        break;
                    }
                    _ => {}
                }
            }
            let g = &r[..cut];
            if g.is_empty() || g.contains(|c: char| c.is_ascii_digit()) && !g.starts_with(['(', '[']) {
                return None;
            }
            // (`4,4-dimethyl` の di は語に含まれる)
            if !mul.is_empty() && !g.starts_with("di") && !g.starts_with("bis") {
                return None;
            }
            subs.push_str(g);
            if cut == r.len() {
                break;
            }
            rest = &r[cut + 1..];
        }
        return Some(if subs.contains(['(', '[']) { format!("[{subs}{acyl}]hydrazone") } else { format!("({subs}{acyl})hydrazone") });
    }
    if let Some(head) = word.strip_suffix("phenylhydrazone") {
        // 位置付きの置換基 (位置は 2-6、コンマ区切りも)
        let loc_ok = head.starts_with(|c: char| c.is_ascii_digit()) && head.ends_with(|c: char| c.is_ascii_lowercase() || c == ')');
        let first = head.split('-').next().unwrap_or("");
        let locs_ok = !first.is_empty() && first.split(',').all(|x| x.len() == 1 && matches!(x.as_bytes()[0], b'2'..=b'6'));
        if loc_ok && locs_ok && head.matches('(').count() == head.matches(')').count() && !head.starts_with('(') {
            return Some(format!("({head}phenyl)hydrazone"));
        }
    }
    None
}

/// CAS の `..., 2-ethyl-4-methyl ester`, `1-ethyl-3-(2-chloroethyl) ester`: 位置付きの複数のアルコールの基を空白で区切る
/// (`2-ethyl 4-methyl ester`)
pub(super) fn cas_locant_diester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut from = 0;
    while let Some(off) = t[from..].find(" ester") {
        let e = from + off;
        from = e + 6;
        let Some(c) = t[..e].rfind(", ") else { continue };
        let seg = &t[c + 2..e];
        if seg.contains(", ") {
            continue;
        }
        // 括弧の外のハイフンで切る
        let mut toks: Vec<(usize, usize)> = Vec::new();
        let mut depth = 0i32;
        let mut st = 0;
        for (i, ch) in seg.char_indices() {
            match ch {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                '-' if depth == 0 => {
                    toks.push((st, i));
                    st = i + 1;
                }
                _ => {}
            }
        }
        toks.push((st, seg.len()));
        if toks.len() < 4 || !toks.len().is_multiple_of(2) {
            continue;
        }
        let is_loc = |x: &str| !x.is_empty() && x.split(',').all(|y| !y.is_empty() && y.trim_end_matches('\'').bytes().all(|b| b.is_ascii_digit()));
        // 酸が多価 (`...dicarboxylic acid`, `...dioic acid`) で、それぞれの語がアルキル・アリールの基 (`...yl`) のときだけ
        // (`4-iodo-2-butynyl ester`, `5-methyl-2-isopropylcyclohexyl ester` は 1 つの基)
        let head = t[..t.find(", ").unwrap_or(0)].to_ascii_lowercase();
        let multi = ["dicarboxylic", "tricarboxylic", "tetracarboxylic", "dioic", "trioic", "tetraoic", "disulfonic", "diacetic", "dipropanoic", "dipropionic"].iter().any(|w| head.contains(w));
        let ok = multi && toks.chunks(2).all(|p| is_loc(&seg[p[0].0..p[0].1]) && seg[p[1].0..p[1].1].starts_with(|ch: char| ch.is_ascii_alphabetic() || ch == '(') && seg[p[1].0..p[1].1].ends_with("yl"));
        if !ok {
            continue;
        }
        // 2 つ目以降の組の前のハイフンを空白に
        for p in toks.chunks(2).skip(1) {
            let h = c + 2 + p[0].0 - 1;
            hits.push((h, h + 1, " ".to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `2-Butenedioic acid (2Z)-, bis(1-methylethyl) ester`: 見出しの直後の立体記述子を最後へ
/// (`2-Butenedioic acid, bis(1-methylethyl) ester, (2Z)-`)
pub(super) fn cas_heading_stereo_first(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(")-, ") else { return n };
    let Some(o) = t[..k].rfind(" (") else { return n };
    let desc = &t[o + 2..k];
    if desc.is_empty() || t[..o].contains([',', '(']) && !t[..o].contains(' ') {
        return n;
    }
    let ok = desc.split(',').all(|d| {
        let core = d.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
        matches!(core, "E" | "Z" | "R" | "S" | "R*" | "S*") || ["alpha", "beta"].iter().any(|g| core.ends_with(g))
    });
    if !ok {
        return n;
    }
    let pieces = [Piece::Src(0..o), Piece::Src(k + 2..t.len()), Piece::Lit(", (", t.len()), Piece::Src(o + 2..k + 2)];
    assemble(&n, &pieces)
}

/// CAS の見出し `o-Toluenesulfonamide, 4-amino-` の番号はスルホンアミドが 1 (`2-methylbenzenesulfonamide`)。
/// 倒置していない `5-Chloro-o-toluenesulfonamide` はトルエンの番号 (メチルが 1) なので、見出しだけ先に書き換える
pub(super) fn cas_toluenesulfon_heading(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let lo = t[..k].to_ascii_lowercase();
    let to = if lo.starts_with("o-toluenesulfon") {
        "2-Methylbenzenesulfon"
    } else if lo.starts_with("m-toluenesulfon") {
        "3-Methylbenzenesulfon"
    } else {
        return n;
    };
    if lo.contains(' ') {
        return n;
    }
    replace_hits(n, &t, vec![(0, "o-toluenesulfon".len(), to.to_string())])
}

/// `Benzene,1-ethyl-4-isocyano-`, `Glycine,N-[...]-,methyl ester` (CAS の見出しで、カンマの後の空白がない):
/// 深さ 0 で英字 (か `)`) の直後のカンマに続くのがロカント付きの接頭語 (`1-`, `N-`, `N,N-`, `alpha-`) なら空白を入れる。
/// 接頭語の並びの後の `-,methyl ester` も同じ
pub(super) fn cas_comma_without_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // 見出しは空白のない 1 語で、大文字で始まる
    // (`4-Cinnolinol,6-methyl-`, `1H-Indole,5-...-`, `1,1'-Biphenyl,4,4'-...-`: 見出しの先頭のロカント。
    // 最初の語の後のカンマを見る)
    let Some(c0) = (0..b.len()).find(|&i| b[i] == b',' && i > 1 && b[i - 1].is_ascii_alphabetic() && b[i - 2].is_ascii_alphabetic()).or_else(|| t.find(',')) else { return n };
    let head = &t[..c0];
    let head_word = head.rsplit('-').next().unwrap_or(head);
    // (`2h-Indol-2-one,1,3-dihydro-...-`, `4H-imidazol-4-one,3-ethyl-...-`: 先頭は指示水素、最後は接尾語)
    let lead = head.find(|c: char| c.is_ascii_alphabetic() && c != 'h' && c != 'H').map_or(0, |k| k);
    let lead_loc = lead > 0
        && t.ends_with('-')
        && head[..lead].ends_with('-')
        && head[..lead].bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'' | b'H' | b'h' | b'-'))
        // (`1,3,5-Triazino(1,2-a)benzimidazole-10(2H)-carboxamide,`: 最初の語の後に縮合の括弧)
        && head[lead..].bytes().take_while(|c| c.is_ascii_alphabetic()).count() >= 4;
    let _ = head_word;
    if head.contains(' ') || !(head.starts_with(|c: char| c.is_ascii_uppercase()) || lead_loc) || !head.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')') {
        return n;
    }
    if head.bytes().filter(|&c| c == b'(' || c == b'[').count() != head.bytes().filter(|&c| c == b')' || c == b']').count() {
        return n;
    }
    // 見出しの最後の部分は語 (`Benzene`, `...-carboxamide`, `Platinum(II)`)。`pentadeca-1(15),11,13-triene`,
    // `Hexahydro-1H-3a,6-methano...` のようなロカントの並びのカンマは除く
    // `Alpha,alpha-dimethyl...` の Alpha はロカント
    if ["alpha", "beta", "gamma", "delta", "omega", "epsilon"].contains(&head.to_ascii_lowercase().as_str()) {
        return n;
    }
    let last = head.rsplit('-').next().unwrap_or(head);
    let word = last.trim_end_matches(['I', 'V', 'X', '(', ')']);
    let roman_ok = last.len() == word.len() || last[word.len()..].starts_with('(') && last.ends_with(')');
    // (`Oxacyclododec-3-en-2-one,`: 接尾語の前にロカントがあれば短い語尾も)
    let suffix_loc = head.len() > last.len() + 1 && head[..head.len() - last.len() - 1].ends_with(|c: char| c.is_ascii_digit());
    if !(roman_ok && (word.len() >= 4 || (lead_loc || suffix_loc) && word.len() >= 2) && word.chars().all(|c| c.is_ascii_alphabetic())) {
        return n;
    }
    let rest = &t[c0 + 1..];
    let locant_head = |r: &str| -> bool {
        let Some(h) = r.find('-') else { return false };
        let l = &r[..h];
        !l.is_empty() && (l.split(',').all(|x| !x.is_empty() && (x.chars().all(|c| c.is_ascii_digit() || c == '\'' || c.is_ascii_lowercase() && x.len() <= 4 && x.starts_with(|d: char| d.is_ascii_digit())) || matches!(x, "N" | "O" | "S" | "n" | "alpha" | "beta" | "N'" | "N1" | "N2" | "N4"))))
    };
    // (`Cyclohexanol,(1R,2S)-2-methyl-`, `...-16-ol,(16beta)-`: 立体の括弧で始まる)
    let stereo_head = |r: &str| r.starts_with('(') && r.find(")-").is_some_and(|c| r[1..c].split(',').all(|x| !x.is_empty() && x.bytes().all(|ch| ch.is_ascii_alphanumeric() || ch == b'*' || ch == b'\'')));
    if !(locant_head(rest) || stereo_head(rest)) || !rest.contains("-") {
        return n;
    }
    let mut hits = vec![(c0 + 1, c0 + 1, " ".to_string())];
    // 後ろの `-,methyl ester`, `-,(2Z)-...`
    let mut depth = 0i32;
    for i in c0 + 1..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && b[i - 1] == b'-' && b.get(i + 1).is_some_and(|c| *c != b' ') => hits.push((i + 1, i + 1, " ".to_string())),
            _ => {}
        }
    }
    replace_hits(n, &t, hits)
}

/// CAS の置換されたヒドラジド `Benzoic acid, 2-benzoylhydrazide`, `Acetic acid, 1-methylhydrazide`,
/// `Benzoic acid, 4-chloro-, 2-(1-methylethyl)hydrazide`: ヒドラジンの位置 1 / 2 は N / N'。
/// 置換基の並びに入れて `Benzoic acid, N'-benzoyl-, hydrazide` にする (後の CAS の処理が読む)
pub(super) fn cas_substituted_hydrazide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(c) = lo.rfind(", ") else { return n };
    let tail = &lo[c + 2..];
    let Some(body) = tail.strip_suffix("hydrazide") else { return n };
    if !lo[..c].contains(" acid") || body.is_empty() {
        return n;
    }
    // `1-methyl-2-phenyl` を (位置, 基) に分ける (括弧の外の `-<数字>-` で区切る)
    let bb = body.as_bytes();
    let mut segs: Vec<(String, String)> = Vec::new();
    let mut k = 0;
    while k < bb.len() {
        let st = k;
        while k < bb.len() && (bb[k].is_ascii_digit() || bb[k] == b',') {
            k += 1;
        }
        if k == st || bb.get(k) != Some(&b'-') {
            return n;
        }
        let loc = &body[st..k];
        k += 1;
        let ys = k;
        let mut depth = 0i32;
        while k < bb.len() {
            match bb[k] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                b'-' if depth == 0 && bb.get(k + 1).is_some_and(u8::is_ascii_digit) => break,
                _ => {}
            }
            k += 1;
        }
        let y = &t[c + 2 + ys..c + 2 + k];
        if y.is_empty() || y.contains(' ') {
            return n;
        }
        let nloc: Option<Vec<&str>> = loc.split(',').map(|d| match d {
            "1" => Some("N"),
            "2" => Some("N'"),
            _ => None,
        }).collect();
        let Some(nloc) = nloc else { return n };
        segs.push((nloc.join(","), y.to_string()));
        if k < bb.len() {
            k += 1;
        }
    }
    let subs: String = segs.iter().map(|(l, y)| format!("{l}-{y}-")).collect();
    // 前が置換基の並び (`, 4-chloro-`) ならその後ろにつなぐ
    let head = &t[..c];
    let lit = if head.ends_with('-') && head.contains(", ") { format!("{subs}, hydrazide") } else { format!(", {subs}, hydrazide") };
    assemble(&n, &[Piece::Src(0..c), Piece::Lit(&lit, c)])
}

/// `Acetic acid,[(...)thio]-` のように見出しの `acid,` の後に空白がなければ補う
/// (版の注記 `(9CI)` は lib.rs の parse が先に外す)
pub(super) fn cas_acid_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let lo = t.to_ascii_lowercase();
    if let Some(i) = lo.find(" acid,") {
        let k = i + " acid,".len();
        if lo.as_bytes().get(k).is_some_and(|c| !matches!(c, b' ' | b',')) {
            hits.push((k, k, " ".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}
