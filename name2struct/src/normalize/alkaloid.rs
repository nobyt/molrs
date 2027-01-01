//! アルカロイドの母体水素化物 (P-101.2) の CAS の書き方。

use super::*;

/// 第四級の見出し `Ajmalanium, 17,21-dihydroxy-4-propyl-` → `Ajmalan-4-ium`、`1-demethylajmalan` →
/// メチルのない母体、`N-ethylaconitane` → 20 位
pub(super) fn alkaloid_heads(n: Normalized) -> Normalized {
    const IUM: &[(&str, &str)] = &[("ajmalanium", "ajmalan-4-ium"), ("strychnidinium", "strychnidin-19-ium"), ("berbinium", "berbin-7-ium"), ("cinchonanium", "cinchonan-1-ium"), ("aconitanium", "aconitan-20-ium"), ("aspidofractininium", "aspidofractinin-9-ium")];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (w, to) in IUM {
        for (i, _) in lo.match_indices(w) {
            if !b.get(i + w.len()).is_some_and(u8::is_ascii_alphanumeric) {
                hits.push((i, i + w.len(), to.to_string()));
            }
        }
    }
    if let (Some(i), Some(k)) = (lo.find("1-demethyl"), lo.find("ajmalan")) {
        if i == 0 || !b[i - 1].is_ascii_digit() && b[i - 1] != b',' {
            let mut e = i + 10;
            e += usize::from(b.get(e) == Some(&b'-'));
            hits.push((i, e, String::new()));
            hits.push((k, k, "demethyl".into()));
        }
    }
    if let Some(k) = lo.find("aconitan") {
        for w in ["n-methyl", "n-ethyl"] {
            for (i, _) in lo[..k].match_indices(w) {
                if i == 0 || b[i - 1] == b'-' {
                    hits.push((i, i + 1, "20".into()));
                }
            }
        }
    }
    // `eburnamenin-14(15H)-one`: 付加水素の代わりにジヒドロ
    if let Some(k) = lo.find("eburnamenin-14(15h)-one") {
        let pre = if k > 0 && !matches!(b[k - 1], b'-' | b' ' | b'(') { "-14,15-dihydro" } else { "14,15-dihydro" };
        hits.push((k, k, pre.into()));
        hits.push((k + 14, k + 19, String::new()));
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `(6-methyl-8alpha-ergolinyl)urea`, `6-methyl-8beta-ergoline-carboxamide`: 直前の 8 位は遊離の手・接尾語の位置
pub(super) fn ergolinyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("ergolin") {
        let r = &lo[k + 7..];
        let (cut, yl) = if r.starts_with("yl") {
            (0, true)
        } else if ["e-carbox", "ecarbox", "e-methan", "emethan", "e-aceto", "eaceto", "e-carbonitrile", "ecarbonitrile"].iter().any(|w| r.starts_with(w)) {
            (1 + usize::from(r.as_bytes()[1] == b'-'), false)
        } else {
            continue;
        };
        let h = &lo[..k];
        let Some(h) = h.strip_suffix('-') else { continue };
        let body = h.strip_suffix("alpha").or_else(|| h.strip_suffix("beta")).unwrap_or(h);
        let body = body.strip_suffix('-').unwrap_or(body);
        // 8 位だけ (ほかの番号は置換基のことがある)
        if !body.ends_with('8') || body.len() > 1 && !matches!(b[body.len() - 2], b'-' | b'(' | b'[' | b' ') {
            continue;
        }
        let s = body.len() - 1;
        let loc = lo[s..k - 1].replace('-', "");
        hits.push((s, k, String::new()));
        hits.push((k + 7, k + 7 + cut, format!("{}-{loc}-", if yl { "" } else { "e" })));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `1-alpha-H,5-alpha-H-tropan-3-alpha-ol` (橋頭の H は母体のまま)、`8-benzyl-3-beta-nortropanyl`, `tropanyl`
/// → `nortropan-3beta-yl` (トロパニルは慣用で 3 位)
pub(super) fn tropanes(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.is_ascii() || !lo.contains("tropan") {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for w in ["1-alpha-h,5-alpha-h-", "1alphah,5alphah-", "1alphah, 5alphah-", "1.alpha.h,5.alpha.h-", "1-alphah,5-alphah-"] {
        for (i, _) in lo.match_indices(w) {
            if ["tropan", "nortropan"].iter().any(|x| lo[i + w.len()..].starts_with(x)) {
                hits.push((i, i + w.len(), String::new()));
            }
        }
    }
    for (k, _) in lo.match_indices("tropanyl") {
        let s = if lo[..k].ends_with("nor") { k - 3 } else { k };
        let h = &lo[..s];
        let (g, h1) = match h.strip_suffix('-') {
            Some(h) => h.strip_suffix("alpha").map(|x| ("alpha", x)).or_else(|| h.strip_suffix("beta").map(|x| ("beta", x))).unwrap_or(("", h)),
            None => ("", h),
        };
        let h2 = h1.strip_suffix('-').filter(|_| !g.is_empty()).unwrap_or(h1);
        let lead = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if h2.ends_with('3') && lead(h2.len() - 1) && h.ends_with('-') {
            let c = h2.len() - 1;
            hits.push((c, s, String::new()));
            hits.push((k + 6, k + 6, format!("-3{g}-")));
        } else if lead(s) && !h.ends_with(|c: char| c.is_ascii_digit()) && !h1.ends_with(|c: char| c.is_ascii_digit()) && g.is_empty() {
            hits.push((k + 6, k + 6, "-3-".into()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

const NATURAL: &[&str] = &[
    "morphinan", "tropan", "nortropan", "cinchonan", "ergolin", "yohimban", "androst", "estra", "estr-", "pregn", "cholest", "cholan", "chol-", "ergost", "stigmast", "lanost", "spirost", "furost", "olean", "ursan", "urs-", "lupan", "lup-",
    "kaur", "gibban", "ajmalan", "spirosol", "solanid", "cevan", "corynan", "picras", "gibb-", "clerod", "germacr", "card-20", "bufa-20", "norpregn", "norandrost",
];

/// 立体の部分の置き場所と略記: `7,8-didehydro-4,5-epoxy-17-methyl-(5alpha,6alpha)-morphinan-3,6-diol` → 名前の頭へ、
/// `…-17-methyl-(5alpha,6alpha)-, hydriodide` → コンマを補う、`(5a,6b)-4,5-epoxy-…` → α/β
pub(super) fn natural_stereo_blocks(mut n: Normalized) -> Normalized {
    // `18-oxayohimban`: 母体の名前 (`oxayohimban`) は 18 位の O
    if let Some(i) = n.text.to_ascii_lowercase().find("18-oxayohimban") {
        n = assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 3..n.text.len())]);
    }
    // `D:A-friedooleanan-`, `A'-neogammaceran-`: 別の母体の名前
    for (w, x) in [("d:a-friedoolean", "friedel"), ("a'-neogammacer", "hop")] {
        let lo = n.text.to_ascii_lowercase();
        if let Some(i) = lo.find(w).filter(|&i| !lo[..i].ends_with(':')) {
            n = assemble(&n, &[Piece::Src(0..i), Piece::Lit(x, i), Piece::Src(i + w.len()..n.text.len())]);
        }
    }
    // `4aalpha,4bbeta-Gibbane`, `10alphaH-Ambrosa-`, `4xi,10xi-Germacran-`: 頭の立体を括弧に入れる
    {
        let t = n.text.clone();
        let lo = t.to_ascii_lowercase();
        let item = |x: &str| {
            let d = x.trim_start_matches(|c: char| c.is_ascii_digit());
            let face = ["a", "b", ""].iter().any(|p| d.strip_prefix(p).is_some_and(|g| matches!(g, "alpha" | "beta" | "xi" | "alphah" | "betah")));
            d.len() < x.len() && face
        };
        if let Some(k) = lo.find('-').filter(|&k| k > 3 && lo[..k].split(',').all(item)) {
            let r = &lo[k + 1..];
            if ["gibb", "germacr", "guai", "eudesm", "ambros", "labd", "clerod", "cass", "cadin", "eremophil"].iter().any(|w| r.starts_with(w)) {
                let l = format!("({})-", t[..k].split(',').map(|x| x.trim_end_matches('H')).collect::<Vec<_>>().join(","));
                n = assemble(&n, &[Piece::Lit(&l, 0), Piece::Src(k + 1..t.len())]);
            }
        }
    }
    for w in ["spirosol", "cevan", "corynan", "solanid", "picrasan"] {
        // `5-alpha-Spirosolan-3-beta-ol`
        if n.text.to_ascii_lowercase().contains(w) {
            let t = n.text.clone();
            let lo = t.to_ascii_lowercase();
            let mut hits = Vec::new();
            for g in ["-alpha", "-beta"] {
                for (i, _) in lo.match_indices(g) {
                    if lo[..i].ends_with(|c: char| c.is_ascii_digit()) && lo[i + g.len()..].starts_with(['-', ',', ')']) {
                        hits.push((i, i + 1, String::new()));
                    }
                }
            }
            hits.sort();
            n = replace_hits(n, &t, hits);
        }
    }
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.is_ascii() || !NATURAL.iter().any(|w| lo.contains(w)) {
        return n;
    }
    let b = lo.as_bytes();
    let greek = |x: &str| x.split(',').all(|y| y.ends_with("alpha") || y.ends_with("beta")) && x.starts_with(|c: char| c.is_ascii_digit());
    // 頭の `(5a,6b)-`
    if b[0] == b'(' {
        if let Some(c) = t.find(")-") {
            let items: Vec<&str> = t[1..c].split(',').collect();
            let ab = |x: &str| x.len() > 1 && x[..x.len() - 1].bytes().all(|c| c.is_ascii_digit()) && matches!(x.as_bytes()[x.len() - 1], b'a' | b'b');
            let rs = |x: &str| x.len() > 1 && x.as_bytes()[0].is_ascii_digit() && matches!(x.trim_start_matches(|c: char| c.is_ascii_digit()), "R" | "S" | "E" | "Z" | "alpha" | "beta");
            if items.iter().any(|x| ab(x)) && items.iter().all(|x| ab(x) || rs(x)) {
                let out: Vec<String> = items.iter().map(|x| if ab(x) { format!("{}{}", &x[..x.len() - 1], if x.ends_with('a') { "alpha" } else { "beta" }) } else { x.to_string() }).collect();
                let lit = out.join(",");
                return natural_stereo_blocks(assemble(&n, &[Piece::Src(0..1), Piece::Lit(&lit, 1), Piece::Src(c..t.len())]));
            }
        }
    }
    let mut depth = 0i32;
    let mut word = 0;
    for i in 0..b.len() {
        match b[i] {
            b'(' if depth == 0 && i > word && b[i - 1] == b'-' => {
                if let Some(c) = t[i..].find(")-").map(|c| i + c) {
                    if greek(&lo[i + 1..c]) {
                        let r = &lo[c + 2..];
                        if NATURAL.iter().any(|w| r.starts_with(w)) {
                            return assemble(&n, &[Piece::Src(0..word), Piece::Src(i..c + 2), Piece::Src(word..i), Piece::Src(c + 2..t.len())]);
                        }
                        // CAS の見出しの後 (語の中に見出しはない)
                        if (r.is_empty() || r.starts_with(',')) && lo[..word].contains(", ") && !NATURAL.iter().any(|w| lo[word..i].contains(w)) {
                            return assemble(&n, &[Piece::Src(0..i), Piece::Lit(", ", i), Piece::Src(i..t.len())]);
                        }
                    }
                }
                depth += 1;
            }
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth == 0 => word = i + 1,
            _ => {}
        }
    }
    // `6beta-[(4'-bromo)benzamido]morphinan-oxalate`: 置換基の中のプライムは母体と区別するためのもの
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (i, _) in lo.match_indices("[(") {
        let Some(c) = lo[i + 2..].find(')').map(|c| i + 2 + c) else { continue };
        if !["benzamido]", "phenylacetamido]", "phenylpropiolamido]", "cinnamoylamido]"].iter().any(|w| lo[c + 1..].starts_with(w)) {
            continue;
        }
        let x = &lo[i + 2..c];
        let d = x.trim_start_matches(|c: char| c.is_ascii_digit());
        let p = d.trim_start_matches('\'');
        if d.len() == x.len() || p.len() == d.len() || !p.starts_with('-') || p.contains('\'') {
            continue;
        }
        let s = i + 2 + (x.len() - d.len());
        hits.push((s, s + (d.len() - p.len()), String::new()));
    }
    if let Some(k) = lo.find("morphinan-oxalate") {
        hits.push((k + 9, k + 10, " ".into()));
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
