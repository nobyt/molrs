//! HW の -oline 環 (部分水素化した 5 員環の慣用的な語尾)。

use super::*;

/// ヘテロ原子のロカントの付いた `-oline` (ChemDiv 風の `2-aryl-1,3-oxazolin-5-one`, `1,3-thiazolin-2-ylidene`,
/// `N-(1,3-thiazolin-2-yl)`, `...-1,3-thiazoline`): 環の二重結合 1 つ。接尾語 (=O, =S, ylidene) の付く位置 p の
/// 隣の炭素 (なければ窒素) に付加水素を置く `p(qH)` の名前にする (`1,3-oxazol-5(4H)-one`, `1,3-thiazol-2(3H)-ylidene`)。
pub(super) fn hetero_oline(n: Normalized) -> Normalized {
    // (語幹, ヘテロ原子のロカント, 母体, 環の原子 1..5 の元素)
    const RINGS: &[(&str, &str, &str, [u8; 5])] = &[
        ("oxazolin", "1,3-", "1,3-oxazol", *b"OCNCC"),
        ("thiazolin", "1,3-", "1,3-thiazol", *b"SCNCC"),
        ("oxadiazolin", "1,3,4-", "1,3,4-oxadiazol", *b"OCNNC"),
        ("thiadiazolin", "1,3,4-", "1,3,4-thiadiazol", *b"SCNNC"),
        ("oxadiazolin", "1,2,4-", "1,2,4-oxadiazol", *b"ONCNC"),
        ("thiadiazolin", "1,2,4-", "1,2,4-thiadiazol", *b"SNCNC"),
        ("triazolin", "1,2,4-", "1,2,4-triazol", *b"NNCNC"),
        ("selenazolin", "1,3-", "1,3-selenazol", *b"[CNCC"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for &(stem, locs, base, atoms) in RINGS {
        let pat = format!("{locs}{stem}");
        let Some(i) = lo.find(&pat) else { continue };
        // ロカントの前は語の区切り (`2,4-dimethyl-1,3-thiazoline` の `-`, 括弧, 先頭)
        if i > 0 && !matches!(lo.as_bytes()[i - 1], b'-' | b'(' | b'[' | b' ') {
            continue;
        }
        let mut e = i + pat.len();
        // `1,3-thiazoline-2-thione` (語尾の e のあとに接尾語の位置): `1,3-thiazolin-2-thione` と同じ
        if lo[e..].starts_with("e-") && lo[e + 2..].starts_with(|c: char| c.is_ascii_digit()) && lo[e + 3..].starts_with('-') && ["one", "thione", "imine", "selone"].iter().any(|w| lo[e + 4..].starts_with(w)) {
            e += 1;
        }
        let rest = &lo[e..];
        // `-5-one`, `-2-thione`, `-2-ylidene`, `-2-imine`
        let pos = |r: &str| -> Option<(usize, usize)> {
            let r = r.strip_prefix('-')?;
            let d = r.as_bytes().first().filter(|c| (b'1'..=b'5').contains(c))?;
            r.as_bytes().get(1).filter(|c| **c == b'-')?;
            Some(((d - b'0') as usize, 3))
        };
        let lit;
        let end;
        if let Some((p, skip)) = pos(rest).filter(|(_, k)| ["one", "thione", "ylidene", "imine", "selone"].iter().any(|w| rest[*k..].starts_with(w))) {
            let el = |k: usize| atoms[(k + 4) % 5];
            if el(p) != b'C' {
                continue;
            }
            let (a, b) = (if p == 1 { 5 } else { p - 1 }, if p == 5 { 1 } else { p + 1 });
            let q = if el(b) == b'C' { b } else if el(a) == b'C' { a } else if el(b) == b'N' { b } else if el(a) == b'N' { a } else { continue };
            lit = format!("{base}-{p}({q}H)-");
            end = e + skip;
        } else if let Some((p, skip)) = pos(rest).filter(|(_, k)| rest[*k..].starts_with("yl") && !rest[*k..].starts_with("ylidene")) {
            // `N-(1,3-thiazolin-2-yl)` = 4,5-dihydro-1,3-thiazol-2-yl、`3-acetyl-2-(arylimino)-1,3-thiazolin-4-yl acetate` = 2,3-dihydro-...-4-yl
            if !matches!(stem, "oxazolin" | "thiazolin") {
                continue;
            }
            let pre = &lo[..i];
            let two_ene = p != 2 && (pre.contains("ylidene") || pre.contains("imino") || pre.contains("azamethylene") || pre.contains("2-oxo") || pre.contains("2-thioxo"));
            lit = format!("{}{base}-{p}-", if two_ene { "2,3-dihydro-" } else { "4,5-dihydro-" });
            end = e + skip;
        } else if rest.starts_with('e') && !rest.starts_with("es") {
            // 語末の `...-1,3-thiazoline`: 2 位に ylidene / 2-oxo などがあれば 2,3-ジヒドロ (Δ4)、なければ 4,5-ジヒドロ (Δ2)
            if !matches!(stem, "oxazolin" | "thiazolin") {
                continue;
            }
            let pre = &lo[..i];
            let two_ene = pre.contains("ylidene") || pre.contains("imino") || pre.contains("azamethylene") || pre.contains("2-oxo") || pre.contains("2-thioxo") || pre.contains("2-sulfanylidene");
            lit = format!("{}{base}e", if two_ene { "2,3-dihydro-" } else { "4,5-dihydro-" });
            end = e + 1;
        } else {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())];
        return hetero_oline(assemble(&n, &pieces));
    }
    n
}

/// 環のロカントの付いた -oline (二重結合 1 つの 5 員環) の位置の組み立て。ring は 1..5 の元素、exo は環外の二重結合の位置、
/// subst は置換された位置、attach は付く位置。戻り値は `4,5-dihydro-1H-` (指示水素が要るときだけ H)。
pub(super) fn oline_hydro(ring: &[u8; 5], exo: &[usize], subst: &[usize], attach: Option<usize>, ind_pref: Option<usize>) -> Option<String> {
    let ok = |p: usize| -> bool {
        let el = ring[p - 1];
        if exo.contains(&p) {
            return false;
        }
        let k = subst.iter().filter(|&&q| q == p).count() + usize::from(attach == Some(p));
        match el {
            b'N' => k == 0,
            b'C' => k <= 1,
            _ => false,
        }
    };
    // 二重結合の置き方のうち hydro (と指示水素) の位置がいちばん小さいもの (`2,3-dihydro-1,3,4-thiadiazole`)
    let sat: Vec<usize> = (1..=5)
        .map(|i| (i, i % 5 + 1))
        .filter(|&(a, b)| ok(a) && ok(b))
        // (N=N より C=N: `5-ethoxy-5-methyl-1,3,4-oxadiazolin-2-yl` = 4,5-dihydro)
        .min_by_key(|&(a, b)| (ring[a - 1] == b'N' && ring[b - 1] == b'N', (1..=5).filter(|&p| p != a && p != b && matches!(ring[p - 1], b'N' | b'C')).collect::<Vec<_>>()))
        .map(|(a, b)| (1..=5).filter(|&p| p != a && p != b).collect::<Vec<usize>>())?;
    // O, S を含む環は指示水素なし。窒素と炭素だけの環は 1 つが指示水素
    let chalc: Vec<usize> = sat.iter().copied().filter(|&p| !matches!(ring[p - 1], b'N' | b'C')).collect();
    let (ind, hyd): (Option<usize>, Vec<usize>) = if let [c] = chalc[..] {
        (None, sat.iter().copied().filter(|&p| p != c).collect())
    } else if chalc.is_empty() {
        let i = ind_pref.filter(|p| sat.contains(p)).or_else(|| attach.filter(|p| sat.contains(p))).unwrap_or(sat[0]);
        (Some(i), sat.iter().copied().filter(|&p| p != i).collect())
    } else {
        return None;
    };
    let mut out = format!("{},{}-dihydro-", hyd[0], hyd[1]);
    if let Some(i) = ind {
        out.push_str(&format!("{i}H-"));
    }
    Some(out)
}

/// 位置番号付きの接頭語の並び `3-phenyl-4-pyrrolyl-5-thioxo` (深さ 0) から (位置, 語) を取り出す
pub(super) fn top_prefix_entries(x: &str) -> Vec<(Vec<usize>, String)> {
    let b = x.as_bytes();
    let mut marks: Vec<(usize, usize)> = Vec::new(); // (locs start, word start)
    let mut depth = 0i32;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() && (i == 0 || b[i - 1] == b'-') => {
                let mut j = i;
                while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                    j += 1;
                }
                // (`prop-2-enyl`, `but-3-ynyl` の 2- は語の中の位置)
                let inner = ["en", "yn", "yl", "ol", "one"].iter().any(|w| x[j + 1.min(x.len() - j)..].starts_with(w));
                if j < b.len() && b[j] == b'-' && !inner {
                    marks.push((i, j + 1));
                    i = j;
                }
            }
            _ => {}
        }
        i += 1;
    }
    let mut out = Vec::new();
    for (k, &(ls, ws)) in marks.iter().enumerate() {
        let we = marks.get(k + 1).map_or(x.len(), |m| m.0);
        let locs = x[ls..ws - 1].split(',').filter_map(|l| l.parse().ok()).collect();
        out.push((locs, x[ws..we].trim_end_matches('-').to_ascii_lowercase()));
    }
    out
}

/// ChemDiv 風の `-oline`: `2-(3-phenyl-4-pyrrolyl-5-thioxo(1,2,4-triazolinyl))acetamide`
/// (= 5-thioxo-4,5-dihydro-1H-1,2,4-triazol-1-yl)、`5-acetyl-3-aryl-2-imino-1,3,4-thiadiazoline`、
/// `3-...-5-(2-furyl)-1,3,4-oxadiazoline-2-thione`: 置換基の位置から二重結合 1 つの位置を決めて hydro の名前にする。
pub(super) fn hw_oline_ring(n: Normalized) -> Normalized {
    const RINGS: &[(&str, &str, [u8; 5])] = &[
        ("1,2,4-triazolin", "1,2,4-triazol", *b"NNCNC"),
        ("1,2,3-triazolin", "1,2,3-triazol", *b"NNNCC"),
        ("1,3,4-thiadiazolin", "1,3,4-thiadiazol", *b"SCNNC"),
        ("1,3,4-oxadiazolin", "1,3,4-oxadiazol", *b"OCNNC"),
        ("1,2,4-oxadiazolin", "1,2,4-oxadiazol", *b"ONCNC"),
        ("1,2,4-thiadiazolin", "1,2,4-thiadiazol", *b"SNCNC"),
        ("1,2,3-thiadiazolin", "1,2,3-thiadiazol", *b"SNNCC"),
    ];
    const EXO: &[&str] = &["oxo", "thioxo", "imino", "ylidene", "sulfanylidene", "selenoxo", "azamethylene", "methylene"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    // 縮合の前の成分 `1,2,4-triazolino[4,3-b]...`, `1,3,4-thiadiazolino[3,2-a]...` = triazolo, thiadiazolo
    for stem in ["triazolino[", "thiadiazolino[", "oxadiazolino["] {
        if let Some(i) = lo.find(stem) {
            let k = i + stem.len() - "ino[".len();
            let pieces = [Piece::Src(0..k), Piece::Lit("o[", k), Piece::Src(i + stem.len()..t.len())];
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    // 縮合名の後ろの成分 `triazolo[3,4-b]1,3,4-thiadiazoline`, `imidazo[2,1-b]1,3,4-thiadiazolin-2-yl` = [1,3,4]thiadiazole
    for &(stem, base, _) in RINGS {
        for (i, _) in lo.match_indices(stem) {
            if i == 0 || b[i - 1] != b']' {
                continue;
            }
            let e = i + stem.len();
            let (locs, name) = base.split_at(base.find(|c: char| c.is_ascii_alphabetic()).unwrap_or(0));
            let lit = format!("[{}]{name}", locs.trim_end_matches('-'));
            let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(e..t.len())];
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    for &(stem, base, ring) in RINGS {
        for (i, _) in lo.match_indices(stem) {
            if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b' ' | b'[') {
                continue;
            }
            let e = i + stem.len();
            let rest = &lo[e..];
            // 囲む括弧の始まり (なければ語の始まり) から接頭語の並び
            let mut depth = 0i32;
            let mut rs = 0;
            for k in (0..i).rev() {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => {
                        rs = k + 1;
                        break;
                    }
                    b'(' | b'[' | b'{' => depth -= 1,
                    b' ' if depth == 0 => {
                        rs = k + 1;
                        break;
                    }
                    _ => {}
                }
            }
            // 形: (A) `LEAD(stem-yl)` の yl (位置なし), (B) 語末の `stem-e` と `stem-e-2-thione`
            let paren = i > 0 && b[i - 1] == b'(';
            let dash = i > 0 && b[i - 1] == b'-';
            // `(5-phenyl(1,3,4-thiadiazolin-2-yl))`: 位置の付いた yl
            let loc_yl = rest.strip_prefix('-').and_then(|r| {
                let d = r.bytes().take_while(|c| c.is_ascii_digit()).count();
                let w = r[d..].strip_prefix('-')?;
                (d == 1 && w.starts_with("yl") && !w.starts_with("ylidene") && (paren && w.starts_with("yl)") || dash)).then(|| r[..1].parse::<usize>().ok()).flatten()
            });
            let (lead_end, is_yl, sfx): (usize, bool, Option<(usize, usize, String)>) = if (rest.starts_with("yl)") && paren || rest.starts_with("yl") && dash) && !rest.starts_with("ylidene") || loc_yl.is_some() {
                (i - 1, true, None)
            } else if let Some(r) = rest.strip_prefix('e') {
                if r.is_empty() || r.starts_with([' ', ')', ']', ',', ';']) {
                    (i, false, None)
                } else if let Some(r2) = r.strip_prefix('-') {
                    let d = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
                    // `-3,5-dione`, `-3,5-dithione`: 2 つ目の位置も環外の二重結合
                    if r2.as_bytes().get(d) == Some(&b',') && r2.as_bytes().get(d + 1).is_some_and(|c| c.is_ascii_digit()) {
                        let w = &r2[d + 2..];
                        let Some(w) = w.strip_prefix('-') else { continue };
                        let Some(sw) = ["dithione", "dione"].iter().find(|x| w.starts_with(*x)) else { continue };
                        let (Ok(p), Ok(q)) = (r2[..d].parse::<usize>(), r2[d + 1..d + 2].parse::<usize>()) else { continue };
                        if d != 1 {
                            continue;
                        }
                        let lead = if rs < i { &t[rs..i] } else { "" };
                        let mut exo = vec![p, q];
                        let mut subst = Vec::new();
                        for (locs, w2) in top_prefix_entries(lead) {
                            if EXO.iter().any(|x| w2.ends_with(x)) {
                                exo.extend(locs);
                            } else {
                                subst.extend(locs);
                            }
                        }
                        let Some(h) = oline_hydro(&ring, &exo, &subst, None, Some(p)) else { continue };
                        let lit = format!("{h}{base}-{p},{q}-{sw}");
                        let end = e + 1 + 1 + 3 + 1 + sw.len();
                        let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())];
                        return hw_oline_ring(assemble(&n, &pieces));
                    }
                    let w = &r2[d..];
                    let Some(w) = w.strip_prefix('-') else { continue };
                    let sw = ["thione", "one", "imine", "ylidene", "selone", "ylamine", "amine", "yl"].iter().find(|x| w.starts_with(*x));
                    let (Some(sw), Ok(p)) = (sw, r2[..d].parse::<usize>()) else { continue };
                    // (`-3-ylamine` = 3-yl + amine は扱わない)
                    if *sw == "ylamine" || *sw == "amine" || *sw == "yl" {
                        continue;
                    }
                    (i, false, Some((p, e + 1 + 1 + d + 1, sw.to_string())))
                } else {
                    continue;
                }
            } else {
                continue;
            };
            let lead = if rs < lead_end { &t[rs..lead_end] } else { "" };
            let ents = top_prefix_entries(lead);
            let mut exo = Vec::new();
            let mut subst = Vec::new();
            for (locs, w) in &ents {
                if EXO.iter().any(|x| w.ends_with(x)) && !w.ends_with("methylidene") || w.ends_with("methylidene") {
                    exo.extend(locs.iter().copied());
                } else {
                    subst.extend(locs.iter().copied());
                }
            }
            if exo.iter().chain(&subst).any(|&p| p == 0 || p > 5) {
                continue;
            }
            let mut ind_pref = None;
            let tail_lit: String;
            let end: usize;
            let attach = if is_yl {
                let a = loc_yl.or_else(|| (1..=5).find(|p| !exo.contains(p) && !subst.contains(p) && ring[p - 1] != b'S' && ring[p - 1] != b'O'));
                let Some(a) = a.filter(|a| (1..=5).contains(a)) else { continue };
                tail_lit = format!("-{a}-yl");
                end = if loc_yl.is_some() { e + 5 } else { e + 2 };
                Some(a)
            } else if let Some((p, se, sw)) = &sfx {
                if !(1..=5).contains(p) {
                    continue;
                }
                if *sw != "yl" {
                    exo.push(*p);
                    ind_pref = Some(*p);
                }
                tail_lit = format!("-{p}-{sw}");
                end = se + sw.len();
                None
            } else {
                tail_lit = "e".to_string();
                end = e + 1;
                None
            };
            let Some(h) = oline_hydro(&ring, &exo, &subst, attach, ind_pref) else { continue };
            let lit = format!("{}{h}{base}{tail_lit}", if is_yl && !lead.is_empty() { "-" } else { "" });
            let pieces: Vec<Piece> = if is_yl && lead.is_empty() {
                // `2-(1,2,4-triazolinyl)acetamide`: 括弧はそのまま
                vec![Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())]
            } else if is_yl && dash {
                vec![Piece::Src(0..i - 1), Piece::Lit(&lit, i - 1), Piece::Src(end..t.len())]
            } else if is_yl {
                // `5-thioxo(1,2,4-triazolinyl))` → `5-thioxo-4,5-dihydro-1H-1,2,4-triazol-1-yl)`
                vec![Piece::Src(0..i - 1), Piece::Lit(&lit, i - 1), Piece::Src(end + 1..t.len())]
            } else {
                vec![Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())]
            };
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    n
}

pub(super) fn oline_rings(n: Normalized) -> Normalized {
    let n = hw_oline_ring(n);
    let n = bare_azoline_one(n);
    let n = hetero_oline(n);
    const TABLE: &[OlineRow] = &[
        ("pyrrolin", "pyrrol", &[(b'1', "4,5-dihydro-3H-"), (b'2', "2,3-dihydro-1H-"), (b'3', "2,5-dihydro-1H-")]),
        ("pyrazolin", "pyrazol", &[(b'1', "4,5-dihydro-3H-"), (b'2', "4,5-dihydro-1H-"), (b'3', "2,5-dihydro-1H-")]),
        ("imidazolin", "imidazol", &[(b'2', "4,5-dihydro-1H-"), (b'3', "2,5-dihydro-1H-"), (b'4', "2,3-dihydro-1H-")]),
        ("isoxazolin", "1,2-oxazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("isothiazolin", "1,2-thiazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("oxazolin", "1,3-oxazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("thiazolin", "1,3-thiazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for &(stem, base, forms) in TABLE {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            // `isoxazolin` の中の `oxazolin` は別の行で扱う
            if i >= 3 && &lo[i - 3..i] == "iso" && !stem.starts_with("iso") {
                continue;
            }
            let rest = &lo[i + stem.len()..];
            // 後ろは -e (語末), -yl, -ylidene, -one, -2-one, -2-thione, -1-yl
            let tail_ok = rest.starts_with("e") && !rest.starts_with("es") || rest.starts_with("yl") || rest.starts_with("-") || rest.starts_with("one");
            if !tail_ok {
                continue;
            }
            // 前の位置番号 `2-` (前が英数字でない)
            let (cut, prefix) = if i >= 2 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() && (i < 3 || !b[i - 3].is_ascii_alphanumeric() && b[i - 3] != b',') {
                match forms.iter().find(|f| f.0 == b[i - 2]) {
                    Some(f) => (i - 2, f.1),
                    None => continue,
                }
            } else if i == 0 || !b[i - 1].is_ascii_digit() {
                // 数字なし: 2- (pyrroline は曖昧、`isothiazolinone` は 4-isothiazolin-3-one なので扱わない)
                if stem == "pyrrolin" || rest.starts_with("one") || (i > 0 && b[i - 1].is_ascii_alphanumeric() && (!rest.starts_with('e') || !lo[..i].ends_with("yl"))) {
                    continue;
                }
                match forms.iter().find(|f| f.0 == b'2') {
                    Some(f) => (i, f.1),
                    None => continue,
                }
            } else {
                continue;
            };
            // `tetramethylimidazoline`: 前が英字ならハイフンを入れる
            let hy = if cut > 0 && b[cut - 1].is_ascii_alphabetic() { "-" } else { "" };
            // `3-(2-imidazolinyl)`, `2-oxazolinyl` (PubChem): 2-イミダゾリンの 2 位の基 (imidazolin-2-yl)
            let two_yl = cut + 2 == i && b[i - 2] == b'2' && rest.starts_with("yl") && !rest.starts_with("ylidene") && matches!(stem, "imidazolin" | "oxazolin" | "thiazolin");
            let lit = if two_yl { format!("{hy}{prefix}{base}-2-") } else { format!("{hy}{prefix}{base}") };
            let pieces = [Piece::Src(0..cut), Piece::Lit(&lit, cut), Piece::Src(i + stem.len()..t.len())];
            return oline_rings(assemble(&n, &pieces));
        }
    }
    n
}

/// ヘテロ原子のロカントのない `3-methylthiazoline-2-thione`, `delta(4)-thiazoline-2-thione`, `oxazoline-2-one`:
/// 1,3- のもの (`hetero_oline` が `1,3-thiazol-2(3H)-thione` にする)
pub(super) fn bare_azoline_one(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for stem in ["thiazolin", "oxazolin", "selenazolin"] {
        for (k, _) in lo.match_indices(stem) {
            let e = k + stem.len();
            let r = &lo[e..];
            let Some(r) = r.strip_prefix("e-").or_else(|| r.strip_prefix('-')) else { continue };
            if !(r.starts_with('2') && r[1..].starts_with('-') && ["one", "thione", "imine", "selone"].iter().any(|w| r[2..].starts_with(w))) {
                continue;
            }
            // 直前: 語の区切り, 置換基の語尾 (`3-methylthiazoline`), `delta(4)-`/`delta4-`/`4-`。`1,3-`, `benzo`, `iso` は除く
            let pre = &lo[..k];
            if pre.ends_with("benzo") || pre.ends_with("benz") || pre.ends_with("iso") || pre.ends_with(",3-") || pre.ends_with(",4-") {
                continue;
            }
            let mut st = k;
            for d in ["delta(4)-", "delta4-", "delta-4-", "4-"] {
                if pre.ends_with(d) && (k == d.len() || matches!(b[k - d.len() - 1], b'-' | b'(' | b'[' | b' ' | b'l' | b'y' | b')')) {
                    st = k - d.len();
                    break;
                }
            }
            if st == k && k > 0 && (b[k - 1].is_ascii_digit() || k > 1 && b[k - 1] == b'-' && b[k - 2].is_ascii_digit()) {
                continue;
            }
            let lead = if st > 0 && b[st - 1] != b'-' && !matches!(b[st - 1], b'(' | b'[' | b' ') { "-" } else { "" };
            hits.push((st, k, format!("{lead}1,3-")));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
