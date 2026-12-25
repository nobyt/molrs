//! 環の名前: 縮合・スピロ・von Baeyer の記述子、環集合、部分飽和、不飽和の母体。

use super::Normalized;
use super::rewrite::{Piece, assemble, matching_close, replace_hits};

/// (`-oline` の語幹, 母体, [(書かれた数字, その形の接頭語)])
type OlineRow = (&'static str, &'static str, &'static [(u8, &'static str)]);

/// ヘテロ原子のロカントの付いた `-oline` (ChemDiv 風の `2-aryl-1,3-oxazolin-5-one`, `1,3-thiazolin-2-ylidene`,
/// `N-(1,3-thiazolin-2-yl)`, `...-1,3-thiazoline`): 環の二重結合 1 つ。接尾語 (=O, =S, ylidene) の付く位置 p の
/// 隣の炭素 (なければ窒素) に付加水素を置く `p(qH)` の名前にする (`1,3-oxazol-5(4H)-one`, `1,3-thiazol-2(3H)-ylidene`)。
fn hetero_oline(n: Normalized) -> Normalized {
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
        let e = i + pat.len();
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
        return hetero_oline(n.replaced(i..end, &lit));
    }
    n
}

/// 旧名の部分飽和の 5 員環 `2-pyrazoline`, `3-pyrrolin-2-one`, `2-imidazolin-2-yl`, `(2-pyrazolinyl)`:
/// 位置の数字は残る二重結合。hydro と指示水素の名前にする (`2-pyrazolin` = `4,5-dihydro-1H-pyrazol`)。
/// 数字のない `imidazoline`, `oxazoline`, `thiazoline`, `pyrazoline` は 2- のもの
pub(super) fn oline_rings(n: Normalized) -> Normalized {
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
            return oline_rings(n.replaced(cut..i + stem.len(), &lit));
        }
    }
    n
}

/// 語末の `ethylene` を置換基のついた母体として読む: `1,2-dichloroethylene`, `tetrafluoroethylene`,
/// `1,1-diphenylethylene` = ethene (`polyethylene`, `vinylethylene` は扱わない)
pub(super) fn ethylene_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("ethylene") {
        let i = from + off;
        from = i + 1;
        let end = i + "ethylene".len();
        if end < b.len() && !matches!(b[end], b' ' | b',' | b';') {
            continue;
        }
        // 戻した CAS `1,1-diphenyl-2-(4-fluorophenyl)Ethylene`: 括弧の置換基の直後
        let paren = i > 0 && b[i - 1] == b')' && b[lo[..i].rfind(' ').map_or(0, |k| k + 1)].is_ascii_digit() && b[i].is_ascii_uppercase();
        if paren {
            return ethylene_parent(n.replaced(i..end, "ethene"));
        }
        if i == 0 || !b[i - 1].is_ascii_alphabetic() {
            continue;
        }
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let head = &lo[ws..i];
        if ["poly", "vinyl", "di", "tri", "tetra", "m", "cyclo"].contains(&head) || !(head.ends_with('o') || head.ends_with("yl")) {
            continue;
        }
        return ethylene_parent(n.replaced(i..end, "ethene"));
    }
    n
}

/// 化合物カタログ式の `5-methyl(2-furyl)`, `1-benzyl(4-piperidyl)`, `5-(2,5-dichlorophenyl)(2-furyl)`,
/// `1-phenyl(1,2,3,4-tetraazol-5-ylthio)`: 括弧の環の基は、その前に書いた (ロカント付きの) 接頭語を受ける。
/// 括弧を外して `5-methyl-2-furyl` にする。前の接頭語にロカントがなく (`dimethyl(2-pyridyl)silane`)、
/// あるいは括弧の後に文字が続く (`bis(4-chlorophenyl)(2-pyridyl)methanol`) ときは兄弟の並びなので触らない。
pub(super) fn vendor_ring_brackets(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &[
        "fur", "thien", "thiophen", "pyrid", "piperid", "piperazin", "pyrrol", "pyrazol", "imidazol", "thiazol", "oxazol", "isoxazol",
        "isothiazol", "triazol", "tetrazol", "tetraazol", "pyrimid", "pyrazin", "pyridazin", "quinol", "isoquinol", "indol", "naphth",
        "morpholin", "benzimidazol", "benzothiazol", "benzoxazol", "benzofur", "benzothien", "thiadiazol", "oxadiazol", "pyran",
        "azepan", "azetidin", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl", "1,3-dithiol", "dithiol",
        "thiolan", "oxolan", "dioxolan", "pyrrolidin",
    ];
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for i in 1..b.len() {
        // `5-[(2-chlorophenyl)methyl](1,3-thiazol-2-yl)`: 前が角括弧でも
        if b[i] != b'(' || !(b[i - 1].is_ascii_lowercase() || matches!(b[i - 1], b')' | b']' | b'}')) {
            continue;
        }
        // `bis(5-phenyl-1H-1,2,4-triazol-3-yl)`: 倍数の括弧
        let lo_before = t[..i].to_ascii_lowercase();
        if ["bis", "kis", "tris", "di", "tri"].iter().any(|m| lo_before.ends_with(m)) {
            continue;
        }
        let Some(j) = (i + 1..b.len()).find(|&k| matches!(b[k], b'(' | b')' | b'[' | b']' | b'{' | b'}' | b' ')) else { continue };
        if b[j] != b')' || b.get(j + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let content = t[i + 1..j].to_ascii_lowercase();
        if !content.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let Some(dash) = content.find('-') else { continue };
        let name = content[dash + 1..].trim_start_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '-');
        let ylish = ["yl", "ylthio", "yloxy", "ylsulfanyl", "ylsulfonyl", "ylcarbonyl", "ylmethyl", "ylamino"].iter().any(|e| content.ends_with(e));
        if !ylish || !RINGS.iter().any(|r| name.starts_with(r)) {
            continue;
        }
        // 前の接頭語の並びの頭 (同じ括弧の深さで直前の開き括弧・空白・語頭) がロカントで始まること
        let mut depth = 0i32;
        let mut k = i;
        while k > 0 {
            match b[k - 1] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => break,
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 => break,
                _ => {}
            }
            k -= 1;
        }
        if !b[k].is_ascii_digit() || k + 1 >= i {
            continue;
        }
        pieces.push(Piece::Src(last..i));
        pieces.push(Piece::Lit("-", i));
        pieces.push(Piece::Src(i + 1..j));
        last = j + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `3-4-biphenylylbutan-2-ol` (`3-p-biphenylyl` から) → `3-(4-biphenylyl)butan-2-ol`
pub(super) fn locant_then_biphenylyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for (i, _) in t.match_indices("-biphenylyl") {
        if i < 3 || !matches!(b[i - 1], b'2' | b'3' | b'4') || b[i - 2] != b'-' || !b[i - 3].is_ascii_digit() {
            continue;
        }
        let s0 = i - 1;
        let e = i + "-biphenylyl".len();
        let pieces = [Piece::Src(0..s0), Piece::Lit("(", s0), Piece::Src(s0..e), Piece::Lit(")", e), Piece::Src(e..t.len())];
        return locant_then_biphenylyl(assemble(&n, &pieces));
    }
    n
}

/// von Baeyer / スピロ記述子のまわりの空白・ハイフンと区切りのコンマ:
/// `bicyclo [3.1.0] hexane`, `bicyclo-[4,2,0]octane`, `spiro [4.5]decane` → `bicyclo[3.1.0]hexane`。
/// コンマを点にするのは数字 3 つ (bicyclo) か 2 つ (spiro) のときだけ (上付きのコンマと区別)。
pub(super) fn vb_descriptor_spacing(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut cands: Vec<usize> = Vec::new();
    for kw in ["cyclo", "spiro"] {
        let mut s = 0;
        while let Some(k) = lo[s..].find(kw) {
            cands.push(s + k + kw.len());
            s += k + kw.len();
        }
    }
    cands.sort_unstable();
    for e in cands {
        let mut o = e;
        if matches!(b.get(o), Some(b' ' | b'-')) {
            o += 1;
        }
        let paren = b.get(o) == Some(&b'(');
        if b.get(o) != Some(&b'[') && !paren {
            continue;
        }
        let Some(c) = t[o..].find(if paren { ')' } else { ']' }).map(|x| x + o) else { continue };
        let inner = &t[o + 1..c];
        if inner.is_empty() || !inner.bytes().all(|x| x.is_ascii_digit() || x == b'.' || x == b',') {
            continue;
        }
        // CAS の丸括弧 `spiro(3.4)octane` は点で区切った数字のときだけ
        if paren && (!inner.contains('.') || !b.get(c + 1).is_some_and(|x| x.is_ascii_lowercase())) {
            continue;
        }
        let parts: Vec<&str> = inner.split(',').collect();
        let comma_dots = !inner.contains('.') && (parts.len() == 3 || (parts.len() == 2 && lo[..e].ends_with("spiro")));
        let space_after = b.get(c + 1) == Some(&b' ') && b.get(c + 2).is_some_and(|x| x.is_ascii_lowercase());
        if o == e && !comma_dots && !space_after && !paren {
            continue;
        }
        let new_inner = if comma_dots { inner.replace(',', ".") } else { inner.to_string() };
        let lit = format!("[{new_inner}]");
        let rest = if space_after { c + 2 } else { c + 1 };
        let pieces = vec![Piece::Src(0..e), Piece::Lit(&lit, o), Piece::Src(rest..t.len())];
        return vb_descriptor_spacing(assemble(&n, &pieces));
    }
    n
}

/// 上付きのない古い von Baeyer・スピロの書き方: `tricyclo[6.2.1.0,2,6]`, `tricyclo[4.4.0.0(4,9)]` →
/// `0^2,6`。`dispiro[2.1.2.4]` (1979 SP-2: 末端環・中の環の片側・末端環・もう片側) →
/// `dispiro[2.1.2^5.4^3]`。
pub(super) fn vb_old_superscripts(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for kw in ["cyclo[", "spiro["] {
        let mut s = 0;
        while let Some(k) = lo[s..].find(kw) {
            let o = s + k + kw.len() - 1;
            s = o + 1;
            let Some(c) = t[o..].find(']').map(|x| x + o) else { continue };
            let inner = &t[o + 1..c];
            if inner.is_empty() || !inner.bytes().all(|x| x.is_ascii_digit() || matches!(x, b'.' | b',' | b'(' | b')')) {
                continue;
            }
            let parts: Vec<&str> = inner.split('.').collect();
            let num = |x: &str| -> Option<u32> { (!x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())).then(|| x.parse().ok()).flatten() };
            let new_inner = if kw == "spiro[" {
                if !lo[..o].ends_with("dispiro") || parts.len() != 4 {
                    continue;
                }
                let Some(v) = parts.iter().map(|p| num(p)).collect::<Option<Vec<u32>>>() else { continue };
                // PubChem の上付きを詰めた形 `dispiro[4.2.48.25]` (= 4.2.4^8.2^5) はそのまま
                let compact = |p: &str, sup: u32| p.len() > sup.to_string().len() && p.ends_with(&sup.to_string());
                if compact(parts[2], v[0] + v[1] + 2) && compact(parts[3], v[0] + 1) {
                    continue;
                }
                format!("{}.{}.{}^{}.{}^{}", v[0], v[1], v[2], v[0] + v[1] + 2, v[3], v[0] + 1)
            } else {
                if parts.len() < 4 {
                    continue;
                }
                let mut changed = false;
                let mut out: Vec<String> = parts[..3].iter().map(|x| x.to_string()).collect();
                for p in &parts[3..] {
                    let q: Vec<&str> = p.split(',').collect();
                    if q.len() == 3 && q.iter().all(|x| num(x).is_some()) {
                        out.push(format!("{}^{},{}", q[0], q[1], q[2]));
                        changed = true;
                    } else if let Some((a, rest)) = p.split_once('(') {
                        let Some(inside) = rest.strip_suffix(')') else { break };
                        let r: Vec<&str> = inside.split(',').collect();
                        if num(a).is_none() || r.len() != 2 || r.iter().any(|x| num(x).is_none()) {
                            break;
                        }
                        out.push(format!("{a}^{},{}", r[0], r[1]));
                        changed = true;
                    } else {
                        out.push(p.to_string());
                    }
                }
                if !changed || out.len() != parts.len() {
                    continue;
                }
                out.join(".")
            };
            let lit = format!("[{new_inner}]");
            return vb_old_superscripts(n.replaced(o..c + 1, &lit));
        }
    }
    n
}

/// 縮合名の角括弧のまわりの余分なハイフン: `[1,2,4]-triazolo-[3,4-b][1,3,4]-thiadiazole`
/// → `[1,2,4]triazolo[3,4-b][1,3,4]thiadiazole`。`]-` は中身が数字とコンマだけで後ろが英小文字、
/// `o-[` は中身が縮合記述子 (`3,4-b`, `b`) のとき。
pub(super) fn fusion_bracket_hyphens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(1) {
        if b[i] != b'-' {
            continue;
        }
        if b[i - 1] == b']' && b[i + 1].is_ascii_lowercase() {
            let Some(o) = t[..i - 1].rfind('[') else { continue };
            let inner = &t[o + 1..i - 1];
            if !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',') && inner.contains(',') {
                return fusion_bracket_hyphens(n.removed(i..i + 1));
            }
        }
        if b[i - 1] == b'o' && b[i + 1] == b'[' {
            let Some(c) = t[i + 1..].find(']').map(|x| x + i + 1) else { continue };
            let inner = &t[i + 2..c];
            let letters = inner.rsplit('-').next().unwrap_or("");
            let desc = !letters.is_empty() && letters.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_lowercase());
            if desc && inner.bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || matches!(c, b',' | b'-' | b'\'' | b':')) {
                return fusion_bracket_hyphens(n.removed(i..i + 1));
            }
        }
    }
    n
}

/// `9,9'-spirobi[fluorene]` → `spiro[fluorene-9,9'-fluorene]`。
pub(super) fn spirobi(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("spirobi[") else { return n };
    let b = t.as_bytes();
    let mut depth = 0;
    let mut j = None;
    for (k, &c) in b.iter().enumerate().skip(i + 7) {
        match c {
            b'[' => depth += 1,
            b']' => {
                depth -= 1;
                if depth == 0 {
                    j = Some(k);
                    break;
                }
            }
            _ => {}
        }
    }
    let Some(j) = j else { return n };
    // 前のロカント `9,9'-`
    if i < 2 || b[i - 1] != b'-' {
        return n;
    }
    let mut k = i - 1;
    while k > 0 && (b[k - 1].is_ascii_alphanumeric() || matches!(b[k - 1], b',' | b'\'')) {
        k -= 1;
    }
    let locs = &t[k..i - 1];
    if !locs.contains(',') || !locs.contains('\'') || !locs.as_bytes()[0].is_ascii_digit() {
        return n;
    }
    let x = &t[i + 8..j];
    let lit = format!("spiro[{x}-{locs}-{x}]");
    n.replaced(k..j + 1, &lit)
}

/// `[2,3']bipyridinyl` (ロカントだけを括弧に入れた環集合) → `2,3'-bipyridinyl`。
pub(super) fn bracket_assembly_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'[' || b[i] == b'(' || b[i] == b'{' {
            let close = match b[i] {
                b'[' => ']',
                b'{' => '}',
                _ => ')',
            };
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',' || b[j] == b'\'') {
                j += 1;
            }
            // `[2,2'-bipyridine]-4,4'-diol`, `[1,4'-bipiperidine]-1'-yl`, `(1,1'-Biphenyl)-4-yl`: 環集合の名前を囲む括弧を外す
            if j > i + 1 && j + 3 < b.len() && b[j] == b'-' && t[i + 1..j].contains(',') && (lc[j + 1..].starts_with("bi") || lc[j + 1..].starts_with("ter")) {
                if let Some(k) = t[j..].find(close).map(|k| j + k) {
                    let inner = &t[j + 1..k];
                    let after = t[k + 1..].chars().next();
                    // `(1,4'-bipiperidin-1'-yl)` は置換基の括弧なので外さない
                    let plain = close != ')' || !inner.contains('-');
                    // `[1,1'-Biphenyl]2-yl`: 閉じ括弧の直後のロカントの前にハイフンを入れる
                    let digit_after = close != ')' && after.is_some_and(|c| c.is_ascii_digit());
                    if plain && !inner.contains(['[', '(', ' ']) && (matches!(after, None | Some('-' | ' ' | ',' | ')')) || digit_after) {
                        pieces.push(Piece::Src(last..i));
                        // `dimethoxy[1,1'-biphenyl]` → dimethoxy-1,1'-biphenyl
                        // (倍数 `Di[1,1'-biphenyl]-2-yl` の後には入れない)
                        let word = lc[..i].rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
                        let mult = ["di", "tri", "tetra", "bis", "tris", "tetrakis"].contains(&word);
                        if i > 0 && b[i - 1].is_ascii_alphabetic() && !mult {
                            pieces.push(Piece::Lit("-", i));
                        }
                        pieces.push(Piece::Src(i + 1..k));
                        if digit_after {
                            pieces.push(Piece::Lit("-", k));
                        }
                        last = k + 1;
                        i = k + 1;
                        continue;
                    }
                }
            }
            // `[2,3']bipyridinyl`, `(1,1')binaphthalenyl`
            if j > i + 1 && j + 2 < b.len() && b[j] == close as u8 && &lc[j + 1..j + 3] == "bi" && t[i + 1..j].contains(',') {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Src(i + 1..j));
                pieces.push(Piece::Lit("-", j));
                last = j + 1;
                i = j + 1;
                continue;
            }
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `2,2'-bithiophene-5,5'-diyldimethanol`: 乗法命名の結合子になる環集合を括弧で囲む
/// (`[2,2'-bithiophene]-5,5'-diyl`)。
pub(super) fn bracket_assembly_diyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (k, _) in lo.match_indices("'-bi") {
        // 前のロカント `2,2` の始まり
        let mut s = k;
        while s > 0 && (b[s - 1].is_ascii_digit() || b[s - 1] == b',' || b[s - 1] == b'\'') {
            s -= 1;
        }
        if s == k || s < last || !(s == 0 || matches!(b[s - 1], b'(' | b'[' | b' ')) || !lo[s..k].contains(',') {
            continue;
        }
        // 環集合の名前の終わり (`-` + ロカント + `-diyl`/`-triyl`)
        let name_start = k + 2;
        let Some(dash) = lo[name_start..].find('-').map(|d| d + name_start) else { continue };
        let mut q = dash + 1;
        while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',' || b[q] == b'\'') {
            q += 1;
        }
        if q == dash + 1 || !(lo[q..].starts_with("-diyl") || lo[q..].starts_with("-triyl") || lo[q..].starts_with("-tetrayl")) {
            continue;
        }
        if lo[name_start..dash].contains(['(', '[', ' ']) {
            continue;
        }
        // biphenyl は保持名の環: `1,1'-biphenyl-4,4'-diylbis(oxy)` → biphenyl-4,4'-diylbis(oxy)
        if &lo[name_start..dash] == "biphenyl" {
            if &lo[s..k] == "1,1" {
                pieces.push(Piece::Src(last..s));
                last = name_start;
            }
            continue;
        }
        pieces.push(Piece::Src(last..s));
        pieces.push(Piece::Lit("[", s));
        pieces.push(Piece::Src(s..dash));
        pieces.push(Piece::Lit("]", dash));
        last = dash;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 環集合の `2,2'-bi(1,3,4-thiadiazole)`, `4,4'-bi[1,3-dioxolan]-5-yl`, `1,1'-bi(cyclohexane)`: 括弧を外して `bi-` にする。
pub(super) fn bi_brackets(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for i in 0..b.len().saturating_sub(4) {
        if !(lo[i..].starts_with("bi(") || lo[i..].starts_with("bi[")) || i < 2 || !(b[i - 1] == b'-' && (b[i - 2].is_ascii_digit() || b[i - 2] == b'\'')) {
            continue;
        }
        let Some(c) = matching_close(&lo[i + 2..]).map(|c| i + 2 + c) else { continue };
        let inner = &lo[i + 3..c];
        if inner.contains(['(', '[', ' ']) || !inner.ends_with(|ch: char| ch.is_ascii_alphabetic()) {
            continue;
        }
        if !matches!(b.get(c + 1), None | Some(b'-' | b' ' | b')' | b']' | b',')) {
            continue;
        }
        let lit = if inner.as_bytes()[0].is_ascii_digit() { "-" } else { "" };
        let pieces = [Piece::Src(0..i + 2), Piece::Lit(lit, i + 2), Piece::Src(i + 3..c), Piece::Src(c + 1..t.len())];
        return bi_brackets(assemble(&n, &pieces));
    }
    n
}

/// CAS の `2,5'-bi-1H-benzimidazole` → `1H,1'H-2,5'-bibenzimidazole` (環集合の指示水素は前に)。
pub(super) fn bi_indicated_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    // `3,3'-bi(1H-1,2,4-triazole)`, `3,3'-bi(1H-pyrazole)` も (括弧は外す)
    // `5,5'-Bi-1H-pyrazole`, `5,5'-bi[1H-pyrazole]` も
    let lc = t.to_ascii_lowercase();
    let next_bi = |from: usize| -> Option<usize> { ["-bi-", "-bi(", "-bi["].iter().filter_map(|pat| lc[from..].find(pat).map(|x| x + from)).min() };
    while let Some(i) = next_bi(from) {
        from = i + 1;
        let paren = matches!(b[i + 3], b'(' | b'[');
        let j = i + 4;
        let mut d = j;
        while d < b.len() && b[d].is_ascii_digit() {
            d += 1;
        }
        // `2,2'-Bi-pyridine`: ハイフンだけ外す
        if d == j && !paren && b.get(j).is_some_and(|c| c.is_ascii_lowercase()) && t[..i].ends_with(|c: char| c.is_ascii_digit() || c == '\'') {
            return bi_indicated_h(n.removed(i + 3..j));
        }
        // `1H-1,2,4-triazole`: 指示水素の後に元素のロカント
        let mut e = d + 2;
        while e < b.len() && (b[e].is_ascii_digit() || b[e] == b',') {
            e += 1;
        }
        let loc_ring = e > d + 2 && b.get(e) == Some(&b'-') && b.get(e + 1).is_some_and(|c| c.is_ascii_lowercase());
        if d == j || !t[d..].starts_with("H-") || !(b.get(d + 2).is_some_and(|c| c.is_ascii_lowercase()) || loc_ring) {
            continue;
        }
        let close = if paren {
            let Some(c) = (d + 2..b.len()).find(|&x| matches!(b[x], b'(' | b')' | b'[' | b']' | b' ')) else { continue };
            let want = if b[i + 3] == b'[' { b']' } else { b')' };
            if b[c] != want || b.get(c + 1).is_some_and(|x| x.is_ascii_alphabetic()) {
                continue;
            }
            Some(c)
        } else {
            None
        };
        let mut k = i;
        while k > 0 && (b[k - 1].is_ascii_digit() || b[k - 1] == b',' || b[k - 1] == b'\'') {
            k -= 1;
        }
        if k == i || !t[k..i].contains('\'') {
            continue;
        }
        let h = &t[j..d];
        // `[2,2'-bi-1H-indene]-1,1'-dione`, `1-phenyl[3,4'-bi-1H-pyrazol]-5-amine`: 母体の括弧の外に出す
        let k = if k > 0 && b[k - 1] == b'[' { k - 1 } else { k };
        let glue = if k > 0 && b[k] == b'[' && (b[k - 1].is_ascii_alphabetic() || b[k - 1] == b')') { "-" } else { "" };
        let lit = format!("{glue}{h}H,{h}'H-");
        let mut pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(k..i + 3)];
        if loc_ring {
            pieces.push(Piece::Lit("-", i + 3));
        }
        match close {
            Some(c) => {
                pieces.push(Piece::Src(d + 2..c));
                pieces.push(Piece::Src(c + 1..b.len()));
            }
            None => pieces.push(Piece::Src(d + 2..b.len())),
        }
        return bi_indicated_h(assemble(&n, &pieces));
    }
    n
}

/// 位置のない環集合 `2-iodobithiophene`, `bithiophene` → `2,2'-bithiophene` (OPSIN と同じ)。
pub(super) fn unlocanted_bi(n: Normalized) -> Normalized {
    const BI: [&str; 3] = ["bithiophene", "biselenophene", "bifuran"];
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for w in BI {
        for (i, _) in lc.match_indices(w) {
            let prev = lc[..i].chars().last();
            if prev.is_none_or(|c| c.is_ascii_alphabetic() || c == ' ' || c == '(' || c == '[') {
                pieces.push((i, w));
            }
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = vec![];
    for (i, _) in &pieces {
        out.push(Piece::Src(last..*i));
        out.push(Piece::Lit("2,2'-", *i));
        last = *i;
    }
    out.push(Piece::Src(last..t.len()));
    assemble(&n, &out)
}

/// 置換基の付いた phenylene `(2-methyl-1,4-phenylene)bis(...)`, `2,3,5,6-tetramethyl-1,4-phenylenediboronic acid`:
/// `benzene-1,4-diyl` にする (phenylene は置換基を持たない二価の基としてしか読まないので)。
/// 括弧に入っていなければ括弧で囲む。
pub(super) fn substituted_phenylene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("phenylene") {
        let k = from + off;
        from = k + "phenylene".len();
        if lo[from..].starts_with("di") && lo[from..].starts_with("diyl") {
            continue;
        }
        // 直前の `1,4-`
        if k < 5 || b[k - 1] != b'-' {
            continue;
        }
        let ls = t[..k - 1].rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |x| x + 1);
        let locs = &t[ls..k - 1];
        if locs.split(',').count() != 2 || locs.split(',').any(|x| x.is_empty()) || ls < 2 || b[ls - 1] != b'-' {
            continue;
        }
        // 直前は置換基の接頭語 (`2-methyl-`, `2,5-dichloro-`, `tetramethyl-`)。`imino-p-phenyleneimino`,
        // `tetramethylenedi-p-phenylene` のような連結の語は除く
        const SUBS: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "chloro", "bromo", "fluoro", "iodo", "nitro", "methoxy", "ethoxy", "hydroxy", "cyano", "phenyl", "isopropyl", "tert-butyl"];
        let w0 = lo[..ls - 1].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |x| x + 1);
        let chunk = &lo[w0..ls - 1];
        let chunk = ["di", "tri", "tetra", "bis"].iter().find_map(|m| chunk.strip_prefix(m)).unwrap_or(chunk);
        if !SUBS.contains(&chunk) {
            continue;
        }
        // 置換基の始まり: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut st = 0;
        for x in (0..ls).rev() {
            match b[x] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    st = x + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b',' if depth == 0 && b[x] == b' ' => {
                    st = x + 1;
                    break;
                }
                _ => {}
            }
        }
        let e = from;
        let closed = st > 0 && matches!(b[st - 1], b'(' | b'[' | b'{') && matches!(b.get(e), Some(b')' | b']' | b'}'));
        let follows_word = b.get(e).is_some_and(|c| c.is_ascii_alphabetic());
        let body = format!("{}benzene-{locs}-diyl", &t[st..ls - 1]);
        let lit = if !closed && follows_word { format!("({body})") } else { body };
        return substituted_phenylene(n.replaced(st..e, &lit));
    }
    n
}

/// 環の名前の前の角括弧のロカント `[1,3]thiazolidine`, `[2]benzopyran` (縮合名の成分の書き方)
/// を `1,3-thiazolidine` にする。縮合の接頭語の後 (`benzo[1,3]dioxole`) と環集合 (`[2,3']bi...`) はそのまま。
pub(super) fn bracketed_ring_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if b[i] != b'[' || !(i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j == i + 1 || b.get(j) != Some(&b']') || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            continue;
        }
        if t[j + 1..].starts_with("bi") || t[j + 1..].starts_with("ter") {
            continue;
        }
        // 縮合の接頭語 `[1,2,4]triazolo[4,3-a]`: 語の後に縮合記述子が続く
        let w = t[j + 1..].find(|c: char| !c.is_ascii_lowercase()).map_or(b.len(), |k| j + 1 + k);
        if matches!(b.get(w), Some(b'[' | b'(')) || t[j + 1..w].ends_with('o') && w < b.len() && b[w] != b']' && b[w] != b'-' {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Src(i + 1..j), Piece::Lit("-", j), Piece::Src(j + 1..b.len())];
        return bracketed_ring_locants(assemble(&n, &pieces));
    }
    n
}

/// 縮合名の `benzo[c]-2,6-naphthyridin`, `pyrido[2,3-d]-1,3-oxazine`: 縮合記述子の後のロカントを角括弧にする。
/// `3(2H) pyridazinone`: 付加水素の後の空白をハイフンに。
pub(super) fn fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(5) {
        if b[i] == b'-' && b[i - 1] == b']' && b[i + 1].is_ascii_digit() {
            // 前の [..] は縮合記述子 (英字を含む)
            let Some(o) = t[..i - 1].rfind('[') else { continue };
            // `[c]`, `[2,3-d]`: 数字・記号と 1 文字ずつの英字だけ
            let d = &b[o + 1..i - 1];
            let desc = d.iter().any(|c| c.is_ascii_lowercase())
                && d.iter().all(|&c| c.is_ascii_digit() || b",'-:".contains(&c) || c.is_ascii_lowercase())
                && d.windows(2).all(|w| !(w[0].is_ascii_lowercase() && w[1].is_ascii_lowercase()));
            if !desc {
                continue;
            }
            let mut q = i + 1;
            while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',') {
                q += 1;
            }
            if q - (i + 1) < 3 || b.get(q) != Some(&b'-') || !b.get(q + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                continue;
            }
            let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..q), Piece::Lit("]", q), Piece::Src(q + 1..t.len())];
            return fusion_hetero_locants(assemble(&n, &pieces));
        }
        if b[i] == b')' && b[i - 1] == b'H' && b.get(i + 1) == Some(&b' ') && b.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()) {
            // `3(2H) pyridazinone` (直前が `数字(` で始まる付加水素)
            let Some(o) = t[..i].rfind('(') else { continue };
            if o == 0 || !b[o - 1].is_ascii_digit() || !t[o + 1..i - 1].bytes().all(|c| c.is_ascii_alphanumeric() || c == b',') {
                continue;
            }
            let lc = t[i + 2..].to_ascii_lowercase();
            if !(lc.contains("one") || lc.contains("ine") || lc.contains("ol")) || lc.starts_with("hydrochloride") || lc.starts_with("dihydro") {
                continue;
            }
            return fusion_hetero_locants(n.replaced(i + 1..i + 2, "-"));
        }
    }
    n
}

/// `benzo[e]1,4-thiazin-4-yl`, `chromeno[6,7-e]1,3-oxazin-8-one`: 縮合記述子の直後の複素環のロカントを括弧に
/// (`benzo[e][1,4]thiazin`)
pub(super) fn bare_fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    for i in 1..b.len() {
        if b[i - 1] != b']' || !b[i].is_ascii_digit() {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (文字で終わる: `[e]`, `[6,7-e]`, `[b]`) で、その前が `o`
        let Some(open) = t[..i - 1].rfind('[') else { continue };
        let desc = &t[open + 1..i - 1];
        if !desc.ends_with(|c: char| c.is_ascii_lowercase()) || desc.contains(['[', ']']) || !t[..open].ends_with('o') {
            continue;
        }
        let mut j = i;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j >= b.len() || b[j] != b'-' || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) || !t[i..j].contains(',') {
            continue;
        }
        hits.push((i, j + 1, format!("[{}]", &t[i..j])));
    }
    replace_hits(n, hits)
}

/// `dibenzo[a,d]cycloheptene` (1993 以前の縮合の母体) = dibenzo[a,d][7]annulene。
/// 角括弧が縮合記述子 (前が縮合の接頭語 `...o`、中が `a,d` や `1,2-b`) のときだけ
pub(super) fn fused_cycloalkene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for (k, m) in [("cyclohepten", "[7]annulen"), ("cycloocten", "[8]annulen")] {
        let mut from = 0;
        while let Some(p) = lo[from..].find(&format!("]{k}")).map(|x| x + from) {
            from = p + 1;
            let Some(open) = lo[..p].rfind('[') else { continue };
            let inner = &lo[open + 1..p];
            let desc = !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() && inner.len() <= 9 || b",'-".contains(&c)) && inner.split(',').all(|x| x.len() <= 5);
            if desc && open > 0 && lo.as_bytes()[open - 1] == b'o' {
                hits.push((p + 1, p + 1 + k.len(), m.to_string()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, hits)
}

/// `di-1H-pyrrol-2-ylmethyl`, `di-morpholin-4-yl`: 倍数の後にハイフンで続く環の基を括弧に入れる
/// (`di(1H-pyrrol-2-yl)methyl`)。
pub(super) fn hyphen_mult_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        let m = ["tri-", "di-"].iter().find(|m| lo[i..].starts_with(**m) && (i == 0 || !b[i - 1].is_ascii_alphabetic()));
        let Some(m) = m else {
            i += 1;
            continue;
        };
        let st = i + m.len();
        let mut q = st;
        // 指示水素 `1H-`
        let d = lo[q..].bytes().take_while(|c| c.is_ascii_digit()).count();
        if d > 0 && lo[q + d..].starts_with("h-") {
            q += d + 2;
        }
        // ヘテロ原子のロカント `1,2,4-triazol`
        let ll = lo[q..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        if ll >= 3 && lo[q..q + ll].contains(',') && lo[q + ll..].starts_with('-') {
            q += ll + 1;
        }
        let w = lo[q..].bytes().take_while(|c| c.is_ascii_lowercase()).count();
        q += w;
        // `-2-yl`, `-4-yl`
        let ok_loc = b.get(q) == Some(&b'-') && {
            let d2 = lo[q + 1..].bytes().take_while(|c| c.is_ascii_digit()).count();
            d2 > 0 && lo[q + 1 + d2..].starts_with("-yl") && {
                q += 1 + d2 + 3;
                true
            }
        };
        if w < 4 || !ok_loc || lo[q..].starts_with("idene") || lo[q..].starts_with("ene") {
            i += 1;
            continue;
        }
        pieces.push(Piece::Src(last..st - 1));
        pieces.push(Piece::Lit("(", st - 1));
        pieces.push(Piece::Src(st..q));
        pieces.push(Piece::Lit(")", q));
        last = q;
        i = q;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `5,6-chrysenequinone`, `9,10-phenanthrenequinone` = chrysene-5,6-dione
pub(super) fn ene_quinone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(q) = lo.find("enequinone") else { return n };
    let e = q + "enequinone".len();
    // 語幹の始めの前にロカント 2 つ `a,b-`
    let ws = lo[..q].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |k| k + 1);
    let Some(lead) = lo[..ws].strip_suffix('-') else { return n };
    let ls = lead.rfind(|c: char| !(c.is_ascii_alphanumeric() || c == ',')).map_or(0, |k| k + 1);
    let locs = &lead[ls..];
    if locs.split(',').count() != 2 || !locs.split(',').all(|x| x.starts_with(|c: char| c.is_ascii_digit())) || e < lo.len() && lo.as_bytes()[e].is_ascii_alphabetic() {
        return n;
    }
    let pieces = [
        Piece::Src(0..ls),
        Piece::Src(ws..q + 3),
        Piece::Lit("-", q + 3),
        Piece::Src(ls..ws - 1),
        Piece::Lit("-dione", e),
        Piece::Src(e..t.len()),
    ];
    assemble(&n, &pieces)
}

/// `hexa-1,5-diene-3-yne`: yne の前の ene の e の残り → `hexa-1,5-dien-3-yne`
pub(super) fn ene_before_yne(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for (k, _) in lo.match_indices("ene-") {
        let mut j = k + 4;
        if !b.get(j).is_some_and(|c| c.is_ascii_digit()) {
            continue;
        }
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if b.get(j) != Some(&b'-') {
            continue;
        }
        let r = &lo[j + 1..];
        if ["yn", "diyn", "triyn", "tetrayn"].iter().any(|y| r.starts_with(y)) {
            return ene_before_yne(n.removed(k + 2..k + 3));
        }
    }
    n
}

/// ChemDiv 風の数のない `hydro` (`1,6-dimethylhydropyridin-2-one`, `1-ethylhydroquinolin-2-one`, `2,6-dioxohydropyridine`):
/// 接尾語の =O や oxo の分の指示水素 1 つ。名前から外す (`pyridin-2-one` は 2(1H) になる)。
pub(super) fn bare_mono_hydro(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &["pyridin", "quinolin", "isoquinolin", "pyrimidin", "quinazolin", "pyrazin", "pyridazin", "quinoxalin", "phthalazin", "cinnolin", "naphthalen", "chromen", "pyran"];
    const MULTS: &[&str] = &["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "per", "de"];
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("hydro") {
        let i = from + off;
        from = i + 5;
        let rest = &lo[i + 5..];
        if !RINGS.iter().any(|r| rest.starts_with(r)) {
            continue;
        }
        // 前は英字か括弧 (数字・ロカントや倍数は数のある hydro)
        if i == 0 || !(b[i - 1].is_ascii_alphabetic() || matches!(b[i - 1], b')' | b']')) || MULTS.iter().any(|m| lo[..i].ends_with(m)) {
            continue;
        }
        // =O / oxo / ylidene がある名前だけ
        if !(lo.contains("one") || lo.contains("oxo") || lo.contains("thione") || lo.contains("thioxo")) {
            continue;
        }
        return bare_mono_hydro(n.removed(i..i + 5));
    }
    n
}

/// ラクトンの接尾語 `-olide` (P-65.6.3.5.1): `pimara-7,15-dien-19,6-olide` は C19 のカルボキシ基と C6 の O の環状エステル。
/// `6,19-epoxypimara-7,15-dien-19-one` と同じ構造なので、そう書き直す。鎖の `butan-4-olide` は 1 と 4 の間
/// (`1,4-epoxybutan-1-one`)。
pub(super) fn olide_lactone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let Some(i) = lc.find("-olide") else { return n };
    let e = i + "-olide".len();
    if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    // 位置番号の始まり (前の `-`)
    let Some(j) = lc[..i].rfind('-') else { return n };
    let loc = &lc[j + 1..i];
    let parts: Vec<&str> = loc.split(',').collect();
    let num = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
    let face = |x: &str| {
        let d = x.find(|c: char| !c.is_ascii_digit()).unwrap_or(x.len());
        d > 0 && matches!(&x[d..], "" | "alpha" | "beta")
    };
    let (prefix, one) = match parts.as_slice() {
        [a, b] if num(a) && face(b) => (format!("{},{}-epoxy-", &t[j + 1 + a.len() + 1..i], a), a.to_string()),
        // 逆順 (`eremophil-7(11)-en-8beta,12-olide`): 面の記述子の付いた方が O の炭素、番号だけの方がカルボニル
        [a, b] if num(b) && face(a) && !num(a) => (format!("{},{}-epoxy-", &t[j + 1..j + 1 + a.len()], b), b.to_string()),
        [a] if num(a) && lc[..j].ends_with('n') => (format!("1,{a}-epoxy-"), "1".to_string()),
        _ => return n,
    };
    // 語の始め。全体の立体 `(1beta,4E,...)-` の後ろに入れる
    let w = lc[..j].rfind(' ').map_or(0, |k| k + 1);
    let ins = if lc[w..].starts_with('(') {
        let mut depth = 0;
        let mut close = None;
        for (k, c) in lc[w..j].char_indices() {
            match c {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(w + k);
                        break;
                    }
                }
                _ => {}
            }
        }
        match close {
            Some(c) if lc.as_bytes().get(c + 1) == Some(&b'-') && lc[w + 1..c].chars().all(|ch| ch.is_ascii_alphanumeric() || ",'*".contains(ch)) => c + 2,
            _ => w,
        }
    } else {
        w
    };
    let suffix = format!("{one}-one");
    let pieces = [Piece::Src(0..ins), Piece::Lit(&prefix, ins), Piece::Src(ins..j + 1), Piece::Lit(&suffix, j + 1), Piece::Src(e..t.len())];
    assemble(&n, &pieces)
}
