//! 官能基の書き方: ホウ素・リン・硫黄・ケイ素・金属の母体、アミド・酸の慣用の形。

use super::Normalized;
use super::rewrite::{Piece, assemble, match_close, replace_hits};

/// CAS `B-(2-cyano-4-thiazolyl)boronic acid`: boronic acid の置換基の B ロカントは要らない
pub(super) fn boronic_b_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // CAS の倒置 `Boronic acid, B-(4-methylphenyl)-`
    if let Some(r) = lo.strip_prefix("boronic acid, ") {
        if r.starts_with("b-(") || r.starts_with("b-[") {
            let i = "boronic acid, ".len();
            return n.removed(i..i + 2);
        }
        return n;
    }
    if !lo.starts_with("b-(") && !lo.starts_with("b-[") {
        return n;
    }
    let Some(c) = match_close(&n.text, 2) else { return n };
    if !lo[c + 1..].starts_with("boronic acid") {
        return n;
    }
    assemble(&n, &[Piece::Src(2..n.text.len())])
}

/// `phenylboronic acid pinacol ester`, `imidazole-4-boronic acid pinacol ester`
/// = 2-(...)-4,4,5,5-tetramethyl-1,3,2-dioxaborolane
pub(super) fn pinacol_boronate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(stem) = lo.strip_suffix("boronic acid pinacol ester").or_else(|| lo.strip_suffix("boronic acid, pinacol ester")) else { return n };
    if stem.is_empty() || stem.contains(' ') {
        return n;
    }
    // 基の名前: `...phenyl` はそのまま、`...imidazole-4-` は `...imidazol-4-yl`
    let mut pieces = vec![Piece::Lit("2-[", 0)];
    if stem.ends_with("yl") {
        pieces.push(Piece::Src(0..stem.len()));
    } else if let Some(s2) = stem.strip_suffix('-') {
        let Some(h) = s2.rfind('-') else { return n };
        let ring = &s2[..h];
        let cut = if ring.ends_with('e') { h - 1 } else { h };
        pieces.push(Piece::Src(0..cut));
        pieces.push(Piece::Src(h..s2.len()));
        pieces.push(Piece::Lit("-yl", s2.len()));
    } else {
        return n;
    }
    pieces.push(Piece::Lit("]-4,4,5,5-tetramethyl-1,3,2-dioxaborolane", t.len()));
    assemble(&n, &pieces)
}

/// `ethane-1,2-diylbis(diphenylphosphine oxide)`, `1,4-phenylenebis(diphenylphosphine oxide)`: 乗法の括弧の中の
/// 官能種類の語を外に出す → `...bis(diphenylphosphine) dioxide`
pub(super) fn multiplied_phosphine_oxide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (w, out) in [(" oxide)", "oxide"), (" sulfide)", "sulfide")] {
        let Some(inner) = lo.strip_suffix(w) else { continue };
        if !inner.ends_with("phosphine") && !inner.ends_with("phosphane") && !inner.ends_with("arsine") {
            continue;
        }
        // 対応する開き括弧
        let b = lo.as_bytes();
        let mut depth = 0i32;
        let mut open = None;
        for i in (0..lo.len()).rev() {
            match b[i] {
                b')' => depth += 1,
                b'(' => {
                    depth -= 1;
                    if depth == 0 {
                        open = Some(i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        let m = if lo[..o].ends_with("bis") { "di" } else if lo[..o].ends_with("tris") { "tri" } else if lo[..o].ends_with("tetrakis") { "tetra" } else { continue };
        let k = inner.len();
        let lit = format!(") {m}{out}");
        return assemble(&n, &[Piece::Src(0..k), Piece::Lit(&lit, k)]);
    }
    n
}

/// `triphenylphosphine sulfide` → `triphenyl-lambda5-phosphanethione` (P=S。oxide は別に扱う)。
pub(super) fn phosphine_sulfide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (w, r) in [
        ("phosphine sulfide", "-lambda5-phosphanethione"),
        ("phosphine selenide", "-lambda5-phosphaneselone"),
        ("arsine sulfide", "-lambda5-arsanethione"),
        ("arsine selenide", "-lambda5-arsaneselone"),
        ("stibine sulfide", "-lambda5-stibanethione"),
    ] {
        let Some(i) = lo.find(w) else { continue };
        let j = i + w.len();
        let prev_ok = i > 0 && (lo.as_bytes()[i - 1].is_ascii_alphabetic() || lo.as_bytes()[i - 1] == b')');
        if prev_ok && (j == lo.len() || lo.as_bytes()[j] == b' ') {
            return n.replaced(i..j, r);
        }
    }
    phosphorane(n)
}

/// `triphenylphosphorane`, `triphenylphosphoranylidene` → `triphenyl-lambda5-phosphane`, `...-lambda5-phosphanylidene`。
fn phosphorane(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while let Some(off) = lo[i..].find("phosphoran") {
        let k = i + off;
        let j = k + "phosphoran".len();
        let rest = &lo[j..];
        let tail = if rest.starts_with('e') && !rest[1..].starts_with(|c: char| c.is_ascii_alphabetic()) {
            Some(("e", "lambda5-phosphane"))
        } else if rest.starts_with("yl") {
            Some(("", "lambda5-phosphan"))
        } else {
            None
        };
        if let Some((eat, rep)) = tail {
            let glued = k > 0 && (lo.as_bytes()[k - 1].is_ascii_alphabetic() || lo.as_bytes()[k - 1] == b')');
            pieces.push(Piece::Src(last..k));
            if glued {
                pieces.push(Piece::Lit("-", k));
            }
            pieces.push(Piece::Lit(rep, k));
            last = j + eat.len();
        }
        i = j;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `oxetan-2-yl dihydrogen phosphite` = P(OR)(OH)2: `dihydroxy(oxetan-2-yloxy)phosphane` にする。
pub(super) fn dihydrogen_phosphite(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(w) = lo.strip_suffix(" dihydrogen phosphite") else { return n };
    // `(2,2-dimethyl-3-phenoxypropyl) dihydrogen phosphite`: 語全体の括弧
    let (a, z) = if w.starts_with('(') && w.ends_with(')') && match_close(w, 0) == Some(w.len() - 1) { (1, w.len() - 1) } else { (0, w.len()) };
    let w = &w[a..z];
    if w.contains(' ') || !w.ends_with("yl") || w.ends_with("diyl") {
        return n;
    }
    let pieces = [Piece::Lit("dihydroxy(", 0), Piece::Src(a..z), Piece::Lit("oxy)phosphane", z)];
    assemble(&n, &pieces)
}

/// `1,2-thiazinane-1,1-dioxide`, `phenothiazine-5,5-dioxide` (語の末尾): oxide は別の語 → `... 1,1-dioxide`
pub(super) fn hyphen_oxide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for m in ["-tetroxide", "-trioxide", "-dioxide", "-oxide"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(m) {
            let e = from + off;
            from = e + 1;
            let after = e + m.len();
            if !(after == b.len() || matches!(b[after], b' ' | b',')) {
                continue;
            }
            // 前はロカントの並び (数字・プライム・コンマ・N) で、その前がハイフンと英字
            let mut k = e;
            while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'\'' | b'N')) {
                k -= 1;
            }
            if k == e || k < 2 || b[k - 1] != b'-' || !b[k - 2].is_ascii_lowercase() {
                continue;
            }
            return hyphen_oxide(n.replaced(k - 1..k, " "));
        }
    }
    n
}

/// `Acetohydroxamic acid`, `N-methylbenzohydroxamic acid`, `adamantanecarbohydroxamic acid`,
/// `...-3-hydroxamic acid`: ヒドロキサム酸 = N-ヒドロキシアミド (`N-hydroxy` は語の頭に)
pub(super) fn hydroxamic_acid(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(k) = lo.find("hydroxamic acid") else { return n };
    let end = k + "hydroxamic acid".len();
    // (語の終わり)
    if lo[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) || lo[end..].starts_with('-') && !lo[end..].starts_with("-,") {
        return n;
    }
    let ws = lo[..k].rfind(' ').map_or(0, |i| i + 1);
    let stem = &lo[ws..k];
    if stem.is_empty() {
        return n;
    }
    let t = &n.text;
    // `2,4-pyridinedicarbohydroxamic acid`, `suberohydroxamic acid` (二塩基酸): 両方の N-ヒドロキシアミド
    const DIOIC: &[(&str, &str)] = &[
        ("oxalo", "ethanediamide"), ("malono", "propanediamide"), ("succino", "butanediamide"), ("glutaro", "pentanediamide"),
        ("adipo", "hexanediamide"), ("pimelo", "heptanediamide"), ("subero", "octanediamide"), ("azelao", "nonanediamide"), ("sebaco", "decanediamide"),
    ];
    if let Some(&(_, diamide)) = DIOIC.iter().find(|(w, _)| stem == *w) {
        return assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N,N'-dihydroxy", ws), Piece::Lit(diamide, ws), Piece::Src(end..t.len())]);
    }
    if let Some(s2) = stem.strip_suffix("dicarbo") {
        let cut = ws + s2.len();
        return assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N,N'-dihydroxy-", ws), Piece::Src(ws..cut), Piece::Lit("dicarboxamide", cut), Piece::Src(end..t.len())]);
    }
    // 語幹: `aceto` → acetamide, `carbo` → carboxamide, `-3-` → -3-carboxamide, `salicyl` → salicylamide
    let (cut, amide) = if let Some(s2) = stem.strip_suffix("carbo") {
        (ws + s2.len(), "carboxamide")
    } else if stem.ends_with('-') && stem[..stem.len() - 1].ends_with(|c: char| c.is_ascii_digit()) {
        (k, "carboxamide")
    } else if let Some(s2) = stem.strip_suffix('o') {
        (ws + s2.len(), "amide")
    } else if stem.ends_with("yl") || stem.ends_with("ic") || stem.ends_with("ion") {
        (k, "amide")
    } else {
        return n;
    };
    assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N-hydroxy-", ws), Piece::Src(ws..cut), Piece::Lit(amide, cut), Piece::Src(end..t.len())])
}

/// `4-chlorothiobenzoic acid`, `S-phenyl p-nitrothiobenzoate`, `2-hydroxydithiobenzoic acid`: チオ安息香酸 (PubChem では
/// S-酸 C(=O)SH、エステルは S-エステル)。`4-(chlorothio)benzoic acid` と読まない。アルキル・アリールの後
/// (`4-phenylthiobenzoate` = 4-(phenylsulfanyl)benzoate) はそのまま
pub(super) fn thiobenzoic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    for (from, to) in [
        ("dithiobenzoic acid", "benzenecarbodithioic acid"),
        ("dithiobenzoate", "benzenecarbodithioate"),
        ("thiobenzoic acid", "benzenecarbothioic S-acid"),
        ("thiobenzoate", "benzenecarbothioate"),
    ] {
        let Some(i) = lc.find(from) else { continue };
        let e = i + from.len();
        if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        let before = lc[..i].trim_end_matches('-');
        if before.ends_with("yl") || before.ends_with("di") || before.ends_with("tri") {
            continue;
        }
        return n.replaced(i..e, to);
    }
    n
}

/// PubChem `(2,5-difluorophenyl)-N-(4-phenoxyphenyl)carboxamide`: 母体のない carboxamide は C(=O)N (formamide の C に置換)。
pub(super) fn bare_carboxamide(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for (suf, to) in [("carboxamide", "formamide"), ("carbothioamide", "methanethioamide")] {
        if lo.ends_with(suf) {
            let i = lo.len() - suf.len();
            if i > 0 && matches!(lo.as_bytes()[i - 1], b')' | b']') && !lo.contains(' ') {
                return assemble(&n, &[Piece::Src(0..i), Piece::Lit(to, i)]);
            }
        }
    }
    n
}

/// `6-chloropyridazine-3-amido`, `[1,1'-biphenyl]-4-amido` (PubChem): 環の名前の後の `-3-amido` は
/// carboxamido (環の C に付く C(=O)NH-)
pub(super) fn ring_amido(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    let mut from = 0;
    while let Some(p) = lo[from..].find("-amido").map(|x| x + from) {
        from = p + 1;
        // 前は `<環の名前>-<ロカント>`
        let head = &lo[..p];
        let ls = head.rfind('-').unwrap_or(0);
        let loc = &head[ls + 1..];
        if ls == 0 || loc.is_empty() || !loc.bytes().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let stem = &head[..ls];
        let ring = stem.ends_with(']') || ["ene", "ine", "ole", "ane", "azine", "azole"].iter().any(|x| stem.ends_with(x)) && !["ethene", "propene", "ethane", "propane", "butane", "pentane", "hexane", "methane"].iter().any(|x| stem.ends_with(x));
        if ring {
            hits.push((p + 1, p + 6, "carboxamido".to_string()));
        }
    }
    replace_hits(n, hits)
}

/// `N-methylacetylamino`, `N-phenylbenzenesulfonylamino` (`...sulfonamido` から) (OPSIN・PubChem):
/// N-methyl と acetyl の 2 つの接頭語。`N-(methylacetyl)amino` と読まないように括弧を補う。
pub(super) fn n_alkyl_acylamino(n: Normalized) -> Normalized {
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "cyclopropyl", "cyclohexyl", "phenyl", "benzyl", "allyl", "hexyl", "octyl"];
    const ACYL_END: &[&str] = &["oyl", "acetyl", "formyl", "sulfonyl", "carbonyl"];
    const BARE: &[&str] = &["sulfonyl", "carbonyl", "sulfinyl", "thiocarbonyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' ');
        if !(lead && t[i..].starts_with("N-")) {
            i += 1;
            continue;
        }
        let q = i + 2;
        // `N-(4-hydroxynaphthalen-1-yl)-[1,1'-biphenyl]-4-ylsulfonamido`: 括弧の基でもよい
        let bracket_end = (b[q] == b'(').then(|| {
            let mut d = 0i32;
            for (k, c) in lo[q..].bytes().enumerate() {
                match c {
                    b'(' | b'[' | b'{' => d += 1,
                    b')' | b']' | b'}' => {
                        d -= 1;
                        if d == 0 {
                            return Some(q + k + 1);
                        }
                    }
                    _ => {}
                }
            }
            None
        }).flatten();
        let alk = ALK.iter().filter(|a| lo[q..].starts_with(*a)).max_by_key(|a| a.len()).copied();
        let (a, r) = match (bracket_end, alk) {
            (Some(e), _) if lo[e..].starts_with('-') => ("()", e),
            (None, Some(a)) => (a, q + a.len()),
            _ => {
                i += 1;
                continue;
            }
        };
        // 次の `amino` (か `sulfonamido`) まで (括弧の中に入らない)
        let ka = lo[r..].find("amino");
        let ks = lo[r..].find("sulfonamido").filter(|&x| ka.is_none_or(|y| x < y));
        let (k, tail, acyl_s) = match (ks, ka) {
            (Some(x), _) => (x, "sulfonamido".len(), format!("{}sulfonyl", &t[r..r + x])),
            (None, Some(y)) => (y, "amino".len(), t[r..r + y].to_string()),
            _ => {
                i += 1;
                continue;
            }
        };
        let acyl_lc = acyl_s.to_ascii_lowercase();
        let acyl = acyl_lc.as_str();
        // `[1,1'-biphenyl]-4-yl` の括弧と ' は許す (CAS 風の `biphenyl-4-ylsulfonyl`)
        let balanced = {
            let mut d = 0i32;
            acyl.bytes().all(|c| {
                if c == b'[' {
                    d += 1;
                } else if c == b']' {
                    d -= 1;
                }
                d >= 0
            }) && d == 0
        };
        let plain = !acyl.is_empty()
            && balanced
            && !acyl_s.contains(|c: char| c.is_ascii_uppercase())
            && acyl.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'-' | b',' | b'[' | b']' | b'\''));
        let ends = ACYL_END.iter().any(|e| acyl.ends_with(e));
        // `phenylacetylamino` (= phenylacetyl) などアシルに付く読みが普通のものは除く
        let aryl_acetyl = matches!(a, "phenyl" | "benzyl" | "cyclohexyl" | "cyclopropyl") && matches!(acyl, "acetyl" | "propanoyl" | "butanoyl");
        let core = acyl.trim_start_matches('-');
        let bare = BARE.contains(&core) || core.starts_with(|c: char| c.is_ascii_digit()) || aryl_acetyl || core.is_empty();
        if !plain || !ends || bare {
            i += 1;
            continue;
        }
        let acyl_out = acyl_s.trim_start_matches('-');
        hits.push((r, r + k + tail, format!("-N-({acyl_out})amino")));
        i = r + k + tail;
    }
    replace_hits(n, hits)
}

/// イオン液体の陰イオン `... bis(trifluoromethylsulfonyl)imide`, `bis(fluorosulfonyl)amide`, `triflimide`
/// → `...azanide` (後ろの語のとき)
pub(super) fn sulfonyl_imide_anion(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(sp) = lo.rfind(' ') else { return n };
    let w = &lo[sp + 1..];
    if w == "triflimide" {
        return assemble(&n, &[Piece::Src(0..sp + 1), Piece::Lit("bis(trifluoromethylsulfonyl)azanide", sp + 1)]);
    }
    for suf in ["sulfonyl)imide", "sulfonyl)amide", "sulfonyl))imide", "sulfonyl))amide"] {
        if w.starts_with("bis(") && w.ends_with(suf) {
            let cut = t.len() - 5;
            return assemble(&n, &[Piece::Src(0..cut), Piece::Lit("azanide", cut)]);
        }
    }
    n
}

/// CAS の `hexyldithio`, `acetyldithio`, `methyldithiomethane` = 二硫化物の基 `-SS-R` (`disulfanyl`)。
/// `diethyldithiocarbamate` のような dithio 酸は残す。
pub(super) fn yl_dithio(n: Normalized) -> Normalized {
    let t = n.text.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for (i, _) in t.match_indices("yldithio") {
        let after = &t[i + 8..];
        let ok = after.is_empty()
            || after.starts_with([')', ']', '}', ' '])
            || after.starts_with('-') && !after[1..].starts_with([',', ' ']) && after.len() > 1
            || ["methane", "ethane", "propane", "butane", "benzene", "methyl", "ethyl"].iter().any(|w| after.starts_with(w));
        if !ok {
            continue;
        }
        pieces.push(Piece::Src(last..i + 2));
        pieces.push(Piece::Lit("disulfanyl", i + 2));
        last = i + 8;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `dimethylphenylsilyl` (OPSIN・PubChem): dimethyl(phenyl)silyl。括弧のない `dimethylphenyl` を
/// キシリルに読まないように。倍数のあるアルキルの後に `phenyl` + 多価のヘテロ原子の基が続くときだけ。
pub(super) fn alkyl_phenyl_silyl(n: Normalized) -> Normalized {
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "hexyl", "octyl", "vinyl", "allyl"];
    const HET: &[&str] = &["silyl", "stannyl", "germyl", "plumbyl", "silanyl", "stannanyl", "germanyl", "silane", "stannane", "germane"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || !b[i - 1].is_ascii_alphanumeric();
        let Some(m) = ["di", "tri"].iter().find(|m| lead && lo[i..].starts_with(*m)) else {
            i += 1;
            continue;
        };
        let q = i + m.len();
        let Some(a) = ALK.iter().filter(|a| lo[q..].starts_with(*a)).max_by_key(|a| a.len()) else {
            i += 1;
            continue;
        };
        let r = q + a.len();
        let pm = ["diphenyl", "phenyl"].iter().find(|p| lo[r..].starts_with(*p)).copied();
        let Some(pm) = pm else {
            i += 1;
            continue;
        };
        let h = r + pm.len();
        if !HET.iter().any(|x| lo[h..].starts_with(x)) {
            i += 1;
            continue;
        }
        hits.push((r, h, format!("({})", &t[r..h])));
        i = h;
    }
    replace_hits(n, hits)
}

/// 数字の落ちた λ `1,1-dioxo-1lambda,2-thiazinan-2-yl`: 同じ位置に `1,1-dioxo` (`-1,1-dione`, `1,1-dioxide`)
/// があれば λ6。
pub(super) fn lambda_missing_digit(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("lambda") {
        let after = i + 6;
        if after >= b.len() || !matches!(b[after], b',' | b'-') {
            continue;
        }
        let st = lo[..i].rfind(|c: char| !c.is_ascii_digit()).map_or(0, |k| k + 1);
        let loc = &lo[st..i];
        if loc.is_empty() {
            continue;
        }
        let dioxo = [format!("{loc},{loc}-dioxo"), format!("-{loc},{loc}-dione"), format!("{loc},{loc}-dioxide")];
        if !dioxo.iter().any(|d| lo.contains(d.as_str())) {
            continue;
        }
        pieces.push(Piece::Src(last..after));
        pieces.push(Piece::Lit("6", after));
        last = after;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// コリンの O-アシル (`acetylcholine`, `3,4-dimethoxycinnamoylcholine`, `phosphonocholine`):
/// 体系名 `2-[(X)oxy]-N,N,N-trimethylethan-1-aminium` に (コリンの骨格の既定の置換位置は C なので)
pub(super) fn acyl_choline(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `succinyldicholine`: 二酸のビスエステル
    if let Some(i) = lo.find("yldicholine") {
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let acyl = &t[ws..i + 2];
        if acyl.ends_with("inyl") || acyl.ends_with("oyl") || acyl.ends_with("aryl") {
            let lit = format!("N,N,N,N',N',N'-hexamethyl-2,2'-[{acyl}bis(oxy)]bis(ethan-1-aminium)");
            let e = i + "yldicholine".len();
            return n.replaced(ws..e, &lit);
        }
    }
    let Some(i) = lo.find("choline") else { return n };
    let e = i + "choline".len();
    if lo[e..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '-') {
        return n;
    }
    let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
    let mut acyl = &t[ws..i];
    if let Some(x) = acyl.strip_prefix("O-") {
        acyl = x;
    }
    let al = acyl.to_ascii_lowercase();
    const ACYL: &[&str] = &["oyl", "acetyl", "butyryl", "propionyl", "valeryl", "formyl", "carbamyl", "phosphono", "succinyl", "malonyl", "sulfo"];
    if acyl.is_empty() || al.contains("glycero") || !ACYL.iter().any(|a| al.ends_with(a)) {
        return n;
    }
    let lit = format!("2-[({acyl})oxy]-N,N,N-trimethylethan-1-aminium");
    n.replaced(ws..e, &lit)
}

/// 旧式の金属の酸化数の語 `ferric chloride` → `iron(3+) chloride`, `stannous chloride` → `tin(2+) chloride`
pub(super) fn metal_ic_ous(n: Normalized) -> Normalized {
    const W: &[(&str, &str)] = &[
        ("ferric", "iron(3+)"), ("ferrous", "iron(2+)"), ("cupric", "copper(2+)"), ("cuprous", "copper(1+)"),
        ("stannic", "tin(4+)"), ("stannous", "tin(2+)"), ("mercuric", "mercury(2+)"), ("mercurous", "mercury(1+)"),
        ("cobaltic", "cobalt(3+)"), ("cobaltous", "cobalt(2+)"), ("manganic", "manganese(3+)"), ("manganous", "manganese(2+)"),
        ("nickelous", "nickel(2+)"), ("auric", "gold(3+)"), ("aurous", "gold(1+)"), ("plumbic", "lead(4+)"), ("plumbous", "lead(2+)"),
        ("chromic", "chromium(3+)"), ("chromous", "chromium(2+)"), ("titanous", "titanium(3+)"), ("ceric", "cerium(4+)"), ("cerous", "cerium(3+)"),
    ];
    let lo = n.text.to_ascii_lowercase();
    let mut st = 0;
    for w in lo.split(' ') {
        let en = st + w.len();
        if let Some((_, to)) = W.iter().find(|(f, _)| *f == w) {
            // 後ろに語が続くときだけ (`Cobaltic cation` も)
            if en < lo.len() {
                return metal_ic_ous(n.replaced(st..en, to));
            }
        }
        st = en + 1;
    }
    n
}

/// `diethylaluminum chloride` → `chlorodiethylaluminum`, `diethoxyaluminum hydride` → `diethoxyaluminum`:
/// 有機の 13・14・15 族金属の母体の後のハロゲン化物は共有結合 (PubChem)
pub(super) fn metal_parent_halide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 最初の 2 語 (`Diisobutylaluminum chloride water` の water は残す)
    let mut it = lo.splitn(3, ' ');
    let (Some(w), Some(cls)) = (it.next(), it.next()) else { return n };
    let metal = ["aluminum", "aluminium", "gallium", "indium", "thallium"].iter().find(|m| w.ends_with(*m) && w.len() > m.len());
    // `phenylmercury chloride`, `trimethyltin chloride`, `2-ethoxyethylthiomercury chloride`, `phenylmercury acetate`:
    // PubChem は共有結合 (`C[Hg]Cl`, `CC(=O)O[Hg]c1ccccc1`)。`chloro(phenyl)mercury` にする
    if metal.is_none() {
        let Some(m) = ["mercury", "tin", "lead"].iter().find(|m| w.ends_with(*m)) else { return n };
        let head = &w[..w.len() - m.len()];
        if !(head.ends_with("yl") || head.ends_with("yl)") || head.ends_with("yl]") || head.ends_with("ylthio")) {
            return n;
        }
        let x = match cls {
            "chloride" => "chloro",
            "dichloride" => "dichloro",
            "trichloride" => "trichloro",
            "bromide" => "bromo",
            "dibromide" => "dibromo",
            "iodide" => "iodo",
            "fluoride" => "fluoro",
            "acetate" => "(acetyloxy)",
            // `dibutyltin diacetate`, `Lead, dipentyl-, diacetate` (単数の acetate と同じく共有結合)
            "diacetate" => "bis(acetyloxy)",
            "triacetate" => "tris(acetyloxy)",
            _ => return n,
        };
        if cls != "chloride" && cls != "bromide" && cls != "iodide" && *m != "tin" && !cls.ends_with("acetate") {
            return n;
        }
        let rest = w.len() + 1 + cls.len();
        let lit = format!("{x}(");
        let pieces = [Piece::Lit(&lit, 0), Piece::Src(0..head.len()), Piece::Lit(")", head.len()), Piece::Src(head.len()..w.len()), Piece::Src(rest..t.len())];
        return assemble(&n, &pieces);
    }
    let (mult, x) = match cls {
        "chloride" => ("", "chloro"),
        "dichloride" => ("di", "chloro"),
        "bromide" => ("", "bromo"),
        "dibromide" => ("di", "bromo"),
        "iodide" => ("", "iodo"),
        "fluoride" => ("", "fluoro"),
        "hydride" => ("", ""),
        _ => return n,
    };
    let lit = format!("{mult}{x}");
    let rest = w.len() + 1 + cls.len();
    let pieces = [Piece::Lit(&lit, 0), Piece::Src(0..w.len()), Piece::Src(rest..t.len())];
    assemble(&n, &pieces)
}

/// `methylmagnesium bromide` → `bromo(methyl)magnesium` (Grignard 試薬: ハロゲンも Mg に)。
pub(super) fn grignard(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (hal, pre) in [(" bromide", "bromo"), (" chloride", "chloro"), (" iodide", "iodo")] {
        let w = format!("magnesium{hal}");
        let Some(i) = lo.find(&w) else { continue };
        let j = i + w.len();
        if j != lo.len() || i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphabetic() && lo.as_bytes()[i - 1] != b')' {
            continue;
        }
        let start = lo[..i].rfind(' ').map_or(0, |k| k + 1);
        if start == i {
            continue;
        }
        let rep = format!("{pre}({})magnesium", &t[start..i]);
        return replace_hits(n, vec![(start, j, rep)]);
    }
    n
}

/// `5-bromo-6-fluoroisatoic anhydride`: 慣用名の番号はアントラニル酸のもの (N の付く炭素が 2)。
/// 3,1-ベンゾオキサジンの番号に直す (3→8, 4→7, 5→6, 6→5)。OPSIN・PubChem と同じ。
pub(super) fn isatoic_locants(n: Normalized) -> Normalized {
    const ISATOIC: [&str; 7] = ["", "", "", "8", "7", "6", "5"];
    // `2-hexyl-3-methylmaleic anhydride`: マレイン酸の 2, 3 は furan-2,5-dione の 3, 4
    const MALEIC: [&str; 7] = ["", "", "3", "4", "", "", ""];
    let n = trivial_anhydride_locants(n, "isatoic anhydride", &ISATOIC);
    let n = trivial_anhydride_locants(n, "maleic anhydride", &MALEIC);
    // 接頭語の付いた `methylmaleic anhydride` (語の頭でないので慣用句の表では置き換わらない)
    let lo = n.text.to_ascii_lowercase();
    match lo.find("maleic anhydride") {
        Some(k) if k > 0 && n.text.as_bytes()[k - 1].is_ascii_alphabetic() || k > 0 && n.text.as_bytes()[k - 1] == b')' => {
            let e = k + "maleic anhydride".len();
            n.replaced(k..e, "furan-2,5-dione")
        }
        _ => n,
    }
}

fn trivial_anhydride_locants(n: Normalized, word: &str, map: &[&'static str; 7]) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(end) = lo.find(word) else { return n };
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let last0 = 0;
    let mut depth = 0i32;
    // 同じ語の中だけ (`3,3-dimethoxypropene maleic anhydride` の 3,3 は別の成分)
    let mut i = {
        let mut d = 0i32;
        let mut k = end;
        while k > 0 {
            match b[k - 1] {
                b')' | b']' | b'}' => d += 1,
                b'(' | b'[' | b'{' => d -= 1,
                b' ' if d == 0 => break,
                _ => {}
            }
            k -= 1;
        }
        k
    };
    let mut last = last0;
    while i < end {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // 外側の位置番号の並び `5-`, `5,6-`
        let lead = i == 0 || matches!(b[i - 1], b'-' | b' ');
        if depth == 0 && lead && b[i].is_ascii_digit() {
            let mut j = i;
            while j < end && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if b.get(j) == Some(&b'-') && t[i..j].split(',').all(|x| x.parse::<usize>().is_ok_and(|d| d < 7 && !map[d].is_empty())) {
                for (k, x) in t[i..j].split(',').enumerate() {
                    let at = i + t[i..j].split(',').take(k).map(|y| y.len() + 1).sum::<usize>();
                    pieces.push(Piece::Src(last..at));
                    pieces.push(Piece::Lit(map[x.parse::<usize>().unwrap_or(0)], at));
                    last = at + 1;
                }
            }
            i = j;
            continue;
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}
