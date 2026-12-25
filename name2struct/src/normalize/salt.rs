//! 塩・水和物・付加物・`;` で並べた成分。

use super::Normalized;
use super::rewrite::{Piece, assemble};

/// `3-diethylaminopropyl chloride maleate`, `benzenesulfonyl chloride sulfate`: ハロゲン化物の後の酸の陰イオン名は
/// 別の成分の酸 (塩基性の部分との塩。PubChem と OPSIN) → `3-diethylaminopropyl chloride;maleic acid`。
pub(super) fn halide_acid_salt(n: Normalized) -> Normalized {
    const ACIDS: &[(&str, &str)] = &[
        ("maleate", "maleic acid"),
        ("fumarate", "fumaric acid"),
        ("oxalate", "oxalic acid"),
        ("sulfate", "sulfuric acid"),
        ("tosylate", "4-methylbenzenesulfonic acid"),
        ("mesylate", "methanesulfonic acid"),
        ("succinate", "succinic acid"),
        ("tartrate", "tartaric acid"),
        ("citrate", "citric acid"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let words: Vec<&str> = lo.split(' ').collect();
    if words.len() < 2 || t.contains(';') {
        return n;
    }
    let hal = ["chloride", "bromide", "iodide"];
    if words.len() != 3 || !hal.contains(&words[1]) || !(words[0].ends_with("yl") || words[0].ends_with("yl)")) {
        return n;
    }
    let Some(&(_, acid)) = ACIDS.iter().find(|(a, _)| words[2] == *a) else { return n };
    let at = words[0].len() + 1 + words[1].len();
    assemble(&n, &[Piece::Src(0..at), Piece::Lit(";", at), Piece::Lit(acid, at + 1)])
}

/// `...spiro[...]-4-one.hydrochloride`, `X.HCl`, `X.TFA`, `X.H2O`: 点でつないだ塩・付加物 → 語
pub(super) fn dot_salt_suffix(n: Normalized) -> Normalized {
    const MAP: &[(&str, &str)] = &[
        ("HCl", "hydrochloride"),
        ("2HCl", "dihydrochloride"),
        ("3HCl", "trihydrochloride"),
        ("hydrochloride", "hydrochloride"),
        ("dihydrochloride", "dihydrochloride"),
        ("HBr", "hydrobromide"),
        ("2HBr", "dihydrobromide"),
        ("hydrobromide", "hydrobromide"),
        ("HI", "hydroiodide"),
        ("H2O", "hydrate"),
        ("TFA", "compd. with trifluoroacetic acid"),
        ("CH3CO2H", "compd. with acetic acid"),
        ("AcOH", "compd. with acetic acid"),
        ("H2SO4", "compd. with sulfuric acid"),
        ("TsOH", "compd. with 4-methylbenzenesulfonic acid"),
        ("NH3", "compd. with ammonia"),
        ("MeOH", "compd. with methanol"),
    ];
    let t = n.text.clone();
    let Some(k) = t.rfind('.') else { return n };
    let tail = &t[k + 1..];
    let Some(&(_, word)) = MAP.iter().find(|(a, _)| *a == tail) else { return n };
    let before = t[..k].bytes().last();
    if k == 0 || !before.is_some_and(|c| c.is_ascii_alphanumeric() || matches!(c, b')' | b']')) || t[..k].ends_with("compd") {
        return n;
    }
    // `.MeOH` の前にも点の付加物があれば繰り返す。語に直したものは後ろに並べる
    let head = dot_salt_suffix(assemble(&n, &[Piece::Src(0..k)]));
    let w = format!(" {word}");
    let hl = head.text.len();
    assemble(&head, &[Piece::Src(0..hl), Piece::Lit(&w, hl)])
}

/// `Lanthanum chloride, monohydrate`: CAS の倒置のない名前の水和物の前のコンマを外す。
pub(super) fn comma_hydrate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(c) = lo.rfind(", ") else { return n };
    let last = &lo[c + 2..];
    if !last.ends_with("hydrate") || last.contains(' ') || lo[..c].contains(", ") {
        return n;
    }
    n.removed(c..c + 1)
}

/// `X methanol solvate`, `X dimethyl sulfoxide monosolvate`: 溶媒 1 分子との混合物 (`X methanol`) として読む。
pub(super) fn strip_solvate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for suf in [" monosolvate", " solvate"] {
        if lo.ends_with(suf) && lo.len() > suf.len() {
            return assemble(&n, &[Piece::Src(0..t.len() - suf.len())]);
        }
    }
    n
}

/// `X compound with Y`, CAS `X, compd. with Y (1:1)`: 成分の並び (`X;Y`)。
pub(super) fn compound_with(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for pat in [", compd. with ", " compd. with ", ", compound with ", " compound with "] {
        if let Some(k) = lo.find(pat) {
            if lo[k + pat.len()..].contains(" with ") {
                return n;
            }
            return n.replaced(k..k + pat.len(), ";");
        }
    }
    n
}

/// 塩の比 ` (1:1)` (`hydrochloride (1:1)`) は成分 1 つずつなので外す。
/// CAS の付加物 `A--hydrogen chloride (1/1)` → `A hydrochloride`, `A--bromide (1/1)` → `A bromide`。
pub(super) fn drop_one_to_one(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `..., hydrochloride salt`, `... sodium salt`: 末尾の salt は成分名に何も足さない
    if let Some(body) = t.strip_suffix(" salt").or_else(|| t.strip_suffix(" Salt")) {
        let last = body.rsplit([' ', ',']).next().unwrap_or("").to_ascii_lowercase();
        if last.ends_with("ide") || last.ends_with("ate") || last.ends_with("ite") {
            return drop_one_to_one(assemble(&n, &[Piece::Src(0..body.len())]));
        }
    }
    // `2-chloro-5-methylbenzamide, hydrochloride`: コンマの後が陰イオンの語 1 つだけ
    if t.matches(", ").count() == 1 && !t.contains(';') {
        let k = t.find(", ").unwrap_or(0);
        let tail = &t[k + 2..];
        let lo = tail.to_ascii_lowercase();
        let anion = !tail.contains([' ', '-', '(', ',']) && (lo.ends_with("chloride") || lo.ends_with("bromide") || lo.ends_with("iodide") || lo.ends_with("fluoride") || lo.ends_with("sulfate") || lo.ends_with("nitrate") || lo.ends_with("maleate") || lo.ends_with("fumarate") || lo.ends_with("tartrate") || lo.ends_with("citrate") || lo.ends_with("mesylate") || lo.ends_with("acetate") || lo.ends_with("oxalate") || lo.ends_with("phosphate"));
        let head = &t[..k];
        if anion && !head.ends_with('-') && !head.contains(' ') && head.contains(|c: char| c.is_ascii_digit()) {
            return drop_one_to_one(n.replaced(k..k + 2, " "));
        }
    }
    if let Some(body) = t.strip_suffix(" (1/1)") {
        if body.matches("--").count() == 1 {
            let k = body.find("--").unwrap_or(0);
            let b = &body[k + 2..];
            let mut pieces = vec![Piece::Src(0..k), Piece::Lit(" ", k)];
            if let Some(rest) = b.strip_prefix("hydrogen ") {
                if !rest.contains(' ') {
                    pieces.push(Piece::Lit("hydro", k + 2));
                    pieces.push(Piece::Src(k + 11..body.len()));
                    return assemble(&n, &pieces);
                }
            }
        }
    }
    // CAS の付加物の一般形 `A--B (1/2)`, `5,7-Dibromo-2-methylquinolin-8-yl benzoate--5,7-dibromoquinolin-8-ol (1/1)`:
    // `;` 区切りの成分にして比の数だけ並べる (`hydrogen chloride` は `chlorane`)。空白で並べると
    // 前の成分の最後の語 (`benzoate`) と次の成分が 1 つの名前に読まれる
    if let Some(open) = t.rfind(" (").filter(|_| t.ends_with(')') && t.contains("--")) {
        let ratio: Vec<usize> = t[open + 2..t.len() - 1].split('/').map(|x| x.parse().unwrap_or(0)).collect();
        let body = &t[..open];
        let parts: Vec<(usize, usize)> = {
            let mut v = Vec::new();
            let mut st = 0;
            for (k, _) in body.match_indices("--") {
                v.push((st, k));
                st = k + 2;
            }
            v.push((st, body.len()));
            v
        };
        if ratio.len() >= 2 && ratio.len() == parts.len() && ratio.iter().all(|&r| (1..=6).contains(&r)) && parts.iter().all(|&(a, b)| b > a) {
            let mut pieces = Vec::new();
            for (&(a, b), &r) in parts.iter().zip(&ratio) {
                let lo = body[a..b].to_ascii_lowercase();
                let hx = match lo.as_str() {
                    "hydrogen chloride" => Some("chlorane"),
                    "hydrogen bromide" => Some("bromane"),
                    "hydrogen iodide" => Some("iodane"),
                    "hydrogen fluoride" => Some("fluorane"),
                    _ => None,
                };
                for _ in 0..r {
                    if !pieces.is_empty() {
                        pieces.push(Piece::Lit(";", a));
                    }
                    match hx {
                        Some(h) => pieces.push(Piece::Lit(h, a)),
                        None => pieces.push(Piece::Src(a..b)),
                    }
                }
            }
            return assemble(&n, &pieces);
        }
    }
    // CAS の 1 価の陽イオン `Benzenediazonium, 2-methoxy-, sulfate (1:1)`: 1:1 なので硫酸水素イオン
    // `Ethanaminium, ..., carbonate (1:1)` = HCO3-, `phosphate (1:1)` = H2PO4-
    for (an, h) in [("sulfate", "hydrogen "), ("carbonate", "hydrogen "), ("sulfite", "hydrogen "), ("phosphate", "dihydrogen ")] {
        let suf = format!(", {an} (1:1)");
        if let Some(body) = t.strip_suffix(suf.as_str()) {
            let head = body.split(',').next().unwrap_or("");
            if !head.contains(' ') && (head.ends_with("ium") || head.ends_with("onium")) && !head.ends_with("diium") {
                let k = body.len();
                return assemble(&n, &[Piece::Src(0..k + 2), Piece::Lit(h, k + 2), Piece::Src(k + 2..k + 2 + an.len())]);
            }
        }
    }
    // `Tetramethylammonium phosphate (1:1)`, `tetrabutylammonium sulfate (1:1)`: 1 語の 1 価の陽イオンも同じ
    for (an, h) in [("sulfate", "hydrogen "), ("carbonate", "hydrogen "), ("sulfite", "hydrogen "), ("phosphate", "dihydrogen ")] {
        let suf = format!(" {an} (1:1)");
        if let Some(body) = t.strip_suffix(suf.as_str()) {
            let lo = body.to_ascii_lowercase();
            let mono = ["onium", "inium", "olium", "azolium", "idinium", "aminium"].iter().any(|x| lo.ends_with(x))
                || ["sodium", "potassium", "lithium", "cesium", "caesium", "rubidium"].contains(&lo.as_str());
            if !body.contains([' ', ',', ';']) && mono && !lo.ends_with("diium") && !lo.ends_with("triium") && !lo.contains("bis(") {
                let k = body.len();
                return assemble(&n, &[Piece::Src(0..k + 1), Piece::Lit(h, k + 1), Piece::Src(k + 1..k + 1 + an.len())]);
            }
        }
    }
    // `Quinolinium, 1-ethyl-, triiodide`: 陽イオンの後の triiodide は I3- (`phosphorus triiodide` は PI3)
    for pat in ["ium, triiodide", "ium triiodide"] {
        let cas = pat.contains(',') && t.split(',').next().is_some_and(|h| !h.contains(' ') && h.ends_with("ium")) && t.ends_with(", triiodide");
        if let Some(k) = t.rfind(pat).filter(|&k| k + pat.len() == t.len()).or_else(|| cas.then(|| t.len() - pat.len())) {
            let at = k + pat.len() - "triiodide".len();
            return assemble(&n, &[Piece::Src(0..at), Piece::Lit("triiodanide", at)]);
        }
    }
    let Some(k) = t.find(" (1:1)") else { return n };
    let after = &t[k + 6..];
    if !(after.is_empty() || after.starts_with(',') || after.starts_with(';') || after.starts_with(' ')) {
        return n;
    }
    drop_one_to_one(n.removed(k..k + 6))
}

/// PubChem の `;` の成分全体の `(yttrium)` は括弧を外し、`bis(methyl prop-2-enoate)` (空白を含む成分の
/// 複合倍数) は `methyl prop-2-enoate;methyl prop-2-enoate` に並べる (parser の複合倍数は 1 語の中だけ)
pub(super) fn kis_components(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains(';') {
        return n;
    }
    let b = t.as_bytes();
    // 深さ 0 の `;` で切る
    let mut comps = vec![];
    let mut d = 0i32;
    let mut st = 0;
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            b';' if d == 0 => {
                comps.push((st, i));
                st = i + 1;
            }
            _ => {}
        }
    }
    comps.push((st, b.len()));
    // 先頭の開き括弧に対応する閉じ括弧が成分の最後か
    let wraps = |a: usize, z: usize| -> bool {
        let mut d = 0i32;
        for (k, &c) in b[a..z].iter().enumerate() {
            match c {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => {
                    d -= 1;
                    if d == 0 {
                        return a + k == z - 1;
                    }
                }
                _ => {}
            }
        }
        false
    };
    for &(a, z) in &comps {
        let a = a + b[a..z].iter().take_while(|c| **c == b' ').count();
        if z <= a + 2 {
            continue;
        }
        if b[a] == b'(' && wraps(a, z) {
            let inner = &t[a + 1..z - 1];
            // `(yttrium)`, `(2S)-...` は除く (括弧の後に何もないものだけ)。中に空白・`;` のない 1 語
            if inner.bytes().all(|c| c.is_ascii_alphabetic()) {
                return kis_components(assemble(&n, &[Piece::Src(0..a), Piece::Src(a + 1..z - 1), Piece::Src(z..t.len())]));
            }
        }
        let lo = t[a..z].to_ascii_lowercase();
        if let Some(&(m, k)) = crate::lexicon::COMPLEX_MULT.iter().find(|(m, _)| lo.starts_with(&format!("{m}("))) {
            let ps = a + m.len();
            if !wraps(ps, z) {
                continue;
            }
            let inner = &t[ps + 1..z - 1];
            // 括弧の外の空白がある (複数語の) 成分だけ
            let mut dd = 0i32;
            let spaced = inner.bytes().any(|c| {
                match c {
                    b'(' | b'[' | b'{' => dd += 1,
                    b')' | b']' | b'}' => dd -= 1,
                    _ => {}
                }
                c == b' ' && dd == 0
            });
            if !spaced || k > 12 {
                continue;
            }
            let rep = vec![inner; k as usize].join(";");
            return kis_components(n.replaced(a..z, &rep));
        }
    }
    n
}

/// PubChem `tris(platinum(2+))`, `bis(iron(3+))`: 電荷を書いた単原子イオンの複合倍数 → `triplatinum(2+)`
pub(super) fn kis_charged_ion(n: Normalized) -> Normalized {
    const KIS: &[(&str, &str)] = &[
        ("bis(", "di"),
        ("tris(", "tri"),
        ("tetrakis(", "tetra"),
        ("pentakis(", "penta"),
        ("hexakis(", "hexa"),
        ("heptakis(", "hepta"),
        ("octakis(", "octa"),
        ("nonakis(", "nona"),
        ("decakis(", "deca"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for &(k, m) in KIS {
        let mut from = 0;
        while let Some(i) = lo[from..].find(k).map(|x| x + from) {
            from = i + 1;
            if i > 0 && !matches!(b[i - 1], b';' | b' ' | b'.') {
                continue;
            }
            let ws = i + k.len();
            let mut q = ws;
            while q < b.len() && b[q].is_ascii_lowercase() {
                q += 1;
            }
            if q - ws < 3 || b.get(q) != Some(&b'(') {
                continue;
            }
            let cs = q + 1;
            let mut r = cs;
            while r < b.len() && b[r].is_ascii_digit() {
                r += 1;
            }
            if !(b.get(r).is_some_and(|c| matches!(c, b'+' | b'-')) && b.get(r + 1) == Some(&b')') && b.get(r + 2) == Some(&b')')) {
                continue;
            }
            // 中身は陽イオンの語 1 つ (`bis(ethylaluminum(2+))` は置換基の付いた金属なので対象外)。
            // `bis(oxygen(2-))` などは別の行で読む
            let word = &lo[ws..q];
            if !crate::lexicon::IONS.iter().any(|d| d.names.contains(&word)) {
                continue;
            }
            return kis_charged_ion(assemble(&n, &[Piece::Src(0..i), Piece::Lit(m, i), Piece::Src(ws..r + 2), Piece::Src(r + 3..t.len())]));
        }
    }
    n
}
