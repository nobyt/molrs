//! 塩・付加化合物・溶媒和物・金属の語 (`hydrochloride`, `compound with`, `-ic/-ous`)。

use super::*;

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

/// `2-(dimethylamino)-2-phenylbutyl 3,4,5-trimethoxybenzoate maleate`: 中性の塩基のエステルの後の酸の陰イオン名も
/// 別の成分の酸。陽イオンの名前 (`...azoniabicyclo... propanoate nitrate`) は対イオンのまま。
pub(super) fn ester_acid_salt(n: Normalized) -> Normalized {
    const ACIDS: &[(&str, &str)] = &[
        ("maleate", "maleic acid"),
        ("fumarate", "fumaric acid"),
        ("sulfate", "sulfuric acid"),
        ("nitrate", "nitric acid"),
        ("phosphate", "phosphoric acid"),
        ("succinate", "succinic acid"),
        ("malonate", "malonic acid"),
        ("tartrate", "tartaric acid"),
        ("citrate", "citric acid"),
        ("oxalate", "oxalic acid"),
        ("ethanedioate", "oxalic acid"),
        ("butanedioate", "succinic acid"),
        ("perchlorate", "perchloric acid"),
        ("(z)-2-butenedioate", "maleic acid"),
        ("(2z)-2-butenedioate", "maleic acid"),
        ("(2z)-but-2-enedioate", "maleic acid"),
        ("(e)-2-butenedioate", "fumaric acid"),
        ("(2e)-2-butenedioate", "fumaric acid"),
        ("(2e)-but-2-enedioate", "fumaric acid"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `… ethanedioate (1:1)`
    let lo = lo.strip_suffix(" (1:1)").unwrap_or(&lo);
    if t.contains(';') || ["onia", "ium", "onio"].iter().any(|x| lo.contains(x)) || !["amin", "amid", "az", "pyr", "piper", "morph", "indol", "quin"].iter().any(|x| lo.contains(x)) {
        return n;
    }
    let mut depth = 0i32;
    let mut cuts = Vec::new();
    for (i, c) in lo.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => cuts.push(i),
            _ => {}
        }
    }
    let [a, b] = cuts[..] else { return n };
    let (alkyl, ester) = (&lo[..a], &lo[a + 1..b]);
    if !(alkyl.ends_with("yl") || alkyl.ends_with("yl)") || alkyl.ends_with("yl]")) || !ester.ends_with("ate") || ACIDS.iter().any(|(x, _)| *x == ester) {
        return n;
    }
    let Some(&(_, acid)) = ACIDS.iter().find(|(x, _)| lo[b + 1..] == **x) else { return n };
    assemble(&n, &[Piece::Src(0..b), Piece::Lit(";", b), Piece::Lit(acid, b + 1)])
}

/// ChemBridge 系の飽和環名: `azaperhydroepinyl` → `azepanyl`, `1,3-thiazaperhydroin-4-one` →
/// `1,3-thiazinan-4-one`。縮合環の中 (`benzo[e]1,4-thiazaperhydroin-3-one`) では水素が別に書いてあるので
/// 不飽和の名前 (`1,4-thiazin`) にする。
pub(super) fn aza_perhydro(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if !lo.contains("azaperhydro") {
        return n;
    }
    let b = lo.as_bytes();
    let mut ps = Vec::new();
    let mut done = 0;
    for (i, _) in lo.match_indices("azaperhydro") {
        let e = i + "azaperhydro".len();
        let Some((ring, len)) = [("epin", "ep"), ("ocin", "oc"), ("in", "in")].into_iter().find(|(x, _)| lo[e..].starts_with(x)).map(|(x, y)| (y, x.len())) else { continue };
        // 前のヘテロ原子の接頭辞とロカントを飛ばして `]` があれば縮合環
        let mut k = i;
        while k > 0 && b[k - 1].is_ascii_lowercase() {
            k -= 1;
        }
        let word = &lo[k..i];
        while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'-' | b'\'')) {
            k -= 1;
        }
        let hetero = ["", "di", "tri", "tetra", "ox", "thi", "oxadi", "thiadi", "oxatri", "thiatri"];
        let end = e + len;
        // `[1,2-a]1,3-diazaperhydroine`, `[f]…` は縮合の角括弧。`[(…)sulfonyl]azaperhydroepine` は置換基
        let fusion = k > 0 && b[k - 1] == b']' && {
            let open = lo[..k - 1].rfind('[').map_or(0, |x| x + 1);
            let inner = &lo[open..k - 1];
            !inner.is_empty()
                && inner.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, ',' | '-' | '\''))
                && inner.chars().filter(char::is_ascii_lowercase).count() <= 3
        };
        let fused = fusion || lo[end..].starts_with("o[");
        let new = match (hetero.contains(&word), fused, ring) {
            (true, false, "in") if word.is_empty() => "piperidin",
            (true, true, "in") if word.is_empty() => "pyridin",
            (_, false, "in") => "azinan",
            (_, false, "ep") => "azepan",
            (_, false, _) => "azocan",
            (_, true, "in") => "azin",
            (_, true, "ep") => "azepin",
            (_, true, _) => "azocin",
        };
        ps.push(Piece::Src(done..i));
        ps.push(Piece::Lit(new, i));
        done = end;
        // `-ane` の語尾の e は `azepane` / `piperidine` のままでよい
    }
    if done == 0 {
        return n;
    }
    ps.push(Piece::Src(done..lo.len()));
    assemble(&n, &ps)
}

/// 置換基の環に付けた ' を外す: `(5'-cyano-2'-pyridyl)` → `(5-cyano-2-pyridyl)`,
/// `(5'-methylfuran-2'-yl)` → `(5-methylfuran-2-yl)`。
pub(super) fn primed_ring_substituent(n: Normalized) -> Normalized {
    const OLD: &[&str] = &[
        "pyridyl", "thienyl", "furyl", "naphthyl", "pyrimidinyl", "imidazolyl", "indolyl", "quinolyl", "quinolinyl", "piperidyl", "piperidinyl", "pyridinyl", "thiazolyl",
        "oxazolyl", "isoxazolyl", "pyrazolyl", "triazolyl", "tetrazolyl", "pyrrolyl", "pyrrolidinyl", "piperazinyl", "morpholinyl", "benzimidazolyl", "benzothiazolyl", "benzoxazolyl",
        "benzofuranyl", "benzothienyl", "furfuryl", "pyrazinyl", "pyridazinyl", "isoquinolyl", "adamantyl", "cyclohexenyl",
    ];
    const NEW: &[&str] = &[
        "pyridin", "thiophen", "furan", "naphthalen", "pyrimidin", "imidazol", "indol", "quinolin", "thiazol", "oxazol", "isoxazol", "pyrazol", "triazol", "tetrazol", "pyrrol", "pyrazin",
        "pyridazin", "piperidin", "piperazin", "pyrrolidin", "benzimidazol", "benzofuran", "benzothiophen",
    ];
    let lo = n.text.to_ascii_lowercase();
    if !lo.contains("'-") {
        return n;
    }
    let b = lo.as_bytes();
    let mut drop: Vec<usize> = Vec::new();
    for (i, _) in lo.match_indices("'-") {
        // 1 桁か 2 桁の番号に ' が 1 つ
        let st = lo[..i].trim_end_matches(|c: char| c.is_ascii_digit()).len();
        if st == i || i - st > 2 || st > 0 && !matches!(b[st - 1], b'(' | b'[' | b'{' | b'-') {
            continue;
        }
        let rest = &lo[i + 2..];
        let old = OLD.iter().any(|r| rest.starts_with(r));
        let new = rest.starts_with("yl") && {
            let w = lo[..st].trim_end_matches('-');
            NEW.iter().any(|r| w.ends_with(r) && !["bi", "ter", "di"].iter().any(|x| w[..w.len() - r.len()].ends_with(x) && !w[..w.len() - r.len()].ends_with("carbi")))
        };
        if !old && !new {
            continue;
        }
        // 囲む括弧
        let mut depth = 0i32;
        let open = (0..st).rev().find(|&k| match b[k] {
            b')' | b']' | b'}' => {
                depth += 1;
                false
            }
            b'(' | b'[' | b'{' if depth == 0 => true,
            b'(' | b'[' | b'{' => {
                depth -= 1;
                false
            }
            _ => false,
        });
        let Some(open) = open else { continue };
        let mut depth = 0i32;
        let close = (i..b.len()).find(|&k| match b[k] {
            b'(' | b'[' | b'{' => {
                depth += 1;
                false
            }
            b')' | b']' | b'}' if depth == 0 => true,
            b')' | b']' | b'}' => {
                depth -= 1;
                false
            }
            _ => false,
        });
        let Some(close) = close else { continue };
        let group = &lo[open + 1..close];
        // 深さ 0 の番号が全部 ' 付きのときだけ。環集合・スピロ環の ' は本物
        if group.contains("spiro") || group.contains("bi") && !group.contains("bis") || group.contains("''") || group.contains("ter") && !group.contains("tert") {
            continue;
        }
        let mut depth = 0i32;
        let mut mine: Vec<usize> = Vec::new();
        let mut ok = true;
        let mut k = open + 1;
        while k < close {
            match b[k] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                c if c.is_ascii_digit() && depth == 0 && (k == open + 1 || matches!(b[k - 1], b'-' | b',')) => {
                    while k < close && b[k].is_ascii_digit() {
                        k += 1;
                    }
                    if b[k] == b'\'' {
                        mine.push(k);
                    } else if matches!(b[k], b'-' | b',') {
                        ok = false;
                    }
                    continue;
                }
                _ => {}
            }
            k += 1;
        }
        if ok {
            drop.extend(mine);
        }
    }
    if drop.is_empty() {
        return n;
    }
    drop.sort();
    drop.dedup();
    let mut ps = Vec::new();
    let mut last = 0;
    for d in drop {
        ps.push(Piece::Src(last..d));
        last = d + 1;
    }
    ps.push(Piece::Src(last..lo.len()));
    assemble(&n, &ps)
}

/// `benzyl trichloroacetimidate` → `… trichloroethanimidate`。エステルの語が前にあるときだけ
/// (`Ethyl-N-phenylacetimidate` を陰イオンに読まない)。
pub(super) fn acetimidate(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if !lo.contains("imidate") {
        return n;
    }
    let mut ps = Vec::new();
    let mut done = 0;
    for (from, to) in [("acetimidate", "ethanimidate"), ("propionimidate", "propanimidate"), ("butyrimidate", "butanimidate")] {
        if let Some(i) = lo.find(from) {
            // 直前の語が `…yl` で終わる
            let w = lo[..i].rfind(' ').map_or("", |s| lo[..s].trim_end());
            if !(w.ends_with("yl") || w.ends_with("yl)") || w.ends_with("yl]")) || lo[..i].ends_with("thio") {
                continue;
            }
            // `N-benzoyl-1-adamantylacetimidate`, `N-tosylphenylacetimidate`: 後ろの基は酢酸の 2 位で、
            // N に付けて読むと誤り
            let acid = &lo[lo[..i].rfind(' ').map_or(0, |s| s + 1)..i];
            if acid.starts_with("n-(") && acid.ends_with("yl") || acid.starts_with("n-") && acid.matches("yl").count() > 1 && acid.ends_with("yl") {
                continue;
            }
            ps.push(Piece::Src(done..i));
            ps.push(Piece::Lit(to, i));
            done = i + from.len();
            break;
        }
    }
    if done == 0 {
        return n;
    }
    ps.push(Piece::Src(done..lo.len()));
    assemble(&n, &ps)
}

/// `potassium (4-methoxyphenyl)trifluoroborate` → `potassium;trifluoro(4-methoxyphenyl)boranuide`。
pub(super) fn trifluoroborate_salt(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let body = lo.strip_suffix("(1-)").unwrap_or(&lo);
    let Some((k, lit)) = [("trifluoroborate", "trifluoro("), ("triphenylborate", "triphenyl(")]
        .into_iter()
        .find_map(|(w, lit)| Some((body.strip_suffix(w)?.trim_end_matches('-').len(), lit)))
    else {
        return n;
    };
    if t.contains(';') {
        return n;
    }
    // 深さ 0 の最後の空白の前が陽イオン
    let mut depth = 0i32;
    let mut cut = None;
    for (i, c) in lo[..k].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => cut = Some(i),
            _ => {}
        }
    }
    let s = cut.map_or(0, |i| i + 1);
    let core = &lo[s..k];
    // `5-fluoropyridine-2-trifluoroborate` → 5-fluoropyridin-2-yl
    let digits = core.len() - core.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    let ane = digits > 0 && core[..core.len() - digits].ends_with("e-");
    if depth != 0 || !ane && core != "cyano" && !["yl", "yl)", "yl]"].iter().any(|x| core.ends_with(x)) {
        return n;
    }
    let mut ps = Vec::new();
    if let Some(i) = cut {
        ps.push(Piece::Src(0..i));
        ps.push(Piece::Lit(";", i));
    }
    ps.push(Piece::Lit(lit, s));
    if ane {
        let e = k - digits - 2;
        ps.extend([Piece::Src(s..e), Piece::Src(e + 1..k), Piece::Lit("-yl", k)]);
    } else {
        ps.push(Piece::Src(s..k));
    }
    ps.push(Piece::Lit(")boranuide", k));
    assemble(&n, &ps)
}

/// `Dimethylamine, hydrochloride`, `Ethyl 4-(...)piperazine-1-carboxylate, dihydrochloride`: 倒置のない名前の後の
/// `, 付加塩` はただの付加塩 (`, ` を空白に)
pub(super) fn comma_addition_salt(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.rfind(", ") else { return n };
    let tail = &lo[k + 2..];
    let salts = ["hydrochloride", "monohydrochloride", "dihydrochloride", "trihydrochloride", "hydrobromide", "monohydrobromide", "dihydrobromide", "hydroiodide", "hydrofluoride"];
    if !salts.contains(&tail) {
        return n;
    }
    // 頭の部分に深さ 0 の `, ` がない (CAS の倒置名は uninvert が読む)
    let mut depth = 0i32;
    let hb = &lo.as_bytes()[..k];
    for (i, &c) in hb.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && hb.get(i + 1) == Some(&b' ') => return n,
            _ => {}
        }
    }
    if depth != 0 || lo[..k].ends_with('-') {
        return n;
    }
    assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())])
}

/// 試薬の溶液の表示 `tert-Butylzinc bromide solution`, `quinolin-2-ylzinc bromide, 0.25 M in THF` を落とす
pub(super) fn reagent_solution(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // `, 0.50 M in THF`, `, 0.5M in THF`, ` 0.32M in THF` (その後ろの説明も)
    for (i, _) in lo.match_indices(' ') {
        let tail = &lo[i + 1..];
        let mut it = tail.split(' ');
        let Some(w) = it.next() else { continue };
        let (num, m_glued) = match w.strip_suffix('m') {
            Some(x) => (x, true),
            None => (w, false),
        };
        if num.is_empty() || !num.bytes().all(|c| c.is_ascii_digit() || c == b'.') || !num.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let ok = if m_glued { it.next() == Some("in") } else { it.next() == Some("m") && it.next() == Some("in") };
        if ok && it.next().is_some() {
            let cut = if lo[..i].ends_with(',') { i - 1 } else { i };
            return reagent_solution(assemble(&n, &[Piece::Src(0..cut)]));
        }
    }
    if let Some(head) = lo.strip_suffix(" solution") {
        if head.contains(' ') {
            return assemble(&n, &[Piece::Src(0..head.len())]);
        }
    }
    n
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
            // 後ろに語が続くときだけ (`Cobaltic cation` も)。`chromic acid` は酸の名前
            if en < lo.len() && !lo[en..].trim_start().starts_with("acid") {
                return metal_ic_ous(assemble(&n, &[Piece::Src(0..st), Piece::Lit(to, st), Piece::Src(en..n.text.len())]));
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
    let pieces = [Piece::Src(0..c), Piece::Src(c + 1..t.len())];
    assemble(&n, &pieces)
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
            return assemble(&n, &[Piece::Src(0..k), Piece::Lit(";", k), Piece::Src(k + pat.len()..t.len())]);
        }
    }
    n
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
            return kis_components(assemble(&n, &[Piece::Src(0..a), Piece::Lit(&rep, a), Piece::Src(z..t.len())]));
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
            return drop_one_to_one(assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())]));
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
    // (`gallium triiodide` は金属の塩。1 価の `potassium triiodide` は I3-)
    let metal = t.split_once(' ').is_some_and(|(h, _)| {
        let h = h.to_ascii_lowercase();
        crate::lexicon::rings::is_bare_metal(&h) && !matches!(h.as_str(), "sodium" | "potassium" | "rubidium" | "cesium" | "thallium")
    });
    for pat in ["ium, triiodide", "ium triiodide"] {
        if metal {
            break;
        }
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
    drop_one_to_one(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 6..t.len())]))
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
        return replace_hits(n, &t, vec![(start, j, rep)]);
    }
    n
}

/// 末尾の ` (salt)`: `..., oxalate (1:1) (salt)`, `... monomethanesulfonate (salt)` (CAS)。塩であることの注記だけ
pub(super) fn trailing_salt_note(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.strip_suffix(" (salt)").map(str::len) else { return n };
    replace_hits(n, &t, vec![(k, t.len(), String::new())])
}
