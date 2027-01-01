//! プロスタグランジンの記号名 `15-keto-13,14-dihydro-prostaglandin F2alpha isopropyl ester` を、
//! 母体 prostane の体系名 `(…)-9,11-dihydroxy-15-oxoprosta-5-en-1-oic acid isopropyl ester` に直す。
//! `5,13-prostadienoic acid` などの古い書き方も `prosta-5,13-dien-1-oic acid` にする。

use super::*;
use std::collections::BTreeMap;

/// 環の型: (9 位, 11 位, 環の二重結合, 橋)
fn ring(c: char) -> Option<(&'static str, &'static str, &'static str, &'static str)> {
    Some(match c {
        'a' => ("oxo", "", "10", ""),
        'b' => ("oxo", "", "8(12)", ""),
        'c' => ("oxo", "", "11", ""),
        'd' => ("hydroxy", "oxo", "", ""),
        'e' => ("oxo", "hydroxy", "", ""),
        'f' => ("hydroxy", "hydroxy", "", ""),
        'g' | 'h' => ("", "", "", "9,11-epidioxy"),
        'i' => ("", "hydroxy", "", "6,9-epoxy"),
        'j' => ("", "oxo", "9", ""),
        'k' => ("oxo", "oxo", "", ""),
        _ => return None,
    })
}

#[derive(Default)]
struct Pg {
    /// 置換基: 位置 → 名前
    subs: BTreeMap<u32, Vec<String>>,
    /// 二重結合: 始まり → 書く位置番号
    ene: BTreeMap<u32, &'static str>,
    desc: BTreeMap<u32, String>,
    nor: String,
}

fn strip<'a>(t: &'a str, pre: &[&str]) -> Option<&'a str> {
    pre.iter().find_map(|p| t.strip_prefix(p))
}

impl Pg {
    fn has(&self, l: u32, s: &str) -> bool {
        self.subs.get(&l).is_some_and(|v| v.iter().any(|x| x == s))
    }

    fn flip(&mut self, l: u32) -> Option<()> {
        let d = self.desc.get_mut(&l)?;
        *d = match d.as_str() {
            "alpha" => "beta",
            "beta" => "alpha",
            "R" => "S",
            _ => "R",
        }
        .into();
        Some(())
    }

    /// 接頭の修飾を前から読む。全部読めなければ None。
    fn modify(&mut self, pre: &str) -> Option<()> {
        let mut t = pre.trim_matches(['-', ' ']);
        while !t.is_empty() {
            // `delta12,14`: 鎖の二重結合の移動
            if let Some(r) = strip(t, &["delta(12,14)", "delta12,14", "delta(12),14"]) {
                self.ene.remove(&13)?;
                for (l, s) in [(12, "12"), (14, "14")] {
                    self.ene.insert(l, s);
                    self.desc.insert(l, "E".into());
                }
                self.desc.remove(&13);
                t = r.trim_start_matches(['-', ' ']);
                continue;
            }
            if let Some(r) = strip(t, &["delta(12)", "delta12"]) {
                self.ene.remove(&13)?;
                self.desc.remove(&13);
                self.ene.insert(12, "12");
                self.desc.insert(12, "E".into());
                t = r.trim_start_matches(['-', ' ']);
                continue;
            }
            if let Some(r) = t.strip_prefix("1a,1b-dihomo") {
                self.nor = "1a,1b-dihomo".into();
                t = r.trim_start_matches(['-', ' ']);
                continue;
            }
            // 位置番号と立体
            let e = t.find(|c: char| !(c.is_ascii_digit() || c == ','))?;
            let locs: Vec<u32> = t[..e].split(',').map(str::parse).collect::<Result<_, _>>().ok()?;
            let mut r = &t[e..];
            let mut given = None;
            for (p, d) in [("(r)", "R"), ("(s)", "S"), ("r-", "R"), ("s-", "S"), ("alpha", "alpha"), ("beta", "beta"), ("-(r)-", "R"), ("-(s)-", "S")] {
                if let Some(x) = r.strip_prefix(p) {
                    given = Some(d);
                    r = x;
                    break;
                }
            }
            let r = r.trim_start_matches(['-', ' ']);
            let &[l, ..] = locs.as_slice() else { return None };
            if let Some(d) = given {
                // `15(R)-15-methyl`, `15(R)-prostaglandin`
                if locs.len() != 1 || !(8..=19).contains(&l) {
                    return None;
                }
                if l == 15 || (8..=12).contains(&l) && matches!(d, "alpha" | "beta") || l == 19 {
                    self.desc.insert(l, d.into());
                } else {
                    return None;
                }
                // `15(R),19(R)-hydroxy`: 15 位は天然の位置の OH
                if let Some(x) = r.strip_prefix(',').filter(|_| l == 15) {
                    t = x;
                    continue;
                }
                if r.starts_with(|c: char| c.is_ascii_digit()) || r.is_empty() {
                    t = r;
                    continue;
                }
            }
            let words: &[(&str, &str)] = &[
                ("dihydro", "dihydro"), ("deoxy", "deoxy"), ("desoxy", "deoxy"), ("keto", "oxo"), ("oxo", "oxo"), ("dehydro", "oxo"), ("epi", "epi"), ("iso", "epi"),
                ("trifluoromethyl", "trifluoromethyl"), ("dimethyl", "methyl"), ("methyl", "methyl"), ("difluoro", "fluoro"), ("fluoro", "fluoro"), ("hydroxy", "hydroxy"), ("trans", "trans"), ("aza", "aza"), ("thia", "thia"), ("oxa", "oxa"), ("homo", "homo"), ("dihomo", "homo"), ("methylene", "methylidene"),
                ("bisdeoxy", "deoxy"), ("dideoxy", "deoxy"), ("hydroperoxy", "hydroperoxy"), ("diketo", "oxo"), ("bromo", "bromo"), ("chloro", "chloro"), ("ethyl", "ethyl"), ("acetyl", "acetyloxy"), ("methoxy", "methoxy"),
                ("phenyl", "phenyl"), ("cyclohexyl", "cyclohexyl"), ("phenoxy", "phenoxy"), ("(3-chlorophenoxy)", "(3-chlorophenoxy)"), ("dinor", "nor"), ("di-nor", "nor"), ("trinor", "nor"), ("tetranor", "nor"),
            ];
            let (w, kind) = words.iter().find(|w| r.starts_with(w.0))?;
            let n = if w.starts_with("di") && *kind != "dihydro" { 2 } else { 1 };
            if *kind == "acetyloxy" && locs.iter().any(|&l| !self.has(l, "hydroxy")) {
                return None;
            }
            t = r[w.len()..].trim_start_matches(['-', ' ']);
            match *kind {
                "dihydro" => {
                    let [a, b] = locs[..] else { return None };
                    (b == a + 1).then_some(())?;
                    self.ene.remove(&a)?;
                    self.desc.remove(&a);
                }
                "deoxy" => {
                    for l in locs {
                        let v = self.subs.get_mut(&l)?;
                        let k = v.iter().position(|x| x == "hydroxy" || x == "oxo")?;
                        v.remove(k);
                        self.desc.remove(&l);
                    }
                }
                "oxo" => {
                    for l in locs {
                        if let Some(v) = self.subs.get_mut(&l) {
                            v.retain(|x| x != "hydroxy");
                        } else if *w == "dehydro" {
                            return None;
                        }
                        self.desc.remove(&l);
                        self.subs.entry(l).or_default().push("oxo".into());
                    }
                }
                "trans" => {
                    for l in locs {
                        *self.desc.get_mut(&l).filter(|d| *d == "Z")? = "E".into();
                    }
                }
                "epi" => {
                    for l in locs {
                        match l {
                            8 | 12 => {
                                self.desc.insert(l, if l == 8 { "beta" } else { "alpha" }.into());
                            }
                            _ => self.flip(l)?,
                        }
                    }
                }
                "aza" | "thia" | "oxa" => {
                    (locs.len() == 1).then_some(())?;
                    if *kind == "aza" {
                        self.desc.remove(&l);
                    }
                    self.nor = format!("{}{l}-{kind}-", self.nor);
                }
                "nor" => self.nor = format!("{}-{}", locs.iter().map(u32::to_string).collect::<Vec<_>>().join(","), ["", "", "dinor", "trinor", "tetranor"].get(locs.len())?),
                _ => {
                    if locs.len() != n {
                        return None;
                    }
                    // ω 鎖の末端の基: `17-phenyl trinor`, `16-phenoxy tetranor`
                    if let Some(x) = strip(t, &["trinor", "tetranor"]) {
                        let (from, m) = if l == 17 { (18, "trinor") } else if l == 16 { (17, "tetranor") } else { return None };
                        if !t.starts_with(m) {
                            return None;
                        }
                        self.nor = format!("{}-{m}", (from..=20).map(|x: u32| x.to_string()).collect::<Vec<_>>().join(","));
                        t = x.trim_start_matches(['-', ' ']);
                    }
                    for l in locs {
                        if *kind == "acetyloxy" || *kind == "hydroperoxy" && self.has(l, "hydroxy") {
                            self.subs.get_mut(&l)?.clear();
                        }
                        self.subs.entry(l).or_default().push(kind.to_string());
                    }
                }
            }
        }
        Some(())
    }
}

fn symbol(lo: &str) -> Option<String> {
    let k = lo.find("prostaglandin")?;
    let mut r = &lo[k + 13..];
    r = r.strip_prefix('e').filter(|x| x.starts_with([' ', '-'])).unwrap_or(r).trim_start_matches([' ', '-']);
    let c = r.chars().next()?;
    let (r9, r11, db, bridge) = ring(c)?;
    r = &r[1..];
    let (series, rest) = [("(1)", 1), ("(2)", 2), ("(3)", 3), ("1", 1), ("2", 2), ("3", 3)].iter().find_map(|(p, n)| r.strip_prefix(p).map(|x| (*n, x)))?;
    r = rest;
    let mut g = None;
    let bare = r.trim_start_matches([' ', '-']);
    for (w, v) in [("alpha", "alpha"), ("beta", "beta"), ("|a", "alpha"), ("a", "alpha"), ("b", "beta")] {
        if let Some(x) = bare.strip_prefix(w) {
            if c == 'f' && !x.starts_with(|c: char| c.is_ascii_alphabetic()) {
                g = Some(v);
                r = x;
                break;
            }
        }
    }
    let mut p = Pg::default();
    for (l, s) in [(9, r9), (11, r11)] {
        if !s.is_empty() {
            p.subs.insert(l, vec![s.into()]);
            if s == "hydroxy" {
                p.desc.insert(l, "alpha".into());
            }
        }
    }
    if c == 'f' {
        match g {
            Some(g) => p.desc.insert(9, g.into()),
            None => p.desc.remove(&9),
        };
    }
    if !bridge.is_empty() {
        p.desc.insert(9, "alpha".into());
        p.desc.insert(11, "alpha".into());
    }
    p.subs.insert(15, vec![if c == 'g' { "hydroperoxy" } else { "hydroxy" }.into()]);
    p.desc.insert(15, "S".into());
    p.ene.insert(13, "13");
    p.desc.insert(13, "E".into());
    if series >= 2 {
        p.ene.insert(5, "5");
        p.desc.insert(5, "Z".into());
    }
    if series == 3 {
        p.ene.insert(17, "17");
        p.desc.insert(17, "Z".into());
    }
    if !db.is_empty() {
        p.ene.insert(db.trim_end_matches("(12)").parse().ok()?, db);
    }
    let pre = lo[..k].trim_end_matches(['-', ' ']);
    let explicit15 = pre.contains("15(r)") || pre.contains("15(s)") || pre.contains("15r-") || pre.contains("15s-");
    p.modify(pre)?;
    if p.subs.values().any(Vec::is_empty) {
        p.subs.retain(|_, v| !v.is_empty());
    }
    // CIP の順位: 16 位に炭素以外か 2 つの基、または 13,14-ジヒドロの 17-アリールでは C16 の側が上になり記号が逆
    let heavy16 = p.subs.get(&16).is_some_and(|v| v.len() > 1 || v.iter().any(|x| x == "phenoxy" || x == "(3-chlorophenoxy)" || x == "fluoro" || x == "hydroxy"));
    let aryl17 = !p.ene.contains_key(&13) && !p.ene.contains_key(&12) && p.has(17, "phenyl");
    if !explicit15 && (heavy16 || aryl17) && p.desc.contains_key(&15) {
        p.flip(15)?;
    }
    // 重水素標識の決まった位置 (`-d4` = 3,3,4,4、`-d9` = 17,17,18,18,19,19,20,20,20)
    let mut pre: Vec<String> = Vec::new();
    let r = match [("-d4", "3,3,4,4-tetradeuterio"), ("-d9", "17,17,18,18,19,19,20,20,20-nonadeuterio")].iter().find_map(|(d, w)| r.strip_prefix(d).map(|x| (w, x))) {
        Some((w, x)) if !x.starts_with(|c: char| c.is_ascii_alphanumeric()) && p.nor.is_empty() => {
            pre.push(w.to_string());
            x
        }
        _ => r,
    };
    let mut by: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    for (l, v) in &p.subs {
        for s in v {
            by.entry(s).or_default().push(*l);
        }
    }
    if !bridge.is_empty() {
        pre.push(bridge.into());
    }
    for (s, v) in by {
        let m = ["", "", "di", "tri", "tetra"].get(v.len())?;
        pre.push(format!("{}-{m}{s}", v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")));
    }
    if !p.nor.is_empty() {
        pre.push(p.nor.trim_end_matches('-').into());
    }
    let en = match p.ene.len() {
        0 => "prostan".to_string(),
        n => format!("prosta-{}-{}en", p.ene.values().copied().collect::<Vec<_>>().join(","), ["", "", "di", "tri", "tetra", "penta"].get(n)?),
    };
    let d: Vec<String> = p.desc.iter().map(|(l, s)| format!("{l}{s}")).collect();
    let core = format!("({})-{}{en}", d.join(","), pre.join("-"));
    let tail = r.trim().trim_matches(['(', ')']);
    let tail = if r.trim() == "(1-)" { "(1-)" } else { tail };
    let acid = |w: &str| Some(format!("{core}-1-oic acid{w}"));
    let amide = |w: &str| core.split_once(")-").map(|(a, b)| format!("{a})-{w}{b}-1-amide"));
    match tail {
        "" => acid(""),
        "(1-)" | " anion" => Some(format!("{core}-1-oate")),
        "alcohol methyl ether" => {
            let (a, b) = core.split_once(")-")?;
            Some(format!("{a})-1-methoxy-{b}e"))
        }
        "sodium salt" => Some(format!("sodium {core}-1-oate")),
        "-1-alcohol" | "alcohol" | "1-alcohol" => Some(format!("{core}-1-ol")),
        "ethanolamide" | "ethanolamine amide" | "ethanol amide" => amide("N-(2-hydroxyethyl)-"),
        "serinol amide" => amide("N-(1,3-dihydroxypropan-2-yl)-"),
        "amide" | "carboxamide" => amide(""),
        "cyclopropyl methyl amide" => amide("N-(cyclopropylmethyl)-"),
        _ => {
            let (g, k) = tail.strip_suffix("ester").map(|g| (g, "ester")).or_else(|| tail.strip_suffix("amide").map(|g| (g, "amide")))?;
            let g = g.trim_end_matches([' ', '-']);
            if !g.ends_with("yl") || g.contains([' ', ';']) {
                return None;
            }
            let g = g.strip_prefix("n-").unwrap_or(g);
            match (k, g.strip_prefix("di")) {
                ("ester", _) => acid(&format!(" {g} ester")),
                (_, Some(x)) => amide(&format!("N,N-di{x}-")),
                _ => amide(&format!("N-{g}-")),
            }
        }
    }
}

/// 記号名と `prostadienoic acid`。
pub(super) fn prostaglandins(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("prosta") || lo.contains(';') {
        return n;
    }
    if lo.contains("prostaglandin") {
        return match symbol(&lo) {
            Some(x) => assemble(&n, &[Piece::Lit(&x, 0)]),
            None => n,
        };
    }
    // `5,13-prostadienoic acid`, `9-oxoprosta-5,13-dienoic acid`, `prostanoic acid`
    let mut moved = String::new();
    let mut pieces = Vec::new();
    let mut last = 0;
    for (w, m) in [("prostanoic acid", "an"), ("prostanoate", "an"), ("prostanol", "an"), ("prostaenoic acid", "en"), ("prostadienoic acid", "dien"), ("prostatrienoic acid", "trien"), ("prostatetraenoic acid", "tetraen"), ("prostadienoate", "dien"), ("prostatrienoate", "trien")] {
        let Some(i) = lo.find(w) else { continue };
        let end = ["oic acid", "oate", "ol"].iter().find(|e| w.ends_with(**e)).copied().unwrap_or("");
        if m == "an" {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("prostan-1-", i));
        } else {
            // 直前の位置番号 `5,13-` を中に移す
            let b = lo.as_bytes();
            let mut s = i.saturating_sub(1);
            if i == 0 || b[s] != b'-' {
                return n;
            }
            while s > 0 && (b[s - 1].is_ascii_digit() || matches!(b[s - 1], b',' | b'(' | b')') && (b[s - 1] != b')' || b[s - 2].is_ascii_digit())) {
                s -= 1;
            }
            let l = lo[s..i - 1].trim_start_matches([',', ')']);
            if l.is_empty() {
                return n;
            }
            let s = i - 1 - l.len();
            moved = format!("{}prosta-{l}-{m}-1-{end}{}", &t[..s], &t[i + w.len()..]);
            break;
        }
        pieces.push(Piece::Src(i + w.len() - end.len()..i + w.len()));
        last = i + w.len();
        break;
    }
    if !moved.is_empty() {
        return assemble(&n, &[Piece::Lit(&moved, 0)]);
    }
    // `prosta-5,13-dienoic acid`
    if pieces.is_empty() {
        for w in ["enoic acid", "ienoic acid", "aenoic acid", "enoate", "ienoate"] {
            if let Some(i) = lo.find(w).filter(|&i| lo[..i].contains("prosta-")) {
                let k = i + w.find("oic").or_else(|| w.find("oate")).unwrap_or(0);
                pieces.push(Piece::Src(0..k));
                pieces.push(Piece::Lit("-1-", k));
                last = k;
                break;
            }
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}
