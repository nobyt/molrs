//! 多塩基酸の一部、または別々の基のエステル・アミド: `Pyrrolidine-1,2-dicarboxylic acid 1-tert-butyl ester`、
//! `… 1-benzylamide 2-[(2-ethyl-phenyl)-amide]`、`… 3-amide 5-methyl ester`。
//! 酸とそれぞれの基を別に読み、位置番号の付いたカルボキシ基に結ぶ。

use crate::cyclic::{absorb, remove, wrap};
use crate::structure::{Bond, BondOrder, Component, StereoDescriptor};
use crate::ParseResult;

fn nbrs(c: &Component, i: usize) -> Vec<(usize, BondOrder)> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
}

fn one(t: &str) -> Option<Component> {
    let [c] = <[Component; 1]>::try_from(crate::parse(t).ok()?.structure.components).ok()?;
    let clean = !c.stereo.iter().any(|s| matches!(s, StereoDescriptor::Unresolved { .. }));
    (c.count <= 1 && c.charge() == 0 && clean).then_some(c)
}

/// 括弧の外の空白とコンマで分ける。
fn words(t: &str) -> Option<Vec<&str>> {
    let (mut v, mut d, mut s) = (Vec::new(), 0i32, 0);
    for (i, c) in t.bytes().enumerate() {
        match c {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            b' ' if d == 0 => {
                v.push(&t[s..i]);
                s = i + 1;
            }
            _ => {}
        }
    }
    v.push(&t[s..]);
    (d == 0).then(|| v.into_iter().map(|w| w.trim_end_matches(',')).filter(|w| !w.is_empty()).collect())
}

/// 全体を囲む括弧を外す。
fn unwrap(mut t: &str) -> &str {
    loop {
        if !t.starts_with(['(', '[', '{']) || !t.ends_with([')', ']', '}']) {
            return t;
        }
        let mut d = 0;
        for (i, c) in t.bytes().enumerate() {
            match c {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => d -= 1,
                _ => {}
            }
            if d == 0 && i + 1 < t.len() {
                return t;
            }
        }
        t = &t[1..t.len() - 1];
    }
}

/// `methyl-(4-chloro-phenyl)`, `heptyl-methyl`: アミンの 1 つか 2 つの基。
fn groups(t: &str) -> Vec<&str> {
    let b = t.as_bytes();
    let mut d = 0;
    // `(2-ethyl-phenyl)`, `2-ethyl-benzyl` は 1 つの基
    if unwrap(t).len() != t.len() || t.starts_with(|c: char| c.is_ascii_digit()) {
        return vec![t];
    }
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            b'-' if d == 0 && i > 0 && i + 1 < b.len() => {
                let l = &t[..i];
                let whole = b[i - 1] == b')' || b[i - 1] == b']' || b[i - 1] == b'}';
                // `methoxy-methyl-amide` (Weinreb)
                if t[..i].eq_ignore_ascii_case("methoxy") && t[i + 1..].eq_ignore_ascii_case("methyl") {
                    return vec![&t[..i], &t[i + 1..]];
                }
                if (l.ends_with("yl") || whole) && (b[i + 1].is_ascii_alphabetic() || matches!(b[i + 1], b'(' | b'[' | b'{')) {
                    // `(4-chloro)-phenyl` のような接頭語の括弧は基ではない
                    if !whole || l.trim_end_matches([')', ']', '}']).ends_with("yl") {
                        return vec![&t[..i], &t[i + 1..]];
                    }
                }
            }
            _ => {}
        }
    }
    vec![t]
}

enum Part {
    Ester(Component),
    Amide(Option<Component>),
}

/// 基 1 つをギ酸のエステル・アミドとして読む。
fn part(body: &str, ester: bool) -> Option<Part> {
    if ester {
        let g = unwrap(body);
        return (g.ends_with("yl") || g.ends_with(')')).then(|| one(&format!("{g} formate"))).flatten().map(Part::Ester);
    }
    let g = unwrap(body).strip_suffix("amide")?.trim_end_matches('-');
    if g.is_empty() {
        return Some(Part::Amide(None));
    }
    if !(g.ends_with("yl") || g.ends_with("hydroxy") || g.ends_with("oxy") || g.ends_with([')', ']', '}'])) {
        return None;
    }
    // `diethylamide`
    if let Some(r) = g.strip_prefix("di").filter(|r| r.ends_with("yl") && r.bytes().all(|c| c.is_ascii_lowercase())) {
        return one(&format!("N,N-di{r}formamide")).map(|c| Part::Amide(Some(c)));
    }
    if let Some(r) = g.strip_prefix("bis") {
        return one(&format!("N,N-bis({})formamide", unwrap(r.trim_start_matches('-')))).map(|c| Part::Amide(Some(c)));
    }
    let names: Vec<String> = groups(g).into_iter().map(|x| format!("N-({})", unwrap(x))).collect();
    one(&format!("{}formamide", names.join("-"))).map(|c| Part::Amide(Some(c)))
}

/// 基の側のホルミル (炭素, 酸素, 結ぶ N か O)。
fn formyl(c: &Component, e: &str) -> Option<(usize, usize, usize)> {
    let mut hit = None;
    for i in 0..c.atoms.len() {
        if c.atoms[i].element != "C" || c.atoms[i].hydrogens != 1 {
            continue;
        }
        let nb = nbrs(c, i);
        let o = nb.iter().find(|n| n.1 == BondOrder::Double && c.atoms[n.0].element == "O");
        let x = nb.iter().find(|n| n.1 == BondOrder::Single && c.atoms[n.0].element == e);
        if let (Some(o), Some(x), 2) = (o, x, nb.len()) {
            if hit.replace((i, o.0, x.0)).is_some() {
                return None;
            }
        }
    }
    hit
}

/// 原子 `a` がカルボキシ基の炭素かスルホ基の硫黄なら (それ, OH)。
fn acid_oh(c: &Component, a: usize) -> Option<(usize, usize)> {
    let nb = nbrs(c, a);
    let keto = nb.iter().any(|n| n.1 == BondOrder::Double && c.atoms[n.0].element == "O");
    let oh = nb.iter().find(|n| n.1 == BondOrder::Single && c.atoms[n.0].element == "O" && c.atoms[n.0].hydrogens == 1)?.0;
    (keto && matches!(c.atoms[a].element.as_str(), "C" | "S")).then_some((a, oh))
}

/// C(=O)SH か C(=S)OH の (炭素, 二重結合の原子, H のある原子)。
fn thio_oh(c: &Component, a: usize) -> Option<(usize, usize, usize)> {
    let nb = nbrs(c, a);
    let chalc = |i: usize| matches!(c.atoms[i].element.as_str(), "O" | "S");
    let keto = nb.iter().find(|n| n.1 == BondOrder::Double && chalc(n.0))?.0;
    let oh = nb.iter().find(|n| n.1 == BondOrder::Single && chalc(n.0) && c.atoms[n.0].hydrogens == 1)?.0;
    (c.atoms[a].element == "C" && c.atoms[keto].element != c.atoms[oh].element).then_some((a, keto, oh))
}

/// 位置 `loc` のカルボキシ基 (炭素, OH)。
fn carboxyl(c: &Component, loc: &str) -> Option<(usize, usize)> {
    let at = c.atom_by_locant(loc)?;
    let acid = |a: usize| acid_oh(c, a);
    if let Some(x) = acid(at) {
        return Some(x);
    }
    let v: Vec<_> = nbrs(c, at).into_iter().filter_map(|n| acid(n.0)).collect();
    (v.len() == 1).then(|| v[0])
}

/// `X acid [cyclopentylcarbamoyl-(aryl)-methyl]-phenyl-amide`, `X acid tert-butyl-methyl-amide`: アミドの 2 つの基。
/// ふつうの読みは 1 つの基につなげてしまうので、先に読む。
pub(crate) fn parse_two_group_amide(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let lo = name.to_ascii_lowercase();
    let k = lo.find("ic acid")? + 7;
    let skip = lo[k..].len() - lo[k..].trim_start_matches([',', ' ']).len();
    // `… acid 2-isopropoxy-benzylamide`: 番号は環のもの
    let r = &lo[k..][skip..];
    if skip > 0 && r.ends_with("-benzylamide") && r.starts_with(|c: char| c.is_ascii_digit()) && !lo[..k].contains("di") {
        return single_amide(name, k);
    }
    let end = lo.strip_suffix("-amide").or_else(|| lo.strip_suffix(" amide"))?.len();
    let g = name.get(k + skip..end).filter(|_| skip > 0)?;
    let v = groups(g);
    let [a, b] = v[..] else { return None };
    if g.contains(' ') || !(unwrap(a).len() < a.len() || matches!(a.to_ascii_lowercase().as_str(), "tert-butyl" | "methoxy")) || !b.ends_with(|c: char| c == ')' || c == ']' || c == '}' || c == 'l') {
        return None;
    }
    single_amide(name, k)
}

/// 酸が 1 つの名前のアミド。
fn single_amide(name: &str, k: usize) -> Option<ParseResult> {
    let rest = name[k..].trim_start_matches(',').trim();
    let r = rest.strip_suffix("amide").or_else(|| rest.strip_suffix("Amide"))?.trim_end();
    if r.contains(' ') || r.is_empty() {
        return None;
    }
    let mut c = one(&name[..k])?;
    let mut all: Vec<_> = (0..c.atoms.len()).filter_map(|a| acid_oh(&c, a)).collect();
    // `piperazine-1-carbothioic acid …amide`: C(=S)N
    if name[..k].to_ascii_lowercase().ends_with("carbothioic acid") {
        let hit: Vec<_> = (0..c.atoms.len()).filter_map(|a| thio_oh(&c, a)).collect();
        let [(at, keto, oh)] = hit[..] else { return None };
        c.atoms[keto].element = "S".into();
        all = vec![(at, oh)];
    }
    let [(at, oh)] = all[..] else { return None };
    let x = match r.strip_prefix("N-") {
        Some(_) => one(&format!("{}formamide", r.trim_end_matches('-')))?,
        None => match part(&format!("{r}amide"), false)? {
            Part::Amide(Some(x)) => x,
            _ => return None,
        },
    };
    let gone = attach(&mut c, at, oh, x, "N")?;
    remove(&mut c, &gone);
    wrap(name, c)
}

/// ギ酸の誘導体として読んだ基を、酸の炭素に結ぶ。外す原子を返す。
fn attach(c: &mut Component, at: usize, oh: usize, mut x: Component, e: &str) -> Option<[usize; 3]> {
    let (f, o, link) = formyl(&x, e)?;
    x.locants.clear();
    let n = absorb(c, x);
    c.bonds.push(Bond { a: at, b: link + n, order: BondOrder::Single });
    Some([oh, f + n, o + n])
}

/// 酸の後ろに置換ヒドラジド: `benzeneacetic acid 2-[(aryl)methylene]hydrazide`。
pub(crate) fn parse_hydrazide(name: &str, early: bool) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let lo = name.to_ascii_lowercase();
    let k = lo.find("ic acid")? + 7;
    // `morpholin-4-yl-acetic acid (…)-hydrazide` は普通に読むと N-アセチルになる
    if early && !(lo[..k].ends_with("-acetic acid") && k > 12) {
        return None;
    }
    let rest = name[k..].trim_start_matches(',').trim();
    let g = rest[..rest.len().checked_sub(9)?].trim_end_matches(['-', ' ']);
    if !lo.ends_with("hydrazide") || g.is_empty() || g.contains(' ') || early && !g.starts_with(['(', '[', '{']) {
        return None;
    }
    let (at_n, g) = ["N'-", "2-", "N-", "1-"].iter().find_map(|p| Some((if matches!(*p, "N-" | "1-") { "N" } else { "N'" }, g.strip_prefix(p).filter(|g| g.starts_with(['(', '[', '{']))?))).unwrap_or(("N'", g));
    let mut c = one(&name[..k])?;
    let all: Vec<_> = (0..c.atoms.len()).filter_map(|a| acid_oh(&c, a)).collect();
    let [(at, oh)] = all[..] else { return None };
    let x = one(&format!("{at_n}-({})formohydrazide", unwrap(g)))?;
    let gone = attach(&mut c, at, oh, x, "N")?;
    remove(&mut c, &gone);
    wrap(name, c)
}

pub(crate) fn parse_polyacid(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let lo = name.to_ascii_lowercase();
    let k = lo.find("ic acid")? + 7;
    let rest = name[k..].trim_start_matches(',').trim();
    if rest.is_empty() || lo[..k].contains(' ') && lo[..k].matches(' ').count() > 1 {
        return None;
    }
    if rest.ends_with("amide") {
        if let Some(r) = single_amide(name, k) {
            return Some(r);
        }
    }
    if rest.ends_with("hydrazide") {
        if let Some(r) = parse_hydrazide(name, false) {
            return Some(r);
        }
    }
    let mut head = name[..k].to_string();
    // (位置番号, 基, エステルか)
    let mut items: Vec<(&str, &str, bool)> = Vec::new();
    let mut open = 0;
    for w in words(rest)? {
        let l = w.to_ascii_lowercase();
        if matches!(l.as_str(), "ester" | "diester") {
            if open == items.len() {
                return None;
            }
            for x in &mut items[open..] {
                x.2 = true;
            }
            open = items.len();
            continue;
        }
        // CAS の名前の後ろの立体
        if let Some(s) = l.strip_suffix('-').filter(|s| matches!(*s, "cis" | "trans") || s.starts_with('(') && s.ends_with(')') && s[1..s.len() - 1].chars().all(|c| c.is_ascii_digit() || "rsezab,".contains(c))) {
            if open != items.len() || items.is_empty() {
                return None;
            }
            head = format!("{}-{head}", &w[..s.len()]);
            continue;
        }
        // `bis-[(1-methyl-2-phenyl-ethyl)-amide]` だけ
        if let Some(r) = w.strip_prefix("bis") {
            let r = r.trim_start_matches('-');
            if !items.is_empty() || !r.starts_with(['[', '(', '{']) || !unwrap(r).ends_with("amide") {
                return None;
            }
            // `bis-(2-hydroxy-ethyl)-amide` は N,N-二置換
            items.push(("", if unwrap(r).len() == r.len() { w } else { r }, false));
            open = items.len();
            continue;
        }
        let n = w.find('-')?;
        let loc = &w[..n];
        if loc.is_empty() || !loc.bytes().all(|c| c.is_ascii_digit() || c == b'\'') || items.iter().any(|x| x.0 == loc) {
            return None;
        }
        let body = &w[n + 1..];
        let amide = unwrap(&body.to_ascii_lowercase()).ends_with("amide");
        if amide {
            if open != items.len() {
                return None;
            }
            items.push((loc, body, false));
            open = items.len();
        } else {
            items.push((loc, body, false));
        }
    }
    if items.is_empty() || open != items.len() || items.len() > 1 && items[0].0.is_empty() {
        return None;
    }
    let mut c = one(&head)?;
    let mut gone = Vec::new();
    let mut sites = Vec::new();
    for (loc, body, ester) in items {
        if loc.is_empty() {
            // `bis-[…amide]`: カルボキシ基がちょうど 2 つ。`bis-(…)-amide`: 酸が 1 つ
            let all: Vec<_> = (0..c.atoms.len()).filter_map(|a| acid_oh(&c, a)).collect();
            if all.len() != if body.starts_with("bis") { 1 } else { 2 } {
                return None;
            }
            sites.extend(all.into_iter().map(|x| (x, body, ester)));
        } else {
            sites.push((carboxyl(&c, loc)?, body, ester));
        }
    }
    for ((at, oh), body, ester) in sites {
        if gone.contains(&oh) {
            return None;
        }
        match part(body, ester)? {
            Part::Amide(None) => {
                c.atoms[oh].element = "N".into();
                c.atoms[oh].hydrogens = 2;
            }
            p => {
                let (x, e) = match p {
                    Part::Ester(x) => (x, "O"),
                    Part::Amide(x) => (x?, "N"),
                };
                gone.extend(attach(&mut c, at, oh, x, e)?);
            }
        }
    }
    remove(&mut c, &gone);
    wrap(name, c)
}
