//! 環状の酸エステルとアセタール: `Adenosine 3',5'-cyclic monophosphate`, CAS の
//! `Guanosine, cyclic 2',3'-(hydrogen phosphate)`, `1,2-Ethanediol, phenyl-, cyclic sulfite`,
//! `Cholestan-3-one, cyclic 1,2-ethanediyl acetal, (5alpha)-`, `..., cyclic 16,17-acetal with acetone`。
//! 母体を読み、2 つの OH (または C=O) を酸・アルデヒドの中心原子に結び付ける。

use crate::structure::{Atom, Bond, BondOrder, Component, StereoDescriptor};
use crate::ParseResult;

fn neighbours(c: &Component, i: usize) -> Vec<(usize, BondOrder)> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
}

/// 原子を取り除いて番号を詰める。
pub(crate) fn remove(c: &mut Component, gone: &[usize]) {
    let mut map = vec![None; c.atoms.len()];
    let mut k = 0;
    for (i, m) in map.iter_mut().enumerate() {
        if !gone.contains(&i) {
            *m = Some(k);
            k += 1;
        }
    }
    let mut i = 0;
    c.atoms.retain(|_| {
        i += 1;
        map[i - 1].is_some()
    });
    c.bonds.retain_mut(|b| match (map[b.a], map[b.b]) {
        (Some(x), Some(y)) => {
            (b.a, b.b) = (x, y);
            true
        }
        _ => false,
    });
    c.locants.retain_mut(|l| map[l.atom].map(|x| l.atom = x).is_some());
    c.stereo.retain_mut(|s| match s {
        StereoDescriptor::Tetrahedral { atom, .. } => map[*atom].map(|x| *atom = x).is_some(),
        StereoDescriptor::DoubleBond { a, b, .. } | StereoDescriptor::RingRelative { a, b, .. } => match (map[*a], map[*b]) {
            (Some(x), Some(y)) => {
                (*a, *b) = (x, y);
                true
            }
            _ => false,
        },
        StereoDescriptor::Spatial { atom, nbrs, .. } => {
            let ok = nbrs.iter().flatten().all(|&n| map[n].is_some());
            match (ok, map[*atom]) {
                (true, Some(x)) => {
                    *atom = x;
                    for n in nbrs.iter_mut().flatten() {
                        *n = map[*n].unwrap_or(*n);
                    }
                    true
                }
                _ => false,
            }
        }
        StereoDescriptor::Unresolved { .. } => true,
    });
}

/// 番号の付いた原子 (糖の番号は母体でない側にもあるので、1 つに決まるときだけ)。
fn located(c: &Component, loc: &str) -> Option<usize> {
    if let Some(a) = c.atom_by_locant(loc) {
        return Some(a);
    }
    let mut at: Vec<usize> = c.locants.iter().filter(|l| l.label == loc).map(|l| l.atom).collect();
    at.sort();
    at.dedup();
    (at.len() == 1).then(|| at[0])
}

/// その炭素の OH (`2',5'` の番号が O に付いた母体もある)。
fn hydroxyl(c: &Component, a: usize) -> Option<usize> {
    let is = |x: usize| c.atoms[x].element == "O" && c.atoms[x].hydrogens == 1 && c.atoms[x].charge == 0;
    if is(a) {
        return Some(a);
    }
    neighbours(c, a).into_iter().find(|&(x, o)| o == BondOrder::Single && is(x)).map(|x| x.0)
}

/// 番号がないときの OH: アルコール・フェノール・酸の OH が全部で `n` 個。
fn all_hydroxyls(c: &Component, n: usize) -> Option<Vec<usize>> {
    let v: Vec<usize> = (0..c.atoms.len()).filter(|&a| c.atoms[a].element == "O" && c.atoms[a].hydrogens == 1).collect();
    (v.len() == n).then_some(v)
}

/// 酸の語 (`phosphate`, `(phenylboronate)`, `methaneboronate`, `1-methylethyl phosphate`) の、2 つの OH を持つ成分。
fn acid(w: &str) -> Option<Component> {
    let w = w.trim().trim_end_matches('-');
    let w = w.strip_prefix('(').and_then(|x| x.strip_suffix(')')).or_else(|| w.strip_prefix('[').and_then(|x| x.strip_suffix(']'))).unwrap_or(w);
    let lo = w.to_ascii_lowercase();
    let name = match lo.as_str() {
        "phosphate" | "monophosphate" | "hydrogen phosphate" | "hydrogenphosphate" | "phosphoric acid" => "phosphoric acid".to_string(),
        "phosphorothioate" | "monophosphorothioate" | "hydrogen phosphorothioate" | "thiophosphate" | "monothiophosphate" => "phosphorothioic O,O,O-acid".into(),
        "carbonate" => "carbonic acid".into(),
        "thiocarbonate" | "thionocarbonate" | "carbonothioate" => "carbonothioic O,O-acid".into(),
        "sulfite" => "sulfurous acid".into(),
        "sulfate" => "sulfuric acid".into(),
        "phosphite" | "hydrogen phosphite" => "phosphorous acid".into(),
        _ => {
            if let Some(r) = lo.strip_suffix("boronate") {
                format!("{}boronic acid", w[..r.len()].trim_end())
            } else if let Some(r) = lo.strip_suffix("phosphonate").filter(|r| !r.trim().is_empty()) {
                format!("{}phosphonic acid", w[..r.len()].trim_end())
            } else if let Some(r) = lo.strip_suffix("phosphate").filter(|r| r.trim_end().ends_with("yl")) {
                format!("{} dihydrogen phosphate", w[..r.len()].trim_end())
            } else if let Some(r) = lo.strip_suffix("phosphorothioate").filter(|r| r.trim_end().ends_with("yl)")) {
                // `O-(1-methylethyl) phosphorothioate`
                let g = w[..r.len()].trim_end().strip_prefix("O-(")?.strip_suffix(')')?;
                format!("O-({g}) O,O-dihydrogen phosphorothioate")
            } else {
                return None;
            }
        }
    };
    let r = crate::parse(&name).ok()?;
    let [c] = <[Component; 1]>::try_from(r.structure.components).ok()?;
    (c.charge() == 0).then_some(c)
}

/// 酸の中心原子 (OH を `n` 個以上持つ P, S, B, C)。
fn centre(c: &Component, n: usize) -> Option<(usize, Vec<usize>)> {
    (0..c.atoms.len()).find_map(|a| {
        let oh: Vec<usize> = neighbours(c, a).into_iter().filter(|&(x, _)| c.atoms[x].element == "O" && c.atoms[x].hydrogens == 1).map(|x| x.0).collect();
        (oh.len() >= n && matches!(c.atoms[a].element.as_str(), "P" | "S" | "B" | "C")).then(|| (a, oh[..n].to_vec()))
    })
}

/// 別の成分を取り込み、その番号のずれを返す。
pub(crate) fn absorb(c: &mut Component, x: Component) -> usize {
    let n = c.atoms.len();
    c.atoms.extend(x.atoms);
    c.bonds.extend(x.bonds.into_iter().map(|b| Bond { a: b.a + n, b: b.b + n, order: b.order }));
    for mut s in x.stereo {
        match &mut s {
            StereoDescriptor::Tetrahedral { atom, .. } => *atom += n,
            StereoDescriptor::DoubleBond { a, b, .. } | StereoDescriptor::RingRelative { a, b, .. } => {
                *a += n;
                *b += n;
            }
            StereoDescriptor::Spatial { atom, nbrs, .. } => {
                *atom += n;
                nbrs.iter_mut().flatten().for_each(|k| *k += n);
            }
            StereoDescriptor::Unresolved { .. } => {}
        }
        c.stereo.push(s);
    }
    n
}

/// OH の酸素 `os` を酸の中心に結ぶ。
fn esterify(c: &mut Component, os: &[usize], w: &str) -> Option<()> {
    let x = acid(w)?;
    let (at, oh) = centre(&x, os.len())?;
    let n = absorb(c, x);
    for &o in os {
        c.atoms[o].hydrogens = 0;
        c.bonds.push(Bond { a: o, b: at + n, order: BondOrder::Single });
    }
    remove(c, &oh.iter().map(|x| x + n).collect::<Vec<_>>());
    Some(())
}

/// OH の酸素 2 つをカルボニル化合物の炭素に結ぶ (`acetal with acetone`)。
fn acetalize(c: &mut Component, os: &[usize], with: &str) -> Option<()> {
    let r = crate::parse(with).ok()?;
    let [x] = <[Component; 1]>::try_from(r.structure.components).ok()?;
    let (at, o) = carbonyl(&x, None)?;
    let n = absorb(c, x);
    for &k in os {
        c.atoms[k].hydrogens = 0;
        c.bonds.push(Bond { a: k, b: at + n, order: BondOrder::Single });
    }
    remove(c, &[o + n]);
    Some(())
}

/// C か H だけに付いた C=O。
pub(crate) fn carbonyls(c: &Component) -> Vec<(usize, usize)> {
    (0..c.atoms.len())
        .filter(|&i| c.atoms[i].element == "C" && neighbours(c, i).iter().all(|&(j, o)| c.atoms[j].element == "C" || o == BondOrder::Double && c.atoms[j].element == "O"))
        .filter_map(|i| neighbours(c, i).into_iter().find(|&(j, o)| o == BondOrder::Double && c.atoms[j].element == "O").map(|(j, _)| (i, j)))
        .collect()
}

/// 番号があればその原子の C=O、なければ 1 つだけのとき。
fn carbonyl(c: &Component, loc: Option<&str>) -> Option<(usize, usize)> {
    let all = carbonyls(c);
    match loc {
        Some(l) => {
            let a = located(c, l)?;
            all.into_iter().find(|x| x.0 == a)
        }
        None => (all.len() == 1).then(|| all[0]),
    }
}

/// C=O を環状のアセタール (チオアセタール) にする。
fn ketalize(c: &mut Component, loc: Option<&str>, diyl: &str, sulfur: bool) -> Option<()> {
    let a = carbonyl(c, loc)?;
    ketalize_at(c, a, diyl, sulfur)
}

fn ketalize_at(c: &mut Component, (at, o): (usize, usize), diyl: &str, sulfur: bool) -> Option<()> {
    // 2 つの O の間の炭素 (それぞれのメチルの数)
    let chain: &[u8] = match diyl.to_ascii_lowercase().trim_matches(['(', ')']) {
        "ethylene" | "1,2-ethanediyl" | "ethane-1,2-diyl" => &[0, 0],
        "trimethylene" | "1,3-propanediyl" | "propane-1,3-diyl" => &[0, 0, 0],
        "2,2-dimethyltrimethylene" | "2,2-dimethyl-1,3-propanediyl" => &[0, 2, 0],
        "propylene" | "1-methyl-1,2-ethanediyl" | "1,2-propanediyl" => &[1, 0],
        "1,2-dimethyl-1,2-ethanediyl" | "2,3-butanediyl" => &[1, 1],
        "1,1,2,2-tetramethyl-1,2-ethanediyl" | "tetramethylethylene" => &[2, 2],
        _ => return None,
    };
    for b in c.bonds.iter_mut() {
        if (b.a, b.b) == (at, o) || (b.b, b.a) == (at, o) {
            b.order = BondOrder::Single;
        }
    }
    let el = if sulfur { "S" } else { "O" };
    let mut add = |element: &str, hydrogens: u8, to: usize| {
        c.atoms.push(Atom { element: element.into(), isotope: None, charge: 0, hydrogens, radical: 0, lambda: None });
        let k = c.atoms.len() - 1;
        c.bonds.push(Bond { a: to, b: k, order: BondOrder::Single });
        k
    };
    let o2 = add(el, 0, at);
    let mut last = o;
    for &m in chain {
        last = add("C", 2 - m, last);
        for _ in 0..m {
            add("C", 3, last);
        }
    }
    c.bonds.push(Bond { a: last, b: o2, order: BondOrder::Single });
    c.atoms[o].element = el.into();
    Some(())
}

/// 番号の並び `2,3` / `3',5'`。(`:` で組に分ける)
fn locant_sets(t: &str) -> Option<Vec<Vec<&str>>> {
    let ok = |x: &str| x.starts_with(|c: char| c.is_ascii_digit()) && x.len() <= 5 && x.trim_start_matches(|c: char| c.is_ascii_digit()).chars().all(|c| matches!(c, '\'' | 'a'..='c'));
    let v: Vec<Vec<&str>> = t.split(':').map(|s| s.split(',').collect()).collect();
    v.iter().flatten().all(|x| ok(x)).then_some(v)
}

fn hydroxyls_at(c: &Component, locs: &[&str]) -> Option<Vec<usize>> {
    let os: Vec<usize> = locs.iter().map(|l| hydroxyl(c, located(c, l)?)).collect::<Option<_>>()?;
    (1..os.len()).all(|i| !os[..i].contains(&os[i])).then_some(os)
}

/// `cyclic` の後ろの語を母体に当てる。
fn apply(c: &mut Component, w: &str) -> Option<()> {
    let w = w.trim();
    let lo = w.to_ascii_lowercase();
    // `16,17-acetal with acetone`, `2,3:20,22-diacetal with acetone`
    for x in [" with ", " with"] {
        if let Some((head, with)) = lo.find(x).map(|i| (&w[..i], w[i + x.len()..].trim())) {
            let h = head.to_ascii_lowercase();
            let locs = ["-diacetal", "-bis(acetal)", "-acetal", "-ketal", "-diketal"].iter().find_map(|s| h.strip_suffix(s))?;
            for set in locant_sets(&head[..locs.len()])? {
                let os = hydroxyls_at(c, &set)?;
                if os.len() != 2 {
                    return None;
                }
                acetalize(c, &os, with)?;
            }
            return Some(());
        }
    }
    // `1,2-ethanediyl acetal`, `3-(1,2-ethanediyl acetal)`, `3-ethylene acetal`, `ethylene mercaptal`
    let t = lo.trim_end_matches([')', ']']);
    if let Some((body, sulfur)) = [(" acetal", false), (" ketal", false), (" mercaptal", true), (" mercaptole", true), (" dithioacetal", true), (" dithioketal", true)].iter().find_map(|&(s, q)| Some((t.strip_suffix(s)?, q))) {
        // `bis(ethylene acetal)`, `3,17-bis(1,2-ethanediyl acetal)`
        if let Some((l, rest)) = body.split_once("bis(") {
            let l = l.trim_end_matches('-');
            if l.is_empty() {
                let n = carbonyls(c).len();
                for _ in 0..2 {
                    let a = (n == 2).then(|| carbonyls(c)[0])?;
                    ketalize_at(c, a, rest, sulfur)?;
                }
                return Some(());
            }
            let sets = locant_sets(l)?;
            let [set] = sets.as_slice() else { return None };
            return set.iter().try_for_each(|x| ketalize(c, Some(x), rest, sulfur));
        }
        if let Some((loc, rest)) = body.split_once("-(").or_else(|| body.split_once("-[")).filter(|(l, _)| locant_sets(l).is_some_and(|v| v.len() == 1 && v[0].len() == 1)) {
            return ketalize(c, Some(loc), rest, sulfur);
        }
        if ketalize(c, None, body, sulfur).is_some() {
            return Some(());
        }
        let (loc, rest) = body.split_once('-')?;
        return ketalize(c, Some(loc), rest, sulfur);
    }
    let w = w.strip_suffix(" (1:1)").or_else(|| w.strip_suffix(" (ester)")).unwrap_or(w);
    // `3',5'-(hydrogen phosphate)`, `1,2:3,5-bis(butylboronate)`
    if let Some((l, rest)) = w.split_once('-') {
        if let Some(sets) = locant_sets(l) {
            let many = ["bis(", "tris("].iter().find_map(|p| rest.strip_prefix(p)).and_then(|x| x.strip_suffix(')'));
            if (sets.len() > 1) != many.is_some() {
                return None;
            }
            for set in sets {
                let os = hydroxyls_at(c, &set)?;
                if os.len() < 2 {
                    return None;
                }
                esterify(c, &os, many.unwrap_or(rest))?;
            }
            return Some(());
        }
    }
    let os = all_hydroxyls(c, 2).or_else(|| all_hydroxyls(c, 3).filter(|_| lo.starts_with("phosph")))?;
    esterify(c, &os, w)
}

/// 2 つの OH を持つ基の名前 (`2,2-dimethyltrimethylene`, `propylene`, `o-phenylene`) をジオールの名前に。
fn diol(w: &str) -> Option<String> {
    let lo = w.to_ascii_lowercase();
    let w = lo.trim();
    let w = w.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(w);
    Some(match w {
        "propylene" => "propane-1,2-diol".into(),
        "tetramethylethylene" => "2,3-dimethylbutane-2,3-diol".into(),
        _ => {
            let (x, core) = [("trimethylene", "propane-1,3-diol"), ("o-phenylene", "benzene-1,2-diol"), ("ethylene", "ethane-1,2-diol"), ("tetramethylene", "butane-1,4-diol")]
                .iter()
                .find_map(|(e, d)| Some((w.strip_suffix(e)?, d)))?;
            if !x.is_empty() && !x.starts_with(|c: char| c.is_ascii_digit()) && core.starts_with("propane") {
                return None;
            }
            format!("{x}{core}")
        }
    })
}

/// 酸の名前に付いた `cyclic trimethylene ester`, `cyclic ester with 2-(hydroxymethyl)-2-methyl-1,3-propanediol`。
fn ester_of_diol(base: &str, w: &str) -> Option<Component> {
    let lo = w.to_ascii_lowercase();
    let (base, poly, n) = if let Some(i) = lo.find("ester with ") {
        // オルト酸 R-C(OH)3 と 3 価のアルコール
        (base.to_string(), w[i + 11..].trim_end_matches(" (1:1)").to_string(), 3)
    } else {
        // `cyclic trimethylene phenyl ester`: 残りの基は普通のエステル
        let body = lo.strip_suffix(" ester")?;
        let (g, other) = body.split_once(' ').unwrap_or((body, ""));
        (if other.is_empty() { base.to_string() } else { format!("{base}, {other} ester") }, diol(g)?, 2)
    };
    let one = |t: &str| -> Option<Component> {
        let [c] = <[Component; 1]>::try_from(crate::parse(t).ok()?.structure.components).ok()?;
        (c.count <= 1 && c.charge() == 0).then_some(c)
    };
    let lb = base.to_ascii_lowercase();
    let (mut c, ortho) = match lb.find("ortho").filter(|_| n == 3) {
        Some(i) => (one(&format!("{}{}", &base[..i], &base[i + 5..]))?, true),
        None => (one(&base)?, false),
    };
    let p = one(&poly)?;
    let os = all_hydroxyls(&p, n)?;
    let (at, oh) = if ortho {
        // カルボキシの C から OH と =O を外す
        let (at, mut oh) = (0..c.atoms.len()).find_map(|a| {
            let nb = neighbours(&c, a);
            let d = nb.iter().find(|x| x.1 == BondOrder::Double && c.atoms[x.0].element == "O")?.0;
            let h = nb.iter().find(|x| c.atoms[x.0].element == "O" && c.atoms[x.0].hydrogens == 1)?.0;
            (c.atoms[a].element == "C").then(|| (a, vec![d, h]))
        })?;
        oh.sort();
        (at, oh)
    } else {
        centre(&c, n)?
    };
    let k = absorb(&mut c, p);
    for o in os {
        c.atoms[o + k].hydrogens = 0;
        c.bonds.push(Bond { a: o + k, b: at, order: BondOrder::Single });
    }
    remove(&mut c, &oh);
    Some(c)
}

/// `cyclic AMP`, `3',5'-cyclic GMP` → `adenosine 3',5'-cyclic monophosphate`。
fn cyclic_nucleotide(name: &str) -> Option<String> {
    let lo = name.to_ascii_lowercase();
    let i = lo.find("cyclic ").or_else(|| lo.find("cyclic-"))?;
    let w = lo.get(i + 7..i + 10)?;
    let nuc = match w {
        "amp" => "adenosine",
        "gmp" => "guanosine",
        "cmp" => "cytidine",
        "ump" => "uridine",
        "imp" => "inosine",
        _ => return None,
    };
    if lo[i + 10..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
        return None;
    }
    let head = name[..i].trim_end_matches(['-', ' ']);
    let (head, locs) = ["3',5'", "2',3'", "3':5'", "2':3'"].iter().find_map(|l| Some((head.strip_suffix(l)?, l.replace(':', ",")))).unwrap_or((&name[..i], "3',5'".into()));
    Some(format!("{head}{nuc} {locs}-cyclic monophosphate{}", &name[i + 10..]))
}

/// 塩の語 `sodium salt`, `(sodium salt)`, `triethylammonium salt`, `monosodium salt`。
fn salt(w: &str) -> Option<Option<Component>> {
    let w = w.trim().trim_start_matches(',').trim().trim_matches(['(', ')']).to_ascii_lowercase();
    if w.is_empty() || w == "1-" {
        return Some(None);
    }
    let w = w.strip_suffix(" salt").unwrap_or(&w);
    let w = w.strip_prefix("mono").unwrap_or(w);
    let m = match w {
        "sodium" => Some("Na"),
        "potassium" => Some("K"),
        "lithium" => Some("Li"),
        _ => None,
    };
    if let Some(m) = m {
        return Some(Some(crate::fallback::metal_cation(m, 1)));
    }
    if !matches!(w, "ammonium" | "triethylammonium" | "tributylammonium" | "pyridinium") {
        return None;
    }
    let r = crate::parse(w).ok()?;
    let [c] = <[Component; 1]>::try_from(r.structure.components).ok()?;
    Some(Some(c))
}

/// 括弧の外の `, ` で区切る。
fn pieces(t: &str) -> Vec<&str> {
    let (mut depth, mut st, mut out) = (0i32, 0, Vec::new());
    let b = t.as_bytes();
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && b.get(i + 1) == Some(&b' ') => {
                out.push(&t[st..i]);
                st = i + 2;
            }
            _ => {}
        }
    }
    out.push(&t[st..]);
    out
}

/// 括弧の外の空白の後ろが番号で始まるところ。
fn split_ester(w: &str) -> Option<(&str, &str)> {
    let mut depth = 0;
    w.char_indices().find_map(|(i, ch)| {
        match ch {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        (ch == ' ' && depth == 0 && w[i + 1..].starts_with(|c: char| c.is_ascii_digit()) && w[i + 1..].contains('-')).then(|| (&w[..i], &w[i + 1..]))
    })
}

pub(crate) fn wrap(name: &str, c: Component) -> Option<ParseResult> {
    // (構造を差し替えるための入れ物)
    let mut r = crate::parse("methane").ok()?;
    r.structure.components = vec![c];
    r.name = name.to_string();
    Some(r)
}

pub(crate) fn parse_cyclic(name: &str) -> Option<ParseResult> {
    let lo = name.to_ascii_lowercase();
    if !name.is_ascii() || !lo.contains("cyclic ") && !lo.contains("cyclic-") || name.contains(';') {
        return None;
    }
    // (`tricyclic`, `heterocyclic` ではなく 1 語の cyclic が 1 つだけ)
    let at: Vec<usize> = lo.match_indices("cyclic").map(|(i, _)| i).filter(|&i| i == 0 || matches!(lo.as_bytes()[i - 1], b' ' | b'-' | b',')).collect();
    let [i] = at[..] else { return None };
    if let Some(t) = cyclic_nucleotide(name) {
        let mut r = parse_cyclic(&t)?;
        r.name = name.to_string();
        return Some(r);
    }
    // `Phosphoric acid, phenyl cyclic ethylene ester`: 普通のエステルの部分を分ける
    if lo.ends_with(" ester") && !lo[..i].ends_with(", ") {
        let (head, w) = (&name[..i], &name[i + 7..]);
        let (base, other) = head.rsplit_once(", ")?;
        if !base.to_ascii_lowercase().contains("acid") || other.ends_with('-') {
            return None;
        }
        let c = ester_of_diol(&format!("{base}, {} ester", other.trim_end()), w)?;
        return wrap(name, c);
    }
    // CAS: `母体, 置換基-, cyclic 語, 立体`
    if i >= 2 && lo[..i].ends_with(", ") {
        let ps = pieces(name);
        let k = ps.iter().position(|p| p.to_ascii_lowercase().starts_with("cyclic "))?;
        let base = ps.iter().enumerate().filter(|&(j, _)| j != k).map(|(_, p)| *p).collect::<Vec<_>>().join(", ");
        // (後ろに塩の語があれば、外側の規則がそれを外してから読む)
        if ps[k + 1..].iter().any(|p| [" salt", " ester", "ion(", "compd"].iter().any(|w| p.to_ascii_lowercase().contains(w))) {
            return None;
        }
        let w = &ps[k]["cyclic ".len()..];
        if base.to_ascii_lowercase().contains("acid") {
            if let Some(c) = ester_of_diol(&base, w) {
                return wrap(name, c);
            }
        }
        // `cyclic 4,5-(phenylboronate) 1,2,3-triacetate`: 後ろは普通のエステル
        let (w, base) = match split_ester(w) {
            Some((a, b)) => (a, format!("{base}, {b}")),
            None => (w, base),
        };
        let mut r = crate::parse(&base).ok()?;
        let [c] = r.structure.components.as_mut_slice() else { return None };
        if c.count > 1 {
            return None;
        }
        apply(c, w)?;
        r.name = name.to_string();
        return Some(r);
    }
    // `X 3',5'-cyclic monophosphate [塩]`, `X cyclic 3',5'-phosphate`, `X cyclic sulfite`
    let after = name[i + 6..].trim_start_matches([' ', '-']);
    let head = name[..i].trim_end_matches([' ', '-']);
    let la = after.to_ascii_lowercase();
    let (w, tail) = ["monophosphorothioate", "phosphorothioate", "monophosphate", "thiophosphate", "phosphate", "phosphoric acid", "carbonate", "thionocarbonate", "sulfite", "sulfate", "boronate", "phosphite", "acetal", "ketal"]
        .iter()
        .filter_map(|w| la.find(w).map(|k| (k, k + w.len())))
        .min()
        .map(|(_, e)| after.split_at(e))?;
    let (base, arg) = match head.rfind([' ', '-']).map(|k| (head[..k].trim_end_matches([' ', '-', ',']), head[k + 1..].replace(':', ","))).filter(|(_, l)| locant_sets(l).is_some_and(|v| v[0].len() >= 2)) {
        Some((b, l)) => (b, format!("{l}-{w}")),
        None => (head, w.to_string()),
    };
    let cation = salt(tail)?;
    let anion = tail.trim() == "(1-)";
    let mut r = crate::parse(base).ok()?;
    let [c] = r.structure.components.as_mut_slice() else { return None };
    if c.count > 1 {
        return None;
    }
    apply(c, &arg)?;
    if anion && !crate::fallback::deprotonate(c, 1, false) {
        return None;
    }
    if let Some(m) = cation {
        if !crate::fallback::deprotonate(c, 1, false) {
            return None;
        }
        r.structure.components.push(m);
    }
    r.name = name.to_string();
    Some(r)
}
