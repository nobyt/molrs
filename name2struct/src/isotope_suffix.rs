//! 名前の後ろに書いた同位体 (`pentane-1-13C`, `L-tryptophan-15N2,d8`, `benzoic acid-(phenyl-d5)`) を、
//! 標識のない名前の構造に付ける。位置のない数は、その元素 (水素なら全部か C-H の全部) の数と同じときだけ読む。

use crate::structure::{Atom, Bond, BondOrder, Component, StereoDescriptor};
use crate::ParseResult;

/// 1 つの標識: 位置 (なければ空)、元素、質量数、個数。
struct Label {
    locs: Vec<String>,
    el: &'static str,
    mass: u16,
    n: usize,
}

/// 標識を付ける範囲: 分子全体か、名前の付いた基 (`methyl`, `N,N-dimethyl`, `phenyl`)。
struct Group<'a> {
    on: Vec<&'a str>,
    mult: usize,
    kind: &'a str,
}

fn nuclide(t: &str) -> Option<(&'static str, u16, Option<usize>)> {
    const NUCLIDES: &[(&str, &str, u16)] = &[
        ("13C", "C", 13), ("14C", "C", 14), ("11C", "C", 11), ("15N", "N", 15), ("13N", "N", 13), ("18O", "O", 18), ("17O", "O", 17), ("15O", "O", 15),
        ("33S", "S", 33), ("34S", "S", 34), ("35S", "S", 35), ("18F", "F", 18), ("2H", "H", 2), ("3H", "H", 3), ("d", "H", 2), ("D", "H", 2), ("t", "H", 3), ("T", "H", 3),
    ];
    let (rest, el, m) = NUCLIDES.iter().find_map(|&(w, el, m)| t.strip_prefix(w).map(|r| (r, el, m)))?;
    if rest.is_empty() {
        return Some((el, m, None));
    }
    if rest.len() > 2 || rest.starts_with('0') {
        return None;
    }
    rest.parse().ok().map(|n| (el, m, Some(n)))
}

fn is_locant(t: &str) -> bool {
    let d = t.trim_start_matches(|c: char| c.is_ascii_digit());
    let d = d.strip_prefix(['a', 'b', 'c']).unwrap_or(d);
    !t.is_empty() && t.starts_with(|c: char| c.is_ascii_digit()) && d.chars().all(|c| c == '\'') && t.len() <= 5
}

/// `2-13C,2-d`, `15N2,d8`, `3,3,3-d3`。
fn labels(t: &str) -> Option<Vec<Label>> {
    let mut out: Vec<Label> = Vec::new();
    let mut locs: Vec<String> = Vec::new();
    for p in t.split(',') {
        if let Some((el, mass, n)) = nuclide(p) {
            if !locs.is_empty() {
                return None;
            }
            out.push(Label { locs: Vec::new(), el, mass, n: n.unwrap_or(1) });
            continue;
        }
        let (loc, nuc) = p.split_once('-').unwrap_or((p, ""));
        if !is_locant(loc) {
            return None;
        }
        locs.push(loc.to_string());
        if !nuc.is_empty() {
            let (el, mass, n) = nuclide(nuc)?;
            // (`…hexaene-17,20-d` は `-dione` が切れたもの)
            if n.is_none() && locs.len() > 1 {
                return None;
            }
            let n = n.unwrap_or(1);
            // (`2-d2`: 1 つの位置に 2 つ)
            if locs.len() == 1 && el == "H" {
                locs = vec![locs[0].clone(); n];
            }
            if locs.len() != n {
                return None;
            }
            out.push(Label { locs: std::mem::take(&mut locs), el, mass, n });
        }
    }
    (locs.is_empty() && !out.is_empty()).then_some(out)
}

fn group(t: &str) -> Option<Group<'_>> {
    let (on, w) = match t.rsplit_once('-') {
        Some((l, w)) => (l.split(',').collect::<Vec<_>>(), w),
        None => (Vec::new(), t),
    };
    if !on.iter().all(|x| matches!(*x, "N" | "O" | "S" | "P")) {
        return None;
    }
    let (mult, kind) = [("tri", 3), ("di", 2)].iter().find_map(|(p, k)| w.strip_prefix(p).map(|r| (*k, r))).unwrap_or((1, w));
    (matches!(kind, "methyl" | "methoxy" | "phenyl" | "ethyl" | "acetyl") && (on.is_empty() || on.len() == mult)).then_some(Group { on, mult, kind })
}

/// 名前を、標識のない名前と標識に分ける。
fn split(name: &str) -> Option<(String, Option<Group<'_>>, Vec<Label>)> {
    // 標識は語の終わりにある (`…-d7 hydrochloride`)
    let ends = std::iter::once(name.len()).chain(name.match_indices(' ').map(|(i, _)| i).rev());
    for e in ends {
        let w = &name[..e];
        let tail = &name[e..];
        if let Some(open) = w.strip_suffix(')').and_then(|x| x.rfind('(')) {
            let inner = &w[open + 1..w.len() - 1];
            let core = w[..open].trim_end_matches(['-', ' ']);
            let found = inner.match_indices('-').find_map(|(i, _)| Some((group(&inner[..i])?, labels(&inner[i + 1..])?)));
            if let Some((g, l)) = found.filter(|_| !core.is_empty()) {
                return Some((format!("{core}{tail}"), Some(g), l));
            }
            if let Some(l) = labels(inner).filter(|_| core.len() < open && !core.is_empty()) {
                return Some((format!("{core}{tail}"), None, l));
            }
        }
        // いちばん長く取れる標識
        let st = w.rfind(' ').map_or(0, |x| x + 1);
        for (i, _) in w[st..].match_indices('-') {
            if i > 0 {
                if let Some(l) = labels(&w[st + i + 1..]) {
                    // (`trifluorohexyl-4-d benzoate`: 番号はエステルのアルキルのもの)
                    if !tail.is_empty() && w[st..st + i].ends_with("yl") && l.iter().any(|x| !x.locs.is_empty()) {
                        return None;
                    }
                    return Some((format!("{}{tail}", &w[..st + i]), None, l));
                }
            }
        }
    }
    None
}

fn add_h(c: &mut Component, a: usize, mass: u16, n: usize) -> Option<()> {
    for _ in 0..n {
        c.atoms[a].hydrogens = c.atoms[a].hydrogens.checked_sub(1)?;
        let h = c.atoms.len();
        c.atoms.push(Atom { element: "H".into(), isotope: Some(mass), charge: 0, hydrogens: 0, radical: 0, lambda: None });
        c.bonds.push(Bond { a, b: h, order: BondOrder::Single });
        for s in &mut c.stereo {
            if let StereoDescriptor::Spatial { atom, nbrs, .. } = s {
                if *atom == a {
                    if let Some(x) = nbrs.iter_mut().find(|x| x.is_none()) {
                        *x = Some(h);
                    }
                }
            }
        }
    }
    Some(())
}

fn neighbours(c: &Component, a: usize) -> Vec<usize> {
    c.bonds.iter().filter_map(|b| if b.a == a { Some(b.b) } else if b.b == a { Some(b.a) } else { None }).collect()
}

/// 基の原子。同じ基がちょうど `mult` 個あるときだけ。
fn group_atoms(c: &Component, g: &Group) -> Option<Vec<usize>> {
    let el = |a: usize| c.atoms[a].element.as_str();
    let nb: Vec<Vec<usize>> = (0..c.atoms.len()).map(|a| neighbours(c, a)).collect();
    let fits = |x: usize| g.on.is_empty() || g.on.contains(&el(x));
    let mut found: Vec<Vec<usize>> = Vec::new();
    for a in 0..c.atoms.len() {
        if el(a) != "C" {
            continue;
        }
        match g.kind {
            "methyl" | "methoxy" if c.atoms[a].hydrogens == 3 && nb[a].len() == 1 && fits(nb[a][0]) && (g.kind == "methyl" || el(nb[a][0]) == "O") => found.push(vec![a]),
            "ethyl" | "acetyl" if c.atoms[a].hydrogens == 3 && nb[a].len() == 1 && el(nb[a][0]) == "C" => {
                let b = nb[a][0];
                let other: Vec<usize> = nb[b].iter().copied().filter(|&x| x != a).collect();
                let acyl = other.iter().any(|&x| el(x) == "O" && c.bonds.iter().any(|y| y.order == BondOrder::Double && (y.a == x && y.b == b || y.a == b && y.b == x)));
                if g.kind == "ethyl" && c.atoms[b].hydrogens == 2 && other.len() == 1 && fits(other[0]) || g.kind == "acetyl" && acyl && other.len() == 2 {
                    found.push(vec![a, b]);
                }
            }
            "phenyl" if c.atoms[a].hydrogens == 0 && nb[a].len() == 3 => {
                // a から回って、ほかの 5 個がみな CH で a に戻る
                for &s in &nb[a] {
                    let (mut ring, mut prev, mut at) = (vec![a], a, s);
                    while ring.len() < 6 && el(at) == "C" && c.atoms[at].hydrogens == 1 && nb[at].len() == 2 {
                        ring.push(at);
                        let next = if nb[at][0] == prev { nb[at][1] } else { nb[at][0] };
                        (prev, at) = (at, next);
                    }
                    if ring.len() == 6 && at == a {
                        found.push(ring);
                        break;
                    }
                }
            }
            _ => {}
        }
    }
    (found.len() == g.mult).then(|| found.concat())
}

/// 炭素だけの 6 員環で、環の中に二重結合が 3 本あるもの。
fn benzene_rings(c: &Component) -> Vec<Vec<usize>> {
    let nb: Vec<Vec<usize>> = (0..c.atoms.len()).map(|a| neighbours(c, a)).collect();
    let double = |a: usize, b: usize| c.bonds.iter().any(|x| x.order == BondOrder::Double && (x.a == a && x.b == b || x.a == b && x.b == a));
    let mut out: Vec<Vec<usize>> = Vec::new();
    for s in 0..c.atoms.len() {
        let mut stack = vec![vec![s]];
        while let Some(p) = stack.pop() {
            let at = p[p.len() - 1];
            if p.len() == 6 {
                if nb[at].contains(&s) && p[1] < at && (0..6).filter(|&i| double(p[i], p[(i + 1) % 6])).count() == 3 {
                    out.push(p);
                }
                continue;
            }
            for &x in &nb[at] {
                if x > s && c.atoms[x].element == "C" && !p.contains(&x) && c.atoms[s].element == "C" {
                    let mut q = p.clone();
                    q.push(x);
                    stack.push(q);
                }
            }
        }
    }
    out
}

/// 位置を書かない `-d3`, `-d5`, `-d6`, `-d9` の普通の意味: 1 つだけのメチル (N, O, S の上)、フェニル、同じ原子に
/// 付いた 2 つか 3 つのメチル。当てはまる基が 1 組だけのとき。(`-d4` や鎖の端のエチルはほかの位置のことが多い)
fn usual_hydrogens(c: &Component, n: usize) -> Option<Vec<usize>> {
    let methyl: Vec<usize> = (0..c.atoms.len()).filter(|&a| c.atoms[a].element == "C" && c.atoms[a].hydrogens == 3).collect();
    let on = |a: usize| neighbours(c, a).first().copied();
    let mut sets: Vec<Vec<usize>> = Vec::new();
    match n {
        3 | 6 | 9 => {
            let mut at: Vec<usize> = methyl.iter().filter_map(|&a| on(a)).collect();
            at.sort();
            at.dedup();
            for x in at {
                let m: Vec<usize> = methyl.iter().copied().filter(|&a| on(a) == Some(x)).collect();
                if m.len() == n / 3 && (n > 3 || matches!(c.atoms[x].element.as_str(), "N" | "O" | "S")) {
                    sets.push(m);
                }
            }
        }
        5 => {
            for r in benzene_rings(c) {
                let h: Vec<usize> = r.into_iter().filter(|&a| c.atoms[a].hydrogens == 1).collect();
                if h.len() == n {
                    sets.push(h);
                }
            }
        }
        _ => {}
    }
    (sets.len() == 1).then(|| sets.remove(0))
}

/// 環を持つアミノ酸 (`L-tyrosine-1-13C`) の番号は鎖のもの: 1 = COOH, 2 = alpha, 3 = beta。
fn amino_acid_locant(c: &Component, x: &str) -> Option<usize> {
    let c1 = (0..c.atoms.len()).find(|&a| c.atoms[a].element == "C" && neighbours(c, a).iter().filter(|&&b| c.atoms[b].element == "O").count() == 2)?;
    let c2 = neighbours(c, c1).into_iter().find(|&a| c.atoms[a].element == "C" && neighbours(c, a).iter().any(|&b| c.atoms[b].element == "N"))?;
    match x {
        "1" => Some(c1),
        "2" => Some(c2),
        "3" => neighbours(c, c2).into_iter().find(|&a| a != c1 && c.atoms[a].element == "C"),
        _ => None,
    }
}

fn apply(c: &mut Component, g: Option<&Group>, l: &Label, amino: bool, usual: &mut bool) -> Option<()> {
    if !l.locs.is_empty() {
        if g.is_some() {
            return None;
        }
        for x in &l.locs {
            let a = if amino { amino_acid_locant(c, x)? } else { c.atom_by_locant(x)? };
            if l.el == "H" {
                add_h(c, a, l.mass, 1)?;
            } else {
                let t = &mut c.atoms[a];
                if t.element != l.el || t.isotope.is_some() {
                    return None;
                }
                t.isotope = Some(l.mass);
            }
        }
        return Some(());
    }
    let pool = match g {
        Some(g) => group_atoms(c, g)?,
        None => (0..c.atoms.len()).collect(),
    };
    if l.el == "H" {
        let all: usize = pool.iter().map(|&a| c.atoms[a].hydrogens as usize).sum();
        let on_c: Vec<usize> = pool.iter().copied().filter(|&a| c.atoms[a].element == "C").collect();
        let n_c: usize = on_c.iter().map(|&a| c.atoms[a].hydrogens as usize).sum();
        let at = if l.n == n_c {
            on_c
        } else if l.n == all {
            pool
        } else if g.is_none() {
            *usual = true;
            usual_hydrogens(c, l.n)?
        } else {
            return None;
        };
        for a in at {
            let n = c.atoms[a].hydrogens as usize;
            add_h(c, a, l.mass, n)?;
        }
        return Some(());
    }
    let mut at: Vec<usize> = pool.into_iter().filter(|&a| c.atoms[a].element == l.el).collect();
    if at.len() != l.n && g.is_none() && (l.el, l.n) == ("C", 6) {
        let mut rings = benzene_rings(c);
        if rings.len() == 1 {
            *usual = true;
            at = rings.remove(0);
        }
    }
    if at.len() != l.n || at.iter().any(|&a| c.atoms[a].isotope.is_some()) {
        return None;
    }
    for a in at {
        c.atoms[a].isotope = Some(l.mass);
    }
    Some(())
}

pub(crate) fn parse_isotope_suffix(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let (core, g, ls) = split(name)?;
    let mut r = crate::parse(&core).ok()?;
    // 炭素を持つ成分 (なければ全体) が 1 つだけのとき
    let organic: Vec<usize> = (0..r.structure.components.len()).filter(|&i| r.structure.components[i].atoms.iter().any(|a| a.element == "C")).collect();
    let at = match (organic.as_slice(), r.structure.components.len()) {
        ([i], _) => *i,
        ([], 1) => 0,
        _ => return None,
    };
    // (`D` を数える前に 13C などを付けても、H の数は変わらない)
    let lo = core.to_ascii_lowercase();
    let amino = ["tyrosin", "phenylalanin", "tryptophan", "histidin"].iter().any(|w| lo.contains(w));
    let n_before = r.structure.components[at].atoms.len();
    let iso_before: Vec<Option<u16>> = r.structure.components[at].atoms.iter().map(|a| a.isotope).collect();
    let mut usual = false;
    for l in &ls {
        apply(&mut r.structure.components[at], g.as_ref(), l, amino, &mut usual)?;
    }
    crate::retarget_result(&mut r, name);
    let comp = &mut r.structure.components[at];
    let mut iso_atoms: Vec<usize> = (n_before..comp.atoms.len()).collect();
    for (i, &prev) in iso_before.iter().enumerate() {
        if comp.atoms[i].isotope != prev {
            iso_atoms.push(i);
        }
    }
    if !iso_atoms.is_empty() {
        // core の外にある同位体サフィックス部分を特定する
        let pref = name.bytes().zip(core.bytes()).take_while(|(a, b)| a == b).count();
        let suff = name.bytes().rev().zip(core.bytes().rev()).take_while(|(a, b)| a == b).count();
        let s = pref.min(name.len());
        let e = name.len().saturating_sub(suff).max(s);
        let sp = crate::trim_byte_span(name, s..e);
        if sp.start < sp.end {
            comp.annotations.push(crate::structure::SpanAnnotation {
                span: sp,
                kind: crate::structure::AnnotationKind::Isotope,
                atoms: iso_atoms,
                bonds: vec![],
            });
        }
    }
    if usual {
        r.warnings.push("put an isotope label without a position on the only group it fits".into());
    }
    Some(r)
}
