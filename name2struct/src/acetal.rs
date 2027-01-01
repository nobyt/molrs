//! `benzaldehyde dimethyl acetal`, `cyclohexanone ethylene ketal`: 元のアルデヒド・ケトンを読み、C=O を 2 つの OR に替える。

use crate::structure::{Atom, Bond, BondOrder, Component};
use crate::ParseResult;

/// アルキルの語と、2 つの O の間の基 (環) か、それぞれの O の基
enum Group {
    /// 直鎖 n 個 (それぞれの O に 1 つ)
    Chain(usize),
    Isopropyl,
    /// 2 つの O を結ぶ鎖の炭素数
    Bridge(usize),
    /// プロピレングリコールの環 (CH2-CH(CH3))
    Propylene,
}

fn group(w: &str) -> Option<Group> {
    Some(match w {
        "dimethyl" => Group::Chain(1),
        "diethyl" => Group::Chain(2),
        "dipropyl" | "di-n-propyl" => Group::Chain(3),
        "dibutyl" | "di-n-butyl" => Group::Chain(4),
        "dipentyl" | "diamyl" => Group::Chain(5),
        "dihexyl" => Group::Chain(6),
        "dioctyl" => Group::Chain(8),
        "diisopropyl" => Group::Isopropyl,
        "ethylene" | "ethyleneglycol" | "ethylene glycol" | "monoethylene" => Group::Bridge(2),
        "trimethylene" | "propane-1,3-diyl" => Group::Bridge(3),
        "propylene" | "propyleneglycol" | "propylene glycol" => Group::Propylene,
        _ => return None,
    })
}

fn neighbours(c: &Component, i: usize) -> impl Iterator<Item = (usize, BondOrder)> + '_ {
    c.bonds.iter().filter_map(move |b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None })
}

fn add(c: &mut Component, element: &str, hydrogens: u8, to: usize) -> usize {
    c.atoms.push(Atom { element: element.into(), isotope: None, charge: 0, hydrogens, radical: 0, lambda: None });
    let k = c.atoms.len() - 1;
    c.bonds.push(Bond { a: to, b: k, order: BondOrder::Single });
    k
}

pub(crate) fn parse_acetal(name: &str) -> Option<ParseResult> {
    let low = name.trim_end().to_ascii_lowercase();
    let ketal = low.ends_with("ketal");
    let body = low.strip_suffix("ketal").or_else(|| low.strip_suffix("acetal"))?;
    let body = body.trim_end_matches([' ', '-']);
    // 後ろの語がアルキル (`ethylene glycol` は 2 語)
    let (cut, g) = body.match_indices([' ', '-', ',']).map(|(i, _)| i).find_map(|i| Some((i, group(body[i + 1..].trim())?)))?;
    let base = name[..cut].trim_end_matches([',', ' ', '-']);
    let base = base.strip_suffix(" cyclic").or_else(|| base.strip_suffix(" Cyclic")).unwrap_or(base);
    let mut r = crate::parse(base).ok()?;
    let [c] = r.structure.components.as_mut_slice() else { return None };
    if c.count > 1 {
        return None;
    }
    // C と H だけに結合した C=O
    let carbonyl: Vec<(usize, usize)> = (0..c.atoms.len())
        .filter(|&i| c.atoms[i].element == "C" && neighbours(c, i).all(|(j, o)| c.atoms[j].element == "C" || o == BondOrder::Double && c.atoms[j].element == "O"))
        .filter_map(|i| neighbours(c, i).find(|&(j, o)| o == BondOrder::Double && c.atoms[j].element == "O").map(|(j, _)| (i, j)))
        .collect();
    let aldehyde: Vec<_> = carbonyl.iter().copied().filter(|x| c.atoms[x.0].hydrogens > 0).collect();
    let ketone: Vec<_> = carbonyl.iter().copied().filter(|x| c.atoms[x.0].hydrogens == 0).collect();
    let pick = match (ketal, aldehyde.as_slice(), ketone.as_slice()) {
        (true, _, [x]) | (false, [x], _) | (true, [x], []) | (false, [], [x]) => *x,
        _ => return None,
    };
    let (at, o1) = pick;
    for b in c.bonds.iter_mut() {
        if (b.a, b.b) == (at, o1) || (b.b, b.a) == (at, o1) {
            b.order = BondOrder::Single;
        }
    }
    let o2 = add(c, "O", 0, at);
    match g {
        Group::Chain(n) => {
            for o in [o1, o2] {
                let mut last = o;
                for k in 0..n {
                    last = add(c, "C", if k + 1 == n { 3 } else { 2 }, last);
                }
            }
        }
        Group::Isopropyl => {
            for o in [o1, o2] {
                let x = add(c, "C", 1, o);
                add(c, "C", 3, x);
                add(c, "C", 3, x);
            }
        }
        Group::Bridge(n) => {
            let mut last = o1;
            for _ in 0..n {
                last = add(c, "C", 2, last);
            }
            c.bonds.push(Bond { a: last, b: o2, order: BondOrder::Single });
        }
        Group::Propylene => {
            let x = add(c, "C", 1, o1);
            add(c, "C", 3, x);
            let y = add(c, "C", 2, x);
            c.bonds.push(Bond { a: y, b: o2, order: BondOrder::Single });
        }
    }
    r.name = name.to_string();
    Some(r)
}
