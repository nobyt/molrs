//! GC-MS のシリル誘導体の名前 (`Undecanoic acid, 3-hydroxy, TBDMS`, `Apigenin, TMS`, `…, bis-TMS`):
//! 元の化合物を読み、活性水素 (OH、COOH、SH、アミン) を Si の基に置き換える。

use crate::structure::{Atom, Bond, BondOrder, Component};
use crate::ParseResult;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Any,
    Ester,
    Ether,
    Derivative,
}

/// 1 つの欄 (`bis-TMS`, `tris(trimethylsilyl) ether`, `TMS derivative`)
struct Field {
    /// None = 書いていない
    count: Option<usize>,
    bulky: bool,
    kind: Kind,
}

fn field(text: &str, words: bool) -> Option<Field> {
    let mut t = text.trim().to_ascii_lowercase();
    // `TMS # 1`, `trimethylsilyl ether (isomer 2)`: 異性体の番号は読まない
    if let Some(i) = t.find(" # ").or_else(|| t.find(" (isomer")) {
        t.truncate(i);
    }
    let mut kind = Kind::Any;
    for (w, k) in [(" ester", Kind::Ester), (" (ester)", Kind::Ester), (" ether", Kind::Ether), (" derivative", Kind::Derivative), (" deriv.", Kind::Derivative), ("-deriv.", Kind::Derivative), ("-deriv", Kind::Derivative), ("-", Kind::Any)] {
        if let Some(r) = t.strip_suffix(w) {
            t = r.to_string();
            kind = k;
            break;
        }
    }
    let (rest, bulky, short) = [("tbdms", true, true), ("tmsi", false, true), ("tms", false, true), ("tert-butyldimethylsilyl", true, false), ("trimethylsilyl", false, false)]
        .iter()
        .find_map(|&(w, b, s)| t.strip_suffix(w).or_else(|| t.strip_suffix(')').and_then(|x| x.strip_suffix(w)).and_then(|x| x.strip_suffix('('))).map(|r| (r.to_string(), b, s)))?;
    if !short && !words {
        return None;
    }
    let count = match rest.trim_end_matches('-') {
        "" => None,
        "mono" => Some(1),
        "bis" | "di" | "2" => Some(2),
        "tris" | "tri" | "3" => Some(3),
        "tetrakis" | "tetra" | "4" => Some(4),
        "pentakis" | "penta" | "5" => Some(5),
        "hexakis" | "hexa" | "6" => Some(6),
        _ => return None,
    };
    // `X, trimethylsilyl` だけの欄は置換基かもしれないので、語 (ester / ether / derivative) か数が要る
    if !short && kind == Kind::Any && count.is_none() && !text.contains("deriv") {
        return None;
    }
    Some(Field { count, bulky, kind })
}

fn neighbours(c: &Component, i: usize) -> Vec<(usize, BondOrder)> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
}

struct Sites {
    acid: Vec<usize>,
    hydroxy: Vec<usize>,
    amine: Vec<usize>,
    /// アミド、芳香環の NH、芳香族アミン: 数がぴったり合うときだけ使う
    other: Vec<usize>,
}

fn sites(c: &Component) -> Sites {
    let mut s = Sites { acid: vec![], hydroxy: vec![], amine: vec![], other: vec![] };
    for (i, a) in c.atoms.iter().enumerate() {
        if a.hydrogens == 0 || a.charge != 0 || !matches!(a.element.as_str(), "O" | "S" | "N") {
            continue;
        }
        let ns = neighbours(c, i);
        let saturated = |j: usize| c.atoms[j].element == "C" && neighbours(c, j).iter().all(|x| x.1 == BondOrder::Single);
        if a.element == "N" {
            // 芳香環の NH2 (`Pyrimidine, 6-amino-…, TMS`) も数える。アミドの N は別
            let aryl = a.hydrogens == 2 && ns.iter().all(|&(j, o)| o == BondOrder::Single && c.atoms[j].element == "C" && neighbours(c, j).iter().all(|&(k, o)| o == BondOrder::Single || !matches!(c.atoms[k].element.as_str(), "O" | "S")));
            if !ns.is_empty() && (aryl || ns.iter().all(|&(j, o)| o == BondOrder::Single && saturated(j))) {
                s.amine.push(i);
            } else {
                s.other.push(i);
            }
            continue;
        }
        let [(j, BondOrder::Single)] = ns.as_slice() else { continue };
        let acid = neighbours(c, *j).iter().any(|&(k, o)| o == BondOrder::Double && matches!(c.atoms[k].element.as_str(), "O" | "S"));
        if acid { &mut s.acid } else { &mut s.hydroxy }.push(i);
    }
    s
}

fn silylate(c: &mut Component, at: usize, bulky: bool) {
    c.atoms[at].hydrogens -= 1;
    let mut add = |element: &str, hydrogens: u8, to: usize, c: &mut Component| {
        c.atoms.push(Atom { element: element.into(), isotope: None, charge: 0, hydrogens, radical: 0, lambda: None });
        let k = c.atoms.len() - 1;
        c.bonds.push(Bond { a: to, b: k, order: BondOrder::Single });
        k
    };
    let si = add("Si", 0, at, c);
    add("C", 3, si, c);
    add("C", 3, si, c);
    let last = add("C", if bulky { 0 } else { 3 }, si, c);
    if bulky {
        for _ in 0..3 {
            add("C", 3, last, c);
        }
    }
}

/// `words`: 略号 (`TMS`) だけでなく `trimethylsilyl ether` などの語も読む (普通の読みに失敗した後)
pub(crate) fn parse_silylated(name: &str, words: bool) -> Option<ParseResult> {
    let low = name.to_ascii_lowercase();
    if !(low.contains("tms") || low.contains("tbdms") || words && low.contains("silyl")) {
        return None;
    }
    let mut base = name.trim();
    let mut fields = Vec::new();
    while let Some((left, last)) = base.rsplit_once(", ") {
        let Some(f) = field(last, words) else { break };
        fields.push(f);
        base = left;
    }
    if fields.is_empty() || base.is_empty() {
        return None;
    }
    let mut r = crate::parse(base).ok().or_else(|| if base.contains(", ") && !base.ends_with('-') { crate::parse(&format!("{base}-")).ok() } else { None })?;
    crate::retarget_result(&mut r, name);
    let [c] = r.structure.components.as_mut_slice() else { return None };
    if c.count > 1 || c.atoms.iter().any(|a| a.charge != 0 && a.element != "N" && a.element != "O") || c.charge() != 0 {
        return None;
    }
    for f in &fields {
        let s = sites(c);
        let pick: Vec<usize> = match (f.kind, f.count) {
            (Kind::Ester, None) if s.acid.len() == 1 || fields.len() > 1 => s.acid,
            (Kind::Ester, Some(n)) if s.acid.len() == n => s.acid,
            (Kind::Ester, _) => return None,
            (Kind::Ether, n) => {
                let all = [s.hydroxy.clone(), s.acid].concat();
                match n {
                    None if s.hydroxy.len() == 1 => s.hydroxy,
                    Some(n) if s.hydroxy.len() == n => s.hydroxy,
                    Some(n) if all.len() == n => all,
                    _ => return None,
                }
            }
            // NIST の `X, TMS derivative` は 1 か所だけ (2 か所なら `2TMS derivative`)
            (Kind::Derivative, None) => match (s.acid.len(), s.hydroxy.len()) {
                (1, _) => s.acid,
                (0, 1) => s.hydroxy,
                (0, 0) if s.amine.len() + s.other.len() == 1 => [s.amine, s.other].concat(),
                _ => return None,
            },
            (_, n) => {
                // ウラシル、グアニンなどは互変異性のエノールで Si が付くので、数がなければ読まない
                let lactam = |i: usize| c.atoms[i].hydrogens == 1 && neighbours(c, i).iter().any(|&(j, _)| neighbours(c, j).iter().any(|&(k, o)| k != i && o == BondOrder::Double && c.atoms[k].element != "C"));
                if n.is_none() && s.acid.is_empty() && s.other.iter().any(|&i| lactam(i)) {
                    return None;
                }
                let oh = [s.acid, s.hydroxy].concat();
                let nh = [oh.clone(), s.amine].concat();
                let all = [nh.clone(), s.other.clone()].concat();
                match n {
                    // 数がなければ全部。芳香族アミンやアミドの NH は、ほかに何もなくて 1 つだけのとき
                    None if !nh.is_empty() => nh,
                    None if all.len() == 1 => all,
                    Some(n) => [oh, nh, all].into_iter().find(|x| x.len() == n)?,
                    _ => return None,
                }
            }
        };
        if pick.is_empty() {
            return None;
        }
        let n_before = c.atoms.len();
        for i in pick {
            silylate(c, i, f.bulky);
        }
        let added: Vec<usize> = (n_before..c.atoms.len()).collect();
        if !added.is_empty() {
            let off = name.find(base).map_or(0, |k| k + base.len());
            let sp = crate::trim_byte_span(name, off..name.len());
            if sp.start < sp.end {
                c.annotations.push(crate::structure::SpanAnnotation {
                    span: sp,
                    kind: crate::structure::AnnotationKind::Substituent,
                    atoms: added,
                    bonds: vec![],
                });
            }
        }
    }
    Some(r)
}
