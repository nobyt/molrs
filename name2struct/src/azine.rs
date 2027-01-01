//! `Benzophenone azine`, `2-Butanone, azine`: カルボニル化合物 2 分子とヒドラジンの R2C=N-N=CR2。

use crate::structure::{Atom, Bond, BondOrder, Component};
use crate::ParseResult;

pub(crate) fn parse_azine(name: &str) -> Option<ParseResult> {
    let t = name.trim_end();
    let n = t.len().checked_sub(6)?;
    if !t.is_char_boundary(n) || !t[n..].eq_ignore_ascii_case(" azine") || t.contains(';') {
        return None;
    }
    let [mut c] = <[Component; 1]>::try_from(crate::parse(t[..n].trim_end_matches([',', ' '])).ok()?.structure.components).ok()?;
    if c.count > 1 || c.charge() != 0 {
        return None;
    }
    // C か H だけに付いた C=O が 1 つ
    let all = crate::cyclic::carbonyls(&c);
    let [(_, o)] = all[..] else { return None };
    c.atoms[o] = Atom { element: "N".into(), isotope: None, charge: 0, hydrogens: 0, radical: 0, lambda: None };
    let mut d = c.clone();
    d.locants.clear();
    let k = crate::cyclic::absorb(&mut c, d);
    c.bonds.push(Bond { a: o, b: o + k, order: BondOrder::Single });
    crate::cyclic::wrap(name, c)
}
