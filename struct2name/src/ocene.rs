//! メタロセン (P-69.2.7): `ferrocene`, `ruthenocene`。
//!
//! SMILES では `[Fe+2]` と 2 つのシクロペンタジエニドに分かれているので、命名の前に
//! 金属と 10 個の炭素からなる 1 つの環系にまとめる。

use std::collections::{BTreeSet, HashMap};

use crate::loc::Loc;
use crate::mol::{key, Atom, Mol};
use crate::rings::{self, Comp, RingName, Style};

const OCENES: &[(&str, &str)] = &[("Fe", "ferrocene"), ("Ru", "ruthenocene"), ("Os", "osmocene"), ("Ni", "nickelocene"), ("Cr", "chromocene"), ("Co", "cobaltocene"), ("V", "vanadocene")];

/// 置換できる位置がすべて等価な母体の名前か (`ferrocenecarbaldehyde`)。
pub fn is_name(n: &str) -> bool {
    OCENES.iter().any(|x| x.1 == n)
}

/// 名前 `t` の母体がメタロセンか (括弧の中の置換基は見ない)。
pub fn is_parent(t: &str) -> bool {
    let mut depth = 0;
    let top: String = t
        .chars()
        .filter(|c| {
            depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
            depth == 0
        })
        .collect();
    OCENES.iter().any(|x| top.contains(&x.1[..x.1.len() - 1]))
}

pub fn is_metal(m: &Mol, a: usize) -> bool {
    m.sys_of[a].is_some() && ocene(m.el(a)).is_some()
}

fn ocene(el: &str) -> Option<&'static str> {
    OCENES.iter().find(|x| x.0 == el).map(|x| x.1)
}

/// 成分のシクロペンタジエニドの環: 環系の番号と陰イオンの炭素。
fn rings_of(m: &Mol) -> Vec<(usize, usize)> {
    let one = |s: usize| {
        let at = &m.systems[s];
        let set: BTreeSet<usize> = at.iter().copied().collect();
        let minus: Vec<usize> = at.iter().copied().filter(|&a| m.atoms[a].q == -1).collect();
        let plain = at.len() == 5 && at.iter().all(|&a| m.is_c(a) && m.atoms[a].rad == 0 && m.adj[a].iter().all(|&(b, o)| set.contains(&b) || o == 1));
        let ok = plain && minus.len() == 1 && at.iter().all(|&a| a == minus[0] || !rings::is_sat(m, a, &set));
        ok.then(|| (s, minus[0]))
    };
    (0..m.systems.len()).filter_map(one).collect()
}

/// 金属の陽イオンとシクロペンタジエニド 2 つを 1 つの環系にまとめる。まとめるものがなければ None。
/// 環を 2 つ以上もつ成分では、どの環も、環が 1 つだけの成分と組にする。
pub fn join(parts: &[Mol]) -> Option<Vec<Mol>> {
    let metals: Vec<usize> = (0..parts.len()).filter(|&i| matches!(&parts[i].atoms[..], [a] if a.q == 2 && ocene(&a.el).is_some())).collect();
    let mut cps: Vec<(usize, Vec<(usize, usize)>)> = (0..parts.len()).map(|i| (i, rings_of(&parts[i]))).filter(|x| !x.1.is_empty()).collect();
    if metals.is_empty() || cps.iter().map(|c| c.1.len()).sum::<usize>() != 2 * metals.len() || metals.iter().any(|&i| parts[i].atoms[0].el != parts[metals[0]].atoms[0].el) {
        return None;
    }
    // 環の多いもの、大きいものから、小さいものを組にする
    cps.sort_by_key(|x| std::cmp::Reverse((x.1.len(), parts[x.0].atoms.len())));
    let mut cps: std::collections::VecDeque<_> = cps.into();
    let mut used: Vec<usize> = metals.clone();
    let mut left = metals;
    let mut out: Vec<Mol> = Vec::new();
    while let Some((host, sites)) = cps.pop_front() {
        let mut w = parts[host].clone();
        used.push(host);
        for (s, a) in sites {
            let (guest, r) = cps.pop_back()?;
            let ([(t, b)], Some(i)) = (&r[..], left.pop()) else { return None };
            used.push(guest);
            attach(&mut w, (s, a), &parts[guest], (*t, *b), &parts[i]);
        }
        out.push(w);
    }
    out.extend((0..parts.len()).filter(|i| !used.contains(i)).map(|i| parts[i].clone()));
    Some(out)
}

/// `w` の環系 `s` (陰イオンの炭素 `a`) に金属と、もう 1 つの環をもつ成分 `m` をつなぐ。
fn attach(w: &mut Mol, (s, a): (usize, usize), m: &Mol, (t, b): (usize, usize), metal: &Mol) {
    let d = w.atoms.len();
    w.atoms.extend(m.atoms.iter().cloned());
    w.adj.extend(m.adj.iter().map(|l| l.iter().map(|&(b, o)| (b + d, o)).collect::<Vec<_>>()));
    w.ez.extend(m.ez.iter().map(|(&(a, b), &z)| ((a + d, b + d), z)));
    w.ring_bond.extend(m.ring_bond.iter().map(|&(a, b)| (a + d, b + d)));
    w.arom.extend(m.arom.iter().map(|&(a, b)| (a + d, b + d)));
    w.idle.extend(m.idle.iter().copied());
    w.systems.extend(m.systems.iter().enumerate().filter(|x| x.0 != t).map(|x| x.1.iter().map(|a| a + d).collect::<Vec<_>>()));
    let fe = w.atoms.len();
    w.atoms.push(Atom { q: 0, ..metal.atoms[0].clone() });
    w.adj.push(vec![]);
    for x in [a, b + d] {
        w.atoms[x].q = 0;
        w.adj[x].push((fe, 1));
        w.adj[fe].push((x, 1));
        w.ring_bond.insert(key(x, fe));
    }
    w.systems[s].extend(m.systems[t].iter().map(|a| a + d).chain([fe]));
    let core = w.systems[s].clone();
    w.arom.retain(|x| !core.contains(&x.0) || !core.contains(&x.1));
    w.sys_of = vec![None; w.atoms.len()];
    for (s, at) in w.systems.iter().enumerate() {
        for &a in at {
            w.sys_of[a] = Some(s);
        }
    }
}

/// [`attach`] でまとめた環系の名前と番号付け。金属には番号がない (大きい番号を仮に置く)。
pub fn ring_name(m: &Mol, sys: &[usize]) -> Option<RingName> {
    let fe = sys.iter().copied().find(|&a| ocene(m.el(a)).is_some())?;
    let name = ocene(m.el(fe))?;
    let [x, y] = m.adj[fe][..] else { return None };
    let cycle = |a: usize| -> Vec<Vec<usize>> {
        let mut c = vec![a];
        while let Some(&(b, _)) = m.adj[c[c.len() - 1]].iter().find(|b| sys.contains(&b.0) && b.0 != fe && !c.contains(&b.0)) {
            c.push(b);
        }
        rings::cycle_numberings(&c)
    };
    let (p, q) = (cycle(x.0), cycle(y.0));
    let mut nums = Vec::new();
    for (p, q) in [(&p, &q), (&q, &p)] {
        for a in p {
            for b in q {
                let mut n: HashMap<usize, Loc> = a.iter().enumerate().map(|(i, &x)| (x, Loc::num(i + 1))).collect();
                n.extend(b.iter().enumerate().map(|(i, &x)| (x, Loc::num(i + 1).primed(1))));
                n.insert(fe, Loc::num(99));
                nums.push(vec![n]);
            }
        }
    }
    let atoms: Vec<usize> = sys.to_vec();
    let fixed: BTreeSet<usize> = sys.iter().copied().collect();
    Some(RingName { comps: vec![Comp { atoms, name: name.into(), style: Style::Mancude, fixed, bars: vec![] }], links: vec![], nums, bi: false })
}
