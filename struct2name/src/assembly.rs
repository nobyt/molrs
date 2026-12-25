//! 環集合 (P-28): 単結合 1 本でつながった同じ環系 2 つ (`1,1'-biphenyl`, `2,2'-bipyridine`)。

use std::collections::BTreeMap;

use crate::loc::Loc;
use crate::mol::{key, Mol};
use crate::rings::{self, Num, RingName, Style};

/// 1 つの環系として扱う 2 つの環系と、それをつなぐ結合。
#[derive(Debug, Clone)]
pub struct Pair {
    pub parts: [Vec<usize>; 2],
    /// `parts[0]` の側、`parts[1]` の側
    pub joint: [usize; 2],
}

/// 環系の骨格の名前。環集合の成分にできないものは None。
fn skeleton(m: &Mol, s: usize) -> Option<(String, bool)> {
    let v = rings::system_names(m, &m.systems[s]).ok()?;
    let [c] = &v.first()?.comps[..] else { return None };
    // `1,1'-bi(cyclohexane)`: 二重結合のある環は置換基にする
    let plain = c.style != Style::Ene || !c.name.contains('[') && m.systems[s].iter().all(|&a| m.adj[a].iter().all(|&(b, o)| o == 1 || !m.ring_bond.contains(&key(a, b))));
    (plain && c.fixed.is_empty()).then(|| (c.name.clone(), c.style == Style::Mancude))
}

/// 同じ環系の対を 1 つの環系にまとめた分子。対がなければ None。3 つ以上続くもの (`terphenyl`) はまとめない。
pub fn join(m: &Mol) -> Option<Mol> {
    let elements = |s: usize| {
        let mut v: Vec<&str> = m.systems[s].iter().map(|&a| m.el(a)).collect();
        v.sort();
        v
    };
    let mut known: BTreeMap<usize, Option<(String, bool)>> = BTreeMap::new();
    let mut edges: Vec<(usize, usize, usize, usize)> = Vec::new();
    for a in 0..m.atoms.len() {
        let Some(s) = m.sys_of[a] else { continue };
        for &(b, o) in &m.adj[a] {
            let Some(t) = m.sys_of[b].filter(|&t| t != s && a < b) else { continue };
            if o != 1 || m.systems[s].len() != m.systems[t].len() || elements(s) != elements(t) {
                continue;
            }
            for x in [s, t] {
                known.entry(x).or_insert_with(|| skeleton(m, x));
            }
            if known[&s].is_some() && known[&s] == known[&t] {
                edges.push((s, t, a, b));
            }
        }
    }
    let degree = |s: usize| edges.iter().filter(|e| e.0 == s || e.1 == s).count();
    let chosen: Vec<_> = edges.iter().copied().filter(|e| degree(e.0) == 1 && degree(e.1) == 1).collect();
    if chosen.is_empty() {
        return None;
    }
    let mut w = m.clone();
    w.systems.clear();
    for s in 0..m.systems.len() {
        if chosen.iter().any(|e| e.1 == s) {
            continue;
        }
        if let Some(&(_, t, a, b)) = chosen.iter().find(|e| e.0 == s) {
            w.pairs.insert(w.systems.len(), Pair { parts: [m.systems[s].clone(), m.systems[t].clone()], joint: [a, b] });
            w.systems.push([&m.systems[s][..], &m.systems[t][..]].concat());
        } else {
            w.systems.push(m.systems[s].clone());
        }
    }
    for (s, v) in w.systems.iter().enumerate() {
        for &a in v {
            w.sys_of[a] = Some(s);
        }
    }
    Some(w)
}

/// 環集合の番号付け: つなぐ結合のロカントが小さく、小さいほうにプライムを付けない (P-28.2.1)。
pub fn name(m: &Mol, p: &Pair) -> Option<RingName> {
    let part = |i: usize| rings::system_names(m, &p.parts[i]).ok()?.into_iter().next();
    let (x, y) = (part(0)?, part(1)?);
    let mut best: Option<(Vec<Loc>, Vec<Vec<Num>>)> = None;
    for n in &x.nums {
        for k in &y.nums {
            for swap in [false, true] {
                let prime = |n: &Num, on: bool| -> Num { n.iter().map(|(a, l)| (*a, l.primed(u8::from(on)))).collect() };
                let v = vec![prime(&n[0], swap), prime(&k[0], !swap)];
                let mut at = vec![v[0][&p.joint[0]].clone(), v[1][&p.joint[1]].clone()];
                at.sort_by(|a, b| (a.primes, a).cmp(&(b.primes, b)));
                match &mut best {
                    Some(b) if b.0 < at => {}
                    Some(b) if b.0 == at => b.1.push(v),
                    _ => best = Some((at, vec![v])),
                }
            }
        }
    }
    let nums = best?.1;
    Some(RingName { comps: vec![x.comps.into_iter().next()?, y.comps.into_iter().next()?], links: p.joint.to_vec(), nums, bi: true })
}

/// `1,1'-biphenyl`, `1,1'-bi(cyclohexane)`, `4,4'-bipiperidine`。
pub fn text(joint: &[Loc], base: &str) -> String {
    let l = crate::loc::join(joint);
    match base {
        "benzene" => format!("{l}-biphenyl"),
        // `bidibenzo…` は 2 つの `benzo` に見える
        b if b.starts_with("di") || b.starts_with("tri") || b.starts_with("tetra") => format!("{l}-bi({b})"),
        b if b.starts_with("cyclo") && !b.contains('[') || b == "adamantane" || b == "cubane" => format!("{l}-bi({b})"),
        b if b.starts_with(|c: char| c.is_ascii_digit()) => format!("{l}-bi-{b}"),
        b => format!("{l}-bi{b}"),
    }
}
