//! 環集合 (P-28): 単結合 1 本ずつで枝分かれなしにつながった同じ環系 2〜6 個 (`1,1'-biphenyl`,
//! `2,2':6',2''-terpyridine`)。

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use crate::groups;
use crate::loc::Loc;
use crate::mol::{key, Mol};
use crate::rings::{self, Num, RingName, Style};

/// 1 つの環系として扱う環系の並びと、それをつなぐ結合。
#[derive(Debug, Clone)]
pub struct Chain {
    pub parts: Vec<Vec<usize>>,
    /// `parts[i]` と `parts[i + 1]` をつなぐ結合
    pub joints: Vec<[usize; 2]>,
}

/// 1 つの環集合にまとめる環系の数の上限 (P-28.3)。
const MOST: usize = 6;

/// 環系の骨格の名前。環集合の成分にできないものは None。
fn skeleton(m: &Mol, s: usize) -> Option<(String, bool)> {
    let v = rings::system_names(m, &m.systems[s]).ok()?;
    let [c] = &v.first()?.comps[..] else { return None };
    // `1,1'-bi(cyclohexane)`: 二重結合のある環は置換基にする
    let plain = c.style != Style::Ene || m.systems[s].iter().all(|&a| m.adj[a].iter().all(|&(b, o)| o == 1 || !m.ring_bond.contains(&key(a, b))));
    (plain && (c.fixed.is_empty() || crate::ocene::is_name(&c.name))).then(|| (c.name.clone(), c.style == Style::Mancude))
}

/// 同じ環系の並びを 1 つの環系にまとめた分子。並びがなければ None。
pub fn join(m: &Mol) -> Option<Mol> {
    let elements = |s: usize| {
        let mut v: Vec<&str> = m.systems[s].iter().map(|&a| m.el(a)).collect();
        v.sort();
        v
    };
    let mut known: BTreeMap<usize, Option<(String, bool)>> = BTreeMap::new();
    // 環系 → (隣の環系, こちらの原子, 向こうの原子)
    let mut next: BTreeMap<usize, Vec<(usize, usize, usize)>> = BTreeMap::new();
    for a in 0..m.atoms.len() {
        let Some(s) = m.sys_of[a] else { continue };
        for &(b, o) in &m.adj[a] {
            let Some(t) = m.sys_of[b].filter(|&t| t != s && a < b) else { continue };
            // 二重結合のつなぎ (P-28.2.2) は炭素どうしだけ
            if o != 1 && (o != 2 || !m.is_c(a) || !m.is_c(b)) || m.systems[s].len() != m.systems[t].len() || elements(s) != elements(t) {
                continue;
            }
            for x in [s, t] {
                known.entry(x).or_insert_with(|| skeleton(m, x));
            }
            if known[&s].is_some() && known[&s] == known[&t] {
                next.entry(s).or_default().push((t, a, b));
                next.entry(t).or_default().push((s, b, a));
            }
        }
    }
    if next.is_empty() {
        return None;
    }
    // 主特性基の付く環系
    let mut gs = groups::detect(m);
    let top = gs.iter().map(|g| g.suf.rank).min();
    gs.retain(|g| Some(g.suf.rank) == top);
    let mut free: BTreeSet<usize> = next.keys().copied().collect();
    let mut chosen: Vec<(Vec<usize>, Chain)> = Vec::new();
    while let Some(c) = longest(m, &next, &free, &gs) {
        c.0.iter().for_each(|s| {
            free.remove(s);
        });
        chosen.push(c);
    }
    if chosen.is_empty() {
        return None;
    }
    let mut w = m.clone();
    w.systems.clear();
    for s in 0..m.systems.len() {
        if chosen.iter().any(|c| c.0[1..].contains(&s)) {
            continue;
        }
        if let Some((_, c)) = chosen.iter().find(|c| c.0[0] == s) {
            w.pairs.insert(w.systems.len(), c.clone());
            w.systems.push(c.parts.concat());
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

/// 残りの環系 `free` の中で、環集合にする並び: 主特性基の多いもの、長いもの、つなぐ位置の小さいもの、置換基の多いもの。
fn longest(m: &Mol, next: &BTreeMap<usize, Vec<(usize, usize, usize)>>, free: &BTreeSet<usize>, gs: &[groups::Group]) -> Option<(Vec<usize>, Chain)> {
    // (環系の並び, 結合の並び)
    let mut st: Vec<(Vec<usize>, Vec<[usize; 2]>)> = free.iter().map(|&s| (vec![s], vec![])).collect();
    let mut all = Vec::new();
    while let Some((p, j)) = st.pop() {
        if p.len() > 1 && p[0] < *p.last().unwrap() {
            all.push((p.clone(), j.clone()));
        }
        let double = |j: &[usize; 2]| m.order(j[0], j[1]) == 2;
        // 二重結合でつなぐのは 2 つまで
        // メタロセンも 2 つまで (成分のロカントに ' がある)
        let ocene = m.systems[p[0]].iter().any(|&a| crate::ocene::is_metal(m, a));
        if p.len() == MOST || ocene && p.len() == 2 || j.iter().any(double) || all.len() > 4000 {
            continue;
        }
        for &(t, a, b) in &next[p.last().unwrap()] {
            if free.contains(&t) && !p.contains(&t) && (p.len() == 1 || !double(&[a, b])) {
                st.push(([&p[..], &[t]].concat(), [&j[..], &[[a, b]]].concat()));
            }
        }
    }
    let k = |x: &(Vec<usize>, Vec<[usize; 2]>)| {
        let n = gs.iter().filter(|g| g.anchors.iter().any(|&a| m.sys_of[a].is_some_and(|s| x.0.contains(&s)))).count();
        (Reverse(n), Reverse(x.0.len()))
    };
    let best = all.iter().map(k).min()?;
    all.retain(|x| k(x) == best);
    all.into_iter()
        .take(60)
        .filter_map(|(p, joints)| {
            let c = Chain { parts: p.iter().map(|&s| m.systems[s].clone()).collect(), joints };
            let subs: usize = c.parts.iter().flatten().map(|&a| m.adj[a].len()).sum();
            Some(((key_of(m, &c)?.0, Reverse(subs), p), c))
        })
        .min_by(|a, b| a.0.cmp(&b.0))
        .map(|((_, _, p), c)| (p, c))
}

/// 環系ごとの、つなぐ位置のロカント (小さい順、引用順)。
type Key = Vec<(Vec<Loc>, Vec<Loc>)>;

/// 最もよい向き (偽なら `parts` の逆順) と、環系ごとの番号付け。
#[allow(clippy::type_complexity)]
fn key_of(m: &Mol, c: &Chain) -> Option<(Key, Vec<bool>, Vec<RingName>)> {
    let names: Vec<RingName> = c.parts.iter().map(|p| rings::system_names(m, p).ok()?.into_iter().next()).collect::<Option<_>>()?;
    let of = |forward: bool| -> Key {
        let mut v: Key = names.iter().enumerate().map(|(i, r)| r.nums.iter().map(|n| at(c, i, &n[0], forward)).min().unwrap()).collect();
        if !forward {
            v.reverse();
        }
        v
    };
    let (f, b) = (of(true), of(false));
    let dirs = match f.cmp(&b) {
        std::cmp::Ordering::Less => vec![true],
        std::cmp::Ordering::Greater => vec![false],
        std::cmp::Ordering::Equal => vec![true, false],
    };
    Some((f.min(b), dirs, names))
}

/// 環系 `i` のつなぐ位置のロカント (小さい順, 引用順)。
fn at(c: &Chain, i: usize, n: &Num, forward: bool) -> (Vec<Loc>, Vec<Loc>) {
    let before = i.checked_sub(1).map(|k| c.joints[k][1]);
    let after = c.joints.get(i).map(|j| j[0]);
    let mut v: Vec<Loc> = before.into_iter().chain(after).map(|a| n[&a].clone()).collect();
    if !forward {
        v.reverse();
    }
    let mut s = v.clone();
    s.sort();
    (s, v)
}

/// 環集合の番号付け: つなぐ結合のロカントが小さく、小さいほうからプライムを増やす (P-28.2.1, P-28.3.1)。
pub fn name(m: &Mol, c: &Chain) -> Option<RingName> {
    let (_, dirs, names) = key_of(m, c)?;
    let k = names.len();
    let mut nums: Vec<Vec<Num>> = Vec::new();
    for forward in dirs {
        let mut sets: Vec<Vec<Num>> = vec![vec![]];
        for (i, r) in names.iter().enumerate() {
            let best = r.nums.iter().map(|n| at(c, i, &n[0], forward)).min()?;
            let own = r.nums.iter().any(|n| n[0].values().any(|l| l.primes > 0));
            let p = if forward { i } else { k - 1 - i } as u8 * (1 + u8::from(own));
            let good: Vec<Num> = r.nums.iter().filter(|n| at(c, i, &n[0], forward) == best).map(|n| n[0].iter().map(|(a, l)| (*a, l.primed(p))).collect()).collect();
            sets = sets.iter().flat_map(|s| good.iter().map(move |g| [&s[..], &[g.clone()]].concat())).take(512).collect();
        }
        nums.extend(sets);
    }
    let comps = names.into_iter().map(|r| r.comps.into_iter().next()).collect::<Option<_>>()?;
    Some(RingName { comps, links: c.joints.concat(), nums, bi: true })
}

/// 二重結合でつながった 2 つの環: `1,1'-bi(cyclopentylidene)`, `2,2'-biindolylidene` (P-28.2.2)。
pub fn ylidene_text(links: &[Loc], base: &str) -> String {
    let b = match base.strip_prefix("cyclo").and_then(|_| base.strip_suffix("ane")).filter(|_| !base.contains('[')) {
        Some(b) => format!("{b}ylidene"),
        None => format!("{}ylidene", base.strip_suffix('e').unwrap_or(base)),
    };
    text(links, &b)
}

/// `1,1'-biphenyl`, `1,1'-bi(cyclohexane)`, `2,2':6',2''-terpyridine`。`links`: つなぐ結合の両端のロカント。
pub fn text(links: &[Loc], base: &str) -> String {
    let mut v = links.to_vec();
    if v.first().map(|l| l.primes) > v.last().map(|l| l.primes) {
        v.reverse();
    }
    let l = v.chunks(2).map(crate::loc::join).collect::<Vec<_>>().join(":");
    let n = v.len() / 2 + 1;
    let ter = ["bi", "ter", "quater", "quinque", "sexi"][n - 2];
    match base {
        "benzene" => format!("{l}-{ter}phenyl"),
        // `bidibenzo…` は 2 つの `benzo` に見える
        b if b.starts_with("di") || b.starts_with("tri") || b.starts_with("tetra") => format!("{l}-{ter}({b})"),
        b if b.contains("cyclo[") || b.contains("spiro[") => format!("{l}-{ter}({b})"),
        // `bicyclopenta[c]pyrazole` は二環の名前に見える
        b if n == 2 && b.starts_with("cyclo") || b.starts_with("adamantan") || b == "cubane" => format!("{l}-{ter}({b})"),
        b if b.starts_with(|c: char| c.is_ascii_digit()) => format!("{l}-{ter}-{b}"),
        b => format!("{l}-{ter}{b}"),
    }
}
