//! 橋かけ縮合環の名前 (P-25.4): `1,4-methanonaphthalene`, `9,10-(epoxymethano)anthracene`。
//!
//! 環系から橋 (両端のほかは環の結合を 2 本しかもたない原子の並び) を外し、残りが縮合環として命名できる
//! 組み合わせのうち、環の数、原子の数、ヘテロ原子の少なさ、環系の順位の順に最もよいものを選ぶ。

use std::cmp::Reverse;
use std::collections::BTreeSet;

use crate::loc::Loc;
use crate::mol::Mol;
use crate::rings::{a_rank, block_bonds, is_sat, Bars, Num};
use crate::fused;

/// 橋 1 本。
struct Bridge {
    /// 橋の原子 (`ends.0` の側から)
    atoms: Vec<usize>,
    ends: (usize, usize),
    text: String,
    /// 複合の橋、または端を区別する橋: ロカントは `ends` の順に書く
    directed: bool,
    /// 橋頭と二重結合を分け合う (`metheno`)
    shared: bool,
    /// 環の橋 (`[1,2]benzeno`): `ends` の橋頭に付く環の原子。`atoms` は環の順
    gates: Option<(usize, usize)>,
}

pub struct Bridged {
    pub name: String,
    pub nums: Vec<Num>,
    /// 名前が不飽和を決めている橋の原子 (hydro の対象にしない)
    pub fixed: BTreeSet<usize>,
    pub bars: Vec<Bars>,
}

/// 同じ元素の並び (単純な橋) の名前と、並べ替えの順位。`first`: 名前の先頭か。
fn simple(m: &Mol, run: &[usize], unsat: &BTreeSet<usize>, first: bool) -> Option<(String, (usize, Reverse<usize>))> {
    let el = m.el(run[0]);
    let u: Vec<bool> = run.iter().map(|a| unsat.contains(a)).collect();
    // `…-5,10-azanodibenzo[a,d][7]annulen-12-ium` (P-73.3.1)
    let onium = |a: usize| m.el(a) == "N" && m.atoms[a].q == 1 && m.adj[a].iter().all(|x| x.1 == 1) && m.adj[a].len() + usize::from(m.atoms[a].h) == 4;
    if run.iter().any(|&a| m.atoms[a].q != 0 && !onium(a) || m.lambda(a).is_some()) {
        return None;
    }
    let ep = |s: &str| if first { format!("ep{s}") } else { s.trim_start_matches('i').to_string() };
    let t = match (el, &u[..]) {
        ("C", [true]) => "metheno".to_string(),
        ("C", [true, true]) => "etheno".into(),
        ("C", [true, true, false]) => "prop[1]eno".into(),
        ("C", [true, true, false, false]) => "but[1]eno".into(),
        ("C", [false, true, true, false]) => "but[2]eno".into(),
        ("C", [true, true, true, true]) => "buta[1,3]dieno".into(),
        ("C", v) if v.len() <= 12 && v.iter().all(|x| !x) => format!("{}ano", name2struct::lexicon::stem(v.len() as u32)),
        ("O", [_]) => ep("oxy"),
        ("O", [_, _]) => ep("idioxy"),
        ("S", [_]) => "sulfano".into(),
        ("S", [_, _]) => "disulfano".into(),
        ("Se", [_]) => "selano".into(),
        ("Te", [_]) => "tellano".into(),
        ("N", [true]) => "azeno".into(),
        ("N", [false]) => "azano".into(),
        ("N", [false, false]) => "diazano".into(),
        ("N", [true, true]) => "diazeno".into(),
        ("P", [false]) => "phosphano".into(),
        ("Si", [false]) => "silano".into(),
        ("Ge", [false]) => "germano".into(),
        ("Sn", [false]) => "stannano".into(),
        ("B", [false]) => "borano".into(),
        _ => return None,
    };
    Some((t, (if el == "C" { 99 } else { a_rank(el) }, Reverse(run.len()))))
}

/// 橋の名前。両方の向きを試し、名前の決まり (P-25.4.2.3.1) に合うほうを取る。
fn describe(m: &Mol, path: &[usize], ends: (usize, usize), unsat: &BTreeSet<usize>) -> Option<Bridge> {
    let mut best: Option<(Vec<((usize, Reverse<usize>), String)>, Bridge)> = None;
    for rev in [false, true] {
        let mut atoms = path.to_vec();
        let mut e = ends;
        if rev {
            atoms.reverse();
            e = (e.1, e.0);
        }
        let mut runs: Vec<Vec<usize>> = Vec::new();
        for &a in &atoms {
            match runs.last_mut() {
                Some(r) if m.el(r[0]) == m.el(a) => r.push(a),
                _ => runs.push(vec![a]),
            }
        }
        let parts: Option<Vec<_>> = runs.iter().enumerate().map(|(i, r)| simple(m, r, unsat, i == 0)).collect();
        let Some(parts) = parts else { continue };
        let is_shared = |t: &str| t == "metheno" || t == "azeno";
        // 橋頭と二重結合を分け合うのは最後の成分だけ
        if parts[..parts.len() - 1].iter().any(|p| is_shared(&p.0)) {
            continue;
        }
        let shared = is_shared(&parts.last()?.0);
        let text: String = parts.iter().map(|p| p.0.as_str()).collect();
        let k: Vec<_> = parts.iter().map(|p| (p.1, p.0.clone())).collect();
        let text = if parts.len() > 1 || shared { format!("({text})") } else { text };
        let directed = parts.len() > 1 || text.contains("prop[") || text.contains("but[1");
        let b = Bridge { atoms, ends: e, text, directed, shared, gates: None };
        match &best {
            Some((k0, b0)) if *k0 <= k => {
                if *k0 == k && b0.text == b.text {
                    // 前後対称
                    best.as_mut()?.1.directed = false;
                }
            }
            _ => best = Some((k, b)),
        }
    }
    best.map(|b| b.1)
}

/// 環の橋 (P-25.4.2.1.3, .5): 2 つの原子だけで残りの環系に付く単環。
fn ring_bridges(m: &Mol, atoms: &[usize]) -> Vec<Bridge> {
    let mut out = Vec::new();
    for ring in fused::small_rings(m, atoms) {
        if ring.len() > 7 || ring.iter().any(|&a| m.atoms[a].q != 0 || m.lambda(a).is_some()) {
            continue;
        }
        // (橋頭, 環の原子)
        let links: Vec<(usize, usize)> = ring
            .iter()
            .copied()
            .flat_map(|a| m.adj[a].iter().map(move |x| (x.0, a)))
            .filter(|&(x, a)| !ring.contains(&x) && m.ring_bond.contains(&crate::mol::key(a, x)) && atoms.contains(&x))
            .collect();
        let [(h1, g1), (h2, g2)] = links[..] else { continue };
        if h1 == h2 || g1 == g2 || m.order(h1, g1) != 1 || m.order(h2, g2) != 1 || m.arom.contains(&crate::mol::key(h1, g1)) || m.arom.contains(&crate::mol::key(h2, g2)) {
            continue;
        }
        let cyc = crate::rings::cycle_order(m, &ring);
        if cyc.len() != ring.len() {
            continue;
        }
        let nums = crate::rings::best_cycle(m, &cyc);
        let els: Vec<&str> = nums[0].iter().map(|&a| m.el(a)).collect();
        let Some((word, _)) = name2struct::lexicon::BRIDGE_RINGS.iter().find(|x| x.1.split(' ').eq(els.iter().copied())) else { continue };
        // 付け根の低い番号付け。橋頭は付け根の順に書く (`10,5-[2,3]furanobenzo[g]quinoline`)
        let at = |v: &Vec<usize>, a: usize| v.iter().position(|&x| x == a).map_or(0, |i| i + 1);
        let mut ways: Vec<((usize, usize), (usize, usize), (usize, usize))> = nums
            .iter()
            .flat_map(|v| {
                let (a, b) = (at(v, g1), at(v, g2));
                [((a, b), (h1, h2), (g1, g2)), ((b, a), (h2, h1), (g2, g1))]
            })
            .filter(|w| w.0 .0 < w.0 .1)
            .collect();
        ways.sort();
        let Some(&(locs, ends, gates)) = ways.first() else { continue };
        let directed = !ways.iter().any(|w| w.0 == locs && w.1 != ends);
        out.push(Bridge { atoms: cyc, ends, text: format!("[{},{}]{word}", locs.0, locs.1), directed, shared: false, gates: Some(gates) });
    }
    out
}

/// 外すと環が合わせて `weight` 個減る橋の組 (3 本まで)。
fn sets_of(segs: &[Bridge], weight: usize) -> Vec<Vec<usize>> {
    let of = |i: usize| 1 + usize::from(segs[i].gates.is_some());
    let mut out = Vec::new();
    let mut open: Vec<(Vec<usize>, usize)> = vec![(vec![], 0)];
    while let Some((v, w)) = open.pop() {
        if w == weight {
            out.push(v);
            continue;
        }
        if v.len() == 3 || !v.is_empty() && segs.len() > 24 {
            continue;
        }
        for i in v.last().map_or(0, |x| x + 1)..segs.len() {
            if w + of(i) <= weight {
                open.push(([&v[..], &[i]].concat(), w + of(i)));
            }
        }
        if open.len() + out.len() > 20_000 {
            return vec![];
        }
    }
    out
}

/// `atoms` が切断点のない 1 つの環系か。
fn biconnected(m: &Mol, atoms: &[usize]) -> bool {
    let n = atoms.len();
    let ix = |a: usize| atoms.iter().position(|&x| x == a);
    let mut adj = vec![vec![]; n];
    for (a, b) in block_bonds(m, atoms) {
        let (Some(a), Some(b)) = (ix(a), ix(b)) else { return false };
        adj[a].push(b);
        adj[b].push(a);
    }
    if adj.iter().any(|v| v.len() < 2) {
        return false;
    }
    (0..=n).all(|cut| {
        let s = usize::from(cut == 0);
        let mut seen = vec![false; n];
        let mut st = vec![s];
        seen[s] = true;
        let mut k = 1;
        while let Some(x) = st.pop() {
            for &y in &adj[x] {
                if y != cut && !seen[y] {
                    seen[y] = true;
                    k += 1;
                    st.push(y);
                }
            }
        }
        k + usize::from(cut < n) == n
    })
}

/// 橋の候補: 環の結合を 3 本以上もつ原子の間の、結合 2 本の原子の並び。
fn segments(m: &Mol, atoms: &[usize]) -> Vec<(Vec<usize>, (usize, usize))> {
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let nb = |a: usize| -> Vec<usize> { m.adj[a].iter().map(|x| x.0).filter(|&b| set.contains(&b) && m.ring_bond.contains(&crate::mol::key(a, b))).collect() };
    let mut out = Vec::new();
    for &a in atoms {
        if nb(a).len() < 3 {
            continue;
        }
        for s in nb(a) {
            let (mut prev, mut cur) = (a, s);
            let mut path = Vec::new();
            loop {
                let v = nb(cur);
                if v.len() != 2 {
                    break;
                }
                path.push(cur);
                let next = if v[0] == prev { v[1] } else { v[0] };
                prev = cur;
                cur = next;
            }
            // 片方の向きだけ残す
            if !path.is_empty() && cur != a && (path[0], a) <= (path[path.len() - 1], cur) && path.len() <= 14 {
                out.push((path, (a, cur)));
            }
        }
    }
    out
}

type Seniority = (bool, usize, Vec<Reverse<usize>>, Vec<usize>, Vec<Loc>, Vec<(usize, Loc)>, Vec<Loc>);

/// 縮合環系どうしの順位 (P-44.2.2.2)。
fn seniority(m: &Mol, atoms: &[usize], nums: &[Num]) -> Seniority {
    let het: Vec<usize> = atoms.iter().copied().filter(|&a| !m.is_c(a)).collect();
    let mut ranks: Vec<usize> = het.iter().map(|&a| a_rank(m.el(a))).collect();
    ranks.sort();
    let mut sizes: Vec<Reverse<usize>> = fused::small_rings(m, atoms).iter().map(|r| Reverse(r.len())).collect();
    sizes.sort();
    let locs = nums
        .iter()
        .map(|n| {
            let mut v: Vec<Loc> = het.iter().map(|a| n[a].clone()).collect();
            v.sort();
            v
        })
        .min()
        .unwrap_or_default();
    // 上位の元素の位置 (`cyclopenta[d][1,2]oxathiole` は `[c]` より O が低い)、縮合炭素の位置
    let sorted = |mut v: Vec<(usize, Loc)>| {
        v.sort();
        v
    };
    let kinds = nums.iter().map(|n| sorted(het.iter().map(|a| (a_rank(m.el(*a)), n[a].clone())).collect())).min().unwrap_or_default();
    let on: Vec<usize> = atoms.iter().copied().filter(|&a| m.is_c(a) && m.adj[a].iter().filter(|x| atoms.contains(&x.0) && m.ring_bond.contains(&crate::mol::key(a, x.0))).count() > 2).collect();
    let edge = nums.iter().map(|n| sorted(on.iter().map(|a| (0, n[a].clone())).collect())).min().unwrap_or_default().into_iter().map(|x| x.1).collect();
    (!het.iter().any(|&a| m.el(a) == "N") && !het.is_empty(), ranks.first().copied().unwrap_or(99), sizes, ranks, locs, kinds, edge)
}

pub fn names(m: &Mol, atoms: &[usize]) -> Vec<Bridged> {
    if atoms.len() > 70 {
        return vec![];
    }
    let all: BTreeSet<usize> = atoms.iter().copied().collect();
    let unsat: BTreeSet<usize> = atoms.iter().copied().filter(|&a| !is_sat(m, a, &all)).collect();
    let mut segs: Vec<Bridge> = segments(m, atoms).into_iter().filter_map(|(p, e)| describe(m, &p, e, &unsat)).collect();
    segs.extend(ring_bridges(m, atoms));
    if segs.is_empty() || segs.len() > 40 {
        return vec![];
    }
    // 環の多く残るものから (P-25.4.3.4.2 (a))
    for weight in 1..=4 {
        let level = sets_of(&segs, weight);
        if level.len() > 1500 {
            break;
        }
        // 残る環系: 原子が多く、ヘテロ原子の少ないものから
        let mut sets: Vec<((Reverse<usize>, usize), Vec<usize>, Vec<usize>)> = Vec::new();
        for c in &level {
            let gone: BTreeSet<usize> = c.iter().flat_map(|&i| segs[i].atoms.iter().copied()).collect();
            // 独立な橋だけ: 橋頭は縮合環の上にある
            if c.iter().any(|&i| gone.contains(&segs[i].ends.0) || gone.contains(&segs[i].ends.1)) {
                continue;
            }
            let rest: Vec<usize> = atoms.iter().copied().filter(|a| !gone.contains(a)).collect();
            let het = rest.iter().filter(|&&a| !m.is_c(a)).count();
            sets.push(((Reverse(rest.len()), het), c.clone(), rest));
        }
        sets.sort_by(|a, b| a.0.cmp(&b.0));
        let mut found: Option<((Reverse<usize>, usize), (Seniority, usize, Vec<Loc>, Reverse<usize>), Bridged)> = None;
        for (k, c, rest) in sets {
            if found.as_ref().is_some_and(|f| f.0 != k) {
                break;
            }
            if !biconnected(m, &rest) {
                continue;
            }
            for (name, nums) in fused::names(m, &rest) {
                let shared = c.iter().filter(|&&i| segs[i].shared).count();
                let sen = seniority(m, &rest, &nums);
                let Some((locs, b)) = assemble(m, &name, &nums, &c, &segs) else { continue };
                // 残る環系の二重結合が多いほう (P-25.4.3.4.2 (j)): `2H,7H-4a,7-ethano-1-benzopyran`
                let key = (sen, shared, locs, Reverse(rest.iter().filter(|a| unsat.contains(a)).count()));
                match found.as_mut() {
                    // 同じ名前になる別の橋の選び方 (`4,6-methano` の 5 位と 8 位): 番号は置換基で選ぶ
                    Some(f) if f.1 == key && f.2.name == b.name => {
                        f.2.nums.extend(b.nums);
                        f.2.bars.extend(b.bars);
                    }
                    Some(f) if f.1 <= key => {}
                    _ => found = Some((k, key, b)),
                }
            }
        }
        if let Some((_, _, b)) = found {
            return vec![b];
        }
    }
    vec![]
}

/// 橋を付けた名前と番号付け。橋の位置のロカント (昇順) も返す。
fn assemble(m: &Mol, name: &str, nums: &[Num], c: &[usize], segs: &[Bridge]) -> Option<(Vec<Loc>, Bridged)> {
    // 同じ橋はまとめ、アルファベット順に並べる
    let alpha = |t: &str| t.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>();
    let mut best: Option<((Vec<Loc>, Vec<Loc>, Vec<Loc>), String, Vec<Num>)> = None;
    for num in nums {
        let mut v: Vec<(String, Vec<Loc>, &Bridge)> = c
            .iter()
            .map(|&i| {
                let b = &segs[i];
                let mut l = vec![num[&b.ends.0].clone(), num[&b.ends.1].clone()];
                if !b.directed {
                    l.sort();
                }
                (b.text.clone(), l, b)
            })
            .collect();
        v.sort_by(|a, b| (alpha(&a.0), &a.0, &a.1).cmp(&(alpha(&b.0), &b.0, &b.1)));
        let cited: Vec<Loc> = v.iter().flat_map(|x| x.1.clone()).collect();
        let mut sorted = cited.clone();
        sorted.sort();
        // 橋の原子の番号
        let mut full = num.clone();
        let mut next = num.values().map(|l| l.n).max()? as usize + 1;
        let mut order: Vec<&Bridge> = v.iter().map(|x| x.2).collect();
        order.sort_by_cached_key(|b| {
            let mut k = [num[&b.ends.0].clone(), num[&b.ends.1].clone()];
            k.sort();
            k.reverse();
            Reverse(k)
        });
        let mut het = Vec::new();
        for b in order {
            let mut a = b.atoms.clone();
            if let Some(g) = b.gates {
                // 環の橋: 高い橋頭の側の付け根から、ヘテロ原子、もう 1 つの付け根の順に低く (P-25.4.4.1)
                let (from, to) = if num[&b.ends.1] > num[&b.ends.0] { (g.1, g.0) } else { (g.0, g.1) };
                let i = a.iter().position(|&x| x == from)?;
                a.rotate_left(i);
                let mut back = a.clone();
                back[1..].reverse();
                let key = |v: &Vec<usize>| ((0..v.len()).filter(|&i| !m.is_c(v[i])).collect::<Vec<_>>(), v.iter().position(|&x| x == to));
                a = std::cmp::min_by_key(a, back, key);
            } else if num[&b.ends.1] > num[&b.ends.0] {
                a.reverse();
            }
            for x in a {
                if !m.is_c(x) {
                    het.push(Loc::num(next));
                }
                full.insert(x, Loc::num(next));
                next += 1;
            }
        }
        let key = (sorted, cited, het);
        if best.as_ref().is_some_and(|b| key > b.0) {
            continue;
        }
        if let Some(b) = best.as_mut().filter(|b| b.0 == key) {
            b.2.push(full);
            continue;
        }
        let mut text = String::new();
        let mut i = 0;
        while i < v.len() {
            let j = (i..v.len()).find(|&j| v[j].0 != v[i].0).unwrap_or(v.len());
            let l: Vec<String> = v[i..j].iter().map(|x| crate::loc::join(&x.1)).collect();
            let composite = v[i].2.directed || v[i].0.starts_with('(') && !v[i].2.shared || v[i].0.starts_with("di");
            let mult = match (j - i, composite) {
                (1, _) => "",
                (2, false) => "di",
                (3, false) => "tri",
                (2, true) => "bis",
                (3, true) => "tris",
                _ => return None,
            };
            let body = if composite && !v[i].0.starts_with('(') && j - i > 1 { format!("({})", v[i].0) } else { v[i].0.clone() };
            if i > 0 {
                text.push('-');
            }
            text.push_str(&format!("{}-{mult}{body}", l.join(":")));
            i = j;
        }
        // `3a,7a-ethano-2-benzothiophene`, `…-4,6-methano[1,3,2]benzodioxaborole` (P-25.4.3.4, P-44.2.2)
        match name.split_once('-') {
            Some((l, _)) if l.bytes().all(|c| c.is_ascii_digit()) => text.push_str(&format!("-{name}")),
            _ => text.push_str(&fused::bracketed(name)),
        }
        best = Some((key, text, vec![full]));
    }
    let (k, name, nums) = best?;
    let fixed = c.iter().filter(|&&i| !segs[i].shared && segs[i].gates.is_none()).flat_map(|&i| segs[i].atoms.iter().copied()).chain(
        // `(methanooxymetheno)`: 橋頭と二重結合を分け合う最後の原子のほか
        c.iter().filter(|&&i| segs[i].shared).flat_map(|&i| segs[i].atoms[..segs[i].atoms.len() - 1].iter().copied()),
    );
    let fixed: BTreeSet<usize> = fixed.collect();
    let cut = c
        .iter()
        .filter_map(|&i| segs[i].gates.map(|g| (segs[i].ends, g)))
        .flat_map(|(e, g)| [crate::mol::key(e.0, g.0), crate::mol::key(e.1, g.1)])
        .collect();
    Some((k.0, Bridged { name, nums, bars: vec![Bars { atoms: c.iter().flat_map(|&i| segs[i].atoms.iter().copied()).collect(), fixed: fixed.clone(), cut }], fixed }))
}
