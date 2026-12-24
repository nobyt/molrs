//! von Baeyer 命名 (P-23.2): 主環・主橋・副橋を選んで番号を付ける。

use std::collections::{BTreeSet, HashMap};

use crate::loc::Loc;
use crate::mol::Mol;
use crate::rings::{hetero_key, replacement_prefix, Num};

type Cand = (Vec<usize>, [usize; 3], Vec<(usize, usize, usize)>);

/// (不飽和の語尾の前までの名前, 同じ名前になる番号付け)
pub fn von_baeyer(m: &Mol, atoms: &[usize], bonds: &[(usize, usize)]) -> Option<(String, Vec<Num>)> {
    let n = atoms.len();
    let nr = bonds.len() + 1 - n;
    let idx: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    let eb: Vec<(usize, usize)> = bonds.iter().map(|&(a, b)| (idx[&a], idx[&b])).collect();
    let mut adj = vec![vec![]; n];
    for (e, &(a, b)) in eb.iter().enumerate() {
        adj[a].push((b, e));
        adj[b].push((a, e));
    }
    let cycles = main_rings(n, &adj)?;
    // ---- 主環と主橋 ----
    let mut best_bridge = 0usize;
    let mut picks: Vec<(Vec<usize>, Vec<usize>)> = Vec::new(); // (環の順, 橋: p, 橋の原子.., q)
    for cyc in &cycles {
        let on: BTreeSet<usize> = cyc.iter().copied().collect();
        let mut paths: Vec<Vec<usize>> = Vec::new();
        let mut budget = 200_000usize;
        for &p in cyc {
            let mut path = vec![p];
            bridge_paths(&adj, &on, cyc, p, &mut path, &mut paths, &mut budget);
        }
        for p in paths {
            let l = p.len() - 2;
            if l > best_bridge {
                best_bridge = l;
                picks.clear();
            }
            if l == best_bridge {
                picks.push((cyc.clone(), p));
            }
        }
    }
    let main = cycles[0].len();
    let split = |cyc: &Vec<usize>, br: &Vec<usize>| -> usize {
        let i = cyc.iter().position(|x| *x == br[0]).unwrap();
        let j = cyc.iter().position(|x| x == br.last().unwrap()).unwrap();
        let d = i.abs_diff(j);
        d.max(main - d) - 1
    };
    let bal = picks.iter().map(|(c, b)| split(c, b)).min()?;
    picks.retain(|(c, b)| split(c, b) == bal);
    if picks.len() > 4000 {
        picks.truncate(4000);
    }
    // ---- 番号付け ----
    let mut best: Option<Vec<(usize, usize, usize)>> = None;
    let mut keep: Vec<Cand> = Vec::new();
    for (cyc, br) in &picks {
        // br は両方の向きで列挙されているので、p = br[0] を主橋頭 1 とする
        let i = cyc.iter().position(|x| *x == br[0]).unwrap();
        for dir in [1usize, main - 1] {
            let order: Vec<usize> = (0..main).map(|k| cyc[(i + k * dir) % main]).collect();
            if order[bal + 1] != *br.last().unwrap() {
                continue;
            }
            let mut order = order;
            order.extend(&br[1..br.len() - 1]);
            for (ord, sec) in secondary(&eb, &adj, order, br) {
                let mut k = sec.clone();
                // 上付きの番号: 全部を低い順に比べる
                k.sort_by_key(|&(l, lo, hi)| (std::cmp::Reverse(l), lo, hi));
                let mut sup: Vec<usize> = sec.iter().flat_map(|x| [x.1, x.2]).collect();
                sup.sort();
                let score: Vec<(usize, usize, usize)> = sec_score(&sec, &sup);
                match best.as_ref().map(|b| score.cmp(b)) {
                    Some(std::cmp::Ordering::Greater) => continue,
                    Some(std::cmp::Ordering::Equal) => {}
                    _ => {
                        best = Some(score);
                        keep.clear();
                    }
                }
                keep.push((ord, [bal, main - 2 - bal, best_bridge], sec));
            }
        }
    }
    let to_num = |o: &[usize]| -> Num { o.iter().enumerate().map(|(i, &a)| (atoms[a], Loc::num(i + 1))).collect() };
    let mut nums: Vec<(Num, String)> = Vec::new();
    for (o, mainb, sec) in &keep {
        let mut s: Vec<(usize, usize, usize)> = sec.clone();
        let base = mainb.iter().sum::<usize>() + 2;
        // 独立の副橋を先に、大きい橋から、番号の低いものから
        s.sort_by_key(|&(l, lo, hi)| (hi > base, std::cmp::Reverse(l), lo, hi));
        let mut d = format!("{}.{}.{}", mainb[0], mainb[1], mainb[2]);
        for (l, lo, hi) in s {
            d.push_str(&format!(".{l}^{{{lo},{hi}}}"));
        }
        nums.push((to_num(o), d));
    }
    let hk = nums.iter().map(|x| hetero_key(m, &x.0)).min()?;
    nums.retain(|x| hetero_key(m, &x.0) == hk);
    let d = nums.iter().map(|x| x.1.clone()).min()?;
    nums.retain(|x| x.1 == d);
    let mut out: Vec<Num> = Vec::new();
    for (x, _) in nums {
        if !out.contains(&x) {
            out.push(x);
        }
        if out.len() >= 64 {
            break;
        }
    }
    let ring = if nr == 2 { "bi".to_string() } else { crate::text::di(nr) };
    let pre = replacement_prefix(m, &out[0])?;
    Some((format!("{pre}{ring}cyclo[{d}]{}", name2struct::lexicon::stem(n as u32)), out))
}

fn sec_score(sec: &[(usize, usize, usize)], sup: &[usize]) -> Vec<(usize, usize, usize)> {
    // 大きい副橋を優先し (P-23.2.5.1.1)、つぎに上付きの番号を低く
    let mut lens: Vec<usize> = sec.iter().map(|x| x.0).collect();
    lens.sort_by(|a, b| b.cmp(a));
    let mut v: Vec<(usize, usize, usize)> = lens.iter().map(|&l| (usize::MAX - l, 0, 0)).collect();
    v.extend(sup.iter().map(|&s| (s, 0, 0)));
    let mut s: Vec<(usize, usize, usize)> = sec.to_vec();
    s.sort_by_key(|&(l, lo, hi)| (std::cmp::Reverse(l), lo, hi));
    v.extend(s.iter().map(|x| (x.1, x.2, 0)));
    v
}

/// 主環の探索の手数の上限。フラーレンのような大きい網目では打ち切り、見つけた中で最大の環を使う。
const RING_BUDGET: usize = 3_000_000;
/// 打ち切ったときに、原子の順を変えて探し直す回数と、1 回の手数。
const RETRIES: usize = 60;
const RETRY_BUDGET: usize = 60_000;
/// 探し直しで集める環の数の上限。
const MANY_RINGS: usize = 300;

/// 枝分かれのない鎖を 1 本の辺にまとめたグラフの辺。
struct Chain {
    /// 両端 (次数 3 以上の原子) と、その間の原子 (`a` から `b` の順)
    ends: [usize; 2],
    inner: Vec<usize>,
}

struct Search<'a> {
    chains: &'a [Chain],
    at: &'a [Vec<usize>],
    /// 原子ごとの、環に入ったときの長さへの寄与の上限の 2 倍
    gain: &'a [usize],
    start: usize,
    used: Vec<bool>,
    path: Vec<usize>,
    best: usize,
    out: Vec<Vec<usize>>,
    budget: usize,
}

impl Search<'_> {
    /// `len` は今までの長さ、`room` は `start` と、まだ通っていない原子の寄与の合計。
    fn go(&mut self, u: usize, len: usize, room: usize) {
        for &c in &self.at[u] {
            if self.budget == 0 {
                return;
            }
            self.budget -= 1;
            let ch = &self.chains[c];
            let v = if ch.ends[0] == u { ch.ends[1] } else { ch.ends[0] };
            let l = len + ch.inner.len() + 1;
            if v == self.start {
                // 逆回りは同じ環
                if self.path.is_empty() || self.path[0] >= c || l < self.best {
                    continue;
                }
                if l > self.best {
                    self.best = l;
                    self.out.clear();
                }
                let mut p = self.path.clone();
                p.push(c);
                self.out.push(p);
            } else if v > self.start && !self.used[v] {
                // 残りの原子を全部通っても届かないなら捨てる
                if 2 * l + room < 2 * self.best {
                    continue;
                }
                self.used[v] = true;
                self.path.push(c);
                self.go(v, l, room - self.gain[v]);
                self.path.pop();
                self.used[v] = false;
            }
        }
    }
}

/// 最大の環。小さい環系では全部。大きい網目では探索を打ち切り、深さ優先の運に左右されない
/// ように、原子の順を変えて何度か探した中の最大のもの。
fn main_rings(n: usize, adj: &[Vec<(usize, usize)>]) -> Option<Vec<Vec<usize>>> {
    let (mut rings, whole) = rings_within(n, adj, RING_BUDGET)?;
    if whole {
        return Some(rings);
    }
    let mut seed = 1usize;
    for _ in 0..RETRIES {
        let mut at: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345) & 0x7fff_ffff;
            at.swap(i, (seed >> 8) % (i + 1));
        }
        // at[i]: 新しい番号 i の原子
        let mut new = vec![0; n];
        for (i, &a) in at.iter().enumerate() {
            new[a] = i;
        }
        let moved: Vec<Vec<(usize, usize)>> = at.iter().map(|&a| adj[a].iter().map(|&(b, e)| (new[b], e)).collect()).collect();
        let Some((more, _)) = rings_within(n, &moved, RETRY_BUDGET) else { continue };
        if more[0].len() > rings[0].len() {
            rings.clear();
        } else if more[0].len() < rings[0].len() {
            continue;
        }
        rings.extend(more.into_iter().map(|r| r.into_iter().map(|i| at[i]).collect::<Vec<_>>()));
        if rings.len() >= MANY_RINGS {
            rings.truncate(MANY_RINGS);
            break;
        }
    }
    Some(rings)
}

/// 手数の上限の中で見つかった最大の環と、調べ尽くしたかどうか。
fn rings_within(n: usize, adj: &[Vec<(usize, usize)>], budget: usize) -> Option<(Vec<Vec<usize>>, bool)> {
    let hub = |a: usize| adj[a].len() > 2;
    let mut chains: Vec<Chain> = Vec::new();
    for a in (0..n).filter(|&a| hub(a)) {
        for &(first, _) in &adj[a] {
            let (mut prev, mut u) = (a, first);
            let mut inner = Vec::new();
            while !hub(u) {
                inner.push(u);
                let v = adj[u].iter().find(|x| x.0 != prev)?.0;
                (prev, u) = (u, v);
            }
            // 両端から 1 度ずつ見つかる
            if a < u {
                chains.push(Chain { ends: [a, u], inner });
            }
        }
    }
    let mut at = vec![vec![]; n];
    for (i, c) in chains.iter().enumerate() {
        at[c.ends[0]].push(i);
        at[c.ends[1]].push(i);
    }
    let mut gain = vec![0; n];
    for a in 0..n {
        // 長い鎖から試すと早くよい上限がつく
        at[a].sort_by_key(|&c: &usize| std::cmp::Reverse(chains[c].inner.len()));
        gain[a] = at[a].iter().take(2).map(|&c| chains[c].inner.len() + 1).sum();
    }
    let mut s = Search { chains: &chains, at: &at, gain: &gain, start: 0, used: vec![false; n], path: vec![], best: 3, out: vec![], budget };
    let mut room: usize = gain.iter().sum();
    for a in (0..n).filter(|&a| hub(a)) {
        s.start = a;
        s.go(a, 0, room);
        room -= gain[a];
    }
    let rings: Vec<Vec<usize>> = s
        .out
        .iter()
        .map(|p| {
            let c0 = &chains[p[0]];
            // 始点は最初の鎖と最後の鎖が共有する原子
            let last = &chains[*p.last().unwrap()];
            let mut u = if p.len() == 2 { c0.ends[0] } else if last.ends.contains(&c0.ends[0]) { c0.ends[0] } else { c0.ends[1] };
            let mut cyc = Vec::new();
            for &c in p {
                cyc.push(u);
                let ch = &chains[c];
                if ch.ends[0] == u {
                    cyc.extend(&ch.inner);
                    u = ch.ends[1];
                } else {
                    cyc.extend(ch.inner.iter().rev());
                    u = ch.ends[0];
                }
            }
            cyc
        })
        .collect();
    let whole = s.budget > 0;
    (!rings.is_empty()).then_some((rings, whole))
}

/// `p` から環の外だけを通って別の環の原子へ行く単純路 (両方の向きで出る)。
fn bridge_paths(adj: &[Vec<(usize, usize)>], on: &BTreeSet<usize>, cyc: &[usize], p: usize, path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>, budget: &mut usize) {
    let u = *path.last().unwrap();
    for &(v, _) in &adj[u] {
        if *budget == 0 {
            return;
        }
        *budget -= 1;
        if on.contains(&v) {
            if v == p {
                continue;
            }
            if path.len() == 1 {
                // 環の辺そのものは橋でない
                let n = cyc.len();
                let i = cyc.iter().position(|x| *x == p).unwrap();
                if cyc[(i + 1) % n] == v || cyc[(i + n - 1) % n] == v {
                    continue;
                }
            }
            let mut q = path.clone();
            q.push(v);
            out.push(q);
        } else if !path.contains(&v) {
            path.push(v);
            bridge_paths(adj, on, cyc, p, path, out, budget);
            path.pop();
        }
    }
}

type Numbered = (Vec<usize>, Vec<(usize, usize, usize)>);

/// 残りの結合を副橋に分けて番号を付ける。`order` は主環 + 主橋の番号順。
fn secondary(eb: &[(usize, usize)], adj: &[Vec<(usize, usize)>], order: Vec<usize>, br: &[usize]) -> Vec<Numbered> {
    let n = adj.len();
    let mut pos = vec![usize::MAX; n];
    for (i, &a) in order.iter().enumerate() {
        pos[a] = i + 1;
    }
    let mut used = vec![false; eb.len()];
    let main = order.len() - (br.len() - 2);
    let mark = |a: usize, b: usize, used: &mut Vec<bool>| {
        if let Some(&(_, e)) = adj[a].iter().find(|x| x.0 == b) {
            used[e] = true;
        }
    };
    for k in 0..main {
        mark(order[k], order[(k + 1) % main], &mut used);
    }
    for w in br.windows(2) {
        mark(w[0], w[1], &mut used);
    }
    // 橋の分解: 番号付き原子どうしを結ぶ最長の路をくり返し取る (番号の付く前に路だけ決める)
    let mut fixed: Vec<bool> = pos.iter().map(|&p| p != usize::MAX).collect();
    let mut bridges: Vec<(Vec<usize>, bool)> = Vec::new(); // (路, 独立か)
    let mut dep: Vec<bool> = vec![false; n]; // 副橋の上の原子
    loop {
        let mut best: Option<Vec<usize>> = None;
        let mut best_key = (0usize, false, usize::MAX);
        for s in 0..n {
            if !fixed[s] {
                continue;
            }
            // 打ち切りは始点ごと (どの始点も必ず調べ、書き残す結合を作らない)
            let mut budget = 5_000usize;
            let mut st: Vec<Vec<usize>> = vec![vec![s]];
            while let Some(p) = st.pop() {
                if budget == 0 {
                    break;
                }
                budget -= 1;
                let u = *p.last().unwrap();
                for &(v, e) in &adj[u] {
                    if used[e] || p.contains(&v) {
                        continue;
                    }
                    let mut q = p.clone();
                    q.push(v);
                    if fixed[v] {
                        let ind = !dep[s] && !dep[v];
                        // 長い橋 → 独立 → 端の番号が低い
                        let ends = if pos[s] != usize::MAX && pos[v] != usize::MAX { pos[s] + pos[v] } else { usize::MAX - 1 };
                        let k = (q.len() - 1, ind, usize::MAX - ends);
                        if best.is_none() || k > best_key {
                            best_key = k;
                            best = Some(q);
                        }
                    } else {
                        st.push(q);
                    }
                }
            }
        }
        let Some(p) = best else { break };
        let ind = !dep[p[0]] && !dep[*p.last().unwrap()];
        for w in p.windows(2) {
            mark(w[0], w[1], &mut used);
        }
        for &a in &p[1..p.len() - 1] {
            fixed[a] = true;
            dep[a] = true;
        }
        bridges.push((p, ind));
    }
    if used.iter().any(|u| !u) {
        return vec![];
    }
    // 番号: 独立の橋から、番号の大きい橋頭をもつ順に、その橋頭に近い端から
    let mut order = order;
    let mut sec: Vec<(usize, usize, usize)> = Vec::new();
    let mut left = bridges;
    while !left.is_empty() {
        let any_ind = left.iter().any(|b| b.1);
        let mut pick: Option<(usize, (usize, usize))> = None;
        for (i, (p, ind)) in left.iter().enumerate() {
            if any_ind && !ind {
                continue;
            }
            let (a, b) = (pos[p[0]], pos[*p.last().unwrap()]);
            if a == usize::MAX || b == usize::MAX {
                continue;
            }
            let k = (a.max(b), a.min(b));
            if pick.is_none_or(|x| k > x.1) {
                pick = Some((i, k));
            }
        }
        let Some((i, (hi, lo))) = pick else { return vec![] };
        let (mut p, _) = left.remove(i);
        if pos[p[0]] != hi {
            p.reverse();
        }
        for &a in &p[1..p.len() - 1] {
            order.push(a);
            pos[a] = order.len();
        }
        sec.push((p.len() - 2, lo, hi));
    }
    vec![(order, sec)]
}
