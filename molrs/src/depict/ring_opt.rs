//! 正多角形の貼り付けで解けない環系 (ペリ縮合・橋かけ・大環状) のレイアウト。
//!
//! 1. 環を 1 つずつ、配置済みの部分との隙間を「結合長 1 の弦が並ぶ円弧」で
//!    埋めて貼る。六角格子に乗る系 (ピレン・コロネン) はこれだけで正確に決まる
//! 2. 開始環を変えた 1. と、環を外周に固定した Tutte 配置を初期値にして、
//!    結合長・環の形・反発のエネルギーを最小化する
//! 3. 交差・重なり・結合長・環の形で採点し、最良の候補を採る
//!
//! 乱数は使わない (同じ入力なら同じ座標)。

use std::f64::consts::PI;

use crate::graph::MoleculeGraph;
use crate::stereo::cip_ranks;

use super::chain_layout::{assign_child_angles, ez_reference};
use super::macrocycle::{self, Site};
use super::point2::Point2;
use super::ring_layout::RingSystem;

/// 正多角形に近づける環の最大員数。これより大きい環は形を決めない。
const MAX_REGULAR_RING: usize = 8;
/// 開始環・外周環として試す環の数の上限。
const MAX_STARTS: usize = 14;

/// 系内の番号 (0..n) に写した環系。
struct Local {
    n: usize,
    bonds: Vec<(usize, usize)>,
    adj: Vec<Vec<usize>>,
    /// 環 (小さい順、同じ大きさなら元の順)
    rings: Vec<Vec<usize>>,
    /// 系の外へ出る可視の結合の数 (置換基)
    subst: Vec<usize>,
    /// 炭素のように記号が描かれない原子か (直線になると見えなくなる)
    unlabeled: Vec<bool>,
    /// 距離の目標 (i, j, 距離, 重み)
    targets: Vec<(usize, usize, f64, f64)>,
    /// 環内の二重結合の立体 (a, u, v, d, trans): 環に沿って a-u=v-d
    ez: Vec<(usize, usize, usize, usize, bool)>,
    /// 結合でも目標対でもない原子対
    far: Vec<(usize, usize)>,
}

impl Local {
    fn new(g: &MoleculeGraph, sys: &RingSystem, vadj: &[Vec<usize>]) -> Local {
        let n = sys.atoms.len();
        let mut index = vec![usize::MAX; g.atoms.len()];
        for (k, &a) in sys.atoms.iter().enumerate() {
            index[a] = k;
        }
        let bonds: Vec<(usize, usize)> = g
            .bonds
            .iter()
            .map(|b| (index[b.begin_idx], index[b.end_idx]))
            .filter(|&(i, j)| i != usize::MAX && j != usize::MAX)
            .collect();
        let mut rings: Vec<Vec<usize>> = sys
            .rings
            .iter()
            .map(|&r| g.ring_atom_sets[r].iter().map(|&a| index[a]).collect())
            .collect();
        rings.sort_by_key(|r| r.len());
        let ez = ring_ez(g, sys, vadj, &index, &rings);
        let subst = sys
            .atoms
            .iter()
            .map(|&a| vadj[a].iter().filter(|&&x| index[x] == usize::MAX).count())
            .collect();
        let unlabeled = sys
            .atoms
            .iter()
            .map(|&a| g.atoms[a].symbol == "C" && g.atoms[a].formal_charge == 0)
            .collect();
        Local::from_parts(n, bonds, rings, subst, unlabeled, ez)
    }

    /// 橋 `path` を外した残り。原子の番号は詰める。
    fn without(&self, path: &[usize]) -> Option<Local> {
        // 橋を通る環どうしを合わせると、橋を通らない環になる
        let (through, mut rings): (Vec<_>, Vec<_>) = self
            .rings
            .iter()
            .cloned()
            .partition(|r| r.contains(&path[0]));
        if through.len() < 2 {
            return None; // 縮環の一部で、橋ではない
        }
        let first = ring_edges(&through[0]);
        for r in &through[1..] {
            let other = ring_edges(r);
            let mut e: Vec<(usize, usize)> = first
                .iter()
                .copied()
                .filter(|x| !other.contains(x))
                .collect();
            e.extend(other.iter().copied().filter(|x| !first.contains(x)));
            rings.push(single_cycle(self.n, &e)?);
        }
        let kept: Vec<usize> = (0..self.n).filter(|v| !path.contains(v)).collect();
        let index = |v: usize| kept.iter().position(|&x| x == v);
        let rings: Option<Vec<Vec<usize>>> = rings
            .iter()
            .map(|r| r.iter().map(|&v| index(v)).collect())
            .collect();
        let mut rings = rings?;
        rings.sort_by_key(|r| r.len());
        let bonds = self
            .bonds
            .iter()
            .filter_map(|&(i, j)| Some((index(i)?, index(j)?)))
            .collect();
        let ez = self
            .ez
            .iter()
            .filter_map(|&(a, u, v, d, t)| Some((index(a)?, index(u)?, index(v)?, index(d)?, t)))
            .collect();
        Some(Local::from_parts(
            kept.len(),
            bonds,
            rings,
            kept.iter().map(|&v| self.subst[v]).collect(),
            kept.iter().map(|&v| self.unlabeled[v]).collect(),
            ez,
        ))
    }

    fn from_parts(
        n: usize,
        bonds: Vec<(usize, usize)>,
        rings: Vec<Vec<usize>>,
        subst: Vec<usize>,
        unlabeled: Vec<bool>,
        ez: Vec<(usize, usize, usize, usize, bool)>,
    ) -> Local {
        let mut adj = vec![Vec::new(); n];
        for &(i, j) in &bonds {
            adj[i].push(j);
            adj[j].push(i);
        }
        // 0: 未定、1: 目標あり、2: 結合
        let mut kind = vec![0u8; n * n];
        for &(i, j) in &bonds {
            kind[i * n + j] = 2;
            kind[j * n + i] = 2;
        }
        let mut targets = Vec::new();
        // トランスの二重結合を持つ環は正多角形にならない
        let regular = |r: &&Vec<usize>| {
            r.len() <= MAX_REGULAR_RING
                && !ez
                    .iter()
                    .any(|&(_, u, v, _, trans)| trans && r.contains(&u) && r.contains(&v))
        };
        for ring in rings.iter().filter(regular) {
            let m = ring.len();
            for a in 0..m {
                for b in a + 2..m {
                    let (i, j) = (ring[a], ring[b]);
                    if kind[i * n + j] == 0 {
                        let d = (PI * (b - a) as f64 / m as f64).sin() / (PI / m as f64).sin();
                        targets.push((i, j, d, 1.0));
                        kind[i * n + j] = 1;
                        kind[j * n + i] = 1;
                    }
                }
            }
        }
        // 小さい環に入らない角は 120° に近づける
        for (v, nbrs) in adj.iter().enumerate() {
            for (a, &i) in nbrs.iter().enumerate() {
                for &j in &nbrs[a + 1..] {
                    if kind[i * n + j] == 0 {
                        let w = if adj[v].len() == 2 { 0.4 } else { 0.15 };
                        targets.push((i, j, 3f64.sqrt(), w));
                        kind[i * n + j] = 1;
                        kind[j * n + i] = 1;
                    }
                }
            }
        }
        let mut far = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if kind[i * n + j] == 0 {
                    far.push((i, j));
                }
            }
        }
        Local {
            n,
            bonds,
            adj,
            rings,
            subst,
            unlabeled,
            targets,
            ez,
            far,
        }
    }
}

/// 環内の E/Z 指定を「環に沿ってトランスか」に直す。
fn ring_ez(
    g: &MoleculeGraph,
    sys: &RingSystem,
    vadj: &[Vec<usize>],
    index: &[usize],
    rings: &[Vec<usize>],
) -> Vec<(usize, usize, usize, usize, bool)> {
    let mut out = Vec::new();
    if g.bonds.iter().all(|b| b.stereo.is_none()) {
        return out;
    }
    let ranks = cip_ranks(g);
    let hidden: Vec<bool> = vadj.iter().map(|v| v.is_empty()).collect();
    for b in &g.bonds {
        let (Some(want), u, v) = (b.stereo, index[b.begin_idx], index[b.end_idx]) else {
            continue;
        };
        if u == usize::MAX || v == usize::MAX {
            continue;
        }
        // u, v が隣り合う最小の環に沿った前後の原子
        let along = rings.iter().find_map(|r| {
            let m = r.len();
            let k = (0..m).find(|&k| {
                let (x, y) = (r[k], r[(k + 1) % m]);
                (x, y) == (u, v) || (x, y) == (v, u)
            })?;
            let (before, after) = (r[(k + m - 1) % m], r[(k + 2) % m]);
            Some(if r[k] == u {
                (before, after)
            } else {
                (after, before)
            })
        });
        let (Some((a, d)), Some(r1), Some(r2)) = (
            along,
            ez_reference(g, &hidden, &ranks, b.begin_idx, b.end_idx),
            ez_reference(g, &hidden, &ranks, b.end_idx, b.begin_idx),
        ) else {
            continue;
        };
        let flipped = (r1 != sys.atoms[a]) != (r2 != sys.atoms[d]);
        out.push((a, u, v, d, (want == 'E') != flipped));
    }
    out
}

/// a-u=v-d がトランスに描かれているか。
fn is_trans(pos: &[Point2], a: usize, u: usize, v: usize, d: usize) -> bool {
    let axis = pos[v] - pos[u];
    axis.cross(pos[a] - pos[u]) * axis.cross(pos[d] - pos[v]) < 0.0
}

/// 座標 (`sys.atoms` の順) が環内の E/Z 指定を満たすか。
pub(crate) fn ring_ez_satisfied(
    g: &MoleculeGraph,
    sys: &RingSystem,
    vadj: &[Vec<usize>],
    pos: &[Point2],
) -> bool {
    let l = Local::new(g, sys, vadj);
    l.ez.iter()
        .all(|&(a, u, v, d, trans)| is_trans(pos, a, u, v, d) == trans)
}

/// 指定と合わない環内二重結合の両端を、環の内と外へ互い違いにずらす。
fn nudge_ez(l: &Local, pos: &[Point2], sign: f64) -> Option<Vec<Point2>> {
    let mut out = pos.to_vec();
    let mut any = false;
    let center = pos.iter().fold(Point2::ZERO, |s, &p| s + p) / l.n as f64;
    for (k, &(a, u, v, d, trans)) in l.ez.iter().enumerate() {
        if is_trans(pos, a, u, v, d) == trans {
            continue;
        }
        any = true;
        let mid = (pos[u] + pos[v]) * 0.5;
        let radial = (mid - center).normalized().unwrap_or(Point2::new(1.0, 0.0));
        let s = if k % 2 == 0 { sign } else { -sign };
        out[u] = out[u] + radial * (0.6 * s);
        out[v] = out[v] - radial * (0.6 * s);
    }
    any.then_some(out)
}

/// 環系の座標。原子は `sys.atoms` の順。
pub(crate) fn layout(g: &MoleculeGraph, sys: &RingSystem, vadj: &[Vec<usize>]) -> Vec<Point2> {
    let l = Local::new(g, sys, vadj);
    if let Some(mut p) = bridged(&l) {
        align(&l, &mut p);
        return p;
    }
    let mut best: Option<(f64, Vec<Point2>)> = None;
    let consider = |p: Vec<Point2>, best: &mut Option<(f64, Vec<Point2>)>| {
        let s = score(&l, &p);
        // 同点は先の候補を残す
        if best.as_ref().is_none_or(|(b, _)| s < b - 1e-6) {
            *best = Some((s, p));
        }
    };
    for p in macrocycle_starts(&l) {
        consider(p.clone(), &mut best);
        consider(minimize(&l, p, false), &mut best);
    }
    let starts = l.rings.len().min(MAX_STARTS);
    for r in 0..starts {
        let p = attach_arcs(&l, r);
        consider(p.clone(), &mut best);
        if best.as_ref().is_some_and(|(s, _)| *s < 1e-3) {
            break; // 全ての環が正多角形で、交差も重なりも無い
        }
        let q = minimize(&l, p.clone(), false);
        for sign in [1.0, -1.0] {
            for from in [&p, &q] {
                if let Some(p) = nudge_ez(&l, from, sign) {
                    consider(minimize(&l, p, true), &mut best);
                }
            }
        }
        consider(q, &mut best);
    }
    if best.as_ref().is_none_or(|(s, _)| *s > 1.0) {
        let mut cycles: Vec<Vec<usize>> = Vec::new();
        cycles.extend(boundary_cycle(&l));
        cycles.extend(l.rings.iter().rev().take(MAX_STARTS).cloned());
        cycles.extend(merged_cycles(&l));
        for cy in &cycles {
            let p = tutte(&l, cy);
            consider(p.clone(), &mut best);
            consider(minimize(&l, p, false), &mut best);
        }
    }
    let (_, mut p) = best.expect("a ring system has at least one ring");
    align(&l, &mut p);
    p
}

/// 最大の環が 9 員環以上なら、折れ曲がり形に置いて残りの環を貼った配置。
fn macrocycle_starts(l: &Local) -> Vec<Vec<Point2>> {
    let trans_in = |r: &Vec<usize>| {
        l.ez.iter()
            .any(|&(_, u, v, _, trans)| trans && r.contains(&u) && r.contains(&v))
    };
    let Some(ring) = l
        .rings
        .last()
        .filter(|r| r.len() >= 9 || (r.len() == 8 && trans_in(r)))
    else {
        return Vec::new();
    };
    let n = ring.len();
    let shared: Vec<bool> = ring
        .iter()
        .map(|a| l.rings.iter().filter(|r| r.contains(a)).count() > 1)
        .collect();
    let sites: Vec<Site> = (0..n)
        .map(|k| Site {
            substituents: l.subst[ring[k]],
            hetero: !l.unlabeled[ring[k]],
            // 他の環と共有する区間は、両端を外向き、途中を内向きにすると
            // その環が大環状の外に出る
            fusion: shared[k].then(|| !(shared[(k + n - 1) % n] && shared[(k + 1) % n])),
        })
        .collect();
    let doubles: Vec<(usize, bool)> =
        l.ez.iter()
            .filter_map(|&(_, u, v, _, trans)| {
                let k = (0..n).find(|&k| {
                    let e = (ring[k], ring[(k + 1) % n]);
                    e == (u, v) || e == (v, u)
                })?;
                Some((k, trans))
            })
            .collect();
    let mut alone = Local::from_parts(
        n,
        (0..n).map(|k| (k, (k + 1) % n)).collect(),
        vec![(0..n).collect()],
        vec![0; n],
        vec![false; n],
        doubles
            .iter()
            .map(|&(k, trans)| ((k + n - 1) % n, k, (k + 1) % n, (k + 2) % n, trans))
            .collect(),
    );
    if n == 8 {
        // 角度まで緩めると、トランスの二重結合の折れが戻ってしまう
        alone.targets.clear();
    }
    macrocycle::candidates(&sites, &doubles, 10)
        .into_iter()
        .map(|mut shape| {
            if n % 2 == 1 || n == 8 {
                shape = minimize(&alone, shape, false);
            }
            let mut pos = vec![Point2::ZERO; l.n];
            let mut placed = vec![false; l.n];
            for (&a, p) in ring.iter().zip(shape) {
                pos[a] = p;
                placed[a] = true;
            }
            grow(l, &mut pos, &mut placed, &[]);
            pos
        })
        .collect()
}

/// 橋かけ環を「正多角形だけの縮合系 + 内側の短い橋」として描く (GR-3.3.4)。
///
/// 1-2 原子の橋を 1 本外した残りが全て正多角形になる場合だけ使う。橋の
/// 選び方は、正六角形の数が多く、橋の上の置換基が少ないものを優先する。
fn bridged(l: &Local) -> Option<Vec<Point2>> {
    let mut best: Option<(f64, Vec<Point2>)> = None;
    for start in 0..l.n {
        for &p in l.adj[start].iter().filter(|_| l.adj[start].len() == 2) {
            // p から start を通り、枝分かれするまでたどる
            let (mut path, mut prev) = (vec![start], p);
            let q = loop {
                let cur = path[path.len() - 1];
                let next = l.adj[cur][usize::from(l.adj[cur][0] == prev)];
                if l.adj[next].len() != 2 || path.len() > 2 {
                    break next;
                }
                prev = cur;
                path.push(next);
            };
            // 両端から 2 度見つかるので片方だけ
            if path.len() > 2 || p >= q || l.adj[p].len() < 3 || l.adj[q].contains(&p) {
                continue;
            }
            let Some(rest) = l.without(&path) else {
                continue;
            };
            let base = (0..rest.rings.len().min(MAX_STARTS))
                .map(|r| attach_arcs(&rest, r))
                .find(|pos| strain(&rest, pos) < 1e-3 && clutter(&rest, pos) < 3.0);
            let Some(mut pos) = base else { continue };
            // rest は橋の原子を外したあと詰めた番号を使う
            let mut full = vec![Point2::ZERO; l.n];
            let kept: Vec<usize> = (0..l.n).filter(|v| !path.contains(v)).collect();
            for (&v, xy) in kept.iter().zip(pos.drain(..)) {
                full[v] = xy;
            }
            let Some(along) = (full[q] - full[p]).normalized() else {
                continue;
            };
            let mid = (full[p] + full[q]) * 0.5;
            for side in [1.0, -1.0] {
                let across = along.perp() * side;
                if let [a, b] = path[..] {
                    full[a] = mid - along * 0.42 + across * 0.3;
                    full[b] = mid + along * 0.42 + across * 0.3;
                } else {
                    full[path[0]] = mid + across * 0.45;
                }
                let hexagons = rest.rings.iter().filter(|r| r.len() == 6).count();
                let on_bridge: usize = path.iter().map(|&v| l.subst[v]).sum();
                let cost = clutter(l, &full) - 4.0 * hexagons as f64 + 2.0 * on_bridge as f64;
                let gap = (0..l.n)
                    .flat_map(|i| (i + 1..l.n).map(move |j| (i, j)))
                    .filter(|&(i, j)| !l.adj[i].contains(&j))
                    .map(|(i, j)| full[i].distance(full[j]))
                    .fold(f64::MAX, f64::min);
                let usable = hexagons > 0 && gap >= 0.5 && crossings(l, &full) == 0;
                if usable && best.as_ref().is_none_or(|(b, _)| cost < b - 1e-6) {
                    best = Some((cost, full.clone()));
                }
            }
        }
    }
    best.map(|(_, p)| p)
}

/// p から q へ、間に k 原子を等しい弦 (長さ 1) で並べた円弧。
/// side = 1.0 なら進行方向の左、-1.0 なら右に膨らむ。
fn arc(p: Point2, q: Point2, k: usize, side: f64) -> Vec<Point2> {
    let m = (k + 1) as f64;
    let c = p.distance(q);
    if c >= m - 1e-9 {
        // 届かないので等分する
        return (1..=k).map(|i| p + (q - p) * (i as f64 / m)).collect();
    }
    // sin(m φ) / sin φ = c。左辺は (0, π/m] で単調減少
    let (mut lo, mut hi) = (1e-9, PI / m);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if (m * mid).sin() / mid.sin() > c {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let phi = 0.5 * (lo + hi);
    let base = if c > 1e-9 { (q - p).angle() } else { 0.0 };
    let mut out = Vec::with_capacity(k);
    let mut cur = p;
    for i in 0..k {
        let ang = base + side * ((m - 1.0) - 2.0 * i as f64) * phi;
        cur = cur + Point2::from_angle(ang);
        out.push(cur);
    }
    out
}

/// 環 `start` を正多角形に置き、残りの環を共有原子の多い順に貼る。
fn attach_arcs(l: &Local, start: usize) -> Vec<Point2> {
    let mut pos = vec![Point2::ZERO; l.n];
    let mut placed = vec![false; l.n];
    set_polygon(&l.rings[start], &mut pos);
    for &a in &l.rings[start] {
        placed[a] = true;
    }
    grow(l, &mut pos, &mut placed, &[]);
    pos
}

/// 環系の一部の座標 `fixed` を動かさずに、残りの環を貼る。`slots` は
/// (環原子, 隣接, 角度) で、貼る側を決めるのに使う。原子は `sys.atoms` の順。
pub(crate) fn grow_from(
    g: &MoleculeGraph,
    sys: &RingSystem,
    vadj: &[Vec<usize>],
    fixed: &[(usize, Point2)],
    slots: &[(usize, usize, f64)],
) -> Option<Vec<(usize, Point2)>> {
    let l = Local::new(g, sys, vadj);
    let index = |a: usize| sys.atoms.iter().position(|&x| x == a);
    let mut pos = vec![Point2::ZERO; l.n];
    let mut placed = vec![false; l.n];
    for &(a, p) in fixed {
        let i = index(a)?;
        pos[i] = p;
        placed[i] = true;
    }
    let hints: Vec<(usize, usize, f64)> = slots
        .iter()
        .filter_map(|&(a, b, ang)| Some((index(a)?, index(b)?, ang)))
        .collect();
    grow(&l, &mut pos, &mut placed, &hints);
    placed
        .iter()
        .all(|&x| x)
        .then(|| sys.atoms.iter().copied().zip(pos).collect())
}

/// 配置済みの部分に、残りの環を貼る。
fn grow(l: &Local, pos: &mut [Point2], placed: &mut [bool], hints: &[(usize, usize, f64)]) {
    let mut done: Vec<bool> = l
        .rings
        .iter()
        .map(|r| r.iter().all(|&a| placed[a]))
        .collect();
    loop {
        let next = (0..l.rings.len())
            .filter(|&r| !done[r])
            .map(|r| {
                let shared = l.rings[r].iter().filter(|&&a| placed[a]).count();
                // 隙間が既に決まっている環 (共有が多い) から先に置く
                (r, shared)
            })
            .filter(|&(_, s)| s >= 2)
            .max_by_key(|&(r, s)| (s, usize::MAX - r));
        let Some((r, _)) = next else { break };
        done[r] = true;
        let ring = &l.rings[r];
        let m = ring.len();
        let Some(first) = (0..m).find(|&i| placed[ring[i]] && !placed[ring[(i + 1) % m]]) else {
            continue; // 全原子が配置済み
        };
        let mut i = 0;
        while i < m {
            let a = ring[(first + i) % m];
            let mut gap = Vec::new();
            let mut j = i + 1;
            while !placed[ring[(first + j) % m]] {
                gap.push(ring[(first + j) % m]);
                j += 1;
            }
            let b = ring[(first + j) % m];
            if !gap.is_empty() {
                let near = |pts: &[Point2]| -> f64 {
                    let mut s = 0.0;
                    for p in pts {
                        for x in 0..l.n {
                            if placed[x] && x != a && x != b {
                                s += 1.0 / (p.distance(pos[x]).powi(2) + 0.05);
                            }
                        }
                    }
                    s
                };
                let left = arc(pos[a], pos[b], gap.len(), 1.0);
                let right = arc(pos[a], pos[b], gap.len(), -1.0);
                // 向きの指定から外れるぶんを、重なりより重く見る
                let off = |pts: &[Point2]| -> f64 {
                    let turn = |from: usize, to: usize, p: Point2| -> f64 {
                        hints
                            .iter()
                            .filter(|h| (h.0, h.1) == (from, to))
                            .map(|h| 1.0 - ((p - pos[from]).angle() - h.2).cos())
                            .sum()
                    };
                    let (first, last) = (gap[0], gap[gap.len() - 1]);
                    100.0 * (turn(a, first, pts[0]) + turn(b, last, pts[pts.len() - 1]))
                };
                let (cl, cr) = (near(&left) + off(&left), near(&right) + off(&right));
                let pts = if cl <= cr + 1e-9 { left } else { right };
                for (&x, p) in gap.iter().zip(pts) {
                    pos[x] = p;
                    placed[x] = true;
                }
            }
            i = j;
        }
    }
}

fn set_polygon(cycle: &[usize], pos: &mut [Point2]) {
    let m = cycle.len() as f64;
    let r = 0.5 / (PI / m).sin();
    for (i, &a) in cycle.iter().enumerate() {
        pos[a] = Point2::from_angle(PI / 2.0 + i as f64 * 2.0 * PI / m) * r;
    }
}

/// `cycle` を正多角形に固定し、残りを隣接原子の重心に置く (Tutte)。
fn tutte(l: &Local, cycle: &[usize]) -> Vec<Point2> {
    let mut pos = vec![Point2::ZERO; l.n];
    let mut fixed = vec![false; l.n];
    set_polygon(cycle, &mut pos);
    for &a in cycle {
        fixed[a] = true;
    }
    for (a, p) in pos.iter_mut().enumerate().filter(|(a, _)| !fixed[*a]) {
        *p = Point2::from_angle(a as f64 * 2.399963) * 0.01; // 黄金角で散らす
    }
    for _ in 0..300 {
        for a in (0..l.n).filter(|&a| !fixed[a]) {
            let sum = l.adj[a].iter().fold(Point2::ZERO, |s, &x| s + pos[x]);
            pos[a] = sum / l.adj[a].len() as f64;
        }
    }
    // 橋の原子が同じ点や直線上に潰れるのを、決まった向きのずれで崩す
    for (a, p) in pos.iter_mut().enumerate().filter(|(a, _)| !fixed[*a]) {
        *p = *p + Point2::from_angle(a as f64 * 2.399963) * 0.08;
    }
    pos
}

/// 辺集合が単一の閉路なら、その原子列。
fn single_cycle(n: usize, edges: &[(usize, usize)]) -> Option<Vec<usize>> {
    let mut adj = vec![Vec::new(); n];
    for &(i, j) in edges {
        adj[i].push(j);
        adj[j].push(i);
    }
    if adj.iter().any(|v| !v.is_empty() && v.len() != 2) {
        return None;
    }
    let start = (0..n).find(|&a| !adj[a].is_empty())?;
    let (mut cycle, mut prev, mut cur) = (vec![start], start, adj[start][0]);
    while cur != start {
        cycle.push(cur);
        let next = if adj[cur][0] == prev {
            adj[cur][1]
        } else {
            adj[cur][0]
        };
        prev = cur;
        cur = next;
    }
    (cycle.len() == edges.len()).then_some(cycle)
}

fn ring_edges(ring: &[usize]) -> Vec<(usize, usize)> {
    let m = ring.len();
    (0..m)
        .map(|k| {
            let (a, b) = (ring[k], ring[(k + 1) % m]);
            (a.min(b), a.max(b))
        })
        .collect()
}

/// 1 つの環だけに属する辺が作る閉路 (縮合系の外周)。
fn boundary_cycle(l: &Local) -> Option<Vec<usize>> {
    open_boundary(l.n, &l.rings)
}

/// 環の集まりの外周。閉じた多面体から 1 枚欠けた面を求めるのにも使う。
pub(crate) fn open_boundary(n: usize, rings: &[Vec<usize>]) -> Option<Vec<usize>> {
    let all: Vec<(usize, usize)> = rings.iter().flat_map(|r| ring_edges(r)).collect();
    let once: Vec<(usize, usize)> = all
        .iter()
        .copied()
        .filter(|e| all.iter().filter(|x| *x == e).count() == 1)
        .collect();
    single_cycle(n, &once)
}

/// 3 原子以上を共有する 2 環を合わせた外周 (橋かけ系で橋を内側に描くため)。
fn merged_cycles(l: &Local) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    for (i, r1) in l.rings.iter().enumerate() {
        for r2 in &l.rings[i + 1..] {
            if out.len() >= MAX_STARTS || r1.iter().filter(|a| r2.contains(a)).count() < 3 {
                continue;
            }
            let (e1, e2) = (ring_edges(r1), ring_edges(r2));
            let mut e: Vec<(usize, usize)> =
                e1.iter().copied().filter(|x| !e2.contains(x)).collect();
            e.extend(e2.iter().copied().filter(|x| !e1.contains(x)));
            out.extend(single_cycle(l.n, &e));
        }
    }
    out
}

/// エネルギーの勾配を `f` (力) に入れる。
fn forces(l: &Local, pos: &[Point2], ez: bool, f: &mut [Point2]) {
    f.fill(Point2::ZERO);
    let mut spring = |i: usize, j: usize, d0: f64, w: f64| {
        let v = pos[j] - pos[i];
        let d = v.norm().max(1e-6);
        let k = v * (w * (d - d0) / d);
        f[i] = f[i] + k;
        f[j] = f[j] - k;
    };
    for &(i, j) in &l.bonds {
        spring(i, j, 1.0, 4.0);
    }
    for &(i, j, d0, w) in &l.targets {
        spring(i, j, d0, w);
    }
    if ez {
        for &(a, _, _, d, trans) in &l.ez {
            spring(a, d, if trans { 7f64.sqrt() } else { 2.0 }, 0.5);
        }
    }
    for &(i, j) in &l.far {
        if pos[i].distance(pos[j]) < 1.5 {
            spring(i, j, 1.5, 0.5);
        }
    }
}

/// FIRE 法による最小化。ez なら環内 E/Z の 1,4 距離も目標にする。
fn minimize(l: &Local, mut pos: Vec<Point2>, ez: bool) -> Vec<Point2> {
    let mut vel = vec![Point2::ZERO; l.n];
    let mut f = vec![Point2::ZERO; l.n];
    let (mut dt, mut alpha, mut good) = (0.1, 0.1, 0);
    for _ in 0..1500 {
        forces(l, &pos, ez, &mut f);
        let fnorm = f.iter().map(|v| v.norm_sq()).sum::<f64>().sqrt();
        if fnorm < 1e-7 {
            break;
        }
        let vnorm = vel.iter().map(|v| v.norm_sq()).sum::<f64>().sqrt();
        let power: f64 = f.iter().zip(&vel).map(|(a, b)| a.dot(*b)).sum();
        if power >= 0.0 {
            for (v, a) in vel.iter_mut().zip(&f) {
                *v = *v * (1.0 - alpha) + *a * (alpha * vnorm / fnorm);
            }
            good += 1;
            if good > 5 {
                dt = (dt * 1.1f64).min(0.3);
                alpha *= 0.99;
            }
        } else {
            vel.fill(Point2::ZERO);
            dt *= 0.5;
            alpha = 0.1;
            good = 0;
        }
        for ((p, v), a) in pos.iter_mut().zip(&mut vel).zip(&f) {
            *v = *v + *a * dt;
            *p = *p + *v * dt;
        }
    }
    pos
}

/// 線分が内部で交わるか。
pub(crate) fn crosses(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let o = |p: Point2, q: Point2, r: Point2| (q - p).cross(r - p);
    o(a, b, c) * o(a, b, d) < -1e-9 && o(c, d, a) * o(c, d, b) < -1e-9
}

/// 多角形 `ring` が点 p を囲むか。
pub(crate) fn encloses(ring: &[usize], pos: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    for (k, &a) in ring.iter().enumerate() {
        let (a, b) = (pos[a], pos[ring[(k + 1) % ring.len()]]);
        if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
            inside = !inside;
        }
    }
    inside
}

/// 点 p と線分 ab の距離。
pub(crate) fn dist_to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let v = b - a;
    let t = ((p - a).dot(v) / v.norm_sq().max(1e-12)).clamp(0.0, 1.0);
    p.distance(a + v * t)
}

/// 配置の悪さ。0 なら、全ての環が正多角形で交差も重なりも無い。
fn score(l: &Local, pos: &[Point2]) -> f64 {
    strain(l, pos) + clutter(l, pos)
}

/// 環系の中で交差する結合の組の数。
fn crossings(l: &Local, pos: &[Point2]) -> usize {
    let mut n = 0;
    for (k, &(a, b)) in l.bonds.iter().enumerate() {
        for &(c, d) in &l.bonds[k + 1..] {
            if a != c && a != d && b != c && b != d && crosses(pos[a], pos[b], pos[c], pos[d]) {
                n += 1;
            }
        }
    }
    n
}

/// 結合長と環の形のずれ、環内 E/Z の誤り。
fn strain(l: &Local, pos: &[Point2]) -> f64 {
    let mut s = 0.0;
    for &(a, b) in &l.bonds {
        let dev = (pos[a].distance(pos[b]) - 1.0).abs();
        s += (dev - 0.02).max(0.0) * 2.0 + (dev - 0.3).max(0.0) * 4.0;
    }
    for &(a, u, v, d, trans) in &l.ez {
        if is_trans(pos, a, u, v, d) != trans {
            s += 20.0; // 構造が変わってしまうので、交差より重く見る
        }
    }
    for &(i, j, d0, w) in &l.targets {
        s += (pos[i].distance(pos[j]) - d0).powi(2) * w;
    }
    // 大環状を丸く描かない (GR-3.3.2)
    for ring in l.rings.iter().filter(|r| r.len() >= 9) {
        let n = ring.len();
        let left = (0..n)
            .filter(|&k| {
                let (a, b) = (pos[ring[k]], pos[ring[(k + 1) % n]]);
                (b - a).cross(pos[ring[(k + 2) % n]] - b) > 0.0
            })
            .count();
        if left == 0 || left == n {
            s += 4.0;
        }
    }
    s
}

/// 交差・重なり・見えない頂点・置換基の出しにくさ。
fn clutter(l: &Local, pos: &[Point2]) -> f64 {
    let mut s = 3.0 * crossings(l, pos) as f64;
    for &(a, b) in &l.bonds {
        for (x, &p) in pos.iter().enumerate() {
            if x != a && x != b {
                // 他の結合に乗った原子は、結合の相手を取り違えて読める
                s += (0.3 - dist_to_segment(p, pos[a], pos[b])).max(0.0) * 10.0;
            }
        }
    }
    for i in 0..l.n {
        for j in i + 1..l.n {
            let d = pos[i].distance(pos[j]);
            if d < 0.7 && !l.adj[i].contains(&j) {
                s += (0.7 - d) * 10.0;
            }
        }
    }
    // まっすぐ通り抜ける炭素は頂点が見えず、直接の結合に見える
    for v in (0..l.n).filter(|&v| l.unlabeled[v] && l.adj[v].len() == 2) {
        let (p, q) = (pos[l.adj[v][0]] - pos[v], pos[l.adj[v][1]] - pos[v]);
        let cos = p.dot(q) / (p.norm() * q.norm()).max(1e-9);
        s += (-0.9 - cos).max(0.0) * 50.0;
    }
    // 置換基を実際と同じ向きに 1 結合分だけ出してみて、環系との交差と接近を数える
    for v in (0..l.n).filter(|&v| l.subst[v] > 0) {
        let dirs: Vec<f64> = l.adj[v]
            .iter()
            .map(|&x| (pos[x] - pos[v]).angle())
            .collect();
        for ang in assign_child_angles(&dirs, l.subst[v], false) {
            let end = pos[v] + Point2::from_angle(ang);
            for &(a, b) in &l.bonds {
                if a != v && b != v && crosses(pos[v], end, pos[a], pos[b]) {
                    s += 1.5;
                }
            }
            // 小さい環の中へ出すと、その環の置換基に見える
            let inside = |r: &Vec<usize>| r.len() <= MAX_REGULAR_RING && encloses(r, pos, end);
            if l.rings.iter().any(inside) {
                s += 2.0;
            }
            for (x, p) in pos.iter().enumerate() {
                if x != v {
                    s += (0.7 - end.distance(*p)).max(0.0) * 4.0;
                }
            }
        }
    }
    s
}

/// 結合が 30° の倍数の向きに最もよく揃うように回す。
fn align(l: &Local, pos: &mut [Point2]) {
    let sum = l.bonds.iter().fold(Point2::ZERO, |s, &(i, j)| {
        s + Point2::from_angle(12.0 * (pos[j] - pos[i]).angle())
    });
    if sum.norm() < 1e-6 {
        return;
    }
    let rot = -sum.angle() / 12.0;
    for p in pos.iter_mut() {
        *p = p.rotated(rot);
    }
}
