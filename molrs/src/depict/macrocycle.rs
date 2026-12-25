//! 9 員環以上の形 (IUPAC 2008 GR-3.3.2, GR-3.3.3, GR-3.3.4)。
//!
//! 大環状は正多角形ではなく、縮合六員環の外周をなぞった折れ曲がり形で描く。
//! 偶数員環は六角形の集まりの外周そのもの、奇数員環は 1 原子多い外周の
//! 出っ張りを 1 つ落として (六角形の 1 つを五角形にして) 緩めたもの。
//!
//! どの原子をどの頂点に置くかは、二重結合の E/Z、縮環の向き、置換基を外向きの
//! 頂点に、無置換のヘテロ原子を内向きの頂点に、の順に重く見て選ぶ。

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::sync::{Mutex, OnceLock};

use super::point2::Point2;

/// 形を格子から選ぶ環の最大員数。
pub(crate) const MAX_RING: usize = 36;
/// 周長ごとに残す形の数 (まとまりの良い順)。
const SHAPES_KEPT: usize = 80;

/// 環の頂点ごとの条件。
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Site {
    /// 環外へ出る結合の数
    pub substituents: usize,
    /// 炭素以外か
    pub hetero: bool,
    /// 他の環と共有する原子が続く区間での、望ましい向き (外向きなら true)
    pub fusion: Option<bool>,
}

/// 環内二重結合 (環の順で k 番目と k+1 番目の原子) がトランスか。
pub(crate) type RingDouble = (usize, bool);

/// 環の座標の候補を、条件に合う順に最大 `count` 個。座標は環の順。
pub(crate) fn candidates(sites: &[Site], doubles: &[RingDouble], count: usize) -> Vec<Vec<Point2>> {
    let n = sites.len();
    if !(8..=MAX_RING).contains(&n) {
        return Vec::new();
    }
    // 8 員環 (トランスの二重結合があるとき) は 10 員環から 2 つ落とす
    let dropped = if n == 8 { 2 } else { n % 2 };
    let m = n + dropped;
    // (悪さ, 形, 開始位置, 逆回り, 落とす頂点)
    let mut found: Vec<(f64, usize, usize, bool, Vec<usize>)> = Vec::new();
    let shapes = outlines(m);
    for (s, shape) in shapes.iter().enumerate() {
        let mut drops: Vec<Vec<usize>> = vec![Vec::new()];
        for _ in 0..dropped {
            drops = drops
                .iter()
                .flat_map(|d| {
                    let from = d.last().map_or(0, |&k| k + 1);
                    (from..m)
                        .filter(|&k| shape[(k + m - 1) % m] && shape[k] && shape[(k + 1) % m])
                        .map(|k| d.iter().copied().chain([k]).collect())
                })
                .collect();
        }
        for drop in drops {
            let turns: Vec<bool> = (0..m)
                .filter(|k| !drop.contains(k))
                .map(|k| shape[k])
                .collect();
            for start in 0..n {
                for reversed in [false, true] {
                    let at = |k: usize| turns[place(k, start, reversed, n)];
                    let cost = fit(sites, doubles, at) + 0.002 * s as f64;
                    found.push((cost, s, start, reversed, drop.clone()));
                }
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    // 同じ形の別の置き方ばかりにならないよう、形ごとに 2 つまで
    let mut used: HashMap<usize, usize> = HashMap::new();
    let mut out = Vec::new();
    for (_, s, start, reversed, drop) in found {
        let u = used.entry(s).or_insert(0);
        if *u >= 2 {
            continue;
        }
        *u += 1;
        let pts: Vec<Point2> = trace(&shapes[s])
            .into_iter()
            .enumerate()
            .filter(|(k, _)| !drop.contains(k))
            .map(|(_, p)| p)
            .collect();
        out.push((0..n).map(|k| pts[place(k, start, reversed, n)]).collect());
        if out.len() >= count {
            break;
        }
    }
    out
}

/// 環の k 番目の原子を置く頂点。
fn place(k: usize, start: usize, reversed: bool, n: usize) -> usize {
    if reversed {
        (start + n - k) % n
    } else {
        (start + k) % n
    }
}

/// 割り付けの悪さ。`at(k)` は k 番目の原子が外向きの頂点か。
fn fit(sites: &[Site], doubles: &[RingDouble], at: impl Fn(usize) -> bool) -> f64 {
    let n = sites.len();
    let mut s = 0.0;
    for &(k, trans) in doubles {
        if (at(k) != at((k + 1) % n)) != trans {
            s += 20.0;
        }
    }
    for (k, site) in sites.iter().enumerate() {
        let convex = at(k);
        match site.fusion {
            Some(want) if want != convex => s += 4.0,
            Some(_) => {}
            None if site.substituents > 0 && !convex => {
                s += if site.hetero { 0.6 } else { 1.5 } * site.substituents as f64;
            }
            None if site.substituents == 0 && site.hetero && convex => s += 0.2,
            None => {}
        }
    }
    s
}

/// 外周の頂点の座標 (結合長 1)。
fn trace(turns: &[bool]) -> Vec<Point2> {
    let (mut p, mut dir) = (Point2::ZERO, 0.0);
    turns
        .iter()
        .map(|&convex| {
            let here = p;
            dir += if convex { PI / 3.0 } else { -PI / 3.0 };
            p = p + Point2::from_angle(dir);
            here
        })
        .collect()
}

type Hex = (i32, i32);
const NEIGHBORS: [Hex; 6] = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)];

/// 周長 m の外周の形 (各頂点が外向きか)。まとまりの良い順。
fn outlines(m: usize) -> Vec<Vec<bool>> {
    static CACHE: OnceLock<Mutex<HashMap<usize, Vec<Vec<bool>>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    if let Some(v) = cache.lock().ok().and_then(|c| c.get(&m).cloned()) {
        return v;
    }
    let v = grow_outlines(m);
    if let Ok(mut c) = cache.lock() {
        c.insert(m, v.clone());
    }
    v
}

fn grow_outlines(m: usize) -> Vec<Vec<bool>> {
    let mut level: Vec<Vec<Hex>> = vec![vec![(0, 0)]];
    let mut found: Vec<(f64, Vec<bool>)> = Vec::new();
    while !level.is_empty() {
        let mut seen: HashSet<Vec<Hex>> = HashSet::new();
        // 周長 → (広がり, 六角形の集まり)
        let mut buckets: HashMap<usize, Vec<(f64, Vec<Hex>)>> = HashMap::new();
        for cells in &level {
            for &(q, r) in cells {
                for (dq, dr) in NEIGHBORS {
                    let new = (q + dq, r + dr);
                    if cells.contains(&new) {
                        continue;
                    }
                    let mut next = cells.clone();
                    next.push(new);
                    let next = canonical(&next);
                    if !seen.insert(next.clone()) {
                        continue;
                    }
                    // 1 つ足しても周長は 4 までしか減らない
                    let Some(turns) = outline(&next).filter(|t| t.len() <= m + 4) else {
                        continue;
                    };
                    let spread = spread(&next);
                    if turns.len() == m {
                        found.push((spread / next.len() as f64, turns.clone()));
                    }
                    buckets.entry(turns.len()).or_default().push((spread, next));
                }
            }
        }
        let mut keys: Vec<usize> = buckets.keys().copied().collect();
        keys.sort_unstable();
        level = Vec::new();
        for k in keys {
            let mut b = buckets.remove(&k).unwrap_or_default();
            b.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));
            level.extend(b.into_iter().take(SHAPES_KEPT).map(|(_, c)| c));
        }
    }
    found.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));
    found.dedup();
    found
        .into_iter()
        .take(4 * SHAPES_KEPT)
        .map(|(_, t)| t)
        .collect()
}

/// 平行移動・回転・鏡映で重なるものを同じ表し方にする。
fn canonical(cells: &[Hex]) -> Vec<Hex> {
    let mut best: Option<Vec<Hex>> = None;
    for mirrored in [false, true] {
        for turn in 0..6 {
            let mut c: Vec<Hex> = cells
                .iter()
                .map(|&(q, r)| {
                    let (mut q, mut r) = if mirrored { (r, q) } else { (q, r) };
                    for _ in 0..turn {
                        (q, r) = (-r, q + r);
                    }
                    (q, r)
                })
                .collect();
            let (q0, r0) = c
                .iter()
                .fold((i32::MAX, i32::MAX), |m, x| (m.0.min(x.0), m.1.min(x.1)));
            for x in c.iter_mut() {
                *x = (x.0 - q0, x.1 - r0);
            }
            c.sort_unstable();
            if best.as_ref().is_none_or(|b| c < *b) {
                best = Some(c);
            }
        }
    }
    best.unwrap_or_default()
}

/// 六角形の中心の、重心まわりの広がり (小さいほど丸い)。
fn spread(cells: &[Hex]) -> f64 {
    let xy: Vec<Point2> = cells
        .iter()
        .map(|&(q, r)| Point2::new(q as f64 + 0.5 * r as f64, 0.75f64.sqrt() * r as f64))
        .collect();
    let c = xy.iter().fold(Point2::ZERO, |s, &p| s + p) / xy.len() as f64;
    xy.iter().map(|p| (*p - c).norm_sq()).sum::<f64>()
}

/// 六角形の集まりの外周。穴があるか、外周が自分に触れるなら None。
fn outline(cells: &[Hex]) -> Option<Vec<bool>> {
    // 頂点を「中心を 3 倍した格子点 + 6 方向」の整数座標で表す
    let corner = |(q, r): Hex, k: usize| -> Hex {
        const D: [Hex; 6] = [(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)];
        (3 * q + D[k].0, 3 * r + D[k].1)
    };
    // k 番目と k+1 番目の頂点の間の辺の、向かいの六角形
    const ACROSS: [Hex; 6] = [(0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1), (1, 0)];
    let mut next: HashMap<Hex, Hex> = HashMap::new();
    for &(q, r) in cells {
        for (k, (dq, dr)) in ACROSS.iter().enumerate() {
            if !cells.contains(&(q + dq, r + dr)) {
                let from = corner((q, r), k);
                if next.insert(from, corner((q, r), (k + 1) % 6)).is_some() {
                    return None;
                }
            }
        }
    }
    let start = *next.keys().min()?;
    let mut path = vec![start];
    let mut cur = *next.get(&start)?;
    while cur != start {
        path.push(cur);
        cur = *next.get(&cur)?;
    }
    if path.len() != next.len() {
        return None;
    }
    let n = path.len();
    let turn = |k: usize| {
        let (a, b, c) = (path[(k + n - 1) % n], path[k], path[(k + 1) % n]);
        let (u, v) = ((b.0 - a.0, b.1 - a.1), (c.0 - b.0, c.1 - b.1));
        u.0 * v.1 - u.1 * v.0 > 0
    };
    Some((0..n).map(turn).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_outlines() {
        assert_eq!(outlines(10).len(), 1); // ナフタレン
        assert_eq!(outlines(12).len(), 1); // フェナレン
        assert_eq!(outlines(14).len(), 3); // ピレン・フェナントレン・アントラセン
        for m in [10, 14, 18, 24] {
            for t in outlines(m) {
                let convex = t.iter().filter(|&&x| x).count();
                assert_eq!(2 * convex, m + 6);
                let p = trace(&t);
                assert!((p[m - 1].distance(p[0]) - 1.0).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn double_bonds_get_their_geometry() {
        // シクロドデカ-1,3,5-トリエン (1Z,3E,5Z)。12 員環の形はフェナレンの外周
        // だけで、続く 4 原子に必ず内向きの頂点が 1 つ入る
        let sites = vec![Site::default(); 12];
        let doubles = [(0, false), (2, true), (4, false)];
        let p = &candidates(&sites, &doubles, 1)[0];
        for (k, trans) in doubles {
            let (a, u, v, d) = (p[(k + 11) % 12], p[k], p[k + 1], p[k + 2]);
            let same_side = (v - u).cross(a - u) * (v - u).cross(d - v) > 0.0;
            assert_eq!(same_side, !trans, "double bond at {k}");
        }
    }
}
