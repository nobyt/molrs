//! ひな形の無いかご型骨格の投影図 (GR-3.3.4)。
//!
//! 平面に広げると原子が詰まる骨格だけを対象にする。環系とその隣の原子を
//! 距離幾何で 3D に起こし (R/S の指定も満たす)、いろいろな向きから見た図を
//! 採点して、重なりの最も少ない向きを選ぶ。選んだ図は 2D で少し広げる。

use std::f64::consts::PI;

use crate::conformer::{bounds, embed_and_refine, minimize, stereo3d};
use crate::geometry::Vec3;
use crate::graph::MoleculeGraph;

use super::cage::{self, Cage, Frame, Target};
use super::chain_layout::assign_child_angles;
use super::point2::{snap_angle_30, Point2};
use super::ring_layout::RingSystem;
use super::ring_opt::{crosses, dist_to_segment};

/// 3D に起こすかごの大きさの上限 (原子数)。
const MAX_CORE: usize = 60;
/// 距離行列は分子全体で作るので、分子の大きさにも上限を置く (H を含む)。
const MAX_ATOMS: usize = 600;
/// 半球に撒く視線の数。
const VIEWS: usize = 400;
/// 2D で広げてみる向きの数。
const FINALISTS: usize = 40;

/// 環系の図の詰まり具合。
pub(crate) struct Crowding {
    pub cost: f64,
    /// 環の原子や結合に、互いに見分けにくい所がある
    pub rings: bool,
    /// 置換基や、くさびのための H の置き場が無い
    pub groups: bool,
}

/// 環系の座標の詰まり具合を測る。置換基と、くさびのために描く H も 1 結合ぶん
/// 出してみて数える。`slots` に角度の無いものは、空いた側へ出す。
pub(crate) fn crowding(
    g: &MoleculeGraph,
    vadj: &[Vec<usize>],
    pos: &[(usize, Point2)],
    slots: &[(usize, usize, f64)],
) -> Crowding {
    let index = |a: usize| pos.iter().position(|&(x, _)| x == a);
    let xy: Vec<Point2> = pos.iter().map(|&(_, p)| p).collect();
    let mut bonds = Vec::new();
    for (i, &(a, _)) in pos.iter().enumerate() {
        for j in g.adjacency[a].iter().filter_map(|&b| index(b)) {
            if j > i {
                bonds.push((i, j));
            }
        }
    }
    let mut out = measure(&xy, &bonds);

    let mut ends: Vec<(usize, Point2, f64)> = Vec::new();
    for (i, &(a, p)) in pos.iter().enumerate() {
        // (隣接, 重み)。環や鎖が続く置換基ほど、置き場が無いと困る
        let mut subst: Vec<(usize, f64)> = Vec::new();
        for &b in g.adjacency[a].iter().filter(|&&b| index(b).is_none()) {
            if vadj[a].contains(&b) {
                subst.push((b, if g.adjacency[b].len() > 1 { 1.5 } else { 1.0 }));
            } else if g.atoms[a].chiral_tag.is_some() {
                subst.push((b, 0.5));
            }
        }
        let dirs: Vec<f64> = bonds
            .iter()
            .filter(|&&(x, y)| x == i || y == i)
            .map(|&(x, y)| (xy[if x == i { y } else { x }] - p).angle())
            .collect();
        let free = assign_child_angles(&dirs, subst.len(), false);
        for (&(b, w), &ang) in subst.iter().zip(&free) {
            let slot = slots.iter().find(|s| (s.0, s.1) == (a, b));
            let ang = slot.map_or(ang, |s| s.2);
            ends.push((i, p + Point2::from_angle(ang), w));
        }
    }
    for (k, &(v, end, w)) in ends.iter().enumerate() {
        for (x, q) in xy.iter().enumerate() {
            if x != v {
                let d = end.distance(*q);
                out.groups |= d < 0.45;
                out.cost += ((0.6 - d).max(0.0) * 8.0 + (0.5 - d).max(0.0) * 40.0) * w;
            }
        }
        for &(a, b) in bonds.iter().filter(|&&(a, b)| a != v && b != v) {
            out.cost += (0.25 - dist_to_segment(end, xy[a], xy[b])).max(0.0) * 5.0 * w;
            if crosses(xy[v], end, xy[a], xy[b]) {
                out.cost += w;
            }
        }
        for &(_, e, u) in &ends[k + 1..] {
            let d = end.distance(e);
            out.groups |= d < 0.45;
            out.cost += ((0.7 - d).max(0.0) * 8.0 + (0.5 - d).max(0.0) * 40.0) * w.min(u);
        }
    }
    out
}

fn measure(xy: &[Point2], bonds: &[(usize, usize)]) -> Crowding {
    let (mut cost, mut closest, mut grazing) = (0.0, f64::MAX, f64::MAX);
    for i in 0..xy.len() {
        for j in i + 1..xy.len() {
            let d = xy[i].distance(xy[j]);
            // 結合した 2 原子も、縮みすぎると読めない
            closest = closest.min(d);
            cost += (0.6 - d).max(0.0) * 10.0 + (0.4 - d).max(0.0) * 20.0;
        }
    }
    for (k, &(a, b)) in bonds.iter().enumerate() {
        for (x, &p) in xy.iter().enumerate() {
            if x != a && x != b {
                let d = dist_to_segment(p, xy[a], xy[b]);
                grazing = grazing.min(d);
                cost += (0.25 - d).max(0.0) * 12.0;
            }
        }
        for &(c, d) in &bonds[k + 1..] {
            if a != c && a != d && b != c && b != d && crosses(xy[a], xy[b], xy[c], xy[d]) {
                cost += 0.5;
            }
        }
        let len = xy[a].distance(xy[b]);
        cost += (len - 1.0).abs() * 0.5 + (len - 1.35).max(0.0) * 4.0;
    }
    Crowding {
        cost,
        rings: closest < 0.5 || grazing < 0.12,
        groups: false,
    }
}

/// 環系を 3D 骨格の投影図にする。かご型でなければ None。
pub(crate) fn layout(g: &MoleculeGraph, sys: &RingSystem, vadj: &[Vec<usize>]) -> Option<Cage> {
    if g.atoms.len() > MAX_ATOMS {
        return None;
    }
    let core = cage_core(g, sys);
    if !(5..=MAX_CORE).contains(&core.len()) {
        return None;
    }
    // かごと、その隣の原子 (置換基と H の向きを知るため)
    let mut members = core.clone();
    for &a in &core {
        for &b in &g.adjacency[a] {
            if !members.contains(&b) {
                members.push(b);
            }
        }
    }
    let p3 = embed(g, &members, core.len())?;
    let index = |a: usize| members.iter().position(|&x| x == a);
    let adj: Vec<Vec<usize>> = core
        .iter()
        .map(|&a| {
            g.adjacency[a]
                .iter()
                .filter_map(|&b| index(b).filter(|&k| k < core.len()))
                .collect()
        })
        .collect();
    let bonds: Vec<(usize, usize)> = (0..core.len())
        .flat_map(|i| adj[i].iter().filter(move |&&j| j > i).map(move |&j| (i, j)))
        .collect();
    let target = Target::new(g, sys, vadj);
    // (かごの番号, 環外の隣接)
    let outside: Vec<(usize, usize)> = (0..core.len())
        .flat_map(|v| g.adjacency[core[v]].iter().map(move |&b| (v, b)))
        .filter(|&(_, b)| index(b).is_some_and(|k| k >= core.len()))
        .collect();
    let stubs: Vec<(usize, usize)> = outside
        .iter()
        .filter(|&&(_, b)| target.is_visible(b))
        .filter_map(|&(v, b)| Some((v, index(b)?)))
        .collect();

    let mut views: Vec<(f64, Vec<Vec3>)> = directions(&p3[..core.len()], &bonds)
        .into_iter()
        .map(|z| {
            let p = seen_from(&p3, z);
            (view_cost(&p, core.len(), &bonds, &stubs), p)
        })
        .collect();
    views.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut best: Option<(f64, Cage)> = None;
    for (view, p) in views.into_iter().take(FINALISTS) {
        let p = upright(&p, core.len(), &bonds);
        let xy = spread(&p[..core.len()], &bonds);
        let slots = slots(&p, &xy, &bonds, &outside, &|b| index(b), &core, &target);
        let frame = Frame {
            xy,
            xyz: p[..core.len()].to_vec(),
            adj: adj.clone(),
            slots: Vec::new(),
        };
        let Some(c) = cage::finish(&target, sys, &frame, &core, slots, 0.3) else {
            continue;
        };
        let cost = crowding(g, vadj, &c.pos, &c.slots).cost + 0.2 * view;
        if best.as_ref().is_none_or(|(b, _)| cost < b - 1e-6) {
            best = Some((cost, c));
        }
    }
    best.map(|(_, c)| c)
}

/// ホモキュバンのように、原子 1 つあたりの環内の結合が多い密なかごか。
/// ノルボルナン (2.29) やアダマンタン (2.4)、多環天然物は当たらない。
pub(crate) fn is_compact(g: &MoleculeGraph, sys: &RingSystem) -> bool {
    let core = cage_core(g, sys);
    let ends: usize = core
        .iter()
        .map(|&a| g.adjacency[a].iter().filter(|b| core.contains(b)).count())
        .sum();
    !core.is_empty() && ends as f64 >= 2.5 * core.len() as f64
}

/// 1 辺で縮環しているだけの環を端から外した残り。かご型でなければ空。
fn cage_core(g: &MoleculeGraph, sys: &RingSystem) -> Vec<usize> {
    let mut rings: Vec<&Vec<usize>> = sys.rings.iter().map(|&r| &g.ring_atom_sets[r]).collect();
    let leaf = |rings: &[&Vec<usize>], k: usize| {
        let shared: Vec<usize> = rings[k]
            .iter()
            .copied()
            .filter(|a| {
                rings
                    .iter()
                    .enumerate()
                    .any(|(j, r)| j != k && r.contains(a))
            })
            .collect();
        shared.len() == 2 && g.adjacency[shared[0]].contains(&shared[1])
    };
    while let Some(k) = (0..rings.len()).find(|&k| leaf(&rings, k)) {
        rings.remove(k);
    }
    if rings.len() < 2 {
        return Vec::new();
    }
    let in_core = |a: &usize| rings.iter().any(|r| r.contains(a));
    sys.atoms.iter().copied().filter(in_core).collect()
}

/// `members` の 3D 座標。結合長の平均を 1 にし、かごの重心を原点に置く。
fn embed(g: &MoleculeGraph, members: &[usize], n_core: usize) -> Option<Vec<Vec3>> {
    let bm = bounds::build_bounds(g).submatrix(members);
    let index = |a: usize| members.iter().position(|&x| x == a);
    let volumes: Vec<minimize::VolumeConstraint> = stereo3d::build_volume_constraints(g)
        .into_iter()
        .filter_map(|v| {
            let [a, b, c, d] = v.atoms.map(index);
            Some(minimize::VolumeConstraint {
                atoms: [a?, b?, c?, d?],
                ..v
            })
        })
        .collect();
    let (mut p, _) = embed_and_refine(
        &bm,
        &volumes,
        0xC0FFEE,
        12,
        minimize::default_iterations(members.len()),
    )?;
    let center = p[..n_core].iter().fold(Vec3::ZERO, |s, &x| s + x) / n_core as f64;
    let mut lengths = Vec::new();
    for i in 0..n_core {
        for j in i + 1..n_core {
            if g.adjacency[members[i]].contains(&members[j]) {
                lengths.push(p[i].distance(p[j]));
            }
        }
    }
    let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
    if !mean.is_finite() || mean < 1e-6 {
        return None;
    }
    for x in p.iter_mut() {
        *x = (*x - center) / mean;
    }
    Some(p)
}

/// 視線の候補。半球に均等に撒いた向きと、骨格の対称性に合いやすい向き
/// (原子・結合の中点・その外積)。
fn directions(p: &[Vec3], bonds: &[(usize, usize)]) -> Vec<Vec3> {
    let mut out = Vec::new();
    let mut push = |v: Vec3| {
        if let Some(u) = v.normalized().filter(|_| v.norm() > 0.05) {
            out.push(u);
            out.push(u * -1.0);
        }
    };
    let golden = PI * (3.0 - 5f64.sqrt());
    for k in 0..VIEWS {
        let z = (k as f64 + 0.5) / VIEWS as f64;
        let (s, c) = (k as f64 * golden).sin_cos();
        let r = (1.0 - z * z).sqrt();
        push(Vec3::new(r * c, r * s, z));
    }
    for (k, &(a, b)) in bonds.iter().enumerate() {
        push(p[a] + p[b]);
        for &(c, d) in bonds[k + 1..].iter().take(12) {
            push((p[b] - p[a]).cross(p[d] - p[c]));
        }
    }
    p.iter().for_each(|&x| push(x));
    out
}

/// 視線 z を手前向きにした画面座標。
fn seen_from(p: &[Vec3], z: Vec3) -> Vec<Vec3> {
    let up = if z.y.abs() < 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let y = (up - z * z.dot(up)).normalized().unwrap_or(Vec3::ZERO);
    let x = y.cross(z);
    p.iter()
        .map(|&q| Vec3::new(x.dot(q), y.dot(q), z.dot(q)))
        .collect()
}

fn flat(p: Vec3) -> Point2 {
    Point2::new(p.x, p.y)
}

/// 向きの悪さ。置換基は、かごの内側に重なって見えるほど悪い。
fn view_cost(p: &[Vec3], n: usize, bonds: &[(usize, usize)], stubs: &[(usize, usize)]) -> f64 {
    let xy: Vec<Point2> = p[..n].iter().map(|&q| flat(q)).collect();
    let mut cost = measure(&xy, bonds).cost;
    for &(v, k) in stubs {
        let end = flat(p[k]);
        cost += (0.5 - end.distance(xy[v])).max(0.0) * 2.0;
        for (_, q) in xy.iter().enumerate().filter(|&(x, _)| x != v) {
            cost += (0.6 - end.distance(*q)).max(0.0) * 3.0;
        }
        for &(a, b) in bonds.iter().filter(|&&(a, b)| a != v && b != v) {
            if crosses(xy[v], end, xy[a], xy[b]) {
                cost += 0.5;
            }
        }
    }
    cost
}

/// 画面内の回し方を決める。水平・垂直・30° の倍数に乗る結合を増やす。
fn upright(p: &[Vec3], n: usize, bonds: &[(usize, usize)]) -> Vec<Vec3> {
    let angle = |&(a, b): &(usize, usize)| {
        let d = flat(p[b]) - flat(p[a]);
        (d.angle(), d.norm())
    };
    let turned = |t: f64, q: Vec3| {
        let r = flat(q).rotated(t);
        Vec3::new(r.x, r.y, q.z)
    };
    let mut best = (f64::MAX, 0.0);
    for (base, _) in bonds.iter().map(angle) {
        for k in 0..12 {
            let t = k as f64 * PI / 6.0 - base;
            let mut cost = 0.0;
            for (a, len) in bonds.iter().map(angle) {
                let off = |step: f64| {
                    let x = (a + t).rem_euclid(step);
                    x.min(step - x).min(0.15)
                };
                cost += len * (off(PI / 6.0) + 0.5 * off(PI / 2.0));
            }
            // 横長に、手前の原子を下に置く
            let (mut w, mut h, mut lean) = (0f64, 0f64, 0.0);
            for &q in &p[..n] {
                let q = turned(t, q);
                w = w.max(q.x.abs());
                h = h.max(q.y.abs());
                lean += q.y * q.z;
            }
            cost += 0.3 * (h - w) + 0.02 * lean;
            if cost < best.0 - 1e-6 {
                best = (cost, t);
            }
        }
    }
    p.iter().map(|&q| turned(best.1, q)).collect()
}

/// 投影した図を、形を保ちながら少し広げて原子どうし・原子と結合を離す。
fn spread(p: &[Vec3], bonds: &[(usize, usize)]) -> Vec<Point2> {
    const GAP: f64 = 0.62;
    const MARGIN: f64 = 0.3;
    // 奥行きで縮む結合が多いので、全体を大きめに描く
    let mean: f64 = bonds
        .iter()
        .map(|&(a, b)| flat(p[a]).distance(flat(p[b])))
        .sum::<f64>()
        / bonds.len() as f64;
    let scale = (0.95 / mean.max(0.1)).clamp(1.0, 1.35);
    let home: Vec<Point2> = p.iter().map(|&q| flat(q) * scale).collect();
    let mut x = home.clone();
    for _ in 0..300 {
        let mut f: Vec<Point2> = (0..x.len()).map(|i| (home[i] - x[i]) * 0.15).collect();
        for i in 0..x.len() {
            for j in i + 1..x.len() {
                let d = x[j] - x[i];
                let r = d.norm().max(1e-6);
                if r < GAP {
                    let g = d * ((GAP - r) / r * 0.5);
                    f[i] = f[i] - g;
                    f[j] = f[j] + g;
                }
            }
        }
        for &(a, b) in bonds {
            let d = x[b] - x[a];
            let r = d.norm().max(1e-6);
            let g = d * ((r - 1.25).max(0.0) / r * 0.5);
            f[a] = f[a] + g;
            f[b] = f[b] - g;
            for c in (0..x.len()).filter(|&c| c != a && c != b) {
                let t = ((x[c] - x[a]).dot(d) / (r * r)).clamp(0.0, 1.0);
                let away = x[c] - (x[a] + d * t);
                let s = away.norm();
                if s < MARGIN && s > 1e-6 {
                    let g = away * ((MARGIN - s) / s * 0.4);
                    f[c] = f[c] + g;
                    f[a] = f[a] - g * (1.0 - t);
                    f[b] = f[b] - g * t;
                }
            }
        }
        for (q, g) in x.iter_mut().zip(&f) {
            *q = *q + *g * 0.3;
        }
    }
    x
}

/// 置換基を出す角度。3D で見える向きから離れすぎない範囲で、空いた所を選ぶ。
fn slots(
    p: &[Vec3],
    xy: &[Point2],
    bonds: &[(usize, usize)],
    outside: &[(usize, usize)],
    index: &dyn Fn(usize) -> Option<usize>,
    core: &[usize],
    t: &Target,
) -> Vec<(usize, usize, f64)> {
    let mut out: Vec<(usize, usize, f64)> = Vec::new();
    let mut ends: Vec<(usize, Point2)> = Vec::new();
    // 描く置換基を先に決め、くさび用の H は残った所へ
    let (seen, hidden): (Vec<_>, Vec<_>) = outside.iter().partition(|&&(_, b)| t.is_visible(b));
    for (v, b) in seen.into_iter().chain(hidden) {
        let Some(k) = index(b) else { continue };
        let real = flat(p[k]) - flat(p[v]);
        let cost = |ang: f64| {
            let end = xy[v] + Point2::from_angle(ang);
            let mut s = real.norm() * (1.0 - (ang - real.angle()).cos()) * 1.5;
            for (x, q) in xy.iter().enumerate() {
                if x != v {
                    let d = end.distance(*q);
                    s += (0.7 - d).max(0.0) * 5.0 + (0.5 - d).max(0.0) * 20.0;
                }
            }
            for &(w, e) in &ends {
                s += (0.8 - end.distance(e)).max(0.0) * 5.0;
                if w != v && crosses(xy[v], end, xy[w], e) {
                    s += 1.0;
                }
            }
            for &(a, b) in bonds {
                if a != v && b != v {
                    if crosses(xy[v], end, xy[a], xy[b]) {
                        s += 0.8;
                    }
                    s += (0.3 - dist_to_segment(end, xy[a], xy[b])).max(0.0) * 4.0;
                } else {
                    // 環の結合と重なる向きは避ける
                    let w = if a == v { b } else { a };
                    let turn = (ang - (xy[w] - xy[v]).angle()).cos();
                    s += (turn - 0.8).max(0.0) * 10.0;
                }
            }
            s
        };
        let exact = real.angle();
        let ang = (0..12)
            .map(|i| snap_angle_30(exact) + i as f64 * PI / 6.0)
            .chain([exact])
            .map(|a| (cost(a), a))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(exact, |a| a.1);
        ends.push((v, xy[v] + Point2::from_angle(ang)));
        out.push((core[v], b, ang));
    }
    out
}
