//! かご型骨格の投影図 (IUPAC 2008 GR-3.3.4, GR-4.2.6)。
//!
//! ノルボルナン・アダマンタン・キュバンは、慣用の投影図をひな形として持つ。
//! フラーレンのような多面体は、骨格を 3D に起こして見やすい向きから投影する。
//!
//! ひな形は「描く座標」と「実際の 3D 骨格」の組で、環系の一部に一致すればよい
//! (置換基や縮環が付いていてもよい)。どの原子をどの頂点に置くかと、CH2 の
//! 2 つの置換位置 (エキソ/エンド等) のどちらに出すかは、3D 骨格で R/S を
//! 計算して決める。図の遠近とくさびが食い違わないようにするため。

use std::f64::consts::PI;

use crate::geometry::{jacobi_eigen, Vec3};
use crate::graph::MoleculeGraph;
use crate::stereo::cip_ranks;

use super::point2::{snap_angle_30, Point2};
use super::ring_layout::RingSystem;
use super::ring_opt;
use super::stereo2d::rs_from_3d;

/// 描いた環系。座標のほか、置換基を出す向きと奥行きを持つ。
pub(crate) struct Cage {
    /// 環系の全原子の座標
    pub pos: Vec<(usize, Point2)>,
    /// (環原子, 環外の隣接, 角度)
    pub slots: Vec<(usize, usize, f64)>,
    /// かごの原子の奥行き (大きいほど手前)
    pub depth: Vec<(usize, f64)>,
    /// 閉じた多面体か。手前と奥の原子が近くに見えるのは当然なので描き直さない
    pub closed: bool,
}

/// 描く長さは、奥行きで縮む辺を除いて 1 に揃えてある。
///
/// ひな形の頂点: 描く位置、3D 骨格での位置 (z は手前が正)、置換基を出す
/// 角度 (度)。2 つあるときは先を優先する。空なら環の外側の二等分。
type Vertex = ((f64, f64), (f64, f64, f64), &'static [f64]);

struct Template {
    vertices: &'static [Vertex],
    edges: &'static [(usize, usize)],
    /// 平らに描いた六員環を優先する骨格か (GR-3.3.4)。その場合、芳香環や
    /// 2 つ以上の縮環が付いたら投影図にしない
    prefers_flat_when_fused: bool,
    /// この頂点がヘテロ原子のときだけ使う
    hetero: Option<usize>,
}

/// GR-4.2.6 の図。C7 が上、C4 が手前。3D 座標は図への当てはめ。
const NORBORNANE: Template = Template {
    vertices: &[
        ((0.2130, 0.5076), (0.203, 0.712, -0.505), &[30.0]),
        ((1.1492, 0.1562), (1.133, -0.023, -0.398), &[30.0, 300.0]),
        ((0.7663, -0.7676), (0.811, -0.730, 0.502), &[0.0, 270.0]),
        ((-0.1897, -0.4742), (-0.264, -0.313, 0.798), &[240.0]),
        (
            (-1.1542, -0.7385),
            (-1.038, -0.602, -0.059),
            &[180.0, 270.0],
        ),
        ((-0.7266, 0.1655), (-0.716, 0.106, -0.959), &[150.0, 300.0]),
        ((-0.0600, 1.1500), (-0.130, 0.849, 0.622), &[30.0, 150.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (0, 6),
        (3, 6),
    ],
    prefers_flat_when_fused: true,
    hetero: None,
};

/// GR-4.2.6 の図。橋頭の 1 つが真上、もう 1 つが手前。
const ADAMANTANE: Template = Template {
    vertices: &[
        ((0.1694, 1.2252), (0.006, 1.129, 0.409), &[90.0]),
        ((-0.7687, 0.8788), (-0.798, 1.021, -0.471), &[150.0, 60.0]),
        ((-0.7591, -0.1212), (-0.808, -0.102, -0.882), &[210.0]),
        ((0.2028, -0.3946), (0.280, -0.379, -1.296), &[270.0, 60.0]),
        ((1.1639, -0.1183), (1.090, -0.279, -0.421), &[330.0]),
        ((1.1080, 0.8802), (1.089, 0.846, -0.012), &[0.0, 60.0]),
        ((-0.2447, 0.3150), (-0.280, 0.379, 1.296), &[150.0, 0.0]),
        ((-0.2920, -0.6839), (-0.287, -0.748, 0.894), &[240.0]),
        ((-1.2417, -0.9970), (-1.089, -0.846, 0.012), &[180.0, 270.0]),
        ((0.6621, -0.9833), (0.798, -1.021, 0.471), &[0.0, 270.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (0, 6),
        (6, 7),
        (7, 8),
        (8, 2),
        (7, 9),
        (9, 4),
    ],
    prefers_flat_when_fused: false,
    hetero: None,
};

/// トロパンの慣用の図。N が上、2 炭素の橋が左、3 炭素の橋が右。
const TROPANE: Template = Template {
    vertices: &[
        ((0.2162, 0.4399), (-0.125, 0.716, -0.454), &[60.0]),
        ((1.1935, 0.6514), (0.869, 0.469, -0.542), &[60.0, 330.0]),
        ((1.6898, -0.2167), (1.095, -0.427, -0.106), &[0.0, 270.0]),
        ((0.7941, -0.6612), (0.589, -0.575, 0.769), &[300.0, 60.0]),
        ((-0.1901, -0.4838), (-0.378, -0.229, 0.734), &[240.0]),
        (
            (-1.1559, -0.7430),
            (-0.895, -0.648, -0.043),
            &[180.0, 270.0],
        ),
        ((-0.7466, 0.1694), (-0.727, -0.019, -0.833), &[150.0, 300.0]),
        ((-0.0600, 1.1500), (-0.429, 0.713, 0.476), &[90.0, 150.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 0),
        (0, 7),
        (4, 7),
    ],
    prefers_flat_when_fused: true,
    hetero: Some(7),
};

/// ビシクロ[3.3.1] (グラナタン、ビスピジンなど)。トロパンの図の 3 炭素の
/// 橋を、橋頭の中点のまわりに 180° 回して左にも置いたもの。
const BICYCLO_3_3_1: Template = Template {
    vertices: &[
        ((0.2162, 0.4399), (-0.125, 0.716, -0.454), &[60.0]),
        ((1.1935, 0.6514), (0.869, 0.469, -0.542), &[60.0, 330.0]),
        ((1.6898, -0.2167), (1.095, -0.427, -0.106), &[0.0, 270.0]),
        ((0.7941, -0.6612), (0.589, -0.575, 0.769), &[300.0, 60.0]),
        ((-0.1901, -0.4838), (-0.378, -0.229, 0.734), &[240.0]),
        ((-1.1674, -0.6953), (-1.059, -0.811, 0.229), &[180.0, 270.0]),
        ((-1.6637, 0.1728), (-0.979, -0.724, -0.786), &[180.0, 240.0]),
        ((-0.7680, 0.6173), (-0.779, 0.233, -1.082), &[150.0, 90.0]),
        ((-0.0600, 1.1500), (-0.429, 0.713, 0.476), &[90.0, 150.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 0),
        (0, 8),
        (4, 8),
    ],
    prefers_flat_when_fused: true,
    hetero: None,
};

/// アダマンタンと同じ向きから見た図。3D 骨格をそのまま投影している。
const DIAMANTANE: Template = Template {
    vertices: &[
        ((-0.8478, 0.9531), (-0.809, 1.041, -0.475), &[150.0, 60.0]),
        ((0.1247, 1.1860), (0.006, 1.151, 0.417), &[90.0]),
        ((1.0486, 0.8035), (1.104, 0.863, -0.01), &[0.0, 60.0]),
        ((1.1429, -0.1920), (1.108, -0.278, -0.426), &[330.0]),
        ((0.1733, -0.4371), (0.286, -0.394, -1.327), &[60.0]),
        ((0.2946, -1.4297), (0.278, -1.539, -1.732), &[330.0, 180.0]),
        ((-0.1300, -2.3351), (-0.011, -2.3, -0.833), &[270.0]),
        ((-1.0539, -1.9524), (-1.11, -2.012, -0.406), &[240.0, 180.0]),
        ((-1.1482, -0.9568), (-1.113, -0.871, 0.01), &[150.0]),
        ((-0.7452, -0.0416), (-0.821, -0.098, -0.895), &[180.0]),
        ((-0.1787, -0.7117), (-0.292, -0.755, 0.911), &[240.0]),
        ((-0.3005, 0.2809), (-0.284, 0.39, 1.316), &[150.0, 0.0]),
        ((0.7398, -1.1072), (0.816, -1.05, 0.479), &[0.0]),
        ((0.8424, -2.1019), (0.804, -2.19, 0.059), &[240.0, 330.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 9),
        (8, 10),
        (10, 11),
        (10, 12),
        (12, 13),
        (9, 0),
        (11, 1),
        (12, 3),
        (9, 4),
        (13, 6),
    ],
    prefers_flat_when_fused: false,
    hetero: None,
};

/// 橋頭を左右に置き、3 本の CH2 を上・下・手前に描く。
const BICYCLO_1_1_1: Template = Template {
    vertices: &[
        ((-0.85, 0.0), (-0.75, 0.0, 0.0), &[180.0]),
        ((0.85, 0.0), (0.75, 0.0, 0.0), &[0.0]),
        ((0.0, 0.75), (0.0, 0.75, -0.6), &[120.0, 60.0]),
        ((0.0, -0.75), (0.0, -0.9, -0.3), &[240.0, 300.0]),
        ((0.0, 0.18), (0.0, 0.18, 0.95), &[60.0, 300.0]),
    ],
    edges: &[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)],
    prefers_flat_when_fused: false,
    hetero: None,
};

/// GR-3.3.4 の図。ジヒドロアントラセンを平らに描き、3 つ目の環を上に出す。
const TRIPTYCENE: Template = Template {
    vertices: &[
        ((0.0, 1.0), (0.0, 1.0, 0.0), &[45.0]),
        ((0.866, 0.5), (0.866, 0.5, -0.5), &[]),
        ((0.866, -0.5), (0.866, -0.5, -0.5), &[]),
        ((0.0, -1.0), (0.0, -1.0, 0.0), &[270.0]),
        ((-0.866, -0.5), (-0.866, -0.5, -0.5), &[]),
        ((-0.866, 0.5), (-0.866, 0.5, -0.5), &[]),
        ((1.732, -1.0), (1.732, -1.0, -0.5), &[]),
        ((2.598, -0.5), (2.598, -0.5, -0.5), &[]),
        ((2.598, 0.5), (2.598, 0.5, -0.5), &[]),
        ((1.732, 1.0), (1.732, 1.0, -0.5), &[]),
        ((-1.732, -1.0), (-1.732, -1.0, -0.5), &[]),
        ((-2.598, -0.5), (-2.598, -0.5, -0.5), &[]),
        ((-2.598, 0.5), (-2.598, 0.5, -0.5), &[]),
        ((-1.732, 1.0), (-1.732, 1.0, -0.5), &[]),
        ((-0.4, 1.75), (-0.4, 1.75, 1.0), &[]),
        ((0.6, 1.75), (0.6, 1.75, 1.0), &[]),
        ((1.1, 2.62), (1.1, 2.62, 1.0), &[]),
        ((0.6, 3.48), (0.6, 3.48, 1.0), &[]),
        ((-0.4, 3.48), (-0.4, 3.48, 1.0), &[]),
        ((-0.9, 2.62), (-0.9, 2.62, 1.0), &[]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (2, 6),
        (6, 7),
        (7, 8),
        (8, 9),
        (9, 1),
        (4, 10),
        (10, 11),
        (11, 12),
        (12, 13),
        (13, 5),
        (0, 14),
        (3, 15),
        (14, 15),
        (15, 16),
        (16, 17),
        (17, 18),
        (18, 19),
        (19, 14),
    ],
    prefers_flat_when_fused: false,
    hetero: None,
};

/// GR-3.3.4 の図。ずらした 2 つの正方形で、左下が手前。
const CUBANE: Template = Template {
    vertices: &[
        ((0.0, 0.0), (-0.5, -0.5, 0.5), &[225.0]),
        ((1.0, 0.0), (0.5, -0.5, 0.5), &[315.0]),
        ((1.0, 1.0), (0.5, 0.5, 0.5), &[90.0]),
        ((0.0, 1.0), (-0.5, 0.5, 0.5), &[135.0]),
        ((0.65, 0.55), (-0.5, -0.5, -0.5), &[150.0]),
        ((1.65, 0.55), (0.5, -0.5, -0.5), &[315.0]),
        ((1.65, 1.55), (0.5, 0.5, -0.5), &[45.0]),
        ((0.65, 1.55), (-0.5, 0.5, -0.5), &[135.0]),
    ],
    edges: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
    prefers_flat_when_fused: false,
    hetero: None,
};

/// 頂点に 1 つの向きで描いた骨格。
pub(super) struct Frame {
    pub xy: Vec<Point2>,
    pub xyz: Vec<Vec3>,
    pub adj: Vec<Vec<usize>>,
    /// 置換基を出す (角度, 3D での向き)
    pub slots: Vec<Vec<(f64, Vec3)>>,
}

impl Frame {
    fn from_template(t: &Template) -> Frame {
        let xy: Vec<Point2> = t
            .vertices
            .iter()
            .map(|v| Point2::new(v.0 .0, v.0 .1))
            .collect();
        let xyz: Vec<Vec3> = t
            .vertices
            .iter()
            .map(|v| Vec3::new(v.1 .0, v.1 .1, v.1 .2))
            .collect();
        let mut adj = vec![Vec::new(); xy.len()];
        for &(i, j) in t.edges {
            adj[i].push(j);
            adj[j].push(i);
        }
        let slots = (0..xy.len())
            .map(|v| {
                let u: Vec<Vec3> = adj[v]
                    .iter()
                    .map(|&x| (xyz[x] - xyz[v]).normalized().unwrap_or(Vec3::ZERO))
                    .collect();
                let out = u.iter().fold(Vec3::ZERO, |s, &x| s - x);
                let out = out.normalized().unwrap_or(Vec3::ZERO);
                let angles: Vec<f64> = t.vertices[v].2.iter().map(|a| a.to_radians()).collect();
                if angles.len() < 2 {
                    let angle = angles.first().copied();
                    return vec![(angle.unwrap_or_else(|| outward(&xy, &adj, v)), out)];
                }
                // sp3 の残り 2 本: 二等分面の両側に開く
                let side = u[0].cross(u[1]).normalized().unwrap_or(Vec3::ZERO);
                let (p, q) = (out * 0.577 + side * 0.816, out * 0.577 - side * 0.816);
                let off = |d: Vec3, a: f64| angle_diff(Point2::new(d.x, d.y).angle(), a);
                if off(p, angles[0]) + off(q, angles[1]) <= off(q, angles[0]) + off(p, angles[1]) {
                    vec![(angles[0], p), (angles[1], q)]
                } else {
                    vec![(angles[0], q), (angles[1], p)]
                }
            })
            .collect();
        Frame {
            xy,
            xyz,
            adj,
            slots,
        }
    }
}

/// 頂点 v の環結合の反対側 (30° 刻み)。
fn outward(xy: &[Point2], adj: &[Vec<usize>], v: usize) -> f64 {
    let sum = adj[v].iter().fold(Point2::ZERO, |s, &x| {
        s + (xy[x] - xy[v]).normalized().unwrap_or(Point2::ZERO)
    });
    snap_angle_30((-sum).angle())
}

fn angle_diff(a: f64, b: f64) -> f64 {
    let d = (a - b).abs() % (2.0 * PI);
    d.min(2.0 * PI - d)
}

/// 分子側の情報をまとめたもの。
pub(super) struct Target<'a> {
    g: &'a MoleculeGraph,
    vadj: &'a [Vec<usize>],
    ranks: Vec<usize>,
    in_sys: Vec<bool>,
}

/// 1 つの当てはめ。`atoms[v]` が頂点 v の原子。
struct Fit {
    cost: f64,
    slots: Vec<(usize, usize, f64)>,
}

/// 環系が投影図で描くかご型骨格を含むなら、その図。
pub(crate) fn layout(g: &MoleculeGraph, sys: &RingSystem, vadj: &[Vec<usize>]) -> Option<Cage> {
    if sys.atoms.len() < 5 || sys.rings.len() < 2 {
        return None;
    }
    let mut target = Target::new(g, sys, vadj);
    if let Some(core) = polyhedron_core(&target, sys) {
        return project_polyhedron(&target, sys, &core);
    }
    for t in [
        &DIAMANTANE,
        &ADAMANTANE,
        &CUBANE,
        &TRIPTYCENE,
        &NORBORNANE,
        &TROPANE,
        &BICYCLO_3_3_1,
        &BICYCLO_1_1_1,
    ] {
        let frame = Frame::from_template(t);
        let maps: Vec<Vec<usize>> = matches(&target, sys, &frame)
            .into_iter()
            .filter(|m| t.hetero.is_none_or(|v| g.atoms[m[v]].symbol != "C"))
            .filter(|m| fusion_allowed(&target, sys, m, &frame, t.prefers_flat_when_fused))
            .collect();
        if maps.is_empty() {
            continue;
        }
        if target.ranks.is_empty() {
            target.ranks = cip_ranks(g);
        }
        let mut best: Option<(Fit, Vec<usize>)> = None;
        for atoms in maps {
            let Some(fit) = fit(&target, &frame, &atoms) else {
                continue;
            };
            if best.as_ref().is_none_or(|(b, _)| fit.cost < b.cost - 1e-9) {
                best = Some((fit, atoms));
            }
        }
        let Some((fit, atoms)) = best else { continue };
        if let Some(cage) = finish(&target, sys, &frame, &atoms, fit.slots, 0.5) {
            return Some(cage);
        }
    }
    None
}

/// ひな形と一致する原子の組を全て挙げる (対称で同じ組になるものも含む)。
fn matches(t: &Target, sys: &RingSystem, f: &Frame) -> Vec<Vec<usize>> {
    // 前の頂点と必ず隣り合う順に並べる
    let n = f.xy.len();
    let mut order = vec![0];
    while order.len() < n {
        let next = (0..n)
            .find(|v| !order.contains(v) && f.adj[*v].iter().any(|x| order.contains(x)))
            .expect("template is connected");
        order.push(next);
    }
    let mut out = Vec::new();
    let mut map = vec![usize::MAX; n];
    extend(t, sys, f, &order, 0, &mut map, &mut out);
    out
}

fn extend(
    t: &Target,
    sys: &RingSystem,
    f: &Frame,
    order: &[usize],
    k: usize,
    map: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
) {
    if out.len() >= 4000 {
        return;
    }
    if k == order.len() {
        out.push(map.clone());
        return;
    }
    let v = order[k];
    let candidates: Vec<usize> = match f.adj[v].iter().find(|&&x| map[x] != usize::MAX) {
        Some(&p) => t.g.adjacency[map[p]]
            .iter()
            .copied()
            .filter(|&a| t.in_sys[a])
            .collect(),
        None => sys.atoms.clone(),
    };
    for a in candidates {
        let fits = !map.contains(&a)
            && t.g.adjacency[a].len() >= f.adj[v].len()
            && order[..k]
                .iter()
                .all(|&u| t.g.adjacency[a].contains(&map[u]) == f.adj[v].contains(&u));
        if fits {
            map[v] = a;
            extend(t, sys, f, order, k + 1, map, out);
            map[v] = usize::MAX;
        }
    }
}

/// かごに入らない環系の原子の塊が、どれもかごの 1 辺に縮環しているだけか。
fn fusion_allowed(
    t: &Target,
    sys: &RingSystem,
    atoms: &[usize],
    f: &Frame,
    prefers_flat: bool,
) -> bool {
    let extra: Vec<usize> = sys
        .atoms
        .iter()
        .copied()
        .filter(|a| !atoms.contains(a))
        .collect();
    let mut seen: Vec<usize> = Vec::new();
    let mut parts = 0;
    for &start in &extra {
        if seen.contains(&start) {
            continue;
        }
        parts += 1;
        seen.push(start);
        let mut stack = vec![start];
        let mut joints: Vec<usize> = Vec::new();
        while let Some(a) = stack.pop() {
            for &b in t.g.adjacency[a].iter().filter(|&&b| t.in_sys[b]) {
                if let Some(v) = atoms.iter().position(|&x| x == b) {
                    if !joints.contains(&v) {
                        joints.push(v);
                    }
                } else if !seen.contains(&b) {
                    seen.push(b);
                    stack.push(b);
                }
            }
        }
        if joints.len() != 2 || !f.adj[joints[0]].contains(&joints[1]) {
            return false;
        }
    }
    !prefers_flat || (parts <= 1 && !extra.iter().any(|&a| t.g.atoms[a].is_aromatic))
}

/// 当てはめ 1 つについて、置換基の向きを決めて採点する。
fn fit(t: &Target, f: &Frame, atoms: &[usize]) -> Option<Fit> {
    let n = atoms.len();
    let mut cost = 0.0;
    let outside: Vec<Vec<usize>> = atoms
        .iter()
        .map(|&a| {
            t.g.adjacency[a]
                .iter()
                .copied()
                .filter(|b| !atoms.contains(b))
                .collect()
        })
        .collect();
    // swapped[v]: 2 つの置換位置を逆に使う。locked: 立体の指定で決まった
    let mut swapped = vec![false; n];
    let mut locked = vec![false; n];
    for v in 0..n {
        let (out, slots) = (&outside[v], &f.slots[v]);
        if out.len() > slots.len() {
            return None;
        }
        if out.len() < slots.len() || out.is_empty() {
            continue; // sp2 や孤立電子対: 立体は図に出ない
        }
        let rs = |swap: bool| {
            let mut nbrs: Vec<(usize, Vec3)> = f.adj[v]
                .iter()
                .map(|&x| (t.rank(atoms[x]), f.xyz[x] - f.xyz[v]))
                .collect();
            for (k, &b) in out.iter().enumerate() {
                let slot = if swap { slots.len() - 1 - k } else { k };
                nbrs.push((t.rank(b), slots[slot].1));
            }
            rs_from_3d(Vec3::ZERO, nbrs, false)
        };
        if let Some(want) = t.g.atoms[atoms[v]].chiral_tag {
            if rs(false) == Some(want) {
                locked[v] = true;
            } else if slots.len() == 2 && rs(true) == Some(want) {
                swapped[v] = true;
                locked[v] = true;
            } else {
                cost += 100.0;
            }
        } else if slots.len() == 2 {
            // 指定が無ければ、描く置換基を場所の良い方へ
            let c = |swap: bool| -> f64 {
                out.iter()
                    .enumerate()
                    .filter(|(_, b)| t.is_visible(**b))
                    .map(|(k, _)| {
                        let s = if swap { 1 - k } else { k };
                        f.stub_cost(v, slots[s].0) + 0.01 * s as f64
                    })
                    .sum()
            };
            swapped[v] = c(true) < c(false) - 1e-9;
        }
    }
    // 縮環の 2 本は同じ側 (両方エキソか両方エンド) に出す
    for v in 0..n {
        for &w in f.adj[v].iter().filter(|&&w| w > v) {
            let (Some(k), Some(l)) = (t.ring_child(&outside[v]), t.ring_child(&outside[w])) else {
                continue;
            };
            if outside[v].len() < 2 || outside[w].len() < 2 {
                continue;
            }
            let (sv, sw) = ((k == 1) != swapped[v], (l == 1) != swapped[w]);
            if sv != sw {
                if !locked[w] {
                    swapped[w] = !swapped[w];
                } else if !locked[v] || cost >= 100.0 {
                    // 3D では作れない立体の指定 (データの誤り) なら、読みは
                    // くさびに任せ、2 つの H が重ならない置き方を採る
                    swapped[v] = !swapped[v];
                }
            }
        }
    }
    // 描く置換基
    let mut slots: Vec<(usize, usize, f64)> = Vec::new();
    let mut ends: Vec<Point2> = Vec::new();
    for v in 0..n {
        let (out, sl) = (&outside[v], &f.slots[v]);
        for (k, &b) in out.iter().enumerate() {
            let angle = if out.len() < sl.len() {
                outward(&f.xy, &f.adj, v)
            } else if swapped[v] {
                sl[sl.len() - 1 - k].0
            } else {
                sl[k].0
            };
            slots.push((atoms[v], b, angle));
            if !t.is_visible(b) {
                continue; // くさびのために H を描くときの位置だけ決めておく
            }
            cost += f.stub_cost(v, angle);
            let end = f.xy[v] + Point2::from_angle(angle);
            for e in &ends {
                cost += (0.7 - e.distance(end)).max(0.0) * 3.0;
            }
            ends.push(end);
        }
        // ヘテロ原子は右 (と下)、環内の二重結合は左 (GR-3.4.2, GR-3.5.1)
        if t.g.atoms[atoms[v]].symbol != "C" {
            cost += -0.15 * f.xy[v].x + 0.03 * f.xy[v].y;
        }
        for &w in f.adj[v].iter().filter(|&&w| w > v) {
            if t.is_double(atoms[v], atoms[w]) {
                cost += 0.1 * (f.xy[v].x + f.xy[w].x);
            }
        }
    }
    Some(Fit { cost, slots })
}

impl<'a> Target<'a> {
    /// `ranks` は R/S を計算するときに埋める。
    pub(super) fn new(g: &'a MoleculeGraph, sys: &RingSystem, vadj: &'a [Vec<usize>]) -> Self {
        let mut in_sys = vec![false; g.atoms.len()];
        for &a in &sys.atoms {
            in_sys[a] = true;
        }
        Target {
            g,
            vadj,
            ranks: Vec::new(),
            in_sys,
        }
    }

    fn rank(&self, a: usize) -> usize {
        self.ranks.get(a).copied().unwrap_or(0)
    }

    pub(super) fn is_visible(&self, a: usize) -> bool {
        self.g.adjacency[a]
            .iter()
            .any(|&b| self.vadj[b].contains(&a))
    }

    /// 環外の隣接のうち、同じ環系に属するものの番号。
    fn ring_child(&self, out: &[usize]) -> Option<usize> {
        out.iter().position(|&b| self.in_sys[b])
    }

    fn is_double(&self, a: usize, b: usize) -> bool {
        self.g
            .bonds
            .iter()
            .zip(&self.g.kekule_bond_orders)
            .any(|(x, &order)| {
                order == 2.0
                    && ((x.begin_idx, x.end_idx) == (a, b) || (x.begin_idx, x.end_idx) == (b, a))
            })
    }
}

impl Frame {
    /// 頂点 v から angle の向きに 1 結合出したときの、かごとの重なり具合。
    fn stub_cost(&self, v: usize, angle: f64) -> f64 {
        let (p, end) = (self.xy[v], self.xy[v] + Point2::from_angle(angle));
        let mut s = -0.1 * angle.cos();
        for (x, &q) in self.xy.iter().enumerate() {
            if x != v {
                s += (0.6 - end.distance(q)).max(0.0) * 5.0;
            }
            for &y in self.adj[x].iter().filter(|&&y| y > x) {
                if x != v && y != v && ring_opt::crosses(p, end, q, self.xy[y]) {
                    s += 1.0;
                }
            }
        }
        s
    }
}

/// かごを固定し、残りの縮環を貼って仕上げる。
pub(super) fn finish(
    t: &Target,
    sys: &RingSystem,
    f: &Frame,
    atoms: &[usize],
    slots: Vec<(usize, usize, f64)>,
    min_gap: f64,
) -> Option<Cage> {
    let fixed: Vec<(usize, Point2)> = atoms.iter().copied().zip(f.xy.iter().copied()).collect();
    let pos = ring_opt::grow_from(t.g, sys, t.vadj, &fixed, &slots)?;
    // 後から貼った環が、かごや互いに重なるなら使わない
    for (i, &(a, p)) in pos.iter().enumerate() {
        for &(b, q) in &pos[i + 1..] {
            let known = atoms.contains(&a) && atoms.contains(&b);
            if !known && p.distance(q) < min_gap {
                return None;
            }
        }
    }
    let depth = atoms
        .iter()
        .copied()
        .zip(f.xyz.iter().map(|p| p.z))
        .collect();
    Some(Cage {
        pos,
        slots,
        depth,
        closed: false,
    })
}

// ---------------------------------------------------------------------------
// 多面体 (フラーレン、ドデカヘドランなど)
// ---------------------------------------------------------------------------

/// 環系から枝と付加環を落とした残りが、3 本ずつの結合で閉じた多面体なら、
/// その原子。
fn polyhedron_core(t: &Target, sys: &RingSystem) -> Option<Vec<usize>> {
    if sys.atoms.len() < 20 {
        return None;
    }
    let mut core = sys.atoms.clone();
    loop {
        let keep: Vec<usize> = core
            .iter()
            .copied()
            .filter(|&a| t.g.adjacency[a].iter().filter(|b| core.contains(b)).count() >= 3)
            .collect();
        if keep.len() == core.len() {
            break;
        }
        core = keep;
    }
    let n = core.len();
    let cubic = core
        .iter()
        .all(|&a| t.g.adjacency[a].iter().filter(|b| core.contains(b)).count() == 3);
    // 固有分解の手間を抑えるため上限を置く
    if !(20..=160).contains(&n) || !cubic {
        return None;
    }
    let faces = core_rings(t, sys, &core);
    // 多面体の面は n/2 + 2 枚。最小環の集合はそのうち 1 枚を欠くことがある
    ((n / 2 + 1..=n / 2 + 2).contains(&faces.len())
        && faces.iter().all(|r| (4..=7).contains(&r.len())))
    .then_some(core)
}

/// かごの原子だけからなる環 (かごの中の番号)。
fn core_rings(t: &Target, sys: &RingSystem, core: &[usize]) -> Vec<Vec<usize>> {
    sys.rings
        .iter()
        .filter_map(|&r| {
            t.g.ring_atom_sets[r]
                .iter()
                .map(|a| core.iter().position(|c| c == a))
                .collect()
        })
        .collect()
}

/// 多面体の 3D 骨格。隣接行列の固有ベクトルを初期座標にし、結合長と
/// 1,3 距離が揃うまで緩める。
///
/// 1,3 距離だけでは面が平らにならず、C70 の赤道のような六員環の帯が内側へ
/// くぼむ。外向きの圧力を加えて、全体を滑らかな凸の形にする。
fn embed(adj: &[Vec<usize>]) -> Option<Vec<Vec3>> {
    const PRESSURE: f64 = 0.2;
    let n = adj.len();
    let mut m = vec![0.0; n * n];
    for (i, nbrs) in adj.iter().enumerate() {
        for &j in nbrs {
            m[i * n + j] = 1.0;
        }
    }
    let (w, v) = jacobi_eigen(&m, n);
    let c = |k: usize, i: usize| v[k][i] / (w[0] - w[k]).max(1e-6).sqrt();
    let mut x: Vec<Vec3> = (0..n)
        .map(|i| Vec3::new(c(1, i), c(2, i), c(3, i)))
        .collect();
    let mut springs: Vec<(usize, usize, f64, f64)> = Vec::new();
    for (j, nbrs) in adj.iter().enumerate() {
        for (k, &a) in nbrs.iter().enumerate() {
            if a > j {
                springs.push((j, a, 1.0, 1.0));
            }
            for &b in &nbrs[k + 1..] {
                springs.push((a, b, 1.7, 0.3));
            }
        }
    }
    let bonds = springs.iter().filter(|s| s.3 == 1.0);
    let mean = bonds.clone().map(|s| x[s.0].distance(x[s.1])).sum::<f64>() / bonds.count() as f64;
    if mean < 1e-6 {
        return None;
    }
    for p in x.iter_mut() {
        *p = *p / mean;
    }
    for _ in 0..1500 {
        let mut f: Vec<Vec3> = x
            .iter()
            .map(|p| p.normalized().unwrap_or(Vec3::ZERO) * PRESSURE)
            .collect();
        for &(i, j, d0, k) in &springs {
            let d = x[j] - x[i];
            let r = d.norm().max(1e-9);
            let g = d * (k * (r - d0) / r);
            f[i] = f[i] + g;
            f[j] = f[j] - g;
        }
        for (p, g) in x.iter_mut().zip(&f) {
            *p = *p + *g * 0.15;
        }
    }
    let center = x.iter().fold(Vec3::ZERO, |s, &p| s + p) / n as f64;
    // 圧力で伸びたぶんを戻し、平均の結合長を 1 にする
    let bonds = springs.iter().filter(|s| s.3 == 1.0);
    let mean = bonds.clone().map(|s| x[s.0].distance(x[s.1])).sum::<f64>() / bonds.count() as f64;
    for p in x.iter_mut() {
        *p = (*p - center) / mean;
    }
    // 固有値の縮退などで潰れた骨格は使わない
    let ok = springs
        .iter()
        .filter(|s| s.3 == 1.0)
        .all(|s| (x[s.0].distance(x[s.1]) - 1.0).abs() < 0.2);
    ok.then_some(x)
}

/// 多面体を見やすい向きから投影する。
///
/// 向きは「どれかの面を正面に見る」ものから選ぶ。手前と奥の原子が重ならない
/// ことと、置換基の付いた原子が輪郭 (できれば右上) に来ることを優先する。
fn project_polyhedron(t: &Target, sys: &RingSystem, core: &[usize]) -> Option<Cage> {
    /// 輪郭近くの結合が縮んで詰まるぶん、全体を大きめに描く
    const SCALE: f64 = 1.25;
    let n = core.len();
    let adj: Vec<Vec<usize>> = core
        .iter()
        .map(|&a| {
            t.g.adjacency[a]
                .iter()
                .filter_map(|b| core.iter().position(|c| c == b))
                .collect()
        })
        .collect();
    let xyz = embed(&adj)?;
    let radius = xyz.iter().map(|p| p.norm()).sum::<f64>() / n as f64;
    let outside: Vec<(usize, usize)> = (0..n)
        .flat_map(|v| {
            t.g.adjacency[core[v]]
                .iter()
                .copied()
                .filter(|b| !core.contains(b) && t.is_visible(*b))
                .map(move |b| (v, b))
        })
        .collect();

    let mut faces = core_rings(t, sys, core);
    faces.extend(ring_opt::open_boundary(n, &faces));
    let mut best: Option<(f64, Vec<Vec3>)> = None;
    for face in &faces {
        let z = face.iter().fold(Vec3::ZERO, |s, &a| s + xyz[a]);
        let Some(z) = z.normalized() else { continue };
        // 面の頂点の 1 つを上にした画面座標
        let y = xyz[face[0]] - z * z.dot(xyz[face[0]]);
        let Some(y) = y.normalized() else { continue };
        let x = y.cross(z);
        let flat: Vec<Vec3> = xyz
            .iter()
            .map(|&p| Vec3::new(x.dot(p), y.dot(p), z.dot(p)))
            .collect();
        let mut gap = f64::MAX;
        for i in 0..n {
            for j in i + 1..n {
                let (dx, dy) = (flat[i].x - flat[j].x, flat[i].y - flat[j].y);
                gap = gap.min(dx.hypot(dy));
            }
        }
        for turn in in_plane_turns(&flat, face.len()) {
            let (s, c) = turn.sin_cos();
            let p: Vec<Vec3> = flat
                .iter()
                .map(|p| Vec3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z))
                .collect();
            let mut cost = -4.0 * gap + (0.15 - gap).max(0.0) * 100.0;
            for &(v, _) in &outside {
                let rho = p[v].x.hypot(p[v].y) / radius;
                cost += (1.0 - rho) * 3.0 - 0.2 * p[v].x / radius - 0.1 * p[v].y / radius;
                cost += if p[v].z < 0.0 { 0.1 } else { 0.0 };
            }
            if best.as_ref().is_none_or(|(b, _)| cost < b - 1e-6) {
                best = Some((cost, p));
            }
        }
    }
    let (_, p) = best?;
    let slots = outside
        .iter()
        .map(|&(v, b)| {
            let r = Point2::new(p[v].x, p[v].y);
            let radial = if r.norm() < 0.05 * radius {
                PI / 6.0
            } else {
                r.angle()
            };
            // 同じ炭素の 2 本目以降や、30° の倍数に近い向きは揃える
            let near = snap_angle_30(radial);
            let angle = if angle_diff(near, radial) < 8f64.to_radians() {
                near
            } else {
                radial
            };
            (core[v], b, angle)
        })
        .collect();
    let frame = Frame {
        xy: p.iter().map(|q| Point2::new(q.x, q.y) * SCALE).collect(),
        xyz: p,
        adj,
        slots: Vec::new(),
    };
    // 奥の原子と近くなることは避けられないので、重なりだけ見る
    let cage = finish(t, sys, &frame, core, slots, 0.1)?;
    Some(Cage {
        closed: true,
        ..cage
    })
}

/// 画面内の回し方。球に近ければ正面の面の対称性に合わせ、細長ければ長軸を
/// 水平にする。
fn in_plane_turns(p: &[Vec3], face_size: usize) -> Vec<f64> {
    let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
    for q in p {
        xx += q.x * q.x;
        yy += q.y * q.y;
        xy += q.x * q.y;
    }
    let spread = ((xx - yy).powi(2) + 4.0 * xy * xy).sqrt() / (xx + yy);
    if spread > 0.05 {
        let axis = 0.5 * (2.0 * xy).atan2(xx - yy);
        return vec![-axis, PI - axis];
    }
    (0..2 * face_size)
        .map(|k| k as f64 * PI / face_size as f64)
        .collect()
}
