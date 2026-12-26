//! 分子全体の組み立て (D4-D6: 環系 + 鎖の統合)。
//!
//! 最大の環系をアンカーとして置き、BFS で鎖原子・次の環系 (結合接続 /
//! スピロ接続) を配置していく。環置換基の方向は既存結合の外角二等分
//! (GR-4.2)。E/Z は非環二重結合について部分木鏡映で強制する。

use std::collections::{HashMap, VecDeque};

use crate::conformer::params::{perceive_hybridization, Hybridization};
use crate::graph::MoleculeGraph;

use super::chain_layout::{enforce_ez, hidden_h_counts, layout_acyclic};
use super::collide::{resolve_collisions, resolve_text_overlaps};
use super::label::text_width;
use super::orient::orient_fragment;
use super::point2::{snap_angle_30, Point2};
use super::ring_layout::{layout_ring_system, ring_systems, RingLayout};
use super::substituent::Context;
use super::DepictError;

/// 原子ごとの奥行き (投影図で描いたかごの原子だけ Some)。
type Depths = Vec<Option<f64>>;

/// (原子, 隣接) → 描く角度。
pub(crate) type Directions = HashMap<(usize, usize), f64>;

/// 分子全体の配置。
pub(crate) struct Layout {
    pub pos: Vec<Point2>,
    pub depth: Depths,
    /// 投影図の環系で、環外の隣接 (隠した H を含む) を描く角度
    pub directions: Directions,
}

/// 分子全体のレイアウト (D7: 複数フラグメントは横並び配置)。
pub(crate) fn layout_molecule(
    g: &MoleculeGraph,
    hidden: &[bool],
    vadj: &[Vec<usize>],
    params: &super::LayoutParams,
    project: bool,
) -> Result<Layout, DepictError> {
    let n = g.atoms.len();
    let mut pos = vec![Point2::ZERO; n];
    let mut depth = vec![None; n];
    let mut directions = Directions::new();

    // 可視原子の連結成分 (フラグメント) を列挙 (最小原子番号順)
    let mut frag_id = vec![usize::MAX; n];
    let mut n_frags = 0;
    for start in 0..n {
        if hidden[start] || frag_id[start] != usize::MAX {
            continue;
        }
        let mut stack = vec![start];
        frag_id[start] = n_frags;
        while let Some(v) = stack.pop() {
            for &nb in &vadj[v] {
                if frag_id[nb] == usize::MAX {
                    frag_id[nb] = n_frags;
                    stack.push(nb);
                }
            }
        }
        n_frags += 1;
    }

    let mut boxes: Vec<FragmentBox> = Vec::new();
    for f in 0..n_frags {
        let frag: Vec<usize> = (0..n).filter(|&i| frag_id[i] == f).collect();
        // フラグメント外を隠した仮想グラフでレイアウト
        let hidden_f: Vec<bool> = (0..n).map(|i| hidden[i] || frag_id[i] != f).collect();
        let vadj_f = crate::depict::chain_layout::visible_adjacency(g, &hidden_f);
        let Fragment {
            pos: mut fpos,
            depth: fdepth,
            upright,
            slots,
        } = layout_fragment(g, &hidden_f, &vadj_f, project)?;
        // 途中で回されない環系の分だけ、あとから使える
        directions.extend(slots.into_iter().filter(|((a, _), _)| upright[*a]));
        enforce_ez(g, &mut fpos, &hidden_f, &vadj_f, &upright);
        resolve_collisions(g, &mut fpos, &hidden_f, &vadj_f, &frag, &upright, params);
        if !upright.contains(&true) {
            orient_fragment(g, &mut fpos, &frag, &vadj_f);
        }
        resolve_text_overlaps(g, &mut fpos, &hidden_f, &vadj_f, &frag, &upright, params);
        for &a in &frag {
            pos[a] = fpos[a];
            depth[a] = fdepth[a];
        }
        boxes.push(FragmentBox::new(g, &pos, frag, hidden, &vadj_f));
    }
    arrange_fragments(&mut pos, boxes);
    Ok(Layout {
        pos,
        depth,
        directions,
    })
}

/// 1 フラグメントの大きさ (文字の幅を含む) と電荷。
pub(crate) struct FragmentBox {
    pub atoms: Vec<usize>,
    pub min: Point2,
    pub max: Point2,
    charge: i32,
}

impl FragmentBox {
    pub fn new(
        g: &MoleculeGraph,
        pos: &[Point2],
        atoms: Vec<usize>,
        hidden: &[bool],
        vadj: &[Vec<usize>],
    ) -> FragmentBox {
        let h_counts = hidden_h_counts(g, hidden);
        let mut min = Point2::new(f64::MAX, f64::MAX);
        let mut max = Point2::new(f64::MIN, f64::MIN);
        for &a in &atoms {
            let atom = &g.atoms[a];
            // 文字は結合と反対の側へ伸びる
            let (mut left, mut right) = (0.0, 0.0);
            if atom.symbol != "C" || atom.formal_charge != 0 || atoms.len() <= 2 {
                // 元素記号より長いのは CXSMILES のラベル
                let mut w = match atom.symbol.chars().count() {
                    n @ ..=2 => 0.35 * n as f64,
                    _ => 0.7 * text_width(&atom.symbol),
                };
                w += 0.5 * f64::from(h_counts[a].min(1)) + 0.25 * f64::from(h_counts[a].min(2) / 2);
                w += 0.3 * f64::from(atom.formal_charge.unsigned_abs().min(2));
                let dx: f64 = vadj[a].iter().map(|&b| pos[b].x - pos[a].x).sum();
                (left, right) = if dx > 1e-6 { (w, 0.35) } else { (0.35, w) };
            }
            let p = pos[a];
            min = Point2::new(min.x.min(p.x - left), min.y.min(p.y - 0.35));
            max = Point2::new(max.x.max(p.x + right), max.y.max(p.y + 0.35));
        }
        let charge = atoms
            .iter()
            .map(|&a| i32::from(g.atoms[a].formal_charge))
            .sum();
        FragmentBox {
            atoms,
            min,
            max,
            charge,
        }
    }

    fn height(&self) -> f64 {
        self.max.y - self.min.y
    }
}

/// フラグメントを横に並べる (GR-7.2)。大きいものが左、同じくらいなら陽イオンが
/// 左。大きいものに比べて小さいものが 2 つ以上あれば、縦に積む。
pub(crate) fn arrange_fragments(pos: &mut [Point2], mut boxes: Vec<FragmentBox>) {
    const GAP: f64 = 0.8;
    let largest = boxes.iter().map(|b| b.atoms.len()).max().unwrap_or(0);
    let similar = |b: &FragmentBox| 2 * b.atoms.len() >= largest;
    boxes.sort_by_key(|b| {
        if similar(b) {
            (0, -b.charge.signum(), 0)
        } else {
            (1, 0, usize::MAX - b.atoms.len())
        }
    });
    let tallest = boxes
        .iter()
        .filter(|b| similar(b))
        .map(FragmentBox::height)
        .fold(0.0, f64::max);
    let mut x = 0.0;
    let mut k = 0;
    while k < boxes.len() {
        // 小さいものは、大きいものの高さに収まる分だけ同じ列に積む
        let mut end = k + 1;
        let mut height = boxes[k].height();
        while !similar(&boxes[k]) && end < boxes.len() {
            let h = height + 0.5 * GAP + boxes[end].height();
            if h > tallest {
                break;
            }
            height = h;
            end += 1;
        }
        let column = &boxes[k..end];
        let width = column.iter().map(|b| b.max.x - b.min.x).fold(0.0, f64::max);
        let mut top = 0.5 * height;
        for b in column {
            let shift = Point2::new(x - b.min.x, top - b.max.y);
            for &a in &b.atoms {
                pos[a] = pos[a] + shift;
            }
            top -= b.height() + 0.5 * GAP;
        }
        x += width + GAP;
        k = end;
    }
}

/// 1 フラグメントの配置。
struct Fragment {
    pos: Vec<Point2>,
    depth: Depths,
    /// 向きを変えてはいけない原子 (起点に置いた投影図の環系)
    upright: Vec<bool>,
    slots: Directions,
}

/// 単一フラグメントのレイアウト (環の有無で分岐)。
fn layout_fragment(
    g: &MoleculeGraph,
    hidden: &[bool],
    vadj: &[Vec<usize>],
    project: bool,
) -> Result<Fragment, DepictError> {
    let has_ring_atom = (0..g.atoms.len()).any(|i| !hidden[i] && g.atoms[i].in_ring);
    if !has_ring_atom {
        let n = g.atoms.len();
        Ok(Fragment {
            pos: layout_acyclic(g, hidden, vadj)?,
            depth: vec![None; n],
            upright: vec![false; n],
            slots: Directions::new(),
        })
    } else {
        layout_with_rings(g, hidden, vadj, project)
    }
}

fn layout_with_rings(
    g: &MoleculeGraph,
    hidden: &[bool],
    vadj: &[Vec<usize>],
    project: bool,
) -> Result<Fragment, DepictError> {
    let n = g.atoms.len();
    // アクティブ (可視) な原子を含む環系のみ対象 (フラグメントマスク対応)
    let mut systems = ring_systems(g);
    systems.retain(|s| s.atoms.iter().all(|&a| !hidden[a]));
    let layouts: Vec<RingLayout> = systems
        .iter()
        .map(|s| layout_ring_system(g, s, vadj, project))
        .collect::<Result<_, _>>()?;

    let linear: Vec<bool> = perceive_hybridization(g)
        .into_iter()
        .map(|h| h == Hybridization::Sp)
        .collect();
    let ctx = Context {
        g,
        vadj,
        linear: &linear,
    };
    let mut pos = vec![Point2::ZERO; n];
    let mut placed = vec![false; n];
    let mut sys_placed = vec![false; systems.len()];

    // (環原子, 隣接) → 置換基を出す角度。投影図の環系を置いたときに入る
    let mut slots = Directions::new();
    let mut depth = vec![None; n];
    let mut upright = vec![false; n];

    // アンカー: 投影図の環系 (向きが決まっているため)、次に原子数最大の系
    // (タイは最小の環インデックス)
    let anchor = (0..systems.len())
        .max_by_key(|&i| {
            (
                layouts[i].is_perspective(),
                systems[i].atoms.len(),
                usize::MAX - i,
            )
        })
        .ok_or_else(|| DepictError::LayoutFailed("no ring systems".into()))?;
    for &(a, p) in &layouts[anchor].pos {
        pos[a] = p;
        placed[a] = true;
        upright[a] = layouts[anchor].is_perspective();
    }
    sys_placed[anchor] = true;
    add_slots(&layouts[anchor], 0.0, &mut slots);
    for l in &layouts {
        for &(a, z) in &l.depth {
            depth[a] = Some(z);
        }
    }

    let mut queue: VecDeque<usize> = systems[anchor].atoms.iter().copied().collect();
    while let Some(v) = queue.pop_front() {
        // 1. v をスピロ原子として共有する未配置の系
        for (si, sys) in systems.iter().enumerate() {
            if !sys_placed[si] && sys.atoms.contains(&v) {
                let rot = attach_spiro(&layouts[si].pos, v, &mut pos, &mut placed, vadj, &slots);
                add_slots(&layouts[si], rot, &mut slots);
                sys_placed[si] = true;
                for &a in &sys.atoms {
                    queue.push_back(a);
                }
            }
        }
        // 2. 未配置の可視隣接
        let unplaced: Vec<usize> = vadj[v].iter().copied().filter(|&c| !placed[c]).collect();
        if unplaced.is_empty() {
            continue;
        }
        let mut angles = ctx.angles(v, &unplaced, &placed, &pos);
        for (c, ang) in unplaced.iter().zip(angles.iter_mut()) {
            if let Some(&a) = slots.get(&(v, *c)) {
                *ang = a;
            }
        }
        for (&c, &ang) in unplaced.iter().zip(angles.iter()) {
            if placed[c] {
                continue; // 環系接続で同時に置かれた場合
            }
            // c が未配置の環系に属するなら系ごと接続
            if let Some(si) =
                (0..systems.len()).find(|&si| !sys_placed[si] && systems[si].atoms.contains(&c))
            {
                let rot = attach_by_bond(&layouts[si], c, v, ang, &mut pos, &mut placed);
                add_slots(&layouts[si], rot, &mut slots);
                sys_placed[si] = true;
                for &a in &systems[si].atoms {
                    queue.push_back(a);
                }
            } else {
                pos[c] = pos[v] + Point2::from_angle(ang);
                placed[c] = true;
                queue.push_back(c);
            }
        }
        // v 自身を再度キューに (環系接続で新たな隣接が生じた場合に備える)
    }

    let visible: Vec<usize> = (0..n).filter(|&i| !hidden[i]).collect();
    if visible.iter().any(|&i| !placed[i]) {
        return Err(DepictError::LayoutFailed(
            "ring layout: unreached visible atoms".into(),
        ));
    }
    Ok(Fragment {
        pos,
        depth,
        upright,
        slots,
    })
}

/// 環系を rot だけ回して置いたときの、置換基の向きを登録する。
fn add_slots(l: &RingLayout, rot: f64, slots: &mut Directions) {
    for &(a, b, ang) in &l.slots {
        slots.insert((a, b), ang + rot);
    }
}

/// 環系 S を結合 (parent → entry) で接続する。entry は S の原子。
/// S の重心が結合方向の先に来るように回転する。投影図なら、entry が parent へ
/// 出す向きを結合に合わせる。回した角度を返す。
fn attach_by_bond(
    system: &RingLayout,
    entry: usize,
    parent: usize,
    angle: f64,
    pos: &mut [Point2],
    placed: &mut [bool],
) -> f64 {
    let layout = &system.pos;
    let parent_pos = pos[parent];
    let p_entry = layout
        .iter()
        .find(|(a, _)| *a == entry)
        .map(|(_, p)| *p)
        .expect("entry atom in ring system layout");
    let centroid = layout.iter().fold(Point2::ZERO, |s, &(_, p)| s + p) / layout.len() as f64;
    let target = parent_pos + Point2::from_angle(angle);
    let slot = system.slots.iter().find(|s| (s.0, s.1) == (entry, parent));
    let rot = match slot {
        Some(s) => angle + std::f64::consts::PI - s.2,
        None => angle - (centroid - p_entry).angle(),
    };
    for &(a, p) in layout {
        if !placed[a] {
            pos[a] = (p - p_entry).rotated(rot) + target;
            placed[a] = true;
        }
    }
    rot
}

/// 環系 S をスピロ原子 v で接続する。系の重心が v の既存結合の
/// 反対側に来るように回転する。v が投影図の原子なら、その置換位置の向きに
/// 合わせる。回した角度を返す。
fn attach_spiro(
    layout: &[(usize, Point2)],
    v: usize,
    pos: &mut [Point2],
    placed: &mut [bool],
    vadj: &[Vec<usize>],
    slots: &Directions,
) -> f64 {
    let p_v = layout
        .iter()
        .find(|(a, _)| *a == v)
        .map(|(_, p)| *p)
        .expect("spiro atom in ring system layout");
    let centroid = layout.iter().fold(Point2::ZERO, |s, &(_, p)| s + p) / layout.len() as f64;
    // 既存結合方向の平均の反対 = 空いている方向
    let placed_dirs: Vec<Point2> = vadj[v]
        .iter()
        .copied()
        .filter(|&c| placed[c] && c != v)
        .map(|c| {
            (pos[c] - pos[v])
                .normalized()
                .unwrap_or(Point2::new(1.0, 0.0))
        })
        .collect();
    let open = vadj[v]
        .iter()
        .filter(|&&c| !placed[c])
        .filter_map(|&c| slots.get(&(v, c)))
        .fold(Point2::ZERO, |s, &a| s + Point2::from_angle(a));
    let free_dir = if open.norm() > 1e-6 {
        open.angle()
    } else if placed_dirs.is_empty() {
        0.0
    } else {
        let sum = placed_dirs.iter().fold(Point2::ZERO, |s, &d| s + d);
        match sum.normalized() {
            Some(u) => snap_angle_30((-u).angle()),
            None => snap_angle_30((placed_dirs[0].perp()).angle()),
        }
    };
    let rot = free_dir - (centroid - p_v).angle();
    for &(a, p) in layout {
        if !placed[a] {
            pos[a] = (p - p_v).rotated(rot) + pos[v];
            placed[a] = true;
        }
    }
    rot
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depict::chain_layout::{hidden_h_flags, visible_adjacency};
    use crate::graph::build_molecule_graph;

    fn layout(smiles: &str) -> (MoleculeGraph, Vec<Point2>, Vec<bool>) {
        let g = build_molecule_graph(smiles).unwrap();
        let hidden = hidden_h_flags(&g);
        let vadj = visible_adjacency(&g, &hidden);
        let pos = layout_molecule(
            &g,
            &hidden,
            &vadj,
            &crate::depict::LayoutParams::default(),
            true,
        )
        .unwrap()
        .pos;
        (g, pos, hidden)
    }

    fn assert_no_overlap(g: &MoleculeGraph, pos: &[Point2], hidden: &[bool], min_d: f64) {
        let vis: Vec<usize> = (0..g.atoms.len()).filter(|&i| !hidden[i]).collect();
        for (k, &i) in vis.iter().enumerate() {
            for &j in &vis[k + 1..] {
                let d = pos[i].distance(pos[j]);
                assert!(d > min_d, "atoms {i},{j} too close: {d}");
            }
        }
    }

    /// 非環結合は長さ 1.0 (環内結合は ring_layout 側で担保)。
    fn assert_chain_bonds_unit(g: &MoleculeGraph, pos: &[Point2], hidden: &[bool]) {
        for (bi, b) in g.bonds.iter().enumerate() {
            if hidden[b.begin_idx] || hidden[b.end_idx] {
                continue;
            }
            let in_ring = g.ring_atom_sets.iter().any(|ring| {
                let n = ring.len();
                (0..n).any(|k| {
                    let (x, y) = (ring[k], ring[(k + 1) % n]);
                    (x == b.begin_idx && y == b.end_idx) || (x == b.end_idx && y == b.begin_idx)
                })
            });
            if in_ring {
                continue;
            }
            let d = pos[b.begin_idx].distance(pos[b.end_idx]);
            assert!((d - 1.0).abs() < 1e-6, "chain bond {bi} length {d}");
        }
    }

    #[test]
    fn toluene() {
        let (g, pos, hidden) = layout("Cc1ccccc1");
        assert_chain_bonds_unit(&g, &pos, &hidden);
        assert_no_overlap(&g, &pos, &hidden, 0.9);
        // メチル基は環外角二等分方向: 環重心から見て置換原子の延長上
        let ring_centroid = (1..7).fold(Point2::ZERO, |s, i| s + pos[i]) / 6.0;
        let ipso = pos[1];
        let methyl = pos[0];
        let out = (ipso - ring_centroid).normalized().unwrap();
        let sub = (methyl - ipso).normalized().unwrap();
        assert!(out.dot(sub) > 0.99, "substituent not on exterior bisector");
    }

    #[test]
    fn cyclohexanone_exocyclic_double() {
        let (g, pos, hidden) = layout("O=C1CCCCC1");
        assert_chain_bonds_unit(&g, &pos, &hidden);
        assert_no_overlap(&g, &pos, &hidden, 0.9);
    }

    #[test]
    fn biphenyl_two_systems() {
        let (g, pos, hidden) = layout("c1ccc(-c2ccccc2)cc1");
        assert_chain_bonds_unit(&g, &pos, &hidden);
        assert_no_overlap(&g, &pos, &hidden, 0.8);
    }

    #[test]
    fn spiro_decane() {
        let (g, pos, hidden) = layout("C1CCC2(CC1)CCCC2");
        assert_no_overlap(&g, &pos, &hidden, 0.5);
    }

    #[test]
    fn norbornane_no_overlap() {
        let (g, pos, hidden) = layout("C1CC2CCC1C2");
        assert_no_overlap(&g, &pos, &hidden, 0.3);
    }

    #[test]
    fn phenol_and_styrene() {
        let (g, pos, hidden) = layout("Oc1ccccc1");
        assert_chain_bonds_unit(&g, &pos, &hidden);
        assert_no_overlap(&g, &pos, &hidden, 0.9);
        let (g2, pos2, hidden2) = layout("C=Cc1ccccc1");
        assert_chain_bonds_unit(&g2, &pos2, &hidden2);
        assert_no_overlap(&g2, &pos2, &hidden2, 0.8);
    }

    #[test]
    fn salt_fragments_side_by_side() {
        let (g, pos, hidden) = layout("[Na+].[Cl-]");
        let vis: Vec<usize> = (0..g.atoms.len()).filter(|&i| !hidden[i]).collect();
        assert_eq!(vis.len(), 2);
        // 重ならず、横に並ぶ
        assert!(pos[vis[0]].distance(pos[vis[1]]) > 1.0);
        assert!((pos[vis[0]].y - pos[vis[1]].y).abs() < 1e-9);
    }

    #[test]
    fn orientation_maximizes_horizontal_band() {
        // 直鎖ヘキサン: 全結合が水平 ±30° 帯に入る
        let (g, pos, hidden) = layout("CCCCCC");
        for b in &g.bonds {
            if hidden[b.begin_idx] || hidden[b.end_idx] {
                continue;
            }
            let d = pos[b.end_idx] - pos[b.begin_idx];
            assert!(
                (d.y / d.norm()).abs() <= 0.5 + 1e-9,
                "bond outside horizontal band"
            );
        }
    }

    #[test]
    fn deterministic_two_runs() {
        let (_, p1, _) = layout("CC(=O)Oc1ccccc1C(=O)O.[Na+]");
        let (_, p2, _) = layout("CC(=O)Oc1ccccc1C(=O)O.[Na+]");
        for (a, b) in p1.iter().zip(p2.iter()) {
            assert_eq!(a.x, b.x);
            assert_eq!(a.y, b.y);
        }
    }

    #[test]
    fn ring_ez_not_broken() {
        // 環と E/Z 鎖の混在: E 配置が保存される
        let (g, pos, hidden) = layout("c1ccccc1/C=C/C");
        let ranks = crate::stereo::cip_ranks(&g);
        for (bi, b) in g.bonds.iter().enumerate() {
            if let Some(want) = b.stereo {
                let got = crate::depict::chain_layout::derive_ez(&g, &pos, &hidden, &ranks, bi);
                assert_eq!(got, Some(want));
            }
        }
    }
}
