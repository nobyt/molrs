//! 芳香環を、交互の二重結合でなく環の中の円で描く ([`Style::aromatic_circles`])。
//!
//! 円の付いた環の結合は、すべて単線で描く。それでも元の構造が読み取れるよう、円にするのは
//! 次の条件を満たす環だけで、ほかの環はケクレ式のまま残す。
//!
//! - 環の結合がすべて芳香族 (アズレンは縮合結合が芳香族でないので対象外)
//! - その環だけで 6 個の π 電子を持つ。O–P–O でつながったビフェニルの七員環も規則の上では
//!   芳香族 (10 個) だが、円は描かない
//! - 環の原子の二重結合が、どれも円の付いた環の結合。環外に C=O のあるピリドンやキノンの
//!   環に円を付けると、炭素の結合が 1 本多く見える。フタロシアニンの 4 つのベンゼン環のうち
//!   1 つがケクレ式で残るのも同じ理由で、どう割り当てても二重結合が環の外へ出る
//! - 芳香族の大環に組み込まれていない。ポルフィリンの五員環は、1 つだけ円になることがある
//! - 平面図で、円の入る形をしている (投影図のかごや、つぶれた環は対象外)

use std::collections::BTreeSet;

use crate::graph::MoleculeGraph;

use super::label::AtomLabel;
use super::point2::Point2;
use super::{Coords2D, Style};

/// 円を付ける環の大きさの上限。これより大きい環の円は、芳香環の記号に見えない。
const MAX_RING: usize = 8;
/// 円の半径の下限 (結合の長さに対する比)。
const MIN_RADIUS: f64 = 0.25;

pub(crate) struct Circles {
    /// 中心と半径 (pt)
    pub circles: Vec<(Point2, f64)>,
    /// 線の本数 (`g.bonds` と同順)。円の付いた環の結合は 1.0
    pub orders: Vec<f64>,
}

/// 円で描く環を選ぶ。`at` と `labels` は pt 座標での原子の位置とラベル。`ends` は、位置の
/// 決まらない結合 (`m:`) の端で、環の中にあってもよい。
pub(crate) fn find(
    g: &MoleculeGraph,
    c: &Coords2D,
    at: &[Point2],
    labels: &[Option<AtomLabel>],
    ends: &BTreeSet<usize>,
    s: &Style,
    scale: f64,
) -> Circles {
    let mut in_large_ring = vec![false; g.bonds.len()];
    for r in g.ring_atom_sets.iter().filter(|r| r.len() > MAX_RING) {
        for b in aromatic_bonds(g, r).into_iter().flatten() {
            in_large_ring[b] = true;
        }
    }
    let solid: Vec<bool> = (0..g.atoms.len())
        .map(|i| !c.hidden[i] && !ends.contains(&i))
        .collect();
    let mut rings: Vec<Ring<'_>> = g
        .ring_atom_sets
        .iter()
        .filter(|r| r.len() <= MAX_RING)
        .filter(|r| !r.iter().all(|&i| c.depth[i].is_some()))
        .filter_map(|r| {
            let bonds = aromatic_bonds(g, r)?;
            if bonds.iter().any(|&b| in_large_ring[b]) || !has_sextet(g, r) {
                return None;
            }
            let (center, radius) = inner_circle(r, &solid, at, labels, s, scale)?;
            Some(Ring {
                atoms: r,
                bonds,
                center,
                radius,
            })
        })
        .collect();
    // 二重結合が円の外へ出る環を、無くなるまで除く
    let mut orders = g.kekule_bond_orders.clone();
    let covered = loop {
        let mut covered = vec![false; g.bonds.len()];
        for &b in rings.iter().flat_map(|r| &r.bonds) {
            covered[b] = true;
        }
        let mut outside = vec![false; g.atoms.len()];
        for (bi, b) in g.bonds.iter().enumerate() {
            if orders[bi] >= 2.0 && !covered[bi] {
                outside[b.begin_idx] = true;
                outside[b.end_idx] = true;
            }
        }
        let before = rings.len();
        rings.retain(|r| !r.atoms.iter().any(|&i| outside[i]));
        if rings.len() == before {
            break covered;
        }
    };
    for (o, _) in orders.iter_mut().zip(&covered).filter(|x| *x.1) {
        *o = 1.0;
    }
    Circles {
        circles: rings.iter().map(|r| (r.center, r.radius)).collect(),
        orders,
    }
}

struct Ring<'a> {
    atoms: &'a [usize],
    bonds: Vec<usize>,
    center: Point2,
    radius: f64,
}

/// 環の原子が出す π 電子が 6 個か。二重結合のある原子は 1 個、無い原子は孤立電子対の
/// 2 個で、正電荷の炭素とホウ素は 0 個。
fn has_sextet(g: &MoleculeGraph, ring: &[usize]) -> bool {
    let electrons = |i: usize| {
        let double = g.bonds.iter().zip(&g.kekule_bond_orders);
        let a = &g.atoms[i];
        if double
            .into_iter()
            .any(|(b, &o)| o >= 2.0 && (b.begin_idx == i || b.end_idx == i))
        {
            1
        } else if a.symbol == "B" || (a.symbol == "C" && a.formal_charge > 0) {
            0
        } else {
            2
        }
    };
    ring.iter().map(|&i| electrons(i)).sum::<i32>() == 6
}

/// 環の結合の番号。芳香族でない結合があれば None。
fn aromatic_bonds(g: &MoleculeGraph, ring: &[usize]) -> Option<Vec<usize>> {
    (0..ring.len())
        .map(|k| {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            g.bonds.iter().position(|x| {
                x.bond_order == 1.5
                    && ((x.begin_idx, x.end_idx) == (a, b) || (x.begin_idx, x.end_idx) == (b, a))
            })
        })
        .collect()
}

/// 環の辺・ラベルと間隔を空けて収まる円の、中心と半径。
fn inner_circle(
    ring: &[usize],
    solid: &[bool],
    at: &[Point2],
    labels: &[Option<AtomLabel>],
    s: &Style,
    scale: f64,
) -> Option<(Point2, f64)> {
    let n = ring.len();
    let center = ring.iter().fold(Point2::ZERO, |p, &i| p + at[i]) * (1.0 / n as f64);
    let (mut near, mut far) = (f64::MAX, f64::MIN);
    for k in 0..n {
        let (p, q) = (at[ring[k]], at[ring[(k + 1) % n]]);
        let d = (q - p).normalized()?.cross(center - p);
        (near, far) = (near.min(d), far.max(d));
    }
    // 辺の左右が混ざれば凸でない
    let edge = if near > 0.0 {
        near
    } else if far < 0.0 {
        -far
    } else {
        return None;
    };
    let mut radius = edge - 1.5 * s.bond_spacing_frac * scale;
    for &i in ring {
        for r in labels[i].iter().flat_map(|l| &l.rects) {
            let (min, max) = (at[i] + r.min, at[i] + r.max);
            let nearest = Point2::new(center.x.clamp(min.x, max.x), center.y.clamp(min.y, max.y));
            radius = radius.min(center.distance(nearest) - 0.5 * s.margin_width_pt);
        }
    }
    let clear = (0..at.len())
        .filter(|i| solid[*i] && !ring.contains(i))
        .all(|i| at[i].distance(center) > edge);
    (clear && radius >= MIN_RADIUS * scale).then_some((center, radius))
}

#[cfg(test)]
mod tests {
    use crate::depict::{depict_png, depict_svg, Style};

    fn svg(smiles: &str) -> String {
        depict_svg(smiles, &Style::acs_1996().with_aromatic_circles()).unwrap()
    }

    /// (円, 線) の数。
    fn counts(smiles: &str) -> (usize, usize) {
        let s = svg(smiles);
        (s.matches("<circle ").count(), s.matches("<line ").count())
    }

    #[test]
    fn aromatic_rings_get_circles_and_single_lines() {
        assert_eq!(counts("c1ccccc1"), (1, 6));
        assert_eq!(counts("C1=CC=CC=C1"), (1, 6)); // ケクレ式の入力でも同じ
        assert_eq!(counts("c1ccncc1"), (1, 6));
        assert_eq!(counts("c1cc[nH]c1"), (1, 5));
        assert_eq!(counts("c1ccc2ccccc2c1"), (2, 11));
        assert_eq!(counts("c1ccccc1-c1ccccc1"), (2, 13));
        assert_eq!(counts("c1ccccc1C=C"), (1, 9)); // 環外の C=C は 2 本のまま
        assert_eq!(
            counts("*C.C1=CC=CC=C1 |$R;;;;;;;$,m:1:2.3.4.5.6.7|"),
            (1, 7)
        );
        assert_eq!(counts("*c1c*ccc1 |$R1;;;X;;;$|"), (1, 7));
    }

    #[test]
    fn other_rings_stay_kekule() {
        assert_eq!(counts("C1=CCCCC1").0, 0);
        assert_eq!(counts("O=C1C=CC(=O)C=C1").0, 0);
        assert_eq!(counts("O=c1cccc[nH]1"), (0, 10)); // 環 6 本 + C=C 2 本 + C=O 2 本
        assert_eq!(counts("c1ccc2cccc2cc1"), (0, 16)); // アズレン
                                                       // O–P–O を含む七員環には付けない
        assert_eq!(counts("COP1Oc2ccccc2-c2ccccc2O1").0, 2);
        // キノロンはベンゼン環だけ円になる
        assert_eq!(counts("O=c1ccc2ccccc2[nH]1"), (1, 14));
        // ポルフィリンは 4 つの五員環をそろえる
        assert_eq!(
            counts("C1=CC2=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=CC1=N2)N5").0,
            0
        );
        // o-キノイド: 二重結合がベンゼン環から外へ出る
        assert_eq!(counts("O=c1cc2ccccc2c[nH]1").0, 0);
    }

    #[test]
    fn default_style_has_no_circles() {
        let s = depict_svg("c1ccccc1", &Style::acs_1996()).unwrap();
        assert!(!s.contains("<circle"));
    }

    #[test]
    fn png_shows_the_circle() {
        let plain = depict_png("c1ccccc1", &Style::acs_1996(), 100.0).unwrap();
        let circle = depict_png(
            "c1ccccc1",
            &Style::acs_1996().with_aromatic_circles(),
            100.0,
        )
        .unwrap();
        assert_ne!(plain, circle);
    }
}
