//! フラグメント全体の向き (IUPAC 2008 GR-3.1, GR-3.4, GR-3.5)。
//!
//! 回転と鏡映の候補を、次の望ましさの合計で比べる。
//!
//! - 結合が水平 ±30° に収まる (主鎖が水平になる)
//! - 単独の 3・4・5・7・8 員環は、水平な辺を持つ
//! - 縮環系は環が横に並び、左右か上下に対称で、余りの環は右上へ向かう
//! - 官能基 (環外のヘテロ原子) は右と上、環系は左、環内のヘテロ原子は右
//!
//! 回転も鏡映も E/Z を変えない。R/S はくさびを後で割り当てるので影響しない。

use std::f64::consts::PI;

use crate::graph::MoleculeGraph;

use super::label::atom_marks;
use super::point2::Point2;

/// 環外の結合が 30° 刻みにあることの重み。
const ON_GRID: f64 = 2.0;

struct Features {
    /// 可視の結合と、環の結合か
    bonds: Vec<(usize, usize, bool)>,
    /// 1 つの環だけの環系 (六員環と大環状を除く)
    lone_rings: Vec<Vec<usize>>,
    /// 2 つ以上の環からなる環系
    fused: Vec<FusedSystem>,
    ring_atoms: Vec<usize>,
    /// 環外のヘテロ原子と重み (二重結合のものは上へも向ける)
    groups: Vec<(usize, bool)>,
    ring_hetero: Vec<usize>,
    /// 質量数を左に書く末端原子と、その隣
    isotopes: Vec<(usize, usize)>,
}

struct FusedSystem {
    atoms: Vec<usize>,
    rings: Vec<Vec<usize>>,
    /// 結合を共有する環の組
    pairs: Vec<(usize, usize)>,
}

/// フラグメントを最も望ましい向きに回す。
pub(crate) fn orient_fragment(
    g: &MoleculeGraph,
    pos: &mut [Point2],
    frag: &[usize],
    vadj: &[Vec<usize>],
) {
    if frag.len() < 2 {
        return;
    }
    let f = Features::collect(g, frag, vadj);
    let centroid = frag.iter().fold(Point2::ZERO, |s, &a| s + pos[a]) / frag.len() as f64;
    let apply = |p: Point2, theta: f64, mirror: bool| {
        let q = (p - centroid).rotated(theta);
        Point2::new(q.x, if mirror { -q.y } else { q.y })
    };
    let mut best: Option<(f64, f64, bool)> = None;
    let mut moved = pos.to_vec();
    for theta in f.angles(pos) {
        for mirror in [false, true] {
            for &a in frag {
                moved[a] = apply(pos[a], theta, mirror);
            }
            let s = f.score(&moved, frag);
            if best.is_none_or(|(b, _, _)| s > b + 1e-6) {
                best = Some((s, theta, mirror));
            }
        }
    }
    if let Some((_, theta, mirror)) = best {
        for &a in frag {
            pos[a] = apply(pos[a], theta, mirror) + centroid;
        }
    }
}

impl Features {
    fn collect(g: &MoleculeGraph, frag: &[usize], vadj: &[Vec<usize>]) -> Features {
        let mut inside = vec![false; g.atoms.len()];
        for &a in frag {
            inside[a] = true;
        }
        let rings: Vec<&Vec<usize>> = g
            .ring_atom_sets
            .iter()
            .filter(|r| r.iter().all(|&a| inside[a]))
            .collect();
        let ring_edge = |a: usize, b: usize| {
            rings.iter().any(|r| {
                let n = r.len();
                (0..n).any(|k| {
                    let e = (r[k], r[(k + 1) % n]);
                    e == (a, b) || e == (b, a)
                })
            })
        };
        let mut bonds = Vec::new();
        for &i in frag {
            for &j in vadj[i].iter().filter(|&&j| j > i) {
                bonds.push((i, j, ring_edge(i, j)));
            }
        }

        // 結合を共有する環どうしをまとめる
        let shares = |a: &[usize], b: &[usize]| a.iter().filter(|x| b.contains(x)).count() >= 2;
        let mut group: Vec<usize> = (0..rings.len()).collect();
        let mut pairs = Vec::new();
        for i in 0..rings.len() {
            for j in 0..i {
                if shares(rings[i], rings[j]) {
                    pairs.push((j, i));
                    let (from, to) = (group[i], group[j]);
                    group
                        .iter_mut()
                        .filter(|x| **x == from)
                        .for_each(|x| *x = to);
                }
            }
        }
        let (mut lone_rings, mut fused) = (Vec::new(), Vec::new());
        for id in 0..rings.len() {
            let members: Vec<usize> = (0..rings.len()).filter(|&r| group[r] == id).collect();
            match members[..] {
                [] => {}
                [r] if rings[r].len() != 6 && rings[r].len() <= 8 => {
                    lone_rings.push(rings[r].clone());
                }
                [_] => {}
                _ => {
                    let local = |r: usize| members.iter().position(|&m| m == r);
                    let mut atoms: Vec<usize> = members
                        .iter()
                        .flat_map(|&r| rings[r].iter().copied())
                        .collect();
                    atoms.sort_unstable();
                    atoms.dedup();
                    fused.push(FusedSystem {
                        atoms,
                        rings: members.iter().map(|&r| rings[r].clone()).collect(),
                        pairs: pairs
                            .iter()
                            .filter_map(|&(a, b)| Some((local(a)?, local(b)?)))
                            .collect(),
                    });
                }
            }
        }

        let hetero = |a: usize| !matches!(g.atoms[a].symbol.as_str(), "C" | "H");
        let double_bonded = |a: usize| {
            g.bonds
                .iter()
                .zip(&g.kekule_bond_orders)
                .any(|(b, &o)| o >= 2.0 && (b.begin_idx == a || b.end_idx == a))
        };
        let marks = atom_marks(g);
        let of_kind = |ring: bool| {
            frag.iter()
                .copied()
                .filter(move |&a| g.atoms[a].in_ring == ring)
        };
        Features {
            bonds,
            lone_rings,
            fused,
            ring_atoms: of_kind(true).collect(),
            groups: of_kind(false)
                .filter(|&a| hetero(a))
                .map(|a| (a, vadj[a].len() == 1 && double_bonded(a)))
                .collect(),
            ring_hetero: of_kind(true).filter(|&a| hetero(a)).collect(),
            isotopes: frag
                .iter()
                .filter(|&&a| marks[a].isotope.is_some() && g.atoms[a].symbol != "H")
                .filter(|&&a| vadj[a].len() == 1)
                .map(|&a| (a, vadj[a][0]))
                .collect(),
        }
    }

    /// 試す回転角: 30° 刻みと、環の辺や縮環系の長軸を水平・鉛直にする角度。
    fn angles(&self, pos: &[Point2]) -> Vec<f64> {
        let mut out: Vec<f64> = (0..12).map(|k| k as f64 * PI / 6.0).collect();
        let mut add = |a: f64| {
            for k in 0..4 {
                let t = (k as f64 * PI / 2.0 - a).rem_euclid(2.0 * PI);
                if out.len() < 400 && out.iter().all(|x| (x - t).abs() > 1e-4) {
                    out.push(t);
                }
            }
        };
        for r in self.lone_rings.iter().take(4) {
            for k in 0..r.len() {
                add((pos[r[(k + 1) % r.len()]] - pos[r[k]]).angle());
            }
        }
        for s in self.fused.iter().take(4) {
            add(long_axis(&s.atoms, pos));
            for &(a, b) in s.pairs.iter().take(12) {
                add((center(&s.rings[b], pos) - center(&s.rings[a], pos)).angle());
            }
        }
        out
    }

    fn score(&self, pos: &[Point2], frag: &[usize]) -> f64 {
        let (mut lo, mut hi) = (pos[frag[0]], pos[frag[0]]);
        for &a in frag {
            lo = Point2::new(lo.x.min(pos[a].x), lo.y.min(pos[a].y));
            hi = Point2::new(hi.x.max(pos[a].x), hi.y.max(pos[a].y));
        }
        let mid = (lo + hi) * 0.5;
        let half = Point2::new((hi.x - lo.x).max(1.0), (hi.y - lo.y).max(1.0)) * 0.5;
        // 図の中での位置 (-1..1)
        let at = |a: usize| {
            let d = pos[a] - mid;
            Point2::new(d.x / half.x, d.y / half.y)
        };
        let mean = |atoms: &[usize]| {
            atoms.iter().fold(Point2::ZERO, |s, &a| s + at(a)) / atoms.len().max(1) as f64
        };

        let mut s = 0.0;
        for &(i, j, ring) in &self.bonds {
            let Some(u) = (pos[j] - pos[i]).normalized() else {
                continue;
            };
            if u.y.abs() <= 0.5 + 1e-6 {
                s += 1.0;
            }
            if u.x.abs() < 1e-3 || u.y.abs() < 1e-3 {
                s += 0.1;
            }
            let steps = u.angle() / (PI / 6.0);
            if !ring && (steps - steps.round()).abs() < 1e-3 {
                s += ON_GRID;
            }
        }
        for r in &self.lone_rings {
            s += lone_ring_score(r, pos);
        }
        for f in &self.fused {
            s += f.score(pos);
        }
        // 環系は左下、官能基は右、C=O は上
        if self.ring_atoms.len() < frag.len() {
            let m = mean(&self.ring_atoms);
            s -= 0.4 * m.x + 0.1 * m.y;
        }
        let groups: Vec<usize> = self.groups.iter().map(|x| x.0).collect();
        s += 0.5 * mean(&groups).x + 0.05 * mean(&groups).y;
        let up: Vec<usize> = self.groups.iter().filter(|x| x.1).map(|x| x.0).collect();
        s += 0.3 * mean(&up).y;
        let m = mean(&self.ring_hetero);
        // 縮環系では右の少し下、単環 (糖など) では右上
        let y = if self.fused.is_empty() { 0.1 } else { -0.05 };
        s += 0.25 * m.x + y * m.y;
        for &(a, b) in &self.isotopes {
            if pos[b].x < pos[a].x - 0.1 {
                s -= 1.5;
            }
        }
        // 横長。大きい分子ほど、置換基より主鎖の向きを優先する
        s + (1.0 + 0.1 * frag.len() as f64) * half.x / (half.x + half.y)
    }
}

/// 単独の環は水平な辺 (できれば下) を持つか、だめなら鉛直な辺を持つ
/// (GR-3.4.2)。
fn lone_ring_score(ring: &[usize], pos: &[Point2]) -> f64 {
    let c = center(ring, pos);
    let n = ring.len();
    let mut best = 0.0f64;
    for k in 0..n {
        let (a, b) = (pos[ring[k]], pos[ring[(k + 1) % n]]);
        let Some(u) = (b - a).normalized() else {
            continue;
        };
        if u.y.abs() < 0.02 {
            best = best.max(if a.y < c.y { 2.2 } else { 2.0 });
        } else if u.x.abs() < 0.02 {
            best = best.max(1.5);
        }
    }
    // 水平 ±30° の結合が多い向きとの差を打ち消す
    let band = (0..n)
        .filter(|&k| {
            let d = pos[ring[(k + 1) % n]] - pos[ring[k]];
            d.y.abs() <= 0.5 * d.norm() + 1e-6
        })
        .count();
    best - band as f64
}

impl FusedSystem {
    fn score(&self, pos: &[Point2]) -> f64 {
        let centers: Vec<Point2> = self.rings.iter().map(|r| center(r, pos)).collect();
        let mut s = 0.0;
        for &(a, b) in &self.pairs {
            if let Some(u) = (centers[b] - centers[a]).normalized() {
                if u.y.abs() < 0.02 {
                    s += 2.0;
                }
            }
        }
        let c = center(&self.atoms, pos);
        let upright = |mirror: fn(Point2) -> Point2| {
            self.atoms.iter().all(|&a| {
                let m = mirror(pos[a] - c) + c;
                self.atoms.iter().any(|&b| pos[b].distance(m) < 0.1)
            })
        };
        if upright(|p| Point2::new(-p.x, p.y)) || upright(|p| Point2::new(p.x, -p.y)) {
            s += 2.0 + 2.0 * self.rings.len() as f64;
        }
        // 余りの環は右上へ。大きい環は左へ
        let mean = centers.iter().fold(Point2::ZERO, |t, &p| t + p) / centers.len() as f64;
        let mean_size =
            self.rings.iter().map(Vec::len).sum::<usize>() as f64 / centers.len() as f64;
        let (mut slope, mut spread, mut size) = (0.0, 1e-6, 0.0);
        for (r, &p) in self.rings.iter().zip(&centers) {
            let d = p - mean;
            slope += d.x * d.y;
            spread += d.norm_sq();
            size -= d.x * (r.len() as f64 - mean_size);
        }
        s + 2.0 * slope / spread + 1.5 * (size / spread.sqrt()).clamp(-1.0, 1.0)
    }
}

fn center(atoms: &[usize], pos: &[Point2]) -> Point2 {
    atoms.iter().fold(Point2::ZERO, |s, &a| s + pos[a]) / atoms.len().max(1) as f64
}

/// 原子の広がりの長軸の角度。
fn long_axis(atoms: &[usize], pos: &[Point2]) -> f64 {
    let c = center(atoms, pos);
    let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
    for &a in atoms {
        let d = pos[a] - c;
        xx += d.x * d.x;
        yy += d.y * d.y;
        xy += d.x * d.y;
    }
    0.5 * (2.0 * xy).atan2(xx - yy)
}
