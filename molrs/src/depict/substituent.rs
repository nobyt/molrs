//! 置換基を出す向き (IUPAC 2008 GR-4.1, GR-4.2)。
//!
//! 角度は「既に置いた結合の向き」と「これから置く隣接の種類」で決める。
//! 末端 (それ以上結合の無い原子) か、大きい置換基か、二重結合かで、4 本の
//! 結合の配り方が変わる。

use std::f64::consts::PI;

use crate::graph::MoleculeGraph;

use super::chain_layout::{fallback_slots, pick_horizontal};
use super::point2::{snap_angle_30, Point2};
use super::ring_opt::encloses;

const DEG: f64 = PI / 180.0;

/// 置換基の向きを決めるのに見る、分子の情報。
pub(crate) struct Context<'a> {
    pub g: &'a MoleculeGraph,
    pub vadj: &'a [Vec<usize>],
    /// 直線に描く原子 (sp) か
    pub linear: &'a [bool],
}

impl Context<'_> {
    /// x が v 以外に結合を持たないか。
    fn is_leaf(&self, x: usize) -> bool {
        self.vadj[x].len() == 1
    }

    fn is_double(&self, a: usize, b: usize) -> bool {
        self.g
            .bonds
            .iter()
            .zip(&self.g.kekule_bond_orders)
            .any(|(x, &o)| {
                o == 2.0
                    && ((x.begin_idx, x.end_idx) == (a, b) || (x.begin_idx, x.end_idx) == (b, a))
            })
    }

    /// v から x へ進んだ先の可視原子の数。
    fn reach(&self, v: usize, x: usize) -> usize {
        let mut seen = vec![v, x];
        let mut k = 1;
        while k < seen.len() {
            for &b in &self.vadj[seen[k]] {
                if !seen.contains(&b) {
                    seen.push(b);
                }
            }
            k += 1;
        }
        seen.len() - 1
    }

    /// 末端原子どうしが図の上で同じ置換基か。
    fn same_leaf(&self, a: usize, b: usize) -> bool {
        let (x, y) = (&self.g.atoms[a], &self.g.atoms[b]);
        x.symbol == y.symbol
            && x.formal_charge == y.formal_charge
            && self.g.adjacency[a].len() == self.g.adjacency[b].len()
    }

    /// 主鎖が v をまっすぐ通るか (90° の十字や t-Bu の形で描く原子)。
    /// `prev`, `next` は主鎖の前後の原子。
    pub fn passes_straight(&self, v: usize, prev: usize, next: usize) -> bool {
        if self.linear[v] {
            return true;
        }
        if self.vadj[v].len() != 4 {
            return false;
        }
        let nbrs = &self.vadj[v];
        let leaves: Vec<usize> = nbrs.iter().copied().filter(|&x| self.is_leaf(x)).collect();
        let doubles = nbrs.iter().filter(|&&x| self.is_double(v, x)).count();
        match leaves.len() {
            0 | 4 => true,
            3 if doubles >= 2 => !self.is_double(v, prev) && !self.is_double(v, next),
            3 => leaves.iter().all(|&x| self.same_leaf(x, leaves[0])),
            _ => false,
        }
    }

    /// v の未配置の隣接 `children` を出す角度 (`children` と同順)。
    pub fn angles(
        &self,
        v: usize,
        children: &[usize],
        placed: &[bool],
        pos: &[Point2],
    ) -> Vec<f64> {
        let fixed: Vec<usize> = self.vadj[v]
            .iter()
            .copied()
            .filter(|&x| placed[x])
            .collect();
        let dirs: Vec<f64> = fixed.iter().map(|&x| (pos[x] - pos[v]).angle()).collect();
        match (fixed.len(), children.len()) {
            (0, n) => (0..n)
                .map(|k| 30.0 * DEG + 120.0 * DEG * k as f64)
                .collect(),
            (1, 1) if self.linear[v] => vec![dirs[0] + PI],
            (1, 1) => vec![pick_horizontal(
                dirs[0] + 120.0 * DEG,
                dirs[0] - 120.0 * DEG,
            )],
            (1, 2) => self.fork(v, dirs[0], children),
            (1, 3) => self.four_bonds(v, fixed[0], dirs[0], children),
            (2, 1) => vec![outward(dirs[0], dirs[1])],
            (2, 2) => self.geminal(v, &fixed, &dirs, children),
            (_, 1) if fixed.len() >= 3 => vec![self.on_fusion_atom(v, &dirs, pos)],
            _ => fallback_slots(&dirs, children.len()),
        }
    }

    /// 枝分かれ: 長い方を鎖の続きにする。
    fn fork(&self, v: usize, d: f64, children: &[usize]) -> Vec<f64> {
        let main = pick_horizontal(d + 120.0 * DEG, d - 120.0 * DEG);
        let side = if (main - d) > 0.0 {
            d - 120.0 * DEG
        } else {
            d + 120.0 * DEG
        };
        if self.reach(v, children[1]) > self.reach(v, children[0]) {
            vec![side, main]
        } else {
            vec![main, side]
        }
    }

    /// 4 本の結合のうち 1 本だけ置かれているとき (GR-4.1.3)。
    fn four_bonds(&self, v: usize, parent: usize, d: f64, children: &[usize]) -> Vec<f64> {
        let ahead = d + PI;
        let (left, right) = (d + 120.0 * DEG, d - 120.0 * DEG);
        // k 番目を first に、残りを順に rest へ
        let split = |k: usize, first: f64, rest: [f64; 2]| -> Vec<f64> {
            let mut rest = rest.into_iter();
            (0..3)
                .map(|x| {
                    if x == k {
                        first
                    } else {
                        rest.next().unwrap_or(first)
                    }
                })
                .collect()
        };
        let cross = [ahead + 90.0 * DEG, ahead - 90.0 * DEG];
        // 二重結合が 2 本あれば向かい合わせる (スルホニル)
        let doubles: Vec<usize> = (0..3).filter(|&k| self.is_double(v, children[k])).collect();
        if doubles.len() == 2 {
            let single = 3 - doubles[0] - doubles[1];
            return split(single, ahead, cross);
        }
        let leaves: Vec<usize> = (0..3).filter(|&k| self.is_leaf(children[k])).collect();
        let same = |a: usize, b: usize| self.same_leaf(children[a], children[b]);
        match leaves.len() {
            3 if self.is_leaf(parent) => split(0, ahead, cross),
            // t-Bu, CF3: 1 本を正面に、2 本をその両脇 60° に
            3 if same(0, 1) && same(0, 2) => {
                split(0, ahead, [ahead + 60.0 * DEG, ahead - 60.0 * DEG])
            }
            3 if !self.g.atoms[parent].in_ring => {
                // 鎖の続きを 1 本決め、残り 2 本は反対側に 60° 開く
                let odd = (0..3)
                    .find(|&k| same((k + 1) % 3, (k + 2) % 3))
                    .or_else(|| (0..3).find(|&k| self.g.atoms[children[k]].symbol == "C"));
                match odd {
                    Some(k) => {
                        let chain = pick_horizontal(left, right);
                        let out = outward(d, chain);
                        split(k, chain, [out + 30.0 * DEG, out - 30.0 * DEG])
                    }
                    None => split(0, ahead, cross),
                }
            }
            3 => split(0, ahead, cross),
            2 => {
                let big = 3 - leaves[0] - leaves[1];
                let chain = pick_horizontal(left, right);
                let out = outward(d, chain);
                split(big, chain, [out + 30.0 * DEG, out - 30.0 * DEG])
            }
            1 if !self.is_leaf(parent) => {
                // 大きい 3 つを 120° に開き、小さい 1 つは鉛直か水平な隙間へ
                let gap = [ahead, d + 60.0 * DEG, d - 60.0 * DEG]
                    .into_iter()
                    .find(|&a| is_upright(a))
                    .unwrap_or(ahead);
                split(leaves[0], gap, [left, right])
            }
            _ => split(0, ahead, cross),
        }
    }

    /// 2 本置かれた原子にもう 2 本出すとき (GR-4.1.3, GR-4.2.3)。
    fn geminal(&self, v: usize, fixed: &[usize], dirs: &[f64], children: &[usize]) -> Vec<f64> {
        let (u, w) = (Point2::from_angle(dirs[0]), Point2::from_angle(dirs[1]));
        let leaf: Vec<bool> = children.iter().map(|&x| self.is_leaf(x)).collect();
        if (u + w).norm() < 0.05 {
            // まっすぐ通る主鎖。t-Bu 型なら末端側に、そうでなければ直角に出す
            let end = (0..2).find(|&k| self.is_leaf(fixed[k]));
            let sulfonyl = children.iter().all(|&x| self.is_double(v, x));
            return match end {
                Some(k) if leaf[0] && leaf[1] && !sulfonyl && !self.is_leaf(fixed[1 - k]) => {
                    vec![dirs[k] + 60.0 * DEG, dirs[k] - 60.0 * DEG]
                }
                _ => vec![dirs[0] + 90.0 * DEG, dirs[0] - 90.0 * DEG],
            };
        }
        let out = outward(dirs[0], dirs[1]);
        let interior = u.dot(w).clamp(-1.0, 1.0).acos();
        let hexagonal = (interior - 120.0 * DEG).abs() < 6.0 * DEG;
        if leaf[0] != leaf[1] && hexagonal {
            // 大きい方を二等分線上に、小さい方を隣の隙間 (できれば鉛直か水平) に
            let key = |a: f64| (is_upright(a), a.cos() > 0.1, a.sin() > 0.0);
            let (p, q) = (out + 60.0 * DEG, out - 60.0 * DEG);
            let small = if key(p) >= key(q) { p } else { q };
            return if leaf[0] {
                vec![small, out]
            } else {
                vec![out, small]
            };
        }
        // どちらも枝分かれしていると 60° ではぶつかるので、外角を等分する
        let bulky = |x: usize| self.vadj[x].len() >= 3;
        let half = if children.iter().all(|&x| bulky(x)) {
            (2.0 * PI - interior) / 6.0
        } else {
            30.0 * DEG
        };
        vec![out + half, out - half]
    }

    /// 縮環原子の 4 本目: 環の外の隙間を二等分する (GR-4.2.2)。外が無ければ、
    /// 最も広い隙間のうち鉛直か水平に近いもの。
    fn on_fusion_atom(&self, v: usize, dirs: &[f64], pos: &[Point2]) -> f64 {
        let mut sorted: Vec<f64> = dirs.iter().map(|d| d.rem_euclid(2.0 * PI)).collect();
        sorted.sort_by(f64::total_cmp);
        let mut best: Option<((bool, i64, bool), f64)> = None;
        for (k, &a) in sorted.iter().enumerate() {
            let next = sorted.get(k + 1).copied().unwrap_or(sorted[0] + 2.0 * PI);
            let width = next - a;
            let mid = tidy(0.5 * (a + next));
            let probe = pos[v] + Point2::from_angle(0.5 * (a + next)) * 0.1;
            let outside = !self
                .g
                .ring_atom_sets
                .iter()
                .any(|r| r.contains(&v) && encloses(r, pos, probe));
            // 狭い隙間は外でも使わない
            let key = (
                outside && width > 80.0 * DEG,
                (width / (10.0 * DEG)).round() as i64,
                is_upright(mid),
            );
            if best.as_ref().is_none_or(|(b, _)| key > *b) {
                best = Some((key, mid));
            }
        }
        best.map_or(0.0, |(_, a)| a)
    }
}

/// 水平か鉛直か。
fn is_upright(a: f64) -> bool {
    a.sin().abs() < 1e-6 || a.cos().abs() < 1e-6
}

/// 30° の倍数に近ければ合わせる (GR-4.2.1, GR-4.2.2)。
fn tidy(a: f64) -> f64 {
    let near = snap_angle_30(a);
    if (Point2::from_angle(near) - Point2::from_angle(a)).norm() < 6.0 * DEG {
        near
    } else {
        a
    }
}

/// 2 本の結合の反対側の二等分線。
fn outward(a: f64, b: f64) -> f64 {
    let sum = Point2::from_angle(a) + Point2::from_angle(b);
    if sum.norm() < 1e-6 {
        return a + PI / 2.0;
    }
    tidy((-sum).angle())
}
