//! 衝突検出と解消 (D8)。
//!
//! エネルギー = 非結合原子対の接近ペナルティ + 結合線交差ペナルティ。
//! 解消は回転可能結合 (非環単結合) まわりの部分木変換の貪欲探索:
//! - 結合軸での部分木鏡映 (GR-4.3 の対称再配分に相当)
//! - ピボット原子まわりの ±30°/±60°/±90° 回転
//!
//! 全変換は 30° 量子化を保存し、適用前に全 E/Z の再導出一致を検査する
//! (違反する変換は棄却)。決定的な貪欲降下で、改善がなくなるか反復上限で
//! 停止する。解消しきれない衝突はゲート (D12) の例外リストで追跡する。

use std::f64::consts::PI;

use crate::graph::MoleculeGraph;
use crate::stereo::cip_ranks;

use super::chain_layout::{derive_ez, hidden_h_counts};
use super::label::{text_width, Rect};
use super::point2::Point2;
use super::LayoutParams;

/// 非結合原子対がこの距離未満に近づいたらペナルティ。
const CLASH_DIST: f64 = 0.6;
/// 結合線交差 1 件あたりのペナルティ。
const CROSS_PENALTY: f64 = 0.25;

/// 線分の厳密交差 (端点共有・接触は交差とみなさない)。
fn segments_cross(p1: Point2, p2: Point2, p3: Point2, p4: Point2) -> bool {
    let d1 = (p2 - p1).cross(p3 - p1);
    let d2 = (p2 - p1).cross(p4 - p1);
    let d3 = (p4 - p3).cross(p1 - p3);
    let d4 = (p4 - p3).cross(p2 - p3);
    d1 * d2 < -1e-12 && d3 * d4 < -1e-12
}

/// 衝突を調べる原子と結合。
struct Scene<'a> {
    g: &'a MoleculeGraph,
    frag: &'a [usize],
    bonds: Vec<(usize, usize)>,
}

impl<'a> Scene<'a> {
    fn new(g: &'a MoleculeGraph, hidden: &[bool], frag: &'a [usize]) -> Scene<'a> {
        let mut inside = vec![false; g.atoms.len()];
        for &a in frag {
            inside[a] = !hidden[a];
        }
        let bonds = g
            .bonds
            .iter()
            .map(|b| (b.begin_idx, b.end_idx))
            .filter(|&(i, j)| inside[i] && inside[j])
            .collect();
        Scene { g, frag, bonds }
    }

    /// 現在座標の衝突エネルギー。x の順に並べて、近いものだけを比べる。
    fn energy(&self, pos: &[Point2]) -> f64 {
        let mut e = 0.0;
        // 非結合原子対の接近
        let mut atoms: Vec<(f64, usize)> = self.frag.iter().map(|&i| (pos[i].x, i)).collect();
        atoms.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (k, &(x, i)) in atoms.iter().enumerate() {
            for &(_, j) in atoms[k + 1..].iter().take_while(|b| b.0 - x < CLASH_DIST) {
                let d = pos[i].distance(pos[j]);
                if d < CLASH_DIST && !self.g.adjacency[i].contains(&j) {
                    e += (CLASH_DIST - d).powi(2);
                }
            }
        }
        // 結合線交差 (原子を共有しない可視結合対)
        let mut bonds: Vec<(f64, f64, usize, usize)> = self
            .bonds
            .iter()
            .map(|&(a, b)| (pos[a].x.min(pos[b].x), pos[a].x.max(pos[b].x), a, b))
            .collect();
        bonds.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.2, a.3).cmp(&(b.2, b.3))));
        for (k, &(_, end, a, b)) in bonds.iter().enumerate() {
            for &(_, _, c, d) in bonds[k + 1..].iter().take_while(|o| o.0 <= end) {
                if a == c || a == d || b == c || b == d {
                    continue;
                }
                if segments_cross(pos[a], pos[b], pos[c], pos[d]) {
                    e += CROSS_PENALTY;
                }
            }
        }
        e
    }
}

/// 現在座標の衝突エネルギー。
#[cfg(test)]
pub(crate) fn collision_energy(
    g: &MoleculeGraph,
    pos: &[Point2],
    hidden: &[bool],
    frag: &[usize],
) -> f64 {
    Scene::new(g, hidden, frag).energy(pos)
}

/// 部分木変換の候補。
#[derive(Clone, Copy)]
enum Transform {
    /// 結合軸 (pivot→child) での鏡映
    Reflect,
    /// pivot まわりの回転 (rad)
    Rotate(f64),
}

const TRANSFORMS: [Transform; 7] = [
    Transform::Reflect,
    Transform::Rotate(PI / 6.0),
    Transform::Rotate(-PI / 6.0),
    Transform::Rotate(PI / 3.0),
    Transform::Rotate(-PI / 3.0),
    Transform::Rotate(PI / 2.0),
    Transform::Rotate(-PI / 2.0),
];

fn apply_transform(
    tf: Transform,
    pivot: Point2,
    child: Point2,
    subtree: &[usize],
    pos: &mut [Point2],
) {
    match tf {
        Transform::Reflect => {
            let Some(u) = (child - pivot).normalized() else {
                return;
            };
            for &a in subtree {
                let v = pos[a] - pivot;
                pos[a] = pivot + u * (2.0 * v.dot(u)) - v;
            }
        }
        Transform::Rotate(theta) => {
            for &a in subtree {
                pos[a] = (pos[a] - pivot).rotated(theta) + pivot;
            }
        }
    }
}

/// 回転可能な結合と、動かす側の原子。
struct Rotor {
    pivot: usize,
    child: usize,
    subtree: Vec<usize>,
}

impl Rotor {
    /// `from` に変換を施した座標を `to` に書く。
    fn apply(&self, tf: Transform, from: &[Point2], to: &mut [Point2]) {
        to.copy_from_slice(from);
        let (p, c) = (from[self.pivot], from[self.child]);
        apply_transform(tf, p, c, &self.subtree, to);
    }
}

/// 回転可能結合: 可視・非環 (部分木が閉じない) の単結合 (ケクレ次数 1)。
/// 末端の =O などは、ほかに逃がせないときのために含める。
fn rotors(
    g: &MoleculeGraph,
    hidden: &[bool],
    vadj: &[Vec<usize>],
    frag: &[usize],
    fixed: &[bool],
) -> Vec<Rotor> {
    let n = g.atoms.len();
    let mut inside = vec![false; n];
    for &a in frag {
        inside[a] = true;
    }
    let mut rotors: Vec<Rotor> = Vec::new();
    for (bi, b) in g.bonds.iter().enumerate() {
        let (u, v) = (b.begin_idx, b.end_idx);
        if hidden[u] || hidden[v] {
            continue;
        }
        let terminal = vadj[u].len() == 1 || vadj[v].len() == 1;
        if g.kekule_bond_orders[bi] != 1.0 && !(terminal && b.stereo.is_none()) {
            continue;
        }
        if !inside[u] || !inside[v] {
            continue;
        }
        // v 側の部分木 (この結合の辺を通らない到達集合)
        let mut reach = vec![false; n];
        let mut stack = vec![v];
        reach[v] = true;
        while let Some(x) = stack.pop() {
            for &nb in &vadj[x] {
                if (x == v && nb == u) || (x == u && nb == v) {
                    continue;
                }
                if !reach[nb] {
                    reach[nb] = true;
                    stack.push(nb);
                }
            }
        }
        if reach[u] {
            continue; // 環内結合
        }
        let side_v: Vec<usize> = frag.iter().copied().filter(|&a| reach[a]).collect();
        // 小さい側を動かす。向きを変えられない原子があれば、その反対側
        let fixed_v = side_v.iter().any(|&a| fixed[a]);
        let any_fixed = frag.iter().any(|&a| fixed[a]);
        let move_v = if any_fixed {
            !fixed_v
        } else {
            side_v.len() * 2 <= frag.len()
        };
        if move_v {
            rotors.push(Rotor {
                pivot: u,
                child: v,
                subtree: side_v,
            });
        } else {
            let side_u: Vec<usize> = frag.iter().copied().filter(|&a| !reach[a]).collect();
            rotors.push(Rotor {
                pivot: v,
                child: u,
                subtree: side_u,
            });
        }
    }
    rotors
}

/// フラグメント内の衝突を貪欲に解消する。
pub(crate) fn resolve_collisions(
    g: &MoleculeGraph,
    pos: &mut [Point2],
    hidden: &[bool],
    vadj: &[Vec<usize>],
    frag: &[usize],
    fixed: &[bool],
    params: &LayoutParams,
) {
    let scene = Scene::new(g, hidden, frag);
    let mut energy = scene.energy(pos);
    if energy < 1e-9 {
        return;
    }
    let ez = EzGuard::new(g, hidden, pos);
    let rotors = rotors(g, hidden, vadj, frag, fixed);
    let mut scratch: Vec<Point2> = pos.to_vec();
    // `base` から 1 手動かしたときのエネルギー (まっすぐになった分を足す)
    let try_move = |base: &[Point2], scratch: &mut Vec<Point2>, rot: &Rotor, tf: Transform| {
        rot.apply(tf, base, scratch);
        let bent = straightness(scratch, vadj, rot.pivot) - straightness(base, vadj, rot.pivot);
        scene.energy(scratch) + 0.1 * bent.max(0.0)
    };
    for _ in 0..params.max_collision_iters {
        // (エネルギー, 回す結合, 変換)
        let mut moves: Vec<(f64, usize, usize)> = Vec::new();
        let mut best: Option<(f64, usize, usize)> = None;
        for (ri, rot) in rotors.iter().enumerate() {
            for (ti, &tf) in TRANSFORMS.iter().enumerate() {
                let e = try_move(pos, &mut scratch, rot, tf);
                moves.push((e, ri, ti));
                let better = e < energy - 1e-9 && best.is_none_or(|(b, ..)| e < b - 1e-12);
                if better && ez.keeps(&scratch) {
                    best = Some((e, ri, ti));
                }
            }
        }
        if let Some((e, ri, ti)) = best {
            rotors[ri].apply(TRANSFORMS[ti], pos, &mut scratch);
            pos.copy_from_slice(&scratch);
            energy = e;
            if energy < 1e-9 {
                break;
            }
            continue;
        }
        // 1 手では良くならない: 有望な手をいくつか選び、その次の手まで見る
        if energy < MIN_LOOKAHEAD_ENERGY || frag.len() > MAX_LOOKAHEAD_ATOMS {
            break;
        }
        moves.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        moves.truncate(LOOKAHEAD_WIDTH);
        let mut best: Option<(f64, Vec<Point2>)> = None;
        let mut middle: Vec<Point2> = pos.to_vec();
        for &(first, ri, ti) in &moves {
            rotors[ri].apply(TRANSFORMS[ti], pos, &mut middle);
            if !ez.keeps(&middle) {
                continue;
            }
            let bend = first - scene.energy(&middle);
            for (_, rot) in rotors.iter().enumerate().filter(|(rj, _)| *rj != ri) {
                for &tf in &TRANSFORMS {
                    let e = try_move(&middle, &mut scratch, rot, tf) + bend;
                    // 2 か所も動かすのは、はっきり良くなるときだけ
                    if e < energy - 0.02
                        && best.as_ref().is_none_or(|(b, _)| e < b - 1e-12)
                        && ez.keeps(&scratch)
                    {
                        best = Some((e, scratch.clone()));
                    }
                }
            }
        }
        let Some((e, found)) = best else { break };
        pos.copy_from_slice(&found);
        energy = e;
    }
}

/// これより軽い衝突は、2 手先までは探さない (接近なら 0.46 くらい)。
const MIN_LOOKAHEAD_ENERGY: f64 = 0.02;
/// 2 手先まで探す分子の大きさの上限と、1 手目の候補の数。
const MAX_LOOKAHEAD_ATOMS: usize = 120;
const LOOKAHEAD_WIDTH: usize = 24;

/// 今の図で正しく読める E/Z を、変換のあとも読めるように保つ。
struct EzGuard<'a> {
    g: &'a MoleculeGraph,
    hidden: &'a [bool],
    ranks: Vec<usize>,
    bonds: Vec<usize>,
}

impl<'a> EzGuard<'a> {
    fn new(g: &'a MoleculeGraph, hidden: &'a [bool], pos: &[Point2]) -> EzGuard<'a> {
        let ranks = cip_ranks(g);
        let bonds = (0..g.bonds.len())
            .filter(|&bi| {
                let want = g.bonds[bi].stereo;
                want.is_some() && derive_ez(g, pos, hidden, &ranks, bi) == want
            })
            .collect();
        EzGuard {
            g,
            hidden,
            ranks,
            bonds,
        }
    }

    /// まっすぐになって読めなくなるのも許さない。
    fn keeps(&self, pos: &[Point2]) -> bool {
        self.bonds.iter().all(|&bi| {
            derive_ez(self.g, pos, self.hidden, &self.ranks, bi) == self.g.bonds[bi].stereo
        })
    }
}

/// 結合が 2 本だけの pivot が、まっすぐになっていれば 1。頂点が見えなくなる。
fn straightness(pos: &[Point2], vadj: &[Vec<usize>], pivot: usize) -> f64 {
    let [a, b] = vadj[pivot][..] else { return 0.0 };
    let (u, v) = (pos[a] - pos[pivot], pos[b] - pos[pivot]);
    f64::from(u8::from(u.dot(v) < -0.99 * u.norm() * v.norm()))
}

/// 文字の重なりを調べる分子の大きさの上限 (可視原子数)。
const MAX_LABEL_ATOMS: usize = 150;
/// 文字の高さの半分と余白 (結合長に対する比)。
const HALF_TEXT: f64 = 0.28;

/// 原子の文字が占める範囲 (原子の位置から左右へ、結合長に対する比)。
#[derive(Clone, Copy)]
pub(crate) struct TextExtent {
    symbol: f64,
    /// H と電荷の幅。結合の無い側に付く
    tail: f64,
}

pub(crate) fn text_extents(g: &MoleculeGraph, hidden: &[bool]) -> Vec<Option<TextExtent>> {
    // 既定のスタイル (文字 10 pt、結合 14.4 pt)
    const EM: f64 = 10.0 / 14.4;
    let h = hidden_h_counts(g, hidden);
    g.atoms
        .iter()
        .map(|a| {
            if hidden[a.idx] || (a.symbol == "C" && a.formal_charge == 0) {
                return None;
            }
            let mut tail = match h[a.idx] {
                0 => 0.0,
                1 => 0.72,
                _ => 1.11,
            };
            if a.formal_charge != 0 {
                tail += 0.41;
            }
            let mut symbol = 0.5 * text_width(&a.symbol);
            if a.symbol.chars().count() > 2 {
                // CXSMILES のラベル。先頭の文字が結合し、残りは結合の無い側へ伸びる
                let first: String = a.symbol.chars().take(1).collect();
                symbol = 0.5 * text_width(&first);
                tail += text_width(&a.symbol) - 2.0 * symbol;
            }
            Some(TextExtent {
                symbol: symbol * EM,
                tail: tail * EM,
            })
        })
        .collect()
}

/// 文字どうし、文字と結合の重なり。
pub(crate) fn text_energy(
    pos: &[Point2],
    vadj: &[Vec<usize>],
    frag: &[usize],
    text: &[Option<TextExtent>],
) -> f64 {
    let boxes: Vec<(usize, Rect)> = frag
        .iter()
        .filter_map(|&i| {
            let t = text[i]?;
            let dx: f64 = vadj[i].iter().map(|&j| pos[j].x - pos[i].x).sum();
            let (left, right) = if vadj[i].len() >= 2 {
                (0.0, 0.0) // 上下に積むこともできるので、記号だけを見る
            } else if dx > 1e-6 {
                (t.tail, 0.0)
            } else {
                (0.0, t.tail)
            };
            let r = Rect {
                min: pos[i] - Point2::new(t.symbol + left, HALF_TEXT),
                max: pos[i] + Point2::new(t.symbol + right, HALF_TEXT),
                round: 0.0,
            };
            Some((i, r))
        })
        .collect();
    let mut e = 0.0;
    for (k, &(i, a)) in boxes.iter().enumerate() {
        for &(j, b) in &boxes[k + 1..] {
            if a.overlaps(b) && !vadj[i].contains(&j) {
                e += 0.4;
            }
        }
        for &u in frag {
            if u == i || pos[u].distance(pos[i]) > 3.0 {
                continue;
            }
            for &v in vadj[u].iter().filter(|&&v| v > u && v != i) {
                if let Some((t0, t1)) = a.clip(pos[u], pos[v]) {
                    e += 0.2 + 0.5 * (t1 - t0);
                }
            }
        }
    }
    e
}

/// 向きを決めたあとで、文字の重なりを減らす (GR-4.3)。置換基の反転を優先し、
/// 結合角が変わる回転は、はっきり良くなるときだけ使う。
pub(crate) fn resolve_text_overlaps(
    g: &MoleculeGraph,
    pos: &mut [Point2],
    hidden: &[bool],
    vadj: &[Vec<usize>],
    frag: &[usize],
    fixed: &[bool],
    params: &LayoutParams,
) {
    if frag.len() > MAX_LABEL_ATOMS {
        return;
    }
    let text = text_extents(g, hidden);
    let scene = Scene::new(g, hidden, frag);
    let total = |pos: &[Point2]| text_energy(pos, vadj, frag, &text) + 2.0 * scene.energy(pos);
    if text_energy(pos, vadj, frag, &text) < 1e-9 {
        return;
    }
    let mut energy = total(pos);
    let rotors = rotors(g, hidden, vadj, frag, fixed);
    let ez = EzGuard::new(g, hidden, pos);
    let mut scratch: Vec<Point2> = pos.to_vec();
    for _ in 0..params.max_collision_iters {
        let mut best: Option<(f64, f64, usize, usize)> = None;
        for (ri, rot) in rotors.iter().enumerate() {
            for (ti, &tf) in TRANSFORMS.iter().enumerate() {
                rot.apply(tf, pos, &mut scratch);
                let e = total(&scratch);
                let cost =
                    e + match tf {
                        Transform::Reflect => 0.02,
                        Transform::Rotate(_) => 0.15,
                    } + straightness(&scratch, vadj, rot.pivot);
                if cost > energy - 1e-9 || best.is_some_and(|(b, ..)| cost >= b - 1e-12) {
                    continue;
                }
                if ez.keeps(&scratch) {
                    best = Some((cost, e, ri, ti));
                }
            }
        }
        let Some((_, e, ri, ti)) = best else { break };
        rotors[ri].apply(TRANSFORMS[ti], pos, &mut scratch);
        pos.copy_from_slice(&scratch);
        energy = e;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depict::chain_layout::{hidden_h_flags, visible_adjacency};
    use crate::graph::build_molecule_graph;

    #[test]
    fn segments_cross_basic() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        assert!(segments_cross(
            p(0.0, 0.0),
            p(1.0, 1.0),
            p(0.0, 1.0),
            p(1.0, 0.0)
        ));
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(0.0, 1.0),
            p(1.0, 1.0)
        ));
        // 端点共有は交差ではない
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(1.0, 0.0),
            p(0.0, 0.0),
            p(0.0, 1.0)
        ));
    }

    #[test]
    fn crowded_molecule_energy_reduced() {
        // 隣接環位置の長鎖 2 本 (二等分方向が 60° 差 → 先で衝突しがち)
        let g = build_molecule_graph("CCCCCc1ccccc1CCCCC").unwrap();
        let hidden = hidden_h_flags(&g);
        let vadj = visible_adjacency(&g, &hidden);
        let mut pos = crate::depict::place::layout_molecule(
            &g,
            &hidden,
            &vadj,
            &crate::depict::LayoutParams::default(),
            true,
        )
        .unwrap()
        .pos;
        let frag: Vec<usize> = (0..g.atoms.len()).filter(|&i| !hidden[i]).collect();
        let e = collision_energy(&g, &pos, &hidden, &frag);
        resolve_collisions(
            &g,
            &mut pos,
            &hidden,
            &vadj,
            &frag,
            &vec![false; g.atoms.len()],
            &crate::depict::LayoutParams::default(),
        );
        let e2 = collision_energy(&g, &pos, &hidden, &frag);
        assert!(e2 <= e + 1e-12, "energy must not increase: {e} -> {e2}");
    }
}
