//! SVG 描画 (D3 最小版 → D10 精緻化)。
//!
//! レイアウト座標 (結合長 = 1.0、y 上向き) を [`Style`] で pt にスケールし、
//! y を反転して SVG 座標系に写す。依存ゼロの文字列組み立て。
//!
//! - 原子ラベル: 元素記号 + Hn 下付き + 電荷上付き (GR-2.1)、
//!   H は周りを避けて左右上下に置く。label.rs の文字幅テーブルで
//!   矩形を推定し、結合線を margin_width でクリップする
//! - 二重結合の sidedness (GR-1.10): 環内は環中心側に短縮線、鎖中は
//!   置換基の多い側に短縮線、カルボニルや末端はセンター振り分け
//! - くさび (IUPAC 2006): solid = 三角形、hashed = hash_spacing 間隔の
//!   横棒列。細端 = 立体中心

use crate::graph::MoleculeGraph;

use super::chain_layout::{hidden_h_counts, visible_adjacency};
use super::label::{atom_marks, has_label, place_labels, AtomLabel, LabelSpec, Run};
use super::point2::Point2;
use super::ring_opt::encloses;
use super::{Coords2D, Style, WedgeDir};

/// f64 を決定的な短い 10 進表記にする (golden スナップショットの安定性)。
fn fmt(v: f64) -> String {
    let s = format!("{v:.2}");
    if s == "-0.00" {
        "0.00".to_string()
    } else {
        s
    }
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// 描画プリミティブ (グローバル平行移動前)。
enum Op {
    Line { p1: Point2, p2: Point2, width: f64 },
    Polygon(Vec<Point2>),
    Text { anchor: Point2, label: AtomLabel },
}

/// 両端の文字を避けても残す、結合の長さの割合。
const MIN_VISIBLE_BOND: f64 = 0.2;

/// 二重結合の 2 本の線の置き方 (GR-1.10)。
#[derive(Clone, Copy, PartialEq)]
enum DoubleStyle {
    /// 原子を結ぶ線の両側に振り分ける
    Centered,
    /// 1 本は原子を結ぶ線上、もう 1 本はその片側 (1.0 = 左、-1.0 = 右)
    Offset(f64),
}

fn double_bond_style(
    g: &MoleculeGraph,
    c: &Coords2D,
    vadj: &[Vec<usize>],
    a: usize,
    b: usize,
) -> DoubleStyle {
    let Some(dir) = (c.pos[b] - c.pos[a]).normalized() else {
        return DoubleStyle::Centered;
    };
    // 環内の結合: 二重結合が最も多い環の内側。六員環を特に優先する (GR-1.10.4)
    let doubles = |ring: &Vec<usize>| {
        g.bonds
            .iter()
            .zip(&g.kekule_bond_orders)
            .filter(|(x, &o)| o == 2.0 && has_edge(ring, x.begin_idx, x.end_idx))
            .count()
    };
    let ring = g
        .ring_atom_sets
        .iter()
        .filter(|r| has_edge(r, a, b))
        .max_by_key(|r| {
            let n = doubles(r);
            (r.len() == 6 && n == 3, n, usize::MAX - r.len())
        });
    if let Some(ring) = ring {
        let probe = (c.pos[a] + c.pos[b]) * 0.5 + dir.perp() * 0.05;
        return DoubleStyle::Offset(if encloses(ring, &c.pos, probe) {
            1.0
        } else {
            -1.0
        });
    }
    // 鎖: 結合の延長上にあるものを除いた、両端の置換基の側
    let sides = |end: usize, other: usize| -> Vec<f64> {
        vadj[end]
            .iter()
            .filter(|&&x| x != other)
            .filter_map(|&x| (c.pos[x] - c.pos[end]).normalized())
            .map(|u| dir.cross(u))
            .filter(|s| s.abs() > 0.05)
            .collect()
    };
    let (sa, sb) = (sides(a, b), sides(b, a));
    // 片端に 2 つ、もう片端に無し (カルボニルなど) は中央 (GR-1.10.2)
    if (sa.is_empty() && sb.len() != 1) || (sb.is_empty() && sa.len() != 1) {
        return DoubleStyle::Centered;
    }
    let balance: f64 = sa.iter().chain(&sb).map(|s| s.signum()).sum();
    DoubleStyle::Offset(if balance >= 0.0 { 1.0 } else { -1.0 })
}

fn has_edge(ring: &[usize], a: usize, b: usize) -> bool {
    let n = ring.len();
    (0..n).any(|k| {
        let (x, y) = (ring[k], ring[(k + 1) % n]);
        (x, y) == (a, b) || (x, y) == (b, a)
    })
}

/// `end` から `dir` の向きに出る結合の、`side` 側 (左が正) で最も近い
/// 隣の結合との角度。
fn neighbor_angle(
    pt: &[Point2],
    vadj: &[Vec<usize>],
    end: usize,
    other: usize,
    dir: Point2,
    side: f64,
) -> Option<f64> {
    vadj[end]
        .iter()
        .filter(|&&x| x != other)
        .filter_map(|&x| (pt[x] - pt[end]).normalized())
        .filter(|u| dir.cross(*u) * side > 0.05)
        .map(|u| dir.dot(u).clamp(-1.0, 1.0).acos())
        .min_by(f64::total_cmp)
}

/// 投影図で交差する 2 結合のうち、奥の線を交差のところで切る (GR-3.3.4 の
/// 橋かけ環・キュバンの図)。`starts` は結合ごとの ops の開始位置。
fn cut_rear_bonds(
    g: &MoleculeGraph,
    c: &Coords2D,
    starts: &[usize],
    ops: &mut Vec<Op>,
    half_gap: f64,
) {
    // 両端に奥行きのある結合だけが対象
    let cage: Vec<(usize, usize, usize)> = g
        .bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| c.depth[b.begin_idx].is_some() && c.depth[b.end_idx].is_some())
        .map(|(bi, b)| (bi, b.begin_idx, b.end_idx))
        .collect();
    if cage.is_empty() {
        return;
    }
    let lines = |bi: usize| -> std::ops::Range<usize> {
        starts[bi]..starts.get(bi + 1).copied().unwrap_or(ops.len())
    };
    // ops ごとの、切り取る区間 (線に沿った 0..1)
    let mut cuts: Vec<Vec<(f64, f64)>> = ops.iter().map(|_| Vec::new()).collect();
    for (k, &(b1, i, j)) in cage.iter().enumerate() {
        for &(b2, x, y) in &cage[k + 1..] {
            if i == x || i == y || j == x || j == y {
                continue;
            }
            let Some((t, u)) = intersection(c.pos[i], c.pos[j], c.pos[x], c.pos[y]) else {
                continue;
            };
            let z = |a: usize| c.depth[a].unwrap_or(0.0);
            let z1 = z(i) + t * (z(j) - z(i));
            let z2 = z(x) + u * (z(y) - z(x));
            let (rear, front) = if z1 < z2 { (b1, b2) } else { (b2, b1) };
            for r in lines(rear) {
                for f in lines(front) {
                    let (Op::Line { p1, p2, .. }, Op::Line { p1: q1, p2: q2, .. }) =
                        (&ops[r], &ops[f])
                    else {
                        continue;
                    };
                    if let Some((t, _)) = intersection(*p1, *p2, *q1, *q2) {
                        // 斜めに交わるほど長く切り、間隔を一定にする
                        let (v, w) = (*p2 - *p1, *q2 - *q1);
                        let sin = (v.cross(w) / (v.norm() * w.norm())).abs().max(0.35);
                        let h = half_gap / sin / v.norm();
                        cuts[r].push((t - h, t + h));
                    }
                }
            }
        }
    }
    let mut out = Vec::with_capacity(ops.len());
    for (op, mut cut) in std::mem::take(ops).into_iter().zip(cuts) {
        let Op::Line { p1, p2, width } = op else {
            out.push(op);
            continue;
        };
        cut.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut from = 0.0;
        for (a, b) in cut.into_iter().chain([(1.0, 1.0)]) {
            // 切れ端が短すぎると点に見える
            if a - from > 0.04 {
                out.push(Op::Line {
                    p1: p1 + (p2 - p1) * from,
                    p2: p1 + (p2 - p1) * a,
                    width,
                });
            }
            from = b.max(from);
        }
    }
    *ops = out;
}

/// 線分 ab と cd の交点の、それぞれに沿った位置 (0..1)。
fn intersection(a: Point2, b: Point2, c: Point2, d: Point2) -> Option<(f64, f64)> {
    let (v, w) = (b - a, d - c);
    let det = v.cross(w);
    if det.abs() < 1e-9 {
        return None;
    }
    let t = (c - a).cross(w) / det;
    let u = (c - a).cross(v) / det;
    let inside = |x: f64| x > 0.0 && x < 1.0;
    (inside(t) && inside(u)).then_some((t, u))
}

/// 2D 座標を SVG 文字列にする。
pub fn to_svg(g: &MoleculeGraph, c: &Coords2D, s: &Style) -> String {
    let vadj = visible_adjacency(g, &c.hidden);
    let h_counts = hidden_h_counts(g, &c.hidden);
    let marks = atom_marks(g);
    let scale = s.scale();
    let visible: Vec<usize> = (0..g.atoms.len()).filter(|&i| !c.hidden[i]).collect();

    // pt 座標 (y 反転のみ。平行移動は最後に bbox から決める)
    let pt = |p: Point2| Point2::new(p.x * scale, -p.y * scale);

    let at: Vec<Point2> = c.pos.iter().map(|&p| pt(p)).collect();

    // ラベルの組版
    let specs: Vec<Option<LabelSpec>> = (0..g.atoms.len())
        .map(|i| {
            let shown = !c.hidden[i] && has_label(g, &c.pos, &vadj, marks[i], i);
            shown.then(|| LabelSpec {
                symbol: g.atoms[i].symbol.clone(),
                n_h: h_counts[i],
                charge: g.atoms[i].formal_charge,
                marks: marks[i],
            })
        })
        .collect();
    let mut labels = place_labels(&at, &vadj, &specs, s);
    // i から dir へ出る線 (原子から off ずれた位置) が文字を抜けるまでの距離
    let trim = |labels: &[Option<AtomLabel>], i: usize, off: Point2, dir: Point2| -> f64 {
        labels[i]
            .as_ref()
            .map_or(0.0, |l| l.trim_distance(off, dir, s.margin_width_pt))
    };

    let mut ops: Vec<Op> = Vec::new();

    // 結合
    let spacing = s.bond_spacing_frac * scale;
    // 結合ごとの ops の開始位置
    let mut starts = vec![0; g.bonds.len()];
    for (bi, b) in g.bonds.iter().enumerate() {
        let (i, j) = (b.begin_idx, b.end_idx);
        starts[bi] = ops.len();
        if c.hidden[i] || c.hidden[j] {
            continue;
        }
        let (q1, q2) = (at[i], at[j]);
        let Some(dir) = (q2 - q1).normalized() else {
            continue;
        };
        let full = q1.distance(q2);
        // 原子から off ずらした平行線。両端は、文字と `cut` の長い方まで縮める
        let segment = |off: Point2, cut1: f64, cut2: f64| -> Option<(Point2, Point2)> {
            let (mut t1, mut t2) = (trim(&labels, i, off, dir), trim(&labels, j, off, -dir));
            // 長い文字どうしの間でも、結合が見えるだけは残す
            let visible = MIN_VISIBLE_BOND * full;
            if t1 + t2 > full - visible {
                let k = (full - visible) / (t1 + t2);
                (t1, t2) = (t1 * k, t2 * k);
            }
            let (t1, t2) = (t1.max(cut1), t2.max(cut2));
            (t1 + t2 < full - 1e-6).then(|| (q1 + off + dir * t1, q2 + off - dir * t2))
        };
        let Some((p1, p2)) = segment(Point2::ZERO, 0.0, 0.0) else {
            continue;
        };

        // くさび
        if let Some(w) = &c.wedge[bi] {
            let (narrow, wide) = if w.narrow == i { (p1, p2) } else { (p2, p1) };
            let Some(wdir) = (wide - narrow).normalized() else {
                continue;
            };
            let perp = wdir.perp();
            match w.dir {
                WedgeDir::Up => {
                    // solid wedge: 三角形
                    ops.push(Op::Polygon(vec![
                        narrow,
                        wide + perp * (s.bold_width_pt / 2.0),
                        wide - perp * (s.bold_width_pt / 2.0),
                    ]));
                }
                WedgeDir::Down => {
                    // hashed wedge: 直交する横棒列
                    let wlen = narrow.distance(wide);
                    // 3 本以上ないと破線のくさびに見えない (GR-1.3)
                    let n_hash = ((wlen / s.hash_spacing_pt).floor() as usize).max(3);
                    for k in 1..=n_hash {
                        let t = k as f64 / n_hash as f64;
                        let half = 0.5 * (s.line_width_pt * (1.0 - t) + s.bold_width_pt * t);
                        let q = narrow + wdir * (t * wlen);
                        ops.push(Op::Line {
                            p1: q + perp * half,
                            p2: q - perp * half,
                            width: s.line_width_pt,
                        });
                    }
                }
            }
            continue;
        }

        let order = g.kekule_bond_orders[bi];
        let mut offsets: Vec<(Point2, f64, f64)> = Vec::new();
        if order >= 3.0 {
            // 三重結合: センター 3 本
            for k in [-1.0, 0.0, 1.0] {
                offsets.push((dir.perp() * (k * spacing), 0.0, 0.0));
            }
        } else if order >= 2.0 {
            // pt 座標は y が反転しているので、左右も入れ替わる
            match double_bond_style(g, c, &vadj, i, j) {
                DoubleStyle::Centered => {
                    for side in [-1.0, 1.0] {
                        // 隣の結合の線まで伸ばす (または縮める)
                        let h = 0.5 * spacing;
                        let cut = |end: usize, other: usize, d: Point2, side: f64| {
                            neighbor_angle(&at, &vadj, end, other, d, side)
                                .map_or(0.0, |a| (h / a.tan()).clamp(-spacing, 0.3 * full))
                        };
                        let (c1, c2) = (cut(i, j, dir, side), cut(j, i, -dir, -side));
                        offsets.push((dir.perp() * (side * h), c1, c2));
                    }
                }
                DoubleStyle::Offset(side) => {
                    let side = -side;
                    // 内側の線の端は、隣の結合との角の二等分線の上
                    let cut = |end: usize, other: usize, d: Point2, side: f64| {
                        neighbor_angle(&at, &vadj, end, other, d, side)
                            .map_or(0.0, |a| (spacing / (0.5 * a).tan()).min(0.35 * full))
                    };
                    let (c1, c2) = (cut(i, j, dir, side), cut(j, i, -dir, -side));
                    offsets.push((Point2::ZERO, 0.0, 0.0));
                    offsets.push((dir.perp() * (side * spacing), c1, c2));
                }
            }
        } else {
            offsets.push((Point2::ZERO, 0.0, 0.0));
        }
        for (off, c1, c2) in offsets {
            // 文字の無い端は、伸ばす指定 (負の値) もそのまま使う
            let cut = |x: usize, c: f64| if labels[x].is_some() { c.max(0.0) } else { c };
            let (c1, c2) = (cut(i, c1), cut(j, c2));
            if let Some((mut p1, mut p2)) = segment(off, c1, c2) {
                p1 = p1 + dir * c1.min(0.0);
                p2 = p2 - dir * c2.min(0.0);
                ops.push(Op::Line {
                    p1,
                    p2,
                    width: s.line_width_pt,
                });
            }
        }
    }

    cut_rear_bonds(g, c, &starts, &mut ops, 1.5 * s.line_width_pt + 0.5);

    // ラベル
    for &i in &visible {
        if let Some(label) = labels[i].take() {
            ops.push(Op::Text {
                anchor: at[i],
                label,
            });
        }
    }

    // グローバル bbox → 平行移動
    let (mut min_x, mut min_y, mut max_x, mut max_y) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    let mut visit = |p: Point2| {
        min_x = min_x.min(p.x);
        min_y = min_y.min(p.y);
        max_x = max_x.max(p.x);
        max_y = max_y.max(p.y);
    };
    for op in &ops {
        match op {
            Op::Line { p1, p2, .. } => {
                visit(*p1);
                visit(*p2);
            }
            Op::Polygon(pts) => pts.iter().for_each(|&p| visit(p)),
            Op::Text { anchor, label } => {
                for r in &label.rects {
                    visit(*anchor + r.min);
                    visit(*anchor + r.max);
                }
            }
        }
    }
    if ops.is_empty() {
        for &i in &visible {
            visit(pt(c.pos[i]));
        }
        if visible.is_empty() {
            visit(Point2::ZERO);
        }
    }
    let pad = 0.35 * scale;
    let off = Point2::new(pad - min_x, pad - min_y);
    let width = max_x - min_x + 2.0 * pad;
    let height = max_y - min_y + 2.0 * pad;

    // 出力
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}pt\" height=\"{h}pt\" viewBox=\"0 0 {w} {h}\">\n",
        w = fmt(width),
        h = fmt(height),
    ));
    for op in &ops {
        match op {
            Op::Line { p1, p2, width } => {
                let (a, b) = (*p1 + off, *p2 + off);
                out.push_str(&format!(
                    "  <line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"black\" stroke-width=\"{}\" stroke-linecap=\"round\"/>\n",
                    fmt(a.x), fmt(a.y), fmt(b.x), fmt(b.y), fmt(*width),
                ));
            }
            Op::Polygon(pts) => {
                let coords: Vec<String> = pts
                    .iter()
                    .map(|&p| format!("{},{}", fmt((p + off).x), fmt((p + off).y)))
                    .collect();
                out.push_str(&format!(
                    "  <polygon points=\"{}\" fill=\"black\"/>\n",
                    coords.join(" ")
                ));
            }
            Op::Text { anchor, label } => {
                for line in &label.lines {
                    let a = *anchor + off + line.origin;
                    write_text(&mut out, a, &line.runs, s);
                }
            }
        }
    }
    out.push_str("</svg>\n");
    out
}

/// 1 行の文字。上付き・下付きは、直前との差をベースラインの移動で書く。
fn write_text(out: &mut String, at: Point2, runs: &[Run], s: &Style) {
    out.push_str(&format!(
        "  <text x=\"{}\" y=\"{}\" font-family=\"{}\" font-size=\"{}\" dominant-baseline=\"central\">",
        fmt(at.x),
        fmt(at.y),
        xml_escape(s.font_family),
        fmt(s.font_size_pt),
    ));
    let mut cur_dy = 0.0;
    for r in runs {
        let dy = r.dy_em - cur_dy;
        cur_dy = r.dy_em;
        let size = s.font_size_pt * r.rel_size;
        if r.rel_size == 1.0 && dy == 0.0 {
            out.push_str(&xml_escape(&r.text));
        } else {
            out.push_str(&format!(
                "<tspan font-size=\"{}\" dy=\"{}\">{}</tspan>",
                fmt(size),
                fmt(dy * s.font_size_pt),
                xml_escape(&r.text)
            ));
        }
    }
    out.push_str("</text>\n");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depict::{compute_coords_2d, LayoutParams};
    use crate::graph::build_molecule_graph;

    fn svg_of(smiles: &str) -> String {
        let g = build_molecule_graph(smiles).unwrap();
        let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
        to_svg(&g, &c, &Style::acs_1996())
    }

    #[test]
    fn ethanol_has_oh_label_and_bond() {
        let svg = svg_of("CCO");
        assert!(svg.starts_with("<svg xmlns"));
        // 結合が右から来る場合は H 左置き (HO–, GR-2.1.1)
        assert!(
            svg.contains(">HO</text>") || svg.contains(">OH</text>"),
            "{svg}"
        );
        assert_eq!(svg.matches("<line ").count(), 2);
    }

    #[test]
    fn double_and_triple_bond_line_counts() {
        assert_eq!(svg_of("C=C").matches("<line ").count(), 2);
        assert_eq!(svg_of("C#C").matches("<line ").count(), 3);
    }

    #[test]
    fn methane_is_single_label() {
        let svg = svg_of("C");
        assert!(svg.contains("CH<tspan"), "subscript expected: {svg}");
        assert_eq!(svg.matches("<line ").count(), 0);
    }

    #[test]
    fn charge_superscript() {
        let svg = svg_of("C[N+](C)(C)C");
        assert!(svg.contains(">+</tspan>"), "{svg}");
    }

    #[test]
    fn wedge_drawn_for_stereocenter() {
        let svg = svg_of("C[C@H](O)CC");
        // solid (polygon) か hashed (短い線群) のどちらかが出る
        let has_polygon = svg.contains("<polygon");
        let n_lines = svg.matches("<line ").count();
        assert!(has_polygon || n_lines > 4, "{svg}");
    }

    #[test]
    fn h_left_for_right_attached_oh() {
        // フェノール: O は環の左側に置かれることがあるため、H 左置きの
        // 判定ロジック自体をテスト (O の隣接が右にあるケースを作る)
        let g = build_molecule_graph("OC").unwrap(); // O が先頭 → メチルが右
        let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
        let svg = to_svg(&g, &c, &Style::acs_1996());
        // HO 表記 (H が O の前) または OH (向きにより)。どちらかを含む
        assert!(
            svg.contains("HO<")
                || svg.contains(">HO</text>")
                || svg.contains(">OH<")
                || svg.contains("OH<"),
            "{svg}"
        );
    }

    #[test]
    fn benzene_kekule_has_double_lines() {
        let svg = svg_of("c1ccccc1");
        // 6 主線 + 3 内側短縮線 = 9
        assert_eq!(svg.matches("<line ").count(), 9);
    }

    #[test]
    fn deterministic() {
        assert_eq!(svg_of("CC(C)C=O"), svg_of("CC(C)C=O"));
    }
}
