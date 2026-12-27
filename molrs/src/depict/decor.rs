//! 分子グラフに無い情報の描き込み (CXSMILES 用)。
//!
//! R 基のラベル、結合点の波線、繰り返し単位の括弧、配位結合の矢印など。
//! 何を描くかは [`cx`](super::cx) が決め、ここでは図の座標 (pt、y は下向き) で描く。

use std::collections::{BTreeMap, BTreeSet};

use crate::cxsmiles::BracketStyle;
use crate::graph::MoleculeGraph;

use super::alias::{Alias, Script};
use super::label::{free_text, AtomLabel, Rect};
use super::point2::Point2;
use super::svg::Op;
use super::Style;

/// 小さい注記の大きさ (フォントサイズ比)。
const NOTE_SIZE: f64 = 0.65;

/// 結合の特別な描き方。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BondLook {
    /// 波線 (立体が不明)
    Wavy,
    /// 配位結合の矢印。値は受容側の原子
    Dative(usize),
    /// 水素結合の点線
    Hydrogen,
}

/// 括弧でくくる原子と添え字。
#[derive(Debug, Clone, Default)]
pub(crate) struct Bracket {
    pub atoms: Vec<usize>,
    pub sub: String,
    pub sup: String,
    pub style: Option<BracketStyle>,
}

/// 書き加えるもの。原子と結合の番号は [`MoleculeGraph`] のもの。
#[derive(Debug, Clone, Default)]
pub(crate) struct Decor {
    pub aliases: BTreeMap<usize, Alias>,
    /// 記号を書かない原子 (位置可変結合の端、結合点)
    pub blank: BTreeSet<usize>,
    pub radicals: BTreeMap<usize, u8>,
    pub bonds: BTreeMap<usize, BondLook>,
    /// 結合点の原子と、2 つ以上あるときの番号
    pub attachments: Vec<(usize, String)>,
    pub brackets: Vec<Bracket>,
    /// 結合先の候補に付ける丸
    pub candidates: BTreeSet<usize>,
    /// 点線でつなぐ 2 原子
    pub dotted: Vec<(usize, usize)>,
    /// 原子の近くに書く文字
    pub notes: Vec<(usize, String)>,
    /// 原子団のそばに書く文字
    pub group_notes: Vec<(Vec<usize>, String)>,
    /// 反応の矢印 (レイアウト座標)
    pub arrows: Vec<(Point2, Point2)>,
    /// 反応の + (レイアウト座標)
    pub pluses: Vec<Point2>,
}

/// 描き込む先の図。
pub(crate) struct Canvas<'a> {
    pub g: &'a MoleculeGraph,
    pub at: &'a [Point2],
    pub hidden: &'a [bool],
    /// 原子ごとの文字の矩形 (原子からの相対)
    pub boxes: &'a [Vec<Rect>],
    pub scale: f64,
    pub style: &'a Style,
}

impl BondLook {
    /// p1 から p2 への結合。`forward` なら矢印は p2 を指す。
    pub fn draw(&self, ops: &mut Vec<Op>, p1: Point2, p2: Point2, forward: bool, s: &Style) {
        let width = s.line_width_pt;
        match self {
            BondLook::Wavy => {
                let step = 0.14 * s.scale();
                ops.push(wave(p1, p2, step, 0.09 * s.scale(), width));
            }
            BondLook::Dative(_) => {
                let (from, to) = if forward { (p1, p2) } else { (p2, p1) };
                arrow(ops, from, to, 0.32 * s.scale(), width);
            }
            BondLook::Hydrogen => dashes(ops, p1, p2, 0.12 * s.scale(), width),
        }
    }
}

/// 半波長がおよそ `step` の波線。両端は線の上に載る。
fn wave(a: Point2, b: Point2, step: f64, height: f64, width: f64) -> Op {
    let d = b - a;
    let halves = (d.norm() / step).round().max(2.0);
    let side = d.normalized().unwrap_or(Point2::ZERO).perp() * height;
    let n = 6 * halves as usize;
    let pts = (0..=n).map(|k| {
        let t = k as f64 / n as f64;
        a + d * t + side * (std::f64::consts::PI * halves * t).sin()
    });
    Op::Path {
        pts: pts.collect(),
        width,
    }
}

fn dashes(ops: &mut Vec<Op>, a: Point2, b: Point2, step: f64, width: f64) {
    let n = ((a.distance(b) / step).round() as usize).max(3) | 1;
    for k in (0..n).step_by(2) {
        let at = |k: usize| a + (b - a) * (k as f64 / n as f64);
        ops.push(Op::Line {
            p1: at(k),
            p2: at(k + 1),
            width,
        });
    }
}

fn arrow(ops: &mut Vec<Op>, from: Point2, to: Point2, head: f64, width: f64) {
    let Some(u) = (to - from).normalized() else {
        return;
    };
    let head = head.min(0.6 * from.distance(to));
    let neck = to - u * head;
    ops.push(Op::Line {
        p1: from,
        p2: neck,
        width,
    });
    let side = u.perp() * (0.38 * head);
    ops.push(Op::Polygon(vec![to, neck + side, neck - side]));
}

/// 括弧 1 つ。`at` を通り `inward` を向き、`up` 方向へ lo..hi の長さ。
fn bracket(
    style: BracketStyle,
    at: Point2,
    inward: Point2,
    up: Point2,
    (lo, hi): (f64, f64),
    depth: f64,
) -> Vec<Point2> {
    let p = |x: f64, y: f64| at + inward * x + up * y;
    let mid = 0.5 * (lo + hi);
    match style {
        BracketStyle::Square => vec![p(depth, lo), p(0.0, lo), p(0.0, hi), p(depth, hi)],
        BracketStyle::Chevrons => vec![p(depth, lo), p(0.0, mid), p(depth, hi)],
        BracketStyle::Round => (0..=16)
            .map(|k| {
                let t = f64::from(k) / 8.0 - 1.0;
                p(depth * t.powi(4), mid + 0.5 * (hi - lo) * t)
            })
            .collect(),
        BracketStyle::Braces => {
            let h = 0.5 * depth;
            let q = depth.min(0.2 * (hi - lo));
            vec![
                p(depth, lo),
                p(h, lo + 0.4 * q),
                p(h, mid - q),
                p(0.0, mid),
                p(h, mid + q),
                p(h, hi - 0.4 * q),
                p(depth, hi),
            ]
        }
    }
}

/// 図形と文字の重なりの多さ。
fn crowding(ops: &[Op], rects: &[Rect]) -> f64 {
    let hit = |a: Point2, b: Point2| {
        let c = rects.iter().filter_map(|r| r.clip(a, b));
        c.map(|(t0, t1)| 1.0 + (t1 - t0) * a.distance(b) * 0.1)
            .sum::<f64>()
    };
    ops.iter()
        .map(|op| match op {
            Op::Line { p1, p2, .. } => hit(*p1, *p2),
            Op::Polygon(pts) => (0..pts.len())
                .map(|k| hit(pts[k], pts[(k + 1) % pts.len()]))
                .sum(),
            Op::Path { pts, .. } => pts.windows(2).map(|w| hit(w[0], w[1])).sum(),
            Op::Circle { center, radius, .. } => {
                let at = |k: u32| {
                    let t = f64::from(k) * std::f64::consts::TAU / 24.0;
                    *center + Point2::new(t.cos(), t.sin()) * *radius
                };
                (0..24).map(|k| hit(at(k), at(k + 1))).sum()
            }
            Op::Text { anchor, label } => {
                let boxes = label.rects.iter().map(|r| r.moved(*anchor));
                boxes
                    .map(|b| rects.iter().filter(|r| r.overlaps(b)).count() as f64 * 3.0)
                    .sum()
            }
        })
        .sum()
}

/// 候補のうち、最も空いている位置に文字を置く。先に挙げた位置ほど優先する。
fn place_note(
    ops: &mut Vec<Op>,
    parts: &[(String, Script)],
    size: f64,
    style: &Style,
    spots: impl IntoIterator<Item = Point2>,
) {
    let label = free_text(parts, size, style);
    let cost = |p: Point2| {
        let rects: Vec<Rect> = label
            .rects
            .iter()
            .map(|r| r.moved(p).inflated(0.6))
            .collect();
        crowding(ops, &rects)
    };
    let best = spots
        .into_iter()
        .enumerate()
        .map(|(k, p)| (cost(p) + 0.02 * k as f64, p))
        .min_by(|a, b| a.0.total_cmp(&b.0));
    if let Some((_, anchor)) = best {
        ops.push(Op::Text { anchor, label });
    }
}

fn label_half_width(label: &AtomLabel) -> f64 {
    label.rects.iter().map(|r| r.max.x).fold(0.0, f64::max)
}

fn plain(text: &str) -> Vec<(String, Script)> {
    vec![(text.to_string(), Script::Normal)]
}

impl Canvas<'_> {
    fn neighbors(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        let shown = |j: &usize| !self.hidden[*j];
        self.g.adjacency[i].iter().copied().filter(shown)
    }

    /// 原子から `dir` へ、文字を抜けるまでの距離。
    fn reach(&self, i: usize, dir: Point2) -> f64 {
        let far = self.scale * 20.0;
        let hits = self.boxes[i]
            .iter()
            .filter_map(|r| r.clip(Point2::ZERO, dir * far));
        hits.map(|(_, t)| t * far).fold(0.0, f64::max)
    }

    /// 原子とその文字の、`axis` 方向の範囲。
    fn extent(&self, atoms: &[usize], axis: Point2) -> (f64, f64) {
        let mut range = (f64::MAX, f64::MIN);
        for &i in atoms {
            let corners = self.boxes[i].iter().flat_map(|r| {
                let (a, b) = (r.min, r.max);
                [a, b, Point2::new(a.x, b.y), Point2::new(b.x, a.y)]
            });
            for p in corners.chain([Point2::ZERO]) {
                let v = (self.at[i] + p).dot(axis);
                range = (range.0.min(v), range.1.max(v));
            }
        }
        range
    }
}

impl Decor {
    pub fn draw(&self, c: &Canvas, ops: &mut Vec<Op>) {
        let width = c.style.line_width_pt;
        for &(a, b) in &self.dotted {
            let Some(u) = (c.at[b] - c.at[a]).normalized() else {
                continue;
            };
            let end = c.at[b] - u * (c.reach(b, -u) + c.style.margin_width_pt);
            dashes(ops, c.at[a], end, 0.12 * c.scale, width);
        }
        for &i in &self.candidates {
            // 文字のある原子は文字の脇に、無ければ頂点に重ねる
            let r = 0.09 * c.scale;
            let away = c.neighbors(i).fold(Point2::ZERO, |s, j| {
                s - (c.at[j] - c.at[i]).normalized().unwrap_or(Point2::ZERO)
            });
            let dir = away.normalized().unwrap_or(Point2::new(0.0, -1.0));
            let gap = if c.boxes[i].is_empty() {
                r
            } else {
                c.reach(i, dir) + 1.5 * r
            };
            let o = c.at[i] + dir * gap;
            let turn = |k: i32| Point2::from_angle(f64::from(k) * std::f64::consts::TAU / 16.0);
            ops.push(Op::Path {
                pts: (0..=16).map(|k| o + turn(k) * r).collect(),
                width,
            });
        }
        for (i, number) in &self.attachments {
            self.attachment(c, ops, *i, number);
        }
        for (from, to) in &self.arrows {
            let at = |p: &Point2| Point2::new(p.x, -p.y) * c.scale;
            arrow(ops, at(from), at(to), 0.45 * c.scale, 1.3 * width);
        }
        for p in &self.pluses {
            ops.push(Op::Text {
                anchor: Point2::new(p.x, -p.y) * c.scale,
                label: free_text(&plain("+"), 1.2, c.style),
            });
        }
        self.draw_brackets(c, ops);
        for (atoms, text) in &self.group_notes {
            if atoms.is_empty() {
                continue;
            }
            let label = free_text(&plain(text), NOTE_SIZE + 0.1, c.style);
            let w = label_half_width(&label);
            let (left, right) = c.extent(atoms, Point2::new(1.0, 0.0));
            let (top, bottom) = c.extent(atoms, Point2::new(0.0, 1.0));
            let (gap, x) = (0.4 * c.scale, 0.5 * (left + right));
            let y = 0.5 * (top + bottom);
            let spots = [0.0, 1.0, 2.0].into_iter().flat_map(|k| {
                let gap = gap * (1.0 + k);
                [
                    Point2::new(right + gap + w, y),
                    Point2::new(x, bottom + gap),
                    Point2::new(x, top - gap),
                    Point2::new(left - gap - w, y),
                    Point2::new(right + gap + w, bottom + gap),
                    Point2::new(right + gap + w, top - gap),
                ]
            });
            place_note(
                ops,
                &plain(text),
                NOTE_SIZE + 0.1,
                c.style,
                spots.collect::<Vec<_>>(),
            );
        }
        for (i, text) in &self.notes {
            let label = free_text(&plain(text), NOTE_SIZE, c.style);
            let w = label_half_width(&label);
            let spots = [0.32, 0.45, 0.6].into_iter().flat_map(|r| {
                (0..16).map(move |k| {
                    let u = Point2::from_angle(f64::from(k) * std::f64::consts::TAU / 16.0);
                    // 文字の幅の分だけ、横へは遠くに置く
                    (
                        u,
                        u * (r * c.scale + c.reach(*i, u)) + Point2::new(u.x * w, 0.0),
                    )
                })
            });
            let spots: Vec<Point2> = spots.map(|(_, p)| c.at[*i] + p).collect();
            place_note(ops, &plain(text), NOTE_SIZE, c.style, spots);
        }
    }

    /// 結合の切れ目を示す、結合に垂直な波線 (GR-1.9)。
    fn attachment(&self, c: &Canvas, ops: &mut Vec<Op>, i: usize, number: &str) {
        let Some(u) = c
            .neighbors(i)
            .next()
            .and_then(|j| (c.at[i] - c.at[j]).normalized())
        else {
            return;
        };
        let half = u.perp() * (0.42 * c.scale);
        let p = c.at[i];
        let line = wave(
            p - half,
            p + half,
            0.14 * c.scale,
            0.08 * c.scale,
            c.style.line_width_pt,
        );
        ops.push(line);
        if !number.is_empty() {
            let spots = [0.45, 0.6].map(|d| p + u * (d * c.scale));
            place_note(ops, &plain(number), NOTE_SIZE, c.style, spots);
        }
    }

    fn draw_brackets(&self, c: &Canvas, ops: &mut Vec<Op>) {
        let crossing: Vec<Vec<(usize, usize)>> = self
            .brackets
            .iter()
            .map(|b| {
                let mut v = Vec::new();
                for &i in &b.atoms {
                    v.extend(
                        c.neighbors(i)
                            .filter(|j| !b.atoms.contains(j))
                            .map(|j| (i, j)),
                    );
                }
                v
            })
            .collect();
        let mut subscripts = Vec::new();
        for (b, cross) in self.brackets.iter().zip(&crossing) {
            if b.atoms.is_empty() {
                continue;
            }
            // 結合を切る位置。隣の括弧も同じ結合を切るなら、自分の側へ寄せる
            let cut = |&(i, j): &(usize, usize)| {
                let (d, len) = (c.at[j] - c.at[i], c.at[i].distance(c.at[j]).max(1e-9));
                let u = d / len;
                let shared = crossing.iter().any(|o| o.contains(&(j, i)));
                let gap = c.style.margin_width_pt;
                let (lo, hi) = (c.reach(i, u) + gap, len - c.reach(j, -u) - gap);
                let want = if shared { 0.36 } else { 0.5 } * len;
                let t = if lo < hi {
                    want.clamp(lo, hi)
                } else {
                    0.5 * (lo + hi)
                };
                (c.at[i] + u * t, u)
            };
            let cuts: Vec<(Point2, Point2)> = cross.iter().map(cut).collect();
            let pad = 0.3 * c.scale;
            // 括弧はなるべく縦に、無理なら横に引く。斜めは最後の手段
            let (x, y) = (Point2::new(1.0, 0.0), Point2::new(0.0, 1.0));
            let along = |axis: Point2, d: Point2| if axis.dot(d) < 0.0 { -axis } else { axis };
            let mut axis = x;
            let mut ends: Option<[f64; 2]> = None;
            match cuts[..] {
                [(p, u), (q, v)] => {
                    let d = (q - p).normalized().unwrap_or(x);
                    // 結合と平行に近い括弧では、結合を切ったように見えない
                    let cuts_both = |a: &Point2| {
                        u.dot(-*a) > 0.4 && v.dot(*a) > 0.4 && (q - p).dot(*a) > 0.4 * c.scale
                    };
                    let choices = [along(x, d), along(y, d), d];
                    if let Some(a) = choices.into_iter().find(cuts_both) {
                        axis = a;
                        ends = Some([p.dot(a), q.dot(a)]);
                    }
                }
                [(p, u)] => {
                    let a = if u.x.abs() > 0.4 { x } else { y };
                    axis = along(a, -u);
                    let far = c.extent(&b.atoms, axis).1 + pad;
                    ends = Some([p.dot(axis), far]);
                }
                _ => {}
            }
            // 右 (縦向きなら下) を閉じ括弧にする
            if axis.x < -1e-6 || (axis.x.abs() <= 1e-6 && axis.y < 0.0) {
                axis = -axis;
                ends = ends.map(|[a, b]| [-b, -a]);
            }
            let (near, far) = c.extent(&b.atoms, axis);
            let shared = cross.iter().any(|&(i, j)| {
                let mut others = crossing.iter();
                others.any(|o| o.contains(&(j, i)))
            });
            let [start, end] = match ends {
                None => [near - pad, far + pad],
                Some(e) if shared => e,
                // 結合より外へはみ出した文字も、外側の原子の手前まで中に入れる
                Some([s, e]) => {
                    let (mut lowest, mut highest) = (s - pad, e + pad);
                    for &(i, j) in cross {
                        let (lo, hi) = c.extent(&[j], axis);
                        if (c.at[j] - c.at[i]).dot(axis) > 0.0 {
                            highest = lo - 1.0;
                        } else {
                            lowest = hi + 1.0;
                        }
                    }
                    [
                        s.min(near - 1.0).max(lowest.min(s)),
                        e.max(far + 1.0).min(highest.max(e)),
                    ]
                }
            };
            // 上下。axis が右向きなら up は下向き (y は下が正)
            let up = Point2::new(-axis.y, axis.x);
            let (lo, hi) = c.extent(&b.atoms, up);
            let (lo, hi) = (lo - pad, hi + pad);
            let style = b.style.unwrap_or(BracketStyle::Round);
            let depth = 0.17 * c.scale;
            for (t, inward) in [(start, axis), (end, -axis)] {
                ops.push(Op::Path {
                    pts: bracket(style, axis * t, inward, up, (lo, hi), depth),
                    width: 1.2 * c.style.line_width_pt,
                });
            }
            subscripts.push((b, axis, up, [start, end], [lo, hi]));
        }
        // 添え字は、括弧を全部描いてから空いている所へ
        for (b, axis, up, [start, end], [lo, hi]) in subscripts {
            let em = c.style.font_size_pt;
            // `y` は近い方の端、`far` は反対の端、`beyond` は端より外の向き
            let mut note = |text: &str, y: f64, far: f64, beyond: f64| {
                if text.is_empty() {
                    return;
                }
                let label = free_text(&plain(text), 0.8, c.style);
                let w = label_half_width(&label);
                let half = axis.x.abs() * w + axis.y.abs() * 0.3 * em;
                let out = 1.2 + half;
                let below = 0.45 * em * axis.x.abs() + (w + 1.0) * axis.y.abs();
                let mut spots = Vec::new();
                for y in [y, far] {
                    let sign = if y == far { -beyond } else { beyond };
                    for (t, side) in [(end, 1.0), (start, -1.0)] {
                        spots.push(axis * (t + side * out) + up * y);
                        spots.push(axis * (t + side * out) + up * (y + sign * 0.3 * em));
                        spots.push(axis * (t - side * half) + up * (y + sign * below));
                        spots.push(axis * (t + side * 1.5 * out) + up * (y + sign * below));
                    }
                }
                place_note(ops, &plain(text), 0.8, c.style, spots);
            };
            note(&b.sub, hi, lo, 1.0);
            note(&b.sup, lo, hi, -1.0);
        }
    }
}
