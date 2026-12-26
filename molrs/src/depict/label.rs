//! 原子ラベルの組版と bbox 推定 (D10)。
//!
//! フォントエンジンなしで Helvetica の AFM 近似文字幅テーブルを使い、
//! ラベル (同位体の質量数 + 元素記号 + Hn 下付き + ラジカルと電荷の上付き、
//! GR-2.1, GR-5) の実寸を見積もる。H は周りの結合を避けて右・左 (HO–, H₂N–)・
//! 上・下のどれかに置く (GR-2.1.6, 2.1.7)。文字の矩形は結合線のクリップ
//! (margin_width) にも使う。

use super::alias::{Alias, Script};
use super::point2::Point2;
use super::Style;
use crate::graph::MoleculeGraph;

/// Helvetica 近似文字幅 (フォントサイズ比)。
fn char_width(c: char) -> f64 {
    match c {
        'i' | 'j' | 'l' => 0.222,
        'I' => 0.278,
        'f' | 't' => 0.278,
        'r' => 0.333,
        'c' | 's' | 'k' | 'v' | 'x' | 'y' | 'z' => 0.5,
        'a' | 'b' | 'd' | 'e' | 'g' | 'h' | 'n' | 'o' | 'p' | 'q' | 'u' => 0.556,
        'w' => 0.722,
        'm' => 0.833,
        '0'..='9' => 0.556,
        '+' | '–' => 0.584,
        '•' => 0.35,
        'A' | 'B' | 'E' | 'K' | 'P' | 'S' | 'V' | 'X' | 'Y' => 0.667,
        'C' | 'D' | 'H' | 'N' | 'R' | 'U' => 0.722,
        'F' | 'T' | 'Z' => 0.611,
        'G' | 'O' | 'Q' => 0.778,
        'L' => 0.556,
        'M' => 0.833,
        'W' => 0.944,
        '\'' => 0.191,
        ',' | '.' | '/' | ':' | ';' | '[' | ']' | ' ' => 0.278,
        '(' | ')' | '-' => 0.333,
        '*' => 0.389,
        '=' | '<' | '>' => 0.584,
        '&' => 0.667,
        '%' => 0.889,
        '?' | '#' | '_' => 0.556,
        '!' => 0.278,
        '~' => 0.584,
        '"' => 0.355,
        _ => 0.6,
    }
}

pub(crate) fn text_width(s: &str) -> f64 {
    s.chars().map(char_width).sum()
}

/// 原子の表示に必要な、[`crate::graph::AtomInfo`] に無い情報。
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct AtomMarks {
    /// 指定された質量数
    pub isotope: Option<u16>,
    /// 不対電子の数
    pub radical: u8,
}

/// 全原子の同位体と不対電子。元の SMILES の記述から求める。
pub(crate) fn atom_marks(g: &MoleculeGraph) -> Vec<AtomMarks> {
    let mut marks = vec![AtomMarks::default(); g.atoms.len()];
    let mut valence = vec![0.0; g.atoms.len()];
    for (b, &order) in g.bonds.iter().zip(&g.kekule_bond_orders) {
        valence[b.begin_idx] += order;
        valence[b.end_idx] += order;
    }
    for (a, gi) in g.parsed.atoms.iter().zip(&g.parser_to_graph) {
        let Some(i) = *gi else { continue };
        marks[i].isotope = a.isotope;
        // 角括弧の無い原子は H で満たされているので、不対電子は無い
        if a.explicit_h.is_some() {
            marks[i].radical =
                unpaired_electrons(&g.atoms[i].symbol, g.atoms[i].formal_charge, valence[i]);
        }
    }
    marks
}

/// 結合が足りない分の電子の数。原子価の決まった非金属だけを扱う。
fn unpaired_electrons(symbol: &str, charge: i8, valence: f64) -> u8 {
    let q = i32::from(charge);
    let allowed: Vec<i32> = match symbol {
        "B" => vec![3 - q],
        "C" | "Si" => vec![4 - q.abs()],
        "N" => vec![3 + q],
        "P" => vec![3 + q, 5 + q],
        "O" => vec![2 + q],
        "S" | "Se" => vec![2 + q, 4 + q, 6 + q],
        "F" | "Cl" | "Br" | "I" => vec![1 + q, 3 + q, 5 + q, 7 + q],
        _ => return 0,
    };
    let v = valence.round() as i32;
    allowed
        .into_iter()
        .find(|&t| t >= v)
        .map_or(0, |t| (t - v).clamp(0, 3) as u8)
}

/// 1 原子のラベルの中身。
#[derive(Debug, Clone, Default)]
pub(crate) struct LabelSpec {
    pub symbol: String,
    pub n_h: u8,
    pub charge: i8,
    pub marks: AtomMarks,
    /// 元素記号と H の代わりに書くラベル
    pub alias: Option<Alias>,
}

/// H を置く側。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum HSide {
    Right,
    Left,
    Below,
    Above,
}

/// ラベルの 1 パーツ (通常 / 下付き / 上付き)。
pub(crate) struct Run {
    pub text: String,
    /// フォントサイズ比 (下付き・上付きは 0.7)
    pub rel_size: f64,
    /// ベースラインシフト (em、正 = 下)
    pub dy_em: f64,
}

/// 原子中心を原点とする矩形 (pt、y は下向き)。
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rect {
    pub min: Point2,
    pub max: Point2,
    /// 角の丸み (O や C は丸いので、斜めの結合をより近くまで描ける)
    pub round: f64,
}

impl Rect {
    pub fn inflated(self, m: f64) -> Rect {
        Rect {
            min: self.min - Point2::new(m, m),
            max: self.max + Point2::new(m, m),
            round: self.round + m,
        }
    }

    pub fn overlaps(self, o: Rect) -> bool {
        self.min.x < o.max.x && o.min.x < self.max.x && self.min.y < o.max.y && o.min.y < self.max.y
    }

    pub fn moved(self, by: Point2) -> Rect {
        Rect {
            min: self.min + by,
            max: self.max + by,
            round: self.round,
        }
    }

    /// p から角の丸い矩形までの距離 (中なら負)。
    fn distance(self, p: Point2) -> f64 {
        let c = (self.min + self.max) * 0.5;
        let half = (self.max - self.min) * 0.5;
        let r = self.round.min(half.x).min(half.y);
        let q = Point2::new(
            (p.x - c.x).abs() - half.x + r,
            (p.y - c.y).abs() - half.y + r,
        );
        Point2::new(q.x.max(0.0), q.y.max(0.0)).norm() + q.x.max(q.y).min(0.0) - r
    }

    /// 半直線のうち、角の丸い矩形の中にある範囲。
    fn ray(self, from: Point2, dir: Point2) -> Option<(f64, f64)> {
        const FAR: f64 = 1e3;
        let (lo, hi) = self.clip(from, from + dir * FAR)?;
        let (lo, hi) = (lo * FAR, hi * FAR);
        let inside = |t: f64| self.distance(from + dir * t) <= 0.0;
        let step = (hi - lo) / 64.0;
        let hits: Vec<f64> = (0..=64)
            .map(|k| lo + step * k as f64)
            .filter(|&t| inside(t))
            .collect();
        let (first, last) = (*hits.first()?, *hits.last()?);
        // 境界を二分法で詰める
        let refine = |mut a: f64, mut b: f64| {
            for _ in 0..20 {
                let m = 0.5 * (a + b);
                if inside(m) {
                    a = m;
                } else {
                    b = m;
                }
            }
            a
        };
        let start = if first <= lo {
            lo
        } else {
            refine(first, first - step)
        };
        let end = if last >= hi {
            hi
        } else {
            refine(last, last + step)
        };
        Some((start, end))
    }

    /// 線分 a-b のうち矩形の中にある範囲 (0..1)。
    pub fn clip(self, a: Point2, b: Point2) -> Option<(f64, f64)> {
        let d = b - a;
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for (p, v, min, max) in [
            (a.x, d.x, self.min.x, self.max.x),
            (a.y, d.y, self.min.y, self.max.y),
        ] {
            if v.abs() < 1e-12 {
                if p <= min || p >= max {
                    return None;
                }
                continue;
            }
            let (t1, t2) = ((min - p) / v, (max - p) / v);
            lo = lo.max(t1.min(t2));
            hi = hi.min(t1.max(t2));
        }
        (lo < hi).then_some((lo, hi))
    }
}

/// ラベルの 1 行。
pub(crate) struct Line {
    pub runs: Vec<Run>,
    /// 左端の x と、行の中心の y (原子中心からの相対 pt)
    pub origin: Point2,
}

/// 組版済みラベル。1 行目が元素記号のある行。
pub(crate) struct AtomLabel {
    pub lines: Vec<Line>,
    /// 文字ごとの矩形
    pub rects: Vec<Rect>,
}

/// 原子にラベルを描くか。炭素は、結合の折れ曲がりで分からないときだけ描く
/// (GR-2.1.2)。
pub(crate) fn has_label(
    g: &MoleculeGraph,
    pos: &[Point2],
    vadj: &[Vec<usize>],
    marks: AtomMarks,
    i: usize,
) -> bool {
    let a = &g.atoms[i];
    if a.symbol != "C" || a.formal_charge != 0 || marks != AtomMarks::default() {
        return true;
    }
    match vadj[i][..] {
        [] => true,
        // エタンなど、結合 1 本だけの分子
        [j] => vadj[j].len() == 1 && g.atoms[j].symbol == "C",
        // 同じ次数の結合が一直線に並ぶと 1 本の結合に見える (アレンの中央)
        [j, k] if !a.in_ring => {
            let order = |x: usize| {
                g.bonds
                    .iter()
                    .position(|b| {
                        (b.begin_idx, b.end_idx) == (i, x) || (b.begin_idx, b.end_idx) == (x, i)
                    })
                    .map(|bi| g.kekule_bond_orders[bi])
            };
            let (u, v) = (pos[j] - pos[i], pos[k] - pos[i]);
            order(j) == order(k) && u.dot(v) < -0.996 * u.norm() * v.norm()
        }
        _ => false,
    }
}

const SUB_SIZE: f64 = 0.7;
const SUB_DY: f64 = 0.25;
const SUP_DY: f64 = -0.4;
/// 電荷などの高さの候補。右上へ出る結合や、上に積んだ H₂ を避けて上げる。
pub(crate) const SUP_LEVELS: [f64; 3] = [SUP_DY, -0.78, -1.0];
/// 大文字の高さの半分 (フォントサイズ比)。
pub(crate) const HALF_CAP: f64 = 0.36;
/// 文字の高さの半分。記号だけの上付きは、大文字より低い。
fn half_height(text: &str) -> f64 {
    if text.chars().all(|c| matches!(c, '–' | '•')) {
        0.17
    } else if text.chars().all(|c| matches!(c, '+' | '–' | '•')) {
        0.25
    } else {
        HALF_CAP
    }
}

/// 上下に積むときの行間 (フォントサイズ比)。
const LINE_STEP: f64 = 0.86;
/// H₂ を電荷のある記号の上に積むときの行間。下付きの 2 が電荷に当たらない。
const LINE_STEP_OVER_SUP: f64 = 1.08;

/// ラベルを組版する。
///
/// `centered` なら 2 文字の元素記号の全体を、そうでなければ結合のある側の
/// 文字 (右置きなら先頭、左置きなら末尾) を原子の位置に合わせる (GR-2.1.5)。
/// 電荷と不対電子は `sup_dy` (em、負 = 上) の高さに置く。
pub(crate) fn build_label(
    spec: &LabelSpec,
    side: HSide,
    centered: bool,
    sup_dy: f64,
    style: &Style,
) -> AtomLabel {
    if let Some(alias) = &spec.alias {
        return build_alias(alias, spec.charge, side, centered, sup_dy, style);
    }
    let fs = style.font_size_pt;
    let run = |text: String, rel: f64, dy: f64| Run {
        text,
        rel_size: rel,
        dy_em: dy,
    };
    let mut hydrogens: Vec<Run> = Vec::new();
    if spec.n_h >= 1 {
        hydrogens.push(run("H".into(), 1.0, 0.0));
        if spec.n_h >= 2 {
            hydrogens.push(run(spec.n_h.to_string(), SUB_SIZE, SUB_DY));
        }
    }
    let (text, mass) = match (spec.symbol.as_str(), spec.marks.isotope) {
        ("H", Some(2)) => ("D", None),
        ("H", Some(3)) => ("T", None),
        (s, m) => (s, m),
    };
    let mut symbol: Vec<Run> = Vec::new();
    symbol.extend(mass.map(|m| run(m.to_string(), SUB_SIZE, SUP_DY)));
    symbol.push(run(text.to_string(), 1.0, 0.0));
    // 点 (不対電子) の直後に電荷 (GR-5.5)
    let mut sup = match spec.marks.radical {
        0 => String::new(),
        1 => "•".to_string(),
        n => format!("{n}•"),
    };
    if spec.charge != 0 {
        if spec.charge.unsigned_abs() > 1 {
            sup.push_str(&spec.charge.unsigned_abs().to_string());
        }
        sup.push(if spec.charge > 0 { '+' } else { '–' });
    }
    let sup = (!sup.is_empty()).then(|| run(sup, SUB_SIZE, sup_dy));

    let width = |r: &Run| text_width(&r.text) * fs * r.rel_size;
    let mut main: Vec<Run> = Vec::new();
    let mut stacked: Vec<Run> = Vec::new();
    // 記号の左端までの幅
    let mut before = 0.0;
    let mass_width = if symbol.len() == 2 {
        width(&symbol[0])
    } else {
        0.0
    };
    match side {
        HSide::Right => {
            main.extend(symbol);
            main.extend(hydrogens);
        }
        HSide::Left => {
            before = hydrogens.iter().map(width).sum();
            main.extend(hydrogens);
            main.extend(symbol);
        }
        HSide::Below | HSide::Above => {
            main.extend(symbol);
            stacked = hydrogens;
        }
    }
    let has_sup = sup.is_some();
    main.extend(sup);
    let anchor = if centered || side == HSide::Below || side == HSide::Above {
        text_width(text) / 2.0
    } else if side == HSide::Left {
        let last = text.chars().last().map_or(0.0, char_width);
        text_width(text) - last / 2.0
    } else {
        text.chars().next().map_or(0.0, char_width) / 2.0
    };

    let mut lines = vec![Line {
        runs: main,
        origin: Point2::new(-(before + mass_width + anchor * fs), 0.0),
    }];
    if !stacked.is_empty() {
        let step = if side == HSide::Below {
            LINE_STEP
        } else if has_sup && spec.n_h >= 2 {
            -LINE_STEP_OVER_SUP
        } else {
            -LINE_STEP
        };
        lines.push(Line {
            runs: stacked,
            origin: Point2::new(-char_width('H') / 2.0 * fs, step * fs),
        });
    }
    let rects = measure(&lines, fs);
    AtomLabel { lines, rects }
}

/// 文字ごとの矩形。
fn measure(lines: &[Line], fs: f64) -> Vec<Rect> {
    let mut rects = Vec::new();
    for l in lines {
        let mut x = l.origin.x;
        for r in &l.runs {
            let w = text_width(&r.text) * fs * r.rel_size;
            let (w, y) = (w, l.origin.y + r.dy_em * fs);
            let h = half_height(&r.text) * fs * r.rel_size;
            // 文字の左右には字送りの余白がある
            let side = 0.06 * fs * r.rel_size;
            let round = matches!(r.text.as_str(), "O" | "C" | "S" | "D" | "Se" | "Cl");
            rects.push(Rect {
                min: Point2::new(x + side, y - h),
                max: Point2::new(x + w - side, y + h),
                round: if round { 0.7 * h } else { 0.0 },
            });
            x += w;
        }
    }
    rects
}

/// ラベルの文字を、通常・下付き・上付きの大きさで並べる。
pub(crate) fn alias_runs(parts: &[(String, Script)]) -> Vec<Run> {
    let run = |(text, script): &(String, Script)| {
        let (rel_size, dy_em) = match script {
            Script::Normal => (1.0, 0.0),
            Script::Sub => (SUB_SIZE, SUB_DY),
            Script::Super => (SUB_SIZE, SUP_DY),
        };
        Run {
            text: text.clone(),
            rel_size,
            dy_em,
        }
    };
    parts.iter().map(run).collect()
}

/// [`build_label`] の、CXSMILES のラベル用。結合する側の端の文字を原子に合わせる。
fn build_alias(
    alias: &Alias,
    charge: i8,
    side: HSide,
    centered: bool,
    sup_dy: f64,
    style: &Style,
) -> AtomLabel {
    let fs = style.font_size_pt;
    let mut runs = alias_runs(match side {
        HSide::Left => &alias.left,
        _ if centered => &alias.written,
        _ => &alias.right,
    });
    let normal = |r: &Run| r.rel_size == 1.0;
    let chosen = if side == HSide::Left {
        runs.iter().rposition(normal)
    } else {
        runs.iter().position(normal)
    };
    let width = |r: &Run| text_width(&r.text) * r.rel_size;
    let k = chosen.unwrap_or(0);
    let before: f64 = runs[..k].iter().map(width).sum();
    let end = |c: Option<char>| c.map_or(0.0, char_width) / 2.0;
    let anchor = runs.get(k).map_or(0.0, |r| {
        if centered && runs.len() <= 2 {
            width(r) / 2.0
        } else if side == HSide::Left {
            width(r) - end(r.text.chars().last())
        } else {
            end(r.text.chars().next())
        }
    });
    if charge != 0 {
        let sign = if charge > 0 { "+" } else { "–" };
        let n = charge.unsigned_abs();
        runs.push(Run {
            text: if n > 1 {
                format!("{n}{sign}")
            } else {
                sign.into()
            },
            rel_size: SUB_SIZE,
            dy_em: sup_dy,
        });
    }
    let lines = vec![Line {
        runs,
        origin: Point2::new(-(before + anchor) * fs, 0.0),
    }];
    let rects = measure(&lines, fs);
    AtomLabel { lines, rects }
}

/// 原子に付かない 1 行の文字。原点は文字の中央。
pub(crate) fn free_text(parts: &[(String, Script)], size: f64, style: &Style) -> AtomLabel {
    let fs = style.font_size_pt;
    let mut runs = alias_runs(parts);
    for r in &mut runs {
        r.rel_size *= size;
        r.dy_em *= size;
    }
    let width: f64 = runs.iter().map(|r| text_width(&r.text) * r.rel_size).sum();
    let lines = vec![Line {
        runs,
        origin: Point2::new(-0.5 * width * fs, 0.0),
    }];
    let rects = measure(&lines, fs);
    AtomLabel { lines, rects }
}

impl AtomLabel {
    /// `from` (原子中心からの相対 pt) から dir へ出る線が、文字と余白を
    /// 抜けるまでの距離。
    pub(crate) fn trim_distance(&self, from: Point2, dir: Point2, margin: f64) -> f64 {
        let mut spans: Vec<(f64, f64)> = self
            .rects
            .iter()
            .filter_map(|r| r.inflated(margin).ray(from, dir))
            .collect();
        spans.sort_by(|a, b| a.0.total_cmp(&b.0));
        // 記号からつながっている文字だけを抜ける
        let mut end = 0.0;
        for (a, b) in spans {
            if a <= end {
                end = b.max(end);
            }
        }
        end
    }
}

/// 全原子のラベルを、互いと結合に重ならない向きで組む。`pt` は図の座標
/// (y は下向き)。
pub(crate) fn place_labels(
    pt: &[Point2],
    vadj: &[Vec<usize>],
    specs: &[Option<LabelSpec>],
    style: &Style,
) -> Vec<Option<AtomLabel>> {
    let bonds: Vec<(usize, usize)> = (0..pt.len())
        .flat_map(|i| {
            vadj[i]
                .iter()
                .filter(move |&&j| j > i)
                .map(move |&j| (i, j))
        })
        .collect();
    let symbol_box = |i: usize| -> Option<Rect> {
        let spec = specs[i].as_ref()?;
        let w = text_width(&spec.symbol) / 2.0 * style.font_size_pt;
        let h = HALF_CAP * style.font_size_pt;
        Some(Rect {
            min: pt[i] - Point2::new(w, h),
            max: pt[i] + Point2::new(w, h),
            round: 0.0,
        })
    };
    let mut placed: Vec<Option<AtomLabel>> = specs.iter().map(|_| None).collect();
    for i in 0..pt.len() {
        let Some(spec) = &specs[i] else { continue };
        let sum = vadj[i].iter().fold(Point2::ZERO, |s, &j| {
            s + (pt[j] - pt[i]).normalized().unwrap_or(Point2::ZERO)
        });
        // 鎖の途中のラベルは、書かれた順のまま読ませる
        let through = spec.alias.is_some() && vadj[i].len() >= 2;
        let mut sides = vec![HSide::Right, HSide::Left];
        // 単独の分子は HCl, H2O, NH3, CH4 と書く
        let acid = matches!(
            spec.symbol.as_str(),
            "O" | "S" | "Se" | "Te" | "F" | "Cl" | "Br" | "I"
        );
        if sum.x > 1e-6 || (vadj[i].is_empty() && acid && spec.charge == 0) {
            sides.reverse();
        }
        if through {
            sides = vec![HSide::Right];
        }
        // 2 行にするのは、両側に結合があるときだけ (GR-2.1.7)
        if spec.n_h > 0 && vadj[i].len() >= 2 {
            let up_free = sum.y >= 0.0;
            sides.extend(if up_free {
                [HSide::Above, HSide::Below]
            } else {
                [HSide::Below, HSide::Above]
            });
        }
        let centered = vadj[i].len() >= 2 && spec.n_h == 0;
        let mut best: Option<(f64, AtomLabel)> = None;
        let has_sup = spec.charge != 0 || spec.marks.radical > 0;
        let choices = sides
            .into_iter()
            .flat_map(|side| SUP_LEVELS.map(|dy| (side, dy)))
            .filter(|&(_, dy)| has_sup || dy == SUP_DY);
        for (side, sup_dy) in choices {
            let label = build_label(spec, side, centered, sup_dy, style);
            let mut cost = 0.0;
            for r in &label.rects {
                let r = r.moved(pt[i]);
                let own = Rect {
                    min: pt[i],
                    max: pt[i],
                    round: 0.0,
                };
                let is_symbol = r.overlaps(own.inflated(0.1));
                for &(a, b) in &bonds {
                    if (a == i || b == i) && is_symbol {
                        continue; // 記号に入る自分の結合は切られる
                    }
                    if let Some((t0, t1)) = r.clip(pt[a], pt[b]) {
                        cost += 0.5 + (t1 - t0);
                    }
                }
                for (k, other) in placed.iter().enumerate() {
                    if k == i {
                        continue;
                    }
                    match other {
                        Some(l) => {
                            let hits = |o: &&Rect| r.overlaps(o.moved(pt[k]));
                            cost += l.rects.iter().filter(hits).count() as f64;
                        }
                        None => {
                            let hit = symbol_box(k).is_some_and(|o| r.overlaps(o));
                            cost += if hit { 1.0 } else { 0.0 };
                        }
                    }
                }
            }
            if best.as_ref().is_none_or(|(c, _)| cost < c - 1e-9) {
                best = Some((cost, label));
            }
        }
        placed[i] = best.map(|(_, l)| l);
    }
    placed
}

/// 近い原子 (結合 2 本以内) のラベルどうしが重なる組の数。
pub(crate) fn crowded_labels(
    pt: &[Point2],
    vadj: &[Vec<usize>],
    labels: &[Option<AtomLabel>],
) -> usize {
    let hit = |i: usize, j: usize| {
        let (Some(a), Some(b)) = (&labels[i], &labels[j]) else {
            return false;
        };
        a.rects.iter().any(|r| {
            let r = r.moved(pt[i] - pt[j]);
            b.rects.iter().any(|&o| r.overlaps(o))
        })
    };
    (0..pt.len())
        .map(|i| {
            let mut near: Vec<usize> = vadj[i].clone();
            near.extend(vadj[i].iter().flat_map(|&j| &vadj[j]));
            near.sort_unstable();
            near.dedup();
            near.into_iter().filter(|&j| j > i && hit(i, j)).count()
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(symbol: &str, n_h: u8, charge: i8) -> LabelSpec {
        LabelSpec {
            symbol: symbol.into(),
            n_h,
            charge,
            ..LabelSpec::default()
        }
    }

    fn texts(l: &AtomLabel) -> Vec<String> {
        l.lines
            .iter()
            .map(|l| l.runs.iter().map(|r| r.text.as_str()).collect())
            .collect()
    }

    #[test]
    fn reversed_labels_keep_the_charge_last() {
        let s = Style::acs_1996();
        let l = build_label(&spec("N", 3, 1), HSide::Left, false, SUP_DY, &s);
        assert_eq!(texts(&l), ["H3N+"]);
        // N の中心が原点に来る
        assert!(l.rects[2].min.x < 0.0 && l.rects[2].max.x > 0.0);
        assert!((l.rects[2].min.x + l.rects[2].max.x).abs() < 1e-9);
    }

    #[test]
    fn hydrogens_can_stack_vertically() {
        let s = Style::acs_1996();
        let l = build_label(&spec("N", 2, 1), HSide::Below, false, SUP_DY, &s);
        assert_eq!(texts(&l), ["N+", "H2"]);
        assert!(l.lines[1].origin.y > 0.0);
    }

    #[test]
    fn isotopes_and_radicals() {
        let s = Style::acs_1996();
        let mut c = spec("C", 3, 0);
        c.marks.isotope = Some(13);
        assert_eq!(
            texts(&build_label(&c, HSide::Right, false, SUP_DY, &s)),
            ["13CH3"]
        );
        let mut d = spec("H", 0, 0);
        d.marks.isotope = Some(2);
        assert_eq!(
            texts(&build_label(&d, HSide::Right, false, SUP_DY, &s)),
            ["D"]
        );
        let mut r = spec("O", 0, -1);
        r.marks.radical = 1;
        assert_eq!(
            texts(&build_label(&r, HSide::Right, false, SUP_DY, &s)),
            ["O•–"]
        );
    }

    #[test]
    fn unpaired_electron_counts() {
        assert_eq!(unpaired_electrons("C", 0, 3.0), 1);
        assert_eq!(unpaired_electrons("C", 0, 2.0), 2);
        assert_eq!(unpaired_electrons("C", -1, 3.0), 0); // [C-]#[O+]
        assert_eq!(unpaired_electrons("O", 0, 1.0), 1);
        assert_eq!(unpaired_electrons("N", 1, 4.0), 0);
        assert_eq!(unpaired_electrons("S", 0, 6.0), 0);
        assert_eq!(unpaired_electrons("Fe", 2, 0.0), 0);
    }

    #[test]
    fn bonds_stop_just_outside_the_letters() {
        let s = Style::acs_1996();
        let l = build_label(&spec("O", 1, 0), HSide::Right, false, SUP_DY, &s);
        let trim = |x: f64, y: f64| l.trim_distance(Point2::ZERO, Point2::new(x, y), 1.6);
        assert!((trim(0.0, 1.0) - (0.36 * 10.0 + 1.6)).abs() < 1e-9);
        assert!((trim(-1.0, 0.0) - (0.329 * 10.0 + 1.6)).abs() < 1e-9);
        // 右には H があるので、その先まで
        assert!(trim(1.0, 0.0) > 10.0);
    }

    fn overlapping_runs(l: &AtomLabel) -> bool {
        (0..l.rects.len()).any(|i| (0..i).any(|j| l.rects[i].overlaps(l.rects[j])))
    }

    /// 上に積んだ H₂ の 2 と、N の + が重ならない。
    #[test]
    fn stacked_hydrogens_leave_room_for_the_charge() {
        let s = Style::acs_1996();
        for side in [HSide::Above, HSide::Below, HSide::Left, HSide::Right] {
            let l = build_label(&spec("N", 2, 1), side, false, SUP_DY, &s);
            assert!(!overlapping_runs(&l), "{side:?}");
        }
    }
}
