//! CXSMILES (Markush 構造、ポリマー、反応など) の描画。
//!
//! 骨格の座標は通常の分子と同じ方法で作り、拡張部を次のように図にする。
//!
//! - ラベル: 番号を上付き、個数を下付きにする ([`alias`](super::alias))。`_AP1` は波線
//! - `m:`: 結合を環の辺と交差させ、環の内側で止める。候補がその環だけでは表せない
//!   ときは、候補の原子に丸を付ける。環でない候補へは点線を引く
//! - `Sg:` / `LN:`: 括弧と添え字。`SgD:` は文字だけを添える
//! - `RG:` / `LOG`: 構造の下に「R¹ = …」と並べる
//! - `C:` は矢印、`H:` は点線、`w:` は波線
//! - `o1:` / `&1:`, `r`, `rb:` / `s:` / `u:`: 小さい文字で添える
//! - 反応: 反応物と生成物を + と矢印でつなぎ、試薬は矢印の上に置く
//!
//! 入力に座標があっても、立体の解釈にだけ使い、図は引き直す。孤立電子対
//! (`LP:` / `lp:`) と原子の値 (`$_AV:$`, `atomProp:`) は描かない。

use std::collections::BTreeMap;

use crate::cxsmiles::{
    CxSmiles, DrawnBondKind, LabelKind, PolymerKind, QueryCount, RelativeStereo, Sgroup,
    StereoGroupKind,
};
use crate::graph::{BondInfo, MoleculeGraph};
use crate::rings::symmetrized_sssr;

use super::alias::{Alias, Script};
use super::chain_layout::visible_adjacency;
use super::collide::{text_energy, text_extents};
use super::decor::{BondLook, Bracket, Decor};
use super::label::{alias_runs, free_text, text_width};
use super::place::{arrange_fragments, FragmentBox};
use super::point2::Point2;
use super::ring_opt::encloses;
use super::svg::{draw_with, Drawing, Op};
use super::{compute_coords_2d, Coords2D, DepictError, LayoutParams, Style};

/// 位置可変結合が、環の辺から内側と外側へ出る長さ。
const INSIDE: f64 = 0.42;
const OUTSIDE: f64 = 0.85;

/// CXSMILES 1 件を図形にする。
pub(crate) fn draw_cxsmiles(cx: &CxSmiles, s: &Style) -> Result<Drawing, DepictError> {
    let scene = Scene::new(cx)?;
    let main = draw_with(&scene.g, &scene.coords, s, &scene.extra);
    with_definitions(cx, main, s)
}

/// 構造 1 つ分の図の中身。
struct Scene {
    g: MoleculeGraph,
    coords: Coords2D,
    extra: Decor,
    #[cfg_attr(not(test), allow(dead_code))]
    links: Vec<Link>,
}

impl Scene {
    fn new(cx: &CxSmiles) -> Result<Scene, DepictError> {
        let g = graph_with_all_bonds(cx)?;
        let atom = |p: usize| g.parser_to_graph.get(p).copied().flatten();
        let atoms = |v: &[usize]| -> Vec<usize> { v.iter().filter_map(|&p| atom(p)).collect() };

        let mut extra = Decor::default();
        add_labels(cx, &g, &mut extra);
        add_bonds(cx, &g, &mut extra);
        add_groups(cx, &g, &mut extra);
        let links: Vec<Link> = cx
            .ext
            .multicenters
            .iter()
            .filter_map(|m| {
                let (end, targets) = (atom(m.atom)?, atoms(&m.endpoints));
                let near = *g.adjacency[end].iter().find(|&&j| is_shown(&g, j))?;
                (!targets.is_empty()).then_some(Link { end, near, targets })
            })
            .collect();
        extra.blank.extend(links.iter().map(|l| l.end));

        // 文字の幅を見込んで配置するように、記号をラベルに置き換えたもの
        let mut shown = g.clone();
        for (&i, alias) in &extra.aliases {
            shown.atoms[i].symbol = alias.plain();
        }
        let mut coords = compute_coords_2d(&shown, &LayoutParams::default())?;
        let mut layout = Bodies::new(&shown, &mut coords, &extra.brackets);
        layout.level_brackets();
        layout.widen(&extra);
        layout.attach(&links, &mut extra);
        layout.arrange(cx, &mut extra);
        Ok(Scene {
            g,
            coords,
            extra,
            links,
        })
    }
}

fn is_shown(g: &MoleculeGraph, i: usize) -> bool {
    !(g.atoms[i].symbol == "H"
        && g.adjacency[i].len() == 1
        && !g.parser_to_graph.contains(&Some(i)))
}

/// 配位結合と水素結合も、つながりとして持つグラフ。
fn graph_with_all_bonds(cx: &CxSmiles) -> Result<MoleculeGraph, DepictError> {
    let mut g = cx
        .to_graph()
        .map_err(|e| DepictError::InvalidSmiles(e.to_string()))?
        .with_coordination_rings()
        .into_owned();
    let extra: Vec<(usize, usize)> = cx
        .ext
        .coordinate_bonds
        .iter()
        .chain(&cx.ext.hydrogen_bonds)
        .filter_map(|b| {
            let b = &cx.mol.bonds[b.bond];
            Some((g.parser_to_graph[b.a]?, g.parser_to_graph[b.b]?))
        })
        .collect();
    if extra.is_empty() {
        return Ok(g);
    }
    for (a, b) in extra {
        if g.adjacency[a].contains(&b) {
            continue;
        }
        g.bonds.push(BondInfo {
            begin_idx: a,
            end_idx: b,
            bond_order: 1.0,
            stereo: None,
            dative: false, // 矢印は `add_bonds` が付ける
        });
        g.kekule_bond_orders.push(1.0);
        g.adjacency[a].push(b);
        g.adjacency[b].push(a);
        g.bond_orders.insert((a.min(b), a.max(b)), 1.0);
    }
    let edges: Vec<(usize, usize)> = g.bonds.iter().map(|b| (b.begin_idx, b.end_idx)).collect();
    g.ring_atom_sets = symmetrized_sssr(g.atoms.len(), &edges);
    for a in g.ring_atom_sets.iter().flatten() {
        g.atoms[*a].in_ring = true;
    }
    Ok(g)
}

fn add_labels(cx: &CxSmiles, g: &MoleculeGraph, extra: &mut Decor) {
    let labels = cx.graph_labels(g);
    let mut points: Vec<(usize, Option<u32>)> = Vec::new();
    for (i, label) in labels.iter().enumerate() {
        let Some(label) = label else { continue };
        let text = match LabelKind::of(label) {
            LabelKind::RGroup(n) => format!("R{n}"),
            LabelKind::AttachmentPoint(n) => {
                let degree = g.adjacency[i].iter().filter(|&&j| is_shown(g, j)).count();
                if degree == 1 && g.atoms[i].symbol == "*" {
                    points.push((i, n));
                    continue;
                }
                // 波線を付ける結合が無い
                n.map_or("AP".to_string(), |n| format!("AP{n}"))
            }
            LabelKind::Query("star") => "*".to_string(),
            LabelKind::Pseudo(s) | LabelKind::Query(s) | LabelKind::Alias(s) => s.to_string(),
        };
        if !text.trim().is_empty() {
            extra.aliases.insert(i, Alias::new(text.trim()));
        }
    }
    let many = points.len() > 1;
    for (i, n) in points {
        extra.blank.insert(i);
        let number = n.filter(|_| many).map_or(String::new(), |n| n.to_string());
        extra.attachments.push((i, number));
    }
    for (kind, atoms) in &cx.ext.legacy_attachment_points {
        for &p in atoms {
            if let Some(i) = g.parser_to_graph[p] {
                let text = if *kind == 3 {
                    "AP1,2".into()
                } else {
                    format!("AP{kind}")
                };
                extra.notes.push((i, text));
            }
        }
    }
    for r in &cx.ext.radicals {
        let n = match r.kind {
            1 => 1,
            2..=4 => 2,
            _ => 3,
        };
        let atoms = r.atoms.iter().filter_map(|&p| g.parser_to_graph[p]);
        extra.radicals.extend(atoms.map(|i| (i, n)));
    }
}

fn add_bonds(cx: &CxSmiles, g: &MoleculeGraph, extra: &mut Decor) {
    // SMILES の結合番号 → 両端の原子とグラフの結合番号
    let find = |b: usize| -> Option<(usize, usize, usize)> {
        let b = &cx.mol.bonds[b];
        let (x, y) = (g.parser_to_graph[b.a]?, g.parser_to_graph[b.b]?);
        let same =
            |e: &BondInfo| (e.begin_idx, e.end_idx) == (x, y) || (e.begin_idx, e.end_idx) == (y, x);
        Some((g.bonds.iter().position(same)?, x, y))
    };
    for c in &cx.ext.coordinate_bonds {
        if let (Some((b, x, y)), Some(donor)) = (find(c.bond), g.parser_to_graph[c.atom]) {
            extra
                .bonds
                .insert(b, BondLook::Dative(if donor == x { y } else { x }));
        }
    }
    for c in &cx.ext.hydrogen_bonds {
        if let Some((b, ..)) = find(c.bond) {
            extra.bonds.insert(b, BondLook::Hydrogen);
        }
    }
    for d in &cx.ext.drawn_bonds {
        if d.kind != DrawnBondKind::Wavy {
            continue; // くさびは立体として図に反映される
        }
        // 結合の指定が無ければ、環外の末端に近い単結合にする
        let free = cx.mol.neighbor_order[d.atom]
            .iter()
            .filter_map(|&b| find(b))
            .filter(|&(b, ..)| g.kekule_bond_orders[b] == 1.0)
            .min_by_key(|&(_, x, y)| {
                let other = if g.parser_to_graph[d.atom] == Some(x) {
                    y
                } else {
                    x
                };
                (g.atoms[other].in_ring, g.adjacency[other].len())
            });
        if let Some((b, ..)) = d.bond.map_or(free, find) {
            if g.kekule_bond_orders[b] == 1.0 {
                extra.bonds.insert(b, BondLook::Wavy);
            }
        }
    }
}

fn add_groups(cx: &CxSmiles, g: &MoleculeGraph, extra: &mut Decor) {
    let atoms = |v: &[usize]| -> Vec<usize> {
        let mut v: Vec<usize> = v.iter().filter_map(|&p| g.parser_to_graph[p]).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    for sg in &cx.ext.sgroups {
        match sg {
            Sgroup::Polymer(p) => extra.brackets.push(Bracket {
                atoms: atoms(&p.atoms),
                sub: match (p.subscript.as_str(), p.kind) {
                    ("", PolymerKind::Generic) => String::new(),
                    ("", kind) => kind.keyword().to_string(),
                    (s, _) => s.to_string(),
                },
                // head-to-tail は普通の並びなので書かない
                sup: if p.superscript == "ht" {
                    String::new()
                } else {
                    p.superscript.clone()
                },
                style: p.brackets.first().map(|b| b.style),
            }),
            Sgroup::Data(d) => {
                let text = [d.query_op.as_str(), &d.data, &d.unit].concat();
                let text = if text.trim().is_empty() {
                    d.name.clone()
                } else {
                    text
                };
                if !text.trim().is_empty() {
                    extra.group_notes.push((atoms(&d.atoms), text));
                }
            }
        }
    }
    for l in &cx.ext.link_nodes {
        extra.brackets.push(Bracket {
            atoms: atoms(&[l.atom]),
            sub: if l.min == l.max {
                l.min.to_string()
            } else {
                format!("{}–{}", l.min, l.max)
            },
            ..Bracket::default()
        });
    }
    let mut note = |p: usize, text: String| {
        if let Some(i) = g.parser_to_graph[p] {
            extra.notes.push((i, text));
        }
    };
    let relative = |k: &StereoGroupKind| *k != StereoGroupKind::Absolute;
    let mixed = cx.ext.stereo_groups.iter().any(|s| relative(&s.kind));
    for group in &cx.ext.stereo_groups {
        let text = match group.kind {
            StereoGroupKind::Absolute if !mixed => continue,
            StereoGroupKind::Absolute => "abs".to_string(),
            StereoGroupKind::Or(n) => format!("or{n}"),
            StereoGroupKind::And(n) => format!("&{n}"),
        };
        group.atoms.iter().for_each(|&p| note(p, text.clone()));
    }
    let count = |c: &QueryCount| match c {
        QueryCount::AsDrawn => "*".to_string(),
        QueryCount::Exactly(n) => n.to_string(),
    };
    for (p, c) in &cx.ext.ring_bond_counts {
        note(*p, format!("rb{}", count(c)));
    }
    for (p, c) in &cx.ext.substitution_counts {
        note(*p, format!("s{}", count(c)));
    }
    for &p in &cx.ext.unsaturated_atoms {
        note(p, "u".to_string());
    }
    let fragments = parser_fragments(cx);
    let relative: Vec<usize> = match &cx.ext.relative_stereo {
        None => Vec::new(),
        Some(RelativeStereo::Molecule) => (0..cx.mol.atoms.len()).collect(),
        Some(RelativeStereo::Fragments(f)) => (0..cx.mol.atoms.len())
            .filter(|&p| f.contains(&fragments[p]))
            .collect(),
    };
    if !relative.is_empty() {
        extra
            .group_notes
            .push((atoms(&relative), "rel".to_string()));
    }
}

/// SMILES の `.` で区切った成分の番号。
fn parser_fragments(cx: &CxSmiles) -> Vec<usize> {
    let edges = cx.mol.bonds.iter().map(|b| (b.a, b.b));
    components(cx.mol.atoms.len(), edges)
}

/// 辺でつながった組の番号 (最小の番号の順)。
fn components(n: usize, edges: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for (a, b) in edges {
        let (a, b) = (root(&mut parent, a), root(&mut parent, b));
        parent[a.max(b)] = a.min(b);
    }
    let mut numbers = BTreeMap::new();
    (0..n)
        .map(|x| {
            let r = root(&mut parent, x);
            let next = numbers.len();
            *numbers.entry(r).or_insert(next)
        })
        .collect()
}

/// `m:` の結合。
struct Link {
    /// 結合先が決まっていない端の仮想原子
    end: usize,
    /// その隣の原子
    near: usize,
    targets: Vec<usize>,
}

/// 結合でつながった部分を、形を変えずに動かす。
struct Bodies<'a> {
    g: &'a MoleculeGraph,
    c: &'a mut Coords2D,
    vadj: Vec<Vec<usize>>,
    /// 原子 → 部分の番号
    of: Vec<usize>,
    /// 位置可変結合が使った環の辺
    used: Vec<(usize, usize)>,
    /// 括弧でくくる原子の組
    groups: Vec<Vec<usize>>,
}

/// 括弧の描きにくさ。結合が傾いているほど、括弧の外へはみ出す原子が多いほど
/// 大きい。縦に並ぶより横に並ぶ方がよい。
fn bracket_cost(pos: &[Point2], cut: &[(usize, usize)], group: &[usize]) -> f64 {
    let one = |axis: Point2| -> f64 {
        let at = |&(i, j): &(usize, usize)| (pos[i] + pos[j]).dot(axis) * 0.5;
        let outward = |&(i, j): &(usize, usize)| (pos[j] - pos[i]).dot(axis);
        let mut cost = 0.0;
        for c in cut {
            let (edge, out) = (at(c), outward(c));
            // 括弧の線と平行に近い結合は切れない
            cost += 2.0 * (0.5 - out.abs()).max(0.0) + 0.1 * (1.0 - out.abs());
            let beyond = |&&i: &&usize| (pos[i].dot(axis) - edge) * out.signum() > -0.15;
            cost += 0.4 * group.iter().filter(beyond).count() as f64;
        }
        if let [a, b] = cut {
            cost += if outward(a) * outward(b) < 0.0 {
                0.0
            } else {
                2.0
            };
        }
        cost
    };
    one(Point2::new(1.0, 0.0)).min(one(Point2::new(0.0, 1.0)) + 0.3)
}

/// 位置可変結合を交差させる環の辺と、その外向き。
#[derive(Clone, Copy)]
struct Site {
    edge: Option<(usize, usize)>,
    at: Point2,
    out: Point2,
}

impl<'a> Bodies<'a> {
    fn new(g: &'a MoleculeGraph, c: &'a mut Coords2D, brackets: &[Bracket]) -> Bodies<'a> {
        let of = components(
            g.atoms.len(),
            g.bonds.iter().map(|b| (b.begin_idx, b.end_idx)),
        );
        Bodies {
            g,
            vadj: visible_adjacency(g, &c.hidden),
            c,
            of,
            used: Vec::new(),
            groups: brackets.iter().map(|b| b.atoms.clone()).collect(),
        }
    }

    /// 繰り返し単位が横に並ぶように、部分を 30° 刻みで回す。
    fn level_brackets(&mut self) {
        // 括弧ごとの、横切る結合 (内側, 外側) と、くくる原子
        type Span<'s> = (usize, Vec<(usize, usize)>, &'s [usize]);
        let mut spans: Vec<Span> = Vec::new();
        for group in &self.groups {
            let mut cut = Vec::new();
            for &i in group {
                let outside = self.vadj[i].iter().filter(|j| !group.contains(j));
                cut.extend(outside.map(|&j| (i, j)));
            }
            if matches!(cut.len(), 1 | 2) {
                spans.push((self.of[cut[0].0], cut, group));
            }
        }
        let text = text_extents(self.g, &self.c.hidden);
        let mut bodies: Vec<usize> = spans.iter().map(|s| s.0).collect();
        bodies.sort_unstable();
        bodies.dedup();
        for body in bodies {
            let members = self.members(body);
            let shown: Vec<usize> = members
                .iter()
                .copied()
                .filter(|&i| !self.c.hidden[i])
                .collect();
            // 投影図は回せない。大きな分子は文字の重なりを調べきれない
            if shown.len() > 150 || shown.iter().any(|&i| self.c.depth[i].is_some()) {
                continue;
            }
            let turned = |k: usize| -> Vec<Point2> {
                let mut pos = self.c.pos.clone();
                for &i in &members {
                    pos[i] = pos[i].rotated(k as f64 * std::f64::consts::PI / 6.0);
                }
                pos
            };
            let cost = |k: usize| -> f64 {
                let pos = turned(k);
                let slope: f64 = spans
                    .iter()
                    .filter(|s| s.0 == body)
                    .map(|(_, cut, group)| bracket_cost(&pos, cut, group))
                    .sum();
                let turn = if k == 0 { 0.0 } else { 0.2 };
                text_energy(&pos, &self.vadj, &shown, &text) + slope + turn
            };
            let best = (0..12).min_by(|&a, &b| cost(a).total_cmp(&cost(b)));
            self.c.pos = turned(best.unwrap_or(0));
        }
    }

    /// 鎖の途中の長いラベル (CH₂, CR¹R² など) が右の原子に届くなら、間の結合を延ばす。
    fn widen(&mut self, extra: &Decor) {
        const EM: f64 = 10.0 / 14.4;
        const GAP: f64 = 0.35;
        for (&i, alias) in &extra.aliases {
            if self.vadj[i].len() < 2 || self.c.hidden[i] || self.c.depth[i].is_some() {
                continue;
            }
            let runs = alias_runs(&alias.written);
            let width: f64 = runs.iter().map(|r| text_width(&r.text) * r.rel_size).sum();
            // 先頭の文字の中央が原子の位置に来る
            let first: String = alias.written[0].0.chars().take(1).collect();
            let need = (width - 0.5 * text_width(&first)) * EM + GAP;
            for j in self.vadj[i].clone() {
                let d = self.c.pos[j] - self.c.pos[i];
                let far = self.beyond(i, j);
                if d.x < 0.3 || d.x >= need || far.contains(&i) {
                    continue;
                }
                let by = d * (need / d.x - 1.0).min(2.0);
                for a in far {
                    self.c.pos[a] = self.c.pos[a] + by;
                }
            }
        }
    }

    /// 結合 i-j を切ったときに j の側に残る原子。環の結合なら i も含む。
    fn beyond(&self, i: usize, j: usize) -> Vec<usize> {
        let mut seen = vec![false; self.of.len()];
        let mut stack = vec![j];
        seen[j] = true;
        while let Some(x) = stack.pop() {
            for &y in &self.g.adjacency[x] {
                if !seen[y] && !(x == j && y == i) {
                    seen[y] = true;
                    stack.push(y);
                }
            }
        }
        (0..seen.len()).filter(|&a| seen[a]).collect()
    }

    fn members(&self, body: usize) -> Vec<usize> {
        (0..self.of.len()).filter(|&i| self.of[i] == body).collect()
    }

    /// `m:` でつながる部分を、環に寄せて一体にする。
    fn attach(&mut self, links: &[Link], extra: &mut Decor) {
        let size = |b: &Bodies, body: usize| b.of.iter().filter(|&&x| x == body).count();
        let mut left: Vec<&Link> = links.iter().collect();
        // 大きい部分から順に、小さい部分を引き寄せる
        while !left.is_empty() {
            let k = (0..left.len())
                .max_by_key(|&k| {
                    let l = left[k];
                    let (a, b) = (self.of[l.end], self.of[l.targets[0]]);
                    (size(self, a).max(size(self, b)), usize::MAX - k)
                })
                .expect("not empty");
            let link = left.remove(k);
            let (a, b) = (self.of[link.end], self.of[link.targets[0]]);
            if a == b {
                // 既に同じ部分にある (自分自身の環への結合など)
                extra
                    .dotted
                    .extend(link.targets.iter().map(|&t| (link.end, t)));
                continue;
            }
            if size(self, b) >= size(self, a) {
                self.move_substituent(link, a);
            } else {
                self.move_ring(link, b);
            }
            for x in &mut self.of {
                if *x == a.max(b) {
                    *x = a.min(b);
                }
            }
            if let [t] = link.targets[..] {
                self.c.pos[link.end] = self.c.pos[t];
            } else if self.sites(&link.targets)[0].edge.is_none() {
                extra
                    .dotted
                    .extend(link.targets.iter().map(|&t| (link.end, t)));
            } else if !self.obvious(&link.targets) {
                let open = |&&t: &&usize| self.has_hydrogen(t);
                let mut marked: Vec<usize> = link.targets.iter().filter(open).copied().collect();
                if marked.is_empty() {
                    marked = link.targets.clone();
                }
                extra.candidates.extend(marked);
            }
        }
    }

    fn has_hydrogen(&self, i: usize) -> bool {
        self.g.adjacency[i].iter().any(|&j| self.c.hidden[j])
    }

    /// 環の辺を横切る線だけで、候補が過不足なく伝わるか。
    fn obvious(&self, targets: &[usize]) -> bool {
        self.g.ring_atom_sets.iter().any(|r| {
            targets.iter().all(|t| r.contains(t))
                && r.iter()
                    .all(|a| targets.contains(a) || !self.has_hydrogen(*a))
        })
    }

    /// 結合を交差させられる場所。環の外周の辺が無ければ、候補の中心から各方向。
    fn sites(&self, targets: &[usize]) -> Vec<Site> {
        let rings = &self.g.ring_atom_sets;
        let pos = &self.c.pos;
        let mut out = Vec::new();
        for r in rings {
            let center = r.iter().fold(Point2::ZERO, |s, &a| s + pos[a]) / r.len() as f64;
            for k in 0..r.len() {
                let (a, b) = (r[k], r[(k + 1) % r.len()]);
                if !targets.contains(&a) || !targets.contains(&b) {
                    continue;
                }
                let at = (pos[a] + pos[b]) * 0.5;
                let Some(n) = (pos[b] - pos[a]).normalized().map(Point2::perp) else {
                    continue;
                };
                let out_dir = if n.dot(at - center) < 0.0 { -n } else { n };
                // 外側に別の環があれば、図の外周ではない
                if rings.iter().any(|q| encloses(q, pos, at + out_dir * 0.2)) {
                    continue;
                }
                out.push(Site {
                    edge: Some((a.min(b), a.max(b))),
                    at,
                    out: out_dir,
                });
            }
        }
        if let ([t], true) = (targets, out.is_empty()) {
            // 候補が 1 つなら、普通の結合と同じ
            let dirs = (0..12).map(|k| f64::from(k) * std::f64::consts::PI / 6.0);
            return dirs
                .map(Point2::from_angle)
                .map(|dir| Site {
                    edge: None,
                    at: pos[*t] + dir * (1.0 - OUTSIDE),
                    out: dir,
                })
                .collect();
        }
        if out.is_empty() {
            let sum = targets.iter().fold(Point2::ZERO, |s, &a| s + pos[a]);
            let at = sum / targets.len() as f64;
            out.extend((0..12).map(|k| {
                let dir = Point2::from_angle(f64::from(k) * std::f64::consts::PI / 6.0);
                Site {
                    edge: None,
                    at: at + dir * 1.4,
                    out: dir,
                }
            }));
        }
        out
    }

    /// 向きのほかに、辺そのものの良し悪し。
    fn site_cost(&self, s: &Site) -> f64 {
        let Some((a, b)) = s.edge else { return 0.0 };
        let taken = self.used.iter().filter(|&&e| e == (a, b)).count() as f64;
        let closed = |i: usize| f64::from(u8::from(!self.has_hydrogen(i)));
        2.0 * taken + 0.1 * (closed(a) + closed(b))
    }

    /// 置換基の側を動かして、環の辺に合わせる。
    fn move_substituent(&mut self, link: &Link, body: usize) {
        let moving = self.members(body);
        let origin = self.c.pos[link.near];
        let Some(dir) = (origin - self.c.pos[link.end]).normalized() else {
            return;
        };
        let place = |s: &Site| {
            let turn = s.out.angle() - dir.angle();
            (origin, turn, s.at + s.out * OUTSIDE, s.out)
        };
        self.best_move(link, &moving, &self.sites(&link.targets), place);
        let (near, end) = (self.c.pos[link.near], self.c.pos[link.end]);
        if let Some(u) = (end - near).normalized() {
            self.c.pos[link.end] = near + u * (INSIDE + OUTSIDE);
        }
    }

    /// 環の側を動かして、置換基の結合の先に合わせる。
    fn move_ring(&mut self, link: &Link, body: usize) {
        let moving = self.members(body);
        let near = self.c.pos[link.near];
        let Some(dir) = (self.c.pos[link.end] - near).normalized() else {
            return;
        };
        self.c.pos[link.end] = near + dir * (INSIDE + OUTSIDE);
        let place = |s: &Site| {
            let turn = (-dir).angle() - s.out.angle();
            (s.at, turn, near + dir * OUTSIDE, dir)
        };
        self.best_move(link, &moving, &self.sites(&link.targets), place);
    }

    /// 場所と裏返しの候補から、周りと最も重ならないものへ動かす。`place` は
    /// 場所ごとの (回転の中心, 角度, 中心の行き先, 裏返しの軸)。
    fn best_move(
        &mut self,
        link: &Link,
        moving: &[usize],
        sites: &[Site],
        place: impl Fn(&Site) -> (Point2, f64, Point2, Point2),
    ) {
        // くさびや投影図は、裏返すと意味が変わる
        let flips = |i: &usize| {
            let wedged = self.g.bonds.iter().zip(&self.c.wedge);
            let mut wedged = wedged.filter(|(_, w)| w.is_some());
            wedged.any(|(b, _)| b.begin_idx == *i || b.end_idx == *i) || self.c.depth[*i].is_some()
        };
        let mirrors: &[bool] = if moving.iter().any(flips) {
            &[false]
        } else {
            &[false, true]
        };
        let still: Vec<usize> = (0..self.of.len())
            .filter(|&i| !self.c.hidden[i] && self.of[i] == self.partner(link, moving))
            .collect();
        // (重なり, 座標, 使った辺)
        type Choice = (f64, Vec<Point2>, Option<(usize, usize)>);
        let mut best: Option<Choice> = None;
        for s in sites {
            let (center, turn, to, axis) = place(s);
            for &mirror in mirrors {
                let mut pos = self.c.pos.clone();
                for &i in moving {
                    let mut v = (pos[i] - center).rotated(turn);
                    if mirror {
                        v = axis * (2.0 * v.dot(axis)) - v;
                    }
                    pos[i] = to + v;
                }
                let cost = self.site_cost(s) + self.overlap(&pos, link, moving, &still, s.edge);
                if best.as_ref().is_none_or(|(b, ..)| cost < b - 1e-9) {
                    best = Some((cost, pos, s.edge));
                }
            }
        }
        if let Some((_, pos, edge)) = best {
            self.c.pos = pos;
            self.used.extend(edge);
        }
    }

    /// 動かさない側の部分の番号。
    fn partner(&self, link: &Link, moving: &[usize]) -> usize {
        if moving.contains(&link.end) {
            self.of[link.targets[0]]
        } else {
            self.of[link.end]
        }
    }

    /// 動かした部分と、動かさない部分の重なり。
    fn overlap(
        &self,
        pos: &[Point2],
        link: &Link,
        moving: &[usize],
        still: &[usize],
        edge: Option<(usize, usize)>,
    ) -> f64 {
        // 原子の位置と、長いラベルが伸びる先
        let spots = |i: usize| -> Vec<Point2> {
            const EM: f64 = 10.0 / 14.4;
            let symbol = &self.g.atoms[i].symbol;
            let mut v = vec![pos[i]];
            if symbol != "C" && symbol.chars().count() > 1 {
                let dx: f64 = self.vadj[i].iter().map(|&j| pos[j].x - pos[i].x).sum();
                let side = if dx > 1e-6 { -1.0 } else { 1.0 };
                let steps = (text_width(symbol) * EM / 0.4).ceil() as usize;
                v.extend((1..steps).map(|k| pos[i] + Point2::new(side * 0.4 * k as f64, 0.0)));
            }
            v
        };
        let fixed: Vec<Point2> = still
            .iter()
            .filter(|&&j| j != link.end)
            .flat_map(|&j| spots(j))
            .collect();
        let mut cost = 0.0;
        for &i in moving
            .iter()
            .filter(|&&i| i != link.end && !self.c.hidden[i])
        {
            for p in spots(i) {
                for q in &fixed {
                    let d = p.distance(*q);
                    cost += (1.1 - d).max(0.0).powi(2) + 0.002 / (0.2 + d * d);
                }
            }
        }
        let shown = |b: &&BondInfo| !self.c.hidden[b.begin_idx] && !self.c.hidden[b.end_idx];
        let is_moving = |b: &BondInfo| moving.contains(&b.begin_idx);
        let is_still = |b: &BondInfo| still.contains(&b.begin_idx);
        let bonds = || self.g.bonds.iter().filter(shown);
        for a in bonds().filter(|b| is_moving(b)) {
            for b in bonds().filter(|b| is_still(b)) {
                let key = |x: &BondInfo| (x.begin_idx.min(x.end_idx), x.begin_idx.max(x.end_idx));
                let floating = |x: &BondInfo| x.begin_idx == link.end || x.end_idx == link.end;
                if (Some(key(a)) == edge && floating(b)) || (Some(key(b)) == edge && floating(a)) {
                    continue;
                }
                let ends = |x: &BondInfo| (pos[x.begin_idx], pos[x.end_idx]);
                let ((p, q), (r, s)) = (ends(a), ends(b));
                let side = |a: Point2, b: Point2, c: Point2| (b - a).cross(c - a);
                if side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0 {
                    cost += 1.0;
                }
            }
        }
        cost
    }

    /// 部分を横に並べ直す。反応なら + と矢印も置く。
    fn arrange(&mut self, cx: &CxSmiles, extra: &mut Decor) {
        // 1 つの成分として扱う組と、同じ括弧に入る部分は隣に並べる
        let fragments = parser_fragments(cx);
        let atom = |p: usize| self.g.parser_to_graph[p];
        let mut same: Vec<(usize, usize)> = Vec::new();
        for f in &cx.ext.fragment_groups {
            let members: Vec<usize> = (0..fragments.len())
                .filter(|&p| f.contains(&fragments[p]))
                .filter_map(atom)
                .collect();
            same.extend(members.windows(2).map(|w| (self.of[w[0]], self.of[w[1]])));
        }
        for group in &self.groups {
            let pairs = group.windows(2);
            same.extend(pairs.map(|w| (self.of[w[0]], self.of[w[1]])));
        }
        let n = self.of.iter().max().map_or(0, |m| m + 1);
        let unit_of = components(n, same.into_iter());
        let moved = n > 1 && (!self.used.is_empty() || !extra.dotted.is_empty());
        if cx.reaction.is_none() && !moved && self.groups.is_empty() {
            return;
        }

        let mut units: Vec<Vec<usize>> = Vec::new();
        for u in 0..unit_of.iter().max().map_or(0, |m| m + 1) {
            let boxes: Vec<FragmentBox> = (0..n)
                .filter(|&b| unit_of[b] == u)
                .map(|b| self.members(b))
                .filter(|atoms| !atoms.is_empty())
                .map(|atoms| self.boxed(&atoms))
                .collect();
            let atoms: Vec<usize> = boxes.iter().flat_map(|b| b.atoms.clone()).collect();
            if atoms.is_empty() {
                continue;
            }
            arrange_fragments(&mut self.c.pos, boxes);
            units.push(atoms);
        }
        match &cx.reaction {
            None => {
                let boxes = units.iter().map(|u| self.boxed(u)).collect();
                arrange_fragments(&mut self.c.pos, boxes);
            }
            Some(r) => {
                let role = |range: &std::ops::Range<usize>| -> Vec<Vec<usize>> {
                    let first = range.clone().find_map(atom);
                    let inside: Vec<usize> = range.clone().filter_map(atom).collect();
                    let mut v: Vec<Vec<usize>> = units
                        .iter()
                        .filter(|u| first.is_some() && inside.contains(&u[0]))
                        .cloned()
                        .collect();
                    v.sort_by_key(|u| u.iter().min().copied());
                    v
                };
                let (left, over, right) = (role(&r.reactants), role(&r.agents), role(&r.products));
                self.arrange_reaction(&left, &over, &right, extra);
            }
        }
        self.settle_hidden();
    }

    fn boxed(&self, atoms: &[usize]) -> FragmentBox {
        let shown: Vec<usize> = atoms
            .iter()
            .copied()
            .filter(|&a| !self.c.hidden[a])
            .collect();
        let mut b = FragmentBox::new(self.g, &self.c.pos, shown, &self.c.hidden, &self.vadj);
        if let [a] = b.atoms[..] {
            // H は左右どちらにも付きうる (H2O, NH3)
            let p = self.c.pos[a].x;
            let half = (p - b.min.x).max(b.max.x - p);
            (b.min.x, b.max.x) = (p - half, p + half);
        }
        // 括弧と添え字の場所
        if self.groups.iter().flatten().any(|a| b.atoms.contains(a)) {
            b.min = b.min - Point2::new(0.4, 0.4);
            b.max = b.max + Point2::new(0.7, 0.4);
        }
        b
    }

    /// 隠した H は親の位置に置く。
    fn settle_hidden(&mut self) {
        for i in 0..self.of.len() {
            if self.c.hidden[i] {
                let parent = self.g.adjacency[i].iter().find(|&&j| !self.c.hidden[j]);
                if let Some(&p) = parent {
                    self.c.pos[i] = self.c.pos[p];
                }
            }
        }
    }

    /// 左端を x、上下の中央を y に合わせる。幅を返す。
    fn put(&mut self, atoms: &[usize], x: f64, y: f64) -> f64 {
        let b = self.boxed(atoms);
        let by = Point2::new(x - b.min.x, y - 0.5 * (b.min.y + b.max.y));
        for &a in atoms {
            self.c.pos[a] = self.c.pos[a] + by;
        }
        b.max.x - b.min.x
    }

    fn arrange_reaction(
        &mut self,
        left: &[Vec<usize>],
        over: &[Vec<usize>],
        right: &[Vec<usize>],
        extra: &mut Decor,
    ) {
        const GAP: f64 = 0.8;
        let mut row = |s: &mut Self, units: &[Vec<usize>], mut x: f64| {
            for (k, u) in units.iter().enumerate() {
                if k > 0 {
                    extra.pluses.push(Point2::new(x + GAP, 0.0));
                    x += 2.0 * GAP;
                }
                x += s.put(u, x, 0.0);
            }
            x
        };
        let start = row(self, left, 0.0) + GAP;
        // 試薬は矢印の上に横に並べる
        let boxes: Vec<FragmentBox> = over.iter().map(|u| self.boxed(u)).collect();
        let width: f64 = boxes.iter().map(|b| b.max.x - b.min.x + GAP).sum::<f64>() - GAP;
        let length = (width + 1.0).max(3.0);
        let mut x = start + 0.5 * (length - width);
        for (u, b) in over.iter().zip(&boxes) {
            x += self.put(u, x, 0.5 * (b.max.y - b.min.y) + 0.5) + GAP;
        }
        let end = start + length;
        row(self, right, end + GAP);
        extra
            .arrows
            .push((Point2::new(start, 0.0), Point2::new(end, 0.0)));
    }
}

/// 構造の下に R 基の定義を並べる。
fn with_definitions(cx: &CxSmiles, main: Drawing, s: &Style) -> Result<Drawing, DepictError> {
    let ext = &cx.ext;
    if ext.r_groups.is_empty() && ext.r_logic.is_empty() {
        return Ok(main);
    }
    let gap = 0.6 * s.scale();
    let limit = main.width.max(25.0 * s.scale());
    let mut ops = main.ops;
    let mut y = main.height + gap;
    let name = |label: &str| match LabelKind::of(label) {
        LabelKind::RGroup(n) => Alias::new(&format!("R{n}")).written,
        _ => Alias::new(label).written,
    };
    // 1 行の文字を、左端 x と中心の高さ y に置く。右端を返す
    let text = |ops: &mut Vec<Op>, parts: &[(String, Script)], x: f64, y: f64| {
        let label = free_text(parts, 1.0, s);
        let (left, right) = label.rects.iter().fold((0.0f64, 0.0f64), |(l, r), b| {
            (l.min(b.min.x), r.max(b.max.x))
        });
        ops.push(Op::Text {
            anchor: Point2::new(x - left, y),
            label,
        });
        x + right - left
    };
    let normal = |t: &str| (t.to_string(), Script::Normal);
    for group in &ext.r_groups {
        let members: Vec<Drawing> = group
            .members
            .iter()
            .map(|m| draw_cxsmiles(m, s))
            .collect::<Result<_, _>>()?;
        let mut head = name(&group.label);
        head.push(normal(" ="));
        // 幅に収まるところで折り返す
        let indent = text(&mut Vec::new(), &head, 0.0, 0.0) + 2.0 * gap;
        let mut rows: Vec<Vec<Drawing>> = vec![Vec::new()];
        let mut x = indent;
        for m in members {
            if x + m.width > limit && x > indent {
                rows.push(Vec::new());
                x = indent;
            }
            x += m.width + gap;
            rows.last_mut().expect("never empty").push(m);
        }
        let count = group.members.len();
        let mut done = 0;
        for (k, row) in rows.into_iter().enumerate() {
            let height = row.iter().map(|m| m.height).fold(s.font_size_pt, f64::max);
            let middle = y + 0.5 * height;
            if k == 0 {
                text(&mut ops, &head, gap, middle);
            }
            let mut x = indent;
            for m in row {
                let by = Point2::new(x, middle - 0.5 * m.height);
                ops.extend(m.ops.into_iter().map(|mut op| {
                    op.shift(by);
                    op
                }));
                x += m.width;
                done += 1;
                if done < count {
                    text(&mut ops, &[normal(",")], x, middle);
                }
                x += gap;
            }
            y += height + 0.5 * gap;
        }
    }
    for l in &ext.r_logic {
        let mut parts = name(&l.label);
        let mut rules = Vec::new();
        if !l.range.is_empty() {
            rules.push(vec![normal(&l.range)]);
        }
        if l.rest_h {
            rules.push(vec![normal("RestH")]);
        }
        if !l.then.is_empty() {
            let mut then = vec![normal("then ")];
            let label = if l.then.starts_with('_') {
                l.then.clone()
            } else {
                format!("_{}", l.then)
            };
            then.extend(name(&label));
            rules.push(then);
        }
        parts.push(normal(": "));
        for (k, r) in rules.into_iter().enumerate() {
            if k > 0 {
                parts.push(normal(", "));
            }
            parts.extend(r);
        }
        text(&mut ops, &parts, gap, y + 0.5 * s.font_size_pt);
        y += 1.5 * s.font_size_pt;
    }
    Ok(Drawing::framed(ops, &[], 0.35 * s.scale()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cxsmiles::{parse_cxsmiles, parse_cxsmiles_lenient};
    use crate::depict::verify_stereo_2d;
    use std::io::{BufRead, BufReader};

    fn scene(cx: &str) -> Scene {
        Scene::new(&parse_cxsmiles(cx).unwrap()).unwrap()
    }

    fn texts(cx: &str) -> Vec<String> {
        let d = draw_cxsmiles(&parse_cxsmiles(cx).unwrap(), &Style::acs_1996()).unwrap();
        let line = |l: &crate::depict::label::Line| -> String {
            l.runs.iter().map(|r| r.text.as_str()).collect()
        };
        d.ops
            .iter()
            .filter_map(|op| match op {
                Op::Text { label, .. } => Some(label.lines.iter().map(line).collect::<String>()),
                _ => None,
            })
            .collect()
    }

    /// 位置可変結合が、候補どうしの環の辺を 1 本だけ横切って環の中で終わるか。
    fn check_links(s: &Scene) -> Result<(), String> {
        let pos = &s.coords.pos;
        for l in &s.links {
            let bonded = |a: usize, b: usize| s.g.adjacency[a].contains(&b);
            let ring_bond = |r: &Vec<usize>| {
                let n = r.iter().filter(|a| l.targets.contains(a)).count();
                n >= 2
                    && r.iter().any(|&a| {
                        r.iter().any(|&b| {
                            bonded(a, b) && l.targets.contains(&a) && l.targets.contains(&b)
                        })
                    })
            };
            if !s.g.ring_atom_sets.iter().any(ring_bond) {
                continue;
            }
            let (e, n) = (pos[l.end], pos[l.near]);
            let inside = s.g.ring_atom_sets.iter().any(|r| {
                encloses(r, pos, e)
                    && (0..r.len()).any(|k| {
                        let (a, b) = (r[k], r[(k + 1) % r.len()]);
                        let side = |p: Point2, q: Point2, x: Point2| (q - p).cross(x - p);
                        let (p, q) = (pos[a], pos[b]);
                        l.targets.contains(&a)
                            && l.targets.contains(&b)
                            && side(p, q, e) * side(p, q, n) < 0.0
                            && side(e, n, p) * side(e, n, q) < 0.0
                    })
            });
            if !inside {
                return Err(format!("link {} -> {:?}", l.end, l.targets));
            }
        }
        Ok(())
    }

    #[test]
    fn variable_bonds_cross_the_ring() {
        for cx in [
            "*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,m:1:4.5.6.7.8.9|",
            // 環の側が小さく、環を動かす
            "C1CC1.*CCCCCCCO |m:3:0.1.2|",
            // 両端とも環
            "C1=CC=CC=C1.C1=CN=CC=C1.** |m:12:0.1.2.3.4.5,13:6.7.8.9.10.11|",
            // かご型
            "*C.C1CC2CCC1CC2 |m:0:2.3.4.5.6.7.8.9|",
        ] {
            let s = scene(cx);
            assert!(!s.links.is_empty());
            check_links(&s).unwrap_or_else(|e| panic!("{cx}: {e}"));
        }
    }

    /// 1 つの環なら線だけで分かる。そうでなければ、置換できる候補に印を付ける。
    #[test]
    fn unclear_candidates_are_marked() {
        let phenol = |ends: &str| {
            let s = scene(&format!("*C.OC1=CC=CC=C1 |m:1:{ends}|"));
            s.extra.candidates.len()
        };
        assert_eq!(phenol("3.4.5.6.7.8"), 0);
        assert_eq!(phenol("4.5.6.7.8"), 0); // 酸素の付いた炭素には付かない
        assert_eq!(phenol("5.6.7"), 3);
        let naphthalene = scene("*C.C1=CC=C2C=CC=CC2=C1 |m:1:2.3.4.5.6.7.8.9.10.11|");
        assert_eq!(naphthalene.extra.candidates.len(), 8);
        // 候補が 1 つなら普通の結合
        let one = scene("*C.OC1=CC=CC=C1 |m:1:6|");
        assert!(one.extra.candidates.is_empty() && one.extra.dotted.is_empty());
        let d = one.coords.pos[one.links[0].near].distance(one.coords.pos[one.links[0].targets[0]]);
        assert!((d - 1.0).abs() < 1e-6, "{d}");
    }

    #[test]
    fn labels_and_groups_are_written() {
        let ends = texts("*CC* |$_R1;;;CF3$|");
        assert!(
            ends[0] == "R1" && ["CF3", "F3C"].contains(&ends[1].as_str()),
            "{ends:?}"
        );
        assert_eq!(texts("*CC* |$_AP1;;;_AP1$|").len(), 2);
        assert!(texts("*CCO |$_AP1;;;$|").iter().all(|t| !t.contains("AP")));
        assert!(texts("CCCCO |Sg:n:1,2:m:hh|").iter().any(|t| t == "m"));
        assert!(texts("CCCCO |Sg:n:1,2:m:hh|").iter().any(|t| t == "hh"));
        assert!(texts("CCCCO |Sg:n:1,2:m:ht|").iter().all(|t| t != "ht"));
        assert!(texts("CCCO |LN:1:1.4|").iter().any(|t| t == "1–4"));
        assert!(texts("C[C@H](O)[C@H](N)CC |&1:1,o2:3|").contains(&"&1".to_string()));
        let defs = texts("*CC |$_R1;;$,RG:_R1={*Cl |$_AP1;$|},{*O |$_AP1;$|}|");
        for t in ["R1", "R1 =", "Cl", ","] {
            assert!(defs.iter().any(|d| d == t), "{t}: {defs:?}");
        }
    }

    #[test]
    fn special_bonds() {
        let looks =
            |cx: &str| -> Vec<BondLook> { scene(cx).extra.bonds.values().copied().collect() };
        // 矢印は供与側の N から B へ
        assert_eq!(looks("C[NH2]B(F)(F)F |C:1.1|"), [BondLook::Dative(2)]);
        assert_eq!(looks("CC(C)=OOC |H:4.3|"), [BondLook::Hydrogen]);
        assert_eq!(looks("CC(O)N |w:1.1|"), [BondLook::Wavy]);
    }

    /// 反応は、反応物・矢印・生成物が左から順に並ぶ。
    #[test]
    fn reactions_run_from_left_to_right() {
        let s = scene("CC(=O)O.OCC>[H+]>CC(=O)OCC.O");
        assert_eq!(s.extra.pluses.len(), 2);
        let [(from, to)] = s.extra.arrows[..] else {
            panic!("one arrow")
        };
        let at = |p: usize| s.coords.pos[s.g.parser_to_graph[p].unwrap()];
        let x = |p: usize| at(p).x;
        assert!((0..7).all(|i| x(i) < from.x));
        assert!(from.x < x(7) && x(7) < to.x && at(7).y > 0.0);
        assert!((8..15).all(|i| x(i) > to.x));
        // f: で組にした塩の間に + は入らない
        let salt = scene("[Na+].[Cl-].CCO>>CCCl |f:0.1|");
        assert_eq!(salt.extra.pluses.len(), 1);
    }

    /// 実データの標本: 全部描けて、立体が正しく読め、位置可変結合が環を横切る。
    #[test]
    fn real_markush_structures() {
        let (mut n, mut unreadable) = (0, 0);
        let mut seen = std::collections::BTreeSet::new();
        for (file, key) in [("cxsmiles_rdkit", "cx"), ("markush_rdkit", "markush")] {
            let path = format!("{}/../corpus/{file}.jsonl.gz", env!("CARGO_MANIFEST_DIR"));
            let file = std::fs::File::open(path).unwrap();
            for line in BufReader::new(flate2::read::GzDecoder::new(file)).lines() {
                let rec: serde_json::Value = serde_json::from_str(&line.unwrap()).unwrap();
                let text = rec[key].as_str().unwrap();
                if !seen.insert(text.to_string()) {
                    continue;
                }
                let cx = parse_cxsmiles_lenient(text).unwrap();
                if cx.to_graph().is_err() {
                    continue; // 分子として読めない (標本の少数)
                }
                n += 1;
                let s = Scene::new(&cx).unwrap_or_else(|e| panic!("{text}: {e}"));
                assert!(s.coords.pos.iter().all(|p| p.norm().is_finite()), "{text}");
                // 部分を動かしたせいで立体が変わることはない
                let plain = compute_coords_2d(&s.g, &LayoutParams::default()).unwrap();
                let before = verify_stereo_2d(&s.g, &plain);
                let wrong = verify_stereo_2d(&s.g, &s.coords);
                assert!(wrong.len() <= before.len(), "{text}: {wrong:?}");
                unreadable += usize::from(!wrong.is_empty());
                check_links(&s).unwrap_or_else(|e| panic!("{text}: {e}"));
                let d = draw_cxsmiles(&cx, &Style::acs_1996()).unwrap();
                assert!(d.width.is_finite() && d.height.is_finite(), "{text}");
            }
        }
        assert!(n > 700, "{n}");
        // 大環状の E/Z が平らに描けない、フタロシアニン類だけ
        assert!(unreadable <= 3, "{unreadable}");
    }
}
