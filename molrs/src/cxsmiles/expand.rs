//! Markush 構造の展開: `RG:` / `LOG`, `m:`, `Sg:`, `LN:`, `o1:` / `&1:` を具体的な分子にする。
//!
//! 分子をつなぎ替えても立体が崩れないように、`@` と `/` `\` は「結合の並びに対する
//! 向き」に直して持ち ([`Work::centers`], [`Work::doubles`])、最後に SMILES として
//! 書くときに戻す。

use std::collections::{BTreeMap, HashMap, HashSet};

use super::*;
use crate::graph::{aromatic_takes_double_bond, default_valences};
use crate::smarts::BondExpr;
use crate::smiles::{parse_smiles, AtomSpec, BondKind, Chirality};

/// [`CxSmiles::expand`] の設定。
#[derive(Debug, Clone)]
pub struct ExpandOptions {
    /// 結果の件数の上限。超えたら [`ChemError::Unsupported`]
    pub max_results: usize,
    /// 数字でない繰り返し数 (`n`, `m`, ...) に入れる値。書かれていない記号の
    /// 繰り返し単位は展開せず、`Sg:` のまま残す。同じ記号には同じ値が入る
    pub counts: HashMap<String, Vec<u32>>,
    /// `o1:` / `&1:` の立体異性体も分けるか。false なら基の指定を残す
    pub stereo: bool,
}

impl Default for ExpandOptions {
    fn default() -> Self {
        ExpandOptions {
            max_results: 10_000,
            counts: HashMap::new(),
            stereo: false,
        }
    }
}

type Res<T> = Result<T, ChemError>;

/// 集合をまたぐ結合: (結合, 内側の原子)。
type Crossing = (usize, usize);

/// メンバーの結合点: (番号, 相手の原子, 結合点の `*` とその結合)。
type AttachmentPoint = (u32, usize, Option<(usize, usize)>);

fn unsupported(msg: impl std::fmt::Display) -> ChemError {
    ChemError::Unsupported(format!("CXSMILES expansion: {msg}"))
}

impl CxSmiles {
    /// 可変部分を展開し、具体的な構造をすべて返す。
    ///
    /// - `RG:`: ラベル `_Rn` の `*` を各メンバーに置き換える。結合点は `_AP1` … を `LO:`
    ///   (なければ原子番号順) に対応させる。同じ `_Rn` が複数あれば別々に選ぶ。
    ///   `LOG` の出現数に入らなかった `_Rn` は H になる
    /// - `m:`: 置換できる H を持つ候補に置換基を付ける。置換基に `Sg:n` の回数があれば、
    ///   その数だけ付ける
    /// - `Sg:n`, `LN:`: 回数だけ繰り返す。0 回なら両隣を直接つなぐ
    ///
    /// 展開しきれない項目 (記号のままの回数、定義のない `_Rn`、配位結合の `m:` など) は
    /// 結果の拡張部に残る。座標・データ Sgroup・クエリの項目は引き継がない (座標が表す
    /// 立体は SMILES に反映する)。対称な位置に置いた同じ分子は重複して現れる。
    pub fn expand(&self, options: &ExpandOptions) -> Result<Vec<CxSmiles>, ChemError> {
        if self.reaction.is_some() {
            return Err(unsupported("reactions"));
        }
        let import = |g: &RGroup| {
            Ok(Group {
                label: g.label.clone(),
                members: g.members.iter().map(Work::import).collect::<Res<_>>()?,
            })
        };
        let ctx = Context {
            options,
            groups: &self
                .ext
                .r_groups
                .iter()
                .map(import)
                .collect::<Res<Vec<_>>>()?,
            logic: &self.ext.r_logic,
            query: None,
        };
        let expanded = ctx.expand(Work::import(self)?)?;
        expanded.iter().map(Work::export).collect()
    }
}

/// `_Rn` の定義。
pub(super) struct Group {
    pub label: String,
    pub members: Vec<Work>,
}

/// 展開しないで残す `m:` を選ぶ関数。
type Defer<'a> = dyn Fn(&Work, &Variable) -> bool + 'a;

pub(super) struct Context<'a> {
    pub options: &'a ExpandOptions,
    pub groups: &'a [Group],
    pub logic: &'a [RLogic],
    /// クエリを展開しているとき、照合のほうで扱える `m:` は展開しない
    pub query: Option<&'a Defer<'a>>,
}

#[derive(Clone)]
pub(super) struct Bond {
    pub a: usize,
    pub b: usize,
    kind: BondKind,
    /// クエリの式
    pub query: Option<BondExpr>,
    /// `C:` (供与側の原子) / `H:`。共有結合ではない
    pub coordinate: Option<usize>,
    pub hydrogen: Option<usize>,
}

impl Bond {
    pub fn other(&self, x: usize) -> usize {
        self.a + self.b - x
    }
    pub fn covalent(&self) -> bool {
        self.coordinate.is_none() && self.hydrogen.is_none()
    }
}

/// 立体の付いた二重結合。`ends` は (端の原子, 基準にする隣の結合)。
#[derive(Clone)]
pub(super) struct Double {
    pub bond: usize,
    pub ends: [(usize, usize); 2],
    pub cis: bool,
    /// クエリの `/?`: 立体が書かれていなくてもよい
    pub optional: bool,
}

#[derive(Clone)]
pub(super) struct Unit {
    sgroup: PolymerSgroup,
    /// 展開できないと分かったもの
    kept: bool,
}

#[derive(Clone)]
pub(super) struct Variable {
    pub atom: usize,
    pub endpoints: Vec<usize>,
    kept: bool,
}

/// 展開途中の分子。消した原子・結合は None にして番号を保つ。
#[derive(Clone)]
pub(super) struct Work {
    pub atoms: Vec<Option<AtomSpec>>,
    labels: Vec<String>,
    pub bonds: Vec<Option<Bond>>,
    /// 中心 → (4 つの隣, 先頭から見て残りが反時計回りか)。None は H か孤立電子対
    pub centers: BTreeMap<usize, ([Option<usize>; 4], bool)>,
    pub doubles: Vec<Double>,
    pub units: Vec<Unit>,
    pub links: Vec<LinkNode>,
    pub variables: Vec<Variable>,
    stereo_groups: Vec<StereoGroup>,
    /// 中心 → 配位子の結合の順
    ligands: BTreeMap<usize, Vec<usize>>,
    legacy_points: Vec<(u8, Vec<usize>)>,
    symbols: HashMap<String, u32>,
    /// 出現数を決めた `_Rn` → その数
    occupied: HashMap<String, usize>,
    inserted: usize,
    /// `restH` で `_Rn` が H になった相手の原子
    pub capped: Vec<usize>,
    /// 消えた `_Rn` や `m:` の仮想原子 → 代わりに入った原子
    trace: HashMap<usize, usize>,
}

impl Work {
    pub fn import(cx: &CxSmiles) -> Res<Work> {
        let mol = graph::with_stereo(cx)?;
        let mut bonds: Vec<Option<Bond>> = mol
            .bonds
            .iter()
            .map(|b| {
                let marked = matches!(b.kind, BondKind::Up | BondKind::Down);
                Some(Bond {
                    a: b.a,
                    b: b.b,
                    kind: if marked { BondKind::Single } else { b.kind },
                    coordinate: None,
                    hydrogen: None,
                    query: None,
                })
            })
            .collect();
        for c in &cx.ext.coordinate_bonds {
            bonds[c.bond].as_mut().expect("imported").coordinate = Some(c.atom);
        }
        for h in &cx.ext.hydrogen_bonds {
            bonds[h.bond].as_mut().expect("imported").hydrogen = Some(h.atom);
        }
        let mut centers = BTreeMap::new();
        for (c, atom) in mol.atoms.iter().enumerate() {
            let Some(chirality) = atom.chirality else {
                continue;
            };
            let mut order: Vec<Option<usize>> =
                mol.neighbor_order[c].iter().map(|&b| Some(b)).collect();
            if order.len() == 3 {
                order.insert(coords::implicit_slot(&mol, c), None);
            }
            if let Ok(order) = <[Option<usize>; 4]>::try_from(order) {
                centers.insert(c, (order, chirality == Chirality::Anticlockwise));
            }
        }
        let mut doubles = Vec::new();
        for (b, bond) in mol.bonds.iter().enumerate() {
            if bond.kind != BondKind::Double {
                continue;
            }
            let Some(cis) = graph::written_cis(&mol, b) else {
                continue;
            };
            let smallest = |x: usize| {
                let others = mol.neighbor_order[x].iter().filter(|&&e| e != b);
                let other = |e: &usize| mol.bonds[*e].a + mol.bonds[*e].b - x;
                (x, others.copied().min_by_key(other).expect("marked"))
            };
            doubles.push(Double {
                bond: b,
                ends: [smallest(bond.a), smallest(bond.b)],
                cis,
                optional: false,
            });
        }
        let bond_to = |c: usize, x: usize| {
            let mut around = mol.neighbor_order[c].iter();
            around.find(|&&b| mol.bonds[b].a + mol.bonds[b].b - c == x)
        };
        let ligands = cx.ext.ligand_orders.iter().map(|(c, order)| {
            let bonds: Option<Vec<usize>> =
                order.iter().map(|&x| bond_to(*c, x).copied()).collect();
            let bonds = bonds.ok_or_else(|| unsupported("LO: names an atom that is not bonded"))?;
            Ok((*c, bonds))
        });
        let ligands = ligands.collect::<Res<_>>()?;
        let mut labels = cx.ext.atom_labels.clone();
        labels.resize(mol.atoms.len(), String::new());
        Ok(Work {
            labels,
            bonds,
            centers,
            doubles,
            units: cx
                .ext
                .sgroups
                .iter()
                .filter_map(|s| match s {
                    Sgroup::Polymer(p) => Some(Unit {
                        sgroup: p.clone(),
                        kept: p.kind != PolymerKind::Sru || p.atoms.is_empty(),
                    }),
                    Sgroup::Data(_) => None,
                })
                .collect(),
            links: cx.ext.link_nodes.clone(),
            variables: cx
                .ext
                .multicenters
                .iter()
                .map(|m| Variable {
                    atom: m.atom,
                    endpoints: m.endpoints.clone(),
                    kept: false,
                })
                .collect(),
            stereo_groups: cx.ext.stereo_groups.clone(),
            ligands,
            legacy_points: cx.ext.legacy_attachment_points.clone(),
            symbols: HashMap::new(),
            occupied: HashMap::new(),
            inserted: 0,
            capped: Vec::new(),
            trace: HashMap::new(),
            atoms: mol.atoms.into_iter().map(Some).collect(),
        })
    }

    // ---- 参照と編集の基本操作 ----

    pub fn bond(&self, b: usize) -> &Bond {
        self.bonds[b].as_ref().expect("live bond")
    }

    fn atom(&self, a: usize) -> &AtomSpec {
        self.atoms[a].as_ref().expect("live atom")
    }

    pub fn live_bonds(&self) -> impl Iterator<Item = (usize, &Bond)> {
        let bonds = self.bonds.iter().enumerate();
        bonds.filter_map(|(i, b)| Some((i, b.as_ref()?)))
    }

    pub fn around(&self, x: usize) -> Vec<usize> {
        self.live_bonds()
            .filter(|(_, b)| b.a == x || b.b == x)
            .map(|(i, _)| i)
            .collect()
    }

    /// 原子集合の内と外をまたぐ結合: (結合, 内側の原子)。
    fn crossing(&self, set: &HashSet<usize>) -> Vec<(usize, usize)> {
        self.live_bonds()
            .filter(|(_, b)| set.contains(&b.a) != set.contains(&b.b))
            .map(|(i, b)| (i, if set.contains(&b.a) { b.a } else { b.b }))
            .collect()
    }

    /// 原子 `x` の立体と配位子順が指す隣を `old` から `new` に付け替える。
    /// `new` が None なら、そこは H になる。
    fn replace_neighbor(&mut self, x: usize, old: Option<usize>, new: Option<usize>) {
        if let Some((order, _)) = self.centers.get_mut(&x) {
            if let Some(slot) = order.iter_mut().find(|s| **s == old) {
                *slot = new;
            }
            if order.iter().filter(|s| s.is_none()).count() > 1 {
                self.centers.remove(&x);
            }
        }
        if let Some(old) = old {
            if let Some(order) = self.ligands.get_mut(&x) {
                match new {
                    Some(new) => order
                        .iter_mut()
                        .filter(|b| **b == old)
                        .for_each(|b| *b = new),
                    None => order.retain(|b| *b != old),
                }
            }
            let around = self.around(x);
            self.doubles.retain_mut(|d| {
                let Some(end) = d.ends.iter_mut().find(|e| **e == (x, old)) else {
                    return true;
                };
                if let Some(new) = new {
                    end.1 = new;
                    return true;
                }
                // 基準の置換基が消えたら、もう一方の置換基で表し直す
                let rest = around.iter().find(|&&b| b != old && b != d.bond);
                match rest {
                    Some(&b) => {
                        end.1 = b;
                        d.cis = !d.cis;
                        true
                    }
                    None => false,
                }
            });
        }
    }

    /// 結合 `b` の端 `from` を `to` に移す。両端の立体の参照は呼び出し側で直す。
    fn rewire(&mut self, b: usize, from: usize, to: usize) {
        let bond = self.bonds[b].as_mut().expect("live bond");
        if bond.a == from {
            bond.a = to;
        } else {
            bond.b = to;
        }
        for first in [&mut bond.coordinate, &mut bond.hydrogen] {
            if *first == Some(from) {
                *first = Some(to);
            }
        }
        if bond.kind == BondKind::Elided {
            bond.kind = BondKind::Single; // 芳香族どうしがつながっても単結合
        }
    }

    fn remove(&mut self, set: &HashSet<usize>) {
        for &x in set {
            self.atoms[x] = None;
            self.centers.remove(&x);
            self.ligands.remove(&x);
        }
        for b in &mut self.bonds {
            if b.as_ref()
                .is_some_and(|b| set.contains(&b.a) || set.contains(&b.b))
            {
                *b = None;
            }
        }
        let live = |b: &usize| self.bonds[*b].is_some();
        self.doubles
            .retain(|d| live(&d.bond) && d.ends.iter().all(|(x, b)| !set.contains(x) && live(b)));
        for u in &mut self.units {
            u.sgroup.atoms.retain(|x| !set.contains(x));
        }
        self.units.retain(|u| !u.sgroup.atoms.is_empty());
        self.links.retain(|l| !set.contains(&l.atom));
        self.variables.retain(|v| !set.contains(&v.atom));
        for v in &mut self.variables {
            v.endpoints.retain(|x| !set.contains(x));
        }
        for g in &mut self.stereo_groups {
            g.atoms.retain(|x| !set.contains(x));
        }
        self.stereo_groups.retain(|g| !g.atoms.is_empty());
    }

    /// 原子集合を複製する。返り値は 元の原子 → 複製。
    ///
    /// またぐ結合は複製せず、複製側の立体は元の結合番号を指したままにする。集合を
    /// 含む繰り返し単位には複製も加え、集合に含まれる単位は単位ごと複製する。
    fn copy(&mut self, set: &HashSet<usize>) -> HashMap<usize, usize> {
        let mut sorted: Vec<usize> = set.iter().copied().collect();
        sorted.sort_unstable();
        let mut map = HashMap::new();
        for &x in &sorted {
            map.insert(x, self.atoms.len());
            self.atoms.push(self.atoms[x].clone());
            self.labels.push(self.labels[x].clone());
        }
        let to = |x: usize| map.get(&x).copied().unwrap_or(x);
        let mut bond_map = HashMap::new();
        for i in 0..self.bonds.len() {
            let Some(b) = self.bonds[i].clone() else {
                continue;
            };
            if set.contains(&b.a) && set.contains(&b.b) {
                bond_map.insert(i, self.bonds.len());
                self.bonds.push(Some(Bond {
                    a: to(b.a),
                    b: to(b.b),
                    kind: b.kind,
                    coordinate: b.coordinate.map(to),
                    hydrogen: b.hydrogen.map(to),
                    query: b.query,
                }));
            }
        }
        let bond_to = |b: usize| bond_map.get(&b).copied().unwrap_or(b);
        for &x in &sorted {
            if let Some((order, ccw)) = self.centers.get(&x).copied() {
                self.centers
                    .insert(to(x), (order.map(|b| b.map(bond_to)), ccw));
            }
            if let Some(order) = self.ligands.get(&x) {
                let order = order.iter().map(|&b| bond_to(b)).collect();
                self.ligands.insert(to(x), order);
            }
        }
        let inside: Vec<Double> = self
            .doubles
            .iter()
            .filter(|d| bond_map.contains_key(&d.bond))
            .map(|d| Double {
                bond: bond_to(d.bond),
                ends: d.ends.map(|(x, b)| (to(x), bond_to(b))),
                ..*d
            })
            .collect();
        self.doubles.extend(inside);
        let mut new_units = Vec::new();
        for u in &mut self.units {
            let atoms = &mut u.sgroup.atoms;
            if atoms.iter().all(|x| set.contains(x)) && atoms.len() < set.len() {
                let mut copy = u.clone();
                copy.sgroup.atoms.iter_mut().for_each(|x| *x = to(*x));
                new_units.push(copy);
            } else {
                let new: Vec<usize> = atoms.iter().filter_map(|x| map.get(x).copied()).collect();
                atoms.extend(new);
            }
        }
        self.units.extend(new_units);
        for l in self.links.clone() {
            if set.contains(&l.atom) {
                let outer = l.outer.map(|(a, b)| (to(a), to(b)));
                self.links.push(LinkNode {
                    atom: to(l.atom),
                    outer,
                    ..l
                });
            }
        }
        for v in self.variables.clone() {
            if set.contains(&v.atom) {
                self.variables.push(Variable {
                    atom: to(v.atom),
                    endpoints: v.endpoints.iter().map(|&x| to(x)).collect(),
                    kept: v.kept,
                });
            }
        }
        for g in &mut self.stereo_groups {
            let new: Vec<usize> = g.atoms.iter().filter_map(|x| map.get(x).copied()).collect();
            g.atoms.extend(new);
        }
        map
    }

    /// 置換に使える H の数。
    fn hydrogens(&self, x: usize) -> u8 {
        let atom = self.atom(x);
        if atom.symbol == "*" {
            return u8::MAX; // 何の原子か分からないので妨げない
        }
        if let Some(h) = atom.explicit_h {
            return h;
        }
        let orders = self.around(x).into_iter().map(|b| self.bond(b));
        let base: usize = orders
            .filter(|b| b.covalent())
            .map(|b| match b.kind {
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                _ => 1,
            })
            .sum();
        let extra = atom.aromatic && aromatic_takes_double_bond(&atom.symbol);
        let v = base + usize::from(extra);
        let mut valences = default_valences(&atom.symbol).iter();
        valences
            .find(|&&t| t as usize >= v)
            .map_or(0, |&t| t - v as u8)
    }

    /// 新しい結合のために角括弧原子の H を 1 つ減らす (他は H 数が自動で決まる)。
    fn take_hydrogen(&mut self, x: usize) {
        if let Some(h) = self.atoms[x].as_mut().and_then(|a| a.explicit_h.as_mut()) {
            *h = h.saturating_sub(1);
        }
    }

    fn give_hydrogen(&mut self, x: usize) {
        let atom = self.atoms[x].as_mut().expect("live atom");
        if let (Some(h), true) = (&mut atom.explicit_h, atom.symbol != "*") {
            *h += 1;
        }
    }

    /// 1 本の結合でつながった集合を取り除き、結合先を H にする。
    fn cut(&mut self, set: &HashSet<usize>) {
        for (b, inner) in self.crossing(set) {
            let outer = self.bond(b).other(inner);
            self.replace_neighbor(outer, Some(b), None);
            self.give_hydrogen(outer);
        }
        self.remove(set);
    }

    /// 元の原子 `x` の、展開後の番号。`_Rn` は結合点の相手、`m:` の仮想原子は選んだ
    /// 候補を指す。何も入らなかったら None。
    pub fn resolve(&self, mut x: usize) -> Option<usize> {
        while self.atoms[x].is_none() {
            x = *self.trace.get(&x)?;
        }
        Some(x)
    }

    // ---- 展開 ----

    /// 可変部分を 1 つ選んで分岐する。なければ None。
    fn step(&self, ctx: &Context) -> Res<Option<Vec<Work>>> {
        if let Some(i) = self.variables.iter().position(|v| !v.kept) {
            return self.place_variable(i, ctx).map(Some);
        }
        let pending = self.units.iter().enumerate().filter(|(_, u)| !u.kept);
        // 入れ子は内側から
        if let Some((i, _)) = pending.min_by_key(|(_, u)| u.sgroup.atoms.len()) {
            return self.repeat_unit(i, ctx).map(Some);
        }
        if !self.links.is_empty() {
            return self.repeat_link().map(Some);
        }
        for (x, label) in self.labels.iter().enumerate() {
            if self.atoms[x].as_ref().is_some_and(|a| a.symbol == "*") {
                if let Some(group) = ctx.groups.iter().find(|g| g.label == *label) {
                    return self.fill_r_group(x, group, ctx).map(Some);
                }
            }
        }
        if ctx.options.stereo {
            let relative = |g: &StereoGroup| g.kind != StereoGroupKind::Absolute;
            if let Some(i) = self.stereo_groups.iter().position(relative) {
                let mut same = self.clone();
                let group = same.stereo_groups.remove(i);
                let mut inverted = same.clone();
                for x in group.atoms {
                    if let Some((_, ccw)) = inverted.centers.get_mut(&x) {
                        *ccw = !*ccw;
                    }
                }
                return Ok(Some(vec![same, inverted]));
            }
        }
        Ok(None)
    }

    /// 回数の欄の値。記号に値が渡されていれば、値ごとに分岐する。
    fn counts(&self, subscript: &str, ctx: &Context) -> Counts {
        if let Some(v) = parse_counts(subscript) {
            return Counts::Known(v);
        }
        if let Some(&v) = self.symbols.get(subscript) {
            return Counts::Known(vec![v]);
        }
        let Some(values) = ctx.options.counts.get(subscript) else {
            return Counts::Unknown;
        };
        let assign = values.iter().map(|&v| {
            let mut w = self.clone();
            w.symbols.insert(subscript.to_string(), v);
            w
        });
        Counts::Branch(assign.collect())
    }

    fn place_variable(&self, i: usize, ctx: &Context) -> Res<Vec<Work>> {
        let mut base = self.clone();
        base.variables[i].kept = true;
        if ctx.query.is_some_and(|f| f(self, &self.variables[i])) {
            return Ok(vec![base]);
        }
        let v = self.variables[i].atom;
        let around = self.around(v);
        let &[b] = &around[..] else {
            return Ok(vec![base]);
        };
        // 仮想原子は `*` とは限らない (IP5-M などは `*C.… |m:1:…|` と `C` で書く)
        if !self.bond(b).covalent() {
            return Ok(vec![base]); // ハプト配位など
        }
        let substituent = self.bond(b).other(v);
        // 置換基全体に掛かる回数は、環に付く数を表す
        let whole = self.units.iter().position(|u| {
            let set: HashSet<usize> = u.sgroup.atoms.iter().copied().filter(|&x| x != v).collect();
            set.contains(&substituent) && !u.kept && {
                let crossing = self.crossing(&set);
                crossing.len() == 1 && crossing[0].0 == b
            }
        });
        let (set, counts) = match whole {
            None => (HashSet::new(), vec![1]),
            Some(u) => match self.counts(&self.units[u].sgroup.subscript, ctx) {
                Counts::Known(counts) => {
                    let unit = base.units.remove(u);
                    let mut set: HashSet<usize> = unit.sgroup.atoms.into_iter().collect();
                    set.insert(v);
                    (set, counts)
                }
                Counts::Branch(works) => return Ok(works),
                Counts::Unknown => {
                    base.units[u].kept = true;
                    return Ok(vec![base]);
                }
            },
        };
        let endpoints = base.variables.remove(i).endpoints;
        let mut out = Vec::new();
        for count in counts {
            if count == 0 {
                let mut w = base.clone();
                w.remove(&set);
                out.push(w);
                continue;
            }
            // (構造, 次に置く仮想原子と結合, 使える候補の先頭)
            let mut w = base.clone();
            let mut sites = vec![v];
            for _ in 1..count {
                sites.push(w.copy(&set)[&v]);
            }
            let mut partial = vec![(w, 0)];
            for site in sites {
                let mut next = Vec::new();
                for (w, first) in &partial {
                    for (k, &e) in endpoints.iter().enumerate().skip(*first) {
                        let b = w.around(site)[0];
                        // 両端とも位置が可変の結合は、同じ原子や結合済みの原子に戻れない
                        let start = w.bond(b).other(site);
                        let taken = |&b: &usize| w.bond(b).other(start) == e;
                        if w.hydrogens(e) == 0 || start == e || w.around(start).iter().any(taken) {
                            continue;
                        }
                        let mut w = w.clone();
                        w.rewire(b, site, e);
                        w.trace.insert(site, e);
                        w.remove(&HashSet::from([site]));
                        w.replace_neighbor(e, None, Some(b));
                        w.take_hydrogen(e);
                        next.push((w, k));
                    }
                    if next.len() > ctx.options.max_results {
                        return Err(unsupported("too many positions"));
                    }
                }
                partial = next;
            }
            out.extend(partial.into_iter().map(|(w, _)| w));
        }
        if out.is_empty() {
            return Err(unsupported("m: has no position with a free hydrogen"));
        }
        Ok(out)
    }

    fn repeat_unit(&self, i: usize, ctx: &Context) -> Res<Vec<Work>> {
        let unit = &self.units[i].sgroup;
        let mut base = self.clone();
        base.units[i].kept = true;
        let set: HashSet<usize> = unit.atoms.iter().copied().collect();
        let crossing = self.crossing(&set);
        if crossing.len() > 2 || crossing.iter().any(|&(b, _)| !self.bond(b).covalent()) {
            return Ok(vec![base]); // 梯子型など
        }
        let subscript = match unit.subscript.as_str() {
            "" => "n", // 空なら型のキーワードと同じ
            s => s,
        };
        let counts = match self.counts(subscript, ctx) {
            Counts::Known(counts) => counts,
            Counts::Branch(works) => return Ok(works),
            Counts::Unknown => return Ok(vec![base]),
        };
        let flip = match unit.superscript.as_str() {
            "" | "ht" => Some(false),
            "hh" => Some(true),
            _ => None,
        };
        let ends = match (&crossing[..], flip) {
            (&[first, second], Some(flip)) => Some((first, second, flip)),
            _ if counts.iter().all(|&c| c <= 1) => None,
            _ => return Ok(vec![base]), // つなぎ方が決まらない
        };
        base.units.remove(i);
        let one = |&count: &u32| base.repeated(&set, count, ends, &crossing);
        counts.iter().map(one).collect()
    }

    fn repeat_link(&self) -> Res<Vec<Work>> {
        let mut base = self.clone();
        let link = base.links.remove(0);
        let around = self.around(link.atom);
        let to = |x: usize| {
            around
                .iter()
                .copied()
                .find(|&b| self.bond(b).other(link.atom) == x)
        };
        let outer = match link.outer {
            Some((a, b)) => to(a).zip(to(b)),
            None => match around[..] {
                [a, b] => Some((a, b)),
                _ => None,
            },
        };
        let (first, second) = outer.ok_or_else(|| unsupported("LN: outer atoms are not bonded"))?;
        // 外側の 2 原子に向かわない枝も一緒に繰り返す
        let mut set = HashSet::from([link.atom]);
        let mut stack = vec![link.atom];
        while let Some(x) = stack.pop() {
            for b in self.around(x) {
                let y = self.bond(b).other(x);
                if b != first && b != second && set.insert(y) {
                    stack.push(y);
                }
            }
        }
        let crossing = self.crossing(&set);
        if crossing.len() != 2 || crossing.iter().any(|&(b, _)| !self.bond(b).covalent()) {
            return Err(unsupported(
                "LN: branches of the link node reach its outer atoms",
            ));
        }
        if link.min > link.max {
            return Err(unsupported("LN: minimum exceeds maximum"));
        }
        let ends = Some((crossing[0], crossing[1], false));
        (link.min..=link.max)
            .map(|count| base.repeated(&set, count, ends, &crossing))
            .collect()
    }

    /// 集合を `count` 回つなげた構造。`ends` は (結合, 内側の原子) の両端と、
    /// 1 つおきに裏返すか。
    fn repeated(
        &self,
        set: &HashSet<usize>,
        count: u32,
        ends: Option<(Crossing, Crossing, bool)>,
        crossing: &[Crossing],
    ) -> Res<Work> {
        const MAX_ATOMS: usize = 10_000;
        if set.len().saturating_mul(count as usize) > MAX_ATOMS {
            return Err(unsupported("repeat count is too large"));
        }
        let mut w = self.clone();
        if count == 0 {
            if let &[(first, head), (second, tail)] = crossing {
                let (x, y) = (w.bond(first).other(head), w.bond(second).other(tail));
                if x == y || w.around(x).iter().any(|&b| w.bond(b).other(x) == y) {
                    return Err(unsupported("zero repeats would double a bond"));
                }
                w.rewire(first, head, y);
                w.replace_neighbor(y, Some(second), Some(first));
                w.remove(set);
            } else {
                w.cut(set);
            }
            return Ok(w);
        }
        let Some(((first, head), (second, tail), flip)) = ends else {
            return Ok(w);
        };
        let mut last = tail;
        for i in 1..count {
            // 元の集合はこの時点で 2 つ目以降とつながっているが、`second` は常に
            // 最後の単位の出口なので、複製の立体は (first, second) を指している
            let map = self.copy_into(&mut w, set);
            let (enter, exit, enter_bond) = if flip && i % 2 == 1 {
                (map[&tail], map[&head], second)
            } else {
                (map[&head], map[&tail], first)
            };
            let joint = w.bonds.len();
            let mut kind = self.bond(first).kind;
            if kind == BondKind::Elided {
                kind = BondKind::Single;
            }
            w.bonds.push(Some(Bond {
                a: last,
                b: enter,
                kind,
                coordinate: None,
                hydrogen: None,
                query: self.bond(first).query.clone(),
            }));
            w.replace_neighbor(last, Some(second), Some(joint));
            w.replace_neighbor(enter, Some(enter_bond), Some(joint));
            if enter_bond == second {
                w.replace_neighbor(exit, Some(first), Some(second));
            }
            w.rewire(second, last, exit);
            last = exit;
        }
        Ok(w)
    }

    /// `self` (つなぎ替える前) の集合を `w` に複製する。
    fn copy_into(&self, w: &mut Work, set: &HashSet<usize>) -> HashMap<usize, usize> {
        // 出口側の立体の参照が書き換わった元の単位ではなく、手つかずの単位を写す
        let saved: Vec<_> = set
            .iter()
            .map(|&x| (x, w.centers.get(&x).copied(), w.ligands.get(&x).cloned()))
            .collect();
        let doubles = std::mem::replace(&mut w.doubles, self.doubles.clone());
        for &x in set {
            match self.centers.get(&x) {
                Some(&c) => w.centers.insert(x, c),
                None => w.centers.remove(&x),
            };
            if let Some(l) = self.ligands.get(&x) {
                w.ligands.insert(x, l.clone());
            }
        }
        let map = w.copy(set);
        let copied = w.doubles.split_off(self.doubles.len());
        w.doubles = doubles;
        w.doubles.extend(copied);
        for (x, center, ligands) in saved {
            match center {
                Some(c) => w.centers.insert(x, c),
                None => w.centers.remove(&x),
            };
            if let Some(l) = ligands {
                w.ligands.insert(x, l);
            }
        }
        map
    }

    fn fill_r_group(&self, x: usize, group: &Group, ctx: &Context) -> Res<Vec<Work>> {
        const MAX_INSERTED: usize = 200;
        if self.inserted >= MAX_INSERTED {
            return Err(unsupported("R-group definitions are recursive"));
        }
        if !self.occupied.contains_key(&group.label) {
            return self.choose_occupied(group, ctx);
        }
        let ligands = match self.ligands.get(&x) {
            Some(order) => order.clone(),
            None => {
                let mut around = self.around(x);
                around.sort_by_key(|&b| self.bond(b).other(x));
                around
            }
        };
        let fill = |m: &Work| self.insert_member(x, &ligands, m, &group.label);
        group.members.iter().map(fill).collect()
    }

    /// `LOG` の出現数に合わせて、どの `_Rn` を埋めてどれを H にするか選ぶ。
    fn choose_occupied(&self, group: &Group, ctx: &Context) -> Res<Vec<Work>> {
        let live = |&x: &usize| self.atoms[x].is_some() && self.labels[x] == group.label;
        let sites: Vec<usize> = (0..self.atoms.len()).filter(live).collect();
        let logic = ctx.logic.iter().find(|l| l.label == group.label);
        let allowed = |n: usize| match logic {
            None => Ok(n == sites.len()),
            // 残りを H とする指定がなければ、全部埋められるときは全部埋める
            Some(l) if ctx.query.is_none() && !l.rest_h && in_range(&l.range, sites.len())? => {
                Ok(n == sites.len())
            }
            Some(l) => in_range(&l.range, n),
        };
        if sites.len() > 16 && logic.is_some() {
            return Err(unsupported("too many sites for R-logic"));
        }
        let mut out = Vec::new();
        let subsets = if logic.is_some() {
            1u32 << sites.len()
        } else {
            1
        };
        for skipped in 0..subsets {
            let n = sites.len() - skipped.count_ones() as usize;
            if !allowed(n)? {
                continue;
            }
            let mut w = self.clone();
            for (k, &x) in sites.iter().enumerate() {
                if skipped >> k & 1 == 1 {
                    if logic.is_some_and(|l| l.rest_h) {
                        let outer = w.around(x).into_iter().map(|b| w.bond(b).other(x));
                        let outer: Vec<usize> = outer.collect();
                        w.capped.extend(outer);
                    }
                    w.cut(&HashSet::from([x]));
                }
            }
            w.occupied.insert(group.label.clone(), n);
            out.push(w);
        }
        Ok(out)
    }

    fn insert_member(&self, x: usize, ligands: &[usize], member: &Work, label: &str) -> Res<Work> {
        let mut w = self.clone();
        w.inserted += 1;
        let da = w.atoms.len();
        w.append(member.clone());
        let mut points: Vec<AttachmentPoint> = Vec::new();
        for p in da..w.atoms.len() {
            if let LabelKind::AttachmentPoint(n) = LabelKind::of(&w.labels[p]) {
                let around = w.around(p);
                let &[b] = &around[..] else {
                    return Err(unsupported(format_args!(
                        "attachment point of {label} needs exactly one bond"
                    )));
                };
                points.push((n.unwrap_or(1), w.bond(b).other(p), Some((p, b))));
            }
        }
        for (kind, atoms) in w.legacy_points.split_off(self.legacy_points.len()) {
            for a in atoms {
                let numbers: &[u32] = if kind == 3 { &[1, 2] } else { &[kind as u32] };
                points.extend(numbers.iter().map(|&n| (n, a, None)));
            }
        }
        if points.is_empty() && w.atoms.len() == da + 1 {
            // 仕様書の例 `_R1={C},{N}` のように結合点のない 1 原子
            points.extend((1..=ligands.len() as u32).map(|n| (n, da, None)));
        }
        points.sort_by_key(|p| p.0);
        if points.len() != ligands.len() {
            return Err(unsupported(format_args!(
                "{label} has {} bonds but a member has {} attachment points",
                ligands.len(),
                points.len()
            )));
        }
        if let Some(p) = points.first() {
            w.trace.insert(x, p.1);
        }
        for (&b, &(_, to, star)) in ligands.iter().zip(&points) {
            if w.bond(b).other(x) == x {
                return Err(unsupported("bond between two R-group sites"));
            }
            w.rewire(b, x, to);
            match star {
                Some((p, old)) => {
                    let Bond { kind, query, .. } = w.bond(old).clone();
                    let bond = w.bonds[b].as_mut().expect("live bond");
                    if matches!(bond.query, Some(BondExpr::Default)) {
                        bond.query = query;
                    }
                    if bond.kind == BondKind::Single && kind != BondKind::Elided {
                        bond.kind = kind;
                    }
                    w.replace_neighbor(to, Some(old), Some(b));
                    w.remove(&HashSet::from([p]));
                }
                None => {
                    w.replace_neighbor(to, None, Some(b));
                    w.take_hydrogen(to);
                }
            }
        }
        // `_Rn` が二重結合の端だった場合、1 つの原子に置き換わるなら立体は引き継げる
        if let Some(&(_, to, _)) = points.first() {
            if points.iter().all(|p| p.1 == to) {
                let ends = w.doubles.iter_mut().flat_map(|d| &mut d.ends);
                ends.filter(|e| e.0 == x).for_each(|e| e.0 = to);
            }
        }
        // `_Rn` を含む繰り返し単位には、入れたメンバーも含める
        for u in &mut w.units {
            if u.sgroup.atoms.contains(&x) {
                u.sgroup.atoms.extend(da..w.atoms.len());
            }
        }
        w.remove(&HashSet::from([x]));
        let live = w.atoms.iter().map(Option::is_some).collect::<Vec<_>>();
        for u in &mut w.units {
            u.sgroup.atoms.retain(|&x| live[x]);
        }
        Ok(w)
    }

    /// 別の分子を、番号をずらして後ろに加える。
    fn append(&mut self, m: Work) {
        let (da, db) = (self.atoms.len(), self.bonds.len());
        self.atoms.extend(m.atoms);
        self.labels.extend(m.labels);
        self.bonds.extend(m.bonds.into_iter().map(|b| {
            b.map(|b| Bond {
                a: b.a + da,
                b: b.b + da,
                kind: b.kind,
                coordinate: b.coordinate.map(|x| x + da),
                hydrogen: b.hydrogen.map(|x| x + da),
                query: b.query,
            })
        }));
        let centers = m.centers.into_iter();
        self.centers
            .extend(centers.map(|(x, (o, ccw))| (x + da, (o.map(|b| b.map(|b| b + db)), ccw))));
        self.doubles.extend(m.doubles.into_iter().map(|d| Double {
            bond: d.bond + db,
            ends: d.ends.map(|(x, b)| (x + da, b + db)),
            ..d
        }));
        let shift = |v: Vec<usize>, d: usize| v.into_iter().map(|x| x + d).collect::<Vec<_>>();
        self.units.extend(m.units.into_iter().map(|mut u| {
            u.sgroup.atoms = shift(std::mem::take(&mut u.sgroup.atoms), da);
            u
        }));
        self.links.extend(m.links.into_iter().map(|l| LinkNode {
            atom: l.atom + da,
            outer: l.outer.map(|(a, b)| (a + da, b + da)),
            ..l
        }));
        self.variables
            .extend(m.variables.into_iter().map(|v| Variable {
                atom: v.atom + da,
                endpoints: shift(v.endpoints, da),
                kept: v.kept,
            }));
        // メンバーの立体の基は、本体の同じ番号の基とは別物
        let number = |g: &StereoGroup| match g.kind {
            StereoGroupKind::Absolute => 0,
            StereoGroupKind::Or(n) | StereoGroupKind::And(n) => n,
        };
        let used = self.stereo_groups.iter().map(number).max().unwrap_or(0);
        self.stereo_groups
            .extend(m.stereo_groups.into_iter().map(|g| StereoGroup {
                kind: match g.kind {
                    StereoGroupKind::Absolute => StereoGroupKind::Absolute,
                    StereoGroupKind::Or(n) => StereoGroupKind::Or(n + used),
                    StereoGroupKind::And(n) => StereoGroupKind::And(n + used),
                },
                atoms: shift(g.atoms, da),
            }));
        let ligands = m.ligands.into_iter();
        self.ligands
            .extend(ligands.map(|(x, order)| (x + da, shift(order, db))));
        let points = m.legacy_points.into_iter();
        self.legacy_points
            .extend(points.map(|(k, atoms)| (k, shift(atoms, da))));
    }

    // ---- 書き出し ----

    fn export(&self) -> Res<CxSmiles> {
        // 生きている原子と結合だけに詰める
        let live: Vec<usize> = (0..self.atoms.len())
            .filter(|&x| self.atoms[x].is_some())
            .collect();
        let number: HashMap<usize, usize> = live.iter().enumerate().map(|(i, &x)| (x, i)).collect();
        let mut mol = ParsedMolecule {
            atoms: live.iter().map(|&x| self.atom(x).clone()).collect(),
            bonds: Vec::new(),
            neighbor_order: vec![Vec::new(); live.len()],
        };
        let mut bond_number = HashMap::new();
        for (i, b) in self.live_bonds() {
            let (a, c) = (number[&b.a], number[&b.b]);
            bond_number.insert(i, mol.bonds.len());
            mol.neighbor_order[a].push(mol.bonds.len());
            mol.neighbor_order[c].push(mol.bonds.len());
            mol.bonds.push(crate::smiles::BondSpec {
                a,
                b: c,
                kind: b.kind,
                ring_closure: None,
            });
        }
        let listed: Vec<(usize, bool)> = self
            .doubles
            .iter()
            .map(|d| {
                let b = bond_number[&d.bond];
                let mut cis = d.cis;
                for (x, sub) in d.ends {
                    let x = number[&x];
                    let other = |e: usize| mol.bonds[e].a + mol.bonds[e].b - x;
                    let others = mol.neighbor_order[x].iter().filter(|&&e| e != b);
                    let smallest = others.map(|&e| other(e)).min();
                    cis ^= smallest != Some(other(bond_number[&sub]));
                }
                (b, !cis)
            })
            .collect();
        graph::mark_double_bonds(&mut mol, &listed)?;
        let mut centers = vec![None; live.len()];
        for (x, (order, ccw)) in &self.centers {
            let x = number[x];
            // 有機サブセットの表記には `@` を書けないので、H 数を明示する
            if mol.atoms[x].explicit_h.is_none() {
                mol.atoms[x].explicit_h = Some(self.hydrogens(live[x]));
                mol.atoms[x].bracket = true;
            }
            centers[x] = Some((order.map(|b| b.map(|b| bond_number[&b])), *ccw));
        }
        let (smiles, order) = write::smiles(&mol, &centers);
        let mol = parse_smiles(&smiles)?;
        let mut position = vec![0; live.len()];
        for (i, &x) in order.iter().enumerate() {
            position[x] = i;
        }
        let at = |x: &usize| position[number[x]];
        let all = |v: &[usize]| {
            let mut v: Vec<usize> = v.iter().map(at).collect();
            v.sort_unstable();
            v
        };
        let bond_of = |b: &Bond, first: usize| {
            let (x, y) = (at(&b.a), at(&b.b));
            let same = |s: &crate::smiles::BondSpec| (s.a, s.b) == (x, y) || (s.a, s.b) == (y, x);
            AtomBond {
                atom: at(&first),
                bond: mol.bonds.iter().position(same).expect("written bond"),
            }
        };
        let live_bonds = || self.live_bonds().map(|(_, b)| b);
        let mut ext = CxExtension {
            sgroups: self
                .units
                .iter()
                .map(|u| {
                    Sgroup::Polymer(PolymerSgroup {
                        atoms: all(&u.sgroup.atoms),
                        head_bonds: Vec::new(),
                        tail_bonds: Vec::new(),
                        brackets: Vec::new(),
                        ..u.sgroup.clone()
                    })
                })
                .collect(),
            multicenters: self
                .variables
                .iter()
                .map(|v| Multicenter {
                    atom: at(&v.atom),
                    endpoints: all(&v.endpoints),
                })
                .collect(),
            stereo_groups: self
                .stereo_groups
                .iter()
                .map(|g| StereoGroup {
                    kind: g.kind,
                    atoms: all(&g.atoms),
                })
                .collect(),
            coordinate_bonds: live_bonds()
                .filter_map(|b| Some(bond_of(b, b.coordinate?)))
                .collect(),
            hydrogen_bonds: live_bonds()
                .filter_map(|b| Some(bond_of(b, b.hydrogen?)))
                .collect(),
            ..Default::default()
        };
        let mut labels = vec![String::new(); live.len()];
        for x in &live {
            labels[at(x)] = self.labels[*x].clone();
        }
        if labels.iter().any(|l| !l.is_empty()) {
            ext.atom_labels = labels;
        }
        Ok(CxSmiles {
            smiles,
            mol,
            reaction: None,
            ext,
            name: None,
        })
    }
}

enum Counts {
    Known(Vec<u32>),
    Branch(Vec<Work>),
    Unknown,
}

impl Context<'_> {
    pub fn expand(&self, start: Work) -> Res<Vec<Work>> {
        let mut stack = vec![start];
        let mut out = Vec::new();
        while let Some(w) = stack.pop() {
            match w.step(self)? {
                Some(next) => stack.extend(next.into_iter().rev()),
                None if self.logic_holds(&w) => out.push(w),
                None => {}
            }
            if out.len() + stack.len() > self.options.max_results {
                return Err(unsupported(format_args!(
                    "more than {} structures",
                    self.options.max_results
                )));
            }
        }
        Ok(out)
    }

    /// 「R1 があれば R2 も」の条件。
    fn logic_holds(&self, w: &Work) -> bool {
        let present = |label: &str| w.occupied.get(label).copied().unwrap_or(0) > 0;
        self.logic
            .iter()
            .all(|l| l.then.is_empty() || !present(&l.label) || present(&l.then))
    }
}

/// `3`, `0-2`, `1,3` のような回数。数字でなければ None。
pub(super) fn parse_counts(s: &str) -> Option<Vec<u32>> {
    let mut out = Vec::new();
    for part in s.split(',') {
        let num = |s: &str| s.trim().parse::<u32>().ok();
        match part.split_once('-') {
            Some((lo, hi)) => {
                let (lo, hi) = (num(lo)?, num(hi)?);
                // 逆順や極端な範囲は回数ではなさそうなので展開しない
                if lo > hi || hi - lo > 1000 {
                    return None;
                }
                out.extend(lo..=hi);
            }
            None => out.push(num(part)?),
        }
    }
    out.sort_unstable();
    out.dedup();
    Some(out)
}

/// `LOG` の範囲 (`>0`, `<3`, `0,1`, `1-2`)。空なら `>0`。
fn in_range(range: &str, n: usize) -> Res<bool> {
    let bad = || unsupported(format_args!("bad R-logic range {range:?}"));
    let num = |s: &str| s.trim().parse::<usize>().map_err(|_| bad());
    if range.is_empty() {
        return Ok(n > 0);
    }
    for part in range.split(',').map(str::trim) {
        let hit = if let Some(x) = part.strip_prefix('>') {
            n > num(x)?
        } else if let Some(x) = part.strip_prefix('<') {
            n < num(x)?
        } else if let Some((lo, hi)) = part.split_once('-') {
            (num(lo)?..=num(hi)?).contains(&n)
        } else {
            n == num(part)?
        };
        if hit {
            return Ok(true);
        }
    }
    Ok(false)
}

/// 立体付き SMILES の書き出し (正規化はしない)。
mod write {
    use super::*;

    /// 中心ごとの (隣の結合の並び, 反時計回りか)。
    pub(super) type Center = Option<([Option<usize>; 4], bool)>;

    struct Writer<'a> {
        mol: &'a ParsedMolecule,
        centers: &'a [Center],
        seen: Vec<bool>,
        /// 原子 → 環閉じにする結合 (開く側・閉じる側とも)
        closures: Vec<Vec<usize>>,
        /// 原子 → 子に進む結合
        children: Vec<Vec<usize>>,
        /// 開いている環番号 → 結合
        open: Vec<Option<usize>>,
        out: String,
        order: Vec<usize>,
    }

    /// SMILES と、出力順に並んだ原子番号。
    pub(super) fn smiles(mol: &ParsedMolecule, centers: &[Center]) -> (String, Vec<usize>) {
        let n = mol.atoms.len();
        let mut w = Writer {
            mol,
            centers,
            seen: vec![false; n],
            closures: vec![Vec::new(); n],
            children: vec![Vec::new(); n],
            open: Vec::new(),
            out: String::new(),
            order: Vec::new(),
        };
        for start in 0..n {
            if !w.seen[start] {
                w.explore(start);
                if start > 0 {
                    w.out.push('.');
                }
                w.write(start);
            }
        }
        (w.out, w.order)
    }

    impl Writer<'_> {
        fn other(&self, b: usize, x: usize) -> usize {
            self.mol.bonds[b].a + self.mol.bonds[b].b - x
        }

        /// 深さ優先で木の結合と環閉じの結合を分ける (長い鎖に備えて再帰しない)。
        fn explore(&mut self, start: usize) {
            self.seen[start] = true;
            let mut closed = HashSet::new();
            let mut stack = vec![(start, None, 0)];
            while let Some(&mut (x, from, ref mut next)) = stack.last_mut() {
                let Some(&b) = self.mol.neighbor_order[x].get(*next) else {
                    stack.pop();
                    continue;
                };
                *next += 1;
                if Some(b) == from {
                    continue;
                }
                let y = self.other(b, x);
                if !self.seen[y] {
                    self.seen[y] = true;
                    self.children[x].push(b);
                    stack.push((y, Some(b), 0));
                } else if closed.insert(b) && !self.children[y].contains(&b) {
                    self.closures[y].push(b);
                    self.closures[x].push(b);
                }
            }
        }

        /// 原子 `from` から見た結合の記号。
        fn bond_symbol(&self, b: usize, from: usize) -> &'static str {
            let bond = &self.mol.bonds[b];
            let aromatic = |x: usize| self.mol.atoms[x].aromatic;
            match bond.kind {
                BondKind::Elided => "",
                BondKind::Single if aromatic(bond.a) && aromatic(bond.b) => "-",
                BondKind::Single => "",
                BondKind::Double => "=",
                BondKind::Triple => "#",
                BondKind::Quadruple => "$",
                BondKind::Aromatic => ":",
                BondKind::Up if bond.a == from => "/",
                BondKind::Down if bond.a == from => "\\",
                BondKind::Up => "\\",
                BondKind::Down => "/",
            }
        }

        fn write(&mut self, start: usize) {
            enum Task {
                Atom(usize, Option<usize>),
                Text(&'static str),
            }
            let mut tasks = vec![Task::Atom(start, None)];
            while let Some(task) = tasks.pop() {
                let (x, from) = match task {
                    Task::Text(s) => {
                        self.out.push_str(s);
                        continue;
                    }
                    Task::Atom(x, from) => (x, from),
                };
                if let Some(b) = from {
                    let symbol = self.bond_symbol(b, self.other(b, x));
                    self.out.push_str(symbol);
                }
                self.order.push(x);
                self.atom(x, from);
                for b in self.closures[x].clone() {
                    self.ring_digit(b, x);
                }
                let children = self.children[x].clone();
                for (i, &b) in children.iter().enumerate().rev() {
                    let branch = i + 1 < children.len();
                    if branch {
                        tasks.push(Task::Text(")"));
                    }
                    tasks.push(Task::Atom(self.other(b, x), Some(b)));
                    if branch {
                        tasks.push(Task::Text("("));
                    }
                }
            }
        }

        fn ring_digit(&mut self, b: usize, x: usize) {
            let (slot, opening) = match self.open.iter().position(|o| *o == Some(b)) {
                Some(slot) => (slot, false),
                None => match self.open.iter().position(Option::is_none) {
                    Some(slot) => (slot, true),
                    None => {
                        self.open.push(None);
                        (self.open.len() - 1, true)
                    }
                },
            };
            if opening {
                let symbol = self.bond_symbol(b, x);
                self.out.push_str(symbol);
            }
            self.open[slot] = opening.then_some(b);
            let digit = slot + 1;
            match digit {
                0..=9 => self.out.push_str(&digit.to_string()),
                10..=99 => self.out.push_str(&format!("%{digit}")),
                _ => self.out.push_str(&format!("%({digit})")),
            }
        }

        fn atom(&mut self, x: usize, from: Option<usize>) {
            let atom = &self.mol.atoms[x];
            let symbol = if atom.aromatic {
                atom.symbol.to_lowercase()
            } else {
                atom.symbol.clone()
            };
            if !atom.bracket {
                self.out.push_str(&symbol);
                return;
            }
            let isotope = atom.isotope.map_or(String::new(), |i| i.to_string());
            let chirality = self.chirality(x, from).unwrap_or("");
            let h = match atom.explicit_h.unwrap_or(0) {
                0 => String::new(),
                1 => "H".to_string(),
                n => format!("H{n}"),
            };
            let charge = match atom.charge {
                0 => String::new(),
                1 => "+".to_string(),
                -1 => "-".to_string(),
                c => format!("{c:+}"),
            };
            let class = atom.atom_class.map_or(String::new(), |c| format!(":{c}"));
            self.out
                .push_str(&format!("[{isotope}{symbol}{chirality}{h}{charge}{class}]"));
        }

        fn chirality(&self, x: usize, from: Option<usize>) -> Option<&'static str> {
            let (stored, ccw) = self.centers[x]?;
            let closures = &self.closures[x];
            let around = from.iter().chain(closures).chain(&self.children[x]);
            let mut written: Vec<Option<usize>> = around.map(|&b| Some(b)).collect();
            if written.len() == 3 {
                let slot = if self.mol.atoms[x].explicit_h == Some(0) {
                    let single = |b: &Option<usize>| {
                        let kind = b.map(|b| self.mol.bonds[b].kind);
                        kind != Some(BondKind::Double)
                    };
                    let saturated = written.iter().all(single);
                    crate::smarts::lone_pair_slot(closures.len(), saturated)
                } else {
                    usize::from(from.is_some())
                };
                written.insert(slot, None);
            }
            let places = written.iter().map(|b| stored.iter().position(|s| s == b));
            let perm: Vec<usize> = places.collect::<Option<_>>()?;
            let inversions = (0..perm.len())
                .flat_map(|i| (0..i).map(move |j| (j, i)))
                .filter(|&(j, i)| perm[j] > perm[i])
                .count();
            Some(if ccw ^ (inversions % 2 == 1) {
                "@"
            } else {
                "@@"
            })
        }
    }
}
