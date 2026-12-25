//! CXSMARTS (クエリ式 + 拡張部)。

use std::collections::{BTreeMap, HashMap, HashSet};

use super::expand::{parse_counts, Context, Double, Group, Work};
use super::parser::{parse_query_extension, split_skeleton, Bond};
use super::*;
use crate::graph::find_bridges;
use crate::smarts::{
    contains_chirality, parse_smarts, restricted_matches, AtomExpr, BondExpr, QueryDouble,
    SmartsPattern,
};
use crate::smiles::{AtomSpec, BondKind, BondSpec};

/// CXSMARTS 1 件。
#[derive(Debug, Clone)]
pub struct CxSmarts {
    /// 拡張部を除いた SMARTS (入力のまま)
    pub smarts: String,
    /// `smarts` のパース結果。反応では全成分を並べたもの
    pub pattern: SmartsPattern,
    pub reaction: Option<Reaction>,
    /// 拡張部。`RG:` だけは [`CxSmarts::r_groups`] に入る
    pub ext: CxExtension,
    /// `RG:`
    pub r_groups: Vec<QueryRGroup>,
    pub name: Option<String>,
}

/// CXSMARTS の `RG:` の `_Rn` 1 つ分。メンバーも CXSMARTS。
#[derive(Debug, Clone)]
pub struct QueryRGroup {
    /// `_R1`
    pub label: String,
    pub members: Vec<CxSmarts>,
}

/// CXSMARTS をパースする。拡張部の扱いは [`parse_cxsmiles`] と同じ。
pub fn parse_cxsmarts(input: &str) -> Result<CxSmarts, ChemError> {
    parse(input, false)
}

/// [`parse_cxsmiles_lenient`] と同じ崩れを許す。
pub fn parse_cxsmarts_lenient(input: &str) -> Result<CxSmarts, ChemError> {
    parse(input, true)
}

pub(super) fn parse(input: &str, lenient: bool) -> Result<CxSmarts, ChemError> {
    let (smarts, rest) = split_skeleton(input, lenient)?;
    let smarts = smarts.as_ref();
    let bad = |e: String| ChemError::InvalidSmiles(format!("CXSMARTS: {e}"));
    let (pattern, reaction) = if smarts.contains('>') {
        let parts: Vec<&str> = smarts.split('>').collect();
        let &[r, a, p] = &parts[..] else {
            return Err(bad(format!(
                "a reaction needs exactly two '>' in {smarts:?}"
            )));
        };
        // 役割をまたぐ環閉じや括弧を見逃さないよう、別々にも読む
        let mut ends = [0; 4];
        for (i, part) in [r, a, p].into_iter().enumerate() {
            let n = match part {
                "" => 0,
                part => parse_smarts(part).map_err(bad)?.atoms.len(),
            };
            ends[i + 1] = ends[i] + n;
        }
        let kept: Vec<&str> = [r, a, p].into_iter().filter(|s| !s.is_empty()).collect();
        let reaction = Reaction {
            reactants: 0..ends[1],
            agents: ends[1]..ends[2],
            products: ends[2]..ends[3],
        };
        (parse_smarts(&kept.join(".")).map_err(bad)?, Some(reaction))
    } else {
        (parse_smarts(smarts).map_err(bad)?, None)
    };
    let bonds: Vec<Bond> = pattern
        .bonds
        .iter()
        .map(|(a, b, e)| (*a, *b, matches!(e, BondExpr::Double)))
        .collect();
    let (ext, name, r_groups) =
        parse_query_extension(smarts, rest, pattern.atoms.len(), &bonds, lenient)?;
    Ok(CxSmarts {
        smarts: smarts.to_string(),
        pattern,
        reaction,
        ext,
        r_groups,
        name,
    })
}

impl std::str::FromStr for CxSmarts {
    type Err = ChemError;
    fn from_str(s: &str) -> Result<Self, ChemError> {
        parse_cxsmarts(s)
    }
}

impl CxSmarts {
    /// 分子 `g` の中の一致をすべて返す。各要素はクエリ原子順のグラフ原子番号。
    ///
    /// SMARTS の式 (立体を含む) に加えて次の項目を条件に使う。水素を名指ししない
    /// クエリ原子は、グラフの明示 H (`[2H]` などを除く) には一致しない。
    ///
    /// - `rb:` / `s:` / `u:` と、特殊原子のラベル (`Q_e`, `AH_p`, `QH_p`, `M_p`, `MH_p`,
    ///   `X_p`, `XH_p`)
    /// - `RG:` / `LOG`, `m:`, `LN:`, 数字の `Sg:n`: [`CxSmiles::expand`] と同じように
    ///   具体的なパターンに展開し、どれかに一致すればよい。`LOG` の `restH` があれば、
    ///   空いた `_Rn` の位置に H 以外の置換基があってはならない
    ///
    /// 展開したクエリでは、`_Rn` はメンバーの結合点の原子 (複数あれば最初)、`m:` の
    /// 仮想原子は選ばれた候補、繰り返しの原子は 1 つ目を指す。対応する原子がなければ
    /// None。元の原子の対応が同じ一致は 1 つにまとめる。
    ///
    /// 立体の基 (`o1:` など) や座標、記号の回数の `Sg:n` は条件に使わない。反応は
    /// [`CxSmarts::matches_cxsmiles`] で照合する。グラフには配位結合と水素結合が残らないので、
    /// `C:` / `H:` を含むクエリもそちらを使う (ここでは [`ChemError::Unsupported`])。
    pub fn matches(&self, g: &MoleculeGraph) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        if self.reaction.is_some() {
            return Err(unsupported("a reaction query against a molecule"));
        }
        if self.has_weak_bonds() {
            return Err(unsupported("C: or H: against a molecular graph"));
        }
        self.search(g, &|_, _| true)
    }

    /// 分子か反応 `target` の中の一致をすべて返す。各要素はクエリ原子順の、
    /// [`CxSmiles::to_graph`] の原子番号 (意味は [`CxSmarts::matches`] と同じ)。
    ///
    /// クエリの `C:` / `H:` は、`target` の同じ種類の結合にだけ一致する (`C:` は供与側も
    /// 同じでなければならない)。結合の数や環の条件には数えない。
    ///
    /// 反応は    /// Daylight の規則に従う: 反応物・試薬・生成物はそれぞれ同じ役割の原子にだけ一致し、
    /// クエリの両辺にある原子マップ番号は、分子側でも両辺で対応していなければならない
    /// (番号の値は違ってよい。`[C:?1]` は分子側にマップがなくてもよい)。片側にしかない
    /// 番号は無視する。反応でないクエリは役割を問わない。
    pub fn matches_cxsmiles(
        &self,
        target: &CxSmiles,
    ) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        let g = target.to_graph()?;
        let Some(query) = &self.reaction else {
            return self.search_weak(target, &g, &|_, _| true);
        };
        let Some(reaction) = &target.reaction else {
            return Ok(Vec::new());
        };
        // グラフの原子 → 役割とマップ番号。付加 H は結合先と同じ役割
        let mut roles = vec![None; g.atoms.len()];
        let mut maps = vec![None; g.atoms.len()];
        for (i, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = *gi {
                roles[gi] = Some(role(reaction, i));
                maps[gi] = target.mol.atoms[i].atom_class.filter(|&m| m != 0);
            }
        }
        for i in 0..roles.len() {
            if roles[i].is_none() {
                roles[i] = g.adjacency[i].iter().find_map(|&x| roles[x]);
            }
        }
        let same_role = |q: usize, t: usize| roles[t] == Some(role(query, q));
        let mut found = self.search_weak(target, &g, &same_role)?;
        // クエリのマップ番号 → 反応物側と生成物側の原子
        let mut classes: BTreeMap<u32, [Vec<usize>; 2]> = BTreeMap::new();
        for (q, map) in self.pattern.atom_maps.iter().enumerate() {
            match (map, role(query, q)) {
                (Some(n), Role::Reactant) => classes.entry(*n).or_default()[0].push(q),
                (Some(n), Role::Product) => classes.entry(*n).or_default()[1].push(q),
                _ => {}
            }
        }
        classes.retain(|_, sides| sides.iter().all(|s| !s.is_empty()));
        found.retain(|m| {
            let map_of = |q: &usize| m[*q].and_then(|t| maps[t]);
            classes.values().all(|[reactants, products]| {
                let allowed: HashSet<u32> = reactants.iter().filter_map(map_of).collect();
                let mapped = |q: &usize| match map_of(q) {
                    Some(n) => allowed.contains(&n),
                    None => self.pattern.optional_maps[*q],
                };
                reactants.iter().all(mapped) && products.iter().all(mapped)
            })
        });
        Ok(found)
    }

    fn has_weak_bonds(&self) -> bool {
        !self.ext.coordinate_bonds.is_empty() || !self.ext.hydrogen_bonds.is_empty()
    }

    /// `C:` / `H:` を除いたパターンで探し、一致した原子の間に同じ結合があるものを残す。
    fn search_weak(
        &self,
        target: &CxSmiles,
        g: &MoleculeGraph,
        allowed: &dyn Fn(usize, usize) -> bool,
    ) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        if !self.has_weak_bonds() {
            return self.search(g, allowed);
        }
        if self.is_variable() {
            return Err(unsupported("C: or H: together with variable parts"));
        }
        let atoms = graph_atoms(target, g);
        // (書かれた側の原子, 相手) をグラフの番号で
        let ends = |v: &[AtomBond]| -> HashSet<(usize, usize)> {
            let pair = |b: &AtomBond| {
                let bond = &target.mol.bonds[b.bond];
                let node = |x: usize| atoms[x];
                Some((node(b.atom)?, node(bond.a + bond.b - b.atom)?))
            };
            v.iter().filter_map(pair).collect()
        };
        let query_ends = |v: &[AtomBond]| -> Vec<(usize, usize)> {
            let pair = |b: &AtomBond| {
                let bond = &self.pattern.bonds[b.bond];
                (b.atom, bond.0 + bond.1 - b.atom)
            };
            v.iter().map(pair).collect()
        };
        let coordinate = (
            query_ends(&self.ext.coordinate_bonds),
            ends(&target.ext.coordinate_bonds),
        );
        let hydrogen = (
            query_ends(&self.ext.hydrogen_bonds),
            ends(&target.ext.hydrogen_bonds),
        );
        // 水素結合は向きを問わない
        let linked =
            |(x, y): (usize, usize)| hydrogen.1.contains(&(x, y)) || hydrogen.1.contains(&(y, x));
        // 組み合わせが膨らまないよう、原子ごとの条件で先に絞る
        let possible = |q: usize, t: usize| {
            allowed(q, t)
                && coordinate.0.iter().all(|&(x, y)| {
                    (x != q || coordinate.1.iter().any(|e| e.0 == t))
                        && (y != q || coordinate.1.iter().any(|e| e.1 == t))
                })
                && hydrogen.0.iter().all(|&(x, y)| {
                    (x != q && y != q) || hydrogen.1.iter().any(|e| e.0 == t || e.1 == t)
                })
        };
        let mut plain = self.clone();
        let weak = self
            .ext
            .coordinate_bonds
            .iter()
            .chain(&self.ext.hydrogen_bonds);
        plain.pattern = self.pattern.without_bonds(&weak.map(|b| b.bond).collect());
        plain.ext.coordinate_bonds.clear();
        plain.ext.hydrogen_bonds.clear();
        let mut found = plain.search(g, &possible)?;
        found.retain(|m| {
            let at = |&(x, y): &(usize, usize)| Some((m[x]?, m[y]?));
            coordinate
                .0
                .iter()
                .all(|e| at(e).is_some_and(|e| coordinate.1.contains(&e)))
                && hydrogen.0.iter().all(|e| at(e).is_some_and(linked))
        });
        Ok(found)
    }

    /// (クエリ原子, グラフの原子) の組が `allowed` を満たす一致。
    fn search(
        &self,
        g: &MoleculeGraph,
        allowed: &dyn Fn(usize, usize) -> bool,
    ) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        let n = self.pattern.atoms.len();
        let mut out = Vec::new();
        for (pat, place) in self.concrete()? {
            // パターンの原子 → 役割を調べる元の原子
            let mut origin = vec![None; pat.atoms.len()];
            for (q, p) in place.iter().enumerate() {
                if let Some(p) = *p {
                    origin[p] = origin[p].or(Some(q));
                }
            }
            let allowed = |p: usize, t: usize| origin[p].is_none_or(|q| allowed(q, t));
            for m in restricted_matches(g, &pat, &allowed) {
                out.push((0..n).map(|q| place[q].map(|p| m[p])).collect::<Vec<_>>());
            }
        }
        let mut seen = HashSet::new();
        out.retain(|m| seen.insert(m.clone()));
        Ok(out)
    }

    /// 照合に使うパターンと、元の原子 → パターンの原子の対応。
    fn concrete(&self) -> Result<Vec<Concrete>, ChemError> {
        let mut table = Table::default();
        let start = table.add(self)?;
        if !self.is_variable() {
            let drawn = self.pattern.clone();
            let place = (0..drawn.atoms.len()).map(Some).collect();
            let sources: Vec<&Source> = table.sources.iter().collect();
            return Ok(vec![(constrain(drawn, &sources, &[]), place)]);
        }
        let mut groups = Vec::new();
        for g in &self.r_groups {
            let members = g.members.iter().map(|m| table.add(m));
            groups.push(Group {
                label: g.label.clone(),
                members: members.collect::<Result<_, _>>()?,
            });
        }
        let context = Context {
            options: &ExpandOptions::default(),
            groups: &groups,
            logic: &self.ext.r_logic,
            query: true,
        };
        let n = self.pattern.atoms.len();
        let expanded = context.expand(start)?;
        expanded.iter().map(|w| table.pattern(w, n)).collect()
    }

    fn is_variable(&self) -> bool {
        !(self.r_groups.is_empty()
            && self.ext.multicenters.is_empty()
            && self.ext.link_nodes.is_empty()
            && !self.ext.sgroups.iter().any(counted_unit))
    }
}

/// 具体的なパターンと、クエリの原子 → パターンの原子の対応。
type Concrete = (SmartsPattern, Vec<Option<usize>>);

fn unsupported(what: &str) -> ChemError {
    ChemError::Unsupported(format!("matching a CXSMARTS query: {what}"))
}

/// `target` の原子 → グラフの原子。グラフが付加 H と同じに扱う明示 `[H]` には、結合先の
/// H を 1 つずつ割り当てる。
fn graph_atoms(target: &CxSmiles, g: &MoleculeGraph) -> Vec<Option<usize>> {
    let weak = target
        .ext
        .coordinate_bonds
        .iter()
        .chain(&target.ext.hydrogen_bonds);
    let weak: HashSet<usize> = weak.map(|b| b.bond).collect();
    let mut atoms = g.parser_to_graph.clone();
    let mut used: HashSet<usize> = atoms.iter().copied().flatten().collect();
    for (b, bond) in target.mol.bonds.iter().enumerate() {
        for (h, heavy) in [(bond.a, bond.b), (bond.b, bond.a)] {
            let (None, Some(heavy), false) = (atoms[h], atoms[heavy], weak.contains(&b)) else {
                continue;
            };
            let free = |x: &&usize| g.atoms[**x].symbol == "H" && !used.contains(*x);
            atoms[h] = g.adjacency[heavy].iter().find(free).copied();
            used.extend(atoms[h]);
        }
    }
    atoms
}

/// 回数が数字で決まっている繰り返し単位か。
fn counted_unit(s: &Sgroup) -> bool {
    matches!(s, Sgroup::Polymer(p)
        if p.kind == PolymerKind::Sru && parse_counts(&p.subscript).is_some())
}

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Reactant,
    Agent,
    Product,
}

fn role(r: &Reaction, atom: usize) -> Role {
    if r.reactants.contains(&atom) {
        Role::Reactant
    } else if r.products.contains(&atom) {
        Role::Product
    } else {
        Role::Agent
    }
}

/// クエリに書かれた原子 1 つの条件。
struct Source {
    expr: AtomExpr,
    map: Option<u32>,
    optional_map: bool,
    group: Option<usize>,
    label: String,
    ring_bonds: Option<QueryCount>,
    substitution: Option<QueryCount>,
    unsaturated: bool,
    hydrogen_slot: usize,
    lone_pair_slot: usize,
}

/// 本体と `RG:` のメンバーの原子をまとめた表。展開中の [`Work`] の原子は
/// `atom_class` でここを指す。
#[derive(Default)]
struct Table {
    sources: Vec<Source>,
    recursives: Vec<SmartsPattern>,
}

impl Table {
    fn add(&mut self, q: &CxSmarts) -> Result<Work, ChemError> {
        let (x, pat) = (&q.ext, &q.pattern);
        if !x.coordinate_bonds.is_empty() || !x.hydrogen_bonds.is_empty() {
            return Err(unsupported("coordinate or hydrogen bonds"));
        }
        let first = self.sources.len();
        let shift = self.recursives.len();
        for r in &pat.recursives {
            let mut r = r.clone();
            r.atoms.iter_mut().for_each(|e| shift_recursion(e, shift));
            self.recursives.push(r);
        }
        let find = |v: &[(usize, QueryCount)], i| v.iter().find(|c| c.0 == i).map(|c| c.1);
        for (i, expr) in pat.atoms.iter().enumerate() {
            let mut expr = expr.clone();
            shift_recursion(&mut expr, shift);
            self.sources.push(Source {
                expr,
                map: pat.atom_maps[i],
                optional_map: pat.optional_maps[i],
                group: pat.groups[i],
                label: x.atom_labels.get(i).cloned().unwrap_or_default(),
                ring_bonds: find(&x.ring_bond_counts, i),
                substitution: find(&x.substitution_counts, i),
                unsaturated: x.unsaturated_atoms.contains(&i),
                hydrogen_slot: pat.hydrogen_slot[i],
                lone_pair_slot: pat.lone_pair_slot[i],
            });
        }
        // 式を持たない `*` だけの分子として展開する
        let atom = |i: usize| AtomSpec {
            symbol: "*".into(),
            aromatic: false,
            isotope: None,
            charge: 0,
            explicit_h: Some(0),
            chirality: None,
            atom_class: Some((first + i) as u32),
            bracket: true,
        };
        let bond = |b: &(usize, usize, BondExpr)| BondSpec {
            a: b.0,
            b: b.1,
            kind: BondKind::Single,
            ring_closure: None,
        };
        let mut w = Work::import(&CxSmiles {
            smiles: String::new(),
            mol: ParsedMolecule {
                atoms: (0..pat.atoms.len()).map(atom).collect(),
                bonds: pat.bonds.iter().map(bond).collect(),
                neighbor_order: pat.neighbor_order.clone(),
            },
            reaction: None,
            ext: CxExtension {
                atom_labels: x.atom_labels.clone(),
                multicenters: x.multicenters.clone(),
                link_nodes: x.link_nodes.clone(),
                sgroups: x
                    .sgroups
                    .iter()
                    .filter(|s| counted_unit(s))
                    .cloned()
                    .collect(),
                ligand_orders: x.ligand_orders.clone(),
                legacy_attachment_points: x.legacy_attachment_points.clone(),
                ..Default::default()
            },
            name: None,
        })?;
        for (b, (_, _, expr)) in w.bonds.iter_mut().zip(&pat.bonds) {
            b.as_mut().expect("imported").query = Some(expr.clone());
        }
        for (c, order) in pat.neighbor_order.iter().enumerate() {
            let mut order: Vec<Option<usize>> = order.iter().copied().map(Some).collect();
            if order.len() == 3 {
                order.insert(pat.hydrogen_slot[c], None);
            }
            if let (true, Ok(order)) = (contains_chirality(&pat.atoms[c]), order.try_into()) {
                w.centers.insert(c, (order, false)); // 向きは式のほうにある
            }
        }
        let between = |x: usize, y: usize| {
            let same = |b: &(usize, usize, BondExpr)| (b.0, b.1) == (x, y) || (b.0, b.1) == (y, x);
            pat.bonds.iter().position(same).expect("bonded")
        };
        w.doubles = pat
            .doubles
            .iter()
            .map(|d| {
                let [i, j, k, l] = d.atoms;
                Double {
                    bond: between(j, k),
                    ends: [(j, between(i, j)), (k, between(k, l))],
                    cis: d.same_side,
                    optional: d.optional,
                }
            })
            .collect();
        Ok(w)
    }

    /// 展開し終えた構造のパターンと、本体の `n` 原子の対応。
    fn pattern(&self, w: &Work, n: usize) -> Result<Concrete, ChemError> {
        if w.variables.iter().any(|v| v.kept) {
            return Err(unsupported("m: on an atom without exactly one bond"));
        }
        let live = |x: &usize| w.atoms[*x].is_some();
        let live: Vec<usize> = (0..w.atoms.len()).filter(live).collect();
        let number: HashMap<usize, usize> = live.iter().enumerate().map(|(i, &x)| (x, i)).collect();
        let source = |x: usize| {
            let class = w.atoms[x].as_ref().and_then(|a| a.atom_class);
            &self.sources[class.expect("query atom") as usize]
        };
        let mut bonds = Vec::new();
        let mut bond_number = HashMap::new();
        for (i, b) in w.live_bonds() {
            bond_number.insert(i, bonds.len());
            let expr = b.query.clone().expect("query bond");
            bonds.push((number[&b.a], number[&b.b], expr));
        }
        let mut neighbor_order = Vec::new();
        let mut hydrogen_slot = Vec::new();
        let mut lone_pair_slot = Vec::new();
        for &x in &live {
            let s = source(x);
            let around = w.around(x);
            let (order, slots) = match w.centers.get(&x) {
                Some((order, _)) => {
                    let gap = order.iter().position(Option::is_none);
                    let slots = match gap {
                        // 書かれたときと同じ場所が空いていれば、H と孤立電子対を区別できる
                        Some(k) if k != s.hydrogen_slot => (k, k),
                        _ => (s.hydrogen_slot, s.lone_pair_slot),
                    };
                    (order.iter().copied().flatten().collect(), slots)
                }
                None if contains_chirality(&s.expr) && around.len() > 2 => {
                    return Err(unsupported("chirality that depends on a variable part"));
                }
                None => (around, (s.hydrogen_slot, s.lone_pair_slot)),
            };
            neighbor_order.push(order.iter().map(|b| bond_number[b]).collect());
            hydrogen_slot.push(slots.0);
            lone_pair_slot.push(slots.1);
        }
        let doubles = w.doubles.iter().map(|d| {
            let [(j, p), (k, q)] = d.ends;
            QueryDouble {
                atoms: [w.bond(p).other(j), j, k, w.bond(q).other(k)].map(|x| number[&x]),
                same_side: d.cis,
                optional: d.optional,
            }
        });
        let sources: Vec<&Source> = live.iter().map(|&x| source(x)).collect();
        let pattern = SmartsPattern {
            atoms: sources.iter().map(|s| s.expr.clone()).collect(),
            atom_maps: sources.iter().map(|s| s.map).collect(),
            optional_maps: sources.iter().map(|s| s.optional_map).collect(),
            groups: sources.iter().map(|s| s.group).collect(),
            bonds,
            recursives: self.recursives.clone(),
            neighbor_order,
            hydrogen_slot,
            lone_pair_slot,
            doubles: doubles.collect(),
            ..Default::default()
        };
        let capped: Vec<usize> = w
            .capped
            .iter()
            .filter_map(|x| number.get(x).copied())
            .collect();
        let place = (0..n).map(|x| w.resolve(x).map(|x| number[&x])).collect();
        Ok((constrain(pattern, &sources, &capped), place))
    }
}

fn shift_recursion(e: &mut AtomExpr, by: usize) {
    match e {
        AtomExpr::Recursive(id) => *id += by,
        AtomExpr::Not(x) => shift_recursion(x, by),
        AtomExpr::And(v) | AtomExpr::Or(v) => v.iter_mut().for_each(|x| shift_recursion(x, by)),
        _ => {}
    }
}

/// 拡張部の条件を原子の式に加える。`capped` の原子には、描かれた以上の置換基を許さない。
fn constrain(pat: SmartsPattern, sources: &[&Source], capped: &[usize]) -> SmartsPattern {
    let mut pat = pat.with_smallest_ring_sizes();
    let n = pat.atoms.len();
    // 再帰 SMARTS の中の原子も、水素を名指ししなければ明示 H に一致させない
    let named: Vec<Vec<bool>> = pat
        .recursives
        .iter()
        .map(|r| {
            let named = |e| names_hydrogen(e, &pat.recursives);
            r.atoms.iter().map(named).collect()
        })
        .collect();
    let is_h: Vec<bool> = pat
        .atoms
        .iter()
        .map(|e| names_hydrogen(e, &pat.recursives))
        .collect();
    for (r, named) in pat.recursives.iter_mut().zip(named) {
        for (e, named) in r.atoms.iter_mut().zip(named) {
            if !named {
                let expr = std::mem::replace(e, AtomExpr::Any);
                *e = AtomExpr::And(vec![expr, not_hydrogen()]);
            }
        }
    }
    let edges: Vec<(usize, usize)> = pat.bonds.iter().map(|b| (b.0, b.1)).collect();
    let bridge = find_bridges(n, &edges);
    // 描かれたとおり (`*`) の環結合数と置換数
    let mut drawn = vec![(0u32, 0u32); n];
    for (e, &(a, b)) in edges.iter().enumerate() {
        for (x, y) in [(a, b), (b, a)] {
            drawn[x].0 += u32::from(!bridge[e]);
            drawn[x].1 += u32::from(!is_h[y]);
        }
    }
    // MDL の定義で、最大の値は「それ以上」を表す
    let count = |value: QueryCount, drawn: u32, open: u32, make: fn(u8) -> AtomExpr| {
        let k = match value {
            QueryCount::AsDrawn => return make(drawn as u8),
            QueryCount::Exactly(k) => k,
        };
        if k < open {
            make(k as u8)
        } else {
            let fewer = (0..k.min(255)).map(|i| make(i as u8)).collect();
            not(AtomExpr::Or(fewer))
        }
    };
    for (i, s) in sources.iter().enumerate() {
        let mut all = Vec::new();
        if let Some(v) = s.ring_bonds {
            all.push(count(v, drawn[i].0, 4, AtomExpr::RingBondCount));
        }
        if let Some(v) = s.substitution {
            all.push(count(v, drawn[i].1, 6, AtomExpr::Degree));
        }
        if capped.contains(&i) {
            all.push(AtomExpr::Degree(drawn[i].1 as u8));
        }
        if s.unsaturated {
            all.push(AtomExpr::Unsaturated);
        }
        match special_atom(&s.label) {
            Some(q) => all.push(q),
            None if !is_h[i] => all.push(not_hydrogen()),
            None => {}
        }
        if !all.is_empty() {
            all.insert(0, std::mem::replace(&mut pat.atoms[i], AtomExpr::Any));
            pat.atoms[i] = AtomExpr::And(all);
        }
    }
    pat.indexed()
}

fn not(e: AtomExpr) -> AtomExpr {
    AtomExpr::Not(Box::new(e))
}

/// 省略できる H (同位体・電荷がなく結合が 1 本) ではない。
fn not_hydrogen() -> AtomExpr {
    not(AtomExpr::And(vec![
        AtomExpr::AtomicNum(1),
        AtomExpr::Isotope(0),
        AtomExpr::Charge(0),
        AtomExpr::TotalConn(1),
    ]))
}

fn names_hydrogen(e: &AtomExpr, recursives: &[SmartsPattern]) -> bool {
    match e {
        AtomExpr::AtomicNum(1) | AtomExpr::ElemAliphatic(1) => true,
        AtomExpr::And(v) | AtomExpr::Or(v) => v.iter().any(|e| names_hydrogen(e, recursives)),
        AtomExpr::Recursive(id) => names_hydrogen(&recursives[*id].atoms[0], recursives),
        _ => false,
    }
}

/// 特殊原子のラベル。`H` の付くものは水素でもよい。
fn special_atom(label: &str) -> Option<AtomExpr> {
    let any_of = |v: &[u8]| AtomExpr::Or(v.iter().map(|&z| AtomExpr::AtomicNum(z)).collect());
    let or_h = |e: AtomExpr| AtomExpr::Or(vec![e, AtomExpr::AtomicNum(1)]);
    let halogen = any_of(&[9, 17, 35, 53, 85]);
    // 金属: 非金属・半金属 (B, Si, Ge, As, Sb, Te, At) と貴ガス以外。0 は `*`
    let metal = not(any_of(&[
        0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86,
    ]));
    Some(match label {
        "AH_p" => AtomExpr::Any,
        "Q_e" | "Q_p" => not(any_of(&[1, 6])),
        "QH_p" => not(AtomExpr::AtomicNum(6)),
        "X_p" => halogen,
        "XH_p" => or_h(halogen),
        "M_p" => metal,
        "MH_p" => or_h(metal),
        _ => return None,
    })
}
