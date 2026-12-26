//! CXSMARTS (クエリ式 + 拡張部)。

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::OnceLock;

use super::expand::{parse_counts, Context, Double, Group, Variable, Work};
use super::parser::{parse_query_extension, split_skeleton, Bond};
use super::*;
use crate::graph::find_bridges;
use crate::smarts::{
    contains_chirality, parse_smarts, restricted_matches, AtomExpr, BondExpr, MolView, QueryDouble,
    SmartsPattern,
};
use crate::smiles::{AtomSpec, BondKind, BondSpec};
use crate::stereo::{written_stereo, WrittenStereo};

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
        let target = Prepared::new(g);
        search(&self.concrete()?, &target, None, &|_, _| true)
    }

    /// 分子か反応 `target` の中の一致をすべて返す。各要素はクエリ原子順の、
    /// [`CxSmiles::to_graph`] の原子番号 (意味は [`CxSmarts::matches`] と同じ)。
    ///
    /// クエリの `C:` / `H:` は、`target` の同じ種類の結合にだけ一致する (`C:` は供与側も
    /// 同じでなければならない)。結合の数や環の条件には数えない。配位結合の先が `m:` の
    /// 仮想原子なら (ハプト配位)、`target` でも仮想原子で、候補の原子の集合が一致すること。
    ///
    /// 反応は Daylight の規則に従う: 反応物・試薬・生成物はそれぞれ同じ役割の原子にだけ一致し、
    /// クエリの両辺にある原子マップ番号は、分子側でも両辺で対応していなければならない
    /// (番号の値は違ってよい。`[C:?1]` は分子側にマップがなくてもよい)。片側にしかない
    /// 番号は無視する。反応でないクエリは役割を問わない。
    pub fn matches_cxsmiles(
        &self,
        target: &CxSmiles,
    ) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        if self.reaction.is_some() && target.reaction.is_none() {
            target.to_graph()?;
            return Ok(Vec::new());
        }
        self.matcher()?.matches(&CxTarget::new(target)?)
    }

    /// 何度も照合するための形にする。可変部分の展開はここで 1 度だけ行う。
    pub fn matcher(&self) -> Result<CxMatcher<'_>, ChemError> {
        // クエリのマップ番号 → 反応物側と生成物側の原子
        let mut classes: BTreeMap<u32, [Vec<usize>; 2]> = BTreeMap::new();
        if let Some(query) = &self.reaction {
            for (q, map) in self.pattern.atom_maps.iter().enumerate() {
                match (map, role(query, q)) {
                    (Some(n), Role::Reactant) => classes.entry(*n).or_default()[0].push(q),
                    (Some(n), Role::Product) => classes.entry(*n).or_default()[1].push(q),
                    _ => {}
                }
            }
        }
        classes.retain(|_, sides| sides.iter().all(|s| !s.is_empty()));
        Ok(CxMatcher {
            query: self,
            patterns: self.concrete()?,
            classes: classes.into_values().collect(),
        })
    }

    /// 可変部分を展開したパターン。
    pub(super) fn concrete(&self) -> Result<Vec<Concrete>, ChemError> {
        let mut table = Table::default();
        let start = table.add(self)?;
        if self.is_plain() {
            let drawn = self.pattern.clone();
            let place = (0..drawn.atoms.len()).map(Some).collect();
            let sources: Vec<&Source> = table.sources.iter().collect();
            return Ok(vec![Concrete {
                pattern: constrain(drawn, &sources, &[]),
                place,
                links: Links::default(),
            }]);
        }
        let mut groups = Vec::new();
        for g in &self.r_groups {
            let members = g.members.iter().map(|m| table.add(m));
            groups.push(Group {
                label: g.label.clone(),
                members: members.collect::<Result<_, _>>()?,
            });
        }
        // 候補の側に、付いた置換基で変わる条件があれば、位置ごとに展開するしかない
        let depends = |w: &Work, x: usize| {
            let class = w.atoms[x].as_ref().and_then(|a| a.atom_class);
            let s = &table.sources[class.expect("query atom") as usize];
            contains_chirality(&s.expr)
                || s.substitution == Some(QueryCount::AsDrawn)
                || s.ring_bonds == Some(QueryCount::AsDrawn)
                || self.r_groups.iter().any(|g| g.label == s.label)
        };
        let rest_h = self.ext.r_logic.iter().any(|l| l.rest_h);
        let defer = |w: &Work, v: &Variable| {
            let &[b] = &w.around(v.atom)[..] else {
                return false;
            };
            let start = w.bond(b).other(v.atom);
            w.bond(b).covalent()
                && !rest_h
                && w.links.is_empty()
                && w.units.is_empty()
                && !w.variables.iter().any(|u| u.atom == start)
                && !v.endpoints.contains(&start)
                && !v.endpoints.iter().any(|&x| depends(w, x))
        };
        let context = Context {
            options: &ExpandOptions::default(),
            groups: &groups,
            logic: &self.ext.r_logic,
            query: Some(&defer),
        };
        let n = self.pattern.atoms.len();
        let expanded = context.expand(start)?;
        expanded.iter().map(|w| table.pattern(w, n)).collect()
    }

    /// 可変部分も、共有結合でない結合もないか。
    pub(super) fn is_plain(&self) -> bool {
        self.r_groups.is_empty()
            && self.ext.multicenters.is_empty()
            && self.ext.link_nodes.is_empty()
            && self.ext.coordinate_bonds.is_empty()
            && self.ext.hydrogen_bonds.is_empty()
            && !self.ext.sgroups.iter().any(counted_unit)
    }
}

/// 照合の用意をしたクエリ ([`CxSmarts::matcher`])。
pub struct CxMatcher<'q> {
    query: &'q CxSmarts,
    patterns: Vec<Concrete>,
    /// 両辺にある原子マップ番号ごとの、反応物側と生成物側のクエリ原子
    classes: Vec<[Vec<usize>; 2]>,
}

/// 照合の用意をした分子か反応。多くのクエリを同じ相手と照合するときに使い回す。
pub struct CxTarget {
    prepared: Prepared<MoleculeGraph>,
    links: Links,
    /// 反応での、グラフの原子ごとの役割とマップ番号
    reaction: Option<Vec<(Option<Role>, Option<u32>)>>,
}

impl CxTarget {
    pub fn new(target: &CxSmiles) -> Result<CxTarget, ChemError> {
        let g = target.to_graph()?;
        let reaction = target.reaction.as_ref().map(|reaction| {
            // 付加 H は結合先と同じ役割
            let mut atoms = vec![(None, None); g.atoms.len()];
            for (i, gi) in g.parser_to_graph.iter().enumerate() {
                if let Some(gi) = *gi {
                    let map = target.mol.atoms[i].atom_class.filter(|&m| m != 0);
                    atoms[gi] = (Some(role(reaction, i)), map);
                }
            }
            for i in 0..atoms.len() {
                if atoms[i].0.is_none() {
                    atoms[i].0 = g.adjacency[i].iter().find_map(|&x| atoms[x].0);
                }
            }
            atoms
        });
        Ok(CxTarget {
            links: Links::of_target(target, &g),
            reaction,
            prepared: Prepared::new(g),
        })
    }

    /// 一致の番号が指すグラフ ([`CxSmiles::to_graph`])。
    pub fn graph(&self) -> &MoleculeGraph {
        &self.prepared.graph
    }
}

impl CxMatcher<'_> {
    /// [`CxSmarts::matches_cxsmiles`] と同じ結果を返す。
    pub fn matches(&self, target: &CxTarget) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
        let links = Some(&target.links);
        let Some(query) = &self.query.reaction else {
            return search(&self.patterns, &target.prepared, links, &|_, _| true);
        };
        let Some(atoms) = &target.reaction else {
            return Ok(Vec::new());
        };
        let same_role = |q: usize, t: usize| atoms[t].0 == Some(role(query, q));
        let mut found = search(&self.patterns, &target.prepared, links, &same_role)?;
        found.retain(|m| {
            let map_of = |q: &usize| m[*q].and_then(|t| atoms[t].1);
            self.classes.iter().all(|[reactants, products]| {
                let allowed: HashSet<u32> = reactants.iter().filter_map(map_of).collect();
                let mapped = |q: &usize| match map_of(q) {
                    Some(n) => allowed.contains(&n),
                    None => self.query.pattern.optional_maps[*q],
                };
                reactants.iter().all(mapped) && products.iter().all(mapped)
            })
        });
        Ok(found)
    }
}

/// グラフと、照合に使うその前処理。
struct Prepared<G> {
    graph: G,
    view: MolView,
    /// 立体の指定があるクエリが来たときに作る
    stereo: OnceLock<WrittenStereo>,
}

impl<G: std::borrow::Borrow<MoleculeGraph>> Prepared<G> {
    fn new(graph: G) -> Self {
        Prepared {
            view: MolView::build(graph.borrow()),
            graph,
            stereo: OnceLock::new(),
        }
    }
}

/// (クエリ原子, グラフの原子) の組が `allowed` を満たす一致。`links` は配位結合と水素結合で、
/// None なら分からない。
fn search<G: std::borrow::Borrow<MoleculeGraph>>(
    patterns: &[Concrete],
    target: &Prepared<G>,
    links: Option<&Links>,
    allowed: &dyn Fn(usize, usize) -> bool,
) -> Result<Vec<Vec<Option<usize>>>, ChemError> {
    let none = Links::default();
    let mut out = Vec::new();
    for c in patterns {
        let links = match links {
            Some(links) => links,
            None if c.links.is_empty() => &none,
            None => return Err(unsupported("C: or H: against a molecular graph")),
        };
        // パターンの原子 → 役割を調べる元の原子
        let mut origin = vec![None; c.pattern.atoms.len()];
        for (q, p) in c.place.iter().enumerate() {
            if let Some(p) = *p {
                origin[p] = origin[p].or(Some(q));
            }
        }
        let possible = |p: usize, t: usize| {
            origin[p].is_none_or(|q| allowed(q, t)) && c.links.possible(links, p, t)
        };
        let stereo = || {
            target
                .stereo
                .get_or_init(|| written_stereo(target.graph.borrow()))
        };
        let stereo = c.pattern.has_stereo().then(stereo);
        for m in restricted_matches(&target.view, stereo, &c.pattern, &possible) {
            if c.links.matches(links, &m) {
                out.push(c.place.iter().map(|p| p.map(|p| m[p])).collect::<Vec<_>>());
            }
        }
    }
    // 書かれたとおりのパターン 1 つなら、同じ一致は 2 度出ない
    if patterns.len() != 1 || !patterns[0].is_drawn() {
        let mut seen = HashSet::new();
        out.retain(|m| seen.insert(m.clone()));
    }
    Ok(out)
}

/// 可変部分のないパターン。
pub(super) struct Concrete {
    pub(super) pattern: SmartsPattern,
    /// クエリの原子 → パターンの原子
    place: Vec<Option<usize>>,
    links: Links,
}

impl Concrete {
    /// パターンの原子がクエリの原子と 1 対 1 に対応しているか。
    fn is_drawn(&self) -> bool {
        self.place.len() == self.pattern.atoms.len()
            && (0..).zip(&self.place).all(|(i, p)| *p == Some(i))
    }
}

/// 分子グラフに残らない結合。
#[derive(Default)]
struct Links {
    /// `C:` (供与側, 受容側)
    coordinate: Vec<(usize, usize)>,
    /// `H:` (向きは問わない)
    hydrogen: Vec<(usize, usize)>,
    /// ハプト配位の仮想原子と、番号順の候補
    centers: Vec<(usize, Vec<usize>)>,
}

impl Links {
    fn of_target(target: &CxSmiles, g: &MoleculeGraph) -> Links {
        let atoms = graph_atoms(target, g);
        let ends = |v: &[AtomBond]| {
            let pair = |b: &AtomBond| {
                let bond = &target.mol.bonds[b.bond];
                Some((atoms[b.atom]?, atoms[bond.a + bond.b - b.atom]?))
            };
            v.iter().filter_map(pair).collect()
        };
        let center = |m: &Multicenter| {
            let ends = m.endpoints.iter().map(|&x| atoms[x]);
            let mut ends = ends.collect::<Option<Vec<usize>>>()?;
            ends.sort_unstable();
            Some((atoms[m.atom]?, ends))
        };
        Links {
            coordinate: ends(&target.ext.coordinate_bonds),
            hydrogen: ends(&target.ext.hydrogen_bonds),
            centers: target.ext.multicenters.iter().filter_map(center).collect(),
        }
    }

    fn is_empty(&self) -> bool {
        self.coordinate.is_empty() && self.hydrogen.is_empty() && self.centers.is_empty()
    }

    /// クエリの原子 `q` が `t` に一致しうるか。組み合わせが膨らまないよう先に絞る。
    fn possible(&self, target: &Links, q: usize, t: usize) -> bool {
        self.coordinate.iter().all(|&(x, y)| {
            (x != q || target.coordinate.iter().any(|e| e.0 == t))
                && (y != q || target.coordinate.iter().any(|e| e.1 == t))
        }) && self.hydrogen.iter().all(|&(x, y)| {
            (x != q && y != q) || target.hydrogen.iter().any(|e| e.0 == t || e.1 == t)
        }) && self.centers.iter().all(|(v, ends)| {
            (*v != q || target.centers.iter().any(|c| c.0 == t))
                && (!ends.contains(&q) || target.centers.iter().any(|c| c.1.contains(&t)))
        })
    }

    /// 一致 `m` で、すべての結合が `target` にもあるか。
    fn matches(&self, target: &Links, m: &[usize]) -> bool {
        self.coordinate
            .iter()
            .all(|&(x, y)| target.coordinate.contains(&(m[x], m[y])))
            && self.hydrogen.iter().all(|&(x, y)| {
                target.hydrogen.contains(&(m[x], m[y])) || target.hydrogen.contains(&(m[y], m[x]))
            })
            && self.centers.iter().all(|(v, ends)| {
                let mut ends: Vec<usize> = ends.iter().map(|&x| m[x]).collect();
                ends.sort_unstable();
                target.centers.contains(&(m[*v], ends))
            })
    }
}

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
        for c in &x.coordinate_bonds {
            w.bonds[c.bond].as_mut().expect("imported").coordinate = Some(c.atom);
        }
        for h in &x.hydrogen_bonds {
            w.bonds[h.bond].as_mut().expect("imported").hydrogen = Some(h.atom);
        }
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
        if !w.units.is_empty() {
            return Err(unsupported("Sg:n whose units cannot be joined"));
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
        let mut links = Links::default();
        let mut aliases = Vec::new();
        for v in &w.variables {
            let around = w.around(v.atom);
            let ends = v.endpoints.iter().map(|x| number[x]).collect();
            if let [b] = around[..] {
                if w.bond(b).covalent() {
                    aliases.push((number[&v.atom], ends));
                    continue;
                }
            }
            // ほかに展開で残るのは、共有結合でない結合の先にあるものだけ
            if around.is_empty() || around.iter().any(|&b| w.bond(b).covalent()) {
                return Err(unsupported("m: on an atom without exactly one bond"));
            }
            links.centers.push((number[&v.atom], ends));
        }
        for (i, b) in w.live_bonds() {
            if let Some(x) = b.coordinate {
                links.coordinate.push((number[&x], number[&b.other(x)]));
                continue;
            }
            if let Some(x) = b.hydrogen {
                links.hydrogen.push((number[&x], number[&b.other(x)]));
                continue;
            }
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
            let order: Vec<usize> = order;
            neighbor_order.push(
                order
                    .iter()
                    .filter_map(|b| bond_number.get(b).copied())
                    .collect(),
            );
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
            aliases,
            ..Default::default()
        };
        let capped: Vec<usize> = w
            .capped
            .iter()
            .filter_map(|x| number.get(x).copied())
            .collect();
        let place = (0..n).map(|x| w.resolve(x).map(|x| number[&x])).collect();
        Ok(Concrete {
            pattern: constrain(pattern, &sources, &capped),
            place,
            links,
        })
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
