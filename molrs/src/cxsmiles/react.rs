//! 反応クエリの実行: 反応物に反応 CXSMARTS を当てはめて生成物を組み立てる。

use std::collections::{HashMap, HashSet};

use super::expand::write;
use super::*;
use crate::aromaticity::adjusted_valence;
use crate::graph::{aromatic_takes_double_bond, default_valences, get_bond_order, MoleculeGraph};
use crate::smarts::{restricted_matches, AtomExpr, BondExpr, MolView, QueryDouble, SmartsPattern};
use crate::smiles::{AtomSpec, BondKind, BondSpec};
use crate::stereo::WrittenStereo;

/// 1 回の実行で返す組み合わせの上限。
const MAX_RESULTS: usize = 10_000;

/// 有機サブセット (角括弧なしで書ける元素)。
const ORGANIC: [&str; 10] = ["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];

fn unsupported(what: &str) -> ChemError {
    ChemError::Unsupported(format!("running a CXSMARTS reaction: {what}"))
}

impl CxSmarts {
    /// 反応物に当てはめて生成物を組み立てる。返り値は一致ごとの、生成物の成分ごとの分子。
    ///
    /// `reactants` はクエリの反応物の成分と同じ数・同じ順に渡す (`A.B>>C` なら 2 つ)。
    /// 試薬 (`>...>`) は条件に使わない。一致ごとに生成物を作るので、対称な分子では
    /// 同じ生成物が何度も現れる。組み合わせが [`MAX_RESULTS`] を超えるとエラー。
    ///
    /// 生成物の原子は、クエリの生成物側の原子 (書かれた順) と、反応物のうち
    /// 一致しなかった部分からできる。
    ///
    /// - 原子マップのある生成物の原子は、同じ番号の反応物の原子を引き継ぎ (元素・電荷・
    ///   同位体・角括弧に書かれた H 数)、クエリに書かれた元素・電荷・同位体・`H<n>` だけを
    ///   上書きする。原子価から決まる H 数は、結合や電荷が変わるので数え直す
    /// - 原子マップのない生成物の原子は、クエリだけで元素が決まらなければエラー
    /// - 生成物の結合の次数はクエリによる。`~` は、両端のマップが反応物でも結合して
    ///   いればその次数、なければ単結合。無指定 (`-` を書かない) は単結合
    /// - 引き継いだ原子どうしが反応物で結合していて、生成物のクエリに書かれていなければ、
    ///   反応物側のクエリにも書かれていない結合 (環の閉じなど) だけが残る。反応物側に
    ///   書かれていた結合は、切ったものとして落とす (RDKit と同じ規則)
    /// - 一致した反応物の原子に付いていた「一致しなかった側」は、結合ごと引き継ぐ
    /// - 一致した原子のうち、生成物にマップのないものは消える
    /// - 立体 (`@`, `/`) は、周りの結合が変わらなかった原子と二重結合では残る
    ///
    /// 芳香族性は原子と結合ごとに引き継ぎ、芳香族として書けない形 (多重結合が付いた、
    /// 環が壊れたなど) になった原子はケクレ構造で書く。拡張部の項目は引き継がない。
    /// クエリに可変部分 (`RG:`, `m:`, `LN:`, 数字の `Sg:n`) や配位結合があれば
    /// [`ChemError::Unsupported`]。
    ///
    /// 一致そのものは [`CxSmarts::matches`] と同じ規則で探すので、立体を指定したクエリは
    /// 分子側にも立体が書かれていなければ一致しない (RDKit の `RunReactants` は既定で
    /// 立体を見ない)。
    pub fn run(&self, reactants: &[&CxSmiles]) -> Result<Vec<Vec<CxSmiles>>, ChemError> {
        let Some(roles) = &self.reaction else {
            return Err(unsupported("a query that is not a reaction"));
        };
        if !self.is_plain() {
            return Err(unsupported("a query with variable parts"));
        }
        // 拡張部の条件 (`rb:`, `s:`, `u:`, 特殊原子) を式に入れたパターン
        let concrete = self.concrete()?;
        let [concrete] = &concrete[..] else {
            return Err(unsupported("a query with variable parts"));
        };
        let pattern = &concrete.pattern;
        let templates = components(pattern, &in_role(pattern.atoms.len(), &roles.reactants));
        if templates.len() != reactants.len() {
            return Err(unsupported(&format!(
                "{} reactant templates but {} molecules",
                templates.len(),
                reactants.len()
            )));
        }
        let graphs = reactants
            .iter()
            .map(|r| r.to_graph())
            .collect::<Result<Vec<_>, _>>()?;
        let stereo: Vec<WrittenStereo> = graphs.iter().map(crate::stereo::written_stereo).collect();
        let views: Vec<MolView> = graphs.iter().map(MolView::build).collect();
        // 成分ごとの一致 (部分パターンの原子 → グラフの原子)
        let mut found: Vec<Vec<Vec<usize>>> = Vec::new();
        for (t, atoms) in templates.iter().enumerate() {
            let part = part(pattern, atoms);
            let mut hits = restricted_matches(&views[t], Some(&stereo[t]), &part, &|_, _| true);
            hits.sort_unstable();
            hits.dedup();
            found.push(hits);
        }
        let total = found.iter().try_fold(1usize, |n, h| {
            n.checked_mul(h.len()).filter(|&n| n <= MAX_RESULTS)
        });
        let Some(total) = total else {
            return Err(unsupported("too many matches"));
        };
        // 反応物側で結合していた組。生成物側に書かれていなければ切ったことになる
        let mut broken: HashSet<(u32, u32)> = HashSet::new();
        for (x, y, _) in &pattern.bonds {
            let reactants = roles.reactants.contains(x) && roles.reactants.contains(y);
            if let (true, Some(a), Some(b)) =
                (reactants, pattern.atom_maps[*x], pattern.atom_maps[*y])
            {
                broken.insert((a.min(b), a.max(b)));
            }
        }
        let products = components(pattern, &in_role(pattern.atoms.len(), &roles.products));
        let mut out = Vec::with_capacity(total);
        for choice in combinations(&found) {
            // 原子マップ → (反応物, グラフの原子)、一致した原子
            let mut sources = HashMap::new();
            let mut matched: Vec<HashSet<usize>> = vec![HashSet::new(); graphs.len()];
            for (t, (atoms, m)) in templates.iter().zip(&choice).enumerate() {
                for (&q, &target) in atoms.iter().zip(*m) {
                    matched[t].insert(target);
                    if let Some(n) = pattern.atom_maps[q] {
                        sources.entry(n).or_insert((t, target));
                    }
                }
            }
            let side = Side {
                graphs: &graphs,
                broken: &broken,
                stereo: &stereo,
                pattern,
                sources: &sources,
                matched: &matched,
            };
            let made = products.iter().map(|atoms| {
                // 芳香環が壊れた生成物は芳香族として書けないので、ケクレ構造で書き直す
                side.build(atoms, false)
                    .or_else(|_| side.build(atoms, true))
            });
            out.push(made.collect::<Result<Vec<_>, _>>()?);
        }
        Ok(out)
    }
}

/// 1 回の一致のもとで生成物を組み立てる材料。
struct Side<'a> {
    graphs: &'a [MoleculeGraph],
    /// 反応物に書かれていた立体
    stereo: &'a [WrittenStereo],
    pattern: &'a SmartsPattern,
    /// 原子マップ → (反応物, グラフの原子)
    sources: &'a HashMap<u32, (usize, usize)>,
    /// 反応物ごとの、一致した原子
    matched: &'a [HashSet<usize>],
    /// 反応物側のクエリで結合していた原子マップの組
    broken: &'a HashSet<(u32, u32)>,
}

impl Side<'_> {
    /// クエリの原子 `q` が引き継ぐ反応物の原子。
    fn source(&self, q: usize) -> Option<(usize, usize)> {
        let map = self.pattern.atom_maps[q]?;
        self.sources.get(&map).copied()
    }

    /// 生成物の 1 成分。`kekule` なら芳香族として書かず、単結合と二重結合で書く。
    fn build(&self, template: &[usize], kekule: bool) -> Result<CxSmiles, ChemError> {
        let mut atoms: Vec<AtomSpec> = Vec::new();
        let mut kinds: Vec<(usize, usize, BondKind)> = Vec::new();
        let mut place: HashMap<usize, usize> = HashMap::new();
        let mut copied: HashMap<(usize, usize), usize> = HashMap::new();
        // 生成物の原子 → 原子マップ番号
        let mut product_maps: HashMap<usize, u32> = HashMap::new();
        // H 数が分からず、原子価から数え直す原子
        let mut count_hydrogens: Vec<usize> = Vec::new();
        // 反応物から H 数を引き継いだ原子と、反応物での結合の数
        let mut inherited_hydrogens: Vec<(usize, usize)> = Vec::new();
        // クエリが芳香族と書いた原子 (そう書ける形になれば小文字で書く)
        let mut aromatic: Vec<bool> = Vec::new();
        for &q in template {
            let spec = Spec::of(&self.pattern.atoms[q]);
            let from_source = self
                .source(q)
                .is_some_and(|(t, s)| self.graphs[t].atoms[s].is_aromatic);
            let written = matches!(spec.element, Some((_, true))) || from_source;
            aromatic.push(written && !kekule);
            let (atom, hydrogens) = match self.source(q) {
                Some((t, s)) => atom_of(&self.graphs[t], s, &spec),
                None => spec.alone().ok_or_else(|| {
                    unsupported("a product atom whose element the query does not give")
                })?,
            };
            match (hydrogens, self.source(q)) {
                (Hydrogens::Unknown, _) => count_hydrogens.push(atoms.len()),
                // 引き継いだ H 数は、結合の数が変われば当てにならない
                (Hydrogens::Source, Some((t, x))) => {
                    inherited_hydrogens.push((atoms.len(), heavy_degree(&self.graphs[t], x)))
                }
                _ => {}
            }
            place.insert(q, atoms.len());
            if let Some(n) = self.pattern.atom_maps[q] {
                product_maps.insert(atoms.len(), n);
            }
            if let Some(s) = self.source(q) {
                copied.insert(s, atoms.len());
            }
            atoms.push(atom);
        }
        // 同じ原子の組に 2 本は張らない (先に決めたほうを残す)
        let add = |kinds: &mut Vec<(usize, usize, BondKind)>, a: usize, b: usize, kind| {
            let same = |e: &(usize, usize, BondKind)| (e.0, e.1) == (a, b) || (e.0, e.1) == (b, a);
            if !kinds.iter().any(same) {
                kinds.push((a, b, kind));
            }
        };
        let inherited = |t: usize, i: usize, j: usize| match kekule {
            false if get_bond_order(&self.graphs[t], i, j) == 1.5 => BondKind::Elided,
            _ => bond_kind(&self.graphs[t], i, j),
        };
        // クエリの生成物側に書かれた結合
        for (x, y, expr) in &self.pattern.bonds {
            let (Some(&a), Some(&b)) = (place.get(x), place.get(y)) else {
                continue;
            };
            let kept = || -> Option<BondKind> {
                let ((t, i), (u, j)) = (self.source(*x)?, self.source(*y)?);
                (t == u).then(|| bond_kind(&self.graphs[t], i, j))
            };
            let kind = match expr {
                BondExpr::Single | BondExpr::Up | BondExpr::Down => Some(BondKind::Single),
                BondExpr::UpOrUnspecified | BondExpr::DownOrUnspecified => Some(BondKind::Single),
                BondExpr::Double => Some(BondKind::Double),
                BondExpr::Triple => Some(BondKind::Triple),
                BondExpr::Quadruple => Some(BondKind::Quadruple),
                BondExpr::Dative => Some(BondKind::Dative),
                BondExpr::DativeReverse => Some(BondKind::DativeReverse),
                // `~` は反応物の次数をそのまま使う (RDKit と同じ)
                BondExpr::Any | BondExpr::Ring => kept().or(Some(BondKind::Single)),
                // 芳香族結合は芳香族のまま書き、ケクレ化は読み直すときに任せる
                BondExpr::AromaticB => Some(BondKind::Elided),
                BondExpr::Default if aromatic[a] && aromatic[b] => Some(BondKind::Elided),
                BondExpr::Default => Some(BondKind::Single),
                BondExpr::Not(_) | BondExpr::And(_) | BondExpr::Or(_) => None,
            };
            let kind = kind
                .ok_or_else(|| unsupported("a product bond whose order the query does not give"))?;
            add(&mut kinds, a, b, kind);
        }
        // クエリの生成物側に書かれていない、引き継いだ原子どうしの結合はそのまま残す
        let mut mapped: Vec<((usize, usize), usize)> =
            copied.iter().map(|(k, v)| (*k, *v)).collect();
        mapped.sort_unstable();
        for (n, &((t, i), a)) in mapped.iter().enumerate() {
            for &((u, j), b) in &mapped[n + 1..] {
                // 反応物側のクエリに結合があったなら、書かれていないのは切ったから
                let cut = match (product_maps.get(&a), product_maps.get(&b)) {
                    (Some(&x), Some(&y)) => self.broken.contains(&(x.min(y), x.max(y))),
                    _ => false,
                };
                if t == u && !cut && self.graphs[t].adjacency[i].contains(&j) {
                    add(&mut kinds, a, b, inherited(t, i, j));
                }
            }
        }
        // 一致しなかった側を、結合ごと引き継ぐ
        let mut stack: Vec<(usize, usize)> = copied.keys().copied().collect();
        stack.sort_unstable();
        while let Some((t, x)) = stack.pop() {
            let g = &self.graphs[t];
            let mut around: Vec<usize> = g.adjacency[x].clone();
            around.sort_unstable();
            for y in around {
                if self.matched[t].contains(&y) || implicit_hydrogen(g, y) {
                    continue;
                }
                let next = match copied.get(&(t, y)) {
                    Some(&i) => i,
                    None => {
                        let i = atoms.len();
                        let (atom, hydrogens) = atom_of(g, y, &Spec::default());
                        if hydrogens == Hydrogens::Unknown {
                            count_hydrogens.push(i);
                        }
                        atoms.push(atom);
                        aromatic.push(g.atoms[y].is_aromatic && !kekule);
                        copied.insert((t, y), i);
                        stack.push((t, y));
                        i
                    }
                };
                add(&mut kinds, copied[&(t, x)], next, inherited(t, x, y));
            }
        }
        // 芳香族として書けるのは、芳香族結合でほかの芳香族原子とつながり、ケクレ構造の
        // 多重結合を持たない原子。決まるまで繰り返し、残った芳香族結合は単結合に落とす
        loop {
            let mut changed = false;
            for x in 0..atoms.len() {
                if !aromatic[x] {
                    continue;
                }
                let around = kinds.iter().filter(|e| e.0 == x || e.1 == x);
                let mut joined = false;
                let mut multiple = false;
                for e in around {
                    let other = e.0 + e.1 - x;
                    joined |= e.2 == BondKind::Elided && aromatic[other];
                    multiple |= matches!(e.2, BondKind::Double | BondKind::Triple);
                }
                if !joined || multiple {
                    aromatic[x] = false;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        for e in &mut kinds {
            if e.2 == BondKind::Elided && !(aromatic[e.0] && aromatic[e.1]) {
                e.2 = BondKind::Single;
            }
        }
        for (atom, aromatic) in atoms.iter_mut().zip(&aromatic) {
            atom.aromatic = *aromatic;
        }
        let mut mol = ParsedMolecule {
            neighbor_order: vec![Vec::new(); atoms.len()],
            atoms,
            bonds: Vec::new(),
        };
        for (a, b, kind) in kinds {
            mol.neighbor_order[a].push(mol.bonds.len());
            mol.neighbor_order[b].push(mol.bonds.len());
            mol.bonds.push(BondSpec {
                a,
                b,
                kind,
                ring_closure: None,
            });
        }
        for x in count_hydrogens {
            fill_hydrogens(&mut mol, x);
        }
        // 結合の数が変わった原子の H 数は、引き継がずに数え直す (RDKit と同じ)
        for (x, degree) in inherited_hydrogens {
            if mol.neighbor_order[x].len() != degree {
                fill_hydrogens(&mut mol, x);
            }
        }
        let centers = self.keep_stereo(&mut mol, &copied);
        let (smiles, _) = write::smiles(&mol, &centers);
        parser::parse_cxsmiles(&smiles)
    }
}

impl Side<'_> {
    /// 周りが変わっていない原子と二重結合の立体を引き継ぐ。返り値は
    /// [`write::smiles`] に渡す中心の向き。
    fn keep_stereo(
        &self,
        mol: &mut ParsedMolecule,
        copied: &HashMap<(usize, usize), usize>,
    ) -> Vec<write::Center> {
        let bond_of = |mol: &ParsedMolecule, x: usize, y: usize| {
            let same = |b: &BondSpec| (b.a, b.b) == (x, y) || (b.a, b.b) == (y, x);
            mol.bonds.iter().position(same)
        };
        let mut centers = vec![None; mol.atoms.len()];
        for (t, written) in self.stereo.iter().enumerate() {
            let g = &self.graphs[t];
            for &(c, points, positive) in &written.centers {
                let Some(&x) = copied.get(&(t, c)) else {
                    continue;
                };
                // 中心自身は孤立電子対、水素は書かないので空けておく
                let slot = |p: usize| match p == c || implicit_hydrogen(g, p) {
                    true => Some(None),
                    false => Some(Some(bond_of(mol, x, *copied.get(&(t, p))?)?)),
                };
                let order: Option<Vec<Option<usize>>> = points.iter().map(|&p| slot(p)).collect();
                let Some(order) = order.and_then(|o| <[Option<usize>; 4]>::try_from(o).ok()) else {
                    continue;
                };
                // 結合が増えていれば並びが決まらない
                let bonds = order.iter().flatten().count();
                if mol.neighbor_order[x].len() != bonds {
                    continue;
                }
                if mol.atoms[x].explicit_h.is_none() {
                    fill_hydrogens(mol, x);
                    mol.atoms[x].bracket = true; // 有機サブセットの表記には `@` を書けない
                }
                centers[x] = Some((order, positive));
            }
            // 二重結合の向きは、両端で原子番号の最も小さい隣を基準に書く
            let mut listed = Vec::new();
            for &([i, j, k, l], same) in &written.bonds {
                let ends = [(j, i), (k, l)].map(|(end, reference)| {
                    Some((*copied.get(&(t, end))?, *copied.get(&(t, reference))?))
                });
                let [Some((a, p)), Some((b, q))] = ends else {
                    continue;
                };
                let Some(bond) = bond_of(mol, a, b) else {
                    continue;
                };
                if mol.bonds[bond].kind != BondKind::Double {
                    continue;
                }
                let mut cis = same;
                for (x, reference) in [(a, p), (b, q)] {
                    let other = |e: usize| mol.bonds[e].a + mol.bonds[e].b - x;
                    let others = mol.neighbor_order[x].iter().filter(|&&e| e != bond);
                    cis ^= others.map(|&e| other(e)).min() != Some(reference);
                }
                listed.push((bond, !cis));
            }
            if !listed.is_empty() {
                let mut marked = mol.clone();
                if graph::mark_double_bonds(&mut marked, &listed).is_ok() {
                    *mol = marked;
                }
            }
        }
        centers
    }
}

/// 原子価から H 数を数えて書き込む。
fn fill_hydrogens(mol: &mut ParsedMolecule, x: usize) {
    let order: u32 = mol.neighbor_order[x]
        .iter()
        .map(|&b| {
            let (a, other) = mol.bonds[b].kind.valence();
            u32::from(if mol.bonds[b].a == x { a } else { other })
        })
        .sum();
    let atom = &mut mol.atoms[x];
    let aromatic = atom.aromatic && aromatic_takes_double_bond(&atom.symbol);
    let order = order + u32::from(aromatic);
    let valence = adjusted_valence(&atom.symbol, atom.charge).or_else(|| {
        let known = ORGANIC.contains(&atom.symbol.as_str());
        let valences = known.then(|| default_valences(&atom.symbol))?;
        let fits = valences.iter().find(|&&v| u32::from(v) >= order);
        Some(i32::from(*fits.unwrap_or(valences.last()?)))
    });
    atom.explicit_h = Some((valence.unwrap_or(0) - order as i32).clamp(0, 15) as u8);
}

/// クエリの原子 1 つから決まる具体的な値。`!` や `,` の中は見ない。
#[derive(Default)]
struct Spec {
    /// (元素記号, 芳香族か)
    element: Option<(String, bool)>,
    charge: Option<i8>,
    isotope: Option<u16>,
    hydrogens: Option<u8>,
}

impl Spec {
    fn of(e: &AtomExpr) -> Spec {
        let mut spec = Spec::default();
        spec.collect(e);
        spec
    }

    fn collect(&mut self, e: &AtomExpr) {
        let symbol = |z: u8| {
            let i = (z as usize).checked_sub(1)?;
            crate::elements::SYMBOLS.get(i).map(|s| s.to_string())
        };
        match e {
            AtomExpr::And(v) => v.iter().for_each(|x| self.collect(x)),
            AtomExpr::AtomicNum(z) | AtomExpr::ElemAliphatic(z) => {
                self.element = symbol(*z).map(|s| (s, false)).or(self.element.take());
            }
            AtomExpr::ElemAromatic(z) => {
                self.element = symbol(*z).map(|s| (s, true)).or(self.element.take());
            }
            AtomExpr::Charge(c) => self.charge = Some(*c),
            AtomExpr::Isotope(n) => self.isotope = Some(*n),
            AtomExpr::TotalH(n) => self.hydrogens = Some(*n),
            _ => {}
        }
    }

    /// クエリが書いた H 数。芳香族の原子では、ケクレ構造に直すと数が変わるので使わない。
    fn written_hydrogens(&self) -> Option<u8> {
        match self.element {
            Some((_, true)) => None,
            _ => self.hydrogens,
        }
    }

    /// クエリだけで決まる原子と、H 数の出どころ。元素が決まらなければ None。
    fn alone(&self) -> Option<(AtomSpec, Hydrogens)> {
        let (symbol, _) = self.element.clone()?;
        Some(bracketed(
            AtomSpec {
                symbol,
                aromatic: false,
                isotope: self.isotope,
                charge: self.charge.unwrap_or(0),
                explicit_h: self.written_hydrogens(),
                chirality: None,
                atom_class: None,
                bracket: false,
            },
            self.written_hydrogens().map(|_| Hydrogens::Query),
        ))
    }
}

/// グラフの原子 `x` を、クエリに書かれた値で上書きして写す。
///
/// 角括弧の中に書かれていた H 数は引き継ぎ、原子価から決まる H 数は数え直す
/// (電荷や元素が変われば数も変わる)。
fn atom_of(g: &MoleculeGraph, x: usize, spec: &Spec) -> (AtomSpec, Hydrogens) {
    let atom = &g.atoms[x];
    let parsed = g.parser_to_graph.iter().position(|p| *p == Some(x));
    let parsed = parsed.map(|p| &g.parsed.atoms[p]);
    let written = spec.written_hydrogens();
    let hydrogens = written.or_else(|| parsed.and_then(|a| a.explicit_h));
    let source = match written {
        Some(_) => Hydrogens::Query,
        None => Hydrogens::Source,
    };
    let symbol = match &spec.element {
        Some((symbol, _)) => symbol.clone(),
        None => atom.symbol.clone(),
    };
    bracketed(
        AtomSpec {
            symbol,
            aromatic: false, // 芳香環はケクレ構造で書き出す
            isotope: spec.isotope.or_else(|| parsed.and_then(|a| a.isotope)),
            charge: spec.charge.unwrap_or(atom.formal_charge),
            explicit_h: hydrogens,
            chirality: None,
            atom_class: None,
            bracket: false,
        },
        hydrogens.map(|_| source),
    )
}

/// 生成物の原子の H 数がどこから来たか。
#[derive(Clone, Copy, PartialEq)]
enum Hydrogens {
    /// クエリが書いた数
    Query,
    /// 反応物の角括弧に書かれていた数
    Source,
    /// 書かれていないので、原子価から数える
    Unknown,
}

/// 角括弧が要るかを決め、H 数の出どころを返す。有機サブセットで電荷も同位体も
/// 書かれた H 数もなければ、H 数は書かずに読み直すときの原子価に任せる。
fn bracketed(mut atom: AtomSpec, hydrogens: Option<Hydrogens>) -> (AtomSpec, Hydrogens) {
    let plain = ORGANIC.contains(&atom.symbol.as_str())
        && atom.charge == 0
        && atom.isotope.is_none()
        && hydrogens.is_none();
    if plain {
        atom.explicit_h = None;
        return (atom, Hydrogens::Query); // 原子価から決まるので書かない
    }
    atom.bracket = true;
    atom.explicit_h = atom.explicit_h.or(Some(0));
    (atom, hydrogens.unwrap_or(Hydrogens::Unknown))
}

/// 水素を除いた結合の数。
fn heavy_degree(g: &MoleculeGraph, x: usize) -> usize {
    let around = g.adjacency[x].iter();
    around.filter(|&&y| !implicit_hydrogen(g, y)).count()
}

/// 書き出しで省ける水素 (同位体も電荷もない H) か。
fn implicit_hydrogen(g: &MoleculeGraph, x: usize) -> bool {
    let atom = &g.atoms[x];
    if atom.symbol != "H" || atom.formal_charge != 0 || g.adjacency[x].len() != 1 {
        return false;
    }
    let parsed = g.parser_to_graph.iter().position(|p| *p == Some(x));
    parsed.is_none_or(|p| g.parsed.atoms[p].isotope.is_none())
}

/// グラフの結合 `i`-`j` の次数 (ケクレ構造)。
fn bond_kind(g: &MoleculeGraph, i: usize, j: usize) -> BondKind {
    let found =
        g.bonds.iter().zip(&g.kekule_bond_orders).find(|(b, _)| {
            (b.begin_idx, b.end_idx) == (i, j) || (b.begin_idx, b.end_idx) == (j, i)
        });
    match found.map(|(_, &order)| order.round() as u8) {
        Some(_) if found.is_some_and(|(b, _)| b.dative && b.begin_idx == i) => BondKind::Dative,
        Some(_) if found.is_some_and(|(b, _)| b.dative) => BondKind::DativeReverse,
        Some(2) => BondKind::Double,
        Some(3) => BondKind::Triple,
        Some(4) => BondKind::Quadruple,
        _ => BondKind::Single,
    }
}

/// 役割の範囲に入る原子。
fn in_role(n: usize, role: &Range<usize>) -> Vec<bool> {
    (0..n).map(|x| role.contains(&x)).collect()
}

/// `keep` の原子だけを見たときの連結成分 (原子番号順)。
fn components(pat: &SmartsPattern, keep: &[bool]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; pat.atoms.len()];
    let mut out = Vec::new();
    for start in 0..pat.atoms.len() {
        if seen[start] || !keep[start] {
            continue;
        }
        let mut group = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(x) = stack.pop() {
            group.push(x);
            for &(y, _) in &pat.adj[x] {
                if keep[y] && !seen[y] {
                    seen[y] = true;
                    stack.push(y);
                }
            }
        }
        group.sort_unstable();
        out.push(group);
    }
    out
}

/// パターンのうち `atoms` だけを取り出した部分パターン。
fn part(pat: &SmartsPattern, atoms: &[usize]) -> SmartsPattern {
    let index: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut bonds = Vec::new();
    let mut bond_index = HashMap::new();
    for (i, (a, b, e)) in pat.bonds.iter().enumerate() {
        if let (Some(&x), Some(&y)) = (index.get(a), index.get(b)) {
            bond_index.insert(i, bonds.len());
            bonds.push((x, y, e.clone()));
        }
    }
    let pick = |v: &[usize]| atoms.iter().map(|&x| v[x]).collect::<Vec<_>>();
    let inside = |q: &usize| index.contains_key(q);
    SmartsPattern {
        atoms: atoms.iter().map(|&x| pat.atoms[x].clone()).collect(),
        atom_maps: atoms.iter().map(|&x| pat.atom_maps[x]).collect(),
        optional_maps: atoms.iter().map(|&x| pat.optional_maps[x]).collect(),
        groups: atoms.iter().map(|&x| pat.groups[x]).collect(),
        bonds,
        recursives: pat.recursives.clone(),
        neighbor_order: atoms
            .iter()
            .map(|&x| {
                let order = pat.neighbor_order[x].iter();
                order.filter_map(|b| bond_index.get(b).copied()).collect()
            })
            .collect(),
        hydrogen_slot: pick(&pat.hydrogen_slot),
        lone_pair_slot: pick(&pat.lone_pair_slot),
        doubles: pat
            .doubles
            .iter()
            .filter(|d| d.atoms.iter().all(inside))
            .map(|d| QueryDouble {
                atoms: d.atoms.map(|q| index[&q]),
                same_side: d.same_side,
                optional: d.optional,
            })
            .collect(),
        aliases: pat
            .aliases
            .iter()
            .filter(|(v, ends)| inside(v) && ends.iter().all(inside))
            .map(|(v, ends)| (index[v], ends.iter().map(|q| index[q]).collect()))
            .collect(),
        ..Default::default()
    }
    .indexed()
}

/// 成分ごとの一致から 1 つずつ選んだ組み合わせ。
fn combinations(found: &[Vec<Vec<usize>>]) -> Vec<Vec<&Vec<usize>>> {
    let mut out: Vec<Vec<&Vec<usize>>> = vec![Vec::new()];
    for hits in found {
        let mut next = Vec::new();
        for chosen in &out {
            for hit in hits {
                let mut one = chosen.clone();
                one.push(hit);
                next.push(one);
            }
        }
        out = next;
    }
    out
}
