//! `C1-6 アルキル` のような言葉による R 基の定義。
//!
//! 語句は左から読み、右の語に左の語が置換基として付いていくものとして組み立てる
//! (`C1-6 alkoxy carbonyl` なら C(=O) に O、O にアルキル)。知らない語は読み飛ばさずに
//! エラーにする。

use super::*;

/// 個数の範囲 (両端を含む)。
type Range = (usize, usize);
const MANY: usize = usize::MAX;

fn within(n: usize, r: Range) -> bool {
    r.0 <= n && n <= r.1
}

/// 言葉で書かれた基 1 つ。[`MarkushOptions::describe`] で作る。
#[derive(Debug, Clone)]
pub struct MarkushTerm {
    base: Base,
    subs: Vec<Sub>,
    /// 任意の置換基が付いていてもよい
    free: bool,
    /// 置換基が 1 つ以上要る
    substituted: bool,
    /// 炭素に H が残っていてはならない (`perfluoro`)
    full: bool,
    /// 置換基を含めた炭素の数 (`C7-12 aralkyl`)
    total: Option<Range>,
}

/// 置換基の候補と、付く数。
#[derive(Debug, Clone)]
struct Sub {
    terms: Vec<MarkushTerm>,
    count: Range,
}

#[derive(Debug, Clone)]
enum Base {
    Hydrogen,
    /// 単結合
    Bond,
    /// 原子番号のどれか
    Halogen(Vec<u8>),
    Oxo,
    /// 決まった形の基。`open` の原子の H は置換基に置き換えられる。`bare` なら置換基が
    /// なくてもよい
    Fixed {
        shape: Shape,
        open: Option<usize>,
        bare: bool,
    },
    Chain {
        kind: Chain,
        carbons: Range,
        shape: Option<Shape>,
        /// 結合点の数 (`alkylene` は 2)
        ends: usize,
    },
    Ring {
        kind: Ring,
        carbons: Range,
        atoms: Range,
        shape: Option<Shape>,
        ends: usize,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Chain {
    Alkyl,
    Alkenyl,
    Alkynyl,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ring {
    Cycloalkyl,
    Cycloalkenyl,
    /// 炭素だけの環なら何でも
    Carbocycle,
    Aryl,
    Heteroaryl,
    /// 飽和
    Heterocycloalkyl,
    /// ヘテロ原子を含む環なら何でも
    Heterocycle,
}

/// 原子のつながり方。原子は結合点に近い順。
#[derive(Debug, Clone)]
struct Shape {
    /// (原子番号, 電荷, 同位体, 芳香族, H の数)
    atoms: Vec<(u8, i8, Option<u16>, bool, usize)>,
    /// 前の原子との結合: (前の原子, 次数の 2 倍)
    bonds: Vec<Vec<(usize, u8)>>,
    /// 0 番の原子に結合点があるか
    rooted: bool,
}

impl Shape {
    /// `*` で結合点を書いた SMILES か、`*` のない環。
    fn new(smiles: &str) -> Shape {
        let read = parse_cxsmiles(smiles).and_then(|c| c.to_graph());
        let t = MarkushTarget::new(read.expect("a built-in group"));
        let star = |x: usize| t.graph.atoms[x].atomic_num == 0;
        let n = t.graph.atoms.len();
        let anchor = (0..n).find(|&x| star(x));
        let mut order = vec![anchor.map_or(0, |a| t.bonds[a][0].0)];
        let mut i = 0;
        while i < order.len() {
            for &(y, _) in &t.bonds[order[i]] {
                if !star(y) && !t.hydrogen[y] && !order.contains(&y) {
                    order.push(y);
                }
            }
            i += 1;
        }
        let atom = |&x: &usize| {
            let a = &t.graph.atoms[x];
            let hydrogens = t.hydrogens(x);
            let isotope = t.isotopes[x];
            (
                a.atomic_num,
                a.formal_charge,
                isotope,
                a.is_aromatic,
                hydrogens,
            )
        };
        let earlier = |i: usize| {
            let bond = |j: usize| Some((j, t.order(order[i], order[j])?.twice));
            (0..i).filter_map(bond).collect()
        };
        Shape {
            atoms: order.iter().map(atom).collect(),
            bonds: (0..order.len()).map(earlier).collect(),
            rooted: anchor.is_some(),
        }
    }
}

// ---- 照合 ----

/// 化合物の塊 1 つの中を調べる。
pub(super) struct Block<'a> {
    target: &'a MarkushTarget,
    region: &'a [bool],
    steps: &'a std::cell::Cell<usize>,
    /// 塊の中で環を作っている結合
    ring_bonds: HashSet<(usize, usize)>,
    in_ring: HashSet<usize>,
}

/// 基の原子から出る、基に入らなかった結合: (基の原子, 相手, 鎖の続きだったか)
type Rest = (usize, usize, bool);

impl<'a> Block<'a> {
    pub(super) fn new(
        target: &'a MarkushTarget,
        block: &[usize],
        region: &'a [bool],
        steps: &'a std::cell::Cell<usize>,
    ) -> Block<'a> {
        let number: HashMap<usize, usize> = block.iter().zip(0..).map(|(&x, i)| (x, i)).collect();
        let mut edges = Vec::new();
        for (i, &x) in block.iter().enumerate() {
            let later = target.bonds[x].iter().filter_map(|b| number.get(&b.0));
            edges.extend(later.filter(|&&j| i < j).map(|&j| (i, j)));
        }
        let bridges = crate::graph::find_bridges(block.len(), &edges);
        let mut ring_bonds = HashSet::new();
        let mut in_ring = HashSet::new();
        for (&(i, j), bridge) in edges.iter().zip(bridges) {
            if !bridge {
                let (a, b) = (block[i], block[j]);
                ring_bonds.extend([(a, b), (b, a)]);
                in_ring.extend([a, b]);
            }
        }
        Block {
            target,
            region,
            steps,
            ring_bonds,
            in_ring,
        }
    }

    fn step(&self) -> Result<(), ChemError> {
        match self.steps.get() {
            0 => Err(unsupported("the search takes too many steps")),
            n => {
                self.steps.set(n - 1);
                Ok(())
            }
        }
    }

    /// 骨格の原子 `from[i]` に `at[i]` でつながる塊が、`term` の基か。
    pub(super) fn matches(
        &self,
        term: &MarkushTerm,
        from: &[usize],
        at: &[usize],
    ) -> Result<bool, ChemError> {
        self.step()?;
        let order = if matches!(term.base, Base::Oxo) { 4 } else { 2 };
        let bonds = from.iter().zip(at);
        if bonds
            .map(|(&a, &b)| self.target.order(a, b))
            .any(|o| o.is_none_or(|o| o.twice != order))
            || term.ends() != at.len()
        {
            return Ok(false);
        }
        if term
            .total
            .is_some_and(|t| !within(self.carbons(from, at), t))
        {
            return Ok(false);
        }
        let z = self.target.graph.atoms[at[0]].atomic_num;
        let lone = self.target.isotopes[at[0]].is_none() && self.target.bonds[at[0]].len() == 1;
        match &term.base {
            Base::Hydrogen | Base::Bond => Ok(false),
            Base::Halogen(list) => Ok(lone && list.contains(&z)),
            Base::Oxo => Ok(lone && z == 8),
            Base::Fixed { shape, open, .. } => {
                let mut map = vec![at[0]];
                self.embed(shape, &mut map, &|x| x != from[0], &mut |map| {
                    self.fixed(term, shape, *open, map, from)
                })
            }
            Base::Chain { kind, .. } => {
                if !self.extends(at[0], *kind, term) {
                    return Ok(false);
                }
                let mut own = vec![at[0]];
                let mut edges = Vec::new();
                if !self.edges(at[0], from, NONE, &mut edges) {
                    return Ok(false);
                }
                self.grow(term, *kind, from, at, &mut own, &edges, &mut Vec::new())
            }
            Base::Ring { .. } => self.ring(term, from, at),
        }
    }

    /// `at` から先の炭素の数。
    fn carbons(&self, from: &[usize], at: &[usize]) -> usize {
        let mut seen = vec![at[0]];
        let mut i = 0;
        while i < seen.len() {
            for &(y, _) in &self.target.bonds[seen[i]] {
                if self.region[y] && !from.contains(&y) && !seen.contains(&y) {
                    seen.push(y);
                }
            }
            i += 1;
        }
        let carbon = |x: &&usize| self.target.graph.atoms[**x].atomic_num == 6;
        seen.iter().filter(carbon).count()
    }

    /// `x` から `from` と `back` 以外の重原子への結合を足す。塊の外へつながるなら false。
    fn edges(&self, x: usize, from: &[usize], back: usize, out: &mut Vec<(usize, usize)>) -> bool {
        for &(y, _) in &self.target.bonds[x] {
            if from.contains(&y) || y == back || self.target.hydrogen[y] {
                continue;
            }
            if !self.region[y] {
                return false;
            }
            out.push((x, y));
        }
        true
    }

    /// `shape` の残りの原子を置き、`done` が true を返す置き方があるか。
    fn embed(
        &self,
        shape: &Shape,
        map: &mut Vec<usize>,
        allowed: &dyn Fn(usize) -> bool,
        done: &mut dyn FnMut(&[usize]) -> Result<bool, ChemError>,
    ) -> Result<bool, ChemError> {
        self.step()?;
        let i = map.len() - 1;
        let (z, charge, isotope, aromatic, _) = shape.atoms[i];
        let x = map[i];
        let atom = &self.target.graph.atoms[x];
        let own = (atom.atomic_num, atom.formal_charge, atom.is_aromatic);
        let bonded = |&(j, twice): &(usize, u8)| {
            let order = self.target.order(x, map[j]);
            order.is_some_and(|o| o.twice == twice)
        };
        if own != (z, charge, aromatic)
            || self.target.isotopes[x] != isotope
            || !shape.bonds[i].iter().all(bonded)
        {
            return Ok(false);
        }
        if map.len() == shape.atoms.len() {
            return done(map);
        }
        let parent = map[shape.bonds[i + 1][0].0];
        for &(y, _) in &self.target.bonds[parent] {
            if self.region[y] && allowed(y) && !map.contains(&y) {
                map.push(y);
                let found = self.embed(shape, map, allowed, done);
                map.pop();
                if found? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    fn fixed(
        &self,
        term: &MarkushTerm,
        shape: &Shape,
        open: Option<usize>,
        map: &[usize],
        from: &[usize],
    ) -> Result<bool, ChemError> {
        // 環の N は `amino` ではない (`piperidinyl` など)
        if open.is_some_and(|i| self.in_ring.contains(&map[i])) {
            return Ok(false);
        }
        let mut rest: Vec<Rest> = Vec::new();
        for (i, &x) in map.iter().enumerate() {
            let mut edges = Vec::new();
            if !self.edges(x, from, NONE, &mut edges) {
                return Ok(false);
            }
            edges.retain(|e| !map.contains(&e.1));
            if (!edges.is_empty() && open != Some(i))
                || self.target.hydrogens(x) + edges.len() != shape.atoms[i].4
            {
                return Ok(false);
            }
            rest.extend(edges.iter().map(|e| (e.0, e.1, false)));
        }
        self.substituents(term, &rest)
    }

    /// `x` が鎖の炭素になれるか。
    fn extends(&self, x: usize, kind: Chain, term: &MarkushTerm) -> bool {
        let t = self.target;
        let carbon = |x: usize| {
            let a = &t.graph.atoms[x];
            (a.atomic_num, a.formal_charge) == (6, 0)
                && !a.is_aromatic
                && !self.in_ring.contains(&x)
        };
        let multiple = |&&(_, o): &&(usize, Order)| o.kekule > 2;
        carbon(x)
            && t.isotopes[x].is_none()
            && t.bonds[x].iter().filter(multiple).all(|&(y, o)| {
                if t.graph.atoms[y].atomic_num == 8 {
                    return term.takes_oxo();
                }
                carbon(y)
                    && match kind {
                        Chain::Alkyl => false,
                        Chain::Alkenyl => o.kekule == 4,
                        Chain::Alkynyl => true,
                    }
            })
    }

    /// 鎖を延ばす。続けられる炭素は鎖に入れるが、置換基として挙げられた基になるなら、
    /// そこで切ってもよい。
    #[allow(clippy::too_many_arguments)]
    fn grow(
        &self,
        term: &MarkushTerm,
        kind: Chain,
        from: &[usize],
        at: &[usize],
        own: &mut Vec<usize>,
        edges: &[(usize, usize)],
        rest: &mut Vec<Rest>,
    ) -> Result<bool, ChemError> {
        self.step()?;
        let Some((&(x, y), edges)) = edges.split_first() else {
            return self.chain(term, kind, at, own, rest);
        };
        let extends = self.extends(y, kind, term);
        if extends {
            let mut next = edges.to_vec();
            if !self.edges(y, from, x, &mut next) {
                return Ok(false);
            }
            own.push(y);
            let found = self.grow(term, kind, from, at, own, &next, rest);
            own.pop();
            if found? {
                return Ok(true);
            }
        }
        if !extends || self.listed(term, x, y)? {
            rest.push((x, y, extends));
            let found = self.grow(term, kind, from, at, own, edges, rest);
            rest.pop();
            return found;
        }
        Ok(false)
    }

    /// 置換基として挙げられた基か。
    fn listed(&self, term: &MarkushTerm, x: usize, y: usize) -> Result<bool, ChemError> {
        for t in term.subs.iter().flat_map(|s| &s.terms) {
            if self.matches(t, &[x], &[y])? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn chain(
        &self,
        term: &MarkushTerm,
        kind: Chain,
        at: &[usize],
        own: &[usize],
        rest: &[Rest],
    ) -> Result<bool, ChemError> {
        let Base::Chain { carbons, shape, .. } = &term.base else {
            unreachable!("a chain")
        };
        let has = |order: u8| {
            own.iter().any(|&x| {
                let mut bonds = self.target.bonds[x].iter();
                bonds.any(|b| b.1.kekule == order && own.contains(&b.0))
            })
        };
        let unsaturated = match kind {
            Chain::Alkyl => true,
            Chain::Alkenyl => has(4),
            Chain::Alkynyl => has(6),
        };
        if !unsaturated || !within(own.len(), *carbons) || !at.iter().all(|x| own.contains(x)) {
            return Ok(false);
        }
        if let Some(shape) = shape {
            if !self.shaped(shape, own, at[0])? {
                return Ok(false);
            }
        }
        if term.full && own.iter().any(|&x| self.target.hydrogens(x) > 0) {
            return Ok(false);
        }
        self.substituents(term, rest)
    }

    /// 原子の集まり `own` の形が `shape` と同じか。
    fn shaped(&self, shape: &Shape, own: &[usize], at: usize) -> Result<bool, ChemError> {
        let inner = |x: &usize| {
            let bonds = self.target.bonds[*x].iter();
            bonds.filter(|b| own.contains(&b.0)).count()
        };
        let bonds: usize = own.iter().map(inner).sum();
        if own.len() != shape.atoms.len()
            || bonds != 2 * shape.bonds.iter().map(Vec::len).sum::<usize>()
        {
            return Ok(false);
        }
        for &x in own.iter().filter(|&&x| !shape.rooted || x == at) {
            let allowed = |y: usize| own.contains(&y);
            if self.embed(shape, &mut vec![x], &allowed, &mut |_| Ok(true))? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn ring(&self, term: &MarkushTerm, from: &[usize], at: &[usize]) -> Result<bool, ChemError> {
        let Base::Ring {
            kind,
            carbons,
            atoms,
            shape,
            ..
        } = &term.base
        else {
            unreachable!("a ring")
        };
        if !self.in_ring.contains(&at[0]) {
            return Ok(false);
        }
        let t = self.target;
        let mut own = vec![at[0]];
        let mut i = 0;
        while i < own.len() {
            for &(y, _) in &t.bonds[own[i]] {
                if self.ring_bonds.contains(&(own[i], y)) && !own.contains(&y) {
                    own.push(y);
                }
            }
            i += 1;
        }
        let atom = |x: &usize| &t.graph.atoms[*x];
        let carbon = own.iter().filter(|x| atom(x).atomic_num == 6).count();
        let hetero = carbon < own.len();
        let aromatic = own.iter().filter(|x| atom(x).is_aromatic).count();
        let inner = own.iter().flat_map(|&x| {
            let bonds = t.bonds[x].iter();
            bonds.filter(move |b| self.ring_bonds.contains(&(x, b.0)))
        });
        let highest = inner.map(|b| b.1.twice).max().unwrap_or(2);
        let kind_fits = match kind {
            Ring::Cycloalkyl => !hetero && highest == 2,
            Ring::Cycloalkenyl => !hetero && aromatic == 0 && highest == 4,
            Ring::Carbocycle => !hetero,
            Ring::Aryl => !hetero && aromatic == own.len(),
            Ring::Heteroaryl => hetero && aromatic == own.len(),
            Ring::Heterocycloalkyl => hetero && highest == 2,
            Ring::Heterocycle => hetero,
        };
        let plain =
            |x: &usize| (atom(x).formal_charge == 0 || term.free) && t.isotopes[*x].is_none();
        if !kind_fits
            || !within(carbon, *carbons)
            || !within(own.len(), *atoms)
            || !own.iter().all(plain)
            || !at.iter().all(|x| own.contains(x))
        {
            return Ok(false);
        }
        if let Some(shape) = shape {
            if !self.shaped(shape, &own, at[0])? {
                return Ok(false);
            }
        }
        let mut edges = Vec::new();
        for &x in &own {
            if !self.edges(x, from, NONE, &mut edges) {
                return Ok(false);
            }
        }
        edges.retain(|e| !own.contains(&e.1));
        if term.full && own.iter().any(|&x| t.hydrogens(x) > 0) {
            return Ok(false);
        }
        let rest: Vec<Rest> = edges.iter().map(|e| (e.0, e.1, false)).collect();
        self.substituents(term, &rest)
    }

    /// 基に入らなかった部分を、許された置換基に割り当てられるか。
    fn substituents(&self, term: &MarkushTerm, rest: &[Rest]) -> Result<bool, ChemError> {
        if term.substituted && rest.is_empty() {
            return Ok(false);
        }
        let mut fits = Vec::new();
        for &(x, y, chain) in rest {
            let mut own = Vec::new();
            for (i, sub) in term.subs.iter().enumerate() {
                for t in &sub.terms {
                    if self.matches(t, &[x], &[y])? {
                        own.push(i);
                        break;
                    }
                }
            }
            if term.free && !chain {
                own.push(NONE);
            }
            if own.is_empty() {
                return Ok(false);
            }
            fits.push(own);
        }
        self.share(term, &fits, &mut vec![0; term.subs.len()])
    }

    fn share(
        &self,
        term: &MarkushTerm,
        fits: &[Vec<usize>],
        counts: &mut Vec<usize>,
    ) -> Result<bool, ChemError> {
        self.step()?;
        let Some((first, fits)) = fits.split_first() else {
            let mut all = term.subs.iter().zip(counts.iter());
            return Ok(all.all(|(s, &n)| within(n, s.count)));
        };
        for &i in first {
            if i == NONE {
                if self.share(term, fits, counts)? {
                    return Ok(true);
                }
            } else if counts[i] < term.subs[i].count.1 {
                counts[i] += 1;
                let found = self.share(term, fits, counts);
                counts[i] -= 1;
                if found? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl MarkushTerm {
    fn new(base: Base) -> MarkushTerm {
        MarkushTerm {
            base,
            subs: Vec::new(),
            free: false,
            substituted: false,
            full: false,
            total: None,
        }
    }

    pub(super) fn is_hydrogen(&self) -> bool {
        matches!(self.base, Base::Hydrogen)
    }

    pub(super) fn is_bond(&self) -> bool {
        matches!(self.base, Base::Bond)
    }

    pub(super) fn is_oxo(&self) -> bool {
        matches!(self.base, Base::Oxo)
    }

    pub(super) fn ends(&self) -> usize {
        match self.base {
            Base::Chain { ends, .. } | Base::Ring { ends, .. } => ends,
            Base::Bond => 2,
            _ => 1,
        }
    }

    fn takes_oxo(&self) -> bool {
        self.subs.iter().flat_map(|s| &s.terms).any(|t| t.is_oxo())
    }

    fn is_carbon(&self) -> bool {
        matches!(self.base, Base::Chain { .. } | Base::Ring { .. })
    }

    /// 置換されうるところ (鎖と環、置換基のない `amino` など) のすべてに `f` を適用する。
    /// 適用した数を返す。
    fn each_place(&mut self, f: &dyn Fn(&mut MarkushTerm)) -> usize {
        let bare = matches!(self.base, Base::Fixed { open: Some(_), .. }) && self.subs.is_empty();
        let mut n = 0;
        for sub in &mut self.subs {
            // 候補のうち実際に付くのはどれか 1 つ
            n += sub
                .terms
                .iter_mut()
                .map(|t| t.each_place(f))
                .max()
                .unwrap_or(0);
        }
        if self.is_carbon() || bare {
            f(self);
            n += 1;
        }
        n
    }
}

// ---- 読み取り ----

fn wrong(text: &str, why: impl std::fmt::Display) -> ChemError {
    unsupported(format_args!("cannot read {text:?}: {why}"))
}

/// 語。
#[derive(Debug, Clone, Copy, PartialEq)]
enum Word {
    Skip,
    Hydrogen,
    /// 原子番号の列
    Halogen(&'static [u8]),
    Oxo,
    /// 置換できない基
    Fixed(&'static str),
    /// 左の語が付く基: SMILES と、付く原子 (結合点を除く番号)。最後は単独でも使えるか
    Link(&'static str, usize, bool),
    Chain(Chain, usize),
    /// 決まった形のアルキル
    Alkyl(&'static str),
    Ring(Ring, usize),
    /// 決まった形の環。結合点を書かなければどこでもよい
    Cycle(Ring, &'static str),
    /// ほかの語の並び
    Same(&'static str),
    /// `C1` を含めて数えるアシル
    Alkanoyl,
    Acyl,
    Aralkyl,
    Times(usize, usize),
    Per,
    Lower,
}

const HALOGENS: &[u8] = &[9, 17, 35, 53];

/// (`|` で区切った書き方, 意味)
const WORDS: &[(&str, Word)] = &[
    ("groups|group|radicals|radical|atoms|atom|moiety|residue|基|原子|の|a|an|the", Word::Skip),
    ("hydrogen|水素", Word::Hydrogen),
    ("deuterium|重水素", Word::Fixed("*[2H]")),
    ("halogens|halogen|halogeno|halo|halide|ハロゲン化|ハロゲノ|ハロゲン|ハロ", Word::Halogen(HALOGENS)),
    ("fluorine|fluoro|フルオロ|フッ素|弗素", Word::Halogen(&[9])),
    ("chlorine|chloro|クロロ|塩素", Word::Halogen(&[17])),
    ("bromine|bromo|ブロモ|臭素", Word::Halogen(&[35])),
    ("iodine|iodo|ヨード|ヨウ素|沃素", Word::Halogen(&[53])),
    ("oxo|オキソ", Word::Oxo),
    ("cyano|nitrile|シアノ", Word::Fixed("*C#N")),
    ("nitro|ニトロ", Word::Fixed("*[N+](=O)[O-]")),
    ("azido|アジド", Word::Fixed("*N=[N+]=[N-]")),
    ("hydroxyl|hydroxy|ヒドロキシル|ヒドロキシ|水酸", Word::Fixed("*O")),
    ("mercapto|sulfanyl|thiol|sulfhydryl|メルカプト|スルファニル|チオール", Word::Fixed("*S")),
    ("carboxyl|carboxy|carboxylic acid|カルボキシル|カルボキシ|カルボン酸", Word::Fixed("*C(=O)O")),
    ("formyl|ホルミル", Word::Fixed("*C=O")),
    ("oxy|オキシ", Word::Link("*O", 0, false)),
    ("thio|チオ", Word::Link("*S", 0, false)),
    ("carbonyl|カルボニル", Word::Link("*C=O", 0, false)),
    ("sulfinyl|sulphinyl|スルフィニル", Word::Link("*S=O", 0, false)),
    ("sulfonyl|sulphonyl|スルホニル", Word::Link("*S(=O)=O", 0, false)),
    ("amino|amine|アミノ", Word::Link("*N", 0, true)),
    ("carbamoyl|carboxamide|カルバモイル", Word::Link("*C(=O)N", 2, true)),
    ("sulfamoyl|sulphamoyl|スルファモイル", Word::Link("*S(=O)(=O)N", 3, true)),
    ("alkyl|alk|アルキル|アルク", Word::Chain(Chain::Alkyl, 1)),
    ("alkenyl|アルケニル", Word::Chain(Chain::Alkenyl, 1)),
    ("alkynyl|アルキニル", Word::Chain(Chain::Alkynyl, 1)),
    ("alkylene|アルキレン", Word::Chain(Chain::Alkyl, 2)),
    ("alkenylene|アルケニレン", Word::Chain(Chain::Alkenyl, 2)),
    ("alkynylene|アルキニレン", Word::Chain(Chain::Alkynyl, 2)),
    ("cycloalkyl|シクロアルキル", Word::Ring(Ring::Cycloalkyl, 1)),
    ("cycloalk|シクロアルク", Word::Ring(Ring::Cycloalkyl, 1)),
    ("cycloalkylene|シクロアルキレン", Word::Ring(Ring::Cycloalkyl, 2)),
    ("cycloalkenyl|シクロアルケニル", Word::Ring(Ring::Cycloalkenyl, 1)),
    ("carbocyclyl|carbocyclic|carbocycle|カルボシクリル|炭素環", Word::Ring(Ring::Carbocycle, 1)),
    ("aryl|アリール", Word::Ring(Ring::Aryl, 1)),
    ("arylene|アリーレン", Word::Ring(Ring::Aryl, 2)),
    ("heteroaryl|hetaryl|aromatic heterocyclic|aromatic heterocycle|ヘテロアリール|芳香族複素環|芳香族ヘテロ環", Word::Ring(Ring::Heteroaryl, 1)),
    ("heteroarylene|ヘテロアリーレン", Word::Ring(Ring::Heteroaryl, 2)),
    ("heterocycloalkyl|ヘテロシクロアルキル", Word::Ring(Ring::Heterocycloalkyl, 1)),
    ("heterocyclyl|heterocyclic|heterocycle|ヘテロシクリル|ヘテロ環|複素環", Word::Ring(Ring::Heterocycle, 1)),
    ("alkoxy", Word::Same("alk oxy")),
    ("アルコキシ", Word::Same("アルク オキシ")),
    ("cycloalkoxy|シクロアルコキシ", Word::Same("cycloalk oxy")),
    ("alkaryl|アルカリール", Word::Same("alkyl aryl")),
    ("aralkyl|アラルキル", Word::Aralkyl),
    ("aroyl|アロイル", Word::Same("aryl carbonyl")),
    ("alkanoyl|アルカノイル", Word::Alkanoyl),
    ("acyl|アシル", Word::Acyl),
    ("methyl|メチル", Word::Alkyl("*C")),
    ("ethyl|エチル", Word::Alkyl("*CC")),
    ("propyl|n-propyl|プロピル|n-プロピル", Word::Alkyl("*CCC")),
    ("isopropyl|i-propyl|iso-propyl|イソプロピル|i-プロピル", Word::Alkyl("*C(C)C")),
    ("butyl|n-butyl|ブチル|n-ブチル", Word::Alkyl("*CCCC")),
    ("isobutyl|i-butyl|iso-butyl|イソブチル|i-ブチル", Word::Alkyl("*CC(C)C")),
    ("sec-butyl|s-butyl|sec-ブチル|s-ブチル", Word::Alkyl("*C(C)CC")),
    ("tert-butyl|t-butyl|tertiary butyl|tert-ブチル|t-ブチル|ターシャリーブチル", Word::Alkyl("*C(C)(C)C")),
    ("pentyl|n-pentyl|ペンチル|n-ペンチル", Word::Alkyl("*CCCCC")),
    ("hexyl|n-hexyl|ヘキシル|n-ヘキシル", Word::Alkyl("*CCCCCC")),
    ("methoxy|メトキシ", Word::Same("methyl oxy")),
    ("ethoxy|エトキシ", Word::Same("ethyl oxy")),
    ("propoxy|n-propoxy|プロポキシ|n-プロポキシ", Word::Same("propyl oxy")),
    ("isopropoxy|i-propoxy|イソプロポキシ", Word::Same("isopropyl oxy")),
    ("butoxy|n-butoxy|ブトキシ|n-ブトキシ", Word::Same("butyl oxy")),
    ("tert-butoxy|t-butoxy|tert-ブトキシ|t-ブトキシ", Word::Same("tert-butyl oxy")),
    ("acetyl|アセチル", Word::Same("methyl carbonyl")),
    ("acetoxy|アセトキシ", Word::Same("methyl carbonyl oxy")),
    ("cyclopropyl|シクロプロピル", Word::Cycle(Ring::Cycloalkyl, "C1CC1")),
    ("cyclobutyl|シクロブチル", Word::Cycle(Ring::Cycloalkyl, "C1CCC1")),
    ("cyclopentyl|シクロペンチル", Word::Cycle(Ring::Cycloalkyl, "C1CCCC1")),
    ("cyclohexyl|シクロヘキシル", Word::Cycle(Ring::Cycloalkyl, "C1CCCCC1")),
    ("cycloheptyl|シクロヘプチル", Word::Cycle(Ring::Cycloalkyl, "C1CCCCCC1")),
    ("adamantyl|アダマンチル", Word::Cycle(Ring::Cycloalkyl, "C1C2CC3CC1CC(C2)C3")),
    ("phenyl|フェニル", Word::Cycle(Ring::Aryl, "c1ccccc1")),
    ("naphthyl|ナフチル", Word::Cycle(Ring::Aryl, "c1ccc2ccccc2c1")),
    ("anthryl|anthracenyl|アントリル", Word::Cycle(Ring::Aryl, "c1ccc2cc3ccccc3cc2c1")),
    ("benzyl|ベンジル", Word::Same("phenyl methyl")),
    ("phenethyl|フェネチル", Word::Fixed("*CCc1ccccc1")),
    ("benzoyl|ベンゾイル", Word::Same("phenyl carbonyl")),
    ("phenoxy|フェノキシ", Word::Same("phenyl oxy")),
    ("pyridyl|pyridinyl|ピリジル|ピリジニル", Word::Cycle(Ring::Heteroaryl, "c1ccncc1")),
    ("pyrimidinyl|pyrimidyl|ピリミジニル|ピリミジル", Word::Cycle(Ring::Heteroaryl, "c1cncnc1")),
    ("pyrazinyl|ピラジニル", Word::Cycle(Ring::Heteroaryl, "c1cnccn1")),
    ("pyridazinyl|ピリダジニル", Word::Cycle(Ring::Heteroaryl, "c1ccnnc1")),
    ("furyl|furanyl|フリル|フラニル", Word::Cycle(Ring::Heteroaryl, "c1ccoc1")),
    ("thienyl|チエニル", Word::Cycle(Ring::Heteroaryl, "c1ccsc1")),
    ("indolyl|インドリル", Word::Cycle(Ring::Heteroaryl, "c1ccc2[nH]ccc2c1")),
    ("quinolinyl|quinolyl|キノリニル|キノリル", Word::Cycle(Ring::Heteroaryl, "c1ccc2ncccc2c1")),
    ("isoquinolinyl|isoquinolyl|イソキノリニル|イソキノリル", Word::Cycle(Ring::Heteroaryl, "c1ccc2cnccc2c1")),
    ("pyrrolyl|ピロリル", Word::Cycle(Ring::Heteroaryl, "c1cc[nH]c1")),
    ("imidazolyl|イミダゾリル", Word::Cycle(Ring::Heteroaryl, "c1c[nH]cn1")),
    ("pyrazolyl|ピラゾリル", Word::Cycle(Ring::Heteroaryl, "c1cn[nH]c1")),
    ("thiazolyl|チアゾリル", Word::Cycle(Ring::Heteroaryl, "c1cscn1")),
    ("oxazolyl|オキサゾリル", Word::Cycle(Ring::Heteroaryl, "c1cocn1")),
    ("piperidinyl|piperidyl|ピペリジニル|ピペリジル", Word::Cycle(Ring::Heterocycloalkyl, "C1CCNCC1")),
    ("pyrrolidinyl|ピロリジニル", Word::Cycle(Ring::Heterocycloalkyl, "C1CCNC1")),
    ("piperazinyl|ピペラジニル", Word::Cycle(Ring::Heterocycloalkyl, "C1CNCCN1")),
    ("morpholinyl|モルホリニル", Word::Cycle(Ring::Heterocycloalkyl, "C1COCCN1")),
    ("mono|モノ", Word::Times(1, 1)),
    ("%", Word::Times(1, 2)),
    ("di|ジ", Word::Times(2, 2)),
    ("tri|トリ", Word::Times(3, 3)),
    ("tetra|テトラ", Word::Times(4, 4)),
    ("penta|ペンタ", Word::Times(5, 5)),
    ("per|パー|ペル", Word::Per),
    ("lower|低級", Word::Lower),
];

/// 先にそろえておく言い回し。`?<` は「右の基で置換されていてもよい」、`!<` は「右の基で
/// 置換された」、`?>` と `!>` は置換基が左に書かれたもの、`?` と `!` は置換基を問わないもの。
const PHRASES: &[(&str, &str)] = &[
    ("同一または異なる", ""),
    ("同一又は異なる", ""),
    ("同一でも異なっていてもよい", ""),
    ("same or different", ""),
    ("selected from the group consisting of", ""),
    ("selected from", ""),
    ("から選ばれる", ""),
    ("から選択される", ""),
    ("which may be", ""),
    ("which is", ""),
    ("may be", "optionally"),
    ("optionally optionally", "optionally"),
    ("straight or branched chain", ""),
    ("straight chain or branched chain", ""),
    ("straight chain or branched", ""),
    ("straight-chain or branched", ""),
    ("straight- or branched-chain", ""),
    ("straight or branched", ""),
    ("linear or branched", ""),
    ("branched or linear", ""),
    ("branched or unbranched", ""),
    ("unbranched or branched", ""),
    ("直鎖状または分岐鎖状の", ""),
    ("直鎖状又は分岐鎖状の", ""),
    ("直鎖状もしくは分岐鎖状の", ""),
    ("直鎖または分岐鎖の", ""),
    ("直鎖又は分岐鎖の", ""),
    ("直鎖もしくは分岐鎖の", ""),
    ("直鎖または分岐の", ""),
    ("直鎖又は分岐の", ""),
    ("直鎖もしくは分岐の", ""),
    ("mono- or di-", "%"),
    ("mono-or di-", "%"),
    ("mono- and di-", "%"),
    ("mono or di", "%"),
    ("mono/di", "%"),
    ("モノ-またはジ-", "%"),
    ("モノ又はジ", "%"),
    ("モノまたはジ", "%"),
    ("モノもしくはジ", "%"),
    ("non-substituted", "unsubstituted"),
    ("nonsubstituted", "unsubstituted"),
    (
        "unsubstituted or optionally substituted",
        "optionally substituted",
    ),
    ("unsubstituted or substituted", "optionally substituted"),
    ("substituted or unsubstituted", "optionally substituted"),
    ("unsubstituted", ""),
    ("optionally substituted with", "?<"),
    ("optionally substituted by", "?<"),
    ("optionally substituted", "?"),
    ("substituted with", "!<"),
    ("substituted by", "!<"),
    ("substituted", "!"),
    ("置換基を有していてもよい", "?"),
    ("置換基を有してもよい", "?"),
    ("置換されていても良い", "置換されていてもよい"),
    ("で置換されていてもよい", "?>"),
    ("で置換されてもよい", "?>"),
    ("で置換された", "!>"),
    ("置換されていてもよい", "?"),
    ("置換されてもよい", "?"),
    ("置換または無置換の", "?"),
    ("置換又は無置換の", "?"),
    ("置換もしくは無置換の", "?"),
    ("置換または非置換の", "?"),
    ("置換又は非置換の", "?"),
    ("置換もしくは非置換の", "?"),
    ("無置換の", ""),
    ("非置換の", ""),
    ("置換基を有する", "!"),
    ("置換された", "!"),
    ("置換", "!"),
    ("one or more", "1-0個"),
    ("1 or more", "1-0個"),
    ("at least one", "1-0個"),
    ("1個以上の", "1-0個"),
    ("1以上の", "1-0個"),
    ("1つ以上の", "1-0個"),
    ("1個または複数の", "1-0個"),
    ("1個又は複数の", "1-0個"),
    ("one, two or three", "1-3個"),
    ("one, two, or three", "1-3個"),
    ("1, 2 or 3", "1-3個"),
    ("1, 2, or 3", "1-3個"),
    ("one to three", "1-3個"),
    ("one or two", "1-2個"),
    ("and/or", ","),
    ("および/または", ","),
    ("及び/又は", ","),
    ("または", ","),
    ("又は", ","),
    ("もしくは", ","),
    ("若しくは", ","),
    ("および", ","),
    ("及び", ","),
    ("それぞれ", "each"),
    ("ないし", "-"),
    ("乃至", "-"),
    ("炭素原子数", "炭素数"),
    ("carbon atoms", "carbons"),
    ("carbon atom", "carbons"),
];

/// 全角・下付き・ダッシュをそろえる。
fn fold(c: char) -> char {
    match c {
        '\u{ff01}'..='\u{ff5d}' => char::from_u32(c as u32 - 0xfee0).expect("ASCII"),
        '₀'..='₉' => char::from(b'0' + (c as u32 - '₀' as u32) as u8),
        '‐' | '‑' | '‒' | '–' | '—' | '―' | '−' | '~' | '～' | '〜' => '-',
        '、' => ',',
        '\u{3000}' | '\t' | '\n' | '\u{a0}' => ' ',
        c => c,
    }
}

/// 示性式の代わりに置く文字の先頭 (私用領域)。
const FORMULA: u32 = 0xe000;
const MAX_FORMULAS: usize = 1000;

/// 示性式を抜き出し、1 文字に置き換える。大文字小文字を失う前に行う。
fn take_formulas(text: &str) -> (String, Vec<String>) {
    let mut formulas = Vec::new();
    let mut out = String::new();
    let inside = |c: char| c.is_ascii_alphanumeric() || "()=#-".contains(c);
    let mut rest = text;
    while let Some(first) = rest.chars().next() {
        let end = if inside(first) {
            rest.find(|c| !inside(c)).unwrap_or(rest.len())
        } else {
            first.len_utf8()
        };
        let (token, after) = rest.split_at(end);
        match formula::smiles(token) {
            Some(s) if token.len() > 2 && formulas.len() < MAX_FORMULAS => {
                let c = FORMULA + formulas.len() as u32;
                out.push(char::from_u32(c).expect("private use"));
                formulas.push(s);
            }
            _ => out.push_str(token),
        }
        rest = after;
    }
    (out, formulas)
}

/// 大文字小文字と言い回しをそろえる。
fn normalize(text: &str) -> String {
    let mut s = text.to_ascii_lowercase();
    s = s.split_whitespace().collect::<Vec<_>>().join(" ");
    // 数の間の「or」「to」「から」は範囲
    let mut chars: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let after_number = i > 0 && {
            let before = chars[..i]
                .iter()
                .rev()
                .find(|c| !matches!(c, ' ' | '-' | ')'));
            before.is_some_and(char::is_ascii_digit)
        };
        let word = ["to", "or", "から", "または", "又は", "もしくは"].iter().find(|w| {
            let n = w.chars().count();
            let mut next = chars[i..].iter().skip(n).filter(|c| !matches!(c, ' ' | '-' | '('));
            let next = [next.next(), next.next()];
            let number = matches!(next, [Some(a), _] if a.is_ascii_digit())
                || matches!(next, [Some('c'), Some(b)] if b.is_ascii_digit() && w.starts_with("to"));
            chars[i..].iter().take(n).copied().eq(w.chars()) && number
        });
        if let (true, Some(w)) = (after_number, word) {
            chars.splice(i..i + w.chars().count(), ['-']);
        }
        i += 1;
    }
    s = chars.into_iter().collect();
    for (from, to) in PHRASES {
        s = s.replace(from, to);
    }
    for (from, to) in [(" or ", ","), (" and ", ","), (" to ", " - ")] {
        s = s.replace(from, to);
    }
    // ハイフンの重なりと、前後の空白
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '-' => {
                while out.ends_with([' ', '-']) {
                    out.pop();
                }
                out.push('-');
            }
            ' ' if out.ends_with(['-', ' ']) => {}
            c => out.push(c),
        }
    }
    out.trim().to_string()
}

/// 括弧の外の `at` で区切る。
fn split(s: &str, at: char) -> Vec<&str> {
    let mut depth = 0;
    s.split(|c| {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        depth == 0 && c == at
    })
    .map(str::trim)
    .filter(|p| !p.is_empty())
    .collect()
}

/// 言葉で書かれた基の並び。
pub(super) fn read(text: &str) -> Result<Vec<MarkushTerm>, ChemError> {
    if text.contains(['?', '!', '<', '>', '%']) {
        return Err(wrong(text, "unexpected symbol"));
    }
    let folded: String = text.chars().map(fold).collect();
    let private = |c: char| (FORMULA..FORMULA + MAX_FORMULAS as u32).contains(&(c as u32));
    if folded.contains(private) {
        return Err(wrong(text, "unexpected symbol"));
    }
    let (s, formulas) = take_formulas(&folded);
    let s = normalize(&s);
    let mut depth = 0;
    for c in s.chars() {
        depth += match c {
            '(' | '[' => 1,
            ')' | ']' => -1,
            _ => 0,
        };
        if depth < 0 {
            break;
        }
    }
    if depth != 0 {
        return Err(wrong(text, "unbalanced parentheses"));
    }
    let mut out = Vec::new();
    for clause in s.split(';').map(str::trim).filter(|c| !c.is_empty()) {
        out.extend(list(clause, &formulas).map_err(|e| wrong(text, e))?);
    }
    if out.is_empty() {
        return Err(wrong(text, "nothing is described"));
    }
    Ok(out)
}

/// ラベルが `alkyl` や `C1-C6 alkyl` のように基の種類を書いたものなら、その基。
pub(super) fn label(label: &str) -> Option<Vec<MarkushTerm>> {
    let text = match label {
        "Ar" => "optionally substituted aryl; optionally substituted heteroaryl",
        "Hal" | "hal" => "halogen",
        l if l.chars().count() < 4 => return None,
        l => l,
    };
    read(text).ok()
}

/// 1 つの節: 基の並びと、それを置換する基。
fn list(s: &str, formulas: &[String]) -> Result<Vec<MarkushTerm>, String> {
    let mut s = s.trim();
    while let Some(inner) = enclosed(s) {
        s = inner;
    }
    // 「A で置換された B」は最後、「B substituted with A」は最初の印で分ける
    let right = s.rfind("?>").max(s.rfind("!>"));
    let left = s.find("?<").into_iter().chain(s.find("!<")).min();
    let Some(at) = right.or(left) else {
        let items = split(s, ',').into_iter().map(|t| item(t, formulas));
        return Ok(items.collect::<Result<Vec<_>, _>>()?.concat());
    };
    let optional = s[at..].starts_with('?');
    let (before, after) = (s[..at].trim(), s[at + 2..].trim());
    // `X (optionally substituted with A)`
    let open = before
        .char_indices()
        .rev()
        .try_fold(0, |depth, (i, c)| match c {
            ')' => Ok(depth + 1),
            '(' if depth == 0 => Err(i),
            '(' => Ok(depth - 1),
            _ => Ok(depth),
        });
    let (head, by, tail) = match open {
        Err(i) => {
            let closing = split_closing(after).ok_or("unbalanced parentheses")?;
            let outer = before[..i].trim();
            let inner = before[i + 1..].trim();
            match (right, outer.is_empty()) {
                (Some(_), false) if closing.0.is_empty() => (outer, inner, closing.1),
                (None, false) if inner.is_empty() => (outer, closing.0, closing.1),
                _ => return Err("cannot tell what is substituted".into()),
            }
        }
        Ok(_) if right.is_some() => (after, before, ""),
        Ok(_) => (before, after, ""),
    };
    if !tail.trim_matches([' ', ',']).is_empty() {
        return Err("separate the groups with ';'".into());
    }
    let (count, by) = count(by);
    let by = list(by, formulas)?;
    if by.iter().any(MarkushTerm::is_hydrogen) {
        return Err("hydrogen as a substituent (separate the groups with ';')".into());
    }
    if by.is_empty() || by.iter().any(|t| t.ends() > 1) {
        return Err("no substituent".into());
    }
    let each = head.strip_suffix("each").or(head.strip_prefix("each"));
    let items = split(each.unwrap_or(head), ',');
    // 英語では直前の基、日本語では直後の基だけに掛かる
    let own = if open.is_ok() && right.is_some() {
        0
    } else {
        items.len().saturating_sub(1)
    };
    if items.is_empty() {
        return Err("nothing is substituted".into());
    }
    let mut out = Vec::new();
    for (i, text) in items.into_iter().enumerate() {
        let mut terms = item(text, formulas)?;
        if i == own || each.is_some() {
            let sub = Sub {
                terms: by.clone(),
                count: (if optional { 0 } else { count.0.max(1) }, count.1),
            };
            for t in &mut terms {
                let n = t.each_place(&|t| t.subs.push(sub.clone()));
                if n == 0 {
                    return Err(format!("{text:?} cannot be substituted"));
                }
                if n > 1 && sub.count != (0, MANY) {
                    return Err(format!("which part of {text:?} is substituted is unclear"));
                }
            }
        }
        out.extend(terms);
    }
    Ok(out)
}

/// 全体を囲む括弧の中身。
fn enclosed(s: &str) -> Option<&str> {
    let (inner, rest) = split_closing(s.strip_prefix('(')?)?;
    rest.is_empty().then_some(inner)
}

/// 対応する `(` のない最初の `)` で分ける。
fn split_closing(s: &str) -> Option<(&str, &str)> {
    let mut depth = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' if depth == 0 => return Some((s[..i].trim(), s[i + 1..].trim())),
            ')' => depth -= 1,
            _ => {}
        }
    }
    None
}

/// `3` か `1-3`。
fn number(s: &str) -> Option<(Range, &str)> {
    let digits = |s: &str| s.len() - s.trim_start_matches(|c: char| c.is_ascii_digit()).len();
    let n = digits(s);
    let first: usize = s[..n].parse().ok()?;
    let rest = &s[n..];
    if let Some(r) = rest.strip_prefix('-') {
        let r = r.strip_prefix('c').unwrap_or(r);
        let m = digits(r);
        if m > 0 {
            return Some(((first, r[..m].parse().ok()?), &r[m..]));
        }
    }
    Some(((first, first), rest))
}

/// 置換基の数: `1-3個の` か `1-3 `。
fn count(s: &str) -> (Range, &str) {
    let any = (0, MANY);
    let Some((range, rest)) = number(s) else {
        return (any, s);
    };
    let rest = rest.trim_start();
    if let Some(r) = rest.strip_prefix('個') {
        let r = r.trim_start_matches('の').trim_start();
        let most = if range.1 == 0 { MANY } else { range.1 };
        return ((range.0, most), r.strip_prefix("of ").unwrap_or(r));
    }
    let ring = ["-member", "member", "員"]
        .iter()
        .any(|w| rest.starts_with(w));
    if ring || !rest.starts_with(|c: char| c.is_alphabetic()) {
        return (any, s);
    }
    (range, rest)
}

/// 語を 1 つ読む。英語の短い語は、別の語の一部でないときだけ。
fn word(s: &str) -> Option<(Word, usize)> {
    let mut best: Option<(Word, usize)> = None;
    for (names, word) in WORDS {
        for name in names.split('|') {
            let Some(rest) = s.strip_prefix(name) else {
                continue;
            };
            let end = rest.starts_with(|c: char| c.is_ascii_lowercase());
            if best.is_none_or(|b| b.1 < name.len())
                && !(end && *word == Word::Skip && name.is_ascii())
            {
                best = Some((*word, name.len()));
            }
        }
    }
    best
}

/// 並びの中の 1 項目。
fn item(text: &str, formulas: &[String]) -> Result<Vec<MarkushTerm>, String> {
    let mut s = text.trim().trim_start_matches('-').trim_end_matches('-');
    for article in ["a ", "an ", "the "] {
        s = s.strip_prefix(article).unwrap_or(s);
    }
    let mut chars = s.chars();
    if let (Some(c), None) = (chars.next(), chars.next()) {
        let i = (c as u32).checked_sub(FORMULA);
        if let Some(smiles) = i.and_then(|i| formulas.get(i as usize)) {
            return Ok(vec![fixed(smiles, None, true)]);
        }
    }
    // 略号 (`CF3`, `N(CH3)2`)
    let halogen = |s: &str| ["f", "cl", "br", "i"].iter().position(|h| *h == s);
    if let Some(i) = halogen(s) {
        return Ok(vec![MarkushTerm::new(Base::Halogen(vec![HALOGENS[i]]))]);
    }
    let bonds = [
        "bond",
        "single bond",
        "direct bond",
        "covalent bond",
        "single covalent bond",
        "結合",
        "単結合",
        "直接結合",
        "共有結合",
    ];
    if bonds.contains(&s) {
        return Ok(vec![MarkushTerm::new(Base::Bond)]);
    }
    if s == "h" {
        return Ok(vec![MarkushTerm::new(Base::Hydrogen)]);
    }
    let known = |(names, _): &&(&str, &str)| names.split(' ').any(|n| n.eq_ignore_ascii_case(s));
    if let Some((_, smiles)) = ABBREVIATIONS.iter().find(known) {
        return Ok(vec![fixed(smiles, None, true)]);
    }
    // `-O-alkyl` は結合点の側から書いたもの
    for (prefix, link) in [
        ("o-", "oxy"),
        ("s-", "thio"),
        ("nh-", "amino"),
        ("co-", "carbonyl"),
        ("so2-", "sulfonyl"),
    ] {
        if let Some(rest) = s.strip_prefix(prefix) {
            return compose(&format!("{rest} {link}"));
        }
    }
    compose(s)
}

fn fixed(smiles: &str, open: Option<usize>, bare: bool) -> MarkushTerm {
    let shape = Shape::new(smiles);
    MarkushTerm::new(Base::Fixed { shape, open, bare })
}

/// 項目を語に分けて組み立てる。
#[derive(Default)]
struct Composer {
    /// 読み終えたところまでの基 (どれか)
    current: Vec<MarkushTerm>,
    /// `current` が次の語に付く数。書かれていなければ None
    times: Option<Range>,
    next_times: Option<Range>,
    carbons: Option<Range>,
    atoms: Option<Range>,
    per: bool,
    /// `lower` とあったか。後に書かれた炭素数のほうを採る
    lower: bool,
    /// `current` に炭素数が書かれていたか
    ranged: bool,
    free: bool,
    substituted: bool,
}

fn compose(text: &str) -> Result<Vec<MarkushTerm>, String> {
    let mut c = Composer::default();
    c.words(text)?;
    if let Some(r) = c.carbons.take() {
        // `alkyl having 1 to 6 carbon atoms`, `lower alkyl (C1-6)`
        let set = |t: &mut MarkushTerm| t.set_carbons(r);
        if (c.ranged && !c.lower) || c.current.is_empty() || !c.current.iter_mut().all(set) {
            return Err(format!("carbon count without a group in {text:?}"));
        }
    }
    if c.atoms.is_some() || c.next_times.is_some() || c.per || c.times.is_some() {
        return Err(format!("a prefix without a group in {text:?}"));
    }
    if c.current.is_empty() {
        return Err(format!("no group in {text:?}"));
    }
    if !c.current.iter().all(MarkushTerm::complete) {
        return Err(format!("{text:?} is not a whole group"));
    }
    if c.free || c.substituted {
        let only = c.substituted;
        for t in &mut c.current {
            let n = t.each_place(&|t| t.free = true);
            if n == 0 || (only && n > 1) {
                return Err(format!("which part of {text:?} is substituted is unclear"));
            }
            t.each_place(&|t| t.substituted = only);
        }
    }
    Ok(c.current)
}

impl Composer {
    fn words(&mut self, text: &str) -> Result<(), String> {
        let mut s = text;
        loop {
            s = s.trim_start_matches([' ', '-', '(', ')', '[', ']']);
            if s.is_empty() {
                return Ok(());
            }
            if let Some(r) = s.strip_prefix('?').or(s.strip_prefix('!')) {
                let optional = s.starts_with('?');
                if !self.current.is_empty() {
                    // `halogen-substituted alkyl`
                    if optional {
                        return Err(format!("which part of {text:?} is substituted is unclear"));
                    }
                    self.times = self.times.or(Some((1, MANY)));
                } else if optional {
                    self.free = true;
                } else {
                    self.free = true;
                    self.substituted = true;
                }
                s = r;
                continue;
            }
            let carbons = s.strip_prefix('c').and_then(number);
            let named = s.strip_prefix("炭素数").and_then(number);
            if let Some((r, rest)) = carbons.or(named) {
                self.carbon_range(r, text)?;
                s = rest.trim_start_matches('個');
                continue;
            }
            if let Some((r, rest)) = number(s) {
                let rest = rest.trim_start_matches([' ', '-']);
                let ring = ["membered", "員環", "員"];
                if let Some(rest) = ring.iter().find_map(|w| rest.strip_prefix(w)) {
                    if self.atoms.replace(r).is_some() || r.0 > r.1 {
                        return Err(format!("ring size in {text:?}"));
                    }
                    s = rest;
                    continue;
                }
                if let Some(rest) = rest.strip_prefix("carbons").or(rest.strip_prefix("carbon")) {
                    self.carbon_range(r, text)?;
                    s = rest;
                    continue;
                }
                // `1-5-halogeno-C1-4-alkyl`
                if self.next_times.is_none() && matches!(word(rest), Some((Word::Halogen(_), _))) {
                    self.next_times = Some(r);
                    s = rest;
                    continue;
                }
            }
            // `having from 1 to 6 carbon atoms`
            let before_count = ["having ", "from ", "of ", "with ", "containing "].iter();
            let mut before_count = before_count.filter_map(|w| s.strip_prefix(w));
            if let Some(rest) = before_count.next() {
                let rest = rest.trim_start().trim_start_matches("from ");
                if number(rest).is_some() {
                    s = rest;
                    continue;
                }
            }
            let Some((word, n)) = word(s) else {
                return Err(format!("unknown word {s:?}"));
            };
            s = &s[n..];
            self.add(word, text)?;
        }
    }

    fn carbon_range(&mut self, r: Range, text: &str) -> Result<(), String> {
        if self.carbons.replace(r).is_some() || r.0 > r.1 || r.0 == 0 {
            return Err(format!("carbon count in {text:?}"));
        }
        Ok(())
    }

    fn add(&mut self, word: Word, text: &str) -> Result<(), String> {
        let ring = |kind: Ring, ends: usize| Base::Ring {
            kind,
            carbons: (0, MANY),
            atoms: (3, MANY),
            shape: None,
            ends,
        };
        let new = match word {
            Word::Skip => return Ok(()),
            Word::Same(words) => {
                for w in words.split(' ') {
                    self.words(w)?;
                }
                return Ok(());
            }
            Word::Times(a, b) => {
                if self.next_times.replace((a, b)).is_some() {
                    return Err(format!("two prefixes in a row in {text:?}"));
                }
                return Ok(());
            }
            Word::Per => {
                self.per = true;
                return Ok(());
            }
            Word::Lower => {
                self.lower = true;
                return self.carbon_range((1, 6), text);
            }
            Word::Alkanoyl | Word::Acyl => {
                let range = self.carbons.take();
                let mut out = Vec::new();
                let (a, b) = range.unwrap_or((2, MANY));
                if a == 1 {
                    out.push(fixed("*C=O", None, true));
                }
                let mut by = Vec::new();
                if b > 1 {
                    let mut alkyl = chain(Chain::Alkyl, 1);
                    let most = if b == MANY { b } else { b - 1 };
                    alkyl.set_carbons((a.max(2) - 1, most));
                    by.push(alkyl);
                    if word == Word::Acyl && range.is_none() {
                        by.push(MarkushTerm::new(ring(Ring::Aryl, 1)));
                    }
                }
                if !self.current.is_empty() {
                    return Err(format!("a prefix of acyl in {text:?}"));
                }
                if !by.is_empty() {
                    let mut acyl = fixed("*C=O", Some(0), false);
                    acyl.subs.push(Sub {
                        terms: by,
                        count: (1, 1),
                    });
                    out.push(acyl);
                }
                self.ranged = true;
                return self.finish(out);
            }
            Word::Aralkyl => {
                let total = self.carbons.take();
                self.add(Word::Ring(Ring::Aryl, 1), text)?;
                self.add(Word::Chain(Chain::Alkyl, 1), text)?;
                self.current.iter_mut().for_each(|t| t.total = total);
                self.ranged = true;
                return Ok(());
            }
            Word::Hydrogen => MarkushTerm::new(Base::Hydrogen),
            Word::Halogen(z) => MarkushTerm::new(Base::Halogen(z.to_vec())),
            Word::Oxo => MarkushTerm::new(Base::Oxo),
            Word::Fixed(smiles) => fixed(smiles, None, true),
            Word::Link(smiles, open, bare) => fixed(smiles, Some(open), bare),
            Word::Chain(kind, ends) => chain(kind, ends),
            Word::Alkyl(smiles) => {
                let mut t = chain(Chain::Alkyl, 1);
                if let Base::Chain { shape, .. } = &mut t.base {
                    *shape = Some(Shape::new(smiles));
                }
                t
            }
            Word::Ring(kind, ends) => MarkushTerm::new(ring(kind, ends)),
            Word::Cycle(kind, smiles) => {
                let mut t = MarkushTerm::new(ring(kind, 1));
                if let Base::Ring { shape, .. } = &mut t.base {
                    *shape = Some(Shape::new(smiles));
                }
                t
            }
        };
        self.push(new, text)
    }

    /// 次の語 `new` に、これまでの基を付ける。
    fn push(&mut self, mut new: MarkushTerm, text: &str) -> Result<(), String> {
        let named = match &new.base {
            Base::Chain { shape, .. } | Base::Ring { shape, .. } => shape.is_some(),
            _ => true,
        };
        let mut ranged = false;
        if !named {
            if let Some(r) = self.carbons.take() {
                ranged = true;
                new.set_carbons(r);
            }
        }
        if let Base::Ring { atoms, shape, .. } = &mut new.base {
            if let (Some(r), None) = (self.atoms, &shape) {
                *atoms = r;
                self.atoms = None;
            }
        }
        let mut left = std::mem::take(&mut self.current);
        if !left.is_empty() {
            let halogen = left.iter().all(|t| matches!(t.base, Base::Halogen(_)));
            let link = matches!(new.base, Base::Fixed { open: Some(_), .. });
            if !(link || new.is_carbon())
                || (left.iter()).any(|t| t.is_hydrogen() || t.ends() > 1 || !t.complete())
            {
                return Err(format!("the words of {text:?} do not combine"));
            }
            let alkyl = matches!(new.base, Base::Chain { .. }) && !named && !ranged;
            // `C7-12 arylalkyl` の炭素数は全体のもの
            if let (true, true, [only]) = (alkyl, self.ranged, &mut left[..]) {
                if let Base::Ring { carbons, .. } = &mut only.base {
                    new.total = Some(std::mem::replace(carbons, (0, MANY)));
                }
            }
            let default = if halogen && !named && !link {
                (1, MANY)
            } else {
                (1, 1)
            };
            if std::mem::take(&mut self.per) {
                if !halogen || !new.is_carbon() {
                    return Err(format!("'per' in {text:?}"));
                }
                new.full = true;
            }
            let count = self.times.take().unwrap_or(default);
            new.subs.push(Sub { terms: left, count });
        }
        self.ranged = ranged;
        self.finish(vec![new])
    }

    fn finish(&mut self, current: Vec<MarkushTerm>) -> Result<(), String> {
        self.current = current;
        self.times = self.next_times.take();
        Ok(())
    }
}

fn chain(kind: Chain, ends: usize) -> MarkushTerm {
    MarkushTerm::new(Base::Chain {
        kind,
        carbons: (1, MANY),
        shape: None,
        ends,
    })
}

impl MarkushTerm {
    /// 炭素の数を決める。数えられない基なら false。
    fn set_carbons(&mut self, r: Range) -> bool {
        match &mut self.base {
            Base::Chain { carbons, shape, .. } | Base::Ring { carbons, shape, .. }
                if shape.is_none() =>
            {
                *carbons = r;
                true
            }
            Base::Fixed { open: Some(_), .. } => {
                // `alkoxy having 1 to 6 carbon atoms`
                let mut terms = self.subs.iter_mut().flat_map(|s| &mut s.terms).peekable();
                terms.peek().is_some() && terms.all(|t| t.set_carbons(r))
            }
            _ => false,
        }
    }

    /// 左に語が要る基に、それが付いているか。
    fn complete(&self) -> bool {
        !matches!(self.base, Base::Fixed { bare: false, .. }) || !self.subs.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 表の語がすべて読め、どう並べてもパニックしない。
    /// 略号の表と、示性式としての読み方が食い違わない。
    #[test]
    fn formulas_agree_with_abbreviations() {
        let mut both = 0;
        for (names, smiles) in ABBREVIATIONS.iter().filter(|a| !a.1.is_empty()) {
            for name in names.split(' ') {
                if let Some(s) = formula::smiles(name) {
                    let graph = |s: &str| parse_cxsmiles(s).unwrap().to_graph().unwrap();
                    let (a, b) = (graph(&s), graph(smiles));
                    let options = MarkushOptions::default();
                    let other = MarkushTarget::new(graph(&s.replacen('*', "[SiH3]", 1)));
                    let own = parse_cxsmiles(&smiles.replacen('*', "[SiH3]", 1)).unwrap();
                    assert_eq!(a.atoms.len(), b.atoms.len(), "{name}: {s}");
                    let own = own.markush(&options).unwrap();
                    assert!(own.is_match(&other).unwrap(), "{name}: {s}");
                    both += 1;
                }
            }
        }
        assert!(both > 25, "{both}");
    }

    #[test]
    fn every_word_can_be_read() {
        let names: Vec<&str> = WORDS.iter().flat_map(|(n, _)| n.split('|')).collect();
        for (list, meaning) in WORDS {
            for name in list.split('|') {
                let whole = match meaning {
                    Word::Skip | Word::Times(..) | Word::Per | Word::Lower => continue,
                    Word::Link(_, _, false) => format!("methyl {name}"),
                    _ if ["alk", "アルク"].contains(&name) => continue,
                    _ => name.to_string(),
                };
                assert!(read(&whole).is_ok(), "{whole}");
            }
        }
        let mut seed = 1u64;
        let mut next = |n: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % n as u64) as usize
        };
        let phrases: Vec<&str> = PHRASES.iter().map(|p| p.0).collect();
        let marks = [
            ",", ";", "(", ")", " ", "-", "C1-6 ", "3個の", "5員", "0", "～", "or",
        ];
        for _ in 0..20_000 {
            let mut text = String::new();
            for _ in 0..=next(7) {
                let list = [&names[..], &phrases[..], &marks[..]][next(3)];
                text.push_str(list[next(list.len())]);
            }
            let _ = read(&text);
        }
    }
}
