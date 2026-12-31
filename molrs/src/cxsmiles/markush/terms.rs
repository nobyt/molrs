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
    /// 位置番号の付いた置換基 (`3,4-difluorophenyl`): 位置と、そこに付く基の候補
    placed: Vec<(usize, Vec<MarkushTerm>)>,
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
    /// 2 か所でつながる決まった基。`{}` のある原子は図の結合次数に合わせる。
    /// 長さに幅があれば (`-(CH2)1-3-O-`) 複数の形のどれか。`inner` は `N-alkyl` のアルキルと
    /// その名前
    Linker {
        smiles: Vec<String>,
        inner: Option<(String, Vec<MarkushTerm>)>,
    },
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
        /// 直鎖に限るなら true、分岐に限るなら false
        linear: Option<bool>,
        /// 結合点の数 (`alkylene` は 2)
        ends: usize,
    },
    Ring {
        kind: Ring,
        carbons: Range,
        atoms: Range,
        /// ヘテロ原子の数と、元素を限るならその原子番号
        hetero: Option<(Range, Option<Vec<u8>>)>,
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
    /// 原子の位置番号 (縮環の原子は 0)。番号の分からない形では空
    locants: Vec<usize>,
}

impl Shape {
    /// `*` で結合点を書いた SMILES か、`*` のない環。
    fn new(smiles: &str) -> Shape {
        Shape::build(smiles).expect("a built-in group").0
    }

    /// 形と、その原子の `smiles` での番号。
    fn build(smiles: &str) -> Option<(Shape, Vec<usize>)> {
        let read = parse_cxsmiles(smiles).and_then(|c| c.to_graph());
        let t = MarkushTarget::new(read.ok()?);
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
        let shape = Shape {
            atoms: order.iter().map(atom).collect(),
            bonds: (0..order.len()).map(earlier).collect(),
            rooted: anchor.is_some(),
            locants: Vec::new(),
        };
        Some((shape, order))
    }

    /// 位置番号の順に書かれた環 `smiles` (`WORDS` の環) の、`root` 番に結合点があるもの。
    fn numbered(smiles: &str, root: Option<usize>) -> Option<Shape> {
        let numbers = numbering(smiles)?;
        let Some(root) = root else {
            let (mut shape, order) = Shape::build(smiles)?;
            shape.locants = order.iter().map(|&x| numbers[x]).collect();
            return Some(shape);
        };
        let at = numbers.iter().position(|&n| n == root && n > 0)?;
        // `at` 番目の原子と環の番号の後に結合点を書く
        let mut text = String::new();
        let mut rest = smiles;
        let mut i = 0;
        while !rest.is_empty() {
            let atom = match rest.strip_prefix('[') {
                Some(r) => r.find(']')? + 2,
                None => 1,
            };
            let is_atom = rest.starts_with(|c: char| c == '[' || c.is_ascii_alphabetic());
            if !is_atom {
                text.push_str(&rest[..1]);
                rest = &rest[1..];
                continue;
            }
            let digits = rest[atom..].trim_start_matches(|c: char| c.is_ascii_digit());
            let end = rest.len() - digits.len();
            if i == at {
                let symbol = if &rest[..atom] == "[nH]" {
                    "n"
                } else {
                    &rest[..atom]
                };
                text.push_str(symbol);
                text.push_str(&rest[atom..end]);
                text.push_str("(*)");
            } else {
                text.push_str(&rest[..end]);
            }
            i += 1;
            rest = &rest[end..];
        }
        let (mut shape, order) = Shape::build(&text)?;
        shape.locants = order
            .iter()
            .map(|&x| numbers[x - usize::from(x > at)])
            .collect();
        Some(shape)
    }
}

/// 環の原子の位置番号 (SMILES の順)。単環と、1 番から書いた 2 環の縮合環だけが分かる。
fn numbering(smiles: &str) -> Option<Vec<usize>> {
    let n = Shape::build(smiles)?.1.len();
    match n {
        9 if smiles.ends_with("2ccccc12") => Some(vec![1, 2, 3, 0, 4, 5, 6, 7, 0]),
        10 if smiles.ends_with("2ccccc12") => Some(vec![1, 2, 3, 4, 0, 5, 6, 7, 8, 0]),
        _ if smiles.contains('2') => None,
        n => Some((1..=n).collect()),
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
            Base::Hydrogen | Base::Bond | Base::Linker { .. } => Ok(false),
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
        for t in term.attached() {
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
        let Base::Chain {
            carbons,
            shape,
            linear,
            ..
        } = &term.base
        else {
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
        // 直鎖は、枝がなく端でつながるもの
        let straight = || {
            let inner = |x: &usize| {
                let bonds = self.target.bonds[*x].iter();
                bonds.filter(|b| own.contains(&b.0)).count()
            };
            own.iter().all(|x| inner(x) <= 2)
                && at.iter().all(|x| inner(x) <= 1)
                && (own.len() == 1 || at.len() < 2 || at[0] != at[1])
        };
        if linear.is_some_and(|l| l != straight()) {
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
        self.arrange(term, shape.as_ref(), own, at[0], rest)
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
            hetero: counted,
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
        let counts = counted.as_ref().is_none_or(|(n, only)| {
            let listed = |z: u8| z == 6 || only.as_ref().is_none_or(|o| o.contains(&z));
            within(own.len() - carbon, *n) && own.iter().all(|x| listed(atom(x).atomic_num))
        });
        if !kind_fits
            || !counts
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
        self.arrange(term, shape.as_ref(), &own, at[0], &rest)
    }

    /// `shape` の形の `own` に、位置の決まった置換基とそれ以外の置換基が付いているか。
    fn arrange(
        &self,
        term: &MarkushTerm,
        shape: Option<&Shape>,
        own: &[usize],
        at: usize,
        rest: &[Rest],
    ) -> Result<bool, ChemError> {
        let (false, Some(shape)) = (term.placed.is_empty(), shape) else {
            return self.substituents(term, rest);
        };
        for &x in own.iter().filter(|&&x| !shape.rooted || x == at) {
            let allowed = |y: usize| own.contains(&y);
            let mut fits = |map: &[usize]| {
                let locant = |x: usize| map.iter().position(|&y| y == x).map(|i| shape.locants[i]);
                self.placed(term, &term.placed, &locant, &mut rest.to_vec())
            };
            if self.embed(shape, &mut vec![x], &allowed, &mut fits)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// `placed` の置換基が決まった位置にあり、残りの `rest` も許された置換基か。
    fn placed(
        &self,
        term: &MarkushTerm,
        placed: &[(usize, Vec<MarkushTerm>)],
        locant: &dyn Fn(usize) -> Option<usize>,
        rest: &mut Vec<Rest>,
    ) -> Result<bool, ChemError> {
        self.step()?;
        let Some(((at, terms), placed)) = placed.split_first() else {
            return self.substituents(term, rest);
        };
        for i in 0..rest.len() {
            let (x, y, _) = rest[i];
            if locant(x) != Some(*at) {
                continue;
            }
            for t in terms {
                if self.matches(t, &[x], &[y])? {
                    let own = rest.remove(i);
                    let found = self.placed(term, placed, locant, rest);
                    rest.insert(i, own);
                    if found? {
                        return Ok(true);
                    }
                    break;
                }
            }
        }
        Ok(false)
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
            placed: Vec::new(),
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
            Base::Bond | Base::Linker { .. } => 2,
            _ => 1,
        }
    }

    /// 2 か所でつながる決まった基なら、次数 `orders` の結合点を付けた SMILES と内側の基。
    #[allow(clippy::type_complexity)]
    pub(super) fn linker(
        &self,
        orders: &[u8],
    ) -> Option<(Vec<String>, Option<&(String, Vec<MarkushTerm>)>)> {
        let Base::Linker { smiles, inner } = &self.base else {
            return None;
        };
        let star = |order: &u8| match order {
            4 => "(=*)",
            6 => "(#*)",
            _ => "(*)",
        };
        let stars: String = orders.iter().map(star).collect();
        let smiles = smiles.iter().map(|s| s.replace("{}", &stars));
        Some((smiles.collect(), inner.as_ref()))
    }

    fn takes_oxo(&self) -> bool {
        self.attached().any(|t| t.is_oxo())
    }

    /// 置換基として挙げられた基のすべて。
    fn attached(&self) -> impl Iterator<Item = &MarkushTerm> {
        let subs = self.subs.iter().map(|s| &s.terms);
        subs.chain(self.placed.iter().map(|p| &p.1)).flatten()
    }

    fn is_carbon(&self) -> bool {
        matches!(self.base, Base::Chain { .. } | Base::Ring { .. })
    }

    /// 置換されうるところ (鎖と環、置換基のない `amino` など) のすべてに `f` を適用する。
    /// 適用した数を返す。
    fn each_place(&mut self, f: &dyn Fn(&mut MarkushTerm)) -> usize {
        let bare = matches!(self.base, Base::Fixed { open: Some(_), .. }) && self.subs.is_empty();
        let mut n = 0;
        let placed = self.placed.iter_mut().map(|p| &mut p.1);
        for terms in self.subs.iter_mut().map(|s| &mut s.terms).chain(placed) {
            // 候補のうち実際に付くのはどれか 1 つ
            n += terms.iter_mut().map(|t| t.each_place(f)).max().unwrap_or(0);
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
    /// 直鎖か (false なら分岐)
    Linear(bool),
}

const HALOGENS: &[u8] = &[9, 17, 35, 53];

/// (`|` で区切った書き方, 意味)
const WORDS: &[(&str, Word)] = &[
    ("straight chain|straight-chain|straight|linear chain|linear|unbranched|直鎖状|直鎖", Word::Linear(true)),
    ("branched chain|branched-chain|branched|分岐鎖状|分岐鎖|分岐状|分岐|分枝鎖|分枝", Word::Linear(false)),
    ("rings|ring|groups|group|radicals|radical|atoms|atom|moiety|residue|基|原子|の|a|an|the", Word::Skip),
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
    ("isopentyl|i-pentyl|isoamyl|イソペンチル", Word::Alkyl("*CCC(C)C")),
    ("neopentyl|ネオペンチル", Word::Alkyl("*CC(C)(C)C")),
    ("tert-pentyl|t-pentyl|tert-amyl|tert-ペンチル", Word::Alkyl("*C(C)(C)CC")),
    ("heptyl|n-heptyl|ヘプチル|n-ヘプチル", Word::Alkyl("*CCCCCCC")),
    ("octyl|n-octyl|オクチル|n-オクチル", Word::Alkyl("*CCCCCCCC")),
    ("nonyl|n-nonyl|ノニル", Word::Alkyl("*CCCCCCCCC")),
    ("decyl|n-decyl|デシル", Word::Alkyl("*CCCCCCCCCC")),
    ("dodecyl|n-dodecyl|ドデシル", Word::Alkyl("*CCCCCCCCCCCC")),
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
    ("naphthyl|naphthalenyl|ナフチル|ナフタレニル", Word::Cycle(Ring::Aryl, "c1cccc2ccccc12")),
    ("anthryl|anthracenyl|アントリル", Word::Cycle(Ring::Aryl, "c1ccc2cc3ccccc3cc2c1")),
    ("benzyl|ベンジル", Word::Same("phenyl methyl")),
    ("phenethyl|フェネチル", Word::Fixed("*CCc1ccccc1")),
    ("tolyl|トリル", Word::Same("methyl phenyl")),
    ("biphenyl|biphenylyl|ビフェニル|ビフェニリル", Word::Same("phenyl phenyl")),
    ("acetamido|アセトアミド", Word::Same("methyl carbonyl amino")),
    ("benzamido|ベンズアミド", Word::Same("phenyl carbonyl amino")),
    ("sulfonamido|スルホンアミド", Word::Same("sulfonyl amino")),
    ("ureido|ウレイド", Word::Link("*NC(=O)N", 3, true)),
    ("trimethylsilyl|トリメチルシリル", Word::Fixed("*[Si](C)(C)C")),
    ("mesyl|メシル", Word::Same("methyl sulfonyl")),
    ("tosyl|トシル", Word::Fixed("*S(=O)(=O)c1ccc(C)cc1")),
    ("benzoyl|ベンゾイル", Word::Same("phenyl carbonyl")),
    ("phenoxy|フェノキシ", Word::Same("phenyl oxy")),
    ("pyridyl|pyridinyl|ピリジル|ピリジニル", Word::Cycle(Ring::Heteroaryl, "n1ccccc1")),
    ("pyrimidinyl|pyrimidyl|ピリミジニル|ピリミジル", Word::Cycle(Ring::Heteroaryl, "n1cnccc1")),
    ("pyrazinyl|ピラジニル", Word::Cycle(Ring::Heteroaryl, "n1ccncc1")),
    ("pyridazinyl|ピリダジニル", Word::Cycle(Ring::Heteroaryl, "n1ncccc1")),
    ("furyl|furanyl|フリル|フラニル", Word::Cycle(Ring::Heteroaryl, "o1cccc1")),
    ("thienyl|チエニル", Word::Cycle(Ring::Heteroaryl, "s1cccc1")),
    ("indolyl|インドリル", Word::Cycle(Ring::Heteroaryl, "[nH]1ccc2ccccc12")),
    ("quinolinyl|quinolyl|キノリニル|キノリル", Word::Cycle(Ring::Heteroaryl, "n1cccc2ccccc12")),
    ("isoquinolinyl|isoquinolyl|イソキノリニル|イソキノリル", Word::Cycle(Ring::Heteroaryl, "c1nccc2ccccc12")),
    ("pyrrolyl|ピロリル", Word::Cycle(Ring::Heteroaryl, "[nH]1cccc1")),
    ("imidazolyl|イミダゾリル", Word::Cycle(Ring::Heteroaryl, "[nH]1cncc1")),
    ("pyrazolyl|ピラゾリル", Word::Cycle(Ring::Heteroaryl, "[nH]1nccc1")),
    ("thiazolyl|チアゾリル", Word::Cycle(Ring::Heteroaryl, "s1cncc1")),
    ("oxazolyl|オキサゾリル", Word::Cycle(Ring::Heteroaryl, "o1cncc1")),
    ("piperidinyl|piperidyl|ピペリジニル|ピペリジル", Word::Cycle(Ring::Heterocycloalkyl, "N1CCCCC1")),
    ("pyrrolidinyl|ピロリジニル", Word::Cycle(Ring::Heterocycloalkyl, "N1CCCC1")),
    ("piperazinyl|ピペラジニル", Word::Cycle(Ring::Heterocycloalkyl, "N1CCNCC1")),
    ("morpholinyl|モルホリニル", Word::Cycle(Ring::Heterocycloalkyl, "O1CCNCC1")),
    ("isoxazolyl|イソオキサゾリル|イソキサゾリル", Word::Cycle(Ring::Heteroaryl, "o1nccc1")),
    ("isothiazolyl|イソチアゾリル", Word::Cycle(Ring::Heteroaryl, "s1nccc1")),
    ("benzofuranyl|benzofuryl|ベンゾフラニル", Word::Cycle(Ring::Heteroaryl, "o1ccc2ccccc12")),
    ("benzothiophenyl|benzothienyl|ベンゾチエニル", Word::Cycle(Ring::Heteroaryl, "s1ccc2ccccc12")),
    ("benzimidazolyl|ベンゾイミダゾリル|ベンズイミダゾリル", Word::Cycle(Ring::Heteroaryl, "[nH]1cnc2ccccc12")),
    ("benzoxazolyl|ベンゾオキサゾリル", Word::Cycle(Ring::Heteroaryl, "o1cnc2ccccc12")),
    ("benzothiazolyl|ベンゾチアゾリル", Word::Cycle(Ring::Heteroaryl, "s1cnc2ccccc12")),
    ("indazolyl|インダゾリル", Word::Cycle(Ring::Heteroaryl, "[nH]1ncc2ccccc12")),
    ("azetidinyl|アゼチジニル", Word::Cycle(Ring::Heterocycloalkyl, "N1CCC1")),
    ("oxetanyl|オキセタニル", Word::Cycle(Ring::Heterocycloalkyl, "O1CCC1")),
    ("tetrahydrofuranyl|tetrahydrofuryl|テトラヒドロフラニル", Word::Cycle(Ring::Heterocycloalkyl, "O1CCCC1")),
    ("tetrahydropyranyl|テトラヒドロピラニル", Word::Cycle(Ring::Heterocycloalkyl, "O1CCCCC1")),
    ("morpholino|モルホリノ", Word::Cycle(Ring::Heterocycloalkyl, "*N1CCOCC1")),
    ("piperidino|ピペリジノ", Word::Cycle(Ring::Heterocycloalkyl, "*N1CCCCC1")),
    ("indenyl|インデニル", Word::Cycle(Ring::Carbocycle, "C1C=Cc2ccccc12")),
    ("fluorenyl|フルオレニル", Word::Cycle(Ring::Carbocycle, "C1c2ccccc2-c2ccccc12")),
    ("phenanthrenyl|phenanthryl|フェナントレニル|フェナントリル", Word::Cycle(Ring::Aryl, "c1ccc2c(c1)ccc1ccccc12")),
    ("azulenyl|アズレニル", Word::Cycle(Ring::Aryl, "c1cc2cccccc2c1")),
    ("vinyl|ethenyl|ビニル", Word::Fixed("*C=C")),
    ("allyl|アリル", Word::Fixed("*CC=C")),
    ("ethynyl|エチニル", Word::Fixed("*C#C")),
    ("propargyl|プロパルギル", Word::Fixed("*CC#C")),
    ("sulfo|sulfonic acid|sulfonic|スルホ|スルホン酸", Word::Fixed("*S(=O)(=O)O")),
    ("mono|モノ", Word::Times(1, 1)),
    ("%", Word::Times(1, 2)),
    ("di|bis|ジ|ビス", Word::Times(2, 2)),
    ("tri|tris|トリ|トリス", Word::Times(3, 3)),
    ("tetra|テトラ", Word::Times(4, 4)),
    ("penta|ペンタ", Word::Times(5, 5)),
    ("per|パー|ペル", Word::Per),
    ("lower|低級", Word::Lower),
];

/// 先にそろえておく言い回し。`?<` は「右の基で置換されていてもよい」、`!<` は「右の基で
/// 置換された」、`?>` と `!>` は置換基が左に書かれたもの、`?` と `!` は置換基を問わないもの。
const PHRASES: &[(&str, &str)] = &[
    ("n,n-", ""),
    ("independently ", ""),
    ("up to one ", "0-1個 "),
    ("up to two ", "0-2個 "),
    ("up to three ", "0-3個 "),
    ("up to four ", "0-4個 "),
    ("up to five ", "0-5個 "),
    ("up to 1 ", "0-1個 "),
    ("up to 2 ", "0-2個 "),
    ("up to 3 ", "0-3個 "),
    ("up to 4 ", "0-4個 "),
    ("up to 5 ", "0-5個 "),
    ("up to 6 ", "0-6個 "),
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
    ("直鎖状または分岐鎖状", ""),
    ("直鎖状又は分岐鎖状", ""),
    ("直鎖状もしくは分岐鎖状", ""),
    ("直鎖状若しくは分岐鎖状", ""),
    ("直鎖または分岐鎖", ""),
    ("直鎖又は分岐鎖", ""),
    ("直鎖もしくは分岐鎖", ""),
    ("直鎖若しくは分岐鎖", ""),
    ("直鎖状または分岐状", ""),
    ("直鎖状又は分岐状", ""),
    ("直鎖状もしくは分岐状", ""),
    ("直鎖状若しくは分岐状", ""),
    ("直鎖または分岐", ""),
    ("直鎖又は分岐", ""),
    ("直鎖もしくは分岐", ""),
    ("直鎖若しくは分岐", ""),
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
const MAX_DEPTH: i32 = 6;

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
        // `2- or 4-fluorophenyl` は位置番号の並びで、範囲ではない
        let locant = word.is_some_and(|w| !w.starts_with(['t', 'か'])) && {
            let before = chars[..i].iter().rev().find(|c| **c != ' ');
            let after: String = chars[i..]
                .iter()
                .skip_while(|c| !c.is_ascii_digit())
                .collect();
            let after = after.trim_start_matches(|c: char| c.is_ascii_digit() || c == ',');
            let named = after
                .strip_prefix('-')
                .is_some_and(|r| !r.starts_with("member"));
            before == Some(&'-') && named
        };
        if let (true, Some(w), false) = (after_number, word, locant) {
            chars.splice(i..i + w.chars().count(), ['-']);
        }
        i += 1;
    }
    s = chars.into_iter().collect();
    for (from, to) in PHRASES {
        s = s.replace(from, to);
    }
    s = common_heteroatoms(&s);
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
    join_locants(out.trim())
}

/// `heteroatoms selected from N, O and S` を 1 語 (`@nos@`) にする。
fn common_heteroatoms(s: &str) -> String {
    let Some(at) = s.find("heteroatom") else {
        return s.to_string();
    };
    let (before, rest) = s.split_at(at);
    let mut rest = rest["heteroatom".len()..].trim_start_matches(['s', ' ', '(']);
    let whole = rest;
    let mut found = [false; 3];
    loop {
        rest = rest.trim_start_matches([' ', ',']);
        rest = rest
            .strip_prefix("and ")
            .or(rest.strip_prefix("or "))
            .unwrap_or(rest);
        let names = [
            ("nitrogen", 0),
            ("oxygen", 1),
            ("sulfur", 2),
            ("sulphur", 2),
            ("n", 0),
            ("o", 1),
            ("s", 2),
        ];
        let next = names.iter().find_map(|(name, i)| {
            let r = rest.strip_prefix(name)?;
            let r = r
                .strip_prefix(" atoms")
                .or(r.strip_prefix(" atom"))
                .unwrap_or(r);
            (!r.starts_with(|c: char| c.is_alphanumeric() || c == '-')).then_some((*i, r))
        });
        match next {
            Some((i, r)) if !found[i] => {
                found[i] = true;
                rest = r;
            }
            _ => break,
        }
    }
    match found {
        // `@no@` は「N か O だけ」。ほかの元素の並びは読めない語として残す
        [n, o, s] if n || o || s => {
            let only: String = [(n, 'n'), (o, 'o'), (s, 's')]
                .iter()
                .filter(|x| x.0)
                .map(|x| x.1)
                .collect();
            format!("{before}@{only}@{}", rest.strip_prefix(')').unwrap_or(rest))
        }
        _ if whole.is_empty() || whole.starts_with([',', ';', ')']) => {
            format!("{before}heteroatoms{whole}")
        }
        _ => s.to_string(),
    }
}

/// `o-` `m-` `p-` を番号にする。大文字の `O-` は酸素。
fn positions(s: &str) -> String {
    let mut out = String::new();
    let mut before = ' ';
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        let starts = matches!(before, ' ' | ',' | ';' | '(' | '[');
        match c {
            'o' if starts && chars.peek() == Some(&'-') => out.push('2'),
            'm' if starts && chars.peek() == Some(&'-') => out.push('3'),
            'p' if starts && chars.peek() == Some(&'-') => out.push('4'),
            c => out.push(c),
        }
        before = c;
    }
    out
}

/// 位置番号の間の `,` を、項目の区切りと間違えないよう `&` にする (`3,4-difluoro`)。
fn join_locants(s: &str) -> String {
    let mut out = String::new();
    let mut rest = s;
    while !rest.is_empty() {
        let inside = |c: char| c.is_ascii_digit() || c == ',';
        let end = rest.find(|c| !inside(c)).unwrap_or(rest.len());
        let (run, after) = rest.split_at(end);
        let mut next = after.chars();
        let hyphen = next.next() == Some('-') && next.next().is_some_and(|c| !c.is_ascii_digit());
        // `C3-6,2-` は範囲の終わり、`hydroxy-2,3-` は番号の始まり
        let before = out.strip_suffix('-').unwrap_or(&out);
        let own = if before.len() < out.len() {
            !before.ends_with(|c: char| c.is_ascii_digit())
        } else {
            !out.ends_with(char::is_alphanumeric)
        };
        // 前の項目との区切りは残す
        let numbers = run.trim_start_matches(',');
        out.push_str(&run[..run.len() - numbers.len()]);
        if hyphen && (own || run.len() != numbers.len()) && !numbers.contains(",,") {
            out.push_str(&numbers.replace(',', "&"));
        } else {
            out.push_str(numbers);
        }
        let skip = after.chars().next().map_or(0, char::len_utf8);
        out.push_str(&after[..skip]);
        rest = &after[skip..];
    }
    out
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
    if text.contains(['?', '!', '<', '>', '%', '&']) {
        return Err(wrong(text, "unexpected symbol"));
    }
    let folded: String = text.chars().map(fold).collect();
    let private = |c: char| (FORMULA..FORMULA + MAX_FORMULAS as u32).contains(&(c as u32));
    if folded.contains(private) {
        return Err(wrong(text, "unexpected symbol"));
    }
    // 小文字にすると `s-butyl` (sec-ブチル) と区別できなくなる
    let folded = positions(&folded.replace("S-but", "-S-but"));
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
        // 括弧の中は、まとめて 1 つの基としても、ばらばらの語としても読んでみる
        if depth > MAX_DEPTH {
            return Err(wrong(text, "too deeply nested"));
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

/// `,` で区切った項目。`2-,4-pyridyl` は `2-pyridyl` と `4-pyridyl` の組にする。
fn items(s: &str) -> Vec<Vec<String>> {
    let mut out: Vec<Vec<String>> = Vec::new();
    let mut waiting: Vec<&str> = Vec::new();
    for part in split(s, ',') {
        let numbers = part.trim_start_matches(|c: char| c.is_ascii_digit() || c == '&');
        if numbers == "-" && part.len() > 1 {
            waiting.push(part);
            continue;
        }
        let mut group: Vec<String> = Vec::new();
        match locants(part) {
            Some((_, rest)) => group.extend(waiting.drain(..).map(|w| format!("{w}{rest}"))),
            None => out.extend(waiting.drain(..).map(|w| vec![w.to_string()])),
        }
        group.push(part.to_string());
        out.push(group);
    }
    out.extend(waiting.into_iter().map(|w| vec![w.to_string()]));
    out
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
        let items = items(s).into_iter().flatten();
        let read = items
            .map(|t| item(&t, formulas))
            .collect::<Result<Vec<_>, _>>();
        return Ok(read?.concat());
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
    let items = items(each.unwrap_or(head));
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
        let mut terms = Vec::new();
        let substituted = i == own || each.is_some();
        for text in &text {
            terms.extend(match text.trim_matches([' ', '-']) {
                s if substituted && alkylene(s).is_some() => compose(alkylene(s).unwrap_or(s))?,
                _ => item(text, formulas)?,
            });
        }
        if substituted {
            let sub = Sub {
                terms: by.clone(),
                count: (if optional { 0 } else { count.0.max(1) }, count.1),
            };
            // 置換された NH は `N-alkyl` と同じ
            if let ([t], true) = (&terms[..], sub.count.0 <= 1 && sub.count.1 >= 1) {
                if matches!(&t.base, Base::Linker { smiles, .. } if smiles[..] == ["*N*"]) {
                    let inner = Some((format!("n-({s})"), sub.terms));
                    if optional {
                        out.append(&mut terms);
                    }
                    out.push(linker_term("*N(*)*", inner));
                    continue;
                }
            }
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
    for article in ["each ", "a ", "an ", "the "] {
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
    if let Some(linker) = linker(s).or_else(|| directed(text.trim())) {
        return Ok(vec![linker]);
    }
    if let Some(r) = s.strip_prefix(['?', '!']) {
        if let Some(words) = alkylene(r.trim_matches([' ', '-'])) {
            return compose(&format!("{} {words}", &s[..1]));
        }
    }
    if s == "h" {
        return Ok(vec![MarkushTerm::new(Base::Hydrogen)]);
    }
    let known = |(names, _): &&(&str, &str)| names.split(' ').any(|n| n.eq_ignore_ascii_case(s));
    if let Some((_, smiles)) = ABBREVIATIONS.iter().find(known) {
        return Ok(vec![fixed(smiles, None, true)]);
    }
    // `s-butyl` は sec-ブチル、`-S-butyl` は硫黄を通してつながるブチル
    let secondary = s.starts_with("s-but") && !text.trim().starts_with('-');
    // `-alkyl-phenyl` は左の端でつながる
    let left = text.trim().starts_with('-') && !text.trim().ends_with('-');
    let words = outward(s).filter(|_| !secondary);
    match words.or_else(|| left.then(|| flipped(s))?) {
        Some(words) => compose(&words),
        None => compose(n_substituted(s)),
    }
}

/// `N-methylcarbamoyl` の `N-` を除く。環の N かもしれなければ残す。
fn n_substituted(s: &str) -> &str {
    let names = ["amino", "amine", "carbamoyl", "carboxamide", "sulfamoyl"];
    match s.strip_prefix("n-") {
        Some(r)
            if word(s).is_none() && names.iter().any(|n| r.ends_with(n)) && !mentions(r, None) =>
        {
            r
        }
        _ => s,
    }
}

const LINKS: &[(&str, &str)] = &[
    ("c(=o)", "carbonyl"),
    ("c(o)", "carbonyl"),
    ("s(=o)2", "sulfonyl"),
    ("s(o)2", "sulfonyl"),
    ("so2", "sulfonyl"),
    ("co", "carbonyl"),
    ("nh", "amino"),
    ("o", "oxy"),
    ("s", "thio"),
];

/// 置換された `methylene` と `ethylene` は、枝の付けられる直鎖の `alkylene` として読む。
fn alkylene(s: &str) -> Option<&'static str> {
    match s {
        "methylene" | "ch2" | "メチレン" => Some("c1 alkylene"),
        "ethylene" | "ch2ch2" | "ch2-ch2" | "(ch2)2" | "エチレン" => Some("c2 linear alkylene"),
        _ => None,
    }
}

/// `-O-CO-` や `-CONH-` のように、原子団を左から並べたつなぎ。左の端は、図で先に書かれた隣に
/// つながる (SMILES で書いたメンバーと同じ)。
fn directed(text: &str) -> Option<MarkushTerm> {
    const PIECES: &[(&str, &str)] = &[
        ("c(=o)", "C(=O)"),
        ("c(o)", "C(=O)"),
        ("c(ch3)2", "C(C)(C)"),
        ("ch(ch3)", "C(C)"),
        ("ch2", "C"),
        ("cf2", "C(F)(F)"),
        ("co", "C(=O)"),
        ("s(=o)2", "S(=O)(=O)"),
        ("s(o)2", "S(=O)(=O)"),
        ("so2", "S(=O)(=O)"),
        ("s(=o)", "S(=O)"),
        ("s(o)", "S(=O)"),
        ("so", "S(=O)"),
        ("n(ch3)", "N(C)"),
        ("nch3", "N(C)"),
        ("nh", "N"),
        ("o", "O"),
        ("s", "S"),
    ];
    let closed = text.len() > 1 && text.starts_with('-') && text.ends_with('-');
    let mut s = text.trim_matches('-');
    if s == "co2" {
        // 両端の `-` がなければカルボキシラートかもしれない
        return closed.then(|| linker_term("*C(=O)O*", None));
    }
    const MOST_SHAPES: usize = 2000;
    let mut shapes = vec![String::from("*")];
    let mut n = 0;
    while !s.is_empty() {
        let own = if let Some(r) = s.strip_prefix("(ch2)") {
            // `(CH2)2` や `(CH2)1-3`
            let ((low, high), rest) = number(r)?;
            if low > high || high > 20 {
                return None;
            }
            n += usize::from(low < high || high > 2);
            s = rest;
            (low..=high).map(|n| "C".repeat(n)).collect()
        } else if let Some((name, piece)) = PIECES.iter().find(|p| s.starts_with(p.0)) {
            s = &s[name.len()..];
            vec![piece.to_string()]
        } else {
            let (all, rest) = alkylene_piece(s)?;
            s = rest;
            all
        };
        s = s.strip_prefix('-').unwrap_or(s);
        n += 1;
        if shapes.len() * own.len() > MOST_SHAPES {
            return None;
        }
        let joined = |a: &String| own.iter().map(|b| format!("{a}{b}")).collect::<Vec<_>>();
        shapes = shapes.iter().flat_map(joined).collect();
    }
    // 何も残らない `(CH2)0-3` だけのものは、単結合にもなるので読まない
    if n < 2 || shapes.iter().any(|s| s == "*") {
        return None;
    }
    let smiles = shapes.into_iter().map(|s| s + "*").collect();
    Some(MarkushTerm::new(Base::Linker {
        smiles,
        inner: None,
    }))
}

fn linker_term(smiles: &str, inner: Option<(String, Vec<MarkushTerm>)>) -> MarkushTerm {
    let smiles = vec![smiles.to_string()];
    MarkushTerm::new(Base::Linker { smiles, inner })
}

/// 炭素 `n` 個のアルキル (0 個なら空) を、結合点の側から書いた SMILES のすべて。
fn alkyls(n: usize) -> Vec<String> {
    if n == 0 {
        return vec![String::new()];
    }
    let mut out = Vec::new();
    for a in 0..n {
        for b in 0..=a.min(n - 1 - a) {
            let c = n - 1 - a - b;
            if c > b {
                continue;
            }
            for (x, y, z) in alkyls(a).iter().flat_map(|x| {
                let rest = alkyls(b).into_iter();
                rest.flat_map(move |y| {
                    alkyls(c)
                        .into_iter()
                        .map(move |z| (x.clone(), y.clone(), z))
                })
            }) {
                let branch = |s: &str| match s {
                    "" => String::new(),
                    s => format!("({s})"),
                };
                out.push(format!("C{}{}{x}", branch(&z), branch(&y)));
            }
        }
    }
    out.sort();
    out.dedup();
    out
}

/// 炭素 `n` 個のアルキレンを左から書いた SMILES のすべて。
fn alkylenes(n: usize, linear: Option<bool>) -> Vec<String> {
    fn grow(left: usize, done: String, out: &mut Vec<String>) {
        if left == 0 {
            out.push(done);
            return;
        }
        for a in 0..left {
            for b in 0..=a.min(left - 1 - a) {
                for x in alkyls(a) {
                    for y in alkyls(b) {
                        let branch = |s: &str| match s {
                            "" => String::new(),
                            s => format!("({s})"),
                        };
                        let next = format!("{done}C{}{}", branch(&x), branch(&y));
                        grow(left - 1 - a - b, next, out);
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    grow(n, String::new(), &mut out);
    out.sort();
    out.dedup();
    out.retain(|s| linear.is_none_or(|l| l != s.contains('(')));
    out
}

/// `C1-4 alkylene` とその後。形をすべて書き出すので、炭素数の上限がないものは読まない。
fn alkylene_piece(s: &str) -> Option<(Vec<String>, &str)> {
    const MOST: usize = 6;
    let mut linear = None;
    let mut carbons = None;
    let mut s = s;
    loop {
        s = s.trim_start_matches([' ', '-']);
        if let Some((r, rest)) = s.strip_prefix('c').and_then(number) {
            if carbons.replace(r).is_some() {
                return None;
            }
            s = rest;
            continue;
        }
        let (word, n) = word(s)?;
        s = &s[n..];
        match word {
            Word::Linear(l) if linear.is_none() => linear = Some(l),
            Word::Chain(Chain::Alkyl, 2) => break,
            _ => return None,
        }
    }
    let (low, high) = carbons?;
    if low == 0 || low > high || high > MOST {
        return None;
    }
    let all: Vec<String> = (low..=high).flat_map(|n| alkylenes(n, linear)).collect();
    (!all.is_empty() && (s.is_empty() || s.starts_with('-'))).then_some((all, s))
}

/// 2 か所でつながり、向きのない基 (`X is O, S or N-alkyl`)。
fn linker(s: &str) -> Option<MarkushTerm> {
    const TABLE: &[(&str, &str)] = &[
        ("o|oxygen|oxygen atom|酸素|酸素原子", "*O*"),
        ("s|sulfur|sulfur atom|sulphur|硫黄|硫黄原子", "*S*"),
        ("se|selenium|selenium atom", "*[Se]*"),
        ("te|tellurium|tellurium atom", "*[Te]*"),
        ("nh|n-h", "*N*"),
        ("n|nitrogen|nitrogen atom|窒素|窒素原子", "N{}"),
        ("ch|c-h", "C{}"),
        ("cf|c-f", "C{}(F)"),
        ("ccl|c-cl", "C{}(Cl)"),
        ("cch3|c-ch3|c(ch3)", "C{}(C)"),
        ("ccn|c-cn|c(cn)", "C{}(C#N)"),
        ("ch2|methylene|メチレン", "*C*"),
        ("cf2|difluoromethylene", "*C(F)(F)*"),
        ("c(ch3)2", "*C(C)(C)*"),
        ("c=o|co|c(o)|c(=o)", "*C(=O)*"),
        ("c=s|cs|c(s)|c(=s)", "*C(=S)*"),
        ("so|s=o|s(o)|s(=o)", "*S(=O)*"),
        ("so2|s(o)2|s(=o)2", "*S(=O)(=O)*"),
        ("nch3|n(ch3)|n-ch3", "*N(C)*"),
        ("ch2ch2|ch2-ch2|(ch2)2|ethylene|エチレン", "*CC*"),
        ("ch=ch", "*C=C*"),
        ("n=n", "*N=N*"),
        ("o-co-o|oc(o)o|oc(=o)o", "*OC(=O)O*"),
        ("nh-co-nh|nhconh|nhc(o)nh", "*NC(=O)N*"),
    ];
    let new = |smiles: &str, inner| Some(linker_term(smiles, inner));
    if let Some((_, smiles)) = TABLE.iter().find(|t| t.0.split('|').any(|n| n == s)) {
        return new(smiles, None);
    }
    // `N-alkyl`。`n-propyl` のような名前と、`N-methylamino` のような 1 価の基は除く
    let r = s.strip_prefix("n-")?;
    if word(s).is_some() || !std::ptr::eq(n_substituted(s), s) {
        return None;
    }
    let terms = compose(r).ok()?;
    let carbon = |t: &MarkushTerm| t.ends() == 1 && (t.is_carbon() || r.ends_with("yl"));
    terms
        .iter()
        .all(carbon)
        .then(|| new("*N(*)*", Some((s.to_string(), terms))))?
}

/// 式で書いたつなぎ 1 つ。後ろは `-` か終わり。
fn link(s: &str) -> Option<(&'static str, &str)> {
    let mut all = LINKS.iter().chain(&[("ch2", "methyl")]);
    all.find_map(|(name, link)| {
        let rest = s.strip_prefix(name)?;
        (rest.is_empty() || rest.starts_with('-')).then_some((*link, rest))
    })
}

/// `alkyl-O-phenyl` のように `-` でつないだ基を、逆の順に並べ直す。つなぎが無ければ None。
fn flipped(s: &str) -> Option<String> {
    let mut parts: Vec<String> = Vec::new();
    for part in split(s, '-') {
        match parts.last_mut() {
            // `C1-4` の途中
            Some(last) if part.starts_with(|c: char| c.is_ascii_digit()) => {
                *last = format!("{last}-{part}");
            }
            _ => parts.push(part.to_string()),
        }
    }
    let whole = |p: &String| link(p).is_some() || compose(p).is_ok();
    if parts.len() < 2 || !parts.iter().all(whole) {
        return None;
    }
    parts.reverse();
    let word = |p: &String| link(p).map_or(format!("({p})"), |l| l.0.to_string());
    Some(parts.iter().map(word).collect::<Vec<_>>().join(" "))
}

/// `O-alkyl` や `NHCO(alkyl)`、`N(alkyl)2` のように結合点の側から書いた基を、右から左へ
/// 並べ直す (`alkyl carbonyl amino`)。
fn outward(s: &str) -> Option<String> {
    let mut links = Vec::new();
    let mut rest = s;
    let group = loop {
        // `N(X)2`
        if let Some(r) = rest.strip_prefix("n(") {
            let (group, "2") = split_closing(r)? else {
                return None;
            };
            links.push("amino");
            break format!("di({group})");
        }
        // `CO2-alkyl`
        if let Some(r) = rest.strip_prefix("co2-") {
            links.extend(["carbonyl", "oxy"]);
            break flipped(r).unwrap_or(format!("({r})"));
        }
        let (name, link) = LINKS.iter().find(|l| rest.starts_with(l.0))?;
        links.push(link);
        rest = &rest[name.len()..];
        if let Some(r) = rest.strip_prefix('-') {
            // `O-CO-alkyl` なら続きがある
            break outward(r)
                .or_else(|| flipped(r))
                .unwrap_or(format!("({r})"));
        } else if let Some(group) = enclosed(rest) {
            break format!("({group})");
        }
    };
    links.reverse();
    Some(format!("{group} {}", links.join(" ")))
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
    linear: Option<bool>,
    /// `current` に炭素数が書かれていたか
    ranged: bool,
    free: bool,
    substituted: bool,
    /// 直前に読んだ位置番号
    locants: Option<Vec<usize>>,
    /// `Same` の語を読んでいる間、その後に続く部分
    after: String,
    /// 位置の決まった、環か鎖を待っている置換基
    placed: Vec<(usize, Vec<MarkushTerm>)>,
}

fn compose(text: &str) -> Result<Vec<MarkushTerm>, String> {
    Ok(composed(text)?.current)
}

fn composed(text: &str) -> Result<Composer, String> {
    let mut c = Composer::default();
    c.words(text)?;
    if let Some(r) = c.carbons.take() {
        // `alkyl having 1 to 6 carbon atoms`, `lower alkyl (C1-6)`
        let set = |t: &mut MarkushTerm| t.set_carbons(r);
        if (c.ranged && !c.lower) || c.current.is_empty() || !c.current.iter_mut().all(set) {
            return Err(format!("carbon count without a group in {text:?}"));
        }
    }
    if c.linear.is_some()
        || c.atoms.is_some()
        || c.next_times.is_some()
        || c.per
        || c.times.is_some()
    {
        return Err(format!("a prefix without a group in {text:?}"));
    }
    if c.locants.is_some() || !c.placed.is_empty() {
        return Err(format!("a position without a ring or chain in {text:?}"));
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
    Ok(c)
}

impl Composer {
    fn words(&mut self, text: &str) -> Result<(), String> {
        let mut s = text;
        loop {
            // `phenyl-C(O)-` のように、式で書いたつなぎ
            if let (false, Some((link, rest))) =
                (self.current.is_empty(), s.strip_prefix('-').and_then(link))
            {
                self.words(link)?;
                s = rest;
                continue;
            }
            s = s.trim_start_matches([' ', '-', ')', ']']);
            if s.is_empty() {
                return Ok(());
            }
            if let Some(r) = s.strip_prefix(['(', '[']) {
                // `bis(methylsulfonyl)amino`: 括弧の中がそれだけで基なら、まとめて 1 つ
                // (`C7-12 (aryl)alkyl` の炭素数は、括弧の外の基にも掛かる)
                let alone =
                    self.current.is_empty() && self.carbons.is_none() && self.atoms.is_none();
                let group = split_closing(r).filter(|_| s.starts_with('(') && alone);
                let read = group.and_then(|(inner, rest)| Some((composed(inner).ok()?, rest)));
                s = r;
                if let Some((inner, rest)) = read {
                    self.ranged = inner.ranged;
                    self.finish(inner.current)?;
                    s = rest;
                }
                continue;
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
                // `containing 1-3 heteroatoms`
                let counted = match rest.strip_prefix('@').and_then(|r| r.split_once('@')) {
                    Some((only, rest)) => {
                        let z = |c| [('n', 7), ('o', 8), ('s', 16)].iter().find(|x| x.0 == c);
                        let only = only.chars().filter_map(z).map(|x| x.1).collect();
                        Some((Some(only), false, rest))
                    }
                    None => rest
                        .strip_prefix("heteroatoms")
                        .map(|rest| (None, false, rest))
                        .or_else(|| Some((Some(vec![7]), true, rest.strip_prefix("nitrogen")?))),
                };
                if let Some((only, bare, rest)) = counted {
                    let set = |t: &mut MarkushTerm| match &mut t.base {
                        Base::Ring {
                            kind,
                            atoms,
                            hetero,
                            shape: None,
                            ..
                        } if hetero.is_none() => {
                            *hetero = Some((r, only.clone()));
                            // 窒素の数だけでは、O や S もあってよいか分からない。6 員の芳香環なら
                            // O や S はまず入らないので、窒素だけと読む
                            !bare || (*kind == Ring::Heteroaryl && *atoms == (6, 6))
                        }
                        _ => false,
                    };
                    if self.current.is_empty() || !self.current.iter_mut().all(set) {
                        return Err(format!("the heteroatom count in {text:?} is unclear"));
                    }
                    s = rest;
                    continue;
                }
                // `3,4-difluorophenyl`
                if let Some((locants, rest)) = locants(s) {
                    if self.locants.is_none() && !self.current.is_empty() {
                        return Err(format!("a substituent without a position in {text:?}"));
                    }
                    self.place(text)?;
                    self.locants = Some(locants);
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
            if let Some((smiles, kind, at, rest)) = numbered_ring(s) {
                let shape = Shape::numbered(smiles, Some(at));
                let shape = shape.ok_or_else(|| format!("position {at} in {text:?}"))?;
                self.cycle(kind, shape, text)?;
                s = rest;
                continue;
            }
            let Some((word, n)) = word(s) else {
                return Err(format!("unknown word {s:?}"));
            };
            s = &s[n..];
            if let (Word::Cycle(kind, smiles), true, Some([at])) =
                (word, self.current.is_empty(), self.locants.as_deref())
            {
                // `2-pyridylmethyl` の番号は結合点、`4-morpholinophenyl` の番号は後の環の位置
                let hetero = smiles.contains(['n', 'N', 'o', 'O', 's']) || smiles.contains('2');
                if hetero && !smiles.starts_with('*') && !mentions(s, None) {
                    let shape = Shape::numbered(smiles, Some(*at));
                    let shape = shape.ok_or_else(|| format!("position {at} in {text:?}"))?;
                    self.locants = None;
                    self.cycle(kind, shape, text)?;
                    continue;
                }
            }
            match word {
                Word::Same("phenyl phenyl" | "methyl phenyl")
                    if !self.current.is_empty() || !self.placed.is_empty() =>
                {
                    return Err(format!("the positions in {text:?} are unclear"));
                }
                Word::Same("phenyl phenyl") if self.locants.is_some() => {
                    return Err(format!("the positions in {text:?} are unclear"));
                }
                Word::Same(_) => {
                    let after = self.after.clone();
                    self.after = format!("{s} {after}");
                    self.add(word, text)?;
                    self.after = after;
                }
                Word::Alkyl(smiles) => self.alkyl(smiles, &format!("{s} {}", self.after), text)?,
                _ => self.add(word, text)?,
            }
        }
    }

    /// 読み終えた置換基を、書かれた位置に置く。
    fn place(&mut self, text: &str) -> Result<(), String> {
        let Some(locants) = self.locants.take() else {
            if self.current.is_empty() || self.placed.is_empty() {
                return Ok(());
            }
            return Err(format!("a substituent without a position in {text:?}"));
        };
        let n = self.times.take().unwrap_or((1, 1));
        if self.current.is_empty() || n != (locants.len(), locants.len()) {
            return Err(format!(
                "the positions in {text:?} do not fit the substituents"
            ));
        }
        let terms = std::mem::take(&mut self.current);
        if terms
            .iter()
            .any(|t| t.ends() > 1 || t.is_hydrogen() || !t.complete())
        {
            return Err(format!("the words of {text:?} do not combine"));
        }
        self.placed
            .extend(locants.into_iter().map(|l| (l, terms.clone())));
        Ok(())
    }

    /// 決まった形のアルキルを加える。位置の決まった置換基があれば付ける。
    fn alkyl(&mut self, smiles: &str, after: &str, text: &str) -> Result<(), String> {
        let mut shape = Shape::new(smiles);
        let mut placed = Vec::new();
        let positions = shape.atoms.len();
        let waiting = match &self.locants {
            Some(_) => !self.current.is_empty(),
            None => !self.placed.is_empty(),
        };
        if waiting {
            let own = self.placed.iter().map(|p| p.0);
            let all: Vec<usize> = own.chain(self.locants.iter().flatten().copied()).collect();
            let inside = all.iter().all(|l| (1..=positions).contains(l));
            let fits = !smiles.contains('(') && inside;
            if mentions(after, all.iter().copied().max()) {
                // `4-hydroxymethylphenyl` は環の番号。`3-chloropropylphenyl` はどちらとも読める
                if fits && positions > 1 {
                    return Err(format!("the positions in {text:?} are unclear"));
                }
            } else if fits {
                self.place(text)?;
                placed = std::mem::take(&mut self.placed);
                shape.locants = (1..=positions).collect();
            } else {
                return Err(format!("the positions in {text:?} do not fit the chain"));
            }
        }
        let mut new = chain(Chain::Alkyl, 1);
        if let Base::Chain { shape: own, .. } = &mut new.base {
            *own = Some(shape);
        }
        new.placed = placed;
        self.push(new, text)
    }

    /// 決まった形の環を加える。
    fn cycle(&mut self, kind: Ring, shape: Shape, text: &str) -> Result<(), String> {
        let placed = if self.locants.is_none() || !self.current.is_empty() {
            self.place(text)?;
            std::mem::take(&mut self.placed)
        } else {
            // `4-cyclopropylphenyl`: この環が置換基
            Vec::new()
        };
        let root = shape.locants.first().filter(|_| shape.rooted);
        // 結合点のある炭素には、飽和環ならもう 1 つ付く
        let taken = |l: &usize| {
            let saturated = matches!(kind, Ring::Cycloalkyl | Ring::Heterocycloalkyl);
            !shape.locants.contains(l) || (root == Some(l) && !saturated)
        };
        if let Some((l, _)) = placed.iter().find(|p| p.0 == 0 || taken(&p.0)) {
            return Err(format!("position {l} in {text:?}"));
        }
        let mut new = MarkushTerm::new(Base::Ring {
            kind,
            carbons: (0, MANY),
            atoms: (3, MANY),
            hetero: None,
            shape: Some(shape),
            ends: 1,
        });
        new.placed = placed;
        self.push(new, text)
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
            hetero: None,
            shape: None,
            ends,
        };
        let new = match word {
            Word::Skip => return Ok(()),
            Word::Same(words) => {
                // `dimethoxy` の `di` は、メチルでなくメトキシの数
                let times = self.next_times.take();
                for w in words.split(' ') {
                    self.words(w)?;
                }
                self.times = times;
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
                let times = self.next_times.take();
                self.add(Word::Ring(Ring::Aryl, 1), text)?;
                self.add(Word::Chain(Chain::Alkyl, 1), text)?;
                self.current.iter_mut().for_each(|t| t.total = total);
                self.times = times;
                self.ranged = true;
                return Ok(());
            }
            Word::Hydrogen => MarkushTerm::new(Base::Hydrogen),
            Word::Halogen(z) => MarkushTerm::new(Base::Halogen(z.to_vec())),
            Word::Linear(linear) => {
                if self.linear.replace(linear).is_some() {
                    return Err(format!("linear or branched in {text:?}"));
                }
                return Ok(());
            }
            Word::Oxo => MarkushTerm::new(Base::Oxo),
            Word::Fixed(smiles) => fixed(smiles, None, true),
            Word::Link(smiles, open, bare) => fixed(smiles, Some(open), bare),
            Word::Chain(kind, ends) => chain(kind, ends),
            Word::Alkyl(smiles) => return self.alkyl(smiles, "", text),
            Word::Ring(kind, ends) => MarkushTerm::new(ring(kind, ends)),
            Word::Cycle(kind, smiles) => {
                let shape = if smiles == "c1ccccc1" {
                    // 番号は結合点から数える
                    Shape::numbered(smiles, Some(1))
                } else if kind == Ring::Cycloalkyl && numbering(smiles).is_some() {
                    Shape::numbered(smiles, Some(1))
                } else if smiles.starts_with('*') {
                    None
                } else {
                    Shape::numbered(smiles, None)
                };
                return self.cycle(kind, shape.unwrap_or_else(|| Shape::new(smiles)), text);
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
        if let Base::Chain {
            linear,
            shape: None,
            ..
        } = &mut new.base
        {
            *linear = self.linear.take();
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

/// `3,4-` のような位置番号と、その後。`,` は [`join_locants`] で `&` になっている。
fn locants(s: &str) -> Option<(Vec<usize>, &str)> {
    let end = s.find(|c: char| !c.is_ascii_digit() && c != '&')?;
    let rest = s[end..].strip_prefix('-')?;
    let own = rest.starts_with(|c: char| !c.is_ascii_digit());
    let list: Option<Vec<usize>> = s[..end].split('&').map(|n| n.parse().ok()).collect();
    own.then_some((list?, rest))
}

/// `pyridin-2-yl` のように、結合点の番号を挟んで書いた環: (SMILES, 種類, 番号, 残り)。
fn numbered_ring(s: &str) -> Option<(&'static str, Ring, usize, &str)> {
    // `1H-pyrazol-4-yl` の H の位置で、基は変わらない
    let digits = s.trim_start_matches(|c: char| c.is_ascii_digit());
    let s = match digits.strip_prefix("h-") {
        Some(r) if digits.len() < s.len() => r,
        _ => s,
    };
    let stems = [("thiophen", "thienyl"), ("benzothiophen", "benzothienyl")];
    let read = |stem: &str| {
        let rest = s.strip_prefix(stem)?.strip_prefix('-')?;
        let end = rest.find(|c: char| !c.is_ascii_digit())?;
        Some((rest[..end].parse().ok()?, rest[end..].strip_prefix("-yl")?))
    };
    for (names, word) in WORDS {
        let Word::Cycle(kind, smiles) = word else {
            continue;
        };
        for name in names.split('|') {
            let other = stems.iter().find(|x| x.1 == name).map(|x| x.0);
            for stem in name.strip_suffix("yl").into_iter().chain(other) {
                if let Some((at, rest)) = read(stem) {
                    return Some((smiles, *kind, at, rest));
                }
            }
        }
    }
    None
}

/// 残りの語に環か、`chain` 番の炭素のありうる鎖があるか。
fn mentions(mut s: &str, chain: Option<usize>) -> bool {
    while let Some(c) = s.chars().next() {
        if numbered_ring(s).is_some() {
            return true;
        }
        match word(s) {
            Some((Word::Cycle(..) | Word::Ring(..) | Word::Aralkyl, _)) => return true,
            Some((Word::Chain(..), _)) if chain.is_some() => return true,
            Some((Word::Alkyl(smiles), _))
                if chain.is_some_and(|n| smiles.matches('C').count() >= n) =>
            {
                return true;
            }
            Some((Word::Same(words), _)) if words.split(' ').any(|w| mentions(w, chain)) => {
                return true;
            }
            Some((_, n)) => s = &s[n..],
            None => s = &s[c.len_utf8()..],
        }
    }
    false
}

fn chain(kind: Chain, ends: usize) -> MarkushTerm {
    MarkushTerm::new(Base::Chain {
        kind,
        carbons: (1, MANY),
        shape: None,
        linear: None,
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
    fn abbreviations_are_not_linkers() {
        for (names, _) in ABBREVIATIONS {
            for name in names.split(' ') {
                let read = linker(&name.to_lowercase()).or_else(|| directed(&name.to_lowercase()));
                assert!(read.is_none(), "{name}");
            }
        }
    }

    #[test]
    fn every_word_can_be_read() {
        let names: Vec<&str> = WORDS.iter().flat_map(|(n, _)| n.split('|')).collect();
        for (list, meaning) in WORDS {
            for name in list.split('|') {
                let whole = match meaning {
                    Word::Skip | Word::Times(..) | Word::Per | Word::Lower => continue,
                    Word::Linear(_) => format!("{name} alkyl"),
                    Word::Link(_, _, false) | Word::Same("sulfonyl amino") => {
                        format!("methyl {name}")
                    }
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
