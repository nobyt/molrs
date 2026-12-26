//! パターンを照合用に翻訳したもの。
//!
//! 分子の原子の性質は、性質ごとに 1 ビットだけ立てた 128 ビット ([`Traits::bits`]) で表す。
//! 原子の式は「性質ごとに許す値の集合」の組 (箱) の和に直す。原子が箱に入るかは
//! `bits & !箱 == 0` だけで分かる。箱で表しきれない式 (再帰 SMARTS、立体、大きい数) は、
//! 箱を必要条件として使い、残りを式のまま評価する。

use std::sync::OnceLock;

use super::{bond_matches, AtomExpr, SmartsPattern};
use crate::graph::{ACCEPTS, DONATES};

/// 性質 1 つ分のビットの範囲。最後の値は「それ以上・そのほか」。
#[derive(Clone, Copy)]
struct Field {
    shift: u32,
    len: u32,
}

const fn after(f: Field, len: u32) -> Field {
    Field {
        shift: f.shift + f.len,
        len,
    }
}

/// 専用のビットを持つ元素
const ELEMENTS: [u8; 13] = [1, 6, 7, 8, 9, 5, 14, 15, 16, 17, 34, 35, 53];
const ELEMENT: Field = Field { shift: 0, len: 14 };
const AROMATIC: Field = after(ELEMENT, 2);
const CHARGE: Field = after(AROMATIC, 6); // -2..=2
const CONNECTIONS: Field = after(CHARGE, 8);
const TOTAL_H: Field = after(CONNECTIONS, 6);
const PLAIN_H: Field = after(TOTAL_H, 6);
const DEGREE: Field = after(PLAIN_H, 8);
const VALENCE: Field = after(DEGREE, 9);
const RING_BONDS: Field = after(VALENCE, 6);
const RING_COUNT: Field = after(RING_BONDS, 5);
const SMALLEST_RING: Field = after(RING_COUNT, 8); // なし, 3..=8
const HYBRIDIZATION: Field = after(SMALLEST_RING, 7);
const ISOTOPE: Field = after(HYBRIDIZATION, 2);
const UNSATURATED: Field = after(ISOTOPE, 2);
/// n 員環 (3..=8) に属するか
const RING_SIZES: [Field; 6] = {
    let mut f = [after(UNSATURATED, 2); 6];
    let mut i = 1;
    while i < 6 {
        f[i] = after(f[i - 1], 2);
        i += 1;
    }
    f
};
const FIELDS: [Field; 20] = [
    ELEMENT,
    AROMATIC,
    CHARGE,
    CONNECTIONS,
    TOTAL_H,
    PLAIN_H,
    DEGREE,
    VALENCE,
    RING_BONDS,
    RING_COUNT,
    SMALLEST_RING,
    HYBRIDIZATION,
    ISOTOPE,
    UNSATURATED,
    RING_SIZES[0],
    RING_SIZES[1],
    RING_SIZES[2],
    RING_SIZES[3],
    RING_SIZES[4],
    RING_SIZES[5],
];
const ALL: u128 = (1 << (RING_SIZES[5].shift + RING_SIZES[5].len)) - 1;

impl Field {
    const fn mask(self) -> u128 {
        ((1 << self.len) - 1) << self.shift
    }

    /// 値 `v` のビットと、ほかの値と区別できるか。
    fn bit(self, v: u32) -> (u128, bool) {
        let last = self.len - 1;
        (1 << (self.shift + v.min(last)), v < last)
    }
}

fn element(z: u8) -> u32 {
    let known = ELEMENTS.iter().position(|&e| e == z);
    known.unwrap_or(ELEMENTS.len()) as u32
}

fn charge(c: i8) -> u32 {
    u32::try_from(c as i32 + 2).unwrap_or(u32::MAX)
}

fn ring_size(n: u8) -> u32 {
    (n as u32).saturating_sub(2)
}

/// 分子の原子 1 つの性質。
pub(super) struct Traits<'a> {
    pub atomic_num: u8,
    pub aromatic: bool,
    pub charge: i8,
    pub connections: u8,
    pub total_h: u8,
    pub plain_h: u8,
    pub valence: u8,
    pub ring_bonds: u8,
    pub ring_count: u8,
    pub ring_sizes: &'a [u8],
    pub hybridization: u8,
    pub isotope: Option<u16>,
    pub unsaturated: bool,
}

impl Traits<'_> {
    pub fn bits(&self) -> u128 {
        let smallest = self.ring_sizes.iter().min().map_or(0, |&n| ring_size(n));
        let values = [
            (ELEMENT, element(self.atomic_num)),
            (AROMATIC, self.aromatic as u32),
            (CHARGE, charge(self.charge)),
            (CONNECTIONS, self.connections as u32),
            (TOTAL_H, self.total_h as u32),
            (PLAIN_H, self.plain_h as u32),
            (DEGREE, (self.connections - self.plain_h) as u32),
            (VALENCE, self.valence as u32),
            (RING_BONDS, self.ring_bonds as u32),
            (RING_COUNT, self.ring_count as u32),
            (SMALLEST_RING, smallest),
            (HYBRIDIZATION, self.hybridization as u32),
            (ISOTOPE, self.isotope.unwrap_or(0) as u32),
            (UNSATURATED, self.unsaturated as u32),
        ];
        let bits = values.iter().fold(0, |all, (f, v)| all | f.bit(*v).0);
        (3u8..).zip(RING_SIZES).fold(bits, |all, (n, f)| {
            all | f.bit(self.ring_sizes.contains(&n) as u32).0
        })
    }
}

/// 箱の和。
#[derive(Clone)]
struct Set {
    boxes: Vec<u128>,
    /// 式とちょうど同じか。そうでなければ必要条件
    exact: bool,
}

/// これより多くの箱に分かれる式は、全体を囲む 1 つの箱で済ませる
const MAX_BOXES: usize = 12;

impl Set {
    fn all(exact: bool) -> Set {
        Set {
            boxes: vec![ALL],
            exact,
        }
    }

    fn none() -> Set {
        Set {
            boxes: Vec::new(),
            exact: true,
        }
    }

    fn value(f: Field, v: u32) -> Set {
        let (bit, exact) = f.bit(v);
        Set {
            boxes: vec![ALL & !f.mask() | bit],
            exact,
        }
    }

    fn and(&self, other: &Set) -> Set {
        let pairs = self
            .boxes
            .iter()
            .flat_map(|a| other.boxes.iter().map(move |b| a & b));
        let possible = |b: &u128| FIELDS.iter().all(|f| b & f.mask() != 0);
        Set::union(pairs.filter(possible), self.exact && other.exact)
    }

    fn or(&self, other: &Set) -> Set {
        let both = self.boxes.iter().chain(&other.boxes).copied();
        Set::union(both, self.exact && other.exact)
    }

    fn union(boxes: impl Iterator<Item = u128>, exact: bool) -> Set {
        let mut out: Vec<u128> = Vec::new();
        for mut b in boxes {
            // 含まれるものと、1 つの性質だけが違うものはまとめる
            while let Some(i) = out.iter().position(|&o| {
                let differs = |f: &&Field| (o ^ b) & f.mask() != 0;
                o & b == b || o & b == o || FIELDS.iter().filter(differs).count() == 1
            }) {
                b |= out.swap_remove(i);
            }
            out.push(b);
        }
        if out.len() > MAX_BOXES {
            return Set {
                boxes: vec![out.iter().fold(0, |a, b| a | b)],
                exact: false,
            };
        }
        Set { boxes: out, exact }
    }

    fn not(&self) -> Set {
        if !self.exact {
            return Set::all(false);
        }
        self.boxes.iter().fold(Set::all(true), |all, b| {
            let outside = FIELDS.iter().filter(|f| b & f.mask() != f.mask());
            let outside = outside.map(|f| ALL & !(b & f.mask()));
            all.and(&Set::union(outside, true))
        })
    }

    /// 式を満たす原子の集合 (を含む箱)。
    fn of(e: &AtomExpr, recursives: &[SmartsPattern]) -> Set {
        let of = |e: &AtomExpr| Set::of(e, recursives);
        let ring = |n: u8, f: Field, v: u32| if n < 3 { Set::none() } else { Set::value(f, v) };
        match e {
            AtomExpr::Any => Set::all(true),
            AtomExpr::Aromatic => Set::value(AROMATIC, 1).exactly(),
            AtomExpr::Aliphatic => Set::value(AROMATIC, 0),
            AtomExpr::AtomicNum(z) => Set::value(ELEMENT, element(*z)),
            AtomExpr::ElemAliphatic(z) => {
                Set::value(ELEMENT, element(*z)).and(&of(&AtomExpr::Aliphatic))
            }
            AtomExpr::ElemAromatic(z) => {
                Set::value(ELEMENT, element(*z)).and(&of(&AtomExpr::Aromatic))
            }
            AtomExpr::TotalConn(n) => Set::value(CONNECTIONS, *n as u32),
            AtomExpr::TotalH(n) => Set::value(TOTAL_H, *n as u32),
            AtomExpr::PlainH(n) => Set::value(PLAIN_H, *n as u32),
            AtomExpr::Degree(n) => Set::value(DEGREE, *n as u32),
            AtomExpr::Valence(n) => Set::value(VALENCE, *n as u32),
            AtomExpr::RingBondCount(n) => Set::value(RING_BONDS, *n as u32),
            AtomExpr::RingCount(n) => Set::value(RING_COUNT, *n as u32),
            AtomExpr::InRing => Set::value(RING_COUNT, 0).not(),
            AtomExpr::SmallestRing(n) => ring(*n, SMALLEST_RING, ring_size(*n)),
            AtomExpr::InRingSize(n @ 3..=8) | AtomExpr::AnyRingSize(n @ 3..=8) => {
                Set::value(RING_SIZES[*n as usize - 3], 1).exactly()
            }
            AtomExpr::InRingSize(n) | AtomExpr::AnyRingSize(n) => {
                ring(*n, RING_COUNT, 0).not_exactly()
            }
            AtomExpr::Hybridization(n) => Set::value(HYBRIDIZATION, *n as u32),
            AtomExpr::Charge(c) => Set::value(CHARGE, charge(*c)),
            AtomExpr::Isotope(n) => Set::value(ISOTOPE, *n as u32),
            AtomExpr::Unsaturated => Set::value(UNSATURATED, 1).exactly(),
            AtomExpr::Chiral(_) | AtomExpr::ChiralOrUnspecified(_) => Set::all(false),
            AtomExpr::HeteroNeighbors(_) | AtomExpr::AliphaticHeteroNeighbors(_) => Set::all(false),
            AtomExpr::Recursive(id) => Set {
                exact: false,
                ..of(&recursives[*id].atoms[0])
            },
            AtomExpr::Not(x) => of(x).not(),
            AtomExpr::And(v) => v.iter().fold(Set::all(true), |all, x| all.and(&of(x))),
            AtomExpr::Or(v) => v.iter().fold(Set::none(), |any, x| any.or(&of(x))),
        }
    }

    /// 最後の値も 1 つの意味しか持たない性質 (はい / いいえ)。
    fn exactly(self) -> Set {
        Set {
            exact: true,
            ..self
        }
    }

    /// 9 員環以上に属するか: 環の中にあることだけが分かる。
    fn not_exactly(self) -> Set {
        if self.boxes.is_empty() {
            return self;
        }
        Set {
            exact: false,
            ..self.not()
        }
    }
}

/// 原子の式の翻訳。
#[derive(Debug, Clone)]
pub(crate) struct AtomTest {
    /// 最初の箱。どの原子も満たさない式では 0
    first: u128,
    rest: Vec<u128>,
    /// 箱で表せず、あとから評価する式。すべて満たす必要がある
    pub residual: Vec<AtomExpr>,
}

impl AtomTest {
    fn new(e: &AtomExpr, recursives: &[SmartsPattern]) -> AtomTest {
        let (mut set, mut residual) = (Set::all(true), Vec::new());
        let mut parts = vec![e];
        while let Some(e) = parts.pop() {
            if let AtomExpr::And(v) = e {
                parts.extend(v);
                continue;
            }
            let part = Set::of(e, recursives);
            if !part.exact {
                residual.push(e.clone());
            }
            set = set.and(&part.exactly());
        }
        if !set.exact {
            residual = vec![e.clone()]; // 箱が多すぎた
        }
        residual.sort_by_key(is_recursive); // 時間のかかるものを最後に
        let mut boxes = set.boxes.into_iter();
        AtomTest {
            first: boxes.next().unwrap_or(0),
            rest: boxes.collect(),
            residual,
        }
    }

    #[inline]
    pub fn admits(&self, bits: u128) -> bool {
        bits & !self.first == 0 || self.rest.iter().any(|b| bits & !b == 0)
    }

    /// 有機分子の原子のうち当てはまるものの、おおよその割合。
    fn frequency(&self) -> f32 {
        // ELEMENTS の順。最後はそのほか
        const SHARE: [f32; 14] = [
            0.45, 0.4, 0.05, 0.06, 0.01, 0.001, 0.001, 0.002, 0.01, 0.005, 0.0005, 0.002, 0.001,
            0.005,
        ];
        let boxes = std::iter::once(&self.first).chain(&self.rest);
        let share = |b: &u128| {
            let element: f32 = (0..14).filter(|i| b >> i & 1 == 1).map(|i| SHARE[i]).sum();
            let narrowed = |f: &&Field| b & f.mask() != f.mask();
            element * 0.5f32.powi(FIELDS[1..].iter().filter(narrowed).count() as i32)
        };
        let exact = if self.residual.is_empty() { 1.0 } else { 0.5 };
        boxes.map(share).sum::<f32>() * exact
    }
}

fn is_recursive(e: &AtomExpr) -> bool {
    match e {
        AtomExpr::Recursive(_) => true,
        AtomExpr::Not(x) => is_recursive(x),
        AtomExpr::And(v) | AtomExpr::Or(v) => v.iter().any(is_recursive),
        _ => false,
    }
}

/// 結合の種類 ([`crate::graph::BondInfo::class_from`]) と環内かを合わせた番号。
pub(super) fn bond_state(class: u8, in_ring: bool) -> u8 {
    class * 2 + in_ring as u8
}

/// 探索の 1 段。
#[derive(Debug, Clone)]
pub(crate) struct Step {
    pub atom: usize,
    /// 候補を探す起点になる、決定済みの隣と、その隣から見た結合が許す状態のビット
    pub anchor: Option<(usize, u16)>,
    /// ほかの決定済みの隣との結合 (状態は `atom` から見たもの)
    pub bonds: Vec<(usize, u16)>,
    pub alias: bool,
}

/// 照合の手順。
#[derive(Debug, Clone)]
pub(crate) struct Plan {
    pub atoms: Vec<AtomTest>,
    /// 同じ条件の原子をまとめたもの (代表, 個数)。まれなものから
    pub needs: Vec<(usize, u32)>,
    /// 結果を返す順を決める手順
    pub steps: Vec<Step>,
    /// 原子ごとの、そこから始める手順
    from: Vec<OnceLock<Vec<Step>>>,
    pub grouped: bool,
}

impl Plan {
    pub fn new(pat: &SmartsPattern, recursives: &[SmartsPattern]) -> Plan {
        let atoms = pat.atoms.iter().map(|e| AtomTest::new(e, recursives));
        let atoms: Vec<AtomTest> = atoms.collect();
        let mut needs: Vec<(usize, u32)> = Vec::new();
        for (i, a) in atoms.iter().enumerate() {
            if pat.aliases.iter().any(|x| x.0 == i) {
                continue;
            }
            let same = |n: &&mut (usize, u32)| {
                let b = &atoms[n.0];
                (a.first, &a.rest) == (b.first, &b.rest)
            };
            match needs.iter_mut().find(same) {
                Some(n) => n.1 += 1,
                None => needs.push((i, 1)),
            }
        }
        needs.sort_by(|a, b| atoms[a.0].frequency().total_cmp(&atoms[b.0].frequency()));
        Plan {
            atoms,
            needs,
            steps: steps(pat, &drawn_order(pat)),
            from: vec![OnceLock::new(); pat.atoms.len()],
            grouped: pat.groups.iter().any(Option::is_some),
        }
    }

    /// クエリ原子 `start` から始め、絞り込める原子から順に見る手順。
    pub fn from(&self, pat: &SmartsPattern, start: usize) -> &[Step] {
        self.from[start].get_or_init(|| {
            let n = pat.atoms.len();
            let frequency: Vec<f32> = self.atoms.iter().map(AtomTest::frequency).collect();
            let mut placed = vec![false; n];
            placed[start] = true;
            let mut order = vec![start];
            while order.len() < n {
                let bonded = |i: usize| pat.adj[i].iter().filter(|x| placed[x.0]).count();
                let open = (0..n).filter(|&i| !placed[i]);
                let next = open.min_by(|&a, &b| {
                    let more = bonded(b).cmp(&bonded(a));
                    more.then(frequency[a].total_cmp(&frequency[b]))
                });
                let next = next.expect("an atom is left");
                placed[next] = true;
                order.push(next);
            }
            steps(pat, &order)
        })
    }
}

/// 原子を決める順: 既出の隣を優先し、仮想原子は候補がすべて決まってから。
fn drawn_order(pat: &SmartsPattern) -> Vec<usize> {
    let nq = pat.atoms.len();
    let alias = |i: usize| pat.aliases.iter().find(|a| a.0 == i).map(|a| &a.1);
    let mut order = Vec::with_capacity(nq);
    let mut placed = vec![false; nq];
    // 仮想原子があれば、それを含まない大きい断片から始める。置換基のほうから始めると、
    // 骨格のどこに付くかを確かめるのが最後になり、組み合わせが膨らむ
    let rank = if pat.aliases.is_empty() {
        Vec::new()
    } else {
        fragment_ranks(pat)
    };
    let rank = |i: usize| rank.get(i).copied().unwrap_or_default();
    let first = (0..nq)
        .filter(|&i| alias(i).is_none())
        .min_by_key(|&i| rank(i));
    let first = first.unwrap_or(0);
    order.push(first);
    placed[first] = true;
    while order.len() < nq {
        let ready =
            |&i: &usize| !placed[i] && alias(i).is_none_or(|ends| ends.iter().all(|&e| placed[e]));
        let next = (0..nq)
            .filter(ready)
            .find(|&i| alias(i).is_some() || pat.adj[i].iter().any(|&(j, _)| placed[j]))
            .or_else(|| (0..nq).filter(ready).min_by_key(|&i| rank(i)))
            .expect("aliases do not refer to aliases");
        placed[next] = true;
        order.push(next);
    }
    order
}

/// 原子ごとの、属する断片の順位 (小さいほど先に探す): 仮想原子を含まないもの、原子の多いもの。
fn fragment_ranks(pat: &SmartsPattern) -> Vec<(bool, std::cmp::Reverse<usize>)> {
    let n = pat.atoms.len();
    let mut rank = vec![Default::default(); n];
    let mut seen = vec![false; n];
    for start in 0..n {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut fragment = vec![start];
        let mut next = 0;
        while let Some(&i) = fragment.get(next) {
            next += 1;
            for &(j, _) in &pat.adj[i] {
                if !std::mem::replace(&mut seen[j], true) {
                    fragment.push(j);
                }
            }
        }
        let floating = fragment
            .iter()
            .any(|i| pat.aliases.iter().any(|a| a.0 == *i));
        for &i in &fragment {
            rank[i] = (floating, std::cmp::Reverse(fragment.len()));
        }
    }
    rank
}

fn steps(pat: &SmartsPattern, order: &[usize]) -> Vec<Step> {
    // 原子 `from` から見た状態のうち、結合の式を満たすもの
    let states = |bond: usize, from: usize| {
        let (begin, _, e) = &pat.bonds[bond];
        let accepts = |s: &u8| {
            let class = match s / 2 {
                DONATES if from != *begin => ACCEPTS,
                ACCEPTS if from != *begin => DONATES,
                class => class,
            };
            bond_matches(e, class, s % 2 == 1)
        };
        (0..14).filter(accepts).fold(0u16, |all, s| all | 1 << s)
    };
    let mut placed = vec![false; pat.atoms.len()];
    let step = |&atom: &usize| {
        let around = pat.adj[atom].iter().filter(|x| placed[x.0]);
        let mut around: Vec<(usize, usize)> = around.copied().collect();
        placed[atom] = true;
        let alias = pat.aliases.iter().any(|a| a.0 == atom);
        let anchor = (!alias && !around.is_empty()).then(|| around.remove(0));
        let anchor = anchor.map(|(j, b)| (j, states(b, j)));
        let bonds = around.iter().map(|&(j, b)| (j, states(b, atom))).collect();
        Step {
            atom,
            anchor,
            bonds,
            alias,
        }
    };
    order.iter().map(step).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smarts::parse_smarts;

    #[test]
    fn fields_do_not_overlap() {
        let all = FIELDS.iter().fold(0, |all, f| {
            assert_eq!(all & f.mask(), 0);
            all | f.mask()
        });
        assert_eq!(all, ALL);
    }

    #[test]
    fn expressions_become_boxes() {
        // (式, 箱の数, 式のまま残る条件の数)
        for (smarts, boxes, residual) in [
            ("[#6]", 1, 0),
            ("[C,N;H1,H2]", 1, 0),
            ("[!#6;!#1]", 1, 0),
            ("[C,c]", 1, 0),
            ("[CX4,n]", 2, 0),
            ("[C;!$(C=O)]", 1, 1),
            ("[Fe]", 1, 1),
            ("[C;N]", 0, 0),
            ("[!C]", 2, 0),
        ] {
            let p = parse_smarts(smarts).expect(smarts);
            let t = AtomTest::new(&p.atoms[0], &p.recursives);
            let n = usize::from(t.first != 0) + t.rest.len();
            assert_eq!((n, t.residual.len()), (boxes, residual), "{smarts}");
        }
    }
}
