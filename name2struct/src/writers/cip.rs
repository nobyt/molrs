//! CIP の順位付け (階層的な有向グラフ、規則 1a と 2)。
//!
//! molrs の立体 (RDKit のレガシー CIP の移植) は橋かけ環などで R/S を誤ることがあるので、
//! SMILES writer が書いた @/@@ を名前の記述子と照合するときは、こちらで順位を決める。
//! 枝の違いが立体だけのとき (擬似不斉など) は [`super::cip_stereo`] の規則 3〜5 で決める。
//! それでも決められなければ `None` を返し、呼び出し側は molrs に任せる。
//!
//! 有向グラフ: 中心から各枝をたどり、多重結合の相手には複製原子を、環をひと回りして
//! 祖先に戻ったところには複製原子を置く。複製原子の子はすべて原子番号 0 (幻影原子)。
//! 比較は球ごと (幅優先) に、親の順に並べた子の組 (原子番号の降順) を比べる。
//! 兄弟の順は同じ比較を再帰的に使って決める。
//!
//! 芳香環のように二重結合の位置を入れ替えられる環では、複製原子の原子番号は、相手になり得る
//! 原子の平均とする (P-92.1.4.3)。書かれたケクレ形によって順位が変わらないようにするため。

use std::cmp::Ordering;

use crate::structure::Component;

/// 探索する球の数の上限 (これ以上は同順位と見なす)。
const MAX_DEPTH: usize = 12;
/// 1 回の比較で作る節の上限。
const MAX_NODES: usize = 150_000;

#[derive(Clone)]
struct Node {
    atom: usize,
    /// 複製原子 (子はすべて幻影)、または H
    dup: bool,
    z: u32,
    mass: u32,
    /// 根から親までの原子 (環の検出用)
    path: Vec<usize>,
}

pub struct Cip<'a> {
    c: &'a Component,
    adj: Vec<Vec<(usize, u8)>>,
    /// 二重結合の相手になり得る原子が 2 つ以上あるとき、その原子番号の平均 ([`Cip::z`] の単位)
    shared: Vec<Option<u32>>,
    budget: std::cell::Cell<usize>,
}

/// 原子番号の単位。平均 (相手は 2 つか 3 つ) が整数になるように 6 倍で持つ。
pub(super) const UNIT: u32 = 6;

pub fn atomic_number(el: &str) -> u32 {
    const T: &[&str] = &[
        "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
        "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
        "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
        "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
    ];
    T.iter().position(|&x| x == el).unwrap_or(0) as u32
}

/// 二重結合を 1 本ずつ入れ替えて書ける環で、各原子の二重結合の相手になり得る原子。
fn shared_partners(adj: &[Vec<(usize, u8)>]) -> Vec<Vec<usize>> {
    // 二重結合を 1 本だけ持つ原子とその相手
    let mate: Vec<Option<usize>> = adj
        .iter()
        .map(|l| {
            let mut d = l.iter().filter(|x| x.1 != 1);
            match (d.next(), d.next()) {
                (Some(&(b, 2)), None) => Some(b),
                _ => None,
            }
        })
        .collect();
    let mate = |a: usize| mate[a].filter(|&b| mate[b] == Some(a));
    (0..adj.len())
        .map(|a| {
            let Some(m) = mate(a) else { return vec![] };
            let mut out = vec![m];
            for &(b, o) in &adj[a] {
                let Some(end) = mate(b).filter(|_| o == 1) else { continue };
                // a-b を二重結合にするには、残った m と end を結ぶ「単・二・単…」の道が要る
                let mut seen = vec![false; adj.len()];
                for x in [a, b, m] {
                    seen[x] = true;
                }
                let mut todo = vec![m];
                while let Some(u) = todo.pop() {
                    for &(v, o) in &adj[u] {
                        if o != 1 || seen[v] {
                            continue;
                        }
                        if v == end {
                            out.push(b);
                            todo.clear();
                            break;
                        }
                        if let Some(w) = mate(v).filter(|&w| !seen[w]) {
                            seen[v] = true;
                            seen[w] = true;
                            todo.push(w);
                        }
                    }
                }
            }
            out
        })
        .collect()
}

impl<'a> Cip<'a> {
    pub fn new(c: &'a Component) -> Cip<'a> {
        let mut adj = vec![vec![]; c.atoms.len()];
        for b in &c.bonds {
            let o = b.order.as_u8();
            adj[b.a].push((b.b, o));
            adj[b.b].push((b.a, o));
        }
        let shared = shared_partners(&adj).into_iter().map(|p| (p.len() > 1).then(|| p.iter().map(|&b| atomic_number(&c.atoms[b].element) * UNIT).sum::<u32>() / p.len() as u32)).collect();
        Cip { c, adj, shared, budget: std::cell::Cell::new(0) }
    }

    /// 原子 `a` に付ける、二重結合の相手 `m` の複製の (原子番号, 質量)。
    pub(super) fn copy_of(&self, a: usize, m: usize) -> (u32, u32) {
        match self.shared[a] {
            Some(z) if self.shared[m].is_some() => (z, 0),
            _ => (self.z(m), self.mass(m)),
        }
    }

    /// 隣の (原子, 結合次数)。
    pub(super) fn neighbors(&self, a: usize) -> &[(usize, u8)] {
        &self.adj[a]
    }

    pub(super) fn hydrogens(&self, a: usize) -> usize {
        usize::from(self.c.atoms[a].hydrogens)
    }

    pub(super) fn z(&self, a: usize) -> u32 {
        atomic_number(&self.c.atoms[a].element) * UNIT
    }

    pub(super) fn mass(&self, a: usize) -> u32 {
        // 同位体の指定がなければ 0 (指定のある原子が重い: 規則 2 は同位体の付いたものだけ区別できればよい)
        self.c.atoms[a].isotope.map_or(0, u32::from)
    }

    /// 多重結合の相手を複製しない S=O / P=O / S=N (CIP 2013 P-92.1.4.4: S+–O− として扱う)
    pub(super) fn no_dup(&self, a: usize, b: usize) -> bool {
        let hyper = |x: usize| matches!(self.c.atoms[x].element.as_str(), "S" | "Se" | "P") && matches!(self.adj[x].len(), 3 | 4);
        // スルホキシミン S=N も同じ (PubChem の参照もそう読む)
        hyper(a) && self.c.atoms[b].element != "C" || hyper(b) && self.c.atoms[a].element != "C"
    }

    /// 同順位の枝が 2 組 (a, a', b, b') のスピロ中心の順位: a を任意に選び、a と同じ環にあるほうを
    /// b とする (P-93.5.3.2, `(5R)-1,6-dioxaspiro[4.4]nonane`)。a と a' が同じ環なら立体中心でない。
    pub fn split_pairs(&self, center: usize, [a, a2, b, b2]: [usize; 4]) -> Option<Vec<Option<usize>>> {
        let mut seen = vec![false; self.adj.len()];
        seen[center] = true;
        seen[a] = true;
        let mut todo = vec![a];
        while let Some(x) = todo.pop() {
            for &(y, _) in &self.adj[x] {
                if !seen[y] {
                    seen[y] = true;
                    todo.push(y);
                }
            }
        }
        match (seen[a2], seen[b], seen[b2]) {
            (false, true, false) => Some([a, a2, b, b2].map(Some).to_vec()),
            (false, false, true) => Some([a, a2, b2, b].map(Some).to_vec()),
            _ => None,
        }
    }

    fn leaf(&self, atom: usize, z: u32) -> Node {
        Node { atom, dup: true, z, mass: 0, path: vec![] }
    }

    /// 節の子 (H と幻影を含む)。
    fn children(&self, n: &Node) -> Vec<Node> {
        if n.dup {
            return vec![];
        }
        let used = self.budget.get();
        if used > MAX_NODES {
            return vec![];
        }
        let parent = n.path.last().copied();
        let mut out = Vec::new();
        let mut path = n.path.clone();
        path.push(n.atom);
        for &(m, o) in &self.adj[n.atom] {
            let extra = if self.no_dup(n.atom, m) { 0 } else { o.saturating_sub(1) };
            let (z, mass) = self.copy_of(n.atom, m);
            let copy = Node { atom: m, dup: true, z, mass, path: vec![] };
            if Some(m) == parent {
                // 親への多重結合: 親の複製
                out.extend((0..extra).map(|_| copy.clone()));
                continue;
            }
            if path.contains(&m) {
                // 環をひと回り: 複製
                out.push(Node { atom: m, dup: true, z: self.z(m), mass: self.mass(m), path: vec![] });
            } else {
                out.push(Node { atom: m, dup: false, z: self.z(m), mass: self.mass(m), path: path.clone() });
            }
            out.extend((0..extra).map(|_| copy.clone()));
        }
        for _ in 0..self.c.atoms[n.atom].hydrogens {
            out.push(self.leaf(n.atom, UNIT));
        }
        self.budget.set(used + out.len());
        out
    }

    fn key(n: &Node, rule: u8) -> u32 {
        if rule == 1 {
            n.z
        } else {
            n.mass
        }
    }

    /// 子を順位の降順に並べる。
    fn sorted_children(&self, n: &Node, rule: u8, depth: usize) -> Vec<Node> {
        let mut ch = self.children(n);
        ch.sort_by(|x, y| self.compare(x, y, rule, depth).reverse());
        ch
    }

    /// 2 つの枝を比べる (Greater: x が上位)。
    fn compare(&self, x: &Node, y: &Node, rule: u8, depth: usize) -> Ordering {
        let o = Self::key(x, rule).cmp(&Self::key(y, rule));
        if o != Ordering::Equal || depth == 0 {
            return o;
        }
        // 球ごとに: 各球は親の順に並べた組の列
        let mut lx: Vec<Node> = vec![x.clone()];
        let mut ly: Vec<Node> = vec![y.clone()];
        for d in 1..=depth.min(MAX_DEPTH) {
            let mut nx = Vec::new();
            let mut ny = Vec::new();
            let len = lx.len().max(ly.len());
            for i in 0..len {
                let gx = lx.get(i).map(|n| self.sorted_children(n, rule, depth - d)).unwrap_or_default();
                let gy = ly.get(i).map(|n| self.sorted_children(n, rule, depth - d)).unwrap_or_default();
                let k = gx.len().max(gy.len());
                for j in 0..k {
                    let a = gx.get(j).map_or(0, |n| Self::key(n, rule));
                    let b = gy.get(j).map_or(0, |n| Self::key(n, rule));
                    if a != b {
                        return a.cmp(&b);
                    }
                }
                nx.extend(gx);
                ny.extend(gy);
            }
            if nx.is_empty() && ny.is_empty() {
                break;
            }
            lx = nx;
            ly = ny;
        }
        Ordering::Equal
    }

    fn compare_full(&self, x: &Node, y: &Node, iso: bool) -> Ordering {
        // 浅い球から順に深くする。兄弟の順が浅い範囲で決まらなくても、その範囲の組は同じなので結果は変わらず、
        // 広い共役系で節の上限に達する前に、浅いところの違いで決められる
        let o = (0..=MAX_DEPTH).map(|d| self.compare(x, y, 1, d)).find(|&o| o != Ordering::Equal).unwrap_or(Ordering::Equal);
        if o != Ordering::Equal || !iso {
            return o;
        }
        self.compare(x, y, 2, MAX_DEPTH)
    }

    /// 中心 `center` の隣 (None は H) の順位。全部が異なれば、上位から順の並び。
    pub fn rank_neighbors(&self, center: usize, nbrs: &[Option<usize>]) -> Option<Vec<Option<usize>>> {
        let node = |m: Option<usize>| -> Node {
            match m {
                Some(m) => Node { atom: m, dup: false, z: self.z(m), mass: self.mass(m), path: vec![center] },
                None => self.leaf(center, UNIT),
            }
        };
        let iso = self.c.atoms.iter().any(|a| a.isotope.is_some());
        let mut items: Vec<(Option<usize>, Node)> = nbrs.iter().map(|&m| (m, node(m))).collect();
        self.budget.set(0);
        items.sort_by(|a, b| self.compare_full(&a.1, &b.1, iso).reverse());
        let tie = items.windows(2).any(|w| self.compare_full(&w[0].1, &w[1].1, iso) == Ordering::Equal);
        if tie || self.budget.get() > MAX_NODES {
            return None;
        }
        Some(items.into_iter().map(|x| x.0).collect())
    }
}
