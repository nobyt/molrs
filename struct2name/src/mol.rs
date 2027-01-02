//! 命名用の分子グラフ。molrs の `MoleculeGraph` から、Kekulé 形の結合次数・水素数・
//! CIP の立体記述子・環系をまとめて作る。

use std::collections::{BTreeSet, HashMap};

use molrs::graph::MoleculeGraph;
use molrs::smiles::{BondKind, Chirality};
use name2struct::structure::{Atom as SAtom, Bond as SBond, BondOrder, Component};
use name2struct::writers::cip::Cip;
use name2struct::writers::cip_stereo::{Centre, Hand, Labeller, Plane};

use crate::NameError;

#[derive(Debug, Clone)]
pub struct Atom {
    pub el: String,
    pub q: i8,
    pub iso: Option<u16>,
    /// 普通の水素の数 (重水素・三重水素は原子として持つ)。
    pub h: u8,
    /// ラジカルの不対電子の数 (カルベンは 2)。
    pub rad: u8,
    /// CIP の R/S (擬不斉は r/s)。
    pub rs: Option<char>,
}

#[derive(Debug, Clone, Default)]
pub struct Mol {
    pub atoms: Vec<Atom>,
    pub adj: Vec<Vec<(usize, u8)>>,
    /// 二重結合 (小, 大) → E/Z
    pub ez: HashMap<(usize, usize), char>,
    pub ring_bond: BTreeSet<(usize, usize)>,
    /// 芳香族の結合 (どのケクレ形で書いてもよい)
    pub arom: BTreeSet<(usize, usize)>,
    /// 環系 (環の結合でつながった原子。スピロも 1 つの環系)。
    pub systems: Vec<Vec<usize>>,
    pub sys_of: Vec<Option<usize>>,
    /// `@` が書いてあっても立体中心でない橋頭 (SMILES の原子の番号)。[`Mol::is_cage_head`]
    pub idle: Vec<usize>,
    /// 規則をすべて使っても同順位の枝が残る、印の付いた原子 (入力の原子番号)。
    /// `N[C@H]1CC2(C1)C[C@H](O)C2` のようにスピロ中心の向きが書かれていなければ、印に意味はない
    pub loose: Vec<usize>,
    /// 環集合としてまとめた環系 ([`crate::assembly`])
    pub pairs: HashMap<usize, crate::assembly::Chain>,
    /// λ を名前に書く環の S(=O), S(=O)2 (`1lambda6-thiolane-1,1-dione`)。[`crate::rings::ring_oxides`]
    pub oxides: BTreeSet<usize>,
    /// 環の結合だけで原子価を超える陽イオンを `5lambda5-quinolizin-5-ylium` と書く (P-73.3.1)
    pub ylium: bool,
    /// 環の C≡C を二重結合として持ち、`didehydro` で書くもの (P-31.2.4)。[`Mol::dehydro`]
    pub yne: BTreeSet<(usize, usize)>,
}

/// 倍数命名でつなぐ基の代わりに付ける仮の水素の質量数。
pub const LINK: u16 = 998;
/// 遷移金属の上の水素 (接頭語 `hydrido`) を原子として書いたものの質量数。
pub const HYDRIDO: u16 = 997;

pub fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// 標準の結合数 (λ を書かなくてよい結合数)。表にない元素は None。
pub fn std_valence(el: &str) -> Option<u8> {
    Some(match el {
        "B" | "Al" | "Ga" | "In" | "Tl" | "N" | "P" | "As" | "Sb" | "Bi" => 3,
        "C" | "Si" | "Ge" | "Sn" | "Pb" => 4,
        "O" | "S" | "Se" | "Te" | "Po" => 2,
        "F" | "Cl" | "Br" | "I" | "H" => 1,
        _ => return None,
    })
}

impl Mol {
    /// 炭素に付いた OH, SH とアルデヒドの水素の同位体を、その原子の印 (質量数 + 1000 × 水素の質量数) に変えた分子。
    /// `ethan(2H)ol`, `(2H)hydroxy`: 接頭語でなく基の名前の中に書く (P-82.6.1.1)。
    pub fn fold(&self) -> Option<Mol> {
        let on = |a: usize| {
            let &[(o, 1)] = &self.adj[a][..] else { return None };
            let x = self.atoms[a].iso.filter(|&i| self.el(a) == "H" && i <= 3)?;
            // アルデヒドとギ酸・ホルムアルデヒドも (`(1-2H)propanal`, `N,N-dimethyl(2H)formamide`)
            let al = x > 1 && self.is_c(o) && self.atoms[o].h == 0 && self.atoms[o].q == 0 && self.adj[o].len() == 3
                && self.adj[o].iter().any(|b| b.1 == 2 && self.el(b.0) == "O" && self.adj[b.0].len() == 1);
            let ok = al || matches!(self.el(o), "O" | "S" | "Se") && self.atoms[o].q == 0 && self.adj[o].len() == 2 && self.adj[o].iter().any(|b| matches!(self.el(b.0), "C" | "N" | "Si") && b.1 == 1);
            ok.then_some((o, x))
        };
        let hits: Vec<(usize, usize, u16)> = (0..self.atoms.len()).filter_map(|a| on(a).map(|(o, x)| (a, o, x))).collect();
        if hits.is_empty() {
            return None;
        }
        let mut m = self.clone();
        for &(_, o, x) in &hits {
            m.atoms[o].h += 1;
            m.atoms[o].iso = Some(m.atoms[o].iso.unwrap_or(0) + 1000 * x);
        }
        let keep = (0..m.atoms.len()).filter(|a| !hits.iter().any(|h| h.0 == *a)).collect();
        Some(m.only(&keep).0)
    }

    /// `keep` の原子だけの分子。`a` に、切った結合の代わりの仮の水素 ([`LINK`]) を付ける。
    pub fn part(&self, keep: &BTreeSet<usize>, a: usize, order: u8) -> Mol {
        let (mut w, new) = self.only(keep);
        let y = w.atoms.len();
        w.atoms.push(Atom { el: "H".into(), q: 0, iso: Some(LINK), h: 0, rad: 0, rs: None });
        w.adj.push(vec![(new[&a], order)]);
        w.adj[new[&a]].push((y, order));
        w.sys_of.push(None);
        w
    }

    fn only(&self, keep: &BTreeSet<usize>) -> (Mol, HashMap<usize, usize>) {
        let new: HashMap<usize, usize> = keep.iter().enumerate().map(|(i, &x)| (x, i)).collect();
        let pair = |k: &(usize, usize)| Some(key(*new.get(&k.0)?, *new.get(&k.1)?));
        let list = |v: &[usize]| v.iter().filter_map(|x| new.get(x).copied()).collect::<Vec<usize>>();
        let mut w = Mol {
            atoms: keep.iter().map(|&x| self.atoms[x].clone()).collect(),
            adj: keep.iter().map(|&x| self.adj[x].iter().filter_map(|&(b, o)| Some((*new.get(&b)?, o))).collect()).collect(),
            ez: self.ez.iter().filter_map(|(k, &z)| Some((pair(k)?, z))).collect(),
            ring_bond: self.ring_bond.iter().filter_map(pair).collect(),
            arom: self.arom.iter().filter_map(pair).collect(),
            ylium: self.ylium,
            yne: self.yne.iter().filter_map(pair).collect(),
            oxides: self.oxides.iter().filter_map(|x| new.get(x).copied()).collect(),
            sys_of: vec![None; keep.len()],
            ..Mol::default()
        };
        for (s, v) in self.systems.iter().enumerate().filter(|x| x.1.iter().all(|a| keep.contains(a))) {
            let i = w.systems.len();
            if let Some(p) = self.pairs.get(&s) {
                w.pairs.insert(i, crate::assembly::Chain { parts: p.parts.iter().map(|v| list(v)).collect(), joints: p.joints.iter().map(|j| j.map(|x| new[&x])).collect(), mixed: p.mixed });
            }
            w.systems.push(list(v));
            w.systems[i].iter().for_each(|&x| w.sys_of[x] = Some(i));
        }
        (w, new)
    }

    /// 環の中の C≡C を C=C にして `yne` に記録した分子。なければ None。
    pub fn dehydro(&self) -> Option<Mol> {
        let plain = |a: usize| self.is_c(a) && self.atoms[a].q == 0 && self.atoms[a].rad == 0;
        let v: BTreeSet<(usize, usize)> = self.ring_bond.iter().copied().filter(|&(a, b)| self.order(a, b) == 3 && plain(a) && plain(b)).collect();
        if v.is_empty() {
            return None;
        }
        let mut w = self.clone();
        for &(a, b) in &v {
            for (x, y) in [(a, b), (b, a)] {
                w.adj[x].iter_mut().filter(|e| e.0 == y).for_each(|e| e.1 = 2);
            }
        }
        w.yne = v;
        Some(w)
    }

    pub fn order(&self, a: usize, b: usize) -> u8 {
        self.adj[a].iter().find(|x| x.0 == b).map_or(0, |x| x.1)
    }

    pub fn el(&self, a: usize) -> &str {
        &self.atoms[a].el
    }

    /// `atoms` の同位体 (元素の順、質量の順: P-82.3)。
    pub fn nuclides(&self, atoms: impl Iterator<Item = usize>) -> Vec<(String, u16)> {
        let mut v = Vec::new();
        for a in atoms {
            let i = self.atoms[a].iso.unwrap_or(0);
            // [`Mol::fold`]
            // (2 つあれば和: 4 = 2H2, 5 = 2H と 3H, 6 = 3H2)
            let h: &[u16] = [&[][..], &[1], &[2], &[3], &[2, 2], &[2, 3], &[3, 3]][usize::from(i / 1000).min(6)];
            v.extend(h.iter().map(|&h| ("H".into(), h)));
            if i % 1000 > 0 {
                v.push((self.atoms[a].el.clone(), i % 1000));
            }
        }
        v.sort();
        v
    }

    pub fn in_ring(&self, a: usize) -> bool {
        self.sys_of[a].is_some()
    }

    pub fn is_c(&self, a: usize) -> bool {
        self.atoms[a].el == "C"
    }

    /// 炭素か、切った結合の代わりの仮の水素。
    pub fn is_c_or_link(&self, a: usize) -> bool {
        self.is_c(a) || self.atoms[a].iso == Some(LINK)
    }

    pub fn is_ring_n(&self, a: usize) -> bool {
        self.atoms[a].el == "N" && self.in_ring(a)
    }

    /// 結合次数の和 (水素を含む)。
    pub fn bond_sum(&self, a: usize) -> i32 {
        self.adj[a].iter().map(|x| x.1 as i32).sum::<i32>() + self.atoms[a].h as i32 + self.atoms[a].rad as i32
    }

    /// 電荷を外したときの結合数 (λ 標記の n)。
    pub fn bonding_number(&self, a: usize) -> i32 {
        let q = self.atoms[a].q as i32;
        let s = self.bond_sum(a);
        match std_valence(self.el(a)) {
            Some(4) => s + q.abs(),
            Some(3) if matches!(self.el(a), "B" | "Al" | "Ga" | "In" | "Tl") => s + q,
            _ => s - q,
        }
    }

    /// ヒドリドを失った形の陽イオン (`phenylsulfanylium`, `trimethylsilylium`; P-73.2.2.1.2)。
    pub fn hydride_lost(&self, a: usize) -> bool {
        self.ylium && self.atoms[a].q == 1 && self.atoms[a].rad == 0 && !self.is_c(a) && std_valence(self.el(a)).is_some_and(|v| self.bond_sum(a) + 1 == i32::from(v))
    }

    /// 母体名に λ が要る原子なら結合数。
    pub fn lambda(&self, a: usize) -> Option<i32> {
        if self.hydride_lost(a) {
            return None;
        }
        let n = self.bonding_number(a);
        let std = std_valence(self.el(a))? as i32;
        (n != std).then_some(n)
    }

    /// 入力 `MoleculeGraph` の保持原子 (`0..n_kept`) 上の CIP 立体記述子 (`R`/`S`/`r`/`s` と `E`/`Z`)。
    /// グラフの並び順を変えずに計算する (アノテーションの同型写像照合用)。
    pub(crate) fn stereo_on_graph(g: &MoleculeGraph) -> (Vec<Option<char>>, HashMap<(usize, usize), char>) {
        let mut back: Vec<Option<usize>> = vec![None; g.atoms.len()];
        for (pi, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = gi {
                back[*gi] = Some(pi);
            }
        }
        let n_kept = g.parser_to_graph.iter().flatten().count();
        let mut atoms: Vec<Atom> = Vec::with_capacity(n_kept);
        let mut map = vec![usize::MAX; g.atoms.len()];
        for i in 0..n_kept {
            map[i] = i;
            let h = g.adjacency[i].iter().filter(|&&j| j >= n_kept).count() as u8;
            let iso = back[i].and_then(|p| g.parsed.atoms[p].isotope);
            atoms.push(Atom { el: g.atoms[i].symbol.clone(), q: g.atoms[i].formal_charge, iso, h, rad: 0, rs: None });
        }
        let mut adj = vec![vec![]; n_kept];
        let mut arom = BTreeSet::new();
        for (bi, b) in g.bonds.iter().enumerate() {
            if b.begin_idx < n_kept && b.end_idx < n_kept {
                let (x, y) = (b.begin_idx, b.end_idx);
                let o = g.kekule_bond_orders.get(bi).copied().unwrap_or(b.bond_order).round() as u8;
                adj[x].push((y, o));
                adj[y].push((x, o));
                if b.bond_order == 1.5 {
                    arom.insert(key(x, y));
                }
            }
        }
        let mut whole = Mol { sys_of: vec![None; n_kept], atoms, adj, arom, ..Default::default() };
        whole.assign_stereo(g, &map);
        let rs = whole.atoms.into_iter().map(|a| a.rs).collect();
        (rs, whole.ez)
    }

    /// 成分ごとに分ける。
    pub fn from_graph(g: &MoleculeGraph) -> Result<Vec<Mol>, NameError> {
        if g.bonds.iter().any(|b| b.dative) {
            return Err(NameError::Unsupported("coordination bond".into()));
        }
        let mut back: Vec<Option<usize>> = vec![None; g.atoms.len()];
        for (pi, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = gi {
                back[*gi] = Some(pi);
            }
        }
        // 重原子と、普通でない H (同位体・電荷つき・H2 の片方) を原子として残す
        // 二重結合の向きを示すだけの H (`[H]/N=C(/C)N`) は普通の H
        let mark = |i: usize| {
            let p = back[i].map(|p| &g.parsed.atoms[p]);
            p.is_some_and(|p| p.isotope.is_none() && p.charge == 0 && p.atom_class.is_none()) && matches!(g.adjacency[i][..], [b] if g.atoms[b].symbol != "H")
        };
        let keep: Vec<bool> = (0..g.atoms.len()).map(|i| g.atoms[i].symbol != "H" || back[i].is_some() && !mark(i)).collect();
        let mut atoms: Vec<Atom> = Vec::new();
        let mut map = vec![usize::MAX; g.atoms.len()];
        for i in 0..g.atoms.len() {
            if !keep[i] {
                continue;
            }
            map[i] = atoms.len();
            let h = g.adjacency[i].iter().filter(|&&j| !keep[j]).count() as u8;
            let iso = back[i].and_then(|p| g.parsed.atoms[p].isotope);
            atoms.push(Atom { el: g.atoms[i].symbol.clone(), q: g.atoms[i].formal_charge, iso, h, rad: 0, rs: None });
        }
        let mut adj = vec![vec![]; atoms.len()];
        let mut arom = BTreeSet::new();
        for (bi, b) in g.bonds.iter().enumerate() {
            if keep[b.begin_idx] && keep[b.end_idx] {
                let (x, y) = (map[b.begin_idx], map[b.end_idx]);
                let o = g.kekule_bond_orders.get(bi).copied().unwrap_or(b.bond_order).round() as u8;
                adj[x].push((y, o));
                adj[y].push((x, o));
                if b.bond_order == 1.5 {
                    arom.insert(key(x, y));
                }
            }
        }
        for (i, a) in atoms.iter_mut().enumerate() {
            if a.el == "*" {
                return Err(NameError::Unsupported("wildcard atom".into()));
            }
            if adj[i].is_empty() {
                // `methyl`, `methylidene`, `oxidanyl`
                if let (true, 0, 1.., Some(std)) = (matches!(a.el.as_str(), "C" | "N" | "O"), a.q, a.h, std_valence(&a.el)) {
                    a.rad = std.saturating_sub(a.h);
                }
                continue;
            }
            if let Some(std) = std_valence(&a.el) {
                let s = adj[i].iter().map(|x: &(usize, u8)| x.1 as i32).sum::<i32>() + a.h as i32;
                let q = a.q as i32;
                let n = match std {
                    4 => s + q.abs(),
                    3 if matches!(a.el.as_str(), "B" | "Al" | "Ga" | "In" | "Tl") => s + q,
                    _ => s - q,
                };
                // 水素の足りない B, Si など (PubChem の `[B]OC`) は `lambda1-borane` と書ける
                let odd = matches!(a.el.as_str(), "B" | "Al" | "Si" | "Ge" | "Sn" | "Pb" | "As" | "Sb" | "P" | "S" | "Se" | "Te" | "Po" | "Ga" | "In" | "Tl" | "Bi");
                // 水素の足りない C, N, O はラジカル (`…yl`, `…oxidanyl`)
                // (イオンも: `…azaniumyl`)
                if (matches!(a.el.as_str(), "C" | "N" | "O") || a.el == "B" && q < 0 && n < 1) && n < std as i32 && s > 0 {
                    a.rad = (std as i32 - n) as u8;
                    continue;
                }
                // `phenylsulfanylium`
                if matches!(a.el.as_str(), "S" | "Se" | "Te") && q == 1 && s == 1 {
                    continue;
                }
                if !odd && ((n - std as i32) % 2 != 0 || n < std as i32) || n < 1 {
                    return Err(NameError::Unsupported(format!("radical or unusual valence on {}", a.el)));
                }
            }
        }
        // 母体水素化物の名前がない金属の水素は配位子 (`chloro(hydrido)ruthenium`) なので原子にする
        for i in 0..atoms.len() {
            let main = matches!(atoms[i].el.as_str(), "Al" | "Ga" | "In" | "Tl" | "Sn" | "Pb" | "Bi" | "Sb" | "Ge" | "As");
            if atoms[i].h == 0 || adj[i].is_empty() || main || crate::inorganic::metal(&atoms[i].el).is_none() {
                continue;
            }
            for _ in 0..std::mem::take(&mut atoms[i].h) {
                let k = atoms.len();
                atoms.push(Atom { el: "H".into(), q: 0, iso: Some(HYDRIDO), h: 0, rad: 0, rs: None });
                adj.push(vec![(i, 1)]);
                adj[i].push((k, 1));
            }
        }
        let mut whole = Mol { sys_of: vec![None; atoms.len()], atoms, adj, arom, ..Default::default() };
        whole.assign_stereo(g, &map);
        whole.find_rings();
        // 名前が入力の原子の順によらないように、正準順に並べ替えてから命名する
        let mut rank = vec![usize::MAX; map.len()];
        for (i, a) in molrs::canon::to_canonical_smiles_with_order(g).1.into_iter().enumerate() {
            rank[a] = i;
        }
        let mut of = vec![(usize::MAX, 0); whole.atoms.len()];
        for (gi, &x) in map.iter().enumerate().filter(|x| *x.1 != usize::MAX) {
            of[x] = (rank[gi], x);
        }
        // (原子にした `hydrido` は最後)
        for (x, o) in of.iter_mut().enumerate().filter(|(x, _)| !map.contains(x)) {
            *o = (rank.len(), x);
        }
        Ok(whole.split(&of))
    }

    fn component_of(&self) -> Component {
        let atoms = self
            .atoms
            .iter()
            .map(|a| SAtom { element: a.el.clone(), isotope: a.iso, charge: a.q, hydrogens: a.h, radical: a.rad, lambda: None })
            .collect();
        let mut bonds = Vec::new();
        for (a, l) in self.adj.iter().enumerate() {
            for &(b, o) in l {
                if a < b {
                    bonds.push(SBond { a, b, order: BondOrder::from_u8(o) });
                }
            }
        }
        Component { atoms, bonds, count: 1, ..Default::default() }
    }

    fn assign_stereo(&mut self, g: &MoleculeGraph, map: &[usize]) {
        let comp = self.component_of();
        let cip = Cip::new(&comp);
        let p = &g.parsed;
        let to_new = |pi: usize| -> Option<usize> { g.parser_to_graph[pi].map(|x| map[x]) };
        // ---- 四面体 (向きだけ集め、R/S は二重結合の E/Z が決まってから) ----
        let mut hands: HashMap<usize, Hand> = HashMap::new();
        let mut legacy: HashMap<usize, (Option<char>, usize)> = HashMap::new();
        for (pi, a) in p.atoms.iter().enumerate() {
            let (Some(ch), Some(gi)) = (a.chirality, g.parser_to_graph[pi]) else { continue };
            let me = map[gi];
            let mut order: Vec<Option<usize>> = Vec::new();
            let mut has_prev = false;
            for (k, &bi) in p.neighbor_order[pi].iter().enumerate() {
                let b = &p.bonds[bi];
                let other = if b.a == pi { b.b } else { b.a };
                if k == 0 && other < pi && b.ring_closure.is_none() {
                    has_prev = true;
                }
                order.push(to_new(other));
            }
            let mut flip = false;
            if order.len() == 3 {
                // H は書かれた位置 (先頭の原子なら最初)、孤立電子対はいつも 2 番目
                let lone_pair = a.explicit_h.unwrap_or(0) == 0;
                order.insert(usize::from(has_prev || lone_pair), None);
                // 環を閉じる 3 配位の P・As (`C[P@@]1CCO1`) は孤立電子対の位置が
                // 1 つずれる (molrs・RDKit と同じ読み方)
                let mine = || p.neighbor_order[pi].iter().map(|&bi| &p.bonds[bi]);
                flip = lone_pair
                    && !p.neighbor_order[pi].iter().any(|&bi| {
                        let b = &p.bonds[bi];
                        p.atoms[if b.a == pi { b.b } else { b.a }].symbol == "H"
                    })
                    && mine().filter(|b| b.ring_closure.is_some()).count() == 1
                    && !mine().any(|b| matches!(b.kind, BondKind::Double | BondKind::Triple | BondKind::Quadruple | BondKind::Aromatic));
            }
            if order.len() != 4 || order.iter().filter(|x| x.is_none()).count() > 1 {
                continue;
            }
            hands.insert(me, Hand { order, cw: (ch == Chirality::Clockwise) ^ flip });
            legacy.insert(me, (g.atoms[gi].chiral_tag, pi));
        }
        // ---- 二重結合 ----
        // 原子 x から見て隣 y が上 (+1) か下 (-1) か
        let mut up: HashMap<(usize, usize), i32> = HashMap::new();
        for b in &p.bonds {
            let s = match b.kind {
                BondKind::Up => 1,
                BondKind::Down => -1,
                _ => continue,
            };
            let (Some(x), Some(y)) = (to_new(b.a), to_new(b.b)) else {
                // 併合された明示の H: H の側だけが欠ける
                if let Some(x) = to_new(b.a) {
                    up.insert((x, usize::MAX), s);
                } else if let Some(y) = to_new(b.b) {
                    up.insert((y, usize::MAX), -s);
                }
                continue;
            };
            up.insert((x, y), s);
            up.insert((y, x), -s);
        }
        // 規則 1a と 2 では順位の決まらない二重結合: (形, RDKit 流の記述子)
        let mut open: HashMap<(usize, usize), (Plane, Option<char>)> = HashMap::new();
        for (bi, b) in g.bonds.iter().enumerate() {
            let o = g.kekule_bond_orders.get(bi).copied().unwrap_or(b.bond_order);
            if o != 2.0 || map[b.begin_idx] == usize::MAX || map[b.end_idx] == usize::MAX {
                continue;
            }
            let (x, y) = (map[b.begin_idx], map[b.end_idx]);
            let side = |c: usize, other: usize| -> Option<Option<i32>> {
                let mut nb: Vec<Option<usize>> = self.adj[c].iter().filter(|n| n.0 != other).map(|n| Some(n.0)).collect();
                if self.adj[c].iter().any(|n| n.0 != other && n.1 != 1) {
                    return None;
                }
                for _ in 0..self.atoms[c].h {
                    nb.push(None);
                }
                if nb.is_empty() || nb.len() > 2 {
                    return None;
                }
                let dir = |n: Option<usize>| up.get(&(c, n.unwrap_or(usize::MAX))).copied();
                let top = if nb.len() == 1 { nb[0] } else { cip.rank_neighbors(c, &nb).map(|r| r[0]).unwrap_or(Some(usize::MAX)) };
                if top == Some(usize::MAX) {
                    return Some(None);
                }
                let d = dir(top).or_else(|| nb.iter().find(|&&n| n != top).and_then(|&n| dir(n)).map(|d| -d));
                Some(d)
            };
            let legacy = b.stereo;
            let (Some(sx), Some(sy)) = (side(x, y), side(y, x)) else { continue };
            match (sx, sy) {
                (Some(p), Some(q)) => {
                    if legacy.is_some() || self.ring_size(x, y).is_none_or(|n| n >= 8) {
                        self.ez.insert(key(x, y), if p == q { 'Z' } else { 'E' });
                    }
                }
                _ => {
                    // (向きのわかる隣, もう一方の隣) と、その向き
                    let end = |c: usize, other: usize| -> Option<(Vec<Option<usize>>, i32)> {
                        let mut nb: Vec<Option<usize>> = self.adj[c].iter().filter(|n| n.0 != other).map(|n| Some(n.0)).collect();
                        nb.extend((0..self.atoms[c].h).map(|_| None));
                        let k = nb.iter().position(|n| up.contains_key(&(c, n.unwrap_or(usize::MAX))))?;
                        nb.swap(0, k);
                        let d = up[&(c, nb[0].unwrap_or(usize::MAX))];
                        Some((nb, d))
                    };
                    match (end(x, y), end(y, x)) {
                        (Some((nx, dx)), Some((ny, dy))) if legacy.is_some() || self.ring_size(x, y).is_none_or(|n| n >= 8) => {
                            open.insert(key(x, y), (Plane { ends: [(x, nx), (y, ny)], same: dx == dy }, legacy));
                        }
                        _ => {
                            if let Some(l) = legacy {
                                self.ez.insert(key(x, y), l);
                            }
                        }
                    }
                }
            }
        }
        let mut labeller = Labeller::new(&cip, self.ez.clone());
        if !open.is_empty() {
            labeller.set_planes(open.iter().map(|(k, v)| (*k, v.0.clone())).collect());
            for (&k, (_, legacy)) in &open {
                if let Some(z) = labeller.double_bond(k, &hands).or(*legacy) {
                    self.ez.insert(k, z);
                }
            }
        }
        for &me in hands.keys() {
            let c = labeller.centre(me, &hands);
            self.atoms[me].rs = match c {
                Centre::Label(c) => Some(c),
                _ => legacy[&me].0,
            };
            if c == Centre::Symmetric && self.atoms[me].rs.is_none() {
                if self.is_cage_head(me) { &mut self.idle } else { &mut self.loose }.push(legacy[&me].1);
            }
        }
    }

    /// 結合 x-y を含む最小の環の大きさ。
    /// 小さいかご (ビシクロ[1.1.1]ペンタン、アダマンタン) の橋頭か。3 本の橋がどれも 8 員環
    /// 以下に入っていれば、橋頭の向きは 1 通りしか作れない。
    fn is_cage_head(&self, a: usize) -> bool {
        self.adj[a].iter().filter(|&&(b, _)| self.ring_size(a, b).is_some_and(|n| n <= 8)).count() == 3
    }

    pub fn ring_size(&self, x: usize, y: usize) -> Option<usize> {
        let mut dist = vec![usize::MAX; self.atoms.len()];
        dist[x] = 0;
        let mut q = std::collections::VecDeque::from([x]);
        while let Some(u) = q.pop_front() {
            for &(v, _) in &self.adj[u] {
                if (u == x && v == y) || dist[v] != usize::MAX {
                    continue;
                }
                dist[v] = dist[u] + 1;
                if v == y {
                    return Some(dist[v] + 1);
                }
                q.push_back(v);
            }
        }
        None
    }

    fn find_rings(&mut self) {
        let n = self.atoms.len();
        // 橋でない結合 = 環の結合 (反復 DFS の lowlink)
        let mut disc = vec![usize::MAX; n];
        let mut low = vec![usize::MAX; n];
        let mut t = 0;
        for s in 0..n {
            if disc[s] != usize::MAX {
                continue;
            }
            let mut st: Vec<(usize, usize, usize)> = vec![(s, usize::MAX, 0)];
            disc[s] = t;
            low[s] = t;
            t += 1;
            while let Some(&mut (u, p, ref mut k)) = st.last_mut() {
                if *k < self.adj[u].len() {
                    let v = self.adj[u][*k].0;
                    *k += 1;
                    if v == p {
                        continue;
                    }
                    if disc[v] == usize::MAX {
                        disc[v] = t;
                        low[v] = t;
                        t += 1;
                        st.push((v, u, 0));
                    } else {
                        low[u] = low[u].min(disc[v]);
                    }
                } else {
                    st.pop();
                    if p != usize::MAX {
                        low[p] = low[p].min(low[u]);
                        if low[u] <= disc[p] {
                            self.ring_bond.insert(key(u, p));
                        }
                    }
                }
            }
        }
        // 後退辺も環の結合
        for a in 0..n {
            for &(b, _) in &self.adj[a] {
                if a < b && !self.ring_bond.contains(&(a, b)) {
                    // 橋かどうか: 片方の lowlink がもう片方の発見時刻より大きいときだけ橋
                    let (p, c) = if disc[a] < disc[b] { (a, b) } else { (b, a) };
                    if low[c] <= disc[p] {
                        self.ring_bond.insert((a, b));
                    }
                }
            }
        }
        let mut seen = vec![false; n];
        for s in 0..n {
            if seen[s] || !self.adj[s].iter().any(|x| self.ring_bond.contains(&key(s, x.0))) {
                continue;
            }
            let mut comp = vec![s];
            seen[s] = true;
            let mut i = 0;
            while i < comp.len() {
                let u = comp[i];
                for &(v, _) in &self.adj[u] {
                    if !seen[v] && self.ring_bond.contains(&key(u, v)) {
                        seen[v] = true;
                        comp.push(v);
                    }
                }
                i += 1;
            }
            comp.sort();
            for &a in &comp {
                self.sys_of[a] = Some(self.systems.len());
            }
            self.systems.push(comp);
        }
    }

    /// 芳香族の結合 (`atoms` の中) の二重結合の置き方のうち、`loc` で見て一番よいもの:
    /// 番号の続かない結合 (`1(9)`) が少なく、ロカントが小さい (P-31.1.4.2)。
    /// 二重結合を持つ原子は変えない。返すのは (書き換えた原子, 二重結合)。
    #[allow(clippy::type_complexity)]
    pub fn kekule<L: Ord + Clone>(&self, atoms: &[usize], loc: &dyn Fn(usize) -> L, gap: &dyn Fn(usize, usize) -> bool) -> (BTreeSet<usize>, BTreeSet<(usize, usize)>) {
        type Key<L> = (usize, Vec<L>, Vec<L>);
        struct Go<'g, L> {
            nb: &'g HashMap<usize, Vec<usize>>,
            loc: &'g dyn Fn(usize) -> L,
            gap: &'g dyn Fn(usize, usize) -> bool,
            budget: usize,
            cur: Vec<(usize, usize)>,
            best: Option<(Key<L>, Vec<(usize, usize)>)>,
        }
        impl<L: Ord + Clone> Go<'_, L> {
            /// `left`: 相手の決まっていない原子 (ロカント順)。
            fn go(&mut self, left: &[usize], gaps: usize) {
                if self.budget == 0 || self.best.as_ref().is_some_and(|b| gaps > b.0 .0) {
                    return;
                }
                self.budget -= 1;
                let Some(&first) = left.first() else {
                    let mut lo: Vec<L> = self.cur.iter().map(|&(a, b)| (self.loc)(a).min((self.loc)(b))).collect();
                    lo.sort();
                    let mut all = lo.clone();
                    all.extend(self.cur.iter().filter(|&&(a, b)| (self.gap)(a, b)).map(|&(a, b)| (self.loc)(a).max((self.loc)(b))));
                    all.sort();
                    let k = (gaps, lo, all);
                    if self.best.as_ref().is_none_or(|b| k < b.0) {
                        self.best = Some((k, self.cur.clone()));
                    }
                    return;
                };
                let free = |a: usize| -> Vec<usize> { self.nb[&a].iter().copied().filter(|b| left.contains(b)).collect() };
                // 相手が 1 つしかない原子を先に決める
                let u = left.iter().copied().find(|&a| free(a).len() <= 1).unwrap_or(first);
                let mut v = free(u);
                v.sort_by_key(|&b| ((self.gap)(u, b), (self.loc)(b)));
                for b in v {
                    let rest: Vec<usize> = left.iter().copied().filter(|&x| x != u && x != b).collect();
                    self.cur.push(key(u, b));
                    self.go(&rest, gaps + usize::from((self.gap)(u, b)));
                    self.cur.pop();
                }
            }
        }
        let mut todo: BTreeSet<usize> = atoms.iter().copied().filter(|&a| self.adj[a].iter().any(|&(b, o)| o == 2 && self.arom.contains(&key(a, b)))).collect();
        let set = todo.clone();
        let nb: HashMap<usize, Vec<usize>> = set.iter().map(|&a| (a, self.adj[a].iter().map(|x| x.0).filter(|&b| set.contains(&b) && self.arom.contains(&key(a, b))).collect())).collect();
        let (mut done, mut out) = (BTreeSet::new(), BTreeSet::new());
        while let Some(s) = todo.pop_first() {
            let mut c = vec![s];
            let mut i = 0;
            while i < c.len() {
                for &v in &nb[&c[i]] {
                    if todo.remove(&v) {
                        c.push(v);
                    }
                }
                i += 1;
            }
            c.sort_by_key(|&a| loc(a));
            let mut g = Go { nb: &nb, loc, gap, budget: 3000, cur: vec![], best: None };
            g.go(&c, 0);
            if let Some((_, b)) = g.best {
                done.extend(c);
                out.extend(b);
            }
        }
        (done, out)
    }

    /// 芳香族の二重結合を、原子の番号だけで決まる置き方にそろえる。
    fn settle_kekule(&mut self) {
        let all: Vec<usize> = (0..self.atoms.len()).collect();
        let (done, dbl) = self.kekule(&all, &|a| a, &|_, _| false);
        for &a in &done {
            for x in 0..self.adj[a].len() {
                let b = self.adj[a][x].0;
                if done.contains(&b) && self.arom.contains(&key(a, b)) {
                    self.adj[a][x].1 = if dbl.contains(&key(a, b)) { 2 } else { 1 };
                }
            }
        }
    }

    /// `rank`: 原子を並べる順。
    fn split(self, rank: &[(usize, usize)]) -> Vec<Mol> {
        let n = self.atoms.len();
        let mut seen = vec![false; n];
        let mut out = Vec::new();
        let mut starts: Vec<usize> = (0..n).collect();
        starts.sort_by_key(|&a| rank[a]);
        for s in starts {
            if seen[s] {
                continue;
            }
            let mut c = vec![s];
            seen[s] = true;
            let mut i = 0;
            while i < c.len() {
                for &(v, _) in &self.adj[c[i]] {
                    if !seen[v] {
                        seen[v] = true;
                        c.push(v);
                    }
                }
                i += 1;
            }
            c.sort_by_key(|&a| rank[a]);
            let idx: HashMap<usize, usize> = c.iter().enumerate().map(|(i, &a)| (a, i)).collect();
            let mut m = Mol {
                atoms: c.iter().map(|&a| self.atoms[a].clone()).collect(),
                adj: c.iter().map(|&a| self.adj[a].iter().map(|&(b, o)| (idx[&b], o)).collect()).collect(),
                sys_of: vec![None; c.len()],
                // 分子全体の分を最初の成分に持たせる
                idle: if out.is_empty() { self.idle.clone() } else { vec![] },
                loose: if out.is_empty() { self.loose.clone() } else { vec![] },
                ..Default::default()
            };
            for (&(a, b), &z) in &self.ez {
                if let (Some(&x), Some(&y)) = (idx.get(&a), idx.get(&b)) {
                    m.ez.insert(key(x, y), z);
                }
            }
            for l in &mut m.adj {
                l.sort();
            }
            m.arom = self.arom.iter().filter_map(|(a, b)| Some(key(*idx.get(a)?, *idx.get(b)?))).collect();
            m.settle_kekule();
            m.find_rings();
            out.push(m);
        }
        out
    }
}
