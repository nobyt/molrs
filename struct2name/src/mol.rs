//! 命名用の分子グラフ。molrs の `MoleculeGraph` から、Kekulé 形の結合次数・水素数・
//! CIP の立体記述子・環系をまとめて作る。

use std::collections::{BTreeSet, HashMap};

use molrs::graph::MoleculeGraph;
use molrs::smiles::{BondKind, Chirality};
use name2struct::structure::{Atom as SAtom, Bond as SBond, BondOrder, Component};
use name2struct::writers::cip::Cip;
use name2struct::writers::cip_stereo::{Centre, Hand, Labeller};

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
    /// 環系 (環の結合でつながった原子。スピロも 1 つの環系)。
    pub systems: Vec<Vec<usize>>,
    pub sys_of: Vec<Option<usize>>,
    /// `@` が書いてあっても立体中心でない橋頭 (SMILES の原子の番号)。[`Mol::is_cage_head`]
    pub idle: Vec<usize>,
}

pub fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// 標準の結合数 (λ を書かなくてよい結合数)。表にない元素は None。
pub fn std_valence(el: &str) -> Option<u8> {
    Some(match el {
        "B" | "Al" | "Ga" | "In" | "Tl" | "N" | "P" | "As" | "Sb" | "Bi" => 3,
        "C" | "Si" | "Ge" | "Sn" | "Pb" => 4,
        "O" | "S" | "Se" | "Te" => 2,
        "F" | "Cl" | "Br" | "I" | "H" => 1,
        _ => return None,
    })
}

impl Mol {
    pub fn order(&self, a: usize, b: usize) -> u8 {
        self.adj[a].iter().find(|x| x.0 == b).map_or(0, |x| x.1)
    }

    pub fn el(&self, a: usize) -> &str {
        &self.atoms[a].el
    }

    pub fn in_ring(&self, a: usize) -> bool {
        self.sys_of[a].is_some()
    }

    pub fn is_c(&self, a: usize) -> bool {
        self.atoms[a].el == "C"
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

    /// 母体名に λ が要る原子なら結合数。
    pub fn lambda(&self, a: usize) -> Option<i32> {
        let n = self.bonding_number(a);
        let std = std_valence(self.el(a))? as i32;
        (n != std).then_some(n)
    }

    /// 成分ごとに分ける。
    pub fn from_graph(g: &MoleculeGraph) -> Result<Vec<Mol>, NameError> {
        let mut back: Vec<Option<usize>> = vec![None; g.atoms.len()];
        for (pi, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = gi {
                back[*gi] = Some(pi);
            }
        }
        // 重原子と、普通でない H (同位体・電荷つき・H2 の片方) を原子として残す
        let keep: Vec<bool> = (0..g.atoms.len()).map(|i| g.atoms[i].symbol != "H" || back[i].is_some()).collect();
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
        for (bi, b) in g.bonds.iter().enumerate() {
            if keep[b.begin_idx] && keep[b.end_idx] {
                let (x, y) = (map[b.begin_idx], map[b.end_idx]);
                let o = g.kekule_bond_orders.get(bi).copied().unwrap_or(b.bond_order).round() as u8;
                adj[x].push((y, o));
                adj[y].push((x, o));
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
                let odd = matches!(a.el.as_str(), "B" | "Al" | "Si" | "Ge" | "Sn" | "Pb" | "As" | "Sb" | "P" | "S" | "Se" | "Te" | "Ga" | "In" | "Tl" | "Bi");
                // 水素の足りない C, N, O はラジカル (`…yl`, `…oxidanyl`)
                if matches!(a.el.as_str(), "C" | "N" | "O") && q == 0 && n < std as i32 && n > 0 {
                    a.rad = (std as i32 - n) as u8;
                    continue;
                }
                if !odd && ((n - std as i32) % 2 != 0 || n < std as i32) || n < 1 {
                    return Err(NameError::Unsupported(format!("radical or unusual valence on {}", a.el)));
                }
            }
        }
        let mut whole = Mol { sys_of: vec![None; atoms.len()], atoms, adj, ..Default::default() };
        whole.assign_stereo(g, &map);
        whole.find_rings();
        Ok(whole.split())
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
                    if let Some(l) = legacy {
                        self.ez.insert(key(x, y), l);
                    }
                }
            }
        }
        let labeller = Labeller::new(&cip, self.ez.clone());
        for &me in hands.keys() {
            let c = labeller.centre(me, &hands);
            self.atoms[me].rs = match c {
                Centre::Label(c) => Some(c),
                _ => legacy[&me].0,
            };
            if c == Centre::Symmetric && self.atoms[me].rs.is_none() && self.is_cage_head(me) {
                self.idle.push(legacy[&me].1);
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

    fn split(self) -> Vec<Mol> {
        let n = self.atoms.len();
        let mut seen = vec![false; n];
        let mut out = Vec::new();
        for s in 0..n {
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
            c.sort();
            let idx: HashMap<usize, usize> = c.iter().enumerate().map(|(i, &a)| (a, i)).collect();
            let mut m = Mol {
                atoms: c.iter().map(|&a| self.atoms[a].clone()).collect(),
                adj: c.iter().map(|&a| self.adj[a].iter().map(|&(b, o)| (idx[&b], o)).collect()).collect(),
                sys_of: vec![None; c.len()],
                // 分子全体の分を最初の成分に持たせる
                idle: if out.is_empty() { self.idle.clone() } else { vec![] },
                ..Default::default()
            };
            for (&(a, b), &z) in &self.ez {
                if let (Some(&x), Some(&y)) = (idx.get(&a), idx.get(&b)) {
                    m.ez.insert(key(x, y), z);
                }
            }
            m.find_rings();
            out.push(m);
        }
        out
    }
}
