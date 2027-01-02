//! 内部表現 → SMILES。
//!
//! 立体は「書いて確かめる」: いったん @ や / を仮に置いた SMILES を
//! molrs で読み直し、molrs の CIP 判定が名前の記述子と食い違う中心だけ
//! 反転する。CIP は中心どうしで依存し得るので、一致するまで繰り返す。

use std::cell::RefCell;
use std::collections::HashMap;

use molrs::graph::build_molecule_graph;

use crate::structure::{Atom, Bond, BondOrder, Component, StereoDescriptor, StereoMode, Structure};

use super::cip_stereo::{Hand, Labeller, Plane};
use super::WriteError;

const ORGANIC: &[&str] = &["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];

fn implicit_h(elem: &str, used: u8) -> Option<u8> {
    let vals: &[u8] = match elem {
        "B" => &[3],
        "C" => &[4],
        "N" => &[3],
        "O" => &[2],
        "P" => &[3, 5],
        "S" => &[2, 4, 6],
        "F" => &[1],
        "Cl" | "Br" | "I" => &[1, 3, 5, 7],
        _ => return None,
    };
    Some(vals.iter().find(|&&v| v >= used).map(|v| v - used).unwrap_or(0))
}

/// 立体の書き方の指定 (成分ごと)。
#[derive(Default, Clone)]
struct StereoMarks {
    /// 原子 → 反時計回り (@) なら false, 時計回り (@@) なら true。
    chiral: HashMap<usize, bool>,
    /// 結合 → '/' (false) / '\' (true)。向きは結合の a → b。
    dir: HashMap<usize, bool>,
}

struct Writer<'a> {
    c: &'a Component,
    adj: Vec<Vec<(usize, usize)>>,
    marks: &'a StereoMarks,
    out: String,
    /// 成分の原子 → SMILES 中の原子番号 (全成分通し)
    pos: Vec<usize>,
    next_pos: usize,
    children: Vec<Vec<(usize, usize)>>,
    ring_bonds: Vec<Vec<usize>>,
    order: Vec<usize>,
    ring_digit: HashMap<usize, usize>,
    free_digits: Vec<usize>,
    /// 木の親
    parent: Vec<usize>,
    /// SMILES に書いた隣の順 (None は角括弧の中の H)。@/@@ の向きを読むのに使う
    nbr: Vec<Vec<Option<usize>>>,
}

impl<'a> Writer<'a> {
    fn new(c: &'a Component, marks: &'a StereoMarks, start_pos: usize) -> Writer<'a> {
        let n = c.atoms.len();
        let mut adj = vec![vec![]; n];
        for (i, b) in c.bonds.iter().enumerate() {
            adj[b.a].push((b.b, i));
            adj[b.b].push((b.a, i));
        }
        Writer {
            c,
            adj,
            marks,
            out: String::new(),
            pos: vec![usize::MAX; n],
            next_pos: start_pos,
            children: vec![vec![]; n],
            ring_bonds: vec![vec![]; n],
            order: vec![usize::MAX; n],
            ring_digit: HashMap::new(),
            free_digits: (1..100).rev().collect(),
            parent: vec![usize::MAX; n],
            nbr: vec![vec![]; n],
        }
    }

    /// 深さ優先で木と環閉じ結合を決める (反復版)。
    fn plan(&mut self, root: usize, counter: &mut usize) {
        let start = *counter;
        let mut stack = vec![(root, usize::MAX)];
        let mut tree_bond = vec![usize::MAX; self.c.atoms.len()];
        while let Some((u, via)) = stack.pop() {
            if self.order[u] != usize::MAX {
                continue;
            }
            self.order[u] = *counter;
            *counter += 1;
            if via != usize::MAX {
                let b = self.c.bonds[via];
                let p = if b.a == u { b.b } else { b.a };
                self.children[p].push((u, via));
                self.parent[u] = p;
                tree_bond[u] = via;
            }
            let nb: Vec<(usize, usize)> = self.adj[u].clone();
            for &(v, bi) in nb.iter().rev() {
                if self.order[v] == usize::MAX {
                    stack.push((v, bi));
                }
            }
        }
        // この連結成分の結合だけ (1 つの成分に離れた部分がある `ferrocene`)
        for (bi, b) in self.c.bonds.iter().enumerate() {
            if self.order[b.a] < start || self.order[b.a] == usize::MAX {
                continue;
            }
            if tree_bond[b.a] != bi && tree_bond[b.b] != bi {
                self.ring_bonds[b.a].push(bi);
                self.ring_bonds[b.b].push(bi);
            }
        }
    }

    fn bond_sym(&self, bi: usize, from: usize) -> String {
        let b = self.c.bonds[bi];
        match b.order.as_u8() {
            2 => "=".into(),
            3 => "#".into(),
            4 => "$".into(),
            _ => match self.marks.dir.get(&bi) {
                Some(&d) => {
                    let d = if from == b.a { d } else { !d };
                    if d { "\\".into() } else { "/".into() }
                }
                None => String::new(),
            },
        }
    }

    fn atom_text(&self, i: usize) -> String {
        let a: &Atom = &self.c.atoms[i];
        let used: u8 = self.adj[i].iter().map(|&(_, bi)| self.c.bonds[bi].order.as_u8()).sum();
        let chir = self.marks.chiral.get(&i);
        let organic = ORGANIC.contains(&a.element.as_str());
        let plain = organic
            && a.charge == 0
            && a.isotope.is_none()
            && a.radical == 0
            && chir.is_none()
            && implicit_h(&a.element, used) == Some(a.hydrogens);
        if plain {
            return a.element.clone();
        }
        let mut s = String::from("[");
        if let Some(iso) = a.isotope {
            s.push_str(&iso.to_string());
        }
        s.push_str(&a.element);
        if let Some(&cw) = chir {
            s.push_str(if cw { "@@" } else { "@" });
        }
        if a.hydrogens > 0 {
            s.push('H');
            if a.hydrogens > 1 {
                s.push_str(&a.hydrogens.to_string());
            }
        }
        match a.charge {
            0 => {}
            1 => s.push('+'),
            -1 => s.push('-'),
            q if q > 0 => s.push_str(&format!("+{q}")),
            q => s.push_str(&format!("-{}", -q)),
        }
        s.push(']');
        s
    }

    fn emit(&mut self, u: usize) {
        self.pos[u] = self.next_pos;
        self.next_pos += 1;
        let t = self.atom_text(u);
        self.out.push_str(&t);
        if self.parent[u] != usize::MAX {
            self.nbr[u].push(Some(self.parent[u]));
        }
        if self.c.atoms[u].hydrogens > 0 && t.starts_with('[') {
            self.nbr[u].push(None);
        }
        // 環閉じ
        let mut rbs = self.ring_bonds[u].clone();
        rbs.sort_by_key(|&bi| {
            let b = self.c.bonds[bi];
            let v = if b.a == u { b.b } else { b.a };
            self.order[v]
        });
        for bi in rbs {
            let b = self.c.bonds[bi];
            let v = if b.a == u { b.b } else { b.a };
            self.nbr[u].push(Some(v));
            if self.order[v] > self.order[u] {
                let d = self.free_digits.pop().unwrap_or(99);
                let sym = self.bond_sym(bi, u);
                self.out.push_str(&sym);
                self.out.push_str(&digit(d));
                self.ring_digit.insert(bi, d);
            } else if let Some(d) = self.ring_digit.remove(&bi) {
                self.out.push_str(&digit(d));
                self.free_digits.push(d);
                self.free_digits.sort_by(|a, b| b.cmp(a));
            }
        }
        let kids = self.children[u].clone();
        let n = kids.len();
        for &(v, _) in &kids {
            self.nbr[u].push(Some(v));
        }
        // 3 配位の中心 (P・As・スルフィニル): 孤立電子対は 2 番目に置く (SMILES の先頭の原子でも)。
        // ただし環を 1 つ閉じる中心で多重結合がなければ、molrs・RDKit の読み方では向きが逆になる
        if self.nbr[u].len() == 3 && self.c.atoms[u].hydrogens == 0 && self.marks.chiral.contains_key(&u) {
            self.nbr[u].insert(1, None);
            if self.ring_bonds[u].len() == 1 && self.adj[u].iter().all(|&(_, bi)| self.c.bonds[bi].order.as_u8() == 1) {
                self.nbr[u].swap(1, 2);
            }
        }
        for (k, (v, bi)) in kids.into_iter().enumerate() {
            let sym = self.bond_sym(bi, u);
            if k + 1 < n {
                self.out.push('(');
                self.out.push_str(&sym);
                self.emit(v);
                self.out.push(')');
            } else {
                self.out.push_str(&sym);
                self.emit(v);
            }
        }
    }

    fn write_full(mut self) -> (String, Vec<usize>, usize, Vec<Vec<Option<usize>>>) {
        let mut counter = 0;
        let mut first = true;
        for root in 0..self.c.atoms.len() {
            if self.order[root] != usize::MAX {
                continue;
            }
            self.plan(root, &mut counter);
            if !first {
                self.out.push('.');
            }
            first = false;
            self.emit(root);
        }
        (self.out, self.pos, self.next_pos, self.nbr)
    }
}

fn digit(d: usize) -> String {
    if d < 10 {
        d.to_string()
    } else {
        format!("%{d}")
    }
}

/// 立体なしでよければ、成分を 1 回書くだけ。
fn write_all(s: &Structure, marks: &[StereoMarks]) -> (String, Vec<Vec<usize>>) {
    let (a, b, _) = write_all_full(s, marks);
    (a, b)
}

type NbrOrder = Vec<Vec<Option<usize>>>;

fn write_all_full(s: &Structure, marks: &[StereoMarks]) -> (String, Vec<Vec<usize>>, Vec<NbrOrder>) {
    let mut parts = Vec::new();
    let mut maps = Vec::new();
    let mut nbrs = Vec::new();
    let mut next = 0;
    for (ci, c) in s.components.iter().enumerate() {
        for k in 0..c.count.max(1) {
            let (smi, pos, nx, nb) = Writer::new(c, &marks[ci], next).write_full();
            next = nx;
            if k == 0 {
                maps.push(pos);
                nbrs.push(nb);
            }
            parts.push(smi);
        }
    }
    (parts.join("."), maps, nbrs)
}

/// 書いた @/@@ の向き: 隣を `want` の順に並べたときの手 (+1 / -1)。
fn handedness(order: &[Option<usize>], cw: bool, want: &[Option<usize>; 4]) -> Option<i32> {
    if order.len() != 4 {
        return None;
    }
    let idx: Vec<usize> = want.iter().map(|w| order.iter().position(|o| o == w)).collect::<Option<_>>()?;
    let mut inv = 0;
    for i in 0..4 {
        for j in i + 1..4 {
            if idx[i] > idx[j] {
                inv += 1;
            }
        }
    }
    let base = if cw { -1 } else { 1 };
    Some(if inv % 2 == 0 { base } else { -base })
}

/// 成分の中の最短経路 (`skip` の原子と、直接の結合 a-b (avoid_edge) を通らない)。
fn shortest_path(c: &Component, from: usize, to: usize, skip: &[usize], avoid_edge: bool) -> Option<Vec<usize>> {
    let n = c.atoms.len();
    let mut prev = vec![usize::MAX; n];
    let mut seen = vec![false; n];
    seen[from] = true;
    let mut q = std::collections::VecDeque::from([from]);
    while let Some(u) = q.pop_front() {
        if u == to {
            let mut p = vec![to];
            let mut x = to;
            while x != from {
                x = prev[x];
                p.push(x);
            }
            p.reverse();
            return Some(p);
        }
        for b in &c.bonds {
            let v = if b.a == u { b.b } else if b.b == u { b.a } else { continue };
            if seen[v] || skip.contains(&v) || (avoid_edge && ((u == from && v == to) || (u == to && v == from))) {
                continue;
            }
            seen[v] = true;
            prev[v] = u;
            q.push_back(v);
        }
    }
    None
}

/// 記述子のある二重結合: (a, b, a 側の印の結合, b 側の印の結合, E/Z)
type Marked = (usize, usize, usize, usize, char);

/// 結合 `bi` の、`x` でないほうの原子。
fn far_end(c: &Component, bi: usize, x: usize) -> usize {
    if c.bonds[bi].a == x { c.bonds[bi].b } else { c.bonds[bi].a }
}

/// 二重結合の端 x の、印の付いた隣 p を先頭にした隣 (None は H)。
fn end_order(c: &Component, x: usize, partner: usize, p: usize) -> Vec<Option<usize>> {
    let mut nb: Vec<Option<usize>> = c.bonds.iter().filter(|b| (b.a == x || b.b == x) && b.a != partner && b.b != partner).map(|b| Some(if b.a == x { b.b } else { b.a })).collect();
    nb.extend((0..c.atoms[x].hydrogens).map(|_| None));
    if let Some(k) = nb.iter().position(|n| *n == Some(p)) {
        nb.swap(0, k);
    }
    nb
}

/// 規則 1a と 2 で、2 つの印の隣が同じ側にあるか。順位が決まらなければ None。
fn marks_same(c: &Component, cip: &super::cip::Cip, &(a, b, ba, bb, want): &Marked) -> Option<bool> {
    let top = |x: usize, partner: usize, bi: usize| -> Option<bool> {
        let nb = end_order(c, x, partner, far_end(c, bi, x));
        match nb.len() {
            1 => Some(true),
            2 => Some(cip.rank_neighbors(x, &nb)?[0] == nb[0]),
            _ => None,
        }
    };
    Some((want == 'Z') ^ !top(a, b, ba)? ^ !top(b, a, bb)?)
}

/// 二重結合の印 (結合 → 向き) を XOR の連立として解く。`same`: 2 つの印の隣が同じ側にあるか。
/// 矛盾すれば None。
///
/// 向き d は結合の a 端から見て書く (`bond_sym`: a→b に `\` なら d = true)。原子 x から見て
/// 隣 y が「上」にあるのは d XOR (x == 結合の a)。
fn solve_dirs(c: &Component, dbs: &[Marked], same: &[bool], marks: &StereoMarks) -> Option<Vec<(usize, bool)>> {
    if dbs.is_empty() {
        return None;
    }
    let is_a = |bi: usize, x: usize| c.bonds[bi].a == x;
    // 条件 (結合 i, 結合 j, d_i XOR d_j)
    let mut cons: Vec<(usize, usize, bool)> = vec![];
    let mut ends: Vec<usize> = vec![];
    for (&(a, b, ba, bb, _), &same) in dbs.iter().zip(same) {
        cons.push((ba, bb, !same ^ is_a(ba, a) ^ is_a(bb, b)));
        ends.push(a);
        ends.push(b);
    }
    // 二重結合の端に印が 2 つあれば反対側
    ends.sort();
    ends.dedup();
    for &x in &ends {
        let mut m: Vec<usize> = marks.dir.keys().copied().filter(|&bi| c.bonds[bi].a == x || c.bonds[bi].b == x).collect();
        m.sort();
        for w in m.windows(2) {
            cons.push((w[0], w[1], true ^ is_a(w[0], x) ^ is_a(w[1], x)));
        }
    }
    // 偶奇つきの塗り分け
    let mut vars: Vec<usize> = marks.dir.keys().copied().collect();
    vars.sort();
    let mut val: std::collections::HashMap<usize, bool> = std::collections::HashMap::new();
    for &v0 in &vars {
        if val.contains_key(&v0) {
            continue;
        }
        val.insert(v0, marks.dir[&v0]);
        let mut st = vec![v0];
        while let Some(u) = st.pop() {
            let du = val[&u];
            for &(i, j, x) in &cons {
                let w = if i == u { j } else if j == u { i } else { continue };
                let dw = du ^ x;
                match val.get(&w) {
                    Some(&e) if e != dw => return None,
                    Some(_) => {}
                    None => {
                        val.insert(w, dw);
                        st.push(w);
                    }
                }
            }
        }
    }
    Some(val.into_iter().collect())
}

/// 成分の立体中心の向き。
fn hands_of(c: &Component, nbr: &NbrOrder, marks: &StereoMarks) -> HashMap<usize, Hand> {
    let ok = |a: usize| nbr[a].len() == 4 && c.atoms[a].hydrogens <= 1;
    marks.chiral.iter().filter(|x| ok(*x.0)).map(|(&a, &cw)| (a, Hand { order: nbr[a].clone(), cw })).collect()
}

/// 名前に書かれた二重結合の E/Z。
fn ez_of(c: &Component) -> HashMap<(usize, usize), char> {
    let f = |d: &StereoDescriptor| match d {
        StereoDescriptor::DoubleBond { a, b, cip, .. } => Some(((*a.min(b), *a.max(b)), *cip)),
        _ => None,
    };
    c.stereo.iter().filter_map(f).collect()
}

/// 書いた @/@@ と自前の CIP 順位からの R/S (擬似不斉も大文字で)。決められなければ None。
fn own_label(c: &Component, lab: &Labeller, atom: usize, nbr: &NbrOrder, marks: &StereoMarks) -> Option<char> {
    lab.label(atom, &hands_of(c, nbr, marks)).map(|l| l.to_ascii_uppercase())
}

/// 総当たりで向きを探す、互いに依存する中心の数の上限。
const MAX_COUPLED: usize = 8;

/// 立体中心の印を、記述子に合うように決める。
///
/// 規則 1a・2 で順位の決まる中心は単独で決まる。ほかの中心の立体に依存する中心
/// (擬似不斉、イノシトール) は、合わないものを順に反転し、それで決まらなければ総当たりする。
/// どの組み合わせも合わなければ `marks` を変えない。
fn solve_centres(c: &Component, lab: &Labeller, nbr: &NbrOrder, marks: &mut StereoMarks) {
    let mut coupled: Vec<(usize, char)> = vec![];
    let mut hands = hands_of(c, nbr, marks);
    for d in &c.stereo {
        let StereoDescriptor::Tetrahedral { atom, cip: want, .. } = d else { continue };
        let Some(h) = hands.get_mut(atom) else { continue };
        match lab.plain_label(*atom, h) {
            Some(l) => h.cw ^= l != want.to_ascii_uppercase(),
            None => coupled.push((*atom, *want)),
        }
    }
    if coupled.is_empty() {
        marks.chiral.extend(hands.into_iter().map(|(a, h)| (a, h.cw)));
        return;
    }
    // 大文字の中心が決まってから小文字の中心が決まる
    coupled.sort_by_key(|x| x.1.is_ascii_lowercase());
    // ほかの中心の向きは変えないので、互いに依存する中心の向きだけで決まる
    let known: RefCell<HashMap<(usize, Vec<bool>), Option<char>>> = RefCell::default();
    let label = |hands: &HashMap<usize, Hand>, a: usize| {
        let k = (a, coupled.iter().map(|x| hands[&x.0].cw).collect());
        *known.borrow_mut().entry(k).or_insert_with(|| lab.label(a, hands))
    };
    // 大文字・小文字も合うのが正しいが、古い名前は擬似不斉も大文字で書く
    let fits = |hands: &HashMap<usize, Hand>, exact: bool| {
        coupled.iter().all(|&(a, w)| label(hands, a).is_some_and(|l| if exact { l == w } else { l.eq_ignore_ascii_case(&w) }))
    };
    let start = hands.clone();
    let mut found = false;
    for _ in 0..=coupled.len() {
        if fits(&hands, true) {
            found = true;
            break;
        }
        for &(a, w) in &coupled {
            if label(&hands, a).is_some_and(|l| !l.eq_ignore_ascii_case(&w)) {
                hands.get_mut(&a).unwrap().cw ^= true;
            }
        }
    }
    if !found && coupled.len() <= MAX_COUPLED {
        'search: for exact in [true, false] {
            for bits in 0u32..1 << coupled.len() {
                hands = start.clone();
                for (i, &(a, _)) in coupled.iter().enumerate() {
                    hands.get_mut(&a).unwrap().cw = bits >> i & 1 == 1;
                }
                if fits(&hands, exact) {
                    found = true;
                    break 'search;
                }
            }
        }
    }
    if found {
        for (a, h) in hands {
            marks.chiral.insert(a, h.cw);
        }
    }
}

/// 規則 3〜5 でしか順位の決まらない二重結合と、互いに依存する立体中心を一緒に決める。
/// すべての記述子が合えば、印を書いて true。合わなければ何も変えない。
fn solve_planes(c: &Component, cip: &super::cip::Cip, lab: &mut Labeller, nbr: &NbrOrder, marks: &mut StereoMarks, dbs: &[Marked]) -> bool {
    let mut same: Vec<Option<bool>> = dbs.iter().map(|d| marks_same(c, cip, d)).collect();
    let key = |i: usize| (dbs[i].0.min(dbs[i].1), dbs[i].0.max(dbs[i].1));
    let open: Vec<usize> = (0..dbs.len()).filter(|&i| same[i].is_none()).collect();
    let end = |x: usize, y: usize, bi: usize| (x, end_order(c, x, y, far_end(c, bi, x)));
    let planes: HashMap<(usize, usize), Plane> = open
        .iter()
        .map(|&i| {
            let (a, b, ba, bb, _) = dbs[i];
            (key(i), Plane { ends: [end(a, b, ba), end(b, a, bb)], same: true })
        })
        .collect();
    if open.is_empty() || planes.values().any(|p| p.ends.iter().any(|e| e.1.len() > 2)) {
        return false;
    }
    let mut on: Vec<bool> = vec![true; open.len()];
    let mut hands = hands_of(c, nbr, marks);
    let centres: Vec<(usize, char)> = c
        .stereo
        .iter()
        .filter_map(|d| match d {
            StereoDescriptor::Tetrahedral { atom, cip, .. } if hands.get(atom).is_some_and(|h| lab.plain_label(*atom, h).is_none()) => Some((*atom, cip.to_ascii_uppercase())),
            _ => None,
        })
        .collect();
    lab.set_planes(planes);
    // 合わないものを順に反転し、それで決まらなければ総当たりする
    let n = open.len() + centres.len();
    let mut found = false;
    for _ in 0..=n {
        let mut bad = 0;
        for (j, &i) in open.iter().enumerate() {
            match lab.double_bond(key(i), &hands) {
                Some(z) if z == dbs[i].4 => {}
                Some(_) => {
                    lab.flip_plane(key(i));
                    on[j] ^= true;
                    bad += 1;
                }
                None => bad += 1,
            }
        }
        for &(a, w) in &centres {
            match lab.label(a, &hands) {
                Some(l) if l.to_ascii_uppercase() == w => {}
                Some(_) => {
                    hands.get_mut(&a).unwrap().cw ^= true;
                    bad += 1;
                }
                None => bad += 1,
            }
        }
        if bad == 0 {
            found = true;
            break;
        }
    }
    if !found && n <= MAX_COUPLED {
        for bits in 0u32..1 << n {
            for (j, &i) in open.iter().enumerate() {
                if on[j] != (bits >> j & 1 == 1) {
                    lab.flip_plane(key(i));
                    on[j] ^= true;
                }
            }
            for (j, &(a, _)) in centres.iter().enumerate() {
                hands.get_mut(&a).unwrap().cw = bits >> (open.len() + j) & 1 == 1;
            }
            found = open.iter().all(|&i| lab.double_bond(key(i), &hands) == Some(dbs[i].4)) && centres.iter().all(|&(a, w)| lab.label(a, &hands).is_some_and(|l| l.to_ascii_uppercase() == w));
            if found {
                break;
            }
        }
    }
    if found {
        for (j, &i) in open.iter().enumerate() {
            same[i] = Some(on[j]);
        }
        let same: Vec<bool> = same.into_iter().flatten().collect();
        if let Some(sol) = solve_dirs(c, dbs, &same, marks) {
            marks.dir.extend(sol);
            marks.chiral.extend(centres.iter().map(|x| (x.0, hands[&x.0].cw)));
            return true;
        }
    }
    lab.clear_planes(ez_of(c));
    false
}

/// 環の cis/trans を満たすか (満たさなければ b を反転すればよい)。判定できなければ None。
fn ring_relative_ok(c: &Component, a: usize, b: usize, cis: bool, nbr: &NbrOrder, marks: &StereoMarks) -> Option<bool> {
    let p = shortest_path(c, a, b, &[], true).or_else(|| shortest_path(c, a, b, &[], false))?;
    let interior: Vec<usize> = p[1..p.len() - 1].to_vec();
    let q = shortest_path(c, b, a, &interior, p.len() == 2)?;
    if q.len() < 2 || p.len() < 2 {
        return None;
    }
    let (prev_a, next_a) = (q[q.len() - 2], p[1]);
    let (prev_b, next_b) = (p[p.len() - 2], q[1]);
    let side = |x: usize, pv: usize, nx: usize| -> Option<i32> {
        let others: Vec<Option<usize>> = nbr[x].iter().copied().filter(|o| *o != Some(pv) && *o != Some(nx)).collect();
        // 重原子の置換基 + H
        let (s, other) = match others.as_slice() {
            [Some(s), None] | [None, Some(s)] => (Some(*s), None),
            _ => return None,
        };
        handedness(&nbr[x], *marks.chiral.get(&x)?, &[Some(pv), Some(nx), s, other])
    };
    let (ha, hb) = (side(a, prev_a, next_a)?, side(b, prev_b, next_b)?);
    Some((ha == hb) == cis)
}

/// 原子 `x` の H を 1 つ、原子として書く。
fn show_h(c: &mut Component, x: usize) {
    c.atoms[x].hydrogens -= 1;
    c.atoms.push(Atom { element: "H".into(), isotope: None, charge: 0, hydrogens: 0, radical: 0, lambda: None });
    c.bonds.push(Bond { a: x, b: c.atoms.len() - 1, order: BondOrder::Single });
}

/// 二重結合の向きを示す隣が H しかない端 (`(1E)-ethanimidamide` の N) の H を原子にする。
fn show_imine_h(s: &Structure) -> Option<Structure> {
    let mut t: Option<Structure> = None;
    for (ci, c) in s.components.iter().enumerate() {
        let mut ends: Vec<usize> = c.stereo.iter().filter_map(|d| if let StereoDescriptor::DoubleBond { a, b, .. } = d { Some([*a, *b]) } else { None }).flatten().collect();
        ends.sort();
        ends.dedup();
        ends.retain(|&x| c.atoms[x].hydrogens == 1 && !c.bonds.iter().any(|b| b.order.as_u8() == 1 && (b.a == x || b.b == x)));
        for x in ends {
            show_h(&mut t.get_or_insert_with(|| s.clone()).components[ci], x);
        }
    }
    t
}

/// 内部表現を SMILES にする。立体が表せなかったものは warnings に入る。
pub fn to_smiles(s: &Structure) -> Result<(String, Vec<String>), WriteError> {
    let shown = show_imine_h(s);
    let s = shown.as_ref().unwrap_or(s);
    let mut warnings = Vec::new();
    let mut marks: Vec<StereoMarks> = vec![StereoMarks::default(); s.components.len()];
    // 反転させる結合 (二重結合の記述子ごと)
    let mut flip_bond: Vec<Vec<Option<usize>>> = vec![];
    let mut marked: Vec<Vec<Marked>> = vec![];
    for (ci, c) in s.components.iter().enumerate() {
        let mut fb = vec![];
        // 記述子のある二重結合の原子 (共役ジエンの間の単結合を両方で使うため)
        let db_atoms: Vec<usize> = c
            .stereo
            .iter()
            .flat_map(|d| match d {
                StereoDescriptor::DoubleBond { a, b, .. } => vec![*a, *b],
                _ => vec![],
            })
            .collect();
        // 二重結合ごとの印の結合の組 (反転させる結合を後で選ぶ)
        let mut sides: Vec<Option<(usize, usize)>> = vec![];
        for d in &c.stereo {
            match d {
                StereoDescriptor::Tetrahedral { atom, mode, .. } => {
                    match mode {
                        // rac-(3S,4R): 相対配置として片方の鏡像で書く (PubChem の構造も片方で描く)
                        StereoMode::Racemic => {
                            warnings.push("racemic configuration written as one enantiomer".into());
                            marks[ci].chiral.insert(*atom, false);
                        }
                        StereoMode::Relative => {
                            warnings.push("relative configuration written as absolute".into());
                            marks[ci].chiral.insert(*atom, false);
                        }
                        StereoMode::Absolute => {
                            marks[ci].chiral.insert(*atom, false);
                        }
                    }
                    fb.push(None);
                }
                StereoDescriptor::DoubleBond { a, b, .. } => {
                    let pick = |x: usize, y: usize| -> Option<usize> {
                        c.bonds
                            .iter()
                            .enumerate()
                            .filter(|(_, bd)| bd.order.as_u8() == 1 && (bd.a == x || bd.b == x) && bd.a != y && bd.b != y)
                            .map(|(i, _)| i)
                            // 共役ジエンでは間の単結合の印を両方の二重結合で使う。同じ原子に
                            // 印を 2 つ付けると食い違いうる (`C(/C=C\\C(=C/C)/C)O`)
                            .min_by_key(|&i| {
                                let o = if c.bonds[i].a == x { c.bonds[i].b } else { c.bonds[i].a };
                                (c.atoms[o].element != "H" || c.atoms[o].isotope.is_some(), !marks[ci].dir.contains_key(&i), !db_atoms.contains(&o))
                            })
                    };
                    let (Some(ba), Some(bb)) = (pick(*a, *b), pick(*b, *a)) else {
                        warnings.push("double bond stereo: no substituent to mark".into());
                        fb.push(None);
                        sides.push(None);
                        continue;
                    };
                    marks[ci].dir.entry(ba).or_insert(false);
                    marks[ci].dir.entry(bb).or_insert(false);
                    sides.push(Some((ba, bb)));
                    fb.push(Some(bb));
                    continue;
                }
                StereoDescriptor::RingRelative { a, b, .. } => {
                    warnings.push("ring cis/trans (relative configuration) written as absolute".into());
                    marks[ci].chiral.entry(*a).or_insert(false);
                    marks[ci].chiral.entry(*b).or_insert(false);
                    fb.push(None);
                }
                StereoDescriptor::Spatial { atom, .. } => {
                    marks[ci].chiral.entry(*atom).or_insert(false);
                    fb.push(None);
                }
                StereoDescriptor::Unresolved { text, reason } => {
                    warnings.push(format!("stereo descriptor {text} not applied: {reason}"));
                    fb.push(None);
                }
            }
        }
        // 反転させるのは、ほかの二重結合と共有しない側の印
        let used = |bi: usize| sides.iter().flatten().filter(|&&(x, y)| x == bi || y == bi).count();
        let mut k = 0;
        for (j, d) in c.stereo.iter().enumerate() {
            if let StereoDescriptor::DoubleBond { .. } = d {
                if fb[j].is_some() {
                    let (ba, bb) = sides[k].unwrap();
                    fb[j] = Some(if used(bb) == 1 { bb } else if used(ba) == 1 { ba } else { bb });
                }
                k += 1;
            }
        }
        // 自前の CIP で決まる二重結合は、印を連立の XOR 条件として解く (反転のくり返しでは
        // 共役系・環で収束しない)。解いたものは後の反転の対象から外す
        let cip = super::cip::Cip::new(c);
        let dbs: Vec<Marked> = c
            .stereo
            .iter()
            .filter_map(|d| match d {
                StereoDescriptor::DoubleBond { a, b, cip, .. } => Some((*a, *b, *cip)),
                _ => None,
            })
            .zip(sides.iter())
            .filter_map(|((a, b, w), sd)| sd.map(|(ba, bb)| (a, b, ba, bb, w)))
            .collect();
        let same: Option<Vec<bool>> = dbs.iter().map(|d| marks_same(c, &cip, d)).collect();
        let known = same.is_some() && !dbs.is_empty();
        let sol = same.and_then(|x| solve_dirs(c, &dbs, &x, &marks[ci]));
        // 奇数個の Z が環をなす共役系 (`(1Z,3Z,5Z,7Z,9Z)-cyclodeca-1,3,5,7,9-pentaene`) は、間の単結合だけでは
        // 書けない。1 か所の両端の H を原子にして、そこに印を付ける
        if known && sol.is_none() {
            let h = |x: usize| c.atoms[x].hydrogens == 1;
            if let Some(b) = (0..c.bonds.len()).filter(|&bi| used(bi) > 1).map(|bi| c.bonds[bi]).find(|b| h(b.a) && h(b.b)) {
                let mut t = s.clone();
                show_h(&mut t.components[ci], b.a);
                show_h(&mut t.components[ci], b.b);
                return to_smiles(&t);
            }
        }
        if let Some(sol) = sol {
            for (bi, d) in sol {
                marks[ci].dir.insert(bi, d);
            }
            for (j, d) in c.stereo.iter().enumerate() {
                if matches!(d, StereoDescriptor::DoubleBond { .. }) {
                    fb[j] = None;
                }
            }
        }
        flip_bond.push(fb);
        marked.push(dbs);
    }
    let has_stereo = marks.iter().any(|m| !m.chiral.is_empty() || !m.dir.is_empty());
    if !has_stereo {
        return Ok((write_all(s, &marks).0, warnings));
    }
    let (_, _, nbrs) = write_all_full(s, &marks);
    let cips: Vec<super::cip::Cip> = s.components.iter().map(super::cip::Cip::new).collect();
    let mut labs: Vec<Labeller> = s.components.iter().zip(&cips).map(|(c, cip)| Labeller::new(cip, ez_of(c))).collect();
    for (ci, c) in s.components.iter().enumerate() {
        solve_centres(c, &labs[ci], &nbrs[ci], &mut marks[ci]);
        if solve_planes(c, &cips[ci], &mut labs[ci], &nbrs[ci], &mut marks[ci], &marked[ci]) {
            for (j, d) in c.stereo.iter().enumerate() {
                if matches!(d, StereoDescriptor::DoubleBond { .. }) {
                    flip_bond[ci][j] = None;
                }
            }
        }
    }
    for _ in 0..12 {
        // 環の cis/trans: CIP によらず、書いた @/@@ の向きで b を合わせる
        let (_, _, nbrs) = write_all_full(s, &marks);
        for (ci, c) in s.components.iter().enumerate() {
            for d in &c.stereo {
                if let StereoDescriptor::RingRelative { a, b, cis } = d {
                    if ring_relative_ok(c, *a, *b, *cis, &nbrs[ci], &marks[ci]) == Some(false) {
                        if let Some(e) = marks[ci].chiral.get_mut(b) {
                            *e = !*e;
                        }
                    }
                }
                // 固定された空間配置: 書いた隣の順で同じ手になるように
                if let StereoDescriptor::Spatial { atom, nbrs: want, cw } = d {
                    let Some(&now) = marks[ci].chiral.get(atom) else { continue };
                    let target = if *cw { -1 } else { 1 };
                    if handedness(&nbrs[ci][*atom], now, want).is_some_and(|h| h != target) {
                        marks[ci].chiral.insert(*atom, !now);
                    }
                }
            }
        }
        let (smi, maps, nbrs) = write_all_full(s, &marks);
        let g = build_molecule_graph(&smi).map_err(|e| WriteError::Invalid(format!("{smi}: {e}")))?;
        let mut changed = false;
        let mut unmatched = vec![];
        for (ci, c) in s.components.iter().enumerate() {
            for (k, d) in c.stereo.iter().enumerate() {
                match d {
                    StereoDescriptor::Tetrahedral { atom, cip, .. } => {
                        let Some(gi) = g.parser_to_graph.get(maps[ci][*atom]).copied().flatten() else { continue };
                        let want = cip.to_ascii_uppercase();
                        // 自前の CIP (階層的な有向グラフ) で決まればそれを使う。R/S (大文字) だけ
                        if cip.is_ascii_uppercase() || cip.is_ascii_lowercase() {
                            if let Some(mine) = own_label(c, &labs[ci], *atom, &nbrs[ci], &marks[ci]) {
                                if mine != want {
                                    if let Some(e) = marks[ci].chiral.get_mut(atom) {
                                        *e = !*e;
                                        changed = true;
                                    }
                                }
                                continue;
                            }
                        }
                        match g.atoms[gi].chiral_tag {
                            Some(t) if t == want => {}
                            Some(_) => {
                                let e = marks[ci].chiral.get_mut(atom).unwrap();
                                *e = !*e;
                                changed = true;
                            }
                            None => {
                                unmatched.push(format!("atom {atom} is not a stereocentre for {cip}"));
                                // 立体中心でない原子の @ は書かない (`[C@H2]`)
                                if marks[ci].chiral.remove(atom).is_some() {
                                    changed = true;
                                }
                            }
                        }
                    }
                    StereoDescriptor::DoubleBond { a, b, cip, .. } => {
                        let Some(fbi) = flip_bond[ci][k] else { continue };
                        let ga = g.parser_to_graph.get(maps[ci][*a]).copied().flatten();
                        let gb = g.parser_to_graph.get(maps[ci][*b]).copied().flatten();
                        let (Some(ga), Some(gb)) = (ga, gb) else { continue };
                        let bond = g.bonds.iter().find(|x| (x.begin_idx == ga && x.end_idx == gb) || (x.begin_idx == gb && x.end_idx == ga));
                        match bond.and_then(|x| x.stereo) {
                            Some(t) if t == *cip => {}
                            Some(_) => {
                                let e = marks[ci].dir.get_mut(&fbi).unwrap();
                                *e = !*e;
                                changed = true;
                            }
                            None => unmatched.push(format!("double bond {a}-{b} is not stereogenic for {cip}")),
                        }
                    }
                    _ => {}
                }
            }
        }
        if !changed {
            for u in unmatched {
                warnings.push(u.clone());
            }
            // 相対配置だけ (`trans-`) の成分は、最初の中心が R になる鏡像を書く (OPSIN と同じ。rel-(1R,2R))
            let mut mirrored = false;
            for (ci, c) in s.components.iter().enumerate() {
                if c.stereo.iter().any(|d| matches!(d, StereoDescriptor::Tetrahedral { .. } | StereoDescriptor::Spatial { .. })) {
                    continue;
                }
                let Some(first) = c.stereo.iter().find_map(|d| match d {
                    StereoDescriptor::RingRelative { a, .. } => Some(*a),
                    _ => None,
                }) else {
                    continue;
                };
                if own_label(c, &labs[ci], first, &nbrs[ci], &marks[ci]) == Some('S') {
                    for v in marks[ci].chiral.values_mut() {
                        *v = !*v;
                    }
                    mirrored = true;
                }
            }
            if mirrored {
                return Ok((write_all(s, &marks).0, warnings));
            }
            // 立体として成り立たなかった印は外して書き直す
            return Ok((smi, warnings));
        }
    }
    warnings.push("stereo assignment did not converge".into());
    Ok((write_all(s, &marks).0, warnings))
}
