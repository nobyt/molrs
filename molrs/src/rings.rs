// Portions ported from RDKit (FindRings.cpp).
// Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others.
// Licensed under the BSD 3-Clause License; see THIRD_PARTY_LICENSES.md.

//! 環認識 (S1.4): RDKit の findSSSR + symmetrizeSSSR の忠実な移植。
//!
//! RDKit の `MolFromSmiles` はサニタイズで `symmetrizeSSSR` を実行するため、
//! `GetRingInfo().AtomRings()` は SSSR に「同サイズで置換可能な余剰環」を
//! 末尾に加えた対称化 SSSR になる (ビシクロ[2.2.2]オクタンは 3 環、
//! キュバンは 6 環)。環リストの順序と環内の原子順は Figueras 系 BFS の
//! 探索順そのものなので、Python 版命名ロジックとの互換のため
//! RDKit (Release_2023_09) の FindRings.cpp をアルゴリズムごと移植する。
//!
//! この版の RDKit は、かご型の分子で独立な環を落とすことがある (ペンタプリズマンの五角形)。
//! 結果が最小の環基底でない分子だけ、[`complete`] で補う (RDKit 2026.09 と同じ環の集合)。
//! ほかの分子の環と順序は変えない。
//!
//! 前提: `bonds` は RDKit 互換順 (graph.rs が構築する順) であること。
//! 隣接リストの走査順が結果の原子順を決めるため、結合リスト順は本質的。

use std::collections::BTreeSet;

const NIL: usize = usize::MAX;

/// 可変長ビットセット (I33 で `u128` から置き換え)。
///
/// 環認識は原子集合・結合集合をビットマスクで扱うが、`u128` だと 128 個で
/// 頭打ちになり、ペプチド等がごく普通に上限を踏んでいた。
///
/// `Ord` は **`u128` の数値比較とまったく同じ順序**にしてある — 最上位の
/// 立っているビットが大きい方が大きい。RDKit の RINGINVAR は数値比較で
/// 順序が決まり、それが「どの環を残すか」の結果を左右するため、ここを
/// 変えてはいけない。
#[derive(Clone, Default, Debug)]
struct BitSet {
    /// リトルエンディアンのワード列 (w[0] が下位 64 ビット)
    w: Vec<u64>,
}

impl BitSet {
    fn set(&mut self, i: usize) {
        let word = i / 64;
        if self.w.len() <= word {
            self.w.resize(word + 1, 0);
        }
        self.w[word] |= 1u64 << (i % 64);
    }
    /// `self & !other == 0` (self ⊆ other)
    fn is_subset_of(&self, other: &Self) -> bool {
        self.w
            .iter()
            .enumerate()
            .all(|(k, &x)| x & !other.w.get(k).copied().unwrap_or(0) == 0)
    }
    /// `(self & other).count_ones()`
    fn intersection_count(&self, other: &Self) -> u32 {
        self.w
            .iter()
            .zip(other.w.iter())
            .map(|(&a, &b)| (a & b).count_ones())
            .sum()
    }
    fn union_with(&mut self, other: &Self) {
        if self.w.len() < other.w.len() {
            self.w.resize(other.w.len(), 0);
        }
        for (k, &x) in other.w.iter().enumerate() {
            self.w[k] |= x;
        }
    }
    fn xor_with(&mut self, other: &Self) {
        if self.w.len() < other.w.len() {
            self.w.resize(other.w.len(), 0);
        }
        for (k, &x) in other.w.iter().enumerate() {
            self.w[k] ^= x;
        }
    }
    /// 立っている最上位のビット
    fn top(&self) -> Option<usize> {
        let k = self.w.iter().rposition(|&x| x != 0)?;
        Some(k * 64 + 63 - self.w[k].leading_zeros() as usize)
    }
}

impl Ord for BitSet {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        // 上位ワードから比較 = 数値としての大小 (末尾のゼロワードは無視される)
        let n = self.w.len().max(other.w.len());
        for k in (0..n).rev() {
            let a = self.w.get(k).copied().unwrap_or(0);
            let b = other.w.get(k).copied().unwrap_or(0);
            if a != b {
                return a.cmp(&b);
            }
        }
        std::cmp::Ordering::Equal
    }
}
impl PartialOrd for BitSet {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
// 末尾のゼロワードの有無で等価性が変わらないよう cmp 経由で判定する
impl PartialEq for BitSet {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == std::cmp::Ordering::Equal
    }
}
impl Eq for BitSet {}

/// 結合集合の XOR (GF(2)) で張られる空間。環が一次独立かを調べる。
#[derive(Clone, Default)]
struct Span {
    /// 掃き出し済みの行。最上位のビットは行ごとに違う
    rows: Vec<(usize, BitSet)>,
}

impl Span {
    /// `ring` から張られている分を消した残り。独立でなければ None
    fn reduce(&self, ring: &BitSet) -> Option<(usize, BitSet)> {
        let mut x = ring.clone();
        loop {
            let top = x.top()?;
            match self.rows.iter().find(|r| r.0 == top) {
                Some(r) => x.xor_with(&r.1),
                None => return Some((top, x)),
            }
        }
    }
    /// 独立なら加えて true
    fn insert(&mut self, ring: &BitSet) -> bool {
        let row = self.reduce(ring);
        let new = row.is_some();
        self.rows.extend(row);
        new
    }
}

/// 環の原子集合ビットマスク (RDKit RINGINVAR 相当; 数値比較の順序も一致)
type RingInvar = BitSet;

fn ring_invariant(ring: &[usize]) -> RingInvar {
    let mut m = RingInvar::default();
    for &a in ring {
        m.set(a);
    }
    m
}

/// 刈り取りを待つ原子。小さい番号から取り出す。
struct Pending(Vec<u64>);

impl Pending {
    fn new(n: usize) -> Self {
        Pending(vec![0; n.div_ceil(64)])
    }
    fn insert(&mut self, i: usize) {
        self.0[i / 64] |= 1 << (i % 64);
    }
    fn pop_first(&mut self) -> Option<usize> {
        let k = self.0.iter().position(|&w| w != 0)?;
        let bit = self.0[k].trailing_zeros() as usize;
        self.0[k] &= self.0[k] - 1;
        Some(k * 64 + bit)
    }
}

/// [`smallest_rings_bfs`] の作業領域。呼び出しのたびに、触った原子だけを元に戻す。
struct Bfs {
    done: Vec<u8>,
    parents: Vec<usize>,
    depths: Vec<usize>,
    /// 訪れた順の原子。前から読めば待ち行列になる
    queue: Vec<usize>,
}

impl Bfs {
    fn new(n: usize) -> Self {
        Bfs {
            done: vec![0; n],
            parents: vec![NIL; n],
            depths: vec![0; n],
            queue: Vec::new(),
        }
    }
}

struct Graph {
    n_atoms: usize,
    n_bonds: usize,
    bonds: Vec<(usize, usize)>,
    /// 原子 a の [(相手, bond_idx)] は `links[first[a]..first[a + 1]]` (結合リスト順)
    first: Vec<usize>,
    links: Vec<(usize, usize)>,
}

impl Graph {
    fn new(n_atoms: usize, bonds: &[(usize, usize)]) -> Self {
        let mut first = vec![0; n_atoms + 1];
        for &(a, b) in bonds {
            first[a + 1] += 1;
            first[b + 1] += 1;
        }
        for a in 0..n_atoms {
            first[a + 1] += first[a];
        }
        let mut free = first.clone();
        let mut links = vec![(0, 0); 2 * bonds.len()];
        for (ei, &(a, b)) in bonds.iter().enumerate() {
            for (x, y) in [(a, b), (b, a)] {
                links[free[x]] = (y, ei);
                free[x] += 1;
            }
        }
        Graph {
            n_atoms,
            n_bonds: bonds.len(),
            bonds: bonds.to_vec(),
            first,
            links,
        }
    }

    #[inline]
    fn adj(&self, a: usize) -> &[(usize, usize)] {
        &self.links[self.first[a]..self.first[a + 1]]
    }

    fn bond_between(&self, u: usize, v: usize) -> Option<usize> {
        self.adj(u)
            .iter()
            .find(|&&(w, _)| w == v)
            .map(|&(_, ei)| ei)
    }

    /// 環 (原子列) → 結合の集合
    fn bond_set(&self, ring: &[usize]) -> BitSet {
        let mut m = BitSet::default();
        for bi in self.to_bond_ring(ring) {
            m.set(bi);
        }
        m
    }

    /// 環 (原子列) → 結合インデックス列 (RDKit convertToBonds 相当)
    fn to_bond_ring(&self, ring: &[usize]) -> Vec<usize> {
        let mut br = Vec::with_capacity(ring.len());
        for i in 0..ring.len() - 1 {
            br.push(self.bond_between(ring[i], ring[i + 1]).expect("ring bond"));
        }
        br.push(
            self.bond_between(ring[ring.len() - 1], ring[0])
                .expect("ring bond"),
        );
        br
    }
}

/// RDKit `getMolFrags` 相当: 連結成分ごとの原子リスト (昇順)。
fn mol_frags(g: &Graph) -> Vec<Vec<usize>> {
    let mut comp = vec![NIL; g.n_atoms];
    let mut n_comp = 0;
    for start in 0..g.n_atoms {
        if comp[start] != NIL {
            continue;
        }
        let mut stack = vec![start];
        comp[start] = n_comp;
        while let Some(u) = stack.pop() {
            for &(v, _) in g.adj(u) {
                if comp[v] == NIL {
                    comp[v] = n_comp;
                    stack.push(v);
                }
            }
        }
        n_comp += 1;
    }
    let mut frags = vec![Vec::new(); n_comp];
    for a in 0..g.n_atoms {
        frags[comp[a]].push(a);
    }
    frags
}

/// RDKit `trimBonds` 相当。
fn trim_bonds(
    cand: usize,
    g: &Graph,
    changed: &mut Pending,
    atom_degrees: &mut [i32],
    active_bonds: &mut [bool],
) {
    for &(other, ei) in g.adj(cand) {
        if !active_bonds[ei] {
            continue;
        }
        if atom_degrees[other] <= 2 {
            changed.insert(other);
        }
        active_bonds[ei] = false;
        atom_degrees[other] -= 1;
        atom_degrees[cand] -= 1;
    }
}

/// RDKit `markUselessD2s` 相当 (再帰)。
fn mark_useless_d2s(
    root: usize,
    g: &Graph,
    forb: &mut [bool],
    atom_degrees: &[i32],
    active_bonds: &[bool],
) {
    for &(other, ei) in g.adj(root) {
        if !active_bonds[ei] {
            continue;
        }
        if !forb[other] && atom_degrees[other] == 2 {
            forb[other] = true;
            mark_useless_d2s(other, g, forb, atom_degrees, active_bonds);
        }
    }
}

/// RDKit `pickD2Nodes` 相当。
fn pick_d2_nodes(
    g: &Graph,
    cur_frag: &[usize],
    atom_degrees: &[i32],
    active_bonds: &[bool],
) -> Vec<usize> {
    let mut d2nodes = Vec::new();
    let mut forb = vec![false; g.n_atoms];
    // 次数は変わらず、`forb` は増えるだけなので、1 回の走査で足りる
    for &root in cur_frag {
        if atom_degrees[root] == 2 && !forb[root] {
            d2nodes.push(root);
            forb[root] = true;
            mark_useless_d2s(root, g, &mut forb, atom_degrees, active_bonds);
        }
    }
    d2nodes
}

/// RDKit `BFSWorkspace::smallestRingsBfs` 相当。
/// root を含む最小環を全て見つける (経路復元順も一致させる)。
fn smallest_rings_bfs(
    g: &Graph,
    work: &mut Bfs,
    root: usize,
    rings: &mut Vec<Vec<usize>>,
    active_bonds: &[bool],
    forbidden: Option<usize>,
) -> usize {
    if let Some(i) = forbidden {
        work.done[i] = BLACK;
    }
    search_rings(g, work, root, rings, active_bonds);
    for &i in work.queue.iter().chain(&forbidden) {
        work.done[i] = WHITE;
        work.parents[i] = NIL;
        work.depths[i] = 0;
    }
    work.queue.clear();
    rings.len()
}

const WHITE: u8 = 0;
const GRAY: u8 = 1;
const BLACK: u8 = 2;

fn search_rings(
    g: &Graph,
    work: &mut Bfs,
    root: usize,
    rings: &mut Vec<Vec<usize>>,
    active_bonds: &[bool],
) {
    let Bfs {
        done,
        parents,
        depths,
        queue,
    } = work;
    queue.push(root);
    let mut next = 0;
    let mut cur_size = usize::MAX;
    while let Some(&curr) = queue.get(next) {
        next += 1;
        done[curr] = BLACK;
        let depth = depths[curr] + 1;
        if depth > cur_size {
            break;
        }
        for &(nbr, ei) in g.adj(curr) {
            if !active_bonds[ei] {
                continue;
            }
            if done[nbr] == BLACK || parents[curr] == nbr {
                continue;
            }
            if done[nbr] == WHITE {
                parents[nbr] = curr;
                done[nbr] = GRAY;
                depths[nbr] = depth;
                queue.push(nbr);
                continue;
            }
            // 別経路で到達済み → 環閉合の可能性。2 経路を縫い合わせる:
            // root … curr, nbr, nbr の祖先 (root は含めない)
            let up = |from: usize| {
                std::iter::successors(Some(from), |&x| Some(parents[x]).filter(|&p| p != NIL))
            };
            let mut ring: Vec<usize> = up(curr).collect();
            ring.reverse();
            let back = ring.len();
            ring.extend(up(nbr).take_while(|&x| x != root));
            // 最小共通祖先が root でなければ環ではない
            if ring[back..].iter().any(|x| ring[..back - 1].contains(x)) {
                continue;
            }
            if ring.len() > 1 {
                if ring.len() <= cur_size {
                    cur_size = ring.len();
                    rings.push(ring);
                } else {
                    return;
                }
            }
        }
    }
}

/// findRingsD2nodes 内で環を res に登録する共通処理。
fn add_ring_if_new(
    g: &Graph,
    ring: &[usize],
    res: &mut Vec<Vec<usize>>,
    invars: &mut BTreeSet<RingInvar>,
    ring_bonds: Option<&mut Vec<bool>>,
    ring_atoms: Option<&mut Vec<bool>>,
) -> bool {
    if !invars.insert(ring_invariant(ring)) {
        return false;
    }
    res.push(ring.to_vec());
    if let (Some(rb), Some(ra)) = (ring_bonds, ring_atoms) {
        for i in 0..ring.len() - 1 {
            let bi = g.bond_between(ring[i], ring[i + 1]).expect("ring bond");
            rb[bi] = true;
            ra[ring[i]] = true;
        }
        let bi = g
            .bond_between(ring[0], ring[ring.len() - 1])
            .expect("ring bond");
        rb[bi] = true;
        ra[ring[ring.len() - 1]] = true;
    }
    true
}

/// RDKit `findSSSRforDupCands` 相当。
#[allow(clippy::too_many_arguments)]
fn find_sssr_for_dup_cands(
    g: &Graph,
    res: &mut Vec<Vec<usize>>,
    invars: &mut BTreeSet<RingInvar>,
    found: &mut [(RingInvar, Vec<usize>)],
    atom_degrees: &[i32],
    active_bonds: &[bool],
    work: &mut Bfs,
) {
    if found.iter().all(|f| f.1.len() <= 1) {
        return;
    }
    found.sort_by(|a, b| a.0.cmp(&b.0)); // RDKit は環の番号順に見る
    for (_, dup_cands) in found.iter() {
        if dup_cands.len() <= 1 {
            continue;
        }
        let mut nrings: Vec<Vec<usize>> = Vec::new();
        let mut min_siz = usize::MAX;
        for &dup_cand in dup_cands {
            let mut degrees_copy = atom_degrees.to_vec();
            let mut active_copy = active_bonds.to_vec();
            let mut changed = Pending::new(g.n_atoms);
            // 同じ環を見つけた、ほかの原子
            let same = found.iter().filter(|f| f.1.contains(&dup_cand));
            for &dni in same.flat_map(|f| &f.1).filter(|&&x| x != dup_cand) {
                trim_bonds(dni, g, &mut changed, &mut degrees_copy, &mut active_copy);
            }
            let mut srings = Vec::new();
            smallest_rings_bfs(g, work, dup_cand, &mut srings, &active_copy, None);
            for sring in srings {
                min_siz = min_siz.min(sring.len());
                nrings.push(sring);
            }
        }
        for nring in &nrings {
            if nring.len() == min_siz {
                add_ring_if_new(g, nring, res, invars, None, None);
            }
        }
    }
}

/// RDKit `findRingsD2nodes` 相当。
#[allow(clippy::too_many_arguments)]
fn find_rings_d2_nodes(
    g: &Graph,
    res: &mut Vec<Vec<usize>>,
    invars: &mut BTreeSet<RingInvar>,
    d2nodes: &[usize],
    atom_degrees: &mut [i32],
    active_bonds: &mut [bool],
    ring_bonds: &mut Vec<bool>,
    ring_atoms: &mut Vec<bool>,
    work: &mut Bfs,
) {
    // 環と、それを見つけた原子
    let mut found: Vec<(RingInvar, Vec<usize>)> = Vec::new();

    for &cand in d2nodes {
        let mut srings = Vec::new();
        smallest_rings_bfs(g, work, cand, &mut srings, active_bonds, None);
        let srings_empty = srings.is_empty();
        for nring in &srings {
            let invr = ring_invariant(nring);
            add_ring_if_new(g, nring, res, invars, Some(ring_bonds), Some(ring_atoms));

            match found.iter_mut().find(|f| f.0 == invr) {
                Some(f) => f.1.push(cand),
                None => found.push((invr, vec![cand])),
            }
        }

        // 環が見つからなかった場合のみ、この場で刈り取る (Issue 134 対応)
        if srings_empty {
            let mut changed = Pending::new(g.n_atoms);
            changed.insert(cand);
            while let Some(c) = changed.pop_first() {
                trim_bonds(c, g, &mut changed, atom_degrees, active_bonds);
            }
        }
    }

    find_sssr_for_dup_cands(g, res, invars, &mut found, atom_degrees, active_bonds, work);
}

/// RDKit `findRingsD3Node` 相当。
fn find_rings_d3_node(
    g: &Graph,
    res: &mut Vec<Vec<usize>>,
    invars: &mut BTreeSet<RingInvar>,
    cand: usize,
    active_bonds: &[bool],
    work: &mut Bfs,
) {
    let mut srings = Vec::new();
    let nsmall = smallest_rings_bfs(g, work, cand, &mut srings, active_bonds, None);
    for nring in &srings {
        add_ring_if_new(g, nring, res, invars, None, None);
    }
    if nsmall >= 3 {
        return;
    }

    // 次数 3 ノードの活性な隣接 3 つ
    let nbrs: Vec<usize> = g
        .adj(cand)
        .iter()
        .filter(|&&(_, ei)| active_bonds[ei])
        .map(|&(v, _)| v)
        .collect();
    let (n1, n2, n3) = (nbrs[0], nbrs[1], nbrs[2]);

    if nsmall == 2 {
        // 2 環に共通する隣接原子 f を禁止して 3 つ目の環を探す
        let f = [n1, n2, n3]
            .into_iter()
            .find(|&x| srings[0].contains(&x) && srings[1].contains(&x))
            .expect("third ring not found");
        let mut trings = Vec::new();
        smallest_rings_bfs(g, work, cand, &mut trings, active_bonds, Some(f));
        for nring in &trings {
            add_ring_if_new(g, nring, res, invars, None, None);
        }
    } else if nsmall == 1 {
        // 見つかった環に入っていない隣接 f1/f2 それぞれを含む環を探す
        let (f1, f2) = if !srings[0].contains(&n1) {
            (n2, n3)
        } else if !srings[0].contains(&n2) {
            (n1, n3)
        } else {
            (n1, n2)
        };
        let mut trings = Vec::new();
        smallest_rings_bfs(g, work, cand, &mut trings, active_bonds, Some(f2));
        for nring in &trings {
            add_ring_if_new(g, nring, res, invars, None, None);
        }
        trings.clear();
        smallest_rings_bfs(g, work, cand, &mut trings, active_bonds, Some(f1));
        for nring in &trings {
            add_ring_if_new(g, nring, res, invars, None, None);
        }
    }
}

/// RDKit `removeExtraRings` 相当。余剰環を除去して返す (symmetrize 用)。
///
/// 残した環の結合の和に含まれる環を余剰とみなすので、独立な環も落とすことがある
/// (ペンタプリズマンの五角形)。それは [`symmetrized_sssr`] が [`complete`] で補う。
fn remove_extra_rings(g: &Graph, res: &mut Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    // サイズで安定ソート (libstdc++ std::sort は小規模列で挿入ソート = 安定)
    res.sort_by_key(|r| r.len());

    let brings: Vec<Vec<usize>> = res.iter().map(|r| g.to_bond_ring(r)).collect();
    let bit_brings: Vec<BitSet> = brings
        .iter()
        .map(|br| {
            let mut m = BitSet::default();
            for &bi in br {
                m.set(bi);
            }
            m
        })
        .collect();

    let n = res.len();
    let mut avail = vec![true; n];
    let mut keep = vec![false; n];
    let mut munion = BitSet::default();

    for i in 0..n {
        if bit_brings[i].is_subset_of(&munion) {
            avail[i] = false;
        }
        if !avail[i] {
            continue;
        }
        munion.union_with(&bit_brings[i]);
        keep[i] = true;

        let mut consider = vec![false; n];
        for j in i + 1..n {
            if avail[j] && brings[j].len() == brings[i].len() {
                consider[j] = true;
            }
        }
        while consider.iter().any(|&c| c) {
            let mut best_j = i + 1;
            let mut best_overlap: i64 = -1;
            let mut j = i + 1;
            while j < n && brings[j].len() == brings[i].len() {
                if consider[j] && avail[j] {
                    let overlap = bit_brings[j].intersection_count(&munion) as i64;
                    if overlap > best_overlap {
                        best_overlap = overlap;
                        best_j = j;
                    }
                }
                j += 1;
            }
            consider[best_j] = false;
            if bit_brings[best_j].is_subset_of(&munion) {
                avail[best_j] = false;
            } else {
                keep[best_j] = true;
                avail[best_j] = false;
                munion.union_with(&bit_brings[best_j]);
            }
        }
    }

    let mut extras = Vec::new();
    let temp = std::mem::take(res);
    for (i, ring) in temp.into_iter().enumerate() {
        if keep[i] {
            res.push(ring);
        } else {
            extras.push(ring);
        }
    }
    extras
}

/// RDKit `_atomSearchBFS` 相当 (縮合環系フォールバック用)。
fn atom_search_bfs(
    g: &Graph,
    start: usize,
    end: usize,
    ring_atoms: &[bool],
    invars: &BTreeSet<RingInvar>,
) -> Option<Vec<usize>> {
    let mut bfsq = std::collections::VecDeque::new();
    bfsq.push_back(vec![start]);
    while let Some(tv) = bfsq.pop_front() {
        let curr = *tv.last().expect("path");
        for &(nbr, _) in g.adj(curr) {
            if nbr == end {
                if curr != start {
                    let mut nv = tv.clone();
                    nv.push(nbr);
                    if !invars.contains(&ring_invariant(&nv)) {
                        return Some(nv);
                    }
                }
            } else if ring_atoms[nbr] && !tv.contains(&nbr) {
                let mut nv = tv.clone();
                nv.push(nbr);
                bfsq.push_back(nv);
            }
        }
    }
    None
}

/// RDKit `findRingConnectingAtoms` 相当。
fn find_ring_connecting_atoms(
    g: &Graph,
    bond: (usize, usize),
    res: &mut Vec<Vec<usize>>,
    invars: &mut BTreeSet<RingInvar>,
    ring_bonds: &mut Vec<bool>,
    ring_atoms: &mut Vec<bool>,
) -> bool {
    if let Some(nring) = atom_search_bfs(g, bond.0, bond.1, ring_atoms, invars) {
        add_ring_if_new(g, &nring, res, invars, Some(ring_bonds), Some(ring_atoms))
    } else {
        false
    }
}

/// RDKit `fastFindRings` の DFS 相当 (最後のフォールバック)。
fn fast_find_rings(g: &Graph) -> Vec<Vec<usize>> {
    fn dfs(
        g: &Graph,
        atom: usize,
        colors: &mut [u8],
        order: &mut Vec<usize>,
        res: &mut Vec<Vec<usize>>,
        from: Option<usize>,
    ) {
        colors[atom] = 1;
        order.push(atom);
        for &(nbr, _) in g.adj(atom) {
            if colors[nbr] == 0 {
                if g.adj(nbr).len() < 2 {
                    colors[nbr] = 2;
                } else {
                    dfs(g, nbr, colors, order, res, Some(atom));
                }
            } else if colors[nbr] == 1 {
                if let Some(f) = from {
                    if nbr != f {
                        let mut cycle = Vec::new();
                        let last = order.iter().rposition(|&x| x == atom).expect("in order");
                        for k in (0..=last).rev() {
                            if order[k] == nbr {
                                break;
                            }
                            cycle.push(order[k]);
                        }
                        cycle.push(nbr);
                        res.push(cycle);
                    }
                }
            }
        }
        colors[atom] = 2;
        order.pop();
    }

    let mut res = Vec::new();
    let mut colors = vec![0u8; g.n_atoms];
    for i in 0..g.n_atoms {
        if colors[i] != 0 {
            continue;
        }
        if g.adj(i).len() < 2 {
            colors[i] = 2;
            continue;
        }
        let mut order = Vec::new();
        dfs(g, i, &mut colors, &mut order, &mut res, None);
    }
    res
}

/// RDKit `findSSSR` 相当。返り値: (SSSR, 余剰環)。
fn find_sssr(g: &Graph) -> (Vec<Vec<usize>>, Vec<Vec<usize>>) {
    let mut res: Vec<Vec<usize>> = Vec::new();
    let mut invars: BTreeSet<RingInvar> = BTreeSet::new();
    let mut active_bonds = vec![true; g.n_bonds];
    let mut ring_bonds = vec![false; g.n_bonds];
    let mut ring_atoms = vec![false; g.n_atoms];
    let mut atom_degrees: Vec<i32> = (0..g.n_atoms).map(|a| g.adj(a).len() as i32).collect();
    // extraRings プロパティ相当 (フラグメントごとに上書きされる RDKit の挙動を再現)
    let mut extras_prop: Vec<Vec<usize>> = Vec::new();
    let mut work = Bfs::new(g.n_atoms);

    for cur_frag in mol_frags(g) {
        if cur_frag.len() < 3 {
            continue;
        }
        let mut frag_res: Vec<Vec<usize>> = Vec::new();
        let mut changed = Pending::new(g.n_atoms);
        let mut nbnds = 0usize;
        for &a in &cur_frag {
            let deg = atom_degrees[a];
            nbnds += deg as usize;
            if deg < 2 {
                changed.insert(a);
            }
        }
        nbnds /= 2;
        if (nbnds as i64 - cur_frag.len() as i64 + 1) < 1 {
            continue;
        }

        let mut done_ats = vec![false; g.n_atoms];
        let mut n_atoms_done = 0usize;
        while n_atoms_done < cur_frag.len() {
            while let Some(cand) = changed.pop_first() {
                if !done_ats[cand] {
                    done_ats[cand] = true;
                    n_atoms_done += 1;
                    trim_bonds(cand, g, &mut changed, &mut atom_degrees, &mut active_bonds);
                }
            }
            let d2nodes = pick_d2_nodes(g, &cur_frag, &atom_degrees, &active_bonds);
            if !d2nodes.is_empty() {
                find_rings_d2_nodes(
                    g,
                    &mut frag_res,
                    &mut invars,
                    &d2nodes,
                    &mut atom_degrees,
                    &mut active_bonds,
                    &mut ring_bonds,
                    &mut ring_atoms,
                    &mut work,
                );
                for &d2i in &d2nodes {
                    if !done_ats[d2i] {
                        done_ats[d2i] = true;
                        n_atoms_done += 1;
                    }
                    trim_bonds(d2i, g, &mut changed, &mut atom_degrees, &mut active_bonds);
                }
            } else if n_atoms_done < cur_frag.len() {
                let Some(&cand) = cur_frag.iter().find(|&&a| atom_degrees[a] == 3) else {
                    break;
                };
                find_rings_d3_node(
                    g,
                    &mut frag_res,
                    &mut invars,
                    cand,
                    &active_bonds,
                    &mut work,
                );
                done_ats[cand] = true;
                n_atoms_done += 1;
                trim_bonds(cand, g, &mut changed, &mut atom_degrees, &mut active_bonds);
            }
        }

        let nexpt = nbnds as i64 - cur_frag.len() as i64 + 1;
        let mut ssiz = frag_res.len() as i64;

        if ssiz < nexpt {
            // 高度に縮合した環系のフォールバック (RDKit Issue 3514824)。
            // RDKit と同じく、走査する結合インデックスの範囲は
            // このフラグメントの結合数 nbnds まで、という挙動を再現する。
            let scan = nbnds.min(g.n_bonds);
            let mut dead_bonds = vec![false; g.n_bonds];
            loop {
                let possible = (0..scan).find(|&i| {
                    !ring_bonds[i] && !dead_bonds[i] && {
                        let (a, b) = g.bonds[i];
                        ring_atoms[a] && ring_atoms[b]
                    }
                });
                let Some(bi) = possible else { break };
                let found = find_ring_connecting_atoms(
                    g,
                    g.bonds[bi],
                    &mut frag_res,
                    &mut invars,
                    &mut ring_bonds,
                    &mut ring_atoms,
                );
                if !found {
                    dead_bonds[bi] = true;
                }
            }
            ssiz = frag_res.len() as i64;
            if ssiz < nexpt {
                // 近似アルゴリズムへ切替 (RDKit fastFindRings フォールバック)
                return (fast_find_rings(g), Vec::new());
            }
        }
        if ssiz > nexpt {
            extras_prop = remove_extra_rings(g, &mut frag_res);
        }
        res.extend(frag_res);
    }
    (res, extras_prop)
}

/// 独立な環の数 (結合 − 原子 + 連結成分)。
fn cyclomatic_number(g: &Graph) -> usize {
    g.n_bonds + mol_frags(g).len() - g.n_atoms
}

/// `rings` が最小の環基底 (独立で、必要な数だけあり、サイズの和が最小) か。
///
/// 環ごとに、その環とは奇数本、ほかのどの環とも偶数本の結合を共有する結合の集合 (証人) を作る。
/// 証人と奇数本を共有するもっと短い環があれば、その環と替えられるので最小でない。どの環にも
/// なければ最小である (de Pina)。証人は、残りの環のうち 1 つだけが持つ結合から順に作る。
/// そういう結合がなくなったとき (かご型の一部) だけ、環を全部並べて比べる。
fn is_minimum_basis(g: &Graph, rings: &[Vec<usize>], nexpt: usize) -> bool {
    if rings.len() != nexpt {
        return false;
    }
    let bond_rings: Vec<Vec<usize>> = rings.iter().map(|r| g.to_bond_ring(r)).collect();
    let mut count = vec![0u32; g.n_bonds];
    bond_rings.iter().flatten().for_each(|&b| count[b] += 1);
    let mut left: Vec<usize> = (0..rings.len()).collect();
    // 済んだ環と、その証人
    let mut done: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut walk = OddWalk { dist: vec![0; 2 * g.n_atoms], queue: Vec::new() };
    while let Some((at, e)) = left
        .iter()
        .enumerate()
        .find_map(|(at, &k)| Some((at, *bond_rings[k].iter().find(|&&b| count[b] == 1)?)))
    {
        let k = left.swap_remove(at);
        let mut witness = vec![e];
        for (_, w) in done.iter().filter(|d| bond_rings[d.0].contains(&e)) {
            for &b in w {
                match witness.iter().position(|&x| x == b) {
                    Some(i) => {
                        witness.swap_remove(i);
                    }
                    None => witness.push(b),
                }
            }
        }
        if walk.exists(g, &witness, rings[k].len() - 1) {
            return false;
        }
        bond_rings[k].iter().for_each(|&b| count[b] -= 1);
        done.push((k, witness));
    }
    if left.is_empty() {
        return true;
    }
    let mut span = Span::default();
    if !rings.iter().all(|r| span.insert(&g.bond_set(r))) {
        return false;
    }
    let mut sizes: Vec<usize> = rings.iter().map(Vec::len).collect();
    sizes.sort_unstable();
    let mut span = Span::default();
    let least = relevant_cycles(g, nexpt).into_iter().filter(|r| span.insert(&r.0)).map(|r| r.1.len());
    least.eq(sizes)
}

/// 証人と奇数本を共有する閉路の探索 ([`is_minimum_basis`] の作業領域)。
struct OddWalk {
    /// `2 * 原子 + 通った証人の結合の偶奇` ごとの距離 + 1 (0 は未訪問)
    dist: Vec<usize>,
    queue: Vec<usize>,
}

impl OddWalk {
    /// 長さ `max` 以下のものがあるか。
    fn exists(&mut self, g: &Graph, witness: &[usize], max: usize) -> bool {
        witness.iter().any(|&w| {
            let start = 2 * g.bonds[w].0;
            self.dist[start] = 1;
            self.queue.push(start);
            let mut k = 0;
            while let Some(&s) = self.queue.get(k) {
                k += 1;
                if s == start + 1 || self.dist[s] > max {
                    break;
                }
                for &(y, ei) in g.adj(s / 2) {
                    let n = 2 * y + (s % 2 ^ usize::from(witness.contains(&ei)));
                    if self.dist[n] == 0 {
                        self.dist[n] = self.dist[s] + 1;
                        self.queue.push(n);
                    }
                }
            }
            let hit = self.dist[start + 1] > 0;
            for s in self.queue.drain(..) {
                self.dist[s] = 0;
            }
            hit
        })
    }
}

/// 1 つの原子への最短経路をいくつまで覚えるか。
const MAX_PATHS: usize = 32;

/// 最小の環基底のどれかに入る環 (relevant cycles、Vismara 1997) を、小さい順に全部。
///
/// そのような環は、環のどの原子 `r` から見ても、2 本の最短経路と 1 本の結合 (奇数の環) か
/// 1 つの原子 (偶数の環) でできている。その形の環を全部作り、それより小さい環の XOR で
/// 書けないものを残す。
fn relevant_cycles(g: &Graph, nexpt: usize) -> Vec<(BitSet, Vec<usize>)> {
    let mut all: std::collections::BTreeMap<(usize, BitSet), Vec<usize>> = Default::default();
    let mut add = |p: &[usize], q: &[usize], mid: Option<usize>| {
        // `p`, `q` はどちらも r から始まる
        if p[1..].iter().any(|a| q[1..].contains(a)) {
            return;
        }
        let ring: Vec<usize> = p.iter().copied().chain(mid).chain(q[1..].iter().rev().copied()).collect();
        if ring.len() > 2 {
            all.entry((ring.len(), g.bond_set(&ring))).or_insert(ring);
        }
    };
    for r in 0..g.n_atoms {
        let mut dist = vec![usize::MAX; g.n_atoms];
        let mut paths: Vec<Vec<Vec<usize>>> = vec![Vec::new(); g.n_atoms];
        dist[r] = 0;
        paths[r].push(vec![r]);
        let mut queue = vec![r];
        let mut k = 0;
        while let Some(&x) = queue.get(k) {
            k += 1;
            for &(y, _) in g.adj(x) {
                if dist[y] == usize::MAX {
                    dist[y] = dist[x] + 1;
                    queue.push(y);
                }
                if dist[y] == dist[x] + 1 {
                    let room = MAX_PATHS - paths[y].len();
                    let longer: Vec<Vec<usize>> = paths[x].iter().take(room).map(|p| p.iter().copied().chain([y]).collect()).collect();
                    paths[y].extend(longer);
                }
            }
        }
        for &x in &queue {
            let mut before = Vec::new();
            for &(y, _) in g.adj(x) {
                if dist[y] == dist[x] && x < y {
                    for p in &paths[x] {
                        paths[y].iter().for_each(|q| add(p, q, None));
                    }
                } else if dist[y] < dist[x] {
                    before.push(y);
                }
            }
            for (i, &y) in before.iter().enumerate() {
                for &z in &before[..i] {
                    for p in &paths[y] {
                        paths[z].iter().for_each(|q| add(p, q, Some(x)));
                    }
                }
            }
        }
    }
    let all: Vec<((usize, BitSet), Vec<usize>)> = all.into_iter().collect();
    let mut span = Span::default();
    let mut out = Vec::new();
    for class in all.chunk_by(|a, b| a.0 .0 == b.0 .0) {
        if span.rows.len() == nexpt {
            break;
        }
        let new: Vec<_> = class.iter().filter(|c| span.reduce(&c.0 .1).is_some()).collect();
        for c in new {
            span.insert(&c.0 .1);
            out.push((c.0 .1.clone(), c.1.clone()));
        }
    }
    out
}

/// 欠けた環を補う。もとからある正しい環の順序は変えず、足りない環を後ろに小さい順に加える。
fn complete(g: &Graph, rings: Vec<Vec<usize>>, nexpt: usize) -> Vec<Vec<usize>> {
    let relevant = relevant_cycles(g, nexpt);
    debug_assert!({
        let mut span = Span::default();
        relevant.iter().filter(|r| span.insert(&r.0)).count() == nexpt
    });
    let have: Vec<BitSet> = rings.iter().map(|r| g.bond_set(r)).collect();
    let mut out: Vec<Vec<usize>> = rings.into_iter().zip(&have).filter(|(_, b)| relevant.iter().any(|r| r.0 == **b)).map(|x| x.0).collect();
    out.extend(relevant.into_iter().filter(|r| !have.contains(&r.0)).map(|r| r.1));
    out
}

/// RDKit `symmetrizeSSSR` 相当: `MolFromSmiles` 後の
/// `GetRingInfo().AtomRings()` と同じ環リストを返す。
pub fn symmetrized_sssr(n_atoms: usize, bonds: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let g = Graph::new(n_atoms, bonds);
    let (sssrs, extras) = find_sssr(&g);
    let nexpt = cyclomatic_number(&g);
    let minimum = is_minimum_basis(&g, &sssrs, nexpt);
    let rings = symmetrize(&g, sssrs, extras);
    if minimum { rings } else { complete(&g, rings, nexpt) }
}

/// SSSR に、同じサイズの環と置き換えられる余剰環を加える。
fn symmetrize(g: &Graph, sssrs: Vec<Vec<usize>>, extras: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    if extras.is_empty() {
        return sssrs;
    }
    let mut res = sssrs.clone();

    let bond_sssrs: Vec<Vec<usize>> = sssrs.iter().map(|r| g.to_bond_ring(r)).collect();
    let mut bond_counts = vec![0i32; g.n_bonds];
    for r in &bond_sssrs {
        for &b in r {
            bond_counts[b] += 1;
        }
    }

    // 各余剰環について、同サイズの SSSR 環と置換可能なら追加
    for extra_atom_ring in &extras {
        let extra_ring = g.to_bond_ring(extra_atom_ring);
        for ring in &bond_sssrs {
            if ring.len() != extra_ring.len() {
                continue;
            }
            let mut share_bond = false;
            let mut replaces_all_unique_bonds = true;
            for &bond_id in ring {
                let bond_count = bond_counts[bond_id];
                if bond_count == 1 || !share_bond {
                    if extra_ring.contains(&bond_id) {
                        share_bond = true;
                    } else if bond_count == 1 {
                        replaces_all_unique_bonds = false;
                    }
                }
            }
            if share_bond && replaces_all_unique_bonds {
                res.push(extra_atom_ring.clone());
                break;
            }
        }
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn benzene_ring_order() {
        // c1ccccc1 の結合順: (0,1)..(4,5), 閉じ (5,0)
        let bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)];
        let rings = symmetrized_sssr(6, &bonds);
        assert_eq!(rings, vec![vec![0, 5, 4, 3, 2, 1]]); // RDKit 実測値
    }

    #[test]
    fn pyrrole_ring_order() {
        let bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)];
        let rings = symmetrized_sssr(5, &bonds);
        assert_eq!(rings, vec![vec![0, 1, 2, 3, 4]]); // RDKit 実測値
    }

    #[test]
    fn bicyclo222_symmetrized() {
        // BrC1CC2CCC1CC2 相当の環部分 (原子 1..8): RDKit は 3 環を返す
        let bonds = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 8),
            (6, 1),
            (8, 3),
        ];
        let rings = symmetrized_sssr(9, &bonds);
        assert_eq!(rings.len(), 3);
        assert!(rings.iter().all(|r| r.len() == 6));
    }

    #[test]
    fn norbornane_no_extra() {
        // BrC1CC2CCC1C2: 5,5 の 2 環のみ (6 員環は追加されない)
        let bonds = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (6, 1),
            (7, 3),
        ];
        let rings = symmetrized_sssr(8, &bonds);
        assert_eq!(rings.len(), 2);
        assert!(rings.iter().all(|r| r.len() == 5));
    }

    /// SMILES の環のサイズ (重原子のグラフ)
    fn sizes(smiles: &str) -> Vec<usize> {
        let g = crate::graph::build_molecule_graph(smiles).unwrap();
        let mut s: Vec<usize> = g.ring_atom_sets.iter().map(Vec::len).collect();
        s.sort_unstable();
        s
    }

    /// 古い RDKit が独立な環を落とすか、最小でない環を選ぶ分子。期待値は RDKit 2026.09.3
    #[test]
    fn cages_get_all_rings() {
        for (smiles, want) in [
            // ペンタプリズマン: 五角形の辺はすべて四角形の辺でもある
            ("C12C3C4C1C5C2C6C3C4C56", vec![4, 4, 4, 4, 4, 5, 5]),
            ("C1C23CN4N1C45CN2N3C5", vec![3, 3, 5, 5, 6, 6, 6, 6]),
            ("B12B3[B-]14B5[B-]23B45.[Ba+2]", vec![3, 3, 3, 3, 4, 4, 4, 4]),
            // 六員環の代わりに七員環、八員環が入っていた
            ("C1=CC=C2C3C4=C(C=CC5=C4C(=CC=C5)C(C2=C1)O3)Cl", vec![5, 6, 6, 6, 6]),
            ("C1C2C3C4C5CC6C4C6C5C2C7C1C37", vec![3, 3, 5, 5, 5, 5, 5, 5, 6]),
        ] {
            assert_eq!(sizes(smiles), want, "{smiles}");
        }
    }

    /// 足りない環は後ろに加わり、もとの環の順序は変わらない
    #[test]
    fn missing_rings_come_last() {
        let g = crate::graph::build_molecule_graph("C12C3C4C1C5C2C6C3C4C56").unwrap();
        let sizes: Vec<usize> = g.ring_atom_sets.iter().map(Vec::len).collect();
        assert_eq!(sizes, [4, 4, 4, 4, 4, 5, 5]);
    }

    #[test]
    fn chain_no_rings() {
        assert!(symmetrized_sssr(3, &[(0, 1), (1, 2)]).is_empty());
        assert!(symmetrized_sssr(0, &[]).is_empty());
    }
}
