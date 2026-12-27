// Portions ported from RDKit (Chirality.cpp, SmilesParseOps.cpp).
// Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others.
// Licensed under the BSD 3-Clause License; see THIRD_PARTY_LICENSES.md.

//! 立体化学 (S1.7): RDKit レガシー CIP 実装の忠実な移植。
//!
//! Python 版は `Chem.AssignStereochemistry(cleanIt=True, force=True)` の
//! `_CIPCode` (R/S) と `GetStereo()` (E/Z) を読む。これは新 CIP ラベラではなく
//! レガシー実装 (Chirality.cpp, Release_2023_09) なので、それをそのまま移植する:
//!
//! 1. `buildCIPInvariants` + `iterateCIPRanks`: 原子番号・同位体質量差から
//!    初期不変量を作り、隣接ランクを結合次数の 2 倍回複製した列で反復精緻化
//! 2. `AdjustAtomChiralityFlags` (SmilesParseOps.cpp): SMILES 出現順の
//!    近傍リストと分子の結合リスト順のパリティ差でキラルタグを補正
//! 3. `assignAtomChiralCodes`: 正当な四面体中心か検査し、CIP ランク昇順への
//!    置換パリティ (+ 3 隣接 1H の補正) で R/S を決定
//! 4. `assignBondStereoCodes`: 方向結合を二重結合起点向きに正規化し、
//!    両側の最高ランク置換基の向きが同じなら Z、違えば E

use std::collections::HashMap;

use crate::graph::MoleculeGraph;
use crate::smiles::{BondKind, Chirality};

/// 主同位体の質量数 (RDKit getMostCommonIsotope 相当; 使用元素のみ)。
fn most_common_isotope(atomic_num: u8) -> i32 {
    match atomic_num {
        1 => 1,
        3 => 7,
        5 => 11,
        6 => 12,
        7 => 14,
        8 => 16,
        9 => 19,
        11 => 23,
        12 => 24,
        13 => 27,
        14 => 28,
        15 => 31,
        16 => 32,
        17 => 35,
        19 => 39,
        20 => 40,
        26 => 56,
        30 => 64,
        32 => 74,
        33 => 75,
        34 => 80,
        35 => 79,
        50 => 120,
        51 => 121,
        52 => 130,
        53 => 127,
        80 => 202,
        82 => 208,
        83 => 209,
        _ => 0,
    }
}

/// getTwiceBondType 相当 (結合次数の 2 倍; 芳香族 = 3)。
fn twice_bond_type(order: f64) -> u32 {
    if order == 1.5 {
        3
    } else if order == 2.0 {
        4
    } else if order == 3.0 {
        6
    } else if order == 4.0 {
        8
    } else {
        2
    }
}

/// Rankers::rankVect 相当 (稠密ランク、同値は同ランク)。
fn rank_vect<T: Ord>(vals: &[T], ranks: &mut [usize]) {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| vals[a].cmp(&vals[b]));
    let mut curr = 0usize;
    let mut last = idx[0];
    for &i in &idx {
        if vals[i] == vals[last] {
            ranks[i] = curr;
        } else {
            curr += 1;
            ranks[i] = curr;
            last = i;
        }
    }
}

/// 2 つの同要素列の置換パリティ (countSwapsToInterconvert 相当、偶奇のみ)。
fn swap_parity(reference: &[usize], probe: &[usize]) -> usize {
    debug_assert_eq!(reference.len(), probe.len());
    let mut work: Vec<usize> = probe.to_vec();
    let mut swaps = 0usize;
    for i in 0..reference.len() {
        if work[i] != reference[i] {
            let j = (i + 1..work.len())
                .find(|&j| work[j] == reference[i])
                .expect("same elements");
            work.swap(i, j);
            swaps += 1;
        }
    }
    swaps
}

/// 立体化学コンテキスト (kept 原子のみ)。
struct Ctx {
    n: usize,
    atomic_num: Vec<u8>,
    isotope: Vec<Option<u16>>,
    n_h: Vec<u8>,
    /// atom → グラフ結合 id のリスト (graph.bonds 順 = RDKit の結合リスト順)
    atom_bonds: Vec<Vec<usize>>,
    /// グラフ結合 id → (begin, end, order)
    bonds: Vec<(usize, usize, f64)>,
    /// 結合が属する最小環サイズ (環外は None)
    min_bond_ring: Vec<Option<usize>>,
    /// 原子の環結合数 (橋頭判定用)
    ring_bond_count: Vec<usize>,
    /// 原子が 3 員環に属するか
    in_ring3: Vec<bool>,
}

fn build_ctx(g: &MoleculeGraph) -> Ctx {
    let n = g.parser_to_graph.iter().flatten().count();
    let bonds: Vec<(usize, usize, f64)> = g
        .bonds
        .iter()
        .filter(|b| b.begin_idx < n && b.end_idx < n)
        .map(|b| (b.begin_idx, b.end_idx, b.bond_order))
        .collect();
    let mut atom_bonds = vec![Vec::new(); n];
    for (ei, &(a, b, _)) in bonds.iter().enumerate() {
        atom_bonds[a].push(ei);
        atom_bonds[b].push(ei);
    }
    // 環メンバーシップ (対称化 SSSR から)
    let mut min_bond_ring = vec![None; bonds.len()];
    let mut ring_bond_count = vec![0usize; n];
    let mut in_ring3 = vec![false; n];
    let bond_between = |u: usize, v: usize| -> Option<usize> {
        let to_v = |&&ei: &&usize| bonds[ei].0 == v || bonds[ei].1 == v;
        atom_bonds[u].iter().find(to_v).copied()
    };
    let mut counted = vec![false; bonds.len()];
    for ring in &g.ring_atom_sets {
        for k in 0..ring.len() {
            let (u, v) = (ring[k], ring[(k + 1) % ring.len()]);
            if ring.len() == 3 {
                in_ring3[u] = true;
            }
            if let Some(bi) = bond_between(u, v) {
                let cur = min_bond_ring[bi];
                if cur.is_none() || ring.len() < cur.unwrap() {
                    min_bond_ring[bi] = Some(ring.len());
                }
                if !counted[bi] {
                    counted[bi] = true;
                    ring_bond_count[u] += 1;
                    ring_bond_count[v] += 1;
                }
            }
        }
    }
    // graph idx → parser idx (同位体)
    let mut graph_to_parser = vec![usize::MAX; n];
    for (pi, slot) in g.parser_to_graph.iter().enumerate() {
        if let Some(gi) = slot {
            graph_to_parser[*gi] = pi;
        }
    }
    Ctx {
        n,
        atomic_num: (0..n).map(|i| g.atoms[i].atomic_num).collect(),
        isotope: (0..n)
            .map(|i| g.parsed.atoms[graph_to_parser[i]].isotope)
            .collect(),
        n_h: (0..n)
            .map(|i| g.adjacency[i].iter().filter(|&&x| x >= n).count() as u8)
            .collect(),
        atom_bonds,
        bonds,
        min_bond_ring,
        ring_bond_count,
        in_ring3,
    }
}

/// buildCIPInvariants + iterateCIPRanks 相当。
fn assign_cip_ranks(ctx: &Ctx) -> Vec<usize> {
    let n = ctx.n;
    if n == 0 {
        return Vec::new();
    }
    // 初期不変量: (原子番号 % 128) << 10 | 質量フィールド、さらに << 10 (map 番号 0)
    let invars: Vec<u64> = (0..n)
        .map(|i| {
            let num = (ctx.atomic_num[i] as u64) % 128;
            let mut mass: i64 = 0;
            if let Some(iso) = ctx.isotope[i] {
                mass = iso as i64 - most_common_isotope(ctx.atomic_num[i]) as i64;
                if mass >= 0 {
                    mass += 1;
                }
            }
            mass += 512;
            let mass = if mass < 0 { 0 } else { (mass % 1024) as u64 };
            // 最後の << 10 はアトムマップ番号フィールド (常に 0)
            ((num << 10) | mass) << 10
        })
        .collect();

    let mut ranks = vec![0usize; n];
    rank_vect(&invars, &mut ranks);

    // RDKit は [原子番号, 1 回目の順位, 2 回目の順位, …, 隣の順位] の並びで全原子を比べ直す。
    // 前の回までの大小は変わらないので、同順位の原子だけを隣の順位で並べ直せば足りる。
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| ranks[i]);
    let max_its = n / 2 + 1;
    let mut num_ranks = ranks[order[n - 1]] + 1;
    let mut keys: Vec<usize> = Vec::new();
    let mut key_of = vec![(0, 0); n];
    let mut around: Vec<(usize, u32)> = Vec::new();
    let mut next = vec![0usize; n];
    for _ in 0..max_its {
        if num_ranks == n {
            break;
        }
        keys.clear();
        let mut new_ranks = 0;
        let mut start = 0;
        while start < n {
            let rank = ranks[order[start]];
            let tied = order[start..].iter().take_while(|&&i| ranks[i] == rank);
            let group = start..start + tied.count();
            start = group.end;
            if let [i] = order[group.clone()] {
                next[i] = new_ranks;
                new_ranks += 1;
                continue;
            }
            for &i in &order[group.clone()] {
                around.clear();
                for &ei in &ctx.atom_bonds[i] {
                    let (a, b, bond_order) = ctx.bonds[ei];
                    let nbr = if a == i { b } else { a };
                    // キラルリン化合物の特例 (二重結合先が P で次数 3/4 → 重み 1)。
                    // S, Se の S=O (スルホキシド、スルフィンアミド、スルホン) も同じ:
                    // CIP (IUPAC 2013 P-92.1.4.4) は S+–O− として扱い、O に S の複製を付けない
                    let weight = if bond_order == 2.0
                        && matches!(ctx.atomic_num[nbr], 15 | 16 | 34)
                        && (ctx.atom_bonds[nbr].len() == 3 || ctx.atom_bonds[nbr].len() == 4)
                    {
                        1
                    } else {
                        twice_bond_type(bond_order)
                    };
                    around.push((ranks[nbr], weight));
                }
                // 順位の高い隣から、重み回数だけ (rank+1) を並べ、H 1 つにつき 0 を足す
                around.sort_unstable_by_key(|x| std::cmp::Reverse(x.0));
                let from = keys.len();
                for &(rank, weight) in &around {
                    keys.extend(std::iter::repeat_n(rank + 1, weight as usize));
                }
                keys.extend(std::iter::repeat_n(0, ctx.n_h[i] as usize));
                key_of[i] = (from, keys.len());
            }
            let key = |i: usize| &keys[key_of[i].0..key_of[i].1];
            let tied = &mut order[group];
            tied.sort_by(|&a, &b| key(a).cmp(key(b)));
            for k in 0..tied.len() {
                if k > 0 && key(tied[k]) != key(tied[k - 1]) {
                    new_ranks += 1;
                }
                next[tied[k]] = new_ranks;
            }
            new_ranks += 1;
        }
        std::mem::swap(&mut ranks, &mut next);
        if new_ranks == num_ranks {
            break;
        }
        num_ranks = new_ranks;
    }
    ranks
}

/// SMILES 出現順のキラルタグを分子の結合リスト順基準に補正する
/// (AdjustAtomChiralityFlags 相当)。返り値: 補正済みタグ (graph atom idx →)。
fn adjusted_chiral_tags(g: &MoleculeGraph, ctx: &Ctx) -> HashMap<usize, Chirality> {
    let n = ctx.n;
    // parser bond idx → graph bond idx
    let mut bond_map: HashMap<(usize, usize), usize> = HashMap::new();
    for (ei, &(a, b, _)) in ctx.bonds.iter().enumerate() {
        bond_map.insert((a.min(b), a.max(b)), ei);
    }

    let mut tags = HashMap::new();
    for (pi, pa) in g.parsed.atoms.iter().enumerate() {
        let Some(chir) = pa.chirality else { continue };
        let Some(gi) = g.parser_to_graph[pi] else {
            continue;
        };
        if gi >= n {
            continue;
        }
        // SMILES 出現順のグラフ結合 id 列
        let mut smiles_order: Vec<usize> = Vec::new();
        let mut ok = true;
        // 原子に吸収された `[H]` の並びの位置
        let mut merged_h: Option<usize> = None;
        for (pos, &pb) in g.parsed.neighbor_order[pi].iter().enumerate() {
            let b = &g.parsed.bonds[pb];
            let (pa_i, pb_i) = (b.a, b.b);
            let (Some(x), Some(y)) = (g.parser_to_graph[pa_i], g.parser_to_graph[pb_i]) else {
                if merged_h.replace(pos).is_some() {
                    ok = false; // H が 2 個なら立体中心ではない
                    break;
                }
                continue;
            };
            match bond_map.get(&(x.min(y), x.max(y))) {
                Some(&ei) => smiles_order.push(ei),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        let mut n_swaps = swap_parity(&ctx.atom_bonds[gi], &smiles_order);

        // chiralAtomNeedsTagInversion 相当
        let degree = smiles_order.len();
        let explicit_h = pa.explicit_h.unwrap_or(0);
        let is_first = !g
            .parsed
            .bonds
            .iter()
            .any(|b| b.b == pi && b.ring_closure.is_none());
        // この原子に環閉じ数字が付いた数 (開き側・閉じ側どちらも)
        let n_closures = g.parsed.neighbor_order[pi]
            .iter()
            .filter(|&&pb| g.parsed.bonds[pb].ring_closure.is_some())
            .count();
        let has_fourth_valence = explicit_h == 1;
        let unsaturated = g.parsed.neighbor_order[pi].iter().any(|&pb| {
            matches!(
                g.parsed.bonds[pb].kind,
                BondKind::Double | BondKind::Triple | BondKind::Quadruple | BondKind::Aromatic
            )
        });
        if let Some(pos) = merged_h {
            // 残り 3 個に対する向きは `X[C@H](Y)Z` (H が 2 番目) が基準
            n_swaps += (pos + 1) % 2;
        } else if degree == 3
            && ((is_first && explicit_h == 1)
                || (!has_fourth_valence && n_closures == 1 && !unsaturated))
        {
            n_swaps += 1;
        }

        let tag = if n_swaps % 2 == 1 {
            match chir {
                Chirality::Anticlockwise => Chirality::Clockwise,
                Chirality::Clockwise => Chirality::Anticlockwise,
            }
        } else {
            chir
        };
        tags.insert(gi, tag);
    }
    tags
}

/// assignAtomChiralCodes 相当。(原子 idx, 'R'/'S') を返す。
fn atom_chiral_codes(g: &MoleculeGraph, ctx: &Ctx, ranks: &[usize]) -> Vec<(usize, char)> {
    let mut codes = Vec::new();
    let tags = adjusted_chiral_tags(g, ctx);
    for (&gi, &tag) in &tags {
        let nz_degree = ctx.atom_bonds[gi].len();
        let tnz_degree = nz_degree + ctx.n_h[gi] as usize;
        let anum = ctx.atomic_num[gi];

        // 正当な四面体中心の判定 (isAtomPotentialChiralCenter 相当)
        let legal =
            if !(3..=4).contains(&tnz_degree) || (nz_degree < 3 && !(anum == 15 || anum == 33)) {
                false
            } else if nz_degree == 3 {
                if ctx.n_h[gi] == 1 {
                    true // protium 隣接は MolFromSmiles 後には存在しない
                } else {
                    match anum {
                        7 => ctx.in_ring3[gi] || ctx.ring_bond_count[gi] >= 3,
                        15 | 33 => true,
                        16 | 34 => {
                            let val: f64 = ctx.atom_bonds[gi]
                                .iter()
                                .map(|&ei| ctx.bonds[ei].2 * g.bonds[ei].share(gi))
                                .sum::<f64>()
                                + ctx.n_h[gi] as f64;
                            val == 4.0 || (val == 3.0 && g.atoms[gi].formal_charge == 1)
                        }
                        _ => false,
                    }
                }
            } else {
                true
            };
        if !legal {
            continue;
        }
        // 隣接ランクの重複チェック
        let nbr_ranks: Vec<usize> = ctx.atom_bonds[gi]
            .iter()
            .map(|&ei| {
                let (a, b, _) = ctx.bonds[ei];
                ranks[if a == gi { b } else { a }]
            })
            .collect();
        let mut seen = nbr_ranks.clone();
        seen.sort_unstable();
        seen.dedup();
        if seen.len() != nbr_ranks.len() {
            continue; // hasDupes
        }

        // CIP ランク昇順に並べ替えるのに必要なスワップ数
        let mut sorted_bonds: Vec<(usize, usize)> = ctx.atom_bonds[gi]
            .iter()
            .map(|&ei| {
                let (a, b, _) = ctx.bonds[ei];
                (ranks[if a == gi { b } else { a }], ei)
            })
            .collect();
        sorted_bonds.sort_unstable();
        let probe: Vec<usize> = sorted_bonds.iter().map(|&(_, ei)| ei).collect();
        let mut n_swaps = swap_parity(&ctx.atom_bonds[gi], &probe);
        // 3 配位の中心では、4 つ目の (最低順位の) 近傍が暗黙の H でも孤立電子対
        // (スルホキシド、スルフィンアミド、ホスフィン、アジリジン N) でも同じ扱い
        if probe.len() == 3 && ctx.n_h[gi] <= 1 {
            n_swaps += 1;
        }
        let mut tag = tag;
        if n_swaps % 2 == 1 {
            tag = match tag {
                Chirality::Anticlockwise => Chirality::Clockwise,
                Chirality::Clockwise => Chirality::Anticlockwise,
            };
        }
        let code = match tag {
            Chirality::Anticlockwise => 'S',
            Chirality::Clockwise => 'R',
        };
        codes.push((gi, code));
    }
    codes
}

/// assignBondStereoCodes 相当。(結合 idx, 'E'/'Z') を返す。
fn bond_stereo_codes(g: &MoleculeGraph, ctx: &Ctx, ranks: &[usize]) -> Vec<(usize, char)> {
    let mut codes = Vec::new();
    // 方向結合 (グラフ結合 id → begin→end 向きの Up/Down)
    let mut dirs: Vec<Option<BondKind>> = vec![None; ctx.bonds.len()];
    {
        let mut bond_map: HashMap<(usize, usize), usize> = HashMap::new();
        for (ei, &(a, b, _)) in ctx.bonds.iter().enumerate() {
            bond_map.insert((a.min(b), a.max(b)), ei);
        }
        for b in &g.parsed.bonds {
            if !matches!(b.kind, BondKind::Up | BondKind::Down) {
                continue;
            }
            let (Some(x), Some(y)) = (g.parser_to_graph[b.a], g.parser_to_graph[b.b]) else {
                continue;
            };
            let Some(&ei) = bond_map.get(&(x.min(y), x.max(y))) else {
                continue;
            };
            // parsed は a→b 向き。グラフ結合の begin→end と逆なら反転
            let (gb, _, _) = ctx.bonds[ei];
            let kind = if gb == x {
                b.kind
            } else {
                match b.kind {
                    BondKind::Up => BondKind::Down,
                    BondKind::Down => BondKind::Up,
                    k => k,
                }
            };
            dirs[ei] = Some(kind);
        }
    }

    // findAtomNeighborDirHelper 相当
    let neighbor_dirs = |atom: usize, ref_ei: usize| -> Vec<(usize, Option<BondKind>)> {
        let mut nbrs: Vec<(usize, Option<BondKind>)> = Vec::new();
        let mut seen_dir = false;
        for &ei in &ctx.atom_bonds[atom] {
            if ei == ref_ei {
                continue;
            }
            let (a, b, _) = ctx.bonds[ei];
            let mut dir = dirs[ei];
            if let Some(d) = dir {
                seen_dir = true;
                // 原子から見て逆向きなら反転
                if atom != a {
                    dir = Some(match d {
                        BondKind::Up => BondKind::Down,
                        BondKind::Down => BondKind::Up,
                        k => k,
                    });
                }
            }
            nbrs.push((if a == atom { b } else { a }, dir));
        }
        if !seen_dir {
            return Vec::new();
        }
        if nbrs.len() == 2 && ranks[nbrs[0].0] == ranks[nbrs[1].0] {
            return Vec::new(); // 置換基が同一 → 立体なし
        }
        // 片側だけ方向がある場合は逆向きを補完
        if nbrs[0].1.is_none() && nbrs.len() > 1 {
            nbrs[0].1 = Some(match nbrs[1].1.expect("one dir set") {
                BondKind::Up => BondKind::Down,
                _ => BondKind::Up,
            });
        } else if nbrs.len() > 1 && nbrs[1].1.is_none() {
            nbrs[1].1 = Some(match nbrs[0].1.expect("one dir set") {
                BondKind::Up => BondKind::Down,
                _ => BondKind::Up,
            });
        }
        nbrs
    };

    for ei in 0..ctx.bonds.len() {
        let (beg, end, order) = ctx.bonds[ei];
        if order != 2.0 {
            continue;
        }
        // 8 員未満の環内二重結合は対象外
        if let Some(sz) = ctx.min_bond_ring[ei] {
            if sz < 8 {
                continue;
            }
        }
        let (db, de) = (ctx.atom_bonds[beg].len(), ctx.atom_bonds[end].len());
        if !(2..=3).contains(&db) || !(2..=3).contains(&de) {
            continue;
        }
        let beg_nbrs = neighbor_dirs(beg, ei);
        let end_nbrs = neighbor_dirs(end, ei);
        if beg_nbrs.is_empty() || end_nbrs.is_empty() {
            continue;
        }
        // 各側の最高ランク近傍を選ぶ
        let pick = |nbrs: &[(usize, Option<BondKind>)]| -> (usize, BondKind) {
            if nbrs.len() == 1 || ranks[nbrs[0].0] > ranks[nbrs[1].0] {
                (nbrs[0].0, nbrs[0].1.expect("dir"))
            } else {
                (nbrs[1].0, nbrs[1].1.expect("dir"))
            }
        };
        // 両隣接が同方向なら矛盾 → 立体なし
        let conflicting =
            |nbrs: &[(usize, Option<BondKind>)]| nbrs.len() == 2 && nbrs[0].1 == nbrs[1].1;
        if conflicting(&beg_nbrs) || conflicting(&end_nbrs) {
            continue;
        }
        let (_, beg_dir) = pick(&beg_nbrs);
        let (_, end_dir) = pick(&end_nbrs);
        codes.push((ei, if beg_dir == end_dir { 'Z' } else { 'E' }));
    }
    codes
}

/// CIP ランクを返す (kept 原子のみ)。
/// 配座生成 (conformer) が E/Z 幾何拘束の置換基選択に使う。
pub(crate) fn cip_ranks(g: &MoleculeGraph) -> Vec<usize> {
    let ctx = build_ctx(g);
    assign_cip_ranks(&ctx)
}

/// 立体化学の割当て (build_molecule_graph の最終段で呼ぶ)。
pub(crate) fn assign_stereochemistry(g: &mut MoleculeGraph) {
    let has_chirality = g.parsed.atoms.iter().any(|a| a.chirality.is_some());
    let has_dirs = g
        .parsed
        .bonds
        .iter()
        .any(|b| matches!(b.kind, BondKind::Up | BondKind::Down));
    if !has_chirality && !has_dirs {
        return;
    }
    let ctx = build_ctx(g);
    let ranks = assign_cip_ranks(&ctx);
    if has_chirality {
        for (atom, code) in atom_chiral_codes(g, &ctx, &ranks) {
            g.atoms[atom].chiral_tag = Some(code);
        }
    }
    if has_dirs {
        for (bond, code) in bond_stereo_codes(g, &ctx, &ranks) {
            g.bonds[bond].stereo = Some(code);
        }
    }
}

/// SMILES で指定された立体を、同順位の無い順位に対する R/S・E/Z で表したもの。
///
/// CIP で同順位の置換基を持つ中心 (1,4-二置換シクロヘキサンの cis/trans など) は
/// R/S を持たず `chiral_tag` に残らないが、InChI はそこも区別する。順位の同点を
/// 原子 idx で割ってしまえば、どの中心も「この順位に対する R/S」で表せる。
/// 同順位の無い中心では CIP の値そのものになる。
pub(crate) struct StereoReference {
    pub ranks: Vec<usize>,
    pub atoms: Vec<Option<char>>,
    pub bonds: HashMap<(usize, usize), char>,
}

pub(crate) fn stereo_reference(g: &MoleculeGraph) -> StereoReference {
    let ctx = build_ctx(g);
    let n = ctx.n;
    let ranks: Vec<usize> = assign_cip_ranks(&ctx)
        .into_iter()
        .enumerate()
        .map(|(i, r)| r * n + i)
        .collect();
    let mut atoms: Vec<Option<char>> = g.atoms.iter().map(|a| a.chiral_tag).collect();
    for (atom, code) in atom_chiral_codes(g, &ctx, &ranks) {
        atoms[atom].get_or_insert(code);
    }
    let key = |bi: usize| {
        let b = &g.bonds[bi];
        (b.begin_idx.min(b.end_idx), b.begin_idx.max(b.end_idx))
    };
    let mut bonds: HashMap<(usize, usize), char> = (0..g.bonds.len())
        .filter_map(|bi| g.bonds[bi].stereo.map(|c| (key(bi), c)))
        .collect();
    for (bond, code) in bond_stereo_codes(g, &ctx, &ranks) {
        bonds.entry(key(bond)).or_insert(code);
    }
    StereoReference {
        ranks,
        atoms,
        bonds,
    }
}

/// SMILES に書かれた立体を、CIP 順位を介さず原子 idx だけで表したもの。
///
/// 付加 H や孤立電子対を含む中心、CIP で同順位の中心 (1,4-二置換シクロヘキサン)、
/// `[H]/N=C(...)` のように H を基準にした二重結合も落とさない。
#[derive(Debug, Clone, Default)]
pub struct WrittenStereo {
    /// (中心, 4 点, 向き)。4 点の符号付き体積 (p1−p4)·((p2−p4)×(p3−p4)) が
    /// 正なら `true`。3 配位の中心では第 4 点が中心自身。
    pub centers: Vec<(usize, [usize; 4], bool)>,
    /// (i, j, k, l) は i−j=k−l。i と l が同じ側なら `true`。
    pub bonds: Vec<([usize; 4], bool)>,
}

/// SMILES の `@` と `/` `\` をグラフの原子 idx に対する向きとして読む。
pub fn written_stereo(g: &MoleculeGraph) -> WrittenStereo {
    let mut out = WrittenStereo::default();
    let ctx = build_ctx(g);
    let the_h = |a: usize| {
        let mut hs = g.adjacency[a].iter().copied().filter(|&x| x >= ctx.n);
        match (hs.next(), hs.next()) {
            (Some(h), None) => Some(h),
            _ => None,
        }
    };
    let mut tags: Vec<(usize, Chirality)> = adjusted_chiral_tags(g, &ctx).into_iter().collect();
    tags.sort_unstable_by_key(|t| t.0);
    for (c, tag) in tags {
        let kept: Vec<usize> = g.adjacency[c]
            .iter()
            .copied()
            .filter(|&x| x < ctx.n)
            .collect();
        let ccw = tag == Chirality::Anticlockwise;
        match kept[..] {
            [a, b, x, y] if g.adjacency[c].len() == 4 => out.centers.push((c, [y, x, b, a], ccw)),
            [a, b, x] => match g.adjacency[c].len() {
                3 => out.centers.push((c, [x, b, a, c], !ccw)),
                4 => {
                    let h = the_h(c).expect("one H");
                    out.centers.push((c, [x, b, a, h], !ccw));
                }
                _ => {}
            },
            _ => {}
        }
    }

    // 原子から見て上側 (`/` で出ていく) の置換基か: 原子 → (置換基, 上か)
    let mut side: HashMap<usize, (usize, bool)> = HashMap::new();
    for b in &g.parsed.bonds {
        let up = match b.kind {
            BondKind::Up => true,
            BondKind::Down => false,
            _ => continue,
        };
        let map = |p: usize, other: usize| {
            g.parser_to_graph[p].or_else(|| g.parser_to_graph[other].and_then(the_h))
        };
        let (Some(x), Some(y)) = (map(b.a, b.b), map(b.b, b.a)) else {
            continue;
        };
        side.entry(x).or_insert((y, up));
        side.entry(y).or_insert((x, !up));
    }
    for (ei, b) in g.bonds.iter().enumerate() {
        if b.bond_order != 2.0
            || ctx
                .min_bond_ring
                .get(ei)
                .copied()
                .flatten()
                .is_some_and(|s| s < 8)
        {
            continue;
        }
        let (j, k) = (b.begin_idx, b.end_idx);
        if let (Some(&(i, u)), Some(&(l, v))) = (side.get(&j), side.get(&k)) {
            if i != k && l != j && i != l {
                out.bonds.push(([i, j, k, l], u == v));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use crate::graph::build_molecule_graph;

    fn cip(smiles: &str) -> Vec<(usize, char)> {
        let g = build_molecule_graph(smiles).expect("valid");
        g.atoms
            .iter()
            .filter_map(|a| a.chiral_tag.map(|c| (a.idx, c)))
            .collect()
    }

    fn ez(smiles: &str) -> Vec<char> {
        let g = build_molecule_graph(smiles).expect("valid");
        g.bonds.iter().filter_map(|b| b.stereo).collect()
    }

    #[test]
    fn alanine() {
        // L-アラニン = (S)、D-アラニン = (R)
        assert_eq!(cip("N[C@@H](C)C(=O)O"), vec![(1, 'S')]);
        assert_eq!(cip("N[C@H](C)C(=O)O"), vec![(1, 'R')]);
    }

    #[test]
    fn smiles_start_chirality() {
        // 先頭原子 + 明示 H の特例 (RDKit 実測):
        // [C@@H](Cl)(F)Br は S で、Cl[C@H](F)Br と同じ分子 (Cl[C@@H] は R)
        assert_eq!(cip("[C@@H](Cl)(F)Br"), vec![(0, 'S')]);
        assert_eq!(cip("Cl[C@@H](F)Br"), vec![(1, 'R')]);
        assert_eq!(cip("Cl[C@H](F)Br"), vec![(1, 'S')]);
    }

    #[test]
    fn explicit_hydrogen_neighbor_keeps_chirality() {
        let inchi = |s: &str| crate::inchi::inchi_of(s).unwrap();
        let base = inchi("N[C@H](C)O");
        for same in [
            "N[C@]([H])(C)O",
            "N[C@](C)(O)[H]",
            "N[C@@](C)([H])O",
            "[H][C@](N)(O)C",
        ] {
            assert_eq!(inchi(same), base, "{same}");
        }
        assert_eq!(
            inchi("O1C[C@]1(C)[H]"),
            "InChI=1S/C3H6O/c1-3-2-4-3/h3H,2H2,1H3/t3-/m1/s1"
        );
    }

    #[test]
    fn ring_closure_chirality() {
        // 環閉じ数字を含むキラル中心 (RDKit 実測: S)
        assert_eq!(cip("C[C@H]1CCCO1"), vec![(1, 'S')]);
    }

    #[test]
    fn sulfoxide_lone_pair() {
        // 孤立電子対は最低順位 (O > aryl > iPr): PubChem の (R)-propan-2-ylsulfinyl
        assert_eq!(cip("CC(C)[S@@](=O)c1ccccc1"), vec![(3, 'R')]);
        assert_eq!(cip("CC(C)[S@](=O)c1ccccc1"), vec![(3, 'S')]);
        // (R)-methylsulfinyl on N (PubChem: N(...)[S@](=O)C)
        assert_eq!(cip("CN[S@](=O)C"), vec![(2, 'R')]);
        // S=O の O には S の複製を付けない: 環の O (C を持つ) > =O > N
        // (PubChem: (2S)-5-methyl-...-1,2lambda4,3-oxathiazolidin-2-one)
        assert_eq!(cip("N1[S@@](=O)OCC1"), vec![(1, 'S')]);
    }

    #[test]
    fn non_stereocenter_cleaned() {
        // 同一置換基 2 つ → CIP コードなし
        assert!(cip("C[C@H](C)O").is_empty());
    }

    #[test]
    fn double_bond_stereo() {
        assert_eq!(ez("F/C=C/F"), vec!['E']);
        assert_eq!(ez("F/C=C\\F"), vec!['Z']);
        assert_eq!(ez("C/C=C\\C"), vec!['Z']);
        // 方向結合なし → 立体なし
        assert!(ez("CC=CC").is_empty());
        // 小さい環内の二重結合は対象外
        assert!(ez("C1/C=C\\CC1").is_empty());
    }
}
