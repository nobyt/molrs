//! 構造の正規化 (I10、I136 で公式 InChI の忠実な移植に置き換え)。
//!
//! 1. 描き方の揺れをそろえ、金属結合を切る ([`super::preclean`])
//! 2. 成分ごとにプロトンを出し入れし、可動 H 群を求める ([`super::taut`])
//! 3. 結果の電荷・H 数・結合次数でグラフを作り直す
//!
//! 重原子のインデックスは保存する (0..n_heavy) ため `parsed`/`parser_to_graph` と
//! CIP ランク・立体タグは有効なまま使える。

use super::network::Atom;
use super::{preclean, taut};
use crate::graph::{AtomInfo, BondInfo, MoleculeGraph};
use std::collections::{HashMap, HashSet};

/// 可動 H 群: (端点の原子, 可動 H 数, 負電荷数)。
pub(crate) type MobileGroup = (Vec<usize>, u8, u8);

/// 正規化の結果。
pub(crate) struct Normalized {
    pub graph: MoleculeGraph,
    /// 外したプロトン数 - 付けたプロトン数 (`/p`)
    pub p: i32,
    pub groups: Vec<MobileGroup>,
    /// E/Z を持てる結合 (小さい idx, 大きい idx)
    pub stereo_bonds: HashSet<(usize, usize)>,
}

/// 重原子の連結成分 (原子 idx の昇順)。
fn components(at: &[Atom]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; at.len()];
    let mut out = Vec::new();
    for start in 0..at.len() {
        if std::mem::replace(&mut seen[start], true) {
            continue;
        }
        let mut comp = vec![start];
        let mut k = 0;
        while k < comp.len() {
            for &x in &at[comp[k]].nbr {
                if !std::mem::replace(&mut seen[x], true) {
                    comp.push(x);
                }
            }
            k += 1;
        }
        comp.sort_unstable();
        out.push(comp);
    }
    out
}

/// 不対電子の数を C の `radical` (2 = 1 個, 3 = 2 個) にする。
///
/// 角括弧で書かれた原子だけが対象で、最外殻電子の数え方は RDKit の
/// `assignRadicals` と同じ。
fn radical(a: &Atom, bracket: bool) -> u8 {
    let outer = match a.el {
        5 => 3,
        6 | 14 | 32 => 4,
        7 | 15 | 33 => 5,
        8 | 16 | 34 | 52 => 6,
        9 | 17 | 35 | 53 => 7,
        _ => return 0,
    };
    if !bracket {
        return 0;
    }
    let total = a.cbv + a.num_h;
    let n = (8 - outer - total + a.charge).min(outer - total - a.charge);
    match n {
        1 => 2,
        2 => 3,
        _ => 0,
    }
}

/// グラフの重原子を C の `inp_ATOM` に相当する配列にする。
fn load(g: &MoleculeGraph, n_heavy: usize) -> Vec<Atom> {
    let mut at: Vec<Atom> = (0..n_heavy)
        .map(|i| {
            let mut a = Atom {
                el: g.atoms[i].atomic_num,
                charge: i32::from(g.atoms[i].formal_charge),
                ..Atom::default()
            };
            for &x in &g.adjacency[i] {
                if g.atoms[x].symbol == "H" {
                    a.num_h += 1;
                    if let Some(m) = super::isotope::Isotopes::hydrogen(g, x) {
                        a.iso_h[usize::from(m - 1).min(2)] += 1;
                    }
                }
            }
            a
        })
        .collect();
    for (b, &order) in g.bonds.iter().zip(&g.kekule_bond_orders) {
        let (i, j) = (b.begin_idx, b.end_idx);
        if i < n_heavy && j < n_heavy {
            let order = (order.round() as u8).clamp(1, 3);
            for (x, y) in [(i, j), (j, i)] {
                at[x].nbr.push(y);
                at[x].bt.push(order);
                at[x].cbv += i32::from(order);
            }
        }
    }
    for (k, slot) in g.parser_to_graph.iter().enumerate() {
        if let (Some(i), Some(p)) = (slot.filter(|&i| i < n_heavy), g.parsed.atoms.get(k)) {
            at[i].radical = radical(&at[i], p.bracket);
        }
    }
    at
}

/// `original` の電荷・H・結合を正規化し、`disconnected` (金属結合を切った
/// 同じ分子) の形に書き戻す。
pub(crate) fn normalize(original: &MoleculeGraph, disconnected: &MoleculeGraph) -> Normalized {
    let n_heavy = original.atoms.iter().filter(|a| a.symbol != "H").count();
    // 重原子が先頭に連続していることを前提 (build_molecule_graph の不変条件)
    if (0..n_heavy).any(|i| original.atoms[i].symbol == "H") {
        return Normalized { graph: disconnected.clone(), p: 0, groups: Vec::new(), stereo_bonds: HashSet::new() };
    }
    let mut at = load(original, n_heavy);
    preclean::fix_odd_things(&mut at);
    if preclean::disconnect_metals(&mut at) {
        preclean::remove_ion_pairs(&mut at);
    }
    let mut p = 0;
    let mut groups = Vec::new();
    let mut stereo_bonds = HashSet::new();
    let mut orders: HashMap<(usize, usize), f64> = HashMap::new();
    let mut local = vec![0; n_heavy];
    for comp in components(&at) {
        for (k, &i) in comp.iter().enumerate() {
            local[i] = k;
        }
        let mut part: Vec<Atom> = comp
            .iter()
            .map(|&i| {
                let mut a = at[i].clone();
                a.nbr.iter_mut().for_each(|x| *x = local[*x]);
                a
            })
            .collect();
        let out = taut::normalize_component(&mut part);
        p += out.removed;
        stereo_bonds.extend(out.stereo_bonds.iter().map(|&(a, b)| (comp[a], comp[b])));
        for (k, &i) in comp.iter().enumerate() {
            at[i].charge = part[k].charge;
            at[i].num_h = part[k].num_h;
            for (&x, &o) in part[k].nbr.iter().zip(&out.orders[k]) {
                orders.insert((i, comp[x]), f64::from(o));
            }
        }
        groups.extend(out.groups.into_iter().map(|(eps, h, neg)| {
            (eps.into_iter().map(|k| comp[k]).collect::<Vec<_>>(), h, neg)
        }));
    }
    let graph = rebuild(disconnected, &at, &orders);
    Normalized { graph, p, groups, stereo_bonds }
}

/// 正規化した電荷・H 数・結合次数でグラフを作り直す。
fn rebuild(
    g: &MoleculeGraph,
    at: &[Atom],
    orders: &HashMap<(usize, usize), f64>,
) -> MoleculeGraph {
    let n_heavy = at.len();
    // 重原子 (電荷を調整)
    let mut atoms: Vec<AtomInfo> = Vec::with_capacity(n_heavy);
    for (a, new) in g.atoms.iter().zip(at) {
        let mut a = a.clone();
        a.formal_charge = new.charge as i8;
        atoms.push(a);
    }
    // 重原子-重原子結合 (次数は正規化後のケクレ構造)
    let mut bonds: Vec<BondInfo> = Vec::new();
    let mut kekule: Vec<f64> = Vec::new();
    for (bi, b) in g.bonds.iter().enumerate() {
        if b.begin_idx < n_heavy && b.end_idx < n_heavy {
            let mut b = b.clone();
            let order = orders
                .get(&(b.begin_idx, b.end_idx))
                .copied()
                .unwrap_or(g.kekule_bond_orders[bi]);
            if order != g.kekule_bond_orders[bi] && b.bond_order != 1.5 {
                b.bond_order = order;
            }
            bonds.push(b);
            kekule.push(order);
        }
    }
    // H ノードを再付加。`crate::stereo::build_ctx` は「明示的に解析された原子
    // (`parser_to_graph` に対応あり) はグラフ先頭の連続範囲を占める」という
    // 不変条件に依存している (同位体を持ちうる原子だけを CIP ランクのノードに
    // 含め、残りの暗黙 H は `n_h` カウントに畳み込むため)。そのため単純に
    // 「重原子の出現順」で再構築すると、明示同位体 H (`[2H]` 等) が暗黙 H の
    // 間に紛れ込み、その不変条件と `parser_to_graph` の対応 (`h_remap`) の
    // 両方が壊れる。ここでは 2 パスに分け、明示原子を先に (元の解析順を保った
    // まま) 重原子の直後へ詰め、暗黙 H は必ず末尾に回す。
    let mut h_remap: HashMap<usize, usize> = HashMap::new();
    let mut remaining: Vec<i32> = at.iter().map(|a| a.num_h).collect();
    // パス 1: 明示的に解析された H (同位体標識の有無を問わない) を、元の解析順
    // のまま先頭寄りに詰め直す。`fh` を超えた分 (脱プロトン等で消えた原子) は
    // 対応なしのまま置き去りにする — `h_remap` に入らないので、後段の
    // `parser_to_graph` 再構築で自動的に `None` になる。
    for slot in &g.parser_to_graph {
        let Some(old_gi) = *slot else { continue };
        if old_gi >= g.atoms.len() || g.atoms[old_gi].symbol != "H" {
            continue;
        }
        let Some(&owner) = g.adjacency[old_gi].iter().find(|&&nb| nb < n_heavy) else {
            continue; // 孤立 H (重原子に結合しない) は別扱い
        };
        if remaining[owner] <= 0 {
            continue;
        }
        remaining[owner] -= 1;
        let h_idx = atoms.len();
        h_remap.insert(old_gi, h_idx);
        atoms.push(AtomInfo {
            idx: h_idx,
            symbol: "H".into(),
            atomic_num: 1,
            is_aromatic: false,
            in_ring: false,
            num_hs: 0,
            chiral_tag: None,
            formal_charge: 0,
        });
        bonds.push(BondInfo {
            begin_idx: owner,
            end_idx: h_idx,
            bond_order: 1.0,
            stereo: None,
            dative: false,
        });
        kekule.push(1.0);
    }
    // 金属切断で生じた孤立 H (どの重原子にも結合しない) は独立成分として
    // 保持する必要がある (`[BiH3]` → `Bi.3H`)。パス 1 は重原子に結合した H
    // しか再生成しないため、ここで補う (I20)。これも「明示的に解析された
    // 原子」の一種なので、暗黙 H を埋めるパス 2 より**前**に置いて、明示原子の
    // 連続範囲 (`build_ctx` の不変条件) を維持する。
    for old in 0..g.atoms.len() {
        let is_lone_h = g.atoms[old].symbol == "H"
            && !g.adjacency[old].iter().any(|&nb| g.atoms[nb].symbol != "H");
        if !is_lone_h {
            continue;
        }
        let h_idx = atoms.len();
        h_remap.insert(old, h_idx);
        atoms.push(AtomInfo {
            idx: h_idx,
            symbol: "H".into(),
            atomic_num: 1,
            is_aromatic: false,
            in_ring: false,
            num_hs: 0,
            chiral_tag: None,
            // 金属水素化物切断由来の孤立 H は元々中性だが、`[H-]` のように
            // 入力 SMILES 自体が孤立 H に電荷を持たせている場合もある
            // (`[H-].C(=O)O[O-].[K+]` 等) — 電荷を保持しないと /q 層から
            // 丸ごと消えてしまう。
            formal_charge: g.atoms[old].formal_charge,
        });
    }
    // 孤立 H 同士の結合 (水素分子 `[H][H]`) は成分としてまとめる必要があるので
    // 保持する。金属水素化物由来の H は互いに結合していないので何も増えない。
    for (bi, b) in g.bonds.iter().enumerate() {
        if let (Some(&i), Some(&j)) = (h_remap.get(&b.begin_idx), h_remap.get(&b.end_idx)) {
            bonds.push(BondInfo {
                begin_idx: i,
                end_idx: j,
                bond_order: b.bond_order,
                stereo: None,
                dative: false,
            });
            kekule.push(g.kekule_bond_orders[bi]);
        }
    }
    // パス 2: 残り (真に新規のプロトン、または暗黙 H) を重原子順に追加。明示
    // 原子 (パス 1 + 孤立 H) より必ず後ろに来るようにする。
    for (i, &rem) in remaining.iter().enumerate() {
        for _ in 0..rem.max(0) {
            let h_idx = atoms.len();
            atoms.push(AtomInfo {
                idx: h_idx,
                symbol: "H".into(),
                atomic_num: 1,
                is_aromatic: false,
                in_ring: false,
                num_hs: 0,
                chiral_tag: None,
                formal_charge: 0,
            });
            bonds.push(BondInfo {
                begin_idx: i,
                end_idx: h_idx,
                bond_order: 1.0,
                stereo: None,
                dative: false,
            });
            kekule.push(1.0);
        }
    }
    // idx を振り直し (重原子は不変、H は末尾)
    for (i, a) in atoms.iter_mut().enumerate() {
        a.idx = i;
    }
    let mut adjacency = vec![Vec::new(); atoms.len()];
    let mut bond_orders = HashMap::new();
    for b in &bonds {
        adjacency[b.begin_idx].push(b.end_idx);
        adjacency[b.end_idx].push(b.begin_idx);
        bond_orders.insert(
            (b.begin_idx.min(b.end_idx), b.begin_idx.max(b.end_idx)),
            b.bond_order,
        );
    }

    // parser_to_graph も H の再番号に合わせて付け替える。重原子はインデックス
    // 不変なのでそのまま、H は `h_remap` にあれば新番号、無ければ (プロトン化/
    // 脱プロトンで消えた原子) 対応なしとして None にする — さもないと
    // 同位体層 (`/i`) が古い番号のまま別の H を指してしまう (I63)。
    let parser_to_graph: Vec<Option<usize>> = g
        .parser_to_graph
        .iter()
        .map(|old| {
            old.and_then(|old_gi| {
                if old_gi < n_heavy {
                    Some(old_gi)
                } else {
                    h_remap.get(&old_gi).copied()
                }
            })
        })
        .collect();

    MoleculeGraph {
        atoms,
        bonds,
        adjacency,
        bond_orders,
        ring_atom_sets: g.ring_atom_sets.clone(),
        kekule_bond_orders: kekule,
        parsed: g.parsed.clone(),
        parser_to_graph,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    fn qp(smiles: &str) -> (i32, i32, String) {
        let g = build_molecule_graph(smiles).unwrap();
        let n = normalize(&g, &g);
        let q = n.graph.atoms.iter().map(|a| i32::from(a.formal_charge)).sum();
        (q, n.p, super::super::formula::formula_layer(&n.graph, &n.groups))
    }

    #[test]
    fn carboxylate_adds_h() {
        let (q, p, f) = qp("CC(=O)[O-]");
        assert_eq!((q, p), (0, -1));
        assert_eq!(f, "C2H4O2"); // 中性酸の式
    }

    #[test]
    fn dicarboxylate() {
        let (q, p, _) = qp("O=C([O-])[O-]");
        assert_eq!((q, p), (0, -2));
    }

    #[test]
    fn ammonium_removes_h() {
        let (q, p, f) = qp("C[NH3+]");
        assert_eq!((q, p), (0, 1));
        assert_eq!(f, "CH5N"); // 中性アミン
    }

    #[test]
    fn quaternary_keeps_charge() {
        let (q, p, f) = qp("C[N+](C)(C)C");
        assert_eq!((q, p), (1, 0));
        assert_eq!(f, "C4H12N");
    }

    #[test]
    fn neutral_unchanged() {
        let (q, p, f) = qp("CCO");
        assert_eq!((q, p), (0, 0));
        assert_eq!(f, "C2H6O");
    }

    /// I41: 負電荷の隣が N (ヒドロキシルアミン型 N-O 結合) や非酸性中心
    /// (亜ヒ酸の As) だとプロトン化しない。共有結合したハロゲン化物
    /// (ブロモニウム型) も同様。一方、酸性中心が S/P 以外 (亜硝酸の N、
    /// 過塩素酸の Cl、亜セレン酸の Se、ヒ酸の As) でも二重結合 O/S さえ
    /// あれば通常どおりプロトン化する。
    #[test]
    fn protonation_neighbor_matters() {
        // ヒドロキシルアミン型: N-O 結合の O はプロトン化しない
        let (q, _, f) = qp("N[O-]");
        assert_eq!(q, -1, "N[O-]: {f}");
        // 亜ヒ酸: As が二重結合を持たない → プロトン化しない
        let (q, _, _) = qp("[O-][As]([O-])[O-]");
        assert_eq!(q, -3);
        // ヒ酸: As が二重結合 O を持つ → 通常どおりプロトン化
        let (q, _, f) = qp("O[As](=O)([O-])[O-]");
        assert_eq!(q, 0, "arsenic acid: {f}");
        assert_eq!(f, "AsH3O4");
        // 亜硝酸・過塩素酸も同様に酸性中心として扱う (中心 N/Cl 自身に
        // 二重結合 O/S があれば、その中心が S/P でなくてもプロトン化する)
        let (q, _, f) = qp("N(=O)[O-]");
        assert_eq!(q, 0, "nitrite: {f}");
        let (q, _, f) = qp("[O-]Cl(=O)(=O)=O");
        assert_eq!(q, 0, "perchlorate: {f}");
    }

    /// I41: N⁻ (脱プロトン化アミン) は炭素に結合していても通常プロトン化しない
    /// — カルボキシラート/スルホン酸型の O⁻/S⁻ とは異なり、実 InChI は
    /// アミド/アミン型アニオンを恒久電荷のまま残す。
    #[test]
    fn amine_anion_stays_charged() {
        let (q, _, _) = qp("CC[NH-]");
        assert_eq!(q, -1);
    }

    /// I41: アミジニウム/グアニジニウム型リレー。環内 N+ 自身は H を持たない
    /// が、可動 H 群のもう一方の端点 (環外 NH2) から 1 個を代わりに除去し、
    /// N+ の電荷も同時に消える (`/p+1`、恒久電荷は残らない)。
    #[test]
    fn amidinium_relay_removes_group_h() {
        let g = build_molecule_graph("CCC(=O)C[N+]1=C(OC2=C1CCCC2)N").unwrap();
        let h = crate::inchi::to_inchi(&g).unwrap();
        assert!(h.ends_with("/p+1"), "got: {h}");
        assert!(!h.contains("/q"), "got: {h}");
    }

    /// I41: 金属との異方開裂で電荷を得た O/N/S 等 (ハロゲン以外) は
    /// プロトン化せず恒久電荷として残す (`COCCO[Hg]` の実 InChI は
    /// `/q-1;+1`)。ハロゲン化物 (`C[Hg]Cl`) は対象外で通常どおり
    /// プロトン化する。
    #[test]
    fn metal_locked_heteroatom_stays_charged() {
        let h = crate::inchi::inchi_of("COCCO[Hg]").unwrap();
        assert!(h.contains("/q-1;+1"), "got: {h}");
        let h = crate::inchi::inchi_of("C[Hg]Cl").unwrap();
        assert!(h.contains("/p-1"), "got: {h}");
    }

    /// I61: ヒドロキシルアミニウム型 (N が唯一の重原子隣接として O だけを
    /// 持つ陽イオン `[NH3+]O`・`[NH3+]OC`) は脱プロトンせず `/q` のまま
    /// 残す。N が O 以外の重原子 (C・N) にも結合していれば通常どおり
    /// `/p` で脱プロトンする。
    #[test]
    fn hydroxylammonium_stays_charged() {
        let h = crate::inchi::inchi_of("[NH3+]O").unwrap();
        assert_eq!(h, "InChI=1S/H4NO/c1-2/h2H,1H3/q+1");
        let h = crate::inchi::inchi_of("[NH3+]OC").unwrap();
        assert_eq!(h, "InChI=1S/CH6NO/c1-3-2/h1-2H3/q+1");
        // N が O 以外にも重原子隣接を持てば脱プロトンする
        let h = crate::inchi::inchi_of("C[NH2+]O").unwrap();
        assert!(h.ends_with("/p+1"), "got: {h}");
        let h = crate::inchi::inchi_of("[NH3+]N").unwrap();
        assert!(h.ends_with("/p+1"), "got: {h}");
    }
}

