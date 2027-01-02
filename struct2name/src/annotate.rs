//! IUPAC 名の部分文字列 (バイト範囲) と入力構造の原子・結合の対応付け。
//!
//! `name2struct::parse` が組み立てた構造 (`Structure`) の各スパンアノテーションを、
//! 立体整合性付きのグラフ同型写像で入力 `MoleculeGraph` の保持原子 (`0..n_kept`) へ写す。

use std::collections::{BTreeMap, HashMap};
use std::ops::Range;

use molrs::graph::MoleculeGraph;
use name2struct::structure::{StereoDescriptor, StereoMode};
use name2struct::ParseResult;

pub use name2struct::structure::AnnotationKind;

use crate::mol::{key, Mol};
use crate::NameError;

/// 入力構造から生成した IUPAC 名と、名前の部分文字列 ↔ 入力原子・結合の対応。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotatedName {
    /// 生成された IUPAC 名。
    pub name: String,
    /// 入力 SMILES の保持原子数 (重原子および独立した明示 H の数、`0..atom_count`)。
    pub atom_count: usize,
    /// 名前のバイト範囲 (`0..name.len()`) と入力原子・結合の対応。
    /// 開始位置昇順、同じ開始位置では範囲が広い順 (外側→内側) で整列済み。
    pub annotations: Vec<NameAnnotation>,
    /// 各入力原子 (`0..atom_count`) に割り当てられた IUPAC ロカント (あれば)。
    pub atom_locants: Vec<Option<String>>,
}

/// 名前の 1 つの部分文字列と、対応する入力原子・結合。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameAnnotation {
    /// `name` 上のバイト範囲 (`start..end`)。
    pub span: Range<usize>,
    /// この部分文字列の役割。
    pub kind: AnnotationKind,
    /// 対応する入力原子インデックス (`0..atom_count`、昇順・重複なし)。
    pub atoms: Vec<usize>,
    /// 対応する入力結合 (端点ペア `[u, v]`、`u < v`、昇順・重複なし)。
    pub bonds: Vec<[usize; 2]>,
}

impl AnnotatedName {
    /// アノテーションが指す名前中の部分文字列。
    pub fn text<'a>(&'a self, ann: &NameAnnotation) -> &'a str {
        &self.name[ann.span.clone()]
    }

    /// 特定の入力原子 (`0..atom_count`) に対応するアノテーション一覧。
    pub fn annotations_for_atom(&self, atom: usize) -> Vec<&NameAnnotation> {
        self.annotations.iter().filter(|a| a.atoms.contains(&atom)).collect()
    }

    /// 名前中のバイト位置 `byte_offset` を含むアノテーション一覧 (外側→内側)。
    pub fn annotations_at(&self, byte_offset: usize) -> Vec<&NameAnnotation> {
        self.annotations
            .iter()
            .filter(|a| a.span.start <= byte_offset && byte_offset < a.span.end)
            .collect()
    }

    /// JSON 文字列にシリアライズする (外部依存なし)。
    pub fn to_json(&self) -> String {
        let locants: Vec<String> = self
            .atom_locants
            .iter()
            .map(|l| l.as_deref().map(esc).unwrap_or_else(|| "null".into()))
            .collect();
        let anns: Vec<String> = self
            .annotations
            .iter()
            .map(|a| {
                let atoms: Vec<String> = a.atoms.iter().map(|i| i.to_string()).collect();
                let bonds: Vec<String> = a.bonds.iter().map(|b| format!("[{},{}]", b[0], b[1])).collect();
                format!(
                    "{{\"span\":[{},{}],\"text\":{},\"kind\":{},\"atoms\":[{}],\"bonds\":[{}]}}",
                    a.span.start,
                    a.span.end,
                    esc(self.text(a)),
                    esc(a.kind.as_str()),
                    atoms.join(","),
                    bonds.join(",")
                )
            })
            .collect();
        format!(
            "{{\"name\":{},\"atom_count\":{},\"atom_locants\":[{}],\"annotations\":[{}]}}",
            esc(&self.name),
            self.atom_count,
            locants.join(","),
            anns.join(",")
        )
    }
}

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

// ----------------------------------------------------------------------
// グラフ同型写像 (name2struct::Structure → molrs::MoleculeGraph)
// ----------------------------------------------------------------------

#[derive(Clone)]
struct FlatAtom {
    el: String,
    charge: i8,
    iso: Option<u16>,
    h: u8,
    rs: Option<char>,
}

#[derive(Clone)]
struct FlatGraph {
    atoms: Vec<FlatAtom>,
    /// adj[u] = [(v, order, is_aromatic)]
    adj: Vec<Vec<(usize, u8, bool)>>,
    /// (u.min(v), u.max(v)) -> 'E'/'Z'
    ez: HashMap<(usize, usize), char>,
    /// (comp_idx, copy_idx, local_atom_idx) — クエリ側のみ使用
    origin: Vec<(usize, u32, usize)>,
}

impl FlatGraph {
    fn from_structure(r: &ParseResult) -> FlatGraph {
        let mut atoms = Vec::new();
        let mut adj = Vec::new();
        let mut ez = HashMap::new();
        let mut origin = Vec::new();
        for (ci, c) in r.structure.components.iter().enumerate() {
            let count = c.count.max(1);
            for copy in 0..count {
                let off = atoms.len();
                let mut rs_map: HashMap<usize, char> = HashMap::new();
                for st in &c.stereo {
                    match st {
                        StereoDescriptor::Tetrahedral { atom, cip, mode } if *mode == StereoMode::Absolute => {
                            rs_map.insert(*atom, *cip);
                        }
                        StereoDescriptor::DoubleBond { a, b, cip, .. } if *a < c.atoms.len() && *b < c.atoms.len() => {
                            ez.insert(key(off + *a, off + *b), *cip);
                        }
                        _ => {}
                    }
                }
                for (ai, a) in c.atoms.iter().enumerate() {
                    atoms.push(FlatAtom {
                        el: a.element.clone(),
                        charge: a.charge,
                        iso: a.isotope,
                        h: a.hydrogens,
                        rs: rs_map.get(&ai).copied(),
                    });
                    adj.push(Vec::new());
                    origin.push((ci, copy, ai));
                }
                for b in &c.bonds {
                    let (x, y) = (off + b.a, off + b.b);
                    let ord = b.order.as_u8();
                    adj[x].push((y, ord, false));
                    adj[y].push((x, ord, false));
                }
            }
        }
        FlatGraph { atoms, adj, ez, origin }
    }

    fn from_input(g: &MoleculeGraph) -> FlatGraph {
        let n_kept = g.parser_to_graph.iter().flatten().count();
        let mut back: Vec<Option<usize>> = vec![None; n_kept];
        for (pi, gi) in g.parser_to_graph.iter().enumerate() {
            if let Some(gi) = gi {
                if *gi < n_kept {
                    back[*gi] = Some(pi);
                }
            }
        }
        let (rs_list, ez_map) = Mol::stereo_on_graph(g);
        let mut atoms = Vec::with_capacity(n_kept);
        for i in 0..n_kept {
            let h = g.adjacency[i].iter().filter(|&&j| j >= n_kept).count() as u8;
            let iso = back[i].and_then(|p| g.parsed.atoms[p].isotope);
            atoms.push(FlatAtom {
                el: g.atoms[i].symbol.clone(),
                charge: g.atoms[i].formal_charge,
                iso,
                h,
                rs: rs_list.get(i).copied().flatten(),
            });
        }
        let mut adj = vec![Vec::new(); n_kept];
        for (bi, b) in g.bonds.iter().enumerate() {
            if b.begin_idx < n_kept && b.end_idx < n_kept {
                let arom = b.bond_order == 1.5;
                let ord = g.kekule_bond_orders.get(bi).copied().unwrap_or(b.bond_order).round() as u8;
                adj[b.begin_idx].push((b.end_idx, ord, arom));
                adj[b.end_idx].push((b.begin_idx, ord, arom));
            }
        }
        FlatGraph { atoms, adj, ez: ez_map, origin: Vec::new() }
    }

    /// 金属-非金属単結合を切ったコピー (有機マグネシウム等のイオン分離照合用)。
    fn without_ionic_metal_bonds(&self) -> FlatGraph {
        let is_ionic_metal = |i: usize| {
            matches!(
                self.atoms[i].el.as_str(),
                "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba" | "Zn"
            )
        };
        let mut out = self.clone();
        for u in 0..out.adj.len() {
            out.adj[u].retain(|&(v, ord, _)| {
                !(ord == 1 && (is_ionic_metal(u) != is_ionic_metal(v)))
            });
        }
        out
    }

    /// 向きを示すだけの明示の H (`[H]/N=C(/C)C`) と `[H][H]` の片方を、付いた原子の水素の数に含めたもの。
    /// 残した原子の、もとの番号も返す。
    fn without_plain_h(&self) -> (FlatGraph, Vec<usize>) {
        let plain = |i: usize| {
            let a = &self.atoms[i];
            a.el == "H" && a.iso.is_none() && a.charge == 0 && matches!(self.adj[i][..], [(v, 1, _)] if self.atoms[v].el != "H" || v < i)
        };
        let keep: Vec<usize> = (0..self.atoms.len()).filter(|&i| !plain(i)).collect();
        let mut new = vec![usize::MAX; self.atoms.len()];
        for (k, &i) in keep.iter().enumerate() {
            new[i] = k;
        }
        let atoms = keep.iter().map(|&i| {
            let h = self.adj[i].iter().filter(|x| new[x.0] == usize::MAX).count() as u8;
            FlatAtom { h: self.atoms[i].h + h, ..self.atoms[i].clone() }
        });
        let out = FlatGraph {
            atoms: atoms.collect(),
            adj: keep.iter().map(|&i| self.adj[i].iter().filter(|x| new[x.0] != usize::MAX).map(|x| (new[x.0], x.1, x.2)).collect()).collect(),
            ez: self.ez.iter().map(|(&(a, b), &z)| (key(new[a], new[b]), z)).collect(),
            origin: Vec::new(),
        };
        (out, keep)
    }

    fn connected_components(&self) -> Vec<Vec<usize>> {
        let n = self.atoms.len();
        let mut seen = vec![false; n];
        let mut comps = Vec::new();
        for s in 0..n {
            if seen[s] {
                continue;
            }
            let mut comp = vec![s];
            seen[s] = true;
            let mut i = 0;
            while i < comp.len() {
                let u = comp[i];
                i += 1;
                for &(v, _, _) in &self.adj[u] {
                    if !seen[v] {
                        seen[v] = true;
                        comp.push(v);
                    }
                }
            }
            comps.push(comp);
        }
        comps
    }

    fn formula_key(&self, comp: &[usize]) -> (usize, Vec<String>) {
        let mut els: Vec<String> = comp.iter().map(|&i| self.atoms[i].el.clone()).collect();
        els.sort();
        (comp.len(), els)
    }

    fn bond_info(&self, u: usize, v: usize) -> Option<(u8, bool)> {
        self.adj[u].iter().find(|x| x.0 == v).map(|x| (x.1, x.2))
    }
}

#[derive(Clone, Copy)]
enum MatchTier {
    /// 元素・電荷・H数・同位体・結合次数 (芳香族1.5は1/2許容) + CIP立体一致
    StrictStereo,
    /// StrictStereo から立体一致を外したもの (相対配置・非対称の境界ケース用)
    Strict,
    /// 元素・隣接関係 + 同位体 (ケクレ差・共役環・アミジニウム非局在許容) + CIP立体一致
    TopologyStereo,
    /// 元素・隣接関係のみ (移動水素同位体・過塩素酸イオン等の電荷分離表記)
    TopologyOnly,
}

impl MatchTier {
    fn atom_ok(self, q: &FlatAtom, t: &FlatAtom) -> bool {
        if q.el != t.el {
            return false;
        }
        match self {
            MatchTier::StrictStereo => {
                q.charge == t.charge
                    && q.h == t.h
                    && q.iso == t.iso
                    && q.rs.is_none_or(|c| t.rs.is_none_or(|tc| tc == c))
            }
            MatchTier::Strict => q.charge == t.charge && q.h == t.h && q.iso == t.iso,
            MatchTier::TopologyStereo => {
                q.iso == t.iso && q.rs.is_none_or(|c| t.rs.is_none_or(|tc| tc == c))
            }
            MatchTier::TopologyOnly => true,
        }
    }

    fn bond_ok(self, q_ord: u8, t_ord: u8, t_arom: bool) -> bool {
        match self {
            MatchTier::StrictStereo | MatchTier::Strict => {
                if t_arom {
                    q_ord == 1 || q_ord == 2
                } else {
                    q_ord == t_ord
                }
            }
            MatchTier::TopologyStereo | MatchTier::TopologyOnly => true,
        }
    }

    fn check_ez(self) -> bool {
        matches!(self, MatchTier::StrictStereo | MatchTier::TopologyStereo)
    }
}

/// 1 つの連結成分 `q_comp` を `t_comp` に 1 対 1 同型写像する。
fn match_component(
    qg: &FlatGraph,
    q_comp: &[usize],
    tg: &FlatGraph,
    t_comp: &[usize],
    tier: MatchTier,
) -> Option<Vec<(usize, usize)>> {
    let n = q_comp.len();
    if n != t_comp.len() {
        return None;
    }
    if n == 1 {
        let (q0, t0) = (q_comp[0], t_comp[0]);
        return tier.atom_ok(&qg.atoms[q0], &tg.atoms[t0]).then_some(vec![(q0, t0)]);
    }

    // 要素出現頻度 (希少元素・立体中心・高次数から探索を始める)
    let mut el_freq: HashMap<&str, usize> = HashMap::new();
    for &u in q_comp {
        *el_freq.entry(qg.atoms[u].el.as_str()).or_default() += 1;
    }
    let start = *q_comp
        .iter()
        .min_by_key(|&&u| {
            (
                el_freq[qg.atoms[u].el.as_str()],
                qg.atoms[u].rs.is_none(),
                qg.atoms[u].iso.is_none(),
                std::cmp::Reverse(qg.adj[u].len()),
            )
        })
        .unwrap();

    // 連結な全域順序 (各ステップ k > 0 は必ず既訪問の親を持つ)
    let mut order = Vec::with_capacity(n);
    let mut parent: Vec<Option<(usize, u8)>> = Vec::with_capacity(n);
    let mut pos_in_order: HashMap<usize, usize> = HashMap::with_capacity(n);
    order.push(start);
    parent.push(None);
    pos_in_order.insert(start, 0);
    let mut idx = 0;
    while idx < order.len() {
        let u = order[idx];
        idx += 1;
        let mut nbrs: Vec<(usize, u8)> = qg.adj[u].iter().map(|&(v, o, _)| (v, o)).collect();
        nbrs.sort_by_key(|&(v, _)| (el_freq[qg.atoms[v].el.as_str()], std::cmp::Reverse(qg.adj[v].len())));
        for (v, o) in nbrs {
            if !pos_in_order.contains_key(&v) {
                pos_in_order.insert(v, order.len());
                order.push(v);
                parent.push(Some((pos_in_order[&u], o)));
            }
        }
    }
    if order.len() != n {
        return None;
    }

    // 既に置いた原子への後退辺を事前計算
    let back_edges: Vec<Vec<(usize, u8)>> = order
        .iter()
        .enumerate()
        .map(|(k, &u)| {
            qg.adj[u]
                .iter()
                .filter_map(|&(v, o, _)| {
                    let pk = pos_in_order[&v];
                    (pk < k).then_some((pk, o))
                })
                .collect()
        })
        .collect();

    // 各原子の隣接元素マルチセット (高速枝刈り用)
    fn nbr_sig<'a>(g: &'a FlatGraph, u: usize) -> Vec<&'a str> {
        let mut v: Vec<&'a str> = g.adj[u].iter().map(|&(w, _, _)| g.atoms[w].el.as_str()).collect();
        v.sort_unstable();
        v
    }
    let q_sigs: Vec<Vec<&str>> = order.iter().map(|&u| nbr_sig(qg, u)).collect();
    let mut t_sigs: HashMap<usize, Vec<&str>> = HashMap::with_capacity(n);
    for &t in t_comp {
        t_sigs.insert(t, nbr_sig(tg, t));
    }

    // ローカルな target 集合へのマッピング
    let mut t_used: HashMap<usize, bool> = t_comp.iter().map(|&t| (t, false)).collect();
    let mut mapping = vec![usize::MAX; n];
    let mut budget = 500_000usize;

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        k: usize,
        qg: &FlatGraph,
        tg: &FlatGraph,
        order: &[usize],
        parent: &[Option<(usize, u8)>],
        back_edges: &[Vec<(usize, u8)>],
        q_sigs: &[Vec<&str>],
        t_sigs: &HashMap<usize, Vec<&str>>,
        t_comp: &[usize],
        t_used: &mut HashMap<usize, bool>,
        mapping: &mut [usize],
        tier: MatchTier,
        budget: &mut usize,
    ) -> bool {
        if k == order.len() {
            return true;
        }
        if *budget == 0 {
            return false;
        }
        *budget -= 1;

        let u = order[k];
        let q_deg = qg.adj[u].len();

        let try_candidate = |t: usize, mapping: &mut [usize], t_used: &mut HashMap<usize, bool>| -> bool {
            if t_used.get(&t).copied().unwrap_or(true) {
                return false;
            }
            if tg.adj[t].len() != q_deg {
                return false;
            }
            if !tier.atom_ok(&qg.atoms[u], &tg.atoms[t]) {
                return false;
            }
            if t_sigs[&t] != q_sigs[k] {
                return false;
            }
            for &(pk, q_ord) in &back_edges[k] {
                let pt = mapping[pk];
                let Some((t_ord, t_arom)) = tg.bond_info(t, pt) else {
                    return false;
                };
                if !tier.bond_ok(q_ord, t_ord, t_arom) {
                    return false;
                }
                if tier.check_ez() {
                    if let Some(&q_ez) = qg.ez.get(&key(u, order[pk])) {
                        if let Some(&t_ez) = tg.ez.get(&key(t, pt)) {
                            if q_ez != t_ez {
                                return false;
                            }
                        }
                    }
                }
            }
            mapping[k] = t;
            t_used.insert(t, true);
            true
        };

        if let Some((pk, _)) = parent[k] {
            let pt = mapping[pk];
            // 親の隣接原子だけを候補にする: O(deg)
            for &(t, _, _) in &tg.adj[pt] {
                if try_candidate(t, mapping, t_used) {
                    if dfs(k + 1, qg, tg, order, parent, back_edges, q_sigs, t_sigs, t_comp, t_used, mapping, tier, budget) {
                        return true;
                    }
                    t_used.insert(t, false);
                    mapping[k] = usize::MAX;
                }
            }
        } else {
            for &t in t_comp {
                if try_candidate(t, mapping, t_used) {
                    if dfs(k + 1, qg, tg, order, parent, back_edges, q_sigs, t_sigs, t_comp, t_used, mapping, tier, budget) {
                        return true;
                    }
                    t_used.insert(t, false);
                    mapping[k] = usize::MAX;
                }
            }
        }
        false
    }

    if dfs(0, qg, tg, &order, &parent, &back_edges, &q_sigs, &t_sigs, t_comp, &mut t_used, &mut mapping, tier, &mut budget) {
        Some(order.into_iter().zip(mapping).collect())
    } else {
        None
    }
}

/// 全連結成分をペアリングして 1 対 1 同型写像を求める。
fn match_graphs(qg: &FlatGraph, tg: &FlatGraph, tier: MatchTier) -> Option<Vec<usize>> {
    if qg.atoms.len() != tg.atoms.len() {
        return None;
    }
    let q_comps = qg.connected_components();
    let t_comps = tg.connected_components();
    if q_comps.len() != t_comps.len() {
        return None;
    }

    let q_keys: Vec<_> = q_comps.iter().map(|c| qg.formula_key(c)).collect();
    let t_keys: Vec<_> = t_comps.iter().map(|c| tg.formula_key(c)).collect();

    // クエリ成分を大きい順 (制約の強い順) に処理
    let mut q_order: Vec<usize> = (0..q_comps.len()).collect();
    q_order.sort_by_key(|&i| std::cmp::Reverse(q_comps[i].len()));

    // 二部マッチング (増加路)。同じ成分が並ぶ混合物で組み合わせを総当たりしない
    type Pairs = Option<Vec<(usize, usize)>>;
    let mut cache: HashMap<(usize, usize), Pairs> = HashMap::new();
    let mut fits = |qi: usize, ti: usize| {
        q_keys[qi] == t_keys[ti]
            && cache.entry((qi, ti)).or_insert_with(|| match_component(qg, &q_comps[qi], tg, &t_comps[ti], tier)).is_some()
    };

    /// `qi` の相手を決める。空きがなければ、先に決めた成分に別の相手へ移ってもらう。
    fn assign(qi: usize, owner: &mut [Option<usize>], seen: &mut [bool], fits: &mut dyn FnMut(usize, usize) -> bool) -> bool {
        for ti in 0..owner.len() {
            if owner[ti].is_none() && !seen[ti] && fits(qi, ti) {
                owner[ti] = Some(qi);
                return true;
            }
        }
        for ti in 0..owner.len() {
            let Some(other) = owner[ti] else { continue };
            if seen[ti] || !fits(qi, ti) {
                continue;
            }
            seen[ti] = true;
            if assign(other, owner, seen, fits) {
                owner[ti] = Some(qi);
                return true;
            }
        }
        false
    }

    let mut owner: Vec<Option<usize>> = vec![None; t_comps.len()];
    for &qi in &q_order {
        if !assign(qi, &mut owner, &mut vec![false; t_comps.len()], &mut fits) {
            return None;
        }
    }
    let mut atom_map = vec![usize::MAX; qg.atoms.len()];
    for (ti, qi) in owner.iter().enumerate() {
        for &(qa, ta) in cache.get(&((*qi)?, ti))?.as_ref()? {
            atom_map[qa] = ta;
        }
    }
    Some(atom_map)
}

/// 金属水素化物を分けたときに増えた H (`[NaH]` → `[Na+].[H-]`) を、入力でその H を持っていた金属原子に戻す。
pub(crate) fn fold_added_hydrides(mut a: AnnotatedName, g_in: &MoleculeGraph) -> AnnotatedName {
    let input = FlatGraph::from_input(g_in);
    let n = input.atoms.len();
    if a.atom_count <= n {
        return a;
    }
    let metal = |el: &str| matches!(el, "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba");
    let owners: Vec<usize> = (0..n)
        .filter(|&i| metal(&input.atoms[i].el) && input.adj[i].is_empty())
        .flat_map(|i| std::iter::repeat_n(i, input.atoms[i].h as usize))
        .collect();
    for x in &mut a.annotations {
        x.atoms = x.atoms.iter().filter_map(|&i| if i < n { Some(i) } else { owners.get(i - n).copied() }).collect();
        x.atoms.sort_unstable();
        x.atoms.dedup();
        x.bonds.retain(|b| b[1] < n);
    }
    a.atom_locants.truncate(n);
    a.atom_count = n;
    a
}

/// 検証済みの `ParseResult` と入力 `MoleculeGraph` から [`AnnotatedName`] を構築する。
pub(crate) fn annotate_parsed(name: &str, parsed: &ParseResult, g_in: &MoleculeGraph) -> Result<AnnotatedName, NameError> {
    let qg = FlatGraph::from_structure(parsed);
    let whole = FlatGraph::from_input(g_in);
    let atom_count = whole.atoms.len();
    let (tg, keep) = whole.without_plain_h();

    let atom_map = match_graphs(&qg, &tg, MatchTier::StrictStereo)
        .or_else(|| match_graphs(&qg, &tg, MatchTier::Strict))
        .or_else(|| match_graphs(&qg, &tg, MatchTier::TopologyStereo))
        .or_else(|| match_graphs(&qg, &tg, MatchTier::TopologyOnly))
        .or_else(|| {
            let tg_ionic = tg.without_ionic_metal_bonds();
            match_graphs(&qg, &tg_ionic, MatchTier::TopologyStereo)
                .or_else(|| match_graphs(&qg, &tg_ionic, MatchTier::TopologyOnly))
        })
        .ok_or_else(|| NameError::Unsupported(format!("could not align structure atoms for '{name}'")))?;

    // (comp_idx, copy_idx, local_atom_idx) -> input_atom_idx
    let mut lookup: HashMap<(usize, u32, usize), usize> = HashMap::with_capacity(qg.origin.len());
    for (flat_idx, &key_orig) in qg.origin.iter().enumerate() {
        lookup.insert(key_orig, keep[atom_map[flat_idx]]);
    }

    // 入力グラフ上に実際に存在する結合集合 (検証用)
    let mut valid_bonds: std::collections::HashSet<(usize, usize)> = Default::default();
    for (u, nbrs) in whole.adj.iter().enumerate() {
        for &(v, _, _) in nbrs {
            if u < v {
                valid_bonds.insert((u, v));
            }
        }
    }

    // 同一 (span, kind) を統合して原子・結合を集約
    let mut merged: BTreeMap<(usize, usize, AnnotationKind), (Vec<usize>, Vec<[usize; 2]>)> = BTreeMap::new();
    let mut atom_locants: Vec<Option<String>> = vec![None; atom_count];
    let mut atom_locant_parent: Vec<u32> = vec![u32::MAX; atom_count];

    for (ci, c) in parsed.structure.components.iter().enumerate() {
        let count = c.count.max(1);
        for copy in 0..count {
            for loc in &c.locants {
                if let Some(&in_a) = lookup.get(&(ci, copy, loc.atom)) {
                    if loc.parent < atom_locant_parent[in_a] {
                        atom_locants[in_a] = Some(loc.label.clone());
                        atom_locant_parent[in_a] = loc.parent;
                    }
                }
            }
            for ann in &c.annotations {
                let start = ann.span.start;
                let mut end = ann.span.end;
                if start >= end || end > name.len() {
                    continue;
                }
                if !name.is_char_boundary(start) || !name.is_char_boundary(end) {
                    continue;
                }
                // `butane`, `pyridine`, `but-2-ene`, `thiolane-1,1-dione` のようにパーサが末尾の 'e' を
                // 語幹から外している場合、直後が英字でなければ 'e' まで含める
                if matches!(
                    ann.kind,
                    AnnotationKind::Parent | AnnotationKind::FusionComponent | AnnotationKind::Unsaturation
                ) && name.as_bytes().get(end) == Some(&b'e')
                    && !name.as_bytes().get(end + 1).is_some_and(u8::is_ascii_alphabetic)
                {
                    end += 1;
                }
                let entry = merged
                    .entry((start, end, ann.kind))
                    .or_insert_with(|| (Vec::new(), Vec::new()));
                for &la in &ann.atoms {
                    if let Some(&in_a) = lookup.get(&(ci, copy, la)) {
                        entry.0.push(in_a);
                    }
                }
                for &(la, lb) in &ann.bonds {
                    if let (Some(&in_a), Some(&in_b)) = (lookup.get(&(ci, copy, la)), lookup.get(&(ci, copy, lb))) {
                        let (lo, hi) = (in_a.min(in_b), in_a.max(in_b));
                        if valid_bonds.contains(&(lo, hi)) {
                            entry.1.push([lo, hi]);
                        }
                    }
                }
            }
        }
    }

    let mut annotations: Vec<NameAnnotation> = merged
        .into_iter()
        .filter_map(|((start, end, kind), (mut atoms, mut bonds))| {
            atoms.sort_unstable();
            atoms.dedup();
            bonds.sort_unstable();
            bonds.dedup();
            (!atoms.is_empty() || !bonds.is_empty()).then_some(NameAnnotation {
                span: start..end,
                kind,
                atoms,
                bonds,
            })
        })
        .collect();

    // 開始位置昇順、同じ開始位置なら広い範囲 (外側) を先に
    annotations.sort_by_key(|a| (a.span.start, std::cmp::Reverse(a.span.end), a.kind));

    Ok(AnnotatedName {
        name: name.to_string(),
        atom_count,
        annotations,
        atom_locants,
    })
}
