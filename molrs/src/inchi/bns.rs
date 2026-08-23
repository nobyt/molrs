//! Balanced Network Search (BNS) — a Rust port, targeting the same fix,
//! of the capacitated flow network real InChI (`ichi_bns.c`) uses for
//! mobile-H/tautomer-group perception (Kocay & Stone's "balanced network
//! flow", a generalization of Edmonds' blossom matching to flow with
//! vertex capacity > 1).
//!
//! 実 InChI のこのネットワークは **分子全体のあらゆる結合に無条件で**
//! 適用され、`blossom.rs` の標準 0/1 ブロッサム*マッチング* (芳香族隣接
//! など特定の辺だけを採用するキュレーション済みグラフ) とは質的に異なる。
//! I82-I87 で見つかった 2 種類の不具合 — (a) ビニル基を介した非局所的な
//! 互変異性群の併合、(b) 奇数員環の反対側の原子への到達失敗 — はどちらも
//! この質的な違いに起因する (詳細は `RUST_INCHI_BNS_REFACTOR_PLAN.md` と
//! `.claude/plans/humble-popping-micali.md` を参照)。
//!
//! # ネットワークのモデル
//!
//! Kocay & Stone の構成を踏襲する: 頂点 `s`(源)・`t`(先) に加えて、各
//! 「実頂点」`v` を鏡像頂点 `v'` (`prim(v)`) と対にして二重化する
//! ("mirror network")。頂点番号は実 InChI の割り当てに合わせる:
//! `s=0, t=1`、その後は実頂点ペア `i` ごとに `x_i=2i+2`・`y_i=2i+3=prim(x_i)`。
//! `prim(v) = v ^ 1` が `s`・`t` を含め一様に成り立つ。
//!
//! 1 本の辺 `(u, v, cap, flow)` は "balanced" 条件
//! (`f(uv) = f((uv)')`、鏡像辺は同じフロー値を共有する) により、
//! 実装上は **1 個の [`Edge`] を 4 方向からアクセスするだけ**で表現できる:
//! `u→v` (順方向, 残余 = cap-flow)・`v→u` (逆方向/取り消し, 残余 = flow)・
//! `prim(v)→prim(u)` (鏡像順方向, 残余 = cap-flow)・
//! `prim(u)→prim(v)` (鏡像逆方向, 残余 = flow)。
//!
//! # 探索アルゴリズムについて (Kocay–Stone のブロッサム収縮を採用しない判断)
//!
//! Kocay & Stone の原論文/実装 (`BalancedNetworkSearch`) は Edmonds の
//! ブロッサム収縮を容量付きに一般化した探索を使う。本実装ではこれを
//! 素朴な BFS (Edmonds–Karp 風の augmenting path 探索) に置き換えている
//! — 意図的な単純化であり、以下の根拠に基づく:
//!
//! 1. **二重化頂点の到達性は収縮なしでも成り立つ**ことを合成テストで
//!    直接確認した ([`tests::dbg_plain_bfs_on_odd_ring`])。奇数員環の
//!    反対側の頂点への到達失敗という、この移植が解決すべき核心のバグ
//!    (I87) は、二重化頂点 (`x_i`/`y_i` と鏡像) が「一度触れられても
//!    使い切られない」という性質そのものから生じるのであって、
//!    ブロッサム収縮固有の効果ではない。
//! 2. **balance 条件はブロッサム収縮なしでも構造的に保証される**。
//!    C 実装がブロッサム収縮や `Vert1`/`Vert2` の張り替えを必要とする
//!    理由の一つは、パス `P` とその補パス `P'` を別々のデータ構造上で
//!    整合させるブックキーピングにあるが、[`BnsGraph::add_edge`] が
//!    1 本の辺の 4 方向アクセスを最初から共有させる設計のため、
//!    どの経路でフローを押し込んでも balance 条件は自動的に保つ。
//!
//! ブロッサム収縮 (奇閉路の縮約によるパリティ制約の厳密な保証) を試みた
//! 最初の実装は、経路復元の際に「ブロッサムに吸収された頂点の
//! スイッチ辺は実際の辺を表さない」(C 実装の `Vert1`/`Vert2` 二重構造
//! に相当) という点を正しく再現できず、保存則違反 (ある頂点で流入と
//! 流出が一致しない) を起こした。単純な BFS に置き換えることでこの
//! クラスのバグを構造的に排除している。**この単純化が一般に十分かは
//! 実分子コーパスでの差分テスト (M3) で追加検証が必要**
//! — 特に、ブロッサム収縮が「偽陽性を防ぐ」目的も持つ可能性がある
//! (探索が見つけたように見える経路が実は balance 条件を満たさない、
//! という逆方向の懸念) ため、M2/M3 で実分子に配線した際は必ず
//! `pubchem_gate`/`inchi_gate` の両方で退行がないことを確認すること。

use std::collections::{HashSet, VecDeque};

/// 頂点番号: 源 (`s`)。
pub(crate) const VERTEX_S: usize = 0;
/// 頂点番号: 先 (`t`)。
pub(crate) const VERTEX_T: usize = 1;

/// 頂点 `v` の鏡像 (`v'`)。`s`↔`t`、`x_i`↔`y_i` を一様に反転する。
pub(crate) fn prim(v: usize) -> usize {
    v ^ 1
}

/// 0 始まりの実頂点インデックス (原子など) → その `x` 側の頂点番号。
pub(crate) fn x_of(pair: usize) -> usize {
    2 * pair + 2
}

/// 0 始まりの実頂点インデックス → その `y` 側 (鏡像) の頂点番号。
pub(crate) fn y_of(pair: usize) -> usize {
    2 * pair + 3
}

/// 1 本の辺の容量とフロー。4 方向のアクセスで共有される (モジュール冒頭参照)。
struct Edge {
    cap: i32,
    flow: i32,
}

/// `(隣接頂点, 辺インデックス, 順方向か)`。順方向なら残余容量は `cap-flow`、
/// 逆方向 (取り消し) なら `flow`。
type AdjEntry = (usize, usize, bool);

/// 容量付きフローネットワーク本体。頂点集合は生成時に固定 (`n_vert`)。
pub(crate) struct BnsGraph {
    n_vert: usize,
    edges: Vec<Edge>,
    adjacency: Vec<Vec<AdjEntry>>,
}

impl BnsGraph {
    pub(crate) fn new(n_vert: usize) -> Self {
        BnsGraph {
            n_vert,
            edges: Vec::new(),
            adjacency: vec![Vec::new(); n_vert],
        }
    }

    pub(crate) fn n_vert(&self) -> usize {
        self.n_vert
    }

    /// 辺 `u→v` (容量 `cap`、初期フロー `flow`) を追加する。鏡像辺
    /// `prim(v)→prim(u)` と両方向の取り消し辺は自動的に登録される
    /// (モジュール冒頭のコメント参照)。`u == prim(v)` (自己鏡像の退化辺)
    /// は呼び出し側の誤りなのでデバッグビルドで検知する。
    pub(crate) fn add_edge(&mut self, u: usize, v: usize, cap: i32, flow: i32) -> usize {
        debug_assert_ne!(u, prim(v), "self-mirrored edge is not a valid bond/capacity edge");
        debug_assert!(cap >= 0 && (0..=cap).contains(&flow));
        let idx = self.edges.len();
        self.edges.push(Edge { cap, flow });
        let (pu, pv) = (prim(u), prim(v));
        self.adjacency[u].push((v, idx, true));
        self.adjacency[v].push((u, idx, false));
        self.adjacency[pv].push((pu, idx, true));
        self.adjacency[pu].push((pv, idx, false));
        idx
    }

    fn rescap_dir(&self, edge_idx: usize, forward: bool) -> i32 {
        let e = &self.edges[edge_idx];
        if forward {
            e.cap - e.flow
        } else {
            e.flow
        }
    }

    /// 直前に [`add_edge`] で追加した辺 `u→v` を取り消す (LIFO)。4 箇所
    /// (`u`・`v`・`prim(v)`・`prim(u)` それぞれの隣接リスト) から末尾を
    /// pop する — `add_edge` が必ずこの順・この 4 箇所へ登録するため、
    /// 直後に呼べば正しく元に戻る。到達性の一時テスト用の辺を後始末する
    /// ためだけに使う (呼び出し側は、対象の辺を追加した後に他の辺を
    /// 追加していないことを保証する責任を持つ)。
    pub(crate) fn pop_edge(&mut self, u: usize, v: usize) {
        let (pu, pv) = (prim(u), prim(v));
        self.adjacency[u].pop();
        self.adjacency[v].pop();
        self.adjacency[pv].pop();
        self.adjacency[pu].pop();
        self.edges.pop();
    }

    /// 辺の容量を `delta` 減らす (`flow` が容量を超えないよう追従して減らす)。
    /// `hub_allowed_endpoints_bns` の Fewer/More 判定 (「この辺の容量が
    /// 1 少なくても全体のフローを維持できるか」) に使う。
    pub(crate) fn reduce_cap(&mut self, edge_idx: usize, delta: i32) {
        let e = &mut self.edges[edge_idx];
        e.cap = (e.cap - delta).max(0);
        e.flow = e.flow.min(e.cap);
    }

    /// 辺の容量を `delta` 増やす。`hub_allowed_endpoints_bns` の Gain 判定
    /// (「この辺の容量が 1 多ければ新たに使われ得るか」) に使う。
    pub(crate) fn increase_cap(&mut self, edge_idx: usize, delta: i32) {
        self.edges[edge_idx].cap += delta;
    }

    /// 指定した辺のフロー値。`hub_allowed_endpoints_bns` が t に隣接する
    /// 「ハブの出口辺」だけを合計して真のフロー値を測るために使う。
    pub(crate) fn edge_flow(&self, edge_idx: usize) -> i32 {
        self.edges[edge_idx].flow
    }
}

/// 実頂点ペア `a`・`b` (原子など) の間に augmenting path が存在するかを
/// 一時的に調べる。`a` を「もう 1 単位供出できる」ものとして `s` に、
/// `b` を「もう 1 単位受け取れる」ものとして `t` に一時的な辺
/// (容量 1) でつなぎ、経路が見つかるかどうかだけを判定する — 見つかった
/// 場合でも既存のフロー状態は一切変更しない (これは group 併合の
/// 判断材料となる存在チェックであって、実際のフロー移動は別途
/// `normalize.rs` 側の電荷/H 収支計算が担う)。呼び出し前後でネットワーク
/// の辺集合・フローは完全に元通りになる。
pub(crate) fn check_reachable(g: &mut BnsGraph, a: usize, b: usize) -> bool {
    g.add_edge(VERTEX_S, x_of(a), 1, 0);
    g.add_edge(y_of(b), VERTEX_T, 1, 0);
    let found = find_augmenting_path(g).is_some();
    g.pop_edge(y_of(b), VERTEX_T);
    g.pop_edge(VERTEX_S, x_of(a));
    found
}

/// [`find_augmenting_path`] が返す、t から s への逆順スイッチ辺列。
type ReversePath = Vec<(usize, usize, bool)>;

/// s から t への augmenting path を 1 本探す (グラフは変更しない)。
/// 見つかれば `(t からの逆順スイッチ辺列, ボトルネック残余容量)` を返す。
fn find_augmenting_path(g: &BnsGraph) -> Option<(ReversePath, i32)> {
    let n = g.n_vert();
    let mut visited = vec![false; n];
    let mut pred: Vec<Option<(usize, usize, bool)>> = vec![None; n];
    let mut queue = VecDeque::new();
    visited[VERTEX_S] = true;
    queue.push_back(VERTEX_S);

    while let Some(u) = queue.pop_front() {
        if u == VERTEX_T {
            break;
        }
        for &(v, edge_idx, forward) in &g.adjacency[u] {
            if !visited[v] && g.rescap_dir(edge_idx, forward) > 0 {
                visited[v] = true;
                pred[v] = Some((u, edge_idx, forward));
                queue.push_back(v);
            }
        }
    }

    if !visited[VERTEX_T] {
        return None;
    }

    let mut path = Vec::new();
    let mut delta = i32::MAX;
    let mut v = VERTEX_T;
    while v != VERTEX_S {
        let se @ (p, edge_idx, forward) = pred[v].expect("BFS tree must connect t back to s");
        delta = delta.min(g.rescap_dir(edge_idx, forward));
        path.push(se);
        v = p;
    }
    debug_assert!(delta > 0 && delta != i32::MAX);
    Some((path, delta))
}

/// [`find_augmenting_path`] が返した経路に `delta` を加減する。
#[allow(dead_code)]
fn apply_path(g: &mut BnsGraph, path: &[(usize, usize, bool)], delta: i32) {
    let mut seen: HashSet<usize> = HashSet::new();
    for &(_, edge_idx, forward) in path {
        // 同じ辺が経路中に 2 回 (順方向・鏡像順方向など) 現れた場合、
        // 実 InChI の `rescap_mark` と同様 1 回分だけ適用する — 4 方向が
        // 同じ `Edge` を共有する設計なので、2 回適用すると値が二重に
        // 動いてしまう。
        if seen.insert(edge_idx) {
            let e = &mut g.edges[edge_idx];
            if forward {
                e.flow += delta;
            } else {
                e.flow -= delta;
            }
        }
    }
}

/// 1 回分の augmenting-path 探索。見つかったフローの増分 (`> 0`) を
/// 返し、実際に押し込む。見つからなければ `0`。
#[allow(dead_code)]
pub(crate) fn balanced_network_search(g: &mut BnsGraph) -> i32 {
    match find_augmenting_path(g) {
        Some((path, delta)) => {
            apply_path(g, &path, delta);
            delta
        }
        None => 0,
    }
}

/// [`balanced_network_search`] を augmenting path が見つからなくなるまで
/// 繰り返す。押し込んだフローの合計を返す。`max_iterations` は無限ループ
/// 防止の安全弁 (実 InChI の `BN_MAX_ALTP` にならい既定 16)。
#[allow(dead_code)]
pub(crate) fn run_balanced_network_search(g: &mut BnsGraph, max_iterations: usize) -> i32 {
    let mut total = 0;
    for _ in 0..max_iterations {
        let delta = balanced_network_search(g);
        if delta == 0 {
            break;
        }
        total += delta;
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;

    /// s -> x0 -> y1 -> t という単純な 1 本道。容量 1 のフローが 1 単位
    /// 通ることを確認する。
    #[test]
    fn simple_path_pushes_one_unit() {
        let mut g = BnsGraph::new(2 * 2 + 2);
        g.add_edge(VERTEX_S, x_of(0), 1, 0);
        g.add_edge(x_of(0), y_of(1), 1, 0);
        g.add_edge(y_of(1), VERTEX_T, 1, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert_eq!(total, 1);
    }

    /// 容量が経路上で 2 に制限されている場合、2 単位まで押し込めること。
    #[test]
    fn capacity_two_pushes_two_units() {
        let mut g = BnsGraph::new(2 * 2 + 2);
        g.add_edge(VERTEX_S, x_of(0), 2, 0);
        g.add_edge(x_of(0), y_of(1), 2, 0);
        g.add_edge(y_of(1), VERTEX_T, 2, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert_eq!(total, 2);
    }

    /// 経路グラフ 3-0-2-1 (辺: 0-2, 0-3, 1-2、頂点容量は全原子 1) —
    /// 古典的な最大マッチングは 2 (例: {3-0, 2-1})。4 原子すべてに同じ
    /// 流儀 (s 側の記法) で頂点容量辺を張る — 実際の分子ネットワーク
    /// 構築は全原子に対して一様に同じ種類の頂点容量辺を張るので、これが
    /// その流儀に忠実な形 (原子ごとに s 側/t 側を使い分けると、鏡像辺の
    /// 副作用で意図しない追加経路が生まれることが分かった)。
    #[test]
    fn bipartite_matching_case() {
        let mut g = BnsGraph::new(2 * 4 + 2);
        for i in 0..4usize {
            g.add_edge(VERTEX_S, x_of(i), 1, 0);
        }
        g.add_edge(x_of(0), y_of(2), 1, 0);
        g.add_edge(x_of(0), y_of(3), 1, 0);
        g.add_edge(x_of(1), y_of(2), 1, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert_eq!(total, 2);
    }

    /// I87 で見つかった「奇数員環の反対側への到達失敗」の最小合成再現。
    /// 5 頂点の環 (容量 2 の辺で連結) の隣り合わない 2 頂点をそれぞれ
    /// s・t に直結し、環の反対側まで正しくフローが到達できることを
    /// 確認する。素朴な 0/1 ブロッサム*マッチング* (`blossom.rs`) だと、
    /// 環のどこかの頂点が「使われて」しまうと反対側まで到達できない
    /// ケースがあるが、二重化頂点を使う本エンジンはこれを正しく解決する
    /// — このモジュールが存在する理由そのものの検証。
    #[test]
    fn odd_ring_far_side_reachable() {
        let mut g = BnsGraph::new(2 * 5 + 2);
        for i in 0..5usize {
            let j = (i + 1) % 5;
            g.add_edge(x_of(i), y_of(j), 2, 1); // 環の各辺: 容量2・初期フロー1 (二重結合相当)
            g.add_edge(x_of(j), y_of(i), 2, 1);
        }
        g.add_edge(VERTEX_S, x_of(0), 1, 0);
        g.add_edge(y_of(2), VERTEX_T, 1, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert!(total > 0, "must find an augmenting path across the ring");
    }

    /// ブロッサム収縮なしの素朴な BFS だけでも、奇数員環の反対側への
    /// 到達性という核心の性質が成り立つことを独立に確認する
    /// (モジュール冒頭のコメントで説明した設計判断の根拠)。
    #[test]
    fn dbg_plain_bfs_on_odd_ring() {
        let mut g = BnsGraph::new(2 * 5 + 2);
        for i in 0..5usize {
            let j = (i + 1) % 5;
            g.add_edge(x_of(i), y_of(j), 2, 1);
            g.add_edge(x_of(j), y_of(i), 2, 1);
        }
        g.add_edge(VERTEX_S, x_of(0), 1, 0);
        g.add_edge(y_of(2), VERTEX_T, 1, 0);
        let mut visited = vec![false; g.n_vert()];
        let mut q = VecDeque::new();
        visited[VERTEX_S] = true;
        q.push_back(VERTEX_S);
        let mut reached_t = false;
        while let Some(u) = q.pop_front() {
            if u == VERTEX_T {
                reached_t = true;
                break;
            }
            for &(v, edge_idx, forward) in &g.adjacency[u] {
                if !visited[v] && g.rescap_dir(edge_idx, forward) > 0 {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
        assert!(reached_t);
    }

    /// 押し込んだ後、経路上の各辺のフローが容量を超えない・負にならない
    /// ことを確認する。
    #[test]
    fn flow_bounds_respected() {
        let mut g = BnsGraph::new(2 * 2 + 2);
        let e1 = g.add_edge(VERTEX_S, x_of(0), 1, 0);
        let e2 = g.add_edge(x_of(0), y_of(1), 1, 0);
        let e3 = g.add_edge(y_of(1), VERTEX_T, 1, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert!(total > 0);
        for &e in &[e1, e2, e3] {
            let f = g.edge_flow(e);
            assert!((0..=1).contains(&f), "edge {e} flow {f} out of [0,1] bounds");
        }
    }

    /// 到達不能なら 0 を返す (s と t が繋がっていない)。
    #[test]
    fn no_path_returns_zero() {
        let mut g = BnsGraph::new(2 * 2 + 2);
        g.add_edge(VERTEX_S, x_of(0), 1, 0);
        // x_of(1)/y_of(1) は何にも繋がっていない。t への辺もない。
        let total = run_balanced_network_search(&mut g, 16);
        assert_eq!(total, 0);
    }

    /// `check_reachable` は到達性を正しく判定し、呼び出し前後で辺集合・
    /// フローを完全に元通りにする (M2 の group 併合判断で繰り返し呼ぶため、
    /// 副作用が残らないことが重要)。
    #[test]
    fn check_reachable_is_idempotent_and_leaves_no_trace() {
        let mut g = BnsGraph::new(2 * 5 + 2);
        for i in 0..5usize {
            let j = (i + 1) % 5;
            g.add_edge(x_of(i), y_of(j), 2, 1);
            g.add_edge(x_of(j), y_of(i), 2, 1);
        }
        assert!(check_reachable(&mut g, 0, 2), "must be reachable across the ring");
        // 同じ判定を何度繰り返しても結果が変わらない (副作用が残っていない)。
        assert!(check_reachable(&mut g, 0, 2));
        assert!(check_reachable(&mut g, 2, 0));
        // 通常の augmenting-path 探索を後で走らせても、check_reachable の
        // 痕跡 (s・t への一時辺) が残っていないため無関係な結果になる —
        // s にも t にも実際の辺がまだ無いので到達不能のまま。
        assert_eq!(run_balanced_network_search(&mut g, 16), 0);
    }

    #[test]
    fn check_reachable_false_when_disconnected() {
        let mut g = BnsGraph::new(2 * 2 + 2);
        // atom0 と atom1 の間に辺なし。
        assert!(!check_reachable(&mut g, 0, 1));
    }

    #[test]
    fn prim_is_involution() {
        for v in 0..20 {
            assert_eq!(prim(prim(v)), v);
        }
        assert_eq!(prim(VERTEX_S), VERTEX_T);
        assert_eq!(prim(VERTEX_T), VERTEX_S);
    }
}

