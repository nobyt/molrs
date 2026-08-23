//! Balanced Network Search (BNS) — a Rust port of the capacitated flow
//! network real InChI (`ichi_bns.c`) uses for mobile-H/tautomer-group
//! perception (Kocay & Stone's "balanced network flow", a generalization
//! of Edmonds' blossom matching to flow with vertex capacity > 1).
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
//! # ブロッサム収縮について (I94 での方針転換)
//!
//! I88 では、Kocay & Stone のブロッサム収縮 (`BalancedNetworkSearch` の核心)
//! を素朴な BFS (単一の s-t パスだけを追い、鏡像パス `P'` の存在を無視する)
//! に置き換える簡略化を行った。これは **誤りだった** ことが I94 の
//! コーパス全体差分テスト (`bns_diff_corpus`) で判明した: 18,563 分子中
//! 16.2% で、化学的に無関係な官能基どうしが誤って到達可能と判定され
//! 誤併合されるという重大な過剰到達性バグを引き起こしていた。
//!
//! 根本原因: 素朴な BFS は 1 本の経路 `P` だけを見つけて `delta` を
//! 一意に確定させるが、この "4 方向共有辺" 構成の正しさは **`P` とその
//! 補経路 `P'` を同時に (かつ整合的に) 押し込むこと** に依存している
//! (balance 条件 `f(uv)=f((uv)')` がその表れ)。ある辺が `P` と `P'` の
//! 両方に (直接または鏡像として) 現れる場合、その辺の実効容量は
//! 半分しか使えない — 素朴な BFS 版はこの「両方に現れたら容量を半分に
//! 割る」処理 (実 InChI の `rescap_mark`) を一切行わず、単に見つけた
//! パス上の各辺に無条件で `delta` を適用していたため、単一の頂点容量が
//! 複数の "別々の" 用途に二重に信用されてしまうケースがあった。
//! ブロッサム収縮 (`MakeBlossom`) は、この `P`/`P'` の対応関係を
//! `SwitchEdge` (スイッチ辺) という一貫したデータ構造で追跡し続けることで
//! この問題を構造的に防ぐ — 単なる「奇閉路の到達性を保証する」以上の、
//! **健全性 (false positive を出さない) のための機構** でもあったと
//! 判明した。
//!
//! 本実装は `ichi_bns.c` の `BalancedNetworkSearch`/`MakeBlossom`/
//! `FindPathCap`/`PullFlow`/`FindBase` を可能な限り忠実に移植している。
//! 主な単純化 (省略した部分):
//! - InChI 固有の TACN (t-group) 特殊処理 (`bIgnoreVertexNonTACN_*`,
//!   `FIX_KEEP_H_ON_NH_ANION`, `FIX_AVOID_ADP` 等) — molrs の容量モデルは
//!   InChI の t-group 頂点分類を持たないため対応する概念がない。
//! - `alt_path`/立体化学の経路記録 (`ALTP_*`) — 経路そのものの原子列は
//!   molrs では不要 (フロー値の変化だけが要る)。
//! - `ALLOW_ONLY_SIMPLE_ALT_PATH` (既定で無効 `=0`) — 実 InChI も既定で
//!   「非単純パス」(同じ辺が `P`/`P'` 両方に現れるパス) を許容するので、
//!   `rescap_mark` 相当の半減処理をそのまま踏襲すればよく、追加の
//!   単純パス限定ロジックは不要。

use std::collections::HashSet;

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
    /// 各辺の「本来の」2 端点 (`add_edge(u,v,..)` の `u,v` そのまま)。
    /// ブロッサム収縮のスイッチ辺が「もう一方の端点」を汎用的に
    /// 求める ([`Self::other_endpoint`]) ために使う — 実 InChI の
    /// `Get2ndEdgeVertex` (頂点番号のパリティから算出) に相当するが、
    /// molrs では素直にテーブルとして持つ。
    edge_endpoints: Vec<(usize, usize)>,
    adjacency: Vec<Vec<AdjEntry>>,
}

impl BnsGraph {
    pub(crate) fn new(n_vert: usize) -> Self {
        BnsGraph {
            n_vert,
            edges: Vec::new(),
            edge_endpoints: Vec::new(),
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
        self.edge_endpoints.push((u, v));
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

    /// 辺 `edge_idx` の 2 端点のうち `known` でない方を返す (`known` は
    /// その辺の本来の端点かその鏡像のいずれかでなければならない)。
    /// 実 InChI の `Get2ndEdgeVertex` に相当 — ブロッサム収縮で
    /// 「スイッチ辺は必ずしも `(w, その頂点自身)` ではない」
    /// (`SwitchEdge_Vert1`/`SwitchEdge_Vert2` が異なる場合がある) ことを
    /// 汎用的に扱うために使う。
    fn other_endpoint(&self, edge_idx: usize, known: usize) -> usize {
        let (u, v) = self.edge_endpoints[edge_idx];
        if known == u {
            v
        } else if known == v {
            u
        } else if known == prim(u) {
            prim(v)
        } else if known == prim(v) {
            prim(u)
        } else {
            unreachable!("vertex {known} is not related to edge {edge_idx} ({u},{v})")
        }
    }

    /// `from` からその辺を辿るとき、順方向 (残余=cap-flow) か逆方向
    /// (残余=flow) かを判定する。
    fn is_forward_from(&self, from: usize, edge_idx: usize) -> bool {
        let (u, v) = self.edge_endpoints[edge_idx];
        if from == u || from == prim(v) {
            true
        } else if from == v || from == prim(u) {
            false
        } else {
            unreachable!("vertex {from} is not related to edge {edge_idx} ({u},{v})")
        }
    }

    /// `from` から辺 `edge_idx` を辿ったときの残余容量。
    fn rescap_from(&self, from: usize, edge_idx: usize) -> i32 {
        self.rescap_dir(edge_idx, self.is_forward_from(from, edge_idx))
    }

    /// 直前に [`add_edge`] で追加した辺 `u→v` を取り消す (LIFO)。4 箇所
    /// (`u`・`v`・`prim(v)`・`prim(u)` それぞれの隣接リスト) から末尾を
    /// pop する — `add_edge` が必ずこの順・この 4 箇所へ登録するため、
    /// 直後に呼べば正しく元に戻る。到達性の一時テスト用の辺を後始末する
    /// ためだけに使う (呼び出し側は、対象の辺を追加した後に他の辺を
    /// 追加していないことを保証する責任を持つ)。
    #[allow(dead_code)]
    pub(crate) fn pop_edge(&mut self, u: usize, v: usize) {
        let (pu, pv) = (prim(u), prim(v));
        self.adjacency[u].pop();
        self.adjacency[v].pop();
        self.adjacency[pv].pop();
        self.adjacency[pu].pop();
        self.edges.pop();
        self.edge_endpoints.pop();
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
#[allow(dead_code)]
pub(crate) fn check_reachable(g: &mut BnsGraph, a: usize, b: usize) -> bool {
    g.add_edge(VERTEX_S, x_of(a), 1, 0);
    g.add_edge(y_of(b), VERTEX_T, 1, 0);
    let found = search_augmenting_path(g).is_some();
    g.pop_edge(y_of(b), VERTEX_T);
    g.pop_edge(VERTEX_S, x_of(a));
    found
}

// --- ブロッサム収縮探索本体 (`ichi_bns.c` の移植) -------------------------

/// `BasePtr` の特殊値: まだ一度も触れられていない (`NO_VERTEX`)。
const NO_BASE: i64 = -2;
/// `BasePtr` の特殊値: この頂点自身がブロッサムの基点 (`BLOSSOM_BASE`)。
const SELF_BASE: i64 = -1;

/// `Tree` の状態。実 InChI の 4 段階 (`TREE_NOT_IN_M`/`TREE_IN_2`/
/// `TREE_IN_2BLOSS`/`TREE_IN_1`) をそのまま数値の大小関係として使う
/// (`TREE_MARK` は「より大きい状態にだけ単調に上書きする」)。
const TREE_NOT_IN_M: u8 = 0;
const TREE_IN_2: u8 = 1;
const TREE_IN_2BLOSS: u8 = 2;
const TREE_IN_1: u8 = 3;

fn tree_mark(tree: &mut [u8], v: usize, mark: u8) {
    if tree[v] < mark {
        tree[v] = mark;
    }
}

/// s-reachable か (`TREE_IS_S_REACHABLE`/`TREE_IS_ON_SCANQ` は実 InChI で
/// 同一マクロ)。
fn tree_is_s_reachable(tree: &[u8], v: usize) -> bool {
    tree[v] >= TREE_IN_2BLOSS
}

/// `FindBase`: 経路圧縮付き union-find で `v` の属するブロッサムの基点を
/// 求める。まだ一度も触れられていなければ [`NO_BASE`]。
fn find_base(v: usize, base_ptr: &mut [i64]) -> i64 {
    match base_ptr[v] {
        NO_BASE => NO_BASE,
        SELF_BASE => v as i64,
        p => {
            let b = find_base(p as usize, base_ptr);
            base_ptr[v] = b;
            b
        }
    }
}

/// `SwitchEdge[from]` が「`from` から `w1` へ、辺をたどると `w2` に着く」
/// スイッチ辺と一致するか (`SwitchEdge_Vert1(from)==w1 &&
/// SwitchEdge_Vert2(from)==w2` 相当)。探索ループの「T/T' の辺は避ける」
/// 判定に使う。
fn is_switch_edge(
    g: &BnsGraph,
    switch_edge: &[Option<(usize, usize)>],
    from: usize,
    w1: usize,
    w2: usize,
) -> bool {
    match switch_edge[from] {
        Some((sv1, sie)) => sv1 == w1 && g.other_endpoint(sie, sv1) == w2,
        None => false,
    }
}

/// `FindPathToVertex_s`: ブロッサム基点 `start` から `s` までの、
/// スイッチ辺をたどったブロッサム基点の列 (`path[0]=start`,
/// `path.last()==VERTEX_S`)。
fn find_path_to_s(
    base_ptr: &mut [i64],
    switch_edge: &[Option<(usize, usize)>],
    start: usize,
) -> Vec<usize> {
    let mut path = vec![start];
    let mut x = start;
    while x != VERTEX_S {
        let (w1, _) = switch_edge[x].expect("s-reachable base must have a switch edge");
        x = find_base(w1, base_ptr) as usize;
        path.push(x);
    }
    path
}

/// `MakeBlossom`: 辺 `u→v` (残余容量あり) が、既に s-reachable な
/// `prim(v)` と `u` (別ブロッサム) を繋いだことで新しいブロッサムが
/// 形成される。両者の `s` までの経路を比較して最後の共通基点を求め
/// (さらに残余容量 `>=2` なら基点をさらに `s` 側へ延長し)、間の頂点を
/// 全て新しい基点の下に吸収する。新しい基点を返す。
#[allow(clippy::too_many_arguments)]
fn make_blossom(
    g: &BnsGraph,
    scan_q: &mut Vec<usize>,
    base_ptr: &mut [i64],
    switch_edge: &mut [Option<(usize, usize)>],
    tree: &mut [u8],
    u: usize,
    v: usize,
    edge_idx: usize,
    b_u: usize,
    b_v: usize,
) -> usize {
    let pu = find_path_to_s(base_ptr, switch_edge, b_u);
    let pv = find_path_to_s(base_ptr, switch_edge, b_v);

    let mut i = pu.len() as isize - 1;
    let mut j = pv.len() as isize - 1;
    while i >= 0 && j >= 0 && pu[i as usize] == pv[j as usize] {
        i -= 1;
        j -= 1;
    }
    i += 1;
    let mut i = i as usize;
    let mut w = pu[i];

    // 残余容量 >= 2 ならブロッサムをさらに s 側へ延長する。
    loop {
        if w == VERTEX_S {
            break;
        }
        let (z, izw) = switch_edge[w].expect("s-reachable vertex must have a switch edge");
        if g.rescap_from(z, izw) < 2 {
            break;
        }
        i += 1;
        w = pu[i];
    }

    // Pu 側 (w の手前まで、w 自身は除く) を吸収する。
    for k in (0..i).rev() {
        let z = pu[k];
        base_ptr[z] = w as i64;
        base_ptr[prim(z)] = w as i64;
        if !tree_is_s_reachable(tree, prim(z)) {
            switch_edge[prim(z)] = Some((prim(v), edge_idx));
            scan_q.push(prim(z));
            tree_mark(tree, prim(z), TREE_IN_2BLOSS);
        }
    }
    // Pv 側 (発散点 j まで込み) を吸収する。
    let j = j as isize; // may be -1: an empty range, nothing to absorb
    for k in (0..=j).rev() {
        let z = pv[k as usize];
        base_ptr[z] = w as i64;
        base_ptr[prim(z)] = w as i64;
        if !tree_is_s_reachable(tree, prim(z)) {
            switch_edge[prim(z)] = Some((u, edge_idx));
            scan_q.push(prim(z));
            tree_mark(tree, prim(z), TREE_IN_2BLOSS);
        }
    }
    // w' も新しいブロッサムに加える。
    if !tree_is_s_reachable(tree, prim(w)) {
        switch_edge[prim(w)] = Some((u, edge_idx));
        scan_q.push(prim(w));
        tree_mark(tree, prim(w), TREE_IN_2BLOSS);
    }

    w
}

/// `BalancedNetworkSearch` の探索本体: `s` から `t` へ augmenting path を
/// 探し、見つかれば各頂点の `switch_edge` (経路復元用) を残して `true` を
/// 返す。グラフ自体 (フロー) は変更しない。
fn search_for_t(g: &BnsGraph, switch_edge: &mut [Option<(usize, usize)>]) -> bool {
    let n = g.n_vert();
    let mut base_ptr: Vec<i64> = vec![NO_BASE; n];
    let mut tree: Vec<u8> = vec![TREE_NOT_IN_M; n];
    let mut scan_q: Vec<usize> = vec![VERTEX_S];

    // t は初期状態で s のブロッサムに属するものとして扱う (実 InChI の
    // `BasePtr[Vertex_t]=Vertex_s` に相当) — これにより、t が誰かの
    // 隣接頂点として直接スキャンされたとき、既存の「別ブロッサムへの
    // 到達でブロッサムを作る」分岐が t にも一様に (特別扱いなしで)
    // 適用される (詳細はモジュールテストのトレース参照)。
    base_ptr[VERTEX_T] = VERTEX_S as i64;
    base_ptr[VERTEX_S] = SELF_BASE;
    tree[VERTEX_S] = TREE_IN_1;

    let mut k = 0;
    while k < scan_q.len() {
        let u = scan_q[k];
        let mut b_u = find_base(u, &mut base_ptr) as usize;

        for &(v, edge_idx, forward) in &g.adjacency[u] {
            // T の辺 (u に到達させた張本人の辺) は避ける。
            if is_switch_edge(g, switch_edge, u, v, u) {
                continue;
            }
            if g.rescap_dir(edge_idx, forward) <= 0 {
                continue;
            }
            let b_v_raw = find_base(v, &mut base_ptr);
            if b_v_raw == NO_BASE {
                // v はまだ T にも T' にも属さない — 新規に追加する。
                switch_edge[v] = Some((u, edge_idx));
                base_ptr[prim(v)] = v as i64;
                base_ptr[v] = SELF_BASE;
                scan_q.push(v);
                tree_mark(&mut tree, v, TREE_IN_1);
                tree_mark(&mut tree, prim(v), TREE_IN_2);
            } else {
                let b_v = b_v_raw as usize;
                // T' の辺は避ける。
                let avoid_t_prime = is_switch_edge(g, switch_edge, prim(u), prim(v), prim(u));
                if tree_is_s_reachable(&tree, prim(v)) && !avoid_t_prime && b_u != b_v {
                    let w = make_blossom(
                        g, &mut scan_q, &mut base_ptr, switch_edge, &mut tree, u, v, edge_idx,
                        b_u, b_v,
                    );
                    b_u = w;
                    if prim(w) == VERTEX_T {
                        return true;
                    }
                }
            }
        }
        k += 1;
    }
    false
}

/// `rescap_mark`: `from` から辺 `edge_idx` をたどったときの残余容量。
/// 同じ辺が経路中に 2 回目 (`P` と `P'` の両方) 現れた場合は容量を
/// 半分にする (両方に同時に `delta` を適用するので、単独では
/// `delta<=cap` でも 2 回分だと超過しうるため)。
fn rescap_mark(g: &BnsGraph, marked: &mut HashSet<usize>, from: usize, edge_idx: usize) -> i32 {
    let cap = g.rescap_from(from, edge_idx);
    if marked.insert(edge_idx) {
        cap
    } else {
        cap / 2
    }
}

/// `FindPathCap`: `switch_edge` を辿って `x`-`y` 間 (`s`-`t` 間の一部) の
/// 経路とその補経路上の残余容量の最小値を求める。
fn find_path_cap(
    g: &BnsGraph,
    switch_edge: &[Option<(usize, usize)>],
    marked: &mut HashSet<usize>,
    x: usize,
    y: usize,
    mut delta: i32,
) -> i32 {
    let (w, ie) = switch_edge[y].expect("y must be s-reachable (have a switch edge)");
    let z = g.other_endpoint(ie, w);
    let cap = rescap_mark(g, marked, w, ie);
    delta = delta.min(cap);
    if w != x {
        delta = delta.min(find_path_cap(g, switch_edge, marked, x, w, delta));
    }
    if z != y {
        delta = delta.min(find_path_cap(g, switch_edge, marked, prim(y), prim(z), delta));
    }
    delta
}

/// `AugmentEdge`: 辺 `edge_idx` のフローを `w` から `z` へ向かう方向に
/// `delta` だけ動かす (`w`/`z` が辺の格納方向と逆なら符号反転)。
fn augment_edge(g: &mut BnsGraph, w: usize, z: usize, edge_idx: usize, delta: i32) {
    let forward = g.is_forward_from(w, edge_idx);
    let e = &mut g.edges[edge_idx];
    if forward {
        e.flow += delta;
    } else {
        e.flow -= delta;
    }
    debug_assert!((0..=e.cap).contains(&e.flow), "flow {} out of [0,{}] on edge to {z}", e.flow, e.cap);
}

/// `PullFlow`: `switch_edge` を辿りながら `x`-`y` 間 (及びその補経路) の
/// 各辺に実際に `delta` を適用する。共有される辺は `P`・`P'` 両方から
/// 2 回訪れられ、その都度 `delta` が加減される (これが正しい —
/// [`rescap_mark`] が事前に容量を半分に見積もっているのはこのため)。
fn pull_flow(
    g: &mut BnsGraph,
    switch_edge: &[Option<(usize, usize)>],
    x: usize,
    y: usize,
    delta: i32,
) {
    let (w, ie) = switch_edge[y].expect("y must be s-reachable (have a switch edge)");
    let z = g.other_endpoint(ie, w);
    if w != x {
        pull_flow(g, switch_edge, x, w, delta);
    }
    augment_edge(g, w, z, ie, delta);
    if z != y {
        pull_flow(g, switch_edge, prim(y), prim(z), delta);
    }
}

/// 探索だけ行い、見つかった経路 (`switch_edge` テーブル) とボトルネック
/// 残余容量を返す。フローはまだ変更しない — [`check_reachable`] が
/// 副作用なしの存在チェックとして使うため、探索と適用を分離してある。
fn search_augmenting_path(g: &BnsGraph) -> Option<(Vec<Option<(usize, usize)>>, i32)> {
    let n = g.n_vert();
    let mut switch_edge: Vec<Option<(usize, usize)>> = vec![None; n];
    if !search_for_t(g, &mut switch_edge) {
        return None;
    }
    let mut marked = HashSet::new();
    let delta = find_path_cap(g, &switch_edge, &mut marked, VERTEX_S, VERTEX_T, i32::MAX);
    debug_assert!(delta > 0);
    Some((switch_edge, delta))
}

/// 1 回分の augmenting-path 探索。見つかったフローの増分 (`> 0`) を
/// 返し、実際に押し込む。見つからなければ `0`。
pub(crate) fn balanced_network_search(g: &mut BnsGraph) -> i32 {
    match search_augmenting_path(g) {
        Some((switch_edge, delta)) => {
            pull_flow(g, &switch_edge, VERTEX_S, VERTEX_T, delta);
            delta
        }
        None => 0,
    }
}

/// [`balanced_network_search`] を augmenting path が見つからなくなるまで
/// 繰り返す。押し込んだフローの合計を返す。`max_iterations` は無限ループ
/// 防止の安全弁 (実 InChI の `BN_MAX_ALTP` にならい既定 16)。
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
    /// 確認する — このモジュールが存在する理由そのものの検証。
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

    /// **ブロッサム収縮が実際に必要な最小合成テスト** — 古典的な「花」
    /// (blossom) 形の例: 中心の奇数長サイクル (3 頂点) に 1 本の茎が
    /// ぶら下がる。頂点容量は全て 1 (0/1 マッチング相当)。
    /// 最大マッチングは 2 (例: 茎の根本の辺 + サイクル内のどれか 1 辺)。
    /// 素朴な BFS (ブロッサム収縮なし) は、サイクルに沿って進んだ末に
    /// 自分自身に戻ってくる縮退を正しく扱えず、本来存在する 2 本目の
    /// augmenting path を見逃す — ブロッサム収縮はこのサイクルを 1 頂点に
    /// 「収縮」して縮退を回避することで、この 2 本目を正しく見つける。
    #[test]
    fn blossom_flower_needs_contraction() {
        // 頂点: 0=茎の先端 (根), 1,2,3=奇数サイクル (0 は 1 に接続)。
        let mut g = BnsGraph::new(2 * 4 + 2);
        for i in 0..4usize {
            g.add_edge(VERTEX_S, x_of(i), 1, 0);
        }
        g.add_edge(x_of(0), y_of(1), 1, 0); // 茎
        g.add_edge(x_of(1), y_of(2), 1, 0); // サイクル
        g.add_edge(x_of(2), y_of(3), 1, 0);
        g.add_edge(x_of(3), y_of(1), 1, 0);
        let total = run_balanced_network_search(&mut g, 16);
        assert_eq!(total, 2, "max matching of a flower graph must be 2");
    }

    /// I94 で見つかった過剰到達性バグの最小合成再現: 2 組の独立した
    /// 「二重結合を持つ原子ペア」が、それ自身は二重結合を持たない
    /// (頂点容量 0 の) 中継原子だけを介して繋がっている場合、両者は
    /// 到達不能なままであるべき (中継原子には押し込める "予備" が
    /// 全く無いため)。素朴な BFS 版はこのケースを正しく判定できず、
    /// 鏡像経由の見かけ上のパスを見つけてしまっていた
    /// (`bns_diff_corpus` で 16.2% の分子に実際に影響していたバグ、
    /// 環状リン酸ジエステルで橋渡しされた無関係な 2 組の -OH ペアの
    /// 誤併合として顕在化した)。
    #[test]
    fn unrelated_double_bonds_via_zero_capacity_relay_not_reachable() {
        // pair 0-1: 二重結合ペア (容量2・フロー1)。pair 2 (容量0の中継、
        // 例えば置換基だけを持つ飽和炭素) を挟んで pair 3-4 の別の
        // 二重結合ペアに繋がる。0⇔1 と 3⇔4 は完全に無関係であるべき。
        let mut g = BnsGraph::new(2 * 5 + 2);
        g.add_edge(x_of(0), y_of(1), 2, 1);
        g.add_edge(x_of(1), y_of(2), 2, 0); // 単結合、中継原子へ
        g.add_edge(x_of(2), y_of(3), 2, 0); // 単結合、中継原子から
        g.add_edge(x_of(3), y_of(4), 2, 1);
        // 頂点容量: pair2 (中継) だけ 0、他は実際の使用量ぶんだけ。
        g.add_edge(VERTEX_S, x_of(0), 0, 0);
        g.add_edge(VERTEX_S, x_of(1), 1, 1);
        g.add_edge(VERTEX_S, x_of(2), 0, 0);
        g.add_edge(VERTEX_S, x_of(3), 1, 1);
        g.add_edge(VERTEX_S, x_of(4), 0, 0);
        assert!(
            !check_reachable(&mut g, 0, 4),
            "unrelated double bonds bridged only by a zero-capacity relay must stay unreachable"
        );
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
