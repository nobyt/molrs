//! 数え上げ系の指数: 道・歩道・マッチング・独立集合・全域木・分子 ID。

use super::mol::TopoGraph;
use super::Out;
use std::collections::HashMap;

const MAX_ORDER: usize = 10;

pub(super) fn n_components(g: &TopoGraph) -> usize {
    let mut seen = vec![false; g.n];
    let mut count = 0;
    for s in 0..g.n {
        if seen[s] {
            continue;
        }
        count += 1;
        seen[s] = true;
        let mut stack = vec![s];
        while let Some(u) = stack.pop() {
            for &(v, _) in &g.adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    stack.push(v);
                }
            }
        }
    }
    count
}

/// 1 原子から出る長さ k の単純道の数と、結合次数積の和。
#[derive(Clone, Copy, Default)]
struct PathSums {
    count: [f64; MAX_ORDER + 1],
    pi: [f64; MAX_ORDER + 1],
}

fn path_sums(g: &TopoGraph, start: usize) -> PathSums {
    fn go(g: &TopoGraph, u: usize, k: usize, w: f64, seen: &mut [bool], out: &mut PathSums) {
        out.count[k] += 1.0;
        out.pi[k] += w;
        if k == MAX_ORDER {
            return;
        }
        seen[u] = true;
        for &(v, b) in &g.adj[u] {
            if !seen[v] {
                go(g, v, k + 1, w * g.bonds[b].order, seen, out);
            }
        }
        seen[u] = false;
    }
    let mut out = PathSums::default();
    go(g, start, 0, 1.0, &mut vec![false; g.n], &mut out);
    out
}

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let n = g.n as f64;

    // ---- 道 ----
    let paths: Vec<PathSums> = (0..g.n).map(|i| path_sums(g, i)).collect();
    // 長さ 1 以上の道は両端から 1 回ずつ数えられる
    let total = |f: &dyn Fn(&PathSums) -> f64| paths.iter().map(f).sum::<f64>() / 2.0;
    let (mut all, mut all_pi) = (n, n);
    for k in 1..=MAX_ORDER {
        let count = total(&|p| p.count[k]);
        let pi = total(&|p| p.pi[k]);
        all += count;
        all_pi += pi;
        out.push(format!("MPC{k}"), count);
        out.push(format!("piPC{k}"), (pi + 1.0).ln());
    }
    out.push("TMPC10", all);
    out.push("TpiPC10", (all_pi + 1.0).ln());

    // ---- 歩道 ----
    let mut walks = vec![vec![1.0; g.n]]; // walks[k][i] = i から出る長さ k の歩道数
    for k in 0..MAX_ORDER {
        let next = g
            .adj
            .iter()
            .map(|nb| nb.iter().map(|&(j, _)| walks[k][j]).sum())
            .collect();
        walks.push(next);
    }
    let mut total_walks = n;
    for (k, w) in walks.iter().enumerate().skip(1) {
        let sum: f64 = w.iter().sum();
        let v = if k == 1 { 0.5 * sum } else { (sum + 1.0).ln() };
        total_walks += v;
        out.push(format!("MWC{k:02}"), v);
    }
    out.push("TMWC10", total_walks);
    let mut total_closed = n;
    for k in 2..=MAX_ORDER {
        // 閉歩道数 = Σ λ^k は整数なので丸めて誤差を消す
        let closed: f64 = g
            .adj_eigen()
            .values
            .iter()
            .map(|l| l.powi(k as i32))
            .sum::<f64>()
            .round();
        let v = (closed + 1.0).ln();
        total_closed += v;
        out.push(format!("SRW{k:02}"), v);
    }
    out.push("TSRW10", total_closed);

    // Randić の道/歩道形状指数
    for (k, w) in walks.iter().enumerate().take(6).skip(2) {
        let ratio: f64 = paths.iter().zip(w).map(|(p, w)| p.count[k] / w).sum();
        out.push(format!("PW{k}"), ratio / n);
    }

    // ---- マッチング・独立集合 ----
    let z = frontier_count(g, Structure::Matching);
    out.push("HosoyaZ", z);
    out.push("LnHosoyaZ", z.ln());
    let s = frontier_count(g, Structure::IndependentSet);
    out.push("MerrifieldSimmons", s);
    out.push("LnMerrifieldSimmons", s.ln());
    out.push(
        "PerfectMatchings",
        frontier_count(g, Structure::PerfectMatching),
    );

    // ---- 分子 ID (重み付き道の総和) ----
    let ids = atomic_ids(g);
    type Check = fn(u8) -> bool;
    let kinds: [(&str, Check); 6] = [
        ("", |_| true),
        ("_h", |z| z != 1 && z != 6),
        ("_C", |z| z == 6),
        ("_N", |z| z == 7),
        ("_O", |z| z == 8),
        ("_X", |z| matches!(z, 9 | 17 | 35 | 53 | 85 | 117)),
    ];
    for (suffix, check) in kinds {
        let v: f64 = (0..g.n).filter(|&i| check(g.z[i])).map(|i| ids[i]).sum();
        out.push_if(g.connected, format!("MID{suffix}"), v);
        out.push_if(g.connected, format!("AMID{suffix}"), v / n);
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Structure {
    Matching,
    PerfectMatching,
    IndependentSet,
}

fn frontier_count(g: &TopoGraph, kind: Structure) -> f64 {
    let adj: Vec<Vec<(usize, f64)>> = g
        .adj
        .iter()
        .map(|nb| nb.iter().map(|&(v, _)| (v, 0.0)).collect())
        .collect();
    // (+, そのまま) で数え上げ
    frontier_fold(&adj, kind, 1.0, |a, b| a + b, |c, _| c).unwrap_or(0.0)
}

/// 辺の費用の和が最小の完全マッチングの費用。完全マッチングがなければ `None`。
pub(super) fn min_cost_perfect_matching(adj: &[Vec<(usize, f64)>]) -> Option<f64> {
    frontier_fold(adj, Structure::PerfectMatching, 0.0, f64::min, |c, w| c + w)
}

/// マッチング/独立集合全体にわたる畳み込みを、辺境 (frontier) 上の動的計画法で
/// 厳密に求める。`combine` が選択肢の統合、`extend` が辺の採用。
///
/// 頂点を 1 つずつ加え、未処理の隣接頂点を持つ処理済み頂点だけの状態
/// (マッチ済みか / 選択済みか) を覚える。分子グラフは木幅が小さいので
/// 状態数は僅かで済む。辺境が大きくなり過ぎたら NaN、該当構造がなければ `None`。
fn frontier_fold(
    adj: &[Vec<(usize, f64)>],
    kind: Structure,
    start: f64,
    combine: impl Fn(f64, f64) -> f64,
    extend: impl Fn(f64, f64) -> f64,
) -> Option<f64> {
    const MAX_STATES: usize = 1 << 20;
    let n = adj.len();
    let mut done = vec![false; n];
    let mut remaining: Vec<usize> = adj.iter().map(|nb| nb.len()).collect();
    let mut frontier: Vec<usize> = Vec::new();
    let mut states: HashMap<u64, f64> = HashMap::from([(0, start)]);
    for _ in 0..n {
        // 加えた後の辺境が最小になる頂点を貪欲に選ぶ
        let v = (0..n)
            .filter(|&v| !done[v])
            .min_by_key(|&v| {
                let closes = adj[v]
                    .iter()
                    .filter(|&&(u, _)| done[u] && remaining[u] == 1)
                    .count() as i64;
                let stays = i64::from(remaining[v] > 0);
                let touching = i64::from(remaining[v] < adj[v].len());
                (stays - closes, -touching, v)
            })
            .expect("unprocessed vertex");
        // 辺境にいる隣接頂点の (位置, 辺の費用)
        let slots: Vec<(usize, f64)> = adj[v]
            .iter()
            .filter_map(|&(u, w)| Some((frontier.iter().position(|&x| x == u)?, w)))
            .collect();
        let bit = 1u64 << frontier.len();
        frontier.push(v);
        done[v] = true;
        for &(u, _) in &adj[v] {
            remaining[u] -= 1;
        }

        let keep: Vec<usize> = (0..frontier.len())
            .filter(|&s| remaining[frontier[s]] > 0)
            .collect();
        let dropped = (0..frontier.len())
            .filter(|s| !keep.contains(s))
            .fold(0u64, |acc, s| acc | 1 << s);
        let mut next: HashMap<u64, f64> = HashMap::new();
        let mut emit = |state: u64, c: f64| {
            // 完全マッチングでは、辺境を去る頂点は必ずマッチ済み
            if kind == Structure::PerfectMatching && state & dropped != dropped {
                return;
            }
            let packed = keep
                .iter()
                .enumerate()
                .fold(0u64, |acc, (t, &s)| acc | (state >> s & 1) << t);
            next.entry(packed)
                .and_modify(|x| *x = combine(*x, c))
                .or_insert(c);
        };
        for (&state, &c) in &states {
            emit(state, c);
            if kind == Structure::IndependentSet {
                if slots.iter().all(|&(s, _)| state >> s & 1 == 0) {
                    emit(state | bit, c);
                }
            } else {
                for &(s, w) in &slots {
                    if state >> s & 1 == 0 {
                        emit(state | bit | 1 << s, extend(c, w));
                    }
                }
            }
        }
        states = next;
        frontier = keep.iter().map(|&s| frontier[s]).collect();
        if states.len() > MAX_STATES || frontier.len() > 62 {
            return Some(f64::NAN);
        }
    }
    states.into_values().reduce(combine)
}

/// Randić の原子 ID: 1 + ½ Σ_道 Π (d_i d_j)^(-1/2)。
/// 重みの積が 1e20 に達した道はそれ以上延ばさない (mordred と同じ打ち切り)。
fn atomic_ids(g: &TopoGraph) -> Vec<f64> {
    struct Search<'a> {
        g: &'a TopoGraph,
        seen: Vec<bool>,
        sum: f64,
        budget: u64,
    }
    impl Search<'_> {
        fn go(&mut self, u: usize, w: f64) {
            if self.budget == 0 {
                self.sum = f64::NAN;
                return;
            }
            self.budget -= 1;
            self.seen[u] = true;
            for &(v, _) in &self.g.adj[u] {
                if self.seen[v] {
                    continue;
                }
                let w = w * (self.g.degree(u) * self.g.degree(v)) as f64;
                self.sum += w.powf(-0.5);
                if w < 1e20 {
                    self.go(v, w);
                }
            }
            self.seen[u] = false;
        }
    }
    let mut s = Search {
        g,
        seen: vec![false; g.n],
        sum: 0.0,
        budget: 50_000_000,
    };
    (0..g.n)
        .map(|i| {
            s.sum = 0.0;
            s.go(i, 1.0);
            1.0 + s.sum / 2.0
        })
        .collect()
}
