//! 立体要素 (四面体中心・二重結合) に作用するグラフ自己同型の列挙 (I129)。
//!
//! 実 InChI は接続表を変えない番号の付け替え (= グラフの自己同型) の中で立体
//! 記述子が最小になるものを選び、鏡像についても同じ最小化をして両者を比べる
//! (`ichicano.c` の `map_stereo_bonds4`)。未定義候補が立体源性かどうかも
//! 「配置を反転した構造へ移す自己同型があるか」で決まる。どちらもここの
//! [`StereoGraph::for_each`] で自己同型を列挙して判定する。
//!
//! 立体要素どうしを結ぶ経路に乗らない部分 (CF3・tBu・フェニル等) は、入れ
//! 替えても立体要素に影響しないので「枝」として畳み、探索の対象から外す。

use super::layers::Component;
use crate::graph::MoleculeGraph;

/// 立体要素の内部パリティ。実 InChI の `AB_PARITY_*` と同じ値。
pub(crate) const ODD: u8 = 1;
pub(crate) const EVEN: u8 = 2;
pub(crate) const UNDEF: u8 = 4;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) enum Site {
    /// 同位体を持つ原子。`parity` には同位体の種類の番号 ([`UNDEF`] より大きい
    /// 値) を入れる。番号付けでは立体より先に最小化される。
    Isotope(usize),
    /// (大きい番号, 小さい番号)
    Bond(usize, usize),
    Center(usize),
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct Element {
    pub site: Site,
    pub parity: u8,
}

/// パリティの反転。未定義はそのまま。
pub(crate) fn flipped(parity: u8, flip: bool) -> u8 {
    if flip && parity <= EVEN {
        3 - parity
    } else {
        parity
    }
}

/// 可動 H 群を仮想節点として加えた、正準番号空間のグラフ。
pub(crate) struct StereoGraph {
    /// 重原子数。節点 1..=n が原子、それより上が可動 H 群。
    n: usize,
    adj: Vec<Vec<usize>>,
    color: Vec<usize>,
    /// アレンの中央の原子 (立体は両端の置換基で決まる)
    allenes: Vec<usize>,
}

/// 1 回の探索で調べる割り当ての上限。
const BUDGET: usize = 200_000;

impl StereoGraph {
    /// `label` は原子 (元の idx) ごとの追加の色。同位体を区別するときに使う。
    pub(crate) fn new(
        g: &MoleculeGraph,
        comp: &Component,
        tgroup: &[bool],
        label: impl Fn(usize) -> u8,
    ) -> Self {
        let n = comp.inv.len();
        let total = n + comp.mobile.len();
        let mut adj = comp.adj.clone();
        adj.resize(total + 1, Vec::new());
        let mut keys = vec![String::new(); total + 1];
        for c in 1..=n {
            let orig = comp.inv[c - 1];
            let a = &g.atoms[orig];
            // 電荷は区別に使わない (アリルアニオン `C-C=C-[CH-]-C` の両端は対等)
            keys[c] = format!(
                "{}|{}|{}|{}",
                a.symbol,
                comp.fixed_h[c],
                tgroup[orig],
                label(orig)
            );
        }
        for (k, (mh, neg, members)) in comp.mobile.iter().enumerate() {
            let node = n + 1 + k;
            keys[node] = format!("*|{mh}|{neg}");
            for &m in members {
                adj[m].push(node);
                adj[node].push(m);
            }
        }
        let mut color = rank(&keys);
        loop {
            let next = rank(
                &(0..=total)
                    .map(|c| {
                        let mut nb: Vec<usize> = adj[c].iter().map(|&x| color[x]).collect();
                        nb.sort_unstable();
                        (color[c], nb)
                    })
                    .collect::<Vec<_>>(),
            );
            if next == color {
                break;
            }
            color = next;
        }
        StereoGraph { n, adj, color, allenes: Vec::new() }
    }

    /// `allenes` (正準番号) の中心をアレンの中央として扱う。
    pub(crate) fn with_allenes(mut self, allenes: &[usize]) -> Self {
        self.allenes = allenes.to_vec();
        self
    }

    /// 二重結合・累積二重結合の両端を `(端, 鎖の側の隣接)` で返す。四面体中心は `None`。
    fn ends(&self, site: Site) -> Option<[(usize, usize); 2]> {
        match site {
            Site::Bond(a, b) if self.adj[a].contains(&b) => Some([(a, b), (b, a)]),
            Site::Bond(a, b) => self.heavy(a).find_map(|p| {
                let q = self.heavy(b).find(|&q| self.adj[p].contains(&q))?;
                Some([(a, p), (b, q)])
            }),
            Site::Center(c) if self.allenes.contains(&c) => {
                let mut nb = self.heavy(c);
                Some([(nb.next()?, c), (nb.next()?, c)])
            }
            _ => None,
        }
    }

    fn total(&self) -> usize {
        self.adj.len() - 1
    }

    /// 立体要素どうしを結ぶ経路に乗る節点。切断点 v の先に立体要素が無い部分を
    /// 全部落とした残り。
    fn core(&self, elements: &[Element]) -> Vec<bool> {
        let total = self.total();
        let mut is_site = vec![false; total + 1];
        let mut is_center = vec![false; total + 1];
        for e in elements {
            for (end, _) in self.ends(e.site).into_iter().flatten() {
                is_site[end] = true;
            }
            match e.site {
                Site::Center(c) if self.allenes.contains(&c) => is_site[c] = true,
                Site::Center(c) => {
                    is_site[c] = true;
                    is_center[c] = true;
                }
                Site::Isotope(c) => is_site[c] = true,
                Site::Bond(..) => {}
            }
        }
        // 要素の写り先になりうる原子も含めて、核を自己同型で閉じた集合にする
        let site_colors: std::collections::HashSet<usize> = (1..=total)
            .filter(|&c| is_site[c])
            .map(|c| self.color[c])
            .collect();
        for c in 1..=total {
            is_site[c] = site_colors.contains(&self.color[c]);
            is_center[c] = is_center[c] || (1..=total).any(|x| is_center[x] && self.color[x] == self.color[c]);
        }
        let mut core = vec![true; total + 1];
        core[0] = false;
        for v in 1..=total {
            let mut seen = vec![false; total + 1];
            seen[v] = true;
            let mut parts: Vec<Vec<usize>> = Vec::new();
            for &start in &self.adj[v] {
                if seen[start] {
                    continue;
                }
                seen[start] = true;
                let mut part = vec![start];
                let mut i = 0;
                while i < part.len() {
                    for &nb in &self.adj[part[i]] {
                        if !seen[nb] {
                            seen[nb] = true;
                            part.push(nb);
                        }
                    }
                    i += 1;
                }
                if !part.iter().any(|&a| is_site[a]) {
                    parts.push(part);
                }
            }
            // 中心に 2 か所以上で付く部分 (環) は、同じ色の隣接を 1 組だけ入れ替えられるとは
            // 限らない。C2 対称のスピロ中心 (`C1CCOC2(C1)CCCCO2`) は環どうしの交換が
            // 偶置換なので立体源性がある。そういう部分は畳まずに探索で調べる。
            // 4 か所で付くもの (ポルフィリンの中心の炭素) は公式も中心としない。
            let hold: Vec<Vec<usize>> = parts
                .iter()
                .map(|p| {
                    let mut k: Vec<usize> = self.adj[v].iter().filter(|x| p.contains(x)).map(|&x| self.color[x]).collect();
                    k.sort_unstable();
                    k
                })
                .collect();
            for (part, k) in parts.iter().zip(&hold) {
                let twin = k.len() == 2 && k[0] != k[1] && hold.iter().filter(|x| *x == k).count() > 1;
                if is_center[v] && (twin || k.len() == 3) {
                    continue;
                }
                for &a in part {
                    core[a] = false;
                }
            }
        }
        core
    }

    /// 重原子の隣接だけ (可動 H 群の節点を除く)
    fn heavy(&self, c: usize) -> impl Iterator<Item = usize> + '_ {
        self.adj[c].iter().copied().filter(|&x| x <= self.n)
    }

    /// `parent` の隣接 `x` の写り先。核なら π、枝なら π(parent) の同色の枝。
    fn image(&self, core: &[bool], pi: &[usize], parent: usize, x: usize) -> usize {
        if core[x] {
            return pi[x];
        }
        let same = |p: usize| {
            self.heavy(p)
                .filter(|&y| !core[y] && self.color[y] == self.color[x])
                .collect::<Vec<_>>()
        };
        let k = same(parent).iter().position(|&y| y == x).unwrap_or(0);
        same(pi[parent]).get(k).copied().unwrap_or(x)
    }

    /// 要素の写り先と、番号の大小関係の変化でパリティが反転するか。
    fn apply(&self, core: &[bool], pi: &[usize], site: Site) -> (Site, bool) {
        if let Some(ends) = self.ends(site) {
            let end = |(p, q): (usize, usize)| -> bool {
                let hi = self.heavy(p).filter(|&x| x != q).max();
                let img_hi = self.heavy(pi[p]).filter(|&x| x != pi[q]).max();
                hi.map(|x| self.image(core, pi, p, x)) != img_hi
            };
            let image = match site {
                Site::Bond(a, b) => Site::Bond(pi[a].max(pi[b]), pi[a].min(pi[b])),
                Site::Center(c) | Site::Isotope(c) => Site::Center(pi[c]),
            };
            return (image, end(ends[0]) ^ end(ends[1]));
        }
        match site {
            Site::Isotope(c) => (Site::Isotope(pi[c]), false),
            Site::Center(c) => {
                let mut nbs: Vec<usize> = self.heavy(c).collect();
                nbs.sort_unstable();
                let img: Vec<usize> = nbs.iter().map(|&x| self.image(core, pi, c, x)).collect();
                let mut sorted = img.clone();
                sorted.sort_unstable();
                let flip = super::stereo::perm_parity(&img, &sorted) == 1;
                (Site::Center(pi[c]), flip)
            }
            Site::Bond(..) => (site, false),
        }
    }

    /// 核の自己同型を列挙し、`visit(要素の写し)` が true を返したら止める。
    /// 返り値は止まったか。予算を超えたら途中で打ち切る。
    fn for_each(&self, elements: &[Element], mut visit: impl FnMut(&[(Site, bool)]) -> bool) -> bool {
        let core = self.core(elements);
        let Some(root) = (1..=self.total()).find(|&c| core[c]) else {
            return false;
        };
        // 幅優先順: 2 個目以降は必ず割り当て済みの隣接を持つ
        let mut order = vec![root];
        let mut via = vec![0usize; self.total() + 1];
        let mut seen = vec![false; self.total() + 1];
        seen[root] = true;
        let mut i = 0;
        while i < order.len() {
            let c = order[i];
            for &nb in &self.adj[c] {
                if core[nb] && !seen[nb] {
                    seen[nb] = true;
                    via[nb] = c;
                    order.push(nb);
                }
            }
            i += 1;
        }
        let mut pi = vec![0usize; self.total() + 1];
        let mut used = vec![false; self.total() + 1];
        let mut budget = BUDGET;
        self.extend(&core, &order, &via, 0, &mut pi, &mut used, &mut budget, &mut |pi| {
            let images: Vec<(Site, bool)> = elements
                .iter()
                .map(|e| self.apply(&core, pi, e.site))
                .collect();
            visit(&images)
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn extend(
        &self,
        core: &[bool],
        order: &[usize],
        via: &[usize],
        k: usize,
        pi: &mut [usize],
        used: &mut [bool],
        budget: &mut usize,
        visit: &mut dyn FnMut(&[usize]) -> bool,
    ) -> bool {
        let Some(&c) = order.get(k) else {
            return visit(pi);
        };
        let cands: Vec<usize> = if k == 0 {
            (1..=self.total()).collect()
        } else {
            self.adj[pi[via[c]]].clone()
        };
        for cand in cands {
            if !core[cand] || used[cand] || self.color[cand] != self.color[c] {
                continue;
            }
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            // 割り当て済み (pi != 0) の隣接との辺が保たれること
            if !self.adj[c]
                .iter()
                .all(|&x| !core[x] || pi[x] == 0 || self.adj[cand].contains(&pi[x]))
            {
                continue;
            }
            pi[c] = cand;
            used[cand] = true;
            if self.extend(core, order, via, k + 1, pi, used, budget, visit) {
                return true;
            }
            pi[c] = 0;
            used[cand] = false;
        }
        false
    }

    /// 要素 `x` の配置を反転した構造が、元の構造と同一か。`elements` のうち
    /// 未定義のものはパリティ未知の変数とみなし、どの値でも保たれることを
    /// 要求する。
    fn is_nonstereo(&self, elements: &[Element], x: usize) -> bool {
        // 同色の枝を 2 本持つ端点は、その 2 本の交換だけで反転する
        let core = self.core(elements);
        let twin_branches = |p: usize, q: usize| {
            let mut cs: Vec<usize> = self
                .heavy(p)
                .filter(|&y| y != q && !core[y])
                .map(|y| self.color[y])
                .collect();
            cs.sort_unstable();
            cs.windows(2).any(|w| w[0] == w[1])
        };
        let by_twins = match (self.ends(elements[x].site), elements[x].site) {
            (Some(ends), _) => ends.iter().any(|&(p, q)| twin_branches(p, q)),
            (None, Site::Center(c)) => twin_branches(c, 0),
            _ => false,
        };
        if by_twins {
            return true;
        }
        let parity_at: std::collections::HashMap<Site, u8> =
            elements.iter().map(|e| (e.site, e.parity)).collect();
        self.for_each(elements, |images| {
            elements.iter().zip(images).enumerate().all(|(i, (e, &(site, flip)))| {
                if i == x {
                    site == e.site && flip
                } else if e.parity == UNDEF {
                    site == e.site && !flip
                } else {
                    parity_at.get(&site) == Some(&flipped(e.parity, flip))
                }
            })
        })
    }

    /// 節点の色 (同じ色 = 自己同型で移りうる)
    pub(crate) fn color(&self, c: usize) -> usize {
        self.color[c]
    }

    /// 立体源性でないものを固定点まで取り除く。定義済みの中心も対象で、同位体
    /// だけで区別される中心 (`[13CH3][C@H](O)C`) が主層から落ちる。
    pub(crate) fn prune_nonstereo(&self, elements: &mut Vec<Element>) {
        loop {
            let hit = (0..elements.len())
                .find(|&i| self.is_nonstereo(elements, i));
            match hit {
                Some(i) => {
                    elements.remove(i);
                }
                None => return,
            }
        }
    }

    /// 番号の付け替えで得られる最小の記述子 `(元の構造, 鏡像)`。
    pub(crate) fn minimal(&self, elements: &[Element]) -> (Descriptor, Descriptor) {
        let build = |images: &[(Site, bool)], mirror: bool| {
            let mut d: Descriptor = elements
                .iter()
                .zip(images)
                .map(|(e, &(site, flip))| {
                    // 鏡映で反転するのは四面体中心だけ (E/Z は変わらない)
                    let m = mirror && matches!(site, Site::Center(_));
                    (site, flipped(e.parity, flip ^ m))
                })
                .collect();
            d.sort_unstable();
            d
        };
        let identity: Vec<(Site, bool)> = elements.iter().map(|e| (e.site, false)).collect();
        let mut abs = build(&identity, false);
        let mut inv = build(&identity, true);
        self.for_each(elements, |images| {
            abs = build(images, false).min(std::mem::take(&mut abs));
            inv = build(images, true).min(std::mem::take(&mut inv));
            false
        });
        (abs, inv)
    }
}

/// 整列済みの (要素, パリティ)。`Site` の順序により二重結合が先に並び、
/// `Vec` の辞書式比較が実 InChI の比較順 (二重結合 → 四面体中心) になる。
pub(crate) type Descriptor = Vec<(Site, u8)>;

fn rank<K: Ord>(keys: &[K]) -> Vec<usize> {
    let mut uniq: Vec<&K> = keys.iter().collect();
    uniq.sort_unstable();
    uniq.dedup();
    keys.iter()
        .map(|k| uniq.binary_search(&k).expect("key exists"))
        .collect()
}
