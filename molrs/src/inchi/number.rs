//! InChI 正準番号付け (I3)。
//!
//! InChI は分子を成分に分け、各成分内の重原子に 1 始まりの正準番号を付ける。
//! 番号は初期色 (元素・次数・H 数・電荷など) を Morgan 系の反復精緻化で
//! 細分し、同値類が残る場合は正準最小化 (各候補を試して最小の接続表を選ぶ)
//! で確定する。
//!
//! 検証: RDKit AuxInfo の `/N:` フィールド (公式の正準番号) と一致させる。
//!
//! 本ファイルは I3 で番号付け本体を実装する。まず成分分解
//! ([`connected_components`]) を提供する (formula.rs が使用)。

use super::normalize::MobileGroup;
use crate::graph::MoleculeGraph;

/// 重原子 (非 H) のインデックス一覧。番号付け本体 (I3) で使用する。
#[allow(dead_code)]
pub(crate) fn heavy_atoms(g: &MoleculeGraph) -> Vec<usize> {
    (0..g.atoms.len())
        .filter(|&i| g.atoms[i].symbol != "H")
        .collect()
}

/// 重原子の連結成分。各成分は原子インデックスの Vec。
/// 成分の順序は最小原子インデックスの昇順 (安定・決定的)。
pub(crate) fn connected_components(g: &MoleculeGraph) -> Vec<Vec<usize>> {
    let n = g.atoms.len();
    let is_heavy = |i: usize| g.atoms[i].symbol != "H";
    let mut comp = vec![usize::MAX; n];
    let mut n_comp = 0;
    for start in 0..n {
        if !is_heavy(start) || comp[start] != usize::MAX {
            continue;
        }
        let mut stack = vec![start];
        comp[start] = n_comp;
        while let Some(v) = stack.pop() {
            for &nb in &g.adjacency[v] {
                if is_heavy(nb) && comp[nb] == usize::MAX {
                    comp[nb] = n_comp;
                    stack.push(nb);
                }
            }
        }
        n_comp += 1;
    }
    let mut comps: Vec<Vec<usize>> = vec![Vec::new(); n_comp];
    for i in 0..n {
        if is_heavy(i) && comp[i] != usize::MAX {
            comps[comp[i]].push(i);
        }
    }
    // 各成分内は昇順、成分自体は最小 idx 昇順 (push 順で既に満たす)
    comps
}

/// 成分内の 1 原子の番号付け用データ。
///
/// InChI の正準番号付けは**単純グラフ** (結合次数なし) で行う — c 層に
/// 結合次数が現れないことと対応する (C#CCC#N が恒等番号になるのは
/// このため)。H 数はトポロジー精緻化の後の第 2 段でのみ効く (プロペンの
/// CH2 が CH3 より先)。可動 H 群 (カルボキシル等) のメンバーは固定 H を
/// 持たない扱いで等価化する (マロン酸で実証)。
struct NAtom {
    /// 元素順位: 炭素 = (0, "")、他は (1, symbol) でアルファベット順
    elem_key: (u8, String),
    degree: usize,
    /// 固定 H 数 (可動 H 群メンバーは 0)
    n_h: u8,
    /// 電荷 (可動群で相殺されるものは 0)
    charge: i8,
    /// 可動 H 群の番号 + 1 (0 は群に入らない)
    group: usize,
    /// 成分内ローカル隣接 (ローカル idx)
    nbrs: Vec<usize>,
}

/// 可動 H 群のメンバー原子の bool マップ (番号付けの等価化に使う)。
pub(crate) fn tautomer_group_members(g: &MoleculeGraph, groups: &[MobileGroup]) -> Vec<bool> {
    let mut member = vec![false; g.atoms.len()];
    for (eps, _, _) in groups {
        for &e in eps {
            member[e] = true;
        }
    }
    member
}

/// 成分 (重原子ローカル集合) の番号付けデータを作る。
fn build_natoms(g: &MoleculeGraph, atoms: &[usize], group_of: &[usize]) -> Vec<NAtom> {
    let mut local = std::collections::HashMap::new();
    for (li, &gi) in atoms.iter().enumerate() {
        local.insert(gi, li);
    }
    atoms
        .iter()
        .map(|&gi| {
            let a = &g.atoms[gi];
            let in_tgroup = group_of[gi] != 0;
            let n_h = if in_tgroup {
                0 // 可動 H はメンバー間で等価化 (群レベルで h 層に出る)
            } else {
                g.adjacency[gi]
                    .iter()
                    .filter(|&&x| g.atoms[x].symbol == "H")
                    .count() as u8
            };
            let charge = if in_tgroup && a.formal_charge < 0 {
                0 // 群内の負電荷はプロトン除去 (p 層) に正規化される
            } else {
                a.formal_charge
            };
            let mut nbrs = Vec::new();
            for &nb in &g.adjacency[gi] {
                if let Some(&lj) = local.get(&nb) {
                    nbrs.push(lj);
                }
            }
            nbrs.sort_unstable();
            let elem_key = if a.symbol == "C" {
                (0u8, String::new())
            } else {
                (1u8, a.symbol.clone())
            };
            NAtom {
                elem_key,
                degree: nbrs.len(),
                n_h,
                charge,
                group: group_of[gi],
                nbrs,
            }
        })
        .collect()
}

/// 隣接ランクによる反復精緻化。ranks はクラス id (0 始まり)。クラス数を返す。
fn refine(atoms: &[NAtom], ranks: &mut [usize]) -> usize {
    let n = atoms.len();
    let mut n_classes = ranks.iter().max().map_or(0, |m| m + 1);
    loop {
        let mut keys: Vec<(usize, Vec<usize>)> = Vec::with_capacity(n);
        for (i, a) in atoms.iter().enumerate() {
            let mut nb: Vec<usize> = a.nbrs.iter().map(|&j| ranks[j]).collect();
            nb.sort_unstable();
            keys.push((ranks[i], nb));
        }
        let mut sorted: Vec<&(usize, Vec<usize>)> = keys.iter().collect();
        sorted.sort();
        sorted.dedup();
        let new_n = sorted.len();
        for (i, r) in ranks.iter_mut().enumerate() {
            *r = sorted.binary_search(&&keys[i]).expect("key exists");
        }
        if new_n == n_classes {
            return n_classes;
        }
        n_classes = new_n;
    }
}

/// 番号付けの比較キー: (c 層, h 層, 可動 H 群, q 層) の順。前の層で差が
/// 付かない番号付けだけが次の層で比較される。立体による選択は
/// [`super::automorph`] が後から行う (I133)。
type CandKey = (Vec<Level>, Vec<u8>, Vec<GroupRow>, Vec<(i8, Vec<usize>)>);
type Candidate = (CandKey, Vec<usize>);

/// 分割の 1 段階で番号が確定した部分の接続表 (`CtPartFill`・`CtPartCompare`)。
///
/// 実 InChI は接続表全体の辞書順ではなく、同値類を 1 つ割るごとに比較する。
/// 同じ段階なら確定した部分が長い方が先で、同じ長さなら内容が小さい方が先。
type Level = (std::cmp::Reverse<usize>, Vec<(usize, usize)>);

/// 可動 H 群の行: (端点数, 可動 H と負電荷の合計, 負電荷, 端点の番号)
type GroupRow = (usize, u8, u8, Vec<usize>);

/// 番号付け → 可動 H 群の比較キー。
fn group_signature(
    atoms: &[NAtom],
    groups: &[MobileGroup],
    numbering: &[usize],
) -> Vec<GroupRow> {
    let mut rows: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for (a, &k) in atoms.iter().zip(numbering) {
        if a.group != 0 {
            rows.entry(a.group).or_default().push(k);
        }
    }
    let mut out: Vec<GroupRow> = rows
        .into_iter()
        .map(|(g, mut v)| {
            v.sort_unstable();
            let (_, h, neg) = groups[g - 1];
            (v.len(), h + neg, neg, v)
        })
        .collect();
    out.sort_unstable();
    out
}

/// 番号付け → h 層の比較キー (I131)。
///
/// 実 InChI は印字される文字列ではなく、正準番号順に並べた**原子ごとの固定
/// H 数の列**を比較する。H の少ない方が先だが、H を持たない原子は最後。
/// 1-ブチン `h1H,4H2,2H3` もシアナミド `h2H2` もこの規則で決まる。
fn h_signature(atoms: &[NAtom], numbering: &[usize]) -> Vec<u8> {
    let mut v = vec![0u8; atoms.len()];
    for (a, &k) in atoms.iter().zip(numbering) {
        v[k] = if a.n_h == 0 { u8::MAX } else { a.n_h };
    }
    v
}

/// 番号付け → q (電荷) 層の比較キー。h 層と同じ作りで、電荷 0 の原子は現れない。
fn q_signature(atoms: &[NAtom], numbering: &[usize]) -> Vec<(i8, Vec<usize>)> {
    let mut by_q: std::collections::BTreeMap<i8, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, a) in atoms.iter().enumerate() {
        if a.charge != 0 {
            by_q.entry(a.charge).or_default().push(numbering[i]);
        }
    }
    by_q.into_iter()
        .map(|(q, mut v)| {
            v.sort_unstable();
            (q, v)
        })
        .collect()
}

/// クラス `ranks` のうち、番号 `from` 以降で確定している原子の接続表と、
/// 次に確定すべき番号。c 層は「原子 k ごとに、より小さい番号の隣接」を並べる。
fn level_of(atoms: &[NAtom], ranks: &[usize], first_tied: usize, from: usize) -> Level {
    let mut rows = Vec::new();
    for (i, a) in atoms.iter().enumerate() {
        if (from..first_tied).contains(&ranks[i]) {
            rows.extend(a.nbrs.iter().filter(|&&j| ranks[j] < ranks[i]).map(|&j| (ranks[i], ranks[j])));
        }
    }
    rows.sort_unstable();
    (std::cmp::Reverse(first_tied + rows.len()), rows)
}

/// [`resolve`] の探索の状態。
struct Search<'a> {
    atoms: &'a [NAtom],
    groups: &'a [MobileGroup],
    twins: Vec<Option<usize>>,
    budget: usize,
    best: Option<Candidate>,
    /// 最初と直前に着いた葉。同じキーの葉どうしの対応は自己同型になる。
    first: Option<Candidate>,
    last: Option<Candidate>,
    /// 根からここまでに先頭へ固定した原子。
    path: Vec<usize>,
    /// 見つかった自己同型 (原子 → 原子)。
    autos: Vec<Vec<usize>>,
}

/// 覚えておく自己同型の数。
const MAX_AUTOS: usize = 256;

impl Search<'_> {
    /// 葉 (全原子の番号が決まった) に着いた。
    fn leaf(&mut self, key: CandKey, ranks: Vec<usize>) {
        let n = ranks.len();
        // キーは辺・元素・H 数・電荷・可動 H 群を全部決めるので、キーが同じ 2 つの番号付けで
        // 同じ番号になる原子どうしの対応は自己同型
        for (k, other) in [&self.best, &self.first, &self.last].into_iter().flatten() {
            if self.autos.len() < MAX_AUTOS && *k == key {
                let mut at = vec![0; n];
                for (i, &r) in ranks.iter().enumerate() {
                    at[r] = i;
                }
                let pi: Vec<usize> = other.iter().map(|&r| at[r]).collect();
                if pi.iter().enumerate().any(|(i, &j)| i != j) && !self.autos.contains(&pi) {
                    self.autos.push(pi);
                }
                break;
            }
        }
        if self.best.as_ref().is_none_or(|(k, _)| &key < k) {
            self.best = Some((key.clone(), ranks.clone()));
        }
        if self.first.is_none() {
            self.first = Some((key.clone(), ranks.clone()));
        }
        self.last = Some((key, ranks));
    }

    /// 固定した原子を動かさない自己同型で `m` が `done` のどれかに移るか。
    /// 移るなら `m` で分岐した部分木は調べた部分木の写像で、同じキーしか出ない。
    fn equivalent(&self, m: usize, done: &[usize]) -> bool {
        if done.is_empty() || self.autos.is_empty() {
            return false;
        }
        let fixing: Vec<&Vec<usize>> =
            self.autos.iter().filter(|pi| self.path.iter().all(|&p| pi[p] == p)).collect();
        let mut seen = vec![false; self.atoms.len()];
        seen[m] = true;
        let mut stack = vec![m];
        while let Some(x) = stack.pop() {
            if done.contains(&x) {
                return true;
            }
            // 置換は有限位数なので、順方向だけたどれば軌道の全体に届く
            for pi in &fixing {
                if !seen[pi[x]] {
                    seen[pi[x]] = true;
                    stack.push(pi[x]);
                }
            }
        }
        false
    }
}

/// 精緻化されたランクから正準番号を確定する。同値類が残る場合は
/// 各メンバーで分岐し、キーが最小となる番号付けを採る。
/// `levels` はここまでの段階の接続表、`from` は確定済みの原子数。
fn resolve(s: &mut Search, ranks: &[usize], levels: &mut Vec<Level>, from: usize) {
    let n = s.atoms.len();
    let mut ranks = ranks.to_vec();
    let n_classes = refine(s.atoms, &mut ranks);
    let mut class_size = vec![0usize; n_classes];
    for &r in &ranks {
        class_size[r] += 1;
    }
    let target = (0..n_classes).find(|&c| class_size[c] > 1).unwrap_or(n);
    levels.push(level_of(s.atoms, &ranks, target, from));
    let worse = s
        .best
        .as_ref()
        .is_some_and(|((b, ..), _)| levels[..] > b[..levels.len().min(b.len())]);
    if !worse && n_classes == n {
        let key = (
            levels.clone(),
            h_signature(s.atoms, &ranks),
            group_signature(s.atoms, s.groups, &ranks),
            q_signature(s.atoms, &ranks),
        );
        s.leaf(key, ranks);
    } else if !worse {
        // 双子 (twin_leaf_groups) は入れ替えが自己同型なので、組ごとに最初の
        // 1 個だけで分岐すれば足りる (他の分岐は同じキーの部分木の写像)。
        let mut seen_twin = std::collections::HashSet::new();
        let mut done: Vec<usize> = Vec::new();
        for m in (0..n).filter(|&i| ranks[i] == target) {
            if s.budget == 0 {
                break;
            }
            if s.twins[m].is_some_and(|g| !seen_twin.insert(g)) {
                continue;
            }
            // ほかの対称 (フェニル基の反転など) も、見つかった自己同型で同じように刈る
            if s.equivalent(m, &done) {
                continue;
            }
            s.budget -= 1;
            // m を target クラスの先頭に固定
            let mut branched = ranks.clone();
            for (i, r) in branched.iter_mut().enumerate() {
                if i != m && ranks[i] >= target {
                    *r += 1;
                }
            }
            s.path.push(m);
            resolve(s, &branched, levels, target);
            s.path.pop();
            done.push(m);
        }
    }
    levels.pop();
}

/// 色キー列からランク (0 始まりクラス id) を作る。
fn ranks_from_keys<K: Ord>(keys: &[K]) -> Vec<usize> {
    let mut sorted: Vec<&K> = keys.iter().collect();
    sorted.sort();
    sorted.dedup();
    keys.iter()
        .map(|k| sorted.binary_search(&k).expect("key"))
        .collect()
}

/// 成分の正準番号 (ローカル idx → 0 始まり正準番号)。
///
/// InChI の多段正準化 (`GetBaseCanonRanking`):
/// 1. トポロジーのみ (元素 + 次数、結合次数なし) で精緻化
/// 2. 残る同値類は分岐し、(c 層, h 層, 可動 H 群, q 層) が最小の番号を採用
///
/// **固定 H 数と電荷は精緻化の順序キーには使わない**。これらは「同値類内で
/// どちらが小さい番号か」を per-atom に決めてしまうが、実 InChI は骨格
/// (H なし) の正準化で残った自己同型の中から **h 層・q 層の文字列を最小化
/// する**番号付けを選ぶ。両者は一致しない:
///
/// - per-atom に H 昇順とすると、シアナミド `NC#N` の 2 つの N (骨格上は
///   対称) で H を持たないニトリル N が先になり `h3H2` になってしまう。
///   実 InChI は `h2H2` (NH2 が 2 番)。
/// - 逆に per-atom に「H を持つ方が先」とすると、1-ブチン `C#CCC` で
///   CH2 が 3 番になり `h1H,3H2,2H3`。実 InChI は `h1H,4H2,2H3` —
///   末端の選択 (1↔2) と中間の選択 (3↔4) は骨格の自己同型として**連動**
///   しており、per-atom な基準では表せない。
///
/// 文字列最小化として扱えば両方とも自然に出る。電荷も同様で、層の順序が
/// c → h → q なので、メチルイソシアニド `[C-]#[N+]C` は電荷ではなく先に
/// h 層で決まり `h1H3` (CH3 が 1 番) になる。
fn number_component(atoms: &[NAtom], groups: &[MobileGroup]) -> Vec<usize> {
    let keys: Vec<(&(u8, String), usize)> =
        atoms.iter().map(|a| (&a.elem_key, a.degree)).collect();
    let mut ranks = ranks_from_keys(&keys);
    refine(atoms, &mut ranks);
    if let Some(orbits) = skeleton_orbits(atoms, &ranks) {
        ranks = orbits;
    }
    let s = search(atoms, groups, &ranks);
    s.best.expect("the first path always reaches a leaf").1
}

/// `ranks` から始めて分岐を調べ尽くす。
fn search<'a>(atoms: &'a [NAtom], groups: &'a [MobileGroup], ranks: &[usize]) -> Search<'a> {
    let mut s = Search {
        atoms,
        groups,
        twins: twin_leaf_groups(atoms),
        budget: 5000,
        best: None,
        first: None,
        last: None,
        path: Vec::new(),
        autos: Vec::new(),
    };
    resolve(&mut s, ranks, &mut Vec::new(), 0);
    s
}

/// 骨格だけ (H・電荷・可動 H なし) の番号付けから求めた対称軌道のランク。
///
/// 実 InChI は骨格の番号付けを先に行い、その対称軌道を次の番号付けの出発点にする。
/// ふつうは精緻化の同値類と軌道が一致するが、フタロシアニンの環内の N のように、
/// 隣接ランクでは区別できない原子が軌道では分かれることがある。軌道の順は、骨格の
/// 番号の最小値の順。同値類と軌道が同じか、探索を打ち切ったときは `None`。
fn skeleton_orbits(atoms: &[NAtom], ranks: &[usize]) -> Option<Vec<usize>> {
    let n = atoms.len();
    let n_classes = ranks.iter().max().map_or(0, |m| m + 1);
    if n_classes == n {
        return None;
    }
    let bare: Vec<NAtom> = atoms
        .iter()
        .map(|a| NAtom { elem_key: a.elem_key.clone(), nbrs: a.nbrs.clone(), degree: a.degree, n_h: 0, charge: 0, group: 0 })
        .collect();
    let s = search(&bare, &[], ranks);
    if s.budget == 0 || s.autos.len() >= MAX_AUTOS {
        return None;
    }
    let number = &s.best.as_ref()?.1;
    // 自己同型と双子の入れ替えで移り合う原子を 1 つの軌道にまとめる
    let mut root: Vec<usize> = (0..n).collect();
    fn find(root: &mut [usize], mut x: usize) -> usize {
        while root[x] != x {
            root[x] = root[root[x]];
            x = root[x];
        }
        x
    }
    let mut join = |a: usize, b: usize| {
        let (a, b) = (find(&mut root, a), find(&mut root, b));
        root[a] = b;
    };
    for pi in &s.autos {
        pi.iter().enumerate().for_each(|(i, &j)| join(i, j));
    }
    let mut twin = std::collections::HashMap::new();
    for (i, t) in s.twins.iter().enumerate() {
        if let Some(t) = t {
            join(i, *twin.entry(*t).or_insert(i));
        }
    }
    let mut least = vec![usize::MAX; n];
    for (i, &num) in number.iter().enumerate().take(n) {
        let r = find(&mut root, i);
        least[r] = least[r].min(num);
    }
    let keys: Vec<usize> = (0..n).map(|i| least[find(&mut root, i)]).collect();
    let orbits = ranks_from_keys(&keys);
    (orbits.iter().max().map_or(0, |m| m + 1) > n_classes).then_some(orbits)
}

/// 同じ原子に付いた、互いに区別できない葉 (重原子次数 1) の「双子」の組 id。
///
/// 双子 (CF2 の 2 個の F、CF3 の 3 個の F、イソプロピルの 2 個の CH3 など) の
/// 互換は、比較キーの材料 (元素・次数・H 数・電荷・t-group、辺) を全部保ち、
/// ほかの原子をすべて固定する自己同型なので、[`resolve`] で双子の片方に
/// 分岐した部分木ともう片方の部分木は同じキーの集合を持つ。片方だけ調べれば
/// 足りる。刈らないと双子の組の数だけ探索が指数的に増え、予算を使い切って
/// 本当に h 層を決める分岐 (メタクリル酸の =CH2 と CH3 など) に届かず、
/// 結果が入力の原子順で変わる (長いパーフルオロアルキル基のメタクリル酸
/// エステルで `/h2-12H2,1H3` と正しい `/h1,3-12H2,2H3` が入れ替わっていた)。
///
/// 組が 1 個だけの葉は `None`。
fn twin_leaf_groups(atoms: &[NAtom]) -> Vec<Option<usize>> {
    let n = atoms.len();
    let mut groups: std::collections::BTreeMap<_, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, a) in atoms.iter().enumerate() {
        if a.nbrs.len() != 1 {
            continue;
        }
        let key = (a.nbrs[0], a.elem_key.clone(), a.n_h, a.charge, a.group);
        groups.entry(key).or_default().push(i);
    }
    let mut out = vec![None; n];
    for (gid, members) in groups.values().filter(|m| m.len() > 1).enumerate() {
        for &i in members {
            out[i] = Some(gid);
        }
    }
    out
}

/// 分子全体の正準番号付け。返り値は成分ごとに
/// `canonical番号 (1 始まり) → 元の原子インデックス (0 始まり)` のベクタ。
/// RDKit AuxInfo `/N:` と同じ形式 (成分順は connected_components 準拠)。
pub fn canonical_numbering(g: &MoleculeGraph) -> Vec<Vec<usize>> {
    let n = super::normalize::normalize(g, g);
    number_components(&n.graph, &n.groups)
}

/// [`canonical_numbering`] の本体 (可動 H 群は計算済み)。
pub(crate) fn number_components(g: &MoleculeGraph, groups: &[MobileGroup]) -> Vec<Vec<usize>> {
    // 原子 → 群の番号 + 1 (0 は群に入らない)
    let mut group_of = vec![0; g.atoms.len()];
    for (k, (eps, _, _)) in groups.iter().enumerate() {
        for &e in eps {
            group_of[e] = k + 1;
        }
    }
    connected_components(g)
        .iter()
        .map(|atoms| {
            let natoms = build_natoms(g, atoms, &group_of);
            let numbering = number_component(&natoms, groups); // local idx → 0-based canon
            // canon番号 → 元の原子 idx
            let mut inv = vec![0usize; atoms.len()];
            for (li, &cn) in numbering.iter().enumerate() {
                inv[cn] = atoms[li];
            }
            inv
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    fn mobile_groups(g: &MoleculeGraph) -> Vec<MobileGroup> {
        super::super::normalize::normalize(g, g).groups
    }

    /// canonical_numbering を AuxInfo /N: 形式 (1 始まり元 idx) に変換。
    fn numbering_1based(smiles: &str) -> Vec<Vec<usize>> {
        let g = build_molecule_graph(smiles).unwrap();
        canonical_numbering(&g)
            .iter()
            .map(|comp| comp.iter().map(|&i| i + 1).collect())
            .collect()
    }

    #[test]
    fn many_symmetric_rings_do_not_exhaust_the_search() {
        // 反転できるフェニル基が 12 個: 刈らないと 2^12 通りを超えて予算が切れ、h 層を決める
        // ジベンゾフランの向きの選択が入力の原子順で変わった (期待値は公式 InChI)
        let want = "InChI=1S/C72H54N4O/c1-7-21-57(22-8-1)73(58-23-9-2-10-24-58)63-45-37-53(38-46-63)55-41-49-65(50-42-55)75(61-29-15-5-16-30-61)69-35-19-33-67-68-34-20-36-70(72(68)77-71(67)69)76(62-31-17-6-18-32-62)66-51-43-56(44-52-66)54-39-47-64(48-40-54)74(59-25-11-3-12-26-59)60-27-13-4-14-28-60/h1-43,45-52,56H,44H2";
        for s in [
            "C1C=C(C=CC1C2=CC=C(C=C2)N(C3=CC=CC=C3)C4=CC=CC=C4)N(C5=CC=CC=C5)C6=CC=CC7=C6OC8=C7C=CC=C8N(C9=CC=CC=C9)C1=CC=C(C=C1)C1=CC=C(C=C1)N(C1=CC=CC=C1)C1=CC=CC=C1",
            "C1(=CC=CC=C1)N(C1=CC=C(C=C1)C1C=CC(=CC1)N(C=1C=2OC=3C(=CC=CC3C2C=CC1)N(C1=CC=CC=C1)C1=CC=C(C=C1)C1=CC=C(C=C1)N(C1=CC=CC=C1)C1=CC=CC=C1)C1=CC=CC=C1)C1=CC=CC=C1",
        ] {
            assert_eq!(crate::inchi::inchi_of(s).unwrap(), want);
        }
    }

    #[test]
    fn aromatic_phosphole_has_no_extra_hydrogen() {
        assert_eq!(crate::inchi::inchi_of("c1ccp(C)c1").unwrap(), "InChI=1S/C5H7P/c1-6-4-2-3-5-6/h2-5H,1H3");
        assert_eq!(crate::inchi::inchi_of("c1ccpcc1").unwrap(), "InChI=1S/C5H5P/c1-2-4-6-5-3-1/h1-5H");
    }

    #[test]
    fn linear_and_simple() {
        // RDKit AuxInfo /N: と一致すべき既知ケース
        assert_eq!(numbering_1based("CCO"), vec![vec![1, 2, 3]]);
        assert_eq!(numbering_1based("CCN"), vec![vec![1, 2, 3]]);
        assert_eq!(numbering_1based("CCCC"), vec![vec![1, 4, 2, 3]]);
        // 単純グラフ (結合次数無視): C#CCC#N は恒等番号
        assert_eq!(numbering_1based("C#CCC#N"), vec![vec![1, 2, 3, 4, 5]]);
        // H はトポロジー後の第 2 段 (昇順): プロペンは CH2 が先
        assert_eq!(numbering_1based("CC=C"), vec![vec![3, 1, 2]]);
        assert_eq!(numbering_1based("CCC=C"), vec![vec![4, 1, 3, 2]]);
        assert_eq!(
            numbering_1based("C(/C=C/C)CC"),
            vec![vec![4, 6, 3, 5, 2, 1]]
        );
    }

    /// 末端がないときの `/c` は、次数が最小の原子 (ここでは 5 番の S) から書き始める
    #[test]
    fn cage_string_starts_at_the_least_connected_atom() {
        assert_eq!(
            crate::inchi::inchi_of("S1C2SC3SC1SC(S2)S3").unwrap(),
            "InChI=1S/C4H4S6/c5-1-6-3-8-2(5)9-4(7-1)10-3/h1-4H"
        );
    }

    /// フタロシアニンの骨格: 環内の 2 種類の N は隣接ランクでは区別できず、対称軌道で分かれる
    #[test]
    fn orbits_of_the_skeleton_come_first() {
        let want = "InChI=1S/C32H56N8/c1-2-10-18-17(9-1)25-33-26(18)38-28-21-13-5-6-14-22(21)30(35-28)40-32-24-16-8-7-15-23(24)31(36-32)39-29-20-12-4-3-11-19(20)27(34-29)37-25/h17-40H,1-16H2";
        for smiles in [
            "C1CCC2C(C1)C3NC4C5CCCCC5C(N4)NC6C7CCCCC7C(N6)NC8C9CCCCC9C(N8)NC2N3",
            "N1C2C3CCCCC3C1NC1C3CCCCC3C(N1)NC1C3CCCCC3C(N1)NC1C3CCCCC3C(N1)N2",
        ] {
            assert_eq!(crate::inchi::inchi_of(smiles).unwrap(), want, "{smiles}");
        }
    }

    #[test]
    fn twin_leaves_do_not_exhaust_the_search() {
        // 21 個の F (10 組の CF2 + CF3) の入れ替えで分岐予算を使い切ると、
        // =CH2 と CH3 のどちらを 1 番にするかが入力順で変わっていた。
        let tail = "C(C(C(C(C(C(C(C(C(C(F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F)(F)F";
        for smi in [
            format!("CC(=C)C(=O)OCCCCCCCCCC{tail}"),
            format!("C(C(=C)C)(=O)OCCCCCCCCCC{tail}"),
        ] {
            let inchi = crate::inchi::inchi_of(&smi).unwrap();
            assert!(inchi.ends_with("/h1,3-12H2,2H3"), "{smi}: {inchi}");
        }
    }

    #[test]
    fn mobile_h_symmetrization() {
        // カルボキシル O は可動 H 群で等価化 (マロン酸で OH/=O が交互になる)
        assert_eq!(numbering_1based("CC(=O)O"), vec![vec![1, 2, 3, 4]]);
        assert_eq!(numbering_1based("OCC(=O)O"), vec![vec![2, 3, 1, 4, 5]]);
        assert_eq!(
            numbering_1based("OC(=O)CC(=O)O"),
            vec![vec![4, 2, 5, 1, 3, 6, 7]]
        );
        // スルホン酸: 3 つの O が同一群
        assert_eq!(numbering_1based("CS(=O)(=O)O"), vec![vec![1, 3, 4, 5, 2]]);
    }

    #[test]
    fn mobile_h_aromatic_ring() {
        // 芳香族環 (Kekule 結合次数が bond_orders では 1.5 に潰れる) でも
        // 可動 H 中心を検出できること (I12: kekule_bond_orders を使うよう修正)。
        // 2-methyl-4,5,6,7-tetrahydro-1H-benzimidazole: 環内の N=C-N(H) が
        // 芳香族認識されても中心 C の 2 ヘテロ端点として群になるべき。
        let g = build_molecule_graph("CC1=NC2=C(N1)CCCC2").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].1, 1); // 可動 H 数 = 1
        assert_eq!(groups[0].0.len(), 2); // 端点 = 環内 N 2 個
        for &e in &groups[0].0 {
            assert_eq!(g.atoms[e].symbol, "N");
        }
    }

    #[test]
    fn mobile_h_bridges_through_aromatic_ring() {
        // I13: 単一中心の星型検出では届かない、芳香環越しの多中心互変異性。
        // ピリジン置換アミド: アミド N-H が環を挟んで対側のピリジン N まで
        // 到達し、カルボニル O・アミド N・環 N の 3 端点 1 群になるべき。
        let g = build_molecule_graph("CC(=O)Nc1ccncc1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].1, 1);
        assert_eq!(groups[0].0.len(), 3);

        // 2-アミノピリミジン: 環外アミノ N (孤立供与体) から環の両側の N まで
        // 橋渡しして 3 端点 1 群になるべき。
        let g = build_molecule_graph("CNc1ncccn1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);

        // トリアゾール環 (中心原子自体が N): 3 つの環内 N が 1 群になるべき。
        let g = build_molecule_graph("C1CCc2[nH]nnc2C1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_does_not_over_bridge() {
        // 二級スルホンアミド N は非可動 (孤立鎖越しに他の中心と誤結合しない)。
        let g = build_molecule_graph("CNS(=O)(=O)C").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // カルバミン酸: O,O 対のみが可動群になり、置換 N は含まれない。
        let g = build_molecule_graph("CNC(=O)O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
        for &e in &groups[0].0 {
            assert_eq!(g.atoms[e].symbol, "O");
        }

        // 非芳香族環 (ジヒドロピリジン部分) の N-H は、隣接する芳香族ピリジン
        // 環に単結合しているだけでは可動化しない。
        let g = build_molecule_graph("C1=Cc2ccncc2CN1").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // 縮環 (アザインドール型、ピロール N-H) はピリジン型 N まで
        // 到達しない (縮環の共有原子は両環のヘテロ原子と直接隣接しない)。
        let g = build_molecule_graph("Cc1c[nH]c2cccnc12").unwrap();
        assert!(mobile_groups(&g).is_empty());
    }

    #[test]
    fn mobile_h_fused_ring_isomers_discriminate_correctly() {
        // I14: 縮合ヘテロ二環の可否は「縮環の共有原子が両環のヘテロ原子と
        // 直接隣接するか」で決まる (IUPAC 公式 InChI ソース
        // ichitaut.c/ichi_bns.c を参照して確認、実機 inchi-1 でも検証済み)。
        // トポロジー的にほぼ同一なピラゾロピリジンの位置異性体で、正しく
        // 異なる判定になることを確認する。

        // 縮環の共有原子がピラゾールの非 NH 側 N とピリジン N の両方に
        // 直接隣接 → 縮環をまたいで 3 端点 1 群になる。
        let g = build_molecule_graph("Cc1[nH]nc2ncccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);

        // ピリジン N が「もう一方」の縮環共有原子に隣接 (ピラゾールの N とは
        // 直接隣接しない) → 縮環をまたがず、ピラゾール環内の 2 端点のみ。
        let g = build_molecule_graph("Cc1[nH]nc2cccnc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
    }

    #[test]
    fn mobile_h_ring_center_atom_joins_via_virtual_pairing() {
        // 縮環の共有原子の実際の Kekule 二重結合が「別の」環に割り当たって
        // いる場合、その環では単純な交互パスが途切れてしまうため、環内
        // 限定の仮想マッチ (縮環共有原子どうしのペア付け) で環の中心寄りの
        // ヘテロ原子も正しく群に含める。SMILES の書き方 (H がどちらの N に
        // つくか) を入れ替えても対称的に正しく判定されることを確認する。
        let g = build_molecule_graph("Cc1n[nH]c2ncccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_overlapping_seeds_merge_via_shared_endpoint() {
        // 2 つの異なる中心がヘテロ端点を共有する場合、両方が独立した種を
        // 形成し union-find でまとめて 1 つの群に統合されるべき (どちらか
        // 一方だけを "used" として弾くと、共有原子の反対側の端点が
        // 群から完全に脱落する)。
        let g = build_molecule_graph("Cc1nc2cccnc2[nH]1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_ignores_triple_bonds_and_cumulated_centers() {
        // 三重結合 (ニトリル) は「二重結合を 1 本手放せる」受容体ではない。
        let g = build_molecule_graph("NC#N").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // 累積二重結合 (N=C=N) の中心は、両端点が中心から見て共に二重結合
        // で単結合の "自由な" 端点を持たないため、単純な星型パターンとして
        // 有効ではない。
        let g = build_molecule_graph("N=C=N").unwrap();
        assert!(mobile_groups(&g).is_empty());
        let g = build_molecule_graph("N=C=O").unwrap();
        assert!(mobile_groups(&g).is_empty());
    }

    #[test]
    fn mobile_h_unrelated_functional_groups_stay_separate() {
        // 芳香環でつながっているだけの無関係な 2 つの官能基 (カルボン酸と
        // アセトアミド) は、環外側 (環に対して非芳香族) がヘテロ原子で
        // なければ環をまたいで橋渡ししない — カルボン酸の C はヘテロでは
        // ないので、環がそこへ抜け出す辺を作らない。2 つの別々の群になる
        // べき。
        let g = build_molecule_graph("OC(=O)c1ccc(NC(C)=O)cc1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 2);
        for grp in &groups {
            assert_eq!(grp.0.len(), 2);
        }
    }

    #[test]
    fn mobile_h_zwitterion_charge_not_counted_as_mobile_proton() {
        // I17: ニトロ基 (N+(=O)O-) の O- は電荷分離で固定された負電荷であり、
        // 実 InChI では可動プロトンとして扱われない。純粋なニトロ (可動 H
        // なし) は群にならない。
        let g = build_molecule_graph("CC[N+](=O)[O-]").unwrap();
        assert!(mobile_groups(&g).is_empty());
        assert_eq!(
            crate::inchi::to_inchi(&g).unwrap(),
            "InChI=1S/C2H5NO2/c1-2-3(4)5/h2H2,1H3"
        );

        // 硝酸の zwitterion 形 (O=N+(O-)OH): 3 つの O は 1 群だが可動 H は
        // O-H 由来の 1 のみ (O- は数えない) → (H,2,3,4)。
        let g = build_molecule_graph("O=[N+]([O-])O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
        assert_eq!(groups[0].1, 1);
    }

    #[test]
    fn mobile_h_does_not_bridge_across_biaryl_bond() {
        // I17: 別々の芳香環を単結合 (ビアリール連結) でつなぐ分子で、一方の
        // 環の環外アミノ基が、対側の環のピリジン N まで誤って橋渡ししない
        // こと。ビアリール結合はどの Kekule 構造でも単結合のままで二重結合の
        // 付け替えに参加できないため、互変異性経路にならない。アミノ基は
        // 固定 (NH2)、群なしが正しい。
        let g = build_molecule_graph("Nc1ccc(-c2ccncc2)cc1").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // 対照: アミノ基が同一のピリジン環に直接ついている場合は従来どおり
        // 橋渡しする (ビアリール除外は縮環・同一環の橋渡しに影響しない)。
        let g = build_molecule_graph("CNc1ccncc1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
    }

    #[test]
    fn components_split() {
        let g = build_molecule_graph("CCO.O").unwrap();
        let comps = connected_components(&g);
        assert_eq!(comps.len(), 2);
        // 重原子のみ (H は含まない)
        for c in &comps {
            for &a in c {
                assert_ne!(g.atoms[a].symbol, "H");
            }
        }
        assert_eq!(comps[0].len(), 3); // C C O
        assert_eq!(comps[1].len(), 1); // O
    }

    #[test]
    fn heavy_atoms_excludes_h() {
        let g = build_molecule_graph("C").unwrap();
        assert_eq!(heavy_atoms(&g).len(), 1);
    }

    #[test]
    fn mobile_h_phosphoric_triamide() {
        // I19 §3.1: リン酸トリアミド (P(=O)(NH2)3) は P=O と 3 つの NH2 が
        // 1 群になり、可動 H = 6 (各 NH2 の 2H)。硫黄と異なり P は P=O が
        // 1 個でも一級アミドが可動になる (スルホンアミドは S=O が 2 個
        // 必要、スルフィンアミドは非可動のまま — 既存の
        // `mobile_h_does_not_over_bridge` の二級スルホンアミドケースは
        // 変わらないはず)。
        let g = build_molecule_graph("NP(=O)(N)N").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 4); // O + 3 N
        assert_eq!(groups[0].1, 6);

        // 炭素置換の膦酸アミド (ホスフィン酸アミド、非可動な炭素置換のみ)
        // は群を作らない。
        let g = build_molecule_graph("CP(=O)(C)C").unwrap();
        assert!(mobile_groups(&g).is_empty());
    }

    #[test]
    fn mobile_h_primary_amine_joins_os_acid_group() {
        // I19 §3.2: O/S だけの酸系対に対する N 除外規則
        // (カルバミン酸 `CNC(=O)O` のような**置換された**二級 N を除外する)
        // は、末端の一級 NH2 (中心以外に重原子隣接を持たない) までは除外
        // しない。ジチオカルバミン酸・スルファミン酸は NH2 も酸対と一緒に
        // 可動になるべき (実 InChI で確認)。
        let g = build_molecule_graph("NC(=S)S").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3); // N + S + S
        assert_eq!(groups[0].1, 3); // NH2 (2) + SH (1)

        let g = build_molecule_graph("NS(=O)(=O)O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 4); // N + O + O + O
        assert_eq!(groups[0].1, 3); // NH2 (2) + OH (1)

        // 対照: カルバミン酸の N は甲基置換 (二級) なので引き続き除外。
        let g = build_molecule_graph("CNC(=O)O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
        for &e in &groups[0].0 {
            assert_eq!(g.atoms[e].symbol, "O");
        }

        // 対照: 無置換のカルバミン酸 (NH2 は一級) も、中心が炭素で酸対が
        // 純粋に酸素だけ (アミド性) なので N は除外されたまま。
        // ジチオカルバミン酸 (酸対に S) やスルファミン酸 (中心が S) との
        // 違いはここ。
        let g = build_molecule_graph("NC(=O)O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
        for &e in &groups[0].0 {
            assert_eq!(g.atoms[e].symbol, "O");
        }
    }

    #[test]
    fn mobile_h_independent_ring_systems_stay_separate() {
        // I19 §3.3: 縮環の共有原子 (分身を持つ) を、環ごとに独立した別々の
        // 探索が「たまたま両方とも通過する」ことがある。その原子自身は
        // ヘテロ原子でない単なる経由点でも、原子 ID ベースで union すると
        // 無関係な 2 つの互変異性系が誤って 1 群に併合されてしまっていた
        // (縮環ピラゾロピリジノール: 環外フェノール性 OH ↔ 環内ピリジン N
        // の系と、ピラゾール環内 N-N-H の系は本来無関係)。到達原子がヘテロ
        // のときだけ union するよう修正し、正しく 2 群に分離することを
        // 確認する (実 InChI で検証済み)。
        let g = build_molecule_graph("Oc1cc2[nH]ncc2cn1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 2);
        let mut sizes: Vec<usize> = groups.iter().map(|(m, _, _)| m.len()).collect();
        sizes.sort_unstable();
        assert_eq!(sizes, vec![2, 2]);

        // 対照: 正当な縮環越しブリッジ (共有原子が両環のヘテロ端点に直接
        // 隣接する場合) は引き続き 1 群に統合される (I16 で検証済みの規則、
        // 退行していないこと)。
        let g = build_molecule_graph("Cc1[nH]nc2ncccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_acridone_vinylogous_amide() {
        // I18: アクリドン (中央 6 員環に C=O と N-H が 1,4)。中央環の全炭素の
        // 実二重結合は外側のベンゾ環や環外 =O に割り当たるため孤児が 4 個
        // 以上になる。環に沿った孤児の貪欲ペアリングで中央環を交互閉路と
        // して探索でき、N-H から C=O の O まで届いて 1 群 (N, O) になる。
        let g = build_molecule_graph("O=c1c2ccccc2[nH]c2ccccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
    }

    #[test]
    fn mobile_h_isatin_reaches_both_carbonyls() {
        // I18: イサチン (非芳香族 5 員環に 2 つの C=O と N-H)。芳香族を経由
        // する経路で環内カルボニル炭素 (ヘテロへの二重結合を持つ受容体 C)
        // まで辺を延ばし、両方の O とアミド N が 1 群 (3 端点) になる。
        let g = build_molecule_graph("O=C1Nc2ccccc2C1=O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    /// I22/I24: 検出済みの群を「本当にそこで H が可動か」で厳密検証し、
    /// 動けないメンバーを落とす ([`hub_allowed_endpoints`])。縮環をまたぐ
    /// 長い再 Kekule 化の連鎖が実際には破綻するケースを、局所パターン
    /// だけの seed_groups では弾けなかった。
    #[test]
    fn mobile_h_exact_filter_drops_unreachable_endpoints() {
        // 6-5 縮環アザインドール型 + 環外 OH。局所的には OH-C=N の 1,3 パターンに
        // 見えるが、必要な再 Kekule 化の連鎖が N-H の価数で破綻するため、実 InChI は
        // 可動 H 群を作らない (OH も N-H も固定)。
        let g = build_molecule_graph("[H]Oc1c[nH]c2ccnc-2n1").unwrap();
        assert!(mobile_groups(&g).is_empty());
        let g = build_molecule_graph("[H]Sc1ncc2ccc[nH]c1-2").unwrap();
        assert!(mobile_groups(&g).is_empty());
    }

    /// I24: 2 個の可動 H が**別々の群で同時に**動くことで初めて成立する
    /// 互変異性 (ポリアザ縮環)。単一の交互パス判定 (I22) では、対称差が
    /// 2 本の独立したパスに分かれるため永久に繋がらない。t-group ハブを
    /// 置くと 2 本がハブ経由で 1 本の交互閉路になり正しく判定できる。
    #[test]
    fn mobile_h_two_groups_shift_simultaneously() {
        // `[H]Oc1cc2c[nH]nc2nn1`: 環外 OH と環内 N が 1 群 (H,7,10)、
        // ピラゾール側の 3 つの N がもう 1 群 (H,6,8,9) になる。I22 までは
        // 前者が作れず OH が固定されていた。
        let g = build_molecule_graph("[H]Oc1cc2c[nH]nc2nn1").unwrap();
        let mut groups = mobile_groups(&g);
        groups.sort();
        assert_eq!(groups, vec![(vec![0, 9], 1, 0), (vec![5, 6, 8], 1, 0)]);

        // 対照 (同じ 6-5 縮環でも縮環結合が単結合で書かれる型): こちらは
        // 環外 OH が固定されたままでなければならない。局所パターンは同一で、
        // 大域的な Kekule 充足可能性でも区別できない (I24 の棄却案 1)。
        let g = build_molecule_graph("[H]Oc1nc[nH]c2ccnc1-2").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert!(!groups[0].0.contains(&0), "環外 O(0) は群に入らない");
    }

    /// I24: 端点の可動性は「H 数が今と違う値も取れること」で判定する。
    /// 「H を手放せるか」だけを見るとアミジンの =NH を落としてしまう —
    /// 相方の NH2 が容量一杯なので必ず H を 1 個持つが、「H を 2 個持つ」側
    /// (`CC(N)=N`) へは動けるので可動である。
    #[test]
    fn mobile_h_amidine_endpoint_that_can_only_gain() {
        let g = build_molecule_graph("CC(=N)N").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
        assert_eq!(groups[0].1, 3, "可動 H は 3 個");
    }

    /// 厳密検証は、二重結合を 2 本持つスルホニル S を容量 2 の頂点複製で
    /// 扱う。単純マッチング (1 原子 1 マッチ) だと S=O を 1 本しか表現できず、
    /// スルホン酸の 3 つの O が 1 群にならなくなる回帰があった。
    #[test]
    fn mobile_h_sulfonyl_capacity_two_keeps_all_oxygens() {
        let g = build_molecule_graph("CS(=O)(=O)O").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3, "3 つの O が 1 群");
        let g = build_molecule_graph("C=CS(=O)(=O)N").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3, "2 つの O と N が 1 群");
    }

    #[test]
    fn mobile_h_bridgehead_ring_blocks_bridge_search_only() {
        // I19 §3.4: 縮環の橋頭ヘテロ原子 (二重結合を一切持たない、次数 3
        // 以上、例: インドリジン型の 3 配位 N) を含む環は、複数原子をまたぐ
        // ブリッジ探索 (辺・孤立供与体起点) の対象から除外される
        // (poisoned_ring_atoms)。実 InChI で確認: このケースは環外フェノール
        // 性 OH がどこにも橋渡ちせず完全に固定される。
        let g = build_molecule_graph("Oc1ccnc2cccn12").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // 対照 1: 橋頭原子を含む環に属していても、単一中心の局所パターン
        // (実在する二重結合を使う直接の O-C=N 型) はブリッジ探索を必要と
        // しないため、橋頭原子の有無に関わらず常に有効であるべき — ここでは
        // O が結合する炭素が環内窒素と実際に二重結合しており (橋頭原子とは
        // 別の窒素)、局所的に 2 端点の群が正しく成立する。
        let g = build_molecule_graph("Oc1cc2ccccn2n1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);

        // 対照 2: 橋頭原子ではない通常の次数 2 環ヘテロ原子 (フラン型の O、
        // H を持たず二重結合もないので価数スラック 0 になるが橋頭ではない)
        // を含む環は毒されない — ベンゾオキサゾロンの N-H/C=O 互変異性が
        // 正しく機能する。
        let g = build_molecule_graph("O=c1[nH]c2ccccc2o1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);

        // 対照 3: 縮環した飽和 (非芳香族) 側に価数スラック 0 の sp3 炭素
        // (単なる CH2、橋頭とは無関係) があっても毒されない — トリアゾール
        // 環の 3 つの N が正しく 1 群になる (I9 の既存テストと同じ分子)。
        let g = build_molecule_graph("C1CCc2[nH]nnc2C1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_bridgehead_atom_cannot_be_seed_center() {
        // I19 §3.4 追加修正: 橋頭ヘテロ原子自身 (価数スラック 0、全ての
        // 結合が恒久的に単結合) が `seed_groups` の中心として使われ、その
        // 両隣の独立した (橋頭原子とは無関係な実在二重結合を持つ) ヘテロ
        // 原子 2 つを集約判定で「受容体端点」とみなし、誤った星型を形成
        // する抜け穴があった。橋頭原子はどの結合も二重結合にできない
        // (全て恒久的に単結合) ため、中心にはなり得ない。
        //
        // `Oc1cc2cccnn2n1` (トリアゾロピリジン型): 環外フェノール性 OH は
        // 隣接する N と局所的に正しく 2 端点の群を成すべきだが、橋頭 N が
        // 中心となって両隣の N を誤って拾い、無関係な 3 端点の群に併合
        // されていた。
        let g = build_molecule_graph("Oc1cc2cccnn2n1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);

        // 対照: 橋頭原子を持たない通常の縮環系 (I16 で検証済みの規則、
        // 共有原子が両環のヘテロ端点に直接隣接) は退行しない。
        let g = build_molecule_graph("Cc1[nH]nc2ncccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 3);
    }

    #[test]
    fn mobile_h_aggregate_acceptor_disabled_in_bridgehead_ring() {
        // `Oc1cn2cccc2cn1`: 環外フェノール性 OH が結合する炭素の実際の
        // 二重結合は別の隣接炭素にあり、環内のもう一方の隣接 N は独立した
        // 実在二重結合を持つため `is_acceptor_agg` の集約判定では「受容体」に
        // 見える。しかし橋頭 N を含む環では Kekule 構造が固定されており、
        // その二重結合を当該結合位置まで移動させる再 Kekule 化が成立しない
        // ため、群は一切形成されないのが正しい。
        //
        // I19 §3.4 ではこれを「橋頭を含む環のメンバーなら集約判定を無効化」
        // という局所的な近似で実現していたが、I22/I24 の厳密な検証
        // (hub_allowed_endpoints) が同じ結論をより正確に出せるため近似は
        // 撤去した。このテストは撤去後も結論が変わらないことを固定する。
        let g = build_molecule_graph("Oc1cn2cccc2cn1").unwrap();
        assert!(mobile_groups(&g).is_empty());

        // 対照: 橋頭原子を持たない通常の柔軟な芳香環では、集約判定が
        // 引き続き機能する (アミノピリジンの橋渡し、退行しないこと)。
        let g = build_molecule_graph("CNc1ccncc1").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
    }

    #[test]
    fn mobile_h_fused_ring_bridges_when_fusion_atom_touches_both_heteroatoms() {
        // I16: 実機 inchi-1 で検証済みの規則 — 縮環越しの互変異性ブリッジは、
        // 縮環の共有原子 (どちらか一方) が両方の環でそれぞれヘテロ端点に
        // 直接隣接しているときに限って成立する。この分子は共有原子が
        // ピロール型 N-H (環1) とピリジン型 N (環2) の両方に直接隣接する
        // ため、アザインドール型 (mobile_h_does_not_over_bridge 参照、共有
        // 原子が両側のヘテロ原子に同時には隣接しない) とは異なりブリッジが
        // 成立するべき。この規則は seed_groups の「中心原子 1 個 + 直接
        // ヘテロ端点」検出でそのまま自然に捉えられる (環をまたぐ専用の
        // 探索は不要)。
        let g = build_molecule_graph("Cc1c[nH]c2ncccc12").unwrap();
        let groups = mobile_groups(&g);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0.len(), 2);
        for &e in &groups[0].0 {
            assert_eq!(g.atoms[e].symbol, "N");
        }
    }
}
