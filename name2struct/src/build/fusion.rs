//! 縮合環の組み立てと番号付け (IUPAC FR-5)。
//!
//! 1. 成分 (基本成分 + 付加成分) を縮合記述子に従って結合を共有させてつなぐ。
//! 2. 環を六角格子に並べ、12 通りの向きのうち FR-5.3 の配向規則
//!    (横一列の環の数 → 右上象限の環の数 → 左下象限の環の数 → 横列より上の環の数)
//!    で最良の向きを選ぶ。
//! 3. 右上の環の最も反時計回り側の非縮合原子から時計回りに周囲を番号付けする
//!    (縮合炭素は直前の番号 + a, b, ...、縮合ヘテロ原子は通常の番号)。
//! 4. 候補が複数あれば、ヘテロ原子 → 縮合炭素 → 縮合ヘテロ原子 の順に低いロカントを選ぶ。

use std::collections::{HashMap, HashSet, VecDeque};

use super::frag::Frag;
use super::BuildError;

type P = (f64, f64);

/// 断片の小さい環 (原子の巡回順)。縮合多環 (ortho / ortho-peri) を想定する。
pub fn rings_of(f: &Frag) -> Vec<Vec<usize>> {
    let n = f.atoms.len();
    let mut adj = vec![vec![]; n];
    for b in &f.bonds {
        adj[b.a].push(b.b);
        adj[b.b].push(b.a);
    }
    let mut seen: HashSet<Vec<usize>> = HashSet::new();
    let mut cands: Vec<Vec<usize>> = Vec::new();
    for b in &f.bonds {
        // b を除いた最短路 a → b
        let (s, t) = (b.a, b.b);
        let mut prev = vec![usize::MAX; n];
        let mut q = VecDeque::from([s]);
        prev[s] = s;
        while let Some(x) = q.pop_front() {
            if x == t {
                break;
            }
            for &y in &adj[x] {
                if prev[y] == usize::MAX && !(x == s && y == t) {
                    prev[y] = x;
                    q.push_back(y);
                }
            }
        }
        if prev[t] == usize::MAX {
            continue;
        }
        let mut cyc = vec![t];
        let mut x = t;
        while x != s {
            x = prev[x];
            cyc.push(x);
        }
        let mut key = cyc.clone();
        key.sort();
        if seen.insert(key) {
            cands.push(cyc);
        }
    }
    cands.sort_by_key(|c| c.len());
    // 独立な環の数 (bonds - atoms + 連結成分数) だけ、小さい順に線形独立なものを取る
    let n_comp = components(n, &adj);
    let need = f.bonds.len() + n_comp - n;
    let bond_id: HashMap<(usize, usize), usize> =
        f.bonds.iter().enumerate().map(|(i, b)| ((b.a.min(b.b), b.a.max(b.b)), i)).collect();
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let words = f.bonds.len().div_ceil(64);
    let mut out = Vec::new();
    for c in cands {
        if out.len() == need {
            break;
        }
        let mut v = vec![0u64; words];
        for k in 0..c.len() {
            let (a, b) = (c[k], c[(k + 1) % c.len()]);
            let id = bond_id[&(a.min(b), a.max(b))];
            v[id / 64] ^= 1 << (id % 64);
        }
        // ガウス消去で独立性を判定
        let mut r = v.clone();
        for bv in &basis {
            let piv = lead(bv);
            if r[piv / 64] >> (piv % 64) & 1 == 1 {
                for (x, y) in r.iter_mut().zip(bv) {
                    *x ^= y;
                }
            }
        }
        if r.iter().any(|&x| x != 0) {
            basis.push(r);
            basis.sort_by_key(|b| std::cmp::Reverse(lead(b)));
            out.push(c);
        }
    }
    out
}

fn lead(v: &[u64]) -> usize {
    for (i, &w) in v.iter().enumerate().rev() {
        if w != 0 {
            return i * 64 + 63 - w.leading_zeros() as usize;
        }
    }
    0
}

fn components(n: usize, adj: &[Vec<usize>]) -> usize {
    let mut seen = vec![false; n];
    let mut c = 0;
    for s in 0..n {
        if seen[s] {
            continue;
        }
        c += 1;
        let mut st = vec![s];
        seen[s] = true;
        while let Some(x) = st.pop() {
            for &y in &adj[x] {
                if !seen[y] {
                    seen[y] = true;
                    st.push(y);
                }
            }
        }
    }
    c
}

/// 付加成分 `att` を基本 `base` の原子列 `base_atoms` に、`att_atoms` を重ねてつなぐ。
/// 戻り値: att の原子 → 合成後の原子。
pub fn fuse_into(base: &mut Frag, att: &Frag, base_atoms: &[usize], att_atoms: &[usize]) -> Result<Vec<usize>, BuildError> {
    if base_atoms.len() != att_atoms.len() || base_atoms.len() < 2 {
        return Err(BuildError::Semantic("fusion locant count mismatch".into()));
    }
    let mut map = vec![usize::MAX; att.atoms.len()];
    for (&b, &a) in base_atoms.iter().zip(att_atoms) {
        if base.atoms[b].elem != att.atoms[a].elem {
            return Err(BuildError::Semantic(format!(
                "fusion atoms differ ({} vs {})",
                base.atoms[b].elem, att.atoms[a].elem
            )));
        }
        map[a] = b;
    }
    for (i, a) in att.atoms.iter().enumerate() {
        if map[i] == usize::MAX {
            let mut a = a.clone();
            a.label.clear();
            map[i] = base.add_atom(a);
        }
    }
    for b in &att.bonds {
        let (x, y) = (map[b.a], map[b.b]);
        if base.bond_index(x, y).is_none() {
            base.bonds.push(super::frag::BBond { a: x, b: y, ..*b });
        }
    }
    Ok(map)
}

/// 周囲の結合を a, b, c, ... の順に (1 → 2 から周囲をたどる)。
pub fn peripheral_bonds(f: &Frag) -> Vec<(usize, usize)> {
    let rings = rings_of(f);
    let in_rings = |a: usize, b: usize| {
        rings
            .iter()
            .filter(|r| (0..r.len()).any(|m| {
                let (x, y) = (r[m], r[(m + 1) % r.len()]);
                (x == a && y == b) || (x == b && y == a)
            }))
            .count()
    };
    let (Some(start), Some(second)) = (f.find_label("1"), f.find_label("2")) else { return vec![] };
    if f.bond_index(start, second).is_none() {
        return vec![];
    }
    let mut out = vec![(start, second)];
    let (mut prev, mut cur) = (start, second);
    while cur != start && out.len() <= f.atoms.len() {
        let Some(next) = f.neighbors(cur).into_iter().find(|&y| y != prev && in_rings(cur, y) == 1) else { break };
        out.push((cur, next));
        prev = cur;
        cur = next;
    }
    out
}

// ----------------------------------------------------------------------
// 番号付け
// ----------------------------------------------------------------------

fn vertex(c: P, k: i32) -> P {
    // pointy-top: 頂点 0 が真上、時計回り
    let ang = (90.0 - 60.0 * k as f64).to_radians();
    (c.0 + ang.cos(), c.1 + ang.sin())
}

fn near(a: P, b: P) -> bool {
    (a.0 - b.0).abs() < 0.2 && (a.1 - b.1).abs() < 0.2
}

/// 多角形の経路 `path` (頂点列) の上に、両端の間の原子 `n_int` 個を並べる。
/// 各結合の長さは半辺単位 1..=4 で、縮合結合 (`fused`) はちょうど 1 辺にする。
/// 置き方の候補を全部 (よいものから) 返す。
fn place_chain(path: &[P], n_int: usize, fused: &[bool]) -> Vec<Vec<P>> {
    let total = 2 * (path.len() - 1);
    let nb = n_int + 1;
    let mut found: Vec<(i32, Vec<usize>)> = Vec::new();
    let mut parts = vec![0usize; nb];
    // 3 員環 (結合 2 本で六角形の残り 5 辺を覆う) だけは 1 本 5 半辺まで: 頂点は向かいの辺の中点
    let max_part = if nb == 2 { 5 } else { 4 };
    fn rec(i: usize, left: usize, max_part: usize, parts: &mut Vec<usize>, fused: &[bool], found: &mut Vec<(i32, Vec<usize>)>) {
        let nb = parts.len();
        if i == nb - 1 {
            if !(1..=max_part).contains(&left) {
                return;
            }
            parts[i] = left;
            if parts.iter().zip(fused).any(|(&p, &fz)| fz && p != 2) {
                return;
            }
            let score: i32 = parts.iter().map(|&p| if p % 2 == 1 { 3 } else { (p as i32 - 2).abs() / 2 }).sum();
            found.push((score, parts.clone()));
            return;
        }
        for p in 1..=max_part {
            if p >= left {
                break;
            }
            parts[i] = p;
            rec(i + 1, left - p, max_part, parts, fused, found);
        }
    }
    rec(0, total, max_part, &mut parts, fused, &mut found);
    found.sort_by_key(|f| f.0);
    if let Some(best) = found.first().map(|f| f.0) {
        found.retain(|f| f.0 == best);
    }
    let at = |h: usize| -> P {
        let i = h / 2;
        if h.is_multiple_of(2) {
            path[i]
        } else {
            ((path[i].0 + path[i + 1].0) / 2.0, (path[i].1 + path[i + 1].1) / 2.0)
        }
    };
    found
        .into_iter()
        .map(|(_, parts)| {
            let mut out = Vec::new();
            let mut h = 0;
            for &p in parts.iter().take(n_int) {
                h += p;
                out.push(at(h));
            }
            out
        })
        .collect()
}

type Layout = (Vec<P>, Vec<P>);

/// 配向の評価 (横列の環数, 右上, -左下, 上) と、その配向での座標。
type Cand = ((usize, i64, i64, usize), Vec<P>, Vec<P>);

const MAX_LAYOUTS: usize = 64;

/// 環を六角格子に並べ、原子座標と環の中心の候補を返す (6 員環でない環の
/// 歪ませ方ごとに 1 つ)。
fn embed(f: &Frag, rings: &[Vec<usize>]) -> Vec<Layout> {
    let shared = |a: usize, b: usize| {
        rings
            .iter()
            .filter(|r| (0..r.len()).any(|m| {
                let (x, y) = (r[m], r[(m + 1) % r.len()]);
                (x == a && y == b) || (x == b && y == a)
            }))
            .count()
            > 1
    };
    // 6 員環がなければ、縮合結合の最も多い環 (同数なら小さい環) から始める
    let n_fused = |r: &Vec<usize>| (0..r.len()).filter(|&j| shared(r[j], r[(j + 1) % r.len()])).count();
    let first = (0..rings.len())
        .find(|&i| rings[i].len() == 6)
        .or_else(|| (0..rings.len()).min_by_key(|&i| (std::cmp::Reverse(n_fused(&rings[i])), rings[i].len())))
        .unwrap_or(0);
    let mut out = Vec::new();
    // 6 員環がなければ、最初の環の置き方で横列の形が変わるので全部試す
    embed_from(f, rings, &shared, first, rings[first].len() != 6, &mut out);
    // 3 つ以上の環が付いた 7 員環以上の奇数員環からも始める: 6 員環から始めると、その環が
    // 奇数員環の頂点の側に来る形 (`benzo[f]imidazo[1,5-a][1,2,4]triazolo[1,5-d][1,4]diazepine`) が出ない
    for (i, r) in rings.iter().enumerate() {
        let k = r.len();
        if k >= 7 && k % 2 == 1 && (0..k).filter(|&j| shared(r[j], r[(j + 1) % k])).count() >= 3 {
            embed_from(f, rings, &shared, i, true, &mut out);
        }
    }
    out
}

/// 環 `first` を最初に置いて配置を作る。`all` なら置き始める原子を全部試す。
fn embed_from(f: &Frag, rings: &[Vec<usize>], shared: &dyn Fn(usize, usize) -> bool, first: usize, all: bool, out: &mut Vec<Layout>) {
    let n = f.atoms.len();
    let limit = out.len() + MAX_LAYOUTS;
    let r0 = &rings[first];
    let c0 = (0.0, 0.0);
    let path: Vec<P> = (0..=6).map(|k| vertex(c0, k)).collect();
    let k0 = r0.len();
    let fused: Vec<bool> = (0..k0).map(|j| shared(r0[j], r0[(j + 1) % k0])).collect();
    for rot in 0..k0 {
        let ring: Vec<usize> = (0..k0).map(|j| r0[(j + rot) % k0]).collect();
        let fz: Vec<bool> = (0..k0).map(|j| fused[(j + rot) % k0]).collect();
        let opts = place_chain(&path, k0 - 1, &fz);
        if opts.is_empty() {
            continue;
        }
        for ps in opts {
            let mut pos: Vec<Option<P>> = vec![None; n];
            let mut center: Vec<Option<P>> = vec![None; rings.len()];
            pos[ring[0]] = Some(path[0]);
            for (j, p) in ps.into_iter().enumerate() {
                pos[ring[j + 1]] = Some(p);
            }
            center[first] = Some(c0);
            grow(rings, shared, pos, center, limit, out);
            if out.len() >= limit {
                return;
            }
        }
        if !all {
            break;
        }
    }
}

fn grow(
    rings: &[Vec<usize>],
    shared: &dyn Fn(usize, usize) -> bool,
    pos: Vec<Option<P>>,
    center: Vec<Option<P>>,
    limit: usize,
    out: &mut Vec<Layout>,
) {
    if out.len() >= limit {
        return;
    }
    // 置かれた環と結合を共有する、まだ置いていない環を 1 つ選ぶ
    for ri in 0..rings.len() {
        if center[ri].is_some() {
            continue;
        }
        let ring = &rings[ri];
        let k = ring.len();
        let mut found = None;
        'search: for j in 0..k {
            let (u, v) = (ring[j], ring[(j + 1) % k]);
            if let (Some(pu), Some(pv)) = (pos[u], pos[v]) {
                for (rj, other) in rings.iter().enumerate() {
                    let Some(oc) = center[rj] else { continue };
                    let ok = (0..other.len()).any(|m| {
                        let (a, b) = (other[m], other[(m + 1) % other.len()]);
                        (a == u && b == v) || (a == v && b == u)
                    });
                    if ok {
                        found = Some((j, pu, pv, oc));
                        break 'search;
                    }
                }
            }
        }
        let Some((j, pu, pv, oc)) = found else { continue };
        let mid = ((pu.0 + pv.0) / 2.0, (pu.1 + pv.1) / 2.0);
        let c = (2.0 * mid.0 - oc.0, 2.0 * mid.1 - oc.1);
        // 隣の環との結合を 1 辺とする正六角形。奇数員環の頂点の側 (`tribenzo[a,c,e][7]annulene` の c) に
        // 付く環は、格子から 30 度回った向きになる
        let (ru, rv) = ((pu.0 - c.0, pu.1 - c.1), (pv.0 - c.0, pv.1 - c.1));
        let side = ((pu.0 - pv.0).powi(2) + (pu.1 - pv.1).powi(2)).sqrt();
        let (lu, lv) = ((ru.0 * ru.0 + ru.1 * ru.1).sqrt(), (rv.0 * rv.0 + rv.1 * rv.1).sqrt());
        if (lu - side).abs() > 0.1 || (lv - side).abs() > 0.1 {
            return;
        }
        let step: f64 = if ru.0 * rv.1 - ru.1 * rv.0 > 0.0 { 60.0 } else { -60.0 };
        let path: Vec<P> = (0..=5)
            .map(|t| {
                let a = (step * t as f64).to_radians();
                (c.0 + rv.0 * a.cos() - rv.1 * a.sin(), c.1 + rv.0 * a.sin() + rv.1 * a.cos())
            })
            .collect();
        let chain: Vec<usize> = (1..=k).map(|t| ring[(j + t) % k]).collect();
        let fz: Vec<bool> = (0..k - 1).map(|t| shared(chain[t], chain[t + 1])).collect();
        let mut opts = place_chain(&path, k - 2, &fz);
        // 末端の環の中の原子の並べ方は配向に関係しない: 1 通りだけにして、候補数の上限を使い切らない
        if chain[1..k - 1].iter().all(|a| rings.iter().filter(|r| r.contains(a)).count() == 1) {
            opts.truncate(1);
        }
        for ps in opts {
            let mut pos2 = pos.clone();
            let mut ok = true;
            for (t, p) in ps.into_iter().enumerate() {
                let a = chain[t + 1];
                match pos2[a] {
                    None => pos2[a] = Some(p),
                    Some(q) => ok &= near(p, q),
                }
            }
            if !ok {
                continue;
            }
            let mut center2 = center.clone();
            center2[ri] = Some(c);
            grow(rings, shared, pos2, center2, limit, out);
        }
        return;
    }
    if center.iter().all(|c| c.is_some()) && pos.iter().all(|p| p.is_some()) {
        let l: Layout = (pos.into_iter().map(|p| p.unwrap()).collect(), center.into_iter().map(|c| c.unwrap()).collect());
        if shape_penalty(rings, &l).is_some() {
            out.push(l);
        }
    }
}

/// 環の形の決まり (FR-5.1, FR-5.3): 横列で環を貫く 2 本の縮合結合は最も離れたものどうし
/// (8 員環なら 1,5 の結合。`dibenzo[a,d][8]annulene` は 3 環の横列にならない)。
/// 反する環の数を返す。横列を通さないのに縮合結合を頂点の側に置いた形は使わない (`None`)。
fn shape_penalty(rings: &[Vec<usize>], layout: &Layout) -> Option<usize> {
    let (pos, cen) = layout;
    let any_row = ANY_ROW.with(|c| c.get());
    let mut bad = 0;
    for (ri, r) in rings.iter().enumerate() {
        let k = r.len();
        // 縮合結合の位置と、環の中心から隣の環の中心への向き
        let fused: Vec<(usize, P)> = (0..k)
            .filter_map(|j| {
                let (a, b) = (r[j], r[(j + 1) % k]);
                let o = (0..rings.len()).find(|&o| {
                    let q = &rings[o];
                    o != ri && (0..q.len()).any(|m| {
                        let (x, y) = (q[m], q[(m + 1) % q.len()]);
                        (x, y) == (a, b) || (y, x) == (a, b)
                    })
                })?;
                Some((j, (cen[o].0 - cen[ri].0, cen[o].1 - cen[ri].1)))
            })
            .collect();
        let len = |j: usize| {
            let (p, q) = (pos[r[j]], pos[r[(j + 1) % k]]);
            ((p.0 - q.0).powi(2) + (p.1 - q.1).powi(2)).sqrt()
        };
        let longest = fused.iter().map(|x| len(x.0)).fold(0.0, f64::max);
        let mut through = false;
        for (i, x) in fused.iter().enumerate() {
            for y in &fused[..i] {
                if near(x.1, (-y.1 .0, -y.1 .1)) {
                    let d = x.0.abs_diff(y.0);
                    if d.min(k - d) == k / 2 {
                        through = true;
                    } else if !any_row {
                        bad += 1;
                    } else {
                        through = true;
                    }
                }
            }
        }
        if !through && fused.iter().any(|x| len(x.0) < 0.95 * longest) {
            return None;
        }
    }
    Some(bad)
}

fn transform(p: P, rot: i32, mirror: bool) -> P {
    let (x, y) = if mirror { (-p.0, p.1) } else { p };
    let a = (60.0 * rot as f64).to_radians();
    (x * a.cos() - y * a.sin(), x * a.sin() + y * a.cos())
}

fn r1(v: f64) -> i64 {
    (v * 10.0).round() as i64
}

thread_local! {
    /// 何番目に良い番号付けを使うか (0 が規則どおり)。PubChem (Lexichem) の名前には規則と違う
    /// 配向の番号を使うものがあり (`pyrrolo[2,3-b]indole` の 8b)、ロカントが見つからないときに試す。
    pub static ALT_NUMBERING: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// PubChem (Lexichem) の `pyrido[2,1-d][1,5]benzoxazocine` は、8 員環を貫く横列を 1,4 の結合でも作る。
    pub static ANY_ROW: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// 縮合環系に FR-5 の番号を付ける (原子ごとのロカント)。
pub fn number_fused(f: &Frag) -> Result<Vec<String>, BuildError> {
    let k = ALT_NUMBERING.with(|c| c.get());
    if k == 0 {
        return Ok(numberings(f, false)?.swap_remove(0));
    }
    let mut all = numberings(f, true)?;
    sort_by_rules(f, &mut all);
    if k >= all.len() {
        return Err(BuildError::Locant("no alternative fusion numbering".into()));
    }
    Ok(all.swap_remove(k))
}

/// 配向規則を満たす番号付けを全部 (`all`) または最良の 1 つ返す。
pub fn numberings(f: &Frag, all: bool) -> Result<Vec<Vec<String>>, BuildError> {
    let rings = rings_of(f);
    if rings.is_empty() {
        return Err(BuildError::Semantic("no rings in fused system".into()));
    }
    let mut layouts = embed(f, &rings);
    let bad: Vec<Option<usize>> = layouts.iter().map(|l| shape_penalty(&rings, l)).collect();
    let least = bad.iter().flatten().min().copied();
    let mut it = bad.iter();
    layouts.retain(|_| it.next().unwrap().is_some_and(|b| Some(b) == least));
    if layouts.is_empty() {
        return Err(BuildError::Unsupported("fused ring layout".into()));
    }
    let n = f.atoms.len();
    let ring_count: Vec<usize> = (0..n).map(|a| rings.iter().filter(|r| r.contains(&a)).count()).collect();
    let bond_rings = |a: usize, b: usize| -> usize {
        rings
            .iter()
            .filter(|r| {
                (0..r.len()).any(|m| {
                    let (x, y) = (r[m], r[(m + 1) % r.len()]);
                    (x == a && y == b) || (x == b && y == a)
                })
            })
            .count()
    };
    let fused = |x: usize, y: usize| rings[x].iter().filter(|a| rings[y].contains(a)).count() >= 2;
    // 配置の評価
    let mut cands: Vec<Cand> = Vec::new();
    for (pos0, cen0) in &layouts {
    for rot in 0..6 {
        for mirror in [false, true] {
            let pos: Vec<P> = pos0.iter().map(|&p| transform(p, rot, mirror)).collect();
            let cen: Vec<P> = cen0.iter().map(|&p| transform(p, rot, mirror)).collect();
            let mut rows: std::collections::BTreeMap<i64, Vec<usize>> = Default::default();
            for (i, c) in cen.iter().enumerate() {
                rows.entry(r1(c.1)).or_default().push(i);
            }
            // 横列は、縦の結合で直接縮合した環の並び。軸の上にあっても離れた環は数えない (P-25.3.2.3.3 a)
            let mut runs: Vec<(i64, Vec<usize>)> = Vec::new();
            for (&ry, members) in &mut rows {
                members.sort_by_key(|&i| r1(cen[i].0));
                let mut run: Vec<usize> = Vec::new();
                for &i in members.iter() {
                    if run.last().is_some_and(|&l| !fused(l, i)) {
                        runs.push((ry, std::mem::take(&mut run)));
                    }
                    run.push(i);
                }
                runs.push((ry, run));
            }
            let max_row = runs.iter().map(|v| v.1.len()).max().unwrap();
            for (ry, members) in &runs {
                let ry = *ry;
                if members.len() != max_row {
                    continue;
                }
                let xs: Vec<f64> = members.iter().map(|&i| cen[i].0).collect();
                let xm = (xs.iter().cloned().fold(f64::MAX, f64::min) + xs.iter().cloned().fold(f64::MIN, f64::max)) / 2.0;
                // 軸に分けられる環は半分ずつ数える (4 分の 1 環を単位に)
                let (mut ur, mut ll, mut above) = (0i64, 0i64, 0usize);
                for c in &cen {
                    let (dx, dy) = (r1(c.0 - xm), r1(c.1) - ry);
                    let w = if dx == 0 { 1 } else { 2 } * if dy == 0 { 1 } else { 2 };
                    if dy >= 0 && dx >= 0 {
                        ur += w;
                    }
                    if dy <= 0 && dx <= 0 {
                        ll += w;
                    }
                    above += if dy > 0 { 2 } else { usize::from(dy == 0) };
                }
                // 原点をその横列の中心に移す
                let shift = |p: &P| (p.0 - xm, p.1 - ry as f64 / 10.0);
                let pos2: Vec<P> = pos.iter().map(shift).collect();
                let cen2: Vec<P> = cen.iter().map(shift).collect();
                cands.push(((max_row, ur, -ll, above), pos2, cen2));
            }
        }
    }
    }
    let best = cands.iter().map(|c| c.0).max().unwrap();
    let mut numberings: Vec<Vec<String>> = Vec::new();
    for (score, pos, cen) in cands.iter().filter(|c| c.0 == best) {
        let _ = score;
        if let Some(lab) = number_from(f, &rings, pos, cen, &ring_count, &bond_rings) {
            numberings.push(lab);
        }
    }
    numberings.sort();
    numberings.dedup();
    if numberings.is_empty() {
        return Err(BuildError::Unsupported("fused ring numbering".into()));
    }
    if all {
        return Ok(numberings);
    }
    sort_by_rules(f, &mut numberings);
    numberings.truncate(1);
    Ok(numberings)
}

/// FR-5.4 の順に並べる (最良が先頭)。
fn sort_by_rules(f: &Frag, numberings: &mut [Vec<String>]) {
    let rings = rings_of(f);
    let n = f.atoms.len();
    let ring_count: Vec<usize> = (0..n).map(|a| rings.iter().filter(|r| r.contains(&a)).count()).collect();
    let in_ring: Vec<bool> = ring_count.iter().map(|&c| c > 0).collect();
    // FR-5.4 (P-25.3.1.3): ヘテロ原子全体 → 元素の順位 (O > S > ... > N) → 縮合炭素 → 縮合ヘテロ原子
    // の順に低いロカント
    let key = |lab: &Vec<String>| {
        let mut het: Vec<(u32, String)> = (0..n)
            .filter(|&i| in_ring[i] && f.atoms[i].elem != "C")
            .map(|i| super::label_key(&lab[i]))
            .collect();
        het.sort();
        let mut fc: Vec<(u32, String)> = (0..n)
            .filter(|&i| ring_count[i] > 1 && f.atoms[i].elem == "C")
            .map(|i| super::label_key(&lab[i]))
            .collect();
        fc.sort();
        let mut fh: Vec<(u32, String)> = (0..n)
            .filter(|&i| ring_count[i] > 1 && f.atoms[i].elem != "C")
            .map(|i| super::label_key(&lab[i]))
            .collect();
        fh.sort();
        // 順位の高い元素 (O > S > ... > N) に低い番号 (FR-5.4 b)
        let mut by_el: Vec<(u8, (u32, String))> = (0..n)
            .filter(|&i| in_ring[i] && f.atoms[i].elem != "C")
            .map(|i| (hetero_rank(&f.atoms[i].elem), super::label_key(&lab[i])))
            .collect();
        by_el.sort();
        (het, by_el, fc, fh)
    };
    numberings.sort_by_key(key);
}

pub fn hetero_rank(el: &str) -> u8 {
    match el {
        "O" => 0,
        "S" => 1,
        "Se" => 2,
        "Te" => 3,
        "N" => 4,
        "P" => 5,
        "As" => 6,
        "Sb" => 7,
        "Bi" => 8,
        "Si" => 9,
        "Ge" => 10,
        "Sn" => 11,
        "Pb" => 12,
        "B" => 13,
        _ => 20,
    }
}

fn number_from(
    f: &Frag,
    rings: &[Vec<usize>],
    pos: &[P],
    cen: &[P],
    ring_count: &[usize],
    bond_rings: &dyn Fn(usize, usize) -> usize,
) -> Option<Vec<String>> {
    let n = f.atoms.len();
    // 右上の環: 最上段で最も右
    let top = cen.iter().map(|c| r1(c.1)).max()?;
    let start_ring = (0..rings.len()).filter(|&i| r1(cen[i].1) == top).max_by_key(|&i| r1(cen[i].0))?;
    let ring = &rings[start_ring];
    let c = cen[start_ring];
    // 環の原子を時計回り (角度の降順) に並べる
    let ang = |a: usize| {
        let mut t = (pos[a].1 - c.1).atan2(pos[a].0 - c.0).to_degrees();
        if t <= -90.0 {
            t += 360.0;
        }
        t
    };
    let mut cw: Vec<usize> = ring.clone();
    cw.sort_by(|&a, &b| ang(b).partial_cmp(&ang(a)).unwrap());
    let k = cw.len();
    // 非縮合原子の弧の始まり (時計回りで直前が縮合原子) のうち最も反時計回り側
    let starts: Vec<usize> = (0..k)
        .filter(|&j| ring_count[cw[j]] == 1 && ring_count[cw[(j + k - 1) % k]] > 1)
        .collect();
    let j0 = *starts.first()?;
    let start = cw[j0];
    let second = cw[(j0 + 1) % k];
    // 周囲をたどる
    let mut order = vec![start];
    let mut prev = start;
    let mut cur = second;
    let mut guard = 0;
    while cur != start {
        order.push(cur);
        guard += 1;
        if guard > 4 * n {
            return None;
        }
        let nb = f.neighbors(cur);
        let next = nb
            .iter()
            .copied()
            .filter(|&y| y != prev && ring_count[y] > 0 && bond_rings(cur, y) == 1)
            .min_by(|&a, &b| {
                // 分岐があるときは外側 (右回り) を選ぶ
                let base = (pos[cur].1 - pos[prev].1).atan2(pos[cur].0 - pos[prev].0);
                let turn = |y: usize| {
                    let t = (pos[y].1 - pos[cur].1).atan2(pos[y].0 - pos[cur].0) - base;
                    let mut t = t.to_degrees();
                    while t <= -180.0 {
                        t += 360.0;
                    }
                    while t > 180.0 {
                        t -= 360.0;
                    }
                    t
                };
                turn(a).partial_cmp(&turn(b)).unwrap()
            })?;
        prev = cur;
        cur = next;
    }
    let mut lab = vec![String::new(); n];
    let mut num = 0u32;
    let mut letter = b'a';
    for &a in &order {
        if ring_count[a] > 1 && f.atoms[a].elem == "C" {
            lab[a] = format!("{num}{}", letter as char);
            letter += 1;
        } else {
            num += 1;
            letter = b'a';
            lab[a] = num.to_string();
        }
    }
    // 内部原子: 最も大きい番号の隣の番号 + 次の文字
    let mut changed = true;
    while changed {
        changed = false;
        for a in 0..n {
            if !lab[a].is_empty() || ring_count[a] == 0 {
                continue;
            }
            let best = f
                .neighbors(a)
                .into_iter()
                .filter(|&y| !lab[y].is_empty())
                .max_by_key(|&y| super::label_key(&lab[y]))?;
            let (bn, _) = super::label_key(&lab[best]);
            let used: HashSet<&String> = lab.iter().collect();
            let mut l = b'a';
            while used.contains(&format!("{bn}{}", l as char)) {
                l += 1;
            }
            lab[a] = format!("{bn}{}", l as char);
            changed = true;
        }
    }
    Some(lab)
}
