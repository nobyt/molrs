//! 環系の命名と番号付け。
//!
//! - 単環: 保持名と Hantzsch–Widman 名、炭素環は `cyclo…`
//! - 縮合環: 保持名 → benzo 複素環 → 縮合命名 ([`crate::fused`])
//! - 橋かけ縮合環: 縮合環 + 橋 ([`crate::bridge`])
//! - 橋かけ環・その他: von Baeyer 名 ([`crate::bridged`])
//! - スピロ: `spiro[4.5]decane` 形式と、成分名をつなぐ `spiro[A-1,2'-B]` 形式

use std::collections::{BTreeSet, HashMap};

use crate::loc::Loc;
use crate::mol::{key, Mol};
use crate::text::di;
use crate::{bridge, bridged, fused, NameError};

/// 環の名前の作り方 (不飽和の書き方が違う)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Style {
    /// 最多の非集積二重結合をもつ名前。不足は指示水素と hydro で書く。
    Mancude,
    /// 飽和の名前 (`piperidine`, `oxolane`)。
    Sat,
    /// 語幹 + ane/ene/yne (`cyclohex`, `bicyclo[2.2.1]hept`)。
    Ene,
}

pub type Num = HashMap<usize, Loc>;

#[derive(Debug, Clone)]
pub struct Bars {
    /// 橋の原子の全部
    pub atoms: BTreeSet<usize>,
    /// [`Comp::fixed`]
    pub fixed: BTreeSet<usize>,
    /// いつも単結合の環の結合 (環の橋と橋頭の間)
    pub cut: BTreeSet<(usize, usize)>,
}

impl Comp {
    /// 番号付け `n` での橋: 橋の原子には、残りの環系より高い番号が付いている。
    pub fn bars(&self, n: &Num) -> Option<&Bars> {
        self.bars.iter().find(|b| {
            let low = b.atoms.iter().filter_map(|a| n.get(a)).min();
            let high = self.atoms.iter().filter(|a| !b.atoms.contains(a)).filter_map(|a| n.get(a)).max();
            low > high
        })
    }
}

#[derive(Debug, Clone)]
pub struct Comp {
    pub atoms: Vec<usize>,
    pub name: String,
    pub style: Style,
    /// 橋の原子: 不飽和は橋の名前が決める ([`crate::bridge`])
    pub fixed: BTreeSet<usize>,
    /// 橋の選び方。同じ名前になる選び方が 2 つ以上あれば、番号付けごとに違う
    pub bars: Vec<Bars>,
}

/// 環系の名前の候補 (番号の選び方が複数ありうる)。
#[derive(Debug, Clone)]
pub struct RingName {
    pub comps: Vec<Comp>,
    /// 成分どうしのスピロ原子 (成分 k と k+1 が共有)。
    pub links: Vec<usize>,
    /// 番号付けごとに、成分ごとの原子 → ロカント (プライム付き)。
    pub nums: Vec<Vec<Num>>,
    /// 環集合 (`2,2'-bipyridine`)。`links` は成分をつなぐ 2 原子
    pub bi: bool,
}

impl RingName {
    fn single(atoms: Vec<usize>, name: String, style: Style, nums: Vec<Num>) -> RingName {
        RingName { comps: vec![Comp { atoms, name, style, fixed: BTreeSet::new(), bars: vec![] }], links: vec![], nums: nums.into_iter().map(|n| vec![n]).collect(), bi: false }
    }
}

pub fn a_rank(el: &str) -> usize {
    // ハロゲンは酸素より先 (P-22.2.2.1.1 の表 2.4): `1lambda3,2-benziodoxole`
    match ["F", "Cl", "Br", "I", "At"].iter().position(|x| *x == el) {
        Some(k) => k,
        None => 5 + name2struct::lexicon::A_PREFIXES.iter().position(|x| x.1 == el).unwrap_or(99),
    }
}

pub fn a_prefix(el: &str) -> Option<&'static str> {
    name2struct::lexicon::A_PREFIXES.iter().find(|x| x.1 == el).map(|x| x.0)
}

/// 環の中で二重結合を受け持てる原子 (mancude 環の数え上げの対象)。
pub fn capable(m: &Mol, a: usize) -> bool {
    match m.el(a) {
        // 陽イオンは環の二重結合をもつときだけ (`pyrylium`, `thiopyran-1-ium`)
        "S" if m.oxides.contains(&a) => true,
        // `1lambda4,3-thiazine`, `1H-1lambda4-thiophene`: λ4 以上の S は炭素と同じ
        "S" | "Se" | "Te" if m.atoms[a].q == 0 && ring_lambda(m, a).is_some_and(|n| n >= 4) => true,
        "O" | "S" | "Se" | "Te" => m.atoms[a].q > 0 && m.adj[a].iter().any(|&(b, o)| o == 2 && m.ring_bond.contains(&key(a, b))),
        // 縮合位置の中性の N など: 環の単結合 3 本で原子価が埋まっている
        "N" | "P" | "As" | "B" if m.atoms[a].q == 0 && m.lambda(a).is_none() => m.adj[a].iter().filter(|x| m.ring_bond.contains(&key(a, x.0))).count() < 3,
        // 縮合位置の飽和した N+ は中性の N に H や置換基が付いたもの: hydro に数えない (`hexahydro-1H-pyrrolizin-4-ium`)
        "N" | "P" | "As" if m.atoms[a].q == 1 && m.lambda(a).is_none() => {
            let ring: Vec<u8> = m.adj[a].iter().filter(|x| m.ring_bond.contains(&key(a, x.0))).map(|x| x.1).collect();
            ring.len() != 3 || ring.iter().any(|&o| o > 1)
        }
        _ => true,
    }
}

/// 環の結合だけで中性の原子価を超える陽イオン。`…-ium` では書けないので `azonia` で書く。
pub fn is_onia(m: &Mol, a: usize) -> bool {
    let s: u8 = m.adj[a].iter().filter(|x| m.ring_bond.contains(&key(a, x.0))).map(|x| x.1).sum();
    m.atoms[a].q == 1 && (matches!(m.el(a), "N" | "O" | "S" | "P" | "Se" | "As") || m.ylium && matches!(m.el(a), "Te" | "Sb" | "I" | "Br" | "Cl")) && crate::mol::std_valence(m.el(a)).is_some_and(|v| s > v)
}

/// `atoms` の中に環の二重結合をもたない原子。
pub fn is_sat(m: &Mol, a: usize, inside: &BTreeSet<usize>) -> bool {
    !m.adj[a].iter().any(|&(b, o)| o >= 2 && inside.contains(&b) && m.ring_bond.contains(&key(a, b)))
}

/// 二重連結成分 (スピロ原子で分ける)。
pub fn blocks(m: &Mol, sys: &[usize]) -> Vec<Vec<usize>> {
    let nb = |u: usize| -> Vec<usize> { m.adj[u].iter().map(|x| x.0).filter(|&v| m.ring_bond.contains(&key(u, v))).collect() };
    let mut disc: HashMap<usize, usize> = HashMap::new();
    let mut low: HashMap<usize, usize> = HashMap::new();
    let mut est: Vec<(usize, usize)> = Vec::new();
    let mut out = Vec::new();
    let mut t = 0;
    let s = sys[0];
    let mut st: Vec<(usize, usize, Vec<usize>, usize)> = vec![(s, usize::MAX, nb(s), 0)];
    disc.insert(s, 0);
    low.insert(s, 0);
    while let Some((u, p, ns, k)) = st.last_mut() {
        let (u, p) = (*u, *p);
        if *k < ns.len() {
            let v = ns[*k];
            *k += 1;
            if v == p {
                continue;
            }
            if let Some(&dv) = disc.get(&v) {
                if dv < disc[&u] {
                    est.push((u, v));
                    let l = low[&u].min(dv);
                    low.insert(u, l);
                }
            } else {
                t += 1;
                disc.insert(v, t);
                low.insert(v, t);
                est.push((u, v));
                st.push((v, u, nb(v), 0));
            }
        } else {
            st.pop();
            if p != usize::MAX {
                let l = low[&p].min(low[&u]);
                low.insert(p, l);
                if low[&u] >= disc[&p] {
                    let mut c: BTreeSet<usize> = BTreeSet::new();
                    while let Some((a, b)) = est.pop() {
                        c.insert(a);
                        c.insert(b);
                        if (a, b) == (p, u) {
                            break;
                        }
                    }
                    out.push(c.into_iter().collect());
                }
            }
        }
    }
    out
}

pub fn block_bonds(m: &Mol, atoms: &[usize]) -> Vec<(usize, usize)> {
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let mut v = Vec::new();
    for &a in atoms {
        for &(b, _) in &m.adj[a] {
            if a < b && set.contains(&b) && m.ring_bond.contains(&(a, b)) {
                v.push((a, b));
            }
        }
    }
    v
}

/// 単環を回る順に並べる。
pub fn cycle_order(m: &Mol, atoms: &[usize]) -> Vec<usize> {
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let mut out = vec![atoms[0]];
    let mut prev = usize::MAX;
    loop {
        let u = *out.last().unwrap();
        let Some(&(v, _)) = m.adj[u].iter().find(|x| x.0 != prev && set.contains(&x.0) && m.ring_bond.contains(&key(u, x.0)) && !out[1..].contains(&x.0)) else { break };
        if v == out[0] {
            break;
        }
        prev = u;
        out.push(v);
    }
    out
}

/// 環上の番号付け (回る向き × 始点) を全部。
pub fn cycle_numberings(cyc: &[usize]) -> Vec<Vec<usize>> {
    let n = cyc.len();
    let mut v = Vec::with_capacity(2 * n);
    for s in 0..n {
        v.push((0..n).map(|i| cyc[(s + i) % n]).collect());
        v.push((0..n).map(|i| cyc[(s + n - i) % n]).collect());
    }
    v
}

/// λ と陽イオンの位置の良さ。結合数の大きい原子ほど低く (P-31.1.4.2.4)、次に陽イオンが低く。
/// 名前にこれを書くので、値の違う番号付けは同じ名前にまとめられない。
type StateKey = (Vec<(std::cmp::Reverse<i32>, Loc)>, Vec<Loc>);

fn state_key(m: &Mol, num: &Num) -> StateKey {
    let mut lam: Vec<_> = num.iter().filter_map(|(&a, l)| ring_lambda(m, a).filter(|_| !m.is_c(a)).map(|n| (std::cmp::Reverse(n), l.clone()))).collect();
    let mut on: Vec<Loc> = num.iter().filter(|x| !m.is_c(*x.0) && is_onia(m, *x.0)).map(|x| x.1.clone()).collect();
    lam.sort();
    on.sort();
    (lam, on)
}

/// ヘテロ原子のロカントの良さ: (全ヘテロ, 元素の優先順の並び, λ と陽イオン)。
pub fn hetero_key(m: &Mol, num: &Num) -> (Vec<Loc>, Vec<(usize, Loc)>, StateKey) {
    let mut all: Vec<Loc> = Vec::new();
    let mut by: Vec<(usize, Loc)> = Vec::new();
    for (&a, l) in num {
        if !m.is_c(a) {
            all.push(l.clone());
            by.push((a_rank(m.el(a)), l.clone()));
        }
    }
    all.sort();
    by.sort();
    (all, by, state_key(m, num))
}

/// 骨格置換の接頭部 (`1,4-dioxa-8-aza`)。
pub fn replacement_prefix(m: &Mol, num: &Num) -> Option<String> {
    let mut by: Vec<(usize, bool, Loc, String, &'static str)> = Vec::new();
    for (&a, l) in num {
        if !m.is_c(a) {
            let pre = a_prefix(m.el(a))?;
            by.push((a_rank(m.el(a)), !m.ylium && is_onia(m, a), l.clone(), lambda_loc(m, a, l), pre));
        }
    }
    by.sort();
    let mut out = String::new();
    let mut i = 0;
    while i < by.len() {
        let j = (i..by.len()).find(|&j| (by[j].0, by[j].1) != (by[i].0, by[i].1)).unwrap_or(by.len());
        if !out.is_empty() {
            out.push('-');
        }
        out.push_str(&by[i..j].iter().map(|x| x.3.as_str()).collect::<Vec<_>>().join(","));
        out.push('-');
        out.push_str(&di(j - i));
        if by[i].1 {
            out.push_str(&by[i].4[..by[i].4.len() - 1]);
            out.push_str("onia");
        } else {
            out.push_str(by[i].4);
        }
        i = j;
    }
    Some(out)
}

/// λ が要る環の原子なら `1lambda6`。S(=O)(=O) と S=O は λ を書かない (PubChem と同じ `1,1-dioxothiolane`)。
fn lambda_loc(m: &Mol, a: usize, l: &Loc) -> String {
    match ring_lambda(m, a) {
        Some(n) => format!("{l}lambda{n}"),
        None => l.to_string(),
    }
}

pub fn ring_lambda(m: &Mol, a: usize) -> Option<i32> {
    // `5lambda5-quinolizin-5-ylium`, `1lambda3-benziodol-1-ylium`
    if m.ylium && is_onia(m, a) {
        return crate::mol::std_valence(m.el(a)).map(|v| i32::from(v) + 2);
    }
    // `1-phosphabicyclo[2.2.2]octan-1-uide`: λ はヒドリドを加える前の結合数
    let hydride = m.atoms[a].q == -1 && matches!((m.el(a), m.bond_sum(a)), ("P" | "As" | "Sb", 4 | 6) | ("S" | "Se" | "Te", 3)) && m.adj[a].iter().all(|x| x.1 == 1);
    let n = if hydride { Some(m.bond_sum(a) - 1).filter(|&n| crate::mol::std_valence(m.el(a)).map(i32::from) != Some(n))? } else { m.lambda(a)? };
    (m.oxides.contains(&a) || !is_oxide(m, a)).then_some(n)
}

/// 環の単結合と =O だけをもつ S。
fn is_oxide(m: &Mol, a: usize) -> bool {
    m.el(a) == "S" && m.atoms[a].h == 0 && m.adj[a].iter().all(|&(b, o)| m.ring_bond.contains(&key(a, b)) && o == 1 || o == 2 && m.el(b) == "O")
}

/// λ を書く環の S(=O), S(=O)2。環集合では書かない (λ の書く場所が違う)。
pub fn ring_oxides(m: &Mol) -> BTreeSet<usize> {
    let mut out = BTreeSet::new();
    for (i, s) in m.systems.iter().enumerate() {
        let v: Vec<usize> = s.iter().copied().filter(|&a| m.atoms[a].q == 0 && m.lambda(a).is_some() && is_oxide(m, a)).collect();
        if !v.is_empty() && !m.pairs.contains_key(&i) {
            out.extend(v);
        }
    }
    out
}

/// 接尾語 (`one`, `thione`) を付けられる環の λ 原子 (`1,3,2lambda5-dioxaphosphepan-2-one`)。[`ring_oxides`] の S は除く。
pub fn lambda_centres(m: &Mol) -> Vec<usize> {
    let mut out = Vec::new();
    for (i, s) in m.systems.iter().enumerate() {
        if m.pairs.contains_key(&i) {
            continue;
        }
        out.extend(s.iter().copied().filter(|&a| matches!(m.el(a), "P" | "As" | "Sb" | "S" | "Se" | "Te") && m.atoms[a].q == 0 && !m.oxides.contains(&a) && ring_lambda(m, a).is_some()));
    }
    out
}

/// スピロ原子でほかの環とつながる成分か。
fn in_spiro(m: &Mol, atoms: &[usize]) -> bool {
    atoms.iter().any(|&a| m.adj[a].iter().any(|x| m.ring_bond.contains(&(a.min(x.0), a.max(x.0))) && !atoms.contains(&x.0)))
}

/// `1lambda4,2-thiazole` → `1,2-thiazole`
pub fn no_lambda(t: &str) -> String {
    let mut p = t.split("lambda");
    let first = p.next().unwrap_or("").to_string();
    p.fold(first, |o, x| o + x.trim_start_matches(|c: char| c.is_ascii_digit()))
}

/// 縮合環の名前に λ を書く: `5lambda6-dibenzo[b,d]thiophene`, `1lambda6,2-benzothiazole`。
fn with_lambda(m: &Mol, name: String, mut nums: Vec<Num>) -> (String, Vec<Num>) {
    let key = |n: &Num| {
        let mut v: Vec<(Loc, i32)> = n.iter().filter(|x| !m.is_c(*x.0)).filter_map(|(&a, l)| ring_lambda(m, a).map(|k| (l.clone(), k))).collect();
        v.sort();
        v
    };
    // スピロ環では成分の外に λ を書くので、ここでは書かない
    if nums.first().is_some_and(|n| in_spiro(m, &n.keys().copied().collect::<Vec<_>>())) {
        return (name, nums);
    }
    let Some(best) = nums.iter().map(key).min().filter(|v| !v.is_empty()) else { return (name, nums) };
    nums.retain(|n| key(n) == best);
    if let Some((l, r)) = name.split_once('-').filter(|x| x.0.starts_with(|c: char| c.is_ascii_digit())) {
        let mut l: Vec<String> = l.split(',').map(str::to_string).collect();
        let hit = |x: &str| best.iter().find(|b| b.0.to_string() == x).map(|b| b.1);
        if best.iter().all(|b| l.contains(&b.0.to_string())) {
            for x in l.iter_mut() {
                if let Some(n) = hit(x) {
                    x.push_str(&format!("lambda{n}"));
                }
            }
            return (format!("{}-{r}", l.join(",")), nums);
        }
    }
    let t: Vec<String> = best.iter().map(|(l, n)| format!("{l}lambda{n}")).collect();
    (format!("{}-{name}", t.join(",")), nums)
}

/// 飽和か mancude の Hantzsch–Widman 名 / 保持名。`locs`: 縮合名の中では `[1,3]` と書く。
pub struct Mono {
    pub locs: Vec<String>,
    pub stem: String,
    /// ロカントを名前に書くか
    pub show: bool,
}

pub fn mono_name(m: &Mol, num: &[usize], sat: bool, use_lambda: bool) -> Option<Mono> {
    let size = num.len();
    let mut h: Vec<(usize, usize, usize)> = num.iter().enumerate().filter(|x| !m.is_c(*x.1)).map(|(i, &a)| (a_rank(m.el(a)), i + 1, a)).collect();
    h.sort();
    // 11 員環以上は縮合名の成分としてだけ (P-25.2.2.1.2)
    if h.is_empty() || size > 10 && (sat || use_lambda) || size < 3 {
        return None;
    }
    let els: Vec<&str> = h.iter().map(|x| m.el(x.2)).collect();
    let locs: Vec<usize> = h.iter().map(|x| x.1).collect();
    let lam = use_lambda && h.iter().any(|x| ring_lambda(m, x.2).is_some());
    // `1lambda4-thiophene`, `1lambda6-thiomorpholine`: 保持名には λ の位置だけを書く
    let retained: Option<(&str, bool)> = {
        match (size, &els[..], &locs[..], sat) {
            (5, ["N"], _, false) => Some(("pyrrole", false)),
            (5, ["N"], _, true) => Some(("pyrrolidine", false)),
            (5, ["O"], _, false) => Some(("furan", false)),
            (5, ["S"], _, false) => Some(("thiophene", false)),
            (5, ["Se"], _, false) => Some(("selenophene", false)),
            (5, ["Te"], _, false) => Some(("tellurophene", false)),
            (5, ["N", "N"], [1, 2], false) => Some(("pyrazole", false)),
            (5, ["N", "N"], [1, 2], true) => Some(("pyrazolidine", false)),
            (5, ["N", "N"], [1, 3], false) => Some(("imidazole", false)),
            (5, ["N", "N"], [1, 3], true) => Some(("imidazolidine", false)),
            (5, ["N", "N", "N", "N"], _, false) => Some(("tetrazole", false)),
            (6, ["N"], _, false) => Some(("pyridine", false)),
            (6, ["N"], _, true) => Some(("piperidine", false)),
            (6, ["N", "N"], [1, 2], false) => Some(("pyridazine", false)),
            (6, ["N", "N"], [1, 3], false) => Some(("pyrimidine", false)),
            (6, ["N", "N"], [1, 4], false) => Some(("pyrazine", false)),
            (6, ["N", "N"], [1, 4], true) => Some(("piperazine", false)),
            (6, ["O"], _, false) => Some(("pyran", false)),
            (6, ["S"], _, false) => Some(("thiopyran", false)),
            (6, ["O", "N"], [1, 4], true) => Some(("morpholine", false)),
            (6, ["S", "N"], [1, 4], true) => Some(("thiomorpholine", false)),
            _ => None,
        }
    };
    let loc_txt = |x: &(usize, usize, usize)| match ring_lambda(m, x.2) {
        Some(n) if use_lambda => format!("{}lambda{n}", x.1),
        _ => x.1.to_string(),
    };
    if let Some((r, show)) = retained {
        if lam {
            return Some(Mono { locs: h.iter().filter(|x| ring_lambda(m, x.2).is_some()).map(loc_txt).collect(), stem: r.into(), show: true });
        }
        return Some(Mono { locs: h.iter().map(loc_txt).collect(), stem: r.into(), show });
    }
    let mut pre = String::new();
    let mut i = 0;
    while i < h.len() {
        let j = (i..h.len()).find(|&j| h[j].0 != h[i].0).unwrap_or(h.len());
        let t = a_prefix(els[i])?;
        let k = di(j - i);
        // `tetrazocine`, `tetroxatetrasilocane` (P-22.2.2.1.2)
        pre.push_str(if size <= 10 && t.starts_with(['o', 'a']) { k.strip_suffix('a').unwrap_or(&k) } else { &k });
        if size > 10 {
            // `oxathiaazacyclododecine`: a は落とさない
            pre.push_str(t);
            i = j;
            continue;
        }
        // 次が母音で始まる a 接頭語 (`oxaza`, `thiaza`) なら a を落とす
        pre.push_str(&t[..t.len() - 1]);
        if j < h.len() {
            let next = format!("{}{}", di((j..h.len()).find(|&k| h[k].0 != h[j].0).unwrap_or(h.len()) - j), a_prefix(els[j])?);
            if !next.starts_with(['a', 'o', 'i']) {
                pre.push('a');
            }
        }
        i = j;
    }
    let has_n = els.contains(&"N");
    let last = *els.last().unwrap();
    let end = match (size, sat) {
        (3, false) => if has_n { "irine" } else { "irene" },
        (3, true) => if has_n { "iridine" } else { "irane" },
        (4, false) => "ete",
        (4, true) => if has_n { "etidine" } else { "etane" },
        (5, false) => "ole",
        (5, true) => if has_n { "olidine" } else { "olane" },
        (6, _) => match last {
            "O" | "S" | "Se" | "Te" | "Bi" | "Hg" => if sat { "ane" } else { "ine" },
            "N" | "Si" | "Ge" | "Sn" | "Pb" => if sat { "inane" } else { "ine" },
            _ => if sat { "inane" } else { "inine" },
        },
        (7, false) => "epine",
        (7, true) => "epane",
        (8, false) => "ocine",
        (8, true) => "ocane",
        (9, false) => "onine",
        (9, true) => "onane",
        (10, false) => "ecine",
        _ => "ecane",
    };
    let big = format!("cyclo{}ine", name2struct::lexicon::stem(size as u32));
    let end = if size > 10 { &big } else { end };
    // `tetrathiolane`, `hexasilinane`: 炭素が多くても 1 つなら決まる (P-22.2.2.1.7)
    let sole = size - h.len() < 2 && h.iter().all(|x| x.0 == h[0].0);
    let show = size > 10 || h.len() > 1 && size > 3 && !sole || lam;
    Some(Mono { locs: h.iter().map(loc_txt).collect(), stem: format!("{pre}{end}"), show })
}

impl Mono {
    pub fn text(&self) -> String {
        if self.show {
            format!("{}-{}", self.locs.join(","), self.stem)
        } else {
            self.stem.clone()
        }
    }

    /// 縮合名の中の形 (`[1,3]thiazole`)。
    pub fn fused_text(&self) -> String {
        if self.show {
            format!("[{}]{}", self.locs.join(","), self.stem)
        } else {
            self.stem.clone()
        }
    }
}

/// ヘテロ原子の位置が最もよい番号付け。
pub fn best_cycle(m: &Mol, cyc: &[usize]) -> Vec<Vec<usize>> {
    let all = cycle_numberings(cyc);
    let k = |v: &Vec<usize>| {
        let mut by: Vec<(usize, usize)> = v.iter().enumerate().filter(|x| !m.is_c(*x.1)).map(|(i, &a)| (a_rank(m.el(a)), i + 1)).collect();
        by.sort();
        // 上位の元素が 1 位 (P-22.2.2.1.3, 11 員環以上も P-22.2.3.2.3)
        let first = by.first().map_or(1, |x| x.1);
        let mut locs: Vec<usize> = by.iter().map(|x| x.1).collect();
        locs.sort();
        (first, locs, by)
    };
    let best = all.iter().map(k).min().unwrap();
    all.into_iter().filter(|v| k(v) == best).collect()
}

fn to_num(v: &[usize]) -> Num {
    v.iter().enumerate().map(|(i, &a)| (a, Loc::num(i + 1))).collect()
}

fn mono(m: &Mol, atoms: &[usize]) -> Result<Vec<RingName>, NameError> {
    mono_as(m, atoms, false)
}

/// 単環の mancude の名前。飽和した環も `piperidine` でなく `pyridine` (水素は `hexahydro` で書く)。
pub fn mancude(m: &Mol, atoms: &[usize]) -> Option<RingName> {
    mono_as(m, atoms, true).ok()?.into_iter().next().filter(|r| r.comps[0].style == Style::Mancude)
}

fn mono_as(m: &Mol, atoms: &[usize], hydro: bool) -> Result<Vec<RingName>, NameError> {
    let cyc = cycle_order(m, atoms);
    if cyc.len() != atoms.len() {
        return Err(NameError::Unsupported("ring traversal".into()));
    }
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let sats = atoms.iter().filter(|&&a| capable(m, a) && is_sat(m, a, &set)).count();
    let caps = atoms.iter().filter(|&&a| capable(m, a)).count();
    let triple = block_bonds(m, atoms).iter().any(|&(a, b)| m.order(a, b) == 3);
    let cumul = atoms.iter().any(|&a| m.adj[a].iter().filter(|x| x.1 == 2 && set.contains(&x.0)).count() > 1);
    let mut best = best_cycle(m, &cyc);
    // λ は名前に書くので、その位置が最もよい番号付けだけを残す
    if let Some(k) = best.iter().map(|v| state_key(m, &to_num(v)).0).min() {
        best.retain(|v| state_key(m, &to_num(v)).0 == k);
    }
    let nums: Vec<Num> = best.iter().map(|v| to_num(v)).collect();
    let mut out = Vec::new();
    if atoms.iter().all(|&a| m.is_c(a)) {
        if atoms.len() == 6 && (hydro || sats == 0) && !cumul && !triple {
            return Ok(vec![RingName::single(atoms.to_vec(), "benzene".into(), Style::Mancude, nums)]);
        }
        return Ok(vec![RingName::single(atoms.to_vec(), format!("cyclo{}", name2struct::lexicon::stem(atoms.len() as u32)), Style::Ene, nums)]);
    }
    if !triple && !cumul {
        if sats == caps && !hydro {
            if let Some(x) = mono_name(m, &best[0], true, !in_spiro(m, atoms)).filter(|_| atoms.len() <= 10) {
                out.push(RingName::single(atoms.to_vec(), x.text(), Style::Sat, nums.clone()));
            }
        } else if atoms.iter().all(|&a| capable(m, a) || m.adj[a].iter().all(|&(b, o)| o == 1 || !set.contains(&b))) {
            if let Some(x) = mono_name(m, &best[0], false, !in_spiro(m, atoms)).filter(|_| atoms.len() <= 10) {
                out.push(RingName::single(atoms.to_vec(), x.text(), Style::Mancude, nums.clone()));
            }
        }
    }
    // `azonia` の位置も名前に書く
    let mut nums = nums;
    if let Some(k) = nums.iter().map(|n| state_key(m, n)).min() {
        nums.retain(|n| state_key(m, n) == k);
    }
    if let Some(p) = replacement_prefix(m, &nums[0]) {
        out.push(RingName::single(atoms.to_vec(), format!("{p}cyclo{}", name2struct::lexicon::stem(atoms.len() as u32)), Style::Ene, nums));
    }
    Ok(out)
}

/// 1 つのブロック (スピロのない環系) の名前の候補。
pub fn block_names(m: &Mol, atoms: &[usize]) -> Result<Vec<RingName>, NameError> {
    let mut v = plain_names(m, atoms)?;
    // 保持名 (P-23.7)。番号は von Baeyer 名と同じ
    let old = v.first().filter(|r| r.comps.len() == 1 && r.comps[0].style == Style::Ene && r.comps[0].atoms.iter().all(|&a| m.is_c(a)) && block_bonds(m, atoms).iter().all(|b| m.order(b.0, b.1) == 1));
    let new = old.and_then(|r| match r.comps[0].name.as_str() {
        "tricyclo[3.3.1.1^{3,7}]dec" => Some("adamantane"),
        "pentacyclo[4.2.0.0^{2,5}.0^{3,8}.0^{4,7}]oct" => Some("cubane"),
        _ => None,
    });
    if let Some(n) = new {
        let mut r = v[0].clone();
        r.comps[0].name = n.into();
        r.comps[0].style = Style::Sat;
        v.insert(0, r);
    }
    Ok(v)
}

fn plain_names(m: &Mol, atoms: &[usize]) -> Result<Vec<RingName>, NameError> {
    let bonds = block_bonds(m, atoms);
    let nr = bonds.len() + 1 - atoms.len();
    if nr == 1 {
        return mono(m, atoms);
    }
    if atoms.len() > 400 {
        return Err(NameError::Unsupported("ring system too large".into()));
    }
    let mut out = Vec::new();
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let plain = bonds.iter().all(|&(a, b)| m.order(a, b) < 3)
        && atoms.iter().all(|&a| {
            let dbl = m.adj[a].iter().filter(|x| x.1 == 2 && set.contains(&x.0)).count();
            dbl <= usize::from(capable(m, a))
        });
    if plain && atoms.len() <= 90 {
        for (name, nums) in fused::names(m, atoms) {
            let (name, nums) = with_lambda(m, name, nums);
            out.push(RingName::single(atoms.to_vec(), name, Style::Mancude, nums));
        }
        if out.is_empty() {
            for b in bridge::names(m, atoms) {
                let (name, nums) = with_lambda(m, b.name, b.nums);
                let mut r = RingName::single(atoms.to_vec(), name, Style::Mancude, nums);
                r.comps[0].fixed = b.fixed;
                r.comps[0].bars = b.bars;
                out.push(r);
            }
        }
    }
    if let Some((stem, nums)) = bridged::von_baeyer(m, atoms, &bonds) {
        out.push(RingName::single(atoms.to_vec(), stem, Style::Ene, nums));
    }
    if out.is_empty() {
        return Err(NameError::Unsupported("ring system".into()));
    }
    Ok(out)
}

/// 環系全体の名前の候補 (よいものから)。
pub fn system_names(m: &Mol, sys: &[usize]) -> Result<Vec<RingName>, NameError> {
    if let Some(r) = crate::ocene::ring_name(m, sys) {
        return Ok(vec![r]);
    }
    let bl = blocks(m, sys);
    if bl.len() == 1 {
        return block_names(m, &bl[0]);
    }
    let mut out = Vec::new();
    let is_mono = |b: &Vec<usize>| block_bonds(m, b).len() == b.len();
    let arom = |b: &Vec<usize>| {
        // 環の中の二重結合が 2 本以上あれば成分名のほうが読みやすい
        let s: BTreeSet<usize> = b.iter().copied().collect();
        block_bonds(m, b).iter().filter(|&&(x, y)| m.order(x, y) == 2 && s.contains(&x)).count() >= 2 && b.iter().any(|&a| !m.is_c(a)) && b.len() <= 6
    };
    let shared = |a: &Vec<usize>, b: &Vec<usize>| a.iter().find(|x| b.contains(x)).copied();
    if bl.iter().all(is_mono) {
        if let Some(r) = mono_spiro(m, &bl) {
            if bl.iter().any(arom) {
                out.push((1, r));
            } else {
                out.push((0, r));
            }
        }
    }
    // 成分名をつなぐ形: 直鎖状につながったブロック (P-24.6) か、中央の環に 3 つ以上つながったもの (P-24.7)
    let ends: Vec<usize> = (0..bl.len()).filter(|&i| bl.iter().enumerate().filter(|(j, b)| *j != i && shared(&bl[i], b).is_some()).count() == 1).collect();
    let mid = (bl.len() > 3 && ends.len() + 1 == bl.len()).then(|| (0..bl.len()).find(|i| !ends.contains(i))).flatten();
    if bl.len() <= 3 || mid.is_some() || ends.len() == 2 {
        let orders: Vec<Vec<usize>> = match bl.len() {
            _ if mid.is_some() => vec![],
            2 => vec![vec![0, 1], vec![1, 0]],
            3 => vec![vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2], vec![2, 1, 0], vec![1, 2, 0], vec![2, 0, 1]],
            n => {
                let mut o = vec![ends[0]];
                while let Some(x) = (0..n).find(|x| !o.contains(x) && shared(&bl[*o.last().unwrap()], &bl[*x]).is_some()) {
                    o.push(x);
                }
                if o.len() < n { vec![] } else { vec![o.clone(), o.into_iter().rev().collect()] }
            }
        };
        let names: Vec<Vec<RingName>> = bl.iter().map(|b| block_names(m, b)).collect::<Result<_, _>>()?;
        // `mask` のブロックだけ第 2 候補の名前にする (変えるブロックの少ない順)
        let mut masks: Vec<usize> = if bl.len() > 6 { vec![0] } else { (0..1usize << bl.len()).filter(|k| (bl.len() < 4 || k.count_ones() < 2) && (0..bl.len()).all(|i| k >> i & 1 == 0 || names[i].len() > 1)).collect() };
        masks.sort_by_key(|k| k.count_ones());
        for mask in masks {
            let pick: Option<Vec<&RingName>> = names.iter().enumerate().map(|(i, v)| v.get(mask >> i & 1)).collect();
            let Some(pick) = pick else { continue };
            let alpha = |i: usize| pick[i].comps[0].name.trim_start_matches(|c: char| !c.is_ascii_alphabetic()).to_string();
            let mut best: Option<(Vec<String>, RingName)> = None;
            let star = mid.map(|c| star_order(c, &ends, pick[c], &|i| (alpha(i), pick[i].comps[0].name.clone()), &|i| shared(&bl[c], &bl[i]).unwrap()));
            for o in star.iter().map(|x| &x.0).chain(&orders) {
                let links: Option<Vec<usize>> = match mid {
                    Some(c) => Some(o.iter().filter(|&&i| i != c).map(|&i| shared(&bl[c], &bl[i]).unwrap()).collect()),
                    None => o.windows(2).map(|w| shared(&bl[w[0]], &bl[w[1]])).collect(),
                };
                let Some(links) = links else { continue };
                if links.iter().collect::<BTreeSet<_>>().len() < links.len() {
                    continue;
                }
                let k: Vec<String> = o.iter().map(|&i| alpha(i)).collect();
                let mut nums = vec![];
                // 各成分の番号の組 (スピロ原子が低いものを選ぶ)
                let lists: Vec<Vec<Num>> = o
                    .iter()
                    .enumerate()
                    .map(|(pos, &i)| {
                        let sp: Vec<usize> = links.iter().copied().filter(|a| bl[i].contains(a)).collect();
                        let kk = |n: &Num| {
                            let mut v: Vec<Loc> = sp.iter().map(|a| n[a].clone()).collect();
                            v.sort();
                            (v, sp.iter().map(|a| n[a].clone()).collect::<Vec<_>>())
                        };
                        let own: Vec<&Num> = match &star {
                            Some((_, v)) if mid == Some(i) => v.iter().collect(),
                            _ => {
                                let b = pick[i].nums.iter().map(|n| kk(&n[0])).min().unwrap();
                                pick[i].nums.iter().map(|n| &n[0]).filter(|n| kk(n) == b).collect()
                            }
                        };
                        own.into_iter().map(|n| n.iter().map(|(a, l)| (*a, l.primed(pos as u8))).collect()).collect()
                    })
                    .collect();
                let mut idx = vec![0; lists.len()];
                loop {
                    nums.push(idx.iter().enumerate().map(|(i, &k)| lists[i][k].clone()).collect::<Vec<Num>>());
                    let mut i = 0;
                    while i < idx.len() {
                        idx[i] += 1;
                        if idx[i] < lists[i].len() {
                            break;
                        }
                        idx[i] = 0;
                        i += 1;
                    }
                    if i == idx.len() || nums.len() > 200 {
                        break;
                    }
                }
                // 同じ成分が 2 つなら、どちらを無印にしてもよい
                if let ([a, b], false) = (&o[..], nums.len() > 100) {
                    let (x, y) = (&pick[*a].comps[0], &pick[*b].comps[0]);
                    let plain = |c: &Comp| c.style == Style::Mancude || block_bonds(m, &c.atoms).iter().all(|&(p, q)| m.order(p, q) == 1);
                    if x.name == y.name && x.style == y.style && plain(x) && plain(y) {
                        let swap = |n: &Num, pos: u8| -> Num { n.iter().map(|(a, l)| (*a, Loc { primes: pos, ..l.clone() })).collect() };
                        let more: Vec<Vec<Num>> = nums.iter().map(|v| vec![swap(&v[0], 1), swap(&v[1], 0)]).collect();
                        nums.extend(more);
                        // `1'H,2H-1,2'-spirobi[azulene]`: スピロ原子は無印のほうを低く (P-24.3.3)
                        let k = |v: &Vec<Num>| {
                            let mut e = [v[0][&links[0]].clone(), v[1][&links[0]].clone()];
                            e.sort_by_key(|l| l.primes);
                            e
                        };
                        let low = nums.iter().map(k).min();
                        nums.retain(|v| Some(k(v)) == low);
                    }
                }
                let r = RingName { comps: o.iter().map(|&i| pick[i].comps[0].clone()).collect(), links, nums, bi: false };
                if best.as_ref().is_none_or(|b| k < b.0) {
                    best = Some((k, r));
                }
            }
            if let Some((_, r)) = best {
                out.push((if mask == 0 { 0 } else { 1 + mask.count_ones() }, r));
            }
        }
    }
    if out.is_empty() {
        return Err(NameError::Unsupported("polyspiro ring system".into()));
    }
    out.sort_by_key(|x| x.0);
    Ok(out.into_iter().map(|x| x.1).collect())
}

/// 分岐したスピロの成分の順と、中央の環の番号 (P-24.7.1–P-24.7.3)。`k`: 名前の順の鍵、`at`: 中央の環とのスピロ原子。
///
/// 端の環がすべて同じなら中央が先。違えば、アルファベット順で最初の端の環、中央、残りの順で、
/// 最初の環が中央のいちばん小さい位置に付く。同じ名前の環は中央のロカントの順。
fn star_order(c: usize, ends: &[usize], mid: &RingName, k: &dyn Fn(usize) -> (String, String), at: &dyn Fn(usize) -> usize) -> (Vec<usize>, Vec<Num>) {
    let same = ends.iter().all(|&i| k(i) == k(ends[0]));
    let all: Vec<_> = mid
        .nums
        .iter()
        .map(|n| {
            let loc = |i: usize| n[0][&at(i)].clone();
            let mut o = ends.to_vec();
            o.sort_by_key(|&i| (k(i), loc(i)));
            let seq: Vec<Loc> = o.iter().map(|&i| loc(i)).collect();
            let mut set = seq.clone();
            set.sort();
            o.insert(usize::from(!same), c);
            ((seq[0].clone(), set, seq), o, n[0].clone())
        })
        .collect();
    let best = all.iter().map(|x| (x.0.clone(), x.1.clone())).min().unwrap();
    let nums = all.into_iter().filter(|x| x.0 == best.0 && x.1 == best.1).map(|x| x.2).collect();
    (best.1, nums)
}

/// 単環を 3 つ以上つないだスピロ (`dispiro[4.2.4^{8}.2^{5}]tetradecane`)。端の環のスピロ原子の隣から番号を
/// 付け、スピロ原子では先の環を回り終えてから残りを戻る。
fn poly_spiro(m: &Mol, bl: &[Vec<usize>]) -> Option<RingName> {
    let cyc: Vec<Vec<usize>> = bl.iter().map(|b| cycle_order(m, b)).collect();
    let rings_of = |a: usize| -> Vec<usize> { (0..bl.len()).filter(|&r| bl[r].contains(&a)).collect() };
    let mut spiros: BTreeSet<usize> = BTreeSet::new();
    for b in bl {
        for &a in b {
            match rings_of(a).len() {
                1 => {}
                2 => {
                    spiros.insert(a);
                }
                _ => return None,
            }
        }
    }
    if spiros.len() + 1 != bl.len() {
        return None;
    }
    struct Walk<'a> {
        cyc: &'a [Vec<usize>],
        spiros: &'a BTreeSet<usize>,
        order: Vec<usize>,
        items: Vec<(usize, Option<usize>)>,
        out: Vec<(Vec<usize>, Vec<(usize, Option<usize>)>)>,
        budget: usize,
    }
    impl Walk<'_> {
        /// `stack`: 回っている途中の環 (環, 向き, 入った原子, 今の原子)
        fn go(&mut self, stack: Vec<(usize, usize, usize, usize)>, run: usize) {
            if self.budget == 0 {
                return;
            }
            self.budget -= 1;
            let mut stack = stack;
            let Some(&(r, dir, entry, at)) = stack.last() else {
                self.out.push((self.order.clone(), self.items.clone()));
                return;
            };
            let c = &self.cyc[r];
            let i = c.iter().position(|&x| x == at).unwrap();
            let next = c[(i + dir) % c.len()];
            let (no, ni) = (self.order.len(), self.items.len());
            if next == entry {
                // 環を回り終えた: 入ってきたスピロ原子へ戻り、前の環の続きへ
                let l = self.order.iter().position(|&x| x == entry).unwrap() + 1;
                self.items.push((run, Some(l)));
                stack.pop();
                self.go(stack, 0);
            } else {
                stack.last_mut().unwrap().3 = next;
                self.order.push(next);
                if self.spiros.contains(&next) {
                    self.items.push((run, None));
                    let r2 = (0..self.cyc.len()).find(|&x| x != r && self.cyc[x].contains(&next)).unwrap();
                    for d in [1, self.cyc[r2].len() - 1] {
                        let mut s = stack.clone();
                        s.push((r2, d, next, next));
                        self.go(s, 0);
                    }
                } else {
                    self.go(stack, run + 1);
                }
            }
            self.order.truncate(no);
            self.items.truncate(ni);
        }
    }
    let mut w = Walk { cyc: &cyc, spiros: &spiros, order: vec![], items: vec![], out: vec![], budget: 200_000 };
    for (r, c) in cyc.iter().enumerate() {
        let on: Vec<usize> = c.iter().copied().filter(|a| spiros.contains(a)).collect();
        let [sp] = on[..] else { continue };
        let i = c.iter().position(|&x| x == sp).unwrap();
        for dir in [1, c.len() - 1] {
            // 端の環: スピロ原子の隣から始め、スピロ原子に着いて終わる
            let mut order: Vec<usize> = (1..=c.len()).map(|k| c[(i + k * dir) % c.len()]).collect();
            std::mem::swap(&mut order, &mut w.order);
            w.items = vec![(c.len() - 1, None)];
            let r2 = (0..cyc.len()).find(|&x| x != r && cyc[x].contains(&sp)).unwrap();
            for d in [1, cyc[r2].len() - 1] {
                w.go(vec![(r2, d, sp, sp)], 0);
            }
        }
    }
    // スピロ原子を低く、つぎに記述子の数を低く、つぎにヘテロ原子を低く
    let score = |o: &(Vec<usize>, Vec<(usize, Option<usize>)>)| {
        let sp: Vec<usize> = (0..o.0.len()).filter(|&i| spiros.contains(&o.0[i])).collect();
        (sp, o.1.clone())
    };
    let best = w.out.iter().map(score).min()?;
    let mut nums: Vec<Num> = w.out.iter().filter(|o| score(o) == best).map(|o| to_num(&o.0)).collect();
    let hk = nums.iter().map(|n| hetero_key(m, n)).min()?;
    nums.retain(|n| hetero_key(m, n) == hk);
    let d: Vec<String> = best.1.iter().map(|(n, s)| s.map_or(n.to_string(), |s| format!("{n}^{{{s}}}"))).collect();
    let pre = replacement_prefix(m, &nums[0])?;
    let name = format!("{pre}{}spiro[{}]{}", di(spiros.len()), d.join("."), name2struct::lexicon::stem(nums[0].len() as u32));
    let atoms = nums[0].keys().copied().collect();
    Some(RingName::single(atoms, name, Style::Ene, nums))
}

/// 単環だけのスピロ (`spiro[4.5]decane`, 3 環以上は [`poly_spiro`])。
fn mono_spiro(m: &Mol, bl: &[Vec<usize>]) -> Option<RingName> {
    if bl.len() != 2 {
        return poly_spiro(m, bl);
    }
    let sp = *bl[0].iter().find(|x| bl[1].contains(x))?;
    let (a, b) = if bl[0].len() <= bl[1].len() { (&bl[0], &bl[1]) } else { (&bl[1], &bl[0]) };
    let mut pairs = vec![(a, b)];
    if a.len() == b.len() {
        pairs.push((b, a));
    }
    let mut nums: Vec<Num> = Vec::new();
    for (x, y) in pairs {
        let cx: Vec<Vec<usize>> = cycle_numberings(&cycle_order(m, x)).into_iter().filter(|v| v[0] == sp).collect();
        let cy: Vec<Vec<usize>> = cycle_numberings(&cycle_order(m, y)).into_iter().filter(|v| v[0] == sp).collect();
        for u in &cx {
            for v in &cy {
                let order: Vec<usize> = u[1..].iter().chain(std::iter::once(&sp)).chain(&v[1..]).copied().collect();
                nums.push(to_num(&order));
            }
        }
    }
    let best = nums.iter().map(|n| hetero_key(m, n)).min()?;
    nums.retain(|n| hetero_key(m, n) == best);
    let pre = replacement_prefix(m, &nums[0])?;
    let n = a.len() + b.len() - 1;
    let name = format!("{pre}spiro[{}.{}]{}", a.len() - 1, b.len() - 1, name2struct::lexicon::stem(n as u32));
    let atoms = nums[0].keys().copied().collect();
    Some(RingName::single(atoms, name, Style::Ene, nums))
}
