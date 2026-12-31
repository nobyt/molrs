//! 縮合環の名前: 保持名、benzo 複素環、縮合命名 (`pyrido[2,3-d]pyrimidine`)。
//!
//! 名前は候補を作るだけで、番号は名前を name2struct で組み立てた骨格との同型写像から取る。
//! 番号付けの規則 (FR-5 と purine などの例外) を二重に持たないためで、読めない名前や
//! 別の骨格になる名前はここで落ちる。

use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::rc::Rc;
use std::sync::OnceLock;

use name2struct::build::frag::{BAtom, Frag};
use name2struct::build::fusion;
use name2struct::lexicon::RINGS;

use crate::loc::Loc;
use crate::mol::Mol;
use crate::rings::{a_rank, best_cycle, block_bonds, mono_name, Num};

/// 名前から組み立てた骨格。
pub struct Template {
    els: Vec<String>,
    adj: Vec<Vec<usize>>,
    bonds: usize,
    labels: Vec<Option<Loc>>,
}

thread_local! {
    static CACHE: RefCell<HashMap<String, Option<Rc<Template>>>> = RefCell::new(HashMap::new());
}

fn template(name: &str) -> Option<Rc<Template>> {
    if let Some(t) = CACHE.with(|c| c.borrow().get(name).cloned()) {
        return t;
    }
    let t = build_template(name).map(Rc::new);
    CACHE.with(|c| {
        let mut c = c.borrow_mut();
        if c.len() > 20_000 {
            c.clear();
        }
        c.insert(name.to_string(), t.clone());
    });
    t
}

fn build_template(name: &str) -> Option<Template> {
    let try_one = |s: &str| -> Option<Template> {
        let r = name2struct::parse(s).ok()?;
        let [c] = &r.structure.components[..] else { return None };
        if c.atoms.iter().any(|a| a.charge != 0) {
            return None;
        }
        let mut adj = vec![vec![]; c.atoms.len()];
        for b in &c.bonds {
            adj[b.a].push(b.b);
            adj[b.b].push(b.a);
        }
        let mut labels = vec![None; c.atoms.len()];
        for l in c.locants.iter().filter(|l| l.parent == 0) {
            if labels[l.atom].is_none() {
                labels[l.atom] = Loc::parse(&l.label);
            }
        }
        Some(Template { els: c.atoms.iter().map(|a| a.element.clone()).collect(), adj, bonds: c.bonds.len(), labels })
    };
    name2struct::build::skeleton(|| try_one(name))
}

/// 骨格 `t` を `atoms` に重ねる (元素と結合だけを見る)。すべての重ね方のロカント。
fn embed(m: &Mol, atoms: &[usize], nbonds: usize, t: &Template) -> Vec<Num> {
    let n = atoms.len();
    if t.els.len() != n || t.bonds != nbonds {
        return vec![];
    }
    let set: BTreeSet<usize> = atoms.iter().copied().collect();
    let nb: HashMap<usize, Vec<usize>> = atoms.iter().map(|&a| (a, m.adj[a].iter().map(|x| x.0).filter(|x| set.contains(x)).collect())).collect();
    // 幅優先の順
    let mut ord = vec![0usize];
    let mut par = vec![usize::MAX];
    let mut seen = vec![false; n];
    seen[0] = true;
    let mut i = 0;
    while i < ord.len() {
        for &v in &t.adj[ord[i]] {
            if !seen[v] {
                seen[v] = true;
                ord.push(v);
                par.push(ord[i]);
            }
        }
        i += 1;
    }
    if ord.len() != n {
        return vec![];
    }
    let mut out = Vec::new();
    let mut map = vec![usize::MAX; n];
    let mut used: BTreeSet<usize> = BTreeSet::new();
    #[allow(clippy::too_many_arguments)]
    fn go(m: &Mol, t: &Template, nb: &HashMap<usize, Vec<usize>>, atoms: &[usize], ord: &[usize], par: &[usize], k: usize, map: &mut Vec<usize>, used: &mut BTreeSet<usize>, out: &mut Vec<Vec<usize>>) {
        if out.len() >= 64 {
            return;
        }
        if k == ord.len() {
            out.push(map.clone());
            return;
        }
        let u = ord[k];
        let cands: &[usize] = if k == 0 { atoms } else { &nb[&map[par[k]]] };
        for &c in cands {
            if used.contains(&c) || m.el(c) != t.els[u] || nb[&c].len() != t.adj[u].len() {
                continue;
            }
            if t.adj[u].iter().any(|&w| map[w] != usize::MAX && !nb[&c].contains(&map[w])) {
                continue;
            }
            map[u] = c;
            used.insert(c);
            go(m, t, nb, atoms, ord, par, k + 1, map, used, out);
            used.remove(&c);
            map[u] = usize::MAX;
        }
    }
    let mut maps = Vec::new();
    go(m, t, &nb, atoms, &ord, &par, 0, &mut map, &mut used, &mut maps);
    for mp in maps {
        let mut num = Num::new();
        for (i, &a) in mp.iter().enumerate() {
            match &t.labels[i] {
                Some(l) => num.insert(a, l.clone()),
                None => return vec![],
            };
        }
        if !out.contains(&num) {
            out.push(num);
        }
    }
    out
}

type Sig = (usize, usize, Vec<String>);

fn sig(m: &Mol, atoms: &[usize], nb: usize) -> Sig {
    let mut h: Vec<String> = atoms.iter().filter(|&&a| !m.is_c(a)).map(|&a| m.el(a).to_string()).collect();
    h.sort();
    (atoms.len(), nb, h)
}

/// 保持名の多環 (署名 → 名前)。
fn retained() -> &'static HashMap<Sig, Vec<String>> {
    static T: OnceLock<HashMap<Sig, Vec<String>>> = OnceLock::new();
    T.get_or_init(|| {
        let mut t: HashMap<Sig, Vec<String>> = HashMap::new();
        for r in RINGS.iter() {
            if !r.allow_suffix || r.replace.is_some() || r.smiles.contains('-') || r.name.starts_with("benzo[") {
                continue;
            }
            // `1,2-benzothiazole`, `2,1-benzoxazole` と書く (P-25.2.2.4)
            if r.name.contains("benziso") {
                continue;
            }
            if matches!(r.name, "beta-carboline" | "porphine" | "1,1'-biphenyl" | "phenarsazinine") {
                continue;
            }
            // 優先名は `1-benzopyran`, `2-benzothiopyran` (P-25.2.1)
            if r.name.ends_with("chromene") {
                continue;
            }
            let Ok(p) = molrs::smiles::parse_smiles(r.smiles) else { continue };
            if p.atoms.iter().any(|a| !a.aromatic || a.charge != 0) || p.bonds.len() < p.atoms.len() + 1 {
                continue;
            }
            let mut h: Vec<String> = p.atoms.iter().filter(|a| a.symbol != "C").map(|a| a.symbol.clone()).collect();
            h.sort();
            t.entry((p.atoms.len(), p.bonds.len(), h)).or_default().push(r.name.to_string());
        }
        for (a, b) in [(1, 5), (1, 6), (1, 7), (1, 8), (2, 6), (2, 7)] {
            t.entry((10, 11, vec!["N".into(), "N".into()])).or_default().push(format!("{a},{b}-naphthyridine"));
        }
        for (a, b) in [(1, 7), (1, 8), (1, 9), (1, 10), (2, 7), (2, 8), (2, 9), (3, 7), (3, 8), (4, 7)] {
            t.entry((14, 16, vec!["N".into(), "N".into()])).or_default().push(format!("{a},{b}-phenanthroline"));
        }
        t
    })
}

/// 2 環以上の部品 (または全体) の名前。戻り値は (名前, 番号付け)。
fn known(m: &Mol, atoms: &[usize]) -> Option<(String, Vec<Num>)> {
    let bonds = block_bonds(m, atoms);
    let nb = bonds.len();
    if let Some(v) = retained().get(&sig(m, atoms, nb)) {
        for name in v {
            if let Some(t) = template(name) {
                let e = embed(m, atoms, nb, &t);
                if !e.is_empty() {
                    return Some((name.clone(), e));
                }
            }
        }
    }
    if nb == atoms.len() + 1 {
        return benzo_hetero(m, atoms, nb);
    }
    None
}

fn frag_of(m: &Mol, atoms: &[usize]) -> Frag {
    let mut f = Frag::default();
    let idx: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    for &a in atoms {
        f.add_atom(BAtom::new(m.el(a)));
    }
    for (a, b) in block_bonds(m, atoms) {
        f.add_bond(idx[&a], idx[&b], 1);
    }
    f
}

/// 小さい環 (独立なものだけ)。
pub fn small_rings(m: &Mol, atoms: &[usize]) -> Vec<Vec<usize>> {
    fusion::rings_of(&frag_of(m, atoms)).into_iter().map(|r| r.into_iter().map(|i| atoms[i]).collect()).collect()
}

/// `1,3-benzothiazole`, `4H-3,1-benzoxazine` の形。
fn benzo_hetero(m: &Mol, atoms: &[usize], nb: usize) -> Option<(String, Vec<Num>)> {
    let rings = small_rings(m, atoms);
    let benz = rings.iter().position(|r| r.len() == 6 && r.iter().all(|&a| m.is_c(a)))?;
    if rings.len() != 2 {
        return None;
    }
    let het = &rings[1 - benz];
    if het.iter().all(|&a| m.is_c(a)) || het.len() < 5 {
        return None;
    }
    // 単環としての名前は、環の中の並びだけで決まる
    let best = best_cycle(m, het);
    let mono = mono_name(m, &best[0], false, false)?;
    let stem = mono.stem.strip_suffix("pyridine").map(|_| "").unwrap_or(&mono.stem);
    if stem.is_empty() {
        return None;
    }
    let f = frag_of(m, atoms);
    let mut cands: Vec<String> = Vec::new();
    for lab in fusion::numberings(&f, true).ok()? {
        let mut h: Vec<(usize, Loc)> = Vec::new();
        for (i, &a) in atoms.iter().enumerate() {
            if !m.is_c(a) {
                h.push((a_rank(m.el(a)), Loc::parse(&lab[i])?));
            }
        }
        h.sort();
        let locs: Vec<String> = h.iter().map(|x| x.1.to_string()).collect();
        let o = if stem.starts_with(['a', 'i', 'o', 'e']) { "benz" } else { "benzo" };
        let c = format!("{}-{o}{stem}", locs.join(","));
        if !cands.contains(&c) {
            cands.push(c);
        }
    }
    cands.sort_by_key(|c| {
        let l: Vec<Loc> = c.split('-').next().unwrap().split(',').filter_map(Loc::parse).collect();
        let mut s = l.clone();
        s.sort();
        (s, l)
    });
    for c in cands {
        if let Some(t) = template(&c) {
            let e = embed(m, atoms, nb, &t);
            if !e.is_empty() {
                return Some((c, e));
            }
        }
    }
    None
}

/// 縮合命名の部品。
#[derive(Clone)]
struct Part {
    /// 基本成分としての綴り (`[1,3]thiazole`)
    base: String,
    /// 付加成分としての綴り (`[1,3]thiazolo`)
    pre: String,
    atoms: BTreeSet<usize>,
    nums: Vec<Num>,
    rings: usize,
    /// 接頭語のロカントを省く (benzo, cyclopenta)
    plain: bool,
}

impl Part {
    /// ベンゼン環と複素単環をまとめた成分 (`[1]benzofuran`, `benzimidazole`)。
    fn is_benzo(&self) -> bool {
        self.rings == 2 && (self.base.contains("]benz") || self.base.starts_with("benz"))
    }
}

fn prefix_of(base: &str) -> String {
    let k = base.find(|c: char| c.is_ascii_alphabetic()).unwrap_or(0);
    let k = if base.starts_with('[') { base.find(']').map_or(0, |i| i + 1) } else { k };
    let (h, b) = base.split_at(k);
    let p = match b {
        "benzene" => "benzo".to_string(),
        "naphthalene" => "naphtho".into(),
        "anthracene" => "anthra".into(),
        "phenanthrene" => "phenanthro".into(),
        "furan" => "furo".into(),
        "thiophene" => "thieno".into(),
        "imidazole" => "imidazo".into(),
        "pyridine" => "pyrido".into(),
        "pyrimidine" => "pyrimido".into(),
        "pyrazine" => "pyrazino".into(),
        "pyridazine" => "pyridazino".into(),
        "benzofuran" => "benzofuro".into(),
        "benzothiophene" => "benzothieno".into(),
        _ => format!("{}o", b.strip_suffix('e').unwrap_or(b)),
    };
    format!("{h}{p}")
}

pub fn bracketed(name: &str) -> String {
    // `1,3-benzothiazole` → `[1,3]benzothiazole`
    if name.starts_with(|c: char| c.is_ascii_digit()) {
        if let Some((l, r)) = name.split_once('-') {
            return format!("[{l}]{r}");
        }
    }
    name.to_string()
}

/// 環ごとの、辺を共有する (原子を 2 つ以上共有する) 環。
fn touching(rings: &[Vec<usize>]) -> Vec<u32> {
    rings.iter().map(|r| (0..rings.len()).filter(|&j| r.iter().filter(|a| rings[j].contains(a)).count() >= 2).fold(0, |t, j| t | 1 << j)).collect()
}

struct Ctx<'a> {
    m: &'a Mol,
    rings: Vec<Vec<usize>>,
    /// 環ごとの、辺を共有する環
    touch: Vec<u32>,
    /// [`Ctx::atoms`] の結果
    sets: RefCell<HashMap<u32, Rc<BTreeSet<usize>>>>,
    parts: HashMap<u32, Option<Part>>,
    /// [`Ctx::make_part`] の結果
    made: RefCell<HashMap<u32, Option<Part>>>,
    /// 保持名をもつ多環の成分 (naphthalene, quinoline, indene, ...) に入るベンゼン環 → その成分
    kept: Option<Vec<(usize, u32)>>,
}

impl Ctx<'_> {
    fn atoms(&self, mask: u32) -> Rc<BTreeSet<usize>> {
        self.sets.borrow_mut().entry(mask).or_insert_with(|| Rc::new((0..self.rings.len()).filter(|i| mask >> i & 1 == 1).flat_map(|i| self.rings[i].iter().copied()).collect())).clone()
    }

    fn adjacent(&self, i: usize, j: usize) -> bool {
        self.touch[i] >> j & 1 == 1
    }

    fn connected(&self, mask: u32) -> bool {
        let Some(s) = (0..32).find(|i| mask >> i & 1 == 1) else { return false };
        self.grow(1 << s, mask) == mask
    }

    /// `seed` から `within` の中で辺を共有してつながる環。
    fn grow(&self, seed: u32, within: u32) -> u32 {
        let mut cur = seed & within;
        loop {
            let next = self.touch.iter().enumerate().filter(|(i, _)| cur >> i & 1 == 1).fold(cur, |n, (_, t)| n | t & within);
            if next == cur {
                return cur;
            }
            cur = next;
        }
    }

    fn part(&mut self, mask: u32) -> Option<Part> {
        if let Some(p) = self.parts.get(&mask) {
            return p.clone();
        }
        let mut p = self.make_part(mask);
        if p.as_ref().is_some_and(|p| p.is_benzo()) && !self.isolated(mask) {
            p = None;
        }
        self.parts.insert(mask, p.clone());
        p
    }

    /// benzo 複素環 `mask` のベンゼン環が、ほかの保持名の成分に入っていないこと (P-25.2.2.4, P-25.3.5):
    /// `naphtho[2,3-b]thiophene` であって `benzo[f][1]benzothiophene` ではない。
    fn isolated(&mut self, mask: u32) -> bool {
        self.isolated_in(mask, u32::MAX)
    }

    /// 付加成分: 基本成分などを除いた残りの環 `group` の中だけで [`Ctx::isolated`] を見る
    /// (`[1,2]benzoxazolo[6,5-g]quinoline`, P-25.3.5.2)。
    fn part_in(&mut self, mask: u32, group: u32) -> Option<Part> {
        if let Some(p) = self.part(mask) {
            return Some(p);
        }
        self.make_part(mask).filter(|p| p.is_benzo() && self.isolated_in(mask, group))
    }

    fn isolated_in(&mut self, mask: u32, group: u32) -> bool {
        if self.kept.is_none() {
            let benzene: Vec<usize> = (0..self.rings.len()).filter(|&i| self.rings[i].len() == 6 && self.rings[i].iter().all(|&a| self.m.is_c(a))).collect();
            let mut v = Vec::new();
            for g in 1u32..1 << self.rings.len() {
                if g.count_ones() < 2 || benzene.iter().all(|i| g >> i & 1 == 0) || !self.connected(g) {
                    continue;
                }
                if self.make_part(g).is_some_and(|p| !p.is_benzo()) {
                    v.extend(benzene.iter().filter(|&&i| g >> i & 1 == 1).map(|&i| (i, g)));
                }
            }
            self.kept = Some(v);
        }
        // 複素環まで含む成分 (phenoxazine など) は妨げない
        self.kept.as_ref().unwrap().iter().all(|&(i, g)| mask >> i & 1 == 0 || g & mask == mask || g & group != g)
    }

    fn make_part(&self, mask: u32) -> Option<Part> {
        if let Some(p) = self.made.borrow().get(&mask) {
            return p.clone();
        }
        let p = self.new_part(mask);
        self.made.borrow_mut().insert(mask, p.clone());
        p
    }

    fn new_part(&self, mask: u32) -> Option<Part> {
        let atoms = BTreeSet::clone(&self.atoms(mask));
        let v: Vec<usize> = atoms.iter().copied().collect();
        if mask.count_ones() == 1 {
            let i = mask.trailing_zeros() as usize;
            let cyc = &self.rings[i];
            let best = best_cycle(self.m, cyc);
            let nums: Vec<Num> = best.iter().map(|o| o.iter().enumerate().map(|(i, &a)| (a, Loc::num(i + 1))).collect()).collect();
            if cyc.iter().all(|&a| self.m.is_c(a)) {
                let (base, pre) = if cyc.len() == 6 { ("benzene".to_string(), "benzo".to_string()) } else {
                    let s = format!("cyclo{}", name2struct::lexicon::stem(cyc.len() as u32));
                    (s.clone(), format!("{s}a"))
                };
                return Some(Part { base, pre, atoms, nums, rings: 1, plain: true });
            }
            let mono = mono_name(self.m, &best[0], false, false)?;
            let base = mono.fused_text();
            let base = if base == "tetrazole" { "tetrazole".to_string() } else { base };
            return Some(Part { pre: prefix_of(&base), base, atoms, nums, rings: 1, plain: false });
        }
        // 部品の結合だけ (部品どうしをまたぐ結合が入ると骨格が合わない)
        let (name, nums) = known(self.m, &v)?;
        let base = bracketed(&name);
        Some(Part { pre: prefix_of(&base), base, atoms, nums, rings: mask.count_ones() as usize, plain: false })
    }
}

pub type PartRank = (bool, usize, std::cmp::Reverse<usize>, std::cmp::Reverse<Vec<usize>>, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, Vec<usize>, std::cmp::Reverse<usize>, (Vec<Loc>, Vec<Loc>), Vec<Loc>);

/// 基本成分としての順位 (小さいほど上位, FR-2.3)。
fn seniority(m: &Mol, p: &Part, rings: &[Vec<usize>]) -> PartRank {
    let het: Vec<usize> = p.atoms.iter().copied().filter(|&a| !m.is_c(a)).collect();
    let has_n = het.iter().any(|&a| m.el(a) == "N");
    let mut ranks: Vec<usize> = het.iter().map(|&a| a_rank(m.el(a))).collect();
    ranks.sort();
    let mut kinds = ranks.clone();
    kinds.dedup();
    // 環の大きさは大きい順に比べる (P-25.3.1.3 (d)): `[1]benzopyran` (6,6) は `[1]benzofuran` (6,5) より上位
    let mut largest: Vec<usize> = rings.iter().filter(|r| r.iter().all(|a| p.atoms.contains(a))).map(|r| r.len()).collect();
    largest.sort_by(|a, b| b.cmp(a));
    // 全体のロカント、次に元素の順に並べたロカント ((h), (i)): `[1,2,3]oxathiazole` は `[1,3,2]oxathiazole` より上位
    let mut locs = p
        .nums
        .iter()
        .map(|n| {
            let mut v: Vec<Loc> = het.iter().map(|a| n[a].clone()).collect();
            v.sort();
            let mut w: Vec<(usize, Loc)> = het.iter().map(|&a| (a_rank(m.el(a)), n[&a].clone())).collect();
            w.sort();
            (v, w.into_iter().map(|x| x.1).collect::<Vec<Loc>>())
        })
        .min()
        .unwrap_or_default();
    locs.0.truncate(8);
    locs.1.truncate(8);
    // 横一列の環の数 (P-25.3.1.3 (g))、縮合位置の炭素のロカント (同 (j))
    let own: Vec<Vec<usize>> = rings.iter().filter(|r| r.iter().all(|a| p.atoms.contains(a))).cloned().collect();
    let long = if own.len() > 2 { row(m, &own) } else { own.len() };
    let on = |a: usize| own.iter().filter(|r| r.contains(&a)).count() > 1;
    let edge: Vec<Loc> = p.nums.iter().map(|n| { let mut v: Vec<Loc> = p.atoms.iter().filter(|&&a| m.is_c(a) && on(a)).map(|a| n[a].clone()).collect(); v.sort(); v }).min().unwrap_or_default();
    use std::cmp::Reverse as R;
    (!has_n, if has_n { 0 } else { ranks.first().copied().unwrap_or(99) }, R(p.rings), R(largest), R(het.len()), R(kinds.len()), ranks, R(long), locs, edge)
}

/// 周囲の結合を a, b, c... の順に。
fn periphery(m: &Mol, part: &Part, num: &Num, rings: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let inner: Vec<&Vec<usize>> = rings.iter().filter(|r| r.iter().all(|a| part.atoms.contains(a))).collect();
    let count = |a: usize, b: usize| {
        inner.iter().filter(|r| (0..r.len()).any(|i| { let (x, y) = (r[i], r[(i + 1) % r.len()]); (x, y) == (a, b) || (y, x) == (a, b) })).count()
    };
    let at = |l: &str| num.iter().find(|x| x.1.to_string() == l).map(|x| *x.0);
    let (Some(s), Some(t)) = (at("1"), at("2")) else { return vec![] };
    if m.order(s, t) == 0 {
        return vec![];
    }
    let mut out = vec![(s, t)];
    let (mut prev, mut cur) = (s, t);
    while cur != s && out.len() <= part.atoms.len() {
        let Some(&(nx, _)) = m.adj[cur].iter().find(|x| x.0 != prev && part.atoms.contains(&x.0) && count(cur, x.0) == 1) else { break };
        out.push((cur, nx));
        prev = cur;
        cur = nx;
    }
    out
}

/// 付加成分 `att` の側のロカント (共有する原子の並びに沿って、最も低いもの)。
fn att_locs(att: &Part, path: &[usize], primes: u8) -> Option<(Vec<Loc>, String)> {
    let v = att.nums.iter().map(|n| path.iter().map(|a| n[a].primed(primes)).collect::<Vec<Loc>>()).min_by_key(|v| {
        let c = cited(v);
        let mut s = c.clone();
        s.sort();
        (s, c, v.clone())
    })?;
    let t = crate::loc::join(&cited(&v));
    Some((v, t))
}

/// 名前に書くロカント: 両端の間の縮合炭素 (`8a`) は書かない (P-25.3.8.4 `naphtho[2,1,8-def]quinoline`)。
/// 端の縮合炭素は書く (`naphtho[1,8a-b]azirine`)。
fn cited(v: &[Loc]) -> Vec<Loc> {
    v.iter().enumerate().filter(|&(i, l)| i == 0 || i + 1 == v.len() || l.s.is_empty()).map(|x| x.1.clone()).collect()
}

/// 高次の成分 1 つ。
struct Higher {
    /// 親の側のロカント (昇順)
    locs: Vec<Loc>,
    /// さらに高次の成分の綴り
    head: String,
    pre: String,
    /// 自分の側のロカント (省くときは空)
    own: String,
    parent: String,
}

impl Higher {
    fn text(&self) -> String {
        let sep = if self.own.is_empty() { "" } else { ":" };
        format!("{}{}[{}{sep}{}]", self.head, self.pre, self.own, self.parent)
    }
}

/// 同じ付加成分の個数 (`heptabenzo[a,d,g,j,m,p,s][21]annulene`)。
fn times(n: usize, simple: bool) -> Option<&'static str> {
    let t = if simple { ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"] } else { ["bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis", "decakis"] };
    t.get(n.checked_sub(2)?).copied()
}

/// 同じ成分に付く高次の成分をアルファベット順に並べ、同じものはまとめる (P-25.3.6.1:
/// `dibenzo[4,5:6,7]cycloocta`, `dithieno[2',3':3,4;2'',3'':6,7]cyclohepta`)。親の側のロカントと綴り。
fn join_higher(mut v: Vec<Higher>) -> Option<(Vec<Vec<Loc>>, String)> {
    v.sort_by_cached_key(|h| (alpha(&h.text()), digits(&h.head), digits(&h.pre), h.locs.clone(), h.text()));
    let mut out = String::new();
    let mut i = 0;
    while i < v.len() {
        let j = (i + 1..v.len()).find(|&j| v[j].pre != v[i].pre || !v[j].head.is_empty() || !v[i].head.is_empty()).unwrap_or(v.len());
        if j - i == 1 {
            out.push_str(&v[i].text());
        } else {
            let simple = v[i].pre.starts_with(|c: char| c.is_ascii_alphabetic()) && !v[i].pre.starts_with("cyclo");
            let m = times(j - i, simple)?;
            let (l, r) = if simple { ("", "") } else { ("(", ")") };
            let sets: Vec<String> = v[i..j]
                .iter()
                .enumerate()
                .map(|(k, h)| {
                    if h.own.is_empty() {
                        return h.parent.clone();
                    }
                    // 2 つ目以降の同じ成分はプライムを足す
                    let own: Vec<String> = h.own.split(',').map(|s| format!("{s}{}", "'".repeat(k))).collect();
                    format!("{}:{}", own.join(","), h.parent)
                })
                .collect();
            let sep = if v[i].own.is_empty() { ":" } else { ";" };
            out.push_str(&format!("{m}{l}{}{r}[{}]", v[i].pre, sets.join(sep)));
        }
        i = j;
    }
    Some((v.iter().map(|h| h.locs.clone()).collect(), out))
}

/// 番号 `num` をもつ成分 `parent` に縮合している高次の成分 `group` の綴り (`pyrido[1',2':1,2]`)。
fn higher(cx: &mut Ctx, group: u32, parent: &Part, num: &Num, primes: u8) -> Option<Higher> {
    let choices = first_order(cx, group, &parent.atoms)?;
    let several = choices.len() > 1;
    type Key = (Vec<Loc>, Vec<Loc>, Vec<Loc>, Vec<PartRank>, (Vec<Vec<Loc>>, String));
    let mut found: Option<(Key, Higher)> = None;
    for (first, rest) in choices {
        // 共有する原子を親の番号の順に
        let shared: Vec<usize> = first.atoms.iter().copied().filter(|a| parent.atoms.contains(a)).collect();
        // 親の側を昇順に書き、付加成分の側をそれに合わせる: `furo[3',2':4,5]indeno[2,1-b]pyridine` (P-25.3.5.4)
        type Best = (Vec<Loc>, Vec<Loc>, Vec<Loc>, (String, String), Vec<usize>);
        let mut best: Option<Best> = None;
        let mut ways = paths(cx.m, &shared);
        // anthracene は番号が周囲の順でない: まわる向きに書く (`[6',5',4':10,5,6]anthra`, P-25.5)
        if parent.base == "anthracene" {
            let per = periphery(cx.m, parent, num, &cx.rings);
            if ways.iter().any(|p| per.contains(&(p[0], p[1]))) {
                ways.retain(|p| per.contains(&(p[0], p[1])));
            }
        }
        for p in ways {
            let pl: Vec<Loc> = p.iter().map(|a| num[a].clone()).collect();
            let ptxt = crate::loc::join(&cited(&pl));
            let (al, at) = att_locs(&first, &p, primes)?;
            let txt = (if first.plain && shared.len() < 4 && rest.is_empty() { String::new() } else { at }, ptxt);
            let mut sp = cited(&pl);
            sp.sort();
            if best.as_ref().is_none_or(|b| (&sp, &pl, &al) < (&b.0, &b.2, &b.1)) {
                best = Some((sp, al, pl, txt, p));
            }
        }
        let (l, at, pl, txt, path) = best?;
        // さらに高次の成分は、上で選んだロカントになる番号付けの中で、位置が低いもの
        let mut opts: Vec<(Vec<Vec<Loc>>, String)> = Vec::new();
        for n in &first.nums {
            let n: Num = n.iter().map(|(a, l)| (*a, l.primed(primes))).collect();
            if path.iter().map(|a| &n[a]).ne(at.iter()) {
                continue;
            }
            let hs = rest.iter().map(|&g| higher(cx, g, &first, &n, primes + 1)).collect::<Option<Vec<_>>>()?;
            opts.push(join_higher(hs)?);
        }
        let head = opts.into_iter().min()?;
        let ranks = if several { outer(cx, &first, &rest)? } else { vec![] };
        let key = (l.clone(), pl, cited(&at), ranks, head.clone());
        if found.as_ref().is_none_or(|f| key < f.0) {
            found = Some((key, Higher { locs: l, head: head.1, pre: first.pre.clone(), own: txt.0, parent: txt.1 }));
        }
    }
    found.map(|f| f.1)
}

/// 共有する原子を一列に並べる (両方の向き)。
fn paths(m: &Mol, shared: &[usize]) -> Vec<Vec<usize>> {
    let ends: Vec<usize> = shared.iter().copied().filter(|&a| m.adj[a].iter().filter(|x| shared.contains(&x.0)).count() == 1).collect();
    let mut out = Vec::new();
    for s in ends {
        let mut p = vec![s];
        while let Some(&(v, _)) = m.adj[*p.last().unwrap()].iter().find(|x| shared.contains(&x.0) && !p.contains(&x.0)) {
            p.push(v);
        }
        if p.len() == shared.len() {
            out.push(p);
        }
    }
    out
}

/// 親に直接つく成分と、それに付く残りの集まりの候補。
type Choices = Vec<(Part, Vec<u32>)>;

/// 環の集まり `group` のうち、`parent` に直接つく成分と、それに付く残りの集まり。
/// 環系の上位のもの、次に `parent` との縮合位置のロカントの組が低いもの (P-25.3.4.2.2 (a), (b))。同順位はすべて返す。
fn first_order(cx: &mut Ctx, group: u32, parent: &BTreeSet<usize>) -> Option<Choices> {
    if let Some(p) = cx.part_in(group, group) {
        return Some(vec![(p, vec![])]);
    }
    let mut subs: Vec<u32> = (1..=group).filter(|s| s & group == *s && *s != group).collect();
    subs.sort_by_key(|s| std::cmp::Reverse(s.count_ones()));
    let mut best: Option<(PartRank, Vec<Loc>)> = None;
    let mut out: Choices = Vec::new();
    for s in subs {
        if !cx.connected(s) {
            continue;
        }
        if cx.atoms(s).iter().filter(|a| parent.contains(a)).count() < 2 {
            continue;
        }
        let mut left = group & !s;
        let mut gs = Vec::new();
        let mut ok = true;
        while left != 0 {
            let g = cx.grow(1 << left.trailing_zeros(), left);
            // 残りは親に触れない
            if cx.atoms(g).iter().filter(|a| parent.contains(a)).count() >= 2 {
                ok = false;
                break;
            }
            gs.push(g);
            left &= !g;
        }
        if !ok {
            continue;
        }
        if let Some(p) = cx.part_in(s, group) {
            // benzo 複素環は、同じ複素環に benzo がもう 1 つ付くときは使わない: `dibenzo[2,3:6,7]oxepino` (P-25.3.5, P-25.3.6.1)
            if p.rings == 2 && p.pre.contains("]benz") {
                let hetero = (0..cx.rings.len()).find(|&i| s >> i & 1 == 1 && cx.rings[i].iter().any(|&a| !cx.m.is_c(a)));
                let benzo = |g: u32| {
                    let i = g.trailing_zeros() as usize;
                    g.count_ones() == 1 && cx.rings[i].len() == 6 && cx.rings[i].iter().all(|&a| cx.m.is_c(a)) && hetero.is_some_and(|h| cx.adjacent(h, i))
                };
                if gs.iter().any(|&g| benzo(g)) && hetero.is_some_and(|h| cx.rings[h].iter().filter(|a| parent.contains(a)).count() >= 2) {
                    continue;
                }
            }
            let shared: Vec<usize> = p.atoms.iter().copied().filter(|a| parent.contains(a)).collect();
            let Some(path) = paths(cx.m, &shared).into_iter().next() else { continue };
            let set = |n: &Num| {
                let mut v = cited(&path.iter().map(|a| n[a].clone()).collect::<Vec<_>>());
                v.sort();
                v
            };
            let k = (seniority(cx.m, &p, &cx.rings), p.nums.iter().map(set).min().unwrap_or_default());
            match best.as_ref().map(|b| k.cmp(b)) {
                Some(std::cmp::Ordering::Greater) => continue,
                Some(std::cmp::Ordering::Equal) => {}
                _ => {
                    out.clear();
                    best = Some(k);
                }
            }
            out.push((p, gs));
        }
    }
    (!out.is_empty()).then_some(out)
}

/// `first` に付く高次の成分の順位 (P-25.3.4.2.2: 外へ順に比べる)。
fn outer(cx: &mut Ctx, first: &Part, rest: &[u32]) -> Option<Vec<PartRank>> {
    let mut v = Vec::new();
    for &g in rest {
        let c = first_order(cx, g, &first.atoms)?;
        v.push(seniority(cx.m, &c[0].0, &cx.rings));
    }
    v.sort();
    Some(v)
}

fn alpha(s: &str) -> String {
    s.chars().filter(|c| c.is_ascii_alphabetic()).collect()
}

/// 綴りの中の番号 (アルファベット順で同じ成分の順, P-25.3.4.2.3.3, P-25.3.4.2.3.4)。
fn digits(s: &str) -> Vec<u32> {
    s.split(|c: char| !c.is_ascii_digit()).filter_map(|x| x.parse().ok()).collect()
}

/// 縮合環系の名前の候補と番号付け (よいものから 1 つ)。
pub fn names(m: &Mol, atoms: &[usize]) -> Vec<(String, Vec<Num>)> {
    let bonds = block_bonds(m, atoms);
    let nb = bonds.len();
    // porphyrin は縮合環ではない (内側の環がピロールと 3 原子を共有する) が、保持名がある
    if atoms.len() == 24 && nb == 28 && atoms.iter().filter(|&&a| m.is_c(a)).count() == 20 {
        if let Some(x) = known(m, atoms) {
            return vec![x];
        }
    }
    let rings = small_rings(m, atoms);
    if rings.len() != nb + 1 - atoms.len() || rings.len() > 12 {
        return vec![];
    }
    // オルト縮合・オルトペリ縮合だけ: 2 つの環が共有するのは結合 1 本まで
    for i in 0..rings.len() {
        for j in 0..i {
            let sh: Vec<usize> = rings[i].iter().copied().filter(|a| rings[j].contains(a)).collect();
            if sh.len() > 2 || sh.len() == 1 && rings.len() == 2 || sh.len() == 2 && m.order(sh[0], sh[1]) == 0 {
                return vec![];
            }
        }
    }
    if rings.iter().filter(|r| r.len() >= 5).count() < 2 {
        return vec![];
    }
    // 3 つ以上の環が 1 本の結合を共有する系 (プロペラン) は縮合環ではない
    if bonds.iter().any(|&(a, b)| rings.iter().filter(|r| r.contains(&a) && r.contains(&b)).count() > 2) {
        return vec![];
    }
    // 結合が 3 つ以上の環に入る、原子が 4 つ以上の環に入るものは平面の縮合環でない
    if atoms.iter().any(|a| rings.iter().filter(|r| r.contains(a)).count() > 3) {
        return vec![];
    }
    if let Some(x) = known(m, atoms) {
        return vec![x];
    }
    // `as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine`: 斜体の接頭辞の前にハイフン
    let hyphen = |n: String| n.replace("]s-indacen", "]-s-indacen").replace("]as-indacen", "]-as-indacen");
    build(m, atoms, rings, nb, None).into_iter().map(|(n, v)| (hyphen(n), v)).collect()
}

/// 縮合環系どうしの順位 (P-44.2.2.2.3): 環の大きさ、横一列の環の数、縮合の記号の文字と数字、基本成分。
pub type FusedRank = (Vec<std::cmp::Reverse<usize>>, std::cmp::Reverse<usize>, Vec<char>, Vec<usize>, Option<PartRank>);

pub fn rank(m: &Mol, atoms: &[usize]) -> FusedRank {
    use std::cmp::Reverse as R;
    let rings = small_rings(m, atoms);
    let mut sizes: Vec<R<usize>> = rings.iter().map(|r| R(r.len())).collect();
    sizes.sort();
    let row = R(row(m, &rings));
    // 保持名の環系も、縮合名にしたときの記号で比べる (`quinoline` = benzo[b]pyridine)
    let mut base = None;
    let nb = block_bonds(m, atoms).len();
    let text = if rings.len() <= 12 && rings.len() == nb + 1 - atoms.len() {
        build(m, atoms, rings, nb, Some(&mut base)).into_iter().next().map(|x| x.0).unwrap_or_default()
    } else {
        String::new()
    };
    let (mut letters, mut numbers) = (Vec::new(), Vec::new());
    for d in text.split('[').skip(1).filter_map(|x| x.split(']').next()) {
        if d.chars().any(|c| c.is_ascii_lowercase()) {
            letters.extend(d.chars().filter(|c| c.is_ascii_lowercase()));
        }
        if d.contains([':', '-']) {
            numbers.extend(d.split(|c: char| !c.is_ascii_digit()).filter_map(|x| x.parse::<usize>().ok()));
        }
    }
    letters.sort();
    (sizes, row, letters, numbers, base)
}

/// 横一列に並ぶ環の数。列は、環の最も離れた 2 本の結合を通る (P-25.3.1.3 (b), FR-5.1)。
fn row(m: &Mol, rings: &[Vec<usize>]) -> usize {
    let bond = |i: usize, k: usize| {
        let r = &rings[i];
        let (a, b) = (r[k % r.len()], r[(k + 1) % r.len()]);
        (a.min(b), a.max(b))
    };
    let next = |i: usize, b: (usize, usize)| (0..rings.len()).filter(|&j| j != i).find_map(|j| (0..rings[j].len()).find(|&k| bond(j, k) == b).map(|k| (j, k)));
    let mut best = 1;
    for i in 0..rings.len() {
        for k in 0..rings[i].len() {
            if m.order(bond(i, k).0, bond(i, k).1) == 0 {
                return 1;
            }
            // 環 i を結合 k から出て、向かいの結合から次へ進む
            let mut stack = vec![(i, k, vec![i])];
            while let Some((c, out, seen)) = stack.pop() {
                best = best.max(seen.len());
                let Some((j, e)) = next(c, bond(c, out)).filter(|x| !seen.contains(&x.0)) else { continue };
                let n = rings[j].len();
                let went: Vec<usize> = seen.iter().copied().chain([j]).collect();
                best = best.max(went.len());
                for d in BTreeSet::from([n / 2, n - n / 2]) {
                    stack.push((j, (e + d) % n, went.clone()));
                }
            }
        }
    }
    best
}

/// 縮合名を成分から組み立てる。`only`: 番号付けを作らず名前だけを返し、基本成分の順位を入れる。
fn build(m: &Mol, atoms: &[usize], rings: Vec<Vec<usize>>, nb: usize, mut only: Option<&mut Option<PartRank>>) -> Vec<(String, Vec<Num>)> {
    let full: u32 = (1 << rings.len()) - 1;
    let mut cx = Ctx { m, touch: touching(&rings), rings: rings.clone(), sets: RefCell::default(), parts: HashMap::new(), made: RefCell::default(), kept: None };
    let mut bases: Vec<Part> = Vec::new();
    let mut masks: HashMap<BTreeSet<usize>, u32> = HashMap::new();
    // ベンゼン環がほかの保持名の成分にも入る benzo 複素環: ほかの複素環で名前ができないときだけ使う
    // (`furo[4,3,2-de]indeno[4,5-h][2]benzopyran`)
    let mut spare: Vec<Part> = Vec::new();
    for mask in 1..full {
        if cx.connected(mask) {
            if let Some(p) = cx.part(mask) {
                masks.insert(p.atoms.clone(), mask);
                bases.push(p);
            } else if let Some(p) = cx.make_part(mask) {
                masks.insert(p.atoms.clone(), mask);
                spare.push(p);
            }
        }
    }
    // `dibenzo[b,f][1,4]oxazepine`, `benzo[g]pyrido[2,1-d][1,5]oxazocine`: 7 員環以上では、benzo 複素環を
    // 基本成分にした `benzo[b][1,4]benzoxazepine` の番号付けが PubChem と規則とで違うので後に回す
    let ambiguous = |p: &Part| {
        p.rings == 2 && p.base.contains("]benz") && rings.iter().any(|r| {
            let on = |q: &Vec<usize>| q.iter().all(|a| p.atoms.contains(a));
            // 5, 6 員環では、同じ複素環に独立なベンゼン環がもう 1 つ付くとき: `dibenzo[b,d]furan`,
            // `6H-dibenzo[b,d]pyran` (倍数接頭語を使える名前を優先する, P-25.3.5, P-25.3.6.1)
            let alone = |q: &Vec<usize>| rings.iter().all(|t| t == q || t == r || !t.iter().any(|a| q.contains(a)));
            r.iter().any(|&a| !m.is_c(a)) && on(r) && (r.len() >= 8 || rings.iter().any(|q| {
                q.len() == 6 && !on(q) && q.iter().all(|&a| m.is_c(a)) && q.iter().filter(|a| r.contains(a)).count() == 2 && (r.len() >= 7 || alone(q))
            }))
        })
    };
    // 複素環のある成分は、炭素環より必ず先 (P-25.3.1.3)
    let level = |p: &Part, spare: bool| if p.atoms.iter().all(|&a| m.is_c(a)) { 3 } else if spare { 2 } else { usize::from(ambiguous(p)) };
    bases.sort_by_cached_key(|p| (level(p, false), seniority(m, p, &rings)));
    let (mut tried, mut tied) = (0, 0);
    // 同じ基本成分が 2 つ以上、1 つの成分に付くとき (`benzo[1,2-b:4,5-b']difuran`)
    let parts: Vec<(u32, Part)> = bases.iter().map(|p| (masks[&p.atoms], p.clone())).collect();
    // 複素環があれば、ベンゼンは基本成分にならない (P-25.3.1.3)。多重母体の中央の成分にはなる
    if atoms.iter().any(|&a| !m.is_c(a)) {
        bases.retain(|p| p.rings > 1 || p.atoms.iter().any(|&a| !m.is_c(a)));
    }
    let extra: BTreeSet<BTreeSet<usize>> = spare.iter().map(|p| p.atoms.clone()).collect();
    bases.extend(spare);
    bases.sort_by_cached_key(|p| (level(p, extra.contains(&p.atoms)), seniority(m, p, &rings)));
    // 同順位の基本成分が 2 つ以上あれば、位置を P-25.3.4.2.1 と縮合の記号の低さ (P-25.3.4.2.4) で決める:
    // `thieno[3,4-b]thiophene` (`thieno[2,3-c]thiophene` でない)
    let outside = |cx: &Ctx, bm: u32| {
        let mut left = full & !bm;
        let mut groups = Vec::new();
        while left != 0 {
            let g = cx.grow(1 << left.trailing_zeros(), left);
            groups.push(g);
            left &= !g;
        }
        groups
    };
    let ranks: Vec<_> = bases.iter().map(|p| (level(p, extra.contains(&p.atoms)), seniority(m, p, &rings))).collect();
    let mut i = 0;
    while i < bases.len() {
        let j = (i..bases.len()).find(|&j| ranks[j] != ranks[i]).unwrap_or(bases.len());
        if (2..=24).contains(&(j - i)) && tied < 24 {
            tied += j - i;
            bases[i..j].sort_by_cached_key(|p| {
                let groups = outside(&cx, masks[&p.atoms]);
                let k = fuse_name(&mut cx, p, &groups).map(|x| x.0);
                (k.is_none(), k)
            });
        }
        i = j;
    }
    for base in bases {
        let bm = masks[&base.atoms];
        // benzo 複素環は、多重母体名を妨げるなら 1 つの成分としない (P-25.3.5.3)
        let hetero = parts.iter().find(|(k, p)| base.base.contains("]benz") && p.rings == 1 && k & bm == *k && p.atoms.iter().any(|&a| !m.is_c(a)));
        for b in [Some(&base), hetero.map(|x| &x.1)].into_iter().flatten() {
            if let Some(name) = multiparent(&mut cx, &parts, &b.base, full) {
                if let Some(o) = only.as_deref_mut() {
                    *o = Some(seniority(m, b, &rings));
                    return vec![(name, vec![])];
                }
                if let Some(t) = template(&name) {
                    let e = embed(m, atoms, nb, &t);
                    if !e.is_empty() {
                        return vec![(name, e)];
                    }
                }
            }
        }
        let groups = outside(&cx, bm);
        let Some((_, name)) = fuse_name(&mut cx, &base, &groups) else { continue };
        if let Some(o) = only.as_deref_mut() {
            *o = Some(seniority(m, &base, &rings));
            return vec![(name, vec![])];
        }
        tried += 1;
        if let Some(t) = template(&name) {
            let e = embed(m, atoms, nb, &t);
            if !e.is_empty() {
                return vec![(name, e)];
            }
        }
        if tried > 12 {
            break;
        }
    }
    vec![]
}

/// 多重母体名 (P-25.3.7)。`base` という成分を 2 つ以上、1 つの成分 (interparent component) に付ける。
/// 残りの環は、その成分に付く高次の成分か、母体の 1 つに付く成分 (P-25.3.7.2)。
fn multiparent(cx: &mut Ctx, parts: &[(u32, Part)], base: &str, full: u32) -> Option<String> {
    /// 母体 1 つの番号付け: 間の成分と共有する結合、その順の原子、付加成分
    #[derive(Clone)]
    struct Way {
        es: Vec<usize>,
        path: Vec<usize>,
        att: Vec<Attached>,
        all: Vec<usize>,
    }
    let m = cx.m;
    let same: Vec<&(u32, Part)> = parts.iter().filter(|(_, p)| p.base == base).collect();
    if same.len() < 2 || same.len() > 12 || base == "benzene" {
        return None;
    }
    let rings = cx.rings.clone();
    type Key = (std::cmp::Reverse<usize>, bool, usize, usize, Vec<(usize, usize)>, Vec<usize>, Vec<Loc>, Vec<Loc>, String);
    let mut best: Option<(Key, String)> = None;
    for set in 1u32..1 << same.len() {
        let k = set.count_ones() as usize;
        if !(2..=4).contains(&k) {
            continue;
        }
        let ps: Vec<&(u32, Part)> = (0..same.len()).filter(|i| set >> i & 1 == 1).map(|i| same[i]).collect();
        // 結合を共有しないこと (`cyclopenta[1,2-b:5,1-b']bis([1,4]oxathiine)` は原子を 1 つ共有する)
        if ps.iter().enumerate().any(|(i, a)| ps[..i].iter().any(|b| a.1.atoms.intersection(&b.1.atoms).count() > 1)) {
            continue;
        }
        let left = full & !ps.iter().fold(0, |x, p| x | p.0);
        for (xm, x) in parts.iter().filter(|(k, _)| k & !left == 0) {
            if ps.iter().any(|p| p.1.atoms.intersection(&x.atoms).count() < 2) {
                continue;
            }
            // 残りの環の集まりは、間の成分か母体の 1 つだけに付く
            let mut rest = left & !xm;
            let mut higher_groups = Vec::new();
            let mut on: Vec<Vec<Choices>> = vec![vec![]; k];
            let mut ok = true;
            while rest != 0 && ok {
                let g = cx.grow(1 << rest.trailing_zeros(), rest);
                rest &= !g;
                let at = cx.atoms(g);
                let hit: Vec<usize> = (0..k).filter(|&i| ps[i].1.atoms.intersection(&at).count() >= 2).collect();
                match (at.intersection(&x.atoms).count() >= 2, hit.as_slice()) {
                    (true, []) => higher_groups.push(g),
                    (false, &[i]) => match first_order(cx, g, &ps[i].1.atoms) {
                        Some(f) => on[i].push(f),
                        None => ok = false,
                    },
                    _ => ok = false,
                }
            }
            if !ok {
                continue;
            }
            let mut ways: Vec<Vec<Way>> = Vec::new();
            for ((_, p), firsts) in ps.iter().zip(&on) {
                let shared: Vec<usize> = p.atoms.intersection(&x.atoms).copied().collect();
                let mut v: Vec<Way> = Vec::new();
                for num in &p.nums {
                    let per = periphery(m, p, num, &rings);
                    let Some((es, path)) = edges(&per, &shared) else { continue };
                    let Some(att) = firsts.iter().map(|c| attach(cx, c, &per, &p.atoms)).collect::<Option<Vec<_>>>() else { continue };
                    let mut all: Vec<usize> = es.iter().copied().chain(att.iter().flat_map(|a| a.letters.iter().copied())).collect();
                    all.sort();
                    v.push(Way { es, path, att, all });
                }
                // 文字は全体で低く、次に間の成分に付く文字を低く
                let Some(low) = v.iter().map(|w| (w.all.clone(), w.es.clone())).min() else { break };
                v.retain(|w| (&w.all, &w.es) == (&low.0, &low.1));
                let mut seen: Vec<(Vec<usize>, String)> = Vec::new();
                v.retain(|w| {
                    let k = (w.path.clone(), attached_text(w.att.clone()).unwrap_or_default());
                    let new = !seen.contains(&k);
                    if new {
                        seen.push(k);
                    }
                    new
                });
                ways.push(v);
            }
            if ways.len() != k {
                continue;
            }
            // 母体の順と番号付けの組み合わせ
            let mut picks: Vec<Vec<(usize, usize)>> = vec![vec![]];
            for _ in 0..k {
                picks = picks
                    .iter()
                    .flat_map(|v| {
                        let ways = &ways;
                        (0..k).filter(move |i| v.iter().all(|x| x.0 != *i)).flat_map(move |i| {
                            (0..ways[i].len()).map(move |j| {
                                let mut v = v.clone();
                                v.push((i, j));
                                v
                            })
                        })
                    })
                    .collect();
            }
            for num in &x.nums {
                let head = if higher_groups.is_empty() {
                    String::new()
                } else {
                    let Some(h) = higher_groups.iter().map(|&g| higher(cx, g, x, num, 1)).collect::<Option<Vec<_>>>().and_then(join_higher) else { continue };
                    h.1
                };
                for pick in &picks {
                    let each: Vec<&Way> = pick.iter().map(|&(i, j)| &ways[i][j]).collect();
                    let cites: Vec<Vec<Loc>> = each.iter().map(|w| cited(&w.path.iter().map(|a| num[a].clone()).collect::<Vec<_>>())).collect();
                    let letters: Vec<usize> = each.iter().flat_map(|e| e.es.iter().copied()).collect();
                    let mut low: Vec<(usize, usize)> = each.iter().enumerate().flat_map(|(i, w)| w.all.iter().map(move |&l| (l, i))).collect();
                    low.sort();
                    let locs: Vec<Loc> = cites.iter().flatten().cloned().collect();
                    let mut set: Vec<Loc> = locs.clone();
                    set.sort();
                    let mut key: Key = (std::cmp::Reverse(k), x.pre.contains("]benz"), higher_groups.len(), usize::MAX - x.rings, low, letters, set, locs, String::new());
                    if best.as_ref().is_some_and(|b| key > b.0) {
                        continue;
                    }
                    let att: Vec<Attached> = each
                        .iter()
                        .enumerate()
                        .flat_map(|(i, w)| w.att.iter().cloned().map(move |a| Attached { parent: i, ..a }))
                        .collect();
                    let Some(front) = attached_text(att) else { continue };
                    // 炭素環の単環が母体なら文字は書かない (`benzo[1,2:4,5]di[7]annulene`)。母体に付く成分が
                    // あるときは書く (`tribenzo[c,d',e]benzo[1,2-a:4,5-a']di[7]annulene`)
                    let carbo = ps[0].1.plain;
                    let desc: Option<Vec<String>> = each
                        .iter()
                        .zip(&cites)
                        .enumerate()
                        .map(|(i, (w, c))| {
                            let l = crate::loc::join(c);
                            Some(if carbo && front.is_empty() { l } else { format!("{l}-{}", letter_text(&w.es, i)?) })
                        })
                        .collect();
                    let Some(desc) = desc else { continue };
                    let parent = if carbo { format!("[{}]annulene", ps[0].1.atoms.len()) } else { base.to_string() };
                    // `dibenzimidazole` は dibenz + imidazole とも読めるので `bis(benzimidazole)`
                    let simple = carbo || parent.starts_with(|c: char| c.is_ascii_alphabetic()) && !parent.starts_with("benz");
                    let word = match (k, simple) {
                        (2, true) => format!("di{parent}"),
                        (3, true) => format!("tri{parent}"),
                        (4, true) => format!("tetra{parent}"),
                        (2, false) => format!("bis({parent})"),
                        (3, false) => format!("tris({parent})"),
                        _ => format!("tetrakis({parent})"),
                    };
                    let text = format!("{front}{head}{}[{}]{word}", x.pre, desc.join(":"));
                    key.8 = text.clone();
                    if best.as_ref().is_none_or(|b| key < b.0) {
                        best = Some((key, text));
                    }
                }
            }
        }
    }
    best.map(|b| b.1)
}

/// 周囲の結合 `per` のうち `shared` の原子を結ぶもの (文字) と、その順の原子。連続していなければ None。
fn edges(per: &[(usize, usize)], shared: &[usize]) -> Option<(Vec<usize>, Vec<usize>)> {
    let mut es: Vec<usize> = (0..per.len()).filter(|&i| shared.contains(&per[i].0) && shared.contains(&per[i].1)).collect();
    if es.len() + 1 != shared.len() || es.is_empty() {
        return None;
    }
    // 周囲を一回りして連続していること (a をまたぐ場合を含む)
    if let Some(k) = (1..es.len()).find(|&k| es[k] != es[k - 1] + 1) {
        es.rotate_left(k);
    }
    if es.windows(2).any(|w| per[w[0]].1 != per[w[1]].0) {
        return None;
    }
    let mut path = vec![per[es[0]].0];
    path.extend(es.iter().map(|&i| per[i].1));
    Some((es, path))
}

/// 縮合の文字。`k` 番目の母体ならプライムを文字ごとに付ける。
fn letter_text(es: &[usize], k: usize) -> Option<String> {
    es.iter().map(|&i| (i < 26).then(|| format!("{}{}", (b'a' + i as u8) as char, "'".repeat(k)))).collect()
}

#[derive(Clone)]
struct Attached {
    /// 何番目の母体に付くか (多重母体でなければ 0)
    parent: usize,
    pre: String,
    head: String,
    letters: Vec<usize>,
    locs: String,
    plain: bool,
}

/// 基本成分の位置の順位: 高次の成分の深さ、1 次の成分の数、同じ成分の数、1 次の成分の順位、
/// 文字の組、引用順の文字、ロカント。
type PlaceKey = (usize, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, Vec<PartRank>, Vec<usize>, Vec<usize>, String);

fn fuse_name(cx: &mut Ctx, base: &Part, groups: &[u32]) -> Option<(PlaceKey, String)> {
    let m = cx.m;
    let rings = cx.rings.clone();
    let mut firsts = Vec::new();
    for &g in groups {
        firsts.push(first_order(cx, g, &base.atoms)?);
    }
    let mut best: Option<((Vec<usize>, Vec<usize>, String), Vec<Attached>)> = None;
    'num: for num in &base.nums {
        let per = periphery(m, base, num, &rings);
        if per.is_empty() {
            continue;
        }
        let mut v: Vec<Attached> = Vec::new();
        for c in &firsts {
            let Some(a) = attach(cx, c, &per, &base.atoms) else { continue 'num };
            v.push(a);
        }
        sort_attached(&mut v);
        let mut all: Vec<usize> = v.iter().flat_map(|x| x.letters.iter().copied()).collect();
        let cited = all.clone();
        all.sort();
        let k = (all, cited, v.iter().map(|x| x.locs.clone()).collect::<Vec<_>>().join(";"));
        if best.as_ref().is_none_or(|b| k < b.0) {
            best = Some((k, v));
        }
    }
    let ((all, cited, locs), v) = best?;
    let same = v.iter().map(|a| v.iter().filter(|b| (&a.pre, &a.head) == (&b.pre, &b.head)).count()).max().unwrap_or(0);
    let mut senior: Vec<PartRank> = firsts.iter().map(|c| seniority(m, &c[0].0, &rings)).collect();
    senior.sort();
    // 2 次の成分のロカントはプライム 1 つ、3 次は 2 つ
    let depth = v.iter().map(|a| if a.head.is_empty() { 0 } else { a.head.split(|c| c != '\'').map(str::len).max().unwrap_or(0).max(1) }).max().unwrap_or(0);
    let mut out = attached_text(v)?;
    let key = (depth, std::cmp::Reverse(groups.len()), std::cmp::Reverse(same), senior, all, cited, locs);
    out.push_str(&base.base);
    // 炭素環の単環が基本成分のときは `cyclohepta` + ene (`benzo[7]annulene`, `cyclopenta[8]annulene`: P-25.3.8.1)
    if base.plain && base.rings == 1 && base.atoms.len() != 6 {
        let k = out.len() - base.base.len();
        out.truncate(k);
        if out.strip_suffix("[a]").is_some_and(|c| c == "benzo" || c.starts_with("cyclo") && c.bytes().all(|b| b.is_ascii_lowercase())) {
            out.truncate(out.len() - 3);
        }
        out.push_str(&format!("[{}]annulene", base.atoms.len()));
    }
    Some((key, out))
}

/// 基本成分 (原子 `on`, 周囲の結合 `per`) に付く成分と、それに付く高次の成分。引用順のロカントが低いもの (P-25.3.4.2.2 (c))。
fn attach(cx: &mut Ctx, choices: &Choices, per: &[(usize, usize)], on: &BTreeSet<usize>) -> Option<Attached> {
    type Key = (Vec<Loc>, Vec<PartRank>, (Vec<Vec<Loc>>, String));
    let mut found: Option<(Key, Attached)> = None;
    for (first, rest) in choices {
        let shared: Vec<usize> = first.atoms.iter().copied().filter(|a| on.contains(a)).collect();
        let Some((letters, path)) = edges(per, &shared) else { continue };
        let (full, locs) = att_locs(first, &path, 0)?;
        // 高次の成分は、ここで使った番号付けの上で。同じロカントになる番号付けの中で、高次の成分の位置が低いもの
        let mut head = Default::default();
        if !rest.is_empty() {
            let mut opts: Vec<(Vec<Vec<Loc>>, String)> = Vec::new();
            for n2 in first.nums.iter().filter(|n| path.iter().map(|a| &n[a]).eq(full.iter())) {
                let hs = rest.iter().map(|&g| higher(cx, g, first, n2, 1)).collect::<Option<Vec<_>>>()?;
                opts.push(join_higher(hs)?);
            }
            opts.sort();
            head = opts.into_iter().next()?;
        }
        let ranks = if choices.len() > 1 { outer(cx, first, rest)? } else { vec![] };
        let key = (cited(&full), ranks, head.clone());
        if found.as_ref().is_none_or(|f| key < f.0) {
            found = Some((key, Attached { parent: 0, pre: first.pre.clone(), head: head.1, letters, locs, plain: first.plain }));
        }
    }
    found.map(|f| f.1)
}

/// アルファベット順、同じ綴りなら成分の中のロカント (`[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]pyridine`)、文字の順。
fn sort_attached(v: &mut [Attached]) {
    v.sort_by_cached_key(|a| (alpha(&format!("{}{}", a.head, a.pre)), digits(&a.head), digits(&a.pre), a.letters.clone(), a.parent));
}

/// 基本成分に直接付く成分の綴り。同じものはまとめる: `dithieno[2,3-d:2',3'-d']`, `tribenzo[c,d',e]`。
fn attached_text(mut v: Vec<Attached>) -> Option<String> {
    sort_attached(&mut v);
    let mut out = String::new();
    let mut i = 0;
    while i < v.len() {
        let j = (i..v.len()).find(|&j| v[j].pre != v[i].pre || !v[j].head.is_empty() || !v[i].head.is_empty()).unwrap_or(v.len()).max(i + 1);
        let n = j - i;
        if n > 1 {
            let simple = v[i].pre.starts_with(|c: char| c.is_ascii_alphabetic()) && !v[i].pre.starts_with("cyclo");
            out.push_str(times(n, simple)?);
        }
        out.push_str(&v[i].head);
        out.push_str(&v[i].pre);
        out.push('[');
        for (k, x) in v[i..j].iter().enumerate() {
            if k > 0 {
                out.push(if x.plain { ',' } else { ':' });
            }
            // 高次の成分が付くときは省かない: `benzo[5,6]cyclohepta[1,2-b]pyridine` (P-25.3.8.3)
            if !x.plain || !x.head.is_empty() {
                // 2 つ目以降の同じ成分はプライムを付ける
                let l: Vec<String> = x.locs.split(',').map(|s| format!("{s}{}", "'".repeat(k))).collect();
                out.push_str(&l.join(","));
                out.push('-');
            }
            out.push_str(&letter_text(&x.letters, x.parent)?);
        }
        out.push(']');
        i = j;
    }
    Some(out)
}
