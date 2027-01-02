//! 命名の本体: 母体の選択、番号付け、置換基の再帰的な命名。

use std::cell::{Cell, RefCell};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::rc::Rc;

use name2struct::lexicon::stem;

use crate::groups::{self, rank, Group, Suffix};
use crate::loc::{join, Loc};
use crate::mol::{key, std_valence, Mol, LINK};
use crate::rings::{self, capable, is_sat, Num, RingName, Style};
use crate::text::{attach, di, glue, mult_suffix, nuclides, times, wrap, At, Prefixes, Sub};
use crate::NameError;

#[path = "achain.rs"]
mod achain;
#[path = "multiply.rs"]
mod multiply;

pub type R<T> = Result<T, NameError>;

/// 書き方の選択肢 (読み戻しに失敗したときに変えて試す)。
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Options {
    /// 環系の名前の候補の何番目を使うか (なければ最後のもの)。
    pub ring_alt: usize,
    /// これらの環系 (番号のビット) だけ、名前の候補の何番目かを使う。ほかの環は `ring_alt` のまま。
    pub only: (u64, usize),
    /// `3,4-dihydro-1H-quinolin-2-one` (PubChem) 式の水素。偽なら `3,4-dihydroquinolin-2(1H)-one`。
    pub plain_h: bool,
    /// 主特性基の候補を上から何種類飛ばすか。
    pub skip: usize,
    /// 省けるロカントも書く (`2-phenylacetic acid`, `1,2,3,4-tetrahydro…`)。
    pub full: bool,
    /// 倍数命名 (`4,4'-oxydibenzoic acid`) を使わない。
    pub single: bool,
}

/// 母体の骨格。
#[derive(Debug, Clone)]
pub enum Skel {
    Ring(usize),
    Chain(Vec<usize>),
}

/// 母体の語尾。
#[derive(Debug, Clone)]
pub enum End {
    None,
    /// 原子に付ける接尾語 (`ol`)
    On(String),
    /// 鎖の末端 (`oic acid`)
    Term(String),
    /// 炭素などを足す (`carboxylic acid`)
    Add(String),
    /// 置換基 (結合の次数)
    Yl(u8),
}

#[derive(Clone)]
struct Job<'j> {
    skel: &'j Skel,
    anchors: Vec<usize>,
    end: End,
    /// 接尾語に含まれる原子 (置換基として数えない)
    core: HashSet<usize>,
    /// 置換基の付け根 (母体の外)
    from: Option<usize>,
    /// 接尾語の原子に付く置換基
    extra: Vec<(At2, Sub)>,
    /// 母体の外で決まる立体 (`ylidene`, C=N): (母体の原子, E/Z)
    ez: Vec<(usize, char)>,
    /// 接尾語の同位体の記述子 (`(18O)`)
    iso: String,
}

/// 接尾語の原子のロカント。母体の位置は番号が決まってから入る。
#[derive(Debug, Clone)]
struct At2 {
    tag: &'static str,
    /// 同じ接尾語が複数あるとき、母体の原子
    pos: Option<usize>,
}

/// 水素の同位体の接頭語 (`deuterio`) の質量数。
fn hydron(t: &str) -> Option<u16> {
    ["protio", "deuterio", "tritio"].iter().position(|w| t == *w).map(|k| k as u16 + 1)
}

struct Built {
    text: String,
    /// 置換基・hydro・立体のない母体だけの名前
    bare: bool,
    /// 番号の良さ
    score: Vec<Vec<Loc>>,
    /// 母体の原子のロカント (エステルの語に使う)
    num: HashMap<usize, Loc>,
}

impl Built {
    /// 置換基も立体記述子もない名前か (連結基を括弧で囲むかどうか)。
    pub(crate) fn plain(&self) -> bool {
        self.bare && !self.text.starts_with('(')
    }
}

/// 母体の候補。
enum Cand {
    Suffix(usize),
    Text(String),
    Hetero(usize),
    /// 環の中の陽イオン `1-methylpyridin-1-ium`
    Cation,
    /// 骨格の陰イオン `phenylmethanide`
    Anion,
    Plain,
}

/// 2 つ以上の重原子をまとめて表す接頭語。
const WHOLE: &[&str] = &["nitro", "nitroso", "azido", "diazonio", "diazo", "isocyano", "isocyanato", "isothiocyanato", "isoselenocyanato", "thiocyanato", "selenocyanato", "hydroperoxy"];

pub struct Namer<'a> {
    pub m: &'a Mol,
    pub opt: Options,
    rings: RefCell<HashMap<usize, Result<Rc<Vec<RingName>>, NameError>>>,
    subs: RefCell<HashMap<(usize, usize), R<Sub>>>,
    poly: RefCell<HashMap<usize, PolyRank>>,
    depth: Cell<usize>,
    /// 次の [`Namer::build`] で、ほかが同じならロカントを小さくする原子
    low: Cell<Option<usize>>,
    /// 最後に [`Namer::best_parent`] が選んだ陽イオンの母体の良さ
    picked: Cell<CationKey>,
}

/// [`Namer::ring_seniority`] の値
type RingRank = (bool, bool, usize, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, Vec<usize>, usize);
/// [`Namer::alcohol_rank`] の値
type AlcoholRank = (u8, Option<RingRank>, std::cmp::Reverse<usize>);
/// 多環系どうしの順位: 型、スピロ縮合の数、記述子の数、縮合環系の順位。
type PolyRank = (u8, std::cmp::Reverse<usize>, Vec<usize>, Option<crate::fused::FusedRank>);

/// 陽イオンの母体の順 (P-73.7): 中心の数、元素の順位、amidium > aminium > 環 > 単核。
type CationKey = (std::cmp::Reverse<usize>, usize, u8);

/// P-73.7 (c) の元素の順。
fn cation_rank(el: &str) -> usize {
    const ORDER: [&str; 18] = ["N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb", "B", "Al", "Ga", "In", "Tl", "O", "S", "Se", "Te"];
    ORDER.iter().position(|x| *x == el).unwrap_or(ORDER.len())
}

/// 母体でない不対電子 (`ylo`) を表す仮の水素の質量数。
const YLO: u16 = 999;

const SMALL: usize = 48;

impl<'a> Namer<'a> {
    pub fn new(m: &'a Mol, opt: Options) -> Namer<'a> {
        Namer { m, opt, rings: RefCell::default(), subs: RefCell::default(), poly: RefCell::default(), depth: Cell::new(0), low: Cell::new(None), picked: Cell::new((std::cmp::Reverse(0), 0, 0)) }
    }

    /// 陰イオンのない陽イオンの成分か (陽イオンは酸やケトンより上位: P-41)。
    fn cationic(&self) -> bool {
        let m = self.m;
        !self.opt.full && m.atoms.iter().any(|a| a.q > 0) && (0..m.atoms.len()).all(|a| m.atoms[a].q >= 0 || m.adj[a].iter().any(|x| m.atoms[x.0].q > 0))
    }

    /// 陰イオンの母体の順 (P-72.7): `uide`、元素。
    fn anion_rank(&self, a: usize) -> u32 {
        rank::ANION_HYDRIDE + 1 + if self.hydride_added(a) { 0 } else { 20 } + cation_rank(self.m.el(a)) as u32
    }

    /// 骨格 (環と炭素鎖) の陰イオン (`neg`) か、鎖の炭素の陽イオンの中心か。
    fn hot(&self, a: usize, neg: bool) -> bool {
        let m = self.m;
        let x = &m.atoms[a];
        if self.opt.full || x.q != if neg { -1 } else { 1 } {
            return false;
        }
        if neg && m.in_ring(a) {
            return true;
        }
        m.is_c(a) && !m.in_ring(a) && x.iso.is_none() && m.adj[a].iter().all(|b| {
            // ジアゾ、イソシアノ、一酸化炭素、アシリウムは除く
            let diazo = m.el(b.0) == "N" && m.atoms[b.0].q == 1 && m.others(b.0, a).iter().any(|y| m.el(y.0) == "N" && m.adj[y.0].len() == 1);
            !diazo && (m.is_c(b.0) || b.1 < 3) && (neg || m.atoms[b.0].q >= 0 && !(b.1 == 2 && !m.is_c(b.0)))
        })
    }

    /// 環系の中の陽イオンの中心。
    fn ring_cations(&self, s: usize) -> Vec<usize> {
        let m = self.m;
        m.systems[s].iter().copied().filter(|&a| m.atoms[a].q == 1 && !m.adj[a].iter().any(|x| m.atoms[x.0].q < 0)).collect()
    }

    fn ring_name(&self, s: usize) -> R<RingName> {
        if !self.rings.borrow().contains_key(&s) {
            let v = match self.m.pairs.get(&s) {
                Some(p) => crate::assembly::name(self.m, p).map(|r| Rc::new(vec![r])).ok_or_else(|| NameError::Unsupported("ring assembly".into())),
                None => rings::system_names(self.m, &self.m.systems[s]).map(Rc::new),
            };
            self.rings.borrow_mut().insert(s, v);
        }
        let v = self.rings.borrow()[&s].clone()?;
        if v.is_empty() {
            return Err(NameError::Unsupported("ring system".into()));
        }
        let alt = if s < 64 && self.opt.only.0 >> s & 1 == 1 { self.opt.only.1 } else { self.opt.ring_alt };
        Ok(v[alt.min(v.len() - 1)].clone())
    }

    // ------------------------------------------------------------------
    // 成分全体
    // ------------------------------------------------------------------

    pub fn component(&self) -> R<String> {
        let m = self.m;
        let rad: Vec<usize> = (0..m.atoms.len()).filter(|&a| m.atoms[a].rad > 0).collect();
        match rad[..] {
            [] => {
                if let (false, Some((a, n))) = (self.opt.full, self.short_hetero()) {
                    // 遊離原子価の代わりの仮の水素を母体の側に見立てる
                    let mut w = m.clone();
                    let y = w.atoms.len();
                    w.atoms.push(crate::mol::Atom { el: "H".into(), q: 0, iso: Some(LINK), h: 0, rad: 0, rs: None });
                    w.adj.push(vec![(a, n)]);
                    w.adj[a].push((y, n));
                    w.sys_of.push(None);
                    return Ok(Namer::new(&w, self.opt).sub(a, y, n, None)?.text);
                }
            }
            [a] => return self.radical(a),
            _ => return self.radical_parent(&rad),
        }
        if let Some(t) = self.acid_salt_phosphonates()? {
            return Ok(t);
        }
        if let Some(t) = self.mixed_diacyl_halide() {
            return Ok(t);
        }
        let mut gs = groups::detect(m);
        if self.opt.full {
            gs.retain(|g| m.is_c(g.core[0]) || m.atoms[g.core[0]].rs.is_none());
        }
        if !self.opt.full {
            gs.extend(groups::cations(m));
            gs.extend(groups::anides(m));
            gs.extend(groups::ring_oxides(m));
            // ヒドラゾン酸 `ethanehydrazonic acid` は `N-aminoethanimidic acid` としては読まない
            let mut extras = groups::acyl_extras(m);
            extras.extend(groups::peroxolates(m));
            let hydrazonic: HashSet<usize> = extras.iter().filter(|g| g.suf.term.starts_with("hydrazon")).filter_map(|g| g.c).collect();
            gs.retain(|g| !(g.suf.term.starts_with("imid") && g.c.is_some_and(|c| hydrazonic.contains(&c))));
            gs.extend(extras);
            gs.extend(groups::ylidene_amides(m));
        }
        // 窒素の環はシランやホスファンより上位 (P-44.1.2): `1-(trimethylsilyl)-1H-imidazole`
        let n_ring = !self.opt.full && (0..m.atoms.len()).any(|a| m.in_ring(a) && m.el(a) == "N");
        // 骨格置換命名の鎖に入る Si, P などは母体にしない
        let long: HashSet<usize> = if m.systems.is_empty() { self.long_chains(&[], None, 0).into_iter().flat_map(|c| c.0).collect() } else { HashSet::new() };
        // 候補: (順位, 種類)
        let mut kinds: Vec<(u32, Cand)> = Vec::new();
        for (i, g) in gs.iter().enumerate() {
            if !kinds.iter().any(|k| matches!(&k.1, Cand::Suffix(j) if gs[*j].suf == g.suf)) {
                kinds.push((g.suf.rank, Cand::Suffix(i)));
            }
        }
        // ヘテロ原子を中心とする母体の (順位, 中心)
        let mut centres: Vec<(u32, usize)> = Vec::new();
        // 同じ元素の鎖の母体 (`disilane`, `trisulfane`) の順位と、鎖ごとの原子
        let mut lines: (Option<u32>, Vec<BTreeSet<usize>>, Vec<&str>) = Default::default();
        // 官能母体の名前と中心
        let mut oxo: HashMap<String, usize> = HashMap::new();
        for a in 0..m.atoms.len() {
            if let Some((r, f)) = self.functional(a)? {
                let azane = m.el(a) == "Si" || matches!(m.el(a), "Ge" | "Sn" | "Pb" | "B") && f.ends_with("amine");
                // 窒素のヘテロ環はヒドラジン・ジアゼン・ヒドロキシルアミンより上位 (P-41): `2-hydrazinylpyridine`
                let r = if n_ring && !self.opt.full && (rank::NITROGEN - 5..rank::NITROGEN + 3).contains(&r) { rank::NONE + 1 } else { r };
                if !self.opt.full && r >= rank::ESTER && (matches!(m.el(a), "C" | "S" | "P") || r < rank::HALIDE) {
                    oxo.insert(f.clone(), a);
                }
                kinds.push((r, Cand::Text(f)));
                // ジシラザンは `N-silylsilanamine` (P-62.2.1.1)
                // 二リン酸は 1 つの母体なので、中心の 1 つだけを数える
                if !azane && self.acid_centres(a).iter().all(|&c| c >= a) {
                    centres.push((r, a));
                }
            }
            if let Some(x) = self.siloxane(a, n_ring) {
                kinds.extend(x.into_iter().map(|(r, t)| (r, Cand::Text(t))));
                continue;
            }
            if let Some(chains) = if long.contains(&a) { None } else { self.hydride_chains(a, n_ring) } {
                lines.0 = lines.0.or(chains.first().map(|c| c.0));
                if !lines.1.iter().any(|l| l.contains(&a)) {
                    lines.1.push(self.hydride_chain(a));
                    lines.2.push(m.el(a));
                }
                kinds.extend(chains.into_iter().map(|(r, t)| (r, Cand::Text(t))));
                continue;
            }
            if let Some((_, _, r)) = self.hydride_suffix(a) {
                kinds.push((r, Cand::Hetero(a)));
                centres.push((r, a));
                continue;
            }
            if long.contains(&a) && self.hetero_rank(a).is_some_and(|r| (rank::HETERO..rank::HETERO + 10).contains(&r)) {
                continue;
            }
            if let Some(r) = self.hetero_rank(a).map(|r| if (rank::HETERO..rank::HETERO + 10).contains(&r) && n_ring && m.lambda(a).is_none() { rank::NONE + 1 } else { r }).or_else(|| self.last_resort(a)).filter(|_| !gs.iter().any(|g| (g.suf.rank == rank::CATION || matches!(g.suf.on, "aminide" | "iminide")) && g.core == [a])) {
                kinds.push((r, Cand::Hetero(a)));
                centres.push((r, a));
            }
        }
        let cationic = self.cationic();
        let ring_cation = cationic && (0..m.systems.len()).any(|s| !self.ring_cations(s).is_empty());
        if ring_cation && !gs.iter().any(|g| g.suf.rank == rank::CATION) {
            kinds.push((rank::CATION, Cand::Cation));
        }
        // `triphenylmethylium` (P-73.2.2.1)
        if cationic && !ring_cation && !gs.iter().any(|g| g.suf.rank == rank::CATION) && (0..m.atoms.len()).any(|a| self.hot(a, false)) {
            kinds.push((rank::CATION, Cand::Cation));
        }
        // `tricyanomethanide`, `2,4-dioxopentan-3-ide` (P-72.7)
        let ions: Vec<usize> = (0..m.atoms.len()).filter(|&a| self.hot(a, true)).collect();
        if let Some(r) = ions.iter().map(|&a| self.anion_rank(a)).min() {
            let many = ions.iter().enumerate().any(|(i, &a)| ions[..i].iter().any(|&b| m.sys_of[a].is_some() && m.sys_of[a] == m.sys_of[b]));
            kinds.push((if many { rank::ANION_HYDRIDE } else { r }, Cand::Anion));
        }
        kinds.push((rank::NONE, Cand::Plain));
        kinds.sort_by_key(|k| k.0);
        // 同じ順位のヘテロ原子の母体・官能母体は、置換基の多いものを先に
        let top: Vec<u32> = {
            let mut v: Vec<u32> = kinds.iter().map(|k| k.0).collect();
            v.dedup();
            v
        };
        let Some(&r) = top.get(self.opt.skip) else { return Err(NameError::Unsupported("no parent".into())) };
        let mut err = None;
        // 鎖の長いほうが母体 (P-44.3.2): `pentamethyl[2-(trimethylsilyl)ethyl]disilane`
        if lines.0 == Some(r) {
            let short = |a: usize| m.lambda(a).is_none() && m.atoms[a].q == 0 && lines.2.contains(&m.el(a));
            kinds.retain(|k| !matches!(k.1, Cand::Hetero(a) if k.0 == r && short(a)));
            centres.retain(|c| c.0 != r || !short(c.1));
        }
        // `(ethane-1,2-diyl)bis(diphenylphosphane)`, `[azanediylbis(methylene)]bis(phosphonic acid)` (P-51.3)
        let centres: Vec<usize> = centres.into_iter().filter(|c| c.0 == r).map(|c| c.1).collect();
        let outranked = r == rank::CATION && cationic && kinds.iter().any(|k| k.0 == r && matches!(k.1, Cand::Cation | Cand::Suffix(_)));
        if centres.len() > 1 && !outranked {
            if let Some(t) = self.multiplicative(&centres.iter().map(|&c| self.centre_parent(c)).collect::<Vec<_>>()) {
                return Ok(t);
            }
        }
        // `1,1'-methylenebis(disilane)`, `1,1'-(ethane-1,2-diyl)bis(3-methyltrisulfane)`
        if lines.0 == Some(r) && lines.1.len() > 1 && centres.is_empty() {
            let len = lines.1.iter().map(BTreeSet::len).max();
            let set: Vec<_> = lines.1.into_iter().filter(|l| Some(l.len()) == len).map(|l| (l, BTreeSet::new())).collect();
            if let Some(t) = self.multiplicative(&set) {
                return Ok(t);
            }
        }
        let mut names: Vec<(CationKey, String)> = Vec::new();
        // 同位体の多い基を主特性基にする (P-82.2.2.2)
        let heavy = |k: &Cand| if let Cand::Suffix(i) = k { (gs[*i].suf.iso[1].len(), gs[*i].suf.iso[1].iter().map(|x| (name2struct::writers::cip::atomic_number(&x.0), x.1)).max()) } else { (0, None) };
        let most = kinds.iter().filter(|k| k.0 == r).map(|k| heavy(&k.1)).max().unwrap_or_default();
        for (_, k) in kinds.iter().filter(|k| k.0 == r && heavy(&k.1) == most) {
            self.picked.set((std::cmp::Reverse(0), 0, 0));
            let n = match k {
                Cand::Text(t) if t.ends_with("guanidinium") || t.ends_with("uronium") => {
                    self.picked.set((std::cmp::Reverse(1), 0, 0));
                    Ok(t.clone())
                }
                Cand::Cation => self.best_parent(&[], Some(&Suffix { rank: rank::CATION, ..Suffix::default() })),
                Cand::Anion => self.best_parent(&[], Some(&Suffix { rank: rank::ANION_HYDRIDE, ..Suffix::default() })),
                Cand::Text(t) => Ok(t.clone()),
                Cand::Hetero(a) => self.hetero_parent(*a),
                Cand::Suffix(i) => {
                    let set: Vec<&Group> = gs.iter().filter(|g| g.suf == gs[*i].suf).collect();
                    // `(S)-N-ethyl-N-methylaniline N-oxide`: 立体の N を母体の名前の前に
                    // `(R)-2-methylpropane-2-sulfinamide` の S も
                    let centre = |g: &Group| g.tags.first().filter(|x| x.1 == "N" && m.atoms[x.0].q == 1).map(|x| x.0).or(g.core.first().copied().filter(|&a| !m.is_c(a) && m.el(a) != "N"));
                    // (同じ接尾語の基がほかにもあれば、配置が同じときだけ)
                    let rs: Vec<_> = set.iter().map(|g| centre(g).and_then(|a| m.atoms[a].rs)).collect();
                    let same = rs.windows(2).all(|w| w[0] == w[1]);
                    let t = self.with_suffix(&set, &gs[*i].suf);
                    let st = match &t {
                        _ if self.opt.full => None,
                        // `…bis[(R)-2-methylpropane-2-sulfinamide]`: 単位が既に持つ
                        Ok(t) if crate::text::last_group(t).is_some_and(|x| x.starts_with("(R)-") || x.starts_with("(S)-")) => None,
                        _ if same => rs[0],
                        // 配置の違う基があれば、主特性基に選ばれた 1 つの配置
                        // (`(S)-N,4-dimethyl-N-[(R)-4-methylbenzene-1-sulfinyl]benzene-1-sulfinamide`)
                        Ok(t) => set.iter().zip(&rs).find(|(g, c)| c.is_some() && self.with_suffix(&[**g], &gs[*i].suf).is_ok_and(|x| x == *t)).and_then(|x| *x.1),
                        Err(_) => None,
                    };
                    // エステルの語の後に: `ethyl (R)-4-nitrobenzene-1-sulfinate`
                    t.map(|t| match st {
                        Some(c) if !set[0].esters.is_empty() => t.rsplit_once(' ').map(|(w, r)| format!("{w} ({c})-{r}")).unwrap_or(t),
                        Some(c) => format!("({c})-{t}"),
                        None => t,
                    })
                }
                Cand::Plain => self.plain(),
            };
            match n {
                Ok(n) => {
                    let key = match k {
                        _ if r != rank::CATION || !cationic => (std::cmp::Reverse(0), 0, 0),
                        Cand::Hetero(a) => (std::cmp::Reverse(1), cation_rank(m.el(*a)), 3),
                        _ => self.picked.get(),
                    };
                    names.push((key, n))
                }
                Err(e) => err = Some(e),
            }
        }
        // 炭酸・リン酸などのエステル・アミド (尿素も) どうし: O だけの酸、N の置換基の多い酸 (P-45.2.1)、上位のアルコール成分 (P-65.6.3.3.4.2) の順
        let acid = |n: &str| oxo.get(n).map(|&a| {
            let on: usize = m.others(a, a).iter().filter(|x| m.el(x.0) == "N").map(|x| m.others(x.0, a).len()).sum();
            let mut alc: Vec<AlcoholRank> = m.adj[a].iter().filter(|x| x.1 == 1 && matches!(m.el(x.0), "O" | "S" | "Se")).flat_map(|x| m.others(x.0, a)).map(|x| self.alcohol_rank(x.0)).collect();
            alc.sort();
            // ペルオキシ酸、イミド酸、チオ酸は後
            let other = m.adj[a].iter().filter(|x| matches!(m.el(x.0), "S" | "Se" | "Te") || x.1 == 2 && m.el(x.0) == "N" || m.others(x.0, a).iter().any(|y| m.el(x.0) == "O" && m.el(y.0) == "O")).count();
            (other, std::cmp::Reverse(on), alc)
        });
        // エステル結合の数が違うもの (`… hydrogen phosphate` と `… dihydrogen phosphate`) のアルコール成分は比べない
        let links: HashSet<Option<usize>> = names.iter().map(|n| acid(&n.1).map(|x| x.2.len())).collect();
        // 官能母体でない書き方が混ざるとき (`… oxamate` と `… amino(oxo)acetate`) は比べない
        let acid = |n: &str| acid(n).filter(|_| !links.contains(&None)).map(|x| (x.0, x.1, if links.len() == 1 { x.2 } else { Vec::new() }));
        names.sort_by_cached_key(|(k, n)| (*k, acid(n), n.matches(['(', '[', '{']).count(), n.len(), n.clone()));
        names.into_iter().next().map(|n| n.1).ok_or_else(|| err.unwrap())
    }

    /// 官能母体・ヘテロ原子の母体の (母体の原子, エステルのアルキル基)。
    fn centre_parent(&self, c: usize) -> (BTreeSet<usize>, BTreeSet<usize>) {
        let m = self.m;
        if let Some((a, _)) = self.nitro_amide(c).filter(|_| !self.opt.full) {
            return (m.adj[c].iter().map(|x| x.0).chain([a, c]).collect(), BTreeSet::new());
        }
        let all = self.acid_centres(c);
        let (mut core, mut alkyl) = (BTreeSet::from_iter(all.iter().copied()), BTreeSet::new());
        if m.plain_n(c) && !m.in_ring(c) && !self.opt.full {
            // ヒドラジンは両方の N が母体
            let mut st = vec![c];
            while let Some(a) = st.pop() {
                st.extend(m.adj[a].iter().map(|x| x.0).filter(|&b| m.plain_n(b) && !m.in_ring(b) && core.insert(b)));
            }
        }
        // (`bis(dihydrogen borate)`, `ethane-1,2-diyl bis(dimethylborinate)` のように =O のない酸も)
        let oxo = m.is_c(c) || m.adj[c].iter().any(|x| x.1 == 2 && m.adj[x.0].len() == 1) || !self.opt.full && matches!(m.el(c), "B" | "P" | "As" | "Sb") && m.adj[c].iter().all(|x| m.el(x.0) == "O" || matches!(m.el(c), "B" | "P") && m.is_c(x.0));
        // B-O-B は `oxybis(phenylborinic acid)`
        let oxo = oxo && !(m.adj[c].iter().any(|x| m.is_c(x.0)) && m.adj[c].iter().any(|x| m.el(x.0) == "O" && m.others(x.0, c).iter().any(|y| matches!(m.el(y.0), "B" | "P"))) && m.adj[c].iter().all(|x| x.1 == 1));
        for (c, b) in all.iter().flat_map(|&c| m.adj[c].iter().map(move |x| (c, x.0))).filter(|x| !m.is_c(x.1) && !m.in_ring(x.1)) {
            let o = m.others(b, c);
            // (-O-O- でつながった `2-peroxydisulfuric acid` も)
            if o.iter().any(|x| all.contains(&x.0) || all.len() > 1 && m.el(x.0) == "O" && m.others(x.0, b).iter().any(|y| all.contains(&y.0))) {
                core.insert(b);
                continue;
            }
            if o.is_empty() || oxo && m.el(b) == "N" {
                core.insert(b);
                // `2,2'-(…diylidene)bis(hydrazine-1-carboxamide)`
                if m.is_c(c) && m.plain_n(b) && !self.opt.full {
                    core.extend(o.iter().map(|x| x.0).filter(|&x| m.plain_n(x) && !m.in_ring(x)));
                }
            } else if let (&[(r, 1)], true, true) = (&o[..], oxo, matches!(m.el(b), "O" | "S") || !self.opt.full && matches!(m.el(b), "Se" | "Te")) {
                core.insert(b);
                // `ethane-1,2-diyl bis[dimethylcarbamo(dithioperoxoate)]`
                let (mut r, mut b) = (r, b);
                if !self.opt.full && m.is_c(c) && m.el(b) == "S" && self.chalcogen_far(c) == Some(c) {
                    core.insert(r);
                    (r, b) = (m.others(r, b)[0].0, r);
                }
                alkyl.extend(m.branch(r, b));
                alkyl.insert(r);
            }
        }
        (core, alkyl)
    }

    /// ハロゲンの違う 2 つのアシル基が対称な母体に付いたもの (P-65.5.1.1): `butanedioyl bromide chloride`,
    /// `benzene-1,4-dicarbonyl chloride fluoride`。どちらの基にどのハロゲンが付くかを書けないので、ほかに置換基のないものだけ。
    fn mixed_diacyl_halide(&self) -> Option<String> {
        let m = self.m;
        if self.opt.full || m.atoms.iter().any(|a| a.q != 0 || a.iso.is_some() || a.rs.is_some()) || !m.ez.is_empty() {
            return None;
        }
        // (アシル基の炭素, 残りの側の隣, ハロゲン)
        let ends: Vec<(usize, usize, &str)> = (0..m.atoms.len())
            .filter(|&c| m.is_c(c) && !m.in_ring(c) && m.adj[c].len() == 3)
            .filter_map(|c| {
                m.adj[c].iter().find(|x| x.1 == 2 && m.el(x.0) == "O")?;
                let h = m.adj[c].iter().find_map(|x| m.halide(x.0).filter(|h| matches!(*h, "fluoride" | "chloride" | "bromide" | "iodide")))?;
                let (r, _) = m.adj[c].iter().copied().find(|x| m.is_c(x.0) && x.1 == 1)?;
                Some((c, r, h))
            })
            .collect();
        let &[(a, ra, x), (b, rb, y)] = &ends[..] else { return None };
        if x == y {
            return None;
        }
        let words = format!("{} {}", x.min(y), x.max(y));
        let rest = m.atoms.len() - 6;
        let carbons = (0..m.atoms.len()).filter(|&c| m.is_c(c)).count();
        if carbons != rest + 2 {
            return None;
        }
        if m.systems.is_empty() {
            let (mut n, mut prev, mut at) = (1, a, ra);
            while at != b {
                match m.others(at, prev)[..] {
                    [(z, 1)] if m.order(prev, at) == 1 => (prev, at) = (at, z),
                    _ => return None,
                }
                n += 1;
            }
            let t = match n + 1 {
                2 => "oxalyl".to_string(),
                k if k == carbons => format!("{}anedioyl", stem(k as u32)),
                _ => return None,
            };
            return Some(format!("{t} {words}"));
        }
        // ベンゼン環
        let [ring] = &m.systems[..] else { return None };
        if rest != 6 || ring.len() != 6 || !ring.contains(&ra) || !ring.contains(&rb) || ring.iter().any(|&c| !m.is_c(c) || m.atoms[c].h > 1) {
            return None;
        }
        let near = |p: usize| -> Vec<usize> { m.adj[p].iter().map(|z| z.0).filter(|z| ring.contains(z)).collect() };
        let at = if near(ra).contains(&rb) { 2 } else if near(ra).iter().any(|&z| near(z).contains(&rb)) { 3 } else { 4 };
        Some(format!("benzene-1,{at}-dicarbonyl {words}"))
    }

    /// `trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)`: 酸の水素と負電荷の数が違う
    /// ホスホン酸の組は、すべて陰イオンにした形の名前に水素の数を付ける (P-65.6.2.3.1)。
    fn acid_salt_phosphonates(&self) -> R<Option<String>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        let ps: Vec<usize> = (0..m.atoms.len()).filter(|&p| m.el(p) == "P" && !m.in_ring(p) && m.atoms[p].q == 0 && m.adj[p].iter().filter(|x| m.is_c(x.0) && x.1 == 1).count() == 1).collect();
        let (mut h, mut neg) = (vec![], 0);
        for &p in &ps {
            for &(o, k) in m.adj[p].iter().filter(|x| m.el(x.0) == "O" && x.1 == 1) {
                match (k, m.adj[o].len(), m.atoms[o].q, m.atoms[o].h) {
                    (1, 1, 0, 1) => h.push(o),
                    (1, 1, -1, 0) => neg += 1,
                    _ => return Ok(None),
                }
            }
        }
        let other = m.atoms.iter().any(|x| x.q != 0) && m.atoms.iter().map(|x| i32::from(x.q)).sum::<i32>() != -neg;
        if ps.len() < 2 || neg == 0 || h.is_empty() || h.len() + neg as usize != 2 * ps.len() || other || m.atoms.iter().any(|x| x.iso.is_some()) {
            return Ok(None);
        }
        let mut w = m.clone();
        for &o in &h {
            w.atoms[o].h = 0;
            w.atoms[o].q = -1;
        }
        let t = Namer::new(&w, self.opt).component()?;
        let ok = ["bis(phosphonate)", "tris(phosphonate)", "tetrakis(phosphonate)"].iter().any(|x| t.ends_with(x)) && !t.contains(' ');
        Ok(ok.then(|| format!("{}hydrogen {t}", di(h.len()))))
    }

    /// 水素の足りないヘテロ原子が 1 つだけあれば、その原子と遊離原子価の数:
    /// `phenylsulfanyl`, `trimethylsilyl`, `diphenylphosphanyl`, `methanesulfonyl` (P-71.3)。
    fn short_hetero(&self) -> Option<(usize, u8)> {
        let m = self.m;
        let short = |a: usize| -> Option<(usize, u8)> {
            let x = &m.atoms[a];
            if x.q != 0 || !matches!(m.el(a), "S" | "Se" | "Te" | "P" | "As" | "B" | "Si" | "Ge" | "Sn" | "Pb") || m.adj[a].is_empty() && x.h == 0 {
                return None;
            }
            let std = crate::mol::std_valence(m.el(a))?;
            let sum = u8::try_from(m.bond_sum(a)).ok()?;
            let oxo = m.adj[a].iter().filter(|y| y.1 == 2 && m.el(y.0) == "O").count() as u8;
            if sum < std {
                Some((a, std - sum))
            } else if std == 2 && oxo > 0 && sum == 2 * oxo + 1 && sum < 6 {
                Some((a, 1))
            } else {
                None
            }
        };
        // `oxybis[di(methoxy)-lambda3-silane]` の単位は 2 つの中心のうちの 1 つ
        // イオンでは `…selanylium`, `…boranuide` が母体
        if m.atoms.iter().any(|x| x.iso == Some(LINK) || x.q != 0 && x.el != "N" && x.el != "O") || m.atoms.iter().map(|x| i32::from(x.q)).sum::<i32>() != 0 {
            return None;
        }
        let mut it = (0..m.atoms.len()).filter_map(short);
        it.next().filter(|_| it.next().is_none())
    }

    /// 不対電子を持つ原子 `a` を根とする置換基の名前がラジカルの名前になる。
    fn radical(&self, a: usize) -> R<String> {
        let m = self.m;
        let none = usize::MAX;
        if m.is_c(a) || m.in_ring(a) {
            return Ok(self.sub(a, none, m.atoms[a].rad, None)?.text);
        }
        // `(…)oxidanyl`, `(…)dioxidanyl`, `(…)azanyl` (`…oxy`, `…amino` は置換基としての名前)
        if let ("O", &[(x, 1)]) = (m.el(a), &m.adj[a][..]) {
            if m.el(x) == "O" && !m.in_ring(x) && m.atoms[x].q == 0 {
                return Ok(match m.others(x, a)[..] {
                    [] => "dioxidanyl".into(),
                    [(y, o)] => format!("{}dioxidanyl", self.sub(y, x, o, None)?.enc()),
                    _ => return Err(NameError::Unsupported("oxygen chain".into())),
                });
            }
        }
        // `benzenaminiumyl` (P-75.3.1)
        if m.el(a) == "N" && m.atoms[a].q == 1 {
            if let Some(s) = self.aminiumyl(a, none, m.atoms[a].rad) {
                return Ok(s.text);
            }
        }
        let t = self.hetero_sub(a, none, m.atoms[a].rad)?.text;
        // `methyl(18O)oxidanyl`
        let i = self.mark(&[a]);
        let at = ["oxidanyl", "azanyl"].iter().find_map(|w| t.rfind(w)).unwrap_or(t.len());
        Ok(format!("{}{i}{}", &t[..at], &t[at..]))
    }

    /// 不対電子が複数あるとき: 母体ラジカルを選び (P-71.7)、残りを `ylo` 接頭語にする (P-71.5)。
    fn radical_parent(&self, rad: &[usize]) -> R<String> {
        let m = self.m;
        // 母体ごとの中心の組
        let mut sets: BTreeSet<Vec<usize>> = BTreeSet::new();
        for &a in rad {
            if let Some(s) = m.sys_of[a] {
                sets.insert(rad.iter().copied().filter(|&b| m.sys_of[b] == Some(s)).collect());
            } else if m.is_c(a) {
                sets.insert(vec![a]);
                for p in self.chain_paths(a, &|v| self.chain_c(v)) {
                    sets.insert(rad.iter().copied().filter(|b| p.contains(b)).collect());
                }
            } else {
                sets.insert(vec![a]);
            }
        }
        // `2-[3-(1,1-diyloethyl)phenyl]ethyl`: 中心の数、-yl の数、元素の順 (P-71.7)
        const SENIOR: [&str; 15] = ["N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb", "B", "O", "S", "Se", "Te", "C"];
        let rank = |s: &Vec<usize>| {
            let all = s.len();
            let yl = s.iter().filter(|&&a| m.atoms[a].rad == 1).count();
            let el: Vec<usize> = SENIOR.iter().map(|e| s.len() - s.iter().filter(|&&a| m.el(a) == *e).count()).collect();
            use std::cmp::Reverse as V;
            (V(all), V(yl), el, m.sys_of[s[0]].is_none(), m.sys_of[s[0]].map(|r| self.ring_seniority(r)))
        };
        let best = sets.iter().map(rank).min();
        let mut out: R<String> = Err(NameError::Unsupported("more than one radical centre".into()));
        for s in sets.iter().filter(|s| Some(rank(s)) == best) {
            let mut w = m.clone();
            for &a in rad.iter().filter(|a| !s.contains(a)) {
                for _ in 0..std::mem::take(&mut w.atoms[a].rad) {
                    let y = w.atoms.len();
                    w.atoms.push(crate::mol::Atom { el: "H".into(), q: 0, iso: Some(YLO), h: 0, rad: 0, rs: None });
                    w.adj.push(vec![(a, 1)]);
                    w.adj[a].push((y, 1));
                    w.sys_of.push(None);
                }
            }
            let n = Namer::new(&w, self.opt);
            let t = if let [a] = s[..] { n.radical(a) } else { n.radicals(s) };
            match (&out, &t) {
                (Ok(x), Ok(y)) if (x.len(), x) <= (y.len(), y) => {}
                (_, Ok(_)) | (Err(_), _) => out = t,
                _ => {}
            }
        }
        out
    }

    /// 1 つの母体の上の複数の不対電子: `cyclopentane-1,2,3,4,5-pentayl` (P-71.2.3)。
    fn radicals(&self, rad: &[usize]) -> R<String> {
        let m = self.m;
        let far = || NameError::Unsupported("more than one radical centre".into());
        if !rad.iter().all(|&a| m.is_c(a) || m.in_ring(a)) {
            return Err(far());
        }
        let suf = Suffix { rank: 0, on: "yl", ..Suffix::default() };
        let gs: Vec<Group> = rad
            .iter()
            .flat_map(|&a| std::iter::repeat_n(a, m.atoms[a].rad as usize))
            .map(|a| Group { suf: suf.clone(), c: None, anchors: vec![a], core: vec![], tags: vec![], esters: vec![], ez: None })
            .collect();
        let refs: Vec<&Group> = gs.iter().collect();
        // すべてが 1 つの環系か 1 本の鎖の上にあるときだけ
        match m.sys_of[rad[0]] {
            Some(s) if rad.iter().all(|&a| m.sys_of[a] == Some(s)) => {}
            None if rad.iter().all(|&a| m.sys_of[a].is_none()) => {}
            _ => return Err(far()),
        }
        self.with_suffix(&refs, &suf)
    }

    fn plain(&self) -> R<String> {
        self.best_parent(&[], None)
    }

    /// 主特性基を接尾語にした名前。
    fn with_suffix(&self, gs: &[&Group], suf: &Suffix) -> R<String> {
        // `1,5-diphenylformazan-3-carboxylic acid`: 特性基が直に付くときの母体 (P-68.3.1.3.5.1)
        if let [g] = gs {
            if let (Some(c), &[r], false, true) = (g.c, &g.anchors[..], suf.add.is_empty(), g.esters.is_empty() && g.tags.iter().all(|x| self.m.adj[x.0].len() == 1) && suf.iso.iter().all(Vec::is_empty)) {
                let r = if r == c { self.m.others(c, c).iter().map(|x| x.0).find(|x| !g.core.contains(x)).unwrap_or(r) } else { r };
                if let Some(t) = self.formazan(r, Some(c))? {
                    return Ok(format!("{t}-3-{}{}", suf.add, suf.tail));
                }
            }
        }
        self.best_parent(gs, Some(suf))
    }

    /// 鎖の候補になる炭素か。
    fn chain_c(&self, a: usize) -> bool {
        let m = self.m;
        if !m.is_c(a) || m.in_ring(a) {
            return false;
        }
        if m.is_cyano(a) {
            return false;
        }
        // `isocyanomethane`: イソシアノ基の炭素は母体にしない
        if let (false, &[(n, 3)]) = (self.opt.full, &m.adj[a][..]) {
            if m.others(n, a).iter().any(|x| m.pseudo_halide(n, x.0).is_some() && m.is_c(x.0)) {
                return false;
            }
        }
        // `isothiocyanatomethane`: 炭素に付いた N=C=S の炭素は母体にしない
        if let (false, &[(x, 2), (y, 2)]) = (self.opt.full, &m.adj[a][..]) {
            let tail = |b: usize| matches!(m.el(b), "O" | "S" | "Se") && m.adj[b].len() == 1;
            let imine = |b: usize| m.el(b) == "N" && m.others(b, a).iter().any(|z| m.is_c(z.0));
            if tail(x) && imine(y) || tail(y) && imine(x) {
                return false;
            }
        }
        // カルボキシ基の炭素は `carboxy` にする
        if let Some(k) = m.acyl(a) {
            if m.el(k.x) == "O" && k.y.len() == 1 && m.el(k.y[0]) == "O" && m.adj[k.y[0]].len() == 1 && k.z.len() == 1 {
                return false;
            }
        }
        true
    }

    /// `start` から鎖の炭素だけをたどる路 (終点ごとに 1 本)。
    pub(crate) fn chain_paths(&self, start: usize, ok: &dyn Fn(usize) -> bool) -> Vec<Vec<usize>> {
        let mut out = vec![vec![start]];
        let mut st = vec![vec![start]];
        while let Some(p) = st.pop() {
            let u = *p.last().unwrap();
            for &(v, _) in &self.m.adj[u] {
                if (p.len() < 2 || p[p.len() - 2] != v) && ok(v) {
                    let mut q = p.clone();
                    q.push(v);
                    out.push(q.clone());
                    st.push(q);
                }
            }
        }
        out
    }

    /// 環でない原子 `all` の端から端までの鎖 (両方の向き)。途中で終わるものは、どれかの一部なので要らない。
    pub(crate) fn end_paths(&self, all: &[usize], ok: &dyn Fn(usize) -> bool) -> Vec<Vec<usize>> {
        let end = |b: usize| self.m.adj[b].iter().filter(|x| ok(x.0)).count() < 2;
        all.iter().filter(|&&b| end(b)).flat_map(|&b| self.chain_paths(b, ok)).filter(|p| end(p[p.len() - 1])).collect()
    }

    fn unsat(&self, p: &[usize]) -> (usize, usize) {
        let o: Vec<u8> = p.windows(2).map(|w| self.m.order(w[0], w[1])).collect();
        (o.iter().filter(|&&x| x > 1).count(), o.iter().filter(|&&x| x == 2).count())
    }

    /// 置換基の数より先に比べる鎖のロカント (P-44.4.1 (h)-(j)): `at` (接尾語、遊離原子価) の位置、
    /// 多重結合の位置、二重結合の位置。2 つの向きの小さいほう。
    pub(super) fn chain_locs(&self, p: &[usize], at: &[usize]) -> [Vec<usize>; 3] {
        let n = p.len();
        let on: Vec<usize> = (0..n).filter(|&i| at.contains(&p[i])).collect();
        let bonds: Vec<(usize, u8)> = (1..n).map(|i| (i, self.m.order(p[i - 1], p[i]))).filter(|x| x.1 > 1).collect();
        let way = |back: bool| {
            let mut a: Vec<usize> = on.iter().map(|&i| if back { n - i } else { i + 1 }).collect();
            let mut b: Vec<(usize, u8)> = bonds.iter().map(|&(i, o)| (if back { n - i } else { i }, o)).collect();
            a.sort();
            b.sort();
            [a, b.iter().map(|x| x.0).collect(), b.iter().filter(|x| x.1 == 2).map(|x| x.0).collect()]
        };
        way(false).min(way(true))
    }

    /// 鎖の置換基の数 (主特性基を除く)。
    fn n_subs(&self, p: &[usize], core: &HashSet<usize>, from: Option<usize>) -> usize {
        p.iter()
            .map(|&a| self.m.adj[a].iter().filter(|x| !p.contains(&x.0) && !core.contains(&x.0) && Some(x.0) != from).count())
            .sum()
    }

    /// 主特性基の N などに付いた置換基の数 (母体の側の `anchor` は除く)。
    fn tag_subs(&self, g: &Group, anchor: usize) -> usize {
        g.tags.iter().flat_map(|t| &self.m.adj[t.0]).filter(|x| !g.core.contains(&x.0) && x.0 != anchor).count()
    }

    /// エステルの「アルコール成分」の順位 (小さいほど上位): 環 > 鎖、環どうしは環の順位、鎖は長いほう (P-65.6.3.3.4.2)。
    /// `2-[2-(acetyloxy)ethyl]phenyl acetate`, `2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate`
    fn alcohol_rank(&self, r: usize) -> AlcoholRank {
        use std::cmp::Reverse as V;
        if let Some(s) = self.m.systems.iter().position(|s| s.contains(&r)) {
            return (0, Some(self.ring_seniority(s)), V(0));
        }
        if !self.chain_c(r) {
            return (2, None, V(0));
        }
        let ok = |v: usize| self.chain_c(v);
        // r から延びる腕の長いほうから 2 本
        let mut arms: Vec<usize> = self.m.adj[r].iter().filter(|x| ok(x.0)).map(|x| self.chain_paths(x.0, &|v| v != r && ok(v)).iter().map(|p| p.len()).max().unwrap_or(1)).collect();
        arms.sort_by_key(|&n| V(n));
        (1, None, V(1 + arms.iter().take(2).sum::<usize>()))
    }

    /// 環系の上位の順 (小さいほど上位)。
    fn ring_seniority(&self, s: usize) -> RingRank {
        let m = self.m;
        let at = &m.systems[s];
        let het: Vec<usize> = at.iter().copied().filter(|&a| !m.is_c(a)).collect();
        let has_n = het.iter().any(|&a| m.el(a) == "N");
        let mut rk: Vec<usize> = het.iter().map(|&a| rings::a_rank(m.el(a))).collect();
        rk.sort();
        let nb = rings::block_bonds(m, at).len();
        let set: BTreeSet<usize> = at.iter().copied().collect();
        let sat = at.iter().filter(|&&a| is_sat(m, a, &set)).count();
        use std::cmp::Reverse as V;
        (het.is_empty(), !has_n, if has_n { 0 } else { rk.first().copied().unwrap_or(0) }, V(nb + 1 + m.pairs.get(&s).map_or(0, |p| p.joints.len()) - at.len()), V(at.len()), V(het.len()), rk, sat)
    }

    /// 環の数・原子数・ヘテロ原子が同じ多環系どうしの順位 (P-44.2.2.2)。
    /// 型 (スピロ > 縮合 > 橋かけ縮合 > von Baeyer > 環集合) と、型ごとの基準。
    fn poly_rank(&self, s: usize) -> PolyRank {
        use std::cmp::Reverse as V;
        if let Some(v) = self.poly.borrow().get(&s) {
            return v.clone();
        }
        let m = self.m;
        let at = &m.systems[s];
        let name = self.ring_name(s).ok();
        let comp = name.as_ref().and_then(|n| n.comps.first());
        let blocks = rings::blocks(m, at);
        let r: PolyRank = if m.pairs.contains_key(&s) {
            (4, V(0), Vec::new(), None)
        } else if blocks.len() > 1 {
            // スピロ: スピロ縮合の多いもの、単環だけのもの
            (0, V(blocks.len()), vec![usize::from(blocks.iter().any(|b| rings::block_bonds(m, b).len() > b.len()))], None)
        } else if rings::block_bonds(m, at).len() == at.len() {
            (0, V(0), Vec::new(), None)
        } else if comp.is_some_and(|c| c.style == rings::Style::Mancude) {
            if crate::fused::names(m, at).is_empty() { (2, V(0), Vec::new(), None) } else { (1, V(0), Vec::new(), Some(crate::fused::rank(m, at))) }
        } else {
            // von Baeyer: 記述子の数の低いもの (主な数、次に橋の位置)
            let text = comp.map(|c| c.name.clone()).unwrap_or_default();
            let inner = text.split(['[', ']']).nth(1).unwrap_or_default();
            let (mut sizes, mut sup) = (Vec::new(), Vec::new());
            for part in inner.split('.') {
                let (a, b) = part.split_once("^{").unwrap_or((part, ""));
                sizes.extend(a.parse::<usize>().ok());
                sup.extend(b.trim_end_matches('}').split(',').filter_map(|x| x.parse::<usize>().ok()));
            }
            let mut set = sup.clone();
            set.sort();
            (3, V(0), [sizes, set, sup].concat(), None)
        };
        self.poly.borrow_mut().insert(s, r.clone());
        r
    }

    /// 母体を選んで名前を作る。
    fn best_parent(&self, gs: &[&Group], suf: Option<&Suffix>) -> R<String> {
        let m = self.m;
        struct C {
            skel: Skel,
            end: End,
            groups: Vec<usize>,
            anchors: Vec<usize>,
            /// 主特性基と環の陽イオンの数、その元素の順位
            rank: (usize, usize),
        }
        // 接尾語の陽イオンと環の陽イオンは合わせて数える (P-73.7)
        let cat = suf.is_some_and(|s| s.rank == rank::CATION) && self.cationic();
        // 骨格の陰イオンを数える (P-72.7)
        let ani = suf.is_some_and(|s| s.rank == rank::ANION_HYDRIDE);
        let ionic = ani || cat && gs.is_empty();
        let amine = u8::from(suf.is_some_and(|s| !s.on.is_empty()));
        // 倍数命名のための、母体と主特性基の原子、エステルのアルキル基の原子
        let sets = |v: &[C]| -> Vec<(BTreeSet<usize>, BTreeSet<usize>)> {
            v.iter()
                .map(|c| {
                    let mut core: BTreeSet<usize> = match &c.skel {
                        Skel::Ring(s) => m.systems[*s].iter().copied().collect(),
                        Skel::Chain(p) => p.iter().copied().collect(),
                    };
                    let mut alkyl = BTreeSet::new();
                    for &i in &c.groups {
                        core.extend(gs[i].core.iter().copied());
                        for &(o, r, _) in &gs[i].esters {
                            alkyl.extend([r]);
                            alkyl.extend(m.branch(r, o));
                        }
                    }
                    (core, alkyl)
                })
                .collect()
        };
        let mut cands: Vec<C> = Vec::new();
        // ---- 環 ----
        for s in 0..m.systems.len() {
            let mut anchors = Vec::new();
            let mut idx = Vec::new();
            for (i, g) in gs.iter().enumerate() {
                if let Some(&a) = g.anchors.iter().find(|&&a| m.sys_of[a] == Some(s)) {
                    anchors.push(a);
                    idx.push(i);
                }
            }
            let ions = if cat { self.ring_cations(s) } else if ani { m.systems[s].iter().copied().filter(|&a| self.hot(a, true)).collect() } else { Vec::new() };
            let end = match suf {
                None => End::None,
                Some(_) if idx.is_empty() && !ions.is_empty() => End::None,
                Some(s) if !s.on.is_empty() => End::On(s.on.into()),
                Some(s) if !s.add.is_empty() => End::Add(s.add.into()),
                _ => continue,
            };
            if suf.is_some() && idx.is_empty() && ions.is_empty() {
                continue;
            }
            let el = if idx.is_empty() { ions.iter().map(|&a| cation_rank(m.el(a))).min().unwrap_or(0) } else { 0 };
            cands.push(C { skel: Skel::Ring(s), end, rank: (idx.len() + ions.len(), el), groups: idx, anchors });
        }
        let ring_best = cands.iter().map(|c| c.rank.0).max().unwrap_or(0);
        // ---- 鎖 ----
        let gc: HashSet<usize> = gs.iter().filter_map(|g| g.c).collect();
        let mut chain_best = 0usize;
        let mut chains: Vec<C> = Vec::new();
        if let Some(sf) = suf.filter(|s| !s.term.is_empty()) {
            let ok = |v: usize| self.chain_c(v) && !gc.contains(&v) || gc.contains(&v);
            for (i, g) in gs.iter().enumerate() {
                let c = g.c.unwrap();
                if g.anchors.iter().any(|&a| m.in_ring(a)) {
                    continue;
                }
                for p in self.chain_paths(c, &ok) {
                    // 途中に別の主特性基の炭素は入らない (末端だけ)
                    if p.len() > 2 && p[1..p.len() - 1].iter().any(|a| gc.contains(a)) {
                        continue;
                    }
                    let e = *p.last().unwrap();
                    let mut idx = vec![i];
                    let mut anchors = vec![c];
                    if p.len() > 1 {
                        if let Some(j) = gs.iter().position(|g| g.c == Some(e)) {
                            if j < i {
                                continue;
                            }
                            idx.push(j);
                            anchors.push(e);
                        }
                    }
                    chain_best = chain_best.max(idx.len());
                    chains.push(C { skel: Skel::Chain(p), end: End::Term(sf.term.into()), rank: (idx.len(), 0), groups: idx, anchors });
                }
            }
        }
        let on_mode = ionic || suf.is_none_or(|s| !s.on.is_empty() || !s.add.is_empty());
        if on_mode {
            // 主特性基の付く鎖 (add の形は、末端の形で書けないか、3 つ以上付くときだけ)
            let hot: Vec<(usize, usize)> = (0..m.atoms.len()).filter(|&a| ionic && self.hot(a, ani) && !m.in_ring(a)).map(|a| (a, a)).collect();
            let anch: Vec<(usize, usize)> = if ionic { hot } else { gs.iter().enumerate().flat_map(|(i, g)| g.anchors.iter().filter(|&&a| m.is_c(a) && !m.in_ring(a)).map(move |&a| (i, a))).collect() };
            let has_term = suf.is_some_and(|s| !s.term.is_empty());
            let ok = |v: usize| self.chain_c(v) && !(has_term && gc.contains(&v));
            let starts: Vec<usize> = (0..m.atoms.len()).filter(|&a| ok(a)).collect();
            if starts.len() <= 400 {
                for &s in &starts {
                    if suf.is_some() && !self.reaches(s, &anch, &ok) {
                        continue;
                    }
                    for p in self.chain_paths(s, &ok) {
                        if p[0] > *p.last().unwrap() {
                            continue;
                        }
                        let mut idx: Vec<usize> = Vec::new();
                        let mut anchors = Vec::new();
                        for &(i, a) in &anch {
                            if p.contains(&a) && !idx.contains(&i) {
                                idx.push(i);
                                anchors.push(a);
                            }
                        }
                        let n = idx.len();
                        if suf.is_some() && (n == 0 || has_term && (n < 3 || n <= chain_best)) || n < chain_best && suf.is_some() {
                            continue;
                        }
                        let end = match suf {
                            None => End::None,
                            Some(s) if !s.on.is_empty() => End::On(s.on.into()),
                            Some(_) if ionic => End::None,
                            Some(s) => End::Add(s.add.into()),
                        };
                        if !has_term {
                            chain_best = chain_best.max(n);
                        }
                        if ionic {
                            idx.clear();
                            anchors.clear();
                        }
                        chains.push(C { skel: Skel::Chain(p), end, rank: (n, 0), groups: idx, anchors });
                    }
                }
            }
        }
        let cm = chains.iter().map(|c| c.rank.0).max().unwrap_or(0);
        // 環が鎖より上位 (主特性基の数が同じなら)
        // (`2-(pyridin-1-ium-1-yl)ethan-1-aminium`: 陽イオンの数が同じなら接尾語のあるほう)
        let tie = cat && !ionic && cm > 0 && cm == ring_best && cands.iter().all(|c| c.rank.0 < cm || c.groups.is_empty());
        // 環より主特性基の多い、骨格置換命名の鎖 (`3,6,9,12-tetraoxatetradecane-1,14-dioic acid`)
        let many = suf.is_some() && !cands.is_empty() && cm <= ring_best && gs.len() > ring_best && !self.long_chains(gs, suf, ring_best + 1).is_empty();
        if cands.is_empty() || cm > ring_best || tie || many {
            self.picked.set((std::cmp::Reverse(cm), if ionic { cation_rank("C") } else { 0 }, amine));
            let core: HashSet<usize> = gs.iter().flat_map(|g| g.core.iter().copied()).collect();
            chains.retain(|c| c.rank.0 == cm);
            let k = |c: &C| {
                let Skel::Chain(p) = &c.skel else { unreachable!() };
                let (u, d) = self.unsat(p);
                // `…-N-methylpropanamide`: N の置換基も数える (P-45.2.1)
                let on = if self.opt.full { 0 } else { c.groups.iter().zip(&c.anchors).map(|(&i, &a)| self.tag_subs(gs[i], a)).sum() };
                (p.len(), u, d, std::cmp::Reverse(if ionic { self.chain_locs(p, &p.iter().copied().filter(|&a| self.hot(a, ani)).collect::<Vec<_>>()) } else { self.chain_locs(p, &c.anchors) }), self.n_subs(p, &core, None) + on)
            };
            let best = chains.iter().map(k).max();
            chains.retain(|c| Some(k(c)) == best);
            cands = chains;
            // 骨格置換命名は倍数命名より先 (P-51.1.4)
            let long = self.long_chains(gs, suf, if many { ring_best + 1 } else { cm });
            if !long.is_empty() {
                cands = long.into_iter().map(|(p, end, groups, anchors)| C { skel: Skel::Chain(p), end, rank: (groups.len(), 0), groups, anchors }).collect();
            } else if let Some(t) = suf.and_then(|_| self.multiplicative(&sets(&cands))) {
                return Ok(t);
            }
        } else {
            let first = |c: &C| (std::cmp::Reverse(c.rank.0), c.rank.1, if c.groups.is_empty() { 2 } else { amine });
            let top = cands.iter().map(first).min().unwrap();
            cands.retain(|c| first(c) == top);
            self.picked.set(top);
            let k = |c: &C| {
                let Skel::Ring(s) = c.skel else { unreachable!() };
                self.ring_seniority(s)
            };
            let ring = |c: &C| if let Skel::Ring(s) = c.skel { s } else { unreachable!() };
            // 水素化の度合い (P-44.4.1.1) より先に、多環系の型と縮合の仕方を比べる
            let shape = |c: &C| {
                let mut x = k(c);
                x.7 = 0;
                x
            };
            if !self.opt.full && cands.len() > 1 {
                let best = cands.iter().map(shape).min();
                cands.retain(|c| Some(shape(c)) == best);
                if cands.len() > 1 && cands.iter().any(|c| m.systems[ring(c)].len() > 6) {
                    let best = cands.iter().map(|c| self.poly_rank(ring(c))).min();
                    cands.retain(|c| Some(self.poly_rank(ring(c))) == best);
                }
            }
            let best = cands.iter().map(k).min();
            cands.retain(|c| Some(k(c)) == best);
            if let Some(t) = self.multiplicative(&sets(&cands)) {
                return Ok(t);
            }
        }
        if cands.is_empty() {
            return Err(NameError::Unsupported("no parent hydride".into()));
        }
        cands.truncate(SMALL);
        // 立体 (Z, R の多いもの、位置の小さいもの) はアルファベット順の後 (P-45.6)
        type Stereo = Vec<(std::cmp::Reverse<usize>, Vec<Loc>)>;
        let ester = !self.opt.full && cands.len() > 1 && suf.is_some_and(|s| !(rank::ANHYDRIDE..=rank::PEROXYANHYDRIDE).contains(&s.rank));
        type Order = (String, Vec<(bool, u32)>);
        let mut best: Option<(Vec<Vec<Loc>>, Vec<AlcoholRank>, Order, Stereo, String)> = None;
        let mut err = None;
        for c in cands {
            let used: Vec<&Group> = c.groups.iter().map(|&i| gs[i]).collect();
            let r = self.finish(&c.skel, c.end, &used, c.anchors, suf.filter(|_| !used.is_empty()));
            match r {
                Ok((mut score, text)) => {
                    let st: Stereo = score.split_off(score.len() - 6).into_iter().map(|l| (std::cmp::Reverse(l.len()), l)).collect();
                    // P-45.5: アルファベット順で先の名前
                    let mut alc: Vec<AlcoholRank> = used.iter().filter(|_| ester).flat_map(|g| &g.esters).filter(|e| m.atoms[e.1].iso != Some(crate::mol::LINK)).map(|e| self.alcohol_rank(e.1)).collect();
                    alc.sort();
                    // (同じ順位のものの数と、単位の外へのつなぎは比べない: `ethane-1,2-diyl bis[3-(…)propanoate]`)
                    alc.dedup();
                    let order = (crate::text::alpha_key(&text), if self.opt.full { vec![] } else { crate::text::number_key(&text) });
                    let k = (score, alc, order, st, text);
                    if best.as_ref().is_none_or(|b| k < *b) {
                        best = Some(k);
                    }
                }
                Err(e) => err = Some(e),
            }
        }
        best.map(|b| b.4).ok_or_else(|| err.unwrap())
    }

    /// 主特性基を `most` 個以上もつ、骨格置換命名の鎖。
    #[allow(clippy::type_complexity)]
    fn long_chains(&self, gs: &[&Group], suf: Option<&Suffix>, most: usize) -> Vec<(Vec<usize>, End, Vec<usize>, Vec<usize>)> {
        let m = self.m;
        let all: Vec<usize> = (0..m.atoms.len()).filter(|&a| !m.in_ring(a)).collect();
        // 主特性基と、鎖の中でのその炭素
        let on = |p: &[usize]| -> Vec<(usize, usize)> {
            let Some(suf) = suf else { return vec![] };
            let end = [p[0], *p.last().unwrap()];
            gs.iter()
                .enumerate()
                .filter(|(_, g)| !g.core.iter().any(|a| p.contains(a) && g.c != Some(*a)))
                .filter_map(|(i, g)| match g.c {
                    Some(c) => (!suf.term.is_empty() && end.contains(&c)).then_some((i, c)),
                    None => g.anchors.iter().find(|&&a| m.is_c(a) && p.contains(&a)).map(|&a| (i, a)),
                })
                .collect()
        };
        let also: HashSet<usize> = gs.iter().flat_map(|g| g.c.into_iter().chain(g.anchors.iter().copied().filter(|_| g.c.is_none()))).collect();
        let v = self.a_chains(&all, &HashSet::new(), &also, &|p| {
            // 接尾語にしない主特性基の炭素が鎖にない (両端が主特性基なら途中にあってよい:
            // `3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate`)
            let on = on(p);
            let left = p.iter().any(|a| gs.iter().enumerate().any(|(i, g)| g.c == Some(*a) && !on.iter().any(|x| x.0 == i)));
            let n = on.len();
            ((!left || n > 1) && (suf.is_none() || n >= most.max(1))).then_some(n)
        });
        let term = suf.is_some_and(|s| !s.term.is_empty());
        v.into_iter()
            .map(|p| {
                let (groups, anchors) = on(&p).into_iter().unzip();
                let end = match suf {
                    None => End::None,
                    Some(s) if term => End::Term(s.term.into()),
                    // `2,5,8-trioxadecane-10-sulfonic acid`
                    Some(s) if s.on.is_empty() => End::Add(s.add.into()),
                    Some(s) => End::On(s.on.into()),
                };
                (p, end, groups, anchors)
            })
            .collect()
    }

    fn reaches(&self, s: usize, anch: &[(usize, usize)], ok: &dyn Fn(usize) -> bool) -> bool {
        self.chain_paths(s, ok).iter().any(|p| anch.iter().any(|x| x.1 == *p.last().unwrap()))
    }

    /// 母体 + 主特性基 + エステルの語・後ろの語。
    fn finish(&self, skel: &Skel, end: End, used: &[&Group], anchors: Vec<usize>, suf: Option<&Suffix>) -> R<(Vec<Vec<Loc>>, String)> {
        let n = used.len();
        let mut extra = Vec::new();
        let mut core: HashSet<usize> = HashSet::new();
        let mut ez = Vec::new();
        // 同じ原子に付いた窒素は `N` と `N'` で区別する (`N-ethyl-N-methylethene-1,1-diamine`)。
        // 置換基の多いものから
        let ends = |g: &Group| g.tags.iter().flat_map(|t| &self.m.adj[t.0]).count();
        let mut turn: Vec<usize> = (0..n).collect();
        // 数が同じなら、先に引用する基の付いたほうから
        let texts = |g: &Group| {
            let far = g.tags.iter().flat_map(|t| self.m.adj[t.0].iter().map(move |x| (t.0, *x))).filter(|(_, x)| !g.core.contains(&x.0) && !g.anchors.contains(&x.0));
            let mut v: Vec<(String, String)> = far.filter_map(|(at, x)| self.sub(x.0, at, x.1, None).ok()).map(|s| (crate::text::alpha_key(&s.text), s.text)).collect();
            v.sort();
            v
        };
        let twin = (1..n).any(|i| anchors[..i].contains(&anchors[i]));
        turn.sort_by_cached_key(|&i| (std::cmp::Reverse(ends(used[i])), if twin { texts(used[i]) } else { vec![] }));
        let alone = anchors.iter().all(|&a| a == anchors[0]);
        for i in 0..n {
            let (g, a) = (used[i], anchors[i]);
            let primes = turn.iter().take_while(|&&t| t != i).filter(|&&t| anchors[t] == a).count();
            core.extend(g.core.iter().copied());
            for &(at, tag) in &g.tags {
                let tag = if tag == "N" { ["N", "N'", "N''", "N'''"][primes.min(3)] } else { tag };
                for &(b, o) in &self.m.adj[at] {
                    if g.core.contains(&b) || b == a && g.c.is_none() {
                        continue;
                    }
                    let z = if o == 2 { self.m.ez.get(&key(at, b)).copied() } else { None };
                    extra.push((At2 { tag, pos: (n > 1 && !alone).then_some(a) }, self.sub(b, at, o, z)?));
                }
            }
            if let Some(z) = g.ez {
                ez.push((a, z));
            }
        }
        if let End::Term(_) = end {
            // 末端の炭素は母体の一部
            for g in used {
                core.remove(&g.c.unwrap());
            }
        }
        let iso = suf.map_or(String::new(), |s| nuclides(&s.iso[usize::from(!matches!(end, End::Term(_)))], n));
        let job = Job { skel, anchors: anchors.clone(), end, core, from: None, extra, ez, iso };
        let b = self.build(&job)?;
        let plain = b.plain();
        let mut text = b.text;
        let Some(suf) = suf else { return Ok((b.score, text)) };
        if !suf.tail.is_empty() {
            text.push(' ');
            text.push_str(&if n > 1 { format!("{}{}", di(n), suf.tail) } else { suf.tail.to_string() });
        }
        // 対称な二酸では番号が要らない: `ethyl methyl butanedioate` (P-65.6.3.3.2.1)
        let even = !self.opt.full && n == 2 && plain && match skel {
            Skel::Chain(p) => !suf.term.is_empty() && p.windows(2).all(|w| self.m.order(w[0], w[1]) == 1) && p.iter().all(|&a| self.m.is_c(a)),
            Skel::Ring(s) => text.starts_with("benzene-") && self.m.systems[*s].len() == 6,
        };
        if (rank::ANHYDRIDE..=rank::PEROXYANHYDRIDE).contains(&suf.rank) {
            return Ok((b.score, self.anhydride(used, &text, even)?));
        }
        if used.iter().any(|g| !g.esters.is_empty()) {
            let none = HashMap::new();
            let mut rs = Vec::new();
            for (g, &a) in used.iter().zip(&anchors) {
                for &(o, r, tag) in &g.esters {
                    rs.push((a, tag, self.sub(r, o, 1, None)?));
                }
            }
            let words = self.ester_words(&rs, if even { &none } else { &b.num }, n)?;
            text = format!("{words} {text}");
        }
        Ok((b.score, text))
    }

    fn anhydride(&self, used: &[&Group], acid: &str, even: bool) -> R<String> {
        if used.len() != 1 {
            return self.polyanhydride(used, acid, even);
        }
        let &(o, r, tag) = &used[0].esters[0];
        let c = used[0].c.unwrap();
        let peroxy = matches!(tag, "OO" | "SS" | "SeSe" | "TeTe");
        let word = match tag {
            "OO" => "peroxyanhydride",
            "SS" => "dithioperoxyanhydride",
            "S" => "thioanhydride",
            "Se" => "selenoanhydride",
            "Te" => "telluroanhydride",
            "SeSe" => "diselenoperoxyanhydride",
            "TeTe" => "ditelluroperoxyanhydride",
            _ => "anhydride",
        };
        let far = if peroxy { self.m.others(o, c).first().map_or(o, |x| x.0) } else { o };
        let a1 = if acid.is_empty() { return Err(NameError::Unsupported("anhydride".into())) } else { self.acid_word(c, o)? };
        let a2 = self.acid_word(r, far)?;
        Ok(anhydride_words([a1, a2], word))
    }

    /// `diacetic butanedioic dianhydride`, `acetic butanedioic propanoic dianhydride` (P-65.7.6)。
    /// 番号の要るもの (`4-… 2-methylbutanedioic 1-propanoic dianhydride`) は書かない。
    fn polyanhydride(&self, used: &[&Group], acid: &str, even: bool) -> R<String> {
        let no = || NameError::Unsupported("polyanhydride".into());
        if self.opt.full || acid.is_empty() || used.iter().any(|g| !g.esters[0].2.is_empty()) {
            return Err(no());
        }
        let mut far = used.iter().map(|g| self.acid_word(g.esters[0].1, g.esters[0].0)).collect::<R<Vec<_>>>()?;
        far.sort_by_key(|x| crate::text::alpha_key(&x.0));
        let k = ["di", "tri", "tetra"].get(far.len() - 2).ok_or_else(no)?;
        if far.iter().all(|x| x.0 == far[0].0) {
            // `di(but-2-enoic)`
            let sub = Sub { simple: !far[0].1, text: far[0].0.clone(), amido: None, unit: false };
            let many = if sub.simple && sub.text.contains('-') { format!("{k}({})", sub.text) } else { times(far.len(), &sub, false) };
            return Ok(format!("{many} {acid} {k}anhydride"));
        }
        if !even || far.len() != 2 {
            return Err(no());
        }
        Ok(format!("{} {acid} {} dianhydride", far[0].0, far[1].0))
    }

    /// 無水物の片方の酸の語 (`acetic`, `cyclohexanecarboxylic`) と、置換基があるか。
    pub(crate) fn acid_word(&self, c: usize, o: usize) -> R<(String, bool)> {
        let a = self.acyl_sub(c, o, "oic", "carboxylic")?.ok_or_else(|| NameError::Unsupported("anhydride part".into()))?;
        Ok((a.text, !a.unit))
    }

    fn ester_words(&self, rs: &[(usize, &'static str, Sub)], num: &HashMap<usize, Loc>, n: usize) -> R<String> {
        let mut by: Vec<(String, usize, String)> = Vec::new();
        for (_, _, s) in rs {
            let k = crate::text::alpha_key(&s.text);
            if let Some(x) = by.iter_mut().find(|x| x.2 == s.text) {
                x.1 += 1;
            } else {
                by.push((k, 1, s.text.clone()));
            }
        }
        by.sort();
        let simple = |t: &str| rs.iter().any(|r| r.2.text == t && r.2.simple);
        let tag = rs[0].1;
        // 同じ原子に付いた酸の基は区別できない (`ethyl methyl methanedisulfonate`)
        let many = by.len() > 1 && n > 1 && rs.iter().any(|r| r.0 != rs[0].0);
        let mut out = Vec::new();
        for (_, k, t) in &by {
            let body = if *k > 1 { times(*k, &rs.iter().find(|r| r.2.text == *t).unwrap().2, false) } else { t.clone() };
            let body = if many {
                let locs: Vec<Loc> = rs.iter().filter(|r| r.2.text == *t).filter_map(|r| num.get(&r.0).cloned()).collect();
                if locs.len() == *k {
                    let mut l = locs;
                    l.sort();
                    format!("{}-{}", join(&l), if *k == 1 && !simple(t) { wrap(t) } else { body })
                } else {
                    body
                }
            } else if !tag.is_empty() && by.len() == 1 {
                format!("{}-{}", vec![tag; *k].join(","), if *k == 1 && !simple(t) { wrap(t) } else { body })
            } else {
                body
            };
            out.push(body);
        }
        Ok(out.join(" "))
    }

    // ------------------------------------------------------------------
    // 母体 1 つの組み立て
    // ------------------------------------------------------------------

    fn build(&self, j: &Job) -> R<Built> {
        let m = self.m;
        let first = self.low.take();
        let atoms: Vec<usize> = match j.skel {
            Skel::Ring(s) => m.systems[*s].clone(),
            Skel::Chain(p) => p.clone(),
        };
        let inside = |a: usize, b: usize| match j.skel {
            Skel::Ring(s) => m.sys_of[b] == Some(*s) && (m.ring_bond.contains(&key(a, b)) || m.pairs.get(s).is_some_and(|p| p.joints.iter().any(|j| *j == [a, b] || *j == [b, a]))),
            Skel::Chain(p) => p.windows(2).any(|w| (w[0], w[1]) == (a, b) || (w[1], w[0]) == (a, b)),
        };
        let achain = matches!(j.skel, Skel::Chain(p) if self.is_achain(p));
        // ---- 置換基と立体 ----
        let mut subs: Vec<(usize, Sub)> = Vec::new();
        let mut ez: Vec<(usize, Option<usize>, char)> = j.ez.iter().map(|x| (x.0, None, x.1)).collect();
        for &a in &atoms {
            for &(b, o) in &m.adj[a] {
                let z = if o == 2 { m.ez.get(&key(a, b)).copied() } else { None };
                if inside(a, b) {
                    if let Some(z) = z.filter(|_| a < b) {
                        ez.push((a, Some(b), z));
                    }
                    continue;
                }
                if Some(b) == j.from || j.core.contains(&b) {
                    continue;
                }
                subs.push((a, self.sub(b, a, o, None)?));
                if let Some(z) = z {
                    ez.push((a, None, z));
                }
            }
        }
        let rs: Vec<(usize, char)> = atoms.iter().filter_map(|&a| m.atoms[a].rs.map(|c| (a, c))).collect();
        // `butanoylium` の電荷は接尾語に含まれる
        let ylium_end = matches!(&j.end, End::Term(w) if w == "oylium");
        let charged: Vec<usize> = atoms.iter().copied().filter(|&a| m.atoms[a].q != 0 && !(ylium_end && j.anchors.contains(&a))).collect();
        // 同位体 (原子, 元素, 質量数)。骨格に付いた水素の同位体も接頭語でなくここに書く (P-82.2.1)
        let mut iso: Vec<(usize, String, u16)> = atoms.iter().flat_map(|&a| m.nuclides([a].into_iter()).into_iter().map(move |(e, i)| (a, e, i))).collect();
        let cold = iso.len();
        // `(N-2H1)acetamide`, `(N-2H2)aniline` (P-82.2.5)、`(O-2H)acetic acid` (P-82.2.4)
        let mut hot: Vec<(String, u16, Option<usize>)> = Vec::new();
        let mut unmarked;
        let mut j = j;
        if !self.opt.full {
            let acid = matches!(&j.end, End::Term(w) if w == "oic acid" && atoms.len() <= 2) || matches!((&j.end, j.skel), (End::Add(w), Skel::Ring(_)) if w == "carboxylic acid") && self.is_benzene(&atoms) || matches!((&j.end, j.skel), (End::On(w), Skel::Ring(_)) if w == "ol") && self.is_benzene(&atoms);
            let only = |t: &str| [1, 2, 3].into_iter().find(|k| t == format!("({k}H)"));
            let marks = j.extra.iter().any(|x| x.0.tag.starts_with('N') && hydron(&x.1.text).is_some());
            if marks || acid && j.anchors.len() == 1 && only(&j.iso).is_some() {
                unmarked = j.clone();
                if let Some(k) = only(&j.iso).filter(|_| acid && j.anchors.len() == 1) {
                    hot.push(("O".into(), k, None));
                    unmarked.iso.clear();
                }
                unmarked.extra.retain(|(t, s)| {
                    let k = hydron(&s.text).filter(|_| t.tag.starts_with('N'));
                    hot.extend(k.map(|k| (t.tag.to_string(), k, t.pos)));
                    k.is_none()
                });
                j = &unmarked;
            }
            subs.retain(|(a, s)| {
                let k = hydron(&s.text);
                iso.extend(k.map(|k| (*a, "H".to_string(), k)));
                k.is_none()
            });
        }
        let heavy = |a: usize| m.adj[a].iter().filter(|x| m.el(x.0) == "H" && m.atoms[x.0].iso.is_some_and(|i| i <= 3)).count();
        // `(2H3)acetonitrile`, `(2H5)phenyl`: 置換できる水素がすべて同じ同位体で、ほかに何も付いていない (P-82.6.1.3)
        let same = |el: &str| {
            let mut v = iso.iter().filter(|x| x.1 == el).map(|x| x.2);
            v.next().is_none_or(|f| v.all(|x| x == f))
        };
        let cs = iso.iter().filter(|x| x.1 == "C").count();
        // (炭素も: `(13C6)benzene`)
        let every = iso.iter().all(|x| x.1 == "H" || x.1 == "C") && same("H") && same("C") && (cs == 0 || cs == atoms.iter().filter(|&&a| m.is_c(a)).count())
            && (iso.len() == cs || atoms.iter().all(|&a| m.atoms[a].h == 0));
        // (`(1,2,3,4,5,6-13C6)benzoic acid`: カルボキシ基の炭素も数えられるので省かない)
        let covered = !iso.is_empty() && every && !(cs > 0 && matches!(j.end, End::Add(_))) && hot.is_empty() && subs.is_empty() && j.extra.is_empty() && charged.is_empty() && rs.is_empty() && ez.is_empty()
            && !matches!(&j.end, End::Term(w) | End::Add(w) if ["amid", "imid", "hydraz"].iter().any(|x| w.contains(x)));
        // ---- 番号の候補 ----
        let ring = if let Skel::Ring(s) = j.skel { Some(self.ring_name(*s)?) } else { None };
        let mut numberings: Vec<Vec<Num>> = Vec::new();
        match (&ring, j.skel) {
            (Some(r), _) => numberings = r.nums.clone(),
            (None, Skel::Chain(p)) => {
                let f: Num = p.iter().enumerate().map(|(i, &a)| (a, Loc::num(i + 1))).collect();
                let b: Num = p.iter().rev().enumerate().map(|(i, &a)| (a, Loc::num(i + 1))).collect();
                let term = matches!(j.end, End::Term(_));
                if !term || j.anchors.contains(&p[0]) {
                    numberings.push(vec![f]);
                }
                if p.len() > 1 && (!term || j.anchors.contains(p.last().unwrap())) {
                    numberings.push(vec![b]);
                }
                if achain {
                    // 番号はヘテロ原子で決まる (P-15.4.3.2)
                    numberings = [p.clone(), p.iter().rev().copied().collect()].iter().map(|p: &Vec<usize>| vec![p.iter().enumerate().map(|(i, &a)| (a, Loc::num(i + 1))).collect()]).collect();
                    let best = numberings.iter().map(|n| rings::hetero_key(m, &n[0])).min();
                    numberings.retain(|n| Some(rings::hetero_key(m, &n[0])) == best);
                }
            }
            _ => unreachable!(),
        }
        let at = |n: &[Num], a: usize| -> Loc { n.iter().find_map(|x| x.get(&a)).cloned().unwrap_or_else(|| Loc::num(0)) };
        let anchor_shown = !matches!(j.end, End::Term(_) | End::None);
        let items = subs.len() + charged.len() + if covered { 0 } else { iso.len() } + if anchor_shown { j.anchors.len() } else { 0 };
        let mut best: Option<(Vec<Vec<Loc>>, Vec<Num>, Vec<Hydro>)> = None;
        let mut err = None;
        for n in &numberings {
            let hy: Vec<Hydro> = match &ring {
                Some(r) => match r.comps.iter().enumerate().map(|(i, c)| self.hydro(c, &n[i], j, r).map(|h| Hydro { yne: self.ynes(c), ..h })).collect::<R<Vec<_>>>() {
                    Ok(h) => h,
                    Err(e) => {
                        err = Some(e);
                        continue;
                    }
                },
                None => vec![],
            };
            let l = |v: Vec<usize>| {
                let mut v: Vec<Loc> = v.into_iter().map(|a| at(n, a)).collect();
                v.sort();
                v
            };
            let (dbl, trp) = self.multiple(&atoms, &inside, n, ring.as_ref());
            let mut ene: Vec<Loc> = dbl.iter().chain(&trp).map(|x| x.0.clone()).collect();
            // P-31.1.4.2: `1(9)` の形が少ない、括弧の外のロカントが小さい、全部のロカントが小さい
            let gaps = dbl.iter().chain(&trp).filter(|x| x.1.contains('(')).count();
            let mut whole: Vec<Loc> = dbl.iter().chain(&trp).flat_map(|x| if x.1.contains('(') { vec![at(n, x.2), at(n, x.3)] } else { vec![x.0.clone()] }).collect();
            whole.sort();
            let mut unsat = l(hy.iter().flat_map(|h| h.hydro.iter().chain(&h.added).chain(&h.yne).copied()).collect());
            unsat.append(&mut ene);
            unsat.sort();
            let tagged = |t: &At2| At::Tag(t.pos.map_or(t.tag.to_string(), |a| format!("{}{}", t.tag, at(n, a))));
            let (low, cited) = Prefixes::new(subs.iter().map(|(a, s)| (At::Loc(at(n, *a)), s.clone())).chain(j.extra.iter().map(|(t, s)| (tagged(t), s.clone()))).collect()).low();
            // 立体だけの違う接頭語の順は、母体の立体より後 (P-31.1.4.3.4): `(2Z,5Z,7S,11Z)-5-[(2E)-…]-9-[(2Z)-…]`
            let (cited, marks) = if self.opt.full || cited.len() < 2 || !subs.iter().any(|x| x.1.text.starts_with('(') || x.1.text.contains("[(")) {
                (cited, vec![])
            } else {
                let bare = |s: &Sub| Sub { text: crate::text::flat(&s.text), ..s.clone() };
                (Prefixes::new(subs.iter().map(|(a, s)| (At::Loc(at(n, *a)), bare(s))).chain(j.extra.iter().map(|(t, s)| (tagged(t), bare(s)))).collect()).low().1, cited)
            };
            let mut st: Vec<Loc> = rs.iter().filter(|x| matches!(x.1, 'R' | 'r')).map(|x| at(n, x.0)).collect();
            st.sort();
            let mut zs: Vec<Loc> = ez.iter().filter(|x| x.2 == 'Z').map(|x| at(n, x.0)).collect();
            zs.sort();
            zs.push(Loc::num(9999));
            // 同位体だけによる不斉中心は、同位体の位置より後
            let mut fixed: Vec<Loc> = rs.iter().filter(|x| matches!(x.1, 'R' | 'r') && !(heavy(x.0) > 0 && m.atoms[x.0].h > 0)).map(|x| at(n, x.0)).collect();
            fixed.sort();
            fixed.push(Loc::num(9999));
            let nuclides: Vec<Loc> = {
                let mut v: Vec<_> = iso.iter().map(|x| (std::cmp::Reverse((name2struct::writers::cip::atomic_number(&x.1), x.2)), at(n, x.0))).collect();
                v.sort();
                v.into_iter().map(|x| x.1).collect()
            };
            // 骨格の電荷の中心は接尾語より先 (P-70.3.3.2.2, P-73.5.3.2)、遊離原子価と `yl` よりは後 (P-72.6, P-75)
            let ends = l(if anchor_shown { j.anchors.clone() } else { vec![] });
            let valence = matches!(&j.end, End::Yl(_)) || matches!(&j.end, End::On(w) if w.starts_with("yl"));
            // (電荷のない母体は後: `3-[…boranuidyl]-1-methyl-1H-imidazol-3-ium`)
            let ions = if charged.is_empty() { vec![Loc::num(9999)] } else { l(charged.clone()) };
            let (ends, ions) = if valence || self.opt.full { (ends, ions) } else { (ions, ends) };
            // 環のヘテロ原子のロカント: 組として、次に元素の順に (P-44.4.1 (e)(f))
            let mut het: Vec<usize> = if ring.is_some() && !self.opt.full { atoms.iter().copied().filter(|&a| !m.is_c(a)).collect() } else { vec![] };
            let set = l(het.clone());
            het.sort_by_key(|&a| (rings::a_rank(m.el(a)), at(n, a)));
            let score = vec![
                l(hy.iter().flat_map(|h| h.ind.clone()).collect()),
                set,
                het.iter().map(|&a| at(n, a)).collect(),
                ends,
                ions,
                // つなぐ基の、外側の端 (P-15.3.1.2.2.4): `oxybis(2-chloroethane-2,1-diyl)`
                l(first.into_iter().collect()),
                vec![Loc::num(gaps)],
                unsat,
                whole,
                dbl.iter().map(|x| x.0.clone()).collect(),
                // 接頭語の多い母体 (P-45.2.1): `4-methoxy-N-phenylaniline`
                vec![Loc::num(if self.opt.full { 0 } else { 9999 - (subs.len() + j.extra.len()).min(9999) })],
                // 倍数命名でつなぐ位置は、接頭語より先に小さくする (P-15.3.1.3)
                l(subs.iter().filter(|x| x.1.text == "\u{1}").map(|x| x.0).collect()),
                low,
                cited,
                zs,
                fixed,
                marks,
                // 同位体の多い母体 (P-44.4.1)、小さいロカント、原子番号と質量数の大きいもの (P-82.5.2)
                vec![Loc::num(9999 - iso.len().min(9999))],
                l(iso.iter().map(|x| x.0).collect()),
                nuclides,
                st,
            ];
            // R の数が同じでも空の列が先に来ないように、位置だけを比べる
            if best.as_ref().is_none_or(|b| score < b.0) {
                best = Some((score, n.clone(), hy));
            }
        }
        let Some((score, n, hy)) = best else { return Err(err.unwrap_or_else(|| NameError::Unsupported("no numbering".into()))) };
        // ---- 文字列 ----
        let (dbl, trp) = self.multiple(&atoms, &inside, &n, ring.as_ref());
        let plain_carbocycle = match &ring {
            Some(r) => r.comps.len() == 1 && atoms.iter().all(|&a| m.is_c(a)) && rings::block_bonds(m, &atoms).len() == atoms.len() && (r.comps[0].style == Style::Mancude || dbl.is_empty() && trp.is_empty()),
            None => false,
        };
        let single = ring.is_none() && atoms.len() == 1;
        // `N-methyl-1-(pyridin-2-yl)methanamine`: ほかのロカントがあれば 1 も書く
        let sole = single && (j.extra.is_empty() || subs.is_empty());
        // P-14.3.4.6: 置換できる水素が 1 か所にしかない (`phenylacetic acid`, `chloropropanedioic acid`)。
        // アミドやヒドラジドには N の水素もある
        let bare_h = |w: &str| !["amid", "imid", "hydraz"].iter().any(|x| w.contains(x));
        let lone = !self.opt.full && !single && ring.is_none() && j.extra.is_empty() && charged.is_empty() && matches!(&j.end, End::Term(w) if bare_h(w)) && atoms.len() == j.anchors.len() + 1 && dbl.is_empty() && trp.is_empty();
        // P-14.3.4.3: 対称な二酸の 1 置換体 (`chlorobutanedioic acid`)
        // 同位体の位置を書くなら、ほかのロカントも省かない (P-82.6.1.1)
        let marked = !self.opt.full && !(iso.is_empty() && hot.is_empty());
        let lone = lone && !marked;
        let lone = lone || !marked && !self.opt.full && ring.is_none() && j.extra.is_empty() && charged.is_empty() && matches!(&j.end, End::Term(w) if matches!(w.as_str(), "oic acid" | "nitrile" | "al")) && atoms.len() == 4 && j.anchors.len() == 2 && subs.len() == 1 && dbl.is_empty() && trp.is_empty();
        // 環でも同じ (`chlorotrioxetane`, `methyldioxirane`)
        let lone = lone || !marked && !self.opt.full && ring.is_some() && matches!(j.end, End::None) && charged.is_empty() && !subs.is_empty() && atoms.iter().filter(|&&a| !matches!(m.el(a), "O" | "S" | "Se") || m.adj[a].len() > 2).count() == 1;
        // P-14.3.4.5: 置換できる水素がすべて同じ基に替わっている (`octafluoropropanimidamide`)
        let whole = !self.opt.full && iso.len() == cold && !single && charged.is_empty() && subs.len() > 1 && {
            let t = &subs[0].1.text;
            let same = subs.iter().map(|x| &x.1).chain(j.extra.iter().map(|x| &x.1)).all(|s| s.text == *t);
            let ch = j.anchors.iter().all(|&a| !matches!(j.end, End::On(_) | End::Add(_)) || m.adj[a].iter().filter(|x| j.core.contains(&x.0)).all(|x| m.el(x.0) != "N" || m.atoms[x.0].h == 0));
            // (`2,2,2-trifluoroacetamido`: core に N のない `…amido` にも N の水素がある)
            let mut nt = j.core.iter().filter(|&&a| m.el(a) == "N").peekable();
            // (アミドの N も調べる: `heptafluoropropanamide`)
            let far: Vec<usize> = j.anchors.iter().flat_map(|&a| m.adj[a].iter().map(|x| x.0)).filter(|b| m.el(*b) == "N" && !atoms.contains(b)).collect();
            let term = !matches!(&j.end, End::Term(w) if !bare_h(w)) || nt.peek().is_some() && nt.all(|&a| m.atoms[a].h == 0) || !j.extra.is_empty() && !far.is_empty() && far.iter().all(|&a| m.atoms[a].h == 0);
            // `N,2,4-trimethyl-1,3-thiazole-5-carboxamide`: N の基があれば環の位置も書く
            // (`(pentafluorobenzene-1-sulfonyl)amino` のアシル基には N がない。`…sulfonamido` には N の水素がある)
            let mut ns = j.core.iter().filter(|&&a| m.el(a) == "N").peekable();
            let named = !matches!(&j.end, End::Add(w) if !bare_h(w) && (ns.peek().is_none() || ns.any(|&a| m.atoms[a].h > 0)) || !j.extra.is_empty());
            same && ch && term && named && !(matches!(j.end, End::Yl(_)) && ring.is_some() && !plain_carbocycle) && ez.is_empty() && !matches!(t.as_str(), "oxo" | "imino") && !t.ends_with("ylidene") && atoms.iter().all(|&a| m.atoms[a].h == 0 || !m.is_c(a) && ring.is_none())
        } && hy.iter().all(|h| h.hydro.is_empty() && h.ind.is_empty() && h.added.is_empty() && h.yne.is_empty());
        // 倍数命名の単位: つなぐ位置を必ず書く
        let unit = subs.iter().map(|x| &x.1).chain(j.extra.iter().map(|x| &x.1)).any(|s| s.text == "\u{1}");
        let (lone, whole) = (lone && !unit && !achain, whole && !unit && !achain);
        let k_yl = matches!(j.end, End::Yl(1)) && !dbl.is_empty();
        // P-14.3.4.4: `phenylethynyl`, `oxoethenyl` (置換できる位置が 1 か所)
        let two = !self.opt.full && !marked && !unit && !achain && ring.is_none() && atoms.len() == 2 && matches!(j.end, End::Yl(1)) && charged.is_empty() && j.extra.is_empty() && subs.len() == 1 && {
            let a = subs[0].0;
            !j.anchors.contains(&a) && (!trp.is_empty() || !dbl.is_empty() && m.adj[a].iter().filter(|x| x.1 == 2).count() == 2)
        };
        let one = sole || lone || whole || two;
        // P-14.3.4.2 (d): `propene`, `cyclohexene`, `(Z)-cyclooctene`
        let unsat = !self.opt.full && items == 0 && matches!(j.end, End::None) && dbl.len() + trp.len() == 1 && (ring.is_none() && atoms.len() == 3 || ring.as_ref().is_some_and(|r| r.comps.len() == 1 && r.comps[0].style == Style::Ene) && atoms.iter().all(|&a| m.is_c(a)) && rings::block_bonds(m, &atoms).len() == atoms.len());
        let oxirane = !self.opt.full && items == 1 && ring.as_ref().is_some_and(|r| r.comps.len() == 1 && matches!(r.comps[0].name.as_str(), "oxirane" | "thiirane" | "pyrazine")) && hy.iter().all(|h| h.hydro.is_empty()) && !matches!(&j.end, End::Yl(_) if ring.as_ref().is_some_and(|r| r.comps[0].name == "pyrazine")) && charged.is_empty();
        let ocene = !matches!(j.end, End::Yl(_)) && ring.as_ref().is_some_and(|r| crate::ocene::is_name(&r.comps[0].name));
        let omit = single || !unit && oxirane || !unit && !achain && items == 1 && (plain_carbocycle || ocene || ring.is_none() && atoms.len() == 2 && !matches!(j.end, End::Term(_)));
        // 立体
        let mut stereo: Vec<(Loc, char)> = rs.iter().map(|x| (at(&n, x.0), x.1)).collect();
        for &(a, b, z) in &ez {
            let l = at(&n, a);
            stereo.push((b.map_or(l.clone(), |b| at(&n, b).min(l)), z));
        }
        stereo.sort();
        let mut out = String::new();
        if !stereo.is_empty() {
            // (すべて同じ基で置換した環でも、立体の位置は書く: `(1R,2R)-hexafluorocyclobutane-1,2-diyl`)
            // 環の外の C=N だけの E/Z にはロカントを付けない (`(Z)-N'-hydroxybenzene-1-carboximidamide`)
            // `(E)-2-phenylethen-1-yl`: 二重結合が 1 本しかない骨格
            let bare = sole || lone || unsat || !self.opt.full && ring.is_none() && atoms.len() == 2 && rs.is_empty() && !achain && k_yl || rs.is_empty() && stereo.len() == 1 && matches!(j.end, End::Add(_)) && ez.iter().all(|x| x.1.is_none() && j.anchors.contains(&x.0));
            // `[2(2')E]-[2,2'-biindolylidene]`: 環集合をつなぐ二重結合は両端を書く (P-93.5.1.4.2.1)
            let link = ring.as_ref().filter(|r| r.bi && !self.opt.full).and_then(|r| r.links.chunks(2).find(|l| m.ez.contains_key(&key(l[0], l[1])))).map(|l| {
                let (x, y) = (at(&n, l[0]), at(&n, l[1]));
                if x < y { (x, y) } else { (y, x) }
            });
            let show = |l: &Loc| match &link {
                Some((x, y)) if x == l => format!("{x}({y})"),
                _ => l.to_string(),
            };
            let v: Vec<String> = stereo.iter().map(|(l, c)| if bare { c.to_string() } else { format!("{}{c}", show(l)) }).collect();
            out = if link.is_some() { format!("[{}]-", v.join(",")) } else { format!("({})-", v.join(",")) };
        }
        // 接頭語
        let mut list: Vec<(At, Sub)> = subs.iter().map(|(a, s)| (if one { At::None } else { At::Loc(at(&n, *a)) }, s.clone())).collect();
        for (t, s) in &j.extra {
            if whole {
                list.push((At::None, s.clone()));
                continue;
            }
            let tag = match t.pos {
                Some(a) if !one => format!("{}{}", t.tag, at(&n, a)),
                _ => t.tag.to_string(),
            };
            list.push((At::Tag(tag), s.clone()));
        }
        let pre = Prefixes::new(list).text(omit && sole == single);
        let mut body = String::new();
        // hydro と指示水素
        let mut hs: Vec<Loc> = hy.iter().flat_map(|h| h.hydro.iter()).map(|&a| at(&n, a)).collect();
        hs.sort();
        // `3,4-didehydro-1,2,5,6-tetrahydro-…` (P-31.2.4)
        let mut ys: Vec<Loc> = hy.iter().flat_map(|h| h.yne.iter()).map(|&a| at(&n, a)).collect();
        ys.sort();
        if !ys.is_empty() {
            body.push_str(&format!("{}-{}dehydro{}", join(&ys), di(ys.len()), if hs.is_empty() { "" } else { "-" }));
        }
        if !hs.is_empty() {
            // すべての位置が飽和ならロカントを省く (`octahydro-1H-indole`)
            if self.opt.full || hy.len() > 1 || !hy[0].all {
                body.push_str(&format!("{}-", join(&hs)));
            }
            body.push_str(&format!("{}hydro", di(hs.len())));
        }
        let mut is: Vec<Loc> = hy.iter().flat_map(|h| h.ind.iter()).map(|&a| at(&n, a)).collect();
        is.sort();
        let mut hydrogens = String::new();
        if !is.is_empty() {
            hydrogens = format!("{}-", is.iter().map(|l| format!("{l}H")).collect::<Vec<_>>().join(","));
        }
        // `2,3-dihydro(15N)-1H-indole`: 同位体は指示水素の前 (P-82.2.3)
        let mut nuclei = String::new();
        if !iso.is_empty() || !hot.is_empty() {
            let mut by: Vec<((String, u16), Vec<Loc>)> = Vec::new();
            for (tag, mass, pos) in &hot {
                let l = Loc { n: 0, s: format!("{tag}{}", pos.map_or(String::new(), |a| at(&n, a).to_string())), primes: 0 };
                let t = ("H".to_string(), *mass);
                match by.iter_mut().find(|x| x.0 == t) {
                    Some(x) => x.1.push(l),
                    None => by.push((t, vec![l])),
                }
            }
            for (a, el, mass) in &iso {
                let (a, t) = (*a, (el.clone(), *mass));
                match by.iter_mut().find(|x| x.0 == t) {
                    Some(x) => x.1.push(at(&n, a)),
                    None => by.push((t, vec![at(&n, a)])),
                }
            }
            by.sort();
            let all: Vec<String> = by
                .into_iter()
                .map(|((el, mass), mut l)| {
                    let t = format!("{mass}{el}");
                    l.sort();
                    // 同じ原子に 2 つ以上付けられるなら、1 つでも数を書く (`(2-2H1)ethan-1-ol`, P-82.2.1)
                    let one = el == "H" && iso.iter().any(|x| x.1 == "H" && x.2 == mass && usize::from(m.atoms[x.0].h) + heavy(x.0) > 1);
                    let c = if l.len() > 1 || one { l.len().to_string() } else { String::new() };
                    // その元素の原子が 1 つなら位置は書かない (`(2,4-2H2,15N)pyridine`, P-82.6.1.2)
                    let only = !self.opt.full && el != "H" && el != "C" && atoms.iter().filter(|&&a| m.el(a) == el).count() == 1;
                    // `(N-2H2)aniline`, `(N-2H1)acetamide`
                    let n = |x: &Loc| x.n == 0 && x.s.starts_with('N');
                    let one = one || el == "H" && l.iter().any(|x| n(x)) && j.core.iter().any(|&a| m.el(a) == "N" && usize::from(m.atoms[a].h) + heavy(a) > 1);
                    let c = if l.len() > 1 || one { l.len().to_string() } else { c };
                    if l.len() > 1 && n(&l[0]) && l.iter().all(|x| *x == l[0]) {
                        l.truncate(1);
                    }
                    let show = |x: &Loc| if x.n == 0 && !x.s.is_empty() { x.s.clone() } else { x.to_string() };
                    if !hot.is_empty() {
                        return format!("{}-{t}{c}", l.iter().map(show).collect::<Vec<_>>().join(","));
                    }
                    if sole || only || covered && (omit || !anchor_shown) { format!("{t}{c}") } else { format!("{}-{t}{c}", join(&l)) }
                })
                .collect();
            nuclei = format!("({})", all.join(","));
        }
        if self.opt.full {
            glue(&mut body, &hydrogens);
        }
        body.push_str(&nuclei);
        if !self.opt.full {
            glue(&mut body, &hydrogens);
        }
        // von Baeyer 名の成分の λ は、スピロ原子の λ でなければ成分の中に書く (`13lambda6-thia-...`)
        let own_lambda = |r: &rings::RingName, c: &rings::Comp| c.style == Style::Ene && !r.links.iter().any(|&a| rings::ring_lambda(m, a).is_some());
        // スピロ環の λ は名前の先頭に書く (`2lambda5-spiro[...]`, P-24.8.1.3)
        let lambdas = |r: &rings::RingName, skip: Option<usize>| -> String {
            let mut l: std::collections::BTreeMap<usize, (Loc, i32)> = std::collections::BTreeMap::new();
            for num in &n {
                for (&a, x) in num.iter().filter(|x| !m.is_c(*x.0) && Some(*x.0) != skip && r.comps.iter().any(|c| c.atoms.contains(x.0) && !own_lambda(r, c))) {
                    if let Some(k) = rings::ring_lambda(m, a) {
                        let e = l.entry(a).or_insert((x.clone(), k));
                        if *x < e.0 {
                            e.0 = x.clone();
                        }
                    }
                }
            }
            let mut l: Vec<(Loc, i32)> = l.into_values().collect();
            l.sort();
            if l.is_empty() { String::new() } else { l.iter().map(|(x, k)| format!("{x}lambda{k}")).collect::<Vec<_>>().join(",") + if skip.is_some() { "," } else { "-" } }
        };
        // 2 成分のスピロ原子の番号 (プライムのないほうが先)
        let ends = |s: usize| if n[0][&s].primes > n[1][&s].primes { (&n[1][&s], &n[0][&s]) } else { (&n[0][&s], &n[1][&s]) };
        // 母体
        let base = match &ring {
            Some(r) if r.comps.len() == 1 => {
                let c = &r.comps[0];
                if c.style == Style::Ene { ene_text(&c.name, &dbl, &trp, unsat) } else { c.name.clone() }
            }
            Some(r) if r.bi => {
                let at: Vec<Loc> = r.links.iter().map(|&a| at(&n, a)).collect();
                let c = &r.comps[0];
                let double = r.links.chunks(2).any(|l| m.order(l[0], l[1]) == 2);
                let text = if double { crate::assembly::ylidene_text } else { crate::assembly::text };
                let t = text(&at, &if c.style == Style::Ene { format!("{}ane", c.name) } else { c.name.clone() });
                if !dbl.is_empty() || !trp.is_empty() {
                    // `[1,1'-bi(cyclohexane)]-1,2'-diene`, `[1,1'-bi(cyclohexan)]-3-ene` (P-31.1.7)
                    let (t, tail) = with_enes(t, &dbl, &trp);
                    format!("[{t}]{tail}")
                } else if matches!(j.end, End::None) && charged.is_empty() { t } else { format!("[{t}]") }
            }
            // `1H,1'H-2,2'-spirobi[indene]` (P-24.3)
            Some(r) if !self.opt.full && r.comps.len() == 2 && r.comps.iter().all(|c| c.style != Style::Ene && c.fixed.is_empty() && rings::no_lambda(&c.name) == rings::no_lambda(&r.comps[0].name)) && r.comps[0].style == Style::Mancude => {
                let (s, c) = (r.links[0], &rings::no_lambda(&r.comps[0].name));
                let c = match c.split_once('-').filter(|x| x.0.starts_with(|c: char| c.is_ascii_digit())) {
                    Some((l, r)) => format!("[{l}]{r}"),
                    None => c.clone(),
                };
                // `2lambda5,2'-spirobi[...]`: ほかの λ は前に
                let own = rings::ring_lambda(m, s).map(|k| format!("lambda{k}")).unwrap_or_default();
                format!("{}{}{own},{}-spirobi[{c}]", lambdas(r, Some(s)), ends(s).0, ends(s).1)
            }
            // `7,7'-spirobi[bicyclo[4.1.0]heptane]` (P-24.3.1)
            Some(r) if !self.opt.full && r.comps.len() == 2 && r.comps.iter().all(|c| c.style != Style::Mancude && c.name == r.comps[0].name && rings::block_bonds(m, &c.atoms).len() > c.atoms.len() && c.atoms.iter().all(|&a| m.is_c(a))) => {
                let (s, c) = (r.links[0], &r.comps[0]);
                let t = if c.style == Style::Ene { format!("{}ane", c.name) } else { c.name.clone() };
                let (t, tail) = with_enes(t, &dbl, &trp);
                format!("{},{}-spirobi[{t}]{tail}", ends(s).0, ends(s).1)
            }
            Some(r) => {
                let texts: Vec<String> = r.comps.iter().enumerate().map(|(i, c)| {
                    let on: BTreeSet<usize> = c.atoms.iter().copied().collect();
                    let f = |v: &Vec<(Loc, String, usize, usize)>| v.iter().filter(|x| on.contains(&x.2) && on.contains(&x.3)).cloned().collect::<Vec<_>>();
                    // 成分の中のロカントにはプライムを付けない
                    let g = |v: &Vec<(Loc, String, usize, usize)>| f(v).into_iter().map(|x| (x.0, x.1.replace('\'', ""), x.2, x.3)).collect::<Vec<_>>();
                    let cn = if own_lambda(r, c) { c.name.clone() } else { rings::no_lambda(&c.name) };
                    let name = if c.style == Style::Ene { ene_text(&cn, &g(&dbl), &g(&trp), false) } else { cn };
                    if (i > 0 || !self.opt.full) && c.style != Style::Ene && name.starts_with(|c: char| c.is_ascii_digit()) {
                        if let Some((l, r)) = name.split_once('-') {
                            return format!("[{l}]{r}");
                        }
                    }
                    name
                }).collect();
                // i 番目の成分をつなぐ `2',1''`: 直鎖なら前の成分と、分岐していれば中央の成分と
                let pair = |i: usize| {
                    let s = r.links[i - 1];
                    let p = (0..i).rev().find(|&p| r.comps[p].atoms.contains(&s)).unwrap_or(i - 1);
                    (p, if r.comps.len() == 2 { format!("{},{}", ends(s).0, ends(s).1) } else { format!("{},{}", n[p][&s], n[i][&s]) })
                };
                let mut t = lambdas(r, None) + &(if r.links.len() == 1 { String::new() } else { crate::text::di(r.links.len()) }) + "spiro[";
                let star = (2..r.comps.len()).any(|i| pair(i).0 + 1 != i);
                let run = |from: usize, name: &str| texts[from..].iter().take_while(|x| *x == name).count();
                let some = |k: usize, x: &str| if k == 1 { x.to_string() } else { format!("{}({x})", crate::text::bis(k)) };
                let mut i = 1;
                if star && pair(2).0 == 1 {
                    // `bis(cyclohexane)-1,2':6',1''-[1,5]dithiocane-4',2'''-indene`
                    let k = run(2, &texts[0]);
                    let on: Vec<String> = (1..k + 2).map(|i| pair(i).1).collect();
                    t.push_str(&format!("{}-{}-{}", some(k + 1, &texts[0]), on.join(":"), texts[1]));
                    i = k + 2;
                } else {
                    t.push_str(&texts[0]);
                }
                while i < texts.len() {
                    let k = if star { run(i, &texts[i]) } else { 1 };
                    let on: Vec<String> = (i..i + k).map(|i| pair(i).1).collect();
                    t.push_str(&format!("-{}-{}", on.join(":"), some(k, &texts[i])));
                    i += k;
                }
                t.push(']');
                t
            }
            // `acetylene` は置換されていないときの PIN
            None if !self.opt.full && atoms.len() == 2 && trp.len() == 1 && items == 0 && stereo.is_empty() && matches!(j.end, End::None) => "acetylene".into(),
            None if achain => {
                let pre = rings::replacement_prefix(m, &n[0]).ok_or_else(|| NameError::Unsupported("replacement prefix".into()))?;
                ene_text(&format!("{pre}{}", stem(atoms.len() as u32)), &dbl, &trp, false)
            }
            None => ene_text(&stem(atoms.len() as u32), &dbl, &trp, atoms.len() == 2 || unsat),
        };
        let saturated = dbl.is_empty() && trp.is_empty();
        let mut base = base;
        let added: Vec<Loc> = { let mut v: Vec<Loc> = hy.iter().flat_map(|h| h.added.iter()).map(|&a| at(&n, a)).collect(); v.sort(); v };
        let with_h = if added.is_empty() { String::new() } else { format!("({})", added.iter().map(|l| format!("{l}H")).collect::<Vec<_>>().join(",")) };
        // 電荷
        for (neg, word) in [(false, "ium"), (false, "ylium"), (true, "ide"), (true, "uide")] {
            let mut v: Vec<Loc> = Vec::new();
            for &a in &charged {
                let q = m.atoms[a].q;
                if !m.ylium && rings::is_onia(m, a) && ring.as_ref().is_some_and(|r| r.comps.iter().any(|c| c.style == Style::Ene && c.atoms.contains(&a))) {
                    continue;
                }
                // `1,1-dimethylborinan-1-uide` (P-72.3)
                if neg && (word == "uide") != (!self.opt.full && self.hydride_added(a)) {
                    continue;
                }
                // `5lambda5-quinolizin-5-ylium`: λ を書く陽イオンも -ylium
                let yl = m.is_c(a) || m.hydride_lost(a) || m.ylium && rings::is_onia(m, a);
                if (neg || yl == (word == "ylium")) && (q < 0) == neg {
                    for _ in 0..q.abs() {
                        v.push(at(&n, a));
                    }
                }
            }
            if !v.is_empty() {
                v.sort();
                // `butylium`, `cyclobutylium` (P-73.2.2.1.1)
                if word == "ylium" && !self.opt.full && !self.opt.single && v.len() == 1 && charged.len() == 1 && m.is_c(charged[0]) && matches!(j.end, End::None) && dbl.is_empty() && trp.is_empty() && base.ends_with("ane") && !achain {
                    let first = at(&n, charged[0]) == Loc::num(1);
                    let mono = ring.as_ref().is_some_and(|r| r.comps.len() == 1 && base.starts_with("cyclo") && !r.comps[0].name.contains('['));
                    if first && (ring.is_none() || mono) {
                        base = format!("{}ylium", &base[..base.len() - 3]);
                        continue;
                    }
                }
                base = attach(&base, &if omit && !(neg && atoms.len() == 2) && v.len() == 1 { String::new() } else { join(&v) + &if matches!(j.end, End::None) { with_h.clone() } else { String::new() } }, &mult_suffix(v.len(), word));
            }
        }
        // `pyrylium`, `xanthylium` (P-73.3.2)
        for (h, w) in [("1lambda4-pyran-1", "pyr"), ("1lambda4-thiopyran-1", "thiopyr"), ("1lambda4-selenin-1", "selenopyr"), ("1lambda4-selenopyran-1", "selenopyr"), ("1lambda4-tellurin-1", "telluropyr"), ("1lambda4-telluropyran-1", "telluropyr"), ("10lambda4-xanthen-10", "xanth"), ("10lambda4-thioxanthen-10", "thioxanth"), ("10lambda4-selenoxanthen-10", "selenoxanth"), ("10lambda4-telluroxanthen-10", "telluroxanth")] {
            if base.strip_prefix(h) == Some("-ylium") {
                base = format!("{w}ylium");
            }
        }
        let k = j.anchors.len();
        let mut al: Vec<Loc> = j.anchors.iter().map(|&a| at(&n, a)).collect();
        al.sort();
        let locs = {
            // `diphenylethanedione`。`difluoroethene-1,2-dithiol` は 1,1 の体もあるので省かない
            let two = whole && ring.is_none() && atoms.len() == 2 && matches!(&j.end, End::On(w) if matches!(w.as_str(), "one" | "thione" | "selone" | "imine"));
            // `benzenehexol`: 置換できる位置がすべてふさがっている
            let every = !self.opt.full && charged.is_empty() && base == "benzene" && k == 6;
            let mut t = if omit || two || every { String::new() } else { join(&al) };
            t.push_str(&with_h);
            t
        };
        let retained_ok = charged.is_empty() && k == 1 && j.iso.is_empty();
        // `ethan(18O)amide`, `benzene-1,4-(18O2)diol`
        let mult_suffix = |k: usize, w: &str| format!("{}{}", j.iso, mult_suffix(k, w));
        let is_benzene = base == "benzene";
        let full = match &j.end {
            End::None => base,
            End::On(w) => match w.as_str() {
                "ol" if is_benzene && retained_ok => "phenol".into(),
                "olate" if is_benzene && retained_ok && self.opt.full => "phenolate".into(),
                "olate" if is_benzene && retained_ok => "phenoxide".into(),
                // `methoxide`, `2,2,2-trifluoroethoxide`。`3-hydroxypropan-1-olate` は開く (P-63.8.1, P-63.8.3)
                "olate" if !self.opt.full && retained_ok && matches!(base.as_str(), "methane" | "ethane") && !atoms.iter().any(|&a| m.adj[a].iter().any(|x| m.el(x.0) == "O" && m.atoms[x.0].h == 1)) => format!("{}oxide", &base[..base.len() - 3]),
                "amine" if is_benzene && retained_ok => "aniline".into(),
                "aminium" if is_benzene && retained_ok => "anilinium".into(),
                _ => attach(&base, &locs, &mult_suffix(k, w)),
            },
            End::Add(w) => {
                let r = if is_benzene && retained_ok {
                    match w.as_str() {
                        "carboxylic acid" => "benzoic acid",
                        "carboxylic" => "benzoic",
                        "carboxylate" => "benzoate",
                        "carboxamide" => "benzamide",
                        "carboxamidium" if !self.opt.full => "benzamidium",
                        "carbonylium" => "benzoylium",
                        "carbonitrile" => "benzonitrile",
                        "carbonitrilium" if !self.opt.full => "benzonitrilium",
                        "carbaldehyde" => "benzaldehyde",
                        "carbohydrazide" => "benzohydrazide",
                        "carbonyl" => "benzoyl",
                        _ => "",
                    }
                } else {
                    ""
                };
                if r.is_empty() { attach(&base, &locs, &mult_suffix(k, w)) } else { r.into() }
            }
            End::Term(w) if achain => attach(&base, &locs, &mult_suffix(k, w)),
            End::Term(w) => {
                let r = match (atoms.len(), k, w.as_str()) {
                    (1, 1, "oic acid") => "formic acid",
                    (1, 1, "oic") => "formic",
                    (1, 1, "oate") => "formate",
                    (1, 1, "amide") => "formamide",
                    (1, 1, "nitrile") => "formonitrile",
                    (1, 1, "al") => "formaldehyde",
                    (1, 1, "oyl") => "formyl",
                    (1, 1, "hydrazide") => "formohydrazide",
                    (2, 1, _) if !saturated => "",
                    (2, 1, "oic acid") => "acetic acid",
                    (2, 1, "oic") => "acetic",
                    (2, 1, "oate") => "acetate",
                    (2, 1, "amide") => "acetamide",
                    (2, 1, "nitrile") => "acetonitrile",
                    (2, 1, "nitrilium") => "acetonitrilium",
                    (2, 1, "al") => "acetaldehyde",
                    (2, 1, "oyl") => "acetyl",
                    (2, 1, "oylium") => "acetylium",
                    (2, 1, "hydrazide") => "acetohydrazide",
                    (2, 2, "oic acid") => "oxalic acid",
                    (2, 2, "oate") => "oxalate",
                    // 置換体 (`N1,N2-dimethylethanediamide`) は、`N1-…oxamide` を読めないソフトがあるので規則どおりの名前のまま
                    (2, 2, "amide") if !self.opt.full && m.atoms.len() == 6 => "oxamide",
                    (2, 2, "oyl") if !self.opt.full => "oxalyl",
                    _ => "",
                };
                if r.is_empty() || !charged.is_empty() || !j.iso.is_empty() { attach(&base, "", &mult_suffix(k, w)) } else { r.into() }
            }
            End::Yl(o) => {
                let w = ["yl", "yl", "ylidene", "ylidyne"][(*o as usize).min(3)];
                let first = al[0] == Loc::num(1);
                if achain {
                    attach(&base, &locs, w)
                } else if is_benzene && charged.is_empty() && *o == 1 {
                    "phenyl".into()
                } else if charged.is_empty() && saturated && plain_carbocycle && base.ends_with("ane") {
                    format!("{}{w}", &base[..base.len() - 3])
                } else if charged.is_empty() && ring.is_none() && saturated && first {
                    format!("{}{w}", stem(atoms.len() as u32))
                } else if ring.is_none() && atoms.len() <= 2 && charged.is_empty() {
                    // `2-phenylethen-1-yl` (P-32.3): 置換基にロカントがあれば 1 も書く
                    let show = !self.opt.full && !one && !dbl.is_empty() && !(subs.is_empty() && j.extra.is_empty());
                    attach(&base, if show { "1" } else { "" }, w)
                } else {
                    attach(&base, &if sole { String::new() } else { locs }, w)
                }
            }
        };
        // 立体記述子は置換に数えない: `di[(3E,5E)-hepta-3,5-dienoate]` (P-93.4.2.4 の例)
        let bare = pre.is_empty() && (stereo.is_empty() || !self.opt.full) && hs.is_empty() && iso.is_empty() && hot.is_empty() && j.iso.is_empty();
        glue(&mut body, &full);
        let mut t = pre;
        if t.is_empty() { t = body } else { glue(&mut t, &body) }
        out.push_str(&t);
        Ok(Built { text: out, bare, score, num: n.iter().flat_map(|x| x.iter().map(|(a, l)| (*a, l.clone()))).collect() })
    }

    /// ene / yne で書く多重結合: (ロカント, 綴り, 原子, 原子)。
    #[allow(clippy::type_complexity)]
    fn multiple(&self, atoms: &[usize], inside: &dyn Fn(usize, usize) -> bool, n: &[Num], ring: Option<&RingName>) -> (Vec<(Loc, String, usize, usize)>, Vec<(Loc, String, usize, usize)>) {
        let m = self.m;
        let (mut d, mut t) = (vec![], vec![]);
        // 芳香環のケクレ形は、この番号で一番よいものを選ぶ
        let (mut free, mut dbl) = (BTreeSet::new(), BTreeSet::new());
        for (k, c) in ring.iter().flat_map(|r| r.comps.iter().enumerate()).filter(|x| x.1.style == Style::Ene) {
            let num = |a: usize| n[k][&a].clone();
            // (E/Z が書かれていれば二重結合は動かせない: `(1Z,3Z,5Z,7Z,9Z)-cyclodeca-1,3,5,7,9-pentaene`)
            if m.ez.keys().any(|x| m.arom.contains(x) && c.atoms.contains(&x.0) && c.atoms.contains(&x.1)) {
                continue;
            }
            let (f, b) = m.kekule(&c.atoms, &num, &|a, b| num(a).n.abs_diff(num(b).n) != 1);
            free.extend(f);
            dbl.extend(b);
        }
        for &a in atoms {
            for &(b, o) in &m.adj[a] {
                let o = if free.contains(&a) && free.contains(&b) && m.arom.contains(&key(a, b)) { 1 + u8::from(dbl.contains(&key(a, b))) } else { o };
                if a > b || o < 2 || !inside(a, b) {
                    continue;
                }
                let k = match ring {
                    Some(r) => match r.comps.iter().position(|c| c.atoms.contains(&a) && c.atoms.contains(&b)) {
                        Some(k) if r.comps[k].style == Style::Ene => k,
                        _ => continue,
                    },
                    None => 0,
                };
                let (la, lb) = (n[k][&a].clone(), n[k][&b].clone());
                let (lo, hi) = if la < lb { (la, lb) } else { (lb, la) };
                let txt = if hi.n == lo.n + 1 { lo.to_string() } else { format!("{lo}({})", hi) };
                if o == 2 && !m.yne.contains(&key(a, b)) { d.push((lo, txt, a, b)) } else { t.push((lo, txt, a, b)) }
            }
        }
        d.sort();
        t.sort();
        (d, t)
    }

    /// mancude 名の環で `didehydro` と書く原子。
    fn ynes(&self, c: &rings::Comp) -> Vec<usize> {
        let on = |b: &&(usize, usize)| c.style == Style::Mancude && c.atoms.contains(&b.0) && c.atoms.contains(&b.1);
        self.m.yne.iter().filter(on).flat_map(|b| [b.0, b.1]).collect()
    }

    /// mancude 名の環の水素: 指示水素・付加水素・hydro。
    fn hydro(&self, c: &rings::Comp, n: &Num, j: &Job, r: &RingName) -> R<Hydro> {
        let m = self.m;
        // `pyridin-1(2H)-ide`, `naphthalen-4a(8aH)-ylium` (P-72.2.2.1.1, P-73.2.2.1.2)。
        // `1,4-dihydronaphthalene-1,4-diide`: 付加水素が要らなければ hydro のまま
        if !self.opt.full && matches!(j.end, End::None) {
            let ions: Vec<usize> = c.atoms.iter().copied().filter(|&a| m.atoms[a].q < 0 && !self.hydride_added(a) || m.atoms[a].q > 0 && (m.is_c(a) || m.hydride_lost(a))).collect();
            if !ions.is_empty() {
                if let Ok(h) = self.hydro_at(c, n, j, r, &ions) {
                    // (`-2(5H)-ide` は、ほかの種類の電荷と並べて書かない)
                    let alone = c.atoms.iter().all(|a| m.atoms[*a].q == 0 || ions.contains(a));
                    if h.added.len() == ions.iter().filter(|a| !h.ind.contains(a)).count() && (alone || h.added.is_empty()) {
                        return Ok(h);
                    }
                }
            }
        }
        self.hydro_at(c, n, j, r, &[])
    }

    /// `ions`: 付加水素・指示水素で書く、電荷のある原子。
    fn hydro_at(&self, c: &rings::Comp, n: &Num, j: &Job, r: &RingName, ions: &[usize]) -> R<Hydro> {
        let m = self.m;
        if c.style != Style::Mancude {
            return Ok(Hydro::default());
        }
        let set: BTreeSet<usize> = c.atoms.iter().copied().collect();
        // 橋頭などで環の結合を 4 本もつ炭素 (`4a,8a-ethanonaphthalene` の 4a) は、二重結合も水素ももてない
        let links: &[usize] = if r.bi { &[] } else { &r.links };
        // 環集合のつなぎ目の N には水素がない (`1,1'-bipyrrole`)
        // (二重結合でつながった `2,2'-biindolylidene` では炭素も)
        let double = r.bi && r.links.chunks(2).any(|l| m.order(l[0], l[1]) == 2);
        let joint = |a: usize| r.bi && r.links.contains(&a) && (double || !m.is_c(a));
        let full = |a: usize| !links.contains(&a) && m.adj[a].iter().filter(|x| set.contains(&x.0) && m.ring_bond.contains(&key(a, x.0))).count() > 3;
        let bars = c.bars(n);
        let (fixed_at, cut) = (bars.map_or(&c.fixed, |b| &b.fixed), bars.map(|b| &b.cut));
        let cap: BTreeSet<usize> = c.atoms.iter().copied().filter(|&a| capable(m, a) && !fixed_at.contains(&a) && !full(a) && !joint(a)).collect();
        let mut sat: Vec<usize> = cap.iter().copied().filter(|&a| is_sat(m, a, &set)).collect();
        sat.sort_by(|a, b| n[a].cmp(&n[b]));
        if sat.is_empty() {
            return Ok(Hydro::default());
        }
        let spiro = r.comps.len() > 1 && !r.bi;
        // `octahydronaphthalen-4a(2H)-ol`: 縮合位置の炭素の主特性基にも付加水素を使う (P-31.1.4.3.4)
        let angular = |a: usize| !self.opt.full && !spiro && !self.opt.plain_h && m.is_c(a) && m.adj[a].iter().filter(|x| set.contains(&x.0) && m.ring_bond.contains(&key(a, x.0))).count() == 3;
        let free: BTreeSet<usize> = sat
            .iter()
            .copied()
            .filter(|a| {
                links.contains(a)
                    || ions.contains(a)
                    || j.anchors.contains(a) && angular(*a) && !matches!(j.end, End::None)
                    // `1,2,3,4,4a,5,7,11b-octahydro-6H-dibenzo[a,c][7]annulene-6,6-dicarboxylic acid`
                    || !self.opt.full && !spiro && !self.opt.plain_h && matches!(j.end, End::On(_) | End::Add(_)) && j.anchors.iter().filter(|x| *x == a).count() > 1
                    || j.anchors.contains(a)
                        && match &j.end {
                            End::On(w) => matches!(w.as_str(), "one" | "thione" | "selone" | "imine" | "iminium") || m.el(*a) == "N",
                            End::Yl(o) => *o == 2 || m.el(*a) == "N",
                            End::Add(_) => m.el(*a) == "N",
                            _ => false,
                        }
            })
            .collect();
        let pairing = Pairing::new(m, &cap, cut);
        let pm = |out: &[usize]| pairing.perfect(out);
        let fail = || NameError::Unsupported("indicated hydrogen".into());
        // porphyrin の NH は水素の足りない形でも指示水素で書く (`21H,23H-porphyrin`)
        if c.name == "porphyrin" {
            let mut pairs: Vec<[usize; 2]> = (0..sat.len()).flat_map(|i| (i + 1..sat.len()).map(move |j| [i, j])).map(|[i, j]| [sat[i], sat[j]]).collect();
            // N の多い組から (`7,8-dihydro-17H,24H-porphyrin` のように炭素に付くこともある)
            pairs.sort_by_key(|v| v.iter().filter(|&&a| m.is_c(a)).count());
            let ind = pairs.into_iter().find(|v| pm(v));
            if let Some(ind) = ind {
                let hydro = sat.iter().copied().filter(|a| !ind.contains(a)).collect();
                return Ok(Hydro { ind: ind.to_vec(), added: vec![], hydro, all: false, ..Hydro::default() });
            }
        }
        if spiro || self.opt.plain_h {
            let fr: Vec<usize> = free.iter().copied().collect();
            let rest: Vec<usize> = sat.iter().copied().filter(|a| !free.contains(a)).collect();
            let ind = pick(&rest, 4, &|v| pm(&[&fr[..], v].concat())).ok_or_else(fail)?;
            let hydro = rest.into_iter().filter(|a| !ind.contains(a)).collect();
            return Ok(Hydro { ind, added: vec![], hydro, all: false, ..Hydro::default() });
        }
        let ind = pick(&sat, 4, &|v| pm(v)).ok_or_else(fail)?;
        // 主特性基・遊離原子価がすべて収まるなら、指示水素をその位置に置く (P-58.2.3.1.1):
        // `1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl`, `1,2-dihydro-3H-indol-3-one` (`1H-indol-3(2H)-one` ではない)
        if !self.opt.full && !free.is_empty() && !free.iter().all(|a| ind.contains(a)) {
            let fr: Vec<usize> = free.iter().copied().collect();
            let rest: Vec<usize> = sat.iter().copied().filter(|a| !free.contains(a)).collect();
            if let Some(more) = pick(&rest, 4, &|v| pm(&[&fr[..], v].concat())).filter(|v| v.len() + fr.len() == ind.len()) {
                let ind = [&fr[..], &more[..]].concat();
                let hydro = rest.into_iter().filter(|a| !ind.contains(a)).collect();
                // `octahydro-3aH-indole-3a-carboxylic acid`
                let all = fr.iter().all(|&a| m.is_c(a)) && sat.len() == cap.len() && c.fixed.is_empty();
                return Ok(Hydro { all, ind, added: vec![], hydro, ..Hydro::default() });
            }
        }
        let o: Vec<usize> = free.iter().copied().filter(|a| !ind.contains(a)).collect();
        let rest: Vec<usize> = sat.iter().copied().filter(|a| !ind.contains(a) && !free.contains(a)).collect();
        let fixed = [&ind[..], &o[..]].concat();
        let added = pick(&rest, 4, &|v| pm(&[&fixed[..], v].concat())).ok_or_else(fail)?;
        let hydro = rest.into_iter().filter(|a| !added.contains(a)).collect();
        Ok(Hydro { all: sat.len() == cap.len() && (c.fixed.is_empty() || ind.is_empty() || !self.opt.full), ind, added, hydro, ..Hydro::default() })
    }

    // ------------------------------------------------------------------
    // 置換基
    // ------------------------------------------------------------------

    fn is_benzene(&self, atoms: &[usize]) -> bool {
        let m = self.m;
        atoms.len() == 6 && atoms.iter().all(|&a| m.is_c(a) && m.atoms[a].q == 0 && m.arom.iter().any(|b| b.0 == a || b.1 == a))
    }

    /// 原子 `r` を根とする置換基の名前。`z`: 付け根の二重結合の E/Z を、この基の側に書くとき。
    pub fn sub(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        if z.is_none() {
            if let Some(s) = self.subs.borrow().get(&(r, from)) {
                return s.clone();
            }
        }
        if self.depth.get() > 250 {
            return Err(NameError::Unsupported("nesting too deep".into()));
        }
        self.depth.set(self.depth.get() + 1);
        // `(2H3)methoxybenzene`, `4-(2-14C)ethylbenzoic acid`: 同位体だけの付いた基は括弧に入れない
        let s = self.sub_inner(r, from, order, z).map(|s| if !self.opt.full && crate::text::labelled(&s.text) { Sub { simple: true, ..s } } else { s });
        self.depth.set(self.depth.get() - 1);
        if z.is_none() {
            self.subs.borrow_mut().insert((r, from), s.clone());
        }
        s
    }

    fn sub_inner(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        if m.in_ring(r) {
            return self.ring_yl(r, from, order, z);
        }
        let s = self.sub_plain(r, from, order, z)?;
        // ヒドラジニル・ジアゼニルはロカント付きで書いてある
        let numbered = ["hydrazin-1-yl", "hydrazin-1-ylidene", "diazenyl"].iter().any(|w| s.text.ends_with(w));
        if matches!(a.el.as_str(), "H" | "C") || numbered {
            return Ok(s);
        }
        // `(18F)fluoro`, `(18O)hydroxy`: その語が表す原子の同位体
        let mut all = vec![r];
        if WHOLE.contains(&s.text.as_str()) {
            all.extend(m.branch(r, from));
        } else if matches!(a.el.as_str(), "S" | "Se" | "P") {
            all.extend(m.adj[r].iter().filter(|x| x.1 == 2 && x.0 != from && m.el(x.0) == "O").map(|x| x.0));
            if ["sulfo", "sulfonato", "sulfino", "sulfinato", "sulfamoyl", "sulfinamoyl", "phosphono"].iter().any(|w| s.text.ends_with(w)) {
                all.extend(m.adj[r].iter().filter(|x| x.1 == 1 && x.0 != from && !m.is_c(x.0)).map(|x| x.0));
            }
        }
        // `methyl(35S2)disulfanyl`: 片方だけならどちらか決まらない
        let pair = ["disulfanyl", "diselanyl", "ditellanyl"].iter().any(|w| s.text.ends_with(w));
        if pair {
            all.extend(m.others(r, from).iter().map(|x| x.0).filter(|&b| m.el(b) == a.el));
        }
        let i = self.mark(&all);
        if i.is_empty() {
            return Ok(s);
        }
        if pair && all.iter().any(|&b| m.atoms[b].iso != a.iso) {
            return Err(NameError::Unsupported("isotope on a substituted atom".into()));
        }
        // 置換されていれば、その原子を表す最後の語の前 (`phenyl(15N)amino`)
        const LAST: &[&str] = &[
            "disulfanyl", "diselanyl", "ditellanyl", "amino", "imino", "oxy", "sulfanyl", "selanyl", "tellanyl", "phosphanyl", "silyl", "stannyl", "germyl", "phosphono", "phosphoryl", "sulfonyl", "sulfinyl", "phosphorothioyl", "sulfamoyl", "sulfinamoyl",
        ];
        let cut = if s.simple && !s.text.contains('-') { Some(0) } else { LAST.iter().find_map(|w| s.text.strip_suffix(w).map(str::len)) };
        let Some(k) = cut else {
            return Err(NameError::Unsupported("isotope on a substituted atom".into()));
        };
        Ok(Sub { text: format!("{}{i}{}", &s.text[..k], &s.text[k..]), amido: None, ..s })
    }

    fn sub_plain(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        let a = &self.m.atoms[r];
        let m = self.m;
        match a.el.as_str() {
            "H" => match a.iso {
                Some(2) => Ok(Sub::simple("deuterio")),
                Some(3) => Ok(Sub::simple("tritio")),
                Some(1) => Ok(Sub::simple("protio")),
                Some(YLO) => Ok(Sub::simple("ylo")),
                Some(crate::mol::HYDRIDO) => Ok(Sub::simple("hydrido")),
                Some(LINK) => Ok(Sub::simple("\u{1}")),
                _ => Err(NameError::Unsupported("hydrogen substituent".into())),
            },
            "C" => self.carbon_sub(r, from, order, z),
            "O" => self.oxygen_sub(r, from, order),
            "N" => self.nitrogen_sub(r, from, order),
            "S" | "Se" | "Te" => self.sulfur_sub(r, from, order),
            "F" | "Cl" | "Br" | "I" if m.adj[r].len() == 1 && a.q == 0 && order == 1 => Ok(Sub::simple(match a.el.as_str() {
                "F" => "fluoro",
                "Cl" => "chloro",
                "Br" => "bromo",
                _ => "iodo",
            })),
            _ => self.hetero_sub(r, from, order),
        }
    }

    fn ring_yl(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        let skel = Skel::Ring(self.m.sys_of[r].unwrap());
        let j = Job { skel: &skel, anchors: vec![r], end: End::Yl(order), core: HashSet::new(), from: Some(from), extra: vec![], ez: z.map(|z| (r, z)).into_iter().collect(), iso: String::new() };
        let b = self.build(&j)?;
        Ok(Sub { unit: b.bare, ..yl(b.text) })
    }

    /// 根 `r` を含む鎖の置換基。
    fn chain_yl(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        let m = self.m;
        if order == 1 && m.atoms[r].h == 0 && m.atoms[r].iso.is_none() {
            let o = m.others(r, from);
            if o.len() == 3 && o.iter().all(|x| x.1 == 1 && m.is_c(x.0) && m.adj[x.0].len() == 1 && m.atoms[x.0].h == 3 && m.atoms[x.0].iso.is_none()) {
                return Ok(Sub::simple("tert-butyl"));
            }
        }
        let ok = |v: usize| v != from && self.chain_c(v);
        let arms = self.chain_paths(r, &ok);
        let mut paths: Vec<Vec<usize>> = Vec::new();
        for (i, p) in arms.iter().enumerate() {
            paths.push(p.clone());
            for q in &arms[..i] {
                if p.len() > 1 && q.len() > 1 && p[1] != q[1] {
                    let mut v: Vec<usize> = p.iter().rev().copied().collect();
                    v.extend(&q[1..]);
                    paths.push(v);
                }
            }
        }
        let long = self.a_chains_at(r, from);
        if !long.is_empty() && order == 1 {
            paths = long;
        }
        self.best_chain(paths, from, &|p: &[usize]| Job { skel: &Skel::Ring(0), anchors: vec![r], end: End::Yl(order), core: HashSet::new(), from: Some(from), extra: vec![], ez: { let _ = p; z.map(|z| (r, z)).into_iter().collect() }, iso: String::new() }).map(|(t, bare)| match t.as_str() {
            // P-29.6.2.1: 置換されていないときだけ
            "phenylmethyl" => Sub::simple("benzyl"),
            "phenylmethylidene" => Sub::simple("benzylidene"),
            "phenylmethylidyne" => Sub::simple("benzylidyne"),
            _ => Sub { unit: bare, ..yl(t) },
        })
    }

    fn best_chain<'j>(&self, mut paths: Vec<Vec<usize>>, from: usize, job: &dyn Fn(&[usize]) -> Job<'j>) -> R<(String, bool)> {
        let Job { core, anchors: at, .. } = job(&paths[0]);
        let k = |p: &Vec<usize>| {
            let (u, d) = self.unsat(p);
            (p.len(), u, d, std::cmp::Reverse(self.chain_locs(p, &at)), self.n_subs(p, &core, Some(from)))
        };
        let best = paths.iter().map(k).max().unwrap();
        paths.retain(|p| k(p) == best);
        paths.truncate(SMALL);
        let mut out: Option<(Vec<Vec<Loc>>, usize, String, bool)> = None;
        let mut err = None;
        for p in paths {
            let j = job(&p);
            let sk = Skel::Chain(p);
            let j = Job { skel: &sk, ..j };
            match self.build(&j) {
                Ok(b) => {
                    let k = (b.score, b.text.len(), b.text, b.bare);
                    if out.as_ref().is_none_or(|o| k < *o) {
                        out = Some(k);
                    }
                }
                Err(e) => err = Some(e),
            }
        }
        out.map(|o| (o.2, o.3)).ok_or_else(|| err.unwrap())
    }

    /// 1 語の基に含まれる原子 `atoms` の同位体の記述子 (`(18O)carbamoyl`)。
    fn mark(&self, atoms: &[usize]) -> String {
        nuclides(&self.m.nuclides(atoms.iter().copied()), 1)
    }

    /// `=N-NH2` の窒素か (P-65.1.7.2.2 の `…hydrazonoyl`)。
    fn bare_hydrazone(&self, n: usize, c: usize) -> bool {
        let m = self.m;
        m.plain_n(n) && matches!(m.others(n, c)[..], [(b, 1)] if m.plain_n(b) && m.adj[b].len() == 1 && self.mark(&[n, b]).is_empty())
    }

    /// アシル基 `R-C(=X)-` を母体の語尾で (`…oyl` / `…carbonyl`)。骨格が炭素・環のときだけ。
    fn acyl_sub(&self, c: usize, from: usize, term: &str, add: &str) -> R<Option<Sub>> {
        self.acyl_with(c, from, term, add, &[])
    }

    /// `more`: 主特性基の窒素に付く置換基 (`N-methylacetamido`)。
    fn acyl_with(&self, c: usize, from: usize, term: &str, add: &str, more: &[Sub]) -> R<Option<Sub>> {
        self.acyl_tags(c, from, term, add, more.iter().map(|s| ("N", s.clone())).collect(), if add.ends_with("hydrazonoyl") { "" } else { "N" })
    }

    /// `more`: アシル基の先の N に付く置換基とそのロカント、`tag`: =N- に付く置換基のロカント (空なら書かない)。
    fn acyl_tags(&self, c: usize, from: usize, term: &str, add: &str, more: Vec<(&'static str, Sub)>, tag: &'static str) -> R<Option<Sub>> {
        let m = self.m;
        let Some(k) = m.acyl(c) else { return Ok(None) };
        let rest: Vec<usize> = m.others(c, from).iter().map(|x| x.0).filter(|&b| b != k.x).collect();
        if rest.len() > 1 {
            return Ok(None);
        }
        let mut extra: Vec<(At2, Sub)> = more.into_iter().map(|(tag, s)| (At2 { tag, pos: None }, s)).collect();
        let mut ez = Vec::new();
        let anchor = rest.first().copied();
        if m.el(k.x) == "N" {
            if !m.plain_n(k.x) {
                return Ok(None);
            }
            for &(b, o) in &m.others(k.x, c) {
                if !tag.is_empty() {
                    extra.push((At2 { tag, pos: None }, self.sub(b, k.x, o, None)?));
                }
            }
            if let Some(z) = m.ez.get(&key(c, k.x)) {
                ez.push((c, *z));
            }
        } else if m.adj[k.x].len() > 1 {
            return Ok(None);
        }
        let mut core: HashSet<usize> = HashSet::from([k.x]);
        // `…amido` の形には同位体を書けない
        let done = |t: String, bare: bool| {
            let s = Sub { unit: bare, ..acyl_text(t) };
            if self.mark(&[k.x]).is_empty() { s } else { Sub { amido: None, ..s } }
        };
        match anchor {
            Some(a) if m.in_ring(a) => {
                core.insert(c);
                for e in &mut ez {
                    e.0 = a;
                }
                let skel = Skel::Ring(m.sys_of[a].unwrap());
                let j = Job { skel: &skel, anchors: vec![a], end: End::Add(add.into()), core, from: None, extra, ez, iso: self.mark(&[c, k.x]) };
                let b = self.build(&j)?;
                Ok(Some(done(b.text, b.bare)))
            }
            Some(a) if !m.is_c(a) || !self.chain_c(a) => Ok(None),
            _ => {
                let ok = |v: usize| v != from && self.chain_c(v);
                let paths = self.chain_paths(c, &ok);
                let (t, bare) = self.best_chain(paths, from, &|_| Job { skel: &Skel::Ring(0), anchors: vec![c], end: End::Term(term.into()), core: core.clone(), from: Some(from), extra: extra.clone(), ez: ez.clone(), iso: self.mark(&[k.x]) })?;
                Ok(Some(done(t, bare)))
            }
        }
    }

    fn carbon_sub(&self, r: usize, from: usize, order: u8, z: Option<char>) -> R<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        if order == 1 && a.q == 0 {
            if let Some(t) = self.formazan(r, Some(from))? {
                return Ok(Sub::complex(format!("{t}-3-yl")));
            }
            if m.is_cyano(r) {
                let n = m.adj[r].iter().find(|x| x.1 == 3).unwrap().0;
                return Ok(Sub::simple(&format!("{}cyano", self.mark(&[r, n]))));
            }
            if let Some(k) = m.acyl(r) {
                let rest: Vec<usize> = m.others(r, from).iter().map(|x| x.0).filter(|&b| b != k.x).collect();
                let lone = m.adj[k.x].len() == 1 && m.atoms[k.x].q == 0;
                let xe = m.el(k.x);
                if rest.is_empty() && a.h == 1 && lone && xe == "O" {
                    let i = self.mark(&[r, k.x]);
                    return Ok(Sub { amido: i.is_empty().then(|| "formamido".into()), ..Sub::simple(&format!("{i}formyl")) });
                }
                // `methanimidoyl`, `methanehydrazonoyl` (P-65.1.7.2.2)。`(hydroxyimino)methyl` はそのまま (P-68.3.1.1.1)
                if rest.is_empty() && a.h == 1 && xe == "N" && m.plain_n(k.x) && !self.opt.full && m.is_c_or_link(from) && !m.ez.contains_key(&key(r, k.x)) && self.mark(&[r, k.x]).is_empty() {
                    if lone {
                        return Ok(Sub::simple("methanimidoyl"));
                    }
                    if self.bare_hydrazone(k.x, r) {
                        return Ok(Sub::simple("methanehydrazonoyl"));
                    }
                }
                // `4-(methanethioyl)benzoic acid` (P-66.6.3)
                if rest.is_empty() && a.h == 1 && lone && !self.opt.full {
                    if let Some(w) = [("S", "methanethioyl"), ("Se", "methaneselenoyl"), ("Te", "methanetelluroyl")].iter().find(|w| w.0 == xe).map(|w| w.1) {
                        return Ok(Sub::complex(format!("{}{w}", self.mark(&[r, k.x]))));
                    }
                }
                if let &[y] = &rest[..] {
                    let hetero = !m.is_c(y) && !m.in_ring(y);
                    if hetero && lone && xe == "O" && m.el(y) == "O" && m.adj[y].len() == 1 && m.atoms[y].q <= 0 {
                        return Ok(Sub::simple(&format!("{}{}", self.mark(&[r, k.x, y]), if m.atoms[y].q == -1 { "carboxylato" } else { "carboxy" })));
                    }
                    if let (true, "O" | "S" | "N", false) = (lone && !m.ez.contains_key(&key(r, k.x)), xe, self.opt.full) {
                        if let Some(t) = self.oxalic_sub(r, k.x, y)? {
                            return Ok(t);
                        }
                    }
                    // `hydrazinecarboximidoyl`, `carbamohydrazonoyl` (P-66.4.2.3, P-66.4.3.3)
                    let plain = !self.opt.full && hetero && xe == "N" && m.plain_n(k.x) && m.plain_n(y) && !m.ez.contains_key(&key(r, k.x)) && self.mark(&[r, k.x, y]).is_empty();
                    if plain && (lone || self.bare_hydrazone(k.x, r)) && m.hydrazine_partner(y).is_some() {
                        if let Some(h) = self.hydrazine_acyl(y, r)? {
                            return Ok(Sub::complex(format!("{h}carbo{}oyl", if lone { "ximid" } else { "hydrazon" })));
                        }
                    }
                    if plain && m.adj[y].len() == 1 {
                        if let Some(b) = m.hydrazine_partner(k.x).filter(|&b| b != r && m.adj[b].len() == 1 && m.atoms[b].q == 0 && self.mark(&[b]).is_empty()) {
                            if m.adj[k.x].iter().all(|x| x.0 == b || x.0 == r) {
                                return Ok(Sub::simple("carbamohydrazonoyl"));
                            }
                        }
                    }
                    // `4-(phenyldiazenecarbonyl)benzoic acid`
                    let azo = m.adj[y].iter().find(|b| b.1 == 2 && m.plain_n(b.0) && m.others(b.0, y).iter().all(|e| e.1 == 1 && m.el(e.0) != "N")).map(|b| b.0);
                    if let (false, true, true, "O" | "S", Some(b)) = (self.opt.full, lone, m.plain_n(y), xe, azo) {
                        if self.mark(&[r, k.x, y, b]).is_empty() {
                            let z = m.ez.get(&key(y, b)).map(|z| format!("({z})-")).unwrap_or_default();
                            return Ok(Sub::complex(format!("{z}{}diazenecarbo{}", self.joined(b, y)?, if xe == "O" { "nyl" } else { "thioyl" })));
                        }
                    }
                    if hetero && m.plain_n(y) && m.hydrazine_partner(y).is_none() {
                        let base = match xe {
                            "O" if lone => Some("carbamoyl"),
                            "S" if lone => Some("carbamothioyl"),
                            "Se" if lone && !self.opt.full => Some("carbamoselenoyl"),
                            "Te" if lone && !self.opt.full => Some("carbamotelluroyl"),
                            "N" if m.plain_n(k.x) => Some("carbamimidoyl"),
                            _ => None,
                        };
                        if let Some(b) = base {
                            if xe == "N" {
                                let mut l: Vec<(At, Sub)> = Vec::new();
                                for (n, tag, c) in [(y, "N", r), (k.x, "N'", r)] {
                                    for &(b, o) in &m.others(n, c) {
                                        let z = if o == 2 { m.ez.get(&key(n, b)).copied() } else { None };
                                        l.push((At::Tag(tag.into()), self.sub(b, n, o, z)?));
                                    }
                                }
                                let st = m.ez.get(&key(r, k.x)).map(|z| format!("({z})-")).unwrap_or_default();
                                let mut t = Prefixes::new(l).text(false);
                                let simple = t.is_empty() && st.is_empty();
                                t.push_str(&self.mark(&[r, k.x, y]));
                                t.push_str(b);
                                return Ok(Sub { text: st + &t, simple, amido: None, unit: false });
                            }
                            let j = self.joined(y, r)?;
                            let simple = j.is_empty();
                            return Ok(Sub { text: j + &self.mark(&[r, k.x, y]) + b, simple, amido: None, unit: false });
                        }
                    }
                    // `dithiocarboxy` (P-65.2.1.6)
                    if hetero && lone && xe == "S" && m.el(y) == "S" && m.adj[y].len() == 1 && m.atoms[y].q == 0 && !self.opt.full && self.mark(&[r, k.x, y]).is_empty() {
                        return Ok(Sub::complex("dithiocarboxy".into()));
                    }
                    if hetero && lone && matches!(xe, "O" | "S") {
                        // アルコキシカルボニルなど: 基 + carbonyl
                        let o = m.order(y, r);
                        if let Some(h) = self.hydrazine_acyl(y, r)?.filter(|_| self.mark(&[r, k.x]).is_empty()) {
                            return Ok(Sub::complex(format!("{h}{}", if xe == "O" { "carbonyl" } else { "carbothioyl" })));
                        }
                        if o == 1 {
                            let s = self.sub(y, r, 1, None)?;
                            return Ok(Sub::complex(format!("{}{}{}", s.enc(), self.mark(&[r, k.x]), if xe == "O" { "carbonyl" } else { "carbonothioyl" })));
                        }
                    }
                    if let Some(t) = if xe == "N" && !self.opt.full { self.imidic_sub(r, k.x, y)? } else { None } {
                        return Ok(t);
                    }
                    let (t, ad) = match xe {
                        "N" if !self.opt.full && self.bare_hydrazone(k.x, r) => ("ehydrazonoyl", "carbohydrazonoyl"),
                        "O" if lone => ("oyl", "carbonyl"),
                        "S" if lone => ("thioyl", "carbothioyl"),
                        "Se" if lone && !self.opt.full => ("selenoyl", "carboselenoyl"),
                        "Te" if lone && !self.opt.full => ("telluroyl", "carbotelluroyl"),
                        "N" => ("imidoyl", "carboximidoyl"),
                        _ => ("", ""),
                    };
                    if !t.is_empty() && !hetero {
                        if let Some(s) = self.acyl_sub(r, from, t, ad)? {
                            return Ok(s);
                        }
                        if lone && matches!(xe, "O" | "S") && m.is_c(y) {
                            let s = self.sub(y, r, 1, None)?;
                            return Ok(Sub::complex(format!("{}{}{}", s.enc(), self.mark(&[r, k.x]), if xe == "O" { "carbonyl" } else { "carbonothioyl" })));
                        }
                    }
                }
            }
        }
        self.chain_yl(r, from, order, z)
    }

    /// `C-hydroxycarbonimidoyl`, `C-methoxy-N-phenylcarbonimidoyl` (P-65.1.3.1.2)、`N-methylcarbonochloridimidoyl` (P-65.2.1.5)。
    fn imidic_sub(&self, r: usize, x: usize, y: usize) -> R<Option<Sub>> {
        let m = self.m;
        let near = m.others(x, r);
        if !m.plain_n(x) || m.in_ring(x) || m.in_ring(y) || !self.mark(&[r, x, y]).is_empty() || near.iter().any(|b| b.1 != 1 || m.el(b.0) == "N") {
            return Ok(None);
        }
        let z = m.ez.get(&key(r, x)).map(|z| format!("({z})-")).unwrap_or_default();
        let mut l = near.iter().map(|b| Ok((At::Tag("N".into()), self.sub(b.0, x, 1, None)?))).collect::<R<Vec<_>>>()?;
        if let Some(h) = m.halide(y) {
            let t = Prefixes::new(l).text(false);
            return Ok(Some(Sub::complex(format!("{z}{t}carbono{}idimidoyl", h.trim_end_matches("ide")))));
        }
        if !matches!(m.el(y), "O" | "S") || m.atoms[y].q != 0 || m.adj[y].len() > 2 {
            return Ok(None);
        }
        l.push((At::Tag("C".into()), self.sub(y, r, 1, None)?));
        Ok(Some(Sub::complex(format!("{z}{}carbonimidoyl", Prefixes::new(l).text(false)))))
    }

    /// `r`(=`x`)-`y`: `oxalo`, `oxamoyl`, `dimethyloxamoyl` (P-65.1.7.2.1, P-66.1.1.4.1.2)、`carbonoperoxoyl` (P-65.1.4.2)。
    fn oxalic_sub(&self, r: usize, x: usize, y: usize) -> R<Option<Sub>> {
        let m = self.m;
        let leaf = |b: usize| m.adj[b].len() == 1 && m.atoms[b].q == 0;
        // `carbonochloridoyl`, `carbonocyanidothioyl` (P-65.5.4)
        let cyano = if m.is_cyano(y) { m.adj[y].iter().find(|b| b.1 == 3).map(|b| b.0) } else { None };
        if let Some(h) = cyano.map(|_| "cyanide").or_else(|| m.halide(y)) {
            let ok = self.mark(&[r, x, y, cyano.unwrap_or(y)]).is_empty();
            return Ok(ok.then(|| Sub::simple(&format!("carbono{}id{}oyl", h.trim_end_matches("ide"), match m.el(x) { "O" => "", "S" => "othi", _ => "imid" }))));
        }
        if m.el(y) == "O" && m.el(x) == "O" && !m.in_ring(y) && m.atoms[y].q == 0 {
            let ok = matches!(m.others(y, r)[..], [(b, 1)] if m.el(b) == "O" && leaf(b) && self.mark(&[r, x, y, b]).is_empty());
            return Ok(ok.then(|| Sub::simple("carbonoperoxoyl")));
        }
        let Some(k) = m.acyl(y).filter(|k| m.el(k.x) == "O" && leaf(k.x) && m.el(x) == "O") else { return Ok(None) };
        let rest: Vec<usize> = m.others(y, r).iter().map(|b| b.0).filter(|&b| b != k.x).collect();
        let &[w] = &rest[..] else { return Ok(None) };
        if m.in_ring(w) || !self.mark(&[r, x, y, k.x, w]).is_empty() {
            return Ok(None);
        }
        if m.el(w) == "O" && leaf(w) {
            return Ok(Some(Sub::simple("oxalo")));
        }
        if !m.plain_n(w) || m.hydrazine_partner(w).is_some() || m.others(w, y).iter().any(|b| b.1 != 1) {
            return Ok(None);
        }
        let j = self.joined(w, y)?;
        let simple = j.is_empty();
        Ok(Some(Sub { text: j + "oxamoyl", simple, amido: None, unit: false }))
    }

    /// `triazan-1-yl`, `3-phenyltetraaza-1,3-dien-1-yl`, `triazan-1-ylidene` (P-68.3.1.4.1)。
    fn azane_sub(&self, r: usize, from: usize, order: u8) -> R<Option<Sub>> {
        let set = self.azane_atoms(r, from);
        if set.len() < 3 || order > 2 {
            return Ok(None);
        }
        Ok(self.azane_chain(&set, Some((r, from)), &[])?.map(|a| {
            let root = a.root.strip_suffix('e').unwrap_or(&a.root);
            Sub::complex(format!("{}{}{root}-{}-yl{}", a.st, Prefixes::new(a.v).text(false), a.at, if order == 2 { "idene" } else { "" }))
        }))
    }

    /// `hydrazinecarbonyl`, `2-methylhydrazine-1-sulfonyl` の前半 (P-68.3.1.2.4)。
    fn hydrazine_acyl(&self, y: usize, c: usize) -> R<Option<String>> {
        let m = self.m;
        if self.opt.full || !m.plain_n(y) || m.adj[y].iter().any(|x| x.1 != 1) {
            return Ok(None);
        }
        let Some(b) = m.hydrazine_partner(y).filter(|&b| b != c && m.hydrazine_partner(y) == Some(b) && self.mark(&[y, b]).is_empty()) else { return Ok(None) };
        let mut l = Vec::new();
        for (n, from, k) in [(y, c, 1usize), (b, y, 2)] {
            for &(x, o) in m.others(n, from).iter().filter(|x| x.0 != b) {
                let z = if o == 2 { m.ez.get(&key(n, x)).copied() } else { None };
                l.push((At::Loc(Loc::num(k)), self.sub(x, n, o, z)?));
            }
        }
        let t = Prefixes::new(l).text(false);
        Ok(Some(if t.is_empty() { "hydrazine".into() } else { format!("{t}hydrazine-1-") }))
    }

    /// ヘテロ原子 `a` の (`from` 以外の) 置換基を、ロカントなしで並べた接頭部。
    fn joined(&self, a: usize, from: usize) -> R<String> {
        let mut l = Vec::new();
        for &(b, o) in &self.m.others(a, from) {
            let z = if o == 2 { self.m.ez.get(&key(a, b)).copied() } else { None };
            l.push((At::None, self.sub(b, a, o, z)?));
        }
        let mut t = Prefixes::new(l).text(false);
        if let Some(c) = self.m.atoms[a].rs {
            t = format!("({c})-{t}");
        }
        Ok(t)
    }

    fn oxygen_sub(&self, r: usize, from: usize, order: u8) -> R<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        let o = m.others(r, from);
        match (order, a.q, o.len()) {
            (2, 0, 0) => Ok(Sub::simple("oxo")),
            (1, -1, 0) => Ok(Sub::simple("oxido")),
            (1, 0, 0) => Ok(Sub::simple("hydroxy")),
            (1, 0, 1) => {
                let x = o[0].0;
                if m.atoms[x].iso == Some(YLO) {
                    return Ok(Sub::complex("ylooxidanyl".into()));
                }
                if m.el(x) == "O" && !m.in_ring(x) && m.atoms[x].q == 0 {
                    let f = m.others(x, r);
                    return match f.len() {
                        0 => Ok(Sub::simple("hydroperoxy")),
                        1 => Ok(Sub::complex(format!("{}peroxy", self.sub(f[0].0, x, 1, None)?.enc()))),
                        _ => Err(NameError::Unsupported("oxygen chain".into())),
                    };
                }
                let s = self.sub(x, r, o[0].1, None)?;
                // methoxy, (4-chlorophenyl)methoxy, 4-chlorophenoxy
                // (酸素の同位体は `…methyl(18O)oxy` と、縮めずに書く)
                if m.is_c(x) && s.amido.is_none() && (a.iso.is_none() || s.simple && !s.text.contains('-')) {
                    for (e, w) in [("methyl", "methoxy"), ("ethyl", "ethoxy"), ("propyl", "propoxy"), ("butyl", "butoxy"), ("phenyl", "phenoxy")] {
                        if let Some(h) = s.text.strip_suffix(e) {
                            let cyc = h.ends_with("cyclo") || h.ends_with("bicyclo");
                            let ok = !cyc && (h.is_empty() || h == "tert-" || !h.ends_with("meth") && !h.ends_with("naphth"));
                            if ok {
                                return Ok(Sub { text: format!("{h}{w}"), simple: s.simple, amido: None, unit: false });
                            }
                        }
                    }
                }
                Ok(Sub::complex(format!("{}oxy", s.enc())))
            }
            _ => self.hetero_sub(r, from, order),
        }
    }

    fn nitrogen_sub(&self, r: usize, from: usize, order: u8) -> R<Sub> {
        let m = self.m;
        // `4-(3,5-diphenylformazan-1-yl)benzoic acid` (P-68.3.1.3.5.2)
        if order == 1 {
            let near: Vec<usize> = m.adj[r].iter().flat_map(|x| m.adj[x.0].iter().map(|y| y.0)).filter(|&c| m.is_c(c)).collect();
            for c in near {
                if let Some(k) = self.formazan_atoms(c).and_then(|p| [(p[0], 1), (p[4], 5)].into_iter().find(|x| x.0 == r)).map(|x| x.1) {
                    if let Some(t) = self.formazan(c, Some(from))? {
                        return Ok(Sub::complex(format!("{t}-{k}-yl")));
                    }
                }
            }
        }
        let a = &m.atoms[r];
        let o = m.others(r, from);
        let leaf = |b: usize| m.adj[b].len() == 1;
        if order == 1 && !self.opt.full {
            if let Some((x, y)) = o.iter().find_map(|x| self.hydrazinium(r, x.0, Some(from))) {
                return Ok(Sub::complex(format!("{x}{y}-1-yl")));
            }
        }
        if a.q == 1 {
            // ニトロ、ジアゾニオ、イソシアノ、ジアゾ
            if order == 1 && o.len() == 2 {
                let ox: Vec<&(usize, u8)> = o.iter().filter(|b| m.el(b.0) == "O" && leaf(b.0)).collect();
                if ox.len() == 2 && ox.iter().any(|b| b.1 == 2) && ox.iter().any(|b| m.atoms[b.0].q == -1) {
                    return Ok(Sub::simple("nitro"));
                }
            }
            if let &[(b, 3)] = &o[..] {
                if leaf(b) && order == 1 {
                    if m.el(b) == "N" && m.atoms[b].q == 0 {
                        return Ok(Sub::simple("diazonio"));
                    }
                    if m.el(b) == "C" && m.atoms[b].q == -1 {
                        return Ok(Sub::simple("isocyano"));
                    }
                }
            }
            if let (&[(b, 2)], 2) = (&o[..], order) {
                if leaf(b) && m.el(b) == "N" && m.atoms[b].q == -1 {
                    return Ok(Sub::simple("diazo"));
                }
            }
            if let Some(s) = self.aminiumyl(r, from, order) {
                return Ok(s);
            }
            return self.hetero_sub(r, from, order);
        }
        if a.q != 0 || order == 3 {
            return self.hetero_sub(r, from, order);
        }
        if let (&[(b, 2)], 1) = (&o[..], order) {
            if leaf(b) && m.atoms[b].q == 0 {
                match m.el(b) {
                    "O" => return Ok(Sub::simple("nitroso")),
                    "S" => return Ok(Sub::simple("thionitroso")),
                    _ => {}
                }
            }
            if let &[(e, 2)] = &m.others(b, r)[..] {
                if leaf(e) {
                    match (m.el(b), m.el(e), m.atoms[e].q) {
                        ("N", "N", -1) => return Ok(Sub::simple("azido")),
                        ("C", "O", 0) => return Ok(Sub::simple("isocyanato")),
                        ("C", "S", 0) => return Ok(Sub::simple("isothiocyanato")),
                        ("C", "Se", 0) => return Ok(Sub::simple("isoselenocyanato")),
                        _ => {}
                    }
                }
            }
            // `3,3-dimethyltriaz-1-en-1-yl`
            if let Some([_, _, e]) = self.triazene(b).filter(|t| t[0] == r) {
                let v = m.others(e, b).iter().map(|&(x, o)| Ok((At::Loc(Loc::num(3)), self.sub(x, e, o, None)?))).collect::<R<Vec<_>>>()?;
                let st = m.ez.get(&key(r, b)).map(|z| format!("(1{z})-")).unwrap_or_default();
                return Ok(Sub::complex(format!("{st}{}triaz-1-en-1-yl", Prefixes::new(v).text(false))));
            }
            if let Some(s) = self.azane_sub(r, from, order)? {
                return Ok(s);
            }
            // ジアゼニル
            if m.plain_n(r) && m.plain_n(b) && m.el(b) == "N" {
                let st = m.ez.get(&key(r, b)).map(|z| format!("({z})-")).unwrap_or_default();
                let t = self.joined(b, r)?;
                let bare = t.is_empty() && self.mark(&[r, b]).is_empty();
                return Ok(Sub { simple: bare && st.is_empty(), text: format!("{st}{t}{}diazenyl", self.numbered([r, b])), amido: None, unit: false });
            }
        }
        // `1-methyl-3-phenyltriaz-2-en-1-yl`
        if let Some([e, b, _]) = o.iter().filter(|_| order == 1).find_map(|x| self.triazene(x.0).filter(|t| t[2] == r && t[0] != from)) {
            let mut v = Vec::new();
            for (a, k) in [(r, 1), (e, 3)] {
                for &(x, o) in m.adj[a].iter().filter(|x| x.0 != from && x.0 != b) {
                    v.push((At::Loc(Loc::num(k)), self.sub(x, a, o, None)?));
                }
            }
            let st = m.ez.get(&key(e, b)).map(|z| format!("(2{z})-")).unwrap_or_default();
            return Ok(Sub::complex(format!("{st}{}triaz-2-en-1-yl", Prefixes::new(v).text(false))));
        }
        if order == 1 && !self.opt.full {
            if let Some(s) = self.amide_prefix(r, from)? {
                return Ok(s);
            }
        }
        if let Some(s) = self.azane_sub(r, from, order)? {
            return Ok(s);
        }
        // ヒドラジニル
        if m.plain_n(r) && order <= 2 {
            if let Some(b) = m.adj[r].iter().find(|&&(b, o)| o == 1 && b != from && m.plain_n(b)).map(|x| x.0) {
                let mut l = Vec::new();
                for (n, c, k) in [(r, from, 1usize), (b, r, 2)] {
                    for &(x, o) in &m.others(n, c) {
                        if x == b && n == r {
                            continue;
                        }
                        let z = if o == 2 { m.ez.get(&key(n, x)).copied() } else { None };
                        l.push((At::Loc(Loc::num(k)), self.sub(x, n, o, z)?));
                    }
                }
                // ロカントなしで決まるもの: `phenylhydrazinylidene`, `(propan-2-ylidene)hydrazinyl` (P-14.3.4.4)
                let bare = !self.opt.full && self.mark(&[r, b]).is_empty() && !l.is_empty() && (order == 2 || m.others(r, from).len() == 1 && m.others(b, r).iter().any(|x| x.1 == 2));
                if bare {
                    let t = Prefixes::new(l.into_iter().map(|x| (At::None, x.1)).collect()).text(false);
                    return Ok(Sub::complex(format!("{t}{}", if order == 2 { "hydrazinylidene" } else { "hydrazinyl" })));
                }
                let t = Prefixes::new(l).text(false) + &self.numbered([r, b]);
                return Ok(match (t.is_empty(), order) {
                    (true, 1) => Sub::simple("hydrazinyl"),
                    (true, _) => Sub::simple("hydrazinylidene"),
                    (false, 1) => Sub::complex(format!("{t}hydrazin-1-yl")),
                    _ => Sub::complex(format!("{t}hydrazin-1-ylidene")),
                });
            }
        }
        // `4-nitramidobenzoic acid`, `[(acetamidomethyl)nitramido]methyl` (P-67.1.4.3.2)
        if order == 1 && !self.opt.full && a.q == 0 && a.iso.is_none() && o.iter().all(|x| x.1 == 1) {
            let nitro = |b: usize| m.atoms[b].q == 1 && m.atoms[b].iso.is_none() && m.el(b) == "N" && m.adj[b].iter().filter(|x| m.el(x.0) == "O" && m.adj[x.0].len() == 1 && m.atoms[x.0].iso.is_none()).count() == 2;
            if let (Some(p), true) = (o.iter().position(|x| nitro(x.0)), o.iter().all(|x| m.is_c(x.0) && !m.is_acyl_c(x.0) || nitro(x.0))) {
                let rest: Vec<(usize, u8)> = o.iter().enumerate().filter(|x| x.0 != p).map(|x| *x.1).collect();
                if rest.len() < 2 {
                    let l = rest.iter().map(|&(b, k)| Ok((At::None, self.sub(b, r, k, None)?))).collect::<R<Vec<_>>>()?;
                    let t = Prefixes::new(l).text(false);
                    return Ok(Sub { simple: t.is_empty(), text: t + "nitramido", amido: None, unit: false });
                }
            }
        }
        // アシルアミノ
        if order == 1 && o.len() == 1 && o[0].1 == 1 {
            let s = self.sub(o[0].0, r, 1, None)?;
            // `(phenylacetyl)amino` → `2-phenylacetamido`: N にも水素がある
            if !self.opt.full && s.amido.is_some() && m.is_c(o[0].0) && (s.text.ends_with("acetyl") && s.text != "acetyl" || !s.simple && whole_text(&s.text)) {
                if let Some(t) = self.acyl_with(o[0].0, r, "amide", "carboxamide", &[])?.and_then(|s| s.text.strip_suffix("amide").map(str::to_string)) {
                    return Ok(Sub::complex(format!("{t}amido")));
                }
            }
            if let Some(t) = &s.amido {
                return Ok(Sub { text: t.clone(), simple: s.simple, amido: None, unit: false });
            }
        }
        if order == 1 && a.iso.is_none() && a.rs.is_none() && o.iter().all(|x| x.1 == 1) {
            if let Some(s) = if self.opt.full { None } else { self.amido(r, &o)? } {
                return Ok(s);
            }
        }
        let word = match order {
            1 => "amino",
            2 => "imino",
            _ => return Err(NameError::Unsupported("nitrogen substituent".into())),
        };
        // `(2H2)amino`, `methyl(2H)amino`: 1 つでも、N にほかの水素があれば数を書く
        let hot: Vec<(String, u16)> = o.iter().filter(|x| !self.opt.full && m.el(x.0) == "H").filter_map(|x| Some(("H".to_string(), m.atoms[x.0].iso.filter(|&i| i <= 3)?))).collect();
        if !hot.is_empty() && a.iso.is_none() {
            let l = o.iter().filter(|x| m.el(x.0) != "H" || m.atoms[x.0].iso.is_none_or(|i| i > 3)).map(|&(b, k)| Ok((At::None, self.sub(b, r, k, None)?))).collect::<R<Vec<_>>>()?;
            let bare = l.is_empty();
            let mut i = nuclides(&{ let mut h = hot.clone(); h.sort(); h }, 1);
            if hot.len() == 1 && a.h > 0 {
                i = i.replace("H)", "H1)");
            }
            return Ok(Sub { simple: bare, text: format!("{}{i}{word}", Prefixes::new(l).text(false)), amido: None, unit: false });
        }
        let t = self.joined(r, from)?;
        Ok(Sub { simple: t.is_empty(), text: t + word, amido: None, unit: false })
    }

    /// `(N,N-dimethylmethanaminiumyl)acetate`, `N-methylmethanaminiumylidene` (P-73.6, P-74.1.3):
    /// 陽イオンの名前に `yl` を付けた基。付け根の結合を切った分子で、ふつうの aminium と同じに母体を選ぶ。
    fn aminiumyl(&self, r: usize, from: usize, order: u8) -> Option<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        let o = m.others(r, from);
        if self.opt.full || order > 2 || a.iso.is_some() || a.rs.is_some() || m.in_ring(r) || o.iter().any(|x| x.1 != 1 || !m.is_c(x.0)) {
            return None;
        }
        let mut w = m.clone();
        w.atoms[r].rad = 0;
        w.adj[r].retain(|x| x.0 != from);
        if let Some(l) = w.adj.get_mut(from) {
            l.retain(|x| x.0 != r);
        }
        let mut gs = Vec::new();
        crate::groups::amine_at(&w, r, 1, &mut gs);
        let g = gs.first_mut()?;
        g.suf = Suffix { rank: 0, on: if order == 1 { "aminiumyl" } else { "aminiumylidene" }, ..Suffix::default() };
        let suf = g.suf.clone();
        let t = Namer::new(&w, self.opt).best_parent(&[g], Some(&suf)).ok()?;
        Some(Sub::complex(t))
    }

    /// `acetohydrazido`, `ethanethioamido`, `ethanimidamido`, `benzenecarboximidohydrazido`, `benzenesulfonohydrazido`:
    /// アミド・ヒドラジドの名前の e を o に変えた基 (P-66.1.4.4, P-66.3.2.3, P-66.4.1.3.5, P-66.4.2.3.4)。
    fn amide_prefix(&self, r: usize, from: usize) -> R<Option<Sub>> {
        let m = self.m;
        let single = |n: usize| m.plain_n(n) && m.adj[n].iter().all(|x| x.1 == 1);
        if !single(r) {
            return Ok(None);
        }
        let far = m.hydrazine_partner(r).filter(|&b| b != from && single(b));
        if far.is_none() && m.hydrazine_partner(r).is_some() {
            return Ok(None);
        }
        let near = far.unwrap_or(r);
        // `N-(methanesulfonyl)acetamido`: 炭素のアミドが先 (`amido`)
        if far.is_none() && m.adj[r].iter().any(|x| x.0 != from && m.acyl(x.0).is_some_and(|k| m.el(k.x) == "O" && k.y == [r] && k.z.iter().all(|&z| m.is_c(z)))) {
            return Ok(None);
        }
        // 結合点の N の置換基は、ヒドラジドでは N'、アミドでは N
        let mut best: Option<Sub> = None;
        for &(c, _) in m.adj[near].iter().filter(|x| x.0 != r && x.0 != from) {
            let mut more = Vec::new();
            for &(b, o) in m.adj[near].iter().filter(|x| ![c, r, from].contains(&x.0)) {
                more.push(("N", b, near, o));
            }
            if far.is_some() {
                more.extend(m.adj[r].iter().filter(|x| ![near, from].contains(&x.0)).map(|x| ("N'", x.0, r, x.1)));
            }
            if more.iter().any(|x| m.el(x.1) == "H") {
                continue;
            }
            let word = if far.is_some() { "hydrazid" } else { "amid" };
            let subs = |l: &[(&'static str, usize, usize, u8)]| l.iter().map(|&(t, b, a, o)| Ok((t, self.sub(b, a, o, m.ez.get(&key(a, b)).copied())?))).collect::<R<Vec<_>>>();
            let t = if m.is_c(c) && !m.in_ring(c) {
                let Some(k) = m.acyl(c).filter(|k| m.atoms[k.x].q == 0) else { continue };
                if !self.mark(&[c, k.x, near, r]).is_empty() {
                    continue;
                }
                let lone = m.adj[k.x].len() == 1;
                let rest: Vec<usize> = k.y.iter().copied().filter(|&y| y != near).collect();
                if let (&[y], "O" | "S", true, true) = (&rest[..], m.el(k.x), lone && far.is_some() && more.is_empty(), k.z.is_empty()) {
                    // `(hydrazinecarbohydrazido)acetic acid` (P-68.3.1.2.5), `3-(diazenecarbohydrazido)propanoate` (P-68.3.1.3.4)
                    let w = if m.el(k.x) == "O" { "carbohydrazido" } else { "carbothiohydrazido" };
                    let azo = m.adj[y].iter().find(|b| b.1 == 2 && m.plain_n(y) && m.plain_n(b.0) && m.others(b.0, y).iter().all(|e| e.1 == 1 && m.el(e.0) != "N")).map(|b| b.0);
                    if let Some(b) = azo.filter(|&b| self.mark(&[y, b]).is_empty()) {
                        let z = m.ez.get(&key(y, b)).map(|z| format!("({z})-")).unwrap_or_default();
                        return Ok(Some(Sub::complex(format!("{z}{}diazene{w}", self.joined(b, y)?))));
                    }
                    let Some(h) = self.hydrazine_acyl(y, c)? else { continue };
                    return Ok(Some(Sub::complex(format!("{h}{w}"))));
                }
                if !rest.is_empty() || k.z.iter().any(|&z| !m.is_c(z) && !m.is_ring_n(z)) {
                    continue;
                }
                let (stem, add, tag) = match m.el(k.x) {
                    "O" if lone && far.is_some() => ("", "carbo", ""),
                    "S" if lone => ("thio", "carbothio", ""),
                    "N" if m.plain_n(k.x) => match m.hydrazine_partner(k.x).filter(|&b| m.adj[b].iter().all(|x| x.1 == 1 || m.is_c(x.0))) {
                        Some(b) => {
                            if !self.mark(&[b]).is_empty() {
                                continue;
                            }
                            more.extend(m.others(b, k.x).iter().map(|x| (if far.is_some() { "N''" } else { "N'" }, x.0, b, x.1)));
                            ("hydrazono", "carbohydrazono", "")
                        }
                        None => ("imido", "carboximido", if far.is_some() { "N''" } else { "N'" }),
                    },
                    _ => continue,
                };
                // 母音の前の o を落とす: imid(o)amide, hydrazon(o)amide。thioamide は落とさない
                let join = |s: &str| format!("{}{word}e", if word == "amid" && !s.ends_with("thio") { s.trim_end_matches('o') } else { s });
                self.acyl_tags(c, near, &join(stem), &join(add), subs(&more)?, tag)?.map(|s| s.text)
            } else if m.el(c) == "S" && m.atoms[c].q == 0 && m.atoms[c].rs.is_none() && (far.is_some() || !more.is_empty()) {
                let o: Vec<(usize, u8)> = m.others(c, near);
                let ox: Vec<usize> = o.iter().filter(|b| b.1 == 2 && m.el(b.0) == "O" && m.atoms[b.0].q == 0).map(|b| b.0).collect();
                let rest: Vec<usize> = o.iter().filter(|b| b.1 == 1).map(|b| b.0).collect();
                let (&[y], 1 | 2) = (&rest[..], ox.len()) else { continue };
                if o.len() != ox.len() + 1 || m.in_ring(c) || !self.mark(&[&ox[..], &[c, near, r]].concat()).is_empty() || !m.is_c(y) || m.is_acyl_c(y) {
                    continue;
                }
                // `(N-cyclopropylmethanesulfonamido)acetic acid` (P-66.1.1.4.3)
                let w = format!("{}{}", if ox.len() == 2 { "sulfon" } else { "sulfin" }, if far.is_some() { "ohydrazide" } else { "amide" });
                let extra: Vec<(At2, Sub)> = subs(&more)?.into_iter().map(|(tag, s)| (At2 { tag, pos: None }, s)).collect();
                let core: HashSet<usize> = ox.iter().copied().chain([c]).collect();
                if m.in_ring(y) {
                    let skel = Skel::Ring(m.sys_of[y].unwrap());
                    Some(self.build(&Job { skel: &skel, anchors: vec![y], end: End::Add(w.clone()), core, from: None, extra, ez: vec![], iso: String::new() })?.text)
                } else if self.chain_c(y) {
                    let paths = self.paths_through(y);
                    Some(self.best_chain(paths, c, &|_| Job { skel: &Skel::Ring(0), anchors: vec![y], end: End::Add(w.clone()), core: core.clone(), from: None, extra: extra.clone(), ez: vec![], iso: String::new() })?.0)
                } else {
                    None
                }
            } else {
                None
            };
            let Some(t) = t.and_then(|t| t.strip_suffix('e').map(|h| format!("{h}o"))) else { continue };
            let simple = matches!(t.as_str(), "acetohydrazido" | "formohydrazido" | "benzohydrazido") || t.strip_suffix("animidamido").is_some_and(|s| (1..100).any(|n| stem(n) == s));
            let s = Sub { simple, ..Sub::complex(t) };
            if best.as_ref().is_none_or(|b| (s.text.len(), &s.text) < (b.text.len(), &b.text)) {
                best = Some(s);
            }
        }
        Ok(best)
    }

    /// `y` を通る炭素鎖のすべての道 (置換基の付く原子が途中にあってもよい)。
    fn paths_through(&self, y: usize) -> Vec<Vec<usize>> {
        let ok = |v: usize| self.chain_c(v);
        let arms = self.chain_paths(y, &ok);
        let mut paths = arms.clone();
        for (i, p) in arms.iter().enumerate() {
            for q in &arms[..i] {
                if p.len() > 1 && q.len() > 1 && p[1] != q[1] {
                    let mut v: Vec<usize> = p.iter().rev().copied().collect();
                    v.extend(&q[1..]);
                    paths.push(v);
                }
            }
        }
        paths
    }

    /// 置換されたアミドの基 (`N-methylacetamido`) とアニリノ基 (`4-chloro-N-methylanilino`, P-62.2.1.1.1)。
    fn amido(&self, n: usize, o: &[(usize, u8)]) -> R<Option<Sub>> {
        let m = self.m;
        let mut best: Option<(std::cmp::Reverse<usize>, Vec<Vec<Loc>>, Sub)> = None;
        if o.len() == 2 {
            for (c, other) in [(o[0].0, o[1].0), (o[1].0, o[0].0)] {
                if m.acyl(c).is_none_or(|k| m.el(k.x) != "O" || m.adj[k.x].len() > 1 || !k.y.iter().all(|&y| y == n)) || m.acyl(c).is_some_and(|k| k.z.iter().any(|&z| !m.is_c(z))) {
                    continue;
                }
                let more = self.sub(other, n, 1, None)?;
                if let Some(s) = self.acyl_with(c, n, "amide", "carboxamide", &[more])? {
                    let k = (std::cmp::Reverse(0), vec![], s);
                    if best.as_ref().is_none_or(|b| (k.2.text.len(), &k.2.text) < (b.2.text.len(), &b.2.text)) {
                        best = Some(k);
                    }
                }
            }
            if let Some(b) = best {
                // `N-…benzamide` → `N-…benzamido`
                return Ok(b.2.text.strip_suffix("amide").filter(|_| self.mark(&m.adj[n].iter().flat_map(|x| m.adj[x.0].iter().map(|y| y.0).filter(|&y| m.el(y) == "O")).collect::<Vec<_>>()).is_empty()).map(|t| Sub::complex(format!("{t}amido"))));
            }
        }
        for &(c, _) in o {
            let Some(s) = m.sys_of[c].filter(|&s| m.is_c(c) && m.systems[s].len() == 6 && m.systems[s].iter().all(|&a| m.is_c(a) && m.atoms[a].q == 0)) else { continue };
            let skel = Skel::Ring(s);
            let mut extra = Vec::new();
            for &(x, _) in o.iter().filter(|x| x.0 != c) {
                extra.push((At2 { tag: "N", pos: None }, self.sub(x, n, 1, None)?));
            }
            let core = HashSet::from([n]);
            let job = Job { skel: &skel, anchors: vec![c], end: End::On("amine".into()), core, from: None, extra, ez: vec![], iso: String::new() };
            let b = self.build(&job)?;
            let Some(t) = b.text.strip_suffix("aniline") else { continue };
            let k = (std::cmp::Reverse(self.n_subs(&m.systems[s], &HashSet::from([n]), None)), b.score, if t.is_empty() { Sub::simple("anilino") } else { Sub::complex(format!("{t}anilino")) });
            if best.as_ref().is_none_or(|b| (&k.0, &k.1, &k.2.text) < (&b.0, &b.1, &b.2.text)) {
                best = Some(k);
            }
        }
        Ok(best.map(|b| b.2))
    }

    fn sulfur_sub(&self, r: usize, from: usize, order: u8) -> R<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        let o = m.others(r, from);
        let (yl, ylidene, acid) = match a.el.as_str() {
            "S" => ("sulfanyl", "sulfanylidene", "sulf"),
            "Se" => ("selanyl", "selanylidene", "selen"),
            _ => ("tellanyl", "tellanylidene", "tellur"),
        };
        if a.q == 0 && m.lambda(r).is_none() {
            if order == 2 {
                return Ok(Sub::simple(ylidene));
            }
            if o.is_empty() {
                return Ok(Sub::simple(yl));
            }
            let x = o[0].0;
            // チオシアナト
            if m.is_cyano(x) && a.el != "Te" {
                {
                    // `3-(thiocyanato)propanoic acid` (P-65.2.2): 前の語と「thio」で切れて見えないように括弧で囲む
                    let t = Sub::simple(if a.el == "S" { "thiocyanato" } else { "selenocyanato" });
                    return Ok(Sub { simple: self.opt.full, ..t });
                }
            }
            // -S-S-R
            if m.el(x) == a.el && !m.in_ring(x) && m.atoms[x].q == 0 && m.lambda(x).is_none() {
                let mut n = 2;
                let (mut p, mut c) = (r, x);
                loop {
                    let f = m.others(c, p);
                    let t = match f.first() {
                        None => String::new(),
                        Some(&(y, _)) if m.el(y) == a.el && !m.in_ring(y) && m.atoms[y].q == 0 && m.lambda(y).is_none() => {
                            n += 1;
                            p = c;
                            c = y;
                            continue;
                        }
                        Some(&(y, o)) => self.sub(y, c, o, None)?.enc(),
                    };
                    return Ok(Sub { simple: t.is_empty(), text: format!("{t}{}{yl}", di(n)), amido: None, unit: false });
                }
            }
            let s = self.sub(x, r, o[0].1, None)?;
            return Ok(Sub::complex(format!("{}{yl}", s.enc())));
        }
        if a.q == -1 && o.is_empty() && order == 1 && a.el == "S" {
            return Ok(Sub::simple("sulfido"));
        }
        // `methanesulfonimidoyl`, `S-aminosulfonimidoyl`, `ethanesulfinimidoyl`, `ethanesulfonothioyl` (P-65.3.2.2.2, P-66.4.1.3)
        if a.q == 0 && order == 1 && a.h == 0 && a.el == "S" && matches!(o.len(), 2 | 3) && !self.opt.full {
            let plain = |b: usize| m.atoms[b].q == 0 && m.atoms[b].iso.is_none();
            let ends = |e: &str| o.iter().filter(|b| b.1 == 2 && m.el(b.0) == e && m.adj[b.0].len() == 1 && plain(b.0)).count();
            let (nox, nth) = (ends("O"), ends("S"));
            let ims: Vec<usize> = o.iter().filter(|b| b.1 == 2 && m.imide_n(r, b.0) && plain(b.0)).map(|b| b.0).collect();
            let single: Vec<usize> = o.iter().filter(|b| b.1 == 1).map(|b| b.0).collect();
            let word = match (o.len(), nox, nth, ims.len()) {
                (3, 1, 0, 1) => "sulfonimidoyl",
                (3, 1, 1, 0) => "sulfonothioyl",
                (3, 0, 0, 2) if ims.iter().all(|&n| m.adj[n].len() == 1) => "sulfonodiimidoyl",
                (2, 0, 0, 1) => "sulfinimidoyl",
                (2, 0, 1, 0) => "sulfinothioyl",
                _ => "",
            };
            if let (&[y], false) = (&single[..], word.is_empty()) {
                let im = ims.first().copied().unwrap_or(r);
                let extra = if ims.is_empty() { vec![] } else { m.others(im, r).iter().map(|&(b, _)| Ok((At2 { tag: "N", pos: None }, self.sub(b, im, 1, None)?))).collect::<R<Vec<_>>>()? };
                let bare = extra.is_empty();
                let core: HashSet<usize> = o.iter().filter(|b| b.1 == 2).map(|b| b.0).chain([r]).collect();
                let end = || End::Add(word.to_string());
                let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                let t = if m.in_ring(y) && (m.is_c(y) || m.is_ring_n(y)) {
                    let skel = Skel::Ring(m.sys_of[y].unwrap());
                    Some(self.build(&Job { skel: &skel, anchors: vec![y], end: end(), core, from: None, extra, ez: vec![], iso: String::new() })?.text)
                } else if m.is_c(y) && self.chain_c(y) && !m.is_acyl_c(y) {
                    let paths = self.paths_through(y);
                    Some(self.best_chain(paths, r, &|_| Job { skel: &Skel::Ring(0), anchors: vec![y], end: end(), core: core.clone(), from: None, extra: extra.clone(), ez: vec![], iso: String::new() })?.0)
                } else if m.plain_n(y) || m.halide(y).is_some() || matches!(m.el(y), "O" | "S") && plain(y) {
                    // (`phenoxysulfinothioyl`: N がなければロカントは要らない)
                    let mut l = vec![(if ims.is_empty() { At::None } else { At::Tag("S".into()) }, self.sub(y, r, 1, None)?)];
                    l.extend(extra.into_iter().map(|x| (At::Tag("N".into()), x.1)));
                    Some(format!("{}{word}", Prefixes::new(l).text(false)))
                } else {
                    None
                };
                if let Some(t) = t.filter(|t| st.is_empty() || !self.opt.full || !t.starts_with('(')) {
                    // `2-(methanesulfonimidamido)benzoic acid` (P-66.4.1.3.5)
                    let amido = t.strip_suffix("imidoyl").filter(|_| !ims.is_empty() && bare && st.is_empty() && m.is_c(y)).map(|h| format!("{h}imidamido"));
                    return Ok(Sub { amido, ..Sub::complex(st + &t) });
                }
            }
        }
        // スルホニル・スルフィニル
        if a.q == 0 && order == 1 && a.h == 0 {
            let oxo = |b: &(usize, u8)| b.1 == 2 && m.el(b.0) == "O" && m.atoms[b.0].q == 0;
            let ox = o.iter().filter(|b| oxo(b)).count();
            let rest: Vec<(usize, u8)> = o.iter().copied().filter(|b| !oxo(b)).collect();
            if let (&[(y, 1)], 1 | 2) = (&rest[..], ox) {
                let w = format!("{acid}{}", if ox == 2 { "onyl" } else { "inyl" });
                let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                if m.el(y) == "O" && m.adj[y].len() == 1 && a.el == "S" && st.is_empty() {
                    return Ok(Sub::simple(match (ox, m.atoms[y].q) {
                        (2, 0) => "sulfo",
                        (2, _) => "sulfonato",
                        (_, 0) => "sulfino",
                        _ => "sulfinato",
                    }));
                }
                if m.el(y) == "N" && m.plain_n(y) && m.hydrazine_partner(y).is_none() && a.el == "S" && st.is_empty() {
                    let t = self.joined(y, r)?;
                    return Ok(Sub { simple: t.is_empty(), text: format!("{t}{}", if ox == 2 { "sulfamoyl" } else { "sulfinamoyl" }), amido: None, unit: false });
                }
                let core: HashSet<usize> = m.others(r, y).iter().map(|x| x.0).chain([r]).collect();
                let chain_c = m.is_c(y) && self.chain_c(y) && !m.is_acyl_c(y);
                let parent_text = |w: &str| -> R<String> {
                    if !m.in_ring(y) {
                        let paths = self.paths_through(y);
                        return Ok(self.best_chain(paths, r, &|_| Job { skel: &Skel::Ring(0), anchors: vec![y], end: End::Add(w.into()), core: core.clone(), from: None, extra: vec![], ez: vec![], iso: String::new() })?.0);
                    }
                    let skel = Skel::Ring(m.sys_of[y].unwrap());
                    Ok(self.build(&Job { skel: &skel, anchors: vec![y], end: End::Add(w.into()), core: core.clone(), from: None, extra: vec![], ez: vec![], iso: String::new() })?.text)
                };
                let t = if m.in_ring(y) || chain_c {
                    parent_text(&w)?
                } else if let Some(h) = self.hydrazine_acyl(y, r)?.filter(|_| a.el == "S") {
                    format!("{h}{w}")
                } else {
                    format!("{}{w}", self.sub(y, r, 1, None)?.enc())
                };
                // `(S)-(1R,2S)-2-fluorocyclohexane-1-sulfinyl`。最後の手段では続けずに `(S)-[(1R,2S)-2-fluorocyclohexyl]sulfinyl`
                let t = if !st.is_empty() && t.starts_with('(') && (self.opt.full || a.el != "S") { format!("{}{w}", self.sub(y, r, 1, None)?.enc()) } else { t };
                let amido = (a.el == "S" && (ox == 2 && t.ends_with("sulfonyl") || ox == 1 && st.is_empty() && !self.opt.full && t.ends_with("sulfinyl")) && (m.in_ring(y) || m.is_c(y))).then(|| format!("{}amido", &t[..t.len() - 2]));
                // `(dimethyl-1,2-oxazole-4-sulfonyl)…` → `3,5-dimethyl-1,2-oxazole-4-sulfonamido`
                let amido = match amido {
                    Some(_) if (m.in_ring(y) || chain_c) && m.el(from) == "N" && whole_text(&t) => parent_text("sulfonamide")?.strip_suffix('e').map(|x| format!("{x}o")),
                    x => x,
                };
                return Ok(Sub { text: st + &t, simple: false, amido, unit: false });
            }
        }
        self.hetero_sub(r, from, order)
    }

    // ------------------------------------------------------------------
    // ヘテロ原子の母体 (azane, silane, phosphane, ...)
    // ------------------------------------------------------------------

    /// 陰イオンの原子を -uide (ヒドリドの付加) で書くか。13 族、`methyliodanuide`、`pentafluorosilanuide`、
    /// `hexafluoro-lambda5-phosphanuide`。ほかは -ide (H+ を除く)。
    fn hydride_added(&self, a: usize) -> bool {
        let m = self.m;
        m.atoms[a].q == -1
            && match m.el(a) {
                "B" | "Al" | "Ga" | "In" | "Tl" => true,
                "Cl" | "Br" | "I" => m.bond_sum(a) >= 2,
                "Si" | "Ge" | "Sn" | "Pb" => m.bond_sum(a) == 5,
                // `tetramethylphosphanuide`, `difluoro(phenyl)sulfanuide`
                "P" | "As" | "Sb" => m.bond_sum(a) == 6 || m.bond_sum(a) == 4 && m.adj[a].iter().all(|x| x.1 == 1),
                "S" | "Se" | "Te" => m.bond_sum(a) == 3 && m.adj[a].iter().all(|x| x.1 == 1),
                _ => false,
            }
    }

    fn hydride(&self, a: usize) -> R<(&'static str, String)> {
        let m = self.m;
        // `trichlorozinc(1-)`, `hexafluorogermanium(2-)`
        if m.atoms[a].h == 0 && (m.atoms[a].q == -1 && !matches!(m.el(a), "Al" | "Ga" | "In" | "Tl" | "Sn" | "Pb" | "Bi") || m.atoms[a].q < -1) {
            let n = match m.el(a) {
                "Si" => Some("silicon"),
                "Ge" => Some("germanium"),
                e => crate::inorganic::metal(e),
            };
            if let Some(n) = n.filter(|_| m.atoms[a].q < -1 || !matches!(m.el(a), "Si" | "Ge")) {
                return Ok((n, String::new()));
            }
        }
        // `chloroplatinum(1+)`, `butyltin(3+)`: 陽イオンの金属は元素名
        if m.atoms[a].q > 0 && m.atoms[a].h == 0 && m.el(a) != "Bi" {
            if let Some(n) = crate::inorganic::metal(m.el(a)) {
                return Ok((n, String::new()));
            }
        }
        let (h, _): (&str, u8) = match m.el(a) {
            "N" => ("azane", 3),
            "P" => ("phosphane", 3),
            "As" => ("arsane", 3),
            "Sb" => ("stibane", 3),
            "Bi" => ("bismuthane", 3),
            "Si" => ("silane", 4),
            "Ge" => ("germane", 4),
            "Sn" => ("stannane", 4),
            "Pb" => ("plumbane", 4),
            "B" => ("borane", 3),
            "Al" => ("alumane", 3),
            "Ga" => ("gallane", 3),
            "In" => ("indigane", 3),
            "Tl" => ("thallane", 3),
            "O" => ("oxidane", 2),
            "S" => ("sulfane", 2),
            "Se" => ("selane", 2),
            "Te" => ("tellane", 2),
            "Po" => ("polane", 2),
            "I" => ("iodane", 1),
            "Br" => ("bromane", 1),
            "Cl" => ("chlorane", 1),
            "F" => ("fluorane", 1),
            "At" => ("astatane", 1),
            e => match crate::inorganic::metal(e) {
                // 配位子の数は決まっていないので、水素のない中性の金属だけ (`dichloroplatinum`)
                Some(n) if m.atoms[a].q == 0 && m.atoms[a].h == 0 => return Ok((n, String::new())),
                _ => return Err(NameError::Unsupported(format!("element {e}"))),
            },
        };
        // -uide の λ はヒドリドを加える前の結合数
        let l = if self.hydride_added(a) && !matches!(std_valence(m.el(a)), Some(3)) || self.hydride_added(a) && matches!(m.el(a), "P" | "As" | "Sb") {
            let n = m.bond_sum(a) - 1;
            (Some(n) != std_valence(m.el(a)).map(i32::from)).then_some(n)
        } else {
            m.lambda(a)
        };
        let l = l.map(|n| format!("lambda{n}-")).unwrap_or_default();
        Ok((h, l))
    }

    /// ヘテロ原子 `r` のイミノ基の E/Z (`(Z)-ethyl(methyl)(phenylimino)azanium`)。
    fn imino_ez(&self, r: usize, from: usize) -> String {
        let m = self.m;
        // 中心にも記述子があるときは続けて書けない (InChI は S=N の E/Z を区別しない)
        if m.atoms[r].rs.is_some() {
            return String::new();
        }
        let z = m.others(r, from).iter().find(|b| b.1 == 2 && m.el(b.0) == "N").and_then(|b| m.ez.get(&key(r, b.0)));
        z.map(|z| format!("({z})-")).unwrap_or_default()
    }

    /// ケイ素・ゲルマニウム・スズ・リンの枝のない鎖の端に付く基: `disilanyl`, `pentamethyldisilanyl`,
    /// `2,2,2-trimethyldisilan-1-yl` (P-21.2.2, P-14.3.4)。
    fn hetero_chain_sub(&self, r: usize, from: usize) -> R<Option<Sub>> {
        let m = self.m;
        let el = m.el(r);
        let stem = match el {
            "Si" => "silan",
            "Ge" => "german",
            "Sn" => "stannan",
            "P" => "phosphan",
            "As" => "arsan",
            "Sb" => "stiban",
            "Bi" => "bismuthan",
            _ => return Ok(None),
        };
        if let Some(&(b, 2)) = m.others(r, from).iter().find(|b| m.el(b.0) == el && b.1 == 2) {
            return self.hetero_ene_sub(r, from, b, stem);
        }
        let mut chain = vec![r];
        let mut prev = from;
        loop {
            let a = chain[chain.len() - 1];
            let x = &m.atoms[a];
            if x.q != 0 || x.rad != 0 || x.rs.is_some() || m.in_ring(a) || m.lambda(a).is_some() || m.adj[a].iter().any(|b| b.1 != 1) {
                return Ok(None);
            }
            let next: Vec<usize> = m.others(a, prev).iter().map(|b| b.0).filter(|&b| m.el(b) == el).collect();
            prev = a;
            match next[..] {
                [] => break,
                [b] if !chain.contains(&b) => chain.push(b),
                _ => return Ok(None),
            }
        }
        if chain.len() < 2 || m.el(from) == el || !self.mark(&chain).is_empty() {
            return Ok(None);
        }
        let mut l = Vec::new();
        for (i, &a) in chain.iter().enumerate() {
            for &(b, o) in m.adj[a].iter().filter(|b| b.0 != from && !chain.contains(&b.0)) {
                l.push((At::Loc(Loc::num(i + 1)), self.sub(b, a, o, None)?));
            }
        }
        let parent = format!("{}{stem}", crate::text::di(chain.len()));
        if l.is_empty() && chain.len() == 2 {
            return Ok(Some(Sub::simple(&format!("{parent}yl"))));
        }
        // 水素がすべて同じ基に置き換わっていれば位置番号は要らない
        let every = chain.iter().all(|&a| m.atoms[a].h == 0) && l.iter().all(|x| x.1.text == l[0].1.text);
        if every {
            let v = l.into_iter().map(|x| (At::None, x.1)).collect();
            return Ok(Some(Sub::complex(format!("{}{parent}{}yl", Prefixes::new(v).text(false), if chain.len() > 2 { "-1-" } else { "" }))));
        }
        Ok(Some(Sub::complex(format!("{}{parent}-1-yl", Prefixes::new(l).text(false)))))
    }

    /// `phenyldiarsenyl`, `trimethyldisilenyl`, `1,2-dimethyldisilen-1-yl`
    fn hetero_ene_sub(&self, r: usize, from: usize, b: usize, stem: &str) -> R<Option<Sub>> {
        let m = self.m;
        let plain = |a: usize| {
            let x = &m.atoms[a];
            x.q == 0 && x.rad == 0 && x.rs.is_none() && !m.in_ring(a) && m.lambda(a).is_none() && m.adj[a].iter().filter(|y| y.1 != 1).count() == 1
        };
        if !plain(r) || !plain(b) || m.order(r, from) != 1 || m.el(from) == m.el(r) || !self.mark(&[r, b]).is_empty() || m.adj[b].iter().any(|y| y.0 != r && m.el(y.0) == m.el(r)) {
            return Ok(None);
        }
        let parent = format!("di{}en", stem.trim_end_matches("an"));
        let z = m.ez.get(&key(r, b)).map(|z| format!("({z})-")).unwrap_or_default();
        let mut l = Vec::new();
        for (i, a, skip) in [(1, r, from), (2, b, r)] {
            for &(y, o) in m.adj[a].iter().filter(|y| y.0 != skip && y.0 != r && y.0 != b) {
                l.push((At::Loc(Loc::num(i)), self.sub(y, a, o, None)?));
            }
        }
        if l.is_empty() {
            return Ok(Some(Sub::simple(&format!("{parent}yl"))));
        }
        let every = m.atoms[r].h == 0 && m.atoms[b].h == 0 && l.iter().all(|x| x.1.text == l[0].1.text);
        if every {
            let v = l.into_iter().map(|x| (At::None, x.1)).collect();
            return Ok(Some(Sub::complex(format!("{z}{}{parent}yl", Prefixes::new(v).text(false)))));
        }
        Ok(Some(Sub::complex(format!("{z}{}{parent}-1-yl", Prefixes::new(l).text(false)))))
    }

    /// シロキサンの鎖の基: `disiloxanyl`, `pentamethyldisiloxanyl`, `heptamethyltrisiloxan-3-yl`。
    /// 鎖は長いもの、結合点の番号の小さいもの、置換基の多いもの、その番号の小さいものの順に選ぶ (P-46.1)。
    fn siloxane_sub(&self, r: usize, from: usize) -> R<Option<Sub>> {
        let m = self.m;
        let el = m.el(r);
        let stem = match el {
            "Si" => "siloxan",
            "Ge" => "germoxan",
            "Sn" => "stannoxan",
            _ => return Ok(None),
        };
        let ok = |a: usize| {
            let x = &m.atoms[a];
            x.el == el && x.q == 0 && x.rad == 0 && x.rs.is_none() && x.iso.is_none() && !m.in_ring(a) && m.lambda(a).is_none() && m.adj[a].iter().all(|b| b.1 == 1 && m.el(b.0) != el)
        };
        if !ok(r) {
            return Ok(None);
        }
        // r から出る枝 (O, Si, O, Si, …) をすべて
        let mut arms: Vec<Vec<usize>> = Vec::new();
        let mut st = vec![vec![r]];
        while let Some(p) = st.pop() {
            for &(o, _) in &m.adj[p[p.len() - 1]] {
                let x = &m.atoms[o];
                if o == from || p.contains(&o) || x.el != "O" || x.q != 0 || x.iso.is_some() || m.in_ring(o) || m.adj[o].len() != 2 {
                    continue;
                }
                let b = m.others(o, p[p.len() - 1])[0].0;
                if ok(b) && !p.contains(&b) {
                    let mut q = p.clone();
                    q.extend([o, b]);
                    st.push(q);
                }
            }
            if p.len() > 1 {
                arms.push(p[1..].to_vec());
            }
            if arms.len() > 300 {
                return Ok(None);
            }
        }
        if arms.is_empty() {
            return Ok(None);
        }
        arms.push(vec![]);
        // 2 本の枝をつないだ鎖 (結合点は前の枝の長さ + 1 番)
        let mut chains: Vec<(Vec<usize>, usize)> = Vec::new();
        for a in &arms {
            for b in &arms {
                if !a.is_empty() && a.first() == b.first() || a.len() > b.len() {
                    continue;
                }
                let c: Vec<usize> = a.iter().rev().copied().chain([r]).chain(b.iter().copied()).collect();
                chains.push((c, a.len() + 1));
            }
        }
        let len = chains.iter().map(|c| c.0.len()).max().unwrap_or(0);
        let low = chains.iter().filter(|c| c.0.len() == len).map(|c| c.1).min().unwrap_or(1);
        let mut best = None;
        for (chain, at) in chains.iter().filter(|c| c.0.len() == len && c.1 == low) {
            let mut l = Vec::new();
            for (i, &a) in chain.iter().enumerate().step_by(2) {
                for &(b, o) in m.adj[a].iter().filter(|b| b.0 != from && !chain.contains(&b.0)) {
                    l.push((At::Loc(Loc::num(i + 1)), self.sub(b, a, o, None)?));
                }
            }
            let k = (std::cmp::Reverse(l.len()), Prefixes::new(l.clone()).low());
            if best.as_ref().is_none_or(|b: &(_, Vec<(At, Sub)>, usize)| k < b.0) {
                best = Some((k, l, *at));
            }
        }
        let Some((_, l, at)) = best else { return Ok(None) };
        let n = len / 2 + 1;
        let parent = format!("{}{stem}", crate::text::di(n));
        if l.is_empty() && n == 2 {
            return Ok(Some(Sub::simple(&format!("{parent}yl"))));
        }
        let every = !l.is_empty() && l.len() == 2 * n + 1 && l.iter().all(|x| x.1.text == l[0].1.text);
        let l = if every { l.into_iter().map(|x| (At::None, x.1)).collect() } else { l };
        let tail = if every && n == 2 { "yl".to_string() } else { format!("-{at}-yl") };
        Ok(Some(Sub::complex(format!("{}{parent}{tail}", Prefixes::new(l).text(false)))))
    }

    fn hetero_sub(&self, r: usize, from: usize, order: u8) -> R<Sub> {
        let m = self.m;
        let a = &m.atoms[r];
        if order == 1 && !self.opt.full {
            if let Some(s) = self.siloxane_sub(r, from)? {
                return Ok(s);
            }
            if let Some(s) = self.hetero_chain_sub(r, from)? {
                return Ok(s);
            }
        }
        let subs = self.joined(r, from)?;
        if a.el == "P" && order == 1 && a.q == 0 {
            let o = m.others(r, from);
            let ox = o.iter().filter(|b| b.1 == 2 && m.el(b.0) == "O" && m.adj[b.0].len() == 1 && m.atoms[b.0].q == 0).count();
            let rest: Vec<usize> = o.iter().filter(|b| b.1 == 1).map(|b| b.0).collect();
            if ox == 1 && rest.len() == 2 && o.len() == 3 {
                let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                if rest.iter().all(|&b| m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == 0) {
                    return Ok(Sub::simple("phosphono"));
                }
                let mut l = Vec::new();
                for &b in &rest {
                    l.push((At::None, self.sub(b, r, 1, None)?));
                }
                return Ok(Sub::complex(format!("{st}{}phosphoryl", Prefixes::new(l).text(false))));
            }
        }
        // `(diethoxyphosphorothioyl)oxy`, `dimethylphosphinothioyl` (P-67.1.4.1)
        if a.el == "P" && order == 1 && a.q == 0 && a.iso.is_none() && !self.opt.full {
            let (s, rest): (Vec<_>, Vec<_>) = m.others(r, from).into_iter().partition(|b| b.1 == 2);
            if let (&[(s, _)], 2) = (&s[..], rest.len()) {
                if matches!(m.el(s), "S" | "Se") && m.adj[s].len() == 1 && m.atoms[s].q == 0 && m.atoms[s].iso.is_none() && rest.iter().all(|b| b.1 == 1) {
                    let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                    let l = rest.iter().map(|b| Ok((At::None, self.sub(b.0, r, 1, None)?))).collect::<R<Vec<_>>>()?;
                    let w = if rest.iter().all(|b| m.is_c(b.0)) { "phosphino" } else { "phosphoro" };
                    let w = format!("{w}{}", if m.el(s) == "S" { "thioyl" } else { "selenoyl" });
                    return Ok(Sub::complex(format!("{st}{}{w}", Prefixes::new(l).text(false))));
                }
            }
        }
        // `P,P-dimethoxyphosphinimidoyl` (P-67.1.4.1)
        if a.el == "P" && order == 1 && a.q == 0 && a.h == 0 && a.iso.is_none() && !self.opt.full {
            let (n, rest): (Vec<_>, Vec<_>) = m.others(r, from).into_iter().partition(|b| b.1 == 2);
            if let (&[(n, _)], 2) = (&n[..], rest.len()) {
                if m.el(n) == "N" && m.atoms[n].q == 0 && !m.in_ring(n) && m.atoms[n].iso.is_none() && m.others(n, r).iter().all(|b| b.1 == 1) && !m.ez.contains_key(&key(r, n)) && rest.iter().all(|b| b.1 == 1) {
                    let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                    let mut l = rest.iter().map(|b| Ok((At::Tag("P".into()), self.sub(b.0, r, 1, None)?))).collect::<R<Vec<_>>>()?;
                    for (b, k) in m.others(n, r) {
                        l.push((At::Tag("N".into()), self.sub(b, n, k, None)?));
                    }
                    return Ok(Sub::complex(format!("{st}{}phosphinimidoyl", Prefixes::new(l).text(false))));
                }
            }
        }
        if matches!(a.el.as_str(), "As" | "Sb") && order == 1 && a.q == 0 && a.iso.is_none() && !self.opt.full {
            let o = m.others(r, from);
            if o.len() == 3 && o.iter().all(|b| m.el(b.0) == "O" && m.adj[b.0].len() == 1 && m.atoms[b.0].q == 0 && m.atoms[b.0].iso.is_none()) && o.iter().filter(|b| b.1 == 2).count() == 1 {
                return Ok(Sub::simple(if a.el == "As" { "arsono" } else { "stibono" }));
            }
            // `(dimethylarsoryl)…`, `[hydroxy(phenyl)arsoryl]…` (P-67.1.4.1)
            let (x, rest): (Vec<_>, Vec<_>) = o.iter().partition(|b| b.1 == 2);
            if let (&[(x, _)], 2) = (&x[..], rest.len()) {
                if m.el(x) == "O" && m.adj[x].len() == 1 && m.atoms[x].q == 0 && m.atoms[x].iso.is_none() && rest.iter().all(|b| b.1 == 1) {
                    let st = a.rs.map(|c| format!("({c})-")).unwrap_or_default();
                    let l = rest.iter().map(|b| Ok((At::None, self.sub(b.0, r, 1, None)?))).collect::<R<Vec<_>>>()?;
                    return Ok(Sub::complex(format!("{st}{}{}", Prefixes::new(l).text(false), if a.el == "As" { "arsoryl" } else { "stiboryl" })));
                }
            }
        }
        if a.el == "B" && order == 1 && a.q == 0 && m.others(r, from).iter().all(|b| m.el(b.0) == "O" && m.adj[b.0].len() == 1 && m.atoms[b.0].q == 0) && m.adj[r].len() == 3 {
            return Ok(Sub::simple("borono"));
        }
        // `iodosylbenzene`, `perchlorylbenzene` (P-67.1.4.5)
        if order == 1 && a.q == 0 && a.h == 0 && a.iso.is_none() && !self.opt.full {
            let o = m.others(r, from);
            let w = match m.el(r) {
                "Cl" => "chlor",
                "Br" => "brom",
                "I" => "iod",
                _ => "",
            };
            if !w.is_empty() && !o.is_empty() && o.iter().all(|b| b.1 == 2 && m.el(b.0) == "O" && m.adj[b.0].len() == 1 && m.atoms[b.0].q == 0 && m.atoms[b.0].iso.is_none()) {
                let t = match o.len() {
                    1 => format!("{w}osyl"),
                    2 => format!("{w}yl"),
                    _ => format!("per{w}yl"),
                };
                return Ok(Sub::simple(&t));
            }
        }
        let (h, l) = self.hydride(r)?;
        if !h.ends_with("ane") {
            if a.q != 0 || order > 3 {
                return Err(NameError::Unsupported(format!("element {} in a substituent", m.el(r))));
            }
            let text = format!("{subs}{}{}", crate::inorganic::metal_stem(h), ["io", "iylidene", "iylidyne"][order as usize - 1]);
            return Ok(Sub { simple: subs.is_empty(), text, amido: None, unit: false });
        }
        let root = &h[..h.len() - 1];
        let base = match a.q {
            0 => match h {
                "silane" => "silyl".to_string(),
                "germane" => "germyl".into(),
                "stannane" => "stannyl".into(),
                "plumbane" => "plumbyl".into(),
                _ => format!("{root}yl"),
            },
            1 => format!("{root}iumyl"),
            -1 if self.hydride_added(r) => format!("{root}uidyl"),
            -1 => format!("{root}idyl"),
            _ => return Err(NameError::Unsupported("multiply charged atom".into())),
        };
        let base = match order {
            1 => base,
            2 => format!("{base}idene"),
            _ => format!("{base}idyne"),
        };
        let mut t = subs;
        if !l.is_empty() && !t.is_empty() && !t.ends_with('-') {
            t.push('-');
        }
        // `(Z)-(メトキシイミノ)(オキシド)アザニウミル`: イミノの側には E/Z を書く場所がない
        // `{(Z)-[メチル(オキシド)アザニウミリデン]アミノ}`: 結合の相手が N なら、そちらにも書く場所がない
        let back = if order == 2 && a.rs.is_none() && m.adj[r].iter().any(|x| x.0 == from && m.el(from) == "N") { m.ez.get(&key(r, from)) } else { None };
        let ez = back.map(|z| format!("({z})-")).unwrap_or_else(|| self.imino_ez(r, from));
        let simple = t.is_empty() && l.is_empty();
        Ok(Sub { text: format!("{ez}{t}{l}{base}"), simple, amido: None, unit: false })
    }

    /// ほかに母体がないときだけ母体にする原子: 炭素のない小分子 (`difluoroazane`,
    /// `aminooxidanide`, `oxosilicon(2+)`) と、プロトン化した OH (`acetyloxidanium`)。
    fn last_resort(&self, a: usize) -> Option<u32> {
        let m = self.m;
        if m.in_ring(a) || m.is_c(a) || m.adj[a].is_empty() || m.adj[a].iter().any(|x| x.1 == 3) {
            return None;
        }
        let protonated = m.el(a) == "O" && m.atoms[a].q == 1 && m.atoms[a].h > 0;
        let inorganic = !m.atoms.iter().any(|x| x.el == "C") && (m.el(a) == "N" || m.atoms[a].q != 0);
        if protonated {
            return Some(rank::CATION + 3);
        }
        inorganic.then_some(rank::NONE + if m.el(a) == "N" { 1 } else { 2 })
    }

    /// ヘテロ原子が母体になれるときの順位。
    pub(crate) fn hetero_rank(&self, a: usize) -> Option<u32> {
        let m = self.m;
        if m.in_ring(a) || m.is_c(a) || m.adj[a].is_empty() {
            return None;
        }
        let q = m.atoms[a].q;
        let el = m.el(a);
        // `nitro(phenyl)azanide`, `benzoyl(pyridin-1-ium-1-yl)azanide`: 陰イオンが母体 (P-72.7)
        let aza = !self.opt.full && el == "N" && q == -1 && m.adj[a].iter().all(|x| x.1 == 1) && !m.adj[a].iter().any(|x| m.el(x.0) == "N" && m.others(x.0, a).iter().any(|y| m.el(y.0) == "N" && y.1 > 1));
        let pair = m.ylide_pair(a) && !aza;
        // ニトロ・アジドなどの電荷は母体にしない
        if q != 0 && !pair {
            let v = match el {
                "N" | "P" | "As" | "Sb" | "S" | "Se" | "Te" | "O" | "I" | "Bi" => true,
                // `dimethylchloranium`, `diphenylbromanium` (P-73.1.1.2)
                "Cl" | "Br" => q == 1 && m.adj[a].len() + usize::from(m.atoms[a].h) == 2 && m.adj[a].iter().all(|x| x.1 == 1 && m.is_c(x.0)),
                // `butylaluminum(2+)`
                "Al" | "Ga" | "In" | "Tl" if q > 0 && m.atoms[a].h == 0 => return Some(0),
                "B" if m.hydride_lost(a) => true,
                "B" | "Al" | "Ga" | "In" | "Tl" => q < 0,
                // `chloroplatinum(1+)`
                "Si" | "Ge" => q < 0 || m.hydride_lost(a),
                e if m.atoms[a].h == 0 && crate::inorganic::metal(e).is_some() => return Some(0),
                _ => false,
            };
            // `ethylidyneoxidanium`, `methylidynesilanide` (P-73.1.1, P-72.2.2.1)
            let triple = m.adj[a].iter().any(|x| x.1 == 3) && (self.opt.full || !matches!(el, "O" | "Si") || m.adj[a].len() > 1 || !m.adj[a].iter().all(|x| m.is_c(x.0)));
            if el == "O" && (q < 0 || self.opt.full) || triple {
                return None;
            }
            if v {
                return Some(if q > 0 { rank::CATION } else if el == "S" && m.adj[a].len() == 1 { return None } else { self.anion_rank(a) });
            }
            return None;
        }
        if pair {
            // N-オキシド・イリド: 他に何もなければ母体に
            return (q > 0 && matches!(el, "N" | "P" | "S" | "As") && m.adj[a].iter().all(|x| x.1 == 1)).then_some(rank::AMINE + 5);
        }
        if crate::inorganic::metal(el).is_some() && !matches!(el, "Al" | "Ga" | "In" | "Tl" | "Sn" | "Pb" | "Bi") {
            // 置換基の名前がないので、いつも母体にする
            return (m.atoms[a].h == 0).then_some(0);
        }
        Some(match el {
            "N" => return None,
            "P" => rank::HETERO,
            "As" => rank::HETERO + 1,
            "Sb" => rank::HETERO + 2,
            "Bi" => rank::HETERO + 3,
            "Si" => rank::HETERO + 4,
            "Ge" => rank::HETERO + 5,
            "Sn" => rank::HETERO + 6,
            "Pb" => rank::HETERO + 7,
            "B" => rank::HETERO + 8,
            // 13 族は置換命名法 (P-68.1): `trimethylgallane`, `4-(dimethylindiganyl)benzoic acid`
            "Al" | "Ga" | "In" | "Tl" => rank::HETERO + 9,
            // `pentafluoro(phenyl)-lambda6-sulfane`, `dichloro(methyl)-lambda3-iodane`: 炭素より上位 (P-44.1.2)。
            // S=O はスルホンなどの接頭語になる
            "S" | "Se" | "Te" | "I" | "Br" | "Cl" if !self.opt.full && m.lambda(a).is_some() && m.adj[a].iter().all(|x| m.is_c(x.0) || x.1 == 1) && !(0..m.atoms.len()).any(|b| m.in_ring(b) && !m.is_c(b)) => rank::HETERO + if matches!(el, "S" | "Se" | "Te") { 8 } else { 9 },
            "S" | "Se" | "Te" | "Po" | "I" | "Br" | "Cl" if m.lambda(a).is_some() => rank::NONE + 1,
            // 2 原子だけの成分 (`fluorobromane`, `deuteriochlorane`)
            "I" | "Br" | "Cl" | "F" if m.atoms.len() == 2 => rank::NONE + 10 + ["I", "Br", "Cl", "F"].iter().position(|x| *x == el).unwrap() as u32,
            "O" | "S" | "Se" | "Te" | "Po" if m.adj[a].len() == 2 || m.atoms[a].h > 0 => rank::NONE + 2,
            _ => return None,
        })
    }

    /// 母体水素化物の上の接尾語 `triphenyl-lambda5-phosphanone`, `trimethylsilanol`: (外す原子, 語, 順位)。
    fn hydride_suffix(&self, a: usize) -> Option<(Vec<usize>, String, u32)> {
        let m = self.m;
        if self.opt.full || m.in_ring(a) || m.atoms[a].q != 0 || m.atoms[a].iso.is_some() {
            return None;
        }
        let lone = |b: usize, h: u8| m.adj[b].len() == 1 && m.atoms[b].q == 0 && m.atoms[b].h == h && m.atoms[b].iso.is_none();
        // `tris(aziridin-1-yl)-lambda5-phosphanone`: 環の窒素は置換基
        let ring_n = |b: usize| matches!(m.el(a), "P" | "As" | "Sb") && m.is_ring_n(b) && m.atoms[b].q == 0;
        // `(methylamino)silanetriol`, `methoxydi(methyl)silanol`: ヒドロキシ基はアミンやエーテルより上位
        let silanol = matches!(m.el(a), "Si" | "Ge" | "Sn" | "Pb") && m.adj[a].iter().any(|x| m.el(x.0) == "O" && lone(x.0, 1));
        let side = |b: usize| {
            m.atoms[b].q == 0 && match m.el(b) {
                "N" => !m.adj[b].iter().any(|x| x.1 != 1 || m.is_acyl_c(x.0)),
                "O" | "S" => m.others(b, a).iter().any(|x| m.is_c(x.0) && !m.is_acyl_c(x.0)),
                _ => m.halide(b).is_some(),
            }
        };
        let (cut, rest): (Vec<(usize, u8)>, Vec<(usize, u8)>) = m.adj[a].iter().partition(|x| !m.is_c_or_link(x.0) && !ring_n(x.0) && !(silanol && side(x.0)));
        if rest.is_empty() && !silanol || rest.iter().any(|x| x.1 != 1) || cut.is_empty() {
            return None;
        }
        let atoms: Vec<usize> = cut.iter().map(|x| x.0).collect();
        match m.el(a) {
            "P" | "As" | "Sb" | "Bi" if cut.len() == 1 && cut[0].1 == 2 && lone(cut[0].0, 0) => {
                let (w, r) = match m.el(cut[0].0) {
                    "O" => ("one", 1),
                    "S" => ("thione", 0),
                    "Se" => ("selone", 0),
                    "Te" => ("tellone", 0),
                    _ => return None,
                };
                // 炭素のケトンより上位 (P > C)。チオンはケトンの後 (P-64.7.3)
                Some((atoms, w.into(), if r == 1 { rank::KETONE - 2 } else { rank::KETONE + 1 }))
            }
            // `phenyl-lambda5-phosphanedione`, `phenyl-lambda3-iodanediol`
            "P" if cut.len() == 2 && cut.iter().all(|x| x.1 == 2 && m.el(x.0) == "O" && lone(x.0, 0)) => Some((atoms, "dione".into(), rank::KETONE - 1)),
            "I" if cut.iter().all(|x| x.1 == 1 && m.el(x.0) == "O" && lone(x.0, 1)) => Some((atoms, crate::text::mult_suffix(cut.len(), "ol"), rank::OL - 1)),
            // `methylgermanethiol`, `methylsilanone`
            "Si" | "Ge" | "Sn" | "Pb" if cut.iter().all(|x| x.1 == 1 && m.el(x.0) == "S" && lone(x.0, 1)) => Some((atoms, crate::text::mult_suffix(cut.len(), "thiol"), rank::THIOL - 1)),
            "Si" | "Ge" if cut.len() == 1 && cut[0].1 == 2 && m.el(cut[0].0) == "O" && lone(cut[0].0, 0) => Some((atoms, "one".into(), rank::KETONE - 2)),
            "Si" | "Ge" | "Sn" | "Pb" if cut.iter().all(|x| x.1 == 1 && m.el(x.0) == "O" && lone(x.0, 1)) => Some((atoms, crate::text::mult_suffix(cut.len(), "ol"), rank::OL - 1)),
            _ => None,
        }
    }

    /// 同じ元素の鎖の中のイオン: `1,2,3-trimethyltrisulfan-2-ium`, `heptamethyltrisilan-2-ylium`,
    /// `2,2-dichloro-1,1,1-trimethyldiphosphan-1-ium` (P-73.1.1.2, P-73.2.2.1)。
    fn chain_ion(&self, a: usize) -> Option<String> {
        let m = self.m;
        let (el, q) = (m.el(a), m.atoms[a].q);
        let free = match el {
            "P" | "As" | "Sb" => 1,
            "S" | "Se" | "Te" if q == 1 => 0,
            "Si" | "Ge" | "Sn" => 2,
            _ => return None,
        };
        if self.opt.full || q.abs() != 1 || self.hydride_added(a) {
            return None;
        }
        let plain = |b: usize| !m.in_ring(b) && m.lambda(b).is_none() && m.atoms[b].iso.is_none() && m.atoms[b].rs.is_none() && m.atoms[b].rad == 0 && m.adj[b].iter().all(|x| x.1 == 1);
        let ok = |b: usize| m.el(b) == el && plain(b) && (b == a || m.atoms[b].q == 0);
        if !ok(a) || m.adj[a].iter().any(|x| m.el(x.0) == el && !ok(x.0)) {
            return None;
        }
        let all: Vec<usize> = (0..m.atoms.len()).filter(|&b| ok(b)).collect();
        let paths: Vec<Vec<usize>> = self.end_paths(&all, &ok).into_iter().filter(|p| p.contains(&a)).collect();
        let len = paths.iter().map(Vec::len).max().filter(|&n| n > 1)?;
        let root = match el {
            "P" => "phosphan",
            "As" => "arsan",
            "Sb" => "stiban",
            "S" => "sulfan",
            "Se" => "selan",
            "Te" => "tellan",
            "Si" => "silan",
            "Ge" => "german",
            _ => "stannan",
        };
        let (end, step) = if q < 0 { ("ide", -1) } else if m.hydride_lost(a) { ("ylium", -1) } else { ("ium", 1) };
        let mut best = None;
        for p in paths.iter().filter(|p| p.len() == len) {
            let at = p.iter().position(|&x| x == a)? + 1;
            let l: Vec<(usize, usize, At)> = p.iter().enumerate().map(|(i, &x)| (x, if i > 0 { p[i - 1] } else { p[1] }, At::Loc(Loc::num(i + 1)))).collect();
            let Ok(v) = self.tagged(&l) else { continue };
            let (low, n) = (Prefixes::new(v.clone()).low(), v.len());
            // 水素がすべて同じ基に替わっていれば、ロカントは要らない (`heptamethyltrisilan-2-ylium`, `pentamethyldiphosphanium`)
            let same = free > 0 && n as i32 == free * len as i32 + 2 + step;
            let v = if same { self.drop_locants(v, n) } else { v };
            let bare = same && len == 2 && end == "ium" && v.iter().all(|x| matches!(x.0, At::None));
            let ion = if bare { end.to_string() } else { format!("-{at}-{end}") };
            let k = (at, std::cmp::Reverse(n), low, format!("{}{}{root}{ion}", Prefixes::new(v).text(false), di(len)));
            if best.as_ref().is_none_or(|b| k < *b) {
                best = Some(k);
            }
        }
        best.map(|b| b.3)
    }

    fn hetero_parent(&self, a: usize) -> R<String> {
        let m = self.m;
        if let Some((cut, word, _)) = self.hydride_suffix(a) {
            let mut l = Vec::new();
            for &(b, o) in m.adj[a].iter().filter(|x| !cut.contains(&x.0)) {
                l.push((At::None, self.sub(b, a, o, None)?));
            }
            let mut t = Prefixes::new(l).text(false);
            if let Some(c) = m.atoms[a].rs {
                t = format!("({c})-{t}");
            }
            let (h, l) = self.hydride(a)?;
            if !l.is_empty() {
                t.push('-');
            }
            return Ok(format!("{t}{l}{}", crate::text::attach(h, "", &word)));
        }
        if let Some(t) = self.chain_ion(a) {
            return Ok(t);
        }
        let mut t = self.imino_ez(a, usize::MAX) + &self.joined(a, usize::MAX)?;
        if let Some(n) = m.atoms[a].iso {
            t.push_str(&format!("({n}{})", m.el(a)));
        }
        let (h, l) = self.hydride(a)?;
        let root = &h[..h.len() - 1];
        let base = match m.atoms[a].q {
            0 => h.to_string(),
            q if q > 0 && !h.ends_with("ane") => format!("{h}({q}+)"),
            q if q < 0 && !h.ends_with("ane") => format!("{h}({}-)", -q),
            1 if m.hydride_lost(a) && matches!(m.el(a), "Si" | "Ge" | "Sn" | "Pb") => format!("{}ylium", &h[..h.len() - 3]),
            1 if m.hydride_lost(a) => format!("{root}ylium"),
            1 => format!("{root}ium"),
            -1 if self.hydride_added(a) => format!("{root}uide"),
            -1 => format!("{root}ide"),
            _ => return Err(NameError::Unsupported("multiply charged atom".into())),
        };
        if !l.is_empty() && !t.is_empty() && !t.ends_with('-') {
            t.push('-');
        }
        Ok(format!("{t}{l}{base}"))
    }
}

/// 無水物の名前。同じ酸で置換基があれば `bis(chloroacetic) anhydride` (P-65.7.8.1)。
pub(crate) fn anhydride_words(mut v: [(String, bool); 2], word: &str) -> String {
    v.sort_by_key(|x| crate::text::alpha_key(&x.0));
    let [(a, subst), (b, _)] = &v;
    if a != b {
        format!("{a} {b} {word}")
    } else if *subst {
        format!("bis{} {word}", wrap(a))
    } else {
        format!("{a} {word}")
    }
}

#[derive(Debug, Clone, Default)]
struct Hydro {
    /// 指示水素 (`1H-`)
    ind: Vec<usize>,
    /// 付加水素 (`-2(1H)-one`)
    added: Vec<usize>,
    /// hydro 接頭語
    hydro: Vec<usize>,
    /// didehydro 接頭語
    yne: Vec<usize>,
    /// 水素を足せる位置がすべて飽和
    all: bool,
}

/// 二重結合をもてる原子と、その間の環の結合。
struct Pairing {
    atoms: Vec<usize>,
    /// `atoms` の中の番号で書いた隣
    adj: Vec<Vec<usize>>,
}

impl Pairing {
    fn new(m: &Mol, cap: &BTreeSet<usize>, cut: Option<&BTreeSet<(usize, usize)>>) -> Pairing {
        let atoms: Vec<usize> = cap.iter().copied().collect();
        let bond = |a: usize, b: usize| m.ring_bond.contains(&key(a, b)) && !cut.is_some_and(|c| c.contains(&key(a, b)));
        let adj = atoms.iter().map(|&a| m.adj[a].iter().filter(|x| bond(a, x.0)).filter_map(|x| atoms.binary_search(&x.0).ok()).collect()).collect();
        Pairing { atoms, adj }
    }

    /// `out` を除いた原子の、環の結合だけによる完全マッチングがあるか。
    fn perfect(&self, out: &[usize]) -> bool {
        fn go(adj: &[Vec<usize>], left: &mut [bool], count: usize, budget: &mut usize) -> bool {
            if count == 0 {
                return true;
            }
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            // 相手の候補が最も少ない原子から決める
            let (mut u, mut least) = (0, usize::MAX);
            for a in (0..adj.len()).filter(|&a| left[a]) {
                let d = adj[a].iter().filter(|&&b| left[b]).count();
                if d < least {
                    (u, least) = (a, d);
                    if d == 0 {
                        return false;
                    }
                }
            }
            left[u] = false;
            for &v in &adj[u] {
                if left[v] {
                    left[v] = false;
                    if go(adj, left, count - 2, budget) {
                        return true;
                    }
                    left[v] = true;
                }
            }
            left[u] = true;
            false
        }
        let mut left: Vec<bool> = self.atoms.iter().map(|a| !out.contains(a)).collect();
        let count = left.iter().filter(|&&l| l).count();
        count % 2 == 0 && go(&self.adj, &mut left, count, &mut 5000)
    }
}

/// `v` (よい順) から、条件を満たす最小の個数の組を選ぶ。
fn pick(v: &[usize], max: usize, ok: &dyn Fn(&[usize]) -> bool) -> Option<Vec<usize>> {
    fn go(v: &[usize], k: usize, from: usize, cur: &mut Vec<usize>, ok: &dyn Fn(&[usize]) -> bool, budget: &mut usize) -> bool {
        if cur.len() == k {
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            return ok(cur);
        }
        for i in from..v.len() {
            cur.push(v[i]);
            if go(v, k, i + 1, cur, ok, budget) {
                return true;
            }
            cur.pop();
        }
        false
    }
    let mut budget = 3000;
    for k in 0..=max.min(v.len()) {
        let mut cur = Vec::new();
        if go(v, k, 0, &mut cur, ok, &mut budget) {
            return Some(cur);
        }
    }
    None
}

/// 語幹 + ane/ene/yne。
fn ene_text(st: &str, d: &[(Loc, String, usize, usize)], t: &[(Loc, String, usize, usize)], omit: bool) -> String {
    if d.is_empty() && t.is_empty() {
        return format!("{st}ane");
    }
    let l = |v: &[(Loc, String, usize, usize)]| v.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join(",");
    let mut out = st.to_string();
    if d.len() > 1 || d.is_empty() && t.len() > 1 {
        out.push('a');
    }
    for (v, w) in [(d, "ene"), (t, "yne")] {
        if v.is_empty() {
            continue;
        }
        // `hex-1-en-3-yne`, `hex-3-ene-1,5-diyne`, `…en-…-octayne` (P-31.1.4.2.4)
        if out.ends_with("ene") && (v.len() == 1 || di(v.len()).starts_with(['a', 'e', 'i', 'o', 'u'])) {
            out.pop();
        }
        if omit { out.push_str(&format!("{}{w}", di(v.len()))) } else { out.push_str(&format!("-{}-{}{w}", l(v), di(v.len()))) }
    }
    out
}

/// 環集合とスピロ環の名前と、括弧の外に書く不飽和語尾 (P-31.1.7)。母音の前では名前の末尾の e を落とす。
#[allow(clippy::type_complexity)]
fn with_enes(t: String, d: &[(Loc, String, usize, usize)], y: &[(Loc, String, usize, usize)]) -> (String, String) {
    let first = if d.is_empty() { y.len() } else { d.len() };
    if first == 0 {
        return (t, String::new());
    }
    let tail = ene_text("", d, y, false);
    let tail = tail.strip_prefix('a').unwrap_or(&tail).to_string();
    if first > 1 && !di(first).starts_with('o') {
        return (t, tail);
    }
    let short = t.strip_suffix("e)").map(|x| format!("{x})")).or(t.strip_suffix('e').map(str::to_string));
    (short.unwrap_or(t), tail)
}

/// yl の名前が、括弧なしで使えるか。
fn yl(t: String) -> Sub {
    let simple = t.chars().all(|c| c.is_ascii_lowercase()) && {
        // 置換されていない鎖・環だけ (`trifluoromethyl` などは複合)
        if t == "oxiranyl" || t == "thiiranyl" {
            return Sub::simple(&t);
        }
        let s = t.trim_end_matches("ylidyne").trim_end_matches("ylidene").trim_end_matches("yl");
        let s = s.strip_prefix("cyclo").unwrap_or(s);
        let s = s.strip_suffix("en").or(s.strip_suffix("yn")).unwrap_or(s);
        s == "ph" || s == "eth" || (1..100).any(|n| stem(n) == s)
    };
    Sub { text: t, simple, amido: None, unit: false }
}

/// 位置番号を省いた全置換の名前か (`pentafluorobenzoyl`, `dimethyl-1,2-oxazole-4-sulfonyl`)。
fn whole_text(t: &str) -> bool {
    ["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"].iter().any(|p| t.starts_with(p))
}

/// `…oyl` / `…carbonyl` に `…amido` の形を付ける。
fn acyl_text(t: String) -> Sub {
    let amido = [("formyl", "formamido"), ("acetyl", "acetamido"), ("benzoyl", "benzamido"), ("carbonyl", "carboxamido"), ("anoyl", "anamido"), ("enoyl", "enamido"), ("ynoyl", "ynamido")]
        .iter()
        .find_map(|(a, b)| t.strip_suffix(a).map(|h| format!("{h}{b}")));
    let simple = t.chars().all(|c| c.is_ascii_lowercase())
        && (matches!(t.as_str(), "acetyl" | "benzoyl" | "formyl" | "ethanimidoyl" | "methanimidoyl") || t.strip_suffix("anoyl").or_else(|| t.strip_suffix("animidoyl")).is_some_and(|s| (3..100).any(|n| stem(n) == s)));
    Sub { text: t, simple, amido, unit: false }
}
