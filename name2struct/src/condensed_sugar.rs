//! 糖の簡略表記 (`Bn(-3)[Bn(-4)][Bn(-6)]Man2Ac(b1-2)…Man(b)-SEt`, `Glc(a1-4)b-Glc1Me`, `Bz(-2)[Bz(-3)]Ribf(b)-uracil-1-yl`)
//! を構造にする。
//!
//! 左から読み、`X(結合)` と `[X(結合)]` は次の糖に付く。結合は `(-3)` = 3 位の O (または N) の置換基、`(-6d)` = 6 位の OH を置き換えた基、
//! `(b1-4)` = β、1 位から次の糖の 4 位の O へ、`(a1-2b)` = 次の糖のアノマー位へ。最後の糖は `(b)-SEt` のようにアグリコンを書くか、
//! `b-Glc1Me` のように自分の修飾で書く。糖の立体は Fischer 投影の左右で持つ (右 = D-グリセルアルデヒドの OH の側)。
//! 知らない記号が 1 つでもあれば `None`。

use crate::condensed::{matching, read_smiles, result, salt, split_top, Ctx};
use crate::structure::Component;
use crate::ParseResult;

/// 糖の骨格: 名前, 炭素数, アノマー炭素, D 体の OH の向き (デオキシでない中心を番号順に), 既定の絶対配置, デオキシの位置
struct Base {
    name: &'static str,
    n: usize,
    anomer: usize,
    config: &'static str,
    abs: char,
    deoxy: &'static [usize],
}

const fn b(name: &'static str, n: usize, anomer: usize, config: &'static str, abs: char, deoxy: &'static [usize]) -> Base {
    Base { name, n, anomer, config, abs, deoxy }
}

const BASES: &[Base] = &[
    b("Glc", 6, 1, "RLRR", 'D', &[]),
    b("Gal", 6, 1, "RLLR", 'D', &[]),
    b("Man", 6, 1, "LLRR", 'D', &[]),
    b("All", 6, 1, "RRRR", 'D', &[]),
    b("Alt", 6, 1, "LRRR", 'L', &[]),
    b("Gul", 6, 1, "RRLR", 'D', &[]),
    b("Ido", 6, 1, "LRLR", 'L', &[]),
    b("Tal", 6, 1, "LLLR", 'D', &[]),
    b("Fuc", 6, 1, "RLLR", 'L', &[6]),
    b("Rha", 6, 1, "LLRR", 'L', &[6]),
    b("Qui", 6, 1, "RLRR", 'D', &[6]),
    b("Oli", 6, 1, "LRR", 'D', &[2, 6]),
    b("Dig", 6, 1, "RRR", 'D', &[2, 6]),
    b("Rib", 5, 1, "RRR", 'D', &[]),
    b("Ara", 5, 1, "LRR", 'L', &[]),
    b("Xyl", 5, 1, "RLR", 'D', &[]),
    b("Lyx", 5, 1, "LLR", 'D', &[]),
    b("Fru", 6, 2, "LRR", 'D', &[]),
    b("Psi", 6, 2, "RRR", 'D', &[]),
    b("Sor", 6, 2, "RLR", 'L', &[]),
    b("Tag", 6, 2, "LLR", 'D', &[]),
    b("LDManHep", 7, 1, "LLRRL", 'D', &[]),
    b("DDManHep", 7, 1, "LLRRR", 'D', &[]),
    b("Abe", 6, 1, "RLR", 'D', &[3, 6]),
    b("Tyv", 6, 1, "LRR", 'D', &[3, 6]),
    b("Par", 6, 1, "RRR", 'D', &[3, 6]),
    b("Col", 6, 1, "RLR", 'L', &[3, 6]),
    b("Rho", 6, 1, "LR", 'D', &[2, 3, 6]),
    // 3 位に (R)-乳酸のエーテル
    b("Mur", 6, 1, "RLRR", 'D', &[]),
    // 2-ウロソン酸 (1 位はカルボキシ基)
    b("Neu", 9, 2, "RLLRR", 'D', &[3]),
    b("Kdn", 9, 2, "RLLRR", 'D', &[3]),
    b("Kdo", 8, 2, "LLRR", 'D', &[3]),
    // 配置の決まっていない糖
    b("Hex2ulo", 6, 2, "", 'D', &[]),
    b("Hept2ulo", 7, 2, "", 'D', &[]),
    b("Oct2ulo", 8, 2, "", 'D', &[]),
    b("Non2ulo", 9, 2, "", 'D', &[]),
    b("Hex", 6, 1, "", 'D', &[]),
    b("Pen", 5, 1, "", 'D', &[]),
    b("Hept", 7, 1, "", 'D', &[]),
];

/// 配置の接頭語 (`2-deoxy-D-eryPenf`, `6-deoxy-D-glcHept`)
const CONFIGS: &[(&str, &str)] = &[
    ("ery", "RR"), ("thr", "LR"), ("rib", "RRR"), ("ara", "LRR"), ("xyl", "RLR"), ("lyx", "LLR"),
    ("glc", "RLRR"), ("gal", "RLLR"), ("man", "LLRR"), ("all", "RRRR"), ("alt", "LRRR"), ("gul", "RRLR"), ("ido", "LRLR"), ("tal", "LLLR"),
];

/// 核酸塩基 (N で付く)
const NUCLEOBASES: &[(&str, &str)] = &[
    ("uracil-1-yl", "N1C=CC(=O)NC1=O"),
    ("thymin-1-yl", "N1C=C(C)C(=O)NC1=O"),
    ("cytosin-1-yl", "N1C=CC(N)=NC1=O"),
    ("purin-9-yl", "N1C=NC2=CN=CN=C12"),
    ("adenin-9-yl", "N1C=NC2=C(N)N=CN=C12"),
    ("guanin-9-yl", "N1C=NC2=C1N=C(N)NC2=O"),
    ("hypoxanthin-9-yl", "N1C=NC2=C1N=CNC2=O"),
];

/// ある位置の置換基
#[derive(Clone)]
enum Sub {
    /// OH (または OR): 酸素の先
    O(Option<String>),
    /// NH2 とその置換基
    N(Vec<String>),
    /// S の先
    S(Option<String>),
    /// OH を置き換えた基
    Direct(String),
    Deoxy,
}

impl Sub {
    fn text(&self) -> String {
        match self {
            Sub::O(g) => format!("O{}", g.as_deref().unwrap_or("")),
            Sub::S(g) => format!("S{}", g.as_deref().unwrap_or("")),
            Sub::N(g) => format!("N{}", g.iter().map(|g| format!("({g})")).collect::<String>()),
            Sub::Direct(g) => g.clone(),
            Sub::Deoxy => String::new(),
        }
    }

    /// この位置の O / N / S に基を付ける
    fn attach(&mut self, g: String) -> Option<()> {
        match self {
            Sub::O(x @ None) | Sub::S(x @ None) => *x = Some(g),
            Sub::N(v) if v.len() < 2 => v.push(g),
            _ => return None,
        }
        Some(())
    }
}

/// 組み立てる途中の糖
struct Sugar {
    n: usize,
    anomer: usize,
    furanose: bool,
    /// 位置 → 右か (D/L を反映ずみ)
    side: Vec<Option<bool>>,
    /// D 体か (アノマーの α/β の基準)。None = 決まらない
    d: Option<bool>,
    ring_hetero: char,
    subs: Vec<Sub>,
    /// ウロン酸
    acid: bool,
    /// 1 位がカルボキシ基 (2-ウロソン酸)
    acid1: bool,
    /// `aldehydo-`, `keto-`: 開いた形
    open: bool,
    alpha: Option<bool>,
}

struct Link {
    /// アノマーの α/β (糖のとき)
    alpha: Option<bool>,
    from: Option<usize>,
    to: usize,
    direct: bool,
    /// `(a1-2b)`: 相手もアノマー位
    to_alpha: Option<Option<bool>>,
}

fn anomer(c: char) -> Option<Option<bool>> {
    match c {
        'a' => Some(Some(true)),
        'b' => Some(Some(false)),
        '?' => Some(None),
        _ => None,
    }
}

/// `-3`, `-6d`, `b1-4`, `a1-2b`
fn parse_link(s: &str) -> Option<Link> {
    let (left, right) = s.split_once('-')?;
    let (alpha, from) = if left.is_empty() {
        (None, None)
    } else {
        let c = left.chars().next()?;
        (anomer(c)?, Some(left[1..].parse().ok()?))
    };
    let digits = right.bytes().take_while(u8::is_ascii_digit).count();
    let to = right[..digits].parse().ok()?;
    let (direct, to_alpha) = match &right[digits..] {
        "" => (false, None),
        "d" if from.is_none() => (true, None),
        x if from.is_some() && x.len() == 1 => (false, Some(anomer(x.chars().next()?)?)),
        _ => return None,
    };
    Some(Link { alpha, from, to, direct, to_alpha })
}

/// 糖の名前を頭から読み、残りを返す
fn parse_sugar<'a>(cx: &mut Ctx, s: &'a str) -> Option<(Sugar, &'a str)> {
    let mut t = s;
    let mut alpha = None;
    let mut abs: Option<char> = None;
    let mut deoxy: Vec<usize> = Vec::new();
    let mut thio: Vec<usize> = Vec::new();
    let mut open = false;
    loop {
        if let Some(r) = t.strip_prefix("a-").or_else(|| t.strip_prefix("b-")) {
            if alpha.is_some() {
                return None;
            }
            alpha = Some(t.starts_with('a'));
            t = r;
        } else if let Some(r) = t.strip_prefix("D-").or_else(|| t.strip_prefix("L-")) {
            abs = Some(t.chars().next()?);
            t = r;
        } else if let Some(r) = t.strip_prefix("aldehydo-").or_else(|| t.strip_prefix("keto-")) {
            open = true;
            t = r;
        } else if let Some(r) = t.strip_prefix("DL-") {
            abs = Some('X');
            t = r;
        } else if t.starts_with(|c: char| c.is_ascii_digit()) {
            let (locs, r) = t.split_once('-')?;
            let locs: Vec<usize> = locs.split(',').map(|x| x.parse().ok()).collect::<Option<_>>()?;
            if let Some(r) = r.strip_prefix("deoxy-") {
                deoxy.extend(locs);
                t = r;
            } else if let Some(r) = r.strip_prefix("thio-") {
                thio.extend(locs);
                t = r;
            } else {
                return None;
            }
        } else {
            break;
        }
    }
    let mut config: Option<&str> = None;
    if let Some((p, c)) = CONFIGS.iter().find(|c| t.starts_with(c.0)) {
        config = Some(c);
        t = &t[p.len()..];
        if !["Hex", "Pen", "Hept"].iter().any(|x| t.starts_with(x)) {
            return None;
        }
        // 配置を書いた糖は D/L も書く
        abs?;
    }
    let base = BASES.iter().filter(|x| t.starts_with(x.name)).max_by_key(|x| x.name.len())?;
    t = &t[base.name.len()..];
    let mut furanose = false;
    if let Some(r) = t.strip_prefix('f') {
        furanose = true;
        t = r;
    } else if let Some(r) = t.strip_prefix('p') {
        t = r;
    }
    deoxy.extend(base.deoxy);
    let n = base.n;
    let ring_end = base.anomer + if furanose { 3 } else { 4 };
    if ring_end > n || deoxy.iter().chain(&thio).any(|&p| p < 1 || p > n || p == base.anomer) || open && (furanose || alpha.is_some() || !thio.is_empty()) || deoxy.contains(&ring_end) {
        return None;
    }
    let mut subs = vec![Sub::O(None); n + 1];
    let mut ring_hetero = 'O';
    for p in thio {
        if p == ring_end {
            ring_hetero = 'S';
        } else {
            subs[p] = Sub::S(None);
        }
    }
    for &p in &deoxy {
        subs[p] = Sub::Deoxy;
    }
    // 立体の中心: アノマーの次から n-1 まで、デオキシでないもの。
    // (`6-deoxy-Glc` のように完全な配置に重ねたデオキシは、その位置の配置を捨てる)
    let mut side: Vec<Option<bool>> = vec![None; n + 1];
    let abs = abs.unwrap_or(base.abs);
    let cfg = config.unwrap_or(base.config);
    let mut d = None;
    if !cfg.is_empty() && abs != 'X' {
        let all: Vec<usize> = (base.anomer + 1..n).collect();
        let live: Vec<usize> = all.iter().copied().filter(|p| !deoxy.contains(p)).collect();
        let own: Vec<usize> = all.iter().copied().filter(|p| !base.deoxy.contains(p)).collect();
        let at = if config.is_some() { &live } else { &own };
        if at.len() != cfg.len() {
            return None;
        }
        for (&p, c) in at.iter().zip(cfg.chars()) {
            if live.contains(&p) {
                side[p] = Some((c == 'R') == (abs == 'D'));
            }
        }
        d = Some(abs == 'D');
    }
    let mut acid1 = matches!(base.name, "Neu" | "Kdn" | "Kdo");
    if base.name == "Neu" {
        // `NeuAc`, `Neu5Ac`, `NeuGc`
        t = t.strip_prefix('5').unwrap_or(t);
        let g = if let Some(r) = t.strip_prefix("Ac") {
            t = r;
            "C(=O)C"
        } else {
            t = t.strip_prefix("Gc")?;
            "C(=O)CO"
        };
        subs[5] = Sub::N(vec![g.into()]);
    }
    if base.name == "Mur" {
        if !t.starts_with("NAc") {
            return None;
        }
        subs[3] = Sub::O(Some("[C:R](C)C(=O)O".into()));
    }
    // 接尾語 A / N / NAc / NS
    let mut acid = false;
    if let Some(r) = t.strip_prefix('A').filter(|r| !r.starts_with('c')) {
        if n != 6 || base.anomer != 1 || deoxy.contains(&6) {
            return None;
        }
        acid = true;
        t = r;
    }
    if let Some(r) = t.strip_prefix('N').filter(|r| !r.starts_with(|c: char| c == '3' && !r.starts_with("3A") && !r.starts_with("3S") && !r.starts_with("3M"))) {
        if base.anomer != 1 || deoxy.contains(&2) {
            return None;
        }
        t = r;
        let mut v = Vec::new();
        for (k, g) in [("Ac", "C(=O)C"), ("Gc", "C(=O)CO"), ("S", "S(=O)(=O)O")] {
            if let Some(r) = t.strip_prefix(k) {
                v.push(g.to_string());
                t = r;
                break;
            }
        }
        subs[2] = Sub::N(v);
    }
    // 修飾 `2Ac3Ac6S`
    while t.starts_with(|c: char| c.is_ascii_digit()) {
        let p = t.as_bytes()[0] as usize - b'0' as usize;
        t = &t[1..];
        if p < 1 || p > n || matches!(subs[p], Sub::Deoxy) {
            return None;
        }
        const M: &[(&str, &str)] = &[("NAc", "n"), ("NS", "s"), ("N", ""), ("Ac", "C(=O)C"), ("Me", "C"), ("Et", "CC"), ("Ph", "C1=CC=CC=C1"), ("Bn", "CC1=CC=CC=C1"), ("Bz", "C(=O)C1=CC=CC=C1"), ("SH", "!s"), ("S", "S(=O)(=O)O"), ("P", "P(=O)(O)O"), ("Br", "!"), ("Cl", "!"), ("F", "!"), ("I", "!")];
        let (k, g) = M.iter().find(|m| t.starts_with(m.0))?;
        t = &t[k.len()..];
        // (ウロン酸の 6 位と環の相手の位置は OH のときだけ)
        if p == ring_end && !open || acid1 && p == 1 || acid && p == 6 && !matches!(*k, "Me" | "Et" | "Ph" | "Bn") {
            return None;
        }
        match *k {
            "NAc" => subs[p] = Sub::N(vec!["C(=O)C".into()]),
            "NS" => subs[p] = Sub::N(vec!["S(=O)(=O)O".into()]),
            "N" => subs[p] = Sub::N(vec![]),
            "SH" => subs[p] = Sub::S(None),
            x if *g == "!" => subs[p] = Sub::Direct(x.into()),
            _ => {
                let g = cx.fresh(g);
                subs[p].attach(g)?;
            }
        }
    }
    if let Some(r) = t.strip_prefix("-onic") {
        if base.anomer != 2 || !matches!(subs[1], Sub::O(None)) {
            return None;
        }
        acid1 = true;
        t = r;
    }
    if open && (acid1 || !matches!(subs[base.anomer], Sub::O(None)) || !t.is_empty()) {
        return None;
    }
    if !(t.is_empty() || t.starts_with(['(', '-'])) {
        return None;
    }
    Some((Sugar { n, anomer: base.anomer, furanose, side, d, ring_hetero, subs, acid, acid1, open, alpha }, t))
}

impl Sugar {
    fn ring_end(&self) -> usize {
        self.anomer + if self.furanose { 3 } else { 4 }
    }

    /// 置換基・糖を `p` 位に付ける
    fn put(&mut self, g: String, link: &Link) -> Option<()> {
        let p = link.to;
        if p < 1 || p > self.n || p == self.ring_end() && !self.open || p == self.anomer && self.open || p == 1 && self.acid1 {
            return None;
        }
        if link.direct {
            if !matches!(self.subs[p], Sub::O(None) | Sub::Deoxy) || self.acid && p == 6 {
                return None;
            }
            self.subs[p] = Sub::Direct(g);
            return Some(());
        }
        if let Some(a) = link.to_alpha {
            if p != self.anomer || self.alpha.is_some() {
                return None;
            }
            self.alpha = a;
        } else if link.from.is_some() && p == self.anomer {
            return None;
        }
        self.subs[p].attach(g)
    }

    /// アノマー炭素から書いた SMILES。`root` ならアノマー位の置換基も自分で書く
    fn smiles(&self, cx: &mut Ctx, root: bool) -> String {
        cx.next += 1;
        let ring = format!("%{};", cx.next);
        if self.open {
            // 上から順に: 前 (上)、H、O、次 (下)
            let mut s = if self.anomer == 1 { "O=C".to_string() } else { format!("C({})C(=O)", self.subs[1].text()) };
            for k in self.anomer + 1..=self.n {
                let deoxy = matches!(self.subs[k], Sub::Deoxy);
                s += &match self.side[k].filter(|_| !deoxy) {
                    Some(r) => format!("[C{}H]", if r { "@" } else { "@@" }),
                    None => "C".to_string(),
                };
                if k == self.n {
                    s += if self.acid { "(=O)" } else { "" };
                }
                if !deoxy {
                    s += &format!("({})", self.subs[k].text());
                }
            }
            return s;
        }
        // (右の OH か, その並びが基準と同じ偶奇か) → 原子
        let atom = |side: Option<bool>, even: bool, h: &str| match side {
            Some(r) => format!("[C{}{h}]", if r == even { "@" } else { "@@" }),
            None => "C".to_string(),
        };
        let branch = |x: String| if x.is_empty() { x } else { format!("({x})") };
        let (a, r) = (self.anomer, self.ring_end());
        let an = match (self.alpha, self.d) {
            (Some(al), Some(d)) => Some(al == d),
            _ => None,
        };
        // アノマー炭素が立体中心でない (デオキシ) ことはない
        let mut s = atom(an, a == 1, if a == 1 { "H" } else { "" });
        s += &ring;
        if a == 2 {
            s += &branch(if self.acid1 { "C(=O)O".to_string() } else { format!("C{}", self.subs[1].text()) });
        }
        if root {
            s += &branch(self.subs[a].text());
        }
        s.push(self.ring_hetero);
        // 環の終わりの炭素と環外の鎖
        if r == self.n {
            s.push('C');
        } else {
            s += &atom(self.side[r], true, "H");
            let mut tail = String::new();
            for k in r + 1..=self.n {
                if k < self.n {
                    tail += &atom(self.side[k].filter(|_| !matches!(self.subs[k], Sub::Deoxy)), true, "H");
                    tail += &branch(self.subs[k].text());
                } else {
                    tail += if self.acid { "C(=O)" } else { "C" };
                    tail += &self.subs[k].text();
                }
            }
            s += &branch(tail);
        }
        for k in (a + 1..r).rev() {
            let last = k == a + 1;
            s += &atom(self.side[k].filter(|_| !matches!(self.subs[k], Sub::Deoxy)), last, "H");
            if last {
                s += &ring;
                s += &self.subs[k].text();
            } else {
                s += &branch(self.subs[k].text());
            }
        }
        s
    }
}

/// `text` を読み、最後まで行けば SMILES を返す。`inner` は `[...]` の中 (最後が結合で終わる)
enum Item {
    Linked(String, Link),
    Root(String),
}

fn chain(cx: &mut Ctx, text: &str, inner: bool, sugars: &mut usize) -> Option<Item> {
    let mut pending: Vec<(String, Link)> = Vec::new();
    let mut t = text;
    loop {
        if t.starts_with(['[', '(']) {
            let e = matching(t, 0)?;
            match chain(cx, &t[1..e], true, sugars)? {
                Item::Linked(s, l) => pending.push((s, l)),
                Item::Root(_) => return None,
            }
            t = &t[e + 1..];
            continue;
        }
        if t.is_empty() {
            // `[...]` の中は 1 つの置換基で終わる
            return match pending.pop() {
                Some((s, l)) if inner && pending.is_empty() => Some(Item::Linked(s, l)),
                _ => None,
            };
        }
        if let Some((mut sugar, rest)) = parse_sugar(cx, t) {
            *sugars += 1;
            for (g, l) in pending.drain(..) {
                sugar.put(g, &l)?;
            }
            let par = if rest.starts_with('(') { Some(matching(rest, 0)?) } else { None };
            if let Some(e) = par {
                let body = &rest[1..e];
                if let Some(l) = parse_link(body) {
                    // 次の糖へ
                    if l.from != Some(sugar.anomer) || sugar.alpha.is_some() || !matches!(sugar.subs[sugar.anomer], Sub::O(None)) {
                        return None;
                    }
                    sugar.alpha = l.alpha;
                    let s = sugar.smiles(cx, false);
                    pending.push((s, l));
                    t = &rest[e + 1..];
                    continue;
                }
                if body.len() != 1 || sugar.alpha.is_some() {
                    return None;
                }
                sugar.alpha = anomer(body.chars().next()?)?;
            }
            if inner {
                return None;
            }
            let rest = par.map_or(rest, |e| &rest[e + 1..]);
            if let Some(ag) = rest.strip_prefix('-') {
                if !matches!(sugar.subs[sugar.anomer], Sub::O(None)) {
                    return None;
                }
                let g = if let Some((_, s)) = NUCLEOBASES.iter().find(|x| x.0 == ag) {
                    cx.fresh(s)
                } else if ag.starts_with("O-Cer(") {
                    ceramide(&ag[2..])?
                } else if let Some(o) = ag.strip_prefix("O-") {
                    format!("O{}", cx.group(o)?)
                } else {
                    cx.group(ag)?
                };
                let a = sugar.anomer;
                sugar.subs[a] = Sub::Direct(g);
            } else if !rest.is_empty() || par.is_some() {
                return None;
            }
            return Some(Item::Root(sugar.smiles(cx, true)));
        }
        // 置換基 `Bz(4-Me)(-2)`: 最初の結合の括弧まで
        if !pending.is_empty() {
            return None;
        }
        let mut at = 0;
        let (e, l) = loop {
            let o = at + t[at..].find('(')?;
            let e = matching(t, o)?;
            if let Some(l) = parse_link(&t[o + 1..e]).filter(|l| l.from.is_none()) {
                at = o;
                break (e, l);
            }
            at = e + 1;
        };
        let g = cx.group(&t[..at])?;
        pending.push((g, l));
        t = &t[e + 1..];
    }
}

/// 鎖 `24:1(15Z)`, `16:0`, `18:0(2OH[R])` のアシル
fn acyl(spec: &str) -> Option<String> {
    let (spec, oh) = match spec.strip_suffix("(2OH[R])").map(|s| (s, "[C:R](O)")).or_else(|| spec.strip_suffix("(2OH[S])").map(|s| (s, "[C:S](O)"))) {
        Some((s, c)) => (s, Some(c)),
        None => (spec, None),
    };
    let (nm, dbl) = match spec.find('(') {
        Some(k) => (&spec[..k], Some(spec[k + 1..].strip_suffix(')')?)),
        None => (spec, None),
    };
    let (n, m) = nm.split_once(':')?;
    let (n, m): (usize, usize) = (n.parse().ok()?, m.parse().ok()?);
    let mut z: Vec<(usize, char)> = Vec::new();
    for x in dbl.into_iter().flat_map(|d| d.split(',')) {
        let g = x.chars().last().filter(|c| matches!(c, 'E' | 'Z'))?;
        z.push((x[..x.len() - 1].parse().ok()?, g));
    }
    if z.len() != m || !(2..=60).contains(&n) || z.iter().any(|&(p, _)| p < 3 || p >= n) || z.windows(2).any(|w| w[1].0 < w[0].0 + 2) {
        return None;
    }
    let mut s = "C(=O)".to_string();
    for k in 2..=n {
        if let (2, Some(c)) = (k, oh) {
            s += c;
        } else if let Some((_, g)) = z.iter().find(|x| x.0 == k) {
            s += &format!("[C:{g}]=");
        } else {
            s.push('C');
        }
    }
    Some(s)
}

/// セラミド `Cer(d18:1/24:1(15Z))` の 1 位の O から書いた基
fn ceramide(text: &str) -> Option<String> {
    let (base, ac) = text.strip_prefix("Cer(")?.strip_suffix(')')?.split_once('/')?;
    let tail = match base {
        "d18:1" => "[C:R](O)[C:E]=CCCCCCCCCCCCCC",
        "d18:0" => "[C:R](O)CCCCCCCCCCCCCCC",
        "t18:0" => "[C:S](O)[C:R](O)CCCCCCCCCCCCCC",
        _ => return None,
    };
    Some(format!("OC[C:S](N{}){tail}", acyl(ac)?))
}

/// ほかの 2 つの書き方を上の書き方に直す: `NeuAcalpha2-3Galbeta1-4Glcbeta-Cer(d18:1/16:0)`,
/// `beta-D-Galp-(1->4)-[alpha-L-Fucp-(1->3)]-D-GlcpNAc`
fn other_styles(name: &str) -> Option<String> {
    let mut out = String::new();
    if name.contains("->") {
        // 糖の語の前の `alpha-`/`beta-` を結合の括弧へ
        let mut t = name;
        while !t.is_empty() {
            if let Some(r) = t.strip_prefix(['(', '[']).filter(|_| !t.starts_with(|c: char| c == '(') || !t[1..].starts_with(|c: char| c.is_ascii_digit())) {
                out.push('[');
                t = r;
                continue;
            }
            if t.starts_with([')', ']']) {
                out.push(']');
                t = t[1..].strip_prefix('-').unwrap_or(&t[1..]);
                continue;
            }
            let (an, r) = if let Some(r) = t.strip_prefix("alpha-") {
                ("a", r)
            } else if let Some(r) = t.strip_prefix("beta-") {
                ("b", r)
            } else {
                ("", t)
            };
            match r.find("-(") {
                Some(k) if !r[..k].contains(['[', ']', '(', ')']) => {
                    let e = k + r[k..].find(')')?;
                    let (x, y) = r[k + 2..e].split_once("->")?;
                    out += &format!("{}({}{x}-{y})", &r[..k], if an.is_empty() { "?" } else { an });
                    t = r[e + 1..].strip_prefix('-').unwrap_or(&r[e + 1..]);
                }
                _ => {
                    if r.is_empty() || r.contains(['(', ')', '[', ']']) {
                        return None;
                    }
                    if !an.is_empty() {
                        out += &format!("{an}-");
                    }
                    out += r;
                    t = "";
                }
            }
        }
        return Some(out);
    }
    let (body, cer) = match name.find("-Cer(") {
        Some(k) => (&name[..k], Some(&name[k + 1..])),
        None => (name, None),
    };
    let mut t = body;
    let mut linked = false;
    loop {
        let (a, b) = (t.find("alpha"), t.find("beta"));
        let (k, len, c) = match (a, b) {
            (Some(a), b) if b.is_none_or(|b| a < b) => (a, 5, 'a'),
            (_, Some(b)) => (b, 4, 'b'),
            _ => break,
        };
        let r = &t[k + len..];
        if r.is_empty() {
            // 最後の糖のアノマー
            out += &t[..k];
            out += &format!("({c})");
            t = "";
            break;
        }
        let link: Vec<char> = r.chars().take(3).collect();
        if link.len() < 3 || !link[0].is_ascii_digit() || link[1] != '-' || !link[2].is_ascii_digit() {
            return None;
        }
        out += &format!("{}({c}{}-{})", &t[..k], link[0], link[2]);
        t = &r[3..];
        linked = true;
    }
    out += t;
    match cer {
        Some(c) => out += &format!("-O-{c}"),
        // (`…GlcNAcbeta` は遊離の糖)
        None if out.ends_with("(a)") || out.ends_with("(b)") => out += "-OH",
        None => {}
    }
    (linked || cer.is_some()).then(|| out.replace("KDN", "Kdn"))
}

/// 名前全体が糖の簡略表記なら読む。
pub(crate) fn parse_condensed_sugar(name: &str) -> Option<ParseResult> {
    if name.is_ascii() && !name.contains([' ', ';', '{']) && (name.contains("alpha") || name.contains("beta")) && name.contains('-') && name.len() < 4000 && BASES.iter().any(|b| name.contains(b.name)) {
        let r = read_condensed(&other_styles(name)?)?;
        return Some(result(name, r));
    }
    Some(result(name, read_condensed(name)?))
}

fn read_condensed(name: &str) -> Option<Vec<Component>> {
    if !name.is_ascii() || name.contains([' ', ';', '{', '>']) || name.contains('/') && !name.contains("-O-Cer(") || !name.contains('-') || name.len() > 4000 || !BASES.iter().any(|b| name.contains(b.name)) {
        return None;
    }
    let mut cx = Ctx::default();
    let mut smi = Vec::new();
    let mut salts = Vec::new();
    let mut sugars = 0;
    for part in split_top(name, '.') {
        if let Some(s) = salt(part) {
            salts.push(s);
            continue;
        }
        match chain(&mut cx, part, false, &mut sugars)? {
            Item::Root(s) => smi.push(s),
            Item::Linked(..) => return None,
        }
    }
    if sugars == 0 {
        return None;
    }
    let mut components = read_smiles(&smi.join("."))?;
    for (m, s) in salts {
        let mut c = read_smiles(s)?;
        c[0].count = m;
        components.append(&mut c);
    }
    Some(components)
}
