//! 骨格を変えたステロイド・テルペンの母体: `19-norpregn-4-ene`, `9,19-cyclolanostane`, `D-homoandrostane`,
//! `9,10-secocholesta-5,7,10(19)-triene`, `17a-aza-D-homoandrostane`。
//!
//! 元の母体の表 (`rings.rs`) の SMILES を原子の図にして変え、新しい [`RingDef`] を登録する。語幹は `zq…zq` + 元の語幹
//! (元の語幹を名前に残すので、`contains("pregn")` を見る規則はそのまま働く)。

use super::RingDef;
use std::sync::{LazyLock, RwLock};

/// 1 つの変更。位置は英字付きのロカント (`17a`) もある。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Edit {
    Nor(String),
    Homo(String),
    Seco(String, String),
    Cyclo(String, String),
    Hetero(String, &'static str),
}

const H: usize = usize::MAX;

struct Atom {
    el: &'static str,
    label: String,
    /// 隣の原子 (H は [`H`])。立体のある原子では並びが意味を持つ
    nbrs: Vec<usize>,
    /// Some(true) = `@@`
    cw: Option<bool>,
    dead: bool,
}

fn read(smiles: &str, labels: &str) -> Option<Vec<Atom>> {
    let b = smiles.as_bytes();
    let mut labs = labels.split(' ');
    let mut v: Vec<Atom> = Vec::new();
    let (mut prev, mut stack) = (None, Vec::new());
    // 環の番号 → (原子, 隣の並びの中の場所)
    let mut rings: Vec<Option<(usize, usize)>> = vec![None; 10];
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' => stack.push(prev),
            b')' => prev = stack.pop()?,
            c @ b'0'..=b'9' => {
                let (me, k) = (prev?, usize::from(c - b'0'));
                match rings[k].take() {
                    Some((o, at)) => {
                        v[o].nbrs[at] = me;
                        v[me].nbrs.push(o);
                    }
                    None => {
                        rings[k] = Some((me, v[me].nbrs.len()));
                        v[me].nbrs.push(H - 1);
                    }
                }
            }
            b'C' | b'O' | b'[' => {
                let (mut el, mut cw, mut h) = (if b[i] == b'O' { "O" } else { "C" }, None, false);
                if b[i] == b'[' {
                    let e = i + smiles[i..].find(']')?;
                    let t = &smiles[i + 1..e];
                    el = "C";
                    (cw, h) = match t {
                        "C@" => (Some(false), false),
                        "C@@" => (Some(true), false),
                        "C@H" => (Some(false), true),
                        "C@@H" => (Some(true), true),
                        _ => return None,
                    };
                    i = e;
                }
                let me = v.len();
                let mut nbrs = Vec::new();
                if let Some(p) = prev {
                    nbrs.push(p);
                    v[p].nbrs.push(me);
                }
                if h {
                    nbrs.push(H);
                }
                v.push(Atom { el, label: labs.next()?.to_string(), nbrs, cw, dead: false });
                prev = Some(me);
            }
            _ => return None,
        }
        i += 1;
    }
    Some(v)
}

/// `old` の手を `new` に替える。
fn swap(a: &mut Atom, old: usize, new: usize) {
    if let Some(x) = a.nbrs.iter_mut().find(|x| **x == old) {
        *x = new;
    }
    if a.nbrs.iter().filter(|x| **x == H).count() > 1 {
        a.cw = None;
    }
}

/// H の代わりに `new` を結ぶ (H が書かれていない CH2, CH3 では足すだけ)。
fn join(a: &mut Atom, new: usize) -> Option<()> {
    if a.cw.is_some() {
        if !a.nbrs.contains(&H) {
            return None;
        }
        swap(a, H, new);
    } else {
        a.nbrs.push(new);
    }
    (a.nbrs.iter().filter(|x| **x != H).count() <= 4).then_some(())
}

fn apply(v: &mut Vec<Atom>, e: &Edit) -> Option<()> {
    let find = |v: &[Atom], l: &str| v.iter().position(|a| !a.dead && a.label == l);
    match e {
        Edit::Nor(l) => {
            let k = match l.as_str() {
                "A" => find(v, "4")?,
                "B" => find(v, "7")?,
                "C" => find(v, "12")?,
                l => find(v, l)?,
            };
            let n: Vec<usize> = v[k].nbrs.iter().copied().filter(|x| *x != H).collect();
            match n[..] {
                [p] => swap(&mut v[p], k, H),
                [p, q] => {
                    swap(&mut v[p], k, q);
                    swap(&mut v[q], k, p);
                }
                _ => return None,
            }
            v[k].dead = true;
        }
        Edit::Homo(l) => {
            let (a, b, new) = match l.as_str() {
                "A" => ("4", Some("5"), "4a"),
                "B" => ("7", Some("8"), "7a"),
                "C" => ("12", Some("13"), "12a"),
                "D" => ("17", Some("13"), "17a"),
                "24" => ("24", Some("25"), "24a"),
                "26" => ("26", None, "26a"),
                "27" => ("27", None, "27a"),
                "21" => ("21", None, "21a"),
                "1a" => ("1", Some("2"), "1a"),
                "1b" => ("1a", Some("2"), "1b"),
                "20a" => ("20", None, "20a"),
                "20b" => ("20a", None, "20b"),
                _ => return None,
            };
            // 側鎖のある D-ホモプレグナンなどでは、側鎖の付く炭素が 17a
            if l == "D" && find(v, "20").zip(find(v, "17")).is_some_and(|(x, y)| v[y].nbrs.contains(&x)) {
                let (old, prev, m) = (find(v, "17")?, find(v, "16")?, v.len());
                v[old].label = "17a".into();
                swap(&mut v[old], prev, m);
                swap(&mut v[prev], old, m);
                v.push(Atom { el: "C", label: "17".into(), nbrs: vec![prev, old], cw: None, dead: false });
                return Some(());
            }
            let (x, m) = (find(v, a)?, v.len());
            let y = b.and_then(|b| find(v, b));
            let mut nbrs = vec![x];
            match y {
                Some(y) if v[x].nbrs.contains(&y) => {
                    swap(&mut v[x], y, m);
                    swap(&mut v[y], x, m);
                    nbrs.push(y);
                }
                Some(_) => return None,
                None => join(&mut v[x], m)?,
            }
            v.push(Atom { el: "C", label: new.into(), nbrs, cw: None, dead: false });
        }
        Edit::Seco(a, b) => {
            let (x, y) = (find(v, a)?, find(v, b)?);
            if !v[x].nbrs.contains(&y) {
                return None;
            }
            swap(&mut v[x], y, H);
            swap(&mut v[y], x, H);
        }
        Edit::Cyclo(a, b) => {
            let (x, y) = (find(v, a)?, find(v, b)?);
            if v[x].nbrs.contains(&y) {
                return None;
            }
            join(&mut v[x], y)?;
            join(&mut v[y], x)?;
            // 9α-H の代わりの結合は β 側 (9β,19-シクロ)。ほかの組の新しい中心の立体は名前で決める
            for (i, l) in [(x, a), (y, b)] {
                let nine = (a == "9" && b == "19" || a == "19" && b == "9") && l == "9";
                v[i].cw = if nine { v[i].cw.map(|c| !c) } else if v[i].cw.is_some() { None } else { v[i].cw };
            }
        }
        Edit::Hetero(l, el) => {
            let k = find(v, l)?;
            v[k].el = el;
            v[k].cw = None;
        }
    }
    Some(())
}

fn write(v: &[Atom]) -> Option<(String, String)> {
    let root = v.iter().position(|a| !a.dead)?;
    // 深さ優先で木と環を決める
    let n = v.len();
    let mut order = vec![usize::MAX; n];
    let mut kids: Vec<Vec<usize>> = vec![vec![]; n];
    let mut rings: Vec<Vec<usize>> = vec![vec![]; n];
    let mut count = 0;
    fn walk(v: &[Atom], i: usize, p: usize, order: &mut [usize], kids: &mut [Vec<usize>], rings: &mut [Vec<usize>], count: &mut usize) {
        order[i] = *count;
        *count += 1;
        for &x in &v[i].nbrs {
            if x == H || x == p {
                continue;
            }
            if order[x] == usize::MAX {
                kids[i].push(x);
                walk(v, x, i, order, kids, rings, count);
            } else if order[x] < order[i] {
                rings[i].push(x);
                rings[x].push(i);
            }
        }
    }
    walk(v, root, H, &mut order, &mut kids, &mut rings, &mut count);
    if count != v.iter().filter(|a| !a.dead).count() {
        return None;
    }
    let (mut s, mut labels) = (String::new(), Vec::new());
    let mut open: Vec<Option<(usize, usize)>> = vec![None; 30];
    #[allow(clippy::too_many_arguments)]
    fn put(v: &[Atom], i: usize, p: usize, kids: &[Vec<usize>], rings: &[Vec<usize>], open: &mut [Option<(usize, usize)>], s: &mut String, labels: &mut Vec<String>) -> Option<()> {
        let a = &v[i];
        let mut seen: Vec<usize> = Vec::new();
        if p != H {
            seen.push(p);
        }
        if a.nbrs.contains(&H) {
            seen.push(H);
        }
        let mut digits = String::new();
        for &x in &rings[i] {
            seen.push(x);
            let key = (i.min(x), i.max(x));
            let k = match open.iter().position(|o| *o == Some(key)) {
                Some(k) => {
                    open[k] = None;
                    k
                }
                None => {
                    let k = open.iter().skip(1).position(Option::is_none)? + 1;
                    open[k] = Some(key);
                    k
                }
            };
            digits.push_str(&if k > 9 { format!("%{k}") } else { k.to_string() });
        }
        seen.extend(&kids[i]);
        match a.cw {
            Some(cw) if seen.len() == 4 && a.nbrs.len() == 4 => {
                let at: Vec<usize> = seen.iter().map(|x| a.nbrs.iter().position(|y| y == x)).collect::<Option<_>>()?;
                let odd = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| at[i] > at[j]).count() % 2 == 1;
                s.push_str(&format!("[C{}{}]", if cw ^ odd { "@@" } else { "@" }, if a.nbrs.contains(&H) { "H" } else { "" }));
            }
            _ => s.push_str(a.el),
        }
        s.push_str(&digits);
        labels.push(a.label.clone());
        for (k, &x) in kids[i].iter().enumerate() {
            let last = k + 1 == kids[i].len();
            if !last {
                s.push('(');
            }
            put(v, x, i, kids, rings, open, s, labels)?;
            if !last {
                s.push(')');
            }
        }
        Some(())
    }
    put(v, root, H, &kids, &rings, &mut open, &mut s, &mut labels)?;
    Some((s, labels.join(" ")))
}

static MADE: LazyLock<RwLock<Vec<&'static RingDef>>> = LazyLock::new(|| RwLock::new(Vec::new()));

/// 登録した母体の全部 (語幹は `z` で始まる)。
pub fn made() -> Vec<&'static RingDef> {
    MADE.read().map(|v| v.clone()).unwrap_or_default()
}

fn leak(s: String) -> &'static str {
    Box::leak(s.into_boxed_str())
}

/// 変えた母体を登録し、語幹の前に付ける `zq…zq` を返す。
pub fn register(base: &'static RingDef, edits: &[Edit]) -> Option<String> {
    let mut v = read(base.smiles, base.labels)?;
    for e in edits {
        apply(&mut v, e)?;
    }
    let (smiles, labels) = write(&v)?;
    let mut made = MADE.write().ok()?;
    if let Some(d) = made.iter().find(|d| d.smiles == smiles && d.name.ends_with(base.name)) {
        return Some(d.name[..d.name.len() - base.name.len()].to_string());
    }
    // 長く動くプロセスで増え続けないように
    if made.len() >= 2000 {
        return None;
    }
    let code: String = made.len().to_string().bytes().map(|c| (c - b'0' + b'a') as char).collect();
    let code = format!("zq{code}zq");
    made.push(Box::leak(Box::new(RingDef {
        name: leak(format!("{code}{}", base.name)),
        stem: leak(format!("{code}{}", base.stem)),
        unsat_stem: base.unsat_stem.map(|u| leak(format!("{code}{u}"))),
        smiles: leak(smiles),
        labels: leak(labels),
        ..*base
    })));
    Some(code)
}

/// 骨格と不飽和を決めた母体を登録し、語幹 (`zq…zqcarot`) を返す。ロカントの `9^E` は二重結合の立体 (`Frag::from_template`)。
pub fn make(stem: &str, smiles: String, labels: String) -> Option<String> {
    let base = super::RINGS.iter().find(|d| d.name == "prostane")?;
    let mut made = MADE.write().ok()?;
    if let Some(d) = made.iter().find(|d| d.smiles == smiles && d.labels == labels) {
        return d.unsat_stem.map(str::to_string);
    }
    if made.len() >= 2000 {
        return None;
    }
    let code: String = made.len().to_string().bytes().map(|c| (c - b'0' + b'a') as char).collect();
    let code = format!("zq{code}zq{stem}");
    made.push(Box::leak(Box::new(RingDef { name: leak(format!("{code}ane")), stem: leak(format!("{code}an")), unsat_stem: Some(leak(code.clone())), smiles: leak(smiles), labels: leak(labels), ..*base })));
    Some(code)
}
