//! カロテノイドとレチノイド (IUPAC 1974 のカロテノイド命名法): `(3R,3'R)-beta,beta-carotene-3,3'-diol`,
//! `12'-apo-beta-caroten-12'-al`, `9-cis-retinoic acid` (= 15-アポ-β-カロテン-15-酸)。
//!
//! 両端の環の型・apo・hydro・didehydro・retro から炭素ごとの π 結合の数を求め、二重結合を置き直した母体を登録する。
//! 二重結合の立体は全 E が既定で、`9-cis`, `(9'Z)` は母体に書き込む。

use super::{assemble, replace_hits, Normalized, Piece};
use crate::lexicon::steroid_mod::make;

/// 位置: (番号, ' の付く側か)
type Pos = (u8, bool);

struct Skeleton {
    atoms: Vec<Pos>,
    bonds: Vec<(usize, usize)>,
    pi: Vec<u8>,
}

fn end_type(s: &str) -> Option<char> {
    Some(match s {
        "beta" | "b" => 'b',
        "epsilon" | "e" => 'e',
        "gamma" | "g" => 'g',
        "psi" | "y" => 'p',
        "kappa" | "k" => 'k',
        "phi" => 'f',
        _ => return None,
    })
}

impl Skeleton {
    fn new(ends: [char; 2]) -> Skeleton {
        let mut s = Skeleton { atoms: Vec::new(), bonds: Vec::new(), pi: Vec::new() };
        for (e, p) in ends.into_iter().zip([false, true]) {
            let base = s.atoms.len();
            for k in 1..=20u8 {
                s.atoms.push((k, p));
                let flat = (7..=15).contains(&k);
                let end = match e {
                    'b' => matches!(k, 5 | 6),
                    'e' => matches!(k, 4 | 5),
                    'g' => matches!(k, 5 | 18),
                    'p' => matches!(k, 1 | 2 | 5 | 6),
                    'f' => k <= 6,
                    _ => false,
                };
                s.pi.push(u8::from(flat || end));
            }
            let mut b = |x: usize, y: usize| s.bonds.push((base + x - 1, base + y - 1));
            for k in 1..15 {
                b(k, k + 1);
            }
            match e {
                'p' => {}
                'k' => b(5, 1),
                _ => b(6, 1),
            }
            b(1, 16);
            b(if e == 'f' { 2 } else { 1 }, 17);
            b(5, 18);
            b(9, 19);
            b(13, 20);
        }
        s.bonds.push((14, 34));
        s
    }

    fn at(&self, p: Pos) -> Option<usize> {
        self.atoms.iter().position(|a| *a == p)
    }

    fn nbrs(&self, i: usize) -> Vec<usize> {
        self.bonds.iter().filter_map(|&(a, b)| if a == i { Some(b) } else if b == i { Some(a) } else { None }).collect()
    }

    fn keep(&mut self, f: impl Fn(Pos) -> bool) {
        let map: Vec<Option<usize>> = self.atoms.iter().scan(0, |n, a| Some(f(*a).then(|| (*n, *n += 1).0))).collect();
        self.bonds = self.bonds.iter().filter_map(|&(a, b)| Some((map[a]?, map[b]?))).collect();
        self.pi = self.pi.iter().zip(&map).filter(|x| x.1.is_some()).map(|x| *x.0).collect();
        self.atoms.retain(|a| f(*a));
    }

    /// apo: その位置より端の側を除く。相手をなくした二重結合の炭素は飽和になる
    fn apo(&mut self, p: Pos) -> Option<()> {
        self.at(p)?;
        let order = self.orders()?;
        let gone = |q: Pos| {
            q.1 == p.1
                && match q.0 {
                    16 | 17 => p.0 > 1,
                    18 => p.0 > 5,
                    19 => p.0 > 9,
                    20 => p.0 > 13,
                    k => k < p.0,
                }
        };
        for (k, &(a, b)) in self.bonds.iter().enumerate() {
            for (x, y) in [(a, b), (b, a)] {
                if gone(self.atoms[y]) && !gone(self.atoms[x]) {
                    self.pi[x] = self.pi[x].checked_sub(order[k] - 1)?;
                }
            }
        }
        self.keep(|q| !gone(q));
        // 環の途中では切れない
        Some(())
    }

    /// レチナン: C15 まで
    fn half(&mut self) -> Option<()> {
        let order = self.orders()?;
        let k = self.bonds.iter().position(|b| *b == (14, 34))?;
        self.pi[14] = self.pi[14].checked_sub(order[k] - 1)?;
        self.keep(|q| !q.1);
        Some(())
    }

    /// ' のない側の C`k` までを残す
    fn upto(&mut self, k: u8) -> Option<()> {
        self.half()?;
        if k < 15 {
            let order = self.orders()?;
            let (x, y) = (self.at((k, false))?, self.at((k + 1, false))?);
            let j = self.bonds.iter().position(|b| *b == (x, y))?;
            self.pi[x] = self.pi[x].checked_sub(order[j] - 1)?;
            self.keep(|q| !(k + 1..=15).contains(&q.0) && (q.0 != 20 || k >= 13));
        }
        Some(())
    }

    /// 炭素ごとの π 結合の数に合う結合次数
    fn orders(&self) -> Option<Vec<u8>> {
        fn go(s: &Skeleton, left: &mut Vec<u8>, ord: &mut Vec<u8>) -> bool {
            // 相手の候補が最も少ない原子から
            let mut best: Option<(usize, Vec<usize>)> = None;
            for i in 0..left.len() {
                if left[i] == 0 {
                    continue;
                }
                let c: Vec<usize> = (0..s.bonds.len())
                    .filter(|&k| {
                        let (a, b) = s.bonds[k];
                        ord[k] < 3 && (a == i && left[b] > 0 || b == i && left[a] > 0)
                    })
                    .collect();
                if best.as_ref().is_none_or(|b| c.len() < b.1.len()) {
                    best = Some((i, c));
                }
            }
            let Some((_, c)) = best else { return true };
            for k in c {
                let (a, b) = s.bonds[k];
                left[a] -= 1;
                left[b] -= 1;
                ord[k] += 1;
                if go(s, left, ord) {
                    return true;
                }
                left[a] += 1;
                left[b] += 1;
                ord[k] -= 1;
            }
            false
        }
        let (mut left, mut ord) = (self.pi.clone(), vec![1; self.bonds.len()]);
        go(self, &mut left, &mut ord).then_some(ord)
    }

    /// 立体を持ちうる鎖の二重結合 (原子, 原子)。`ends` は接尾語の付く鎖の端 (`-12'-al`: メチルと区別が付く)
    fn stereo_bonds(&self, ord: &[u8], ends: &[Pos]) -> Vec<(usize, usize)> {
        let ring = |k: usize| {
            // 結合を除いても両端がつながっていれば環の結合
            let (a, b) = self.bonds[k];
            let (mut seen, mut st) = (vec![false; self.atoms.len()], vec![a]);
            seen[a] = true;
            while let Some(x) = st.pop() {
                for (j, &(p, q)) in self.bonds.iter().enumerate() {
                    if j != k && (p == x || q == x) {
                        let y = p + q - x;
                        if !seen[y] {
                            seen[y] = true;
                            st.push(y);
                        }
                    }
                }
            }
            seen[b]
        };
        let doubles = |i: usize| self.bonds.iter().zip(ord).filter(|(b, o)| **o == 2 && (b.0 == i || b.1 == i)).count();
        (0..self.bonds.len())
            .filter(|&k| ord[k] == 2 && !ring(k))
            .map(|k| self.bonds[k])
            .filter(|&(a, b)| {
                [(a, b), (b, a)].iter().all(|&(x, y)| {
                    let o: Vec<usize> = self.nbrs(x).into_iter().filter(|z| *z != y).collect();
                    let in_ring = (0..self.bonds.len()).any(|k| (self.bonds[k].0 == x || self.bonds[k].1 == x) && ring(k));
                    doubles(x) == 1 && !o.is_empty() && !in_ring && !(o.len() == 2 && o.iter().all(|z| self.nbrs(*z).len() == 1 && !ends.contains(&self.atoms[*z])))
                })
            })
            .collect()
    }

    /// (SMILES, ロカント)。`marks` は (原子, 'E'|'Z')
    fn write(&self, ord: &[u8], marks: &[(usize, char)]) -> (String, String) {
        struct W<'a> {
            s: &'a Skeleton,
            ord: &'a [u8],
            seen: Vec<bool>,
            closed: Vec<(usize, usize)>,
            smiles: String,
            order: Vec<usize>,
        }
        fn sym(o: u8) -> &'static str {
            ["", "", "=", "#"][usize::from(o)]
        }
        // 先に環を閉じる結合を決める
        fn scan(w: &mut W, i: usize, via: usize) {
            w.seen[i] = true;
            for k in 0..w.s.bonds.len() {
                let (a, b) = w.s.bonds[k];
                if k == via || a != i && b != i || w.closed.iter().any(|c| c.0 == k) {
                    continue;
                }
                let y = a + b - i;
                if w.seen[y] {
                    let n = w.closed.len() + 1;
                    w.closed.push((k, n));
                } else {
                    scan(w, y, k);
                }
            }
        }
        fn put(w: &mut W, i: usize, via: usize) {
            w.seen[i] = true;
            w.order.push(i);
            w.smiles.push('C');
            for c in 0..w.closed.len() {
                let (k, n) = w.closed[c];
                let (a, b) = w.s.bonds[k];
                if a == i || b == i {
                    if !w.seen[a + b - i] {
                        w.smiles.push_str(sym(w.ord[k]));
                    }
                    w.smiles.push_str(&n.to_string());
                }
            }
            let kids: Vec<(usize, usize)> = (0..w.s.bonds.len())
                .filter(|&k| k != via && !w.closed.iter().any(|c| c.0 == k))
                .filter_map(|k| {
                    let (a, b) = w.s.bonds[k];
                    if a == i { Some((k, b)) } else if b == i { Some((k, a)) } else { None }
                })
                .collect();
            for (j, &(k, y)) in kids.iter().enumerate() {
                let last = j + 1 == kids.len();
                if !last {
                    w.smiles.push('(');
                }
                w.smiles.push_str(sym(w.ord[k]));
                put(w, y, k);
                if !last {
                    w.smiles.push(')');
                }
            }
        }
        let n = self.atoms.len();
        let mut w = W { s: self, ord, seen: vec![false; n], closed: Vec::new(), smiles: String::new(), order: Vec::new() };
        scan(&mut w, 0, usize::MAX);
        w.seen = vec![false; n];
        put(&mut w, 0, usize::MAX);
        let labels: Vec<String> = w
            .order
            .iter()
            .map(|&i| {
                let (k, p) = self.atoms[i];
                let m = marks.iter().find(|m| m.0 == i).map_or(String::new(), |m| format!("^{}", m.1));
                format!("{k}{}{m}", if p { "'" } else { "" })
            })
            .collect();
        (w.smiles, labels.join(" "))
    }
}

fn pos(s: &str) -> Option<Pos> {
    let (t, p) = s.strip_suffix('\'').map_or((s, false), |t| (t, true));
    t.parse().ok().filter(|k| (1..=20).contains(k)).map(|k| (k, p))
}

fn is_loc(c: char) -> bool {
    c.is_ascii_digit() || matches!(c, '\'' | ',' | ':')
}

/// 語の終わり `e` の前にある位置番号の並びの始まり
fn locs_before(s: &str, e: usize) -> Option<(usize, Vec<Pos>)> {
    let t = s[..e].strip_suffix('-')?;
    let o = t.rfind(|c: char| !is_loc(c)).map_or(0, |i| i + 1);
    Some((o, t[o..].split([',', ':']).map(pos).collect::<Option<Vec<_>>>()?))
}

/// 語幹の続き: (読む長さ, 置き換え)
fn tail(r: &str, retin: bool, apo: Option<Pos>) -> Option<(usize, String)> {
    if retin {
        for (w, x) in [
            ("retinaldehyde", "an-15-al"), ("retinylidene", "an-15-ylidene"), ("retinonitrile", "an-15-nitrile"), ("retinoic acid", "an-15-oic acid"), ("retinoicacid", "an-15-oic acid"),
            ("retinoate", "an-15-oate"), ("retinamide", "an-15-amide"), ("retinamido", "an-15-amido"), ("retinoyl", "an-15-oyl"), ("retinyl", "an-15-yl"), ("retinol", "an-15-ol"), ("retinal", "an-15-al"),
        ] {
            if r.starts_with(w) {
                return Some((w.len(), x.into()));
            }
        }
        return None;
    }
    let w = if r.starts_with("lycopen") { "lycopen" } else { "caroten" }.len();
    let s = &r[w..];
    if let Some(p) = apo {
        for (x, y) in [("al", "al"), ("ol", "ol"), ("one", "one"), ("oic acid", "oic acid"), ("oate", "oate"), ("oyl", "oyl")] {
            if s.starts_with(x) && !s[x.len()..].starts_with(|c: char| c.is_ascii_lowercase()) {
                return Some((w + x.len(), format!("an-{}{}-{y}", p.0, if p.1 { "'" } else { "" })));
            }
        }
    }
    (s.starts_with('e') || s.starts_with('-')).then(|| (w, "an".into()))
}

/// CAS の見出し: `beta,beta-Caroten-4-one, 3,3'-dihydroxy-, (3S,3'S)-` → 接頭語と立体を前へ
/// (hydro は母体と一緒に読むので、一般の規則より先に直す)
fn heading_first(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(at) = ["retin", "caroten", "lycopen"].iter().filter_map(|w| lo.find(w)).min() else { return n };
    let (mut depth, mut cuts) = (0i32, Vec::new());
    for (i, c) in t.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 && t[i..].starts_with(", ") => cuts.push(i),
            _ => {}
        }
    }
    if cuts.first().is_none_or(|c| *c < at) {
        return n;
    }
    let (mut front, mut back, mut stereo) = (Vec::new(), Vec::new(), Vec::new());
    for (k, &i) in cuts.iter().enumerate() {
        let e = cuts.get(k + 1).copied().unwrap_or(t.len());
        let s = &t[i + 2..e];
        if !s.ends_with('-') {
            back.push(Piece::Src(i..e));
        } else if s.starts_with('(') && s.ends_with(")-") || s.ends_with("-cis-") || s.ends_with("trans-") {
            stereo.push(Piece::Src(i + 2..e));
        } else {
            front.push(Piece::Src(i + 2..e));
        }
    }
    if front.is_empty() && stereo.is_empty() {
        return n;
    }
    let mut v = stereo;
    v.extend(front);
    v.push(Piece::Src(0..cuts[0]));
    v.extend(back);
    assemble(&n, &v)
}

/// 語の書き方: `9,13-di-cis-`, `4-oxo retinoic acid`, `retinaloxime`, 末尾の `(all-trans)`, `beta-carotene 5,6-epoxide`,
/// `beta-zeacarotene`
pub(super) fn carotenoid_words(n: Normalized) -> Normalized {
    let n = heading_first(n);
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(at) = ["retin", "caroten", "lycopen"].iter().filter_map(|w| lo.find(w)).min() else { return n };
    if lo.contains("tretin") || lo.contains("phloretin") {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // `9,13-di-cis-` → `(9-cis,13-cis)-`
    for w in ["di-cis", "dicis", "tri-cis", "tricis"] {
        if let Some(i) = lo.find(w) {
            if let Some((o, v)) = locs_before(&lo, i).filter(|(_, v)| v.len() == if w.starts_with('d') { 2 } else { 3 }) {
                let l: Vec<String> = v.iter().map(|p| format!("{}{}-cis", p.0, if p.1 { "'" } else { "" })).collect();
                hits.push((o, i + w.len(), format!("({})", l.join(","))));
                break;
            }
        }
    }
    // 末尾の `(all-trans)`, `, all trans-`
    for w in [" (all-trans)", " (all-e)", ", all-trans-", ", all trans-", ", (all-e)-", ", trans-", " all-trans"] {
        if lo.ends_with(w) && at < lo.len() - w.len() {
            hits.push((lo.len() - w.len(), lo.len(), String::new()));
            break;
        }
    }
    if let Some(i) = lo.find("all trans").filter(|&i| i < at) {
        hits.push((i + 3, i + 4, "-".into()));
    }
    // `4-hydroxy retinoic acid`, `4-oxo 13-cis-retinoic acid`
    if at > 1 && lo.as_bytes()[at - 1] == b' ' {
        let w = &lo[lo[..at - 1].rfind(' ').map_or(0, |i| i + 1)..at - 1];
        if ["oxy", "oxy)", "oxo", "keto", "hydro", "methyl", "fluoro", "epoxy"].iter().any(|x| w.ends_with(x)) && w.contains(|c: char| c.is_ascii_digit()) {
            hits.push((at - 1, at, String::new()));
        }
    }
    for w in ["oxy ", "oxo ", "keto "] {
        if let Some(i) = lo[..at].find(w).map(|i| i + w.len()).filter(|&i| lo[i..at].trim_end_matches('-').ends_with("cis") && lo[i..at].starts_with(|c: char| c.is_ascii_digit())) {
            hits.push((i - 1, i, "-".into()));
        }
    }
    // `RetinylPropionate`
    if let Some(i) = lo.find("retinyl").map(|i| i + 7) {
        let w = &lo[i..i + lo[i..].find(|c: char| !c.is_ascii_lowercase()).unwrap_or(lo.len() - i)];
        if w.len() > 4 && w.ends_with("ate") {
            hits.push((i, i, " ".into()));
        }
    }
    if let Some(i) = lo.find("retinaloxime") {
        hits.push((i + 7, i + 7, " ".into()));
    }
    // `beta-carotene 5,6-epoxide`, `…5,6,5',6'-diepoxide`
    for w in ["diepoxide", "monoepoxide", "epoxide"] {
        if let Some((o, v)) = lo.strip_suffix(w).and_then(|x| locs_before(&lo, x.len())).filter(|(o, v)| *o > at && v.len() == if w == "diepoxide" { 4 } else { 2 }) {
            let l: Vec<String> = v.iter().map(|p| format!("{}{}", p.0, if p.1 { "'" } else { "" })).collect();
            let head = lo[..at].rfind([' ', ')']).map_or(0, |i| i + 1);
            let head = if lo[head..].starts_with('-') { head + 1 } else { head };
            hits.push((head, head, format!("{}-{}-", l.chunks(2).map(|c| c.join(",")).collect::<Vec<_>>().join(":"), if w == "diepoxide" { "diepoxy" } else { "epoxy" })));
            hits.push((o - 1, lo.len(), String::new()));
            break;
        }
    }
    // α, β-ゼアカロテン: 7',8'-ジヒドロ-(ε か β),ψ
    for (w, x) in [("alpha-zeacaroten", "epsilon,psi"), ("beta-zeacaroten", "beta,psi")] {
        if let Some(i) = lo.find(w) {
            hits.push((i, i + w.len() - 7, format!("7',8'-dihydro-{x}-")));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

pub(super) fn carotenoid(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if !lo.is_ascii() || !["caroten", "lycopen", "retin"].iter().any(|w| lo.contains(w)) {
        return n;
    }
    let found: Vec<(usize, bool)> = lo
        .match_indices("caroten")
        .chain(lo.match_indices("lycopen"))
        .map(|x| (x.0, false))
        .chain(lo.match_indices("retin").map(|x| (x.0, true)).filter(|x| tail(&lo[x.0..], true, None).is_some()))
        .collect();
    // 1 つの名前に 1 つだけ
    let [(at, retin)] = found[..] else { return n };
    match rewrite(&lo, at, retin) {
        Some(hits) => {
            let t = n.text.clone();
            replace_hits(n, &t, hits)
        }
        None => n,
    }
}

fn rewrite(lo: &str, at: usize, retin: bool) -> Option<Vec<(usize, usize, String)>> {
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // 語の始まり (閉じていない括弧か空白の後)
    let (mut ws, mut depth) = (0, 0i32);
    for i in (0..at).rev() {
        match b[i] {
            b')' | b']' | b'}' => depth += 1,
            b'(' | b'[' | b'{' => depth -= 1,
            _ => {}
        }
        if depth < 0 || depth == 0 && b[i] == b' ' {
            ws = i + 1;
            break;
        }
    }
    // 両端の型
    let mut start = at;
    let mut apo: Vec<Pos> = Vec::new();
    let (mut zeta, mut single) = (false, false);
    let ends = if retin {
        ['b', 'b']
    } else if lo[at..].starts_with("lyco") {
        ['p', 'p']
    } else {
        let mut t = lo[ws..at].strip_suffix('-')?;
        // `beta-apo-8'-carotenal`, `apo-8'-…`
        if let Some((o, v)) = locs_before(lo, at).filter(|(o, _)| lo[ws..*o].ends_with("apo-")) {
            apo = v;
            t = lo[ws..o].strip_suffix("apo-")?.strip_suffix('-')?;
        }
        let o = t.rfind(|c: char| !(c.is_ascii_lowercase() || c == ',')).map_or(0, |i| i + 1);
        start = ws + o;
        match t[o..].split_once(',') {
            Some((x, y)) => [end_type(x)?, end_type(y)?],
            None => match { single = true; &t[o..] } {
                "beta" | "b" => ['b', 'b'],
                // `8'-apo-alpha-carotenal` に残るのは ε の端
                "alpha" if lo[ws..at].contains("apo") => ['e', 'b'],
                "alpha" => ['b', 'e'],
                "gamma" => ['b', 'p'],
                "delta" => ['e', 'p'],
                "epsilon" => ['e', 'e'],
                "zeta" => {
                    zeta = true;
                    ['p', 'p']
                }
                "psi" => ['p', 'p'],
                _ => return None,
            },
        }
    };
    let mut plus: Vec<Pos> = Vec::new();
    let mut minus: Vec<Pos> = if zeta { vec![(7, false), (8, false), (7, true), (8, true)] } else { Vec::new() };
    let mut epoxy: Vec<Pos> = Vec::new();
    let mut subs: Vec<Pos> = Vec::new();
    // 語の中の深さ 0 の接頭語
    let mut i = ws;
    depth = 0;
    while i < start {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() && (i == ws || !b[i - 1].is_ascii_alphanumeric()) => {
                let e = i + lo[i..start].find(|c: char| !is_loc(c)).unwrap_or(start - i);
                let Some(v) = lo[i..e].split([',', ':']).map(pos).collect::<Option<Vec<_>>>() else { return None };
                let r = lo[e..start].strip_prefix('-').unwrap_or("");
                let word = &r[..r.find(|c: char| !c.is_ascii_lowercase()).unwrap_or(r.len())];
                let mult = |w: &str| ["di", "tetra", "hexa", "octa", "deca", "dodeca", "tetradeca", "hexadeca"].iter().position(|m| word.strip_prefix(m).is_some_and(|x| x.starts_with(w)));
                let count = |k: usize| (2 * (k + 1) == v.len()).then_some(());
                let op = |w: &str| r.find(w).map(|k| k + w.len());
                let cut = if let Some(k) = mult("dehydro") {
                    count(k)?;
                    plus.extend(&v);
                    op("dehydro")
                } else if word.starts_with("dehydro") {
                    match v[..] {
                        [(k, p)] => plus.extend([(k, p), (k + 1, p)]),
                        _ => plus.extend(&v),
                    }
                    op("dehydro")
                } else if let Some(k) = mult("hydro").filter(|_| !word.contains("hydroxy") || word.find("hydroxy") != word.find("hydro")) {
                    count(k)?;
                    minus.extend(&v);
                    op("hydro")
                } else if word == "retro" && v.len() == 2 {
                    plus.push(v[0]);
                    minus.push(v[1]);
                    op("retro")
                } else if word == "apo" || word == "diapo" {
                    apo.extend(&v);
                    op("apo")
                } else {
                    if ["epoxy", "diepoxy", "epidioxy"].iter().any(|w| word.starts_with(w)) {
                        epoxy.extend(&v);
                    } else if ["nor", "dinor", "seco", "diseco", "cyclo", "abeo"].iter().any(|w| word.starts_with(w)) {
                        return None;
                    } else if !word.is_empty() && !word.starts_with("cis") && !word.starts_with("trans") {
                        subs.extend(&v);
                    }
                    None
                };
                if let Some(k) = cut {
                    let mut z = e + 1 + k;
                    if b.get(z) == Some(&b'-') {
                        z += 1;
                    }
                    hits.push((i, z, String::new()));
                    i = z;
                } else {
                    i = e;
                }
                continue;
            }
            _ => {}
        }
        i += 1;
    }
    let mut s = Skeleton::new(ends);
    if retin {
        s.half()?;
    } else if lo[ws..start].contains("apo") && apo.is_empty() {
        return None;
    }
    for p in &mut apo {
        match *p {
            // `13-apo-beta-carotenone`: 名前の端の環から C13 まで
            (k @ 13..=15, false) => s.upto(k)?,
            // `beta-apo-8-carotenal`: ' の落ちた書き方
            (k, false) if k < 13 && single => {
                *p = (k, true);
                s.apo(*p)?;
            }
            _ => s.apo(*p)?,
        }
    }
    for p in plus {
        let k = s.at(p)?;
        s.pi[k] = s.pi[k].checked_add(1).filter(|p| *p <= 4)?;
    }
    for p in minus {
        let k = s.at(p)?;
        s.pi[k] = s.pi[k].checked_sub(1)?;
    }
    // `5,6-epoxy-beta-carotene`: dihydro の省略
    for c in epoxy.chunks_exact(2) {
        let (x, y) = (s.at(c[0])?, s.at(c[1])?);
        if s.pi[x] == 1 && s.pi[y] == 1 {
            s.pi[x] = 0;
            s.pi[y] = 0;
        }
    }
    // `-1'(2'H)-one`
    let (len, mut x) = tail(&lo[at..], retin, apo.first().copied())?;
    let rest = &lo[at + len..];
    let word = &rest[..rest.find([' ', ')', ']', '}']).filter(|_| !rest.contains("h)-")).unwrap_or(rest.len())];
    let mut in_tail: Vec<Pos> = Vec::new();
    if let Some(l) = word.trim_start_matches('e').strip_prefix('-') {
        let e = l.find(|c: char| !is_loc(c)).unwrap_or(l.len());
        in_tail = l[..e].split([',', ':']).filter_map(pos).collect();
        if let Some(k) = l[e..].strip_prefix('(').and_then(|r| r.find("h)-")) {
            let h: Option<Vec<Pos>> = l[e + 1..e + 1 + k].split(',').map(|x| pos(x.trim_end_matches('h'))).collect();
            for p in in_tail.iter().copied().chain(h?) {
                let k = s.at(p)?;
                s.pi[k] = s.pi[k].checked_sub(1)?;
            }
            let o = word.len() - l.len() + e;
            hits.push((at + len + o, at + len + o + k + 3, String::new()));
        }
    }
    // `1'-hydroxy-3',4'-didehydro-beta,psi-`, `5,6-dihydroxyretinol`: 空きのない二重結合の炭素に付く基は dihydro の省略
    if let Some(ord) = s.orders() {
        for (k, &(a, b)) in s.bonds.iter().enumerate().filter(|x| ord[x.0] == 2) {
            let full = |i: usize| s.nbrs(i).len() == 3 && s.pi[i] == 1 && (subs.contains(&s.atoms[i]) || in_tail.contains(&s.atoms[i]));
            if (full(a) || full(b)) && s.pi[a] == 1 && s.pi[b] == 1 {
                let _ = k;
                s.pi[a] = 0;
                s.pi[b] = 0;
            }
        }
    }
    if s.pi.iter().any(|p| *p > 2) {
        return None;
    }
    let ord = s.orders()?;
    // 二重結合の立体
    let ends: Vec<Pos> = apo.iter().copied().filter(|p| x.contains('-') || in_tail.contains(p)).collect();
    let bonds = s.stereo_bonds(&ord, &ends);
    let bond_at = |p: Pos| s.at(p).and_then(|i| bonds.iter().position(|b| b.0 == i || b.1 == i));
    let mut geo: Vec<Option<char>> = bonds
        .iter()
        .map(|&(x, y)| {
            let near = |p: &Pos| [x, y].iter().any(|&a| s.atoms[a] == *p || matches!((s.atoms[a].0, p.0), (9, 19) | (13, 20) | (5, 18)) && s.atoms[a].1 == p.1);
            (!subs.iter().any(near)).then_some('E')
        })
        .collect();
    // `(3R,3'R,9'Z)-`, `(9-cis,13-cis)-`, `9-cis-`, `9-cis retinol`, `all-trans-`
    let mut i = 0;
    while i < start {
        let c = b[i];
        if c == b'(' {
            let Some(e) = lo[i..start].find(')').map(|e| i + e) else { break };
            let items: Vec<&str> = lo[i + 1..e].split(',').map(str::trim).collect();
            let ez = |x: &str| {
                let g = ["-cis", "cis", "-trans", "trans", "z", "e"].iter().find(|g| x.ends_with(**g))?;
                Some((bond_at(pos(&x[..x.len() - g.len()])?)?, if matches!(*g, "-cis" | "cis" | "z") { 'Z' } else { 'E' }))
            };
            if items.iter().all(|x| ez(x).is_some() || matches!(*x, "all-trans" | "all-e") || x.ends_with(['r', 's']) && pos(&x[..x.len() - 1]).is_some()) {
                let mut left: Vec<String> = Vec::new();
                for x in &items {
                    match ez(x) {
                        Some((k, g)) => geo[k] = Some(g),
                        None if x.starts_with("all") => {}
                        None => left.push(x.to_ascii_uppercase()),
                    }
                }
                let mut z = e + 1;
                if left.len() == items.len() {
                    i = z;
                    continue;
                }
                if left.is_empty() {
                    if matches!(b.get(z), Some(b'-' | b' ')) {
                        z += 1;
                    }
                    hits.push((i, z, String::new()));
                } else {
                    hits.push((i, z, format!("({})", left.join(","))));
                }
                i = z;
                continue;
            }
        }
        if i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[' | b',') {
            let r = &lo[i..start];
            let word = ["all-trans", "trans", "all-e"].iter().find(|w| r.starts_with(**w)).map(|w| w.len());
            let cis = (c.is_ascii_digit()).then(|| r.find("cis").filter(|&k| k <= 4)).flatten().and_then(|k| Some((k + 3, bond_at(pos(r[..k].trim_end_matches('-'))?)?)));
            if let Some((len, _)) = word.map(|w| (w, 0)).or(cis).filter(|(l, _)| r.len() == *l || matches!(r.as_bytes()[*l], b'-' | b' ' | b',')) {
                if let Some((_, k)) = cis {
                    geo[k] = Some('Z');
                }
                let z = (i + len + 1).min(start);
                hits.push((i, z, String::new()));
                i = z;
                continue;
            }
        }
        i += 1;
    }
    let marks: Vec<(usize, char)> = bonds.iter().zip(&geo).filter_map(|(b, g)| Some((b.0, (*g)?))).collect();
    let (smiles, labels) = s.write(&ord, &marks);
    let code = make("carot", smiles, labels)?;
    x.insert_str(0, &code);
    hits.push((start, at + len, x));
    hits.sort();
    // 重なりがあれば読まない
    hits.windows(2).all(|w| w[0].1 <= w[1].0).then_some(hits)
}
