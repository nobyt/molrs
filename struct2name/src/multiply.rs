//! 倍数命名 (P-15.3, P-51.3): 同じ母体が対称な多価の基でつながったもの (`4,4'-oxydibenzoic acid`)。

use std::cmp::Reverse;

use super::*;
use crate::text::bis;

/// つなぐ基の代わりに単位に付けておく仮の基。
const MARK: char = '\u{1}';

/// 1 つの単位: 母体の側の原子、つなぐ基の側の原子、単位の原子。
struct Unit {
    a: usize,
    b: usize,
    atoms: BTreeSet<usize>,
    /// 母体と主特性基だけ
    bare: bool,
    /// エステルの酸の側 (`ethane-1,2-diyl diacetate`)
    ester: bool,
}

/// 名前を付けた単位。
#[derive(Clone, PartialEq, Eq)]
struct Named {
    /// エステルの語 (`ethyl`)
    word: String,
    loc: String,
    stereo: Vec<(Loc, char)>,
    rest: String,
    ester: bool,
}

/// 多価の基。
pub(crate) struct Linker {
    pub(crate) text: String,
    /// 置換基がある (`methylazanediyl`)
    sub: bool,
}

impl Linker {
    /// 括弧の要らない 1 語 (`oxy`) か。
    fn plain(&self) -> bool {
        // `(methylenedinitrilo)tetraacetic acid`
        !self.sub && !self.text.contains(['-', '(']) && !self.text.ends_with("dinitrilo")
    }
}

/// 環の `n` 価の基 `t` の結合点すべてに `end` が付いたアシル基: `1,4-phenylene` + `carbonyl` → `benzene-1,4-dicarbonyl`。
fn polyacyl(t: &str, end: &str, n: usize) -> Option<String> {
    let end = match end {
        "carbonyl" | "sulfonyl" | "sulfinyl" => end,
        "carbonothioyl" => "carbothioyl",
        _ => return None,
    };
    let (head, locs) = match t.strip_suffix("-phenylene") {
        Some(x) => {
            let at = x.rfind(|c: char| !c.is_ascii_digit() && c != ',').map_or(0, |i| i + 1);
            let h = x[..at].strip_suffix('-').unwrap_or(&x[..at]);
            (format!("{h}benzene"), &x[at..])
        }
        None => {
            let (h, l) = t.strip_suffix(&format!("-{}", mult_suffix(n, "yl")))?.rsplit_once('-')?;
            (h.to_string(), l)
        }
    };
    (locs.split(',').count() == n).then(|| format!("{head}-{locs}-{}{end}", di(n)))
}

fn no<T>() -> R<T> {
    Err(NameError::Unsupported("multiplicative name".into()))
}

/// 仮の基の付いた名前を分ける。母体に直接付いていなければ None。
fn split(t: &str) -> Option<Named> {
    let at = t.find(MARK)?;
    if let Some(rest) = t[at + 1..].strip_prefix(' ') {
        // `ethane-1,2-diyl bis(dihydrogen phosphate)`
        let ok = at == 0 && !["hydrogen ", "dihydrogen ", "trihydrogen ", "tetrahydrogen "].iter().find_map(|h| rest.strip_prefix(h)).unwrap_or(rest).contains([' ', MARK]);
        return ok.then(|| Named { word: String::new(), loc: String::new(), stereo: vec![], rest: rest.into(), ester: true });
    }
    let (mut word, mut from) = (String::new(), 0);
    if let Some(k) = t[..at].rfind(' ') {
        word = t[..k].to_string();
        from = k + 1;
        // (`di(decyl) …dioate` は可)
        let simple = ["di(", "tri(", "tetra("].iter().find_map(|p| word.strip_prefix(p)).and_then(|w| w.strip_suffix(')')).is_some_and(|w| w.ends_with("decyl") && w.bytes().all(|c| c.is_ascii_lowercase()));
        if word.contains([' ', '(']) && !simple {
            return None;
        }
    }
    let (mut head, tail) = (&t[from..at], &t[at + 1..]);
    let mut stereo = Vec::new();
    // `(R)-N-…-2-methylpropane-2-sulfinamide`: 番号のない S の記述子は単位に残す
    // (`bis[(R)-(1S)-1-chloroethane-1-sulfinamide]`: 鎖や環のものも)
    let mut centre = String::new();
    if let Some(d) = head.get(..4).filter(|d| matches!(*d, "(R)-" | "(S)-")) {
        centre = d.into();
        head = &head[4..];
        if let Some(k) = head.find(")-").filter(|_| head.starts_with('(')) {
            centre.push_str(&head[..k + 2]);
            head = &head[k + 2..];
        }
    }
    if head.starts_with('(') {
        let k = head.find(")-")?;
        for x in head[1..k].split(',') {
            let c = x.chars().last()?;
            stereo.push((Loc::parse(&x[..x.len() - 1])?, c));
        }
        head = &head[k + 2..];
    }
    let loc = match head.strip_suffix('-') {
        Some(l) => l,
        None if head.is_empty() => "",
        None => return None,
    };
    let rest = tail.strip_prefix('-').unwrap_or(tail);
    let ok = !rest.contains(MARK) && !rest.is_empty() && !loc.contains(['(', ',', '-']) && !rest.strip_suffix(" acid").or_else(|| rest.strip_suffix("nitrous amide")).unwrap_or(rest).contains(' ');
    ok.then(|| Named { word, loc: loc.into(), stereo, rest: format!("{centre}{}", unwrap_first(rest)), ester: false })
}

/// 仮の基の後で括弧に入っていた最初の置換基を、名前の先頭の形にする:
/// `di(phenyl)phosphane` → `diphenylphosphane`, `(chloro)di(methyl)silane` → `chlorodi(methyl)silane`。
fn unwrap_first(t: &str) -> String {
    for (n, d) in [(1, "("), (2, "di("), (3, "tri("), (4, "tetra("), (5, "penta(")] {
        let Some((x, y)) = t.strip_prefix(d).and_then(|r| r.split_once(')')) else { continue };
        // `(tert-butyl)(methyl)phosphane` → `tert-butyl(methyl)phosphane`
        if x == "tert-butyl" && y.starts_with(|c: char| c == '(' || c.is_ascii_alphabetic()) {
            return format!("{}{x}{y}", ["", "", "di-", "tri-", "tetra-", "penta-"][n]);
        }
        if !x.is_empty() && x.chars().all(|c| c.is_ascii_lowercase()) && (!y.starts_with('-') || y.starts_with("-lambda")) {
            return if n == 1 { x.to_string() } else { times(n, &Sub { text: x.into(), simple: true, amido: None, unit: false }, false) } + y;
        }
    }
    t.into()
}

/// 単位の環のロカントがもつプライムの数。2 つ目以降の単位には、これに 1 を足した数ずつプライムを増やす
/// (P-15.3.2.2.1 の `N',N'''-methylenediacetohydrazide` と同じ): `4',4'''-oxydi([1,1'-biphenyl]-4-amine)`。
/// 括弧の中 (置換基) と縮合の記述子は数えない。
fn primes(rest: &str) -> usize {
    let b = rest.as_bytes();
    let (mut depth, mut best, mut i) = (0i32, 0, 0);
    // 開いた角括弧のうち、環集合・スピロのもの
    let mut open: Vec<bool> = Vec::new();
    while i < b.len() {
        match b[i] {
            b'[' => {
                let body = rest[i + 1..].split(']').next().unwrap_or_default();
                let own = rest[..i].ends_with("spiro") || rest[..i].ends_with("spirobi") || b[i + 1].is_ascii_digit()
                    // `[1,1'-biphenyl]`: 最初のハイフンまでがロカントだけ (`[4'-propyl[1,1'-biphenyl]-3-yl]` は置換基)
                    && body.split_once('-').is_some_and(|(l, r)| l.contains(',') && crate::assembly::COUNT.iter().any(|w| r.starts_with(w)) && !r.starts_with("tert") && !r.starts_with("bis("));
                open.push(own);
                depth += i32::from(!own);
            }
            b'(' | b'{' => {
                open.push(false);
                depth += 1;
            }
            b']' | b')' | b'}' => depth -= i32::from(!open.pop().unwrap_or(true)),
            b'\'' if depth == 0 => {
                let n = rest[i..].bytes().take_while(|&c| c == b'\'').count();
                let num = rest[..i].trim_end_matches(|c: char| c.is_ascii_lowercase()).trim_end_matches(|c: char| c.is_ascii_digit());
                if num.len() < i && !num.ends_with(|c: char| c.is_ascii_alphabetic()) && rest[num.len()..].starts_with(|c: char| c.is_ascii_digit()) {
                    best = best.max(n);
                }
                i += n - 1;
            }
            _ => {}
        }
        i += 1;
    }
    best
}

/// 単位の名前に倍数詞を付ける: `dibenzoic acid`, `di(cyclohexane-1-carboxylic acid)`, `bis(4-bromobenzene)`。
fn multiplied(k: usize, t: &str, bare: bool) -> String {
    // `ethane-1,2-diyl bis(hydrogen sulfate)` (P-16.3.6)
    if t.contains("hydrogen ") || matches!(t, "sulfate" | "phosphate" | "borate" | "silicate" | "phosphite" | "sulfite" | "carbonate" | "diphosphate" | "triphosphate") {
        return format!("{}({t})", bis(k));
    }
    // `1-aminohydrazine` は窒素の鎖でも置換された名前
    // (`methylenebis(bromomercury)`, `oxybis(sulfanylphosphane)` も)
    // (`N,N'-(ethane-1,2-diyl)bis[(R)-2-methylpropane-2-sulfinamide]`, `bis[(R)-benzenesulfinate]`)
    // (`tetraethyl 2,2'-(ethane-1,2-diyl)bis(2-imidodicarbonate)`)
    if !bare || t.starts_with("2-imido") || t.starts_with("(R)-") || t.starts_with("(S)-") || ["amino", "fluoro", "chloro", "bromo", "iodo", "sulfanyl"].iter().any(|w| t.contains(w)) {
        return format!("{}{}", bis(k), wrap(t));
    }
    // `ethane-1,2-diyl bis[ethane(dithioperoxoate)]`, `… di(ethanedithioate)`
    if t.contains("(dithioperoxo") {
        return format!("{}{}", bis(k), wrap(t));
    }
    if t == "nitrous amide" || ["thioate", "selenoate", "telluroate"].iter().any(|w| t.ends_with(w)) && !t.starts_with("carbamo") {
        return format!("{}{}", di(k), wrap(t));
    }
    if t.starts_with("benz") && !t.starts_with("benzo[") && t.chars().all(|c| c.is_ascii_lowercase() || c == ' ') || t == "pyridine" {
        return format!("{}{t}", di(k));
    }
    if t.starts_with("pent") && !t.starts_with("pentacyclo") || t.starts_with("benzene-") {
        return format!("{}{}", di(k), wrap(t));
    }
    let letters = t.chars().all(|c| c.is_ascii_lowercase() || c == ' ');
    times(k, &Sub { text: t.into(), simple: letters && !crate::text::multiplied_other(t), amido: None, unit: true }, false)
}

/// 全部を 1 つの基でつなげないときのための、単位の組 (大きいものから): 全部、同じ原子に付いたもの、
/// 少なければすべての部分集合。
fn subsets(units: &[Unit], all: Vec<(usize, Named)>) -> Vec<Vec<(usize, Named)>> {
    let mut out = Vec::new();
    if all.len() <= 5 {
        for bits in 1u32..1 << all.len() {
            if bits.count_ones() >= 2 {
                out.push(all.iter().enumerate().filter(|x| bits >> x.0 & 1 == 1).map(|x| x.1.clone()).collect::<Vec<_>>());
            }
        }
    } else {
        for x in &all {
            let v: Vec<_> = all.iter().filter(|y| units[y.0].b == units[x.0].b).cloned().collect();
            if v.len() > 1 && v[0].0 == x.0 {
                out.push(v);
            }
        }
        out.push(all);
    }
    out.sort_by_key(|v| Reverse(v.len()));
    out
}

impl Namer<'_> {
    /// 母体の候補 (骨格と主特性基の原子、エステルのアルキル基) から倍数命名の名前を作る。
    pub(super) fn multiplicative(&self, parents: &[(BTreeSet<usize>, BTreeSet<usize>)]) -> Option<String> {
        let m = self.m;
        if self.opt.full || self.opt.single || m.atoms.len() > 200 || parents.len() < 2 || parents.len() > SMALL {
            return None;
        }
        let mut units: Vec<Unit> = Vec::new();
        for (core, alkyl) in parents {
            for &a in core {
                for &(b, o) in &m.adj[a] {
                    let ester = alkyl.contains(&b);
                    // `4,4'-hydrazinediylidenedi(cyclohexane-1-carboxylic acid)`
                    let ylidene = o == 2 && !ester && (m.is_c(a) && m.el(b) == "N" && !m.in_ring(b) && m.adj[b].len() == 2 || m.is_c(b) && !m.in_ring(b) && m.plain_n(a) && !m.in_ring(a)) && !m.ez.contains_key(&key(a, b));
                    if o != 1 && !ylidene || core.contains(&b) || ester && !(m.el(a) == "O" || (m.el(a) == "S" || !self.opt.full && matches!(m.el(a), "Se" | "Te")) && m.is_c(b)) || m.ring_bond.contains(&key(a, b)) || units.iter().any(|u| (u.a, u.b) == (a, b)) {
                        continue;
                    }
                    // `2,2'-(…diylidene)bis(hydrazine-1-carboxamide)`: 尿素・グアニジンの N-N は切らない
                    if m.el(a) == "N" && m.el(b) == "N" && m.adj[a].iter().any(|x| core.contains(&x.0) && m.is_c(x.0) && m.adj[x.0].iter().filter(|y| m.el(y.0) == "N").count() > 1) {
                        continue;
                    }
                    let mut far: BTreeSet<usize> = m.branch(b, a).into_iter().collect();
                    far.insert(b);
                    if far.contains(&a) {
                        continue;
                    }
                    let atoms: BTreeSet<usize> = (0..m.atoms.len()).filter(|x| !far.contains(x)).collect();
                    if atoms.len() * 2 < m.atoms.len() {
                        let bare = atoms.iter().all(|x| core.contains(x) || alkyl.contains(x));
                        units.push(Unit { a, b, atoms, bare, ester });
                    }
                }
            }
        }
        // 大きさと元素の同じものだけを比べる
        let sort = |u: &Unit| {
            let mut v: Vec<&str> = u.atoms.iter().map(|&x| m.el(x)).collect();
            v.sort();
            (v, m.el(u.a), u.ester, m.order(u.a, u.b))
        };
        let kinds: Vec<_> = units.iter().map(sort).collect();
        let mut done: Vec<bool> = vec![false; units.len()];
        let mut found: Vec<(Reverse<usize>, String, usize, String)> = Vec::new();
        for i in 0..units.len() {
            if done[i] {
                continue;
            }
            let same: Vec<usize> = (i..units.len()).filter(|&j| kinds[j] == kinds[i]).collect();
            same.iter().for_each(|&j| done[j] = true);
            if same.len() < 2 {
                continue;
            }
            let named: Vec<(usize, Named)> = same.iter().filter_map(|&j| Some((j, self.unit(&units[j])?))).collect();
            // 立体配置の違う単位は乗法名にしない (P-45.6.2)
            let sig = |n: &Named| (n.word.clone(), n.loc.clone(), n.rest.clone(), n.stereo.clone());
            let mut left = named;
            while let Some(first) = left.first().cloned() {
                let (group, others): (Vec<_>, Vec<_>) = left.into_iter().partition(|x| sig(&x.1) == sig(&first.1));
                left = others;
                let mut set: Vec<(usize, Named)> = Vec::new();
                for g in group {
                    if set.iter().all(|s| units[s.0].atoms.is_disjoint(&units[g.0].atoms)) {
                        set.push(g);
                    }
                }
                if set.len() >= 2 && set.len() <= 12 {
                    for set in subsets(&units, set) {
                        let k = set.len();
                        if found.iter().any(|f| f.0 .0 > k) {
                            break;
                        }
                        if let Ok(t) = self.joined_units(&units, set) {
                            found.push((Reverse(k), first.1.loc.clone(), t.len(), t));
                        }
                    }
                }
            }
        }
        found.into_iter().min().map(|x| x.3)
    }

    /// つなぐ基を仮の基に替えた単位の名前。
    fn unit(&self, u: &Unit) -> Option<Named> {
        let m = self.m.part(&u.atoms, u.a, self.m.order(u.a, u.b));
        let t = Namer::new(&m, Options { single: true, ..self.opt }).component().ok()?;
        split(&t).filter(|n| n.ester == u.ester)
    }

    fn joined_units(&self, units: &[Unit], set: Vec<(usize, Named)>) -> R<String> {
        let k = set.len();
        let own: BTreeSet<usize> = set.iter().flat_map(|x| units[x.0].atoms.iter().copied()).collect();
        let link = self.linker(&own, set.iter().map(|x| (units[x.0].b, units[x.0].a)).collect())?;
        let one = &set[0].1;
        // `N'` のある単位では 2 つずつ進める (`methylenediacetohydrazide` の N' は 1 と 3 個のプライム)
        let twice = one.loc.contains('\'') || ["hydrazid", "imidamid", "urea"].iter().any(|w| one.rest.contains(w));
        // `1,1''-(ethane-1,2-diyl)bis(1'-methylruthenocene)`
        let ring = if crate::ocene::is_parent(&one.rest) { 1 } else { primes(&one.rest) };
        let step = if one.rest.ends_with("guanidine") { 3 } else if twice && one.loc.starts_with('N') { 2 } else if one.loc.starts_with('N') && one.loc.len() > 1 && one.rest.rsplit(']').next().is_some_and(|t| t.contains('\'')) { ring + 1 } else { 1 };
        let prime = |l: &str, i: usize| match Loc::parse(l) {
            Some(x) => x.primed((i * (ring + 1)) as u8).to_string(),
            None => format!("{l}{}", "'".repeat(i * step)),
        };
        let mut stereo: Vec<(Loc, char)> = set.iter().enumerate().flat_map(|(i, x)| x.1.stereo.iter().map(move |(l, c)| (l.primed((i * (ring + 1)) as u8), *c))).collect();
        stereo.sort();
        let mut out = String::new();
        if !one.word.is_empty() {
            // `diethyl …phosphonate` が 2 つ: `tetraethyl`、`tri-tert-butyl …tricarboxylate` が 2 つ: `hexa-tert-butyl`
            // (`diphenylmethyl` は 1 つの基なので、決まった基だけ)
            const PLAIN: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl", "phenyl", "benzyl", "tert-butyl", "fluoro", "chloro", "bromo", "iodo"];
            // `O-propyl …carbamothioate` が 2 つ: `O,O'-dipropyl`
            let tags = one.word.split_once('-').filter(|(l, _)| l.split(',').all(|x| matches!(x, "O" | "S" | "Se")));
            let plain = tags.map_or(one.word.as_str(), |x| x.1);
            let many = [("di", 2), ("tri", 3), ("tetra", 4)].iter().find_map(|(p, c)| {
                let w = plain.strip_prefix(p)?;
                let w = w.strip_prefix('-').unwrap_or(w);
                // `tetradecyl` は炭素 14 個の 1 つの基 (`decyl` 2 つは `di(decyl)`)
                if w == "decyl" {
                    return None;
                }
                let w = w.strip_prefix('(').and_then(|x| x.strip_suffix(')')).filter(|x| x.ends_with("decyl")).unwrap_or(w);
                (PLAIN.contains(&w) || yl(w.to_string()).simple).then(|| (c * k, w.to_string()))
            });
            // 酸塩の水素: `disodium dihydrogen (hydroxymethylene)bis(phosphonate)`
            let many = many.or_else(|| match plain {
                "hydrogen" => Some((k, "hydrogen".to_string())),
                "dihydrogen" => Some((2 * k, "hydrogen".to_string())),
                _ => None,
            });
            let (n, word) = many.unwrap_or_else(|| (k, plain.to_string()));
            // `oxiranylmethyl` は `dioxiranylmethyl` にしない
            let simple = PLAIN.contains(&word.as_str()) || word == "hydrogen" || yl(word.clone()).simple;
            let unit = !word.starts_with(|c: char| c.is_ascii_digit());
            out = format!("{} ", times(n, &Sub { text: word, simple, amido: None, unit }, false));
            if let Some((l, _)) = tags {
                if l.split(',').count() * k != n {
                    return no();
                }
                let l: Vec<String> = (0..k).flat_map(|i| l.split(',').map(move |x| format!("{x}{}", "'".repeat(i)))).collect();
                out = format!("{}-{out}", l.join(","));
            }
        }
        if !stereo.is_empty() {
            out.push_str(&format!("({})-", stereo.iter().map(|(l, c)| format!("{l}{c}")).collect::<Vec<_>>().join(",")));
        }
        if !one.loc.is_empty() {
            out.push_str(&format!("{}-", (0..k).map(|i| prime(&one.loc, i)).collect::<Vec<_>>().join(",")));
        }
        if one.ester {
            return Ok(format!("{} {}", link.text, multiplied(k, &one.rest, units[set[0].0].bare)));
        }
        let link = if link.plain() { link.text } else { wrap(&link.text) };
        let bare = units[set[0].0].bare && !one.rest.contains("hydro");
        out.push_str(&link);
        out.push_str(&multiplied(k, &one.rest, bare));
        Ok(out)
    }

    // ---- つなぐ基 ----

    /// 端の原子 (と、その外側の原子) から中心に向かって読む。
    pub(crate) fn linker(&self, own: &BTreeSet<usize>, mut ends: Vec<(usize, usize)>) -> R<Linker> {
        let mut used = own.clone();
        // 中心から外への順にするので、後ろに足していって最後に逆順にする
        // 3 つ目は、枝分かれの基がまとめる外側の枝の数
        let mut segs: Vec<(String, bool, usize)> = Vec::new();
        for _ in 0..40 {
            if let Some(mut c) = self.centre(&used, &ends)? {
                // `benzene-1,4-dicarbonyl`, `benzene-1,4-disulfonyl` (P-65.1.7.4.2, P-65.3.2.3)
                let acyl = segs.last().filter(|x| x.2 == 1 && !x.1 && self.m.in_ring(ends[0].0) && !self.opt.full).and_then(|x| polyacyl(&c.text, &x.0, ends.len()));
                if let Some(t) = acyl {
                    c.text = t;
                    segs.pop();
                }
                if segs.is_empty() {
                    return Ok(c);
                }
                segs.reverse();
                let k = ends.len();
                let centre = if c.sub { wrap(&c.text) } else { c.text };
                let split = segs.iter().skip(usize::from(segs.last().is_some_and(|x| x.2 > 1))).any(|x| x.2 > 1) || segs.len() > 1 && segs.iter().any(|x| x.2 > 1);
                let body = if split {
                    // 外から組み立てる: `ethane-1,2-diylbis[nitrilobis(methylene)]`
                    let mut t = String::new();
                    for (s, sub, n) in segs.iter().rev() {
                        let mut u = if *sub { wrap(s) } else { s.clone() };
                        if *n > 1 && !t.is_empty() {
                            let numbered = t.starts_with(|c: char| c.is_ascii_digit()) || t.contains("ane-");
                            let single = !t.contains('(') && !t.contains('[');
                            t = format!("{}{}", if numbered && single { di(*n) } else { bis(*n) }, wrap(&t));
                        }
                        glue(&mut u, &t);
                        t = u;
                    }
                    format!("{}{}", bis(k), wrap(&t))
                } else if let [(s, sub, _)] = &segs[..] {
                    // `oxydi(pyridazine-5,3,4-triyl)` (P-15.3.2.4)
                    let located = s.rsplit_once('-').is_some_and(|(h, t)| matches!(t, "diyl" | "triyl") && h.ends_with(|c: char| c.is_ascii_digit()));
                    let numbered = located || s.starts_with(|c: char| c.is_ascii_digit()) || s.contains("ane-") || s.contains("an-1-yl-") || s.contains("hydrazin");
                    if s == "nitrilo" {
                        format!("{}{s}", di(k))
                    } else if numbered && !sub { format!("{}{}", di(k), wrap(s)) } else { format!("{}{}", bis(k), wrap(s)) }
                } else {
                    let mut t = String::new();
                    for (s, sub, _) in &segs {
                        glue(&mut t, &if *sub { wrap(s) } else { s.clone() });
                    }
                    format!("{}{}", bis(k), wrap(&t))
                };
                return Ok(Linker { text: format!("{centre}{body}"), sub: false });
            }
            // 2 つ以上の単位が同じ原子に付く枝: `(ethane-1,2-diyldinitrilo)tetraacetic acid`
            if let Some((t, next)) = self.forks(&ends)? {
                let size = ends.len() / next.len();
                for e in &next {
                    match self.m.sys_of[e.1] {
                        Some(s) => used.extend(self.m.systems[s].iter().copied()),
                        None => {
                            used.insert(e.1);
                        }
                    }
                }
                segs.push((t.0, t.1, size));
                ends = next;
                continue;
            }
            let mut texts: Vec<(String, bool)> = Vec::new();
            let mut next = Vec::new();
            let targets: Vec<usize> = ends.iter().map(|e| e.0).collect();
            for (i, &(b, from)) in ends.iter().enumerate() {
                let goal = targets[(i + 1) % targets.len()];
                let (t, atoms, exit) = self.segment(&used, b, from, goal)?;
                if atoms.iter().any(|x| used.contains(x)) {
                    return no();
                }
                used.extend(atoms);
                texts.push(t);
                next.push(exit);
            }
            if texts.iter().any(|t| *t != texts[0]) {
                return no();
            }
            let t = texts.swap_remove(0);
            segs.push((t.0, t.1, 1));
            // 中心がない (`biphenyl` の結合のような) 並び
            if next.iter().any(|e: &(usize, usize)| used.contains(&e.0)) {
                return no();
            }
            ends = next;
        }
        no()
    }

    /// 端が 1 原子に 2 つ以上ずつ集まるとき、その原子の基と次の端。
    #[allow(clippy::type_complexity)]
    fn forks(&self, ends: &[(usize, usize)]) -> R<Option<((String, bool), Vec<(usize, usize)>)>> {
        let m = self.m;
        let at: BTreeSet<usize> = ends.iter().map(|e| e.0).collect();
        // 1 つの環に集まるとき: `[oxydi(benzene-5,1,3-triyl)]tetramethanol` (P-15.3.2.4)
        let rings: BTreeSet<usize> = at.iter().filter_map(|&a| m.sys_of[a]).collect();
        if rings.len() > 1 && at.len() == ends.len() && at.iter().all(|&a| m.in_ring(a)) && ends.len() == 2 * rings.len() {
            let mut texts = Vec::new();
            let mut next = Vec::new();
            for &s in &rings {
                let mut own: Vec<(usize, usize)> = ends.iter().copied().filter(|e| m.sys_of[e.0] == Some(s)).collect();
                if own.len() != 2 {
                    return Ok(None);
                }
                let goal = ends.iter().map(|e| e.0).find(|&x| m.sys_of[x] != Some(s)).unwrap();
                let Some((e, n)) = m.systems[s].iter().find_map(|&x| Some((x, self.toward(x, goal, Some(s))?))) else { return no() };
                if m.order(e, n) != 1 || own.iter().any(|x| x.0 == e) {
                    return no();
                }
                own.push((e, n));
                texts.push(self.poly(Skel::Ring(s), &own, true)?);
                next.push((n, e));
            }
            if texts.iter().any(|t| *t != texts[0]) {
                return no();
            }
            // 環どうしが直接つながるもの (`biphenyl`) は環集合
            if next.iter().any(|e| m.in_ring(e.0) && next.iter().any(|f| f.1 == e.0)) {
                return no();
            }
            return Ok(Some((texts.swap_remove(0), next)));
        }
        let size = ends.len() / at.len();
        if at.len() < 2 || size < 2 || at.iter().any(|&a| m.in_ring(a) || ends.iter().filter(|e| e.0 == a).count() != size) {
            return Ok(None);
        }
        let mut texts = Vec::new();
        let mut next = Vec::new();
        for &a in &at {
            let mut out: Vec<usize> = ends.iter().filter(|e| e.0 == a).map(|e| e.1).collect();
            let goal = at.iter().copied().find(|&x| x != a).unwrap();
            let Some(n) = self.toward(a, goal, None).filter(|&n| m.order(a, n) == 1 && !at.contains(&n) && !out.contains(&n)) else { return no() };
            out.push(n);
            texts.push(self.atom_group(a, &out)?);
            next.push((n, a));
        }
        if texts.iter().any(|t| *t != texts[0]) {
            return no();
        }
        Ok(Some((texts.swap_remove(0), next)))
    }

    /// `x` から見て `goal` のある側の隣の原子。
    fn toward(&self, x: usize, goal: usize, ring: Option<usize>) -> Option<usize> {
        let m = self.m;
        m.adj[x].iter().map(|e| e.0).filter(|&y| ring.is_none() || m.sys_of[y] != ring).find(|&y| y == goal || m.branch(y, x).contains(&goal))
    }

    /// 端から 1 つ分の 2 価の基: ((綴り, 置換されているか), 原子, 次の端)。
    #[allow(clippy::type_complexity)]
    fn segment(&self, used: &BTreeSet<usize>, b: usize, from: usize, goal: usize) -> R<((String, bool), Vec<usize>, (usize, usize))> {
        let m = self.m;
        let far = || NameError::Unsupported("multiplicative name".into());
        if let Some(s) = m.sys_of[b] {
            let e = m.systems[s].iter().copied().find(|&x| self.toward(x, goal, Some(s)).is_some()).ok_or_else(far)?;
            let n = self.toward(e, goal, Some(s)).ok_or_else(far)?;
            if m.order(e, n) != 1 {
                return no();
            }
            let t = self.poly(Skel::Ring(s), &[(b, from), (e, n)], true)?;
            return Ok((t, m.systems[s].clone(), (n, e)));
        }
        let n = self.toward(b, goal, None).filter(|&n| n != from).ok_or_else(far)?;
        if m.el(b) == "N" && m.el(n) == "N" && !m.in_ring(b) && !m.in_ring(n) {
            let next = self.toward(n, goal, None).filter(|&x| x != b).ok_or_else(far)?;
            let t = self.two_nitrogens((b, from), (n, next))?;
            let atoms = [b, n].into_iter().flat_map(|a| m.adj[a].iter().map(|x| x.0).filter(|&x| x != from && x != next).chain([a])).collect();
            return Ok((t, atoms, (next, n)));
        }
        if let Some(t) = self.half_double(b, from, n)? {
            let mut atoms = vec![b];
            m.others(b, from).iter().filter(|x| x.0 != n).for_each(|x| {
                atoms.push(x.0);
                atoms.extend(m.branch(x.0, b));
            });
            return Ok((t, atoms, (n, b)));
        }
        if m.order(b, n) != 1 || m.order(from, b) != 1 {
            return no();
        }
        if m.is_c(b) && !m.is_acyl_c(b) {
            // 中心へ向かう炭素の鎖
            let mut e = b;
            let mut path = vec![b];
            let mut n = n;
            while self.link_c(n, used) {
                path.push(n);
                let x = self.toward(n, goal, None).filter(|x| *x != e).ok_or_else(far)?;
                e = n;
                n = x;
            }
            if m.order(e, n) != 1 {
                return no();
            }
            let t = self.chain_group(used, &[(b, from), (e, n)], true)?;
            return Ok((t.0, t.1, (n, e)));
        }
        if m.is_c(b) && m.is_c(n) && !m.in_ring(n) || !m.is_c(b) && m.el(n) == m.el(b) {
            return no();
        }
        Ok((self.atom_group(b, &[from, n])?, vec![b], (n, b)))
    }

    /// 鎖の途中の 2 つの窒素: `diazenediyl`, `hydrazin-1-yl-2-ylidene`, `hydrazine-1,2-diyl`。`b`, `n` は (原子, 外側の原子)。
    fn two_nitrogens(&self, b: (usize, usize), n: (usize, usize)) -> R<(String, bool)> {
        let m = self.m;
        let plain = |a: usize| m.atoms[a].q == 0 && m.atoms[a].iso.is_none();
        let doubled = |(a, x): (usize, usize)| m.order(a, x) == 2;
        if !plain(b.0) || !plain(n.0) || m.ez.contains_key(&key(b.0, n.0)) || [b, n].iter().any(|&(a, x)| m.ez.contains_key(&key(a, x))) {
            return no();
        }
        let bare = [b.0, n.0].iter().all(|&a| m.adj[a].len() == 2);
        if m.order(b.0, n.0) == 2 && bare {
            return Ok(("diazenediyl".into(), false));
        }
        // 1 は外側の結合点 (`ethane-2,1-diyl` と同じ): `hydrazin-2-yl-1-ylidene` は中心に NH で付く
        let at = if doubled(b) { 2 } else { 1 };
        let (one, two) = match (doubled(b), doubled(n)) {
            (true, false) => (n, b),
            (false, true) => (b, n),
            (false, false) if bare && m.order(b.0, n.0) == 1 => return Ok(("hydrazine-1,2-diyl".into(), false)),
            _ => return no(),
        };
        if m.adj[two.0].len() != 2 || m.order(b.0, n.0) != 1 || m.el(two.1) != "C" {
            return no();
        }
        let l = m.adj[one.0].iter().filter(|x| x.0 != one.1 && x.0 != two.0).map(|&(x, o)| Ok((At::Loc(Loc::num(at)), self.sub(x, one.0, o, None)?))).collect::<R<Vec<_>>>()?;
        let bare = l.is_empty();
        Ok((format!("{}hydrazin-{at}-yl-{}-ylidene", Prefixes::new(l).text(false), 3 - at), !bare))
    }

    /// 片側が二重結合の -N= と -CH= (P-15.3.1.2.2.2): `azanylylidene`, `methanylylidene`, `ethan-1-yl-1-ylidene`,
    /// `phenylmethanylylidene`。立体の決まった二重結合は書かない。
    fn half_double(&self, b: usize, from: usize, n: usize) -> R<Option<(String, bool)>> {
        let m = self.m;
        let (i, o) = (m.order(from, b), m.order(b, n));
        if !matches!((i, o), (1, 2) | (2, 1)) || m.in_ring(b) || m.atoms[b].q != 0 || m.atoms[b].iso.is_some() {
            return Ok(None);
        }
        let other = if o == 2 { n } else { from };
        if m.ez.contains_key(&key(b, other)) || m.el(b) == m.el(other) || !matches!(m.el(other), "C" | "N") {
            return no();
        }
        let side: Vec<(usize, u8)> = m.others(b, from).into_iter().filter(|x| x.0 != n).collect();
        match (m.el(b), &side[..]) {
            ("N", []) => Ok(Some(("azanylylidene".into(), false))),
            ("C", []) => Ok(Some(("methanylylidene".into(), false))),
            ("C", &[(x, 1)]) if m.is_c(x) || m.adj[x].len() == 1 && matches!(m.el(x), "F" | "Cl" | "Br" | "I") => {
                let s = self.sub(x, b, 1, None)?;
                Ok(Some(match s.text.as_str() {
                    "methyl" => ("ethan-1-yl-1-ylidene".into(), false),
                    "ethyl" => ("propan-1-yl-1-ylidene".into(), false),
                    _ => (format!("{}methanylylidene", Prefixes::new(vec![(At::None, s)]).text(false)), true),
                }))
            }
            _ => no(),
        }
    }

    /// つなぐ基の鎖に入れる炭素。
    fn link_c(&self, a: usize, used: &BTreeSet<usize>) -> bool {
        // (`butane-2,3-diylidene`: 外側の N との C=N は使ったあとなのでアシルに数えない)
        let ylidene = || self.m.adj[a].iter().any(|x| x.1 == 2 && self.m.el(x.0) == "N" && used.contains(&x.0));
        self.chain_c(a) && (!self.m.is_acyl_c(a) || ylidene()) && !used.contains(&a)
    }

    /// すべての端が集まる中心の基。まだなら None。
    fn centre(&self, used: &BTreeSet<usize>, ends: &[(usize, usize)]) -> R<Option<Linker>> {
        let m = self.m;
        let c = ends[0].0;
        let show = |t: (String, bool)| Ok(Some(Linker { text: t.0, sub: t.1 }));
        if let Some(s) = m.sys_of[c] {
            if ends.iter().any(|e| m.sys_of[e.0] != Some(s)) {
                return Ok(None);
            }
            return show(self.poly(Skel::Ring(s), ends, false)?);
        }
        if ends.iter().any(|e| m.in_ring(e.0)) {
            return Ok(None);
        }
        if let [(x, p), (y, q)] = *ends {
            // `(3,6,9,12-tetraoxatetradecane-1,14-diyl)bis(oxy)`
            let mut own: HashSet<usize> = used.iter().copied().collect();
            own.extend([p, q]);
            if x != y && self.link_c(x, used) && self.link_c(y, used) {
                let v = self.a_chains(&[x], &own, &HashSet::new(), &|c| (c.last() == Some(&y)).then_some(0));
                if let Some(c) = v.into_iter().next() {
                    // `3,6,…-1,14-diylbis(oxy)` とは続けない
                    return show((self.poly(Skel::Chain(c), ends, false)?.0, true));
                }
            }
        }
        if ends.iter().all(|e| self.link_c(e.0, used)) {
            return match self.chain_group(used, ends, false) {
                Ok(t) => show(t.0),
                Err(_) => Ok(None),
            };
        }
        if ends.iter().all(|e| e.0 == c) {
            let out: Vec<usize> = ends.iter().map(|e| e.1).collect();
            return show(self.atom_group(c, &out)?);
        }
        let &[(x, p), (y, q)] = ends else { return Ok(None) };
        // `butanedioyl`, `oxalyl`
        if m.is_acyl_c(x) && m.is_acyl_c(y) && x != y {
            return self.dioyl(used, (x, p), (y, q));
        }
        if m.el(x) != m.el(y) || m.atoms[x].q != 0 || m.atoms[y].q != 0 {
            return Ok(None);
        }
        if matches!(m.el(x), "Si" | "Ge" | "Sn") || matches!(m.el(x), "P" | "As" | "Sb" | "Bi") && m.order(x, y) != 2 {
            return Ok(self.silicon_link((x, p), (y, q))?.map(|t| Linker { text: t, sub: true }));
        }
        let lone = |a: usize| m.adj[a].len() == 2 && m.atoms[a].iso.is_none();
        let o = m.order(x, y);
        if (m.order(p, x), m.order(q, y), o, m.el(x)) == (2, 2, 1, "N") && lone(x) && lone(y) {
            return show(("hydrazinediylidene".into(), false));
        }
        if m.order(p, x) != 1 || m.order(q, y) != 1 {
            return Ok(None);
        }
        let t = match m.el(x) {
            "O" if o == 1 => "peroxy".to_string(),
            "N" if o == 2 && lone(x) && lone(y) => match m.ez.get(&key(x, y)) {
                Some(z) => format!("({z})-diazenediyl"),
                None => "diazenediyl".into(),
            },
            "N" if o == 1 && lone(x) && lone(y) => "hydrazine-1,2-diyl".into(),
            // `4,4'-diarsenediyldiphenol` (P-31.1.4.2)
            "P" | "As" | "Sb" if o == 2 && lone(x) && lone(y) => {
                let z = m.ez.get(&key(x, y)).map(|z| format!("({z})-")).unwrap_or_default();
                let w = match m.el(x) {
                    "P" => "diphosphenediyl",
                    "As" => "diarsenediyl",
                    _ => "distibenediyl",
                };
                format!("{z}{w}")
            }
            "S" | "Se" | "Te" => {
                let mut path = vec![x];
                while *path.last().unwrap() != y {
                    let l = *path.last().unwrap();
                    let prev = if path.len() > 1 { path[path.len() - 2] } else { p };
                    match m.others(l, prev)[..] {
                        [(z, 1)] if m.el(z) == m.el(x) && !m.in_ring(z) && path.len() < 12 => path.push(z),
                        _ => return Ok(None),
                    }
                }
                if !path.iter().all(|&a| lone(a)) {
                    return Ok(None);
                }
                format!("{}{}diyl", di(path.len()), match m.el(x) {
                    "S" => "sulfane",
                    "Se" => "selane",
                    _ => "tellane",
                })
            }
            _ => return Ok(None),
        };
        show((t, false))
    }

    /// `1,1,3,3-tetramethyldisiloxane-1,3-diyl`, `1,1,2,2-tetramethyldisilane-1,2-diyl`。
    fn silicon_link(&self, (x, p): (usize, usize), (y, q): (usize, usize)) -> R<Option<String>> {
        let m = self.m;
        let el = m.el(x);
        let ok = |a: usize| m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && m.atoms[a].rs.is_none() && !m.in_ring(a) && m.lambda(a).is_none() && m.adj[a].iter().all(|b| b.1 == 1);
        let mut path = vec![x];
        while path[path.len() - 1] != y {
            let l = path[path.len() - 1];
            // 次の原子: Si-Si の鎖か、Si-O-Si の鎖
            let next: Vec<usize> = m.adj[l].iter().map(|b| b.0).filter(|&b| !path.contains(&b) && b != p && b != q).filter(|&b| {
                let bridge = m.el(l) == el && m.el(b) == "O" && m.adj[b].len() == 2 && m.el(m.others(b, l)[0].0) == el;
                m.el(b) == el || bridge && (path.len() < 2 || m.el(path[1]) == "O")
            }).collect();
            let &[b] = &next[..] else { return Ok(None) };
            if !ok(b) || path.len() > 40 {
                return Ok(None);
            }
            path.push(b);
        }
        let oxa = m.el(path[1.min(path.len() - 1)]) == "O";
        if path.len() < 2 || !ok(x) || oxa && !path.iter().skip(1).step_by(2).all(|&a| m.el(a) == "O") || !oxa && path.iter().any(|&a| m.el(a) != el) {
            return Ok(None);
        }
        let mut l = Vec::new();
        for (i, &a) in path.iter().enumerate() {
            for &(b, o) in m.adj[a].iter().filter(|b| b.0 != p && b.0 != q && !path.contains(&b.0)) {
                l.push((At::Loc(Loc::num(i + 1)), self.sub(b, a, o, None)?));
            }
        }
        let root = match (el, oxa) {
            ("Si", true) => "siloxane",
            ("Ge", true) => "germoxane",
            (_, true) => "stannoxane",
            ("Si", _) => "silane",
            ("Ge", _) => "germane",
            ("P", _) => "phosphane",
            ("As", _) => "arsane",
            ("Sb", _) => "stibane",
            ("Bi", _) => "bismuthane",
            _ => "stannane",
        };
        let n = if oxa { path.len() / 2 + 1 } else { path.len() };
        Ok(Some(format!("{}{}{root}-1,{}-diyl", Prefixes::new(l).text(false), di(n), path.len())))
    }

    fn dioyl(&self, used: &BTreeSet<usize>, x: (usize, usize), y: (usize, usize)) -> R<Option<Linker>> {
        let m = self.m;
        let oxo = |c: usize| m.adj[c].iter().find(|e| e.1 == 2 && m.el(e.0) == "O" && m.atoms[e.0].iso.is_none()).map(|e| e.0);
        let (Some(ox), Some(oy)) = (oxo(x.0), oxo(y.0)) else { return Ok(None) };
        let paths = self.chain_paths(x.0, &|v| v == y.0 || self.link_c(v, used));
        let Some(p) = paths.into_iter().find(|p| p.last() == Some(&y.0) && p.len() > 1) else { return Ok(None) };
        let core = HashSet::from([ox, oy, x.1, y.1]);
        let skel = Skel::Chain(p.clone());
        let j = Job { skel: &skel, anchors: vec![x.0, y.0], end: End::Term("oyl".into()), core, from: None, extra: vec![], ez: vec![], iso: String::new() };
        let b = self.build(&j)?;
        Ok(Some(if b.text == "ethanedioyl" { Linker { text: "oxalyl".into(), sub: false } } else { Linker { sub: !b.plain(), text: b.text } }))
    }

    /// 1 原子の多価の基: `oxy`, `methylazanediyl`, `carbonyl`, `sulfonyl`, `nitrilo`。
    fn atom_group(&self, a: usize, out: &[usize]) -> R<(String, bool)> {
        let m = self.m;
        let at = &m.atoms[a];
        if at.q != 0 || at.iso.is_some() || at.rs.is_some() {
            return no();
        }
        let rest: Vec<(usize, u8)> = m.adj[a].iter().copied().filter(|x| !out.contains(&x.0)).collect();
        let oxo = rest.iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.atoms[x.0].iso.is_none()).count();
        let side: Vec<(usize, u8)> = rest.iter().copied().filter(|x| !(x.1 == 2 && m.el(x.0) == "O")).collect();
        let k = out.len();
        let many = |stem: &str| -> R<String> {
            Ok(format!("{stem}{}", match k {
                2 => "diyl",
                3 => "triyl",
                4 => "tetrayl",
                _ => return no(),
            }))
        };
        if out.iter().any(|&b| m.order(a, b) != 1) {
            return no();
        }
        let std = m.lambda(a).is_none();
        let word: String = match (m.el(a), oxo) {
            ("C", 1) if rest.len() == 1 => "carbonyl".into(),
            ("C", 0) if k == 2 && !self.opt.full && matches!(rest[..], [(x, 2)] if m.el(x) == "S" && m.adj[x].len() == 1 && m.atoms[x].q == 0 && m.atoms[x].iso.is_none()) => return Ok(("carbonothioyl".into(), false)),
            ("O", 0) => "oxy".into(),
            ("S", 0) if std && rest.is_empty() => "sulfanediyl".into(),
            ("Se", 0) if std && rest.is_empty() => "selanediyl".into(),
            ("S", 1) if rest.len() == 1 && k == 2 => "sulfinyl".into(),
            ("S", 2) if rest.len() == 2 && k == 2 => "sulfonyl".into(),
            ("N", 0) if k == 3 => "nitrilo".into(),
            ("N", 0) if k == 2 => "azanediyl".into(),
            ("P", 0) if std => many("phosphane")?,
            ("As", 0) if std => many("arsane")?,
            ("B", 0) if std => many("borane")?,
            ("Si", 0) if std => many("silane")?,
            // `dibutylstannanediyl didodecanoate`, `phenyl-lambda3-iodanediyl diacetate`
            ("Ge", 0) if std => many("germane")?,
            ("Sn", 0) if std => many("stannane")?,
            ("Pb", 0) if std => many("plumbane")?,
            ("Sb", 0) if std => many("stibane")?,
            ("Bi", 0) if std => many("bismuthane")?,
            ("I", 0) if m.lambda(a) == Some(3) => many("lambda3-iodane")?,
            ("P", 1) if at.h == 0 => "phosphoryl".into(),
            ("As", 1) if at.h == 0 && !self.opt.full => "arsoryl".into(),
            ("Sb", 1) if at.h == 0 && !self.opt.full => "stiboryl".into(),
            _ => return no(),
        };
        if side.iter().any(|x| x.1 != 1) {
            return no();
        }
        let l = side.iter().map(|&(b, o)| Ok((At::None, self.sub(b, a, o, None)?))).collect::<R<Vec<_>>>()?;
        Ok(if l.is_empty() { (word, false) } else { (format!("{}{}{word}", Prefixes::new(l).text(false), if word.starts_with("lambda") { "-" } else { "" }), true) })
    }

    /// 炭素の鎖の多価の基と、その骨格の原子。`dir`: 端は (外, 内) の 2 つで、内側を先に書く。
    fn chain_group(&self, used: &BTreeSet<usize>, ends: &[(usize, usize)], dir: bool) -> R<((String, bool), Vec<usize>)> {
        let m = self.m;
        let at: Vec<usize> = ends.iter().map(|e| e.0).collect();
        let core: HashSet<usize> = ends.iter().map(|e| e.1).collect();
        let ok = |v: usize| self.link_c(v, used) && !core.contains(&v);
        // 端の原子の属する炭素の木
        let tree: Vec<usize> = self.chain_paths(at[0], &ok).into_iter().map(|p| *p.last().unwrap()).collect();
        if at.iter().any(|a| !tree.contains(a)) || tree.len() > 60 {
            return no();
        }
        let mut paths: Vec<Vec<usize>> = tree.iter().flat_map(|&s| self.chain_paths(s, &ok)).filter(|p| p[0] <= *p.last().unwrap() && at.iter().all(|a| p.contains(a))).collect();
        let k = |p: &Vec<usize>| {
            let (u, d) = self.unsat(p);
            (p.len(), u, d, std::cmp::Reverse(self.chain_locs(p, &at)), self.n_subs(p, &core, None))
        };
        let best = paths.iter().map(k).max();
        paths.retain(|p| Some(k(p)) == best);
        let mut v: Vec<((String, bool), Vec<usize>)> = Vec::new();
        for p in paths.into_iter().take(12) {
            // 多重結合で外へつながる端は書かない
            v.push((self.poly(Skel::Chain(p.clone()), ends, dir)?, p));
        }
        v.into_iter().min().ok_or_else(|| NameError::Unsupported("multiplicative name".into())).map(|(t, p)| {
            // 骨格に付く置換基も使ったことにする
            let mut all = p.clone();
            for &a in &p {
                for &(b, _) in &m.adj[a] {
                    if !p.contains(&b) && !core.contains(&b) {
                        all.push(b);
                    }
                }
            }
            (t, all)
        })
    }

    /// 1 つの骨格の上の多価の基: `ethane-1,2-diyl`, `1,4-phenylene`, `methylene`。
    fn poly(&self, skel: Skel, ends: &[(usize, usize)], dir: bool) -> R<(String, bool)> {
        let m = self.m;
        // `butane-2,3-diylidene`: 中心の鎖だけ
        let order = m.order(ends[0].0, ends[0].1);
        if ends.iter().any(|&(a, b)| m.order(a, b) != order || order == 2 && m.ez.contains_key(&key(a, b))) || order != 1 && (order != 2 || dir || ends.len() != 2 || !matches!(skel, Skel::Chain(_))) {
            return no();
        }
        let yl = if order == 2 { "ylidene" } else { "yl" };
        let k = ends.len();
        if dir && k > 2 {
            // 最後の端が中心の側。外側の端の位置を低く (`pyridazine-5,3,4-triyl`)
            let mut best: Option<(Vec<Loc>, String, bool)> = None;
            for (i, _) in ends[..k - 1].iter().enumerate() {
                self.low.set(Some(ends[i].0));
                let anchors: Vec<usize> = ends.iter().map(|e| e.0).collect();
                let j = Job { skel: &skel, anchors, end: End::On(yl.into()), core: ends.iter().map(|e| e.1).collect(), from: None, extra: vec![], ez: vec![], iso: String::new() };
                let b = self.build(&j)?;
                let mut outer: Vec<Loc> = ends[..k - 1].iter().map(|e| b.num[&e.0].clone()).collect();
                outer.sort();
                let inner = b.num[&ends[k - 1].0].clone();
                let mut all = [&outer[..], &[inner.clone()]].concat();
                all.sort();
                let tail = mult_suffix(k, yl);
                let Some(head) = b.text.strip_suffix(&format!("-{}-{tail}", join(&all))) else { return no() };
                let text = format!("{head}-{}-{tail}", join(&[&[inner], &outer[..]].concat()));
                if best.as_ref().is_none_or(|x| outer < x.0) {
                    best = Some((outer, text, !b.plain()));
                }
            }
            return best.map(|b| (b.1, b.2)).map_or_else(no, Ok);
        }
        self.low.set(dir.then_some(ends[0].0));
        let anchors: Vec<usize> = ends.iter().map(|e| e.0).collect();
        let j = Job { skel: &skel, anchors: anchors.clone(), end: End::On(yl.into()), core: ends.iter().map(|e| e.1).collect(), from: None, extra: vec![], ez: vec![], iso: String::new() };
        let b = self.build(&j)?;
        let sub = !b.plain();
        let mut t = b.text;
        let tail = mult_suffix(k, yl);
        let mut locs: Vec<Loc> = anchors.iter().map(|a| b.num[a].clone()).collect();
        if let Skel::Chain(p) = &skel {
            if p.len() == 1 {
                if let Some(h) = t.strip_suffix("methanediyl") {
                    t = format!("{h}methylene");
                }
                return Ok((t, sub));
            }
        }
        locs.sort();
        let sorted = join(&locs);
        if dir {
            locs = vec![b.num[&anchors[1]].clone(), b.num[&anchors[0]].clone()];
        }
        let end = format!("-{sorted}-{tail}");
        let Some(head) = t.strip_suffix(&end) else {
            // `methylene` 以外でロカントのないもの
            return if dir { no() } else { Ok((t, sub)) };
        };
        let shown = join(&locs);
        let six = matches!(skel, Skel::Ring(s) if m.systems[s].len() == 6);
        Ok(match head.strip_suffix("benzene").filter(|_| k == 2 && six) {
            Some(h) => {
                let mut x = h.to_string();
                glue(&mut x, &format!("{shown}-phenylene"));
                (x, sub)
            }
            None if order == 2 && head == "ethane" => ("ethanediylidene".into(), false),
            None => (format!("{head}-{shown}-{tail}"), sub),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::primes;

    #[test]
    fn primes_of_the_unit_itself() {
        for (t, n) in [
            ("[1,1'-biphenyl]-4-carboxylic acid", 1),
            ("N,N-dimethyl[1,1'-biphenyl]-4-amine", 1),
            ("[1,1':4',1''-terphenyl]-4-ol", 2),
            ("3H-spiro[[2]benzofuran-1,4'-piperidine]", 1),
            ("9,9'-spirobi[fluorene]", 1),
            ("1-[4'-propyl-6-(trifluoromethyl)[1,1'-biphenyl]-3-yl]-1H-pyrazole", 0),
            ("1-[2'-tert-butyl-9,9'-spirobi[fluoren]-3'-yl]-1H-benzimidazole", 0),
            ("1-([1,1'-biphenyl]-4-yl)-1H-pyrazole", 0),
            ("thieno[2',3':4,5]pyrrolo[1,2-a]pyrazine", 0),
            ("benzene-1-sulfonic acid", 0),
        ] {
            assert_eq!(primes(t), n, "{t}");
        }
    }
}
