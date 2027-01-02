//! アルジトールとその分子内エーテル (`1,5-anhydro-2,3-dideoxy-3-[(X)amino]-4-O-Y-D-threo-pentitol`,
//! `1,4:3,6-dianhydro-2-deoxy-2-(X-amino)-D-glucitol`, `(1S)-1,5-anhydro-1-C-aryl-D-glucitol`)。
//!
//! 鎖をアルカンの置換体の系統名 (`1,2-dihydroxy-3-[(X)amino]-4-[(Y)oxy]pentane`) にして読み、立体は Fischer 投影の左右を
//! 空間配置で置き、最後に `anhydro` の 2 つの OH を 1 つの O にまとめる。

use crate::AfterLast;
use crate::structure::{Component, StereoDescriptor, StereoMode};
use crate::ParseResult;

/// 名前, 炭素数, D 体の OH の向き, デオキシの位置
const PARENTS: &[(&str, usize, &str, &[usize])] = &[
    ("ribitol", 5, "RRR", &[]),
    ("arabinitol", 5, "LRR", &[]),
    ("arabitol", 5, "LRR", &[]),
    ("xylitol", 5, "RLR", &[]),
    ("lyxitol", 5, "LLR", &[]),
    ("allitol", 6, "RRRR", &[]),
    ("altritol", 6, "LRRR", &[]),
    ("glucitol", 6, "RLRR", &[]),
    ("sorbitol", 6, "RLRR", &[]),
    ("mannitol", 6, "LLRR", &[]),
    ("gulitol", 6, "RRLR", &[]),
    ("iditol", 6, "LRLR", &[]),
    ("galactitol", 6, "RLLR", &[]),
    ("talitol", 6, "LLLR", &[]),
    ("rhamnitol", 6, "LLRR", &[6]),
    ("fucitol", 6, "RLLR", &[6]),
];

const STEMS: &[(&str, usize, &str)] = &[("tetritol", 4, "butane"), ("pentitol", 5, "pentane"), ("hexitol", 6, "hexane"), ("heptitol", 7, "heptane"), ("octitol", 8, "octane"), ("nonitol", 9, "nonane")];

const CONFIGS: &[(&str, &str)] = &[
    ("glycero", "R"), ("erythro", "RR"), ("threo", "LR"), ("ribo", "RRR"), ("arabino", "LRR"), ("xylo", "RLR"), ("lyxo", "LLR"),
    ("allo", "RRRR"), ("altro", "LRRR"), ("gluco", "RLRR"), ("manno", "LLRR"), ("gulo", "RRLR"), ("ido", "LRLR"), ("galacto", "RLLR"), ("talo", "LLLR"),
];

const MULT: &[&str] = &["", "", "di", "tri", "tetra", "penta", "hexa", "hepta"];
const MULT2: &[&str] = &["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis"];

fn flip(cfg: &str, abs: char) -> Vec<bool> {
    cfg.chars().map(|c| (c == 'R') == (abs == 'D')).collect()
}

/// 頭の位置番号 `2,3-` / `1,4:3,6-` と残り
fn locants(s: &str) -> Option<(Vec<usize>, &str)> {
    let n = s.bytes().take_while(|c| c.is_ascii_digit() || matches!(c, b',' | b':')).count();
    let rest = s[n..].strip_prefix('-')?;
    let v = s[..n].split([',', ':']).map(|x| x.parse().ok()).collect::<Option<Vec<usize>>>()?;
    Some((v, rest))
}

/// 末尾の `D-threo-pentitol`, `L-glycero-D-manno-heptitol`, `D-glucitol`: (接頭語の部分, 炭素数, 中心の向き, 完全な配置か, デオキシ)
#[allow(clippy::type_complexity)]
fn tail(name: &str) -> Option<(&str, usize, Vec<bool>, bool, &'static [usize], Option<usize>)> {
    let take_abs = |s: &str| -> Option<(usize, char)> {
        let c = s.chars().last()?;
        let k = s.len() - 1;
        (matches!(c, 'D' | 'L') && (k == 0 || s[..k].ends_with(['-', ')']))).then_some((k, c))
    };
    for &(p, n, cfg, deoxy) in PARENTS {
        if let Some(h) = name.strip_suffix(p) {
            let (k, abs) = take_abs(h.strip_suffix('-')?)?;
            return Some((&h[..k], n, flip(cfg, abs), true, deoxy, None));
        }
    }
    let (mut h, n, ene) = match STEMS.iter().find(|s| name.ends_with(s.0)) {
        Some((stem, n, _)) => (&name[..name.len() - stem.len()], *n, None),
        // `D-arabino-hex-1-enitol`
        None => {
            let (x, k) = name.strip_suffix("-enitol")?.rsplit_once('-')?;
            let (stem, n, _) = STEMS.iter().find(|s| x.ends_with(&s.0[..s.0.len() - 4]))?;
            let k: usize = k.parse().ok().filter(|k| (1..*n).contains(k))?;
            (&x[..x.len() + 4 - stem.len()], *n, Some(k))
        }
    };
    let mut side = Vec::new();
    // 後ろに書いた接頭語ほど C1 に近い
    // (`D-arabinohexitol` とつなげて書くこともある)
    while let Some((c, cfg)) = h.strip_suffix('-').or(side.is_empty().then_some(h)).and_then(|x| CONFIGS.iter().find(|c| x.ends_with(c.0) && x[..x.len() - c.0.len()].ends_with('-'))) {
        let h1 = h.strip_suffix('-').unwrap_or(h);
        let x = &h1[..h1.len() - 1 - c.len()];
        let (k, abs) = take_abs(x)?;
        side.extend(flip(cfg, abs));
        h = &x[..k];
    }
    (!side.is_empty()).then_some((h, n, side, false, &[], ene))
}

/// 接頭語 1 つの本体の終わり: 括弧の外の `-` で、次が位置番号の始まり (`-2-yl` は除く)
fn body_end(s: &str) -> usize {
    let mut depth = 0i32;
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            '-' if depth == 0 => {
                if locants(&s[i + 1..]).is_some_and(|(_, r)| !r.starts_with("yl") && !r.starts_with("oxy")) && !s[..i].ends_with(|c: char| c.is_ascii_digit()) {
                    return i;
                }
            }
            _ => {}
        }
    }
    s.len()
}

/// 全体が 1 組の括弧で囲まれているか
fn wrapped(s: &str) -> bool {
    let mut depth = 0i32;
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return i + 1 == s.len();
                }
            }
            _ if depth == 0 => return false,
            _ => {}
        }
    }
    false
}

/// 大文字で始まる語を小文字に (`1,5-Anhydro-…-D-Glucitol`)。`D-`, `O-`, `N-` のような 1 文字は残す
pub(crate) fn lower_words(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = s.to_string();
    for i in 0..b.len() {
        if b[i].is_ascii_uppercase() && b.get(i + 1).is_some_and(u8::is_ascii_lowercase) && (i == 0 || !b[i - 1].is_ascii_alphabetic()) {
            out.replace_range(i..i + 1, &(b[i].to_ascii_lowercase() as char).to_string());
        }
    }
    out
}

/// 名前全体: 大文字の語、CAS の倒置 (`D-Glucitol, 1,5-anhydro-1-C-[…]-, (1S)-`)、塩の語をほどいて読む
pub(crate) fn parse_alditol(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || !(name.contains("itol") || name.contains("ITOL")) || !["nhydro", "eoxy", "-O-"].iter().any(|x| name.contains(x)) {
        return None;
    }
    let mut t = lower_words(name).replace("-d-", "-D-").replace("-l-", "-L-").replace("desoxy", "deoxy");
    if let Some(r) = t.strip_prefix("d-").map(|r| format!("D-{r}")).or_else(|| t.strip_prefix("l-").map(|r| format!("L-{r}"))) {
        t = r;
    }
    const SALTS: &[(&str, &str, u32)] = &[("hydrochloride", "hydrogen chloride", 1), ("dihydrochloride", "hydrogen chloride", 2), ("formate", "formic acid", 1), ("trifluoroacetate", "trifluoroacetic acid", 1)];
    let mut salt = None;
    let mut all: Option<(usize, String)> = None;
    if let Some((h, w)) = t.rsplit_once(' ').filter(|(h, _)| h.ends_with("itol")) {
        // (塩を作る N があるときだけ。`formate` はエステルとも読める)
        salt = Some(*SALTS.iter().find(|s| s.0 == w && (h.contains("amin") || h.contains("azol") || h.contains("idin")))?);
        t = h.to_string();
    }
    if let Some((head, rest)) = t.split_once(", ").filter(|(h, _)| h.ends_with("itol")) {
        // `…-, 4,6-diacetate`: 番号のあるエステル
        let mut acyls = String::new();
        let mut rest = rest;
        if let Some((b, e)) = rest.rsplit_once("-, ").filter(|(_, e)| e.starts_with(|c: char| c.is_ascii_digit())) {
            let (l, g) = locants(e)?;
            let m = MULT.get(l.len())?;
            let g = g.strip_prefix(m).filter(|g| !g.starts_with('(') || l.len() == 1).or_else(|| g.strip_prefix(MULT2.get(l.len())?))?;
            let g = g.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(g);
            let g = g.strip_suffix("ate").filter(|g| ["acet", "o", "sulfon", "carbam"].iter().any(|x| g.ends_with(x)))?;
            acyls = format!("{}-{m}-O-({g}yl)-", &e[..e.len() - locants(e)?.1.len() - 1]).replace("--O", "-O");
            rest = &rest[..b.len() + 1];
        } else if let Some((b, e)) = rest.rsplit_once("-, ").filter(|(_, e)| e.ends_with("ate") && !e.contains([' ', '-'])) {
            // `…-, tetraacetate`: 残りの OH 全部
            let k = (2..MULT.len()).rev().find(|&k| e.starts_with(MULT[k]))?;
            let g = e[MULT[k].len()..].strip_suffix("ate").filter(|g| ["acet", "o", "sulfon"].iter().any(|x| g.ends_with(x)))?;
            all = Some((k, format!("({g}yl)")));
            rest = &rest[..b.len() + 1];
        }
        let rest = &format!("{acyls}{rest}");
        let (body, st) = match rest.rsplit_once(", (") {
            Some((b, s)) => (b, format!("({}-", s.strip_suffix('-')?)),
            None => (rest.as_str(), String::new()),
        };
        t = format!("{st}{}-{head}", body.strip_suffix('-')?);
    }
    let mut r = one(&t, all)?;
    if let Some((_, acid, m)) = salt {
        let mut a = crate::parse(acid).ok()?.structure.components;
        a.first_mut()?.count = m;
        r.structure.components.append(&mut a);
    }
    r.name = name.to_string();
    Some(r)
}

/// `anhydro` を持つ環状の糖 (`1,6-anhydro-2-O-benzyl-beta-D-glucopyranose`): その 2 つの OH に目印を付けた名前を読み、
/// 目印の O どうしをまとめる
pub(crate) fn parse_anhydro_sugar(name: &str) -> Option<ParseResult> {
    const MARKS: &[(&str, &str)] = &[("germyl", "Ge"), ("stannyl", "Sn")];
    let i = name.find("anhydro").or_else(|| name.find("Anhydro"))?;
    if !name.is_ascii() || !["anos", "ulos"].iter().any(|x| name.contains(x)) || name[i + 7..].to_lowercase().contains("anhydro") {
        return None;
    }
    let h = &name[..i];
    let h1 = h.strip_suffix("di").or_else(|| h.strip_suffix("Di")).unwrap_or(h).strip_suffix('-')?;
    let start = h1.after_last(|c: char| !c.is_ascii_digit() && !matches!(c, ',' | ':'));
    let pairs: Vec<&str> = h1[start..].split(':').collect();
    if pairs.len() > MARKS.len() || (pairs.len() == 2) != (h1.len() + 1 != h.len()) {
        return None;
    }
    let mut marked = Vec::new();
    for (p, m) in pairs.iter().zip(MARKS) {
        if locants(&format!("{p}-")).is_none_or(|(l, _)| l.len() != 2 || l[0] == l[1]) {
            return None;
        }
        marked.push(format!("{p}-di-O-{}", m.0));
    }
    let text = format!("{}{}{}", &name[..start], marked.join("-"), &name[i + 7..]);
    let mut r = crate::parse(&text).ok()?;
    let smiles = r.to_smiles().ok()?;
    if smiles.contains(['/', '\\']) {
        return None;
    }
    // 環の番号を `%n;` に
    let mut t = String::new();
    let mut it = smiles.chars().peekable();
    let mut inside = false;
    while let Some(c) = it.next() {
        match c {
            '[' => inside = true,
            ']' => inside = false,
            _ => {}
        }
        if inside || !(c.is_ascii_digit() || c == '%') {
            t.push(c);
        } else if c == '%' {
            t.push('%');
            t.push(it.next()?);
            t.push(it.next()?);
            t.push(';');
        } else {
            t.push_str(&format!("%{c};"));
        }
    }
    let mut comps = crate::condensed::read_smiles(&t.replace("[GeH3]", "[Ge]").replace("[SnH3]", "[Sn]"))?;
    for m in &MARKS[..pairs.len()] {
        let c = comps.iter_mut().find(|c| c.atoms.iter().any(|a| a.element == m.1))?;
        let marks: Vec<usize> = (0..c.atoms.len()).filter(|&i| c.atoms[i].element == m.1).collect();
        let on: Vec<usize> = marks.iter().map(|&g| c.bonds.iter().find_map(|b| if b.a == g { Some(b.b) } else if b.b == g { Some(b.a) } else { None })).collect::<Option<_>>()?;
        if on.len() != 2 || on.iter().any(|&o| c.atoms[o].element != "O") {
            return None;
        }
        c.bonds.retain(|b| !marks.contains(&b.a) && !marks.contains(&b.b));
        join_oxygens(c, on[0], on[1]);
        let mut gone = [marks[0], marks[1], on[1]];
        gone.sort_unstable();
        for &g in gone.iter().rev() {
            remove_atom(c, g);
        }
    }
    r.structure.components = comps;
    r.name = name.to_string();
    r.warnings.clear();
    Some(r)
}

/// `ob` の結合を `oa` に移す
fn join_oxygens(c: &mut Component, oa: usize, ob: usize) {
    c.atoms[oa].hydrogens = 0;
    for bond in &mut c.bonds {
        if bond.a == ob {
            bond.a = oa;
        }
        if bond.b == ob {
            bond.b = oa;
        }
    }
    for d in &mut c.stereo {
        if let StereoDescriptor::Spatial { nbrs, .. } = d {
            for x in nbrs.iter_mut().filter(|x| **x == Some(ob)) {
                *x = Some(oa);
            }
        }
    }
}

fn one(name: &str, all: Option<(usize, String)>) -> Option<ParseResult> {
    if !(name.contains("deoxy") || name.contains("anhydro") || name.contains("-O-")) {
        return None;
    }
    build_with(name, all)
}

/// 置換基のないアルジトールも受ける (アルドン酸の骨格)
pub(crate) fn build(name: &str) -> Option<ParseResult> {
    build_with(name, None)
}

fn build_with(name: &str, all: Option<(usize, String)>) -> Option<ParseResult> {
    if !name.ends_with("itol") || name.contains(' ') {
        return None;
    }
    let (mut t, n, side, full, own_deoxy, ene) = tail(name)?;
    // 炭素の立体の記述子 `(1S)-`
    let mut cips: Vec<(usize, char)> = Vec::new();
    if let Some(r) = t.strip_prefix('(').and_then(|r| r.split_once(")-")).filter(|(d, _)| d.ends_with(['R', 'S']) && d.starts_with(|c: char| c.is_ascii_digit())) {
        for d in r.0.split(',') {
            let c = d.chars().last().filter(|c| matches!(c, 'R' | 'S'))?;
            cips.push((d[..d.len() - 1].parse().ok()?, c));
        }
        t = r.1;
    }
    // 接頭語
    let mut anhydro: Vec<(usize, usize)> = Vec::new();
    let mut deoxy: Vec<usize> = own_deoxy.to_vec();
    let mut on_o: Vec<(usize, String)> = Vec::new();
    let mut on_c: Vec<(usize, String)> = Vec::new();
    let mut instead: Vec<(usize, String)> = Vec::new();
    let mut thio: Vec<usize> = Vec::new();
    while !t.is_empty() {
        let (locs, r) = locants(t)?;
        let e = body_end(r);
        let body = r[..e].strip_suffix('-').filter(|_| e == r.len()).unwrap_or(&r[..e]);
        t = r[e..].strip_prefix('-').unwrap_or("");
        if locs.iter().any(|&p| p < 1 || p > n) {
            return None;
        }
        let k = locs.len();
        let mult = |s: &str, m: &[&str], w: &str| m.get(if w == "anhydro" { k / 2 } else { k }).is_some_and(|m| s.strip_prefix(m) == Some(w));
        if body.ends_with("anhydro") {
            if k % 2 != 0 || !mult(body, MULT, "anhydro") {
                return None;
            }
            anhydro.extend(locs.chunks(2).map(|c| (c[0], c[1])));
        } else if body.ends_with("thio") && mult(body, MULT, "thio") {
            thio.extend(locs);
        } else if body.ends_with("deoxy") && !body.contains(['(', '[', '{']) {
            if !mult(body, MULT, "deoxy") {
                return None;
            }
            deoxy.extend(locs);
        } else {
            let mut b = body;
            for m in [MULT, MULT2] {
                let m = m.get(k)?;
                if let Some(x) = b.strip_prefix(m).filter(|_| k > 1) {
                    b = x.strip_prefix('-').unwrap_or(x);
                    break;
                }
            }
            if k > 1 && b == body {
                return None;
            }
            let (list, g) = if let Some(g) = b.strip_prefix("O-") {
                (&mut on_o, g)
            } else if let Some(g) = b.strip_prefix("C-") {
                (&mut on_c, g)
            } else {
                (&mut instead, b)
            };
            if g.is_empty() {
                return None;
            }
            list.extend(locs.iter().map(|&p| (p, g.to_string())));
        }
    }
    let once = |v: &[usize]| {
        let mut v = v.to_vec();
        v.sort_unstable();
        v.windows(2).all(|w| w[0] != w[1])
    };
    // `-1-thio-` は環の O の代わりの S だけ
    if thio.iter().any(|p| anhydro.iter().filter(|a| a.0 == *p || a.1 == *p).count() != 1) {
        return None;
    }
    if let Some((k, g)) = all {
        let free: Vec<usize> = (1..=n).filter(|p| !deoxy.contains(p) && !on_o.iter().any(|x| x.0 == *p) && !anhydro.iter().any(|a| a.0 == *p || a.1 == *p)).collect();
        if free.len() != k {
            return None;
        }
        on_o.extend(free.into_iter().map(|p| (p, g.clone())));
    }
    let ring: Vec<usize> = anhydro.iter().flat_map(|a| [a.0, a.1]).collect();
    let oxy: Vec<usize> = on_o.iter().map(|x| x.0).chain(ring.iter().copied()).chain(deoxy.iter().copied()).collect();
    // 1 つの O は 1 度だけ使う。OH に代わる基はデオキシの位置だけ (1-C- は書き方の省略がある)
    if !once(&oxy) || !once(&on_c.iter().map(|x| x.0).collect::<Vec<_>>()) || !once(&instead.iter().map(|x| x.0).collect::<Vec<_>>()) {
        return None;
    }
    let mut extra_c = Vec::new();
    instead.retain(|(p, g)| {
        let ok = deoxy.contains(p);
        if !ok {
            extra_c.push((*p, g.clone()));
        }
        ok
    });
    // `(1S)-1,5-anhydro-1-aryl-D-glucitol`: C1 の記述子があるときだけ 1-C- とみなす
    if extra_c.iter().any(|(p, _)| *p != 1 || !cips.iter().any(|c| c.0 == 1)) || !extra_c.is_empty() && !on_c.is_empty() {
        return None;
    }
    on_c.extend(extra_c);
    // 立体中心: H と、OH / O / 置換基を持つ内側の炭素
    let inner: Vec<usize> = (2..n).collect();
    let has = |p: usize| !ene.is_some_and(|k| p == k || p == k + 1) && (!deoxy.contains(&p) || instead.iter().any(|x| x.0 == p));
    let live: Vec<usize> = inner.iter().copied().filter(|&p| has(p)).collect();
    let centres = if full { &inner } else { &live };
    if centres.len() != side.len() || on_c.iter().any(|x| x.0 != 1 && x.0 != n && (deoxy.contains(&x.0) || !live.contains(&x.0))) || cips.iter().any(|c| c.0 != 1 && c.0 != n) {
        return None;
    }
    // アルカンの置換体
    let mut parts: Vec<String> = Vec::new();
    for p in 1..=n {
        if !deoxy.contains(&p) {
            match on_o.iter().find(|x| x.0 == p) {
                Some((_, g)) if wrapped(g) => parts.push(format!("{p}-[{g}oxy]")),
                Some((_, g)) => parts.push(format!("{p}-[({g})oxy]")),
                None => parts.push(format!("{p}-hydroxy")),
            }
        }
        for (_, g) in instead.iter().chain(&on_c).filter(|x| x.0 == p) {
            parts.push(if wrapped(g) { format!("{p}-{g}") } else { format!("{p}-({g})") });
        }
    }
    let stem = STEMS.iter().find(|s| s.1 == n)?.2;
    let stem = ene.map_or(stem.to_string(), |k| format!("{}-{k}-ene", &stem[..stem.len() - 3]));
    if ene.is_some_and(|k| k > 1 && k + 1 < n) {
        // 環の外の二重結合は E/Z が要る。環の中 (`2,6-anhydro-hept-2-enitol`) だけ
        let k = ene?;
        if !anhydro.iter().any(|a| a.0.min(a.1) <= k && a.0.max(a.1) > k) {
            return None;
        }
    }
    let text = format!("{}{stem}", parts.join("-"));
    let mut r = crate::parse(&text).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    let c = &mut r.structure.components[0];
    let at: Vec<usize> = (1..=n).map(|p| c.atom_by_locant(&p.to_string())).collect::<Option<_>>()?;
    let nb = |c: &Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    // 番号が鎖の順に並んでいること
    if at.iter().any(|&a| c.atoms[a].element != "C") || at.windows(2).any(|w| !nb(c, w[0]).contains(&w[1])) {
        return None;
    }
    for (&p, &right) in centres.iter().zip(&side) {
        if !live.contains(&p) {
            continue;
        }
        let (up, me, down) = (at[p - 2], at[p - 1], at[p]);
        let x: Vec<usize> = nb(c, me).into_iter().filter(|&x| x != up && x != down).collect();
        // `2-C-aryl`: O が向きを決め、もう 1 つの炭素は H の場所
        let (o, other) = match x[..] {
            [o] => (o, None),
            [a, b] => match (c.atoms[a].element.as_str(), c.atoms[b].element.as_str()) {
                ("O", "C") => (a, Some(b)),
                ("C", "O") => (b, Some(a)),
                _ => return None,
            },
            _ => return None,
        };
        c.stereo.push(StereoDescriptor::Spatial { atom: me, nbrs: [Some(up), other, Some(o), Some(down)], cw: !right });
    }
    // 分子内エーテル: 2 つ目の OH の O を除き、1 つ目の O を結ぶ
    let mut gone: Vec<usize> = Vec::new();
    for (a, b) in anhydro {
        let hydroxyl = |c: &Component, p: usize| nb(c, at[p - 1]).into_iter().find(|&o| c.atoms[o].element == "O" && c.atoms[o].hydrogens == 1 && nb(c, o).len() == 1);
        let (oa, ob) = (hydroxyl(c, a)?, hydroxyl(c, b)?);
        join_oxygens(c, oa, ob);
        if thio.contains(&a) || thio.contains(&b) {
            c.atoms[oa].element = "S".into();
        }
        gone.push(ob);
    }
    for (p, cip) in cips {
        c.stereo.push(StereoDescriptor::Tetrahedral { atom: at[p - 1], cip, mode: StereoMode::Absolute });
    }
    gone.sort_unstable();
    for &g in gone.iter().rev() {
        remove_atom(c, g);
    }
    r.warnings.clear();
    Some(r)
}

/// 結合のなくなった原子を除いて番号を詰める
fn remove_atom(c: &mut Component, g: usize) {
    c.atoms.remove(g);
    let m = |x: &mut usize| {
        if *x > g {
            *x -= 1;
        }
    };
    for b in &mut c.bonds {
        m(&mut b.a);
        m(&mut b.b);
    }
    c.locants.retain(|l| l.atom != g);
    for l in &mut c.locants {
        m(&mut l.atom);
    }
    for d in &mut c.stereo {
        match d {
            StereoDescriptor::Tetrahedral { atom, .. } => m(atom),
            StereoDescriptor::DoubleBond { a, b, .. } | StereoDescriptor::RingRelative { a, b, .. } => {
                m(a);
                m(b);
            }
            StereoDescriptor::Spatial { atom, nbrs, .. } => {
                m(atom);
                nbrs.iter_mut().flatten().for_each(m);
            }
            StereoDescriptor::Unresolved { .. } => {}
        }
    }
}
