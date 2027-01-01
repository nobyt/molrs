//! フラボノイド配糖体の慣用名 `Isorhamnetin 3-rutinoside-7-glucoside`, `Kaempferol 3-(6''-p-coumarylglucoside)`,
//! `Cyanidin 3-[rhamnosyl-(1->6)-glucoside]`: 糖を O-グリコシルの接頭語にした名前へ書き直す。
//!
//! 糖の環形と立体は PubChem の既定 (β-D-gluco/galacto/xylo/allopyranosyl, α-L-rhamno/arabinopyranosyl,
//! β-D-glucopyranuronosyl, β-D-apiofuranosyl)。二糖は結合の位置まで決まっている語だけ。

use super::carbohydrate::carbohydrates;
use super::{assemble, Normalized, Piece};

/// 母体の語 → テンプレートのある母体と、O-メチルの位置
const AGLYCONES: &[(&str, &str, &str)] = &[
    ("6-hydroxyluteolin", "6-hydroxyluteolin", ""),
    ("6-hydroxykaempferol", "6-hydroxykaempferol", ""),
    ("nepetin", "6-methoxyluteolin", ""),
    ("jaceosidin", "6-methoxyluteolin", "3'"),
    ("betuletol", "6-methoxykaempferol", "4'"),
    ("pectolinarigenin", "scutellarein", "6,4'"),
    ("cirsimaritin", "scutellarein", "6,7"),
    ("ombuin", "quercetin", "7,4'"),
    ("chrysin", "chrysin", ""),
    ("apigenin", "apigenin", ""),
    ("luteolin", "luteolin", ""),
    ("kaempferol", "kaempferol", ""),
    ("quercetin", "quercetin", ""),
    ("myricetin", "myricetin", ""),
    ("galangin", "galangin", ""),
    ("fisetin", "fisetin", ""),
    ("baicalein", "baicalein", ""),
    ("quercetagetin", "quercetagetin", ""),
    ("gossypetin", "gossypetin", ""),
    ("morin", "morin", ""),
    ("genistein", "genistein", ""),
    ("daidzein", "daidzein", ""),
    ("scutellarein", "scutellarein", ""),
    ("isoscutellarein", "isoscutellarein", ""),
    ("hypolaetin", "hypolaetin", ""),
    ("8-hydroxyluteolin", "hypolaetin", ""),
    ("herbacetin", "herbacetin", ""),
    ("tricetin", "tricetin", ""),
    ("orobol", "orobol", ""),
    ("naringenin", "naringenin", ""),
    ("eriodictyol", "eriodictyol", ""),
    ("pinocembrin", "pinocembrin", ""),
    ("taxifolin", "taxifolin", ""),
    ("pelargonidin", "pelargonidin", ""),
    ("cyanidin", "cyanidin", ""),
    ("delphinidin", "delphinidin", ""),
    ("catechin", "catechin", ""),
    ("epicatechin", "epicatechin", ""),
    ("gallocatechin", "gallocatechin", ""),
    ("epigallocatechin", "epigallocatechin", ""),
    ("afzelechin", "afzelechin", ""),
    ("epiafzelechin", "epiafzelechin", ""),
    ("vitexin", "vitexin", ""),
    ("isovitexin", "isovitexin", ""),
    ("orientin", "orientin", ""),
    ("isoorientin", "isoorientin", ""),
    ("liquiritigenin", "liquiritigenin", ""),
    ("homoorientin", "isoorientin", ""),
    ("saponaretin", "isovitexin", ""),
    ("isorhamnetin", "quercetin", "3'"),
    ("rhamnetin", "quercetin", "7"),
    ("rhamnazin", "quercetin", "7,3'"),
    ("tamarixetin", "quercetin", "4'"),
    ("azaleatin", "quercetin", "5"),
    ("rhamnocitrin", "kaempferol", "7"),
    ("kaempferide", "kaempferol", "4'"),
    ("isokaempferide", "kaempferol", "3"),
    ("acacetin", "apigenin", "4'"),
    ("genkwanin", "apigenin", "7"),
    ("chrysoeriol", "luteolin", "3'"),
    ("diosmetin", "luteolin", "4'"),
    ("hispidulin", "scutellarein", "6"),
    ("patuletin", "quercetagetin", "6"),
    ("spinacetin", "quercetagetin", "6,3'"),
    ("limocitrin", "gossypetin", "8,3'"),
    ("sexangularetin", "herbacetin", "8"),
    ("tricin", "tricetin", "3',5'"),
    ("syringetin", "myricetin", "3',5'"),
    ("laricitrin", "myricetin", "3'"),
    ("formononetin", "daidzein", "4'"),
    ("prunetin", "genistein", "7"),
    ("hesperetin", "eriodictyol", "4'"),
    ("homoeriodictyol", "eriodictyol", "3'"),
    ("isosakuranetin", "naringenin", "4'"),
    ("sakuranetin", "naringenin", "7"),
    ("peonidin", "cyanidin", "3'"),
    ("petunidin", "delphinidin", "3'"),
    ("malvidin", "delphinidin", "3',5'"),
];

/// 単糖の語幹 → `...yl` の名前
const SUGARS: &[(&str, &str)] = &[
    ("gluc", "beta-D-glucopyranosyl"),
    ("galact", "beta-D-galactopyranosyl"),
    ("rhamn", "alpha-L-rhamnopyranosyl"),
    ("xyl", "beta-D-xylopyranosyl"),
    ("arabin", "alpha-L-arabinopyranosyl"),
    ("arabinofuran", "alpha-L-arabinofuranosyl"),
    ("all", "beta-D-allopyranosyl"),
    ("glucuron", "beta-D-glucopyranuronosyl"),
    ("api", "beta-D-apiofuranosyl"),
];

/// 結合まで決まっている二糖・三糖: アグリコンの側から (糖, 次の糖が付く位置)
const OLIGO: &[(&str, &[(&str, u8)])] = &[
    ("rutin", &[("gluc", 6), ("rhamn", 0)]),
    ("neohesperid", &[("gluc", 2), ("rhamn", 0)]),
    ("sophor", &[("gluc", 2), ("gluc", 0)]),
    ("gentiobi", &[("gluc", 6), ("gluc", 0)]),
    ("laminaribi", &[("gluc", 3), ("gluc", 0)]),
    ("sambubi", &[("gluc", 2), ("xyl", 0)]),
    ("robinobi", &[("galact", 6), ("rhamn", 0)]),
    ("lathyr", &[("galact", 2), ("xyl", 0)]),
    ("sophorotri", &[("gluc", 2), ("gluc", 2), ("gluc", 0)]),
    ("gentiotri", &[("gluc", 6), ("gluc", 6), ("gluc", 0)]),
];

const ACYLS: &[(&str, &str)] = &[
    ("acetyl", "acetyl"),
    ("malonyl", "(carboxyacetyl)"),
    ("succinyl", "(3-carboxypropanoyl)"),
    ("galloyl", "(3,4,5-trihydroxybenzoyl)"),
    ("p-hydroxybenzoyl", "(4-hydroxybenzoyl)"),
    ("p-coumaroyl", "[(E)-3-(4-hydroxyphenyl)prop-2-enoyl]"),
    ("p-coumaryl", "[(E)-3-(4-hydroxyphenyl)prop-2-enoyl]"),
    ("coumaroyl", "[(E)-3-(4-hydroxyphenyl)prop-2-enoyl]"),
    ("coumaryl", "[(E)-3-(4-hydroxyphenyl)prop-2-enoyl]"),
    ("caffeoyl", "[(E)-3-(3,4-dihydroxyphenyl)prop-2-enoyl]"),
    ("caffeyl", "[(E)-3-(3,4-dihydroxyphenyl)prop-2-enoyl]"),
    ("feruloyl", "[(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoyl]"),
    ("ferulyl", "[(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoyl]"),
    ("sinapoyl", "[(E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoyl]"),
    ("sinapyl", "[(E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoyl]"),
    ("[3-hydroxy-3-methylglutaryl]", "(4-carboxy-3-hydroxy-3-methylbutanoyl)"),
    ("(3-hydroxy-3-methylglutaryl)", "(4-carboxy-3-hydroxy-3-methylbutanoyl)"),
];

/// 糖の O に付く基: (アグリコンから数えた糖の番号, 位置, `...yl` の名前)
type Sub = (usize, u8, String);

fn sugar(stem: &str, subs: &[Sub], at: usize) -> Option<String> {
    let base = SUGARS.iter().find(|s| s.0 == stem)?.1;
    let mut here: Vec<(u8, &str)> = subs.iter().filter(|s| s.0 == at).map(|s| (s.1, s.2.as_str())).collect();
    here.sort();
    if here.windows(2).any(|w| w[0].0 == w[1].0) {
        return None;
    }
    // (apiose は系統名で書くので置換基は付けない)
    if stem == "api" {
        return here.is_empty().then(|| "[(2S,3R,4R)-3,4-dihydroxy-4-(hydroxymethyl)oxolan-2-yl]".to_string());
    }
    let free: &[u8] = match stem {
        "xyl" | "arabin" | "rhamn" => &[2, 3, 4],
        "arabinofuran" => &[2, 3, 5],
        _ => &[2, 3, 4, 6],
    };
    if here.iter().any(|h| !free.contains(&h.0)) {
        return None;
    }
    let pre: String = here.iter().map(|(p, t)| format!("{p}-O-{t}-")).collect();
    Some(format!("({pre}{base})"))
}

/// 糖の鎖の語の途中までの読み取り
struct Cur<'a> {
    s: &'a str,
    /// 前の配糖体の糖の数 (`3-(6''-…glucoside)-5-(6'''-…glucoside)` はプライムを通しで数える)
    off: usize,
}

impl<'a> Cur<'a> {
    fn eat(&mut self, w: &str) -> bool {
        match self.s.strip_prefix(w) {
            Some(r) => {
                self.s = r;
                true
            }
            None => false,
        }
    }

    /// `(...)` / `[...]` の中身
    fn group(&mut self) -> Option<&'a str> {
        if !self.s.starts_with(['(', '[']) {
            return None;
        }
        let mut d = 0i32;
        for (i, c) in self.s.char_indices() {
            match c {
                '(' | '[' => d += 1,
                ')' | ']' => {
                    d -= 1;
                    if d == 0 {
                        let g = &self.s[1..i];
                        self.s = &self.s[i + 1..];
                        return Some(g);
                    }
                }
                _ => {}
            }
        }
        None
    }

    /// `(1->6)`, `(1-6)`, ` (1->6)`
    fn link(&mut self) -> Option<u8> {
        self.eat(" ");
        let g = self.group()?;
        g.strip_prefix("1->").or_else(|| g.strip_prefix("1-"))?.parse().ok()
    }

    /// `6''-`, `2'',4''-di`, `3-`: (糖の番号, 位置)
    fn positions(&mut self) -> Option<Vec<(usize, u8)>> {
        let end = self.s.find('-')?;
        let mut v = Vec::new();
        for l in self.s[..end].split(',') {
            // (`2G-glucosylrutinoside`: グルコースの位置)
            if let Some(p) = l.strip_suffix('g').and_then(|d| d.parse().ok()).filter(|p| (2..=6).contains(p)) {
                v.push((0, p));
                continue;
            }
            let d = l.trim_end_matches('\'');
            let primes = l.len() - d.len();
            let p: u8 = d.parse().ok().filter(|p| (1..=6).contains(p))?;
            let k = primes.saturating_sub(2);
            v.push((k.checked_sub(self.off).unwrap_or(k), p));
        }
        self.s = &self.s[end + 1..];
        self.eat("o-");
        let mult = match v.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return None,
        };
        (self.eat(mult)).then(|| {
            // (`2'',4''-di-p-coumaryl`, `di-O-`)
            if !mult.is_empty() && !self.s.starts_with("-o-") {
                self.eat("-");
            }
            self.eat("-o-");
            v
        })
    }

    /// `beta-d-` などの立体の語は、糖の既定と同じときだけ読み飛ばす。戻り値は (語幹, 語尾までの残り)
    fn stem(&mut self) -> Option<&'static str> {
        let save = self.s;
        let mut cfg = String::new();
        for (w, c) in [("alpha-", "alpha-"), ("beta-", "beta-"), ("a-", "alpha-"), ("b-", "beta-")] {
            if self.s.starts_with(w) && (w.len() > 2 || self.s[2..].starts_with(['d', 'l'])) {
                self.eat(w);
                cfg.push_str(c);
                break;
            }
        }
        for w in ["d-", "l-"] {
            if self.eat(w) {
                cfg.push_str(w);
            }
        }
        // (長い語幹から: glucuron, sophorotri)
        let mut hit: Option<&'static str> = None;
        for &(w, _) in SUGARS {
            if self.s.starts_with(w) && hit.is_none_or(|h| h.len() < w.len()) {
                hit = Some(w);
            }
        }
        for &(w, _) in OLIGO {
            if self.s.starts_with(w) && hit.is_none_or(|h| h.len() < w.len()) {
                hit = Some(w);
            }
        }
        let Some(h) = hit else {
            self.s = save;
            return None;
        };
        let first = OLIGO.iter().find(|o| o.0 == h).map_or(h, |o| o.1[0].0);
        let def = SUGARS.iter().find(|s| s.0 == first)?.1.to_ascii_lowercase();
        // `beta-`, `d-`, `beta-d-`
        if !cfg.is_empty() && !def.contains(&cfg) {
            self.s = save;
            return None;
        }
        self.s = &self.s[h.len()..];
        // `glucopyranoside`, `glucopyranosyl`
        for ring in ["opyran", "ofuran"] {
            if self.s.starts_with(ring) {
                if (ring == "ofuran") != (h == "api") {
                    self.s = save;
                    return None;
                }
                self.eat(ring);
            }
        }
        Some(h)
    }

    /// 糖 1 つか慣用名の二糖。`subs` の 0 番はアグリコン側の糖
    fn build(h: &str, subs: &[Sub]) -> Option<String> {
        let one = [(h, 0u8)];
        let units: &[(&str, u8)] = OLIGO.iter().find(|o| o.0 == h).map_or(&one, |o| o.1);
        if subs.iter().any(|s| s.0 >= units.len()) {
            return None;
        }
        let mut subs = subs.to_vec();
        for i in (1..units.len()).rev() {
            let t = sugar(units[i].0, &subs, i)?;
            subs.push((i - 1, units[i - 1].1, t));
        }
        sugar(units[0].0, &subs, 0)
    }

    /// `held` は最後の糖に付く枝。
    /// `...glucoside` までの鎖。語尾が `oside`/`ide` なら終わり、`branch` なら `...osyl-(1->2)` で終わる
    fn chain(&mut self, branch: bool, mut subs: Vec<Sub>, held: Vec<Sub>) -> Option<(String, u8)> {
        // (角括弧の枝だけが前にある 2 番目以降の糖は、枝の付く先が決まらない)
        let mut lone = false;
        for _ in 0..8 {
            if self.s.starts_with(['[', '(']) {
                let g = self.group()?;
                // `[rhamnosyl-(1->6)]-`
                let mut c = Cur { s: g, off: 0 };
                if let Some((t, p)) = c.chain(true, Vec::new(), Vec::new()).filter(|_| c.s.is_empty()) {
                    lone |= subs.is_empty();
                    subs.push((0, p, t));
                    self.eat("-");
                    continue;
                }
                // `rhamnosyl-(1->6)-[rhamnosyl-(1->2)-galactoside]`
                let mut c = Cur { s: g, off: self.off };
                if let Some(t) = c.chain(false, Vec::new(), subs.clone()).filter(|_| c.s.is_empty() && !branch) {
                    return Some(t);
                }
                // `(6'''-acetylglucosyl)(1->6)-galactoside`
                self.eat("-");
                let p = self.link()?;
                let joined = format!("{g}-(1->{p})");
                let mut c = Cur { s: &joined, off: 0 };
                let (t, p) = c.chain(true, subs, Vec::new()).filter(|_| c.s.is_empty())?;
                if branch && self.s.is_empty() {
                    return Some((t, p));
                }
                self.eat("-");
                subs = vec![(0, p, t)];
                continue;
            }
            if self.s.starts_with(|c: char| c.is_ascii_digit()) {
                let ps = self.positions()?;
                let acyl = match ACYLS.iter().filter(|a| self.s.starts_with(a.0)).max_by_key(|a| a.0.len()) {
                    Some(a) => {
                        self.eat(a.0);
                        a.1.to_string()
                    }
                    // `2''-rhamnosylglucoside`
                    None => {
                        let h = self.stem()?;
                        if !self.eat("osyl") {
                            return None;
                        }
                        Self::build(h, &[])?
                    }
                };
                self.eat("-");
                for (k, p) in ps {
                    subs.push((k, p, acyl.clone()));
                }
                continue;
            }
            self.eat("o-");
            let h = self.stem()?;
            let end = ["oside", "ide"].iter().any(|e| self.eat(e));
            if end {
                subs.extend(held);
                return (!branch).then(|| Self::build(h, &subs)).flatten().map(|t| (t, 0));
            }
            if !self.eat("osyl") || lone {
                return None;
            }
            self.eat("-");
            // `(1->6)`, `(1-6)`
            let p = self.link()?;
            // (`6'''-acetylglucosyl-(1->4)-rhamnoside`: 外側の糖の番号はこの糖を指す)
            for x in &mut subs {
                x.0 = 0;
            }
            let t = Self::build(h, &subs)?;
            if branch && self.s.is_empty() {
                return Some((t, p));
            }
            self.eat("-");
            subs = vec![(0, p, t)];
        }
        None
    }
}

/// `3-rutinoside-7-glucoside`, `3-(6''-malonylglucoside)`, `3,7-diglucoside` → (母体の位置, 糖の名前)
/// `6-C-glucoside` の位置は `C6`
fn glycosides(word: &str) -> Option<Vec<(String, String)>> {
    let mut c = Cur { s: word, off: 0 };
    let mut out: Vec<(String, String)> = Vec::new();
    while !c.s.is_empty() {
        let end = c.s.find('-')?;
        let locs: Vec<&str> = c.s[..end].split(',').collect();
        let ok = |l: &str| {
            let d = l.trim_end_matches('\'');
            !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()) && d.parse::<u8>().is_ok_and(|v| v <= 8) && l.len() - d.len() <= 2
        };
        if !locs.iter().all(|l| ok(l)) {
            return None;
        }
        c.s = &c.s[end + 1..];
        let carbon = c.eat("c-");
        c.eat("o-");
        let mult = match locs.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return None,
        };
        if !c.eat(mult) {
            return None;
        }
        if !mult.is_empty() {
            c.eat("-o-");
        }
        c.off = out.iter().map(|o| o.1.matches("anosyl").count() + o.1.matches("anuronosyl").count() + o.1.matches("oxolan-2-yl").count()).sum();
        let text = if c.s.starts_with(['(', '[']) {
            // `[rhamnosyl-(1->6)-glucoside]` 全体の括弧か、`[xylosyl-(1->2)]-...` の枝か
            let save = c.s;
            let g = c.group()?;
            let mut inner = Cur { s: g, off: c.off };
            match inner.chain(false, Vec::new(), Vec::new()).filter(|_| inner.s.is_empty()) {
                Some(t) => t.0,
                None => {
                    c.s = save;
                    c.chain(false, Vec::new(), Vec::new())?.0
                }
            }
        } else {
            c.chain(false, Vec::new(), Vec::new())?.0
        };
        for l in &locs {
            if out.iter().any(|o| o.0.trim_start_matches('C') == *l) {
                return None;
            }
            out.push((if carbon { format!("C{l}") } else { l.to_string() }, text.clone()));
        }
        if !c.s.is_empty() && !c.eat("-") && !c.eat(" ") {
            return None;
        }
    }
    (!out.is_empty()).then_some(out)
}

pub(super) fn flavonoid_glycoside(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // (長い語から: isorhamnetin の中の rhamnetin は先頭の一致なので問題ない)
    let Some(&(word, base, methyl)) = AGLYCONES.iter().filter(|a| lo.starts_with(a.0)).max_by_key(|a| a.0.len()) else { return hydroxy_glycoside(n) };
    let mut rest = &lo[word.len()..];
    let mut ethers: Vec<String> = methyl.split(',').filter(|x| !x.is_empty()).map(|x| x.to_string()).collect();
    let mut gly = Vec::new();
    if !rest.is_empty() {
        let Some(r) = rest.strip_prefix([' ', '-']) else { return n };
        rest = r;
        // ` 7-methyl ether`, ` 3,4'-dimethyl ether`
        if let Some(k) = rest.find("methyl ether") {
            let Some((locs, mult)) = rest[..k].split_once('-') else { return n };
            let locs: Vec<&str> = locs.split(',').collect();
            if Some(&mult) != ["", "di", "tri", "tetra"].get(locs.len() - 1) || !locs.iter().all(|l| l.trim_end_matches('\'').parse::<u8>().is_ok()) {
                return n;
            }
            ethers.extend(locs.iter().map(|l| l.to_string()));
            rest = rest[k + 12..].trim_start_matches([' ', '-']);
        }
        if !rest.is_empty() {
            let Some(g) = glycosides(rest) else { return n };
            gly = g;
        }
    }
    if word == base && gly.is_empty() {
        return n;
    }
    let mut used: Vec<&str> = ethers.iter().map(|x| x.as_str()).chain(gly.iter().map(|g| g.0.as_str())).collect();
    used.sort();
    if used.windows(2).any(|w| w[0] == w[1]) {
        return n;
    }
    let mut text: String = gly.iter().map(|(l, t)| if l.starts_with('C') { format!("{}-{t}-", &l[1..]) } else { format!("O{l}-{t}-") }).collect();
    text.extend(ethers.iter().map(|l| format!("O{l}-methyl-")));
    let text = format!("{}{base}", if text.ends_with("methyl-") { &text[..text.len() - 1] } else { text.trim_end_matches('-') });
    carbohydrates(assemble(&n, &[Piece::Lit(&text, 0)]))
}

/// `5,7,8-Trihydroxyflavanone 7-glucoside`: 名前に出ているヒドロキシ基の 1 つを配糖体の接頭語にする
fn hydroxy_glycoside(n: Normalized) -> Normalized {
    const MULT: [&str; 8] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta"];
    let Some((head, tail)) = n.text.split_once(' ') else { return n };
    // (`(2S)-5,7-dihydroxyflavanone 7-…`)
    let (desc, head) = match head.find(")-") {
        Some(i) if head.starts_with('(') && head[1..i].bytes().all(|b| matches!(b, b'0'..=b'9' | b',' | b'R' | b'S')) => head.split_at(i + 2),
        _ => ("", head),
    };
    if !head.starts_with(|c: char| c.is_ascii_digit()) || head.contains(['(', '[']) {
        return n;
    }
    let low = head.to_ascii_lowercase();
    let Some(k) = low.find("hydroxy") else { return n };
    let Some(gly) = glycosides(&tail.to_ascii_lowercase()) else { return n };
    let Some(dash) = low[..k].rfind('-') else { return n };
    let start = low[..dash].rfind('-').map_or(0, |i| i + 1);
    // (`3-methyl-5,7-di…` の位置は直前のハイフンの後から)
    let mut locs: Vec<&str> = low[start..dash].split(',').collect();
    if MULT.get(locs.len()) != Some(&&low[dash + 1..k]) {
        return n;
    }
    let mut pre = String::new();
    for (l, t) in &gly {
        if let Some(c) = l.strip_prefix('C') {
            if locs.contains(&c) {
                return n;
            }
            pre.push_str(&format!("{c}-{t}-"));
        } else if let Some(i) = locs.iter().position(|x| x == l) {
            locs.remove(i);
            pre.push_str(&format!("{l}-[{t}oxy]-"));
        } else {
            return n;
        }
    }
    let rest = &low[k + 7..];
    let text = if locs.is_empty() {
        format!("{}{pre}{}", &low[..start], rest.trim_start_matches('-'))
    } else {
        format!("{}{pre}{}-{}hydroxy{rest}", &low[..start], locs.join(","), MULT[locs.len()])
    };
    // (`4-[...oxy]-flavone` のハイフンは要らない)
    let b = text.as_bytes();
    let text = match text.rfind("]-").or(text.rfind(")-")) {
        Some(i) if b.get(i + 2).is_some_and(|c| c.is_ascii_lowercase()) => format!("{}{}", &text[..i + 1], &text[i + 2..]),
        _ => text,
    };
    let text = format!("{desc}{text}");
    carbohydrates(assemble(&n, &[Piece::Lit(&text, 0)]))
}
