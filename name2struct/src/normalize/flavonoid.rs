//! フラボノイド配糖体の慣用名 `Isorhamnetin 3-rutinoside-7-glucoside`, `Kaempferol 3-(6''-p-coumarylglucoside)`,
//! `Cyanidin 3-[rhamnosyl-(1->6)-glucoside]`: 糖を O-グリコシルの接頭語にした名前へ書き直す。
//!
//! 糖の環形と立体は PubChem の既定 (β-D-gluco/galacto/xylo/allopyranosyl, α-L-rhamno/arabinopyranosyl,
//! β-D-glucopyranuronosyl, β-D-apiofuranosyl)。二糖は結合の位置まで決まっている語だけ。

use super::carbohydrate::carbohydrates;
use super::{assemble, Normalized, Piece};

/// 母体の語 → テンプレートのある母体と、O-メチルの位置
const AGLYCONES: &[(&str, &str, &str)] = &[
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
    let max = if matches!(stem, "xyl" | "arabin" | "rhamn") { 4 } else { 6 };
    if here.iter().any(|h| h.0 < 2 || h.0 > max || h.0 == 5) {
        return None;
    }
    let pre: String = here.iter().map(|(p, t)| format!("{p}-O-{t}-")).collect();
    Some(format!("({pre}{base})"))
}

/// 糖の鎖の語の途中までの読み取り
struct Cur<'a> {
    s: &'a str,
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

    /// `6''-`, `2'',4''-di`, `3-`: (糖の番号, 位置)
    fn positions(&mut self) -> Option<Vec<(usize, u8)>> {
        let end = self.s.find('-')?;
        let mut v = Vec::new();
        for l in self.s[..end].split(',') {
            let d = l.trim_end_matches('\'');
            let primes = l.len() - d.len();
            let p: u8 = d.parse().ok().filter(|p| (1..=6).contains(p))?;
            v.push((primes.saturating_sub(2), p));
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

    /// `...glucoside` までの鎖。語尾が `oside`/`ide` なら終わり、`branch` なら `...osyl-(1->2)` で終わる
    fn chain(&mut self, branch: bool) -> Option<(String, u8)> {
        let mut subs: Vec<Sub> = Vec::new();
        for _ in 0..8 {
            if self.s.starts_with('[') {
                let g = self.group()?;
                // `[rhamnosyl-(1->6)]-`
                let mut c = Cur { s: g };
                if let Some((t, p)) = c.chain(true).filter(|_| c.s.is_empty()) {
                    subs.push((0, p, t));
                    self.eat("-");
                    continue;
                }
                return None;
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
                return (!branch).then(|| Self::build(h, &subs)).flatten().map(|t| (t, 0));
            }
            if !self.eat("osyl") {
                return None;
            }
            self.eat("-");
            // `(1->6)`, `(1-6)`
            let g = self.group()?;
            let p: u8 = g.strip_prefix("1->").or_else(|| g.strip_prefix("1-"))?.parse().ok()?;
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
fn glycosides(word: &str) -> Option<Vec<(String, String)>> {
    let mut c = Cur { s: word };
    let mut out: Vec<(String, String)> = Vec::new();
    while !c.s.is_empty() {
        let end = c.s.find('-')?;
        let locs: Vec<&str> = c.s[..end].split(',').collect();
        let ok = |l: &str| {
            let d = l.trim_end_matches('\'');
            !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()) && d.parse::<u8>().is_ok_and(|v| v <= 8) && l.len() - d.len() <= 1
        };
        if !locs.iter().all(|l| ok(l)) {
            return None;
        }
        c.s = &c.s[end + 1..];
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
        let text = if c.s.starts_with(['(', '[']) {
            // `[rhamnosyl-(1->6)-glucoside]` 全体の括弧か、`[xylosyl-(1->2)]-...` の枝か
            let save = c.s;
            let g = c.group()?;
            let mut inner = Cur { s: g };
            match inner.chain(false).filter(|_| inner.s.is_empty()) {
                Some(t) => t.0,
                None => {
                    c.s = save;
                    c.chain(false)?.0
                }
            }
        } else {
            c.chain(false)?.0
        };
        for l in &locs {
            if out.iter().any(|o| o.0 == *l) {
                return None;
            }
            out.push((l.to_string(), text.clone()));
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
    let Some(&(word, base, methyl)) = AGLYCONES.iter().filter(|a| lo.starts_with(a.0)).max_by_key(|a| a.0.len()) else { return n };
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
    let mut text: String = gly.iter().map(|(l, t)| format!("O{l}-{t}-")).collect();
    text.extend(ethers.iter().map(|l| format!("O{l}-methyl-")));
    let text = format!("{}{base}", if text.ends_with("methyl-") { &text[..text.len() - 1] } else { text.trim_end_matches('-') });
    carbohydrates(assemble(&n, &[Piece::Lit(&text, 0)]))
}
