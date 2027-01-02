//! 官能母体: 炭酸・尿素・硫酸・リン酸とその誘導体、ヒドラジン・ジアゼンなど。
//! 骨格の番号付けのいらない母体なので、中心原子ごとに語を組み立てる。

use std::collections::BTreeSet;

use crate::groups::rank;
use crate::loc::Loc;
use crate::mol::key;
use crate::name::{Namer, R};
use crate::text::{alpha_key, di, times, wrap, At, Prefixes, Sub};

/// 中心に付いた 1 つの腕。
#[derive(Debug, Clone)]
enum Arm {
    Oh,
    Om,
    /// OR (O の原子, R の根)
    Or(usize, usize),
    Sh,
    Sm,
    Sr(usize, usize),
    N(usize),
    Hyd(usize, usize),
    Hal(&'static str),
    /// 炭素など
    Other(usize),
}

/// 括弧の外に数字のロカントがあるか。
fn outer_digit(t: &str) -> bool {
    let mut depth = 0;
    t.chars().any(|c| {
        depth += i32::from(matches!(c, '(' | '[' | '{')) - i32::from(matches!(c, ')' | ']' | '}'));
        depth == 0 && c.is_ascii_digit()
    })
}

/// 5 価のリンの酸の名前を 3 価の形にする: `phosphonic acid` → `phosphonous acid`, `-ate` → `-ite`。
fn trivalent(tri: bool, t: String) -> String {
    if !tri {
        return t;
    }
    match t.rsplit_once("ic ") {
        Some((a, b)) => format!("{a}ous {b}"),
        None => t.strip_suffix("ate").map(|a| format!("{a}ite")).unwrap_or(t),
    }
}

/// 3 つ以上の窒素の鎖: 長さ、結合点の番号、立体、置換基、母体の名前。
pub(crate) struct Azane {
    pub len: usize,
    pub at: usize,
    pub st: String,
    pub v: Vec<(At, Sub)>,
    pub root: String,
}

impl Namer<'_> {
    fn arm(&self, c: usize, b: usize) -> Arm {
        let m = self.m;
        let o = m.others(b, c);
        let (q, h) = (m.atoms[b].q, m.atoms[b].h);
        match m.el(b) {
            _ if m.in_ring(b) => Arm::Other(b),
            "O" if o.is_empty() && q == 0 && h == 1 => Arm::Oh,
            "O" if o.is_empty() && q == -1 => Arm::Om,
            "O" if o.len() == 1 && q == 0 && m.el(o[0].0) != "O" => Arm::Or(b, o[0].0),
            "S" if o.is_empty() && q == 0 && h == 1 => Arm::Sh,
            "S" if o.is_empty() && q == -1 => Arm::Sm,
            "S" if o.len() == 1 && q == 0 && h == 0 && m.el(o[0].0) != "S" => Arm::Sr(b, o[0].0),
            // `tert-butyl N-[methyl(oxo)(phenyl)-lambda6-sulfanylidene]carbamate`
            "N" if !self.opt.full && m.ylidene_n(b) => Arm::N(b),
            "N" if m.plain_n(b) => match m.hydrazine_partner(b).filter(|_| m.adj[b].iter().all(|x| x.1 == 1)) {
                Some(n) => Arm::Hyd(b, n),
                None => Arm::N(b),
            },
            _ => m.halide(b).map_or(Arm::Other(b), Arm::Hal),
        }
    }

    /// 無機酸の中心 `c` に付いたアジド・イソシアナート・イソチオシアナート・シアニドの語。
    fn pseudo(&self, b: usize, c: usize) -> Option<&'static str> {
        let m = self.m;
        if self.opt.full || m.in_ring(b) || m.atoms[b].iso.is_some() {
            return None;
        }
        if m.is_cyano(b) {
            return m.adj[b].iter().all(|x| m.atoms[x.0].iso.is_none()).then_some("cyanide");
        }
        let (w, inner) = m.pseudo_halide(b, c)?;
        (w != "isocyanide" && inner.iter().all(|&x| m.atoms[x].iso.is_none())).then_some(w)
    }

    /// N (とその他の原子) の置換基を、記号つきで集める。
    pub(crate) fn tagged(&self, l: &[(usize, usize, At)]) -> R<Vec<(At, Sub)>> {
        let mut v = Vec::new();
        for (n, from, at) in l {
            for &(b, o) in &self.m.others(*n, *from) {
                if l.iter().any(|x| x.0 == b) {
                    continue;
                }
                let z = if o == 2 { self.m.ez.get(&key(*n, b)).copied() } else { None };
                v.push((at.clone(), self.sub(b, *n, o, z)?));
            }
        }
        Ok(v)
    }

    /// エステルの語 (`O-ethyl S-methyl`, `dimethyl hydrogen`)。
    fn words(&self, rs: &[(usize, usize, &str)], hydrogens: usize) -> R<String> {
        let mut by: Vec<(String, String, Sub, Vec<String>)> = Vec::new();
        for &(o, r, tag) in rs {
            let s = self.sub(r, o, 1, None)?;
            match by.iter_mut().find(|x| x.1 == s.text) {
                Some(x) => x.3.push(tag.to_string()),
                None => by.push((alpha_key(&s.text), s.text.clone(), s, vec![tag.to_string()])),
            }
        }
        by.sort_by(|a, b| (&a.0, &a.1).cmp(&(&b.0, &b.1)));
        let mut out = Vec::new();
        for (_, t, s, mut tags) in by {
            tags.sort();
            let n = tags.len();
            let b = if n == 1 { t } else { times(n, &s, false) };
            let b = if n == 1 && !s.simple && !tags[0].is_empty() { wrap(&b) } else { b };
            out.push(if tags[0].is_empty() { b } else { format!("{}-{b}", tags.join(",")) });
        }
        if hydrogens > 0 {
            out.push(format!("{}hydrogen", di(hydrogens)));
        }
        Ok(out.join(" "))
    }

    /// 水素をもつ窒素が 1 つだけの母体 (`phenylcarbamic acid`) では N を書かない (P-14.3.4.6)。
    fn sole_n(&self) -> At {
        if self.opt.full { At::Tag("N".into()) } else { At::None }
    }

    /// 置換基がロカントなしで決まるなら、ロカントを外す: 1 つだけか、すべての水素が同じ基に替わっている。
    pub(crate) fn drop_locants(&self, v: Vec<(At, Sub)>, all: usize) -> Vec<(At, Sub)> {
        let same = v.len() == all && v.iter().all(|x| x.1.text == v[0].1.text && x.1.text != "\u{1}" && !x.1.text.ends_with("ylidene") && !matches!(x.1.text.as_str(), "oxo" | "imino"));
        if self.opt.full || !(v.len() == 1 || same) { v } else { v.into_iter().map(|x| (At::None, x.1)).collect() }
    }

    /// すべての水素が同じ基に替わっているときだけロカントを外す。
    fn drop_same(&self, v: Vec<(At, Sub)>, all: usize) -> Vec<(At, Sub)> {
        if v.len() == all { self.drop_locants(v, all) } else { v }
    }

    /// 原子 `c` を中心とする官能母体の (順位, 名前)。
    pub fn functional(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // 炭酸・ヒドラジンの型だけは同位体を母体の前に書く (`N-ethyl(18O)urea`)
        let labelled = m.atoms[c].iso.is_some() || m.adj[c].iter().any(|x| !m.is_c_or_link(x.0) && m.atoms[x.0].iso.is_some());
        if m.in_ring(c) || m.atoms[c].q != 0 && (m.el(c) != "N" || self.opt.full) || labelled && !matches!(m.el(c), "C" | "N") {
            return Ok(None);
        }
        // 名前にできない部分があっても、ほかの母体で命名できることがあるので None にする
        let two = self.dinuclear(c)?;
        let r = match m.el(c) {
            _ if two.is_some() => Ok(two),
            "P" | "As" | "Sb" | "B" | "S" if !self.opt.full && self.oxo_anhydride(c)?.is_some() => self.oxo_anhydride(c),
            "C" | "S" if !self.opt.full && self.chalcogen_far(c).is_some() => self.chalcogen_chain(c),
            "O" | "S" | "Se" | "Te" if !self.opt.full && self.hypohalous(c).is_some() => self.hypohalite(c),
            "Cl" | "Br" | "I" if !self.opt.full => self.nitric(c),
            "C" => match self.peroxy_acid(c)?.map_or_else(|| self.dicarbonic(c), |x| Ok(Some(x)))?.map_or_else(|| self.thio_anhydride(c), |x| Ok(Some(x)))? {
                None => self.carbonic(c),
                x => Ok(x),
            },
            "S" if !self.opt.full && m.adj[c].iter().any(|x| x.1 == 2 && matches!(m.el(x.0), "N" | "C")) => self.sulfanone(c),
            "S" => match self.polyacid(c)? {
                None => self.sulfuric(c),
                x => Ok(x),
            },
            "P" => match self.polyacid(c)?.map_or_else(|| self.phosphoric(c), |x| Ok(Some(x)))? {
                None => match self.phosphanimine(c)? {
                    None => self.hydride_carbon(c),
                    x => Ok(x),
                },
                x => Ok(x),
            },
            "Sb" if !self.opt.full => match self.arsonic(c)? {
                None => self.plain_oxoacid(c),
                x => Ok(x),
            },
            "Sb" | "Se" | "Te" => self.plain_oxoacid(c),
            "B" => match self.boron_acid(c)?.map_or_else(|| self.boronic(c), |x| Ok(Some(x)))?.map_or_else(|| self.plain_oxoacid(c), |x| Ok(Some(x)))?.map_or_else(|| self.hydride_carbon(c), |x| Ok(Some(x)))? {
                None if !self.opt.full => self.silanamine(c),
                x => Ok(x),
            },
            "N" => self.hydrazine(c),
            "Si" if !self.opt.full => match self.plain_oxoacid(c)?.map_or_else(|| self.hydride_carbon(c), |x| Ok(Some(x)))? {
                None => match self.phosphanimine(c)? {
                    None => self.silanamine(c),
                    x => Ok(x),
                },
                x => Ok(x),
            },
            "As" if !self.opt.full => match self.arsonic(c)?.map_or_else(|| self.plain_oxoacid(c), |x| Ok(Some(x)))? {
                None => self.hydride_carbon(c),
                x => Ok(x),
            },
            "Ge" | "Sn" | "Pb" => match self.hydride_carbon(c)? {
                None if !self.opt.full => self.silanamine(c),
                x => Ok(x),
            },
            _ => Ok(None),
        };
        // 窒素の番号の置換基がなければ `hydrazinecarboxamide` (P-14.3.4.2 (b))
        // ヒドラジン・ジアゼンや水素化物に付いた `-carboxamide` などは接尾語なのでそのまま
        let suffix = |t: &str| ["azinecarb", "azine-1-carb", "azine-1,2-dicarb", "azenedicarb", "azenecarb", "azene-1,2-dicarb", "anecarb", "oxam", "oxal", "cyanidoyl"].iter().any(|w| t.contains(w)) || matches!(m.el(c), "Si" | "Ge" | "Sn" | "Pb") || m.el(c) == "B" && t.ends_with("amine");
        Ok(r.unwrap_or(None).map(|(k, t)| (if self.opt.full || suffix(&t) { k } else { rank::beyond_suffixes(k) }, t)).map(|(k, t)| match t.split_once("hydrazine-1-carb") {
            Some((p, q)) if !self.opt.full && !outer_digit(p) && !labelled => (k, format!("{p}hydrazinecarb{q}")),
            _ => (k, t),
        }))
    }

    /// `N,N-dimethylguanidinium` (P-73.1.2.1)。電荷はどの窒素にも書ける (共鳴) ので、番号は 3 つとも同等。
    fn guanidinium(&self, c: usize, k: &crate::groups::Acyl) -> R<Option<(u32, String)>> {
        let m = self.m;
        let plain = |n: usize| m.el(n) == "N" && !m.in_ring(n) && m.atoms[n].iso.is_none() && m.others(n, c).iter().all(|b| b.1 == 1 && m.is_c(b.0));
        let mut ns = k.y.clone();
        ns.push(k.x);
        // `S-benzylthiouronium`, `O-(1H-1,2,3-benzotriazol-1-yl)-N,N,N',N'-tetramethyluronium` (P-73.1.2.2)
        if let ([a, b], None) = (&k.y[..], m.atoms[c].iso) {
            for (n, o) in [(*a, *b), (*b, *a)] {
                let (tag, base) = match m.el(o) {
                    "O" => ("O", "uronium"),
                    "S" => ("S", "thiouronium"),
                    "Se" => ("Se", "selenouronium"),
                    _ => continue,
                };
                let far = m.others(o, c);
                if m.atoms[o].q != 0 || m.in_ring(o) || m.atoms[o].iso.is_some() || far.len() > 1 || far.iter().any(|&(b, w)| w != 1 || !m.is_c(b) && !m.in_ring(b) || m.is_acyl_c(b)) || !plain(n) || !plain(k.x) || m.atoms[n].q != 0 || m.ez.contains_key(&key(c, k.x)) {
                    continue;
                }
                let mut best = None;
                for (p, q) in [(n, k.x), (k.x, n)] {
                    let v = self.tagged(&[(p, c, At::Tag("N".into())), (q, c, At::Tag("N'".into())), (o, c, At::Tag(tag.into()))])?;
                    let key = (Prefixes::new(v.clone()).low(), format!("{}{base}", Prefixes::new(v).text(false)));
                    if best.as_ref().is_none_or(|b| key < *b) {
                        best = Some(key);
                    }
                }
                return Ok(best.map(|b| (rank::CATION, b.1)));
            }
        }
        if m.atoms[c].iso.is_some() || ns.len() != 3 || !ns.iter().all(|&n| plain(n)) || k.y.iter().any(|&n| m.atoms[n].q != 0) || m.ez.contains_key(&key(c, k.x)) {
            return Ok(None);
        }
        let mut best = None;
        for o in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let l: Vec<(usize, usize, At)> = o.iter().zip(["N", "N'", "N''"]).map(|(&i, t)| (ns[i], c, At::Tag(t.into()))).collect();
            let v = self.tagged(&l)?;
            let key = (Prefixes::new(v.clone()).low(), format!("{}guanidinium", Prefixes::new(v).text(false)));
            if best.as_ref().is_none_or(|b| key < *b) {
                best = Some(key);
            }
        }
        Ok(best.map(|b| (rank::CATION, b.1)))
    }

    /// 擬ハロゲン `h` をもつ炭酸の誘導体。`a`: もう一方の腕。
    fn carbonic_pseudo(&self, c: usize, a: &Arm, h: &str, thio: bool) -> R<Option<(u32, String)>> {
        let m = self.m;
        if m.atoms[c].iso.is_some() || m.adj[c].iter().any(|x| m.atoms[x.0].iso.is_some()) {
            return Ok(None);
        }
        let name = |end: &str| infix("carbon", h, 1, end);
        Ok(match a {
            Arm::Or(o, r) | Arm::Sr(o, r) => {
                let (tag, end) = match (matches!(a, Arm::Sr(..)), thio) {
                    (false, false) => ("", "ate"),
                    (false, true) => ("O", "othioate"),
                    (true, false) => ("S", "othioate"),
                    (true, true) => ("", "odithioate"),
                };
                let Some(t) = name(end) else { return Ok(None) };
                Some((rank::ESTER + 5, format!("{} {t}", self.words(&[(*o, *r, tag)], 0)?)))
            }
            Arm::Oh if !thio => name("ic").map(|t| (rank::ACID + rank::SULFURIC, format!("{t} acid"))),
            Arm::Om if !thio => name("ate").map(|t| (rank::ANION_ACID + rank::SULFURIC, t)),
            // `carbonocyanidoyl chloride` (P-65.5.3.1)
            Arm::Hal(g) if !thio && h == "cyanide" => Some((rank::HALIDE - 1, format!("carbonocyanidoyl {g}"))),
            Arm::Hal(g) if !thio => name("ic").map(|t| (rank::HALIDE + 4, format!("{t} {g}"))),
            Arm::Other(p) if self.pseudo(*p, c) == Some(h) => Some((rank::HALIDE + 4, format!("{} di{h}", if thio { "carbonothioyl" } else { "carbonyl" }))),
            _ => None,
        })
    }

    fn carbonic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if let Some(x) = if self.opt.full { None } else { self.oxamic(c)? } {
            return Ok(Some(x));
        }
        // `phenyldiazenecarbaldehyde`
        if let (false, true, 1, 0, &[(x, p), (y, q)]) = (self.opt.full || m.in_ring(c), m.is_c(c), m.atoms[c].h, m.atoms[c].q, &m.adj[c][..]) {
            let (o, b) = if p == 2 { (x, y) } else { (y, x) };
            if let (3, "O", 1, true, &[(e, 2)]) = (p + q, m.el(o), m.adj[o].len(), m.plain_n(b), &m.others(b, c)[..]) {
                if m.plain_n(e) && [c, o, b, e].iter().all(|&x| m.atoms[x].iso.is_none()) {
                    let ez = m.ez.get(&key(b, e)).map(|z| format!("({z})-")).unwrap_or_default();
                    return Ok(Some((rank::ALDEHYDE, format!("{ez}{}diazenecarbaldehyde", Prefixes::new(self.tagged(&[(e, b, At::None)])?).text(false)))));
                }
            }
        }
        // シアナミド・チオシアナート
        if m.is_cyano(c) {
            let n = m.adj[c].iter().find(|x| x.1 == 3).unwrap().0;
            let o = m.others(c, n);
            let &[(b, _)] = &o[..] else { return Ok(None) };
            // `phenyldiazenecarbonitrile` (P-68.3.1.3.2)
            if let (false, "N", 0, false, &[(e, 2)]) = (self.opt.full, m.el(b), m.atoms[b].q, m.in_ring(b), &m.others(b, c)[..]) {
                if m.el(e) == "N" && m.atoms[e].q == 0 && !m.in_ring(e) && [c, n, b, e].iter().all(|&x| m.atoms[x].iso.is_none()) {
                    let ez = m.ez.get(&key(b, e)).map(|z| format!("({z})-")).unwrap_or_default();
                    return Ok(Some((rank::NITRILE + 1, format!("{ez}{}diazenecarbonitrile", Prefixes::new(self.tagged(&[(e, b, At::None)])?).text(false)))));
                }
            }
            // `[methyl(oxo)(phenyl)-lambda6-sulfanylidene]cyanamide`
            if let (false, "N", 0, false, &[(e, 2)]) = (self.opt.full, m.el(b), m.atoms[b].q, m.in_ring(b), &m.others(b, c)[..]) {
                return Ok(if m.ylidene_n(b) { Some((rank::NITRILE + 1, format!("{}cyanamide", self.sub(e, b, 2, None)?.enc()))) } else { None });
            }
            return Ok(match self.arm(c, b) {
                Arm::N(b) => {
                    let p = Prefixes::new(self.tagged(&[(b, c, self.sole_n())])?).text(false);
                    Some((rank::NITRILE + 1, format!("{p}cyanamide")))
                }
                Arm::Sr(s, r) => Some((rank::ESTER + 9, format!("{} thiocyanate", self.sub(r, s, 1, None)?.text))),
                Arm::Or(s, r) => Some((rank::ESTER + 9, format!("{} cyanate", self.sub(r, s, 1, None)?.text))),
                _ => None,
            });
        }
        if let Some(x) = if self.opt.full { None } else { self.biguanide(c)? } {
            return Ok(Some(x));
        }
        // `dicyclohexylmethanediimine` (P-62.3.1.1)
        if let (false, &[(a, 2), (b, 2)]) = (self.opt.full, &m.adj[c][..]) {
            let ok = |n: usize| m.el(n) == "N" && !m.in_ring(n) && m.atoms[n].q == 0 && m.atoms[n].iso.is_none() && m.others(n, c).iter().all(|x| x.1 == 1 && (m.is_c(x.0) || m.el(x.0) == "Si"));
            if m.el(a) != "N" || m.el(b) != "N" || !ok(a) || !ok(b) || m.atoms[c].iso.is_some() || m.ez.contains_key(&key(c, a)) || m.ez.contains_key(&key(c, b)) {
                return Ok(None);
            }
            let mut best = None;
            for (a, b) in [(a, b), (b, a)] {
                let v = self.tagged(&[(a, c, At::Tag("N".into())), (b, c, At::Tag("N'".into()))])?;
                let k = (Prefixes::new(v.clone()).low(), format!("{}methanediimine", Prefixes::new(if v.len() == 2 && v[0].1.text == v[1].1.text { v.into_iter().map(|x| (At::None, x.1)).collect() } else { self.drop_locants(v, 2) }).text(false)));
                if best.as_ref().is_none_or(|b| k < *b) {
                    best = Some(k);
                }
            }
            return Ok(best.map(|b| (rank::IMINE, b.1)));
        }
        let Some(k) = m.acyl(c) else { return Ok(None) };
        // `carbonyl dicyanide`, `formyl cyanide`, `dimethylcarbamoyl cyanide` (P-65.5.2.1)
        let cold = |a: usize| m.atoms[a].iso.is_none() && m.adj[a].iter().all(|x| m.atoms[x.0].iso.is_none());
        if !self.opt.full && !k.z.is_empty() && k.z.iter().all(|&z| m.is_cyano(z) && cold(z)) && k.z.len() + k.y.len() + usize::from(m.atoms[c].h) == 2 && m.atoms[k.x].q == 0 {
            let lone = m.adj[k.x].len() == 1;
            let hydrazone = m.hydrazine_partner(k.x).is_some_and(|b| m.adj[b].len() == 1 && m.adj[k.x].len() == 2);
            let t = match (m.el(k.x), &k.y[..]) {
                ("O", []) if lone && k.z.len() == 2 => "carbonyl dicyanide".to_string(),
                ("N", []) if lone && k.z.len() == 2 => "carbonimidoyl dicyanide".into(),
                ("N", []) if hydrazone && k.z.len() == 2 => "carbonohydrazonoyl dicyanide".into(),
                ("O", []) if lone => "formyl cyanide".into(),
                // `ethyl carbonocyanidate` (P-65.2.1.4)
                ("O" | "S", &[y]) if lone && !matches!(self.arm(c, y), Arm::N(_)) => return self.carbonic_pseudo(c, &self.arm(c, y), "cyanide", m.el(k.x) == "S"),
                ("O", &[y]) if lone => match self.arm(c, y) {
                    Arm::N(n) if m.adj[n].iter().all(|x| x.1 == 1) => format!("{}carbamoyl cyanide", Prefixes::new(self.tagged(&[(n, c, At::None)])?).text(false)),
                    _ => return Ok(None),
                },
                _ => return Ok(None),
            };
            return Ok(Some((rank::HALIDE + 7, t)));
        }
        if k.y.len() != 2 || !k.z.is_empty() {
            return Ok(None);
        }
        let xe = m.el(k.x).to_string();
        if let Some(x) = if self.opt.full || xe != "N" || m.atoms[k.x].q != 1 { None } else { self.guanidinium(c, &k)? } {
            return Ok(Some(x));
        }
        if xe == "N" && !m.plain_n(k.x) || xe != "N" && (m.adj[k.x].len() > 1 || m.atoms[k.x].q != 0) {
            return Ok(None);
        }
        // `di-tert-butyl dicarbonate` (P-65.2.3)
        if let (false, "O", Some((o, d))) = (self.opt.full, xe.as_str(), k.y.iter().find_map(|&o| match self.arm(c, o) { Arm::Or(o, d) => Some((o, d)), _ => None }.filter(|x| m.acyl(x.1).is_some()))) {
            let far = m.acyl(d).unwrap();
            let (p, q) = (k.y.iter().copied().find(|&y| y != o), far.y.iter().copied().find(|&y| y != o));
            if let (Some(p), Some(q), true, "O") = (p, q, far.y.len() == 2 && far.z.is_empty(), m.el(far.x)) {
                let plain = [c, d, o, p, q, k.x, far.x].iter().all(|&x| m.atoms[x].iso.is_none() && m.atoms[x].q == 0 && !m.in_ring(x));
                let arms = [self.arm(c, p), self.arm(d, q)];
                // `dicarbonic acid`, `tert-butyl hydrogen dicarbonate`
                let ok = |a: &Arm| matches!(a, Arm::Oh) || matches!(a, Arm::Or(_, r) if m.is_c_or_link(*r) && m.acyl(*r).is_none());
                if plain && arms.iter().any(|a| matches!(a, Arm::Oh)) && arms.iter().all(ok) {
                    return self.oxo_acid(&arms, "dicarbonic acid", "dicarbonate", 6);
                }
                if let [Arm::Or(p, r), Arm::Or(q, t)] = arms {
                    if plain && ![r, t].iter().any(|&x| m.acyl(x).is_some()) {
                        return Ok(Some((rank::ESTER + 3, format!("{} dicarbonate", self.words(&[(p, r, ""), (q, t, "")], 0)?))));
                    }
                }
            }
        }
        if let Some(x) = if self.opt.full { None } else { self.azane_carbonic(c)? } {
            return Ok(Some(x));
        }
        if let Some(x) = if self.opt.full { None } else { self.dinitrogen(c)? } {
            return Ok(Some(x));
        }
        if let Some(x) = if self.opt.full { None } else { self.selenocarbonate(c, k.x, &k.y)? } {
            return Ok(Some(x));
        }
        let (mut a, mut b) = (self.arm(c, k.y[0]), self.arm(c, k.y[1]));
        // 並び: ヒドラジン → N → ほか
        let w = |x: &Arm| match x {
            Arm::Hyd(..) => 0,
            Arm::N(_) => 1,
            Arm::Or(..) | Arm::Oh | Arm::Om => 2,
            Arm::Sr(..) | Arm::Sh | Arm::Sm => 3,
            Arm::Hal(_) => 4,
            Arm::Other(_) => 5,
        };
        if w(&a) > w(&b) {
            std::mem::swap(&mut a, &mut b);
        }
        // `ethyl carbonisocyanatidate`, `tert-butyl carbonazidate`, `carbonisocyanatidic chloride` (P-65.2.1.4, P-65.5)
        if let (Arm::Other(q), "O" | "S") = (&b, xe.as_str()) {
            if let Some(h) = self.pseudo(*q, c) {
                if let Some(t) = self.carbonic_pseudo(c, &a, h, xe == "S")? {
                    return Ok(Some(t));
                }
            }
        }
        let tag = |t: &str| At::Tag(t.into());
        let ez = if xe == "N" { m.ez.get(&key(c, k.x)).map(|z| format!("({z})-")).unwrap_or_default() } else { String::new() };
        // `carbonohydrazonic diamide` (P-66.4.2.2): =N-N の先の N
        let far = if xe == "N" && !self.opt.full { m.hydrazine_partner(k.x).filter(|&b| m.adj[b].iter().all(|x| x.1 == 1 || m.is_c(x.0))) } else { None };
        let imine = |l: &mut Vec<(usize, usize, At)>, t: &str| {
            if xe == "N" {
                l.push((far.unwrap_or(k.x), if far.is_some() { k.x } else { c }, At::Tag(t.into())));
            }
        };
        let num = |n: usize| At::Loc(Loc::num(n));
        // 母体に含まれる原子の同位体
        let mut inner = vec![c, k.x];
        for x in [&a, &b] {
            match x {
                Arm::N(n) => inner.push(*n),
                Arm::Hyd(n, o) => inner.extend([*n, *o]),
                _ => {}
            }
        }
        let iso = crate::text::nuclides(&m.nuclides(inner.into_iter()), 1);
        if m.adj[c].iter().any(|x| m.atoms[x.0].iso.is_some() && matches!(self.arm(c, x.0), Arm::Or(..) | Arm::Sr(..) | Arm::Hal(_) | Arm::Oh | Arm::Sh | Arm::Om | Arm::Sm) && x.0 != k.x) {
            return Ok(None);
        }
        // `hydrazine-1-` で始まる母体では、その後ろに書く
        let mk_dash = |p: String, base: &str| match base.strip_prefix("hydrazine-1-") {
            Some(b) if !iso.is_empty() => format!("{p}hydrazine-1-{iso}{b}"),
            _ => format!("{p}{base}"),
        };
        let mk = |p: Vec<(At, Sub)>, base: &str| format!("{ez}{}{}{base}", Prefixes::new(p).text(false), if base.is_empty() { "" } else { &iso });
        Ok(match (&a, &b) {
            // `carbamoyl isocyanate` (P-65.5.2.1)
            (Arm::N(p), Arm::Other(q)) if (xe == "O" || xe == "S") && !self.opt.full && m.pseudo_halide(*q, c).is_some_and(|w| w.1.iter().chain([q]).all(|&x| m.atoms[x].iso.is_none())) => {
                let w = m.pseudo_halide(*q, c).unwrap().0;
                let l = vec![(*p, c, self.sole_n())];
                Some((rank::HALIDE + 4, format!("{} {w}", mk(self.tagged(&l)?, if xe == "O" { "carbamoyl" } else { "carbamothioyl" }))))
            }
            (Arm::N(p), Arm::N(q)) => {
                let base = match xe.as_str() {
                    "O" => "urea",
                    "S" => "thiourea",
                    "Se" => "selenourea",
                    "Te" if !self.opt.full => "tellurourea",
                    "N" if far.is_some() => "carbonohydrazonic diamide",
                    "N" => "guanidine",
                    _ => return Ok(None),
                };
                // どちらを N にするか: ロカントが小さく、先に引用する基が小さいほう
                let mut best = None;
                for (p, q) in [(*p, *q), (*q, *p)] {
                    let mut l = vec![(p, c, tag("N")), (q, c, tag("N'"))];
                    imine(&mut l, "N''");
                    let v = self.tagged(&l)?;
                    let low = Prefixes::new(v.clone()).low();
                    let v = if xe == "N" || v.len() == 1 && !v[0].1.simple { v } else { self.drop_locants(v, 4) };
                    let k = (low, mk(v, base));
                    if best.as_ref().is_none_or(|b| k < *b) {
                        best = Some(k);
                    }
                }
                best.map(|b| (rank::AMIDE + 3 + u32::from(xe == "N"), b.1))
            }
            (Arm::Hyd(p, n2), Arm::N(q)) => {
                let mut l = vec![(*p, c, num(1)), (*n2, *p, num(2)), (*q, c, tag("N"))];
                imine(&mut l, "N'");
                let base = match xe.as_str() {
                    "O" => "hydrazine-1-carboxamide",
                    "S" => "hydrazine-1-carbothioamide",
                    "Se" if !self.opt.full => "hydrazine-1-carboselenoamide",
                    "Te" if !self.opt.full => "hydrazine-1-carbotelluroamide",
                    "N" if far.is_some() => "hydrazine-1-carbohydrazonamide",
                    "N" => "hydrazine-1-carboximidamide",
                    _ => return Ok(None),
                };
                Some((rank::AMIDE + 4, mk_dash(mk(self.tagged(&l)?, ""), base)))
            }
            (Arm::Hyd(p, n2), Arm::Hyd(q, n3)) if xe == "O" || xe == "S" || xe == "N" && !self.opt.full => {
                let mut l = vec![(*p, c, num(1)), (*n2, *p, num(2)), (*q, c, tag("N")), (*n3, *q, tag("N'"))];
                imine(&mut l, "N''");
                let base = match xe.as_str() {
                    "O" => "hydrazine-1-carbohydrazide",
                    "S" => "hydrazine-1-carbothiohydrazide",
                    _ if far.is_some() => "hydrazine-1-carbohydrazonohydrazide",
                    _ => "hydrazine-1-carboximidohydrazide",
                };
                Some((rank::HYDRAZIDE + 5, mk_dash(mk(self.tagged(&l)?, ""), base)))
            }
            (Arm::N(_) | Arm::Hyd(..), Arm::Or(..) | Arm::Oh | Arm::Om | Arm::Sr(..) | Arm::Sh | Arm::Sm) => {
                let mut l;
                let hyd = matches!(a, Arm::Hyd(..));
                match &a {
                    Arm::N(p) => {
                        // 陰イオン `tert-butyl(propyl)carbamate` は空白 1 つの違いでエステルに見える
                        let v = self.tagged(&[(*p, c, tag("N"))])?;
                        let like_ester = matches!(b, Arm::Om | Arm::Sm) && v.len() == 2 && v[0].1.text != v[1].1.text;
                        l = vec![(*p, c, if xe == "N" || like_ester { tag("N") } else { self.sole_n() })];
                        imine(&mut l, "N'");
                    }
                    Arm::Hyd(p, n2) => {
                        l = vec![(*p, c, num(1)), (*n2, *p, num(2))];
                        imine(&mut l, "N");
                    }
                    _ => unreachable!(),
                }
                let s = matches!(b, Arm::Sr(..) | Arm::Sh | Arm::Sm);
                let (mid, t) = match (xe.as_str(), s) {
                    ("O", false) => ("", ""),
                    ("O", true) => ("othio", "S"),
                    ("S", false) => ("othio", "O"),
                    ("S", true) => ("odithio", ""),
                    ("N", false) => ("imid", ""),
                    ("N", true) => ("imidothio", ""),
                    _ => return Ok(None),
                };
                let root = if hyd {
                    match mid {
                        "" => "hydrazine-1-carboxyl".to_string(),
                        "othio" => "hydrazine-1-carbothio".into(),
                        "odithio" => "hydrazine-1-carbodithio".into(),
                        x => format!("hydrazine-1-carbox{x}"),
                    }
                } else {
                    format!("carbam{}", if mid == "imid" || mid == "imidothio" { mid } else { mid })
                };
                let p = mk(self.tagged(&l)?, "");
                let j = |b: &str| if hyd { mk_dash(p.clone(), b) } else { format!("{p}{iso}{b}") };
                match &b {
                    Arm::Oh if mid.is_empty() => Some((rank::ACID + 6, j(&format!("{root}ic acid")))),
                    Arm::Sh if mid == "odithio" => Some((rank::ACID + 6, j(&format!("{root}ic acid")))),
                    // `carbamothioic O-acid`, `sodium carbamothioate`
                    Arm::Oh | Arm::Sh if mid == "othio" && !hyd && !self.opt.full => Some((rank::ACID + 6, j(&format!("{root}ic {t}-acid")))),
                    Arm::Om | Arm::Sm if mid == "othio" && !hyd && !self.opt.full => Some((rank::ANION_ACID + 3, j(&format!("{root}ate")))),
                    Arm::Om | Arm::Sm if mid != "othio" => Some((rank::ANION_ACID + 3, j(&format!("{root}ate")))),
                    Arm::Or(o, r) | Arm::Sr(o, r) => Some((rank::ESTER + 4, format!("{} {}", self.words(&[(*o, *r, t)], 0)?, j(&format!("{root}ate"))))),
                    _ => None,
                }
            }
            // `methyl N,N'-diphenylcarbamimidoselenoate`
            (Arm::N(p), Arm::Other(o)) if xe == "N" && far.is_none() && !self.opt.full && matches!(m.el(*o), "Se" | "Te") && !m.in_ring(*o) && m.atoms[*o].q == 0 && m.atoms[*o].iso.is_none() && m.adj[*o].len() == 2 => {
                let r = m.others(*o, c)[0].0;
                if !m.is_c_or_link(r) || m.is_acyl_c(r) {
                    return Ok(None);
                }
                let mut l = vec![(*p, c, tag("N"))];
                imine(&mut l, "N'");
                let base = if m.el(*o) == "Se" { "carbamimidoselenoate" } else { "carbamimidotelluroate" };
                Some((rank::ESTER + 4, format!("{} {}", self.words(&[(*o, r, "")], 0)?, mk(self.tagged(&l)?, base))))
            }
            // `carbonyl bromide chloride`
            (Arm::Hal(h), Arm::Hal(g)) if xe == "O" && h != g && !self.opt.full => Some((rank::HALIDE + 4, format!("carbonyl {} {}", h.min(g), h.max(g)))),
            // `carbonochloridic acid`
            (Arm::Oh, Arm::Hal(h)) if xe == "O" && !self.opt.full => Some((rank::ACID + rank::SULFURIC, format!("carbono{}ic acid", &h[..h.len() - 1]))),
            (Arm::Om, Arm::Hal(h)) if xe == "O" && !self.opt.full => Some((rank::ANION_ACID + rank::SULFURIC, format!("carbono{}ate", &h[..h.len() - 1]))),
            (Arm::Hal(h), Arm::Hal(g)) if xe == "O" && h == g && !self.opt.full => Some((rank::HALIDE + 4, format!("carbonyl di{h}"))),
            // チウラムジスルフィド: `(dimethylcarbamothioyl)sulfanyl dimethylcarbamodithioate`
            (Arm::N(p), Arm::Other(s)) if xe == "S" && !self.opt.full && m.el(*s) == "S" && !m.in_ring(*s) => {
                let &[(s2, 1)] = &m.others(*s, c)[..] else { return Ok(None) };
                let &[(c2, 1)] = &m.others(s2, *s)[..] else { return Ok(None) };
                if m.el(s2) != "S" || [*s, s2].iter().any(|&x| m.atoms[x].iso.is_some() || m.atoms[x].q != 0) || !m.acyl(c2).is_some_and(|k| m.el(k.x) == "S") {
                    return Ok(None);
                }
                let l = vec![(*p, c, self.sole_n())];
                Some((rank::ESTER + 4, format!("{} {}", self.sub(s2, *s, 1, None)?.text, mk(self.tagged(&l)?, "carbamodithioate"))))
            }
            (Arm::N(p), Arm::Hal(h)) if xe != "N" => {
                let l = vec![(*p, c, self.sole_n())];
                Some((rank::HALIDE + 4, format!("{} {h}", mk(self.tagged(&l)?, match xe.as_str() { "O" => "carbamoyl", "S" => "carbamothioyl", "Se" => "carbamoselenoyl", _ => "carbamotelluroyl" }))))
            }
            (Arm::Or(o, r), Arm::Hal(h)) | (Arm::Sr(o, r), Arm::Hal(h)) if xe == "O" || xe == "S" => {
                let s = matches!(a, Arm::Sr(..));
                let hal = match *h {
                    "chloride" => "chlorid",
                    "fluoride" => "fluorid",
                    "bromide" => "bromid",
                    _ => return Ok(None),
                };
                let (mid, t) = match (xe.as_str(), s) {
                    ("O", false) => ("", ""),
                    ("O", true) => ("othio", "S"),
                    ("S", false) => ("othio", "O"),
                    _ => ("odithio", ""),
                };
                Some((rank::ESTER + 5, format!("{} {iso}carbono{hal}{mid}ate", self.words(&[(*o, *r, t)], 0)?)))
            }
            (Arm::Or(..) | Arm::Oh | Arm::Om | Arm::Sr(..) | Arm::Sh | Arm::Sm, Arm::Or(..) | Arm::Oh | Arm::Om | Arm::Sr(..) | Arm::Sh | Arm::Sm) if xe != "N" => {
                let (mut rs, mut h, mut neg, mut nsulf) = (vec![], 0, 0, usize::from(xe == "S"));
                let mut single_s = 0;
                for x in [&a, &b] {
                    match x {
                        Arm::Or(o, r) => rs.push((*o, *r, "O")),
                        Arm::Sr(o, r) => {
                            single_s += 1;
                            rs.push((*o, *r, "S"))
                        }
                        Arm::Oh => h += 1,
                        Arm::Om => neg += 1,
                        Arm::Sm => {
                            single_s += 1;
                            neg += 1
                        }
                        Arm::Sh => {
                            single_s += 1;
                            h += 1
                        }
                        _ => return Ok(None),
                    }
                }
                nsulf += single_s;
                let base = ["carbonate", "carbonothioate", "carbonodithioate", "carbonotrithioate"][nsulf];
                if nsulf == 0 || nsulf == 3 {
                    rs.iter_mut().for_each(|r| r.2 = "");
                }
                // `potassium O-ethyl carbonodithioate` (キサントゲン酸塩), `disodium carbonotrithioate`
                if nsulf != 0 && h + neg > 0 && self.opt.full || xe != "O" && xe != "S" {
                    return Ok(None);
                }
                if rs.is_empty() && nsulf > 0 && neg == 0 && !self.opt.full {
                    // `carbonothioic S-acid`, `carbonothioic O,O-acid` (P-65.2.1.5)
                    let mut l: Vec<&str> = [&a, &b].iter().map(|x| if matches!(x, Arm::Sh) { "S" } else { "O" }).collect();
                    l.sort();
                    let l = if (nsulf, &l[..]) == (1, &["O", "S"]) { "S".to_string() } else { l.join(",") };
                    let t = ["", "thio", "dithio", "trithio"][nsulf];
                    return Ok(Some((rank::ACID + 7, if nsulf == 3 { "carbonotrithioic acid".into() } else { format!("carbono{t}ic {l}-acid") })));
                }
                if rs.is_empty() && nsulf > 0 {
                    return Ok(if nsulf == 3 && neg == 2 { Some((rank::ANION_ACID + 4, base.into())) } else { None });
                }
                if rs.is_empty() {
                    return Ok(Some((rank::ACID + 7, match (h, neg) { (2, _) => "carbonic acid".into(), (1, 1) => "hydrogen carbonate".into(), _ => "carbonate".into() })));
                }
                let r = if neg > 0 { rank::ANION_ACID + 4 } else if h > 0 { rank::ACID + 7 } else { rank::ESTER + 3 };
                // `O-ethyl S-hydrogen carbonothioate`: 書かなければ C=S の O-酸
                let sh = h == 1 && xe == "O" && [&a, &b].iter().any(|x| matches!(x, Arm::Sh));
                let words = self.words(&rs, h)?;
                Some((r, format!("{} {iso}{base}", if sh { words.replace(" hydrogen", " S-hydrogen") } else { words })))
            }
            _ => None,
        })
    }

    /// Se, Te を含む炭酸・カルバミン酸のエステル: `O-ethyl Se-methyl carbonoselenoate`, `Se-methyl dimethylcarbamoselenoate`。
    fn selenocarbonate(&self, c: usize, x: usize, y: &[usize]) -> R<Option<(u32, String)>> {
        let m = self.m;
        let plain = |a: usize| m.atoms[a].q == 0 && m.atoms[a].h == 0 && m.atoms[a].iso.is_none() && !m.in_ring(a) && matches!(m.el(a), "O" | "S" | "Se" | "Te");
        let heavy = |a: usize| matches!(m.el(a), "Se" | "Te");
        if !plain(x) || !(heavy(x) || y.iter().any(|&a| heavy(a))) || m.atoms[c].iso.is_some() {
            return Ok(None);
        }
        let (mut rs, mut ns) = (Vec::new(), Vec::new());
        for &a in y {
            if plain(a) && m.adj[a].len() == 2 && m.is_c_or_link(m.others(a, c)[0].0) && !m.is_acyl_c(m.others(a, c)[0].0) {
                rs.push((a, m.others(a, c)[0].0, m.el(a)));
            } else if m.plain_n(a) && m.hydrazine_partner(a).is_none() && m.adj[a].iter().all(|x| x.1 == 1) {
                ns.push(a);
            } else {
                return Ok(None);
            }
        }
        if rs.is_empty() {
            return Ok(None);
        }
        let count = |e: &str| usize::from(m.el(x) == e) + rs.iter().filter(|r| r.2 == e).count();
        let mid: String = [("Se", "seleno"), ("Te", "telluro"), ("S", "thio")].iter().filter(|k| count(k.0) > 0).map(|k| format!("{}{}", di(count(k.0)), k.1)).collect();
        // 3 つ (カルバミン酸では 2 つ) とも同じ元素なら、どこに付くか書かなくてよい
        if count(m.el(x)) == rs.len() + 1 {
            rs.iter_mut().for_each(|r| r.2 = "");
        }
        let n = Prefixes::new(self.tagged(&ns.iter().map(|&n| (n, c, self.sole_n())).collect::<Vec<_>>())?).text(false);
        let root = if ns.is_empty() { "carbono" } else { "carbamo" };
        Ok(Some((rank::ESTER + if ns.is_empty() { 3 } else { 4 }, format!("{} {n}{root}{mid}ate", self.words(&rs, 0)?))))
    }

    /// C=X (X は O か S) の X が硫黄か、と残りの 2 つのヘテロ原子。
    fn carbonic_end(&self, c: usize) -> Option<(bool, [usize; 2])> {
        let m = self.m;
        let k = m.acyl(c)?;
        let &[p, q] = &k.y[..] else { return None };
        let ok = k.z.is_empty() && matches!(m.el(k.x), "O" | "S") && m.adj[k.x].len() == 1 && m.atoms[k.x].q == 0;
        (ok && [c, k.x, p, q].iter().all(|&x| m.atoms[x].iso.is_none())).then_some((m.el(k.x) == "S", [p, q]))
    }

    /// 橋 (N, O, S, S-S) でつながった反対の端: (手前のヘテロ原子, 橋の原子, 向こうの炭素, 向こうのヘテロ原子, 橋の長さ)。
    fn dicarbonic_far(&self, c: usize) -> Option<(usize, usize, usize, usize, usize)> {
        let m = self.m;
        let end = |c: usize| self.carbonic_end(c);
        let chain = |x: usize| matches!(m.el(x), "O" | "S") && m.adj[x].len() == 2 && m.atoms[x].q == 0 && !m.in_ring(x);
        let (_, [p, q]) = end(c)?;
        let mut hits = Vec::new();
        for (a, mid) in [(p, q), (q, p)] {
            let imido = m.el(mid) == "N" && m.plain_n(mid) && !m.in_ring(mid) && m.others(mid, c).iter().all(|x| x.1 == 1 && m.is_c_or_link(x.0));
            if !imido && !chain(mid) {
                continue;
            }
            for (d, _) in m.others(mid, c) {
                let (near, d, n) = if m.el(mid) == "S" && m.el(d) == "S" && chain(d) { (d, m.others(d, mid)[0].0, 2) } else { (mid, d, 1) };
                if let Some((_, [x, y])) = end(d).filter(|e| e.1.contains(&near)) {
                    hits.push((a, mid, d, if x == near { y } else { x }, n));
                }
            }
        }
        if let [x] = hits[..] { Some(x) } else { None }
    }

    /// 二炭酸の橋や C=O の酸素を替えた酸のエステルとアミド (P-65.2.3.1.2, P-66.1.6.1.4, P-66.1.6.3):
    /// `di-tert-butyl 2-methyl-2-imidodicarbonate`, `N1-methyl-2-imido-1-thiodicarbonic diamide`,
    /// `N1,N1,N3,N3-tetramethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide`。
    fn dicarbonic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        let Some((a, mid, d, b, n)) = self.dicarbonic_far(c) else { return Ok(None) };
        let end = |c: usize| self.carbonic_end(c);
        let thio = |c: usize| end(c).is_some_and(|e| e.0);
        let bridge = match (m.el(mid), n) {
            ("N", _) => "2-imido",
            (_, 2) => "2-dithioperoxy",
            _ => "",
        };
        let arms = [self.arm(c, a), self.arm(d, b)];
        if let [Arm::N(_), Arm::N(_)] = arms {
            let single = |n: usize, c: usize| m.others(n, c).iter().all(|x| x.1 == 1 && end(x.0).is_none());
            // 3 つ以上つながった尿素はここでは扱わない
            if ![(a, c), (b, d)].iter().all(|&(n, c)| m.plain_n(n) && !m.in_ring(n) && single(n, c)) {
                return Ok(None);
            }
            let mut best = None;
            for (a, c, b, d) in [(a, c, b, d), (b, d, a, c)] {
                let l: Vec<&str> = [(thio(c), "1"), (m.el(mid) == "S" && n == 1, "2"), (thio(d), "3")].into_iter().filter(|x| x.0).map(|x| x.1).collect();
                let mut v = self.tagged(&[(a, c, At::Tag("N1".into())), (b, d, At::Tag("N3".into()))])?;
                if m.el(mid) == "N" {
                    for (r, o) in m.others(mid, c).into_iter().filter(|x| x.0 != d) {
                        v.push((At::Loc(Loc::num(2)), self.sub(r, mid, o, None)?));
                    }
                }
                let low = Prefixes::new(v.clone()).low();
                let mut parts = vec![Prefixes::new(v).text(false), bridge.to_string()];
                if !l.is_empty() {
                    parts.push(format!("{}-{}thio", l.join(","), di(l.len())));
                }
                parts.retain(|x| !x.is_empty());
                let k = (l, low, format!("{}dicarbonic diamide", parts.join("-")));
                if best.as_ref().is_none_or(|b| k < *b) {
                    best = Some(k);
                }
            }
            return Ok(best.map(|b| (rank::AMIDE + 3, b.2)));
        }
        // エステルは C=O で、橋が N か S のもの (酸素の橋は `dicarbonate`)
        let bridge = match (m.el(mid), n) {
            ("N", _) => "2-imido",
            ("S", 1) => "2-thio",
            _ => return Ok(None),
        };
        let ok = |a: &Arm| matches!(a, Arm::Oh) || matches!(a, Arm::Or(_, r) if m.is_c_or_link(*r) && m.acyl(*r).is_none());
        if thio(c) || thio(d) || !arms.iter().all(ok) {
            return Ok(None);
        }
        let mut v = Vec::new();
        if m.el(mid) == "N" {
            for (r, o) in m.others(mid, c).into_iter().filter(|x| x.0 != d) {
                v.push((At::Loc(Loc::num(2)), self.sub(r, mid, o, None)?));
            }
        }
        let t = Prefixes::new(v).text(false);
        let base = format!("{t}{}{bridge}dicarbon", if t.is_empty() { "" } else { "-" });
        if arms.iter().any(|a| matches!(a, Arm::Oh)) {
            return self.oxo_acid(&arms, &format!("{base}ic acid"), &format!("{base}ate"), 6);
        }
        let rs: Vec<(usize, usize, &str)> = arms.iter().filter_map(|a| if let Arm::Or(o, r) = a { Some((*o, *r, "")) } else { None }).collect();
        Ok(Some((rank::ESTER + 3, format!("{} {base}ate", self.words(&rs, 0)?))))
    }

    /// 縮合したグアニジン `N'1-ethyl-N1,N1-diphenylimidodicarbonimidic diamide` (P-66.4.1.2.2)。
    fn biguanide(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let plain = |n: usize| m.el(n) == "N" && m.plain_n(n) && !m.in_ring(n) && m.others(n, n).iter().all(|x| x.1 == 1);
        // グアニジン型の炭素の 2 つの窒素
        let urea = |c: usize| -> Option<[usize; 2]> {
            let k = m.acyl(c)?;
            let &[p, q] = &k.y[..] else { return None };
            let x = m.plain_n(k.x) && !m.in_ring(k.x) && !m.ez.contains_key(&key(c, k.x)) && m.others(k.x, c).iter().all(|x| x.1 == 1);
            (k.z.is_empty() && x && [c, k.x, p, q].iter().all(|&x| m.atoms[x].iso.is_none()) && plain(p) && plain(q)).then_some([p, q])
        };
        let Some([p, q]) = urea(c) else { return Ok(None) };
        let mut hits = Vec::new();
        for (a, mid) in [(p, q), (q, p)] {
            for (d, _) in m.others(mid, c) {
                if let Some([x, y]) = urea(d) {
                    hits.push((a, mid, d, if x == mid { y } else { x }));
                }
            }
        }
        // 3 つ以上つながったものはここでは扱わない
        let &[(a, mid, d, b)] = &hits[..] else { return Ok(None) };
        if m.others(b, d).iter().any(|x| urea(x.0).is_some()) {
            return Ok(None);
        }
        // 2 つ以上あれば `bis{N-[…carbamimidoyl]guanidine}` のほうが短い。ヒドラジンの母体はそのまま
        let guanidine = |x: usize| m.is_c(x) && m.adj[x].len() == 3 && !m.in_ring(x) && m.adj[x].iter().all(|y| m.el(y.0) == "N");
        let ns = [Some(a), Some(b), Some(mid), m.acyl(c).map(|k| k.x), m.acyl(d).map(|k| k.x)];
        // (`single` は倍数名の 1 単位を名付けるときにも立つ)
        if self.opt.single || (0..m.atoms.len()).any(|x| x != c && x != d && guanidine(x)) || ns.into_iter().flatten().any(|n| m.adj[n].iter().any(|x| m.el(x.0) == "N")) {
            return Ok(None);
        }
        let mut best = None;
        for (a, c, b, d) in [(a, c, b, d), (b, d, a, c)] {
            let mut l = vec![(a, c, At::Tag("N1".into())), (b, d, At::Tag("N3".into()))];
            l.extend([(c, "N'1"), (d, "N'3")].into_iter().filter_map(|(c, t)| Some((m.acyl(c)?.x, c, At::Tag(t.into())))));
            let mut v = self.tagged(&l)?;
            for (r, o) in m.others(mid, c).into_iter().filter(|x| x.0 != d) {
                v.push((At::Loc(Loc::num(2)), self.sub(r, mid, o, None)?));
            }
            let k = (Prefixes::new(v.clone()).low(), Prefixes::new(v).text(false));
            if best.as_ref().is_none_or(|b| k < *b) {
                best = Some(k);
            }
        }
        Ok(best.map(|b| (rank::AMIDE + 4, format!("{}imidodicarbonimidic diamide", b.1))))
    }

    /// `diethyl diazene-1,2-dicarboxylate`, `N1,N2-dimethylhydrazine-1,2-dicarboxamide`, `ethyl phenyldiazenecarboxylate`。
    fn dinitrogen(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // 炭酸型の炭素 `c` の N と、残りの腕
        let end = |c: usize, n: usize| -> Option<(String, Arm)> {
            let k = m.acyl(c)?;
            let x = m.el(k.x);
            if k.y.len() != 2 || !k.z.is_empty() || x != "O" && x != "S" || m.adj[k.x].len() != 1 || m.atoms[c].iso.is_some() || m.atoms[k.x].iso.is_some() {
                return None;
            }
            let o = *k.y.iter().find(|&&y| y != n)?;
            (k.y.contains(&n) && m.atoms[o].iso.is_none()).then(|| (x.to_string(), self.arm(c, o)))
        };
        let plain = |n: usize| m.el(n) == "N" && !m.in_ring(n) && m.atoms[n].q == 0 && m.atoms[n].iso.is_none();
        let Some((n1, n2, azo)) = m.adj[c].iter().filter(|x| x.1 == 1 && plain(x.0)).find_map(|&(n, _)| {
            let far = m.others(n, c);
            let &(p, o) = far.iter().find(|x| plain(x.0))?;
            let single = far.iter().all(|x| x.1 == 1) && m.others(p, n).iter().all(|x| x.1 == 1);
            (o == 2 || single && m.others(p, n).iter().any(|x| end(x.0, p).is_some())).then_some((n, p, o == 2))
        }) else {
            return Ok(None);
        };
        let Some((x, a)) = end(c, n1) else { return Ok(None) };
        let far = m.others(n2, n1).iter().find_map(|e| end(e.0, n2).map(|r| (e.0, r)));
        let hyd = if azo { "diazene" } else { "hydrazine" };
        let ez = m.ez.get(&key(n1, n2)).map(|z| format!("({z})-")).unwrap_or_default();
        let num = |n: usize| At::Loc(Loc::num(n));
        let tag = |t: &str| At::Tag(t.into());
        // 両端とも同じ種類の酸の誘導体
        if let Some((d, (y, b))) = far.filter(|f| f.1.0 == x) {
            match (&a, &b) {
                (Arm::Or(o, r), Arm::Or(p, t)) if x == "O" => {
                    let same = self.sub(*r, *o, 1, None)?.text == self.sub(*t, *p, 1, None)?.text;
                    let mut best = None;
                    for (n1, n2, c, d, o, r, p, t) in [(n1, n2, c, d, *o, *r, *p, *t), (n2, n1, d, c, *p, *t, *o, *r)] {
                        let v = self.tagged(&[(n1, c, num(1)), (n2, d, num(2))])?;
                        let w = self.words(&if same { [(o, r, ""), (p, t, "")] } else { [(o, r, "1"), (p, t, "2")] }, 0)?;
                        let k = (Prefixes::new(v.clone()).low(), format!("{w} {ez}{}{hyd}-1,2-dicarboxylate", Prefixes::new(v).text(false)));
                        if best.as_ref().is_none_or(|b| k < *b) {
                            best = Some(k);
                        }
                    }
                    return Ok(best.map(|b| (rank::ESTER + 4, b.1)));
                }
                (Arm::N(p), Arm::N(q)) => {
                    let mut best = None;
                    for (n1, n2, c, d, p, q) in [(n1, n2, c, d, *p, *q), (n2, n1, d, c, *q, *p)] {
                        let v = self.tagged(&[(p, c, tag("N1")), (q, d, tag("N2")), (n1, c, num(1)), (n2, d, num(2))])?;
                        let k = (Prefixes::new(v.clone()).low(), format!("{ez}{}{hyd}-1,2-dicarbo{}amide", Prefixes::new(v).text(false), if y == "O" { "x" } else { "thio" }));
                        if best.as_ref().is_none_or(|b| k < *b) {
                            best = Some(k);
                        }
                    }
                    return Ok(best.map(|b| (rank::AMIDE + 4, b.1)));
                }
                (Arm::Oh, Arm::Oh) if x == "O" => {
                    let v = self.tagged(&[(n1, c, num(1)), (n2, d, num(2))])?;
                    return Ok(Some((rank::ACID + 6, format!("{ez}{}{hyd}-1,2-dicarboxylic acid", Prefixes::new(v).text(false)))));
                }
                _ => {}
            }
        }
        if !azo {
            return Ok(None);
        }
        let mut l = vec![(n2, n1, num(2))];
        let th = if x == "O" { "" } else { "thio" };
        let (r, w, t) = match &a {
            Arm::Or(o, r) if x == "O" => (rank::ESTER + 4, format!("{} ", self.words(&[(*o, *r, "")], 0)?), "carboxylate".to_string()),
            Arm::N(p) => {
                l.push((*p, c, tag("N")));
                (rank::AMIDE + 4, String::new(), if th.is_empty() { "carboxamide".into() } else { "carbothioamide".into() })
            }
            // `N',2-diphenyldiazenecarbothiohydrazide` (P-68.3.1.3.4)
            Arm::Hyd(p, q) => {
                l.extend([(*p, c, tag("N")), (*q, *p, tag("N'"))]);
                (rank::HYDRAZIDE + 5, String::new(), format!("carbo{th}hydrazide"))
            }
            _ => return Ok(None),
        };
        let v = self.tagged(&l)?;
        let v = if matches!(a, Arm::Or(..)) { self.drop_locants(v, 1) } else { v };
        Ok(Some((r, format!("{w}{ez}{}diazene{t}", Prefixes::new(v).text(false)))))
    }

    fn sulfuric(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let ox: Vec<usize> = m.adj[c].iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.atoms[x.0].q == 0).map(|x| x.0).collect();
        let y: Vec<usize> = m.adj[c].iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
        if let Some(x) = self.sulfurothioic(c)? {
            return Ok(Some(x));
        }
        let s4 = ox.len() == 1 && m.adj[c].len() == 3 && m.atoms[c].h == 0 && !self.opt.full;
        if !(ox.len() == 2 && m.adj[c].len() == 4 || s4) || y.len() != 2 {
            return Ok(None);
        }
        // `N,N-dimethylsulfuric diamide` (P-67.1.2.6.1), `dimethyl sulfite`
        if let (false, Arm::N(p), Arm::N(q)) = (self.opt.full, self.arm(c, y[0]), self.arm(c, y[1])) {
            let mut best = None;
            for (p, q) in [(p, q), (q, p)] {
                let v = self.tagged(&[(p, c, At::Tag("N".into())), (q, c, At::Tag("N'".into()))])?;
                let k = (Prefixes::new(v.clone()).low(), Prefixes::new(self.drop_all(v, 4)).text(false));
                if best.as_ref().is_none_or(|b| k < *b) {
                    best = Some(k);
                }
            }
            return Ok(best.map(|b| (rank::AMIDE + 8, format!("{}sulfur{} diamide", b.1, if s4 { "ous" } else { "ic" }))));
        }
        if s4 {
            return match (self.arm(c, y[0]), self.arm(c, y[1])) {
                (a @ (Arm::Oh | Arm::Om | Arm::Or(..)), b @ (Arm::Oh | Arm::Om | Arm::Or(..))) => {
                    // `ethyl methyl (R)-sulfite`
                    let ate = m.atoms[c].rs.map_or("sulfite".into(), |r| format!("({r})-sulfite"));
                    self.oxo_acid(&[a, b], "sulfurous acid", &ate, rank::SULFUROUS)
                }
                _ => Ok(None),
            };
        }
        let (mut a, mut b) = (self.arm(c, y[0]), self.arm(c, y[1]));
        // `benzenesulfonic anhydride` (P-65.7.8.1), `methanesulfonic thioanhydride`, `… dithioperoxyanhydride`
        if let (false, &[o], &[r]) = (self.opt.full, &y.iter().copied().filter(|&b| m.el(b) == "O" || self.thread(b)).collect::<Vec<_>>()[..], &y.iter().copied().filter(|&b| m.is_c(b)).collect::<Vec<_>>()[..]) {
            let near = o;
            let (o, s, class) = if m.el(o) == "S" {
                let b = m.others(o, c)[0].0;
                if self.thread(b) { (b, m.others(b, o)[0].0, "dithioperoxyanhydride") } else { (o, b, "thioanhydride") }
            } else {
                let Arm::Or(_, s) = self.arm(c, o) else { return Ok(None) };
                (o, s, "anhydride")
            };
            let far = m.others(s, o);
            let dioxo = far.iter().filter(|x| x.1 == 2 && m.el(x.0) == "O").count() == 2;
            if m.el(s) != "S" || m.in_ring(s) || !dioxo || far.len() != 3 || !far.iter().any(|x| m.is_c(x.0)) || !m.is_c(r) || m.atoms[o].iso.is_some() {
                return Ok(None);
            }
            let word = |s: usize, o: usize| -> R<Option<(String, bool)>> {
                let q = self.sub(s, o, 1, None)?;
                let r = m.adj[s].iter().map(|x| x.0).find(|&r| m.is_c(r)).unwrap_or(s);
                let bare = self.sub(r, s, 1, None).is_ok_and(|q| q.unit || q.simple);
                Ok(q.text.strip_suffix("sulfonyl").map(|t| (format!("{t}sulfonic"), !bare)))
            };
            let (Some(p), Some(q)) = (word(c, near)?, word(s, o)?) else { return Ok(None) };
            let k = match class { "anhydride" | "thioanhydride" => rank::ANHYDRIDE + 1, _ => rank::PEROXYANHYDRIDE };
            return Ok(Some((k, crate::name::anhydride_words([p, q], class))));
        }
        if matches!(b, Arm::N(_)) {
            std::mem::swap(&mut a, &mut b);
        }
        // `sulfurisocyanatidic chloride`, `sulfuryl diazide`, `N,N-dimethylsulfamoyl azide` (P-67.1.2.5.1)
        let other = |x: &Arm| if let Arm::Other(q) = x { self.pseudo(*q, c) } else { None };
        match (other(&a), other(&b)) {
            (Some(h), Some(g)) if h == g => return Ok(Some((rank::HALIDE + 10, format!("sulfuryl di{h}")))),
            (Some(h), None) | (None, Some(h)) => {
                let x = if other(&a).is_some() { &b } else { &a };
                let hot = m.adj[c].iter().any(|x| m.atoms[x.0].iso.is_some());
                return Ok(match x {
                    _ if hot => None,
                    Arm::N(n) => Some((rank::HALIDE + 10, format!("{}sulfamoyl {h}", Prefixes::new(self.tagged(&[(*n, c, At::Tag("N".into()))])?).text(false)))),
                    Arm::Hal(g) => infix("sulfur", h, 1, "ic").map(|t| (rank::HALIDE + 10, format!("{t} {g}"))),
                    Arm::Or(o, r) => match infix("sulfur", h, 1, "ate") {
                        Some(t) => Some((rank::ESTER + rank::SULFAMIC, format!("{} {t}", self.words(&[(*o, *r, "")], 0)?))),
                        None => None,
                    },
                    _ => None,
                });
            }
            _ => {}
        }
        Ok(match (&a, &b) {
            (Arm::N(n), Arm::Oh | Arm::Om | Arm::Or(..)) | (Arm::N(n), Arm::Hal(_)) if !(self.opt.full && matches!(b, Arm::Hal(_))) => {
                let p = Prefixes::new(self.tagged(&[(*n, c, self.sole_n())])?).text(false);
                match b {
                    Arm::Hal(h) => {
                        let p = Prefixes::new(self.tagged(&[(*n, c, At::Tag("N".into()))])?).text(false);
                        Some((rank::HALIDE + 10, format!("{p}sulfamoyl {h}")))
                    }
                    Arm::Oh => Some((rank::ACID + rank::SULFAMIC, format!("{p}sulfamic acid"))),
                    Arm::Om => Some((rank::ANION_ACID + rank::SULFAMIC, format!("{p}sulfamate"))),
                    Arm::Or(o, r) => Some((rank::ESTER + rank::SULFAMIC, format!("{} {p}sulfamate", self.words(&[(o, r, "")], 0)?))),
                    _ => None,
                }
            }
            (Arm::Oh | Arm::Om | Arm::Or(..), Arm::Oh | Arm::Om | Arm::Or(..)) => self.oxo_acid(&[a, b], "sulfuric acid", "sulfate", rank::SULFURIC)?,
            // `methyl sulfurochloridate`
            (Arm::Or(o, r), Arm::Hal(h)) | (Arm::Hal(h), Arm::Or(o, r)) if !self.opt.full && matches!(*h, "chloride" | "fluoride") => Some((rank::ESTER + rank::SULFAMIC, format!("{} sulfuro{}ate", self.words(&[(*o, *r, "")], 0)?, &h[..h.len() - 1]))),
            // `sulfurochloridic acid`, `sulfurofluoridate`
            (Arm::Oh, Arm::Hal(h)) | (Arm::Hal(h), Arm::Oh) if !self.opt.full && matches!(*h, "chloride" | "fluoride") => Some((rank::ACID + rank::SULFAMIC, format!("sulfuro{}ic acid", &h[..h.len() - 1]))),
            (Arm::Om, Arm::Hal(h)) | (Arm::Hal(h), Arm::Om) if !self.opt.full && matches!(*h, "chloride" | "fluoride") => Some((rank::ANION_ACID + rank::SULFAMIC, format!("sulfuro{}ate", &h[..h.len() - 1]))),
            _ => None,
        })
    }

    /// `S-ethyl O-hydrogen sulfurothioate` (Bunte 塩), `O-ethyl O-hydrogen sulfurothioate` (P-67.1.2.3)。
    fn sulfurothioic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full || m.atoms[c].rs.is_some() || m.atoms[c].iso.is_some() || m.adj[c].len() != 4 {
            return Ok(None);
        }
        let (mut thio, mut oxo, mut neg) = (0, 0, 0);
        let (mut rs, mut hs) = (vec![], vec![]);
        for &(b, o) in &m.adj[c] {
            if m.atoms[b].iso.is_some() || m.in_ring(b) {
                return Ok(None);
            }
            if o == 2 {
                match m.el(b) {
                    "O" if m.adj[b].len() == 1 && m.atoms[b].q == 0 => oxo += 1,
                    "S" if m.adj[b].len() == 1 && m.atoms[b].q == 0 => thio += 1,
                    _ => return Ok(None),
                }
                continue;
            }
            match self.arm(c, b) {
                Arm::Oh => hs.push("O"),
                Arm::Sh => {
                    thio += 1;
                    hs.push("S")
                }
                Arm::Om => neg += 1,
                Arm::Sm => {
                    thio += 1;
                    neg += 1
                }
                Arm::Or(o, r) if m.is_c_or_link(r) && m.acyl(r).is_none() => rs.push((o, r, "O")),
                Arm::Sr(s, r) if m.is_c_or_link(r) && m.acyl(r).is_none() => {
                    thio += 1;
                    rs.push((s, r, "S"))
                }
                _ => return Ok(None),
            }
        }
        if thio != 1 || oxo == 0 || rs.is_empty() || rs.len() + hs.len() + neg != 2 {
            return Ok(None);
        }
        let mut w = self.words(&rs, 0)?;
        if let [e] = hs[..] {
            w.push_str(&format!(" {e}-hydrogen"));
        }
        let k = if neg > 0 { rank::ANION_ACID } else if hs.is_empty() { rank::ESTER } else { rank::ACID };
        Ok(Some((k + rank::SULFURIC, format!("{w} sulfurothioate"))))
    }

    /// (HO)2P(O)-P(O)(OH)2 の反対の端。
    fn hypo_far(&self, c: usize) -> Option<usize> {
        let m = self.m;
        let mut it = m.adj[c].iter().filter(|x| x.1 == 1 && m.el(x.0) == "P" && !m.in_ring(x.0)).map(|x| x.0);
        it.next().filter(|_| it.next().is_none())
    }

    /// `hypodiphosphoric acid`, `tetramethyl hypodiphosphate` (P-67.2.1)。
    fn hypodiphosphoric(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let Some(d) = self.hypo_far(c) else { return Ok(None) };
        let mut arms = vec![];
        for p in [c, d] {
            if m.atoms[p].q != 0 || m.atoms[p].h != 0 || m.atoms[p].rs.is_some() || m.atoms[p].iso.is_some() || m.in_ring(p) || m.adj[p].len() != 4 {
                return Ok(None);
            }
            for &(b, o) in m.adj[p].iter().filter(|x| m.el(x.0) != "P") {
                match (o, self.arm(p, b)) {
                    _ if m.atoms[b].iso.is_some() => return Ok(None),
                    (2, _) if m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == 0 => {}
                    (1, a @ (Arm::Oh | Arm::Om)) => arms.push(a),
                    (1, a @ Arm::Or(_, r)) if m.is_c_or_link(r) => arms.push(a),
                    _ => return Ok(None),
                }
            }
        }
        // 混ざると位置が決まらない
        let same = |f: &dyn Fn(&Arm) -> bool| arms.iter().all(f);
        if arms.len() != 4 || !(same(&|a| matches!(a, Arm::Oh)) || same(&|a| matches!(a, Arm::Om)) || same(&|a| matches!(a, Arm::Or(..)))) {
            return Ok(None);
        }
        if let Some(x) = self.oxo_acid(&arms, "hypodiphosphoric acid", "hypodiphosphate", rank::DIPHOSPHORIC)? {
            // 基が 2 種類以上なら書かない
            return Ok((x.1.split(' ').count() <= 2 || !x.1.ends_with("ate")).then_some(x));
        }
        Ok(None)
    }

    /// `N,P,P-triphenylphosphinimidic chloride`, `trimethyl N-phenylphosphorimidate`,
    /// `N,N,N',N',N'',N'',N'''-heptamethylphosphorimidic triamide` (P-67.1.2.4.1.1, P-67.1.2.5.1)。
    fn phosphorimidic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if m.atoms[c].rs.is_some() || m.adj[c].iter().any(|x| m.atoms[x.0].iso.is_some()) {
            return Ok(None);
        }
        let (mut imino, mut subs, mut ns, mut rs, mut hal, mut oh) = (None, vec![], vec![], vec![], vec![], 0);
        for &(b, o) in &m.adj[c] {
            if o == 2 {
                let plain = m.el(b) == "N" && m.atoms[b].q == 0 && !m.in_ring(b) && m.others(b, c).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) && !m.ez.contains_key(&key(c, b));
                if !plain || imino.replace(b).is_some() {
                    return Ok(None);
                }
                continue;
            }
            if let Some(w) = self.pseudo(b, c).filter(|w| *w != "cyanide") {
                hal.push(w);
                continue;
            }
            match self.arm(c, b) {
                Arm::Other(b) if m.is_c_or_link(b) || m.is_ring_n(b) && m.atoms[b].q == 0 => subs.push(b),
                Arm::N(n) if m.others(n, c).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) => ns.push(n),
                Arm::Hal(h) if h != "iodide" => hal.push(h),
                Arm::Or(o, r) if m.is_c(r) && !m.is_acyl_c(r) => rs.push((o, r, "")),
                Arm::Oh => oh += 1,
                _ => return Ok(None),
            }
        }
        let Some(imino) = imino else { return Ok(None) };
        let k = 3 - subs.len().min(3);
        let (root, r) = match k {
            3 => ("phosphorimid", rank::PHOSPHORIC),
            2 => ("phosphonimid", rank::PHOSPHONIC),
            1 => ("phosphinimid", rank::PHOSPHINIC),
            _ => return Ok(None),
        };
        let mut v = Vec::new();
        for s in subs {
            v.push((At::Tag("P".into()), self.sub(s, c, 1, None)?));
        }
        // アミドの N の番号: 置換基の多いものから、イミドの N が最後
        ns.sort_by_key(|&x| std::cmp::Reverse(m.adj[x].len()));
        let n: Vec<(usize, usize, At)> = ns.iter().chain([&imino]).enumerate().map(|(i, &x)| (x, c, At::Tag(format!("N{}", "'".repeat(i))))).collect();
        v.extend(self.tagged(&n)?);
        let p = Prefixes::new(v).text(false);
        Ok(if ns.len() == k {
            Some((rank::AMIDE + 9, format!("{p}{root}ic {}amide", di(k))))
        } else if rs.len() == k {
            Some((rank::ESTER + r + 1, format!("{} {p}{root}ate", self.words(&rs, 0)?)))
        } else if hal.len() == k && hal.iter().all(|h| *h == hal[0]) {
            Some((rank::HALIDE + 7, format!("{p}{root}ic {}{}", di(k), hal[0])))
        } else if oh == k && k < 3 {
            Some((rank::ACID + r + 1, format!("{p}{root}ic acid")))
        } else {
            None
        })
    }

    /// `triphenyl-lambda5-phosphanimine`, `N,P,P,P-tetraphenyl-lambda5-phosphanimine` (P-62.3.1.3)。
    fn phosphanimine(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // (`N-methylphosphanimine`, `1,1-dimethyl-N-phenylsilanimine`: P-62.3.1.3)
        let (tag, five) = match (m.el(c), m.adj[c].len() + usize::from(m.atoms[c].h)) {
            ("P", 4) if m.atoms[c].h == 0 => (At::Tag("P".into()), true),
            ("P", 2) => (At::Loc(Loc::num(1)), false),
            ("Si", 3) => (At::Loc(Loc::num(1)), false),
            _ => return Ok(None),
        };
        if self.opt.full || m.atoms[c].q != 0 || m.in_ring(c) || m.atoms[c].iso.is_some() {
            return Ok(None);
        }
        if five {
            if let Some(x) = self.phosphorimidic(c)? {
                return Ok(Some(x));
            }
        }
        let st = m.atoms[c].rs.map(|r| format!("({r})-")).unwrap_or_default();
        let (mut imino, mut l) = (vec![], vec![]);
        for &(b, o) in &m.adj[c] {
            match (o, m.el(b)) {
                (2, "N") if m.atoms[b].q == 0 && !m.in_ring(b) && m.others(b, c).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) && !m.ez.contains_key(&key(c, b)) => imino.push(b),
                (1, "C") => l.push((tag.clone(), self.sub(b, c, 1, None)?)),
                // 環の窒素とハロゲンも置換基
                (1, _) if five && (m.is_ring_n(b) && m.atoms[b].q == 0 || m.halide(b).is_some()) => l.push((tag.clone(), self.sub(b, c, 1, None)?)),
                _ => return Ok(None),
            }
        }
        let [n] = imino[..] else { return Ok(None) };
        l.extend(self.tagged(&[(n, c, At::Tag("N".into()))])?);
        Ok(Some((rank::IMINE - 1, format!("{st}{}{}", Prefixes::new(l).text(false), if five { "-lambda5-phosphanimine" } else if m.el(c) == "Si" { "silanimine" } else { "phosphanimine" }))))
    }

    /// C(=X)-Y-C(=X), C(=X)-Y-Y-C(=X) (X は O か S で、少なくとも一方は S) の反対の端の炭素、
    /// 向こう側とこちら側の橋の原子、橋の長さ。
    fn thio_anhydride_far(&self, c: usize) -> Option<(usize, usize, usize, usize)> {
        let m = self.m;
        // 端の炭素の二重結合の元素
        let end = |a: usize, from: usize| {
            if m.in_ring(a) || m.atoms[a].iso.is_some() || m.atoms[a].q != 0 {
                return None;
            }
            // スルホン酸との混合 `chloroacetic 4-nitrobenzene-1-sulfonic anhydride`
            if a != c && m.el(a) == "S" {
                let oxo = m.adj[a].iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.adj[x.0].len() == 1).count();
                return (oxo == 2 && m.adj[a].len() == 4 && m.adj[a].iter().any(|x| x.1 == 1 && x.0 != from && m.is_c(x.0))).then_some((true, true));
            }
            if !m.is_c(a) || m.adj[a].len() != 3 {
                return None;
            }
            let x = m.adj[a].iter().find(|x| x.1 == 2 && matches!(m.el(x.0), "O" | "S") && m.adj[x.0].len() == 1 && m.atoms[x.0].q == 0)?.0;
            let z = m.adj[a].iter().find(|z| z.0 != x && z.0 != from)?.0;
            let thio = m.el(x) == "S";
            (m.is_c(z) || m.el(z) == "N" && m.atoms[z].q == 0).then_some((thio, thio || m.is_c(z)))
        };
        let bridge = |a: usize| matches!(m.el(a), "O" | "S") && m.adj[a].len() == 2 && m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && !m.in_ring(a);
        m.adj[c].iter().filter(|x| x.1 == 1 && bridge(x.0)).find_map(|&(near, _)| {
            let first = end(c, near)?;
            let (mut from, mut at, mut n) = (c, near, 1);
            loop {
                let &[(b, 1)] = &m.others(at, from)[..] else { return None };
                if let Some(other) = end(b, at) {
                    // `bis(dimethylcarbamic) dithioperoxyanhydride`: O だけのカルバミン酸は -S-S- のときだけ
                    let amic = !(first.1 && other.1);
                    return (if amic { n == 2 && m.el(near) == "S" } else { first.0 || other.0 }).then_some((b, at, near, n));
                }
                if !bridge(b) || n == 2 || m.el(b) != m.el(near) {
                    return None;
                }
                (from, at, n) = (at, b, n + 1);
            }
        })
    }

    /// `acetic dimethylarsinic anhydride`, `diphenylphosphinic methanesulfonic anhydride` (P-67.1.3.3)
    fn oxo_anhydride(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // 炭素が二つ付いた一塩基酸 (硫黄は一つ) の語
        let word = |a: usize, o: usize| -> R<Option<(String, bool)>> {
            if m.in_ring(a) || m.atoms[a].q != 0 || m.atoms[a].h != 0 || m.atoms[a].iso.is_some() || m.atoms[a].rs.is_some() {
                return Ok(None);
            }
            let (x, z): (Vec<(usize, u8)>, Vec<(usize, u8)>) = m.others(a, o).into_iter().partition(|b| b.1 == 2);
            let oxo = x.iter().all(|b| m.el(b.0) == "O" && m.atoms[b.0].iso.is_none());
            if !oxo || !z.iter().all(|b| b.1 == 1 && m.is_c(b.0) && !m.adj[b.0].iter().any(|x| x.1 == 3 && m.el(x.0) == "N")) {
                return Ok(None);
            }
            let (from, to) = match (m.el(a), x.len(), z.len()) {
                ("P", 1, 2) => ("phosphoryl", "phosphinic"),
                ("P", 0, 2) => ("phosphanyl", "phosphinous"),
                ("As", 1, 2) => ("arsoryl", "arsinic"),
                ("As", 0, 2) => ("arsanyl", "arsinous"),
                ("Sb", 1, 2) => ("stiboryl", "stibinic"),
                ("B", 0, 2) => ("boranyl", "borinic"),
                ("S", 1, 1) => ("sulfinyl", "sulfinic"),
                ("S", 2, 1) => ("sulfonyl", "sulfonic"),
                _ => return Ok(None),
            };
            let bare = m.el(a) != "S" || self.sub(z[0].0, a, 1, None).is_ok_and(|q| q.unit || q.simple);
            Ok(self.sub(a, o, 1, None)?.text.strip_suffix(from).map(|t| (format!("{t}{to}"), !bare)))
        };
        for &(o, k) in &m.adj[c] {
            if k != 1 || m.el(o) != "O" || m.adj[o].len() != 2 || m.atoms[o].q != 0 || m.atoms[o].iso.is_some() || m.in_ring(o) {
                continue;
            }
            let d = m.others(o, c)[0].0;
            // スルホン酸どうしは `sulfuric`、三価の酸どうしは水素化物 (`tetramethyldiboroxane`)
            let low = |a: usize| m.el(a) != "S" && m.bond_sum(a) == 3;
            if m.el(c) == "S" && m.el(d) == "S" && m.bond_sum(c) == 6 && m.bond_sum(d) == 6 || low(c) && low(d) {
                continue;
            }
            let Some(p) = word(c, o)? else { continue };
            let q = match m.acyl(d) {
                Some(k) if m.el(d) == "C" && m.el(k.x) == "O" && k.y[..] == [o] && k.z.len() == 1 && m.is_c(k.z[0]) => Some(self.acid_word(d, o)?),
                Some(_) => None,
                None => word(d, o)?,
            };
            if let Some(q) = q {
                return Ok(Some((rank::ANHYDRIDE + 1, crate::name::anhydride_words([p, q], "anhydride"))));
            }
        }
        Ok(None)
    }

    /// `dimethylcarbamothioic dithioperoxyanhydride` (チウラムジスルフィド), `ethanethioic propanoic anhydride`,
    /// `benzenecarbothioic thioanhydride` (P-65.7.2 – P-65.7.4)。
    fn thio_anhydride(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        let Some((d, sd, sc, n)) = self.thio_anhydride_far(c) else { return Ok(None) };
        let mut v = Vec::new();
        for (a, s) in [(c, sc), (d, sd)] {
            if m.is_c(a) && m.adj[a].iter().any(|x| x.1 == 2 && m.el(x.0) == "O") {
                if !m.adj[a].iter().any(|x| m.el(x.0) == "N" && !m.in_ring(x.0)) {
                    v.push(self.acid_word(a, s)?);
                    continue;
                }
            }
            let q = self.sub(a, s, 1, None)?;
            let (from, to) = if q.text.ends_with("carbamoyl") { ("oyl", "ic") } else if m.is_c(a) { ("thioyl", "thioic") } else { ("sulfonyl", "sulfonic") };
            match q.text.strip_suffix(from) {
                Some(t) => v.push((format!("{t}{to}"), !(q.unit || q.simple))),
                None => return Ok(None),
            }
        }
        let Ok(v) = <[(String, bool); 2]>::try_from(v) else { return Ok(None) };
        let (word, k) = match (m.el(sc), n) {
            ("O", 1) => ("anhydride", rank::ANHYDRIDE),
            ("S", 1) => ("thioanhydride", rank::ANHYDRIDE + 1),
            ("O", _) => ("peroxyanhydride", rank::PEROXYANHYDRIDE),
            _ => ("dithioperoxyanhydride", rank::PEROXYANHYDRIDE),
        };
        Ok(Some((k, crate::name::anhydride_words(v, word))))
    }

    /// -S(O)-[S]n-S(O)- でつながった反対の端の硫黄と、間の硫黄の数。
    fn polythionic_far(&self, c: usize) -> Option<(usize, usize)> {
        let m = self.m;
        let s = |a: usize| m.el(a) == "S" && m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && !m.in_ring(a);
        let (mut from, mut n) = (c, 0);
        let mut it = m.adj[c].iter().filter(|x| x.1 == 1 && s(x.0));
        let mut at = it.next()?.0;
        if it.next().is_some() {
            return None;
        }
        while m.adj[at].len() == 2 && n < 5 {
            let &[(b, 1)] = &m.others(at, from)[..] else { return None };
            if !s(b) {
                return None;
            }
            (from, at, n) = (at, b, n + 1);
        }
        (m.adj[at].len() > 2).then_some((at, n))
    }

    /// `dithionous acid`, `dithionate`, `disulfanedisulfonic acid` (P-67.2.1)。エステルは位置が決まらない。
    fn polythionic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let Some((d, n)) = self.polythionic_far(c) else { return Ok(None) };
        let (mut arms, mut oxo) = (vec![], vec![]);
        for p in [c, d] {
            if m.atoms[p].q != 0 || m.atoms[p].h != 0 || m.atoms[p].rs.is_some() || m.atoms[p].iso.is_some() || m.in_ring(p) {
                return Ok(None);
            }
            let o: Vec<usize> = m.adj[p].iter().filter(|x| x.1 == 2).map(|x| x.0).collect();
            if o.iter().any(|&x| m.el(x) != "O" || m.atoms[x].iso.is_some()) || m.adj[p].len() != o.len() + 2 {
                return Ok(None);
            }
            oxo.push(o.len());
            for &(b, _) in m.adj[p].iter().filter(|x| x.1 == 1 && m.el(x.0) != "S") {
                match self.arm(p, b) {
                    a @ (Arm::Oh | Arm::Om) if m.atoms[b].iso.is_none() => arms.push(a),
                    _ => return Ok(None),
                }
            }
        }
        if arms.len() != 2 {
            return Ok(None);
        }
        let (acid, ate) = match (oxo[..].try_into().unwrap_or([0, 0]), n) {
            ([1, 1], 0) => ("dithionous acid".into(), "dithionite".into()),
            ([2, 2], 0) => ("dithionic acid".into(), "dithionate".into()),
            ([2, 2], n @ 1..=4) => {
                let t = ["", "di", "tri", "tetra"][n - 1];
                (format!("{t}sulfanedisulfonic acid"), format!("{t}sulfanedisulfonate"))
            }
            _ => return Ok(None),
        };
        self.oxo_acid(&arms, &acid, &ate, rank::DISULFURIC)
    }

    /// 名前が 1 つの酸になる中心の全部: 二リン酸・三リン酸のリン。ほかは `c` だけ。
    pub(crate) fn acid_centres(&self, c: usize) -> Vec<usize> {
        let m = self.m;
        let mut path = vec![c];
        if !self.opt.full {
            if let Some(d) = self.chalcogen_far(c) {
                return if d == c { path } else { vec![c, d] };
            }
        }
        if matches!(self.dinuclear(c), Ok(Some(_))) {
            path.extend(self.dinuclear_far(c).map(|x| x.1));
            return path;
        }
        if m.is_c(c) {
            if matches!(self.peroxy_acid(c), Ok(Some(_))) {
                path.extend(self.peroxy_far(c));
            } else if matches!(self.dicarbonic(c), Ok(Some(_))) {
                path.extend(self.dicarbonic_far(c).map(|x| x.2));
            } else if matches!(self.thio_anhydride(c), Ok(Some(_))) {
                path.extend(self.thio_anhydride_far(c).map(|x| x.0));
            }
            return path;
        }
        if !matches!(self.polyacid(c), Ok(Some(_))) {
            return path;
        }
        if let Some(d) = self.peroxy_far(c).or_else(|| if m.el(c) == "S" { self.polythionic_far(c).map(|x| x.0) } else { self.hypo_far(c) }) {
            return vec![c, d];
        }
        let mut k = 0;
        while k < path.len() {
            for &(o, _) in &m.adj[path[k]] {
                for &(q, _) in &m.adj[o] {
                    if m.el(q) == m.el(c) && !path.contains(&q) {
                        path.push(q);
                    }
                }
            }
            k += 1;
        }
        path
    }

    /// `c` から -O-O- でつながった同じ元素の中心。
    pub(crate) fn peroxy_far(&self, c: usize) -> Option<usize> {
        let m = self.m;
        let next = |a: usize, from: usize| {
            let o = m.adj[a].iter().filter(|x| x.1 == 1 && x.0 != from).map(|x| x.0).collect::<Vec<_>>();
            if o.len() == 1 && m.adj[a].len() == 2 && m.el(a) == "O" && m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && !m.in_ring(a) { Some(o[0]) } else { None }
        };
        m.adj[c].iter().filter(|x| x.1 == 1).find_map(|&(a, _)| {
            let b = next(a, c)?;
            next(b, a).filter(|&d| d != c && m.el(d) == m.el(c) && (!m.is_c(c) || m.acyl(d).is_some()))
        })
    }

    /// `OO-tert-butyl O-ethyl carbonoperoxoate`, `carbonoperoxoic acid` (P-65.2.1.4)
    fn carbonoperoxoate(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let Some(k) = m.acyl(c) else { return Ok(None) };
        let plain = |a: usize| m.atoms[a].iso.is_none() && m.atoms[a].q == 0 && !m.in_ring(a);
        if m.el(k.x) != "O" || !k.z.is_empty() || k.y.len() != 2 || !k.y.iter().chain([&c, &k.x]).all(|&a| plain(a) && (a == c || m.el(a) == "O" || m.plain_n(a))) {
            return Ok(None);
        }
        let end = |a: usize, from: usize| m.others(a, from);
        let is_oo = |y: usize| matches!(end(y, c)[..], [(q, 1)] if m.el(q) == "O" && plain(q));
        let (Some(oo), Some(o)) = (k.y.iter().copied().find(|&y| is_oo(y)), k.y.iter().copied().find(|&y| !is_oo(y))) else { return Ok(None) };
        let q = end(oo, c)[0].0;
        let alkyl = |v: &[(usize, u8)]| matches!(v, [(r, 1)] if m.is_c_or_link(*r) && m.acyl(*r).is_none());
        // `carbamoperoxoic acid`, `tert-butyl diethylcarbamoperoxoate`
        if m.el(o) == "N" {
            if end(o, c).iter().any(|x| x.1 != 1 || !m.is_c(x.0)) {
                return Ok(None);
            }
            let t = Prefixes::new(self.tagged(&[(o, c, At::None)])?).text(false);
            return Ok(match end(q, oo)[..] {
                [] if m.atoms[q].h == 1 => Some((rank::ACID + rank::SULFURIC, format!("{t}carbamoperoxoic acid"))),
                [_] if alkyl(&end(q, oo)) => Some((rank::ESTER + 3, format!("{} {t}carbamoperoxoate", self.words(&[(q, end(q, oo)[0].0, "")], 0)?))),
                _ => None,
            });
        }
        match (&end(q, oo)[..], &end(o, c)[..]) {
            ([], []) if m.atoms[q].h == 1 && m.atoms[o].h == 1 => Ok(Some((rank::ACID + rank::SULFURIC, "carbonoperoxoic acid".into()))),
            (a, b) if alkyl(a) && alkyl(b) => Ok(Some((rank::ESTER + 3, format!("{} carbonoperoxoate", self.words(&[(q, a[0].0, "OO"), (o, b[0].0, "O")], 0)?)))),
            _ => Ok(None),
        }
    }

    /// `2-peroxydisulfuric acid`, `diethyl 2-peroxydicarbonate` (P-65.2.3.1.2, P-67.2.1)、`sulfuroperoxoic acid`。
    fn peroxy_acid(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        let el = m.el(c);
        let (oxo, len) = match el {
            "S" => (2, 4),
            "P" => (1, 4),
            "C" => (1, 3),
            _ => return Ok(None),
        };
        let far = self.peroxy_far(c);
        if el == "C" && far.is_none() {
            return self.carbonoperoxoate(c);
        }
        let mut arms = vec![];
        let mut ooh = 0;
        for p in std::iter::once(c).chain(far) {
            let at = &m.atoms[p];
            let n = m.adj[p].iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.adj[x.0].len() == 1 && m.atoms[x.0].q == 0 && m.atoms[x.0].iso.is_none()).count();
            if at.iso.is_some() || at.q != 0 || at.h != 0 || at.rs.is_some() || m.in_ring(p) || n != oxo || m.adj[p].len() != len {
                return Ok(None);
            }
            for &(o, _) in m.adj[p].iter().filter(|x| x.1 == 1) {
                if m.in_ring(o) || m.atoms[o].iso.is_some() {
                    return Ok(None);
                }
                match self.arm(p, o) {
                    Arm::Other(_) if m.el(o) == "O" && m.atoms[o].q == 0 && matches!(m.others(o, p)[..], [(q, 1)] if m.el(q) == "O") => {
                        let q = m.others(o, p)[0].0;
                        if far.is_none() {
                            if m.adj[q].len() > 1 || m.atoms[q].q != 0 || m.atoms[q].iso.is_some() {
                                return Ok(None);
                            }
                            ooh += 1;
                        } else if far != self.peroxy_far(c) || !m.others(q, o).iter().any(|x| x.0 == c || Some(x.0) == far) {
                            return Ok(None);
                        }
                    }
                    a @ (Arm::Oh | Arm::Om) => arms.push(a),
                    a @ Arm::Or(_, r) if m.is_c_or_link(r) && m.acyl(r).is_none() => arms.push(a),
                    _ => return Ok(None),
                }
            }
        }
        if far.is_none() && el == "P" {
            return Ok(None);
        }
        if far.is_none() {
            // 酸とその陰イオンだけ (`potassium sulfuroperoxoate`)
            return if el == "S" && ooh == 1 && matches!(arms[..], [Arm::Oh | Arm::Om]) { self.oxo_acid(&arms, "sulfuroperoxoic acid", "sulfuroperoxoate", rank::SULFURIC) } else { Ok(None) };
        }
        // エステルはすべての位置がエステルのとき。混ざると位置が決まらない
        let rs = arms.iter().filter(|a| matches!(a, Arm::Or(..))).count();
        if rs != 0 && (rs != arms.len() && el != "C" || el == "P") {
            return Ok(None);
        }
        match el {
            "S" => self.oxo_acid(&arms, "2-peroxydisulfuric acid", "2-peroxydisulfate", rank::DISULFURIC),
            "P" => self.oxo_acid(&arms, "2-peroxydiphosphoric acid", "2-peroxydiphosphate", rank::DIPHOSPHORIC),
            _ if rs < arms.len() => self.oxo_acid(&arms, "2-peroxydicarbonic acid", "2-peroxydicarbonate", 6),
            _ => {
                let w = self.words(&arms.iter().filter_map(|a| if let Arm::Or(o, r) = a { Some((*o, *r, "")) } else { None }).collect::<Vec<_>>(), 0)?;
                Ok(Some((rank::ESTER + 3, format!("{w} 2-peroxydicarbonate"))))
            }
        }
    }

    /// `phosphoroperoxoic acid`, `diphenylphosphinoperoxoic acid`, `OO-tert-butyl O,O-diethyl phosphoroperoxoate` (P-67.1.2.3)
    fn phosphoroperoxoic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let p = &m.atoms[c];
        if m.el(c) != "P" || p.q != 0 || p.h != 0 || p.rs.is_some() || p.iso.is_some() || m.in_ring(c) || m.adj[c].len() != 4 {
            return Ok(None);
        }
        let plain = |a: usize| m.el(a) == "O" && m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && !m.in_ring(a);
        let alkyl = |r: usize| m.is_c_or_link(r) && m.acyl(r).is_none();
        let (mut oxo, mut oo, mut rs, mut subs, mut hs) = (0, 0, vec![], vec![], vec![]);
        for &(b, o) in &m.adj[c] {
            if o == 2 && plain(b) && m.adj[b].len() == 1 {
                oxo += 1;
                continue;
            }
            if let (1, true, &[(q, 1)]) = (o, plain(b), &m.others(b, c)[..]) {
                if m.el(q) == "O" {
                    match m.others(q, b)[..] {
                        [] if plain(q) => hs.push("OO"),
                        [(r, 1)] if plain(q) && alkyl(r) => rs.push((q, r, "OO")),
                        _ => return Ok(None),
                    }
                    oo += 1;
                    continue;
                }
            }
            match self.arm(c, b) {
                Arm::Oh => hs.push("O"),
                Arm::Or(o, r) if alkyl(r) => rs.push((o, r, "O")),
                Arm::Other(b) if m.is_c_or_link(b) => subs.push(b),
                _ => return Ok(None),
            }
        }
        if (oxo, oo) != (1, 1) || subs.len() > 2 {
            return Ok(None);
        }
        let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
        let (r, stem) = [(rank::PHOSPHORIC, "phosphoro"), (rank::PHOSPHONIC, "phosphono"), (rank::PHOSPHINIC, "phosphino")][subs.len()];
        let name = format!("{}{stem}peroxo", Prefixes::new(l).text(false));
        if rs.is_empty() {
            return Ok(Some((rank::ACID + r + 1, format!("{name}ic acid"))));
        }
        let mut w = self.words(&rs, 0)?;
        hs.sort();
        if !hs.is_empty() {
            w += &format!(" {}-{}hydrogen", hs.join(","), di(hs.len()));
        }
        let kind = if hs.is_empty() { rank::ESTER } else { rank::ACID };
        Ok(Some((kind + r + 1, format!("{w} {name}ate"))))
    }

    /// 二リン酸・三リン酸・二硫酸 (P-67.2.1) とそのエステル: `2-hydroxyethyl trihydrogen diphosphate`。
    /// 端の中心の 1 か所だけのエステルか、すべて同じ基のエステルのとき (ほかは位置が決まらない)。
    /// 2 配位の、環の外の硫黄。
    fn thread(&self, s: usize) -> bool {
        let m = self.m;
        m.el(s) == "S" && m.atoms[s].q == 0 && m.atoms[s].iso.is_none() && !m.in_ring(s) && m.adj[s].len() == 2 && m.adj[s].iter().all(|x| x.1 == 1)
    }

    /// [`Self::chalcogen_chain`] で命名する中心の相手 (相手がなければ `c` 自身)。
    pub(crate) fn chalcogen_far(&self, c: usize) -> Option<usize> {
        let m = self.m;
        let at = &m.atoms[c];
        if m.in_ring(c) || at.q != 0 || at.h != 0 || at.iso.is_some() || at.rs.is_some() {
            return None;
        }
        let cold = |a: usize| m.atoms[a].iso.is_none() && m.atoms[a].q == 0;
        let alkyl = |r: usize| m.is_c_or_link(r) && !m.is_acyl_c(r);
        if m.is_c(c) {
            // R2N-C(=X)-S-S-R, RO-C(=X)-S-S-R, RO-C(=S)-S-S-C(=S)-OR
            let k = m.acyl(c)?;
            let &[p, q] = &k.y[..] else { return None };
            if !k.z.is_empty() || !matches!(m.el(k.x), "O" | "S") || m.adj[k.x].len() != 1 || !cold(k.x) {
                return None;
            }
            let (s, y) = if self.thread(p) { (p, q) } else { (q, p) };
            let t = m.others(s, c).first()?.0;
            if !self.thread(s) || self.thread(y) || !self.thread(t) || m.atoms[y].iso.is_some() {
                return None;
            }
            let r = m.others(t, s)[0].0;
            let ether = |c: usize, y: usize| matches!(self.arm(c, y), Arm::Or(o, r) if m.el(o) == "O" && alkyl(r));
            if ether(c, y) && m.el(k.x) == "S" {
                if let Some(f) = m.acyl(r).filter(|f| m.el(f.x) == "S" && f.z.is_empty() && f.y.len() == 2 && m.adj[f.x].len() == 1 && cold(f.x) && cold(r)) {
                    let y2 = f.y.iter().copied().find(|&y| y != t)?;
                    return (ether(r, y2) && m.atoms[y2].iso.is_none()).then_some(r);
                }
            }
            let plain_n = matches!(self.arm(c, y), Arm::N(n) if m.plain_n(n) && m.adj[n].iter().all(|x| x.1 == 1));
            return (alkyl(r) && (ether(c, y) || plain_n)).then_some(c);
        }
        // R-S(O)n-S(O)n-R
        let half = |a: usize, from: usize| {
            let o = m.others(a, from);
            let r: Vec<usize> = o.iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
            let ox = o.iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && cold(x.0)).count();
            (r.len() == 1 && m.is_c_or_link(r[0]) && matches!(ox, 1 | 2) && r.len() + ox == o.len()).then(|| (r[0], ox))
        };
        let d = m.adj[c].iter().find(|x| x.1 == 1 && m.el(x.0) == "S").map(|x| x.0)?;
        if m.in_ring(d) {
            return None;
        }
        if half(c, d).is_some() {
            let x = &m.atoms[d];
            return (half(d, c).is_some() && x.q == 0 && x.iso.is_none() && x.rs.is_none()).then_some(d);
        }
        // R-[S]n-OH
        let oh = m.others(c, d);
        if !self.thread(c) || !matches!(oh[..], [(o, 1)] if m.el(o) == "O" && m.atoms[o].h == 1 && cold(o)) {
            return None;
        }
        let (mut from, mut at) = (c, d);
        while self.thread(at) {
            let b = m.others(at, from)[0].0;
            (from, at) = (at, b);
        }
        (alkyl(at) && m.is_c(at)).then_some(c)
    }

    /// カルコゲン原子の鎖をもつ炭酸の誘導体 `methyl dimethylcarbamo(dithioperoxoate)`,
    /// `O-ethyl SS-methyl carbono(dithioperoxoate)`, `O,O'-diethyl 2-dithioperoxy-1,3-dithiodicarbonate` (P-65.2.1.4, P-65.2.3)、
    /// ジスルホン `1,2-dimethyl-1lambda6,2lambda6-disulfane-1,1,2,2-tetrone` (P-68.4.3.2)、`methyldisulfanol` (P-68.4.2.2)。
    fn chalcogen_chain(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let Some(d) = self.chalcogen_far(c) else { return Ok(None) };
        if m.is_c(c) {
            let k = m.acyl(c).unwrap();
            let (s, y) = if self.thread(k.y[0]) { (k.y[0], k.y[1]) } else { (k.y[1], k.y[0]) };
            let t = m.others(s, c)[0].0;
            if d != c {
                let y2 = m.acyl(d).unwrap().y.into_iter().find(|&y| y != t).unwrap();
                let (Arm::Or(p, r), Arm::Or(q, u)) = (self.arm(c, y), self.arm(d, y2)) else { return Ok(None) };
                let w = [[(p, r, "O"), (q, u, "O'")], [(q, u, "O"), (p, r, "O'")]].iter().map(|w| self.words(w, 0)).collect::<R<Vec<_>>>()?.into_iter().min_by_key(|w| (w.find("O'"), w.clone()).0.map(std::cmp::Reverse));
                return Ok(w.map(|w| (rank::ESTER + 3, format!("{w} 2-dithioperoxy-1,3-dithiodicarbonate"))));
            }
            let r = m.others(t, s)[0].0;
            let tail = if m.el(k.x) == "O" { "(dithioperoxoate)" } else { "(dithioperoxo)thioate" };
            return Ok(match self.arm(c, y) {
                Arm::N(n) => Some((rank::ESTER + 4, format!("{} {}carbamo{tail}", self.words(&[(t, r, "")], 0)?, Prefixes::new(self.tagged(&[(n, c, self.sole_n())])?).text(false)))),
                Arm::Or(o, u) => Some((rank::ESTER + 3, format!("{} carbono{tail}", self.words(&[(t, r, "SS"), (o, u, "O")], 0)?))),
                _ => None,
            });
        }
        if d == c {
            let (mut n, mut from, mut at) = (1, c, m.adj[c].iter().find(|x| m.el(x.0) == "S").unwrap().0);
            while self.thread(at) {
                let b = m.others(at, from)[0].0;
                (n, from, at) = (n + 1, at, b);
            }
            return Ok(Some((rank::OL + 5, format!("{}{}sulfanol", Prefixes::new(vec![(At::None, self.sub(at, from, 1, None)?)]).text(false), di(n)))));
        }
        let half = |a: usize, from: usize| -> R<(usize, Sub)> {
            let o = m.others(a, from);
            Ok((o.len() - 1, self.sub(o.iter().find(|x| x.1 == 1).unwrap().0, a, 1, None)?))
        };
        let (mut a, mut b) = (half(c, d)?, half(d, c)?);
        if (std::cmp::Reverse(a.0), alpha_key(&a.1.text)) > (std::cmp::Reverse(b.0), alpha_key(&b.1.text)) {
            std::mem::swap(&mut a, &mut b);
        }
        let ones: Vec<&str> = [vec!["1"; a.0], vec!["2"; b.0]].concat();
        let (la, lb, w) = (2 * a.0 + 2, 2 * b.0 + 2, crate::text::mult_suffix(ones.len(), "one"));
        let t = Prefixes::new(vec![(At::Loc(Loc::num(1)), a.1), (At::Loc(Loc::num(2)), b.1)]).text(false);
        Ok(Some((rank::KETONE - 1, format!("{t}-1lambda{la},2lambda{lb}-disulfane-{}-{w}", ones.join(",")))))
    }

    /// 橋の原子でつながった、同じ元素のもう 1 つの中心: (橋、中心)。ホウ素は直接の結合 (橋は中心自身) も。
    fn dinuclear_far(&self, c: usize) -> Option<(usize, usize)> {
        let m = self.m;
        let el = m.el(c);
        let mut hits = vec![];
        for &(b, o) in &m.adj[c] {
            if o != 1 || m.atoms[b].q != 0 || m.atoms[b].iso.is_some() || m.in_ring(b) {
                continue;
            }
            if el == "B" && m.el(b) == el {
                hits.push((c, b));
            }
            let imido = matches!(el, "S" | "C") && m.plain_n(b) && m.others(b, c).iter().all(|x| x.1 == 1 && (m.is_c_or_link(x.0) || m.el(x.0) == el));
            if imido || m.el(b) == "O" {
                hits.extend(m.others(b, c).iter().filter(|x| m.el(x.0) == el && (el != "C" || m.acyl(x.0).is_some())).map(|x| (b, x.0)));
            }
        }
        if let [x] = hits[..] { Some(x) } else { None }
    }

    /// 二核の酸とその誘導体 (P-65.5.3.2, P-67.2): `diboric acid`, `tetramethyl hypodiborate`, `hexaethyl disilicate`,
    /// `2-imidodisulfuric diamide`, `2-methyl-2-imidodicarbonic dichloride`。
    fn dinuclear(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let el = m.el(c);
        if self.opt.full || !matches!(el, "B" | "Si" | "P" | "As" | "S" | "C") {
            return Ok(None);
        }
        let Some((mid, d)) = self.dinuclear_far(c).filter(|x| self.dinuclear_far(x.1).is_some_and(|y| y.1 == c)) else { return Ok(None) };
        let mut arms = vec![];
        for (a, from) in [(c, if mid == c { d } else { mid }), (d, mid)] {
            let at = &m.atoms[a];
            if m.in_ring(a) || at.q != 0 || at.h != 0 || at.iso.is_some() || at.rs.is_some() {
                return Ok(None);
            }
            let (mut oxo, mut n) = (0, 0);
            for (b, o) in m.others(a, from) {
                if m.atoms[b].iso.is_some() {
                    return Ok(None);
                } else if o == 2 && m.el(b) == "O" && m.adj[b].len() == 1 {
                    oxo += 1;
                } else if o == 1 {
                    n += 1;
                    arms.push((a, b, self.arm(a, b)));
                } else {
                    return Ok(None);
                }
            }
            if (oxo, n) != match el { "B" | "P" => (0, 2), "Si" => (0, 3), "As" => (1, 2), "S" => (2, 1), _ => (1, 1) } {
                return Ok(None);
            }
        }
        let ester = |a: &Arm| matches!(a, Arm::Or(_, r) if m.is_c_or_link(*r) && !m.is_acyl_c(*r));
        if !matches!(el, "S" | "C") {
            if !arms.iter().all(|x| matches!(x.2, Arm::Oh)) && !arms.iter().all(|x| ester(&x.2)) {
                return Ok(None);
            }
            let (acid, ate, r) = match el {
                "B" if mid == c => ("hypodiboric acid", "hypodiborate", rank::BORIC),
                "B" => ("diboric acid", "diborate", rank::BORIC),
                "Si" => ("disilicic acid", "disilicate", rank::SILICIC),
                "P" => ("diphosphorous acid", "diphosphite", rank::PHOSPHORIC + 2),
                _ => ("diarsoric acid", "diarsorate", rank::ARSORIC),
            };
            // どちらの中心に付くか決まらない組 (`diethyl tetramethyl disilicate`) は書かない
            let t = arms.iter().filter_map(|x| if let Arm::Or(o, r) = x.2 { Some((o, r)) } else { None }).map(|(o, r)| Ok(self.sub(r, o, 1, None)?.text)).collect::<R<Vec<_>>>()?;
            if !t.is_empty() && !t.iter().any(|x| t.iter().filter(|y| *y == x).count() + 1 >= t.len()) {
                return Ok(None);
            }
            let arms: Vec<Arm> = arms.into_iter().map(|x| x.2).collect();
            return self.oxo_acid(&arms, acid, ate, r);
        }
        let mut v = Vec::new();
        for (r, o) in m.others(mid, c).into_iter().filter(|x| x.0 != d) {
            v.push((At::Loc(Loc::num(2)), self.sub(r, mid, o, None)?));
        }
        let imido = m.el(mid) == "N";
        let base = format!("{}di{}", if imido { "2-imido" } else { "" }, if el == "S" { "sulfuric" } else { "carbonic" });
        let show = |v: Vec<(At, Sub)>| {
            let t = Prefixes::new(v).text(false);
            format!("{t}{}{base}", if imido && !t.is_empty() { "-" } else { "" })
        };
        Ok(match (&arms[0].2, &arms[1].2) {
            (Arm::Hal(g), Arm::Hal(h)) if g == h && *h != "iodide" => Some((rank::HALIDE + 10, format!("{} di{h}", show(v)))),
            (Arm::Oh, Arm::Oh) if el == "S" && imido => Some((rank::ACID + rank::DISULFURIC, format!("{} acid", show(v)))),
            (&Arm::N(a), &Arm::N(b)) if el == "S" && [a, b].iter().all(|&n| m.plain_n(n) && !m.in_ring(n) && m.adj[n].iter().all(|x| x.1 == 1)) => {
                let mut best = None;
                for (a, x, b, y) in [(a, c, b, d), (b, d, a, c)] {
                    let mut w = self.tagged(&[(a, x, At::Tag("N1".into())), (b, y, At::Tag("N3".into()))])?;
                    w.extend(v.iter().cloned());
                    let k = (Prefixes::new(w.clone()).low(), format!("{} diamide", show(w)));
                    if best.as_ref().is_none_or(|b| k < *b) {
                        best = Some(k);
                    }
                }
                best.map(|b| (rank::AMIDE + 8, b.1))
            }
            _ => None,
        })
    }

    fn polyacid(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        if let Some(x) = self.peroxy_acid(c)?.map_or_else(|| self.phosphoroperoxoic(c), |x| Ok(Some(x)))? {
            return Ok(Some(x));
        }
        let el = m.el(c);
        if el == "P" {
            if let Some(x) = self.diphosphoric_halide(c)? {
                return Ok(Some(x));
            }
            if let Some(x) = self.hypodiphosphoric(c)? {
                return Ok(Some(x));
            }
        }
        if el == "S" {
            if let Some(x) = self.polythionic(c)? {
                return Ok(Some(x));
            }
        }
        let bare = |a: usize| m.atoms[a].iso.is_none() && !m.in_ring(a);
        let mut path = vec![c];
        let (mut arms, mut bridges) = (vec![], 0);
        // 橋の原子が酸素でないところ (P-67.2.2.2)
        let mut swaps: Vec<(usize, usize)> = vec![];
        let mut k = 0;
        while k < path.len() {
            let p = path[k];
            k += 1;
            let oxo = m.adj[p].iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.adj[x.0].len() == 1 && m.atoms[x.0].q == 0 && bare(x.0)).count();
            if !bare(p) || m.atoms[p].q != 0 || m.atoms[p].h != 0 || m.atoms[p].rs.is_some() || (oxo, m.adj[p].len()) != if el == "P" { (1, 4) } else { (2, 4) } {
                return Ok(None);
            }
            let mut links = 0;
            for &(o, _) in m.adj[p].iter().filter(|x| x.1 == 1) {
                match self.arm(p, o) {
                    Arm::Or(o, q) if m.el(q) == el && bare(o) => {
                        links += 1;
                        if !path.contains(&q) {
                            path.push(q);
                            bridges += 1;
                        }
                    }
                    Arm::Sr(o, q) if el == "P" && m.el(q) == el && bare(o) => {
                        links += 1;
                        if !path.contains(&q) {
                            path.push(q);
                            swaps.push((p, q));
                            bridges += 1;
                        }
                    }
                    Arm::N(o) if el == "P" && bare(o) && m.atoms[o].h == 1 && matches!(m.others(o, p)[..], [(q, 1)] if m.el(q) == el) => {
                        links += 1;
                        let q = m.others(o, p)[0].0;
                        if !path.contains(&q) {
                            path.push(q);
                            swaps.push((p, q));
                            bridges += 1;
                        }
                    }
                    a @ (Arm::Oh | Arm::Om) if bare(o) => arms.push((p, a)),
                    a @ Arm::Or(o, r) if bare(o) && m.is_c_or_link(r) => arms.push((p, a)),
                    _ => return Ok(None),
                }
            }
            if links == 0 || links > 2 || path.len() > if el == "P" { 6 } else { 3 } {
                return Ok(None);
            }
        }
        if bridges + 1 != path.len() {
            return Ok(None);
        }
        if !swaps.is_empty() {
            return self.bridged_polyphosphate(&path, &arms);
        }
        let ends = |p: usize| m.adj[p].iter().filter(|x| m.adj[x.0].iter().any(|y| y.0 != p && m.el(y.0) == el)).count() == 1;
        let rs: Vec<(usize, usize, usize)> = arms.iter().filter_map(|(p, a)| if let Arm::Or(o, r) = a { Some((*p, *o, *r)) } else { None }).collect();
        let place = match rs.len() {
            0 => true,
            1 => ends(rs[0].0),
            n if n == arms.len() => {
                let t = rs.iter().map(|x| Ok(self.sub(x.2, x.1, 1, None)?.text)).collect::<R<Vec<_>>>()?;
                t.iter().all(|x| *x == t[0])
            }
            _ => false,
        };
        // `disulfate` だけの語は金属塩では硫酸イオン 2 つの意味に使われる
        if !place && el != "P" || el == "S" && rs.is_empty() && arms.iter().all(|a| matches!(a.1, Arm::Om)) {
            return Ok(None);
        }
        if let (false, "P") = (place, el) {
            return self.located_polyphosphate(&path, &arms, false);
        }
        // 水素のない `tetraphosphate` はリン酸イオン 4 つと読まれる
        if path.len() > 3 && !arms.iter().any(|a| matches!(a.1, Arm::Oh)) {
            return Ok(None);
        }
        let arms: Vec<Arm> = arms.into_iter().map(|x| x.1).collect();
        match (el, path.len()) {
            ("P", 2) => self.oxo_acid(&arms, "diphosphoric acid", "diphosphate", rank::DIPHOSPHORIC),
            ("P", 3) => self.oxo_acid(&arms, "triphosphoric acid", "triphosphate", rank::TRIPHOSPHORIC),
            ("P", n @ 4..=6) => {
                let t = ["tetra", "penta", "hexa"][n - 4];
                self.oxo_acid(&arms, &format!("{t}phosphoric acid"), &format!("{t}phosphate"), rank::TRIPHOSPHORIC)
            }
            ("S", 3) if arms.iter().all(|a| matches!(a, Arm::Oh)) => self.oxo_acid(&arms, "trisulfuric acid", "", rank::DISULFURIC),
            ("S", 2) => self.oxo_acid(&arms, "disulfuric acid", "disulfate", rank::DISULFURIC),
            _ => Ok(None),
        }
    }

    /// 1 本につながったリンを端から並べる。
    fn phosphorus_line(&self, path: &[usize]) -> Option<Vec<usize>> {
        let m = self.m;
        let next = |p: usize, from: usize| m.adj[p].iter().flat_map(|&(o, _)| m.adj[o].iter().map(|x| x.0)).find(|q| *q != p && *q != from && path.contains(q));
        let Some(&end) = path.iter().find(|&&p| next(p, next(p, p).unwrap_or(p)).is_none()) else { return None };
        let mut line = vec![end];
        while let Some(q) = next(line[line.len() - 1], if line.len() > 1 { line[line.len() - 2] } else { end }) {
            line.push(q);
        }
        (line.len() == path.len()).then_some(line)
    }

    /// 橋の酸素を替えた接頭辞 `2-imido`, `2,4-dithio`。`back` は逆から数える。替えた種類は 1 つだけ。
    fn bridge_prefix(&self, line: &[usize], back: bool) -> Option<String> {
        let m = self.m;
        let mut l = vec![];
        let mut el = "O";
        for (i, w) in line.windows(2).enumerate() {
            let b = m.adj[w[0]].iter().find(|x| m.adj[x.0].iter().any(|y| y.0 == w[1]))?.0;
            match m.el(b) {
                "O" => {}
                e if el == "O" || el == e => {
                    el = e;
                    l.push(2 * if back { line.len() - 2 - i } else { i } + 2);
                }
                _ => return None,
            }
        }
        l.sort();
        let word = match el {
            "O" => return Some(String::new()),
            "S" => "thio",
            _ => "imido",
        };
        Some(format!("{}-{}{word}", l.iter().map(usize::to_string).collect::<Vec<_>>().join(","), di(l.len())))
    }

    /// `2-imidodiphosphoric acid`, `tetraethyl 2-thiodiphosphate`, `5-ethyl tetrahydrogen 2-imidotriphosphate` (P-67.2.2.2)。
    fn bridged_polyphosphate(&self, path: &[usize], arms: &[(usize, Arm)]) -> R<Option<(u32, String)>> {
        let Some(line) = self.phosphorus_line(path).filter(|l| l.len() < 4) else { return Ok(None) };
        let (Some(a), Some(b)) = (self.bridge_prefix(&line, false), self.bridge_prefix(&line, true)) else { return Ok(None) };
        let rs: Vec<(usize, usize, usize)> = arms.iter().filter_map(|(p, a)| if let Arm::Or(o, r) = a { Some((*p, *o, *r)) } else { None }).collect();
        // 位置を書かなくても 1 つに決まる: すべて同じ基か、対称な鎖の端に 1 つだけ
        let plain = match rs.len() {
            0 => true,
            1 => a == b && rs[0].0 != line[line.len() / 2] || line.len() == 2,
            n if n == arms.len() => {
                let t = rs.iter().map(|x| Ok(self.sub(x.2, x.1, 1, None)?.text)).collect::<R<Vec<_>>>()?;
                t.iter().all(|x| *x == t[0])
            }
            _ => false,
        };
        // `dihydrogen 2-imidodiphosphate` の負電荷は両端に 1 つずつ
        let om = |p: usize| arms.iter().filter(|x| x.0 == p && matches!(x.1, Arm::Om)).count();
        if rs.is_empty() && line.len() == 2 && om(line[0]).abs_diff(om(line[1])) == 2 {
            return Ok(None);
        }
        if !plain {
            return self.located_polyphosphate(path, arms, true);
        }
        let (n, r) = if line.len() == 2 { ("di", rank::DIPHOSPHORIC) } else { ("tri", rank::TRIPHOSPHORIC) };
        let arms: Vec<Arm> = arms.iter().map(|x| match x.1 {
            Arm::Or(o, r) => Arm::Or(o, r),
            Arm::Oh => Arm::Oh,
            _ => Arm::Om,
        }).collect();
        let pre = a.min(b);
        self.oxo_acid(&arms, &format!("{pre}{n}phosphoric acid"), &format!("{pre}{n}phosphate"), r)
    }

    /// `diphosphoric tetrachloride`, `octamethyldiphosphoric tetraamide`, `2-thiodiphosphoric tetrachloride` (P-67.2.3, P-67.2.4)。
    fn diphosphoric_halide(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let bare = |a: usize| m.atoms[a].iso.is_none() && !m.in_ring(a);
        // 橋の原子と相手のリン
        let link = |p: usize| m.adj[p].iter().find_map(|&(b, o)| match (o, m.el(b), &m.others(b, p)[..]) {
            (1, "O" | "S" | "N", &[(q, 1)]) if m.el(q) == "P" && bare(b) && m.atoms[b].q == 0 && m.atoms[b].h == u8::from(m.el(b) == "N") => Some((b, q)),
            _ => None,
        });
        let Some((b, d)) = link(c) else { return Ok(None) };
        let (mut hal, mut ns) = (vec![], vec![]);
        for p in [c, d] {
            let oxo = m.adj[p].iter().filter(|x| x.1 == 2 && m.el(x.0) == "O" && m.adj[x.0].len() == 1 && m.atoms[x.0].q == 0 && bare(x.0)).count();
            if !bare(p) || (oxo, m.adj[p].len(), m.atoms[p].q, m.atoms[p].h) != (1, 4, 0, 0) || m.atoms[p].rs.is_some() {
                return Ok(None);
            }
            for &(x, _) in m.adj[p].iter().filter(|x| x.1 == 1 && x.0 != b) {
                match self.arm(p, x) {
                    Arm::Hal(h) if bare(x) => hal.push(h),
                    Arm::N(n) if bare(n) && m.others(n, p).iter().all(|y| y.1 == 1 && m.el(y.0) != "P") => ns.push((n, p)),
                    _ => return Ok(None),
                }
            }
        }
        let pre = match m.el(b) {
            "S" => "2-thio",
            "N" => "2-imido",
            _ => "",
        };
        if let (4, true) = (hal.len(), hal.iter().all(|h| *h == hal[0] && matches!(*h, "fluoride" | "chloride" | "bromide"))) {
            return Ok(Some((rank::HALIDE + 7, format!("{pre}diphosphoric tetra{}", hal[0]))));
        }
        let &[p, q, r, s] = &ns[..] else { return Ok(None) };
        let mut best = None;
        for [p, q, r, s] in [[p, q, r, s], [q, p, r, s], [p, q, s, r], [q, p, s, r], [r, s, p, q], [s, r, p, q], [r, s, q, p], [s, r, q, p]] {
            let l: Vec<(usize, usize, At)> = [p, q, r, s].iter().zip(["N1", "N'1", "N3", "N'3"]).map(|(x, t)| (x.0, x.1, At::Tag(t.into()))).collect();
            let v = self.tagged(&l)?;
            let k = (Prefixes::new(v.clone()).low(), Prefixes::new(if pre == "2-imido" { v } else { self.drop_all(v, 8) }).text(false));
            if best.as_ref().is_none_or(|b| k < *b) {
                best = Some(k);
            }
        }
        Ok(best.map(|(_, t)| (rank::AMIDE + 7, format!("{t}{}{pre}diphosphoric tetraamide", if t.is_empty() || pre.is_empty() { "" } else { "-" }))))
    }

    /// エステルの位置を書くポリリン酸 `1-ethyl 3-methyl dihydrogen diphosphate` (P-67.2.2.1):
    /// 端のリンから 1, 3, 5, … (間の酸素も数える)。
    fn located_polyphosphate(&self, path: &[usize], arms: &[(usize, Arm)], swapped: bool) -> R<Option<(u32, String)>> {
        let Some(line) = self.phosphorus_line(path) else { return Ok(None) };
        let (mut rs, mut h, mut neg) = (Vec::new(), 0, 0);
        for (p, a) in arms {
            match a {
                Arm::Or(o, r) => rs.push((line.iter().position(|x| x == p).unwrap_or(0), self.sub(*r, *o, 1, None)?)),
                Arm::Oh => h += 1,
                _ => neg += 1,
            }
        }
        // 替えた橋のロカントが先
        let mut best: Option<(String, Vec<usize>, Vec<Vec<usize>>, String)> = None;
        for back in [false, true] {
            let Some(pre) = (if swapped { self.bridge_prefix(&line, back) } else { Some(String::new()) }) else { return Ok(None) };
            let mut by: Vec<((String, String), &Sub, Vec<usize>)> = Vec::new();
            for (i, s) in &rs {
                let l = 2 * if back { line.len() - 1 - i } else { *i } + 1;
                match by.iter_mut().find(|x| x.0 .1 == s.text) {
                    Some(x) => x.2.push(l),
                    None => by.push(((alpha_key(&s.text), s.text.clone()), s, vec![l])),
                }
            }
            by.sort_by(|a, b| a.0.cmp(&b.0));
            by.iter_mut().for_each(|x| x.2.sort());
            let mut all: Vec<usize> = by.iter().flat_map(|x| x.2.clone()).collect();
            all.sort();
            let words: Vec<String> = by
                .iter()
                .map(|(t, s, l)| {
                    let b = if l.len() > 1 { times(l.len(), s, false) } else if s.simple { t.1.clone() } else { wrap(&t.1) };
                    format!("{}-{b}", l.iter().map(usize::to_string).collect::<Vec<_>>().join(","))
                })
                .collect();
            let new = (pre, all, by.iter().map(|x| x.2.clone()).collect(), words.join(" "));
            if best.as_ref().is_none_or(|b| new < *b) {
                best = Some(new);
            }
        }
        let Some((pre, _, _, w)) = best else { return Ok(None) };
        let n = path.len();
        let rk = if neg > 0 { rank::ANION_ACID } else if h > 0 { rank::ACID } else { rank::ESTER };
        let r = if n == 2 { rank::DIPHOSPHORIC } else { rank::TRIPHOSPHORIC };
        let h = if h > 0 { format!(" {}hydrogen", di(h)) } else { String::new() };
        Ok(Some((rk + r, format!("{w}{h} {pre}{}phosphate", ["di", "tri", "tetra", "penta", "hexa"][n - 2]))))
    }

    /// ヒ素・アンチモン・ケイ素・ホウ素・セレン・テルルのオキソ酸 (P-67.1.1.1) とそのエステル:
    /// `trimethyl borate`, `tetraethyl silicate`, `trimethyl arsorite`。
    fn plain_oxoacid(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full || m.atoms[c].h != 0 || m.atoms[c].rs.is_some() || m.atoms[c].iso.is_some() {
            return Ok(None);
        }
        let (mut oxo, mut arms) = (0, vec![]);
        for &(b, o) in &m.adj[c] {
            match (o, self.arm(c, b)) {
                (2, _) if m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == 0 => oxo += 1,
                (1, a @ (Arm::Oh | Arm::Om)) => arms.push(a),
                (1, Arm::Or(o, r)) if m.is_c_or_link(r) && !m.is_acyl_c(r) || m.el(r) == "Si" && m.others(r, o).iter().all(|x| m.is_c(x.0)) => arms.push(Arm::Or(o, r)),
                _ => return Ok(None),
            }
        }
        let (acid, ate, r) = match (m.el(c), oxo, arms.len()) {
            ("As", 1, 3) => ("arsoric acid", "arsorate", rank::ARSORIC),
            ("As", 0, 3) => ("arsorous acid", "arsorite", rank::ARSORIC + 1),
            ("Sb", 1, 3) => ("stiboric acid", "stiborate", rank::STIBORIC),
            ("Sb", 0, 3) => ("stiborous acid", "stiborite", rank::STIBORIC + 1),
            ("Si", 0, 4) => ("silicic acid", "silicate", rank::SILICIC),
            ("B", 0, 3) => ("boric acid", "borate", rank::BORIC),
            ("Se", 2, 2) => ("selenic acid", "selenate", rank::SELENIC),
            ("Se", 1, 2) => ("selenous acid", "selenite", rank::SELENIC + 1),
            ("Te", 2, 2) => ("telluric acid", "tellurate", rank::TELLURIC),
            ("Te", 1, 2) => ("tellurous acid", "tellurite", rank::TELLURIC + 1),
            _ => return Ok(None),
        };
        self.oxo_acid(&arms, acid, ate, r)
    }

    /// 硫酸・リン酸型のエステル・部分エステル・陰イオン。
    fn oxo_acid(&self, arms: &[Arm], acid: &str, ate: &str, r: u32) -> R<Option<(u32, String)>> {
        let (mut rs, mut h, mut neg) = (vec![], 0, 0);
        for x in arms {
            match x {
                Arm::Or(o, r) => rs.push((*o, *r, "")),
                Arm::Oh => h += 1,
                Arm::Om => neg += 1,
                _ => return Ok(None),
            }
        }
        if rs.is_empty() && neg == 0 {
            return Ok(Some((rank::ACID + r, acid.into())));
        }
        let w = self.words(&rs, h)?;
        let rk = if neg > 0 { rank::ANION_ACID } else if h > 0 { rank::ACID } else { rank::ESTER };
        Ok(Some((rk + r, if w.is_empty() { ate.into() } else { format!("{w} {ate}") })))
    }

    /// リンの酸とその誘導体。立体中心のリンの記述子は酸の名前の前: `propan-2-yl (S)-methylphosphonofluoridate`
    fn phosphoric(&self, c: usize) -> R<Option<(u32, String)>> {
        let Some(cip) = self.m.atoms[c].rs else { return self.phosphoric_plain(c) };
        if self.opt.full {
            return Ok(None);
        }
        Ok(self.phosphoric_plain(c)?.and_then(|(r, t)| {
            let at = t.rfind("phosph")?;
            let at = t[..at].rfind(' ').map_or(0, |i| i + 1);
            Some((r, format!("{}({cip})-{}", &t[..at], &t[at..])))
        }))
    }

    fn phosphoric_plain(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let dbl: Vec<usize> = m.adj[c].iter().filter(|x| x.1 == 2).map(|x| x.0).collect();
        let y: Vec<usize> = m.adj[c].iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
        if m.adj[c].iter().any(|x| x.1 > 2) || dbl.len() > 1 || y.len() + m.atoms[c].h as usize != 3 {
            return Ok(None);
        }
        let x = dbl.first().map(|&d| m.el(d));
        if dbl.first().is_some_and(|&d| m.adj[d].len() > 1 || m.atoms[d].q != 0) {
            return Ok(None);
        }
        let mut arms = Vec::new();
        let mut subs = Vec::new();
        let mut ns = Vec::new();
        let mut sulf = 0;
        let mut hal: Vec<&str> = Vec::new();
        // シアノホスファンは `diphenylphosphanecarbonitrile`
        let acid = x.is_some() || y.iter().any(|&b| !m.is_c(b));
        for &b in &y {
            if let Some(w) = self.pseudo(b, c).filter(|w| acid || *w != "cyanide") {
                hal.push(w);
                continue;
            }
            match self.arm(c, b) {
                Arm::Other(b) if m.is_c_or_link(b) => subs.push(b),
                // `morpholin-4-ylphosphonic acid`: 環の窒素は置換基 (P-67.1.1.2)
                Arm::Other(b) if !self.opt.full && x.is_some() && m.is_ring_n(b) && m.atoms[b].q == 0 => subs.push(b),
                Arm::N(n) => ns.push(n),
                Arm::Hal(h) if !self.opt.full => hal.push(h),
                a @ (Arm::Sh | Arm::Sm) if !self.opt.full => {
                    sulf += 1;
                    arms.push(a)
                }
                a @ (Arm::Oh | Arm::Om | Arm::Or(..)) => arms.push(a),
                a @ Arm::Sr(..) => {
                    sulf += 1;
                    arms.push(a)
                }
                _ => return Ok(None),
            }
        }
        if !hal.is_empty() {
            return self.phosphoric_halide(c, x, &arms, &subs, &ns, &hal);
        }
        // 3 価のリン `phenylphosphonous acid`, `trimethyl phosphite`
        let tri = x.is_none();
        let low = if tri { 2 } else { 0 };
        if tri && self.opt.full && !(subs.is_empty() && arms.len() == 3) {
            return Ok(None);
        }
        if !ns.is_empty() && !self.opt.full && m.atoms[c].h == 0 && sulf == 0 {
            if let Some(t) = self.phosphoric_amide(c, x, &arms, &subs, &ns)? {
                return Ok(Some(t));
            }
        }
        if arms.is_empty() {
            return Ok(None);
        }
        // P=S や P-SR: `O,O-diethyl O-phenyl phosphorothioate`
        if (ns.is_empty() || !self.opt.full) && (x == Some("S") || sulf > 0) {
            let mut rs = Vec::new();
            let mut hs = Vec::new();
            let mut neg = 0;
            for a in &arms {
                match a {
                    Arm::Or(o, r) => rs.push((*o, *r, "O")),
                    Arm::Sr(o, r) => rs.push((*o, *r, "S")),
                    Arm::Oh if !self.opt.full => hs.push("O"),
                    Arm::Sh => hs.push("S"),
                    Arm::Om | Arm::Sm if !self.opt.full => neg += 1,
                    _ => return Ok(None),
                }
            }
            let n = sulf + usize::from(x == Some("S"));
            let th = ["", "thio", "dithio", "trithio", "tetrathio"][n];
            // すべて硫黄なら位置は書かない (`ethyl diethylphosphinodithioate`)
            let all = !tri && n == arms.len() + 1;
            if all {
                rs.iter_mut().for_each(|r| r.2 = "");
            }
            if tri && self.opt.full || !matches!(x, None | Some("O" | "S")) {
                return Ok(None);
            }
            // 3 価: `O,O,S-trimethyl phosphorothioite`, `S-phenyl diethylphosphinothioite`
            // `diphenylphosphinothious acid`, `sodium diphenylphosphinothioite`, `phosphorotrithioite`
            if let (true, [], [_, _], [Arm::Sh], 0) = (tri, &ns[..], &subs[..], &arms[..], m.atoms[c].h) {
                let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
                return Ok(Some((rank::ACID + rank::PHOSPHINIC + 2, format!("{}phosphinothious acid", Prefixes::new(l).text(false)))));
            }
            let salt = ns.is_empty() && neg == arms.len() && n == neg;
            if tri && (hs.len() + neg > 0 && !salt || m.atoms[c].h > 0) || self.opt.full && subs.len() > 1 {
                return Ok(None);
            }
            let mut w = self.words(&rs, 0)?;
            hs.sort();
            if !hs.is_empty() {
                let l = if all { String::new() } else { format!("{}-", hs.join(",")) };
                w = format!("{w}{}{l}{}hydrogen", if w.is_empty() { "" } else { " " }, di(hs.len()));
            }
            if !w.is_empty() {
                w.push(' ');
            }
            // エステルでない酸 `diethylphosphinodithioic acid`, `diphenylphosphinothioic O-acid`
            if let ([], [_, _], [e], [_], 0) = (&ns[..], &subs[..], &hs[..], &arms[..], m.atoms[c].h) {
                let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
                let p = Prefixes::new(l).text(false);
                return Ok(Some((rank::ACID + rank::PHOSPHINIC + 1, if n == 2 { format!("{p}phosphinodithioic acid") } else { format!("{p}phosphinothioic {e}-acid") })));
            }
            // `phosphorothioic O,O,O-acid`, `ethylphosphonodithioic O,S-acid`
            if !tri && rs.is_empty() && neg == 0 && m.atoms[c].h == 0 {
                let tag = if all { " acid".to_string() } else { format!(" {}-acid", hs.join(",")) };
                return self.thio_acid(c, &ns, &subs, &format!("{th}ic{tag}"));
            }
            let kind = if neg > 0 { rank::ANION_ACID } else if !hs.is_empty() { rank::ACID } else { rank::ESTER } + low;
            let ate = if tri { "ite" } else { "ate" };
            if !ns.is_empty() {
                let tags: Vec<_> = ns.iter().zip(["N", "N'"]).map(|(&n, t)| (n, c, At::Tag(t.into()))).collect();
                let mut v = self.tagged(&tags)?;
                for &s in &subs {
                    v.push((At::Tag("P".into()), self.sub(s, c, 1, None)?));
                }
                let p = Prefixes::new(v).text(false);
                return Ok(match (subs.len(), ns.len(), arms.len(), m.atoms[c].h) {
                    (0, 1, 2, 0) => Some((kind + rank::PHOSPHORIC + 1, format!("{w}{p}phosphoramido{th}{ate}"))),
                    (0, 2, 1, 0) => Some((kind + rank::PHOSPHORIC + 1, format!("{w}{p}phosphorodiamido{th}{ate}"))),
                    (1, 1, 1, 0) => Some((kind + rank::PHOSPHONIC + 1, format!("{w}{p}phosphonamido{th}{ate}"))),
                    _ => None,
                });
            }
            return Ok(match subs.len() {
                0 if m.atoms[c].h == 0 => Some((kind + rank::PHOSPHORIC + 1, format!("{w}phosphoro{th}{ate}"))),
                1 => {
                    let s = self.sub(subs[0], c, 1, None)?;
                    Some((kind + rank::PHOSPHONIC + 1, format!("{w}{}phosphono{th}{ate}", s.enc())))
                }
                // `O-ethyl diphenylphosphinothioate`
                2 if m.atoms[c].h == 0 && !self.opt.full => {
                    let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
                    Some((kind + rank::PHOSPHINIC + 1, format!("{w}{}phosphino{th}{ate}", Prefixes::new(l).text(false))))
                }
                _ => None,
            });
        }
        // `O,O,O-trimethyl phosphoroselenoate`
        if x == Some("Se") && !self.opt.full && ns.is_empty() && m.atoms[c].h == 0 {
            let (mut rs, mut h) = (Vec::new(), 0);
            for a in &arms {
                match a {
                    Arm::Or(o, r) => rs.push((*o, *r, "O")),
                    Arm::Oh => h += 1,
                    _ => return Ok(None),
                }
            }
            if rs.is_empty() {
                return self.thio_acid(c, &ns, &subs, &format!("selenoic {}-acid", vec!["O"; h].join(",")));
            }
            let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
            let (mut w, p) = (self.words(&rs, 0)?, Prefixes::new(l).text(false));
            if h > 0 {
                w += &format!(" {}-{}hydrogen", vec!["O"; h].join(","), di(h));
            }
            return Ok(match subs.len() {
                0 => Some((rank::ESTER + rank::PHOSPHORIC + 2, format!("{w} phosphoroselenoate"))),
                1 => Some((rank::ESTER + rank::PHOSPHONIC + 2, format!("{w} {p}phosphonoselenoate"))),
                _ => Some((rank::ESTER + rank::PHOSPHINIC + 2, format!("{w} {p}phosphinoselenoate"))),
            });
        }
        if !matches!(x, None | Some("O")) {
            return Ok(None);
        }
        // 亜リン酸 `OP(O)O` は `phosphorous acid`、一部だけのエステルは `ethyl dihydrogen phosphite`
        if self.opt.full && tri && subs.is_empty() && ns.is_empty() && (m.atoms[c].h == 0 && !arms.iter().all(|a| matches!(a, Arm::Or(..)))) {
            return Ok(None);
        }
        if ns.len() == 1 && subs.is_empty() && arms.len() == 2 && arms.iter().all(|a| matches!(a, Arm::Or(..))) {
            let p = Prefixes::new(self.tagged(&[(ns[0], c, At::Tag("N".into()))])?).text(false);
            return self.oxo_acid(&arms, "", &trivalent(tri, format!("{p}phosphoramidate")), rank::PHOSPHORIC + 1 + low);
        }
        if !ns.is_empty() {
            return Ok(None);
        }
        let mut l = Vec::new();
        for &s in &subs {
            l.push((At::None, self.sub(s, c, 1, None)?));
        }
        let p = Prefixes::new(l).text(false);
        match (subs.len(), m.atoms[c].h) {
            (0, 0) => self.oxo_acid(&arms, if tri { "phosphorous acid" } else { "phosphoric acid" }, if tri { "phosphite" } else { "phosphate" }, rank::PHOSPHORIC + low),
            (0, 1) | (1, 0) => self.oxo_acid(&arms, &trivalent(tri, format!("{p}phosphonic acid")), &trivalent(tri, format!("{p}phosphonate")), rank::PHOSPHONIC + low),
            (2, 0) | (1, 1) | (0, 2) => self.oxo_acid(&arms, &trivalent(tri, format!("{p}phosphinic acid")), &trivalent(tri, format!("{p}phosphinate")), rank::PHOSPHINIC + low / 2),
            _ => Ok(None),
        }
    }

    /// エステルでないチオ酸・セレノ酸 (P-67.1.2.6)。`end` は `thioic O,O-acid` のような後半。
    fn thio_acid(&self, c: usize, ns: &[usize], subs: &[usize], end: &str) -> R<Option<(u32, String)>> {
        let tags: Vec<_> = ns.iter().zip(["N", "N'"]).map(|(&n, t)| (n, c, At::Tag(t.into()))).collect();
        let mut v = self.tagged(&tags)?;
        for &s in subs {
            v.push((if ns.is_empty() { At::None } else { At::Tag("P".into()) }, self.sub(s, c, 1, None)?));
        }
        let (r, stem) = match (subs.len(), ns.len()) {
            (0, 0) => (rank::PHOSPHORIC, "phosphoro"),
            (0, 1) => (rank::PHOSPHORIC, "phosphoramido"),
            (0, 2) => (rank::PHOSPHORIC, "phosphorodiamido"),
            (1, 0) => (rank::PHOSPHONIC, "phosphono"),
            (1, 1) => (rank::PHOSPHONIC, "phosphonamido"),
            (2, 0) => (rank::PHOSPHINIC, "phosphino"),
            _ => return Ok(None),
        };
        Ok(Some((rank::ACID + r + 1, format!("{}{stem}{end}", Prefixes::new(v).text(false)))))
    }

    /// `hexamethylphosphoric triamide`, `N,N-dimethylphosphoramidic acid`, `P,P-diphenylphosphinic amide` (P-67.1.2.4)。
    fn phosphoric_amide(&self, c: usize, x: Option<&str>, arms: &[Arm], subs: &[usize], ns: &[usize]) -> R<Option<(u32, String)>> {
        let th = match x {
            Some("O") | None => "",
            Some("S") if arms.is_empty() => "othio",
            _ => return Ok(None),
        };
        let tri = x.is_none();
        let low = if tri { 2 } else { 0 };
        let mut l: Vec<(usize, usize, At)> = ns.iter().zip(["N", "N'", "N''"]).map(|(&n, t)| (n, c, At::Tag(t.into()))).collect();
        // 置換基の多い窒素から N, N', N''
        let count = |n: usize| std::cmp::Reverse(self.m.adj[n].len());
        let mut order: Vec<usize> = ns.to_vec();
        order.sort_by_key(|&n| count(n));
        for (e, n) in l.iter_mut().zip(order) {
            e.0 = n;
        }
        let mut v = self.tagged(&l)?;
        if ns.len() == 3 && !v.iter().any(|x| x.1.text.ends_with("ylidene")) {
            v = self.drop_all(v, 6);
        }
        for &s in subs {
            v.push((At::Tag("P".into()), self.sub(s, c, 1, None)?));
        }
        let p = Prefixes::new(v).text(false);
        Ok(match (subs.len(), ns.len(), arms.len()) {
            (0, 3, 0) => Some((rank::AMIDE + 7, trivalent(tri, format!("{p}phosphor{th}ic triamide")))),
            (1, 2, 0) => Some((rank::AMIDE + 5, trivalent(tri, format!("{p}phosphon{th}ic diamide")))),
            (2, 1, 0) => Some((rank::AMIDE + 6, trivalent(tri, format!("{p}phosphin{th}ic amide")))),
            (0, 1, 2) => self.oxo_acid(arms, &trivalent(tri, format!("{p}phosphoramidic acid")), &trivalent(tri, format!("{p}phosphoramidate")), rank::PHOSPHORIC + 1 + low)?,
            (0, 2, 1) => self.oxo_acid(arms, &trivalent(tri, format!("{p}phosphorodiamidic acid")), &trivalent(tri, format!("{p}phosphorodiamidate")), rank::PHOSPHORIC + 1 + low)?,
            (1, 1, 1) => self.oxo_acid(arms, &trivalent(tri, format!("{p}phosphonamidic acid")), &trivalent(tri, format!("{p}phosphonamidate")), rank::PHOSPHONIC + 1 + low)?,
            _ => None,
        })
    }

    /// すべての水素が同じ基に替わっているときだけロカントを外す (`hexamethylphosphoric triamide`)。
    fn drop_all(&self, v: Vec<(At, Sub)>, all: usize) -> Vec<(At, Sub)> {
        if v.len() == all { self.drop_locants(v, all) } else { v }
    }

    /// `dimethylarsinic acid`, `(4-aminophenyl)arsonic acid`, `methylstibonic acid` (P-67.1.1.1)。
    fn arsonic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if m.atoms[c].rs.is_some() || m.atoms[c].h > 0 {
            return Ok(None);
        }
        let (mut oxo, mut arms, mut l) = (0, vec![], vec![]);
        for &(b, o) in &m.adj[c] {
            match (o, self.arm(c, b)) {
                (2, _) if m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == 0 => oxo += 1,
                (1, a @ (Arm::Oh | Arm::Om)) => arms.push(a),
                (1, Arm::Other(b)) if m.is_c_or_link(b) => l.push((At::None, self.sub(b, c, 1, None)?)),
                _ => return Ok(None),
            }
        }
        let k = l.len();
        let p = Prefixes::new(l).text(false);
        let el = if m.el(c) == "Sb" { "stib" } else { "ars" };
        if el == "stib" && oxo == 0 {
            return Ok(None);
        }
        match (oxo, arms.len(), k) {
            (1, 2, 1) => self.oxo_acid(&arms, &format!("{p}{el}onic acid"), &format!("{p}{el}onate"), rank::ARSONIC),
            (0, 2, 1) => self.oxo_acid(&arms, &format!("{p}arsonous acid"), &format!("{p}arsonite"), rank::ARSONIC + 1),
            (0, 1, 2) => self.oxo_acid(&arms, &format!("{p}arsinous acid"), &format!("{p}arsinite"), rank::ARSINIC + 1),
            (1, 1, 2) => self.oxo_acid(&arms, &format!("{p}{el}inic acid"), &format!("{p}{el}inate"), rank::ARSINIC),
            _ => Ok(None),
        }
    }

    /// ケイ素・リン・ホウ素などの水素化物に付いた炭素の基 (P-65.1.2.2.2): `trimethylsilanecarbonitrile`,
    /// `methyl trimethylsilanecarboxylate`, `phosphanecarbaldehyde`, `N,1,1-trimethylphosphanecarboxamide`。
    fn hydride_carbon(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full {
            return Ok(None);
        }
        let base = match m.el(c) {
            "Si" => "silane",
            "Ge" => "germane",
            "Sn" => "stannane",
            "P" => "phosphane",
            "As" => "arsane",
            "B" => "borane",
            _ => return Ok(None),
        };
        #[derive(Clone, Copy)]
        enum End {
            Cn,
            Cho,
            Acid,
            Anion,
            Ester(usize, usize),
            Amide(usize),
            Hal(&'static str),
        }
        let kind = |b: usize| -> Option<End> {
            if m.is_cyano(b) {
                return Some(End::Cn);
            }
            let k = m.acyl(b)?;
            if m.el(k.x) != "O" || m.adj[k.x].len() > 1 || m.atoms[k.x].q != 0 || k.z.len() > 1 || m.adj[b].iter().any(|x| m.atoms[x.0].iso.is_some()) || m.atoms[b].iso.is_some() {
                return None;
            }
            let &[y] = &k.y[..] else { return (k.y.is_empty() && m.atoms[b].h == 1).then_some(End::Cho) };
            match self.arm(b, y) {
                Arm::Oh => Some(End::Acid),
                Arm::Om => Some(End::Anion),
                Arm::Or(o, r) if m.is_c(r) && !m.is_acyl_c(r) => Some(End::Ester(o, r)),
                Arm::N(n) if m.others(n, b).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) => Some(End::Amide(n)),
                Arm::Hal(h) => Some(End::Hal(h)),
                _ => None,
            }
        };
        let ends: Vec<(usize, End)> = m.adj[c].iter().filter(|x| m.is_c(x.0) && !m.in_ring(x.0)).filter_map(|x| Some((x.0, kind(x.0)?))).collect();
        let &[(e, k)] = &ends[..] else { return Ok(None) };
        // `dimethoxy(phenyl)silanecarbaldehyde`, `(dimethylamino)di(methyl)silanecarbonitrile`
        let side = |b: usize| {
            matches!(m.el(c), "Si" | "Ge" | "B") && m.atoms[b].q == 0 && !m.in_ring(b) && match m.el(b) {
                "N" => m.others(b, c).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)),
                "O" => m.others(b, c).iter().any(|x| m.is_c(x.0) && !m.is_acyl_c(x.0)),
                _ => false,
            }
        };
        if m.atoms[c].rs.is_some() || m.atoms[c].q != 0 || m.atoms[c].iso.is_some() || m.lambda(c).is_some() || m.adj[c].iter().any(|x| x.1 != 1 || !(m.is_c(x.0) || m.halide(x.0).is_some() || side(x.0))) {
            return Ok(None);
        }
        // 炭素の母体にも同じ基があれば、そちらに任せる
        let same = (0..m.atoms.len()).filter(|&b| m.is_c(b) && kind(b).is_some_and(|x| std::mem::discriminant(&x) == std::mem::discriminant(&k))).count();
        if same > 1 {
            return Ok(None);
        }
        let mut l = Vec::new();
        for x in m.others(c, e) {
            l.push((At::None, self.sub(x.0, c, 1, None)?));
        }
        let mut words = String::new();
        let (r, w) = match k {
            End::Cn => (rank::NITRILE, "carbonitrile".to_string()),
            End::Cho => (rank::ALDEHYDE, "carbaldehyde".into()),
            End::Acid => (rank::ACID, "carboxylic acid".into()),
            End::Anion => (rank::ANION_ACID, "carboxylate".into()),
            End::Hal(h) => (rank::HALIDE, format!("carbonyl {h}")),
            End::Ester(o, r) => {
                words = self.words(&[(o, r, "")], 0)? + " ";
                (rank::ESTER, "carboxylate".into())
            }
            End::Amide(n) => {
                let far = self.tagged(&[(n, e, At::Tag("N".into()))])?;
                if !far.is_empty() {
                    l.iter_mut().for_each(|x| x.0 = At::Loc(Loc::num(1)));
                }
                l.extend(far);
                (rank::AMIDE, "carboxamide".into())
            }
        };
        Ok(Some((r, format!("{words}{}{base}{w}", Prefixes::new(l).text(false)))))
    }

    /// スルホキシイミン `dimethyl(phenylimino)-lambda6-sulfanone` (P-68.4.3.2)、
    /// `(methylimino)-lambda6-sulfanedione`、`ethyl(methyl)-lambda4-sulfanediimine`。
    fn sulfanone(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let (mut oxo, mut imino, mut l, mut thial) = (0, vec![], vec![], None);
        for &(b, o) in &m.adj[c] {
            match (o, m.el(b)) {
                (2, "O") if m.adj[b].len() == 1 && m.atoms[b].q == 0 => oxo += 1,
                (2, "N") if m.atoms[b].q == 0 && !m.in_ring(b) && m.others(b, c).iter().all(|x| x.1 == 1 && m.is_c(x.0)) && !m.ez.contains_key(&key(c, b)) => imino.push(b),
                (2, "C") if thial.is_none() && m.atoms[b].q == 0 => thial = Some((b, m.ez.get(&key(c, b)).copied())),
                (1, "C") => l.push((At::None, self.sub(b, c, 1, None)?)),
                _ => return Ok(None),
            }
        }
        let st = m.atoms[c].rs.map(|r| format!("({r})-")).unwrap_or_default();
        // N の置換基だけなら位置は書かない (P-14.3.4.5)
        if oxo == 0 && thial.is_none() && imino.len() > 1 && l.is_empty() && st.is_empty() && imino.iter().all(|&b| m.atoms[b].h == 0 && m.others(b, c).len() == 1) {
            let l = imino.iter().map(|&b| Ok((At::None, self.sub(m.others(b, c)[0].0, b, 1, None)?))).collect::<R<Vec<_>>>()?;
            return Ok(Some((rank::IMINE - 1, format!("{}-lambda{}-sulfane{}imine", Prefixes::new(l).text(false), m.bond_sum(c), di(imino.len())))));
        }
        // `S,S-diethyl-N-phenyl-lambda4-sulfanimine` (P-68.4.3.3)
        if oxo == 0 && thial.is_none() && imino.len() == 1 && m.bond_sum(c) == 4 && m.atoms[c].h == 0 && m.others(imino[0], c).iter().all(|x| !m.is_acyl_c(x.0)) {
            let mut v: Vec<(At, Sub)> = l.into_iter().map(|x| (At::Tag("S".into()), x.1)).collect();
            v.extend(self.tagged(&[(imino[0], c, At::Tag("N".into()))])?);
            return Ok(Some((rank::IMINE - 1, format!("{st}{}-lambda4-sulfanimine", Prefixes::new(self.drop_same(v, 3)).text(false)))));
        }
        // `diphenyl-lambda6-sulfanediimine` (P-68.4.3.5)
        if oxo == 0 && thial.is_none() && imino.len() == 2 && m.atoms[c].h == 0 && l.len() == 2 && imino.iter().all(|&b| m.atoms[b].h == 1) {
            return Ok(Some((rank::IMINE - 1, format!("{st}{}-lambda6-sulfanediimine", Prefixes::new(l).text(false)))));
        }
        // `propylidene-lambda4-sulfanone`, `dimethyl(methylidene)-lambda6-sulfanone`
        let ylidene = thial.is_some();
        if let Some((x, z)) = thial {
            l.push((At::None, self.sub(x, c, 2, z)?));
        }
        if oxo == 0 || imino.is_empty() && !ylidene || m.atoms[c].h > 0 {
            return Ok(None);
        }
        for b in imino {
            l.push((At::None, self.sub(b, c, 2, None)?));
        }
        let one = crate::text::mult_suffix(oxo, "one");
        Ok(Some((rank::KETONE + 3, format!("{st}{}-lambda{}-{}", Prefixes::new(l).text(false), m.bond_sum(c), crate::text::attach("sulfane", "", &one)))))
    }

    /// `phenylphosphonic dichloride`, `diethyl phosphorochloridate` (P-67.1.2.5)。
    #[allow(clippy::too_many_arguments)]
    fn phosphoric_halide(&self, c: usize, x: Option<&str>, arms: &[Arm], subs: &[usize], ns: &[usize], hal: &[&str]) -> R<Option<(u32, String)>> {
        let m = self.m;
        let th = match x {
            Some("O") | None => "",
            Some("S") => "othio",
            _ => return Ok(None),
        };
        // `phosphorisocyanatidic dichloride`, `N,N-dimethylphosphoramidisocyanatidic chloride`
        let (real, fake): (Vec<&str>, Vec<&str>) = hal.iter().partition(|h| matches!(**h, "fluoride" | "chloride" | "bromide" | "iodide"));
        if let ([h, rest @ ..], &[p], [], [], true, 0) = (&real[..], &fake[..], arms, subs, x.is_some(), m.atoms[c].h) {
            if rest.iter().any(|g| g != h) || *h == "iodide" || m.adj[c].iter().any(|b| m.atoms[b.0].iso.is_some()) {
                return Ok(None);
            }
            return Ok(match ns {
                [] => infix("phosphor", p, 1, &format!("{th}ic")).map(|t| (rank::HALIDE + 7, format!("{t} {}{h}", di(real.len())))),
                &[a] if th.is_empty() => {
                    let q = Prefixes::new(self.tagged(&[(a, c, At::Tag("N".into()))])?).text(false);
                    infix("phosphoramid", p, 1, "ic").map(|t| (rank::HALIDE + 7, format!("{q}{t} {h}")))
                }
                _ => None,
            });
        }
        if m.atoms[c].h > 0 && (self.opt.full || x.is_some()) || hal.iter().any(|h| *h != hal[0]) || m.adj[c].iter().any(|b| m.halide(b.0).is_some() && m.atoms[b.0].iso.is_some()) {
            return Ok(None);
        }
        let tri = x.is_none();
        let n = hal.len();
        let l = subs.iter().map(|&s| Ok((At::None, self.sub(s, c, 1, None)?))).collect::<R<Vec<_>>>()?;
        let p = Prefixes::new(l).text(false);
        let class = format!("{}{}", di(n), hal[0]);
        Ok(match (subs.len(), ns, arms) {
            // `phosphoryl triisocyanate`
            (0, [], []) if n == 3 && !real.contains(&hal[0]) && !tri => Some((rank::HALIDE + 7, format!("phosphor{th}yl tri{}", hal[0]))),
            (1, [], []) if n == 2 => Some((rank::HALIDE + 5, trivalent(tri, format!("{p}phosphon{th}ic {class}")))),
            // `methylphosphinous chloride`
            (1, [], []) if n == 1 && tri && m.atoms[c].h == 1 => Some((rank::HALIDE + 6, format!("{p}phosphinous {class}"))),
            _ if m.atoms[c].h > 0 => None,
            (2, [], []) => Some((rank::HALIDE + 6, trivalent(tri, format!("{p}phosphin{th}ic {class}")))),
            (0, &[a], []) if n == 2 => {
                let q = Prefixes::new(self.tagged(&[(a, c, At::Tag("N".into()))])?).text(false);
                Some((rank::HALIDE + 7, trivalent(tri, format!("{q}phosphoramid{th}ic {class}"))))
            }
            // `N,N-di(propan-2-yl)phosphorodiamidous chloride`, `N,N,N',N'-tetramethylphosphorodiamidic chloride`
            (0, &[a, b], []) if n == 1 => {
                let q = Prefixes::new(self.tagged(&[(a, c, At::Tag("N".into())), (b, c, At::Tag("N'".into()))])?).text(false);
                Some((rank::HALIDE + 7, trivalent(tri, format!("{q}phosphorodiamid{th}ic {class}"))))
            }
            // `S-methyl N-(propan-2-yl)phosphoramidochloridothioate`
            (0, &[a], &[Arm::Or(o, r) | Arm::Sr(o, r)]) if n == 1 && !tri => {
                let (s, el) = (usize::from(x == Some("S")) + usize::from(m.el(o) == "S"), if m.el(o) == "S" { "S" } else { "O" });
                let q = Prefixes::new(self.tagged(&[(a, c, At::Tag("N".into()))])?).text(false);
                let Some(t) = infix("phosphoramid", hal[0], 1, ["ate", "othioate", "odithioate"][s]) else { return Ok(None) };
                Some((rank::ESTER + rank::PHOSPHORIC + 1, format!("{} {q}{t}", self.words(&[(o, r, if s == 1 { el } else { "" })], 0)?)))
            }
            // `2-cyanoethyl N,N-di(propan-2-yl)phosphoramidochloridite`
            (0, &[a], &[Arm::Or(o, r)]) if th.is_empty() && n == 1 => {
                let q = Prefixes::new(self.tagged(&[(a, c, At::Tag("N".into()))])?).text(false);
                let Some(t) = infix("phosphoramid", hal[0], 1, if tri { "ite" } else { "ate" }) else { return Ok(None) };
                Some((rank::ESTER + rank::PHOSPHORIC + if tri { 3 } else { 1 }, format!("{} {q}{t}", self.words(&[(o, r, "")], 0)?)))
            }
            // `N,N-dimethyl-P-methylphosphonamidic chloride`
            (1, &[a], []) if n == 1 && !tri => {
                let mut v = self.tagged(&[(a, c, At::Tag("N".into()))])?;
                v.push((At::Tag("P".into()), self.sub(subs[0], c, 1, None)?));
                Some((rank::HALIDE + 7, format!("{}phosphonamid{th}ic {class}", Prefixes::new(v).text(false))))
            }
            (k @ (0 | 1), [], _) if !arms.is_empty() => {
                let (mut rs, mut hs, mut neg, mut sulf) = (Vec::new(), Vec::new(), 0, usize::from(!th.is_empty()));
                for a in arms {
                    match a {
                        Arm::Or(o, r) => rs.push((*o, *r, "O")),
                        Arm::Sr(o, r) => {
                            sulf += 1;
                            rs.push((*o, *r, "S"))
                        }
                        Arm::Oh if !tri => hs.push("O"),
                        Arm::Sh if !tri => {
                            sulf += 1;
                            hs.push("S")
                        }
                        Arm::Om if !tri => neg += 1,
                        Arm::Sm if !tri => {
                            sulf += 1;
                            neg += 1
                        }
                        _ => return Ok(None),
                    }
                }
                let all = sulf == 0 || sulf == arms.len() + usize::from(!tri);
                if all {
                    rs.iter_mut().for_each(|r| r.2 = "");
                }
                let h = hs.len();
                hs.sort();
                let end = format!("{}{}", ["", "othio", "odithio", "otrithio"][sulf], if tri { "ite" } else { "ate" });
                let acid = if k == 0 { "phosphor" } else { "phosphon" };
                let word = |end: &str| infix(acid, hal[0], n, end);
                let kind = 1 + if tri { 2 } else { 0 } + if k == 0 { rank::PHOSPHORIC } else { rank::PHOSPHONIC };
                if sulf > 0 && rs.is_empty() && neg == 0 {
                    // `phosphorochloridothioic O,O-acid`
                    let Some(ic) = word(&format!("{}ic", &end[..end.len() - 3])) else { return Ok(None) };
                    return Ok(Some((rank::ACID + kind, if all { format!("{p}{ic} acid") } else { format!("{p}{ic} {}-acid", hs.join(",")) })));
                }
                if sulf > 0 && h + neg > 0 {
                    let mut w = self.words(&rs, 0)?;
                    if h > 0 {
                        w += &format!(" {}{}hydrogen", if all { String::new() } else { format!("{}-", hs.join(",")) }, di(h));
                    }
                    let Some(t) = word(&end) else { return Ok(None) };
                    return Ok(Some((if neg > 0 { rank::ANION_ACID } else { rank::ACID } + kind, format!("{w} {p}{t}").trim_start().to_string())));
                }
                if h + neg > 0 {
                    // `phosphorofluoridic acid`, `disodium phosphorofluoridate`
                    let r = 1 + if k == 0 { rank::PHOSPHORIC } else { rank::PHOSPHONIC };
                    let (Some(ic), Some(ate)) = (word("ic"), word("ate")) else { return Ok(None) };
                    return self.oxo_acid(arms, &format!("{p}{ic} acid"), &format!("{p}{ate}"), r);
                }
                let Some(end) = word(&end) else { return Ok(None) };
                Some((rank::ESTER + kind, format!("{} {p}{end}", self.words(&rs, 0)?)))
            }
            _ => None,
        })
    }

    /// `R-O-X`, `R-S-X` (R は炭素) の (R, 陰イオンの語)。
    fn hypohalous(&self, c: usize) -> Option<(usize, String)> {
        let m = self.m;
        let plain = |a: usize| m.atoms[a].q == 0 && m.atoms[a].h == 0 && m.atoms[a].iso.is_none();
        let &[a, b] = &m.adj[c][..] else { return None };
        let (x, r) = if m.halide(a.0).is_some() { (a.0, b) } else { (b.0, a) };
        let acid = match m.halide(x)? {
            "fluoride" => "hypofluorite",
            "chloride" => "hypochlorite",
            "bromide" => "hypobromite",
            _ => "hypoiodite",
        };
        let pre = match m.el(c) {
            "O" => "",
            "S" => "thio",
            "Se" => "seleno",
            _ => "telluro",
        };
        (plain(c) && plain(x) && !m.in_ring(c) && r.1 == 1 && m.is_c(r.0) && !m.is_acyl_c(r.0)).then(|| (r.0, format!("{pre}{acid}")))
    }

    /// 次亜ハロゲン酸のエステル: `phenyl hypofluorite`, `methyl thiohypochlorite` (P-67.1.3.2)。
    fn hypohalite(&self, c: usize) -> R<Option<(u32, String)>> {
        let Some((r, word)) = self.hypohalous(c) else { return Ok(None) };
        let m = self.m;
        let rk = rank::ESTER + rank::NITRIC + 1;
        let all: Vec<(usize, usize)> = (0..m.atoms.len()).filter_map(|a| self.hypohalous(a).filter(|e| e.1 == word).map(|e| (a, e.0))).collect();
        if all.len() > 1 && !self.opt.single {
            let own = all.iter().flat_map(|e| m.adj[e.0].iter().map(|x| x.0).filter(|&x| x != e.1).chain([e.0])).collect();
            if let Ok(l) = self.linker(&own, all.iter().map(|e| (e.1, e.0)).collect()) {
                let k = ["bis", "tris", "tetrakis"].get(all.len() - 2);
                if let Some(k) = k {
                    return Ok(Some((rk, format!("{} {k}({word})", l.text))));
                }
            }
        }
        Ok(Some((rk, format!("{} {word}", self.sub(r, c, 1, None)?.text))))
    }

    /// 硝酸・亜硝酸のエステル: `pentyl nitrite`, `propane-1,2,3-triyl trinitrate` (P-67.1.3.2)。
    fn nitric(&self, n: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // (-ate の語, O, R)
        let ester = |n: usize| {
            if !matches!(m.el(n), "N" | "Cl" | "Br" | "I") || m.in_ring(n) || m.atoms[n].iso.is_some() {
                return None;
            }
            let lone = |b: usize, q: i8| m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == q && m.atoms[b].iso.is_none();
            let dbl = m.adj[n].iter().filter(|x| x.1 == 2 && lone(x.0, 0)).count();
            let neg = m.adj[n].iter().filter(|x| x.1 == 1 && lone(x.0, -1)).count();
            let word = match (m.el(n), m.atoms[n].q, dbl, neg, m.adj[n].len()) {
                ("N", 1, 1, 1, 3) => "nitrate",
                ("N", 0, 1, 0, 2) => "nitrite",
                // `3-oxobutyl bromate` (P-67.1.3.2)
                ("Cl", 0, 1, 0, 2) => "chlorite",
                ("Cl", 0, 2, 0, 3) => "chlorate",
                ("Cl", 0, 3, 0, 4) => "perchlorate",
                ("Br", 0, 1, 0, 2) => "bromite",
                ("Br", 0, 2, 0, 3) => "bromate",
                ("Br", 0, 3, 0, 4) => "perbromate",
                ("I", 0, 1, 0, 2) => "iodite",
                ("I", 0, 2, 0, 3) => "iodate",
                ("I", 0, 3, 0, 4) => "periodate",
                _ => return None,
            };
            let o = m.adj[n].iter().find(|x| x.1 == 1 && m.adj[x.0].len() == 2 && m.el(x.0) == "O" && m.atoms[x.0].iso.is_none())?.0;
            let r = m.others(o, n)[0].0;
            (m.is_c(r) && !m.is_acyl_c(r)).then_some((word, o, r))
        };
        let Some((word, o, r)) = ester(n) else { return Ok(None) };
        let all: Vec<(usize, usize, usize)> = (0..m.atoms.len()).filter_map(|a| ester(a).filter(|e| e.0 == word).map(|e| (a, e.1, e.2))).collect();
        if all.len() > 1 && !self.opt.single {
            let own = all.iter().flat_map(|e| m.adj[e.0].iter().map(|x| x.0).chain([e.0])).collect();
            if let Ok(l) = self.linker(&own, all.iter().map(|e| (e.2, e.1)).collect()) {
                return Ok(Some((rank::ESTER + rank::NITRIC, format!("{} {}{word}", l.text, di(all.len())))));
            }
        }
        Ok(Some((rank::ESTER + rank::NITRIC, format!("{} {word}", self.sub(r, o, 1, None)?.text))))
    }

    /// ニトロ・ニトロソの N `n` の付いたアミンの N (環・ヒドラジン・電荷・同位体は除く): (アミンの N, 硝酸か)。
    pub(crate) fn nitro_amide(&self, n: usize) -> Option<(usize, bool)> {
        let m = self.m;
        if m.el(n) != "N" || m.in_ring(n) || m.atoms[n].iso.is_some() {
            return None;
        }
        let lone = |b: usize, q: i8| m.el(b) == "O" && m.adj[b].len() == 1 && m.atoms[b].q == q && m.atoms[b].iso.is_none();
        let dbl = m.adj[n].iter().filter(|x| x.1 == 2 && lone(x.0, 0)).count();
        let neg = m.adj[n].iter().filter(|x| x.1 == 1 && lone(x.0, -1)).count();
        let nitric = match (m.atoms[n].q, dbl, neg, m.adj[n].len()) {
            (1, 1, 1, 3) => true,
            (0, 1, 0, 2) => false,
            _ => return None,
        };
        let a = m.adj[n].iter().find(|x| x.1 == 1 && m.plain_n(x.0)).map(|x| x.0)?;
        let ok = !m.in_ring(a) && m.atoms[a].iso.is_none() && m.others(a, n).iter().all(|x| m.is_c_or_link(x.0) || x.1 == 1 && m.atoms[x.0].iso.is_none() && self.nitro_n(x.0));
        ok.then_some((a, nitric))
    }

    /// ニトロ基かニトロソ基の N。
    fn nitro_n(&self, n: usize) -> bool {
        let m = self.m;
        m.el(n) == "N" && !m.in_ring(n) && m.adj[n].iter().filter(|x| m.el(x.0) == "O" && m.adj[x.0].len() == 1).count() == if m.atoms[n].q == 1 { 2 } else { 1 } && m.adj[n].iter().any(|x| x.1 == 2)
    }

    /// `dipropylnitrous amide`, `methyl(nitro)nitramide`, `N,N'-(ethane-1,2-diyl)dinitramide` (P-67.1.2.6.3)。
    fn nitric_amide(&self, n: usize) -> R<Option<(u32, String)>> {
        let Some((a, nitric)) = self.nitro_amide(n) else { return Ok(None) };
        let rk = rank::AMIDE + 12 + u32::from(!nitric);
        let word = if nitric { "nitramide" } else { "nitrous amide" };
        let mut v = self.tagged(&[(a, n, At::Tag("N".into()))])?;
        // 倍数命名の単位では N の位置が要る
        if v.iter().all(|x| x.1.text != "\u{1}") {
            v.iter_mut().for_each(|x| x.0 = At::None);
        }
        Ok(Some((rk, format!("{}{word}", Prefixes::new(v).text(false)))))
    }

    /// `oxamic acid`, `methyl oxamate` (P-65.1.1.1)。`c`: 酸の炭素。
    fn oxamic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let part = |c: usize| m.acyl(c).filter(|k| m.el(k.x) == "O" && k.y.len() == 1 && k.z.len() == 1 && m.is_c(k.z[0]) && [c, k.x, k.y[0]].iter().all(|&a| m.atoms[a].iso.is_none()));
        let Some(k) = part(c).filter(|k| m.el(k.y[0]) == "O" || m.halide(k.y[0]).is_some()) else { return Ok(None) };
        let Some(d) = part(k.z[0]) else { return Ok(None) };
        let n = d.y[0];
        // ほかにカルボン酸・エステルがあれば、多いほうを選ぶ普通の道に任せる
        let more = (0..m.atoms.len()).any(|a| a != c && m.acyl(a).is_some_and(|j| m.el(j.x) == "O" && j.y.iter().any(|&b| m.el(b) == "O")));
        if more || !m.plain_n(n) || m.hydrazine_partner(n).is_some() || m.adj[n].iter().any(|x| x.1 != 1) {
            return Ok(None);
        }
        // 置換体は `anilino(oxo)acetic acid` (P-65.1.6.2)
        if m.atoms[n].h != 2 {
            return Ok(None);
        }
        Ok(match self.arm(c, k.y[0]) {
            // `oxamoyl bromide` (P-65.5.1)
            Arm::Hal(h) => Some((rank::HALIDE, format!("oxamoyl {h}"))),
            Arm::Oh => Some((rank::ACID, "oxamic acid".into())),
            Arm::Om => Some((rank::ANION_ACID, "oxamate".into())),
            Arm::Or(o, r) if !m.is_acyl_c(r) => Some((rank::ESTER, format!("{} oxamate", self.words(&[(o, r, "")], 0)?))),
            _ => None,
        })
    }

    /// 同じ元素の鎖の母体 `hexamethyldisilane`, `dimethyltrisulfane` (P-21.2.2)。`a` が鎖の中なら
    /// (最初の原子のときだけ) 候補を、鎖の中でなければ None を返す。
    pub(crate) fn hydride_chains(&self, a: usize, n_ring: bool) -> Option<Vec<(u32, String)>> {
        let m = self.m;
        let el = m.el(a);
        let (root, least, r) = match el {
            "Si" => ("silane", 2, 4),
            "Ge" => ("germane", 2, 5),
            "Sn" => ("stannane", 2, 6),
            "S" => ("sulfane", 3, 9),
            "Se" => ("selane", 3, 9),
            "Te" => ("tellane", 3, 9),
            // `diborane(4)` (P-68.1.1.2.1)
            "B" => ("borane", 2, 8),
            // `tetraphenyldiphosphane`, `tetramethyldiarsane`
            "P" => ("phosphane", 2, 0),
            "As" => ("arsane", 2, 1),
            "Sb" => ("stibane", 2, 2),
            "Bi" => ("bismuthane", 2, 3),
            _ => return None,
        };
        let ok = |b: usize| m.el(b) == el && !m.in_ring(b) && m.atoms[b].q == 0 && m.lambda(b).is_none() && m.atoms[b].iso.is_none() && m.atoms[b].rs.is_none();
        if self.opt.full || !ok(a) {
            return None;
        }
        let all: Vec<usize> = (0..m.atoms.len()).filter(|&b| ok(b)).collect();
        // P-OH (亜ホスフィン酸) や P-N (アミン) のある鎖は、それぞれの主特性基の名前に任せる
        let plain = |x: usize, b: usize| m.el(x) == el || m.is_c(x) || m.is_c_or_link(x) || matches!(m.el(x), "Si" | "Ge" | "Sn" | "B" | "F" | "Cl" | "Br" | "I") || m.el(x) == "N" && m.adj[x].len() > 1 && m.others(x, b).iter().all(|o| m.el(o.0) == "O");
        if r < 4 && all.iter().any(|&b| m.adj[b].iter().any(|x| m.el(x.0) != el && (x.1 != 1 || !plain(x.0, b)))) {
            return None;
        }
        let hetero_ring = (0..m.atoms.len()).any(|b| m.in_ring(b) && !m.is_c(b));
        let paths = self.end_paths(&all, &|x| ok(x));
        let len = paths.iter().map(Vec::len).max().unwrap_or(0);
        if len < least || !paths.iter().any(|p| p.len() >= least && p.contains(&a)) {
            return None;
        }
        // 二重結合のある鎖は 2 原子のもの (`tetramethyldisilene`, `1,2-diphenyldiphosphene`) だけ扱う
        let double = paths.iter().any(|p| p.windows(2).any(|w| m.order(w[0], w[1]) != 1));
        if double && (len != 2 || r >= 8 || all.len() != 2 || m.order(all[0], all[1]) != 2) {
            return None;
        }
        // `[S-]SSS[S-]`: 端のイオンも同じ元素の鎖なら扱わない
        if all.iter().any(|&b| m.adj[b].iter().any(|x| m.el(x.0) == el && !ok(x.0))) {
            return None;
        }
        // (鎖の外に同じ元素の原子があってもよい: `[(trimethylsilyl)methyl]disilane`)
        if paths.iter().filter(|p| p.len() >= least).flatten().min() != Some(&a) {
            return Some(vec![]);
        }
        let lead = if r == 9 { None } else { self.chain_lead(&all) };
        let hits = |p: &[usize]| -> Vec<Loc> { p.iter().enumerate().flat_map(|(i, &x)| m.adj[x].iter().filter(|y| lead.is_some() && self.chain_end(y.0) == lead).map(move |_| Loc::num(i + 1)).collect::<Vec<_>>()).collect() };
        let most = paths.iter().filter(|p| p.len() >= least).map(|p| hits(p).len()).max().unwrap_or(0);
        let len = paths.iter().filter(|p| p.len() >= least && hits(p).len() == most).map(Vec::len).max().unwrap_or(len);
        let rk = if let (true, Some(g)) = (most > 0, lead) { g.0 - 1 } else if n_ring || r == 9 && hetero_ring { rank::NONE + 1 } else { rank::HETERO + r };
        let mut best = None;
        for p in paths.iter().filter(|p| p.len() == len && hits(p).len() == most) {
            let l: Vec<(usize, usize, At)> = p.iter().enumerate().map(|(i, &x)| (x, if i > 0 { p[i - 1] } else { p[1] }, At::Loc(Loc::num(i + 1)))).collect();
            let Ok(v) = self.tagged(&l) else { continue };
            let locs = hits(p);
            let mut left = locs.clone();
            let v: Vec<(At, Sub)> = v.into_iter().filter(|(at, s)| left.iter().position(|x| lead.is_some_and(|g| s.text == g.2) && *at == At::Loc(x.clone())).map(|i| left.remove(i)).is_none()).collect();
            let low = Prefixes::new(v.clone()).low();
            let n = v.len();
            let free = match r {
                9 => 2,
                0..=3 | 8 => len + 2,
                _ => 2 * len + 2,
            } - 2 * usize::from(double);
            // 置換できる水素が 1 種類だけの母体では、1 つの置換基にもロカントを付けない
            // (倍数命名の単位では、つなぐ位置が要る: `1,1'-methylenebis(disilane)`)
            let linked = p.iter().any(|&x| m.adj[x].iter().any(|y| m.is_c_or_link(y.0) && !m.is_c(y.0)));
            let v = if !locs.is_empty() || linked || n == 1 && len > 2 && r != 9 { v } else { self.drop_locants(v, free) };
            let root = if double { format!("{}ene", root.trim_end_matches("ane")) } else { root.to_string() };
            let mut text = format!("{}{}{root}", Prefixes::new(v).text(false), di(len));
            if r == 8 {
                text.push_str(&format!("({})", len + 2));
            }
            if !locs.is_empty() {
                text = crate::text::attach(&text, &crate::loc::join(&locs), &crate::text::mult_suffix(locs.len(), lead.map_or("ol", |g| g.1)));
            }
            if let Some(z) = m.ez.get(&crate::mol::key(p[0], p[1])).filter(|_| double) {
                text = format!("({z})-{text}");
            }
            let k = (locs, std::cmp::Reverse(n), low, text);
            if best.as_ref().is_none_or(|b| k < *b) {
                best = Some(k);
            }
        }
        best.map(|b| vec![(rk, b.3)])
    }

    /// 同じ元素の鎖 (`a` を含む、母体になるもの) の原子。
    pub(crate) fn hydride_chain(&self, a: usize) -> BTreeSet<usize> {
        let m = self.m;
        let mut set = BTreeSet::from([a]);
        let mut st = vec![a];
        while let Some(x) = st.pop() {
            st.extend(m.adj[x].iter().map(|y| y.0).filter(|&y| m.el(y) == m.el(a) && set.insert(y)));
        }
        set
    }

    /// ケイ素などの鎖に付く主特性基 (順位, 接尾語, 接頭語)。
    fn chain_end(&self, y: usize) -> Option<(u32, &'static str, &'static str)> {
        let m = self.m;
        let cold = |a: usize| m.atoms[a].iso.is_none() && m.atoms[a].q == 0 && !m.in_ring(a);
        let end = |a: usize, h: u8| cold(a) && m.adj[a].len() == 1 && m.atoms[a].h as u8 == h;
        if m.el(y) == "O" && end(y, 1) {
            return Some((rank::OL, "ol", "hydroxy"));
        }
        if !m.is_c(y) || !cold(y) || m.atoms[y].h > 0 {
            return None;
        }
        let mut l: Vec<(u8, &str, usize)> = m.adj[y].iter().filter(|x| m.el(x.0) == "O" || m.el(x.0) == "N").map(|x| (x.1, m.el(x.0), x.0)).collect();
        l.sort();
        match &l[..] {
            &[(1, "O", a), (2, "O", b)] if end(a, 1) && end(b, 0) => Some((rank::ACID, "carboxylic acid", "carboxy")),
            &[(1, "N", a), (2, "O", b)] if end(a, 2) && end(b, 0) => Some((rank::AMIDE, "carboxamide", "carbamoyl")),
            &[(1, "N", a), (2, "N", b)] if end(a, 2) && end(b, 1) => Some((rank::AMIDE + 3, "carboximidamide", "carbamimidoyl")),
            &[(3, "N", a)] if end(a, 0) => Some((rank::NITRILE, "carbonitrile", "cyano")),
            _ => None,
        }
    }

    /// 鎖の原子 `all` に付く最上位の主特性基。
    fn chain_lead(&self, all: &[usize]) -> Option<(u32, &'static str, &'static str)> {
        all.iter().flat_map(|&x| self.m.adj[x].iter()).filter_map(|y| self.chain_end(y.0)).min()
    }

    /// `hexamethyldisiloxane`, `1,1,3,3-tetramethyldisiloxane-1,3-diol` (P-21.2.3.1)。
    pub(crate) fn siloxane(&self, a: usize, n_ring: bool) -> Option<Vec<(u32, String)>> {
        let m = self.m;
        let el = m.el(a);
        let (root, r) = match el {
            "Si" => ("siloxane", 4),
            "Ge" => ("germoxane", 5),
            "Sn" => ("stannoxane", 6),
            // `tetramethyldiboroxane` (P-68.1.4.2)。ボロン酸の無水物などは扱わない
            "B" if m.adj[a].iter().all(|x| m.is_c(x.0) || m.el(x.0) == "O" && m.others(x.0, a).iter().all(|y| m.el(y.0) == "B")) => ("boroxane", 8),
            _ => return None,
        };
        let ok = |b: usize| m.el(b) == el && (el != "B" || m.adj[b].iter().all(|x| m.is_c(x.0) || m.el(x.0) == "O" && m.adj[x.0].len() == 2 && m.others(x.0, b).iter().all(|y| m.el(y.0) == "B"))) && !m.in_ring(b) && m.atoms[b].q == 0 && m.lambda(b).is_none() && m.atoms[b].iso.is_none() && m.atoms[b].rs.is_none() && m.adj[b].iter().all(|x| x.1 == 1 && m.el(x.0) != el);
        if self.opt.full || !ok(a) {
            return None;
        }
        let next = |b: usize| -> Vec<(usize, usize)> {
            let o = m.adj[b].iter().map(|x| x.0).filter(|&o| m.el(o) == "O" && !m.in_ring(o) && m.atoms[o].iso.is_none() && m.atoms[o].q == 0 && m.adj[o].len() == 2);
            o.filter_map(|o| Some((o, m.others(o, b)[0].0)).filter(|x| ok(x.1))).collect()
        };
        if next(a).is_empty() {
            return None;
        }
        // Si, O, Si, … の路
        let all: Vec<usize> = (0..m.atoms.len()).filter(|&b| ok(b)).collect();
        let mut paths: Vec<Vec<usize>> = Vec::new();
        for &b in &all {
            let mut st = vec![vec![b]];
            while let Some(p) = st.pop() {
                for (o, c) in next(*p.last().unwrap()) {
                    if !p.contains(&c) {
                        let mut q = p.clone();
                        q.extend([o, c]);
                        st.push(q);
                    }
                }
                paths.push(p);
            }
            if paths.len() > 5000 {
                return None;
            }
        }
        let lead = self.chain_lead(&all);
        let oh = |p: &[usize]| -> Vec<(usize, usize)> {
            p.iter().step_by(2).enumerate().flat_map(|(i, &x)| m.adj[x].iter().filter(|y| lead.is_some() && self.chain_end(y.0) == lead).map(move |y| (2 * i + 1, y.0)).collect::<Vec<_>>()).collect()
        };
        // 主特性基の多いもの、長いもの、置換基の多いもの、番号の小さいもの
        let top = paths.iter().map(|p| (oh(p).len(), p.len())).max()?;
        // `…silanetriol` のほうが主特性基が多い
        if top.1 < 3 {
            return None;
        }
        if a != *all.iter().find(|&&b| !next(b).is_empty())? {
            return Some(vec![]);
        }
        let mut best = None;
        for p in paths.iter().filter(|p| (oh(p).len(), p.len()) == top) {
            let k = p.len() / 2 + 1;
            let ols = oh(p);
            let l: Vec<(usize, usize, At)> = p.iter().enumerate().map(|(i, &x)| (x, if i > 0 { p[i - 1] } else { p[1] }, At::Loc(Loc::num(i + 1)))).collect();
            let Ok(v) = self.tagged(&l) else { continue };
            // `tagged` は主特性基も数えるので外す
            let locs: Vec<Loc> = ols.iter().map(|x| Loc::num(x.0)).collect();
            let mut left = locs.clone();
            let v: Vec<(At, Sub)> = v
                .into_iter()
                .filter(|(at, s)| match left.iter().position(|x| lead.is_some_and(|g| s.text == g.2) && *at == At::Loc(x.clone())) {
                    Some(i) => {
                        left.remove(i);
                        false
                    }
                    None => true,
                })
                .collect();
            let low = Prefixes::new(v.clone()).low();
            let n = v.len();
            let v = if !locs.is_empty() || n == 1 && k > 2 { v } else { self.drop_locants(v, if el == "B" { k + 2 } else { 2 * k + 2 }) };
            let mut t = format!("{}{}{root}", Prefixes::new(v).text(false), di(k));
            if !locs.is_empty() {
                t = crate::text::attach(&t, &crate::loc::join(&locs), &crate::text::mult_suffix(locs.len(), lead.map_or("ol", |g| g.1)));
            }
            let x = (locs, std::cmp::Reverse(n), low, t);
            if best.as_ref().is_none_or(|b| x < *b) {
                best = Some(x);
            }
        }
        let rk = if let (true, Some(g)) = (top.0 > 0, lead) { g.0 - 1 } else if n_ring { rank::NONE + 1 } else { rank::HETERO + r };
        best.map(|b| vec![(rk, b.3)])
    }

    /// `N,N-diethyl-1,1,1-trimethylsilanamine` (P-62.2.1.1): ケイ素は炭素より上位の母体。
    /// ゲルマニウム・スズ・鉛・ホウ素も同じ: `1,1-diethyl-N-methylboranamine` (P-44.1.2)。
    fn silanamine(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let amine = |n: usize| m.plain_n(n) && m.hydrazine_partner(n).is_none() && m.adj[n].iter().all(|x| x.1 == 1 && !m.is_acyl_c(x.0) && matches!(m.el(x.0), "C" | "Si" | "Ge" | "Sn" | "Pb" | "B"));
        // 上位から (P-44.1.2)
        const ROOTS: [(&str, &str); 5] = [("Si", "silane"), ("Ge", "germane"), ("Sn", "stannane"), ("Pb", "plumbane"), ("B", "borane")];
        let Some(level) = ROOTS.iter().position(|x| x.0 == m.el(c)) else { return Ok(None) };
        let root = ROOTS[level].1;
        if level > 0 && m.adj[c].len() + usize::from(m.atoms[c].h) != if root == "borane" { 3 } else { 4 } {
            return Ok(None);
        }
        let near: Vec<usize> = m.adj[c].iter().map(|x| x.0).filter(|&b| m.el(b) == "N").collect();
        // `methylsilanetriamine`, `N,N,N',N'-tetraethyl-1,1-dimethylsilanediamine`
        if near.len() > 1 {
            let same = |n: usize| amine(n) && m.atoms[n].iso.is_none();
            let plain = near.iter().all(|&n| same(n)) && m.atoms[c].rs.is_none() && m.atoms[c].iso.is_none() && m.adj[c].iter().all(|x| x.1 == 1 && (near.contains(&x.0) || m.is_c(x.0) || m.halide(x.0).is_some()));
            if !plain || (0..m.atoms.len()).any(|a| m.el(a) == "N" && !near.contains(&a) && amine(a)) {
                return Ok(None);
            }
            let mut orders: Vec<Vec<usize>> = vec![vec![]];
            for _ in &near {
                orders = orders.iter().flat_map(|o| near.iter().filter(|n| !o.contains(n)).map(|&n| [&o[..], &[n]].concat()).collect::<Vec<_>>()).collect();
            }
            let mut best = None;
            for o in orders {
                let mut l: Vec<(usize, usize, At)> = o.iter().enumerate().map(|(i, &n)| (n, c, At::Tag(format!("N{}", "'".repeat(i))))).collect();
                let far = self.tagged(&l)?.len();
                l.push((c, o[0], At::Loc(Loc::num(1))));
                let mut v = self.tagged(&l)?;
                v.retain(|x| x.0 != At::Loc(Loc::num(1)) || x.1.text != "amino" || far > 0);
                if far == 0 {
                    v.iter_mut().for_each(|x| x.0 = At::None);
                }
                let k = (Prefixes::new(v.clone()).low(), format!("{}{root}{}", Prefixes::new(v).text(false), crate::text::mult_suffix(near.len(), "amine")));
                if best.as_ref().is_none_or(|b| k < *b) {
                    best = Some(k);
                }
            }
            return Ok(best.map(|b| (rank::AMINE - 1, b.1)));
        }
        let &[n] = &near[..] else { return Ok(None) };
        // ほかのアミンやケイ素の鎖があるときは、母体を比べる普通の道に任せる
        let other = (0..m.atoms.len()).any(|a| a != n && m.el(a) == "N" && amine(a));
        // 窒素に上位の元素も付いていれば、そちらを母体にする (`N-(dimethylboranyl)silanamine`)
        let lower = m.adj[n].iter().any(|x| ROOTS[..level].iter().any(|r| r.0 == m.el(x.0)));
        if !amine(n) || other || lower || m.in_ring(c) || m.atoms[c].q != 0 || m.atoms[c].rs.is_some() || m.adj[c].iter().any(|x| x.1 != 1 || !(x.0 == n || m.is_c(x.0) || m.halide(x.0).is_some())) {
            return Ok(None);
        }
        let v = self.tagged(&[(c, n, At::Loc(Loc::num(1))), (n, c, At::Tag("N".into()))])?;
        Ok(Some((rank::AMINE - 1, format!("{}{}amine", Prefixes::new(v).text(false), &root[..root.len() - 1]))))
    }

    /// OH の一部を N・S・ハロゲンに替えたホウ素の酸とエステル (P-68.1.4.1): `B,N-dimethylboronamidic acid`,
    /// `dimethylborinothioic acid`, `ethylboronochloridic acid`, `S-ethyl O-methyl hydrogen borothioate`。
    fn boron_acid(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        if self.opt.full || m.adj[c].len() + usize::from(m.atoms[c].h) != 3 || m.atoms[c].iso.is_some() || m.atoms[c].rs.is_some() || m.adj[c].iter().any(|x| x.1 != 1) {
            return Ok(None);
        }
        let root = |o: usize, r: usize| m.is_c_or_link(r) && !m.is_acyl_c(r) || m.el(r) == "Si" && m.others(r, o).iter().all(|x| m.is_c(x.0));
        let (mut rs, mut acid, mut thio, mut hal, mut ns, mut l) = (vec![], 0, 0, vec![], vec![], vec![]);
        for &(b, _) in &m.adj[c] {
            match self.arm(c, b) {
                Arm::Oh => acid += 1,
                Arm::Sh => (acid, thio) = (acid + 1, thio + 1),
                Arm::Or(o, r) if root(o, r) => rs.push((o, r, "O")),
                Arm::Sr(o, r) if root(o, r) => (_, thio) = (rs.push((o, r, "S")), thio + 1),
                Arm::N(n) if m.adj[n].iter().all(|x| x.1 == 1) && m.atoms[n].iso.is_none() => ns.push(n),
                Arm::Hal(_) => hal.push(match m.el(b) {
                    "F" => "fluorid",
                    "Cl" => "chlorid",
                    "Br" => "bromid",
                    "I" => "iodid",
                    _ => return Ok(None),
                }),
                Arm::Other(b) if m.is_c_or_link(b) => l.push((At::None, self.sub(b, c, 1, None)?)),
                _ => return Ok(None),
            }
        }
        let ox = rs.len() + acid;
        // 置き換えは 1 種類 (とチオ) まで
        if ox == 0 || ns.len() + hal.len() + thio == 0 || ns.len() > 1 || !ns.is_empty() && !hal.is_empty() || hal.len() == 2 && hal[0] != hal[1] {
            return Ok(None);
        }
        let (stem, k) = match ox + ns.len() + hal.len() {
            1 => ("borin", rank::BORINIC),
            2 => ("boron", rank::BORONIC),
            _ => ("bor", rank::BORIC),
        };
        if let &[n] = &ns[..] {
            l.iter_mut().for_each(|x| x.0 = At::Tag("B".into()));
            l.extend(self.tagged(&[(n, c, At::Tag("N".into()))])?);
        }
        let mut word = format!("{}{stem}", Prefixes::new(l).text(false));
        match hal[..] {
            [] => word.push_str(if ns.is_empty() { "" } else { "amid" }),
            [x] => word.push_str(&format!("o{x}")),
            [x, ..] => word.push_str(&format!("odi{x}")),
        }
        if thio > 0 {
            word.push_str(&format!("o{}thio", if thio > 1 { di(thio) } else { String::new() }));
        }
        if rs.is_empty() {
            return Ok(Some((rank::ACID + k, format!("{word}ic acid"))));
        }
        if thio == 0 || thio == ox {
            rs.iter_mut().for_each(|x| x.2 = "");
        }
        Ok(Some((if acid > 0 { rank::ACID } else { rank::ESTER } + k, format!("{} {word}ate", self.words(&rs, acid)?))))
    }

    fn boronic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let y: Vec<usize> = m.adj[c].iter().map(|x| x.0).collect();
        if y.len() + usize::from(m.atoms[c].h) != 3 || self.opt.full && y.len() != 3 || m.adj[c].iter().any(|x| x.1 != 1) {
            return Ok(None);
        }
        let (mut oh, mut om, mut r) = (0, 0, vec![]);
        let mut rs = vec![];
        for &b in &y {
            match self.arm(c, b) {
                Arm::Or(o, r) if !self.opt.full && (m.is_c_or_link(r) && !m.is_acyl_c(r) || m.el(r) == "Si" && m.others(r, o).iter().all(|x| m.is_c(x.0))) => rs.push((o, r, "")),
                Arm::Oh => oh += 1,
                Arm::Om if !self.opt.full => om += 1,
                Arm::Other(b) if m.is_c_or_link(b) => r.push(b),
                // `methyl(methylamino)borinic acid`, `chloro(ethyl)borinic acid`
                Arm::N(_) | Arm::Hal(_) if !self.opt.full => r.push(b),
                _ => return Ok(None),
            }
        }
        // `dimethyl phenylboronate`, `phenyl dimethylborinate`, `sodium diphenylborinate` (P-68.1.4.1)
        let n = rs.len() + oh + om;
        if (!rs.is_empty() || om > 0 && n == 1) && m.atoms[c].iso.is_none() && matches!(n, 1 | 2) && r.iter().all(|&b| m.is_c_or_link(b)) {
            let l = r.iter().map(|&b| Ok((At::None, self.sub(b, c, 1, None)?))).collect::<R<Vec<_>>>()?;
            let (k, ate) = if n == 2 { (rank::BORONIC, "boronate") } else { (rank::BORINIC, "borinate") };
            let kind = if om > 0 { rank::ANION_ACID } else if oh > 0 { rank::ACID } else { rank::ESTER };
            let w = if rs.is_empty() { String::new() } else { format!("{} ", self.words(&rs, oh)?) };
            return Ok(Some((kind + k, format!("{w}{}{ate}", Prefixes::new(l).text(false)))));
        }
        // `diphenylborinic acid`
        if !self.opt.full && (oh, om) == (1, 0) && r.len() + usize::from(m.atoms[c].h) == 2 {
            let l = r.iter().map(|&b| Ok((At::None, self.sub(b, c, 1, None)?))).collect::<R<Vec<_>>>()?;
            return Ok(Some((rank::ACID + rank::BORINIC, format!("{}borinic acid", Prefixes::new(l).text(false)))));
        }
        if oh + om != 2 || r.len() != 1 {
            return Ok(None);
        }
        if om > 0 {
            let h = if oh > 0 { "hydrogen " } else { "" };
            return Ok(Some((rank::ANION_ACID + rank::BORONIC, format!("{h}{}boronate", self.sub(r[0], c, 1, None)?.enc()))));
        }
        Ok(Some((rank::ACID + rank::BORONIC, format!("{}boronic acid", self.sub(r[0], c, 1, None)?.enc()))))
    }

    /// 番号 1, 2 の窒素の同位体 (`(1-15N)hydrazine`)。
    pub fn numbered(&self, n: [usize; 2]) -> String {
        let i = n.map(|a| self.m.atoms[a].iso);
        match i {
            [None, None] => String::new(),
            [Some(x), None] => format!("(1-{x}N)"),
            [None, Some(x)] => format!("(2-{x}N)"),
            [Some(x), Some(y)] if x == y => format!("(1,2-{x}N2)"),
            [Some(x), Some(y)] => format!("(1-{x}N,2-{y}N)"),
        }
    }

    /// ヒドラジン・ジアゼン・ヒドロキシルアミンの母体。
    /// `3,3-dimethyl-1-phenyltriaz-1-ene`: N1=N2-N3 の N1, N2, N3。
    pub(crate) fn triazene(&self, n: usize) -> Option<[usize; 3]> {
        let m = self.m;
        let ok = |a: usize| m.plain_n(a) && m.atoms[a].iso.is_none();
        let &[(a, x), (b, y)] = &m.adj[n][..] else { return None };
        let (a, b) = match (x, y) {
            (2, 1) => (a, b),
            (1, 2) => (b, a),
            _ => return None,
        };
        let end = |e: usize| ok(e) && m.others(e, n).iter().all(|x| x.1 == 1 && m.el(x.0) != "N");
        (!self.opt.full && ok(n) && end(a) && end(b)).then_some([a, n, b])
    }

    /// 3 つ以上の窒素の鎖: `1,1,4,4-tetramethyltetraaz-2-ene`, `1-methyltriazane` (P-68.3.1.4.1)。
    fn polyazane(&self, n: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let ok = |a: usize| m.plain_n(a) && !m.in_ring(a) && m.atoms[a].iso.is_none();
        if self.opt.full || !ok(n) {
            return Ok(None);
        }
        let mut set = vec![n];
        let mut i = 0;
        while i < set.len() {
            let near: Vec<usize> = m.adj[set[i]].iter().map(|x| x.0).filter(|b| ok(*b) && !set.contains(b)).collect();
            set.extend(near);
            i += 1;
        }
        if set.len() < 3 || set.len() > 12 || set.iter().any(|&a| a < n) {
            return Ok(None);
        }
        Ok(self.azane_chain(&set, None, &[])?.map(|c| (rank::NITROGEN + 1 - c.len as u32, format!("{}{}{}", c.st, Prefixes::new(c.v).text(false), c.root))))
    }

    /// `r` から続く窒素の鎖の原子。`from` の側へは行かず、ほかの酸の窒素は置換基 (`benzamido`) に残す。
    pub(crate) fn azane_atoms(&self, r: usize, from: usize) -> Vec<usize> {
        let m = self.m;
        let ok = |a: usize| m.plain_n(a) && m.atoms[a].iso.is_none();
        let mut set = Vec::new();
        if self.opt.full || !ok(r) {
            return set;
        }
        set.push(r);
        let mut i = 0;
        while i < set.len() {
            let near: Vec<usize> = m.adj[set[i]].iter().map(|x| x.0).filter(|&b| b != from && ok(b) && !set.contains(&b) && m.adj[b].iter().all(|x| !m.is_acyl_c(x.0) && matches!(m.el(x.0), "C" | "N" | "\u{1}"))).collect();
            set.extend(near);
            i += 1;
        }
        set
    }

    /// `set` の中のいちばん長い窒素の鎖の名前 (P-68.3.1.4.1)。`out`: 結合点か接尾語の付く窒素とその先の原子。`extra`: 接尾語の側の置換基。
    pub(crate) fn azane_chain(&self, set: &[usize], out: Option<(usize, usize)>, extra: &[(At, Sub)]) -> R<Option<Azane>> {
        let m = self.m;
        // 両端から: どちらの向きの番号も試す
        let mut paths: Vec<Vec<usize>> = set.iter().map(|&a| vec![a]).collect();
        let through = |p: &Vec<usize>| out.is_none_or(|o| p.contains(&o.0));
        let mut long: Vec<Vec<usize>> = Vec::new();
        while !paths.is_empty() {
            if paths.iter().any(through) {
                long = paths.iter().filter(|p| through(p)).cloned().collect();
            }
            paths = paths.iter().flat_map(|p| m.adj[p[p.len() - 1]].iter().map(|x| x.0).filter(|b| set.contains(b) && !p.contains(b)).map(|b| [&p[..], &[b]].concat()).collect::<Vec<_>>()).collect();
        }
        let len = long.first().map_or(0, Vec::len);
        let Some(stem) = ["tri", "tetra", "penta", "hexa"].get(len.wrapping_sub(3)) else { return Ok(None) };
        let mut best = None;
        for p in long {
            let at = out.and_then(|o| p.iter().position(|&a| a == o.0)).map_or(0, |i| i + 1);
            let double: Vec<usize> = (1..len).filter(|&i| m.adj[p[i - 1]].iter().any(|x| x.0 == p[i] && x.1 == 2)).collect();
            let mut v = extra.to_vec();
            for (i, &a) in p.iter().enumerate() {
                for &(x, o) in m.adj[a].iter().filter(|x| !p.contains(&x.0) && Some((a, x.0)) != out) {
                    let z = if o == 2 { m.ez.get(&key(a, x)).copied() } else { None };
                    v.push((At::Loc(Loc::num(i + 1)), self.sub(x, a, o, z)?));
                }
            }
            let st: Vec<String> = double.iter().filter_map(|&i| m.ez.get(&key(p[i - 1], p[i])).map(|z| format!("{i}{z}"))).collect();
            let st = if st.is_empty() { String::new() } else { format!("({})-", st.join(",")) };
            let loc = double.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
            let root = match double.len() {
                0 => format!("{stem}azane"),
                1 => format!("{stem}az-{loc}-ene"),
                k => format!("{stem}aza-{loc}-{}ene", if k == 2 { "di" } else { "tri" }),
            };
            let n = v.len();
            let q = Prefixes::new(v.clone());
            let k = (std::cmp::Reverse(double.len()), at, double, std::cmp::Reverse(n), q.low(), q.text(false));
            if best.as_ref().is_none_or(|b: &(_, Azane)| k < b.0) {
                best = Some((k, Azane { len, at, st, v, root }));
            }
        }
        Ok(best.map(|b| b.1))
    }

    /// `triazane-1-carboxylic acid`, `triazane-1-carboxamide`, `ethyl triaz-1-ene-1-carboxylate` (P-58.3.2)。
    fn azane_carbonic(&self, c: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let Some(k) = m.acyl(c) else { return Ok(None) };
        let x = m.el(k.x);
        if k.y.len() != 2 || !k.z.is_empty() || !matches!(x, "O" | "S" | "N") || m.atoms[c].iso.is_some() || m.atoms[k.x].iso.is_some() || x != "N" && m.adj[k.x].len() != 1 {
            return Ok(None);
        }
        let sets: Vec<(usize, usize, Vec<usize>)> = [(k.y[0], k.y[1]), (k.y[1], k.y[0])].into_iter().map(|(n, o)| (n, o, self.azane_atoms(n, c))).filter(|s| s.2.len() > 2).collect();
        let [(n, o, set)] = &sets[..] else { return Ok(None) };
        if m.atoms[*o].iso.is_some() {
            return Ok(None);
        }
        let tag = |t: &str| At::Tag(t.into());
        let mut l = Vec::new();
        let (r, w, t) = match (x, self.arm(c, *o)) {
            ("O", Arm::Or(o, r)) => (rank::ESTER + 4, format!("{} ", self.words(&[(o, r, "")], 0)?), "carboxylate"),
            ("O", Arm::Oh) => (rank::ACID + 6, String::new(), "carboxylic acid"),
            (_, Arm::N(p)) => {
                l.push((p, c, tag("N")));
                if x == "N" {
                    if !m.plain_n(k.x) || m.hydrazine_partner(k.x).is_some() || m.ez.contains_key(&key(c, k.x)) {
                        return Ok(None);
                    }
                    l.push((k.x, c, tag("N'")));
                }
                (rank::AMIDE + 4, String::new(), match x { "O" => "carboxamide", "S" => "carbothioamide", _ => "carboximidamide" })
            }
            (_, Arm::Hyd(p, q)) if x != "N" => {
                l.extend([(p, c, tag("N")), (q, p, tag("N'"))]);
                (rank::HYDRAZIDE + 5, String::new(), if x == "O" { "carbohydrazide" } else { "carbothiohydrazide" })
            }
            _ => return Ok(None),
        };
        let extra = self.tagged(&l)?;
        Ok(self.azane_chain(set, Some((*n, c)), &extra)?.map(|a| (r, format!("{w}{}{}{}-{}-{t}", a.st, Prefixes::new(a.v).text(false), a.root, a.at))))
    }

    /// N1=N2-C3=N4-N5 (P-68.3.1.3.5)。`c`: C3。
    pub(crate) fn formazan_atoms(&self, c: usize) -> Option<[usize; 5]> {
        let m = self.m;
        let ok = |a: usize| m.plain_n(a) && !m.in_ring(a) && m.atoms[a].iso.is_none();
        let to = |a: usize, k: u8, not: usize| m.adj[a].iter().find(|x| x.1 == k && x.0 != not && ok(x.0)).map(|x| x.0);
        if self.opt.full || !m.is_c(c) || m.in_ring(c) || m.atoms[c].q != 0 || m.atoms[c].iso.is_some() {
            return None;
        }
        let (d, b) = (to(c, 2, c)?, m.adj[c].iter().find(|x| x.1 == 1 && ok(x.0) && to(x.0, 2, c).is_some())?.0);
        let p = [to(b, 2, c)?, b, c, d, to(d, 1, c)?];
        // 両端に窒素が続けば長い窒素の鎖
        let open = |a: usize, b: usize| m.others(a, b).iter().all(|x| x.1 == 1 && (m.el(x.0) != "N" || m.in_ring(x.0)));
        (open(p[0], p[1]) && open(p[4], p[3])).then_some(p)
    }

    /// `1,3,5-triphenylformazan`。`skip`: 接尾語か結合点の側の原子。
    pub(crate) fn formazan(&self, c: usize, skip: Option<usize>) -> R<Option<String>> {
        let m = self.m;
        let Some(p) = self.formazan_atoms(c) else { return Ok(None) };
        let mut v = Vec::new();
        for (i, k) in [(0, 1), (2, 3), (4, 5)] {
            for &(x, o) in m.adj[p[i]].iter().filter(|x| !p.contains(&x.0) && Some(x.0) != skip) {
                v.push((At::Loc(Loc::num(k)), self.sub(x, p[i], o, None)?));
            }
        }
        let st: Vec<String> = [(0, 1, 1), (2, 3, 3)].iter().filter_map(|&(a, b, k)| m.ez.get(&key(p[a], p[b])).map(|z| format!("{k}{z}"))).collect();
        let st = if st.is_empty() { String::new() } else { format!("({})-", st.join(",")) };
        Ok(Some(format!("{st}{}formazan", Prefixes::new(v).text(false))))
    }

    /// `diphenyldiazene oxide`, `1-(4-chlorophenyl)-2-phenyldiazene 1-oxide` (P-68.3.1.3.3)。`n`: N+。
    fn azoxy(&self, n: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        let oxide = |x: &(usize, u8)| x.1 == 1 && m.el(x.0) == "O" && m.atoms[x.0].q == -1;
        let (Some(o), Some(d)) = (m.adj[n].iter().find(|x| oxide(x)), m.adj[n].iter().find(|x| x.1 == 2 && m.el(x.0) == "N" && m.atoms[x.0].q == 0 && !m.in_ring(x.0))) else { return Ok(None) };
        let (o, d) = (o.0, d.0);
        let side = |a: usize, not: [usize; 2]| m.adj[a].iter().filter(|x| !not.contains(&x.0)).copied().collect::<Vec<_>>();
        let (&[(r, 1)], &[(s, 1)]) = (&side(n, [o, d])[..], &side(d, [n, n])[..]) else { return Ok(None) };
        let others = (0..m.atoms.len()).any(|a| a != n && m.el(a) == "N" && m.atoms[a].q == 1 && m.adj[a].iter().any(oxide) && !m.adj[a].iter().any(|x| x.1 == 2 && m.el(x.0) == "O"));
        if others || !m.is_c(r) || !m.is_c(s) || [n, o, d].iter().any(|&a| m.atoms[a].iso.is_some()) {
            return Ok(None);
        }
        let st = m.ez.get(&key(n, d)).map(|z| format!("({z})-")).unwrap_or_default();
        let (a, b) = (self.sub(r, n, 1, None)?, self.sub(s, d, 1, None)?);
        let same = a.text == b.text;
        // 番号は先に引用する基から: `1-(2-chlorophenyl)-2-phenyldiazene 2-oxide`
        let turn = !self.opt.full && (alpha_key(&b.text), &b.text) < (alpha_key(&a.text), &a.text);
        let (i, k) = if turn { (2, 1) } else { (1, 2) };
        let at = |n: usize| if same { At::None } else { At::Loc(Loc::num(n)) };
        let v = vec![(at(i), a), (at(k), b)];
        Ok(Some((rank::CATION - 1, format!("{st}{}diazene {}oxide", Prefixes::new(v).text(false), if same { String::new() } else { format!("{i}-") }))))
    }

    /// 電荷のあるヒドラジン N1(`a`)-N2(`b`) の (接頭語, 母体): `2,2,2-trimethyl`, `hydrazin-2-ium` (P-73.1.1, P-74.1.1)。
    /// `from`: 付け根の外の原子 (置換基として書かない)。
    pub(crate) fn hydrazinium(&self, a: usize, b: usize, from: Option<usize>) -> Option<(String, String)> {
        let m = self.m;
        let q = [a, b].map(|x| m.atoms[x].q);
        let plain = |x: usize, y: usize| {
            let t = &m.atoms[x];
            m.el(x) == "N" && !m.in_ring(x) && t.iso.is_none() && t.rs.is_none() && m.others(x, y).iter().all(|z| m.el(z.0) != "N" && m.atoms[z.0].q >= 0 && (z.1 == 1 || z.1 == 2 && m.is_c(z.0)))
        };
        if m.order(a, b) != 1 || !matches!(q, [-1 | 0, 1] | [1, 0] | [1, 1]) || !plain(a, b) || !plain(b, a) || m.others(a, b).iter().any(|z| z.1 != 1) {
            return None;
        }
        let mut v = Vec::new();
        for (x, y, k) in [(a, b, 1), (b, a, 2)] {
            for (z, o) in m.others(x, y).into_iter().filter(|z| Some(z.0) != from) {
                let ez = if o == 2 { m.ez.get(&key(x, z)).copied() } else { None };
                v.push((At::Loc(Loc::num(k)), self.sub(z, x, o, ez).ok()?));
            }
        }
        Some((Prefixes::new(v).text(false), match q { [1, 1] => "hydrazine-1,2-diium", [1, _] => "hydrazin-1-ium", _ => "hydrazin-2-ium" }.into()))
    }

    fn hydrazine(&self, n: usize) -> R<Option<(u32, String)>> {
        let m = self.m;
        // `1,2,2-trimethylhydrazin-2-ium-1-ide` (P-74.2.1.3)
        if !self.opt.full && m.el(n) == "N" && m.atoms[n].q == -1 {
            if let Some((x, y)) = m.adj[n].iter().find_map(|x| self.hydrazinium(n, x.0, None)) {
                if let Some(r) = self.hetero_rank(n) {
                    return Ok(Some((r - 1, format!("{x}{y}-1-ide"))));
                }
            }
        }
        // `1,1,1-trimethylhydrazin-1-ium` (P-73.1.2)
        if !self.opt.full && m.el(n) == "N" && m.atoms[n].q == 1 && !m.in_ring(n) && m.adj[n].iter().all(|x| x.1 == 1 || x.1 == 2 && m.is_c(x.0)) {
            // (`1-benzylidene-2-phenylhydrazin-1-ium` も)
            let near: Vec<usize> = m.adj[n].iter().map(|x| x.0).filter(|&b| m.plain_n(b)).collect();
            if let ([b], false) = (&near[..], m.ylide_pair(n)) {
                if self.numbered([n, *b]).is_empty() && !m.adj[*b].iter().any(|x| m.el(x.0) == "N" && x.0 != n) {
                    let v = self.tagged(&[(n, *b, At::Loc(Loc::num(1))), (*b, n, At::Loc(Loc::num(2)))])?;
                    // `pentamethylhydrazinium`
                    let w = self.drop_same(v.clone(), 5);
                    if w.len() == 5 && w.iter().all(|x| matches!(x.0, At::None)) {
                        return Ok(Some((rank::CATION - 1, format!("{}hydrazinium", Prefixes::new(w).text(false)))));
                    }
                    return Ok(Some((rank::CATION - 1, format!("{}{}hydrazin-1-ium", m.atoms[n].rs.map(|c| format!("(1{c})-")).unwrap_or_default(), Prefixes::new(v).text(false)))));
                }
            }
        }
        if let (false, Some(x)) = (self.opt.full, self.nitric(n)?) {
            return Ok(Some(x));
        }
        if let (false, Some(x)) = (self.opt.full, self.nitric_amide(n)?) {
            return Ok(Some(x));
        }
        if !self.opt.full && m.el(n) == "N" && m.atoms[n].q == 1 {
            return self.azoxy(n);
        }
        if let Some([a, _, b]) = self.triazene(n) {
            let v = self.tagged(&[(a, n, At::Loc(Loc::num(1))), (b, n, At::Loc(Loc::num(3)))])?;
            let st = m.ez.get(&key(n, a)).map(|z| format!("(1{z})-")).unwrap_or_default();
            return Ok(Some((rank::NITROGEN - 1, format!("{st}{}triaz-1-ene", Prefixes::new(v).text(false)))));
        }
        if !m.plain_n(n) {
            return Ok(None);
        }
        if let Some(x) = self.polyazane(n)? {
            return Ok(Some(x));
        }
        // C3 の原子は C=N の側から
        if let Some(c) = m.adj[n].iter().map(|x| x.0).find(|&c| self.formazan_atoms(c).is_some_and(|p| p[1] == n || p[3] == n)).or_else(|| (0..m.atoms.len()).find(|&c| m.is_c(c) && self.formazan_atoms(c).is_some_and(|p| p.contains(&n)))) {
            return Ok(self.formazan(c, None)?.map(|t| (rank::NITROGEN - 1, t)));
        }
        for &(b, o) in &m.adj[n] {
            if b < n || !m.plain_n(b) || m.in_ring(b) {
                continue;
            }
            let num = |k: usize| At::Loc(Loc::num(k));
            if o == 2 {
                let mut v = self.tagged(&[(n, b, num(1)), (b, n, num(2))])?;
                let w = self.tagged(&[(b, n, num(1)), (n, b, num(2))])?;
                let flip = Prefixes::new(w.clone()).low() < Prefixes::new(v.clone()).low();
                if flip {
                    v = w;
                }
                let st = m.ez.get(&key(n, b)).map(|z| format!("({z})-")).unwrap_or_default();
                // 窒素の水素は 1 つずつ: 入れ替えても同じ (`ethenyl(methyl)diazene`)
                let one = v.len() == 1;
                let v = if self.opt.full { v } else { v.into_iter().map(|x| (At::None, x.1)).collect() };
                return Ok(Some((rank::NITROGEN + 1, format!("{st}{}{}diazene", Prefixes::new(v).text(one), self.numbered(if flip { [b, n] } else { [n, b] })))));
            }
            // 番号は両方向を試して短いほう
            let mut best = None;
            for (x, y) in [(n, b), (b, n)] {
                let v = self.tagged(&[(x, y, num(1)), (y, x, num(2))])?;
                let p = Prefixes::new(v.clone());
                let l = p.low();
                let one = l.0.len() == 1;
                let two = |k: usize| m.others(k, if k == x { y } else { x }).iter().any(|z| z.1 == 2);
                let p = if !self.opt.full && two(x) && two(y) { Prefixes::new(v.into_iter().map(|x| (At::None, x.1)).collect()) } else { Prefixes::new(self.drop_locants(v, 4)) };
                let t = format!("{}{}hydrazine", p.text(one), self.numbered([x, y]));
                let k = (l, t);
                if best.as_ref().is_none_or(|b| k < *b) {
                    best = Some(k);
                }
            }
            return Ok(best.map(|b| (rank::NITROGEN, b.1)));
        }
        // N-O: ヒドロキシルアミン (炭素の付かない N だけ。N-炭素があればアミン)
        if m.adj[n].iter().all(|x| x.1 == 1 && !m.is_c(x.0) && !m.in_ring(x.0)) {
            if let Some(&(o, _)) = m.adj[n].iter().find(|x| m.el(x.0) == "O" && m.atoms[x.0].q == 0) {
                // `O,O'-(ethane-1,2-diyl)bis(hydroxylamine)` (P-68.3.1.1.1.4)
                let free = |n: usize| -> Option<(usize, usize, usize)> {
                    let &[(o, 1)] = &m.adj[n][..] else { return None };
                    let r = m.others(o, n).first()?.0;
                    (m.el(n) == "N" && m.atoms[n].h == 2 && m.atoms[n].q == 0 && m.el(o) == "O" && m.is_c(r) && [n, o].iter().all(|&x| m.atoms[x].iso.is_none())).then_some((n, o, r))
                };
                let all: Vec<(usize, usize, usize)> = (0..m.atoms.len()).filter_map(free).collect();
                if let (2.., false, false, Some(k)) = (all.len(), self.opt.single, self.opt.full, ["bis", "tris", "tetrakis"].get(all.len().wrapping_sub(2))) {
                    let own = all.iter().flat_map(|e| [e.0, e.1]).collect();
                    if let Ok(l) = self.linker(&own, all.iter().map(|e| (e.2, e.1)).collect()) {
                        let tags: Vec<String> = (0..all.len()).map(|i| format!("O{}", "'".repeat(i))).collect();
                        return Ok(Some((rank::NITROGEN + 2, format!("{}-{}{k}(hydroxylamine)", tags.join(","), wrap(&l.text)))));
                    }
                }
                let v = self.tagged(&[(n, o, At::Tag("N".into())), (o, n, At::Tag("O".into()))])?;
                return Ok(Some((rank::NITROGEN + 2, format!("{}hydroxylamine", Prefixes::new(v).text(false)))));
            }
        }
        // C=N-O-R (アルドキシム型で母体がほかにない): `N-hydroxy…imine` で書けるのでここでは扱わない
        Ok(None)
    }
}



/// ハロゲン・擬ハロゲンの挿入語を付ける: `phosphorochlorid|ate`, `phosphorazid|ate`,
/// `carbon(isothiocyanatid|ate)`, `phosphor(isothiocyanatido)thioate` (P-65.2.1.4, P-67.1.2.3)。
fn infix(stem: &str, word: &str, n: usize, end: &str) -> Option<String> {
    let id = match word {
        "isocyanate" => "isocyanatid",
        "isothiocyanate" => "isothiocyanatid",
        w => w.strip_suffix('e')?,
    };
    if n > 1 {
        return (!id.contains("thio")).then(|| format!("{stem}o{}{id}{end}", di(n)));
    }
    if id.contains("thio") {
        return Some(match end.strip_prefix('o') {
            Some(e) => format!("{stem}({id}o){e}"),
            None => format!("{stem}({id}{end})"),
        });
    }
    Some(format!("{stem}{}{id}{end}", if id.starts_with('a') || id.starts_with("iso") { "" } else { "o" }))
}
