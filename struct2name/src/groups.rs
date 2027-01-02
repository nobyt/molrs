//! 特性基の検出。主特性基になりうる基を、優先順位と接尾語の形つきで列挙する。

use crate::mol::Mol;

/// 接尾語の綴り。
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Suffix {
    /// 小さいほど上位。
    pub rank: u32,
    /// 鎖の末端の炭素として使う形 (`oic acid`)。
    pub term: &'static str,
    /// 母体に炭素などを足す形 (`carboxylic acid`)。
    pub add: &'static str,
    /// 母体の原子に付ける形 (`ol`)。
    pub on: &'static str,
    /// 後に続く語 (`chloride`)。
    pub tail: &'static str,
    /// 接尾語に含まれる原子の同位体: 炭素が鎖の一部のとき (`term`) と、そうでないとき
    pub iso: [Vec<(String, u16)>; 2],
}

#[derive(Debug, Clone)]
pub struct Group {
    pub suf: Suffix,
    /// 末端の炭素になる原子 (acid の C)。
    pub c: Option<usize>,
    /// 母体の側の原子 (この基が付く骨格原子)。
    pub anchors: Vec<usize>,
    /// 基に含まれる原子 (母体の置換基としては数えない)。
    pub core: Vec<usize>,
    /// 置換基をもてる基の原子とロカントの記号。
    pub tags: Vec<(usize, &'static str)>,
    /// エステルの OR 側: (O/S, R の根, 記号)
    pub esters: Vec<(usize, usize, &'static str)>,
    /// 立体をもつ C=N など
    pub ez: Option<char>,
}

/// 主特性基の順位 (小さいほど上位)。クラスの間は [`beyond_suffixes`] でずらす分も含めて空けてある。
pub mod rank {
    pub const ANION_ACID: u32 = 10;
    pub const ANION_OTHER: u32 = 60;
    /// 骨格の原子の陰イオン (P-72.7): 中心の多い母体、`uide`、元素の順 ([`anion`])
    pub const ANION_HYDRIDE: u32 = 65;
    pub const CATION: u32 = 130;
    pub const ACID: u32 = 140;
    pub const ANHYDRIDE: u32 = 190;
    pub const PEROXYANHYDRIDE: u32 = ANHYDRIDE + 2;
    pub const ESTER: u32 = 200;
    pub const HALIDE: u32 = 250;
    pub const AMIDE: u32 = 280;
    pub const HYDRAZIDE: u32 = 310;
    pub const NITRILE: u32 = 330;
    pub const ALDEHYDE: u32 = 340;
    pub const KETONE: u32 = 350;
    pub const OL: u32 = 360;
    pub const THIOL: u32 = 370;
    pub const AMINE: u32 = 380;
    pub const IMINE: u32 = 390;
    pub const NITROGEN: u32 = 400;
    pub const HETERO: u32 = 410;
    pub const NONE: u32 = 420;

    /// 炭素以外の酸の順 (P-42.3 〜 P-42.5): 中心原子に水素をもてる酸 (N > P > As > Sb > B)、もてない酸
    /// (P > As > Sb > Si > B > S > Se > Te、中心の多い順)、硝酸類。3 価の酸は 5 価の酸の 2 つ後、間は官能基代置の誘導体。
    pub const PHOSPHONIC: u32 = 8;
    pub const PHOSPHINIC: u32 = 12;
    pub const ARSONIC: u32 = 14;
    pub const ARSINIC: u32 = 16;
    pub const BORONIC: u32 = 18;
    pub const BORINIC: u32 = 19;
    pub const TRIPHOSPHORIC: u32 = 20;
    pub const DIPHOSPHORIC: u32 = 21;
    pub const PHOSPHORIC: u32 = 22;
    pub const ARSORIC: u32 = 26;
    pub const STIBORIC: u32 = 28;
    pub const SILICIC: u32 = 30;
    pub const BORIC: u32 = 31;
    pub const DISULFURIC: u32 = 32;
    pub const SULFURIC: u32 = 33;
    pub const SULFAMIC: u32 = 34;
    pub const SULFUROUS: u32 = 35;
    pub const SELENIC: u32 = 36;
    pub const TELLURIC: u32 = 38;
    pub const NITRIC: u32 = 40;

    /// 炭酸類やリン・硫黄の酸の誘導体は、同じクラスの接尾語 (スルホン酸まで) より下位 (P-42):
    /// `N-carbamoylbenzenesulfonamide`。
    pub fn beyond_suffixes(k: u32) -> u32 {
        match k {
            ANION_ACID..ANION_OTHER => k + 8,
            ACID..ANHYDRIDE => k + 8,
            ESTER..HALIDE => k + 8,
            HALIDE..AMIDE => k + 6,
            AMIDE..HYDRAZIDE => k + 4,
            _ => k,
        }
    }
}
use rank::*;

/// 炭素 `c` に付いたヘテロ原子の整理。
pub struct Acyl {
    /// 二重結合のヘテロ原子
    pub x: usize,
    /// 単結合の (環でない) ヘテロ原子
    pub y: Vec<usize>,
    /// 骨格の側の隣 (炭素、環の窒素、その他)
    pub z: Vec<usize>,
}

impl Mol {
    /// 非環式の炭素で、ヘテロ原子への二重結合をちょうど 1 本もつもの。
    pub fn acyl(&self, c: usize) -> Option<Acyl> {
        if !self.is_c(c) || self.in_ring(c) || self.atoms[c].q != 0 {
            return None;
        }
        let mut x = None;
        let (mut y, mut z) = (vec![], vec![]);
        for &(b, o) in &self.adj[c] {
            match (o, self.el(b)) {
                (2, "O" | "S" | "Se" | "Te" | "N") if x.is_none() => x = Some(b),
                (1, "C") => z.push(b),
                (1, "N") if self.in_ring(b) => z.push(b),
                (1, "O" | "S" | "Se" | "Te" | "N" | "F" | "Cl" | "Br" | "I") => y.push(b),
                (1, _) => z.push(b),
                _ => return None,
            }
        }
        let x = x?;
        if self.atoms[x].q != 0 && self.el(x) != "N" {
            return None;
        }
        // `phenyl(phenyldiazenyl)methanone`: アゾ基の付いた C=O は擬ケトン (P-68.3.1.3.6)
        let azo = |b: usize| self.el(b) == "N" && self.atoms[b].q == 0 && self.adj[b].iter().any(|n| n.1 == 2 && self.el(n.0) == "N" && self.atoms[n.0].q == 0);
        if self.el(x) != "N" && !y.is_empty() && y.iter().all(|&b| azo(b)) {
            z.append(&mut y);
        }
        Some(Acyl { x, y, z })
    }

    /// アシル型の炭素 (C=O, C=S, C=N をもち、もう一方に置換するもの) か、シアノ炭素か。
    pub fn is_acyl_c(&self, c: usize) -> bool {
        self.acyl(c).is_some() || self.is_cyano(c)
    }

    pub fn is_cyano(&self, c: usize) -> bool {
        self.is_c(c) && self.adj[c].iter().any(|&(b, o)| o == 3 && self.el(b) == "N" && self.adj[b].len() == 1 && self.atoms[b].q == 0)
    }

    pub fn others(&self, a: usize, from: usize) -> Vec<(usize, u8)> {
        self.adj[a].iter().copied().filter(|x| x.0 != from).collect()
    }

    /// 結合 `from`-`a` の `a` の側の原子 (`a` を除く)。
    pub fn branch(&self, a: usize, from: usize) -> Vec<usize> {
        let mut v = vec![a];
        let mut i = 0;
        while i < v.len() {
            for &(b, _) in &self.adj[v[i]] {
                if !v.contains(&b) && !(v[i] == a && b == from) {
                    v.push(b);
                }
            }
            i += 1;
        }
        v.remove(0);
        v
    }

    /// 置換基をもつ普通の窒素 (ニトロ・アジド・イソシアナートなどでない、電荷なし)。
    pub fn plain_n(&self, n: usize) -> bool {
        self.el(n) == "N"
            && self.atoms[n].q == 0
            && !self.in_ring(n)
            && !self.adj[n].iter().any(|&(b, o)| o == 3 || o == 2 && (!self.is_c_or_link(b) && self.el(b) != "N" || self.is_heterocumulene(b, n) || self.atoms[b].q != 0) || self.el(b) == "N" && o == 1 && self.atoms[b].q != 0 && self.adj[b].iter().any(|y| y.1 == 3))
    }

    /// S(VI) に二重結合で付いた窒素で、置換基が炭素かケイ素か OH だけのもの (`sulfonimidoyl` の N)。
    pub fn imide_n(&self, s: usize, n: usize) -> bool {
        self.el(n) == "N" && self.atoms[n].q == 0 && !self.in_ring(n) && !self.ez.contains_key(&crate::mol::key(s, n)) && self.others(n, s).iter().all(|&(b, o)| o == 1 && (self.is_c(b) || matches!(self.el(b), "O" | "Si")))
    }

    /// S=N-N (`sulfonohydrazonamide`) の先の窒素。
    pub fn hydrazono_n(&self, s: usize, n: usize) -> Option<usize> {
        let ok = |n: usize| self.el(n) == "N" && self.atoms[n].q == 0 && !self.in_ring(n);
        let &[(b, 1)] = &self.others(n, s)[..] else { return None };
        (ok(n) && ok(b) && !self.ez.contains_key(&crate::mol::key(s, n)) && self.others(b, n).iter().all(|x| self.is_c(x.0))).then_some(b)
    }

    /// S, P のイリデンが付いた窒素 (`dimethyl(oxo)-lambda6-sulfanylidene`)。
    pub fn ylidene_n(&self, n: usize) -> bool {
        self.el(n) == "N" && self.atoms[n].q == 0 && !self.in_ring(n) && self.adj[n].len() == 2 && {
            let (d, r): (Vec<(usize, u8)>, Vec<(usize, u8)>) = self.adj[n].iter().copied().partition(|x| x.1 == 2);
            matches!((&d[..], &r[..]), (&[(e, _)], &[(_, 1)]) if matches!(self.el(e), "S" | "P")
                && self.atoms[e].q == 0
                && self.bond_sum(e) >= 4
                && !self.others(e, n).iter().any(|x| x.1 == 2 && !(self.el(x.0) == "O" && self.adj[x.0].len() == 1))
                && !self.ez.contains_key(&crate::mol::key(n, e)))
        }
    }

    /// `b` が N=C=O / N=C=S の C
    fn is_heterocumulene(&self, b: usize, from: usize) -> bool {
        self.is_c(b) && self.others(b, from).iter().any(|x| x.1 == 2 && self.el(x.0) != "C")
    }

    /// ヒドラジンの相手: 非環式の普通の N どうしの単結合。
    pub fn hydrazine_partner(&self, n: usize) -> Option<usize> {
        self.adj[n].iter().find(|&&(b, o)| o == 1 && self.plain_n(b)).map(|x| x.0)
    }

    /// ヒドラジドの N' になる窒素: その先にも窒素が続けばアミド (`N-(triazan-1-yl)benzamide`, P-58.3.2)。
    pub fn hydrazide_n(&self, n: usize) -> Option<usize> {
        self.hydrazine_partner(n).filter(|&b| !self.ylium || self.others(b, n).iter().all(|x| !self.plain_n(x.0)))
    }

    /// N-オキシドの O-, ニトロの O- など、隣の陽イオンと打ち消す電荷。
    pub fn ylide_pair(&self, a: usize) -> bool {
        let q = self.atoms[a].q;
        q != 0 && self.adj[a].iter().any(|x| self.atoms[x.0].q as i32 * (q as i32) < 0)
    }

    pub fn halide(&self, a: usize) -> Option<&'static str> {
        if self.adj[a].len() > 1 {
            return None;
        }
        Some(match self.el(a) {
            "F" => "fluoride",
            "Cl" => "chloride",
            "Br" => "bromide",
            "I" => "iodide",
            _ => return None,
        })
    }

    /// 擬ハロゲン (`benzoyl azide`, `benzoyl isocyanate`)。
    pub fn pseudo_halide(&self, n: usize, from: usize) -> Option<(&'static str, Vec<usize>)> {
        if self.el(n) != "N" {
            return None;
        }
        if let &[(b, 3)] = &self.others(n, from)[..] {
            return (self.atoms[n].q == 1 && self.is_c(b) && self.atoms[b].q == -1 && self.adj[b].len() == 1).then(|| ("isocyanide", vec![b]));
        }
        let &[(b, 2)] = &self.others(n, from)[..] else { return None };
        let &[(e, 2)] = &self.others(b, n)[..] else { return None };
        if self.adj[e].len() != 1 {
            return None;
        }
        Some(match (self.el(b), self.el(e)) {
            ("N", "N") => ("azide", vec![b, e]),
            ("C", "O") => ("isocyanate", vec![b, e]),
            ("C", "S") => ("isothiocyanate", vec![b, e]),
            _ => return None,
        })
    }
}

fn s(rank: u32, term: &'static str, add: &'static str, on: &'static str) -> Suffix {
    Suffix { rank, term, add, on, ..Suffix::default() }
}

/// 成分の中の (主特性基になりうる) 基をすべて。
pub fn detect(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    for a in 0..m.atoms.len() {
        match m.el(a) {
            "C" => carbon(m, a, &mut out),
            "O" | "S" | "Se" | "Te" => {
                chalcogen(m, a, &mut out);
                if m.el(a) != "O" {
                    sulfur(m, a, &mut out);
                }
            }
            "N" => amine(m, a, &mut out),
            _ => {}
        }
    }
    // 接尾語の原子の同位体は `ethan(18O)amide` と書く。同じ基でも同位体が違えば別の接尾語
    // になる (P-82.2.2.2)。エステルの単結合の O やハロゲンには書く場所がない
    out.retain(|g| !g.esters.iter().any(|e| m.atoms[e.0].iso.is_some()) && (g.suf.tail.is_empty() || !g.core.iter().any(|&a| !m.is_c(a) && m.atoms[a].iso.is_some())));
    for g in &mut out {
        g.suf.iso = [m.nuclides(g.core.iter().copied().filter(|&a| Some(a) != g.c)), m.nuclides(g.core.iter().copied())];
    }
    out
}

fn group(suf: Suffix, c: Option<usize>, anchors: Vec<usize>, core: Vec<usize>) -> Group {
    Group { suf, c, anchors, core, tags: vec![], esters: vec![], ez: None }
}

fn carbon(m: &Mol, c: usize, out: &mut Vec<Group>) {
    use crate::mol::key;
    // ---- 環の C=O, C=S, C=N ----
    if m.in_ring(c) {
        for &(x, o) in &m.adj[c] {
            if o == 2 && !m.in_ring(x) {
                exo(m, c, x, vec![c], out);
            }
        }
        return;
    }
    if m.atoms[c].q != 0 {
        return;
    }
    // ---- ニトリル ----
    if m.is_cyano(c) {
        let n = m.adj[c].iter().find(|x| x.1 == 3).unwrap().0;
        let z: Vec<usize> = m.others(c, n).iter().map(|x| x.0).collect();
        if z.is_empty() || m.is_c(z[0]) && !m.is_cyano(z[0]) || m.is_ring_n(z[0]) {
            out.push(group(s(NITRILE, "nitrile", "carbonitrile", ""), Some(c), z, vec![c, n]));
        } else if m.is_c(z[0]) {
            out.push(group(s(NITRILE, "nitrile", "", ""), Some(c), z, vec![c, n]));
        }
        return;
    }
    // ケテン C=C=O
    let dbl: Vec<usize> = m.adj[c].iter().filter(|x| x.1 == 2).map(|x| x.0).collect();
    if dbl.len() == 2 {
        if let (Some(&o), Some(_)) = (dbl.iter().find(|&&b| m.el(b) == "O" && m.adj[b].len() == 1), dbl.iter().find(|&&b| m.is_c(b))) {
            out.push(group(s(KETONE, "", "", "one"), None, vec![c], vec![o]));
        }
        return;
    }
    let Some(Acyl { x, y, z }) = m.acyl(c) else { return };
    let xe = m.el(x);
    if xe != "N" && (m.adj[x].len() > 1 || m.atoms[x].q != 0) {
        return;
    }
    if y.len() + z.len() >= 2 && y.is_empty() || y.is_empty() && z.iter().any(|&b| !m.is_c(b) && !m.is_ring_n(b)) {
        exo(m, c, x, vec![c], out);
        return;
    }
    // `N-hydroxy-1-nitropropan-1-imine` (ニトロール酸), `1-nitrosoethan-1-one`: ニトロ・ニトロソは接頭語だけの基
    let nitro = |b: usize| m.el(b) == "N" && !m.in_ring(b) && m.atoms[b].h == 0 && m.adj[b].iter().any(|k| k.1 == 2 && m.el(k.0) == "O") && m.adj[b].iter().all(|k| k.0 == c || m.el(k.0) == "O" && m.adj[k.0].len() == 1);
    if matches!(&y[..], [b] if nitro(*b)) && z.iter().all(|&b| m.is_c(b)) && matches!(xe, "N" | "O") {
        exo(m, c, x, vec![c], out);
        return;
    }
    // `ethyl carbonocyanidate`: 炭酸の誘導体 (P-65.2.1.4)
    if let (&[o], &[z], "O" | "S") = (&y[..], &z[..], xe) {
        if matches!(m.el(o), "O" | "S") && m.is_cyano(z) && !m.others(o, c).iter().any(|r| m.is_acyl_c(r.0) || matches!(m.el(r.0), "O" | "S" | "N")) {
            return;
        }
    }
    if y.is_empty() {
        // アルデヒド
        match xe {
            "O" => out.push(group(s(ALDEHYDE, "al", "carbaldehyde", ""), Some(c), z, vec![c, x])),
            "S" => out.push(group(s(ALDEHYDE + 1, "thial", "carbothialdehyde", ""), Some(c), z, vec![c, x])),
            _ => exo(m, c, x, vec![c], out),
        }
        return;
    }
    if y.len() > 1 || z.len() > 1 || z.iter().any(|&b| !m.is_c(b) && !m.is_ring_n(b)) {
        return;
    }
    let yy = y[0];
    let q = m.atoms[yy].q;
    let h = m.atoms[yy].h;
    let r: Vec<(usize, u8)> = m.others(yy, c);
    let core = vec![c, x, yy];
    let mk = |suf: Suffix| group(suf, Some(c), z.clone(), core.clone());
    match (xe, m.el(yy)) {
        ("O" | "S", "O" | "S") => {
            let (t, a, tag): (&str, &str, &str) = match (xe, m.el(yy)) {
                ("O", "O") => ("o", "carboxyl", ""),
                ("O", _) => ("thio", "carbothio", "S"),
                (_, "O") => ("thio", "carbothio", "O"),
                _ => ("dithio", "carbodithio", ""),
            };
            let acid = match (t, tag) {
                ("o", _) => ("oic acid", "carboxylic acid"),
                ("thio", "S") => ("thioic S-acid", "carbothioic S-acid"),
                ("thio", _) => ("thioic O-acid", "carbothioic O-acid"),
                _ => ("dithioic acid", "carbodithioic acid"),
            };
            let ate = match (t, a) {
                ("o", _) => ("oate", "carboxylate"),
                ("thio", _) => ("thioate", "carbothioate"),
                _ => ("dithioate", "carbodithioate"),
            };
            // 同じ酸の中は 過酸 > チオ > セレノ > イミド > ヒドラゾノ (P-43.1 の表 4.2)
            let extra = if t == "o" { 0 } else { 2 + u32::from(t == "dithio") };
            if r.is_empty() && q == 0 && h == 1 {
                out.push(mk(s(ACID + extra, acid.0, acid.1, "")));
            } else if r.is_empty() && q == -1 {
                if !(t == "thio" && tag == "O") {
                    out.push(mk(s(ANION_ACID + extra, ate.0, ate.1, "")));
                }
            } else if r.len() == 1 && q == 0 {
                let rr = r[0].0;
                if m.el(yy) == "O" && m.el(rr) == "O" && xe == "O" {
                    // 過酸とそのエステル
                    let far = m.others(rr, yy);
                    let mut core = core.clone();
                    core.push(rr);
                    if far.is_empty() && m.atoms[rr].h == 1 {
                        out.push(group(s(ACID + 1, "peroxoic acid", "carboperoxoic acid", ""), Some(c), z.clone(), core));
                    } else if far.is_empty() && m.atoms[rr].q == -1 {
                        out.push(group(s(ANION_ACID + 1, "peroxoate", "carboperoxoate", ""), Some(c), z.clone(), core));
                    } else if let (&[(r2, 1)], 0) = (&far[..], m.atoms[rr].q) {
                        // `acetic peroxyanhydride` (P-65.7.4)
                        if !m.in_ring(rr) && m.acyl(r2).is_some_and(|k| m.el(k.x) == "O" && matches!(k.y[..], [y] if m.el(y) == "O") && k.z.len() <= 1 && k.z.iter().all(|&z| m.is_c(z) || m.is_ring_n(z))) {
                            let mut g = group(s(PEROXYANHYDRIDE, "oic", "carboxylic", ""), Some(c), z.clone(), core);
                            g.esters.push((yy, r2, "OO"));
                            out.push(g);
                            return;
                        }
                        let mut g = group(s(ESTER + 1, "peroxoate", "carboperoxoate", ""), Some(c), z.clone(), core);
                        g.esters.push((rr, far[0].0, ""));
                        out.push(g);
                    }
                    return;
                }
                // `acetic thioanhydride`, `acetic dithioperoxyanhydride` (P-65.7.3, P-65.7.4)
                if m.el(yy) == "S" && xe == "O" && !m.in_ring(yy) {
                    let plain = |r2: usize, s: usize| m.acyl(r2).is_some_and(|k| m.el(k.x) == "O" && k.y[..] == [s] && k.z.len() == 1 && m.is_c(k.z[0]));
                    let mut core = core.clone();
                    if plain(rr, yy) {
                        let mut g = group(s(ANHYDRIDE + 1, "oic", "carboxylic", ""), Some(c), z.clone(), core);
                        g.esters.push((yy, rr, "S"));
                        out.push(g);
                        return;
                    }
                    if let (true, &[(r2, 1)]) = (m.el(rr) == "S" && !m.in_ring(rr), &m.others(rr, yy)[..]) {
                        if plain(r2, rr) {
                            core.push(rr);
                            let mut g = group(s(PEROXYANHYDRIDE, "oic", "carboxylic", ""), Some(c), z.clone(), core);
                            g.esters.push((yy, r2, "SS"));
                            out.push(g);
                            return;
                        }
                    }
                }
                // `methyl ethane(dithioperoxoate)`, `SO-methyl benzenecarbo(thioperoxoate)` (P-65.6.3.2.2)、
                // `1-(methyltrisulfanyl)ethan-1-one` (P-68.4.1.3)
                if m.ylium && xe == "O" && m.el(rr) == "S" && !m.in_ring(rr) && !m.in_ring(yy) && m.atoms[rr].q == 0 && m.adj[rr].iter().all(|x| x.1 == 1) {
                    let far = m.others(rr, yy);
                    let ss = m.el(yy) == "S";
                    let mut core = core.clone();
                    core.push(rr);
                    match far[..] {
                        [] if m.atoms[rr].h == 1 => {
                            let (t, a) = if ss { ("(dithioperoxoic) acid", "carbo(dithioperoxoic) acid") } else { ("(thioperoxoic) OS-acid", "carbo(thioperoxoic) OS-acid") };
                            out.push(group(s(ACID + 1, t, a, ""), Some(c), z.clone(), core));
                            return;
                        }
                        [(r2, 1)] if m.is_c_or_link(r2) && !m.is_acyl_c(r2) => {
                            let (t, a, tag) = if ss { ("(dithioperoxoate)", "carbo(dithioperoxoate)", "") } else { ("(thioperoxoate)", "carbo(thioperoxoate)", "OS") };
                            let mut g = group(s(ESTER + 1, t, a, ""), Some(c), z.clone(), core);
                            g.esters.push((rr, r2, tag));
                            out.push(g);
                            return;
                        }
                        [(r2, 1)] if ss && m.el(r2) == "S" => {
                            exo(m, c, x, vec![c], out);
                            return;
                        }
                        _ => {}
                    }
                }
                // `methyl ethane(dithioperoxo)thioate`
                if let (true, "S", "S", "S", &[(r2, 1)]) = (m.ylium && !m.in_ring(yy) && !m.in_ring(rr), m.el(yy), m.el(rr), xe, &m.others(rr, yy)[..]) {
                    if m.is_c_or_link(r2) && !m.is_acyl_c(r2) {
                        let mut core = core.clone();
                        core.push(rr);
                        let mut g = group(s(ESTER + 2, "(dithioperoxo)thioate", "carbo(dithioperoxo)thioate", ""), Some(c), z.clone(), core);
                        g.esters.push((rr, r2, ""));
                        out.push(g);
                        return;
                    }
                }
                // -CO-S-O-R
                if let (true, "S", "O", "O", &[(r2, 1)]) = (m.ylium && !m.in_ring(yy) && !m.in_ring(rr), m.el(yy), m.el(rr), xe, &m.others(rr, yy)[..]) {
                    if m.is_c_or_link(r2) && !m.is_acyl_c(r2) {
                        let mut core = core.clone();
                        core.push(rr);
                        let mut g = group(s(ESTER + 1, "(thioperoxoate)", "carbo(thioperoxoate)", ""), Some(c), z.clone(), core);
                        g.esters.push((rr, r2, "SO"));
                        out.push(g);
                        return;
                    }
                }
                if m.acyl(rr).is_some_and(|k| matches!(m.el(k.x), "O") && (k.y.len() == 1 && k.z.len() <= 1 && (k.z.is_empty() || m.is_c(k.z[0]) || m.is_ring_n(k.z[0])))) && t == "o" {
                    out.push(mk(s(ANHYDRIDE, "oic", "carboxylic", "")));
                    out.last_mut().unwrap().esters.push((yy, rr, ""));
                    return;
                }
                // 環でない N の O-アシル体はエステルでなく擬ケトン (P-65.6.3.4.1, P-68.3.1.1.1.2)
                if m.ylium && hydroxylamine(m, yy, rr) {
                    exo(m, c, x, vec![c], out);
                    return;
                }
                let mut g = mk(s(ESTER + extra, ate.0, ate.1, ""));
                g.esters.push((yy, rr, tag));
                out.push(g);
            }
        }
        // `acetic selenoanhydride`, `benzoic diselenoperoxyanhydride` (P-65.7.3, P-65.7.4)
        ("O", e @ ("Se" | "Te")) if m.ylium && q == 0 && h == 0 && r.len() == 1 && {
            let (n, s) = if m.el(r[0].0) == e && m.adj[r[0].0].len() == 2 && m.atoms[r[0].0].q == 0 { (m.others(r[0].0, yy)[0].0, r[0].0) } else { (r[0].0, yy) };
            !m.in_ring(yy) && m.acyl(n).is_some_and(|k| m.el(k.x) == "O" && k.y[..] == [s] && k.z.len() == 1 && m.is_c(k.z[0]))
        } =>
        {
            let rr = r[0].0;
            let mut core = core.clone();
            let (k, tag, far) = if m.el(rr) == e {
                core.push(rr);
                (PEROXYANHYDRIDE, if e == "Se" { "SeSe" } else { "TeTe" }, m.others(rr, yy)[0].0)
            } else {
                (ANHYDRIDE + 1, if e == "Se" { "Se" } else { "Te" }, rr)
            };
            let mut g = group(s(k, "oic", "carboxylic", ""), Some(c), z.clone(), core);
            g.esters.push((yy, far, tag));
            out.push(g);
        }
        // `benzenecarboselenoic acid` (P-65.1.5.1)
        ("O", "Se") if r.is_empty() && q == 0 && h == 1 => out.push(mk(s(ACID + 3, "selenoic acid", "carboselenoic acid", ""))),
        ("O", "Se") if r.is_empty() && q == -1 => out.push(mk(s(ANION_ACID + 3, "selenoate", "carboselenoate", ""))),
        ("O", "Te") if r.is_empty() && q == 0 && h == 1 => out.push(mk(s(ACID + 3, "telluroic acid", "carbotelluroic acid", ""))),
        ("O", "Te") if r.is_empty() && q == -1 => out.push(mk(s(ANION_ACID + 3, "telluroate", "carbotelluroate", ""))),
        // `O-ethyl hexaneselenoate`
        ("Se" | "Te", "O") if q == 0 && h == 0 && r.len() == 1 && m.is_c(r[0].0) && !m.is_acyl_c(r[0].0) => {
            let mut g = mk(if xe == "Se" { s(ESTER + 3, "selenoate", "carboselenoate", "") } else { s(ESTER + 3, "telluroate", "carbotelluroate", "") });
            g.esters.push((yy, r[0].0, "O"));
            out.push(g);
        }
        // `Se-phenyl benzenecarboselenoate` (P-65.6.3.2.1)
        ("O", "Se" | "Te") if q == 0 && h == 0 && r.len() == 1 && (m.is_c(r[0].0) || matches!(m.el(r[0].0), "Si" | "Ge" | "Sn")) && !m.is_acyl_c(r[0].0) => {
            let se = m.el(yy) == "Se";
            let mut g = mk(if se { s(ESTER + 3, "selenoate", "carboselenoate", "") } else { s(ESTER + 3, "telluroate", "carbotelluroate", "") });
            g.esters.push((yy, r[0].0, if se { "Se" } else { "Te" }));
            out.push(g);
        }
        // ほかの酸の基が付いたもの (`1-[(dimethylcarbamoyl)tellanyl]ethan-1-one`)
        ("O", "Se" | "Te") if m.ylium && q == 0 && h == 0 && r.len() == 1 => exo(m, c, x, vec![c], out),
        ("O" | "S", "N") => {
            if let Some((w, more)) = m.pseudo_halide(yy, c) {
                let mut core = core.clone();
                core.extend(more);
                if xe == "O" {
                    out.push(group(Suffix { rank: HALIDE + 1, term: "oyl", add: "carbonyl", on: "", tail: w, ..Suffix::default() }, Some(c), z, core));
                }
                return;
            }
            if !m.plain_n(yy) {
                return;
            }
            let hyd = m.hydrazide_n(yy);
            match (xe, hyd) {
                ("O", Some(n2)) if m.adj[yy].iter().all(|x| x.1 == 1) => {
                    let mut g = mk(s(HYDRAZIDE, "hydrazide", "carbohydrazide", ""));
                    g.core.push(n2);
                    g.tags = vec![(yy, "N"), (n2, "N'")];
                    out.push(g);
                }
                ("S", Some(n2)) if m.adj[yy].iter().all(|x| x.1 == 1) => {
                    let mut g = mk(s(HYDRAZIDE + 1, "thiohydrazide", "carbothiohydrazide", ""));
                    g.core.push(n2);
                    g.tags = vec![(yy, "N"), (n2, "N'")];
                    out.push(g);
                }
                _ => {
                    let mut g = mk(if xe == "O" { s(AMIDE, "amide", "carboxamide", "") } else { s(AMIDE + 1, "thioamide", "carbothioamide", "") });
                    g.tags = vec![(yy, "N")];
                    out.push(g);
                }
            }
        }
        ("O", "F" | "Cl" | "Br" | "I") => {
            if let Some(w) = m.halide(yy) {
                out.push(mk(Suffix { rank: HALIDE, term: "oyl", add: "carbonyl", on: "", tail: w, ..Suffix::default() }));
            }
        }
        ("S", "F" | "Cl" | "Br" | "I") => {
            if let Some(w) = m.halide(yy) {
                out.push(mk(Suffix { rank: HALIDE + 2, term: "thioyl", add: "carbothioyl", on: "", tail: w, ..Suffix::default() }));
            }
        }
        ("N", ye) => {
            if m.atoms[x].q != 0 || !m.plain_n(x) {
                return;
            }
            let ez = m.ez.get(&key(c, x)).copied();
            let mut g = match ye {
                "N" if m.plain_n(yy) && m.adj[yy].iter().all(|x| x.1 == 1) => {
                    // アミドラゾン、ヒドラジジン (P-66.4.2.1, P-66.4.3.1)
                    let far = |n: usize| m.hydrazine_partner(n).filter(|&b| m.ylium && m.adj[b].iter().all(|x| x.1 == 1 || m.is_c(x.0)));
                    match (far(x), far(yy)) {
                        (None, None) => {
                            let mut g = mk(s(AMIDE + 3, "imidamide", "carboximidamide", ""));
                            g.tags = vec![(yy, "N"), (x, "N'")];
                            g
                        }
                        (Some(a), None) => {
                            let mut g = mk(s(AMIDE + 4, "hydrazonamide", "carbohydrazonamide", ""));
                            g.core.push(a);
                            g.tags = vec![(yy, "N"), (a, "N'")];
                            g
                        }
                        (None, Some(b)) => {
                            let mut g = mk(s(HYDRAZIDE + 2, "imidohydrazide", "carboximidohydrazide", ""));
                            g.core.push(b);
                            g.tags = vec![(yy, "N"), (b, "N'"), (x, "N''")];
                            g
                        }
                        (Some(a), Some(b)) => {
                            let mut g = mk(s(HYDRAZIDE + 3, "hydrazonohydrazide", "carbohydrazonohydrazide", ""));
                            g.core.extend([a, b]);
                            g.tags = vec![(yy, "N"), (b, "N'"), (a, "N''")];
                            g
                        }
                    }
                }
                "O" if r.is_empty() && h == 1 => {
                    let mut g = mk(s(ACID + 4, "imidic acid", "carboximidic acid", ""));
                    g.tags = vec![(x, "N")];
                    g
                }
                "O" if r.is_empty() && q == -1 => {
                    let mut g = mk(s(ANION_ACID + 4, "imidate", "carboximidate", ""));
                    g.tags = vec![(x, "N")];
                    g
                }
                "O" if r.len() == 1 && q == 0 => {
                    let mut g = mk(s(ESTER + 4, "imidate", "carboximidate", ""));
                    g.tags = vec![(x, "N")];
                    g.esters.push((yy, r[0].0, ""));
                    g
                }
                "S" if r.is_empty() && h == 1 => {
                    let mut g = mk(s(ACID + 5, "imidothioic acid", "carboximidothioic acid", ""));
                    g.tags = vec![(x, "N")];
                    g
                }
                "S" if r.len() == 1 && q == 0 => {
                    let mut g = mk(s(ESTER + 5, "imidothioate", "carboximidothioate", ""));
                    g.tags = vec![(x, "N")];
                    g.esters.push((yy, r[0].0, ""));
                    g
                }
                // `methyl N-phenylbenzenecarboximidoselenoate`
                "Se" | "Te" if m.ylium && q == 0 && (r.is_empty() && h == 1 || r.len() == 1 && m.is_c_or_link(r[0].0) && !m.is_acyl_c(r[0].0)) => {
                    let mut g = mk(match (ye, r.is_empty()) {
                        ("Se", true) => s(ACID + 5, "imidoselenoic acid", "carboximidoselenoic acid", ""),
                        (_, true) => s(ACID + 5, "imidotelluroic acid", "carboximidotelluroic acid", ""),
                        ("Se", _) => s(ESTER + 5, "imidoselenoate", "carboximidoselenoate", ""),
                        _ => s(ESTER + 5, "imidotelluroate", "carboximidotelluroate", ""),
                    });
                    g.tags = vec![(x, "N")];
                    g.esters.extend(r.first().map(|r| (yy, r.0, "")));
                    g
                }
                "Se" | "Te" if m.ylium => return exo(m, c, x, vec![c], out),
                "F" | "Cl" | "Br" | "I" => {
                    let Some(w) = m.halide(yy) else { return };
                    let mut g = mk(Suffix { rank: HALIDE + 3, term: "imidoyl", add: "carboximidoyl", on: "", tail: w, ..Suffix::default() });
                    g.tags = vec![(x, "N")];
                    g
                }
                _ => return,
            };
            g.ez = ez;
            out.push(g);
        }
        // `methyl benzenecarbodiselenoate`, `Se-methyl ethaneselenothioate`, `S-methyl ethaneselenothioate`
        ("Se", "Se" | "S") | ("Te", "Te") | ("S", "Se") if m.ylium && q == 0 && h == 0 && r.len() == 1 && m.is_c_or_link(r[0].0) && !m.is_acyl_c(r[0].0) => {
            let (suf, tag) = match (xe, m.el(yy)) {
                ("Te", _) => (s(ESTER + 5, "ditelluroate", "carboditelluroate", ""), ""),
                ("Se", "Se") => (s(ESTER + 5, "diselenoate", "carbodiselenoate", ""), ""),
                (_, "S") => (s(ESTER + 5, "selenothioate", "carboselenothioate", ""), "S"),
                _ => (s(ESTER + 5, "selenothioate", "carboselenothioate", ""), "Se"),
            };
            let mut g = mk(suf);
            g.esters.push((yy, r[0].0, tag));
            out.push(g);
        }
        // `ethaneselenoyl chloride`
        ("Se" | "Te", "F" | "Cl" | "Br" | "I") if m.ylium => {
            if let Some(w) = m.halide(yy) {
                let (term, add) = if xe == "Se" { ("selenoyl", "carboselenoyl") } else { ("telluroyl", "carbotelluroyl") };
                out.push(mk(Suffix { rank: HALIDE + 2, term, add, on: "", tail: w, ..Suffix::default() }));
            }
        }
        ("Se" | "Te", "N") if m.ylium && m.plain_n(yy) && m.hydrazide_n(yy).is_some() && m.adj[yy].iter().all(|x| x.1 == 1) => {
            let n2 = m.hydrazide_n(yy).unwrap();
            let mut g = mk(if xe == "Se" { s(HYDRAZIDE + 1, "selenohydrazide", "carboselenohydrazide", "") } else { s(HYDRAZIDE + 1, "tellurohydrazide", "carbotellurohydrazide", "") });
            g.core.push(n2);
            g.tags = vec![(yy, "N"), (n2, "N'")];
            out.push(g);
        }
        ("Se" | "Te", "N") if m.plain_n(yy) && m.hydrazine_partner(yy).is_none() => {
            let mut g = mk(if xe == "Se" { s(AMIDE + 2, "selenoamide", "carboselenoamide", "") } else { s(AMIDE + 2, "telluroamide", "carbotelluroamide", "") });
            g.tags = vec![(yy, "N")];
            out.push(g);
        }
        // `1-(methyltellanyl)ethane-1-thione`
        ("S" | "Se" | "Te", "S" | "Se" | "Te") if m.ylium && q == 0 && h == 0 && r.len() == 1 => exo(m, c, x, vec![c], out),
        _ => {}
    }
}

/// 母体の原子 `c` に二重結合で付いた基 (`one`, `thione`, `imine`)。
/// `o` が、環でも酸の窒素でもない `n` に付くヒドロキシルアミンの O か。
fn hydroxylamine(m: &Mol, o: usize, n: usize) -> bool {
    m.el(o) == "O" && m.el(n) == "N" && !m.in_ring(n) && m.atoms[n].q == 0 && m.others(n, o).iter().all(|x| m.is_c(x.0))
}

fn exo(m: &Mol, c: usize, x: usize, anchors: Vec<usize>, out: &mut Vec<Group>) {
    if m.atoms[x].q != 0 {
        return;
    }
    let lone = m.adj[x].len() == 1;
    match m.el(x) {
        "O" if lone => out.push(group(s(KETONE, "", "", "one"), None, anchors, vec![x])),
        "S" if lone => out.push(group(s(KETONE + 1, "", "", "thione"), None, anchors, vec![x])),
        "Se" if lone => out.push(group(s(KETONE + 2, "", "", "selone"), None, anchors, vec![x])),
        "Te" if lone => out.push(group(s(KETONE + 3, "", "", "tellone"), None, anchors, vec![x])),
        "N" if m.plain_n(x) && m.hydrazine_partner(x).is_none() && !m.others(x, c).iter().any(|b| m.is_acyl_c(b.0) || m.el(b.0) == "S" || m.el(b.0) == "P") => {
            let mut g = group(s(IMINE, "", "", "imine"), None, anchors, vec![x]);
            g.tags = vec![(x, "N")];
            g.ez = m.ez.get(&crate::mol::key(c, x)).copied();
            out.push(g);
        }
        _ => {}
    }
}

fn chalcogen(m: &Mol, a: usize, out: &mut Vec<Group>) {
    if m.in_ring(a) || m.adj[a].len() != 1 || m.adj[a][0].1 != 1 {
        return;
    }
    let z = m.adj[a][0].0;
    // `1H-2,1-benzoxaborol-1(3H)-ol`, `1,3,2-dioxaphospholan-2-ol`
    let hetero = m.in_ring(z) && m.atoms[z].q == 0 && matches!(m.el(z), "P" | "As" | "Sb" | "Si" | "Ge" | "Sn" | "B") || m.el(z) == "S" && m.in_ring(z) && crate::rings::ring_lambda(m, z).is_some();
    if !(m.is_c(z) || m.is_ring_n(z) && m.atoms[z].q == 0 || hetero) || m.acyl(z).is_some_and(|k| k.y.contains(&a)) {
        return;
    }
    let (q, h) = (m.atoms[a].q, m.atoms[a].h);
    let suf = match (m.el(a), q, h) {
        ("O", 0, 1) => s(OL, "", "", "ol"),
        ("S", 0, 1) => s(THIOL, "", "", "thiol"),
        ("Se", 0, 1) => s(THIOL + 1, "", "", "selenol"),
        ("Te", 0, 1) => s(THIOL + 2, "", "", "tellurol"),
        ("O", -1, 0) => s(ANION_OTHER, "", "", "olate"),
        ("S", -1, 0) => s(ANION_OTHER + 1, "", "", "thiolate"),
        ("Se", -1, 0) => s(ANION_OTHER + 2, "", "", "selenolate"),
        ("Te", -1, 0) => s(ANION_OTHER + 2, "", "", "tellurolate"),
        _ => return,
    };
    out.push(group(suf, None, vec![z], vec![a]));
}

/// `benzenesulfinohydrazonamide`, `methanesulfonimidohydrazide`, `N'-phenylmethanesulfinimidamide` (P-66.4.1.1, P-66.4.2.1)。
fn sulfur_imidic(m: &Mol, a: usize, ox: &[usize], y: &[usize], z: &[usize], x: usize) -> Option<Group> {
    let (&[y], &[r]) = (y, z) else { return None };
    if ox.len() > 1 || m.is_acyl_c(r) || !m.plain_n(y) || m.adj[y].iter().any(|b| b.1 != 1) {
        return None;
    }
    let far = m.hydrazono_n(a, x);
    let n2 = m.hydrazide_n(y);
    if n2.is_none() && m.hydrazine_partner(y).is_some() {
        return None;
    }
    let add = match (ox.len(), far.is_some(), n2.is_some()) {
        (1, false, false) => "sulfonimidamide",
        (1, true, false) => "sulfonohydrazonamide",
        (1, false, true) => "sulfonimidohydrazide",
        (1, true, true) => "sulfonohydrazonohydrazide",
        (_, false, false) => "sulfinimidamide",
        (_, true, false) => "sulfinohydrazonamide",
        (_, false, true) => "sulfinimidohydrazide",
        _ => "sulfinohydrazonohydrazide",
    };
    let k = if n2.is_some() { HYDRAZIDE + 6 } else { AMIDE + 6 } + u32::from(ox.is_empty());
    let mut core = vec![a, y, x];
    core.extend(ox.iter().copied().chain(far).chain(n2));
    let mut g = group(s(k, "", add, ""), None, z.to_vec(), core);
    g.tags = vec![(y, "N")];
    g.tags.extend(n2.map(|n| (n, "N'")));
    g.tags.push((far.unwrap_or(x), if n2.is_some() { "N''" } else { "N'" }));
    g.ez = None;
    Some(g)
}

/// 硫黄・セレンの酸と誘導体 (`sulfonic acid`, `sulfonamide`)。
fn sulfur(m: &Mol, a: usize, out: &mut Vec<Group>) {
    if m.in_ring(a) || m.atoms[a].q != 0 || m.atoms[a].h != 0 {
        return;
    }
    let (mut ox, mut y, mut z) = (vec![], vec![], vec![]);
    let (mut thio, mut imid) = (vec![], vec![]);
    for &(b, o) in &m.adj[a] {
        match (o, m.el(b)) {
            (2, "O") if m.adj[b].len() == 1 && m.atoms[b].q == 0 => ox.push(b),
            (2, "S") if m.el(a) == "S" && m.adj[b].len() == 1 && m.atoms[b].q == 0 => thio.push(b),
            (2, "N") if m.el(a) == "S" && (m.imide_n(a, b) || m.ylium && m.hydrazono_n(a, b).is_some()) => imid.push(b),
            (1, "C") => z.push(b),
            (1, "N") if m.in_ring(b) && m.atoms[b].q == 0 => z.push(b),
            (1, _) => y.push(b),
            _ => return,
        }
    }
    if m.ylium && thio.is_empty() && imid.len() == 1 {
        if let Some(g) = sulfur_imidic(m, a, &ox, &y, &z, imid[0]) {
            out.push(g);
            return;
        }
    }
    if !thio.is_empty() || !imid.is_empty() {
        let (&[o], &[y], &[r]) = (&ox[..], &y[..], &z[..]) else { return };
        if m.others(imid.first().copied().unwrap_or(r), a).iter().any(|b| imid.len() == 1 && m.el(b.0) == "N") || thio.len() + imid.len() != 1 || m.is_acyl_c(r) || m.in_ring(y) {
            return;
        }
        let x = *thio.first().or(imid.first()).unwrap();
        let far = m.others(y, a);
        let core = vec![a, y, o, x];
        let (q, h) = (m.atoms[y].q, m.atoms[y].h);
        let mut g = match (m.el(y), &far[..]) {
            // `propane-1-sulfonothioic O-acid`, `O-ethyl methanesulfonothioate` (P-65.3.1.3)
            ("O", []) if !thio.is_empty() && h == 1 => group(s(ACID + 9, "", "sulfonothioic O-acid", ""), None, z, core),
            ("O", &[(r2, 1)]) if !thio.is_empty() && q == 0 && m.is_c(r2) => {
                let mut g = group(s(ESTER + 8, "", "sulfonothioate", ""), None, z, core);
                g.esters.push((y, r2, "O"));
                g
            }
            // `N-tert-butyl-4-methylbenzene-1-sulfonimidic acid` (P-65.3.1.4)
            ("O", []) if thio.is_empty() && h == 1 => group(s(ACID + 9, "", "sulfonimidic acid", ""), None, z, core),
            ("O", &[(r2, 1)]) if thio.is_empty() && q == 0 && m.is_c(r2) => {
                let mut g = group(s(ESTER + 8, "", "sulfonimidate", ""), None, z, core);
                g.esters.push((y, r2, ""));
                g
            }
            // `benzenesulfonimidamide` (P-66.4.1.1)
            ("N", _) if thio.is_empty() && m.plain_n(y) && m.hydrazine_partner(y).is_none() => {
                let mut g = group(s(AMIDE + 6, "", "sulfonimidamide", ""), None, z, core);
                g.tags = vec![(y, "N"), (x, "N'")];
                g
            }
            _ => return,
        };
        if g.tags.is_empty() && !imid.is_empty() {
            g.tags = vec![(x, "N")];
        }
        g.ez = None;
        out.push(g);
        return;
    }
    // `methanesulfonyl cyanide` (P-65.5.2.1)
    let acyl = match (m.el(a), ox.len()) {
        ("S", 2) => "sulfonyl",
        ("S", 1) => "sulfinyl",
        ("Se", 2) => "selenonyl",
        ("Se", 1) => "seleninyl",
        _ => "",
    };
    if let (false, 2, 0, Some(k)) = (acyl.is_empty(), z.len(), y.len(), z.iter().position(|&c| m.is_cyano(c))) {
        let (k, r) = (z[k], z[1 - k]);
        let n = m.others(k, a)[0].0;
        if m.is_c(r) && !m.is_acyl_c(r) && m.atoms[k].iso.is_none() && m.atoms[n].iso.is_none() {
            out.push(group(Suffix { rank: HALIDE + 7, term: "", add: acyl, on: "", tail: "cyanide", ..Suffix::default() }, None, vec![r], [vec![a, k, n], ox.clone()].concat()));
        }
        return;
    }
    if z.len() != 1 || y.len() != 1 || ox.is_empty() || ox.len() > 2 || m.is_acyl_c(z[0]) {
        return;
    }
    let s6 = ox.len() == 2;
    if m.el(a) == "Te" {
        return;
    }
    let se = m.el(a) == "Se";
    let yy = y[0];
    let r = m.others(yy, a);
    let mut core = vec![a, yy];
    core.extend(&ox);
    let (q, h) = (m.atoms[yy].q, m.atoms[yy].h);
    let mut g = match m.el(yy) {
        "O" if se && r.is_empty() && h == 1 => group(s(ACID + 11 + u32::from(!s6), "", if s6 { "selenonic acid" } else { "seleninic acid" }, ""), None, z, core),
        // `benzeneseleninyl chloride` (P-65.5.1)
        "F" | "Cl" | "Br" | "I" if se => {
            let Some(w) = m.halide(yy) else { return };
            group(Suffix { rank: HALIDE + 8, term: "", add: if s6 { "selenonyl" } else { "seleninyl" }, on: "", tail: w, ..Suffix::default() }, None, z, core)
        }
        _ if se => return,
        "O" if r.is_empty() && h == 1 => group(s(ACID + 8 + 2 * u32::from(!s6), "", if s6 { "sulfonic acid" } else { "sulfinic acid" }, ""), None, z, core),
        "O" if r.is_empty() && q == -1 => group(s(ANION_ACID + 5 + 2 * u32::from(!s6), "", if s6 { "sulfonate" } else { "sulfinate" }, ""), None, z, core),
        "O" if r.len() == 1 && q == 0 && m.ylium && hydroxylamine(m, yy, r[0].0) => return,
        "O" if r.len() == 1 && q == 0 && m.el(r[0].0) != "O" => {
            let mut g = group(s(ESTER + 7 + 2 * u32::from(!s6), "", if s6 { "sulfonate" } else { "sulfinate" }, ""), None, z, core);
            g.esters.push((yy, r[0].0, ""));
            g
        }
        // `methanesulfonoperoxoic acid`, `tert-butyl benzenesulfonoperoxoate` (P-65.3.1.2)
        "O" if m.ylium && r.len() == 1 && q == 0 && m.el(r[0].0) == "O" && !m.in_ring(r[0].0) && m.atoms[r[0].0].q == 0 => {
            let rr = r[0].0;
            core.push(rr);
            match m.others(rr, yy)[..] {
                [] if m.atoms[rr].h == 1 => group(s(ACID + 9 + 2 * u32::from(!s6), "", if s6 { "sulfonoperoxoic acid" } else { "sulfinoperoxoic acid" }, ""), None, z, core),
                [(r2, 1)] if m.is_c_or_link(r2) && !m.is_acyl_c(r2) => {
                    let mut g = group(s(ESTER + 8 + 2 * u32::from(!s6), "", if s6 { "sulfonoperoxoate" } else { "sulfinoperoxoate" }, ""), None, z, core);
                    g.esters.push((rr, r2, ""));
                    g
                }
                _ => return,
            }
        }
        // `methyl methanesulfono(dithioperoxoate)` (P-65.6.3.2.2)
        "S" if m.ylium && s6 && r.len() == 1 && q == 0 && m.el(r[0].0) == "S" && !m.in_ring(r[0].0) && matches!(m.others(r[0].0, yy)[..], [(r2, 1)] if m.is_c_or_link(r2) && !m.is_acyl_c(r2)) => {
            let rr = r[0].0;
            core.push(rr);
            let mut g = group(s(ESTER + 8, "", "sulfono(dithioperoxoate)", ""), None, z, core);
            g.esters.push((rr, m.others(rr, yy)[0].0, ""));
            g
        }
        // `S-methyl methanesulfonothioate`, `S-phenyl benzenesulfinothioate`
        "S" if r.is_empty() && h == 1 && s6 => group(s(ACID + 9, "", "sulfonothioic S-acid", ""), None, z, core),
        "S" if r.is_empty() && q == -1 => group(s(ANION_ACID + 6 + 2 * u32::from(!s6), "", if s6 { "sulfonothioate" } else { "sulfinothioate" }, ""), None, z, core),
        "S" if r.len() == 1 && q == 0 && h == 0 && (m.is_c(r[0].0) || matches!(m.el(r[0].0), "Si" | "Ge" | "Sn")) => {
            let mut g = group(s(ESTER + 8 + 2 * u32::from(!s6), "", if s6 { "sulfonothioate" } else { "sulfinothioate" }, ""), None, z, core);
            g.esters.push((yy, r[0].0, "S"));
            g
        }
        "F" | "Cl" | "Br" | "I" => {
            let Some(w) = m.halide(yy) else { return };
            group(Suffix { rank: HALIDE + 5 + u32::from(!s6), term: "", add: if s6 { "sulfonyl" } else { "sulfinyl" }, on: "", tail: w, ..Suffix::default() }, None, z, core)
        }
        "N" => {
            if let Some((w, more)) = m.pseudo_halide(yy, a) {
                core.extend(more);
                group(Suffix { rank: HALIDE + 7, term: "", add: if s6 { "sulfonyl" } else { "sulfinyl" }, on: "", tail: w, ..Suffix::default() }, None, z, core)
            } else if !m.plain_n(yy) {
                return;
            } else if let Some(n2) = m.hydrazide_n(yy).filter(|_| m.adj[yy].iter().all(|x| x.1 == 1)) {
                core.push(n2);
                let mut g = group(s(HYDRAZIDE + 4, "", if s6 { "sulfonohydrazide" } else { "sulfinohydrazide" }, ""), None, z, core);
                g.tags = vec![(yy, "N"), (n2, "N'")];
                g
            } else {
                let mut g = group(s(AMIDE + 5 + u32::from(!s6), "", if s6 { "sulfonamide" } else { "sulfinamide" }, ""), None, z, core);
                g.tags = vec![(yy, "N")];
                g
            }
        }
        _ => return,
    };
    g.ez = None;
    out.push(g);
}

/// 環の S の =O を `one` で書く (P-65.3.2.3 の環の sulfone・sulfoxide)。
pub fn ring_oxides(m: &Mol) -> Vec<Group> {
    let one = |s: usize, o: usize| group(self::s(KETONE, "", "", "one"), None, vec![s], vec![o]);
    let mut out: Vec<Group> = m.oxides.iter().flat_map(|&s| m.adj[s].iter().filter(|x| x.1 == 2).map(move |x| one(s, x.0))).filter(|g| m.atoms[g.core[0]].iso.is_none()).collect();
    // `1,3,2lambda5-dioxaphosphepan-2-one`, `1,2lambda4-oxathiolane-2-thione`
    for c in crate::rings::lambda_centres(m) {
        for &(x, o) in &m.adj[c] {
            if o == 2 && !m.in_ring(x) && m.atoms[x].iso.is_none() {
                exo(m, c, x, vec![c], &mut out);
            }
        }
    }
    out
}

/// `N-methylmethanaminide`, `butan-1-iminide` (P-72.2.2.2.3)。
pub fn anides(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    for n in (0..m.atoms.len()).filter(|&n| m.el(n) == "N" && m.atoms[n].q == -1 && !m.in_ring(n) && m.atoms[n].iso.is_none() && m.adj[n].iter().all(|x| m.is_c(x.0) && m.atoms[x.0].q == 0 || m.el(x.0) == "O")) {
        match m.adj[n][..] {
            [(c, 2)] if m.others(c, n).iter().all(|x| x.1 == 1 && m.is_c(x.0)) => {
                let mut g = group(s(ANION_HYDRIDE + 21, "", "", "iminide"), None, vec![c], vec![n]);
                g.tags = vec![(n, "N")];
                out.push(g);
            }
            _ => amine_at(m, n, -1, &mut out),
        }
    }
    out
}

/// 陽イオンの接尾語 `aminium`, `iminium` (P-73.1.2.1)。
pub fn cations(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    // `acetylium`, `cyclohexanecarbonylium` (P-73.2.3.1)
    for c in (0..m.atoms.len()).filter(|&c| m.ylium && m.el(c) == "C" && m.atoms[c].q == 1 && m.atoms[c].h == 0 && !m.in_ring(c)) {
        if let &[(p, a), (q, b)] = &m.adj[c][..] {
            let (o, r) = if a == 2 { (p, q) } else { (q, p) };
            if a + b == 3 && m.el(o) == "O" && m.adj[o].len() == 1 && m.atoms[o].q == 0 && m.is_c(r) && [c, o].iter().all(|&x| m.atoms[x].iso.is_none()) {
                out.push(group(s(CATION, "oylium", "carbonylium", ""), Some(c), vec![r], vec![c, o]));
            }
        }
    }
    for n in 0..m.atoms.len() {
        if m.hydride_lost(n) {
            continue;
        }
        if m.el(n) != "N" || m.atoms[n].q != 1 || m.in_ring(n) || m.ylide_pair(n) || m.atoms[n].iso.is_some() {
            continue;
        }
        let double: Vec<usize> = m.adj[n].iter().filter(|x| x.1 > 1).map(|x| x.0).collect();
        match double[..] {
            [] => amine_at(m, n, 1, &mut out),
            [c] if m.order(n, c) == 2 && m.is_c(c) && m.atoms[c].q == 0 && m.others(c, n).iter().all(|x| m.is_c(x.0)) && m.others(n, c).iter().all(|x| m.is_c(x.0) && !m.is_acyl_c(x.0)) => {
                let mut g = group(s(CATION, "", "", "iminium"), None, vec![c], vec![n]);
                g.tags = vec![(n, "N")];
                g.ez = m.ez.get(&crate::mol::key(c, n)).copied();
                out.push(g);
            }
            _ => {}
        }
    }
    // `benzonitrilium`, `N-methylacetonitrilium` (P-73.1.2.1)
    for n in (0..m.atoms.len()).filter(|&n| m.el(n) == "N" && m.atoms[n].q == 1 && !m.in_ring(n) && m.atoms[n].iso.is_none()) {
        let Some(&(c, _)) = m.adj[n].iter().find(|x| x.1 == 3 && m.is_c(x.0)) else { continue };
        let z: Vec<usize> = m.others(c, n).iter().map(|x| x.0).collect();
        if m.atoms[c].q == 0 && m.atoms[c].rad == 0 && m.atoms[c].iso.is_none() && z.iter().all(|&a| m.is_c(a) && !m.is_acyl_c(a)) && m.others(n, c).iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) {
            let mut g = group(s(CATION, "nitrilium", "carbonitrilium", ""), Some(c), z, vec![c, n]);
            g.tags = vec![(n, "N")];
            out.push(g);
        }
    }
    // `benzenecarboximidamidium` (P-73.1.2.1), `N,N,N-trimethylbenzamidium`
    for c in 0..m.atoms.len() {
        let Some(Acyl { x, y, z }) = m.acyl(c) else { continue };
        let &[y] = &y[..] else { continue };
        let cation = |n: usize| m.el(n) == "N" && m.atoms[n].q == 1 && !m.in_ring(n) && !m.ylide_pair(n) && m.others(n, c).iter().all(|b| b.1 == 1 && m.is_c(b.0) && !m.is_acyl_c(b.0));
        if z.len() > 1 || z.iter().any(|&b| !m.is_c(b) && !m.is_ring_n(b)) || [c, x, y].iter().any(|&a| m.atoms[a].iso.is_some()) {
            continue;
        }
        if cation(x) && m.plain_n(y) && m.hydrazine_partner(y).is_none() && m.others(y, c).iter().all(|b| b.1 == 1 && m.is_c(b.0) && !m.is_acyl_c(b.0)) && !m.ez.contains_key(&crate::mol::key(c, x)) {
            let mut g = group(s(CATION, "imidamidium", "carboximidamidium", ""), Some(c), z, vec![c, x, y]);
            // 電荷はどちらの窒素にも書ける (共鳴): 置換基の多いほうを N に
            let (a, b) = if m.adj[x].len() > m.adj[y].len() { (x, y) } else { (y, x) };
            g.tags = vec![(a, "N"), (b, "N'")];
            out.push(g);
        } else if m.el(x) == "O" && m.adj[x].len() == 1 && cation(y) {
            let mut g = group(s(CATION, "amidium", "carboxamidium", ""), Some(c), z, vec![c, x, y]);
            g.tags = vec![(y, "N")];
            out.push(g);
        }
    }
    for n in 0..m.atoms.len() {
        if m.el(n) != "N" || m.atoms[n].q != 1 || m.adj[n].len() != 2 || m.in_ring(n) || m.atoms[n].iso.is_some() {
            continue;
        }
        let Some(t) = m.adj[n].iter().find(|x| x.1 == 3).map(|x| x.0) else { continue };
        let Some(b) = m.adj[n].iter().find(|x| x.1 == 1).map(|x| x.0) else { continue };
        if m.atoms[t].iso.is_some() || m.atoms[b].iso.is_some() {
            continue;
        }
        if m.el(t) == "N" && m.adj[t].len() == 1 && m.is_c(b) && !m.is_acyl_c(b) {
            // `benzenediazonium` (P-73.2.2.3)
            out.push(group(s(CATION, "", "", "diazonium"), None, vec![b], vec![n, t]));
        } else if m.is_c(t) && m.atoms[t].q == 0 && m.el(b) == "O" && m.atoms[b].q == -1 && m.adj[b].len() == 1 {
            // `benzonitrile oxide` (P-66.5.4.1)
            let z: Vec<usize> = m.others(t, n).iter().map(|x| x.0).collect();
            if z.iter().all(|&a| m.is_c(a) && !m.is_acyl_c(a)) {
                out.push(group(Suffix { rank: CATION - 1, term: "nitrile", add: "carbonitrile", tail: "oxide", ..Suffix::default() }, Some(t), z, vec![t, n, b]));
            }
        }
    }
    // `N,N-dimethylmethanamine N-oxide` (P-62.5): 1 つだけのとき
    let oxides: Vec<(usize, usize)> = (0..m.atoms.len())
        .filter(|&n| m.el(n) == "N" && m.atoms[n].q == 1 && !m.in_ring(n) && m.atoms[n].iso.is_none())
        .filter_map(|n| Some((n, m.adj[n].iter().find(|x| x.1 == 1 && m.el(x.0) == "O" && m.atoms[x.0].q == -1 && m.adj[x.0].len() == 1 && m.atoms[x.0].iso.is_none())?.0)))
        .collect();
    if let [(n, o)] = oxides[..] {
        let rest = m.others(n, o);
        if !rest.is_empty() && rest.iter().all(|x| x.1 == 1 && m.is_c(x.0) && !m.is_acyl_c(x.0)) {
            let mut g = group(Suffix { rank: CATION - 1, on: "amine", tail: "N-oxide", ..Suffix::default() }, None, rest.iter().map(|x| x.0).collect(), vec![n, o]);
            g.tags = vec![(n, "N")];
            out.push(g);
        }
        // ニトロン `N-methylethanimine N-oxide`
        if let Some(&(c, _)) = rest.iter().find(|x| x.1 == 2 && m.is_c(x.0)) {
            let plain = |a: usize, from: usize| m.others(a, from).iter().all(|x| x.0 == o || m.is_c(x.0) && x.1 == 1);
            if m.atoms[c].q == 0 && plain(c, n) && plain(n, c) && m.others(n, c).iter().all(|x| x.0 == o || !m.is_acyl_c(x.0)) {
                let mut g = group(Suffix { rank: CATION - 1, on: "imine", tail: "N-oxide", ..Suffix::default() }, None, vec![c], vec![n, o]);
                g.tags = vec![(n, "N")];
                g.ez = m.ez.get(&crate::mol::key(c, n)).copied();
                out.push(g);
            }
        }
    }
    out
}

/// S, P のイリデンが付いたアミド: `N-[dimethyl(oxo)-lambda6-sulfanylidene]benzamide`,
/// `N-(triphenyl-lambda5-phosphanylidene)acetamide`。
pub fn ylidene_amides(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    for n in 0..m.atoms.len() {
        if !m.ylidene_n(n) {
            continue;
        }
        let c = m.adj[n].iter().find(|x| x.1 == 1).unwrap().0;
        let lone = |b: &(usize, u8)| b.1 == 2 && m.el(b.0) == "O" && m.adj[b.0].len() == 1 && m.atoms[b.0].q == 0;
        let o = m.others(c, n);
        let ox: Vec<usize> = o.iter().filter(|x| lone(x)).map(|x| x.0).collect();
        let z: Vec<usize> = o.iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
        if m.in_ring(c) || ox.len() + z.len() != o.len() || m.atoms[c].rs.is_some() || z.iter().any(|&b| !m.is_c(b) && !m.is_ring_n(b)) {
            continue;
        }
        let mut core = vec![c, n];
        core.extend(&ox);
        let mut g = match (m.el(c), ox.len(), z.len()) {
            ("C", 1, 0 | 1) => group(s(AMIDE, "amide", "carboxamide", ""), Some(c), z, core),
            ("S", 2, 1) if !m.is_acyl_c(z[0]) => group(s(AMIDE + 5, "", "sulfonamide", ""), None, z, core),
            _ => continue,
        };
        g.tags = vec![(n, "N")];
        out.push(g);
    }
    out
}

/// `methaneperoxolate`, `methane(dithioperoxolate)` (P-72.2.2.2.2)。
pub fn peroxolates(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    for a in (0..m.atoms.len()).filter(|&a| m.adj[a].len() == 1 && m.adj[a][0].1 == 1 && (m.atoms[a].h, m.atoms[a].q) == (0, -1)) {
        let o = m.adj[a][0].0;
        let (k, word) = match (m.el(o), m.el(a)) {
            ("O", "O") => (3, "peroxolate"),
            ("S", "O") => (4, "(SO-thioperoxolate)"),
            ("O", "S") => (4, "(OS-thioperoxolate)"),
            ("S", "S") => (4, "dithioperoxolate"),
            _ => continue,
        };
        if let (&[(z, 1)], 0) = (&m.others(o, a)[..], m.atoms[o].q) {
            if m.is_c(z) && m.atoms[z].q == 0 && !m.is_acyl_c(z) && [a, o].iter().all(|&x| m.atoms[x].iso.is_none()) {
                out.push(group(s(ANION_OTHER + k, "", "", word), None, vec![z], vec![a, o]));
            }
        }
    }
    out
}

/// `benzoyl cyanide` (P-65.5.2.1), `benzenecarbohydrazonic acid` (P-65.1.3.2)。
pub fn acyl_extras(m: &Mol) -> Vec<Group> {
    let mut out = Vec::new();
    // `2-phenylpropane-2-peroxol` (P-63.4)、`methane-SO-thioperoxol`, `ethanedithioperoxol` (P-63.4.2.1)
    for a in (0..m.atoms.len()).filter(|&a| m.adj[a].len() == 1 && m.adj[a][0].1 == 1 && m.atoms[a].h == 1 && m.atoms[a].q == 0) {
        let o = m.adj[a][0].0;
        let (k, word) = match (m.el(o), m.el(a)) {
            ("O", "O") => (5, "peroxol"),
            _ if !m.ylium => continue,
            ("S", "O") => (6, "SO-thioperoxol"),
            ("Se", "O") => (7, "SeO-selenoperoxol"),
            ("O", "S") => (8, "OS-thioperoxol"),
            ("S", "S") => (9, "dithioperoxol"),
            _ => continue,
        };
        if let (&[(z, 1)], 0) = (&m.others(o, a)[..], m.atoms[o].q) {
            if m.is_c(z) && m.atoms[z].q == 0 && !m.is_acyl_c(z) && [a, o].iter().all(|&x| m.atoms[x].iso.is_none()) {
                out.push(group(s(THIOL + k, "", "", word), None, vec![z], vec![a, o]));
            }
        }
    }
    for c in 0..m.atoms.len() {
        let Some(Acyl { x, y, z }) = m.acyl(c) else { continue };
        if [c, x].iter().any(|&a| m.atoms[a].iso.is_some()) {
            continue;
        }
        if m.el(x) == "O" && m.adj[x].len() == 1 && y.is_empty() && z.len() == 2 && z.iter().all(|&b| m.is_c(b)) {
            let cn: Vec<usize> = z.iter().copied().filter(|&b| m.is_cyano(b)).collect();
            let [k] = cn[..] else { continue };
            let n = m.others(k, c)[0].0;
            if m.atoms[k].iso.is_none() && m.atoms[n].iso.is_none() {
                let rest = z.iter().copied().filter(|&b| b != k).collect();
                out.push(group(Suffix { rank: HALIDE + 1, term: "oyl", add: "carbonyl", tail: "cyanide", ..Suffix::default() }, Some(c), rest, vec![c, x, k, n]));
            }
        }
        // `hexaneselenal`, `benzenecarboselenaldehyde`
        if matches!(m.el(x), "Se" | "Te") && m.adj[x].len() == 1 && m.atoms[x].q == 0 && y.is_empty() && z.iter().all(|&b| m.is_c(b) || m.ylium && m.is_ring_n(b)) && z.len() == 1 {
            let suf = if m.el(x) == "Se" { s(ALDEHYDE + 2, "selenal", "carboselenaldehyde", "") } else { s(ALDEHYDE + 3, "tellural", "carbotelluraldehyde", "") };
            out.push(group(suf, Some(c), z, vec![c, x]));
            continue;
        }
        if let (&[o], true) = (&y[..], z.len() <= 1 && z.iter().all(|&b| m.is_c(b)) && m.plain_n(x)) {
            let Some(n2) = m.hydrazine_partner(x) else { continue };
            // `ethyl propanehydrazonate`
            if let (&[(r, 1)], "O", 0, 1) = (&m.others(o, c)[..], m.el(o), m.atoms[o].q, m.adj[n2].len()) {
                if m.is_c(r) && !m.is_acyl_c(r) && [o, n2].iter().all(|&a| m.atoms[a].iso.is_none()) {
                    let mut g = group(s(ESTER + 6, "hydrazonate", "carbohydrazonate", ""), Some(c), z, vec![c, x, o, n2]);
                    g.ez = m.ez.get(&crate::mol::key(c, x)).copied();
                    g.esters.push((o, r, ""));
                    out.push(g);
                }
                continue;
            }
            if m.el(o) == "O" && m.adj[o].len() == 1 && m.atoms[o].h == 1 && m.atoms[n2].iso.is_none() {
                let mut g = group(s(ACID + 6, "hydrazonic acid", "carbohydrazonic acid", ""), Some(c), z, vec![c, x, o, n2]);
                g.tags = vec![(n2, "N")];
                g.ez = m.ez.get(&crate::mol::key(c, x)).copied();
                out.push(g);
            }
        }
    }
    out
}

fn amine(m: &Mol, n: usize, out: &mut Vec<Group>) {
    amine_at(m, n, 0, out);
}

pub(crate) fn amine_at(m: &Mol, n: usize, q: i32, out: &mut Vec<Group>) {
    if m.in_ring(n) || i32::from(m.atoms[n].q) != q || m.adj[n].iter().any(|x| x.1 != 1) || m.adj[n].is_empty() {
        return;
    }
    if m.hydrazine_partner(n).is_some() {
        return;
    }
    let mut anchors = Vec::new();
    for &(b, _) in &m.adj[n] {
        match m.el(b) {
            "C" if m.is_acyl_c(b) => return,
            "C" => anchors.push(b),
            "N" if m.in_ring(b) && m.atoms[b].q == 0 => anchors.push(b),
            "S" | "Se" | "P" if m.adj[b].iter().any(|x| x.1 == 2) => return,
            _ => {}
        }
    }
    if anchors.is_empty() {
        return;
    }
    let suf = match q {
        0 => s(AMINE, "", "", "amine"),
        -1 => s(ANION_HYDRIDE + 21, "", "", "aminide"),
        _ => s(CATION, "", "", "aminium"),
    };
    let mut g = group(suf, None, anchors, vec![n]);
    g.tags = vec![(n, "N")];
    out.push(g);
}
