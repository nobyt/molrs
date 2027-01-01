//! 3 文字略号のペプチドの簡略表記 (`Boc-Leu-D-Phe(4-Cl)-Cys(1)-OMe`, `cyclo[Ala-D-Leu-N(Me)Val]`,
//! `Cbz-Val-Asp(OMe)-CH2F`, `H-Asp(1)-...-Lys(1)-NH2.TFA`) を系統名を経ずに構造にする。
//!
//! 残基・基を SMILES の断片で持ち、つないだ文字列を小さな読み手で `Component` にする。立体は空間配置で書くので
//! CIP の順位 (Cys の R など) に左右されない。`(1)` は同じ番号どうしの環 (またはジスルフィド・イソペプチド) の結合。
//! 知らない記号が 1 つでもあれば `None` (ほかの読み方に任せる)。

use crate::structure::{self, Bond, BondOrder, Component, StereoDescriptor, StereoMode, Structure};
use crate::{DialectSet, ParseResult};

/// `X(...)` の最初の括弧を外す: `Ph(4-Cl)` → (`Ph`, `4-Cl`)
fn call(s: &str) -> Option<(&str, &str)> {
    let open = s.find('(')?;
    let body = s.strip_suffix(')')?;
    (matching(s, open)? == body.len()).then(|| (&s[..open], &body[open + 1..]))
}

/// `open` の括弧に対応する閉じ括弧
pub(crate) fn matching(s: &str, open: usize) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s.char_indices().skip_while(|x| x.0 < open) {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// 括弧の外の `sep` で分ける
pub(crate) fn split_top(s: &str, sep: char) -> Vec<&str> {
    let (mut out, mut depth, mut st) = (Vec::new(), 0i32, 0);
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            c if c == sep && depth == 0 => {
                out.push(&s[st..i]);
                st = i + c.len_utf8();
            }
            _ => {}
        }
    }
    out.push(&s[st..]);
    out
}

/// 組み立て中の状態: 断片ごとに環の番号を付け替える
#[derive(Default)]
pub(crate) struct Ctx {
    pub(crate) next: usize,
}

const PHENYL: &str = "C1=C{2}C{3}=C{4}C{5}=C{6}1";

/// 名前の環の番号 `(1)` に対応する、断片の番号と重ならない番号
fn link(k: &str) -> Option<String> {
    let n: usize = k.strip_prefix('x').unwrap_or(k).parse().ok().filter(|n| (1..=99).contains(n))?;
    Some(format!("%{};", 100_000 + n))
}

impl Ctx {
    /// 断片の環の番号 (1 桁) を通し番号に
    pub(crate) fn fresh(&mut self, smi: &str) -> String {
        let mut map: Vec<(char, usize)> = Vec::new();
        let mut out = String::new();
        let (mut bracket, mut mark, mut long) = (false, false, false);
        for c in smi.chars() {
            match c {
                '[' => bracket = true,
                ']' => bracket = false,
                '{' | '<' => mark = true,
                '}' | '>' => mark = false,
                '%' => long = true,
                ';' => long = false,
                _ => {}
            }
            if c.is_ascii_digit() && !bracket && !mark && !long {
                let id = match map.iter().find(|m| m.0 == c) {
                    Some(m) => m.1,
                    None => {
                        self.next += 1;
                        map.push((c, self.next));
                        self.next
                    }
                };
                out.push_str(&format!("%{id};"));
            } else {
                out.push(c);
            }
        }
        out
    }

    /// 番号付きの置換基 `4-Cl`, `3,5-diMe`, `2-OH,4-OMe` を `{2}` などの場所に入れる
    fn ring(&mut self, tpl: &str, spec: &str) -> Option<String> {
        let mut t = self.fresh(tpl);
        // `3,4-diF,5-Cl` を位置の並びごとに
        let mut locs: Vec<&str> = Vec::new();
        for part in split_top(spec, ',') {
            match part.split_once('-') {
                None => locs.push(part),
                Some((l, g)) => {
                    locs.push(l);
                    let g = match locs.len() {
                        1 => g,
                        2 => g.strip_prefix("di")?,
                        3 => g.strip_prefix("tri")?,
                        4 => g.strip_prefix("tetra")?,
                        5 => g.strip_prefix("penta")?,
                        _ => return None,
                    };
                    for l in locs.drain(..) {
                        let mark = format!("{{{l}}}");
                        if !t.contains(&mark) {
                            return None;
                        }
                        let s = self.group(g)?;
                        t = t.replacen(&mark, &format!("({s})"), 1);
                    }
                }
            }
        }
        locs.is_empty().then_some(t)
    }

    /// 1 価の基 (最初の原子で付く)
    pub(crate) fn group(&mut self, g: &str) -> Option<String> {
        const G: &[(&str, &str)] = &[
            ("Me", "C"), ("Et", "CC"), ("Pr", "CCC"), ("Bu", "CCCC"), ("iPr", "C(C)C"), ("iBu", "CC(C)C"), ("sBu", "C(C)CC"), ("tBu", "C(C)(C)C"),
            ("pentyl", "CCCCC"), ("hexyl", "CCCCCC"), ("heptyl", "CCCCCCC"), ("octyl", "CCCCCCCC"), ("nonyl", "CCCCCCCCC"), ("decyl", "CCCCCCCCCC"),
            ("isoamyl", "CCC(C)C"), ("isopentyl", "CCC(C)C"), ("neopentyl", "CC(C)(C)C"), ("isohexyl", "CCCC(C)C"), ("isoheptyl", "CCCCC(C)C"), ("isooctyl", "CCCCCC(C)C"),
            ("cPr", "C1CC1"), ("cBu", "C1CCC1"), ("cPent", "C1CCCC1"), ("cHex", "C1CCCCC1"), ("cHept", "C1CCCCCC1"),
            ("allyl", "CC=C"), ("All", "CC=C"), ("vinyl", "C=C"), ("ethynyl", "C#C"), ("propargyl", "CC#C"), ("prop-2-ynyl", "CC#C"),
            ("Ph", PHENYL), ("Bn", "CC1=C{2}C{3}=C{4}C{5}=C{6}1"), ("Bzl", "CC1=C{2}C{3}=C{4}C{5}=C{6}1"),
            ("Mob", "CC1=CC=C(OC)C=C1"), ("Mbzl", "CC1=CC=C(C)C=C1"), ("Trt", "C(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1"), ("Mtt", "C(C1=CC=C(C)C=C1)(C1=CC=CC=C1)C1=CC=CC=C1"), ("Bzh", "C(C1=CC=CC=C1)C1=CC=CC=C1"),
            ("Fm", "CC1C2=CC=CC=C2C2=CC=CC=C12"), ("furfuryl", "CC1=CC=CO1"), ("phenethyl", "CCC1=CC=CC=C1"),
            // アシル
            ("Ac", "C(=O)C"), ("For", "C=O"), ("Bz", "C(=O)C1=C{2}C{3}=C{4}C{5}=C{6}1"), ("Tfa", "C(=O)C(F)(F)F"), ("Suc", "C(=O)CCC(=O)O"), ("MeOSuc", "C(=O)CCC(=O)OC"), ("MeOAc", "C(=O)COC"), ("PhAc", "C(=O)CC1=CC=CC=C1"), ("HOAc", "C(=O)CO"), ("Glutaryl", "C(=O)CCCC(=O)O"), ("Mal", "C(=O)CC(=O)O"), ("HOCO", "C(=O)O"), ("H2NCO", "C(=O)N"),
            ("propionyl", "C(=O)CC"), ("propanoyl", "C(=O)CC"), ("butanoyl", "C(=O)CCC"), ("butyryl", "C(=O)CCC"), ("pentanoyl", "C(=O)CCCC"), ("hexanoyl", "C(=O)CCCCC"), ("heptanoyl", "C(=O)CCCCCC"),
            ("octanoyl", "C(=O)CCCCCCC"), ("nonanoyl", "C(=O)CCCCCCCC"), ("decanoyl", "C(=O)CCCCCCCCC"), ("undecanoyl", "C(=O)CCCCCCCCCC"), ("lauroyl", "C(=O)CCCCCCCCCCC"), ("dodecanoyl", "C(=O)CCCCCCCCCCC"),
            ("tridecanoyl", "C(=O)CCCCCCCCCCCC"), ("myristoyl", "C(=O)CCCCCCCCCCCCC"), ("tetradecanoyl", "C(=O)CCCCCCCCCCCCC"), ("pentadecanoyl", "C(=O)CCCCCCCCCCCCCC"), ("palmitoyl", "C(=O)CCCCCCCCCCCCCCC"),
            ("hexadecanoyl", "C(=O)CCCCCCCCCCCCCCC"), ("stearoyl", "C(=O)CCCCCCCCCCCCCCCCC"), ("isobutyryl", "C(=O)C(C)C"), ("isovaleryl", "C(=O)CC(C)C"), ("pivaloyl", "C(=O)C(C)(C)C"), ("acryloyl", "C(=O)C=C"), ("propioloyl", "C(=O)C#C"),
            ("hydrocinnamoyl", "C(=O)CCC1=CC=CC=C1"), ("benzylcarbonyl", "C(=O)CC1=CC=CC=C1"), ("cyclohexylcarbonyl", "C(=O)C1CCCCC1"), ("cyclohexanecarbonyl", "C(=O)C1CCCCC1"), ("cyclopropanecarbonyl", "C(=O)C1CC1"),
            ("nicotinoyl", "C(=O)C1=CC=CN=C1"), ("isonicotinoyl", "C(=O)C1=CC=NC=C1"), ("picolinoyl", "C(=O)C1=CC=CC=N1"), ("pyrazinoyl", "C(=O)C1=CN=CC=N1"), ("salicyloyl", "C(=O)C1=CC=CC=C1O"),
            ("fur-2-oyl", "C(=O)C1=CC=CO1"), ("fur-3-oyl", "C(=O)C1=COC=C1"), ("then-2-oyl", "C(=O)C1=CC=CS1"), ("then-3-oyl", "C(=O)C1=CSC=C1"), ("1-naphthoyl", "C(=O)C1=CC=CC2=CC=CC=C12"), ("2-naphthoyl", "C(=O)C1=CC2=CC=CC=C2C=C1"),
            ("indole-2-carbonyl", "C(=O)C1=CC2=CC=CC=C2N1"), ("indole-3-carbonyl", "C(=O)C1=CNC2=CC=CC=C12"), ("quinoline-2-carbonyl", "C(=O)C1=CC=C2C=CC=CC2=N1"), ("morpholinocarbonyl", "C(=O)N1CCOCC1"), ("piperidinocarbonyl", "C(=O)N1CCCCC1"),
            ("morpholine-4-carbonyl", "C(=O)N1CCOCC1"), ("azepane-1-carbonyl", "C(=O)N1CCCCCC1"), ("1,2,3-thiadiazole-4-carbonyl", "C(=O)C1=CSN=N1"),
            ("Boc", "C(=O)OC(C)(C)C"), ("BOC", "C(=O)OC(C)(C)C"), ("Z", "C(=O)OCC1=C{2}C{3}=C{4}C{5}=C{6}1"), ("Cbz", "C(=O)OCC1=C{2}C{3}=C{4}C{5}=C{6}1"), ("Fmoc", "C(=O)OCC1C2=CC=CC=C2C2=CC=CC=C12"),
            ("Alloc", "C(=O)OCC=C"), ("Aloc", "C(=O)OCC=C"), ("Troc", "C(=O)OCC(Cl)(Cl)Cl"), ("Teoc", "C(=O)OCC[Si](C)(C)C"), ("Adoc", "C(=O)OC12CC3CC(CC(C3)C1)C2"),
            // スルホニル・リン酸
            ("Mes", "S(=O)(=O)C"), ("Tos", "S(=O)(=O)C1=CC=C(C)C=C1"), ("Ts", "S(=O)(=O)C1=CC=C(C)C=C1"), ("Bes", "S(=O)(=O)C1=C{2}C{3}=C{4}C{5}=C{6}1"), ("Nos", "S(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"), ("pNos", "S(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"),
            ("oNos", "S(=O)(=O)C1=CC=CC=C1[N+](=O)[O-]"), ("Dan", "S(=O)(=O)C1=CC=CC2=C1C=CC=C2N(C)C"), ("Me2NSO2", "S(=O)(=O)N(C)C"), ("SO2NMe2", "S(=O)(=O)N(C)C"), ("SO2Me", "S(=O)(=O)C"), ("SO2Et", "S(=O)(=O)CC"), ("SO2Ph", "S(=O)(=O)C1=CC=CC=C1"), ("SO2NH2", "S(=O)(=O)N"),
            ("PrSO2", "S(=O)(=O)CCC"), ("EtSO2", "S(=O)(=O)CC"), ("BuSO2", "S(=O)(=O)CCCC"), ("BnSO2", "S(=O)(=O)CC1=C{2}C{3}=C{4}C{5}=C{6}1"), ("iPrSO2", "S(=O)(=O)C(C)C"), ("naphth-2-ylsulfonyl", "S(=O)(=O)C1=CC2=CC=CC=C2C=C1"), ("naphth-1-ylsulfonyl", "S(=O)(=O)C1=CC=CC2=CC=CC=C12"),
            ("Pbf", "S(=O)(=O)C1=C(C)C(C)=C2OC(C)(C)CC2=C1C"), ("Pmc", "S(=O)(=O)C1=C(C)C(C)=C2OC(C)(C)CCC2=C1C"), ("Mts", "S(=O)(=O)C1=C(C)C=C(C)C=C1C"), ("Mtr", "S(=O)(=O)C1=C(C)C(C)=C(OC)C=C1C"),
            ("SO3H", "S(=O)(=O)O"), ("PO3H2", "P(=O)(O)O"), ("P", "P(=O)(O)O"), ("PO3Et2", "P(=O)(OCC)OCC"), ("PO3Me2", "P(=O)(OC)OC"), ("PO3Bn2", "P(=O)(OCC1=CC=CC=C1)OCC1=CC=CC=C1"),
            // 原子・小さな基
            ("F", "F"), ("Cl", "Cl"), ("Br", "Br"), ("I", "I"), ("OH", "O"), ("SH", "S"), ("NH2", "N"), ("NO2", "[N+](=O)[O-]"), ("CN", "C#N"), ("N3", "N=[N+]=[N-]"), ("CF3", "C(F)(F)F"), ("CHF2", "C(F)F"), ("CH2F", "CF"), ("CH2Cl", "CCl"), ("CH2Br", "CBr"), ("CCl3", "C(Cl)(Cl)Cl"),
            ("CO2H", "C(=O)O"), ("COOH", "C(=O)O"), ("CONH2", "C(=O)N"), ("CHN2", "C=[N+]=[N-]"), ("NHNH2", "NN"), ("NMe2", "N(C)C"), ("NEt2", "N(CC)CC"), ("NHOH", "NO"), ("NCO", "N=C=O"), ("NCS", "N=C=S"),
            ("Acm", "CNC(=O)C"), ("Acn", "CC#N"), ("AcCl", "C(=O)CCl"), ("ClAc", "C(=O)CCl"), ("BrAc", "C(=O)CBr"), ("IAc", "C(=O)CI"), ("AcOH", "CC(=O)O"), ("AcNH2", "CC(=O)N"), ("Mom", "COC"), ("Bom", "COCC1=CC=CC=C1"), ("Thp", "C1CCCCO1"),
            ("TMS", "[Si](C)(C)C"), ("TBDMS", "[Si](C)(C)C(C)(C)C"), ("TBS", "[Si](C)(C)C(C)(C)C"), ("TES", "[Si](CC)(CC)CC"), ("TIPS", "[Si](C(C)C)(C(C)C)C(C)C"), ("TBDPS", "[Si](C1=CC=CC=C1)(C1=CC=CC=C1)C(C)(C)C"),
            ("EtO2H", "CC(=O)O"), ("HOCOCH2", "CC(=O)O"), ("CO2Me", "C(=O)OC"), ("CO2Et", "C(=O)OCC"), ("carboxy", "C(=O)O"), ("CONMe2", "C(=O)N(C)C"), ("Me2NCO", "C(=O)N(C)C"), ("PhNHCO", "C(=O)NC1=CC=CC=C1"), ("Tf", "S(=O)(=O)C(F)(F)F"),
            ("oleoyl", "C(=O)CCCCCCC[C:Z]=CCCCCCCCC"), ("cinnamoyl(E)", "C(=O)[C:E]=CC1=CC=CC=C1"), ("biotinyl", "C(=O)CCCC[C@H]1[C@@H]2[C@H](CS1)NC(=O)N2"), ("Ad", "C1C2CC3CC(C2)CC1C3"),
            ("morpholino", "N1CCOCC1"), ("piperidino", "N1CCCCC1"), ("pyrrolidino", "N1CCCC1"), ("piperazino", "N1CCNCC1"), ("4-piperidyl", "C1CCNCC1"), ("3-piperidyl", "C1CCCNC1"), ("tetrahydropyran-4-yl", "C1CCOCC1"), ("indan-2-yl", "C1CC2=CC=CC=C2C1"),
            ("(S)-2-oxopyrrolidin-3-yl", "[C:S]1CCNC1=O"), ("(R)-2-oxopyrrolidin-3-yl", "[C:R]1CCNC1=O"), ("2-oxopyrrolidin-3-yl", "C1CCNC1=O"), ("naphth-1-oyl", "C(=O)C1=CC=CC2=CC=CC=C12"), ("naphth-2-oyl", "C(=O)C1=CC2=CC=CC=C2C=C1"),
            ("1,3-benzodioxol-5-ylmethyl", "CC1=CC2=C(OCO2)C=C1"), ("ureido", "NC(=O)N"),
            ("coumaroyl", "C(=O)[C:E]=CC1=C{2}C{3}=C(O)C{5}=C{6}1"), ("cinnamoyl", "C(=O)[C:E]=CC1=C{2}C{3}=C{4}C{5}=C{6}1"), ("diphospho", "P(=O)(O)OP(=O)(O)O"), ("triphospho", "P(=O)(O)OP(=O)(O)OP(=O)(O)O"),
            ("HO", "O"), ("H2N", "N"), ("Me2N", "N(C)C"), ("H2NNH", "NN"), ("HOEt", "CCO"), ("H2NEt", "CCN"), ("HOSO2", "S(=O)(=O)O"), ("Cl3CC(NH)", "C(=N)C(Cl)(Cl)Cl"), ("TAcNH", "NC(=S)C"),
            ("DMT", "C(C1=CC=CC=C1)(C1=CC=C(OC)C=C1)C1=CC=C(OC)C=C1"), ("MMT", "C(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=C(OC)C=C1"), ("levulinoyl", "C(=O)CCC(=O)C"), ("galloyl", "C(=O)C1=CC(O)=C(O)C(O)=C1"), ("N(iPr)2P(OCH2CH2CN)", "P(N(C(C)C)C(C)C)OCCC#N"),
            ("TrocNH", "NC(=O)OCC(Cl)(Cl)Cl"), ("TfaNH", "NC(=O)C(F)(F)F"), ("CbzNH", "NC(=O)OCC1=CC=CC=C1"), ("BocNH", "NC(=O)OC(C)(C)C"), ("BzNH", "NC(=O)C1=CC=CC=C1"), ("AcNH", "NC(=O)C"), ("ClAcNH", "NC(=O)CCl"), ("isobutyryl", "C(=O)C(C)C"),
            ("C(=NH)CCl3", "C(=N)C(Cl)(Cl)Cl"), ("C(NH)CCl3", "C(=N)C(Cl)(Cl)Cl"), ("tetradecyl", "CCCCCCCCCCCCCC"), ("dodecyl", "CCCCCCCCCCCC"), ("hexadecyl", "CCCCCCCCCCCCCCCC"), ("octadecyl", "CCCCCCCCCCCCCCCCCC"), ("undecyl", "CCCCCCCCCCC"),
            ("MeOEt", "CCOC"), ("CH2CH2CN", "CCC#N"),
            ("amidino", "C(=N)N"), ("guanidino", "NC(=N)N"), ("SMe", "SC"), ("CH(NH2)2", "C(N)N"), ("Dnp", "C1=CC=C([N+](=O)[O-])C=C1[N+](=O)[O-]"),
            // C 末端のアミド・エステル
            ("pNA", "NC1=CC=C([N+](=O)[O-])C=C1"), ("AMC", "NC1=CC=C2C(C)=CC(=O)OC2=C1"), ("AFC", "NC1=CC=C2C(C(F)(F)F)=CC(=O)OC2=C1"), ("bNA", "NC1=CC2=CC=CC=C2C=C1"), ("MNA", "NC1=CC(OC)=C2C=CC=CC2=C1"), ("4MbNA", "NC1=CC(OC)=C2C=CC=CC2=C1"),
            ("OSu", "ON1C(=O)CCC1=O"), ("OBt", "ON1N=NC2=CC=CC=C12"), ("OPfp", "OC1=C(F)C(F)=C(F)C(F)=C1F"), ("ONp", "OC1=CC=C([N+](=O)[O-])C=C1"), ("OBzl", "OCC1=CC=CC=C1"), ("OFm", "OCC1C2=CC=CC=C2C2=CC=CC=C12"),
            ("piperidide", "N1CCCCC1"), ("piperazide", "N1CCNCC1"), ("morpholide", "N1CCOCC1"), ("pyrrolidide", "N1CCCC1"), ("azetidide", "N1CCC1"), ("azepanide", "N1CCCCCC1"), ("thiomorpholide", "N1CCSCC1"),
            // 複素環
            ("naphth-1-yl", "C1=CC=CC2=CC=CC=C12"), ("naphth-2-yl", "C1=CC2=CC=CC=C2C=C1"), ("pyrid-2-yl", "C1=CC=CC=N1"), ("pyrid-3-yl", "C1=CC=CN=C1"), ("pyrid-4-yl", "C1=CC=NC=C1"), ("fur-2-yl", "C1=C{3}C{4}=C{5}O1"), ("fur-3-yl", "C1=COC=C1"),
            ("thien-2-yl", "C1=C{3}C{4}=C{5}S1"), ("thien-3-yl", "C1=CSC=C1"), ("thiazol-2-yl", "C1=NC=CS1"), ("thiazol-4-yl", "C1=CSC=N1"), ("thiazol-5-yl", "C1=CN=CS1"), ("benzothiazol-2-yl", "C1=NC2=CC=CC=C2S1"), ("benzoxazol-2-yl", "C1=NC2=CC=CC=C2O1"),
            ("indol-2-yl", "C1=CC2=CC=CC=C2N1"), ("indol-3-yl", "C1=CNC2=CC=CC=C12"), ("benzothiophen-3-yl", "C1=CSC2=CC=CC=C12"), ("benzothiophen-2-yl", "C1=CC2=CC=CC=C2S1"), ("1,3-benzodioxol-5-yl", "C1=CC2=C(OCO2)C=C1"), ("quinolin-2-yl", "C1=CC=C2C=CC=CC2=N1"),
            ("thien-2-ylmethyl", "CC1=CC=CS1"), ("thien-3-ylmethyl", "CC1=CSC=C1"), ("pyrid-2-ylmethyl", "CC1=CC=CC=N1"), ("pyrid-3-ylmethyl", "CC1=CC=CN=C1"), ("pyrid-4-ylmethyl", "CC1=CC=NC=C1"), ("naphth-1-ylmethyl", "CC1=CC=CC2=CC=CC=C12"), ("naphth-2-ylmethyl", "CC1=CC2=CC=CC=C2C=C1"), ("fur-2-ylmethyl", "CC1=CC=CO1"),
        ];
        if let Some((_, s)) = G.iter().find(|x| x.0 == g) {
            return Some(clean(&self.fresh(s)));
        }
        // `Ph(4-Cl)`, `Bz(2-F)`, `Ac(1)`
        if let Some((base, spec)) = call(g) {
            if spec.bytes().all(|c| c.is_ascii_digit()) {
                let l = link(spec)?;
                return match base {
                    "Ac" => Some(format!("C(=O)C{l}")),
                    "For" => Some(format!("C{l}=O")),
                    "Suc" => Some(format!("C(=O)CCC{l}=O")),
                    "Pr" => Some(format!("CCC{l}")),
                    "Et" => Some(format!("CC{l}")),
                    _ => None,
                };
            }
            if let Some((_, s)) = G.iter().find(|x| x.0 == base && x.1.contains("{2}")) {
                return Some(clean(&self.ring(s, spec)?));
            }
            if base == "N" {
                return None;
            }
        }
        // `N(Me)Ph`, `N(Me)Bn`
        if let Some(cl) = g.strip_prefix("N(").and_then(|_| matching(g, 1)) {
            let (a, b) = (self.group(&g[2..cl])?, self.group(&g[cl + 1..])?);
            return Some(format!("N({a}){b}"));
        }
        // 組み合わせ: `OMe`, `NHBn(4-F)`, `MeNH2`, `EtPh`, `CH2CO2H`, `EtOCO`, `ClBn`
        if let Some(r) = g.strip_suffix("CO").filter(|r| r.starts_with('c') && !r.ends_with('O')) {
            return Some(format!("C(=O){}", self.group(r)?));
        }
        if let Some(r) = g.strip_suffix("OCO").filter(|r| !r.is_empty()) {
            return Some(format!("C(=O)O{}", self.group(r)?));
        }
        // 逆の並び: `BnNH`, `PhS` (糖の `(-2d)` に付く基)
        for (suf, s) in [("NH", "N"), ("S", "S")] {
            if let Some(r) = g.strip_suffix(suf).filter(|r| !r.is_empty() && !r.ends_with(['O', 'S', 'P', 'N']) && !r.starts_with(['O', 'S', 'N'])) {
                if let Some(x) = self.group(r) {
                    return Some(format!("{s}{x}"));
                }
            }
        }
        for (pre, s) in [("NH", "N"), ("CH2", "C"), ("CO", "C(=O)"), ("O", "O"), ("S", "S"), ("Me", "C"), ("Et", "CC"), ("Pr", "CCC"), ("Bu", "CCCC")] {
            // (`EtNH2`, `EtPh`, `EtOMe`: アルキルの先の基。`MeOSuc`, `MeNHEt` のような逆の並びは表のものだけ)
            let tail = |r: &str| ["NH2", "OH", "SH", "TMS", "Ph", "cHex", "cPr", "cPent", "NMe2", "CO2H", "CN", "CF3"].iter().any(|x| r.starts_with(x)) || pre != "Me" && matches!(r, "OMe" | "OEt" | "SMe" | "NHMe");
            if let Some(r) = g.strip_prefix(pre).filter(|r| !r.is_empty() && (pre.starts_with(['O', 'S', 'N', 'C']) || tail(r))) {
                // (`SO2…`, `CO2…` は表のものだけ)
                if r.starts_with(|c: char| c.is_ascii_digit()) {
                    return None;
                }
                return Some(format!("{s}{}", self.group(r)?));
            }
        }
        None
    }
}

/// 使わなかった `{2}` の印を消す
fn clean(s: &str) -> String {
    let mut out = String::new();
    let mut skip = false;
    for c in s.chars() {
        match c {
            '{' => skip = true,
            '}' => skip = false,
            _ if !skip => out.push(c),
            _ => {}
        }
    }
    out
}

/// 残基の型。`~` は N の置換基の場所、`*` は側鎖の基の場所、`{n}` は環の位置。
/// `<1>`/`<2>` は α 炭素 (L のとき `[C@@H]`/`[C@H]`)、`<3>`/`<4>` はほかの中心、`<5>`/`<6>` は H のない α 炭素。
/// 最後は必ず `C(=O)`。
const RESIDUES: &[(&str, &str)] = &[
    ("Gly", "N~C~C(=O)"),
    ("Ala", "N~<1>(C*)C(=O)"),
    ("Arg", "N~<1>(CCCNC(=N*)N)C(=O)"),
    ("Asn", "N~<1>(CC(=O)N*)C(=O)"),
    ("Asp", "N~<1>(CC(=O)*O)C(=O)"),
    ("Cys", "N~<1>(CS*)C(=O)"),
    ("Gln", "N~<1>(CCC(=O)N*)C(=O)"),
    ("Glu", "N~<1>(CCC(=O)*O)C(=O)"),
    ("His", "N~<1>(CC1=C{5}N{1}C{2}=N1)C(=O)"),
    ("Ile", "N~<1>(<3>(C)CC)C(=O)"),
    ("Leu", "N~<1>(CC(C)C)C(=O)"),
    ("Lys", "N~<1>(CCCCN*)C(=O)"),
    ("Met", "N~<1>(CCSC)C(=O)"),
    ("Phe", "N~<1>(CC1=C{2}C{3}=C{4}C{5}=C{6}1)C(=O)"),
    ("Pro", "N1~CC{4}C{3}<2>1C(=O)"),
    ("Ser", "N~<1>(CO*)C(=O)"),
    ("Thr", "N~<1>(<3>(C)O*)C(=O)"),
    ("Trp", "N~<1>(CC1=C{2}N{1}C2=C1C{4}=C{5}C{6}=C{7}2)C(=O)"),
    ("Tyr", "N~<1>(CC1=C{2}C{3}=C(O*)C{5}=C{6}1)C(=O)"),
    ("Val", "N~<1>(C(C)C)C(=O)"),
    // 非標準の残基
    ("Abu", "N~<1>(CC*)C(=O)"),
    ("Nva", "N~<1>(CCC*)C(=O)"),
    ("Nle", "N~<1>(CCCC*)C(=O)"),
    ("Orn", "N~<1>(CCCN*)C(=O)"),
    ("Dab", "N~<1>(CCN*)C(=O)"),
    ("Dap", "N~<1>(CN*)C(=O)"),
    ("Dpr", "N~<1>(CN*)C(=O)"),
    ("Cit", "N~<1>(CCCNC(=O)N*)C(=O)"),
    ("hArg", "N~<1>(CCCCNC(=N*)N)C(=O)"),
    ("hCit", "N~<1>(CCCCNC(=O)N*)C(=O)"),
    ("hLeu", "N~<1>(CCC(C)C)C(=O)"),
    ("hLys", "N~<1>(CCCCCN*)C(=O)"),
    ("hSer", "N~<1>(CCO*)C(=O)"),
    ("Hse", "N~<1>(CCO*)C(=O)"),
    ("Hcy", "N~<1>(CCS*)C(=O)"),
    ("hCys", "N~<1>(CCS*)C(=O)"),
    ("hGln", "N~<1>(CCCC(=O)N*)C(=O)"),
    ("hPhe", "N~<1>(CCC1=C{2}C{3}=C{4}C{5}=C{6}1)C(=O)"),
    ("Hph", "N~<1>(CCC1=C{2}C{3}=C{4}C{5}=C{6}1)C(=O)"),
    ("hTyr", "N~<1>(CCC1=C{2}C{3}=C(O*)C{5}=C{6}1)C(=O)"),
    ("Aad", "N~<1>(CCCC(=O)*O)C(=O)"),
    ("Pen", "N~<1>(C(C)(C)S*)C(=O)"),
    ("Tle", "N~<1>(C(C)(C)C)C(=O)"),
    ("Cha", "N~<1>(CC1CCCCC1)C(=O)"),
    ("Chg", "N~<1>(C1CCCCC1)C(=O)"),
    ("Cpg", "N~<1>(C1CCCC1)C(=O)"),
    ("Phg", "N~<1>(C1=C{2}C{3}=C{4}C{5}=C{6}1)C(=O)"),
    ("1Nal", "N~<1>(CC1=CC=CC2=CC=CC=C12)C(=O)"),
    ("2Nal", "N~<1>(CC1=CC2=CC=CC=C2C=C1)C(=O)"),
    ("Nal", "N~<1>(CC1=CC2=CC=CC=C2C=C1)C(=O)"),
    ("2Thi", "N~<1>(CC1=CC=CS1)C(=O)"),
    ("3Thi", "N~<1>(CC1=CSC=C1)C(=O)"),
    ("2Pal", "N~<1>(CC1=CC=CC=N1)C(=O)"),
    ("3Pal", "N~<1>(CC1=CC=CN=C1)C(=O)"),
    ("4Pal", "N~<1>(CC1=CC=NC=C1)C(=O)"),
    ("Bip", "N~<1>(CC1=CC=C(C=C1)C1=C{2'}C{3'}=C{4'}C{5'}=C{6'}1)C(=O)"),
    ("Dip", "N~<1>(C(C1=CC=CC=C1)C1=CC=CC=C1)C(=O)"),
    ("Bpa", "N~<1>(CC1=CC=C(C=C1)C(=O)C1=CC=CC=C1)C(=O)"),
    ("Thz", "N1~CSC<2>1C(=O)"),
    ("Azi", "N1~C<2>1C(=O)"),
    ("Oic", "N1~<1>(C[C@@H]2CCCC[C@@H]21)C(=O)"),
    ("Nar", "N~<1>(CCNC(=N*)N)C(=O)"),
    ("Pra", "N~<1>(CC#C)C(=O)"),
    ("Asu", "N~<1>(CCCCCC(=O)*O)C(=O)"),
    ("Aib", "N~C(C)(C)C(=O)"),
    ("Iva", "N~<5>(C)(CC)C(=O)"),
    ("Dha", "N~C(=C)C(=O)"),
    ("Ac3c", "N~C1(CC1)C(=O)"),
    ("Ac4c", "N~C1(CCC1)C(=O)"),
    ("Ac5c", "N~C1(CCCC1)C(=O)"),
    ("Ac6c", "N~C1(CCCCC1)C(=O)"),
    ("Sar", "N~(C)CC(=O)"),
    ("Hyp", "N1~C<4>(O*)C<2>1C(=O)"),
    ("Pip", "N1~CCCC<2>1C(=O)"),
    ("Aze", "N1~CC<2>1C(=O)"),
    ("Tic", "N1~CC2=CC=CC=C2C<2>1C(=O)"),
    ("Pyr", "N1~C(=O)CC<2>1C(=O)"),
    ("Glp", "N1~C(=O)CC<2>1C(=O)"),
    ("pGlu", "N1~C(=O)CC<2>1C(=O)"),
    ("gGlu", "N~<2>(C(=O)*O)CCC(=O)"),
    ("bAsp", "N~<2>(C(=O)*O)CC(=O)"),
    ("bAla", "N~C{3}C{2}C(=O)"),
    ("βAla", "N~C{3}C{2}C(=O)"),
    ("gAbu", "N~C{4}C{3}C{2}C(=O)"),
    ("Sta", "N~<1>(CC(C)C)<3>(O*)CC(=O)"),
    ("2Abz", "N~C1=C{3}C{4}=C{5}C{6}=C1C(=O)"),
    ("3Abz", "N~C1=CC=CC(=C1)C(=O)"),
    ("4Abz", "N~C1=CC=C(C=C1)C(=O)"),
];

/// 側鎖の位置と配置まで決まった書き方の残基。`[C:R]` は CIP の記述子、`[C:Z]=` は二重結合の記述子。
const SPECIAL: &[(&str, &str)] = &[
    ("Arg(2,3-dehydro)", "N~[C:Z](=CCCNC(=N)N)C(=O)"),
    ("Abu(2,3-dehydro)", "N~[C:Z](=CC)C(=O)"),
    ("Phe(a,b-dehydro)", "N~C(=CC1=CC=CC=C1)C(=O)"),
    ("Dab(3S-OH)", "N~<1>([C:S](O)CN)C(=O)"),
    ("Dab(3R-OH)", "N~<1>([C:R](O)CN)C(=O)"),
    ("Asn(3S-OH)", "N~<1>([C:S](O)C(=O)N)C(=O)"),
    ("Asn(3R-OH)", "N~<1>([C:R](O)C(=O)N)C(=O)"),
    ("Leu(3R-OH)", "N~<1>([C:R](O)C(C)C)C(=O)"),
    ("Leu(3S-OH)", "N~<1>([C:S](O)C(C)C)C(=O)"),
    ("Phe(bR-OH)", "N~<1>([C:R](O)C1=CC=CC=C1)C(=O)"),
    ("Phe(bS-OH)", "N~<1>([C:S](O)C1=CC=CC=C1)C(=O)"),
    ("Leu(4-F)", "N~<1>(CC(C)(C)F)C(=O)"),
    ("Leu(4,5-dehydro)", "N~<1>(CC(=C)C)C(=O)"),
    ("Val(3-OH)", "N~<1>(C(C)(C)O)C(=O)"),
    ("Cys(O3H)", "N~<1>(CS(=O)(=O)O)C(=O)"),
    ("Glu(3-Me)", "N~<1>(C(C)CC(=O)O)C(=O)"),
    ("Glu(3R-Me)", "N~<1>([C:R](C)CC(=O)O)C(=O)"),
    ("Phe(F5)", "N~<1>(CC1=C(F)C(F)=C(F)C(F)=C1F)C(=O)"),
    ("Phe(morpholino)", "N~<1>(CC1=CC=C(N2CCOCC2)C=C1)C(=O)"),
    ("Bmt(E)", "N~<1>([C:R](O)[C:R](C)C[C:E]=CC)C(=O)"),
    ("Bmt", "N~<1>([C:R](O)[C:R](C)CC=CC)C(=O)"),
    ("nTyr", "N~<1>(C1=CC=C(O)C=C1)C(=O)"),
    ("nTyr(Me)", "N~<1>(C1=CC=C(OC)C=C1)C(=O)"),
    ("nTrp", "N~<1>(C1=CNC2=CC=CC=C12)C(=O)"),
    ("Oic(3axi,7axi)", "N1~<1>(CC2CCCCC21)C(=O)"),
];

/// 残基 1 つ (`D-` などは外した `cfg` で): N の側に付ける基の並び `subs` を入れた SMILES
fn residue(cx: &mut Ctx, tok: &str, cfg: char, mut subs: Vec<String>, close: Option<&str>) -> Option<String> {
    let mut t = tok;
    let (mut xi, mut allo, mut thiono, mut ester, mut alpha_me, mut cfg) = (false, false, false, false, false, cfg);
    let mut n_link = String::new();
    let known = |x: &str| {
        let b = &x[..x.find('(').unwrap_or(x.len())];
        if SPECIAL.iter().any(|s| s.0 == x) {
            return true;
        }
        RESIDUES.iter().any(|r| r.0 == b)
    };
    for _ in 0..6 {
        if known(t) {
            break;
        }
        if t.starts_with("N(") {
            let cl = matching(t, 1)?;
            let inner = &t[2..cl];
            if inner.bytes().all(|c| c.is_ascii_digit()) {
                n_link = link(inner)?;
            } else if inner == "Me2" {
                subs.extend(["C".to_string(), "C".to_string()]);
            } else {
                subs.push(cx.group(inner)?);
            }
            t = &t[cl + 1..];
        } else if let Some(r) = t.strip_prefix("thiono") {
            thiono = true;
            t = r;
        } else if let Some(r) = t.strip_prefix("xi") {
            xi = true;
            t = r;
        } else if let Some(r) = t.strip_prefix("aMe") {
            alpha_me = true;
            t = r;
        } else if let Some(r) = t.strip_prefix('a').filter(|r| ["Thr", "Ile", "Hyp"].iter().any(|x| r.starts_with(x))) {
            allo = true;
            t = r;
        } else if let Some(r) = t.strip_prefix('O') {
            ester = true;
            t = r;
        } else if let Some(r) = t.strip_prefix('D').filter(|r| cfg == 'L' && known(r)) {
            cfg = 'D';
            t = r;
        } else {
            return None;
        }
    }
    let open = t.find('(').unwrap_or(t.len());
    let (code, mut spec) = (&t[..open], &t[open..]);
    let special = SPECIAL.iter().find(|s| s.0 == t).map(|s| s.1);
    if special.is_some() {
        spec = "";
    }
    // `Leu(4R-5-Me)`: 4 位に中心のある長い側鎖
    let long = call(t).filter(|(c, _)| *c == "Leu").and_then(|(_, a)| a.strip_prefix("4R-5-").map(|g| ("[C:R]", g)).or_else(|| a.strip_prefix("4S-5-").map(|g| ("[C:S]", g))).or_else(|| a.strip_prefix("5-").map(|g| ("C", g))));
    let long = match long {
        Some((atom, g)) => {
            spec = "";
            Some(format!("N~<1>(C{atom}(C)C{})C(=O)", cx.group(g)?))
        }
        None => None,
    };
    let tpl = match special.or(long.as_deref()) {
        Some(s) => s,
        None => RESIDUES.iter().find(|r| r.0 == code)?.1,
    };
    // xi / allo は側鎖の中心を持つ残基だけ
    if (xi || allo) && !(tpl.contains("<3>") || tpl.contains("<4>")) || ester && (!subs.is_empty() || !n_link.is_empty() || tpl.starts_with("N1")) {
        return None;
    }
    let mut args: Vec<&str> = Vec::new();
    while !spec.is_empty() {
        let cl = matching(spec, 0)?;
        args.push(&spec[1..cl]);
        spec = &spec[cl + 1..];
    }
    // 同じ基を 2 度書いたもの `Lys(Boc)(Boc)` は 1 つ
    if args.len() == 2 && args[0] == args[1] {
        args.pop();
    }
    if args.len() > 1 {
        return None;
    }
    let mut s;
    if let Some(&a) = args.first() {
        let digits = a.strip_prefix('x').unwrap_or(a).bytes().all(|c| c.is_ascii_digit());
        let located = a.split_once('-').is_some_and(|(l, _)| l.starts_with(|c: char| c.is_ascii_digit()) && l.bytes().all(|c| c.is_ascii_digit() || b",'RSxi".contains(&c)));
        if digits {
            // 環・ジスルフィドの相手
            let l = link(a)?;
            s = cx.fresh(tpl);
            if s.contains("*O)") {
                s = s.replace("*O)", &format!("{l})"));
            } else if s.contains('*') {
                s = s.replace('*', &l);
            } else {
                return None;
            }
        } else if code == "Met" && a == "O" {
            s = cx.fresh(tpl).replace("CCSC", "CCS(=O)C");
        } else if code == "Met" && a == "O2" {
            s = cx.fresh(tpl).replace("CCSC", "CCS(=O)(=O)C");
        } else if code == "Gly" {
            // `Gly(tBu)`: α 炭素の側鎖
            let g = cx.group(a)?;
            s = format!("N~<1>({g})C(=O)");
        } else if code == "Lys" && a == "Me2" {
            s = cx.fresh(tpl).replace("N*", "N(C)C");
        } else if code == "Lys" && a == "Me3" {
            s = cx.fresh(tpl).replace("N*", "[N+](C)(C)C");
        } else if code == "Sta" && a == "3xi,4xi" {
            xi = true;
            cfg = 'X';
            s = cx.fresh(tpl);
        } else if located && matches!(code, "bAla" | "βAla" | "gAbu") {
            s = beta(cx, tpl, a)?;
        } else if located && tpl.contains('{') {
            s = if code == "His" && a.starts_with("3-") {
                cx.ring("N~<1>(CC1=CN=CN{3}1)C(=O)", a)?
            } else if code == "Trp" && !a.contains(',') && a == "For" {
                return None;
            } else {
                cx.ring(tpl, a)?
            };
            // 環の立体中心が増えるプロリンなどは読まない
            if tpl.starts_with("N1") {
                return None;
            }
        } else if tpl.contains("*O)") {
            // `Asp(OMe)`, `Glu(NHBn)`
            if !a.starts_with(['O', 'N', 'S']) && !G_AMIDE.contains(&a) {
                return None;
            }
            let g = cx.group(a)?;
            s = cx.fresh(tpl).replace("*O)", &format!("{g})"));
        } else if tpl.contains('*') {
            let g = cx.group(a)?;
            s = cx.fresh(tpl).replace('*', &format!("({g})"));
            // (`O*)` は `O(G))`: 枝のままでよい)
        } else {
            return None;
        }
    } else {
        s = cx.fresh(tpl);
        if code == "Gly" {
            s = "N~CC(=O)".into();
        }
    }
    s = clean(&s).replace('*', "");
    if alpha_me {
        // `aMePhe`: α の H をメチルに
        if !s.contains("<1>") {
            return None;
        }
        s = s.replace("<1>", "<5>(C)");
    }
    // 立体
    let up = |l_is_up: bool, c: char| match c {
        'L' => Some(l_is_up),
        'D' => Some(!l_is_up),
        _ => None,
    };
    let side = if xi { 'X' } else { cfg };
    for (mark, l_up, c, h) in [("<1>", true, cfg, "H"), ("<2>", false, cfg, "H"), ("<3>", true ^ allo, side, "H"), ("<4>", false ^ allo, side, "H"), ("<5>", true, cfg, ""), ("<6>", false, cfg, "")] {
        let atom = match up(l_up, c) {
            Some(true) => format!("[C@@{h}]"),
            Some(false) => format!("[C@{h}]"),
            None => "C".to_string(),
        };
        s = s.replace(mark, &atom);
    }
    if thiono {
        s = format!("{}C(=S)", s.strip_suffix("C(=O)")?);
    }
    if ester {
        s = format!("O{}", s.strip_prefix('N')?);
    }
    // N の置換基と環の結合
    let mut ins = n_link;
    if let Some(c) = close {
        ins.push_str(c);
    }
    for g in &subs {
        ins.push_str(&format!("({g})"));
    }
    let most = if s.starts_with("N%") || s.contains("~(C)") || ester { 1 } else { 2 };
    if subs.len() + usize::from(ins.starts_with('%')) > most {
        return None;
    }
    Some(s.replacen('~', &ins, 1).replace('~', ""))
}

/// `Asp(piperidide)` のように酸のアミドとしてだけ読む語
const G_AMIDE: &[&str] = &["piperidide", "piperazide", "morpholide", "pyrrolidide", "pNA", "AMC"];

/// `bAla(2S-OH,3S-Bn)`, `bAla(3R-heptyl)`, `bAla(2-OH,3-Bn)`: 位置ごとの CIP の記述子
fn beta(cx: &mut Ctx, tpl: &str, spec: &str) -> Option<String> {
    let mut t = tpl.to_string();
    // この表記を作るソフトは、3 位のアリールを CH2C(=O) より低く数える (2 位にヘテロ原子があれば CIP と同じ)。
    // PubChem の構造で確かめた: その場合だけ記述子を逆に読む
    let hetero2 = split_top(spec, ',').iter().any(|p| p.starts_with('2') && p.split_once('-').is_some_and(|(_, g)| g.starts_with(['O', 'N', 'S', 'F', 'C']) && !g.starts_with("CH2")));
    for part in split_top(spec, ',') {
        let (l, g) = part.split_once('-')?;
        let d = l.trim_start_matches(|c: char| c.is_ascii_digit());
        let n = &l[..l.len() - d.len()];
        let g = cx.group(g)?;
        let swap = n == "3" && !hetero2 && g.starts_with("C%") && g.contains('=');
        let atom = match d {
            "R" | "S" if swap => if d == "R" { "[C:S]" } else { "[C:R]" },
            "R" => "[C:R]",
            "S" => "[C:S]",
            "" | "xi" => "C",
            _ => return None,
        };
        let mark = format!("C{{{n}}}");
        if !t.contains(&mark) {
            return None;
        }
        t = t.replacen(&mark, &format!("{atom}({g})"), 1);
    }
    Some(t)
}

/// 1 本の鎖 (`.` で分けた成分) の SMILES。残基の数も返す
fn chain(cx: &mut Ctx, text: &str) -> Option<(String, usize)> {
    let inner = text.strip_prefix("cyclo[").and_then(|x| x.strip_suffix(']')).or_else(|| text.strip_prefix("cyclo(").and_then(|x| x.strip_suffix(')')));
    let cyclic = inner.is_some();
    let text = inner.map(|x| x.trim_matches('-')).unwrap_or(text);
    let toks = split_top(text, '-');
    let n = toks.len();
    // 前の記述子 (`D`, `DL`) と残基の並び
    let base_ok = |x: &str| x.len() >= 3;
    let mut subs: Vec<String> = Vec::new();
    let mut st = 0;
    let mut deamino = false;
    if !cyclic {
        // N 末端: `H-`, 略号 1 つ、またはハイフンを含む基 (`fur-2-oyl-`, `naphth-2-ylsulfonyl-`)
        let is_res = |k: usize| -> bool {
            let mut c = Ctx::default();
            let x = toks[k];
            matches!(x, "D" | "L" | "DL") || base_ok(x) && residue(&mut c, x, 'L', vec![], None).is_some()
        };
        if toks[0] == "H" || toks[0] == "NH2" && n > 2 {
            st = 1;
        } else if toks[0] == "deamino" {
            deamino = true;
            st = 1;
        } else if !is_res(0) {
            let mut ok = false;
            for k in 1..=3.min(n - 1) {
                if let Some(g) = cx.group(&toks[..k].join("-")) {
                    subs.push(g);
                    st = k;
                    ok = true;
                    break;
                }
            }
            if !ok {
                return None;
            }
        }
    }
    let mut out: Vec<String> = Vec::new();
    let mut cfg = 'L';
    let mut pending = false;
    let ring = if cyclic {
        cx.next += 1;
        Some(format!("%{};", cx.next))
    } else {
        None
    };
    let mut k = st;
    while k < n {
        let x = toks[k];
        match x {
            "D" | "L" | "DL" => {
                cfg = match x {
                    "D" => 'D',
                    "L" => 'L',
                    _ => 'X',
                };
                pending = true;
                k += 1;
                continue;
            }
            _ => {}
        }
        let first = out.is_empty();
        let close = if first { ring.as_deref() } else { None };
        let own = if first { std::mem::take(&mut subs) } else { vec![] };
        let Some(mut r) = residue(cx, x, cfg, own, close) else { break };
        if first && deamino {
            // `deamino-Cys` = 3-スルファニルプロパノイル (N を H に)
            // (β 位の R/S は N があるときの順位で書かれるので読まない)
            if r.contains("[C:R](O)") || r.contains("[C:S](O)") {
                return None;
            }
            let s = r.strip_prefix('N')?;
            let s = s.strip_prefix("[C@@H]").or_else(|| s.strip_prefix("[C@H]")).or_else(|| s.strip_prefix('C'))?;
            r = format!("C{s}");
        }
        out.push(r);
        cfg = 'L';
        pending = false;
        k += 1;
    }
    if pending || out.is_empty() {
        return None;
    }
    let count = out.len();
    let mut s = out.concat();
    if let Some(c) = ring {
        if k != n || count < 2 {
            return None;
        }
        // 末尾の C(=O) と最初の N
        let cut = s.len() - 4;
        s.insert_str(cut, &c);
        return Some((s, count));
    }
    if k < n {
        let end = toks[k..].join("-");
        match end.as_str() {
            "al" => {}
            "COOH" => s.push('O'),
            // (エステルともケト酸エステルとも書かれる)
            "COOMe" | "COOEt" => return None,
            "ol" => s = format!("{}CO", s.strip_suffix("C(=O)")?),
            e => {
                if let Some(d) = e.strip_prefix('(').and_then(|x| x.strip_suffix(')')) {
                    // 鎖の終わりの C(=O) が側鎖の相手に付く
                    let l = link(d)?;
                    let cut = s.len() - 4;
                    s.insert_str(cut, &l);
                } else {
                    let g = cx.group(e)?;
                    s.push_str(&g);
                }
            }
        }
    } else {
        // C 末端を書かないもの (`Boc-Leu-Gly`) は酸
        s.push('O');
    }
    Some((s, count))
}

/// 塩・溶媒 (`TFA`, `2HCl`)
pub(crate) fn salt(text: &str) -> Option<(u32, &'static str)> {
    const SALTS: &[(&str, &str)] = &[
        ("TFA", "OC(=O)C(F)(F)F"),
        ("HCl", "Cl"),
        ("HBr", "Br"),
        ("HI", "I"),
        ("H2O", "O"),
        ("AcOH", "CC(=O)O"),
        ("CH3CO2H", "CC(=O)O"),
        ("HCO2H", "C(=O)O"),
        ("H2SO4", "OS(=O)(=O)O"),
        ("H3PO4", "OP(=O)(O)O"),
        ("HNO3", "O[N+](=O)[O-]"),
    ];
    for (k, s) in SALTS {
        if let Some(m) = text.strip_suffix(k) {
            let m: u32 = if m.is_empty() { 1 } else { m.parse().ok()? };
            return (1..=20).contains(&m).then_some((m, s));
        }
    }
    None
}

/// 名前全体が略記のペプチドなら読む。
pub(crate) fn parse_condensed(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() && !name.contains('β') || name.contains([' ', ';', '/', '{']) || !name.contains('-') || name.len() > 3000 {
        return None;
    }
    // 標準の残基の 3 文字を含まない名前は速く抜ける
    if !RESIDUES.iter().any(|r| name.contains(r.0)) {
        return None;
    }
    let joined;
    let name = if name.contains("-2-Nal") || name.contains("-1-Nal") || name.contains("-3-Pal") {
        joined = name.replace("-2-Nal", "-2Nal").replace("-1-Nal", "-1Nal").replace("-3-Pal", "-3Pal");
        joined.as_str()
    } else {
        name
    };
    let mut cx = Ctx::default();
    let mut smi: Vec<String> = Vec::new();
    let mut salts: Vec<(u32, &str)> = Vec::new();
    let mut residues = 0;
    for part in split_top(name, '.') {
        if let Some(s) = salt(part) {
            salts.push(s);
            continue;
        }
        let (s, k) = chain(&mut cx, part)?;
        residues += k;
        smi.push(s);
    }
    if smi.is_empty() || residues == 0 || salts.iter().any(|_| smi.is_empty()) {
        return None;
    }
    // 1 残基は両端 (または保護基) を書いたものだけ
    if residues < 2 && name.matches('-').count() < 2 {
        return None;
    }
    let mut components = read_smiles(&smi.join("."))?;
    for (m, s) in salts {
        let mut c = read_smiles(s)?;
        c[0].count = m;
        components.append(&mut c);
    }
    Some(result(name, components))
}

/// 構造を直接組んだ名前の結果
pub(crate) fn result(name: &str, mut components: Vec<Component>) -> ParseResult {
    let sp = crate::trim_byte_span(name, 0..name.len());
    if sp.start < sp.end {
        for c in &mut components {
            if c.annotations.is_empty() && !c.atoms.is_empty() {
                c.annotations.push(crate::structure::SpanAnnotation {
                    span: sp.clone(),
                    kind: crate::structure::AnnotationKind::Component,
                    atoms: (0..c.atoms.len()).collect(),
                    bonds: vec![],
                });
            }
        }
    }
    ParseResult {
        name: name.to_string(),
        normalized: name.to_string(),
        ast: Default::default(),
        structure: Structure { components },
        features: vec![],
        dialects: DialectSet::ALL,
        warnings: vec![],
    }
}

/// 上の断片だけを読む小さな SMILES の読み手 (Kekulé 形、水素は暗黙、環は `%n;`)
pub(crate) fn read_smiles(s: &str) -> Option<Vec<Component>> {
    struct A {
        el: String,
        charge: i8,
        h: Option<u8>,
        /// (`@@` か, 隣の並び: None は H、Some(usize::MAX - id) は開いた環)
        chiral: Option<bool>,
        cip: Option<char>,
        nbrs: Vec<Option<usize>>,
    }
    let b = s.as_bytes();
    let mut atoms: Vec<A> = Vec::new();
    let mut bonds: Vec<(usize, usize, u8)> = Vec::new();
    let mut open: Vec<(usize, usize, usize)> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut order = 1u8;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' => stack.push(prev?),
            b')' => prev = Some(stack.pop()?),
            b'.' => prev = None,
            b'=' => order = 2,
            b'#' => order = 3,
            b'%' => {
                let e = i + s[i..].find(';')?;
                let id: usize = s[i + 1..e].parse().ok()?;
                let here = prev?;
                if let Some(p) = open.iter().position(|o| o.0 == id) {
                    let (_, other, slot) = open.swap_remove(p);
                    if other == here {
                        return None;
                    }
                    bonds.push((other, here, order));
                    atoms[other].nbrs[slot] = Some(here);
                    atoms[here].nbrs.push(Some(other));
                } else {
                    let slot = atoms[here].nbrs.len();
                    atoms[here].nbrs.push(None);
                    open.push((id, here, slot));
                }
                order = 1;
                i = e;
            }
            _ => {
                let mut a = A { el: String::new(), charge: 0, h: None, chiral: None, cip: None, nbrs: Vec::new() };
                if b[i] == b'[' {
                    let e = i + s[i..].find(']')?;
                    let body = &s[i + 1..e];
                    let el_len = if body.len() > 1 && body.as_bytes()[1].is_ascii_lowercase() { 2 } else { 1 };
                    a.el = body[..el_len].to_string();
                    let mut rest = &body[el_len..];
                    if let Some(c) = rest.strip_prefix(':') {
                        a.cip = c.chars().next();
                        rest = "";
                    } else if a.el != "Si" {
                        a.h = Some(0);
                    }
                    if let Some(r) = rest.strip_prefix("@@") {
                        a.chiral = Some(true);
                        rest = r;
                    } else if let Some(r) = rest.strip_prefix('@') {
                        a.chiral = Some(false);
                        rest = r;
                    }
                    if let Some(r) = rest.strip_prefix('H') {
                        a.h = Some(1);
                        rest = r;
                    }
                    a.charge = match rest {
                        "+" => 1,
                        "-" => -1,
                        "" => 0,
                        _ => return None,
                    };
                    i = e;
                } else {
                    let two = s.get(i..i + 2).filter(|x| matches!(*x, "Cl" | "Br"));
                    a.el = two.unwrap_or(&s[i..i + 1]).to_string();
                    if !matches!(a.el.as_str(), "C" | "N" | "O" | "S" | "P" | "F" | "Cl" | "Br" | "I") {
                        return None;
                    }
                    i += a.el.len() - 1;
                }
                let me = atoms.len();
                if let Some(p) = prev {
                    bonds.push((p, me, order));
                    atoms[p].nbrs.push(Some(me));
                    a.nbrs.push(Some(p));
                }
                if a.chiral.is_some() && a.h == Some(1) {
                    a.nbrs.push(None);
                }
                atoms.push(a);
                prev = Some(me);
                order = 1;
            }
        }
        i += 1;
    }
    if !open.is_empty() || !stack.is_empty() {
        return None;
    }
    // 暗黙の水素
    let n = atoms.len();
    let mut used = vec![0u8; n];
    for &(x, y, o) in &bonds {
        used[x] += o;
        used[y] += o;
        if bonds.iter().filter(|z| (z.0, z.1) == (x, y) || (z.0, z.1) == (y, x)).count() > 1 {
            return None;
        }
    }
    let mut hyd = Vec::with_capacity(n);
    for (a, &u) in atoms.iter().zip(&used) {
        hyd.push(match a.h {
            Some(h) => {
                if h + u > 4 {
                    return None;
                }
                h
            }
            None => {
                let vals: &[u8] = match a.el.as_str() {
                    "C" | "Si" => &[4],
                    "N" => &[3],
                    "P" => &[3, 5],
                    "O" => &[2],
                    "S" => &[2, 4, 6],
                    _ => &[1],
                };
                *vals.iter().find(|&&v| v >= u)? - u
            }
        });
    }
    // 成分に分ける
    let mut comp: Vec<usize> = (0..n).collect();
    fn root(c: &mut [usize], mut x: usize) -> usize {
        while c[x] != x {
            c[x] = c[c[x]];
            x = c[x];
        }
        x
    }
    for &(x, y, _) in &bonds {
        let (p, q) = (root(&mut comp, x), root(&mut comp, y));
        comp[p.max(q)] = p.min(q);
    }
    let mut roots: Vec<usize> = Vec::new();
    let mut index = vec![(0usize, 0usize); n];
    let mut out: Vec<Component> = Vec::new();
    for (k, a) in atoms.iter().enumerate() {
        let r = root(&mut comp, k);
        let c = roots.iter().position(|&x| x == r).unwrap_or_else(|| {
            roots.push(r);
            out.push(Component { count: 1, ..Default::default() });
            roots.len() - 1
        });
        index[k] = (c, out[c].atoms.len());
        out[c].atoms.push(structure::Atom { element: a.el.clone(), isotope: None, charge: a.charge, hydrogens: hyd[k], radical: 0, lambda: None });
    }
    for &(x, y, o) in &bonds {
        out[index[x].0].bonds.push(Bond { a: index[x].1, b: index[y].1, order: BondOrder::from_u8(o) });
    }
    for (k, a) in atoms.iter().enumerate() {
        let (c, at) = index[k];
        if let Some(cw) = a.chiral {
            if a.nbrs.len() != 4 {
                return None;
            }
            let mut nb = [None; 4];
            for (slot, x) in nb.iter_mut().zip(&a.nbrs) {
                *slot = x.map(|x| index[x].1);
            }
            out[c].stereo.push(StereoDescriptor::Spatial { atom: at, nbrs: nb, cw });
        }
        if let Some(cip) = a.cip.filter(|c| matches!(c, 'E' | 'Z')) {
            let &(x, y, _) = bonds.iter().find(|z| z.2 == 2 && (z.0 == k || z.1 == k))?;
            out[c].stereo.push(StereoDescriptor::DoubleBond { a: index[x].1, b: index[y].1, cip, cis_trans: None });
        } else if let Some(cip) = a.cip {
            out[c].stereo.push(StereoDescriptor::Tetrahedral { atom: at, cip, mode: StereoMode::Absolute });
        }
    }
    Some(out)
}
