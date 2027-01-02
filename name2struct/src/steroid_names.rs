//! ステロイドの慣用名の誘導体を、置換基をすべて接頭語にした系統名に組み立て直す:
//! `6beta-Hydroxycortisone 21-acetate`, `Betamethasone 17-valerate`, `3-Epideoxycholic acid`, `Taurochenodeoxycholic acid`
//!
//! 母体を「骨格、5 位、二重結合、置換基」に分けて持ち、接頭語 (`dehydro`, `deoxy`, `epi`, `keto`, `nor`, …) は
//! その表の書き換えとして扱う。位置が決まらないものは読まない。

/// (名前, 骨格, 立体の部分と 5 位, 二重結合, 置換基)。置換基は `位置 面 基`
const PARENTS: &[(&str, &str, &str, &str, &str)] = &[
    ("testosterone", "androst", "", "4", "3=O 17bOH"),
    ("epitestosterone", "androst", "", "4", "3=O 17aOH"),
    ("nortestosterone", "estr", "", "4", "3=O 17bOH"),
    ("nandrolone", "estr", "", "4", "3=O 17bOH"),
    ("epinandrolone", "estr", "", "4", "3=O 17aOH"),
    ("boldenone", "androst", "", "1,4", "3=O 17bOH"),
    ("epiboldenone", "androst", "", "1,4", "3=O 17aOH"),
    ("dihydrotestosterone", "androst", "5alpha", "", "3=O 17bOH"),
    ("androstanolone", "androst", "5alpha", "", "3=O 17bOH"),
    ("stanolone", "androst", "5alpha", "", "3=O 17bOH"),
    ("methyltestosterone", "androst", "", "4", "3=O 17bOH 17aMe"),
    ("androstenedione", "androst", "", "4", "3=O 17=O"),
    ("androsterone", "androst", "5alpha", "", "3aOH 17=O"),
    ("epiandrosterone", "androst", "5alpha", "", "3bOH 17=O"),
    ("isoandrosterone", "androst", "5alpha", "", "3bOH 17=O"),
    ("trans-androsterone", "androst", "5alpha", "", "3bOH 17=O"),
    ("dehydroepiandrosterone", "androst", "", "5", "3bOH 17=O"),
    ("dehydroisoandrosterone", "androst", "", "5", "3bOH 17=O"),
    ("etiocholanolone", "androst", "5beta", "", "3aOH 17=O"),
    ("nandrosterone", "estr", "5alpha", "", "3aOH 17=O"),
    ("norandrosterone", "estr", "5alpha", "", "3aOH 17=O"),
    ("androstenediol", "androst", "", "5", "3bOH 17bOH"),
    ("estradiol", "estra", "", "1,3,5(10)", "3OH 17bOH"),
    ("oestradiol", "estra", "", "1,3,5(10)", "3OH 17bOH"),
    ("epiestradiol", "estra", "", "1,3,5(10)", "3OH 17aOH"),
    ("estrone", "estra", "", "1,3,5(10)", "3OH 17=O"),
    ("oestrone", "estra", "", "1,3,5(10)", "3OH 17=O"),
    ("estriol", "estra", "", "1,3,5(10)", "3OH 16aOH 17bOH"),
    ("oestriol", "estra", "", "1,3,5(10)", "3OH 16aOH 17bOH"),
    ("estetrol", "estra", "", "1,3,5(10)", "3OH 15aOH 16aOH 17bOH"),
    ("ethinylestradiol", "estra", "", "1,3,5(10)", "3OH 17bOH 17aYn"),
    ("ethinyl estradiol", "estra", "", "1,3,5(10)", "3OH 17bOH 17aYn"),
    ("ethynylestradiol", "estra", "", "1,3,5(10)", "3OH 17bOH 17aYn"),
    ("ethynyl estradiol", "estra", "", "1,3,5(10)", "3OH 17bOH 17aYn"),
    ("mestranol", "estra", "", "1,3,5(10)", "3OMe 17bOH 17aYn"),
    ("equilin", "estra", "", "1,3,5(10),7", "3OH 17=O"),
    ("equilenin", "estra", "", "1,3,5,7,9", "3OH 17=O"),
    ("norethindrone", "estr", "", "4", "3=O 17bOH 17aYn"),
    ("norethisterone", "estr", "", "4", "3=O 17bOH 17aYn"),
    ("ethisterone", "androst", "", "4", "3=O 17bOH 17aYn"),
    ("levonorgestrel", "gon", "", "4", "3=O 17bOH 17aYn 13bEt"),
    ("progesterone", "pregn", "", "4", "3=O 20=O"),
    ("hydroxyprogesterone", "pregn", "", "4", "3=O 17aOH 20=O"),
    ("medroxyprogesterone", "pregn", "", "4", "3=O 6aMe 17aOH 20=O"),
    ("megestrol", "pregn", "", "4,6", "3=O 6Me 17aOH 20=O"),
    ("pregnenolone", "pregn", "", "5", "3bOH 20=O"),
    ("allopregnanolone", "pregn", "5alpha", "", "3aOH 20=O"),
    ("pregnanolone", "pregn", "5beta", "", "3aOH 20=O"),
    ("corticosterone", "pregn", "", "4", "3=O 11bOH 20=O 21OH"),
    ("deoxycorticosterone", "pregn", "", "4", "3=O 20=O 21OH"),
    ("desoxycorticosterone", "pregn", "", "4", "3=O 20=O 21OH"),
    ("desoxycortone", "pregn", "", "4", "3=O 20=O 21OH"),
    ("11-deoxycortisol", "pregn", "", "4", "3=O 17aOH 20=O 21OH"),
    ("cortisol", "pregn", "", "4", "3=O 11bOH 17aOH 20=O 21OH"),
    ("hydrocortisone", "pregn", "", "4", "3=O 11bOH 17aOH 20=O 21OH"),
    ("cortisone", "pregn", "", "4", "3=O 11=O 17aOH 20=O 21OH"),
    ("tetrahydrocortisol", "pregn", "5beta", "", "3aOH 11bOH 17aOH 20=O 21OH"),
    ("tetrahydrocortisone", "pregn", "5beta", "", "3aOH 11=O 17aOH 20=O 21OH"),
    ("prednisolone", "pregn", "", "1,4", "3=O 11bOH 17aOH 20=O 21OH"),
    ("prednisone", "pregn", "", "1,4", "3=O 11=O 17aOH 20=O 21OH"),
    ("methylprednisolone", "pregn", "", "1,4", "3=O 6aMe 11bOH 17aOH 20=O 21OH"),
    ("methyl prednisolone", "pregn", "", "1,4", "3=O 6aMe 11bOH 17aOH 20=O 21OH"),
    ("methylprednisone", "pregn", "", "1,4", "3=O 6aMe 11=O 17aOH 20=O 21OH"),
    ("dexamethasone", "pregn", "", "1,4", "3=O 9aF 11bOH 16aMe 17aOH 20=O 21OH"),
    ("betamethasone", "pregn", "", "1,4", "3=O 9aF 11bOH 16bMe 17aOH 20=O 21OH"),
    ("fludrocortisone", "pregn", "", "4", "3=O 9aF 11bOH 17aOH 20=O 21OH"),
    ("fluorometholone", "pregn", "", "1,4", "3=O 6aMe 9aF 11bOH 17aOH 20=O"),
    ("triamcinolone", "pregn", "", "1,4", "3=O 9aF 11bOH 16aOH 17aOH 20=O 21OH"),
    ("triamcinolone acetonide", "pregn", "", "1,4", "3=O 9aF 11bOH 16aKe 20=O 21OH"),
    ("fluocinolone acetonide", "pregn", "", "1,4", "3=O 6aF 9aF 11bOH 16aKe 20=O 21OH"),
    ("fluocinolone", "pregn", "", "1,4", "3=O 6aF 9aF 11bOH 16aOH 17aOH 20=O 21OH"),
    ("fluprednisolone", "pregn", "", "1,4", "3=O 6aF 11bOH 17aOH 20=O 21OH"),
    ("isoflupredone", "pregn", "", "1,4", "3=O 9aF 11bOH 17aOH 20=O 21OH"),
    ("flumethasone", "pregn", "", "1,4", "3=O 6aF 9aF 11bOH 16aMe 17aOH 20=O 21OH"),
    ("paramethasone", "pregn", "", "1,4", "3=O 6aF 11bOH 16aMe 17aOH 20=O 21OH"),
    ("beclomethasone", "pregn", "", "1,4", "3=O 9aCl 11bOH 16bMe 17aOH 20=O 21OH"),
    ("clobetasol", "pregn", "", "1,4", "3=O 9aF 11bOH 16bMe 17aOH 20=O 21Cl"),
    ("desoximetasone", "pregn", "", "1,4", "3=O 9aF 11bOH 16aMe 20=O 21OH"),
    ("fluocortolone", "pregn", "", "1,4", "3=O 6aF 11bOH 16aMe 20=O 21OH"),
    ("cholesterol", "cholest", "", "5", "3bOH"),
    ("epicholesterol", "cholest", "", "5", "3aOH"),
    ("cholestanol", "cholest", "5alpha", "", "3bOH"),
    ("coprostanol", "cholest", "5beta", "", "3bOH"),
    ("campesterol", "ergost", "24R", "5", "3bOH"),
    ("sitosterol", "stigmast", "", "5", "3bOH"),
    ("beta-sitosterol", "stigmast", "", "5", "3bOH"),
    ("stigmasterol", "stigmast", "22E", "5,22", "3bOH"),
    ("ergosterol", "ergost", "22E", "5,7,22", "3bOH"),
    ("cholic acid", "cholan", "5beta", "", "3aOH 7aOH 12aOH"),
    ("deoxycholic acid", "cholan", "5beta", "", "3aOH 12aOH"),
    ("desoxycholic acid", "cholan", "5beta", "", "3aOH 12aOH"),
    ("chenodeoxycholic acid", "cholan", "5beta", "", "3aOH 7aOH"),
    ("ursodeoxycholic acid", "cholan", "5beta", "", "3aOH 7bOH"),
    ("lithocholic acid", "cholan", "5beta", "", "3aOH"),
    ("isolithocholic acid", "cholan", "5beta", "", "3bOH"),
    ("allolithocholic acid", "cholan", "5alpha", "", "3aOH"),
    ("isoallolithocholic acid", "cholan", "5alpha", "", "3bOH"),
    ("isodeoxycholic acid", "cholan", "5beta", "", "3bOH 12aOH"),
    ("dehydrolithocholic acid", "cholan", "5beta", "", "3=O"),
    ("hyodeoxycholic acid", "cholan", "5beta", "", "3aOH 6aOH"),
    ("murideoxycholic acid", "cholan", "5beta", "", "3aOH 6bOH"),
    ("murocholic acid", "cholan", "5beta", "", "3aOH 6bOH"),
    ("hyocholic acid", "cholan", "5beta", "", "3aOH 6aOH 7aOH"),
    ("ursocholic acid", "cholan", "5beta", "", "3aOH 7bOH 12aOH"),
    ("alpha-muricholic acid", "cholan", "5beta", "", "3aOH 6bOH 7aOH"),
    ("beta-muricholic acid", "cholan", "5beta", "", "3aOH 6bOH 7bOH"),
    ("omega-muricholic acid", "cholan", "5beta", "", "3aOH 6aOH 7bOH"),
    ("allocholic acid", "cholan", "5alpha", "", "3aOH 7aOH 12aOH"),
    ("obeticholic acid", "cholan", "5beta", "", "3aOH 6aEt 7aOH"),
    ("dehydrocholic acid", "cholan", "5beta", "", "3=O 7=O 12=O"),
    ("avicholic acid", "cholan", "5beta", "", "3aOH 7aOH 16aOH"),
];

/// 酸の語 → アシル基
const ACIDS: &[(&str, &str)] = &[
    ("acetate", "acetyl"), ("propionate", "propanoyl"), ("butyrate", "butanoyl"), ("isobutyrate", "2-methylpropanoyl"), ("valerate", "pentanoyl"), ("isovalerate", "3-methylbutanoyl"), ("pivalate", "2,2-dimethylpropanoyl"),
    ("trimethylacetate", "2,2-dimethylpropanoyl"), ("hexanoate", "hexanoyl"), ("caproate", "hexanoyl"), ("isocaproate", "4-methylpentanoyl"), ("enanthate", "heptanoyl"), ("heptanoate", "heptanoyl"), ("octanoate", "octanoyl"),
    ("caprylate", "octanoyl"), ("nonanoate", "nonanoyl"), ("decanoate", "decanoyl"), ("caprate", "decanoyl"), ("undecanoate", "undecanoyl"), ("undecylate", "undecanoyl"), ("undecylenate", "undec-10-enoyl"), ("laurate", "dodecanoyl"),
    ("myristate", "tetradecanoyl"), ("palmitate", "hexadecanoyl"), ("stearate", "octadecanoyl"), ("oleate", "(9Z)-octadec-9-enoyl"), ("linoleate", "(9Z,12Z)-octadeca-9,12-dienoyl"), ("linolenate", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoyl"),
    ("benzoate", "benzoyl"), ("cypionate", "3-cyclopentylpropanoyl"), ("cipionate", "3-cyclopentylpropanoyl"), ("cyclopentanepropionate", "3-cyclopentylpropanoyl"), ("cyclopentylpropionate", "3-cyclopentylpropanoyl"),
    ("hemisuccinate", "3-carboxypropanoyl"), ("succinate", "3-carboxypropanoyl"), ("hemiglutarate", "4-carboxybutanoyl"), ("formate", "formyl"), ("nicotinate", "pyridine-3-carbonyl"), ("isonicotinate", "pyridine-4-carbonyl"),
    ("phenylacetate", "phenylacetyl"), ("phenylpropionate", "3-phenylpropanoyl"), ("hydrocinnamate", "3-phenylpropanoyl"), ("mesylate", "methanesulfonyl"), ("methanesulfonate", "methanesulfonyl"), ("tosylate", "4-methylbenzenesulfonyl"),
    ("chloroacetate", "chloroacetyl"), ("bromoacetate", "bromoacetyl"), ("dodecanoate", "dodecanoyl"), ("tetradecanoate", "tetradecanoyl"), ("hexadecanoate", "hexadecanoyl"), ("octadecanoate", "octadecanoyl"),
    ("pentanoate", "pentanoyl"), ("butanoate", "butanoyl"), ("propanoate", "propanoyl"), ("tebutate", "3,3-dimethylbutanoyl"), ("cyclohexanecarboxylate", "cyclohexanecarbonyl"), ("crotonate", "(2E)-but-2-enoyl"), ("furoate", "furan-2-carbonyl"),
];

/// 位置つき置換基の語 → 表の基の名前
const GROUPS: &[(&str, &str)] = &[
    ("hydroxy", "hydroxy"), ("fluoro", "fluoro"), ("chloro", "chloro"), ("bromo", "bromo"), ("iodo", "iodo"), ("methyl", "methyl"), ("ethyl", "ethyl"), ("propyl", "propyl"), ("allyl", "prop-2-en-1-yl"), ("vinyl", "ethenyl"),
    ("ethynyl", "ethynyl"), ("ethinyl", "ethynyl"), ("methoxy", "methoxy"), ("ethoxy", "ethoxy"), ("amino", "amino"), ("nitro", "nitro"), ("azido", "azido"), ("mercapto", "sulfanyl"), ("keto", "oxo"), ("cheto", "oxo"), ("oxo", "oxo"),
    ("acetoxy", "acetyloxy"), ("methylene", "methylidene"), ("cyano", "cyano"), ("acetylthio", "acetylsulfanyl"), ("methylthio", "methylsulfanyl"), ("formyl", "formyl"),
];

const FREE: &[&str] = &["hydrate", "monohydrate", "hemihydrate", "dihydrate"];

#[derive(Clone, Debug, PartialEq)]
struct Sub {
    at: u32,
    /// `alpha`, `beta` か空
    face: &'static str,
    group: String,
}

#[derive(Clone, Debug)]
struct Steroid {
    stem: String,
    block: Vec<String>,
    /// 5 位の水素
    h5: &'static str,
    enes: Vec<String>,
    subs: Vec<Sub>,
    /// 1 炭素短い胆汁酸
    nor: bool,
}

fn face(s: &str) -> Option<&'static str> {
    Some(match s {
        "alpha" | "a" => "alpha",
        "beta" | "b" => "beta",
        "" => "",
        _ => return None,
    })
}

/// `17beta`, `21`, `9(11)` は含まない
fn locant(s: &str) -> Option<(u32, &'static str)> {
    let n = s.bytes().take_while(u8::is_ascii_digit).count();
    let at: u32 = s[..n].parse().ok().filter(|x| (1..=29).contains(x))?;
    Some((at, face(s[n..].trim_start_matches('-'))?))
}

impl Steroid {
    fn new(p: &(&str, &str, &str, &str, &str)) -> Option<Self> {
        let mut subs = vec![];
        for t in p.4.split(' ') {
            let n = t.bytes().take_while(u8::is_ascii_digit).count();
            let r = &t[n..];
            let (f, g) = match r.as_bytes().first()? {
                b'a' => ("alpha", &r[1..]),
                b'b' => ("beta", &r[1..]),
                _ => ("", r),
            };
            let group = match g {
                "OH" => "hydroxy",
                "=O" => "oxo",
                "Me" => "methyl",
                "Et" => "ethyl",
                "Yn" => "ethynyl",
                "F" => "fluoro",
                "Cl" => "chloro",
                "OMe" => "methoxy",
                "Ke" => "acetonide",
                _ => return None,
            };
            subs.push(Sub { at: t[..n].parse().ok()?, face: f, group: group.to_string() });
        }
        let h5 = face(p.2.strip_prefix('5').unwrap_or("")).unwrap_or("");
        let block = if p.2.is_empty() || p.2.starts_with('5') { vec![] } else { vec![p.2.to_string()] };
        Some(Steroid { stem: p.1.to_string(), block, h5, enes: p.3.split(',').filter(|x| !x.is_empty()).map(str::to_string).collect(), subs, nor: false })
    }

    fn acid(&self) -> bool {
        self.stem == "cholan"
    }

    fn at(&self, l: u32) -> Vec<usize> {
        (0..self.subs.len()).filter(|&i| self.subs[i].at == l).collect()
    }

    fn hydroxy(&self, l: u32) -> Option<usize> {
        self.at(l).into_iter().find(|&i| self.subs[i].group == "hydroxy")
    }

    /// 二重結合の炭素か
    fn sp2(&self, l: u32) -> bool {
        self.enes.iter().any(|e| {
            let n = e.bytes().take_while(u8::is_ascii_digit).count();
            let a: u32 = e[..n].parse().unwrap_or(0);
            let b = e[n..].trim_matches(['(', ')']).parse().unwrap_or(a + 1);
            l == a || l == b
        })
    }

    fn aromatic(&self) -> bool {
        self.stem == "estra"
    }

    fn add(&mut self, at: u32, f: &'static str, group: &str) -> Option<()> {
        let here = self.at(at);
        // メチル基・角の位置、側鎖の先のような、面のない位置もそのまま。環の接合部は 9 と 14 だけ
        let junction = matches!(at, 5 | 8 | 10 | 13);
        if junction || matches!(at, 9 | 14) && group == "oxo" || here.iter().any(|&i| self.subs[i].group == "acetonide") {
            return None;
        }
        if group == "oxo" {
            // `11-ketoestradiol`, `3-keto…`: OH があればケトンに替える
            match here[..] {
                [] => {}
                [i] if self.subs[i].group == "hydroxy" => {
                    self.subs.remove(i);
                }
                _ => return None,
            }
            if self.sp2(at) {
                return None;
            }
        } else if !here.is_empty() {
            let free17 = at == 17 && here.len() == 1 && self.subs[here[0]].group != "oxo" && matches!(self.stem.as_str(), "androst" | "estr" | "estra" | "gon") && self.subs[here[0]].face != f;
            if !free17 && at < 21 {
                return None;
            }
            if at >= 21 && (here.len() > 1 || self.subs[here[0]].group == group || group == "methyl") {
                return None;
            }
        }
        // 二重結合の炭素には面がない
        let f = if self.sp2(at) { "" } else { f };
        self.subs.push(Sub { at, face: f, group: group.to_string() });
        Some(())
    }

    /// `6-dehydro`, `9(11)-dehydro`, `1-dehydro`
    fn dehydro(&mut self, l: &str) -> Option<()> {
        let n = l.bytes().take_while(u8::is_ascii_digit).count();
        let at: u32 = l[..n].parse().ok()?;
        let explicit = l.len() > n;
        if explicit && !matches!(l, "9(11)" | "8(14)" | "8(9)" | "6(7)" | "16(17)" | "1(2)" | "7(8)") {
            return None;
        }
        // `3-dehydrocholic acid`: 酸化してケトンに
        if !explicit && self.hydroxy(at).is_some() {
            return (!self.aromatic() && !matches!(at, 14 | 20 | 21 | 24..)).then(|| self.add(at, "", "oxo"))?;
        }
        if !matches!(at, 1 | 6 | 7 | 8 | 9 | 14 | 15 | 16 | 22 | 24) || at == 9 && !explicit || self.acid() || self.aromatic() && at < 6 {
            return None;
        }
        let to = if l == "9(11)" { 11 } else if l == "8(14)" { 14 } else { at + 1 };
        let quaternary = |x: u32| self.at(x).len() > usize::from(!matches!(x, 9 | 14));
        if self.sp2(at) || self.sp2(to) || quaternary(at) || quaternary(to) || self.at(at).iter().chain(&self.at(to)).any(|&i| self.subs[i].group == "oxo" && self.subs[i].at != 20) {
            return None;
        }
        if at >= 22 && !matches!(self.stem.as_str(), "cholest" | "ergost" | "stigmast") {
            return None;
        }
        let e = match l {
            "8(9)" | "6(7)" | "16(17)" | "1(2)" | "7(8)" => at.to_string(),
            _ => l.to_string(),
        };
        self.enes.push(e);
        for s in &mut self.subs {
            if s.at == at || s.at == to {
                s.face = "";
            }
        }
        if at == 22 {
            self.block.push("22E".into());
        }
        Some(())
    }

    /// OH の位置に付くエーテル・エステル
    fn on_oxygen(&mut self, at: u32, f: &str, group: &str) -> Option<()> {
        let i = self.hydroxy(at)?;
        if !f.is_empty() && !self.subs[i].face.is_empty() && self.subs[i].face != f {
            // `17alpha-estradiol` は別の母体として読む。ここでは食い違い
            return None;
        }
        self.subs[i].group = group.to_string();
        Some(())
    }

    fn write(&self, suffix: &str) -> String {
        let mut enes = self.enes.clone();
        enes.sort_by_key(|e| e.bytes().take_while(u8::is_ascii_digit).fold(0u32, |a, c| a * 10 + u32::from(c - b'0')));
        let mut subs = self.subs.clone();
        subs.sort_by_key(|s| s.at);
        let mut head = String::new();
        for s in &subs {
            let g = match s.group.as_str() {
                "acetonide" => "16alpha,17alpha-[propane-2,2-diylbis(oxy)]-".to_string(),
                g if g.contains(['-', ' ', '(']) || g.ends_with("oxy") && !matches!(g, "hydroxy" | "methoxy" | "ethoxy") => format!("{}{}-({g})-", s.at, s.face),
                g => format!("{}{}-{g}-", s.at, s.face),
            };
            head.push_str(&g);
        }
        if self.nor {
            head.push_str("24-nor-");
        }
        if !self.h5.is_empty() {
            head.push_str(&format!("5{}-", self.h5));
        }
        let block = if self.block.is_empty() { String::new() } else { format!("({})-", self.block.join(",")) };
        let body = if self.acid() {
            self.stem.clone()
        } else {
            let (v, e) = match enes.len() {
                0 => ("", "ane"),
                1 => ("", "ene"),
                2 => ("a", "diene"),
                3 => ("a", "triene"),
                4 => ("a", "tetraene"),
                _ => ("a", "pentaene"),
            };
            let stem = self.stem.trim_end_matches('a');
            if enes.is_empty() { format!("{stem}{e}") } else { format!("{stem}{v}-{}-{e}", enes.join(",")) }
        };
        format!("{block}{head}{body}{suffix}")
    }
}

/// 酸素に付く基の語: `acetate`, `sulfate`, `methyl ether`, `glucuronide`
fn oxygen_word(w: &str) -> Option<String> {
    let w = w.trim_start_matches("o-");
    if let Some(a) = ACIDS.iter().find(|a| a.0 == w) {
        return Some(format!("({})oxy", a.1));
    }
    Some(
        match w {
            "sulfate" | "sulphate" => "sulfooxy",
            "phosphate" | "dihydrogen phosphate" => "phosphonooxy",
            "glucuronide" | "beta-d-glucuronide" | "o-beta-d-glucuronide" | "(beta-d-glucuronide)" | "b-d-glucuronide" | "beta-glucuronide" | "glucosiduronic acid" | "o-(beta-d-glucuronide)" | "o-glucuronide" => "beta-D-glucopyranuronosyloxy",
            "glucoside" | "beta-d-glucoside" | "o-beta-d-glucoside" | "beta-d-glucopyranoside" | "o-beta-d-glucopyranoside" => "beta-D-glucopyranosyloxy",
            "methyl ether" => "methoxy",
            "ethyl ether" => "ethoxy",
            "benzyl ether" => "benzyloxy",
            "sulfamate" => "sulfamoyloxy",
            _ => return None,
        }
        .to_string(),
    )
}

/// 酸素に付く接頭語 `O-acetyl`, `O-sulfo`
fn oxygen_prefix(w: &str) -> Option<String> {
    if let Some(a) = ACIDS.iter().find(|a| a.1 == w) {
        return Some(format!("({})oxy", a.1));
    }
    Some(
        match w {
            "methyl" => "methoxy",
            "ethyl" => "ethoxy",
            "benzyl" => "benzyloxy",
            "sulfo" => "sulfooxy",
            "propionyl" => "(propanoyl)oxy",
            "butyryl" => "(butanoyl)oxy",
            "valeryl" => "(pentanoyl)oxy",
            "palmitoyl" => "(hexadecanoyl)oxy",
            "stearoyl" => "(octadecanoyl)oxy",
            "oleoyl" => "((9Z)-octadec-9-enoyl)oxy",
            _ => return None,
        }
        .to_string(),
    )
}

/// 前の置換基: `6beta-hydroxy-`, `16alpha,17alpha-dihydroxy`, `9(11)-dehydro`, `3-O-acetyl-`, `(24S)-24-hydroxy`
fn prefixes(st: &mut Steroid, head: &str) -> Option<()> {
    let mut h = head.trim_matches([' ', '-']).replace("-alpha-", "alpha-").replace("-beta-", "beta-").replace("|a-", "alpha-").replace("|a,", "alpha,");
    // `1,2-dihydro`, `6,7-dehydro`: 二重結合の両端
    for (a, b) in [("1,2-dihydro", "1,2-dihydro"), ("6,7-dehydro", "6-dehydro"), ("7,8-dehydro", "7-dehydro"), ("1,2-dehydro", "1-dehydro"), ("16,17-dehydro", "16-dehydro"), ("6,7-didehydro", "6-dehydro"), ("1,2-didehydro", "1-dehydro")] {
        let Some(i) = h.find(a).filter(|&i| i == 0 || h.as_bytes()[i - 1] == b'-' || h.as_bytes()[i - 1].is_ascii_alphabetic()) else { continue };
        if a == b {
            let k = st.enes.iter().position(|e| e == "1").filter(|_| !st.aromatic())?;
            st.enes.remove(k);
            h = format!("{}{}", &h[..i], h[i + a.len()..].trim_start_matches('-'));
        } else {
            h = h.replacen(a, b, 1);
        }
    }
    while !h.is_empty() {
        // `(24s)-24-hydroxy`, `24(s)-hydroxy`
        let mut rs = None;
        if let Some(r) = h.strip_prefix('(').and_then(|r| r.split_once(")-")) {
            let n = r.0.bytes().take_while(u8::is_ascii_digit).count();
            if !matches!(&r.0[n..], "r" | "s") || !matches!(&r.0[..n], "20" | "22" | "23" | "24" | "25") {
                return None;
            }
            rs = Some((r.0[..n].to_string(), r.0[n..].to_ascii_uppercase()));
            let rest = r.1.to_string();
            h = if rest.starts_with(|c: char| c.is_ascii_digit()) { rest } else { format!("{}-{rest}", &r.0[..n]) };
        }
        let e = h.find(|c: char| !(c.is_ascii_digit() || matches!(c, ',' | '(' | ')'))).unwrap_or(h.len());
        if e == 0 {
            return None;
        }
        // 位置の並びの終わり: 最初の `-` か、面の字のない語の頭
        let end = h.find('-').filter(|&x| h[..x].split(',').all(|l| locant(l).is_some() || l.contains('('))).unwrap_or(e);
        let locs: Vec<String> = h[..end].split(',').map(str::to_string).collect();
        let mut rest = h[end..].trim_start_matches('-').to_string();
        let on_o = rest.strip_prefix("o-").map(str::to_string);
        if let Some(r) = &on_o {
            rest = r.clone();
        }
        // 語の終わり: 次の位置番号の前
        let stop = rest.find(|c: char| c.is_ascii_digit() || matches!(c, '(' | ' ')).unwrap_or(rest.len());
        let word = rest[..stop].trim_end_matches('-').to_string();
        h = rest[stop..].trim_start_matches([' ', '-']).to_string();
        let (m, mut w) = [("di", 2), ("tri", 3), ("tetra", 4)].iter().find_map(|(p, m)| word.strip_prefix(p).map(|r| (*m, r.to_string()))).filter(|x| x.0 == locs.len() && locs.len() > 1).unwrap_or((1, word.clone()));
        if m != locs.len() {
            return None;
        }
        // `6-hydroxy-deoxy…` のような、番号のない語の続きは読まない
        if w.contains('-') {
            return None;
        }
        // `6beta-hydroxy` の後に `epi` などが続く場合は位置がない
        if w.ends_with("epi") && w != "epi" {
            return None;
        }
        if let Some((at, x)) = rs {
            if !locs.contains(&at) || w != "hydroxy" {
                return None;
            }
            st.block.push(format!("{at}{x}"));
        }
        if w == "desoxy" {
            w = "deoxy".into();
        }
        for l in &locs {
            if w == "dehydro" {
                st.dehydro(l)?;
                continue;
            }
            let (at, f) = locant(l)?;
            if on_o.is_some() {
                st.on_oxygen(at, f, &oxygen_prefix(&w)?)?;
                continue;
            }
            match w.as_str() {
                "deoxy" => {
                    let i = st.hydroxy(at).or_else(|| st.at(at).into_iter().find(|&i| st.subs[i].group == "oxo" && at != 20))?;
                    st.subs.remove(i);
                }
                "epi" => {
                    let here = st.at(at);
                    // `17-epimethyltestosterone`: 2 つの基を入れ替える
                    if let [a, b] = here[..] {
                        let (x, y) = (st.subs[a].face, st.subs[b].face);
                        if x == y || x.is_empty() || y.is_empty() {
                            return None;
                        }
                        (st.subs[a].face, st.subs[b].face) = (y, x);
                        continue;
                    }
                    let [i] = here[..] else { return None };
                    st.subs[i].face = match st.subs[i].face {
                        "alpha" => "beta",
                        "beta" => "alpha",
                        _ => return None,
                    };
                }
                "nor" if at == 19 && st.stem == "androst" && !st.aromatic() => st.stem = "estr".into(),
                "nor" if at == 19 && st.stem == "pregn" => st.stem = "19-norpregn".into(),
                "nor" if matches!(at, 23 | 24) && st.acid() => st.nor = true,
                "dihydro" if at == 5 && !f.is_empty() && st.enes.iter().any(|e| e == "4") => {
                    st.enes.retain(|e| e != "4");
                    st.h5 = f;
                }
                "dihydro" if at == 20 && !f.is_empty() => {
                    let i = st.at(20).into_iter().find(|&i| st.subs[i].group == "oxo")?;
                    st.subs[i].group = "hydroxy".into();
                    st.subs[i].face = f;
                }
                // `3-benzoylcholic acid`, `21-acetylcortisol`: OH のある位置のアシル基
                _ if st.hydroxy(at).is_some() && w.ends_with("yl") && !matches!(w.as_str(), "methyl" | "ethyl" | "benzyl") && oxygen_prefix(&w).is_some() => st.on_oxygen(at, f, &oxygen_prefix(&w)?)?,
                "acetoxy" if st.hydroxy(at).is_some() => st.on_oxygen(at, f, "(acetyl)oxy")?,
                _ => {
                    let g = GROUPS.iter().find(|g| g.0 == w)?.1;
                    st.add(at, f, g)?;
                }
            }
        }
    }
    // 20 位の α/β は CIP で書く
    if let Some(i) = st.at(20).into_iter().find(|&i| !st.subs[i].face.is_empty()) {
        let o = |l: u32| st.at(l).iter().any(|&i| st.subs[i].group.contains("oxy"));
        let flip = o(21) && !o(17);
        let s = (st.subs[i].face == "alpha") != flip;
        st.subs[i].face = "";
        st.block.push(format!("20{}", if s { 'S' } else { 'R' }));
    }
    Some(())
}

/// 後ろの語: `17-valerate`, `17-propionate 21-acetate`, `3,17-dipropionate`, `acetate`, `methyl ester`
fn tail_words(st: &mut Steroid, tail: &str) -> Option<String> {
    let mut t = tail.trim_start_matches([' ', ',', '-']).to_string();
    let mut free = String::new();
    for f in FREE {
        if let Some(r) = t.strip_suffix(f).filter(|r| r.is_empty() || r.ends_with(' ')) {
            free = format!(" {f}");
            t = r.trim_end().to_string();
            break;
        }
    }
    let mut ester = String::new();
    if st.acid() {
        for e in ["methyl", "ethyl", "benzyl"] {
            if let Some(r) = t.strip_suffix(&format!("{e} ester")).filter(|r| r.is_empty() || r.ends_with([' ', ','])) {
                ester = e.to_string();
                t = r.trim_end_matches([' ', ',']).to_string();
                break;
            }
        }
    }
    while !t.is_empty() {
        t = t.trim_start_matches([' ', ',', '-']).to_string();
        let n = t.find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(t.len());
        let (locs, rest): (Vec<(u32, &'static str)>, String) = if n == 0 {
            (vec![], t.clone())
        } else {
            // `17beta-cypionate`, `3,17-dipropionate`
            let e = t.find(['-', ' '])?;
            (t[..e].split(',').map(locant).collect::<Option<_>>()?, t[e + 1..].to_string())
        };
        // 語の終わり: 次の位置番号の前 (糖の `beta-d-` は除く)
        let stop = rest.char_indices().find(|&(i, c)| c.is_ascii_digit() && i > 0 && matches!(rest.as_bytes()[i - 1], b' ' | b'-' | b',')).map_or(rest.len(), |x| x.0);
        let word = rest[..stop].trim_end_matches([' ', ',', '-']).to_string();
        t = rest[stop..].to_string();
        if locs.is_empty() {
            if !t.is_empty() {
                return None;
            }
            let (m, w) = ["di", "tri"].iter().enumerate().find_map(|(k, p)| word.strip_prefix(p).filter(|r| oxygen_word(r).is_some()).map(|r| (k + 2, r.to_string()))).unwrap_or((1, word));
            let g = oxygen_word(&w)?;
            let oh: Vec<u32> = st.subs.iter().filter(|s| s.group == "hydroxy").map(|s| s.at).collect();
            let at: Vec<u32> = match (m, oh.len()) {
                (m, n) if m == n && !(n > 1 && oh.contains(&11)) => oh,
                // コルチコイドの位置のないエステルは 21 位
                (1, _) if oh.contains(&21) && !matches!(w.as_str(), "valerate" | "butyrate" | "furoate" | "glucuronide" | "sulfate" | "glucoside") => vec![21],
                // エストラジオールの長鎖エステルは 17 位、安息香酸エステルは 3 位
                (1, 2) if st.aromatic() && oh == [3, 17] && matches!(w.as_str(), "valerate" | "cypionate" | "cipionate" | "enanthate" | "undecylate" | "undecanoate" | "decanoate" | "stearate" | "palmitate") => vec![17],
                (1, 2) if st.aromatic() && oh == [3, 17] && w == "benzoate" => vec![3],
                _ => return None,
            };
            for a in at {
                st.on_oxygen(a, "", &g)?;
            }
            continue;
        }
        let w = if locs.len() > 1 { [("di", 2), ("tri", 3)].iter().find(|x| x.1 == locs.len()).and_then(|x| word.strip_prefix(x.0).or_else(|| (x.1 == 2).then(|| word.strip_prefix("bis(")?.strip_suffix(')')).flatten()))?.to_string() } else { word };
        let g = oxygen_word(&w)?;
        for (at, f) in locs {
            st.on_oxygen(at, f, &g)?;
        }
    }
    Some(if st.acid() {
        let n = if st.nor { 23 } else { 24 };
        if ester.is_empty() { format!("-{n}-oic acid{free}") } else { format!("-{n}-oate{free}|{ester}") }
    } else {
        free
    })
}

/// 組み立て直した系統名。読めないものと位置の決まらないものは None
pub(crate) fn rewrite(name: &str) -> Option<String> {
    // `… 3-sulfate sodium salt`, `taurocholic acid disodium salt`: 酸のあるものだけ
    let low = name.to_ascii_lowercase();
    for m in ["disodium", "dipotassium", "sodium", "potassium"] {
        let Some(b) = low.strip_suffix(" salt").unwrap_or(&low).strip_suffix(m).and_then(|b| b.strip_suffix(' ')) else { continue };
        let b = b.trim_end_matches(',');
        let acids = ["sulfate", "phosphate", "glucuronide", "succinate"].iter().map(|w| b.matches(w).count()).sum::<usize>() + b.matches(" acid").count();
        // (2 価の塩は酸が 2 つあるときだけ)
        let two = m.starts_with("di");
        if acids == 0 || b.contains("bis(") || two && (acids != 2 && !b.contains("phosphate") || b.contains("glyco")) {
            return None;
        }
        return rewrite_neutral(b).map(|x| format!("{x} {m} salt"));
    }
    rewrite_neutral(name)
}

fn rewrite_neutral(name: &str) -> Option<String> {
    if !name.is_ascii() || name.len() > 120 || name.contains(';') {
        return None;
    }
    let low = name.to_ascii_lowercase().replace(" beta-d-", "-beta-d-").replace("-o-beta-d-gluc", "-beta-d-gluc");
    // 最も長い母体の語 (`deoxycholic acid` の中の `cholic acid` ではなく)
    let (i, p) = PARENTS
        .iter()
        .filter_map(|p| {
            let i = low.find(p.0)?;
            (low.matches(p.0).count() == 1 && !low.as_bytes().get(i + p.0.len()).is_some_and(|c| c.is_ascii_alphabetic() || *c == b'-' && low[i + p.0.len() + 1..].starts_with('d') && low[i + p.0.len() + 2..].starts_with(|c: char| c.is_ascii_digit()))).then_some((i, p))
        })
        .max_by_key(|x| x.1.0.len())?;
    let (head, tail) = (&low[..i], &low[i + p.0.len()..]);
    let mut st = Steroid::new(p)?;
    // `5alpha,17beta-dihydrotestosterone`: 母体にある向き
    let head = match p.0 {
        "dihydrotestosterone" => ["5alpha,17beta-", "5a,17b-", "5-alpha,17-beta-", "5alpha-", "5a-", "5-alpha-"].iter().find_map(|x| head.strip_suffix(x)).unwrap_or(head),
        _ => head,
    };
    // `norcholic acid`, `norlithocholic acid`
    let (head, nor) = match head.strip_suffix("nor").filter(|h| st.acid() && (h.is_empty() || h.ends_with("24-") || h.ends_with("23-"))) {
        Some(h) => (h.trim_end_matches("24-").trim_end_matches("23-"), true),
        None => (head, false),
    };
    st.nor = nor;
    // 抱合型の胆汁酸
    let (head, amide) = match (st.acid(), ["tauro", "glyco"].iter().position(|x| head.ends_with(x))) {
        (true, Some(k)) => (&head[..head.len() - 5], k + 1),
        _ => (head, 0),
    };
    // `17alpha-estradiol`, `17beta-estradiol`: 母体の OH の向き
    let mut h = head.to_string();
    if p.0.ends_with("estradiol") || p.0.ends_with("testosterone") {
        for (x, f) in [("17alpha-", "alpha"), ("17-alpha-", "alpha"), ("17a-", "alpha"), ("17beta-", "beta"), ("17-beta-", "beta"), ("17b-", "beta"), ("beta-", "beta"), ("alpha-", "alpha")] {
            if let Some(r) = h.strip_suffix(x).filter(|r| r.is_empty() || r.ends_with('-')) {
                let alkyl = st.at(17).len() > 1;
                if alkyl && f == "beta" || p.0.starts_with("epi") {
                    return None;
                }
                if !alkyl {
                    let k = st.hydroxy(17)?;
                    st.subs[k].face = f;
                }
                h = r.to_string();
                break;
            }
        }
    }
    // CAS の倒置形 `Testosterone, 6beta-hydroxy-`
    let (h, tail) = match tail.strip_prefix(", ").and_then(|t| t.strip_suffix('-')) {
        Some(x) if h.is_empty() => (x.to_string(), ""),
        _ => (h, tail),
    };
    if h.is_empty() && tail.is_empty() && amide == 0 {
        return Some(st.write(match (st.acid(), st.nor) {
            (false, _) => "",
            (true, false) => "-24-oic acid",
            (true, true) => "-23-oic acid",
        }));
    }
    prefixes(&mut st, &h)?;
    // 面の決まらない 17 位の置換はその母体の既定の向き
    let suffix = tail_words(&mut st, tail)?;
    let n = if st.nor { 23 } else { 24 };
    if amide > 0 {
        if suffix != format!("-{n}-oic acid") {
            return None;
        }
        let acyl = st.write(&format!("-{n}-oyl"));
        return Some(if amide == 1 { format!("2-[({acyl})amino]ethane-1-sulfonic acid") } else { format!("[({acyl})amino]acetic acid") });
    }
    Some(match suffix.split_once('|') {
        Some((s, e)) => format!("{e} {}", st.write(s)),
        None => st.write(&suffix),
    })
}
