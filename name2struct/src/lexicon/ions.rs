//! 単原子イオン・無機イオン・付加物の語。

use super::{IonDef, IonKind};
use crate::dialect::{sets, Dialect::*, DialectSet};
use IonKind::*;

const ALL: DialectSet = DialectSet::ALL;
const COV: IonKind = Anion { covalent: true };
const ION: IonKind = Anion { covalent: false };

const fn i(names: &'static [&'static str], smiles: &'static str, kind: IonKind) -> IonDef {
    IonDef { names, smiles, kind, dialects: ALL }
}

/// 質量数を書ける陰イオンと小さい分子: `sodium (18F)fluoride`, `disodium (35S)sulfate`。
pub const ISOTOPIC: &[&str] = &[
    "fluoride", "chloride", "bromide", "iodide", "astatide", "oxide", "hydroxide", "sulfide", "selenide", "cyanide", "cyanate", "thiocyanate",
    "azide", "nitrate", "nitrite", "carbonate", "sulfate", "sulfite", "thiosulfate", "phosphate", "selenate", "selenite", "perchlorate",
    "carbon dioxide", "carbon monoxide", "dioxygen", "dinitrogen", "cyanogen chloride", "cyanogen bromide", "cyanogen iodide", "carbononitridic fluoride", "carbononitridic chloride", "carbononitridic bromide", "carbononitridic iodide", "chlorate", "bromate", "iodate", "pertechnetate", "perrhenate", "chromate", "molybdate",
];

/// `def` の SMILES を替えたもの。綴りと質量数の組は少ないので、作ったものを使い回す。
fn leak(smiles: String, def: &'static IonDef) -> &'static IonDef {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static MADE: OnceLock<Mutex<HashMap<(usize, String), &'static IonDef>>> = OnceLock::new();
    let mut made = MADE.get_or_init(Default::default).lock().unwrap_or_else(|e| e.into_inner());
    made.entry((std::ptr::from_ref(def) as usize, smiles.clone())).or_insert_with(|| Box::leak(Box::new(IonDef { smiles: Box::leak(smiles.into_boxed_str()), ..*def })))
}

/// `(43K)potassium(1+)`, `(18F)fluoride`, `(14C)cyanide`, `(18O2)sulfate`: 質量数 (質量数、元素、数) を書いたイオン。
/// どの原子か決まらなければ None。
pub fn isotopic(def: &'static IonDef, specs: &[(u16, String, usize)]) -> Option<&'static IonDef> {
    let metal = def.kind == Cation && def.smiles.starts_with('[') && def.smiles.find('+').is_some_and(|i| def.smiles[1..i].bytes().all(|c| c.is_ascii_alphabetic()));
    if !metal && !def.names.iter().any(|n| ISOTOPIC.contains(n)) {
        return None;
    }
    // 原子の (元素, 始まり, 終わり, 括弧つきか)
    let b = def.smiles.as_bytes();
    let mut atoms: Vec<(&str, usize, usize, bool)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let open = b[i] == b'[';
        let s = i + usize::from(open);
        if b[s].is_ascii_uppercase() {
            let two = b.get(s + 1).is_some_and(|c| c.is_ascii_lowercase());
            let e = s + 1 + usize::from(two);
            atoms.push((&def.smiles[s..e], s, e, open));
            i = if open { i + def.smiles[i..].find(']')? + 1 } else { e };
        } else {
            i += 1;
        }
    }
    // `sodium (2H)hydroxide`
    if let ("[OH-]", Some((d, _, 1))) = (def.smiles, specs.iter().find(|x| x.1 == "H")) {
        let o = match specs.iter().filter(|x| x.1 != "H").collect::<Vec<_>>()[..] {
            [] => String::new(),
            [(m, el, 1)] if el == "O" => m.to_string(),
            _ => return None,
        };
        return Some(leak(format!("[{d}H][{o}O-]"), def));
    }
    let mut mass: Vec<Option<u16>> = vec![None; atoms.len()];
    for (m, el, n) in specs {
        let on: Vec<usize> = (0..atoms.len()).filter(|&i| atoms[i].0 == el && mass[i].is_none()).collect();
        // 一部だけなら、中心原子に付いた等価な原子のとき
        let same = atoms.iter().filter(|a| a.0 != el).count() == usize::from(atoms.len() > 2);
        if on.len() < *n || on.len() > *n && !same {
            return None;
        }
        on.iter().take(*n).for_each(|&i| mass[i] = Some(*m));
    }
    let mut smiles = String::new();
    let mut at = 0;
    for (a, m) in atoms.iter().zip(&mass) {
        smiles.push_str(&def.smiles[at..a.1]);
        match m {
            Some(m) if a.3 => smiles.push_str(&format!("{m}{}", a.0)),
            Some(m) => smiles.push_str(&format!("[{m}{}]", a.0)),
            None => smiles.push_str(a.0),
        }
        at = a.2;
    }
    smiles.push_str(&def.smiles[at..]);
    Some(leak(smiles, def))
}

pub static IONS: std::sync::LazyLock<Vec<IonDef>> = std::sync::LazyLock::new(|| TABLE.iter().copied().chain(super::pseudo::ions(TABLE)).chain(bridged_ions()).collect());

static TABLE: &[IonDef] = &[
    i(&["lithium"], "[Li+]", Cation),
    i(&["sodium"], "[Na+]", Cation),
    i(&["potassium"], "[K+]", Cation),
    i(&["rubidium"], "[Rb+]", Cation),
    i(&["caesium", "cesium"], "[Cs+]", Cation),
    i(&["silver"], "[Ag+]", Cation),
    i(&["magnesium"], "[Mg+2]", Cation),
    i(&["calcium"], "[Ca+2]", Cation),
    i(&["strontium"], "[Sr+2]", Cation),
    i(&["barium"], "[Ba+2]", Cation),
    i(&["zinc"], "[Zn+2]", Cation),
    i(&["beryllium"], "[Be+2]", Cation),
    i(&["copper"], "[Cu+2]", Cation),
    i(&["iron"], "[Fe+2]", Cation),
    i(&["cobalt"], "[Co+2]", Cation),
    i(&["nickel"], "[Ni+2]", Cation),
    i(&["manganese"], "[Mn+2]", Cation),
    i(&["chromium"], "[Cr+3]", Cation),
    i(&["cadmium"], "[Cd+2]", Cation),
    i(&["mercury"], "[Hg+2]", Cation),
    i(&["lead"], "[Pb+2]", Cation),
    i(&["tin"], "[Sn+2]", Cation),
    i(&["gallium"], "[Ga+3]", Cation),
    i(&["indium"], "[In+3]", Cation),
    i(&["thallium"], "[Tl+]", Cation),
    i(&["bismuth"], "[Bi+3]", Cation),
    i(&["scandium"], "[Sc+3]", Cation),
    i(&["yttrium"], "[Y+3]", Cation),
    i(&["lanthanum"], "[La+3]", Cation),
    i(&["cerium"], "[Ce+3]", Cation),
    i(&["europium"], "[Eu+3]", Cation),
    i(&["gadolinium"], "[Gd+3]", Cation),
    i(&["terbium"], "[Tb+3]", Cation),
    i(&["ytterbium"], "[Yb+3]", Cation),
    i(&["praseodymium"], "[Pr+3]", Cation),
    i(&["neodymium"], "[Nd+3]", Cation),
    i(&["promethium"], "[Pm+3]", Cation),
    i(&["samarium"], "[Sm+3]", Cation),
    i(&["dysprosium"], "[Dy+3]", Cation),
    i(&["holmium"], "[Ho+3]", Cation),
    i(&["erbium"], "[Er+3]", Cation),
    i(&["thulium"], "[Tm+3]", Cation),
    i(&["lutetium"], "[Lu+3]", Cation),
    i(&["titanium"], "[Ti+4]", Cation),
    i(&["zirconium"], "[Zr+4]", Cation),
    i(&["hafnium"], "[Hf+4]", Cation),
    i(&["vanadium"], "[V+3]", Cation),
    i(&["niobium"], "[Nb+5]", Cation),
    i(&["tantalum"], "[Ta+5]", Cation),
    i(&["antimony"], "[Sb+3]", Cation),
    i(&["molybdenum"], "[Mo+6]", Cation),
    i(&["tungsten"], "[W+6]", Cation),
    i(&["ruthenium"], "[Ru+3]", Cation),
    i(&["rhodium"], "[Rh+3]", Cation),
    i(&["palladium"], "[Pd+2]", Cation),
    i(&["osmium"], "[Os+4]", Cation),
    i(&["iridium"], "[Ir+3]", Cation),
    i(&["platinum"], "[Pt+2]", Cation),
    i(&["gold"], "[Au+]", Cation),
    i(&["aluminium", "aluminum"], "[Al+3]", Cation),
    i(&["technetium"], "[Tc+7]", Cation),
    i(&["radium"], "[Ra+2]", Cation),
    i(&["francium"], "[Fr+]", Cation),
    i(&["actinium"], "[Ac+3]", Cation),
    i(&["thorium"], "[Th+4]", Cation),
    i(&["protactinium"], "[Pa+5]", Cation),
    i(&["uranium"], "[U+4]", Cation),
    i(&["neptunium"], "[Np+5]", Cation),
    i(&["plutonium"], "[Pu+4]", Cation),
    i(&["americium"], "[Am+3]", Cation),
    i(&["curium"], "[Cm+3]", Cation),
    i(&["berkelium"], "[Bk+3]", Cation),
    i(&["californium"], "[Cf+3]", Cation),
    i(&["einsteinium"], "[Es+3]", Cation),
    i(&["fermium"], "[Fm+3]", Cation),
    i(&["mendelevium"], "[Md+3]", Cation),
    i(&["nobelium"], "[No+2]", Cation),
    i(&["lawrencium"], "[Lr+3]", Cation),
    i(&["rutherfordium"], "[Rf+4]", Cation),
    i(&["ammonium"], "[NH4+]", Cation),
    IonDef { dialects: DialectSet::of(&[Iupac2013Pin, Iupac2013Gin, PubChem]), ..i(&["azanium"], "[NH4+]", Cation) },
    IonDef { dialects: DialectSet::of(&[Iupac2013Pin, Iupac2013Gin, PubChem]), ..i(&["hydron"], "[H+]", Cation) },
    i(&["fluoride"], "[F-]", COV),
    i(&["chloride"], "[Cl-]", COV),
    i(&["bromide"], "[Br-]", COV),
    i(&["iodide"], "[I-]", COV),
    i(&["triiodanide"], "I[I-]I", ION),
    i(&["cyanide"], "[C-]#N", COV),
    i(&["azide"], "[N-]=[N+]=[N-]", COV),
    i(&["hydroxide"], "[OH-]", ION),
    i(&["peroxide"], "[O-][O-]", ION),
    i(&["hydroperoxide", "dioxidanide"], "O[O-]", ION),
    i(&["superoxide"], "[O-][O]", ION),
    i(&["disulfanide"], "S[S-]", ION),
    i(&["trisulfanide"], "SS[S-]", ION),
    i(&["tetrasulfanide"], "SSS[S-]", ION),
    i(&["pentasulfanide"], "SSSS[S-]", ION),
    i(&["disulfide"], "[S-][S-]", ION),
    i(&["trisulfide", "trisulfanediide"], "[S-]S[S-]", ION),
    i(&["tetrasulfide", "tetrasulfanediide"], "[S-]SS[S-]", ION),
    i(&["pentasulfide", "pentasulfanediide"], "[S-]SSS[S-]", ION),
    i(&["hexasulfide", "hexasulfanediide"], "[S-]SSSS[S-]", ION),
    i(&["diselenide"], "[Se-][Se-]", ION),
    i(&["diselanide"], "[SeH][Se-]", ION),
    i(&["diazanide"], "N[NH-]", ION),
    i(&["diphosphanide"], "P[PH-]", ION),
    i(&["hydride"], "[H-]", ION),
    i(&["carbanide", "methanide"], "[CH3-]", ION),
    i(&["sulfate"], "[O-]S(=O)(=O)[O-]", ION),
    i(&["hydrogen sulfate"], "OS(=O)(=O)[O-]", ION),
    i(&["nitrate"], "[O-][N+](=O)[O-]", ION),
    i(&["sulfite"], "[O-]S(=O)[O-]", ION),
    i(&["hydrogen sulfite", "bisulfite"], "OS(=O)[O-]", ION),
    i(&["dioxidanediide"], "[O-][O-]", ION),
    i(&["disulfanediide"], "[S-][S-]", ION),
    i(&["thiosulfate"], "[O-]S(=O)(=S)[O-]", ION),
    i(&["phosphite"], "[O-]P([O-])[O-]", ION),
    i(&["hydrogen phosphite"], "OP([O-])[O-]", ION),
    i(&["dihydrogen phosphite"], "OP(O)[O-]", ION),
    i(&["hydrogen phosphate"], "OP(=O)([O-])[O-]", ION),
    i(&["dihydrogen phosphate", "dihydrogenphosphate"], "OP(=O)(O)[O-]", ION),
    i(&["borate"], "[O-]B([O-])[O-]", ION),
    i(&["silicate"], "[O-][Si]([O-])([O-])[O-]", ION),
    i(&["selenate"], "[O-][Se](=O)(=O)[O-]", ION),
    i(&["selenite"], "[O-][Se](=O)[O-]", ION),
    i(&["chlorate"], "[O-]Cl(=O)=O", ION),
    i(&["hypochlorite"], "[O-]Cl", ION),
    i(&["hypofluorite"], "[O-]F", ION),
    i(&["hypobromite"], "[O-]Br", ION),
    i(&["hypoiodite"], "[O-]I", ION),
    // PubChem `R thiohypoiodite` = R-S-I
    i(&["thiohypoiodite"], "[S-]I", ION),
    i(&["thiohypobromite"], "[S-]Br", ION),
    i(&["thiohypochlorite"], "[S-]Cl", ION),
    i(&["thiohypofluorite"], "[S-]F", ION),
    // `R selenohypobromite` = R-Se-Br, `R tellurohypochlorite` = R-Te-Cl
    i(&["selenohypofluorite"], "[Se-]F", ION),
    i(&["selenohypochlorite"], "[Se-]Cl", ION),
    i(&["selenohypobromite"], "[Se-]Br", ION),
    i(&["selenohypoiodite"], "[Se-]I", ION),
    i(&["tellurohypofluorite"], "[Te-]F", ION),
    i(&["tellurohypochlorite"], "[Te-]Cl", ION),
    i(&["tellurohypobromite"], "[Te-]Br", ION),
    i(&["tellurohypoiodite"], "[Te-]I", ION),
    i(&["bromate"], "[O-]Br(=O)=O", ION),
    i(&["iodate"], "[O-]I(=O)=O", ION),
    i(&["manganate"], "[O-][Mn](=O)(=O)[O-]", ION),
    i(&["permanganate"], "[O-][Mn](=O)(=O)=O", ION),
    i(&["oxide"], "[O-2]", ION),
    i(&["sulfide"], "[S-2]", ION),
    i(&["cyanate"], "[O-]C#N", ION),
    i(&["isocyanate"], "[N-]=C=O", ION),
    i(&["isothiocyanate"], "[N-]=C=S", ION),
    i(&["thiocyanate"], "[S-]C#N", ION),
    i(&["selenocyanate"], "[Se-]C#N", ION),
    i(&["hydrosulfide"], "[SH-]", ION),
    i(&["selenide"], "[Se-2]", ION),
    i(&["telluride"], "[Te-2]", ION),
    i(&["nitrite"], "[O-]N=O", ION),
    i(&["phosphate"], "[O-]P(=O)([O-])[O-]", ION),
    // チオリン酸エステル `O,O-diethyl O-(4-nitrophenyl) phosphorothioate`, `S-methyl O,O-diethyl phosphorodithioate`:
    // S の位置は S- のロカントで (P=S と O- を入れ替える)
    i(&["phosphorothioate", "thiophosphate"], "[O-]P(=S)([O-])[O-]", ION),
    i(&["phosphorodithioate", "dithiophosphate"], "[O-]P(=S)([O-])[S-]", ION),
    i(&["s-hydrogen phosphorodithioate"], "SP(=S)([O-])[O-]", ION),
    i(&["o-hydrogen phosphorodithioate"], "OP(=S)([O-])[S-]", ION),
    i(&["s-hydrogen phosphorothioate"], "SP(=O)([O-])[O-]", ION),
    i(&["o-hydrogen phosphorothioate"], "OP(=S)([O-])[O-]", ION),
    i(&["o,o-dihydrogen phosphorothioate"], "OP(=S)(O)[O-]", ION),
    i(&["o,s-dihydrogen phosphorothioate"], "SP(=O)(O)[O-]", ION),
    i(&["o,o-dihydrogen phosphorodithioate"], "OP(=S)(O)[S-]", ION),
    i(&["o,s-dihydrogen phosphorodithioate"], "OP(=S)(S)[O-]", ION),
    i(&["s,s-dihydrogen phosphorodithioate"], "SP(=O)(S)[O-]", ION),
    i(&["s-hydrogen phosphorotrithioate"], "SP(=O)([S-])[S-]", ION),
    i(&["o-hydrogen phosphorotrithioate"], "OP(=S)([S-])[S-]", ION),
    i(&["o,s-dihydrogen phosphorotrithioate"], "OP(=S)(S)[S-]", ION),
    i(&["s,s-dihydrogen phosphorotrithioate"], "SP(=O)(S)[S-]", ION),
    i(&["dihydrogen phosphorotetrathioate"], "SP(=S)(S)[S-]", ION),
    i(&["hydrogen phosphorotetrathioate"], "SP(=S)([S-])[S-]", ION),
    i(&["o,o-dihydrogen phosphoroselenoate"], "OP(=[Se])(O)[O-]", ION),
    i(&["o-hydrogen phosphoroselenoate"], "OP(=[Se])([O-])[O-]", ION),
    i(&["sulfurothioate"], "[O-]S(=O)(=O)[S-]", ION),
    i(&["hydrogen sulfurothioate"], "OS(=O)(=O)[S-]", ION),
    i(&["o-hydrogen sulfurothioate"], "OS(=O)(=O)[S-]", ION),
    i(&["s-hydrogen sulfurothioate"], "SS(=O)(=O)[O-]", ION),
    i(&["phosphorotetrathioate"], "[S-]P(=S)([S-])[S-]", ION),
    i(&["phosphoroselenoate"], "[O-]P(=[Se])([O-])[O-]", ION),
    i(&["hypodiphosphate"], "[O-]P(=O)([O-])P(=O)([O-])[O-]", ION),
    i(&["hydrogen phosphorofluoridate"], "FP(=O)(O)[O-]", ION),
    i(&["hydrogen phosphorochloridate"], "ClP(=O)(O)[O-]", ION),
    i(&["hydrogen phosphorobromidate"], "BrP(=O)(O)[O-]", ION),
    i(&["phosphorodifluoridothioate"], "FP(=S)(F)[O-]", ION),
    i(&["hydrogen phosphorodithioate"], "SP(=S)([O-])[O-]", ION),
    i(&["hydrogen phosphorothioate"], "OP(=S)([O-])[O-]", ION),
    i(&["phosphorotrithioate", "trithiophosphate"], "[S-]P(=O)([S-])[S-]", ION),
    i(&["phosphorochloridothioate"], "ClP(=S)([O-])[O-]", ION),
    i(&["phosphorofluoridodithioate"], "FP(=S)([O-])[S-]", ION),
    i(&["phosphorofluoridotrithioate"], "FP(=S)([S-])[S-]", ION),
    i(&["o-hydrogen phosphorofluoridothioate"], "FP(=S)(O)[O-]", ION),
    i(&["s-hydrogen phosphorofluoridothioate"], "FP(=O)(S)[O-]", ION),
    i(&["o-hydrogen phosphorofluoridodithioate"], "FP(=S)(O)[S-]", ION),
    i(&["s-hydrogen phosphorofluoridodithioate"], "FP(=S)(S)[O-]", ION),
    i(&["hydrogen phosphorofluoridotrithioate"], "FP(=S)(S)[S-]", ION),
    i(&["phosphorofluoridothioite"], "FP([O-])[S-]", ION),
    i(&["phosphorofluoridodithioite"], "FP([S-])[S-]", ION),
    i(&["phosphorodifluoridothioite"], "FP(F)[S-]", ION),
    i(&["phosphorochloridodithioate"], "ClP(=S)([O-])[S-]", ION),
    i(&["phosphorochloridotrithioate"], "ClP(=S)([S-])[S-]", ION),
    i(&["o-hydrogen phosphorochloridothioate"], "ClP(=S)(O)[O-]", ION),
    i(&["s-hydrogen phosphorochloridothioate"], "ClP(=O)(S)[O-]", ION),
    i(&["o-hydrogen phosphorochloridodithioate"], "ClP(=S)(O)[S-]", ION),
    i(&["s-hydrogen phosphorochloridodithioate"], "ClP(=S)(S)[O-]", ION),
    i(&["hydrogen phosphorochloridotrithioate"], "ClP(=S)(S)[S-]", ION),
    i(&["phosphorochloridothioite"], "ClP([O-])[S-]", ION),
    i(&["phosphorochloridodithioite"], "ClP([S-])[S-]", ION),
    i(&["phosphorodichloridothioite"], "ClP(Cl)[S-]", ION),
    i(&["phosphorobromidothioate"], "BrP(=S)([O-])[O-]", ION),
    i(&["phosphorobromidodithioate"], "BrP(=S)([O-])[S-]", ION),
    i(&["phosphorobromidotrithioate"], "BrP(=S)([S-])[S-]", ION),
    i(&["o-hydrogen phosphorobromidothioate"], "BrP(=S)(O)[O-]", ION),
    i(&["s-hydrogen phosphorobromidothioate"], "BrP(=O)(S)[O-]", ION),
    i(&["o-hydrogen phosphorobromidodithioate"], "BrP(=S)(O)[S-]", ION),
    i(&["s-hydrogen phosphorobromidodithioate"], "BrP(=S)(S)[O-]", ION),
    i(&["hydrogen phosphorobromidotrithioate"], "BrP(=S)(S)[S-]", ION),
    i(&["phosphorobromidothioite"], "BrP([O-])[S-]", ION),
    i(&["phosphorobromidodithioite"], "BrP([S-])[S-]", ION),
    i(&["phosphorodibromidothioate"], "BrP(=S)(Br)[O-]", ION),
    i(&["phosphorodibromidodithioate"], "BrP(=S)(Br)[S-]", ION),
    i(&["phosphorodibromidothioite"], "BrP(Br)[S-]", ION),
    i(&["phosphoroiodidothioate"], "IP(=S)([O-])[O-]", ION),
    i(&["phosphoroiodidodithioate"], "IP(=S)([O-])[S-]", ION),
    i(&["phosphoroiodidotrithioate"], "IP(=S)([S-])[S-]", ION),
    i(&["o-hydrogen phosphoroiodidothioate"], "IP(=S)(O)[O-]", ION),
    i(&["s-hydrogen phosphoroiodidothioate"], "IP(=O)(S)[O-]", ION),
    i(&["o-hydrogen phosphoroiodidodithioate"], "IP(=S)(O)[S-]", ION),
    i(&["s-hydrogen phosphoroiodidodithioate"], "IP(=S)(S)[O-]", ION),
    i(&["hydrogen phosphoroiodidotrithioate"], "IP(=S)(S)[S-]", ION),
    i(&["phosphoroiodidothioite"], "IP([O-])[S-]", ION),
    i(&["phosphoroiodidodithioite"], "IP([S-])[S-]", ION),
    i(&["phosphorodiiodidothioate"], "IP(=S)(I)[O-]", ION),
    i(&["phosphorodiiodidodithioate"], "IP(=S)(I)[S-]", ION),
    i(&["phosphorodiiodidothioite"], "IP(I)[S-]", ION),
    i(&["sulfurochloridate"], "[O-]S(=O)(=O)Cl", ION),
    i(&["sulfurofluoridate"], "[O-]S(=O)(=O)F", ION),
    i(&["phosphorochloridate"], "ClP(=O)([O-])[O-]", ION),
    i(&["phosphorobromidate"], "BrP(=O)([O-])[O-]", ION),
    i(&["phosphorofluoridate"], "FP(=O)([O-])[O-]", ION),
    i(&["phosphorofluoridothioate"], "FP(=S)([O-])[O-]", ION),
    i(&["phosphorodichloridate"], "ClP(=O)(Cl)[O-]", ION),
    i(&["phosphorodibromidate"], "BrP(=O)(Br)[O-]", ION),
    i(&["phosphorodifluoridate"], "FP(=O)(F)[O-]", ION),
    i(&["phosphorodichloridothioate"], "ClP(=S)(Cl)[O-]", ION),
    i(&["phosphorodichloridodithioate"], "ClP(=S)(Cl)[S-]", ION),
    i(&["phosphorodifluoridodithioate"], "FP(=S)(F)[S-]", ION),
    i(&["phosphorochloridite"], "ClP([O-])[O-]", ION),
    i(&["phosphorodichloridite"], "ClP(Cl)[O-]", ION),
    i(&["phosphorobromidite"], "BrP([O-])[O-]", ION),
    i(&["phosphorodibromidite"], "BrP(Br)[O-]", ION),
    i(&["phosphorofluoridite"], "FP([O-])[O-]", ION),
    i(&["phosphorodifluoridite"], "FP(F)[O-]", ION),
    i(&["phosphoroiodidite"], "IP([O-])[O-]", ION),
    i(&["phosphorodiiodidite"], "IP(I)[O-]", ION),
    i(&["phosphorotrithioite", "trithiophosphite"], "[S-]P([S-])[S-]", ION),
    i(&["phosphorothioite", "thiophosphite"], "[O-]P([O-])[S-]", ION),
    i(&["phosphorodithioite", "dithiophosphite"], "[O-]P([S-])[S-]", ION),
    i(&["diphosphate", "pyrophosphate"], "[O-]P(=O)([O-])OP(=O)([O-])[O-]", ION),
    i(&["triphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]", ION),
    i(&["hydrogen diphosphate", "hydrogen pyrophosphate"], "[O-]P(=O)([O-])OP(=O)(O)[O-]", ION),
    i(&["dihydrogen diphosphate", "dihydrogen pyrophosphate"], "[O-]P(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["trihydrogen diphosphate", "trihydrogen pyrophosphate"], "[O-]P(=O)(O)OP(=O)(O)O", ION),
    i(&["hydrogen triphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)(O)[O-]", ION),
    i(&["dihydrogen triphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["trihydrogen triphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["tetrahydrogen triphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)O", ION),
    // 水素を書いた語だけ: `tetraphosphate` だけならリン酸イオン 4 つ
    i(&["hydrogen tetraphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["dihydrogen tetraphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["trihydrogen tetraphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["tetrahydrogen tetraphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["pentahydrogen tetraphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", ION),
    i(&["hydrogen pentaphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["dihydrogen pentaphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["trihydrogen pentaphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["tetrahydrogen pentaphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["pentahydrogen pentaphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["hexahydrogen pentaphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", ION),
    i(&["hydrogen hexaphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["dihydrogen hexaphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["trihydrogen hexaphosphate"], "[O-]P(=O)([O-])OP(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["tetrahydrogen hexaphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)([O-])[O-]", ION),
    i(&["pentahydrogen hexaphosphate"], "[O-]P(=O)([O-])OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["hexahydrogen hexaphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)[O-]", ION),
    i(&["heptahydrogen hexaphosphate"], "[O-]P(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", ION),
    i(&["hydrogen disulfate"], "[O-]S(=O)(=O)OS(=O)(=O)O", ION),
    i(&["hydrogen borate"], "[O-]B(O)[O-]", ION),
    i(&["borothioate"], "[O-]B([O-])[S-]", ION),
    i(&["borodithioate"], "[O-]B([S-])[S-]", ION),
    i(&["borotrithioate"], "[S-]B([S-])[S-]", ION),
    i(&["hydrogen borothioate"], "[O-]B(O)[S-]", ION),
    i(&["dihydrogen borothioate"], "OB(O)[S-]", ION),
    i(&["hydrogen borodithioate"], "OB([S-])[S-]", ION),
    i(&["hydrogen borotrithioate"], "SB([S-])[S-]", ION),
    i(&["borochloridate"], "ClB([O-])[O-]", ION),
    i(&["borofluoridate"], "FB([O-])[O-]", ION),
    i(&["borobromidate"], "BrB([O-])[O-]", ION),
    i(&["borodichloridate"], "ClB(Cl)[O-]", ION),
    i(&["borodifluoridate"], "FB(F)[O-]", ION),
    i(&["borodibromidate"], "BrB(Br)[O-]", ION),
    i(&["dihydrogen borate"], "[O-]B(O)O", ION),
    i(&["hydrogen silicate"], "[O-][Si](O)([O-])[O-]", ION),
    i(&["dihydrogen silicate"], "[O-][Si](O)(O)[O-]", ION),
    i(&["trihydrogen silicate"], "[O-][Si](O)(O)O", ION),
    i(&["hydrogen selenate"], "[O-][Se](=O)(=O)O", ION),
    i(&["hydrogen selenite"], "[O-][Se](=O)O", ION),
    i(&["hydrogen tellurate"], "[O-][Te](=O)(=O)O", ION),
    i(&["tellurite"], "[O-][Te](=O)[O-]", ION),
    i(&["hydrogen tellurite"], "[O-][Te](=O)O", ION),
    i(&["arsorate"], "[O-][As](=O)([O-])[O-]", ION),
    i(&["arsorite"], "[O-][As]([O-])[O-]", ION),
    i(&["hydrogen arsorate", "hydrogen arsenate"], "[O-][As](=O)(O)[O-]", ION),
    i(&["dihydrogen arsorate", "dihydrogen arsenate"], "[O-][As](=O)(O)O", ION),
    i(&["hydrogen arsorite", "hydrogen arsenite"], "[O-][As](O)[O-]", ION),
    i(&["dihydrogen arsorite", "dihydrogen arsenite"], "[O-][As](O)O", ION),
    i(&["stiborate", "antimonate"], "[O-][Sb](=O)([O-])[O-]", ION),
    i(&["hydrogen stiborate", "hydrogen antimonate"], "[O-][Sb](=O)(O)[O-]", ION),
    i(&["dihydrogen stiborate", "dihydrogen antimonate"], "[O-][Sb](=O)(O)O", ION),
    i(&["stiborite", "antimonite"], "[O-][Sb]([O-])[O-]", ION),
    i(&["hydrogen stiborite", "hydrogen antimonite"], "[O-][Sb](O)[O-]", ION),
    i(&["dihydrogen stiborite", "dihydrogen antimonite"], "[O-][Sb](O)O", ION),
    i(&["hydrogen chromate"], "[O-][Cr](=O)(=O)O", ION),
    i(&["bromite"], "[O-]Br=O", ION),
    i(&["iodite"], "[O-]I=O", ION),
    i(&["pertechnetate"], "[O-][Tc](=O)(=O)=O", ION),
    i(&["carbonate"], "[O-]C(=O)[O-]", ION),
    i(&["hydrogen carbonate", "bicarbonate"], "OC(=O)[O-]", ION),
    i(&["perchlorate"], "[O-]Cl(=O)(=O)=O", ION),
    i(&["chlorite"], "[O-]Cl=O", ION),
    i(&["perbromate"], "[O-]Br(=O)(=O)=O", ION),
    i(&["periodate", "metaperiodate"], "[O-]I(=O)(=O)=O", ION),
    i(&["tellurate"], "[O-][Te](=O)(=O)[O-]", ION),
    i(&["arsenate"], "[O-][As](=O)([O-])[O-]", ION),
    i(&["arsenite"], "[O-][As]([O-])[O-]", ION),
    i(&["chromate"], "[O-][Cr](=O)(=O)[O-]", ION),
    i(&["dichromate"], "[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]", ION),
    i(&["molybdate"], "[O-][Mo](=O)(=O)[O-]", ION),
    i(&["tungstate"], "[O-][W](=O)(=O)[O-]", ION),
    i(&["perrhenate"], "[O-][Re](=O)(=O)=O", ION),
    i(&["dithionite"], "[O-]S(=O)S(=O)[O-]", ION),
    // (`diphosphite`, `disulfite`, `disulfate` は PubChem の金属塩では 2 つの陰イオン: `Hexasodium diphosphite`)
    i(&["dithionate"], "[O-]S(=O)(=O)S(=O)(=O)[O-]", ION),
    i(&["hydrogen dithionate"], "[O-]S(=O)(=O)S(=O)(=O)O", ION),
    i(&["hydrogen dithionite"], "[O-]S(=O)S(=O)O", ION),
    i(&["peroxydisulfate", "persulfate"], "[O-]S(=O)(=O)OOS(=O)(=O)[O-]", ION),
    i(&["hydrogen peroxydisulfate"], "[O-]S(=O)(=O)OOS(=O)(=O)O", ION),
    i(&["peroxydicarbonate"], "[O-]C(=O)OOC(=O)[O-]", ION),
    i(&["hydrogen peroxydicarbonate"], "[O-]C(=O)OOC(=O)O", ION),
    i(&["peroxydiphosphate"], "[O-]P(=O)([O-])OOP(=O)([O-])[O-]", ION),
    i(&["sulfuroperoxoate"], "[O-]S(=O)(=O)OO", ION),
    i(&["pyrocarbonate"], "[O-]C(=O)OC(=O)[O-]", ION),
    i(&["hydrogen pyrocarbonate"], "[O-]C(=O)OC(=O)O", ION),
    // エステルの語の後の `diborate`, `disilicate`, `diphosphite` (金属塩では 2 つの陰イオン)
    i(&["pyroborate"], "[O-]B([O-])OB([O-])[O-]", ION),
    i(&["hypodiborate"], "[O-]B([O-])B([O-])[O-]", ION),
    i(&["pyrosilicate"], "[O-][Si]([O-])([O-])O[Si]([O-])([O-])[O-]", ION),
    i(&["pyrophosphite"], "[O-]P([O-])OP([O-])[O-]", ION),
    i(&["pyroarsorate"], "[O-][As](=O)([O-])O[As](=O)([O-])[O-]", ION),
    i(&["pyrosulfate"], "[O-]S(=O)(=O)OS(=O)(=O)[O-]", ION),
    i(&["metabisulfite"], "[O-]S(=O)S(=O)(=O)[O-]", ION),
    i(&["tetrafluoroborate"], "F[B-](F)(F)F", ION),
    i(&["tetraphenylborate"], "[B-](c1ccccc1)(c1ccccc1)(c1ccccc1)c1ccccc1", ION),
    i(&["hexafluorophosphate"], "F[P-](F)(F)(F)(F)F", ION),
    i(&["picrate"], "[O-]c1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]", ION),
    i(&["hexafluoroarsenate"], "F[As-](F)(F)(F)(F)F", ION),
    i(&["hexachloroantimonate"], "Cl[Sb-](Cl)(Cl)(Cl)(Cl)Cl", ION),
    i(&["hexafluoroantimonate"], "F[Sb-](F)(F)(F)(F)F", ION),
    IonDef { dialects: sets::NOT_PIN, ..i(&["hydrochloride"], "Cl", Adduct) },
    IonDef { dialects: sets::NOT_PIN, ..i(&["hydrobromide"], "Br", Adduct) },
    IonDef { dialects: sets::NOT_PIN, ..i(&["hydroiodide"], "I", Adduct) },
    IonDef { dialects: sets::NOT_PIN, ..i(&["hydrofluoride"], "F", Adduct) },
];

/// 橋の酸素を替えたポリリン酸の接頭辞と、リンの間の原子 (P-67.2.2.2)。
const BRIDGED: &[(&str, &[&str])] = &[
    ("2-imidodi", &["N"]),
    ("2-thiodi", &["S"]),
    ("2-imidotri", &["N", "O"]),
    ("4-imidotri", &["O", "N"]),
    ("2,4-diimidotri", &["N", "N"]),
    ("2-thiotri", &["S", "O"]),
    ("4-thiotri", &["O", "S"]),
    ("2,4-dithiotri", &["S", "S"]),
];

const HYDROGENS: [&str; 7] = ["hydrogen", "dihydrogen", "trihydrogen", "tetrahydrogen", "pentahydrogen", "hexahydrogen", "heptahydrogen"];

/// `trihydrogen 2-imidodiphosphate` など。
fn bridged_ions() -> Vec<IonDef> {
    let mut v = vec![];
    for (pre, bridges) in BRIDGED {
        let sites = bridges.len() + 3;
        for h in 0..sites {
            // リンごとの負電荷の数。`diphosphate`, `triphosphate` の表と同じく、両端から先に水素を付けて片寄らせない
            let left: &[usize] = match (bridges.len(), sites - h) {
                (1, 4) => &[2, 2],
                (1, 3) => &[2, 1],
                (1, 2) => &[1, 1],
                (1, _) => &[1, 0],
                (_, 5) => &[2, 1, 2],
                (_, 4) => &[2, 1, 1],
                (_, 3) => &[2, 0, 1],
                (_, 2) => &[1, 0, 1],
                _ => &[1, 0, 0],
            };
            let o = |k: usize, i: usize| if i < left[k] { "[O-]" } else { "O" };
            let mut smiles = format!("{}P(=O)({})", o(0, 0), o(0, 1));
            for (k, b) in bridges.iter().enumerate() {
                smiles += &format!("{b}P(=O)({})", o(k + 1, 0));
            }
            smiles += o(bridges.len(), 1);
            let name = if h == 0 { format!("{pre}phosphate") } else { format!("{} {pre}phosphate", HYDROGENS[h - 1]) };
            let names: &'static [&'static str] = Box::leak(Box::new([&*Box::leak(name.into_boxed_str())]));
            v.push(i(names, Box::leak(smiles.into_boxed_str()), ION));
        }
    }
    v
}

/// `diphosphate` … `hexaphosphate`, `2-imidotriphosphate` のリンの間の原子。
pub fn polyphosphate(w: &str) -> Option<Vec<&'static str>> {
    let w = w.strip_suffix("phosphate")?;
    if let Some(b) = BRIDGED.iter().find(|b| b.0 == w) {
        return Some(b.1.to_vec());
    }
    ["di", "tri", "tetra", "penta", "hexa"].iter().position(|m| w == *m).map(|k| vec!["O"; k + 1])
}
