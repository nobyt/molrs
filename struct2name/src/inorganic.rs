//! 単原子イオン・小さい無機物・付加物の名前。

use crate::mol::Mol;

const METALS: &[(&str, &str)] = &[
    ("Li", "lithium"), ("Na", "sodium"), ("K", "potassium"), ("Rb", "rubidium"), ("Cs", "cesium"), ("Ag", "silver"), ("Mg", "magnesium"),
    ("Ca", "calcium"), ("Sr", "strontium"), ("Ba", "barium"), ("Zn", "zinc"), ("Be", "beryllium"), ("Cu", "copper"), ("Fe", "iron"),
    ("Co", "cobalt"), ("Ni", "nickel"), ("Mn", "manganese"), ("Cr", "chromium"), ("Cd", "cadmium"), ("Hg", "mercury"), ("Pb", "lead"),
    ("Sn", "tin"), ("Ga", "gallium"), ("In", "indium"), ("Tl", "thallium"), ("Bi", "bismuth"), ("Sc", "scandium"), ("Y", "yttrium"),
    ("La", "lanthanum"), ("Ce", "cerium"), ("Eu", "europium"), ("Gd", "gadolinium"), ("Tb", "terbium"), ("Yb", "ytterbium"),
    ("Pr", "praseodymium"), ("Nd", "neodymium"), ("Sm", "samarium"), ("Dy", "dysprosium"), ("Ho", "holmium"), ("Er", "erbium"),
    ("Tm", "thulium"), ("Lu", "lutetium"), ("Ti", "titanium"), ("Zr", "zirconium"), ("Hf", "hafnium"), ("V", "vanadium"),
    ("Mo", "molybdenum"), ("W", "tungsten"), ("Ru", "ruthenium"), ("Rh", "rhodium"), ("Pd", "palladium"), ("Os", "osmium"),
    ("Ir", "iridium"), ("Pt", "platinum"), ("Au", "gold"), ("Al", "aluminum"), ("Nb", "niobium"), ("Ta", "tantalum"), ("Re", "rhenium"),
    ("Pm", "promethium"), ("Tc", "technetium"), ("Ra", "radium"), ("Fr", "francium"), ("Ac", "actinium"), ("Th", "thorium"), ("Pa", "protactinium"), ("U", "uranium"), ("Np", "neptunium"), ("Pu", "plutonium"), ("Am", "americium"), ("Cm", "curium"), ("Bk", "berkelium"), ("Cf", "californium"), ("Es", "einsteinium"), ("Fm", "fermium"), ("Md", "mendelevium"), ("No", "nobelium"), ("Lr", "lawrencium"), ("Rf", "rutherfordium"),
];

pub fn metal(el: &str) -> Option<&'static str> {
    METALS.iter().find(|x| x.0 == el).map(|x| x.1)
}

/// 金属の基の語幹 (`mercur|io`, `sod|io`, `tungsten|iylidene`)。
pub fn metal_stem(name: &str) -> &str {
    match name {
        "mercury" => "mercur",
        "iron" => "ferr",
        "copper" => "cupr",
        "silver" => "argent",
        "gold" => "aur",
        "manganese" => "mangan",
        n => n.strip_suffix("ium").or(n.strip_suffix("um")).unwrap_or(n),
    }
}

/// 同位体のないときは [`crate::name::Namer`] が付ける、オキソ酸の陰イオンの名前。
fn oxoanion(m: &Mol) -> Option<String> {
    let mut all: Vec<(&str, u8)> = m.atoms.iter().map(|a| (a.el.as_str(), a.h)).collect();
    all.sort();
    if all == [("C", 0), ("N", 0), ("N", 2)] && m.atoms.iter().all(|a| a.q == 0) {
        return Some("cyanamide".into());
    }
    let c = (0..m.atoms.len()).find(|&a| m.el(a) != "O")?;
    let q: i32 = m.atoms.iter().map(|a| i32::from(a.q)).sum();
    let oxo = m.adj[c].len() + 1 == m.atoms.len() && m.atoms[c].h == 0 && m.adj[c].iter().all(|x| m.el(x.0) == "O");
    let h: u8 = m.atoms.iter().map(|a| a.h).sum();
    Some(match (oxo, m.el(c), m.adj[c].len(), q, h) {
        (true, "C", 3, -2, 0) => "carbonate",
        (true, "C", 3, 0, 2) => "carbonic acid",
        (true, "S", 4, -2, 0) => "sulfate",
        (true, "S", 4, 0, 2) => "sulfuric acid",
        (true, "P", 4, -3, 0) => "phosphate",
        (true, "P", 4, 0, 3) => "phosphoric acid",
        (true, "Se", 3, -2, 0) => "selenite",
        _ => return None,
    }.into())
}

/// 同じカルコゲンだけの鎖の陰イオン: `superoxide`, `trisulfanide` (HSSS⁻), `tetrasulfanediide` (⁻SSSS⁻)。
fn chain_anion(m: &Mol) -> Option<&'static str> {
    let n = m.atoms.len();
    let el = m.atoms.first()?.el.as_str();
    let same = m.atoms.iter().all(|a| a.el == el && a.iso.is_none());
    if n < 2 || !same || (0..n).any(|a| m.adj[a].iter().any(|b| b.1 != 1)) {
        return None;
    }
    let ends: Vec<usize> = (0..n).filter(|&a| m.adj[a].len() == 1).collect();
    let middle = (0..n).filter(|a| !ends.contains(a)).all(|a| m.adj[a].len() == 2 && (m.atoms[a].q, m.atoms[a].h, m.atoms[a].rad) == (0, 0, 0));
    let &[x, y] = &ends[..] else { return None };
    let state = |a: usize| (m.atoms[a].q, m.atoms[a].h, m.atoms[a].rad);
    let (x, y) = (state(x).min(state(y)), state(x).max(state(y)));
    if !middle || x != (-1, 0, 0) {
        return None;
    }
    Some(match (el, n, y) {
        ("O", 2, (0, 0, 1)) => "superoxide",
        ("S", 2, (0, 1, 0)) => "disulfanide",
        ("S", 3, (0, 1, 0)) => "trisulfanide",
        ("S", 4, (0, 1, 0)) => "tetrasulfanide",
        ("S", 5, (0, 1, 0)) => "pentasulfanide",
        ("Se", 2, (0, 1, 0)) => "diselanide",
        ("S", 3, (-1, 0, 0)) => "trisulfanediide",
        ("S", 4, (-1, 0, 0)) => "tetrasulfanediide",
        ("S", 5, (-1, 0, 0)) => "pentasulfanediide",
        ("S", 6, (-1, 0, 0)) => "hexasulfanediide",
        _ => return None,
    })
}

/// 成分が表にあるもの (1 原子か、決まった小分子) ならその名前。
pub fn name(m: &Mol) -> Option<String> {
    // 水素分子の同位体
    if m.atoms.iter().all(|a| a.el == "H" && a.q == 0) {
        let mut v: Vec<u16> = m.atoms.iter().flat_map(|a| std::iter::once(a.iso.unwrap_or(1)).chain(std::iter::repeat_n(1, a.h as usize))).collect();
        v.sort();
        match v[..] {
            [2, 2] => return Some("deuterium".into()),
            [1, 2] => return Some("deuterium hydride".into()),
            [1, 3] => return Some("tritium hydride".into()),
            [3, 3] => return Some("tritium".into()),
            _ => {}
        }
    }
    if let Some(t) = chain_anion(m) {
        return Some(t.into());
    }
    // `(99Tc)technetium(4+)`
    if let [a] = &m.atoms[..] {
        if let (Some(i), Some(n), 0) = (a.iso, metal(&a.el), a.h) {
            let q = match a.q { 0 => String::new(), q if q > 0 => format!("({q}+)"), _ => return None };
            return Some(format!("({i}{}){n}{q}", a.el));
        }
        // `(34S)sulfane`, `(29Si)silane`
        if let (Some(i), 0) = (a.iso, a.q) {
            let n = match (a.el.as_str(), a.h) {
                ("Si", 4) => "silane",
                ("Ge", 4) => "germane",
                ("Sn", 4) => "stannane",
                ("P", 3) => "phosphane",
                ("As", 3) => "arsane",
                ("S", 2) => "sulfane",
                ("Se", 2) => "selane",
                ("Te", 2) => "tellane",
                _ => return None,
            };
            return Some(format!("({i}{}){n}", a.el));
        }
    }
    // `sodium (18F)fluoride`, `(35S)sulfate`
    if m.atoms.iter().any(|a| a.iso.is_some()) {
        let mut plain = m.clone();
        plain.atoms.iter_mut().for_each(|a| a.iso = None);
        let base = name(&plain).or_else(|| oxoanion(&plain)).filter(|n| n == "cyanamide" || n.ends_with(" acid") || name2struct::lexicon::ISOTOPIC.contains(&n.as_str()))?;
        // どの N か決まらない
        if base == "azide" && m.atoms.iter().any(|a| a.iso != m.atoms[0].iso) {
            return None;
        }
        let mut by: std::collections::BTreeMap<(&str, u16), usize> = Default::default();
        for a in &m.atoms {
            if let Some(i) = a.iso {
                *by.entry((&a.el, i)).or_default() += 1;
            }
        }
        let t: Vec<String> = by.iter().map(|((el, i), k)| format!("{i}{el}{}", if *k > 1 { k.to_string() } else { String::new() })).collect();
        return Some(format!("({}){base}", t.join(",")));
    }
    if m.atoms.iter().any(|a| a.rad > 0) {
        return None;
    }
    if let [a] = &m.atoms[..] {
        if let Some(n) = metal(&a.el).filter(|_| a.h == 0) {
            return Some(if a.q == 0 { n.to_string() } else if a.q > 0 { format!("{n}({}+)", a.q) } else { format!("{n}({}-)", -a.q) });
        }
        let t = match (a.el.as_str(), a.q, a.h) {
            ("F", -1, 0) => "fluoride",
            ("Cl", -1, 0) => "chloride",
            ("Br", -1, 0) => "bromide",
            ("I", -1, 0) => "iodide",
            ("F", 0, 1) => "hydrofluoride",
            ("Cl", 0, 1) => "hydrochloride",
            ("Br", 0, 1) => "hydrobromide",
            ("I", 0, 1) => "hydroiodide",
            ("O", 0, 2) => "hydrate",
            ("O", -1, 1) => "hydroxide",
            ("O", -2, 0) => "oxide",
            ("O", 1, 3) => "oxidanium",
            ("S", 0, 2) => "sulfane",
            ("S", -2, 0) => "sulfide",
            ("S", -1, 1) => "sulfanide",
            ("N", 0, 3) => "azane",
            ("N", 1, 4) => "azanium",
            ("H", 0, 1) => "molecular hydrogen",
            ("H", 1, 0) => "hydron",
            ("H", -1, 0) => "hydride",
            // `chlorine` は分子
            ("Cl", 0, 0) => "chloranyl",
            ("Br", 0, 0) => "bromanyl",
            ("I", 0, 0) => "iodanyl",
            ("B", 0, 0) => "boron",
            ("Si", 0, 0) => "silicon",
            ("Ge", 0, 0) => "germanium",
            ("Se", 0, 0) => "selenium",
            ("Te", 0, 0) => "tellurium",
            ("S", 0, 0) => "sulfur",
            ("P", 0, 0) => "phosphorus",
            ("As", 0, 0) => "arsenic",
            ("C", 0, 0) => "carbon",
            ("He", 0, 0) => "helium",
            ("Ne", 0, 0) => "neon",
            ("Ar", 0, 0) => "argon",
            ("Kr", 0, 0) => "krypton",
            ("Xe", 0, 0) => "xenon",
            ("Se", -2, 0) => "selenide",
            ("Te", -2, 0) => "telluride",
            ("N", -3, 0) => "azanetriide",
            ("N", -2, 1) => "azanediide",
            ("P", -3, 0) => "phosphanetriide",
            ("P", -2, 1) => "phosphanediide",
            ("P", -1, 2) => "phosphanide",
            ("As", -3, 0) => "arsanetriide",
            ("Sb", 0, 0) => "antimony",
            ("Si", 4, 0) => "silicon(4+)",
            ("Ge", 4, 0) => "germanium(4+)",
            ("P", 0, 3) => "phosphane",
            ("C", 0, 4) => "methane",
            ("P", 1, 4) => "phosphanium",
            ("N", -1, 2) => "azanide",
            ("B", -1, 4) => "boranuide",
            ("B", 0, 3) => "borane",
            ("Al", 0, 3) => "alumane",
            ("Ga", 0, 3) => "gallane",
            ("In", 0, 3) => "indigane",
            ("Tl", 0, 3) => "thallane",
            ("Bi", 0, 1) => "lambda1-bismuthane",
            ("Sn", 0, 1) => "lambda1-stannane",
            ("Sn", 0, 3) => "lambda3-stannane",
            ("Si", 0, 3) => "lambda3-silane",
            ("Pb", 0, 2) => "lambda2-plumbane",
            ("Sn", 0, 2) => "lambda2-stannane",
            ("Si", 0, 4) => "silane",
            ("Ge", 0, 4) => "germane",
            ("Sn", 0, 4) => "stannane",
            ("Pb", 0, 4) => "plumbane",
            ("As", 0, 3) => "arsane",
            ("Sb", 0, 3) => "stibane",
            ("Bi", 0, 3) => "bismuthane",
            ("Se", 0, 2) => "selane",
            ("I", 1, 2) => "iodanium",
            ("Br", 1, 2) => "bromanium",
            ("Cl", 1, 2) => "chloranium",
            ("Te", 0, 2) => "tellane",
            _ => return None,
        };
        return Some(t.into());
    }
    // 中心原子に末端の原子だけが付いたもの: (中心, 中心の電荷, 末端の原子の並び)
    let c = (0..m.atoms.len()).max_by_key(|&a| (m.adj[a].len(), m.el(a) != "O"))?;
    if m.adj[c].len() + 1 != m.atoms.len() {
        return None;
    }
    let mut l: Vec<String> = m.adj[c].iter().map(|&(b, o)| format!("{}{}{}", ["", "-", "=", "#"][o as usize & 3], m.el(b), if m.atoms[b].h > 0 { "H" } else if m.atoms[b].q < 0 { "-" } else { "" })).collect();
    l.sort();
    if m.atoms.len() == 2 && m.atoms.iter().all(|a| a.el == "H") {
        return Some("molecular hydrogen".into());
    }
    if m.atoms.len() == 2 && m.atoms.iter().all(|a| a.el == "O" && a.h == 1) {
        return Some("hydrogen peroxide".into());
    }
    if m.atoms.len() == 2 && m.order(0, 1) == 3 && m.atoms.iter().all(|a| a.h == 0) && [(0, 1), (1, 0)].iter().any(|&(a, b)| m.el(a) == "N" && m.atoms[a].q == 0 && m.el(b) == "O" && m.atoms[b].q == 1) {
        return Some("nitrosonium".into());
    }
    if m.atoms.len() == 2 && m.atoms[0].el == m.atoms[1].el && m.atoms.iter().all(|a| a.h == 0 && a.q == 0) {
        let t = match m.el(0) { "F" => "difluorine", "Cl" => "dichlorine", "Br" => "dibromine", "I" => "diiodine", "O" if m.order(0, 1) == 2 => "dioxygen", "S" if m.order(0, 1) == 2 => "disulfur", "N" if m.order(0, 1) == 3 => "dinitrogen", _ => return None };
        return Some(t.into());
    }
    if m.el(c) == "N" && m.atoms[c].h == 1 && m.atoms[c].q == 0 && l == ["=O"] {
        return Some("azanone".into());
    }
    let t = match (m.el(c), m.atoms[c].q, l.join(" ").as_str()) {
        ("N", 0, "-F -F -F") => "trifluoroazane",
        ("N", 0, "-Cl -Cl -Cl") => "trichloroazane",
        ("P", -1, "-F -F -F -F -F -F") => "hexafluorophosphate",
        ("Sb", -1, "-F -F -F -F -F -F") => "hexafluoroantimonate",
        ("As", -1, "-F -F -F -F -F -F") => "hexafluoroarsenate",
        ("Cl", 0, "-O- =O =O =O") => "perchlorate",
        ("N", 1, "-O- -O- =O") => "nitrate",
        ("N", 1, "-OH -O- =O" | "-O- -OH =O") => "nitric acid",
        ("I", -1, "-I -I") => "triiodanide",
        ("N", 1, "=N- =N-") => "azide",
        ("C", 0, "=O =O") => "carbon dioxide",
        ("C", -1, "#O") if m.atoms.iter().any(|a| a.q == 1) => "carbon monoxide",
        ("S", 0, "=O =O") => "sulfur dioxide",
        ("Se", 0, "=O =O") => "selenium dioxide",
        ("Se", 0, "=O =O =O") => "selenium trioxide",
        ("Te", 0, "=O =O =O") => "tellurium trioxide",
        ("P", 0, "-F -F -F =O") => "phosphoryl trifluoride",
        ("P", 0, "-Br -Br -Br =O") => "phosphoryl tribromide",
        ("P", 0, "-Cl -Cl -Cl =S") => "phosphorothioyl trichloride",
        ("P", 0, "-F -F -F =S") => "phosphorothioyl trifluoride",
        ("P", 0, "-Br -Br -Br =S") => "phosphorothioyl tribromide",
        ("S", 0, "-F -F =O") => "thionyl difluoride",
        ("S", 0, "-F -F =O =O") => "sulfuryl difluoride",
        ("S", 0, "-Cl -F =O =O") => "sulfuryl chloride fluoride",
        ("N", 0, "-SH") | ("S", 0, "-NH") => "thiohydroxylamine",
        ("C", -1, "#N") | ("N", 0, "#C-") => "cyanide",
        ("C", 0, "#N -O-" | "-O- #N") => "cyanate",
        ("C", 0, "#N -S-" | "-S- #N") => "thiocyanate",
        ("C", 0, "#N -OH" | "-OH #N") => "cyanic acid",
        ("C", 0, "#N -SH" | "-SH #N") => "thiocyanic acid",
        ("C", 0, "=N- =O" | "=O =N-") => "isocyanate",
        ("C", 0, "=N- =S" | "=S =N-") => "isothiocyanate",
        ("C", 0, "=NH =O" | "=O =NH") => "isocyanic acid",
        ("C", 0, "=NH =S" | "=S =NH") => "isothiocyanic acid",
        ("N", 1, "#N") => "diazynium",
        // P-65.5.3.3
        ("C", 0, "#N -F") => "carbononitridic fluoride",
        ("C", 0, "#N -Cl") => "carbononitridic chloride",
        ("C", 0, "#N -Br") => "carbononitridic bromide",
        ("C", 0, "#N -I") => "carbononitridic iodide",
        ("S", 0, "-Cl -Cl =O") => "thionyl dichloride",
        ("S", 0, "=S") => "disulfur",
        ("O", 1, "-O- =O") => "ozone",
        ("N", 1, "#N -O-") => "dinitrogen oxide",
        ("N", 1, "=N- =NH") => "hydrazoic acid",
        ("N", 0, "-O- =O") => "nitrite",
        ("S", 0, "=O =O =O") => "sulfur trioxide",
        ("S", 0, "=O") | ("O", 0, "=S") => "sulfur monoxide",
        ("I", 0, "-Cl") | ("Cl", 0, "-I") => "iodine monochloride",
        ("S", 0, "-O- -OH =O" | "-OH -O- =O") => "hydrogen sulfite",
        ("S", 0, "-O- -O- =O") => "sulfite",
        ("S", 0, "-Br -Br =O") => "thionyl dibromide",
        ("S", 0, "-Cl -Cl =O =O") => "sulfuryl dichloride",
        ("S", 0, "-OH -OH =O =S" | "-OH -SH =O =O") => return Some(if l.contains(&"=S".into()) { "thiosulfuric O-acid" } else { "thiosulfuric S-acid" }.into()),
        ("C", 0, "=S =S") => "carbon disulfide",
        ("C", 0, "=O =S") => "carbonyl sulfide",
        ("B", 0, "-OH -OH -OH") => "boric acid",
        ("B", 0, "-O- -O- -O-") => "borate",
        ("B", -1, "-F -F -F -F") => "tetrafluoroborate",
        ("Si", 0, "-O- -O- -O- -O-") => "silicate",
        ("S", 0, "-O- -O- =O =S") => "thiosulfate",
        ("P", 0, "-Cl -Cl -Cl =O") => "phosphoryl trichloride",
        ("Cl", 0, "-OH =O =O =O") => "perchloric acid",
        ("Cl", 0, "-OH =O =O") => "chloric acid",
        ("Cl", 0, "-OH =O") => "chlorous acid",
        ("Br", 0, "-OH =O =O =O") => "perbromic acid",
        ("Br", 0, "-OH =O =O") => "bromic acid",
        ("Br", 0, "-OH =O") => "bromous acid",
        ("I", 0, "-OH =O =O =O") => "periodic acid",
        ("I", 0, "-OH =O =O") => "iodic acid",
        ("I", 0, "-OH =O") => "iodous acid",
        ("Cl", 0, "-OH") | ("O", 0, "-Cl") if m.atoms[1 - c].h + m.atoms[c].h == 1 => "hypochlorous acid",
        ("Br", 0, "-OH") | ("O", 0, "-Br") if m.atoms[1 - c].h + m.atoms[c].h == 1 => "hypobromous acid",
        ("I", 0, "-OH") | ("O", 0, "-I") if m.atoms[1 - c].h + m.atoms[c].h == 1 => "hypoiodous acid",
        ("F", 0, "-OH") | ("O", 0, "-F") if m.atoms[1 - c].h + m.atoms[c].h == 1 => "hypofluorous acid",
        ("N", 0, "-OH =O") => "nitrous acid",
        ("Br", 0, "-O- =O") => "bromite",
        ("I", 0, "-O- =O") => "iodite",
        ("Br", 0, "-O- =O =O =O") => "perbromate",
        ("Cr", 0, "-O- -O- =O =O") => "chromate",
        ("Cr", 0, "-OH -OH =O =O") => "chromic acid",
        ("Mo", 0, "-O- -O- =O =O") => "molybdate",
        ("W", 0, "-O- -O- =O =O") => "tungstate",
        ("Re", 0, "-O- =O =O =O") => "perrhenate",
        ("Tc", 0, "-O- =O =O =O") => "pertechnetate",
        ("Cl", 0, "-O- =O =O") => "chlorate",
        ("Cl", 0, "-O- =O") => "chlorite",
        ("Br", 0, "-O- =O =O") => "bromate",
        ("I", 0, "-O- =O =O") => "iodate",
        ("I", 0, "-O- =O =O =O") => "periodate",
        ("O", -1, "-Cl") | ("Cl", 0, "-O-") => "hypochlorite",
        ("O", -1, "-Br") | ("Br", 0, "-O-") => "hypobromite",
        ("O", -1, "-I") | ("I", 0, "-O-") => "hypoiodite",
        ("N", 0, "-Cl =O") => "nitrosyl chloride",
        ("O", -1, "-O-") => "dioxidanediide",
        ("O", -1, "-OH") => "hydroperoxide",
        ("O", 0, "-O-") if m.atoms[c].h == 1 => "hydroperoxide",
        ("S", -1, "-S-") => "disulfanediide",
        ("Mn", 0, "-O- -O- =O =O") => "manganate",
        ("Mn", 0, "-O- =O =O =O") => "permanganate",
        _ => return None,
    };
    Some(t.into())
}
