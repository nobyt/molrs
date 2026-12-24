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
    if m.atoms.iter().any(|a| a.iso.is_some() || a.rad > 0) {
        return None;
    }
    if let [a] = &m.atoms[..] {
        if let Some(n) = metal(&a.el).filter(|_| a.h == 0) {
            return Some(if a.q == 0 { n.to_string() } else if a.q > 0 { format!("{n}({}+)", a.q) } else { return None });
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
    if m.atoms.len() == 2 && m.atoms[0].el == m.atoms[1].el && m.atoms.iter().all(|a| a.h == 0 && a.q == 0) {
        let t = match m.el(0) { "F" => "difluorine", "Cl" => "dichlorine", "Br" => "dibromine", "I" => "diiodine", "O" if m.order(0, 1) == 2 => "dioxygen", "N" if m.order(0, 1) == 3 => "dinitrogen", _ => return None };
        return Some(t.into());
    }
    let t = match (m.el(c), m.atoms[c].q, l.join(" ").as_str()) {
        ("P", -1, "-F -F -F -F -F -F") => "hexafluorophosphate",
        ("Sb", -1, "-F -F -F -F -F -F") => "hexafluoroantimonate",
        ("As", -1, "-F -F -F -F -F -F") => "hexafluoroarsenate",
        ("Cl", 0, "-O- =O =O =O") => "perchlorate",
        ("N", 1, "-O- -O- =O") => "nitrate",
        ("N", 1, "-OH -O- =O" | "-O- -OH =O") => "nitric acid",
        ("I", -1, "-I -I") => "triiodanide",
        ("N", 1, "=N- =N-") => "azide",
        ("C", 0, "=O =O") => "carbon dioxide",
        ("S", 0, "=O =O") => "sulfur dioxide",
        ("N", 0, "-SH") | ("S", 0, "-NH") => "thiohydroxylamine",
        ("C", -1, "#N") | ("N", 0, "#C-") => "cyanide",
        ("C", 0, "#N -O-" | "-O- #N") => "cyanate",
        ("C", 0, "#N -S-" | "-S- #N") => "thiocyanate",
        ("N", 0, "-O- =O") => "nitrite",
        ("S", 0, "=O =O =O") => "sulfur trioxide",
        ("S", 0, "=O") | ("O", 0, "=S") => "sulfur monoxide",
        ("I", 0, "-Cl") | ("Cl", 0, "-I") => "iodine monochloride",
        ("Mn", 0, "-O- -O- =O =O") => "manganate",
        ("Mn", 0, "-O- =O =O =O") => "permanganate",
        _ => return None,
    };
    Some(t.into())
}
