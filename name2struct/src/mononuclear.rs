//! 原子 1 つ (と H) だけの化学種の名前: 元素・単原子イオン・単核の水素化物とそのイオン。
//!
//! 書き方は 3 通り。どれも質量数 `(77Se)` を前に付けられる。
//!
//! - 元素名と電荷: `radon`, `antimony(3+)`, `hydrogen(1-)`
//! - 母体水素化物の語尾: `lambda2-silane` (SiH2), `sulfanylium` (SH+), `stannanediylium` (SnH2 2+)
//! - 水素化物の母体名のない元素: `dihydridoplatinum`, `hydridorhodium(2+)`

use crate::structure::Atom;

const ELEMENTS: &[(&str, &str)] = &[
    ("H", "hydrogen"), ("He", "helium"), ("Li", "lithium"), ("Be", "beryllium"), ("B", "boron"), ("C", "carbon"),
    ("N", "nitrogen"), ("O", "oxygen"), ("F", "fluorine"), ("Ne", "neon"), ("Na", "sodium"), ("Mg", "magnesium"),
    ("Al", "aluminum"), ("Si", "silicon"), ("P", "phosphorus"), ("S", "sulfur"), ("Cl", "chlorine"), ("Ar", "argon"),
    ("K", "potassium"), ("Ca", "calcium"), ("Sc", "scandium"), ("Ti", "titanium"), ("V", "vanadium"), ("Cr", "chromium"),
    ("Mn", "manganese"), ("Fe", "iron"), ("Co", "cobalt"), ("Ni", "nickel"), ("Cu", "copper"), ("Zn", "zinc"),
    ("Ga", "gallium"), ("Ge", "germanium"), ("As", "arsenic"), ("Se", "selenium"), ("Br", "bromine"), ("Kr", "krypton"),
    ("Rb", "rubidium"), ("Sr", "strontium"), ("Y", "yttrium"), ("Zr", "zirconium"), ("Nb", "niobium"), ("Mo", "molybdenum"),
    ("Tc", "technetium"), ("Ru", "ruthenium"), ("Rh", "rhodium"), ("Pd", "palladium"), ("Ag", "silver"), ("Cd", "cadmium"),
    ("In", "indium"), ("Sn", "tin"), ("Sb", "antimony"), ("Te", "tellurium"), ("I", "iodine"), ("Xe", "xenon"),
    ("Cs", "cesium"), ("Ba", "barium"), ("La", "lanthanum"), ("Ce", "cerium"), ("Pr", "praseodymium"), ("Nd", "neodymium"),
    ("Pm", "promethium"), ("Sm", "samarium"), ("Eu", "europium"), ("Gd", "gadolinium"), ("Tb", "terbium"), ("Dy", "dysprosium"),
    ("Ho", "holmium"), ("Er", "erbium"), ("Tm", "thulium"), ("Yb", "ytterbium"), ("Lu", "lutetium"), ("Hf", "hafnium"),
    ("Ta", "tantalum"), ("W", "tungsten"), ("Re", "rhenium"), ("Os", "osmium"), ("Ir", "iridium"), ("Pt", "platinum"),
    ("Au", "gold"), ("Hg", "mercury"), ("Tl", "thallium"), ("Pb", "lead"), ("Bi", "bismuth"), ("Po", "polonium"),
    ("At", "astatine"), ("Rn", "radon"), ("Fr", "francium"), ("Ra", "radium"), ("Ac", "actinium"), ("Th", "thorium"),
    ("Pa", "protactinium"), ("U", "uranium"), ("Np", "neptunium"), ("Pu", "plutonium"), ("Am", "americium"), ("Cm", "curium"),
    ("Bk", "berkelium"), ("Cf", "californium"), ("Es", "einsteinium"), ("Fm", "fermium"), ("Md", "mendelevium"), ("No", "nobelium"),
    ("Lr", "lawrencium"), ("Rf", "rutherfordium"), ("Db", "dubnium"), ("Sg", "seaborgium"), ("Bh", "bohrium"), ("Hs", "hassium"),
    ("Mt", "meitnerium"), ("Ds", "darmstadtium"), ("Rg", "roentgenium"), ("Cn", "copernicium"), ("Nh", "nihonium"), ("Fl", "flerovium"),
    ("Mc", "moscovium"), ("Lv", "livermorium"), ("Ts", "tennessine"), ("Og", "oganesson"),
];

/// 母体水素化物の語幹 (`…e` で水素化物) と標準の結合数。
const HYDRIDES: &[(&str, &str, i32)] = &[
    ("B", "boran", 3), ("Al", "aluman", 3), ("Ga", "gallan", 3), ("In", "indigan", 3), ("Tl", "thallan", 3),
    ("C", "methan", 4), ("Si", "silan", 4), ("Ge", "german", 4), ("Sn", "stannan", 4), ("Pb", "plumban", 4),
    ("N", "azan", 3), ("P", "phosphan", 3), ("As", "arsan", 3), ("Sb", "stiban", 3), ("Bi", "bismuthan", 3),
    ("O", "oxidan", 2), ("S", "sulfan", 2), ("Se", "selan", 2), ("Te", "tellan", 2), ("Po", "polan", 2),
    ("F", "fluoran", 1), ("Cl", "chloran", 1), ("Br", "broman", 1), ("I", "iodan", 1), ("At", "astatan", 1),
];

const MULT: &[&str] = &["", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona"];

/// 語尾、H の増減、電荷。
const ENDINGS: &[(&str, i32, i32)] = &[
    ("e", 0, 0),
    ("ium", 1, 1),
    ("ediium", 2, 2),
    ("ylium", -1, 1),
    ("ediylium", -2, 2),
    ("etriylium", -3, 3),
    ("ide", -1, -1),
    ("ediide", -2, -2),
    ("etriide", -3, -3),
    ("uide", 1, -1),
    ("ediuide", 2, -2),
    ("etriuide", 3, -3),
];

/// 元素の英語名。
pub fn element_name(symbol: &str) -> Option<&'static str> {
    ELEMENTS.iter().find(|x| x.0 == symbol).map(|x| x.1)
}

/// 1 原子の化学種 (電荷 `charge`、水素 `hydrogens` 個) の名前。表せなければ None。
pub fn name(symbol: &str, isotope: Option<u16>, charge: i32, hydrogens: i32) -> Option<String> {
    let mass = isotope.map(|m| format!("({m}{symbol})")).unwrap_or_default();
    let element = element_name(symbol)?;
    let q = match charge {
        0 => String::new(),
        q if q > 0 => format!("({q}+)"),
        q => format!("({}-)", -q),
    };
    if hydrogens == 0 {
        return Some(format!("{mass}{element}{q}"));
    }
    if let Some(&(_, stem, std)) = HYDRIDES.iter().find(|x| x.0 == symbol) {
        // λ を書かずに済む語尾を先に
        let base = |e: &(&str, i32, i32)| hydrogens - e.1;
        let fit: Vec<_> = ENDINGS.iter().filter(|e| e.2 == charge && base(e) > 0).collect();
        let e = fit.iter().find(|e| base(e) == std).or(fit.first())?;
        // GeH5+ は標準の書き方だと元素名の germanium になる
        let taken = ELEMENTS.iter().any(|x| x.1.strip_prefix(stem) == Some(e.0));
        let lambda = if base(e) == std && !taken { String::new() } else { format!("lambda{}-", base(e)) };
        return Some(format!("{mass}{lambda}{stem}{}", e.0));
    }
    let n = MULT.get(usize::try_from(hydrogens).ok()?.checked_sub(1)?)?;
    Some(format!("{mass}{n}hydrido{element}{q}"))
}

/// 名前全体が 1 原子の化学種なら、その原子。分子 (`oxygen`, `iodine`) や塩の中の金属の
/// 書き方と紛れる、質量数も電荷もない元素名は `bare` のときだけ読む。
pub fn read(name: &str, bare: bool) -> Option<Atom> {
    let lc = name.trim().to_ascii_lowercase().replace('\u{3bb}', "lambda");
    let mut rest = lc.as_str();
    let mut mass = None;
    if let Some((iso, r)) = rest.strip_prefix('(').and_then(|r| r.split_once(')')) {
        let k = iso.find(|c: char| !c.is_ascii_digit())?;
        mass = Some((iso[..k].parse::<u16>().ok()?, iso[k..].to_string()));
        rest = r;
    }
    let (symbol, charge, hydrogens) = read_element(rest, bare || mass.is_some()).or_else(|| read_hydride(rest))?;
    if mass.as_ref().is_some_and(|m| !m.1.eq_ignore_ascii_case(symbol)) {
        return None;
    }
    Some(Atom {
        element: symbol.into(),
        isotope: mass.map(|m| m.0),
        charge: i8::try_from(charge).ok()?,
        hydrogens: u8::try_from(hydrogens).ok()?,
        radical: 0,
        lambda: None,
    })
}

fn read_element(text: &str, bare: bool) -> Option<(&'static str, i32, i32)> {
    let (body, charge) = match text.strip_suffix(')').and_then(|t| t.rsplit_once('(')) {
        Some((b, "0")) => (b, Some(0)),
        Some((b, q)) => {
            let sign = if q.ends_with('+') { 1 } else { -1 };
            (b, Some(sign * q.strip_suffix(['+', '-'])?.parse::<i32>().ok()?))
        }
        None => (text, None),
    };
    let (n, element) = match body.split_once("hydrido") {
        Some((m, e)) => (MULT.iter().position(|x| *x == m)? as i32 + 1, e),
        None => (0, body),
    };
    let &(symbol, _) = ELEMENTS.iter().find(|x| x.1 == element)?;
    (n > 0 || charge.is_some() || bare).then_some((symbol, charge.unwrap_or(0), n))
}

fn read_hydride(text: &str) -> Option<(&'static str, i32, i32)> {
    // `germanium` は GeH5+ ではなく元素名
    if ELEMENTS.iter().any(|x| x.1 == text) {
        return None;
    }
    let (lambda, body) = match text.strip_prefix("lambda") {
        Some(t) => {
            let (n, b) = t.split_once('-')?;
            (Some(n.parse::<i32>().ok()?), b)
        }
        None => (None, text),
    };
    let (&(symbol, _, std), ending) = HYDRIDES.iter().find_map(|h| Some((h, body.strip_prefix(h.1)?)))?;
    let &(_, dh, charge) = ENDINGS.iter().find(|e| e.0 == ending)?;
    let h = lambda.unwrap_or(std) + dh;
    (h >= 0).then_some((symbol, charge, h))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_reads_back() {
        for (s, m, q, h, n) in [
            ("Rn", None, 0, 0, "radon"),
            ("Sb", None, 3, 0, "antimony(3+)"),
            ("O", Some(14), 0, 0, "(14O)oxygen"),
            ("S", None, 1, 1, "sulfanylium"),
            ("S", None, 1, 3, "sulfanium"),
            ("Si", None, 0, 2, "lambda2-silane"),
            ("Si", None, 1, 1, "lambda2-silanylium"),
            ("Sn", None, 2, 2, "stannanediylium"),
            ("Al", None, -1, 4, "alumanuide"),
            ("Al", None, -3, 6, "alumanetriuide"),
            ("C", Some(13), -1, 3, "(13C)methanide"),
            ("Pt", None, 0, 2, "dihydridoplatinum"),
            ("Rh", None, 2, 1, "hydridorhodium(2+)"),
        ] {
            assert_eq!(name(s, m, q, h).as_deref(), Some(n));
            let a = read(n, true).unwrap();
            assert_eq!((a.element.as_str(), a.isotope, i32::from(a.charge), i32::from(a.hydrogens)), (s, m, q, h), "{n}");
        }
        assert_eq!(read("(13C)silane", true), None);
        assert_eq!(read("oxygen", false), None);
        assert_eq!(read("silyl", true), None);
        assert_eq!(read("germanium", false), None);
        assert_eq!(read("germanium", true).map(|a| a.hydrogens), Some(0));
    }

    #[test]
    fn every_name_reads_back_as_the_same_atom() {
        for &(s, _) in ELEMENTS {
            for q in -3..=6 {
                for h in 0..=7 {
                    let Some(n) = name(s, Some(300), q, h) else { continue };
                    let a = read(&n, false).unwrap_or_else(|| panic!("{n}"));
                    assert_eq!((a.element.as_str(), i32::from(a.charge), i32::from(a.hydrogens)), (s, q, h), "{n}");
                }
            }
        }
    }
}
