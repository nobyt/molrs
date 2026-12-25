//! 周期表: 元素記号と原子番号の対応。

/// 原子番号順の元素記号 (index = Z - 1)。
pub const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

/// 元素記号 (正しい大文字小文字) から原子番号を返す。未知なら None。
pub fn atomic_number(symbol: &str) -> Option<u8> {
    SYMBOLS
        .iter()
        .position(|&s| s == symbol)
        .map(|i| (i + 1) as u8)
}

/// Pyykkö (2009) の単結合共有結合半径 (Å、index = Z - 1)。
const COVALENT_RADII: [f64; 118] = [
    0.32, 0.46, 1.33, 1.02, 0.85, 0.75, 0.71, 0.63, 0.64, 0.67, 1.55, 1.39, 1.26, 1.16, 1.11, 1.03,
    0.99, 0.96, 1.96, 1.71, 1.48, 1.36, 1.34, 1.22, 1.19, 1.16, 1.11, 1.10, 1.12, 1.18, 1.24, 1.21,
    1.21, 1.16, 1.14, 1.17, 2.10, 1.85, 1.63, 1.54, 1.47, 1.38, 1.28, 1.25, 1.25, 1.20, 1.28, 1.36,
    1.42, 1.40, 1.40, 1.36, 1.33, 1.31, 2.32, 1.96, 1.80, 1.63, 1.76, 1.74, 1.73, 1.72, 1.68, 1.69,
    1.68, 1.67, 1.66, 1.65, 1.64, 1.70, 1.62, 1.52, 1.46, 1.37, 1.31, 1.29, 1.22, 1.23, 1.24, 1.33,
    1.44, 1.44, 1.51, 1.45, 1.47, 1.42, 2.23, 2.01, 1.86, 1.75, 1.69, 1.70, 1.71, 1.72, 1.66, 1.66,
    1.68, 1.68, 1.65, 1.67, 1.73, 1.76, 1.61, 1.57, 1.49, 1.43, 1.41, 1.34, 1.29, 1.28, 1.21, 1.22,
    1.36, 1.43, 1.62, 1.75, 1.65, 1.57,
];

/// 単結合の共有結合半径 (Å)。原子番号 0 (`*`) や範囲外は炭素の値。
pub fn covalent_radius(atomic_num: u8) -> f64 {
    COVALENT_RADII
        .get((atomic_num as usize).wrapping_sub(1))
        .copied()
        .unwrap_or(0.75)
}

/// SMILES で芳香族小文字表記が許される元素 (小文字表記) → 正規記号。
/// OpenSMILES: b, c, n, o, p, s, se, as (+ RDKit が受理する te)。
pub fn aromatic_symbol(lower: &str) -> Option<&'static str> {
    match lower {
        "b" => Some("B"),
        "c" => Some("C"),
        "n" => Some("N"),
        "o" => Some("O"),
        "p" => Some("P"),
        "s" => Some("S"),
        "si" => Some("Si"),
        "se" => Some("Se"),
        "as" => Some("As"),
        "te" => Some("Te"),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atomic_numbers() {
        assert_eq!(atomic_number("H"), Some(1));
        assert_eq!(atomic_number("C"), Some(6));
        assert_eq!(atomic_number("Cl"), Some(17));
        assert_eq!(atomic_number("Se"), Some(34));
        assert_eq!(atomic_number("Og"), Some(118));
        assert_eq!(atomic_number("Xx"), None);
        assert_eq!(atomic_number("c"), None); // 小文字は aromatic_symbol の担当
    }

    #[test]
    fn aromatic_symbols() {
        assert_eq!(aromatic_symbol("c"), Some("C"));
        assert_eq!(aromatic_symbol("se"), Some("Se"));
        assert_eq!(aromatic_symbol("te"), Some("Te"));
        assert_eq!(aromatic_symbol("cl"), None);
        assert_eq!(aromatic_symbol("C"), None);
    }
}
