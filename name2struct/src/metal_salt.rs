//! 金属塩の名前: 陰イオンの成分と金属イオンに分ける。

use crate::{BuildError, build, structure};

/// 末尾の `sodium salt`, `, disodium salt`, `potassium salt` を外す (元素, 電荷, 個数)。
pub(crate) fn split_metal_salt(t: &str) -> (&str, Option<(&'static str, i8, u32)>) {
    const METALS: &[(&str, &str, i8)] = &[
        ("sodium", "Na", 1),
        ("potassium", "K", 1),
        ("lithium", "Li", 1),
        ("cesium", "Cs", 1),
        ("caesium", "Cs", 1),
        ("rubidium", "Rb", 1),
        ("silver", "Ag", 1),
        ("calcium", "Ca", 2),
        ("magnesium", "Mg", 2),
        ("barium", "Ba", 2),
        ("strontium", "Sr", 2),
        ("zinc", "Zn", 2),
    ];
    let lo = t.to_ascii_lowercase();
    let Some(rest) = lo.strip_suffix(" salt") else { return (t, None) };
    for &(name, el, q) in METALS {
        for (pre, mult) in [("", 1u32), ("mono", 1), ("di", 2), ("tri", 3)] {
            let w = format!("{pre}{name}");
            if let Some(head) = rest.strip_suffix(w.as_str()) {
                if head.ends_with(' ') {
                    let body = t[..head.len()].trim_end().trim_end_matches(',');
                    if !body.is_empty() {
                        return (body, Some((el, q, mult)));
                    }
                }
            }
        }
    }
    (t, None)
}

/// 中性の成分 1 つから H+ を除き、金属イオンを加える。比 `(2:1)` は (有機, 金属) の個数。
pub(crate) fn metal_salt_components(built: &mut build::Built, elem: &str, q: i8, mult: u32, ratio: Option<Vec<u32>>) -> Result<(), BuildError> {
    let comps = &mut built.structure.components;
    if comps.len() != 1 || comps[0].charge() != 0 {
        return Err(BuildError::Semantic("metal salt needs one neutral compound".into()));
    }
    let (n_org, n_metal) = match ratio.as_deref() {
        Some([a, b]) => (*a, *b),
        Some(_) => return Err(BuildError::Semantic("salt ratio".into())),
        None => (1, mult),
    };
    let total = q as u32 * n_metal;
    if n_org == 0 || !total.is_multiple_of(n_org) {
        return Err(BuildError::Semantic("salt charge does not divide".into()));
    }
    let k = (total / n_org) as usize;
    let sites = acidic_sites(&comps[0]);
    if sites.len() < k {
        return Err(BuildError::Semantic("not enough acidic hydrogens for the salt".into()));
    }
    for &a in &sites[..k] {
        comps[0].atoms[a].hydrogens -= 1;
        comps[0].atoms[a].charge -= 1;
    }
    comps[0].count = n_org;
    comps.push(structure::Component {
        atoms: vec![structure::Atom { element: elem.to_string(), isotope: None, charge: q, hydrogens: 0, radical: 0, lambda: None }],
        count: n_metal,
        ..Default::default()
    });
    Ok(())
}

/// H を持つヘテロ原子を酸性の強い順に: S/P の酸 OH, カルボン酸 OH, ヒドロキサム酸 OH,
/// スルホンアミド・イミドの NH, sp2 炭素の OH (フェノール・エノール), SH, その他の OH。
pub(crate) fn acidic_sites(c: &structure::Component) -> Vec<usize> {
    let nb = |a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    let has_oxo = |x: usize| nb(x).iter().any(|&(y, o)| o == 2 && matches!(c.atoms[y].element.as_str(), "O" | "S"));
    let has_double = |x: usize| nb(x).iter().any(|&(_, o)| o == 2);
    let mut scored: Vec<(u8, usize)> = Vec::new();
    for (i, a) in c.atoms.iter().enumerate() {
        if a.hydrogens == 0 || a.charge != 0 {
            continue;
        }
        let ns = nb(i);
        let score = match a.element.as_str() {
            "O" => {
                if ns.iter().any(|&(y, _)| matches!(c.atoms[y].element.as_str(), "S" | "P" | "Se" | "As") && has_oxo(y)) {
                    1
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "C" && has_oxo(y)) {
                    2
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "N" && nb(y).iter().any(|&(z, _)| z != i && c.atoms[z].element == "C" && has_oxo(z))) {
                    3
                } else if ns.iter().any(|&(y, _)| c.atoms[y].element == "C" && has_double(y)) {
                    5
                } else {
                    8
                }
            }
            "N" => {
                let acyl = ns.iter().filter(|&&(y, _)| matches!(c.atoms[y].element.as_str(), "C" | "S") && has_oxo(y)).count();
                let sulfonyl = ns.iter().any(|&(y, _)| c.atoms[y].element == "S" && has_oxo(y));
                if sulfonyl || acyl >= 2 {
                    4
                } else {
                    continue;
                }
            }
            "S" => 6,
            _ => continue,
        };
        scored.push((score, i));
    }
    scored.sort();
    scored.into_iter().map(|(_, i)| i).collect()
}

/// `... sulfate (2:1)` → (`... sulfate`, [2, 1])。比は 2 項以上で各項 1..=9。
pub(crate) fn split_ratio(t: &str) -> (&str, Option<Vec<u32>>) {
    let Some(inner) = t.strip_suffix(')') else { return (t, None) };
    let Some(k) = inner.rfind(" (") else { return (t, None) };
    let terms: Vec<&str> = inner[k + 2..].split(':').collect();
    if terms.len() < 2 || !terms.iter().all(|s| s.len() == 1 && s.as_bytes()[0].is_ascii_digit() && *s != "0") {
        return (t, None);
    }
    let body = t[..k].trim_end_matches(',');
    (body, Some(terms.iter().map(|s| s.parse().unwrap_or(1)).collect()))
}
