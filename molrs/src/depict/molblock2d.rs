//! 2D V2000 MOL ブロック書き出し (D11)。
//!
//! くさびコード付き (wedge up = 1, down = 6; 方向は第 1 原子 = 細端から)。
//! 隠し H は出力せず可視原子のみを再番号付けする (読み手が暗黙 H を補う)。
//! ケクレ次数で書く (芳香族 4 は使わない — 読み手依存を減らす)。
//! RDKit での再認識 (CIPLabeler round-trip, D13) の入出力に使う。

use crate::graph::MoleculeGraph;

use super::label::{atom_marks, AtomMarks};
use super::{Coords2D, WedgeDir};

/// 結合を含む最小の環の員数。
fn smallest_ring(g: &MoleculeGraph, i: usize, j: usize) -> Option<usize> {
    let has_bond = |ring: &&Vec<usize>| {
        let n = ring.len();
        (0..n).any(|k| {
            let (a, b) = (ring[k], ring[(k + 1) % n]);
            (a == i && b == j) || (a == j && b == i)
        })
    };
    g.ring_atom_sets.iter().filter(has_bond).map(Vec::len).min()
}

/// 立体を持ちうるのに未指定の二重結合か (両端に、重原子か D・T の隣接がある)。
/// 環内では、シスとトランスがどちらもありうる 8 員環以上だけ。
/// 2D 描画は見かけ上の幾何を持ってしまうため、MOL では crossed bond
/// (stereo code 3 = cis/trans either) で「未指定」を明示する。
fn is_unspecified_stereogenic_double(g: &MoleculeGraph, marks: &[AtomMarks], bi: usize) -> bool {
    let b = &g.bonds[bi];
    if g.kekule_bond_orders[bi] != 2.0 || b.stereo.is_some() {
        return false;
    }
    let (i, j) = (b.begin_idx, b.end_idx);
    if smallest_ring(g, i, j).is_some_and(|n| n < 8) {
        return false;
    }
    let has_other_substituent = |x: usize, other: usize| {
        g.adjacency[x]
            .iter()
            .any(|&nb| nb != other && (g.atoms[nb].symbol != "H" || marks[nb].isotope.is_some()))
    };
    has_other_substituent(i, j) && has_other_substituent(j, i)
}

fn bond_type_code(order: f64) -> u8 {
    if order == 2.0 {
        2
    } else if order == 3.0 {
        3
    } else {
        1
    }
}

/// 原子価の欄。金属やホウ素は、書かないと読み手が H を補うことがある
/// (0 = 指定なし、15 = 原子価 0)。
fn valence_field(g: &MoleculeGraph, i: usize) -> u8 {
    const USUAL: [&str; 10] = ["H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"];
    if USUAL.contains(&g.atoms[i].symbol.as_str()) {
        return 0;
    }
    let total: f64 = g
        .bonds
        .iter()
        .zip(&g.kekule_bond_orders)
        .filter(|(b, _)| b.begin_idx == i || b.end_idx == i)
        .map(|(b, &order)| order * b.share(i))
        .sum();
    match total.round() as u8 {
        0 => 15,
        v if v < 15 => v,
        _ => 0,
    }
}

/// 2D MOL ブロックを生成する。座標はレイアウト単位 (結合長 = 1.0)。
pub fn to_mol_block_2d(g: &MoleculeGraph, c: &Coords2D, title: &str) -> String {
    // 可視原子の再番号付け (1 始まり)
    let mut new_idx = vec![0usize; g.atoms.len()];
    let mut visible: Vec<usize> = Vec::new();
    for (i, ni) in new_idx.iter_mut().enumerate() {
        if !c.hidden[i] {
            *ni = visible.len() + 1;
            visible.push(i);
        }
    }
    let marks = atom_marks(g);
    let bonds: Vec<usize> = (0..g.bonds.len())
        .filter(|&bi| {
            let b = &g.bonds[bi];
            !c.hidden[b.begin_idx] && !c.hidden[b.end_idx]
        })
        .collect();

    let mut s = String::new();
    for ch in title.chars() {
        s.push(if ch == '\r' || ch == '\n' { ' ' } else { ch });
    }
    s.push('\n');
    s.push_str("  molrs 2D\n");
    s.push('\n');
    s.push_str(&format!(
        "{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        visible.len(),
        bonds.len()
    ));
    for &i in &visible {
        s.push_str(&format!(
            "{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0{:3}  0  0  0  0  0  0\n",
            c.pos[i].x,
            c.pos[i].y,
            0.0,
            g.atoms[i].symbol,
            valence_field(g, i)
        ));
    }
    for &bi in &bonds {
        let b = &g.bonds[bi];
        let (mut a1, mut a2) = (b.begin_idx, b.end_idx);
        let stereo_code = match &c.wedge[bi] {
            Some(w) => {
                // 細端 (立体中心) を第 1 原子に
                if w.narrow != a1 {
                    std::mem::swap(&mut a1, &mut a2);
                }
                match w.dir {
                    WedgeDir::Up => 1,
                    WedgeDir::Down => 6,
                }
            }
            None => {
                if is_unspecified_stereogenic_double(g, &marks, bi) {
                    3 // crossed bond: cis/trans either
                } else {
                    0
                }
            }
        };
        s.push_str(&format!(
            "{:3}{:3}{:3}{:3}\n",
            new_idx[a1],
            new_idx[a2],
            if b.dative {
                9
            } else {
                bond_type_code(g.kekule_bond_orders[bi])
            },
            stereo_code
        ));
    }
    // 形式電荷
    let charged: Vec<(usize, i32)> = visible
        .iter()
        .filter(|&&i| g.atoms[i].formal_charge != 0)
        .map(|&i| (new_idx[i], i32::from(g.atoms[i].formal_charge)))
        .collect();
    // 不対電子は 1 個 = 2 (二重項)、2 個 = 3 (三重項) と書く
    let radicals = visible
        .iter()
        .filter(|&&i| (1..=2).contains(&marks[i].radical))
        .map(|&i| (new_idx[i], i32::from(marks[i].radical) + 1))
        .collect();
    let isotopes = visible
        .iter()
        .filter_map(|&i| Some((new_idx[i], i32::from(marks[i].isotope?))))
        .collect();
    write_property(&mut s, "CHG", charged);
    write_property(&mut s, "RAD", radicals);
    write_property(&mut s, "ISO", isotopes);
    s.push_str("M  END\n");
    s
}

/// `M  XXX` 行 (1 行に 8 原子まで)。
fn write_property(s: &mut String, name: &str, values: Vec<(usize, i32)>) {
    for chunk in values.chunks(8) {
        s.push_str(&format!("M  {name}{:3}", chunk.len()));
        for &(idx, v) in chunk {
            s.push_str(&format!("{idx:4}{v:4}"));
        }
        s.push('\n');
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depict::{compute_coords_2d, LayoutParams};
    use crate::graph::build_molecule_graph;

    fn mol_of(smiles: &str) -> String {
        let g = build_molecule_graph(smiles).unwrap();
        let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
        to_mol_block_2d(&g, &c, smiles)
    }

    #[test]
    fn header_and_counts() {
        let m = mol_of("CCO");
        let lines: Vec<&str> = m.lines().collect();
        assert_eq!(lines[1], "  molrs 2D");
        assert!(lines[3].contains("  3  2  0"));
        assert!(m.ends_with("M  END\n"));
    }

    #[test]
    fn chelates_are_drawn_as_rings_with_arrows() {
        let g = build_molecule_graph("C1CN->[Cu](Cl)(Cl)<-N1").unwrap();
        let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
        for b in g.bonds.iter().filter(|b| !c.hidden[b.end_idx]) {
            let length = c.pos[b.begin_idx].distance(c.pos[b.end_idx]);
            assert!((length - 1.0).abs() < 0.2, "{length}");
        }
        let block = to_mol_block_2d(&g, &c, "");
        assert_eq!(
            block
                .lines()
                .filter(|l| l.len() == 12 && l.ends_with("  9  0"))
                .count(),
            2
        );
        let svg = crate::depict::svg::to_svg(&g, &c, &Default::default());
        assert_eq!(svg.matches("<polygon").count(), 2);
    }

    #[test]
    fn wedge_codes_present_for_stereocenter() {
        let m = mol_of("C[C@H](O)CC");
        let has_wedge = m
            .lines()
            .skip(4)
            .any(|l| l.len() >= 12 && (l.ends_with("  1") || l.ends_with("  6")));
        assert!(has_wedge, "{m}");
    }

    #[test]
    fn charges_written() {
        let m = mol_of("C[N+](C)(C)C");
        assert!(m.contains("M  CHG  1"), "{m}");
    }

    #[test]
    fn isotopes_and_radicals_written() {
        let m = mol_of("[2H]C(Cl)(Cl)Cl");
        assert!(m.contains("M  ISO  1   5   2"), "{m}");
        let m = mol_of("[13CH3]C(=O)O");
        assert!(m.contains("M  ISO  1   1  13"), "{m}");
        let m = mol_of("CC(C)(C)[O]");
        assert!(m.contains("M  RAD  1   5   2"), "{m}");
    }

    #[test]
    fn bare_metals_have_a_valence() {
        let m = mol_of("[Al].CCO");
        assert!(m.contains(" Al  0  0  0  0  0 15  0"), "{m}");
    }

    #[test]
    fn unspecified_ring_double_bond_is_marked() {
        let codes = |s: &str| {
            let m = mol_of(s);
            m.lines()
                .filter(|l| l.len() == 12 && l.ends_with("  2  3"))
                .count()
        };
        assert_eq!(codes("C1CCCCC=CCCC1"), 1);
        assert_eq!(codes("C1CCC/C=C/CCCC1"), 0);
        assert_eq!(codes("C1CCC=CC1"), 0);
    }

    #[test]
    fn aromatic_written_kekule() {
        let m = mol_of("c1ccccc1");
        // 結合タイプ 4 (芳香族) を使わない
        for l in m.lines().skip(10).take(6) {
            assert!(!l.trim_end().ends_with(" 4"), "{l}");
        }
        // 二重結合 3 本
        let n_double = m
            .lines()
            .skip(10)
            .filter(|l| l.split_whitespace().nth(2) == Some("2"))
            .count();
        assert_eq!(n_double, 3);
    }
}
