//! MACCS 166 キーフィンガープリント (RDKit `MACCSkeys.GenMACCSKeys` 互換)。
//!
//! 長さ 167 の [`BitFingerprint`] を返す (ビット 0 は未使用、ビット 1..=166 が各鍵)。

use std::sync::OnceLock;

use crate::graph::{get_bond_order, MoleculeGraph};
use crate::smarts::{count_unique_matches, parse_smarts, smarts_has_match, MolView, SmartsPattern};

use super::vector::BitFingerprint;

const MACCS_DEFS: [(Option<&str>, usize); 166] = [
    (None, 0), // 1
    (Some("[#104]"), 0), // 2
    (Some("[#32,#33,#34,#50,#51,#52,#82,#83,#84]"), 0), // 3
    (Some("[Ac,Th,Pa,U,Np,Pu,Am,Cm,Bk,Cf,Es,Fm,Md,No,Lr]"), 0), // 4
    (Some("[Sc,Ti,Y,Zr,Hf]"), 0), // 5
    (Some("[La,Ce,Pr,Nd,Pm,Sm,Eu,Gd,Tb,Dy,Ho,Er,Tm,Yb,Lu]"), 0), // 6
    (Some("[V,Cr,Mn,Nb,Mo,Tc,Ta,W,Re]"), 0), // 7
    (Some("[!#6;!#1]1~*~*~*~1"), 0), // 8
    (Some("[Fe,Co,Ni,Ru,Rh,Pd,Os,Ir,Pt]"), 0), // 9
    (Some("[Be,Mg,Ca,Sr,Ba,Ra]"), 0), // 10
    (Some("*1~*~*~*~1"), 0), // 11
    (Some("[Cu,Zn,Ag,Cd,Au,Hg]"), 0), // 12
    (Some("[#8]~[#7](~[#6])~[#6]"), 0), // 13
    (Some("[#16]-[#16]"), 0), // 14
    (Some("[#8]~[#6](~[#8])~[#8]"), 0), // 15
    (Some("[!#6;!#1]1~*~*~1"), 0), // 16
    (Some("[#6]#[#6]"), 0), // 17
    (Some("[#5,#13,#31,#49,#81]"), 0), // 18
    (Some("*1~*~*~*~*~*~*~1"), 0), // 19
    (Some("[#14]"), 0), // 20
    (Some("[#6]=[#6](~[!#6;!#1])~[!#6;!#1]"), 0), // 21
    (Some("*1~*~*~1"), 0), // 22
    (Some("[#7]~[#6](~[#8])~[#8]"), 0), // 23
    (Some("[#7]-[#8]"), 0), // 24
    (Some("[#7]~[#6](~[#7])~[#7]"), 0), // 25
    (Some("[#6]=;@[#6](@*)@*"), 0), // 26
    (Some("[I]"), 0), // 27
    (Some("[!#6;!#1]~[CH2]~[!#6;!#1]"), 0), // 28
    (Some("[#15]"), 0), // 29
    (Some("[#6]~[!#6;!#1](~[#6])(~[#6])~*"), 0), // 30
    (Some("[!#6;!#1]~[F,Cl,Br,I]"), 0), // 31
    (Some("[#6]~[#16]~[#7]"), 0), // 32
    (Some("[#7]~[#16]"), 0), // 33
    (Some("[CH2]=*"), 0), // 34
    (Some("[Li,Na,K,Rb,Cs,Fr]"), 0), // 35
    (Some("[#16R]"), 0), // 36
    (Some("[#7]~[#6](~[#8])~[#7]"), 0), // 37
    (Some("[#7]~[#6](~[#6])~[#7]"), 0), // 38
    (Some("[#8]~[#16](~[#8])~[#8]"), 0), // 39
    (Some("[#16]-[#8]"), 0), // 40
    (Some("[#6]#[#7]"), 0), // 41
    (Some("F"), 0), // 42
    (Some("[!#6;!#1;!H0]~*~[!#6;!#1;!H0]"), 0), // 43
    (Some("[!#1;!#6;!#7;!#8;!#9;!#14;!#15;!#16;!#17;!#35;!#53]"), 0), // 44
    (Some("[#6]=[#6]~[#7]"), 0), // 45
    (Some("Br"), 0), // 46
    (Some("[#16]~*~[#7]"), 0), // 47
    (Some("[#8]~[!#6;!#1](~[#8])(~[#8])"), 0), // 48
    (Some("[!+0]"), 0), // 49
    (Some("[#6]=[#6](~[#6])~[#6]"), 0), // 50
    (Some("[#6]~[#16]~[#8]"), 0), // 51
    (Some("[#7]~[#7]"), 0), // 52
    (Some("[!#6;!#1;!H0]~*~*~*~[!#6;!#1;!H0]"), 0), // 53
    (Some("[!#6;!#1;!H0]~*~*~[!#6;!#1;!H0]"), 0), // 54
    (Some("[#8]~[#16]~[#8]"), 0), // 55
    (Some("[#8]~[#7](~[#8])~[#6]"), 0), // 56
    (Some("[#8R]"), 0), // 57
    (Some("[!#6;!#1]~[#16]~[!#6;!#1]"), 0), // 58
    (Some("[#16]!:*:*"), 0), // 59
    (Some("[#16]=[#8]"), 0), // 60
    (Some("*~[#16](~*)~*"), 0), // 61
    (Some("*@*!@*@*"), 0), // 62
    (Some("[#7]=[#8]"), 0), // 63
    (Some("*@*!@[#16]"), 0), // 64
    (Some("c:n"), 0), // 65
    (Some("[#6]~[#6](~[#6])(~[#6])~*"), 0), // 66
    (Some("[!#6;!#1]~[#16]"), 0), // 67
    (Some("[!#6;!#1;!H0]~[!#6;!#1;!H0]"), 0), // 68
    (Some("[!#6;!#1]~[!#6;!#1;!H0]"), 0), // 69
    (Some("[!#6;!#1]~[#7]~[!#6;!#1]"), 0), // 70
    (Some("[#7]~[#8]"), 0), // 71
    (Some("[#8]~*~*~[#8]"), 0), // 72
    (Some("[#16]=*"), 0), // 73
    (Some("[CH3]~*~[CH3]"), 0), // 74
    (Some("*!@[#7]@*"), 0), // 75
    (Some("[#6]=[#6](~*)~*"), 0), // 76
    (Some("[#7]~*~[#7]"), 0), // 77
    (Some("[#6]=[#7]"), 0), // 78
    (Some("[#7]~*~*~[#7]"), 0), // 79
    (Some("[#7]~*~*~*~[#7]"), 0), // 80
    (Some("[#16]~*(~*)~*"), 0), // 81
    (Some("*~[CH2]~[!#6;!#1;!H0]"), 0), // 82
    (Some("[!#6;!#1]1~*~*~*~*~1"), 0), // 83
    (Some("[NH2]"), 0), // 84
    (Some("[#6]~[#7](~[#6])~[#6]"), 0), // 85
    (Some("[C;H2,H3][!#6;!#1][C;H2,H3]"), 0), // 86
    (Some("[F,Cl,Br,I]!@*@*"), 0), // 87
    (Some("[#16]"), 0), // 88
    (Some("[#8]~*~*~*~[#8]"), 0), // 89
    (Some("[$([!#6;!#1;!H0]~*~*~[CH2]~*),$([!#6;!#1;!H0;R]1@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~[R]1@[R]@[CH2;R]1)]"), 0), // 90
    (Some("[$([!#6;!#1;!H0]~*~*~*~[CH2]~*),$([!#6;!#1;!H0;R]1@[R]@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~[R]1@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~*~[R]1@[R]@[CH2;R]1)]"), 0), // 91
    (Some("[#8]~[#6](~[#7])~[#6]"), 0), // 92
    (Some("[!#6;!#1]~[CH3]"), 0), // 93
    (Some("[!#6;!#1]~[#7]"), 0), // 94
    (Some("[#7]~*~*~[#8]"), 0), // 95
    (Some("*1~*~*~*~*~1"), 0), // 96
    (Some("[#7]~*~*~*~[#8]"), 0), // 97
    (Some("[!#6;!#1]1~*~*~*~*~*~1"), 0), // 98
    (Some("[#6]=[#6]"), 0), // 99
    (Some("*~[CH2]~[#7]"), 0), // 100
    (Some("[$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1)]"), 0), // 101
    (Some("[!#6;!#1]~[#8]"), 0), // 102
    (Some("Cl"), 0), // 103
    (Some("[!#6;!#1;!H0]~*~[CH2]~*"), 0), // 104
    (Some("*@*(@*)@*"), 0), // 105
    (Some("[!#6;!#1]~*(~[!#6;!#1])~[!#6;!#1]"), 0), // 106
    (Some("[F,Cl,Br,I]~*(~*)~*"), 0), // 107
    (Some("[CH3]~*~*~*~[CH2]~*"), 0), // 108
    (Some("*~[CH2]~[#8]"), 0), // 109
    (Some("[#7]~[#6]~[#8]"), 0), // 110
    (Some("[#7]~*~[CH2]~*"), 0), // 111
    (Some("*~*(~*)(~*)~*"), 0), // 112
    (Some("[#8]!:*:*"), 0), // 113
    (Some("[CH3]~[CH2]~*"), 0), // 114
    (Some("[CH3]~*~[CH2]~*"), 0), // 115
    (Some("[$([CH3]~*~*~[CH2]~*),$([CH3]~*1~*~[CH2]1)]"), 0), // 116
    (Some("[#7]~*~[#8]"), 0), // 117
    (Some("[$(*~[CH2]~[CH2]~*),$(*1~[CH2]~[CH2]1)]"), 1), // 118
    (Some("[#7]=*"), 0), // 119
    (Some("[!#6;R]"), 1), // 120
    (Some("[#7;R]"), 0), // 121
    (Some("*~[#7](~*)~*"), 0), // 122
    (Some("[#8]~[#6]~[#8]"), 0), // 123
    (Some("[!#6;!#1]~[!#6;!#1]"), 0), // 124
    (None, 0), // 125
    (Some("*!@[#8]!@*"), 0), // 126
    (Some("*@*!@[#8]"), 1), // 127
    (Some("[$(*~[CH2]~*~*~*~[CH2]~*),$([R]1@[CH2;R]@[R]@[R]@[R]@[CH2;R]1),$(*~[CH2]~[R]1@[R]@[R]@[CH2;R]1),$(*~[CH2]~*~[R]1@[R]@[CH2;R]1)]"), 0), // 128
    (Some("[$(*~[CH2]~*~*~[CH2]~*),$([R]1@[CH2]@[R]@[R]@[CH2;R]1),$(*~[CH2]~[R]1@[R]@[CH2;R]1)]"), 0), // 129
    (Some("[!#6;!#1]~[!#6;!#1]"), 1), // 130
    (Some("[!#6;!#1;!H0]"), 1), // 131
    (Some("[#8]~*~[CH2]~*"), 0), // 132
    (Some("*@*!@[#7]"), 0), // 133
    (Some("[F,Cl,Br,I]"), 0), // 134
    (Some("[#7]!:*:*"), 0), // 135
    (Some("[#8]=*"), 1), // 136
    (Some("[!C;!c;R]"), 0), // 137
    (Some("[!#6;!#1]~[CH2]~*"), 1), // 138
    (Some("[O;!H0]"), 0), // 139
    (Some("[#8]"), 3), // 140
    (Some("[CH3]"), 2), // 141
    (Some("[#7]"), 1), // 142
    (Some("*@*!@[#8]"), 0), // 143
    (Some("*!:*:*!:*"), 0), // 144
    (Some("*1~*~*~*~*~*~1"), 1), // 145
    (Some("[#8]"), 2), // 146
    (Some("[$(*~[CH2]~[CH2]~*),$([R]1@[CH2;R]@[CH2;R]1)]"), 0), // 147
    (Some("*~[!#6;!#1](~*)~*"), 0), // 148
    (Some("[C;H3,H4]"), 1), // 149
    (Some("*!@*@*!@*"), 0), // 150
    (Some("[#7;!H0]"), 0), // 151
    (Some("[#8]~[#6](~[#6])~[#6]"), 0), // 152
    (Some("[!#6;!#1]~[CH2]~*"), 0), // 153
    (Some("[#6]=[#8]"), 0), // 154
    (Some("*!@[CH2]!@*"), 0), // 155
    (Some("[#7]~*(~*)~*"), 0), // 156
    (Some("[#6]-[#8]"), 0), // 157
    (Some("[#6]-[#7]"), 0), // 158
    (Some("[#8]"), 1), // 159
    (Some("[C;H3,H4]"), 0), // 160
    (Some("[#7]"), 0), // 161
    (Some("a"), 0), // 162
    (Some("*1~*~*~*~*~*~1"), 0), // 163
    (Some("[#8]"), 0), // 164
    (Some("[R]"), 0), // 165
    (None, 0), // 166
];

fn compiled_keys() -> &'static [(Option<SmartsPattern>, usize)] {
    static KEYS: OnceLock<Vec<(Option<SmartsPattern>, usize)>> = OnceLock::new();
    KEYS.get_or_init(|| {
        MACCS_DEFS
            .iter()
            .enumerate()
            .map(|(i, &(pat, count))| {
                let compiled = pat.map(|s| {
                    parse_smarts(s)
                        .unwrap_or_else(|e| panic!("invalid MACCS SMARTS key {}: {e}", i + 1))
                });
                (compiled, count)
            })
            .collect()
    })
}

fn has_multiple_aromatic_rings(g: &MoleculeGraph) -> bool {
    let mut n_arom = 0usize;
    for ring in &g.ring_atom_sets {
        if ring.len() < 2 {
            continue;
        }
        let is_arom = (0..ring.len()).all(|i| {
            let a = ring[i];
            let b = ring[(i + 1) % ring.len()];
            (get_bond_order(g, a, b) - 1.5).abs() < 1e-6
        });
        if is_arom {
            n_arom += 1;
            if n_arom > 1 {
                return true;
            }
        }
    }
    false
}

fn has_multiple_fragments(g: &MoleculeGraph) -> bool {
    let n = g.atoms.len();
    if n == 0 {
        return false;
    }
    let mut visited = vec![false; n];
    let mut stack = vec![0usize];
    visited[0] = true;
    let mut count = 0usize;
    while let Some(u) = stack.pop() {
        count += 1;
        for &v in &g.adjacency[u] {
            if !visited[v] {
                visited[v] = true;
                stack.push(v);
            }
        }
    }
    count < n
}

/// MACCS 166 キーを計算する (長さ 167 の [`BitFingerprint`]、ビット 0 は未使用)。
pub fn maccs_keys(g: &MoleculeGraph) -> BitFingerprint {
    let view = MolView::build_heavy(g);
    let keys = compiled_keys();
    let mut fp = BitFingerprint::new(167);
    for (idx, (pat, count)) in keys.iter().enumerate() {
        let bit = idx + 1;
        match pat {
            Some(p) => {
                let on = if *count == 0 {
                    smarts_has_match(&view, p)
                } else {
                    count_unique_matches(&view, p, *count + 1) > *count
                };
                if on {
                    fp.set(bit);
                }
            }
            None if bit == 125 => {
                if has_multiple_aromatic_rings(g) {
                    fp.set(125);
                }
            }
            None if bit == 166 => {
                if has_multiple_fragments(g) {
                    fp.set(166);
                }
            }
            None => {}
        }
    }
    fp
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    #[test]
    fn maccs_reference_examples() {
        let g = build_molecule_graph("CNO").expect("smiles");
        let on: Vec<usize> = maccs_keys(&g).on_bits().collect();
        assert_eq!(
            on,
            [24, 68, 69, 71, 93, 94, 102, 124, 131, 139, 151, 158, 160, 161, 164]
        );

        let g2 = build_molecule_graph("CCC").expect("smiles");
        let on2: Vec<usize> = maccs_keys(&g2).on_bits().collect();
        assert_eq!(on2, [74, 114, 149, 155, 160]);
    }
}
