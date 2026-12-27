//! Morgan (ECFP / FCFP) フィンガープリント (RDKit `GetMorganFingerprint` /
//! `GetMorganFingerprintAsBitVect` 互換)。

use std::collections::{BTreeSet, HashSet};
use std::sync::OnceLock;

use crate::graph::MoleculeGraph;
use crate::smarts::{for_each_match, parse_smarts, MolView, SmartsPattern};

use super::vector::{BitFingerprint, CountFingerprint};
use super::FingerprintError;

/// Morgan フィンガープリントの計算オプション。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MorganOptions {
    /// 探索半径 (ECFP4 = 2, ECFP6 = 3)
    pub radius: u32,
    /// ビット長 (`morgan_bits` 用)
    pub n_bits: usize,
    /// CIP キラリティを不変量に含めるか
    pub use_chirality: bool,
    /// 結合次数をハッシュに含めるか
    pub use_bond_types: bool,
    /// 原子接続性ではなくファーマコフォア特徴 (FCFP) を使うか
    pub use_features: bool,
    /// 同じ結合集合を持つ重複環境を除外せず残すか
    pub include_redundant_environments: bool,
}

impl Default for MorganOptions {
    fn default() -> Self {
        Self {
            radius: 2,
            n_bits: 2048,
            use_chirality: false,
            use_bond_types: true,
            use_features: false,
            include_redundant_environments: false,
        }
    }
}

#[inline]
fn hash_combine(seed: u32, v: u32) -> u32 {
    seed ^ v
        .wrapping_add(0x9e37_79b9)
        .wrapping_add(seed << 6)
        .wrapping_add(seed >> 2)
}

/// RDKit `PeriodicTable::getAtomicWeight` に合わせた標準原子量 (同位体差分用)。
fn standard_atomic_weight(z: u8) -> f64 {
    match z {
        1 => 1.008,
        2 => 4.0026,
        3 => 6.94,
        4 => 9.0122,
        5 => 10.81,
        6 => 12.011,
        7 => 14.007,
        8 => 15.999,
        9 => 18.998,
        10 => 20.180,
        11 => 22.990,
        12 => 24.305,
        13 => 26.982,
        14 => 28.085,
        15 => 30.974,
        16 => 32.06,
        17 => 35.45,
        18 => 39.948,
        19 => 39.098,
        20 => 40.078,
        26 => 55.845,
        29 => 63.546,
        30 => 65.38,
        33 => 74.922,
        34 => 78.971,
        35 => 79.904,
        53 => 126.90,
        _ => f64::from(z) * 2.0,
    }
}

fn connectivity_invariants(g: &MoleculeGraph, n_heavy: usize) -> Vec<u32> {
    let mut isotopes = vec![None; n_heavy];
    for (pi, &opt_gi) in g.parser_to_graph.iter().enumerate() {
        if let Some(gi) = opt_gi {
            if gi < n_heavy {
                isotopes[gi] = g.parsed.atoms[pi].isotope;
            }
        }
    }

    (0..n_heavy)
        .map(|i| {
            let atom = &g.atoms[i];
            let total_deg = g.adjacency[i].len() as u32;
            let total_hs = g.adjacency[i]
                .iter()
                .filter(|&&j| g.atoms[j].atomic_num == 1)
                .count() as u32;
            let charge = i32::from(atom.formal_charge) as u32;
            let delta_mass = isotopes[i]
                .map(|iso| (f64::from(iso) - standard_atomic_weight(atom.atomic_num)) as i32)
                .unwrap_or(0) as u32;

            let mut s = 0u32;
            s = hash_combine(s, u32::from(atom.atomic_num));
            s = hash_combine(s, total_deg);
            s = hash_combine(s, total_hs);
            s = hash_combine(s, charge);
            s = hash_combine(s, delta_mass);
            if atom.in_ring {
                s = hash_combine(s, 1);
            }
            s
        })
        .collect()
}

const FEATURE_PATTERNS: [(u32, &[&str]); 6] = [
    // Donor (bit 0)
    (
        1 << 0,
        &[
            "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]",
        ],
    ),
    // Acceptor (bit 1)
    (
        1 << 1,
        &[
            "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
        ],
    ),
    // Aromatic (bit 2)
    (1 << 2, &["[a]"]),
    // Halogen (bit 3)
    (1 << 3, &["[F,Cl,Br,I]"]),
    // Basic (bit 4)
    (
        1 << 4,
        &[
            "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
        ],
    ),
    // Acidic (bit 5)
    (1 << 5, &["[$([C,S](=[O,S,P])-[O;H1,-1])]"]),
];

fn compiled_feature_patterns() -> &'static Vec<(u32, Vec<SmartsPattern>)> {
    static PATS: OnceLock<Vec<(u32, Vec<SmartsPattern>)>> = OnceLock::new();
    PATS.get_or_init(|| {
        FEATURE_PATTERNS
            .iter()
            .map(|&(bit, smarts_list)| {
                let pats = smarts_list
                    .iter()
                    .map(|s| {
                        parse_smarts(s)
                            .unwrap_or_else(|e| panic!("invalid FCFP SMARTS '{s}': {e}"))
                    })
                    .collect();
                (bit, pats)
            })
            .collect()
    })
}

fn feature_invariants(g: &MoleculeGraph, n_heavy: usize) -> Vec<u32> {
    let view = MolView::build_heavy(g);
    let mut invs = vec![0u32; n_heavy];
    for (bit, pats) in compiled_feature_patterns() {
        for pat in pats {
            for_each_match(&view, pat, |m| {
                if let Some(&idx) = m.first() {
                    if idx < n_heavy {
                        invs[idx] |= bit;
                    }
                }
                false
            });
        }
    }
    invs
}

#[inline]
fn bond_type_code(order: f64) -> u32 {
    if (order - 1.5).abs() < 1e-6 {
        12
    } else if (order - 2.0).abs() < 1e-6 {
        2
    } else if (order - 3.0).abs() < 1e-6 {
        3
    } else {
        1
    }
}

/// Morgan カウントフィンガープリントを計算する (特徴 ID 空間は `2^32`)。
pub fn morgan_counts(
    g: &MoleculeGraph,
    opts: &MorganOptions,
) -> Result<CountFingerprint, FingerprintError> {
    let n_heavy = g.parser_to_graph.iter().flatten().count();
    let mut fp = CountFingerprint::new(1u64 << 32);
    if n_heavy == 0 {
        return Ok(fp);
    }

    let mut invs = if opts.use_features {
        feature_invariants(g, n_heavy)
    } else {
        connectivity_invariants(g, n_heavy)
    };

    for &inv in &invs {
        fp.add(u64::from(inv), 1);
    }

    // 重原子間の結合に連番 ID を振る (環境重複排除用)
    let mut heavy_adj: Vec<Vec<(usize, usize, u32)>> = vec![Vec::new(); n_heavy];
    for (bond_id, bond) in g.bonds.iter().enumerate() {
        let (i, j) = (bond.begin_idx, bond.end_idx);
        if i < n_heavy && j < n_heavy {
            let mut code = if opts.use_bond_types {
                bond_type_code(bond.bond_order)
            } else {
                1
            };
            if opts.use_chirality {
                match bond.stereo {
                    Some('Z') => code = 100 + 10 * code + 2,
                    Some('E') => code = 100 + 10 * code + 3,
                    _ => {}
                }
            }
            heavy_adj[i].push((j, bond_id, code));
            heavy_adj[j].push((i, bond_id, code));
        }
    }

    let mut neighborhoods: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_heavy];
    let mut dead: Vec<bool> = heavy_adj.iter().map(|adj| adj.is_empty()).collect();
    let mut seen_env: HashSet<BTreeSet<usize>> = HashSet::new();

    for layer in 0..opts.radius {
        if dead.iter().all(|&d| d) {
            break;
        }
        let mut new_invs = invs.clone();
        let mut new_nbrs = neighborhoods.clone();
        let mut round_dead = dead.clone();
        let mut cands: Vec<(u32, usize)> = Vec::new();

        for i in 0..n_heavy {
            if dead[i] {
                continue;
            }
            let mut nbrs: Vec<(u32, u32)> = Vec::with_capacity(heavy_adj[i].len());
            for &(j, b_id, bt) in &heavy_adj[i] {
                nbrs.push((bt, invs[j]));
                new_nbrs[i].insert(b_id);
                new_nbrs[i].extend(&neighborhoods[j]);
            }
            nbrs.sort_unstable();

            let mut s = hash_combine(layer, invs[i]);
            for (bt, ni) in nbrs {
                let pair_hash = hash_combine(hash_combine(0, bt), ni);
                s = hash_combine(s, pair_hash);
            }
            if opts.use_chirality {
                if let Some(ch) = g.atoms[i].chiral_tag {
                    let code = match ch {
                        'S' => 2,
                        'R' => 3,
                        _ => 1,
                    };
                    s = hash_combine(s, code);
                }
            }
            new_invs[i] = s;

            if new_nbrs[i].len() == neighborhoods[i].len() {
                round_dead[i] = true;
            } else {
                cands.push((s, i));
            }
        }

        cands.sort_unstable();
        for (s, i) in cands {
            if !opts.include_redundant_environments && !seen_env.insert(new_nbrs[i].clone()) {
                round_dead[i] = true;
            } else {
                fp.add(u64::from(s), 1);
            }
        }

        invs = new_invs;
        neighborhoods = new_nbrs;
        dead = round_dead;
    }

    Ok(fp)
}

/// Morgan ビットフィンガープリントを計算する (`opts.n_bits` 長に畳み込む)。
pub fn morgan_bits(
    g: &MoleculeGraph,
    opts: &MorganOptions,
) -> Result<BitFingerprint, FingerprintError> {
    if opts.n_bits == 0 {
        return Err(FingerprintError::InvalidOption(
            "n_bits must be positive".into(),
        ));
    }
    let counts = morgan_counts(g, opts)?;
    Ok(counts.to_bits(opts.n_bits))
}

/// 既定オプション (`use_bond_types = true`, 他 false) で Morgan ビット列を計算する。
pub fn morgan(
    g: &MoleculeGraph,
    radius: u32,
    n_bits: usize,
) -> Result<BitFingerprint, FingerprintError> {
    morgan_bits(
        g,
        &MorganOptions {
            radius,
            n_bits,
            ..Default::default()
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    #[test]
    fn morgan_reference_bits() {
        let g = build_molecule_graph("CCO").expect("smiles");
        let bits: Vec<usize> = morgan(&g, 2, 2048).unwrap().on_bits().collect();
        assert_eq!(bits, [80, 222, 294, 807, 1057, 1410]);

        let g2 = build_molecule_graph("c1ccccc1C").expect("smiles");
        let bits2: Vec<usize> = morgan(&g2, 2, 2048).unwrap().on_bits().collect();
        assert_eq!(
            bits2,
            [389, 1055, 1057, 1088, 1199, 1380, 1722, 1750, 1823, 1873, 1920]
        );
    }
}
