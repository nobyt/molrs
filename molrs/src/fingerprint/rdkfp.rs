//! トポロジカルパス (RDKit 風) フィンガープリント。
//!
//! 重原子グラフ上の連結部分グラフ (結合数 `min_path..=max_path`) を列挙し、
//! 部分グラフの不変量ハッシュから擬似乱数生成器 (`minstd_rand`) で
//! `n_bits_per_hash` 個のビットを立てる。

use std::collections::{BTreeSet, HashSet};

use crate::graph::MoleculeGraph;

use super::vector::BitFingerprint;
use super::FingerprintError;

/// トポロジカルパスフィンガープリントの計算オプション。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RdkfpOptions {
    /// 最小結合数 (既定: 1)
    pub min_path: usize,
    /// 最大結合数 (既定: 7)
    pub max_path: usize,
    /// ビット長 (既定: 2048)
    pub n_bits: usize,
    /// 1 部分グラフあたりに立てるビット数 (既定: 2)
    pub n_bits_per_hash: usize,
    /// 分岐を含む部分グラフも列挙するか (false なら単純パスのみ、既定: true)
    pub branched_paths: bool,
    /// 結合次数をハッシュに含めるか (既定: true)
    pub use_bond_orders: bool,
}

impl Default for RdkfpOptions {
    fn default() -> Self {
        Self {
            min_path: 1,
            max_path: 7,
            n_bits: 2048,
            n_bits_per_hash: 2,
            branched_paths: true,
            use_bond_orders: true,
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

#[inline]
fn bond_code(order: f64) -> u32 {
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

struct HeavyBond {
    a: usize,
    b: usize,
    bt: u32,
}

/// トポロジカルパスフィンガープリントを計算する。
pub fn rdkfp(g: &MoleculeGraph, opts: &RdkfpOptions) -> Result<BitFingerprint, FingerprintError> {
    if opts.n_bits == 0 {
        return Err(FingerprintError::InvalidOption(
            "n_bits must be positive".into(),
        ));
    }
    if opts.min_path == 0 || opts.min_path > opts.max_path {
        return Err(FingerprintError::InvalidOption(
            "must satisfy 1 <= min_path <= max_path".into(),
        ));
    }

    let mut fp = BitFingerprint::new(opts.n_bits);
    let n_heavy = g.parser_to_graph.iter().flatten().count();
    if n_heavy < 2 {
        return Ok(fp);
    }

    let mut bonds: Vec<HeavyBond> = Vec::new();
    let mut atom_bonds: Vec<Vec<usize>> = vec![Vec::new(); n_heavy];
    for b in &g.bonds {
        if b.begin_idx < n_heavy && b.end_idx < n_heavy {
            let idx = bonds.len();
            let bt = if opts.use_bond_orders {
                bond_code(b.bond_order)
            } else {
                1
            };
            bonds.push(HeavyBond {
                a: b.begin_idx,
                b: b.end_idx,
                bt,
            });
            atom_bonds[b.begin_idx].push(idx);
            atom_bonds[b.end_idx].push(idx);
        }
    }
    if bonds.is_empty() {
        return Ok(fp);
    }

    let atom_invs: Vec<u32> = (0..n_heavy)
        .map(|i| {
            let a = &g.atoms[i];
            let deg = atom_bonds[i].len() as u32;
            let mut s = 0u32;
            s = hash_combine(s, u32::from(a.atomic_num));
            s = hash_combine(s, deg);
            s = hash_combine(s, u32::from(a.is_aromatic));
            s
        })
        .collect();

    // 連結部分グラフ (結合インデックスの集合) を列挙
    let mut seen_subgraphs: HashSet<Vec<usize>> = HashSet::new();
    let mut current: Vec<usize> = Vec::new();
    let mut in_sub_atoms: Vec<u32> = vec![0; n_heavy];
    let mut hashes: BTreeSet<u32> = BTreeSet::new();

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        bonds: &[HeavyBond],
        atom_bonds: &[Vec<usize>],
        atom_invs: &[u32],
        opts: &RdkfpOptions,
        current: &mut Vec<usize>,
        in_sub_atoms: &mut [u32],
        frontier: &[usize],
        seen: &mut HashSet<Vec<usize>>,
        hashes: &mut BTreeSet<u32>,
    ) -> Result<(), FingerprintError> {
        const MAX_SUBGRAPHS: usize = 500_000;
        let len = current.len();
        if len >= opts.min_path {
            let mut bond_sigs: Vec<(u32, u32, u32)> = current
                .iter()
                .map(|&bi| {
                    let b = &bonds[bi];
                    let ia = hash_combine(atom_invs[b.a], in_sub_atoms[b.a]);
                    let ib = hash_combine(atom_invs[b.b], in_sub_atoms[b.b]);
                    if ia <= ib {
                        (b.bt, ia, ib)
                    } else {
                        (b.bt, ib, ia)
                    }
                })
                .collect();
            bond_sigs.sort_unstable();
            let mut h = hash_combine(0, len as u32);
            for (bt, ia, ib) in bond_sigs {
                h = hash_combine(h, bt);
                h = hash_combine(h, ia);
                h = hash_combine(h, ib);
            }
            hashes.insert(h);
        }
        if len == opts.max_path {
            return Ok(());
        }

        // 現在の部分グラフに隣接する未選択結合を拡張
        let mut candidates: Vec<usize> = frontier.to_vec();
        candidates.sort_unstable();
        candidates.dedup();

        for &next_b in &candidates {
            let hb = &bonds[next_b];
            if !opts.branched_paths && (in_sub_atoms[hb.a] >= 2 || in_sub_atoms[hb.b] >= 2) {
                continue;
            }
            let pos = current.binary_search(&next_b);
            if pos.is_ok() {
                continue;
            }
            let mut next_set = current.clone();
            next_set.insert(pos.unwrap_err(), next_b);
            if seen.len() >= MAX_SUBGRAPHS {
                return Err(FingerprintError::InvalidOption(format!(
                    "rdkfp exceeded maximum subgraph count ({MAX_SUBGRAPHS})"
                )));
            }
            if !seen.insert(next_set.clone()) {
                continue;
            }

            in_sub_atoms[hb.a] += 1;
            in_sub_atoms[hb.b] += 1;
            let mut next_frontier = Vec::with_capacity(candidates.len() + 6);
            for &fb in &candidates {
                if fb != next_b {
                    next_frontier.push(fb);
                }
            }
            for &ab in &atom_bonds[hb.a] {
                if next_set.binary_search(&ab).is_err() {
                    next_frontier.push(ab);
                }
            }
            for &ab in &atom_bonds[hb.b] {
                if next_set.binary_search(&ab).is_err() {
                    next_frontier.push(ab);
                }
            }

            let res = dfs(
                bonds,
                atom_bonds,
                atom_invs,
                opts,
                &mut next_set,
                in_sub_atoms,
                &next_frontier,
                seen,
                hashes,
            );

            in_sub_atoms[hb.a] -= 1;
            in_sub_atoms[hb.b] -= 1;
            res?;
        }
        Ok(())
    }

    for start_b in 0..bonds.len() {
        let mut start_set = vec![start_b];
        if !seen_subgraphs.insert(start_set.clone()) {
            continue;
        }
        let hb = &bonds[start_b];
        in_sub_atoms[hb.a] += 1;
        in_sub_atoms[hb.b] += 1;
        let mut frontier = Vec::new();
        for &ab in &atom_bonds[hb.a] {
            if ab != start_b {
                frontier.push(ab);
            }
        }
        for &ab in &atom_bonds[hb.b] {
            if ab != start_b {
                frontier.push(ab);
            }
        }
        current.clear();
        current.push(start_b);
        let res = dfs(
            &bonds,
            &atom_bonds,
            &atom_invs,
            opts,
            &mut start_set,
            &mut in_sub_atoms,
            &frontier,
            &mut seen_subgraphs,
            &mut hashes,
        );
        in_sub_atoms[hb.a] -= 1;
        in_sub_atoms[hb.b] -= 1;
        res?;
    }

    for h in hashes {
        let mut x = u64::from(h) % 2_147_483_647;
        if x == 0 {
            x = 1;
        }
        for _ in 0..opts.n_bits_per_hash {
            x = (x * 48_271) % 2_147_483_647;
            fp.set((x as usize) % opts.n_bits);
        }
    }

    Ok(fp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fingerprint::similarity::tanimoto;
    use crate::graph::build_molecule_graph;

    #[test]
    fn rdkfp_basics_and_similarity() {
        let opts = RdkfpOptions::default();
        let ethanol = build_molecule_graph("CCO").unwrap();
        let propanol = build_molecule_graph("CCCO").unwrap();
        let benzene = build_molecule_graph("c1ccccc1").unwrap();

        let fp_eth = rdkfp(&ethanol, &opts).unwrap();
        let fp_prop = rdkfp(&propanol, &opts).unwrap();
        let fp_benz = rdkfp(&benzene, &opts).unwrap();

        assert!(fp_eth.is_subset_of(&fp_eth));
        assert!(!fp_eth.is_empty());
        assert_eq!(fp_eth.count_ones(), 6); // 3 subgraphs × 2 bits
        assert!(tanimoto(&fp_eth, &fp_prop).unwrap() > tanimoto(&fp_eth, &fp_benz).unwrap());

        // 単原子分子は空
        let methane = build_molecule_graph("C").unwrap();
        assert!(rdkfp(&methane, &opts).unwrap().is_empty());
    }
}
