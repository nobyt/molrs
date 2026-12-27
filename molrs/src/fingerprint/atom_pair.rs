//! Atom Pair 及び Topological Torsion フィンガープリント (RDKit 互換)。

use std::collections::{BTreeMap, VecDeque};

use crate::graph::MoleculeGraph;

use super::vector::{BitFingerprint, CountFingerprint};
use super::FingerprintError;

/// Atom Pair フィンガープリントの計算オプション。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomPairOptions {
    /// 最小トポロジカル距離 (既定: 1)
    pub min_distance: usize,
    /// 最大トポロジカル距離 (既定: 30)
    pub max_distance: usize,
    /// ビット長 (`atom_pair_bits` 用、既定: 2048)
    pub n_bits: usize,
    /// エントリあたりのビット数 (温度計エンコード、既定: 4)
    pub n_bits_per_entry: usize,
}

impl Default for AtomPairOptions {
    fn default() -> Self {
        Self {
            min_distance: 1,
            max_distance: 30,
            n_bits: 2048,
            n_bits_per_entry: 4,
        }
    }
}

/// Topological Torsion フィンガープリントの計算オプション。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TopologicalTorsionOptions {
    /// ビット長 (`topological_torsion_bits` 用、既定: 2048)
    pub n_bits: usize,
    /// エントリあたりのビット数 (温度計エンコード、既定: 4)
    pub n_bits_per_entry: usize,
}

impl Default for TopologicalTorsionOptions {
    fn default() -> Self {
        Self {
            n_bits: 2048,
            n_bits_per_entry: 4,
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
fn atom_type_index(atomic_num: u8) -> u32 {
    match atomic_num {
        5 => 0,  // B
        6 => 1,  // C
        7 => 2,  // N
        8 => 3,  // O
        9 => 4,  // F
        14 => 5, // Si
        15 => 6, // P
        16 => 7, // S
        17 => 8, // Cl
        33 => 9, // As
        34 => 10, // Se
        35 => 11, // Br
        51 => 12, // Sb
        52 => 13, // Te
        _ => 15,
    }
}

fn atom_codes(g: &MoleculeGraph, n_heavy: usize) -> Vec<u32> {
    (0..n_heavy)
        .map(|i| {
            let deg = (g.adjacency[i].iter().filter(|&&j| j < n_heavy).count() as u32).min(7);
            let mut pi = match rdkit_like_hybridization(g, i) {
                1 => 2, // sp
                2 => 1, // sp2
                _ => 0,
            };
            // H/B/Si は二重結合・芳香族を持たない限り pi = 0
            if matches!(g.atoms[i].atomic_num, 1 | 5 | 14)
                && !g.bonds.iter().zip(&g.kekule_bond_orders).any(|(b, &ko)| {
                    (b.begin_idx == i || b.end_idx == i) && ko > 1.0
                })
            {
                pi = 0;
            }
            let tidx = atom_type_index(g.atoms[i].atomic_num);
            (tidx << 5) | (pi << 3) | deg
        })
        .collect()
}

fn heavy_adjacency(g: &MoleculeGraph, n_heavy: usize) -> Vec<Vec<usize>> {
    (0..n_heavy)
        .map(|i| {
            g.adjacency[i]
                .iter()
                .copied()
                .filter(|&j| j < n_heavy)
                .collect()
        })
        .collect()
}

fn set_thermometer_bits(fp: &mut BitFingerprint, bucket: usize, count: u32, n_bits_per_entry: usize) {
    let base = bucket * n_bits_per_entry;
    let mut thresh = 1u32;
    for offset in 0..n_bits_per_entry {
        if count >= thresh {
            fp.set(base + offset);
        } else {
            break;
        }
        thresh = thresh.saturating_mul(2);
    }
}

/// Atom Pair カウントフィンガープリントを計算する。
pub fn atom_pair_counts(
    g: &MoleculeGraph,
    opts: &AtomPairOptions,
) -> Result<CountFingerprint, FingerprintError> {
    if opts.min_distance > opts.max_distance {
        return Err(FingerprintError::InvalidOption(
            "min_distance must be <= max_distance".into(),
        ));
    }
    let n_heavy = g.parser_to_graph.iter().flatten().count();
    let mut fp = CountFingerprint::new(1u64 << 23);
    if n_heavy < 2 {
        return Ok(fp);
    }

    let codes = atom_codes(g, n_heavy);
    let adj = heavy_adjacency(g, n_heavy);
    let mut dist = vec![usize::MAX; n_heavy];
    let mut queue = VecDeque::new();

    for i in 0..n_heavy {
        dist.fill(usize::MAX);
        dist[i] = 0;
        queue.clear();
        queue.push_back(i);
        while let Some(u) = queue.pop_front() {
            let d = dist[u];
            if d >= opts.max_distance {
                continue;
            }
            for &v in &adj[u] {
                if dist[v] == usize::MAX {
                    dist[v] = d + 1;
                    queue.push_back(v);
                }
            }
        }
        for j in (i + 1)..n_heavy {
            let d = dist[j];
            if d >= opts.min_distance && d <= opts.max_distance {
                let (c1, c2) = if codes[i] <= codes[j] {
                    (codes[i], codes[j])
                } else {
                    (codes[j], codes[i])
                };
                let id = ((u64::from(c2) & 0x1ff) << 14)
                    | ((u64::from(c1) & 0x1ff) << 5)
                    | (d as u64 & 0x1f);
                fp.add(id, 1);
            }
        }
    }
    Ok(fp)
}

/// Atom Pair ビットフィンガープリントを計算する (`GetHashedAtomPairFingerprintAsBitVect` 互換)。
pub fn atom_pair_bits(
    g: &MoleculeGraph,
    opts: &AtomPairOptions,
) -> Result<BitFingerprint, FingerprintError> {
    if opts.n_bits == 0 || opts.n_bits_per_entry == 0 || !opts.n_bits.is_multiple_of(opts.n_bits_per_entry) {
        return Err(FingerprintError::InvalidOption(
            "n_bits must be positive and divisible by n_bits_per_entry".into(),
        ));
    }
    let counts = atom_pair_counts(g, opts)?;
    let n_buckets = opts.n_bits / opts.n_bits_per_entry;
    let mut bucket_counts: BTreeMap<usize, u32> = BTreeMap::new();
    for (id, cnt) in counts.iter() {
        let d = (id & 0x1f) as u32;
        let c1 = ((id >> 5) & 0x1ff) as u32;
        let c2 = ((id >> 14) & 0x1ff) as u32;
        let mut h = hash_combine(0, c1);
        h = hash_combine(h, d);
        h = hash_combine(h, c2);
        let bucket = (h as usize) % n_buckets;
        *bucket_counts.entry(bucket).or_insert(0) += cnt;
    }

    let mut fp = BitFingerprint::new(opts.n_bits);
    for (bucket, cnt) in bucket_counts {
        set_thermometer_bits(&mut fp, bucket, cnt, opts.n_bits_per_entry);
    }
    Ok(fp)
}

/// Topological Torsion カウントフィンガープリントを計算する (4 原子単純パス)。
pub fn topological_torsion_counts(
    g: &MoleculeGraph,
    _opts: &TopologicalTorsionOptions,
) -> Result<CountFingerprint, FingerprintError> {
    let n_heavy = g.parser_to_graph.iter().flatten().count();
    let mut fp = CountFingerprint::new(1u64 << 36);
    if n_heavy < 3 {
        return Ok(fp);
    }

    let codes = atom_codes(g, n_heavy);
    let adj = heavy_adjacency(g, n_heavy);
    let mut seen_tri_rings: std::collections::HashSet<[usize; 3]> =
        std::collections::HashSet::new();

    for a in 0..n_heavy {
        for &b in &adj[a] {
            for &c in &adj[b] {
                if c == a {
                    continue;
                }
                for &d in &adj[c] {
                    if d == b {
                        continue;
                    }
                    if d == a {
                        let mut tri = [a, b, c];
                        tri.sort_unstable();
                        if !seen_tri_rings.insert(tri) {
                            continue;
                        }
                    } else if a >= d {
                        continue;
                    }
                    let fwd = [codes[a] - 1, codes[b] - 2, codes[c] - 2, codes[d] - 1];
                    let rev = [codes[d] - 1, codes[c] - 2, codes[b] - 2, codes[a] - 1];
                    let canon = if fwd <= rev { fwd } else { rev };
                    let id = u64::from(canon[0])
                        | (u64::from(canon[1]) << 9)
                        | (u64::from(canon[2]) << 18)
                        | (u64::from(canon[3]) << 27);
                    fp.add(id, 1);
                }
            }
        }
    }
    Ok(fp)
}

/// Topological Torsion ビットフィンガープリントを計算する
/// (`GetHashedTopologicalTorsionFingerprintAsBitVect` 互換)。
pub fn topological_torsion_bits(
    g: &MoleculeGraph,
    opts: &TopologicalTorsionOptions,
) -> Result<BitFingerprint, FingerprintError> {
    if opts.n_bits == 0 || opts.n_bits_per_entry == 0 || !opts.n_bits.is_multiple_of(opts.n_bits_per_entry) {
        return Err(FingerprintError::InvalidOption(
            "n_bits must be positive and divisible by n_bits_per_entry".into(),
        ));
    }
    let counts = topological_torsion_counts(g, opts)?;
    let n_buckets = opts.n_bits / opts.n_bits_per_entry;
    let mut bucket_counts: BTreeMap<usize, u32> = BTreeMap::new();
    for (id, cnt) in counts.iter() {
        let c0 = (id & 0x1ff) as u32;
        let c1 = ((id >> 9) & 0x1ff) as u32;
        let c2 = ((id >> 18) & 0x1ff) as u32;
        let c3 = ((id >> 27) & 0x1ff) as u32;
        let mut h = 0u32;
        for c in [c0, c1, c2, c3] {
            h = hash_combine(h, c);
        }
        let bucket = (h as usize) % n_buckets;
        *bucket_counts.entry(bucket).or_insert(0) += cnt;
    }

    let mut fp = BitFingerprint::new(opts.n_bits);
    for (bucket, cnt) in bucket_counts {
        set_thermometer_bits(&mut fp, bucket, cnt, opts.n_bits_per_entry);
    }
    Ok(fp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    #[test]
    fn atom_pair_and_torsion_reference() {
        let g = build_molecule_graph("CCO").expect("smiles");
        let ap: Vec<usize> = atom_pair_bits(&g, &AtomPairOptions::default())
            .unwrap()
            .on_bits()
            .collect();
        assert_eq!(ap, [1404, 1596, 1916]);

        let benz = build_molecule_graph("c1ccccc1").expect("smiles");
        let tt: Vec<usize> = topological_torsion_bits(&benz, &TopologicalTorsionOptions::default())
            .unwrap()
            .on_bits()
            .collect();
        assert_eq!(tt, [12, 13, 14]);
    }
}

/// RDKit 互換の混成 (立体数 = 結合数 + 孤立電子対; 1=sp, 2=sp2, 3=sp3 以上)。
/// Atom Pair の π 電子数の判定に使う。共役による sp2 化は見ない
/// (SMARTS `^n` 用の [`crate::smarts`] の実装とは別物)。
fn rdkit_like_hybridization(g: &MoleculeGraph, i: usize) -> u8 {
    let a = &g.atoms[i];
    if a.is_aromatic {
        return 2;
    }
    let outer: i32 = match a.atomic_num {
        1 => 1,
        5 => 3,
        6 | 14 => 4,
        7 | 15 | 33 | 51 | 83 => 5,
        8 | 16 | 34 | 52 => 6,
        9 | 17 | 35 | 53 => 7,
        _ => return 3,
    };
    let mut order_sum = 0.0f64;
    let mut degree = 0i32;
    for b in &g.bonds {
        if b.begin_idx == i || b.end_idx == i {
            order_sum += b.bond_order;
            degree += 1;
        }
    }
    let lone_pairs = ((outer - a.formal_charge as i32 - order_sum.round() as i32) / 2).max(0);
    match degree + lone_pairs {
        0..=2 => 1, // sp
        3 => 2,     // sp2
        _ => 3,     // sp3 以上
    }
}
