//! 分子フィンガープリントの生成・格納・類似度計算。
//!
//! - [`maccs_keys`]: MACCS 166 キー (`RDKit` 互換)
//! - [`morgan`] / [`morgan_bits`] / [`morgan_counts`]: Morgan (ECFP / FCFP) (`RDKit` 互換)
//! - [`atom_pair_bits`] / [`atom_pair_counts`]: Atom Pair (`RDKit` 互換)
//! - [`topological_torsion_bits`] / [`topological_torsion_counts`]: Topological Torsion (`RDKit` 互換)
//! - [`rdkfp`]: トポロジカルパスフィンガープリント
//! - [`similarity`]: Tanimoto / Dice / Cosine / Tversky などの類似度指標

pub mod atom_pair;
pub mod maccs;
pub mod morgan;
pub mod rdkfp;
pub mod similarity;
mod vector;

pub use atom_pair::{
    atom_pair_bits, atom_pair_counts, topological_torsion_bits, topological_torsion_counts,
    AtomPairOptions, TopologicalTorsionOptions,
};
pub use maccs::maccs_keys;
pub use morgan::{morgan, morgan_bits, morgan_counts, MorganOptions};
pub use rdkfp::{rdkfp, RdkfpOptions};
pub use similarity::{Fingerprint, Metric};
pub use vector::{BitFingerprint, CountFingerprint};

use std::fmt;

/// フィンガープリントの計算・比較のエラー。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FingerprintError {
    /// 長さの違うフィンガープリント同士を比較した
    LengthMismatch { left: u64, right: u64 },
    /// オプションの値が不正
    InvalidOption(String),
}

impl fmt::Display for FingerprintError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LengthMismatch { left, right } => {
                write!(f, "fingerprint length mismatch: {left} vs {right}")
            }
            Self::InvalidOption(msg) => write!(f, "invalid fingerprint option: {msg}"),
        }
    }
}

impl std::error::Error for FingerprintError {}
