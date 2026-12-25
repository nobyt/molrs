//! 内部表現から各形式への変換。
//!
//! SMILES だけは内部表現から直接書く。正規 SMILES・molfile・InChI は
//! その SMILES を molrs の分子グラフに読み直して molrs の機能で作る。

pub mod cip;
pub mod cip_stereo;
mod json;
mod smiles;

pub use json::to_json;
pub use smiles::to_smiles;

use molrs::graph::{build_molecule_graph, MoleculeGraph};

use crate::structure::Structure;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WriteError {
    /// 書いた SMILES を molrs が読めなかった。
    Invalid(String),
    /// molrs 側の未対応。
    Unsupported(String),
}

impl std::fmt::Display for WriteError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WriteError::Invalid(s) => write!(f, "cannot write structure: {s}"),
            WriteError::Unsupported(s) => write!(f, "unsupported by writer: {s}"),
        }
    }
}

impl std::error::Error for WriteError {}

/// molrs の分子グラフにする。
pub fn to_graph(s: &Structure) -> Result<MoleculeGraph, WriteError> {
    let (smi, _) = to_smiles(s)?;
    build_molecule_graph(&smi).map_err(|e| WriteError::Invalid(format!("{smi}: {e}")))
}

/// molrs の正規 SMILES。
pub fn to_canonical_smiles(s: &Structure) -> Result<String, WriteError> {
    Ok(molrs::canon::to_canonical_smiles(&to_graph(s)?))
}

pub fn to_inchi(s: &Structure) -> Result<String, WriteError> {
    molrs::inchi::to_inchi(&to_graph(s)?).map_err(|e| WriteError::Unsupported(e.to_string()))
}

pub fn to_inchi_key(s: &Structure) -> Result<String, WriteError> {
    molrs::inchi::to_inchi_key(&to_graph(s)?).map_err(|e| WriteError::Unsupported(e.to_string()))
}

/// 2D 座標付きの MDL molfile (V2000)。
pub fn to_molfile(s: &Structure, title: &str) -> Result<String, WriteError> {
    let g = to_graph(s)?;
    let c = molrs::depict::compute_coords_2d(&g, &molrs::depict::LayoutParams::default())
        .map_err(|e| WriteError::Unsupported(e.to_string()))?;
    Ok(molrs::depict::to_mol_block_2d(&g, &c, title))
}
