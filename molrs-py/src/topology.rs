use std::sync::Arc;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use molrs::topology::{topological_index, topological_indices_of, Family, TopologicalIndex};

use crate::mol::extract_mol_graph;

pub const FAMILY_NAMES: [&str; 11] = [
    "degree",
    "distance",
    "eccentricity",
    "resistance",
    "connectivity",
    "counts",
    "information",
    "spectral",
    "autocorrelation",
    "estate",
    "eta",
];

pub(crate) fn family_to_str(f: Family) -> &'static str {
    match f {
        Family::Degree => "degree",
        Family::Distance => "distance",
        Family::Eccentricity => "eccentricity",
        Family::Resistance => "resistance",
        Family::Connectivity => "connectivity",
        Family::Counts => "counts",
        Family::Information => "information",
        Family::Spectral => "spectral",
        Family::Autocorrelation => "autocorrelation",
        Family::EState => "estate",
        Family::Eta => "eta",
    }
}

pub(crate) fn parse_family(name: &str) -> PyResult<Family> {
    match name.trim().to_ascii_lowercase().as_str() {
        "degree" => Ok(Family::Degree),
        "distance" => Ok(Family::Distance),
        "eccentricity" => Ok(Family::Eccentricity),
        "resistance" => Ok(Family::Resistance),
        "connectivity" => Ok(Family::Connectivity),
        "counts" => Ok(Family::Counts),
        "information" => Ok(Family::Information),
        "spectral" => Ok(Family::Spectral),
        "autocorrelation" => Ok(Family::Autocorrelation),
        "estate" | "e_state" | "e-state" => Ok(Family::EState),
        "eta" => Ok(Family::Eta),
        other => Err(PyValueError::new_err(format!(
            "unknown topological index family {other:?}; expected one of {:?}",
            FAMILY_NAMES
        ))),
    }
}

pub(crate) fn parse_families(families: Option<Vec<String>>) -> PyResult<Vec<Family>> {
    match families {
        None => Ok(Family::ALL.to_vec()),
        Some(list) => list.iter().map(|s| parse_family(s)).collect(),
    }
}

pub(crate) fn indices_to_pydict<'py>(
    py: Python<'py>,
    items: Vec<TopologicalIndex>,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for item in items {
        dict.set_item(item.name, item.value)?;
    }
    Ok(dict)
}

/// Compute topological indices for a `Mol` or SMILES `str`, returning `{name: value | None}`.
#[pyfunction]
#[pyo3(name = "topological_indices", signature = (mol, families = None))]
pub fn py_topological_indices<'py>(
    py: Python<'py>,
    mol: &Bound<'_, PyAny>,
    families: Option<Vec<String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let g = extract_mol_graph(mol)?;
    let fams = parse_families(families)?;
    let items = py.detach(move || topological_indices_of(&g, &fams));
    indices_to_pydict(py, items)
}

/// Compute topological indices as a list of `(name, family, value | None)` tuples.
#[pyfunction]
#[pyo3(name = "topological_indices_detailed", signature = (mol, families = None))]
pub fn py_topological_indices_detailed(
    py: Python<'_>,
    mol: &Bound<'_, PyAny>,
    families: Option<Vec<String>>,
) -> PyResult<Vec<(String, String, Option<f64>)>> {
    let g = extract_mol_graph(mol)?;
    let fams = parse_families(families)?;
    let items = py.detach(move || topological_indices_of(&g, &fams));
    Ok(items
        .into_iter()
        .map(|it| (it.name, family_to_str(it.family).to_string(), it.value))
        .collect())
}

/// Compute a single topological index by name for a `Mol` or SMILES `str`.
#[pyfunction]
#[pyo3(name = "topological_index")]
pub fn py_topological_index(
    py: Python<'_>,
    mol: &Bound<'_, PyAny>,
    name: &str,
) -> PyResult<Option<f64>> {
    let g: Arc<_> = extract_mol_graph(mol)?;
    let name = name.to_string();
    Ok(py.detach(move || topological_index(&g, &name)))
}
