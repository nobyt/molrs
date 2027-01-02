//! Chemical name → structure (`name2struct`).

use pyo3::create_exception;
use pyo3::prelude::*;

use molrs::graph::build_molecule_graph;

use crate::error::{chem_err, MolrsError};
use crate::mol::PyMol;

create_exception!(molrs._molrs, InvalidNameError, MolrsError, "Raised when a chemical name cannot be read.");

fn read(py: Python<'_>, name: &str) -> PyResult<name2struct::ParseResult> {
    py.detach(|| name2struct::parse(name)).map_err(|e| InvalidNameError::new_err(e.to_string()))
}

fn smiles_of(r: &name2struct::ParseResult) -> PyResult<String> {
    r.to_smiles().map_err(|e| InvalidNameError::new_err(e.to_string()))
}

/// Read a chemical name (IUPAC, CAS or PubChem style) into a `Mol`.
#[pyfunction]
fn from_name(py: Python<'_>, name: &str) -> PyResult<PyMol> {
    let smiles = smiles_of(&read(py, name)?)?;
    Ok(PyMol::from_graph(build_molecule_graph(&smiles).map_err(chem_err)?))
}

/// Read a chemical name and return its SMILES.
#[pyfunction]
#[pyo3(signature = (name, *, canonical = false))]
fn name_to_smiles(py: Python<'_>, name: &str, canonical: bool) -> PyResult<String> {
    let r = read(py, name)?;
    if canonical {
        r.to_canonical_smiles().map_err(|e| InvalidNameError::new_err(e.to_string()))
    } else {
        smiles_of(&r)
    }
}

/// Return the bracketed part that keeps a name from being read.
///
/// `None` when the name can be read, or when the cause is outside the brackets or in several of them.
#[pyfunction]
fn unread_part(py: Python<'_>, name: &str) -> Option<String> {
    py.detach(|| name2struct::unread_part(name)).map(|r| name[r].to_string())
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("InvalidNameError", m.py().get_type::<InvalidNameError>())?;
    m.add_function(wrap_pyfunction!(from_name, m)?)?;
    m.add_function(wrap_pyfunction!(name_to_smiles, m)?)?;
    m.add_function(wrap_pyfunction!(unread_part, m)?)?;
    Ok(())
}
