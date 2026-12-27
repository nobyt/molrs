use pyo3::create_exception;
use pyo3::exceptions::PyException;
use pyo3::prelude::*;

use molrs::conformer::EmbedError;
use molrs::depict::DepictError;
use molrs::edit::EditError;
use molrs::inchi::InchiError;
use molrs::perceive::PerceiveError;
use molrs::roundtrip::RoundtripError;
use molrs::xyz::XyzError;
use molrs::ChemError;

create_exception!(molrs._molrs, MolrsError, PyException, "Base exception for all molrs errors.");
create_exception!(molrs._molrs, InvalidSmilesError, MolrsError, "Raised when a SMILES, SMARTS, CXSMILES, or CXSMARTS string cannot be parsed.");
create_exception!(molrs._molrs, UnsupportedError, MolrsError, "Raised when a valid structure is not supported or exceeds implementation limits.");
create_exception!(molrs._molrs, InchiErrorPy, MolrsError, "Raised when InChI generation fails.");
create_exception!(molrs._molrs, DepictErrorPy, MolrsError, "Raised when 2D coordinate layout or image rendering fails.");
create_exception!(molrs._molrs, EmbedErrorPy, MolrsError, "Raised when 3D conformer embedding fails.");
create_exception!(molrs._molrs, XyzErrorPy, MolrsError, "Raised when an XYZ string cannot be parsed.");
create_exception!(molrs._molrs, PerceiveErrorPy, MolrsError, "Raised when bond perception from 3D coordinates fails.");
create_exception!(molrs._molrs, EditErrorPy, MolrsError, "Raised when a molecular graph mutation is invalid.");

pub(crate) fn chem_err(err: ChemError) -> PyErr {
    match err {
        ChemError::InvalidSmiles(msg) => InvalidSmilesError::new_err(msg),
        ChemError::Unsupported(msg) => UnsupportedError::new_err(msg),
    }
}

pub(crate) fn inchi_err(err: InchiError) -> PyErr {
    match err {
        InchiError::InvalidSmiles(msg) => InvalidSmilesError::new_err(msg),
        InchiError::Unsupported(msg) => InchiErrorPy::new_err(msg),
    }
}

pub(crate) fn depict_err(err: DepictError) -> PyErr {
    match err {
        DepictError::InvalidSmiles(msg) => InvalidSmilesError::new_err(msg),
        other => DepictErrorPy::new_err(other.to_string()),
    }
}

pub(crate) fn embed_err(err: EmbedError) -> PyErr {
    EmbedErrorPy::new_err(err.to_string())
}

pub(crate) fn xyz_err(err: XyzError) -> PyErr {
    XyzErrorPy::new_err(err.to_string())
}

pub(crate) fn perceive_err(err: PerceiveError) -> PyErr {
    PerceiveErrorPy::new_err(err.to_string())
}

pub(crate) fn roundtrip_err(err: RoundtripError) -> PyErr {
    match err {
        RoundtripError::Input(e) => chem_err(e),
        RoundtripError::Embed(e) => embed_err(e),
        RoundtripError::Perceive(e) => perceive_err(e),
    }
}

pub(crate) fn edit_err(err: EditError) -> PyErr {
    let msg = match err {
        EditError::ValenceExceeded {
            atom_idx,
            attempted,
            max,
        } => format!("valence exceeded on atom {atom_idx}: attempted {attempted}, max {max}"),
        EditError::AtomNotFound(idx) => format!("atom index {idx} not found"),
        EditError::BondNotFound(a, b) => format!("bond between atoms {a} and {b} not found"),
        EditError::BondAlreadyExists(a, b) => {
            format!("bond between atoms {a} and {b} already exists")
        }
        EditError::InvalidBondOrder(o) => {
            format!("invalid bond order {o} (expected 1.0, 2.0, or 3.0)")
        }
    };
    EditErrorPy::new_err(msg)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("MolrsError", py.get_type::<MolrsError>())?;
    m.add("InvalidSmilesError", py.get_type::<InvalidSmilesError>())?;
    m.add("UnsupportedError", py.get_type::<UnsupportedError>())?;
    m.add("InchiError", py.get_type::<InchiErrorPy>())?;
    m.add("DepictError", py.get_type::<DepictErrorPy>())?;
    m.add("EmbedError", py.get_type::<EmbedErrorPy>())?;
    m.add("XyzError", py.get_type::<XyzErrorPy>())?;
    m.add("PerceiveError", py.get_type::<PerceiveErrorPy>())?;
    m.add("EditError", py.get_type::<EditErrorPy>())?;
    Ok(())
}
