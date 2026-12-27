mod conformer;
mod cxsmiles;
mod depict;
mod error;
mod mol;
mod smarts;
mod topology;
mod xyz;

use std::sync::Arc;

use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;

use molrs::canon::to_canonical_smiles;
use molrs::conformer::{embed_molecule, EmbedParams};
use molrs::depict::{compute_coords_2d, to_png, to_svg, LayoutParams};
use molrs::elements::{atomic_number as rust_atomic_number, covalent_radius as rust_covalent_radius, SYMBOLS};
use molrs::graph::build_molecule_graph;
use molrs::inchi;
use molrs::perceive::perceive;
use molrs::rings::symmetrized_sssr as rust_symmetrized_sssr;
use molrs::xyz::Xyz;

use crate::conformer::{kabsch, kabsch_rmsd, PyConformer, PySuperposition};
use crate::cxsmiles::{
    PyCxSmarts, PyCxSmiles, PyCxTarget, PyMarkush, PyMarkushGroup, PyMarkushMatch, PyMarkushTarget,
};
use crate::depict::{resolve_style, PyCoords2D, PyStyle, PyWedge};
use crate::error::{chem_err, depict_err, embed_err, inchi_err, perceive_err, xyz_err};
use crate::mol::{extract_mol_graph, PyAtom, PyBond, PyMol};
use crate::smarts::{PyMolView, PySmarts};
use crate::topology::{
    py_topological_index, py_topological_indices, py_topological_indices_detailed, FAMILY_NAMES,
};
use crate::xyz::{roundtrip_xyz, PyPerceived, PyRoundtripResult, PyXyz};

/// Parse a SMILES string into a `Mol`.
#[pyfunction]
fn from_smiles(smiles: &str) -> PyResult<PyMol> {
    let g = build_molecule_graph(smiles).map_err(chem_err)?;
    Ok(PyMol::from_graph(g))
}

/// Return the canonical SMILES of a `Mol` or SMILES `str`.
#[pyfunction]
fn canonical_smiles(mol: &Bound<'_, PyAny>) -> PyResult<String> {
    let g = extract_mol_graph(mol)?;
    Ok(to_canonical_smiles(&g))
}

/// Return the Hill molecular formula of a `Mol` or SMILES `str`.
#[pyfunction]
fn formula(mol: &Bound<'_, PyAny>) -> PyResult<String> {
    let g = extract_mol_graph(mol)?;
    Ok(inchi::formula(&g))
}

/// Generate Standard InChI (`InChI=1S/...`) for a `Mol` or SMILES `str`.
#[pyfunction]
fn to_inchi(py: Python<'_>, mol: &Bound<'_, PyAny>) -> PyResult<String> {
    let g = extract_mol_graph(mol)?;
    py.detach(move || inchi::to_inchi(&g)).map_err(inchi_err)
}

/// Generate Standard InChIKey for a `Mol` or SMILES `str`.
#[pyfunction]
fn to_inchi_key(py: Python<'_>, mol: &Bound<'_, PyAny>) -> PyResult<String> {
    let g = extract_mol_graph(mol)?;
    py.detach(move || inchi::to_inchi_key(&g)).map_err(inchi_err)
}

/// Compute a Standard InChIKey directly from a Standard InChI string.
#[pyfunction]
fn inchi_key_from_inchi(inchi_str: &str) -> String {
    inchi::inchi_key_from_string(inchi_str)
}

/// Render a `Mol` or SMILES `str` directly to an SVG string.
#[pyfunction]
#[pyo3(signature = (mol, *, style = None))]
fn depict_svg(
    py: Python<'_>,
    mol: &Bound<'_, PyAny>,
    style: Option<&Bound<'_, PyAny>>,
) -> PyResult<String> {
    let g = extract_mol_graph(mol)?;
    let style = resolve_style(style)?;
    py.detach(move || -> PyResult<String> {
        let coords = compute_coords_2d(&g, &LayoutParams::default()).map_err(depict_err)?;
        Ok(to_svg(&g, &coords, &style))
    })
}

/// Render a `Mol` or SMILES `str` directly to PNG bytes.
#[pyfunction]
#[pyo3(signature = (mol, *, style = None, dpi = 150.0))]
fn depict_png(
    py: Python<'_>,
    mol: &Bound<'_, PyAny>,
    style: Option<&Bound<'_, PyAny>>,
    dpi: f64,
) -> PyResult<Vec<u8>> {
    let g = extract_mol_graph(mol)?;
    let style = resolve_style(style)?;
    py.detach(move || -> PyResult<Vec<u8>> {
        let coords = compute_coords_2d(&g, &LayoutParams::default()).map_err(depict_err)?;
        to_png(&g, &coords, &style, dpi).map_err(depict_err)
    })
}

/// Generate a 3D `Conformer` for a `Mol` or SMILES `str`.
#[pyfunction]
#[pyo3(signature = (mol, *, seed = None, max_attempts = None, optimize = None, use_exp_torsions = None))]
fn embed_3d(
    py: Python<'_>,
    mol: &Bound<'_, PyAny>,
    seed: Option<u64>,
    max_attempts: Option<u32>,
    optimize: Option<bool>,
    use_exp_torsions: Option<bool>,
) -> PyResult<PyConformer> {
    let g = extract_mol_graph(mol)?;
    let mut params = EmbedParams::default();
    if let Some(s) = seed {
        params.seed = s;
    }
    if let Some(m) = max_attempts {
        params.max_attempts = m;
    }
    if let Some(o) = optimize {
        params.optimize = o;
    }
    if let Some(t) = use_exp_torsions {
        params.use_exp_torsions = t;
    }
    let conf = py
        .detach(move || embed_molecule(&g, &params))
        .map_err(embed_err)?;
    Ok(PyConformer {
        inner: Arc::new(conf),
    })
}

/// Parse an XYZ text frame into an `Xyz` object.
#[pyfunction]
fn parse_xyz(text: &str) -> PyResult<PyXyz> {
    let inner = Xyz::parse(text).map_err(xyz_err)?;
    Ok(PyXyz { inner })
}

/// Perceive bonds, bond orders, charges, and stereo from an `Xyz` object or XYZ text string.
#[pyfunction]
fn perceive_xyz(py: Python<'_>, xyz: &Bound<'_, PyAny>) -> PyResult<PyPerceived> {
    let frame = if let Ok(x) = xyz.extract::<PyRef<'_, PyXyz>>() {
        x.inner.clone()
    } else if let Ok(s) = xyz.extract::<String>() {
        Xyz::parse(&s).map_err(xyz_err)?
    } else {
        return Err(PyTypeError::new_err("expected an Xyz or str"));
    };
    let res = py
        .detach(move || perceive(&frame))
        .map_err(perceive_err)?;
    Ok(PyPerceived {
        smiles: res.smiles,
        atom_order: res.atom_order,
    })
}

/// Parse a SMARTS pattern string into a `Smarts` object.
#[pyfunction]
#[pyo3(signature = (pattern, *, smallest_rings = false))]
fn parse_smarts(pattern: &str, smallest_rings: bool) -> PyResult<PySmarts> {
    let mut parsed =
        molrs::smarts::parse_smarts(pattern).map_err(crate::error::InvalidSmilesError::new_err)?;
    if smallest_rings {
        parsed = parsed.with_smallest_ring_sizes();
    }
    Ok(PySmarts {
        source: pattern.to_string(),
        pattern: Arc::new(parsed),
    })
}

/// Parse a CXSMILES string into a `CxSmiles` object.
#[pyfunction]
#[pyo3(signature = (text, *, lenient = false))]
fn parse_cxsmiles(text: &str, lenient: bool) -> PyResult<PyCxSmiles> {
    let parsed = if lenient {
        molrs::cxsmiles::parse_cxsmiles_lenient(text)
    } else {
        molrs::cxsmiles::parse_cxsmiles(text)
    }
    .map_err(chem_err)?;
    Ok(PyCxSmiles {
        inner: Arc::new(parsed),
    })
}

/// Parse a CXSMARTS string into a `CxSmarts` object.
#[pyfunction]
#[pyo3(signature = (text, *, lenient = false))]
fn parse_cxsmarts(text: &str, lenient: bool) -> PyResult<PyCxSmarts> {
    let parsed = if lenient {
        molrs::cxsmiles::parse_cxsmarts_lenient(text)
    } else {
        molrs::cxsmiles::parse_cxsmarts(text)
    }
    .map_err(chem_err)?;
    Ok(PyCxSmarts {
        inner: Arc::new(parsed),
    })
}

/// Look up atomic number from an element symbol (e.g. `"C"` -> `6`), or `None`.
#[pyfunction]
fn atomic_number(symbol: &str) -> Option<u8> {
    rust_atomic_number(symbol)
}

/// Look up element symbol from an atomic number (1..=118), or `None`.
#[pyfunction]
fn element_symbol(atomic_num: u8) -> Option<&'static str> {
    if atomic_num == 0 {
        None
    } else {
        SYMBOLS.get(atomic_num as usize - 1).copied()
    }
}

/// Return covalent radius in Ångströms for `atomic_num`.
#[pyfunction]
fn covalent_radius(atomic_num: u8) -> f64 {
    rust_covalent_radius(atomic_num)
}

/// Compute symmetrized SSSR rings for a graph with `n_atoms` vertices and undirected `bonds`.
#[pyfunction]
fn symmetrized_sssr(n_atoms: usize, bonds: Vec<(usize, usize)>) -> PyResult<Vec<Vec<usize>>> {
    for &(a, b) in &bonds {
        if a >= n_atoms || b >= n_atoms {
            return Err(PyValueError::new_err(format!(
                "bond ({a}, {b}) has atom index out of range for n_atoms={n_atoms}"
            )));
        }
    }
    Ok(rust_symmetrized_sssr(n_atoms, &bonds))
}

#[pymodule]
fn _molrs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add(
        "TOPOLOGICAL_FAMILIES",
        pyo3::types::PyTuple::new(m.py(), FAMILY_NAMES)?,
    )?;

    error::register(m)?;

    // Core molecule classes
    m.add_class::<PyMol>()?;
    m.add_class::<PyAtom>()?;
    m.add_class::<PyBond>()?;

    // SMARTS
    m.add_class::<PySmarts>()?;
    m.add_class::<PyMolView>()?;

    // 2D depiction
    m.add_class::<PyStyle>()?;
    m.add_class::<PyWedge>()?;
    m.add_class::<PyCoords2D>()?;

    // 3D conformers & geometry
    m.add_class::<PyConformer>()?;
    m.add_class::<PySuperposition>()?;

    // XYZ & perception
    m.add_class::<PyXyz>()?;
    m.add_class::<PyPerceived>()?;
    m.add_class::<PyRoundtripResult>()?;

    // CXSMILES / CXSMARTS / Markush
    m.add_class::<PyCxSmiles>()?;
    m.add_class::<PyCxTarget>()?;
    m.add_class::<PyCxSmarts>()?;
    m.add_class::<PyMarkush>()?;
    m.add_class::<PyMarkushTarget>()?;
    m.add_class::<PyMarkushMatch>()?;
    m.add_class::<PyMarkushGroup>()?;

    // Top-level convenience functions
    m.add_function(wrap_pyfunction!(from_smiles, m)?)?;
    m.add_function(wrap_pyfunction!(canonical_smiles, m)?)?;
    m.add_function(wrap_pyfunction!(formula, m)?)?;
    m.add_function(wrap_pyfunction!(to_inchi, m)?)?;
    m.add_function(wrap_pyfunction!(to_inchi_key, m)?)?;
    m.add_function(wrap_pyfunction!(inchi_key_from_inchi, m)?)?;
    m.add_function(wrap_pyfunction!(depict_svg, m)?)?;
    m.add_function(wrap_pyfunction!(depict_png, m)?)?;
    m.add_function(wrap_pyfunction!(embed_3d, m)?)?;
    m.add_function(wrap_pyfunction!(parse_xyz, m)?)?;
    m.add_function(wrap_pyfunction!(perceive_xyz, m)?)?;
    m.add_function(wrap_pyfunction!(roundtrip_xyz, m)?)?;
    m.add_function(wrap_pyfunction!(parse_smarts, m)?)?;
    m.add_function(wrap_pyfunction!(parse_cxsmiles, m)?)?;
    m.add_function(wrap_pyfunction!(parse_cxsmarts, m)?)?;
    m.add_function(wrap_pyfunction!(py_topological_indices, m)?)?;
    m.add_function(wrap_pyfunction!(py_topological_indices_detailed, m)?)?;
    m.add_function(wrap_pyfunction!(py_topological_index, m)?)?;
    m.add_function(wrap_pyfunction!(kabsch, m)?)?;
    m.add_function(wrap_pyfunction!(kabsch_rmsd, m)?)?;
    m.add_function(wrap_pyfunction!(atomic_number, m)?)?;
    m.add_function(wrap_pyfunction!(element_symbol, m)?)?;
    m.add_function(wrap_pyfunction!(covalent_radius, m)?)?;
    m.add_function(wrap_pyfunction!(symmetrized_sssr, m)?)?;

    Ok(())
}
