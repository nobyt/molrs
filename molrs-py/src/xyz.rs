use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;

use molrs::conformer::EmbedParams;
use molrs::elements::{atomic_number, SYMBOLS};
use molrs::geometry::Vec3;
use molrs::graph::build_molecule_graph;
use molrs::perceive::perceive;
use molrs::roundtrip::{roundtrip, Agreement, RoundtripParams};
use molrs::xyz::Xyz;

use crate::conformer::PyConformer;
use crate::error::{chem_err, perceive_err, roundtrip_err, xyz_err, EmbedErrorPy};
use crate::mol::PyMol;

fn symbol_for(z: u8) -> &'static str {
    if z == 0 {
        "X"
    } else {
        SYMBOLS.get(z as usize - 1).copied().unwrap_or("X")
    }
}

fn parse_element_item(obj: &Bound<'_, PyAny>) -> PyResult<u8> {
    if let Ok(z) = obj.extract::<u8>() {
        if z as usize <= SYMBOLS.len() {
            return Ok(z);
        }
        return Err(PyValueError::new_err(format!("invalid atomic number {z}")));
    }
    if let Ok(sym) = obj.extract::<String>() {
        let mut chars = sym.trim().chars();
        let Some(first) = chars.next() else {
            return Err(PyValueError::new_err("empty element symbol"));
        };
        let norm: String = first
            .to_uppercase()
            .chain(chars.flat_map(char::to_lowercase))
            .collect();
        return match norm.as_str() {
            "*" | "X" | "Xx" => Ok(0),
            "D" | "T" => Ok(1),
            _ => atomic_number(&norm)
                .ok_or_else(|| PyValueError::new_err(format!("unknown element symbol {sym:?}"))),
        };
    }
    Err(PyTypeError::new_err(
        "each atom must be an atomic number (int) or element symbol (str)",
    ))
}

/// XYZ coordinate frame (elements, 3D coordinates, and optional total charge).
#[pyclass(name = "Xyz", module = "molrs._molrs", eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyXyz {
    pub(crate) inner: Xyz,
}

#[pymethods]
impl PyXyz {
    #[new]
    #[pyo3(signature = (atoms, coords, charge = None))]
    fn new(
        atoms: Vec<Bound<'_, PyAny>>,
        coords: Vec<(f64, f64, f64)>,
        charge: Option<i32>,
    ) -> PyResult<Self> {
        if atoms.len() != coords.len() {
            return Err(PyValueError::new_err(format!(
                "atoms length ({}) must equal coords length ({})",
                atoms.len(),
                coords.len()
            )));
        }
        let parsed_atoms: Vec<u8> = atoms
            .iter()
            .map(parse_element_item)
            .collect::<PyResult<_>>()?;
        let parsed_coords: Vec<Vec3> = coords
            .into_iter()
            .enumerate()
            .map(|(i, (x, y, z))| {
                if x.is_finite() && y.is_finite() && z.is_finite() {
                    Ok(Vec3::new(x, y, z))
                } else {
                    Err(PyValueError::new_err(format!(
                        "non-finite coordinate at index {i}: ({x}, {y}, {z})"
                    )))
                }
            })
            .collect::<PyResult<_>>()?;
        Ok(PyXyz {
            inner: Xyz {
                atoms: parsed_atoms,
                coords: parsed_coords,
                charge,
            },
        })
    }

    /// Parse an XYZ text frame.
    #[classmethod]
    fn parse(_cls: &Bound<'_, pyo3::types::PyType>, text: &str) -> PyResult<Self> {
        let inner = Xyz::parse(text).map_err(xyz_err)?;
        Ok(PyXyz { inner })
    }

    /// Build an `Xyz` frame from a `Mol` and `Conformer`.
    #[classmethod]
    #[pyo3(signature = (mol, conformer, *, include_charge = true))]
    fn from_conformer(
        _cls: &Bound<'_, pyo3::types::PyType>,
        mol: &PyMol,
        conformer: &PyConformer,
        include_charge: bool,
    ) -> PyResult<Self> {
        if conformer.inner.coords.len() != mol.graph.atoms.len() {
            return Err(EmbedErrorPy::new_err(format!(
                "conformer atom count ({}) does not match molecule atom count ({})",
                conformer.inner.coords.len(),
                mol.graph.atoms.len()
            )));
        }
        let mut inner = Xyz::from_conformer(&mol.graph, &conformer.inner);
        if !include_charge {
            inner.charge = None;
        }
        Ok(PyXyz { inner })
    }

    /// Atomic numbers (0 for dummy atom `*`/`X`).
    #[getter]
    fn atoms(&self) -> Vec<u16> {
        self.inner.atoms.iter().map(|&z| u16::from(z)).collect()
    }

    /// Element symbols corresponding to `atoms`.
    #[getter]
    fn symbols(&self) -> Vec<String> {
        self.inner
            .atoms
            .iter()
            .map(|&z| symbol_for(z).to_string())
            .collect()
    }

    /// List of `(x, y, z)` coordinates in Ångströms.
    #[getter]
    fn coords(&self) -> Vec<(f64, f64, f64)> {
        self.inner.coords.iter().map(|c| (c.x, c.y, c.z)).collect()
    }

    /// Optional total molecular charge (`charge=N` in XYZ comment line).
    #[getter]
    fn charge(&self) -> Option<i32> {
        self.inner.charge
    }

    #[setter]
    fn set_charge(&mut self, charge: Option<i32>) {
        self.inner.charge = charge;
    }

    /// Format as an XYZ string.
    fn to_xyz_string(&self) -> String {
        self.inner.to_string()
    }

    /// Perceive bonds, bond orders, formal charges, and stereochemistry from coordinates.
    fn perceive(&self, py: Python<'_>) -> PyResult<PyPerceived> {
        let xyz = self.inner.clone();
        let res = py
            .detach(move || perceive(&xyz))
            .map_err(perceive_err)?;
        Ok(PyPerceived {
            smiles: res.smiles,
            atom_order: res.atom_order,
        })
    }

    /// Perceive bonds and return the resulting `Mol`.
    fn to_mol(&self, py: Python<'_>) -> PyResult<PyMol> {
        let xyz = self.inner.clone();
        let graph = py.detach(move || -> PyResult<_> {
            let p = perceive(&xyz).map_err(perceive_err)?;
            build_molecule_graph(&p.smiles).map_err(chem_err)
        })?;
        Ok(PyMol::from_graph(graph))
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __len__(&self) -> usize {
        self.inner.atoms.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Xyz(num_atoms={}, charge={:?})",
            self.inner.atoms.len(),
            self.inner.charge
        )
    }
}

/// Bond perception result from 3D coordinates.
#[pyclass(name = "Perceived", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyPerceived {
    #[pyo3(get)]
    pub smiles: String,
    #[pyo3(get)]
    pub atom_order: Vec<usize>,
}

#[pymethods]
impl PyPerceived {
    /// Parse `self.smiles` into a `Mol`.
    fn to_mol(&self) -> PyResult<PyMol> {
        let g = build_molecule_graph(&self.smiles).map_err(chem_err)?;
        Ok(PyMol::from_graph(g))
    }

    fn __str__(&self) -> &str {
        &self.smiles
    }

    fn __repr__(&self) -> String {
        format!(
            "Perceived(smiles={:?}, atom_order={:?})",
            self.smiles, self.atom_order
        )
    }
}

/// Result of a SMILES -> 3D -> XYZ -> perceive -> SMILES roundtrip verification.
#[pyclass(name = "RoundtripResult", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyRoundtripResult {
    #[pyo3(get)]
    pub xyz: String,
    #[pyo3(get)]
    pub smiles: String,
    #[pyo3(get)]
    pub atom_order: Vec<usize>,
    #[pyo3(get)]
    pub agreement: String,
}

#[pymethods]
impl PyRoundtripResult {
    fn __repr__(&self) -> String {
        format!(
            "RoundtripResult(agreement={:?}, smiles={:?})",
            self.agreement, self.smiles
        )
    }
}

fn agreement_str(a: Agreement) -> &'static str {
    match a {
        Agreement::Exact => "exact",
        Agreement::Resonance => "resonance",
        Agreement::Stereo => "stereo",
        Agreement::Constitution => "constitution",
    }
}

/// Run a SMILES -> 3D -> XYZ -> bond perception -> SMILES roundtrip test.
#[pyfunction]
#[pyo3(signature = (
    smiles,
    *,
    seed = None,
    max_attempts = None,
    optimize = None,
    use_exp_torsions = None,
    write_charge = true,
))]
#[allow(clippy::too_many_arguments)]
pub fn roundtrip_xyz(
    py: Python<'_>,
    smiles: &str,
    seed: Option<u64>,
    max_attempts: Option<u32>,
    optimize: Option<bool>,
    use_exp_torsions: Option<bool>,
    write_charge: bool,
) -> PyResult<PyRoundtripResult> {
    let mut embed = EmbedParams::default();
    if let Some(s) = seed {
        embed.seed = s;
    }
    if let Some(m) = max_attempts {
        embed.max_attempts = m;
    }
    if let Some(o) = optimize {
        embed.optimize = o;
    }
    if let Some(t) = use_exp_torsions {
        embed.use_exp_torsions = t;
    }
    let params = RoundtripParams {
        embed,
        write_charge,
    };
    let smiles = smiles.to_string();
    let res = py
        .detach(move || roundtrip(&smiles, &params))
        .map_err(roundtrip_err)?;
    Ok(PyRoundtripResult {
        xyz: res.xyz,
        smiles: res.perceived.smiles,
        atom_order: res.perceived.atom_order,
        agreement: agreement_str(res.agreement).to_string(),
    })
}
