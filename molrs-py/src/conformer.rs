use std::sync::Arc;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use molrs::conformer::{molblock, verify_stereo_3d, Conformer};
use molrs::geometry::{kabsch as rust_kabsch, kabsch_rmsd as rust_kabsch_rmsd, Superposition, Vec3};
use molrs::xyz::Xyz;

use crate::error::EmbedErrorPy;
use crate::mol::PyMol;
use crate::xyz::PyXyz;

/// 3D conformer holding atomic coordinates in Ångströms (including explicit hydrogens).
#[pyclass(name = "Conformer", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyConformer {
    pub(crate) inner: Arc<Conformer>,
}

#[pymethods]
impl PyConformer {
    #[new]
    fn new(coords: Vec<(f64, f64, f64)>) -> PyResult<Self> {
        let vecs = to_vec3s(coords)?;
        Ok(PyConformer {
            inner: Arc::new(Conformer { coords: vecs }),
        })
    }

    /// List of `(x, y, z)` coordinates in Ångströms.
    #[getter]
    fn coords(&self) -> Vec<(f64, f64, f64)> {
        self.inner.coords.iter().map(|c| (c.x, c.y, c.z)).collect()
    }

    #[getter]
    fn num_atoms(&self) -> usize {
        self.inner.coords.len()
    }

    /// Export a 3D V2000 MOL block for `mol`.
    #[pyo3(signature = (mol, title = ""))]
    fn to_mol_block(&self, mol: &PyMol, title: &str) -> PyResult<String> {
        self.check_len(mol)?;
        Ok(molblock::to_mol_block(&mol.graph, &self.inner, title))
    }

    /// Convert this conformer and `mol` into an `Xyz` coordinate frame.
    #[pyo3(signature = (mol, *, include_charge = true))]
    fn to_xyz(&self, mol: &PyMol, include_charge: bool) -> PyResult<PyXyz> {
        self.check_len(mol)?;
        let mut xyz = Xyz::from_conformer(&mol.graph, &self.inner);
        if !include_charge {
            xyz.charge = None;
        }
        Ok(PyXyz { inner: xyz })
    }

    /// Verify that these 3D coordinates reproduce all R/S and E/Z stereo specifications of `mol`.
    fn verify_stereo(&self, mol: &PyMol) -> PyResult<bool> {
        self.check_len(mol)?;
        Ok(verify_stereo_3d(&mol.graph, &self.inner))
    }

    /// Compute proper-rotation Kabsch RMSD (Å) against another `Conformer`.
    fn rmsd(&self, other: &PyConformer) -> PyResult<f64> {
        if self.inner.coords.len() != other.inner.coords.len() {
            return Err(PyValueError::new_err(format!(
                "coordinate count mismatch: {} vs {}",
                self.inner.coords.len(),
                other.inner.coords.len()
            )));
        }
        if self.inner.coords.is_empty() {
            return Err(PyValueError::new_err("cannot compute RMSD on empty conformers"));
        }
        Ok(rust_kabsch_rmsd(&self.inner.coords, &other.inner.coords))
    }

    fn __len__(&self) -> usize {
        self.inner.coords.len()
    }

    fn __repr__(&self) -> String {
        format!("Conformer(num_atoms={})", self.inner.coords.len())
    }
}

impl PyConformer {
    fn check_len(&self, mol: &PyMol) -> PyResult<()> {
        if self.inner.coords.len() != mol.graph.atoms.len() {
            return Err(EmbedErrorPy::new_err(format!(
                "conformer atom count ({}) does not match molecule atom count ({})",
                self.inner.coords.len(),
                mol.graph.atoms.len()
            )));
        }
        Ok(())
    }
}

/// Optimal proper-rotation superposition from Kabsch alignment (`q ≈ R · (p - p_centroid) + q_centroid`).
#[pyclass(name = "Superposition", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PySuperposition {
    pub(crate) inner: Superposition,
}

#[pymethods]
impl PySuperposition {
    #[getter]
    fn rmsd(&self) -> f64 {
        self.inner.rmsd
    }

    /// 3x3 proper rotation matrix (det = +1).
    #[getter]
    fn rotation(&self) -> Vec<Vec<f64>> {
        self.inner
            .rotation
            .0
            .iter()
            .map(|row| row.to_vec())
            .collect()
    }

    #[getter]
    fn p_centroid(&self) -> (f64, f64, f64) {
        let c = self.inner.p_centroid;
        (c.x, c.y, c.z)
    }

    #[getter]
    fn q_centroid(&self) -> (f64, f64, f64) {
        let c = self.inner.q_centroid;
        (c.x, c.y, c.z)
    }

    /// Transform a single point `(x, y, z)` from P frame to Q frame.
    fn transform_point(&self, point: (f64, f64, f64)) -> (f64, f64, f64) {
        let out = self.inner.transform(Vec3::new(point.0, point.1, point.2));
        (out.x, out.y, out.z)
    }

    /// Transform a list of points `[(x, y, z), ...]` from P frame to Q frame.
    fn apply(&self, coords: Vec<(f64, f64, f64)>) -> Vec<(f64, f64, f64)> {
        coords
            .into_iter()
            .map(|(x, y, z)| {
                let out = self.inner.transform(Vec3::new(x, y, z));
                (out.x, out.y, out.z)
            })
            .collect()
    }

    fn __repr__(&self) -> String {
        format!("Superposition(rmsd={:.6})", self.inner.rmsd)
    }
}

fn to_vec3s(coords: Vec<(f64, f64, f64)>) -> PyResult<Vec<Vec3>> {
    coords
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
        .collect()
}

/// Compute optimal proper-rotation Kabsch superposition aligning point set `p` onto `q`.
#[pyfunction]
pub fn kabsch(p: Vec<(f64, f64, f64)>, q: Vec<(f64, f64, f64)>) -> PyResult<PySuperposition> {
    if p.len() != q.len() {
        return Err(PyValueError::new_err(format!(
            "point count mismatch: {} vs {}",
            p.len(),
            q.len()
        )));
    }
    if p.is_empty() {
        return Err(PyValueError::new_err("point sets must not be empty"));
    }
    let pv = to_vec3s(p)?;
    let qv = to_vec3s(q)?;
    Ok(PySuperposition {
        inner: rust_kabsch(&pv, &qv),
    })
}

/// Compute optimal proper-rotation Kabsch RMSD between point sets `p` and `q`.
#[pyfunction]
pub fn kabsch_rmsd(p: Vec<(f64, f64, f64)>, q: Vec<(f64, f64, f64)>) -> PyResult<f64> {
    if p.len() != q.len() {
        return Err(PyValueError::new_err(format!(
            "point count mismatch: {} vs {}",
            p.len(),
            q.len()
        )));
    }
    if p.is_empty() {
        return Err(PyValueError::new_err("point sets must not be empty"));
    }
    let pv = to_vec3s(p)?;
    let qv = to_vec3s(q)?;
    Ok(rust_kabsch_rmsd(&pv, &qv))
}
