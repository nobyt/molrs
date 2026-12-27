use std::sync::Arc;

use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;

use molrs::graph::{build_molecule_graph, MoleculeGraph};
use molrs::smarts::{
    parse_smarts, smarts_has_match, smarts_matches, smarts_matches_with_stereo, MolView,
    SmartsPattern,
};

use crate::error::{chem_err, InvalidSmilesError};
use crate::mol::PyMol;

/// Compiled SMARTS pattern for substructure queries.
#[pyclass(name = "Smarts", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PySmarts {
    pub(crate) source: String,
    pub(crate) pattern: Arc<SmartsPattern>,
}

#[pymethods]
impl PySmarts {
    #[new]
    #[pyo3(signature = (pattern, *, smallest_rings = false))]
    fn new(pattern: &str, smallest_rings: bool) -> PyResult<Self> {
        let mut parsed = parse_smarts(pattern).map_err(InvalidSmilesError::new_err)?;
        if smallest_rings {
            parsed = parsed.with_smallest_ring_sizes();
        }
        Ok(PySmarts {
            source: pattern.to_string(),
            pattern: Arc::new(parsed),
        })
    }

    #[classmethod]
    #[pyo3(signature = (pattern, *, smallest_rings = false))]
    fn from_smarts(
        _cls: &Bound<'_, pyo3::types::PyType>,
        pattern: &str,
        smallest_rings: bool,
    ) -> PyResult<Self> {
        Self::new(pattern, smallest_rings)
    }

    /// Return a new `Smarts` where `r<n>` matches smallest ring size (Daylight/RDKit semantics).
    fn with_smallest_ring_sizes(&self) -> Self {
        PySmarts {
            source: self.source.clone(),
            pattern: Arc::new((*self.pattern).clone().with_smallest_ring_sizes()),
        }
    }

    #[getter]
    fn pattern(&self) -> &str {
        &self.source
    }

    #[getter]
    fn num_atoms(&self) -> usize {
        self.pattern.atoms.len()
    }

    #[getter]
    fn num_bonds(&self) -> usize {
        self.pattern.bonds.len()
    }

    #[getter]
    fn atom_maps(&self) -> Vec<Option<u32>> {
        self.pattern.atom_maps.clone()
    }

    /// Find all matches against a `Mol`, `MolView`, or SMILES `str`.
    #[pyo3(signature = (target, *, stereo = false))]
    fn matches(
        &self,
        py: Python<'_>,
        target: &Bound<'_, PyAny>,
        stereo: bool,
    ) -> PyResult<Vec<Vec<usize>>> {
        let pat = Arc::clone(&self.pattern);
        if let Ok(mv) = target.extract::<PyRef<'_, PyMolView>>() {
            if stereo {
                let g = Arc::clone(&mv.graph);
                Ok(py.detach(move || smarts_matches_with_stereo(&g, &pat)))
            } else {
                let v = Arc::clone(&mv.view);
                Ok(py.detach(move || smarts_matches(&v, &pat)))
            }
        } else if let Ok(mol) = target.extract::<PyRef<'_, PyMol>>() {
            let g = Arc::clone(&mol.graph);
            Ok(py.detach(move || {
                if stereo {
                    smarts_matches_with_stereo(&g, &pat)
                } else {
                    let v = MolView::build(&g);
                    smarts_matches(&v, &pat)
                }
            }))
        } else if let Ok(s) = target.extract::<String>() {
            let g = build_molecule_graph(&s).map_err(chem_err)?;
            Ok(py.detach(move || {
                if stereo {
                    smarts_matches_with_stereo(&g, &pat)
                } else {
                    let v = MolView::build(&g);
                    smarts_matches(&v, &pat)
                }
            }))
        } else {
            Err(PyTypeError::new_err("target must be a Mol, MolView, or SMILES str"))
        }
    }

    /// Return whether this SMARTS pattern matches `target` (`Mol`, `MolView`, or SMILES `str`).
    #[pyo3(signature = (target, *, stereo = false))]
    fn has_match(
        &self,
        py: Python<'_>,
        target: &Bound<'_, PyAny>,
        stereo: bool,
    ) -> PyResult<bool> {
        let pat = Arc::clone(&self.pattern);
        if let Ok(mv) = target.extract::<PyRef<'_, PyMolView>>() {
            if stereo {
                let g = Arc::clone(&mv.graph);
                Ok(py.detach(move || !smarts_matches_with_stereo(&g, &pat).is_empty()))
            } else {
                let v = Arc::clone(&mv.view);
                Ok(py.detach(move || smarts_has_match(&v, &pat)))
            }
        } else if let Ok(mol) = target.extract::<PyRef<'_, PyMol>>() {
            let g = Arc::clone(&mol.graph);
            Ok(py.detach(move || {
                if stereo {
                    !smarts_matches_with_stereo(&g, &pat).is_empty()
                } else {
                    let v = MolView::build(&g);
                    smarts_has_match(&v, &pat)
                }
            }))
        } else if let Ok(s) = target.extract::<String>() {
            let g = build_molecule_graph(&s).map_err(chem_err)?;
            Ok(py.detach(move || {
                if stereo {
                    !smarts_matches_with_stereo(&g, &pat).is_empty()
                } else {
                    let v = MolView::build(&g);
                    smarts_has_match(&v, &pat)
                }
            }))
        } else {
            Err(PyTypeError::new_err("target must be a Mol, MolView, or SMILES str"))
        }
    }

    fn __str__(&self) -> &str {
        &self.source
    }

    fn __repr__(&self) -> String {
        format!("Smarts({:?})", self.source)
    }
}

/// Precomputed molecule view for fast repeated SMARTS queries.
#[pyclass(name = "MolView", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyMolView {
    pub(crate) view: Arc<MolView>,
    pub(crate) graph: Arc<MoleculeGraph>,
}

#[pymethods]
impl PyMolView {
    #[new]
    fn new(mol: &Bound<'_, PyAny>) -> PyResult<Self> {
        let graph = crate::mol::extract_mol_graph(mol)?;
        let view = Arc::new(MolView::build(&graph));
        Ok(PyMolView { view, graph })
    }

    #[getter]
    fn num_atoms(&self) -> usize {
        self.view.n
    }

    /// Return all matches for a `Smarts` pattern or SMARTS `str`.
    #[pyo3(signature = (pattern, *, stereo = false, smallest_rings = false))]
    fn matches(
        &self,
        py: Python<'_>,
        pattern: &Bound<'_, PyAny>,
        stereo: bool,
        smallest_rings: bool,
    ) -> PyResult<Vec<Vec<usize>>> {
        let pat = extract_smarts_arc(pattern, smallest_rings)?;
        if stereo {
            let g = Arc::clone(&self.graph);
            Ok(py.detach(move || smarts_matches_with_stereo(&g, &pat)))
        } else {
            let v = Arc::clone(&self.view);
            Ok(py.detach(move || smarts_matches(&v, &pat)))
        }
    }

    /// Return whether a `Smarts` pattern or SMARTS `str` matches this molecule.
    #[pyo3(signature = (pattern, *, stereo = false, smallest_rings = false))]
    fn has_match(
        &self,
        py: Python<'_>,
        pattern: &Bound<'_, PyAny>,
        stereo: bool,
        smallest_rings: bool,
    ) -> PyResult<bool> {
        let pat = extract_smarts_arc(pattern, smallest_rings)?;
        if stereo {
            let g = Arc::clone(&self.graph);
            Ok(py.detach(move || !smarts_matches_with_stereo(&g, &pat).is_empty()))
        } else {
            let v = Arc::clone(&self.view);
            Ok(py.detach(move || smarts_has_match(&v, &pat)))
        }
    }

    fn __repr__(&self) -> String {
        format!("MolView(num_atoms={})", self.view.n)
    }
}

fn extract_smarts_arc(obj: &Bound<'_, PyAny>, smallest_rings: bool) -> PyResult<Arc<SmartsPattern>> {
    if let Ok(p) = obj.extract::<PyRef<'_, PySmarts>>() {
        Ok(Arc::clone(&p.pattern))
    } else if let Ok(s) = obj.extract::<String>() {
        let mut pat = parse_smarts(&s).map_err(InvalidSmilesError::new_err)?;
        if smallest_rings {
            pat = pat.with_smallest_ring_sizes();
        }
        Ok(Arc::new(pat))
    } else {
        Err(PyTypeError::new_err("pattern must be a Smarts or str"))
    }
}
