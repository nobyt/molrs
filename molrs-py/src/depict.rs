use std::sync::Arc;

use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;

use molrs::depict::{
    to_mol_block_2d, to_png, to_svg, verify_stereo_2d, Coords2D, Style, Wedge, WedgeDir,
};

use crate::error::{depict_err, DepictErrorPy};
use crate::mol::PyMol;

/// Resolve an optional `Style | str | None` argument into a Rust `Style`.
pub(crate) fn resolve_style(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Style> {
    let Some(obj) = obj else {
        return Ok(Style::iupac_default());
    };
    if obj.is_none() {
        return Ok(Style::iupac_default());
    }
    if let Ok(s) = obj.extract::<PyRef<'_, PyStyle>>() {
        return Ok(s.inner.clone());
    }
    if let Ok(name) = obj.extract::<String>() {
        return style_from_name(&name);
    }
    Err(PyTypeError::new_err(
        "style must be a Style instance, a preset name str, or None",
    ))
}

pub(crate) fn style_from_name(name: &str) -> PyResult<Style> {
    match name.trim().to_ascii_lowercase().as_str() {
        "iupac" | "iupac_default" | "default" => Ok(Style::iupac_default()),
        "acs" | "acs_1996" | "acs1996" => Ok(Style::acs_1996()),
        "nature" => Ok(Style::nature()),
        "rsc" => Ok(Style::rsc()),
        "wiley" => Ok(Style::wiley()),
        other => Err(PyValueError::new_err(format!(
            "unknown style preset {other:?}; expected one of 'iupac', 'acs_1996', 'nature', 'rsc', 'wiley'"
        ))),
    }
}

fn check_positive(name: &str, v: f64) -> PyResult<f64> {
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err(PyValueError::new_err(format!(
            "{name} must be finite and positive, got {v}"
        )))
    }
}

fn check_non_negative(name: &str, v: f64) -> PyResult<f64> {
    if v.is_finite() && v >= 0.0 {
        Ok(v)
    } else {
        Err(PyValueError::new_err(format!(
            "{name} must be finite and non-negative, got {v}"
        )))
    }
}

fn check_opt_positive(name: &str, v: Option<f64>) -> PyResult<Option<f64>> {
    match v {
        Some(x) => Ok(Some(check_positive(name, x)?)),
        None => Ok(None),
    }
}

/// 2D depiction style (ChemDraw-compatible metrics and journal presets).
#[pyclass(name = "Style", module = "molrs._molrs", eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyStyle {
    pub(crate) inner: Style,
}

#[pymethods]
impl PyStyle {
    #[new]
    #[pyo3(signature = (
        *,
        bond_length_pt = None,
        bond_spacing_frac = None,
        line_width_pt = None,
        bold_width_pt = None,
        hash_spacing_pt = None,
        margin_width_pt = None,
        font_size_pt = None,
        max_width_single_col_in = None,
        max_width_double_col_in = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        bond_length_pt: Option<f64>,
        bond_spacing_frac: Option<f64>,
        line_width_pt: Option<f64>,
        bold_width_pt: Option<f64>,
        hash_spacing_pt: Option<f64>,
        margin_width_pt: Option<f64>,
        font_size_pt: Option<f64>,
        max_width_single_col_in: Option<f64>,
        max_width_double_col_in: Option<f64>,
    ) -> PyResult<Self> {
        let mut s = Style::iupac_default();
        if let Some(v) = bond_length_pt {
            s.bond_length_pt = check_positive("bond_length_pt", v)?;
        }
        if let Some(v) = bond_spacing_frac {
            s.bond_spacing_frac = check_positive("bond_spacing_frac", v)?;
        }
        if let Some(v) = line_width_pt {
            s.line_width_pt = check_positive("line_width_pt", v)?;
        }
        if let Some(v) = bold_width_pt {
            s.bold_width_pt = check_positive("bold_width_pt", v)?;
        }
        if let Some(v) = hash_spacing_pt {
            s.hash_spacing_pt = check_positive("hash_spacing_pt", v)?;
        }
        if let Some(v) = margin_width_pt {
            s.margin_width_pt = check_non_negative("margin_width_pt", v)?;
        }
        if let Some(v) = font_size_pt {
            s.font_size_pt = check_positive("font_size_pt", v)?;
        }
        if max_width_single_col_in.is_some() {
            s.max_width_single_col_in =
                check_opt_positive("max_width_single_col_in", max_width_single_col_in)?;
        }
        if max_width_double_col_in.is_some() {
            s.max_width_double_col_in =
                check_opt_positive("max_width_double_col_in", max_width_double_col_in)?;
        }
        Ok(PyStyle { inner: s })
    }

    #[classmethod]
    fn iupac_default(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        PyStyle {
            inner: Style::iupac_default(),
        }
    }

    #[classmethod]
    fn acs_1996(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        PyStyle {
            inner: Style::acs_1996(),
        }
    }

    #[classmethod]
    fn nature(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        PyStyle {
            inner: Style::nature(),
        }
    }

    #[classmethod]
    fn rsc(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        PyStyle {
            inner: Style::rsc(),
        }
    }

    #[classmethod]
    fn wiley(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        PyStyle {
            inner: Style::wiley(),
        }
    }

    #[classmethod]
    fn from_name(_cls: &Bound<'_, pyo3::types::PyType>, name: &str) -> PyResult<Self> {
        Ok(PyStyle {
            inner: style_from_name(name)?,
        })
    }

    #[getter]
    fn bond_length_pt(&self) -> f64 {
        self.inner.bond_length_pt
    }
    #[setter]
    fn set_bond_length_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.bond_length_pt = check_positive("bond_length_pt", v)?;
        Ok(())
    }

    #[getter]
    fn bond_spacing_frac(&self) -> f64 {
        self.inner.bond_spacing_frac
    }
    #[setter]
    fn set_bond_spacing_frac(&mut self, v: f64) -> PyResult<()> {
        self.inner.bond_spacing_frac = check_positive("bond_spacing_frac", v)?;
        Ok(())
    }

    #[getter]
    fn line_width_pt(&self) -> f64 {
        self.inner.line_width_pt
    }
    #[setter]
    fn set_line_width_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.line_width_pt = check_positive("line_width_pt", v)?;
        Ok(())
    }

    #[getter]
    fn bold_width_pt(&self) -> f64 {
        self.inner.bold_width_pt
    }
    #[setter]
    fn set_bold_width_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.bold_width_pt = check_positive("bold_width_pt", v)?;
        Ok(())
    }

    #[getter]
    fn hash_spacing_pt(&self) -> f64 {
        self.inner.hash_spacing_pt
    }
    #[setter]
    fn set_hash_spacing_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.hash_spacing_pt = check_positive("hash_spacing_pt", v)?;
        Ok(())
    }

    #[getter]
    fn margin_width_pt(&self) -> f64 {
        self.inner.margin_width_pt
    }
    #[setter]
    fn set_margin_width_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.margin_width_pt = check_non_negative("margin_width_pt", v)?;
        Ok(())
    }

    #[getter]
    fn font_family(&self) -> &str {
        self.inner.font_family
    }

    #[getter]
    fn font_size_pt(&self) -> f64 {
        self.inner.font_size_pt
    }
    #[setter]
    fn set_font_size_pt(&mut self, v: f64) -> PyResult<()> {
        self.inner.font_size_pt = check_positive("font_size_pt", v)?;
        Ok(())
    }

    #[getter]
    fn max_width_single_col_in(&self) -> Option<f64> {
        self.inner.max_width_single_col_in
    }
    #[setter]
    fn set_max_width_single_col_in(&mut self, v: Option<f64>) -> PyResult<()> {
        self.inner.max_width_single_col_in = check_opt_positive("max_width_single_col_in", v)?;
        Ok(())
    }

    #[getter]
    fn max_width_double_col_in(&self) -> Option<f64> {
        self.inner.max_width_double_col_in
    }
    #[setter]
    fn set_max_width_double_col_in(&mut self, v: Option<f64>) -> PyResult<()> {
        self.inner.max_width_double_col_in = check_opt_positive("max_width_double_col_in", v)?;
        Ok(())
    }

    fn __repr__(&self) -> String {
        format!(
            "Style(bond_length_pt={}, line_width_pt={}, font_size_pt={})",
            self.inner.bond_length_pt, self.inner.line_width_pt, self.inner.font_size_pt
        )
    }
}

/// Stereo wedge specification on a 2D bond.
#[pyclass(name = "Wedge", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyWedge {
    #[pyo3(get)]
    pub direction: String,
    #[pyo3(get)]
    pub narrow: usize,
}

impl From<Wedge> for PyWedge {
    fn from(w: Wedge) -> Self {
        PyWedge {
            direction: match w.dir {
                WedgeDir::Up => "up".to_string(),
                WedgeDir::Down => "down".to_string(),
            },
            narrow: w.narrow,
        }
    }
}

#[pymethods]
impl PyWedge {
    fn __repr__(&self) -> String {
        format!("Wedge(direction={:?}, narrow={})", self.direction, self.narrow)
    }
}

/// 2D layout coordinates and stereo wedge assignments.
#[pyclass(name = "Coords2D", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyCoords2D {
    pub(crate) inner: Arc<Coords2D>,
}

#[pymethods]
impl PyCoords2D {
    /// Atom positions in dimensionless bond-length = 1.0 layout units.
    #[getter]
    fn positions(&self) -> Vec<(f64, f64)> {
        self.inner.pos.iter().map(|p| (p.x, p.y)).collect()
    }

    /// Flags indicating hydrogens folded into atom labels.
    #[getter]
    fn hidden(&self) -> Vec<bool> {
        self.inner.hidden.clone()
    }

    /// Per-bond stereo wedge annotations (`Wedge | None`).
    #[getter]
    fn wedges(&self) -> Vec<Option<PyWedge>> {
        self.inner
            .wedge
            .iter()
            .map(|w| w.map(PyWedge::from))
            .collect()
    }

    /// Optional depth z-order values for 3D-projected cage skeletons.
    #[getter]
    fn depths(&self) -> Vec<Option<f64>> {
        self.inner.depth.clone()
    }

    /// Render `mol` with these 2D coordinates to an SVG string.
    #[pyo3(signature = (mol, *, style = None))]
    fn to_svg(
        &self,
        py: Python<'_>,
        mol: &PyMol,
        style: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<String> {
        self.check_len(mol)?;
        let style = resolve_style(style)?;
        let g = Arc::clone(&mol.graph);
        let c = Arc::clone(&self.inner);
        Ok(py.detach(move || to_svg(&g, &c, &style)))
    }

    /// Render `mol` with these 2D coordinates to PNG bytes.
    #[pyo3(signature = (mol, *, style = None, dpi = 150.0))]
    fn to_png(
        &self,
        py: Python<'_>,
        mol: &PyMol,
        style: Option<&Bound<'_, PyAny>>,
        dpi: f64,
    ) -> PyResult<Vec<u8>> {
        self.check_len(mol)?;
        let style = resolve_style(style)?;
        let g = Arc::clone(&mol.graph);
        let c = Arc::clone(&self.inner);
        py.detach(move || to_png(&g, &c, &style, dpi))
            .map_err(depict_err)
    }

    /// Export a 2D V2000 MOL block for `mol` with these coordinates.
    #[pyo3(signature = (mol, title = ""))]
    fn to_mol_block(&self, mol: &PyMol, title: &str) -> PyResult<String> {
        self.check_len(mol)?;
        Ok(to_mol_block_2d(&mol.graph, &self.inner, title))
    }

    /// Verify 2D stereochemistry for `mol`. Returns a list of mismatches (empty if valid).
    fn verify_stereo(&self, mol: &PyMol) -> PyResult<Vec<String>> {
        self.check_len(mol)?;
        Ok(verify_stereo_2d(&mol.graph, &self.inner))
    }

    fn __len__(&self) -> usize {
        self.inner.pos.len()
    }

    fn __repr__(&self) -> String {
        format!("Coords2D(num_atoms={})", self.inner.pos.len())
    }
}

impl PyCoords2D {
    pub(crate) fn check_graph(&self, g: &molrs::graph::MoleculeGraph) -> PyResult<()> {
        if self.inner.pos.len() != g.atoms.len() || self.inner.hidden.len() != g.atoms.len() {
            return Err(DepictErrorPy::new_err(format!(
                "Coords2D atom count ({}) does not match molecule atom count ({})",
                self.inner.pos.len(),
                g.atoms.len()
            )));
        }
        if self.inner.wedge.len() != g.bonds.len() {
            return Err(DepictErrorPy::new_err(format!(
                "Coords2D bond count ({}) does not match molecule bond count ({})",
                self.inner.wedge.len(),
                g.bonds.len()
            )));
        }
        Ok(())
    }

    fn check_len(&self, mol: &PyMol) -> PyResult<()> {
        self.check_graph(&mol.graph)
    }
}
