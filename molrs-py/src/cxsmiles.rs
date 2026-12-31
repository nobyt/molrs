use std::collections::HashMap;
use std::sync::Arc;

use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;

use molrs::cxsmiles::{
    parse_cxsmarts, parse_cxsmarts_lenient, parse_cxsmiles, parse_cxsmiles_lenient, CxSmarts,
    CxSmiles, CxTarget, ExpandOptions, Markush, MarkushGroup, MarkushMatch, MarkushOptions,
    MarkushTarget,
};
use molrs::graph::build_molecule_graph;

use crate::error::chem_err;
use crate::mol::PyMol;

type ReactionRanges = ((usize, usize), (usize, usize), (usize, usize));

/// Worded definitions of one label: a single text or several.
#[derive(FromPyObject)]
enum Words {
    One(String),
    Many(Vec<String>),
}

#[allow(clippy::too_many_arguments)]
fn build_markush_options(
    definitions: Option<HashMap<String, Vec<String>>>,
    descriptions: Option<HashMap<String, Words>>,
    counts: Option<HashMap<String, Vec<u32>>>,
    max_repeat: Option<u32>,
    hydrogen: Option<bool>,
    linked: Option<bool>,
    either_direction: Option<bool>,
    extra: Option<bool>,
    stereo: Option<bool>,
    abbreviations: Option<bool>,
    max_matches: Option<usize>,
    max_structures: Option<usize>,
    max_steps: Option<usize>,
) -> PyResult<MarkushOptions> {
    let mut opt = MarkushOptions::default();
    if let Some(defs) = definitions {
        for (label, members) in defs {
            for member in members {
                opt.define(&label, &member).map_err(chem_err)?;
            }
        }
    }
    if let Some(descs) = descriptions {
        for (label, words) in descs {
            let texts = match words {
                Words::One(text) => vec![text],
                Words::Many(texts) => texts,
            };
            for text in texts {
                opt.describe(&label, &text).map_err(chem_err)?;
            }
        }
    }
    if let Some(c) = counts {
        opt.counts = c;
    }
    if let Some(v) = max_repeat {
        opt.max_repeat = v;
    }
    if let Some(v) = hydrogen {
        opt.hydrogen = v;
    }
    if let Some(v) = linked {
        opt.linked = v;
    }
    if let Some(v) = either_direction {
        opt.either_direction = v;
    }
    if let Some(v) = extra {
        opt.extra = v;
    }
    if let Some(v) = stereo {
        opt.stereo = v;
    }
    if let Some(v) = abbreviations {
        opt.abbreviations = v;
    }
    if let Some(v) = max_matches {
        opt.max_matches = v;
    }
    if let Some(v) = max_structures {
        opt.max_structures = v;
    }
    if let Some(v) = max_steps {
        opt.max_steps = v;
    }
    Ok(opt)
}

/// ChemAxon Extended SMILES (CXSMILES) molecule, reaction, or Markush structure.
#[pyclass(name = "CxSmiles", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyCxSmiles {
    pub(crate) inner: Arc<CxSmiles>,
}

#[pymethods]
impl PyCxSmiles {
    #[new]
    #[pyo3(signature = (text, *, lenient = false))]
    fn new(text: &str, lenient: bool) -> PyResult<Self> {
        let parsed = if lenient {
            parse_cxsmiles_lenient(text)
        } else {
            parse_cxsmiles(text)
        }
        .map_err(chem_err)?;
        Ok(PyCxSmiles {
            inner: Arc::new(parsed),
        })
    }

    /// Parse a CXSMILES string (`lenient=True` accepts RDKit / real-world formatting quirks).
    #[classmethod]
    #[pyo3(signature = (text, *, lenient = false))]
    fn parse(_cls: &Bound<'_, pyo3::types::PyType>, text: &str, lenient: bool) -> PyResult<Self> {
        Self::new(text, lenient)
    }

    /// Base SMILES without the `|...|` extension block.
    #[getter]
    fn smiles(&self) -> &str {
        &self.inner.smiles
    }

    /// Optional trailing molecule/reaction name after the extension block.
    #[getter]
    fn name(&self) -> Option<&str> {
        self.inner.name.as_deref()
    }

    /// Whether this CXSMILES represents a reaction (`reactants>agents>products`).
    #[getter]
    fn is_reaction(&self) -> bool {
        self.inner.reaction.is_some()
    }

    /// Atom index ranges `((r_start, r_end), (a_start, a_end), (p_start, p_end))` for reactions.
    #[getter]
    fn reaction_ranges(&self) -> Option<ReactionRanges> {
        self.inner.reaction.as_ref().map(|r| {
            (
                (r.reactants.start, r.reactants.end),
                (r.agents.start, r.agents.end),
                (r.products.start, r.products.end),
            )
        })
    }

    /// Number of atoms in the parsed SMILES skeleton.
    #[getter]
    fn num_atoms(&self) -> usize {
        self.inner.mol.atoms.len()
    }

    /// Atom labels from `$...$` (empty list if absent).
    #[getter]
    fn atom_labels(&self) -> Vec<String> {
        self.inner.ext.atom_labels.clone()
    }

    /// Atom values from `$_AV:...$` (empty list if absent).
    #[getter]
    fn atom_values(&self) -> Vec<String> {
        self.inner.ext.atom_values.clone()
    }

    /// Atom coordinates `(x, y, z)` from `(x,y,z;...)` (empty list if absent).
    #[getter]
    fn coords(&self) -> Vec<(f64, f64, f64)> {
        self.inner
            .ext
            .coords
            .iter()
            .map(|c| (c[0], c[1], c[2]))
            .collect()
    }

    /// Position-variation bonds `m:` as `(atom, endpoints)` tuples.
    #[getter]
    fn multicenters(&self) -> Vec<(usize, Vec<usize>)> {
        self.inner
            .ext
            .multicenters
            .iter()
            .map(|m| (m.atom, m.endpoints.clone()))
            .collect()
    }

    /// R-group definitions `RG:` as a mapping from label (e.g. `"_R1"`) to member `CxSmiles`.
    #[getter]
    fn r_groups(&self) -> HashMap<String, Vec<PyCxSmiles>> {
        self.inner
            .ext
            .r_groups
            .iter()
            .map(|rg| {
                let members = rg
                    .members
                    .iter()
                    .map(|m| PyCxSmiles {
                        inner: Arc::new(m.clone()),
                    })
                    .collect();
                (rg.label.clone(), members)
            })
            .collect()
    }

    /// Whether the extension block is non-empty.
    #[getter]
    fn has_extension(&self) -> bool {
        !self.inner.ext.is_empty()
    }

    /// Canonical spec-compliant extension string (without enclosing `|...|`).
    #[getter]
    fn extension_str(&self) -> String {
        self.inner.ext.to_string()
    }

    /// Return the label of SMILES-order atom `atom`, or `None`.
    fn atom_label(&self, atom: usize) -> Option<&str> {
        self.inner.atom_label(atom)
    }

    /// Format as a spec-compliant CXSMILES string.
    fn to_cxsmiles(&self) -> String {
        self.inner.to_string()
    }

    /// Build a `Mol` reflecting `C:`/`H:`, ring `c:`/`t:`, and 2D/3D coordinate/wedge stereo.
    fn to_mol(&self) -> PyResult<PyMol> {
        let g = self.inner.to_graph().map_err(chem_err)?;
        Ok(PyMol::from_graph(g))
    }

    /// Map CXSMILES atom labels to `mol`'s graph atom indices (explicit H entries are `None`).
    fn graph_labels(&self, mol: &PyMol) -> Vec<Option<String>> {
        self.inner
            .graph_labels(&mol.graph)
            .into_iter()
            .map(|opt| opt.map(str::to_string))
            .collect()
    }

    /// Prepare a reusable `CxTarget` for repeated CXSMARTS matching.
    fn to_target(&self) -> PyResult<PyCxTarget> {
        let target = CxTarget::new(&self.inner).map_err(chem_err)?;
        Ok(PyCxTarget {
            inner: Arc::new(target),
        })
    }

    /// Expand variable features (`RG:`/`LOG`, `m:`, `Sg:n`, `LN:`, and optionally `o1:`/`&1:`)
    /// into concrete `CxSmiles` structures.
    #[pyo3(signature = (*, max_results = 10_000, counts = None, stereo = false))]
    fn expand(
        &self,
        py: Python<'_>,
        max_results: usize,
        counts: Option<HashMap<String, Vec<u32>>>,
        stereo: bool,
    ) -> PyResult<Vec<PyCxSmiles>> {
        let options = ExpandOptions {
            max_results,
            counts: counts.unwrap_or_default(),
            stereo,
        };
        let cx = Arc::clone(&self.inner);
        let expanded = py
            .detach(move || cx.expand(&options))
            .map_err(chem_err)?;
        Ok(expanded
            .into_iter()
            .map(|item| PyCxSmiles {
                inner: Arc::new(item),
            })
            .collect())
    }

    /// Compile this CXSMILES as a `Markush` matcher for compound membership & R-group assignment.
    #[pyo3(signature = (
        *,
        definitions = None,
        descriptions = None,
        counts = None,
        max_repeat = None,
        hydrogen = None,
        linked = None,
        either_direction = None,
        extra = None,
        stereo = None,
        abbreviations = None,
        max_matches = None,
        max_structures = None,
        max_steps = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn markush(
        &self,
        py: Python<'_>,
        definitions: Option<HashMap<String, Vec<String>>>,
        descriptions: Option<HashMap<String, Words>>,
        counts: Option<HashMap<String, Vec<u32>>>,
        max_repeat: Option<u32>,
        hydrogen: Option<bool>,
        linked: Option<bool>,
        either_direction: Option<bool>,
        extra: Option<bool>,
        stereo: Option<bool>,
        abbreviations: Option<bool>,
        max_matches: Option<usize>,
        max_structures: Option<usize>,
        max_steps: Option<usize>,
    ) -> PyResult<PyMarkush> {
        let options = build_markush_options(
            definitions,
            descriptions,
            counts,
            max_repeat,
            hydrogen,
            linked,
            either_direction,
            extra,
            stereo,
            abbreviations,
            max_matches,
            max_structures,
            max_steps,
        )?;
        let cx = Arc::clone(&self.inner);
        let m = py
            .detach(move || cx.markush(&options))
            .map_err(chem_err)?;
        Ok(PyMarkush { inner: Arc::new(m) })
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!("CxSmiles({:?})", self.inner.to_string())
    }
}

/// Prepared molecule or reaction target for fast repeated CXSMARTS matching.
#[pyclass(name = "CxTarget", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyCxTarget {
    pub(crate) inner: Arc<CxTarget>,
}

#[pymethods]
impl PyCxTarget {
    #[new]
    #[pyo3(signature = (target, *, lenient = false))]
    fn new(target: &Bound<'_, PyAny>, lenient: bool) -> PyResult<Self> {
        let cx = extract_cxsmiles_arc(target, lenient)?;
        let inner = CxTarget::new(&cx).map_err(chem_err)?;
        Ok(PyCxTarget {
            inner: Arc::new(inner),
        })
    }

    /// Underlying molecular graph as a `Mol`.
    #[getter]
    fn mol(&self) -> PyMol {
        PyMol::from_graph(self.inner.graph().clone())
    }

    fn __repr__(&self) -> String {
        format!("CxTarget(num_atoms={})", self.inner.graph().atoms.len())
    }
}

/// ChemAxon Extended SMARTS (CXSMARTS) query or reaction transform.
#[pyclass(name = "CxSmarts", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyCxSmarts {
    pub(crate) inner: Arc<CxSmarts>,
}

#[pymethods]
impl PyCxSmarts {
    #[new]
    #[pyo3(signature = (text, *, lenient = false))]
    fn new(text: &str, lenient: bool) -> PyResult<Self> {
        let parsed = if lenient {
            parse_cxsmarts_lenient(text)
        } else {
            parse_cxsmarts(text)
        }
        .map_err(chem_err)?;
        Ok(PyCxSmarts {
            inner: Arc::new(parsed),
        })
    }

    /// Parse a CXSMARTS query or reaction transform.
    #[classmethod]
    #[pyo3(signature = (text, *, lenient = false))]
    fn parse(_cls: &Bound<'_, pyo3::types::PyType>, text: &str, lenient: bool) -> PyResult<Self> {
        Self::new(text, lenient)
    }

    /// Base SMARTS without the `|...|` extension block.
    #[getter]
    fn smarts(&self) -> &str {
        &self.inner.smarts
    }

    #[getter]
    fn name(&self) -> Option<&str> {
        self.inner.name.as_deref()
    }

    #[getter]
    fn is_reaction(&self) -> bool {
        self.inner.reaction.is_some()
    }

    /// Format as a spec-compliant CXSMARTS string.
    fn to_cxsmarts(&self) -> String {
        self.inner.to_string()
    }

    /// Match this query against a `Mol`, `CxSmiles`, `CxTarget`, or CXSMILES/SMILES `str`.
    #[pyo3(signature = (target, *, lenient = false))]
    fn matches(
        &self,
        py: Python<'_>,
        target: &Bound<'_, PyAny>,
        lenient: bool,
    ) -> PyResult<Vec<Vec<Option<usize>>>> {
        let q = Arc::clone(&self.inner);
        if let Ok(t) = target.extract::<PyRef<'_, PyCxTarget>>() {
            let t = Arc::clone(&t.inner);
            py.detach(move || q.matcher()?.matches(&t))
                .map_err(chem_err)
        } else if let Ok(cx) = target.extract::<PyRef<'_, PyCxSmiles>>() {
            let cx = Arc::clone(&cx.inner);
            py.detach(move || q.matches_cxsmiles(&cx))
                .map_err(chem_err)
        } else if let Ok(mol) = target.extract::<PyRef<'_, PyMol>>() {
            let g = Arc::clone(&mol.graph);
            py.detach(move || q.matches(&g)).map_err(chem_err)
        } else if let Ok(s) = target.extract::<String>() {
            let cx = if lenient {
                parse_cxsmiles_lenient(&s)
            } else {
                parse_cxsmiles(&s)
            }
            .map_err(chem_err)?;
            py.detach(move || q.matches_cxsmiles(&cx))
                .map_err(chem_err)
        } else {
            Err(PyTypeError::new_err(
                "target must be a Mol, CxSmiles, CxTarget, or str",
            ))
        }
    }

    /// Return whether this query has at least one match against `target`.
    #[pyo3(signature = (target, *, lenient = false))]
    fn has_match(
        &self,
        py: Python<'_>,
        target: &Bound<'_, PyAny>,
        lenient: bool,
    ) -> PyResult<bool> {
        Ok(!self.matches(py, target, lenient)?.is_empty())
    }

    /// Batch-match this query against many targets (`CxTarget`, `CxSmiles`, or `str`),
    /// compiling the internal `CxMatcher` only once.
    #[pyo3(signature = (targets, *, lenient = false))]
    fn match_all(
        &self,
        py: Python<'_>,
        targets: Vec<Bound<'_, PyAny>>,
        lenient: bool,
    ) -> PyResult<Vec<Vec<Vec<Option<usize>>>>> {
        let prepared: Vec<Arc<CxTarget>> = targets
            .iter()
            .map(|obj| -> PyResult<Arc<CxTarget>> {
                if let Ok(t) = obj.extract::<PyRef<'_, PyCxTarget>>() {
                    Ok(Arc::clone(&t.inner))
                } else {
                    let cx = extract_cxsmiles_arc(obj, lenient)?;
                    Ok(Arc::new(CxTarget::new(&cx).map_err(chem_err)?))
                }
            })
            .collect::<PyResult<_>>()?;
        let q = Arc::clone(&self.inner);
        py.detach(move || {
            let matcher = q.matcher()?;
            let mut out = Vec::with_capacity(prepared.len());
            for t in &prepared {
                out.push(matcher.matches(t)?);
            }
            Ok(out)
        })
        .map_err(chem_err)
    }

    /// Run a reaction CXSMARTS query against reactant molecules (`CxSmiles`, `Mol`, or `str`),
    /// returning product sets for each match (analogous to RDKit `RunReactants`).
    #[pyo3(signature = (reactants, *, lenient = false))]
    fn run(
        &self,
        py: Python<'_>,
        reactants: Vec<Bound<'_, PyAny>>,
        lenient: bool,
    ) -> PyResult<Vec<Vec<PyCxSmiles>>> {
        let rx_list: Vec<Arc<CxSmiles>> = reactants
            .iter()
            .map(|obj| extract_cxsmiles_arc(obj, lenient))
            .collect::<PyResult<_>>()?;
        let q = Arc::clone(&self.inner);
        let products = py
            .detach(move || {
                let refs: Vec<&CxSmiles> = rx_list.iter().map(|c| c.as_ref()).collect();
                q.run(&refs)
            })
            .map_err(chem_err)?;
        Ok(products
            .into_iter()
            .map(|set| {
                set.into_iter()
                    .map(|p| PyCxSmiles { inner: Arc::new(p) })
                    .collect()
            })
            .collect())
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }

    fn __repr__(&self) -> String {
        format!("CxSmarts({:?})", self.inner.to_string())
    }
}

/// Prepared compound target for fast repeated Markush matching.
#[pyclass(name = "MarkushTarget", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyMarkushTarget {
    pub(crate) inner: Arc<MarkushTarget>,
}

#[pymethods]
impl PyMarkushTarget {
    #[new]
    fn new(mol: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(PyMarkushTarget {
            inner: extract_markush_target_arc(mol)?,
        })
    }

    #[getter]
    fn mol(&self) -> PyMol {
        PyMol::from_graph(self.inner.graph().clone())
    }

    /// Return the SMILES of a matched `MarkushGroup` with `*` at attachment points.
    fn group_smiles(&self, group: &PyMarkushGroup) -> String {
        self.inner.group_smiles(&group.to_rust())
    }

    fn __repr__(&self) -> String {
        format!(
            "MarkushTarget(num_atoms={})",
            self.inner.graph().atoms.len()
        )
    }
}

/// Single R-group assignment within a `MarkushMatch`.
#[pyclass(name = "MarkushGroup", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyMarkushGroup {
    #[pyo3(get)]
    pub atom: Option<usize>,
    #[pyo3(get)]
    pub label: String,
    #[pyo3(get)]
    pub atoms: Vec<usize>,
    #[pyo3(get)]
    pub attachments: Vec<(usize, usize)>,
    #[pyo3(get)]
    pub member: Option<usize>,
    #[pyo3(get)]
    pub smiles: String,
}

impl PyMarkushGroup {
    fn from_rust(g: MarkushGroup, target: &MarkushTarget) -> Self {
        let smiles = target.group_smiles(&g);
        PyMarkushGroup {
            atom: g.atom,
            label: g.label,
            atoms: g.atoms,
            attachments: g.attachments,
            member: g.member,
            smiles,
        }
    }

    fn to_rust(&self) -> MarkushGroup {
        MarkushGroup {
            atom: self.atom,
            label: self.label.clone(),
            atoms: self.atoms.clone(),
            attachments: self.attachments.clone(),
            member: self.member,
        }
    }
}

#[pymethods]
impl PyMarkushGroup {
    fn __repr__(&self) -> String {
        format!(
            "MarkushGroup(label={:?}, smiles={:?}, atoms={:?})",
            self.label, self.smiles, self.atoms
        )
    }
}

/// A single Markush structure match against a target compound.
#[pyclass(name = "MarkushMatch", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyMarkushMatch {
    #[pyo3(get)]
    pub atoms: Vec<Option<usize>>,
    #[pyo3(get)]
    pub groups: Vec<PyMarkushGroup>,
    #[pyo3(get)]
    pub rest: Vec<usize>,
}

impl PyMarkushMatch {
    fn from_rust(m: MarkushMatch, target: &MarkushTarget) -> Self {
        PyMarkushMatch {
            atoms: m.atoms,
            groups: m
                .groups
                .into_iter()
                .map(|g| PyMarkushGroup::from_rust(g, target))
                .collect(),
            rest: m.rest,
        }
    }
}

#[pymethods]
impl PyMarkushMatch {
    /// Convenience mapping from R-group label to assigned substituent SMILES list.
    fn assignments(&self) -> HashMap<String, Vec<String>> {
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for g in &self.groups {
            map.entry(g.label.clone()).or_default().push(g.smiles.clone());
        }
        map
    }

    fn __repr__(&self) -> String {
        format!("MarkushMatch(groups={:?})", self.groups)
    }
}

/// Compiled Markush structure matcher.
#[pyclass(name = "Markush", module = "molrs._molrs", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PyMarkush {
    pub(crate) inner: Arc<Markush>,
}

#[pymethods]
impl PyMarkush {
    #[new]
    #[pyo3(signature = (
        cxsmiles,
        *,
        lenient = false,
        definitions = None,
        descriptions = None,
        counts = None,
        max_repeat = None,
        hydrogen = None,
        linked = None,
        either_direction = None,
        extra = None,
        stereo = None,
        abbreviations = None,
        max_matches = None,
        max_structures = None,
        max_steps = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        cxsmiles: &Bound<'_, PyAny>,
        lenient: bool,
        definitions: Option<HashMap<String, Vec<String>>>,
        descriptions: Option<HashMap<String, Words>>,
        counts: Option<HashMap<String, Vec<u32>>>,
        max_repeat: Option<u32>,
        hydrogen: Option<bool>,
        linked: Option<bool>,
        either_direction: Option<bool>,
        extra: Option<bool>,
        stereo: Option<bool>,
        abbreviations: Option<bool>,
        max_matches: Option<usize>,
        max_structures: Option<usize>,
        max_steps: Option<usize>,
    ) -> PyResult<Self> {
        let cx = extract_cxsmiles_arc(cxsmiles, lenient)?;
        let options = build_markush_options(
            definitions,
            descriptions,
            counts,
            max_repeat,
            hydrogen,
            linked,
            either_direction,
            extra,
            stereo,
            abbreviations,
            max_matches,
            max_structures,
            max_steps,
        )?;
        let inner = py
            .detach(move || cx.markush(&options))
            .map_err(chem_err)?;
        Ok(PyMarkush {
            inner: Arc::new(inner),
        })
    }

    /// CXSMILES items that were ignored during matching.
    #[getter]
    fn ignored(&self) -> Vec<String> {
        self.inner.ignored().to_vec()
    }

    /// Number of expanded core skeletons held by this matcher.
    #[getter]
    fn structures(&self) -> usize {
        self.inner.structures()
    }

    /// Return whether `target` (`MarkushTarget`, `Mol`, `CxSmiles`, or `str`) matches this Markush structure.
    fn is_match(&self, py: Python<'_>, target: &Bound<'_, PyAny>) -> PyResult<bool> {
        let t = extract_markush_target_arc(target)?;
        let m = Arc::clone(&self.inner);
        py.detach(move || m.is_match(&t)).map_err(chem_err)
    }

    /// Return all matches with R-group assignments for `target` (`MarkushTarget`, `Mol`, `CxSmiles`, or `str`).
    fn matches(&self, py: Python<'_>, target: &Bound<'_, PyAny>) -> PyResult<Vec<PyMarkushMatch>> {
        let t = extract_markush_target_arc(target)?;
        let t_detach = Arc::clone(&t);
        let m = Arc::clone(&self.inner);
        let found = py
            .detach(move || m.matches(&t_detach))
            .map_err(chem_err)?;
        Ok(found
            .into_iter()
            .map(|mm| PyMarkushMatch::from_rust(mm, &t))
            .collect())
    }

    fn __repr__(&self) -> String {
        format!("Markush(structures={})", self.inner.structures())
    }
}

fn extract_cxsmiles_arc(obj: &Bound<'_, PyAny>, lenient: bool) -> PyResult<Arc<CxSmiles>> {
    if let Ok(cx) = obj.extract::<PyRef<'_, PyCxSmiles>>() {
        Ok(Arc::clone(&cx.inner))
    } else if let Ok(mol) = obj.extract::<PyRef<'_, PyMol>>() {
        let smi = molrs::canon::to_canonical_smiles(&mol.graph);
        let parsed = parse_cxsmiles(&smi).map_err(chem_err)?;
        Ok(Arc::new(parsed))
    } else if let Ok(s) = obj.extract::<String>() {
        let parsed = if lenient {
            parse_cxsmiles_lenient(&s)
        } else {
            parse_cxsmiles(&s)
        }
        .map_err(chem_err)?;
        Ok(Arc::new(parsed))
    } else {
        Err(PyTypeError::new_err(
            "expected a CxSmiles, Mol, or CXSMILES/SMILES str",
        ))
    }
}

fn extract_markush_target_arc(obj: &Bound<'_, PyAny>) -> PyResult<Arc<MarkushTarget>> {
    if let Ok(t) = obj.extract::<PyRef<'_, PyMarkushTarget>>() {
        Ok(Arc::clone(&t.inner))
    } else if let Ok(mol) = obj.extract::<PyRef<'_, PyMol>>() {
        Ok(Arc::new(MarkushTarget::new((*mol.graph).clone())))
    } else if let Ok(cx) = obj.extract::<PyRef<'_, PyCxSmiles>>() {
        let target = MarkushTarget::from_cxsmiles(&cx.inner).map_err(chem_err)?;
        Ok(Arc::new(target))
    } else if let Ok(s) = obj.extract::<String>() {
        let target = if s.contains('|') {
            parse_cxsmiles(&s).and_then(|cx| MarkushTarget::from_cxsmiles(&cx))
        } else {
            build_molecule_graph(&s).map(MarkushTarget::new)
        };
        Ok(Arc::new(target.map_err(chem_err)?))
    } else {
        Err(PyTypeError::new_err(
            "target must be a MarkushTarget, Mol, CxSmiles, or SMILES/CXSMILES str",
        ))
    }
}
