use std::sync::Arc;

use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use molrs::canon::{
    fragment_smiles, get_fragments, to_canonical_smiles, to_canonical_smiles_with_order,
};
use molrs::conformer::{embed_molecule, molblock, uff_bond_rest_lengths, verify_stereo_3d, EmbedParams};
use molrs::depict::{compute_coords_2d, to_mol_block_2d, to_png, to_svg, verify_stereo_2d, LayoutParams};
use molrs::edit;
use molrs::graph::{build_molecule_graph, get_bond_order, MoleculeGraph};
use molrs::inchi;
use molrs::perceive::perceive;
use molrs::smarts::{parse_smarts, smarts_has_match, smarts_matches, smarts_matches_with_stereo, MolView};
use molrs::substructure::substruct_matches;
use molrs::topology::{topological_index, topological_indices_of};
use molrs::xyz::Xyz;

use crate::conformer::PyConformer;
use crate::depict::{resolve_style, PyCoords2D};
use crate::error::{chem_err, depict_err, edit_err, embed_err, inchi_err, perceive_err, xyz_err, InvalidSmilesError};
use crate::smarts::{PyMolView, PySmarts};
use crate::topology::{indices_to_pydict, parse_families};
use crate::xyz::PyXyz;

fn num_heavy(g: &MoleculeGraph) -> usize {
    g.parser_to_graph.iter().flatten().count()
}

fn isotope_of(g: &MoleculeGraph, atom_idx: usize) -> Option<u16> {
    g.parser_to_graph
        .iter()
        .enumerate()
        .find_map(|(pi, &gi)| (gi == Some(atom_idx)).then(|| g.parsed.atoms[pi].isotope))
        .flatten()
}

/// Read-only snapshot of an atom in a `Mol`.
#[pyclass(name = "Atom", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyAtom {
    #[pyo3(get)]
    pub idx: usize,
    #[pyo3(get)]
    pub symbol: String,
    #[pyo3(get)]
    pub atomic_num: u8,
    #[pyo3(get)]
    pub is_aromatic: bool,
    #[pyo3(get)]
    pub in_ring: bool,
    #[pyo3(get)]
    pub formal_charge: i8,
    #[pyo3(get)]
    pub chiral_tag: Option<String>,
    #[pyo3(get)]
    pub isotope: Option<u16>,
    #[pyo3(get)]
    pub num_hs: usize,
    #[pyo3(get)]
    pub degree: usize,
    #[pyo3(get)]
    pub heavy_degree: usize,
}

impl PyAtom {
    pub(crate) fn from_graph(g: &MoleculeGraph, idx: usize) -> Self {
        let a = &g.atoms[idx];
        let nbrs = &g.adjacency[idx];
        let num_hs = nbrs.iter().filter(|&&j| g.atoms[j].atomic_num == 1).count();
        let degree = nbrs.len();
        let heavy_degree = degree - num_hs;
        PyAtom {
            idx: a.idx,
            symbol: a.symbol.clone(),
            atomic_num: a.atomic_num,
            is_aromatic: a.is_aromatic,
            in_ring: a.in_ring,
            formal_charge: a.formal_charge,
            chiral_tag: a.chiral_tag.map(|c| c.to_string()),
            isotope: isotope_of(g, idx),
            num_hs,
            degree,
            heavy_degree,
        }
    }
}

#[pymethods]
impl PyAtom {
    fn __repr__(&self) -> String {
        format!(
            "Atom(idx={}, symbol={:?}, atomic_num={}, formal_charge={}, is_aromatic={}, in_ring={})",
            self.idx, self.symbol, self.atomic_num, self.formal_charge, self.is_aromatic, self.in_ring
        )
    }
}

/// Read-only snapshot of a bond in a `Mol`.
#[pyclass(name = "Bond", module = "molrs._molrs", frozen, eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyBond {
    #[pyo3(get)]
    pub idx: usize,
    #[pyo3(get)]
    pub begin_idx: usize,
    #[pyo3(get)]
    pub end_idx: usize,
    #[pyo3(get)]
    pub bond_order: f64,
    #[pyo3(get)]
    pub kekule_bond_order: f64,
    #[pyo3(get)]
    pub stereo: Option<String>,
    /// Dative bond (`->`); `begin_idx` is the donor.
    #[pyo3(get)]
    pub dative: bool,
}

impl PyBond {
    pub(crate) fn from_graph(g: &MoleculeGraph, idx: usize) -> Self {
        let b = &g.bonds[idx];
        let kekule = g.kekule_bond_orders.get(idx).copied().unwrap_or(b.bond_order);
        PyBond {
            idx,
            begin_idx: b.begin_idx,
            end_idx: b.end_idx,
            bond_order: b.bond_order,
            kekule_bond_order: kekule,
            stereo: b.stereo.map(|c| c.to_string()),
            dative: b.dative,
        }
    }
}

#[pymethods]
impl PyBond {
    #[getter]
    fn is_aromatic(&self) -> bool {
        self.bond_order == 1.5
    }

    fn __repr__(&self) -> String {
        format!(
            "Bond(idx={}, begin_idx={}, end_idx={}, bond_order={}{})",
            self.idx,
            self.begin_idx,
            self.end_idx,
            self.bond_order,
            if self.dative { ", dative=True" } else { "" }
        )
    }
}

/// Molecular graph parsed from SMILES (or perceived from XYZ / built via CXSMILES).
#[pyclass(name = "Mol", module = "molrs._molrs", skip_from_py_object)]
#[derive(Clone)]
pub struct PyMol {
    pub(crate) graph: Arc<MoleculeGraph>,
}

impl PyMol {
    pub(crate) fn from_graph(g: MoleculeGraph) -> Self {
        PyMol { graph: Arc::new(g) }
    }
}

/// Helper to accept either a `Mol` or a SMILES `str`.
pub(crate) fn extract_mol_graph(obj: &Bound<'_, PyAny>) -> PyResult<Arc<MoleculeGraph>> {
    if let Ok(mol) = obj.extract::<PyRef<'_, PyMol>>() {
        Ok(Arc::clone(&mol.graph))
    } else if let Ok(s) = obj.extract::<String>() {
        let g = build_molecule_graph(&s).map_err(chem_err)?;
        Ok(Arc::new(g))
    } else {
        Err(PyTypeError::new_err("expected a Mol or SMILES str"))
    }
}

#[pymethods]
impl PyMol {
    #[new]
    fn new(smiles: &str) -> PyResult<Self> {
        let g = build_molecule_graph(smiles).map_err(chem_err)?;
        Ok(Self::from_graph(g))
    }

    /// Parse a SMILES string into a `Mol`.
    #[classmethod]
    fn from_smiles(_cls: &Bound<'_, pyo3::types::PyType>, smiles: &str) -> PyResult<Self> {
        Self::new(smiles)
    }

    /// Perceive bonds from an XYZ string or `Xyz` object and return a `Mol`.
    #[classmethod]
    fn from_xyz(
        _cls: &Bound<'_, pyo3::types::PyType>,
        py: Python<'_>,
        xyz: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        let parsed_xyz = if let Ok(x) = xyz.extract::<PyRef<'_, PyXyz>>() {
            x.inner.clone()
        } else if let Ok(text) = xyz.extract::<String>() {
            Xyz::parse(&text).map_err(xyz_err)?
        } else {
            return Err(PyTypeError::new_err("expected an Xyz or str"));
        };
        let graph = py.detach(move || -> PyResult<MoleculeGraph> {
            let p = perceive(&parsed_xyz).map_err(perceive_err)?;
            build_molecule_graph(&p.smiles).map_err(chem_err)
        })?;
        Ok(Self::from_graph(graph))
    }

    /// Return a copy of this molecule (copy-on-write until mutated).
    fn copy(&self) -> Self {
        PyMol {
            graph: Arc::clone(&self.graph),
        }
    }

    /// Total number of atoms including explicit hydrogens.
    #[getter]
    fn num_atoms(&self) -> usize {
        self.graph.atoms.len()
    }

    /// Number of kept (heavy / non-implicit-H) atoms.
    #[getter]
    fn num_heavy_atoms(&self) -> usize {
        num_heavy(&self.graph)
    }

    /// Total number of bonds including bonds to explicit hydrogens.
    #[getter]
    fn num_bonds(&self) -> usize {
        self.graph.bonds.len()
    }

    /// Sum of formal charges across all atoms.
    #[getter]
    fn total_charge(&self) -> i32 {
        self.graph.atoms.iter().map(|a| a.formal_charge as i32).sum()
    }

    /// All atoms (including explicit hydrogens).
    #[getter]
    fn atoms(&self) -> Vec<PyAtom> {
        (0..self.graph.atoms.len())
            .map(|i| PyAtom::from_graph(&self.graph, i))
            .collect()
    }

    /// Kept (heavy) atoms only.
    #[getter]
    fn heavy_atoms(&self) -> Vec<PyAtom> {
        let n = num_heavy(&self.graph);
        (0..n).map(|i| PyAtom::from_graph(&self.graph, i)).collect()
    }

    /// All bonds in the molecular graph.
    #[getter]
    fn bonds(&self) -> Vec<PyBond> {
        (0..self.graph.bonds.len())
            .map(|i| PyBond::from_graph(&self.graph, i))
            .collect()
    }

    /// Symmetrized SSSR rings as lists of atom indices.
    #[getter]
    fn rings(&self) -> Vec<Vec<usize>> {
        self.graph.ring_atom_sets.clone()
    }

    /// Return the atom at `idx`.
    fn atom(&self, idx: usize) -> PyResult<PyAtom> {
        if idx >= self.graph.atoms.len() {
            return Err(PyIndexError::new_err(format!("atom index {idx} out of range")));
        }
        Ok(PyAtom::from_graph(&self.graph, idx))
    }

    /// Return the bond at `idx`.
    fn bond(&self, idx: usize) -> PyResult<PyBond> {
        if idx >= self.graph.bonds.len() {
            return Err(PyIndexError::new_err(format!("bond index {idx} out of range")));
        }
        Ok(PyBond::from_graph(&self.graph, idx))
    }

    /// Return adjacent atom indices for `atom_idx`.
    fn neighbors(&self, atom_idx: usize) -> PyResult<Vec<usize>> {
        self.graph
            .adjacency
            .get(atom_idx)
            .cloned()
            .ok_or_else(|| PyIndexError::new_err(format!("atom index {atom_idx} out of range")))
    }

    /// Return bond order between atoms `a` and `b` (0.0 if not bonded).
    fn bond_order(&self, a: usize, b: usize) -> f64 {
        get_bond_order(&self.graph, a, b)
    }

    /// Return connected components of heavy atoms as lists of atom indices.
    fn fragments(&self) -> Vec<Vec<usize>> {
        get_fragments(&self.graph)
    }

    /// Generate canonical SMILES.
    fn to_smiles(&self) -> String {
        to_canonical_smiles(&self.graph)
    }

    /// Generate canonical SMILES together with the output atom index ordering.
    fn to_smiles_with_order(&self) -> (String, Vec<usize>) {
        to_canonical_smiles_with_order(&self.graph)
    }

    /// Generate canonical SMILES for a subset of atom indices.
    fn fragment_smiles(&self, atoms: Vec<usize>) -> PyResult<String> {
        let n = self.graph.atoms.len();
        if let Some(&bad) = atoms.iter().find(|&&i| i >= n) {
            return Err(PyIndexError::new_err(format!("atom index {bad} out of range")));
        }
        Ok(fragment_smiles(&self.graph, &atoms))
    }

    /// Return the Hill molecular formula.
    fn formula(&self) -> String {
        inchi::formula(&self.graph)
    }

    /// Generate Standard InChI (`InChI=1S/...`).
    fn to_inchi(&self, py: Python<'_>) -> PyResult<String> {
        let g = Arc::clone(&self.graph);
        py.detach(move || inchi::to_inchi(&g)).map_err(inchi_err)
    }

    /// Generate Standard InChIKey.
    fn to_inchi_key(&self, py: Python<'_>) -> PyResult<String> {
        let g = Arc::clone(&self.graph);
        py.detach(move || inchi::to_inchi_key(&g)).map_err(inchi_err)
    }

    /// Precompute a `MolView` for repeated SMARTS matching against this molecule.
    fn mol_view(&self) -> PyMolView {
        PyMolView {
            view: Arc::new(MolView::build(&self.graph)),
            graph: Arc::clone(&self.graph),
        }
    }

    /// Return all substructure or SMARTS matches.
    ///
    /// `query` can be a `Mol`, a `Smarts`, or a SMARTS `str`.
    #[pyo3(signature = (query, *, stereo = false, smallest_rings = false))]
    fn get_substruct_matches(
        &self,
        py: Python<'_>,
        query: &Bound<'_, PyAny>,
        stereo: bool,
        smallest_rings: bool,
    ) -> PyResult<Vec<Vec<usize>>> {
        let _ = smallest_rings;
        let g = Arc::clone(&self.graph);
        if let Ok(qmol) = query.extract::<PyRef<'_, PyMol>>() {
            let qg = Arc::clone(&qmol.graph);
            Ok(py.detach(move || substruct_matches(&g, &qg)))
        } else if let Ok(pat) = query.extract::<PyRef<'_, PySmarts>>() {
            let p = Arc::clone(&pat.pattern);
            Ok(py.detach(move || {
                if stereo {
                    smarts_matches_with_stereo(&g, &p)
                } else {
                    let view = MolView::build(&g);
                    smarts_matches(&view, &p)
                }
            }))
        } else if let Ok(s) = query.extract::<String>() {
            let pat = parse_smarts(&s).map_err(InvalidSmilesError::new_err)?;
            Ok(py.detach(move || {
                if stereo {
                    smarts_matches_with_stereo(&g, &pat)
                } else {
                    let view = MolView::build(&g);
                    smarts_matches(&view, &pat)
                }
            }))
        } else {
            Err(PyTypeError::new_err("query must be a Mol, Smarts, or SMARTS str"))
        }
    }

    /// Return whether `query` (`Mol`, `Smarts`, or SMARTS `str`) matches this molecule.
    #[pyo3(signature = (query, *, stereo = false, smallest_rings = false))]
    fn has_substruct_match(
        &self,
        py: Python<'_>,
        query: &Bound<'_, PyAny>,
        stereo: bool,
        smallest_rings: bool,
    ) -> PyResult<bool> {
        let _ = smallest_rings;
        let g = Arc::clone(&self.graph);
        if let Ok(qmol) = query.extract::<PyRef<'_, PyMol>>() {
            let qg = Arc::clone(&qmol.graph);
            Ok(py.detach(move || !substruct_matches(&g, &qg).is_empty()))
        } else if let Ok(pat) = query.extract::<PyRef<'_, PySmarts>>() {
            let p = Arc::clone(&pat.pattern);
            Ok(py.detach(move || {
                if stereo {
                    !smarts_matches_with_stereo(&g, &p).is_empty()
                } else {
                    let view = MolView::build(&g);
                    smarts_has_match(&view, &p)
                }
            }))
        } else if let Ok(s) = query.extract::<String>() {
            let pat = parse_smarts(&s).map_err(InvalidSmilesError::new_err)?;
            Ok(py.detach(move || {
                if stereo {
                    !smarts_matches_with_stereo(&g, &pat).is_empty()
                } else {
                    let view = MolView::build(&g);
                    smarts_has_match(&view, &pat)
                }
            }))
        } else {
            Err(PyTypeError::new_err("query must be a Mol, Smarts, or SMARTS str"))
        }
    }

    // ---- 2D Layout & Depiction ----

    /// Compute 2D layout coordinates.
    #[pyo3(signature = (*, seed = None, max_collision_iters = None, allow_bond_stretch = None))]
    fn compute_2d_coords(
        &self,
        py: Python<'_>,
        seed: Option<u64>,
        max_collision_iters: Option<usize>,
        allow_bond_stretch: Option<bool>,
    ) -> PyResult<PyCoords2D> {
        let mut params = LayoutParams::default();
        if let Some(s) = seed {
            params.seed = s;
        }
        if let Some(m) = max_collision_iters {
            params.max_collision_iters = m;
        }
        if let Some(a) = allow_bond_stretch {
            params.allow_bond_stretch = a;
        }
        let g = Arc::clone(&self.graph);
        let coords = py
            .detach(move || compute_coords_2d(&g, &params))
            .map_err(depict_err)?;
        Ok(PyCoords2D {
            inner: Arc::new(coords),
        })
    }

    /// Render the molecule as an SVG string.
    #[pyo3(signature = (*, style = None, coords = None))]
    fn to_svg(
        &self,
        py: Python<'_>,
        style: Option<&Bound<'_, PyAny>>,
        coords: Option<&PyCoords2D>,
    ) -> PyResult<String> {
        let style = resolve_style(style)?;
        if let Some(c) = coords {
            c.check_graph(&self.graph)?;
        }
        let g = Arc::clone(&self.graph);
        let existing = coords.map(|c| Arc::clone(&c.inner));
        py.detach(move || -> PyResult<String> {
            match existing {
                Some(c) => Ok(to_svg(&g, &c, &style)),
                None => {
                    let c = compute_coords_2d(&g, &LayoutParams::default()).map_err(depict_err)?;
                    Ok(to_svg(&g, &c, &style))
                }
            }
        })
    }

    /// Render the molecule as PNG bytes.
    #[pyo3(signature = (*, style = None, dpi = 150.0, coords = None))]
    fn to_png(
        &self,
        py: Python<'_>,
        style: Option<&Bound<'_, PyAny>>,
        dpi: f64,
        coords: Option<&PyCoords2D>,
    ) -> PyResult<Vec<u8>> {
        let style = resolve_style(style)?;
        if let Some(c) = coords {
            c.check_graph(&self.graph)?;
        }
        let g = Arc::clone(&self.graph);
        let existing = coords.map(|c| Arc::clone(&c.inner));
        py.detach(move || -> PyResult<Vec<u8>> {
            match existing {
                Some(c) => to_png(&g, &c, &style, dpi).map_err(depict_err),
                None => {
                    let c = compute_coords_2d(&g, &LayoutParams::default()).map_err(depict_err)?;
                    to_png(&g, &c, &style, dpi).map_err(depict_err)
                }
            }
        })
    }

    /// Export a 2D V2000 MOL block.
    #[pyo3(signature = (title = "", *, coords = None))]
    fn to_mol_block_2d(
        &self,
        py: Python<'_>,
        title: &str,
        coords: Option<&PyCoords2D>,
    ) -> PyResult<String> {
        if let Some(c) = coords {
            c.check_graph(&self.graph)?;
        }
        let g = Arc::clone(&self.graph);
        let existing = coords.map(|c| Arc::clone(&c.inner));
        let title = title.to_string();
        py.detach(move || -> PyResult<String> {
            match existing {
                Some(c) => Ok(to_mol_block_2d(&g, &c, &title)),
                None => {
                    let c = compute_coords_2d(&g, &LayoutParams::default()).map_err(depict_err)?;
                    Ok(to_mol_block_2d(&g, &c, &title))
                }
            }
        })
    }

    /// Verify 2D stereochemistry against `coords`. Returns a list of failure descriptions (empty if valid).
    fn verify_stereo_2d(&self, coords: &PyCoords2D) -> PyResult<Vec<String>> {
        coords.check_graph(&self.graph)?;
        Ok(verify_stereo_2d(&self.graph, &coords.inner))
    }

    /// Jupyter rich display hook (returns SVG representation).
    fn _repr_svg_(&self, py: Python<'_>) -> PyResult<String> {
        self.to_svg(py, None, None)
    }

    // ---- 3D Conformer ----

    /// Generate a 3D conformer using distance geometry + ETKDGv2 torsions + UFF.
    #[pyo3(signature = (*, seed = None, max_attempts = None, optimize = None, use_exp_torsions = None))]
    fn embed(
        &self,
        py: Python<'_>,
        seed: Option<u64>,
        max_attempts: Option<u32>,
        optimize: Option<bool>,
        use_exp_torsions: Option<bool>,
    ) -> PyResult<PyConformer> {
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
        let g = Arc::clone(&self.graph);
        let conf = py
            .detach(move || embed_molecule(&g, &params))
            .map_err(embed_err)?;
        Ok(PyConformer {
            inner: Arc::new(conf),
        })
    }

    /// Export a 3D V2000 MOL block (embeds automatically if `conformer` is omitted).
    #[pyo3(signature = (title = "", *, conformer = None))]
    fn to_mol_block_3d(
        &self,
        py: Python<'_>,
        title: &str,
        conformer: Option<&PyConformer>,
    ) -> PyResult<String> {
        let g = Arc::clone(&self.graph);
        let existing = conformer.map(|c| Arc::clone(&c.inner));
        if let Some(ref c) = existing {
            if c.coords.len() != g.atoms.len() {
                return Err(crate::error::EmbedErrorPy::new_err(format!(
                    "conformer atom count ({}) does not match molecule atom count ({})",
                    c.coords.len(),
                    g.atoms.len()
                )));
            }
        }
        let title = title.to_string();
        py.detach(move || -> PyResult<String> {
            match existing {
                Some(c) => Ok(molblock::to_mol_block(&g, &c, &title)),
                None => {
                    let c = embed_molecule(&g, &EmbedParams::default()).map_err(embed_err)?;
                    Ok(molblock::to_mol_block(&g, &c, &title))
                }
            }
        })
    }

    /// Convert to an `Xyz` coordinate frame (embeds automatically if `conformer` is omitted).
    #[pyo3(signature = (*, conformer = None, include_charge = true))]
    fn to_xyz(
        &self,
        py: Python<'_>,
        conformer: Option<&PyConformer>,
        include_charge: bool,
    ) -> PyResult<PyXyz> {
        let g = Arc::clone(&self.graph);
        let existing = conformer.map(|c| Arc::clone(&c.inner));
        if let Some(ref c) = existing {
            if c.coords.len() != g.atoms.len() {
                return Err(crate::error::EmbedErrorPy::new_err(format!(
                    "conformer atom count ({}) does not match molecule atom count ({})",
                    c.coords.len(),
                    g.atoms.len()
                )));
            }
        }
        let mut xyz = py.detach(move || -> PyResult<Xyz> {
            match existing {
                Some(c) => Ok(Xyz::from_conformer(&g, &c)),
                None => {
                    let c = embed_molecule(&g, &EmbedParams::default()).map_err(embed_err)?;
                    Ok(Xyz::from_conformer(&g, &c))
                }
            }
        })?;
        if !include_charge {
            xyz.charge = None;
        }
        Ok(PyXyz { inner: xyz })
    }

    /// Verify 3D stereochemistry of `conformer` against this molecule.
    fn verify_stereo_3d(&self, conformer: &PyConformer) -> PyResult<bool> {
        if conformer.inner.coords.len() != self.graph.atoms.len() {
            return Err(crate::error::EmbedErrorPy::new_err(format!(
                "conformer atom count ({}) does not match molecule atom count ({})",
                conformer.inner.coords.len(),
                self.graph.atoms.len()
            )));
        }
        Ok(verify_stereo_3d(&self.graph, &conformer.inner))
    }

    /// Return UFF equilibrium bond rest lengths for each bond, or `None` if typing fails.
    fn uff_bond_rest_lengths(&self) -> Option<Vec<f64>> {
        uff_bond_rest_lengths(&self.graph)
    }

    // ---- Topological Indices ----

    /// Compute topological indices as a dict mapping descriptor name to `float | None`.
    #[pyo3(signature = (families = None))]
    fn topological_indices<'py>(
        &self,
        py: Python<'py>,
        families: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let fams = parse_families(families)?;
        let g = Arc::clone(&self.graph);
        let items = py.detach(move || topological_indices_of(&g, &fams));
        indices_to_pydict(py, items)
    }

    /// Compute a single topological index by name (returns `None` if unknown or undefined).
    fn topological_index(&self, py: Python<'_>, name: &str) -> Option<f64> {
        let g = Arc::clone(&self.graph);
        let name = name.to_string();
        py.detach(move || topological_index(&g, &name))
    }

    // ---- Graph Editing ----

    /// Add a heavy atom, optionally bonded to `(target_idx, bond_order)`.
    /// Returns `(new_atom_idx, old_to_new_remap)`.
    #[pyo3(signature = (symbol, formal_charge = 0, bonded_to = None))]
    fn add_atom(
        &mut self,
        symbol: &str,
        formal_charge: i8,
        bonded_to: Option<(usize, f64)>,
    ) -> PyResult<(usize, Vec<usize>)> {
        let g = Arc::make_mut(&mut self.graph);
        edit::add_atom(g, symbol, formal_charge, bonded_to).map_err(edit_err)
    }

    /// Remove the heavy atom at `atom_idx`. Returns `old_to_new_remap`.
    fn remove_atom(&mut self, atom_idx: usize) -> PyResult<Vec<Option<usize>>> {
        let g = Arc::make_mut(&mut self.graph);
        edit::remove_atom(g, atom_idx).map_err(edit_err)
    }

    /// Add a bond of `order` (1.0, 2.0, or 3.0) between heavy atoms `a` and `b`.
    /// Returns `old_to_new_remap`.
    #[pyo3(signature = (a, b, order = 1.0))]
    fn add_bond(&mut self, a: usize, b: usize, order: f64) -> PyResult<Vec<usize>> {
        let g = Arc::make_mut(&mut self.graph);
        edit::add_bond(g, a, b, order).map_err(edit_err)
    }

    /// Remove the bond between heavy atoms `a` and `b`.
    fn remove_bond(&mut self, a: usize, b: usize) -> PyResult<()> {
        let g = Arc::make_mut(&mut self.graph);
        edit::remove_bond(g, a, b).map_err(edit_err)
    }

    /// Change the bond order between heavy atoms `a` and `b` (1.0, 2.0, or 3.0).
    /// Returns `old_to_new_remap`.
    fn set_bond_order(&mut self, a: usize, b: usize, order: f64) -> PyResult<Vec<usize>> {
        let g = Arc::make_mut(&mut self.graph);
        edit::set_bond_order(g, a, b, order).map_err(edit_err)
    }

    /// Set the formal charge of heavy atom `atom_idx`.
    fn set_formal_charge(&mut self, atom_idx: usize, charge: i8) -> PyResult<()> {
        let g = Arc::make_mut(&mut self.graph);
        edit::set_formal_charge(g, atom_idx, charge).map_err(edit_err)
    }

    fn __str__(&self) -> String {
        to_canonical_smiles(&self.graph)
    }

    fn __repr__(&self) -> String {
        format!("Mol({:?})", to_canonical_smiles(&self.graph))
    }

    fn __len__(&self) -> usize {
        self.graph.atoms.len()
    }
}
