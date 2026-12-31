# molrs (Python)

PyO3 + maturin Python bindings for the [`molrs`](https://github.com/nobyt/molrs) Rust cheminformatics library.

## Features

- **SMILES & Molecular Graph**: `Mol`, `Atom`, `Bond`, canonical SMILES, fragments, symmetrized SSSR rings, CIP stereochemistry (`R`/`S`, `E`/`Z`), isotopes
- **InChI / InChIKey**: `to_inchi`, `to_inchi_key`, `inchi_key_from_inchi`, `formula`
- **SMARTS & Substructure**: `Smarts`, `MolView`, `Mol.get_substruct_matches`, stereo-aware matching, Daylight/RDKit smallest-ring `r<n>` mode
- **2D Layout & Depiction**: `compute_2d_coords`, `Coords2D`, `Style` presets (`iupac`, `acs_1996`, `nature`, `rsc`, `wiley`), SVG/PNG/V2000 MOL output, Jupyter `_repr_svg_()`
- **3D Conformer & Geometry**: Distance geometry + ETKDGv2 + UFF (`embed`, `Conformer`, V2000 3D MOL), `kabsch` / `kabsch_rmsd`
- **XYZ & Bond Perception**: `Xyz`, `perceive_xyz`, `Mol.from_xyz`, `roundtrip_xyz`
- **Topological Indices**: 1,570 descriptors across 11 families (`topological_indices`, `topological_index`, `TOPOLOGICAL_FAMILIES`)
- **Graph Editing**: `add_atom`, `remove_atom`, `add_bond`, `remove_bond`, `set_bond_order`, `set_formal_charge` (copy-on-write via `Mol.copy()`)
- **CXSMILES / CXSMARTS / Reactions / Markush**: `CxSmiles` (strict & lenient parsing, expansion), `CxSmarts` (matching, batch `match_all`, reaction `run`), `Markush` / `MarkushTarget`

## Build & Test

```bash
# Development install into the active virtualenv
maturin develop --release -m molrs-py/Cargo.toml

# Run tests
pytest molrs-py/tests

# Build a distributable abi3 wheel (Python >= 3.9)
maturin build --release -m molrs-py/Cargo.toml
```

## Quick Example

```python
import molrs

mol = molrs.Mol("C[C@H](N)C(=O)O")
print(mol.formula())        # C3H7NO2
print(mol.to_inchi_key())   # QNAYBMKLOCPYGJ-REOHCLBHSA-N
print(mol.topological_index("WPath"))

svg = mol.to_svg(style="acs_1996")
conf = mol.embed(seed=42)
assert mol.verify_stereo_3d(conf)

# Markush matching
mk = molrs.Markush(
    "*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|",
    definitions={"R1": ["*OC", "*O"], "R2": ["F", "Cl"]},
)
for m in mk.matches("COc1ccc(Cl)cc1"):
    print(m.assignments())  # {'R1': ['*OC'], 'R2': ['*Cl']}

# Definitions in words (English or Japanese)
mk = molrs.Markush(
    "*c1ccc(*)cc1 |$R1;;;;;R2;;$|",
    descriptions={"R1": "C1-6 alkoxy", "R2": "hydrogen, halogen or C1-4 alkyl"},
)
assert mk.is_match("COc1ccc(Cl)cc1")
```
