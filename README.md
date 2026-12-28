# molrs

A pure-Rust cheminformatics library with **zero runtime dependencies**, together with companion IUPAC nomenclature crates.

Originally extracted from the Python `smiles2iupac` project (`rust/`), `molrs` is verified through automated differential and property-based test gates against RDKit, the official IUPAC InChI library, PubChem, mordred, and OPSIN. Fixtures live under `corpus/`.

## Installation

### Rust (`crates.io`)

The core library is published on crates.io as [`molrs-core`](https://crates.io/crates/molrs-core) (library crate name `molrs`):

```bash
cargo add molrs-core
# Optional mutable graph editing API:
cargo add molrs-core --features editing
```

```rust
use molrs::smiles::parse_smiles;
use molrs::graph::build_molecule_graph;
use molrs::canon::{canonical_smiles, CanonMode};

let parsed = parse_smiles("OCC").unwrap();
let graph = build_molecule_graph(&parsed).unwrap();
assert_eq!(canonical_smiles(&graph, CanonMode::Strict), "CCO");
```

### Python (`PyPI`)

```bash
pip install molrs
```

## Workspace Crates

| Crate | Description |
|---|---|
| `molrs-core` (`molrs/`) | Zero-dependency cheminformatics core (library name `molrs`): SMILES/CXSMILES/SMARTS parsing, molecular graph, kekulization & aromaticity, symmetrized SSSR, CIP stereochemistry, canonical SMILES, VF2 substructure & SMARTS matching, reaction execution, Markush matching, molecular fingerprints & similarity, 3D conformer generation, 2D structure depiction (SVG/PNG/MOL), Standard InChI/InChIKey, XYZ bond perception, 1,570 topological indices, and optional mutable editing (`editing` feature). |
| `molrs-py` | PyO3 + maturin Python bindings (`molrs` package on PyPI, `abi3-py39`). See [`molrs-py/README.md`](molrs-py/README.md). |
| `name2struct` | Chemical name → structure parser supporting IUPAC 1993, IUPAC 2013 (PIN/GIN), CAS, and PubChem conventions with dialect detection. |
| `struct2name` | Structure (SMILES) → systematic IUPAC name generator. Every generated name is parsed back with `name2struct` and verified for exact stereochemistry, charge, isotope, and hydrogen-position match (returns an error if no verified name is found). |
| `smiles2iupac` | Direct port of the Python IUPAC 2013 PIN engine (in progress). |

## Documentation

Detailed subsystem documentation is maintained under [`docs/`](docs/README.md):

- [Documentation Index & Architecture](docs/README.md)
- [3D Conformer Generation (`molrs::conformer`)](docs/conformer-3d.md)
- [2D Structure Depiction (`molrs::depict`)](docs/depiction-2d.md)
- [Standard InChI & InChIKey (`molrs::inchi`)](docs/inchi.md)
- [XYZ I/O & 3D Bond Perception (`molrs::xyz`, `molrs::perceive`, `molrs::roundtrip`)](docs/xyz-perception.md)
- [SMARTS, CXSMILES, Reactions, Markush & Dative Bonds](docs/smarts-cxsmiles.md)
- [Fingerprints & Similarity (`molrs::fingerprint`)](docs/fingerprint.md)
- [Topological Indices (`molrs::topology`)](docs/topological-indices.md)
- [IUPAC Nomenclature Crates (`name2struct`, `struct2name`, `smiles2iupac`)](docs/nomenclature.md)
- [Python Bindings (`molrs-py`)](molrs-py/README.md)

---

## Key Capabilities

### 3D Conformer Generation (`molrs::conformer`)

Generates deterministic 3D coordinates from SMILES via a two-stage pipeline: **Distance Geometry with KDG knowledge terms** (4D→3D bounds embedding, chiral signed-volume and planarity constraints, conjugate-gradient refinement) followed by **UFF force-field minimization** with **365 ETKDGv2 experimental torsion preferences**. Exports 3D V2000 MOL blocks via `molrs::conformer::molblock::to_mol_block`.

- **Verified**: 7,453 / 7,453 (100%) full-corpus embedding success, 100% stereochemistry preservation (`verify_stereo_3d`), and 932-molecule exact ETKDGv2 torsion parity with RDKit.
- See [docs/conformer-3d.md](docs/conformer-3d.md).

### 2D Structure Depiction (`molrs::depict`)

Generates IUPAC 2008 / 2006 compliant 2D coordinates and renders to **SVG**, pure-Rust **PNG** (no external font or rasterizer crates), and **2D V2000 MOL blocks** (with wedge codes `1`/`6`). Handles fused/spiro/bridged/macrocyclic/cage systems (including template-free 3D skeleton projection for dense cages), CXSMILES Markush structures, repeat units, and reactions.

- Ships with five ChemDraw-compatible style presets: `Style::iupac_default()`, `Style::acs_1996()`, `Style::nature()`, `Style::rsc()`, and `Style::wiley()`.
- Optional aromatic ring circles via `Style::with_aromatic_circles()` (`--circle` in CLI) for unambiguous 6π aromatic rings without exocyclic double bonds (pyridones, quinones, azulene, and porphyrins stay in Kekulé form).
- **Verified**: 100% layout success across 7,453 corpus molecules, 708/708 stereo round-trip parity with RDKit, and audited on 50,000 random PubChem structures plus 24,781 cage structures.

```bash
cargo run --release -p molrs-core --example depict -- 'CC(=O)Oc1ccccc1C(=O)O' aspirin.svg
cargo run --release -p molrs-core --example depict -- 'CC(=O)Oc1ccccc1C(=O)O' aspirin.png 300
cargo run --release -p molrs-core --example depict -- --circle 'c1ccc2ccccc2c1' naphthalene.svg
```

See [docs/depiction-2d.md](docs/depiction-2d.md).

### Standard InChI & InChIKey (`molrs::inchi`)

Pure-Rust Standard InChI (`InChI=1S/...`) and InChIKey generator with built-in FIPS 180-4 SHA-256 and official base-26 encoding (`ikey_base26.c` parity). Supports all standard layers (`/c`, `/h`, `/q`, `/p`, `/b`, `/t`, `/m`, `/s`, `/i`), metal disconnection, multi-component ordering and compression, official-algorithm Balanced Network Search (BNS) mobile-H/charge normalization, and automorphism-based stereo minimization.

- **Verified**: **7,453 / 7,453 (100.00%)** on the repository corpus and **18,563 / 18,563 (100.00%)** exact match against official PubChem `PUBCHEM_IUPAC_INCHI` (`pubchem_gate`), plus 99.82%–99.99% on independent ChEMBL/NCI/ZNP validation sets.

```bash
printf 'CCO\nCC(=O)O\n' | cargo run --release -p molrs-core --example inchi
printf 'CCO\nCC(=O)O\n' | cargo run --release -p molrs-core --bin inchi   # JSONL with InChIKey
```

See [docs/inchi.md](docs/inchi.md).

### XYZ I/O & Bond Perception (`molrs::xyz`, `molrs::perceive`, `molrs::roundtrip`)

Reads and writes XYZ files (`molrs::xyz`) and perceives connectivity, bond orders, formal charges, and stereochemistry solely from 3D coordinates (`molrs::perceive`). `molrs::roundtrip` performs the full `SMILES → 3D → XYZ → perceive → compare` round-trip in one call.

```bash
cargo run --release -p molrs-core --example xyz_roundtrip -- --xyz 'C[C@H](N)C(=O)[O-]'
zcat corpus/struct2name_pubchem.tsv.gz | cargo run --release -p molrs-core --example xyz_roundtrip
```

- Encodes total charge as `charge=N` in the XYZ comment line (omit with `--no-charge`).
- Ignores isotopes (absent in XYZ) and unspecified stereocenters; counts equivalent resonance forms as `Resonance` separately from `Exact`.
- **Verified**: 99.947% match on 100,000 unseen PubChem molecules (round-trip) and 99.61% on 9,815 random PubChem RDKit 3D geometries (95.36% on oxoanions; 94.46% on GFN2-xTB oxoanions).
- See [docs/xyz-perception.md](docs/xyz-perception.md).

### Dative (Coordinate) Bonds

Parses SMILES dative bonds `N->[Fe]` and `[Fe]<-N` with RDKit semantics (`BondInfo::dative`, `begin_idx` = donor). Dative bonds do not consume donor valence (`N` stays `NH3`) and do not form rings in standard ring perception. Direction is preserved in canonical SMILES, substructure/SMARTS search, CXSMILES reactions, and Markush matching; chelates are treated as rings during 2D depiction and 3D embedding (drawn as arrows in SVG/PNG and bond type `9` in MOL blocks). CXSMILES `C:` entries map to the same dative bonds, and trivalent boron acceptors (`CN(C)(C)->B(F)(F)F`) are supported. `struct2name` rejects structures containing dative bonds.

### SMARTS (`molrs::smarts`)

Parses SMARTS with `parse_smarts` and matches against a reusable per-molecule `MolView` via `smarts_matches`, `smarts_has_match`, and `smarts_matches_with_stereo`.

```bash
printf 'c[OX2H]\tOc1ccccc1\n' | cargo run --release -p molrs-core --example smarts -- --pairs
cargo run --release -p molrs-core --example smarts -- --bench PATTERNS MOLECULES
```

- Supports recursive SMARTS `$(...)`, component grouping, Daylight/RDKit `r<n>` (smallest ring size) and `k<n>` (any ring size), RDKit extensions (`D{2-3}`, `x{2-}`, `+{-1}`, `d<n>`, `z<n>`, `Z<n>`, `^<n>`), directional dative bonds (`->`/`<-`), and stereochemistry (`@`/`@@`/`/`/`\`).
- Validated against RDKit with `corpus/smarts_synthetic.jsonl.gz` and `corpus/smarts_stereo.jsonl.gz`.
- See [docs/smarts-cxsmiles.md](docs/smarts-cxsmiles.md).

### CXSMILES, CXSMARTS, Reactions & Markush Structures (`molrs::cxsmiles`)

Typed reader and spec-compliant writer for the [ChemAxon Extended SMILES/SMARTS specification](https://docs.chemaxon.com/display/docs/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.md), including reactions (`A.B>C>D |f:0.1|`).

```bash
# Parse and normalize CXSMILES (use --lenient to repair malformed real-world inputs)
echo '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' | cargo run --release -p molrs-core --example cxsmiles
echo '*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,,,m:1:4.5.6.7.8.9' | cargo run --release -p molrs-core --example cxsmiles -- --lenient

# Expand R-groups, multicenters, repeat units, and link nodes into concrete molecules
echo 'CC1=CN=CC=C1.*Cl |m:7:1.2.3.4.5.6|' | cargo run --release -p molrs-core --example cxsmiles -- --expand

# Depict CXSMILES to SVG or PNG
cargo run --release -p molrs-core --example depict -- '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' markush.png

# Execute reaction CXSMARTS on reactants
cargo run --release -p molrs-core --example cxreact -- '[C:1][OH:2]>>[C:1][NH2:2]' CCO

# Match compounds against Markush structures (SMILES or English/Japanese descriptions)
echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs-core --example markush -- \
    '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' \
    'R1:=C1-6アルコキシ' 'R2:=hydrogen, halogen or C1-4 alkyl'
# R1=*OC R2=*Cl
```

See [docs/smarts-cxsmiles.md](docs/smarts-cxsmiles.md) for full details on `parse_cxsmiles_lenient`, `to_graph`, `expand`, `CxSmarts::matches` / `run`, Markush natural-language definitions, and RDKit/MarkushGrapher-2/SmartReact verification fixtures.

### Fingerprints & Similarity (`molrs::fingerprint`)

Pure-Rust fingerprint generators, sparse/dense vector types (`BitFingerprint`, `CountFingerprint`), and similarity metrics (`Metric`: Tanimoto, Dice, Cosine, Tversky, plus bulk helpers):

- **MACCS 166 keys** (`maccs_keys`), **Morgan (ECFP / FCFP)** (`morgan`, `morgan_bits`, `morgan_counts`), **Atom Pair** (`atom_pair_bits`, `atom_pair_counts`), **Topological Torsion** (`topological_torsion_bits`, `topological_torsion_counts`), and **RDKFP** (`rdkfp`).
- **Verified**: 7,453-molecule exact parity with RDKit 2023.09.6 for MACCS, Morgan (ECFP4 / FCFP4 / chiral), Atom Pair, and Topological Torsion (`fingerprint_gate`).
- See [docs/fingerprint.md](docs/fingerprint.md).

### Topological Indices (`molrs::topology`)

Computes **1,570 topological descriptors** across 11 families (Degree, Distance, Eccentricity, Resistance, Connectivity, Counts, Information, Spectral, Autocorrelation, E-state, and ETA).

```bash
cargo run --release -p molrs-core --example topological_indices -- 'CC(C)C'   # JSON Lines
cargo test --release --test topological_gate                            # vs mordred / RDKit / reference
```

Fixture `corpus/topological_indices.jsonl.gz` is generated with `tools/topological_oracle.py`. See [docs/topological-indices.md](docs/topological-indices.md).

### IUPAC Nomenclature (`name2struct`, `struct2name`)

```bash
# Name -> structure (SMILES, canonical SMILES, InChI, InChIKey, MOL, JSON, dialect analysis)
cargo run --release -p name2struct -- 'propan-2-ol'
cargo run --release -p name2struct -- --format inchi --dialects '2-propanol'

# Verified structure -> IUPAC name
cargo run --release -p struct2name -- 'CC(C)O'        # propan-2-ol
cargo run --release -p struct2name -- - < smiles.txt  # one SMILES per line
```

See [docs/nomenclature.md](docs/nomenclature.md).

### Python Bindings (`molrs-py`)

PyO3 + maturin bindings exposing the `molrs` package (`abi3-py39`) without adding runtime dependencies to the core `molrs` crate. Covers core molecules, canonical SMILES, InChI/InChIKey, SMARTS, 2D depiction (SVG/PNG/MOL + Jupyter `_repr_svg_()`), 3D conformers, XYZ perception, topological indices, copy-on-write graph editing, and CXSMILES/CXSMARTS/reactions/Markush.

```bash
maturin develop --release -m molrs-py/Cargo.toml
pytest molrs-py/tests
```

See [molrs-py/README.md](molrs-py/README.md).

---

## Testing

```bash
cargo test                                         # Workspace test suite (including 7,453-molecule rdkit_compat)
cargo test --release --test conformer_gate         # 3D conformer property gate (release)
cargo test --release --test depict_gate            # 2D depiction property gate (release)
cargo test --release --test fingerprint_gate       # 7,453-molecule RDKit fingerprint parity gate
cargo test --release --test pubchem_gate           # 18,563-molecule PubChem InChI exact gate
cargo test --release --test xyz_roundtrip_gate     # 1,000-molecule XYZ round-trip gate (release)
cargo test --release --test topological_gate       # 1,570 topological indices gate (release)
cargo clippy --all-targets -- -D warnings
```

## Acknowledgments

`molrs` relies on public chemical standards, open datasets, and reference open-source implementations for specification compliance and differential testing. We gratefully acknowledge the authors and maintainers of the following projects, datasets, and resources:

### Open-Source Software & Reference Implementations

- **[RDKit](https://github.com/rdkit/rdkit)** (BSD-3-Clause) — Reference oracle for SMILES parsing, aromaticity, symmetrized SSSR (`FindRings.cpp`), CIP stereochemistry (`Chirality.cpp`), SMARTS, CXSMILES/CXSMARTS, reaction execution (`RunReactants`), FilterCatalog SMARTS, ETKDGv2 experimental torsion preferences (`torsionPreferences_v2.in`), 3D conformer/UFF comparisons, and topological descriptors.
- **[IUPAC InChI](https://github.com/IUPAC-InChI/InChI)** (MIT / IUPAC-InChI Trust License) — Official C reference implementation (`ichi_bns.c`, `ichitaut.c`, `ichinorm.c`, `ichister.c`, `ichimake.c`, `ichiprt3.c`, `eldata.c`, `ikey_base26.c`) studied and ported for `molrs::inchi`.
- **[OPSIN](https://github.com/dan2097/opsin)** (MIT) — Reference oracle for chemical name-to-structure parsing in `name2struct`.
- **[mordred / mordred-community](https://github.com/JacksonBurns/mordred-community)** (BSD-3-Clause) — Descriptor definitions, naming conventions, and oracle values for `molrs::topology`.
- **[SmartReact](https://github.com/MolecularAI/smartreact)** (Apache-2.0) — Reaction templates and examples used in CXSMARTS and reaction test fixtures.
- **[AiZynthFinder](https://github.com/MolecularAI/aizynthfinder)** (MIT) — USPTO retrosynthesis templates used in `cxreact` validation fixtures.
- **[xtb (GFN2-xTB)](https://github.com/grimme-lab/xtb)** (LGPL-3.0) — Semiempirical 3D geometries used for external-coordinate verification of `molrs::perceive`.
- **[Open Babel](https://github.com/openbabel/openbabel)** (GPL-2.0) — External comparison benchmark for 3D bond perception.
- **[NetworkX](https://networkx.org/)** (BSD-3-Clause) & **[NumPy](https://numpy.org/)** (BSD-3-Clause) — Used in `tools/topological_oracle.py` for independent reference calculations of literature topological indices.
- **[serde / serde_json](https://github.com/serde-rs/serde)** (MIT / Apache-2.0) & **[flate2](https://github.com/rust-lang/flate2-rs)** (MIT / Apache-2.0) — Rust workspace / dev-dependencies used for JSON output and compressed test fixtures.

### Datasets

- **[PubChem](https://pubchem.ncbi.nlm.nih.gov/)** (NCBI / NLM) — Compound structures, official `PUBCHEM_IUPAC_INCHI` / `_INCHIKEY`, chemical titles/IUPAC names, and empirical isolated-atom charge distributions used for large-scale validation of InChI, 2D depiction, XYZ bond perception, `name2struct`, and `struct2name`.
- **[MarkushGrapher-2-Datasets](https://huggingface.co/datasets/docling-project/MarkushGrapher-2-Datasets)** (CC BY 4.0) — Real-world CXSMILES and Markush structure fixtures for CXSMILES parsing, Markush matching, and 2D CXSMILES depiction.
- **[ChEMBL](https://www.ebi.ac.uk/chembl/)** (CC BY-SA 3.0) & **NCI** — External compound collections used for independent InChI parity benchmarking.

### Specifications, Standards & Web Pages

- **[OpenSMILES Specification](http://opensmiles.org/)** — Core SMILES syntax and semantics.
- **[Daylight Theory Manual (SMILES & SMARTS)](https://www.daylight.com/dayhtml/doc/theory/)** — SMARTS atom/bond primitives and reaction mapping rules.
- **[ChemAxon Extended SMILES and SMARTS (CXSMILES / CXSMARTS)](https://docs.chemaxon.com/display/docs/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.md)** — Format specification for `molrs::cxsmiles`.
- **[IUPAC Recommendations 2008: Graphical Representation Standards for Chemical Structure Diagrams](https://iupac.qmul.ac.uk/drawing/drawing.html)** & **IUPAC Recommendations 2006 (Stereochemical Configuration, *Pure Appl. Chem.* 78, 1897)** — Layout, labeling, double-bond, macrocycle, cage, and wedge conventions for `molrs::depict`.
- **[IUPAC Nomenclature of Organic Chemistry (Blue Book 2013 & 1993 Guide)](https://iupac.qmul.ac.uk/BlueBook/)** — Systematic naming rules for `name2struct`, `struct2name`, and `smiles2iupac`.
- **Journal Structure Style Guidelines**:
  - **[ACS Publications — Preparing Graphics](https://pubs.acs.org/)** — ACS Document 1996 preset (`Style::acs_1996`).
  - **[Nature Research — Style Guide for Chemical Structures](https://www.nature.com/documents/nr-chemical-structures-guide.pdf)** — Nature preset (`Style::nature`).
  - **[Royal Society of Chemistry — Chemical Science Author Guidelines](https://www.rsc.org/journals-books-databases/about-journals/chemical-science/)** — RSC preset (`Style::rsc`).
- **[NIST FIPS 180-4 (Secure Hash Standard)](https://csrc.nist.gov/pubs/fips/180-4/upd1/final)** — SHA-256 specification implemented in `molrs::inchi::sha256`.

## License

Original code in `molrs` is licensed under the [MIT License](LICENSE).

Portions of the codebase and test fixtures are ported or derived from third-party open-source projects (including RDKit, IUPAC InChI v1.07, mordred, OPSIN, SmartReact, AiZynthFinder) and public datasets (MarkushGrapher-2-Datasets) and remain subject to their respective licenses. See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) for full copyright notices and license texts.

