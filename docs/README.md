# molrs Documentation

This directory contains detailed documentation for the `molrs` workspace—a zero-dependency pure-Rust cheminformatics library and its companion IUPAC nomenclature crates.

## Contents

| Document | Scope |
|---|---|
| [3D Conformer Generation](conformer-3d.md) | Distance geometry, KDG knowledge terms, UFF force field, ETKDGv2 experimental torsions, and V2000 3D MOL output (`molrs::conformer`) |
| [2D Structure Depiction](depiction-2d.md) | IUPAC 2008/2006 2D coordinate layout, polycyclic/macrocycle/cage rendering, SVG/PNG/2D MOL output, CXSMILES depiction, and journal style presets (`molrs::depict`) |
| [Standard InChI & InChIKey](inchi.md) | Pure-Rust Standard InChI (`InChI=1S/...`) and SHA-256/base-26 InChIKey generation, BNS normalization, stereo minimization, and corpus/PubChem verification (`molrs::inchi`) |
| [XYZ I/O & Bond Perception](xyz-perception.md) | XYZ coordinate reading/writing, bond/order/charge/stereo perception from 3D coordinates, round-trip evaluation, and PubChem/external-geometry benchmarks (`molrs::xyz`, `molrs::perceive`, `molrs::roundtrip`) |
| [SMARTS, CXSMILES & Markush](smarts-cxsmiles.md) | SMARTS matching, dative/coordinate bond semantics, CXSMILES/CXSMARTS parsing and writing, reaction execution, and Markush structure matching (`molrs::smarts`, `molrs::cxsmiles`) |
| [Fingerprints & Similarity](fingerprint.md) | RDKit-compatible MACCS 166 keys, Morgan (ECFP/FCFP), Atom Pair, Topological Torsion, RDKFP, and similarity metrics (`molrs::fingerprint`) |
| [Topological Indices](topological-indices.md) | 1,570 2D graph descriptors across 11 families, graph conventions, and mordred/RDKit oracle verification (`molrs::topology`) |
| [IUPAC Nomenclature Crates](nomenclature.md) | `name2struct` (IUPAC/CAS/PubChem name → structure), `struct2name` (verified SMILES → IUPAC name), and `smiles2iupac` (Python port in progress) |
| [Python Bindings (`molrs-py`)](../molrs-py/README.md) | PyO3 + maturin Python interface (`molrs`, `abi3-py39`) |

## Workspace Layout

```text
molrs/
├── molrs/           Core cheminformatics crate (zero runtime dependencies)
├── molrs-py/        PyO3 + maturin Python bindings (molrs package)
├── name2struct/     IUPAC / CAS / PubChem chemical name parser
├── struct2name/     Verified structure-to-IUPAC name generator
├── smiles2iupac/    IUPAC 2013 PIN port from Python (in progress)
├── corpus/          Differential test fixtures (RDKit, PubChem, mordred, MarkushGrapher-2, SmartReact)
├── tools/           Oracle/fixture helper scripts
└── docs/            Subsystem documentation (this directory)
```

## Core Architecture (`molrs`)

The `molrs` crate has **zero runtime crate dependencies** (only `serde_json` and `flate2` are used as dev-dependencies for reading compressed test fixtures).

Key modules:

- `molrs::smiles` — OpenSMILES parser preserving textual neighbor order (required for tetrahedral parity) and dative bonds (`->`, `<-`).
- `molrs::graph` — `MoleculeGraph` builder (`build_molecule_graph`), valence model, explicit hydrogen nodes (`num_hs` is always `0`; implicit hydrogens are materialized as explicit `H` atom nodes), aromaticity/kekulization, and SSSR.
- `molrs::rings` — Symmetrized SSSR (`symmetrized_sssr`), matching RDKit's `GetSymmSSSR` with no 128-atom limit.
- `molrs::stereo` — Legacy CIP stereochemistry (`R`/`S`, `E`/`Z`), verified against RDKit on 7,453 corpus molecules.
- `molrs::canon` — Deterministic, input-order-invariant canonical SMILES (`Strict` and `Lenient` modes) and fragment decomposition.
- `molrs::substructure` — VF2 substructure matching for molecule and SMILES-as-SMARTS queries.
- `molrs::smarts` — Full SMARTS parser and compiled matcher with recursive SMARTS `$(...)`, RDKit extensions, heavy-atom view (`MolView::build_heavy`), and stereo matching.
- `molrs::cxsmiles` — Typed CXSMILES/CXSMARTS parser, spec-compliant writer, expander, reaction runner, and Markush matcher.
- `molrs::fingerprint` — MACCS 166 keys, Morgan (ECFP/FCFP), Atom Pair, Topological Torsion, RDKFP, and similarity metrics (Tanimoto, Dice, Cosine, Tversky).
- `molrs::conformer` — 3D conformer generation (DG + KDG + UFF + ETKDGv2) and V2000 MOL block output.
- `molrs::depict` — IUPAC-compliant 2D coordinate generation and SVG / pure-Rust PNG / 2D V2000 MOL rendering.
- `molrs::inchi` — Pure-Rust Standard InChI and InChIKey generator.
- `molrs::xyz` / `molrs::perceive` / `molrs::roundtrip` — XYZ I/O and 3D-coordinate bond/charge/stereo perception.
- `molrs::topology` — 1,570 topological indices across 11 descriptor families.
- `molrs::edit` — Opt-in mutable graph editing API behind the `editing` Cargo feature (see [`molrs-api-contract.md`](../molrs-api-contract.md)).
- `molrs::geometry` — `Vec3`, symmetric Jacobi eigendecomposition, Kabsch alignment/RMSD, and deterministic `SeededRng` (`xorshift64*`).

## Verification Gates

`molrs` is developed using differential and property-based regression gates against external oracles (RDKit, IUPAC InChI, PubChem, mordred, OPSIN):

```bash
# Full workspace test suite (including 7,453-molecule RDKit parity, InChI, SMARTS, CXSMILES, etc.)
cargo test

# Full release-mode gates
cargo test --release --test conformer_gate       # 3D conformer property gate (set CONFORMER_GATE_FULL=1 for all 7,453)
cargo test --release --test depict_gate          # 2D depiction property gate (set DEPICT_GATE_FULL=1 for all 7,453)
cargo test --release --test fingerprint_gate     # 7,453-molecule RDKit fingerprint parity gate
cargo test --release --test pubchem_gate         # 18,563 PubChem molecules: 100% exact InChI match
cargo test --release --test xyz_roundtrip_gate   # 1,000 PubChem molecules: 100% XYZ round-trip
cargo test --release --test topological_gate     # 1,570 topological indices vs mordred/RDKit/reference
cargo clippy --all-targets -- -D warnings
```

## Active Planning Documents

- [`RDKIT_RUST_PLAN.md`](../RDKIT_RUST_PLAN.md) — Remaining general-purpose roadmap items (e.g., canonical stereo SMILES output, MOL/SDF V2000 reader, physicochemical descriptors, MolStandardize, fuzzing).
- [`RUST_PORT_HANDOFF.md`](../RUST_PORT_HANDOFF.md) — Development conventions and handoff notes for the `smiles2iupac` Python port.
- [`molrs-api-contract.md`](../molrs-api-contract.md) — Design contract for the `editing` feature (`molrs::edit`).
