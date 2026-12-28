# Standard InChI & InChIKey (`molrs::inchi`)

`molrs::inchi` is a pure-Rust, zero-dependency implementation of **Standard InChI (`InChI=1S/...`)** and **InChIKey** generation targeting bit-for-bit parity with the official IUPAC InChI C library.

It supports all Standard InChI layers:

- Main layers: Hill formula, connection (`/c`), fixed and mobile hydrogens (`/h`)
- Charge layers: net/component charges (`/q`) and protonation (`/p`)
- Stereochemical layers: double-bond (`/b`), tetrahedral (`/t`), mirror/inversion (`/m`), stereo type (`/s`), including undefined stereogenic centers (`?`) and meso/achiral omission of `/m` and `/s`
- Isotopic layer (`/i`)
- Metal disconnection and multi-component ordering, serialization, and `N*` compression
- Standard InChIKey (`AAAAAAAAAAAAAA-BBBBBBBBSA-N`) using a built-in FIPS 180-4 SHA-256 and official `ikey_base26.c` base-26 encoder (including excluded triplet handling)

## Public API & CLI

### Rust API

```rust
use molrs::graph::build_molecule_graph;
use molrs::inchi::{formula, inchi_key_from_string, inchi_key_of, inchi_of, to_inchi, to_inchi_key};

// Direct from SMILES
let inchi = inchi_of("CC(=O)O").unwrap();
let key = inchi_key_of("CC(=O)O").unwrap();
assert_eq!(inchi, "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)");
assert_eq!(key, "QTBSBXVTEAMEQO-UHFFFAOYSA-N");

// From a MoleculeGraph
let g = build_molecule_graph("[Na+].CC(=O)[O-]").unwrap();
let inchi = to_inchi(&g).unwrap();
let key = to_inchi_key(&g).unwrap();
let hill = formula(&g);

// Convert any Standard InChI string directly to its InChIKey
let key2 = inchi_key_from_string(&inchi);
assert_eq!(key, key2);
```

### CLI

```bash
# Tab-separated SMILES -> InChI (reads SMILES from stdin, one per line)
printf 'CCO\nCC(=O)O\n' | cargo run --release -p molrs-core --example inchi

# JSONL output with both InChI and InChIKey
printf 'CCO\nCC(=O)O\n' | cargo run --release -p molrs-core --bin inchi
```

## Module Architecture

```text
molrs/src/inchi/
  mod.rs          Public API (to_inchi, to_inchi_key, inchi_of, inchi_key_of, formula) and component serialization
  preclean.rs     Input normalization, ion-pair resolution, metal disconnection charge assignment
  disconnect.rs   Metal bond disconnection (homolytic M-C/M-H vs heterolytic M-heteroatom)
  valence.rs      Element/charge standard valence tables (ported from official eldata.c)
  network.rs      Balanced Network Search (BNS) capacitated flow network and alternating-path search (ichi_bns.c)
  taut.rs         Proton transfer, charge groups, mobile-H t-groups, salt groups, stereogenic double-bond filtering (ichitaut.c / ichinorm.c)
  normalize.rs    Component charge normalization (/q, /p) and mobile-H orchestration
  formula.rs      Hill formula formatting and official CompareHillFormulasNoH component ordering
  number.rs       Canonical numbering (partition refinement + backtracking over skeleton -> fixed H -> mobile H -> charge)
  automorph.rs    Automorphism-based stereo descriptor minimization and abs/inv comparison for /m and /s
  stereo.rs       /b, /t, /m, /s layer generation and stereocenter eligibility tables (ichister.c)
  isotope.rs      /i isotopic layer generation
  layers.rs       /c, /h, /q, /p serialization
  sha256.rs       Pure-Rust FIPS 180-4 SHA-256
  base26.rs       InChIKey base-26 encoding (ikey_base26.c port, double-concatenated minor stereo hashing)
```

### Key Algorithmic Details

- **Official Normalization Port**: Mobile-H tautomer perception, charge-group relocation, and proton removal are ported directly from the official IUPAC InChI algorithms (`ichi_bns.c`, `ichitaut.c`, `ichinorm.c`, `eldata.c`) via `preclean.rs`, `network.rs`, `taut.rs`, and `valence.rs`.
- **Metal Disconnection**: Follows the official metal table (`Sb`/`Sn`/`Bi`/`Po` disconnected; `B`/`Si`/`Ge`/`As`/`Te` remain connected). Metal–carbon and metal–hydrogen bonds cleave homolytically (neutral fragments; metal hydrides yield bare `H` components), while metal–heteroatom bonds cleave heterolytically.
- **Canonicalization & Stereo Minimization**: Canonical numbering refines equivalence classes hierarchically (skeleton connectivity → fixed H → mobile H groups → charges). Stereo layers (`/b`, `/t`, `/m`, `/s`) are minimized over constitutional automorphisms (`automorph.rs`), comparing real and inverted parities to determine `/m0`/`/m1` or omit `/m`/`/s` for meso/achiral molecules.
- **Component Ordering & Compression**: Multi-component ordering follows `CompareHillFormulasNoH` followed by connection table, total H, and per-atom H tie-breaking (`CompINChI2`). Identical consecutive component layers compress with `N*` (requiring matching heavy-atom counts for `/h`, matching `ichiprt3.c`).

## Verification & Parity Benchmarks

| Benchmark Dataset | Oracle | Exact Match Rate | Gate / Notes |
|---|---|---|---|
| Repository corpus (`corpus/inchi_dump.jsonl.gz`, 7,453 molecules) | RDKit / IUPAC InChI | **7,453 / 7,453 (100.00%)** | `molrs/tests/inchi_gate.rs` (exact `assert_eq!`) |
| InChIKey encoder (`inchi_key_from_string`, 7,245 non-stereo strings) | RDKit `InchiToInchiKey` | **7,245 / 7,245 (100.00%)** | `molrs/tests/inchi_gate.rs` |
| PubChem CID-wide sample (`corpus/pubchem_inchi.jsonl.gz`, 18,563 molecules) | Official PubChem `PUBCHEM_IUPAC_INCHI` | **18,563 / 18,563 (100.00%)** | `molrs/tests/pubchem_gate.rs` (exact `assert_eq!`) |
| Independent ChEMBL chiral set (10,000 molecules) | RDKit / IUPAC InChI | **99.82%** | External validation |
| Independent NCI set (4,894 molecules) | RDKit / IUPAC InChI | **99.98%** | External validation |
| Independent building blocks (4,573 molecules) | RDKit / IUPAC InChI | **99.96%** | External validation |
| Independent ZNP set (44,297 molecules) | RDKit / IUPAC InChI | **99.99%** | External validation |

### Running the Gates

```bash
cargo test --release --test inchi_gate
cargo test --release --test pubchem_gate
```

### Known Edge Cases (Outside the 100% Corpus/PubChem Gates)

Observed across the 63,764 independent external-validation molecules:

- Kekulization failures on certain aromatic phosphorus rings (11 cases in ChEMBL).
- Pseudoasymmetric `?` stereocenter markers on some adamantane-like cages (7 cases).
- `/c` numbering tie-breaks on a few very large symmetric cages or macrocycles (3 cases).
- Certain undefined `E`/`Z` `?` flags (2 cases), one meso oxime case, and `[CH2+]` hypervalence (1 case).
- Note on helper `inchi::formula(&g)`: returns the formula reflecting the graph's actual atom counts, whereas `to_inchi(&g)` emits the protonation-neutralized formula with `/p` (e.g., acetate `CC(=O)[O-]` produces `C2H4O2/.../p-1`).
