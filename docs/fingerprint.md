# Fingerprints & Similarity (`molrs::fingerprint`)

Pure-Rust molecular fingerprint generators, sparse/dense vector types, and similarity metrics with RDKit parity.

## Generators

All generators are re-exported from `molrs::fingerprint`:

| Fingerprint | Functions | Notes |
|---|---|---|
| **MACCS 166 keys** | `maccs_keys` | 167-bit vector matching RDKit `MACCSkeys.GenMACCSKeys`. |
| **Morgan (ECFP / FCFP)** | `morgan`, `morgan_bits`, `morgan_counts`, `MorganOptions` | Folded bit vectors and sparse count vectors matching RDKit `GetMorganFingerprint` / `GetMorganFingerprintAsBitVect`. Supports `use_features` (FCFP), `use_chirality` (CIP + `E`/`Z`), `use_bond_types`, and `include_redundant_environments`. |
| **Atom Pair** | `atom_pair_bits`, `atom_pair_counts`, `AtomPairOptions` | Hashed bit vectors and sparse count vectors matching RDKit. |
| **Topological Torsion** | `topological_torsion_bits`, `topological_torsion_counts`, `TopologicalTorsionOptions` | Hashed bit vectors and sparse count vectors matching RDKit. |
| **RDKit-style Topological Path FP** | `rdkfp`, `RdkfpOptions` | Connected subgraph enumeration with `minstd_rand` bit hashing. |

## Vector Types & Similarity Metrics

- **Vectors**: `BitFingerprint` and `CountFingerprint` (both implement the `Fingerprint` trait).
- **Metrics (`Metric`)**: Tanimoto, Dice, Cosine, and Tversky, plus bulk helpers (`bulk_similarity`, `top_k`, `similarity_matrix`) in `molrs::fingerprint::similarity`.
- **Errors**: `FingerprintError` (`LengthMismatch`, `InvalidOption`).

## SMARTS Helpers

`molrs::smarts` provides heavy-atom view matching and unique-count utilities used by MACCS and Morgan:

- `MolView::build_heavy(&g)` — H-suppressed view matching RDKit's default `MolFromSmiles` graph (retaining explicit isotope/special hydrogens such as `[2H]`).
- `for_each_match`, `count_unique_matches`, and `has_match` (alias for `smarts_has_match`).

## Verification

```bash
cargo test -p molrs-core --lib fingerprint
cargo test -p molrs-core --release --test fingerprint_gate
```

`fingerprint_gate` checks exact parity against RDKit 2023.09.6 across the 7,453-molecule corpus for MACCS, Morgan (ECFP4 / FCFP4 / chiral), Atom Pair, and Topological Torsion using:

- `corpus/maccs_fixture.jsonl.gz`
- `corpus/morgan_fixture.jsonl.gz`
- `corpus/ap_tt_fixture.jsonl.gz`
