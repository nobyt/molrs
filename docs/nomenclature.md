# IUPAC Nomenclature (`name2struct`, `struct2name`, `molrs::smiles2iupac`)

The workspace provides chemical nomenclature functionality through two companion crates (`name2struct`, `struct2name`) and the `molrs::smiles2iupac` module inside `molrs`.

---

## `name2struct` — Chemical Name → Structure

`name2struct` parses systematic and semi-systematic chemical names across **IUPAC 1993 Guide**, **IUPAC 2013 Recommendations (PIN / GIN)**, **CAS**, and **PubChem** conventions into a format-independent internal structure representation (`Structure`), while also reporting which dialect features were observed in the input name.

### Rust API

```rust
let r = name2struct::parse("propan-2-ol").unwrap();
assert_eq!(r.to_smiles().unwrap(), "CC(C)O");
assert!(r.dialects.contains(name2struct::dialect::Dialect::Iupac2013Pin));
```

Output methods on `ParseResult` include `to_smiles()`, `to_canonical_smiles()`, `to_inchi()`, `to_inchi_key()`, `to_molfile()`, and `to_json()`.

### CLI

```bash
# Parse names passed as arguments or via stdin (one per line)
cargo run --release -p name2struct -- 'propan-2-ol'
cargo run --release -p name2struct -- --format inchi --dialects '2-propanol'
cargo run --release -p name2struct -- --format json 'aspirin'
```

Supported `--format` values: `smiles` (default), `can`, `inchi`, `key`, `molfile`, `json`. Pass `--dialects` (`-d`) to inspect detected dialect features and IUPAC/CAS rules.

### Testing

Validated against OPSIN and PubChem fixtures (`corpus/name2struct_pubchem.tsv.gz`):

```bash
cargo test -p name2struct
```

---

## `struct2name` — Verified Structure (SMILES) → IUPAC Name

`struct2name` generates systematic IUPAC names from SMILES as the inverse of `name2struct`.

### Round-Trip Verification Contract

Every candidate name produced by `struct2name` is **parsed back through `name2struct`** and compared against the input molecule using both:

- Stereo-aware Standard InChI (`molrs::inchi`), and
- Canonical SMILES (`molrs::canon`) so tautomer hydrogen positions, formal charges, isotopes, and stereochemistry all match.

If no candidate name round-trips to the exact input structure, `struct2name` refuses to emit a wrong name and returns `Err(NameError::NotVerified { .. })` (or `Err(NameError::Unsupported(..))`—for example, molecules containing dative bonds).

### Rust API & CLI

```rust
assert_eq!(struct2name::smiles_to_iupac("CC(C)O").unwrap(), "propan-2-ol");
```

```bash
cargo run --release -p struct2name -- 'CC(C)O'        # propan-2-ol
cargo run --release -p struct2name -- - < smiles.txt  # one SMILES per line
```

### Testing

Validated on PubChem samples (`corpus/struct2name_pubchem.tsv.gz`) and unit tests:

```bash
cargo test -p struct2name
```

---

## `molrs::smiles2iupac` — Python Port (In Progress)

`molrs::smiles2iupac` is a direct port of the original Python IUPAC 2013 PIN generator (reference commit `a01eccd`), validated by corpus regression (`molrs/tests/smiles2iupac_corpus.rs` against `corpus/corpus.jsonl` and `molrs/tests/smiles2iupac_expected_pass.txt`). Currently supports retained names (matched by canonical SMILES + stereochemical signature), linear alkanes, and acyclic systematic names.

### Rust API & CLI

```rust
assert_eq!(molrs::smiles2iupac::smiles_to_iupac("CC(C)O").unwrap(), "propan-2-ol");
```

```bash
cargo run --release -p molrs-core --bin smiles2iupac -- 'CC(C)O'
cargo run --release -p molrs-core --example smiles2iupac
```

### Testing

```bash
cargo test -p molrs-core --test smiles2iupac_corpus --test smiles2iupac_functional_group_compat --test smiles2iupac_name_compat
```
