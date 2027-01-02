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

Pass `--explain` (`-e`) to also print the bracketed part that keeps a name from being read:

```text
$ name2struct --explain '1-[4-(quxyl)phenyl]ethanone'
	1-[4-(quxyl)phenyl]ethanone	ERROR cannot parse name: word 1 not understood
  unread part: quxyl
```

In Rust this is `name2struct::unread_part(name)`, which returns a byte range. It returns `None` when the cause is outside the brackets or in several of them.

### Python API

```python
import molrs

mol = molrs.from_name("propan-2-ol")                     # Mol
molrs.name_to_smiles("2-propanol", canonical=True)       # str
try:
    molrs.from_name("1-[4-(quxyl)phenyl]ethanone")
except molrs.InvalidNameError as e:
    print(e, molrs.unread_part("1-[4-(quxyl)phenyl]ethanone"))
```

### What is not read

Names that do not determine the structure are refused where the gap is known: a missing position that several atoms could take, or lipid shorthands such as `Cer 22:1;2O/24:1` whose double bonds have no position. Some loosely written names are still read by convention, for example `phenylethylamine` as 2-phenylethan-1-amine, so check the structure when the name comes from free text. Typographic hyphens, no-break spaces and common spelling variants are accepted.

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
