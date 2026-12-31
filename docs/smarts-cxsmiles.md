# SMARTS, CXSMILES, Reactions, Markush & Dative Bonds

This document covers pattern matching (`molrs::smarts`), ChemAxon Extended SMILES/SMARTS, reactions, Markush matching (`molrs::cxsmiles`), and coordinate/dative bond semantics across `molrs`.

---

## Dative (Coordinate) Bonds

`molrs` parses SMILES dative bonds `N->[Fe]` and `[Fe]<-N` with RDKit-compatible semantics:

- In `MoleculeGraph`, dative bonds set `BondInfo::dative = true` with `begin_idx` as the donor atom.
- Dative bonds do **not** count toward the donor atom's valence (`N` in `N->[Fe]` remains `NH3`) and are **not** treated as ring-forming bonds during standard ring perception.
- Direction (donor → acceptor) is preserved in canonical SMILES, substructure matching, SMARTS, CXSMILES reactions, and Markush matching.
- In 2D depiction (`molrs::depict`) and 3D conformer generation (`molrs::conformer`), chelate dative bonds are temporarily included in ring perception so chelates lay out cleanly; they render as arrows in SVG/PNG and bond type `9` in MOL blocks.
- CXSMILES `C:` entries become the same dative bonds regardless of the written bond order.
- Unlike RDKit, dative donation into trivalent boron (e.g., `CN(C)(C)->B(F)(F)F`) is accepted.
- `struct2name` returns an error on molecules containing dative bonds.

---

## SMARTS (`molrs::smarts`)

### API & CLI

```rust
use molrs::graph::build_molecule_graph;
use molrs::smarts::{
    parse_smarts, smarts_has_match, smarts_matches, smarts_matches_with_stereo, MolView,
};

let g = build_molecule_graph("Oc1ccccc1").unwrap();
let view = MolView::new(&g); // construct once per molecule
let pat = parse_smarts("c[OX2H]").unwrap();

assert!(smarts_has_match(&view, &pat));
let matches: Vec<Vec<usize>> = smarts_matches(&view, &pat);
let stereo_matches = smarts_matches_with_stereo(&g, &pat);
```

```bash
printf 'c[OX2H]\tOc1ccccc1\n' | cargo run --release -p molrs-core --example smarts -- --pairs
cargo run --release -p molrs-core --example smarts -- --bench PATTERNS MOLECULES
```

### Supported Syntax & Semantics

- **Atom primitives**: `*`, `a`, `A`, aliphatic/aromatic elements, isotopes, `#n`, `X<n>`, `D<n>`, `v<n>`, `H<n>`, `h<n>`, `x<n>`, `r` / `r<n>`, `R` / `R<n>`, `@` / `@@` / `@?` / `@@?`, charges (`+`, `-`, `+n`), recursive SMARTS `$(...)` (nestable), atom maps `:n`.
- **RDKit extensions**: count ranges (`D{2-3}`, `x{2-}`, `+{-1}`), `d<n>` (non-H degree, same as `D<n>`), `k<n>` (belongs to any n-membered ring), `z<n>` / `Z<n>` (heteroatom / aliphatic heteroatom neighbor count), `^<n>` (hybridization).
- **Ring size**: `r<n>` matches Daylight/RDKit semantics (*smallest* ring containing the atom has size `n`); use `k<n>` for *any* ring of size `n`.
- **Logic**: `!` (NOT) > `&` / implicit adjacency (high-precedence AND) > `,` (OR) > `;` (low-precedence AND).
- **Bonds**: `-`, `=`, `#`, `$`, `:`, `~`, `@`, `/`, `\`, `/?`, `\?`, `->`, `<-`, with the same logical operators. Unspecified bond matches single or aromatic.
- **Component grouping**: `(A.B).(C)` enforces same/different component constraints.
- **Explicit hydrogens**: Explicit H atoms participate as nodes during matching; `D<n>` excludes bonds to plain H (matching RDKit's `d<n>`).
- **Dative bonds**: `->` / `<-` match only dative bonds with the same donor → acceptor direction and do not match `-` or implicit bonds. Unlike RDKit, negation (`!->`), ring-closure `->`, and symmetric endpoints strictly respect the written pattern.
- **H-less chiral centers**: For patterns like `[C@](F)(Cl)Br` where neither H nor a 4th neighbor is written, the unwritten neighbor slot matches RDKit's convention (so it has opposite parity to `[C@H](F)(Cl)Br`; write `[C@H]` when H is present).
- **Verification**: Validated against RDKit via `molrs/tests/smarts_gate.rs` using `corpus/smarts_synthetic.jsonl.gz` (randomly generated molecules/patterns) and `corpus/smarts_stereo.jsonl.gz` (stereochemical patterns).

---

## CXSMILES, CXSMARTS, Reactions & Markush (`molrs::cxsmiles`)

`molrs::cxsmiles` implements typed parsing and specification-compliant serialization of the [ChemAxon Extended SMILES/SMARTS specification](https://docs.chemaxon.com/display/docs/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.md), including reactions (`A.B>C>D |f:0.1|`).

### CLI Examples

```bash
# Parse and normalize CXSMILES
echo '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' | cargo run --release -p molrs-core --example cxsmiles

# Repair malformed real-world CXSMILES (empty fields, missing pipes, etc.) into spec-compliant output
echo '*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,,,m:1:4.5.6.7.8.9' | cargo run --release -p molrs-core --example cxsmiles -- --lenient

# Expand variable R-groups, multicenters, repeat units, and link nodes into concrete molecules
echo 'CC1=CN=CC=C1.*Cl |m:7:1.2.3.4.5.6|' | cargo run --release -p molrs-core --example cxsmiles -- --expand

# Match CXSMARTS queries
cargo run --release -p molrs-core --example cxsmarts

# Run reaction CXSMARTS on reactants
cargo run --release -p molrs-core --example cxreact -- '[C:1][OH:2]>>[C:1][NH2:2]' CCO

# Match compounds against Markush structures (SMILES or English/Japanese natural-language definitions)
echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs-core --example markush -- \
    '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' 'R1=*OC,*O' 'R2=F,Cl'
# Output: R1=*OC R2=*Cl

echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs-core --example markush -- \
    '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' \
    'R1:=C1-6アルコキシ' 'R2:=hydrogen, halogen or C1-4 alkyl'
# Output: R1=*OC R2=*Cl
```

### Parsing, Graph Conversion & Expansion

- **`parse_cxsmiles` vs `parse_cxsmiles_lenient`**: `parse_cxsmiles` accepts strictly spec-compliant input; `parse_cxsmiles_lenient` tolerates common real-world quirks (such as RDKit empty fields `|$..$,,|` or omitted trailing delimiters). Writing back always emits spec-compliant CXSMILES.
- **`CxSmiles::to_graph`**: Applies `C:` (as dative `->`), `H:` (excluded from covalent bonds), macrocyclic ($\ge 8$-ring) `c:`/`t:`, and `w:`. When coordinates are present, wedges or 3D coordinates resolve stereocenters; ambiguous drawn centers keep their SMILES `@` specification.
- **`CxSmiles::expand`**: Enumerates concrete structures from `RG:` / `LOG`, `m:`, `Sg:n`, and `LN:` (and `o1:` / `&1:` stereoisomers via `ExpandOptions::stereo`). Symbolic repeat counts like `n` expand only when supplied in `ExpandOptions::counts`; unexpanded extensions remain in the output extension block. Exceeding the count limit (default 10,000) returns an error; duplicate molecules are not deduplicated.
  - In reactions, the same `_Rn` substitutes consistently across both sides, and `m:` / repeat ranges are paired by atom map (error if unpaired).
  - Haptic dative `m:` bonds connect to all candidate atoms; ladder-type `Sg:` repeat units connect in head/tail field order.

### CXSMARTS & Reaction Execution

- **`parse_cxsmarts` / `CxSmarts::matches`**: Evaluates `RG:` / `LOG`, `m:`, `LN:`, and numeric `Sg:n` constraints. For repeated queries/targets, pre-compile once with `CxSmarts::matcher` and `CxTarget`.
- **Reaction matching (`CxSmarts::matches_cxsmiles`)**: Matches reaction roles and atom maps per Daylight rules; also supports `H:` and haptic coordination. `C:` matches as `->`.
- **Reaction execution (`CxSmarts::run`)**: Assembles products per match following RDKit's `RunReactants` semantics (note: stereo-specified queries require the target molecule to have explicit stereochemistry; unlike RDKit, `/` matches only single bonds and `[Se]` matches only aliphatic Se per Daylight rules).

### Markush Structure Matching (`CxSmiles::markush`)

Unlike `parse_cxsmarts`, Markush matching treats Kekulé rings as matching aromatic rings and disallows unannotated extra substituents by default.

- **R-group definitions**: Supplied via `RG:` or `MarkushOptions::define`. Undefined R-groups match any substituent or H; ring `*` matches any single atom. Common abbreviations (`OMe`, `Boc`, etc.) expand automatically. Symbolic counts `(R)n` are tested for $n \in [0, 10]$. Ring formation between R-groups and unannotated extra substituents can be enabled via `MarkushOptions` (`linked` / `extra`). Unused extension items are reported in `Markush::ignored`.
- **Dative and haptic bonds**: `C:` matches as `->`. When it leads to an `m:` atom (ferrocene, arene complexes), every listed atom donates to the metal. Read compounds written this way with `MarkushTarget::from_cxsmiles`, since `to_graph` keeps the virtual `*`. The negative charge of a cyclopentadienyl ring may be drawn on any of its carbons.
- **Natural-language definitions (`MarkushOptions::describe` / `:=` in CLI)**:
  - Supports English and Japanese chemical class phrases (e.g., `C1-6アルコキシ`, `hydrogen, halogen or C1-4 alkyl`, `phenyl optionally substituted with 1-3 halogen`, `ハロゲンで置換されていてもよいフェニル`).
  - Substitution clauses apply only to the immediately adjacent group and run until `;`; unlisted substituents are disallowed.
  - Supports condensed formulas (`CH2CF3`), single-bond linkers (`a single bond`, `単結合`, SMILES `**`), locants (`3,4-difluorophenyl`, `5-chloropyridin-2-yl`, `2-hydroxyethyl`, with NH-azole tautomer equivalence), attachment-side formulas (`N(C1-4 alkyl)2`), and divalent linkers (`O, S or NH`, `N or CH`, `N-C1-4 alkyl`, `SO2`).
  - `linear C1-4 alkyl` is an unbranched chain attached at its end; `branched` is any other chain. Heteroatom elements can be limited (`heteroaryl containing 1 to 2 heteroatoms selected from N and O`); a bare nitrogen count is read only for 6-membered heteroaryls.
  - Directed linkers (`-O-CO-`, `-CONH-`, `-(CH2)1-3-O-`, `-O-C1-4 alkylene-` with up to 6 carbons): the left end goes to the neighbour written first in the CXSMILES (or first in `LO:`), the same rule as for SMILES members such as `*OC(=O)*`. Set `MarkushOptions::either_direction` (`--either-direction`) to accept both directions, e.g. for figures converted from images, where the writing order may not follow the drawing.
  - Leading-dash convention: `-alkyl-phenyl` attaches on the left; `alkyl-phenyl` attaches on the right.
  - Ambiguous or unsupported terms (e.g., `heteroalkyl`, `3-chloropropylphenyl`) return an error.
  - Diagram atom labels such as `alkyl`, `C1-C6 alkyl`, `Ar`, and `Hal` are interpreted identically (can be disabled via `abbreviations`).

### Verification Fixtures

- `corpus/cxsmiles_rdkit.jsonl.gz` — MarkushGrapher-2-Datasets (CC BY 4.0) paired with RDKit parse outputs (`molrs/tests/cxsmiles_gate.rs`).
- `corpus/cxsmarts_rdkit.jsonl.gz` — SmartReact (Apache-2.0) templates/reactions and RDKit filter SMARTS paired with RDKit match counts (`molrs/tests/cxsmarts_gate.rs`).
- `corpus/cxreact_rdkit.jsonl.gz` — SmartReact and AiZynthFinder USPTO retro templates (MIT) applied to reactions and `corpus/corpus.jsonl`, compared by product InChI against RDKit `RunReactants` (`molrs/tests/cxreact_gate.rs`).
- `corpus/markush_rdkit.jsonl.gz` — MarkushGrapher-2-Datasets Markush structures paired with randomly instantiated compounds and RDKit ground-truth membership (`molrs/tests/markush_gate.rs`).
