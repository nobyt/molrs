# 2D Structure Depiction (`molrs::depict`)

`molrs::depict` generates publication-quality 2D chemical structure coordinates and renders them to **SVG**, **PNG** (pure Rust, zero external font or rasterizer dependencies), and **2D V2000 MOL blocks** (with wedge codes). It also depicts **CXSMILES** structures (Markush R-groups, link nodes, repeat-unit brackets, multicenter attachments) and **reaction SMILES**.

The layout and drawing rules follow:

- **IUPAC Recommendations 2008**: *Graphical Representation Standards for Chemical Structure Diagrams* (GR-0 through GR-13).
- **IUPAC Recommendations 2006**: *Graphical Representation of Stereochemical Configuration* (solid and hashed wedge placement).

## Public API & CLI

### Rust API

Layout and styling are orthogonal: `compute_coords_2d` produces dimensionless coordinates with unit bond length (`1.0`), and `Style` scales all dimensions at render time.

```rust
use molrs::depict::{
    compute_coords_2d, depict_png, depict_svg, to_mol_block_2d, to_png, to_svg,
    LayoutParams, Style,
};
use molrs::graph::build_molecule_graph;

// One-shot SMILES / CXSMILES / reaction SMILES rendering
let style = Style::acs_1996();
let svg: String = depict_svg("CC(=O)Oc1ccccc1C(=O)O", &style).unwrap();
let png: Vec<u8> = depict_png("CC(=O)Oc1ccccc1C(=O)O", &style, 300.0).unwrap();

// Optional aromatic circles (6-pi rings with no exocyclic double bonds)
let circle_style = Style::acs_1996().with_aromatic_circles();
let svg_circle = depict_svg("c1ccccc1", &circle_style).unwrap();

// Two-stage API (reuse a single layout across multiple presets or formats)
let g = build_molecule_graph("C[C@H](N)C(=O)O").unwrap();
let coords = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
let acs_svg = to_svg(&g, &coords, &Style::acs_1996());
let nature_png = to_png(&g, &coords, &Style::nature(), 300.0).unwrap();
let mol2d = to_mol_block_2d(&g, &coords, "L-alanine");
```

For pre-parsed `CxSmiles`, use `depict_cxsmiles_svg(&cx, &style)` and `depict_cxsmiles_png(&cx, &style, dpi)`.

### CLI Examples

```bash
# Render SMILES, CXSMILES, or reaction SMILES to SVG or PNG (default 300 DPI)
cargo run --release -p molrs-core --example depict -- 'CC(=O)Oc1ccccc1C(=O)O' aspirin.svg
cargo run --release -p molrs-core --example depict -- 'CC(=O)Oc1ccccc1C(=O)O' aspirin.png 300
cargo run --release -p molrs-core --example depict -- --circle 'c1ccc2ccccc2c1' naphthalene.svg
cargo run --release -p molrs-core --example depict -- '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' markush.png

# Generate an HTML gallery for visual review (reads SMILES from stdin)
printf 'c1ccccc1\nCC(=O)Oc1ccccc1C(=O)O\n' | cargo run --release -p molrs-core --bin depict_gallery > gallery.html
```

## Journal Style Presets

`Style` mirrors ChemDraw's document settings vocabulary and ships with five presets:

| Parameter | `iupac_default` | `acs_1996`¹ | `nature`² | `rsc`³ | `wiley`⁴ |
|---|---|---|---|---|---|
| `bond_length_pt` | 14.4 pt | 14.4 pt | 10.80 pt (0.381 cm) | 12.2 pt | 14.4 pt |
| `bond_spacing_frac` | 0.18 (18%) | 0.18 (18%) | 0.18 (18%) | 0.20 (20%) | 0.18 (18%) |
| `line_width_pt` | 0.6 pt | 0.6 pt | 0.595 pt (0.021 cm) | 0.5 pt | 0.6 pt |
| `bold_width_pt` | 2.0 pt | 2.0 pt | 1.559 pt (0.055 cm) | 1.6 pt | 2.0 pt |
| `hash_spacing_pt` | 2.5 pt | 2.5 pt | 1.701 pt (0.06 cm) | 1.8 pt | 2.5 pt |
| `margin_width_pt` | 1.6 pt | 1.6 pt | 1.191 pt (0.042 cm) | 1.6 pt | 1.6 pt |
| `font_family` | Helvetica, Arial | Helvetica, Arial | Arial, Helvetica | Arial, Helvetica | Helvetica, Arial |
| `font_size_pt` | 10.0 pt | 10.0 pt | 6.0 pt | 7.0 pt | 10.0 pt |
| `max_width_single_col_in` | — | 3.25 in | — | — | — |
| `max_width_double_col_in` | — | 7.0 in | — | — | — |

1. Based on ACS *Preparing Graphics* ("ACS Document 1996").
2. Based on Nature Research's *Style guide for chemical structures* (`nr-chemical-structures-guide.pdf`).
3. Based on Royal Society of Chemistry (*Chemical Science*) author guidelines; `margin_width_pt` defaults to the ACS value where unspecified.
4. No primary numeric specification confirmed; matches ACS Document 1996 per secondary ChemDraw "Wiley Document" references.

### Aromatic Ring Circles

By default (`aromatic_circles: false`), aromatic rings are drawn in Kekulé form per IUPAC GR-6. Calling `Style::with_aromatic_circles()` draws inner circles on 6π aromatic rings that have no exocyclic double bonds—so rings where a circle would be structurally ambiguous (pyridones, quinones, azulene, porphyrins) remain drawn with explicit double bonds.

## Layout & Rendering Pipeline

```text
molrs/src/depict/
  mod.rs           Public API (compute_coords_2d, depict_svg, depict_png, ...), LayoutParams, Coords2D
  style.rs         Style struct and 5 journal presets
  point2.rs        2D vector math, rotation, 30° snapping
  ring_layout.rs   Ring-system grouping (fused/spiro/bridged), polygon construction
  ring_opt.rs      Peri-fused, bridged, and macrocyclic layout optimization (arc placement + scoring)
  macrocycle.rs    IUPAC GR-3.3.2 folded macrocycle enumeration (>= 9-membered rings)
  cage.rs          Conventional projections for cages, adamantane, cubane, tropane, norbornane, bicyclo[3.3.1], convex fullerenes
  project.rs       Template-free 3D-skeleton projection for crowded/dense cages (with 2D stereo fallback)
  chain_layout.rs  120° zig-zag chains, 180° sp/allene centers, E/Z geometric side assignment
  substituent.rs   IUPAC GR-4.1.3 / GR-4.2 ring substituent angles and branching
  collide.rs       Collision detection and resolution (2-ply lookahead, subtree flips/rotations, E/Z preservation, bond stretching)
  orient.rs        IUPAC GR-3.1 / GR-3.4 / GR-3.5 global orientation scoring
  place.rs         Fragment assembly and salt arrangement (GR-7.2)
  stereo2d.rs      IUPAC 2006 wedge selection (Up/Down) + verify_stereo_2d self-check
  aromatic.rs      Selection of rings eligible for aromatic circle drawing
  label.rs         Atom labels, isotopes, radicals, charges, bounding boxes, margin clipping
  alias.rs         CXSMILES label superscripts/subscripts and left-right reversal
  decor.rs         Graphical decorations (brackets, multicenter circles, R-group tables, reaction arrows)
  cx.rs            CXSMILES / Markush / reaction layout and decoration translation
  svg.rs           Browser-independent SVG emission (explicit baseline math, GR-1.10 double-bond sidedness)
  png.rs / glyph.rs Pure-Rust PNG rasterizer using built-in stroke vector glyphs (no external fonts)
  molblock2d.rs    V2000 2D MOL block writer (with wedge codes 1/6, M  ISO, M  RAD, and type-9 dative bonds)
```

### IUPAC 2008 & CXSMILES Highlights

- **Double bonds (GR-1.10)**: Ring double bonds are offset inward and shortened; terminal/symmetric double bonds are centered.
- **Labels (GR-2, GR-5)**: Heteroatoms display hydrogens flipped left (`HO-`, `H₂N-`) when bonded from the right; isotopes, radicals, and formal charges are formatted with explicit baseline positioning (avoiding browser `dominant-baseline` inconsistencies).
- **Macrocycles & cages (GR-3.3.2, GR-3.3.4, GR-4.2.6)**: Macrocycles ($\ge 9$ atoms) use folded fused-hexagon perimeters (`macrocycle.rs`); common bridged/cage frameworks use conventional projections (`cage.rs`); arbitrary dense cages without templates are lifted to 3D via distance geometry and projected from the least-crowded viewing angle (`project.rs`), falling back to planar layout if 2D stereo verification fails.
- **Dative bonds**: Chelate rings are treated as rings during layout; dative bonds render as arrows in SVG/PNG and bond type `9` in 2D MOL blocks.
- **CXSMILES & reactions**: R-group indices render as superscripts and formula counts as subscripts; `_AP1` renders as a wavy attachment bond; `Sg:` / `LN:` render with horizontal/vertical brackets (rotating repeat units in 30° steps for horizontal alignment); `RG:` renders as `R¹ = ...` legends below the structure; `m:` renders as a bond crossing a ring edge (or with circled candidate atoms when not a single full ring). Input coordinates in CXSMILES are ignored and re-laid out cleanly. Lone pairs (`lp:`) and atom values (`$_AV:$`, `atomProp:`) are not drawn.

## Validation & Benchmarks

### Corpus & External Stereo Oracle (`molrs/tests/depict_gate.rs`, `depict_golden.rs`, `depict_polycyclic.rs`)

- **7,453-molecule corpus + 500-molecule stereo supplement (`corpus/depict_stereo.jsonl`)**:
  - 100% layout success, deterministic output, well-formed SVG, 100% acyclic bond-length and 30° quantization compliance, 99.4% ring bond-length compliance (deviations limited to bridged interiors).
  - **708 / 708** internal stereo round-trip (`verify_stereo_2d`) AND **708 / 708** external RDKit round-trip (2D MOL with wedges → RDKit CIP perception → canonical isomeric SMILES exact match).

### Large-Scale PubChem Audits

| Benchmark Set | Metric | Result |
|---|---|---|
| Random PubChem 50,000 molecules | Stereo self-check (`E`/`Z`, `R`/`S`) failures | 3 / 50,000 |
| Random PubChem 50,000 molecules | 2D MOL RDKit round-trip mismatches | 4 / 50,000 (3 of 4 agree under official InChI; remaining 1 is boron cage CID 139124623) |
| Random PubChem 50,000 molecules | Label–label overlaps | 127 / 50,000 |
| Random PubChem 50,000 molecules | Close non-bonded atom approaches (< 0.45 L) | 601 / 50,000 |
| Crowded cage / small-bridged PubChem 24,781 molecules | Close approaches (before → after `project.rs` 3D projection) | 5,838 → 1,397 (avg ~14 ms/molecule) |
| Real CXSMILES datasets (MarkushGrapher-2 + MolParser, 31,254 entries) | Successfully depicted | 31,246 / 31,254 (remaining 8 have valence errors) |

## Known Limitations

- Symmetric stereocenters that lack CIP `R`/`S` labels (such as certain symmetric bridgeheads) cannot receive wedges because `MoleculeGraph` stores CIP labels rather than raw parity.
- Very large symmetric cages (e.g., C₆₀ or dodecahedranes with $\ge 8$ explicit visible hydrogens) can still exhibit bond crossings or crowded hydrogens in 2D projection.
- Some double bonds fused into large macrocycles may invert `E`/`Z` geometry in rare polycyclic cases.
- Nitro (`[N+](=O)[O-]`) and hypervalent `S=O`/`P=O` representations are drawn as given in the input graph rather than rewritten (GR-8).
- In bracketed CXSMILES repeat units, brackets may touch atom labels on densely substituted or non-linear repeat units.
