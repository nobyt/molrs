# 3D Conformer Generation (`molrs::conformer`)

`molrs::conformer` generates 3D molecular coordinates directly from a `MoleculeGraph` (constructed from SMILES) with zero external dependencies. It implements a two-stage pipeline modeled on RDKit's ETKDG approach:

1. **Distance Geometry + Basic Knowledge Terms (KDG)**: 4D distance-bounds embedding with chiral volume and planarity constraints, followed by conjugate-gradient refinement and projection to 3D.
2. **UFF Force Field + ETKDGv2 Experimental Torsions**: Universal Force Field (Rappé et al., 1992) minimization augmented with 365 SMARTS-matched experimental torsion preferences from Riniker & Landrum (2015).

Multi-component systems (salts, hydrates, mixtures) are embedded per connected component and laid out along the x-axis with a 6.0 Å gap between components. Coordinate bonds (`->` / `<-`) are temporarily included in ring perception so chelate rings are embedded properly.

## Public API

```rust
use molrs::conformer::{embed_molecule, verify_stereo_3d, EmbedParams};
use molrs::conformer::molblock::to_mol_block;
use molrs::graph::build_molecule_graph;

let g = build_molecule_graph("C[C@H](N)C(=O)O").unwrap();
let params = EmbedParams::default();
let conf = embed_molecule(&g, &params).unwrap();

// Coordinates cover all atoms in `g.atoms` (including explicit H nodes)
assert_eq!(conf.coords.len(), g.atoms.len());

// Verify that 3D coordinates preserve all input R/S and E/Z stereocenters
assert!(verify_stereo_3d(&g, &conf.coords).is_empty());

// Export to V2000 3D MOL block
let mol_block = to_mol_block(&g, &conf, "L-alanine");
```

### Key Types & Functions

| Item | Description |
|---|---|
| `EmbedParams` | Configuration: `seed: u64` (default `0xC0FFEE`), `max_attempts: u32` (default `30`), `optimize: bool` (enable UFF, default `true`), `use_exp_torsions: bool` (enable ETKDGv2 experimental torsions, default `true`). |
| `Conformer` | Result struct containing `coords: Vec<Vec3>` for every atom in `MoleculeGraph` (heavy atoms and explicit hydrogens). |
| `EmbedError` | `Failed { seed, attempts }` — includes the seed for deterministic reproduction. |
| `embed_molecule(g, params)` | Runs bounds smoothing, 4D→3D distance-geometry embedding with retries, stereochemical verification, and optional UFF + ETKDGv2 minimization. |
| `verify_stereo_3d(g, coords)` | Re-derives R/S (via signed volume + CIP ranks) and E/Z from 3D coordinates and returns any mismatches against the input graph. |
| `molblock::to_mol_block(g, conf, title)` | Formats a V2000 3D MOL block (with coordinate bonds encoded as bond type 9). |

## Pipeline Architecture

```text
molrs/src/
  geometry.rs              Vec3, symmetric Jacobi eigendecomposition, Kabsch alignment/RMSD, SeededRng (xorshift64*)
  conformer/
    mod.rs                 Public API, component layout, retry orchestration
    params.rs              Hybridization (sp/sp2/sp3), ideal bond lengths, ideal angles, vdW radii
    bounds.rs              1-2 / 1-3 / 1-4 bounds matrix, E/Z distance fixing, small-ring bounds, Floyd-Warshall triangle smoothing
    embed.rs               Random distance sampling, metric matrix G = -½ J D² J, Jacobi eigendecomposition (4D embedding)
    minimize.rs            Analytical-gradient conjugate-gradient minimizer for 4D/3D distance & volume error (shared with UFF)
    stereo3d.rs            Chiral signed-volume constraints, sp2/aromatic/amide planarity constraints, verify_stereo_3d
    uff.rs                 UFF atom typing, bond stretch, angle bend (Fourier), torsion, inversion (out-of-plane), LJ 12-6 vdW
    torsion_lib.rs         365 ETKDGv2 experimental torsion patterns (generated from Riniker & Landrum 2015)
    exp_torsions.rs        SMARTS-based experimental torsion matching and potential assignment
    molblock.rs            V2000 3D MOL block writer
```

### Stage Details

1. **Topology Parameters (`params.rs`)**: Infers hybridization from bond orders and aromaticity; assigns covalent radii, bond-order-corrected ideal bond lengths, ideal bond angles (109.47° sp3, 120° sp2, 180° sp, with small-ring adjustments), and van der Waals radii.
2. **Bounds Matrix (`bounds.rs`)**:
   - **1–2 pairs**: ideal bond length ± tolerance.
   - **1–3 pairs**: derived from ideal bond angles via the law of cosines.
   - **1–4 pairs**: 0°–180° torsion range, tightened to cis or trans distance bounds for `E`/`Z` double bonds.
   - **Ring pairs**: uses SSSR to compute tighter analytical planar/puckered ring bounds.
   - **Triangle-inequality smoothing**: Floyd–Warshall $O(N^3)$ smoothing ensures consistent lower/upper bounds.
3. **4D Embedding & Distance Minimization (`embed.rs`, `minimize.rs`)**:
   - Samples a distance matrix deterministically with `SeededRng` (`xorshift64*`), builds the centered metric matrix $G = -\tfrac{1}{2} J D^2 J$, and extracts top eigenvectors via Jacobi eigendecomposition.
   - Relaxes distance violations and signed-volume constraints in 4D before compressing to 3D and refining in 3D via conjugate gradient.
4. **Stereochemistry & KDG Constraints (`stereo3d.rs`)**:
   - Enforces tetrahedral chirality via signed volume $V = (b - a) \cdot ((c - a) \times (d - a))$ derived from CIP ranks, with mirror inversion recovery if needed.
   - Enforces planarity on double bonds, aromatic rings, carbonyls, and amide nitrogens.
5. **UFF + ETKDGv2 Refinement (`uff.rs`, `exp_torsions.rs`, `torsion_lib.rs`)**:
   - Applies harmonic bond stretch, Fourier angle bend, torsion, out-of-plane inversion, and Lennard-Jones 12-6 vdW terms (electrostatics omitted, matching RDKit's default UFF).
   - Replaces generic torsion terms with matched ETKDGv2 experimental torsion potentials when `use_exp_torsions` is enabled.

## Determinism & Validation

Because conformer generation uses random distance sampling, correctness is enforced via deterministic seeding (same input + same seed ⇒ bit-identical coordinates) and property gates rather than coordinate equality with RDKit:

- **Property gate (`molrs/tests/conformer_gate.rs`)**:
  - Run default deterministic 1/10 sample + all stereochemical molecules: `cargo test --release --test conformer_gate`
  - Run full 7,453-molecule corpus: `CONFORMER_GATE_FULL=1 cargo test --release --test conformer_gate`
  - Verified results: **7,453 / 7,453 (100%)** embedding success on the full corpus, **100% stereochemistry preservation** (`R`/`S` and `E`/`Z` re-derived from 3D coordinates), finite coordinates, bond lengths within tolerance of ideal / UFF equilibrium lengths, non-bonded distances > 1.2 Å, and aromatic ring planarity RMS < 0.05 Å.
- **ETKDGv2 torsion fixture (`molrs/tests/exp_torsion_fixture.rs`)**:
  - Verified against RDKit's `GetExperimentalTorsions` across **932 molecules** with 100% assignment parity.

## References

- G. M. Crippen & T. F. Havel, *Distance Geometry and Molecular Conformation* (1988).
- A. K. Rappé et al., *J. Am. Chem. Soc.* 114, 10024–10035 (1992) — UFF.
- S. Riniker & G. A. Landrum, *J. Chem. Inf. Model.* 55, 2562–2574 (2015) — ETKDG.
