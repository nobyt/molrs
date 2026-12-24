# molrs InChI: replacing the two approximations with real InChI algorithms

**Status**: Phase 1 milestone M1 (core engine) landed 2026-08-22 —
`molrs/src/inchi/bns.rs`, not yet wired to any chemistry (M2-M4 still
ahead, see the Phase 1 plan at `.claude/plans/humble-popping-micali.md`).
Originally written 2026-08-21 after two research passes over the official
IUPAC-InChI C reference source
(`~/ghq/github.com/IUPAC-InChI/InChI/INCHI-1-SRC/INCHI_BASE/src/`), triggered
by I83-I87 all independently hitting the same two architectural walls while
chasing the last ~60 PubChem-corpus mismatches (99.67%, 18502/18563).

**M1 design note (important deviation from the plan as originally written)**:
the Phase 1 plan called for porting Kocay-Stone's blossom-contraction search
function-for-function. During implementation this was replaced with a much
simpler standard BFS augmenting-path search instead. Two things drove this:
(1) a synthetic test confirmed plain BFS *alone* — no blossom contraction —
already finds the same reachability across the odd-ring case that motivated
this whole port, because the fix comes from the doubled-vertex (mirror
network) construction itself, not from blossom contraction specifically;
(2) an attempted faithful port of blossom contraction (`make_blossom`,
switch-edge path reconstruction) produced a real flow-conservation bug —
absorbed/bookkeeping-only switch edges (the C source's `Vert1`/`Vert2`
distinction, not fully reverse-engineerable from the available source
excerpts) don't represent literal walkable edges, and naively following them
during flow-pushing silently violated conservation at some vertices. Rather
than risk shipping that bug undetected, the engine now uses plain BFS, which
is trivially correct by construction and passes a dedicated conservation-safe
test suite. **This is a known, deliberate simplification, not full fidelity
to Kocay-Stone** — flagged in `bns.rs`'s own module doc as needing
re-verification via full-corpus differential testing in M3, in case blossom
contraction turns out to matter for cases beyond what the current synthetic
tests cover (e.g. avoiding "false" augmenting paths in some other topology).

## Why this document exists

I19 through I87 (`RUST_INCHI_I29_PLAN.md`) built molrs's mobile-H/tautomer
detection and canonical-numbering/stereo layers as two **hand-tuned
approximations** of what real InChI does:

1. **Mobile-H / tautomer-group perception** (`number.rs::mobile_groups`):
   a curated "bridge-search graph" (only specific bond types admitted as
   edges — aromatic-aromatic, aromatic-heteroatom, a couple of hand-coded
   vinylogous bridges) plus a hand-rolled Edmonds' blossom **matching**
   (`blossom.rs`, 401 lines) and alternating-path reachability from donor
   atoms.
2. **Canonical numbering + stereo `/m` (mirror/inversion) determination**
   (`number.rs::resolve`/`stereo.rs::tetrahedral_layers`): iterative 1-WL
   partition refinement with backtracking branch-and-bound for numbering
   (already fairly sophisticated — see below), but `/m0` vs `/m1` is decided
   by a **single global heuristic**: flip every stereocenter's shown sign if
   the lowest-canonical-numbered defined center's raw parity is `+`.

Both approximations work for the vast majority of molecules (99.67% exact
match against an 18,563-molecule PubChem corpus) but have now demonstrably
hit **structural** limits, not bugs:

- I82/I83: a tetrazole ring's mobile-H group fails to merge with a remote
  amide/imine group through a non-aromatic vinyl bridge — 3 attempts at a
  local "relay" heuristic all regressed the corpus (-21 to -58) because the
  real trigger is non-local.
- I87: an aminotetrazolium ring's far-side nitrogen is never *reached* by
  the blossom search at all (confirmed via debug dump: missing from the
  pre-filter candidate list, not filtered out downstream) — the
  unsubstituted parent works fine via the same code path.
- I85: seeding WL colors with a defined stereocenter's raw parity *character*
  to detect diastereotopic ring branches works for monocyclic cases but
  produces false positives on bridged bicyclics — no graph-color condition
  found that satisfies both.
- I86: two ring stereocenters' *displayed* signs flip depending on a third,
  remote, independently-configured stereocenter — even though their *raw*
  per-atom parities are byte-identical regardless of that third center
  (verified by direct debug dump). The single-global-flip model cannot
  reproduce this in principle, not just in practice.

Both research passes below confirm: real InChI does not have these
limitations because it uses fundamentally more general algorithms in both
areas. This document lays out what porting those algorithms would involve.

## Investigation findings

### A. Mobile-H / tautomer perception — `ichi_bns.c` + `ichitaut.c`

**It is a flow network, not a matching.** Specifically, an implementation of
**Kocay & Stone's "Balanced Network Flow"** algorithm (blossom-contraction
generalized from 0/1 matching to capacitated flow; citation comment at
`ichi_bns.c:10680-10758`).

- Every atom is a vertex with capacity = its current unsaturation/charge
  slack (`MAX_AT_FLOW`); every bond is an edge with `cap`/`flow` derived from
  bond order and the two atoms' slack. Aromatic bonds get `cap=1,flow=0` and
  are resolved by the search itself.
- Candidate tautomer groups (t-groups) are fictitious vertices connected to
  member atoms with mobile-H capacity/flow. Seeding (`ichitaut.c`,
  `MarkTautomerGroups` + `is_centerpoint_elem`) is a **flat element
  whitelist + generic valence-arithmetic donor/acceptor test** — there is
  *no* per-functional-group special-casing (no explicit "carboxylate,"
  "amidine," "tetrazole" cases anywhere). Contrast: molrs's `seed_groups`
  (number.rs, ~460 lines) is a long, carefully-tuned sequence of
  functional-group-specific patterns built up over I19-I68.
- **The network is built over every bond in the molecule, unconditionally**
  (`AllocateAndInitBnStruct` loops over all atoms × all their bonds, no
  aromaticity/ring-membership gate). A non-aromatic vinyl C=C gets exactly
  the same edge treatment as any other bond. This is *why* the vinylogous
  relay "just happens" in real InChI with zero special-case code: it's an
  emergent property of running one general reachability test
  (`bExistsAltPath` → `RunBalancedNetworkSearch` →
  `BalancedNetworkSearch`, a Ford-Fulkerson-style incremental
  augmenting-path search with blossom contraction) over the whole
  connected graph, not a designed feature.
- **The odd-ring reachability gap is structural, not a bug in molrs.**
  Because vertices carry capacity that can exceed 1 (and are represented as
  a doubled x/y pair in the "mirror network"), an atom already touched by
  one augmenting path is *not* permanently unavailable the way a matched
  vertex is in 0/1 blossom matching. molrs's blossom matcher enforces
  exactly that stricter 0/1 constraint — which is precisely why the
  aminotetrazolium's far-ring nitrogen becomes unreachable once the search
  "uses up" the charged/alkylated nitrogen next to it.
- Estimated essential core: **~2,500-3,500 lines of C** (excluding radical
  handling, salt/charge-group relocation, isotope bookkeeping, and several
  `#if 0` experimental branches — all separable). Rust estimate:
  **~1,500-2,500 lines**.

### B. Canonicalization + `/m` mirror determination — `ichican2.c` + `ichicano.c` + `ichimap4.c`

**Good news: molrs's numbering step is already structurally close to real
InChI's, closer than expected.** `number.rs::resolve` already does real
branch-and-bound canonical labeling (refine to an equitable partition via
1-WL, and when a color class has >1 member, branch on each choice and
recurse, keeping the lexicographically smallest `(edge, h, q, b, t)`
signature across all branches within a 5,000-node budget) — this is not
naive 1-WL, it already resembles the shape of McKay's algorithm
(`CanonGraph`, `ichican2.c:3662-4662`, ~1000 lines, whose own doc comment
cites McKay 1981 by name).

The real gap is narrower than initially feared, but still substantial:

- Real InChI computes **base (constitutional) canonical numbering from
  connectivity alone, with zero stereo input** (Phase I-II). Stereo is
  folded in only afterward, in a **separate, dedicated backtracking search**
  (`map_stereo_bonds4`, `ichimap4.c`, ~1040 lines) that permutes *only*
  atoms already tied by the constitutional partition, searching for the
  assignment that minimizes the stereo-descriptor connection table. molrs's
  `resolve` currently folds `b_signature`/`t_signature` into the *same*
  branch-and-bound pass as connectivity — same spirit, but not the same
  two-phase separation.
- **The `/m0` vs `/m1` mechanism** (`Stereo->nCompInv2Abs`, assigned in
  `CopyLinearCTStereoToINChIStereo`, `ichimak2.c:566`): `InvertStereo`
  (`ichicans.c:2016`) cheaply XORs every parity bit to build an "inverted"
  copy. Then **`map_stereo_bonds4` runs twice, independently** — once
  against real parities, once against inverted — each producing its own
  best `(nNumber[], t_parity[])`. The two results are compared by
  **first-difference lexicographic comparison** (atom identity in each rank
  slot first, parity second); the smaller is "absolute" (`/m0`), and if the
  two sequences are fully identical the molecule is meso/achiral and `/m`
  is omitted entirely.
- **This directly explains I86.** Because the abs-run and the inv-run
  independently resolve ties *within the same constitutional orbit*, they
  are not guaranteed to assign the same physical atom to the same canonical
  rank. A remote third stereocenter changes the parity input to
  `map_stereo_bonds4`, which can tip which tie-broken permutation the
  optimizer prefers — even though each ring atom's own raw local parity
  never changes. A single "flip one global bit" heuristic assumes a fixed
  atom-to-rank correspondence between the real and inverted derivations;
  the reference implementation does not provide that guarantee.
- Estimated essential core: **~2,500-3,000 lines of C**
  (`CanonGraph` ~1000 + supporting Cell/Partition/union-find structures
  ~500-800 + `map_stereo_bonds4` ~1040 + `InvertStereo` ~150-200 +
  comparison ~150). Architecturally this needs **new machinery**, not a
  bolt-on to `is_achiral` — `is_achiral` is a yes/no automorphism-existence
  check; what's needed is an optimal-labeling *search* run twice and
  compared. `is_achiral`'s backtracking-automorphism-search code is likely
  reusable as a building block, not a full replacement.

## Design direction

### Mobile-H network (replaces `mobile_groups`/`seed_groups`/`blossom.rs`)

New module, tentatively `src/inchi/bns.rs`:

- **Keep `mobile_groups`'s external signature** (`fn mobile_groups(g:
  &MoleculeGraph) -> Vec<(Vec<usize>, u8, u8)>`) so every caller
  (`layers.rs`, `normalize.rs`, `stereo.rs`) is untouched — this is a pure
  internal swap, which matters a lot for incremental, gated rollout.
- Vertex/edge model per atom-slack + bond-capacity, built over **every
  bond unconditionally** (no curated edge-admission list — this is the
  single biggest behavioral change and is what fixes both the vinylogous
  relay and the odd-ring reachability class of bugs at once).
- t-group seeding: start by porting `seed_groups`'s existing
  functional-group patterns as the seed list (safe, already validated
  against the corpus over many increments) rather than immediately
  attempting the real algorithm's generic element-whitelist seeding — that
  generic seeding is *tempting* to port for elegance, but doing so as a
  first step conflates two large changes (new search engine + new seeding
  logic) and would make regressions much harder to attribute. Swap seeding
  logic to the generic form only after the new search engine alone is
  validated to be neutral-or-better on the full corpus using the old
  seeding.
- Search engine: capacitated blossom-augmenting-path search (the
  Kocay-Stone "balanced network" primitive). This is the hardest, most
  novel piece — no equivalent exists anywhere in molrs today. Budget real
  time for getting the blossom-with-capacity contraction correct; consider
  implementing it against small hand-built test networks (not molecules)
  first, independent of any chemistry, so its correctness can be verified
  in isolation before wiring it to real molecules.
- Reachability harness over candidate pairs → union-find merge, mirroring
  what `mobile_groups` already does today for combining discovered groups
  (this part carries over conceptually unchanged).

### Canonical numbering + stereo (extends `resolve`/`tetrahedral_layers`)

- Split `number_component`'s current single-pass branch-and-bound into two
  explicit phases: (1) constitutional numbering from `(edge, h, q)`
  signature only, exactly as now but with `b_signature`/`t_signature`
  removed from the branching key; (2) within whatever non-discrete
  constitutional orbits remain, a dedicated stereo tie-break search
  (reusing the existing branch-and-bound machinery, scoped to just the tied
  cells) that picks the numbering minimizing `(b_signature, t_signature)`.
- Run phase (2) **twice**: once against real raw parities, once against a
  cheap in-place parity-flip (`InvertStereo`'s Rust equivalent — trivial).
- Compare the two resulting `(numbering, b_signature, t_signature)` triples
  by first-difference lexicographic rule (matching
  `CopyLinearCTStereoToINChIStereo`'s comparison) to decide `/m0`/`/m1`, or
  detect full identity for the achiral/meso case — this **replaces**
  `is_achiral`'s separate existence-check *and* `tetrahedral_layers`'s
  single-atom invert heuristic with one mechanism that produces both
  answers together, matching what real InChI actually does structurally.
- `is_achiral`'s backtracking-automorphism-search code (already
  budget-limited, already tested against meso compounds) is a plausible
  starting point for the phase-2 tie-break search rather than writing it
  from scratch, since the search shapes are similar (color-preserving
  permutation search within tied classes).

## Sequencing recommendation

Do **not** attempt both at once. Recommended order:

1. **BNS port first.** Larger corpus impact (the `b`-bucket, most of the
   `h`-bucket, and probably some fraction of currently-passing molecules
   whose correctness is coincidental rather than principled all route
   through `mobile_groups`). It's also more self-contained: the network
   engine can be unit-tested against hand-built graphs before ever touching
   a real molecule, giving a cheap correctness gate independent of the
   PubChem corpus.
2. **Canonicalization/stereo dual-run second.** Addresses the `t`- and
   `mt`-buckets. Benefits from the BNS port being done first because
   `tautomer_group_members` (used to seed the `in_tgroup` numbering
   refinement key) will itself be more accurate by then, reducing
   confounding between the two changes.
3. Re-run the full corpus after each phase (not just at the end) — both
   `pubchem_gate` and `inchi_gate` must be checked, plus `cargo test
   --release` in full (not just the InChI-specific tests) per the
   established practice, since `mobile_groups` and stereo code are called
   from multiple places and a subtle regression could surface anywhere.

For both phases: **build the new engine alongside the old one** (e.g.
`mobile_groups_v2` behind a temporary flag, or a standalone example/test
binary that diffs old-vs-new output across the full corpus) rather than
replacing in place immediately. This project's own history (I77/I78/I82,
three separate regressions from confident-but-wrong local heuristics) is a
direct argument for a differential-testing rollout over a flag-day swap,
even though the new engine is expected to be *more* correct in principle —
"more correct in principle" and "verified not to regress 18,502 already-passing
molecules" are different claims and both need checking before cutover.

## Effort estimate

This is a multi-week undertaking done carefully, not a multi-day one:

- BNS port: the flow/blossom engine itself is the hard, novel part —
  expect real time getting the capacitated-blossom contraction correct
  even in isolation from chemistry. Seeding logic is comparatively
  mechanical (can start from the existing `seed_groups` patterns).
- Canonicalization dual-run: comparatively more mechanical since it reuses
  existing branch-and-bound and `is_achiral` machinery — the main work is
  restructuring the phase separation and getting the lexicographic
  abs/inv comparison rule exactly right (subtle: it compares atom identity
  first, parity second, not the reverse).
- Both need fork-verified, full-suite-gated validation at every step per
  this project's established (and hard-won) practice — no narrow local
  heuristic in this codebase has survived first contact with the full
  corpus without at least one surprising regression.

## Open questions for whoever picks this up

- Should the BNS port also absorb `normalize.rs::neutralize`'s charge-budget
  logic (real InChI's "c-group"/salt-relocation machinery sits on the same
  network, per the research above) — or keep that separate for now, given
  `neutralize` has its own long, separately-validated history (I31-I84)?
  Leaning toward **keep separate** initially; the two subsystems are
  conceptually linked in real InChI but molrs's `neutralize` is not
  obviously broken the way `mobile_groups` is.
- Is `blossom.rs` (401 lines, the existing 0/1 matching implementation)
  worth keeping for anything after the BNS port lands, or is it fully
  superseded? Likely fully superseded — flag for deletion once the BNS
  port is validated, not before.
- Worth building a small synthetic flow-network test harness (independent
  of SMILES/molecules entirely) to validate the blossom-with-capacity
  primitive against known small cases before wiring in chemistry? Strongly
  recommended given how novel and error-prone this class of algorithm is.
