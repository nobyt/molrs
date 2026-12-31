"""Comprehensive test suite for the molrs Python interface."""

from __future__ import annotations

import math

import pytest

import molrs


# ---------------------------------------------------------------------------
# 1. Core Mol / Atom / Bond / Canonicalization / Fragments / Elements / Rings
# ---------------------------------------------------------------------------


def test_mol_basic_and_atoms_bonds():
    mol = molrs.Mol("CCO")
    assert mol.num_heavy_atoms == 3
    assert mol.num_atoms == 9  # 3 heavy + 6 explicit H
    assert len(mol) == 9
    assert mol.num_bonds == 8
    assert mol.total_charge == 0
    assert mol.formula() == "C2H6O"
    canon = mol.to_smiles()
    assert canon == molrs.Mol("OCC").to_smiles()
    assert molrs.Mol(canon).to_smiles() == canon
    assert str(mol) == canon
    assert canon in repr(mol)

    heavy = mol.heavy_atoms
    assert len(heavy) == 3
    assert [a.symbol for a in heavy] == ["C", "C", "O"]
    assert [a.atomic_num for a in heavy] == [6, 6, 8]
    assert [a.num_hs for a in heavy] == [3, 2, 1]
    assert [a.heavy_degree for a in heavy] == [1, 2, 1]
    assert [a.degree for a in heavy] == [4, 4, 2]
    assert all(not a.is_aromatic and not a.in_ring for a in heavy)

    assert mol.atom(2).symbol == "O"
    assert mol.bond_order(0, 1) == 1.0
    assert mol.bond_order(0, 2) == 0.0
    assert 1 in mol.neighbors(0)

    with pytest.raises(IndexError):
        mol.atom(999)
    with pytest.raises(IndexError):
        mol.bond(999)
    with pytest.raises(IndexError):
        mol.neighbors(999)


def test_aromaticity_rings_and_kekule():
    benzene = molrs.from_smiles("C1=CC=CC=C1")
    assert benzene.num_heavy_atoms == 6
    assert all(a.is_aromatic and a.in_ring for a in benzene.heavy_atoms)
    assert len(benzene.rings) == 1
    assert len(benzene.rings[0]) == 6
    arom_bonds = [b for b in benzene.bonds if b.is_aromatic]
    assert len(arom_bonds) == 6
    assert all(b.bond_order == 1.5 for b in arom_bonds)
    kekule_orders = sorted(b.kekule_bond_order for b in arom_bonds)
    assert kekule_orders == [1.0, 1.0, 1.0, 2.0, 2.0, 2.0]


def test_stereo_and_isotopes():
    ala = molrs.Mol("C[C@H](N)C(=O)O")
    chiral = [a for a in ala.heavy_atoms if a.chiral_tag is not None]
    assert len(chiral) == 1
    assert chiral[0].chiral_tag in ("R", "S")

    butene = molrs.Mol("C/C=C/C")
    dbl = [b for b in butene.bonds if b.bond_order == 2.0]
    assert len(dbl) == 1
    assert dbl[0].stereo == "E"

    labeled = molrs.Mol("[13CH3]CO")
    assert labeled.atom(0).isotope == 13
    assert labeled.atom(1).isotope is None


def test_canonical_smiles_and_fragments():
    assert molrs.canonical_smiles("OCC") == molrs.canonical_smiles("CCO")
    mol = molrs.Mol("OCC.c1ccccc1")
    smi, order = mol.to_smiles_with_order()
    assert "." in smi
    assert len(order) == mol.num_heavy_atoms

    frags = mol.fragments()
    assert len(frags) == 2
    frag_smis = sorted(mol.fragment_smiles(f) for f in frags)
    assert frag_smis == sorted([molrs.canonical_smiles("CCO"), molrs.canonical_smiles("c1ccccc1")])


def test_invalid_smiles_raises():
    with pytest.raises(molrs.InvalidSmilesError):
        molrs.Mol("not_a_smiles!!!")
    with pytest.raises(molrs.MolrsError):
        molrs.from_smiles("C1CC")


def test_elements_and_sssr():
    assert molrs.atomic_number("C") == 6
    assert molrs.atomic_number("Fe") == 26
    assert molrs.atomic_number("Qq") is None
    assert molrs.element_symbol(6) == "C"
    assert molrs.element_symbol(0) is None
    assert molrs.covalent_radius(6) > 0.5

    # Naphthalene skeleton (10 atoms, 11 bonds) -> two 6-membered rings
    bonds = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (4, 6), (6, 7), (7, 8), (8, 9), (9, 5),
    ]
    rings = molrs.symmetrized_sssr(10, bonds)
    assert len(rings) == 2
    assert all(len(r) == 6 for r in rings)


# ---------------------------------------------------------------------------
# 2. InChI & InChIKey
# ---------------------------------------------------------------------------


def test_inchi_and_inchi_key():
    ethanol = molrs.Mol("CCO")
    inchi = ethanol.to_inchi()
    assert inchi == "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    key = ethanol.to_inchi_key()
    assert key == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"

    assert molrs.to_inchi("CCO") == inchi
    assert molrs.to_inchi_key("OCC") == key
    assert molrs.inchi_key_from_inchi(inchi) == key
    assert molrs.formula("CC(=O)O") == "C2H4O2"


# ---------------------------------------------------------------------------
# 3. SMARTS & Substructure Matching
# ---------------------------------------------------------------------------


def test_smarts_and_substructure():
    phenol = molrs.Mol("Oc1ccccc1")
    pat = molrs.Smarts("c[OX2H]")
    assert pat.pattern == "c[OX2H]"
    assert pat.num_atoms == 2
    assert pat.num_bonds == 1
    assert pat.has_match(phenol)
    matches = pat.matches(phenol)
    assert len(matches) == 1
    assert len(matches[0]) == 2

    # Precomputed MolView
    view = phenol.mol_view()
    assert view.num_atoms == phenol.num_atoms
    assert view.has_match(pat)
    assert view.matches("c[OX2H]") == matches
    assert pat.has_match(view)
    assert pat.matches("Oc1ccccc1") == matches

    # Mol-based substructure matching
    ring_query = molrs.Mol("c1ccccc1")
    assert phenol.has_substruct_match(ring_query)
    assert len(phenol.get_substruct_matches(ring_query)) == 12  # D6 symmetry
    assert phenol.has_substruct_match("c[OX2H]")

    # Stereo SMARTS matching
    l_ala = molrs.Mol("C[C@H](N)C(=O)O")
    d_ala = molrs.Mol("C[C@@H](N)C(=O)O")
    q_stereo = molrs.parse_smarts("C[C@H](N)C(=O)O")
    assert q_stereo.has_match(l_ala, stereo=True)
    assert not q_stereo.has_match(d_ala, stereo=True)
    assert q_stereo.has_match(d_ala, stereo=False)

    # Smallest ring size option
    pat_r6 = molrs.Smarts("[r6]").with_smallest_ring_sizes()
    assert pat_r6.has_match("c1ccccc1")

    with pytest.raises(molrs.InvalidSmilesError):
        molrs.Smarts("[invalid")


# ---------------------------------------------------------------------------
# 4. 2D Layout & Depiction (SVG, PNG, MOL, Jupyter _repr_svg_)
# ---------------------------------------------------------------------------


def test_depict_2d_svg_png_mol():
    aspirin = molrs.Mol("CC(=O)Oc1ccccc1C(=O)O")
    coords = aspirin.compute_2d_coords(seed=42)
    assert len(coords) == aspirin.num_atoms
    assert len(coords.positions) == aspirin.num_atoms
    assert len(coords.hidden) == aspirin.num_atoms
    assert len(coords.wedges) == aspirin.num_bonds

    svg = aspirin.to_svg(style="acs_1996", coords=coords)
    assert "<svg" in svg and "</svg>" in svg
    assert aspirin._repr_svg_().startswith("<svg")

    png = aspirin.to_png(style=molrs.Style.nature(), dpi=96.0, coords=coords)
    assert isinstance(png, bytes)
    assert png[:8] == b"\x89PNG\r\n\x1a\n"

    molblock = aspirin.to_mol_block_2d("aspirin", coords=coords)
    assert molblock.startswith("aspirin\n")
    assert "V2000" in molblock
    assert "M  END" in molblock

    # Coords2D direct methods
    assert coords.to_svg(aspirin, style="rsc").startswith("<svg")
    assert coords.to_png(aspirin, dpi=72.0)[:8] == b"\x89PNG\r\n\x1a\n"
    assert "V2000" in coords.to_mol_block(aspirin, "aspirin")
    assert coords.verify_stereo(aspirin) == []

    # Top-level convenience functions
    assert molrs.depict_svg("c1ccccc1", style="wiley").startswith("<svg")
    assert molrs.depict_png("c1ccccc1", dpi=72.0)[:8] == b"\x89PNG\r\n\x1a\n"

    # Style customization & presets
    style = molrs.Style(bond_length_pt=16.0, line_width_pt=0.8)
    assert style.bond_length_pt == 16.0
    style.font_size_pt = 12.0
    assert style.font_size_pt == 12.0
    assert molrs.Style.from_name("acs") == molrs.Style.acs_1996()
    with pytest.raises(ValueError):
        molrs.Style.from_name("unknown_journal")


def test_depict_2d_chiral_wedges():
    ala = molrs.Mol("C[C@H](N)C(=O)O")
    coords = ala.compute_2d_coords()
    assert ala.verify_stereo_2d(coords) == []
    wedges = [w for w in coords.wedges if w is not None]
    assert len(wedges) >= 1
    assert wedges[0].direction in ("up", "down")


# ---------------------------------------------------------------------------
# 5. 3D Conformer, Kabsch Superposition, XYZ & Bond Perception
# ---------------------------------------------------------------------------


def test_3d_conformer_and_kabsch():
    ala = molrs.Mol("C[C@H](N)C(=O)O")
    conf1 = ala.embed(seed=12345)
    conf2 = ala.embed(seed=12345)
    assert len(conf1) == ala.num_atoms
    assert conf1.num_atoms == ala.num_atoms
    assert ala.verify_stereo_3d(conf1)
    assert conf1.verify_stereo(ala)
    # Deterministic seed -> identical coordinates -> RMSD ~ 0
    assert conf1.rmsd(conf2) < 1e-9

    block = ala.to_mol_block_3d("L-alanine", conformer=conf1)
    assert block.startswith("L-alanine\n")
    assert "V2000" in block
    assert "M  END" in block

    rest = ala.uff_bond_rest_lengths()
    assert rest is not None
    assert len(rest) == ala.num_bonds

    # Kabsch superposition on translated coordinates
    shifted = [(x + 5.0, y - 3.0, z + 2.0) for x, y, z in conf1.coords]
    sup = molrs.kabsch(conf1.coords, shifted)
    assert sup.rmsd < 1e-9
    assert molrs.kabsch_rmsd(conf1.coords, shifted) < 1e-9
    aligned = sup.apply(conf1.coords)
    for (ax, ay, az), (sx, sy, sz) in zip(aligned, shifted):
        assert math.isclose(ax, sx, abs_tol=1e-6)
        assert math.isclose(ay, sy, abs_tol=1e-6)
        assert math.isclose(az, sz, abs_tol=1e-6)

    # Top-level convenience
    conf3 = molrs.embed_3d("CCO", seed=7)
    assert len(conf3) == 9


def test_xyz_perceive_and_roundtrip():
    mol = molrs.Mol("CC(=O)[O-]")
    conf = mol.embed(seed=1)
    xyz = mol.to_xyz(conformer=conf)
    assert len(xyz) == mol.num_atoms
    assert xyz.charge == -1
    assert xyz.atoms[:4] == [6, 6, 8, 8]
    assert xyz.symbols[:4] == ["C", "C", "O", "O"]

    text = xyz.to_xyz_string()
    assert text.startswith("7\ncharge=-1\n")
    parsed = molrs.parse_xyz(text)
    assert parsed.atoms == xyz.atoms
    assert parsed.charge == -1

    perceived = parsed.perceive()
    assert molrs.to_inchi_key(perceived.smiles) == mol.to_inchi_key()
    rebuilt = molrs.Mol.from_xyz(text)
    assert rebuilt.to_inchi_key() == mol.to_inchi_key()

    # Construct Xyz directly from symbols and coords
    water = molrs.Xyz(
        ["O", "H", "H"],
        [(0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)],
        charge=0,
    )
    assert water.perceive().to_mol().formula() == "H2O"

    # Full roundtrip
    rt = molrs.roundtrip_xyz("C[C@H](N)C(=O)[O-]", seed=42)
    assert rt.agreement in ("exact", "resonance")
    assert "charge=-1" in rt.xyz

    with pytest.raises(molrs.XyzError):
        molrs.parse_xyz("not valid xyz")


# ---------------------------------------------------------------------------
# 6. Topological Indices (1,570 descriptors across 11 families)
# ---------------------------------------------------------------------------


def test_topological_indices():
    isobutane = molrs.Mol("CC(C)C")
    assert isobutane.topological_index("WPath") == 9.0
    assert molrs.topological_index("CC(C)C", "WPath") == 9.0
    assert isobutane.topological_index("NonExistentIndex") is None

    all_desc = isobutane.topological_indices()
    assert len(all_desc) > 1500
    assert all_desc["WPath"] == 9.0

    deg_only = isobutane.topological_indices(families=["degree", "distance"])
    assert 0 < len(deg_only) < len(all_desc)
    assert deg_only["WPath"] == 9.0

    detailed = molrs.topological_indices_detailed("CC(C)C", families=["distance"])
    assert any(name == "WPath" and fam == "distance" and val == 9.0 for name, fam, val in detailed)

    assert len(molrs.TOPOLOGICAL_FAMILIES) == 11
    with pytest.raises(ValueError):
        isobutane.topological_indices(families=["invalid_family"])


# ---------------------------------------------------------------------------
# 7. Graph Editing (editing feature)
# ---------------------------------------------------------------------------


def test_graph_editing():
    ethane = molrs.Mol("CC")
    snapshot = ethane.copy()  # copy-on-write must remain unmodified

    # Add O bonded to C1 -> ethanol
    new_idx, remap = ethane.add_atom("O", 0, (1, 1.0))
    assert new_idx == 2
    assert len(remap) >= 2
    assert ethane.to_smiles() == molrs.canonical_smiles("CCO")
    assert ethane.to_inchi_key() == molrs.to_inchi_key("CCO")
    assert snapshot.to_smiles() == molrs.canonical_smiles("CC")

    # Change C-O to C=O -> acetaldehyde
    ethane.set_bond_order(1, 2, 2.0)
    assert ethane.to_smiles() == molrs.canonical_smiles("CC=O")

    # Build cyclopropane from propane
    propane = molrs.Mol("CCC")
    propane.add_bond(0, 2, 1.0)
    assert propane.to_smiles() == molrs.canonical_smiles("C1CC1")
    assert len(propane.rings) == 1

    # Remove bond -> back to propane
    propane.remove_bond(0, 2)
    assert propane.to_smiles() == molrs.canonical_smiles("CCC")

    # Set formal charge
    ammonia = molrs.Mol("N")
    ammonia.set_formal_charge(0, 1)
    assert ammonia.total_charge == 1
    assert ammonia.atom(0).num_hs == 4

    # Remove atom
    ethanol = molrs.Mol("CCO")
    ethanol.remove_atom(2)
    assert ethanol.to_smiles() == molrs.canonical_smiles("CC")

    # Invalid edit errors
    with pytest.raises(molrs.EditError):
        ethanol.set_bond_order(0, 1, 1.5)
    with pytest.raises(molrs.EditError):
        ethanol.remove_atom(99)


# ---------------------------------------------------------------------------
# 8. CXSMILES, CXSMARTS, Reactions, and Markush
# ---------------------------------------------------------------------------


def test_cxsmiles_parse_and_expand():
    cx = molrs.CxSmiles("*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,m:1:4.5.6.7.8.9|")
    assert cx.atom_label(0) == "R3"
    assert cx.atom_label(1) is None
    assert cx.has_extension
    assert cx.multicenters == [(1, [4, 5, 6, 7, 8, 9])]
    assert not cx.is_reaction

    # Lenient parsing normalizes malformed input
    lenient = molrs.parse_cxsmiles("*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,,,m:1:4.5.6.7.8.9", lenient=True)
    assert "|$R3;;;;;;;;;$,m:1:4.5.6.7.8.9|" in lenient.to_cxsmiles()

    # Expand position variation
    var = molrs.CxSmiles("CC1=CN=CC=C1.*Cl |m:7:1.2.3.4.5.6|")
    expanded = var.expand()
    assert len(expanded) == 4  # 4 substitutable ring positions on 2-methylpyridine
    smis = {molrs.canonical_smiles(x.to_mol()) for x in expanded}
    assert len(smis) == 4


def test_cxsmarts_and_reaction_run():
    rxn = molrs.CxSmarts("[C:1][OH:2]>>[C:1][NH2:2]")
    assert rxn.is_reaction
    products = rxn.run(["CCO"])
    assert len(products) == 1
    assert len(products[0]) == 1
    assert products[0][0].to_mol().to_smiles() == molrs.canonical_smiles("CCN")
    assert products[0][0].to_mol().to_inchi_key() == molrs.to_inchi_key("CCN")

    # Batch matching via match_all + CxTarget
    q = molrs.parse_cxsmarts("c[OX2H]")
    t1 = molrs.CxTarget("Oc1ccccc1")
    t2 = molrs.CxTarget("c1ccccc1")
    assert q.has_match(t1)
    assert not q.has_match(t2)
    batch = q.match_all([t1, t2, "Cc1ccc(O)cc1"])
    assert len(batch) == 3
    assert len(batch[0]) == 1
    assert len(batch[1]) == 0
    assert len(batch[2]) == 1


def test_markush_matching():
    mk = molrs.Markush(
        "*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|",
        definitions={"R1": ["*OC", "*O"], "R2": ["F", "Cl"]},
    )
    assert mk.structures >= 1

    target_hit = molrs.MarkushTarget("COc1ccc(Cl)cc1")
    assert mk.is_match(target_hit)
    matches = mk.matches(target_hit)
    assert len(matches) >= 1

    assigns = matches[0].assignments()
    assert assigns["R1"] == ["*OC"]
    assert assigns["R2"] == ["*Cl"]

    # Non-matching compound (Br not in R2)
    assert not mk.is_match("COc1ccc(Br)cc1")


def test_markush_descriptions():
    fig = "*c1ccc(*)cc1 |$R1;;;;;R2;;$|"
    words = {"R1": "C1-6アルコキシ", "R2": ["halogen", "linear C1-4 alkyl"]}
    for mk in (
        molrs.Markush(fig, descriptions=words),
        molrs.CxSmiles(fig).markush(descriptions=words),
    ):
        assert mk.matches("COc1ccc(Cl)cc1")[0].assignments() == {"R1": ["*OC"], "R2": ["*Cl"]}
        assert mk.is_match("COc1ccc(CCC)cc1")
        assert not mk.is_match("COc1ccc(C(C)C)cc1")
    linker = molrs.Markush(
        "c1ccccc1*c1ccccc1 |$;;;;;;X;;;;;;$|", descriptions={"X": "O, S or N-C1-4 alkyl"}
    )
    assert linker.is_match("c1ccccc1N(CC)c1ccccc1")
    assert not linker.is_match("c1ccccc1Nc1ccccc1")
    # The left end of a directed linker goes to the neighbour written first
    ester = "CC*c1ccccc1 |$;;X;;;;;;$|"
    words = {"X": "-O-CO-"}
    assert molrs.Markush(ester, descriptions=words).is_match("CCOC(=O)c1ccccc1")
    assert not molrs.Markush(ester, descriptions=words).is_match("CCC(=O)Oc1ccccc1")
    either = molrs.Markush(ester, descriptions=words, either_direction=True)
    assert either.is_match("CCC(=O)Oc1ccccc1")
    ranged = molrs.Markush(ester, descriptions={"X": "-(CH2)1-3-O-"})
    assert ranged.is_match("CCCCOc1ccccc1")
    assert not ranged.is_match("CCOc1ccccc1")
    with pytest.raises(molrs.UnsupportedError, match="heteroalkyl"):
        molrs.Markush(fig, descriptions={"R1": "heteroalkyl"})


def test_dative_bonds():
    bond = molrs.Mol("N->[Fe]").bonds[0]
    assert bond.dative and bond.begin_idx == 0
    assert "dative=True" in repr(bond)
    assert not molrs.Mol("CC").bonds[0].dative
    mk = molrs.Markush("*N->[Fe] |$R;;$|", descriptions={"R": "methyl"})
    as_c = "CN[Fe] |C:1.1|"
    for target in ("CN->[Fe]", as_c, molrs.CxSmiles(as_c), molrs.MarkushTarget(as_c)):
        assert mk.is_match(target)
    assert not mk.is_match("CN[Fe]")

    # Haptic complexes: every ring carbon donates to the metal
    arene = "Cl[Ru]*.C1=CC=CC=C1 |m:2:3.4.5.6.7.8,C:2.1|"
    haptic = molrs.Markush(arene)
    for target in (arene, molrs.CxSmiles(arene), molrs.MarkushTarget(arene)):
        assert haptic.is_match(target)
    assert not haptic.is_match("Cl[Ru].C1=CC=CC=C1")


def test_cxsmiles_reaction_and_graph_labels():
    rxn = molrs.CxSmiles("CC.O>>CCO |f:0.1|")
    assert rxn.is_reaction
    assert rxn.reaction_ranges == ((0, 3), (3, 3), (3, 6))

    labeled = molrs.CxSmiles("*C |$R1;$|")
    mol = labeled.to_mol()
    glabels = labeled.graph_labels(mol)
    assert glabels[0] == "R1"
    assert glabels[1] is None


def test_exception_hierarchy_and_constants():
    for exc in (
        molrs.InvalidSmilesError,
        molrs.UnsupportedError,
        molrs.InchiError,
        molrs.DepictError,
        molrs.EmbedError,
        molrs.XyzError,
        molrs.PerceiveError,
        molrs.EditError,
    ):
        assert issubclass(exc, molrs.MolrsError)
    assert isinstance(molrs.TOPOLOGICAL_FAMILIES, tuple)
    assert len(molrs.TOPOLOGICAL_FAMILIES) == 11
    assert isinstance(molrs.__version__, str)


def test_security_input_validation():
    # Invalid Style values must raise ValueError instead of hanging/panicking
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            molrs.Style(hash_spacing_pt=bad)
        with pytest.raises(ValueError):
            molrs.Style(bond_length_pt=bad)
    s = molrs.Style()
    with pytest.raises(ValueError):
        s.hash_spacing_pt = 0.0
    with pytest.raises(ValueError):
        s.margin_width_pt = -1.0
    s.margin_width_pt = 0.0

    # Coords2D mismatch (both atom count mismatch AND same-atom-count bond-count mismatch)
    m_small = molrs.Mol("C")
    m_large = molrs.Mol("c1ccccc1")
    c_small = m_small.compute_2d_coords()
    with pytest.raises(molrs.DepictError):
        m_large.to_svg(coords=c_small)
    with pytest.raises(molrs.DepictError):
        m_large.to_png(coords=c_small)
    with pytest.raises(molrs.DepictError):
        m_large.to_mol_block_2d(coords=c_small)

    # C#CC#CC#C (8 atoms, 7 bonds) vs C12C3C1C23 (8 atoms, 10 bonds)
    m_chain = molrs.Mol("C#CC#CC#C")
    m_cage = molrs.Mol("C12C3C1C23")
    assert m_chain.num_atoms == m_cage.num_atoms
    assert m_chain.num_bonds != m_cage.num_bonds
    c_chain = m_chain.compute_2d_coords()
    with pytest.raises(molrs.DepictError):
        m_cage.to_svg(coords=c_chain)
    with pytest.raises(molrs.DepictError):
        c_chain.to_svg(m_cage)

    # Non-finite coordinates must raise ValueError instead of panicking in Rust
    for bad in (float("nan"), float("inf"), float("-inf")):
        with pytest.raises(ValueError):
            molrs.Conformer([(bad, 0.0, 0.0)])
        with pytest.raises(ValueError):
            molrs.Xyz(["C"], [(bad, 0.0, 0.0)])
        with pytest.raises(ValueError):
            molrs.kabsch([(bad, 0.0, 0.0)], [(0.0, 0.0, 0.0)])
        with pytest.raises(ValueError):
            molrs.kabsch_rmsd([(0.0, 0.0, 0.0)], [(bad, 0.0, 0.0)])


