//! 多環化合物の 2D レイアウト。SMILES は PubChem のもの。

use molrs::depict::{compute_coords_2d, verify_stereo_2d, Coords2D, LayoutParams, Point2};
use molrs::graph::{build_molecule_graph, MoleculeGraph};

fn layout(name: &str, smiles: &str) -> (MoleculeGraph, Coords2D) {
    let g = build_molecule_graph(smiles).unwrap_or_else(|e| panic!("{name}: {e}"));
    let c =
        compute_coords_2d(&g, &LayoutParams::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
    (g, c)
}

fn visible_bonds(g: &MoleculeGraph, c: &Coords2D) -> Vec<(usize, usize)> {
    g.bonds
        .iter()
        .map(|b| (b.begin_idx, b.end_idx))
        .filter(|&(i, j)| !c.hidden[i] && !c.hidden[j])
        .collect()
}

fn crossings(g: &MoleculeGraph, c: &Coords2D) -> usize {
    let side = |a: Point2, b: Point2, p: Point2| (b - a).cross(p - a);
    let bonds = visible_bonds(g, c);
    let mut n = 0;
    for (k, &(i, j)) in bonds.iter().enumerate() {
        for &(x, y) in &bonds[k + 1..] {
            let (a, b, p, q) = (c.pos[i], c.pos[j], c.pos[x], c.pos[y]);
            if i != x
                && i != y
                && j != x
                && j != y
                && side(a, b, p) * side(a, b, q) < -1e-9
                && side(p, q, a) * side(p, q, b) < -1e-9
            {
                n += 1;
            }
        }
    }
    n
}

/// 六員環だけのペリ縮合系は、全ての環が正六角形になる。
#[test]
fn peri_fused_benzenoids_are_regular_hexagons() {
    for (name, smiles) in [
        ("pyrene", "C1=CC2=C3C(=C1)C=CC4=CC=CC(=C43)C=C2"),
        ("perylene", "C1=CC2=C3C(=C1)C4=CC=CC5=C4C(=CC=C5)C3=CC=C2"),
        (
            "coronene",
            "C1=CC2=C3C4=C1C=CC5=C4C6=C(C=C5)C=CC7=C6C3=C(C=C2)C=C7",
        ),
    ] {
        let (g, c) = layout(name, smiles);
        for ring in g.ring_atom_sets.iter() {
            assert_eq!(ring.len(), 6, "{name}");
            let center = ring.iter().fold(Point2::ZERO, |s, &a| s + c.pos[a]) / 6.0;
            for (k, &a) in ring.iter().enumerate() {
                let next = ring[(k + 1) % 6];
                assert!((c.pos[a].distance(center) - 1.0).abs() < 1e-6, "{name}");
                assert!(
                    (c.pos[a].distance(c.pos[next]) - 1.0).abs() < 1e-6,
                    "{name}"
                );
            }
        }
        assert_eq!(crossings(&g, &c), 0, "{name}");
    }
}

/// 五員環を含む縮合系と大環状色素も、交差が無く結合長がほぼ揃う。
#[test]
fn fused_systems_without_crossings() {
    for (name, smiles) in [
        ("fluoranthene", "C1=CC=C2C(=C1)C3=CC=CC4=C3C2=CC=C4"),
        ("acenaphthylene", "C1=CC2=C3C(=C1)C=CC3=CC=C2"),
        (
            "porphine",
            "C1=CC2=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=N5)C=C1N2",
        ),
    ] {
        let (g, c) = layout(name, smiles);
        assert_eq!(crossings(&g, &c), 0, "{name}");
        for (i, j) in visible_bonds(&g, &c) {
            let d = c.pos[i].distance(c.pos[j]);
            assert!((d - 1.0).abs() < 0.1, "{name}: bond {i}-{j} length {d}");
        }
    }
}

/// 以前は描けなかった、または立体が変わっていた分子。
#[test]
fn bridged_and_macrocyclic_stereo() {
    for (name, smiles) in [
        (
            "morphine",
            "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O",
        ),
        ("triptycene", "C1=CC=C2C3C4=CC=CC=C4C(C2=C1)C5=CC=CC=C35"),
        (
            "quinine",
            "COC1=CC2=C(C=CN=C2C=C1)[C@H]([C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)O",
        ),
        (
            "artemisinin",
            "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C",
        ),
        (
            "tetrodotoxin",
            "C([C@@]1([C@H]2[C@@H]3[C@H](N=C(N[C@@]34[C@@H]([C@@H]1O[C@]([C@H]4O)(O2)O)O)N)O)O)O",
        ),
        (
            "sirolimus",
            "C[C@@H]1CC[C@H]2C[C@@H](/C(=C/C=C/C=C/[C@H](C[C@H](C(=O)[C@@H]([C@@H](/C(=C/[C@H](C(=O)C[C@H](OC(=O)[C@@H]3CCCCN3C(=O)C(=O)[C@@]1(O2)O)[C@H](C)C[C@@H]4CC[C@H]([C@@H](C4)OC)O)C)/C)O)OC)C)C)/C)OC",
        ),
    ] {
        let (g, c) = layout(name, smiles);
        let failures = verify_stereo_2d(&g, &c);
        assert!(failures.is_empty(), "{name}: {failures:?}");
    }
}
