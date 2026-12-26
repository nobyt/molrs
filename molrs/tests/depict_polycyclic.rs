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

const C60: &str = "C12=C3C4=C5C6=C1C7=C8C9=C1C%10=C%11C(=C29)C3=C2C3=C4C4=C5C5=C9C6=C7C6=C7C8=C1C1=C8C%10=C%10C%11=C2C2=C3C3=C4C4=C5C5=C%11C%12=C(C6=C95)C7=C1C1=C%12C5=C%11C4=C3C3=C5C(=C81)C%10=C23";

/// 投影図で描いた原子 (奥行きを持つ原子) の数。
fn projected(c: &Coords2D) -> usize {
    c.depth.iter().flatten().count()
}

/// 慣用の投影図があるかご型骨格は、置換体や縮環体でもその図で描く
/// (IUPAC 2008 GR-3.3.4, GR-4.2.6)。
#[test]
fn cages_are_drawn_in_perspective() {
    for (name, smiles, atoms) in [
        ("norbornene", "C1CC2CC1C=C2", 7),
        ("camphor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", 7),
        ("dicyclopentadiene", "C1C=CC2C1C3CC2C=C3", 7),
        ("adamantane", "C1C2CC3CC1CC(C2)C3", 10),
        ("memantine", "CC12CC3CC(C1)(CC(C3)(C2)N)C", 10),
        (
            "saxagliptin",
            "C1[C@@H]2C[C@@H]2N([C@@H]1C#N)C(=O)[C@H](C34CC5CC(C3)CC(C5)(C4)O)N",
            10,
        ),
        ("diamantane", "C1C2CC3C4CC5CC(C14)C(C2)C3C5", 14),
        ("cubane", "C12C3C4C1C5C4C3C25", 8),
        (
            "cubane-1,4-dicarboxylic acid",
            "C12(C3C4C1C5C2(C3C45)C(=O)O)C(=O)O",
            8,
        ),
        (
            "triptycene",
            "C1=CC=C2C3C4=CC=CC=C4C(C2=C1)C5=CC=CC=C35",
            20,
        ),
        (
            "dodecahedrane",
            "C12C3C4C5C1C6C7C2C8C3C9C4C1C5C6C2C7C8C9C12",
            20,
        ),
        ("C60", C60, 60),
    ] {
        let (g, c) = layout(name, smiles);
        assert_eq!(projected(&c), atoms, "{name}");
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{name}");
    }
}

/// 遠近をつけない橋かけ環は、六員環を正六角形に保ち、橋を内側に描く。
#[test]
fn flat_bridged_rings_keep_a_regular_hexagon() {
    for (name, smiles) in [
        ("quinuclidine", "C1CN2CCC1CC2"),
        ("benzonorbornadiene", "C1C2C=CC1C1=CC=CC=C21"),
    ] {
        let (g, c) = layout(name, smiles);
        assert_eq!(projected(&c), 0, "{name}");
        assert_eq!(crossings(&g, &c), 0, "{name}");
        let unit = visible_bonds(&g, &c)
            .iter()
            .filter(|&&(i, j)| (c.pos[i].distance(c.pos[j]) - 1.0).abs() < 1e-6)
            .count();
        assert!(unit >= 6, "{name}: only {unit} bonds have unit length");
    }
}

/// 投影図の遠近とくさびが食い違わない: ノルボルナンのエキソ体とエンド体は、
/// 置換基がそれぞれ C7 の側とその反対側に出る。
#[test]
fn exo_and_endo_norborneol() {
    for (smiles, exo) in [
        ("C1C[C@@H]2C[C@H]1C[C@H]2O", true),
        ("C1C[C@@H]2C[C@H]1C[C@@H]2O", false),
    ] {
        let (g, c) = layout(smiles, smiles);
        let (carbon, oxygen) = (6, 7);
        assert_eq!(g.atoms[oxygen].symbol, "O");
        let down = c.pos[carbon].y - c.pos[oxygen].y;
        assert_eq!(down < 0.5, exo, "{smiles}: down = {down}");
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{smiles}");
    }
}

/// 奥の結合は、手前の結合と交わるところで切って描く。
#[test]
fn rear_bonds_are_broken_at_crossings() {
    let (g, c) = layout("cubane", "C12C3C4C1C5C4C3C25");
    assert_eq!(crossings(&g, &c), 2);
    let svg = molrs::depict::to_svg(&g, &c, &molrs::depict::Style::acs_1996());
    assert_eq!(svg.matches("<line ").count(), 12 + 2);
}

/// 9 員環以上は内向きの頂点を持つ形で描き、環内の E/Z も守る (GR-3.3.2)。
#[test]
fn large_rings_are_puckered() {
    for (name, smiles, puckered) in [
        ("cyclodecane", "C1CCCCCCCCC1", true),
        ("cyclotridecanone", "O=C1CCCCCCCCCCCC1", true),
        ("18-crown-6", "C1COCCOCCOCCOCCOCCO1", true),
        ("(E)-cyclooctene", "C1CCC/C=C/CC1", true),
        ("cyclooctane", "C1CCCCCCC1", false),
    ] {
        let (g, c) = layout(name, smiles);
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{name}");
        assert_eq!(crossings(&g, &c), 0, "{name}");
        let ring = &g.ring_atom_sets[0];
        let n = ring.len();
        let left = (0..n)
            .filter(|&k| {
                let p = |j: usize| c.pos[ring[(k + j) % n]];
                (p(1) - p(0)).cross(p(2) - p(1)) > 0.0
            })
            .count();
        assert_eq!(left != 0 && left != n, puckered, "{name}");
    }
}

/// ステロイドは A 環が左下、D 環が右上 (GR-3.4)。
#[test]
fn steroids_have_the_customary_orientation() {
    for (name, smiles) in [
        (
            "testosterone",
            "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C",
        ),
        (
            "cholesterol",
            "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
        ),
    ] {
        let (g, c) = layout(name, smiles);
        let center =
            |r: &Vec<usize>| r.iter().fold(Point2::ZERO, |s, &a| s + c.pos[a]) / r.len() as f64;
        let d = center(g.ring_atom_sets.iter().find(|r| r.len() == 5).unwrap());
        for r in g.ring_atom_sets.iter().filter(|r| r.len() == 6) {
            let p = center(r);
            assert!(p.x < d.x && p.y < d.y + 0.01, "{name}");
        }
    }
}

/// 4 本の結合の配り方 (GR-4.1.3)。
#[test]
fn four_bonds_around_an_atom() {
    let angles = |name: &str, smiles: &str, symbol: &str| -> Vec<i64> {
        let (g, c) = layout(name, smiles);
        let bonds = visible_bonds(&g, &c);
        let near = |v: usize| -> Vec<usize> {
            bonds
                .iter()
                .filter_map(|&(i, j)| (i == v).then_some(j).or((j == v).then_some(i)))
                .collect()
        };
        let v = (0..g.atoms.len())
            .find(|&v| g.atoms[v].symbol == symbol && near(v).len() == 4)
            .unwrap();
        let mut a: Vec<f64> = near(v)
            .iter()
            .map(|&x| (c.pos[x] - c.pos[v]).angle().to_degrees().rem_euclid(360.0))
            .collect();
        a.sort_by(f64::total_cmp);
        let mut gaps: Vec<i64> = (0..4)
            .map(|k| (a[(k + 1) % 4] - a[k]).rem_euclid(360.0).round() as i64)
            .collect();
        gaps.sort_unstable();
        gaps
    };
    assert_eq!(
        angles("t-butylbenzene", "CC(C)(C)c1ccccc1", "C"),
        [60, 60, 120, 120]
    );
    assert_eq!(
        angles("3,3-dimethylhexane", "CCCC(C)(C)CC", "C"),
        [60, 90, 90, 120]
    );
    assert_eq!(
        angles("tosic acid", "Cc1ccc(cc1)S(=O)(=O)O", "S"),
        [90, 90, 90, 90]
    );
    assert_eq!(
        angles("carbon tetrachloride", "ClC(Cl)(Cl)Cl", "C"),
        [90, 90, 90, 90]
    );
}

/// フラーレンの輪郭は、くぼみのない滑らかな線でつながる (C70 の赤道など)。
#[test]
fn fullerene_outlines_are_convex() {
    const C70: &str = "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c%12c%13c%14c%15c%16c%17c%14c%14c%18c%13c%11c1c1c5c%10c5c(c%14c%10c%17c%11c%13c%16c%14c%16c%15c%12c%12c%16c(c2c7c%126)c2c8c3c(c%13c%142)c2c9c4c5c%10c%112)c%181";
    for (name, smiles) in [("C60", C60), ("C70", C70)] {
        let (g, c) = layout(name, smiles);
        let p = &c.pos;
        let side = |a: usize, b: usize, x: usize| {
            let (u, v) = (p[b] - p[a], p[x] - p[a]);
            (u.x * v.y - u.y * v.x) / u.norm()
        };
        // 全原子が片側にある 2 点の間は、ほぼ一直線の結合でつながっている
        let mut edges = 0;
        for a in 0..p.len() {
            for b in (0..p.len()).filter(|&b| b != a) {
                if !(0..p.len()).all(|x| side(a, b, x) > -1e-6) {
                    continue;
                }
                edges += 1;
                let mut reached = vec![a];
                let mut k = 0;
                while k < reached.len() {
                    for &x in &g.adjacency[reached[k]] {
                        if side(a, b, x) < 0.03 && !reached.contains(&x) {
                            reached.push(x);
                        }
                    }
                    k += 1;
                }
                assert!(reached.contains(&b), "{name}: outline breaks at {a}-{b}");
            }
        }
        assert!(edges >= 10, "{name}: {edges}");
    }
}

/// 混み合った分子でも、E/Z を読めないほど角度を開かない (PubChem の実例)。
#[test]
fn crowded_double_bonds_stay_readable() {
    for smiles in [
        "CO[C@@H]1C(C([C@H](C(O1)/C=C\\[C@H]2C(C([C@H](C(O2)C[P+](C3=CC=CC=C3)(C4=CC=CC=C4)C5=CC=CC=C5)OCC6=CC=CC=C6)OCC7=CC=CC=C7)OCC8=CC=CC=C8)OCC9=CC=CC=C9)OCC1=CC=CC=C1)OCC1=CC=CC=C1",
        "COC1=CC=C(C=C1)C(=O)CSC2=CC=CC(=C2)NC(=O)/C(=C/C3=C(C=C(C=C3)OC)OC)/NC(=O)C4=CC=CC=C4",
        "CC/C(=N\\N1C(=CC(=C(C1=O)[N+]#[C-])C(F)(F)F)C2=CC=CC=C2)/C",
    ] {
        let (g, c) = layout(smiles, smiles);
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{smiles}");
    }
}

/// 隣り合う環の C=O や、橋の原子の置換基が重ならない。
#[test]
fn neighbouring_groups_do_not_coincide() {
    for (name, smiles) in [
        ("spiro diketone", "CN1CCC(=C)C2(C1=O)CCCCC2=O"),
        ("bispidinone", "COCCCN1CC2CNCC(C1)C2=O"),
        (
            "granisetron",
            "CN1[C@@H]2CCC[C@H]1CC(C2)NC(=O)C3=NN(C4=CC=CC=C43)C",
        ),
        ("norbornene oxide", "C1C[C@@H]2C[C@H]1[C@H]3[C@@H]2O3"),
        // 3D では作れない立体の指定。H が 2 つとも読める位置に出る
        ("imide", "CN1C(=O)[C@@H]3[C@@H]4C[C@@H]([C@H]3C1=O)CC4"),
    ] {
        let (g, c) = layout(name, smiles);
        let shown: Vec<usize> = (0..g.atoms.len()).filter(|&i| !c.hidden[i]).collect();
        for (k, &i) in shown.iter().enumerate() {
            for &j in &shown[k + 1..] {
                let d = c.pos[i].distance(c.pos[j]);
                assert!(d > 0.45, "{name}: atoms {i} and {j} are {d:.2} apart");
            }
        }
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{name}");
    }
}

/// ひな形の無いかごは 3D 骨格の投影図にし、どの原子も読める。
#[test]
fn cages_without_a_template_are_projected() {
    for (name, smiles) in [
        (
            "PCUD oxide",
            "C1[C@@H]2[C@@H]3C[C@@H]4[C@H]2[C@@H]5[C@H]1[C@H]3[C@@H]4O5",
        ),
        ("azacage", "C1C2C3CC4C5CC3C1C5N24"),
        ("basketane", "C1CC2C3C4C1C5C2C3C45"),
        ("homocubane", "C1C2C3C4C1C1C2C3C41"),
        ("bishomocubane", "C1C2C3CC4C2C2C1C3C42"),
        ("spiro cage alcohol", "C1CC2(C(C1)O)C1C3C4C5C3C2C5C41"),
    ] {
        let (g, c) = layout(name, smiles);
        assert!(c.depth.iter().any(|d| d.is_some()), "{name}: not projected");
        let shown: Vec<usize> = (0..g.atoms.len()).filter(|&i| !c.hidden[i]).collect();
        for (k, &i) in shown.iter().enumerate() {
            for &j in &shown[k + 1..] {
                let d = c.pos[i].distance(c.pos[j]);
                assert!(d > 0.45, "{name}: atoms {i} and {j} are {d:.2} apart");
            }
        }
        assert!(verify_stereo_2d(&g, &c).is_empty(), "{name}");
        // 同じ入力なら同じ図
        assert_eq!(c.pos, layout(name, smiles).1.pos, "{name}");
    }
}

/// 環の一覧から 1 つ欠けて環系が分かれても、縮環したオキセタンが伸びない。
#[test]
fn split_ring_systems_are_drawn_together() {
    let (g, c) = layout(
        "oxetane cage",
        "C[C@@]12[C@@H]3[C@@H]4CCC[C@@H]4[C@@H]5[C@@H]3[C@@H]6[C@@H]1[C@@H]7[C@@H]8[C@@H]6[C@@]59[C@@]2([C@@H]7CC8)OC9",
    );
    for (i, j) in visible_bonds(&g, &c) {
        let d = c.pos[i].distance(c.pos[j]);
        assert!(d < 1.7, "bond {i}-{j} is {d:.2} long");
    }
    assert!(verify_stereo_2d(&g, &c).is_empty());
}
