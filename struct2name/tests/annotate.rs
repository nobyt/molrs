//! IUPAC 名の原子・結合アノテーション (`smiles_to_iupac_annotated`, `annotate_name`, CLI) のテスト。

use std::collections::HashSet;
use std::process::Command;

use molrs::graph::build_molecule_graph;
use struct2name::{annotate_name, smiles_to_iupac, smiles_to_iupac_annotated, AnnotatedName, AnnotationKind};

fn find_ann<'a>(a: &'a AnnotatedName, text: &str, kind: AnnotationKind) -> Option<&'a struct2name::NameAnnotation> {
    a.annotations.iter().find(|x| a.text(x) == text && x.kind == kind)
}

fn assert_invariants(smi: &str, ann: &AnnotatedName) {
    let g = build_molecule_graph(smi.trim()).expect("valid smiles");
    let n_kept = g.parser_to_graph.iter().flatten().count();
    assert_eq!(ann.atom_count, n_kept, "{smi}: atom_count mismatch");

    let mut valid_bonds: HashSet<[usize; 2]> = HashSet::new();
    for b in &g.bonds {
        if b.begin_idx < n_kept && b.end_idx < n_kept {
            let lo = b.begin_idx.min(b.end_idx);
            let hi = b.begin_idx.max(b.end_idx);
            valid_bonds.insert([lo, hi]);
        }
    }

    let mut covered = vec![false; n_kept];
    for a in &ann.annotations {
        assert!(a.span.start < a.span.end && a.span.end <= ann.name.len(), "{smi}: invalid span {:?} for '{}'", a.span, ann.name);
        assert!(ann.name.is_char_boundary(a.span.start) && ann.name.is_char_boundary(a.span.end), "{smi}: non-utf8 span");
        assert!(!a.atoms.is_empty() || !a.bonds.is_empty(), "{smi}: empty annotation");
        let txt = ann.text(a);
        assert!(
            !txt.starts_with(['-', ',', ' ']) && !txt.ends_with(['-', ',', ' ']),
            "{smi} ('{}'): stray punctuation in {:?} span {:?}",
            ann.name,
            a.kind,
            txt
        );
        if matches!(
            a.kind,
            AnnotationKind::Parent
                | AnnotationKind::FusionComponent
                | AnnotationKind::Substituent
                | AnnotationKind::Linker
                | AnnotationKind::Suffix
                | AnnotationKind::FunctionalClass
                | AnnotationKind::Bridge
                | AnnotationKind::Replacement
                | AnnotationKind::Unsaturation
                | AnnotationKind::Hydrogen
        ) {
            let has_alpha = txt.chars().any(|c| c.is_alphabetic());
            let tiny_lower = txt.chars().count() == 1 && !txt.chars().next().unwrap().is_ascii_uppercase();
            assert!(
                has_alpha && !tiny_lower,
                "{smi} ('{}'): suspicious {:?} span {:?}",
                ann.name,
                a.kind,
                txt
            );
        }
        for &at in &a.atoms {
            assert!(at < n_kept, "{smi}: atom index {at} >= {n_kept}");
            covered[at] = true;
        }
        for &bd in &a.bonds {
            assert!(bd[0] < bd[1], "{smi}: unsorted bond {bd:?}");
            assert!(valid_bonds.contains(&bd), "{smi}: bond {bd:?} not in input graph for '{}'", ann.name);
        }
    }
    let uncovered: Vec<usize> = covered.iter().enumerate().filter_map(|(i, &c)| (!c).then_some(i)).collect();
    assert!(uncovered.is_empty(), "{smi} ('{}'): uncovered atoms {uncovered:?}\nanns: {:?}", ann.name, ann.annotations);

    // JSON が妥当で全フィールドが一致すること
    let json_str = ann.to_json();
    let v: serde_json::Value = serde_json::from_str(&json_str).unwrap_or_else(|e| panic!("{smi}: invalid JSON {e}: {json_str}"));
    assert_eq!(v["name"].as_str(), Some(ann.name.as_str()));
    assert_eq!(v["atom_count"].as_u64(), Some(n_kept as u64));
    let janns = v["annotations"].as_array().expect("annotations array");
    assert_eq!(janns.len(), ann.annotations.len());
    for (ja, ra) in janns.iter().zip(&ann.annotations) {
        let s = ja["span"][0].as_u64().unwrap() as usize;
        let e = ja["span"][1].as_u64().unwrap() as usize;
        assert_eq!(s..e, ra.span);
        assert_eq!(ja["text"].as_str(), Some(ann.text(ra)));
        assert_eq!(ja["kind"].as_str(), Some(ra.kind.as_str()));
    }
}

#[test]
fn basic_chain_locant_suffix() {
    // CC(C)O -> 0:C, 1:C(middle), 2:C, 3:O
    let ann = smiles_to_iupac_annotated("CC(C)O").unwrap();
    assert_eq!(ann.name, "propan-2-ol");
    assert_invariants("CC(C)O", &ann);

    let parent = find_ann(&ann, "propan", AnnotationKind::Parent).expect("parent");
    assert_eq!(parent.atoms, vec![0, 1, 2]);

    let loc = find_ann(&ann, "2", AnnotationKind::Locant).expect("locant 2");
    assert_eq!(loc.atoms, vec![1]);

    let suf = find_ann(&ann, "ol", AnnotationKind::Suffix).expect("suffix ol");
    assert_eq!(suf.atoms, vec![3]);

    // ヘルパー関数の確認
    assert!(ann.annotations_for_atom(3).iter().any(|a| a.kind == AnnotationKind::Suffix));
    assert!(ann.annotations_at(0).iter().any(|a| a.kind == AnnotationKind::Parent));
}

#[test]
fn multiplied_substituents() {
    // CC(C)C(C)C -> 0:C, 1:C, 2:C(me), 3:C, 4:C(me), 5:C
    let ann = smiles_to_iupac_annotated("CC(C)C(C)C").unwrap();
    assert_eq!(ann.name, "2,3-dimethylbutane");
    assert_invariants("CC(C)C(C)C", &ann);

    let butane = find_ann(&ann, "butane", AnnotationKind::Parent).expect("butane");
    assert_eq!(butane.atoms.len(), 4);
    assert!(butane.atoms.contains(&1) && butane.atoms.contains(&3));

    let methyl = find_ann(&ann, "methyl", AnnotationKind::Substituent).expect("methyl");
    assert_eq!(methyl.atoms.len(), 2);
    // 主鎖 4 炭素 + メチル 2 炭素 = 全 6 炭素で互いに素
    assert!(methyl.atoms.iter().all(|a| !butane.atoms.contains(a)));

    let l2 = find_ann(&ann, "2", AnnotationKind::Locant).expect("locant 2");
    let l3 = find_ann(&ann, "3", AnnotationKind::Locant).expect("locant 3");
    assert_eq!(l2.atoms.len(), 1);
    assert_eq!(l3.atoms.len(), 1);
    assert_ne!(l2.atoms[0], l3.atoms[0]);
    assert!((l2.atoms[0] == 1 && l3.atoms[0] == 3) || (l2.atoms[0] == 3 && l3.atoms[0] == 1));
}

#[test]
fn nested_substituent_and_heterocycle() {
    let ann = smiles_to_iupac_annotated("c1ccsc1c2ccncc2").unwrap();
    assert_eq!(ann.name, "4-(thiophen-2-yl)pyridine");
    assert_invariants("c1ccsc1c2ccncc2", &ann);

    let sub = find_ann(&ann, "thiophen-2-yl", AnnotationKind::Substituent).expect("substituent");
    assert_eq!(sub.atoms, vec![0, 1, 2, 3, 4]);
    let pyr = find_ann(&ann, "pyridine", AnnotationKind::Parent).expect("pyridine");
    assert_eq!(pyr.atoms, vec![5, 6, 7, 8, 9, 10]);
    let loc4 = find_ann(&ann, "4", AnnotationKind::Locant).expect("locant 4");
    assert_eq!(loc4.atoms, vec![5]);
    let yl = find_ann(&ann, "yl", AnnotationKind::Suffix).expect("yl");
    assert_eq!(yl.atoms, vec![4]);
}

#[test]
fn double_bond_unsaturation_and_ez_diene() {
    // C/C=C/C -> (2E)-but-2-ene
    let ann = smiles_to_iupac_annotated("C/C=C/C").unwrap();
    assert_eq!(ann.name, "(2E)-but-2-ene");
    assert_invariants("C/C=C/C", &ann);

    let st = find_ann(&ann, "2E", AnnotationKind::Stereo).expect("2E");
    assert_eq!(st.atoms, vec![1, 2]);
    assert_eq!(st.bonds, vec![[1, 2]]);
    let ene = find_ann(&ann, "ene", AnnotationKind::Unsaturation).expect("ene");
    assert_eq!(ene.atoms, vec![1, 2]);
    assert_eq!(ene.bonds, vec![[1, 2]]);

    // (2Z,4E)-hexa-2,4-diene: Z 優先で逆向き番号付けされるため、2Z が Z 二重結合 (3-4)、4E が E 二重結合 (1-2) に対応すること
    let smi = "C/C=C/C=C\\C";
    let ann2 = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann2.name, "(2Z,4E)-hexa-2,4-diene");
    assert_invariants(smi, &ann2);
    let z_ann = find_ann(&ann2, "2Z", AnnotationKind::Stereo).expect("2Z");
    let e_ann = find_ann(&ann2, "4E", AnnotationKind::Stereo).expect("4E");
    assert_eq!(z_ann.bonds, vec![[3, 4]]);
    assert_eq!(e_ann.bonds, vec![[1, 2]]);
}

#[test]
fn meso_tartaric_acid_cip_alignment() {
    // メソ酒石酸: 原子 3 と原子 5 はトポロジー的に対称だが一方が R、もう一方が S。
    // (2R) が実際の R 中心、(3S) が実際の S 中心に対応することを検証する。
    let smi = "O=C(O)[C@H](O)[C@H](O)C(=O)O";
    let g = build_molecule_graph(smi).unwrap();
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "(2R,3S)-2,3-dihydroxybutanedioic acid");
    assert_invariants(smi, &ann);

    let r_ann = find_ann(&ann, "2R", AnnotationKind::Stereo).expect("2R");
    let s_ann = find_ann(&ann, "3S", AnnotationKind::Stereo).expect("3S");
    assert_eq!(r_ann.atoms.len(), 1);
    assert_eq!(s_ann.atoms.len(), 1);
    assert_ne!(r_ann.atoms[0], s_ann.atoms[0]);
    assert_eq!(g.atoms[r_ann.atoms[0]].chiral_tag, Some('R'));
    assert_eq!(g.atoms[s_ann.atoms[0]].chiral_tag, Some('S'));
}

#[test]
fn fused_ring_shared_atoms_and_indicated_h() {
    // 縮合環: 共有縮合原子 [2, 6] が両方の FusionComponent に含まれること
    let ann = smiles_to_iupac_annotated("c1cc2sccc2nc1").unwrap();
    assert_eq!(ann.name, "thieno[3,2-b]pyridine");
    assert_invariants("c1cc2sccc2nc1", &ann);

    let thieno = find_ann(&ann, "thieno[3,2-b]", AnnotationKind::FusionComponent).expect("thieno");
    let pyridine = find_ann(&ann, "pyridine", AnnotationKind::FusionComponent).expect("pyridine");
    assert_eq!(thieno.atoms.len(), 5);
    assert_eq!(pyridine.atoms.len(), 6);
    let shared: Vec<usize> = thieno.atoms.iter().copied().filter(|a| pyridine.atoms.contains(a)).collect();
    assert_eq!(shared, vec![2, 6]);

    // 指示水素: 1H-indole の 1H が N (atom 4) に対応すること
    let ind = smiles_to_iupac_annotated("c1ccc2[nH]ccc2c1").unwrap();
    assert_eq!(ind.name, "1H-indole");
    assert_invariants("c1ccc2[nH]ccc2c1", &ind);
    let ih = find_ann(&ind, "1H", AnnotationKind::Hydrogen).expect("1H");
    assert_eq!(ih.atoms, vec![4]);
}

#[test]
fn hydro_lambda_isotope_linker_salt_ester() {
    // 水素化: 1,2,3,4-tetrahydronaphthalene
    let tet = smiles_to_iupac_annotated("C1CCc2ccccc2C1").unwrap();
    assert_eq!(tet.name, "1,2,3,4-tetrahydronaphthalene");
    assert_invariants("C1CCc2ccccc2C1", &tet);
    let hy = find_ann(&tet, "tetrahydro", AnnotationKind::Hydrogen).expect("tetrahydro");
    assert_eq!(hy.atoms, vec![0, 1, 2, 9]);

    // λ 標記: 1lambda6-thiolane-1,1-dione
    let lam = smiles_to_iupac_annotated("O=S1(=O)CCCC1").unwrap();
    assert_eq!(lam.name, "1lambda6-thiolane-1,1-dione");
    assert_invariants("O=S1(=O)CCCC1", &lam);
    let l = find_ann(&lam, "1lambda6", AnnotationKind::Lambda).expect("lambda6");
    assert_eq!(l.atoms, vec![1]);
    let thi = find_ann(&lam, "thi", AnnotationKind::Replacement).expect("thi");
    assert_eq!(thi.atoms, vec![1]);
    let dione = find_ann(&lam, "dione", AnnotationKind::Suffix).expect("dione");
    assert_eq!(dione.atoms, vec![0, 2]);

    // 同位体: (13C)methanol & 2-(18F)fluoropyridine & (43K)potassium(1+)
    let iso = smiles_to_iupac_annotated("[13CH3]O").unwrap();
    assert_eq!(iso.name, "(13C)methanol");
    assert_invariants("[13CH3]O", &iso);
    assert_eq!(find_ann(&iso, "(13C)", AnnotationKind::Isotope).unwrap().atoms, vec![0]);

    let f18 = smiles_to_iupac_annotated("[18F]c1ccccn1").unwrap();
    assert_eq!(f18.name, "2-(18F)fluoropyridine");
    assert_invariants("[18F]c1ccccn1", &f18);
    assert_eq!(find_ann(&f18, "(18F)", AnnotationKind::Isotope).unwrap().atoms, vec![0]);

    let k43 = smiles_to_iupac_annotated("[43K+]").unwrap();
    assert_eq!(k43.name, "(43K)potassium(1+)");
    assert_invariants("[43K+]", &k43);
    assert_eq!(find_ann(&k43, "(43K)", AnnotationKind::Isotope).unwrap().atoms, vec![0]);

    // 乗法命名: 4,4'-oxydibenzoic acid
    let mult = smiles_to_iupac_annotated("O=C(O)c1ccc(Oc2ccc(C(=O)O)cc2)cc1").unwrap();
    assert_eq!(mult.name, "4,4'-oxydibenzoic acid");
    assert_invariants("O=C(O)c1ccc(Oc2ccc(C(=O)O)cc2)cc1", &mult);
    assert_eq!(find_ann(&mult, "oxy", AnnotationKind::Linker).unwrap().atoms, vec![7]);

    // 塩 (count > 1): calcium dichloride
    let salt = smiles_to_iupac_annotated("[Ca+2].[Cl-].[Cl-]").unwrap();
    assert_eq!(salt.name, "calcium dichloride");
    assert_invariants("[Ca+2].[Cl-].[Cl-]", &salt);
    assert_eq!(find_ann(&salt, "calcium", AnnotationKind::Component).unwrap().atoms, vec![0]);
    assert_eq!(find_ann(&salt, "dichloride", AnnotationKind::Component).unwrap().atoms, vec![1, 2]);

    // エステル: ethyl acetate
    let est = smiles_to_iupac_annotated("CCOC(=O)C").unwrap();
    assert_eq!(est.name, "ethyl acetate");
    assert_invariants("CCOC(=O)C", &est);
    assert_eq!(find_ann(&est, "ethyl", AnnotationKind::Substituent).unwrap().atoms, vec![0, 1]);
    assert_eq!(find_ann(&est, "acetate", AnnotationKind::Parent).unwrap().atoms, vec![2, 3, 4, 5]);

    // annotate_name: 既存の官能種類名 (diethyl ether)
    let eth = annotate_name("diethyl ether", "CCOCC").unwrap();
    assert_invariants("CCOCC", &eth);
    assert_eq!(find_ann(&eth, "ether", AnnotationKind::FunctionalClass).unwrap().atoms, vec![2]);
    assert_eq!(find_ann(&eth, "diethyl", AnnotationKind::Substituent).unwrap().atoms, vec![0, 1, 3, 4]);
}

#[test]
fn broad_corpus_invariants() {
    let cases = [
        "CC(C)O",
        "CC(=O)OC1=CC=CC=C1C(=O)O",
        "CCO",
        "Oc1ccccc1",
        "CC(=O)Nc1ccc(O)cc1",
        "O=C1NC(=O)c2ccccc21",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "C1CCn2cnnc2C1",
        "C[C@H](N)C(=O)O",
        "C/C=C/C(=O)O",
        "C1CC2CCC1C2",
        "C1CCC2(CC1)OCCO2",
        "CNCc1ccccn1",
        "CC1=NC2=CC=CC=C2OC3=CC=CC=C31",
        "CCN(C)C(=C)N",
        "CNC(=C(C)N)NC",
        "SC(=O)CCC(=O)S",
        "O/N=C(/N)\\c1ccccc1",
        "[NH4+].[NH4+].OP(=O)([O-])[O-]",
        "[U]",
        "[InH3]",
        "O=S=O.FF",
        "[CH3]",
        "C[CH]C",
        "C[C]=O",
        "CC1(C)CCCC(C)(C)N1[O]",
        "CO[O]",
        "CC[NH]",
        "C[C]OC",
        "Cl[Pt+]",
        "Cl[Zr+2]Cl.[Cl-].[Cl-]",
        "Cl[Al-](Cl)(Cl)Cl.[Na+]",
        "CC[Ga-](Cl)(Cl)Cl.[Na+]",
        "[c-]1ccccc1.[Li+]",
        "CSSSSSC",
        "NS",
        "CCCCCCCC[I-]C",
        "C.Cl[I-](Cl)(Cl)Cl",
        "C[S+](C)(C)=O",
        "O=[Tc+3]",
        "C1CO[Al]C1",
        "SC(S)c1ccccc1",
        "CC1=CC(=CC(=C1O)C)C(S)S",
        "[H-].[H-].[Pb]",
        "COP(=O)([O-])[O-].[Na+]",
        "C1CC[CH-]CC1.[Li+]",
        "CC1(OC(=O)[14CH2]C(=O)O1)C",
        "c1ccccc1[15NH]c1ccccc1",
        "[CH]1[CH][CH][CH][C]1C.[Fe]",
        "C[CH][CH][C]([CH2])C1=CC=C(C=C1)OC",
        "OC1C(O)C(O)C(O)C(O)C(O)C(O)C1O",
        "S=C1C(=S)CCCC1",
        "CC1=CC=CC=C1.O=S(Br)Br",
        "[NH2-].[NH2-].[Mg+2]",
        "CC.[O-][Cl+3]([O-])([O-])[O-].[Na+]",
        "[Ni+2].N#C[O-].N#C[O-]",
        "[K+].N#C[S-]",
        "[Si]",
        "O=S(=O)=O",
        "[2H][2H]",
        "[2HH]",
        "[NH]",
        "[Cl-].Cl[Zn-](Cl)Cl.[Zn+2]",
        "[18F]c1ccccn1",
        "CCN.Cl",
        "CC(=O)[O-].[Na+]",
        "[43K+]",
        "CCCCCCCCCC[N+](CCCCCCCCCC)(CCCCCCCCCC)CCCCCCCCCC",
        "O=[U+2]=O",
        "FN(F)F",
        "N=O",
        "C[Si]#CC",
        "O=C1NCCC[CH-][N-]1",
        "CSSCCSSC",
        "c1ccc(-c2ccccc2)cc1",
        "C[Mg]Br",
        "[2H]C([2H])([2H])O",
    ];
    for smi in cases {
        let plain = smiles_to_iupac(smi).unwrap_or_else(|e| panic!("{smi}: plain failed: {e}"));
        let ann = smiles_to_iupac_annotated(smi).unwrap_or_else(|e| panic!("{smi}: annotated failed: {e}"));
        assert_eq!(ann.name, plain, "{smi}: name mismatch");
        assert_invariants(smi, &ann);
    }
}

#[test]
fn cli_flags_work() {
    let bin = env!("CARGO_BIN_EXE_struct2name");

    // 従来どおりのプレーン出力
    let out = Command::new(bin).arg("CC(C)O").output().expect("run plain");
    assert!(out.status.success());
    assert_eq!(String::from_utf8_lossy(&out.stdout).trim(), "propan-2-ol");

    // --annotate 出力
    let out = Command::new(bin).args(["--annotate", "CC(C)O"]).output().expect("run annotate");
    assert!(out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.starts_with("propan-2-ol\n"));
    assert!(stdout.contains("\"propan\" (parent)"));
    assert!(stdout.contains("\"ol\" (suffix)"));

    // --json 出力
    let out = Command::new(bin).args(["--json", "CC(C)O"]).output().expect("run json");
    assert!(out.status.success());
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).expect("valid json from CLI");
    assert_eq!(v["name"].as_str(), Some("propan-2-ol"));
    assert_eq!(v["atom_count"].as_u64(), Some(4));
}

#[test]
fn large_scale_sweep_regressions() {
    // 1. 多価エステル陰イオン (propane-1,2,3-triyl trinitrate)
    let smi = "O=[N+]([O-])OCC(CO[N+](=O)[O-])O[N+](=O)[O-]";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "propane-1,2,3-triyl trinitrate");
    assert_invariants(smi, &ann);
    assert_eq!(find_ann(&ann, "trinitrate", AnnotationKind::Component).unwrap().atoms.len(), 12);

    // 2. 環橋 (9,10-dihydro-9,10-[1,2]benzenoanthracene)
    let smi = "c1ccc2c(c1)C1c3ccccc3C2c2ccccc21";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "9,10-dihydro-9,10-[1,2]benzenoanthracene");
    assert_invariants(smi, &ann);
    assert_eq!(find_ann(&ann, "[1,2]benzeno", AnnotationKind::Bridge).unwrap().atoms.len(), 6);
    assert_eq!(find_ann(&ann, "anthracene", AnnotationKind::Parent).unwrap().atoms.len(), 14);

    // 3. 正規化書き換え後も正確なスパンを保つ (terphenyl, bis(methyl sulfate), dihydrogen phosphite, n_block_last)
    let smi = "c1ccc(-c2ccc(-c3ccccc3)cc2)cc1";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "1,1':4',1''-terphenyl");
    assert_invariants(smi, &ann);
    assert_eq!(find_ann(&ann, "terphenyl", AnnotationKind::Parent).unwrap().atoms.len(), 18);

    let smi = "COS(=O)(=O)[O-].COS(=O)(=O)[O-].C[n+]1ccccc1.C[n+]1ccccc1";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "bis(1-methylpyridin-1-ium) bis(methyl sulfate)");
    assert_invariants(smi, &ann);
    assert_eq!(find_ann(&ann, "sulfate", AnnotationKind::Component).unwrap().atoms.len(), 10);

    let smi = "CCOP(O)O";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "ethyl dihydrogen phosphite");
    assert_invariants(smi, &ann);
    assert_eq!(find_ann(&ann, "dihydrogen", AnnotationKind::Substituent).unwrap().atoms.len(), 2);
    assert_eq!(find_ann(&ann, "phosphite", AnnotationKind::Parent).unwrap().atoms.len(), 2);

    let smi = "CC(C)CN(CC(=O)O)C(=O)Cc1coc2cc(OC)ccc12";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_invariants(smi, &ann);
    assert!(find_ann(&ann, "1-benzofuran", AnnotationKind::Parent).is_some());
    assert!(find_ann(&ann, "acetamido", AnnotationKind::Parent).is_some());

    // 4. 付加水素 (2H), (1H,3H) が 'H' を含むこと
    let smi = "O=C1CC(=O)c2ccccc21";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "1H-indene-1,3(2H)-dione");
    assert_invariants(smi, &ann);
    assert!(find_ann(&ann, "2H", AnnotationKind::Hydrogen).is_some());

    // 5. -carbohydrazido / -imidamido の接尾語スパンが "o" 1 文字に潰れないこと
    let smi = "O=C(O)c1ccc(NNC(=O)c2ccncc2)cc1";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_eq!(ann.name, "4-(pyridine-4-carbohydrazido)benzoic acid");
    assert_invariants(smi, &ann);
    assert!(find_ann(&ann, "carbohydrazido", AnnotationKind::Suffix).is_some());

    // 6. 単核成分混在の `;` 多成分でスパンがずれないこと
    let smi = "[H-].[B].CC1CCC(N1)C2=C(C=C(C=C2)F)Br.CO.[Na+]";
    let ann = smiles_to_iupac_annotated(smi).unwrap();
    assert_invariants(smi, &ann);
    assert!(find_ann(&ann, "sodium(1+)", AnnotationKind::Component).is_some());
    assert!(find_ann(&ann, "boron", AnnotationKind::Component).is_some());
    assert!(find_ann(&ann, "hydride", AnnotationKind::Component).is_some());
    assert!(find_ann(&ann, "pyrrolidine", AnnotationKind::Parent).is_some());

    // 7. 非 ASCII UTF-8 (λ, 上付き文字) を annotate_name で正しくバイト位置変換すること
    let smi = "O=S1(=O)CCCC1";
    let ann = annotate_name("1λ⁶-thiolane-1,1-dione", smi).unwrap();
    assert_invariants(smi, &ann);
    assert!(find_ann(&ann, "thiolane", AnnotationKind::Parent).is_some());
    assert!(find_ann(&ann, "dione", AnnotationKind::Suffix).is_some());
}

/// 明示の H・`[H][H]` があっても、重原子の対応は入力の番号のまま
#[test]
fn explicit_hydrogens_in_the_input() {
    for s in ["[H]/N=C(/C)c1ccccc1", "[H]/C(C)=C/C", "[H][H]", "[O-][Cl+3](O)([O-])[O-].O", "[2H]C([H])([H])C"] {
        let a = struct2name::smiles_to_iupac_annotated(s).unwrap_or_else(|e| panic!("{s}: {e}"));
        assert_eq!(a.name, struct2name::smiles_to_iupac(s).unwrap());
    }
}

/// 同じイオンが並ぶ混合物でも、成分の対応づけを総当たりしない
#[test]
fn many_equal_components() {
    let cation = "CN(C)C(ON1C(=O)CCC1=O)=[N+](C)C";
    let mut parts = vec![cation; 12];
    parts.extend(["O=P([O-])([O-])F"; 5]);
    parts.push("[O-][P+]([O-])([O-])F");
    let a = struct2name::smiles_to_iupac_annotated(&parts.join(".")).unwrap();
    assert_eq!(a.atom_locants.len(), a.atom_count);
}

/// 共有結合で書いた塩・電荷を S に書いた陰イオンの番号は入力の原子に付く
#[test]
fn rewritten_input_keeps_atom_indices() {
    let a = struct2name::smiles_to_iupac_annotated("[Ag]OC(=O)CC").unwrap();
    assert_eq!(a.name, "silver propanoate");
    let l: Vec<Option<&str>> = a.atom_locants.iter().map(|x| x.as_deref()).collect();
    assert_eq!((l[2], l[4], l[5]), (Some("1"), Some("2"), Some("3")));
}
