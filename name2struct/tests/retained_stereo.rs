//! 保持名の母体に固定された空間配置 (StereoDescriptor::Spatial) が、deoxy や置換の後も
//! 正しい向きで残ること。期待値は PubChem の立体付き SMILES (InChI で比べる)。

fn same(name: &str, want: &str) {
    let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
    let (a, b) = (molrs::inchi::inchi_of(&got).unwrap(), molrs::inchi::inchi_of(want).unwrap());
    assert_eq!(a, b, "{name}: got {got}, want {want}");
}

#[test]
fn nucleosides() {
    same("uridine", "C1=CN(C(=O)NC1=O)[C@H]2[C@@H]([C@@H]([C@H](O2)CO)O)O");
    // deoxy: 2' は立体中心でなくなる
    same("2'-deoxyadenosine", "C1[C@@H]([C@H](O[C@H]1N2C=NC3=C(N=CN=C32)N)CO)O");
    // 外した OH の位置に F が入る (ribo のまま)
    same("Cytidine, 2'-deoxy-2'-fluoro-4'-thio-", "C1=CN(C(=O)N=C1N)[C@H]2[C@@H]([C@@H]([C@H](S2)CO)O)F");
    // 置換で CIP の順位が変わっても空間配置は変わらない (3'-deoxy で C4' の R/S が変わる)
    same("Uridine, 2',3'-dideoxy-5-ethyl-3'-iodo-", "CCC1=CN(C(=O)NC1=O)[C@H]2C[C@@H]([C@H](O2)CO)I");
    // C- の置換基は H の位置に入る
    same(
        "Uridine, 4'-C-(difluoromethyl)-2'-C-methyl-, 2',3',5'-tribenzoate",
        "C[C@]1([C@@H]([C@](O[C@H]1N2C=CC(=O)NC2=O)(COC(=O)C3=CC=CC=C3)C(F)F)OC(=O)C4=CC=CC=C4)OC(=O)C5=CC=CC=C5",
    );
    same(
        "Adenosine, 2',3'-O-(1-methylethylidene)-, 5'-methanesulfonate",
        "CC1(O[C@@H]2[C@H](O[C@H]([C@@H]2O1)N3C=NC4=C(N=CN=C43)N)COS(=O)(=O)C)C",
    );
}

#[test]
fn steroids() {
    let a5 = "C[C@@]12CCC[C@H]1[C@@H]3CC[C@H]4CCCC[C@@]4([C@H]3CC2)C";
    same("Androstane, (5alpha)-", a5);
    // 記述子で書き直しても母体の固定された中心と同じ (環の面の向きの検算)
    same("(5alpha,8beta,9alpha,10beta,13beta,14alpha)-androstane", a5);
    same("(5beta)-androstane", "C[C@@]12CCC[C@H]1[C@@H]3CC[C@@H]4CCCC[C@@]4([C@H]3CC2)C");
    // cholesterol
    same("Cholest-5-en-3-ol, (3beta)-", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    // testosterone, 17β の OH
    same("(17beta)-17-hydroxyandrost-4-en-3-one", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C");
    // 縮合原子の置換基 (5α-OH)
    same(
        "Androstan-5-ol, 3,6-bis[(trimethylsilyl)oxy]-, (3beta,5alpha,6beta)-",
        "C[C@@]12CCC[C@H]1[C@@H]3C[C@H]([C@]4(C[C@H](CC[C@@]4([C@H]3CC2)C)O[Si](C)(C)C)O)O[Si](C)(C)C",
    );
    // 名前の中の記述子 `17beta-hydroxy`
    same("17beta-hydroxyandrost-4-en-3-one", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C");
    // 慣用名
    same("estradiol", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O");
    // 17α-エチニル: 同じ位置の 17β (OH) が残り、エチニルは反対の面
    // (CIP の系統名 (8R,9S,13S,14S,17R) の読みと比べる)
    let cip = name2struct::parse("(8R,9S,13S,14S,17R)-17-ethynyl-13-methyl-7,8,9,11,12,14,15,16-octahydro-6H-cyclopenta[a]phenanthrene-3,17-diol").unwrap().to_smiles().unwrap();
    same("17alpha-ethynylestradiol", &cip);
    same("Estradiol 3-propyl ether", "CCCOC1=CC2=C(C=C1)[C@H]3CC[C@]4([C@H]([C@@H]3CC2)CC[C@@H]4O)C");
    // 位置のないステロイド・ヌクレオシドの名前は読まない
    assert!(name2struct::parse("4,4-Dimethylcholestanone").is_err());
    assert!(name2struct::parse("Bromocytidine").is_err());
}
