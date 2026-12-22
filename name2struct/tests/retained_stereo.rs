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
