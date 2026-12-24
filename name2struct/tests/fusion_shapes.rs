//! 7・8 員環を含む縮合環の番号付け。期待値は PubChem の名前と SMILES の組。

use molrs::inchi::inchi_of;

#[test]
fn medium_ring_numbering() {
    for (name, smiles) in [
        // 奇数員環の頂点の側に付く環
        ("9-bromo-9H-tribenzo[a,c,e][7]annulene", "C1=CC=C2C(=C1)C(C3=CC=CC=C3C4=CC=CC=C24)Br"),
        ("1-bromo-9H-tribenzo[a,c,e][7]annulene", "C1C2=CC=CC=C2C3=C(C4=CC=CC=C41)C(=CC=C3)Br"),
        ("10-methyl-9H-benzo[f]imidazo[1,5-a][1,2,4]triazolo[1,5-d][1,4]diazepine", "CC1=C2CN3C(=NC=N3)C4=CC=CC=C4N2C=N1"),
        ("9H-benzo[f]imidazo[1,2-d][1,2,3]triazolo[1,5-a][1,4]diazepine", "C1C2=CN=NN2C3=CC=CC=C3C4=NC=CN41"),
        // 8 員環を貫く横列は 1,5 の結合だけ
        ("12-methyl-7,12-dihydrodibenzo[a,d]cyclooctene", "CC1C2=CC=CC=C2CC=CC3=CC=CC=C13"),
        ("6,7-dihydrodibenzo[a,d][8]annulen-12(5H)-one", "C1CC2=CC=CC=C2C(=O)C3=CC=CC=C3C1"),
        // PubChem の benzo 複素環を基本成分にした名前は別の番号付け
        ("2,3,4,12,13,13a-hexahydro-1H-pyrido[2,1-d][1,5]benzoxazocin-6-one", "C1CCN2C(C1)CCOC3=C(C2=O)C=CC=C3"),
        ("indigane", "[InH3]"),
        ("uranium", "[U]"),
        ("sulfur dioxide", "O=S=O"),
        ("diiodine", "II"),
    ] {
        let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
        assert_eq!(inchi_of(&got).unwrap(), inchi_of(smiles).unwrap(), "{name} -> {got}");
    }
}

/// 希土類の有機金属は共有結合で組み立てない (PubChem の構造はイオン)。
#[test]
fn f_block_takes_no_substituents() {
    assert!(name2struct::parse("Tris(methylcyclopentadienyl)gadolinium").is_err());
}
