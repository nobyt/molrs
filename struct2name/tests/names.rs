//! 規則ごとの代表例。名前の綴りそのものを固定する。

use struct2name::{smiles_to_iupac, verify, NameError};

#[test]
fn names() {
    let cases = [
        ("CC(C)O", "propan-2-ol"),
        ("CC(=O)OC1=CC=CC=C1C(=O)O", "2-(acetyloxy)benzoic acid"),
        ("CCO", "ethanol"),
        ("Oc1ccccc1", "phenol"),
        ("CC(=O)Nc1ccc(O)cc1", "N-(4-hydroxyphenyl)acetamide"),
        // 指示水素・付加水素
        ("O=C1NC(=O)c2ccccc21", "1H-isoindole-1,3(2H)-dione"),
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "1,3,7-trimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        // 縮合位置の N に指示水素は要らない
        ("C1CCn2cnnc2C1", "5,6,7,8-tetrahydro[1,2,4]triazolo[4,3-a]pyridine"),
        // 立体
        ("C[C@H](N)C(=O)O", "(2S)-2-aminopropanoic acid"),
        ("C/C=C/C(=O)O", "(2E)-but-2-enoic acid"),
        // 橋かけ・スピロ
        ("C1CC2CCC1C2", "bicyclo[2.2.1]heptane"),
        ("C1CCC2(CC1)OCCO2", "1,4-dioxaspiro[4.5]decane"),
        // 括弧の段と 1 炭素の母体のロカント
        ("CNCc1ccccn1", "N-methyl-1-(pyridin-2-yl)methanamine"),
        // ほかの読み手 (OPSIN) とも一致する書き方
        ("CC1=NC2=CC=CC=C2OC3=CC=CC=C31", "11-methyldibenzo[b,f][1,4]oxazepine"),
        ("CCN(C)C(=C)N", "N-ethyl-N-methylethene-1,1-diamine"),
        ("CNC(=C(C)N)NC", "N1,N'1-dimethylprop-1-ene-1,1,2-triamine"),
        ("SC(=O)CCC(=O)S", "butanebis(thioic S-acid)"),
        ("O/N=C(/N)\\c1ccccc1", "(E)-N'-hydroxybenzenecarboximidamide"),
        ("[NH4+].[NH4+].OP(=O)([O-])[O-]", "bis(azanium) hydrogen phosphate"),
        // 元素・小さい無機物
        ("[U]", "uranium"),
        ("[InH3]", "indigane"),
        ("O=S=O.FF", "difluorine sulfur dioxide"),
        // ラジカルとカルベン: 置換基の名前がそのまま名前になる
        ("[CH3]", "methyl"),
        ("C[CH]C", "propan-2-yl"),
        ("C[C]=O", "acetyl"),
        ("CC1(C)CCCC(C)(C)N1[O]", "(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl"),
        ("CO[O]", "methyldioxidanyl"),
        ("CC[NH]", "ethylazanyl"),
        ("C[C]OC", "1-methoxyethylidene"),
        // 金属の陽イオン・13 族の陰イオン・硫黄の鎖
        ("Cl[Pt+]", "chloroplatinum(1+)"),
        ("Cl[Zr+2]Cl.[Cl-].[Cl-]", "dichlorozirconium(2+) dichloride"),
        ("Cl[Al-](Cl)(Cl)Cl.[Na+]", "sodium(1+) tetrachloroalumanuide"),
        ("CC[Ga-](Cl)(Cl)Cl.[Na+]", "sodium(1+) trichloro(ethyl)gallanuide"),
        ("[c-]1ccccc1.[Li+]", "lithium(1+) benzenide"),
        ("CSSSSSC", "(methylpentasulfanyl)methane"),
        ("NS", "thiohydroxylamine"),
        // λ は電荷を付ける前の結合数。ハロゲン・Si・P(6 価) の陰イオンは PubChem と同じ -uide
        ("CCCCCCCC[I-]C", "methyl(octyl)iodanuide"),
        ("C.Cl[I-](Cl)(Cl)Cl", "tetrachloro-lambda3-iodanuide; methane"),
        ("C[S+](C)(C)=O", "trimethyl(oxo)-lambda4-sulfanium"),
        ("O=[Tc+3]", "oxotechnetium(3+)"),
        // 小さい無機物
        ("[Ni+2].N#C[O-].N#C[O-]", "nickel(2+) dicyanate"),
        ("[K+].N#C[S-]", "potassium(1+) thiocyanate"),
        ("[Si]", "silicon"),
        ("O=S(=O)=O", "sulfur trioxide"),
        ("[2H][2H]", "deuterium"),
        ("[2HH]", "deuterium hydride"),
        ("[Cl-].Cl[Zn-](Cl)Cl.[Zn+2]", "zinc(2+) chloride trichlorozinc(1-)"),
        // 同位体・塩
        ("[18F]c1ccccn1", "2-(18F)fluoropyridine"),
        ("CCN.Cl", "ethanamine hydrochloride"),
        ("CC(=O)[O-].[Na+]", "sodium(1+) acetate"),
    ];
    let bad: Vec<String> = cases
        .iter()
        .filter_map(|(smi, want)| {
            let got = smiles_to_iupac(smi).map_err(|e| e.to_string());
            (got.as_deref() != Ok(*want)).then(|| format!("{smi}: {got:?}, expected {want}"))
        })
        .collect();
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

/// 長いペプチドでも読み戻しが指数的に遅くならない (name2struct の候補の打ち切りと失敗のメモ)。
#[test]
fn long_cysteine_peptide() {
    let smi = format!("N[C@@H](CS)C(=O){}NCC(=O)O", "N[C@@H](CS)C(=O)".repeat(7));
    assert!(smiles_to_iupac(&smi).is_ok());
}

/// PubChem の標本で panic していたもの。
#[test]
fn no_panic() {
    assert!(smiles_to_iupac("C1=C(C=C(C(=C1F)C(=O)NN)F)F.Cl").is_ok());
    for smi in ["C1CO[Al]C1", "CCOC(=O)C1(C(CC=[In]1)OCS)C"] {
        let _ = smiles_to_iupac(smi);
    }
}

#[test]
fn errors() {
    // ラジカルが 2 か所以上あるものは命名しない
    assert!(matches!(smiles_to_iupac("[CH2]CC[CH2]"), Err(NameError::Unsupported(_))));
    assert!(matches!(smiles_to_iupac("C1CC"), Err(NameError::InvalidSmiles(_))));
    assert!(matches!(smiles_to_iupac("*CC"), Err(NameError::Unsupported(_))));
    assert!(verify("propan-2-ol", "CC(C)O").is_ok());
    assert!(matches!(verify("propan-1-ol", "CC(C)O"), Err(NameError::NotVerified { .. })));
    // 互変異性体は別の構造として扱う
    assert!(verify("pyridin-2-ol", "O=c1cccc[nH]1").is_err());
}
