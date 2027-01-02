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
        ("[NH4+].[NH4+].OP(=O)([O-])[O-]", "diammonium hydrogen phosphate"),
        // 元素・小さい無機物
        ("[U]", "uranium"),
        ("[InH3]", "indigane"),
        ("O=S=O.FF", "difluorine; sulfur dioxide"),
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
        ("Cl[Al-](Cl)(Cl)Cl.[Na+]", "sodium tetrachloroalumanuide"),
        ("CC[Ga-](Cl)(Cl)Cl.[Na+]", "sodium trichloro(ethyl)gallanuide"),
        ("[c-]1ccccc1.[Li+]", "lithium benzenide"),
        ("CSSSSSC", "dimethylpentasulfane"),
        ("NS", "thiohydroxylamine"),
        // λ は電荷を付ける前の結合数。ハロゲン・Si・P(6 価) の陰イオンは PubChem と同じ -uide
        ("CCCCCCCC[I-]C", "methyl(octyl)iodanuide"),
        ("C.Cl[I-](Cl)(Cl)Cl", "tetrachloro-lambda3-iodanuide; methane"),
        ("C[S+](C)(C)=O", "trimethyl(oxo)-lambda4-sulfanium"),
        ("O=[Tc+3]", "oxotechnetium(3+)"),
        // 12 環以上の von Baeyer 名、単環だけのポリスピロ、Al を含む環、指示水素が 4 つ要る縮合環
        ("C12C3C4C5C1C6C7C5(C8C4C9(C3C1C2C6(C2C7C8C9C12Br)Br)Br)Br", "1,3,6,14-tetrabromoundecacyclo[9.9.0.0^{2,9}.0^{3,7}.0^{4,20}.0^{5,18}.0^{6,16}.0^{8,15}.0^{10,14}.0^{12,19}.0^{13,17}]icosane"),
        ("CCC1CCC2(CC1)OCC3(CO2)COC4(CCC(CC4)CC)OC3", "3,15-diethyl-7,11,18,21-tetraoxatrispiro[5.2.2.5^{12}.2^{9}.2^{6}]henicosane"),
        ("C1CO[Al]C1", "1,2lambda2-oxalumolane"),
        // `disulfanyl` は S-S の基
        ("SC(S)c1ccccc1", "phenylmethanedithiol"),
        ("CC1=CC(=CC(=C1O)C)C(S)S", "4-[bis(sulfanyl)methyl]-2,6-dimethylphenol"),
        ("[H-].[H-].[Pb]", "hydride; hydride; lead(0)"),
        ("COP(=O)([O-])[O-].[Na+]", "sodium(1+); methyl phosphate"),
        ("C1CC[CH-]CC1.[Li+]", "lithium cyclohexanide"),
        ("CC1(OC(=O)[14CH2]C(=O)O1)C", "2,2-dimethyl(5-14C)-1,3-dioxane-4,6-dione"),
        ("c1ccccc1[15NH]c1ccccc1", "N-phenylbenzen(15N)amine"),
        // 多価ラジカル
        ("[CH]1[CH][CH][CH][C]1C.[Fe]", "1-methylcyclopentane-1,2,3,4,5-pentayl; iron"),
        ("C[CH][CH][C]([CH2])C1=CC=C(C=C1)OC", "2-(4-methoxyphenyl)pentane-1,2,3,4-tetrayl"),
        ("OC1C(O)C(O)C(O)C(O)C(O)C(O)C1O", "cyclooctane-1,2,3,4,5,6,7,8-octol"),
        ("S=C1C(=S)CCCC1", "cyclohexane-1,2-dithione"),
        // 候補の順位は成分ごと
        ("CC1=CC=CC=C1.O=S(Br)Br", "toluene; thionyl dibromide"),
        ("[NH2-].[NH2-].[Mg+2]", "magnesium bis(azanide)"),
        ("CC.[O-][Cl+3]([O-])([O-])[O-].[Na+]", "sodium perchlorate; ethane"),
        // 小さい無機物
        ("[Ni+2].N#C[O-].N#C[O-]", "nickel(2+) dicyanate"),
        ("[K+].N#C[S-]", "potassium thiocyanate"),
        ("[Si]", "silicon"),
        ("O=S(=O)=O", "sulfur trioxide"),
        ("[2H][2H]", "deuterium"),
        ("[2HH]", "deuterium hydride"),
        ("[NH]", "azanylidene"),
        ("[Cl-].Cl[Zn-](Cl)Cl.[Zn+2]", "zinc chloride trichlorozinc(1-)"),
        // 同位体・塩
        ("[18F]c1ccccn1", "2-(18F)fluoropyridine"),
        ("CCN.Cl", "ethanamine hydrochloride"),
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        ("[43K+]", "(43K)potassium(1+)"),
        ("CCCCCCCCCC[N+](CCCCCCCCCC)(CCCCCCCCCC)CCCCCCCCCC", "N,N,N-tri(decyl)decan-1-aminium"),
        ("O=[U+2]=O", "dioxouranium(2+)"),
        ("FN(F)F", "trifluoroazane"),
        ("N=O", "azanone"),
        ("C[Si]#CC", "ethylidyne(methyl)silane"),
        ("O=C1NCCC[CH-][N-]1", "2-oxo-1,3-diazepane-1,7-diide"),
        ("CSSCCSSC", "1,2-bis(methyldisulfanyl)ethane"),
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

fn check(cases: &[(&str, &str)]) {
    let bad: Vec<String> = cases
        .iter()
        .filter_map(|(smi, want)| {
            let got = smiles_to_iupac(smi).map_err(|e| e.to_string());
            (got.as_deref() != Ok(*want)).then(|| format!("{smi}: {got:?}, expected {want}"))
        })
        .collect();
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

/// ほかの中心の立体で決まる中心 (擬似不斉は小文字)。ラベルは RDKit の新しい CIP の実装と同じ。
#[test]
fn stereo_dependent_centres() {
    check(&[
        ("C[C@H]1CC[C@H](O)CC1", "(1r,4r)-4-methylcyclohexan-1-ol"),
        ("C[C@H]1CC[C@@H](O)CC1", "(1s,4s)-4-methylcyclohexan-1-ol"),
        ("CN1[C@@H]2CC[C@H]1C[C@@H](O)C2", "(1R,3r,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-ol"),
        ("CN1[C@@H]2CC[C@H]1C[C@H](O)C2", "(1R,3s,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-ol"),
        ("C[C@@H](O)[C@H](Cl)[C@H](C)O", "(2R,3r,4S)-3-chloropentane-2,4-diol"),
        ("O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O", "(1R,2r,3S,4R,5s,6S)-cyclohexane-1,2,3,4,5,6-hexol"),
        // 等価な枝が 3 本ある橋頭の `@` は立体ではない
        ("CC(=O)N[C@]12C[C@](C)(C1)C2", "N-(3-methylbicyclo[1.1.1]pentan-1-yl)acetamide"),
    ]);
}

/// 孤立電子対のある中心は、SMILES のどこから書き始めても同じ記述子。
#[test]
fn lone_pair_centres() {
    for smi in ["C[P@]1CCCO1", "[P@@]1(C)CCCO1", "O1CCC[P@@]1C", "C1C[P@@](C)OC1"] {
        assert_eq!(smiles_to_iupac(smi).as_deref(), Ok("(2R)-2-methyl-1,2-oxaphospholane"), "{smi}");
    }
    check(&[
        ("O=[S@]1CCCC1C", "(1S)-2-methyl-1lambda4-thiolan-1-one"),
        ("[S@@]1(=O)CCCC1C", "(1S)-2-methyl-1lambda4-thiolan-1-one"),
        ("C[P@]1C[C@H](O)[C@H](O)C1", "(1s,3R,4S)-1-methylphospholane-3,4-diol"),
    ]);
}

#[test]
fn small_species() {
    check(&[
        ("C/N=[N+](/C)[O-]", "(Z)-dimethyldiazene oxide"),
        ("CC(=O)[OH2+]", "acetyloxidanium"),
        ("N(F)F", "difluoroazane"),
        ("[Rn]", "radon"),
        ("[Cl]", "chloranyl"),
        ("[Sb+5]", "antimony(5+)"),
        ("[115Sb]", "(115Sb)antimony"),
        ("[SH+]", "sulfanylium"),
        ("[SnH2+2]", "stannanediylium"),
        ("CC(=O)O.[OsH2]", "acetic acid; dihydridoosmium"),
    ]);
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
    assert!(matches!(smiles_to_iupac("C1CC"), Err(NameError::InvalidSmiles(_))));
    assert!(matches!(smiles_to_iupac("*CC"), Err(NameError::Unsupported(_))));
    assert!(verify("propan-2-ol", "CC(C)O").is_ok());
    assert!(matches!(verify("propan-1-ol", "CC(C)O"), Err(NameError::NotVerified { .. })));
    // 互変異性体は別の構造として扱う
    assert!(verify("pyridin-2-ol", "O=c1cccc[nH]1").is_err());
}

/// 同位体の記述子は、それを含む部分のすぐ前 (P-82)。
#[test]
fn isotopes() {
    check(&[
        ("CC(=[18O])N", "ethan(18O)amide"),
        ("c1ccccc1[18OH]", "benzen(18O)ol"),
        ("[18O]=C(O)c1ccc(cc1)C(=[18O])O", "benzene-1,4-(18O2)dicarboxylic acid"),
        ("[18O]=C(O)c1ccc(cc1)C(=O)O", "4-carboxybenzene-1-(18O)carboxylic acid"),
        ("Nc1c[13cH]cc[14cH]1", "(5-13C,2-14C)aniline"),
        ("CC[18O]C", "(18O)methoxyethane"),
        ("NC(=[18O])NCC", "ethyl(18O)urea"),
        ("O=[N+]([18O-])c1ccccc1", "(18O)nitrobenzene"),
        ("N#[13C]CCO", "3-hydroxy(1-13C)propanenitrile"),
        ("CS(=O)(=[18O])NC", "N-methylmethane(18O)sulfonamide"),
        ("CCOC(=[18O])NC", "ethyl methyl(18O)carbamate"),
        ("OCC1CC1[18OH]", "2-(hydroxymethyl)cyclopropan-1-(18O)ol"),
        ("CN[15NH]c1ccccc1C(=O)O", "2-[2-methyl(1-15N)hydrazin-1-yl]benzoic acid"),
        ("OC(=O)c1ccccc1N=[15N]C", "2-[methyl(2-15N)diazenyl]benzoic acid"),
        ("Cc1nnc2n1[13cH]ccc2", "3-methyl(5-13C)[1,2,4]triazolo[4,3-a]pyridine"),
        ("FC([18F])([18F])c1ccccc1", "{di[(18F)fluoro](fluoro)methyl}benzene"),
        ("CC(C)(C)[18O]Cc1ccccc1", "{[tert-butyl(18O)oxy]methyl}benzene"),
    ]);
}

#[test]
fn hetero_atom_stereo() {
    check(&[
        ("C/[N+]([O-])=N/c1ccccc1", "(Z)-1-methyl-2-phenyldiazene 1-oxide"),
        ("C/[N+](CC)=N/c1ccccc1", "(Z)-ethyl(methyl)(phenylimino)azanium"),
        ("O=[S@]([C@@H]1CCCC[C@H]1F)[C@@H]1CCCC[C@@H]1F", "(1R,2R)-1-fluoro-2-[(S)-(1R,2S)-2-fluorocyclohexane-1-sulfinyl]cyclohexane"),
    ]);
}

/// λ と `azonia` のロカントは、名前と番号付けで食い違わない。
#[test]
fn lambda_and_cation_locants() {
    check(&[
        ("COP1NP(=C=C)(N(P(N1F)F)C=C)C=C", "1,2-diethenyl-2-ethenylidene-5,6-difluoro-4-methoxy-1,3,5,2lambda5,4,6-triazatriphosphinane"),
        ("CCCCCC1=CC(=[N+]=N1)C", "5-methyl-3-pentyl-1lambda5,2-diazacyclopenta-1,1(5),3-trien-1-ylium"),
    ]);
}

/// 橋のかかった環では、芳香族の判定が書き方で変わっても照合できる。
#[test]
fn bridged_aromatics() {
    check(&[("C1CC2=C3C1C(=C3)C=C2", "tricyclo[4.3.0.0^{3,9}]nona-1(6),2,4-triene")]);
}

/// 名前は SMILES の書き方によらない。
#[test]
fn atom_order() {
    let cases: &[(&str, &[&str])] = &[
        ("N-ethyl-N'-methylguanidine", &["CCNC(=N)NC", "CNC(NCC)=N", "N=C(NC)NCC"]),
        ("1-(2-methylphenyl)-2-phenylhydrazine", &["Cc1ccccc1NNc1ccccc1", "c1ccc(cc1)NNc1c(C)cccc1"]),
        ("2-methylbicyclo[2.2.1]hept-2-ene", &["CC1=CC2CCC1C2", "C1C2CCC1C(C)=C2", "C1(C)=CC2CC1CC2"]),
        ("(1R,2r,3S,4R,5s,6S)-cyclohexane-1,2,3,4,5,6-hexol", &["O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O"]),
        ("(3R)-3-methyl-1,2-oxaborinan-2-olate", &["C[C@@H]1CCCOB1[O-]", "[O-]B1OCCC[C@H]1C"]),
    ];
    for (want, smiles) in cases {
        for s in *smiles {
            assert_eq!(smiles_to_iupac(s).as_deref(), Ok(*want), "{s}");
        }
    }
}

/// 母体でない不対電子は `ylo` 接頭語 (P-71.5)、母体ラジカルの選び方は P-71.7。
#[test]
fn radical_prefixes() {
    check(&[
        ("[CH2]C(C)(C)[O]", "(2-methyl-1-ylopropan-2-yl)oxidanyl"),
        ("C[CH]C1CC[CH]C1", "3-(1-yloethyl)cyclopentyl"),
        ("[CH2][CH]C1CC[CH]CC1", "1-(4-ylocyclohexyl)ethane-1,2-diyl"),
        ("[O]c1cccc(C(=O)[O])c1", "[3-(ylooxidanyl)benzoyl]oxidanyl"),
        ("C[NH2+]", "methanaminiumyl"),
        ("C[18O]", "methyl(18O)oxidanyl"),
    ]);
}

/// 金属・ポロニウムの置換基と、プロトン化した O。
#[test]
fn metal_groups_and_oxidanium() {
    check(&[
        ("Cl[Hg]CCC[Hg]Cl", "(propane-1,3-diyl)bis(chloromercury)"),
        ("OCC[Na]", "(2-hydroxyethyl)sodium"),
        ("OC(=O)C[PoH]", "polanylacetic acid"),
        ("CC(=O)[OH2+]", "acetyloxidanium"),
        ("OC(=O)CCC(=O)[OH2+]", "(3-carboxypropanoyl)oxidanium"),
    ]);
}

/// 主横列に数えるのは直接縮合した環だけ (P-25.3.2.3.3 a)。OPSIN・文献と同じ番号。
#[test]
fn main_row_has_no_gaps() {
    check(&[
        ("CN1c2ccc3ccccc3c2-c2ccc3ccccc3c12", "7-methyl-7H-dibenzo[a,g]carbazole"),
        ("Cn1c2ccc3ccccc3c2c2c3ccccc3ccc12", "7-methyl-7H-dibenzo[c,g]carbazole"),
        ("Cn1c2c3ccccc3ccc2c2ccc3ccccc3c12", "13-methyl-13H-dibenzo[a,i]carbazole"),
    ]);
}

/// 途中の縮合炭素のロカントは書かない (P-25.3.8.4)。`naphtho[1,8a,8-bc]` ではない。
#[test]
fn fusion_carbon_locants_omitted() {
    check(&[
        ("C1COCCC2=CC=CC3=C2C1=CC=C3", "1,2,4,5-tetrahydronaphtho[1,8-de]oxocine"),
        ("COP1OCC2=CC=CC3=C2C(=CC=C3)CO1", "3-methoxy-1H,3H,5H-naphtho[1,8-ef][1,3,2]dioxaphosphocine"),
    ]);
    for (a, b) in [
        ("naphtho[1,8-bc]furan", "naphtho[1,8a,8-bc]furan"),
        ("anthra[2,1,9-def]isoquinoline", "anthra[2,1,9a,9-def]isoquinoline"),
    ] {
        let s = |n: &str| molrs::inchi::inchi_of(&name2struct::parse(n).unwrap().to_smiles().unwrap()).unwrap();
        assert_eq!(s(a), s(b), "{a}");
    }
}

/// 高次の成分: 昇順のロカント、同じ成分はまとめる (P-25.3.6.1)、つなぐ側のロカントは省かない (P-25.3.8.3)。
#[test]
fn higher_order_components() {
    check(&[
        ("CN1C[C@@H]2[C@H](C1)C3=CC=CC=C3OC4=C2C=C(C=C4)Cl", "(3aR,12bS)-5-chloro-2-methyl-2,3,3a,12b-tetrahydro-1H-dibenzo[2,3:6,7]oxepino[4,5-c]pyrrole"),
        ("C1CC2=C(C=CC(=C2)Cl)C(=C3CCNCC3)C4=C1C=CC=N4", "8-chloro-11-(piperidin-4-ylidene)-6,11-dihydro-5H-benzo[5,6]cyclohepta[1,2-b]pyridine"),
        ("c1cc2-c3[nH]cnc3-c3sccc3C=Cc2s1", "1H-dithieno[2',3':3,4;2'',3'':7,8]cycloocta[1,2-d]imidazole"),
        ("c1(Cl)ncc2c(n1)sc1CCCCCCc12", "2-chloro-5,6,7,8,9,10-hexahydrocycloocta[4,5]thieno[2,3-d]pyrimidine"),
    ]);
}

/// 6 員環のない縮合系の配向。ヘテロ原子に低い番号 (`imidazo[2,1-b][1,3]benzothiazole` と同じ向き)。
#[test]
fn no_six_membered_ring() {
    check(&[
        ("c1c(Cl)n2c(n1)sc1CCCCCc12", "3-chloro-6,7,8,9-tetrahydro-5H-cyclohepta[d]imidazo[2,1-b][1,3]thiazole"),
        ("c1c(Cl)n2c(n1)sc1CCCCCCc12", "3-chloro-5,6,7,8,9,10-hexahydrocycloocta[d]imidazo[2,1-b][1,3]thiazole"),
        // 3 環が 1 本の結合を共有する系は、縮合環 + 橋 (P-25.4 の `4a,8a-ethanonaphthalene` と同じ)
        ("C1CC23CCCC2(C1)CCC3", "tetrahydro-1H,4H-3a,6a-propanopentalene"),
    ]);
}

/// 11 員環以上の環を含む縮合系 (P-25.2.2.1.2, P-25.2.2.4)。名前は PubChem の表題 (ACD/Name) と番号が一致する。
#[test]
fn large_rings() {
    check(&[
        ("C1COC2=CC=CC=C2OCCOCCOC3=CC=CC=C3OCCO1", "6,7,9,10,17,18,20,21-octahydrodibenzo[b,k][1,4,7,10,13,16]hexaoxacyclooctadecine"),
        // ビアリールで隣り合う 2 つの環。横列の中心は中央の共有結合 (FR-5.1 b)
        ("C1COCCOCCOC2=CC=CC=C2C3=CC=CC=C3OCCOCCO1", "6,7,9,10,12,13,15,16,18,19-decahydrodibenzo[q,s][1,4,7,10,13,16]hexaoxacycloicosine"),
        // benzo 複素環は 1 つの成分
        ("C1CCCCOC2=CC=CC=C2OCCCCC1", "2,3,4,5,6,7,8,9,10,11-decahydro-1,12-benzodioxacyclotetradecine"),
        // 六角形の辺に縮合結合が乗らない 10 員環
        ("O1C=2C(=CC=C3C(=CC=C1)C=CC=C3)CC=CC2", "1H-dibenzo[b,f]oxecine"),
        ("CC1=CC2=C(CNC(=O)C3=C(C/C=C/CC2)C(=CC=C3)N)C(=N1)OC", "(7E)-10-amino-1-methoxy-3-methyl-6,9,15,16-tetrahydrobenzo[c]pyrido[4,3-j][1]azacyclododecin-14(5H)-one"),
    ]);
    // IUPAC の例と、位置番号のない (E)
    let again = |n: &str| struct2name::smiles_to_iupac(&name2struct::parse(n).unwrap().to_smiles().unwrap()).unwrap();
    let same = |a: &str, b: &str| assert_eq!(again(a), again(b), "{a}");
    same("5,12-benzodioxacyclooctadecine", "benzo[m][1,8]dioxacyclooctadecine");
    same("9,2,5-benzoxathiaazacyclododecine", "benzo[j][1,8,5]oxathiaazacyclododecine");
    same("1H-3-benzazacycloundecine", "1H-benzo[h][1]azacycloundecine");
    same("(E)-5,6,7,8-tetrahydrobenzo[8]annulene", "(9E)-5,6,7,8-tetrahydrobenzo[8]annulene");
}

/// 橋かけ縮合環 (P-25.4)。縮合環が残らない橋かけ環は von Baeyer 名のまま。
#[test]
fn bridged_fused() {
    check(&[
        ("C12C=CC(C3=CC=CC=C13)C2", "1,4-dihydro-1,4-methanonaphthalene"),
        ("O1C2C=CC1c1ccccc12", "1,4-dihydro-1,4-epoxynaphthalene"),
        ("C1=CC=C2C3C4=CC=CC=C4C(C2=C1)CC3", "9,10-dihydro-9,10-ethanoanthracene"),
        ("C1CC2CC1C1C2CCC1", "octahydro-1H-4,7-methanoindene"),
        // 複合の橋と、橋頭と二重結合を分け合う橋
        ("CN1CCC23CCCCC2C1CC1=C3C=C(O)C=C1", "11-methyl-1,3,4,9,10,10a-hexahydro-2H-10,4a-(azanoethano)phenanthren-6-ol"),
        ("C1OCC2=CC3=CC=C2C1OC3", "9,9a-dihydro-2H,7H-3,6-(metheno)pyrano[3,4-b]oxepine"),
        ("C1C2CC3CC1CC(C2)C3", "adamantane"),
    ]);
}

/// 二重結合の置き方 (ケクレ構造) は名前では決まらない。互変異性体は区別する。
#[test]
fn kekule_forms_are_one_compound() {
    check(&[
        ("C1=CC2=CC3=C(C=C2C=C1)C4=C3C=C5C=CC=CC5=C4", "dibenzo[b,h]biphenylene"),
        ("C1=CC=CC2=CC=CC=C2C=C1", "benzo[8]annulene"),
    ]);
    assert!(struct2name::verify("pyridin-4-ol", "O=C1C=CNC=C1").is_err());
    assert!(struct2name::verify("pyridin-4(1H)-one", "Oc1ccncc1").is_err());
    assert!(struct2name::verify("ethene", "[CH2][CH2]").is_err());
}

#[test]
fn porphyrins() {
    check(&[
        ("C1=CC2=CC3=NC(=CC4=CC=C(N4)C=C5C=CC(=N5)C=C1N2)C=C3", "21H,23H-porphyrin"),
        ("C1CC2=NC1=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=C2)N5", "7,8-dihydro-21H,23H-porphyrin"),
        ("C1=CC=C(C=C1)C2=C3C=CC(=C(C4=CC=C(N4)C(=C5C=CC(=N5)C(=C6C=CC2=N6)C7=CC=CC=C7)C8=CC=CC=C8)C9=CC=CC=C9)N3", "5,10,15,20-tetraphenyl-21H,22H-porphyrin"),
        ("C1C2=CC=C(N2)CC3=CC=C(N3)CC4=CC=C(N4)CC5=CC=C1N5", "5,10,15,20,23,24-hexahydro-21H,22H-porphyrin"),
    ]);
}

/// 読み戻せない環があっても、ほかの環と成分の名前は変えない。
#[test]
fn fallback_is_local() {
    // 3,1-benzotellurazine (Te は 3 価) だけが von Baeyer 名になる
    let odd = "C1C2=CC=CC=C2[Te]=CN1c1ccccn1";
    let n = smiles_to_iupac(odd).unwrap();
    assert!(n.contains("pyridin-2-yl") && n.contains("tellura"), "{n}");
    let n = smiles_to_iupac(&format!("{odd}.CCO.c1ccc2oc3ccccc3c2c1")).unwrap();
    assert!(n.contains("pyridin-2-yl") && n.contains("ethanol") && n.contains("dibenzo[b,d]furan"), "{n}");
}

/// 同じ複素環に独立なベンゼン環が 2 つ付くときは倍数接頭語 (P-25.3.5, P-25.3.6.1)。
#[test]
fn dibenzo_heterocycles() {
    check(&[
        ("c1ccc2oc3ccccc3c2c1", "dibenzo[b,d]furan"),
        ("c1ccc2sc3ccccc3c2c1", "dibenzo[b,d]thiophene"),
        ("c1ccc2[SiH2]c3ccccc3c2c1", "5H-dibenzo[b,d]silole"),
        ("c1ccc2oc3ncccc3c2c1", "[1]benzofuro[2,3-b]pyridine"),
        ("c1ccc2cc3oc4ccccc4c3cc2c1", "naphtho[2,3-b][1]benzofuran"),
    ]);
}

/// 多重母体名 (P-25.3.7.1, P-25.3.7.2)。
#[test]
fn multiparent_names() {
    check(&[
        ("c1cc2cc3occc3cc2o1", "benzo[1,2-b:4,5-b']difuran"),
        ("c1cc2cc3sccc3cc2s1", "benzo[1,2-b:4,5-b']dithiophene"),
        ("C1c2ccsc2c2sccc12", "4H-cyclopenta[2,1-b:3,4-b']dithiophene"),
        ("c1cc2c(s1)c1ccsc1c1ccsc21", "benzo[1,2-b:3,4-b':5,6-b'']trithiophene"),
        ("c1nc2cc3ncsc3cc2s1", "benzo[1,2-d:5,4-d']bis([1,3]thiazole)"),
        ("C1=CC2=CC3=CC=CC=CC3=CC2=CC=C1", "benzo[1,2:4,5]di[7]annulene"),
        ("c1cc2oc3ccoc3c2o1", "furo[3,2-b:4,5-b']difuran"),
        ("S1C2=C(C=C1)C=C1C=C3C=C4C(SC=C4)=CC3=CC1=C2", "anthra[2,3-b:7,6-b']dithiophene"),
        // 母体に付く成分
        ("c1cc2sc3cc4c(cc3c2s1)sc1ccsc14", "dithieno[2,3-d:2',3'-d']benzo[1,2-b:4,5-b']dithiophene"),
    ]);
}

/// ベンゼン環が保持名の成分に入るときは benzo 複素環にしない (P-25.2.2.4, P-25.3.5)。高次の成分は
/// 親の側のロカントを昇順に書く。
#[test]
fn isolated_benzo_heterocycles() {
    check(&[
        ("c1ccc2cc3sccc3cc2c1", "naphtho[2,3-b]thiophene"),
        ("c1ccc2cc3n[nH]nc3cc2c1", "2H-naphtho[2,3-d][1,2,3]triazole"),
        ("c1ccc2cc3nc[nH]c3cc2c1", "1H-naphtho[2,3-d]imidazole"),
        ("c1cc2cc3csnc3cc2s1", "thieno[3,2-f][2,1]benzothiazole"),
        ("c1ccc2c(c1)sc1c3ccccc3sc21", "[1]benzothieno[3,2-b][1]benzothiophene"),
        ("C1=COC=2C1=C1CC3=NC=CC=C3C1=CC2", "10H-furo[3',2':4,5]indeno[2,1-b]pyridine"),
        ("O=C1NS(=O)(=O)c2ccccc12", "1H-1lambda6,2-benzothiazole-1,1,3(2H)-trione"),
    ]);
}

/// IUPAC の優先名 (PIN) の書き方。
#[test]
fn preferred_forms() {
    check(&[
        // 番号を書かなくても決まるもの (P-14.3.4)
        ("OC(=O)Cc1ccccc1", "phenylacetic acid"),
        ("CC=C", "propene"),
        ("CC1CO1", "methyloxirane"),
        ("CNC(=O)N", "methylurea"),
        ("NNC(=O)N", "hydrazinecarboxamide"),
        ("c1ccccc1N=Nc1ccccc1", "diphenyldiazene"),
        ("CC(C)(C)OC(=O)Nc1ccccc1", "tert-butyl phenylcarbamate"),
        ("FC(F)(F)C(F)(F)c1ccccc1", "(pentafluoroethyl)benzene"),
        ("C1CCC2CCCCC2C1", "decahydronaphthalene"),
        // 保持名と `di`/`bis`
        ("c1ccccc1Cn1ccnc1", "1-benzyl-1H-imidazole"),
        ("CC(C)N(C(C)C)CCO", "2-[di(propan-2-yl)amino]ethan-1-ol"),
        ("CC(C)(C)c1ccccc1C(C)(C)C", "1,2-di-tert-butylbenzene"),
        ("CN(c1ccccc1)c1ccc(cc1)C(=O)O", "4-(N-methylanilino)benzoic acid"),
        ("CC(=O)N(C)c1ccc(cc1)C(=O)O", "4-(N-methylacetamido)benzoic acid"),
        ("O=C(Cc1ccccc1)Nc1ccc(cc1)C(=O)O", "4-(2-phenylacetamido)benzoic acid"),
        ("C1C2CC3CC1CC(C2)C3N", "adamantan-2-amine"),
        ("[Ca+2].CC(=O)[O-].CC(=O)[O-]", "calcium diacetate"),
        ("[NH4+].[Cl-]", "ammonium chloride"),
        ("Cc1cc2CCCc2c2CCCc12", "4-methyl-1,2,3,6,7,8-hexahydro-as-indacene"),
        // 環集合 (P-28)
        ("c1ccccc1-c1ccccc1", "1,1'-biphenyl"),
        ("c1ccccc1-c1ccc(cc1)C(=O)O", "[1,1'-biphenyl]-4-carboxylic acid"),
        ("c1ccccc1-c1ccc(cc1)CN", "([1,1'-biphenyl]-4-yl)methanamine"),
        ("c1ccnc(c1)-c1ccccn1", "2,2'-bipyridine"),
        ("C1CCCCC1C1CCCCC1", "1,1'-bi(cyclohexane)"),
        ("C1CCCCC1C1CCC(O)CC1", "[1,1'-bi(cyclohexan)]-4-ol"),
        ("C1=CC=C2C(=C1)C=C(C3=CC=CC=C3S2)C4=CC5=CC=CC=C5SC6=CC=CC=C64", "10,10'-bi(dibenzo[b,f]thiepine)"),
        ("OC1CCN(CC1)C1CCNCC1", "[1,4'-bipiperidin]-4-ol"),
        ("c1cc[nH]c1-c1ccc[nH]1", "1H,1'H-2,2'-bipyrrole"),
        ("c1ccn(c1)-n1cccc1", "1,1'-bipyrrole"),
        // ベンゾピランと、N に付く基の指示水素
        ("O=c1ccc2ccccc2o1", "2H-1-benzopyran-2-one"),
        ("O=c1ccc2cc3ccoc3cc2o1", "7H-furo[3,2-g][1]benzopyran-7-one"),
        ("OC(=O)c1ccc(cc1)N1C(=O)c2ccccc2C1=O", "4-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)benzoic acid"),
        ("OC(=O)Cn1ccccc1=O", "[2-oxopyridin-1(2H)-yl]acetic acid"),
        // 陰イオンの 2 つの基は、エステルの語と紛れないように N を書く
        ("[Na+].CC(C)(C)N(CCC)C(=O)[O-]", "sodium N-tert-butyl-N-propylcarbamate"),
        ("CCOC(=O)N(CC)CCC", "ethyl ethyl(propyl)carbamate"),
        // 接頭語の多い母体 (P-45.2.1)
        ("COc1ccc(cc1)Nc1ccccc1", "4-methoxy-N-phenylaniline"),
        ("Cc1ccc(cc1)COc1ccccc1", "1-methyl-4-(phenoxymethyl)benzene"),
    ]);
}

/// 陽イオン・N-オキシド・環のスルホン・ホスファノン・シラノールの優先名。
#[test]
fn preferred_forms_of_charged_and_oxidized_groups() {
    check(&[
        ("C[N+](C)(C)C.[Cl-]", "N,N,N-trimethylmethanaminium chloride"),
        ("OCC[N+](C)(C)C.[Cl-]", "2-hydroxy-N,N,N-trimethylethan-1-aminium chloride"),
        ("C[N+](C)(C)CCC[N+](C)(C)C", "N1,N1,N1,N3,N3,N3-hexamethylpropane-1,3-bis(aminium)"),
        ("C[N+](C)(C)c1ccccc1", "N,N,N-trimethylanilinium"),
        ("CC(C)=[N+](C)C", "N,N-dimethylpropan-2-iminium"),
        ("C[N+](C)(C)[O-]", "N,N-dimethylmethanamine N-oxide"),
        ("O=S1(=O)CCCC1", "1lambda6-thiolane-1,1-dione"),
        ("O=S1CCCC1", "1lambda4-thiolan-1-one"),
        ("O=S1(=O)c2ccccc2-c2ccccc12", "5H-5lambda6-dibenzo[b,d]thiophene-5,5-dione"),
        ("O=S1(=O)c2ccccc2Nc2ccccc12", "5lambda6-phenothiazine-5,5(10H)-dione"),
        ("OC(=O)c1ccc(cc1)C1CCS(=O)(=O)C1", "4-(1,1-dioxo-1lambda6-thiolan-3-yl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N1CCS(=O)(=O)CC1", "4-(1,1-dioxo-1lambda6-thiomorpholin-4-yl)benzoic acid"),
        ("O=S1(=O)NCCCN1", "1lambda6,2,6-thiadiazinane-1,1-dione"),
        ("O=S1OCCO1", "1,3,2lambda4-dioxathiolan-2-one"),
        ("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenyl-lambda5-phosphanone"),
        ("S=P(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenyl-lambda5-phosphanethione"),
        ("CP(C)(=O)c1ccc(cc1)C(=O)O", "4-(dimethylphosphoryl)benzoic acid"),
        ("C[Si](C)(C)O", "trimethylsilanol"),
        ("C[Si](O)(O)c1ccccc1", "methyl(phenyl)silanediol"),
        ("C[Si](C)(C)n1ccnc1", "1-(trimethylsilyl)-1H-imidazole"),
        ("C[Si](C)(C)C#Cc1ccccc1", "trimethyl(phenylethynyl)silane"),
    ]);
}

/// 倍数命名 (P-51.3)。つなぐ基が対称でないもの、位置の違うものは置換命名のまま。
#[test]
fn multiplicative_names() {
    check(&[
        ("OC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)O", "4,4'-oxydibenzoic acid"),
        ("OC(=O)COCCOCC(=O)O", "2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid"),
        ("c1ccccc1Oc1ccccc1", "1,1'-oxydibenzene"),
        ("c1ccccc1CCc1ccccc1", "1,1'-(ethane-1,2-diyl)dibenzene"),
        ("c1ccccc1C(c1ccccc1)c1ccccc1", "1,1',1''-methanetriyltribenzene"),
        ("c1ccccc1Oc1ccc(cc1)Oc1ccccc1", "1,1'-[1,4-phenylenebis(oxy)]dibenzene"),
        ("Clc1cc(ccc1C(=O)O)Oc1ccc(C(=O)O)c(Cl)c1", "4,4'-oxybis(2-chlorobenzoic acid)"),
        ("CC(C)(c1ccc(O)cc1)c1ccc(O)cc1", "4,4'-(propane-2,2-diyl)diphenol"),
        ("COC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)OC", "dimethyl 4,4'-oxydibenzoate"),
        ("OC(=O)[C@@H](N)CSSC[C@H](N)C(=O)O", "(2R,2'R)-3,3'-disulfanediylbis(2-aminopropanoic acid)"),
        ("CC(=O)NCCNC(C)=O", "N,N'-(ethane-1,2-diyl)diacetamide"),
        ("OCCN(CCO)CCO", "2,2',2''-nitrilotri(ethan-1-ol)"),
        ("OCc1ccc(CO)cc1", "(1,4-phenylene)dimethanol"),
        ("Oc1ccc(cc1)/C=C/c1ccc(O)cc1", "4,4'-[(1E)-ethene-1,2-diyl]diphenol"),
        ("OC(=O)c1ccc(cc1)/N=N/c1ccc(cc1)C(=O)O", "4,4'-[(E)-diazenediyl]dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)c1ccc(cc1)C(=O)O", "4,4'-(acetylazanediyl)dibenzoic acid"),
        ("OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O", "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid"),
        ("OC(=O)c1ccc(cc1)COc1ccc(cc1)C(=O)O", "4-[(4-carboxyphenoxy)methyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)Oc1cccc(c1)C(=O)O", "3-(4-carboxyphenoxy)benzoic acid"),
    ]);
}

/// ヘテロの単位が 4 つ以上ある鎖の骨格置換命名 (P-51.4) と、同じ酸の多価アルコールのエステル (P-65.6.3.3.2)。
#[test]
fn replacement_chains_and_polyol_esters() {
    check(&[
        ("COCCOCCOCCOCC", "2,5,8,11-tetraoxatridecane"),
        ("OCCOCCOCCOCCOCCO", "3,6,9,12-tetraoxatetradecane-1,14-diol"),
        ("NCCOCCOCCOCCOCCC(=O)O", "1-amino-3,6,9,12-tetraoxapentadecan-15-oic acid"),
        ("COCCOCCOCCOCCNC(=O)c1ccccc1", "N-(2,5,8,11-tetraoxatridecan-13-yl)benzamide"),
        ("OC(=O)CSCCSCCCSCCSCC(=O)O", "3,6,10,13-tetrathiapentadecane-1,15-dioic acid"),
        ("C[SiH2]C[SiH2]C[SiH2]CSCC", "8-thia-2,4,6-trisiladecane"),
        ("CSCCSCCSC", "1-(methylsulfanyl)-2-{[2-(methylsulfanyl)ethyl]sulfanyl}ethane"),
        ("OC(=O)c1ccc(cc1)OCCOCCOCCOCCOCCOc1ccc(cc1)C(=O)O", "4,4'-[(3,6,9,12-tetraoxatetradecane-1,14-diyl)bis(oxy)]dibenzoic acid"),
        ("CC(=O)OCCOC(C)=O", "ethane-1,2-diyl diacetate"),
        ("CCCC(=O)OCC(OC(=O)CCC)COC(=O)CCC", "propane-1,2,3-triyl tributanoate"),
        ("CC(=O)OCCOCCOC(C)=O", "oxydi(ethane-2,1-diyl) diacetate"),
        ("CC(=O)Oc1ccc(cc1)C(C)(C)c1ccc(OC(C)=O)cc1", "propane-2,2-diyldi(4,1-phenylene) diacetate"),
        ("CC(=O)OCCOC(=O)CC", "2-(acetyloxy)ethyl propanoate"),
    ]);
}

/// 3 つ以上の環の環集合 (P-28.3)、spirobi (P-24.3)、トリアゼン・アゾキシ・ニトロン (P-68.3.1)。
#[test]
fn longer_assemblies_and_nitrogen_chains() {
    check(&[
        ("c1ccc(cc1)-c1ccc(cc1)-c1ccccc1", "1,1':4',1''-terphenyl"),
        ("OC(=O)c1ccc(cc1)-c1cccc(c1)-c1ccc(cc1)C(=O)O", "[1,1':3',1''-terphenyl]-4,4''-dicarboxylic acid"),
        ("c1ccnc(c1)-c1cccc(n1)-c1ccccn1", "2,2':6',2''-terpyridine"),
        ("c1ccc(cc1)-c1cc(cc(c1)-c1ccccc1)-c1ccccc1", "5'-phenyl-1,1':3',1''-terphenyl"),
        ("OC(=O)c1c(-c2ccccc2)cccc1-c1ccccc1", "[1,1':3',1''-terphenyl]-2'-carboxylic acid"),
        ("c1csc(c1)-c1ccc(s1)-c1ccc(s1)-c1cccs1", "2,2':5',2'':5'',2'''-quaterthiophene"),
        ("C1CCCCC1C1CCC(CC1)C1CCCCC1", "1,1':4',1''-tercyclohexane"),
        ("c1ccc(cc1)-c1cccc(c1)-c1cncc(c1)-c1cccc(c1)-c1ccccc1", "3,5-di([1,1'-biphenyl]-3-yl)pyridine"),
        ("c1ccc2c(c1)C1(c3ccccc3-2)c2ccccc2-c2ccccc21", "9,9'-spirobi[fluorene]"),
        ("O1c2ccccc2OC12Oc1ccccc1O2", "2,2'-spirobi[[1,3]benzodioxole]"),
        ("CN(C)N=Nc1ccc(cc1)C(N)=O", "4-(3,3-dimethyltriaz-1-en-1-yl)benzamide"),
        ("CN(N=Nc1ccccc1)c1ccc(cc1)C(N)=O", "4-(1-methyl-3-phenyltriaz-2-en-1-yl)benzamide"),
        ("c1ccccc1NN=Nc1ccccc1", "1,3-diphenyltriaz-1-ene"),
        ("c1ccccc1/N=[N+](\\[O-])c1ccccc1", "(Z)-diphenyldiazene oxide"),
        ("c1ccccc1N=[N+]([O-])c1ccc(cc1)Cl", "1-(4-chlorophenyl)-2-phenyldiazene 1-oxide"),
        ("c1ccccc1C=[N+]([O-])C(C)(C)C", "N-tert-butyl-1-phenylmethanimine N-oxide"),
        ("OC(=O)CC(Cl)C(=O)O", "chlorobutanedioic acid"),
        ("O=C(c1ccccc1)C(=O)c1ccccc1", "diphenylethanedione"),
        ("C/1=C/[C@@H](CCCCC1)CC[C@@H]1/C=C/CCCCC1", "(1Z,3S)-3-{2-[(1R,2E)-cyclooct-2-en-1-yl]ethyl}cyclooct-1-ene"),
    ]);
}

/// 無機酸のエステル・酸ハロゲン化物 (P-67.1)、アシルシアニド、オキサミド、ジシラン、ジアゾニウム、ニトリルオキシド。
#[test]
fn functional_parents_of_inorganic_acids() {
    check(&[
        ("S=C1CSC(=S)N1", "1,3-thiazolidine-2,4-dithione"),
        ("CC(=S)CC(C)=S", "pentane-2,4-dithione"),
        ("CP(=O)(Cl)Cl", "methylphosphonic dichloride"),
        ("CP(C)(=O)Cl", "dimethylphosphinic chloride"),
        ("CN(C)P(=O)(Cl)Cl", "N,N-dimethylphosphoramidic dichloride"),
        ("COP(=O)(Cl)Cl", "methyl phosphorodichloridate"),
        ("CCOP(=O)(Cl)OCC", "diethyl phosphorochloridate"),
        ("CCOP(=S)(Cl)OCC", "O,O-diethyl phosphorochloridothioate"),
        ("CCP(=S)(CC)Cl", "diethylphosphinothioic chloride"),
        ("FC(F)(F)S(=O)(=O)OS(=O)(=O)C(F)(F)F", "bis(trifluoromethanesulfonic) anhydride"),
        ("Cc1ccc(cc1)S(=O)(=O)OS(=O)(=O)c1ccc(C)cc1", "bis(4-methylbenzene-1-sulfonic) anhydride"),
        ("CCCCON=O", "butyl nitrite"),
        ("[O-][N+](=O)OCC(CO[N+](=O)[O-])O[N+](=O)[O-]", "propane-1,2,3-triyl trinitrate"),
        ("[O-][N+](=O)OCCNC(=O)c1cccnc1", "2-(pyridine-3-carboxamido)ethyl nitrate"),
        ("O=C(C#N)c1c[nH]c2ccccc12", "1H-indole-3-carbonyl cyanide"),
        ("CC(O)=NNc1ccccc1", "N-phenylethanehydrazonic acid"),
        ("CCC(=N)S", "propanimidothioic acid"),
        ("NC(=O)C(=O)O", "oxamic acid"),
        ("OC(=O)C(=O)Nc1ccccc1", "anilino(oxo)acetic acid"),
        ("CNC(=O)C(=O)Nc1ccccc1", "N1-methyl-N2-phenylethanediamide"),
        ("O=C(Cl)C(=O)Cl", "oxalyl dichloride"),
        ("CCOP(=S)(OCC)Oc1ccc(cc1)C(=O)O", "4-[(diethoxyphosphorothioyl)oxy]benzoic acid"),
        ("CP(C)(=S)c1ccc(cc1)C(=O)O", "4-(dimethylphosphinothioyl)benzoic acid"),
        ("C[N+](C)(C)NCCC(=O)O", "2-(2-carboxyethyl)-1,1,1-trimethylhydrazin-1-ium"),
        ("C[Si](C)(C)[Si](C)(C)C", "hexamethyldisilane"),
        ("C[Si](C)(C)[Si](C)(C)c1ccccc1", "1,1,1,2,2-pentamethyl-2-phenyldisilane"),
        ("CSSSC", "dimethyltrisulfane"),
        ("CSSC", "(methyldisulfanyl)methane"),
        ("COc1ccc(cc1)[N+]#N", "4-methoxybenzene-1-diazonium"),
        ("CC#[N+][O-]", "acetonitrile oxide"),
    ]);
}

/// 縮合位置の主特性基の付加水素 (P-31.1.4.3.4)、カルボジイミド、対称な二酸の混合エステル、シランアミン。
#[test]
fn angular_suffixes_and_symmetric_diesters() {
    check(&[
        ("C1CCCC2(CCCCC12)O", "octahydronaphthalen-4a(2H)-ol"),
        ("OC(=O)C12CCCCC1NCC2", "octahydro-3aH-indole-3a-carboxylic acid"),
        ("OCC12CCCN1CCC2", "[tetrahydro-1H-pyrrolizin-7a(5H)-yl]methanol"),
        ("OC12CCCCC1(O)CCCC2", "octahydronaphthalene-4a,8a-diol"),
        ("c1ccc2c(c1)CCC1(O)CCCCC21", "5,6,7,8,9,10-hexahydrophenanthren-8a(4bH)-ol"),
        ("C[C@]12CC[C@H]3[C@@H](CC[C@]4(O)C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O", "(3S,5S,8S,9S,10R,13S,14S,17S)-10,13-dimethylhexadecahydro-5H-cyclopenta[a]phenanthrene-3,5,17-triol"),
        ("CC(C)N=C=NC(C)C", "di(propan-2-yl)methanediimine"),
        ("CCN=C=NC(C)C", "N-ethyl-N'-(propan-2-yl)methanediimine"),
        ("ClC(Cl)=O", "carbonyl dichloride"),
        ("CN(C)S(=O)(=O)Cl", "N,N-dimethylsulfamoyl chloride"),
        ("COC(=O)CCC(=O)OCC", "ethyl methyl butanedioate"),
        ("COC(=O)CC(C)C(=O)OCC", "1-ethyl 4-methyl 2-methylbutanedioate"),
        ("COC(=O)c1cccc(c1)C(=O)OCC", "ethyl methyl benzene-1,3-dicarboxylate"),
        ("C[Si](C)(C)N[Si](C)(C)C", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine"),
        ("CCN(CC)[Si](C)(C)C", "N,N-diethyl-1,1,1-trimethylsilanamine"),
    ]);
}

/// スルホキシイミン、立体のあるスルフィンアミドと N-オキシド、リン酸のアミド、ヒドラジンカルボニル、-uide。
#[test]
fn sulfoximines_phosphoric_amides_and_uides() {
    check(&[
        ("CS(C)(=O)=NC1=CC=CC=C1", "dimethyl(phenylimino)-lambda6-sulfanone"),
        ("C[S@](=O)(=N)c1ccccc1", "(R)-imino(methyl)(phenyl)-lambda6-sulfanone"),
        ("CS(C)(=O)=NC1=CC=C(C=C1)C(=O)O", "4-{[dimethyl(oxo)-lambda6-sulfanylidene]amino}benzoic acid"),
        ("CS(C)(=O)=NC(=O)C1=CC=CC=C1", "N-[dimethyl(oxo)-lambda6-sulfanylidene]benzamide"),
        ("CS(C)(=O)=NS(=O)(=O)C1=CC=CC=C1", "N-[dimethyl(oxo)-lambda6-sulfanylidene]benzenesulfonamide"),
        ("CC(c1ccc(nc1)C(F)(F)F)S(C)(=O)=NC#N", "(methyl(oxo){1-[6-(trifluoromethyl)pyridin-3-yl]ethyl}-lambda6-sulfanylidene)cyanamide"),
        ("C[S@](=O)(=NC(=O)OC(C)(C)C)c1ccccc1", "tert-butyl [(R)-methyl(oxo)(phenyl)-lambda6-sulfanylidene]carbamate"),
        ("c1ccccc1P(c1ccccc1)(c1ccccc1)=NC(=O)C", "N-(triphenyl-lambda5-phosphanylidene)acetamide"),
        ("CC(C)(C)[S@@](=O)N", "(R)-2-methylpropane-2-sulfinamide"),
        ("C[C@H](N[S@@](=O)C(C)(C)C)c1ccccc1", "(S)-2-methyl-N-[(1S)-1-phenylethyl]propane-2-sulfinamide"),
        ("CCO[S@](=O)c1ccc(C)cc1", "ethyl (S)-4-methylbenzene-1-sulfinate"),
        ("CC[N@+](C)([O-])C1=CC=CC=C1", "(S)-N-ethyl-N-methylaniline N-oxide"),
        ("C[N@+](CC)(CC=C)C1=CC=CC=C1", "(S)-N-ethyl-N-methyl-N-(prop-2-en-1-yl)anilinium"),
        ("NNC(=O)C1=CC=CC=C1C(=O)O", "2-(hydrazinecarbonyl)benzoic acid"),
        ("CNNC(=O)C1=CC=C(C=C1)C(=O)O", "4-(2-methylhydrazine-1-carbonyl)benzoic acid"),
        ("NNS(=O)(=O)C1=CC=C(C=C1)C(=O)O", "4-(hydrazinesulfonyl)benzoic acid"),
        ("CN(C)P(=O)(N(C)C)N(C)C", "hexamethylphosphoric triamide"),
        ("ClCCN(CCCl)P(=O)(N)O", "N,N-bis(2-chloroethyl)phosphorodiamidic acid"),
        ("CP(=O)(NC)N(C)C", "N,N,N',P-tetramethylphosphonic diamide"),
        ("O=P(N)(c1ccccc1)c1ccccc1", "P,P-diphenylphosphinic amide"),
        ("O[As](=O)(O)CC(=O)O", "arsonoacetic acid"),
        ("C[As](C)(=O)O", "dimethylarsinic acid"),
        ("C[Si](C)(C)C#N", "trimethylsilanecarbonitrile"),
        ("C[B-]1(C)CCCCC1", "1,1-dimethylborinan-1-uide"),
        ("F[B-]1(F)n2cccc2C=C2C=CC=[N+]12", "5,5-difluoro-5H-4lambda5-dipyrrolo[1,2-c:2',1'-f][1,3,2]diazaborinin-4-ylium-5-uide"),
    ]);
}

/// ヘテロ原子の母体の倍数命名、シロキサン、文字の同じ接頭語の並べ方 (P-14.5.2)。
#[test]
fn multiplied_hetero_parents_and_siloxanes() {
    check(&[
        ("c1ccccc1P(c1ccccc1)CCP(c1ccccc1)c1ccccc1", "(ethane-1,2-diyl)bis(diphenylphosphane)"),
        ("C[Si](C)(C)c1ccc(cc1)[Si](C)(C)C", "(1,4-phenylene)bis(trimethylsilane)"),
        ("c1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)CCCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-].[Br-]", "(butane-1,4-diyl)bis(triphenylphosphanium) dibromide"),
        ("OP(=O)(O)CN(CP(=O)(O)O)CP(=O)(O)O", "[nitrilotris(methylene)]tris(phosphonic acid)"),
        ("OP(=O)(O)C(O)(C)P(=O)(O)O", "(1-hydroxyethane-1,1-diyl)bis(phosphonic acid)"),
        ("CCOP(=O)(OCC)CCP(=O)(OCC)OCC", "tetraethyl (ethane-1,2-diyl)bis(phosphonate)"),
        ("OB(O)c1ccc(cc1)B(O)O", "(1,4-phenylene)bis(boronic acid)"),
        ("CCNC(=O)NCCNC(=O)NCC", "N,N''-(ethane-1,2-diyl)bis(N'-ethylurea)"),
        ("CN(C)C(=O)Nc1cccc(c1)NC(=O)N(C)C", "N',N'''-(1,3-phenylene)bis(N,N-dimethylurea)"),
        ("N=C(N)NCCCCNC(=N)N", "N,N'''-(butane-1,4-diyl)diguanidine"),
        ("CC(C)(C)OC(=O)NCCNC(=O)OC(C)(C)C", "di-tert-butyl (ethane-1,2-diyl)dicarbamate"),
        ("CNC(=O)OCCOC(=O)NC", "ethane-1,2-diyl bis(methylcarbamate)"),
        ("OP(=O)(O)OCCCOP(=O)(O)O", "propane-1,3-diyl bis(dihydrogen phosphate)"),
        ("C[Si](C)(C)O[Si](C)(C)C", "hexamethyldisiloxane"),
        ("C[Si](O[Si](C)(C)C)(O[Si](C)(C)C)O[Si](C)(C)C", "1,1,1,3,5,5,5-heptamethyl-3-[(trimethylsilyl)oxy]trisiloxane"),
        ("C[Si](C)(O)O[Si](C)(C)O", "1,1,3,3-tetramethyldisiloxane-1,3-diol"),
        ("C[Si](C)(C)O[Si](C)(C)CC[Si](O)(O)O", "[2-(pentamethyldisiloxanyl)ethyl]silanetriol"),
        ("CCC(C)c1ccc(cc1)CC(C)CC", "1-(butan-2-yl)-4-(2-methylbutyl)benzene"),
        ("ClCCc1cc2cc[nH]c2cc1C(C)Cl", "6-(1-chloroethyl)-5-(2-chloroethyl)-1H-indole"),
        ("CC(C)CCNc1ccc(cc1)CC(C)CC", "4-(2-methylbutyl)-N-(3-methylbutyl)aniline"),
    ]);
}

/// λ 標記の環 (縮合環・スピロ環も)、環の P, S, Se の上の接尾語、λ 原子の母体、ニトロール酸。
#[test]
fn lambda_rings_and_parents() {
    check(&[
        ("O=P1(OC)Oc2ccccc2O1", "2-methoxy-2H-1,3,2lambda5-benzodioxaphosphol-2-one"),
        ("O=P1(Cl)Oc2ccccc2O1", "2-chloro-2H-1,3,2lambda5-benzodioxaphosphol-2-one"),
        ("CN=S1(=O)C=CC=C1", "1-(methylimino)-1H-1lambda6-thiophen-1-one"),
        ("CN=S1(=O)CCCC1", "1-(methylimino)-1lambda6-thiolan-1-one"),
        ("CN=S1CCCC1", "1-(methylimino)-1lambda4-thiolane"),
        ("c1ccc2c(c1)C(=O)OI2(C)C", "1,1-dimethyl-1lambda5,2-benziodoxol-3(1H)-one"),
        ("O=I1OC(=O)c2ccccc12", "1-oxo-1lambda5,2-benziodoxol-3(1H)-one"),
        ("CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc12", "3-oxo-1lambda5,2-benziodoxole-1,1,1(3H)-triyl triacetate"),
        ("OI1OC(=O)c2ccccc12", "1-hydroxy-1lambda3,2-benziodoxol-3(1H)-one"),
        ("FC(F)(F)I1OC(C)(C)c2ccccc12", "3,3-dimethyl-1-(trifluoromethyl)-1,3-dihydro-1lambda3,2-benziodoxole"),
        ("N=S1(=O)NC(=O)c2ccccc12", "1-imino-1H-1lambda6,2-benzothiazole-1,3(2H)-dione"),
        ("CP1(=O)CCc2ccccc12", "1-methyl-2,3-dihydro-1H-1lambda5-phosphindol-1-one"),
        ("O=P1(c2ccccc2)Oc2ccccc2-c2ccccc12", "6-phenyl-6H-6lambda5-dibenzo[c,e][1,2]oxaphosphinin-6-one"),
        ("ClP1(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=N1", "hexachloro-1,3,5,2lambda5,4lambda5,6lambda5-triazatriphosphinine"),
        ("C1CCC2(CC1)OI(C)c1ccccc12", "1-methyl-1H-1lambda3-spiro[[1,2]benziodoxole-3,1'-cyclohexane]"),
        ("O=S1(=NC)c2ccccc2C=C1", "1-(methylimino)-1H-1lambda6-benzothiophen-1-one"),
        ("CS1(C)CCCC1", "1,1-dimethyl-1lambda4-thiolane"),
        ("O=P1(O)OCCCO1", "2-hydroxy-1,3,2lambda5-dioxaphosphinan-2-one"),
        ("OP1OCCO1", "1,3,2-dioxaphospholan-2-ol"),
        ("OB1OCc2ccccc12", "1,3-dihydro-2,1-benzoxaborol-1-ol"),
        ("OB1OC(=O)c2ccccc12", "1-hydroxy-2,1-benzoxaborol-3(1H)-one"),
        ("COP1(=S)OCCO1", "2-methoxy-1,3,2lambda5-dioxaphospholane-2-thione"),
        ("O=P1(N(CCCl)CCCl)NCCCO1", "2-[bis(2-chloroethyl)amino]-1,3,2lambda5-oxazaphosphinan-2-one"),
        ("C[Si]1(O)CCCC1", "1-methylsilolan-1-ol"),
        ("O=P1(O)OC[C@H]2O[C@@H](n3cnc4c(N)ncnc43)[C@H](O)[C@@H]2O1", "(4aR,6R,7R,7aS)-6-(6-amino-9H-purin-9-yl)-2,7-dihydroxytetrahydro-2H,4H-2lambda5-furo[3,2-d][1,3,2]dioxaphosphinin-2-one"),
        ("N=S1(=O)CCOCC1", "4-imino-1,4lambda6-oxathian-4-one"),
        ("N=S1(=O)CCNCC1", "1-imino-1lambda6-thiomorpholin-1-one"),
        ("CC1(C)COP(=O)(c2ccccc2)OC1", "5,5-dimethyl-2-phenyl-1,3,2lambda5-dioxaphosphinan-2-one"),
        ("CN1CCN(C)P1(=O)Cl", "2-chloro-1,3-dimethyl-1,3,2lambda5-diazaphospholidin-2-one"),
        ("c1ccccc1P1(=O)CCCC1", "1-phenyl-1lambda5-phospholan-1-one"),
        ("COP1(OC)(OC)OC(C)=C(C)O1", "2,2,2-trimethoxy-4,5-dimethyl-2H-1,3,2lambda5-dioxaphosphole"),
        ("O=[Se]1CCCC1", "1lambda4-selenolan-1-one"),
        ("CC1(C)OB(O)OC1(C)C", "tetramethyl-1,3,2-dioxaborolan-2-ol"),
        ("CI1OC2(CCCCC2)c2ccccc12", "1-methyl-1H-1lambda3-spiro[[1,2]benziodoxole-3,1'-cyclohexane]"),
        ("O=S1(=O)CCC2(CC1)CNC2", "7lambda6-thia-2-azaspiro[3.5]nonane-7,7-dione"),
        ("O=S1(=O)CCC2(CC1)OCCO2", "1,4-dioxa-8lambda6-thiaspiro[4.5]decane-8,8-dione"),
        ("O=C1Nc2ccccc2C12CCS(=O)(=O)CC2", "1H-1'lambda6-spiro[indole-3,4'-thiane]-1',1',2-trione"),
        ("C1COP2(O1)(OCCO2)c1ccccc1", "5-phenyl-1,4,6,9-tetraoxa-5lambda5-phosphaspiro[4.4]nonane"),
        ("O=P1(O)OCC2(CO1)COP(=O)(O)OC2", "3,9-dihydroxy-2,4,8,10-tetraoxa-3lambda5,9lambda5-diphosphaspiro[5.5]undecane-3,9-dione"),
        ("O=S1OCC2(CO1)COS(=O)OC2", "2,4,8,10-tetraoxa-3lambda4,9lambda4-dithiaspiro[5.5]undecane-3,9-dione"),
        ("O=C1c2ccccc2S(=O)(=O)N1C1CCCCC1", "2-cyclohexyl-1H-1lambda6,2-benzothiazole-1,1,3(2H)-trione"),
        ("O=S1(=O)NC(=O)C2(CCCCC2)c2ccccc12", "2H-1lambda6-spiro[[1,2]benzothiazine-4,1'-cyclohexane]-1,1,3-trione"),
        ("FS(F)(F)(F)(F)c1ccc(N)cc1", "4-(pentafluoro-lambda6-sulfanyl)aniline"),
        ("FS(F)(F)(F)(F)c1ccccc1", "pentafluoro(phenyl)-lambda6-sulfane"),
        ("FS(F)(F)(F)(F)c1ccccn1", "2-(pentafluoro-lambda6-sulfanyl)pyridine"),
        ("CC(=O)OI(OC(C)=O)c1ccccc1", "phenyl-lambda3-iodanediyl diacetate"),
        ("c1ccccc1[I+]c1ccccc1.[Cl-]", "diphenyliodanium chloride"),
        ("O=I(=O)c1ccccc1C(=O)O", "2-iodylbenzoic acid"),
        ("O=Ic1ccccc1C", "1-iodosyl-2-methylbenzene"),
        ("CS(C)=Nc1ccccc1", "S,S-dimethyl-N-phenyl-lambda4-sulfanimine"),
        ("CCS(=O)(=O)CC", "(ethanesulfonyl)ethane"),
        ("FC(F)(F)I(Cl)Cl", "dichloro(trifluoromethyl)-lambda3-iodane"),
        ("CC(C)(C)N=S=NC(C)(C)C", "di-tert-butyl-lambda4-sulfanediimine"),
        ("CC(C)(C)N=S=O", "(tert-butylimino)-lambda4-sulfanone"),
        ("c1ccccc1S(F)(F)F", "trifluoro(phenyl)-lambda4-sulfane"),
        ("C[Bi](=O)(C)C", "trimethyl-lambda5-bismuthanone"),
        ("CCC(=NO)[N+](=O)[O-]", "N-hydroxy-1-nitropropan-1-imine"),
        ("CC(=O)N=O", "1-nitrosoethan-1-one"),
        ("S1=CN=CC=C1", "1lambda4,3-thiazine"),
        ("[SH2]1C=CC=C1", "1H-1lambda4-thiophene"),
        ("S1=CN=C2C(=C1)N=CC=C2", "3lambda4-pyrido[3,2-d][1,3]thiazine"),
        ("C12=C(OS3(O1)OC1=C(O3)C=CC=C1)C=CC=C2", "2lambda4,2'-spirobi[[1,3,2]benzodioxathiole]"),
        ("C[P-](C)(C)C", "tetramethylphosphanuide"),
        ("[PH-]12CCC(CC1)CC2", "1-phosphabicyclo[2.2.2]octan-1-uide"),
        ("S(=O)(=O)=NC", "(methylimino)-lambda6-sulfanedione"),
        ("O=P(=O)c1ccccc1", "phenyl-lambda5-phosphanedione"),
        ("OI(O)c1ccccc1", "phenyl-lambda3-iodanediol"),
    ]);
}

/// 3 価のリンの酸・エステル・アミド・ハロゲン化物 (P-67.1) と、P-H のあるホスフィン酸。
#[test]
fn trivalent_phosphorus() {
    check(&[
        ("OP(O)c1ccccc1", "phenylphosphonous acid"),
        ("COP(OC)c1ccccc1", "dimethyl phenylphosphonite"),
        ("COP(OC)OC", "trimethyl phosphite"),
        ("CC(C)N(C(C)C)P(OCCC#N)OC", "2-cyanoethyl methyl N,N-di(propan-2-yl)phosphoramidite"),
        ("c1ccc(cc1)P(O)c1ccccc1", "diphenylphosphinous acid"),
        ("CCOP(c1ccccc1)c1ccccc1", "ethyl diphenylphosphinite"),
        ("ClP(Cl)c1ccccc1", "phenylphosphonous dichloride"),
        ("ClP(c1ccccc1)c1ccccc1", "diphenylphosphinous chloride"),
        ("CN(C)P(N(C)C)N(C)C", "hexamethylphosphorous triamide"),
        ("c1ccccc1OP(Oc1ccccc1)Oc1ccccc1", "triphenyl phosphite"),
        ("CCO[PH](=O)OCC", "diethyl phosphonate"),
        ("O=[PH](O)c1ccccc1", "phenylphosphinic acid"),
        ("O=[PH](OCC)c1ccccc1", "ethyl phenylphosphinate"),
        ("ClP(Cl)Cl", "trichlorophosphane"),
        ("CCOP(Cl)OCC", "diethyl phosphorochloridite"),
        ("CC(C)N(C(C)C)P(Cl)OCCC#N", "2-cyanoethyl N,N-di(propan-2-yl)phosphoramidochloridite"),
        ("CC[Si](CC)(CC)S", "triethylsilanethiol"),
        ("C[GeH2]S", "methylgermanethiol"),
        ("CN(C)P(Cl)N(C)C", "N,N,N',N'-tetramethylphosphorodiamidous chloride"),
        ("CN(C)P(Cl)Cl", "N,N-dimethylphosphoramidous dichloride"),
        ("CC(C)N(C(C)C)P(OCCC#N)N(C(C)C)C(C)C", "2-cyanoethyl N,N,N',N'-tetra(propan-2-yl)phosphorodiamidite"),
        ("CCSP(SCC)SCC", "S,S,S-triethyl phosphorotrithioite"),
        ("CN(C)P(c1ccccc1)c1ccccc1", "N,N-dimethyl-P,P-diphenylphosphinous amide"),
        ("CP(N(C)C)N(C)C", "N,N,N',N',P-pentamethylphosphonous diamide"),
        ("OP(O)O", "phosphorous acid"),
        ("OPO", "phosphonous acid"),
        ("CP(C)[O-].[Na+]", "sodium dimethylphosphinite"),
        ("COP(O)OC", "dimethyl hydrogen phosphite"),
        ("CC1(C)OP(Cl)OC1(C)C", "2-chloro-4,4,5,5-tetramethyl-1,3,2-dioxaphospholane"),
        ("OP=O", "hydroxy(oxo)phosphane"),
    ]);
}

/// von Baeyer 名の成分の λ はスピロ名の中に残す (先頭に出すと読み戻せない)。
#[test]
fn lambda_inside_spiro_component() {
    check(&[("CCCN1C=C(C=N1)C(=O)NS2(=NC(=O)C3=CC4=C(C=C3)OC[C@]5(CCCC6=C5C=CC(=C6)Cl)CN4C[C@]78CC7[C@H]8[C@H](/C=C/C[C@@H](C2)C)OC)=O", "N-[(2S,12S,14E,16S,16aR,17aR)-6'-chloro-16-methoxy-12-methyl-8,10-dioxo-3',4',11,12,13,16,16a,17-octahydro-1H,2'H,3H,8H,18H-10lambda6-spiro[[5,7]etheno-17,17a-methanocyclopropa[i][1,4]oxazepino[3,4-f][1,2,7]thiadiazacyclohexadecine-2,1'-naphthalen]-10-yl]-1-propyl-1H-pyrazole-4-carboxamide")]);
}

/// チオ炭酸のエステル・塩 (キサントゲン酸塩)、チウラムジスルフィド、クロロギ酸の硫黄類縁体。
#[test]
fn thiocarbonates_and_thiurams() {
    check(&[
        ("CCOC(=S)SC", "O-ethyl S-methyl carbonodithioate"),
        ("CCOC(=S)S", "O-ethyl hydrogen carbonodithioate"),
        ("CC(C)OC(=S)[S-].[Na+]", "sodium O-(propan-2-yl) carbonodithioate"),
        ("CCOC(=S)[S-].[K+]", "potassium O-ethyl carbonodithioate"),
        ("CCSC(=S)[S-].[Na+]", "sodium ethyl carbonotrithioate"),
        ("[S-]C(=S)[S-].[Na+].[Na+]", "disodium carbonotrithioate"),
        ("CN(C)C(=S)SSC(=S)N(C)C", "N1,N1,N3,N3-tetramethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide"),
        ("CCN(CC)C(=S)SSC(=S)N(CC)CC", "N1,N1,N3,N3-tetraethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide"),
        ("S=C(SSC(=S)N1CCCCC1)N1CCCCC1", "piperidine-1-carbothioic dithioperoxyanhydride"),
        ("CN(C)C(=S)SC(=S)N(C)C", "N1,N1,N3,N3-tetramethyl-1,2,3-trithiodicarbonic diamide"),
        ("COC(=S)Cl", "O-methyl carbonochloridothioate"),
        ("CCSC(=O)Cl", "S-ethyl carbonochloridothioate"),
        ("S=C(Cl)Oc1ccccc1", "O-phenyl carbonochloridothioate"),
        ("CCSC(=S)Cl", "ethyl carbonochloridodithioate"),
        ("CSC(=O)OC", "O,S-dimethyl carbonothioate"),
    ]);
}

/// 硫酸ジアミド、チオスルホン酸エステル、亜硫酸エステル、二炭酸エステル、カルバモイルの擬ハロゲン化物。
#[test]
fn sulfuric_diamides_and_thiosulfonates() {
    check(&[
        ("CNS(=O)(=O)NC", "N,N'-dimethylsulfuric diamide"),
        ("CN(C)S(=O)(=O)N(C)C", "tetramethylsulfuric diamide"),
        ("CN(C)S(=O)(=O)NCc1ccccc1", "N'-benzyl-N,N-dimethylsulfuric diamide"),
        ("NS(N)(=O)=O", "sulfuric diamide"),
        ("NS(=O)(=O)NCCC(=O)O", "3-(sulfamoylamino)propanoic acid"),
        ("NS(=O)(=O)NCCO", "N-(2-hydroxyethyl)sulfuric diamide"),
        ("CNS(=O)NC", "N,N'-dimethylsulfurous diamide"),
        ("CN(C)S(=O)(=O)NC(=O)c1ccccc1", "N-(dimethylsulfamoyl)benzamide"),
        ("O=S(=O)(Nc1ccccc1)N1CCCC1", "N-phenylpyrrolidine-1-sulfonamide"),
        ("COS(=O)OC", "dimethyl sulfite"),
        ("CCOS(=O)Oc1ccccc1", "ethyl phenyl sulfite"),
        ("COS(=O)(=O)Cl", "methyl sulfurochloridate"),
        ("CSS(C)(=O)=O", "S-methyl methanesulfonothioate"),
        ("CCSS(=O)c1ccccc1", "S-ethyl benzenesulfinothioate"),
        ("Cc1ccc(cc1)S(=O)(=O)SCCN", "S-(2-aminoethyl) 4-methylbenzene-1-sulfonothioate"),
        ("CS(=O)(=O)SCCSS(C)(=O)=O", "S-{2-[(methanesulfonyl)sulfanyl]ethyl} methanesulfonothioate"),
        ("CS(=O)(=O)[S-].[Na+]", "sodium methanesulfonothioate"),
        ("CS(=O)(=O)S", "methanesulfonothioic S-acid"),
        ("NC(=O)[S-].[Na+]", "sodium carbamothioate"),
        ("CN(C)C(=O)[S-].[K+]", "potassium dimethylcarbamothioate"),
        ("NC(O)=S", "carbamothioic O-acid"),
        ("NC(=O)S", "carbamothioic S-acid"),
        ("O=C(OC(=O)OC(C)(C)C)OC(C)(C)C", "di-tert-butyl dicarbonate"),
        ("CCOC(=O)OC(=O)OC", "ethyl methyl dicarbonate"),
        ("CS(=O)(=O)C#N", "methanesulfonyl cyanide"),
        ("NC(=O)N=C=O", "carbamoyl isocyanate"),
        ("CCN(CC)C(=O)N=C=O", "diethylcarbamoyl isocyanate"),
        ("CCNC(=O)N=[N+]=[N-]", "ethylcarbamoyl azide"),
        ("O=C(N=C=O)N1CCCC1", "pyrrolidine-1-carbonyl isocyanate"),
    ]);
}

/// ヒドラジン・ジアゼンのジカルボン酸誘導体 (DEAD)、ジアゼンカルボン酸誘導体、ビウレット。
#[test]
fn dinitrogen_carboxylic_and_biurets() {
    check(&[
        ("CCOC(=O)N=NC(=O)OCC", "diethyl diazene-1,2-dicarboxylate"),
        ("CC(C)OC(=O)/N=N/C(=O)OC(C)C", "di(propan-2-yl) (E)-diazene-1,2-dicarboxylate"),
        ("CN(C)C(=O)N=NC(=O)N(C)C", "N1,N1,N2,N2-tetramethyldiazene-1,2-dicarboxamide"),
        ("CCOC(=O)NNC(=O)OCC", "diethyl hydrazine-1,2-dicarboxylate"),
        ("CCOC(=O)NNC(=O)OC(C)(C)C", "1-tert-butyl 2-ethyl hydrazine-1,2-dicarboxylate"),
        ("CCOC(=O)N(C)NC(=O)OC(C)(C)C", "2-tert-butyl 1-ethyl 1-methylhydrazine-1,2-dicarboxylate"),
        ("CCOC(=O)N(NC(=O)OCC)c1ccccc1", "diethyl 1-phenylhydrazine-1,2-dicarboxylate"),
        ("CNC(=S)NNC(=S)NC", "N1,N2-dimethylhydrazine-1,2-dicarbothioamide"),
        ("O=C(NNC(=O)Nc1ccccc1)Nc1ccccc1", "N1,N2-diphenylhydrazine-1,2-dicarboxamide"),
        ("NC(=O)NNC(N)=O", "hydrazine-1,2-dicarboxamide"),
        ("NC(=O)N=NC(N)=O", "diazene-1,2-dicarboxamide"),
        ("OC(=O)NNC(=O)O", "hydrazine-1,2-dicarboxylic acid"),
        ("CCOC(=O)N=Nc1ccccc1", "ethyl phenyldiazenecarboxylate"),
        ("NC(=O)N=Nc1ccccc1", "2-phenyldiazenecarboxamide"),
        ("CNC(=O)N=Nc1ccccc1", "N-methyl-2-phenyldiazenecarboxamide"),
        ("S=C(NNc1ccccc1)N=Nc1ccccc1", "N',2-diphenyldiazenecarbothiohydrazide"),
        ("O=C(NNc1ccccc1)N=Nc1ccccc1", "N',2-diphenyldiazenecarbohydrazide"),
        ("O=C(NNC(=O)N1CCCC1)N1CCCC1", "N'-(pyrrolidine-1-carbonyl)pyrrolidine-1-carbohydrazide"),
        ("CCOC(=O)N=Nc1ccc(cc1)C(=O)O", "4-[(ethoxycarbonyl)diazenyl]benzoic acid"),
        ("CCOC(=O)NNC(=O)NC", "ethyl 2-(methylcarbamoyl)hydrazine-1-carboxylate"),
        ("NC(=O)NC(N)=O", "2-imidodicarbonic diamide"),
        ("CNC(=O)NC(N)=O", "N1-methyl-2-imidodicarbonic diamide"),
        ("CNC(=O)NC(=O)NC", "N1,N3-dimethyl-2-imidodicarbonic diamide"),
        ("CN(C)C(=O)N(C)C(=O)Nc1ccccc1", "N1,N1,2-trimethyl-N3-phenyl-2-imidodicarbonic diamide"),
        ("NC(=O)NC(=O)NC(N)=O", "carbonyldiurea"),
        ("CC(=O)NC(=O)NC(N)=O", "N-(carbamoylcarbamoyl)acetamide"),
        ("N#CN=Nc1ccccc1", "phenyldiazenecarbonitrile"),
        ("N#C/N=N/c1ccc(Cl)cc1", "(E)-(4-chlorophenyl)diazenecarbonitrile"),
        ("OC(=O)CNC(=O)NC(N)=O", "[(carbamoylcarbamoyl)amino]acetic acid"),
        ("O=C(NC(=O)N1CCCC1)NC", "N-(methylcarbamoyl)pyrrolidine-1-carboxamide"),
    ]);
}

/// セレノ尿素・セレノアミド・Se-エステル、テルロキサンテン。
#[test]
fn selenium_and_tellurium_analogues() {
    check(&[
        ("O=C([Se]c1ccccc1)c1ccccc1", "Se-phenyl benzenecarboselenoate"),
        ("CC(=O)[Se]C", "Se-methyl ethaneselenoate"),
        ("CC(=O)[Se]CCC(=O)O", "3-(acetylselanyl)propanoic acid"),
        ("O=C([Se]c1ccccc1)C1CCCN1C(=O)OC(C)(C)C", "tert-butyl 2-[(phenylselanyl)carbonyl]pyrrolidine-1-carboxylate"),
        ("NC(N)=[Se]", "selenourea"),
        ("CNC(=[Se])Nc1ccccc1", "N-methyl-N'-phenylselenourea"),
        ("CN(C)C(=[Se])N(C)C", "tetramethylselenourea"),
        ("CC(N)=[Se]", "ethaneselenoamide"),
        ("NC(=[Se])c1ccccc1", "benzenecarboselenoamide"),
        ("CO[Se]C", "(methoxyselanyl)methane"),
        ("NNC(N)=[Se]", "hydrazinecarboselenoamide"),
        ("[Se]=C1CCCCN1", "piperidine-2-selone"),
        ("c1ccc2c(c1)Cc1ccccc1[Te]2", "9H-telluroxanthene"),
    ]);
}

/// 指示水素は主特性基の位置に置く (P-58.2.3.1.1)。収まらないときだけ付加水素 `(2H)` を使う。
#[test]
fn indicated_hydrogen_at_suffix() {
    check(&[
        ("O=C1Cc2ccccc2N1", "1,3-dihydro-2H-indol-2-one"),
        ("O=C1CNc2ccccc12", "1,2-dihydro-3H-indol-3-one"),
        ("O=C1Nc2ccccc2N1", "1,3-dihydro-2H-benzimidazol-2-one"),
        ("O=C1OCc2ccccc12", "2-benzofuran-1(3H)-one"),
        ("O=C1Nc2ccccc2O1", "1,3-benzoxazol-2(3H)-one"),
        ("O=C1NCc2ccccc12", "2,3-dihydro-1H-isoindol-1-one"),
        ("O=C1Cc2ccccc2C1", "1,3-dihydro-2H-inden-2-one"),
        ("O=C1NNc2ccccc12", "1,2-dihydro-3H-indazol-3-one"),
        ("S=C1Nc2ccccc2N1", "1,3-dihydro-2H-benzimidazole-2-thione"),
        ("CN1C(=O)Cc2ccccc12", "1-methyl-1,3-dihydro-2H-indol-2-one"),
        ("O=C1C(=Cc2ccccc2)Nc2ccccc12", "2-benzylidene-1,2-dihydro-3H-indol-3-one"),
        ("O=C1Cc2ccccc2Cc2ccccc12", "5,11-dihydro-10H-dibenzo[a,d][7]annulen-10-one"),
        ("O=C1CCOc2ccccc12", "2,3-dihydro-4H-1-benzopyran-4-one"),
        ("O=C1CCc2ccccc2O1", "3,4-dihydro-2H-1-benzopyran-2-one"),
        ("O=C1CC2CCCCC2N1", "octahydro-2H-indol-2-one"),
        ("O=C1NC(=O)C2CCCCC12", "hexahydro-1H-isoindole-1,3(2H)-dione"),
        ("O=C1CCCc2c1[nH]c1ccccc21", "2,3,4,9-tetrahydro-1H-carbazol-1-one"),
        ("O=C1Nc2ncccc2N1", "1,3-dihydro-2H-imidazo[4,5-b]pyridin-2-one"),
        ("O=C1CCc2ccccc2N1", "3,4-dihydroquinolin-2(1H)-one"),
        ("O=C1NC(=O)c2ccccc12", "1H-isoindole-1,3(2H)-dione"),
        ("O=C1C=CNN1", "1,2-dihydro-3H-pyrazol-3-one"),
        ("Cc1cc(=O)n(-c2ccccc2)[nH]1", "5-methyl-2-phenyl-1,2-dihydro-3H-pyrazol-3-one"),
        ("O=C1CN=C(c2ccccc2)c2ccccc2N1", "5-phenyl-1,3-dihydro-2H-1,4-benzodiazepin-2-one"),
        ("O=c1[nH]c(=O)c2[nH]cnc2[nH]1", "3,7-dihydro-1H-purine-2,6-dione"),
        ("Nc1nc2[nH]cnc2c(=O)[nH]1", "2-amino-1,9-dihydro-6H-purin-6-one"),
        ("O=C1c2ccccc2CC2CCCCC12", "1,3,4,4a,9a,10-hexahydroanthracen-9(2H)-one"),
        ("O=C1CC(=O)c2ccccc12", "1H-indene-1,3(2H)-dione"),
        ("O=C1c2ccccc2-c2ccccc12", "9H-fluoren-9-one"),
        ("OC(=O)C1(C(=O)O)Cc2ccccc2C1", "1,3-dihydro-2H-indene-2,2-dicarboxylic acid"),
        ("OC(=O)C1(C(=O)O)CCCc2ccccc12", "3,4-dihydronaphthalene-1,1(2H)-dicarboxylic acid"),
        ("OC(=O)C1Cc2ccccc2C1", "2,3-dihydro-1H-indene-2-carboxylic acid"),
        ("N#CSCCC(=O)O", "3-(thiocyanato)propanoic acid"),
    ]);
}

/// 陽イオンは酸・アミド・ケトン・アルコールより上位 (P-41)、母体は P-73.7 の順、接尾語は P-73.1.2。
#[test]
fn cations_outrank_neutral_groups() {
    check(&[
        ("C[n+]1ccc(C(=O)O)cc1.[Cl-]", "4-carboxy-1-methylpyridin-1-ium chloride"),
        ("C[n+]1cccc(C(N)=O)c1.[I-]", "3-carbamoyl-1-methylpyridin-1-ium iodide"),
        ("O=C(c1ccccc1)C[n+]1ccccc1.[Br-]", "1-(2-oxo-2-phenylethyl)pyridin-1-ium bromide"),
        ("OC(=O)c1ccc(C[n+]2ccccc2)cc1.[Br-]", "1-[(4-carboxyphenyl)methyl]pyridin-1-ium bromide"),
        ("C[N+]1(CCO)CCOCC1", "4-(2-hydroxyethyl)-4-methylmorpholin-4-ium"),
        ("COC(=O)c1ccc[n+](C)c1", "3-(methoxycarbonyl)-1-methylpyridin-1-ium"),
        ("C[n+]1cccc(C(=O)[O-])c1", "1-methylpyridin-1-ium-3-carboxylate"),
        ("C[S+](C)CCCCCC[N+](C)(C)C", "6-(dimethylsulfaniumyl)-N,N,N-trimethylhexan-1-aminium"),
        ("NC(=[NH2+])c1ccccc1", "benzenecarboximidamidium"),
        ("C[N+](C)=C(N)c1ccccc1", "N,N-dimethylbenzenecarboximidamidium"),
        ("NC(=[NH2+])c1ccc(C(N)=[NH2+])cc1", "benzene-1,4-bis(carboximidamidium)"),
        ("C[N+](C)(C)C(=O)c1ccccc1", "N,N,N-trimethylbenzamidium"),
        ("CN(C)C(N)=[NH2+]", "N,N-dimethylguanidinium"),
        ("NC(=[NH2+])SCc1ccccc1", "S-benzylthiouronium"),
        ("CN(C)C(On1nnc2ccccc12)=[N+](C)C.F[P-](F)(F)(F)(F)F", "O-(1H-benzotriazol-1-yl)-N,N,N',N'-tetramethyluronium hexafluorophosphate"),
    ]);
}

#[test]
fn hydride_loss_cations() {
    check(&[
        ("c1cc[n+]2ccccc2c1", "5lambda5-quinolizin-5-ylium"),
        ("C1CC[N+]2(C1)CCCC2", "5lambda5-azaspiro[4.4]nonan-5-ylium"),
        ("c1ccc(-c2cc(-c3ccccc3)[o+]c(-c3ccccc3)c2)cc1", "2,4,6-triphenylpyrylium"),
        ("CN(C)c1ccc2cc3ccc(N(C)C)cc3[o+]c2c1", "3,6-bis(dimethylamino)xanthylium"),
        ("c1ccc(-c2ccc3ccccc3[o+]2)cc1", "2-phenyl-1lambda4-benzopyran-1-ylium"),
        ("[S+]c1ccccc1", "phenylsulfanylium"),
        ("O=C1CCC(=O)[N+]1", "2,5-dioxopyrrolidin-1-ylium"),
        ("[CH2+]CCC", "butylium"),
        ("C[Si+](C)C", "trimethylsilylium"),
        ("C[C+]=O", "acetylium"),
        ("COc1ccc([C+]=O)cc1", "4-methoxybenzoylium"),
        ("O=[C+]C1CCCCC1", "cyclohexanecarbonylium"),
        ("[CH2+]C[CH2+]", "propane-1,3-bis(ylium)"),
    ]);
}

#[test]
fn groups_on_other_hydrides() {
    check(&[
        ("C[Si](C)(C)C(=O)OC", "methyl trimethylsilanecarboxylate"),
        ("C[Si](C)(C)C(N)=O", "trimethylsilanecarboxamide"),
        ("CP(C)C(=O)NC", "N,1,1-trimethylphosphanecarboxamide"),
        ("PC=O", "phosphanecarbaldehyde"),
        ("BC#N", "boranecarbonitrile"),
        ("CCN(CC)[Si](C)(C)N(CC)CC", "N,N,N',N'-tetraethyl-1,1-dimethylsilanediamine"),
        ("C[Si](N)(N)N", "methylsilanetriamine"),
        ("C[Si](C)(C)S", "trimethylsilanethiol"),
        ("[Na+].CB(O)[O-]", "sodium hydrogen methylboronate"),
        ("CN(C)C(=O)C#N", "dimethylcarbamoyl cyanide"),
        ("N#CC(=O)C#N", "carbonyl dicyanide"),
        ("O=C(Br)Cl", "carbonyl bromide chloride"),
        ("O=[Se](Cl)c1ccccc1", "benzeneseleninyl chloride"),
        ("[SeH]C(=O)c1ccccc1", "benzenecarboselenoic acid"),
        ("N=C(NN)c1cccc(C(=O)O)c1", "3-(hydrazinecarboximidoyl)benzoic acid"),
        ("Oc1c(O)c(O)c(O)c(O)c1O", "benzenehexol"),
    ]);
}

/// 接尾語のスルホン酸類は、炭酸類・リンの酸の誘導体より上位 (P-42)。
#[test]
fn sulfonamides_outrank_ureas() {
    check(&[
        ("CCCCNC(=O)NS(=O)(=O)c1ccc(C)cc1", "N-(butylcarbamoyl)-4-methylbenzene-1-sulfonamide"),
        ("Nc1ccc(S(=O)(=O)NC(=N)N)cc1", "4-amino-N-carbamimidoylbenzene-1-sulfonamide"),
        ("NC(=O)Nc1ccc(S(=O)(=O)O)cc1", "4-(carbamoylamino)benzene-1-sulfonic acid"),
        ("CCOP(=O)(OCC)c1ccc(S(=O)(=O)OC)cc1", "methyl 4-(diethoxyphosphoryl)benzene-1-sulfonate"),
        ("CNC(=O)Oc1ccc(S(N)(=O)=O)cc1", "4-sulfamoylphenyl methylcarbamate"),
    ]);
}

#[test]
fn peroxols_and_other_suffixes() {
    check(&[
        ("CC(C)(OO)c1ccccc1", "2-phenylpropane-2-peroxol"),
        ("CC(C)(N)COO", "2-amino-2-methylpropane-1-peroxol"),
        ("OOCCCO", "3-hydroperoxypropan-1-ol"),
        ("[Na+].[Na+].[S-]CC[S-]", "disodium ethane-1,2-bis(thiolate)"),
        ("CCCCCC=[Se]", "hexaneselenal"),
        ("[Se]=Cc1ccccc1", "benzenecarboselenaldehyde"),
        ("O[As](c1ccccc1)c1ccccc1", "diphenylarsinous acid"),
        ("OB(c1ccccc1)c1ccccc1", "diphenylborinic acid"),
        ("CPCl", "methylphosphinous chloride"),
        ("S=Cc1ccc(C(=O)O)cc1", "4-(methanethioyl)benzoic acid"),
        ("CCOC(=NN)c1ccccc1", "ethyl benzenecarbohydrazonate"),
    ]);
}

/// 同じ酸の誘導体の中の順 (P-43.1 の表 4.2, 4.3)。アミジンはカルボン酸のアミドの側なのでスルホンアミドより上位。
#[test]
fn order_within_a_class() {
    check(&[
        ("NC(=N)c1ccc(S(N)(=O)=O)cc1", "4-sulfamoylbenzene-1-carboximidamide"),
        ("NC(=O)c1ccc(C(N)=N)cc1", "4-carbamimidoylbenzamide"),
        ("NC(=N)Nc1ccc(C(N)=N)cc1", "4-(carbamimidoylamino)benzene-1-carboximidamide"),
        ("CC(O)=NN", "ethanehydrazonic acid"),
        ("OOc1ccc(C(=O)O)cc1", "4-hydroperoxybenzoic acid"),
        ("O[Se](=O)c1ccc(P(=O)(O)O)cc1", "4-phosphonobenzene-1-seleninic acid"),
    ]);
}

/// 環の数・原子数・ヘテロ原子が同じ多環系の順 (P-44.2.2.2)。水素化の度合いより先に比べる。
#[test]
fn polycyclic_seniority() {
    check(&[
        ("c1ccc2cc(Cc3ccc4cccc4cc3)ccc2c1", "6-[(naphthalen-2-yl)methyl]azulene"),
        ("c1ccc2cc3cc(Cc4ccc5ccc6ccccc6c5c4)ccc3cc2c1", "2-[(phenanthren-3-yl)methyl]anthracene"),
        ("c1ccc2c(c1)cnc1cc(Cc3ccc4cc5ccccc5nc4c3)ccc12", "3-[(phenanthridin-3-yl)methyl]acridine"),
        ("c1cc2ccncc2cc1Cc1ccc2ncccc2c1", "6-[(isoquinolin-7-yl)methyl]quinoline"),
        ("c1cc2cnncc2cc1Cc1ccc2ncncc2c1", "6-[(quinazolin-6-yl)methyl]phthalazine"),
        ("c1cc2cocc2cc1Cc1ccc2occc2c1", "5-[(2-benzofuran-5-yl)methyl]-1-benzofuran"),
        ("C1CC2CCCCC2CC1Cc1ccc2cccc2cc1", "6-[(decahydronaphthalen-2-yl)methyl]azulene"),
    ]);
}

/// 保持名 tetraphene (P-25.1.2.2) と、基本成分の「横一列の環の数」(P-25.3.1.3 (g))。
#[test]
fn polyaphenes_and_rows() {
    check(&[
        ("c1ccc2cc3c(ccc4ccccc43)cc2c1", "tetraphene"),
        ("c1ccc2c(c1)ccc1cc3c(ccc4ccccc43)cc12", "benzo[k]tetraphene"),
        ("c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34", "benzo[pqr]tetraphene"),
        ("C1=C2C(=CC3=NC4=CC=CC=C4C=C13)C=NC1=CC=CC=C21", "quinolino[4,3-b]acridine"),
    ]);
}

/// 環集合の単位では、2 つ目の単位のプライムは 2 つずつ増える (P-15.3.2)。
#[test]
fn primes_of_multiplied_assemblies() {
    check(&[
        ("OC(=O)c1ccc(cc1)-c1ccc(cc1)Cc1ccc(cc1)-c1ccc(cc1)C(=O)O", "4',4'''-methylenedi([1,1'-biphenyl]-4-carboxylic acid)"),
        ("OC(=O)c1ccc(-c2ccccc2)c(c1)Cc1cc(ccc1-c1ccccc1)C(=O)O", "2,2''-methylenedi([1,1'-biphenyl]-4-carboxylic acid)"),
        ("Nc1ccc(cc1)-c1ccc(cc1)NCNc1ccc(cc1)-c1ccc(N)cc1", "N4,N4''-methylenedi([1,1'-biphenyl]-4,4'-diamine)"),
    ]);
}

/// 炭素以外のオキソ酸とそのエステル (P-67.1.1.1, P-67.2.1)、同じ陰イオンの数え方 (P-16.3.6)。
#[test]
fn noncarbon_oxoacids() {
    check(&[
        ("CC(C)=CCOP(=O)(O)OP(=O)(O)O", "3-methylbut-2-en-1-yl trihydrogen diphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "ethyl tetrahydrogen triphosphate"),
        ("OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "triphosphoric acid"),
        ("O=P(O)(O)OP(=O)(O)OCCOP(=O)(O)OP(=O)(O)O", "ethane-1,2-diyl bis(trihydrogen diphosphate)"),
        ("COS(=O)(=O)OS(=O)(=O)OC", "dimethyl disulfate"),
        ("CCO[Si](OCC)(OCC)OCC", "tetraethyl silicate"),
        ("COB(OC)OC", "trimethyl borate"),
        ("CO[As](OC)OC", "trimethyl arsorite"),
        ("O[Se](=O)O", "selenous acid"),
        ("CCOP(O)O", "ethyl dihydrogen phosphite"),
        ("OS(=O)(=O)OCCOS(=O)(=O)O", "ethane-1,2-diyl bis(hydrogen sulfate)"),
        ("[Ca+2].[Ca+2].[Ca+2].[O-]P(=O)([O-])[O-].[O-]P(=O)([O-])[O-]", "tricalcium bis(phosphate)"),
        ("[Al+3].[I-].[I-].[I-]", "aluminum tris(iodide)"),
        ("[Ca+2].[Cl-].[Cl-]", "calcium dichloride"),
    ]);
}

/// 中心原子に水素をもてる酸 (ホスホン酸など) は、リン酸・硫酸より上位 (P-42.3, P-42.4)。
#[test]
fn seniority_of_noncarbon_acids() {
    check(&[
        ("OP(=O)(O)OCCP(=O)(O)O", "[2-(phosphonooxy)ethyl]phosphonic acid"),
        ("OB(O)CCOP(=O)(O)O", "[2-(phosphonooxy)ethyl]boronic acid"),
        ("OS(=O)(=O)OCCOP(=O)(O)O", "2-(sulfooxy)ethyl dihydrogen phosphate"),
        ("COP(=O)(OC)OCCP(=O)(OC)OC", "dimethyl {2-[(dimethoxyphosphoryl)oxy]ethyl}phosphonate"),
    ]);
}

/// 単純な語の陽イオンも `di` でなく `bis` で数える (`diethanaminium` は二価の陽イオンとも読める)。
#[test]
fn repeated_cations() {
    check(&[
        ("CC[NH3+].CC[NH3+].[O-]S(=O)(=O)[O-]", "bis(ethanaminium) sulfate"),
        ("NC(N)=[NH2+].NC(N)=[NH2+].[O-]C(=O)[O-]", "bis(guanidinium) carbonate"),
        ("[NH4+].[NH4+].[O-]C(=O)C(=O)[O-]", "diammonium oxalate"),
    ]);
}

/// アルコールの陰イオンの保存名 (P-63.8.1) と一酸化炭素。
#[test]
fn alkoxides() {
    check(&[
        ("C[O-].[Na+]", "sodium methoxide"),
        ("CC(C)(C)[O-].[K+]", "potassium tert-butoxide"),
        ("CC(C)[O-].[K+]", "potassium propan-2-olate"),
        ("FC(F)(F)C[O-].[Na+]", "sodium 2,2,2-trifluoroethoxide"),
        ("CC[O-].CC[O-].CC[O-].CC[O-].[Ti+4]", "titanium(4+) tetraethoxide"),
        ("[O-]c1ccc(cc1)[N+](=O)[O-].[Na+]", "sodium 4-nitrophenoxide"),
        ("OCC[O-].[K+]", "potassium 2-hydroxyethan-1-olate"),
        ("[C-]#[O+]", "carbon monoxide"),
    ]);
}

/// 環でない N の O-アシル体は、エステルでなく擬ケトン (P-65.6.3.4.1, P-68.3.1.1.1.2)。
#[test]
fn acylated_hydroxylamines() {
    check(&[
        ("CN(C)OC(C)=O", "1-[(dimethylamino)oxy]ethan-1-one"),
        ("CC(=O)ON=C(C)C", "1-{[(propan-2-ylidene)amino]oxy}ethan-1-one"),
        ("CC(=O)ON(C(C)=O)C", "N-(acetyloxy)-N-methylacetamide"),
        ("CC(=O)ON=C(N)c1ccccc1", "N'-(acetyloxy)benzenecarboximidamide"),
        ("CS(=O)(=O)ON=C(C)C", "N-[(methanesulfonyl)oxy]propan-2-imine"),
        ("CC(=O)ON1C(=O)CCC1=O", "2,5-dioxopyrrolidin-1-yl acetate"),
    ]);
}

/// 同じヘテロ原子の鎖と環。
#[test]
fn homogeneous_chains_and_rings() {
    check(&[
        ("[SiH3][SiH2]CCO", "2-disilanylethan-1-ol"),
        ("C[Si](C)(C)[Si](C)(C)CCO", "2-(pentamethyldisilanyl)ethan-1-ol"),
        ("C[SiH2][SiH2]CCO", "2-(2-methyldisilan-1-yl)ethan-1-ol"),
        ("C[Si](C)(C)[Si](C)(C)O[Si](C)(C)C", "1,1,1,2,2-pentamethyl-2-[(trimethylsilyl)oxy]disilane"),
        ("S1SSSSSSS1", "octathiocane"),
        ("C1=NN=NN1", "1H-tetrazole"),
        ("S1SSCC1", "1,2,3-trithiolane"),
        ("C1NO1", "oxaziridine"),
        ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1", "octamethyl-1,3,5,7,2,4,6,8-tetroxatetrasilocane"),
    ]);
}

/// 置換されていないときだけの保存名 (P-22.1.3, P-63.2.4.1) と、大環の番号付け (P-22.2.3.2.3)。
#[test]
fn retained_and_macrocycles() {
    check(&[
        ("Cc1ccccc1", "toluene"),
        ("Cc1ccccc1C", "1,2-xylene"),
        ("COc1ccccc1", "anisole"),
        ("Cc1ccccc1Cl", "1-chloro-2-methylbenzene"),
        ("COc1ccccc1Cl", "1-chloro-2-methoxybenzene"),
        ("O1NCCCCCCCC[SiH2]CCC1", "1-oxa-2-aza-11-silacyclotetradecane"),
        ("O1CCNCCCNCCNCCC1", "1-oxa-4,8,11-triazacyclotetradecane"),
        ("S1CCCCCCCCCCC1", "thiacyclododecane"),
        ("OC1CCCCCCCCCCS1", "1-thiacyclododecan-2-ol"),
    ]);
}

/// 次亜ハロゲン酸のエステル (P-67.1.3.2)、セレノエステル、イソシアン化アシル。
#[test]
fn hypohalites_and_selenoesters() {
    check(&[
        ("CSCl", "methyl thiohypochlorite"),
        ("FOc1ccccc1", "phenyl hypofluorite"),
        ("c1ccccc1[Se]Br", "phenyl selenohypobromite"),
        ("ClSCCSCl", "ethane-1,2-diyl bis(thiohypochlorite)"),
        ("ClSCC(=O)O", "(chlorosulfanyl)acetic acid"),
        ("CC(=O)SCl", "S-chloro ethanethioate"),
        ("CCCCCC(=[Se])OCC", "O-ethyl hexaneselenoate"),
        ("O=C([N+]#[C-])c1ccccc1", "benzoyl isocyanide"),
    ]);
}

/// ケイ素の鎖に付く主特性基と、シロキサンの基 (P-21.2.3.1, P-46.1)、ジボロキサン。
#[test]
fn silicon_chains() {
    check(&[
        ("[SiH3]O[SiH2]C(=O)O", "disiloxane-1-carboxylic acid"),
        ("O=C(O)CC[SiH2][SiH2]C(=O)O", "2-(2-carboxyethyl)disilane-1-carboxylic acid"),
        ("C[Si](C)(C)[Si](C)(C)O", "1,1,2,2,2-pentamethyldisilan-1-ol"),
        ("C[SiH2][SiH2]C#N", "2-methyldisilane-1-carbonitrile"),
        ("[SiH3]O[SiH2]c1ccccn1", "2-disiloxanylpyridine"),
        ("C[Si](C)(C)O[Si](C)(C)CCC(=O)O", "3-(pentamethyldisiloxanyl)propanoic acid"),
        ("C[Si](C)(C)O[Si](C)(CCCO)O[Si](C)(C)C", "3-(heptamethyltrisiloxan-3-yl)propan-1-ol"),
        ("CO[Si](C)(C)O[Si](C)(C)CCCN", "3-(3-methoxy-1,1,3,3-tetramethyldisiloxan-1-yl)propan-1-amine"),
        ("CC(C)(C)[Si](C)(C)OCCC(=O)O", "3-{[tert-butyldi(methyl)silyl]oxy}propanoic acid"),
        ("CB(C)OB(C)C", "tetramethyldiboroxane"),
        ("O=C(O)CC[Si](C)(C)O[Si](C)(C)CCC(=O)O", "3,3'-(1,1,3,3-tetramethyldisiloxane-1,3-diyl)dipropanoic acid"),
        ("NCCC[Si](C)(C)O[Si](C)(C)CCCN", "3,3'-(1,1,3,3-tetramethyldisiloxane-1,3-diyl)di(propan-1-amine)"),
    ]);
}

/// 括弧に入った連結基と `di(…)` (P-15.3)。
#[test]
fn simple_multipliers_after_bracketed_linkers() {
    check(&[
        ("OCCc1ccc(CCO)cc1", "2,2'-(1,4-phenylene)di(ethan-1-ol)"),
        ("NCCCOc1ccc(OCCCN)cc1", "3,3'-[1,4-phenylenebis(oxy)]di(propan-1-amine)"),
        ("CC(=O)N1CCC(CC1)C(C)=O", "1,1'-(piperidine-1,4-diyl)di(ethan-1-one)"),
        ("NN(N)c1ccc(cc1)N(N)N", "2,2'-(1,4-phenylene)bis(triazane)"),
        // 立体配置の違う単位は乗法名にしない (P-45.6.2)
        ("C[C@H](C(=O)O)O[C@H](C)C(=O)O", "(2R,2'R)-2,2'-oxydipropanoic acid"),
        ("C[C@H](C(=O)O)O[C@@H](C)C(=O)O", "(2R)-2-[(1S)-1-carboxyethoxy]propanoic acid"),
    ]);
}

/// セレンを含む炭酸の誘導体、スルフィミド (P-68.4.3.3)、`O,O'-…bis(hydroxylamine)`。
#[test]
fn selenocarbonates_and_sulfimides() {
    check(&[
        ("CCOC(=O)[Se]C", "O-ethyl Se-methyl carbonoselenoate"),
        ("CN(C)C(=O)[Se]C", "Se-methyl dimethylcarbamoselenoate"),
        ("CN(C)C(=[Se])[Se]C", "methyl dimethylcarbamodiselenoate"),
        ("CSC(=O)[Se]C", "S,Se-dimethyl carbonoselenothioate"),
        ("CCS(CC)=Nc1ccccc1", "S,S-diethyl-N-phenyl-lambda4-sulfanimine"),
        ("CS(=N)(=N)C", "dimethyl-lambda6-sulfanediimine"),
        ("NOCCON", "O,O'-(ethane-1,2-diyl)bis(hydroxylamine)"),
        ("N#[N+][O-]", "dinitrogen oxide"),
    ]);
}

/// 縮合位置の飽和した N+ は hydro に数えない (中性の N に H や置換基が付いたもの)。
#[test]
fn bridgehead_ammonium() {
    check(&[
        ("C1CC2CCC[NH+]2C1", "hexahydro-1H-pyrrolizin-4-ium"),
        ("C1CC2CCC[N+]2(C)C1", "4-methylhexahydro-1H-pyrrolizin-4-ium"),
        ("CC1CCC2CCCC[NH+]12", "3-methyloctahydroindolizin-4-ium"),
        ("C1CC[NH+]2CCCCC2C1", "octahydro-2H-quinolizin-5-ium"),
    ]);
}

/// 読み直せるようになって使える名前。
#[test]
fn names_kept_by_the_reader() {
    check(&[
        ("O=C(OCCOC(=O)c1ccc([N+](=O)[O-])cc1)c1ccc([N+](=O)[O-])cc1", "ethane-1,2-diyl bis(4-nitrobenzoate)"),
        ("OC(=O)CN(C)C(=O)c1cccc(Cl)n1", "(6-chloro-N-methylpyridine-2-carboxamido)acetic acid"),
        ("OC(=O)CN(CCOCCN(CC(O)=O)CC(O)=O)CC(O)=O", "2,2',2'',2'''-[oxybis(ethane-2,1-diylnitrilo)]tetraacetic acid"),
    ]);
}

/// ペルオキシ酸 (P-65.2.3.1.2, P-65.7.4, P-67.2.1)。
#[test]
fn peroxy_acids() {
    check(&[
        ("[K+].[K+].[O-]S(=O)(=O)OOS(=O)(=O)[O-]", "dipotassium 2-peroxydisulfate"),
        ("OS(=O)(=O)OOS(=O)(=O)O", "2-peroxydisulfuric acid"),
        ("CC(C)OC(=O)OOC(=O)OC(C)C", "di(propan-2-yl) 2-peroxydicarbonate"),
        ("[K+].OOS(=O)(=O)[O-]", "potassium sulfuroperoxoate"),
        ("CC(=O)OOC(C)=O", "acetic peroxyanhydride"),
        ("O=C(OOC(=O)c1ccc(Cl)cc1)c1ccc(Cl)cc1", "bis(4-chlorobenzoic) peroxyanhydride"),
        ("CC(C)(C)OOC(=O)OCC", "OO-tert-butyl O-ethyl carbonoperoxoate"),
        ("CC(C)(C)OOC(C)=O", "tert-butyl ethaneperoxoate"),
    ]);
}

/// P, As, Sb の酸のチオエステル・アミド・ハロゲン化物 (P-67.1.2)。
#[test]
fn phosphorus_thio_acids() {
    check(&[
        ("COP(N)(=O)SC", "O,S-dimethyl phosphoramidothioate"),
        ("COP(=O)(NC(C)=O)SC", "O,S-dimethyl N-acetylphosphoramidothioate"),
        ("CCOP(=S)(OCC)N=C1SCCS1", "O,O-diethyl N-(1,3-dithiolan-2-ylidene)phosphoramidothioate"),
        ("CCOP(=O)(F)N(C)C", "ethyl N,N-dimethylphosphoramidofluoridate"),
        ("CN(C)P(=O)(Cl)N(C)C", "N,N,N',N'-tetramethylphosphorodiamidic chloride"),
        ("COP(=S)(OC)S", "O,O-dimethyl S-hydrogen phosphorodithioate"),
        ("COP(=S)(OC)[S-].[Na+]", "sodium O,O-dimethyl phosphorodithioate"),
        ("CCP(=S)(CC)S", "diethylphosphinodithioic acid"),
        ("CCOP(=S)(c1ccccc1)c1ccccc1", "O-ethyl diphenylphosphinothioate"),
        ("NP(=S)(c1ccccc1)c1ccccc1", "P,P-diphenylphosphinothioic amide"),
        ("COP(=O)(OC)N1CCOCC1", "dimethyl (morpholin-4-yl)phosphonate"),
        ("O=P(N1CC1)(N1CC1)N1CC1", "tris(aziridin-1-yl)-lambda5-phosphanone"),
        ("CCN=P(c1ccccc1)(c1ccccc1)c1ccccc1", "N-ethyl-P,P,P-triphenyl-lambda5-phosphanimine"),
        ("C[As](=O)([O-])[O-].[Na+].[Na+]", "disodium methylarsonate"),
        ("C[As](C)(=O)[O-].[Na+]", "sodium dimethylarsinate"),
        ("C[Sb](C)(=O)O", "dimethylstibinic acid"),
    ]);
}

/// 硫黄の酸、ハロゲン化物の酸、チオ無水物 (P-65.7, P-67.2.1)。
#[test]
fn sulfur_acids_and_thioanhydrides() {
    check(&[
        ("OS(=O)(=O)F", "sulfurofluoridic acid"),
        ("OC(=O)Cl", "carbonochloridic acid"),
        ("[O-]S(=O)S(=O)[O-].[Na+].[Na+]", "disodium dithionite"),
        ("OS(=O)(=O)S(=O)(=O)O", "dithionic acid"),
        ("[O-]S(=O)(=O)SSSS(=O)(=O)[O-].[Na+].[Na+]", "disodium trisulfanedisulfonate"),
        ("CN=C=S", "isothiocyanatomethane"),
        ("CC(=O)SC(=O)c1ccccc1", "acetic benzoic thioanhydride"),
        ("CC(=O)SSC(C)=O", "acetic dithioperoxyanhydride"),
        ("CN(C)C(=S)SSC(=S)N(C)C", "N1,N1,N3,N3-tetramethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide"),
        ("O=C(CC)SC(C)=S", "ethanethioic propanoic thioanhydride"),
        ("O=C(CCl)OS(=O)(=O)c1ccc([N+](=O)[O-])cc1", "chloroacetic 4-nitrobenzene-1-sulfonic anhydride"),
        ("O=C(CCl)OC(=O)CCl", "bis(chloroacetic) anhydride"),
        ("C=CC(=O)OC(=O)C=C", "prop-2-enoic anhydride"),
        ("CS(=O)(=O)OS(C)(=O)=O", "methanesulfonic anhydride"),
        // 酸が上位
        ("OC(=O)CCC(=S)SC(=S)C", "4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanoic acid"),
    ]);
}

/// スルホンイミド酸・スルホンイミドアミドと接頭語 `sulfonimidoyl` (P-65.3.1.4, P-66.4.1)。
#[test]
fn sulfonimidic_acids() {
    check(&[
        ("Cc1ccc(cc1)S(=NC(C)(C)C)(=O)O", "N-tert-butyl-4-methylbenzene-1-sulfonimidic acid"),
        ("c1ccccc1S(=NC)(=O)NCC", "N-ethyl-N'-methylbenzenesulfonimidamide"),
        ("CS(=N)(=O)CCC(C(=O)O)N", "2-amino-4-(methanesulfonimidoyl)butanoic acid"),
        ("OC(=O)c1ccc(cc1)S(C)(=NC)=O", "4-(N-methylmethanesulfonimidoyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)[S@@](C)(=N)=O", "4-[(S)-methanesulfonimidoyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)S(N)(=N)=O", "4-(S-aminosulfonimidoyl)benzoic acid"),
        ("CS(=N)(=O)c1ccccc1", "imino(methyl)(phenyl)-lambda6-sulfanone"),
        ("OC(=O)c1ccc(cc1)[Sb](=O)(O)O", "4-stibonobenzoic acid"),
    ]);
}

/// 硫黄を含む硫酸・スルホン酸のエステル、リンのハロゲン化物の酸、次リン酸。
#[test]
fn thiosulfates_and_phosphorohalides() {
    check(&[
        ("CCSS(=O)(=O)O", "S-ethyl O-hydrogen sulfurothioate"),
        ("NCCOS(=O)(=S)O", "O-(2-aminoethyl) O-hydrogen sulfurothioate"),
        ("CCCS(=O)(=S)O", "propane-1-sulfonothioic O-acid"),
        ("COS(=O)(=S)C", "O-methyl methanesulfonothioate"),
        ("CSP(=S)(SC)SC", "trimethyl phosphorotetrathioate"),
        ("CCP(=S)(CC)SCC", "ethyl diethylphosphinodithioate"),
        ("COP(=[Se])(OC)OC", "O,O,O-trimethyl phosphoroselenoate"),
        ("OP(=O)(O)F", "phosphorofluoridic acid"),
        ("CCOP(=O)(O)F", "ethyl hydrogen phosphorofluoridate"),
        ("CCSP(=O)(OCC)Cl", "O,S-diethyl phosphorochloridothioate"),
        ("CP(=O)(N(CCCl)CCCl)Cl", "N,N-bis(2-chloroethyl)-P-methylphosphonamidic chloride"),
        ("CCP(=O)(N)SC", "S-methyl P-ethylphosphonamidothioate"),
        ("COP(=O)(OC)P(=O)(OC)OC", "tetramethyl hypodiphosphate"),
        ("S=P(Cl)(Cl)Cl", "phosphorothioyl trichloride"),
        ("O=S(=O)(F)Cl", "sulfuryl chloride fluoride"),
    ]);
}

/// 置換された酸やエステルの陰イオンが 2 つ以上の塩は `bis(` で書く (P-16.3.4)。
#[test]
fn salts_of_substituted_anions() {
    check(&[
        ("CCCCN(CCCC)C(=S)[S-].CCCCN(CCCC)C(=S)[S-].[Zn+2]", "zinc bis(dibutylcarbamodithioate)"),
        ("[O-]C(=O)Cc1ccccc1.[O-]C(=O)Cc1ccccc1.[Ca+2]", "calcium bis(phenylacetate)"),
        ("CCCCOS(=O)(=O)[O-].CCCCOS(=O)(=O)[O-].[Mg+2]", "magnesium bis(butyl sulfate)"),
        ("CCOC(=S)[S-].CCOC(=S)[S-].[Cu+2]", "copper(2+) bis(O-ethyl carbonodithioate)"),
        ("CC(=O)[O-].CC(=O)[O-].[Zn+2]", "zinc diacetate"),
        ("c1ccccc1[O-].c1ccccc1[O-].[Ca+2]", "calcium diphenoxide"),
    ]);
}

/// 窒素の鎖 (P-68.3.1.4.1) と、窒素の環がヒドラジン・ジアゼンより上位であること (P-41, P-44.1.2.2)。
#[test]
fn polyazanes_and_nitrogen_rings() {
    check(&[
        ("CN(C)N=NN(C)C", "1,1,4,4-tetramethyltetraaz-2-ene"),
        ("CNNN", "1-methyltriazane"),
        ("NNNNC", "1-methyltetraazane"),
        ("NNNN=C=O", "1-isocyanatotriazane"),
        ("c1ccccc1N=NNN=Nc1ccccc1", "1,5-diphenylpentaaza-1,4-diene"),
        ("CN(C)/N=N/N(C)C", "(2E)-1,1,4,4-tetramethyltetraaz-2-ene"),
        ("c1ccc(NN)nc1", "2-hydrazinylpyridine"),
        ("c1ccncc1N=Nc1cccnc1", "3,3'-diazenediyldipyridine"),
        ("c1cccnc1CON", "2-[(aminooxy)methyl]pyridine"),
        ("c1ccoc1NN", "(furan-2-yl)hydrazine"),
    ]);
}

/// -N=CH- を含むつなぐ基 (P-15.3.1.2.2.2, P-62.3.1.2)。
#[test]
fn linkers_with_double_bonds_to_nitrogen() {
    check(&[
        ("Oc1ccccc1C=NCCN=Cc1ccccc1O", "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol"),
        ("Oc1ccccc1C(C)=NCCCN=C(C)c1ccccc1O", "2,2'-[propane-1,3-diylbis(azanylylideneethan-1-yl-1-ylidene)]diphenol"),
        ("Oc1ccccc1C(c1ccccc1)=NCCCN=C(c1ccccc1)c1ccccc1O", "2,2'-{propane-1,3-diylbis[azanylylidene(phenylmethanylylidene)]}diphenol"),
        ("OC(=O)c1ccc(cc1)C=NN=Cc1ccc(cc1)C(=O)O", "4,4'-[hydrazinediylidenebis(methanylylidene)]dibenzoic acid"),
        ("c1cccnc1C(C)=NN=C(C)c1ccccn1", "2,2'-[hydrazinediylidenedi(ethan-1-yl-1-ylidene)]dipyridine"),
        ("Oc1ccc(cc1)N=Nc1ccc(cc1)Oc1ccc(cc1)N=Nc1ccc(O)cc1", "4,4'-[oxybis(4,1-phenylenediazenediyl)]diphenol"),
        ("Oc1ccccc1C=NNc1ccc(cc1)S(=O)(=O)c1ccc(cc1)NN=Cc1ccccc1O", "2,2'-[sulfonylbis(4,1-phenylenehydrazin-2-yl-1-ylidenemethanylylidene)]diphenol"),
        ("OC(=O)CNN=CC=NNCC(=O)O", "2,2'-[ethanediylidenedi(hydrazin-1-yl-2-ylidene)]diacetic acid"),
        ("Oc1ccccc1N=C(C)C(C)=Nc1ccccc1O", "2,2'-[butane-2,3-diylidenebis(azanylylidene)]diphenol"),
        ("c1ccccc1NN=CC=NNc1ccccc1", "1,1'-ethanediylidenebis(2-phenylhydrazine)"),
        ("NC(=S)NN=C(C)C(C)=NNC(N)=S", "2,2'-(butane-2,3-diylidene)di(hydrazine-1-carbothioamide)"),
        ("NC(=O)NNCCNNC(N)=O", "2,2'-(ethane-1,2-diyl)di(hydrazine-1-carboxamide)"),
        ("OC(=O)CC=NCCN=CCC(=O)O", "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid"),
        ("OC(=O)C1CCC(CC1)=NN=C1CCC(C(=O)O)CC1", "4,4'-hydrazinediylidenedi(cyclohexane-1-carboxylic acid)"),
    ]);
}

/// 二重結合でつながった 2 つの同じ環 (P-28.2.2) と、二環の環集合。
#[test]
fn assemblies_joined_by_a_double_bond() {
    check(&[
        ("O=C1C(Nc2ccccc12)=C1Nc2ccccc2C1=O", "[2,2'-biindolylidene]-3,3'(1H,1'H)-dione"),
        ("O=C1/C(Nc2ccccc12)=C1\\Nc2ccccc2C1=O", "[2(2')E]-[2,2'-biindolylidene]-3,3'(1H,1'H)-dione"),
        ("S1C=CSC1=C1SC=CS1", "2,2'-bi-1,3-dithiolylidene"),
        ("O=C1C(Sc2ccccc12)=C1Sc2ccccc2C1=O", "3H,3'H-[2,2'-bi-1-benzothiophenylidene]-3,3'-dione"),
        ("C1CCCC1=C1CCCC1", "1,1'-bi(cyclopentylidene)"),
        ("O=C1CCCCC1=C1CCCCC1", "[1,1'-bi(cyclohexylidene)]-2-one"),
        ("C1CC2CCC1C2=C1C2CCC1CC2", "7,7'-bi(bicyclo[2.2.1]heptanylidene)"),
        ("C1CC2CC1CC2C1CC2CCC1C2", "2,2'-bi(bicyclo[2.2.1]heptane)"),
    ]);
}

/// メタロセン (P-69.2.7)。
#[test]
fn metallocenes() {
    check(&[
        ("[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]", "ferrocene"),
        ("[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Ni+2]", "nickelocene"),
        ("CC1=C[CH-]C=C1.[CH-]1C=CC=C1.[Fe+2]", "methylferrocene"),
        ("CC(=O)[C-]1C=CC=C1.CC(=O)[C-]1C=CC=C1.[Fe+2]", "1,1'-(ferrocene-1,1'-diyl)di(ethan-1-one)"),
        ("[CH-]1C=CC=C1.[C-]1(C=CC=C1)CCO.[Os+2]", "2-(osmocen-1-yl)ethan-1-ol"),
        ("[CH-]1C=CC=C1.[C-]1(C=CC=C1)C=O.[Fe+2]", "ferrocenecarbaldehyde"),
        ("COC(=O)C1=CC=C[CH-]1.[CH-]1C=CC=C1.[Fe+2]", "methyl ferrocenecarboxylate"),
        ("C1=CC=C(C=C1)P([C-]1C=CC=C1)C2=CC=CC=C2.C1=CC=C(C=C1)P([C-]1C=CC=C1)C2=CC=CC=C2.[Fe+2]", "(ferrocene-1,1'-diyl)bis(diphenylphosphane)"),
        ("[CH-]1C=CC=C1.[CH-]1C=CC=C1.[CH-]1C=CC=C1P(C2=CC=C[CH-]2)C3=CC=CC=C3.[Fe+2].[Fe+2]", "di(ferrocen-1-yl)(phenyl)phosphane"),
        ("CC1=CC=C[CH-]1.CC1=CC=C[CH-]1.[CH-]1C=CC=C1C2=CC=C[CH-]2.[Fe+2].[Fe+2]", "1',1'''-dimethyl-1,1''-biferrocene"),
        ("CC1=CC=C[CH-]1.CC1=CC=C[CH-]1.[CH-]1C=CC=C1CC2=CC=C[CH-]2.[Fe+2].[Fe+2]", "1,1''-methylenebis(1'-methylferrocene)"),
    ]);
}

/// 多価エステルの単位が 2 つ以上 (`tetramethyl …dibutanedioate`) と、省ける・省けないロカント。
#[test]
fn multiplied_polyesters_and_needed_locants() {
    check(&[
        ("COC(=O)CC(NC(=O)NC(CC(=O)OC)C(=O)OC)C(=O)OC", "tetramethyl 2,2'-[carbonylbis(azanediyl)]dibutanedioate"),
        ("CSC(S)=C(S)SC", "bis(methylsulfanyl)ethene-1,2-dithiol"),
        ("CSC(SC)=C(S)S", "bis(methylsulfanyl)ethene-1,1-dithiol"),
        ("O=C(c1ccccc1)C(=O)c1ccccc1", "diphenylethanedione"),
        ("NC(=O)C1=CNCCN1", "1,4,5,6-tetrahydropyrazine-2-carboxamide"),
        ("NC(=O)c1cnccn1", "pyrazinecarboxamide"),
        ("CC[B+]CC", "diethylboranylium"),
        ("C/C=C/COC(=O)CCC(=O)OC/C=C/C", "di[(2E)-but-2-en-1-yl] butanedioate"),
        ("CCOC(=O)S", "O-ethyl S-hydrogen carbonothioate"),
        ("O=C(OCl)CCN(C)CCC(=O)OCl", "dichloro 3,3'-(methylazanediyl)dipropanoate"),
        ("CC(=O)NNS(=O)(=O)c1c(F)c(F)c(F)c(F)c1F", "N'-(pentafluorobenzene-1-sulfonyl)acetohydrazide"),
        ("Cc1noc(C)c1S(=O)(=O)NCC(=O)O", "(3,5-dimethyl-1,2-oxazole-4-sulfonamido)acetic acid"),
        ("O=C(NCC(=O)O)c1c(F)c(F)c(F)c(F)c1F", "(2,3,4,5,6-pentafluorobenzamido)acetic acid"),
        ("O=S(=O)(NCC(=O)O)C(F)(F)C(F)(F)F", "(1,1,2,2,2-pentafluoroethane-1-sulfonamido)acetic acid"),
        ("O=C(NCC(=O)O)C(F)(F)F", "(2,2,2-trifluoroacetamido)acetic acid"),
        ("CCCCCCCC(=O)NCC(=O)O", "octanamidoacetic acid"),
        ("[Ca+2].O=C([O-])CNC(=O)c1ccccc1.O=C([O-])CNC(=O)c1ccccc1", "calcium bis(benzamidoacetate)"),
        ("Br[Hg]C[Hg]Br", "methylenebis(bromomercury)"),
        ("CCCCCCCCCCCCCCOC(=O)CCN(CC)CCC(=O)OCCCCCCCCCCCCCC", "di(tetradecyl) 3,3'-(ethylazanediyl)dipropanoate"),
        ("CCCCCCCCCCOC(=O)CC(OC(CC(=O)OCCCCCCCCCC)C(=O)OCCCCCCCCCC)C(=O)OCCCCCCCCCC", "tetra(decyl) 2,2'-oxydibutanedioate"),
        ("CC(C)(C)[S@@](=O)/N=C/C1=CC(=CC=C1)/C=N/[S@](=O)C(C)(C)C", "(R)-2-methyl-N-{(E)-[3-((E)-{[(R)-2-methylpropane-2-sulfinyl]imino}methyl)phenyl]methylidene}propane-2-sulfinamide"),
        ("C[C@H](Cl)[S@](=O)N", "(S)-(1S)-1-chloroethane-1-sulfinamide"),
        ("ClP1(Cl)=NP(Cl)(Cl)=NP2(=N1)Oc1ccccc1O2", "4',4',6',6'-tetrachloro-2lambda5,4'lambda5,6'lambda5-spiro[[1,3,2]benzodioxaphosphole-2,2'-[1,3,5,2,4,6]triazatriphosphinine]"),
        ("SPOPS", "oxybis(sulfanylphosphane)"),
        ("CCCCCCCC(=O)Nc1ccccc1C(=O)O", "2-octanamidobenzoic acid"),
        ("CNC(=O)c1sc(C)nc1C", "N,2,4-trimethyl-1,3-thiazole-5-carboxamide"),
        ("CN(CC(=O)O)C(=O)c1c(C)c(C)c(C)c(C)c1C", "(N,2,3,4,5,6-hexamethylbenzamido)acetic acid"),
        ("COCCOCCOCCOCCOCCS(=O)(=O)O", "2,5,8,11,14-pentaoxahexadecane-16-sulfonic acid"),
        ("COCCOCCOCCOCCOCCS(=O)(=O)N", "2,5,8,11,14-pentaoxahexadecane-16-sulfonamide"),
        ("CN(C)C(=O)CN(CC(=O)N(C)C)CN(CC(=O)N(C)C)CC(=O)N(C)C", "2,2',2'',2'''-(methylenedinitrilo)tetrakis(N,N-dimethylacetamide)"),
        ("C1CCCC1OP(=O)(CP(=O)(OC2CCCC2)OC3CCCC3)OC4CCCC4", "tetracyclopentyl methylenebis(phosphonate)"),
        ("CCOC(=S)O", "O-ethyl hydrogen carbonothioate"),
        ("CCCOC(=S)Nc1ccc(C)c(c1)NC(=S)OCCC", "O,O'-dipropyl (4-methyl-1,3-phenylene)dicarbamothioate"),
        ("CCN(c1ccc(cc1)CC(=O)OCC1CO1)c1ccc(cc1)CC(=O)OCC1CO1", "bis(oxiranylmethyl) 2,2'-[(ethylazanediyl)di(4,1-phenylene)]diacetate"),
        ("Clc1ccc2oc(nc2c1)-c1ccc(cc1)/C=C/c1ccc(cc1)-c1nc2cc(Cl)ccc2o1", "2,2'-{[(1E)-ethene-1,2-diyl]di(4,1-phenylene)}bis(5-chloro-1,3-benzoxazole)"),
        ("C/C=C/C(=O)OCCOC(=O)/C=C/C", "ethane-1,2-diyl di[(2E)-but-2-enoate]"),
        ("C[C@@H](CC)C(=O)OCCOC(=O)[C@@H](C)CC", "ethane-1,2-diyl bis[(2S)-2-methylbutanoate]"),
        ("CC[N@+](C)(CCC)N", "(1R)-1-ethyl-1-methyl-1-propylhydrazin-1-ium"),
        ("C1CC2(CCC1C1CNC3(C1)CCCCC3)CNC2", "3-(2-azaspiro[3.5]nonan-7-yl)-1-azaspiro[4.5]decane"),
        ("C1C(CNC12CCCCC2)C1CNC2(C1)CCCCC2", "3,3'-bi(1-azaspiro[4.5]decane)"),
        ("CCS1(=NC(=O)[C@@H](N1)C)=O", "(4S)-1-ethyl-4-methyl-4,5-dihydro-3H-1lambda6,2,5-thiadiazole-1,3-dione"),
        ("O=C(O)CCCCC1C2NC(=O)NC2CS1=O", "5-(2,5-dioxooctahydro-5lambda4-thieno[3,4-d]imidazol-4-yl)pentanoic acid"),
        ("CC[Bi+]CC", "diethylbismuthanylium"),
        ("CCOS(=O)(=O)CS(=O)(=O)OC", "ethyl methyl methanedisulfonate"),
        ("CC(C)N(C(C)C)[P@@](OCCC#N)OC", "2-cyanoethyl methyl (R)-N,N-di(propan-2-yl)phosphoramidite"),
        ("CO[S@@](=O)OCC", "ethyl methyl (R)-sulfite"),
        ("C/C=C/[S@](=O)c1ccccc1", "[(S)-(1E)-prop-1-ene-1-sulfinyl]benzene"),
        ("CC(C)(C)[P@](C)CC[P@@](C)C(C)(C)C", "(ethane-1,2-diyl)bis[(R)-tert-butyl(methyl)phosphane]"),
        ("C1CC(CS(=O)(=O)C1)[S@@](=O)N", "(R)-1,1-dioxo-1lambda6-thiane-3-sulfinamide"),
        ("O=[S@](c1ccccc1)[C@@H]1CCCC[C@@H]1F", "[(S)-(1R,2S)-2-fluorocyclohexane-1-sulfinyl]benzene"),
        ("C[C@H](Cl)[S@@](=O)Oc1ccccc1", "phenyl (S)-(1S)-1-chloroethane-1-sulfinate"),
        ("C[C@H](Cl)[S@@](=O)NCCN[S@](=O)[C@@H](Cl)C", "N,N'-(ethane-1,2-diyl)bis[(R)-(1S)-1-chloroethane-1-sulfinamide]"),
        ("c1ccccc1[S@](=O)(=N)N", "(S)-benzenesulfonimidamide"),
        ("CC(C)(C)[Si](C)(C)N=S(=O)(c1ccccc1)N", "N'-[tert-butyldi(methyl)silyl]benzenesulfonimidamide"),
        ("C[P@@](=O)(c1ccccc1)O", "(S)-methyl(phenyl)phosphinic acid"),
        ("CC(C)O[P@](C)(=O)F", "propan-2-yl (S)-methylphosphonofluoridate"),
        ("CCO[P@@](C)(=O)SCCN(C(C)C)C(C)C", "S-{2-[di(propan-2-yl)amino]ethyl} O-ethyl (R)-methylphosphonothioate"),
        ("CC[P@](=O)(O)OC", "methyl hydrogen (S)-ethylphosphonate"),
        ("CCO[P@](=O)(OC)Oc1ccccc1", "ethyl methyl phenyl (S)-phosphate"),
        ("CCO[P@](=S)(OC)Oc1ccccc1", "O-ethyl O-methyl O-phenyl (R)-phosphorothioate"),
        ("CCO[P@](=O)(OC)[O-].[Na+]", "sodium ethyl methyl (S)-phosphate"),
        ("CO[P@](=O)(N)SC", "O,S-dimethyl (R)-phosphoramidothioate"),
        ("CC(C)(C)[S@@](=O)NCCN[S@](=O)C(C)(C)C", "N,N'-(ethane-1,2-diyl)bis[(R)-2-methylpropane-2-sulfinamide]"),
        ("CC(C)(C)[S@@](=O)NCCN[S@@](=O)C(C)(C)C", "(S)-2-methyl-N-(2-{[(R)-2-methylpropane-2-sulfinyl]amino}ethyl)propane-2-sulfinamide"),
        ("C1=CC=CC=C1[S@@](=O)OCCO[S@](=O)c1ccccc1", "ethane-1,2-diyl bis[(S)-benzenesulfinate]"),
        ("CCOC(=O)C1(CCCC1)C(=O)OC", "ethyl methyl cyclopentane-1,1-dicarboxylate"),
        ("C1CN(CCN1c1ccccc1)[N@+]12CC=CC1=CC=C2", "(4S)-4-(4-phenylpiperazin-1-yl)-3H-pyrrolizin-4-ium"),
    ]);
}

#[test]
fn senior_parent_among_equal_groups() {
    check(&[
        // P-65.6.3.3.4.2: 環 > 鎖、長い鎖 > 短い鎖
        ("CC(=O)OCCc1ccccc1OC(C)=O", "2-[2-(acetyloxy)ethyl]phenyl acetate"),
        ("CC(=O)OCCc1ccccc1COC(C)=O", "2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate"),
        ("CC(=O)Oc1ccc(-c2ccc(OC(C)=O)nc2)cc1", "5-[4-(acetyloxy)phenyl]pyridin-2-yl acetate"),
        ("CC(=O)OC1CCCCC1COC(C)=O", "2-[(acetyloxy)methyl]cyclohexyl acetate"),
        ("CNC(=O)Oc1cccc(CCOC(=O)NC)c1", "3-{2-[(methylcarbamoyl)oxy]ethyl}phenyl methylcarbamate"),
        // 置換基の多い酸が先 (P-45.2.1)
        ("CNC(=O)Oc1cccc(CCOC(=O)N(C)C)c1", "2-{3-[(methylcarbamoyl)oxy]phenyl}ethyl dimethylcarbamate"),
        // N も位置番号に数える (P-45.2.1, P-45.2.2)
        ("CNC(=O)CCc1cc(CC(C)C(N)=O)ccc1C", "3-[5-(3-amino-2-methyl-3-oxopropyl)-2-methylphenyl]-N-methylpropanamide"),
        ("Cc1cccc(N(CC)CCOC)c1S(=O)(=O)c1cc(Cl)c(N)cc1Cl", "2-(4-amino-2,5-dichlorobenzene-1-sulfonyl)-N-ethyl-N-(2-methoxyethyl)-3-methylaniline"),
        ("NCCCCNCCCCNCC", "N1-(4-aminobutyl)-N4-ethylbutane-1,4-diamine"),
        ("CNC(=O)NCCNC(=O)N(C)C", "N,N-dimethyl-N'-{2-[(methylcarbamoyl)amino]ethyl}urea"),
        ("CNC(=N)NCCNC(=N)N(C)C", "N,N-dimethyl-N'-{2-[(N-methylcarbamimidoyl)amino]ethyl}guanidine"),
        ("CNC(=O)NCCNC(=S)N(C)C", "N-{2-[(dimethylcarbamothioyl)amino]ethyl}-N'-methylurea"),
        ("NC(=O)C(=O)OC1CCCCC1", "cyclohexyl oxamate"),
        ("CCOC(=O)CCc1ccccc1CCC(=O)OCCOC(=O)CCc1ccccc1CCC(=O)OCC", "ethane-1,2-diyl bis{3-[2-(3-ethoxy-3-oxopropyl)phenyl]propanoate}"),
        ("CN=P", "N-methylphosphanimine"),
        ("C[Si](C)=Nc1ccccc1", "1,1-dimethyl-N-phenylsilanimine"),
    ]);
}

#[test]
fn salts_with_counted_components() {
    check(&[
        ("NC(=S)[S-].NC(=S)[S-].[K+].[K+]", "dipotassium bis(carbamodithioate)"),
        ("[Be+2].FC(=O)[O-].FC(=O)[O-]", "beryllium bis(carbonofluoridate)"),
        // `triazane` は N3H5
        ("N.N.N.N(=O)[O-].N(=O)[O-].N(=O)[O-].[Co+3]", "cobalt(3+) trinitrite; ammonia; ammonia; ammonia"),
        ("C[n+]1ccccc1.C[n+]1ccccc1.COS([O-])(=O)=O.COS([O-])(=O)=O", "bis(1-methylpyridin-1-ium) bis(methyl sulfate)"),
        ("C[NH3+].OS(=O)(=O)S(=O)(=O)[O-]", "methanaminium hydrogen dithionate"),
        ("[Li+].COC(=O)C1CC[N-]CC1", "lithium 4-(methoxycarbonyl)piperidin-1-ide"),
        ("C1CC[NH+](CC1)CCNC(=O)CCN(CCc1ccccc1)C(=O)c1cnccn1", "1-(2-{3-[N-(2-phenylethyl)pyrazinecarboxamido]propanamido}ethyl)piperidin-1-ium"),
    ]);
}

#[test]
fn grignard_reagents() {
    check(&[
        ("C[Mg]Br", "bromo(methyl)magnesium"),
        ("CC[Mg]CC", "diethylmagnesium"),
        ("COc1ccc([Mg]Br)cc1", "bromo(4-methoxyphenyl)magnesium"),
        ("[Mg+2].[CH3-].[Br-]", "magnesium bromide methanide"),
        ("Br[Mg]CCCC[Mg]Br", "(butane-1,4-diyl)bis(bromomagnesium)"),
    ]);
}

#[test]
fn simple_hydrides_and_diborane() {
    check(&[
        // `hydrate`, `hydrochloride` は付加物の語 (P-21.1.1.2)
        ("O", "water"),
        ("Cl", "hydrogen chloride"),
        ("N", "ammonia"),
        ("S", "hydrogen sulfide"),
        ("O.Cl", "hydrogen chloride; water"),
        ("c1ccncc1.Cl", "pyridine hydrochloride"),
        // P-68.1.1.2.1
        ("BB", "diborane(4)"),
        ("CB(C)B(C)C", "tetramethyldiborane(4)"),
        ("CB(O)B(C)O", "1,2-dimethyldiborane(4)-1,2-diol"),
        ("COB(OC)B(OC)OC", "tetramethyl hypodiborate"),
    ]);
}

#[test]
fn radicals_on_other_heteroatoms() {
    check(&[
        // P-71.3
        ("[S]c1ccccc1", "phenylsulfanyl"),
        ("CC(C)(C)S[S]", "tert-butyldisulfanyl"),
        ("C[Si](C)C", "trimethylsilyl"),
        ("c1ccc([P]c2ccccc2)cc1", "diphenylphosphanyl"),
        ("C[S](=O)=O", "methanesulfonyl"),
        ("[SiH]Cc1ccccc1", "benzylsilylidene"),
        ("[B]1OCCO1", "1,3,2-dioxaborolan-2-yl"),
        ("CO[Si](OC)O[Si](OC)OC", "oxybis(dimethoxy-lambda3-silane)"),
    ]);
}

#[test]
fn silanols_and_borinic_acids() {
    check(&[
        // ヒドロキシ基はアミン・エーテルより上位
        ("CN[Si](O)(O)O", "(methylamino)silanetriol"),
        ("CO[Si](C)(C)O", "methoxydi(methyl)silanol"),
        ("O[SiH3]", "silanol"),
        ("CB(Cl)O", "methylboronochloridic acid"),
        ("OBc1ccc(N)cc1", "(4-aminophenyl)borinic acid"),
        ("CNB(O)O", "N-methylboramidic acid"),
        ("NC(=N)[SiH2][SiH2]C(N)=N", "disilane-1,2-dicarboximidamide"),
        ("CCC(=N)[Se]c1ccccc1C(=O)O", "2-(propanimidoylselanyl)benzoic acid"),
    ]);
}

#[test]
fn ambiguous_multipliers() {
    check(&[
        // `disulfinoacetate` は 1 つの酸、`bicyclopenta…` は二環に見える
        ("OS(=O)CC(=O)[O-].OS(=O)CC(=O)[O-].[Na+].[Na+]", "disodium bis(sulfinoacetate)"),
        ("C1CC2=NNC=C2C1C1=C2CCCC2=NN1", "2,2',4,4',5,5',6,6'-octahydro-3,4'-bi(cyclopenta[c]pyrazole)"),
    ]);
}

#[test]
fn acid_salts_of_bisphosphonates() {
    check(&[
        ("CC(O)(P(=O)(O)[O-])P(=O)(O)[O-].[Na+].[Na+]", "disodium dihydrogen (1-hydroxyethane-1,1-diyl)bis(phosphonate)"),
        ("NCCCC(O)(P(=O)(O)O)P(=O)(O)[O-].[Na+]", "sodium trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)"),
        ("C(P(=O)([O-])[O-])N(CP(=O)([O-])[O-])CP(=O)(O)[O-].[Na+].[Na+].[Na+].[Na+].[Na+]", "pentasodium hydrogen [nitrilotris(methylene)]tris(phosphonate)"),
        ("OP(=O)([O-])OCCOP(=O)(O)[O-].[Na+].[Na+]", "disodium ethane-1,2-diyl bis(hydrogen phosphate)"),
    ]);
}

#[test]
fn bridged_system_with_more_double_bonds() {
    check(&[
        // P-25.4.3.4.2 (j)
        ("O1CC=CC23C=CC(C=C12)CC3", "2H,7H-4a,7-ethano-1-benzopyran"),
        ("C1=CC2CCC1c1cc3ccccc3cc12", "1,4-dihydro-1,4-ethanoanthracene"),
        ("C1CC23C=CC1C=C2CCCC3", "5,6,7,8-tetrahydro-2H-2,4a-ethanonaphthalene"),
    ]);
}

#[test]
fn descriptors_on_wide_conjugated_systems() {
    check(&[
        // 節の上限で比較が途中で切れて `3E` になっていた (RDKit と OPSIN は Z)
        (
            "C1=C(c2ccccc2)C(=C)c2c(C#N)c3c(c(C#N)c21)/C(=C(\\C#N)c1ccccc1)C(c1ccccc1)=C3C#N",
            "(3Z)-3-[cyano(phenyl)methylidene]-7-methylidene-2,6-diphenyl-3,7-dihydro-s-indacene-1,4,8-tricarbonitrile",
        ),
    ]);
}

#[test]
fn resonance_forms_and_counted_elements() {
    check(&[
        ("CCOP1(=NC(=NC(=N1)N)N(C)C)OCC", "2,2-diethoxy-N4,N4-dimethyl-1,3,5,2lambda5-triazaphosphinine-4,6-diamine"),
        ("CC[NH+](C)C.[Cl-].II.II", "N,N-dimethylethanaminium chloride; diiodine; diiodine"),
    ]);
}

/// 骨格置換命名の鎖も、まず主特性基の数で選ぶ (P-44.1.1)
#[test]
fn replacement_chains_with_most_groups() {
    check(&[
        ("C(CSCCSC(CCSCCSCC(=O)O)(COCCOCCCC)COCCOCCCC)(=O)O", "7,7-bis[(2-butoxyethoxy)methyl]-3,6,10,13-tetrathiapentadecane-1,15-dioic acid"),
        ("OC(=O)c1ccccc1C(COCCOCC(=O)O)OCCOCC(=O)O", "7-(2-carboxyphenyl)-3,6,9,12-tetraoxatetradecane-1,14-dioic acid"),
    ]);
}

/// 付加成分は上位の環系から選び、次に縮合位置の低いもの (P-25.3.4.2.2)
#[test]
fn attached_fusion_components() {
    check(&[
        ("O1C=NC2=C1C1=C(C3=CC=CC=C23)CC=C1", "8H-cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole"),
        ("S1C2=C(C=C1)C1=C(C3=C4C=CC=CC4=CC=C23)C2=CC=CC=C2C=C1", "naphtho[2',1':3,4]phenanthro[1,2-b]thiophene"),
        ("C=1C=2C(C=C3N=C4C=CC=CC4=CC13)=CC=1C2N2C(=C3C=CC=CC13)C=CC2", "7H-pyrrolo[2'',1'':1',2']isoquinolino[4',3':4,5]cyclopenta[1,2-b]acridine"),
    ]);
}

/// 接尾語と多重結合のロカントは、置換基の数より先 (P-44.4.1 (h)-(j), P-45.2.1)
#[test]
fn locants_before_substituent_counts() {
    check(&[
        ("C=CCC(C(=CC)C)C=C(C)C", "5-methyl-4-(2-methylprop-1-en-1-yl)hepta-1,5-diene"),
        ("CCCNC(CC1=C(C=C(C=C1)Cl)Cl)CC2=NC=NN2C", "N-[1-(2,4-dichlorophenyl)-3-(1-methyl-1H-1,2,4-triazol-5-yl)propan-2-yl]propan-1-amine"),
        ("CC1=C(SC(=N1)NC(=O)C2=CSC(=N2)NC3=NC=CC=N3)C(=O)N(C)C", "N-[5-(dimethylcarbamoyl)-4-methyl-1,3-thiazol-2-yl]-2-[(pyrimidin-2-yl)amino]-1,3-thiazole-4-carboxamide"),
        ("CC1=NC=C(C=C1)CC(=O)NC(C2=CC(=C(C=C2)F)F)C(=O)NC", "2-(3,4-difluorophenyl)-N-methyl-2-[2-(6-methylpyridin-3-yl)acetamido]acetamide"),
        ("CC(C)(C)[CH2-].[Na+]", "sodium 2,2-dimethylpropan-1-ide"),
        ("C1=[N+](C=CC2=C(N=CC=C12)[N+](C)(C)C)C", "N,N,N,2-tetramethyl-2,6-naphthyridin-2-ium-5-aminium"),
        ("C1(CC(CC1)([SiH](N)C)[SiH2]CN)O", "3-[amino(methyl)silyl]-3-[(aminomethyl)silyl]cyclopentan-1-ol"),
        ("[CH2]CC1=CC(=CC=C1)[C]C", "2-[3-(1,1-diyloethyl)phenyl]ethyl"),
        ("[CH-]1CCC(CC1)S(=O)(=O)[O-]", "cyclohexan-1-ide-4-sulfonate"),
        ("OC(=O)OOC(=O)O", "2-peroxydicarbonic acid"),
        ("[O-]C(=O)OOC(=O)[O-].[K+].[K+]", "dipotassium 2-peroxydicarbonate"),
        ("OC(=O)OC(=O)O", "dicarbonic acid"),
        ("[1H]c1c(C)cccc1N", "3-methyl(2-1H)aniline"),
        ("CC[77Se][77Se]C", "[methyl(77Se2)diselanyl]ethane"),
        ("[18F-].[Na+]", "sodium (18F)fluoride"),
        ("[131I-].[131I-].[Ca+2]", "calcium bis[(131I)iodide]"),
        ("[14C-]#N.[K+]", "potassium (14C)cyanide"),
        ("[35S](=O)(=O)([O-])[O-].[Na+].[Na+]", "disodium (35S)sulfate"),
        ("[15N+](=[18O])([18O-])[18O-].[K+]", "potassium (15N,18O3)nitrate"),
        ("O=[11C]=O", "(11C)carbon dioxide"),
        ("[3H]c1ccc(cc1)-c1ccc(cc1)C(=O)CC", "1-[(4'-3H)[1,1'-biphenyl]-4-yl]propan-1-one"),
        ("OS(=O)(=O)[18OH]", "(18O)sulfuric acid"),
        // 同位体でない指示水素の付いた基は括弧に入れる
        ("CCC(CC)C(=O)NCc1ccc2OCOc2c1", "N-[(2H-1,3-benzodioxol-5-yl)methyl]-2-ethylbutanamide"),
        // 水素の同位体 (P-82)
        ("[2H]C([2H])([2H])Oc1ccccc1", "(2H3)methoxybenzene"),
        ("c1ccccc1NN=C(c1ccccc1)N=Nc1ccccc1", "1,3,5-triphenylformazan"),
        ("NN=C(c1ccccc1)N=Nc1ccccc1", "1,3-diphenylformazan"),
        ("O=C(N=Nc1ccccc1)N=Nc1ccccc1", "bis(phenyldiazenyl)methanone"),
        ("O=C(N=Nc1ccccc1)c1ccccc1", "phenyl(phenyldiazenyl)methanone"),
        ("OC(=O)c1ccc(cc1)C(=O)N=Nc1ccccc1", "4-(phenyldiazenecarbonyl)benzoic acid"),
        ("O=CN=Nc1ccccc1", "phenyldiazenecarbaldehyde"),
        ("CC(=O)OI(OC(C)=O)c1ccccc1", "phenyl-lambda3-iodanediyl diacetate"),
        ("CCCC[Sn](CCCC)(OC(C)=O)OC(C)=O", "dibutylstannanediyl diacetate"),
        ("O=P(CCP(=O)(c1ccccc1)c1ccccc1)(c1ccccc1)c1ccccc1", "(ethane-1,2-diyl)bis(diphenyl-lambda5-phosphanone)"),
        ("CC(C)(C)P(C)(=O)CP(=O)(C)C(C)(C)C", "methylenebis[tert-butyl(methyl)-lambda5-phosphanone]"),
        ("C(C(C(F)(F)F)(F)F)(N(F)F)=NF", "octafluoropropanimidamide"),
        ("O=P(N=[N+]=[N-])(Oc1ccccc1)Oc1ccccc1", "diphenyl phosphorazidate"),
        ("O=P(C#N)(OCC)OCC", "diethyl phosphorocyanidate"),
        ("S=P(N=C=S)(OCC)OCC", "O,O-diethyl phosphor(isothiocyanatido)thioate"),
        ("CN(C)P(=O)(N=C=O)Cl", "N,N-dimethylphosphoramidisocyanatidic chloride"),
        ("O=P(N=C=O)(N=C=O)N=C=O", "phosphoryl triisocyanate"),
        ("O=S(=O)(F)N=C=O", "sulfurisocyanatidic fluoride"),
        ("CC(C)(C)OC(=O)N=[N+]=[N-]", "tert-butyl carbonazidate"),
        ("CCOC(=O)C#N", "ethyl carbonocyanidate"),
        ("CCOC(=O)N=C=S", "ethyl carbon(isothiocyanatidate)"),
        ("C#CC=CC#C", "hex-3-ene-1,5-diyne"),
        ("S(=O)=CCC", "propylidene-lambda4-sulfanone"),
        ("C=S(C)(C)=O", "dimethyl(methylidene)-lambda6-sulfanone"),
        ("ClC1OOO1", "chlorotrioxetane"),
        ("OC(=O)C(=NNc1ccccc1)N=Nc1ccccc1", "1,5-diphenylformazan-3-carboxylic acid"),
        ("CC(=O)C(=NNc1ccccc1)N=Nc1ccccc1", "1-(phenyldiazenyl)-1-(phenylhydrazinylidene)propan-2-one"),
        ("c1ccccc1NN=C(c1ccccc1)N=Nc1ccc(C(=O)O)cc1", "4-(3,5-diphenylformazan-1-yl)benzoic acid"),
        ("[2H]CCO", "(2-2H1)ethan-1-ol"),
        ("[13cH]1[13cH][13cH][13cH][13cH][13c]1C(=O)O", "(1,2,3,4,5,6-13C6)benzoic acid"),
        ("[13cH]1[13cH][13cH][13cH][13cH][13c]1NC(=O)C", "N-(13C6)phenylacetamide"),
        ("CCO[2H]", "ethan(2H)ol"),
        ("OCCO[2H]", "2-hydroxyethan-1-(2H)ol"),
        ("CC(=O)O[2H]", "(O-2H)acetic acid"),
        ("CC(=O)N[2H]", "(N-2H1)acetamide"),
        ("[2H]N([2H])c1ccccc1", "(N-2H2)aniline"),
        ("[2H]N([2H])CC(=O)O", "[(2H2)amino]acetic acid"),
        ("[2H]C([2H])([2H])C#N", "(2H3)acetonitrile"),
        ("[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]", "(2H6)benzene"),
        ("[2H]c1cc([2H])[15n]cc1", "(2,4-2H2,15N)pyridine"),
        ("[2H]C1([2H])Cc2ccccc2N1", "2,3-dihydro(2,2-2H2)-1H-indole"),
        ("C[14CH2]C([2H])([2H])C", "(3-14C,2,2-2H2)butane"),
        ("[2H]C(C)C[C@H]([3H])C", "(2R)-(4-2H1,2-3H1)pentane"),
        ("FC(F)(F)C[2H]", "1,1,1-trifluoro(2-2H1)ethane"),
        ("[2H]C(=O)CC", "(1-2H)propanal"),
        ("[2H]C(=O)N(C)C", "N,N-dimethyl(2H)formamide"),
        ("[2H]N([2H])[2H]", "(2H3)ammonia"),
        ("[2H][B-]([2H])([2H])[2H].[Na+]", "sodium (2H4)boranuide"),
        ("CNN([2H])[2H]", "2-methyl(1,1-2H2)hydrazine"),
        ("CN(C)C(=O)SSC(=O)N(C)C", "N1,N1,N3,N3-tetramethyl-2-dithioperoxydicarbonic diamide"),
        ("N=C=O", "isocyanic acid"),
        ("CC(C)(C)OC(=O)OC(=O)O", "tert-butyl hydrogen dicarbonate"),
        ("OC(=S)CCC(O)=S", "butanebis(thioic O-acid)"),
        ("S1C2(SC3(SC11C4CCC(C1)C4)C1CCC(C3)C1)C1CCC(C2)C1", "trispiro[[1,3,5]trithiane-2,2':4,2'':6,2'''-tris(bicyclo[2.2.1]heptane)]"),
        ("O1C2(OC3=CC=CC=C13)C1(CC3(CC2)OCCO3)OCCO1", "trispiro[[1,3]benzodioxole-2,1'-cyclohexane-2',2'':4',2'''-bis([1,3]dioxolane)]"),
        ("C12(CCCCC1)SCCC1(SC3(C2)C=C2C=CC=CC2=C3)CCCC1", "trispiro[cyclohexane-1,2'-[1,5]dithiocane-6',1''-cyclopentane-4',2'''-indene]"),
        ("C12=C(OC3(CO1)CC1(CC4(CC3)CCCC4)CCCC1)C=CC=C2", "3H-trispiro[[1,4]benzodioxine-2,1'-cycloheptane-3',1'':5',1'''-bis(cyclopentane)]"),
        ("C12(CCCC1)CC1(CC3(C2)C=CC2=CC=CC=C32)N=CC=N1", "trispiro[cyclopentane-1,1'-cyclohexane-3',2''-imidazole-5',1'''-indene]"),
        ("C12(CCCCC1)SCCC1(SC3(C2)C=C2C=CC=CC2=C3)CCCCC1", "trispiro[bis(cyclohexane)-1,2':6',1''-[1,5]dithiocane-4',2'''-indene]"),
        ("C12(CCCCC1)CC1(CC2)CC=2C(OC1)=CC1(C2)CCCCC1", "2''H,4''H-trispiro[cyclohexane-1,1'-cyclopentane-3',3''-cyclopenta[b]pyran-6'',1'''-cyclohexane]"),
        ("c1ncc(cn1)-c1cnccn1", "5-(pyrazin-2-yl)pyrimidine"),
        ("c1coc(n1)-c1ccon1", "3-(1,3-oxazol-2-yl)-1,2-oxazole"),
        ("C1(CCC(CC1)CC1CCC(CC1)CC1CCCCC1)COCC1CCCCC1", "1-[(cyclohexylmethoxy)methyl]-4-{[4-(cyclohexylmethyl)cyclohexyl]methyl}cyclohexane"),
    ]);
}

/// イミドリン酸・小分子の付加物・`…en-…-octayne`。
#[test]
fn phosphorimidic_acids_and_adducts() {
    check(&[
        ("CCOP(I)OCC", "diethyl phosphoroiodidite"),
        ("CC(=O)O.N", "acetic acid; ammonia"),
        ("[2H]O[2H]", "(2H2)water"),
        ("CN=P(N(C)C)(N(C)C)N(C)C", "N,N,N',N',N'',N'',N'''-heptamethylphosphorimidic triamide"),
        ("COP(OC)(OC)=Nc1ccccc1", "trimethyl N-phenylphosphorimidate"),
        ("ClP(=Nc1ccccc1)(c1ccccc1)c1ccccc1", "N,P,P-triphenylphosphinimidic chloride"),
        ("CN=P(O)(c1ccccc1)c1ccccc1", "N-methyl-P,P-diphenylphosphinimidic acid"),
        ("N=P(Cl)(Cl)Cl", "phosphorimidic trichloride"),
        ("c1ccc(cc1)P(=[Se])(c1ccccc1)c1ccccc1", "triphenyl-lambda5-phosphaneselone"),
        ("C1=CC=C2C#CC3=CC=C(C=C3)C#CC4=CC=CC=C4C#CC#CC5=CC=CC=C5C#CC6=CC=C(C=C6)C#CC7=CC=CC=C7C#CC#CC2=C1", "5,6,7,8,13,14,19,20,25,26,27,28,33,34,39,40-hexadecadehydro-15,18:35,38-diethenotetrabenzo[a,g,q,w][32]annulene"),
    ]);
}

/// 同順位の基本成分の位置 (P-25.3.4.2.1, P-25.3.4.2.4)。
#[test]
fn placement_of_equal_parent_components() {
    check(&[
        ("s1cc2ccsc2c1", "thieno[3,4-b]thiophene"),
        ("o1cc2ccoc2c1", "furo[3,4-b]furan"),
        ("c1ccc2c(c1)[nH]c1c2ccc2[nH]c3ccccc3c12", "5,12-dihydroindolo[3,2-a]carbazole"),
        ("Oc1cc2CCN3Cc4c(O)c(O)ccc4CC3c2cc1O", "5,8,13,13a-tetrahydro-6H-isoquinolino[3,2-a]isoquinoline-2,3,9,10-tetrol"),
    ]);
}

/// 同じ環 2 つのスピロ: `spirobi` (P-24.3.1) と、C2 対称の中心の R/S (P-93.5.3.2)。
#[test]
fn spiro_of_equal_rings() {
    check(&[
        ("C1CCO[C@]2(C1)CCCCO2", "(6S)-1,7-dioxaspiro[5.5]undecane"),
        ("C1CCO[C@@]2(C1)CCCCO2", "(6R)-1,7-dioxaspiro[5.5]undecane"),
        ("C[C@H]1CCC[C@]2(O1)CCC[C@H](C)O2", "(2S,6R,8S)-2,8-dimethyl-1,7-dioxaspiro[5.5]undecane"),
        ("C1CC[C@]2(C1)CCCC2", "spiro[4.4]nonane"),
        ("O=C1CC2CC1CC21CC2CCC1C2", "2,2'-spirobi[bicyclo[2.2.1]heptan]-5-one"),
    ]);
}

/// `ethen-1-yl` と、ロカントのいらない 2 炭素の接頭語 (P-14.3.4.4, P-32.3)。
#[test]
fn two_carbon_unsaturated_prefixes() {
    check(&[
        ("OC(=O)c1ccc(/C=C/c2ccccc2)cc1", "4-[(E)-2-phenylethen-1-yl]benzoic acid"),
        ("C=C(Cl)c1ccc(C(=O)O)cc1", "4-(1-chloroethen-1-yl)benzoic acid"),
        ("O=C=Cc1ccc(C(=O)O)cc1", "4-(oxoethenyl)benzoic acid"),
        ("C(#Cc1ccccc1)c1ccc(C(=O)O)cc1", "4-(phenylethynyl)benzoic acid"),
        ("C=Cc1ccc(C(=O)O)cc1", "4-ethenylbenzoic acid"),
        ("Cl/C=C/Cl", "(1E)-1,2-dichloroethene"),
        ("OC(=O)c1ccc(C/C=N/OC)cc1", "4-[(2E)-2-(methoxyimino)ethyl]benzoic acid"),
    ]);
}

/// 端の 2 つの枝が立体だけで違う二重結合 (CIP の規則 3〜5)。順位は RDKit の CIPLabeler と同じ。
#[test]
fn double_bonds_ranked_by_stereo() {
    check(&[
        (r"C\C=C/C(/C=C/C)=C/C", "(2Z,4E,5E)-4-ethylidenehepta-2,5-diene"),
        ("C1(/C/C(C1)=C/C)=C/C", "(1E,3E)-1,3-diethylidenecyclobutane"),
        (r"C\C=C1/CC/C(=C\C)/CC1", "(1Z,4Z)-1,4-diethylidenecyclohexane"),
        ("C1(/CC[C@H](C)CC1)=N/O", "(1Z,4R)-N-hydroxy-4-methylcyclohexan-1-imine"),
        ("C/C=C(/[C@@H](C)Cl)[C@H](C)Cl", "(2E,4R)-4-chloro-3-[(1S)-1-chloroethyl]pent-2-ene"),
        (r"C\C=C1/C[C@H](O)C[C@H](O)C1", "(1R,3S,5E)-5-ethylidenecyclohexane-1,3-diol"),
    ]);
}

/// 反転しても同じ分子になる印 (スピロ中心の向きが書かれていない) は読み捨てる。書かれていれば R/S が付く。
#[test]
fn marks_without_meaning() {
    check(&[
        ("N[C@H]1CC2(C1)C[C@H](O)C2", "6-aminospiro[3.3]heptan-2-ol"),
        ("Cl[C@H]1C[C@]2(C1)C[C@@H](Cl)C2", "(2R,4S,6R)-2,6-dichlorospiro[3.3]heptane"),
    ]);
}

/// 複素単環とベンゼンの縮合は、ベンゼン環で付く場合も 1 つの成分 (P-25.3.5)。複素環があればベンゼンは母体にならない。
#[test]
fn benzo_heterocycles_as_attached_components() {
    check(&[
        ("N1=CC=CC2=CC3=C(C=C12)C=C1C(ON=C1)=C3", "[1,2]benzoxazolo[6,5-g]quinoline"),
        ("c1cnc2cc3cc4sccc4cc3cc2c1", "[1]benzothieno[5,6-g]quinoline"),
        ("c1cc2cc3ccccc3cc2s1", "naphtho[2,3-b]thiophene"),
        ("O1c2ccccc2B2c3ccccc3Oc3cccc1c23", "benzo[b][1,4]benzoxaborinino[4,3,2-de][1,4]benzoxaborinine"),
    ]);
}

/// ベンゼン環がほかの保持名の成分にも入る benzo 複素環も、炭素環より先に母体にする (P-25.3.1.3)。
#[test]
fn heterocyclic_parent_before_carbocyclic() {
    check(&[
        ("C1OCC=2C3=C(C=C4C(=C13)CCC1CCCC41)OC2", "1,6b,7,8,9,9a,10,11-octahydro-3H-furo[4,3,2-de]indeno[4,5-h][2]benzopyran"),
        ("C=1OCC2=C3C(=CC=CC13)OC2", "2H,3H-furo[4,3,2-de][2]benzopyran"),
        ("c1cc2cc3ccccc3cc2s1", "naphtho[2,3-b]thiophene"),
    ]);
}

/// 環の橋 (P-25.4.2.1.3, .5) と、同順位の橋の選び方 (番号は置換基で選ぶ)。
#[test]
fn ring_bridges() {
    check(&[
        ("c1ccc2c(c1)C1c3ccccc3C2c2ccccc12", "9,10-dihydro-9,10-[1,2]benzenoanthracene"),
        ("CN1C(=O)C2C(C1=O)C1c3ccccc3C2c2ccccc12", "13-methyl-9,10-dihydro-11H-9,10-[3,4]epipyrroloanthracene-12,14(13H,15H)-dione"),
        ("C1OCC2C1C1c3ccccc3C2c2ccccc12", "9,10,11,12,14,15-hexahydro-9,10-[3,4]furanoanthracene"),
        ("OC(=O)c1ccc2c(c1)C1c3ccccc3C2c2ccccc12", "9,10-dihydro-9,10-[1,2]benzenoanthracene-2-carboxylic acid"),
        ("CCCCCCC(C)(C)c1ccc2c(c1)OC1C(O)C3CC(C21)C3(C)C", "2,2-dimethyl-7-(2-methyloctan-2-yl)-1,2,3,4,4a,9b-hexahydro-1,3-methanodibenzo[b,d]furan-4-ol"),
    ]);
}

/// 枝分かれした対称な連結基: 母体の数を最大にする (P-15.3.2.4, P-51.3)。
#[test]
fn branched_multiplicative_linkers() {
    check(&[
        ("OP(O)(=O)CN(CP(O)(O)=O)CCN(CP(O)(O)=O)CP(O)(O)=O", "{ethane-1,2-diylbis[nitrilobis(methylene)]}tetrakis(phosphonic acid)"),
        ("OCc1cc(CO)cc(Oc2cc(CO)cc(CO)c2)c1", "[oxydi(benzene-5,1,3-triyl)]tetramethanol"),
        ("C(O)C=1N=NC=C(C1CO)OC=1C(=C(N=NC1)CO)CO", "[oxydi(pyridazine-5,3,4-triyl)]tetramethanol"),
        ("OC(=O)COc1cc(OCC(O)=O)cc(c1)CCc1cc(OCC(O)=O)cc(OCC(O)=O)c1", "2,2',2'',2'''-{ethane-1,2-diylbis[benzene-5,1,3-triylbis(oxy)]}tetraacetic acid"),
        ("OC(=O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O", "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid"),
    ]);
}

/// 高次の縮合の位置: 炭素単環の側は省き (P-25.5.2)、anthracene は周囲をまわる向きに書く (P-25.5)。
#[test]
fn higher_order_fusion_locants() {
    check(&[
        ("O=C1NC(=O)c2ccc3c4cccc5cccc(c54)c4ccc1c2c34", "1H-benzo[10,5]anthra[2,1,9-def]isoquinoline-1,3(2H)-dione"),
        ("C1=C2C(=CC3=CC=CC=C13)C=1C3=C(C=CC3=C2)C1", "cyclobuta[1,7]indeno[5,6-b]naphthalene"),
        ("N=1C=2C(=CC=CC1)C=C1C3=C4C=5C(=CC=C4C=C1C2)OCOC5C=C3", "2H-[1,3]benzodioxino[6',5',4':10,5,6]anthra[2,3-b]azepine"),
    ]);
}

/// mancude の環と飽和した環の環集合 (P-31.2.3.3.5, P-54.3) と、不飽和の環集合 (P-31.1.7)。
#[test]
fn hydro_ring_assemblies() {
    check(&[
        ("N1C(CCCC1)C1=NC=CC=C1", "1,2,3,4,5,6-hexahydro-2,2'-bipyridine"),
        ("C1CCN(CC1)c1ccccn1", "3,4,5,6-tetrahydro-2H-1,2'-bipyridine"),
        ("C1=C(CCCC1)c1ccc(O)cc1", "2',3',4',5'-tetrahydro[1,1'-biphenyl]-4-ol"),
        ("O=C1C=C(CCC1)c1ccccc1", "5,6-dihydro[1,1'-biphenyl]-3(4H)-one"),
        ("O=C1C=CC(=O)C=C1c1ccccc1", "[1,1'-biphenyl]-2,5-dione"),
        ("C1CCCCC1c1ccc(cc1)c1ccccc1", "1,2,3,4,5,6-hexahydro-1,1':4',1''-terphenyl"),
        ("C1CCCCC1c1ccccc1", "cyclohexylbenzene"),
        ("OC1CC(CCC1)c1ccccc1", "3-phenylcyclohexan-1-ol"),
        ("C1CCCCC1(c1ccccc1)c1ccccc1", "1,1'-(cyclohexane-1,1-diyl)dibenzene"),
        ("C1=C(CCCC1)C1C=CCCC1", "[1,1'-bi(cyclohexane)]-1,2'-diene"),
        ("C1=CCCC(C1)C1CCCCC1", "[1,1'-bi(cyclohexan)]-3-ene"),
        ("C1=CC2CC1CC2C1CC2CC1C=C2", "[2,2'-bi(bicyclo[2.2.1]heptane)]-5,5'-diene"),
        ("OC(=O)C1C(C2CC2)=C1C1CC1", "[1,1':2',1''-tercyclopropan]-1'-ene-3'-carboxylic acid"),
        ("C12C3(CC(C=C1)C2)C1CCC(C3)C1", "2,2'-spirobi[bicyclo[2.2.1]heptan]-5-ene"),
        ("C1SCC23C=CC=CC12CC3", "1H,3H-3a,7a-ethano-2-benzothiophene"),
    ]);
}

/// 環の中の三重結合: mancude の環の名前に `didehydro` を付ける (P-31.2.4)。
#[test]
fn didehydro_rings() {
    check(&[
        ("C1#CC=CC=C1", "1,2-didehydrobenzene"),
        ("N=1C#CC=CC1", "2,3-didehydropyridine"),
        ("[SiH2]1[SiH2]C#C[SiH2][SiH2]C=C1", "3,4-didehydro-1,2,5,6-tetrahydro-1,2,5,6-tetrasilocine"),
        ("[SiH2]1[SiH2]C#C[SiH2][SiH2]C#C1", "3,4,7,8-tetradehydro-1,2,5,6-tetrahydro-1,2,5,6-tetrasilocine"),
        ("OC(=O)CCC(=O)N1Cc2ccccc2C#Cc2ccccc12", "4-[11,12-didehydrodibenzo[b,f]azocin-5(6H)-yl]-4-oxobutanoic acid"),
        ("C1CCC#CCCC1", "cyclooctyne"),
        ("C1CC2C(CO)C2CCC#C1", "(bicyclo[6.1.0]non-4-yn-9-yl)methanol"),
    ]);
}

/// 第四級アンモニウムの橋 (P-73.3.1)。
#[test]
fn ammonium_bridges() {
    check(&[
        ("C[N+]1(C)CCC23CCCCC2C1Cc1ccc(O)cc13", "6-hydroxy-11,11-dimethyl-1,3,4,9,10,10a-hexahydro-2H-10,4a-(azanoethano)phenanthren-11-ium"),
        ("C[N+]1(C)C2CCC1c1ccccc12", "9,9-dimethyl-1,2,3,4-tetrahydro-1,4-azanonaphthalen-9-ium"),
        ("N#[O+].F[B-](F)(F)F", "nitrosonium tetrafluoroborate"),
    ]);
}

/// 同じ付加成分が 5 つ以上: `buta[1,3]dieno` の橋や von Baeyer 名にしない。
#[test]
fn many_benzo_prefixes() {
    let ring = |x: &str, last: &str, n: usize| {
        let mut s = String::from("C1=CC=C2C(=C1)");
        for i in 0..n - 1 {
            s += &format!("{x}C%{0}=CC=CC=C%{0}", 20 + i);
        }
        s + last
    };
    assert_eq!(smiles_to_iupac(&ring("C(=O)", "C2=O", 7)).unwrap(), "5H-heptabenzo[a,d,g,j,m,p,s][21]annulene-5,10,15,20,25,30,35-heptone");
    assert_eq!(smiles_to_iupac(&ring("O", "O2", 5)).unwrap(), "pentabenzo[b,e,h,k,n][1,4,7,10,13]pentaoxacyclopentadecine");
}

/// P-28.3: `septi`, `octi`, `novi`, `deci`。
#[test]
fn long_ring_assemblies() {
    let chain = |first: &str, unit: &str, last: &str, n: usize| (0..n - 2).fold(first.to_string(), |s, i| s + &unit.replace('@', &format!("%{}", 20 + i))) + last;
    assert_eq!(
        smiles_to_iupac(&chain("c1ccsc1", "-c@ccc(s@)", "-c1cccs1", 8)).unwrap(),
        "2,2':5',2'':5'',2''':5''',2'''':5'''',2''''':5''''',2'''''':5'''''',2'''''''-octithiophene"
    );
    assert_eq!(
        smiles_to_iupac(&chain("c1ccc(cc1)", "-c@ccc(cc@)", "-c1ccccc1", 7)).unwrap(),
        "1,1':4',1'':4'',1''':4''',1'''':4'''',1''''':4''''',1''''''-septiphenyl"
    );
}

#[test]
fn long_assembly_brackets() {
    let n = smiles_to_iupac("NCc1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccccc1").unwrap();
    assert!(n.starts_with("([1,1':4',1'':") && n.ends_with("-septiphenyl]-4-yl)methanamine"), "{n}");
}

#[test]
fn polyphosphoric_acids() {
    for (s, n) in [
        ("OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "pentaphosphoric acid"),
        ("COP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "methyl pentahydrogen tetraphosphate"),
        ("COP(=O)(O)OP(=O)(O)OCC", "1-ethyl 3-methyl dihydrogen diphosphate"),
        ("COP(=O)(OC)OP(=O)(O)O", "1,1-dimethyl dihydrogen diphosphate"),
        ("COP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OC", "1,7-dimethyl tetrahydrogen tetraphosphate"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// チオ酸は水素の付く原子を並べる (P-65.2.1.5, P-67.1.2.6)。
#[test]
fn thio_acids_of_phosphorus_and_carbon() {
    for (s, n) in [
        ("OP(=S)(O)O", "phosphorothioic O,O,O-acid"),
        ("OP(=S)(O)S", "phosphorodithioic O,O,S-acid"),
        ("CP(=O)(O)S", "methylphosphonothioic O,S-acid"),
        ("CNP(=S)(O)O", "N-methylphosphoramidothioic O,O-acid"),
        ("CCP(=[Se])(O)O", "ethylphosphonoselenoic O,O-acid"),
        ("CCOP(=S)(O)O", "O-ethyl O,O-dihydrogen phosphorothioate"),
        ("CCOP(=O)(O)S", "O-ethyl O,S-dihydrogen phosphorothioate"),
        ("CCSP(=O)(O)O", "S-ethyl O,O-dihydrogen phosphorothioate"),
        ("OP(=S)(O)[O-].[Na+]", "sodium O,O-dihydrogen phosphorothioate"),
        ("OC(=O)S", "carbonothioic S-acid"),
        ("OC(=S)O", "carbonothioic O,O-acid"),
        ("SC(=S)S", "carbonotrithioic acid"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// ボロン酸・ボリン酸のエステルと塩 (P-67.1.3.2, P-68.1.4.1)。
#[test]
fn esters_of_boronic_and_borinic_acids() {
    for (s, n) in [
        ("CCB(OC)OC", "dimethyl ethylboronate"),
        ("CCB(O)OC", "methyl hydrogen ethylboronate"),
        ("c1ccccc1OB(C)C", "phenyl dimethylborinate"),
        ("CCC(CO)B(C(CC)CO)OC", "methyl bis(1-hydroxybutan-2-yl)borinate"),
        ("c1ccccc1B(c1ccccc1)[O-].[Na+]", "sodium diphenylborinate"),
        ("CB(C)OCCOB(C)C", "ethane-1,2-diyl bis(dimethylborinate)"),
        ("CCOB(OCC)c1ccc(cc1)B(OCC)OCC", "tetraethyl (1,4-phenylene)bis(boronate)"),
        ("OB(c1ccccc1)OB(O)c1ccccc1", "oxybis(phenylborinic acid)"),
        // ホウ素のアミンと、OH を置き換えた酸 (P-67.1.2.6.2, P-68.1.4.1)
        ("CB(C)N", "1,1-dimethylboranamine"),
        ("NB(N)c1ccccc1", "phenylboranediamine"),
        ("NB(N)N", "boranetriamine"),
        ("CN(C)B(Cl)N(C)C", "1-chloro-N,N,N',N'-tetramethylboranediamine"),
        ("C[Si](C)(C)N(B(N([Si](C)(C)C)[Si](C)(C)C))[Si](C)(C)C", "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine"),
        ("CCCCBNBNBCCCC", "N,N'-bis(butylboranyl)boranediamine"),
        ("CBNBC", "1-methyl-N-(methylboranyl)boranamine"),
        ("CB(C)N[SiH3]", "N-(dimethylboranyl)silanamine"),
        ("CB(O)NC", "B,N-dimethylboronamidic acid"),
        ("CB(OC)NC", "methyl B,N-dimethylboronamidate"),
        ("CN(C)B(O)O", "N,N-dimethylboramidic acid"),
        ("CB(C)S", "dimethylborinothioic acid"),
        ("CB(O)S", "methylboronothioic acid"),
        ("CSB(SC)SC", "trimethyl borotrithioate"),
        ("COB(O)SCC", "S-ethyl O-methyl hydrogen borothioate"),
        ("CCB(O)Cl", "ethylboronochloridic acid"),
        ("COB(Cl)OC", "dimethyl borochloridate"),
        ("NB(c1ccccc1)C(=O)O", "amino(phenyl)boranecarboxylic acid"),
        ("C[S@](=O)c1ccccc1", "(S)-(methanesulfinyl)benzene"),
        ("C[S@](=O)c1ccc(C)cc1", "1-[(S)-methanesulfinyl]-4-methylbenzene"),
        // 橋の酸素を替えたポリリン酸とその誘導体 (P-67.2.2.2 – P-67.2.4)
        ("OP(=O)(O)NP(=O)(O)O", "2-imidodiphosphoric acid"),
        ("CCOP(=O)(OCC)SP(=O)(OCC)OCC", "tetraethyl 2-thiodiphosphate"),
        ("COP(=O)(O)OP(=O)(O)NP(=O)(O)O", "5-methyl tetrahydrogen 2-imidotriphosphate"),
        ("COP(=O)(O)NP(=O)(O)NP(=O)(O)OCC", "1-ethyl 5-methyl trihydrogen 2,4-diimidotriphosphate"),
        ("ClP(=O)(Cl)SP(=O)(Cl)Cl", "2-thiodiphosphoric tetrachloride"),
        ("CN(C)P(=O)(N(C)C)OP(=O)(N(C)C)N(C)C", "octamethyldiphosphoric tetraamide"),
        ("CNP(=O)(N)NP(=O)(N)N", "N1-methyl-2-imidodiphosphoric tetraamide"),
        // 二炭酸の橋や C=O を替えたもの (P-65.2.3.1.2, P-66.1.6.1.4, P-66.1.6.3)
        ("CC(C)(C)OC(=O)N(c1ccccn1)C(=O)OC(C)(C)C", "di-tert-butyl 2-(pyridin-2-yl)-2-imidodicarbonate"),
        ("OC(=O)NC(=O)O", "2-imidodicarbonic acid"),
        ("CCOC(=O)N(CCN(C(=O)OCC)C(=O)OCC)C(=O)OCC", "tetraethyl 2,2'-(ethane-1,2-diyl)bis(2-imidodicarbonate)"),
        ("CNC(=S)NC(N)=O", "N1-methyl-2-imido-1-thiodicarbonic diamide"),
        ("NC(=O)OC(N)=O", "dicarbonic diamide"),
        ("NC(=S)SC(N)=S", "1,2,3-trithiodicarbonic diamide"),
        ("CN(C)C(=S)SSC(=S)N(C)C", "N1,N1,N3,N3-tetramethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide"),
        // シュウ酸と過酸の接頭語 (P-65.1.7.2.1, P-66.1.1.4.1.2, P-66.1.1.4.5.1, P-65.1.4.2)
        ("OC(=O)C(=O)c1ccccc1C(=O)O", "2-oxalobenzoic acid"),
        ("OC(=O)C(=O)Nc1ccccc1C(=O)O", "2-(oxaloamino)benzoic acid"),
        ("NC(=O)C(=O)c1ncccc1C(=O)O", "2-oxamoylpyridine-3-carboxylic acid"),
        ("NC(=O)C(=O)Nc1ccccc1C(=O)O", "2-(oxamoylamino)benzoic acid"),
        ("CN(C)C(=O)C(=O)c1ccccc1C(=O)O", "2-(dimethyloxamoyl)benzoic acid"),
        ("OOC(=O)c1ccccc1C(=O)O", "2-carbonoperoxoylbenzoic acid"),
        // 酸ハロゲン化物・イミド酸・ヒドラゾン酸の接頭語 (P-65.1.7.2.2, P-65.2.1.5, P-65.5.4)
        ("ClC(=O)c1ccccc1C(=O)O", "2-carbonochloridoylbenzoic acid"),
        ("N#CC(=O)c1ccccc1C(=O)O", "2-carbonocyanidoylbenzoic acid"),
        ("CN=C(Cl)c1ccccc1C(=O)O", "2-(N-methylcarbonochloridimidoyl)benzoic acid"),
        ("ClC(=O)CCC(=O)O", "4-chloro-4-oxobutanoic acid"),
        ("N=Cc1ccccc1C(=O)O", "2-methanimidoylbenzoic acid"),
        ("ON=Cc1ccccc1C(=O)O", "2-[(hydroxyimino)methyl]benzoic acid"),
        ("NN=C(C)c1ccccc1C(=O)O", "2-(ethanehydrazonoyl)benzoic acid"),
        ("OC(=NO)c1ccccc1C(=O)O", "2-(C,N-dihydroxycarbonimidoyl)benzoic acid"),
        ("CO/C(=N/c1ccccc1)c1ccccc1C(=O)O", "2-[(E)-C-methoxy-N-phenylcarbonimidoyl]benzoic acid"),
        ("SC(=S)c1ccccc1C(=O)O", "2-(dithiocarboxy)benzoic acid"),
        ("COP(=[Se])(OC)Oc1ccccc1C(=O)O", "2-[(dimethoxyphosphoroselenoyl)oxy]benzoic acid"),
        // 環の両側のアシル基でつなぐ倍数命名 (P-65.1.7.4.2, P-65.3.2.3)
        ("OC(=O)c1ccc(cc1)C(=O)c1ccccc1C(=O)c1ccc(cc1)C(=O)O", "4,4'-(benzene-1,2-dicarbonyl)dibenzoic acid"),
        ("OC(=O)CNC(=O)c1cccc(n1)C(=O)NCC(=O)O", "2,2'-[pyridine-2,6-dicarbonylbis(azanediyl)]diacetic acid"),
        ("OC(=O)CNC(=O)c1cc(cc(c1)C(=O)NCC(=O)O)C(=O)NCC(=O)O", "2,2',2''-[benzene-1,3,5-tricarbonyltris(azanediyl)]triacetic acid"),
        ("OC(=O)CNC(=O)c1ccc(cc1)-c1ccc(cc1)C(=O)NCC(=O)O", "2,2'-[[1,1'-biphenyl]-4,4'-dicarbonylbis(azanediyl)]diacetic acid"),
        ("OC(=O)c1ccc(cc1)NS(=O)(=O)c1ccc(cc1)S(=O)(=O)Nc1ccc(cc1)C(=O)O", "4,4'-[benzene-1,4-disulfonylbis(azanediyl)]dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)NC(=S)c1ccc(cc1)C(=S)Nc1ccc(cc1)C(=O)O", "4,4'-[benzene-1,4-dicarbothioylbis(azanediyl)]dibenzoic acid"),
        // つなぐ基の番号は外側の端から (P-15.3.1.2.2.4)
        ("OC(=O)c1ccc(cc1)CC(Cl)OC(Cl)Cc1ccc(cc1)C(=O)O", "4,4'-[oxybis(2-chloroethane-2,1-diyl)]dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)CC=COC=CCc1ccc(cc1)C(=O)O", "4,4'-[oxydi(prop-2-ene-3,1-diyl)]dibenzoic acid"),
        // 硫黄・リンのイミド酸とチオ酸のアシル基 (P-65.3.2.2.2, P-66.4.1.3, P-67.1.4.1)
        ("CS(=N)c1ccccc1C(=O)O", "2-(methanesulfinimidoyl)benzoic acid"),
        ("CS(=O)(=S)c1ccccc1C(=O)O", "2-(methanesulfonothioyl)benzoic acid"),
        ("NS(=N)CCC(=O)O", "3-(S-aminosulfinimidoyl)propanoic acid"),
        ("COC(=O)c1ccc(c2ccccc12)S(=S)Oc1ccccc1", "methyl 4-(phenoxysulfinothioyl)naphthalene-1-carboxylate"),
        ("COP(=N)(OC)CC(=O)OC", "methyl (P,P-dimethoxyphosphinimidoyl)acetate"),
        ("CP(C)(=NC)c1ccccc1C(=O)O", "2-(N,P,P-trimethylphosphinimidoyl)benzoic acid"),
        ("NN=C(NN)c1cccc(c1)C(=O)O", "3-(hydrazinecarbohydrazonoyl)benzoic acid"),
        ("NC(=O)C(=O)Br", "oxamoyl bromide"),
        ("N#CC(=O)Cl", "carbonocyanidoyl chloride"),
        // 二核の酸とその誘導体 (P-65.5.3.2, P-67.2)
        ("OB(O)B(O)O", "hypodiboric acid"),
        ("OB(O)OB(O)O", "diboric acid"),
        ("COB(OC)B(OC)OC", "tetramethyl hypodiborate"),
        ("CCO[Si](OCC)(OCC)O[Si](OCC)(OCC)OCC", "hexaethyl disilicate"),
        ("CCO[Si](OCC)(OCC)O[Si](OC)(OC)OC", "1,1,1-triethoxy-3,3,3-trimethoxydisiloxane"),
        ("CCOP(OCC)OP(OCC)OCC", "tetraethyl diphosphite"),
        ("OS(=O)(=O)OS(=O)(=O)OS(=O)(=O)O", "trisulfuric acid"),
        ("CN(C)S(=O)(=O)OS(=O)(=O)N(C)C", "N1,N1,N3,N3-tetramethyldisulfuric diamide"),
        ("CNS(=O)(=O)NS(=O)(=O)NC", "N1,N3-dimethyl-2-imidodisulfuric diamide"),
        ("FS(=O)(=O)NS(F)(=O)=O", "2-imidodisulfuric difluoride"),
        ("O=C(Cl)OC(=O)Cl", "dicarbonic dichloride"),
        ("CN(C(=O)Cl)C(=O)Cl", "2-methyl-2-imidodicarbonic dichloride"),
        ("C[N+]#[C-]", "isocyanomethane"),
        // 陰イオンの接尾語 (P-72.2.2.2.2) と `azaniumyl` は `bis(…)`
        ("[Na+].[Na+].[O-]c1ccccc1[O-]", "disodium benzene-1,2-bis(olate)"),
        ("[O-]c1ccc(-c2ccc([O-])cc2)cc1", "[1,1'-biphenyl]-4,4'-bis(olate)"),
        ("[Te-]c1ccccc1.[Na+]", "sodium benzenetellurolate"),
        ("[NH3+]c1cc([NH3+])cc([NH3+])c1C(=O)[O-]", "2,4,6-tris(azaniumyl)benzoate"),
        // カルコゲン原子の鎖 (P-63.4.2.1, P-65.6.3.2.2, P-65.7.5, P-68.4)
        ("CSO", "methane-SO-thioperoxol"),
        ("CCOS", "ethane-OS-thioperoxol"),
        ("CC[Se]O", "ethane-SeO-selenoperoxol"),
        ("NCCSS", "2-aminoethane-1-dithioperoxol"),
        ("SSc1ccccc1SS", "benzene-1,2-bis(dithioperoxol)"),
        ("CSSO", "methyldisulfanol"),
        ("CC(=O)SS", "ethane(dithioperoxoic) acid"),
        ("CC(=O)SSC", "methyl ethane(dithioperoxoate)"),
        ("O=C(c1ccccc1)SSCCN", "2-aminoethyl benzenecarbo(dithioperoxoate)"),
        ("CC(=O)OSc1ccccc1", "OS-phenyl ethane(thioperoxoate)"),
        ("COSC(=O)c1ccccc1", "SO-methyl benzenecarbo(thioperoxoate)"),
        ("CSSC(=O)CCC(=O)SSC", "dimethyl butanebis(dithioperoxoate)"),
        ("CS(=O)(=O)SSC", "methyl methanesulfono(dithioperoxoate)"),
        ("CC(=S)SSC", "methyl ethane(dithioperoxo)thioate"),
        ("CN(C)C(=O)SSC", "methyl dimethylcarbamo(dithioperoxoate)"),
        ("CCOC(=O)SSC", "O-ethyl SS-methyl carbono(dithioperoxoate)"),
        ("CCOC(=S)SSC(=S)OCC", "O,O'-diethyl 2-dithioperoxy-1,3-dithiodicarbonate"),
        ("CC(=O)SSCCSSC(C)=O", "ethane-1,2-diyl bis[ethane(dithioperoxoate)]"),
        ("CN(C)C(=S)SSCCSSC(=S)N(C)C", "ethane-1,2-diyl bis[dimethylcarbamo(dithioperoxo)thioate]"),
        ("CC(=S)SCCSC(C)=S", "ethane-1,2-diyl di(ethanedithioate)"),
        ("CC(=O)SSSC(C)=O", "1,1'-trisulfanediyldi(ethan-1-one)"),
        ("CS(=O)(=O)SS(C)(=O)=O", "methanesulfonic thioanhydride"),
        ("CS(=O)(=O)S(C)(=O)=O", "1,2-dimethyl-1lambda6,2lambda6-disulfane-1,1,2,2-tetrone"),
        ("CS(=O)S(=O)(=O)CC", "1-ethyl-2-methyl-1lambda6,2lambda4-disulfane-1,1,2-trione"),
        // 縮合したグアニジン (P-66.4.1.2.2)
        ("NC(=N)NC(=N)N", "imidodicarbonimidic diamide"),
        ("CCN=C(N(c1ccccc1)c1ccccc1)NC(=N)N", "N'1-ethyl-N1,N1-diphenylimidodicarbonimidic diamide"),
        ("NC(=N)N(c1ccon1)C(=N)N", "2-(1,2-oxazol-3-yl)imidodicarbonimidic diamide"),
        // スズ・ゲルマニウム・鉛の接尾語 (P-68.2)
        ("CCCC[Sn](O)(CCCC)CCCC", "tributylstannanol"),
        ("O[SnH](C([Si](C)(C)C)[Si](C)(C)C)C([Si](C)(C)C)[Si](C)(C)C", "bis[bis(trimethylsilyl)methyl]stannanol"),
        ("C[Pb](C)(C)O", "trimethylplumbanol"),
        ("C[Sn](C)(C)N(CC)CC", "N,N-diethyl-1,1,1-trimethylstannanamine"),
        ("C[Ge](C)(N(C)C)N(C)C", "N,N,N',N',1,1-hexamethylgermanediamine"),
        ("C[Si](C)(C)N[Sn](C)(C)C", "1,1,1-trimethyl-N-(trimethylstannyl)silanamine"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 3 価のリンのチオエステルと過酸化リン酸 (P-67.1.2.3, P-67.1.3.2)。
#[test]
fn thioites_and_peroxophosphates() {
    for (s, n) in [
        ("CSP(OC)OC", "O,O,S-trimethyl phosphorothioite"),
        ("CSP(C)OC", "O,S-dimethyl methylphosphonothioite"),
        ("CCP(CC)Sc1ccccc1", "S-phenyl diethylphosphinothioite"),
        ("CN(C)P(OC)SC", "O,S-dimethyl N,N-dimethylphosphoramidothioite"),
        ("c1ccccc1P(OCCOP(c1ccccc1)c1ccccc1)c1ccccc1", "ethane-1,2-diyl bis(diphenylphosphinite)"),
        ("CP(C)Oc1cccc(OP(C)C)c1", "1,3-phenylene bis(dimethylphosphinite)"),
        ("CP(C)(=[Se])O", "dimethylphosphinoselenoic O-acid"),
        ("OP(=O)(O)OO", "phosphoroperoxoic acid"),
        ("c1ccccc1P(=O)(c1ccccc1)OO", "diphenylphosphinoperoxoic acid"),
        ("COOP(=O)(OC)OC", "O,O,OO-trimethyl phosphoroperoxoate"),
        ("CCOP(=O)(OCC)OOC(C)(C)C", "OO-tert-butyl O,O-diethyl phosphoroperoxoate"),
        ("CCOP(=O)(OCC)OO", "O,O-diethyl OO-hydrogen phosphoroperoxoate"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// ハロゲンの付いたチオ酸 (P-67.1.2.6) と、窒素が二重結合をもつリン酸アミド。
#[test]
fn halogenated_thio_acids_and_phosphinic_amide_imines() {
    for (s, n) in [
        ("OP(=S)(O)F", "phosphorofluoridothioic O,O-acid"),
        ("CP(=S)(O)F", "methylphosphonofluoridothioic O-acid"),
        ("COP(=S)(O)F", "O-methyl O-hydrogen phosphorofluoridothioate"),
        ("COP(=S)(SC)Cl", "O,S-dimethyl phosphorochloridodithioate"),
        ("CC(C)NP(=O)(SC)Cl", "S-methyl N-(propan-2-yl)phosphoramidochloridothioate"),
        ("CP(C)(=O)N=C(C)C", "P,P-dimethyl-N-(propan-2-ylidene)phosphinic amide"),
        ("COP(N=C(C)C)OC", "dimethyl N-(propan-2-ylidene)phosphoramidite"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 骨格の陰イオン・陽イオンは母体になる (P-72.7, P-73.2, P-74.1)。中性の特性基は接頭語。
#[test]
fn skeletal_ions_are_the_parent() {
    for (s, n) in [
        ("[CH2-]c1ccccc1", "phenylmethanide"),
        ("N#C[C-](C#N)C#N", "tricyanomethanide"),
        ("CC(=O)[CH-]C(C)=O", "2,4-dioxopentan-3-ide"),
        ("O=C1CCC(=O)[N-]1", "2,5-dioxopyrrolidin-1-ide"),
        ("[CH2-]CCO", "3-hydroxypropan-1-ide"),
        ("OC(=O)c1ccc([CH2-])cc1", "(4-carboxyphenyl)methanide"),
        ("[PH-]CC[SiH2-]", "(2-silanidylethyl)phosphanide"),
        ("c1ccccc1[P+](c1ccccc1)(c1ccccc1)[CH2-]", "(triphenylphosphaniumyl)methanide"),
        ("CC(=O)C(=[N+]=[N-])C", "3-diazobutan-2-one"),
        ("c1ccccc1[C+](c1ccccc1)c1ccccc1", "triphenylmethylium"),
        ("C[C+](C)c1cccc([C+](C)C)c1", "2,2'-(1,3-phenylene)di(propan-2-ylium)"),
        ("CC[O+](CC)CC.F[B-](F)(F)F", "triethyloxidanium tetrafluoroborate"),
        ("CC#[O+]", "ethylidyneoxidanium"),
        ("C[N-]C", "N-methylmethanaminide"),
        ("[NH-]CC[NH-].[Mg+2]", "magnesium ethane-1,2-bis(aminide)"),
        ("[Li+].CC(C)[N-]C(C)C", "lithium N-(propan-2-yl)propan-2-aminide"),
        ("[Li+].C[Si](C)(C)[N-][Si](C)(C)C", "lithium bis(trimethylsilyl)azanide"),
        ("CC(=O)[N-]c1ccccc1", "acetyl(phenyl)azanide"),
        ("[O-][N+](=O)[N-]c1ccccc1", "nitro(phenyl)azanide"),
        ("CCC(C)=[N-]", "butan-2-iminide"),
        ("[K+].[N-]=C=O", "potassium isocyanate"),
        ("NC(=N)Sc1ccccc1SC(N)=N.Br.Br", "1,2-phenylene di(carbamimidothioate) dihydrobromide"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// アミドラゾンとヒドラジジン (P-66.4.2, P-66.4.3)
#[test]
fn hydrazonamides_and_imidohydrazides() {
    for (s, n) in [
        ("CC(N)=NN", "ethanehydrazonamide"),
        ("CC(=N)NN", "ethanimidohydrazide"),
        ("CC(=NN)NN", "ethanehydrazonohydrazide"),
        ("NC(=NNC)c1ccccc1", "N'-methylbenzenecarbohydrazonamide"),
        ("CCN=C(c1ccccc1)N(C)Nc1ccccc1", "N''-ethyl-N-methyl-N'-phenylbenzenecarboximidohydrazide"),
        ("CN(C)C=NN=C(C)C", "N,N-dimethyl-N'-(propan-2-ylidene)methanehydrazonamide"),
        ("NC(=NNC)c1ccc(cc1)C(N)=NNC", "N'1,N'4-dimethylbenzene-1,4-dicarbohydrazonamide"),
        ("NC(N)=NN=Cc1ccccc1", "N''-benzylidenecarbonohydrazonic diamide"),
        ("NNC(=N)NN", "hydrazinecarboximidohydrazide"),
        ("NNC(=NN)NN", "hydrazinecarbohydrazonohydrazide"),
        ("NC(=NN)N1CCCCC1", "piperidine-1-carbohydrazonamide"),
        ("CC(=N)NNC(C)=O", "N'-ethanimidoylacetohydrazide"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// アミド・ヒドラジドの名前から作る接頭語 (P-66.1.1.4.3, P-66.1.4.4, P-66.3.2.3, P-66.4.1.3.5, P-66.4.2.3.4)
#[test]
fn amide_and_hydrazide_prefixes() {
    for (s, n) in [
        ("OC(=O)c1ccc(cc1)NNC(C)=O", "4-acetohydrazidobenzoic acid"),
        ("OS(=O)(=O)c1ccc(cc1)NN(CC)C(C)=O", "4-(N-ethylacetohydrazido)benzene-1-sulfonic acid"),
        ("OC(=O)c1ccc(cc1)N(C)NC(C)=O", "4-(N'-methylacetohydrazido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)NNC(=O)c1ccncc1", "4-(pyridine-4-carbohydrazido)benzoic acid"),
        ("OC(=O)CNNC(=O)NN", "(hydrazinecarbohydrazido)acetic acid"),
        ("CCOC(=O)CCNNC(=O)N=N", "ethyl 3-(diazenecarbohydrazido)propanoate"),
        ("OC(=O)c1ccc(cc1)NNS(=O)(=O)c1ccccc1", "4-(benzenesulfonohydrazido)benzoic acid"),
        ("NC(=O)c1ccc(cc1)NC(C)=S", "4-(ethanethioamido)benzamide"),
        ("OC(=O)c1ccc(cc1)NC(C)=N", "4-ethanimidamidobenzoic acid"),
        ("OC(=O)c1ccc(cc1)NNC(=N)c1ccccc1", "4-(benzenecarboximidohydrazido)benzoic acid"),
        ("OC(=O)CCNC(=NN)C", "3-(ethanehydrazonamido)propanoic acid"),
        ("OC(=O)c1ccccc1NS(=N)(=N)CC", "2-(ethanesulfonodiimidamido)benzoic acid"),
        ("OC(=O)CN(C1CC1)S(=O)(=O)C", "(N-cyclopropylmethanesulfonamido)acetic acid"),
        ("OC(=O)CN(c1ccccc1)S(=O)(=O)c1ccc(Cl)cc1", "(4-chloro-N-phenylbenzene-1-sulfonamido)acetic acid"),
        // N(COR)(SO2R): カルボン酸のアミドが先
        ("OC(=O)CN(C(=O)C)S(=O)(=O)C", "[N-(methanesulfonyl)acetamido]acetic acid"),
        // P-68.3.1.2.4, P-66.4.1.2.1.3
        ("OC(=O)CCNNC(=O)N", "3-(2-carbamoylhydrazin-1-yl)propanoic acid"),
        ("OC(=O)c1ccc(cc1)NC(N)=N", "4-(carbamimidoylamino)benzoic acid"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 硝酸・亜硝酸のアミド (P-67.1.2.6.3, P-67.1.4.3.2)
#[test]
fn nitramides_and_nitrous_amides() {
    for (s, n) in [
        ("CCCN(CCC)N=O", "dipropylnitrous amide"),
        ("CCCCN(CC)N=O", "butyl(ethyl)nitrous amide"),
        ("ClCN(C)[N+](=O)[O-]", "(chloromethyl)(methyl)nitramide"),
        ("CN([N+](=O)[O-])[N+](=O)[O-]", "methyl(nitro)nitramide"),
        ("CC(=O)CCN(C)N=O", "methyl(3-oxobutyl)nitrous amide"),
        ("CC(C)=N[N+](=O)[O-]", "(propan-2-ylidene)nitramide"),
        ("CN(CCN(C)[N+](=O)[O-])[N+](=O)[O-]", "N,N'-(ethane-1,2-diyl)bis(N-methylnitramide)"),
        ("O=NNCCNN=O", "N,N'-(ethane-1,2-diyl)di(nitrous amide)"),
        ("CC(=O)NCN([N+](=O)[O-])CN([N+](=O)[O-])CNC(=O)C=C", "N-[({[(acetamidomethyl)nitramido]methyl}nitramido)methyl]prop-2-enamide"),
        ("OC(=O)c1ccc(cc1)N[N+](=O)[O-]", "4-nitramidobenzoic acid"),
        ("OC(=O)c1ccc(cc1)NN=O", "4-(nitrosoamino)benzoic acid"),
        // 炭素の酸・炭酸のアミドが先、環の N は環
        ("CC(=O)N(C)N=O", "N-methyl-N-nitrosoacetamide"),
        ("NC(=O)N(C)N=O", "N-methyl-N-nitrosourea"),
        ("O=NN1CCCCC1", "1-nitrosopiperidine"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 3 つ以上の窒素の鎖 (P-58.3.2, P-68.3.1.4.1)
#[test]
fn nitrogen_chains() {
    for (s, n) in [
        ("OC(=O)c1ccc(cc1)NNN", "4-(triazan-1-yl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)NN=NN", "4-(tetraaz-2-en-1-yl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N=NN=Nc1ccccc1", "4-(4-phenyltetraaza-1,3-dien-1-yl)benzoic acid"),
        ("OCCN(NC)NC", "2-(1,3-dimethyltriazan-2-yl)ethan-1-ol"),
        ("NNNNC(=O)O", "tetraazane-1-carboxylic acid"),
        ("CNN(C(=O)O)NC", "1,3-dimethyltriazane-2-carboxylic acid"),
        ("CN(C)N=NC(=O)N", "3,3-dimethyltriaz-1-ene-1-carboxamide"),
        ("O=C(c1ccccc1)NNNN", "N-(triazan-1-yl)benzamide"),
        ("O=C(c1ccccc1)NNNNC(=O)c1ccccc1", "N,N'-(hydrazine-1,2-diyl)dibenzamide"),
        ("CC(=O)NNN", "N-hydrazinylacetamide"),
        ("CS(=O)(=O)NNN", "N-hydrazinylmethanesulfonamide"),
        ("CC(=O)NNC", "N'-methylacetohydrazide"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

#[test]
fn tellurium_arsoryl_and_sulfur_hydrazonamides() {
    for (s, n) in [
        ("CC(=O)[Te]CC", "Te-ethyl ethanetelluroate"),
        ("c1ccccc1C(=O)[Te]C", "Te-methyl benzenecarbotelluroate"),
        ("CCOC(=O)[Te]c1ccccc1", "O-ethyl Te-phenyl carbonotelluroate"),
        ("CN(C)C(=O)[Te]C", "Te-methyl dimethylcarbamotelluroate"),
        ("CC(=[Te])OC", "O-methyl ethanetelluroate"),
        ("c1ccccc1C(=[Te])N(C)C", "N,N-dimethylbenzenecarbotelluroamide"),
        ("NC(=[Te])N", "tellurourea"),
        ("CC(C)=[Te]", "propane-2-tellone"),
        ("CC(=O)[Se]C(=O)c1ccccc1", "acetic benzoic selenoanhydride"),
        ("CC(=O)[Te][Te]C(C)=O", "acetic ditelluroperoxyanhydride"),
        ("OC(=O)c1ccc(cc1)[As](=O)(O)c1ccc(cc1)C(=O)O", "4,4'-(hydroxyarsoryl)dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)[As](=O)(C)C", "4-(dimethylarsoryl)benzoic acid"),
        ("c1ccccc1[N+]([O-])=Nc1c(Cl)cccc1", "1-(2-chlorophenyl)-2-phenyldiazene 2-oxide"),
        ("c1ccccc1S(=NN)N", "benzenesulfinohydrazonamide"),
        ("CS(=O)(=NN)N", "methanesulfonohydrazonamide"),
        ("CS(=O)(=NC)NN", "N''-methylmethanesulfonimidohydrazide"),
        ("CS(=NN)(=O)NN", "methanesulfonohydrazonohydrazide"),
        ("CS(=NC)N(C)C", "N,N,N'-trimethylmethanesulfinimidamide"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

#[test]
fn noncarbon_anhydrides() {
    for (s, n) in [
        ("CP(=O)(C)OP(=O)(C)C", "dimethylphosphinic anhydride"),
        ("C[As](=O)(C)OC(C)=O", "acetic dimethylarsinic anhydride"),
        ("CB(C)OC(C)=O", "acetic dimethylborinic anhydride"),
        ("CP(C)OC(C)=O", "acetic dimethylphosphinous anhydride"),
        ("CS(=O)OS(C)=O", "methanesulfinic anhydride"),
        ("CP(=O)(C)OS(C)(=O)=O", "dimethylphosphinic methanesulfonic anhydride"),
        ("CP(=O)(C)OC(=O)CCC(=O)O", "4-[(dimethylphosphoryl)oxy]-4-oxobutanoic acid"),
        ("N#CP(=O)(C#N)OP(=O)(C#N)C#N", "dicyanophosphoryl phosphorodicyanidate"),
        ("CB(C)OB(C)C", "tetramethyldiboroxane"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

#[test]
fn selenium_acid_derivatives() {
    for (s, n) in [
        ("CC(=NC)[Se]C", "methyl N-methylethanimidoselenoate"),
        ("NC(=N)[Se]C", "methyl carbamimidoselenoate"),
        ("NC(=N)[Se]Cc1ccc(cc1)C[Se]C(=N)N", "1,4-phenylenebis(methylene) di(carbamimidoselenoate)"),
        ("CC(=S)[Se]C", "Se-methyl ethaneselenothioate"),
        ("CC(=[Se])SC", "S-methyl ethaneselenothioate"),
        ("CC(=[Se])[Se]C", "methyl ethanediselenoate"),
        ("CC(=[Se])NN", "ethaneselenohydrazide"),
        ("CC(=[Se])Cl", "ethaneselenoyl chloride"),
        ("CN(C)C(=[Se])Cl", "dimethylcarbamoselenoyl chloride"),
        ("OC(=O)c1ccc(cc1)C(=[Se])N", "4-carbamoselenoylbenzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=[Se])C", "4-(ethaneselenoyl)benzoic acid"),
        ("CC(=S)[Te]C", "1-(methyltellanyl)ethane-1-thione"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 二つ以上の無水物 (P-65.7.6)
#[test]
fn polyanhydrides() {
    for (s, n) in [
        ("CC(=O)OC(=O)CCC(=O)OC(C)=O", "diacetic butanedioic dianhydride"),
        ("CC(=O)OC(=O)CCC(=O)OC(=O)CC", "acetic butanedioic propanoic dianhydride"),
        ("CC(=O)OC(=O)CC(C)C(=O)OC(C)=O", "diacetic 2-methylbutanedioic dianhydride"),
        ("ClCC(=O)OC(=O)CCC(=O)OC(=O)CCl", "bis(chloroacetic) butanedioic dianhydride"),
        ("CC=CC(=O)OC(=O)CC(=O)OC(=O)C=CC", "di(but-2-enoic) propanedioic dianhydride"),
        ("CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC", "acetic butanedioic 4-oxo-4-(propanoyloxy)butanoic dianhydride"),
        ("CC(=O)OC(=O)c1cc(C(=O)OC(C)=O)cc(c1)C(=O)OC(C)=O", "triacetic benzene-1,3,5-tricarboxylic trianhydride"),
        // 環状
        ("O=C1CCC(=O)O1", "oxolane-2,5-dione"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 縮合環の内部の原子の番号 (P-25.3.3)
#[test]
fn interior_locants() {
    for (s, n) in [
        ("C1CCC2CCCC3CCCC1C23C", "3a1-methyldodecahydro-1H-phenalene"),
        ("C[N+]12C3CCCC1CCCC2CCC3", "10-methyldodecahydropyrido[2,1,6-de]quinolizin-10-ium"),
        ("C1=CC=C2C=CC3=CC=CC4=CC=C1C2C34", "3a1,5a1-dihydropyrene"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 縮合の成分の順位と順 (P-25.2.2.4 (i), P-25.3.4.2.3)
#[test]
fn fused_component_order() {
    for (s, n) in [
        ("O1SNC2=C1ONS2", "3H,5H-[1,3,2]oxathiazolo[4,5-d][1,2,3]oxathiazole"),
        ("N12C(=C3C(C=C1)=CNO3)OC=C2", "2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]pyridine"),
        ("N1=C2C(=CC3=C1C=C1C=C4C=CC=C4C=C31)C1=CC=C3C=CC=C3C1=C2", "as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine"),
    ] {
        assert_eq!(smiles_to_iupac(s).unwrap(), n);
    }
}

/// 二つの hydro の炭素の陰イオン、陽イオン (前は von Baeyer 名になった)
#[test]
fn hydro_pair_ions() {
    for (smi, want) in [
        ("[CH-]1C=C[CH-]c2ccccc12", "1,4-dihydronaphthalene-1,4-diide"),
        ("[CH-]1c2ccccc2[CH-]c2ccccc12", "9,10-dihydroanthracene-9,10-diide"),
        ("[CH-]1C=CC2=C1C=C[CH-]2", "1,4-dihydropentalene-1,4-diide"),
        ("[C-]1=CC=[C-]c2ccccc12", "naphthalene-1,4-diide"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 立体だけが違う二つの置換基を持つ中心と、意味のない `@` の隣の中心
#[test]
fn centres_between_enantiomeric_groups() {
    for (smi, want) in [
        ("CC[C@@H](C)[P@](c1ccccc1)[C@@H](C)CC", "(r)-[(2R)-butan-2-yl][(2S)-butan-2-yl](phenyl)phosphane"),
        ("CC[C@@H](C)[Si@](F)(c1ccccc1)[C@@H](C)CC", "(s)-[(2R)-butan-2-yl][(2S)-butan-2-yl](fluoro)(phenyl)silane"),
        ("CC[C@@H](C)[P@](c1ccccc1)[C@H](C)CC", "di[(2R)-butan-2-yl](phenyl)phosphane"),
        ("CO[C@@H]1CC[C@@H]([C@](Cl)(C)[C@@H]2CC[C@@H](OC)CC2)CC1", "(1r,1'r,4r,4'r)-1,1'-(1-chloroethane-1,1-diyl)bis(4-methoxycyclohexane)"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 縮合した 8 員環の E/Z (前は `(2Z,4Z,6Z)-bicyclo[6.4.0]dodeca-1(12),2,4,6,8,10-hexaene` になった)
#[test]
fn medium_ring_double_bonds() {
    for (smi, want) in [
        ("C1=C\\C=C/c2ccccc2\\C=C/1", "(5Z,7Z,9Z)-benzo[8]annulene"),
        ("OC(=O)C1=C/C=C\\c2ccccc2/C=C\\1", "(5Z,7E,9Z)-benzo[8]annulene-7-carboxylic acid"),
        ("c1ccc2C=CC=CC=Cc2c1", "benzo[8]annulene"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 単環どうしの縮合では文字を書かない (P-25.3.8.1)
#[test]
fn cycloalka_annulenes() {
    for (smi, want) in [
        ("C1CC2CCCCCCC2C1", "decahydro-1H-cyclopenta[8]annulene"),
        ("C1CC2CCCCCCCCCC2C1", "tetradecahydrocyclopenta[11]annulene"),
        ("C1CCCC2CCCCCC2C1", "dodecahydroheptalene"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// Ga, In, Tl は Al と同じ母体水素化物 (P-68.1)、遷移金属の水素は `hydrido`
#[test]
fn group_13_and_metal_hydrides() {
    for (smi, want) in [
        ("C[Ga](C)C", "trimethylgallane"),
        ("C[In](C)c1ccc(cc1)C(=O)O", "4-(dimethylindiganyl)benzoic acid"),
        ("CC(=O)O[Tl](C)C", "dimethylthallanyl acetate"),
        ("C1C[InH]C1", "indigetane"),
        ("Cl[RuH+2]", "chloro(hydrido)ruthenium(2+)"),
        ("c1ccccc1[PdH]", "hydrido(phenyl)palladium"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-25.2.1 表 2.9: 窒素をリン・ヒ素に替えた環の優先名
#[test]
fn phosphorus_and_arsenic_rings() {
    for (smi, want) in [
        ("c1ccc2[pH]ccc2c1", "1H-phosphindole"),
        ("P1c2ccccc2c2ccccc12", "5H-benzo[b]phosphindole"),
        ("[AsH]1c2ccccc2c2ccccc12", "5H-benzo[b]arsindole"),
        ("c1ccc2pcccc2c1", "phosphinoline"),
        ("c1ccc2cpccc2c1", "isophosphinoline"),
        ("C1c2ccccc2Pc2ccccc12", "5,10-dihydroacridophosphine"),
        ("c1ccc2c(c1)c[as]c1ccccc12", "arsanthridine"),
        ("P1c2ccccc2Pc2ccccc12", "5,10-dihydrophosphanthrene"),
        ("N1c2ccccc2Pc2ccccc12", "5,10-dihydrophenazaphosphinine"),
        ("c1ccc2c(c1)[pH]c1ncccc12", "9H-phosphindolo[2,3-b]pyridine"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-21.2.2, P-31.1.4.2: P, As, Sb, Bi の鎖と 2 原子の二重結合も母体
#[test]
fn group_15_chains() {
    for (smi, want) in [
        ("c1ccccc1P(c1ccccc1)P(c1ccccc1)c1ccccc1", "tetraphenyldiphosphane"),
        ("CPPN=O", "1-methyl-2-nitrosodiphosphane"),
        ("CP(C)PP(C)C", "1,1,3,3-tetramethyltriphosphane"),
        ("C[As](C)[As](C)C", "tetramethyldiarsane"),
        ("CP(C)P(C)C#N", "1,2,2-trimethyldiphosphane-1-carbonitrile"),
        ("C[Si](C)=[Si](C)C", "tetramethyldisilene"),
        ("C[Ge](C)(C)[Ge](C)(C)[Ge](C)(C)C", "octamethyltrigermane"),
        ("C[Ge](/c1ccccc1)=[Ge](/C)c1ccccc1", "(E)-1,2-dimethyl-1,2-diphenyldigermene"),
        ("Oc1ccc(cc1N)[As]=[As]c1ccc(O)c(N)c1", "4,4'-diarsenediylbis(2-aminophenol)"),
        ("Oc1ccc(cc1)[As]=[As]c1ccccc1", "4-(phenyldiarsenyl)phenol"),
        ("OCCP(C)P(C)CCO", "2,2'-(1,2-dimethyldiphosphane-1,2-diyl)di(ethan-1-ol)"),
        ("Oc1ccc(cc1)[Te][Te]c1ccc(O)cc1", "4,4'-ditellanediyldiphenol"),
        // 亜ホスフィン酸の P は鎖にしない
        ("CP(C)P(C)(C)=O", "(dimethylphosphoryl)di(methyl)phosphane"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-73.6, P-74.1.3: 陽イオンの N で付く基は aminium の名前に `yl` を付ける
#[test]
fn aminiumyl_prefixes() {
    for (smi, want) in [
        ("C[N+](C)(C)CC(=O)[O-]", "(N,N-dimethylmethanaminiumyl)acetate"),
        ("C[N+](C)(CCC(=O)[O-])c1ccccc1", "3-(N,N-dimethylbenzenaminiumyl)propanoate"),
        ("C[N+](C)(CC(=O)[O-])[C@H](C)c1ccccc1", "[(1R)-N,N-dimethyl-1-phenylethan-1-aminiumyl]acetate"),
        ("C[N+](C)=C1CCC(CC1)C(=O)[O-]", "4-(N-methylmethanaminiumylidene)cyclohexane-1-carboxylate"),
        // 炭素の付かない N や、二重結合の N は azaniumyl のまま
        ("CC([NH3+])C(=O)[O-]", "2-azaniumylpropanoate"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-72.2.2.1.1, P-73.2.2.1.2: 環の陰イオン・陽イオンの付加水素と指示水素
#[test]
fn added_hydrogen_of_ring_ions() {
    for (smi, want) in [
        ("O=C1[N-]C(=O)c2ccccc12", "1,3-dioxo-1,3-dihydro-2H-isoindol-2-ide"),
        ("O=c1cc[n-]c(=O)[nH]1", "2,4-dioxo-3,4-dihydropyrimidin-1(2H)-ide"),
        ("C1=CC=C[C+]2C=CC=CC12", "naphthalen-4a(8aH)-ylium"),
        ("C1=C[CH-]c2ccccc2[CH-]1", "1,4-dihydronaphthalene-1,4-diide"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-51.4.1.3, P-65.6.3.3.4.3: 骨格置換命名の鎖はエステルやアミドの C=O を通る。α-アミノ酸の残基は通らない
#[test]
fn replacement_chains_through_carbonyls() {
    for (smi, want) in [
        ("COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC", "dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate"),
        ("OC(=O)CCOCCOCCOCCNC(=O)OC(C)(C)C", "2,2-dimethyl-4-oxo-3,8,11,14-tetraoxa-5-azaheptadecan-17-oic acid"),
        ("OC(=O)CCOCCOCCOCCS(=O)(=O)CCO", "1-hydroxy-3,3-dioxo-6,9,12-trioxa-3lambda6-thiapentadecan-15-oic acid"),
        ("C[SH2]CCSCCSCCSC", "2lambda4,5,8,11-tetrathiadodecane"),
        ("OC(=O)CCOCCOCCOCCNC(=O)C(N)Cc1ccccc1", "3-(2-{2-[2-(2-amino-3-phenylpropanamido)ethoxy]ethoxy}ethoxy)propanoic acid"),
        ("NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)O", "(2-{2-[2-(2-aminoacetamido)acetamido]acetamido}acetamido)acetic acid"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-73.6, P-74.1.1, P-74.2.1.3: 電荷のあるヒドラジンは N-N の鎖を切らない
#[test]
fn charged_hydrazines() {
    for (smi, want) in [
        ("C[N+](C)(C)NCCC(=O)[O-]", "3-(2,2,2-trimethylhydrazin-2-ium-1-yl)propanoate"),
        ("CN[N+](C)(C)CC(=O)[O-]", "(1,1,2-trimethylhydrazin-1-ium-1-yl)acetate"),
        ("C[N-][N+](C)(C)C", "1,2,2,2-tetramethylhydrazin-2-ium-1-ide"),
        ("C[N-][N+](C)=C", "1,2-dimethyl-2-methylidenehydrazin-2-ium-1-ide"),
        ("OC(=O)c1ccc(cc1)N[N+](=O)[O-]", "4-nitramidobenzoic acid"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// P-65.3.1.2, P-65.2.1.2, P-65.5.3.3: ペルオキシ酸とシアン酸ハロゲン化物
#[test]
fn peroxy_sulfonic_carbamic_and_cyanic_halides() {
    for (smi, want) in [
        ("CS(=O)(=O)OO", "methanesulfonoperoxoic acid"),
        ("CS(=O)(=O)OOC", "methyl methanesulfonoperoxoate"),
        ("NC(=O)OO", "carbamoperoxoic acid"),
        ("CCN(CC)C(=O)OOC(C)(C)C", "tert-butyl diethylcarbamoperoxoate"),
        ("P(S)(c1ccccc1)c1ccccc1", "diphenylphosphinothious acid"),
        ("[Na+].P([S-])(c1ccccc1)c1ccccc1", "sodium diphenylphosphinothioite"),
        ("CC(=O)CCOBr(=O)=O", "3-oxobutyl bromate"),
        ("O=Cl(=O)(=O)OCCOCl(=O)(=O)=O", "ethane-1,2-diyl diperchlorate"),
        ("N#CBr", "carbononitridic bromide"),
        ("[11C](#N)Br", "(11C)carbononitridic bromide"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 向きを示すだけの明示の H (RDKit の `[H]/N=C(/C)N`)
#[test]
fn imine_hydrogen_marks() {
    for (smi, want) in [
        ("[H]/N=C(/C)c1ccccc1", "(1Z)-1-phenylethan-1-imine"),
        ("[H]/C(C)=C/C", "(2Z)-but-2-ene"),
        ("[H]/N=N/[H]", "(E)-diazene"),
        ("N=C(C)c1ccccc1", "1-phenylethan-1-imine"),
        ("[H][H]", "molecular hydrogen"),
        ("[O-][Cl+3](O)([O-])[O-].O", "perchloric acid; water"),
        ("[O-][I+2]([O-])O", "iodic acid"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 電荷を分けて書いたスルホキシド・ホスフィンオキシド (ChEMBL の書き方)
#[test]
fn charge_separated_oxides() {
    for (smi, want) in [
        ("C[S+](C)[O-]", "(methanesulfinyl)methane"),
        ("C[S@+]([O-])c1ccccc1", "(S)-(methanesulfinyl)benzene"),
        ("[O-][S@@+](C)c1ccccc1", "(S)-(methanesulfinyl)benzene"),
        ("C[S+2]([O-])([O-])C", "(methanesulfonyl)methane"),
        ("CC[P@+]([O-])(C)c1ccccc1", "(R)-ethyl(methyl)(phenyl)-lambda5-phosphanone"),
        // 環を閉じる S では `@` の読み方が変わる
        ("[O-][S@+]1OC(c2ccccc2)(c2ccccc2)c2ccccc21", "(1R)-3,3-diphenyl-2,1lambda4-benzoxathiol-1(3H)-one"),
        ("CCO[PH+](C)[O-]", "ethyl methylphosphinate"),
        ("[CH3:1][S+:2](-[O-:3])-[CH3:4]", "(methanesulfinyl)methane"),
        ("[O-]-[S+](-C)-C", "(methanesulfinyl)methane"),
        ("C[S+](C)CC([O-])=O", "(dimethylsulfaniumyl)acetate"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want);
    }
}

/// 5 価で書いた N と、電荷の位置が違うアジド・ジアゾ化合物
#[test]
fn nitrogen_spellings() {
    for (smi, same) in [
        ("CN(=O)=O", "C[N+](=O)[O-]"),
        ("O=N(=O)c1ccccc1", "O=[N+]([O-])c1ccccc1"),
        ("CC(ON(=O)=O)C[N](=O)=O", "CC(O[N+](=O)[O-])C[N+](=O)[O-]"),
        ("CN=N#N", "CN=[N+]=[N-]"),
        ("N#N=NCc1ccccc1", "[N-]=[N+]=NCc1ccccc1"),
        ("c1ccn(=O)cc1", "c1cc[n+]([O-])cc1"),
        ("O=n1ccccc1", "[O-][n+]1ccccc1"),
        ("CC=N(=O)C", "CC=[N+](C)[O-]"),
        ("CN(C)(C)=O", "C[N+](C)(C)[O-]"),
        ("C=N#N", "C=[N+]=[N-]"),
        ("Cc1cn(=O)c(C)cn1=O", "Cc1c[n+]([O-])c(C)c[n+]1[O-]"),
        ("CC[N@]1(=O)C[C@@H](C)O1", "CC[N@+]1([O-])C[C@@H](C)O1"),
        ("C[N-][N+]#N", "CN=[N+]=[N-]"),
        ("N#[N+][N-]c1ccccc1", "[N-]=[N+]=Nc1ccccc1"),
        ("[N-]([N+]#N)c1ccccc1", "[N-]=[N+]=Nc1ccccc1"),
        ("CC(=O)[CH-][N+]#N", "CC(=O)C=[N+]=[N-]"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), smiles_to_iupac(same).unwrap(), "{smi}");
        assert_eq!(struct2name::smiles_to_iupac_annotated(smi).unwrap().name, smiles_to_iupac(same).unwrap(), "{smi}");
    }
    // ジアゾニウム塩はそのまま
    assert_eq!(smiles_to_iupac("c1ccccc1[N+]#N").unwrap(), "benzenediazonium");
    assert!(smiles_to_iupac("CC#NC").is_err());
}

/// 共有結合で書いた塩
#[test]
fn metal_hydride_annotations_stay_on_input_atoms() {
    for smi in ["[NaH].CCO", "CCO.[H][Na]", "CCO.[CaH2]"] {
        let a = struct2name::smiles_to_iupac_annotated(smi).unwrap();
        let metal = if smi.starts_with("[Na") { 0 } else { 3 };
        assert_eq!((a.atom_count, a.atom_locants.len()), (4, 4), "{smi}");
        let h = a.annotations.iter().find(|x| a.text(x).contains("hydride")).unwrap();
        assert_eq!(h.atoms, [metal], "{smi}");
    }
    let a = struct2name::annotate_name("sodium hydride", "[NaH]").unwrap();
    assert_eq!((a.atom_count, a.annotations.len()), (1, 2));
}

/// P-72.2.2.2.2: 過酸化物・多硫化物の陰イオン。
#[test]
fn peroxide_and_polysulfide_anions() {
    for (smi, want) in [
        ("CO[O-]", "methaneperoxolate"),
        ("[K+].CC(C)(C)O[O-]", "potassium 2-methylpropane-2-peroxolate"),
        ("[O-]OCCO[O-]", "ethane-1,2-bis(peroxolate)"),
        ("CCS[O-]", "ethane(SO-thioperoxolate)"),
        ("[S-]Sc1ccc(S[S-])cc1", "benzene-1,4-bis(dithioperoxolate)"),
        ("[Na+].O[O-]", "sodium hydroperoxide"),
        ("[K+].[O-][O]", "potassium superoxide"),
        ("[Na+].S[S-]", "sodium disulfanide"),
        ("[Ca+2].S[S-].S[S-]", "calcium bis(disulfanide)"),
        ("[Na+].[Na+].[S-]SS[S-]", "disodium tetrasulfanediide"),
        ("[Fe+3].F[P-](F)(F)(F)(F)F.F[P-](F)(F)(F)(F)F.F[P-](F)(F)(F)(F)F", "iron(3+) tris(hexafluorophosphate)"),
    ] {
        assert_eq!(struct2name::smiles_to_iupac(smi).as_deref(), Ok(want), "{smi}");
    }
}

/// 電荷を分けて書いたハロゲンのオキソ酸は、どの原子から書いても同じ名前。
#[test]
fn charge_separated_halogen_oxoacids() {
    for (smi, want) in [
        ("[Cl+3]([O-])([O-])([O-])[O-].[Na+]", "sodium perchlorate"),
        ("[O-][Cl+3]([O-])([O-])[O-].[Na+]", "sodium perchlorate"),
        ("[Cl+3]([O-])(O)([O-])[O-]", "perchloric acid"),
        ("[Cl+2](O)([O-])[O-]", "chloric acid"),
        ("[I+2]([O-])([O-])[O-].[K+]", "potassium iodate"),
        ("[O-][Cl+][O-].[Na+]", "sodium chlorite"),
    ] {
        assert_eq!(struct2name::smiles_to_iupac(smi).as_deref(), Ok(want), "{smi}");
    }
}

#[test]
fn salts_stay_together_in_mixtures() {
    for (smi, want) in [
        ("CCO.[Na+].[Cl-]", "sodium chloride; ethanol"),
        ("CCO.CCO.[Ca+2].[H-].[H-]", "calcium dihydride; ethanol; ethanol"),
        ("CCO.[K+].[I-].CC#N.O", "potassium iodide; acetonitrile; ethanol; water"),
        ("CC[NH3+].[Cl-].CCO", "ethanaminium chloride; ethanol"),
        ("[Na+].[Cl-].O", "sodium chloride hydrate"),
        // 相手のイオンがなければ塩の語にしない
        ("CCO.[Na+]", "sodium(1+); ethanol"),
        ("CC(=O)[O-].O", "acetate hydrate"),
        ("CCO.[Ca+2].O.O", "calcium(2+); ethanol; dihydrate"),
    ] {
        assert_eq!(struct2name::smiles_to_iupac(smi).as_deref(), Ok(want), "{smi}");
    }
}

#[test]
fn covalently_drawn_salts() {
    for (smi, want) in [
        ("[NaH]", "sodium hydride"),
        ("[H][Na]", "sodium hydride"),
        ("[CaH2]", "calcium dihydride"),
        ("CC(=O)O[Na]", "sodium acetate"),
        ("CC(O[Na])=O", "sodium acetate"),
        ("[Na]OC(C)=O", "sodium acetate"),
        ("[Na]-O-C(C)=O", "sodium acetate"),
        ("[Na]Cl", "sodium chloride"),
        ("O[Na]", "sodium hydroxide"),
        ("[Na]O[Na]", "disodium oxide"),
        ("[K]OC(=O)O[K]", "dipotassium carbonate"),
        ("CC(C)(C)O[K]", "potassium tert-butoxide"),
        ("CC(=O)O[Ca]OC(C)=O", "calcium diacetate"),
        ("Cl[Mg]Cl", "magnesium dichloride"),
        ("N#C[Na]", "sodium cyanide"),
        ("CCS[Na]", "sodium ethanethiolate"),
        ("N[Na]", "sodium azanide"),
        ("[Li]N(C(C)C)C(C)C", "lithium N-(propan-2-yl)propan-2-aminide"),
        ("O=C1CCC(=O)N1[Na]", "sodium 2,5-dioxopyrrolidin-1-ide"),
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        ("CC(=O)O[Ag]", "silver acetate"),
        ("CC(=O)O[Cu]OC(C)=O", "copper(2+) diacetate"),
        ("CC(=O)O[Pd]OC(C)=O", "palladium(2+) diacetate"),
        ("Cl[Zn]Cl", "dichlorozinc"),
        // 有機金属はそのまま
        ("CCCC[Li]", "1-lithiobutane"),
        ("C[Mg]Br", "bromo(methyl)magnesium"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want, "{smi}");
        assert_eq!(struct2name::smiles_to_iupac_annotated(smi).unwrap().name, want, "{smi}");
    }
}

/// 負電荷を S・P に書いたオキソ酸イオン
#[test]
fn oxoanions_charged_on_the_centre() {
    for (smi, want) in [
        ("CCCCCC[S-](=O)=O.[Na+]", "sodium hexane-1-sulfinate"),
        ("O=[S-](=O)c1ccccc1.[K+]", "potassium benzenesulfinate"),
        ("O=S(=O)([Na])c1ccccc1", "(benzenesulfonyl)sodium"),
        ("CC(=O)N=[S-](=O)c1ccccc1", "acetyl(benzenesulfinyl)azanide"),
        ("N=[S-](=O)c1ccccc1", "(benzenesulfinyl)azanide"),
        ("c1ccccc1[S-](=O)=NC(C)=O", "acetyl(benzenesulfinyl)azanide"),
        ("[S-]c1ccccc1", "benzenethiolate"),
        ("[Cl-]=O.[Na+]", "sodium hypochlorite"),
    ] {
        assert_eq!(smiles_to_iupac(smi).unwrap(), want, "{smi}");
    }
}

/// ニトリリウムとハロニウム (P-73.1.1.2, P-73.1.2.1)
#[test]
fn nitrilium_and_halonium() {
    check(&[
        ("CC#[NH+]", "acetonitrilium"),
        ("CC#[N+]C", "N-methylacetonitrilium"),
        ("c1ccccc1C#[NH+]", "benzonitrilium"),
        ("Clc1ccccc1C#[N+]c1ccccc1", "2-chloro-N-phenylbenzonitrilium"),
        ("C[N+]#CC1CC1", "N-methylcyclopropanecarbonitrilium"),
        ("C[N+]#CCCC#[N+]C", "N1,N4-dimethylbutanebis(nitrilium)"),
        ("C[N+]#Cc1ccc(C#[N+]C)cc1", "N1,N4-dimethylbenzene-1,4-bis(carbonitrilium)"),
        ("CC#[N+][O-]", "acetonitrile oxide"),
        ("[Cl+](C)C", "dimethylchloranium"),
        ("C[Cl+]C(C)=O", "acetyl(methyl)chloranium"),
        ("c1ccccc1[Br+]c1ccccc1", "diphenylbromanium"),
    ]);
}

/// 同じ元素の鎖どうしの倍数命名 (P-51.3) と、鎖の中のイオン (P-73.1.1.2, P-73.2.2.1)
#[test]
fn linked_chains_and_chain_ions() {
    check(&[
        ("[SiH3][SiH2]C[SiH2][SiH3]", "1,1'-methylenebis(disilane)"),
        ("CSSSCCSSSC", "1,1'-(ethane-1,2-diyl)bis(3-methyltrisulfane)"),
        ("C[Si](C)(C)[Si](C)(C)O[Si](C)(C)[Si](C)(C)C", "1,1'-oxybis(1,1,2,2,2-pentamethyldisilane)"),
        ("CN(C)C(=S)SSSSC(=S)N(C)C", "bis(dimethylcarbamothioyl)tetrasulfane"),
        // 短い鎖の原子が先にあっても、長い鎖が母体
        ("C[SiH2]C[SiH2][SiH3]", "[(methylsilyl)methyl]disilane"),
        ("CS[S+](C)SC", "1,2,3-trimethyltrisulfan-2-ium"),
        ("CSS[S+]", "3-methyltrisulfan-1-ylium"),
        ("C[P+](C)(C)P(Cl)Cl", "2,2-dichloro-1,1,1-trimethyldiphosphan-1-ium"),
        ("C[Si](C)(C)[Si+](C)[Si](C)(C)C", "heptamethyltrisilan-2-ylium"),
        ("[PH2][PH-]", "diphosphan-1-ide"),
        ("C[N+](C)(C)N(C)C", "pentamethylhydrazinium"),
        ("C[N+](C)(C)NC", "1,1,1,2-tetramethylhydrazin-1-ium"),
        // N=C のあるヒドラジニウム
        ("CC(C)=[NH+]NC", "2-methyl-1-(propan-2-ylidene)hydrazin-1-ium"),
        ("CC(=O)N[NH+]=C(C)C", "2-acetyl-1-(propan-2-ylidene)hydrazin-1-ium"),
        ("CC=[NH+]N=CC", "1,2-diethylidenehydrazin-1-ium"),
    ]);
}

/// 長い鎖もすぐに命名できる (端から端までの鎖だけを比べる)
#[test]
fn long_like_atom_chains() {
    let t = std::time::Instant::now();
    assert_eq!(smiles_to_iupac(&format!("C{}C", "S".repeat(100))).unwrap(), "dimethylhectasulfane");
    assert_eq!(smiles_to_iupac(&"S".repeat(20)).unwrap(), "icosasulfane");
    assert!(t.elapsed().as_secs() < 20);
}

/// ハロゲンの違う二酸のハロゲン化物 (P-65.5.1.1)
#[test]
fn mixed_diacyl_halides() {
    check(&[
        ("ClC(=O)CCC(=O)Br", "butanedioyl bromide chloride"),
        ("O=C(Cl)C(=O)Br", "oxalyl bromide chloride"),
        ("FC(=O)c1ccc(cc1)C(=O)Cl", "benzene-1,4-dicarbonyl chloride fluoride"),
        // 非対称なら、どちらがどのハロゲンか書けない
        ("FC(=O)CC(C)C(=O)Cl", "4-chloro-3-methyl-4-oxobutanoyl fluoride"),
    ]);
}

/// InChI のプロトンの層が原子の並び順で変わっても、正準 SMILES が同じなら同じ構造
#[test]
fn inchi_protons_depend_on_atom_order() {
    let smi = "CCN(CC)C1=CC2=C(C=C1)C(=C3C=CC(=[N+](CC)CC)C=C3O2)C4=CC=CC=C4C(=O)NCCCC[C@@H](C(=O)NC[C@@H](C(=O)N[C@@H](CC(=O)O)C(=O)N[C@@H](CS)C(=O)O)N)NC(=O)CCCCCCCNC(=O)C5=CC=C(C=C5)NCC6=CN=C7C(=N6)C(=O)NC(=N7)N";
    let name = smiles_to_iupac(smi).unwrap();
    assert!(struct2name::verify(&name, smi).is_ok());
    // 立体や炭素数の違いは見逃さない
    assert!(struct2name::verify(&name.replace("(2S)", "(2R)"), smi).is_err());
    assert!(struct2name::verify(&name.replace("N,N-diethyl", "N,N-dimethyl"), smi).is_err());
}
