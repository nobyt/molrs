//! 系統名の綴りの揺れの回帰テスト。期待値は PubChem の構造 (OPSIN とも一致。InChI で比べる)。

fn same(name: &str, want: &str) {
    let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
    let (a, b) = (molrs::inchi::inchi_of(&got).unwrap(), molrs::inchi::inchi_of(want).unwrap());
    assert_eq!(a, b, "{name}: got {got}, want {want}");
}

#[test]
fn missing_hyphens_and_split_brackets() {
    // 抜けたハイフン、番号付きの接頭語だけを括った括弧
    same("2-[(4-Tert-butyl)phenylamino]isophthalic acid", "CC(C)(C)C1=CC=C(C=C1)NC2=C(C=CC=C2C(=O)O)C(=O)O");
    same("N-(3,3-Diphenyl)propyl-2-chloro-2,2-diphenylacetamide", "C1=CC=C(C=C1)C(CCNC(=O)C(C2=CC=CC=C2)(C3=CC=CC=C3)Cl)C4=CC=CC=C4");
    same("(E)-3-(4-bromophenyl)-1(2-pyridyl)-2-propen-1-one", "C1=CC=NC(=C1)C(=O)/C=C/C2=CC=C(C=C2)Br");
    same("4-[5-(4-Chloro-benzenesulfonyl)2methoxy-phenyl] piperidine", "COC1=C(C=C(C=C1)S(=O)(=O)C2=CC=C(C=C2)Cl)C3CCNCC3");
    same("2-Imino-4,5,5trimethyl-2,5-dihydrofuran-3-carboxamide", "CC1=C(C(=N)OC1(C)C)C(=O)N");
}

#[test]
fn old_group_and_parent_words() {
    // 古い基・母体の名前
    same("2-Amino-5-cyano-3-nitro-4-picoline", "CC1=C(C(=NC=C1C#N)N)[N+](=O)[O-]");
    same("3-Cyclohexylmethylthio-4-hydroxy-6-methyl-2-pyrone", "CC1=CC(=C(C(=O)O1)SCC2CCCCC2)O");
    same("6-Butylquinaldine", "CCCCC1=CC2=C(C=C1)N=C(C=C2)C");
    same("N-(2-Nitroxyethyl)-3-methyl-2-thiophenecarboxamide", "CC1=C(SC=C1)C(=O)NCCO[N+](=O)[O-]");
    same("Trimethylsilyl allylsulfonate", "C[Si](C)(C)OS(=O)(=O)CC=C");
    same("Butoxy(butylsulfanyl)phosphinothious acid", "CCCCOP(S)SCCCC");
    same("5-(4,5-Dimethyl-2-nitrophenyl)-2-furonitrile", "CC1=CC(=C(C=C1C)[N+](=O)[O-])C2=CC=C(O2)C#N");
    same("O-ethyl O-propyl chlorothiophosphate", "CCCOP(=S)(OCC)Cl");
}

#[test]
fn glued_class_words() {
    // くっついた官能種類の語
    same("4-Bromo-6-ethyl-2-methylphenylisothiocyanate", "CCC1=C(C(=CC(=C1)Br)C)N=C=S");
    same("2-(5-Fluoro-2-methoxy-phenoxy)ethylazide", "COC1=C(C=C(C=C1)F)OCCN=[N+]=[N-]");
    same("Bis(5-bromo-2,4-difluorophenyl)carbonate", "C1=C(C(=CC(=C1Br)F)F)OC(=O)OC2=CC(=C(C=C2F)F)Br");
}

#[test]
fn sulfoximines_and_nitrilium() {
    // スルホキシイミン、ニトリリウム
    same("(R)-(-)-S-Methyl-S-phenylsulfoximine", "C[S@@](=N)(=O)C1=CC=CC=C1");
    same("S-(3-diethylaminopropyl)-S-(4-nitrophenyl)sulfoximine", "CCN(CC)CCCS(=N)(=O)C1=CC=C(C=C1)[N+](=O)[O-]");
    same("N-(3-chlorophenyl)acetonitrilium", "CC#[N+]C1=CC(=CC=C1)Cl");
}

#[test]
fn element_locants_with_one_site() {
    // 付く所が 1 つの元素ロカント
    same("N-(5-cyano-2-methylphenyl)iminodiacetic acid", "CC1=C(C=C(C=C1)C#N)N(CC(=O)O)CC(=O)O");
    same("diethyl N-allyliminodiacetate", "CCOC(=O)CN(CC=C)CC(=O)OCC");
    same("C-(5-Phenyl-thiazol-4-yl)-methylamine", "C1=CC=C(C=C1)C2=C(N=CS2)CN");
    same("Dibutyl P-(phenylmethyl)phosphonate", "CCCCOP(=O)(CC1=CC=CC=C1)OCCCC");
    same("N-Tert-butyl-N'-octyl ethylenediamine", "CCCCCCCCNCCNC(C)(C)C");
    same("(1R,2R)-1,2-Bis(2-hydroxyphenyl)ethylenediamine", "C1=CC=C(C(=C1)[C@H]([C@@H](C2=CC=CC=C2O)N)N)O");
    same("5-Phenyl-3-isoxazolyloxyacetic acid", "C1=CC=C(C=C1)C2=CC(=NO2)OCC(=O)O");
}

#[test]
fn compound_prefix_before_a_hyphenated_ring_yl() {
    // ハイフンの前の複合の接頭語は環の基に入れ子
    same("3-(6-Tert-butoxycarbonylamino-pyridin-2-ylmethyl)-4-hydroxy-pyrrolidine-1-carboxylic acid tert-butyl ester", "CC(C)(C)OC(=O)NC1=CC=CC(=N1)CC2CN(CC2O)C(=O)OC(C)(C)C");
    same("4-Chloro-6-methyl-5-trimethylsilanylethynyl-pyrimidin-2-ylamine", "CC1=C(C(=NC(=N1)N)Cl)C#C[Si](C)(C)C");
}

#[test]
fn compound_group_on_silane() {
    // 括弧のない先頭の複合の基は 1 つの基 (PubChem)
    same("1-Cyclohexylethenyl(diethoxy)silane", "CCO[SiH](C(=C)C1CCCCC1)OCC");
    same("Cyclohexylmethyl(2,2,2-trifluoroethyl)phosphane", "C1CCC(CC1)CPCC(F)(F)F");
    same("Dichloromethyl(phenyl)silane", "C1=CC=C(C=C1)[SiH2]C(Cl)Cl");
}

#[test]
fn unlocanted_hydro_on_cyclic_imides() {
    // 環状イミドの =O と N は hydro に数えない
    same("Ethyl 3-(2-fluorophenyl)-5-(4-fluorophenyl)-4,6-dioxo-1-propyl-tetrahydropyrrolo[3,4-C]pyrrole-1-carboxylate", "CCCC1(C2C(C(N1)C3=CC=CC=C3F)C(=O)N(C2=O)C4=CC=C(C=C4)F)C(=O)OCC");
    same("(3aR,7aS)-1-(3-fluorophenyl)-2,2-dimethyl-5-(thiophen-2-ylmethyl)-hexahydropyrrolo[3,2-c]pyridine", "CC1(C[C@@H]2CN(CC[C@@H]2N1C3=CC(=CC=C3)F)CC4=CC=CS4)C");
}

#[test]
fn amino_acid_alkylamide_words() {
    // アミノ酸 + アルキルアミドの 2 語
    same("L-tryptophan beta-naphthylamide", "C1=CC=C2C=C(C=CC2=C1)NC(=O)[C@H](CC3=CNC4=CC=CC=C43)N");
    same("N-t-butyloxycarbonyl-d-leucine isopropylamide", "CC(C)C[C@H](C(=O)NC(C)C)NC(=O)OC(C)(C)C");
}

#[test]
fn fusion_component_numbers() {
    // 縮合名の成分の番号
    same("2,2,2-trichloro-N-(2-methyl-4-(1,3-oxazolo[4,5-b]pyridin-2-yl)phenyl)acetamide", "CC1=C(C=CC(=C1)C2=NC3=C(O2)C=CC=N3)NC(=O)C(Cl)(Cl)Cl");
    same("N-(3-Pyridinyl)-4,5-dihydrothieno[2,3-G][1,2]benzisoxazole-3-carboxamide", "C1CC2=C(C=CS2)C3=C1C(=NO3)C(=O)NC4=CN=CC=C4");
}

#[test]
fn long_run_of_unlocanted_carriers() {
    same("2-(ethylsulfanylmethylsulfanylmethylsulfanylmethylsulfanyl)ethanol", "CCSCSCSCSCCO");
}

#[test]
fn hyphenated_sibling_groups_stay_siblings() {
    // 前の鎖が番号を自分の位置にできれば、後の環の基とは兄弟
    same("Ethyl 3-bromo-4-[2-(dimethylamino)ethyl-phenylsulfamoyl]benzoate", "CCOC(=O)C1=CC(=C(C=C1)S(=O)(=O)N(CCN(C)C)C2=CC=CC=C2)Br");
}

#[test]
fn old_fusion_and_ring_pair_spellings() {
    same("3-Methyl-6-chloromethyl-imidazo-(2,1-b)thiazole hydrochloride", "CC1=CSC2=NC(=CN12)CCl.Cl");
    same("2,3-Dihydro-6-phenyl-1,2,4-triazolo(3,4-b)-1,3,4-thiadiazole-3-thione", "C1=CC=C(C=C1)C2=NN3C(=NNC3=S)S2");
    same("5-chloro-1,3-thiazolo[5,4-b]pyridine", "C1=CC(=NC2=C1N=CS2)Cl");
    same("4'-(7-Bromoheptyl)-2,2';6',2''-terpyridine", "C1=CC=NC(=C1)C2=CC(=CC(=N2)C3=CC=CC=N3)CCCCCCCBr");
    same("4,4''-Dichloro-[1,1';3',1'']terphenyl-5'-carbonitrile", "C1=CC(=CC=C1C2=CC(=CC(=C2)C#N)C3=CC=C(C=C3)Cl)Cl");
    same("6-[(4-fluorophenyl)carbonyl]-3H,5H-thiino[6,5-d]1,3-thiazolin-2-one", "C1C(=CC2=C(S1)NC(=O)S2)C(=O)C3=CC=C(C=C3)F");
    // `-as-` は縮合の後のハイフンではない
    same("6,8-Dimethyl-imidazo[1,5-d]-as-triazin-4(3H)-one", "CC1=C2C=NNC(=O)N2C(=N1)C");
}

#[test]
fn hydro_on_a_spiro_atom() {
    same("1,3-Dihydro-1'-(3-hydroxy-3-phenylpropyl)-3-phenylspiro[isobenzofuran-1,4'-piperidine]", "C1CN(CCC12C3=CC=CC=C3C(O2)C4=CC=CC=C4)CCC(C5=CC=CC=C5)O");
}

#[test]
fn stereo_in_the_middle() {
    same("(4-chloro-phenyl)-(S)-pyrrolidin-2-yl-methanone hydrochloride", "C1C[C@H](NC1)C(=O)C2=CC=C(C=C2)Cl.Cl");
    same("5-Chloro-2-(4-chloro-trans-2-butenyloxy)-benzaldehyde", "C1=CC(=C(C=C1Cl)C=O)OC/C=C/CCl");
    same("4-AMINO-trans-STILBENE HCl", "C1=CC=C(C=C1)/C=C/C2=CC=C(C=C2)N.Cl");
}

#[test]
fn older_parent_words() {
    same("1-(2,5-Dichlorophenyl)-3-pyrazolidone", "C1CN(NC1=O)C2=C(C=CC(=C2)Cl)Cl");
    same("N-tosyl-2,3-dimethyl-2-butylamine", "CC1=CC=C(C=C1)S(=O)(=O)NC(C)(C)C(C)C");
    same("1,3-Diethyl-2-methyl-2-phenylbenzimidazoline", "CCN1C2=CC=CC=C2N(C1(C)C3=CC=CC=C3)CC");
    same("2,4-diphenyl-N-2-fluorophenylbenzenamine", "C1=CC=C(C=C1)C2=CC(=C(C=C2)NC3=CC=CC=C3F)C4=CC=CC=C4");
    same("2-Thiophenecarbaldehyde-p-chlorophenylhydrazone", "C1=CSC(=C1)C=NNC2=CC=C(C=C2)Cl");
}

#[test]
fn multiplied_o_compound_alkyl_is_one_group() {
    let smi = |n: &str| name2struct::parse(n).unwrap().to_smiles().unwrap();
    same("methyl 4,6-di-O-carboxymethyl-alpha-D-galactopyranoside", &smi("methyl 4,6-di-O-(carboxymethyl)-alpha-D-galactopyranoside"));
}

#[test]
fn n_locant_on_the_only_amino_group_of_an_ester() {
    // 母体に N のない `N-` は、ただ 1 つの amino の窒素
    same("Methyl N-Boc-2-amino-6-bromohexanoate", "CC(C)(C)OC(=O)NC(CCCCBr)C(=O)OC");
    same("ethyl 4-amino-N-methylbenzoate", "CCOC(=O)C1=CC=C(C=C1)NC");
    // 2 つあれば決まらない
    assert!(name2struct::parse("ethyl 3,4-diamino-N-methylbenzoate").is_err());
}

#[test]
fn furan_amido_and_alkylene_linkers() {
    same("Ethyl 2-[5-methoxy-2-(4-methoxyphenyl)-1-benzofuran-3-amido]benzoate", "CCOC(=O)C1=CC=CC=C1NC(=O)C2=C(OC3=C2C=C(C=C3)OC)C4=CC=C(C=C4)OC");
    same("N,N'-(1,2-propylene)-bis[2-hydroxyundecylamine]", "CCCCCCCCCC(CNCC(C)NCC(CCCCCCCCC)O)O");
    same("N-(Salicylidene)-2,4-difluoroaniline", "C1=CC=C(C(=C1)C=NC2=C(C=C(C=C2)F)F)O");
    same("4-Amino-1-cyanobenzocyclobutane", "C1C(C2=C1C=C(C=C2)N)C#N");
}

#[test]
fn names_without_any_hyphen_stay_neutral_esters() {
    // ハイフンの全部抜けた題名は dehyphen.rs が読む (陰イオンと置換基に分けない)
    same("(3(Tetrazol1yl)phenyl)2(2methoxyphenoxy)propanoate", "CC(C(=O)OC1=CC=CC(=C1)N2C=NN=N2)OC3=CC=CC=C3OC");
    same("(E)4(((3acetylphenyl)imino)methyl)2phenyloxazol5ylacetate", "CC(=O)C1=CC(=CC=C1)/N=C/C2=C(OC(=N2)C3=CC=CC=C3)OC(=O)C");
    same("Cyclohexylcyano(3(4phenylpiperazin1yl)quinoxalin2yl)acetate", "C1CCC(CC1)OC(=O)C(C#N)C2=NC3=CC=CC=C3N=C2N4CCN(CC4)C5=CC=CC=C5");
}

#[test]
fn phenoxyacetic_acid_ring_locants() {
    same("Ethyl 2-[3-[(4-tert-butyl-2-thiazolyl)methoxy]benzoylamino]-4-[3-(4-chlorophenylsulfonyl)propyl]phenoxyacetate", "CCOC(=O)COC1=C(C=C(C=C1)CCCS(=O)(=O)C2=CC=C(C=C2)Cl)NC(=O)C3=CC(=CC=C3)OCC4=NC(=CS4)C(C)(C)C");
    same("2-methyl-2-phenoxyacetic acid", "CC(C(=O)O)OC1=CC=CC=C1");
}

#[test]
fn outer_locants_of_nested_prefixes() {
    same("1-Benzyloxymethyl-5-bromo-3-methyl-indazole", "CC1=NN(C2=C1C=C(C=C2)Br)COCC3=CC=CC=C3");
    same("Methyl 7-(4-butoxyethoxyphenyl)-1-(3-furylmethyl)-2,3-dihydro-1-benzazepine-4-carboxylate", "CCCCOCCOC1=CC=C(C=C1)C2=CC3=C(C=C2)N(CCC(=C3)C(=O)OC)CC4=COC=C4");
    same("alpha-Bromo-3'-methoxy-4'-chloropropoxyacetophenone", "COC1=C(C=CC(=C1)C(=O)CBr)OCCCCl");
    same("3-{7-[(4-Chlorobenzyl)methylamino]-heptyloxy}xanthen-9-one", "CN(CCCCCCCOC1=CC2=C(C=C1)C(=O)C3=CC=CC=C3O2)CC4=CC=C(C=C4)Cl");
}

#[test]
fn whole_name_forms() {
    same("Trifluoromethylperoxycyclohexane", "C1CCC(CC1)OOC(F)(F)F");
    same("cis-Divinylthiirane", "C=C[C@@H]1[C@@H](S1)C=C");
    same("Bis(4'-t-butylbiphenyl-4-yl)aniline", "CC(C)(C)C1=CC=C(C=C1)C2=CC=C(C=C2)N(C3=CC=CC=C3)C4=CC=C(C=C4)C5=CC=C(C=C5)C(C)(C)C");
    same("Bis(hexafluoroisopropoxymethyl)ether", "C(OCOC(C(F)(F)F)C(F)(F)F)OC(C(F)(F)F)C(F)(F)F");
    same("p-Chlorophenyl dimethylthiophosphinate", "CP(=S)(C)OC1=CC=C(C=C1)Cl");
    same("(4-Tert-butylphenyl)methyl-dichlorosilane", "CC(C)(C)C1=CC=C(C=C1)C[SiH](Cl)Cl");
}

#[test]
fn n_locant_prefixes_are_siblings_of_a_chain_group() {
    same("N,N-diethyl-4-methyl-4-hexen-2-ynylamine", "CCN(CC)CC#CC(=CC)C");
    same("N,N-dimethyl-octoxyphosphonamidic acid", "CCCCCCCCOP(=O)(N(C)C)O");
}

#[test]
fn lexichem_silane_and_phosphane_groups() {
    same("1,1-Diethoxyethyl-[3-(4-methylpiperazin-1-yl)propyl]silane", "CCOC(C)(OCC)[SiH2]CCCN1CCN(CC1)C");
    same("Ethoxymethyl-bis(3-methylbutoxy)silane", "CCOC[SiH](OCCC(C)C)OCCC(C)C");
    same("(2-Methoxyphenyl)methyl-propylphosphane", "CCCPCC1=CC=CC=C1OC");
}

#[test]
fn hyphenated_esters_and_acid_salts_of_basic_esters() {
    same("Ethyl-(1,3-benzoxazol-2-yloxy)acetate", "CCOC(=O)COC1=NC2=CC=CC=C2O1");
    same("(2-Ethylhexyl)-2,5-dihydroxybenzoate", "CCCCC(CC)COC(=O)C1=C(C=CC(=C1)O)O");
    same("2-((Dimethylamino)methyl)-3-pyridinyl methylpentylcarbamate ethanedioate (1:1)", "CCCCCN(C)C(=O)OC1=C(N=CC=C1)CN(C)C.C(=O)(C(=O)O)O");
    same("[(3R*,4R*)-1-(2-naphthylacetyl)-4-(piperidin-1-ylmethyl)pyrrolidin-3-yl]methanol", "C1CCN(CC1)C[C@@H]2CN(C[C@@H]2CO)C(=O)CC3=CC4=CC=CC=C4C=C3");
}

#[test]
fn deeply_nested_systematic_names_keep_the_right_reading() {
    // 括弧ごとに読みが増え、正しい組み合わせが候補の上限で捨てられていた (PubChem の自動生成名)
    same(
        "[(3S,4R,6S)-4-acetyloxy-3-[(2S,4R,5S)-4,5-diacetyloxy-6-(acetyloxymethyl)-3-(phenylmethoxycarbonylamino)oxan-2-yl]oxy-5-(phenylmethoxycarbonylamino)-6-[(3S,4R)-1,2,4,6-tetraacetyloxy-5-[(2-methylpropan-2-yl)oxycarbonylamino]hexan-3-yl]oxyoxan-2-yl]methyl acetate",
        "CC(=O)OCC1[C@H]([C@@H](C([C@@H](O1)O[C@@H]([C@@H](C(COC(=O)C)NC(=O)OC(C)(C)C)OC(=O)C)C(COC(=O)C)OC(=O)C)NC(=O)OCC2=CC=CC=C2)OC(=O)C)O[C@H]3C([C@H]([C@@H](C(O3)COC(=O)C)OC(=O)C)OC(=O)C)NC(=O)OCC4=CC=CC=C4",
    );
}

#[test]
fn cyclic_phosphate_anion() {
    same("2-oxido-2-oxo-1,3,2-dioxaphosphinane", "C1COP(=O)(OC1)[O-]");
}

#[test]
fn n_alkyl_ring_amido() {
    same("2-(N-methylfuran-2-amido)benzoic acid", "CN(C(=O)c1ccco1)c1ccccc1C(=O)O");
    same("2-(N-methylthiophene-2-amido)benzoic acid", "CN(C(=O)c1cccs1)c1ccccc1C(=O)O");
}

#[test]
fn bis_fusion_prefixes() {
    same("6-Nitrobis[1,2,4]triazolo[4,3-a:3',4'-c]quinoxaline", "C1=CC2=C(C=C1[N+](=O)[O-])N3C=NN=C3C4=NN=CN24");
    same("2,2,7,7-tetramethyl-N-{2-[(2-methylphenyl)amino]-2-oxoethyl}tetrahydro-3aH-bis[1,3]dioxolo[4,5-b:4',5'-d]pyran-5-carboxamide", "CC1=CC=CC=C1NC(=O)CNC(=O)C2C3C(C4C(O2)OC(O4)(C)C)OC(O3)(C)C");
}

#[test]
fn only_one_ring_system_uses_the_lexichem_numbering() {
    same("(4R)-4-[[(3aR,4S)-4-hydroxy-2,2-dimethyl-1-oxo-3,3a-dihydroimidazo[1,2-a]indol-4-yl]methyl]-1-propan-2-ylidene-4H-pyrazino[2,1-b]quinazoline-3,6-dione", "CC(=C1C2=NC3=CC=CC=C3C(=O)N2[C@@H](C(=O)N1)C[C@]4([C@@H]5NC(C(=O)N5C6=CC=CC=C64)(C)C)O)C");
}

#[test]
fn older_ketone_and_amine_words() {
    same("5-(4-hydroxyphenyl)-1-isopropyl-2(1H)-pyridone", "CC(C)N1C=C(C=CC1=O)C1=CC=C(O)C=C1");
    same("4-phenyl-3(2H,4H)-1,2,4-triazolone", "O=C1NN=CN1C1=CC=CC=C1");
    same("1-phenyl-3-methyl-1-butylamine", "CC(C)CC(N)C1=CC=CC=C1");
    same("1,5-Dimethylbenzimidazole 2-aldoxime", "CC1=CC2=C(C=C1)N(C(=N2)C=NO)C");
    same("(S)-2-(3-((Cyclopropylmethyl)amino)piperidin-1-yl)aceticacid", "C1C[C@@H](CN(C1)CC(=O)O)NCC2CC2");
}

#[test]
fn locant_one_of_an_inner_ring_or_ethoxy() {
    same("2-Butoxy-9-{4-[1-(tert-butoxycarbonyl)piperidin-4-ylmethyloxy]benzyl}-8-methoxyadenine", "CCCCOC1=NC(=C2C(=N1)N(C(=N2)OC)CC3=CC=C(C=C3)OCC4CCN(CC4)C(=O)OC(C)(C)C)N");
    same("2-[2,6-Difluoro-4-[4-[3-methyl-4-(1-phenylethoxymethylamino)-1,2-oxazol-5-yl]phenyl]phenoxy]quinoline-3-carboxylic acid", "CC1=NOC(=C1NCOC(C)C2=CC=CC=C2)C3=CC=C(C=C3)C4=CC(=C(C(=C4)F)OC5=NC6=CC=CC=C6C=C5C(=O)O)F");
    same("2((4(Cyclopropanecarbonylamino)benzoyl)amino)benzoicacid", "C1CC1C(=O)NC2=CC=C(C=C2)C(=O)NC3=CC=CC=C3C(=O)O");
}

#[test]
fn partial_salts_of_bisphosphonic_acids() {
    same("(1-Hydroxyethylidene)bis-phosphonic acid disodium salt", "CC(O)(P(=O)(O)[O-])P(=O)(O)[O-].[Na+].[Na+]");
}

#[test]
fn nitro_and_azido_alcohol_acetates_are_esters() {
    same("(4R,7S)-7-Azidospiro[2.4]hept-5-en-4-ol Acetate", "CC(=O)O[C@@H]1C=C[C@@H](C12CC2)N=[N+]=[N-]");
    same("4-aminocyclohexanol acetate", "NC1CCC(O)CC1.CC(=O)O");
}

#[test]
fn bicyclic_hydantoin_and_hyphenated_ring_esters() {
    same("(7R,7aS)-7-Hydroxy-2-(2-oxo-1,2-dihydroquinolin-6-yl)tetrahydropyrrolo[1,2-c]imidazole-1,3-dione", "C1CN2[C@@H]([C@@H]1O)C(=O)N(C2=O)C3=CC4=C(C=C3)NC(=O)C=C4");
    same("(3R,3aS,6aR)-hexahydrofuro[2,3-b]furan-3-yl-N-[(1S,2R)-3-chloro-1-benzyl-2-hydroxypropyl]carbamate", "C1CO[C@H]2[C@@H]1[C@H](CO2)OC(=O)N[C@@H](CC3=CC=CC=C3)[C@H](CCl)O");
    same("trans-Methyl-4-(2-chlorophenyl)pyrrolidine-3-carboxylate", "COC(=O)[C@H]1CNC[C@@H]1C2=CC=CC=C2Cl");
}

#[test]
fn leading_descriptor_that_fits_only_the_acid() {
    same("(E)-2-nitrophenyl 3-(4-hydroxy-3,5-dimethylstyryl)benzoate", "CC1=CC(=CC(=C1O)C)/C=C/C2=CC(=CC=C2)C(=O)OC3=CC=CC=C3[N+](=O)[O-]");
    same("(S)-Benzo[d]thiazol-2-ylmethyl 2-(2-fluorophenylsulfonamido)propanoate", "C[C@@H](C(=O)OCC1=NC2=CC=CC=C2S1)NS(=O)(=O)C3=CC=CC=C3F");
    // アルコールの側に中心があれば、これまでどおりそちら
    same("(S)-sec-butyl 2-aminopropanoate", "CC(N)C(=O)O[C@@H](C)CC");
}

#[test]
fn an_empty_candidate_does_not_panic() {
    // 読み直しの途中で空の名前ができる
    let _ = name2struct::parse("Cyclic 9 beta-D-arabinosyladenine 3',5'-monophosphate");
    assert!(name2struct::parse("").is_err());
}

#[test]
fn pruned_readings_keep_the_usual_order() {
    let arm = "4-(diethylcarbamothioylsulfanylmethyl)benzoyl";
    let smi = name2struct::parse(&format!("[4-[2-[2-[[{arm}]amino]ethyldisulfanyl]ethylcarbamoyl]phenyl]methyl N,N-diethylcarbamodithioate")).unwrap().to_smiles().unwrap();
    let want = "CCN(CC)C(=S)SCC1=CC=C(C=C1)C(=O)NCCSSCCNC(=O)C2=CC=C(C=C2)CSC(=S)N(CC)CC";
    assert_eq!(molrs::inchi::inchi_of(&smi).unwrap(), molrs::inchi::inchi_of(want).unwrap(), "{smi}");
}

#[test]
fn para_meta_after_a_locant_and_glued_acid_words() {
    same("5-p-Methoxyphenyl-3-hydroxythiophene", "COC1=CC=C(C=C1)C2=CC(=CS2)O");
    same("N-methyl-N'-2-hydroxypropylthiourea", "CC(O)CNC(=S)NC");
    same("3-(Chloroacetylamino)benzoylchloride", "C1=CC(=CC(=C1)NC(=O)CCl)C(=O)Cl");
    same("5-(2-Fluorophenyl)-1,4-benzo-diazepine", "C1=CC=C2C(=C1)C(=NC=CN2)C3=CC=CC=C3F");
    same("O-benzyl-L-serineamide", "C1=CC=C(C=C1)COC[C@@H](C(=O)N)N");
    same("5-Propoxy-alpha-picoline", "CCCOC1=CN=C(C=C1)C");
}

#[test]
fn pruned_readings_do_not_leave_a_bare_group_behind() {
    same("2-[3-(diacetyloxymethyl)-2-ethenylsulfanyl-3-ethyl-4-oxoazetidin-1-yl]acetic acid", "CCC1(C(N(C1=O)CC(=O)O)SC=C)C(OC(=O)C)OC(=O)C");
}

#[test]
fn hyphen_inside_a_numbered_silane_group() {
    same("3-Methyl-butenyltriethoxysilane", "CCO[Si](C=CC(C)C)(OCC)OCC");
    same("1-Methoxyethoxy-di(propan-2-yl)silane", "CC(C)[SiH](C(C)C)OC(C)OC");
    same("1-Bromoprop-2-enyl(dipropyl)silane", "CCC[SiH](CCC)C(C=C)Br");
}

#[test]
fn numbered_alkyl_before_a_hyphenated_ring_ylamine() {
    // `2-propyl-quinazolin-4-ylamine` の 2-propyl は環の 2 位のプロピル (N-イソプロピルではない)
    same("2-Propyl-benzo[4,5]furo[3,2-d]pyrimidin-4-ylamine", "CCCC1=NC2=C(C(=N1)N)OC3=CC=CC=C32");
    same("Cyclopropylmethyl-[2-(6-fluoro-1H-indol-3-yl)-ethyl]-amine", "C1CC1CNCCC2=CNC3=C2C=CC(=C3)F");
    same("benzylmethyl-(2-phenylethyl)-amine", "CN(CC1=CC=CC=C1)CCC1=CC=CC=C1");
}

#[test]
fn locant_one_of_alkoxycarbonylmethyl_goes_outside() {
    same("1-ethoxycarbonylmethylindole", "CCOC(=O)CN1C=CC2=CC=CC=C21");
}

#[test]
fn morpholinyl_without_its_own_locant_is_n_yl() {
    same("1-Morpholinyl-3-aminoisoquinoline", "C1COCCN1C2=NC(=CC3=CC=CC=C32)N");
    same("2,4-dimorpholinylpyrimidine", "C1COCCN1C2=NC(=NC=C2)N3CCOCC3");
    same("4-morpholinylaniline", "C1COCCN1C2=CC=C(N)C=C2");
    same("4-(2-morpholinyl)aniline", "C1NCCOC1C2=CC=C(N)C=C2");
}

#[test]
fn phosphonic_acids_diesters_and_n_siblings() {
    same("(Biphenyl-3-ylamino)methylenediphosphonic acid", "C1=CC=C(C=C1)C2=CC(=CC=C2)NC(P(=O)(O)O)P(=O)(O)O");
    same("Bis(4-methoxybenzyl)-3-hydroxycyclobutane-1,1-dicarboxylate", "COC1=CC=C(C=C1)COC(=O)C2(CC(C2)O)C(=O)OCC3=CC=C(C=C3)OC");
    same("Ethyl 4-[(5-cyano-6-ethoxy-6-oxohexyl)tosylamino]benzoate", "CCOC(=O)C1=CC=C(C=C1)N(CCCCC(C#N)C(=O)OCC)S(=O)(=O)C2=CC=C(C=C2)C");
    same("Diethylaminophosphine", "CCN(CC)P");
}

#[test]
fn isocoumarins_located_ester_words_and_spaced_n_prefixes() {
    same("6,8-Dihydroxy-3-(2-hydroxypropyl)isocoumarin", "CC(CC1=CC2=CC(=CC(=C2C(=O)O1)O)O)O");
    same("7-Methoxyisocoumarin-3-carboxylic acid", "COC1=CC2=C(C=C1)C=C(OC2=O)C(=O)O");
    same("1-Tert-butyl 3-ethyl 2-(6-nitropyridin-3-yl)malonate", "CCOC(=O)C(C1=CN=C(C=C1)[N+](=O)[O-])C(=O)OC(C)(C)C");
    same("1-Tert-butyl 3-ethyl 4-aminopyrrolidine-1,3-dicarboxylate hydrochloride", "CCOC(=O)C1CN(CC1N)C(=O)OC(C)(C)C.Cl");
    same("N-cyclohexyl 3-phenylbenzamide", "C1CCC(CC1)NC(=O)C2=CC=CC(=C2)C3=CC=CC=C3");
    same("3,4-Dimethyl-thiazoliumbromid", "CC1=CSC=[N+]1C.[Br-]");
    same("S,S-dimethyl-N-(phenylsulfonyl)sulfilimine", "CS(=NS(=O)(=O)C1=CC=CC=C1)C");
    same("2-Ethylhexyl L-(+)-lactate", "CCCCC(CC)COC(=O)[C@H](C)O");
}

#[test]
fn groups_that_share_one_nitrogen_or_phosphorus() {
    same("Benzoic acid, 2-(N-benzoyl-1-naphthalenylamino)-, methyl ester", "COC(=O)C1=CC=CC=C1N(C2=CC=CC3=CC=CC=C32)C(=O)C4=CC=CC=C4");
    same("2-(N-methyl-2-pyridinylamino)ethanol", "CN(CCO)C1=CC=CC=N1");
    same("1-(Boc-amino-acetyl)-pyrrolidine", "CC(C)(C)OC(=O)NCC(=O)N1CCCC1");
    same("2-[(3-Amino-benzyl)-hydroxy-phosphinoylmethyl]-pentanedioic acid", "C1=CC(=CC(=C1)N)CP(=O)(CC(CCC(=O)O)C(=O)O)O");
    same("Difluoromethyl(phenyl)phosphanium", "C1=CC=C(C=C1)[PH2+]C(F)F");
}

#[test]
fn stray_commas_and_brackets() {
    same("3-(Cyclopentylamino)-5-methyl-1H-pyrazole-4-carboxylic acid, ethyl ester hydrochloride", "CCOC(=O)C1=C(C)NN=C1NC2CCCC2.Cl");
    same("trisulfide, bis(phenylmethyl)", "C1=CC=C(C=C1)CSSSCC2=CC=CC=C2");
    same("2-phenyl-(4H)-oxazol-5-one", "O=C1CN=C(O1)C1=CC=CC=C1");
    same("2-Fluoro-4-(pentafluorosulfur)benzylamine", "NCC1=C(F)C=C(C=C1)S(F)(F)(F)(F)F");
    same("c-[4-(3-Fluorobenzyl)morpholin-2-yl]methylamine dihydrochloride", "NCC1CN(CCO1)CC1=CC(F)=CC=C1.Cl.Cl");
}

#[test]
fn n_prefix_of_a_ring_ylamine_stays_on_the_nitrogen() {
    same("N-methyl-1-phenyl-1H-pyrazol-4-ylamine", "CNC1=CN(N=C1)C1=CC=CC=C1");
    same("N-(4-chlorophenyl)-1-methyl-1H-pyrazol-3-ylamine", "CN1C=CC(=N1)NC1=CC=C(Cl)C=C1");
    same("N,N-dimethyl-1-phenyl-1H-pyrazol-4-ylamine", "CN(C)C1=CN(N=C1)C1=CC=CC=C1");
    same("N-(4-nitrobenzylidene)-1-phenyl-5-(pyrrol-1-yl)-1h-pyrazol-4-ylamine", "C1=CC=C(C=C1)N2C(=C(C=N2)N=CC3=CC=C(C=C3)[N+](=O)[O-])N4C=CC=C4");
    same("N-(3-cyanobenzyl)-methylglycine", "CN(CC(=O)O)CC1=CC(=CC=C1)C#N");
}

#[test]
fn bis_ylidenes_and_thiocarbamoyl_on_nitrogen() {
    same("N-[N-(2-Pyridylmethyl)thiocarbamoyl]benzamide", "C1=CC=C(C=C1)C(=O)NC(=S)NCC2=CC=CC=N2");
    same("Bis[(1e)-1-(2-pyridyl)ethylidene]propanedihydrazide", "C/C(=N\\NC(=O)CC(=O)N/N=C(/C1=CC=CC=N1)\\C)/C2=CC=CC=N2");
    same("bis(benzylidene)ethane-1,2-diamine", "C1=CC=C(C=C1)C=NCCN=CC2=CC=CC=C2");
    same("1,1-Dimethoxybutyl-[4-(1,1-dimethoxybutylsilyl)phenyl]silane", "CCCC(OC)(OC)[SiH2]C1=CC=C(C=C1)[SiH2]C(CCC)(OC)OC");
}

#[test]
fn compound_prefixes_before_hyphenated_fused_rings() {
    same("N-methyl-5-ethoxycarbonylmethyl-1H-benzimidazol-2-ylamine", "CCOC(=O)CC1=CC2=C(NC(=N2)NC)C=C1");
    same("N-methyl-2-ethoxycarbonylmethyl-quinolin-4-ylamine", "CNC1=CC(=NC2=CC=CC=C12)CC(=O)OCC");
    same("2-(1-tert-butoxycarbonyl-1H-1,2,4-triazol-3-ylmethoxy)benzamide", "C(C)(C)(C)OC(=O)N1N=C(N=C1)COC1=C(C(=O)N)C=CC=C1");
    same("4-(1-phenyl-3-methoxycarbonylpiperidin-4-ylmethyl)phenol", "COC(=O)C1CN(CCC1CC1=CC=C(O)C=C1)C1=CC=CC=C1");
}

#[test]
fn acid_amides_with_tert_butyl_second() {
    same("pyridine-2-carboxylic acid propyl-tert-butyl-amide", "CCCN(C(=O)C1=CC=CC=N1)C(C)(C)C");
    same("benzoic acid methyl-tert-butyl-amide", "CN(C(=O)C1=CC=CC=C1)C(C)(C)C");
    same("pyridine-2-carboxylic acid tert-butyl-amide", "CC(C)(C)NC(=O)C1=CC=CC=N1");
}

#[test]
fn distinct_locants_before_phenylethyl_are_all_on_the_ring() {
    same("2-[3-(2-cyano-4-bromophenylethoxy)phenyl]ethanol", "C(#N)C1=C(C=CC(=C1)Br)CCOC=1C=C(C=CC1)CCO");
    same("2-[4-(2-fluoro-3-fluorobenzylethyl)phenyl]ethanamine", "FC1=C(CCCC2=CC=C(C=C2)CCN)C=CC=C1F");
    same("4-(2-cyano-2-phenylethyl)phenol", "OC1=CC=C(C=C1)CC(C#N)C1=CC=CC=C1");
}

#[test]
fn dihydro_ring_yl_in_a_longer_run() {
    same("2-(1,3-dioxo-1,3-dihydro-isoindol-2-ylmethylamino)phenol", "O=C1N(CNC2=CC=CC=C2O)C(=O)C2=CC=CC=C12");
    same("2-(4-oxo-3,4-dihydro-quinazolin-2-ylmethylsulfanyl)phenol", "O=C1NC(CSC2=CC=CC=C2O)=NC2=CC=CC=C12");
    same("2-(1,3-dioxo-1,3-dihydro-isoindol-2-yloxymethyl)phenol", "O=C1N(OCC2=CC=CC=C2O)C(=O)C2=CC=CC=C12");
    same("N-phenyl-oxalamic acid", "OC(=O)C(=O)NC1=CC=CC=C1");
}

#[test]
fn ring_yl_goes_to_the_end_of_an_unlocanted_chain() {
    same("N-(1H-indol-3-ylethyl)acetamide", "CC(=O)NCCC1=CNC2=CC=CC=C12");
    same("N-(1H-imidazol-4-ylethyl)acetamide", "CC(=O)NCCC1=CNC=N1");
    same("N-(1-methylindol-3-ylethyl)acetamide", "CC(=O)NCCC1=CN(C)C2=CC=CC=C12");
    same("1-benzylpiperidin-4-ylethylamine", "NCCC1CCN(CC2=CC=CC=C2)CC1");
    same("2-(1,3-dioxo-1,3-dihydro-isoindol-2-ylethylamino)phenol", "O=C1N(CCNC2=CC=CC=C2O)C(=O)C2=CC=CC=C12");
}

#[test]
fn ring_numbers_do_not_block_the_chain_end() {
    same("4-(1-methylindol-3-ylthiobutyl)aniline", "CN1C=C(SCCCCC2=CC=C(N)C=C2)C2=CC=CC=C12");
    same("4-(1-benzylpiperidin-4-ylaminoethyl)phenol", "OC1=CC=C(CCNC2CCN(CC3=CC=CC=C3)CC2)C=C1");
    same("2-(1-phenyl-1H-pyrazol-4-ylmethoxymethyl)phenol", "OC1=CC=CC=C1COCC1=CN(N=C1)C1=CC=CC=C1");
}

#[test]
fn ring_alkylamines_nest() {
    same("phenylethylamine", "NCCC1=CC=CC=C1");
    same("1H-indol-3-ylmethylamine", "NCC1=CNC2=CC=CC=C12");
    same("N-methyl-cyclohexylmethylamine", "CNCC1CCCCC1");
    same("N-phenylethylamine", "CCNC1=CC=CC=C1");
    same("ethylphenylamine", "CCNC1=CC=CC=C1");
    same("dicyclohexylmethylamine", "CN(C1CCCCC1)C1CCCCC1");
    same("2,2-dimethyl-N-[(1-prop-2-enylbenzimidazol-2-yl)ethyl]propanamide", "CC(C1=NC2=CC=CC=C2N1CC=C)NC(=O)C(C)(C)C");
}

#[test]
fn bis_hydrazones_and_bis_oximes() {
    same("cyclohexane-1,4-dione bis(phenylhydrazone)", "C1CC(=NNC2=CC=CC=C2)CCC1=NNC1=CC=CC=C1");
    same("butane-2,3-dione bis(N,N-dimethylhydrazone)", "CC(=NN(C)C)C(C)=NN(C)C");
    same("butane-2,3-dione bis(dimethylhydrazone)", "CC(=NN(C)C)C(C)=NN(C)C");
    same("butane-2,3-dione bis(O-methyloxime)", "CC(=NOC)C(C)=NOC");
}

#[test]
fn small_spelling_forms_of_systematic_names() {
    same("N-phenyl-N'-1,3-thiazol-2-ylurea", "O=C(NC1=CC=CC=C1)NC1=NC=CS1");
    same("2,2,2-trifluoroethyl dichlorophosphite", "FC(F)(F)COP(Cl)Cl");
    same("isopropyl(pyridin-2-yl)ketone", "CC(C)C(=O)C1=CC=CC=N1");
    same("4-Methylphenyl(methyl)di-fluorosilane", "CC1=CC=C(C=C1)[Si](C)(F)F");
    same("Sulfoximine, N-methyl-S-phenyl-S-2-thienyl-", "CN=S(=O)(C1=CC=CC=C1)C1=CC=CS1");
}

#[test]
fn oxa_chains_before_a_linker() {
    same("3,6-dioxaoctan-1-yloxybenzene", "CCOCCOCCOC1=CC=CC=C1");
    same("2-(3-oxapentyloxy)phenol", "CCOCCOC1=CC=CC=C1O");
    same("2-(3,6,9,12,15-Pentaoxahentriacontan-1-yloxy)aniline", "CCCCCCCCCCCCCCCCOCCOCCOCCOCCOCCOC1=CC=CC=C1N");
    same("4-(1,3-oxazol-2-ylthio)phenol", "OC1=CC=C(SC2=NC=CO2)C=C1");
}

#[test]
fn located_diesters_and_ammonium_nitrogen() {
    same("1-Benzyl 4-methyl N-(tert-butoxycarbonyl)-N-methyl-L-aspartate", "CC(C)(C)OC(=O)N(C)[C@@H](CC(=O)OC)C(=O)OCC1=CC=CC=C1");
    same("1-Ethyl 6-tert-butyl 2,4-dihydroxyadipate", "CCOC(=O)C(O)CC(O)CC(=O)OC(C)(C)C");
    same("N-benzyl-N,N-dimethyl-N-phenylammonium", "C[N+](C)(CC1=CC=CC=C1)C1=CC=CC=C1");
    assert!(name2struct::parse("methylene trimethylammonium chloride").is_err());
    same("benzylidene chloride", "ClC(Cl)C1=CC=CC=C1");
}

#[test]
fn located_diesters_of_substituted_phthalates() {
    same("1-(2-chloroethyl) 4-methyl 2-aminoterephthalate", "COC(=O)C1=CC(N)=C(C=C1)C(=O)OCCCl");
    same("1-(propan-2-yl) 2-methyl 3-nitrophthalate", "COC(=O)C1=C(C=CC=C1[N+](=O)[O-])C(=O)OC(C)C");
    same("1-methyl 4-octyl terephthalate", "CCCCCCCCOC(=O)C1=CC=C(C=C1)C(=O)OC");
    same("1-(2-methoxyethyl) 3-methyl 5-nitroisophthalate", "COCCOC(=O)C1=CC(=CC(=C1)[N+](=O)[O-])C(=O)OC");
}

#[test]
fn partial_ester_salts_and_perfluoro_brackets() {
    same("4-(2,4-Dichlorobenzyl)piperazine-1,2-dicarboxylic acid 1-tert-butyl ester hydrochloride", "CC(C)(C)OC(=O)N1CCN(CC1C(=O)O)CC1=C(Cl)C=C(Cl)C=C1.Cl");
    same("(S)-2,5-dihydropyrrole-1,2-dicarboxylic acid 1-benzyl ester 2-methyl ester hydrochloride", "COC(=O)[C@@H]1C=CCN1C(=O)OCC1=CC=CC=C1.Cl");
    same("Perfluoro(methylcyclohexane)", "FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F");
    same("phenyl (6-quinoxalinyl)methanone", "O=C(C1=CC=CC=C1)C1=CC2=NC=CN=C2C=C1");
    same("2-aminoethanol-HCl salt", "NCCO.Cl");
    same("2-ethyl-1,3-dihydro-2-benzotellurophen-2-ium", "CC[Te+]1CC2=CC=CC=C2C1");
}

#[test]
fn split_ring_words_and_loose_groups() {
    same("1-(3,5-bistrifluoromethylphenyl)urea", "NC(=O)NC1=CC(=CC(=C1)C(F)(F)F)C(F)(F)F");
    same("2-(1-benzo-furan-2-yl)aniline", "NC1=CC=CC=C1C1=CC2=CC=CC=C2O1");
    same("iso-quinoline-1-carboxamide", "NC(=O)C1=NC=CC2=CC=CC=C12");
    same("2-4-pyridyl-1,3-thiazole-5-carboxylic acid", "OC(=O)C1=CN=C(S1)C1=CC=NC=C1");
    same("Phenylisopropyl acrylate", "CC(C)(C1=CC=CC=C1)OC(=O)C=C");
    same("Cyclohexyltrifluoromethylsilane", "C1CCC(CC1)[SiH2]C(F)(F)F");
    same("1-Ethyl-1-methylpiperidinium bis(fluorosulphonyl)imide", "CC[N+]1(C)CCCCC1.O=S(=O)(F)[N-]S(=O)(=O)F");
}

#[test]
fn loose_marks_do_not_change_the_structure() {
    same("N-(3-acetamidophenyl)-3-amino-2, 2-dimethyl-3-sulfanylidenepropanamide", "CC(=O)NC1=CC(=CC=C1)NC(=O)C(C)(C)C(=S)N");
    same("3-[[[2-(aminomethyl)cyclopentyl]-methylamino]methyl]-1H-quinoxalin-2-on", "CN(CC1=NC2=CC=CC=C2NC1=O)C3CCCC3CN");
    same("4-[[[2-(Cyclopropylamino)-2-oxoethyl]-methylaminocarbonyl]-propan-2-ylamino]butanoic acid", "CC(C)N(CCCC(=O)O)C(=O)N(C)CC(=O)NC1CC1");
    same("5-[(3-methyl-1,2,4-thiadiazol-5-yl)sulfanyl]-1,3,4-thiadiazol-2-yl cyclopropyl amine", "CC1=NSC(=N1)SC2=NN=C(S2)NC3CC3");
    same("N-[(para-chlorophenyl)methyl]acetamide", "CC(=O)NCC1=CC=C(Cl)C=C1");
    assert!(name2struct::parse("15(R)-15-methyl Prostaglandin D2").is_ok());
    same("3(R)-N-methyloxolane-3-carboxamide", "CNC(=O)[C@@H]1CCOC1");
    same("[1,2,3]Thiadiazole\u{2010}4\u{2010}carboxylic acid {[(benzo[1,3]dioxol\u{2010}5\u{2010}ylmethyl)\u{2010}carbamoyl]\u{2010}methyl}\u{2010}p\u{2010}tolyl\u{2010}amide", "CC1=CC=C(C=C1)N(CC(=O)NCC2=CC3=C(C=C2)OCO3)C(=O)C4=CSN=N4");
}

#[test]
fn word_order_and_stereo_block_forms() {
    for n in ["(2R,3R) 3-methyl-2-phenyloxolane", "[2R,3R]-3-methyl-2-phenyloxolane", "2R,3R-3-methyl-2-phenyloxolane"] {
        same(n, "C[C@@H]1CCO[C@H]1C1=CC=CC=C1");
    }
    for n in ["5-chloropyridine-3-carboxylic acid ethyl-ester", "ethyl ester of 5-chloropyridine-3-carboxylic acid", "5-Chloropyridine-3-carboxylic Acid, Ethyl Ester"] {
        same(n, "CCOC(=O)C1=CC(Cl)=CN=C1");
    }
    same("2-Thiophenecarboxylic Acid, 2-pentyl Ester", "CCCC(C)OC(=O)C1=CC=CS1");
    same("5-chloropyridine-3-carboxylic acid nitrile", "N#CC1=CC(Cl)=CN=C1");
    same("N-(4-aminocyclohexyl)acetamide x HCl", "CC(=O)NC1CCC(N)CC1.Cl");
    same("2-[[1-[1-(4-Methoxyanilino)-1-oxopropan-2-yl]azepan-4-yl]-methylamino]acetic acid (hydrochloride)", "CC(C(=O)NC1=CC=C(C=C1)OC)N2CCCC(CC2)N(C)CC(=O)O.Cl");
}

#[test]
fn n_prefix_between_ring_prefixes_of_an_ylamine() {
    same("5-chloro-N-methylpyridin-2-ylamine", "CNC1=NC=C(Cl)C=C1");
    same("6-(3-fluorophenyl)sulfanyl-N,2,5-trimethylpyrimidin-4-ylamine", "CNC1=C(C)C(SC2=CC(F)=CC=C2)=NC(C)=N1");
    same("5-chloro-N-(4-methylphenyl)sulfanylpyridin-3-ylamine", "CC1=CC=C(C=C1)SNC1=CC(Cl)=CN=C1");
    same("2-Propyl-6-phenoxypyrimidin-4-ylamine", "CCCC1=NC(N)=CC(OC2=CC=CC=C2)=N1");
    same("4-methylsulfonyl-N-(2-morpholin-4-ylethyl)isoquinolin-1-ylamine", "CS(=O)(=O)C1=CN=C(C2=CC=CC=C21)NCCN3CCOCC3");
    same("6-(2,5-dimethylphenyl)sulfanyl-N-methyl-5-propan-2-ylpyrimidin-4-ylamine", "CNC1=C(C(C)C)C(SC2=C(C)C=CC(C)=C2)=NC=N1");
}
