//! 個々の読みの回帰テスト。期待値は OPSIN と PubChem が一致する構造 (InChI で比べる)。

fn same(name: &str, want: &str) {
    let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
    let (a, b) = (molrs::inchi::inchi_of(&got).unwrap(), molrs::inchi::inchi_of(want).unwrap());
    assert_eq!(a, b, "{name}: got {got}, want {want}");
}

#[test]
fn replacement_locant_belongs_to_the_ring_substituent() {
    same("2-azaspiro[3.3]heptan-6-ylbenzene", "C1NCC12CC(C2)C2=CC=CC=C2");
    same("3-azabicyclo[3.1.0]hexan-6-ylbenzene", "C12CNCC2C1C1=CC=CC=C1");
    same("[2-azaspiro[3.3]heptan-6-ylidene(phenyl)methyl]benzene", "C1NCC12CC(=C(C3=CC=CC=C3)C3=CC=CC=C3)C2");
    same("4-[2-adamantylidene(phenyl)methyl]phenol", "OC1=CC=C(C=C1)C(=C1C2CC3CC1CC(C3)C2)C1=CC=CC=C1");
}

#[test]
fn purine_bases_take_substituents_at_n9() {
    same("9-methylxanthine", "CN1C=NC2=C1NC(=O)NC2=O");
    same("9-methylguanine", "CN1C=NC2=C1N=C(N)NC2=O");
    same("9-methyladenine", "CN1C=NC2=C(N)N=CN=C21");
}

#[test]
fn bare_terminal_sulfonyl_is_a_double_bond() {
    same("1-sulfonylheptane", "CCCCCCC=S(=O)=O");
}

#[test]
fn gem_suffix_on_a_mancude_carbon() {
    same("6-methyl-7-nitro-2-(trifluoromethyl)benzo[h][1,6]naphthyridine-5,5-diol", "CN1C(C=2C=CC(=NC2C2=C1C(=CC=C2)[N+](=O)[O-])C(F)(F)F)(O)O");
}

#[test]
fn locant_before_a_nested_prefix_on_a_monosubstituted_cycloalkane() {
    same("3-chloropropoxycyclobutane", "ClCCCOC1CCC1");
    same("2-iodoethoxycyclopropane", "ICCOC1CC1");
    same("1-fluoropropoxycyclohexane", "FC(CC)OC1CCCCC1");
}

#[test]
fn acyl_alkyl_prefix_on_an_amine_is_nested() {
    same("Benzylamine, N-benzoylmethyl-N-(2-chloroethyl)-", "C(C1=CC=CC=C1)(=O)CN(CCCl)CC1=CC=CC=C1");
    same("N-acetylmethylamine", "CC(=O)NC");
}

#[test]
fn thioxanthene_is_not_thio_plus_xanthene() {
    same("N,N-diallylthioxanthene-9-propylamine", "C(C=C)N(CCCC1C2=CC=CC=C2SC=2C=CC=CC12)CC=C");
    same("selenoxanthen-9-one", "O=C1C2=CC=CC=C2[Se]C2=CC=CC=C12");
}

#[test]
fn bracketed_prefix_then_benzyl_on_amino_both_on_n() {
    same("2-[(phenylsulfonyl)benzylamino]benzoic acid", "C1(=CC=CC=C1)S(=O)(=O)N(C1=C(C(=O)O)C=CC=C1)CC1=CC=CC=C1");
    // CAS の `[(R-sulfonyl)methylamino]` は N-メチル (PubChem の N-メチルスルホンアミド 125 件が一致)
    same("2-[(phenylsulfonyl)methylamino]benzoic acid", "C1(=CC=CC=C1)S(=O)(=O)N(C)C1=C(C(=O)O)C=CC=C1");
}

#[test]
fn older_fusion_and_retained_substituent_forms() {
    same("dibenzo[a,d]cyclohepten-5-one", "O=C1C2=CC=CC=C2C=CC2=CC=CC=C12");
    same("2-(4,4-dimethyloxazolin-2-yl)benzoic acid", "CC1(C)COC(=N1)C1=CC=CC=C1C(=O)O");
    same("N-(4-chloro-L-phenylalanyl)glycine", "N[C@@H](CC1=CC=C(Cl)C=C1)C(=O)NCC(=O)O");
    same("6-chloro-3,4-dihydro-2H-(1,3)oxazino(5,6-h)quinoline", "N1=CC=CC2=C(C=C3C(=C12)OCNC3)Cl");
}

#[test]
fn pubchem_spacing_and_hyphen_quirks() {
    same("4-(6-chloropyridazine-3-amido)benzoic acid", "OC(=O)C1=CC=C(NC(=O)C2=NN=C(Cl)C=C2)C=C1");
    same("4(aminomethyl)phenol", "NCC1=CC=C(O)C=C1");
    same("4-[4-(bromomethyl) benzoyl]phenol", "OC1=CC=C(C=C1)C(=O)C1=CC=C(CBr)C=C1");
    same("4,6-bis (1,1-dimethylethyl)phenol", "OC1=CC=C(C=C1C(C)(C)C)C(C)(C)C");
    same("(S)-methyl-2-amino-3-phenylpropanoate", "COC(=O)[C@@H](N)CC1=CC=CC=C1");
}

#[test]
fn cas_trivalent_linkers_and_open_multiplication() {
    same("Ethanol, 2,2',2''-nitrilotris-", "OCCN(CCO)CCO");
    same("Ammonium, (2-butynylene)bis(triethyl-, dichloride", "CC[N+](CC)(CC)CC#CC[N+](CC)(CC)CC.[Cl-].[Cl-]");
    same("3-quinuclidinol", "OC1CN2CCC1CC2");
    same("Quinuclidine, 3-(2-imidazolinyl)-", "C1CN2CCC1C(C2)C1=NCCN1");
}

#[test]
fn gonane_and_its_alpha_beta_descriptors() {
    same("13-ethylgon-4-en-3-one", "C(C)[C@]12CCC[C@H]2[C@H]2[C@H](CC1)[C@H]1CCC(C=C1CC2)=O");
    same("14beta-gonane", "C1C[C@H]2CC[C@H]3[C@@H](CCC4CCCC[C@H]34)[C@H]2C1");
    same("Gona-1,3,5,7,9-pentaen-17-one, 13-ethyl-3-hydroxy-, (13alpha)-", "CC[C@@]12CCC3=C([C@@H]1CCC2=O)C=CC4=C3C=CC(=C4)O");
}

#[test]
fn cas_front_locants_on_a_steroid_are_the_double_bonds() {
    same("4-androstene-3,17-dione", "C[C@@]12C(CC[C@H]1[C@@H]1CCC3=CC(CC[C@@]3([C@H]1CC2)C)=O)=O");
    same("1,3,5(10)-estratriene-16-one", "C[C@@]12CC(C[C@H]1[C@@H]1CCC=3C=CC=CC3[C@H]1CC2)=O");
}

#[test]
fn ester_word_locants_and_cas_ol_esters() {
    same("[1,1'-Biphenyl]-4-ol, 4'-fluoro-, 4-acetate", "CC(=O)OC1=CC=C(C=C1)C1=CC=C(C=C1)F");
    same("1-benzyl 6-tert-butyl 4a-ethyl hexahydro-1H-pyrrolo[3,4-b]pyridine-1,4a,6(2H)-tricarboxylate", "N1(C2C(CCC1)(CN(C2)C(=O)OC(C)(C)C)C(=O)OCC)C(=O)OCC1=CC=CC=C1");
}

#[test]
fn benzo_heteromonocycle_fusion_prefixes() {
    same("6,7,8,10-tetrahydro-5H-[1,3]benzodioxolo[5,6-b]quinolin-9-one", "O1COC=2C1=CC1=C(NC=3CCCC(C3C1)=O)C2");
    same("[1,3]benzothiazolo[3,2-a]pyridine", "C1C=CC=C2N1C1=C(S2)C=CC=C1");
    same("[1,4]benzodioxino[2,3-a]carbazole", "C1=CC=CC2=C1OC=1C(=CC=C3C4=CC=CC=C4NC13)O2");
}

#[test]
fn azobis_phosphinidene_linkers_and_oxanthrene() {
    same("2,2'-azobis(2-methylpropanenitrile)", "CC(C)(C#N)N=NC(C)(C)C#N");
    same("4,4'-azodibenzoic acid", "OC(=O)c1ccc(cc1)N=Nc1ccc(cc1)C(O)=O");
    same("Benzenamine, 2,2'-(phenylphosphinidene)bis-", "Nc1ccccc1P(c1ccccc1)c1ccccc1N");
    same("2,3,7,8-tetrachlorooxanthrene", "ClC1=CC=2OC3=CC(=C(C=C3OC2C=C1Cl)Cl)Cl");
}

#[test]
fn o_locant_ester_word_with_its_own_yl_locant() {
    same("1-O-(1-adamantyl) 2-O-methyl oxalate", "COC(=O)C(=O)OC12CC3CC(C1)CC(C3)C2");
    same("1-O-(2-methyl-2-adamantyl) 5-O-methyl pentanedioate", "COC(=O)CCCC(=O)OC1(C)C2CC3CC1CC(C3)C2");
}

#[test]
fn oxaldehydoyl_and_oxalo() {
    same("N-glyoxyloylglycine", "C(C=O)(=O)NCC(=O)O");
    same("4-oxalocyclohexanecarboxylic acid", "C(=O)(C(=O)O)C1CCC(CC1)C(=O)O");
}

#[test]
fn mandelic_caffeic_lanthanides() {
    same("2,4-Dichloro-6-methylmandelic acid", "ClC1=C(C(C(=O)O)O)C(=CC(=C1)Cl)C");
    same("caffeic acid phenethyl ester", "C(CC1=CC=CC=C1)OC(\\C=C\\C1=CC(O)=C(O)C=C1)=O");
    same("ethyl ferulate", "C(\\C=C\\C1=CC(OC)=C(O)C=C1)(=O)OCC");
    same("Thulium hydroxide", "[OH-].[Tm+3].[OH-].[OH-]");
    same("1,2-Benzoisothiazol-3-yl methyl ketone", "CC(=O)C1=NSC2=C1C=CC=C2");
}

#[test]
fn cas_inverted_parent_with_only_an_oxide_word() {
    same("1,2,3-Oxathiazin-4(3H)-one, 2,2-dioxide", "O1S(NC(C=C1)=O)(=O)=O");
    same("Pyridine, 1-oxide", "[O-][n+]1ccccc1");
}

#[test]
fn cas_ethylene_after_bracketed_prefix_and_isovaline() {
    same("Ethylene, 1,1-diphenyl-2-(p-fluorophenyl)-", "C(=CC1=CC=C(C=C1)F)(C1=CC=CC=C1)C1=CC=CC=C1");
    same("N-acetylisovaline", "CCC(C)(NC(C)=O)C(=O)O");
}

#[test]
fn cas_alkanol_ester_with_trailing_salt_and_mononitrate() {
    same("Ethanol, 2-(2-(4-(p-chloro-alpha-phenylbenzyl)-1-piperazinyl)ethoxy)-, 3,4,5-trimethoxybenzoate, dihydrochloride", "Cl.Cl.COC=1C=C(C(=O)OCCOCCN2CCN(CC2)C(C2=CC=C(C=C2)Cl)C2=CC=CC=C2)C=C(C1OC)OC");
    same("Benzamidine, m-chloro-, mononitrate", "[N+](=O)(O)[O-].ClC=1C=C(C(=N)N)C=CC1");
}

#[test]
fn unbracketed_alkyls_before_silyl_belong_to_the_silyl() {
    same("tert-butyldimethylsilyloxybenzene", "CC(C)(C)[Si](C)(C)Oc1ccccc1");
    same("1-Cyclohexyldimethylsilyloxydecane", "C1(CCCCC1)[Si](OCCCCCCCCCC)(C)C");
    same("4-tert-butyldimethylsilyloxybutanol", "OCCCCO[Si](C)(C)C(C)(C)C");
    same("dimethylphenylsilylmethanol", "OC[Si](C)(C)c1ccccc1");
    same("trimethylpropoxysilane", "C[Si](C)(C)OCCC");
}

#[test]
fn unlocanted_prefix_on_benzyl_goes_to_alpha_when_it_fits() {
    same("phenoxybenzyl alcohol", "O(C1=CC=CC=C1)C(C1=CC=CC=C1)O");
    same("Dibenzyloxybenzyl alcohol", "C1=CC=C(C=C1)COC(C2=CC=CC=C2)(O)OCC3=CC=CC=C3");
    same("pentafluorobenzyl bromide", "BrCc1c(F)c(F)c(F)c(F)c1F");
    same("4-chlorobenzyl alcohol", "OCc1ccc(Cl)cc1");
}

#[test]
fn pubchem_k_n_prime_locant_is_the_amine_on_k_prime() {
    same("3-N'-phenyl-9,9'-spirobi[fluorene]-3,3'-diamine", "C1=CC(=CC=2C3=CC=CC=C3C3(C12)C1=CC=CC=C1C=1C=C(C=CC31)NC1=CC=CC=C1)N");
}

#[test]
fn primed_ester_word_locants_and_cas_alpha_ester() {
    same("Benzenepropanol, 4-hydroxy-3-methoxy-, alpha-acetate", "CC(=O)OCCCC1=CC(=C(C=C1)O)OC");
    same("1'-Tert-butyl 6A-methyl hexahydro-1H-spiro[cyclopenta[C]pyrrole-4,4'-piperidine]-1',6A-dicarboxylate", "N1CC2(C(C1)C1(CC2)CCN(CC1)C(=O)OC(C)(C)C)C(=O)OC");
}

#[test]
fn dioxime_multiplier_and_cas_salt_then_oxime() {
    same("terephthalaldehyde dioxime", "C(C1=CC=C(C=NO)C=C1)=NO");
    same("cyclohexane-1,2-dione dioxime", "C1(C(CCCC1)=NO)=NO");
    same("benzil monoxime", "C1(=CC=CC=C1)C(C(=O)C1=CC=CC=C1)=NO");
    same("Pyridinium, 1,1'-pentamethylenebis(4-formyl-, diiodide, dioxime", "[N+]1(=CC=C(C=C1)C=NO)CCCCC[N+]1=CC=C(C=C1)C=NO.[I-].[I-]");
    same("Benzoyl chloride phenylhydrazone", "ClC(=NNc1ccccc1)c1ccccc1");
}

#[test]
fn element_locant_on_a_multiplied_prefix_belongs_to_the_nested_acyl() {
    same("N-pentadecafluorooctanoylglycine", "OC(=O)CNC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F");
    same("N,N-dimethylmethoxyacetamide", "COCC(=O)N(C)C");
}

#[test]
fn unbracketed_hetero_locants_after_fusion_descriptor_benzothiopyrano_amidoxime() {
    same("2H,3H-benzo[e]1,4-thiazin-4-yl 4-fluorophenyl ketone", "C(=O)(N1CCSC2=C1C=CC=C2)C1=CC=C(C=C1)F");
    same("2H,3H,4H-benzo[b]1,4-dioxepin-7-yl 4-chlorophenyl ketone", "C(=O)(C1=CC2=C(OCCCO2)C=C1)C1=CC=C(C=C1)Cl");
    same("5H-[1]benzothiopyrano[2,3-b]pyridin-5-one", "N1=C2C(=CC=C1)C(C1=CC=CC=C1S2)=O");
    same("benzamidoxime", "C(C1=CC=CC=C1)(=NO)N");
}

#[test]
fn unlocanted_sulfonyl_on_anilino_goes_to_n() {
    same("2-[4-chloro(methylsulfonyl)anilino]acetic acid", "C(C(=O)O)N(C1=CC=C(C=C1)Cl)S(=O)(=O)C");
    same("2-(4-chloroanilino)acetic acid", "OC(=O)CNc1ccc(Cl)cc1");
}

#[test]
fn stilbene_suffixes_and_unspecified_ez() {
    same("4,4'-diaminostilbene-2,2'-disulfonic acid", "NC=1C=C(C(=CC1)C=CC=1C(=CC(=CC1)N)S(=O)(=O)O)S(=O)(=O)O");
    same("stilbene-4-carboxylic acid", "C1(=CC=C(C=C1)C(=O)O)C=CC1=CC=CC=C1");
    same("(2S,4EZ)-4-(methoxyimino)pyrrolidine-2-carboxylic acid", "CON=C1C[C@H](NC1)C(=O)O");
    same("(E/Z)-but-2-ene", "CC=CC");
}

#[test]
fn unlocanted_acyl_on_aromatic_amino_acid_goes_to_alpha_n_and_lowercase_fischer() {
    same("acetyl-L-phenylalanine", "C(C)(=O)N[C@@H](CC1=CC=CC=C1)C(=O)O");
    same("nitrotyrosine", "[N+](=O)([O-])NC(CC1=CC=C(C=C1)O)C(=O)O");
    same("Glycyl-N-(4-nitrophenyl)prolinamide", "N1(CCCC1C(=O)NC1=CC=C(C=C1)[N+](=O)[O-])C(CN)=O");
    same("Trimethoxybenzohydrazide", "C(C1=C(C(=C(C=C1)OC)OC)OC)(=O)NN");
    same("d-Alanine, N-acetyl-", "C[C@@H](NC(C)=O)C(=O)O");
    same("Isonipecotic acid, N-isobutoxycarbonyl-, pentadecyl ester", "C(C(C)C)OC(=O)N1CCC(C(=O)OCCCCCCCCCCCCCCC)CC1");
    same("L-allylglycine", "C=CC[C@H](N)C(=O)O");
}

#[test]
fn stibine_arsine_chalcogenides_terminal_ketone_and_ethan2yl() {
    same("Stibine oxide, triphenyl-", "C1(=CC=CC=C1)[Sb](C1=CC=CC=C1)(C1=CC=CC=C1)=O");
    same("Arsine sulfide, dimethylphenyl-", "C[As](C1=CC=CC=C1)(C)=S");
    same("1,8-Dichlorooctanone", "ClCC(CCCCCCCl)=O");
    same("1-hydroxypropanone", "OCC(C)=O");
    same("1-phenylbutanone", "C(CCC)(=O)C1=CC=CC=C1");
    same("2-Ethylhexyldichlorosilane", "C(C)C(C[SiH](Cl)Cl)CCCC");
    same("2-Ethylbutylidenephosphane", "C(C)C(C=P)CC");
}

#[test]
fn benzanilide_numbering_phosphinylidene_thiomorpholinyl_polyacid_salt() {
    same("4-nitrobenzanilide", "[N+](=O)([O-])C1=CC=C(C(=O)NC2=CC=CC=C2)C=C1");
    same("Pyridine, 2,2'-(phenylphosphinylidene)bis-", "C1(=CC=CC=C1)P(=O)(C1=NC=CC=C1)C1=NC=CC=C1");
    same("4-(4-thiomorpholinylmethyl)aniline", "N1(CCSCC1)CC1=CC=C(N)C=C1");
    same("Glycine, N,N-bis(carboxymethyl)-, dilithium salt", "[Li+].[Li+].C(=O)([O-])CN(CC(=O)O)CC(=O)[O-]");
    same("trisodium citrate", "[Na+].[Na+].[Na+].C(C(CC(=O)[O-])(C(=O)[O-])O)C(=O)[O-]");
}

#[test]
fn hydrocarbyl_groups_on_silicon_are_siblings() {
    same("Hydrazine, 2-(butylmethylphenylsilyl)-1,1-dimethyl-", "C(CCC)[Si](NN(C)C)(C1=CC=CC=C1)C");
    same("Ethylamine, 2-(p-chlorophenylmethylphenylsiloxy)-N,N-diethyl-", "CCN(CC)CCO[Si](C)(C1=CC=CC=C1)C2=CC=C(C=C2)Cl");
    same("Benzene, (chlorohexylmethylsilyl)-", "C[SiH](CCCCCCCl)C1=CC=CC=C1");
    same("methylphenylsilane", "C[SiH2]C1=CC=CC=C1");
}

#[test]
fn organolithium_grignard_ionic_and_substituent_synonyms() {
    same("butyllithium", "[Li+].[CH2-]CCC");
    same("Lithium, 1-pentadecynyl-", "[Li+].CCCCCCCCCCCCCC#[C-]");
    same("phenylmagnesium bromide", "[Mg+2].[Br-].[C-]1=CC=CC=C1");
    same("Magnesium, chloro[2-(1,3-dioxolan-2-yl)ethyl]-", "[CH2-]CC1OCCO1.[Mg+2].[Cl-]");
    same("lithium acetate", "[Li+].CC(=O)[O-]");
    same("tetrahydrofurfuryloxybenzene", "C(C1CCCO1)OC1=CC=CC=C1");
    same("sec-butoxycarbonylaminobenzene", "C(C)(CC)OC(=O)NC1=CC=CC=C1");
    same("pivalyl chloride", "C(C(C)(C)C)(=O)Cl");
    same("triflylbenzene", "S(=O)(=O)(C(F)(F)F)C1=CC=CC=C1");
    same("beta-naphthyloxyacetic acid", "C1=C(C=CC2=CC=CC=C12)OCC(=O)O");
    same("acetonylbenzene", "C(C(=O)C)C1=CC=CC=C1");
    same("phenylglyoxylyl chloride", "C1(=CC=CC=C1)C(C(=O)Cl)=O");
}

#[test]
fn ratio_in_name_order_hemihydrate_and_trivial_names() {
    same("glycine hydrochloride (2:1)", "Cl.NCC(=O)O.NCC(=O)O");
    same("glycine hemihydrate", "O.NCC(=O)O.NCC(=O)O");
    same("Guanidine, (2-((2-(methylthio)ethyl)amino)ethyl)-, sulfate (2:1)", "N(C(=N)N)CCNCCSC.N(C(=N)N)CCNCCSC.OS(=O)(=O)O");
    same("3-methyl-1,3-thiazol-2(3H)-ylidenamine", "CN1C(SC=C1)=N");
    same("5-sulfamylbenzyl alcohol", "OCC1=CC=CC(=C1)S(=O)(=O)N");
    same("tetralin", "C1CCCC2=CC=CC=C12");
    same("N-carbobenzyloxyglycine", "C(=O)(OCC1=CC=CC=C1)NCC(=O)O");
    same("Tiglic Anhydride", "C(\\C(\\C)=C\\C)(=O)OC(\\C(\\C)=C\\C)=O");
    same("p-toluenesulfonhydrazide", "CC1=CC=C(C=C1)S(=O)(=O)NN");
    same("spermine", "NCCCNCCCCNCCCN");
    same("maleimide", "C1(C=CC(N1)=O)=O");
}

#[test]
fn benzhydryl_amyl_methylene_labels_thenyl_silanediol_cas_1_acetate() {
    same("2,3,4,5,6-Pentafluorobenzhydryl alcohol", "OC(C1=C(C(=C(C(=C1F)F)F)F)F)C1=CC=CC=C1");
    same("Benzyl 5-Bromoamyl Ether", "O(CC1=CC=CC=C1)CCCCCBr");
    same("5-chloro-2-thenylamine", "NCC1=CC=C(S1)Cl");
    same("1,1-dimethylsilanediol", "C[Si](C)(O)O");
    same("1-(5-Hydroxy-2-phenylpentan-2-yl)oxysilylbut-2-en-1-one", "CC=CC(=O)[SiH2]OC(C)(CCCO)C1=CC=CC=C1");
    same("Cyclohexanol, 1-acetate", "CC(=O)OC1CCCCC1");
}

#[test]
fn multiplied_methanone_charged_ring_group_alcohol_ester_word() {
    same("(1,4-phenylene)bis(phenylmethanone)", "O=C(C1=CC=CC=C1)C1=CC=C(C=C1)C(=O)C1=CC=CC=C1");
    same("4-(1,3-thiazol-3-ium-3-ylmethyl)aniline", "NC1=CC=C(C=C1)C[N+]1=CSC=C1");
    same("4-Hydroxybenzyl alcohol 2-naphthoate", "C1=C(C=CC2=CC=CC=C12)C(=O)OCC1=CC=C(C=C1)O");
    same("Phenethyl alcohol, m-chloro-, acetate", "CC(=O)OCCC1=CC(=CC=C1)Cl");
    same("Silanol, 1,1,1-triethyl-, 1-acetate", "CC(=O)O[Si](CC)(CC)CC");
}

#[test]
fn isotope_on_characteristic_carbon_and_nested_aminoacyl_stereo() {
    same("3-iodo(13C)benzonitrile", "C1=CC(=CC(=C1)I)[13C]#N");
    same("N-hexyl-4-methoxy(14C)benzamide", "CCCCCCN[14C](=O)C1=CC=C(C=C1)OC");
    same("N-glycylglycine", "NCC(=O)NCC(=O)O");
    same("N-[N-acetyl-L-alanyl]glycine", "CC(=O)N[C@@H](C)C(=O)NCC(=O)O");
    same("Glycine, N-(1-(1-((phenylmethoxy)carbonyl)-L-prolyl)-L-prolyl)-", "C(=O)(O)CNC(=O)[C@@H]1CCCN1C(=O)[C@@H]1CCCN1C(=O)OCC1=CC=CC=C1");
    same("Anisyl isovalerate", "CC(C)CC(=O)OCC1=CC=C(C=C1)OC");
}

#[test]
fn substituted_phenylene_and_unprimed_unit_locants() {
    same("(2-methyl-1,4-phenylene)bis(methanol)", "OCC1=CC(C)=C(CO)C=C1");
    same("Acetamide, N,N'-(2-methyl-5-nitro-1,4-phenylene)bis-", "CC(=O)NC1=CC(=C(C=C1C)NC(C)=O)[N+](=O)[O-]");
    same("(2,3,5,6-Tetramethyl-1,4-phenylene)diboronic acid", "B(O)(O)C1=C(C)C(C)=C(B(O)O)C(C)=C1C");
    same("Urea, 1,3-(4-methyl-1,3-phenylene)bis(2-thio-", "CC1=C(C=C(C=C1)NC(=S)N)NC(=S)N");
}

#[test]
fn bracketed_assembly_indicated_h_and_propiolic() {
    same("4-Ethyl-1'-methyl-1-phenyl[3,4'-bi-1H-pyrazol]-5-amine", "CCC1=C(N(N=C1C1=CN(N=C1)C)C1=CC=CC=C1)N");
    same("Methyl 3-(4-formylphenyl)propiolate", "COC(=O)C#CC1=CC=C(C=C1)C=O");
}

#[test]
fn glycol_trivial_names() {
    same("Neopentyl glycol dicaprylate", "CCCCCCCC(=O)OCC(C)(C)COC(=O)CCCCCCC");
    same("Hexamethylene glycol dibenzyl ether", "C(CCCOCC1=CC=CC=C1)CCOCC1=CC=CC=C1");
}

#[test]
fn cas_lowercase_n_locant_and_alcohol_alkyl_ether() {
    same("Sarcosine, n-pentafluorobenzoyl-, octyl ester", "CN(CC(=O)OCCCCCCCC)C(=O)C1=C(F)C(F)=C(F)C(F)=C1F");
    same("Aniline, n-isobutyl-2-tert-butyl-", "CC(C)CNC1=CC=CC=C1C(C)(C)C");
    same("2,5-Difluorobenzyl alcohol, n-pentyl", "CCCCCOCC1=C(C=CC(=C1)F)F");
    same("Butyric acid, n-butyl ester", "CCCCOC(=O)CCC");
}

#[test]
fn cholesteryl_coniferyl_hydriodide_ditosylate() {
    same("Coniferyl ethyl ether", "CCOC/C=C/C1=CC(=C(C=C1)O)OC");
    same("Pyridine, 4-(phenylthio)-, hydriodide", "I.C1=CC=C(C=C1)SC1=CC=NC=C1");
    same("4,6-Ditertbutylaminophenol", "CC(C)(C)NC1=CC(=C(C=C1)O)NC(C)(C)C");
    same("cholesteryl acetate", "CC(=O)O[C@H]1CC[C@@]2([C@H]3CC[C@]4([C@H]([C@@H]3CC=C2C1)CC[C@@H]4[C@H](C)CCCC(C)C)C)C");
}

#[test]
fn acid_hydrazide_locant_list_and_ester_word_stereo() {
    same("benzoic acid N'-acetyl-N'-isopropyl-hydrazide", "CC(=O)N(NC(=O)C1=CC=CC=C1)C(C)C");
    same("(S)-1-tert-butyl 2-methyl pyrrolidine-1,2-dicarboxylate", "COC(=O)[C@@H]1CCCN1C(=O)OC(C)(C)C");
    same("4-ethyl 4'-hydroxy-[1,1'-biphenyl]-4-carboxylate", "CCOC(=O)C1=CC=C(C=C1)C1=CC=C(O)C=C1");
    same("2-methylpropyl 3-chlorobenzoate", "CC(C)COC(=O)C1=CC(Cl)=CC=C1");
}

#[test]
fn element_locant_parens_cas_ez_benzimidamide_indanone() {
    same("Glycine, N-cyclohexyl-N-(9Z)-9-octadecen-1-yl-", "N(CC(=O)O)(C1CCCCC1)CCCCCCCC/C=C\\CCCCCCCC");
    same("2-Hydroxy-6-methoxybenzimidamide hydrochloride", "Cl.C1(=C(C=CC=C1OC)O)C(N)=N");
    same("2-methyl-1-indanone", "CC1CC2=CC=CC=C2C1=O");
    same("3-ethyl-1,3-benzoselenazol-3-ium", "CC[N+]1=C[Se]C2=CC=CC=C21");
    same("4'-Benzyloxy-biphenyl-3,4-dicarboxylic acid bis-(3-benzyloxypropyl)ester", "C1(=CC(=C(C=C1)C(=O)OCCCOCC1=CC=CC=C1)C(=O)OCCCOCC1=CC=CC=C1)C1=CC=C(C=C1)OCC1=CC=CC=C1");
}

#[test]
fn capitalised_class_words_and_hcl() {
    same("3-(2-Bromo-cyclopent-1-enyl)benzoic Acid Ethyl Ester", "CCOC(=O)C1=CC=CC(=C1)C1=C(Br)CCC1");
    same("pyridine 2HCl", "Cl.Cl.C1=CC=NC=C1");
    same("Benzyl Alcohol", "OCC1=CC=CC=C1");
}

#[test]
fn stacked_leading_stereo() {
    same("(E)-(S)-2-ethoxy-3-phenylpent-3-enoic acid", "C(=O)(O)[C@H](/C(=C/C)C1=CC=CC=C1)OCC");
}

#[test]
fn hw_front_locants_and_bare_e_chain() {
    same("4-thianone", "O=C1CCSCC1");
    same("4,5-thiepanedione", "O=C1CCSCCC1=O");
}

#[test]
fn spiro_conjunctive_bis_hyphen_cumin() {
    same("spiro[4.5]decane-6-acetic acid", "OC(=O)CC1CCCCC11CCCC1");
    same("bicyclo[2.2.1]heptane-2-methanol", "OCC1CC2CCC1C2");
    same("1,1'-(1,4-phenylene)bis-ethanone", "CC(=O)C1=CC=C(C=C1)C(C)=O");
    same("Cuminaldehyde", "CC(C)C1=CC=C(C=O)C=C1");
    same("Mandelanilide", "OC(C(=O)NC1=CC=CC=C1)C1=CC=CC=C1");
}

#[test]
fn cyclosiloxane_numbering_tert_octyl() {
    same("2,2,4,4,6,6-hexamethylcyclotrisiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O1");
    same("4-tert-octylphenol", "OC1=CC=C(C=C1)C(C)(C)CC(C)(C)C");
}

#[test]
fn glued_cycloalkyl_locant_and_cas_bracket_methyl() {
    same("1,1'-[3-(2-cyclopentylpropyl)pentane-1,5-diyl]dibenzene", "C1(=CC=CC=C1)CCC(CCC1=CC=CC=C1)CC(C)C1CCCC1");
    same("Tetrazol-5-amine, 1-(2-methyl-1-naphthyl)methyl-", "CC1=C(C2=CC=CC=C2C=C1)CN1N=NN=C1N");
    same("1,1'-[3-(2-cyclopentylpropyl)-1,5-pentanediyl]bis-cyclohexane", "C1(CCCCC1)CCC(CCC1CCCCC1)CC(C)C1CCCC1");
}

#[test]
fn bracketed_acyl_methylamino_and_bracketed_phosphite() {
    same("2-[(chloroacetyl)methylamino]ethanol", "ClCC(=O)N(CCO)C");
    same("(2,2-Dimethyl-3-phenoxypropyl) dihydrogen phosphite", "P(O)(O)OCC(COC1=CC=CC=C1)(C)C");
}

#[test]
fn one_carbon_carrier_inner_locant() {
    same("2-[(1-oxo-1-phenylmethoxypropan-2-yl)amino]acetic acid", "O=C(C(C)NCC(=O)O)OCC1=CC=CC=C1");
}

#[test]
fn unlocanted_prefix_skips_ring_carbon_named_later() {
    same("cyclohexyl-2-methylphenyl acetate", "CC(=O)OC1=C(C(=CC=C1)C1CCCCC1)C");
}

#[test]
fn cas_peptide_parent_prefixes_and_n_hydrazide() {
    same("Alanine, 3-phenyl-N-tryptophyl-, L-", "C1(=CC=CC=C1)C[C@H](NC(C(N)CC1=CNC2=CC=CC=C12)=O)C(=O)O");
    same("quinoxaline-6-carboxylic acid N-methylhydrazide", "CN(N)C(=O)C=1C=C2N=CC=NC2=CC1");
}

#[test]
fn seleno_linker_and_amine_numbered_prefixes() {
    same("Benzenamine, 4,4'-selenobis-", "NC1=CC=C(C=C1)[Se]C1=CC=C(N)C=C1");
    same("Allylamine, N-ethyl-2-methyl-N-nitroso-", "C(C)N(N=O)CC(=C)C");
    same("Indene-3-ethylamine, 2-benzyl-N,N-diethyl-", "N(CC)(CC)CCC1=C(CC2=CC=CC=C12)CC1=CC=CC=C1");
}

#[test]
fn anthranilic_metal_parents_pyridone() {
    same("N-methylanthranilic acid", "CNC1=CC=CC=C1C(=O)O");
    same("2-Pyridone", "O=C1NC=CC=C1");
    same("triethylaluminium", "CC[Al](CC)CC");
    same("Diisobutylaluminum chloride water", "CC(C)C[Al](CC(C)C)Cl.O");
    same("Gallium, triphenyl-", "C1=CC=C(C=C1)[Ga](C1=CC=CC=C1)C1=CC=CC=C1");
    same("Cyclooct[d]isoxazole, 4,5,8,9-tetrahydro-3-methyl-", "O1N=C(C2=C1CCC=CCC2)C");
}

#[test]
fn cas_alcohol_ester_n_substituted_acid_and_saturated_conjunctive() {
    same("Piperazineethanol, 4-phenyl-, N-methylanthranilate", "C(C1=CC=CC=C1NC)(=O)OCCN1CCN(CC1)C1=CC=CC=C1");
}

#[test]
fn amate_mid_ez_cyclohept_paren() {
    same("methyl malonamate", "COC(=O)CC(N)=O");
    same("Cyclohexene, 3,5,5-trimethyl-3-[2-(trimethylsilyl)-(1E)-vinyl]-1-(trimethylsilyloxy)-", "C1(=CC(CC(C1)(C)C)(C)/C=C/[Si](C)(C)C)O[Si](C)(C)C");
    same("Methanesulfonamide, N-(5,6,7,8,9,10-hexahydrocyclohept(b)indol-4-yl)-1,1,1-trifluoro-", "C(S(=O)(=O)NC=1C=CC=C2C3=C(NC12)CCCCC3)(F)(F)F");
    same("3-p-biphenylylbutan-2-ol", "CC(C(C)C1=CC=C(C=C1)C1=CC=CC=C1)O");
}

#[test]
fn cas_greek_locant_stereo() {
    same("Benzenemethanol, alpha-methyl-, (alphaR)-", "C[C@@H](O)C1=CC=CC=C1");
}

#[test]
fn methyl_parent_one_locant_goes_to_ring() {
    same("(1-phenylmethyl-1H-imidazol-4-ylmethyl)amine", "NCC=1N=CN(C1)CC1=CC=CC=C1");
}

#[test]
fn glued_ester_several_brackets() {
    same("Methyl(5,6,7,8-tetrahydro-2-naphthyloxy){p-[3-(p-chlorophenoxy)propoxy]phenyl}acetate", "C(C(=O)OC)(OC1=CC=2CCCCC2C=C1)C1=CC=C(C=C1)OCCCOC1=CC=C(C=C1)Cl");
}

#[test]
fn cycloalkanoyl_and_bracketed_benzoquinone() {
    same("2-methylcyclohexanoyl chloride", "CC1CCCCC1C(=O)Cl");
    same("4,5-Di-morpholin-4-yl-[1,2]benzoquinone", "C1(C(C=C(C(=C1)N1CCOCC1)N1CCOCC1)=O)=O");
}

#[test]
fn furazane_mesitol_sulfolane_rel_lower() {
    same("3,4-Dimethoxyfurazane", "O1N=C(C(=N1)OC)OC");
    same("mesitol", "Cc1cc(C)c(O)c(C)c1");
    same("3-methylsulfolane", "CC1CCS(=O)(=O)C1");
    same("(1r*,3s*)-3-(Biphenyl-4-yloxy)-cyclohexanol", "[C@@H]1(C[C@H](CCC1)OC1=CC=C(C=C1)C1=CC=CC=C1)O");
}

#[test]
fn hydrazine_n_locants_imino_linker_mono_unit() {
    same("N-methyl-N'-phenylhydrazine", "CNNC1=CC=CC=C1");
    same("N'-hydrazinylbenzenecarboximidamide", "NNN=C(N)C1=CC=CC=C1");
    same("Ethanethiol, 2,2'-[1,3-propanediylbis(methylimino)]bis-", "C(CN(C)CCCN(C)CCS)S");
    same("Silane, 1,1'-(1,2-ethanediyl)bis(1,1-dichloro-1-methyl-", "C[Si](Cl)(Cl)CC[Si](C)(Cl)Cl");
    same("N-(4-cyclohexylphenyl)-S-methyl-isothiourea", "CSC(=N)NC1=CC=C(C=C1)C1CCCCC1");
}

#[test]
fn boronic_b_locant_and_cas_triazenyl() {
    same("B-(2-cyano-4-thiazolyl)Boronic acid", "B(O)(O)C=1N=C(SC1)C#N");
    same("Boronic acid, b-(9-[1,1'-biphenyl]-4-yl-9h-carbazol-2-yl)-", "B(O)(O)C1=CC=2N(C3=CC=CC=C3C2C=C1)C1=CC=C(C=C1)C1=CC=CC=C1");
    same("2-[(2E)-3-[1,1'-biphenyl]-2-yl-2-triazenyl]-1,1'-biphenyl", "C1(=C(C=CC=C1)/N=N/NC1=C(C=CC=C1)C1=CC=CC=C1)C1=CC=CC=C1");
}

#[test]
fn ascii_double_prime_diyl_hyphen_primed_paren() {
    same("4\"-methyl-1,1':4',1\"-terphenyl", "C1(=CC=CC=C1)C1=CC=C(C=C1)C1=CC=C(C=C1)C");
    same("6-Methyl-4'(3-methyl-[1,2,4]oxadiazol-5-yl)-biphenyl-3-carboxylic acid cyclopropylamide", "C1(=CC(=CC=C1C)C(=O)NC1CC1)C1=CC=C(C=C1)C1=NC(=NO1)C");
    same("2,2'-[Biphenyl-4,4'-diylbis(methylenesulfanedi-yl)]bis(4,6-dimethylquinoline)", "CC1=CC(=NC2=CC=C(C)C=C12)SCC1=CC=C(C=C1)C1=CC=C(C=C1)CSC1=NC2=CC=C(C)C=C2C(C)=C1");
}

#[test]
fn conjunctive_trivial_acyloxy() {
    same("4-(cyclohexanebutyryloxy)phenol", "OC1=CC=C(C=C1)OC(CCCC1CCCCC1)=O");
    same("4-(benzeneacetoxy)phenol", "OC1=CC=C(C=C1)OC(CC1=CC=CC=C1)=O");
}

#[test]
fn unlocanted_alkyl_then_acyl_on_amino() {
    same("(methyloctanoylamino)methylbenzene", "C1(=CC=CC=C1)CN(C)C(CCCCCCC)=O");
}

#[test]
fn croton_implies_e() {
    same("methyl crotonate", "C/C=C/C(=O)OC");
    same("3-methylcrotonic acid", "CC(=CC(=O)O)C");
    same("Urea, 1-(2-methylcrotonoyl)-", "N(C(=O)N)C(\\C(=C\\C)C)=O");
}

#[test]
fn sorbic_coumaric() {
    same("sorbic acid", "C/C=C/C=C/C(=O)O");
    same("Sorbanilide", "C/C=C/C=C/C(=O)NC1=CC=CC=C1");
    same("p-coumaric acid", "OC(=O)/C=C/C1=CC=C(O)C=C1");
}

#[test]
fn unlocanted_centre_phenyl_vs_cyclohexyl() {
    same("(S)-cyclohexyl(phenyl)methanol", "[C@H](O)(C1CCCCC1)C1=CC=CC=C1");
    same("Benzenepropanamine, gamma-cyclohexyl-N,N-dimethyl-, (S)-", "C1(=CC=CC=C1)[C@@H](CCN(C)C)C1CCCCC1");
}

#[test]
fn hw_front_locants_without_one_go_to_suffix() {
    same("5-methyl-2,4-thiazolidinedione", "S1C(NC(C1C)=O)=O");
    same("1-Fluoro-4,4-bis(trifluoromethyl)-2,3,5-trioxolanyl methyl ether", "O(C1(OOC(O1)(C(F)(F)F)C(F)(F)F)F)C");
}

#[test]
fn cas_bare_l_d_modifier() {
    same("Tyrosine, D-", "OC1=CC=C(C=C1)C[C@@H](N)C(=O)O");
}

#[test]
fn ic_ous_metals_sec_alkyl_nitronium_thioglycolate() {
    same("Ferric chloride trihydrate", "O.O.O.[Fe+3].[Cl-].[Cl-].[Cl-]");
    same("Stannous chloride dihydrate", "O.O.[Sn+2].[Cl-].[Cl-]");
    same("4-sec-octylphenol", "OC1=CC=C(C=C1)C(C)CCCCCC");
    same("nitronium tetrafluoroborate", "O=[N+]=O.F[B-](F)(F)F");
    same("thioglycolic acid", "C(C(=O)O)S");
}

#[test]
fn oxoanions_and_carbinol() {
    same("sodium chlorite", "[Na+].[O-]Cl=O");
    same("Perbromate", "[O-]Br(=O)(=O)=O");
    same("sodium metabisulfite", "[Na+].[Na+].[O-]S(=O)S(=O)(=O)[O-]");
    same("sodium arsenate", "[Na+].[Na+].[Na+].[O-][As](=O)([O-])[O-]");
    same("methylphenylcarbinol", "CC(O)C1=CC=CC=C1");
    same("triphenylcarbinol", "OC(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1");
}

#[test]
fn lowercase_n_locant() {
    same("Benzamide, n-(2-bromo-5-fluorophenyl)-2-methoxy-", "C(C1=C(C=CC=C1)OC)(=O)NC1=C(C=CC(=C1)F)Br");
    same("n-butylbenzamide", "CCCCC1=CC=CC=C1C(N)=O");
}

#[test]
fn organozinc_halide_reagent() {
    same("phenylzinc bromide", "[Zn+2].[C-]1=CC=CC=C1.[Br-]");
    same("quinolin-2-ylzinc bromide, 0.25 M in THF", "C1=CC=C2C(=C1)C=C[C-]=N2.[Zn+]Br");
    same("diethylzinc", "CC[Zn]CC");
    same("1,1-Dimethylprop-2-en-1-yl 3-(trifiuoromethyl)phenyl sulfone", "S(=O)(=O)(C(C=C)(C)C)C1=CC(=CC=C1)C(F)(F)F");
}

#[test]
fn glued_molarity_tail() {
    same("2-n-Hexyloxyphenylmagnesium bromide, 0.5M in THF", "[Mg+2].[Br-].[C-]1=C(C=CC=C1)OCCCCCC");
}

#[test]
fn overcounted_indicated_hydrogen_with_hydro() {
    same("N-(5,5-dioxohexahydro-2H-5lambda6-thieno[3,4-d][1,3]thiazol-2-yliden)propanamide", "C(CC)(=O)N=C1SC2C(N1)CS(C2)(=O)=O");
}

#[test]
fn covalent_organometal_halides_and_bare_tin() {
    same("phenylmercury chloride", "C1=CC=C(C=C1)[Hg]Cl");
    same("phenylmercury acetate", "CC(=O)O[Hg]C1=CC=CC=C1");
    same("trimethyltin chloride", "C[Sn](C)(C)Cl");
    same("dibutyltin dichloride", "CCCC[Sn](CCCC)(Cl)Cl");
    same("Dihexoxytin", "CCCCCCO[Sn]OCCCCCC");
}

#[test]
fn pubchem_bare_metal_parents() {
    same("Chloronickel", "Cl[Ni]");
    same("dichloropalladium", "Cl[Pd]Cl");
    same("Chlorodimethoxyantimony", "CO[Sb](OC)Cl");
    same("(2,4,6-Trimethylphenyl)iminocobalt", "CC1=CC(=C(C(=C1)C)N=[Co])C");
    same("Tetrathiocyanatocobalt", "[Co](SC#N)(SC#N)(SC#N)SC#N");
    same("copper(II) chloride", "[Cu+2].[Cl-].[Cl-]");
}

#[test]
fn large_cyclo_fusion_prefix_and_carbothialdehyde() {
    same("cyclodeca[b]pyridine", "N1=C2C(=CC=C1)C=CC=CC=CC=C2");
    same("Cyclopropenecarbothialdehyde", "C1(=CC1)C=S");
    same("1-Naphthyl isopentenyl ether", "C(CC(=C)C)OC1=CC=CC2=CC=CC=C12");
}

#[test]
fn deuterio_nests_into_isotope_labelled_group() {
    same("1-(4-ethylphenyl)-2-(trideuterio(113C)methylamino)propan-1-one", "C(C(C)N[13C]([2H])([2H])[2H])(=O)C1=CC=C(C=C1)CC");
}

#[test]
fn histidine_ring_locants() {
    same("Histidine, 4-nitro-", "C1=NC(=C(N1)[N+](=O)[O-])CC(C(=O)O)N");
    same("1-benzylhistidine", "C1=CC=C(C=C1)CN2C=C(N=C2)CC(C(=O)O)N");
}

#[test]
fn pheno_selenium_arsenic_rings() {
    same("10-butyl-10H-phenoselenazin-10-ium", "CCCC[NH+]1C2=CC=CC=C2[Se]C3=CC=CC=C31");
    same("10-chloro-2-fluoro-8-methoxy-5H-phenarsazinine", "COC1=CC2=C(C=C1)NC3=C([As]2Cl)C=C(C=C3)F");
    same("5,5-Dibromoselenanthrene", "C1=CC=C2C(=C1)[Se]C3=CC=CC=C3[Se]2(Br)Br");
}

#[test]
fn n_hydroxy_amine_oxide() {
    same("N-hydroxypyridin-3-amine oxide", "N1=CC(=CC=C1)[NH+](O)[O-]");
}

#[test]
fn cas_anion_charge_annotation() {
    same("Pyrylium, 2,4,6-trimethyl-, tetrafluoroborate(1-) (1:1)", "[B-](F)(F)(F)F.CC1=CC(=[O+]C(=C1)C)C");
}

#[test]
fn locants_distribute_onto_unlocanted_diaryl() {
    same("4,4'-dichlorodiphenylamine", "N(C1=CC=C(C=C1)Cl)C1=CC=C(C=C1)Cl");
    same("4-nitrodiphenylamine", "N(C1=CC=C(C=C1)[N+](=O)[O-])C1=CC=CC=C1");
    same("4,4'-Bis(glycidylamino)-3,3'-dichlorodiphenylmethane", "C(C1=CC(=C(C=C1)NCC1CO1)Cl)C1=CC(=C(C=C1)NCC1CO1)Cl");
    same("Aluminum, (1E)-1-decenyldioctyl-", "CCCCCCCCC=C[Al](CCCCCCCC)CCCCCCCC");
}

#[test]
fn sulfoxide_of_named_sulfide_and_dibenzothienyl() {
    same("methionine sulfoxide", "CS(=O)CCC(N)C(=O)O");
    same("methionine sulfone", "CS(=O)(=O)CCC(N)C(=O)O");
    same("Acetamide, N-3-dibenzothienyl-, S,S-dioxide", "CC(=O)NC=1C=CC2=C(S(C3=C2C=CC=C3)(=O)=O)C1");
}

#[test]
fn hyphenated_greek_ring_locants() {
    for (a, b) in [("Pregn-4-ene-3,20-dione, 12-alpha-chloro-11-beta-hydroxy-", "Pregn-4-ene-3,20-dione, 12alpha-chloro-11beta-hydroxy-"), ("17-beta-hydroxyandrost-4-en-3-one", "17beta-hydroxyandrost-4-en-3-one")] {
        let want = name2struct::parse(b).unwrap().to_smiles().unwrap();
        same(a, &want);
    }
}

#[test]
fn lipid_inline_ez_and_sn_glycerol() {
    same("1-(9Z-pentadecenoyl)-2-octadecanoyl-3-9Z-nonadecenoyl-sn-glycerol", "CCCCCCCCCCCCCCCCCC(=O)O[C@H](COC(=O)CCCCCCC/C=C\\CCCCC)COC(=O)CCCCCCC/C=C\\CCCCCCCCC");
    same("9Z-octadecenoic acid", "CCCCCCCC/C=C\\CCCCCCCC(=O)O");
    same("2E-hexenal", "CCC/C=C/C=O");
    same("1,2-Dicervonoylglycerol", "CC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CCC(=O)OCC(CO)OC(=O)CC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CC");
}

#[test]
fn sulfonyl_imide_anions() {
    same("1-(3-Methoxypropyl)-1-methylpiperidinium bis(trifluoromethylsulfonyl)imide", "C[N+]1(CCCCC1)CCCOC.C(F)(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F");
    same("Silver triflimide", "C(F)(F)(F)S(=O)(=O)[N-]S(=O)(=O)C(F)(F)F.[Ag+]");
}

#[test]
fn nist_silyl_derivatives() {
    same("2-Fluorobenzyl alcohol, TMS derivative", "O(CC1=C(C=CC=C1)F)[Si](C)(C)C");
    same("2-Fluorobenzyl alcohol trimethylsilyl ether", "O(CC1=C(C=CC=C1)F)[Si](C)(C)C");
    same("4-chlorophenol tBDMS ether", "O(C1=CC=C(C=C1)Cl)[Si](C(C)(C)C)(C)C");
    same("2-Monohexadecenoylglycerol", "OCC(OC(C=CCCCCCCCCCCCCC)=O)CO");
}

#[test]
fn cas_phenol_carbamate_esters() {
    same("Phenol, 2-((ethylsulfonyl)methyl)-, methylcarbamate", "CNC(=O)OC1=C(C=CC=C1)CS(=O)(=O)CC");
    same("Phenol, p-(bis(2-chloroethyl)amino)-, 2,6-dimethylbenzoate", "CC1=C(C(=O)OC2=CC=C(C=C2)N(CCCl)CCCl)C(=CC=C1)C");
}

#[test]
fn capitalized_greek_and_quinazolyl() {
    same("Alpha-((diethylamino)methyl)phenethyl alcohol", "OC(CC1=CC=CC=C1)CN(CC)CC");
    same("2-(2-Quinazolylmethoxy)benzyl alcohol", "OCC1=C(C=CC=C1)OCC1=NC2=CC=CC=C2C=N1");
}

#[test]
fn bracketed_di_alkyloxy() {
    same("Ethenyl(dioctoxy)borane", "B(C=C)(OCCCCCCCC)OCCCCCCCC");
    same("(dihexyloxy)methane", "C(OCCCCCC)OCCCCCC");
    same("tris(dimethylamino)phosphine", "P(N(C)C)(N(C)C)N(C)C");
}

#[test]
fn old_retained_thexyl_thianaphthene_benzalacetophenone() {
    same("1-Dimethylthexylsilyloxydecane", "CCCCCCCCCCO[Si](C)(C)C(C)(C)C(C)C");
    same("2,3-Dichlorothianaphthene", "C1=CC=C2C(=C1)C(=C(S2)Cl)Cl");
    same("3-Bromobenzalacetophenone", "C1=CC=C(C=C1)C(=O)C=CC2=CC(=CC=C2)Br");
    same("5-Phenyldibenzosuberane", "C1CC2=CC=CC=C2C(C3=CC=CC=C31)C4=CC=CC=C4");
}

#[test]
fn nist_hydroxy_alcohol_bis_esters() {
    same("2-Hydroxybenzyl alcohol, bis(trifluoroacetate)", "C1=CC=C(C(=C1)COC(=O)C(F)(F)F)OC(=O)C(F)(F)F");
    same("4-Hydroxy-3-methoxybenzyl alcohol, bis(heptafluorobutyrate)", "COC1=C(C=CC(=C1)COC(=O)C(C(C(F)(F)F)(F)F)(F)F)OC(=O)C(C(C(F)(F)F)(F)F)(F)F");
}

#[test]
fn cas_multiplicative_primed_esters_and_siloxanes() {
    same("Ethanol, 2,2',2''-nitrilotris-, 1,1',1''-triacetate", "C(CN(CCOC(C)=O)CCOC(C)=O)OC(C)=O");
    same("Ethanol, 2,2'-[(3-chlorophenyl)imino]bis-, 1,1'-diacetate", "C(CN(C1=CC(=CC=C1)Cl)CCOC(C)=O)OC(C)=O");
    same("Phenol, 4,4'-(1,2-ethanediyl)bis-, 1,1'-diacetate", "C1(=CC=C(C=C1)CCC1=CC=C(C=C1)OC(C)=O)OC(C)=O");
    same("Decasiloxane, docosamethyl-", "C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C");
}

#[test]
fn dimethyl_alkyl_silyl_is_flat() {
    same("2-Dimethylisopropylsilyloxyadamantane", "C[Si](OC1C2CC3CC(CC1C3)C2)(C(C)C)C");
    same("Dimethylbutylsilyloxyethane", "C(C)O[Si](C)(C)CCCC");
    same("tert-butyldimethylsilyloxybenzene", "C1(=CC=CC=C1)O[Si](C(C)(C)C)(C)C");
}

#[test]
fn nist_picolinyloxy_silyl_ethers() {
    same("1-Heptanol, picolinyloxydimethylsilyl ether", "CCCCCCCO[Si](C)(C)OCC1=CN=CC=C1");
    same("Allyl alcohol, picolinyloxydimethylsilyl ether", "C[Si](C)(OCC=C)OCC1=CN=CC=C1");
    same("3-Ethylbutanol, O-tert-butyldimethylsilyl ether", "CCC(C)CCO[Si](C)(C)C(C)(C)C");
}

#[test]
fn pubchem_line_wrap_space_at_column_78() {
    same(
        "5-{Bis[(4-methylphenyl)sulfonyl]amino}-2-{[(4-methylphenyl)sulfonyl]amino}phen yl phenyl ketone",
        "C(=O)(C1=C(C=CC(=C1)N(S(=O)(=O)C1=CC=C(C=C1)C)S(=O)(=O)C1=CC=C(C=C1)C)NS(=O)(=O)C1=CC=C(C=C1)C)C1=CC=CC=C1",
    );
}

#[test]
fn onium_oxoanion_one_to_one_is_acid_salt() {
    same("Tetramethylammonium phosphate (1:1)", "P(=O)([O-])(O)O.C[N+](C)(C)C");
    same("tetrabutylammonium sulfate (1:1)", "CCCC[N+](CCCC)(CCCC)CCCC.OS(=O)(=O)[O-]");
    same("magnesium sulfate (1:1)", "[Mg+2].[O-]S(=O)(=O)[O-]");
}

#[test]
fn cas_salt_word_and_glued_rotation() {
    same("Benzenemethanol, alpha-(((1,1-dimethylethyl)amino)methyl)-, methanesulfonate (salt)", "CC(C)(C)NCC(C1=CC=CC=C1)O.CS(=O)(=O)O");
    same("Phosphonium, tetrakis(hydroxymethyl)-, formate (salt)", "C(O)[P+](CO)(CO)CO.C(=O)[O-]");
    same("Furfurylamine, N-(alpha-methylphenethyl)-, acetate (+-)-", "N(C(CC1=CC=CC=C1)C)CC1=CC=CO1.CC(=O)O");
    same("Alpha,alpha-dimethyl-4-nitrobenzyl phenyl sulfone", "S(=O)(=O)(C(C1=CC=C(C=C1)[N+](=O)[O-])(C)C)C1=CC=CC=C1");
}

#[test]
fn multiplied_phosphine_oxides_and_trivial_anhydrides() {
    same("Ethane-1,2-diylbis(diphenylphosphine oxide)", "C(CP(=O)(C1=CC=CC=C1)C1=CC=CC=C1)P(=O)(C1=CC=CC=C1)C1=CC=CC=C1");
    same("1,4-Phenylenebis(diphenylphosphine oxide)", "O=P(c1ccccc1)(c1ccccc1)c1ccc(cc1)P(=O)(c1ccccc1)c1ccccc1");
    same("Angelic Anhydride", "O(C(/C(=C\\C)C)=O)C(/C(=C\\C)C)=O");
    same("5-Methyl-furoic anhydride", "O(C(=O)C=1OC(=CC1)C)C(=O)C=1OC(=CC1)C");
}

#[test]
fn unbracketed_multiplied_parents_and_bisphenols() {
    same("4,4'-Azobisbenzoic acid", "C(C1=CC=C(C=C1)N=NC1=CC=C(C(=O)O)C=C1)(=O)O");
    same("N,N'-Ethylenebisbenzenesulfonamide", "C1(=CC=CC=C1)S(=O)(=O)NCCNS(=O)(=O)C1=CC=CC=C1");
    same("4,4',4''-Methylidynetrisphenol", "OC1=CC=C(C=C1)C(C1=CC=C(O)C=C1)C1=CC=C(O)C=C1");
    same("Tetrabromobisphenol A", "CC(C)(C1=CC(=C(C(=C1)Br)O)Br)C2=CC(=C(C(=C2)Br)O)Br");
    same("3,3'-Dichlorobisphenol A", "CC(C)(C1=CC(=C(C=C1)O)Cl)C2=CC(=C(C=C2)O)Cl");
    same("Bisphenol S", "O=S(=O)(C1=CC=C(O)C=C1)C1=CC=C(O)C=C1");
}

#[test]
fn lowercase_primed_omp_locants() {
    same("p,p'-Octylidenebisphenol", "OC1=CC=C(C=C1)C(CCCCCCC)C1=CC=C(O)C=C1");
    same("p,p'-dichlorobenzophenone", "O=C(C1=CC=C(C=C1)Cl)C1=CC=C(C=C1)Cl");
}

#[test]
fn thiophosphate_esters() {
    same("O,O-dimethyl O-(4-nitrophenyl) phosphorothioate", "COP(=S)(OC)OC1=CC=C(C=C1)[N+](=O)[O-]");
    same("O,O-diethyl S-methyl phosphorodithioate", "CCOP(=S)(OCC)SC");
    same("S,S,S-tributyl phosphorotrithioate", "CCCCSP(=O)(SCCCC)SCCCC");
    same("O,S-dimethyl phosphoramidothioate", "COP(N)(=O)SC");
    same("Phosphorothioic acid, S-(2-(dibutylamino)-2-oxoethyl) O,O-diethyl ester", "CCCCN(CCCC)C(=O)CSP(=O)(OCC)OCC");
    same("Phosphorodithioic acid, O,O-dimethyl S-9-thiabicyclo(3.3.1)non-6-en-2-yl ester", "COP(=S)(OC)SC1CCC2C=CCC1S2");
    same("O,O-diethyl hydrogen phosphorodithioate", "CCOP(=S)(OCC)S");
    same("S,S-dimethyl carbonodithioate", "CSC(=O)SC");
}

#[test]
fn phosphoramidates_and_phosphonodithioates() {
    same("O-ethyl S-phenyl ethylphosphonodithioate", "CCOP(=S)(CC)SC1=CC=CC=C1");
    same("N-(n-butyl)thiophosphoric triamide", "CCCCNP(N)(N)=S");
    same("Phosphoramidic dichloride, bis(2-chloroethyl)-", "ClCCN(CCCl)P(=O)(Cl)Cl");
    same("Phosphoramidic acid, propyl-, dimethyl ester", "CCCNP(=O)(OC)OC");
    same("diethyl N-phenylphosphoramidate", "CCOP(=O)(NC1=CC=CC=C1)OCC");
    same("hexamethylphosphoric triamide", "CN(C)P(=O)(N(C)C)N(C)C");
}

#[test]
fn cas_ester_with() {
    same("Carbonic acid, methyl ester, ester with 4'-hydroxyacetanilide", "CC(=O)NC1=CC=C(C=C1)OC(=O)OC");
    same("Phosphorodithioic acid, O,O-diethyl ester, S-ester with 2-mercaptoacetamide", "CCOP(=S)(OCC)SCC(N)=O");
    same("Phosphorothioic acid, O,O-diethyl ester, S-ester with 2-(mercaptomethyl)-3(2H)-pyridazinone", "CCOP(=O)(OCC)SCN1C(=O)C=CC=N1");
    same("Glutaric acid, 3-mercapto-, diethyl ester, S-ester with O,O-diethyl phosphorothioate", "CCOC(=O)CC(CC(=O)OCC)SP(=O)(OCC)OCC");
}

#[test]
fn diyl_lead_locant_and_unbracketed_ring_yl() {
    same("Phosphine, 2-butyne-1,4-diylbis(diphenyl-", "C(C#CCP(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)C1=CC=CC=C1");
    same("2-butene-1,4-diylbis(phosphonic acid)", "OP(O)(=O)CC=CCP(O)(O)=O");
    same("N-1,3,4-thiadiazol-2-ylpropanamide", "CCC(=O)NC1=NN=CS1");
    same("6-(2-acetoxy-3,5-dibromo-4-methylphenyl)-3(2H)pyridazinone", "CC(=O)OC1=C(C=C(Br)C(C)=C1Br)C1=NNC(=O)C=C1");
}

#[test]
fn glued_brackets_and_rotation() {
    same("(+/-)Linalool, benzyldimethylsilyl ether", "C=CC(C)(O[Si](C)(C)CC1=CC=CC=C1)CCC=C(C)C");
    same("2-(4-Iodobenzylidene)(1,3)thiazolo(3,2-A)benzimidazol-3(2H)-one", "IC1=CC=C(C=C2SC3=NC4=CC=CC=C4N3C2=O)C=C1");
    same("2,5-Dihydro-1-(3-methylphenyl)-5-oxo-1H-1,2,4-triazole-3-carboxylic acid(2-chlorophenyl)amide", "CC1=CC(=CC=C1)N1NC(=NC1=O)C(=O)NC1=CC=CC=C1Cl");
    same("Benzhydrazide, 4-chloro-N2-(3-phenoxybenzylideno)-", "ClC1=CC=C(C=C1)C(=O)NN=CC1=CC(OC2=CC=CC=C2)=CC=C1");
}

#[test]
fn dot_salt_suffixes() {
    same("3,4-dihydro-1'-[2-(2-pyridyl)ethyl]spiro[2H-1-benzothiopyran-2,4'-piperidin]-4-one.hydrochloride", "Cl.O=C1CC2(CCN(CCC3=NC=CC=C3)CC2)SC2=CC=CC=C12");
    same("aniline.HCl.MeOH", "Cl.CO.NC1=CC=CC=C1");
    same("aniline.TFA", "NC1=CC=CC=C1.OC(=O)C(F)(F)F");
}

#[test]
fn cas_alcohol_hydrogen_esters() {
    same("1-tetradecanol, hydrogen sulfate, sodium salt", "CCCCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]");
    same("1-Naphthalenol, dihydrogen phosphate, disodium salt", "[O-]P(=O)([O-])OC1=CC=CC2=CC=CC=C12.[Na+].[Na+]");
    same("9-Octadecen-1-ol, hydrogen phosphate", "CCCCCCCCC=CCCCCCCCCOP(=O)(O)OCCCCCCCCC=CCCCCCCCC");
    same("Phenol, 4-nitro-, hydrogen sulfate (ester), potassium salt", "[O-]S(=O)(=O)OC1=CC=C(C=C1)[N+](=O)[O-].[K+]");
    same("Diglycolic acid, calcium salt", "[Ca+2].[O-]C(=O)COCC([O-])=O");
    same("thiodiglycolic acid", "OC(=O)CSCC(O)=O");
}

#[test]
fn flavonoid_ether_case() {
    same("Quercetin 3,7-Dimethyl Ether", "COC1=CC(O)=C2C(=O)C(OC)=C(OC2=C1)C1=CC(O)=C(O)C=C1");
    same("Allyl o-iso-propenyloxyphenyl ether", "C=CCOC1=CC=CC=C1OC(C)=C");
}

#[test]
fn glued_pair_ketone_and_old_prefixes() {
    same("[4-(Trifluoromethyl)phenyl](1H-indole-2-yl) ketone", "FC(F)(F)C1=CC=C(C=C1)C(=O)C1=CC2=CC=CC=C2N1");
    same("4-(Azetidinomethyl)phenyl cyclopentyl ketone", "O=C(C1CCCC1)C1=CC=C(CN2CCC2)C=C1");
    same("a,a-Difluoropropargyl alcohol", "OC(F)(F)C#C");
    same("a,a,a-trifluorotoluene", "FC(F)(F)C1=CC=CC=C1");
    same("3-Triisopropylsilanoxy-benzyl alcohol", "CC(C)[Si](OC1=CC=CC(CO)=C1)(C(C)C)C(C)C");
    same("4-Fluorophenyl 1,5-naphtyridin-3-yl ketone", "FC1=CC=C(C=C1)C(=O)C1=CN=C2C=CC=NC2=C1");
}

#[test]
fn repeated_locant_ester_and_lambda_star() {
    same("4-(4'-Methoxy-biphenyl-4-sulfonylamino)-piperidine-1,4-dicarboxylic acid 1-tert-butyl ester 4-methyl ester", "COC(=O)C1(CCN(CC1)C(=O)OC(C)(C)C)NS(=O)(=O)C1=CC=C(C=C1)C1=CC=C(OC)C=C1");
    same("1,1-dioxo-1lambda*6*-[1,2]thiazinane-3-carboxylic acid tert-butyl ester", "CC(C)(C)OC(=O)C1CCCS(=O)(=O)N1");
}

#[test]
fn symmetric_ester_locants_and_bis_anion() {
    same("1,3-Bis(phenylmethyl) 2-(phenylmethylene)propanedioate", "O=C(OCC1=CC=CC=C1)C(=CC1=CC=CC=C1)C(=O)OCC1=CC=CC=C1");
    same("5-Iodo-isophthalic acid 3-ethoxy-propyl ester methyl ester", "CCOCCCOC(=O)C1=CC(=CC(I)=C1)C(=O)OC");
    same("Tetraethyl carbonylbisphosphonate", "CCOP(=O)(OCC)C(=O)P(=O)(OCC)OCC");
}

#[test]
fn acetoxy_locants_diseleno_and_ring_thioate() {
    same("5-Cyclopropyl-2-fluoro-4-((3-(2,2,2-trifluoroacetoxy)adamantan-1-yl)methoxy)benzoic acid", "OC(=O)C1=C(F)C=C(OCC23CC4CC(C2)CC(C4)(C3)OC(=O)C(F)(F)F)C(=C1)C1CC1");
    same("Pyridine, 2,2'-diselenobis[5-methyl-", "CC1=CN=C(C=C1)[Se][Se]C1=NC=C(C)C=C1");
    same("S-Propyl 4'-pentyl[1,1'-biphenyl]-4-carbothioate", "CCCCCC1=CC=C(C=C1)C1=CC=C(C=C1)C(=O)SCCC");
}

#[test]
fn ene_before_yne_elision() {
    same("Hexa-1,5-diene-3-yne, 2,5-dimethyl-", "CC(=C)C#CC(C)=C");
    same("Dec-5-ene-3,7-diyne-1,9-diol", "CC(O)C#CC=CC#CCCO");
}

#[test]
fn ergoline_retained_with_faces() {
    // 5R,8R,10R (ジヒドロリゼルグ酸)
    same("6-methylergoline-8beta-carboxylic acid", "CN1C[C@@H](C[C@H]2[C@H]1CC1=CNC3=CC=CC2=C13)C(O)=O");
    same("Ergoline-1-methanol, 6,8-dimethyl-, (8-beta)-", "C[C@@H]1C[C@H]2[C@@H](CC3=CN(C4=CC=CC2=C34)CO)N(C1)C");
}

#[test]
fn yohimban_cas_and_pubchem() {
    // CAS: 飽和の母体 (3α,15α,20β) と α/β の面
    same("Yohimban-17-ol, (17beta)-", "C1C[C@H]2CN3CCC4=C([C@@H]3C[C@@H]2C[C@@H]1O)NC5=CC=CC=C45");
    same("Yohimban-17-ol, 16-(chloromethyl)-, (16alpha,17alpha)-", "C1C[C@@H]([C@@H]([C@@H]2[C@@H]1CN3CCC4=C([C@@H]3C2)NC5=CC=CC=C45)CCl)O");
    // PubChem: mancude の母体と別の番号
    same("1,3,11,12,14,15,16,17,18,19,20,21-Dodecahydroyohimban-19-carboxylic acid", "C1CC2CN3CCC4=C(C3CC2C(C1)C(=O)O)NC5=CC=CC=C45");
    same("1,3,11,12,14,17,18,19,20,21-Decahydroyohimban", "C1CC=C2CN3CCC4=C(C3CC2C1)NC5=CC=CC=C45");
}

#[test]
fn morphinan_faces() {
    // モルヒネ
    same("(5alpha,6alpha)-7,8-didehydro-4,5-epoxy-17-methylmorphinan-3,6-diol", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O");
}

#[test]
fn ethenomorphinan_epoxy_and_carbinol_stereo() {
    same("(5Alpha)-7,8-didehydro-4,5-epoxy-3-methoxy-17-methylmorphinan-14-ol", "C1=CC(=C2C=3[C@@]45[C@H](CC=C[C@]4([C@@H](CC13)N(CC5)C)O)O2)OC");
    // 7α の基の α 炭素の R/S (`7alpha(R)`)
    let r = name2struct::parse("6,14-Ethenomorphinan-7-methanol, 3,6-dimethoxy-alpha,17-dimethyl-4,5-epoxy-alpha-propyl-, (5-alpha,7-alpha(R))-");
    assert!(r.is_ok());
    same("2,3-Epoxypropyl4-methoxyphenyl ether", "COC1=CC(=C(C=C1)OC2=C(C=C(C=C2)OC)CC3CO3)CC4CO4");
}

#[test]
fn cinchonan_retained_parent() {
    // キニジン (9S) とキニーネ (8alpha,9R)
    same("(9S)-6'-methoxycinchonan-9-ol", "COC1=CC2=C(C=CN=C2C=C1)[C@@H]([C@H]3C[C@@H]4CCN3C[C@@H]4C=C)O");
    same("(8alpha,9R)-6'-methoxycinchonan-9-ol", "COC1=CC2=C(C=CN=C2C=C1)[C@H]([C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)O");
    // 母体の直前の記述子
    assert!(name2struct::parse("(9R)-6'-Methoxy-8alpha-cinchonan-9-yl 2,2-dimethylpropanoate").is_ok());
}

#[test]
fn tropane_faces() {
    // コカイン (2β, 3β)
    same("methyl 3beta-(benzoyloxy)tropane-2beta-carboxylate", "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC");
    // `3-alpha-` (ハイフンつき), nortropane
    assert!(name2struct::parse("3-alpha-(4-Methylphenyl)-2-beta-(3,4-dimethoxyphenyl)tropane").is_ok());
    same("3-phenylnortropane", "[C@H]12CC(C[C@H](CC1)N2)C1=CC=CC=C1");
}

#[test]
fn radicals_and_charged_metals() {
    // PubChem の表題の書き方
    same("(3-bromo-4-formyl-2,2,5,5-tetramethyl-2,5-dihydro-1H-pyrrol-1-yl)oxidanyl", "CC1(C(=C(C(N1[O])(C)C)Br)C=O)C");
    same("(2-Chloroethyl)dioxidanyl", "C(CCl)O[O]");
    same("Octanoyloxidanyl", "CCCCCCCC(=O)[O]");
    same("Trichloro(ethyl)alumanuide", "CC[Al-](Cl)(Cl)Cl");
    same("Tetrakis(2,3,4,5,6-pentafluorophenyl)gallanuide", "C1(=C(C(=C(C(=C1F)F)[Ga-](C2=C(C(=C(C(=C2F)F)F)F)F)(C3=C(C(=C(C(=C3F)F)F)F)F)C4=C(C(=C(C(=C4F)F)F)F)F)F)F)F");
    same("Chloroplatinum(1+);2-(4-methylpiperidin-1-yl)ethanethiolate;dihydrate", "CC1CCN(CC1)CC[S-].O.O.Cl[Pt+]");
    same("methane; boron", "C.[B]");
    same("di(propan-2-yl)silylidenezirconium(2+)", "CC(C)[Si](=[Zr+2])C(C)C");
    same("2,4-dioxidaniumylidenepentane", "CC(=[OH+])CC(=[OH+])C");
    // ほかに読み方があればラジカルにしない
    same("methylphosphonic acid", "CP(=O)(O)O");
    same("phenylboronic acid", "OB(O)c1ccccc1");
    // 環集合の ylidene は二重結合でつないだもの (ラジカルではない)
    same("9,9'-bifluorenylidene", "c1ccc2c(c1)-c1ccccc1C2=C1c2ccccc2-c2ccccc21");
    // 位置のない 2 価の基、電荷の書かれていない配位子は読まない
    for n in ["sulfonyl", "methylidenezirconium(2+);cyclopenta-1,3-diene;9H-fluoren-9-ide;dichloride"] {
        assert!(name2struct::parse(n).is_err(), "{n}");
    }
}

#[test]
fn terpene_parents() {
    same("pin-2-ene", "CC1=CCC2CC1C2(C)C");
    same("beta-pinene", "C=C1CCC2CC1C2(C)C");
    same("car-3-ene", "CC1=CCC2C(C1)C2(C)C");
    same("p-menth-1-en-8-ol", "CC1=CCC(CC1)C(C)(C)O");
    same("2-Pinanol", "CC1(O)CCC2CC1C2(C)C");
    same("6,6-dimethylnorpinan-2-one", "CC1(C)C2CCC(=O)C1C2");
    same("Pinanediol", "CC1(O)C(O)CC2CC1C2(C)C");
    same("(3R,4S)-6-acetyl-3,4-epoxy-3,4-dihydro-2,2-dimethyl-2H-1-benzopyran", "CC(=O)C1=CC2=C(C=C1)OC([C@H]3[C@H]2O3)(C)C");
}

#[test]
fn aporphine_and_diyl_esters() {
    // アポモルヒネ, グラウシン
    same("(6aR)-aporphine-10,11-diol", "CN1CCC2=C3[C@H]1CC4=C(C3=CC=C2)C(=C(C=C4)O)O");
    same("(S)-1,2,9,10-tetramethoxyaporphine", "CN1CCC2=CC(=C(C3=C2[C@@H]1CC4=CC(=C(C=C43)OC)OC)OC)OC");
    same("S(+)-10,11-dihydroxyaporphine", "CN1CCC2=C3[C@@H]1CC4=C(C3=CC=C2)C(=C(C=C4)O)O");
    same("N-propylaporphine-10,11-diol", "CCCN1CCC2=C3C1CC4=C(C3=CC=C2)C(=C(C=C4)O)O");
    same("6a,7-dehydroaporphine", "CN1CCC2=C3C1=CC4=C(C3=CC=C2)C=CC=C4");
    same("Aporphine-10,11-diol, diacetate", "CN1CCC2=C3C1CC4=C(C3=CC=C2)C(=C(C=C4)OC(C)=O)OC(C)=O");
    same("Carbamic acid, dimethyl-, 1,2-phenylene ester", "CN(C)C(=O)OC1=CC=CC=C1OC(=O)N(C)C");
    same("1,4-phenylene bis(benzoate)", "O=C(OC1=CC=C(OC(=O)C2=CC=CC=C2)C=C1)C3=CC=CC=C3");
}

#[test]
fn spirostan_furostan() {
    // チゴゲニン, ジオスゲニン
    same("(3beta,5alpha,25R)-spirostan-3-ol", "C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)C[C@@H]4[C@@]3(CC[C@H]5[C@H]4CC[C@@H]6[C@@]5(CC[C@@H](C6)O)C)C)C)OC1");
    same("(3beta,25R)-spirost-5-en-3-ol", "C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)C[C@@H]4[C@@]3(CC[C@H]5[C@H]4CC=C6[C@@]5(CC[C@@H](C6)O)C)C)C)OC1");
    same("furostan", "C[C@H]1[C@H]2[C@H](C[C@@H]3[C@@]2(CC[C@H]4[C@H]3CCC5[C@@]4(CCCC5)C)C)OC1CCC(C)C");
    assert!(name2struct::parse("(25R)-5alpha-Spirostan-3-one").is_ok());
}

#[test]
fn cardenolide_bufadienolide() {
    // ジギトキシゲニン (3S,5R,8R,9S,10S,13R,14S,17R), ブファリン
    same("3beta,14-dihydroxy-5beta-card-20(22)-enolide", "C[C@]12CC[C@@H](C[C@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@@]3(CC[C@@H]4C5=CC(=O)OC5)O)C)O");
    same("Card-20(22)-enolide, 3,14-dihydroxy-, (3beta,5beta)-", "C[C@]12CC[C@@H](C[C@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@@]3(CC[C@@H]4C5=CC(=O)OC5)O)C)O");
    same("3beta,14-dihydroxy-5beta-bufa-20,22-dienolide", "C[C@]12CC[C@@H](C[C@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@@]3(CC[C@@H]4C5=COC(=O)C=C5)O)C)O");
    assert!(name2struct::parse("Hydroxycardenolide").is_err());
}

#[test]
fn lanostane_parent() {
    // ラノステロール
    same("lanosta-8,24-dien-3beta-ol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C");
    // 30 は 14α のメチル
    same("Lanost-8-ene-3,30-diol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CCC(C4(C)C)O)C)C)CO");
}

#[test]
fn pentacyclic_triterpenes() {
    same("oleanolic acid", "C[C@]12CC[C@@H](C([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)C)(C)C)O");
    same("alpha-amyrin", "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CC[C@@H](C5(C)C)O)C)C)[C@@H]2[C@H]1C)C)C");
    same("betulinic acid", "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C(=O)O");
    same("hopane", "CC(C)[C@H]1CC[C@]2([C@H]1CC[C@@]3([C@@H]2CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CCCC5(C)C)C)C)C)C");
    // C23 は 4α (ヘデラゲニン)
    same("hederagenin", "C[C@]12CC[C@@H]([C@@]([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)C)(C)CO)O");
    // 閉じ括弧で終わる名前 (inline_greek_stereo の範囲外の添字)
    assert!(name2struct::parse("momordin II (Oleanolic Acid)").is_err());
}

#[test]
fn kaurane_dammarane() {
    // カウレン酸: IUPAC の ent- と CAS の kaurane (= ent の骨格) は同じ化合物
    let kaurenoic = "C[C@@]12CCC[C@@]([C@H]1CC[C@]34[C@H]2CC[C@H](C3)C(=C)C4)(C)C(=O)O";
    same("ent-kaur-16-en-19-oic acid", kaurenoic);
    same("(4alpha)-kaur-16-en-18-oic acid", kaurenoic);
    // ステビオール
    same("13-hydroxy-ent-kaur-16-en-19-oic acid", "C[C@@]12CCC[C@@]([C@H]1CC[C@]34[C@H]2CC[C@](C3)(C(=C)C4)O)(C)C(=O)O");
    same("dammarane", "C[C@H](CCCC(C)C)[C@H]1CC[C@@]2([C@@H]1CC[C@H]3[C@]2(CC[C@@H]4[C@@]3(CCCC4(C)C)C)C)C");
}

#[test]
fn cyclopentadienyl_and_3_thenyl() {
    same("Cyclopentadienylmercury iodide", "C1(C=CC=C1)[Hg]I");
    // α は 3-thenyl の CH2
    same("alpha-methyl-3-thenylamine", "CC(N)C1=CSC=C1");
    same("5-chloro-3-thenylamine", "NCC1=CSC(Cl)=C1");
}

#[test]
fn hydrazinyl_ez_locant() {
    // (2E) の 2 は hydrazinyl の N' (内側の butylidene の C2 ではない)
    same("2-[(2E)-2-butylidenehydrazino]acetamide", "NC(=O)CN/N=C/CCC");
    same("2-[(2E)-2-(1,2-dimethylbutylidene)hydrazino]acetamide", "NC(=O)CN/N=C(\\C)C(C)CC");
}

#[test]
fn ergostane_c24_and_sterols() {
    // ergostane は 24S (PubChem の母体)。エルゴステロールの 24R は 22-ene で CIP が変わるだけ
    same("Ergostane", "C[C@H](CC[C@H](C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4[C@@]3(CCCC4)C)C");
    same("ergosterol", "C[C@H](/C=C/[C@H](C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3C2=CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    same("campesterol", "C[C@H](CC[C@@H](C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
}

#[test]
fn diterpene_parents() {
    // PubChem の母体と天然物 (アビエチン酸、ピマル酸、ポドカルプ酸、スクラレオール、シクロアルテノール)
    same("abieta-7,13-dien-18-oic acid", "CC(C)C1=CC2=CC[C@@H]3[C@@]([C@H]2CC1)(CCC[C@@]3(C)C(=O)O)C");
    same("isopimara-7,15-dien-18-oic acid", "C[C@@]1(CC[C@H]2C(=CC[C@@H]3[C@@]2(CCC[C@@]3(C)C(=O)O)C)C1)C=C");
    same("Methyl dehydroabietate", "CC(C)C1=CC2=C(C=C1)[C@]3(CCC[C@@]([C@@H]3CC2)(C)C(=O)OC)C");
    same("Podocarpic acid", "C[C@]12CCC[C@]([C@@H]1CCC3=C2C=C(C=C3)O)(C)C(=O)O");
    same("labd-14-ene-8,13-diol", "C[C@]12CCCC([C@@H]1CC[C@@]([C@@H]2CC[C@](C)(C=C)O)(C)O)(C)C");
    same("cycloart-24-en-3beta-ol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@]2([C@@]1(CC[C@]34[C@H]2CC[C@@H]5[C@]3(C4)CC[C@@H](C5(C)C)O)C)C");
    // ピマランは C13 に C17 があってもステロイドではない: 13alpha はイソピマラン
    same("(13alpha)-pimarane", "CC[C@]1(CC[C@H]2[C@H](C1)CC[C@@H]3[C@@]2(CCC[C@]3(C)C)C)C");
}

#[test]
fn olide_lactone() {
    same("butan-4-olide", "O=C1CCCO1");
    same("pimara-7,15-dien-19,6-olide", "C=C[C@@]1(CC[C@H]2C(C1)=CC1[C@@H]3[C@@]2(CCC[C@]3(C)C(O1)=O)C)C");
}

#[test]
fn sesquiterpene_parents() {
    // β-オイデスモール、デオキシニバレノール (3α,7α)、エレモフィロン
    same("eudesm-4(15)-en-11-ol", "C[C@]12CCCC(=C)[C@@H]1C[C@@H](CC2)C(C)(C)O");
    same("3alpha,7alpha,15-trihydroxy-12,13-epoxytrichothec-9-en-8-one", "CC1=C[C@@H]2[C@]([C@@H](C1=O)O)([C@]3(C[C@H]([C@H]([C@@]34CO4)O2)O)C)CO");
    same("eremophila-1(10),11-dien-9-one", "C[C@H]1CCC=C2[C@@]1(C[C@@H](CC2=O)C(=C)C)C");
}

#[test]
fn ent_terpene_and_cas_ester_words() {
    // ent- は母体の鏡像 (α/β は鏡像の骨格の面で読む)
    same("ent-abietane", "CC(C)[C@@H]1CC[C@@H]2[C@@H](C1)CC[C@H]1[C@]2(CCC[C@@]1(C)C)C");
    // 逆順の olide (面の記述子の付いた方が O の炭素)
    same("eremophil-7(11)-en-8beta,12-olide", "C[C@H]1CCC[C@H]2[C@]1(C)CC1=C(C(OC1C2)=O)C");
    // CAS の `diol, 17-acetate, (3beta,17beta)-`: O-アシルは全体の立体の後ろ
    same("Androst-5-ene-3,17-diol, 17-acetate, (3beta,17beta)-", "C[C@@]12[C@H](CC[C@H]1[C@@H]1CC=C3C[C@H](CC[C@@]3([C@H]1CC2)C)O)OC(C)=O");
    same("Trichothec-9-ene-3,4,15-triol, 12,13-epoxy-, 4-acetate, (3alpha,4beta)-", "C1[C@@]2([C@H]3[C@@H]([C@H]([C@]2(C)[C@@]2(CO)CCC(C)=C[C@H]2O3)OC(C)=O)O)O1");
    // guaiacol はテルペンではない
    same("Guaiacol, 2-methylpropyl ether", "CC(C)COc1ccccc1OC");
}

#[test]
fn taxane_parent() {
    // 4alpha は C4 の OH (C20 はステロイドのときだけ側鎖として優先)
    same("4alpha,10beta-Dihydroxy-5beta,20-epoxytax-11-en-9-one", "CC1=C2[C@H](C(=O)[C@@]3(CC[C@@H]4[C@]([C@H]3C[C@@H](C2(C)C)CC1)(CO4)O)C)O");
}

#[test]
fn hetero_alkyl_nesting() {
    // 元素記号のロカントは内側の鎖のものではない: 複合置換基に付け、内側は末端に (OPSIN・PubChem と同じ)
    same("N-hydroxyethylurea", "NC(=O)NCCO");
    same("N-chloroethylacetamide", "CC(=O)NCCCl");
    same("N-vinyloxyethylurea", "C=COCCNC(N)=O");
    // アミン: ヘテロ原子の基・位置番号付きの環の基の後のアルキルは入れ子
    same("methoxyethylamine", "COCCN");
    same("pyrrolidin-2-ylmethyl-amine", "NCC1CCCN1");
    same("Benzo[1,3]dioxol-5-ylmethyl-quinolin-8-yl-amine", "C(Nc1cccc2cccnc12)c1ccc2OCOc2c1");
    // 2 つのアルキルは平ら
    same("ethylmethylamine", "CCNC");
}

#[test]
fn hyphenated_ester_and_misc() {
    // PubChem `Ethyl-4-bromobutyrate`: ハイフンでつないだエステルのアルキル
    same("Methyl-4-butoxybutyrate", "CCCCOCCCC(=O)OC");
    same("tert-Butyl-4-hydroxypiperidine-1-carboxylate", "CC(C)(C)OC(=O)N1CCC(O)CC1");
    // 陽イオンの塩は対象外
    same("Benzyl-2-hydroxydodecyldimethylammonium benzoate", "CCCCCCCCCCC(C[N+](C)(C)Cc1ccccc1)O.[O-]C(=O)c1ccccc1");
    // thioanisole, thioisocyanato
    same("4-chlorothioanisole", "CSc1ccc(Cl)cc1");
    same("2-thioisocyanato-5-methylpyridine", "Cc1ccc(N=C=S)nc1");
    // 先頭の R/S が酸の側に立体中心を見つけられなければエステル全体に
    same("(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester", "Cc1ccc(cc1)S(=O)(=O)O[C@H]1CCNC1");
}

#[test]
fn thiobenzoic_acid() {
    // PubChem: チオ安息香酸は S-酸、S-エステル。`4-(chlorothio)benzoic acid` と読まない
    same("4-nitrothiobenzoic acid", "SC(=O)c1ccc(cc1)[N+](=O)[O-]");
    same("S-Phenyl p-nitrothiobenzoate", "O=C(Sc1ccccc1)c1ccc(cc1)[N+](=O)[O-]");
    same("2-Hydroxydithiobenzoic acid", "SC(=S)c1ccccc1O");
    // アリールの後は置換基 (phenylthio)
    same("4-phenylthiobenzoic acid", "OC(=O)c1ccc(Sc2ccccc2)cc1");
}

#[test]
fn tetralin_azavinyl_round_bracket_benzo() {
    same("6-acetylaminotetralin", "CC(=O)Nc1ccc2CCCCc2c1");
    same("2-[(1Z)-2-(benzothiazol-2-ylamino)-2-azavinyl]phenol", "Oc1ccccc1/C=N\\Nc1nc2ccccc2s1");
    same("N-{(1Z)-2-(2-furyl)-1-azavinyl}acetamide", "CC(=O)N/N=C\\c1ccco1");
    same("2-thioxo-2,3-dihydro(1)benzothieno(2,3-d)pyrimidin-4(1H)-one", "O=c1[nH]c(=S)[nH]c2sc3ccccc3c12");
}

#[test]
fn dehyphenated_pubchem_titles() {
    // PubChem のハイフン・カンマの抜けた登録名
    same("3(4Bromophenyl)1(4methoxybenzyl)1methylurea", "COc1ccc(CN(C)C(=O)Nc2ccc(Br)cc2)cc1");
    same("13Dimethyl7phenacyl8sulfanylidene9hpurine26dione", "Cn1c(=O)c2c([nH]c(=S)n2CC(=O)c2ccccc2)n(C)c1=O");
    same("2hydroxyN(4methoxyphenyl)5678tetrahydroquinoline3carboxamide", "COc1ccc(NC(=O)c2cc3CCCCc3nc2O)cc1");
    same("(4(Pyrrolidine1carbothioyl)phenyl)24dichlorobenzoate", "Clc1ccc(C(=O)Oc2ccc(cc2)C(=S)N2CCCC2)c(Cl)c1");
    same("N(2Ethoxyphenyl)N(5propan2YL134thiadiazol2YL)butanediamide", "CCOc1ccccc1NC(=O)CCC(=O)Nc1nnc(s1)C(C)C");
}

#[test]
fn ylthioacetamide_and_methanethione() {
    // PubChem: `2-pyrimidin-2-ylthioacetamide` は 2-(ピリミジン-2-イルスルファニル)アセトアミド
    same("N-benzyl-2-pyrimidin-2-ylthioacetamide", "O=C(CSc1ncccn1)NCc1ccccc1");
    same("N-phenylthioacetamide", "CC(=S)Nc1ccccc1");
    // メタンチオンも置換基 2 つ
    same("(4-chlorophenyl)piperidin-1-ylmethanethione", "S=C(c1ccc(Cl)cc1)N1CCCCC1");
    // `(X)methyl35difluorobenzoate`: (X)methyl の後で切るエステル
    same("(3(4(Trifluoromethoxy)phenyl)124oxadiazol5yl)methyl35difluorobenzoate", "Fc1cc(F)cc(c1)C(=O)OCc1nc(no1)-c1ccc(OC(F)(F)F)cc1");
    // 置換基のない methanone は PubChem の配位子 [CH-]=O (ホルムアルデヒドではない)。1 語だけなら読まない
    same("Iron(5+);methanone", "[Fe+5].[CH-]=O");
    assert!(name2struct::parse("methanone").is_err());
}

#[test]
fn bare_carboxamide_and_more_dehyphen() {
    // PubChem `(X)-N-(Y)carboxamide`: 母体のない carboxamide = X-C(=O)NH-Y
    same("(2,5-difluorophenyl)-N-(4-phenoxyphenyl)carboxamide", "O=C(Nc1ccc(Oc2ccccc2)cc1)c1cc(F)ccc1F");
    same("[(4-chlorophenyl)amino]-N-(1,3,4-thiadiazol-2-yl)carboxamide", "O=C(Nc1nncs1)Nc1ccc(Cl)cc1");
    // 複数の指示水素 (Lexichem `4H,5H,6H,7H,8H-`), 橋の 2 ロカント, 小文字の n ロカント
    same("910Dihydro910ethenoanthracene11carboxylicacid", "OC(=O)C1=CC2c3ccccc3C1c1ccccc21");
    same("N((2oxo1Hquinolin3yl)methyl)npropan2ylacetamide", "CC(C)N(Cc1cc2ccccc2[nH]c1=O)C(C)=O");
}

#[test]
fn chemdiv_oline_and_hydro() {
    // ヘテロ原子のロカントの付いた -oline: 接尾語の位置の隣に付加水素
    same("2-phenyl-4-benzylidene-1,3-oxazolin-5-one", "O=C1OC(=NC1=Cc1ccccc1)c1ccccc1");
    same("5-benzylidene-2-morpholin-4-yl-1,3-thiazolin-4-one", "O=C1N=C(SC1=Cc1ccccc1)N1CCOCC1");
    same("N-(1,3-thiazolin-2-yl)butanamide", "CCCC(=O)NC1=NCCS1");
    same("4-phenyl-2-(phenylazamethylene)-3-benzyl-1,3-thiazoline", "C(N1C(=CSC1=Nc1ccccc1)c1ccccc1)c1ccccc1");
    same("3-acetyl-2-(phenylazamethylene)-1,3-thiazolin-4-yl acetate", "CC(=O)OC1=CSC(=Nc2ccccc2)N1C(C)=O");
    same("5-phenyl-1,3,4-oxadiazolin-2-one", "O=c1[nH]nc(o1)-c1ccccc1");
    // ChemDiv の縮合名と数のない hydro
    same("2H-benzo[3,4-d]1,3-dioxolen-5-ylmethanol", "OCc1ccc2OCOc2c1");
    same("5-(2-oxobenzo[d]azolin-3-ylidene)-2-phenyl-1,3-thiazolin-4-one", "O=C1Nc2ccccc2C1=C1SC(=NC1=O)c1ccccc1");
    same("1-(4-Nitrophenyl)-5-phenylhydropyrazin-2-one", "O=c1cnc(cn1-c1ccc(cc1)[N+](=O)[O-])-c1ccccc1");
    // カタログ式の `5-[(2-chlorophenyl)methyl](1,3-thiazol-2-yl)`: 角括弧の後の括弧の環の基
    same("N-{5-[(2-chlorophenyl)methyl](1,3-thiazol-2-yl)}acetamide", "CC(=O)Nc1ncc(Cc2ccccc2Cl)s1");
    // `Methyl2-[...]phenylcarbamate`: エステルのアルキルの語がロカントに続く
    same("Methyl2-[(4-benzyl-1-piperazinyl)carbonyl]phenylcarbamate", "COC(=O)Nc1ccccc1C(=O)N1CCN(Cc2ccccc2)CC1");
    same("Methyl3,4-dimethoxybenzoate", "COC(=O)c1ccc(OC)c(OC)c1");
}

#[test]
fn cas_deuterium_on_prefixed_parent() {
    // `2-methoxypyridine-4,5-d2` の重水素は母体 (pyridine) の位置
    same("3-Bromo-6-fluoro-2-methoxypyridine-4,5-d2", "[2H]c1c([2H])c(F)nc(OC)c1Br");
    same("2-Bromo-4-chloro-3-(methyl-d3)pyridine-5,6-d2", "[2H]c1nc(Br)c(C([2H])([2H])[2H])c(Cl)c1[2H]");
    same("2,6-Dimethylpiperazine-2,5,5-d3", "[2H]C1(C)CNC([2H])([2H])C(C)N1");
}

#[test]
fn cas_locant_esters() {
    // CAS `X-ol, ..., N-acetate`: N 位の OH のエステル
    same("1,2-Butanediol, 2-butoxy-, 1-acetate", "CCCCOC(O)(CC)COC(C)=O");
    same("1,3-Propanediol, 1,3-dibenzoate", "O=C(OCCCOC(=O)c1ccccc1)c1ccccc1");
    same("Methanediol, 1,1-dinitrate", "[O-][N+](=O)OCO[N+](=O)[O-]");
    same("1-Butanol, 4-chloro-, 1-acetate", "CC(=O)OCCCCCl");
    same("2-Butyne-1,4-diol, 1,4-dimethanesulfonate", "CS(=O)(=O)OCC#CCOS(C)(=O)=O");
    // 接合名: 環の位置からいちばん近い OH。母体の他の位置は通らない
    same("2-Furanmethanol, 5-nitro-, 2-propanoate", "CCC(=O)OCc1ccc(o1)[N+](=O)[O-]");
    same("1,4-Benzenedimethanol, 1,4-dibenzoate", "O=C(OCc1ccc(COC(=O)c2ccccc2)cc1)c1ccccc1");
    same("2-Thiazolidinethione, 3-benzyl-4-hydroxy-5-(2-hydroxyethyl)-4-methyl-, 5-acetate", "CC(=O)OCCC1SC(=S)N(Cc2ccccc2)C1(C)O");
    same("Silanetriol, 1-phenyl-, 1,1,1-triacetate", "CC(=O)O[Si](OC(C)=O)(OC(C)=O)c1ccccc1");
}

#[test]
fn cas_adduct_ratio_components() {
    // CAS `A--B (m/n)`: `;` 区切りの成分にして比の数だけ並べる
    same("5,7-Dibromo-2-methylquinolin-8-yl benzoate--5,7-dibromoquinolin-8-ol (1/1)", "Cc1ccc2c(Br)cc(Br)c(OC(=O)c3ccccc3)c2n1.Oc1c(Br)cc(Br)c2cccnc12");
    same("Sulfuric acid--quinoline (1/2)", "OS(=O)(=O)O.c1ccc2ncccc2c1.c1ccc2ncccc2c1");
    same("Quinoline--hydrogen chloride (1/2)", "Cl.Cl.c1ccc2ncccc2c1");
    same("2-Methylpyridin-1-ium--4-methylbenzene-1-sulfonate (1/1)", "Cc1cccc[nH+]1.Cc1ccc(S(=O)(=O)[O-])cc1");
    same("N-(2,4-Dimethylphenyl)-5-ethyl-12-oxo-5H,5AH,6H,7H,8H,9H,10H,12H-azepino[2,1-B]quinazoline-3-carboxamide", "CCN1C2CCCCCN2C(=O)c2ccc(C(=O)Nc3ccc(C)cc3C)cc21");
}

#[test]
fn carbamimidamido_and_multiplicative_di_paren() {
    same("3-carbamimidamidopropan-1-ol", "NC(=N)NCCCO");
    same("2,2'-azanediyldi(ethan-1-ol)", "OCCNCCO");
    same("2,2',2''-nitrilotri(ethan-1-ol)", "OCCN(CCO)CCO");
    same("4,4'-methylenedi(cyclohexan-1-amine)", "NC1CCC(CC2CCC(N)CC2)CC1");
    same("methanetetrayltetra(benzene)", "c1ccc(C(c2ccccc2)(c2ccccc2)c2ccccc2)cc1");
}

#[test]
fn hydrazonoyl_imidamide_pyrylium() {
    // carbonohydrazonoyl (C- は炭素、2 は末端の N)、hydrazonoyl の N' = 末端の N
    same("4-chloro-2-(C-phenylcarbonohydrazonoyl)aniline", "NN=C(c1ccccc1)c1cc(Cl)ccc1N");
    same("Methyl 4-{2-[hydroxy(phenyl)acetyl]carbonohydrazonoyl}benzoate", "COC(=O)c1ccc(C=NNC(=O)C(O)c2ccccc2)cc1");
    same("N'-(3-fluorophenyl)-4-phenylthiazole-2-carbohydrazonoyl cyanide", "N#CC(=NNc1cccc(F)c1)c1nc(-c2ccccc2)cs1");
    // `1-N',2-N'-`: k 位の炭素の接尾語の N'
    same("1-N',2-N'-dipyridin-2-ylethanediimidamide", "NC(=Nc1ccccn1)C(N)=Nc1ccccn1");
    // ピリリウム陽イオンの慣用名
    same("1-Benzopyrylium, 2-phenyl-, perchlorate (1:1)", "c1ccc(-c2ccc3ccccc3[o+]2)cc1.[O-]Cl(=O)(=O)=O");
    same("flavylium", "c1ccc(-c2ccc3ccccc3[o+]2)cc1");
    same("9-phenylxanthylium", "c1ccc(-c2c3ccccc3[o+]c3ccccc23)cc1");
}

#[test]
fn hydrazonic_carbonimidate_cis_ester() {
    same("methyl N-[(3-chlorophenyl)methylidene]pyridine-4-carbohydrazonate", "COC(=NN=Cc1cccc(Cl)c1)c1ccncc1");
    same("3,5-Dichloro-4-methoxy-N-propylbenzene-1-carbohydrazonic acid", "CCCNN=C(O)c1cc(Cl)c(OC)c(Cl)c1");
    same("methyl hydrogen phenylcarbonimidate", "COC(O)=Nc1ccccc1");
    same("Ethyl hydrogen benzylidenecarbonohydrazonate", "CCOC(O)=NN=Cc1ccccc1");
    same("Benzyl hydrogen bis(2-chloroethyl)carbonohydrazonate", "OC(=NN(CCCl)CCCl)OCc1ccccc1");
    same("trans-[2-(4-chloro-2-nitroanilino)-2-oxoethyl] (1S,2S)-2-methylcyclopropane-1-carboxylate", "C[C@H]1C[C@@H]1C(=O)OCC(=O)Nc1ccc(Cl)cc1[N+](=O)[O-]");
}

#[test]
fn inner_salt_lowercase_n_and_ring_ium() {
    // CAS の inner salt (双性イオン): 陽電荷ごとに酸の H を 1 つ外す
    same("1-Propanaminium, N,N,N-trimethyl-3-sulfo-, inner salt", "C[N+](C)(C)CCCS(=O)(=O)[O-]");
    same("1-propanaminium, 3-carboxy-2-hydroxy-n,n,n-trimethyl-, inner salt", "C[N+](C)(C)CC(O)CC(=O)[O-]");
    same("1-dodecanaminium, n-(carboxymethyl)-n-dodecyl-n-methyl-, inner salt", "CCCCCCCCCCCC[N+](C)(CCCCCCCCCCCC)CC(=O)[O-]");
    same("1,2,3-oxadiazolium, 5-hydroxy-3-(1-methylpropyl)-, inner salt", "CCC(C)[n+]1cc([O-])on1");
    // 小文字の N ロカント
    same("2-Chloro-n,7-dimethyl-7h-purin-6-amine", "CNc1nc(Cl)nc2ncn(C)c12");
    // 位置のない ium は置換基の付く (指示水素でない) 環の N
    same("1-ethyl-3-methyl-1H-imidazolium", "CCn1cc[n+](C)c1");
    same("1,3-dimethyl-1H-benzimidazolium", "Cn1c[n+](C)c2ccccc21");
}

#[test]
fn heptalene_fusion_atoms() {
    // heptalene の 5a, 10a は縮合原子 (colchicine の benzo[a]heptalene)
    same("benzo[a]heptalene", "C1=CC=C2C=CC=c3ccccc3=C2C=C1");
    same("N-[(7S)-1,2,3,10-tetramethoxy-9-oxo-6,7-dihydro-5H-benzo[a]heptalen-7-yl]acetamide", "COc1ccc2c(cc1=O)[C@@H](NC(C)=O)CCc1cc(OC)c(OC)c(OC)c1-2");
}

#[test]
fn pdb_ligand_italics_and_lambda() {
    // wwPDB の配位子名: `~{R}` はイタリック、`$l^{6}` は λ6
    same("(2~{r},3~{r})-2,3-bis(oxidanyl)butanedioic acid", "C([C@@H]([C@H](C(=O)O)O)O)(=O)O");
    same("~{N}-methyl-1~{H}-indol-3-amine", "CNc1c[nH]c2ccccc12");
    same("1,1-bis(oxidanylidene)-3,4-dihydro-5,1$l^{6},2-benzoxathiazepine", "O=S1(=O)NCCOc2ccccc21");
}

#[test]
fn three_letter_peptides_extended() {
    // Asp/Glu (alpha)、保護基、C 末端の形、非標準の残基
    same("H-Asp-Phe-OH", "N[C@@H](CC(=O)O)C(=O)N[C@@H](Cc1ccccc1)C(=O)O");
    same("L-aspartyl-L-phenylalanine", "N[C@@H](CC(=O)O)C(=O)N[C@@H](Cc1ccccc1)C(=O)O");
    same("Fmoc-Pro-D-Phe-OH", "O=C(O)[C@@H](Cc1ccccc1)NC(=O)[C@@H]1CCCN1C(=O)OCC1c2ccccc2-c2ccccc21");
    same("Boc-Ala-OMe", "COC(=O)[C@H](C)NC(=O)OC(C)(C)C");
    same("Ac-Ala-NH2", "C[C@H](NC(C)=O)C(N)=O");
    same("Ac-Pro-NH2", "CC(=O)N1CCC[C@H]1C(N)=O");
    same("L-valyl-L-prolinamide", "CC(C)[C@H](N)C(=O)N1CCC[C@H]1C(N)=O");
    same("Boc-Ile-Aib-Ile-OMe", "CC[C@H](C)[C@H](NC(=O)OC(C)(C)C)C(=O)NC(C)(C)C(=O)N[C@@H]([C@@H](C)CC)C(=O)OC");
    same("Val-Tyr-Val", "CC(C)[C@H](N)C(=O)N[C@@H](Cc1ccc(O)cc1)C(=O)N[C@@H](C(C)C)C(=O)O");
    same("H-Asn-Gln-NH2", "NC(=O)C[C@H](N)C(=O)N[C@@H](CCC(N)=O)C(N)=O");
}

#[test]
fn peptides_gamma_glutamyl_nonstandard_salts() {
    // グルタチオン (gamma-glutamyl)、入れ子の中の L-glutamyl
    same("L-gamma-glutamyl-L-cysteinylglycine", "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O");
    same("N-[L-glutamyl]-L-valine", "CC(C)[C@H](NC(=O)[C@@H](N)CCC(=O)O)C(=O)O");
    // 慣用名のない残基、pyroglutamyl、Hyp
    same("H-Ala-Abu-OH", "CC[C@H](NC(=O)[C@H](C)N)C(=O)O");
    same("Pyr-His-Pro-NH2", "O=C1CC[C@H](N1)C(=O)N[C@@H](Cc1cnc[nH]1)C(=O)N1CCC[C@H]1C(N)=O");
    same("H-Pro-Hyp-Gly-OH", "OC(=O)CNC(=O)[C@@H]1C[C@@H](O)CN1C(=O)[C@@H]1CCCN1");
    same("H-Ala-betaAla-OH", "C[C@H](N)C(=O)NCCC(=O)O");
    // N 置換アミドの末端と塩
    same("L-alanyl-N-(4-nitrophenyl)-L-alaninamide", "C[C@H](N)C(=O)N[C@@H](C)C(=O)Nc1ccc(cc1)[N+](=O)[O-]");
    same("Leu-Nle-NH2.HCl", "CCCC[C@H](NC(=O)[C@@H](N)CC(C)C)C(N)=O.Cl");
}

#[test]
fn glycerophospholipids_and_choline_esters() {
    // LIPID MAPS: sn を書かない glycero-3-phospho も sn。コリンは双性イオン
    same(
        "1,2-di-(4Z-octadecenoyl)-sn-glycero-3-phosphocholine",
        "CCCCCCCCCCCCC/C=C\\CCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CC/C=C\\CCCCCCCCCCCCC",
    );
    same("1-Tridecanoyl-sn-glycero-3-phosphoserine", "CCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](C(=O)O)N)O");
    same(
        "1-(11Z-docosenoyl)-2-dodecanoyl-glycero-3-phospho-(1'-sn-glycerol)",
        "CCCCCCCCCCCC(=O)O[C@H](COC(=O)CCCCCCCCC/C=C\\CCCCCCCCCC)COP(=O)(O)OC[C@H](CO)O",
    );
    same(
        "1-(11Z-hexadecenoyl)-2-pentadecanoyl-sn-glycero-3-phosphoethanolamine",
        "CCCCCCCCCCCCCCC(=O)O[C@H](COC(=O)CCCCCCCCC/C=C\\CCCC)COP(=O)(O)OCCN",
    );
    // O-アシルコリン (C ではなく O に)、フルオロは C のまま
    same("acetylcholine chloride", "CC(=O)OCC[N+](C)(C)C.[Cl-]");
    same("3,4-Dimethoxycinnamoylcholine chloride", "COc1ccc(C=CC(=O)OCC[N+](C)(C)C)cc1OC.[Cl-]");
    same("succinylcholine chloride", "C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C.[Cl-].[Cl-]");
    same("phosphocholine chloride", "C[N+](C)(C)CCOP(=O)(O)O.[Cl-]");
    same("Fluorocholine", "FC[N+](C)(C)CCO");
    // 化合物番号の後置、exo/endo、`trans 4-`
    same("2-(pyridin-3-yl)-4-(pyridin-3-ylmethylene)oxazol-5(4H)-one (IIIg)", "O=C1OC(=NC1=Cc1cccnc1)c1cccnc1");
    same("(3-endo)-3-methoxy-8-azabicyclo[3.2.1]octane", "COC1CC2CCC(C1)N2");
    same("exo-3-Fluoro-8-azabicyclo-[3.2.1]octane hydrochloride", "FC1CC2CCC(C1)N2.Cl");
    same("trans 4-Isobutoxycyclohexanamine hydrochloride", "CC(C)CO[C@H]1CC[C@H](N)CC1.Cl");
}

#[test]
fn lipid_maps_shorthand() {
    // `PC(sn1/sn2)`, `TG(sn1/sn2/sn3)`, `DG(.../0:0)`, O-/P- (エーテル・プラスマロゲン), `[isoN]`
    same(
        "PC(24:1(15Z)/18:1(11Z))",
        "CCCCCCCC/C=C\\CCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCC/C=C\\CCCCCC",
    );
    same("PS(17:0/17:0)", "CCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](C(=O)O)N)OC(=O)CCCCCCCCCCCCCCCC");
    // (PubChem の TG はこの向きのものと逆の向きのものがある。タグのない TG は逆の向き (sn-1 から H, sn-3, O2 が時計回り)
    // が 9 割以上なのでそちらに合わせる。`[isoN]` は PC と同じ向き)
    same("TG(14:0/14:0/14:1(9Z))", "CCCCCCCCCCCCCC(=O)OC[C@@H](COC(=O)CCCCCCC/C=C\\CCCC)OC(=O)CCCCCCCCCCCCC");
    same(
        "DG(22:4(7Z,10Z,13Z,16Z)/20:1(11Z)/0:0)",
        "CCCCCCCC/C=C\\CCCCCCCCCC(=O)O[C@@H](CO)COC(=O)CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCCC",
    );
    same(
        "PI(20:4(5Z,8Z,11Z,14Z)/0:0)",
        "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)OC[C@H](COP(=O)(O)OC1C([C@@H](C(C(C1O)O)O)O)O)O",
    );
    same("TG(16:0/14:0/18:1(9Z))[iso6]", "CCCCCCCCCCCCCCCC(=O)OC[C@H](COC(=O)CCCCCCC/C=C\\CCCCCCCC)OC(=O)CCCCCCCCCCCCC");
    same("PE(O-16:0/0:0)", "CCCCCCCCCCCCCCCCOC[C@@H](O)COP(=O)(O)OCCN");
}

#[test]
fn sphingoid_bases() {
    // D-erythro (2S,3R)、phyto は 4-OH で (2S,3S,4R)、鎖長の語、1-頭部
    same("sphingosine", "CCCCCCCCCCCCC/C=C/[C@@H](O)[C@@H](N)CO");
    same("N-icosanoyl-15-methylhexadecasphing-4-enine", "CCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO)[C@@H](/C=C/CCCCCCCCCC(C)C)O");
    same(
        "N-(tetracosanoyl)-sphing-4-enine-1-phosphocholine",
        "CCCCCCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](COP(=O)([O-])OCC[N+](C)(C)C)[C@@H](/C=C/CCCCCCCCCCCCC)O",
    );
    same("N-(2-hydroxy-tetracosanoyl)-4E,6E-hexadecasphingadienine-1-phosphoethanolamine", "CCCCCCCCCCCCCCCCCCCCCCC(C(=O)N[C@@H](COP(=O)(O)OCCN)[C@@H](/C=C/C=C/CCCCCCCCC)O)O");
    same("phytosphingosine", "CCCCCCCCCCCCCC[C@@H](O)[C@@H](O)[C@@H](N)CO");
}

#[test]
fn carbohydrate_templates() {
    // 単糖の環形 (PubChem の参照)、アノマー未指定、慣用名、配糖体、glycosyl、O-置換、deoxy
    same("D-Glucose", "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O");
    same("beta-D-Galactopyranose", "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O");
    same("alpha-L-Arabinofuranose", "C([C@H]1[C@@H]([C@H]([C@@H](O1)O)O)O)O");
    same("L-Rhamnose", "C[C@H]1[C@@H]([C@H]([C@H](C(O1)O)O)O)O");
    same("N-Acetyl-D-Glucosamine", "CC(=O)N[C@@H]1[C@H]([C@@H]([C@H](OC1O)CO)O)O");
    same("Methyl beta-D-glucopyranoside", "CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O");
    same("Sucrose", "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O");
    same("Maltose", "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@H](OC([C@@H]([C@H]2O)O)O)CO)O)O)O)O");
    same("2,3,4,6-tetra-O-acetyl-beta-D-glucopyranose", "CC(=O)OC[C@H]1O[C@@H](O)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O");
    // 位置付きのリン酸エステルと金属塩 (以前は塩だけ読んでリン酸を捨てていた)
    same("Adenosine, 5'-(dihydrogen phosphate), disodium salt", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O.[Na+].[Na+]");
    same("Adenosine 5'-(tetrahydrogen triphosphate)", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O");
}

#[test]
fn carbohydrate_abbreviations_and_deoxy_configs() {
    // `2-deoxy-D-erythro-pentofuranosyl` = 2-deoxy-D-ribofuranosyl, `b-D-`, `2-C-methyl`, `9H-(glycosyl)`
    same("1-(2-deoxy-beta-D-erythro-pentofuranosyl)thymine", "CC1=CN([C@H]2C[C@H](O)[C@@H](CO)O2)C(=O)NC1=O");
    same("2-deoxy-D-arabino-hexopyranose", "OC1C[C@@H](O)[C@H](O)[C@@H](CO)O1");
    same("2,3,4,6-tetra-O-acetyl-b-D-glucopyranose", "CC(=O)OC[C@H]1O[C@@H](O)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O");
    same(
        "N6-Cyclopentyl-9H-(2-C-methyl-5-chloro-5-deoxy-beta-D-ribofuranosyl)adenine",
        "C[C@@]1(O)[C@H](O)[C@@H](CCl)O[C@H]1n1cnc2c(NC3CCCC3)ncnc21",
    );
}

#[test]
fn deep_nested_failure_is_bounded() {
    // 途中で切れた長い核酸複合体の名前: 入れ子の読み直しが段ごとに掛け算で増えて終わらなかった
    let name = "2-[13-[6-[2-[2-[2-[2-[3-[3-[[6-[(3',6'-dihydroxy-3-oxospiro[2-benzofuran-1,9'-xanthene]-5-carbonyl)amino]-2-[[hydroxy-[3-[hydroxy-[3-[hydroxy-[[(2S,3S)-3-[hydroxy-[[(2R)-3-[hydroxy-[[(2S,3S)-3-hydroxyoxolan-2-yl]methoxy]phosphinothioyl]oxyoxolan-2-yl]methoxy]phosphinothioyl]oxyoxolan-2-yl]methoxy]phosphoryl]oxypropoxy]phosphoryl]oxypropoxy]phosphoryl]oxymethyl]hexoxy]-hydroxyphosphoryl]oxypropoxy-hydroxyphosphoryl]oxypropoxy-hydroxyphosphoryl]oxyethoxy]ethoxy]ethoxy]ethylamino]-6-oxohexanoyl]-3,4,5,13-tetrazatetracyclo[13.4.0.02,6.07,12]nonadeca-1(19),4,7,9,11,15,17-heptaen-3-yl]ethyl propanoate";
    let t = std::time::Instant::now();
    let _ = name2struct::parse(name);
    assert!(t.elapsed() < std::time::Duration::from_secs(30), "took {:?}", t.elapsed());
}

#[test]
fn sugar_acetals_furanoses_aglycone_glycosides() {
    // `2,3-O-isopropylidene` = O2 と O3 を橋かけ、`1,2:5,6-di-O-` は対ごと、アルドヘキソフラノース
    same("2,3-O-isopropylidene-beta-D-ribofuranose", "CC1(C)O[C@@H]2[C@H](O1)[C@@H](CO)O[C@H]2O");
    same("4,6-O-benzylidene-D-glucopyranose", "OC1O[C@@H]2COC(c3ccccc3)O[C@H]2[C@H](O)[C@H]1O");
    same("alpha-D-glucofuranose", "C([C@H]([C@@H]1[C@@H]([C@H]([C@H](O1)O)O)O)O)O");
    same("beta-D-galactofuranose", "C([C@H]([C@H]1[C@@H]([C@H]([C@@H](O1)O)O)O)O)O");
    same("1,2:5,6-Di-O-isopropylidene-alpha-D-glucofuranose", "CC1(C)O[C@H]2O[C@H]([C@H]3COC(C)(C)O3)[C@H](O)[C@H]2O1");
    // アグリコンの位置の O-グリコシド
    same("Kaempferol 7-O-beta-D-glucopyranoside", "OC[C@H]1O[C@@H](Oc2cc(O)c3c(=O)c(O)c(-c4ccc(O)cc4)oc3c2)[C@H](O)[C@@H](O)[C@@H]1O");
    // 糖の `5-O-toluoyl` は o-toluoyl ではなく p-トルオイルエステル
    same("Methyl 2-deoxy-5-O-toluoyl-L-ribofuranoside", "COC1C[C@@H](O)[C@H](COC(=O)c2ccc(C)cc2)O1");
}

#[test]
fn glycosidic_linkages_and_trivial_sugars() {
    // `A-(1->4)-B` は B の 4-O-(A)。矢印 → は -> (以前は normalize が文字の境界で panic)
    same("beta-D-galactopyranosyl-(1->4)-D-glucopyranose", "OC1O[C@H](CO)[C@@H](O[C@@H]2O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O");
    same(
        "alpha-D-glucopyranosyl-(1→4)-alpha-D-glucopyranosyl-(1→4)-D-glucopyranose",
        "OC1O[C@H](CO)[C@@H](O[C@H]2O[C@H](CO)[C@@H](O[C@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O",
    );
    same("methyl alpha-D-mannopyranosyl-(1-6)-alpha-D-mannopyranoside", "CO[C@H]1O[C@H](CO[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@@H]2O)[C@@H](O)[C@H](O)[C@@H]1O");
    // フラボノイドの短い糖の語 (PubChem の既定の立体)
    same(
        "Kaempferol 3-rhamnosyl-(1->2)-galactoside",
        "O1C(=C(O[C@@H]2O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O[C@@H]2O[C@@H](C)[C@H](O)[C@@H](O)[C@H]2O)C(=O)C2=C(O)C=C(O)C=C12)C1=CC=C(O)C=C1",
    );
    // アルジトール・アルドン酸・アスコルビン酸 (PubChem の参照)
    same("Sorbitol", "C([C@H]([C@H]([C@@H]([C@H](CO)O)O)O)O)O");
    same("D-Mannitol", "C([C@H]([C@H]([C@@H]([C@@H](CO)O)O)O)O)O");
    same("Galactitol", "C([C@H]([C@@H]([C@@H]([C@H](CO)O)O)O)O)O");
    same("Gluconic Acid", "C([C@H]([C@H]([C@@H]([C@H](C(=O)O)O)O)O)O)O");
    same("L-Ascorbic Acid", "C([C@@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O");
    same("Raffinose", "C([C@@H]1[C@@H]([C@@H]([C@H]([C@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@H](O2)O[C@]3([C@H]([C@@H]([C@H](O3)CO)O)O)CO)O)O)O)O)O)O)O");
    same("Lactulose", "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@@]([C@H]2O)(CO)O)CO)O)O)O)O");
}

#[test]
fn non_ascii_characters_do_not_panic() {
    // 写像で ASCII にならない文字は失敗で返す (以前はバイト位置の切り出しで panic)
    for name in [
        "Süchembl28583513",
        "(R)-ücyclohexyl-[5-[[3-(phenoxymethyl)-1-azoniabicyclo[2.2.2]octan-1-yl]methyl]-1,3-oxazol-2-yl]-phenylmethanol bromide",
        "tricyclo[5.2.1.02中,6]decane-1,2-diol",
        "Trichloro-[chloro(methyl)silyl]silane™",
        "ent-x→y",
    ] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
    // 幅のない空白は捨てる、‘’“” は prime
    same("eth\u{200B}anol", "CCO");
}

#[test]
fn pubchem_semicolon_alkali_metals_stay_cations() {
    // PubChem の `;` の成分のアルカリ・アルカリ土類金属は、全体がつり合わなくても陽イオン。金属だけなら中性
    same("sodium;2-methylpropane", "[Na+].CC(C)C");
    same("lithium;fluoroethane;methane", "[Li+].CCF.C");
    same("Calcium;lutetium", "[Ca].[Lu]");
}

#[test]
fn out_of_alphabetical_order_prefixes_nest() {
    // `methyliminophosphane` = (methylimino)phosphane: 兄弟なら imino(methyl) と書くので入れ子 (PubChem)
    same("methyliminophosphane", "CN=P");
    same("phenyliminophosphane", "P=Nc1ccccc1");
    same("ethylmethylphosphane", "CCPC");
}

#[test]
fn element_components_and_small_inorganics() {
    // PubChem の成分の元素名は中性の原子、`bis(oxygen(2-))` は酸化物イオン、無機の小分子
    same("argon;methane", "[Ar].C");
    same("uranium;vanadium", "[U].[V]");
    same("bis(oxygen(2-));chromium(3+)", "[O-2].[O-2].[Cr+3]");
    same("sulfur trioxide;pyridine", "O=S(=O)=O.c1ccncc1");
    same("deuterium monohydride", "[2H][H]");
    same("radium chloride", "[Ra+2].[Cl-].[Cl-]");
    // 陽イオンの表にない元素 + 陰イオンの語は塩にしない (共有結合の化合物)
    assert!(name2struct::parse("uranium hexafluoride").is_err());
    assert!(name2struct::parse("xenon difluoride").is_err());
}

#[test]
fn high_multipliers_and_kis_charged_ions() {
    // 11 以上の -kis と 21 以上の倍数、`tris(platinum(2+))` = 3 [Pt+2]
    same("undecakis(2-methylpropane)", &["CC(C)C"; 11].join("."));
    same("henicosakis(methane)", &["C"; 21].join("."));
    same("tris(platinum(2+))", "[Pt+2].[Pt+2].[Pt+2]");
    same("bis(iron(3+))", "[Fe+3].[Fe+3]");
}

#[test]
fn pubchem_component_multipliers_and_small_acids() {
    // `;` の成分全体の `(yttrium)` と、空白を含む成分の `bis(...)`
    same("bis(yttrium);methane", "[Y].[Y].C");
    same("(yttrium);ethane", "[Y].CC");
    same("bis(methyl prop-2-enoate);sodium", "C=CC(=O)OC.C=CC(=O)OC.[Na+]");
    same("hypochlorous acid;sodium", "OCl.[Na+]");
    same("perchloric acid", "OCl(=O)(=O)=O");
    same("oxaldehyde", "O=CC=O");
}

#[test]
fn substituted_metal_cations() {
    // PubChem `chlorozinc(1+)`, `dimethylsilylidenezirconium(2+)`: 置換基の付いた単核の金属に電荷
    same("chlorozinc(1+)", "Cl[Zn+]");
    same("dichloroplatinum(2+)", "Cl[Pt+2]Cl");
    same("dimethylsilylidenezirconium(2+);dichloride", "C[Si](C)=[Zr+2].[Cl-].[Cl-]");
    same("Cyclohexylidenezirconium(2+)", "[Zr+2]=C1CCCCC1");
    // ローマ数字 (酸化数) は金属の電荷にしない、`bis(ethylaluminum(2+))` は diethyl にしない
    assert!(name2struct::parse("Tris(butan-1-olate);bis(ethylaluminum(2+))").map_or(true, |r| r.to_smiles().unwrap() != "C(CCC)[O-].C(CCC)[O-].C(CCC)[O-].[Al+2](CC)CC"));
}

#[test]
fn glucuronides() {
    // `A 3-glucuronide` = 3-O-(β-D-グルクロノシル)、`R beta-D-glucopyranosiduronic acid` = 1-O-R
    same("estradiol 3-glucuronide", "C[C@]12CC[C@H]3[C@@H](CCc4cc(O[C@@H]5O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]5O)ccc43)[C@@H]1CC[C@@H]2O");
    same("phenyl beta-D-glucopyranosiduronic acid", "O=C(O)[C@H]1O[C@@H](Oc2ccccc2)[C@H](O)[C@@H](O)[C@@H]1O");
    same("Methyl-beta-D-glucopyranosiduronic acid", "CO[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O");
}

#[test]
fn garbled_beta_and_3_deoxy_sugars() {
    // PubChem の `|A-D-` は β、`|A-Darabino` はハイフンも落ちている
    same("9-(|A-D-arabinofuranosyl)adenine", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@@H]1O");
    // 3-deoxy の erythro-pento = ribo (C2, C4 が同じ側)
    same("5-(3-Deoxy-beta-D-erythro-pentofuranosyl)-2,4(1H,3H)-pyrimidinedione", "O=c1[nH]cc([C@@H]2O[C@H](CO)C[C@H]2O)c(=O)[nH]1");
    same("7-(2,4-Di-C-methyl-beta-D-ribofuranosyl)-7H-pyrrolo[2,3-d]pyrimidin-4-amine", "C[C@]1(O)[C@H](n2ccc3c(N)ncnc32)O[C@](C)(CO)[C@H]1O");
}

#[test]
fn hydroxamic_acids_and_alcohol_ethers() {
    // ヒドロキサム酸 = N-ヒドロキシアミド
    same("Benzohydroxamic acid", "O=C(NO)c1ccccc1");
    same("N-Methylacetohydroxamic acid", "CC(=O)N(C)O");
    same("Acetohydroxamic acid, 2-(4-butoxyphenyl)-", "CCCCOc1ccc(CC(=O)NO)cc1");
    same("Suberohydroxamic acid", "O=C(CCCCCCC(=O)NO)NO");
    same("2,4-Pyridinedicarbohydroxamic acid", "O=C(NO)c1ccnc(C(=O)NO)c1");
    same("2-methyl-1,2,3,4-tetrahydroisoquinoline-3-hydroxamic acid", "CN1Cc2ccccc2CC1C(=O)NO");
    // `benzyl alcohol methyl ether` は 1 つの ether
    same("benzyl alcohol methyl ether", "COCc1ccccc1");
    same("Gossypetin 3,7,8,3',4'-pentamethyl ether", "COc1ccc(-c2oc3c(OC)c(OC)cc(O)c3c(=O)c2OC)cc1OC");
}

#[test]
fn glued_sulfonic_acid_and_organotin_diacetates() {
    same("1,5-Naphthalenedisulfonicacid, 3-isothiocyanato-", "O=S(=O)(O)c1cc(N=C=S)cc2c(S(=O)(=O)O)cccc12");
    // 単数の `tributyltin acetate` と同じく共有結合 (中性の酢酸を別成分にしない)
    same("dibutyltin diacetate", "CCCC[Sn](CCCC)(OC(C)=O)OC(C)=O");
    same("Lead, dipentyl-, diacetate", "CCCCC[Pb](CCCCC)(OC(C)=O)OC(C)=O");
}

#[test]
fn cas_phenol_ester_word() {
    // CAS の索引名 `Phenol, X-, acetate` はエステル (PubChem の参照は混合物とエステルが半々)
    same("Phenol, 2,6-diiodo-, acetate", "CC(=O)Oc1c(I)cccc1I");
    same("Phenol, 4-chloro-, benzoate", "O=C(Oc1ccc(Cl)cc1)c1ccccc1");
    // 塩の語はエステルにしない
    same("Phenol, 4-nitro-, hydrochloride", "Cl.Oc1ccc([N+](=O)[O-])cc1");
}

#[test]
fn cas_absolute_plus_ring_cis_trans() {
    // CAS `(1R-trans)-`: 1 位の絶対配置 + 環の相対配置
    same("Cyclohexanol, 2-methyl-, (1R-trans)-", "C[C@@H]1CCCC[C@H]1O");
    same("Cyclohexanol, 2-methyl-, [1S-cis]-", "C[C@@H]1CCCC[C@@H]1O");
    same("(1R,trans)-2-methylcyclohexan-1-ol", "C[C@@H]1CCCC[C@H]1O");
}

#[test]
fn trideoxy_sugar_configuration() {
    // `3-amino-2,3,6-trideoxy-L-lyxo-hexo` (daunosamine): C3 は置換基があるので立体中心のまま、2-deoxy の lyxo = galacto
    same("methyl 3-amino-2,3,6-trideoxy-alpha-L-lyxo-hexopyranoside", "CO[C@H]1C[C@H](N)[C@H](O)[C@H](C)O1");
}

#[test]
fn unconfigured_sugars() {
    // D-/L- のない `hexopyranosyl`, `pentofuranosyl` (立体なし)。1 位の OH は外す
    same("9-pentofuranosyl-9H-purin-6-amine", "Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O");
    same("methyl hexopyranoside", "COC1OC(CO)C(O)C(O)C1O");
    same("3-[(2,6-dideoxyhexopyranosyl)oxy]propan-1-ol", "CC1OC(OCCCO)CC(O)C1O");
    same("9-(5-O-Phosphonopentofuranosyl)-1,9-dihydro-6H-purin-6-one", "O=c1[nH]cnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O");
}

#[test]
fn multiplied_unit_primed_locants_per_copy() {
    // `N,N'-...diurea`: 1 つ目の写しの N, N' に読むと 2 つ目の写しが離れる。写しごとに 1 つ
    same("N,N'-(1,4-phenylene)diurea", "NC(=O)Nc1ccc(NC(N)=O)cc1");
    same("N,N''-(1,4-phenylene)diurea", "NC(=O)Nc1ccc(NC(N)=O)cc1");
    same("N,N'-(cyclohexane-1,3-diyl)diguanidine", "N=C(N)NC1CCCC(NC(=N)N)C1");
    same("N,N'-(propane-1,3-diyl)diacetamide", "CC(=O)NCCCNC(C)=O");
}

#[test]
fn salt_ratios_hydrates_and_acid_tails() {
    // `X, hydrochloride, hydrate (1:2:2)`: 比は名前の順 (化合物 : HCl : 水)
    same("Acetamide, N-methyl-, hydrochloride, hydrate (1:2:2)", "CNC(C)=O.Cl.Cl.O.O");
    same("Methanone, diphenyl-, hydrochloride, hydrate (2:2:1)", "O=C(c1ccccc1)c1ccccc1.O=C(c1ccccc1)c1ccccc1.Cl.Cl.O");
    // 水和の語があっても中性の塩基の付加物は中性の酸
    same("Guanidine, 1-methyl-, sulfate, hydrate", "CNC(=N)N.O=S(=O)(O)O.O");
    // `methyl X-benzoate formate`: methyl は隣のエステルの語に付き、最後の酸付加の語は中性の酸
    same("methyl 4-aminobenzoate formate", "COC(=O)c1ccc(N)cc1.O=CO");
    same("ethyl 4-aminobenzoate trifluoroacetate", "CCOC(=O)c1ccc(N)cc1.O=C(O)C(F)(F)F");
    // 陽イオンのエステルの後は対イオンのまま
    same("1-methylpyridin-1-ium-4-yl acetate formate", "CC(=O)Oc1cc[n+](C)cc1.O=C[O-]");
    same("sodium dithionate", "[Na+].[Na+].O=S(=O)([O-])S(=O)(=O)[O-]");
}

#[test]
fn lambda_with_charge_and_small_inorganics() {
    // λ は電荷を付ける前の結合数 (-ide は 1 減り、-uide と -ium は 1 増える)
    same("dimethyl-lambda3-iodanide", "C[I-]C");
    same("1-Methyliodanuidyloctane", "CCCCCCCC[I-]C");
    same("potassium; hexafluoro-lambda5-phosphanuide", "[K+].F[P-](F)(F)(F)(F)F");
    same("pentafluorosilanuide", "F[Si-](F)(F)(F)F");
    same("Potassium cyanate", "C(#N)[O-].[K+]");
    same("Potassium thiocyanate", "C(#N)[S-].[K+]");
    same("methyl thiocyanate", "CSC#N");
    same("Silver telluride", "[Ag+].[Ag+].[Te-2]");
    // 以前はヨードベンゼンと塩化物、GeH3+ と読んでいた
    same("Iodine monochloride", "ClI");
    same("Germanium", "[Ge]");
    same("Sulfur trioxide", "O=S(=O)=O");
    same("Deuterium hydride", "[2HH]");
    same("hexafluorogermanium(2-)", "F[Ge-2](F)(F)(F)(F)F");
    // 元素名と陰イオンの並びにはしない
    for n in ["sulfur hexafluoride", "silicon tetrachloride", "germanium tetrachloride"] {
        assert!(name2struct::parse(n).is_err(), "{n}");
    }
}

#[test]
fn large_polycycles_and_charge_zero() {
    same("undecacyclo[9.9.0.0^{2,9}.0^{3,7}.0^{4,20}.0^{5,18}.0^{6,16}.0^{8,15}.0^{10,14}.0^{12,19}.0^{13,17}]icosane", "C12C3C4C5C1C6C7C5C8C4C9C3C1C2C6C2C7C8C9C12");
    // 上付きの印があれば、橋の長さとの境は 1 通り
    same("tricyclo[2.2.1.0^{2,6}]heptane", "C1C2CC3C1C3C2");
    same("benzene-1,2-bis(thiolate)", "[S-]c1ccccc1[S-]");
    same("cyclohexanide", "C1CC[CH-]CC1");
    same("ethanide", "C[CH2-]");
    same("lead(0)", "[Pb]");
    same("tantalum(5+)", "[Ta+5]");
    same("(5-14C)-1,3-dioxane", "C1[14CH2]COCO1");
    // 電荷まで書いてあれば個数も書いたとおり
    same("sodium(1+); methyl phosphate", "[Na+].COP(=O)([O-])[O-]");
    same("10-(2-methylbicyclo[3.2.0]heptan-3-yl) 1-methyl decanedioate", "COC(=O)CCCCCCCCC(=O)OC1CC2CCC2C1C");
    same("4-tert-butyl 1-methyl 2-acetamidobutanedioate; ethane", "COC(=O)C(NC(C)=O)CC(=O)OC(C)(C)C.CC");
    // 以前は六員環 (`iod` + `ine`) と読んでいた
    same("Iodine", "II");
    same("Bromine", "BrBr");
    same("Chlorine", "ClCl");
}

#[test]
fn polyradicals_and_small_inorganics() {
    same("cyclopentane-1,2,3,4,5-pentayl; iron", "[CH]1[CH][CH][CH][CH]1.[Fe]");
    same("ethane-1,2-diyl", "[CH2][CH2]");
    same("trichlorolanthanum; samarium", "Cl[La](Cl)Cl.[Sm]");
    same("thiosulfuric acid", "OS(=O)(=S)O");
    same("perchloric acid", "OCl(=O)(=O)=O");
    same("disulfanediide", "[S-][S-]");
    same("dioxidanediide", "[O-][O-]");
    // 位置を書いた 2 つ以上の遊離原子価は多価ラジカル (P-71.2.3)
    same("propane-1,3-diyl", "[CH2]C[CH2]");
    same("(139La)lanthanum", "[139La]");
    same("(34S)sulfane", "[34SH2]");
    same("(43K)potassium(1+)", "[43K+]");
    same("(22Na)sodium(1+) chloride", "[22Na+].[Cl-]");
    same("(43K)potassium", "[43K]");
    // 電荷を書いた金属の錯体は個数も書いたとおり
    same("chlorocobalt(2+); ethanethiolate; ethanethiolate", "[Co+2]Cl.CC[S-].CC[S-]");
    same("4-(benzeneseleninyl)benzoic acid", "OC(=O)c1ccc(cc1)[Se](=O)c1ccccc1");
    same("astatanylbenzene", "[At]c1ccccc1");
    same("dioxouranium(2+)", "O=[U+2]=O");
}

/// 100 以上の語幹、11 以上の `...kis`、読みの候補が多い深い入れ子。
#[test]
fn large_numbers_and_deep_nesting() {
    same("hectane", &"C".repeat(100));
    same("pentacontahectane", &"C".repeat(150));
    same("dodictane", &"C".repeat(202));
    // Boc で保護した Lys の 8 残基: `(tert-butoxycarbonyl)` の読みが括弧ごとに 3 倍になっていた
    let name = "2-[2-(2-{2-[2-(2-{2-[2-acetamido-6-[(tert-butoxycarbonyl)amino]hexanamido]-6-[(tert-butoxycarbonyl)amino]hexanamido}-6-[(tert-butoxycarbonyl)amino]hexanamido)-6-[(tert-butoxycarbonyl)amino]hexanamido]-6-[(tert-butoxycarbonyl)amino]hexanamido}-6-[(tert-butoxycarbonyl)amino]hexanamido)-6-[(tert-butoxycarbonyl)amino]hexanamido]-6-[(tert-butoxycarbonyl)amino]hexanoic acid";
    same(name, &format!("CC(=O){}O", "NC(CCCCNC(=O)OC(C)(C)C)C(=O)".repeat(8)));
    let ring = format!("C1{}CC1", "C(OC)".repeat(11));
    same("1,2,3,4,5,6,7,8,9,10,11-undecakis(methoxy)cyclotetradecane", &ring);
    same(
        "{4-[(4-{[3-({2-[(2-{3-[(4-aminobutyl)(methyl)amino]propanamido}ethyl)disulfanyl]ethyl}amino)-3-oxopropyl][3-({2-[(2-butanamidoethyl)disulfanyl]ethyl}amino)-3-oxopropyl]amino}butyl)carbamoyl]phenyl}boronic acid",
        "OB(O)c1ccc(cc1)C(=O)NCCCCN(CCC(=O)NCCSSCCNC(=O)CCC)CCC(=O)NCCSSCCNC(=O)CCN(C)CCCCN",
    );
}

#[test]
fn table_actinide_cation_with_unbalanced_anion_count() {
    // 表の陽イオン (`uranium` = U4+) でも、書いた数の陰イオンとつり合わなければ塩にしない
    assert!(name2struct::parse("uranium hexafluoride").is_err());
    same("uranium tetrafluoride", "[U+4].[F-].[F-].[F-].[F-]");
    same("plutonium chloride", "[Pu+4].[Cl-].[Cl-].[Cl-].[Cl-]");
}

#[test]
fn cas_ratio_oxoacid_esters() {
    // CAS の `Alcohol, X-, phosphate (3:1)` はアルコールのトリエステル (アミンを含めば塩)
    same("Ethanol, 2,2,2-trifluoro-, phosphite (3:1)", "FC(F)(F)COP(OCC(F)(F)F)OCC(F)(F)F");
    same("Phenol, pentachloro-, phosphate (3:1) (8CI,9CI)", "Clc1c(Cl)c(Cl)c(OP(=O)(Oc2c(Cl)c(Cl)c(Cl)c(Cl)c2Cl)Oc2c(Cl)c(Cl)c(Cl)c(Cl)c2Cl)c(Cl)c1Cl");
    same("Butanol, 2-chloro-2-nitro-, phosphate (3:1)", "CCC(Cl)([N+](=O)[O-])COP(=O)(OCC(Cl)(CC)[N+](=O)[O-])OCC(Cl)(CC)[N+](=O)[O-]");
    same("Silanol, trimethyl-, carbonate (2:1)", "C[Si](C)(C)OC(=O)O[Si](C)(C)C");
    same("Phenol, 4-amino-2-methyl-, sulfate (2:1)", "Cc1cc(N)ccc1O.Cc1cc(N)ccc1O.OS(=O)(=O)O");
    same("Glycine, N-(4-chloro-m-tolyl)-, ethyl ester (7CI,8CI)", "CCOC(=O)CNc1ccc(Cl)c(C)c1");
}

#[test]
fn ylidene_ring_assemblies_lambda_inner_rings_and_salt_oxides() {
    // `bi(...ylidene)` は成分を二重結合でつなぐ環集合
    same("1,1'-bi(cyclohexylidene)", "C1CCC(CC1)=C1CCCCC1");
    same("[2,2'-Bi(1,3-dithiolylidene)]-4,4',5,5'-tetracarbaldehyde", "O=CC1=C(C=O)SC(S1)=C1SC(C=O)=C(C=O)S1");
    same("[3,3'-biindolinylidene]-2,2'-dione", "O=C1Nc2ccccc2C1=C1C(=O)Nc2ccccc21");
    // 括弧の中の λ のロカントは内側の環の基のもの
    same("3-(5,5-Dioxo-5H-5lambda6-dibenzothiophen-3-yloxy)-1-aza-bicyclo[2.2.2]octane", "O=S1(=O)c2ccccc2-c2ccc(OC3CN4CCC3CC4)cc21");
    same("5,5-dioxo-5H-5lambda6-dibenzothiophen-3-ylmethanol", "OCc1ccc2-c3ccccc3S(=O)(=O)c2c1");
    // 塩の後ろの oxide は陰イオンの化合物のもの
    same("Lithium 2-thia-1-azabicyclo[2.1.1]hexane-4-carboxylate 2,2-dioxide", "[Li+].[O-]C(=O)C12CN(C1)S(=O)(=O)C2");
    same("sodium thiophene-2-carboxylate 1,1-dioxide", "[Na+].[O-]C(=O)C1=CC=CS1(=O)=O");
}

#[test]
fn alkali_metal_organyls_are_ionic() {
    same("Potassium, butyl-", "[K+].[CH2-]CCC");
    same("Methylpotassium", "[K+].[CH3-]");
    // 母体の sodium は共有結合のまま (struct2name の読み戻し)、接頭語の sodio はイオン
    same("phenylsodium", "[Na]c1ccccc1");
    same("Trans-methyl 2'-Sodiosulfostilbene-4-carboxylate", "COC(=O)c1ccc(/C=C/c2ccccc2S(=O)(=O)[O-])cc1.[Na+]");
    same("1lambda3-iodacyclohexa-1,3,5-trien-4-ylmethanol", "OCC1=CC=IC=C1");
}

#[test]
fn nitrile_oxides_and_nested_prefix_after_element_locant() {
    // 位置のない oxide はニトリルの N (第三級アミンがあればそちら)
    same("pyridine-3-carbonitrile oxide", "[O-][N+]#Cc1cccnc1");
    same("benzonitrile oxide", "[O-][N+]#Cc1ccccc1");
    same("pyridine N-oxide", "[O-][n+]1ccccc1");
    // PubChem の `N-phenylmethoxycarbonylanilino`: 数字のロカントの並ぶ中のロカントのない接頭語は前の接頭語の入れ子
    same("3-(5-chloro-2-methoxy-N-phenylmethoxycarbonylanilino)propanoic acid", "COc1ccc(Cl)cc1N(CCC(=O)O)C(=O)OCc1ccccc1");
    same("N,N-dimethylmethoxyacetamide", "COCC(=O)N(C)C");
}

#[test]
fn hydrogen_left_after_added_hydrogen_goes_to_lowest_locant() {
    // `2(1H)-one` だけでは二重結合を置けない: 残りの水素は最小のロカント (N3)。OPSIN と同じ
    same("imidazo[4,5-d]pyridazin-2(1H)-one", "O=C1Nc2cnncc2N1");
    same("pyrrolo[3,4-b]pyridin-7(1H)-one", "N1C2=C(C=CC1)C=NC2=O");
}

#[test]
fn crowded_brackets_are_widened_alone() {
    // 括弧の中の候補の上限で正しい読みが捨てられる深い入れ子: 括弧の中だけを広げて読み直す
    same("2-[[3-(1H-1,2,4-triazol-5-ylsulfanylmethyl)phenyl]methylcarbamoylamino]acetic acid", "OC(=O)CNC(=O)NCc1cccc(CSc2ncn[nH]2)c1");
}

#[test]
fn amido_prefixes_with_n_and_acyl_locants() {
    // PubChem: N はアミドの N、数字はアシルの位置
    same("2-(N-methylthiophene-2-carboxamido)acetic acid", "OC(=O)CN(C)C(=O)c1cccs1");
    same("2-(N,3-dimethylthiophene-2-carboxamido)acetic acid", "OC(=O)CN(C)C(=O)c1sccc1C");
    same("2-(N,4-dimethylhexanamido)acetic acid", "OC(=O)CN(C)C(=O)CCC(C)CC");
    same("4-(N-ethyl-1H-indole-3-carboxamido)benzoic acid", "OC(=O)c1ccc(cc1)N(CC)C(=O)c1c[nH]c2ccccc12");
}

#[test]
fn hyphenated_complex_multiplier_on_simple_group() {
    // PubChem (Lexichem) `tris-phenyl`, `pentakis-phenyl`: ロカントが倍数と揃っていれば単純な基にも付く
    same("N,N,4-tris-phenylaniline", "c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)-c1ccccc1");
    same("2,3,4,5,6-pentakis-phenylphenol", "Oc1c(-c2ccccc2)c(-c2ccccc2)c(-c2ccccc2)c(-c2ccccc2)c1-c1ccccc1");
}

#[test]
fn multiplied_ring_assemblies_with_cas_primes() {
    // CAS: 2 つ目の写しの位置は ' を (写しの ' の数 + 1) 足して書く (biphenyl の 4' は 4''')
    same("4',4'''-oxybis([1,1'-biphenyl]-4-amine)", "Nc1ccc(cc1)-c1ccc(Oc2ccc(cc2)-c2ccc(N)cc2)cc1");
    same("4',4'''-(phenylazanediyl)bis(([1,1'-biphenyl]-3,5-dicarboxylic acid))",
        "OC(=O)c1cc(cc(c1)C(O)=O)-c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)-c1cc(cc(c1)C(O)=O)C(O)=O");
}

#[test]
fn large_ring_at_the_end_of_a_row() {
    // 横列の中心は中央の環 (FR-5.1 b): 大きい環の幅でずれない。ビンカアルカロイドの CAS 名と OPSIN の番号
    same("4-ethyl-1,4,5,6,7,8,9,10-octahydro-2H-3,7-methanoazacycloundecino[5,4-b]indole", "C(C)C1CCC2CCC=3NC=4C=CC=CC4C3CCN1C2");
}

#[test]
fn fused_ring_bridges() {
    // P-25.4: 複合の橋、`:` で区切ったロカントの組、橋頭と二重結合を分け合う橋
    same("9,10-dihydro-9,10-(epoxymethano)anthracene", "C1=CC=CC=2C3C4=CC=CC=C4C(C12)OC3");
    same("1,4,5,8-tetrahydro-1,4:5,8-dimethanonaphthalene", "C12C=CC(C=3C4C=CC(C13)C4)C2");
    same("6,12-dihydro-7,11-(metheno)dibenzo[b,d][1,6]dioxacyclotridecine", "O1C2=C(C3=C(OCC4=CC=CC(C1)=C4)C=CC=C3)C=CC=C2");
    // 橋の原子の番号は、高いロカントの橋頭の隣から
    same("9-chloro-1,2,3,4-tetrahydro-1,4-(epoxymethano)naphthalene", "ClC1OC2CCC1c1ccccc12");
}

#[test]
fn dmt_group_and_mojibake_primes() {
    // bis(4-methoxyphenyl)phenylmethyl (DMT) は 1 つの炭素に 3 つのアリール (OPSIN と同じ)
    same("bis(4-methoxyphenyl)phenylmethanol", "OC(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1");
    // PubChem の文字化け `a(2)` は '
    same("6-Hydrazinyl-3,4a(2)-bipyridine", "NNc1ccc(cn1)-c1ccncc1");
}

#[test]
fn lexichem_fused_numbering_fallbacks() {
    // PubChem (Lexichem) は規則と違う配向の番号を使う。規則の番号で読めないときだけ他の番号を試す
    same("(6aS)-5-(4-bromobenzoyl)-6a,7,8,9-tetrahydropyrrolo[2,1-c][1,4]benzodiazepine-6,11-dione", "Brc1ccc(cc1)C(=O)N1c2ccccc2C(=O)N2CCC[C@H]2C1=O");
    // 規則の番号では 1 が S (λ なしの S=O になる)
    same("2-[(2S)-1-oxo-[1,3]thiazolo[3,2-a]benzimidazol-2-yl]acetic acid", "OC(=O)C[C@@H]1Sc2nc3ccccc3n2C1=O");
    // hydro のある名前の 1-oxo は環の S のオキシドのまま
    same("1-oxo-2,3-dihydrothieno[3,2-b]pyridine", "O=S1CCc2ncccc21");
}

#[test]
fn bridges_in_spiro_components() {
    // Mcl-1 阻害剤の CAS 名の形
    same("3,3',4,4'-tetrahydro-1H,2'H-spiro[1,4-methanonaphthalene-2,1'-naphthalene]", "C1C2CC3(CCCc4ccccc43)C1c1ccccc12");
}

#[test]
fn n_prefix_before_numbered_run_and_lambda4_ring_sulfur_yl() {
    // N の接頭語は数字のロカントの接頭語の連なり全体の外 (アシルの外)
    same("2-(3-ethoxy-4-amino-N-methylbutanamido)acetic acid", "OC(=O)CN(C)C(=O)CC(OCC)CN");
    // PubChem (Lexichem) のスルファンの「エステル」: 飽和環の S に基と接頭語 (λ4)
    same("[1-(3,3-Dimethyl-2-oxobutyl)thiolan-1-yl] trifluoromethanesulfonate", "CC(C)(C)C(=O)CS1(CCCC1)OS(=O)(=O)C(F)(F)F");
}

#[test]
fn hyphenated_carbamoylmethyl_amino_is_one_group() {
    // `carbamoylmethyl-amino` は (carbamoylmethyl)amino。ハイフンのない形も PubChem の題名では同じ (10:2)
    same("3-(carbamoylmethyl-amino)pyrrolidine", "NC(=O)CNC1CCNC1");
    same("3-(carbamoylmethylamino)pyrrolidine", "NC(=O)CNC1CCNC1");
}

#[test]
fn lexichem_picene_double_6a_is_12b() {
    // PubChem (Lexichem) の picene は 12b を 6a と書く: 2 つの 6a の前の方が 12b
    same(
        "methyl (4aS,6aR,6aS,6bR,8aR,10S,12aR,14bS)-10-acetyloxy-2,2,6a,6b,9,9,12a-heptamethyl-1,3,4,6a,7,8,8a,10,11,12,13,14b-dodecahydropicene-4a-carboxylate",
        "CC(=O)O[C@H]1CC[C@]2([C@H](C1(C)C)CC[C@@]3([C@@H]2CC=C4[C@]3(C=C[C@@]5([C@H]4CC(CC5)(C)C)C(=O)OC)C)C)C",
    );
}

#[test]
fn multiparent_fused_names() {
    // P-25.3.7.1: 間の成分 1 つに同じ基本成分が 2 つ以上
    same("benzo[1,2-b:4,5-b']difuran", "c1cc2cc3occc3cc2o1");
    same("4H-cyclopenta[2,1-b:3,4-b']dithiophene", "C1c2ccsc2c2sccc12");
    same("benzo[1,2-b:3,4-b':5,6-b'']trithiophene", "c1cc2c(s1)c1ccsc1c1ccsc21");
    same("benzo[1,2:4,5]di[7]annulene", "C1=CC2=CC3=CC=CC=CC3=CC2=CC=C1");
    same("4H-cyclopenta-[2,1-b:3,4-b']dithiophene", "C1c2ccsc2c2sccc12");
    for n in ["bis([1,3]thiazole)", "bis[1,3]thiazole", "bis(1,3)thiazole", "bisthiazole"] {
        same(&format!("benzo[1,2-d:5,4-d']{n}"), "c1nc2cc3ncsc3cc2s1");
    }
    // プライムは文字ごと
    same("anthra[2,1,9-def:6,5,10-d'e'f']diisoquinoline-1,3,8,10(2H,9H)-tetrone", "O=C1NC(=O)c2ccc3c4ccc5C(=O)NC(=O)c6ccc(c7ccc1c2c37)c4c56");
    // P-25.3.7.2: 2 番目の母体に付く成分は文字にプライム
    same("dithieno[2,3-d:2',3'-d']benzo[1,2-b:4,5-b']dithiophene", "c1cc2sc3cc4c(cc3c2s1)sc1ccsc14");
}

#[test]
fn benzoselenophene_and_acenaphtho_components() {
    same("[1]benzoselenopheno[3,2-b][1]benzoselenophene", "c1ccc2c(c1)[se]c1c3ccccc3[se]c21");
    same("acenaphtho[1,2-b]quinoxaline", "c1ccc2nc3c(nc2c1)-c1cccc2cccc3c12");
}

#[test]
fn lexichem_indicated_hydrogen_off_the_benzene_ring() {
    // Lexichem `4H-indeno[1,2-d][1,3]thiazole`: 規則の番号の 4H はベンゼン環の CH2 になる。別の番号で
    // 5 員環の CH2 に読めるならそちら (hydro のない名前で、CH2 かスピロの原子のときだけ)
    same("1-(4H-indeno[1,2-d][1,3]thiazol-2-yl)propan-2-amine", "CC(N)Cc1nc2c(s1)Cc1ccccc1-2");
    // 縮合命名でない名前 (`2H-indene`) は名前どおり
    same("2H-indene", "C1C=c2ccccc2=C1");
    // 別の番号でも飽和の原子が 5 員環に来ない `1H-dibenzo[b,f]oxecine` (struct2name) はベンゼン環の CH2 のまま
    same("1H-dibenzo[b,f]oxecine", "O1C=2C(=CC=C3C(=CC=C1)C=CC=C3)CC=CC2");
}

#[test]
fn lexichem_hydro_on_ring_sulfur_uses_other_numbering() {
    // Lexichem `1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole`: 規則の番号では 1 が S。別の番号付けで読む
    same("6-Nitro-1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole", "C1CSC2=NC3=C(N21)C=CC(=C3)[N+](=O)[O-]");
    same("(1S)-1-(ethylsulfonylmethyl)-1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole", "CCS(=O)(=O)C[C@@H]1CSC2=NC3=CC=CC=C3N12");
    // 縮合命名でない名前の O を数える hydro は名前どおり
    same("2,3,4,5-tetrahydro-1H-2-benzoxepine", "C1OCCCc2ccccc21");
}

#[test]
fn chalcogen_hypohalite_esters() {
    // PubChem `R thiohypofluorite` = R-S-F、`selenohypobromite` = R-Se-Br
    same("(2,2,6,6-Tetramethylpiperidin-1-yl) thiohypofluorite", "CC1(CCCC(N1SF)(C)C)C");
    same("methyl selenohypobromite", "C[Se]Br");
    same("phenyl tellurohypochlorite", "Cl[Te]c1ccccc1");
}

#[test]
fn lipid_maps_cardiolipins() {
    // `1'-[...-sn-glycero-3-phospho],3'-[...-sn-glycero-3-phospho]-sn-glycerol` (`-rac-glycerol`)
    same(
        "1'-[1,2-dipentadecanoyl-sn-glycero-3-phospho],3'-[1-pentadecanoyl,2-(9Z-hexadecenoyl)-sn-glycero-3-phospho]-rac-glycerol",
        r"CCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCC(COP(=O)(O)OC[C@@H](COC(=O)CCCCCCCCCCCCCC)OC(=O)CCCCCCC/C=C\CCCCCC)O)OC(=O)CCCCCCCCCCCCCC",
    );
    same(
        "1'-[1-(9Z,12Z-octadecadienoyl)-2-(9Z-octadecenoyl)-sn-glycero-3-phospho],3'-[1-(5Z,8Z,11Z,14Z-eicosatetraenoyl)-2-hexadecanoyl-sn-glycero-3-phospho]-sn-glycerol",
        r"CCCCCCCCCCCCCCCC(=O)O[C@H](COC(=O)CCC/C=C\C/C=C\C/C=C\C/C=C\CCCCC)COP(=O)(O)OC[C@@H](COP(=O)(O)OC[C@@H](COC(=O)CCCCCCC/C=C\C/C=C\CCCCC)OC(=O)CCCCCCC/C=C\CCCCCCCC)O",
    );
}

#[test]
fn lexichem_numbered_o_ester_words_and_polyene_enoxy() {
    // `1-O,3-O-dimethyl` (Lexichem): 番号付きの元素ロカントの後に語の倍数
    same("2-O-benzyl 1-O,3-O-dimethyl propane-1,2,3-tricarboxylate", "COC(=O)CC(CC(=O)OC)C(=O)OCc1ccccc1");
    same("1-O,2-O-ditert-butyl 4-O-methyl benzene-1,2,4-tricarboxylate", "COC(=O)c1ccc(C(=O)OC(C)(C)C)c(C(=O)OC(C)(C)C)c1");
    // `octadeca-3,6,9,12,15-pentaenoxy` (括弧の中) = -pentaenyloxy
    same("(octadeca-3,6,9,12,15-pentaenoxy)methanol", "OCOCCC=CCC=CCC=CCC=CCC=CCC");
}

#[test]
fn n_substituted_amido_groups_keep_their_ring_and_chain_locants() {
    // N のロカントが前にあっても、残りの番号は母体のもの
    same("4-[(2S)-N,3-dimethyl-2-(N-methylacetamido)butanamido]benzoic acid", "OC(=O)c1ccc(cc1)N(C)C(=O)[C@H](C(C)C)N(C)C(C)=O");
    same("4-[1-methyl-N-(pyridin-2-yl)-1H-benzimidazole-5-carboxamido]benzoic acid", "OC(=O)c1ccc(cc1)N(c1ccccn1)C(=O)c1ccc2c(c1)ncn2C");
    same("4-(N,1,2-trimethyl-1H-indole-5-carboxamido)benzoic acid", "OC(=O)c1ccc(cc1)N(C)C(=O)c1ccc2c(c1)cc(C)n2C");
    same("4-[N-(1,4-dioxaspiro[4.5]decan-8-yl)benzo[b]thiophene-3-carboxamido]benzoic acid", "OC(=O)c1ccc(cc1)N(C1CCC2(CC1)OCCO2)C(=O)c1csc2ccccc12");
    same("methyl 2-(N-methyl-6-((tetrahydrofuran-3-yl)oxy)nicotinamido)benzoate", "COC(=O)c1ccccc1N(C)C(=O)c1ccc(nc1)OC1CCOC1");
}

#[test]
fn hyphenated_multipliers_and_benzylidyne() {
    same("1,2,3,4,5,6,7-hepta-tert-butylnaphthalene", "CC(C)(C)c1c(C(C)(C)C)c(C(C)(C)C)c2c(C(C)(C)C)c(C(C)(C)C)c(C(C)(C)C)cc2c1C(C)(C)C");
    same("benzyl(benzylidyne)phosphanium", "C(c1ccccc1)[P+]#Cc1ccccc1");
}

#[test]
fn benzopyran_as_a_base_component() {
    same("4H-furo[3,2-c][1]benzopyran-4-one", "O=c1oc2ccccc2c2occc12");
    same("4H-thieno[3,2-c][1]benzopyran-4-one", "O=c1oc2ccccc2c2sccc12");
}

#[test]
fn stereo_skips_gem_dimethyl_and_mono_ester_words() {
    // `(2R)` は butanamido の 2 (N-(propan-2-yl) の 2 は 2 つのメチルで立体中心にならない)
    same("3-[(2R)-2-amino-N-(propan-2-yl)butanamido]propanoic acid", "CC[C@@H](N)C(=O)N(CCC(=O)O)C(C)C");
    // 一酸のエステルの単純な基の語の前の記述子は酸のもの
    same("(1R,2R)-ethyl 2-methylcyclopropanecarboxylate", "CCOC(=O)[C@@H]1C[C@H]1C");
    same("(S)-sec-butyl acetate", "CC[C@H](C)OC(C)=O");
}

#[test]
fn cas_inorganic_acid_esters_and_salts() {
    // `Phosphoric acid, X ester`: 残る OH は hydrogen / dihydrogen
    same("Phosphoric acid, diethyl 2,2,2-trichloroethyl ester", "CCOP(=O)(OCC)OCC(Cl)(Cl)Cl");
    same("Phosphoric acid, monooctyl ester", "CCCCCCCCOP(=O)(O)O");
    same("Phosphoric acid, didecyl ester", "CCCCCCCCCCOP(=O)(O)OCCCCCCCCCC");
    same("Phosphonic acid, P-dodecyl-, diethyl ester", "CCCCCCCCCCCCP(=O)(OCC)OCC");
    same("Sulfuric acid, monododecyl ester", "CCCCCCCCCCCCOS(=O)(=O)O");
    // 電荷を書いた金属・3 価の aluminum の塩
    same("Phosphoric acid, diphenyl ester, silver(1+) salt (1:1)", "[Ag+].[O-]P(=O)(Oc1ccccc1)Oc1ccccc1");
    same("Sulfuric acid, aluminum salt (3:2)", "[Al+3].[Al+3].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O");
    // isodecyl = 8-methylnonyl (PubChem の参照と同じ)
    same("isodecyl acrylate", "CC(C)CCCCCCCOC(=O)C=C");
}

#[test]
fn cas_trivial_parents_comma_salts_and_trailing_endo() {
    same("Barbituric acid, 5-ethyl-5-(1-methylbutyl)-", "CCCC(C)C1(CC)C(=O)NC(=O)NC1=O");
    same("Carbanilic acid, m-chloro-, isopropyl ester", "CC(C)OC(=O)Nc1cccc(Cl)c1");
    same("Dimethylamine, hydrochloride", "CNC.Cl");
    same("8-Azabicyclo(3.2.1)octane-8-carboxylic acid, 3-hydroxy-, ethyl ester, endo-", "CCOC(=O)N1C2CCC1CC(O)C2");
}

#[test]
fn cas_diacid_monoamides_are_amic_acids() {
    same("Glutaric acid, monoamide, N-(2-methoxyphenyl)-, ethyl ester", "CCOC(=O)CCCC(=O)Nc1ccccc1OC");
    same("Carbonic acid, monoamide, N-(5-chloro-2-methoxyphenyl)-, neopentyl ester", "CC(C)(C)COC(=O)Nc1cc(Cl)ccc1OC");
    same("Fumaric acid, monoamide, N-(4-chlorophenyl)-, heptyl ester", "CCCCCCCOC(=O)/C=C/C(=O)Nc1ccc(Cl)cc1");
    same("Terephthalic acid, monoamide, N-phenyl-, methyl ester", "COC(=O)c1ccc(C(=O)Nc2ccccc2)cc1");
    same("Oxalic acid, monoamide, n-propyl, undecyl ester", "CCCCCCCCCCCOC(=O)C(=O)NCCC");
    same("N-phenylmaleamic acid", "OC(=O)/C=C\\C(=O)Nc1ccccc1");
}

#[test]
fn cas_comma_without_space_tropolone_carbanilide_isethionate() {
    same("Indole, 1-(bis(3-(dimethylamino)propyl)amino)-5-chloro-3-phenyl-,dihydrochloride", "CN(C)CCCN(CCCN(C)C)n1cc(-c2ccccc2)c2cc(Cl)ccc21.Cl.Cl");
    same("Pyridine, 2-styryl-, (E)", "C(=C/c1ccccn1)\\c1ccccc1");
    same("3-Bromotropolone", "OC1=C(Br)C=CC=CC1=O");
    same("Carbanilide, 4,4'-dimethyl-", "Cc1ccc(NC(=O)Nc2ccc(C)cc2)cc1");
    same("Carbanilide, 2-hydroxy-5-nitrothio-", "Oc1ccc([N+](=O)[O-])cc1NC(=S)Nc1ccccc1");
    same("sodium isethionate", "OCCS(=O)(=O)[O-].[Na+]");
}

#[test]
fn deuterium_after_yl_suffix_and_unlocanted_d() {
    same("3-(3-(Methyl-d3)piperidin-1-yl-2,2,3,4,4,5,5,6,6-d9)pyridine", "[2H]C1([2H])N(c2cccnc2)C([2H])([2H])C([2H])(C([2H])([2H])[2H])C([2H])([2H])C1([2H])[2H]");
    same("5-(1H-imidazol-1-yl-d3)pyridine", "[2H]c1nc([2H])c([2H])n1-c1cccnc1");
    same("1-methyl-1H-pyrrole-d4", "[2H]c1c([2H])c([2H])n(C)c1[2H]");
    same("chlorobenzene-d5", "[2H]c1c([2H])c([2H])c(Cl)c([2H])c1[2H]");
    same("Piperidine-d10", "[2H]C1([2H])NC([2H])([2H])C([2H])([2H])C([2H])([2H])C1([2H])[2H]");
    same("Indole-d7", "[2H]c1c([2H])c([2H])c2c(c1[2H])c([2H])c([2H])n2[2H]");
}

#[test]
fn cas_deuterium_between_stem_and_suffix_fused_and_bare_d() {
    same("4-Fluoro-2-methylbenzen-3,5,6-d3-amine", "[2H]c1c([2H])c(N)c(C)c([2H])c1F");
    same("2-Bromo-4-methylphen-3,5,6-d3-ol", "[2H]c1c([2H])c(C)c([2H])c(Br)c1O");
    same("7-Bromothiazolo[5,4-c]pyridine-2,4,6-d3", "[2H]c1nc2c(Br)c([2H])nc([2H])c2s1");
    same("[1,2,4]Triazolo[1,5-a]pyridin-d4-7-amine", "[2H]c1nc2c([2H])c(N)c([2H])c([2H])n2n1");
    same("7-Bromo-1,6-naphthyridine-2,3,4,5,8-d5", "[2H]c1nc2c([2H])c(Br)nc([2H])c2c([2H])c1[2H]");
    same("7-Bromo-1,2,3,4-tetrahydroisoquinoline-1,1,3,3,4,4-d6", "[2H]C1([2H])NC([2H])([2H])c2cc(Br)ccc2C1([2H])[2H]");
    same("1,2-dimethyl-1H-imidazole-4-d", "[2H]c1cn(C)c(C)n1");
    same("Hexanal-d", "[2H]C(=O)CCCCC");
    same("alpha-d-glucose", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O");
}

#[test]
fn multiplied_cation_suffixes_and_ring_oxides() {
    same("N1,N1,N1,N3,N3,N3-hexamethylpropane-1,3-bis(aminium)", "C[N+](C)(C)CCC[N+](C)(C)C");
    same("1lambda6-thiolane-1,1-dione", "O=S1(=O)CCCC1");
    same("triphenyl-lambda5-phosphanone", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1");
    same("N,N-dimethylmethanamine N-oxide", "C[N+](C)(C)[O-]");
    same("2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid", "OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O");
    same("Acetic acid, (ethylenedinitrilo)tetra-", "OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O");
}

#[test]
fn two_bracketed_groups_before_amino_are_one_substituent() {
    same("4-[2-hydroxyethyl](methyl)aminobenzaldehyde", "O=Cc1ccc(N(C)CCO)cc1");
    same("Benzaldehyde, 4-[2-hydroxyethyl](methyl)amino-", "O=Cc1ccc(N(C)CCO)cc1");
    same("Pyrrolidine-2,5-dione, 1-(4-trifluoromethoxyphenyl)-3-[2-(3,4-dimethoxyphenyl)ethyl](methyl)amino-", "CN(CCc1ccc(OC)c(OC)c1)C1CC(=O)N(c2ccc(OC(F)(F)F)cc2)C1=O");
}

#[test]
fn silicon_unbracketed_simple_groups_and_chloromethyl() {
    same("methylphenylvinylsilane", "C=C[SiH](C)c1ccccc1");
    same("Silane, methylvinyl(isobutoxy)(methylvinylpropoxysilyloxy)-", "CCCO[Si](C)(C=C)O[Si](C)(C=C)OCC(C)C");
    same("Tert-butylphenylsilane", "CC(C)(C)[SiH2]c1ccccc1");
    same("ethoxymethylsilane", "CCOC[SiH3]");
    same("Chloromethyldimethylsilane", "C[SiH](C)CCl");
    same("dichloromethylsilane", "C[SiH](Cl)Cl");
    same("trichloromethylsilane", "C[Si](Cl)(Cl)Cl");
}

#[test]
fn missing_hyphen_after_yl_and_n_methyl_ring_sulfonamido() {
    same("2-(N-methyl3-oxo-3,4-dihydro-2H-1,4-benzoxazine-6-sulfonamido)acetamide", "CN(CC(N)=O)S(=O)(=O)c1ccc2OCC(=O)Nc2c1");
    same("Ethyl 4-(2-butylamino-2-thioxoethyl)-5-methyl2-furoate", "CCCCNC(=S)Cc1cc(C(=O)OCC)oc1C");
    same("5-Bromo-4-phenyl3,4-dihydropyrimidine", "BrC1=CN=CNC1c1ccccc1");
    same("Diethyl4-chlorobenzylphosphonate", "CCOP(=O)(Cc1ccc(Cl)cc1)OCC");
    same("2-Methoxyphenyl3,4-dimethylbenzoate", "COc1ccccc1OC(=O)c1ccc(C)c(C)c1");
}

#[test]
fn deuterium_on_yl_and_carboxylate_suffix_words() {
    same("2-bromo-6-(3-bromo-1H-pyrazol-1-yl-4,5-d2)pyridine-3,4,5-d3", "Brc1nn(-c2nc(Br)c([2H])c([2H])c2[2H])c([2H])c1[2H]");
    same("Tert-butyl 4-(5-bromopyridin-3-yl-2,4,6-d3)piperidine-1-carboxylate-2,2,3,3,4,5,5,6,6-d9", "[2H]c1nc([2H])c(C2([2H])C([2H])([2H])C([2H])([2H])N(C(=O)OC(C)(C)C)C([2H])([2H])C2([2H])[2H])c([2H])c1Br");
    same("6-(3-(Methyl-d3)piperidin-1-yl-2,2,3,4,4,5,5,6,6-d9)pyridin-3,4,5-d3-2-amine", "[2H]c1c([2H])c(N2C([2H])([2H])C([2H])([2H])C([2H])([2H])C([2H])(C([2H])([2H])[2H])C2([2H])[2H])nc(N)c1[2H]");
}

#[test]
fn unlocanted_deuterium_on_the_last_group_of_a_compound_prefix() {
    same("4-(Aminomethyl-d2)pyrrolidin-2-one", "[2H]C([2H])(N)C1CNC(=O)C1");
    same("4-(methoxymethyl-d2)pyridine", "[2H]C([2H])(OC)c1ccncc1");
    same("ethyl-d5 acetate", "[2H]C([2H])([2H])C([2H])([2H])OC(C)=O");
}

/// `propane-1,2,3-triyl trinitrate`: 1 価の無機の陰イオンの乗法のエステル、リンの酸ハロゲン化物のエステル。
#[test]
fn polyol_esters_of_inorganic_acids_and_phosphorochloridates() {
    same("propane-1,2,3-triyl trinitrate", "[O-][N+](=O)OCC(CO[N+](=O)[O-])O[N+](=O)[O-]");
    same("methylene dithiocyanate", "N#CSCSC#N");
    same("ethyl phosphorodichloridate", "CCOP(=O)(Cl)Cl");
    same("propane-1,3-diyl bis(dihydrogen phosphate)", "OP(=O)(O)OCCCOP(=O)(O)O");
    same("O-methyl carbonochloridothioate", "COC(=S)Cl");
    // 以前は Se を置換基 (N-SeH, C-SeH) と誤読していた
    same("selenourea", "NC(N)=[Se]");
    same("1,1-Dimethylselenourea", "CN(C)C(N)=[Se]");
    same("N-phenylselenoacetamide", "CC(=[Se])Nc1ccccc1");
    same("2-phenylselenoacetamide", "NC(=O)C[Se]c1ccccc1");
    same("4-methylselenobenzamide", "Cc1ccc(cc1)C(N)=[Se]");
    same("4-phenylselenosemicarbazide", "NNC(=[Se])Nc1ccccc1");
    same("9-phenyltelluroxanthen-9-ol", "OC1(c2ccccc2)c2ccccc2[Te]c2ccccc12");
    same("1H-isoselenochromene", "C1[Se]C=Cc2ccccc12");
    same("Se-phenyl benzenecarboselenoate", "O=C([Se]c1ccccc1)c1ccccc1");
    same("N1,2-dimethyl-2-imidodicarbonic diamide", "CNC(=O)N(C)C(N)=O");
    // 以前は炭酸ジエステルと誤読していた
    same("di-tert-butyl dicarbonate", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C");
    same("dimethyl disulfate", "COS(=O)(=O)OS(=O)(=O)OC");
    same("S-methyl methanethiosulfonate", "CSS(C)(=O)=O");
    same("O-ethyl benzenesulfonothioate", "CCOS(=O)(=S)c1ccccc1");
    same("N-benzyl-N'-methylsulfuric diamide", "CNS(=O)(=O)NCc1ccccc1");
    same("S-ethyl carbonochloridothioate", "CCSC(=O)Cl");
    same("ethyl carbonochloridodithioate", "CCSC(=S)Cl");
    same("dimethyl phenylphosphonite", "COP(OC)c1ccccc1");
    same("ethyl diphenylphosphinite", "CCOP(c1ccccc1)c1ccccc1");
    same("2-cyanoethyl methyl N,N-di(propan-2-yl)phosphoramidite", "CC(C)N(C(C)C)P(OCCC#N)OC");
    same("2-cyanoethyl N,N,N',N'-tetra(propan-2-yl)phosphorodiamidite", "CC(C)N(C(C)C)P(OCCC#N)N(C(C)C)C(C)C");
    same("2-cyanoethyl N,N-di(propan-2-yl)phosphoramidochloridite", "CC(C)N(C(C)C)P(Cl)OCCC#N");
    same("diethyl phosphorochloridite", "CCOP(Cl)OCC");
    same("diphenylphosphinous chloride", "ClP(c1ccccc1)c1ccccc1");
    same("phenylphosphonous dichloride", "ClP(Cl)c1ccccc1");
    same("hexamethylphosphorous triamide", "CN(C)P(N(C)C)N(C)C");
    same("N,N-dimethyl-P,P-diphenylphosphinous amide", "CN(C)P(c1ccccc1)c1ccccc1");
    same("ethyl methylphosphonochloridate", "CCOP(C)(=O)Cl");
}

/// ホスホン酸・ホスフィン酸のアミド: ロカントのない置換基は P に付く。
#[test]
fn phosphonic_diamides_and_phosphinic_amides() {
    same("phenylphosphonic diamide", "NP(N)(=O)c1ccccc1");
    same("N,N'-dimethyl-P-phenylphosphonic diamide", "CNP(=O)(NC)c1ccccc1");
    same("diphenylphosphinic amide", "NP(=O)(c1ccccc1)c1ccccc1");
    same("ethyl N,P-dimethylphosphonamidate", "CCOP(C)(=O)NC");
    same("N,N-bis(2-chloroethyl)phosphorodiamidic acid", "ClCCN(CCCl)P(N)(=O)O");
}

#[test]
fn cas_multiplicative_ammonium_with_open_bis() {
    same("Ammonium, tetramethylenebis(triethyl-, dibromide", "CC[N+](CC)(CC)CCCC[N+](CC)(CC)CC.[Br-].[Br-]");
    same("Ammonium, oxalylbis(iminoethylene)bis(trimethyl-, diiodide", "C[N+](C)(C)CCNC(=O)C(=O)NCC[N+](C)(C)C.[I-].[I-]");
    same("Ammonium, 4,4'-biphenylylenebis(triethyl-, diiodide", "CC[N+](CC)(CC)c1ccc(-c2ccc([N+](CC)(CC)CC)cc2)cc1.[I-].[I-]");
    same("Ammonium, tetramethylenebis(1-methyl-3-(2,2,6-trimethylcyclohexyl)propyl)bis(dimethyl-, dichloride", "CC1CCCC(C)(C)C1CCC(C)[N+](C)(C)CCCC[N+](C)(C)C(C)CCC1C(C)CCCC1(C)C.[Cl-].[Cl-]");
    same("biphenylene", "c1ccc2c(c1)-c1ccccc1-2");
}

#[test]
fn guanidino_locants_and_ring_onio_prefixes() {
    same("3-(3-nitroguanidino)propan-1-amine", "NCCCNC(=N)N[N+](=O)[O-]");
    same("N'-nitroguanidinoacetic acid", "OC(=O)CNC(=N)N[N+](=O)[O-]");
    same("3-(1-pyridinio)propane-1-sulfonate", "[O-]S(=O)(=O)CCC[n+]1ccccc1");
    same("(1-methyl-2-pyridinio)acetate", "C[n+]1ccccc1CC(=O)[O-]");
    same("(4-methylmorpholinio)acetate", "C[N+]1(CC(=O)[O-])CCOCC1");
    same("2-Methoxypropyl 3-pyridiniopropyl phosphate", "COC(C)COP(=O)([O-])OCCC[n+]1ccccc1");
}

#[test]
fn cas_onium_with_ester_modifier_on_its_carboxy() {
    same("Ammonium, (2-carboxyethyl)trimethyl-, iodide, ethyl ester", "CCOC(=O)CC[N+](C)(C)C.[I-]");
    same("Ammonium, carboxymethyltrimethyl-, chloride, ethyl ester", "CCOC(=O)C[N+](C)(C)C.[Cl-]");
    same("Piperidinium, 1-(carboxymethyl)-1-methyl-, chloride, decyl ester", "CCCCCCCCCCOC(=O)C[N+]1(C)CCCCC1.[Cl-]");
    same("Ammonium, hexamethylenebis((carboxymethyl)dimethyl-, dichloride, didecyl ester", "CCCCCCCCCCOC(=O)C[N+](C)(C)CCCCCC[N+](C)(C)CC(=O)OCCCCCCCCCC.[Cl-].[Cl-]");
}

#[test]
fn cas_onium_hydroxy_acyl_ester_and_methylsulfate() {
    same("tetramethylammonium methylsulfate", "C[N+](C)(C)C.COS(=O)(=O)[O-]");
    same("Quinolinium, 8-hydroxy-1-methyl-, methylsulfate, butylcarbamate", "CCCCNC(=O)Oc1cccc2ccc[n+](C)c12.COS(=O)(=O)[O-]");
    same("Ammonium, (m-hydroxyphenyl)trimethyl-, methylsulfate, ethylcarbamate", "CCNC(=O)Oc1cccc([N+](C)(C)C)c1.COS(=O)(=O)[O-]");
    same("Ammonium, (2-hydroxyethyl)trimethyl-, chloride, acetate", "CC(=O)OCC[N+](C)(C)C.[Cl-]");
    same("Ammonium, (2-hydroxyethyl)trimethyl-, acetate", "C[N+](C)(C)CCO.CC(=O)[O-]");
}

#[test]
fn cas_listed_ring_prefixes_and_phenol_dialkylcarbamates() {
    same("Ammonium, ((5-hydroxy-2-methyl)phenyl)trimethyl-, chloride, methylcarbamate", "CNC(=O)Oc1ccc(C)c([N+](C)(C)C)c1.[Cl-]");
    same("Ammonium, ((4-hydroxy-2-butyl)phenyl)trimethyl-, iodide, methylcarbamate", "CCCCc1cc(OC(=O)NC)ccc1[N+](C)(C)C.[I-]");
    same("4-((2-hydroxy-2-propyl)phenyl)butan-1-ol", "CC(C)(O)c1ccccc1CCCCO");
    same("Phenol, o-tert-butyl-, diethylcarbamate", "CCN(CC)C(=O)Oc1ccccc1C(C)(C)C");
    same("Phenol, 2-methyl-, diacetate", "Cc1ccccc1O.CC(=O)O.CC(=O)O");
}

#[test]
fn chemdiv_hw_olines_and_unlocanted_pyrrolyl() {
    same("2-(3-phenyl-4-pyrrolyl-5-thioxo(1,2,4-triazolinyl))acetamide", "NC(=O)CN1N=C(c2ccccc2)N(n2cccc2)C1=S");
    same("5-Acetyl-3-(4-chlorophenyl)-2-imino-1,3,4-thiadiazoline", "CC(=O)C1=NN(c2ccc(Cl)cc2)C(=N)S1");
    same("5-(4-Methylphenyl)-2-[4-(trifluoromethyl)phenyl]-1,3,4-thiadiazoline", "Cc1ccc(C2=NNC(c3ccc(C(F)(F)F)cc3)S2)cc1");
    same("4-pyrrolylbenzoic acid", "OC(=O)c1ccc(-n2cccc2)cc1");
    same("2-(2,5-dimethylpyrrolyl)pyridine", "Cc1ccc(C)n1-c1ccccn1");
    same("3-(3-Fluorobenzyl)-pyrrolylmethyl alcohol", "OCc1[nH]ccc1Cc1cccc(F)c1");
}

#[test]
fn chemdiv_olines_locanted_yl_fused_and_inner_locants() {
    same("6-Cyclohexyl-3-(3-pyridyl)-1,2,4-triazolo[3,4-b]1,3,4-thiadiazoline", "C1CCC(CC1)c1nn2c(-c3cccnc3)nnc2s1");
    same("1,2,3-Trimethoxy-5-(5-phenyl(1,3,4-thiadiazolin-2-yl))benzene", "COc1cc(C2NN=C(c3ccccc3)S2)cc(OC)c1OC");
    same("2-(3-phenyl-4-prop-2-enyl-5-thioxo(1,2,4-triazolinyl))acetamide", "C=CCN1C(=S)N(CC(N)=O)N=C1c1ccccc1");
    same("1-Benzyloxycarbonyl-4-(5-ethoxy-5-methyl-1,3,4-oxadiazolin-2-yl)piperidine", "CCOC1(C)NN=C(C2CCN(C(=O)OCc3ccccc3)CC2)O1");
}

#[test]
fn vendor_fused_ring_brackets_and_triazolinedione() {
    same("2-(3-methyl([1,2,4]triazolo[4,3-a]pyridin-6-yl))benzene", "Cc1nnc2ccc(-c3ccccc3)cn12");
    same("2-(6-methyl(imidazo[2,1-b][1,3]thiazol-3-yl))benzene", "Cc1cn2c(-c3ccccc3)csc2n1");
    same("2-(3-methyl(1,2,4-triazolo[3,4-b]1,3,4-thiadiazolin-6-yl))benzene", "Cc1nnc2sc(-c3ccccc3)nn12");
    same("4-Methyl-1,2,4-triazoline-3,5-dione", "CN1C(=O)N=NC1=O");
}

#[test]
fn lowercased_names_allylidene_and_symmetric_double_bond_ends() {
    same("(3s,7Ar)-3-benzyl-tetrahydro-7a-methylpyrrolo[2,1-b]oxazol-5(6h)-one", "C[C@@]12CCC(=O)N1[C@H](CO2)CC3=CC=CC=C3");
    same("4-Amino-1-{5-o-[hydroxy(phosphonooxy)phosphoryl]pentofuranosyl}pyrimidin-2(1h)-one", "C1=CN(C(=O)N=C1N)C2C(C(C(O2)COP(=O)(O)OP(=O)(O)O)O)O");
    same("4-allylidenecyclohexanone", "C=CC=C1CCC(=O)CC1");
    same("(E)-5-(3-(4-methoxyphenyl)allylidene)pyrimidine-2,4,6(1H,3H,5H)-trione", "COc1ccc(/C=C/C=C2C(=O)NC(=O)NC2=O)cc1");
}

#[test]
fn added_hydrogen_missing_hyphen_and_piperazine_fusion_base() {
    same("5-ethyl-2,4(3H,5H)pyrimidinedione", "CCC1C=NC(=O)NC1=O");
    same("Octahydropyrrolo[1,2-a]piperazin-6-one", "O=C1CCC2CNCCN12");
}

#[test]
fn cas_inverted_without_trailing_hyphen() {
    same("Benzene, 1,3-dimethoxy-5-butyl", "CCCCc1cc(OC)cc(OC)c1");
    same("Eicosane, 7-ethyl", "CCCCCCCCCCCCCC(CC)CCCCCC");
    same("Pyrazine, 2-decyl-3-methylthio", "CCCCCCCCCCc1nccnc1SC");
}

#[test]
fn cas_bare_hydrazone_oxime_and_semicarbazone_modifiers() {
    same("Acetaldehyde, methylhydrazone", "CC=NNC");
    same("Butanal, 2-butylhydrazone", "CCCC=NNCCCC");
    same("Cyclohexanone, o-methyloxime", "CON=C1CCCCC1");
    same("Benzaldehyde, 4-bromo-, 2-(6-(4-chlorophenyl)-1,2,4-triazin-3-yl)hydrazone", "Brc1ccc(C=NNc2ncc(-c3ccc(Cl)cc3)nn2)cc1");
    same("Benzaldehyde, p-isopropoxy-, 3-thiosemicarbazone", "CC(C)Oc1ccc(C=NNC(N)=S)cc1");
    same("Indole-3-carboxaldehyde, 2-phenyl-, 4-(p-tolyl)-3-thiosemicarbazone", "Cc1ccc(NC(=S)NN=Cc2c(-c3ccccc3)[nH]c3ccccc23)cc1");
    same("Benzaldehyde, 4-nitro-, 5-chloro-2-methylphenylhydrazone", "Cc1ccc(Cl)cc1NN=Cc1ccc([N+](=O)[O-])cc1");
    same("Acetone, 4,4-dimethylsemicarbazone", "CC(C)=NNC(=O)N(C)C");
}

/// 規則書 (P-21, P-65, P-73) の例を往復させて見つかった誤読。
#[test]
fn chalcogenoxanes_cation_suffixes_and_mixed_dianhydrides() {
    same("tetramethyldiboroxane", "CB(C)OB(C)C");
    same("dimethyldithioxane", "CSOSC");
    same("diphosphathiane", "PSP");
    same("selenopyrylium", "c1cc[se+]cc1");
    same("(N,N-dimethylmethanaminiumyl)acetate", "C[N+](C)(C)CC(=O)[O-]");
    same("phenylsulfanylium", "[S+]c1ccccc1");
    same("2,5-dioxopyrrolidin-1-ylium", "O=C1CCC(=O)[N+]1");
    same("(lambda5-phosphanylmethyl)benzene", "[PH4]Cc1ccccc1");
    same("acetic butanedioic propanoic dianhydride", "CC(=O)OC(=O)CCC(=O)OC(=O)CC");
    same("benzonitrile sulfide", "[S-][N+]#Cc1ccccc1");
    same("4-(selenocarboxy)benzoic acid", "OC(=[Se])c1ccc(C(=O)O)cc1");
    same("benzene-1,4-bis(carboximidamidium)", "NC(=[NH2+])c1ccc(C(N)=[NH2+])cc1");
    same("N,N,N-trimethylbenzamidium", "C[N+](C)(C)C(=O)c1ccccc1");
    same("N,N-dimethylguanidinium", "CN(C)C(N)=[NH2+]");
    same("O-(Benzotriazol-1-yl)-N,N,N',N'-tetramethyluronium hexafluorophosphate", "CN(C)C(On1nnc2ccccc12)=[N+](C)C.F[P-](F)(F)(F)(F)F");
}

/// ヒドリドを失った陽イオン (P-73.2, P-73.3) と、ケイ素・リンなどの母体に付いた炭素の接尾語。
#[test]
fn ylium_cations_and_hydride_carboxamides() {
    same("butylium", "[CH2+]CCC");
    same("propane-1,3-bis(ylium)", "[CH2+]C[CH2+]");
    same("ethane-1,1-bis(ylium)", "C[CH+2]");
    same("triphenylsilylium", "[Si+](c1ccccc1)(c1ccccc1)c1ccccc1");
    same("acetylium", "C[C+]=O");
    same("4-methoxybenzoylium", "COc1ccc([C+]=O)cc1");
    same("cyclohexanecarbonylium", "O=[C+]C1CCCCC1");
    same("2-phenyl-1lambda4-benzopyran-1-ylium", "c1ccc(-c2ccc3ccccc3[o+]2)cc1");
    same("trimethylsilanecarboxamide", "C[Si](C)(C)C(N)=O");
    same("N,1,1-trimethylphosphanecarboxamide", "CP(C)C(=O)NC");
}

#[test]
fn anilide_stems_and_generic_anilide_suffixes() {
    same("Isophthalanilide, 4',4''-dibromo-4-hydroxy-", "O=C(Nc1ccc(Br)cc1)c1ccc(O)c(C(=O)Nc2ccc(Br)cc2)c1");
    same("5-chloro-4'-nitrosalicylanilide", "O=C(Nc1ccc([N+](=O)[O-])cc1)c1cc(Cl)ccc1O");
    same("p-toluenesulfonanilide", "Cc1ccc(S(=O)(=O)Nc2ccccc2)cc1");
    same("4'-chlorocyclohexanecarboxanilide", "O=C(Nc1ccc(Cl)cc1)C1CCCCC1");
    same("1-Hexanesulfonanilide, 4'-nitro-", "CCCCCCS(=O)(=O)Nc1ccc([N+](=O)[O-])cc1");
    same("3-methylhexananilide", "CCCC(C)CC(=O)Nc1ccccc1");
}

#[test]
fn peptide_p_nitroanilides() {
    same("Benzyloxycarbonylglycyl-glycyl-arginine-4-nitroanilide", "NC(=N)NCCCC(NC(=O)CNC(=O)CNC(=O)OCc1ccccc1)C(=O)Nc1ccc([N+](=O)[O-])cc1");
    same("Acetylalanine 4-nitroanilide", "CC(NC(C)=O)C(=O)Nc1ccc([N+](=O)[O-])cc1");
    same("Succinyl-alanyl-alanyl-prolyl-phenylalanine-4-nitroanilide", "CC(NC(=O)CCC(=O)O)C(=O)NC(C)C(=O)N1CCCC1C(=O)NC(Cc1ccccc1)C(=O)Nc1ccc([N+](=O)[O-])cc1");
}

#[test]
fn dipeptide_codes_and_single_capped_residues() {
    same("His-Val", "CC(C)[C@H](NC(=O)[C@@H](N)Cc1cnc[nH]1)C(=O)O");
    same("Gly-Gly", "NCC(=O)NCC(=O)O");
    same("H-Thr-OH", "C[C@@H](O)[C@H](N)C(=O)O");
    same("Boc-Trp", "CC(C)(C)OC(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O");
}

#[test]
fn implied_hydrogens_per_ring_system_for_many_rings() {
    same("H-His-His-His-His-OH", "N[C@@H](Cc1c[nH]cn1)C(=O)N[C@@H](Cc1c[nH]cn1)C(=O)N[C@@H](Cc1c[nH]cn1)C(=O)N[C@@H](Cc1c[nH]cn1)C(=O)O");
}

#[test]
fn three_letter_peptides_with_n_methyl_residues() {
    same("Boc-N(Me)Leu-Val-OMe", "COC(=O)[C@@H](NC(=O)[C@H](CC(C)C)N(C)C(=O)OC(C)(C)C)C(C)C");
    same("H-Ala-N(Me)Leu-OH", "CC(C)C[C@@H](C(=O)O)N(C)C(=O)[C@H](C)N");
    same("Ac-N(Me)Phe-NH2", "CC(=O)N(C)[C@@H](Cc1ccccc1)C(N)=O");
}

#[test]
fn three_letter_peptides_with_side_chain_protection_and_more_caps() {
    same("Boc-Ser(tBu)-OH", "CC(C)(C)OC[C@H](NC(=O)OC(C)(C)C)C(=O)O");
    same("Boc-Lys(Z)-OH", "CC(C)(C)OC(=O)N[C@@H](CCCCNC(=O)OCc1ccccc1)C(=O)O");
    same("Fmoc-Cys(Trt)-Gly-NH2", "NC(=O)CNC(=O)[C@H](CSC(c1ccccc1)(c1ccccc1)c1ccccc1)NC(=O)OCC1c2ccccc2-c2ccccc21");
    same("Ac-DL-Lys(Cbz)(Cbz)-DL-Ala-DL-Ala-DL-Asn-OH", "CC(NC(=O)C(C)NC(=O)C(CCCCNC(=O)OCc1ccccc1)NC(C)=O)C(=O)NC(CC(N)=O)C(=O)O");
    same("Suc-Ala-Ala-Pro-Phe-pNA", "C[C@H](NC(=O)CCC(=O)O)C(=O)N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)N[C@@H](Cc1ccccc1)C(=O)Nc1ccc([N+](=O)[O-])cc1");
}

#[test]
fn cyclic_peptides_and_single_disulfide_bridge() {
    same("cyclo[Gly-Gly]", "O=C1CNC(=O)CN1");
    same("cyclo[Arg-Gly-Asp-D-Phe-Val]", "CC(C)[C@@H]1NC(=O)[C@@H](Cc2ccccc2)NC(=O)[C@H](CC(=O)O)NC(=O)CNC(=O)[C@H](CCCNC(N)=N)NC1=O");
    same("H-Cys(1)-Tyr-Ile-Gln-Asn-Cys(1)-Pro-Leu-Gly-NH2", "CC[C@H](C)[C@@H]1NC(=O)[C@H](Cc2ccc(O)cc2)NC(=O)[C@@H](N)CSSC[C@@H](C(=O)N2CCC[C@H]2C(=O)N[C@@H](CC(C)C)C(=O)NCC(N)=O)NC(=O)[C@H](CC(N)=O)NC(=O)[C@H](CCC(N)=O)NC1=O");
}

#[test]
fn peptide_penicillamine_deamino_cys_and_ring_substituted_residues() {
    same("H-Tyr-D-Cys(1)-Phe-D-Pen(1)-OH", "CC1([C@@H](NC(=O)[C@@H](NC(=O)[C@@H](CSS1)NC(=O)[C@H](CC2=CC=C(C=C2)O)N)CC3=CC=CC=C3)C(=O)O)C");
    same("H-Tyr(3,5-diI)-Ala-OH", "C[C@H](NC(=O)[C@@H](N)Cc1cc(I)c(O)c(I)c1)C(=O)O");
    same("Boc-Phe(4-CF3)-OH", "CC(C)(C)OC(=O)N[C@@H](Cc1ccc(C(F)(F)F)cc1)C(=O)O");
    same("deamino-Cys(1)-Tyr-Ile-Thr-Asn-Cys(1)-Pro-Lys-Gly-NH2", "CC[C@H](C)[C@H]1C(=O)N[C@H](C(=O)N[C@H](C(=O)N[C@@H](CSSCCC(=O)N[C@H](C(=O)N1)CC2=CC=C(C=C2)O)C(=O)N3CCC[C@H]3C(=O)N[C@@H](CCCCN)C(=O)NCC(=O)N)CC(=O)N)[C@@H](C)O");
}

#[test]
fn peptides_with_two_disulfide_pairs() {
    same("H-Cys(1)-Pro-Cys(2)-Phe-Leu-Leu-Gly-Cys(1)-Cys(2)-OH", "CC(C)C[C@H]1C(=O)N[C@H](C(=O)NCC(=O)N[C@H]2CSSC[C@@H](C(=O)N3CCC[C@H]3C(=O)N[C@@H](CSSC[C@H](NC2=O)C(=O)O)C(=O)N[C@H](C(=O)N1)CC4=CC=CC=C4)N)CC(C)C");
}

#[test]
fn hydroperoxybenzoic_is_not_peroxybenzoic() {
    same("4-hydroperoxybenzoic acid", "OOc1ccc(cc1)C(=O)O");
    same("3-chloroperoxybenzoic acid", "OOC(=O)c1cccc(Cl)c1");
}

#[test]
fn l_amino_acid_with_heavy_beta_substituent_is_2r() {
    same("3-fluoro-L-alanine", "N[C@@H](CF)C(=O)O");
    same("3-sulfanyl-L-valine", "CC(C)(S)[C@H](N)C(=O)O");
    same("3-hydroxy-L-valine", "CC(C)(O)[C@H](N)C(=O)O");
}

#[test]
fn bare_alditols_vendor_bis_and_azolinediones() {
    same("1-Deoxy-1-(methylamino)hexitol", "CNCC(O)C(O)C(O)C(O)CO");
    same("1,6-Dideoxy-1,6-diiodohexitol", "OC(CI)C(O)C(O)C(O)CI");
    same("N-[3-(5,7-dimethyl-1,3-benzoxazol-2-yl)phenyl]-3,5-bisnitrobenzamide", "Cc1cc(C)c2oc(-c3cccc(NC(=O)c4cc([N+](=O)[O-])cc([N+](=O)[O-])c4)c3)nc2c1");
    same("3-Chloro-1-(2-methylphenyl)-4-(3-methylphenoxy)azoline-2,5-dione", "Cc1cccc(OC2=C(Cl)C(=O)N(c3ccccc3C)C2=O)c1");
}

#[test]
fn tetraphene_is_a_component_but_tetraphenyl_is_not() {
    same("7-chlorotetraphene", "Clc1c2ccccc2cc2c1ccc1ccccc12");
    same("benzo[m]tetraphene", "c1ccc2c(c1)ccc1cc3ccc4ccccc4c3cc12");
    same("benzo[pqr]tetraphene", "c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34");
    same("tetraphenylmethane", "c1ccc(cc1)C(c1ccccc1)(c1ccccc1)c1ccccc1");
    same("tetraphenylphosphonium", "c1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)c1ccccc1");
}

#[test]
fn primes_of_multiplied_ring_assemblies() {
    let sym = "OC(=O)c1ccc(-c2ccccc2)c(c1)Cc1cc(ccc1-c1ccccc1)C(=O)O";
    same("2,2''-methylenebis([1,1'-biphenyl]-4-carboxylic acid)", sym);
    same("2,2'-methylenebis([1,1'-biphenyl]-4-carboxylic acid)", sym);
    let para = "CN(C)c1ccc(cc1)-c1ccc(cc1)Cc1ccc(cc1)-c1ccc(cc1)N(C)C";
    same("4',4'''-methylenebis(N,N-dimethyl[1,1'-biphenyl]-4-amine)", para);
    same("4',4''-methylenebis(N,N-dimethyl[1,1'-biphenyl]-4-amine)", para);
}

#[test]
fn steroid_hydroxy_beta_with_alkyl_alpha_at_same_locant() {
    // 17beta-hydroxy と 17alpha-methyl: 立体は OH の側の記述子で決める
    same("17beta-hydroxy-17alpha-methylandrost-4-en-3-one", "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@]2(C)O");
    same("17beta-hydroxy-17alpha-ethynylandrost-4-en-3-one", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@@]21C");
}

#[test]
fn substituted_trehalose_inline_lipid_descriptors_and_alpha_trifluorotoluidines() {
    same("2-O-palmitoyl-3-O-((2E,4S,6S)-2,4,6-trimethyltetracos-2-enoyl)-2'-O-sulfo-alpha,alpha-trehalose", "CCCCCCCCCCCCCCCCCC[C@H](C)C[C@H](C)/C=C(\\C)/C(=O)O[C@H]1[C@@H]([C@H](O[C@@H]([C@@H]1OC(=O)CCCCCCCCCCCCCCC)O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)OS(=O)(=O)O)CO)O");
    same("2S,4S,6S-trimethyl-3S-hydroxy-tetracosanoic acid", "CCCCCCCCCCCCCCCCCC[C@H](C)C[C@H](C)[C@H](O)[C@H](C)C(=O)O");
    same("4-Nitro-alpha,alpha,alpha-trifluoro-o-toluidine", "Nc1ccc([N+](=O)[O-])cc1C(F)(F)F");
    same("Isonicotinamidine, N-(alpha,alpha,alpha-trifluoro-m-tolyl)-", "C1=CC(=CC(=C1)N=C(C2=CC=NC=C2)N)C(F)(F)F");
}

#[test]
fn hydrophthalimides_use_phthalic_numbering_and_methyleugenols() {
    same("1,2,3,6-Tetrahydrophthalimide", "C1C=CCC2C1C(=O)NC2=O");
    same("N-phenyl-3,4,5,6-tetrahydrophthalimide", "O=C1N(c2ccccc2)C(=O)C2=C1CCCC2");
    same("hexahydrophthalimide", "O=C1NC(=O)C2CCCCC12");
    same("Methylisoeugenol", "CC=Cc1ccc(OC)c(OC)c1");
}

#[test]
fn noncarbon_oxoacids_and_multiplied_anions() {
    // `bis(sulfate)`, `tris(iodide)` (P-16.3.6)
    same("aluminum magnesium bis(sulfate)", "[Al+3].[Mg+2].[O-]S(=O)(=O)[O-].[O-]S(=O)(=O)[O-]");
    same("aluminum tris(iodide)", "[Al+3].[I-].[I-].[I-]");
    same("calcium bis(hydrogen carbonate)", "[Ca+2].OC(=O)[O-].OC(=O)[O-]");
    same("ethane-1,2-diyl bis(phosphate)", "[O-]P(=O)([O-])OCCOP(=O)([O-])[O-]");
    same("disodium ethane-1,2-diyl bis(sulfate)", "[Na+].[Na+].[O-]S(=O)(=O)OCCOS(=O)(=O)[O-]");
    same("1,4-phenylene bis(trihydrogen diphosphate)", "OP(=O)(O)OP(=O)(O)Oc1ccc(cc1)OP(=O)(O)OP(=O)(O)O");
    // 二リン酸・三リン酸のエステル
    same("ethyl trihydrogen diphosphate", "CCOP(=O)(O)OP(=O)(O)O");
    same("ethyl tetrahydrogen triphosphate", "CCOP(=O)(O)OP(=O)(O)OP(=O)(O)O");
    same("methyl hydrogen disulfate", "COS(=O)(=O)OS(=O)(=O)O");
    same("triphosphoric acid", "OP(=O)(O)OP(=O)(O)OP(=O)(O)O");
    // P-67.1.1.1
    same("arsoric acid", "O[As](=O)(O)O");
    same("trimethyl arsorite", "CO[As](OC)OC");
    same("trimethyl stiborite", "CO[Sb](OC)OC");
    same("ethyl dihydrogen phosphite", "CCOP(O)O");
    same("methyl dihydrogen borate", "COB(O)O");
    same("tellurous acid", "O[Te](=O)O");
    same("chromic acid", "O[Cr](=O)(=O)O");
    same("hypobromous acid", "OBr");
}

#[test]
fn unbracketed_nesting_on_phosphonic_acid_keeps_substituents_on_the_chain() {
    same("1-amino-2-chloropropylphosphonic acid", "CC(Cl)C(N)P(=O)(O)O");
    same("1-amino-3-(methylthio)propyl(phenyl)phosphinic acid", "CSCCC(N)P(=O)(O)c1ccccc1");
}

#[test]
fn cas_inverted_ortho_meta_para_parents_and_toluidides() {
    same("p-Dioxane, 2,5-dimethyl-3-methylene-", "CC1COC(C(=C)O1)C");
    same("m-Anisidine, N-methyl-N-nitroso-", "CN(C1=CC(=CC=C1)OC)N=O");
    same("o-Anisic acid, 3,5-diiodo-", "COc1c(I)cc(I)cc1C(=O)O");
    same("o-Acetotoluidide, 6'-chloro-2-(isobutylamino)-", "CC1=C(C(=CC=C1)Cl)NC(=O)CNCC(C)C");
    same("o-Cresol, 4-hexyl-alpha-(2-hydroxyanilino)-", "CCCCCCc1ccc(O)c(CNc2ccccc2O)c1");
    same("m-Toluidine, 4-(octyloxy)-alpha-(propylthio)-", "CCCCCCCCOc1ccc(N)cc1CSCCC");
}

#[test]
fn two_alpha_prefixes_on_one_tolyl_do_not_panic() {
    same("alpha-Bromo-alpha-methyl-p-tolyl 5-chloro-2-thienyl ketone", "CC(Br)c1ccc(C(=O)c2ccc(Cl)s2)cc1");
    same("dibenzo-p-dioxin", "c1ccc2c(c1)Oc1ccccc1O2");
}

#[test]
fn cymene_parents_and_cas_locant_diesters() {
    same("p-Cymene-2-carboxylic acid, 3-(2-(dimethylamino)ethoxy)-, benzyl ester", "CC1=C(C(=C(C(C)C)C=C1)OCCN(C)C)C(=O)OCC1=CC=CC=C1");
    same("p-cymen-8-ol", "Cc1ccc(C(C)(C)O)cc1");
    same("Thiophene-2,4-dicarboxylic acid, 3-methyl-5-(2,5-dioxo-3-pyrrolin-1-yl)-, 2-ethyl-4-methyl ester", "CCOC(=O)c1sc(N2C(=O)C=CC2=O)c(C(=O)OC)c1C");
}

#[test]
fn fusion_locant_parens_after_substituent_and_unlocanted_chain_diesters() {
    same("5-Methyl(1,2,4)triazolo(1,5-a)pyrimidin-7-amine", "Cc1cc(N)n2ncnc2n1");
    same("2-Butoxyethyl 2-ethylhexyl hexanedioate", "CCCCOCCOC(=O)CCCCC(=O)OCC(CC)CCCC");
}

#[test]
fn lowercased_n_locants_in_amides_thiophosphinyl_and_carbamothioates() {
    same("4-Chloro-n-propylbenzenesulfonamide", "CCCNS(=O)(=O)C1=CC=C(C=C1)Cl");
    same("n-Butyl-2-chloro-n-phenylacetamide", "CCCCN(C1=CC=CC=C1)C(=O)CCl");
    same("N-Methyl-n-propylcyclopropanamine", "CCCN(C)C1CC1");
    same("2-Oxo-2-(2-phenylhydrazinyl)-n-propylacetamide", "CCCNC(=O)C(=O)NNc1ccccc1");
    same("n-propylamine", "CCCN");
    same("Di(2-acetoxy-n-propyl)amine", "CC(=O)OC(C)CNCC(C)OC(C)=O");
    same("N-(Dimethylthiophosphinyl)methylamine", "CNP(C)(C)=S");
    same("S-ethyl (2-chloroethyl)methylcarbamothioate", "CCSC(=O)N(C)CCCl");
}

#[test]
fn cas_amine_with_comma_anion_is_a_salt() {
    same("Decylamine, acetate", "CCCCCCCCCCN.CC(=O)O");
    same("Aniline, acetate", "Nc1ccccc1.CC(=O)O");
}

#[test]
fn alkoxide_names() {
    same("Sodium methoxide", "C[O-].[Na+]");
    same("potassium tert-butoxide", "CC(C)(C)[O-].[K+]");
    same("Antimony triethoxide", "CC[O-].CC[O-].CC[O-].[Sb+3]");
    same("titanium(4+) tetraisopropoxide", "CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-].[Ti+4]");
    same("Zirconium 2-methyl-2-butoxide", "CCC(C)(C)[O-].CCC(C)(C)[O-].CCC(C)(C)[O-].CCC(C)(C)[O-].[Zr+4]");
    same("sodium 2-ethylhexoxide", "CCCCC(CC)C[O-].[Na+]");
    same("Lithium trifluoroethoxide", "[Li+].C(C(F)(F)F)[O-]");
    same("sodium thioethoxide", "CC[S-].[Na+]");
    same("Trichloroethanol", "C(C(Cl)(Cl)Cl)O");
}

#[test]
fn rings_of_repeating_units() {
    same("Decamethylcyclopentasiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1");
    same("Hexamethylcyclotrisilazane", "C[Si]1(C)N[Si](C)(C)N[Si](C)(C)N1");
    same("Hexachlorocyclotriphosphazene", "N1=P(Cl)(Cl)N=P(Cl)(Cl)N=P1(Cl)Cl");
    same("2,2,4,4-Tetramethyl-6,6-diphenyl-[1,3,5,2,4,6]cyclotrisiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](c2ccccc2)(c2ccccc2)O1");
}

#[test]
fn metal_charge_from_written_anion_counts() {
    same("iron trichloride", "[Fe+3].[Cl-].[Cl-].[Cl-]");
    same("tin tetrachloride", "[Sn+4].[Cl-].[Cl-].[Cl-].[Cl-]");
    same("titanium trichloride", "[Ti+3].[Cl-].[Cl-].[Cl-]");
    same("lead tetraacetate", "[Pb+4].CC(=O)[O-].CC(=O)[O-].CC(=O)[O-].CC(=O)[O-]");
    same("antimony pentachloride", "[Sb+5].[Cl-].[Cl-].[Cl-].[Cl-].[Cl-]");
    same("aluminum trichloride", "[Al+3].[Cl-].[Cl-].[Cl-]");
    same("gallium triiodide", "[Ga+3].[I-].[I-].[I-]");
    same("potassium triiodide", "[K+].I[I-]I");
    same("antimony trioxide", "[Sb+3].[Sb+3].[O-2].[O-2].[O-2]");
    same("calcium bis(phosphate)", "[Ca+2].[Ca+2].[Ca+2].[O-]P(=O)([O-])[O-].[O-]P(=O)([O-])[O-]");
    same("titanium(4+) trichloride", "[Ti+4].[Cl-].[Cl-].[Cl-]");
}

#[test]
fn cas_triazen_1_yl_with_unsaturation_locant() {
    same("4-(3,3-Dimethyl-1-triazen-1-yl)benzonitrile", "CN(C)N=Nc1ccc(C#N)cc1");
    same("2-(3-(5-Chloro-2-methoxyphenyl)-1-methyl-2-triazen-1-yl)acetic acid", "COc1ccc(Cl)cc1N=NN(C)CC(=O)O");
}

#[test]
fn phosphinic_acids_take_both_prefixes_and_dodecamethylene() {
    same("Phosphinic acid, (3-oxopropyl)phenyl-, ethyl ester", "CCOP(=O)(CCC=O)c1ccccc1");
    same("(3-Aminopropyl)methylphosphinic acid", "CP(=O)(CCCN)O");
    same("Cyclohexylmethylphosphinic acid, methyl ester", "COP(=O)(C)C1CCCCC1");
    same("tert-Butylphenylphosphinic acid", "CC(C)(C)P(=O)(c1ccccc1)O");
    same("dodecamethylenediamine", "NCCCCCCCCCCCCN");
    same("Ammonium, oxydiethylenebis(allyldimethyl-, dibromide", "C=CC[N+](C)(C)CCOCC[N+](C)(C)CC=C.[Br-].[Br-]");
}

#[test]
fn decalin_imidothiocarbamates_and_cyclophosphazenes() {
    same("Perfluoro-2-methyldecalin", "FC1(F)C(F)(F)C2(F)C(F)(F)C(F)(F)C(F)(C(F)(F)F)C(F)(F)C2(F)C(F)(F)C1(F)F");
    same("(2-Amino-1,3-thiazol-4-YL)methyl imidothiocarbamate", "C1=C(N=C(S1)N)CSC(=N)N");
    same("2,2-Dichloro-1-(formylamino)vinyl N'-(3,4-dichlorophenyl)-N,N-diethylimidothiocarbamate", "CCN(CC)C(=NC1=CC(=C(C=C1)Cl)Cl)SC(=C(Cl)Cl)NC=O");
    same("Hexachlorocyclotriphosphazene", "ClP1(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=N1");
}

#[test]
fn neuraminic_acids_with_anomers_and_o_acyl_groups() {
    same("N-Acetyl-Neuraminic Acid", "CC(=O)N[C@@H]1[C@H](CC(O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O");
    same("N-acetyl-beta-neuraminic acid", "CC(=O)N[C@@H]1[C@H](C[C@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O");
    same("N-Acetyl-alpha-D-neuraminic acid", "CC(=O)N[C@@H]1[C@H](C[C@@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O");
    same("N-Acetyl-4-O-acetylneuraminic acid", "CC(=O)N[C@@H]1[C@H](CC(O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)OC(=O)C");
    same("N-glycolylglycine", "OCC(=O)NCC(=O)O");
}

#[test]
fn dotted_fusion_and_locant_separators() {
    same("2-Nitro-7-bromonaphtho(2.1-b)furan", "C1=CC2=C(C=CC3=C2C=C(O3)[N+](=O)[O-])C=C1Br");
    same("2.5-Dimethylphenol", "Cc1ccc(C)c(O)c1");
}

#[test]
fn glued_alkyl_esters_phytanic_and_allophanic_acids() {
    same("Acetylsalicylic acid-propargylester", "C#CCOC(=O)c1ccccc1OC(C)=O");
    same("Propanoic acid, 2,3-dichloropropylester", "CCC(=O)OCC(Cl)CCl");
    same("2-Oxophytanic acid", "CC(C)CCCC(C)CCCC(C)CCCC(C)C(=O)C(=O)O");
    same("Allophanic acid, 2-(o-bromophenyl)-, ethyl ester", "CCOC(=O)N(C1=CC=CC=C1Br)C(=O)N");
    same("3-Allophanoylpyrazine-2-carboxylic acid", "C1=CN=C(C(=N1)C(=O)NC(=O)N)C(=O)O");
}

#[test]
fn lipidmaps_triacylglycerols_and_shorthand_acyls() {
    same("1-Stearoyl-2-myristoyl-3-vaccenoyl-glycerol", "CCCCCCCCCCCCCCCCCC(=O)OC[C@@H](COC(=O)CCCCCCCCC/C=C\\CCCCCC)OC(=O)CCCCCCCCCCCCC");
    same("1-Palmitoyl-2-myristoyl-3-eicosapentaenoyl-glycerol", "CCCCCCCCCCCCCCCC(=O)OC[C@@H](COC(=O)CCC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CC)OC(=O)CCCCCCCCCCCCC");
    same("1-Stearoyl-2-arachidonyl-3-arachidonyl-glycerol", "CCCCCCCCCCCCCCCCCCCC(=O)OC[C@H](COC(=O)CCCCCCCCCCCCCCCCC)OC(=O)CCCCCCCCCCCCCCCCCCC");
    same("1-Myristoyl-2-stearoyl-3-a-linolenoyl-glycerol", "CCCCCCCCCCCCCCCCCC(=O)O[C@@H](COC(=O)CCCCCCCCCCCCC)COC(=O)CCCCCCC/C=C\\C/C=C\\C/C=C\\CC");
    same("1-Vaccenoyl-2-meadoyl-3-homo-g-linolenoyl-glycerol", "CCCCCCCC/C=C\\C/C=C\\C/C=C\\CCCC(=O)O[C@@H](COC(=O)CCCCCCCCC/C=C\\CCCCCC)COC(=O)CCCCCC/C=C\\C/C=C\\C/C=C\\CCCCC");
}

#[test]
fn rac_glycerol_lipids_have_no_centre_configuration() {
    same("1-Oleoyl-3-palmitoyl-rac-glycerol", "CCCCCCCCCCCCCCCC(=O)OCC(O)COC(=O)CCCCCCC/C=C\\CCCCCCCC");
    same("1-O-Hexadecyl-2-O-methyl-rac-glycero-3-phosphocholine", "CCCCCCCCCCCCCCCCOCC(COP(=O)([O-])OCC[N+](C)(C)C)OC");
    same("1-O-Hexadecyl-3-O-methyl-rac-glycerol", "CCCCCCCCCCCCCCCCOCC(O)COC");
}

#[test]
fn written_and_bare_metals_in_one_mixture() {
    same("antimony(5+); chloride; antimony", "[Sb+5].[Cl-].[Sb]");
    same("silver; silver(1+); silver(1+); chloride", "[Ag].[Ag+].[Ag+].[Cl-]");
}

#[test]
fn charged_suffixes_and_cas_ions() {
    same("Adipate(2-)", "[O-]C(=O)CCCCC([O-])=O");
    same("Benzoic acid, 3-(acetylamino)-2,4,6-triiodo-5-((methylamino)carbonyl)-, ion(1-)", "CC(=O)NC1=C(C(=C(C(=C1I)C(=O)[O-])I)C(=O)NC)I");
    same("6H-Pyrido(4,3-b)carbazol-9-ol, 5,11-dimethyl-, ion(1-)", "CC1=C2C=CN=CC2=C(C3=C1NC4=C3C=C(C=C4)[O-])C");
    same("Methane, trichloro-, ion(1-)", "[C-](Cl)(Cl)Cl");
}

#[test]
fn cas_monosodium_and_disodium_salts() {
    same("Benzoic acid, 4-chloro-, monosodium salt", "[O-]C(=O)c1ccc(Cl)cc1.[Na+]");
    same("4-[(2-Acetamidoethyl)dithio]butanesulfinic acid, monosodium salt", "CC(=O)NCCSSCCCCS(=O)[O-].[Na+]");
}

#[test]
fn cas_inner_salts_from_neutral_cores() {
    same("Benzoic acid, 2-(2-aminoethyldithio)-, inner salt", "[NH3+]CCSSc1ccccc1C([O-])=O");
}

#[test]
fn n_aryl_sulfonamido_groups() {
    same("2-[N-(2-methoxyphenyl)benzenesulfonamido]acetamide", "NC(=O)CN(c1ccccc1OC)S(=O)(=O)c1ccccc1");
    same("Ethyl 2-(4-chloro-N-(2-chlorobenzyl)phenylsulfonamido)acetate", "CCOC(=O)CN(Cc1ccccc1Cl)S(=O)(=O)c1ccc(Cl)cc1");
}

#[test]
fn asparagine_side_chain_n_and_alpha_amides() {
    same("N-(2-ethylphenyl)-N~2~-[(furan-2-yl)methyl]asparagine", "CCC1=CC=CC=C1NC(=O)CC(C(=O)O)NCC2=CC=CO2");
    same("N-(4-chlorophenyl)-N~2~-(furan-2-ylmethyl)-alpha-asparagine", "C1=COC(=C1)CNC(CC(=O)O)C(=O)NC2=CC=C(C=C2)Cl");
    same("N-acetylasparagine", "NC(=O)CC(NC(C)=O)C(=O)O");
}

#[test]
fn title_case_fusion_letters_and_para_meta() {
    same("Benzo(B)Fluoranthene", "C1=C2C(=C3C=CC=C4C5=CC=CC=C5C1=C34)C=CC=C2");
    same("5,7-Dimethyl(1,2,4)Triazolo(4,3-A)Pyrimidine-3-Carboxylic Acid", "CC1=CC(=NC2=NN=C(N12)C(=O)O)C");
    same("1-tert-Butyl-3-P-Tolyl-1h-Pyrazolo[3,4-D]Pyrimidin-4-Ylamine", "CC1=CC=C(C=C1)C2=NN(C3=NC=NC(=C23)N)C(C)(C)C");
    same("N-(P-Tosyl)-2-fluorenamine", "Cc1ccc(cc1)S(=O)(=O)Nc1ccc2-c3ccccc3Cc2c1");
}

#[test]
fn symmetric_and_vicinal_triazolo_prefixes() {
    same("6-chloro-s-triazolo[4,3-b]pyridazine", "Clc1ccc2nncn2n1");
    same("1H-v-Triazolo(4,5-d)pyrimidine-5,7(4H,6H)-dione, 4,6-dimethyl-", "CN1C(=O)N(C)c2[nH]nnc2C1=O");
    same("Pyrido(3,4-d)-s-triazolo(3,4-f)pyrimidine", "c1cc2c(cn1)ncn1cnnc21");
}

#[test]
fn cas_s_triazole_2_thiol_and_biphenoxy() {
    same("s-Triazole-2-thiol, 5-(4-biphenylyloxymethyl)-1-(o-ethoxyphenyl)-", "CCOC1=CC=CC=C1N2C(=NNC2=S)COC3=CC=C(C=C3)C4=CC=CC=C4");
    same("s-Triazole-2-thiol, 5-(4-biphenoxymethyl)-1-(p-tolyl)-", "Cc1ccc(cc1)N1C(=S)NN=C1COc1ccc(cc1)-c1ccccc1");
}

#[test]
fn cyclopenta_peri_locants_in_parentheses() {
    same("4H-Cyclopenta(4,5)thieno(2,3-d)pyrimidin-4-one, 1,5,6,7-tetrahydro-2-phenyl-", "O=C1NC(=NC2=C1C1=C(S2)CCC1)c1ccccc1");
}

#[test]
fn glued_s_esters_and_o_ester_thiocarbamates() {
    same("S-Allyl-N,N-diethyldithiocarbamate", "CCN(CC)C(=S)SCC=C");
    same("O-Isobutyl-N-methylthionocarbamate", "CC(C)COC(=S)NC");
    same("O-ethyl [(3-chloro-1-benzothien-2-yl)carbonyl]thiocarbamate", "CCOC(=S)NC(=O)C1=C(C2=CC=CC=C2S1)Cl");
    same("O-(2-Phenoxyethyl) 2-furoyl(phenyl)thiocarbamate", "C1=CC=C(C=C1)N(C(=O)C2=CC=CO2)C(=S)OCCOC3=CC=CC=C3");
}

#[test]
fn phosphorus_ring_sulfides_and_selenides() {
    same("5,5-Dimethyl-2-phenoxy-1,3,2-dioxaphosphorinane 2-sulphide", "CC1(C)COP(=S)(Oc2ccccc2)OC1");
    same("1,3,2-Dioxaphosphorinan-2-amine, N,N-dimethyl-, 2-sulfide", "CN(C)P1(=S)OCCCO1");
    same("4-Phosphorinanone, 2,2,6,6-tetramethyl-1-phenyl-, 1-sulfide", "CC1(C)CC(=O)CC(C)(C)P1(=S)c1ccccc1");
    same("2-methyl-1,3,2-dioxaphospholane 2-selenide", "CP1(=[Se])OCCO1");
    same("dimethyl sulfide", "CSC");
}

#[test]
fn carbazates_and_spaced_sulfonates() {
    same("Benzhydryl carbazate", "NNC(=O)OC(c1ccccc1)c1ccccc1");
    same("Ethyl 3-(chloroformyl)carbazate", "CCOC(=O)NNC(=O)Cl");
    same("Ethyl chloromethane sulfonate", "CCOS(=O)(=O)CCl");
}

#[test]
fn cas_heading_missing_hyphen_with_brackets() {
    same("Spiro[4.5]dec-6-en-1-ol, 2,6,10,10-tetramethyl", "CC1CCC2(C1O)C(C)=CCCC2(C)C");
    same("1-Propanethiol, 2-methyl-1-(methylthio)", "CSC(S)C(C)C");
}

#[test]
fn cas_stereo_after_heading_and_diacid_esters() {
    same("2-Butenedioic acid (2Z)-, bis(1-methylethyl) ester", "CC(C)OC(=O)/C=C\\C(=O)OC(C)C");
    same("Butanedioic acid, 1,4-dipropyl ester", "CCCOC(=O)CCC(=O)OCCC");
    same("2-Butenedioic acid (2Z)-, 1-(2-hydroxyethyl) ester", "OCCOC(=O)/C=C\\C(=O)O");
    same("Ethanedioic acid, 1,2-bis[(4-methylphenyl)methyl] ester", "Cc1ccc(COC(=O)C(=O)OCc2ccc(C)cc2)cc1");
}

#[test]
fn cas_biguanides_and_toluamides() {
    same("N-Ethylimidodicarbonimidic diamide", "CCN=C(N)N=C(N)N");
    same("N-(3,4-Dichlorophenyl)-N'-(1-methylethyl)imidodicarbonimidic diamide", "CC(C)N=C(N)N=C(N)NC1=CC(=C(C=C1)Cl)Cl");
    same("1-phenylbiguanide", "NC(=N)NC(=N)Nc1ccccc1");
    same("N,N-diethyl-m-toluamide", "CCN(CC)C(=O)C1=CC=CC(=C1)C");
    same("N-methyl-2-toluamide", "CC1=CC=CC=C1C(=O)NC");
}

#[test]
fn carbamothioic_chlorides_are_acid_halides() {
    same("Carbamothioic chloride, dimethyl-", "CN(C)C(Cl)=S");
    same("Carbamothioic chloride, (4-chlorophenyl)methyl-(9CI)", "C1=CC(=CC=C1CNC(=S)Cl)Cl");
}

#[test]
fn parenthesized_indicated_hydrogen_before_ring_names() {
    same("4,4,7,7-Tetranitro-4,5,6,7-tetrahydro(2H)benzotriazole", "C1CC(C2=NNN=C2C1([N+](=O)[O-])[N+](=O)[O-])([N+](=O)[O-])[N+](=O)[O-]");
    same("1,2,4,5,7,8-Hexachloro(9H)xanthene", "Clc1cc(Cl)c2Oc3c(Cl)cc(Cl)c(Cl)c3Cc2c1Cl");
}

#[test]
fn n_protected_saturated_rings() {
    same("N-Boc-piperazine", "CC(C)(C)OC(=O)N1CCNCC1");
    same("N-Cbz-pyrrolidine", "O=C(OCc1ccccc1)N1CCCC1");
}

#[test]
fn ortho_meta_toluenesulfonamides() {
    same("N-Ethyl-o-toluenesulfonamide", "CCNS(=O)(=O)C1=CC=CC=C1C");
    same("5-Chloro-o-toluenesulfonamide", "CC1=C(C=CC(=C1)Cl)S(=O)(=O)N");
    same("4-Chloro-m-toluenesulfonamide", "CC1=CC(=C(C=C1)Cl)S(=O)(=O)N");
    same("o-Toluenesulfonamide, 4-amino-N-(2-hydroxyethyl)-", "CC1=C(C=CC(=C1)N)S(=O)(=O)NCCO");
    same("N-methyl-4-toluenesulfonamide", "CNS(=O)(=O)c1ccc(C)cc1");
}

#[test]
fn flavylium_b_ring_locants_and_phenanthridinone() {
    same("3,4',5,7-Tetrahydroxy-3'-methoxyflavylium", "COc1cc(ccc1O)-c1[o+]c2cc(O)cc(O)c2cc1O");
    same("4'-Methoxy-4-methyl-7-hydroxyflavylium chloride", "COc1ccc(cc1)-c1cc(C)c2ccc(O)cc2[o+]1.[Cl-]");
    same("4-Methylthioflavylium perchlorate", "Cc1cc(-c2ccccc2)[s+]c2ccccc12.[O-]Cl(=O)(=O)=O");
    same("2-Phenylphenanthridinone", "O=C1Nc2ccc(cc2-c2ccccc12)-c1ccccc1");
}

#[test]
fn triphenylmethane_ring_locants() {
    same("4-Methoxytriphenylmethane", "COC1=CC=C(C=C1)C(C2=CC=CC=C2)C3=CC=CC=C3");
    same("4,4'-diaminotriphenylmethane", "Nc1ccc(cc1)C(c1ccccc1)c1ccc(N)cc1");
    same("4,4',4''-trimethoxytriphenylmethane", "COc1ccc(cc1)C(c1ccc(OC)cc1)c1ccc(OC)cc1");
}

#[test]
fn delta4_thiazoline_thiones_and_racemic_tags() {
    same("3-[4-(Dimethylamino)phenyl]-4-phenyl-1,3-thiazoline-2-thione", "CN(C)C1=CC=C(C=C1)N2C(=CSC2=S)C3=CC=CC=C3");
    same("dl-4-Ethyl-3-(1-carboxyethyl)-delta(4)-thiazoline-2-thione", "CCC1=CSC(=S)N1C(C)C(=O)O");
    same("1,3-Dimethylbenzimidazoline-2-thione", "CN1C2=CC=CC=C2N(C1=S)C");
    same("DL-2-Phenoxypropionic acid", "CC(C(=O)O)OC1=CC=CC=C1");
    same("dl-2,3-Dichlorobutane", "CC(Cl)C(C)Cl");
    same("L-Phenylglycine", "C1=CC=C(C=C1)[C@@H](C(=O)O)N");
    same("D-4-Chlorophenylglycine", "C1=CC(=CC=C1[C@H](C(=O)O)N)Cl");
}

#[test]
fn cas_heading_comma_without_space() {
    same("Benzene,1-ethyl-4-isocyano-", "CCc1ccc(cc1)[N+]#[C-]");
    same("Glycine,N-[[5-(hydroxymethyl)-2-furanyl]carbonyl]-,methyl ester", "COC(=O)CNC(=O)c1ccc(CO)o1");
    same("Benzamide,N,N-bis(1-methylethyl)-4-nitro-", "CC(C)N(C(C)C)C(=O)c1ccc(cc1)[N+](=O)[O-]");
    same("Bicyclo[9.3.1]pentadeca-1(15),11,13-triene", "C1CCCCC2=CC=CC(=C2)CCCC1");
}

#[test]
fn greek_locants_on_trivial_acids_and_acid_chlorides() {
    same("gamma-aminobutyric acid", "NCCCC(=O)O");
    same("alpha-Phenyl-gamma-aminobutyric acid", "NCCC(C(=O)O)c1ccccc1");
    same("beta-chloropropionitrile", "ClCCC#N");
    same("Ethyl-alpha-(4-hydroxy-3-methoxy-phenyl)-propionate", "CCOC(=O)C(C)C1=CC(=C(C=C1)O)OC");
    same("3-(9-Anthryl)-propionic acid chloride", "ClC(=O)CCc1c2ccccc2cc2ccccc12");
    same("2,6-Diaminohexanoic acid chloride", "NCCCCC(N)C(=O)O.[Cl-]");
    same("4-Chloroacetylaminobenzoic acid chloride", "ClCC(=O)Nc1ccc(cc1)C(Cl)=O");
}

#[test]
fn beta_alanine_as_peptide_c_terminus() {
    same("glycyl-beta-alanine", "NCC(=O)NCCC(=O)O");
    same("L-leucyl-beta-alanine", "CC(C)C[C@H](N)C(=O)NCCC(=O)O");
    same("glycyl-beta-alaninamide", "NCC(=O)NCCC(N)=O");
}

#[test]
fn acetoacetates_and_p_locant_on_phosphonic_acid() {
    same("Ethyl 2,2-dichloroacetoacetate", "CCOC(=O)C(Cl)(Cl)C(C)=O");
    same("ethyl acetoacetate", "CCOC(=O)CC(C)=O");
    same("P-(3-Methyl-2-oxiranyl)phosphonic acid", "CC1OC1P(=O)(O)O");
}

#[test]
fn conjunctive_names_on_unsaturated_rings() {
    same("3-cyclohexene-1-methanol", "OCC1CCC=CC1");
    same("2-cyclohexene-1-acetic acid", "OC(=O)CC1CCCC=C1");
    same("3-Cyclohexene-1-methanol, alpha,4,6,6-tetramethyl-, 1-acetate", "CC(=O)OC(C)C1CC=C(C)CC1(C)C");
    same("cyclohexanemethanol", "OCC1CCCCC1");
}

#[test]
fn dithiocarbonates_and_lowercase_o_locants() {
    same("O-octyl hydrogen dithiocarbonate", "CCCCCCCCOC(=S)S");
    same("O-ethyl S-methyl dithiocarbonate", "CCOC(=S)SC");
    same("S-Ethyl o-methyl thiocarbonate", "CCSC(=O)OC");
}

#[test]
fn primed_n_ring_yl_and_furfuryl_locant() {
    same("N-phenyl-N'-3-pyridinylurea", "O=C(Nc1ccccc1)Nc1cccnc1");
    same("2-furfurylamine", "NCc1ccco1");
    same("4(3H)-Quinazolinone, 3-furfuryl-2-methyl-", "CC1=NC2=CC=CC=C2C(=O)N1CC3=CC=CO3");
}

#[test]
fn locant_esters_of_trivial_diacids() {
    same("1-Ethyl 3-methyl malonate", "CCOC(=O)CC(=O)OC");
    same("1-[2-(4-Bromophenyl)-2-oxoethyl] 4-methyl terephthalate", "COC(=O)C1=CC=C(C=C1)C(=O)OCC(=O)C2=CC=C(C=C2)Br");
    // 置換基のロカントは別
    same("2-Hydroxyethyl 4-hydroxybutyl phthalate", "C1=CC=C(C(=C1)C(=O)OCCCCO)C(=O)OCCO");
}

#[test]
fn delta2_pyrroline_double_bond_at_c2() {
    same("Methyl 1-(3,5-dichlorophenyl)-2-methyl-5-oxo-2-pyrroline-3-carboxylate", "CC1=C(CC(=O)N1C2=CC(=CC(=C2)Cl)Cl)C(=O)OC");
    same("methyl 2-pyrroline-3-carboxylate", "COC(=O)C1=CNCC1");
}

#[test]
fn all_caps_names() {
    same("ETHANE", "CC");
    same("BENZENE", "c1ccccc1");
    same("CYCLOHEXENE", "C1=CCCCC1");
    same("ETHANE, 1,2-DICHLORO-", "ClCCCl");
    same("NAPHTHO(2,1-b)FURAN, 1-BUTYL-2-NITRO-", "CCCCc1c([N+](=O)[O-])oc2ccc3ccccc3c12");
    same("INDOLE, 3-METHYL-2-(p-(2-(1-PYRROLIDINYL)ETHOXY)PHENYL)-", "Cc1c(-c2ccc(OCCN3CCCC3)cc2)[nH]c2ccccc12");
}

#[test]
fn cas_paren_fusion_prefix_and_hetero_locants() {
    same("(1)Benzothieno(2,3-d)pyrimidine", "c1ncc2c(n1)sc1ccccc12");
    same("(1)Benzothiopyrano(3,4-d)imidazol-4(1H)-one, 1-butyl-", "CCCCn1cnc2c1-c1ccccc1SC2=O");
    same("1H-(1,2,4)-Triazole, 1-methyl-", "Cn1cncn1");
}

#[test]
fn naphthamidines_and_primed_dipyridyl() {
    same("1-Naphthamidine, N-p-tolyl-", "Cc1ccc(NC(=N)c2cccc3ccccc23)cc1");
    same("4,4'-dipyridyl", "c1cc(-c2ccncc2)ccn1");
    same("2,2'-Dipyridyl N,N'-dioxide", "[O-][n+]1ccccc1-c1cccc[n+]1[O-]");
}

#[test]
fn cas_bis_before_parent_after_bracket() {
    same("2,2'-(Sulphonylbis(4,1-phenyleneoxy))bisethanol", "OCCOc1ccc(S(=O)(=O)c2ccc(OCCO)cc2)cc1");
    same("4,4'-(propane-2,2-diyl)bisphenol", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1");
}

#[test]
fn linker_di_locant_parents_and_xylenols() {
    same("4,4'-Methylenedi-o-cresol", "Cc1cc(Cc2ccc(O)c(C)c2)ccc1O");
    same("2,6-xylenol", "Cc1cccc(C)c1O");
    same("3,5-Xylenol, 4-chloro-, acetate", "CC1=CC(=CC(=C1Cl)C)OC(=O)C");
}

#[test]
fn leftover_racemic_dl_tags() {
    same("Butyric acid, 2-hydrazino-3-methyl-, DL-", "CC(C)C(NN)C(=O)O");
    same("2-Piperidinecarboxylic acid, 1-nitro-, DL-", "O=C(O)C1CCCCN1[N+](=O)[O-]");
}

#[test]
fn greek_locants_on_amino_acids_and_n_oxalyl() {
    same("beta-(3-Pyridyl)alanine", "NC(Cc1cccnc1)C(=O)O");
    same("alpha-methylphenylalanine", "CC(N)(Cc1ccccc1)C(=O)O");
    same("Fmoc-alpha-methyl-D-phenylalanine", "C[C@@](CC1=CC=CC=C1)(C(=O)O)NC(=O)OCC2C3=CC=CC=C3C4=CC=CC=C24");
    same("acetylphenylalanine", "CC(=O)NC(Cc1ccccc1)C(=O)O");
    same("L-ethionine", "CCSCC[C@H](N)C(=O)O");
    same("N-Oxalylglycine", "OC(=O)CNC(=O)C(=O)O");
}

#[test]
fn acrylamido_and_cinnamamido_prefixes() {
    same("2-acrylamidobenzoic acid", "C=CC(=O)Nc1ccccc1C(=O)O");
    same("(E)-methyl 2-(3-phenylacrylamido)benzoate", "COC(=O)c1ccccc1NC(=O)/C=C/c1ccccc1");
    same("2-methacrylamidobenzoic acid", "C=C(C)C(=O)Nc1ccccc1C(=O)O");
    same("4-(p-Methoxycinnamamido)benzoic acid", "COc1ccc(C=CC(=O)Nc2ccc(C(=O)O)cc2)cc1");
}

#[test]
fn trailing_salt_note() {
    same("2-aminoethanol ethanedioate (salt)", "NCCO.O=C(O)C(=O)O");
}

#[test]
fn n_alpha_locants() {
    same("Nalpha-acetyl-N-[(4-tert-butylphenyl)methyl]tryptophanamide", "CC(=O)NC(Cc1c[nH]c2ccccc12)C(=O)NCc1ccc(C(C)(C)C)cc1");
    same("Nalpha-benzoyltyrosine", "O=C(NC(Cc1ccc(O)cc1)C(=O)O)c1ccccc1");
}

#[test]
fn n_epsilon_and_hyphenated_n_alpha() {
    same("N-epsilon-acetyl-L-lysine", "CC(=O)NCCCC[C@H](N)C(=O)O");
    same("N(alpha)-acetyl-L-lysine", "CC(=O)N[C@@H](CCCCN)C(=O)O");
    same("Ndelta-acetylornithine", "CC(=O)NCCCC(N)C(=O)O");
}

#[test]
fn numbered_n_locant_ring_yl() {
    same("N~2~-methyl-N~2~-4-piperidinylglycinamide", "CN(CC(N)=O)C1CCNCC1");
    same("N2-1-naphthylglycinamide", "NC(=O)CNc1cccc2ccccc12");
}

#[test]
fn chemdiv_benzo_azolines_and_paren_ylidene() {
    same("2-(1,3-dioxobenzo[c]azolin-2-yl)acetic acid", "OC(=O)CN1C(=O)c2ccccc2C1=O");
    same("2-(4-Chloro-3-nitrophenyl)benzo[c]azoline-1,3-dione", "O=C1c2ccccc2C(=O)N1c1ccc(Cl)c([N+](=O)[O-])c1");
    same("5-(5-methyl-2-oxo(1H-benzo[d]azolin-3-ylidene))-3-benzyl-1,3-thiazolidine-2,4-dione", "Cc1ccc2c(c1)C(=C1SC(=O)N(Cc3ccccc3)C1=O)C(=O)N2");
}

#[test]
fn line_wrap_space_at_column_78() {
    same("(3-chlorophenyl)-N-[(1-ethyl-2-oxobenzo[d]azolidin-3-ylidene)azamethyl]carboxa mide", "CCN1C(=O)C(=NNC(=O)c2cccc(Cl)c2)c2ccccc21");
}

#[test]
fn thirty_residue_peptide_within_depth_limit() {
    assert!(name2struct::parse("H-His-Ser-Asp-Ala-Val-Phe-Thr-Asp-Asn-Tyr-Thr-Arg-Leu-Arg-Lys-Gln-Met-Ala-Ala-Lys-Lys-Tyr-Leu-Asn-Ser-Ile-Met-Asn-Lys-Arg-OH").is_ok());
}

#[test]
fn fatty_acid_amides() {
    same("N-(2-Aminoethyl)stearamide", "CCCCCCCCCCCCCCCCCC(=O)NCCN");
    same("N-(2-hydroxyethyl)oleamide", "CCCCCCCC/C=C\\CCCCCCCC(=O)NCCO");
    same("Lauramidopropyl Dimethylamine", "CCCCCCCCCCCC(=O)NCCCN(C)C");
    same("Stearamidopropyl Betaine", "CCCCCCCCCCCCCCCCCC(=O)NCCC[N+](C)(C)CC(=O)[O-]");
    same("Oleamidopropylamine oxide", "CCCCCCCC/C=C\\CCCCCCCC(=O)NCCC[N+](C)(C)[O-]");
    same("Benzoic acid, 3-lauramido-2,4,6-triiodo-", "CCCCCCCCCCCC(=O)Nc1c(I)cc(I)c(C(=O)O)c1I");
}

#[test]
fn alkylenebis_amides_link_nitrogens() {
    same("Methylenebisacrylamide", "C=CC(=O)NCNC(=O)C=C");
    same("Ethylenebis(stearamide)", "CCCCCCCCCCCCCCCCCC(=O)NCCNC(=O)CCCCCCCCCCCCCCCCC");
}

#[test]
fn cas_substituted_hydrazides() {
    same("Benzoic acid, 2-benzoylhydrazide", "O=C(NNC(=O)c1ccccc1)c1ccccc1");
    same("Acetic acid, 1-methylhydrazide", "CC(=O)N(C)N");
    same("Benzoic acid, 4-chloro-, 2-(1-methylethyl)hydrazide", "CC(C)NNC(=O)c1ccc(Cl)cc1");
    same("Acetic acid, 1-methyl-2-phenylhydrazide", "CC(=O)N(C)Nc1ccccc1");
}

#[test]
fn cas_ci_tags_and_acid_comma() {
    same("Adenosine, 3',5'-dibenzoate (9CI)", "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COC(=O)c2ccccc2)[C@@H](OC(=O)c2ccccc2)[C@H]1O");
    same("Acetic acid,phenyl-, ethyl ester (6CI,7CI)", "CCOC(=O)Cc1ccccc1");
}

#[test]
fn locant_then_parenthesized_descriptor() {
    same("2-(S)-amino-3-phenylpropanoic acid", "N[C@@H](Cc1ccccc1)C(=O)O");
    same("N-(2-oxopyrrolidin-3-(S)-yl)acetamide", "CC(=O)N[C@H]1CCNC1=O");
    same("7-[3-(R)-(1-aminocyclopropyl)pyrrolidin-1-yl]quinoline", "NC1(CC1)[C@@H]1CCN(C1)c1ccc2cccnc2c1");
    same("1-[2-(S)-fluoro-1-(R)-cyclopropyl]piperidine", "F[C@H]1C[C@H]1N1CCCCC1");
}

#[test]
fn ugi_formamido_ring_on_c1() {
    same("N-Cyclohexyl-2-[N-(2-methylphenyl)-1-1,2,3-thiadiazol-4-ylformamido]-2-phenylacetamide", "Cc1ccccc1N(C(C(=O)NC1CCCCC1)c1ccccc1)C(=O)c1csnn1");
}

#[test]
fn chemdiv_lone_hydro_in_compound_substituents() {
    same("2-(4-oxo-3-hydroquinazolin-2-ylmethyl)acetamide", "NC(=O)CCc1nc2ccccc2c(=O)[nH]1");
    same("N-(3-hydroxyphenyl)-2-(4-oxo(3-hydropyrimidin-2-ylthio))acetamide", "O=C(CSc1nccc(=O)[nH]1)Nc1cccc(O)c1");
}

#[test]
fn chembridge_carboxamides_glycoside_hyphen_and_n_paren_list() {
    same("(4-heptylphenyl)-N-prop-2-enylcarboxamide", "C=CCNC(=O)c1ccc(CCCCCCC)cc1");
    same("N-(3,4-dimethylphenyl){2-[(4-nitrophenyl)carbonylamino]phenyl}carboxamide", "Cc1ccc(NC(=O)c2ccccc2NC(=O)c2ccc([N+](=O)[O-])cc2)cc1C");
    same("4-chlorophenyl-beta-D-galactopyranoside", "OC[C@H]1O[C@@H](Oc2ccc(Cl)cc2)[C@H](O)[C@@H](O)[C@H]1O");
    same("2,6-dimethyl-N(3),N(5)-diphenyl-1,4-dihydro-3,5-pyridinedicarboxamide", "CC1=C(C(=O)Nc2ccccc2)CC(C(=O)Nc2ccccc2)=C(C)N1");
}

#[test]
fn terpenyl_ester_groups() {
    same("Linalyl acetate", "CC(=O)OC(C)(C=C)CCC=C(C)C");
    same("Citronellyl formate", "O=COCCC(C)CCC=C(C)C");
    same("alpha-Terpinyl acetate", "CC(=O)OC(C)(C)C1CCC(C)=CC1");
    same("l-Menthyl acetate", "CC(=O)O[C@@H]1C[C@H](C)CC[C@H]1C(C)C");
    same("Fenchyl acetate", "CC(=O)OC1C(C)(C)C2CCC1(C)C2");
}

#[test]
fn fragrance_acid_trivial_names() {
    same("ethyl senecioate", "CCOC(=O)C=C(C)C");
    same("methyl isocaproate", "COC(=O)CCC(C)C");
    same("ethyl pelargonate", "CCCCCCCCC(=O)OCC");
    same("ethyl isocrotonate", "CCOC(=O)/C=C\\C");
}

#[test]
fn tilde_isotope_superscripts() {
    same("(~2~H_5_)Acetamide", "[2H]C([2H])([2H])C(=O)N([2H])[2H]");
    same("Chloro(~2~H_2_)methane", "[2H]C([2H])Cl");
    same("2,4,6-Trichloro(~13~C_3_)-1,3,5-triazine", "Cl[13C]1=N[13C](Cl)=N[13C](Cl)=N1");
    same("(1-(~2~H_3_)Methyl-5-nitro-1H-imidazol-2-yl)methanol", "[2H]C([2H])([2H])n1c(CO)ncc1[N+](=O)[O-]");
}

#[test]
fn hydrogen_isotope_before_suffix_is_on_the_suffix() {
    same("butane-1,4-(2H2)diol", "[2H]OCCCCO[2H]");
    same("butan-1-(2H2)amine", "CCCCN([2H])[2H]");
    same("[1,1'-Biphenyl]-2,2'-(~2~H_2_)diol", "[2H]Oc1ccccc1-c1ccccc1O[2H]");
}

#[test]
fn hydrogen_halides_and_phenacylidene() {
    same("hydrogen chloride", "Cl");
    same("Hydrogen bromide", "Br");
    same("2-phenacylidene-1,3-thiazolidin-4-one", "O=C1CSC(=CC(=O)c2ccccc2)N1");
}

#[test]
fn unlocanted_naphthoquinone_and_angelate() {
    same("2-chloronaphthoquinone", "ClC1=CC(=O)c2ccccc2C1=O");
    same("2-(1-Piperidinyl)-3-(propylamino)naphthoquinone", "CCCNC1=C(N2CCCCC2)C(=O)c2ccccc2C1=O");
    same("Sodium beta-naphthoquinone-4-sulfonate", "[Na+].O=C1C=C(S(=O)(=O)[O-])c2ccccc2C1=O");
    same("5-Nitroacenaphthoquinone", "O=C1C(=O)c2c3c1cccc3c([N+](=O)[O-])cc2");
    same("ethyl angelate", "CCOC(=O)/C(C)=C\\C");
}

#[test]
fn peptoid_n_substituted_residues_and_alkylamide_ends() {
    same("Bes-N(Ph(4-Br))Gly-N(Bn(3-Me))Phe-NHtBu", "CC1=CC(=CC=C1)CN([C@@H](CC2=CC=CC=C2)C(=O)NC(C)(C)C)C(=O)CN(C3=CC=C(C=C3)Br)S(=O)(=O)C4=CC=CC=C4");
    same("Ph(2,6-diMe)-N(Mes)Gly-DL-N(EtPh)Abu-NHiBu", "CCC(C(=O)NCC(C)C)N(CCC1=CC=CC=C1)C(=O)CN(C2=C(C=CC=C2C)C)S(=O)(=O)C");
    same("Bes(4-Cl)-Sar-N(EtPh)Abu-NHcHex", "CC[C@@H](C(=O)NC1CCCCC1)N(CCC2=CC=CC=C2)C(=O)CN(C)S(=O)(=O)C3=CC=C(C=C3)Cl");
    // 窒素の置換基の環の塩素は 3 位の重原子ではない (D-Ala は R のまま)
    same("Bes-N(Ph(2-OMe))Gly-D-N(Bn(3,4-diCl))Ala-NHiPr", "C[C@H](C(=O)NC(C)C)N(CC1=CC(=C(C=C1)Cl)Cl)C(=O)CN(C2=CC=CC=C2OC)S(=O)(=O)C3=CC=CC=C3");
}

#[test]
fn peptoid_phg_ring_substituents_and_deamino_caps() {
    same("deamino-Phg(3,5-diMe)-N(Bn(2,4-diCl))Phe-NHcHex", "Cc1cc(C)cc(CC(=O)N(Cc2ccc(Cl)cc2Cl)[C@@H](Cc2ccccc2)C(=O)NC2CCCCC2)c1");
    same("deamino-Phe(4-tBu)-D-N(Mob)Abu-NHiBu", "CC[C@H](C(=O)NCC(C)C)N(CC1=CC=C(C=C1)OC)C(=O)CCC2=CC=C(C=C2)C(C)(C)C");
    same("Boc-DL-Leu-DL-N(Bu)Phg(2-OH,3-Me)-NHcHex", "CCCCN(C(=O)C(CC(C)C)NC(=O)OC(C)(C)C)C(C(=O)NC1CCCCC1)c1cccc(C)c1O");
}

#[test]
fn c_terminal_glu_asp_amide_is_alpha_amide() {
    same("H-Ala-Asp-NH2", "C[C@H](N)C(=O)N[C@@H](CC(=O)O)C(N)=O");
    same("Ac-Glu-NH2", "CC(=O)N[C@@H](CCC(=O)O)C(N)=O");
}

#[test]
fn peptide_word_caps() {
    same("naphth-2-ylsulfonyl-Sar-N(Bn(2-Cl))Phe-NHcHex", "O=C(NC1CCCCC1)[C@H](Cc1ccccc1)N(Cc1ccccc1Cl)C(=O)CN(C)S(=O)(=O)c1ccc2ccccc2c1");
    same("fur-2-oyl-D-Val-N(Et)Gly-NHiPr", "CCN(CC(=O)NC(C)C)C(=O)[C@H](NC(=O)c1ccco1)C(C)C");
    same("Bz(2-OH)-Gly-Gly-OH", "OC(=O)CNC(=O)CNC(=O)c1ccccc1O");
}

#[test]
fn substituted_anion_word_is_not_multiplied() {
    same("ethyl trichloroacetylcarbamate", "CCOC(=O)NC(=O)C(Cl)(Cl)Cl");
    same("Diphenylacetyl-carbamic acid cyclohexyl ester", "O=C(NC(=O)OC1CCCCC1)C(c1ccccc1)c1ccccc1");
    same("calcium dichloroacetate", "[Ca+2].[O-]C(=O)C(Cl)Cl.[O-]C(=O)C(Cl)Cl");
    same("2,3-Dihydroxypropyl-31-hydroxyhentriacontanoate", "OCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)OCC(O)CO");
}

#[test]
fn alkene_oxides_are_epoxides() {
    same("styrene oxide", "C1OC1c1ccccc1");
    same("cyclohexene oxide", "C1CCC2OC2C1");
    same("propylene oxide", "CC1CO1");
    same("Isobutylene oxide", "CC1(C)CO1");
    same("2-Cyanoethylene oxide", "N#CC1CO1");
    same("2H-selenopyran-2-one", "O=C1C=CC=C[Se]1");
    // (ヘテロ原子があればその N-オキシド)
    same("pyridine oxide", "[O-][n+]1ccccc1");
    same("benzonitrile oxide", "[O-][N+]#Cc1ccccc1");
}

#[test]
fn racemic_sign_before_stereo_prefix_and_hyphenated_tbs() {
    same("(+/-)-(1R,2R,3S)-3-(benzyloxy)cyclohexane-1,2-diamine", "[C@@H]1([C@H]([C@H](CCC1)OCC1=CC=CC=C1)N)N");
    same("(+/-)-(E)-2-(phenylmethylene)cyclohexylamine", "NC1CCCC/C1=C\\c1ccccc1");
    same("tert-butyl-dimethylsilyloxy-benzene", "CC(C)(C)[Si](C)(C)Oc1ccccc1");
    same("(tert-butyl-dimethylsilanyloxy)acetaldehyde", "CC(C)(C)[Si](C)(C)OCC=O");
}

#[test]
fn formazan_parent() {
    // H2N-N=CH-N=NH, 1 は NH の端
    same("1,5-Diphenylformazan", "c1ccc(NN=CN=Nc2ccccc2)cc1");
    same("3-Chloro-1,5-diphenylformazan", "ClC(=NNc1ccccc1)N=Nc1ccccc1");
}

#[test]
fn star_superscript_locants_and_n_carbamoylmethyl() {
    same("N*2*-(2,6-Dimethyl-phenyl)-6,6-dimethyl-1,6-dihydro-[1,3,5]triazine-2,4-diamine", "CC1=CC=CC(C)=C1NC1=NC(C)(C)NC(N)=N1");
    same("N*1*,N*1*-dimethyl-benzene-1,4-diamine", "CN(C)c1ccc(N)cc1");
    same("p-Chlorophenylpropiolyl chloride", "ClC(=O)C#Cc1ccc(Cl)cc1");
    // (N のロカントは入れ子全体のもの: N-[(propylcarbamoyl)methyl]。OPSIN と同じ)
    same("2-Mercapto-N-propylcarbamoylmethyl-benzamide", "CCCNC(=O)CNC(=O)c1ccccc1S");
    same("N-ethylcarbamoylmethylbenzamide", "CCNC(=O)CNC(=O)c1ccccc1");
}

#[test]
fn multiplied_prefix_nests_into_n_and_p_carriers() {
    // (OPSIN と同じ: di の 2 つは amino / phosphoryl の空きに入る)
    same("dimethylaminomethylbenzene", "CN(C)Cc1ccccc1");
    same("diethylaminomethylphenol", "CCN(CC)Cc1ccccc1O");
    same("dimethylaminomethylpyridine", "CN(C)Cc1ccccn1");
    same("diethoxyphosphorylmethylbenzene", "CCOP(=O)(Cc1ccccc1)OCC");
    same("diethylphosphinothioylmethyl-diethyl-sulfanylidene-lambda5-phosphane", "CCP(=S)(CC)CP(=S)(CC)CC");
    same("trimethylpropoxysilane", "CCCO[Si](C)(C)C");
}

#[test]
fn bracketed_ring_locant_substituents_braces_and_cas_commas() {
    // `4-[1,2,4]triazol-1-yl` は 4-(1,2,4-triazol-1-yl) (`4-1,2,4-...` や tri(azolyl) にしない)
    same("4-[1,2,4]triazol-1-yl-phenol", "Oc1ccc(cc1)-n1cncn1");
    same("[1,2,3]triazol-1-ylbenzene", "c1ccc(cc1)-n1ccnn1");
    same("4-1H-[1,2,4]triazol-3-yl-phenol", "Oc1ccc(cc1)-c1nc[nH]n1");
    same("2-[1,2,4]triazol-1-yl-ethanol", "OCCn1cncn1");
    // PubChem の `{N}`, `1{H}` (イタリックの括弧)
    same("{N}-(2-aminoethyl)-4-[(cyclopropylcarbonyl)amino]benzamide", "NCCNC(=O)c1ccc(NC(=O)C2CC2)cc1");
    same("5-methyl-1{H}-pyrazole", "Cc1ccn[nH]1");
    // CAS の見出しの後のカンマに空白がない (見出しの先頭にロカント)
    same("1h-Indole,5-(3,4-dichlorophenyl)-", "Clc1ccc(cc1Cl)-c1ccc2[nH]ccc2c1");
    same("1,1'-Biphenyl,4,4'-diisocyanato-", "O=C=Nc1ccc(cc1)-c1ccc(N=C=O)cc1");
    same("2h-Indol-2-one,1,3-dihydro-1-methyl-3-(phenylthio)-", "CN1C(=O)C(Sc2ccccc2)c2ccccc12");
}

#[test]
fn cas_heading_comma_without_space_suffix_and_stereo() {
    same("Cyclohexanol,(1R,2S)-2-methyl-", "C[C@H]1CCCC[C@H]1O");
    same("Oxacyclododec-3-en-2-one,5,6-dihydroxy-12-methyl-,(3E,5R,6S,12R)-", "O1C(/C=C/[C@H]([C@H](CCCCC[C@H]1C)O)O)=O");
    same("9H-fluoren-2-amine,n,9-bis[[4-(dimethylamino)phenyl]methylene]-", "CN(C)c1ccc(C=Nc2ccc3c(c2)C(=Cc2ccc(N(C)C)cc2)c2ccccc23)cc1");
}

#[test]
fn uppercase_ortho_meta_para_and_piperonylidene() {
    same("1,4-Bis(P-tolyl)-1,3-butadiene", "Cc1ccc(cc1)C=CC=Cc1ccc(C)cc1");
    same("M-cresol", "Cc1cccc(O)c1");
    same("N-(O-tolyl)acetamide", "CC(=O)Nc1ccccc1C");
    same("P-Toluenesulfonic acid", "Cc1ccc(cc1)S(O)(=O)=O");
    // (O- は元素のロカントのまま、P- は P を含む名前では元素のロカント)
    same("O-methylhydroxylamine", "CON");
    same("N-Piperonylidene-M-toluidine", "Cc1cccc(c1)N=Cc1ccc2OCOc2c1");
}

#[test]
fn lipid_maps_shorthand_cl_and_spatial_sn() {
    // (PubChem の LIPID MAPS の構造: sn-2 は `sn1-C[C@H](C-sn3)O-sn2`、TG は逆の向き)
    same("PC(18:0/18:2(9Z,12Z))", "CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCC/C=C\\C/C=C\\CCCCC");
    same("PE(22:0/16:1(9Z))", "CCCCCCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCC");
    same("PA(22:0/15:0)", "CCCCCCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)O)OC(=O)CCCCCCCCCCCCCC");
    same("PS(6:0/6:0)", "CCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](C(=O)O)N)OC(=O)CCCCC");
    same("PG(16:0/16:0)", "CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@H](CO)O)OC(=O)CCCCCCCCCCCCCCC");
    same("MG(15:0/0:0/0:0)", "CCCCCCCCCCCCCCC(=O)OC[C@H](CO)O");
    same("DG(20:3(5Z,8Z,11Z)/18:2(9Z,12Z)/0:0)", "CCCCCCCC/C=C\\C/C=C\\C/C=C\\CCCC(=O)OC[C@H](CO)OC(=O)CCCCCCC/C=C\\C/C=C\\CCCCC");
    same("TG(14:0/18:1(9Z)/18:4(6Z,9Z,12Z,15Z))", "CCCCCCCCCCCCCC(=O)OC[C@@H](COC(=O)CCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CC)OC(=O)CCCCCCC/C=C\\CCCCCCCC");
    same("PE(18:3(9Z,12Z,15Z)/P-18:1(11Z))", "CCCCCC/C=C\\CCCCCCCC/C=C\\O[C@H](COC(=O)CCCCCCC/C=C\\C/C=C\\C/C=C\\CC)COP(=O)(O)OCCN");
    same("CL(18:0/20:4(5Z,8Z,11Z,14Z)/20:4(5Z,8Z,11Z,14Z)/16:1(9Z))", "CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](COP(=O)(O)OC[C@@H](COC(=O)CCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCCC)OC(=O)CCCCCCC/C=C\\CCCCCC)O)OC(=O)CCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCCC");
}

#[test]
fn lipid_maps_oxidized_chains() {
    // 鎖の修飾 `-OH(5S)`, `-2OH(5,6)`, `+=O(15)`, `-O(16,17)` (エポキシ)
    same("PE(20:4(6E,8Z,11Z,14Z)-OH(5S)/16:0)", "CCCCCCCCCCCCCCCC(=O)O[C@H](COC(=O)CCC[C@@H](/C=C/C=C\\C/C=C\\C/C=C\\CCCCC)O)COP(=O)(O)OCCN");
    same("PE(18:3(9Z,12Z,15Z)/20:3(8Z,11Z,14Z)-2OH(5,6))", "CCCCC/C=C\\C/C=C\\C/C=C\\CC(C(CCCC(=O)O[C@H](COC(=O)CCCCCCC/C=C\\C/C=C\\C/C=C\\CC)COP(=O)(O)OCCN)O)O");
    same("PE(14:1(9Z)/20:4(5Z,8Z,11Z,13E)+=O(15))", "CCCCCC(=O)/C=C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O[C@H](COC(=O)CCCCCCC/C=C\\CCCC)COP(=O)(O)OCCN");
    // エイコサノイドのアシル (`Pge2` のような大小文字も)
    same("MG(Pge2/0:0/0:0)", "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@@H]1C/C=C\\CCCC(=O)OC[C@H](CO)O)O)O");
    same("PA(a-13:0/PGD1)", "CCCCC[C@@H](/C=C/[C@@H]1[C@H]([C@H](CC1=O)O)CCCCCCC(=O)O[C@H](COC(=O)CCCCCCCCC(C)CC)COP(=O)(O)O)O");
    same("PE(14:0/Txb2)", "CCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCC/C=C\\C[C@H]1[C@H](CC(O[C@@H]1/C=C/[C@H](CCCCC)O)O)O");
    same("PGP(a-13:0/a-13:0)", "CCC(C)CCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@H](COP(=O)(O)O)O)OC(=O)CCCCCCCCC(C)CC");
    same("PE(22:5(4Z,7Z,10Z,13Z,19Z)-O(16,17)/18:1(11Z))", "CCCCCC/C=C\\CCCCCCCCCC(=O)O[C@H](COC(=O)CC/C=C\\C/C=C\\C/C=C\\C/C=C\\CC1C(O1)C/C=C\\CC)COP(=O)(O)OCCN");
}

#[test]
fn lipid_maps_sphingolipid_shorthand() {
    // 塩基 d (2S,3R; 位置のない d18:1 は 4E, d18:2 は 4E,14Z), t (2S,3S,4R), m (1-デオキシ)。頭部 SM / CerP / GlcCer
    same("SM(d18:1/20:0)", "CCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](COP(=O)([O-])OCC[N+](C)(C)C)[C@@H](/C=C/CCCCCCCCCCCCC)O");
    same("Cer(m18:1(4E)/26:1(17Z))", "CCCCCCCCCCCCC/C=C/[C@H]([C@H](C)NC(=O)CCCCCCCCCCCCCCC/C=C\\CCCCCCCC)O");
    same("Cer(d18:2/18:0(2OH))", "CCCCCCCCCCCCCCCCC(C(=O)N[C@@H](CO)[C@@H](/C=C/CCCCCCCC/C=C\\CCC)O)O");
    same("GlcCer(d18:1/22:0)", "CCCCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O)[C@@H](/C=C/CCCCCCCCCCCCC)O");
    same("Cer(t17:0/22:0(2OH))", "CCCCCCCCCCCCCCCCCCCCC(C(=O)N[C@@H](CO)[C@@H]([C@@H](CCCCCCCCCCCCC)O)O)O");
    same("CerP(d18:1/18:0)", "CCCCCCCCCCCCCCCCCC(=O)N[C@@H](COP(=O)(O)O)[C@@H](/C=C/CCCCCCCCCCCCC)O");
}

#[test]
fn lowercase_indicated_hydrogen_after_letter_locant() {
    // `3ah-`, `5ah-`, `6bh-` (縮合位置のロカントの後ろの小文字の指示水素)
    same("3,4-Dimethoxy-6,7,8,9,10,10a-hexahydro-5ah-benzo[b]cyclohepta[d]furan", "COC1=C(C2=C(C=C1)C3CCCCCC3O2)OC");
    same("7,7a-Dihydro-6bh-cyclopropa[a]acenaphthylene-7-carboxylic acid", "C1=CC2=C3C(=C1)C4C(C4C(=O)O)C3=CC=C2");
}

#[test]
fn dehyphenated_fusion_descriptor_before_another_bracket() {
    // ハイフンの抜けた名前の `(43e)(124)triazolo`, `(21B)(134)thiadiazol` (縮合記述子の後にすぐ `(`), `(1)benzothieno`
    same("7(4fluorophenyl)3phenyl7Hpyrazolo(43e)(124)triazolo(43c)pyrimidine", "C1=CC=C(C=C1)C2=NN=C3N2C=NC4=C3C=NN4C5=CC=C(C=C5)F");
    same("4(2(4Pyridin2ylpiperazin1YL)imidazo(21B)(134)thiadiazol6YL)phenol", "C1CN(CCN1C2=CC=CC=N2)C3=NN4C=C(N=C4S3)C5=CC=C(C=C5)O");
    same(
        "11Methyl2(pyridin3yl)891011tetrahydro(1)benzothieno(32e)(124)triazolo(15c)pyrimidine",
        "N1=CN2C(C3=C1SC=1CCCC(C31)C)=NC(=N2)C=1C=NC=CC1",
    );
}

#[test]
fn dehyphenated_primed_and_multi_letter_fusion_descriptors() {
    // `(4545)thieno` = [4',5':4,5], `cyclopenta(45)pyrido(3245)` = [4',5']...[3',2':4,5], `(432cd)`, `(12a23d)`
    same("8(Ethylthio)5methyl1234tetrahydropyrimido(4545)thieno(23c)isoquinoline", "CCSC1=NC=NC2=C1SC3=NC(=C4CCCCC4=C23)C");
    same(
        "ethyl4(4isopropyl23dihydro1Hcyclopenta(45)pyrido(3245)furo(32d)pyrimidin7yl)piperazine1carboxylate",
        "CCOC(=O)N1CCN(CC1)C2=NC=NC3=C2OC4=C3C5=C(CCC5)C(=N4)C(C)C",
    );
    same(
        "9Bromo2((4methylphenyl)sulfonyl)4nitro12dihydro(1)benzoxepino(432cd)indole",
        "CC1=CC=C(C=C1)S(=O)(=O)N2CC3=CC4=C(C=CC(=C4)Br)OC5=CC(=CC2=C35)[N+](=O)[O-]",
    );
    same(
        "1butyl2imino5oxoN(1phenylethyl)15dihydro2Hdipyrido(12a23d)pyrimidine3carboxamide",
        "CCCCN1C2=C(C=C(C1=N)C(=O)NC(C)C3=CC=CC=C3)C(=O)N4C=CC=CC4=N2",
    );
}

#[test]
fn dehyphenated_three_level_fusion_primes() {
    // `pyrano(4345)pyrido(3245)furo(32d)` = pyrano[4'',3'':4',5']pyrido[3',2':4,5]furo[3,2-d]
    same(
        "225trimethyl8(piperazin1yl)14dihydro2Hpyrano(4345)pyrido(3245)furo(32d)pyrimidine",
        "N1=CN=C2C(=C1N1CCNCC1)OC1=C2C2=C(C(=N1)C)COC(C2)(C)C",
    );
}

#[test]
fn dehyphenated_amino_acid_config_benzo_locants_and_nn() {
    // `)Lcysteine` = -L-cysteine (先頭の `S(` も), `31benzoxazin` (降順のベンゾ複素環), `)nnbis` / `)nndiethyl`
    same("S(2chloro5methoxybenzyl)Lcysteine", "COC1=CC(=C(C=C1)Cl)CSC[C@@H](C(=O)O)N");
    same("68Dichloro2phenyl31benzoxazin4one", "C1=CC=C(C=C1)C2=NC3=C(C=C(C=C3Cl)Cl)C(=O)O2");
    same("N(15Dimethyl3oxo2phenylpyrazol4YL)nnbis(2hydroxyethyl)butanediamide", "CC1=C(C(=O)N(N1C)C2=CC=CC=C2)NC(=O)CCC(=O)N(CCO)CCO");
    same(
        "4(5Bromo23dimethoxyphenyl)nndiethyl6methyl2sulfanylidene34dihydro1hpyrimidine5carboxamide",
        "CCN(CC)C(=O)C1=C(NC(=S)NC1C2=C(C(=CC(=C2)Br)OC)OC)C",
    );
}

#[test]
fn dehyphenated_bis_primes_added_hydrogen_and_yl_bracket() {
    // `44(...)bis(` = 4,4'-, `NN(...)bis(` = N,N'-, `13(2H)dione` = 1,3(2H)-dione, `(671def)`, `yl(135)triazin`, `Nphenethyl`
    same("44(propane11diyl)bis(15dimethyl2phenyl1Hpyrazol3(2H)one)", "CCC(C1=C(N(N(C1=O)C2=CC=CC=C2)C)C)C3=C(N(N(C3=O)C4=CC=CC=C4)C)C");
    same("2(3chlorophenyl)67dihydro1Hindeno(671def)isoquinoline13(2H)dione", "C1CC2=CC=C3C4=C(C=CC1=C24)C(=O)N(C3=O)C5=CC(=CC=C5)Cl");
    same("NN(methanediylbis(2methoxybenzene41diyl))bis(2chloroacetamide)", "COC1=C(C=CC(=C1)CC2=CC(=C(C=C2)NC(=O)CCl)OC)NC(=O)CCl");
    same("Nphenethyl2(4pyrrolidin1ylsulfonylphenoxy)acetamide", "C1CCN(C1)S(=O)(=O)C2=CC=C(C=C2)OCC(=O)NCCC3=CC=CC=C3");
    same("(4Chloro6morpholin4YL(135)triazin2YL)ptolylamine", "CC1=CC=C(C=C1)NC2=NC(=NC(=N2)Cl)N3CCOCC3");
}

#[test]
fn dehyphenated_von_baeyer_superscripts_and_multiple_added_hydrogen() {
    // `(6650~27~0~914~0~1519~)` = [6.6.5.0~2,7~.0~9,14~.0~15,19~], 末尾の `(nonpreferredname)`,
    // `26(3H7H)dione` = 2,6(3H,7H)-dione, `33(3aH)`, `NNethane12diylbis(` = N,N'-ethane-1,2-diylbis(
    same(
        "1Bromo17phenyl17azapentacyclo(6650~27~0~914~0~1519~)nonadeca24691113hexaene1618dione(nonpreferredname)",
        "C1=CC=C(C=C1)N2C(=O)C3C4C5=CC=CC=C5C(C3C2=O)(C6=CC=CC=C46)Br",
    );
    same("8((2chlorobenzyl)thio)7isopentyl13dimethyl1Hpurine26(3H7H)dione", "CC(C)CCN1C2=C(N=C1SCC3=CC=CC=C3Cl)N(C(=O)N(C2=O)C)C");
    same("NNethane12diylbis(3bromo5nitrobenzenecarboximidamide)", "C1=C(C=C(C=C1[N+](=O)[O-])Br)C(=NCCN=C(C2=CC(=CC(=C2)Br)[N+](=O)[O-])N)N");
    same(
        "(1S2S3aR)2(4chlorophenyl)1pivaloyl12dihydropyrrolo(12a)quinoline33(3aH)dicarbonitrile",
        "CC(C)(C)C(=O)[C@@H]1[C@H](C([C@@H]2N1C3=CC=CC=C3C=C2)(C#N)C#N)C4=CC=C(C=C4)Cl",
    );
}

#[test]
fn arsoryl_and_stiboryl_prefixes() {
    // `arsoryl` = -As(=O)< (phosphoryl と同じ 3 価)
    same("1-Chloro-2-dichloroarsorylethene", "C(=C[As](=O)(Cl)Cl)Cl");
    same("4-[Hydroxy(methyl)arsoryl]benzoic acid", "C[As](=O)(C1=CC=C(C=C1)C(=O)O)O");
    same("Bis(triethylsilyloxy)arsoryloxy-triethylsilane", "CC[Si](CC)(CC)O[As](=O)(O[Si](CC)(CC)CC)O[Si](CC)(CC)CC");
}

#[test]
fn lipid_maps_species_level_ceramides() {
    // `Cer 21:0;2O/15:0;(3OH)(FA 19:0)`: 1,3-ジオールの塩基 + 3-(アシルオキシ)アシル。`;3O` の `:1` は 8E。立体なし
    same("Cer 21:0;2O/15:0;(3OH)(FA 19:0)", "CCCCCCCCCCCCCCCCCCC(C(CO)NC(=O)CC(CCCCCCCCCCCC)OC(=O)CCCCCCCCCCCCCCCCCC)O");
    same("Cer 38:1;3O/28:0;(2OH)", "CCCCCCCCCCCCCCCCCCCCCCCCCCCCC/C=C/CCCC(C(C(CO)NC(=O)C(CCCCCCCCCCCCCCCCCCCCCCCCCC)O)O)O");
    same("Cer 18:1;2O/26:0;(2OH)", "CCCCCCCCCCCCCCCCCCCCCCCCC(C(=O)NC(CO)C(/C=C/CCCCCCCCCCCCC)O)O");
}

#[test]
fn benzene_ring_indicated_hydrogen_ignores_saturated_five_ring_substituents() {
    // 指示水素がベンゼン環に当たる `5H-pyrimido[5,4-i][2]benzazepine` は規則の番号のまま。置換基の飽和 5 員環
    // (pyrrolidine, cyclopentyl) を「5 員環の飽和原子」と数えて別の番号付けにしない
    same("N-(8-azabicyclo[3.2.1]octan-3-yl)-4-[[9-chloro-7-(2,6-difluorophenyl)-5H-pyrimido[5,4-i][2]benzazepin-2-yl]amino]-N-methylbenzamide", "CN(C1CC2CCC(C1)N2)C(=O)C3=CC=C(C=C3)NC4=NC=C5CC=C6C(=CC(=NC=C6C5=N4)Cl)C7=C(C=CC=C7F)F");
    same("2-cyclopentyl-5H-pyrimido[5,4-i][2]benzazepine", "C1=2C(=CN=CC=C1)C1=C(CC2)C=NC(=N1)C1CCCC1");
}

#[test]
fn oxamoyl_prefix() {
    // `oxamoyl` (CAS, PubChem) は H2N-CO-CO-
    same("3-[4-(Oxamoylamino)phenyl]hex-4-ynoic acid", "C(CC(C#CC)C1=CC=C(C=C1)NC(=O)C(=O)N)(=O)O");
    same("4-[(Z)-(oxamoylhydrazinylidene)methyl]benzoic acid", r"C1=CC(=CC=C1/C=N\NC(=O)C(=O)N)C(=O)O");
}

#[test]
fn located_carbonyl_derivatives_and_n_semicarbazones() {
    // `3-oxime`, `3-(N-phenylhydrazone)`, `1-(O-(ethoxycarbonyl)oxime)`: ロカントは誘導体にする C=O の炭素
    same("1H-indole-2,3-dione 3-oxime", "N1C(C(C2=CC=CC=C12)=NO)=O");
    same("1H-indole-2,3-dione 3-[N-(4-chlorophenyl)hydrazone]", "N1C(C(C2=CC=CC=C12)=NNC1=CC=C(C=C1)Cl)=O");
    same("1H-isochromene-1,3,4-trione 4-(N-phenylhydrazone)", "C1(OC(C(C2=CC=CC=C12)=NNC1=CC=CC=C1)=O)=O");
    same("1,2-Diphenyl-1,2-ethanedione 1-(O-(ethoxycarbonyl)oxime)", "C(C(=O)C1=CC=CC=C1)(=NOC(=O)OCC)C1=CC=CC=C1");
    // `N-phenylsemicarbazone` (PubChem): N は末端の N4
    same("5-hydroxy-2-adamantanone N-phenylsemicarbazone", "C1C2CC3CC(C2)(CC1C3=NNC(=O)NC4=CC=CC=C4)O");
    same("1-(3-nitrophenyl)-1-ethanone N-(4-methylphenyl)thiosemicarbazone", "CC1=CC=C(C=C1)NC(=S)NN=C(C)C2=CC(=CC=C2)[N+](=O)[O-]");
}

#[test]
fn nucleoside_sugar_thio_replacement() {
    // `5'-thio` (糖の 5'-O を S に) と `5'-S-X`: 5'-deoxy-5'-(X)sulfanyl として読む。CAS の倒置形も
    same("5'-S-Methyl-5'-thioadenosine", "C1=NC(=C2C(=N1)N(C=N2)[C@H]1[C@@H]([C@@H]([C@H](O1)CSC)O)O)N");
    same("5'-thioadenosine", "C1=NC(=C2C(=N1)N(C=N2)[C@H]1[C@@H]([C@@H]([C@H](O1)CS)O)O)N");
    same("Adenosine, 5'-S-methyl-5'-thio-", "C1=NC(=C2C(=N1)N(C=N2)[C@H]1[C@@H]([C@@H]([C@H](O1)CSC)O)O)N");
    same("5'-S-(2-aminoethyl)-N(6)-(4-nitrobenzyl)-5'-thioadenosine", "C1=NC(=C2C(=N1)N(C=N2)[C@H]1[C@@H]([C@@H]([C@H](O1)CSCCN)O)O)NCC1=CC=C(C=C1)[N+](=O)[O-]");
    same("5'-S-1H-indol-3-yl-5'-thio-Adenosine", "C1=NC(=C2C(=N1)N(C=N2)[C@H]1[C@@H]([C@@H]([C@H](O1)CSC1=CNC2=CC=CC=C12)O)O)N");
}

#[test]
fn infix_quinone_locants() {
    // `benzo-1,4-quinone`, `naphtho-1,4-quinone`: ロカントを語幹と quinone の間に書く形
    same("2,6-di-tert-butylbenzo-1,4-quinone", "C1(C(=CC(C=C1C(C)(C)C)=O)C(C)(C)C)=O");
    same("naphtho-1,4-quinone", "C1(C=CC(C2=CC=CC=C12)=O)=O");
    same("2-methylbenzo-1,4-quinone 4-[O-(4-methylbenzoyl)oxime]", "C1(C(=CC(C=C1)=NOC(C1=CC=C(C=C1)C)=O)C)=O");
}

#[test]
fn o_substituent_separated_from_oxime() {
    // `Hexanal O-methyl oxime`: O-置換基と oxime が空白で分かれた形
    same("Hexanal O-methyl oxime", "CCCCCC=NOC");
    same("3-Hepten-2-one O-methyl oxime", "CCCC=CC(=NOC)C");
}

#[test]
fn unbracketed_substituent_stereo_descriptor() {
    // `4-(1E)-1-propen-1-yl-` (CAS): 置換基の立体を括弧なしで前に書いた形は `4-[(1E)-1-propen-1-yl]`
    same("Naphthalene, 1,2,3-trimethyl-4-(1E)-1-propen-1-yl-", r"C1(=C(C(=C(C2=CC=CC=C12)/C=C/C)C)C)C");
    same("2-(1E)-1-Propen-1-ylcyclobutanone", r"C1(C(CC1)/C=C/C)=O");
    same("4(1H)-Quinolinone, 1-methyl-2-(5Z)-5-undecen-1-yl-", r"N1(C(=CC(C2=CC=CC=C12)=O)CCCC/C=C\CCCCC)C");
}

#[test]
fn isatin_trivial_name() {
    // `isatin` / `isatine` = 1H-indole-2,3-dione (`isatinic acid` は別)
    same("5-iodoisatin", "N1C(C(C2=CC(=CC=C12)I)=O)=O");
    same("N-acetyl-5-iodoisatine", "N1(C(C(C2=CC(=CC=C12)I)=O)=O)C(C)=O");
}

#[test]
fn alkane_hydroxamic_acids() {
    // `hexanehydroxamic acid`, `but-2-enehydroxamic acid` → N-hydroxy...amide
    same("6-phenylhexanehydroxamic acid", "C(CCCCCC1=CC=CC=C1)(=O)NO");
    same("but-2-enehydroxamic acid", "C(C=CC)(=O)NO");
}

#[test]
fn ylium_on_indicated_hydrogen_carbon() {
    // `4H-indol-4-ylium`: H- を除く炭素を既定の指示水素 (1H) より先に飽和の候補にする (CH+, OPSIN と同じ)
    same("4H-indol-4-ylium", "N1=CC=C2[CH+]C=CC=C12");
    same("(2H-pyrrol-2-ylium-4-yl)methanol", "C(O)C1=C[CH+]N=C1");
    // 割り当てられなければ sp2 の陽イオンのまま (PubChem)
    same("5-phenyl-2H-1,3-thiazol-2-ylium", "S1[C+]=NC=C1C1=CC=CC=C1");
    same("tert-butyl 3-(2-bromoethyl)-4H-indol-4-ylium-1-carboxylate", "N1(C=C(C2=[C+]C=CC=C12)CCBr)C(=O)OC(C)(C)C");
}

#[test]
fn bracketed_ring_group_methylamine_is_methanamine() {
    // `(3-morpholinophenyl)methylamine` (PubChem の多数, OPSIN) = 1-(3-morpholinophenyl)methanamine
    same("(3-Morpholinophenyl)methylamine", "C1COCCN1C2=CC=CC(=C2)CN");
    same("(1,3-diphenyl-1H-pyrazol-4-yl)methylamine", "C1=CC=C(C=C1)C2=NN(C=C2CN)C3=CC=CC=C3");
    // 鎖の基は N に両方
    same("(3-Aminopropyl)(benzyl)methylamine", "CN(CCCN)CC1=CC=CC=C1");
    same("(3-Chlorobenzo[b]thiophen-2-ylmethyl)methylamine", "CNCC1=C(C2=CC=CC=C2S1)Cl");
}

#[test]
fn trailing_purity_is_ignored() {
    // 試薬の純度 `, 95%`, `,98.00%`, ` 99%` は読み捨てる
    same("6-(2-Chloro-4-methylphenyl)picolinic acid, 95%", "C(C1=CC=CC(=N1)C1=C(C=C(C=C1)C)Cl)(=O)O");
    same("benzoic acid 99%", "C(C1=CC=CC=C1)(=O)O");
}

#[test]
fn trailing_cis_trans_annotation() {
    // NIST の `..., trans` / `..., cis`: 立体の接頭語として読む (CAS の倒置形も)
    same("Cyclopentane, 1-butyl-3-methyl, trans", "CCCC[C@@H]1CC[C@H](C1)C");
    same("2-Hydroxy-cycloheptanecarboxylic acid ethyl ester, trans", "CCOC(=O)[C@@H]1CCCCC[C@H]1O");
}

#[test]
fn trailing_reagent_grade_is_ignored() {
    // Sigma-Aldrich の品目の注記 `, AldrichCPR`, `, >=99%, powder` は読み捨てる
    same("6-(2-Chloro-4-methylphenyl)picolinic acid, AldrichCPR", "C(C1=CC=CC(=N1)C1=C(C=C(C=C1)C)Cl)(=O)O");
    same("benzoic acid, >=99%, powder", "C(C1=CC=CC=C1)(=O)O");
}

#[test]
fn trailing_stereoisomer_note_is_ignored() {
    // CAS の `..., stereoisomer` (倒置形の `-` の後も)
    same("Tricyclo(4.3.1.12,5)undec-3-en-10-ol, stereoisomer", "C1CC2C3CC(C=C3)C(C1)C2O");
    same("1,4-Methanonaphthalen-9-ol, 1,2,3,4-tetrahydro-, stereoisomer", "C12CCC(C3=CC=CC=C13)C2O");
}

#[test]
fn unsaturated_von_baeyer_conjunctive_names() {
    // CAS `Bicyclo[2.2.1]hept-5-ene-2-acetic acid, ethyl ester` (OPSIN も同じ)
    same("bicyclo[2.2.1]hept-5-ene-2-methanol", "C12C(CC(C=C1)C2)CO");
    same("Bicyclo[2.2.1]hept-5-ene-2-acetic acid, ethyl ester", "C12C(CC(C=C1)C2)CC(=O)OCC");
}

#[test]
fn dicarboximide_cyclic_imides() {
    // `-dicarboximide` は環状のイミド。N- の接頭語はイミドの N に (captan)
    same("cyclohexane-1,2-dicarboximide", "C12C(CCCC1)C(=O)NC2=O");
    same("N-Trichloromethylthio-4-cyclohexene-1,2-dicarboximide", "C1C=CCC2C1C(=O)N(C2=O)SC(Cl)(Cl)Cl");
    same("5-Norbornene-2,3-dicarboximide, N-(dimethylamino)-", "C12C3C(C(C=C1)C2)C(=O)N(C3=O)N(C)C");
    same("N,3-Diphenyl-1,2-carbazoledicarboximide", "C1=CC=C(C=C1)C2=C3C(=C4C(=C2)C5=CC=CC=C5N4)C(=O)N(C3=O)C6=CC=CC=C6");
    // norbornene の前に置いた不飽和の位置
    same("5-Vinyl-2-norbornene", "C12C=CC(C(C1)C=C)C2");
    same("2,5-Norbornadiene-2,3-dicarboxylic acid", "C12C(=C(C(C=C1)C2)C(=O)O)C(=O)O");
    same("Norborn-2-ylacetic acid", "C(C(=O)O)C1C2CCC(C1)C2");
}

#[test]
fn ester_followed_by_sulfonate_acid_salt() {
    // `ethyl 4-aminobenzoate methanesulfonate`: 置換基は前のエステルの語に付き、最後のスルホナートは対の酸
    same("ethyl 4-aminobenzoate methanesulfonate", "C(C1=CC=C(C=C1)N)(=O)OCC.CS(=O)(=O)O");
    same("3-Amino-2-oxopropyl 2,6-bis(trifluoromethyl)benzoate 4-methylbenzenesulfonate", "CC1=CC=C(C=C1)S(=O)(=O)O.C1=CC(=C(C(=C1)C(F)(F)F)C(=O)OCC(=O)CN)C(F)(F)F");
    // (ニトロ基は陽イオンでない)
    same("p-Nitrobenzyl glycinate tosylate", "CC1=CC=C(C=C1)S(=O)(=O)O.C1=CC(=CC=C1COC(=O)CN)[N+](=O)[O-]");
    same("methyl methanesulfonate", "CS(=O)(=O)OC");
}

#[test]
fn ugi_library_peptide_shorthand() {
    // PubChem の Ugi ライブラリ: `-NHPh(2-Me)` (置換アニリド)、`N(Acn)` (シアノメチル)、`nTyr` (4-ヒドロキシフェニルグリシン)
    same("Boc-Gly-DL-Phg-NHPh(2-Me)", "C(C(=O)NC1=C(C=CC=C1)C)(NC(CNC(=O)OC(C)(C)C)=O)C1=CC=CC=C1");
    same("Boc-DL-Ala-DL-N(Acn)Phg-NHBn", "CC(C(=O)N(CC#N)C(C1=CC=CC=C1)C(=O)NCC2=CC=CC=C2)NC(=O)OC(C)(C)C");
    same("Boc-Gly-DL-N(Et)nTyr-NHiPr", "CCN(C(C1=CC=C(C=C1)O)C(=O)NC(C)C)C(=O)CNC(=O)OC(C)(C)C");
}

#[test]
fn keto_and_carbonoperoxoyl_prefixes() {
    // 慣用の `keto` (= oxo) と `carbonoperoxoyl` (-C(=O)OOH)
    same("4-ketopentanoic acid", "CC(=O)CCC(=O)O");
    same("2-keto-glutaric acid", "C(CC(=O)O)C(=O)C(=O)O");
    same("3-Carbonoperoxoyl-5-oxo-5-propan-2-yloxypentanoic acid", "C(=O)(OO)C(CC(=O)O)CC(OC(C)C)=O");
}

#[test]
fn locanted_prefix_on_fatty_acid_trivial_name() {
    // `12-hydroxystearic acid`, `methyl 12-hydroxystearate`, `7-keto-8-aminopelargonic acid`
    same("12-hydroxystearic acid", "CCCCCCC(CCCCCCCCCCC(=O)O)O");
    same("methyl 12-hydroxystearate", "CCCCCCC(CCCCCCCCCCC(=O)OC)O");
    same("7-Keto-8-Aminopelargonic Acid", "CC(C(=O)CCCCCC(=O)O)N");
    // 続けて書いたエステル・ロカントのないものは読まない (位置が決まらない)
    assert!(name2struct::parse("Ethylhexyl Hydroxystearate").is_err());
}

#[test]
fn bile_acid_trivial_names() {
    // 胆汁酸の慣用名 (接頭語付きも)。塩では立体の記述子を陰イオンの語の前に置く
    same("Cholic Acid", "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C");
    same("Lithocholic Acid", "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@H](C4)O)C)C");
    same("7-Ketolithocholic acid", "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C(=O)C[C@H]4[C@@]3(CC[C@H](C4)O)C)C");
    same("sodium deoxycholate", "[Na+].C[C@H](CCC(=O)[O-])[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C");
    same("sodium 3alpha-hydroxy-5beta-cholan-24-oate", "[Na+].C[C@H](CCC(=O)[O-])[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@H](C4)O)C)C");
}

#[test]
fn acyl_coenzyme_a_thioesters() {
    // `acetyl-CoA`, `palmitoyl coenzyme A`: 補酵素 A の S のチオエステル。二塩基酸のアシルの片方は酸
    let coa = "CC(C)(COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)[C@H](C(=O)NCCC(=O)NCCS{})O";
    same("Coenzyme A", &coa.replace("{}", ""));
    same("Acetyl-CoA", &coa.replace("{}", "C(=O)C"));
    same("palmitoyl coenzyme A", &coa.replace("{}", "C(=O)CCCCCCCCCCCCCCC"));
    same("Malonyl-CoA", &coa.replace("{}", "C(=O)CC(=O)O"));
    same("methylmalonyl-CoA", &coa.replace("{}", "C(=O)C(C)C(=O)O"));
    same("3-hydroxy-3-methylglutaryl-CoA", &coa.replace("{}", "C(=O)CC(C)(O)CC(=O)O"));
}

#[test]
fn trailing_mass_spec_and_free_acid_notes() {
    // `...; (Acyl-CoA); [M+H]+`, `... [M+H]+`, `..., Free acid` は読み捨てる
    same("benzoic acid [M+H]+", "C(C1=CC=CC=C1)(=O)O");
    same("benzoic acid, Free acid", "C(C1=CC=CC=C1)(=O)O");
    let a = name2struct::parse("3-Hydroxyisovaleryl-CoA; (Acyl-CoA); [M+H]+").unwrap().to_smiles().unwrap();
    let b = name2struct::parse("3-Hydroxyisovaleryl-CoA").unwrap().to_smiles().unwrap();
    assert_eq!(a, b);
}

#[test]
fn acylcarnitines() {
    // アシルは 3 位の O。L = 3R。塩化物では陽イオン (COOH)
    same("Octanoylcarnitine", "CCCCCCCC(=O)OC(CC(=O)[O-])C[N+](C)(C)C");
    same("Acetyl-L-Carnitine", "CC(=O)O[C@H](CC(=O)[O-])C[N+](C)(C)C");
    same("Carnitine Chloride", "C[N+](C)(C)CC(CC(=O)O)O.[Cl-]");
    same("Isovaleryl l-carnitine chloride", "CC(C)CC(=O)O[C@H](CC(=O)O)C[N+](C)(C)C.[Cl-]");
}

#[test]
fn biogenic_amine_trivial_names() {
    same("Dopamine", "C1=CC(=C(C=C1CCN)O)O");
    same("Serotonin", "C1=CC2=C(C=C1O)C(=CN2)CCN");
    same("Tyramine", "C1=CC(=CC=C1CCN)O");
    same("Putrescine", "C(CCN)CN");
    same("N-Acetylserotonin", "CC(=O)NCCC1=CNC2=C1C=C(C=C2)O");
    same("3-methoxytyramine", "COC1=C(C=CC(=C1)CCN)O");
    // ロカントのないアルキル・アシルは N に (`dimethyltryptamine` = DMT)。ほかは位置が決まらない
    same("dimethyltryptamine", "CN(C)CCC1=CNC2=CC=CC=C21");
    same("acetylserotonin", "CC(=O)NCCC1=CNC2=C1C=C(C=C2)O");
    assert!(name2struct::parse("Diiodotyramine").is_err());
}

#[test]
fn catecholamines_and_bitartrate() {
    // 保持名は天然の (R) 体。(+/-)- は立体なし、(+)- は (S)
    same("Epinephrine", "CNC[C@@H](C1=CC(=C(C=C1)O)O)O");
    same("(+-)-Adrenaline", "CNCC(C1=CC(=C(C=C1)O)O)O");
    same("(+)-Norepinephrine", "C1=CC(=C(C=C1[C@@H](CN)O)O)O");
    same("Epinephrine Bitartrate", "CNC[C@@H](C1=CC(=C(C=C1)O)O)O.[C@@H]([C@H](C(=O)O)O)(C(=O)O)O");
    same("Choline Bitartrate", "C[N+](C)(C)CCO.[C@@H]([C@H](C(=O)[O-])O)(C(=O)O)O");
    // (ロカントのない接頭語は位置が決まらない: `ethylnorepinephrine` は α-エチル)
    assert!(name2struct::parse("Ethylnorepinephrine").is_err());
}

#[test]
fn biotin_trivial_names() {
    same("Biotin", "C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)O)NC(=O)N2");
    same("Biotin methyl ester", "COC(=O)CCCC[C@H]1[C@@H]2[C@H](CS1)NC(=O)N2");
    same("N-biotinylglycine", "C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)NCC(=O)O)NC(=O)N2");
    same("6-biotinamidohexanoic acid", "C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)NCCCCCC(=O)O)NC(=O)N2");
}

#[test]
fn myo_inositol_and_phosphates() {
    // 1D の番号は D-Ins(1,4,5)P3 (CID 439456)、1L-n = 1D の 3,2,1,6,5,4
    same("myo-inositol", "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O");
    same("D-myo-inositol 1,4,5-trisphosphate", "[C@H]1([C@@H]([C@H]([C@@H]([C@H]([C@@H]1OP(=O)(O)O)O)OP(=O)(O)O)OP(=O)(O)O)O)O");
    same("L-myo-Inositol 1,4,5-trisphosphate", "[C@@H]1([C@H]([C@@H]([C@H]([C@@H]([C@H]1OP(=O)(O)O)O)OP(=O)(O)O)OP(=O)(O)O)O)O");
    // (脂質の `phospho-(1'-myo-inositol)` は別の保持名のまま)
    assert!(name2struct::parse("1-(9Z-octadecenoyl)-sn-glycero-3-phospho-(1'-myo-inositol)").is_ok());
}

#[test]
fn vitamin_and_metabolite_trivial_names() {
    same("Glutathione", "C(CC(=O)N[C@@H](CS)C(=O)NCC(=O)O)[C@@H](C(=O)O)N");
    same("S-Methylglutathione", "CSC[C@@H](C(=O)NCC(=O)O)NC(=O)CC[C@@H](C(=O)O)N");
    same("Glutathione Disulfide", "C(CC(=O)N[C@@H](CSSC[C@@H](C(=O)NCC(=O)O)NC(=O)CC[C@@H](C(=O)O)N)C(=O)NCC(=O)O)[C@@H](C(=O)O)N");
    same("Folic Acid", "C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)C(=O)NC(=N3)N");
    same("Thiamine Hydrochloride", "CC1=C(SC=[N+]1CC2=CN=C(N=C2N)C)CCO.Cl.[Cl-]");
    same("Pyridoxal 5'-phosphate", "CC1=NC=C(C(=C1O)C=O)COP(=O)(O)O");
    same("Calcium Pantothenate", "CC(C)(CO)[C@H](C(=O)NCCC(=O)[O-])O.CC(C)(CO)[C@H](C(=O)NCCC(=O)[O-])O.[Ca+2]");
    same("Creatinine", "CN1CC(=O)N=C1N");
    // (ロカントのない接頭語は位置が決まらない: `methylglutathione` は PubChem では N-メチル)
    assert!(name2struct::parse("Methylglutathione").is_err());
}

#[test]
fn n_locant_alkyl_is_not_nested_into_n_free_group() {
    // N のロカントのアルキルは phenoxy / morpholino に入れ子にしない (PubChem, OPSIN)
    same("N,N-Diethylmorpholinoacetamide", "CCN(CC)C(=O)CN1CCOCC1");
    same("N-ethylphenoxyacetamide", "CCNC(=O)COC1=CC=CC=C1");
    // `4-methoxy-benzylamine` のハイフン、`thiobenzaldehyde`
    same("N-[isopropylsulfonyl]-4-methoxy-benzylamine", "CC(C)S(=O)(=O)NCC1=CC=C(C=C1)OC");
    same("4-(2-Fluoroprop-2-enyl)thiobenzaldehyde", "C=C(CC1=CC=C(C=C1)C=S)F");
}

#[test]
fn ring_yl_hydrazone_locant_and_weinreb_amide() {
    // `2-quinolinylhydrazone` は quinolin-2-yl (母体の 2 位ではない)
    same("1,3-Benzodioxole-5-carbaldehyde 2-quinolinylhydrazone", "C1OC2=C(O1)C=C(C=C2)C=NNC3=NC4=CC=CC=C4C=C3");
    same("propanetrione 2-phenylhydrazone", "O=CC(=NNC1=CC=CC=C1)C=O");
    // `acid methoxy-methyl-amide` = N-methoxy-N-methyl
    same("2-Pyridin-3-yl-4-trifluoromethyl-thiazole-5-carboxylic acid methoxy-methyl-amide", "CN(C(=O)C1=C(N=C(S1)C2=CN=CC=C2)C(F)(F)F)OC");
    // 酸の基 sulfo には入れ子にしない
    same("4-(chlorosulfophenyl)pyridine", "C1=CN=CC=C1C1=C(Cl)C(=CC=C1)S(=O)(=O)O");
}

#[test]
fn unlocanted_morpholinyl_and_tetrahydroquinolyl_are_n_yl() {
    // PubChem, OPSIN: ロカントのない morpholinyl は N (4-yl)、1,2,3,4-tetrahydroquinolyl は N (1-yl)
    same("4-Chloro-3-methylisoxazol-5-yl 1,2,3,4-tetrahydroquinolyl ketone", "CC1=NOC(=C1Cl)C(=O)N2CCCC3=CC=CC=C32");
    same("2-(morpholinyl)ethanol", "C(CN1CCOCC1)O");
    same("2-morpholinylmethanol", "OCC1CNCCO1");
}

/// ニトリリウム (P-73.1.2.1)
#[test]
fn nitrilium_names() {
    same("acetonitrilium", "CC#[NH+]");
    same("N-(3-chlorophenyl)acetonitrilium", "CC#[N+]c1cccc(Cl)c1");
    same("N-cyclohexylformonitrilium", "C#[N+]C1CCCCC1");
    same("butanebis(nitrilium)", "[NH+]#CCCC#[NH+]");
    same("N1,N4-dimethylbenzene-1,4-bis(carbonitrilium)", "C[N+]#Cc1ccc(C#[N+]C)cc1");
}

/// 同じ元素の長い鎖 (P-21.2.2)
#[test]
fn long_like_atom_chains() {
    same("dimethyltriselane", "C[Se][Se][Se]C");
    same("4,4'-triselanediyldibenzoic acid", "OC(=O)c1ccc(cc1)[Se][Se][Se]c1ccc(cc1)C(O)=O");
    same("1,20-dimethylicosasulfane", &format!("C{}C", "S".repeat(20)));
    same("3-dodecasulfanylthiophene", "c1cscc1SSSSSSSSSSSS");
    same("heptaphosphane", "PPPPPPP");
}

/// 過酸化物・多硫化物の陰イオン (P-72.2.2.2.2)。同じ綴りが個数を表すこともある。
#[test]
fn peroxide_and_polysulfide_anions() {
    same("sodium peroxide", "[Na+].[Na+].[O-][O-]");
    same("calcium peroxide", "[Ca+2].[O-][O-]");
    same("sodium hydroperoxide", "[Na+].O[O-]");
    same("potassium superoxide", "[K+].[O-][O]");
    same("sodium tert-butyl hydroperoxide", "[Na+].CC(C)(C)OO");
    same("methaneperoxolate", "CO[O-]");
    same("ethane(SO-thioperoxolate)", "CCS[O-]");
    same("benzene-1,4-bis(dithioperoxolate)", "[S-]Sc1ccc(S[S-])cc1");
    same("sodium disulfanide", "[Na+].S[S-]");
    same("calcium disulfanide", "[Ca+2].[SH-].[SH-]");
    same("calcium bis(disulfanide)", "[Ca+2].S[S-].S[S-]");
    same("sodium tetrasulfide", "[Na+].[Na+].[S-]SS[S-]");
    same("disodium trisulfanediide", "[Na+].[Na+].[S-]S[S-]");
    same("tin(4+) disulfide", "[Sn+4].[S-2].[S-2]");
    // 位置の決まらないヒドロペルオキシドを過酸化水素との混合物にしない
    for n in ["cumene hydroperoxide", "ethyl benzene hydroperoxide", "leucine hydroperoxide", "cyclooctene hydroperoxide"] {
        assert!(name2struct::parse(n).is_err(), "{n}");
    }
}
