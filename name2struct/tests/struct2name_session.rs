//! struct2name の往復で見つけた読み取りの誤りと、追加した母体。
//! (`session_regressions.rs` はほかの作業と末尾で衝突するので、こちらに分ける)

fn same(name: &str, want: &str) {
    let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
    let (a, b) = (molrs::inchi::inchi_of(&got).unwrap(), molrs::inchi::inchi_of(want).unwrap());
    assert_eq!(a, b, "{name}: got {got}, want {want}");
}

/// 括弧に入った連結基の後の `di(` / `tri(`。
#[test]
fn simple_multiplier_after_a_bracketed_linker() {
    same("2,2'-(1,4-phenylene)di(ethan-1-ol)", "OCCc1ccc(CCO)cc1");
    same("3,3'-(piperazine-1,4-diyl)di(propan-1-ol)", "OCCCN1CCN(CCCO)CC1");
    same("3,3'-[1,4-phenylenebis(oxy)]di(propan-1-amine)", "NCCCOc1ccc(OCCCN)cc1");
    same("2,2',2''-(benzene-1,3,5-triyl)tri(ethan-1-ol)", "OCCc1cc(CCO)cc(CCO)c1");
    same("3,3'-(1,1,3,3-tetramethyldisiloxane-1,3-diyl)di(propan-1-amine)", "NCCC[Si](C)(C)O[Si](C)(C)CCCN");
    // 1 価の基の並びはそのまま
    same("tert-butyldi(methyl)phosphane", "CP(C)C(C)(C)C");
}

/// セレンを含む炭酸の誘導体と、λ 硫黄の置換基の位置 (P-68.4.3.3)。
#[test]
fn selenocarbonates_and_sulfimides() {
    same("O-ethyl Se-methyl carbonoselenoate", "CCOC(=O)[Se]C");
    same("Se-methyl dimethylcarbamoselenoate", "CN(C)C(=O)[Se]C");
    same("S,Se-dimethyl carbonoselenothioate", "CSC(=O)[Se]C");
    same("S,S-diethyl-N-phenyl-lambda4-sulfanimine", "CCS(CC)=Nc1ccccc1");
    same("dimethyl-lambda4-sulfanimine", "CS(C)=N");
}

/// 最後の成分の電荷を、全体の電荷 (`adipate(2-)`) と取り違えない。
#[test]
fn trailing_charge_belongs_to_the_last_component() {
    same("arsenic(3+); cerium(3+)", "[As+3].[Ce+3]");
    same("cerium(3+); arsenic(3+)", "[As+3].[Ce+3]");
    same("adipate(2-)", "[O-]C(=O)CCCCC(=O)[O-]");
}

/// ニトロ基の O- を酸の陰イオンに数えない。`ethylene`, `propylene` のジエステル。
#[test]
fn diol_esters_of_nitro_acids() {
    same("ethane-1,2-diyl bis(4-nitrobenzoate)", "O=C(OCCOC(=O)c1ccc([N+](=O)[O-])cc1)c1ccc([N+](=O)[O-])cc1");
    same("ethane-1,2-diyl bis(nitroacetate)", "O=C(C[N+](=O)[O-])OCCOC(=O)C[N+](=O)[O-]");
    same("ethylene bis(4-chlorobenzoate)", "O=C(OCCOC(=O)c1ccc(Cl)cc1)c1ccc(Cl)cc1");
    same("ethylene diacetate", "CC(=O)OCCOC(C)=O");
    // こちらは N でつながる
    same("disodium ethylene bis(dithiocarbamate)", "[Na+].[Na+].[S-]C(=S)NCCNC(=S)[S-]");
}

/// `N-R` と環の基が並ぶアミド: N の基を環の N や C に付けない。
#[test]
fn substituted_amido_groups() {
    same("2-(N-ethoxypyridine-2-carboxamido)propanoic acid", "CC(N(OCC)C(=O)c1ccccn1)C(=O)O");
    same("(6-chloro-N-methylpyridine-2-carboxamido)acetic acid", "OC(=O)CN(C)C(=O)c1cccc(Cl)n1");
    same("(2-amino-N-cyclopropyl-4-methylpentanamido)acetic acid", "OC(=O)CN(C1CC1)C(=O)C(N)CC(C)C");
    same("3-(N,7-dimethyl[1,2,4]triazolo[1,5-a]pyrimidine-2-carboxamido)propanoic acid", "OC(=O)CCN(C)C(=O)c1nc2nccc(C)n2n1");
    same("2-[N-(furan-2-yl)prop-2-enamido]benzoic acid", "OC(=O)c1ccccc1N(c1ccco1)C(=O)C=C");
    same("(dimethyl-1,2-oxazole-4-carboxamido)acetic acid", "OC(=O)CNC(=O)c1c(C)noc1C");
}

/// 酸の位置を付けたエステルの語 (括弧の基、三酸)。
#[test]
fn located_ester_words() {
    same("1-[2-(dimethylamino)ethyl] 4-methyl (2E)-but-2-enedioate", "COC(=O)/C=C/C(=O)OCCN(C)C");
    same("1,3-diethyl 2-methyl propane-1,2,3-tricarboxylate", "CCOC(=O)CC(C(=O)OC)CC(=O)OCC");
}

/// 置換基の付いた phenylene、指示水素で始まる連結基、`peroxydi`、乗法の単位のベンゼン。
#[test]
fn linkers() {
    same("[2-(benzyloxy)-1,4-phenylene]dimethanol", "OCc1ccc(CO)c(OCc2ccccc2)c1");
    same("N,N'-[5-(dimethylamino)-1,3-phenylene]diacetamide", "CC(=O)Nc1cc(NC(C)=O)cc(N(C)C)c1");
    same("2,2'-[1H-pyrazole-3,5-diylbis(4,1-phenylene)]di(ethan-1-ol)", "OCCc1ccc(cc1)-c1cc([nH]n1)-c1ccc(CCO)cc1");
    same("2,2'-[9H-fluorene-9,9-diyldi(4,1-phenylene)]di(ethan-1-ol)", "OCCc1ccc(cc1)C1(c2ccc(CCO)cc2)c2ccccc2-c2ccccc21");
    same("1,1'-peroxydi(cyclohexan-1-ol)", "OC1(CCCCC1)OOC1(O)CCCCC1");
    same("1,1'-oxybis[3-(phenylsulfanyl)benzene]", "c1ccccc1Sc1cccc(c1)Oc1cccc(Sc2ccccc2)c1");
}

/// 橋の接頭語の後の `[2]benzofuran`、`bi-1-benzopyran`、字母付きロカントの小文字の記述子。
#[test]
fn bridged_and_assembled_benzo_rings() {
    same("octahydro-4,7-methano[2]benzofuran", "C1OCC2C1C1CCC2C1");
    same("2H,2'H-[4,8'-bi-1-benzopyran]", "C1OC2=CC=CC=C2C(=C1)C1=CC=CC2=C1OCC=C2");
    same("(2R,3as,5S,6as)-octahydropentalene-2,5-diol", "C1[C@H](C[C@@H]2C[C@H](C[C@H]12)O)O");
}

/// 三価の N で終わる連結基 (`nitrilo`): EGTA, BAPTA の形。
#[test]
fn nitrilo_linkers() {
    let egta = "OC(=O)CN(CCOCCOCCN(CC(O)=O)CC(O)=O)CC(O)=O";
    same("2,2',2'',2'''-[ethane-1,2-diylbis(oxyethane-2,1-diylnitrilo)]tetraacetic acid", egta);
    same("[ethylenebis(oxyethylenenitrilo)]tetraacetic acid", egta);
    same("2,2',2'',2'''-[ethane-1,2-diylbis(nitrilo)]tetraacetic acid", "OC(=O)CN(CCN(CC(O)=O)CC(O)=O)CC(O)=O");
    same("2,2',2'',2'''-[ethane-1,2-diylbis(oxy-2,1-phenylenenitrilo)]tetraacetic acid", "OC(=O)CN(CC(O)=O)c1ccccc1OCCOc1ccccc1N(CC(O)=O)CC(O)=O");
}

/// N の基が付いた phenylenediamine、多価の基のイソシアナート、`tetra(…ate)`、連結基の中のビニル。
#[test]
fn diamines_and_polyvalent_words() {
    same("N,N,N',N'-tetramethyl-p-phenylenediamine", "CN(C)c1ccc(N(C)C)cc1");
    same("N-phenyl-1,4-phenylenediamine", "Nc1ccc(Nc2ccccc2)cc1");
    same("p-phenylenediamine dihydrochloride", "Cl.Cl.Nc1ccc(N)cc1");
    same("4-nitro-o-phenylenediamine", "Nc1ccc([N+](=O)[O-])cc1N");
    same("pentanedioyl diisocyanate", "O=C=NC(=O)CCCC(=O)N=C=O");
    same("butane-1,2,3,4-tetrayl tetra(prop-2-enoate)", "C=CC(=O)OCC(OC(=O)C=C)C(OC(=O)C=C)COC(=O)C=C");
    // 1-(クロロエテニル) と読まない
    same("(1-chloro-2-ethenylpentane-1,1-diyl)dibenzene", "CCCC(C=C)C(Cl)(c1ccccc1)c1ccccc1");
}

/// ペルオキシ二酸、過酸の無水物 (P-65.7.4)、`carbonoperoxoate`。
#[test]
fn peroxy_acids() {
    let persulfate = "[K+].[K+].[O-]S(=O)(=O)OOS(=O)(=O)[O-]";
    for n in ["potassium persulfate", "dipotassium peroxodisulfate", "dipotassium 2-peroxydisulfate"] {
        same(n, persulfate);
    }
    // 酸素が 4 つ並ぶ構造にしない
    same("peroxydisulfuric acid", "OS(=O)(=O)OOS(=O)(=O)O");
    same("diethyl peroxydicarbonate", "CCOC(=O)OOC(=O)OCC");
    same("potassium peroxymonosulfate", "[K+].OOS(=O)(=O)[O-]");
    same("benzoic peroxyanhydride", "O=C(OOC(=O)c1ccccc1)c1ccccc1");
    same("acetic benzoic peroxyanhydride", "CC(=O)OOC(=O)c1ccccc1");
    same("OO-tert-butyl O-ethyl carbonoperoxoate", "CC(C)(C)OOC(=O)OCC");
    same("OO,O-dimethyl carbonoperoxoate", "COOC(=O)OC");
}

/// P, As, Sb の酸の塩・チオ酸・アミド、硫黄の酸、チオ無水物。
#[test]
fn heteroatom_acids() {
    same("disodium methylarsonate", "[Na+].[Na+].C[As](=O)([O-])[O-]");
    same("methylphenylarsinic acid", "C[As](=O)(O)c1ccccc1");
    same("dimethylstibinic acid", "C[Sb](C)(=O)O");
    same("ethyl N,N-dimethylphosphoramidofluoridate", "CCOP(=O)(F)N(C)C");
    same("S-methyl N,N'-dipropylphosphorodiamidothioate", "CCCNP(=O)(NCCC)SC");
    same("O,O-dimethyl S-hydrogen phosphorothioate", "COP(=O)(OC)S");
    same("O,O-dimethyl O-hydrogen phosphorothioate", "COP(=S)(OC)O");
    same("O-ethyl S-hydrogen carbonothioate", "CCOC(=O)S");
    same("diphenylphosphinothioic S-acid", "O=P(S)(c1ccccc1)c1ccccc1");
    same("sulfurofluoridic acid", "OS(=O)(=O)F");
    same("dithionous acid", "OS(=O)S(=O)O");
    same("acetic thioanhydride", "CC(=O)SC(C)=O");
    same("bis(dimethylcarbamothioic) dithioperoxyanhydride", "CN(C)C(=S)SSC(=S)N(C)C");
    same("piperidine-1-carbothioic dithioperoxyanhydride", "C1CCCCN1C(=S)SSC(=S)N1CCCCC1");
    same("ethanethioic propanoic anhydride", "CC(=S)OC(=O)CC");
    same("N,P,P,P-tetraphenyl-lambda5-phosphanimine", "c1ccccc1N=P(c1ccccc1)(c1ccccc1)c1ccccc1");
}

/// `sulfonimidamide` の N の位置、小文字の P のロカント、落ちていた名前。
#[test]
fn sulfonimidic_acids_and_p_amides() {
    same("methyl N-methylbenzenesulfonimidate", "c1ccccc1S(=NC)(=O)OC");
    same("N-tert-butyl-4-methylbenzene-1-sulfonimidic acid", "Cc1ccc(cc1)S(=NC(C)(C)C)(=O)O");
    same("4-(N-methylmethanesulfonimidoyl)benzoic acid", "OC(=O)c1ccc(cc1)S(C)(=NC)=O");
    same("n,n'-diethyl-p-phenylphosphonic diamide", "CCNP(=O)(NCC)c1ccccc1");
    same("p-tolylphosphonic diamide", "NP(N)(=O)c1ccc(C)cc1");
    same("tert-butylphenylphosphinothioic S-acid", "O=P(S)(C(C)(C)C)c1ccccc1");
    same("sodium O-ethyl sulfurothioate", "[Na+].CCOS(=O)(=O)[S-]");
    same("ethylmethylthiocarbamic thioanhydride", "CCN(C)C(=S)SC(=S)N(C)CC");
    // 入れ子の範囲の順が前後する名前で落ちない
    let _ = name2struct::parse("Vasopressin, 2-(O-methyl-L-tyrosine)-8-L-lysine");
}

/// 2 語の陰イオンの倍数、窒素の鎖、-N=CH- を含むつなぐ基。
#[test]
fn salts_polyazanes_and_ylylidene_linkers() {
    same("magnesium bis(octyl sulfate)", "[Mg+2].CCCCCCCCOS(=O)(=O)[O-].CCCCCCCCOS(=O)(=O)[O-]");
    same("zinc(2+) bis(O,O-diethyl phosphorodithioate) hydrate", "[Zn+2].CCOP(=S)([S-])OCC.CCOP(=S)([S-])OCC.O");
    same("calcium bis[bis(2-ethylhexyl) phosphate]", "[Ca+2].CCCCC(CC)COP(=O)([O-])OCC(CC)CCCC.CCCCC(CC)COP(=O)([O-])OCC(CC)CCCC");
    same("propane-1,3-diyl bis(hydrogen sulfate)", "OS(=O)(=O)OCCCOS(=O)(=O)O");
    same("1,2-dimethyltetraazane", "CNN(C)NN");
    same("1,4-diphenyltetraaza-1,3-diene", "c1ccccc1N=NN=Nc1ccccc1");
    same("1,4,4-trimethyltetraaz-2-ene-1-carbaldehyde", "CN(C)N=NN(C)C=O");
    same("2,2'-[ethane-1,2-diylbis(nitrilomethylidyne)]diphenol", "Oc1ccccc1C=NCCN=Cc1ccccc1O");
    same("2,2'-{propane-1,3-diylbis[azanylylidene(phenylmethanylylidene)]}diphenol", "Oc1ccccc1C(c1ccccc1)=NCCCN=C(c1ccccc1)c1ccccc1O");
    same("3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid", "OC(=O)CC=NCCN=CCC(=O)O");
    same("2,2'-[hydrazinediylidenebis(methanylylidene)]dipyridine", "c1ccnc(c1)C=NN=Cc1ccccn1");
    same("4,4'-[1,4-phenylenebis(methanylylidenehydrazin-1-yl-2-ylidene)]dibenzoic acid", "OC(=O)c1ccc(cc1)NN=Cc1ccc(cc1)C=NNc1ccc(cc1)C(=O)O");
    same("2,2'-{sulfonylbis[4,1-phenylene(2-methylhydrazin-2-yl-1-ylidene)methanylylidene]}diphenol", "Oc1ccccc1C=NN(C)c1ccc(cc1)S(=O)(=O)c1ccc(cc1)N(C)N=Cc1ccccc1O");
}

/// 環集合の成分: 名前に 1- を含む環と二環、二重結合の両端を書いた E/Z。
#[test]
fn assembly_components_and_compound_locants() {
    same("2,2'-bi-1-benzothiophene", "c1ccc2sc(cc2c1)-c1cc2ccccc2s1");
    same("3H,3'H-[2,2'-bi-1-benzothiophenylidene]-3,3'-dione", "O=C1C(Sc2ccccc12)=C1Sc2ccccc2C1=O");
    same("2,2'-bi(bicyclo[2.2.1]heptanylidene)", "C1CC2CC1CC2=C1CC2CCC1C2");
    same("[2(2')E]-[2,2'-biindolylidene]-3,3'(1H,1'H)-dione", "O=C1/C(Nc2ccccc12)=C1\\Nc2ccccc2C1=O");
}

/// メタロセンと、そのカルボン酸エステル (アルキル基は酸の酸素に付く)。
#[test]
fn metallocenes_and_their_esters() {
    same("nickelocene", "[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Ni+2]");
    same("2-(osmocen-1-yl)ethan-1-ol", "OCC[C-]1C=CC=C1.[CH-]1C=CC=C1.[Os+2]");
    same("1',1'''-dimethyl-1,1''-biferrocene", "CC1=CC=C[CH-]1.CC1=CC=C[CH-]1.[CH-]1C=CC=C1C2=CC=C[CH-]2.[Fe+2].[Fe+2]");
    same("methyl ferrocenecarboxylate", "COC(=O)[C-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]");
    same("dimethyl ferrocene-1,1'-dicarboxylate", "COC(=O)[C-]1C=CC=C1.COC(=O)[C-]1C=CC=C1.[Fe+2]");
}

/// セミコロンでつないだ名前では、無機のイオンの個数は書いたとおり (PubChem は 2 つ以上なら必ず書く)。
#[test]
fn counts_of_inorganic_ions_in_semicolon_names() {
    same("N1,N1,N1,N8,N8,N8-hexamethyloctane-1,8-bis(aminium); iodide", "C[N+](C)(C)CCCCCCCC[N+](C)(C)C.[I-]");
    same("Disodium;dodecyl sulfate", "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+].[Na+]");
    same("Azanium;ZINC;formate", "C(=O)[O-].[NH4+].[Zn+2]");
    same("1-(Chloromethyl)-3-(trifluoromethyl)benzene;ZINC", "C1=CC(=CC(=C1)C(F)(F)F)CCl.[Zn]");
    // 有機のイオンと `hydron` は電荷がつり合うまで数える
    same("Butanedioate;ethylazanium", "CC[NH3+].CC[NH3+].C(CC(=O)[O-])C(=O)[O-]");
    same("Hydron;piperazine-2-carboxylic acid;dichloride", "[H+].[H+].C1CNC(CN1)C(=O)O.[Cl-].[Cl-]");
}

/// アルカリ金属の 2 原子分子は切らない。
#[test]
fn diatomic_alkali_metals() {
    same("sodiosodium", "[Na][Na]");
    same("potassiopotassium", "[K][K]");
    same("lithiolithium", "[Li][Li]");
    same("butyllithium", "[Li+].[CH2-]CCC");
}

/// `N7-(…)-2-(3-hydroxypropyl)-…-sulfano…`: N の接頭語を後へ動かしても、橋は母体のすぐ前に残る。
#[test]
fn bridges_stay_next_to_the_parent() {
    same("N7-(4-ethoxyphenyl)-2-(3-hydroxypropyl)octahydro-3a,6-sulfanoisoindole-3,7-dicarboxamide", "C1N(C(C23CCC(C(C12)C(=O)NC1=CC=C(C=C1)OCC)S3)C(=O)N)CCCO");
}

/// 乗法の連結基と、その単位・ロカントの読みの抜け。
#[test]
fn multiplied_links_of_rings_and_full_methylenes() {
    for (n, s) in [
        ("N,N'-[methylenebis(oxy-1,3-thiazole-4,2-diyl)]diacetamide", "CC(=O)Nc1nc(OCOc2csc(NC(C)=O)n2)cs1"),
        ("[1,4-phenylenebis(difluoromethylene)]bis(phosphonic acid)", "OP(O)(=O)C(F)(F)c1ccc(cc1)C(F)(F)P(O)(O)=O"),
        ("1,1'-{1,4-phenylenebis[chloro(phenyl)methylene]}dibenzene", "ClC(c1ccccc1)(c1ccccc1)c1ccc(cc1)C(Cl)(c1ccccc1)c1ccccc1"),
        ("[benzenehexaylhexakis(methylene)]hexakis(phosphonic acid)", "OP(O)(=O)Cc1c(CP(O)(O)=O)c(CP(O)(O)=O)c(CP(O)(O)=O)c(CP(O)(O)=O)c1CP(O)(O)=O"),
        ("1,1'-sulfinyldi(naphthalene)", "O=S(c1cccc2ccccc12)c1cccc2ccccc12"),
        ("2,2',2'',2'''-{methylenebis[(4-fluoro-2,1-phenylene)nitrilo]}tetraacetic acid", "OC(=O)CN(CC(O)=O)c1ccc(F)cc1Cc1cc(F)ccc1N(CC(O)=O)CC(O)=O"),
        ("N'1,N'4-diphenylbenzene-1,4-dicarboximidamide", "NC(=Nc1ccccc1)c1ccc(cc1)C(N)=Nc1ccccc1"),
    ] {
        same(n, s);
    }
}

/// 位置付きの混合エステル、同位体の付いた carboxamide、λ のロカントだけの benzothiophene、R/S だけのマロン酸エステル。
#[test]
fn mixed_esters_isotopic_amides_lambda_locants() {
    for (n, s) in [
        ("2-tert-butyl 1,2,3-trimethyl propane-1,2,2,3-tetracarboxylate", "COC(=O)CC(CC(=O)OC)(C(=O)OC)C(=O)OC(C)(C)C"),
        ("N,N-dimethylpyrazine(11C)carboxamide", "CN(C)[11C](=O)c1cnccn1"),
        ("1,3-dihydro-2H-2lambda6-benzothiophene-2,2-dione", "O=S1(=O)Cc2ccccc2C1"),
        ("1-ethyl 3-methyl (2R)-2-chloropropanedioate", "CCOC(=O)[C@H](Cl)C(=O)OC"),
        ("1-ethyl 3-methyl (R)-chloropropanedioate", "CCOC(=O)[C@H](Cl)C(=O)OC"),
    ] {
        same(n, s);
    }
}

/// `N-ethenyl-3-methylbutanamido`, `carbonyl dibenzoate`, `N-propanamidoethanimidoyl`, `diethylboranylium`。
#[test]
fn acylamino_prefix_orders_and_linker_esters() {
    for (n, s) in [
        ("(2-chloro-N-ethenyl-3-methylbutanamido)acetic acid", "OC(=O)CN(C=C)C(=O)C(Cl)C(C)C"),
        ("carbonyl dibenzoate", "O=C(OC(=O)c1ccccc1)OC(=O)c1ccccc1"),
        ("sulfonyl diacetate", "CC(=O)OS(=O)(=O)OC(C)=O"),
        ("4-(N-propanamidoethanimidoyl)benzoic acid", "CCC(=O)NN=C(C)c1ccc(cc1)C(O)=O"),
        ("diethylboranylium", "CC[B+]CC"),
        ("diethylbismuthanylium", "CC[Bi+]CC"),
    ] {
        same(n, s);
    }
}

/// 指示水素で始まる環の連結基と、連結基の中の methylene の R/S。
#[test]
fn links_with_indicated_hydrogen() {
    for (n, s) in [
        ("4,4'-[methylenebis(1H-imidazole-5,2-diylmethylene)]dibenzoic acid", "OC(=O)c1ccc(cc1)Cc1ncc([nH]1)Cc1cnc([nH]1)Cc1ccc(cc1)C(O)=O"),
        ("4,4'-[methylenebis(oxy-1H-1,2,4-triazole-5,3-diyl)]dibenzoic acid", "OC(=O)c1ccc(cc1)-c1n[nH]c(OCOc2nc(n[nH]2)-c2ccc(cc2)C(O)=O)n1"),
        ("4,4'-(ethane-1,2-diylbis{carbonyl[(R)-phenylmethylene]})dibenzoic acid", "O=C(CCC(=O)[C@H](c1ccccc1)c1ccc(cc1)C(O)=O)[C@H](c1ccccc1)c1ccc(cc1)C(O)=O"),
    ] {
        same(n, s);
    }
}

/// 環集合の単位、`…dioyldi(…)`、エステルの語の頭の数字が基のロカントの形、`N-cyclopentyl…amido`。
#[test]
fn assembly_units_and_numbered_ester_words() {
    for (n, s) in [
        ("5,5''-(1,4-phenylene)di(2,2'-bithiophene)", "c1csc(c1)-c1ccc(s1)-c1ccc(cc1)-c1ccc(s1)-c1cccs1"),
        ("3,3'-[ethanedioyldi(1H-imidazole-2,5-diyl)]dipropanoic acid", "OC(=O)CCc1cnc([nH]1)C(=O)C(=O)c1ncc([nH]1)CCC(O)=O"),
        ("4-methylpentyl 4-propylphenyl butanedioate", "CC(C)CCCOC(=O)CCC(=O)Oc1ccc(CCC)cc1"),
        ("4-chlorophenyl 4-methylpentyl benzene-1,3-dicarboxylate", "CC(C)CCCOC(=O)c1cccc(c1)C(=O)Oc1ccc(Cl)cc1"),
        ("1-ethyl 4-methyl butanedioate", "CCOC(=O)CCC(=O)OC"),
        ("(N-cyclopentyl-1,3-thiazole-5-carboxamido)acetic acid", "OC(=O)CN(C1CCCC1)C(=O)c1cncs1"),
        ("2-(N-cyclopentylbenzenesulfonamido)acetic acid", "OC(=O)CN(C1CCCC1)S(=O)(=O)c1ccccc1"),
    ] {
        same(n, s);
    }
}

/// 環のスルホキシイミドの S=N、H+ の付いた環の S/O、λ の S を数える hydro。
#[test]
fn lambda_sulfur_in_rings() {
    for (n, s) in [
        ("1-methyl-3H-1lambda6,2-benzothiazol-1-one", "CS1(=O)=NCc2ccccc12"),
        ("1-ethyl-1-oxo-3,4-dihydro-1lambda6,2,4-benzothiadiazine", "CCS1(=O)=NCNc2ccccc12"),
        ("1-methyl-1lambda6-thian-1-one", "O=[SH]1(C)CCCCC1"),
        ("2-methyl-1-benzothiophen-1-ium", "Cc1cc2ccccc2[sH+]1"),
        ("2,3-dihydro-1,4-benzodioxin-1-ium", "C1COc2ccccc2[OH+]1"),
        ("2H-thiophen-1-ium", "C1C=CC=[S+]1"),
        ("1-benzothiopyran-1-ium", "c1ccc2c(c1)ccc[s+]2"),
        ("1,1-dioxooctahydro-1lambda6-cyclopenta[b]thiophene", "O=S1(=O)CCC2CCCC21"),
        ("2,5-dioxooctahydro-5lambda4-thieno[3,4-d]imidazole", "O=C1NC2CS(=O)CC2N1"),
    ] {
        same(n, s);
    }
}

/// `tetra(hexadecyl)`、`ditellanyl`、`periodyl`、ハイフンのある環の集合の連結基、`(methylphosphoryl)` の連結基。
#[test]
fn small_reader_gaps() {
    for (n, s) in [
        ("tetra(dodecyl) benzene-1,2,4,5-tetracarboxylate", "CCCCCCCCCCCCOC(=O)c1cc(C(=O)OCCCCCCCCCCCC)c(cc1C(=O)OCCCCCCCCCCCC)C(=O)OCCCCCCCCCCCC"),
        ("4-[(3-aminophenyl)ditellanyl]aniline", "Nc1ccc(cc1)[Te][Te]c1cccc(N)c1"),
        ("3-(periodyloxy)oxolane", "C1CC(CO1)OI(=O)(=O)=O"),
        ("4-(benzeneselenonyl)pyridine", "O=[Se](=O)(c1ccccc1)c1ccncc1"),
        ("4,4'-[[5,5'-bi-1,3-thiazole]-2,2'-diylbis(oxy)]dianiline", "Nc1ccc(cc1)Oc1ncc(s1)-c1cnc(s1)Oc1ccc(N)cc1"),
        ("2,2'-{ethane-1,2-diylbis[oxy(methylphosphoryl)azanediyl]}dipropanoic acid", "CC(NP(C)(=O)OCCOP(C)(=O)NC(C)C(O)=O)C(O)=O"),
    ] {
        same(n, s);
    }
}

/// 環の名前に続く carboxamido、gem のテトラアミド、重水素の phenylene、括弧の環集合の単位。
#[test]
fn gem_amides_and_bracketed_assemblies() {
    for (n, s) in [
        ("2-(N-methyloxiranecarboxamido)pyridine", "CN(C(=O)C1CO1)c1ccccn1"),
        ("N'5-methylpyrrolidine-2,2,5,5-tetracarboxamide", "CNC(=O)C1(C(N)=O)CCC(N1)(C(N)=O)C(N)=O"),
        ("(2,3-dideuterio-1,4-phenylene)dimethanol", "[2H]c1c(CO)ccc(CO)c1[2H]"),
        ("1-benzyl 5',8'-dimethyl spiro[piperidine-3,6'-quinoline]-1,5',8'-tricarboxylate", "COC(=O)C1=CC2(CCCN(C2)C(=O)OCc2ccccc2)C(C(=O)OC)=C2C=CCN=C12"),
        ("[ethane-1,2-diylbis(oxy[1,1'-biphenyl]-2,5-diyl)]dimethanol", "OCc1ccc(OCCOc2ccc(CO)cc2-c2ccccc2)c(c1)-c1ccccc1"),
        ("2,2'-{[2,2'-bipyridine]-6,6'-diylbis[methylene(methylazanediyl)]}diethanol", "OCCN(C)Cc1cccc(n1)-c1cccc(n1)CN(C)CCO"),
        ("9,9'-{5-[2-([1,1'-biphenyl]-3-yl)pyridin-4-yl]-1,3-phenylene}di(9H-carbazole)", "c1ccc(cc1)-c1cccc(c1)-c1cc(ccn1)-c1cc(cc(c1)-n1c2ccccc2c2ccccc21)-n1c2ccccc2c2ccccc21"),
        ("4-ethyl 4-methyl 1,5-dihydro-4H-pyrazole-4,4-dicarboxylate", "CCOC(=O)C1(CNN=C1)C(=O)OC"),
        ("2'-methyl-2,7'-bi(2-azaspiro[3.5]nonane)", "CN1CC2(C1)CCC(CC2)N1CC2(C1)CCCCC2"),
    ] {
        same(n, s);
    }
}

/// 橋と λ の接頭語は carboxamido の前の環のもの、橋頭の炭素は hydro に数えない、連結基の中の置換された phenylene。
#[test]
fn bridged_carboxamido_and_linkers() {
    for (n, s) in [
        ("2-(decahydro-1,4:5,8-dimethanonaphthalene-2-carboxamido)ethanol", "OCCNC(=O)C1CC2CC1C1C3CCC(C3)C21"),
        ("3,3'-[(5-methyl-1,3-phenylene)bis(methyleneoxy)]di(benzene-1-carboximidamide)", "Cc1cc(COc2cccc(c2)C(N)=N)cc(COc2cccc(c2)C(N)=N)c1"),
        ("1-benzyl 4-nitro but-2-enedioate", "[O-][N+](=O)OC(=O)C=CC(=O)OCc1ccccc1"),
        ("1,1'-[ethane-1,2-diylbis(pyridin-1-ium-4,1-diylmethylene)]dibenzene", "C(Cc1cc[n+](Cc2ccccc2)cc1)c1cc[n+](Cc2ccccc2)cc1"),
        ("N2,N3,N'3-trimethylhex-5-ene-2,3,3-triamine", "CNC(C)C(CC=C)(NC)NC"),
        ("(2S)-2-methylheptyl methyl benzene-1,2-dicarboxylate", "CCCCC[C@H](C)COC(=O)c1ccccc1C(=O)OC"),
        ("4,4',4'',4'''-(nonane-2,4,6,8-tetrayl)tetraphenol", "CC(CC(CC(CC(C)c1ccc(O)cc1)c1ccc(O)cc1)c1ccc(O)cc1)c1ccc(O)cc1"),
        ("1,1',1'',1''',1'''',1''''',1''''''-(nonane-1,2,4,6,7,8,9-heptayl)heptabenzene", "c1ccccc1CC(c1ccccc1)CC(c1ccccc1)CC(c1ccccc1)C(c1ccccc1)C(c1ccccc1)Cc1ccccc1"),
        ("undecasiloxane", "[SiH3]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH3]"),
        ("4,4',4'',4'''-[ethane-1,2-diylbis(oxycarbonylpropane-3,1-diylphosphanetriyl)]tetrabutanoic acid", "OC(=O)CCCP(CCCC(O)=O)CCCC(=O)OCCOC(=O)CCCP(CCCC(O)=O)CCCC(O)=O"),
        ("3,3',3'',3'''-(indeno[1,2-b]fluorene-6,6,12,12-tetrayl)tetrapropanoic acid", "OC(=O)CCC1(CCC(O)=O)c2ccccc2-c2cc3c(cc12)-c1ccccc1C3(CCC(O)=O)CCC(O)=O"),
        ("5-[3,4-dihydroisoquinoline-2(1H)-sulfinyl]pyridine", "O=S(N1CCc2ccccc2C1)c1cccnc1"),
        ("5,5'-(ethane-1,2-diyl)bis(thianthren-5-ium)", "C(C[S+]1c2ccccc2Sc2ccccc12)[S+]1c2ccccc2Sc2ccccc12"),
        ("1-ethyl 3-methyl (E)-[(4-methoxyphenyl)methylidene]propanedioate", "CCOC(=O)/C(=C/c1ccc(OC)cc1)C(=O)OC"),
        ("ethyl (E)-(1,2,3,4-tetrahydro-9H-fluoren-9-ylidene)acetate", "CCOC(=O)/C=C/1\\C2=C(CCCC2)C3=CC=CC=C31"),
        ("phenylphosphonic diiodide", "O=P(I)(I)c1ccccc1"),
        ("dibenzyl 1,1'-(hex-3-enedioyl)di(pyrrolidine-2-carboxylate)", "O=C(CC=CCC(=O)N1CCCC1C(=O)OCc1ccccc1)N1CCCC1C(=O)OCc1ccccc1"),
        ("3,3'-[[1]benzothieno[3,2-b][1]benzothiophene-2,7-diylbis(oxy)]dibenzamide", "NC(=O)c1cccc(Oc2ccc3c(c2)sc2c4ccc(Oc5cccc(c5)C(N)=O)cc4sc32)c1"),
        ("[methanediylidenebis(azanylylidene-4,1-phenylene)]dimethanamine", "NCc1ccc(cc1)N=C=Nc1ccc(CN)cc1"),
        ("4,4'-(methanediylidenedinitrilo)dibenzoic acid", "OC(=O)c1ccc(cc1)N=C=Nc1ccc(cc1)C(=O)O"),
        ("tetramethyl 6,6',6'',6'''-(heptanedioyldinitrilo)tetrahexanoate", "COC(=O)CCCCCN(CCCCCC(=O)OC)C(=O)CCCCCC(=O)N(CCCCCC(=O)OC)CCCCCC(=O)OC"),
        ("2,2'-[3,8,14-triazabicyclo[8.3.1]tetradeca-1(14),10,12-triene-3,8-diylbis(methylene)]diphenol", "Oc1ccccc1CN1CCCCN(Cc2ccccc2O)Cc2cccc(C1)n2"),
        ("1,3-oxazol-3-ium-2-id-4-amine", "O1[C-]=[NH+]C(N)=C1"),
        ("3-(4-methoxypiperidin-1-yl)-1,2,3-oxadiazol-3-ium-2-id-5(2H)-imine", "COC1CCN(CC1)[N+]1=CC(=N)O[N-]1"),
        ("indiganuide methane", "[InH4-].C"),
        ("tert-butyl(methyl)(phenyl)silanide", "CC(C)(C)[Si-](C)c1ccccc1"),
        ("trimethylstannanide", "C[Sn-](C)C"),
        ("1,1,1,3,3,3-hexamethyltrisilan-2-ide", "C[Si](C)(C)[SiH-][Si](C)(C)C"),
        ("phenyl methylphosphonoiodidate", "CP(=O)(I)Oc1ccccc1"),
        ("2H-2lambda5,4-epoxy[1,3,2]benzodioxaphosphol-2-one", "O=P12Oc3cccc(O1)c3O2"),
        ("5H-5lambda4,11-methanodibenzo[b,f][1,4]thiazepine", "C1C2=Nc3ccccc3[SH]1c1ccccc12"),
        ("3,3'-[1,4-phenylenebis(4,1-phenylene[2,2'-bithiophene]-5',5-diyl)]dibenzamide", "NC(=O)c1cccc(c1)-c1ccc(s1)-c1ccc(s1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccc(s1)-c1ccc(s1)-c1cccc(c1)C(N)=O"),
        ("[1,1'-biphenyl]-4,4'-diylbis[(phenylazanediyl)[1,1'-biphenyl]-4',4-diyl] di(prop-2-enoate)", "C=CC(=O)Oc1ccc(cc1)-c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)-c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)-c1ccc(OC(=O)C=C)cc1"),
        ("{N-[(benzyloxy)carbonyl]-1-benzofuran-2-carboxamido}acetic acid", "OC(=O)CN(C(=O)OCc1ccccc1)C(=O)c1cc2ccccc2o1"),
        ("{N-[(oxolan-2-yl)methyl]-1,3-thiazole-2-sulfonamido}acetic acid", "OC(=O)CN(CC1CCCO1)S(=O)(=O)c1nccs1"),
        ("tert-butyl(phenyl)phosphinic iodide", "CC(C)(C)P(=O)(I)c1ccccc1"),
        ("3,3',3\'\',3\'\'\'-[oxybis(3,1-phenylenesulfonylnitrilo)]tetrapropanamide", "NC(=O)CCN(CCC(N)=O)S(=O)(=O)c1cccc(c1)Oc1cccc(c1)S(=O)(=O)N(CCC(N)=O)CCC(N)=O"),
        ("dimethyl (1,4-phenylenebis{1H-imidazo[4,5-b]pyridine-6,2-diyl[(2S)-pyrrolidine-2,1-diyl]carbonylmethylene})dicarbamate", "COC(=O)NCC(=O)N1CCC[C@H]1c1nc2ncc(cc2[nH]1)-c1ccc(cc1)-c1cnc2nc([nH]c2c1)[C@@H]1CCCN1C(=O)CNC(=O)OC"),
        ("2,2-difluoro-2lambda6,2'-spirobi[[1,3,2]benzodioxathiole]", "FS12(F)(Oc3ccccc3O1)Oc1ccccc1O2"),
        ("2-chloro-8,9,15,16-tetrahydrospiro[[6,17](azeno)benzo[b]pyrido[4,3-g][1,5,9]oxadiazacyclotridecine-7,1'-cyclopropane]", "Clc1cc2c3nc(nc2cn1)C1(CC1)CCOc1ccccc1CN3"),
        ("decahydro-5,7a-methanocyclohepta[6,7]azuleno[1,2-b]oxirene-2,2a,6,8,9,9a,11(1aH,3H)-heptol", "C1(CC23C(C1CCC2(C(C4C5C(O5)CC4(C(C3O)O)O)O)O)O)O"),
        ("1-methyl-1'-phenyl-1',2'-dihydro[4,4'-bipyridin]-1-ium", "C[n+]1ccc(cc1)C1=CCN(C=C1)c1ccccc1"),
        ("4',4',6',6'-tetrachloro-2'lambda5,4'lambda5,6'lambda5-spiro[[1,3,2]benzodioxaphosphole-2,2'-[1,3,5,2,4,6]triazatriphosphinine]", "ClP1(Cl)=NP(Cl)(Cl)=NP2(=N1)Oc1ccccc1O2"),
        ("4,4,6,6-tetrachloro-2lambda5,4lambda5,6lambda5-spiro[1,3,5,2,4,6-triazatriphosphinine-2,2'-[1,3,2]benzodioxaphosphole]", "ClP1(Cl)=NP(Cl)(Cl)=NP2(=N1)Oc1ccccc1O2"),
        ("N-ethylpropanamido acetate", "CCC(=O)N(CC)OC(C)=O"),
        ("(N-hydroxy-1H-imidazole-5-carboxamido)acetic acid", "OC(=O)CN(O)C(=O)c1c[nH]cn1"),
        ("pentyl phosphorodichloridodithioate", "CCCCCSP(=S)(Cl)Cl"),
        ("(S)-(1S)-1-chloroethane-1-sulfinamide", "C[C@H](Cl)[S@](=O)N"),
        ("1,4,5,6-tetrahydro-2,5-octanocyclopenta[b]pyrrol-6-ol", "OC1C2CC3=C1NC(=C3)CCCCCCCC2"),
        ("[(2S,3S)-3-methyl-2-(4-oxoquinazolin-3(4H)-yl)pentanamido]acetic acid", "OC(=O)CNC(=O)[C@H]([C@@H](C)CC)N1C=Nc2ccccc2C1=O"),
        ("(hexahydro-1H-4,7-methanoindene-3a,4-diyl)dimethanol", "OCC12CCCC1C1CCC2(C1)CO"),
        ("methyl 2,2-dimethyl-2,3-dihydro-1,4,2-oxazaborol-4-ium-2-uide-3-carboxylate", "O1[B-](C([NH+]=C1)C(=O)OC)(C)C"),
        ("1-{(S)-1-[(S)-4-methylbenzene-1-sulfinyl]ethane-1-sulfinyl}-4-methylbenzene", "Cc1ccc(cc1)[S@](=O)C(C)[S@@](=O)c1ccc(C)cc1"),
        ("(R)-N-ethyl-N-methylcyclohexanamine N-oxide", "CC[N@@+](C)([O-])C1CCCCC1"),
        ("(S)-(1R)-N-ethyl-N-methyl-1-phenylethan-1-amine N-oxide", "C[C@H](c1ccccc1)[N@@+](C)([O-])CC"),
        // 記述子のない炭素の中心があれば炭素
        ("(R)-N-ethyl-N-methyl-1-phenylethan-1-amine N-oxide", "C[C@H](c1ccccc1)[N+](C)([O-])CC"),
        ("1,10-dimethylhexahydro-1,10-ethanoimidazo[1,2-a:3,2-a']diimidazole-1,10-diium", "N12C34[N+](CC1)(CC[N+]3(CCN4CC2)C)C"),
        ("S-butyl (S)-(butan-2-yl)(phenyl)phosphinothioate", "CCCCS[P@](=O)(c1ccccc1)C(C)CC"),
        ("O-ethyl S-methyl S-propyl (S)-phosphorotrithioate", "CCO[P@](=S)(SC)SCCC"),
        ("dimethyl (ethane-1,2-diyl)bis[(S)-phenylphosphinite]", "[P@](OC)(C1=CC=CC=C1)CC[P@](OC)C1=CC=CC=C1"),
        ("(R)-methoxy(oxiranylmethoxy)(propyl)silane", "[Si@@H](OC)(OCC1OC1)CCC"),
        ("(S)-(1R)-N-ethyl-N-methyl-1-phenyl-N-propylethan-1-aminium", "C[C@H](c1ccccc1)[N@+](C)(CCC)CC"),
        ("ethyl methyl hydrogen (S)-phosphate", "O[P@](=O)(OCC)OC"),
        ("O-ethyl O-methyl O-hydrogen (R)-phosphorothioate", "CCO[P@](=S)(OC)O"),
        ("(ethane-1,2-diyl)bis[(R)-(2-methoxyphenyl)(phenyl)phosphane]", "[P@@](C1=C(C=CC=C1)OC)(C1=CC=CC=C1)CC[P@@](C1=C(C=CC=C1)OC)C1=CC=CC=C1"),
        ("(4S)-4-(4-phenylpiperazin-1-yl)-3H-pyrrolizin-4-ium", "C1CN(CCN1c1ccccc1)[N@+]12CC=CC1=CC=C2"),
        ("2,2',2\'\',2\'\'\'-{oxybis[methylene(4-phenylpyridine-6,2-diyl)methylenenitrilo]}tetraacetic acid", "OC(=O)CN(CC(=O)O)Cc1cc(cc(n1)COCc1cc(cc(n1)CN(CC(=O)O)CC(=O)O)-c1ccccc1)-c1ccccc1"),
        // 番号付きのエステルの基の立体は、同じ番号の酸の原子に移さない
        ("1-[(2S)-butan-2-yl] 4-methyl (2R)-2-chlorobutanedioate", "CC[C@H](C)OC(=O)[C@H](Cl)CC(=O)OC"),
        ("1-[(2S)-butan-2-yl] 4-methyl (2S)-2-chlorobutanedioate", "CC[C@H](C)OC(=O)[C@@H](Cl)CC(=O)OC"),
        // 同じ番号の酸が 2 つあるエステル
        ("4-ethyl 4-methyl 1-propyl piperidine-1,4,4-tricarboxylate", "CCCOC(=O)N1CCC(CC1)(C(=O)OC)C(=O)OCC"),
        ("1-ethyl 1-methyl 2-propyl cyclohexane-1,1,2-tricarboxylate", "CCCOC(=O)C1CCCCC1(C(=O)OC)C(=O)OCC"),
        ("2-deuterio 1-methyl benzene-1,2-dicarboxylate", "COC(=O)c1ccccc1C(=O)O[2H]"),
        ("cyclohexane-1,4-diylbis(methylene) bis(phosphate)", "[O-]P([O-])(=O)OCC1CCC(CC1)COP([O-])([O-])=O"),
        ("benzenetellurinyl trifluoroacetate", "FC(F)(F)C(=O)O[Te](=O)c1ccccc1"),
        // (Z) は括弧の中の N=N ではなく C=N
        ("N'-{(Z)-[5-(phenyldiazenyl)phenyl]methylidene}acetohydrazide", "CC(=O)N/N=C\\c1cccc(c1)N=Nc1ccccc1"),
        ("2-(1,4-dihydro-1,4-methanonaphthalene-9-carboxamido)acetic acid", "OC(=O)CNC(=O)C1C2C=CC1c1ccccc21"),
        ("2-(1,2,3,4-tetrahydro-1,4-methanonaphthalene-9-sulfonamido)acetic acid", "OC(=O)CNS(=O)(=O)C1C2CCC1c1ccccc21"),
        ("2-[8-oxo-1,5,6,8-tetrahydro-2H-1,5-methanopyrido[1,2-a][1,5]diazocine-3(4H)-carboxamido]acetic acid", "OC(=O)CNC(=O)N1CC2CC(C1)c1cccc(=O)n1C2"),
        ("2-(9,10,10-trioxo-9,10-dihydro-10lambda6-thioxanthene-3-carboxamido)ethanol", "OCCNC(=O)c1ccc2c(c1)S(=O)(=O)c1ccccc1C2=O"),
        ("hexahydro-2H-9a,4-(epoxymethano)cyclohepta[b]pyran-3,3,4-tricarbonitrile", "C1CCC2C3(CC1)OCC(C2(CO3)C#N)(C#N)C#N"),
        ("7,8,9,11,12,13,15,16-octahydro-14,17-ethenocyclopenta[a]phenanthrene-3,17(6H)-diol", "Oc1ccc2c(c1)CCC1C2CCC2C13CCC2(O)C=C3"),
        ("4,4'-{ethane-1,2-diylbis[(2-sulfo-1,4-phenylene)oxy]}diphenol", "Oc1ccc(cc1)Oc1ccc(CCc2ccc(Oc3ccc(O)cc3)cc2S(O)(=O)=O)c(c1)S(O)(=O)=O"),
        ("1,2-phenylene bis[methyl(phenyl)phosphinate]", "CP(=O)(Oc1ccccc1OP(C)(=O)c1ccccc1)c1ccccc1"),
        ("7-(9,9'-spirobi[fluoren]-2-yl)-9,9'-spirobi[fluoren]-2-amine", "Nc1ccc2-c3ccc(cc3C3(c2c1)c1ccccc1-c1ccccc13)-c1ccc2-c3ccccc3C3(c2c1)c1ccccc1-c1ccccc13"),
        ("2,2'-[1,4-dioxane-2,5-diylbis(methyleneoxy)]di(ethane-1-sulfonic acid)", "C1C(OCC(O1)COCCS(=O)(=O)O)COCCS(=O)(=O)O"),
        ("2,2',2'',2'''-[(5-methyl-1,3-phenylene)dinitrilo]tetraacetic acid", "Cc1cc(cc(c1)N(CC(O)=O)CC(O)=O)N(CC(O)=O)CC(O)=O"),
        ("8-phenyl-3,4-dihydro-2H-1,4-ethano[1,5]naphthyridin-6-amine", "Nc1cc(c2ccccc2)c2N3CCC(CC3)c2n1"),
        ("hexahydro-1H-4,7-methanoindene-3a,4-dicarboxylic acid", "OC(=O)C12CCC(C1)C1C2(CCC1)C(O)=O"),
        ("butyl(tridecyl)silane", "CCCC[SiH2]CCCCCCCCCCCCC"),
        ("bis[2-(2-methoxyethoxy)ethyl] dicarbonate", "COCCOCCOC(=O)OC(=O)OCCOCCOC"),
        ("propane-1,3-diyl bis(hydrogen methylphosphonate)", "CP(O)(=O)OCCCOP(C)(O)=O"),
        ("phenyl hydrogen phosphorobromidate", "OP(Br)(=O)Oc1ccccc1"),
        ("6,6'-dimethyl-3H,3'H-[2,2'-bi-1-benzofuranylidene]-3,3'-dione", "Cc1ccc2C(=O)C(Oc2c1)=C1Oc2cc(C)ccc2C1=O"),
    ] {
        same(n, s);
    }
}

#[test]
fn esters_of_anionic_rings_and_counted_ester_anions() {
    for (n, s) in [
        ("methyl piperidin-1-ide-4-carboxylate", "COC(=O)C1CC[N-]CC1"),
        ("dimethyl [2,2'-bipiperidine]-1,1'-diide-4,4'-dicarboxylate", "COC(=O)C1CC[N-]C(C1)C1CC(CC[N-]1)C(=O)OC"),
        ("bis(1-methylpyridin-1-ium) bis(methyl sulfite)", "C[n+]1ccccc1.C[n+]1ccccc1.COS([O-])=O.COS([O-])=O"),
        ("3-[N-(2-phenylethyl)pyrazinecarboxamido]propanoic acid", "OC(=O)CCN(CCc1ccccc1)C(=O)c1cnccn1"),
        ("sodium hydrogen dithionate", "[Na+].OS(=O)(=O)S(=O)(=O)[O-]"),
    ] {
        same(n, s);
    }
}

#[test]
fn hydrogen_halides_and_diborane() {
    for (n, s) in [
        ("hydrogen chloride", "Cl"),
        ("pyridine hydrogen chloride", "c1ccncc1.Cl"),
        ("potassium hydrogen fluoride", "[K+].[F-].F"),
        ("tetramethyldiborane(4)", "CB(C)B(C)C"),
        ("hypodiboric acid", "OB(O)B(O)O"),
    ] {
        same(n, s);
    }
}

#[test]
fn radicals_on_heavier_atoms() {
    for (n, s) in [
        ("phenylstannylidyne", "[Sn]c1ccccc1"),
        ("phenylplumbylidene", "[PbH]c1ccccc1"),
        ("phenylphosphanylidene", "[P]c1ccccc1"),
        ("diphenylphosphanyl", "c1ccccc1[P]c1ccccc1"),
    ] {
        same(n, s);
    }
}

#[test]
fn locants_with_primes() {
    for (n, s) in [
        ("N1,N'1-diethyl-N''1-methylethane-1,1,1,2-tetramine", "CCNC(CN)(NC)NCC"),
        ("[4,4'-biquinoline]-4a,4'a(5H,5'H)-dicarboxylic acid", "N1=CC=C(C2(CC=CC=C12)C(=O)O)C1=CC=NC2=CC=CCC12C(=O)O"),
    ] {
        same(n, s);
    }
}

#[test]
fn counted_cations_and_acid_salts() {
    for (n, s) in [
        ("bis(chloropalladium(1+)) sulfate", "Cl[Pd+].Cl[Pd+].[O-]S(=O)(=O)[O-]"),
        ("dipotassium bis(triethyl silicate)", "[K+].[K+].CCO[Si](OCC)(OCC)[O-].CCO[Si](OCC)(OCC)[O-]"),
        // 酸の水素はリンごとに 1 つずつ
        ("disodium dihydrogen (1-hydroxyethane-1,1-diyl)bis(phosphonate)", "CC(O)(P(=O)(O)[O-])P(=O)(O)[O-].[Na+].[Na+]"),
        ("sodium trihydrogen methylenebis(phosphonate)", "OP(=O)(O)CP(=O)(O)[O-].[Na+]"),
        ("2,2'-dimethyl-2,2'-dioxo-2,2',3,3'-tetrahydro-1H,1'H-1,1'-bi-2lambda5-benzophosphole", "CP1(=O)Cc2ccccc2C1C1c2ccccc2CP1(C)=O"),
        ("2,2',6,6'-tetramethyl[4,4'-bi-1lambda4-thiopyran]-1,1'-bis(ylium)", "CC1=CC(=CC(=[S+]1)C)C2=CC(=[S+]C(=C2)C)C"),
    ] {
        same(n, s);
    }
}

/// 中央の環に 3 つ以上つながったスピロ (P-24.7)
#[test]
fn branched_polyspiro() {
    for (n, s) in [
        ("trispiro[[1,3,5]trithiane-2,2':4,2'':6,2'''-tris(bicyclo[2.2.1]heptane)]", "C1CC2CC1CC21SC2(CC3CCC2C3)SC2(CC3CCC2C3)S1"),
        ("trispiro[bis(cyclohexane)-1,2':6',1''-[1,5]dithiocane-4',2'''-indene]", "C1CCCCC12SCCC1(CCCCC1)SC1(C2)C=c2ccccc2=C1"),
        ("trispiro[cyclohexane-1,2'-[1,5]dithiocane-6',1''-cyclopentane-4',2'''-indene]", "C1CCCCC12SCCC1(CCCC1)SC1(C2)C=c2ccccc2=C1"),
    ] {
        same(n, s);
    }
}

/// 質量数を書いた無機イオンと小さい分子
#[test]
fn isotopic_ions() {
    for (n, s) in [
        ("sodium (18F)fluoride", "[Na+].[18F-]"),
        ("sodium (123I)iodide", "[Na+].[123I-]"),
        ("potassium (14C)cyanide", "[K+].[14C-]#N"),
        ("disodium (18O)sulfate", "[Na+].[Na+].[18O-]S(=O)(=O)[O-]"),
        ("calcium bis[(18F)fluoride]", "[Ca+2].[18F-].[18F-]"),
        ("(11C)carbon dioxide", "O=[11C]=O"),
        ("(13N)dinitrogen", "[13N]#N"),
        ("2,3-dihydro(2,3-2H2,15N)-1H-indole", "[2H]C1C([2H])c2ccccc2[15NH]1"),
        ("1-methyl(4-3H)-1H-1,2,3-triazole", "[3H]c1cn(C)nn1"),
        ("(O-2H)acetic acid", "CC(=O)O[2H]"),
        ("(N-2H2)aniline", "[2H]N([2H])c1ccccc1"),
        ("(N-2H1)acetamide", "CC(=O)N[2H]"),
        ("sodium (2H,18O)hydroxide", "[Na+].[2H][18O-]"),
        ("deuterium oxide", "[2H]O[2H]"),
        ("deuterium chloride", "[2H]Cl"),
    ] {
        same(n, s);
    }
}

/// 環の橋 (P-25.4.2.1.3, .5) と、CAS の書き方。
#[test]
fn ring_bridges() {
    for (name, smiles) in [
        ("9,10-dihydro-9,10-[1,2]benzenoanthracene", "c1ccc2c(c1)C1c3ccccc3C2c2ccccc12"),
        ("9,10-dihydro-9,10[1',2']-benzenoanthracene", "c1ccc2c(c1)C1c3ccccc3C2c2ccccc12"),
        ("9,10-dihydro-9,10-[1,2]benzenoanthracene-13-carboxylic acid", "OC(=O)c1cccc2c1C1c3ccccc3C2c2ccccc12"),
        ("9,10,11,15-tetrahydro-9,10[3',4']-furanoanthracene-12,14-dione", "O=C1OC(=O)C2C1C1c3ccccc3C2c2ccccc12"),
        ("13-methyl-9,10,11,15-tetrahydro-9,10-[3,4]epipyrroloanthracene-12,14-dione", "CN1C(=O)C2C(C1=O)C1c3ccccc3C2c2ccccc12"),
        ("10,5-[2,3]furanobenzo[g]quinoline", "N1=CC=CC2=C3C4=C(C(=C12)C=1OC=CC31)C=CC=C4"),
    ] {
        same(name, smiles);
    }
}

/// 枝分かれした連結基の乗法名 (P-15.3.2.4)。
#[test]
fn branched_linkers() {
    for (name, smiles) in [
        ("{ethane-1,2-diylbis[nitrilobis(methylene)]}tetrakis(phosphonic acid)", "OP(O)(=O)CN(CP(O)(O)=O)CCN(CP(O)(O)=O)CP(O)(O)=O"),
        ("5,5',5'',5'''-{ethane-1,2-diylbis[nitrilobis(methylene)]}tetra(quinolin-8-ol)", "c1cnc2c(O)ccc(CN(Cc3ccc(O)c4ncccc34)CCN(Cc3ccc(O)c4ncccc34)Cc3ccc(O)c4ncccc34)c2c1"),
        ("2,2',2'',2'''-{ethane-1,2-diylbis[oxy(benzene-5,1,3-triyl)]}tetraacetic acid", "OC(=O)Cc1cc(CC(=O)O)cc(OCCOc2cc(CC(=O)O)cc(CC(=O)O)c2)c1"),
        ("{oxybis[benzene-5,1,3-triylbis(methylene)]}tetrakis(phosphonic acid)", "OP(O)(=O)Cc1cc(CP(O)(O)=O)cc(Oc2cc(CP(O)(O)=O)cc(CP(O)(O)=O)c2)c1"),
    ] {
        same(name, smiles);
    }
}

/// 飽和した環の環集合の不飽和語尾 (P-31.1.7)。
#[test]
fn unsaturated_ring_assemblies() {
    for (name, smiles) in [
        ("[1,1'-bi(cyclohexane)]-1,2'-diene", "C1=C(CCCC1)C1C=CCCC1"),
        ("[1,1'-bi(cyclohexan)]-1(6),1'-dien-2-ol", "OC1CCCC=C1C1=CCCCC1"),
        ("2,2'-spirobi[bicyclo[2.2.1]heptane]-5,5'-diene", "C12C3(CC(C=C1)C2)C1C=CC(C3)C1"),
        ("[2,2'-bi(bicyclo[2.2.2]octane)]-5,5'-diene", "C1C2CCC(C=C2)C1C1CC2CCC1C=C2"),
        ("[1,1'-bi(cyclohexan)]-3'-en-4-yl acetate", "CC(=O)OC1CCC(CC1)C1CCC=CC1"),
        ("[1,1':4',1''-tercyclohexane]-1',2-diene", "C1=CC(CCC1)C1=CCC(CC1)C1CCCCC1"),
    ] {
        same(name, smiles);
    }
}

/// 水素を書いた `pentahydrogen tetraphosphate` は四リン酸、`tetraphosphate` だけならリン酸イオン 4 つのまま。
#[test]
fn polyphosphates() {
    let p = |n: &str| name2struct::parse(n).unwrap().to_smiles().unwrap();
    assert_eq!(p("methyl pentahydrogen tetraphosphate").matches('P').count(), 4);
    assert!(!p("methyl pentahydrogen tetraphosphate").contains('.'));
    assert_eq!(p("tetraphosphate").matches('.').count(), 3);
}

/// ポリリン酸のエステルの番号 (P-67.2.2.1)。基自身のロカントは変えない。
#[test]
fn located_polyphosphate_esters() {
    let p = |n: &str| name2struct::parse(n).unwrap().to_smiles().unwrap();
    assert_eq!(p("1,1-dimethyl dihydrogen diphosphate"), "O(P(=O)(OC)OP(=O)(O)O)C");
    assert_eq!(p("1-ethyl 3-methyl dihydrogen diphosphate"), "O(P(=O)(O)OP(=O)(OC)O)CC");
    assert_eq!(p("disodium 1,3-dimethyl diphosphate"), "O(P(=O)([O-])OP(=O)(OC)[O-])C.[Na+].[Na+]");
    assert_eq!(p("1,3-dimethylbutyl trihydrogen diphosphate"), "O(P(=O)(O)OP(=O)(O)O)C(CC(C)C)C");
}

/// 混合物の成分でも `1,3-phenylene` のエステルを読む。
#[test]
fn phenylene_esters_in_mixtures() {
    same("1,3-phenylene diacetate; methanol", "CC(=O)Oc1cccc(OC(C)=O)c1.CO");
    same("methane; 1,3-phenylene bis(dimethylphosphinite); 1,4-phenylene diacetate", "C.CP(C)Oc1cccc(OP(C)C)c1.CC(=O)Oc1ccc(OC(C)=O)cc1");
}

/// ホウ素の酸の置き換え (P-68.1.4.1) と、PubChem のロカントのないメチル。
#[test]
fn boron_acid_analogues() {
    for (name, smiles) in [
        ("dimethylborinothioic acid", "CB(C)S"),
        ("S-ethyl O-methyl hydrogen borothioate", "COB(O)SCC"),
        ("trimethyl borotrithioate", "CSB(SC)SC"),
        ("B,N-dimethylboronamidic acid", "CB(O)NC"),
        ("B-methylboronamidic acid", "CB(O)N"),
        ("ethylboronochloridic acid", "CCB(O)Cl"),
        ("2-nitrophenyl borodichloridate", "ClB(Cl)Oc1ccccc1[N+](=O)[O-]"),
        ("N-[(4-phenylphenyl)methyl]-methylboronamidic acid", "CB(O)NCc1ccc(cc1)c1ccccc1"),
        ("N-benzyl-methyl-N-propylboronamidic acid", "CB(O)N(CCC)Cc1ccccc1"),
        ("N-dimethyl-N-phenylboronamidic acid", "CB(O)N(C)c1ccccc1"),
    ] {
        same(name, smiles);
    }
}

/// 縮合したグアニジンの番号 (P-66.4.1.2.2)。CAS の N, N' は両端の窒素。
#[test]
fn condensed_guanidines() {
    for (name, smiles) in [
        ("N'1-ethyl-N1,N1-diphenylimidodicarbonimidic diamide", "CCN=C(N(c1ccccc1)c1ccccc1)NC(=N)N"),
        ("N1,N3-diphenylimidodicarbonimidic diamide", "N=C(Nc1ccccc1)NC(=N)Nc1ccccc1"),
        ("2-methylimidodicarbonimidic diamide", "NC(=N)N(C)C(=N)N"),
        ("N,N-dimethylimidodicarbonimidic diamide", "CN(C)C(=N)NC(=N)N"),
        ("N-butyl-N'-phenylimidodicarbonimidic diamide", "CCCCNC(=N)NC(=N)Nc1ccccc1"),
        ("1,1-dimethylbiguanide", "CN(C)C(=N)NC(=N)N"),
    ] {
        same(name, smiles);
    }
}

/// 橋の酸素を替えたポリリン酸 (P-67.2.2.2) と酸ハロゲン化物・アミド (P-67.2.3, P-67.2.4)。
#[test]
fn bridged_polyphosphates() {
    for (name, smiles) in [
        ("2-imidodiphosphoric acid", "OP(=O)(O)NP(=O)(O)O"),
        ("2,4-diimidotriphosphoric acid", "OP(=O)(O)NP(=O)(O)NP(=O)(O)O"),
        ("tetraethyl 2-thiodiphosphate", "CCOP(=O)(OCC)SP(=O)(OCC)OCC"),
        ("5-methyl tetrahydrogen 2-imidotriphosphate", "COP(=O)(O)OP(=O)(O)NP(=O)(O)O"),
        ("1-methyl tetrahydrogen 2-imidotriphosphate", "COP(=O)(O)NP(=O)(O)OP(=O)(O)O"),
        ("disodium dihydrogen 2-imidodiphosphate", "OP(=O)([O-])NP(=O)([O-])O.[Na+].[Na+]"),
        ("diphosphoric tetrachloride", "ClP(=O)(Cl)OP(=O)(Cl)Cl"),
        ("2-thiodiphosphoric tetraamide", "NP(=O)(N)SP(=O)(N)N"),
        ("N1,N1,N3-trimethyldiphosphoric tetraamide", "CN(C)P(=O)(N)OP(=O)(N)NC"),
    ] {
        same(name, smiles);
    }
}

/// 二炭酸の類縁体 (P-65.2.3.1.2, P-66.1.6)。CAS・ChemDraw の書き方も。
#[test]
fn dicarbonic_analogues() {
    for (name, smiles) in [
        ("di-tert-butyl 2-methyl-2-imidodicarbonate", "CN(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
        ("tert-butyl hydrogen 2-imidodicarbonate", "OC(=O)NC(=O)OC(C)(C)C"),
        ("1,3-bis(1,1-dimethylethyl) 2-(2-propyn-1-yl)imidodicarbonate", "C#CCN(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
        ("Di-tert-butyl[2-bromophenyl]imidodicarbonate", "CC(C)(C)OC(=O)N(c1ccccc1Br)C(=O)OC(C)(C)C"),
        ("Imidodicarbonic acid, 2-ethyl-, 1,3-bis(1,1-dimethylethyl) ester", "CCN(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
        ("Imidodicarbonic diamide, N-butyl-N'-phenyl-", "CCCCNC(=O)NC(=O)Nc1ccccc1"),
        ("N3-methyl-2-imido-1-thiodicarbonic diamide", "CNC(=O)NC(N)=S"),
        ("N1,N1,N3,N3-tetramethyldicarbonic diamide", "CN(C)C(=O)OC(=O)N(C)C"),
        ("2-dithioperoxy-1,3-dithiodicarbonic diamide", "NC(=S)SSC(N)=S"),
        ("N,N'-diphenylthioperoxydicarbonic diamide", "S=C(Nc1ccccc1)SSC(=S)Nc1ccccc1"),
        ("N-(4-chlorophenyl)triimidodicarbonic diamide", "NC(=N)NC(=N)Nc1ccc(Cl)cc1"),
    ] {
        same(name, smiles);
    }
}

/// 酸の接頭語 (P-65.1.7.2.2, P-65.2.1.5, P-65.5.4)。
#[test]
fn acid_prefixes() {
    for (name, smiles) in [
        ("2-carbonocyanidoyl-5-methylbenzoyl chloride", "Cc1ccc(C(=O)C#N)c(c1)C(=O)Cl"),
        ("4-(carbonochloridimidoyl)benzoic acid", "N=C(Cl)c1ccc(cc1)C(=O)O"),
        ("4-(C,N-dihydroxycarbonimidoyl)benzoic acid", "ON=C(O)c1ccc(cc1)C(=O)O"),
        ("4-(N-hydroxy-C-methylcarbonimidoyl)benzoic acid", "ON=C(C)c1ccc(cc1)C(=O)O"),
        ("4-(dimethoxyphosphoroselenoyl)benzoic acid", "COP(=[Se])(OC)c1ccc(cc1)C(=O)O"),
    ] {
        same(name, smiles);
    }
}

/// 環のアシル基でつなぐ倍数命名 (P-65.1.7.4.2)。
#[test]
fn ring_acyl_linkers() {
    for (name, smiles) in [
        ("2,2'-[[1,1'-biphenyl]-4,4'-dicarbonylbis(azanediyl)]diacetic acid", "OC(=O)CNC(=O)c1ccc(cc1)-c1ccc(cc1)C(=O)NCC(=O)O"),
        ("2,2'-[1,3-thiazole-2,4-dicarbonylbis(azanediyl)]diacetic acid", "OC(=O)CNC(=O)c1nc(cs1)C(=O)NCC(=O)O"),
        ("1,1'-(benzene-1,3-dicarbonyl)di(piperidin-4-ol)", "OC1CCN(CC1)C(=O)c1cccc(c1)C(=O)N1CCC(O)CC1"),
        ("2,2',2'',2'''-(cyclohexane-1,4-dicarbonyldinitrilo)tetrapropanoic acid", "CC(C(=O)O)N(C(C)C(=O)O)C(=O)C1CCC(CC1)C(=O)N(C(C)C(=O)O)C(C)C(=O)O"),
    ] {
        same(name, smiles);
    }
}

/// 硫黄・リンのイミド酸とチオ酸のアシル基 (P-65.3.2.2.2, P-66.4.1.3)。
#[test]
fn sulfur_phosphorus_acyl_prefixes() {
    for (name, smiles) in [
        ("4-(N-methylbenzenesulfinimidoyl)benzoic acid", "CN=S(c1ccccc1)c1ccc(cc1)C(=O)O"),
        ("4-(S-methoxysulfinimidoyl)benzoic acid", "COS(=N)c1ccc(cc1)C(=O)O"),
        ("2-(ethanesulfonodiimidoylamino)benzoic acid", "CCS(=N)(=N)Nc1ccccc1C(=O)O"),
        ("4-(P,P-dimethyl-N-phenylphosphinimidoyl)benzoic acid", "CP(C)(=Nc1ccccc1)c1ccc(cc1)C(=O)O"),
        ("4-(P,P-dimethoxyphosphorimidoyl)benzoic acid", "COP(=N)(OC)c1ccc(cc1)C(=O)O"),
    ] {
        same(name, smiles);
    }
}

/// 二核の酸とその誘導体 (P-65.5.3.2, P-67.2)。
#[test]
fn dinuclear_acids() {
    for (name, smiles) in [
        ("tetraethyl diborate", "CCOB(OCC)OB(OCC)OCC"),
        ("hexaphenyl disilicate", "c1ccccc1O[Si](Oc1ccccc1)(Oc1ccccc1)O[Si](Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1"),
        ("diarsoric acid", "O[As](=O)(O)O[As](=O)(O)O"),
        ("trisulfuric acid", "OS(=O)(=O)OS(=O)(=O)OS(=O)(=O)O"),
        ("disulfuric dichloride", "ClS(=O)(=O)OS(Cl)(=O)=O"),
        ("2-methyl-2-imidodisulfuric diamide", "CN(S(N)(=O)=O)S(N)(=O)=O"),
        ("2-imidodicarbonic dichloride", "O=C(Cl)NC(=O)Cl"),
        ("sulfuric diamide", "NS(N)(=O)=O"),
    ] {
        same(name, smiles);
    }
}

/// `bis(olate)` (P-72.2.2.2.2) と `tellurolate`。
#[test]
fn bis_olate() {
    same("disodium benzene-1,2-bis(olate)", "[Na+].[Na+].[O-]c1ccccc1[O-]");
    same("benzene-1,2-diolate", "[O-]c1ccccc1[O-]");
    same("benzene-1,2-bis(tellurolate)", "[Te-]c1ccccc1[Te-]");
}

/// カルコゲン原子の鎖をもつ接尾語 (P-63.4.2.1, P-65.1.5.3, P-65.6.3.2.2)。
#[test]
fn thioperoxo_suffixes() {
    for (name, smiles) in [
        ("methane-SO-thioperoxol", "CSO"),
        ("propane-1-OS-thioperoxol", "CCCOS"),
        ("ethanedithioperoxol", "CCSS"),
        ("benzene-1,2-bis(dithioperoxol)", "SSc1ccccc1SS"),
        ("ethane(thioperoxoic) OS-acid", "CC(=O)OS"),
        ("benzenecarbo(thioperoxoic) SO-acid", "O=C(SO)c1ccccc1"),
        ("ethane(dithioperoxoic) acid", "CC(=O)SS"),
        ("SO-methyl benzenecarbo(thioperoxoate)", "COSC(=O)c1ccccc1"),
        ("OS-ethyl ethanesulfono(thioperoxoate)", "CCSOS(=O)(=O)CC"),
        ("OS,OS-dimethyl butanebis(thioperoxoate)", "CSOC(=O)CCC(=O)OSC"),
        ("methyl benzenecarbo(dithioperoxo)thioate", "CSSC(=S)c1ccccc1"),
        ("O-ethyl SS-methyl carbono(dithioperoxoate)", "CCOC(=O)SSC"),
        ("O-ethyl O'-methyl 2-dithioperoxy-1,3-dithiodicarbonate", "CCOC(=S)SSC(=S)OC"),
        ("methyl dimethylcarbamo(dithioperoxo)thioate", "CSSC(=S)N(C)C"),
    ] {
        same(name, smiles);
    }
}

/// アミン・イミンの陰イオン (P-72.2.2.2.3) と、窒素側で書いたシアン酸の塩。
#[test]
fn aminides_and_isocyanate_salts() {
    for (name, smiles) in [
        ("N-methylmethanaminide", "C[N-]C"),
        ("ethane-1,2-bis(aminide)", "[NH-]CC[NH-]"),
        ("diphenylmethaniminide", "[N-]=C(c1ccccc1)c1ccccc1"),
        ("potassium isocyanate", "[K+].[N-]=C=O"),
        ("calcium diisothiocyanate", "[Ca+2].[N-]=C=S.[N-]=C=S"),
        ("phenyl isocyanate", "O=C=Nc1ccccc1"),
        ("1,2-phenylene bis(4-aminobutanoate) dihydrochloride", "Cl.Cl.NCCCC(=O)Oc1ccccc1OC(=O)CCCN"),
    ] {
        same(name, smiles);
    }
    assert!(name2struct::parse("toluene diisocyanate").is_err());
}

/// アミドラゾンとヒドラジジン (P-66.4.2, P-66.4.3)
#[test]
fn hydrazonamides_and_imidohydrazides() {
    for (name, smiles) in [
        ("ethanehydrazonamide", "CC(N)=NN"),
        ("N-methylbenzenecarbohydrazonamide", "CNC(=NN)c1ccccc1"),
        ("N'-methylbenzenecarbohydrazonamide", "CNN=C(N)c1ccccc1"),
        ("N''-methylbenzenecarbohydrazonamide", "CNN=C(N)c1ccccc1"),
        ("ethanimidohydrazide", "CC(=N)NN"),
        ("N''-ethyl-N-methyl-N'-phenylbenzenecarboximidohydrazide", "CCN=C(N(C)Nc1ccccc1)c1ccccc1"),
        ("butanehydrazonohydrazide", "CCCC(=NN)NN"),
        ("ethanedihydrazonamide", "NC(=NN)C(N)=NN"),
        ("N'1,N'4-dimethylbenzene-1,4-dicarbohydrazonamide", "NC(=NNC)c1ccc(cc1)C(N)=NNC"),
        ("carbonohydrazonic diamide", "NC(N)=NN"),
        ("hydrazinecarboximidohydrazide", "NNC(=N)NN"),
        ("hydrazinecarbohydrazonohydrazide", "NNC(=NN)NN"),
        ("benzenesulfonimidohydrazide", "O=S(=N)(NN)c1ccccc1"),
    ] {
        same(name, smiles);
    }
}

/// アミド・ヒドラジドの名前の e を o に変えた接頭語。N は CO の隣、N' は結合点 (ヒドラジド)
#[test]
fn amide_and_hydrazide_prefixes() {
    for (name, smiles) in [
        ("4-acetohydrazidobenzoic acid", "OC(=O)c1ccc(cc1)NNC(C)=O"),
        ("4-(N-ethylacetohydrazido)benzene-1-sulfonic acid", "OS(=O)(=O)c1ccc(cc1)NN(CC)C(C)=O"),
        ("4-(N'-methylacetohydrazido)benzoic acid", "OC(=O)c1ccc(cc1)N(C)NC(C)=O"),
        ("4-(2-methylbenzohydrazido)benzoic acid", "OC(=O)c1ccc(cc1)NNC(=O)c1ccccc1C"),
        ("(hydrazinecarbohydrazido)acetic acid", "OC(=O)CNNC(=O)NN"),
        ("4-(pyridine-4-carbothioamido)benzoic acid", "OC(=O)c1ccc(cc1)NC(=S)c1ccncc1"),
        ("4-(N'-methylethanimidamido)benzoic acid", "OC(=O)c1ccc(cc1)NC(C)=NC"),
        ("2-(N-methylmethanesulfonimidamido)benzoic acid", "OC(=O)c1ccccc1N(C)S(C)(=O)=N"),
        ("(4-chloro-N-methylbenzene-1-sulfonamido)acetic acid", "OC(=O)CN(C)S(=O)(=O)c1ccc(Cl)cc1"),
        ("2-[N-(4-methylphenyl)-3,5-dimethyl-1,2-oxazole-4-sulfonamido]acetamide", "NC(=O)CN(c1ccc(C)cc1)S(=O)(=O)c1c(C)noc1C"),
        ("2-[N-(4-methoxyphenyl)3,5-dimethyl-1H-pyrazole-4-sulfonamido]acetamide", "NC(=O)CN(c1ccc(OC)cc1)S(=O)(=O)c1c(C)n[nH]c1C"),
        ("4-(N,5-dimethylisoxazole-3-carboxamido)butanoic acid", "OC(=O)CCCN(C)C(=O)c1cc(C)on1"),
        ("3-(N-tert-butyl-4-ethylpiperidin-2-ide-4-carboxamido)propanoic acid", "OC(=O)CCN(C(C)(C)C)C(=O)C1(CC)CCN[CH-]C1"),
        ("4-(methylnitramido)benzoic acid", "OC(=O)c1ccc(cc1)N(C)[N+](=O)[O-]"),
        ("N,N'-(ethane-1,2-diyl)bis(N-methylnitrous amide)", "CN(N=O)CCN(C)N=O"),
        ("diacetic butanedioic dianhydride", "CC(=O)OC(=O)CCC(=O)OC(C)=O"),
        ("bis(chloroacetic) butanedioic dianhydride", "ClCC(=O)OC(=O)CCC(=O)OC(=O)CCl"),
        ("triacetic benzene-1,3,5-tricarboxylic trianhydride", "CC(=O)OC(=O)c1cc(C(=O)OC(C)=O)cc(c1)C(=O)OC(C)=O"),
        ("benzoic telluroanhydride", "O=C(c1ccccc1)[Te]C(=O)c1ccccc1"),
        ("acetic diselenoperoxyanhydride", "CC(=O)[Se][Se]C(C)=O"),
        ("cyclohexanetellone", "C1CCCCC1=[Te]"),
        ("benzenecarbotelluraldehyde", "c1ccccc1C=[Te]"),
        ("4-methylbenzenecarbotelluroamide", "Cc1ccc(cc1)C(N)=[Te]"),
        ("N'-phenylmethanesulfinimidamide", "CS(N)=Nc1ccccc1"),
        ("methanesulfinohydrazonohydrazide", "CS(NN)=NN"),
        ("dimethylphosphinic diphenylphosphinic anhydride", "CP(C)(=O)OP(=O)(c1ccccc1)c1ccccc1"),
        ("bis(4-chlorophenyl)phosphinic anhydride", "O=P(c1ccc(Cl)cc1)(c1ccc(Cl)cc1)OP(=O)(c1ccc(Cl)cc1)c1ccc(Cl)cc1"),
        ("acetic methanesulfinic anhydride", "CC(=O)OS(C)=O"),
        ("phenyl N-phenylbenzenecarboximidotelluroate", "c1ccccc1[Te]C(=Nc1ccccc1)c1ccccc1"),
        ("Se-methyl benzenecarboselenothioate", "C[Se]C(=S)c1ccccc1"),
        ("S-methyl benzenecarboselenothioate", "CSC(=[Se])c1ccccc1"),
        ("methyl N,N'-dimethylcarbamimidoselenoate", "CNC(=NC)[Se]C"),
        // 縮合環の内部の炭素: 前の番号 (10b, 13a) と今の番号 (3a1)
        ("10b,10c-dimethyl-10b,10c-dihydropyrene", "C1=CC=C2C=CC3=CC=CC4=CC=C1C2(C34C)C"),
        ("3a1-methyldodecahydro-1H-phenalene", "C1CCC2CCCC3CCCC1C23C"),
        ("9b-methyldodecahydro-1H-phenalene", "C1CCC2CCCC3CCCC1C23C"),
        ("(3a1S)-3a1-methyl-3a1H-phenalene", "C1=CC=C2C=CC=C3C=CC=C1C23C"),
        // 橋頭を前の番号で書いた名前は、橋の原子も前の番号の順 (methano が 10 位)
        (
            "5a,6-dihydroxy-2,5,11,11-tetramethyldecahydro-6,9-(epoxyethano)-8,9b-methanobenzo[cd]azulene-7,10(2H)-dione",
            "CC1CCC2C(CC3C24C1(C5(C(=O)C(C3C(CO5)(C)C)C4=O)O)O)C",
        ),
        ("10b,10c-dimethyl-5,9-dihydro-4H-pyrene", "C1=CC=C2CCC3C=CC=C4CC=C1C2(C34C)C"),
        ("6a,12c-dihydroperylene", "C=1C=CC2=CC=CC3C4=CC=CC5=CC=CC(=C45)C1C23"),
        ("12b,12c-dihydrobenzo[a]pyrene", "C=12C(=CC3=CC=C4C=CC=C5C=CC1C3C45)C=CC=C2"),
        ("N-(4l5-dinaphtho[2,1-d:1',2'-f][1,3,2]dioxaphosphepin-4-ylidene)methanesulfonamide", "CS(=O)(=O)N=P1OC2=C(C3=C(O1)C=CC1=CC=CC=C31)C1=CC=CC=C1C=C2"),
        // 立体だけが違う二つの置換基を持つ中心
        ("(r)-[(2R)-butan-2-yl][(2S)-butan-2-yl](phenyl)phosphane", "[P@@]([C@H](C)CC)([C@@H](C)CC)C1=CC=CC=C1"),
        // 環の二重結合は E/Z の位置番号から始まる
        ("(5Z,7Z,9Z)-benzo[8]annulene-7-carboxylic acid", "C1=CC=C2/C=C\\C(C(=O)O)=C\\C=C/C2=C1"),
        ("benzo[8]annulene", "c1ccc2C=CC=CC=Cc2c1"),
        ("1H-cyclopenta[8]annulene", "C1C=CC2=C1C=CC=CC=C2"),
        ("decahydro-1H-cyclopenta[8]annulen-3-ol", "OC1CCC2C1CCCCCC2"),
        // 続けて書いた phenylmethoxy は、N の基や 1 位の位置番号の後でも一つの基 (PubChem)
        ("4-(N'-phenylmethoxycarbonylcarbamimidoyl)benzoic acid", "OC(=O)c1ccc(cc1)C(N)=NC(=O)OCc1ccccc1"),
        ("4-(N-phenylmethoxycarbonylcarbamoyl)benzoic acid", "OC(=O)c1ccc(cc1)C(=O)NC(=O)OCc1ccccc1"),
        ("2-(N-phenylmethoxyanilino)acetic acid", "OC(=O)CN(c1ccccc1)OCc1ccccc1"),
        ("4-(N-cyclopropylmethylcarbamoyl)benzoic acid", "OC(=O)c1ccc(cc1)C(=O)NCC1CC1"),
        ("N-methylmethoxyacetamide", "CNC(=O)COC"),
        ("4-(N-phenylmethoxyacetamido)piperidine", "COCC(=O)N(c1ccccc1)C1CCNCC1"),
        ("1-phenylmethoxycarbonylindazole-3-carboxylic acid", "OC(=O)c1nn(C(=O)OCc2ccccc2)c2ccccc12"),
        // silyl は前の位置番号より前の接頭語を受けない
        ("2-methyl-4-tert-butyldimethylsilyloxypiperidine", "CC1CC(CCN1)O[Si](C)(C)C(C)(C)C"),
        ("2-(3-tert-butyldiphenylsilyloxyphenyl)oxolane", "C1CC(OC1)c1cccc(c1)O[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
        // 1 炭素の母体の前の接頭語は、位置付きの環のもの
        ("4-(1-ethyl-4-hydroxypiperidin-4-ylmethoxy)benzoic acid", "OC(=O)c1ccc(cc1)OCC1(O)CCN(CC)CC1"),
        // 塩基のエステルの後の酸は別の成分。陽イオンなら対イオン
        ("2-(diethylamino)ethyl benzoate maleate", "CCN(CC)CCOC(=O)c1ccccc1.OC(=O)/C=C\\C(=O)O"),
        ("2-(trimethylazaniumyl)ethyl benzoate nitrate", "C[N+](C)(C)CCOC(=O)c1ccccc1.[O-][N+](=O)[O-]"),
        ("ethyl methyl maleate", "CCOC(=O)/C=C\\C(=O)OC"),
        ("4-thiocyanoaniline", "Nc1ccc(SC#N)cc1"),
        // carbamamido: 位置のない基は遠い側の N に
        ("4-[methyl(phenyl)carbamamido]benzoic acid", "OC(=O)c1ccc(cc1)NC(=O)N(C)c1ccccc1"),
        ("4-(N-methylcarbamamido)benzoic acid", "OC(=O)c1ccc(cc1)N(C)C(N)=O"),
        ("6-ethoxynicotinimidamide", "CCOc1ccc(cn1)C(N)=N"),
        ("2-(4-methylhomopiperazinyl)pyridine", "CN1CCCN(CC1)c1ccccn1"),
        ("5-bromo-7-azaindole", "Brc1cnc2[nH]ccc2c1"),
        // フタルイミドの置換基はフタル酸の番号
        ("4-nitrophthalimide", "O=C1NC(=O)c2cc(ccc12)[N+](=O)[O-]"),
        ("5,6-dichlorophthalimide", "O=C1NC(=O)c2cc(Cl)c(Cl)cc12"),
        ("2-(3-nitrophthalimido)acetic acid", "OC(=O)CN1C(=O)c2cccc(c2C1=O)[N+](=O)[O-]"),
        ("4-bromo-1,8-naphthalimide", "O=C1NC(=O)c2ccc(Br)c3cccc1c23"),
        // Lexichem の番号: 規則の番号では名前にない水素を炭素に補うことになる
        ("1-methyl-[1,2,4]triazolo[3,4-b][1,3]benzothiazole", "Cc1nnc2sc3ccccc3n12"),
        ("2-methylbenzo[h]isoquinoline", "CN1CC2=C3C(=CC=C2C=C1)C=CC=C3"),
        // 二つの hydro の炭素の陰イオン
        ("9,10-dihydroanthracene-9,10-diide", "[CH-]1c2ccccc2[CH-]c2ccccc12"),
        ("1,8-dihydronaphthalene-1,8-diide", "[C-]1=CC=CC2=CC=C[C-]=C12"),
        ("2,5-dihydrothiophene-2,5-diide", "S1[C-]=CC=[C-]1"),
        // CAS の配向のストリキニーネ
        (
            "4a,5,5a,7,8,13a,15,15a,15b,16-decahydro-2H-4,6-methanoindolo[3,2,1-ij]oxepino[2,3,4-de]pyrrolo[2,3-h]quinolin-14-one",
            "C1CN2CC3=CCOC4CC(=O)N5C6C4C3CC2C61C7=CC=CC=C75",
        ),
        (
            "8-oxo-8H-benzo[c]indolo[3,2,1-ij][1,5]naphthyridine-2-carboxylic acid",
            "C1=CC=C2C(=C1)C3=C4C(=CC(=N3)C(=O)O)C5=CC=CC=C5N4C2=O",
        ),
        // SPINOL の亜リン酸エステル (Lexichem は d を落とす)
        (
            "12-ethoxy-4,5,6,7-tetrahydroiindeno[7,1-de:1',7'-fg][1,3,2]dioxaphosphocine",
            "CCOP1OC2=CC=CC3=C2C4(CC3)CCC5=C4C(=CC=C5)O1",
        ),
        ("6,7-dihydro-1H, 5H-pyrido[1,2,3-de]quinoxaline-2,3-dione", "N1C(C(N2C3=C(C=CC=C13)CCC2)=O)=O"),
        ("5,6-dihydro-4H-imidazo-[4,5,1-ij]quinoline", "N12CCCC3=CC=CC(=C13)N=C2"),
        ("ethyl(R)-2-hydroxypropanoate", "CCOC(=O)[C@@H](C)O"),
        ("tricosa-14,20-diene-3,5,10,12,22-pentayne-1,2-diol", "C#CC=CCCCCC=CC#CC#CCCCC#CC#CC(CO)O"),
        ("4-(N-isobutylphenyl-sulfonamido)benzoic acid", "OC(=O)c1ccc(cc1)N(CC(C)C)S(=O)(=O)c1ccccc1"),
    ] {
        same(name, smiles);
    }
}

/// 環を全部飽和する `perhydro`、ホウ酸塩、β-ラクタムの母体、位置の後の記述子 `1(R)-` など。
#[test]
fn perhydro_borates_and_lactams() {
    for (name, smiles) in [
        ("perhydroquinoline", "C1CCC2C(C1)CCCN2"),
        ("2-methylperhydro-1,3-oxazine", "CC1NCCCO1"),
        ("azaperhydroepinyl phenyl ketone", "O=C(c1ccccc1)N1CCCCCC1"),
        ("1-[(4-methylphenyl)sulfonyl]azaperhydroepine", "Cc1ccc(cc1)S(=O)(=O)N1CCCCCC1"),
        ("4-hydroxy-2H-benzo[e]1,4-thiazaperhydroin-3-one", "ON1C(=O)CSc2ccccc12"),
        ("5-chlorooxindole", "Clc1ccc2NC(=O)Cc2c1"),
        ("1,3-diazaadamantan-6-one", "C1C2CN3CN1CC(C3)C2=O"),
        ("potassium (4-methoxyphenyl)trifluoroborate", "COc1ccc(cc1)[B-](F)(F)F.[K+]"),
        ("potassium 5-fluoropyridine-2-trifluoroborate", "Fc1ccc(nc1)[B-](F)(F)F.[K+]"),
        ("sodium tetraphenylborate", "[Na+].c1ccccc1[B-](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("2-phenylethyl trichloroacetimidate", "ClC(Cl)(Cl)C(=N)OCCc1ccccc1"),
        ("(1-carboxyethenoxy)benzene", "OC(=O)C(=C)Oc1ccccc1"),
        ("4-carbethoxyphenol", "CCOC(=O)c1ccc(O)cc1"),
        ("2-cyclohexaneamidobenzoic acid", "OC(=O)c1ccccc1NC(=O)C1CCCCC1"),
        ("diphenylphosphinimylmethane", "CP(=N)(c1ccccc1)c1ccccc1"),
        ("7-amino-3-methyl-3-cephem-4-carboxylic acid", "S1CC(=C(N2[C@H]1C(C2=O)N)C(=O)O)C"),
        ("7-amino-3-methyl-2-cephem-4-carboxylic acid", "S1C=C(C(N2[C@H]1C(C2=O)N)C(=O)O)C"),
        ("6-(1-hydroxyethyl)-1-methylcarbapen-2-em-3-carboxylic acid", "CC(O)C1C2C(C)C=C(N2C1=O)C(O)=O"),
        // 位置の後の記述子
        ("2-[1(R)-hydroxyethyl]pyridine", "C[C@@H](O)c1ccccn1"),
        ("4-phenyl-2(R)-[(4-oxopentanoyl)amino]butanoic acid", "CC(=O)CCC(=O)N[C@H](CCc1ccccc1)C(O)=O"),
        ("3(RS)-hydroxybutanoic acid", "CC(O)CC(O)=O"),
        // 省略された付加水素
        ("5-(phenoxymethyl)dihydrofuran-2-one", "O=C1CCC(COc2ccccc2)O1"),
        ("6-methyldihydropyran-3-one", "CC1CCC(=O)CO1"),
        ("tetrahydronaphthalen-1-one", "O=C1CCCc2ccccc12"),
        ("tert-butyl-(2-pyridin-4-ylethyl)-carbamate", "CC(C)(C)OC(=O)NCCc1ccncc1"),
        ("benzoyl-beta-alanine", "OC(=O)CCNC(=O)c1ccccc1"),
        // 自分の番号で始まる環の基も、前の接頭語を受ける
        ("2-(5-methyl-1,3,4-thiadiazol-2-ylthiomethyl)pyridine", "Cc1nnc(SCc2ccccn2)s1"),
        ("2-(1-methyl-1H-tetrazol-5-ylthiomethyl)pyridine", "Cn1nnnc1SCc1ccccn1"),
    ] {
        same(name, smiles);
    }
}

/// 重なる書き換えで止まらない (以前は panic した)。
#[test]
fn nested_locant_descriptors_do_not_panic() {
    let _ = name2struct::parse("5-(3(R)-(((1,1-Dioxotetrahydrothienyl-3(R)-oxy)carbonyl)amino)-4-(phenylthio)-2(R)-hydroxybutyl)-N-(1,1-dimethylethyl)octahydrothieno(3,2-c)pyridine-6(R)-carboxamide");
}

/// オキシム・ヒドラゾンの語の綴り、位置番号の決まった慣用名、業者の `…, chloride`。
#[test]
fn derivatives_and_trivial_carbonyls() {
    for (name, smiles) in [
        ("5-nitro-2-furaldehyde oxime", "ON=Cc1ccc(o1)[N+](=O)[O-]"),
        ("5-(4-nitrophenyl)-2-furaldehyde", "O=Cc1ccc(o1)-c1ccc(cc1)[N+](=O)[O-]"),
        ("2-quinolinecarboxaldehyde, oxime", "ON=Cc1ccc2ccccc2n1"),
        ("3,4-hexanedione, dioxime", "CCC(=NO)C(CC)=NO"),
        ("benzaldehyde dimethyl hydrazone", "CN(C)N=Cc1ccccc1"),
        ("benzaldehyde 2-naphthylhydrazone", "C(=NNc1ccc2ccccc2c1)c1ccccc1"),
        ("benzaldehyde 1,3-thiazol-2-ylhydrazone", "C(=NNc1nccs1)c1ccccc1"),
        ("benzaldehyde 4-[4-nitrophenyl]-3-thiosemicarbazone", "S=C(Nc1ccc(cc1)[N+](=O)[O-])NN=Cc1ccccc1"),
        ("1H-pyrazole-3-carbaldehydeoxime", "ON=Cc1cc[nH]n1"),
        ("pyridine-2-carboxamidoxime", "ON=C(N)c1ccccn1"),
        ("di-2-pyridylketone oxime", "ON=C(c1ccccn1)c1ccccn1"),
        ("4-oxopentanoic acid phenylhydrazone", "CC(CCC(=O)O)=NNc1ccccc1"),
        ("ethyl pyruvate phenylhydrazone", "CCOC(=O)C(C)=NNc1ccccc1"),
        ("diethyl oxomalonate dimethylhydrazone", "CCOC(=O)C(=NN(C)C)C(=O)OCC"),
        ("alpha-chloro-2-nitrobenzaldoxime", "ON=C(Cl)c1ccccc1[N+](=O)[O-]"),
        ("p-tolualdehyde", "Cc1ccc(C=O)cc1"),
        ("3-bromo-p-anisaldehyde", "COc1ccc(C=O)cc1Br"),
        ("6-bromoveratraldehyde", "COc1cc(Br)c(C=O)cc1OC"),
        ("1'-hydroxy-2'-acetonaphthone", "CC(=O)c1ccc2ccccc2c1O"),
        ("4-methoxyphenylglyoxal", "COc1ccc(cc1)C(=O)C=O"),
        ("glutaraldehyde", "O=CCCCC=O"),
        ("thiophene-2-aldehyde", "O=Cc1cccs1"),
        ("6-nitropiperonal", "O=Cc1cc2OCOc2cc1[N+](=O)[O-]"),
        ("alpha-bromo-gamma-butyrolactone", "BrC1CCOC1=O"),
        ("epsilon-caprolactone", "O=C1CCCCCO1"),
        ("2,4-xylidine", "Cc1ccc(N)c(C)c1"),
        ("4'-dimethylaminoazobenzene-4-carboxylic acid", "CN(C)c1ccc(cc1)N=Nc1ccc(cc1)C(=O)O"),
        ("N-phenyl-2-furylcarboxamide", "O=C(Nc1ccccc1)c1ccco1"),
        ("6-chloro-3-pyridylcarboxylic acid", "OC(=O)c1ccc(Cl)nc1"),
        ("N-(2-pyridyl)cyclopropylcarboxamide", "O=C(Nc1ccccn1)C1CC1"),
        ("N-(3-pyridyl)-1-adamantylcarboxamide", "O=C(Nc1cccnc1)C12CC3CC(CC(C3)C1)C2"),
        ("N-phenylacetamide, chloride", "CC(=O)Nc1ccccc1.Cl"),
        ("1-methylpyridinium, chloride", "C[n+]1ccccc1.[Cl-]"),
        ("N-butyl-N-phenylcarbamate", "CCCCN(C(=O)[O-])c1ccccc1"),
        ("2-(5'-cyano-2'-pyridyl)benzoic acid", "OC(=O)c1ccccc1-c1ccc(C#N)cn1"),
    ] {
        same(name, smiles);
    }
}

/// 3 文字略号のペプチドの簡略表記 (環・保護基・末端・塩)。期待値は PubChem の構造。
#[test]
fn condensed_peptides() {
    for (name, smiles) in [
        ("H-Phe-Gly-OH.TFA", "C1=CC=C(C=C1)C[C@@H](C(=O)NCC(=O)O)N.C(=O)(C(F)(F)F)O"),
        ("H-Tyr-Arg(2,3-dehydro)-OH", r"C1=CC(=CC=C1C[C@@H](C(=O)N/C(=C\CCN=C(N)N)/C(=O)O)N)O"),
        ("Boc-Ala-Azi-Ala-OBn", "C[C@@H](C(=O)N1C[C@H]1C(=O)N[C@@H](C)C(=O)OCC2=CC=CC=C2)NC(=O)OC(C)(C)C"),
        ("Boc-Oic-Val-CF3", "CC(C)[C@@H](C(=O)C(F)(F)F)NC(=O)[C@@H]1C[C@@H]2CCCC[C@@H]2N1C(=O)OC(C)(C)C"),
        ("H-Tyr(Et)-D-Pro-NHAd.TFA", "CCOC1=CC=C(C=C1)C[C@@H](C(=O)N2CCC[C@@H]2C(=O)NC3C4CC5CC(C4)CC3C5)N.C(=O)(C(F)(F)F)O"),
        ("H2NCO-bAla(3R-Ph(3-Br))-Trp-OMe", "COC(=O)[C@H](CC1=CNC2=CC=CC=C21)NC(=O)C[C@@H](C3=CC(=CC=C3)Br)NC(=O)N"),
        ("Boc-Ala-bAla(2S-Ph(2-F),3R-Ph)-OMe", "C[C@@H](C(=O)N[C@H](C1=CC=CC=C1)[C@H](C2=CC=CC=C2F)C(=O)OC)NC(=O)OC(C)(C)C"),
        ("Me-Leu-D-OPhe(morpholino)-N(Me)Leu-D-OAla-OBn", "C[C@H](C(=O)OCC1=CC=CC=C1)OC(=O)[C@H](CC(C)C)N(C)C(=O)[C@@H](CC2=CC=C(C=C2)N3CCOCC3)OC(=O)[C@H](CC(C)C)NC"),
        ("Bz-Val-Lys(biotinyl)(biotinyl)-al", "CC(C)[C@@H](C(=O)N[C@@H](CCCCNC(=O)CCCC[C@H]1[C@@H]2[C@H](CS1)NC(=O)N2)C=O)NC(=O)C3=CC=CC=C3"),
        ("Boc-D-aThr(1)-D-aIle-D-Val-Phe-Abu(2,3-dehydro)-Val-(1)", r"CC[C@H](C)[C@@H]1C(=O)N[C@@H](C(=O)N[C@H](C(=O)N/C(=C\C)/C(=O)N[C@H](C(=O)O[C@@H]([C@H](C(=O)N1)NC(=O)OC(C)(C)C)C)C(C)C)CC2=CC=CC=C2)C(C)C"),
        ("Ac-Cys(1)-Gly-Cys(1)-NH2", "CC(=O)N[C@H]1CSSC[C@H](NC(=O)CNC1=O)C(N)=O"),
        ("cyclo[Ala-D-Leu-N(Me)Val]", "C[C@H]1C(=O)N[C@H](CC(C)C)C(=O)N(C)[C@@H](C(C)C)C(=O)N1"),
    ] {
        same(name, smiles);
    }
    // 知らない残基は読まない
    assert!(name2struct::parse("PhNHCO-bAla-Gly-Unk.TFA").is_err());
}

/// グリセリド、`sulphonamide`、`…ether` の綴り。
#[test]
fn glycerides_and_spellings() {
    for (name, smiles) in [
        ("tristearin", "CCCCCCCCCCCCCCCCCC(=O)OCC(OC(=O)CCCCCCCCCCCCCCCCC)COC(=O)CCCCCCCCCCCCCCCCC"),
        ("glyceryl trinitrate", "O=[N+]([O-])OCC(O[N+](=O)[O-])CO[N+](=O)[O-]"),
        ("bis(4-chlorophenyl)ether", "Clc1ccc(cc1)Oc1ccc(Cl)cc1"),
        ("4-chlorobenzenesulphonamide", "NS(=O)(=O)c1ccc(Cl)cc1"),
    ] {
        same(name, smiles);
    }
}

/// LIPID MAPS の略記のうち、頭部がイノシトール・CDP のものと大文字小文字の違うもの。期待値は PubChem の構造。
#[test]
fn phosphoinositide_and_cdp_lipids() {
    for (name, smiles) in [
        ("Pgp(16:0/20:3(8Z,11Z,14Z)-O(5,6))", r"CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC[C@H](COP(=O)(O)O)O)OC(=O)CCCC1C(O1)C/C=C\C/C=C\C/C=C\CCCCC"),
        ("Pip(16:0/20:2(11Z,14Z))", r"CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)O[C@@H]1C([C@@H](C(C(C1O)O)O)OP(=O)(O)O)O)OC(=O)CCCCCCCCC/C=C\C/C=C\CCCCC"),
        ("Cdp-DG(20:4(5Z,7E,11Z,14Z)-OH(9)/18:0)", r"CCCCCCCCCCCCCCCCCC(=O)O[C@H](COC(=O)CCC/C=C\C=C\C(C/C=C\C/C=C\CCCCC)O)COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=CC(=NC2=O)N)O)O"),
        ("LysoPE(22:0/0:0)", "CCCCCCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)O"),
    ] {
        same(name, smiles);
    }
}

/// 糖の簡略表記。期待値は PubChem の構造。
#[test]
fn condensed_oligosaccharides() {
    for (name, smiles) in [
        ("Rha(a1-3)Rha(a1-3)b-GlcNAc1Me", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)O[C@@H]2[C@H]([C@@H](O[C@H]([C@@H]2O)O[C@@H]3[C@H]([C@@H](O[C@@H]([C@H]3O)CO)OC)NC(=O)C)C)O)O)O)O"),
        ("Man(a1-3)[Man3Me(a1-6)]Man(b)-O-octyl", "CCCCCCCCO[C@H]1[C@H]([C@H]([C@@H]([C@H](O1)CO[C@@H]2[C@H]([C@H]([C@@H]([C@H](O2)CO)O)OC)O)O)O[C@@H]3[C@H]([C@H]([C@@H]([C@H](O3)CO)O)O)O)O"),
        ("TBDMS(-3)[Bz(-4)]a-D-Alt1Me2Me", "CC(C)(C)[Si](C)(C)O[C@@H]1[C@@H]([C@H](O[C@@H]([C@H]1OC)OC)CO)OC(=O)C2=CC=CC=C2"),
        ("Bz(4-Me)(-2)[Bz(4-Me)(-3)][Bz(4-Me)(-5)]4-thio-L-Xylf(b)-cytosin-1-yl", "CC1=CC=C(C=C1)C(=O)OC[C@H]2[C@H]([C@@H]([C@H](S2)N3C=CC(=NC3=O)N)OC(=O)C4=CC=C(C=C4)C)OC(=O)C5=CC=C(C=C5)C"),
        ("Bn(-2)[Bn(-3)][Bn(-4)]6-deoxy-D-glcHept7I(a1-6)[Bn(-2)][Bn(-3)][Bn(-4)]a-Glc1Me", "CO[C@@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CCI)OCC3=CC=CC=C3)OCC4=CC=CC=C4)OCC5=CC=CC=C5)OCC6=CC=CC=C6)OCC7=CC=CC=C7)OCC8=CC=CC=C8"),
        ("NeuAc(a2-3)Gal(b1-3)[Gal(b1-2)]Gal(b)-O-Bn", "CC(=O)N[C@@H]1[C@H](C[C@@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O[C@H]2[C@H]([C@H](O[C@H]([C@@H]2O)O[C@H]3[C@H]([C@H](O[C@H]([C@@H]3O[C@H]4[C@@H]([C@H]([C@H]([C@H](O4)CO)O)O)O)OCC5=CC=CC=C5)CO)O)CO)O)O"),
        ("Man(a1-4)b-Kdo", "C1[C@H]([C@H]([C@H](O[C@@]1(C(=O)O)O)[C@@H](CO)O)O)O[C@@H]2[C@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O"),
        ("Gal(b1-4)keto-Tag", "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]([C@@H](CO)O)[C@@H](C(=O)CO)O)O)O)O)O"),
        ("Rha(a1-6)aldehydo-Man", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@H]([C@H]([C@@H]([C@@H](C=O)O)O)O)O)O)O)O"),
        ("Bn(-6)a-MurNAc", "C[C@H](C(=O)O)O[C@@H]1[C@H]([C@H](O[C@@H]([C@H]1O)COCC2=CC=CC=C2)O)NC(=O)C"),
        ("coumaroyl(3-OMe)(-2)Glc", "COC1=C(C=CC(=C1)/C=C/C(=O)O[C@@H]2[C@H]([C@@H]([C@H](OC2O)CO)O)O)O"),
    ] {
        same(name, smiles);
    }
    assert!(name2struct::parse("Gal(b1-?)Glc").is_err());
}

/// ギリシャ文字の名前で書いた糖鎖 (LIPID MAPS のスフィンゴ糖脂質、矢印の結合)。期待値は PubChem の構造。
#[test]
fn glycan_notations_with_greek_letters() {
    for (name, smiles) in [
        ("alpha-Kdo-(2->8)-alpha-Kdo-(2->4)-alpha-Kdo", "C1[C@H]([C@H]([C@H](O[C@]1(C(=O)O)OC[C@H]([C@@H]2[C@@H]([C@@H](C[C@@](O2)(C(=O)O)O[C@@H]3C[C@@](O[C@@H]([C@@H]3O)[C@@H](CO)O)(C(=O)O)O)O)O)O)[C@@H](CO)O)O)O"),
        ("NeuAcalpha2-3Galbeta1-4Glcbeta-Cer(d18:1/16:0)", "CCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O[C@H]2[C@@H]([C@H]([C@H]([C@H](O2)CO)O)O[C@@]3(C[C@@H]([C@H]([C@@H](O3)[C@@H]([C@@H](CO)O)O)NC(=O)C)O)C(=O)O)O)O)O)[C@@H](/C=C/CCCCCCCCCCCCC)O"),
    ] {
        same(name, smiles);
    }
    // 矢印の書き方と略記は同じ構造 (Lewis x)
    let smi = "C[C@@H]1O[C@@H](O[C@@H]2[C@@H](NC(C)=O)C(O)O[C@H](CO)[C@H]2O[C@@H]2O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@H](O)[C@@H]1O";
    same("beta-D-Galp-(1->4)-[alpha-L-Fucp-(1->3)]-D-GlcpNAc", smi);
    same("Gal(b1-4)[Fuc(a1-3)]GlcNAc", smi);
}

/// アルジトール (`anhydro`, `deoxy`, `O-`/`C-` の置換、CAS の倒置) と分子内エーテルを持つ糖。期待値は PubChem の構造。
#[test]
fn alditols_and_anhydro_sugars() {
    for (name, smiles) in [
        ("1,5-anhydro-2,3-dideoxy-3-{[1-(2-methoxyphenyl)piperidin-4-yl]amino}-D-threo-pentitol", "COC1=CC=CC=C1N2CCC(CC2)N[C@@H]3CCOC[C@H]3O"),
        ("1,5-anhydro-3-O-(cyclobutylmethyl)-2,4-dideoxy-4-{[(1,3-dimethyl-1H-pyrazol-4-yl)carbonyl]amino}-D-erythro-pentitol", "CC1=NN(C=C1C(=O)N[C@@H]2COCC[C@@H]2OCC3CCC3)C"),
        ("1,4:3,6-dianhydro-2-deoxy-2-[(2,3-difluorobenzoyl)amino]-D-glucitol", "C1[C@@H]([C@@H]2[C@H](O1)[C@@H](CO2)O)NC(=O)C3=C(C(=CC=C3)F)F"),
        ("1,4-anhydro-2-O-benzyl-D-ribitol", "C1[C@@H]([C@@H]([C@H](O1)CO)O)OCC2=CC=CC=C2"),
        ("2,5-Anhydro-3,4-di-O-benzoyl-D-mannitol", "C1=CC=C(C=C1)C(=O)O[C@@H]2[C@H](O[C@@H]([C@H]2OC(=O)C3=CC=CC=C3)CO)CO"),
        ("1,6-Anhydro-2,4-bis-O-(phenylmethyl)-beta-D-glucopyranose", "C1[C@@H]2[C@H]([C@@H]([C@H]([C@H](O1)O2)OCC3=CC=CC=C3)O)OCC4=CC=CC=C4"),
        // CAS の倒置と、残りの OH 全部のエステル
        ("D-Glucitol, 1-deoxy-1-(methylamino)-2,3-di-O-methyl-", "CNC[C@@H]([C@H]([C@@H]([C@@H](CO)O)O)OC)OC"),
        ("D-Mannitol, 1-O-ethyl-, pentaacetate", "CCOC[C@H]([C@H]([C@@H]([C@@H](COC(=O)C)OC(=O)C)OC(=O)C)OC(=O)C)OC(=O)C"),
    ] {
        same(name, smiles);
    }
}

/// 書き方の決まった癖を直して読む。
#[test]
fn repaired_spellings() {
    for (name, smiles) in [
        ("2-O,2-O'-diethyl 4-O-methyl pyrrolidine-2,2,4-tricarboxylate", "CCOC(=O)C1(CC(CN1)C(=O)OC)C(=O)OCC"),
        ("1-O'-tert-butyl 1-O-ethyl 2'-oxospiro[cyclopropane-2,3'-indole]-1,1'-dicarboxylate", "CCOC(=O)C1CC12C3=CC=CC=C3N(C2=O)C(=O)OC(C)(C)C"),
        ("1-O,2-O-diethyl 4-O,5-O-dimethyl benzene-1,2,4,5-tetracarboxylate", "CCOC(=O)c1cc(C(=O)OC)c(C(=O)OC)cc1C(=O)OCC"),
        ("Benzene,1,4-dichloro-2-methoxy-", "COc1cc(Cl)ccc1Cl"),
        ("3-Nitroso-3,4-diazatricyclo[5,2,1,0 2,6]dec-4-ene", "O=NN1N=CC2C3CCC(C3)C21"),
        ("7-Chloro-bicyclo(3,2,0)-hept-2,7-dien-6-one", "O=C1C(Cl)=C2C=CCC12"),
        ("4,4,4-trifluoro-(E)-crotonic acid", "OC(=O)/C=C/C(F)(F)F"),
        ("1-(2-Pyridyl)-2-(3-pyridyl)-ethylene", "c1ccnc(c1)C=Cc1cccnc1"),
        ("S-benzyl-3-mercaptopropionic acid", "OC(=O)CCSCc1ccccc1"),
        ("3-chloro-1-benzo[b]thiophene-2-carboxylic acid", "OC(=O)c1sc2ccccc2c1Cl"),
        ("4-(4-Phenylpiperazin-1-yl)-but-2-in-1-ol", "OCC#CCN1CCN(CC1)c1ccccc1"),
        ("1-tert-butyl-2-methyl 4-hydroxypyrrolidine-1,2-dicarboxylate", "COC(=O)C1CC(O)CN1C(=O)OC(C)(C)C"),
        ("4-N-Boc-Amino-pyrrolidine-3-carboxylic acid", "CC(C)(C)OC(=O)NC1CNCC1C(=O)O"),
        ("N,N-diethyl-2-aminonorbornane", "CCN(CC)C1CC2CCC1C2"),
        ("Rel-diethyl (2R,3S)-2,3-dihydroxysuccinate", "CCOC(=O)[C@H](O)[C@H](O)C(=O)OCC"),
    ] {
        same(name, smiles);
    }
}

/// 骨格の炭素をヘテロ原子に置き換えたステロイド。期待値は PubChem の構造。
#[test]
fn hetero_steroids() {
    for (name, smiles) in [
        ("4-Aza-androst-5-ene-3,17-dione", "C[C@]12CC[C@H]3[C@H]([C@@H]1CCC2=O)CC=C4[C@@]3(CCC(=O)N4)C"),
        ("Methyl 3-oxo-4-aza-5alpha-androst-1-ene-17beta-carboxylate", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2C(=O)OC)CC[C@@H]4[C@@]3(C=CC(=O)N4)C"),
        ("4-Oxa-5alpha-androstane-3,17-dione", "C[C@]12CCC(=O)O[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C"),
        ("4,17alpha-Dimethyl-4-aza-5-androsten-17beta-ol-3-one", "C[C@]12CCC(=O)N(C1=CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CC[C@]4(C)O)C)C"),
        ("17-Thia-14-azaestra-1,3,5(10)-triene", "C[C@]12CC[C@H]3[C@H](N1CCS2)CCC4=CC=CC=C34"),
    ] {
        same(name, smiles);
    }
}

/// PubChem (Lexichem, ChemAxon) の縮合環の番号・記号が規則と違う名前。規則の番号では置換基が付けられないときだけ読み替える。
#[test]
fn fused_rings_numbered_by_vendors() {
    for (name, smiles) in [
        ("4-chloro-2,3-dihydro-1H-pyrrolo[1,2-a]indole", "Clc1c2CCCn2c2ccccc12"),
        ("4-ethylimidazo[1,2-a]benzimidazole", "CCn1c2ccccc2n2ccnc12"),
        ("11-ethoxy-1,3,7,9-tetramethyl-5H-benzo[d][1,3,2]benzodioxaphosphocine 11-oxide", "CCOP1(=O)Oc2c(C)cc(C)cc2Cc2cc(C)cc(C)c2O1"),
        ("8-phenyl-1,3,7-trimethyl-1H,2H,3H,4H,8H-imidazo[1,2-g]purine-2,4-dione", "CC1=CN2C3=C(N=C2N1c1ccccc1)N(C)C(=O)N(C)C3=O"),
        ("5-amino-8-(furan-2-yl)-3-methylpyrazolo[5,1-f]purine", "CN1C=NC2=C1N=C(N3C2=CC(=N3)C4=CC=CO4)N"),
    ] {
        same(name, smiles);
    }
    // 1 が S: λ の書き落としで、番号の違いではない
    assert!(name2struct::parse("Methyl 3-benzyl-1-methylthieno[2,3-b]indole-2-carboxylate").is_err());
}

/// PubChem の環の番号・λ・兄弟の並び
#[test]
fn ring_position_spellings() {
    for (name, smiles) in [
        ("[(8S)-6-methylidene-2,3,5,7-tetrahydro-1H-pyrrolizin-8-yl]methanol", "C=C1C[C@@]2(CCCN2C1)CO"),
        ("3H-2,1-benzoxaborol-1-ol", "OB1OCc2ccccc12"),
        ("N-(thian-1-ylidene)benzenesulfonamide", "O=S(=O)(N=S1CCCCC1)c1ccccc1"),
        ("2-tert-butyl-6-[(1-methyliminothiolan-1-ylidene)amino]pyridine", "CC(C)(C)c1cccc(n1)N=S1(CCCC1)=NC"),
        ("[morpholin-4-yl(oxan-4-ylidene)methyl]benzene", "C1COCCN1C(=C1CCOCC1)c1ccccc1"),
        ("sodium 2-oxido-1,3,2-dioxaphosphinane 2-oxide", "[Na+].[O-]P1(=O)OCCCO1"),
        ("9-{3-Methoxy-4-[(4-methylphenyl)methoxy]phenyl}-3,3,6,6-tetramethyl-2,3,4,5,6, 7-hexahydroxanthene-1,8-dione", "CC1=CC=C(C=C1)COC2=C(C=C(C=C2)C3C4=C(CC(CC4=O)(C)C)OC5=C3C(=O)CC(C5)(C)C)OC"),
    ] {
        same(name, smiles);
    }
}

/// ACD の丸括弧に入れた環の基と diazolin
#[test]
fn acd_bracketed_rings() {
    for (name, smiles) in [
        ("3-methyl-1-phenyl-1,2-diazolin-5-one", "CC1=NN(c2ccccc2)C(=O)C1"),
        ("2-(4-oxo-3-phenyl(3-hydroquinazolin-2-ylthio))acetamide", "NC(=O)CSC1=Nc2ccccc2C(=O)N1c1ccccc1"),
        ("(2E)-3-(1-methyl-2-oxo(3-hydroquinolyl))-N-phenylprop-2-enamide", "CN1c2ccccc2C=C(/C=C/C(=O)Nc2ccccc2)C1=O"),
        ("N-[2-(4-methylphenyl)(2-hydrobenzotriazol-5-yl)]acetamide", "CC(=O)Nc1ccc2nn(-c3ccc(C)cc3)nc2c1"),
    ] {
        same(name, smiles);
    }
}

/// CAS の倒置したグリコシドと、番号のあるエステル
#[test]
fn inverted_glycosides_and_located_esters() {
    for (name, same_as) in [
        ("beta-D-Galactopyranoside, ethyl 1-thio-", "ethyl 1-thio-beta-D-galactopyranoside"),
        ("alpha-D-Xylofuranoside, methyl 3,5-di-O-methyl-", "methyl 3,5-di-O-methyl-alpha-D-xylofuranoside"),
        ("beta-D-Galactopyranoside, methyl, 2,3,4,6-tetraacetate", "methyl 2,3,4,6-tetra-O-acetyl-beta-D-galactopyranoside"),
        ("methyl 6-thio-beta-D-galactopyranoside", "methyl 6-deoxy-6-sulfanyl-beta-D-galactopyranoside"),
        ("Glucopyranosiduronic acid, 2-naphthyl, beta-D-", "naphthalen-2-yl beta-D-glucopyranosiduronic acid"),
        ("1,2-Ethanediol, 1-(3,5-dinitrobenzoate)", "2-hydroxyethyl 3,5-dinitrobenzoate"),
        ("Phenol, 3-methoxy-, 1-(N-methylcarbamate)", "3-methoxyphenyl N-methylcarbamate"),
        ("Adenosine, 5'-(4-methylbenzenesulfonate) (9CI)", "5'-O-(4-methylbenzenesulfonyl)adenosine"),
        ("1-(2-methoxyphenyl)piperazine dimaleate", "1-(2-methoxyphenyl)piperazine bis(maleate)"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
}

/// 文字化けしたギリシャ文字とプライム、長いアルコキシ
#[test]
fn mojibake_and_long_alkoxy() {
    for (name, same_as) in [
        ("I+/--Chloro-N-ethylbenzeneacetamide", "2-chloro-N-ethyl-2-phenylacetamide"),
        ("N,Na(2)-[1,2-Ethanediylbis(oxy-2,1-ethanediyl)]bis[2-propanamine]", "N,N'-[1,2-ethanediylbis(oxy-2,1-ethanediyl)]bis[2-propanamine]"),
        ("(1R,2S,5R)-5-[1-(Hydroxymethyl)ethenyl]-2-methylcyclohexyl I(2)-D-glucopyranoside", "(1R,2S,5R)-5-[1-(hydroxymethyl)ethenyl]-2-methylcyclohexyl beta-D-glucopyranoside"),
        ("(3-hydroxypentatriacontoxy)benzene", "(3-hydroxypentatriacontyloxy)benzene"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // 成分の間に 78 文字目の空白がある混合物は、そのまま読む
    same(
        "(1-azabicyclo[2.2.2]octan-4-yl)methanol; (1-azabicyclo[2.2.2]octan-4-yl)methyl 5-fluoro-6-methyl-1H-indole-3-carboxylate",
        "OCC12CCN(CC1)CC2.Cc1cc2[nH]cc(C(=O)OCC34CCN(CC3)CC4)c2cc1F",
    );
}

/// 上付きの字が落ちた von Baeyer の橋の番号と、スピロの前に出した骨格置換
#[test]
fn lost_bridgeheads_and_spiro_prefixes() {
    for (name, same_as) in [
        ("6,12-diazatricyclo[7.2.1.0(2),]dodeca-2,4,6-triene", "6,12-diazatricyclo[7.2.1.0^{2,7}]dodeca-2,4,6-triene"),
        ("3-methyl-10-oxa-3-azatricyclo[5.2.1.0(1),]dec-8-en-4-one", "3-methyl-10-oxa-3-azatricyclo[5.2.1.0^{1,5}]dec-8-en-4-one"),
        ("6-thia-2,4,10,13-tetraazatricyclo[7.4.0.0(3),]trideca-1(13),3(7),4,8,10-pentaen-12-one", "6-thia-2,4,10,13-tetraazatricyclo[7.4.0.0^{3,7}]trideca-1(13),3(7),4,8,10-pentaen-12-one"),
        ("4-phenyl-2,5,7,8-tetraazatricyclo[7.4.0.0(2),]trideca-1(9),3,5,7-tetraene", "4-phenyl-2,5,7,8-tetraazatricyclo[7.4.0.0^{2,6}]trideca-1(9),3,5,7-tetraene"),
        (
            "5-methyl-10-thia-3,4,6,8-tetraazatetracyclo[7.7.0.0(2),.0(1)(1),(1)]hexadeca-1(9),2,4,7,11(16)-pentaene",
            "5-methyl-10-thia-3,4,6,8-tetraazatetracyclo[7.7.0.0^{2,6}.0^{11,16}]hexadeca-1(9),2,4,7,11(16)-pentaene",
        ),
        ("4-(azidomethyl)-3-oxaspiro[bicyclo[2.1.1]hexane-2,4'-piperidine]", "4-(azidomethyl)spiro[3-oxabicyclo[2.1.1]hexane-2,4'-piperidine]"),
        (
            "1-acetyl-8',8'-dimethyl-3',9'-dioxaspiro[piperidine-4,5'-tricyclo[8.4.0.0(2),]tetradecane]-1'(10'),11',13'-triene",
            "1-acetyl-8',8'-dimethylspiro[piperidine-4,5'-3,9-dioxatricyclo[8.4.0.0^{2,7}]tetradeca-1(10),11,13-triene]",
        ),
        ("[S-(R*,S*)]-2,3-dichloropentane", "(2S,3R)-2,3-dichloropentane"),
        ("Benzeneethanol, alpha-ethyl-beta-methyl-, [R-(R*,S*)]-", "Benzeneethanol, alpha-ethyl-beta-methyl-, (R,S)-"),
        ("pentane, 2,3-dichloro-, (3S-(2R*,3S*))-", "(2R,3S)-2,3-dichloropentane"),
        ("pentane, 2,3-dichloro-, (3R-(2R*,3S*))-", "(2S,3R)-2,3-dichloropentane"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
}

/// エステルの語と酸の語の間の空白が落ちた名前 (酸の語が括弧で始まる)
#[test]
fn glued_esters_with_bracketed_acids() {
    for (name, same_as) in [
        ("(R)-ethyl2-(4-chlorophenyl)propanoate", "ethyl (2R)-2-(4-chlorophenyl)propanoate"),
        ("1,1-Dimethylethyl4-(2-fluoroethyl)-1-piperazinecarboxylate", "tert-butyl 4-(2-fluoroethyl)piperazine-1-carboxylate"),
        ("[(4E)-2,3-dihydrothiopyran-4-ylidene]amino3-(trifluoromethyl)benzoate", "[(4E)-2,3-dihydrothiopyran-4-ylidene]amino 3-(trifluoromethyl)benzoate"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
}

/// シリル誘導体 (`TMS`, `TBDMS`): 活性水素を全部、または書いた数だけ Si の基に置き換える
#[test]
fn silyl_derivatives() {
    for (name, same_as) in [
        ("Undecanoic acid, 3-hydroxy, TMS", "C[Si](C)(C)OC(=O)CC(CCCCCCCC)O[Si](C)(C)C"),
        ("12-Hydroxystearic acid, bis-TBDMS", "CCCCCCC(CCCCCCCCCCC(=O)O[Si](C)(C)C(C)(C)C)O[Si](C)(C)C(C)(C)C"),
        ("1,2-Cyclohexanediol, TMS", "C[Si](C)(C)OC1CCCCC1O[Si](C)(C)C"),
        ("Butanoic acid, 2-amino-4-hydroxy, TMS", "C[Si](C)(C)NC(CCO[Si](C)(C)C)C(=O)O[Si](C)(C)C"),
        ("2-Hydroxyoctanoic acid, TMS derivative", "CCCCCCC(O)C(=O)O[Si](C)(C)C"),
        ("Pentanedioic acid, 3-methoxy, bis-trimethylsilyl ester", "COC(CC(=O)O[Si](C)(C)C)CC(=O)O[Si](C)(C)C"),
    ] {
        same(name, same_as);
    }
}

/// `(sup n)` と書いた上付き、記述子の中の空白、アミノ酸の N の基の欄
#[test]
fn written_out_superscripts_and_spaces() {
    for (name, same_as) in [
        ("Tricyclo(3.3.1.1(sup 3,7))decane-1-carboxamide", "tricyclo[3.3.1.1^{3,7}]decane-1-carboxamide"),
        ("2,4-Pyrimidinediamine, 6-chloro-N(sup 4)-ethyl-N(sup 2)-methyl-", "6-chloro-N4-ethyl-N2-methylpyrimidine-2,4-diamine"),
        ("Urea, N-phenyl-N(sup 1)-methyl-", "N-methyl-N'-phenylurea"),
        ("(2R, 4R)-4-benzyloxy-2-pentanol", "(2R,4R)-4-benzyloxy-2-pentanol"),
        ("6-Aminocaproic acid, N-allyloxycarbonyl-, dodecyl ester", "dodecyl 6-[(allyloxycarbonyl)amino]hexanoate"),
        ("Pipecolic acid, N-propoxycarbonyl-, hexyl ester", "hexyl 1-(propoxycarbonyl)piperidine-2-carboxylate"),
        ("l-Norvalyl-l-norvaline, N-ethoxycarbonyl-, hexyl ester", "L-Norvalyl-L-norvaline, N-ethoxycarbonyl-, hexyl ester"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
}

/// 慣用名の酸 (hydratropic, tropic, hydracrylic, glyceric, hippuric, pipecolic, orotic, cinchoninic, thioctic, gallic)
#[test]
fn more_retained_acids() {
    for (name, want) in [
        ("p-aminohippuric acid", "Nc1ccc(cc1)C(=O)NCC(=O)O"),
        ("2-phenylcinchoninic acid", "OC(=O)c1cc(nc2ccccc12)-c1ccccc1"),
        ("octyl gallate", "CCCCCCCCOC(=O)c1cc(O)c(O)c(O)c1"),
        ("hydratropic acid", "CC(C(=O)O)c1ccccc1"),
        ("tropic acid", "OCC(C(=O)O)c1ccccc1"),
        ("N-Boc-pipecolic acid", "CC(C)(C)OC(=O)N1CCCCC1C(=O)O"),
        ("thioctic acid", "OC(=O)CCCCC1CCSS1"),
        ("5-fluoroorotic acid", "OC(=O)c1[nH]c(=O)[nH]c(=O)c1F"),
        ("diacetyl monoxime", "CC(=O)C(C)=NO"),
    ] {
        same(name, want);
    }
}

/// 最後の書き直し: 語の途中の大文字、余分なハイフン、合わない括弧、二重のプライム、ドイツ語の語尾
#[test]
fn last_resort_respelling() {
    for (name, same_as) in [
        ("[1,2,4]Oxadiazole, 5-(2-fluorobenzyl)-3-(4-pyrrol-1-ylphenyl)-", "5-(2-fluorobenzyl)-3-(4-pyrrol-1-ylphenyl)-1,2,4-oxadiazole"),
        ("Nonanoic Acid, 2,2,2-trifluoroethyl ester", "2,2,2-trifluoroethyl nonanoate"),
        ("2-(5,6-Dimethyl-1 H-benzimidazol-2-yl)-4-methoxyphenol", "2-(5,6-dimethyl-1H-benzimidazol-2-yl)-4-methoxyphenol"),
        ("1-Bromopentane-1,1-D2", "CCCCC([2H])([2H])Br"),
        ("1-(1-Benzyl-1H-1,2,3-triazol-4-yl)-2-vinylbut-3-en1-ol", "1-(1-benzyl-1H-1,2,3-triazol-4-yl)-2-vinylbut-3-en-1-ol"),
        ("4-{4-[Bis(2-chloroethyl)-amino]-3-methyl-phenoxy)-benzoic acid", "4-{4-[bis(2-chloroethyl)amino]-3-methylphenoxy}benzoic acid"),
        ("(+/-)-2-(4''-Butoxyphenyl)thiomorpholin-5-one", "2-(4-butoxyphenyl)thiomorpholin-5-one"),
        ("N6, N6-bis(2-hydroxypropyl)-adenosine", "N6,N6-bis(2-hydroxypropyl)adenosine"),
        ("2-(1,3-Benzothiazol-2-YL)cyclopropane-carboxylic acid", "2-(1,3-benzothiazol-2-yl)cyclopropanecarboxylic acid"),
        ("Butyric acid-3-chloro-2,2-bis-(chloromethyl)-propyl ester", "3-chloro-2,2-bis(chloromethyl)propyl butyrate"),
        ("8-Nitro-naphthaldehyd", "8-nitronaphthaldehyde"),
        ("2,2-Bis(Trifluoromethyl)-4,5-Di(2--Cyanoethyl)-1,3-Dioxolane", "2,2-bis(trifluoromethyl)-4,5-di(2-cyanoethyl)-1,3-dioxolane"),
        ("N~2~-methyl-N~1~-1,3,4-thiadiazol-2-ylglycinamide", "N2-methyl-N1-(1,3,4-thiadiazol-2-yl)glycinamide"),
    ] {
        let want = name2struct::parse(same_as).map_or(same_as.to_string(), |r| r.to_smiles().unwrap());
        same(name, &want);
    }
}

/// アセタール、メルカプタン、セレノシアナート、塩の略記、特許の番号
#[test]
fn acetals_class_words_and_salt_abbreviations() {
    for (name, want) in [
        ("4-Nitrobenzaldehyde diethyl acetal", "CCOC(OCC)c1ccc(cc1)[N+](=O)[O-]"),
        ("Cyclohexanone ethylene ketal", "C1CCCCC12OCCO2"),
        ("Hexanal propylene glycol acetal", "CCCCCC1OCC(C)O1"),
        ("(4-chlorophenyl) selenocyanate", "N#C[Se]c1ccc(Cl)cc1"),
        ("potassium selenocyanate", "[K+].[Se-]C#N"),
        ("5-phenyl-1,3,4-oxadiazol-2-yl hydrosulfide", "Sc1nnc(o1)-c1ccccc1"),
        ("2-Bromo-6-fluorobenzylamine hcl", "Cl.NCc1c(Br)cccc1F"),
        ("4-methoxyaniline 2HCl", "Cl.Cl.COc1ccc(N)cc1"),
        ("Picolinyl octanoate", "CCCCCCCC(=O)OCc1cccnc1"),
        ("16-Tricosenoic acid pyrrolidide", "CCCCCCC=CCCCCCCCCCCCCCCC(=O)N1CCCC1"),
        ("US9670201, 30 N-(4-chlorophenyl)benzamide", "O=C(Nc1ccc(Cl)cc1)c1ccccc1"),
    ] {
        same(name, want);
    }
}

/// 試薬カタログの略記、文字化けしたプライム、`n1-`、ChemDraw の `l6`、`1'-spiro[…]carboxamide`
#[test]
fn catalogue_abbreviations_and_small_symbols() {
    for (name, same_as) in [
        ("3-Amino-N-(2,4,6-tri-BR-PH)-benzamide", "3-amino-N-(2,4,6-tribromophenyl)benzamide"),
        ("ET 3-(2,4-dimethylphenyl)-7-(4-Meo-benzoyl)pyrrolo(1,2-C)pyrimidine-5-carboxylate", "ethyl 3-(2,4-dimethylphenyl)-7-(4-methoxybenzoyl)pyrrolo[1,2-c]pyrimidine-5-carboxylate"),
        ("N'-(5-BR-2-HO-Benzylidene)-3-(2,4-dichlorophenyl)-1H-pyrazole-5-carbohydrazide", "N'-(5-bromo-2-hydroxybenzylidene)-3-(2,4-dichlorophenyl)-1H-pyrazole-5-carbohydrazide"),
        ("4-((((4-Nitrophenyl)amino)AC)amino)-N-(4-F-PH)benzamide", "4-[[2-(4-nitroanilino)acetyl]amino]-N-(4-fluorophenyl)benzamide"),
        ("4 inverted exclamation mark-chlorobiphenyl-2-ol", "4'-chlorobiphenyl-2-ol"),
        ("2-chloro-N-[(4-chlorophenyl)(methyl)oxido-lambda6-sulfanylidene]acetamide", "CS(=NC(=O)CCl)(=O)c1ccc(Cl)cc1"),
        ("n1-Cyclopropyl-n3-ethyl-n3-isobutylpropane-1,3-diamine", "N1-cyclopropyl-N3-ethyl-N3-isobutylpropane-1,3-diamine"),
        ("Imino(methyl)(pyridin-3-yl)-l6-sulfanone", "CS(=N)(=O)c1cccnc1"),
        ("(rac)-4-phenylpiperidine-2-carboxylic acid", "4-phenylpiperidine-2-carboxylic acid"),
        ("1-(hydroxymethyl)-7-methoxy-N-propyl-1'-spiro[1,3-dihydropyrido[3,4-b]indole-4,4'-piperidine]carboxamide", "1-(hydroxymethyl)-7-methoxy-N-propylspiro[1,3-dihydropyrido[3,4-b]indole-4,4'-piperidine]-1'-carboxamide"),
    ] {
        let want = name2struct::parse(same_as).map_or(same_as.to_string(), |r| r.to_smiles().unwrap());
        same(name, &want);
    }
}

/// ハイフンの抜けた名前のスピロ環・縮合名と、ありえない `thieno[2,4-b]pyrimidine` の直し
#[test]
fn hyphenless_spiro_and_impossible_thieno() {
    for (name, same_as) in [
        ("2methylsulfanyl3prop2enylspiro(6Hbenzo(h)quinazoline51cyclopentane)4one", "CSC1=NC2=C(C(=O)N1CC=C)C3(CCCC3)CC4=CC=CC=C42"),
        ("8bromo1methylspiro(5Htetrazolo(15a)(14)benzodiazepine44piperidine)6one", "CN1CCC2(CC1)C3=NN=NN3C4=C(C=C(C=C4)Br)C(=O)N2"),
        ("2-benzylsulfanyl-3-phenyl-7-propyl-6,8-dihydro-5H-pyrido[2,3]thieno[2,4-b]pyrimidin-4-one", "CCCN1CCC2=C(C1)SC3=C2C(=O)N(C(=N3)SCC4=CC=CC=C4)C5=CC=CC=C5"),
        ("2-Ethylsulfanyl-7,7-dimethyl-4-piperazin-1-yl-6,9-dihydropyrano[2,3]thieno[2,4-b]pyrimidine", "CCSC1=NC2=C(C(=N1)N3CCNCC3)SC4=C2COC(C4)(C)C"),
        ("7,8,9-Trimethylpyrido[2,3]thieno[2,4-d]pyrimidin-4-amine", "CC1=C(C2=C(N=C1C)SC3=C2N=CN=C3N)C"),
        ("2Oxo7phenyl13benzoxathiol5yl(4nitrophenoxy)acetate", "C1=CC=C(C=C1)C2=C3C(=CC(=C2)OC(=O)COC4=CC=C(C=C4)[N+](=O)[O-])SC(=O)O3"),
    ] {
        same(name, same_as);
    }
}

/// 余分なハイフン、ラテン文字の a-/b-、くっついた種類の語、`… acid salt`
#[test]
fn stray_hyphens_and_latin_greek() {
    for (name, same_as) in [
        ("2,2',4,4'-Tetrakis-(acetylamino)-biphenyl", "CC(=O)Nc1ccc(c(NC(C)=O)c1)-c1ccc(NC(C)=O)cc1NC(C)=O"),
        ("7-(2-Chlorophenyl)-1,7-diazaspiro[4.4]-nonan-6-one", "O=C1N(CCC12CCCN2)c1ccccc1Cl"),
        ("Benzenemethanol, 4-butyl-a-(4-chlorophenyl)-", "CCCCc1ccc(cc1)C(O)c1ccc(Cl)cc1"),
        ("Bis(10-carboxydecyl)disulfide", "OC(=O)CCCCCCCCCCSSCCCCCCCCCCC(=O)O"),
        ("11-Piperazin-1-yldibenzo[b,f][1,4]thiazepine phosphoric acid salt", "C1CN(CCN1)C2=NC3=CC=CC=C3SC4=CC=CC=C42.OP(=O)(O)O"),
    ] {
        same(name, same_as);
    }
}

/// フラボノイド配糖体の慣用名と、グルクロノシル基 (1 位の OH は残らない)
#[test]
fn flavonoid_glycosides() {
    for (name, same_as) in [
        ("Cyanidin 3-sambubioside", "C1[C@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H]([C@@H]([C@H](O[C@H]2OC3=CC4=C(C=C(C=C4[O+]=C3C5=CC(=C(C=C5)O)O)O)O)CO)O)O)O)O)O"),
        ("Peonidin 3-O-rutinoside", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC3=CC4=C(C=C(C=C4[O+]=C3C5=CC(=C(C=C5)O)OC)O)O)O)O)O)O)O)O"),
        ("Quercetin 3-sophorotrioside", "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O[C@H]5[C@@H]([C@H]([C@@H]([C@H](O5)CO)O)O)O[C@H]6[C@@H]([C@H]([C@@H]([C@H](O6)CO)O)O)O)O)O"),
        ("Quercetin 7-glucuronide", "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)C(=O)O)O)O)O)O)O)O)O"),
        ("Kaempferol 3-(6''-acetylglucoside)", "CC(=O)OC[C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)OC2=C(OC3=CC(=CC(=C3C2=O)O)O)C4=CC=C(C=C4)O)O)O)O"),
        ("5,7,8-Trihydroxyflavanone 7-glucoside", "O=C1CC(c2ccccc2)Oc2c(O)c(O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)cc(O)c12"),
        // 枝は最後の糖に付く
        ("Quercetin 3-glucosyl-(1->2)-[rhamnosyl-(1->6)-galactoside]", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@@H]([C@@H]([C@H]([C@@H](O2)OC3=C(OC4=CC(=CC(=C4C3=O)O)O)C5=CC(=C(C=C5)O)O)O[C@H]6[C@@H]([C@H]([C@@H]([C@H](O6)CO)O)O)O)O)O)O)O)O"),
        ("Apigenin 6-C-glucoside", "C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C=C(C(=C3O)[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O)O"),
        ("4-methoxyphenyl 3-O-(beta-D-glucopyranuronosyl)-beta-D-galactopyranoside", "COC1=CC=C(C=C1)O[C@H]2[C@@H]([C@H]([C@H]([C@H](O2)CO)O)O[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)C(=O)O)O)O)O)O"),
    ] {
        same(name, same_as);
    }
}

/// 金属の水素 `hydrido` と、3 価の母体水素化物としての In/Tl の環
#[test]
fn metal_hydrides() {
    for (name, same_as) in [
        ("chloro(hydrido)ruthenium(2+)", "Cl[RuH+2]"),
        ("chlorodihydridorhodium", "Cl[RhH2]"),
        ("hydrido(sulfanylidene)rhodium", "S=[RhH]"),
        ("hydrido(phenyl)palladium", "c1ccccc1[PdH]"),
        ("indigetane", "C1C[InH]C1"),
        ("1-methylindigolane", "C[In]1CCCC1"),
        ("dimethylthallium", "C[Tl]C"),
    ] {
        same(name, same_as);
    }
    assert!(name2struct::parse("hydridobenzene").is_err());
}

/// `(cyclopropoxy)` と、最後に試す書き直し (古い基の名前、母体だけの括弧、立体の語の位置)
#[test]
fn old_words_and_brackets() {
    for (name, same_as) in [
        ("2-(3-methylcyclobutoxy)pyridine", "CC1CC(C1)Oc1ccccn1"),
        ("2-(cyclopropoxy)ethanol", "OCCOC1CC1"),
        ("4-phenethoxybenzoic acid", "OC(=O)c1ccc(OCCc2ccccc2)cc1"),
        ("4-(4-methoxyphenethoxy)aniline", "COc1ccc(CCOc2ccc(N)cc2)cc1"),
        ("3-(adamant-1-yl)pyridine", "c1ccncc1C12CC3CC(CC(C3)C1)C2"),
        ("1-Bromo-4-(2-tetrahydropyranyloxy)benzene", "Brc1ccc(OC2CCCCO2)cc1"),
        ("6,7-Dihydro-5H-[1]pyrindine-6-carboxylic acid amide", "NC(=O)C1Cc2cccnc2C1"),
        ("3-Bromo[1,5]naphthyridin-4-ol", "Oc1c(Br)cnc2cccnc12"),
        ("1-{[4-methylbenzene]sulfonyl}pyrrolidine", "Cc1ccc(cc1)S(=O)(=O)N1CCCC1"),
        ("2-[benzyl(4-methoxybenzene)sulfonamido]acetic acid", "COc1ccc(cc1)S(=O)(=O)N(CC(=O)O)Cc1ccccc1"),
        ("2-((1-methyl-1H-pyrazole)-4-sulfonamido)acetic acid", "Cn1cc(cn1)S(=O)(=O)NCC(=O)O"),
        ("(2S,4S)-2-(2-phenylethyl) 1-methyl 4-methylpyrrolidine-1,2-dicarboxylate", "N1([C@@H](C[C@@H](C1)C)C(=O)OCCC1=CC=CC=C1)C(=O)OC"),
        ("tert-Butyl 4'-oxo-3',4'-dihydro-1H,1'H-spiro(piperidine-4,2'-quinazoline)-1-carboxylate", "N1(CCC2(CC1)NC1=CC=CC=C1C(N2)=O)C(=O)OC(C)(C)C"),
    ] {
        same(name, same_as);
    }
}

/// PubChem の計算名にだけ出る語 (アシル基、コリン、配位子の成分名)
#[test]
fn pubchem_computed_words() {
    for (name, same_as) in [
        ("ethyl 4-carbonazidoylbenzoate", "CCOC(=O)c1ccc(cc1)C(=O)N=[N+]=[N-]"),
        ("N-[3-(N-aminocarbamohydrazonoyl)phenyl]acetamide", "CC(=O)Nc1cccc(c1)C(=NN)NN"),
        ("1-(2-phenoxyethynoxy)butane", "CCCCOC#COc1ccccc1"),
        ("O-trimethylsilyl ethanethioate", "CC(=S)O[Si](C)(C)C"),
        ("10,10-Dimethyl-5-phenylacridophosphine", "CC1(C2=CC=CC=C2P(C3=CC=CC=C31)C4=CC=CC=C4)C"),
        ("3-Chloro-6-methyl-8-iodoniatricyclo[7.4.0.02,7]trideca-1(13),2,4,6,9,11-hexaene", "CC1=C2C(=C(C=C1)Cl)C3=CC=CC=C3[I+]2"),
        ("(2-aminophenyl) N-methylcarbamoperoxoate", "CNC(=O)OOC1=CC=CC=C1N"),
        ("N'-methyl-3-hydroxy-2-naphthohydrazide", "CNNC(=O)c1cc2ccccc2cc1O"),
        ("Sodium;iron(4+);nitroxyl anion", "[N-]=O.[Na+].[Fe+4]"),
        ("iron;bis(methanone)", "[Fe].[CH-]=O.[CH-]=O"),
        ("zinc;hydroxymethanone;dioxidanium", "[Zn].[C-](=O)O.[OH3+].[OH3+]"),
        ("Oxoniobium;pentahydrochloride", "O=[Nb].Cl.Cl.Cl.Cl.Cl"),
        ("Diethyloxonio(trifluoro)boranuide", "CC[O+](CC)[B-](F)(F)F"),
        ("(R)-methyl phenyl sulfoxide", "C[S@@](=O)C1=CC=CC=C1"),
        ("4-Chlorophenyl methyl sulfoxide, (S)-", "C[S@](=O)C1=CC=C(C=C1)Cl"),
        ("yttrium;(2-methylpropan-2-yl)oxymethanone", "[Y].CC(C)(C)O[C-]=O"),
    ] {
        same(name, same_as);
    }
    // 1 つだけの名前は読まない
    assert!(name2struct::parse("phenylmethanone").is_err());
}

/// CAS の索引名で hydroxy の後の酸の語はエステル、`X-p-…phenyl ether` は 2 つの基
#[test]
fn index_esters_and_ortho_pairs() {
    for (name, same_as) in [
        ("Phenethylamine, N-ethyl-N-(4-hydroxybutyl)-4-methoxy-alpha-methyl-, 3,4,5-trimethoxybenzoate", "CCN(CCCCOC(=O)C1=CC(=C(C(=C1)OC)OC)OC)C(C)CC2=CC=C(C=C2)OC"),
        ("Piperidine, 1-butyl-4-hydroxy-, benzoate, hydrochloride", "CCCCN1CCC(CC1)OC(=O)C2=CC=CC=C2.Cl"),
        ("Cyclohexane, 5-ethoxy-1,3-dihydroxy-2-nitro-, diacetate", "CCOC1CC(C(C(C1)OC(=O)C)[N+](=O)[O-])OC(=O)C"),
        ("Quinolinium, 8-hydroxy-1-methyl-, acetate", "CC(=O)[O-].C[N+]1=CC=CC2=C1C(=CC=C2)O"),
        ("1-Bromocyclopentyl-o-chlorophenyl ketone", "C1CCC(C1)(C(=O)C2=CC=CC=C2Cl)Br"),
        ("4-Chloro-m-tolyl-p-nitrophenyl ether", "CC1=C(C=CC(=C1)OC2=CC=C(C=C2)[N+](=O)[O-])Cl"),
        ("p-Chlorobenzyl-p-chlorophenyl sulfoxide, (R)-", "C1=CC(=CC=C1C[S@@](=O)C2=CC=C(C=C2)Cl)Cl"),
    ] {
        same(name, same_as);
    }
}

/// 窒素をリン・ヒ素に替えた環 (P-25.2.1 表 2.9) と、それを部品にした縮合環
#[test]
fn phosphorus_and_arsenic_analogues() {
    for (name, same_as) in [
        ("5-phenyl-5,10-dihydroacridarsine", "C1c2ccccc2[As](c2ccccc2)c2ccccc12"),
        ("phosphanthridine", "c1ccc2c(c1)cpc1ccccc12"),
        ("1-methyl-1,2,3,4-tetrahydrophosphinoline", "CP1CCCc2ccccc12"),
        ("5,5,10,10-tetramethylsilanthrene", "C[Si]1(C)c2ccccc2[Si](C)(C)c2ccccc12"),
        ("5,10-diphenylphenophosphazinine 10-oxide", "O=P1(c2ccccc2)c2ccccc2N(c2ccccc2)c2ccccc12"),
        ("3,4,5-trimethylbenzo[b]arsindole", "Cc1ccc2c([As](C)c3ccccc32)c1C"),
        ("5,12-diphenylphosphindolo[3,2-c]carbazole 12-oxide", "O=P1(c2ccccc2)c2ccccc2c2ccc3c(c12)c1ccccc1n3c1ccccc1"),
        ("2-methylisophosphindole", "CP1C=C2C=CC=CC2=C1"),
        ("1,1,3,3-tetramethyltriphosphane", "CP(C)PP(C)C"),
        ("1,2-diphenyldiphosphene", "c1ccccc1P=Pc1ccccc1"),
        ("tetramethyldisilene", "C[Si](C)=[Si](C)C"),
        ("tetramethyldistibane", "C[Sb](C)[Sb](C)C"),
    ] {
        same(name, same_as);
    }
}

/// 名前の後ろに書いた同位体と、試薬・登録名の注記。
#[test]
fn isotopes_after_the_name_and_registry_notes() {
    for (name, want) in [
        ("quinoline-13C9", "N1=[13CH][13CH]=[13CH][13C]2=[13CH][13CH]=[13CH][13CH]=[13C]12"),
        ("2-Methylpropane-1-13C", "[13CH3]C(C)C"),
        ("L-Alanine-13C3,15N", "[13CH3][13C@H]([15NH2])[13C](=O)O"),
        ("L-Alanine-3,3,3-d3", "[2H]C([2H])([2H])[C@H](N)C(=O)O"),
        ("L-Tyrosine-1-13C", "N[C@@H](Cc1ccc(O)cc1)[13C](=O)O"),
        ("L-Alanine-2-d", "C[C@]([2H])(N)C(=O)O"),
        ("Sodium acetate-13C2", "[Na+].[13CH3][13C](=O)[O-]"),
        ("toluene-(methyl-13C)", "[13CH3]c1ccccc1"),
        ("glycine-2-13C,15N, 99 atom % 13C, 98 atom % 15N, 97% (CP)", "[15NH2][13CH2]C(=O)O"),
        ("2,4,5-Trichlorophenol-13C6", "O[13c]1[13cH][13c](Cl)[13c](Cl)[13cH][13c]1Cl"),
        ("Benzyl azide, >=98% (HPLC)", "[N-]=[N+]=NCc1ccccc1"),
        ("3-phenylpropanamide (non-preferred name)", "NC(=O)CCc1ccccc1"),
        ("3-phenylpropan-1-amine (non-preferred name) formate", "NCCCc1ccccc1.OC=O"),
    ] {
        same(name, want);
    }
    // 位置が決まらない標識と、`-dione` が途中で切れた名前は読まない
    for name in ["pentane-13C2", "hexanoic acid-d2", "cyclohexane-1,3-d"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

/// シスチン・ランチオニン・シスタチオニンと、セレンのアミノ酸。
#[test]
fn disulfide_and_selenium_amino_acids() {
    for (name, want) in [
        ("L-cystine", "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O"),
        ("L-cystathionine", "N[C@@H](CCSC[C@H](N)C(=O)O)C(=O)O"),
        ("dimethyl L-cystinate", "COC(=O)[C@@H](N)CSSC[C@H](N)C(=O)OC"),
        ("N,N'-diacetylcystine", "CC(=O)NC(CSSCC(NC(C)=O)C(=O)O)C(=O)O"),
        ("Di-Boc-cystine", "CC(C)(C)OC(=O)NC(CSSCC(NC(=O)OC(C)(C)C)C(=O)O)C(=O)O"),
        ("L-Selenomethionine", "C[Se]CC[C@H](N)C(=O)O"),
        ("seleno-L-methionine", "C[Se]CC[C@H](N)C(=O)O"),
        ("Se-methyl-L-selenocysteine", "C[Se]C[C@H](N)C(=O)O"),
        ("DL-selenocystine", "NC(C[Se][Se]CC(N)C(=O)O)C(=O)O"),
        ("Triphenylphosphine oxide acetate", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1.CC(=O)O"),
        ("Sodium estradiol 3-glucuronide", "[Na+].C[C@@]12[C@H](CC[C@H]1[C@@H]1CCC=3C=C(C=CC3[C@H]1CC2)O[C@@H]1O[C@H](C(=O)[O-])[C@@H](O)[C@H](O)[C@H]1O)O"),
    ] {
        same(name, want);
    }
    for name in ["Selenoserine", "Tellurocystine"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

/// 環状の酸エステル・アセタールと、環状ヌクレオチド。
#[test]
fn cyclic_esters_and_acetals() {
    let camp = "Nc1ncnc2c1ncn2[C@@H]1O[C@@H]2COP(=O)(O)O[C@H]2[C@H]1O";
    for (name, want) in [
        ("Adenosine 3',5'-cyclic monophosphate", camp),
        ("cyclic AMP", camp),
        ("Adenosine, cyclic 3',5'-(hydrogen phosphate)", camp),
        ("Cytidine 2',3'-cyclic phosphate sodium salt", "[Na+].Nc1ccn([C@@H]2O[C@H](CO)[C@H]3OP(=O)([O-])O[C@@H]23)c(=O)n1"),
        ("1,2-Ethanediol, phenyl-, cyclic sulfite", "O=S1OCC(c2ccccc2)O1"),
        ("Cyclohexanone, 2,2-dimethyl-, cyclic ethylene acetal", "CC1(C)CCCCC12OCCO2"),
        ("1,4-Cyclohexanedione, cyclic bis(1,2-ethanediyl acetal)", "C1CC2(CCC13OCCO3)OCCO2"),
        ("1,2-Propanediol, 3-methoxy-, cyclic 1,2-acetal with acetone", "COCC1COC(C)(C)O1"),
        ("Phosphoramidic acid, diethyl-, cyclic trimethylene ester", "CCN(CC)P1(=O)OCCCO1"),
        ("Phosphorous acid, 2-chloroethyl cyclic ethylene ester", "ClCCOP1OCCO1"),
        ("Phosphorothioic acid, O-methyl ester", "COP(O)(O)=S"),
        ("Phosphorous acid, diphenyl ester", "OP(Oc1ccccc1)Oc1ccccc1"),
        ("Xylitol", "OC[C@@H](O)[C@H](O)[C@@H](O)CO"),
        ("Ribitol", "OC[C@@H](O)[C@@H](O)[C@@H](O)CO"),
        ("D-Arabinitol", "OC[C@@H](O)C(O)[C@H](O)CO"),
        ("Orthobenzoic acid, p-chloro-, cyclic ester with 2-ethyl-2-(hydroxymethyl)-1,3-propanediol", "CCC12COC(OC1)(OC2)c1ccc(Cl)cc1"),
        ("Xylitol, cyclic 2,3-(phenylboronate) 1,4,5-triacetate", "CC(=O)OCC(C1OB(c2ccccc2)OC1COC(C)=O)OC(C)=O"),
    ] {
        let flat = |t: &str| t.replace('@', "");
        if name.contains("triacetate") {
            let got = name2struct::parse(name).unwrap().to_smiles().unwrap();
            assert_eq!(molrs::inchi::inchi_of(&flat(&got)).unwrap(), molrs::inchi::inchi_of(want).unwrap(), "{name}");
        } else {
            same(name, want);
        }
    }
    assert!(name2struct::parse("Xylitol monoallyl ether").is_err());
}

/// 塩の語の書き方の違い、`mixt. with`、異性体の混合物の注記、ヌクレオチドの語。
#[test]
fn salt_words_and_mixtures() {
    for (name, want) in [
        ("4-chlorobenzoic acid triethylamine salt", "CCN(CC)CC.OC(=O)c1ccc(Cl)cc1"),
        ("4-chlorobenzoic acid dicyclohexylammonium salt", "[NH2+](C1CCCCC1)C1CCCCC1.[O-]C(=O)c1ccc(Cl)cc1"),
        ("4-Benzylpiperidine, fumarate salt", "OC(=O)/C=C/C(=O)O.C1CC(CCN1)Cc1ccccc1"),
        ("4-benzylpiperidine Hydrochloric acid salt", "Cl.C1CC(CCN1)Cc1ccccc1"),
        ("Urea, mixt. with 2-aminoethanol and glycine", "NC(N)=O.NCCO.NCC(=O)O"),
        ("2-methylcyclohexan-1-amine hydrochloride, Mixture of diastereomers", "Cl.CC1CCCCC1N"),
        ("2-methylcyclohexan-1-ol (mixture of isomers)", "CC1CCCCC1O"),
        ("5-Iodo-2'-deoxyuridine Triphosphate", "O=c1[nH]c(=O)n([C@H]2C[C@H](O)[C@@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O2)cc1I"),
        ("2'-Deoxyuridine 5'-monophosphate triethylammonium salt", "CC[NH+](CC)CC.O=c1ccn([C@H]2C[C@H](O)[C@@H](COP(=O)(O)[O-])O2)c(=O)[nH]1"),
        ("2'-Deoxyuridine-5'-monophosphate", "O=c1ccn([C@H]2C[C@H](O)[C@@H](COP(=O)(O)O)O2)c(=O)[nH]1"),
    ] {
        same(name, want);
    }
    // 硫酸抱合体の塩を、遊離の硫酸の塩に分けない
    same("Testosterone Sulfate Triethylamine Salt", "CCN(CC)CC.C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2OS(=O)(=O)O)CCC4=CC(=O)CC[C@]34C");
}

/// 母体の名前と糖の語 (`Testosterone beta-D-glucuronide`)。
#[test]
fn glycoside_words() {
    for (name, want) in [
        ("7-Hydroxycoumarin beta-D-glucuronide", "O=c1ccc2ccc(O[C@@H]3O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]3O)cc2o1"),
        ("4-nitrophenol glucuronide sodium salt", "[Na+].O=[N+]([O-])c1ccc(O[C@@H]2O[C@H](C(=O)[O-])[C@@H](O)[C@H](O)[C@H]2O)cc1"),
        ("4-nitrophenol glucuronide methyl ester", "O=[N+]([O-])c1ccc(O[C@@H]2O[C@H](C(=O)OC)[C@@H](O)[C@H](O)[C@H]2O)cc1"),
        ("Ethyl glucoside", "CCO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"),
        ("Decyl alpha-D-glucoside", "CCCCCCCCCCO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"),
        ("Benzoic acid acyl glucuronide", "O=C(c1ccccc1)O[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O"),
        ("Estradiol 3-glucoside", "C[C@]12CC[C@H]3[C@@H](CCc4cc(O[C@@H]5O[C@H](CO)[C@@H](O)[C@H](O)[C@H]5O)ccc43)[C@@H]1CC[C@@H]2O"),
        ("tert-Butyl glucoside", "CC(C)(C)O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"),
    ] {
        same(name, want);
    }
    // OH が 2 つあって位置がない
    assert!(name2struct::parse("Estradiol glucoside").is_err());
}

/// ボロン酸のジオールエステル (混合物ではない) とトリフルオロボラート。
#[test]
fn boronic_esters() {
    for (name, want) in [
        ("(3-Chloro-1H-indol-6-yl)boronic acid pinacol ester", "CC1(C)OB(c2ccc3c(Cl)c[nH]c3c2)OC1(C)C"),
        ("(4-aminophenyl)boronic acid pinacol ester hydrochloride", "Cl.CC1(C)OB(c2ccc(N)cc2)OC1(C)C"),
        ("Pyridine-3-boronic acid neopentylglycol ester", "CC1(C)COB(c2cccnc2)OC1"),
        ("2,6-Dimethylphenylboronic acid MIDA ester", "B1(OC(=O)CN(CC(=O)O1)C)c1c(C)cccc1C"),
        ("9,9-Dimethylfluorene-2,7-diboronic acid bis(pinacol) ester", "CC1(C)c2cc(B3OC(C)(C)C(C)(C)O3)ccc2-c2ccc(B3OC(C)(C)C(C)(C)O3)cc21"),
        ("Potassium 2-thiophenetrifluoroborate", "[K+].F[B-](F)(F)c1cccs1"),
        ("Potassium trifluoro(2-phenylcyclopropyl)borate", "[K+].F[B-](F)(F)C1CC1c1ccccc1"),
        ("Propane-1,2-diol, butylboronate", "CCCCB1OCC(C)O1"),
    ] {
        same(name, want);
    }
}

/// P, As の 6 員環に読まれていたホスフィン、`azine`、`thiol`。
#[test]
fn phosphines_and_azines() {
    for (name, want) in [
        ("diphenyl-1-pyrenylphosphine", "c1ccc(cc1)P(c1ccccc1)c1ccc2ccc3cccc4ccc1c2c34"),
        ("Phosphine oxide, diphenyl-1-naphthalenyl-", "O=P(c1ccccc1)(c1ccccc1)c1cccc2ccccc12"),
        ("dimethyl[2-(hydroxymethyl)phenyl]phosphine sulfide", "CP(C)(=S)c1ccccc1CO"),
        ("Tetramethyldiphosphine", "CP(C)P(C)C"),
        ("Diphosphine, tetracyclohexyl-", "C1CCC(CC1)P(C1CCCCC1)P(C1CCCCC1)C1CCCCC1"),
        ("Tetramethyldiphosphine disulfide", "CP(C)(=S)P(C)(C)=S"),
        ("Benzophenone azine", "c1ccc(cc1)C(=NN=C(c1ccccc1)c1ccccc1)c1ccccc1"),
        ("2-Naphthyl thiol", "Sc1ccc2ccccc2c1"),
        ("3-phenylpropane thiol", "SCCCc1ccccc1"),
        ("2-Propanone, azine", "CC(C)=NN=C(C)C"),
    ] {
        same(name, want);
    }
    for bad in ["Nonyltriphenylphosphine", "Cysteine thiol"] {
        assert!(name2struct::parse(bad).is_err(), "{bad}");
    }
}

/// ハイフンもプライムも抜けた登録名の環の集合。
#[test]
fn squashed_biaryls() {
    for (name, want) in [
        ("NN(33dimethylbiphenyl44diyl)bis(2methylpropanamide)", "CC(C)C(=O)Nc1ccc(cc1C)-c1ccc(NC(=O)C(C)C)c(C)c1"),
        ("3bromoN(4nitrobiphenyl4yl)benzamide", "O=C(Nc1ccc(cc1)-c1ccc(cc1)[N+](=O)[O-])c1cccc(Br)c1"),
        ("3(((E)(3nitro22bithiophen5yl)methylidene)amino)benzoicacid", "O=C(O)c1cccc(c1)/N=C/c1cc([N+](=O)[O-])c(s1)-c1cccs1"),
        ("Biphenyl44diylbis(4bromo3nitrobenzoate)", "O=C(Oc1ccc(cc1)-c1ccc(OC(=O)c2ccc(Br)c([N+](=O)[O-])c2)cc1)c1ccc(Br)c([N+](=O)[O-])c1"),
        ("NNbis((E)(4nitrophenyl)methylidene)biphenyl44diamine", "O=[N+]([O-])c1ccc(cc1)/C=N/c1ccc(cc1)-c1ccc(cc1)/N=C/c1ccc(cc1)[N+](=O)[O-]"),
    ] {
        same(name, want);
    }
}

/// ロカントのない `…oxohydroquinolyl` は N で付く。
#[test]
fn oxohydro_rings_attach_at_n() {
    for (name, want) in [
        ("N-(3-chlorophenyl)-2-(4-methyl-2-oxohydroquinolyl)acetamide", "Cc1cc(=O)n(CC(=O)Nc2cccc(Cl)c2)c2ccccc12"),
        ("Ethyl 2-(4-oxohydroquinolyl)acetate", "CCOC(=O)Cn1ccc(=O)c2ccccc12"),
        ("2-furyl-N-[2,2,2-trichloro-1-(4-methyl-6-oxohydropyrimidinyl)ethyl]carboxamide", "O=C(NC(C(Cl)(Cl)Cl)n1cnc(C)cc1=O)c1ccco1"),
    ] {
        same(name, want);
    }
}

/// 連結基の N に付く置換基と、アミノ酸のアミドのアシル。
#[test]
fn bridged_nitrogens_and_amino_amides() {
    for (name, want) in [
        ("4-[(3-hydroxy-benzoyl)-hydrazonomethyl]-benzoic acid", "O=C(O)c1ccc(cc1)C=NNC(=O)c1cccc(O)c1"),
        ("N-(Furan-2-ylmethylene-hydrazinocarbonylmethyl)-N-phenyl-benzenesulfonamide", "O=C(CN(c1ccccc1)S(=O)(=O)c1ccccc1)NN=Cc1ccco1"),
        ("trans-4-(Boc-aminomethyl)cyclohexanemethylamine", "CC(C)(C)OC(=O)NC[C@H]1CC[C@H](CN)CC1"),
        ("N-Cyclohexylcarbamoylmethyl-N'-thiazol-2-yl-N-o-tolyl-succinamide", "Cc1ccccc1N(CC(=O)NC1CCCCC1)C(=O)CCC(=O)Nc1nccs1"),
        ("N-Acetyl-L-tyrosinamide", "CC(=O)N[C@@H](Cc1ccc(O)cc1)C(N)=O"),
        ("N-acetyl-N-[(1-phenyl-1H-tetrazol-5-yl)methyl]-L-histidinamide", "CC(=O)N[C@@H](Cc1c[nH]cn1)C(=O)NCc1nnnn1-c1ccccc1"),
        ("glycyl-N-propan-2-yl-L-valinamide", "CC(C)NC(=O)[C@@H](NC(=O)CN)C(C)C"),
        ("L-Ornithyl-4-fluoro-N-6-quinolinyl-D-phenylalaninamide", "NCCC[C@H](N)C(=O)N[C@H](Cc1ccc(F)cc1)C(=O)Nc1ccc2ncccc2c1"),
        ("N,N-Diethylthiophosphoramidic dichloride", "CCN(CC)P(=S)(Cl)Cl"),
        ("2((4Chlorophenyl)methanesulfonylamino)npyridin4ylmethylacetamide", "CS(=O)(=O)N(CC(=O)NCc1ccncc1)c1ccc(Cl)cc1"),
    ] {
        same(name, want);
    }
}

/// 位置の書き方が省かれた名前。
#[test]
fn implied_positions() {
    for (name, want) in [
        ("2-Hydroxy-4-(trifluoromethyl)phenylacetic acid", "O=C(O)Cc1ccc(cc1O)C(F)(F)F"),
        ("2-hydroxy-2-phenylacetic acid", "O=C(O)C(O)c1ccccc1"),
        ("L-3-Pyridylalanine", "N[C@@H](Cc1cccnc1)C(=O)O"),
        ("Fmoc-DL-3-thienylalanine", "O=C(NC(Cc1ccsc1)C(=O)O)OCC1c2ccccc2-c2ccccc12"),
        ("tert-butyl (S)-1-(carbamoylmethylamino)-3-cyclohexyl-propan-2-ylcarbamate", "CC(C)(C)OC(=O)N[C@H](CNCC(N)=O)CC1CCCCC1"),
        ("(S)-N-Phenylacetyl-beta-phenylalanine", "O=C(O)C[C@H](NC(=O)Cc1ccccc1)c1ccccc1"),
        ("N-benzyl-1-phenyl-prop-2-ylamine", "CC(Cc1ccccc1)NCc1ccccc1"),
        ("4-(2,3-Dimethylindolyl)butanoic acid", "Cc1c(C)n(CCCC(=O)O)c2ccccc12"),
        ("1-(2-Phenylpyrrolyl)acetone", "CC(=O)Cn1cccc1-c1ccccc1"),
        ("2-(4,5,6,7-Tetrahydroindolyl)ethan-1-ol", "OCCn1ccc2CCCCc12"),
    ] {
        same(name, want);
    }
}

/// 二酸の両方がアミドの名前。
#[test]
fn diacid_bisamides() {
    for (name, want) in [
        ("Hexanedioic acid bis(benzylamide)", "O=C(CCCCC(=O)NCc1ccccc1)NCc1ccccc1"),
        ("Pyrimidine-4,6-dicarboxylic Acid Dibenzylamide", "O=C(NCc1ccccc1)c1cc(ncn1)C(=O)NCc1ccccc1"),
        ("3-Hydroxy-pentanedioic acid, bis-(heptyl-methyl-amide)", "CCCCCCCN(C)C(=O)CC(O)CC(=O)N(C)CCCCCCC"),
        ("benzylmalonic acid N,N'-dimethylamide", "CNC(=O)C(Cc1ccccc1)C(=O)NC"),
    ] {
        same(name, want);
    }
}

/// エステルの語・塩の語の空白が抜けた名前。
#[test]
fn squashed_ester_words() {
    for (name, want) in [
        ("tert-Butyl{1-[2-oxoethyl]piperidin-4-yl}carbamate", "CC(C)(C)OC(=O)NC1CCN(CC=O)CC1"),
        ("(R)-benzyl(1-phenoxypropan-2-yl)carbamate", "C[C@H](COc1ccccc1)NC(=O)OCc1ccccc1"),
        ("Ethyl(4-hydroxy-1,3-thiazol-2-yl)acetate", "CCOC(=O)Cc1nc(O)cs1"),
        ("Diethyl(5-hexylthiophen-2-yl)methylphosphonate", "CCCCCCc1ccc(s1)CP(=O)(OCC)OCC"),
        ("(9H-fluoren-9-yl)methyl(4-hydroxyphenyl)carbamate", "O=C(Nc1ccc(O)cc1)OCC1c2ccccc2-c2ccccc12"),
        ("Docosanyl-p-toluenesulfonate", "CCCCCCCCCCCCCCCCCCCCCCOS(=O)(=O)c1ccc(C)cc1"),
        ("Methyl3-(aminomethyl)benzoatehydrochloride", "COC(=O)c1cccc(CN)c1.Cl"),
        ("4-Amino-biphenyl-3-carboxylicacidmethylester", "COC(=O)c1cc(ccc1N)-c1ccccc1"),
    ] {
        same(name, want);
    }
}

/// 多塩基酸の一部・別々の基のエステルとアミド、酸 1 つのアミドの 2 つの基。
#[test]
fn polyacid_esters_and_amides() {
    for (name, want) in [
        ("Pyrrolidine-1,2-dicarboxylic acid 1-tert-butyl ester", "CC(C)(C)OC(=O)N1CCCC1C(=O)O"),
        ("1,2-Cyclohexanedicarboxylic acid, 1-(phenylmethyl) ester", "OC(=O)C1CCCCC1C(=O)OCc1ccccc1"),
        ("Pyrrolidine-1,2-dicarboxylic acid 1-benzylamide 2-[(2-ethyl-phenyl)-amide]", "CCc1ccccc1NC(=O)C1CCCN1C(=O)NCc1ccccc1"),
        ("1H-Imidazole-4,5-dicarboxylic acid, 5-diethylamide 4-[(4-nitro-phenyl)-amide]", "CCN(CC)C(=O)c1[nH]cnc1C(=O)Nc1ccc(cc1)[N+](=O)[O-]"),
        ("pyridine-3,5-dicarboxylic acid 3-amide 5-methyl ester", "COC(=O)c1cncc(c1)C(N)=O"),
        ("Hexanedioic acid bis-[(1-methyl-2-phenyl-ethyl)-amide]", "CC(Cc1ccccc1)NC(=O)CCCCC(=O)NC(C)Cc1ccccc1"),
        ("5-Bromo-thiophene-2-sulfonic acid bis-(2-hydroxy-ethyl)-amide", "OCCN(CCO)S(=O)(=O)c1ccc(Br)s1"),
        ("Thiazole-4-carboxylic acid [cyclopentylcarbamoyl-(2-fluoro-phenyl)-methyl]-phenyl-amide", "O=C(NC1CCCC1)C(c1ccccc1F)N(c1ccccc1)C(=O)c1cscn1"),
        ("chroman-4-carboxylic acid methoxy-methyl-amide", "CON(C)C(=O)C1CCOc2ccccc12"),
        ("4-phenylpiperazine-1-carbothioic acid 4-tert-butyl-benzylamide", "CC(C)(C)c1ccc(CNC(=S)N2CCN(CC2)c2ccccc2)cc1"),
        ("Benzoic acid, 2-chloro, dodecyl ester", "CCCCCCCCCCCCOC(=O)c1ccccc1Cl"),
        ("1-Cyclohexyl-5 phenyltetrazole", "C1CCC(CC1)n1nnnc1-c1ccccc1"),
    ] {
        same(name, want);
    }
}

/// 保護基・α位・環の番号・チオカルバモイル。
#[test]
fn misplaced_groups() {
    for (name, want) in [
        ("Fmoc-2-amino-4-phenylbutanoic acid", "O=C(NC(CCc1ccccc1)C(=O)O)OCC1c2ccccc2-c2ccccc12"),
        ("alpha-methoxy-alpha-(trifluoromethyl)phenylacetyl chloride", "COC(C(=O)Cl)(c1ccccc1)C(F)(F)F"),
        ("Carbamic acid, (chloroacetyl)methyl-, phenyl ester", "CN(C(=O)CCl)C(=O)Oc1ccccc1"),
        ("1-(2-Naphthylazo)-2-naphthol", "Oc1ccc2ccccc2c1N=Nc1ccc2ccccc2c1"),
        ("2-Chloro-1-(2,2,4-trimethyl(1,2-dihydroquinolyl))propan-1-one", "CC(Cl)C(=O)N1c2ccccc2C(C)=CC1(C)C"),
        ("[2-Methyl-5-(phenylthiocarbamoylamino)-1h-indol-3-yl]acetic acid", "Cc1[nH]c2ccc(NC(=S)Nc3ccccc3)cc2c1CC(=O)O"),
    ] {
        same(name, want);
    }
}

/// AutoNom の `-(E)-ylidene`、酸のヒドラジド、N-アシル-N-アルキルアミノ、ジアシル酒石酸。
#[test]
fn ylidene_hydrazides_and_acylamino() {
    for (name, want) in [
        ("3-[1-phenyl-meth-(Z)-ylidene]-1,3-dihydro-indol-2-one", "O=C1Nc2ccccc2/C1=C/c1ccccc1"),
        ("5-Thiophen-2-yl-2H-pyrazole-3-carboxylic acid [2-oxo-1,2-dihydro-indol-(3Z)-ylidene]-hydrazide", "O=C(N/N=C1\\C(=O)Nc2ccccc21)c1cc(-c2cccs2)n[nH]1"),
        ("Morpholin-4-yl-acetic acid (4-methoxy-benzylidene)-hydrazide", "COc1ccc(C=NNC(=O)CN2CCOCC2)cc1"),
        ("2-Nitrobenzeneacetic acid 2-[(2,5-dimethoxyphenyl)methylene]hydrazide", "COc1ccc(OC)c(C=NNC(=O)Cc2ccccc2[N+](=O)[O-])c1"),
        ("4-[(3-Furanylcarbonyl)methylamino]butanoic acid", "CN(CCCC(=O)O)C(=O)c1ccoc1"),
        ("4-[[(4-chlorophenyl)sulfonyl]methylamino]butanoic acid", "CN(CCCC(=O)O)S(=O)(=O)c1ccc(Cl)cc1"),
        ("Di-p-toluoyl-L-tartaric acid", "Cc1ccc(cc1)C(=O)O[C@H]([C@@H](OC(=O)c1ccc(C)cc1)C(=O)O)C(=O)O"),
        ("3'-Amino-2',3'-dideoxy-5'-O-toluoyluridine", "Cc1ccc(cc1)C(=O)OC[C@H]1O[C@H](C[C@@H]1N)n1ccc(=O)[nH]c1=O"),
    ] {
        same(name, want);
    }
}

/// アルドン酸・ラクトン・アミド。
#[test]
fn aldonic_acids() {
    for (name, want) in [
        ("D-glucono-1,5-lactone", "OC[C@H]1OC(=O)[C@H](O)[C@@H](O)[C@@H]1O"),
        ("2-deoxy-D-erythro-pentonic acid", "OC[C@@H](O)[C@@H](O)CC(=O)O"),
        ("N-dodecyl-D-gluconamide", "CCCCCCCCCCCCNC(=O)[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"),
        ("Xylonic acid, 1,4-lactone", "OCC1OC(=O)C(O)C1O"),
    ] {
        same(name, want);
    }
    let a = name2struct::parse("2,3:5,6-di-O-isopropylidene-D-mannono-1,4-lactone").expect("lactone");
    same("D-Mannonic acid, 2,3:5,6-di-O-(1-methylethylidene)-, gamma-lactone", &a.to_smiles().unwrap());
}

/// 骨格を変えたステロイド (`19-nor`, `9,19-cyclo`, `D-homo`, `9,10-seco`) と立体の並び。
#[test]
fn modified_steroid_parents() {
    let artenol = name2struct::parse("cycloartenol").expect("cycloartenol").to_smiles().unwrap();
    same("9,19-Cyclolanost-24-en-3-ol, (3beta)-", &artenol);
    same("9,19-Cyclo-9beta-lanost-24-en-3beta-ol", &artenol);
    for (name, want) in [
        ("17alpha-ethynyl-17beta-hydroxy-19-norandrost-4-en-3-one", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@@H]4[C@H]3CC[C@@]21C"),
        ("9,10-Secocholesta-5,7,10(19)-trien-3-ol, (3beta,5Z,7E)-", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CCC/C2=C\\C=C/3\\C[C@H](CCC3=C)O)C"),
        ("D-Homopregna-4,16-diene-3,20-dione", "CC(=O)[C@H]1C=CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C"),
        ("3-Methoxy-D-homoestra-1,3,5(10)-triene", "COc1ccc2c(c1)CC[C@@H]1[C@@H]2CC[C@]2(C)CCCC[C@@H]12"),
        ("5beta,14beta-Androstane-3,17-dione", "C[C@]12CC[C@H]3[C@@H](CC[C@@H]4CC(=O)CC[C@]34C)[C@H]1CCC2=O"),
        ("(1r,3r,7e,17beta)-17-methyl-9,10-Secoestra-5,7-Diene-1,3-Diol", "C[C@H]1CC[C@H]2/C(CCC[C@]12C)=C/C=C1C[C@@H](O)C[C@H](O)C1"),
        ("Cholest-5-en-3-ol (3beta)-, 3-(4-chlorobutanoate)", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]1[C@H]2CC=C2[C@@]1(CC[C@@H](C2)OC(CCCCl)=O)C)C"),
    ] {
        same(name, want);
    }
}

/// 倒置した酸アミドと糖、登録番号の前置き、2 つの基のアミド。
#[test]
fn inverted_headings_and_two_group_amides() {
    for (name, want) in [
        ("1H-Indole-3-carboxylic acid, 1-methyl-, (1-methylpiperidin-4-yl)amide", "Cn1cc(C(=O)NC2CCN(C)CC2)c2ccccc12"),
        ("Benzoic acid, 4-butoxy-3,5-dichloro-, hydrazide", "CCCCOc1c(Cl)cc(C(=O)NN)cc1Cl"),
        ("1H-Pyrazole-3-carboxylic acid methylphenylamide", "CN(c1ccccc1)C(=O)c1cc[nH]n1"),
        ("2-Azidoacrylic acid butylmethylamide", "CCCCN(C)C(=O)C(=C)N=[N+]=[N-]"),
        ("N-(4-chlorophenyl)morpholin-4-ylcarboxamide", "O=C(Nc1ccc(Cl)cc1)N1CCOCC1"),
        ("N,N-diethylphenothiazin-10-ylcarboxamide", "CCN(CC)C(=O)N1c2ccccc2Sc2ccccc12"),
        ("Xylofuranose, 1,2:3,5-di-O-isopropylidene-, alpha-D-", "CC1(C)OC[C@H]2O[C@@H]3OC(C)(C)O[C@@H]3[C@H]2O1"),
        ("9-beta-D-psicofuranosyladenine", "Nc1ncnc2c1ncn2[C@]1(CO)O[C@H](CO)[C@@H](O)[C@H]1O"),
        ("NCGC00380860-01_C22H32O4_4-hydroxybenzoic acid", "OC(=O)c1ccc(O)cc1"),
    ] {
        same(name, want);
    }
}

/// 片方だけのエステル、酸塩化物、NNO/ONN-アゾキシ、丸括弧の縮合位置、ハロ硫酸。
#[test]
fn half_esters_azoxy_and_halosulfates() {
    for (name, want) in [
        ("succinic acid mono-(2-phenylethyl) ester", "OC(=O)CCC(=O)OCCc1ccccc1"),
        ("Diethylmalonic acid, monochloride, 4-nitrophenyl ester", "CCC(CC)(C(=O)Cl)C(=O)Oc1ccc(cc1)[N+](=O)[O-]"),
        ("phosphoric acid mono-(2-phenylethyl) ester", "OP(=O)(O)OCCc1ccccc1"),
        ("phosphoric acid dibenzyl ester", "OP(=O)(OCc1ccccc1)OCc1ccccc1"),
        ("1-(Benzyloxy)-4-{(Z)-[4-(benzyloxy)phenyl]-NNO-azoxy}benzene", "C1=CC=C(C=C1)COC2=CC=C(C=C2)/N=[N+](/C3=CC=C(C=C3)OCC4=CC=CC=C4)\\[O-]"),
        ("1-Bromo-1-(tert-butyl-ONN-azoxy)cyclohexane", "CC(C)(C)[N+]([O-])=NC1(Br)CCCCC1"),
        ("2-phenyl-1H-benz(de)isoquinoline-1,3(2H)-dione", "O=C1N(c2ccccc2)C(=O)c2cccc3cccc1c23"),
        ("chlorosulfuric acid, ethyl ester", "CCOS(=O)(=O)Cl"),
        ("1-Ethyl-3-methylimidazolium fluorosulfate", "CCn1cc[n+](C)c1.[O-]S(=O)(=O)F"),
        ("difluorophosphoric acid", "OP(=O)(F)F"),
    ] {
        same(name, want);
    }
    // 2 つのカルボキシ基が違えば決まらない
    assert!(name2struct::parse("phenylsuccinic acid mono-(2-phenylethyl) ester").is_err());
}

#[test]
fn prostanoids_and_sphingoids() {
    for (name, want) in [
        ("Prostaglandin E2", "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@@H]1C/C=C\\CCCC(=O)O)O)O"),
        ("(5Z,11alpha,13E,15S)-11,15-dihydroxy-9-oxoprosta-5,13-dien-1-oic acid", "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@@H]1C/C=C\\CCCC(=O)O)O)O"),
        ("Prostaglandin H3", "CC/C=C\\C[C@@H](/C=C/[C@H]1[C@H]2C[C@@H]([C@@H]1C/C=C\\CCCC(=O)O)OO2)O"),
        ("Prostaglandin C2", "CCCCC[C@@H](/C=C/C1=CCC(=O)[C@@H]1C/C=C\\CCCC(=O)O)O"),
        // 8 位は面の基準の原子でもある
        ("8-Isoprostaglandin E2", "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@H]1C/C=C\\CCCC(=O)O)O)O"),
        ("prostaglandin D2 ethanolamide", "CCCCC[C@@H](/C=C/[C@@H]1[C@H]([C@H](CC1=O)O)C/C=C\\CCCC(=O)NCCO)O"),
        ("prostanoic acid", "CCCCCCCC[C@H]1CCC[C@@H]1CCCCCCC(=O)O"),
        // 二重結合の接尾語の前の E/Z
        ("Pentadec-4z-enal", "CCCCCCCCCC/C=C\\CCC=O"),
        ("5S,14R,15S-trihydroxyicosa-6E,8Z,10E,12E,17Z-pentaenoic acid", "CC/C=C\\C[C@@H]([C@@H](/C=C/C=C/C=C\\C=C\\[C@H](CCCC(=O)O)O)O)O"),
        ("N-(2R-hydroxy-tetradecanoyl)-sphing-4E,8E-dienine", "CCCCCCCCCCCC[C@H](C(=O)N[C@@H](CO)[C@@H](/C=C/CC/C=C/CCCCCCCCC)O)O"),
        ("N-(hexadecanoyl)-1-beta-glucosyl-4E,8E-sphingadienine", "CCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O)[C@@H](/C=C/CC/C=C/CCCCCCCCC)O"),
    ] {
        same(name, want);
    }
}

#[test]
fn greek_positions_peptide_acyls_and_lactones() {
    for (name, want) in [
        // セフェム・ペナムの母核の配置
        ("6beta-aminopenicillanic acid", "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)N)C(=O)O)C"),
        // α は酢酸の側
        ("alpha-hydroxyphenylacetic acid", "OC(c1ccccc1)C(=O)O"),
        ("5-(alpha-methylstyryl)furan-2-carboxylic acid", "CC(=Cc1ccccc1)c1ccc(C(=O)O)o1"),
        ("alpha-amylcinnamyl acetate", "CCCCCC(=Cc1ccccc1)COC(C)=O"),
        // 括弧の中で終わるアシルの並び
        ("N-acetyl-L-alanyl-N-epsilon-acetyl-L-lysyl-L-alaninamide", "C[C@@H](C(=O)N)NC(=O)[C@H](CCCCNC(=O)C)NC(=O)[C@H](C)NC(=O)C"),
        ("4-[(tyrosylglycyl)amino]benzoic acid", "NC(Cc1ccc(O)cc1)C(=O)NCC(=O)Nc1ccc(C(=O)O)cc1"),
        ("N-(1-glycyl-L-prolyl)-alanine", "CC(C(=O)O)NC(=O)[C@@H]1CCCN1C(=O)CN"),
        ("gamma-benzylglutamylalanine", "CC(NC(=O)C(N)CC(C(=O)O)Cc1ccccc1)C(=O)O"),
        // ギリシャ文字の位置
        ("gamma-chloro-p-fluorobutyrophenone", "ClCCCC(=O)c1ccc(F)cc1"),
        ("alpha-piperidino-o-cresol", "Oc1ccccc1CN1CCCCC1"),
        ("alpha,alpha-bis(4-hydroxyphenyl)-o-cresol", "Oc1ccccc1C(c1ccc(O)cc1)c1ccc(O)cc1"),
        ("2-(beta-methoxyethoxy)phenol", "COCCOc1ccccc1O"),
        ("omega-(3-indolyl)undecanoic acid", "OC(=O)CCCCCCCCCCc1c[nH]c2ccccc12"),
        ("1-(alpha-naphthoxy)-2-propanol", "CC(O)COc1cccc2ccccc12"),
        // ラクトン・ラクタムは酸の鎖の番号 (鎖にない番号があれば環の番号)
        ("3-acetoxy-gamma-butyrolactone", "CC(=O)OC1COC(=O)C1"),
        ("alpha,alpha-dimethyl-beta-propiolactone", "CC1(C)COC1=O"),
        ("7-heptylcaprolactone", "CCCCCCCC1CCCCC(=O)O1"),
        ("N-methyl-epsilon-caprolactam", "CN1CCCCCC1=O"),
        ("alpha-amino-epsilon-caprolactam", "NC1CCCCNC1=O"),
    ] {
        same(name, want);
    }
}

/// アルカロイドの母体水素化物、括弧の中のステロイドの α/β、切れた陽イオンの語、枝分かれした糖鎖
#[test]
fn alkaloid_parents_saponins_and_cation_words() {
    for (name, want) in [
        ("eburnamenine", "CC[C@@]12CCCN3[C@@H]1C1=C(CC3)C3=CC=CC=C3N1C=C2"),
        ("eburnamenin-14(15H)-one", "CC[C@@]12CCCN3[C@@H]1C1=C(CC3)C3=CC=CC=C3N1C(=O)C2"),
        ("Ajmalanium, 17,21-dihydroxy-4-propyl-, (17R,21alpha)-", "CC[C@@H]1[C@H]([N+]2([C@H]3C[C@@H]1C1[C@@H]2C[C@]2([C@@H]1O)[C@H]3N(C1=CC=CC=C21)C)CCC)O"),
        ("3-(6-methyl-8alpha-ergolinyl)-1,1-diethylurea", "CCN(CC)C(=O)N[C@H]1C[C@H]2[C@@H](CC3=CNC4=CC=CC2=C34)N(C1)C"),
        // α/β はその母体の括弧・語の頭に移す
        ("5alpha-pregnan-3beta-yl methyl ether", "CC[C@H]1CC[C@@H]2[C@@]1(CC[C@H]1[C@H]2CC[C@@H]2[C@@]1(CC[C@@H](C2)OC)C)C"),
        ("4-(5alpha-androstan-3beta-yl)phenol", "C[C@@]12CCC[C@H]1[C@@H]1CC[C@H]3C[C@H](CC[C@]3(C)[C@H]1CC2)c1ccc(O)cc1"),
        // 陽イオンの語
        ("benzyl pyridinium chloride", "c1ccc(cc1)C[n+]1ccccc1.[Cl-]"),
        ("2-chloroethyl trimethylammonium chloride", "ClCC[N+](C)(C)C.[Cl-]"),
        ("tetrabutyl phosphonium acetate", "CCCC[P+](CCCC)(CCCC)CCCC.CC(=O)[O-]"),
        ("methyl triethylammonium malonate", "COC(=O)CC(=O)[O-].CC[NH+](CC)CC"),
        // 1 語に続けた 2 つの基
        ("2,2-difluoroethyldifluoromethyl ether", "FC(F)COC(F)F"),
        ("benzylchloromethyl ether", "ClCOCc1ccccc1"),
        // 枝分かれした糖鎖
        (
            "methyl alpha-L-rhamnopyranosyl-(1->2)-[alpha-L-rhamnopyranosyl-(1->4)]-beta-D-glucopyranoside",
            "CO[C@@H]1O[C@H](CO)[C@@H](O[C@@H]2O[C@@H](C)[C@H](O)[C@@H](O)[C@H]2O)[C@H](O)[C@H]1O[C@@H]1O[C@@H](C)[C@H](O)[C@@H](O)[C@H]1O",
        ),
        // 17α は E 環の外の OH (pennogenin)
        ("(3beta,17alpha,25R)-spirost-5-ene-3,17-diol", "C[C@@H]1CC[C@@]2([C@H]([C@]3([C@@H](O2)C[C@@H]4[C@@]3(CC[C@H]5[C@H]4CC=C6[C@@]5(CC[C@@H](C6)O)C)C)O)C)OC1"),
    ] {
        same(name, want);
    }
}

/// トロパンの CAS 名、天然物のアシル、文字化けした α/β、エステルの塩
#[test]
fn tropanes_natural_acyls_and_ester_salts() {
    for (name, want) in [
        ("1-alpha-H,5-alpha-H-tropan-3-ol", "C1C[C@H]2CC(C[C@@H]1N2C)O"),
        ("tropanyl benzilate", "O=C(OC1C[C@H]2CC[C@@H](C1)N2C)C(O)(c1ccccc1)c1ccccc1"),
        ("tropan-3-ol, diphenylglycolate, hydrochloride", "O=C(OC1C[C@H]2CC[C@@H](C1)N2C)C(O)(c1ccccc1)c1ccccc1.Cl"),
        ("3-tigloyloxybutan-1-ol", "C/C=C(C)/C(=O)OC(C)CCO"),
        ("4-acetoxyphenyl isovaleroyloxyacetate", "CC(=O)Oc1ccc(cc1)OC(=O)COC(=O)CC(C)C"),
        // `|A` は α と β のどちらが崩れたか分からない → 立体なし
        ("(3|A)-androstan-3-ol", "C[C@@]12CCC[C@H]1[C@@H]1CCC3CC(O)CC[C@]3(C)[C@H]1CC2"),
        ("4-chloro-|A-methylbenzenemethanamine", "CC(N)c1ccc(Cl)cc1"),
        ("4-aminobenzoic acid ethyl ester maleate", "CCOC(=O)c1ccc(N)cc1.OC(=O)/C=C\\C(=O)O"),
        // 立体の部分が母体の直前・頭の a/b・GC-MS の表の大文字
        ("7,8-didehydro-4,5-epoxy-17-methyl-(5alpha,6alpha)-morphinan-3,6-diol", "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"),
        ("(3b,5a)-3-hydroxyandrostan-17-one", "C[C@]12CC[C@@H](C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C)O"),
        ("5A-Androstan-3B-ol", "C[C@@]12CCC[C@H]1[C@@H]1CC[C@H]3C[C@@H](O)CC[C@]3(C)[C@H]1CC2"),
        ("cadina-4,9-diene", "CC1=CC2C(CC1)C(C)=CCC2C(C)C"),
        ("(+)-5alpha-androstane", "C[C@@]12CCC[C@H]1[C@@H]1CC[C@H]3CCCC[C@]3(C)[C@H]1CC2"),
    ] {
        same(name, want);
    }
}

#[test]
fn carotenoids_and_retinoids() {
    for (name, want) in [
        ("9-cis-retinoic acid", "CC1=C(C(C)(C)CCC1)/C=C/C(C)=C\\C=C\\C(C)=C\\C(O)=O"),
        ("all-trans-4-hydroxyretinol", "CC1=C(C(C)(C)CCC1O)/C=C/C(C)=C/C=C/C(C)=C/CO"),
        ("Retinoic acid, 5,8-epoxy-5,8-dihydro-, methyl ester", "CC12CCCC(C)(C)C1=CC(O2)/C(C)=C/C=C/C(C)=C/C(=O)OC"),
        ("(3R,3'R)-beta,beta-carotene-3,3'-diol", "CC1=C(C(C)(C)C[C@H](O)C1)/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(C)C[C@@H](O)CC2(C)C"),
        ("12'-apo-beta-caroten-12'-al", "CC1=C(C(C)(C)CCC1)/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=O"),
        ("1'-hydroxy-3',4'-didehydro-1',2'-dihydro-beta,psi-caroten-4-one", "CC1=C(C(C)(C)CCC1=O)/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C=C(C)/C=C/CC(C)(C)O"),
        ("7,8-didehydro-beta,beta-carotene", "CC1=C(C(C)(C)CCC1)C#C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(C)CCCC2(C)C"),
        ("13-apo-beta-carotenone", "CC1=C(C(C)(C)CCC1)/C=C/C(C)=C/C=C/C(C)=O"),
    ] {
        same(name, want);
    }
}

#[test]
fn more_natural_product_parents() {
    for (name, want) in [
        ("matridin-15-one", "C1CC(=O)N2C[C@@H]3CCCN4[C@@H]3[C@@H]([C@H]2C1)CCC4"),
        ("(5alpha,25S)-spirosolan-3beta-ol", "C[C@H]1[C@H]2[C@H](C[C@@H]3[C@@]2(CC[C@H]4[C@H]3CC[C@@H]5[C@@]4(CC[C@@H](C5)O)C)C)OC16CC[C@H](C)CN6"),
        ("cedran-8-ol", "CC1(O)CC[C@@]23C[C@@H]1C([C@@H]2CC[C@H]3C)(C)C"),
        ("thujan-3-one", "CC1C2CC2(CC1=O)C(C)C"),
        ("18-oxayohimban", "C1COC[C@@H]2[C@@H]1C[C@H]3C4=C(CCN3C2)C5=CC=CC=C5N4"),
    ] {
        same(name, want);
    }
}

/// 非 ASCII の文字の途中で切って panic しないこと (読めなくてよい)
#[test]
fn non_ascii_names_do_not_panic() {
    for name in ["3β-hydroxycholest-5-en-ß-one", "9-cisß-(tert-butyl)yl ether", "5A-androstaß-3α-ol", "ß-carotene", "β,β-caroten-3-ol", "12ʹ-apo-β-caroten-12ʹ-al"] {
        let _ = name2struct::parse(name);
    }
}

#[test]
fn lactones_of_hydroxy_acids_and_terpene_parents() {
    for (name, want) in [
        ("4-hydroxypentanoic acid gamma-lactone", "CC1CCC(=O)O1"),
        ("Pentanoic acid, 5-hydroxy-2-methyl-, delta-lactone", "CC1CCCOC1=O"),
        ("2-(2-hydroxyphenyl)pentanedioic acid, gamma-lactone, methyl ester", "COC(=O)CCC1C(=O)Oc2ccccc12"),
        ("4,5-dihydroxydecanoic acid-4-lactone", "CCCCCC(O)C1CCC(=O)O1"),
        ("tirucalla-7,24-dien-3beta-ol", "C[C@@H](CCC=C(C)C)[C@@H]1CC[C@]2([C@]1(CC[C@H]3C2=CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C"),
        ("friedelan-3-one", "C[C@H]1C(=O)CC[C@@H]2[C@@]1(CC[C@H]3[C@]2(CC[C@@]4([C@@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C)C)C)C)C"),
        ("cembra-1,3,7,11-tetraene", "CC(C)C1=CC=C(C)CCC=C(C)CCC=C(C)CC1"),
    ] {
        same(name, want);
    }
}

#[test]
fn camphor_family_and_pinanediol_boronates() {
    for (name, want) in [
        ("(1S)-(+)-10-camphorsulfonic acid", "CC1([C@@H]2CC[C@]1(C(=O)C2)CS(=O)(=O)O)C"),
        ("10-camphorsulphonic acid", "CC1(C2CCC1(C(=O)C2)CS(=O)(=O)O)C"),
        ("(+)-camphor", "C[C@@]12CC[C@@H](C1(C)C)CC2=O"),
        ("3-bromocamphor", "CC12CCC(C1(C)C)C(Br)C2=O"),
        ("(+)-camphorquinone", "C[C@]12CC[C@H](C1(C)C)C(=O)C2=O"),
        ("(+)-camphoric acid", "C[C@]1(CC[C@@H](C1(C)C)C(=O)O)C(=O)O"),
        ("camphanic chloride", "CC1(C2(CCC1(C(=O)O2)C)C(=O)Cl)C"),
        ("(1S)-(-)-2,10-camphorsultam", "CC1([C@@H]2CC[C@]13CS(=O)(=O)N[C@@H]3C2)C"),
        ("N-acetyl-(2R)-bornane-10,2-sultam", "CC1([C@@H]2CC[C@]13CS(=O)(=O)N([C@@H]3C2)C(C)=O)C"),
        ("(-)-menthol", "C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C"),
        ("D-borneol", "C[C@@]12CC[C@@H](C1(C)C)C[C@@H]2O"),
        ("exo-norbornyl chloride", "ClC1CC2CCC1C2"),
        ("(R)-BoroLeu-(+)-Pinanediol", "B1(O[C@@H]2C[C@@H]3C[C@H]([C@@]2(O1)C)C3(C)C)[C@H](CC(C)C)N"),
    ] {
        same(name, want);
    }
}

#[test]
fn unbalanced_bracket_before_a_suffix_does_not_panic() {
    for name in ["benzene(carboxamide", "7,7-dimethyl(carboxamide", "(carboxamide", "pyridine-2-[carbothioamide", "é)carboxamide", "N-hexyl-)2-(5H-[1,2,4]tria", "2-(5H-[1,2,4]tr"] {
        let _ = name2struct::parse(name);
    }
}

#[test]
fn greek_locants_before_numbered_groups() {
    for (name, want) in [
        ("alpha-2-propen-1-ylbenzenemethanol", "OC(CC=C)c1ccccc1"),
        ("6-bromo-alpha-2-propen-1-yl-1,3-benzodioxole-5-methanol", "OC(CC=C)c1cc2OCOc2cc1Br"),
        ("alpha-2-thiazolyl-3-pyridinemethanol", "OC(c1nccs1)c1cccnc1"),
        ("alpha-phenyl-3-pyridylacetonitrile", "N#CC(c1ccccc1)c1cccnc1"),
        ("alpha-chloro-6-methoxy-2-naphthylacetic acid", "COc1ccc2cc(ccc2c1)C(Cl)C(=O)O"),
        ("alpha-methyl-1-naphthylacetic acid", "CC(C(=O)O)c1cccc2ccccc12"),
        ("alpha-methylbenzenemethanimine", "CC(=N)c1ccccc1"),
        ("benzeneethanimine", "N=CCc1ccccc1"),
        ("N-phenylbenzenemethanimine", "c1ccccc1C=Nc1ccccc1"),
    ] {
        same(name, want);
    }
}

#[test]
fn glycan_chains_inside_brackets_and_apiose() {
    // OPSIN 2.9.0 の読み
    let xyl_glc = "[C@@H]1([C@H](O)[C@@H](O)[C@H](O)CO1)O[C@H]1[C@@H](O[C@@H]([C@H]([C@@H]1O)O)CO)OC1=CC=C(C(=O)O)C=C1";
    for (name, want) in [
        ("4-{[beta-D-xylopyranosyl-(1->2)-beta-D-glucopyranosyl]oxy}benzoic acid", xyl_glc),
        ("4-[(O-beta-D-xylopyranosyl-(1-->2)-beta-D-glucopyranosyl)oxy]benzoic acid", xyl_glc),
        // PubChem の "beta-D-apiofuranosyl-(1->6)-D-glucopyranose"
        ("beta-D-apiofuranosyl-(1->6)-D-glucopyranose", "C1[C@@]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H](C(O2)O)O)O)O)O)(CO)O"),
        ("D-apio-beta-D-furanosyl-(1->6)-D-glucopyranose", "C1[C@@]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H](C(O2)O)O)O)O)O)(CO)O"),
        ("phenyl hexopyranosiduronic acid", "OC(=O)C1OC(Oc2ccccc2)C(O)C(O)C1O"),
    ] {
        same(name, want);
    }
    let long = name2struct::parse("phenyl beta-D-xylopyranosyl-(1->2)-beta-D-glucopyranosiduronic acid").unwrap().to_smiles().unwrap();
    let short = name2struct::parse("1-O-phenyl-2-O-(beta-D-xylopyranosyl)-beta-D-glucopyranuronic acid").unwrap().to_smiles().unwrap();
    assert_eq!(molrs::inchi::inchi_of(&long).unwrap(), molrs::inchi::inchi_of(&short).unwrap());
    // 位置のない O- をオルト (2 位の炭素) と読まない
    assert!(name2struct::parse("O-methyl-beta-D-glucopyranose").is_err());
}

#[test]
fn sugar_spellings() {
    // 左の書き方は右と同じ構造
    for (name, same_as) in [
        ("methyl 2-o-benzyl-beta-d-glucopyranoside", "methyl 2-O-benzyl-beta-D-glucopyranoside"),
        ("methyl 3,6-Di-O-(a-D-mannopyranosyl)-b-D-mannopyranoside", "methyl 3,6-di-O-(alpha-D-mannopyranosyl)-beta-D-mannopyranoside"),
        ("phenyl (beta-D-xylopyranosyl)-(1->2)-beta-D-glucopyranoside", "phenyl beta-D-xylopyranosyl-(1->2)-beta-D-glucopyranoside"),
        ("phenyl beta-D-xylopyranosyl-(1,2)-beta-D-gluco-pyranoside", "phenyl beta-D-xylopyranosyl-(1->2)-beta-D-glucopyranoside"),
        ("9-(2-deoxy-beta-D-erythropentofuranosyl)adenine", "9-(2-deoxy-beta-D-ribofuranosyl)adenine"),
        ("9-(3'-ethyl-3'-deoxy-beta-D-ribofuranosyl)adenine", "9-(3-deoxy-3-ethyl-beta-D-ribofuranosyl)adenine"),
        ("1-(beta-ribofuranosyl)uracil", "1-(beta-D-ribofuranosyl)uracil"),
        ("2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosylamine", "1-amino-1-deoxy-2,3,4,6-tetra-O-acetyl-beta-D-glucopyranose"),
        ("alpha-D-glucopyranose 1,2,3,6-tetraacetate", "1,2,3,6-tetra-O-acetyl-alpha-D-glucopyranose"),
        ("methyl 2-deoxy-3,5-di-(p-toluoyl)-D-ribofuranoside", "methyl 2-deoxy-3,5-di-O-(p-toluoyl)-D-ribofuranoside"),
        ("phenyl beta-D-cymaropyranoside", "phenyl 2,6-dideoxy-3-O-methyl-beta-D-allopyranoside"),
        ("arabinopyranosyl fluoride", "pentopyranosyl fluoride"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // PubChem "phenyl 3,4,6-tri-O-acetyl-2-azido-2-deoxy-1-seleno-alpha-d-manno-pyranoside"
    same(
        "phenyl 3,4,6-tri-O-acetyl-2-azido-2-deoxy-1-seleno-alpha-d-manno-pyranoside",
        "CC(=O)OC[C@@H]1[C@H]([C@@H]([C@@H]([C@H](O1)[Se]C2=CC=CC=C2)N=[N+]=[N-])OC(=O)C)OC(=O)C",
    );
    // どこに付くか決まらない
    assert!(name2struct::parse("glucopyranosylluteolin").is_err());
}

#[test]
fn heptoses_umbelliferyl_and_glycosyl_halides() {
    for (name, same_as) in [
        ("3-(2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosyloxy)pyridine", "3-{[2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosyl]oxy}pyridine"),
        ("4-methylumbelliferyl beta-D-glucopyranoside", "4-methyl-2-oxo-2H-chromen-7-yl beta-D-glucopyranoside"),
        ("4-Methylumbelliferyl-beta-D-glucopyranoside", "4-methyl-2-oxo-2H-chromen-7-yl beta-D-glucopyranoside"),
        ("alpha-D-Glucopyranosyl bromide, tetraacetate", "2,3,4,6-tetra-O-acetyl-alpha-D-glucopyranosyl bromide"),
        ("D-Ribofuranosyl chloride, tribenzoate", "2,3,5-tri-O-benzoyl-D-ribofuranosyl chloride"),
        ("9-(5-O[bis(4-methoxyphenyl)phenylmethyl]-beta-Dribofuranosyl)-9Hpurine", "9-(5-O-[bis(4-methoxyphenyl)phenylmethyl]-beta-D-ribofuranosyl)-9H-purine"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // C6 の立体 (D-glycero = R) は CIP で確かめた
    same("methyl D-glycero-alpha-D-manno-heptopyranoside", "CO[C@H]1O[C@H]([C@H](O)CO)[C@@H](O)[C@H](O)[C@@H]1O");
    // CAS: P に OH と OPh
    same("N-(hydroxyphenoxyphosphinyl)glycine", "OC(=O)CNP(=O)(O)Oc1ccccc1");
    assert!(name2struct::parse("4-methylumbelliferylguanidinobenzoate").is_err());
}

#[test]
fn one_word_and_acylated_glycosides() {
    for (name, same_as) in [
        ("12-mercaptododecyl-beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranoside", "12-mercaptododecyl beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranoside"),
        ("Phenyl a-D-thiomannopyranoside", "phenyl 1-thio-alpha-D-mannopyranoside"),
        ("2,3,4,6-tetra-O-acetyl-N-phenyl-beta-D-galactopyranosylamine", "N-(2,3,4,6-tetra-O-acetyl-beta-D-galactopyranosyl)aniline"),
        ("quercetin 3-O-(6''-O-galloyl)-beta-D-glucopyranoside", "quercetin 3-O-(6-O-galloyl-beta-D-glucopyranoside)"),
        ("naphthalen-1-yl-beta-D-glucopyranoside tetraacetate", "naphthalen-1-yl 2,3,4,6-tetra-O-acetyl-beta-D-glucopyranoside"),
        ("beta-D-galactopyranoside pentaacetate", "1,2,3,4,6-penta-O-acetyl-beta-D-galactopyranose"),
        ("phenyl 3-O-p-methoxybenzyl-beta-D-glucopyranoside", "phenyl 3-O-(4-methoxybenzyl)-beta-D-glucopyranoside"),
        ("cholesteryl 6-O-acetyl-alpha-D-glucopyranoside", "cholest-5-en-3beta-yl 6-O-acetyl-alpha-D-glucopyranoside"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // 2 つの分子の混合物に読まない
    let acid = name2struct::parse("19alpha-hydroxyurs-12-en-28-oic acid 3beta-O-beta-D-glucuronopyranoside");
    assert!(acid.map_or(true, |r| r.structure.components.len() == 1));
}

#[test]
fn disaccharide_glycosides_uronates_and_enopyranoses() {
    for (name, same_as) in [
        ("dodecyl beta-D-maltoside", "dodecyl 4-O-(alpha-D-glucopyranosyl)-beta-D-glucopyranoside"),
        ("octyl beta-maltopyranoside", "octyl 4-O-(alpha-D-glucopyranosyl)-beta-D-glucopyranoside"),
        ("4-nitrophenyl beta-D-cellobioside", "4-nitrophenyl 4-O-(beta-D-glucopyranosyl)-beta-D-glucopyranoside"),
        ("4-nitrophenyl beta-lactoside", "4-nitrophenyl 4-O-(beta-D-galactopyranosyl)-beta-D-glucopyranoside"),
        ("naphthalen-1-yl methyl beta-D-glucopyranosiduronate", "naphthalen-1-yl beta-D-glucopyranosiduronic acid methyl ester"),
        ("methyl (phenyl beta-D-glucopyranosid)uronate", "phenyl beta-D-glucopyranosiduronic acid methyl ester"),
        ("methyl 1,2,3,4-tetra-O-acetyl-beta-D-glucopyranuronate", "1,2,3,4-tetra-O-acetyl-beta-D-glucopyranuronic acid methyl ester"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // PubChem の構造
    same("Ethyl 4,6-di-O-acetyl-2,3-dideoxy-alpha-D-erythro-hex-2-enopyranoside", "CCO[C@@H]1C=C[C@@H]([C@H](O1)COC(=O)C)OC(=O)C");
    same("methyl 4-deoxy-beta-L-threo-hex-4-enopyranosiduronic acid", "CO[C@@H]1[C@@H]([C@H](C=C(O1)C(=O)O)O)O");
    same(
        "methyl 2,3,4-tri-O-acetyl-alpha-D-glucopyranosyluronate bromide",
        "CC(=O)O[C@H]1[C@@H]([C@H](O[C@@H]([C@@H]1OC(=O)C)Br)C(=O)OC)OC(=O)C",
    );
    // 6-O の基があればカルボキシラートではない
    assert!(name2struct::parse("4-deoxy-6-O-methyl-L-threo-hex-4-enopyranuronate").is_err());
}

#[test]
fn glycosyl_amino_acids() {
    for (name, same_as) in [
        ("2-Acetamido-2-deoxy-a-D-galactopyranosyl-(N-Fmoc)-L-threonine tert-butyl ester", "N-Fmoc-O-(2-acetamido-2-deoxy-alpha-D-galactopyranosyl)-L-threonine tert-butyl ester"),
        ("2,3,4,6-Tetra-O-acetyl-b-D-glucopyranosyl-N-Fmoc-L-serine pentafluorophenyl ester", "N-Fmoc-O-(2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosyl)-L-serine pentafluorophenyl ester"),
        ("a-D-Mannopyranosyl L-serine", "O-(alpha-D-mannopyranosyl)-L-serine"),
        ("2,3,4,6-Tetra-O-acetyl-b-D-glucopyranosyl-(N2-Fmoc)-L-asparagine tert-butyl ester", "N2-Fmoc-N4-(2,3,4,6-tetra-O-acetyl-beta-D-glucopyranosyl)-L-asparagine tert-butyl ester"),
        ("Nomega-(beta-D-Mannopyranosyl)-L-asparagine", "N4-(beta-D-mannopyranosyl)-L-asparagine"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
}

#[test]
fn natural_phenols_and_sapogenins() {
    // PubChem の構造
    same("Epicatechin", "C1[C@H]([C@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C=C3)O)O)O");
    same("(+)-Epicatechin", "C1[C@@H]([C@@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C=C3)O)O)O");
    same("(-)-Gallocatechin", "C1[C@H]([C@@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C(=C3)O)O)O)O");
    same("Resveratrol", "C1=CC(=CC=C1/C=C/C2=CC(=CC(=C2)O)O)O");
    same("Rhein", "C1=CC2=C(C(=C1)O)C(=O)C3=C(C2=O)C=C(C=C3O)C(=O)O");
    same("Emodin-8-glucoside", "CC1=CC2=C(C(=C1)O)C(=O)C3=C(C2=O)C=C(C=C3O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O");
    same("Vitexin", "C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C(=C(C=C3O)O)[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O");
    same("Diosgenin", "C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)C[C@@H]4[C@@]3(CC[C@H]5[C@H]4CC=C6[C@@]5(CC[C@@H](C6)O)C)C)C)OC1");
    for (name, same_as) in [
        ("3'-methylquercetin", "3'-O-methylquercetin"),
        ("4'-methoxyresveratrol", "trans-4'-O-methylresveratrol"),
        ("3-galloyl-epicatechin", "epicatechin gallate"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // 位置が決まらない、または番号づけが 2 通りある
    for name in ["Rhein disulfate", "Emodin azide", "2-Geranylemodin", "Dihydroresveratrol", "Silyl-epicatechin", "Ecdysone acetate", "pennogenin-3-yl acetate"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn proanthocyanidins_and_located_ester_words() {
    // PubChem の構造
    same("Procyanidin B1", "C1[C@@H]([C@H](OC2=C1C(=CC(=C2[C@@H]3[C@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B2", "C1[C@H]([C@H](OC2=C1C(=CC(=C2[C@@H]3[C@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B3", "C1[C@@H]([C@H](OC2=C1C(=CC(=C2[C@H]3[C@@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B4", "C1[C@H]([C@H](OC2=C1C(=CC(=C2[C@H]3[C@@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B5", "C1[C@H]([C@H](OC2=C1C(=C(C(=C2)O)[C@@H]3[C@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B6", "C1[C@@H]([C@H](OC2=C1C(=C(C(=C2)O)[C@H]3[C@@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B7", "C1[C@@H]([C@H](OC2=C1C(=C(C(=C2)O)[C@@H]3[C@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin B8", "C1[C@H]([C@H](OC2=C1C(=C(C(=C2)O)[C@H]3[C@@H]([C@H](OC4=CC(=CC(=C34)O)O)C5=CC(=C(C=C5)O)O)O)O)C6=CC(=C(C=C6)O)O)O");
    same("Procyanidin C1", "C1[C@H]([C@H](OC2=C1C(=CC(=C2[C@@H]3[C@H]([C@H](OC4=C(C(=CC(=C34)O)O)[C@@H]5[C@H]([C@H](OC6=CC(=CC(=C56)O)O)C7=CC(=C(C=C7)O)O)O)C8=CC(=C(C=C8)O)O)O)O)O)C9=CC(=C(C=C9)O)O)O");
    same("Procyanidin C2", "C1[C@@H]([C@H](OC2=C1C(=CC(=C2[C@H]3[C@@H]([C@H](OC4=C(C(=CC(=C34)O)O)[C@H]5[C@@H]([C@H](OC6=CC(=CC(=C56)O)O)C7=CC(=C(C=C7)O)O)O)C8=CC(=C(C=C8)O)O)O)O)O)C9=CC(=C(C=C9)O)O)O");
    for (name, same_as) in [
        ("epicatechin-(4beta->8)-catechin", "Procyanidin B1"),
        ("(-)-epicatechin-(4beta->8)-(+)-catechin", "Procyanidin B1"),
        ("Gallocatechin 7,3'-di-O-gallate", "O7,O3'-digalloylgallocatechin"),
        ("quercetin 3-sulfate", "O3-sulfoquercetin"),
        ("Catechin 3-O-gallate", "catechin gallate"),
        ("Isoorientin 7-O-rhamnoside", "isoorientin 7-O-alpha-L-rhamnopyranoside"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // A 型は読まない
    assert!(name2struct::parse("epicatechin-(2beta->7,4beta->8)-epicatechin").is_err());
}

#[test]
fn trivial_sterols_and_vitamin_d() {
    // PubChem の構造
    same("Lanosterol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C");
    same("Dihydrolanosterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C");
    same("Cycloartanol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@]2([C@@]1(CC[C@]34[C@H]2CC[C@@H]5[C@]3(C4)CC[C@@H](C5(C)C)O)C)C");
    same("24-Methylenecycloartanol", "C[C@H](CCC(=C)C(C)C)[C@H]1CC[C@@]2([C@@]1(CC[C@]34[C@H]2CC[C@@H]5[C@]3(C4)CC[C@@H](C5(C)C)O)C)C");
    same("Friedelin", "C[C@H]1C(=O)CC[C@@H]2[C@@]1(CC[C@H]3[C@]2(CC[C@@]4([C@@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C)C)C)C)C");
    same("Pomolic Acid", "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CC[C@@H](C5(C)C)O)C)C)[C@@H]2[C@]1(C)O)C)C(=O)O");
    same("Alpha-Spinasterol", "CC[C@H](/C=C/[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3C2=CC[C@@H]4[C@@]3(CC[C@@H](C4)O)C)C)C(C)C");
    same("Fucosterol", "C/C=C(\\CC[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C)/C(C)C");
    same("Isofucosterol", "C/C=C(/CC[C@@H](C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C)\\C(C)C");
    same("Desmosterol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    same("Lathosterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3C2=CC[C@@H]4[C@@]3(CC[C@@H](C4)O)C)C");
    same("Zymosterol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@H]2[C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4)O)C)C");
    same("7-Dehydrocholesterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3C2=CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    same("Calcitriol", "C[C@H](CCCC(C)(C)O)[C@H]1CC[C@@H]\\2[C@@]1(CCC/C2=C\\C=C/3\\C[C@H](C[C@@H](C3=C)O)O)C");
    same("Ergocalciferol", "C[C@H](/C=C/[C@H](C)C(C)C)[C@H]1CC[C@@H]\\2[C@@]1(CCC/C2=C\\C=C/3\\C[C@H](CCC3=C)O)C");
    same("(20S)-Protopanaxadiol", "CC(=CCC[C@@](C)([C@H]1CC[C@@]2([C@@H]1[C@@H](C[C@H]3[C@]2(CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)O)C)O)C");
    same("24-Methylenecholesterol", "C[C@H](CCC(=C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    for (name, same_as) in [
        ("25-hydroxycholecalciferol", "(5Z,7E)-9,10-secocholesta-5,7,10(19)-triene-3beta,25-diol"),
        ("1alpha,25-dihydroxyvitamin D3/1alpha,25-dihydroxycholecalciferol", "calcitriol"),
        // 硫酸エステル (硫酸との混合物ではない)
        ("cholesterol sulfate", "cholesterol hydrogen sulfate"),
        ("estrone sulfate", "O3-sulfoestrone"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    for name in ["calcitriol acetate", "fucosterol methyl ether", "25-hydroxyvitamin D3/24-hydroxycholecalciferol"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn curcumin_phloretin_and_terpenoid_lactones() {
    // PubChem の構造
    same("Phloretin", "C1=CC(=CC=C1CCC(=O)C2=C(C=C(C=C2O)O)O)O");
    same("Phlorizin", "C1=CC(=CC=C1CCC(=O)C2=C(C=C(C=C2O[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO)O)O)O)O)O)O");
    same("Artemisinin", "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C");
    same("Tetrahydrocurcumin", "COC1=C(C=CC(=C1)CCC(=O)CC(=O)CCC2=CC(=C(C=C2)O)OC)O");
    same("Isoliquiritigenin", "C1=CC(=CC=C1/C=C/C(=O)C2=C(C=C(C=C2)O)O)O");
    same("Curcumin", "COC1=C(C=CC(=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC(=C(C=C2)O)OC)O");
    same("Bisdemethoxycurcumin", "C1=CC(=CC=C1/C=C/C(=O)CC(=O)/C=C/C2=CC=C(C=C2)O)O");
    same("Demethoxycurcumin", "COC1=C(C=CC(=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC=C(C=C2)O)O");
    same("Andrographolide", "C[C@@]12CC[C@H]([C@@]([C@H]1CCC(=C)[C@H]2C/C=C/3\\[C@@H](COC3=O)O)(C)CO)O");
    same("dimethoxycurcumin", "COC1=C(C=C(C=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC(=C(C=C2)OC)OC)OC");
    for name in ["(-)-artemisinin", "7-hydroxyartemisinin", "4-nitrophlorizin", "curcumin-d6", "3,4-difluorobenzylidene-curcumin"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn bacteriohopanes() {
    // PubChem の構造
    let tetrol = "C[C@H](CC[C@H]([C@H]([C@H](CO)O)O)O)[C@H]1CC[C@]2([C@H]1CC[C@@]3([C@@H]2CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CCCC5(C)C)C)C)C)C";
    same("32,33,34,35-Bacteriohopanetetrol", tetrol);
    same("(32R,33R,34S)-bacteriohopane-32,33,34,35-tetrol", tetrol);
    for name in ["bacteriohopanehexol", "cholestanehexol", "bacteriohopanetetrol glucosamine"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn flavonoids_with_several_located_words() {
    // PubChem の構造
    same("Hesperetin 7-sulfate", "COC1=C(C=C(C=C1)C2CC(=O)C3=C(C=C(C=C3O2)OS(=O)(=O)O)O)O");
    same("Quercetin 3-rhamnoside-3'-sulfate", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC2=C(OC3=CC(=CC(=C3C2=O)O)O)C4=CC(=C(C=C4)O)OS(=O)(=O)O)O)O)O");
    same("6,8-di-C-methylluteolin 7-methyl ether", "CC1=C(C2=C(C(=C1OC)C)OC(=CC2=O)C3=CC(=C(C=C3)O)O)O");
    same("luteolin 3'-methyl ether 7-sulfate", "COC1=C(C=CC(=C1)C2=CC(=O)C3=C(C=C(C=C3O2)OS(=O)(=O)O)O)O");
    same("genistein 4',7-disulfate(2-)", "C1=CC(=CC=C1C2=COC3=CC(=CC(=C3C2=O)O)OS(=O)(=O)[O-])OS(=O)(=O)[O-]");
    same("6-hydroxyluteolin 6,7-disulfate", "C1=CC(=C(C=C1C2=CC(=O)C3=C(C(=C(C=C3O2)OS(=O)(=O)O)OS(=O)(=O)O)O)O)O");
    for name in ["quercetin 3-sulfate-3-glucuronide", "luteolin 3-sulfate 7-methyl ether", "quercetin 3-sulfate(2-)"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn accented_letter_before_a_hyphen() {
    // 文字の途中で切り出して止まっていた
    for name in ["Kaempferol-7,4é'-dimethyl ether", "1-oxa-4,9′-dioxaspiro[5.5]undecane", "é1-oxa-3-azaspiro[4.5]decane"] {
        let _ = name2struct::parse(name);
    }
}

#[test]
fn c_glycosyl_prefixes() {
    // PubChem の構造
    same("6,8-Di-C-glucopyranosyldiosmetin", "COC1=C(C=C(C=C1)C2=CC(=O)C3=C(C(=C(C(=C3O2)[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O)[C@H]5[C@@H]([C@H]([C@@H]([C@H](O5)CO)O)O)O)O)O");
    same("8-C-beta-D-Glucopyranosyldiosmetin", "COC1=C(C=C(C=C1)C2=CC(=O)C3=C(O2)C(=C(C=C3O)O)[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O");
    same("8-C-Methylkaempferol 7-glucoside", "CC1=C(C=C(C2=C1OC(=C(C2=O)O)C3=CC=C(C=C3)O)O)O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O");
    same("8-C-Galactosylluteolin", "C1=CC(=C(C=C1C2=CC(=O)C3=C(O2)C(=C(C=C3O)O)[C@H]4[C@@H]([C@H]([C@H]([C@H](O4)CO)O)O)O)O)O");
    for name in ["6,6-di-C-glucosylapigenin", "6-C-glucosyl-6-C-methylluteolin"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn sphingoid_spellings() {
    // PubChem の構造
    same("beta-D-glucosyl-N-octadecanoylsphingosine", "CCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O)[C@@H](/C=C/CCCCCCCCCCCCC)O");
    same("N-2-hydroxy-henicosanoyl-15-methylhexadecasphing-4-enine-1-phosphocholine", "CCCCCCCCCCCCCCCCCCCC(C(=O)N[C@@H](COP(=O)([O-])OCC[N+](C)(C)C)[C@@H](/C=C/CCCCCCCCCC(C)C)O)O");
    same("N-(docosanoyl)-sphinganine-1-O-[D-mannopyranosyl-alpha1-2-myo-inositol-1-phosphate]", "CCCCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](COP(=O)(O)O[C@H]1[C@@H]([C@H]([C@@H]([C@H]([C@H]1O[C@@H]2[C@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O)O)O)O)O)[C@@H](CCCCCCCCCCCCCCC)O");
    same("1-O-[4-O-(4-fluorobenzyl)-alpha-D-galactosyl]-N-hexacosanoylphytosphingosine", "CCCCCCCCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)OCC2=CC=C(C=C2)F)O)O)[C@@H]([C@@H](CCCCCCCCCCCCCC)O)O");
    same("1-O-(alpha-D-galactopyranosyl)-N-[11-(4-fluorophenyl)undecanoyl]phytosphingosine", "CCCCCCCCCCCCCC[C@H]([C@H]([C@H](CO[C@@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)O)O)O)NC(=O)CCCCCCCCCCC2=CC=C(C=C2)F)O)O");
    same("N-(2R-hydroxy-9Z-tetracosenoyl)-4R-hydroxysphinganine", "CCCCCCCCCCCCCC/C=C\\CCCCCC[C@H](C(=O)N[C@@H](CO)[C@@H]([C@@H](CCCCCCCCCCCCCC)O)O)O");
    same("Glucosyl sphingosine", "CCCCCCCCCCCCC/C=C/[C@H]([C@H](CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O)N)O");
    for name in ["aminocaproyl sphingosine", "N-hexadecadienoylsphingosine"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn sulfatides_oxo_and_threo_sphingoids() {
    // PubChem の構造
    // サフィンゴール (2S,3S)。同じ名前の PubChem の別の記録は (2R,3R) で、ほかの L-threo 体と合わない
    same("L-threo-sphinganine", "CCCCCCCCCCCCCCC[C@@H]([C@H](CO)N)O");
    same("N-octadecanoyl-3-oxosphinganine", "CCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO)C(=O)CCCCCCCCCCCCCCC");
    same("1-(3-O-sulfo-beta-D-galactosyl)-N-[(2R)-2-hydroxystearoyl]sphingosine(1-)", "CCCCCCCCCCCCCCCC[C@H](C(=O)N[C@@H](CO[C@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)O)OS(=O)(=O)[O-])O)[C@@H](/C=C/CCCCCCCCCCCCC)O)O");
    same("N-(11Z)-icosenoylphytosphingosine", "CCCCCCCCCCCCCC[C@H]([C@H]([C@H](CO)NC(=O)CCCCCCCCC/C=C\\CCCCCCCC)O)O");
}

#[test]
fn catalogue_spellings_of_sugars() {
    // PubChem の構造
    same("o-Nitrophenyl beta-D-Galactopyranoside-6-phosphate", "C1=CC=C(C(=C1)[N+](=O)[O-])O[C@H]2[C@@H]([C@H]([C@H]([C@H](O2)COP(=O)(O)O)O)O)O");
    same("4-Methylumbelliferyl 2-acetamido-2-deoxy-alpha-D-glucopyranoside-6-sulfate sodium salt", "CC1=CC(=O)OC2=C1C=CC(=C2)O[C@@H]3[C@@H]([C@H]([C@@H]([C@H](O3)COS(=O)(=O)[O-])O)O)NC(=O)C.[Na+]");
    same("1,3,4,6-Tetra-O-Galloyl-Beta-D-Glucopyranoside", "C1=C(C=C(C(=C1O)O)O)C(=O)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC(=O)C3=CC(=C(C(=C3)O)O)O)O)OC(=O)C4=CC(=C(C(=C4)O)O)O)OC(=O)C5=CC(=C(C(=C5)O)O)O");
    same("1,2,3-Tri-O-benzyl-4,6-O-benzylidene-a-D-galactopyranoside", "C1[C@@H]2[C@@H]([C@@H]([C@H]([C@H](O2)OCC3=CC=CC=C3)OCC4=CC=CC=C4)OCC5=CC=CC=C5)OC(O1)C6=CC=CC=C6");
    same("Phenyl 2-O-acetyl-6-deoxy-3,4-DI-O-methyl-1-thio-beta-L-mannopyranoside", "C[C@H]1[C@@H]([C@H]([C@H]([C@H](O1)SC2=CC=CC=C2)OC(=O)C)OC)OC");
    for name in ["4-nitrophenyl 6-O-acetyl-beta-D-glucopyranoside-6-sulfate", "1,2,3,4-tetra-O-acetyl-6-aminobenzoyl-6-deoxy-alpha-D-glucopyranoside"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn deoxy_sugars_by_configurational_prefix() {
    // PubChem の構造
    same("1-O-(4-deoxy-alpha-D-xylo-hexopyranosyl)-N-hexacosanoylphytosphingosine", "CCCCCCCCCCCCCCCCCCCCCCCCCC(=O)N[C@@H](CO[C@@H]1[C@@H]([C@H](C[C@H](O1)CO)O)O)[C@@H]([C@@H](CCCCCCCCCCCCCC)O)O");
    same("Methyl 4,6-dideoxy-alpha-L-lyxo-hexopyranoside", "C[C@H]1C[C@H]([C@H]([C@@H](O1)OC)O)O");
    same("1-(5-O-acetyl-2,3-dideoxy-beta-D-glycero-pent-2-enofuranosyl)-4-thiothymine", "CC1=CN(C(=O)NC1=S)[C@H]2C=C[C@H](O2)COC(=O)C");
    // 4-デオキシ-D-xylo-ヘキソース = 4-デオキシ-D-グルコース
    for (a, b) in [("xylo", "gluco"), ("lyxo", "manno"), ("arabino", "altro"), ("ribo", "allo")] {
        let (a, b) = (format!("methyl 4-deoxy-alpha-D-{a}-hexopyranoside"), format!("methyl 4-deoxy-alpha-D-{b}pyranoside"));
        same(&a, &name2struct::parse(&b).unwrap().to_smiles().unwrap());
    }
}

#[test]
fn nucleotide_sugars_and_n4_cytosines() {
    // PubChem の構造
    same("Uridine 5'-(trihydrogen diphosphate), P'-(2-(acetylamino)-2-deoxy-3-O-((3R)-3-hydroxy-1-oxotetradecyl)-alpha-D-glucopyranosyl) ester", "CCCCCCCCCCC[C@H](CC(=O)O[C@@H]1[C@H]([C@H](O[C@@H]([C@H]1O)CO)OP(=O)(O)OP(=O)(O)OC[C@@H]2[C@H]([C@H]([C@@H](O2)N3C=CC(=O)NC3=O)O)O)NC(=O)C)O");
    same("Uridine 5a(2)-(trihydrogen diphosphate), Pa(2)-[2-(acetylamino)-3-amino-2,3-dideoxy-I+/--D-glucopyranosyl] ester", "CC(=O)N[C@@H]1[C@H]([C@@H]([C@H](O[C@@H]1OP(=O)(O)OP(=O)(O)OC[C@@H]2[C@H]([C@H]([C@@H](O2)N3C=CC(=O)NC3=O)O)O)CO)O)N");
    same("Guanosine 5a(2)-(trihydrogen diphosphate), Pa(2)-I+/--D-mannopyranosyl ester, potassium salt (1:2)", "C1=NC2=C(N1[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)([O-])OP(=O)([O-])O[C@@H]4[C@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O)O)O)N=C(NC2=O)N.[K+].[K+]");
    same("N4-(1-(4-nitrophenyl)ethoxycarbonyl)-1-beta-D-arabinofuranosylcytosine", "CC(C1=CC=C(C=C1)[N+](=O)[O-])OC(=O)NC2=NC(=O)N(C=C2)[C@H]3[C@H]([C@@H]([C@H](O3)CO)O)O");
    same("1-(2,3,5-Tri-O-benzoyl-beta-L-ribofuranosyl)-N4-acetylcytosine", "CC(=O)NC1=NC(=O)N(C=C1)[C@@H]2[C@H]([C@H]([C@@H](O2)COC(=O)C3=CC=CC=C3)OC(=O)C4=CC=CC=C4)OC(=O)C5=CC=CC=C5");
    same("Cytosine, 1-beta-D-arabinofuranosyl-N(sup 4)-margaroyl-", "CCCCCCCCCCCCCCCCC(=O)NC1=NC(=O)N(C=C1)[C@H]2[C@H]([C@@H]([C@H](O2)CO)O)O");
    same("Methyl-beta-D-thioglucopyranoside", "CS[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O");
    same("6-O-Acetyl-4-O-[2-azido-3-O-(4-bromobenzyl)-6-O-tert-butyldiphenylsilyl-2-deoxy-4-O-(2-naphthylmethyl)-alpha-D-glucopyranosyl]-2-O-benzoyl-3-O-benzyl-alpha,beta-L-idopyranosyl trichloroacetimidate", "CC(=O)OC[C@H]1[C@H]([C@@H]([C@H](C(O1)OC(=N)C(Cl)(Cl)Cl)OC(=O)C2=CC=CC=C2)OCC3=CC=CC=C3)O[C@@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO[Si](C5=CC=CC=C5)(C6=CC=CC=C6)C(C)(C)C)OCC7=CC8=CC=CC=C8C=C7)OCC9=CC=C(C=C9)Br)N=[N+]=[N-]");
    same("Methyl 2-3-di-O-benzoyl-4-6-O-benzylidene-alpha-D-glucopyranoside", &name2struct::parse("methyl 2,3-di-O-benzoyl-4,6-O-benzylidene-alpha-D-glucopyranoside").unwrap().to_smiles().unwrap());
    for name in ["Uridine 5'-(trihydrogen diphosphate), P'-(6-azido-alpha-D-glucopyranosyl) ester", "N(4)-Succinyl-1-beta-D-arabinofuranosylcytosine"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn inverted_glycosides_with_ester_words() {
    // PubChem の構造
    same("alpha-L-Idopyranoside, 4-methylphenyl 3-O-(phenylmethyl)-1-thio-, 4,6-diacetate 2-benzoate", "CC1=CC=C(C=C1)S[C@H]2[C@@H]([C@H]([C@@H]([C@@H](O2)COC(=O)C)OC(=O)C)OCC3=CC=CC=C3)OC(=O)C4=CC=CC=C4");
    same("b-D-Galactopyranoside, phenylmethyl 2-(acetylamino)-2-deoxy-,3,4,6-triacetate", "CC(=O)N[C@@H]1[C@H]([C@H]([C@H](O[C@H]1OCC2=CC=CC=C2)COC(=O)C)OC(=O)C)OC(=O)C");
    same("a-d-Mannopyranoside,phenyl 1-thio-,2,3,4-tribenzoate", "C1=CC=C(C=C1)C(=O)O[C@@H]2[C@H](O[C@@H]([C@H]([C@H]2OC(=O)C3=CC=CC=C3)OC(=O)C4=CC=CC=C4)SC5=CC=CC=C5)CO");
    same("Glucopyranoside, methyl, 2,3-dibenzoate 4-p-toluenesulfonate, I+/--D-", "CC1=CC=C(C=C1)S(=O)(=O)O[C@@H]2[C@H](O[C@@H]([C@@H]([C@H]2OC(=O)C3=CC=CC=C3)OC(=O)C4=CC=CC=C4)OC)CO");
    same("Glucopyranoside, o-tolyl, tetraacetate, alpha-", "CC1=CC=CC=C1O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)COC(=O)C)OC(=O)C)OC(=O)C)OC(=O)C");
    same("a-L-Arabinopyranoside, methyl2-O-[6-deoxy-2,3,4-tris-O-(phenylmethyl)-b-L-mannopyranosyl]-3,4-bis-O-(phenylmethyl)-", "C[C@H]1[C@@H]([C@H]([C@H]([C@H](O1)O[C@@H]2[C@H]([C@H](CO[C@H]2OC)OCC3=CC=CC=C3)OCC4=CC=CC=C4)OCC5=CC=CC=C5)OCC6=CC=CC=C6)OCC7=CC=CC=C7");
    for name in ["Xylopyranoside, methyl 4-thio-, tribenzoate, alpha-D-"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn uronic_residues_as_words() {
    // PubChem の構造
    same("1-(5'-(L-Alanylamino)-5'-deoxy-alpha-L-talofuranosyluronic acid)uracil", "C[C@@H](C(=O)N[C@H]([C@@H]1[C@H]([C@H]([C@@H](O1)N2C=CC(=O)NC2=O)O)O)C(=O)O)N");
    same("n-decyl beta-D-galactofuranoside uronic acid", "CCCCCCCCCCO[C@H]1[C@@H]([C@H]([C@@H](O1)[C@@H](C(=O)O)O)O)O");
    same("1,6:2,3-Dianhydro-4-O-(methyl 2,3-di-O-benzyl-b-D-glucopyranosyluronate)-b-D-mannopyranose", "COC(=O)[C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H]3CO[C@H](O3)[C@@H]4[C@H]2O4)OCC5=CC=CC=C5)OCC6=CC=CC=C6)O");
    same("Dimethyl 4-O-methyl-alpha-d-mannopyranoside uronate", "CO[C@H]1[C@@H]([C@@H]([C@H](O[C@@H]1C(=O)OC)OC)O)O");
    same("sodium 4-methoxyphenyl 3-O-(beta-D-glucopyranosyluronate)-beta-D-galactopyranoside", "COC1=CC=C(C=C1)O[C@H]2[C@@H]([C@H]([C@H]([C@H](O2)CO)O)O[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)C(=O)[O-])O)O)O)O.[Na+]");
    same("5-aminopentyl (alpha-D-glucopyranosyluronic acid)-(1->6)-alpha-D-glucopyranosyl-(1->2)-alpha-L-rhamnopyranosyl-(1->3)-alpha-L-rhamnopyranoside", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)O[C@@H]2[C@H]([C@@H](O[C@H]([C@@H]2O)OCCCCCN)C)O)O[C@@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO[C@@H]4[C@@H]([C@H]([C@@H]([C@H](O4)C(=O)O)O)O)O)O)O)O)O)O");
    assert!(name2struct::parse("4-O-Methyl-2,3-DI-O-sulfonato-beta-D-glucopyranosyluronic acid").is_err());
}

#[test]
fn triterpene_sapogenins_and_saponins() {
    // PubChem の構造 (最後のサポニンは、陰イオンの記録を酸の形に直した)
    same("Quillaic Acid", "C[C@]12CC[C@@H]([C@@]([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(C[C@H]([C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)O)C)C)(C)C=O)O");
    same("Bayogenin", "C[C@@]12CC[C@@H]3[C@@]([C@H]1CC=C4[C@]2(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)(C[C@@H]([C@@H]([C@@]3(C)CO)O)O)C");
    same("Medicagenic acid", "C[C@@]12CC[C@@H]3[C@@]([C@H]1CC=C4[C@]2(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)(C[C@@H]([C@@H]([C@@]3(C)C(=O)O)O)O)C");
    same("Soyasapogenol A", "C[C@]12CC[C@@H]([C@]([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC([C@H]([C@H]5O)O)(C)C)C)C)C)(C)CO)O");
    same("Soyasapogenol B", "C[C@]12CC[C@@H]([C@]([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC(C[C@H]5O)(C)C)C)C)C)(C)CO)O");
    same("Euscaphic Acid", "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(C[C@H]([C@H](C5(C)C)O)O)C)C)[C@@H]2[C@]1(C)O)C)C(=O)O");
    same("Presenegenin", "C[C@@]12CC[C@@H]3[C@@]([C@H]1CC=C4[C@]2(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)CO)(C[C@@H]([C@@H]([C@@]3(C)C(=O)O)O)O)C");
    same("Epilupeol", "CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C");
    same("3-O-Coumaroylasiatic acid", "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(C[C@H]([C@@H]([C@@]5(C)CO)OC(=O)/C=C/C6=CC=C(C=C6)O)O)C)C)[C@@H]2[C@H]1C)C)C(=O)O");
    same("3-O-{beta-D-xylopyranosyl-(1->3)-[beta-D-galactopyranosyl-(1->2)]-beta-D-glucopyranuronosyl}-quillaic acid beta-D-xylopyranosyl-(1->4)-alpha-L-rhamnopyranosyl-(1->2)-beta-D-fucopyranosyl ester", "C[C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)OC(=O)[C@]23CCC(C[C@H]2C4=CC[C@@H]5[C@]6(CC[C@@H]([C@@]([C@@H]6CC[C@]5([C@@]4(C[C@H]3O)C)C)(C)C=O)O[C@H]7[C@@H]([C@H]([C@@H]([C@H](O7)C(=O)O)O)O[C@H]8[C@@H]([C@H]([C@@H](CO8)O)O)O)O[C@H]9[C@@H]([C@H]([C@H]([C@H](O9)CO)O)O)O)C)(C)C)O[C@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)C)O[C@H]1[C@@H]([C@H]([C@@H](CO1)O)O)O)O)O)O)O");
    // 糖のエステルでも母体の 3beta を落とさない
    let want = name2struct::parse("beta-D-glucopyranosyl (3beta)-3,23-dihydroxyolean-12-en-28-oate").unwrap().to_smiles().unwrap();
    for name in ["beta-D-glucopyranosyl 3beta,23-dihydroxyolean-12-en-28-oate", "hederagenin 28-O-beta-D-glucopyranosyl ester", "28-O-beta-D-glucopyranosyl hederagenin"] {
        same(name, &want);
    }
    let want = name2struct::parse("(3beta)-3-acetoxyolean-12-en-28-oic acid").unwrap().to_smiles().unwrap();
    same("3-acetoxyoleanolic acid", &want);
    assert!(name2struct::parse("21-angeloyl-protoaescigenin").is_err());
}

#[test]
fn saponins_with_short_sugar_names() {
    // PubChem の構造
    for (name, want) in [
        ("3-O-beta-D-Glucopyranosyl quinovic acid 28-beta-D-glucopyranosyl ester", "C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CC[C@@H](C5(C)C)O[C@H]6[C@@H]([C@H]([C@@H]([C@H](O6)CO)O)O)O)C)C)[C@@H]2[C@H]1C)C(=O)O)C(=O)O[C@H]7[C@@H]([C@H]([C@@H]([C@H](O7)CO)O)O)O"),
        ("Oleanolic acid 3-O-beta-D-glucosyl-(1->3)-alpha-L-rhamnosyl(1->2)-alpha-L-arabinoside", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)O[C@@H]2[C@H]([C@H](CO[C@H]2O[C@H]3CC[C@]4([C@H](C3(C)C)CC[C@@]5([C@@H]4CC=C6[C@]5(CC[C@@]7([C@H]6CC(CC7)(C)C)C(=O)O)C)C)C)O)O)O)O[C@H]8[C@@H]([C@H]([C@@H]([C@H](O8)CO)O)O)O)O"),
        ("Quillaic acid 3-O-alpha-L-rhamnosyl-1,3-(beta-D-galactosyl-1,2)-beta-D-glucuronide", "C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)O[C@H]2[C@@H]([C@H](O[C@H]([C@@H]2O[C@H]3[C@@H]([C@H]([C@H]([C@H](O3)CO)O)O)O)O[C@H]4CC[C@]5([C@H]([C@]4(C)C=O)CC[C@@]6([C@@H]5CC=C7[C@]6(C[C@H]([C@@]8([C@H]7CC(CC8)(C)C)C(=O)O)O)C)C)C)C(=O)O)O)O)O)O"),
    ] {
        same(name, want);
    }
    // 糖を別の分子に分けない
    let want = name2struct::parse("(3beta)-3-O-[alpha-L-rhamnopyranosyl]-3-hydroxyurs-12-ene-27,28-dioic acid").unwrap().to_smiles().unwrap();
    same("Quinovic acid 3-O-alpha-L-rhamnopyranoside", &want);
}

#[test]
fn cardiac_steroids_lignans_and_colchicine() {
    // PubChem の構造
    same("Digitoxigenin", "C[C@]12CC[C@@H](C[C@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@@]3(CC[C@@H]4C5=CC(=O)OC5)O)C)O");
    same("Strophanthidin", "C[C@]12CC[C@H]3[C@H]([C@]1(CC[C@@H]2C4=CC(=O)OC4)O)CC[C@]5([C@@]3(CC[C@@H](C5)O)C=O)O");
    same("Ouabagenin", "C[C@]12C[C@H]([C@H]3[C@H]([C@]1(CC[C@@H]2C4=CC(=O)OC4)O)CC[C@]5([C@@]3([C@@H](C[C@@H](C5)O)O)CO)O)O");
    same("Bufalin", "C[C@]12CC[C@@H](C[C@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@@]3(CC[C@@H]4C5=COC(=O)C=C5)O)C)O");
    same("Taraxerol", "C[C@]12CCC(C[C@H]1[C@@]3(CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4(C3=CC2)C)(C)C)O)C)C)(C)C");
    same("Taraxasterol", "C[C@H]1[C@@H]2[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC[C@]2(CCC1=C)C)C)C)(C)C)O)C");
    same("Cucurbitacin I", "C[C@@]12C[C@H]([C@@H]([C@]1(CC(=O)[C@@]3([C@H]2CC=C4[C@H]3C=C(C(=O)C4(C)C)O)C)C)[C@](C)(C(=O)/C=C/C(C)(C)O)O)O");
    same("Podophyllotoxin", "COC1=CC(=CC(=C1OC)OC)[C@H]2[C@@H]3[C@H](COC3=O)[C@H](C4=CC5=C(C=C24)OCO5)O");
    same("Colchicine", "CC(=O)N[C@H]1CCC2=CC(=C(C(=C2C3=CC=C(C(=O)C=C13)OC)OC)OC)OC");
    same("3-Demethylthiocolchicine", "CC(=O)N[C@H]1CCC2=CC(=C(C(=C2C3=CC=C(C(=O)C=C13)SC)OC)OC)O");
    same("(-)-Arctigenin", "COC1=C(C=C(C=C1)C[C@H]2COC(=O)[C@@H]2CC3=CC(=C(C=C3)O)OC)OC");
    same("(+)-Matairesinol", "COC1=C(C=CC(=C1)C[C@@H]2COC(=O)[C@H]2CC3=CC(=C(C=C3)O)OC)O");
    same("(+)-Pinoresinol", "COC1=C(C=CC(=C1)[C@@H]2[C@H]3CO[C@@H]([C@H]3CO2)C4=CC(=C(C=C4)O)OC)O");
    same("(-)-Lariciresinol", "COC1=C(C=CC(=C1)C[C@@H]2CO[C@H]([C@@H]2CO)C3=CC(=C(C=C3)O)OC)O");
    same("(-)-Secoisolariciresinol", "COC1=C(C=CC(=C1)C[C@@H](CO)[C@@H](CC2=CC(=C(C=C2)O)OC)CO)O");
    same("(+)-Isolariciresinol", "COC1=C(C=C2[C@@H]([C@H]([C@@H](CC2=C1)CO)CO)C3=CC(=C(C=C3)O)OC)O");
    same("Deoxypodophyllotoxin", "COC1=CC(=CC(=C1OC)OC)[C@H]2[C@@H]3[C@@H](CC4=CC5=C(C=C24)OCO5)COC3=O");
    same("4'-Demethylpodophyllotoxin", "COC1=CC(=CC(=C1O)OC)[C@H]2[C@@H]3[C@H](COC3=O)[C@H](C4=CC5=C(C=C24)OCO5)O");
    for (name, same_as) in [
        ("Digitoxigenin palmitate", "(3beta,5beta)-3-O-[hexadecanoyl]-3,14-dihydroxycard-20(22)-enolide"),
        ("Arctigenin, (+)-", "(+)-arctigenin"),
        ("Arctigenin hexanoate", "O4'-hexanoylarctigenin"),
        ("Colchicine, N-deacetyl-N-benzoyl-", "N-benzoyldeacetylcolchicine"),
        ("3-Acetyl-3-demethylthiocolchicine", "O3-acetyl-3-demethylthiocolchicine"),
    ] {
        let want = name2struct::parse(same_as).unwrap().to_smiles().unwrap();
        same(name, &want);
    }
    // 位置が決まらないもの、番号の向きが 2 通りあるもの
    for name in ["Lariciresinol 4-O-beta-D-glucoside", "(+)-5'-Methoxylariciresinol", "Colchicine, oxo-", "n-Butyryl-3-demethylthiocolchicine", "(+)-Isolariciresinol-3alpha-O-beta-D-glucopyranoside", "3beta-Acetoxy-15-oxobufalin"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn natural_products_by_whole_name() {
    // PubChem の構造
    same("Gibberellin A1", "C[C@@]12[C@H](CC[C@@]3([C@@H]1[C@@H]([C@]45[C@H]3CC[C@](C4)(C(=C)C5)O)C(=O)O)OC2=O)O");
    same("Gibberellin A4", "C[C@@]12[C@H](CC[C@@]3([C@@H]1[C@@H]([C@]45[C@H]3CC[C@H](C4)C(=C)C5)C(=O)O)OC2=O)O");
    same("Gibberellin A20", "C[C@@]12CCC[C@@]3([C@@H]1[C@@H]([C@]45[C@H]3CC[C@](C4)(C(=C)C5)O)C(=O)O)OC2=O");
    same("Ginkgolide B", "C[C@@H]1C(=O)O[C@@H]2[C@]1([C@@]34C(=O)O[C@H]5[C@]3([C@@H]2O)[C@@]6([C@@H](C5)C(C)(C)C)[C@H](C(=O)O[C@H]6O4)O)O");
    same("Withaferin A", "CC1=C(C(=O)O[C@H](C1)[C@@H](C)[C@H]2CC[C@@H]3[C@@]2(CC[C@H]4[C@H]3C[C@@H]5[C@]6([C@@]4(C(=O)C=C[C@@H]6O)C)O5)C)CO");
    same("Silybin", "COC1=C(C=CC(=C1)[C@H]2[C@@H](OC3=C(O2)C=C(C=C3)[C@H]4[C@@H](C(=O)C5=C(C=C(C=C5O4)O)O)O)CO)O");
    same("Deoxyartemisinin", "C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(O4)C)C");
    same("Neoandrographolide", "C[C@]1(CCC[C@@]2([C@@H]1CCC(=C)[C@H]2CCC3=CCOC3=O)C)CO[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)CO)O)O)O");
    same("(3S,6E)-Nerolidol", "CC(=CCC/C(=C/CC[C@@](C)(C=C)O)/C)C");
    let want = name2struct::parse("(2E,6E,10E)-3,7,11,15-tetramethylhexadeca-2,6,10,14-tetraen-1-yl (9Z)-octadec-9-enoate").unwrap().to_smiles().unwrap();
    same("Geranylgeraniol oleate", &want);
    same("Geranylcitronellol", "CC(CC/C=C(\\C)/CC/C=C(\\C)/CCC=C(C)C)CCO");
    same("Gibberellic acid", "C[C@@]12[C@H](C=C[C@@]3([C@@H]1[C@@H]([C@]45[C@H]3CC[C@](C4)(C(=C)C5)O)C(=O)O)OC2=O)O");
    // 位置のない誘導体と、リン酸が別の分子になる名前は読まない
    for name in ["Carboxypropyldeoxoartemisinin", "Hydroxygibberellin A4", "Nerolidol diphosphate"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn alkaloids_and_tocopherols() {
    // PubChem の構造
    same("Camptothecin", "CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=CC=CC=C5N=C4C3=C2)O");
    same("9-Aminocamptothecin", "CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=C(C=CC=C5N=C4C3=C2)N)O");
    same("Cytisine", "C1[C@H]2CNC[C@@H]1C3=CC=CC(=O)N3C2");
    same("N-Acetylcytisine", "CC(=O)N1C[C@@H]2C[C@H](C1)C3=CC=CC(=O)N3C2");
    same("Nicotine", "CN1CCC[C@H]1C2=CN=CC=C2");
    same("Quinine", "COC1=CC2=C(C=CN=C2C=C1)[C@H]([C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)O");
    same("Quinidine", "COC1=CC2=C(C=CN=C2C=C1)[C@@H]([C@H]3C[C@@H]4CCN3C[C@@H]4C=C)O");
    same("Cinchonidine", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@@H](C3=CC=NC4=CC=CC=C34)O");
    same("Berberine", "COC1=C(C2=C[N+]3=C(C=C2C=C1)C4=CC5=C(C=C4CC3)OCO5)OC");
    same("alpha-Tocopherol", "CC1=C(C2=C(CC[C@@](O2)(C)CCC[C@H](C)CCC[C@H](C)CCCC(C)C)C(=C1O)C)C");
    same("Strychnine", "C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75");
    same("Papaverine", "COC1=C(C=C(C=C1)CC2=NC=CC3=CC(=C(C=C32)OC)OC)OC");
    // PubChem の題名の中で番号がずれて登録されているものがあるので、系統的な番号で読む: 7 位はキノリンの 4 位
    same("7-Ethylcamptothecin", "CCC1=C2CN3C(=CC4=C(C3=O)COC(=O)[C@@]4(CC)O)C2=NC5=CC=CC=C51");
    same("20(S)-Camptothecin", "CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=CC=CC=C5N=C4C3=C2)O");
    same("Camptothecin-20-O-acetate", "CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=CC=CC=C5N=C4C3=C2)OC(C)=O");
    // 位置が決まらないもの
    for name in ["Ethylcamptothecin", "Ethyl-10-hydroxycamptothecin", "5-Aminoquinine", "4-Vinylbenzoyl dihydroquinine", "13-Hydroxyoxyberberine", "1-Acetoxylycorine", "13'-Carboxy-alpha-tocopherol", "11-Allylcytisine"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

#[test]
fn inline_17alpha_on_a_parent_with_a_side_chain() {
    // `17alpha-hydroxy` は OH の向き (ヒドロキシプロゲステロン、コルチゾール: PubChem の構造)
    same("17alpha-hydroxypregn-4-ene-3,20-dione", "CC(=O)[C@]1(CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C)O");
    same("11beta,17alpha,21-trihydroxypregn-4-ene-3,20-dione", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O");
    same("11beta,17alpha,21-trihydroxypregn-4-ene-3,20-dione", &name2struct::parse("(11beta)-11,17,21-trihydroxypregn-4-ene-3,20-dione").unwrap().to_smiles().unwrap());
    // まとめた形の `(17alpha)-` と、母体の直前の `17alpha-pregn-` は側鎖の向き
    for (a, b) in [
        ("17-hydroxy-17alpha-pregn-4-ene-3,20-dione", "(17alpha)-17-hydroxypregn-4-ene-3,20-dione"),
        ("17beta-hydroxy-17alpha-pregn-4-ene-3,20-dione", "(17alpha)-17-hydroxypregn-4-ene-3,20-dione"),
        ("17beta-hydroxypregn-4-ene-3,20-dione", "(17alpha)-17-hydroxypregn-4-ene-3,20-dione"),
    ] {
        same(a, &name2struct::parse(b).unwrap().to_smiles().unwrap());
    }
}

#[test]
fn steroid_trivial_names_with_modifications() {
    // PubChem の構造
    same("Levonorgestrel", "CC[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C#C)O)CCC4=CC(=O)CC[C@H]34");
    same("Triamcinolone", "C[C@]12C[C@@H]([C@]3([C@H]([C@@H]1C[C@H]([C@@]2(C(=O)CO)O)O)CCC4=CC(=O)C=C[C@@]43C)F)O");
    same("Fludrocortisone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@]2([C@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O)F");
    same("Betamethasone 21-propionate", "CCC(=O)OCC(=O)[C@]1([C@H](C[C@@H]2[C@@]1(C[C@@H]([C@]3([C@H]2CCC4=CC(=O)C=C[C@@]43C)F)O)C)C)O");
    same("Methylprednisolone 17-hemisuccinate", "C[C@H]1C[C@H]2[C@@H]3CC[C@@]([C@]3(C[C@@H]([C@@H]2[C@@]4(C1=CC(=O)C=C4)C)O)C)(C(=O)CO)OC(=O)CCC(=O)O");
    same("Triamcinolone 16-Acetate", "CC(=O)O[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)F)C");
    same("6-Dehydroprogesterone", "CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C=CC4=CC(=O)CC[C@]34C)C");
    same("11-Epicortisol", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O");
    same("11-Dehydrocorticosterone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2C(=O)C[C@]4([C@H]3CC[C@@H]4C(=O)CO)C");
    same("5alpha-Dihydroprogesterone", "CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@@H]4[C@@]3(CCC(=O)C4)C)C");
    same("20beta-Dihydrocorticosterone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@H]4[C@@H](CO)O)C)O");
    same("17alpha-Methyl-19-norprogesterone", "CC(=O)[C@]1(CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@H]34)C)C");
    same("Testosterone Cypionate", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2OC(=O)CCC4CCCC4)CCC5=CC(=O)CC[C@]35C");
    same("Nandrolone Phenylpropionate", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2OC(=O)CCC4=CC=CC=C4)CCC5=CC(=O)CC[C@H]35");
    same("Epitestosterone 17-glucuronide", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@H]2O[C@H]4[C@@H]([C@H]([C@@H]([C@H](O4)C(=O)O)O)O)O)CCC5=CC(=O)CC[C@]35C");
    same("Estriol 17-sulfate", "C[C@]12CC[C@H]3[C@H]([C@@H]1C[C@H]([C@@H]2OS(=O)(=O)O)O)CCC4=C3C=CC(=C4)O");
    same("(24S)-hydroxycholesterol 3-sulfate", "C[C@H](CC[C@@H](C(C)C)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)OS(=O)(=O)O)C)C");
    same("8-Dehydrocholesterol", "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CCC3=C2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    same("Tauroursodeoxycholic acid", "C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C");
    same("Glycochenodeoxycholic acid 7-sulfate", "C[C@H](CCC(=O)NCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)OS(=O)(=O)O)C");
    same("Norhyocholic acid", "C[C@H](CC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2[C@@H]([C@@H]([C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C");
    same("Cholic acid 3-sulfate", "C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)OS(=O)(=O)O)C)O)O)C");
    // 位置や向きの決まらないもの
    for name in ["Hydroxybetamethasone", "3-Dehydroestradiol", "Dehydrotriamcinolone acetate"] {
        assert!(name2struct::parse(name).is_err(), "{name}");
    }
}

/// `…aminiumylidene` の遊離原子価も陽イオンの N にある (P-73.6)
#[test]
fn aminiumylidene_attaches_at_nitrogen() {
    for (name, want) in [
        ("4-(N-methylmethanaminiumylidene)cyclohexane-1-carboxylate", "C[N+](C)=C1CCC(CC1)C(=O)[O-]"),
        ("3-(methanaminiumylidene)propanoate", "C[NH+]=CCC(=O)[O-]"),
    ] {
        same(name, want);
    }
}

/// 芳香環の一部の水素だけが置き換わった、位置のない標識は読まない
#[test]
fn undetermined_ring_deuterium_is_refused() {
    for n in ["Nicotine-d2", "aniline-d2"] {
        assert!(name2struct::parse(n).is_err(), "{n}");
    }
}

/// =NH の向き、奇数個の Z が環をなす共役系
#[test]
fn explicit_hydrogen_marks() {
    let inchi = |s: &str| molrs::inchi::inchi_of(s).unwrap();
    let read = |n: &str| name2struct::parse(n).unwrap().to_smiles().unwrap();
    assert_eq!(inchi(&read("(1E)-1-phenylethan-1-imine")), inchi("[H]/N=C(\\C)c1ccccc1"));
    assert_eq!(inchi(&read("(1Z)-1-phenylethan-1-imine")), inchi("[H]/N=C(/C)c1ccccc1"));
    let s = read("(1Z,3Z,5Z,7Z,9Z)-cyclodeca-1,3,5,7,9-pentaene");
    assert_eq!(s.matches("[H]").count(), 2, "{s}");
}
