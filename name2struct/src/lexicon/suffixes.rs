//! 接尾語 (主特性基・置換基の結合点・電荷)。

use super::{SufMode, SuffixDef};
use SufMode::*;

const fn s(names: &'static [&'static str], mode: SufMode, groups: &'static [(&'static str, u8)]) -> SuffixDef {
    SuffixDef { names, mode, groups, attach_order: None, charge: 0, label: None }
}

/// `…imidamido`, `…ohydrazido` の語尾の `o`: 末端の N (ヒドラジドは N'、ほかは N) に結合点を作る。
pub static AMIDO: SuffixDef = SuffixDef { attach_order: Some(1), ..s(&["-o"], OnAtom, &[]) };

pub static SUFFIXES: &[SuffixDef] = &[
    // ---- 母体原子に付く ----
    s(&["ol"], OnAtom, &[("O", 1)]),
    SuffixDef { label: Some("S"), ..s(&["thiol"], OnAtom, &[("S", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["amine"], OnAtom, &[("N", 1)]) },
    // `N,N,N-trimethylethanaminium` (CAS, 1993): 第四級アンモニウム
    SuffixDef { label: Some("N"), ..s(&["aminium"], OnAtom, &[("[N+]", 1)]) },
    // `N-methylmethanaminide`, `butan-1-iminide` (P-72.2.2.2.3)
    SuffixDef { label: Some("N"), ..s(&["aminide"], OnAtom, &[("[N-]", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["iminide"], OnAtom, &[("[N-]", 2)]) },
    SuffixDef { label: Some("N"), ..s(&["imine"], OnAtom, &[("N", 2)]) },
    // `1-methoxyethaniminium`: C=[NH2+]
    SuffixDef { label: Some("N"), ..s(&["iminium"], OnAtom, &[("[N+]", 2)]) },
    s(&["one"], OnAtom, &[("O", 2)]),
    s(&["thione"], OnAtom, &[("S", 2)]),
    s(&["peroxol"], OnAtom, &[("OO", 1)]),
    // `methane-SO-thioperoxol`, `ethanedithioperoxol` (P-63.4.2.1)
    s(&["so-thioperoxol", "-so-thioperoxol"], OnAtom, &[("SO", 1)]),
    s(&["os-thioperoxol", "-os-thioperoxol"], OnAtom, &[("OS", 1)]),
    s(&["dithioperoxol"], OnAtom, &[("SS", 1)]),
    s(&["seo-selenoperoxol", "-seo-selenoperoxol"], OnAtom, &[("[Se]O", 1)]),
    s(&["olate"], OnAtom, &[("[O-]", 1)]),
    SuffixDef { label: Some("Se"), ..s(&["selenol"], OnAtom, &[("[Se]", 1)]) },
    SuffixDef { label: Some("Te"), ..s(&["tellurol"], OnAtom, &[("[Te]", 1)]) },
    s(&["selone", "selenone"], OnAtom, &[("[Se]", 2)]),
    s(&["tellone"], OnAtom, &[("[Te]", 2)]),
    s(&["thiolate"], OnAtom, &[("[S-]", 1)]),
    s(&["selenolate"], OnAtom, &[("[Se-]", 1)]),
    s(&["tellurolate"], OnAtom, &[("[Te-]", 1)]),
    // ---- 鎖の末端炭素 ----
    s(&["al"], Terminal, &[("O", 2)]),
    s(&["thial"], Terminal, &[("S", 2)]),
    s(&["selenal"], Terminal, &[("[Se]", 2)]),
    s(&["tellural"], Terminal, &[("[Te]", 2)]),
    s(&["oic"], Terminal, &[("O", 2), ("O", 1)]),
    s(&["oic acid"], Terminal, &[("O", 2), ("O", 1)]),
    s(&["oate"], Terminal, &[("O", 2), ("[O-]", 1)]),
    SuffixDef { label: Some("N"), ..s(&["amide"], Terminal, &[("O", 2), ("N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["thioamide"], Terminal, &[("S", 2), ("N", 1)]) },
    // アミジンの N は -NH2、N' は =NH
    // 陽イオンの接尾語 (P-73.1.2.1): `benzenecarboximidamidium`, `N,N,N-trimethylpropanamidium`
    SuffixDef { label: Some("N,N"), ..s(&["imidamidium"], Terminal, &[("N", 1), ("[N+]", 2)]) },
    SuffixDef { label: Some("N"), ..s(&["amidium"], Terminal, &[("O", 2), ("[N+]", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboxamidium"], AddGroup, &[("C(=O)[N+]", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["carboximidamidium"], AddGroup, &[("C(N)=[N+]", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["imidamide"], Terminal, &[("N", 1), ("N", 2)]) },
    // アミドラゾンとヒドラジジン (P-66.4.2.1, P-66.4.3.1): `-` は置換できない =N-
    SuffixDef { label: Some("N,-,N"), ..s(&["hydrazonamide"], Terminal, &[("N", 1), ("NN", 2)]) },
    SuffixDef { label: Some("N,N,N"), ..s(&["imidohydrazide"], Terminal, &[("NN", 1), ("N", 2)]) },
    SuffixDef { label: Some("N,N,-,N"), ..s(&["hydrazonohydrazide"], Terminal, &[("NN", 1), ("NN", 2)]) },
    SuffixDef { label: Some("N,N"), ..s(&["hydrazide", "ohydrazide"], Terminal, &[("O", 2), ("NN", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["thiohydrazide"], Terminal, &[("S", 2), ("NN", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["selenoamide"], Terminal, &[("[Se]", 2), ("N", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["selenohydrazide"], Terminal, &[("[Se]", 2), ("NN", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["tellurohydrazide"], Terminal, &[("[Te]", 2), ("NN", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["telluroamide"], Terminal, &[("[Te]", 2), ("N", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["thioic s-acid"], Terminal, &[("O", 2), ("S", 1)]) },
    SuffixDef { label: Some("O"), ..s(&["thioic o-acid"], Terminal, &[("S", 2), ("O", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["thioic acid"], Terminal, &[("O", 2), ("S", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["dithioic acid"], Terminal, &[("S", 2), ("S", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["thioate"], Terminal, &[("O", 2), ("[S-]", 1)]) },
    // `Se-phenyl benzenecarboselenoate`, `Se-methyl ethaneselenoate`
    SuffixDef { label: Some("Se"), ..s(&["selenoic se-acid", "selenoic acid"], Terminal, &[("O", 2), ("[Se]", 1)]) },
    SuffixDef { label: Some("Se"), ..s(&["selenoate"], Terminal, &[("O", 2), ("[Se-]", 1)]) },
    SuffixDef { label: Some("Te"), ..s(&["telluroic te-acid", "telluroic acid"], Terminal, &[("O", 2), ("[Te]", 1)]) },
    SuffixDef { label: Some("Te"), ..s(&["telluroate"], Terminal, &[("O", 2), ("[Te-]", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["dithioate"], Terminal, &[("S", 2), ("[S-]", 1)]) },
    s(&["peroxoic acid", "operoxoic acid"], Terminal, &[("O", 2), ("OO", 1)]),
    s(&["peroxoate", "operoxoate"], Terminal, &[("O", 2), ("O[O-]", 1)]),
    // `methyl ethane(dithioperoxoate)`, `SO-methyl …(thioperoxoate)`: 括弧と記号は正規化で外す
    s(&["dithioperoxoic acid"], Terminal, &[("O", 2), ("SS", 1)]),
    s(&["dithioperoxoate"], Terminal, &[("O", 2), ("S[S-]", 1)]),
    s(&["dithioperoxothioate"], Terminal, &[("S", 2), ("S[S-]", 1)]),
    s(&["osthioperoxoic acid"], Terminal, &[("O", 2), ("OS", 1)]),
    s(&["osthioperoxoate"], Terminal, &[("O", 2), ("O[S-]", 1)]),
    s(&["sothioperoxoic acid"], Terminal, &[("O", 2), ("SO", 1)]),
    s(&["sothioperoxoate"], Terminal, &[("O", 2), ("S[O-]", 1)]),
    SuffixDef { label: Some("N"), ..s(&["imidic acid"], Terminal, &[("O", 1), ("N", 2)]) },
    SuffixDef { label: Some("N"), ..s(&["imidate"], Terminal, &[("[O-]", 1), ("N", 2)]) },
    // `methyl N-cyclohexylethanimidothioate`: S-エステル
    SuffixDef { label: Some("N"), ..s(&["imidothioic acid"], Terminal, &[("S", 1), ("N", 2)]) },
    SuffixDef { label: Some("N"), ..s(&["imidothioate"], Terminal, &[("[S-]", 1), ("N", 2)]) },
    // `N-phenylethanehydrazonoyl chloride`: N は末端の窒素
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["hydrazonoyl"], Terminal, &[("NN", 2)]) },
    // `methyl N-[(3-chlorophenyl)methylidene]pyridine-4-carbohydrazonate`: N は末端の窒素 (hydrazonoyl と同じ)
    SuffixDef { label: Some("N"), ..s(&["hydrazonic acid"], Terminal, &[("O", 1), ("NN", 2)]) },
    SuffixDef { label: Some("N"), ..s(&["hydrazonate"], Terminal, &[("[O-]", 1), ("NN", 2)]) },
    SuffixDef { attach_order: Some(1), ..s(&["thioyl"], Terminal, &[("S", 2)]) },
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["imidoyl"], Terminal, &[("N", 2)]) },
    s(&["nitrile"], Terminal, &[("N", 3)]),
    // `N-methylbutanenitrilium`: C#[N+]-R
    SuffixDef { label: Some("N"), ..s(&["nitrilium"], Terminal, &[("[N+]", 3)]) },
    SuffixDef { attach_order: Some(1), ..s(&["oyl"], Terminal, &[("O", 2)]) },
    // `butanoylium`, `cyclohexanecarbonylium` (P-73.2.3.1)
    SuffixDef { charge: 1, ..s(&["oylium"], Terminal, &[("O", 2)]) },
    // ---- 炭素 (など) を足す ----
    s(&["carbonylium"], AddGroup, &[("[C+]=O", 1)]),
    s(&["carboxylic acid"], AddGroup, &[("C(=O)O", 1)]),
    s(&["carboxylate"], AddGroup, &[("C(=O)[O-]", 1)]),
    s(&["carbaldehyde"], AddGroup, &[("C=O", 1)]),
    s(&["carbothialdehyde", "carbaldehydethione"], AddGroup, &[("C=S", 1)]),
    s(&["carboselenaldehyde"], AddGroup, &[("C=[Se]", 1)]),
    s(&["carbotelluraldehyde"], AddGroup, &[("C=[Te]", 1)]),
    s(&["carbonitrile"], AddGroup, &[("C#N", 1)]),
    SuffixDef { label: Some("N"), ..s(&["carbonitrilium"], AddGroup, &[("C#[N+]", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboxamide"], AddGroup, &[("C(=O)N", 1)]) },
    // CAS の `cyclohexanecarboxanilide`, `1-butanesulfonanilide`, `hexananilide`: N-フェニルのアミド。フェニルは 1'-6'
    // (2 つ目は N', 1''-6'')
    SuffixDef { label: Some("N,1',2',3',4',5',6'"), ..s(&["carboxanilide"], AddGroup, &[("C(=O)Nc1ccccc1", 1)]) },
    SuffixDef { label: Some("N,1',2',3',4',5',6'"), ..s(&["sulfonanilide"], AddGroup, &[("S(=O)(=O)Nc1ccccc1", 1)]) },
    SuffixDef { label: Some("N,1',2',3',4',5',6'"), ..s(&["anilide"], Terminal, &[("O", 2), ("Nc1ccccc1", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carbothioamide", "thiocarboxamide"], AddGroup, &[("C(=S)N", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["carboximidamide"], AddGroup, &[("C(N)=N", 1)]) },
    SuffixDef { label: Some("N,-,N"), ..s(&["carbohydrazonamide"], AddGroup, &[("C(N)=NN", 1)]) },
    SuffixDef { label: Some("N,N,N"), ..s(&["carboximidohydrazide"], AddGroup, &[("C(NN)=N", 1)]) },
    SuffixDef { label: Some("N,N,-,N"), ..s(&["carbohydrazonohydrazide"], AddGroup, &[("C(NN)=NN", 1)]) },
    SuffixDef { label: Some("N,N,N"), ..s(&["sulfonodiimidamide"], AddGroup, &[("S(N)(=N)=N", 1)]) },
    SuffixDef { label: Some("N,-,N"), ..s(&["sulfonohydrazonamide"], AddGroup, &[("S(=O)(N)=NN", 1)]) },
    SuffixDef { label: Some("N,N,N"), ..s(&["sulfonimidohydrazide"], AddGroup, &[("S(=O)(NN)=N", 1)]) },
    SuffixDef { label: Some("N,-,N"), ..s(&["sulfinohydrazonamide"], AddGroup, &[("S(N)=NN", 1)]) },
    SuffixDef { label: Some("N,N,N"), ..s(&["sulfinimidohydrazide"], AddGroup, &[("S(NN)=N", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["sulfinimidamide"], AddGroup, &[("S(N)=N", 1)]) },
    SuffixDef { label: Some("N,N,-,N"), ..s(&["sulfonohydrazonohydrazide"], AddGroup, &[("S(=O)(NN)=NN", 1)]) },
    SuffixDef { label: Some("N,N,-,N"), ..s(&["sulfinohydrazonohydrazide"], AddGroup, &[("S(NN)=NN", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["carbohydrazide"], AddGroup, &[("C(=O)NN", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["carbothiohydrazide"], AddGroup, &[("C(=S)NN", 1)]) },
    // `piperidine-1-carbothioic dithioperoxyanhydride`, `ethanethioic thioanhydride` (P-65.7.3)
    s(&["carbothioic"], AddGroup, &[("C(=S)O", 1)]),
    s(&["thioic"], Terminal, &[("S", 2), ("O", 1)]),
    SuffixDef { label: Some("S"), ..s(&["carbothioic s-acid", "carbothioic acid"], AddGroup, &[("C(=O)S", 1)]) },
    SuffixDef { label: Some("O"), ..s(&["carbothioic o-acid"], AddGroup, &[("C(=S)O", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["carbodithioic acid"], AddGroup, &[("C(=S)S", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["carbothioate"], AddGroup, &[("C(=O)[S-]", 1)]) },
    SuffixDef { label: Some("Se"), ..s(&["carboselenoic se-acid", "carboselenoic acid"], AddGroup, &[("C(=O)[Se]", 1)]) },
    SuffixDef { label: Some("Se"), ..s(&["carboselenoate"], AddGroup, &[("C(=O)[Se-]", 1)]) },
    SuffixDef { label: Some("Te"), ..s(&["carbotelluroic te-acid", "carbotelluroic acid"], AddGroup, &[("C(=O)[Te]", 1)]) },
    SuffixDef { label: Some("Te"), ..s(&["carbotelluroate"], AddGroup, &[("C(=O)[Te-]", 1)]) },
    SuffixDef { label: Some("Se"), ..s(&["carbodiselenoate"], AddGroup, &[("C(=[Se])[Se-]", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["carboselenoyl"], AddGroup, &[("C=[Se]", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["carbodithioate"], AddGroup, &[("C(=S)[S-]", 1)]) },
    s(&["carboperoxoic acid"], AddGroup, &[("C(=O)OO", 1)]),
    s(&["carboperoxoate"], AddGroup, &[("C(=O)O[O-]", 1)]),
    s(&["carbodithioperoxoic acid"], AddGroup, &[("C(=O)SS", 1)]),
    s(&["carbodithioperoxoate"], AddGroup, &[("C(=O)S[S-]", 1)]),
    s(&["carbodithioperoxothioate"], AddGroup, &[("C(=S)S[S-]", 1)]),
    s(&["carboosthioperoxoic acid"], AddGroup, &[("C(=O)OS", 1)]),
    s(&["carboosthioperoxoate"], AddGroup, &[("C(=O)O[S-]", 1)]),
    s(&["carbosothioperoxoic acid"], AddGroup, &[("C(=O)SO", 1)]),
    s(&["carbosothioperoxoate"], AddGroup, &[("C(=O)S[O-]", 1)]),
    s(&["sulfonodithioperoxoate"], AddGroup, &[("S(=O)(=O)S[S-]", 1)]),
    s(&["sulfonoosthioperoxoate"], AddGroup, &[("S(=O)(=O)O[S-]", 1)]),
    s(&["sulfonosothioperoxoate"], AddGroup, &[("S(=O)(=O)S[O-]", 1)]),
    SuffixDef { label: Some("N"), ..s(&["carboximidic acid"], AddGroup, &[("C(O)=N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboximidate"], AddGroup, &[("C([O-])=N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carbohydrazonic acid"], AddGroup, &[("C(O)=NN", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carbohydrazonate"], AddGroup, &[("C([O-])=NN", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboximidothioic acid"], AddGroup, &[("C(S)=N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboximidothioate"], AddGroup, &[("C([S-])=N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carboselenoamide"], AddGroup, &[("C(=[Se])N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["carbotelluroamide"], AddGroup, &[("C(=[Te])N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["sulfinamide"], AddGroup, &[("S(=O)N", 1)]) },
    s(&["sulfinate"], AddGroup, &[("S(=O)[O-]", 1)]),
    SuffixDef { attach_order: Some(1), ..s(&["sulfinyl"], AddGroup, &[("S=O", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["seleninyl"], AddGroup, &[("[Se]=O", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["selenonyl"], AddGroup, &[("[Se](=O)=O", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["tellurinyl"], AddGroup, &[("[Te]=O", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["telluronyl"], AddGroup, &[("[Te](=O)=O", 1)]) },
    s(&["sulfenic acid"], AddGroup, &[("SO", 1)]),
    s(&["sulfenate"], AddGroup, &[("S[O-]", 1)]),
    SuffixDef { attach_order: Some(1), ..s(&["sulfenyl"], AddGroup, &[("S", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["sulfenamide"], AddGroup, &[("SN", 1)]) },
    s(&["selenenic acid"], AddGroup, &[("[Se]O", 1)]),
    s(&["seleninic acid"], AddGroup, &[("[Se](=O)O", 1)]),
    s(&["selenonic acid"], AddGroup, &[("[Se](=O)(=O)O", 1)]),
    SuffixDef { label: Some("N,N"), ..s(&["sulfonohydrazide"], AddGroup, &[("S(=O)(=O)NN", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["sulfinohydrazide", "sulfinylhydrazide"], AddGroup, &[("S(=O)NN", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["carbonyl"], AddGroup, &[("C=O", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["carbothioyl"], AddGroup, &[("C=S", 1)]) },
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["carboximidoyl"], AddGroup, &[("C=N", 1)]) },
    // `benzenecarbohydrazonoyl chloride`: N は末端の窒素
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["carbohydrazonoyl"], AddGroup, &[("C=NN", 1)]) },
    s(&["sulfonic acid"], AddGroup, &[("S(=O)(=O)O", 1)]),
    // CAS `1H-indole-2-boronic acid`, `benzeneboronic acid`
    s(&["boronic acid"], AddGroup, &[("B(O)O", 1)]),
    // CAS `benzenephosphonic acid`, `diethyl 2-furanphosphonate`
    s(&["phosphonic acid"], AddGroup, &[("P(=O)(O)O", 1)]),
    s(&["phosphonate"], AddGroup, &[("P(=O)([O-])[O-]", 1)]),
    s(&["carboxylic"], AddGroup, &[("C(=O)O", 1)]),
    // `methanesulfonic anhydride` の methanesulfonic
    s(&["sulfonic"], AddGroup, &[("S(=O)(=O)O", 1)]),
    s(&["tellurenic acid"], AddGroup, &[("[Te]O", 1)]),
    s(&["tellurinic acid"], AddGroup, &[("[Te](=O)O", 1)]),
    s(&["telluronic acid"], AddGroup, &[("[Te](=O)(=O)O", 1)]),
    s(&["sulfonate"], AddGroup, &[("S(=O)(=O)[O-]", 1)]),
    // `S-methyl methanesulfonothioate` (P-65.6.3.2.1)
    SuffixDef { label: Some("S"), ..s(&["sulfonothioate", "thiosulfonate"], AddGroup, &[("S(=O)(=O)[S-]", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["sulfinothioate", "thiosulfinate"], AddGroup, &[("S(=O)[S-]", 1)]) },
    SuffixDef { label: Some("O"), ..s(&["sulfonothioic o-acid"], AddGroup, &[("S(=O)(=S)O", 1)]) },
    // `N-tert-butyl-4-methylbenzene-1-sulfonimidic acid`, `N'-methylbenzenesulfonimidamide` (P-65.3.1.4, P-66.4.1.1)
    SuffixDef { label: Some("N"), ..s(&["sulfonimidic acid"], AddGroup, &[("S(=O)(O)=N", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["sulfonimidate"], AddGroup, &[("S(=O)([O-])=N", 1)]) },
    SuffixDef { label: Some("N,N"), ..s(&["sulfonimidamide"], AddGroup, &[("S(=O)(N)=N", 1)]) },
    SuffixDef { label: Some("S"), ..s(&["sulfonothioic s-acid", "sulfonothioic acid"], AddGroup, &[("S(=O)(=O)S", 1)]) },
    SuffixDef { label: Some("N"), ..s(&["sulfonamide"], AddGroup, &[("S(=O)(=O)N", 1)]) },
    // `4-(N-methylmethanesulfonimidoyl)benzoic acid`
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["sulfonimidoyl"], AddGroup, &[("S(=O)=N", 1)]) },
    // `ethanesulfinimidoyl`, `ethanesulfonothioyl` (P-65.3.2.2.2)
    SuffixDef { attach_order: Some(1), label: Some("N"), ..s(&["sulfinimidoyl"], AddGroup, &[("S=N", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["sulfonodiimidoyl"], AddGroup, &[("S(=N)=N", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["sulfonothioyl"], AddGroup, &[("S(=O)=S", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["sulfinothioyl"], AddGroup, &[("S=S", 1)]) },
    SuffixDef { attach_order: Some(1), ..s(&["sulfonyl"], AddGroup, &[("S(=O)=O", 1)]) },
    s(&["sulfinic acid"], AddGroup, &[("S(=O)O", 1)]),
    // ---- 置換基の結合点 ----
    // 炭素陽イオン `methylium`, `propan-2-ylium`, `cyclohepta-2,4,6-trien-1-ylium` (H- を除く)
    SuffixDef { charge: 1, ..s(&["ylium"], OnAtom, &[]) },
    SuffixDef { attach_order: Some(1), ..s(&["yl"], OnAtom, &[]) },
    SuffixDef { attach_order: Some(2), ..s(&["ylidene"], OnAtom, &[]) },
    SuffixDef { attach_order: Some(3), ..s(&["ylidyne"], OnAtom, &[]) },
    // ---- 電荷 ----
    SuffixDef { charge: 1, ..s(&["ium"], OnAtom, &[]) },
    // 炭素陰イオン `benzen-1-ide`, `propan-2-ide`, `quinolin-8-id-7-yl` (H+ を除く)
    SuffixDef { charge: -1, ..s(&["ide", "id"], OnAtom, &[]) },
    // ヒドリドの付加 `hexafluoro-lambda5-phosphanuide`, `silolan-1-uide`
    SuffixDef { charge: -1, ..s(&["uide", "uid"], OnAtom, &[]) },
    s(&["diazonium"], OnAtom, &[("[N+]#N", 1)]),
];
