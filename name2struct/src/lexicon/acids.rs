//! 保持名の酸と、その派生形 (陰イオン・アシル基・アミド・ニトリル・アルデヒド)。

use super::AcidDef;
use crate::dialect::{Dialect::*, DialectSet};

const ALL: DialectSet = DialectSet::ALL;
const NOT_CAS: DialectSet =
    DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Pin, Iupac2013Gin, PubChem]);
const OLD: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993]);
const TRAD: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin]);

#[allow(clippy::too_many_arguments)]
const fn a(
    ic: &'static str,
    ate: &'static str,
    yl: &'static str,
    amide: Option<&'static str>,
    nitrile: Option<&'static str>,
    aldehyde: Option<&'static str>,
    smiles: &'static str,
    acid_atoms: &'static [usize],
    labels: &'static str,
    dialects: DialectSet,
) -> AcidDef {
    AcidDef { ic, ate, yl, amide, nitrile, aldehyde, smiles, acid_atoms, labels, dialects }
}

pub static ACIDS: &[AcidDef] = &[
    a("glycine", "glycinate", "glycyl", Some("glycinamide"), None, None, "NCC", &[2], "N 2 1", ALL),
    a("beta-alanine", "beta-alaninate", "beta-alanyl", Some("beta-alaninamide"), None, None, "NCCC", &[3], "N|N3 3 2 1", ALL),
    a("alanine", "alaninate", "alanyl", Some("alaninamide"), None, None, "CC(N)C", &[3], "3|beta 2|alpha N 1", ALL),
    a("valine", "valinate", "valyl", Some("valinamide"), None, None, "CC(C)C(N)C", &[5], "4|gamma 3|beta - 2|alpha N 1", ALL),
    a("allylglycine", "allylglycinate", "allylglycyl", Some("allylglycinamide"), None, None, "C=CCC(N)C", &[5], "5 4 3 2 N 1", ALL),
    a("norvaline", "norvalinate", "norvalyl", Some("norvalinamide"), None, None, "CCCC(N)C", &[5], "5|delta 4|gamma 3|beta 2|alpha N 1", ALL),
    // isovaline = 2-amino-2-methylbutanoic acid
    a("isovaline", "isovalinate", "isovalyl", Some("isovalinamide"), None, None, "CCC(C)(N)C", &[5], "4 3 2 - N 1", ALL),
    a("leucine", "leucinate", "leucyl", Some("leucinamide"), None, None, "CC(C)CC(N)C", &[6], "5|delta 4|gamma - 3|beta 2|alpha N 1", ALL),
    a("isoleucine", "isoleucinate", "isoleucyl", Some("isoleucinamide"), None, None, "CCC(C)C(N)C", &[6], "5|delta 4|gamma 3|beta - 2|alpha N 1", ALL),
    a("norleucine", "norleucinate", "norleucyl", Some("norleucinamide"), None, None, "CCCCC(N)C", &[6], "6|epsilon 5|delta 4|gamma 3|beta 2|alpha N 1", ALL),
    a("serine", "serinate", "seryl", Some("serinamide"), None, None, "OCC(N)C", &[4], "O 3|beta 2|alpha N 1", ALL),
    a("homoserine", "homoserinate", "homoseryl", Some("homoserinamide"), None, None, "OCCC(N)C", &[5], "O 4|gamma 3|beta 2|alpha N 1", ALL),
    a("threonine", "threoninate", "threonyl", Some("threoninamide"), None, None, "CC(O)C(N)C", &[5], "4|gamma 3|beta O 2|alpha N 1", ALL),
    a("methionine", "methioninate", "methionyl", Some("methioninamide"), None, None, "CSCCC(N)C", &[6], "- S 4|gamma 3|beta 2|alpha N 1", ALL),
    // ethionine = S-ethylhomocysteine
    a("ethionine", "ethioninate", "ethionyl", Some("ethioninamide"), None, None, "CCSCCC(N)C", &[7], "- - S 4|gamma 3|beta 2|alpha N 1", ALL),
    a("alloisoleucine", "alloisoleucinate", "alloisoleucyl", Some("alloisoleucinamide"), None, None, "CCC(C)C(N)C", &[6], "5|delta 4|gamma 3|beta - 2|alpha N 1", ALL),
    a("cysteine", "cysteinate", "cysteinyl", Some("cysteinamide"), None, None, "SCC(N)C", &[4], "S 3|beta 2|alpha N 1", ALL),
    a("homocysteine", "homocysteinate", "homocysteinyl", Some("homocysteinamide"), None, None, "SCCC(N)C", &[5], "S 4|gamma 3|beta 2|alpha N 1", ALL),
    a("selenomethionine", "selenomethioninate", "selenomethionyl", Some("selenomethioninamide"), None, None, "C[Se]CCC(N)C", &[6], "- Se 4|gamma 3|beta 2|alpha N 1", ALL),
    a("selenoethionine", "selenoethioninate", "selenoethionyl", Some("selenoethioninamide"), None, None, "CC[Se]CCC(N)C", &[7], "- - Se 4|gamma 3|beta 2|alpha N 1", ALL),
    a("selenocysteine", "selenocysteinate", "selenocysteinyl", Some("selenocysteinamide"), None, None, "[SeH]CC(N)C", &[4], "Se 3|beta 2|alpha N 1", ALL),
    a("selenohomocysteine", "selenohomocysteinate", "selenohomocysteinyl", Some("selenohomocysteinamide"), None, None, "[SeH]CCC(N)C", &[5], "Se 4|gamma 3|beta 2|alpha N 1", ALL),
    // 2 つのアミノ酸が S-S や S でつながったもの (片方の番号に ')
    a("cystine", "cystinate", "cystinyl", Some("cystinamide"), None, None, "CC(N)CSSCC(N)C", &[0, 9], "1 2|alpha N 3|beta S S' 3' 2' N' 1'", ALL),
    a("homocystine", "homocystinate", "homocystinyl", Some("homocystinamide"), None, None, "CC(N)CCSSCCC(N)C", &[0, 11], "1 2|alpha N 3|beta 4|gamma S S' 4' 3' 2' N' 1'", ALL),
    a("selenocystine", "selenocystinate", "selenocystinyl", Some("selenocystinamide"), None, None, "CC(N)C[Se][Se]CC(N)C", &[0, 9], "1 2|alpha N 3|beta Se Se' 3' 2' N' 1'", ALL),
    a("selenohomocystine", "selenohomocystinate", "selenohomocystinyl", Some("selenohomocystinamide"), None, None, "CC(N)CC[Se][Se]CCC(N)C", &[0, 11], "1 2|alpha N 3|beta 4|gamma Se Se' 4' 3' 2' N' 1'", ALL),
    a("lanthionine", "lanthioninate", "lanthioninyl", Some("lanthioninamide"), None, None, "CC(N)CSCC(N)C", &[0, 8], "1 2|alpha N 3|beta S 3' 2' N' 1'", ALL),
    a("selenolanthionine", "selenolanthioninate", "selenolanthioninyl", Some("selenolanthioninamide"), None, None, "CC(N)C[Se]CC(N)C", &[0, 8], "1 2|alpha N 3|beta Se 3' 2' N' 1'", ALL),
    a("cystathionine", "cystathioninate", "cystathioninyl", Some("cystathioninamide"), None, None, "CC(N)CSCCC(N)C", &[0, 9], "1 2|alpha N 3|beta S 4' 3' 2' N' 1'", ALL),
    a("selenocystathionine", "selenocystathioninate", "selenocystathioninyl", Some("selenocystathioninamide"), None, None, "CC(N)C[Se]CCC(N)C", &[0, 9], "1 2|alpha N 3|beta Se 4' 3' 2' N' 1'", ALL),
    a("phenylalanine", "phenylalaninate", "phenylalanyl", Some("phenylalaninamide"), None, None, "c1ccc(cc1)CC(N)C", &[9], "4 3 2 1 6 5 beta alpha N -", ALL),
    a("tyrosine", "tyrosinate", "tyrosyl", Some("tyrosinamide"), None, None, "Oc1ccc(cc1)CC(N)C", &[10], "O 4 3 2 1 6 5 beta alpha N -", ALL),
    a("tryptophan", "tryptophanate", "tryptophyl", Some("tryptophanamide"), None, None, "c1ccc2c(c1)c(c[nH]2)CC(N)C", &[12], "5 6 7 7a 3a 4 3 2 1 - - N -", ALL),
    // 環の番号は PubChem の書き方に合わせる (`4-nitro` は側鎖の隣の CH、`1-benzyl` はその CH の隣の N)
    a("histidine", "histidinate", "histidyl", Some("histidinamide"), None, None, "c1nc[nH]c1CC(N)C", &[8], "4 1 2 3 5 - - N -", ALL),
    a("proline", "prolinate", "prolyl", Some("prolinamide"), None, None, "N1CCCC1C", &[5], "1 5 4 3 2 -", ALL),
    a("lysine", "lysinate", "lysyl", Some("lysinamide"), None, None, "NCCCCC(N)C", &[7], "N6 6 5 4 3 2 N 1", ALL),
    a("ornithine", "ornithinate", "ornithyl", Some("ornithinamide"), None, None, "NCCCC(N)C", &[6], "N5 5 4 3 2 N 1", ALL),
    a("arginine", "argininate", "arginyl", Some("argininamide"), None, None, "NC(=N)NCCCC(N)C", &[9], "- - - N5 5 4 3 2 N 1", ALL),
    a("asparagine", "asparaginate", "asparaginyl", Some("asparaginamide"), None, None, "NC(=O)CC(N)C", &[6], "N4 4 - 3 2 N|N2 1", ALL),
    a("glutamine", "glutaminate", "glutaminyl", Some("glutaminamide"), None, None, "NC(=O)CCC(N)C", &[7], "N5 5 - 4 3 2 N|N2 1", ALL),
    a("citrulline", "citrullinate", "citrullyl", None, None, None, "NC(=O)NCCCC(N)C", &[9], "- - - N5 5 4 3 2 N 1", ALL),
    a("sarcosine", "sarcosinate", "sarcosyl", Some("sarcosinamide"), None, None, "CNCC", &[3], "- N 2 1", ALL),
    a("aspartic", "aspartate", "aspartoyl", None, None, None, "CC(N)CC", &[0, 4], "1 2|alpha N 3|beta 4", ALL),
    a("glutamic", "glutamate", "glutamoyl", None, None, None, "CC(N)CCC", &[0, 5], "1 2|alpha N 3|beta 4|gamma 5", ALL),
    // ペプチドの `L-aspartyl` = L-alpha-aspartyl (OPSIN と同じ)。側鎖のカルボキシは残る
    a("alpha-aspartic", "alpha-aspartate", "aspartyl", None, None, None, "CC(N)CC(=O)O", &[0], "1 2|alpha N 3|beta 4 - -", ALL),
    // α-アミド (イソアスパラギン・イソグルタミン): 単独の N はアミドの N
    a("alpha-asparagine", "alpha-asparaginate", "alpha-asparaginyl", None, None, None, "NC(=O)C(N)CC", &[6], "N 1 - 2 N2 3 4", ALL),
    a("alpha-glutamine", "alpha-glutaminate", "alpha-glutaminyl", None, None, None, "NC(=O)C(N)CCC", &[7], "N 1 - 2 N2 3 4 5", ALL),
    a("alpha-glutamic", "alpha-glutamate", "glutamyl", None, None, None, "CC(N)CCC(=O)O", &[0], "1 2|alpha N 3|beta 4|gamma 5 - -", ALL),
    // `L-gamma-glutamyl` (グルタチオン): 5 位のアシル基
    a("gamma-glutamic", "gamma-glutamate", "gamma-glutamyl", None, None, None, "C(N)(CCC)C(=O)O", &[4], "2 N 3 4 5 1 - -", ALL),
    a("beta-aspartic", "beta-aspartate", "beta-aspartyl", None, None, None, "C(N)(CC)C(=O)O", &[3], "2 N 3 4 1 - -", ALL),
    a("salicylic", "salicylate", "salicyloyl", Some("salicylamide"), None, Some("salicylaldehyde"), "Cc1ccccc1O", &[0], "- 1 6 5 4 3 2 -", TRAD),
    // CAS `Carbanilic acid, o-(hexyloxy)-, ... ester` = フェニルカルバミン酸 (N は酸の N、環は 1..6)
    a("carbanilic", "carbanilate", "carbaniloyl", None, None, None, "CNc1ccccc1", &[0], "- N 1 2 3 4 5 6", TRAD),
    a("anthranilic", "anthranilate", "anthraniloyl", Some("anthranilamide"), Some("anthranilonitrile"), None, "Cc1ccccc1N", &[0], "- 1 6 5 4 3 2 N", TRAD),
    a("glycolic", "glycolate", "glycoloyl", Some("glycolamide"), None, None, "CCO", &[0], "1 2 -", TRAD),
    // acetoacetic = 3-oxobutanoic (`ethyl 2,2-dichloroacetoacetate`)
    a("acetoacetic", "acetoacetate", "acetoacetyl", None, None, None, "CC(=O)CC", &[4], "4 3 - 2 1", TRAD),
    a("levulinic", "levulinate", "levulinoyl", None, None, None, "CCCC(C)=O", &[0], "1 2 3 4 5 -", TRAD),
    a("lactic", "lactate", "lactoyl", Some("lactamide"), None, None, "CC(C)O", &[0], "1 2 3 -", TRAD),
    a("pyruvic", "pyruvate", "pyruvoyl", None, None, None, "CC(C)=O", &[0], "1 2 3 -", TRAD),
    a("acetic", "acetate", "acetyl", Some("acetamide"), Some("acetonitrile"), Some("acetaldehyde"), "CC", &[1], "2|alpha 1", ALL),
    a("formic", "formate", "formyl", Some("formamide"), None, Some("formaldehyde"), "C", &[0], "1", ALL),
    a("nicotinic", "nicotinate", "nicotinoyl", Some("nicotinamide"), Some("nicotinonitrile"), Some("nicotinaldehyde"), "Cc1cccnc1", &[0], "- 3 4 5 6 1 2", TRAD),
    a("isonipecotic", "isonipecotate", "isonipecotoyl", Some("isonipecotamide"), Some("isonipecotonitrile"), None, "CC1CCNCC1", &[0], "- 4 3 2 1 6 5", TRAD),
    a("nipecotic", "nipecotate", "nipecotoyl", Some("nipecotamide"), Some("nipecotonitrile"), None, "CC1CNCCC1", &[0], "- 3 2 1 6 5 4", TRAD),
    a("isonicotinic", "isonicotinate", "isonicotinoyl", Some("isonicotinamide"), Some("isonicotinonitrile"), Some("isonicotinaldehyde"), "Cc1ccncc1", &[0], "- 4 3 2 1 6 5", TRAD),
    a("picolinic", "picolinate", "picolinoyl", Some("picolinamide"), Some("picolinonitrile"), Some("picolinaldehyde"), "Cc1ccccn1", &[0], "- 2 3 4 5 6 1", TRAD),
    a("benzoic", "benzoate", "benzoyl", Some("benzamide"), Some("benzonitrile"), Some("benzaldehyde"), "Cc1ccccc1", &[0], "- 1 2 3 4 5 6", ALL),
    // 慣用の酸の Greek ロカント (`gamma-aminobutyric`, `alpha-phenylpropionic`): alpha は C2 (カルボキシの隣)
    a("propionic", "propionate", "propionyl", Some("propionamide"), Some("propionitrile"), Some("propionaldehyde"), "CCC", &[2], "3|beta 2|alpha 1", OLD),
    a("butyric", "butyrate", "butyryl", Some("butyramide"), Some("butyronitrile"), Some("butyraldehyde"), "CCCC", &[3], "4|gamma|omega 3|beta 2|alpha 1", OLD),
    a("isobutyric", "isobutyrate", "isobutyryl", Some("isobutyramide"), Some("isobutyronitrile"), Some("isobutyraldehyde"), "CC(C)C", &[0], "1 2|alpha 3 -", OLD),
    a("valeric", "valerate", "valeryl", Some("valeramide"), Some("valeronitrile"), Some("valeraldehyde"), "CCCCC", &[4], "5|delta|omega 4|gamma 3|beta 2|alpha 1", OLD),
    a("isovaleric", "isovalerate", "isovaleryl", Some("isovaleramide"), Some("isovaleronitrile"), Some("isovaleraldehyde"), "CCC(C)C", &[0], "1 2|alpha 3|beta 4|gamma -", OLD),
    a("caproic", "caproate", "caproyl", Some("caproamide"), Some("capronitrile"), Some("caproaldehyde"), "CCCCCC", &[5], "6|epsilon|omega 5|delta 4|gamma 3|beta 2|alpha 1", OLD),
    a("oxalic", "oxalate", "oxalyl", Some("oxamide"), None, None, "CC", &[0, 1], "1 2", ALL),
    a("malonic", "malonate", "malonyl", Some("malonamide"), Some("malononitrile"), Some("malonaldehyde"), "CCC", &[0, 2], "1 2 3", TRAD),
    a("succinic", "succinate", "succinyl", Some("succinamide"), Some("succinonitrile"), Some("succinaldehyde"), "CCCC", &[0, 3], "1 2 3 4", TRAD),
    a("malic", "malate", "maloyl", None, None, None, "CC(O)CC", &[0, 4], "1 2 - 3 4", TRAD),
    a("tartaric", "tartrate", "tartaroyl", None, None, None, "CC(O)C(O)C", &[0, 5], "1 2 - 3 - 4", TRAD),
    a("glutaric", "glutarate", "glutaryl", Some("glutaramide"), Some("glutaronitrile"), Some("glutaraldehyde"), "CCCCC", &[0, 4], "1 2 3 4 5", TRAD),
    // glutaconic = pent-2-enedioic (E/Z を決めない)
    a("glutaconic", "glutaconate", "glutaconyl", None, None, None, "CC=CCC", &[0, 4], "1 2 3 4 5", TRAD),
    a("adipic", "adipate", "adipoyl", Some("adipamide"), Some("adiponitrile"), Some("adipaldehyde"), "CCCCCC", &[0, 5], "1 2 3 4 5 6", TRAD),
    a("pimelic", "pimelate", "pimeloyl", Some("pimelamide"), Some("pimelonitrile"), None, "CCCCCCC", &[0, 6], "1 2 3 4 5 6 7", TRAD),
    a("suberic", "suberate", "suberoyl", Some("suberamide"), Some("suberonitrile"), None, "CCCCCCCC", &[0, 7], "1 2 3 4 5 6 7 8", TRAD),
    a("azelaic", "azelate", "azelaoyl", Some("azelamide"), Some("azelanitrile"), None, "CCCCCCCCC", &[0, 8], "1 2 3 4 5 6 7 8 9", TRAD),
    a("sebacic", "sebacate", "sebacoyl", Some("sebacamide"), Some("sebaconitrile"), None, "CCCCCCCCCC", &[0, 9], "1 2 3 4 5 6 7 8 9 10", TRAD),
    a("phthalic", "phthalate", "phthaloyl", Some("phthalamide"), Some("phthalonitrile"), Some("phthalaldehyde"), "Cc1c(C)cccc1", &[0, 3], "- 1 2 - 3 4 5 6", NOT_CAS),
    a("terephthalic", "terephthalate", "terephthaloyl", Some("terephthalamide"), Some("terephthalonitrile"), Some("terephthalaldehyde"), "Cc1ccc(C)cc1", &[0, 5], "- 1 2 3 4 - 5 6", NOT_CAS),
    a("isophthalic", "isophthalate", "isophthaloyl", Some("isophthalamide"), Some("isophthalonitrile"), Some("isophthalaldehyde"), "Cc1cc(C)ccc1", &[0, 4], "- 1 2 3 - 4 5 6", NOT_CAS),
    a("acrylic", "acrylate", "acryloyl", Some("acrylamide"), Some("acrylonitrile"), Some("acrylaldehyde"), "C=CC", &[2], "3 2 1", TRAD),
    a("methacrylic", "methacrylate", "methacryloyl", Some("methacrylamide"), Some("methacrylonitrile"), Some("methacrylaldehyde"), "C=C(C)C", &[3], "3 2 - 1", TRAD),
    a("pivalic", "pivalate", "pivaloyl", Some("pivalamide"), Some("pivalonitrile"), Some("pivalaldehyde"), "CC(C)(C)C", &[0], "1 2 3 - -", TRAD),
    a("propiolic", "propiolate", "propioloyl", Some("propiolamide"), Some("propiolonitrile"), Some("propiolaldehyde"), "C#CC", &[2], "3 2 1", TRAD),
    a("crotonic", "crotonate", "crotonoyl", Some("crotonamide"), Some("crotononitrile"), Some("crotonaldehyde"), "CC=CC", &[3], "4 3 2 1", TRAD),
    a("hydrocinnamic", "hydrocinnamate", "hydrocinnamoyl", Some("hydrocinnamamide"), Some("hydrocinnamonitrile"), Some("hydrocinnamaldehyde"), "c1(CCC)ccccc1", &[3], "1 beta alpha - 2 3 4 5 6", TRAD),
    a("cinnamic", "cinnamate", "cinnamoyl", Some("cinnamamide"), Some("cinnamonitrile"), Some("cinnamaldehyde"), "c1(C=CC)ccccc1", &[3], "1 beta alpha - 2 3 4 5 6", TRAD),
    // mandelic = 2-hydroxy-2-phenylacetic (環のロカントは phenyl の)
    a("mandelic", "mandelate", "mandeloyl", Some("mandelamide"), Some("mandelonitrile"), None, "c1(C(O)C)ccccc1", &[3], "1 alpha - - 2 3 4 5 6", TRAD),
    // benzilic = 2-hydroxy-2,2-diphenylacetic
    a("benzilic", "benzilate", "benziloyl", Some("benzilamide"), None, None, "CC(O)(c1ccccc1)c1ccccc1", &[0], "1 2 - - - - - - - - - - - - -", TRAD),
    // hydratropic = 2-phenylpropanoic、tropic = 3-hydroxy-2-phenylpropanoic、hydracrylic = 3-hydroxypropanoic
    a("hydratropic", "hydratropate", "hydratropoyl", Some("hydratropamide"), Some("hydratroponitrile"), Some("hydratropaldehyde"), "c1(C(C)C)ccccc1", &[3], "1 alpha beta - 2 3 4 5 6", TRAD),
    a("tropic", "tropate", "tropoyl", None, None, None, "c1(C(CO)C)ccccc1", &[4], "1 alpha beta - - 2 3 4 5 6", TRAD),
    a("hydracrylic", "hydracrylate", "hydracryloyl", Some("hydracrylamide"), Some("hydracrylonitrile"), None, "OCCC", &[3], "- 3 2 1", TRAD),
    a("glyceric", "glycerate", "glyceroyl", None, None, None, "OCC(O)C", &[4], "- 3 2 - 1", TRAD),
    a("hippuric", "hippurate", "hippuroyl", Some("hippuramide"), None, None, "c1(C(=O)NCC)ccccc1", &[5], "1 - - N alpha - 2 3 4 5 6", TRAD),
    a("pipecolic", "pipecolate", "pipecoloyl", Some("pipecolamide"), None, None, "C1(C)NCCCC1", &[1], "2 - 1|N 6 5 4 3", TRAD),
    a("orotic", "orotate", "orotoyl", None, None, None, "C1(C)=CC(=O)NC(=O)N1", &[1], "6 - 5 4 - 3 2 - 1", TRAD),
    a("cinchoninic", "cinchoninate", "cinchoninoyl", Some("cinchoninamide"), Some("cinchoninonitrile"), None, "c1(C)ccnc2ccccc12", &[1], "4 - 3 2 1 8a 8 7 6 5 4a", TRAD),
    a("thioctic", "thioctate", "thioctoyl", Some("thioctamide"), None, None, "C1(CCCCC)CCSS1", &[5], "6 5 4 3 2 1 7 8 - -", TRAD),
    a("gallic", "gallate", "galloyl", Some("gallamide"), None, None, "Cc1cc(O)c(O)c(O)c1", &[0], "- 1 2 3 - 4 - 5 - 6", TRAD),
    a("carbamic", "carbamate", "carbamoyl", None, None, None, "NC", &[1], "N -", ALL),
];
