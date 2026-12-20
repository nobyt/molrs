//! 置換基として固定された基 (接頭語)。
//!
//! 鎖・環から規則で作れる基 (`propyl`, `pyridin-2-yl`) はここに置かない。
//! ここにあるのは、単純接頭語 (`chloro`, `amino`) と、慣用名の基 (`isopropyl`)。

use super::{GroupDef, LexFeature};
use crate::dialect::{sets, Dialect::*, DialectSet};

const ALL: DialectSet = DialectSet::ALL;
const OLD_GIN: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin, Cas]);
const OLD_PUBCHEM_GIN: DialectSet = DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin, PubChem]);

const fn g(
    names: &'static [&'static str],
    smiles: &'static str,
    labels: Option<&'static str>,
    dialects: DialectSet,
    feature: LexFeature,
) -> GroupDef {
    GroupDef { names, smiles, attach: &[(0, 1)], labels, dialects, feature }
}

const fn gn(names: &'static [&'static str], smiles: &'static str, attach: &'static [(usize, u8)]) -> GroupDef {
    GroupDef { names, smiles, attach, labels: None, dialects: DialectSet::ALL, feature: LexFeature::Plain }
}

const fn g2(
    names: &'static [&'static str],
    smiles: &'static str,
    labels: Option<&'static str>,
    dialects: DialectSet,
    feature: LexFeature,
) -> GroupDef {
    GroupDef { names, smiles, attach: &[(0, 2)], labels, dialects, feature }
}

use LexFeature::*;

pub static GROUPS: &[GroupDef] = &[
    g2(&["diazo"], "[N+]=[N-]", None, ALL, LexFeature::Plain),
    gn(&["thionyl"], "S=O", &[(0, 1), (0, 1)]),
    gn(&["sulfuryl"], "S(=O)=O", &[(0, 1), (0, 1)]),
    gn(&["phosphoryl"], "P=O", &[(0, 1), (0, 1), (0, 1)]),
    GroupDef { labels: Some("C N"), ..gn(&["carbonimidoyl"], "C=N", &[(0, 1), (0, 1)]) },
    gn(&["phosphorothioyl", "thiophosphoryl"], "P=S", &[(0, 1), (0, 1), (0, 1)]),
    gn(&["carbonothioyl", "thiocarbonyl"], "C=S", &[(0, 1), (0, 1)]),
    gn(&["phosphorus"], "P", &[(0, 1), (0, 1), (0, 1)]),
    gn(&["carbon"], "C", &[(0, 1), (0, 1), (0, 1), (0, 1)]),
    gn(&["boron"], "B", &[(0, 1), (0, 1), (0, 1)]),
    gn(&["arsenic"], "[As]", &[(0, 1), (0, 1), (0, 1)]),
    gn(&["nitrosyl"], "N=O", &[(0, 1)]),
    gn(&["cyanogen"], "C#N", &[(0, 1)]),
    // ---- ハロゲン・単純接頭語 ----
    g(&["carbamothioyl"], "C(=S)N", Some("- - N"), ALL, Plain),
    g(&["formamido"], "NC=O", Some("N 1 -"), sets::NOT_PIN, Retained),
    g(&["methanesulfonamido"], "NS(=O)(=O)C", Some("N - - - -"), sets::NOT_PIN, Retained),
    g(&["benzenesulfonamido"], "NS(=O)(=O)c1ccccc1", Some("N - - - 1 2 3 4 5 6"), sets::NOT_PIN, Retained),
    g(&["styryl"], "C=Cc1ccccc1", Some("beta alpha 1 2 3 4 5 6"), sets::TRADITIONAL, Retained),
    g(&["benzhydryl"], "C(c1ccccc1)c1ccccc1", None, sets::TRADITIONAL, Retained),
    g(&["2-tolyl"], "c1ccccc1C", Some("1 6 5 4 3 2 -"), sets::TRADITIONAL, Retained),
    g(&["3-tolyl"], "c1cccc(C)c1", Some("1 6 5 4 3 - 2"), sets::TRADITIONAL, Retained),
    g(&["4-tolyl"], "c1ccc(C)cc1", Some("1 6 5 4 - 3 2"), sets::TRADITIONAL, Retained),
    g(&["phosphono"], "P(=O)(O)O", None, ALL, Plain),
    // ---- 同位体 ----
    g(&["deuterio"], "[2H]", None, ALL, Plain),
    g(&["tritio"], "[3H]", None, ALL, Plain),
    g(&["fluoro"], "F", None, ALL, Plain),
    g(&["chloro"], "Cl", None, ALL, Plain),
    g(&["bromo"], "Br", None, ALL, Plain),
    g(&["iodo"], "I", None, ALL, Plain),
    g(&["hydroxy"], "O", None, ALL, Plain),
    g(&["oxidanyl"], "O", None, sets::IUPAC2013, Spelling),
    g2(&["oxo"], "O", None, ALL, Plain),
    g2(&["thioxo"], "S", None, OLD_GIN, Spelling),
    g2(&["sulfanylidene"], "S", None, sets::IUPAC2013, Spelling),
    g2(&["imino"], "N", None, ALL, Plain),
    g2(&["azanylidene"], "N", None, sets::IUPAC2013, Spelling),
    g(&["amino"], "N", Some("N"), ALL, Plain),
    g(&["azanyl"], "N", Some("N"), sets::IUPAC2013, Spelling),
    g(&["nitro"], "[N+](=O)[O-]", None, ALL, Plain),
    g(&["nitroso"], "N=O", None, ALL, Plain),
    g(&["cyano"], "C#N", None, ALL, Plain),
    g(&["isocyano"], "[N+]#[C-]", None, ALL, Plain),
    g(&["cyanato"], "OC#N", None, ALL, Plain),
    g(&["isocyanato"], "N=C=O", None, ALL, Plain),
    g(&["thiocyanato"], "SC#N", None, ALL, Plain),
    g(&["isothiocyanato"], "N=C=S", None, ALL, Plain),
    g(&["azido"], "N=[N+]=[N-]", None, ALL, Plain),
    g(&["sulfanyl"], "S", Some("S"), sets::MODERN, Spelling),
    g(&["mercapto"], "S", Some("S"), sets::OLD, Spelling),
    g(&["thio"], "S", Some("S"), sets::OLD, Spelling),
    g(&["thionitroso"], "N=S", None, ALL, Plain),
    // 脂肪族アルコールの慣用名の基
    g(&["lauryl"], "CCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12"), OLD_PUBCHEM_GIN, Plain),
    g(&["myristyl"], "CCCCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12 13 14"), OLD_PUBCHEM_GIN, Plain),
    g(&["cetyl", "palmityl"], "CCCCCCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16"), OLD_PUBCHEM_GIN, Plain),
    g(&["stearyl"], "CCCCCCCCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18"), OLD_PUBCHEM_GIN, Plain),
    g(&["arachidyl"], "CCCCCCCCCCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20"), OLD_PUBCHEM_GIN, Plain),
    g(&["behenyl"], "CCCCCCCCCCCCCCCCCCCCCC", Some("1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22"), OLD_PUBCHEM_GIN, Plain),
    g(&["seleno"], "[Se]", Some("Se"), sets::OLD, Spelling),
    g(&["oxy"], "O", Some("O"), ALL, Plain),
    // `tert-butylperoxy`: -O-O- の結合子
    g(&["peroxy"], "OO", None, ALL, Plain),
    g(&["sulfonyl"], "S(=O)=O", None, ALL, Plain),
    g(&["sulfinyl"], "S=O", None, ALL, Plain),
    g(&["phosphinoyl", "phosphinyl"], "P=O", None, ALL, Plain),
    g(&["phosphinothioyl"], "P=S", None, ALL, Plain),
    g(&["sulfonimidoyl"], "S(=O)=N", None, ALL, Plain),
    g(&["sulfinimidoyl"], "S=N", None, ALL, Plain),
    g(&["sulfonodiimidoyl"], "S(=N)=N", None, ALL, Plain),
    g(&["carbonyl"], "C=O", None, ALL, Plain),
    g(&["sulfo"], "S(=O)(=O)O", None, ALL, Plain),
    g(&["borono"], "B(O)O", None, ALL, Plain),
    g(&["sulfamoyl"], "S(=O)(=O)N", Some("- - - N"), ALL, Plain),
    g(&["carboxy"], "C(=O)O", None, ALL, Plain),
    g(&["carboxylato"], "C(=O)[O-]", None, ALL, Plain),
    g(&["carbamoyl"], "C(=O)N", Some("- - N"), ALL, Plain),
    g(&["carbamimidoyl"], "C(=N)N", Some("- N' N"), sets::MODERN, Spelling),
    g(&["amidino"], "C(=N)N", Some("- N' N"), sets::OLD, Retained),
    g(&["hydroperoxy"], "OO", None, ALL, Plain),
    g(&["silyl"], "[SiH3]", None, ALL, Plain),
    g(&["stannyl"], "[SnH3]", None, ALL, Plain),
    g(&["germyl"], "[GeH3]", None, ALL, Plain),
    g(&["plumbyl"], "[PbH3]", None, ALL, Plain),
    g(&["boryl"], "[BH2]", None, ALL, Plain),
    g(&["hydrazinyl"], "NN", Some("N N'"), sets::MODERN, Spelling),
    g(&["hydrazino"], "NN", Some("N N'"), sets::OLD, Spelling),
    g(&["ureido"], "NC(=O)N", Some("N - - N'"), OLD_GIN, Retained),
    g(&["guanidino"], "NC(=N)N", None, OLD_GIN, Retained),
    g(&["oxido"], "[O-]", None, ALL, Plain),
    // ---- アルコキシ・アシル系の慣用 ----
    g(&["methoxy"], "OC", Some("- 1"), ALL, Plain),
    g(&["ethoxy"], "OCC", Some("- 1 2"), ALL, Plain),
    g(&["propoxy"], "OCCC", Some("- 1 2 3"), ALL, Plain),
    g(&["butoxy"], "OCCCC", Some("- 1 2 3 4"), ALL, Plain),
    g(&["phenoxy"], "Oc1ccccc1", Some("- 1 2 3 4 5 6"), ALL, Plain),
    g(&["isopropoxy"], "OC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["tert-butoxy", "t-butoxy"], "OC(C)(C)C", None, OLD_PUBCHEM_GIN, Retained),
    g(&["acetamido"], "NC(=O)C", Some("N 1 - 2"), sets::NOT_PIN, Retained),
    g(&["benzamido"], "NC(=O)c1ccccc1", Some("N - - 1 2 3 4 5 6"), sets::NOT_PIN, Retained),
    g(&["acetoxy"], "OC(=O)C", None, OLD_GIN, Retained),
    g(&["tosyl"], "S(=O)(=O)c1ccc(C)cc1", None, sets::TRADITIONAL, Retained),
    g(&["mesyl"], "S(=O)(=O)C", None, sets::OLD, Retained),
    // ---- 炭化水素基 ----
    g(&["phenyl"], "c1ccccc1", Some("1 2 3 4 5 6"), ALL, Plain),
    // CAS の鎖の位置 `alpha-methylbenzyl`, `alpha,alpha-dimethylphenethyl`
    g(&["benzyl"], "Cc1ccccc1", Some("alpha 1 2 3 4 5 6"), ALL, Plain),
    // `salicyl alcohol` = 2-hydroxybenzyl alcohol
    g(&["salicyl"], "Cc1c(O)cccc1", Some("alpha 1 2 - 3 4 5 6"), sets::OLD, Retained),
    g2(&["benzylidene", "benzyliden"], "Cc1ccccc1", Some("alpha 1 2 3 4 5 6"), ALL, Plain),
    g(&["phenethyl"], "CCc1ccccc1", Some("alpha beta 1 2 3 4 5 6"), sets::OLD, Retained),
    g(&["trityl"], "C(c1ccccc1)(c1ccccc1)c1ccccc1", None, sets::TRADITIONAL, Retained),
    g(&["vinyl"], "C=C", Some("1 2"), sets::TRADITIONAL, Retained),
    g(&["allyl"], "CC=C", Some("1 2 3"), sets::TRADITIONAL, Retained),
    g(&["isopropyl"], "C(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isopropenyl"], "C(C)=C", None, sets::TRADITIONAL, Retained),
    g(&["isobutyl"], "CC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isobutoxy", "isobutyloxy"], "OCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isopentyloxy", "isopentoxy", "isoamyloxy"], "OCCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isohexyl"], "CCCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isohexyloxy"], "OCCCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isoamyl"], "CCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["furfuryl"], "Cc1ccco1", Some("alpha 2 3 4 5 1"), sets::TRADITIONAL, Retained),
    g(&["thenyl"], "Cc1cccs1", Some("alpha 2 3 4 5 1"), sets::TRADITIONAL, Retained),
    g2(&["furfurylidene"], "Cc1ccco1", Some("alpha 2 3 4 5 1"), sets::TRADITIONAL, Retained),
    g2(&["thenylidene"], "Cc1cccs1", Some("alpha 2 3 4 5 1"), sets::TRADITIONAL, Retained),
    g(&["thiobenzoyl"], "C(=S)c1ccccc1", Some("- - 1 2 3 4 5 6"), sets::TRADITIONAL, Retained),
    g(&["thioacetyl"], "C(=S)C", None, sets::TRADITIONAL, Retained),
    g(&["sec-butyl"], "C(C)CC", None, sets::TRADITIONAL, Retained),
    g(&["tert-butyl", "t-butyl"], "C(C)(C)C", None, OLD_PUBCHEM_GIN, Retained),
    g(&["isopentyl"], "CCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["neopentyl"], "CC(C)(C)C", None, sets::TRADITIONAL, Retained),
    g(&["isooctyl"], "CCCCCC(C)C", None, sets::TRADITIONAL, Retained),
    g(&["glycidyl"], "CC1CO1", None, sets::TRADITIONAL, Retained),
    g(&["glycidyloxy", "glycidoxy"], "OCC1CO1", None, sets::TRADITIONAL, Retained),
    g(&["allenyl"], "C=C=C", None, sets::TRADITIONAL, Retained),
    g(&["pentafluorosulfanyl"], "S(F)(F)(F)(F)F", None, sets::TRADITIONAL, Retained),
    g(&["tert-pentyl"], "C(C)(C)CC", None, sets::TRADITIONAL, Retained),
    g2(&["methylene"], "C", None, sets::OLD, MethyleneYlidene),
    g(&["anilino"], "Nc1ccccc1", Some("N 1 2 3 4 5 6"), sets::NOT_PIN, Retained),
    g(&["morpholino"], "N1CCOCC1", Some("4 3 2 1 6 5"), sets::OLD, Retained),
    g(&["piperazino"], "N1CCNCC1", Some("1 2 3 4 5 6"), sets::OLD, Retained),
    g(&["pyrrolidino"], "N1CCCC1", Some("1 2 3 4 5"), sets::OLD, Retained),
    g(&["phenacyl"], "CC(=O)c1ccccc1", Some("- - - 1 2 3 4 5 6"), sets::OLD, Retained),
    g(&["piperidino"], "N1CCCCC1", Some("1 2 3 4 5 6"), sets::OLD, Retained),
    g(&["phosphonato"], "P(=O)([O-])[O-]", None, ALL, Plain),
    g(&["sulfinato"], "S(=O)[O-]", None, ALL, Plain),
    g(&["sulfonato"], "S(=O)(=O)[O-]", None, ALL, Plain),
    g(&["carboxylato"], "C(=O)[O-]", None, ALL, Plain),
    // 保護基の略号
    g(&["boc"], "C(=O)OC(C)(C)C", None, OLD_PUBCHEM_GIN, Plain),
    g(&["fmoc"], "C(=O)OCC1c2ccccc2-c2ccccc12", None, OLD_PUBCHEM_GIN, Plain),
    g(&["cbz"], "C(=O)OCc1ccccc1", None, OLD_PUBCHEM_GIN, Plain),
    g(&["cinnamyl"], "CC=Cc1ccccc1", Some("1 2 3 - - - - - -"), OLD_PUBCHEM_GIN, Plain),
];
