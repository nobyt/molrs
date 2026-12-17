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
    a("alanine", "alaninate", "alanyl", Some("alaninamide"), None, None, "CC(N)C", &[3], "3 2 N 1", ALL),
    a("salicylic", "salicylate", "salicyloyl", Some("salicylamide"), None, Some("salicylaldehyde"), "Cc1ccccc1O", &[0], "- 1 2 3 4 5 6 -", TRAD),
    a("glycolic", "glycolate", "glycoloyl", Some("glycolamide"), None, None, "CCO", &[0], "1 2 -", TRAD),
    a("levulinic", "levulinate", "levulinoyl", None, None, None, "CCCC(C)=O", &[0], "1 2 3 4 5 -", TRAD),
    a("lactic", "lactate", "lactoyl", Some("lactamide"), None, None, "CC(C)O", &[0], "1 2 3 -", TRAD),
    a("pyruvic", "pyruvate", "pyruvoyl", None, None, None, "CC(C)=O", &[0], "1 2 3 -", TRAD),
    a("acetic", "acetate", "acetyl", Some("acetamide"), Some("acetonitrile"), Some("acetaldehyde"), "CC", &[1], "2 1", ALL),
    a("formic", "formate", "formyl", Some("formamide"), None, Some("formaldehyde"), "C", &[0], "1", ALL),
    a("nicotinic", "nicotinate", "nicotinoyl", Some("nicotinamide"), Some("nicotinonitrile"), Some("nicotinaldehyde"), "Cc1cccnc1", &[0], "- 3 4 5 6 1 2", TRAD),
    a("isonicotinic", "isonicotinate", "isonicotinoyl", Some("isonicotinamide"), Some("isonicotinonitrile"), Some("isonicotinaldehyde"), "Cc1ccncc1", &[0], "- 4 3 2 1 6 5", TRAD),
    a("picolinic", "picolinate", "picolinoyl", Some("picolinamide"), Some("picolinonitrile"), Some("picolinaldehyde"), "Cc1ccccn1", &[0], "- 2 3 4 5 6 1", TRAD),
    a("benzoic", "benzoate", "benzoyl", Some("benzamide"), Some("benzonitrile"), Some("benzaldehyde"), "Cc1ccccc1", &[0], "- 1 2 3 4 5 6", ALL),
    a("propionic", "propionate", "propionyl", Some("propionamide"), Some("propionitrile"), Some("propionaldehyde"), "CCC", &[2], "3 2 1", OLD),
    a("butyric", "butyrate", "butyryl", Some("butyramide"), Some("butyronitrile"), Some("butyraldehyde"), "CCCC", &[3], "4 3 2 1", OLD),
    a("oxalic", "oxalate", "oxalyl", Some("oxamide"), None, None, "CC", &[0, 1], "1 2", ALL),
    a("malonic", "malonate", "malonyl", Some("malonamide"), Some("malononitrile"), None, "CCC", &[0, 2], "1 2 3", TRAD),
    a("succinic", "succinate", "succinyl", Some("succinamide"), Some("succinonitrile"), None, "CCCC", &[0, 3], "1 2 3 4", TRAD),
    a("glutaric", "glutarate", "glutaryl", Some("glutaramide"), Some("glutaronitrile"), None, "CCCCC", &[0, 4], "1 2 3 4 5", TRAD),
    a("adipic", "adipate", "adipoyl", Some("adipamide"), Some("adiponitrile"), None, "CCCCCC", &[0, 5], "1 2 3 4 5 6", TRAD),
    a("phthalic", "phthalate", "phthaloyl", Some("phthalamide"), Some("phthalonitrile"), Some("phthalaldehyde"), "Cc1c(C)cccc1", &[0, 3], "- 1 2 - 3 4 5 6", NOT_CAS),
    a("terephthalic", "terephthalate", "terephthaloyl", Some("terephthalamide"), Some("terephthalonitrile"), Some("terephthalaldehyde"), "Cc1ccc(C)cc1", &[0, 5], "- 1 2 3 4 - 5 6", NOT_CAS),
    a("isophthalic", "isophthalate", "isophthaloyl", Some("isophthalamide"), Some("isophthalonitrile"), Some("isophthalaldehyde"), "Cc1cc(C)ccc1", &[0, 4], "- 1 2 3 - 4 5 6", NOT_CAS),
    a("acrylic", "acrylate", "acryloyl", Some("acrylamide"), Some("acrylonitrile"), Some("acrylaldehyde"), "C=CC", &[2], "3 2 1", TRAD),
    a("carbamic", "carbamate", "carbamoyl", None, None, None, "NC", &[1], "N -", ALL),
];
