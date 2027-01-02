//! 綴りの揺れの表 (古い名前・CAS・業者の綴り → 読める形)。

use crate::AfterLast;
use super::*;

/// 文字列に出てくる 3 文字の組の集合。長い表の語のうち、明らかに出てこないものを飛ばすため
/// (大文字小文字は区別しない)。
struct Grams([u64; 64]);

impl Grams {
    fn bit(w: &[u8]) -> (usize, u64) {
        let h = w.iter().fold(0usize, |h, c| h * 31 + usize::from(c.to_ascii_lowercase()));
        (h / 64 % 64, 1 << (h % 64))
    }

    fn new(s: &str) -> Grams {
        let mut g = Grams([0; 64]);
        for w in s.as_bytes().windows(3) {
            let (i, b) = Grams::bit(w);
            g.0[i] |= b;
        }
        g
    }

    /// false なら `lit` は出てこない。
    fn may_contain(&self, lit: &str) -> bool {
        lit.as_bytes().windows(3).all(|w| {
            let (i, b) = Grams::bit(w);
            self.0[i] & b != 0
        })
    }
}

/// 綴りの異形を一つに揃える (`sulphate`, `carboxaldehyde`, `furan-2-carboxamido`, `2,6-xylyl`)。
pub(super) fn spelling_variants(mut n: Normalized) -> Normalized {
    // (異形, 置き換え, 語の途中にあること, 語の頭にあること, 後ろに続いてはならない文字列)
    const TABLE: &[(&str, &str, bool, bool, &str)] = &[
        ("sulph", "sulf", false, false, ""),
        ("anilinium", "benzenaminium", false, false, ""),
        ("o-toluidin", "2-methylanilin", false, false, ""),
        ("m-toluidin", "3-methylanilin", false, false, ""),
        ("p-toluidin", "4-methylanilin", false, false, ""),
        // `di-o-tolyl`, `2,2'-Di-ortho-tolyl` (倍数の後の o-/m-/p-)
        ("ortho-tolyl", "o-tolyl", false, false, ""),
        ("meta-tolyl", "m-tolyl", false, false, ""),
        ("para-tolyl", "p-tolyl", false, false, ""),
        ("di-o-tolyl", "bis(2-methylphenyl)", false, false, ""),
        ("tri-o-tolyl", "tris(2-methylphenyl)", false, false, ""),
        ("di-m-tolyl", "bis(3-methylphenyl)", false, false, ""),
        ("tri-m-tolyl", "tris(3-methylphenyl)", false, false, ""),
        ("di-p-tolyl", "bis(4-methylphenyl)", false, false, ""),
        ("tri-p-tolyl", "tris(4-methylphenyl)", false, false, ""),
        // `2-p-phenetidino` (ロカントの後の基)
        ("-o-phenetidino", "-(2-ethoxyanilino)", false, false, ""),
        ("-m-phenetidino", "-(3-ethoxyanilino)", false, false, ""),
        ("-p-phenetidino", "-(4-ethoxyanilino)", false, false, ""),
        // `m-Anisidine`, `p-Toluic acid`, `p-anisate`, `p-Dioxane` (CAS の倒置名に多い)
        ("o-anisidin", "2-methoxyanilin", false, false, ""),
        ("m-anisidin", "3-methoxyanilin", false, false, ""),
        ("p-anisidin", "4-methoxyanilin", false, false, ""),
        ("o-anisic acid", "2-methoxybenzoic acid", false, false, ""),
        ("m-anisic acid", "3-methoxybenzoic acid", false, false, ""),
        ("p-anisic acid", "4-methoxybenzoic acid", false, false, ""),
        ("o-anisate", "2-methoxybenzoate", false, false, ""),
        ("m-anisate", "3-methoxybenzoate", false, false, ""),
        ("p-anisate", "4-methoxybenzoate", false, false, ""),
        // `dimethylcarbamothioic chloride` = (CH3)2N-C(=S)Cl (酸のハロゲン化物。`carbamothioic` + 塩化物イオンと読まない)
        ("carbamothioic chloride", "carbamothioyl chloride", false, false, ""),
        ("carbamothioic bromide", "carbamothioyl bromide", false, false, ""),
        // CAS と P-66.4.1.2.2 の biguanide (biguanide とは番号が違う)
        ("imidodicarbonimidic diamide", "imidodicarbonimidic-diamide", false, false, ""),
        // `N,N-diethyl-m-toluamide` (DEET)
        ("2-toluamide", "2-methylbenzamide", false, false, ""),
        ("3-toluamide", "3-methylbenzamide", false, false, ""),
        ("4-toluamide", "4-methylbenzamide", false, false, ""),
        ("o-toluamide", "2-methylbenzamide", false, false, ""),
        ("m-toluamide", "3-methylbenzamide", false, false, ""),
        ("p-toluamide", "4-methylbenzamide", false, false, ""),
        ("o-toluic acid", "2-methylbenzoic acid", false, false, ""),
        ("m-toluic acid", "3-methylbenzoic acid", false, false, ""),
        ("p-toluic acid", "4-methylbenzoic acid", false, false, ""),
        ("o-toluate", "2-methylbenzoate", false, false, ""),
        ("m-toluate", "3-methylbenzoate", false, false, ""),
        ("p-toluate", "4-methylbenzoate", false, false, ""),
        ("p-dioxane", "1,4-dioxane", false, false, ""),
        ("p-cymen", "paracymen", false, false, ""),
        ("m-cymen", "metacymen", false, false, ""),
        ("m-dioxane", "1,3-dioxane", false, false, ""),
        // `o-Acetotoluidide, 6'-chloro-2-...-` = 6'-chloro-2-...-2'-methylacetanilide (CAS)
        ("o-acetotoluidide", "2'-methylacetanilide", false, false, ""),
        ("m-acetotoluidide", "3'-methylacetanilide", false, false, ""),
        ("p-acetotoluidide", "4'-methylacetanilide", false, false, ""),
        ("o-acetoanisidide", "2'-methoxyacetanilide", false, false, ""),
        ("m-acetoanisidide", "3'-methoxyacetanilide", false, false, ""),
        ("p-acetoanisidide", "4'-methoxyacetanilide", false, false, ""),
        ("o-acetophenetidide", "2'-ethoxyacetanilide", false, false, ""),
        ("m-acetophenetidide", "3'-ethoxyacetanilide", false, false, ""),
        ("p-acetophenetidide", "4'-ethoxyacetanilide", false, false, ""),
        ("o-propionotoluidide", "2'-methylpropionanilide", false, false, ""),
        ("m-propionotoluidide", "3'-methylpropionanilide", false, false, ""),
        ("p-propionotoluidide", "4'-methylpropionanilide", false, false, ""),
        ("o-propionoanisidide", "2'-methoxypropionanilide", false, false, ""),
        ("m-propionoanisidide", "3'-methoxypropionanilide", false, false, ""),
        ("p-propionoanisidide", "4'-methoxypropionanilide", false, false, ""),
        ("o-propionophenetidide", "2'-ethoxypropionanilide", false, false, ""),
        ("m-propionophenetidide", "3'-ethoxypropionanilide", false, false, ""),
        ("p-propionophenetidide", "4'-ethoxypropionanilide", false, false, ""),
        ("o-butyrotoluidide", "2'-methylbutyranilide", false, false, ""),
        ("m-butyrotoluidide", "3'-methylbutyranilide", false, false, ""),
        ("p-butyrotoluidide", "4'-methylbutyranilide", false, false, ""),
        ("o-butyroanisidide", "2'-methoxybutyranilide", false, false, ""),
        ("m-butyroanisidide", "3'-methoxybutyranilide", false, false, ""),
        ("p-butyroanisidide", "4'-methoxybutyranilide", false, false, ""),
        ("o-butyrophenetidide", "2'-ethoxybutyranilide", false, false, ""),
        ("m-butyrophenetidide", "3'-ethoxybutyranilide", false, false, ""),
        ("p-butyrophenetidide", "4'-ethoxybutyranilide", false, false, ""),
        ("o-valerotoluidide", "2'-methylvaleranilide", false, false, ""),
        ("m-valerotoluidide", "3'-methylvaleranilide", false, false, ""),
        ("p-valerotoluidide", "4'-methylvaleranilide", false, false, ""),
        ("o-valeroanisidide", "2'-methoxyvaleranilide", false, false, ""),
        ("m-valeroanisidide", "3'-methoxyvaleranilide", false, false, ""),
        ("p-valeroanisidide", "4'-methoxyvaleranilide", false, false, ""),
        ("o-valerophenetidide", "2'-ethoxyvaleranilide", false, false, ""),
        ("m-valerophenetidide", "3'-ethoxyvaleranilide", false, false, ""),
        ("p-valerophenetidide", "4'-ethoxyvaleranilide", false, false, ""),
        ("o-benzotoluidide", "2'-methylbenzanilide", false, false, ""),
        ("m-benzotoluidide", "3'-methylbenzanilide", false, false, ""),
        ("p-benzotoluidide", "4'-methylbenzanilide", false, false, ""),
        ("o-benzoanisidide", "2'-methoxybenzanilide", false, false, ""),
        ("m-benzoanisidide", "3'-methoxybenzanilide", false, false, ""),
        ("p-benzoanisidide", "4'-methoxybenzanilide", false, false, ""),
        ("o-benzophenetidide", "2'-ethoxybenzanilide", false, false, ""),
        ("m-benzophenetidide", "3'-ethoxybenzanilide", false, false, ""),
        ("p-benzophenetidide", "4'-ethoxybenzanilide", false, false, ""),
        ("o-formotoluidide", "2'-methylformanilide", false, false, ""),
        ("m-formotoluidide", "3'-methylformanilide", false, false, ""),
        ("p-formotoluidide", "4'-methylformanilide", false, false, ""),
        ("o-formoanisidide", "2'-methoxyformanilide", false, false, ""),
        ("m-formoanisidide", "3'-methoxyformanilide", false, false, ""),
        ("p-formoanisidide", "4'-methoxyformanilide", false, false, ""),
        ("o-formophenetidide", "2'-ethoxyformanilide", false, false, ""),
        ("m-formophenetidide", "3'-ethoxyformanilide", false, false, ""),
        ("p-formophenetidide", "4'-ethoxyformanilide", false, false, ""),
        ("o-phenetidin", "2-ethoxyanilin", false, false, ""),
        ("m-phenetidin", "3-ethoxyanilin", false, false, ""),
        ("p-phenetidin", "4-ethoxyanilin", false, false, ""),
        // norbornane = bicyclo[2.2.1]heptane (CAS は 5-ene の番号)
        ("5-norbornen-2-yl", "bicyclo[2.2.1]hept-5-en-2-yl", false, false, ""),
        ("5-norbornene", "bicyclo[2.2.1]hept-5-ene", false, false, ""),
        // ロカントのない norbornanol/norbornanone は 2 位 (exo/endo もこの位置のこと; norcamphor)
        ("norbornanol", "bicyclo[2.2.1]heptan-2-ol", false, true, ""),
        ("norbornanone", "bicyclo[2.2.1]heptan-2-one", false, true, ""),
        ("norbornylamine", "bicyclo[2.2.1]heptan-2-amine", false, true, ""),
        ("norborn-5-en", "bicyclo[2.2.1]hept-5-en", false, false, ""),
        ("norborn-2-en", "bicyclo[2.2.1]hept-2-en", false, false, ""),
        ("norbornene", "bicyclo[2.2.1]hept-2-ene", false, false, ""),
        ("norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene", false, false, ""),
        ("norbornan", "bicyclo[2.2.1]heptan", false, false, ""),
        ("norbornyl", "bicyclo[2.2.1]heptyl", false, false, ""),
        ("nitrous amide", "nitrousamide", false, false, ""),
        // D/L のヒドロキシ酸
        ("l-lactic", "(S)-lactic", false, true, ""),
        ("d-lactic", "(R)-lactic", false, true, ""),
        ("l-lactate", "(S)-lactate", false, true, ""),
        ("d-lactate", "(R)-lactate", false, true, ""),
        ("l-malic", "(S)-malic", false, true, ""),
        ("d-malic", "(R)-malic", false, true, ""),
        ("l-malate", "(S)-malate", false, true, ""),
        ("d-malate", "(R)-malate", false, true, ""),
        ("l-tartaric", "(2R,3R)-tartaric", false, true, ""),
        ("d-tartaric", "(2S,3S)-tartaric", false, true, ""),
        ("l-tartrate", "(2R,3R)-tartrate", false, true, ""),
        ("d-tartrate", "(2S,3S)-tartrate", false, true, ""),
        ("dl-lactic", "lactic", false, true, ""),
        ("dl-lactate", "lactate", false, true, ""),
        ("dl-malic", "malic", false, true, ""),
        ("dl-malate", "malate", false, true, ""),
        ("dl-tartaric", "tartaric", false, true, ""),
        ("dl-tartrate", "tartrate", false, true, ""),
        ("l-(+)-tartaric", "(2R,3R)-tartaric", false, true, ""),
        ("d-(-)-tartaric", "(2S,3S)-tartaric", false, true, ""),
        ("l-(-)-malic", "(S)-malic", false, true, ""),
        ("d-(+)-malic", "(R)-malic", false, true, ""),
        ("l-(+)-lactic", "(S)-lactic", false, true, ""),
        ("d-(-)-lactic", "(R)-lactic", false, true, ""),
        ("meso-tartaric", "(2R,3S)-tartaric", false, true, ""),
        ("meso-tartrate", "(2R,3S)-tartrate", false, true, ""),
        // 位置付きの旧名のケトン (`6-methoxy-1-tetralone`, `2,7-dibromo-9-fluorenone`)
        ("alpha-tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("beta-tetralone", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        ("1-tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("2-tetralone", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        // `5-methoxybenzoxazolone` = 1,3-benzoxazol-2(3H)-one (`benzimidazolone` は PubChem では 2H-...-2-one のまま)
        // 慣用の置換基名: 2-thenyl = thiophen-2-ylmethyl, o-anisyl = 2-methoxyphenyl,
        // 1-anthraquinonyl = 9,10-dioxoanthracen-1-yl, 2-bornyl = 1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl
        ("2-thenyl", "(thiophen-2-ylmethyl)", false, true, ""),
        ("3-thenyl", "thenyl3", false, true, ""),
        ("di-o-anisyl", "bis(2-methoxyphenyl)", false, false, ""),
        ("di-m-anisyl", "bis(3-methoxyphenyl)", false, false, ""),
        ("di-p-anisyl", "bis(4-methoxyphenyl)", false, false, ""),
        ("o-anisyl", "(2-methoxyphenyl)", false, false, ""),
        ("m-anisyl", "(3-methoxyphenyl)", false, false, ""),
        ("p-anisyl", "(4-methoxyphenyl)", false, false, ""),
        ("1-anthraquinonyl", "(9,10-dioxoanthracen-1-yl)", false, true, ""),
        ("2-anthraquinonyl", "(9,10-dioxoanthracen-2-yl)", false, true, ""),
        ("2-bornyl", "(1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl)", false, false, ""),
        ("cyclopropaneamido", "cyclopropanecarboxamido", false, false, ""),
        ("cyclobutaneamido", "cyclobutanecarboxamido", false, false, ""),
        ("cyclopentaneamido", "cyclopentanecarboxamido", false, false, ""),
        ("cyclohexaneamido", "cyclohexanecarboxamido", false, false, ""),
        ("cycloheptaneamido", "cycloheptanecarboxamido", false, false, ""),
        // 番号はアダマンタンと同じ
        ("azaadamantan", "azatricyclo[3.3.1.1^{3,7}]decan", false, false, ""),
        ("oxaadamantan", "oxatricyclo[3.3.1.1^{3,7}]decan", false, false, ""),
        ("thiaadamantan", "thiatricyclo[3.3.1.1^{3,7}]decan", false, false, ""),
        ("thiooxindole", "indoline-2-thione", false, false, "-"),
        ("2-oxindole-", "2-oxoindoline-", false, false, ""),
        ("oxindole-", "2-oxoindoline-", false, false, ""),
        ("2-oxindole", "indolin-2-one", false, false, ""),
        ("oxindole", "indolin-2-one", false, false, ""),
        ("2-oxindol-", "2-oxoindolin-", false, false, ""),
        ("oxindol-", "2-oxoindolin-", false, false, ""),
        ("cyclopentapyrimidin", "cyclopenta[d]pyrimidin", false, false, ""),
        ("cyclopentapyrazin", "cyclopenta[b]pyrazin", false, false, ""),
        ("cyclopentapyrazol", "cyclopenta[c]pyrazol", false, false, ""),
        ("ethenoxy", "ethenyloxy", true, false, ""),
        ("3-cephem", "cephem", false, false, ""),
        ("ceph-3-em", "cephem", false, false, ""),
        ("2-cephem", "2,3-didehydrocepham", false, false, ""),
        ("ceph-2-em", "2,3-didehydrocepham", false, false, ""),
        ("1-carbapen-2-em", "carbapenem", false, false, ""),
        ("carbapen-2-em", "carbapenem", false, false, ""),
        ("1-carbapenam", "carbapenam", false, false, ""),
        ("2-penem", "penem", false, false, ""),
        // `2-(cyclohexylcarbamamido)benzamide`, `[...]carbamamido`: -NH-CO-NH-
        ("carbamamido", "ureido", false, false, ""),
        ("isonicotinimidamide", "pyridine-4-carboximidamide", false, false, ""),
        ("nicotinimidamide", "pyridine-3-carboximidamide", false, false, ""),
        ("picolinimidamide", "pyridine-2-carboximidamide", false, false, ""),
        ("acetimidamide", "ethanimidamide", false, false, ""),
        ("formimidamide", "methanimidamide", false, false, ""),
        ("homopiperazin", "1,4-diazepan", false, false, ""),
        // アザインドール: ピロロピリジンと番号が同じ
        ("4-azaindoline", "2,3-dihydro-1H-pyrrolo[3,2-b]pyridine", false, false, ""),
        ("4-azaindolin-", "2,3-dihydro-1H-pyrrolo[3,2-b]pyridin-", false, false, ""),
        ("4-azaindole", "1H-pyrrolo[3,2-b]pyridine", false, false, ""),
        ("4-azaindol-", "1H-pyrrolo[3,2-b]pyridin-", false, false, ""),
        ("5-azaindoline", "2,3-dihydro-1H-pyrrolo[3,2-c]pyridine", false, false, ""),
        ("5-azaindolin-", "2,3-dihydro-1H-pyrrolo[3,2-c]pyridin-", false, false, ""),
        ("5-azaindole", "1H-pyrrolo[3,2-c]pyridine", false, false, ""),
        ("5-azaindol-", "1H-pyrrolo[3,2-c]pyridin-", false, false, ""),
        ("6-azaindoline", "2,3-dihydro-1H-pyrrolo[2,3-c]pyridine", false, false, ""),
        ("6-azaindolin-", "2,3-dihydro-1H-pyrrolo[2,3-c]pyridin-", false, false, ""),
        ("6-azaindole", "1H-pyrrolo[2,3-c]pyridine", false, false, ""),
        ("6-azaindol-", "1H-pyrrolo[2,3-c]pyridin-", false, false, ""),
        ("7-azaindoline", "2,3-dihydro-1H-pyrrolo[2,3-b]pyridine", false, false, ""),
        ("7-azaindolin-", "2,3-dihydro-1H-pyrrolo[2,3-b]pyridin-", false, false, ""),
        ("7-azaindole", "1H-pyrrolo[2,3-b]pyridine", false, false, ""),
        ("7-azaindol-", "1H-pyrrolo[2,3-b]pyridin-", false, false, ""),
        // `1-benzothiopyran` は語幹にロカントを含むので λ を付けられない: thiochromene で読む
        ("1lambda6-benzothiopyran", "1lambda6-thiochromen", false, false, ""),
        ("1lambda4-benzothiopyran", "1lambda4-thiochromen", false, false, ""),
        ("1lambda4-benzopyran", "1lambda4-chromen", false, false, ""),
        ("2lambda4-benzopyran", "2lambda4-isochromen", false, false, ""),
        ("2lambda6-benzothiopyran", "2lambda6-isothiochromen", false, false, ""),
        ("2lambda4-benzothiopyran", "2lambda4-isothiochromen", false, false, ""),
        ("dideutero", "dideuterio", false, false, ""),
        ("trideutero", "trideuterio", false, false, ""),
        // `chlorosulfuric acid` = ClSO3H (O-Cl ではない)
        ("chlorosulfuric acid", "sulfurochloridic acid", false, true, ""),
        ("chlorosulfonic acid", "sulfurochloridic acid", false, true, ""),
        ("chlorosulphuric acid", "sulfurochloridic acid", false, true, ""),
        ("chlorosulphonic acid", "sulfurochloridic acid", false, true, ""),
        ("chlorosulfate", "sulfurochloridate", false, true, ""),
        ("chlorosulfonate", "sulfurochloridate", false, true, ""),
        ("chlorosulphate", "sulfurochloridate", false, true, ""),
        ("chlorosulphonate", "sulfurochloridate", false, true, ""),
        ("chlorophosphoric acid", "phosphorochloridic acid", false, true, ""),
        ("chlorophosphate", "phosphorochloridate", false, true, ""),
        ("dichlorophosphoric acid", "phosphorodichloridic acid", false, true, ""),
        ("dichlorophosphate", "phosphorodichloridate", false, true, ""),
        ("dichlorophosphite", "phosphorodichloridite", false, true, ""),
        ("fluorosulfuric acid", "sulfurofluoridic acid", false, true, ""),
        ("fluorosulfonic acid", "sulfurofluoridic acid", false, true, ""),
        ("fluorosulphuric acid", "sulfurofluoridic acid", false, true, ""),
        ("fluorosulphonic acid", "sulfurofluoridic acid", false, true, ""),
        ("fluorosulfate", "sulfurofluoridate", false, true, ""),
        ("fluorosulfonate", "sulfurofluoridate", false, true, ""),
        ("fluorosulphate", "sulfurofluoridate", false, true, ""),
        ("fluorosulphonate", "sulfurofluoridate", false, true, ""),
        ("fluorophosphoric acid", "phosphorofluoridic acid", false, true, ""),
        ("fluorophosphate", "phosphorofluoridate", false, true, ""),
        ("difluorophosphoric acid", "phosphorodifluoridic acid", false, true, ""),
        ("difluorophosphate", "phosphorodifluoridate", false, true, ""),
        ("3-sulfolene", "2,5-dihydrothiophene 1,1-dioxide", false, true, ""),
        ("2-sulfolene", "2,3-dihydrothiophene 1,1-dioxide", false, true, ""),
        // フラノシル (N-グリコシド、ヌクレオシドの糖): oxolan-2-yl
        ("2-deoxy-beta-d-ribofuranosyl", "[(2R,4S,5R)-4-hydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        ("beta-d-ribofuranosyl", "[(2R,3R,4S,5R)-3,4-dihydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        ("beta-d-arabinofuranosyl", "[(2R,3S,4S,5R)-3,4-dihydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        // 単糖のグリコシル基 (O-グリコシド): 系統名の oxan-2-yl と CIP 記述子
        ("beta-d-glucopyranosyloxy", "[(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-glucopyranosyl)", "((2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-glucopyranosyloxy", "[(2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-glucopyranosyl)", "((2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-galactopyranosyloxy", "[(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-galactopyranosyl)", "((2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-galactopyranosyloxy", "[(2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-galactopyranosyl)", "((2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-mannopyranosyloxy", "[(2R,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-mannopyranosyl)", "((2R,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-mannopyranosyloxy", "[(2S,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-mannopyranosyl)", "((2S,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-xylopyranosyloxy", "[(2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl]oxy", false, false, ""),
        ("(beta-d-xylopyranosyl)", "((2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl)", false, false, ""),
        ("alpha-d-xylopyranosyloxy", "[(2R,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-xylopyranosyl)", "((2R,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl)", false, false, ""),
        ("2(3h)-benzoxazolone", "benzoxazol-2(3H)-one", false, false, ""),
        ("2(3h)-benzothiazolone", "benzothiazol-2(3H)-one", false, false, ""),
        ("2-benzoxazolone", "benzoxazol-2(3H)-one", false, false, ""),
        ("2-benzothiazolone", "benzothiazol-2(3H)-one", false, false, ""),
        ("2-benzimidazolinone", "benzimidazol-2(3H)-one", false, false, ""),
        // `1,3-Dimethylbenzimidazoline-2-thione`, `benzothiazoline-2-thione`, `benzoxazoline-2-one` (2,3-ジヒドロ + 2 位の =X)
        ("benzimidazoline-2-thione", "benzimidazole-2(3H)-thione", false, false, ""),
        ("benzimidazoline-2-one", "benzimidazol-2(3H)-one", false, false, ""),
        ("benzothiazoline-2-thione", "1,3-benzothiazole-2(3H)-thione", false, false, ""),
        ("benzothiazoline-2-one", "1,3-benzothiazol-2(3H)-one", false, false, ""),
        ("benzoxazoline-2-thione", "1,3-benzoxazole-2(3H)-thione", false, false, ""),
        ("benzoxazoline-2-one", "1,3-benzoxazol-2(3H)-one", false, false, ""),
        ("benzoxazolone", "benzoxazol-2(3H)-one", false, false, "-"),
        ("benzothiazolone", "benzothiazol-2(3H)-one", false, false, "-"),
        (")dithio]", ")disulfanyl]", false, false, ""),
        (")dithio)", ")disulfanyl)", false, false, ""),
        // `(S)-(+)-2-butanol`: 記述子の後の旋光の符号は構造に関係しない
        (")-(+)-", ")-", false, false, ""),
        (")-(-)-", ")-", false, false, ""),
        // BINOL `1,1'-bi-2-naphthol` = 1,1'-binaphthalene-2,2'-diol
        ("bi-2-naphthol", "binaphthalene-2,2'-diol", false, false, ""),
        ("bi-2-naphthalenol", "binaphthalene-2,2'-diol", false, false, ""),
        // 縮合の結合 a が alpha に化けたもの `[1,2,4]triazolo[3,4-alpha]phthalazine`
        ("-alpha]", "-a]", false, false, ""),
        // Lexichem の `5,6-dihydroiindeno[7,1-de:1',7'-fg]…` (d が落ちている)
        ("hydroiindeno[", "hydrodiindeno[", false, false, ""),
        // (P が 12 位の番号のものだけ。規則の番号 (P が 7 位) の名前は縮合命名として読む)
        ("4,5,6,7-tetrahydrodiindeno[7,1-de:1',7'-fg][1,3,2]dioxaphosphocin", "4,5,6,7-tetrahydrospirodiindenodioxaphosphocin", false, false, ""),
        ("5,6-dihydrodiindeno[7,1-de:1',7'-fg][1,3,2]dioxaphosphocin", "5,6-dihydrospirodiindenodioxaphosphocin", false, false, ""),
        ("'']bipyridin", "']bipyridin", false, false, ""),
        ("o-cresyl", "2-methylphenyl", false, false, ""),
        ("m-cresyl", "3-methylphenyl", false, false, ""),
        ("p-cresyl", "4-methylphenyl", false, false, ""),
        // CAS `5-(3,3-dimethyl-1-triazeno)` = 3,3-dimethyltriazen-1-yl
        ("-1-triazeno", "triazen-1-yl", false, false, ""),
        ("(1-triazeno)", "(triazen-1-yl)", false, false, ""),
        ("triaz-1-en-1-yl", "triazen-1-yl", false, false, ""),
        ("nedi-yl", "nediyl", false, false, ""),
        // CAS `3-phenyl-2-triazenyl` = 3-phenyltriaz-2-en-1-yl (ロカント 2 は二重結合のもの)
        ("-2-triazenyl", "triaz-2-en-1-yl", false, false, ""),
        ("-1-triazenyl", "triazen-1-yl", false, false, ""),
        // cyclotriphosphazene (置換基は P に) = 1,3,5,2λ5,4λ5,6λ5-triazatriphosphinine
        ("cyclotriphosphazene", "1,3,5,2lambda5,4lambda5,6lambda5-triazatriphosphinine", false, false, ""),
        ("cyclotetraphosphazene", "1,3,5,7,2lambda5,4lambda5,6lambda5,8lambda5-tetrazatetraphosphocine", false, false, ""),
        // `3,3-dimethyl-1-triazen-1-yl`, `1-methyl-2-triazen-1-yl` (CAS の不飽和ロカント)
        ("-1-triazen-1-yl", "triazen-1-yl", false, false, ""),
        ("(1-triazen-1-yl)", "(triazen-1-yl)", false, false, ""),
        ("-2-triazen-1-yl", "triaz-2-en-1-yl", false, false, ""),
        // 縮合接頭語の位置番号を括弧なしで書いたもの `6-chloro-1,2,4-triazolo[4,3-b]pyridazine`
        ("1,2,4-triazolo[", "[1,2,4]triazolo[", false, false, ""),
        ("1,2,3-triazolo[", "[1,2,3]triazolo[", false, false, ""),
        ("1,2,4-triazino[", "[1,2,4]triazino[", false, false, ""),
        ("1,3,4-thiadiazolo[", "[1,3,4]thiadiazolo[", false, false, ""),
        ("1,3,4-oxadiazolo[", "[1,3,4]oxadiazolo[", false, false, ""),
        ("1,4-dithiino[", "[1,4]dithiino[", false, false, ""),
        ("1,3-benzodioxolo[", "[1,3]benzodioxolo[", false, false, ""),
        ("1,3-dioxolo[", "[1,3]dioxolo[", false, false, ""),
        // 文字化けしたプライム `1,1 inverted exclamation mark-biphenyl` (¡ の文字名)
        (" inverted exclamation marka", "'", false, false, ""),
        (" inverted exclamation mark", "'", false, false, ""),
        ("4(1h)-quinolone", "quinolin-4(1H)-one", false, false, ""),
        ("2(1h)-quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("1(2h)-isoquinolone", "isoquinolin-1(2H)-one", false, false, ""),
        ("4-quinolone", "quinolin-4(1H)-one", false, false, ""),
        ("2-quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("9-fluorenone", "fluorenone", false, false, ""),
        ("9-xanthone", "xanthone", false, false, ""),
        ("9-anthrone", "anthrone", false, false, ""),
        ("9-acridone", "acridone", false, false, ""),
        ("9(10h)-acridone", "acridone", false, false, ""),
        ("carboxaldehyde", "carbaldehyde", false, false, ""),
        ("carboxamido", "carbonylamino", true, false, ""),
        ("sulfonamido", "sulfonylamino", true, false, ""),
        // PubChem `2-(3-methylbutanamido)`, `hex-5-ynamido`, `methanesulfinamido`: 系統名のアミドの amido は acyl + amino
        ("anamido", "anoylamino", true, false, ""),
        ("enamido", "enoylamino", true, false, ""),
        ("ynamido", "ynoylamino", true, false, ""),
        ("sulfinamido", "sulfinylamino", true, false, ""),
        // `sodium dimethyldithiocarbamate` = carbamodithioate (di + thio の置換接頭語ではない)
        ("dithiocarbamate", "carbamodithioate", false, false, ""),
        ("dithiocarbamic acid", "carbamodithioic acid", false, false, ""),
        // `butanebis(thioic S-acid)`, `S,S-dimethyl butanebis(thioate)`: 2 つの -C(=O)S-
        ("bis(aminium)", "diaminium", false, false, ""),
        ("bis(aminide)", "diaminide", false, false, ""),
        ("tris(aminide)", "triaminide", false, false, ""),
        ("tris(aminium)", "triaminium", false, false, ""),
        ("tetrakis(aminium)", "tetraaminium", false, false, ""),
        ("bis(imidamidium)", "diimidamidium", false, false, ""),
        ("tris(imidamidium)", "triimidamidium", false, false, ""),
        ("bis(carboximidamidium)", "dicarboximidamidium", false, false, ""),
        ("tris(carboximidamidium)", "tricarboximidamidium", false, false, ""),
        ("bis(amidium)", "diamidium", false, false, ""),
        ("tris(amidium)", "triamidium", false, false, ""),
        ("bis(carboxamidium)", "dicarboxamidium", false, false, ""),
        ("tris(carboxamidium)", "tricarboxamidium", false, false, ""),
        ("bis(iminium)", "diiminium", false, false, ""),
        // `butanebis(nitrilium)` (P-73.1.2.1)
        ("bis(nitrilium)", "dinitrilium", false, false, ""),
        ("bis(carbonitrilium)", "dicarbonitrilium", false, false, ""),
        ("bis(ylium)", "diylium", false, false, ""),
        ("tris(ylium)", "triylium", false, false, ""),
        ("tetrakis(ylium)", "tetraylium", false, false, ""),
        ("hexakis(ylium)", "hexaylium", false, false, ""),
        ("bis(thioic s-acid)", "dithioic s-acid", false, false, ""),
        ("bis(thioic o-acid)", "dithioic O-acid", false, false, ""),
        ("bis(thioate)", "dithioate", false, false, ""),
        ("bis(thioamide)", "dithioamide", false, false, ""),
        ("bis(thiohydrazide)", "dithiohydrazide", false, false, ""),
        // `ethanolamine` は 2-アミノエタノール (ethan-1-ol-1-amine ではない)。N の置換 (`N-methylethanolamine`) が
        // 使えるようにアミンを母体にする
        ("triethanolamine", "tris(2-hydroxyethyl)amine", false, false, ""),
        ("diethanolamine", "bis(2-hydroxyethyl)amine", false, false, ""),
        ("isopropanolamine", "2-hydroxypropylamine", false, true, ""),
        ("ethanolamine", "2-hydroxyethylamine", false, false, ""),
        ("propanolamine", "3-hydroxypropylamine", false, false, ""),
        ("picolinamido", "picolinoylamino", false, false, ""),
        ("isonicotinamido", "isonicotinoylamino", false, false, ""),
        ("nicotinamido", "nicotinoylamino", false, false, ""),
        ("pivalamido", "pivaloylamino", false, false, ""),
        // `phenylglyoxylyl chloride` = 2-oxo-2-phenylacetyl chloride
        ("glyoxalyl chloride", "oxoacetyl chloride", false, false, ""),
        ("glyoxylyl chloride", "oxoacetyl chloride", false, false, ""),
        ("glyoxalyl", "glyoxylyl", false, false, ""),
        ("alpha-naphthol", "naphthalen-1-ol", false, false, ""),
        ("beta-naphthol", "naphthalen-2-ol", false, false, ""),
        ("xylyl", "dimethylphenyl", false, false, "ene"),
        ("o-xylene", "1,2-dimethylbenzene", false, true, ""),
        ("m-xylene", "1,3-dimethylbenzene", false, true, ""),
        ("p-xylene", "1,4-dimethylbenzene", false, true, ""),
        // テルペンの母体: `p-menthane` (= menthane), CAS の古い形 `2-pinene` (= pin-2-ene), `alpha-pinene`
        ("p-menth", "menth", false, false, ""),
        ("spirostane", "spirostan", false, false, ""),
        // 位置のない `cyclopentadienyl` は C5H5 (cyclopenta-2,4-dien-1-yl)
        ("cyclopentadienyl", "cyclopenta-2,4-dien-1-yl", false, false, ""),
        ("card-20(22)-enolide", "cardenolide", false, false, ""),
        ("bufa-20,22-dienolide", "bufadienolide", false, false, ""),
        ("furostane", "furostan", false, false, ""),
        // 括弧のない `S(+)-`, `R(-)-` (語頭)
        ("s(+)-", "(S)-", false, true, ""),
        ("s(-)-", "(S)-", false, true, ""),
        ("r(+)-", "(R)-", false, true, ""),
        ("r(-)-", "(R)-", false, true, ""),
        ("alpha-pinene", "pin-2-ene", false, false, ""),
        ("beta-pinene", "pin-2(10)-ene", false, false, ""),
        ("2(10)-pinene", "pin-2(10)-ene", false, false, ""),
        ("2-pinene", "pin-2-ene", false, false, ""),
        ("3-carene", "car-3-ene", false, false, ""),
        ("2-carene", "car-2-ene", false, false, ""),
        ("2-bornene", "born-2-ene", false, false, ""),
        ("siloxy", "silyloxy", true, false, ""),
        ("thien-", "thiophen-", false, false, ""),
        ("pyrrolidone", "pyrrolidinone", false, false, ""),
        ("naphthol", "naphthalenol", false, false, ""),
        // CAS の連結基 `hexamethylenebis(`, `oxydimethylene`
        // (長いものを先に: `tetradecamethylenedi` を decamethylenedi と読まない)
        ("undecamethylenebis", "undecane-1,11-diylbis", false, false, ""),
        ("undecamethylenedi", "undecane-1,11-diyldi", false, false, ""),
        ("tridecamethylenebis", "tridecane-1,13-diylbis", false, false, ""),
        ("tridecamethylenedi", "tridecane-1,13-diyldi", false, false, ""),
        ("tetradecamethylenebis", "tetradecane-1,14-diylbis", false, false, ""),
        ("tetradecamethylenedi", "tetradecane-1,14-diyldi", false, false, ""),
        ("pentadecamethylenebis", "pentadecane-1,15-diylbis", false, false, ""),
        ("pentadecamethylenedi", "pentadecane-1,15-diyldi", false, false, ""),
        ("hexadecamethylenebis", "hexadecane-1,16-diylbis", false, false, ""),
        ("hexadecamethylenedi", "hexadecane-1,16-diyldi", false, false, ""),
        ("heptadecamethylenebis", "heptadecane-1,17-diylbis", false, false, ""),
        ("heptadecamethylenedi", "heptadecane-1,17-diyldi", false, false, ""),
        ("octadecamethylenebis", "octadecane-1,18-diylbis", false, false, ""),
        ("octadecamethylenedi", "octadecane-1,18-diyldi", false, false, ""),
        ("nonadecamethylenebis", "nonadecane-1,19-diylbis", false, false, ""),
        ("nonadecamethylenedi", "nonadecane-1,19-diyldi", false, false, ""),
        ("eicosamethylenebis", "icosane-1,20-diylbis", false, false, ""),
        ("eicosamethylenedi", "icosane-1,20-diyldi", false, false, ""),
        ("icosamethylenebis", "icosane-1,20-diylbis", false, false, ""),
        ("icosamethylenedi", "icosane-1,20-diyldi", false, false, ""),
        ("trimethylenebis", "propane-1,3-diylbis", false, false, ""),
        ("trimethylenedi", "propane-1,3-diyldi", false, false, ""),
        ("tetramethylenebis", "butane-1,4-diylbis", false, false, ""),
        ("tetramethylenedi", "butane-1,4-diyldi", false, false, ""),
        ("pentamethylenebis", "pentane-1,5-diylbis", false, false, ""),
        ("pentamethylenedi", "pentane-1,5-diyldi", false, false, ""),
        ("hexamethylenebis", "hexane-1,6-diylbis", false, false, ""),
        ("hexamethylenedi", "hexane-1,6-diyldi", false, false, ""),
        ("heptamethylenebis", "heptane-1,7-diylbis", false, false, ""),
        ("heptamethylenedi", "heptane-1,7-diyldi", false, false, ""),
        ("octamethylenebis", "octane-1,8-diylbis", false, false, ""),
        ("octamethylenedi", "octane-1,8-diyldi", false, false, ""),
        ("nonamethylenebis", "nonane-1,9-diylbis", false, false, ""),
        ("nonamethylenedi", "nonane-1,9-diyldi", false, false, ""),
        ("dodecamethylenebis", "dodecane-1,12-diylbis", false, false, ""),
        ("dodecamethylenedi", "dodecane-1,12-diyldi", false, false, ""),
        ("decamethylenebis", "decane-1,10-diylbis", false, false, ""),
        ("decamethylenedi", "decane-1,10-diyldi", false, false, ""),
        // 単独の `2-hydroxytrimethylene`, `oxy(2-hydroxytrimethylene)` も
        ("trimethylene glycol", "propane-1,3-diol", false, false, ""),
        ("tetramethylene glycol", "butane-1,4-diol", false, false, ""),
        ("hexamethylene glycol", "hexane-1,6-diol", false, false, ""),
        ("eicosamethylene", "icosane-1,20-diyl", false, false, "di"),
        ("icosamethylene", "icosane-1,20-diyl", false, false, "di"),
        ("nonadecamethylene", "nonadecane-1,19-diyl", false, false, "di"),
        ("octadecamethylene", "octadecane-1,18-diyl", false, false, "di"),
        ("heptadecamethylene", "heptadecane-1,17-diyl", false, false, "di"),
        ("hexadecamethylene", "hexadecane-1,16-diyl", false, false, "di"),
        ("pentadecamethylene", "pentadecane-1,15-diyl", false, false, "di"),
        ("tetradecamethylene", "tetradecane-1,14-diyl", false, false, "di"),
        ("tridecamethylene", "tridecane-1,13-diyl", false, false, "di"),
        ("dodecamethylene", "dodecane-1,12-diyl", false, false, "di"),
        ("undecamethylene", "undecane-1,11-diyl", false, false, "di"),
        ("decamethylene", "decane-1,10-diyl", false, false, "di"),
        ("nonamethylene", "nonane-1,9-diyl", false, false, "di"),
        ("octamethylene", "octane-1,8-diyl", false, false, "di"),
        ("heptamethylene", "heptane-1,7-diyl", false, false, "di"),
        ("hexamethylene", "hexane-1,6-diyl", false, false, "di"),
        ("pentamethylene", "pentane-1,5-diyl", false, false, "di"),
        ("tetramethylene", "butane-1,4-diyl", false, false, "di"),
        ("trimethylene", "propane-1,3-diyl", false, false, "di"),
        // CAS の三価・二価のつなぎの基
        // `(ethane-1,2-diyldinitrilo)tetraacetic acid`, `(ethylenedinitrilo)tetra…`
        ("diyldinitrilo", "diylbis(azanetriyl)", false, false, ""),
        ("dicarbonyldinitrilo", "dicarbonylbis(azanetriyl)", false, false, ""),
        ("dicarbonyl)dinitrilo", "dicarbonyl)bis(azanetriyl)", false, false, ""),
        ("dicarbonyl]dinitrilo", "dicarbonyl]bis(azanetriyl)", false, false, ""),
        ("dicarbothioyldinitrilo", "dicarbothioylbis(azanetriyl)", false, false, ""),
        ("dicarbothioyl)dinitrilo", "dicarbothioyl)bis(azanetriyl)", false, false, ""),
        ("dicarbothioyl]dinitrilo", "dicarbothioyl]bis(azanetriyl)", false, false, ""),
        ("disulfonyldinitrilo", "disulfonylbis(azanetriyl)", false, false, ""),
        ("disulfonyl)dinitrilo", "disulfonyl)bis(azanetriyl)", false, false, ""),
        ("disulfonyl]dinitrilo", "disulfonyl]bis(azanetriyl)", false, false, ""),
        ("ylenedinitrilo", "ylenebis(azanetriyl)", false, false, ""),
        ("methanediylidenedinitrilo", "methanediylidenebis(azanylylidene)", false, false, ""),
        ("anedioyldinitrilo", "anedioylbis(azanetriyl)", false, false, ""),
        ("anedioyl]dinitrilo}", "anedioyl]bis(azanetriyl)}", false, false, ""),
        ("anedioyl)dinitrilo", "anedioyl)bis(azanetriyl)", false, false, ""),
        ("diyl)dinitrilo", "diyl)bis(azanetriyl)", false, false, ""),
        ("diyl]dinitrilo}", "diyl]bis(azanetriyl)}", false, false, ""),
        ("ylene)dinitrilo", "ylene)bis(azanetriyl)", false, false, ""),
        ("(carbonylnitrilo)", "(carbonylazanetriyl)", false, false, ""),
        ("(sulfonylnitrilo)", "(sulfonylazanetriyl)", false, false, ""),
        ("phenylenesulfonylnitrilo)", "phenylenesulfonylazanetriyl)", false, false, ""),
        ("phenylene]nitrilo}", "phenylene]azanetriyl}", false, false, ""),
        // ペルオキシ二硫酸など (P-67.2.1 は `2-peroxydisulfuric acid`)
        ("2-peroxydisulf", "peroxydisulf", false, false, ""),
        ("2-peroxydicarbon", "peroxydicarbon", false, false, ""),
        ("2-peroxydiphosph", "peroxydiphosph", false, false, ""),
        ("peroxodisulf", "peroxydisulf", false, false, ""),
        ("peroxodicarbon", "peroxydicarbon", false, false, ""),
        ("peroxodiphosph", "peroxydiphosph", false, false, ""),
        ("persulphate", "persulfate", false, false, ""),
        ("peroxymonosulfuric acid", "sulfuroperoxoic acid", false, false, ""),
        ("peroxymonosulfate", "sulfuroperoxoate", false, false, ""),
        // `[ethane-1,2-diylbis(nitrilo)]tetra…`, `[1,4-phenylenebis(methylenenitrilo)]tetra…`
        ("bis(nitrilo)", "bis(azanetriyl)", false, false, ""),
        // `{ethane-1,2-diylbis[nitrilobis(methylene)]}tetrakis(phosphonic acid)`
        ("bis[nitrilobis", "bis[azanetriylbis", false, false, ""),
        ("bis[nitrilodi", "bis[azanetriyldi", false, false, ""),
        ("bis(nitrilodi", "bis(azanetriyldi", false, false, ""),
        ("bis{nitrilobis", "bis{azanetriylbis", false, false, ""),
        ("bis{nitrilodi", "bis{azanetriyldi", false, false, ""),
        ("ylenenitrilo)", "yleneazanetriyl)", false, false, ""),
        ("ylenenitrilo]", "yleneazanetriyl]", false, false, ""),
        ("ylenenitrilo}", "yleneazanetriyl}", false, false, ""),
        ("diylnitrilo)", "diylazanetriyl)", false, false, ""),
        // `[oxy(4-fluoro-2,1-phenylene)nitrilo]di…`
        ("ylene)nitrilo)", "ylene)azanetriyl)", false, false, ""),
        ("ylene)nitrilo]", "ylene)azanetriyl]", false, false, ""),
        ("nitrilotris", "azanetriyltris", false, false, ""),
        ("nitrilotri", "azanetriyltri", false, false, ""),
        ("phosphinidynetris", "phosphanetriyltris", false, false, ""),
        // 乗法の `2,2'-azobis(2-methylpropanenitrile)`, `4,4'-azodibenzoic acid` だけ (azo は単独では読まない)
        ("'-azobis", "'-diazene-1,2-diylbis", false, false, ""),
        ("'-azodi", "'-diazene-1,2-diyldi", false, false, ""),
        ("azobis", "diazene-1,2-diylbis", false, true, ""),
        // CAS の付加塩 `Benzamidine, m-chloro-, mononitrate` (塩基 + HNO3)
        ("mononitrate", "nitric acid", false, true, ""),
        ("diacetyl monoxime", "butane-2,3-dione oxime", false, false, ""),
        ("diacetyl dioxime", "butane-2,3-dione dioxime", false, false, ""),
        ("monoxime", "oxime", false, true, ""),
        // `acetamidoxime`, `benzamidoxime` = amide oxime (N'-hydroxy...imidamide)
        ("amidoxime", "amide oxime", false, false, ""),
        ("monooxime", "oxime", false, true, ""),
        // CAS `2,2'-(phenylphosphinylidene)bis-` = P(=O) で 2 つをつなぐ
        ("phosphinylidene)bis", "phosphoryl)bis", false, false, ""),
        ("phosphinylidenebis", "phosphorylbis", false, false, ""),
        ("phosphinylidene)di", "phosphoryl)di", false, false, ""),
        ("phosphinidene)bis", "phosphanediyl)bis", false, false, ""),
        ("phosphinidenebis", "phosphanediylbis", false, false, ""),
        ("phosphinidene)di", "phosphanediyl)di", false, false, ""),
        ("methylidynetris", "methanetriyltris", false, false, ""),
        ("silylidynetris", "silanetriyltris", false, false, ""),
        ("(2-butynylene)", "(but-2-yne-1,4-diyl)", false, false, ""),
        ("(2-butenylene)", "(but-2-ene-1,4-diyl)", false, false, ""),
        ("2-butynylene", "but-2-yne-1,4-diyl", false, false, ""),
        ("2-butenylene", "but-2-ene-1,4-diyl", false, false, ""),
        ("oxydimethylene", "oxybis(methylene)", false, false, ""),
        ("oxydiethylene", "oxybis(ethylene)", false, false, ""),
        ("thiodimethylene", "thiobis(methylene)", false, false, ""),
        ("thiodiethylene", "thiobis(ethylene)", false, false, ""),
        ("iminodimethylene", "iminobis(methylene)", false, false, ""),
        ("iminodiethylene", "iminobis(ethylene)", false, false, ""),
        // `1,1'-bi(cyclohexyl)` → 1,1'-bi(cyclohexane)
        ("bi(cyclopropyl)", "bi(cyclopropane)", false, false, ""),
        ("bi(cyclobutyl)", "bi(cyclobutane)", false, false, ""),
        ("bi(cyclopentyl)", "bi(cyclopentane)", false, false, ""),
        ("bi(cyclohexyl)", "bi(cyclohexane)", false, false, ""),
        ("bi(cycloheptyl)", "bi(cycloheptane)", false, false, ""),
        ("bi(cyclooctyl)", "bi(cyclooctane)", false, false, ""),
        // PubChem の `1,1-dioxo-1lambda-thiolan-3-yl` (λ の数字が抜けている): スルホンの λ6
        ("1lambda-thi", "1lambda6-thi", false, false, ""),
        // PubChem の `...;molecular hydrogen` = H2
        ("molecular hydrogen", "dihydrogen", false, true, ""),
        ("trifluoroacetic acid salt", "trifluoroacetate", false, true, ""),
        ("hydrochloride salt", "hydrochloride", false, true, ""),
        // `2-furoic acid`, `2-thenoyl`: 慣用の酸を CAS の carboxylic 形に開く
        ("furoic acid", "furancarboxylic acid", false, false, ""),
        ("furoic anhydride", "furancarboxylic anhydride", false, false, ""),
        ("furoate", "furancarboxylate", false, false, ""),
        ("furoyl", "furancarbonyl", false, false, ""),
        ("thenoic acid", "thiophenecarboxylic acid", false, false, ""),
        ("thenoate", "thiophenecarboxylate", false, false, ""),
        ("thenoyl", "thiophenecarbonyl", false, false, ""),
        // リンの酸の酸塩化物 (CAS): `ethylphosphonic dichloride`, `diethylphosphinic chloride`
        ("phosphinic chloride", "phosphinoyl chloride", false, false, ""),
        ("phosphinothioic chloride", "phosphinothioyl chloride", false, false, ""),
        ("phosphinothioic bromide", "phosphinothioyl bromide", false, false, ""),
        ("phosphinoselenoic chloride", "phosphinoselenoyl chloride", false, false, ""),
        ("phosphonic dichloride", "phosphoryl dichloride", false, false, ""),
        ("phosphonic difluoride", "phosphoryl difluoride", false, false, ""),
        ("phosphonic dibromide", "phosphoryl dibromide", false, false, ""),
        ("phosphonic diiodide", "phosphoryl diiodide", false, false, ""),
        ("phosphinic fluoride", "phosphinoyl fluoride", false, false, ""),
        ("phosphinic bromide", "phosphinoyl bromide", false, false, ""),
        ("phosphinic iodide", "phosphinoyl iodide", false, false, ""),
        ("phosphonothioic difluoride", "phosphorothioyl difluoride", false, false, ""),
        ("benzenecarbonothioyl", "benzenecarbothioyl", false, false, ""),
        ("phosphonothioic dichloride", "phosphorothioyl dichloride", false, false, ""),
        ("carbamimidic chloride", "carbamimidoyl chloride", false, false, ""),
        // 硫化カルボニル O=C=S
        ("carbonyl sulfide", "oxomethanethione", false, true, ""),
        ("carbonyl diisocyanate", "diisocyanatomethanone", false, true, ""),
        ("carbonyl diisothiocyanate", "diisothiocyanatomethanone", false, true, ""),
        // CAS の `phosphinyl` は H2P(=O)- (phosphinoyl)。PH2- は phosphanyl/phosphino
        ("phosphinyl", "phosphinoyl", false, false, "idene"),
        // `toluene-4-sulfonyl` (トルエンの番号でメチルが 1): 置換基のない toluene だけ (語頭)
        ("toluene-4-sulfon", "4-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-3-sulfon", "3-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-2-sulfon", "2-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-4-sulfin", "4-methylbenzene-1-sulfin", false, true, ""),
        // `1-naphthoic acid`, `2-naphthamide`: CAS の naphthalenecarboxylic 形に開く
        // `1,8-naphthalic anhydride` は環状。PubChem: `4-aminonaphthalic anhydride` は 4-amino-1-naphthoic 酸の (非環状の) 無水物
        ("1,8-naphthalic", "naphthalene-1,8-dicarboxylic", false, true, ""),
        ("naphthalic", "naphthalene-1-carboxylic", false, false, ""),
        ("isovanillic", "3-hydroxy-4-methoxybenzoic", false, false, ""),
        ("vanillic", "4-hydroxy-3-methoxybenzoic", false, false, ""),
        ("isovanillate", "3-hydroxy-4-methoxybenzoate", false, false, ""),
        ("vanillate", "4-hydroxy-3-methoxybenzoate", false, false, ""),
        ("o-vanillin", "2-hydroxy-3-methoxybenzaldehyde", false, true, ""),
        ("isovanillin", "3-hydroxy-4-methoxybenzaldehyde", false, false, ""),
        ("vanillin", "4-hydroxy-3-methoxybenzaldehyde", false, false, ""),
        ("naphthoic", "naphthalenecarboxylic", false, false, ""),
        ("naphthoate", "naphthalenecarboxylate", false, false, ""),
        ("naphthoyl", "naphthalenecarbonyl", false, false, ""),
        ("naphthamido", "naphthalenecarbonylamino", false, false, ""),
        ("naphthamide", "naphthalenecarboxamide", false, false, ""),
        ("naphthamidine", "naphthalenecarboximidamide", false, false, ""),
        ("naphthonitrile", "naphthalenecarbonitrile", false, false, ""),
        ("naphthaldehyde", "naphthalenecarbaldehyde", false, false, ""),
        // 保持名 (置換接頭語が付くもの)
        ("naphthoquinone", "1,4-naphthoquinone", false, false, ""),
        ("9,10-anthraquinone", "anthracene-9,10-dione", false, false, ""),
        ("anthraquinone", "anthracene-9,10-dione", false, false, ""),
        ("[1,4]naphthoquinone", "naphthalene-1,4-dione", false, false, ""),
        ("(1,4)naphthoquinone", "naphthalene-1,4-dione", false, false, ""),
        ("[1,2]naphthoquinone", "naphthalene-1,2-dione", false, false, ""),
        ("(1,2)naphthoquinone", "naphthalene-1,2-dione", false, false, ""),
        ("1,4-naphthoquinone", "naphthalene-1,4-dione", false, false, ""),
        ("1,2-naphthoquinone", "naphthalene-1,2-dione", false, false, ""),
        ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("p-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("[1,2]benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("[1,4]benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("1,2-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("o-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("uracil", "pyrimidine-2,4(1H,3H)-dione", false, false, ""),
        ("thymine", "5-methylpyrimidine-2,4(1H,3H)-dione", false, false, ""),
        ("cytosine", "4-aminopyrimidin-2(1H)-one", false, false, ""),
        ("furfural", "furan-2-carbaldehyde", false, false, ""),
        ("naphthalimide", "1H-benzo[de]isoquinoline-1,3(2H)-dione", false, false, ""),
        ("caprolactam", "azepan-2-one", false, false, ""),
        ("naphthalimido", "(1,3-dioxobenzo[de]isoquinolin-2-yl)", false, false, ""),
        ("phthalimido", "(1,3-dioxoisoindol-2-yl)", false, false, ""),
        ("phthalimide", "isoindole-1,3-dione", false, false, ""),
        // `5-bromoisatin`, `1-benzylisatin`, `isatin 3-hydrazone` (`isatinic acid` は別)
        ("isatine", "1H-indole-2,3-dione", false, false, ""),
        ("isatin", "1H-indole-2,3-dione", false, false, "ic"),
        ("mesitylene", "1,3,5-trimethylbenzene", false, true, ""),
        ("cresol", "methylphenol", false, false, ""),
        ("aldoxime", "aldehyde oxime", false, false, ""),
        ("benzooxazol", "benzoxazol", false, false, ""),
        ("ylazo)", "yldiazenyl)", false, false, ""),
        ("ylazo]", "yldiazenyl]", false, false, ""),
        ("ylazo-", "yldiazenyl-", false, false, ""),
    (")azo)", ")diazenyl)", false, false, ""),
    ("carbamic chloride", "carbamoyl chloride", false, false, ""),
    ("allene", "propadiene", true, false, ""),
    ("thiophenoxide", "benzenethiolate", false, false, ""),
    ("tert.-", "tert-", false, false, ""),
    ("sec.-", "sec-", false, false, ""),
    ("tert.", "tert-", false, false, ""),
    ("ditosylate", "bis(4-methylbenzenesulfonate)", false, false, ""),
    ("monohydriodide", "hydroiodide", false, false, ""),
    ("hydriodide", "hydroiodide", false, false, ""),
    ("tertbutyl", "tert-butyl", false, false, ""),
    ("p-tosylate", "4-methylbenzenesulfonate", false, false, ""),
    ("p-tosyl", "tosyl", false, false, ""),
    ("tosylate", "4-methylbenzenesulfonate", false, false, ""),
    ("triflate", "trifluoromethanesulfonate", false, false, ""),
    ("bisulfate", "hydrogen sulfate", false, false, ""),
    ("valproate", "2-propylpentanoate", false, false, ""),
    // 慣用名の陰イオン (塩の語) など
    ("maleate", "(2Z)-but-2-enedioate", false, true, ""),
    ("fumarate", "(2E)-but-2-enedioate", false, true, ""),
    ("caffeate", "(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoate", false, true, ""),
    ("ferulate", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoate", false, true, ""),
    ("citrate", "2-hydroxypropane-1,2,3-tricarboxylate", false, true, ""),
    ("stearate", "octadecanoate", false, true, ""),
    ("palmitate", "hexadecanoate", false, true, ""),
    ("laurate", "dodecanoate", false, true, ""),
    ("myristate", "tetradecanoate", false, true, ""),
        // 脂肪酸の慣用名 (酸・塩/エステル・アシル基・無水物)
        ("gamma-linolenic acid", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoic acid", false, false, ""),
        ("gamma-linolenic anhydride", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoic anhydride", false, false, ""),
        ("gamma-linolenate", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoate", false, false, ""),
        // LIPID MAPS 風の略記 (`homo-g-linolenoyl` = dihomo-γ-linolenoyl, `meadoyl` = mead acid,
        // `vaccenoyl` = cis-vaccenoyl, `myristoleoyl`)。長いものを先に
        ("dihomo-gamma-linolenoyl", "((8Z,11Z,14Z)-icosa-8,11,14-trienoyl)", false, false, ""),
        ("homo-gamma-linolenoyl", "((8Z,11Z,14Z)-icosa-8,11,14-trienoyl)", false, false, ""),
        ("homo-g-linolenoyl", "((8Z,11Z,14Z)-icosa-8,11,14-trienoyl)", false, false, ""),
        ("g-linolenoyl", "((6Z,9Z,12Z)-octadeca-6,9,12-trienoyl)", false, false, ""),
        ("meadoyl", "((5Z,8Z,11Z)-icosa-5,8,11-trienoyl)", false, false, ""),
        ("vaccenoyl", "((11Z)-octadec-11-enoyl)", false, false, ""),
        ("myristoleoyl", "((9Z)-tetradec-9-enoyl)", false, false, ""),
        ("myristoleic acid", "(9Z)-tetradec-9-enoic acid", false, false, ""),
        ("myristoleate", "(9Z)-tetradec-9-enoate", false, false, ""),
        ("cis-vaccenic acid", "(11Z)-octadec-11-enoic acid", false, false, ""),
        ("trans-vaccenic acid", "(11E)-octadec-11-enoic acid", false, false, ""),
        ("vaccenic acid", "(11E)-octadec-11-enoic acid", false, false, ""),
        ("gamma-linolenoyl", "((6Z,9Z,12Z)-octadeca-6,9,12-trienoyl)", false, false, ""),
        ("alpha-linolenic acid", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", false, false, ""),
        ("alpha-linolenic anhydride", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic anhydride", false, false, ""),
        ("alpha-linolenate", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoate", false, false, ""),
        ("alpha-linolenoyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trienoyl)", false, false, ""),
        ("linolenic acid", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", false, false, ""),
        ("linolenic anhydride", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic anhydride", false, false, ""),
        ("linolenate", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoate", false, false, ""),
        ("linolenoyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trienoyl)", false, false, ""),
        ("linoleic acid", "(9Z,12Z)-octadeca-9,12-dienoic acid", false, false, ""),
        ("linoleic anhydride", "(9Z,12Z)-octadeca-9,12-dienoic anhydride", false, false, ""),
        ("linoleate", "(9Z,12Z)-octadeca-9,12-dienoate", false, false, ""),
        ("linoleoyl", "((9Z,12Z)-octadeca-9,12-dienoyl)", false, false, ""),
        ("arachidonic acid", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoic acid", false, false, ""),
        ("arachidonic anhydride", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoic anhydride", false, false, ""),
        ("arachidonate", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoate", false, false, ""),
        ("arachidonoyl", "((5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoyl)", false, false, ""),
        ("erucic acid", "(13Z)-docos-13-enoic acid", false, false, ""),
        ("erucic anhydride", "(13Z)-docos-13-enoic anhydride", false, false, ""),
        ("erucate", "(13Z)-docos-13-enoate", false, false, ""),
        ("erucoyl", "((13Z)-docos-13-enoyl)", false, false, ""),
        ("elaidic acid", "(9E)-octadec-9-enoic acid", false, false, ""),
        ("elaidic anhydride", "(9E)-octadec-9-enoic anhydride", false, false, ""),
        ("elaidate", "(9E)-octadec-9-enoate", false, false, ""),
        ("elaidoyl", "((9E)-octadec-9-enoyl)", false, false, ""),
        ("palmitoleic acid", "(9Z)-hexadec-9-enoic acid", false, false, ""),
        ("palmitoleic anhydride", "(9Z)-hexadec-9-enoic anhydride", false, false, ""),
        ("palmitoleate", "(9Z)-hexadec-9-enoate", false, false, ""),
        ("palmitoleoyl", "((9Z)-hexadec-9-enoyl)", false, false, ""),
        ("nervonic acid", "(15Z)-tetracos-15-enoic acid", false, false, ""),
        ("nervonic anhydride", "(15Z)-tetracos-15-enoic anhydride", false, false, ""),
        ("nervonate", "(15Z)-tetracos-15-enoate", false, false, ""),
        ("nervonoyl", "((15Z)-tetracos-15-enoyl)", false, false, ""),
        ("ricinoleic acid", "(9Z,12R)-12-hydroxyoctadec-9-enoic acid", false, false, ""),
        ("ricinoleic anhydride", "(9Z,12R)-12-hydroxyoctadec-9-enoic anhydride", false, false, ""),
        ("ricinoleate", "(9Z,12R)-12-hydroxyoctadec-9-enoate", false, false, ""),
        ("ricinoleoyl", "((9Z,12R)-12-hydroxyoctadec-9-enoyl)", false, false, ""),
        ("margaric acid", "heptadecanoic acid", false, false, ""),
        ("margaric anhydride", "heptadecanoic anhydride", false, false, ""),
        ("margarate", "heptadecanoate", false, false, ""),
        ("margaroyl", "(heptadecanoyl)", false, false, ""),
        ("capric acid", "decanoic acid", false, false, ""),
        ("capric anhydride", "decanoic anhydride", false, false, ""),
        ("caprylic acid", "octanoic acid", false, false, ""),
        ("caprylic anhydride", "octanoic anhydride", false, false, ""),
        ("caproic acid", "hexanoic acid", false, false, ""),
        ("caproic anhydride", "hexanoic anhydride", false, false, ""),
        ("caprate", "decanoate", false, false, ""),
        ("caprylate", "octanoate", false, false, ""),
        ("caproate", "hexanoate", false, false, ""),
        ("erucyl", "((13Z)-docos-13-en-1-yl)", false, false, ""),
        ("erucamide", "(13Z)-docos-13-enamide", false, false, ""),
        ("glyoxylic acid", "oxoacetic acid", false, false, ""),
        ("glyoxylate", "oxoacetate", false, false, ""),
        ("glyoxal", "ethanedial", false, true, "i"),
        ("oleate", "(9Z)-octadec-9-enoate", false, true, ""),
    ("mesylate", "methanesulfonate", false, true, ""),
    ("besylate", "benzenesulfonate", false, true, ""),
    ("para-toluenesulfon", "4-methylbenzenesulfon", false, false, ""),
    ("p-toluenesulfon", "4-methylbenzenesulfon", false, false, ""),
    // `5-Chloro-o-toluenesulfonamide`, `4-Chloro-m-toluenesulfonamide` (CAS): 番号はトルエンのもの (メチルが 1)
    ("ortho-toluenesulfon", "toluene-2-sulfon", false, false, ""),
    ("meta-toluenesulfon", "toluene-3-sulfon", false, false, ""),
    ("o-toluenesulfon", "toluene-2-sulfon", false, false, ""),
    ("m-toluenesulfon", "toluene-3-sulfon", false, false, ""),
    ("aminoiminomethyl", "carbamimidoyl", false, false, ""),
    ("1,2-xylene", "1,2-dimethylbenzene", false, true, ""),
    ("1,3-xylene", "1,3-dimethylbenzene", false, true, ""),
    ("1,4-xylene", "1,4-dimethylbenzene", false, true, ""),
    ("1,4-benzodioxan-", "2,3-dihydro-1,4-benzodioxin-", false, false, ""),
    ("valproic acid", "2-propylpentanoic acid", false, false, ""),
    ("tfa salt", "trifluoroacetate", false, false, ""),
    // PubChem の電荷を書いた元素名の陰イオン `bis(oxygen(2-))`, `sulfur(2-)`
    ("bis(oxygen(2-))", "dioxide", false, true, ""),
    ("tris(oxygen(2-))", "trioxide", false, true, ""),
    ("tetrakis(oxygen(2-))", "tetraoxide", false, true, ""),
    ("oxygen(2-)", "oxide", false, true, ""),
    ("sulfur(2-)", "sulfide", false, true, ""),
    ("fluorine(1-)", "fluoride", false, true, ""),
    ("chlorine(1-)", "chloride", false, true, ""),
    ("bromine(1-)", "bromide", false, true, ""),
    ("iodine(1-)", "iodide", false, true, ""),
    ("[1,1-biphenyl]", "[1,1'-biphenyl]", false, false, ""),
    ("(1,1-biphenyl)", "(1,1'-biphenyl)", false, false, ""),
    ("thiophenolate", "benzenethiolate", false, false, ""),
    (")azo]", ")diazenyl]", false, false, ""),
    ("]azo]", "]diazenyl]", false, false, ""),
    ("]azo)", "]diazenyl)", false, false, ""),
    ("]azo}", "]diazenyl}", false, false, ""),
    (")azo}", ")diazenyl}", false, false, ""),
        ("cyclotriphosphazene", "1,3,5,2lambda5,4lambda5,6lambda5-triazatriphosphinine", false, true, ""),
        ("cyclotriphosphazene", "-1,3,5,2lambda5,4lambda5,6lambda5-triazatriphosphinine", true, false, ""),
        ("cyclotetraphosphazene", "1,3,5,7,2lambda5,4lambda5,6lambda5,8lambda5-tetrazatetraphosphocine", false, true, ""),
        ("cyclotetraphosphazene", "-1,3,5,7,2lambda5,4lambda5,6lambda5,8lambda5-tetrazatetraphosphocine", true, false, ""),
        ("benzofurazan", "2,1,3-benzoxadiazole", false, true, ""),
        // `4-nitrobenzofurazan`
        ("benzofurazan", "-2,1,3-benzoxadiazole", true, false, ""),
        // `N-(4-phenyl-3-furazanyl)`
        ("3-furazanyl", "1,2,5-oxadiazol-3-yl", false, false, ""),
        ("4-furazanyl", "1,2,5-oxadiazol-4-yl", false, false, ""),
        ("furazanyl", "1,2,5-oxadiazolyl", false, false, ""),
        // CAS 旧名の略記・綴り
        ("carbamyl", "carbamoyl", false, false, ""),
        ("oicacid", "oic acid", false, false, ""),
        // ChemDiv 風: `2-(phenylazamethylene)` = 2-(phenylimino) (=N-R)、`(...ylidene)azamethyl` = (...ylidene)amino
        ("azamethylene", "imino", true, false, ""),
        ("ylidene]azamethyl", "ylidene]amino", true, false, ""),
        ("ylidene)azamethyl", "ylidene)amino", true, false, ""),
        ("ylidene}azamethyl", "ylidene}amino", true, false, ""),
        // ChemDiv 風の縮合名 `2H-benzo[3,4-d]1,3-dioxolen-5-yl` = 2H-1,3-benzodioxol-5-yl, `2-oxobenzo[d]azolin-3-ylidene` = 2-oxoindolin-3-ylidene
        ("benzo[3,4-d]1,3-dioxolen", "1,3-benzodioxol", false, false, ""),
        ("benzo[3,4-d]1,3-dioxolan", "1,3-benzodioxol", false, false, ""),
        ("benzo[d]1,3-dioxolen", "1,3-benzodioxol", false, false, ""),
        ("benzo[d]1,3-dioxolan", "1,3-benzodioxol", false, false, ""),
        // `1,3-dioxobenzo[c]azolin-2-yl` (phthalimido), `benzo[c]azolidine-1,3-dione`, `2-oxobenzo[d]azolidin-3-ylidene`
        ("1H-benzo[d]azolidin", "indolin", false, false, ""),
        ("1H-benzo[d]azolin", "indolin", false, false, ""),
        ("benzo[d]azolidin", "indolin", false, false, ""),
        ("benzo[d]azolin", "indolin", false, false, ""),
        ("benzo[c]azolidin", "isoindolin", false, false, ""),
        ("benzo[c]azolin", "isoindolin", false, false, ""),
        // CAS/慣用のピリリウム陽イオン: `1-Benzopyrylium, 2-phenyl-` (= chromenylium, O+ が 1 位)
        // (`flavylium` は B 環の 1'-6' を持つ lexicon の母体),
        // `xanthylium` (9 位の炭素陽イオン = 10 位の oxonium の共鳴形)
        ("1-benzopyrylium", "chromenylium", false, false, ""),
        ("2-benzopyrylium", "isochromenylium", false, false, ""),
        ("benzopyrylium", "chromenylium", false, false, ""),
        ("xanthylium", "xanthen-10-ium", false, false, ""),
        // コリンのエステル: `succinylcholine` はコリン 2 つ (suxamethonium)、`phosphocholine` は O-ホスホノ
        ("succinylcholine", "succinyldicholine", false, true, ""),
        ("succinylbischoline", "succinyldicholine", false, true, ""),
        ("phosphorylcholine", "phosphonocholine", false, true, ""),
        ("phosphocholine", "phosphonocholine", false, true, ""),
        // ペプチドの `L-alpha-aspartyl` = `L-aspartyl` (OPSIN と同じ)
        ("alpha-aspartyl", "aspartyl", false, false, ""),
        ("alpha-glutamyl", "glutamyl", false, false, ""),
        ("α-aspartyl", "aspartyl", false, false, ""),
        ("α-glutamyl", "glutamyl", false, false, ""),
        // CAS の古い丸括弧 `(1)benzothieno(2,3-d)pyrimidine`
        ("(1)benzo", "[1]benzo", true, false, ""),
        ("(2)benzo", "[2]benzo", true, false, ""),
        // PubChem の `2-(benzothiazol-2-ylamino)-2-azavinyl` (-CH=N-), `1-azavinyl` (-N=CH-)
        ("2-azavinyl", "azavinyl", true, false, ""),
        ("1-azavinyl", "azavinyl1", true, false, ""),
        // `3-thioisocyanato-5-(trifluoromethyl)phenoxy` (PubChem, OPSIN): isothiocyanato (-N=C=S)
        ("thioisocyanato", "isothiocyanato", true, false, ""),
        ("pyrimid-2-yl", "pyrimidin-2-yl", false, false, ""),
        ("pyrimid-4-yl", "pyrimidin-4-yl", false, false, ""),
        ("pyrimid-5-yl", "pyrimidin-5-yl", false, false, ""),
        ("1yl", "1-yl", true, false, ""),
        ("2yl", "2-yl", true, false, ""),
        ("3yl", "3-yl", true, false, ""),
        ("4yl", "4-yl", true, false, ""),
        ("5yl", "5-yl", true, false, ""),
        // 業者の書き方 `tert-butyl-dimethyl-silanyloxy`, `biphenyl-4'-oxy`
        ("tert-butyl-dimethyl-silanyl", "(tert-butyldimethylsilyl)", false, false, ""),
        // `tert-butyl-dimethylsilanyloxy`, `t-butyl-dimethylsilyl`: ハイフンで切れた TBS (`-silane` の母体は別)
        ("tert-butyl-dimethylsilanyl", "(tert-butyldimethylsilyl)", false, false, ""),
        ("tert-butyl-dimethylsilyl", "(tert-butyldimethylsilyl)", false, false, ""),
        ("t-butyl-dimethylsilyl", "(tert-butyldimethylsilyl)", false, false, ""),
        ("t-butyl-dimethylsilanyl", "(tert-butyldimethylsilyl)", false, false, ""),
        ("tert-butyl-diphenyl-silanyl", "(tert-butyldiphenylsilyl)", false, false, ""),
        ("triisopropyl-silanyl", "(triisopropylsilyl)", false, false, ""),
        ("trimethyl-silanyl", "(trimethylsilyl)", false, false, ""),
        ("biphenyl-4'-oxy", "biphenyl-4'-yloxy", false, false, ""),
        ("biphenyl-4-oxy", "biphenyl-4-yloxy", false, false, ""),
        ("biphenyl-3-oxy", "biphenyl-3-yloxy", false, false, ""),
        ("biphenyl-2-oxy", "biphenyl-2-yloxy", false, false, ""),
        ("-deutero", "-deuterio", false, false, ""),
        ("morpholyl", "morpholinyl", false, false, ""),
        ("methylsulfonamide", "methanesulfonamide", false, false, ""),
        ("acetamidine", "ethanimidamide", false, false, ""),
        ("acetamino", "acetamido", false, false, ""),
        ("arachidic acid", "icosanoic acid", false, false, ""),
        ("methoxylphenyl", "methoxyphenyl", false, false, ""),
        // `a-methylbenzyl`, `Phenethylamine, a-(bromomethyl)-`: 語頭の a- は alpha
        ("a,a,a-", "alpha,alpha,alpha-", false, true, ""),
        ("a,a-", "alpha,alpha-", false, true, ""),
        ("a-", "alpha-", false, true, ""),
        // `N-methylphosphoric triamide`: 接頭語の付いた 2 語の母体は 1 語に
        ("thiophosphoric triamide", "phosphorothioic-triamide", false, false, ""),
        ("phosphoric triamide", "phosphoramide", true, false, ""),
        ("phosphonic diamide", "phosphonic-diamide", false, false, ""),
        ("phosphonothioic diamide", "phosphonothioic-diamide", false, false, ""),
        ("phosphonamidic fluoride", "phosphonamidic-fluoride", false, false, ""),
        ("phosphonamidothioic fluoride", "phosphonamidothioic-fluoride", false, false, ""),
        ("phosphonamidic chloride", "phosphonamidic-chloride", false, false, ""),
        ("phosphonamidothioic chloride", "phosphonamidothioic-chloride", false, false, ""),
        ("phosphonamidic bromide", "phosphonamidic-bromide", false, false, ""),
        ("phosphonamidothioic bromide", "phosphonamidothioic-bromide", false, false, ""),
        ("phosphonothioic dibromide", "phosphorothioyl dibromide", false, false, ""),
        ("thiocarbamic thioanhydride", "carbamothioic thioanhydride", false, false, ""),
        ("phosphinothioic amide", "phosphinothioic-amide", false, false, ""),
        ("phosphorous triamide", "phosphorous-triamide", false, false, ""),
        ("-2-imidodisulfuric diamide", "bridged-imidodisulfuric-diamide", false, false, ""),
        ("2-imidodisulfuric diamide", "bridged-imidodisulfuric-diamide", false, false, ""),
        ("disulfuric diamide", "disulfuric-diamide", false, false, ""),
        ("sulfuric diamide", "sulfuric-diamide", false, false, ""),
        ("-2-imidodisulfuric difluoride", "bridged-imidodisulfuric-difluoride", false, false, ""),
        ("-2-imidodisulfuric dichloride", "bridged-imidodisulfuric-dichloride", false, false, ""),
        ("-2-imidodicarbonic difluoride", "bridged-imidodicarbonic-difluoride", false, false, ""),
        ("-2-imidodicarbonic dichloride", "bridged-imidodicarbonic-dichloride", false, false, ""),
        ("-2-imidodisulfuric dibromide", "bridged-imidodisulfuric-dibromide", false, false, ""),
        ("-2-imidodicarbonic dibromide", "bridged-imidodicarbonic-dibromide", false, false, ""),
        ("2-imidodisulfuric difluoride", "bridged-imidodisulfuric-difluoride", false, false, ""),
        ("2-imidodisulfuric dichloride", "bridged-imidodisulfuric-dichloride", false, false, ""),
        ("2-imidodicarbonic difluoride", "bridged-imidodicarbonic-difluoride", false, false, ""),
        ("2-imidodicarbonic dichloride", "bridged-imidodicarbonic-dichloride", false, false, ""),
        ("2-imidodisulfuric dibromide", "bridged-imidodisulfuric-dibromide", false, false, ""),
        ("2-imidodicarbonic dibromide", "bridged-imidodicarbonic-dibromide", false, false, ""),
        ("-2-imidodisulfuric acid", "bridged-imidodisulfuric-acid", false, false, ""),
        ("2-imidodisulfuric acid", "bridged-imidodisulfuric-acid", false, false, ""),
        ("disulfuric difluoride", "disulfuric-difluoride", false, false, ""),
        ("disulfuric dichloride", "disulfuric-dichloride", false, false, ""),
        ("dicarbonic difluoride", "dicarbonic-difluoride", false, false, ""),
        ("dicarbonic dichloride", "dicarbonic-dichloride", false, false, ""),
        ("disulfuric dibromide", "disulfuric-dibromide", false, false, ""),
        ("dicarbonic dibromide", "dicarbonic-dibromide", false, false, ""),
        ("-2-imidodiphosphoric tetrafluoride", "bridged-imidodiphosphoric-tetrafluoride", false, false, ""),
        ("-2-imidodiphosphoric tetrachloride", "bridged-imidodiphosphoric-tetrachloride", false, false, ""),
        ("2-imidodiphosphoric tetrafluoride", "bridged-imidodiphosphoric-tetrafluoride", false, false, ""),
        ("2-imidodiphosphoric tetrachloride", "bridged-imidodiphosphoric-tetrachloride", false, false, ""),
        ("-2-imidodiphosphoric tetrabromide", "bridged-imidodiphosphoric-tetrabromide", false, false, ""),
        ("-2-thiodiphosphoric tetrafluoride", "bridged-thiodiphosphoric-tetrafluoride", false, false, ""),
        ("-2-thiodiphosphoric tetrachloride", "bridged-thiodiphosphoric-tetrachloride", false, false, ""),
        ("2-imidodiphosphoric tetrabromide", "bridged-imidodiphosphoric-tetrabromide", false, false, ""),
        ("2-thiodiphosphoric tetrafluoride", "bridged-thiodiphosphoric-tetrafluoride", false, false, ""),
        ("2-thiodiphosphoric tetrachloride", "bridged-thiodiphosphoric-tetrachloride", false, false, ""),
        ("-2-thiodiphosphoric tetrabromide", "bridged-thiodiphosphoric-tetrabromide", false, false, ""),
        ("-2-imidodiphosphoric tetraamide", "bridged-imidodiphosphoric-tetraamide", false, false, ""),
        ("2-thiodiphosphoric tetrabromide", "bridged-thiodiphosphoric-tetrabromide", false, false, ""),
        ("-2,4-diimidotriphosphoric acid", "bridged-diimidotriphosphoric-acid", false, false, ""),
        ("2-imidodiphosphoric tetraamide", "bridged-imidodiphosphoric-tetraamide", false, false, ""),
        ("-2-thiodiphosphoric tetraamide", "bridged-thiodiphosphoric-tetraamide", false, false, ""),
        ("2,4-diimidotriphosphoric acid", "bridged-diimidotriphosphoric-acid", false, false, ""),
        ("-2,4-dithiotriphosphoric acid", "bridged-dithiotriphosphoric-acid", false, false, ""),
        ("2-thiodiphosphoric tetraamide", "bridged-thiodiphosphoric-tetraamide", false, false, ""),
        ("2,4-dithiotriphosphoric acid", "bridged-dithiotriphosphoric-acid", false, false, ""),
        ("-2-imidotriphosphoric acid", "bridged-imidotriphosphoric-acid", false, false, ""),
        ("diphosphoric tetrafluoride", "diphosphoric-tetrafluoride", false, false, ""),
        ("diphosphoric tetrachloride", "diphosphoric-tetrachloride", false, false, ""),
        ("-2-imidodiphosphoric acid", "bridged-imidodiphosphoric-acid", false, false, ""),
        ("2-imidotriphosphoric acid", "bridged-imidotriphosphoric-acid", false, false, ""),
        ("-2-thiotriphosphoric acid", "bridged-thiotriphosphoric-acid", false, false, ""),
        ("diphosphoric tetrabromide", "diphosphoric-tetrabromide", false, false, ""),
        ("2-imidodiphosphoric acid", "bridged-imidodiphosphoric-acid", false, false, ""),
        ("-2-thiodiphosphoric acid", "bridged-thiodiphosphoric-acid", false, false, ""),
        ("2-thiotriphosphoric acid", "bridged-thiotriphosphoric-acid", false, false, ""),
        ("2-thiodiphosphoric acid", "bridged-thiodiphosphoric-acid", false, false, ""),
        ("diphosphoric tetraamide", "diphosphoric-tetraamide", false, false, ""),
        ("-2-imidodicarbonic diamide", "imidodicarbonic-diamide", false, false, ""),
        ("2-imidodicarbonic diamide", "imidodicarbonic-diamide", false, false, ""),
        ("2-dithioperoxy-1,3-dithiodicarbonate", "xb-dithioperoxy-ac-dithiodicarbonate", false, false, ""),
        ("-2-dithioperoxy-1,3-dithiodicarbonic diamide", "xb-dithioperoxy-ac-dithiodicarbonic-diamide", false, false, ""),
        ("2-dithioperoxy-1,3-dithiodicarbonic diamide", "xb-dithioperoxy-ac-dithiodicarbonic-diamide", false, false, ""),
        ("-2-dithioperoxy-1-thiodicarbonic diamide", "xb-dithioperoxy-a-thiodicarbonic-diamide", false, false, ""),
        ("2-dithioperoxy-1-thiodicarbonic diamide", "xb-dithioperoxy-a-thiodicarbonic-diamide", false, false, ""),
        ("-2-imido-1,3-dithiodicarbonic diamide", "ximido-ac-dithiodicarbonic-diamide", false, false, ""),
        ("2-imido-1,3-dithiodicarbonic diamide", "ximido-ac-dithiodicarbonic-diamide", false, false, ""),
        ("-2-imido-1-thiodicarbonic diamide", "ximido-a-thiodicarbonic-diamide", false, false, ""),
        ("-2-dithioperoxydicarbonic diamide", "xb-dithioperoxydicarbonic-diamide", false, false, ""),
        ("-1,2,3-trithiodicarbonic diamide", "xabc-trithiodicarbonic-diamide", false, false, ""),
        ("2-imido-1-thiodicarbonic diamide", "ximido-a-thiodicarbonic-diamide", false, false, ""),
        ("2-dithioperoxydicarbonic diamide", "xb-dithioperoxydicarbonic-diamide", false, false, ""),
        ("1,2,3-trithiodicarbonic diamide", "xabc-trithiodicarbonic-diamide", false, false, ""),
        ("-1,3-dithiodicarbonic diamide", "xac-dithiodicarbonic-diamide", false, false, ""),
        ("-1,2-dithiodicarbonic diamide", "xab-dithiodicarbonic-diamide", false, false, ""),
        ("1,3-dithiodicarbonic diamide", "xac-dithiodicarbonic-diamide", false, false, ""),
        ("1,2-dithiodicarbonic diamide", "xab-dithiodicarbonic-diamide", false, false, ""),
        ("-1-thiodicarbonic diamide", "xa-thiodicarbonic-diamide", false, false, ""),
        ("-2-thiodicarbonic diamide", "xb-thiodicarbonic-diamide", false, false, ""),
        ("1-thiodicarbonic diamide", "xa-thiodicarbonic-diamide", false, false, ""),
        ("2-thiodicarbonic diamide", "xb-thiodicarbonic-diamide", false, false, ""),
        ("-2-imidodicarbonic acid", "imidodicarbonic acid", false, false, ""),
        ("-2-thiodicarbonic acid", "bridged-thiodicarbonic acid", false, false, ""),
        ("2-imidodicarbonic acid", "imidodicarbonic acid", false, false, ""),
        ("2-thiodicarbonic acid", "bridged-thiodicarbonic acid", false, false, ""),
        ("-2-imidodicarbonate", "imidodicarbonate", false, false, ""),
        ("-2-thiodicarbonate", "bridged-thiodicarbonate", false, false, ""),
        ("2-imidodicarbonate", "imidodicarbonate", false, false, ""),
        // CAS の名前 (Imidodicarbonic diamide, Thioperoxydicarbonic diamide)
        ("triimidodicarbonic diamide", "imidodicarbonimidic-diamide", false, false, ""),
        ("thioperoxydicarbonic diamide", "xb-dithioperoxy-ac-dithiodicarbonic-diamide", false, false, ""),
        ("dicarbonic diamide", "dicarbonic-diamide", false, false, ""),
        ("2-thiodicarbonate", "bridged-thiodicarbonate", false, false, ""),
        ("sulfurous diamide", "sulfurous-diamide", false, false, ""),
        ("phosphonous diamide", "phosphonous-diamide", false, false, ""),
        ("phosphinous amide", "phosphinous-amide", false, false, ""),
        ("phosphonous dichloride", "phosphonous-dichloride", false, false, ""),
        ("phosphinous chloride", "phosphinous-chloride", false, false, ""),
        ("phosphoramidous dichloride", "phosphoramidous-dichloride", false, false, ""),
        ("phosphorodiamidous chloride", "phosphorodiamidous-chloride", false, false, ""),
        ("phosphonous dibromide", "phosphonous-dibromide", false, false, ""),
        ("phosphinous bromide", "phosphinous-bromide", false, false, ""),
        ("phosphoramidous dibromide", "phosphoramidous-dibromide", false, false, ""),
        ("phosphorodiamidous bromide", "phosphorodiamidous-bromide", false, false, ""),
        ("phosphonous difluoride", "phosphonous-difluoride", false, false, ""),
        ("phosphinous fluoride", "phosphinous-fluoride", false, false, ""),
        ("phosphoramidous difluoride", "phosphoramidous-difluoride", false, false, ""),
        ("phosphorodiamidous fluoride", "phosphorodiamidous-fluoride", false, false, ""),
        ("phosphonous diiodide", "phosphonous-diiodide", false, false, ""),
        ("phosphinous iodide", "phosphinous-iodide", false, false, ""),
        ("phosphoramidous diiodide", "phosphoramidous-diiodide", false, false, ""),
        ("phosphorodiamidous iodide", "phosphorodiamidous-iodide", false, false, ""),
        // `propane-1,3-diyl bis(dihydrogen phosphate)`
        ("yl bis(dihydrogen phosphate)", "yl didihydrogenphosphate", false, false, ""),
        ("ylene bis(dihydrogen phosphate)", "ylene didihydrogenphosphate", false, false, ""),
        ("yl tris(dihydrogen phosphate)", "yl tridihydrogenphosphate", false, false, ""),
        ("phosphinic amide", "phosphinic-amide", false, false, ""),
        // `1-triazene`, `triaz-1-ene` (CAS)
        ("-1-triazene", "triazene", false, false, ""),
        ("1-triazene", "triazene", false, true, ""),
        ("triaz-1-ene", "triazene", false, false, ""),
        // `2-oxocyclohexanepropiononitrile`
        ("propiononitrile", "propionitrile", false, false, ""),
        // `imidazole-2-carboxylicacid` (空白の抜け)
        ("carboxylicacid", "carboxylic acid", false, false, ""),
    ("sulfonicacid", "sulfonic acid", false, false, ""),
    ("phosphonicacid", "phosphonic acid", false, false, ""),
    ("sulfinicacid", "sulfinic acid", false, false, ""),
        ("bipyrid-", "bipyridin-", false, false, ""),
        ("spirobiindane", "spirobi[indane]", false, false, ""),
        ("-tertiary-butyl", "-tert-butyl", false, false, ""),
        ("tertiary-butyl", "tert-butyl", false, true, ""),
        // `imidazo[1,5-d]-as-triazin-4(3H)-one`
        ("]-as-triazin", "][1,2,4]triazin", false, false, ""),
        ("]-s-triazin", "][1,3,5]triazin", false, false, ""),
        // `Iron (III) Chloride`, `Lanthanum chloride, monohydrate`
        (" (i) ", "(i) ", true, false, ""),
        (" (ii) ", "(ii) ", true, false, ""),
        (" (iii) ", "(iii) ", true, false, ""),
        (" (iv) ", "(iv) ", true, false, ""),
        (" (v) ", "(v) ", true, false, ""),
        (" (vi) ", "(vi) ", true, false, ""),
        ("benzimidoyl", "benzenecarboximidoyl", false, false, ""),
        ("acetimidoyl", "ethanimidoyl", false, false, ""),
        ("hydrogensulfate", "hydrogen sulfate", false, false, ""),
        (")peroxide", ") peroxide", false, false, ""),
        ("benzonitrilium", "benzenecarbonitrilium", false, false, ""),
        ("acetonitrilium", "ethanenitrilium", false, false, ""),
        ("formonitrilium", "methanenitrilium", false, false, ""),
        ("camphor", "bornan-2-one", false, true, "s"),
        ("borneol", "bornan-2-ol", false, true, ""),
        ("o-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("1,2-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("p-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("azobenzol", "azobenzene", false, false, ""),
        ("styrol", "styrene", false, false, ""),
        ("isobenzothiophene", "2-benzothiophene", false, false, ""),
        // リグニンの単量体のアルコール (PubChem・OPSIN は E)
        ("coniferyl alcohol", "(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("sinapyl alcohol", "(E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("p-coumaryl alcohol", "(E)-3-(4-hydroxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("coniferyl", "(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-en-1-yl", false, true, ""),
        // `Cholesteryl-3-iodobenzyl ether`: ハイフンでつないだ 2 つ目の基は別の語
        ("cholesteryl-", "(3beta)-cholest-5-en-3-yl ", false, true, ""),
        ("3beta-cholesteryl", "(3beta)-cholest-5-en-3-yl", false, true, ""),
        ("cholesteryl", "(3beta)-cholest-5-en-3-yl", false, true, ""),
        // CAS の 2 価の基
        ("vinylene", "ethene-1,2-diyl", false, false, ""),
        ("silylene", "silanediyl", false, false, ""),
        ("cumenyl", "isopropylphenyl", false, false, ""),
        ("2-benzofuryl", "1-benzofuran-2-yl", false, false, ""),
        ("3-benzofuryl", "1-benzofuran-3-yl", false, false, ""),
        ("4-benzofuryl", "1-benzofuran-4-yl", false, false, ""),
        ("5-benzofuryl", "1-benzofuran-5-yl", false, false, ""),
        ("6-benzofuryl", "1-benzofuran-6-yl", false, false, ""),
        ("7-benzofuryl", "1-benzofuran-7-yl", false, false, ""),
        ("furazano[", "[1,2,5]oxadiazolo[", false, false, ""),
        // `2-butoxyethyl TMS ether`, `hydroxy tms ether`
        // 語頭の大文字のギリシャ文字 `Alpha-((diethylamino)methyl)phenethyl alcohol`
        ("alpha-", "alpha-", false, false, ""),
        ("alpha,alpha", "alpha,alpha", false, false, ""),
        ("beta-", "beta-", false, false, ""),
        ("gamma-", "gamma-", false, false, ""),
        ("omega-", "omega-", false, false, ""),
        ("quinazolyl", "quinazolinyl", false, false, ""),
        ("biphen-", "biphenyl-", false, false, ""),
        ("alpha)", "alpha)", false, false, ""),
        ("beta)", "beta)", false, false, ""),
        ("diselenobis", "diselanediylbis", false, false, ""),
        ("selenobis", "selanediylbis", false, false, ""),
        ("propiolyl", "propioloyl", false, false, ""),
        ("lambda*2*", "lambda2", false, false, ""),
        ("lambda*3*", "lambda3", false, false, ""),
        ("lambda*4*", "lambda4", false, false, ""),
        ("lambda*5*", "lambda5", false, false, ""),
        ("lambda*6*", "lambda6", false, false, ""),
        ("naphtyridin", "naphthyridin", false, false, ""),
        ("silanoxy", "silyloxy", false, false, ""),
        ("iso-propenyl", "isopropenyl", false, false, ""),
        ("thiodiglycolic acid", "2,2'-sulfanediyldiacetic acid", false, false, ""),
        ("thiodiglycolate", "2,2'-sulfanediyldiacetate", false, false, ""),
        ("diglycolic acid", "2,2'-oxydiacetic acid", false, false, ""),
        ("diglycolate", "2,2'-oxydiacetate", false, false, ""),
        ("ylideno)", "ylidene)", false, false, ""),
        ("phosphorothioic triamide", "phosphorothioic-triamide", false, false, ""),
        ("phosphoramidic dichloride", "phosphoramidic-dichloride", false, false, ""),
        ("phosphorodiamidic chloride", "phosphorodiamidic-chloride", false, false, ""),
        ("phosphorodiamidic fluoride", "phosphorodiamidic-fluoride", false, false, ""),
        ("phosphorodiamidothioic chloride", "phosphorodiamidothioic-chloride", false, false, ""),
        ("phosphoramidothioic dichloride", "phosphoramidothioic-dichloride", false, false, ""),
        ("phosphoramidothioic difluoride", "phosphoramidothioic-difluoride", false, false, ""),
        ("phosphoramidic difluoride", "phosphoramidic-difluoride", false, false, ""),
        // NIST の `picolinyloxydimethylsilyl ether`: picolinyl は 3-ピリジルメチル (3-picolyl)
        ("picolinyloxy", "(pyridin-3-ylmethoxy)", false, false, ""),
        (", o-tert-butyldimethylsilyl ether", ", tert-butyldimethylsilyl ether", false, false, ""),
        (", o-trimethylsilyl ether", ", trimethylsilyl ether", false, false, ""),
        ("tetrabromobisphenol a", "3,3',5,5'-tetrabromobisphenol-a", false, false, ""),
        ("tetrachlorobisphenol a", "3,3',5,5'-tetrachlorobisphenol-a", false, false, ""),
        ("bisphenol af", "bisphenol-af", false, false, ""),
        ("bisphenol a", "bisphenol-a", false, false, ""),
        ("bisphenol f", "bisphenol-f", false, false, ""),
        ("bisphenol s", "bisphenol-s", false, false, ""),
        ("benzalacetophenone", "chalcone", false, false, ""),
        ("thianaphthene", "1-benzothiophene", false, false, ""),
        ("dibenzosuberane", "10,11-dihydro-5H-dibenzo[a,d][7]annulene", false, false, ""),
        ("dibenzosuberone", "10,11-dihydro-5H-dibenzo[a,d][7]annulen-5-one", false, false, ""),
        ("thexyl", "(2,3-dimethylbutan-2-yl)", false, false, ""),
        (" alcohol, tms derivative", " alcohol, trimethylsilyl ether", false, false, ""),
        (" alcohol, tbdms derivative", " alcohol, tert-butyldimethylsilyl ether", false, false, ""),
        (" tbdms ether", " tert-butyldimethylsilyl ether", false, false, ""),
        (", tbdms ether", ", tert-butyldimethylsilyl ether", false, false, ""),
        (" tbs ether", " tert-butyldimethylsilyl ether", false, false, ""),
        (" tms ether", " trimethylsilyl ether", false, false, ""),
        (" tms ester", " trimethylsilyl ester", false, false, ""),
        // チオアミドの保持名: `4-chlorothiobenzamide` を 4-(chlorothio)benzamide と読まない
        ("thioacetamide", "ethanethioamide", false, false, ""),
        ("thiobenzamide", "benzenecarbothioamide", false, false, ""),
        ("thiobenzaldehyde", "benzenecarbothialdehyde", false, false, ""),
        ("selenoacetamide", "ethaneselenoamide", false, false, ""),
        ("selenobenzamide", "benzenecarboselenoamide", false, false, ""),
        ("selenoformamide", "methaneselenoamide", false, false, ""),
        // 位置のない `chromenylium` (アントシアニジン) は 1-benzopyrylium (O+)
        ("isochromenylium", "isochromen-2-ylium", false, false, ""),
        ("chromenylium", "chromen-1-ylium", false, false, ""),
        // CAS の陽イオン接頭語 `(triethylammonio)`, `dimethylsulfonio`
        ("ammonio", "azaniumyl", false, false, ""),
        ("sulfonio", "sulfaniumyl", false, false, ""),
        // `boranthrene`, `silanthrene` は BH, SiH2 の環として持つ (PubChem の書き方)
        ("5,10-dihydroboranthren", "boranthren", false, false, ""),
        ("5,10-dihydrosilanthren", "silanthren", false, false, ""),
        ("oxonio", "oxidaniumyl", false, false, ""),
        ("phosphonio", "phosphaniumyl", false, false, ""),
        // CAS の陰イオン `, methylsulfate` (1 語)
        (" methylsulfate", " methyl sulfate", false, false, ""),
        (" ethylsulfate", " ethyl sulfate", false, false, ""),
        ("geraniol", "(2E)-3,7-dimethylocta-2,6-dien-1-ol", false, true, ""),
        ("nerol", "(2Z)-3,7-dimethylocta-2,6-dien-1-ol", false, true, "i"),
        (" 1,2-dicarboxylic", "-1,2-dicarboxylic", false, false, ""),
        (" 2,3-dicarboxylic", "-2,3-dicarboxylic", false, false, ""),
        (" 3,4-dicarboxylic", "-3,4-dicarboxylic", false, false, ""),
        // 縮合の基本成分の `piperazine` (`octahydro-1H-pyrido[1,2-a]piperazine`) は pyrazine (水素化は hydro で書いてある)
        ("-a]piperazin", "-a]pyrazin", false, false, ""),
        ("-b]piperazin", "-b]pyrazin", false, false, ""),
        ("quinol-1-yl", "quinolin-1-yl", false, false, ""),
        ("quinol-2-yl", "quinolin-2-yl", false, false, ""),
        ("quinol-3-yl", "quinolin-3-yl", false, false, ""),
        ("quinol-4-yl", "quinolin-4-yl", false, false, ""),
        ("quinol-5-yl", "quinolin-5-yl", false, false, ""),
        ("quinol-6-yl", "quinolin-6-yl", false, false, ""),
        ("quinol-7-yl", "quinolin-7-yl", false, false, ""),
        ("quinol-8-yl", "quinolin-8-yl", false, false, ""),
        ("pyrid-1-yl", "pyridin-1-yl", false, false, ""),
        ("pyrid-5-yl", "pyridin-5-yl", false, false, ""),
        ("pyrid-6-yl", "pyridin-6-yl", false, false, ""),
        ("pyrid-2-yl", "pyridin-2-yl", false, false, ""),
        ("pyrid-3-yl", "pyridin-3-yl", false, false, ""),
        ("pyrid-4-yl", "pyridin-4-yl", false, false, ""),
        ("]-as-triazine", "][1,2,4]triazine", false, false, ""),
        ("as-triazine", "1,2,4-triazine", false, false, ""),
        ("palmitoyl", "hexadecanoyl", false, false, ""),
        ("stearoyl", "octadecanoyl", false, false, ""),
        ("myristoyl", "tetradecanoyl", false, false, ""),
        ("lauroyl", "dodecanoyl", false, false, ""),
        ("oleoyl", "((9Z)-octadec-9-enoyl)", false, false, ""),
        ("1-phenylglycerol", "1-phenylpropane-1,2,3-triol", false, false, ""),
        ("anonitrile", "anenitrile", false, false, ""),
        ("dicarbomethoxy", "bis(methoxycarbonyl)", false, false, ""),
        ("dicarboethoxy", "bis(ethoxycarbonyl)", false, false, ""),
        ("carbomethoxy", "methoxycarbonyl", false, false, ""),
        ("carboethoxy", "ethoxycarbonyl", false, false, ""),
        ("p-toluoyl", "(4-methylbenzoyl)", false, false, ""),
        // PubChem, OPSIN: `toluyl` は tolyl
        ("p-toluyl", "(4-methylphenyl)", false, false, ""),
        // 縮合の母体 `benzocycloheptene` (1993 以前) = benzo[7]annulene (`dibenzo[a,d]cycloheptene` は fused_cycloalkene)
        ("benzocyclohepten", "benzo[7]annulen", false, false, ""),
        ("benzocycloocten", "benzo[8]annulen", false, false, ""),
        ("dibenzothienyl", "dibenzothiophenyl", false, false, ""),
        ("benzo[b]thienyl", "1-benzothiophenyl", false, false, ""),
        ("oxazolin-2-yl", "4,5-dihydro-1,3-oxazol-2-yl", false, false, ""),
        ("thiazolin-2-yl", "4,5-dihydro-1,3-thiazol-2-yl", false, false, ""),
        ("imidazolin-2-yl", "4,5-dihydro-1H-imidazol-2-yl", false, false, ""),
        ("-2-norpinyl", "bicyclo[3.1.1]heptan-2-yl", false, false, ""),
        ("-2-norpinanyl", "bicyclo[3.1.1]heptan-2-yl", false, false, ""),
        ("norpinan", "bicyclo[3.1.1]heptan", false, false, ""),
        // `2-oxo-3-bornyl` = 2-oxobornan-3-yl, `bornyl` = bornan-2-yl (立体は付けない)
        ("-3-bornyl", "bornan-3-yl", false, false, ""),
        ("-2-bornyl", "bornan-2-yl", false, false, ""),
        ("isobornyl", "bornan-2-yl", false, false, ""),
        ("bornyl", "bornan-2-yl", false, false, ""),
        // 香料の酸の慣用名: senecioic = 3-methylbut-2-enoic, isocaproic = 4-methylpentanoic,
        // enanthic = heptanoic, pelargonic = nonanoic
        ("senecioic acid", "3-methylbut-2-enoic acid", false, true, ""),
        ("senecioate", "3-methylbut-2-enoate", false, true, ""),
        ("senecioyl", "(3-methylbut-2-enoyl)", false, true, ""),
        // (`isocaproate` は前の行で `isohexanoate` になっている)
        ("isohexanoic acid", "4-methylpentanoic acid", false, true, ""),
        ("isohexanoate", "4-methylpentanoate", false, true, ""),
        ("isohexanoyl", "(4-methylpentanoyl)", false, true, ""),
        ("enanthic acid", "heptanoic acid", false, true, ""),
        ("enanthate", "heptanoate", false, true, ""),
        ("pelargonic acid", "nonanoic acid", false, true, ""),
        // ビタミン: 天然体の接頭語は保持名そのもの。`thiamine hydrochloride` は塩化物の塩酸塩 (PubChem)
        ("d-pantothen", "pantothen", false, true, ""),
        ("d-(+)-pantothen", "pantothen", false, true, ""),
        ("thiamine hydrochloride", "thiamine chloride hydrochloride", false, true, ""),
        ("thiamine mononitrate", "thiamine nitrate", false, true, ""),
        ("pelargonate", "nonanoate", false, true, ""),
        ("pelargonyl", "nonanoyl", false, true, ""),
        ("isocrotonic acid", "(2Z)-but-2-enoic acid", false, true, ""),
        ("isocrotonate", "(2Z)-but-2-enoate", false, true, ""),
        // `l-Menthyl` = (1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexyl (天然の (-)-メントール), `d-` はその鏡像
        ("l-menthyl", "[(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexyl]", false, true, ""),
        ("(-)-menthyl", "[(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexyl]", false, true, ""),
        ("d-menthyl", "[(1S,2R,5S)-5-methyl-2-(propan-2-yl)cyclohexyl]", false, true, ""),
        ("(+)-menthyl", "[(1S,2R,5S)-5-methyl-2-(propan-2-yl)cyclohexyl]", false, true, ""),
        ("m-toluyl", "(3-methylphenyl)", false, false, ""),
        ("o-toluyl", "(2-methylphenyl)", false, false, ""),
        ("p-anisoyl", "(4-methoxybenzoyl)", false, false, ""),
        ("m-anisoyl", "(3-methoxybenzoyl)", false, false, ""),
        ("o-anisoyl", "(2-methoxybenzoyl)", false, false, ""),
        ("anisoyl", "(4-methoxybenzoyl)", false, false, ""),
        // 位置のない anisyl は 4-methoxybenzyl (`Anisyl isovalerate`, `anisylidene`)。o-/m-/p- は上の行 (methoxyphenyl)
        ("anisyl", "(4-methoxyphenyl)methyl", false, false, ""),
        ("1-naphthoxy", "naphthalen-1-yloxy", false, false, ""),
        ("2-naphthoxy", "naphthalen-2-yloxy", false, false, ""),
        ("naphthoxy", "naphthalen-1-yloxy", false, false, ""),
        ("m-toluoyl", "(3-methylbenzoyl)", false, false, ""),
        ("o-toluoyl", "(2-methylbenzoyl)", false, false, ""),
        ("p-cumenyl", "(4-isopropylphenyl)", false, false, ""),
        ("(thymyloxy)", "(2-isopropyl-5-methylphenoxy)", false, false, ""),
        ("phosphorinane", "phosphinane", false, false, ""),
        // `1,3,2-Dioxaphosphorinan-2-amine`, `4-Phosphorinanone`, `oxazaphosphorinan 2-sulfide`
        ("4-phosphorinanone", "phosphinan-4-one", false, false, ""),
        ("phosphorinan", "phosphinane", false, false, "e"),
        ("phosphorine", "phosphinine", false, false, ""),
        ("phosphorin-", "phosphinin-", false, false, ""),
        ("phosphorin,", "phosphinine,", false, false, ""),
        ("arachidate", "icosanoate", false, false, ""),
        ("behenic acid", "docosanoic acid", false, false, ""),
        ("behenoyl", "docosanoyl", false, false, ""),
        ("arachidoyl", "icosanoyl", false, false, ""),
        ("lignoceroyl", "tetracosanoyl", false, false, ""),
        ("cerotoyl", "hexacosanoyl", false, false, ""),
        ("osbondoyl", "((4Z,7Z,10Z,13Z,16Z)-docosa-4,7,10,13,16-pentaenoyl)", false, false, ""),
        ("adrenoyl", "((7Z,10Z,13Z,16Z)-docosa-7,10,13,16-tetraenoyl)", false, false, ""),
        ("cervonoyl", "((4Z,7Z,10Z,13Z,16Z,19Z)-docosa-4,7,10,13,16,19-hexaenoyl)", false, false, ""),
        ("behenate", "docosanoate", false, false, ""),
        ("lignoceric acid", "tetracosanoic acid", false, false, ""),
        ("cerotic acid", "hexacosanoic acid", false, false, ""),
        // NIST `3-Fluorobenzoic acid, 2-biphenyl ester` = biphenyl-2-yl ester
        (", 2-biphenyl ", ", biphenyl-2-yl ", false, false, ""),
        (", 3-biphenyl ", ", biphenyl-3-yl ", false, false, ""),
        (", 4-biphenyl ", ", biphenyl-4-yl ", false, false, ""),
        // NIST `(2-Fluorophenyl) methanol, 3-methylbutyl ether`
        (") methanol, ", ")methanol, ", false, false, ""),
        ("yl methanol, ", "ylmethanol, ", false, false, ""),
        // `naphth-2-ylmethyl`, `tetrahydronaphth-2-yl`: naphthalen- の省略
        ("naphth-1-", "naphthalen-1-", false, false, ""),
        ("naphth-2-", "naphthalen-2-", false, false, ""),
        ("cholanoyl", "cholan-24-oyl", false, false, ""),
        ("cholanoic acid", "cholan-24-oic acid", false, false, ""),
        ("cholanic acid", "cholan-24-oic acid", false, false, ""),
        // `1-naphthalene-methanol`: 接合名のハイフン
        ("ene-methanol", "enemethanol", false, false, ""),
        ("ene-ethanol", "eneethanol", false, false, ""),
        ("ine-methanol", "inemethanol", false, false, ""),
        // 環集合 `1,1':4',1''-terphenyl` の成分は benzene (`terbenzene` として組む)
        ("p-terphenyl", "1,1':4',1''-terbenzene", false, false, ""),
        ("m-terphenyl", "1,1':3',1''-terbenzene", false, false, ""),
        ("o-terphenyl", "1,1':2',1''-terbenzene", false, false, ""),
        ("-terphenyl", "-terbenzene", false, false, ""),
        ("-quaterphenyl", "-quaterbenzene", false, false, ""),
        ("-quinquephenyl", "-quinquebenzene", false, false, ""),
        ("-sexiphenyl", "-sexibenzene", false, false, ""),
        ("-septiphenyl", "-septibenzene", false, false, ""),
        ("-octiphenyl", "-octibenzene", false, false, ""),
        ("-noviphenyl", "-novibenzene", false, false, ""),
        ("-deciphenyl", "-decibenzene", false, false, ""),
        (" bishydrochloride", " dihydrochloride", false, false, ""),
        (" bis-hydrochloride", " dihydrochloride", false, false, ""),
        (" trishydrochloride", " trihydrochloride", false, false, ""),
        (" bishydrobromide", " dihydrobromide", false, false, ""),
        // `nonanophenone` = 1-phenylnonan-1-one (番号は鎖)
        ("tetradecanophenone", "1-phenyltetradecan-1-one", false, false, ""),
        ("pentadecanophenone", "1-phenylpentadecan-1-one", false, false, ""),
        ("heptadecanophenone", "1-phenylheptadecan-1-one", false, false, ""),
        ("hexadecanophenone", "1-phenylhexadecan-1-one", false, false, ""),
        ("octadecanophenone", "1-phenyloctadecan-1-one", false, false, ""),
        ("tridecanophenone", "1-phenyltridecan-1-one", false, false, ""),
        ("undecanophenone", "1-phenylundecan-1-one", false, false, ""),
        ("dodecanophenone", "1-phenyldodecan-1-one", false, false, ""),
        ("heptanophenone", "1-phenylheptan-1-one", false, false, ""),
        ("hexanophenone", "1-phenylhexan-1-one", false, false, ""),
        ("octanophenone", "1-phenyloctan-1-one", false, false, ""),
        ("nonanophenone", "1-phenylnonan-1-one", false, false, ""),
        ("decanophenone", "1-phenyldecan-1-one", false, false, ""),
        ("acenaphthoquinone", "acenaphthylene-1,2-dione", false, false, ""),
        ("norcarane", "bicyclo[4.1.0]heptane", false, false, ""),
        ("norpinane", "bicyclo[3.1.1]heptane", false, false, ""),
        ("arsabenzene", "arsinine", false, false, ""),
        ("benzylalcohol", "benzyl alcohol", false, false, ""),
        // オレイル系 (Z の立体ごと)
        ("dioleyl", "bis((9Z)-octadec-9-en-1-yl)", false, false, ""),
        ("linolenyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trien-1-yl)", false, false, ""),
        ("linoleyl", "((9Z,12Z)-octadeca-9,12-dien-1-yl)", false, false, ""),
        ("elaidyl", "((9E)-octadec-9-en-1-yl)", false, false, ""),
        ("oleyl", "((9Z)-octadec-9-en-1-yl)", false, false, ""),
        ("isonicotinamidine", "pyridine-4-carboximidamide", false, false, ""),
        ("nicotinamidine", "pyridine-3-carboximidamide", false, false, ""),
        ("carboxamidine", "carboximidamide", false, false, ""),
        ("anamidine", "animidamide", false, false, ""),
        // 業者の `4-thiomethylphenyl` = 4-(methylthio)phenyl
        ("-thiomethylphenyl", "-(methylthio)phenyl", false, false, ""),
        ("-thiomethylbenzyl", "-(methylthio)benzyl", false, false, ""),
        // `2-propylthiophenyl` は 2-(propylthio)phenyl (チオフェンなら thienyl と書く)
        ("-methylthiophenyl", "-(methylthio)phenyl", false, false, ""),
        ("-ethylthiophenyl", "-(ethylthio)phenyl", false, false, ""),
        ("-propylthiophenyl", "-(propylthio)phenyl", false, false, ""),
        ("-butylthiophenyl", "-(butylthio)phenyl", false, false, ""),
        ("pyromellitic dianhydride", "benzene-1,2,4,5-tetracarboxylic dianhydride", false, false, ""),
        ("diphthalic anhydride", "diphthalic dianhydride", false, false, ""),
        ("methylsulfonate", "methanesulfonate", false, false, ""),
        ("aneethylamine", "aneethanamine", false, false, ""),
        ("eneethylamine", "eneethanamine", false, false, ""),
        ("acetimidoyl", "ethanimidoyl", false, false, ""),
        ("acenaphthenequinone", "acenaphthylene-1,2-dione", false, false, ""),
        ("2-furamide", "furan-2-carboxamide", false, false, ""),
        ("3-furamide", "furan-3-carboxamide", false, false, ""),
        ("carboxyl-", "carboxy-", false, false, ""),
        ("sulfonylfluoride", "sulfonyl fluoride", false, false, ""),
        ("sulfonylchloride", "sulfonyl chloride", false, false, ""),
        ("carbonylchloride", "carbonyl chloride", false, false, ""),
        ("carbonylfluoride", "carbonyl fluoride", false, false, ""),
        // `chloroacetic-trifluoroacetic anhydride` = 混合酸無水物
        ("ic-trifluoroacetic anhydride", "ic trifluoroacetic anhydride", false, false, ""),
        ("ic-acetic anhydride", "ic acetic anhydride", false, false, ""),
        ("ic-formic anhydride", "ic formic anhydride", false, false, ""),
        // 慣用のケトン (PubChem/OPSIN と同じ位置)
        ("isoquinolone", "isoquinolin-1(2H)-one", false, false, ""),
        ("quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("tetralin-1-one", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("tetralin-2-one", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        ("sulfamyl", "sulfamoyl", false, false, ""),
        // thenyl は 2-thenyl (thiophen-2-ylmethyl)
        ("2-thenyl", "thenyl", false, false, ""),
        ("3-thenyl", "thenyl3", false, false, ""),
        ("carbethoxy", "ethoxycarbonyl", false, false, ""),
        ("carbobenzyloxy", "benzyloxycarbonyl", false, false, ""),
        ("carbobenzoxy", "benzyloxycarbonyl", false, false, ""),
        ("sulfonhydrazide", "sulfonohydrazide", false, false, ""),
        ("tiglate", "(2E)-2-methylbut-2-enoate", false, true, ""),
        ("tigloyloxy", "[(2E)-2-methylbut-2-enoyl]oxy", false, false, ""),
        ("tigloyl", "[(2E)-2-methylbut-2-enoyl]", false, false, ""),
        ("tigloiloxy", "[(2E)-2-methylbut-2-enoyl]oxy", false, false, ""),
        ("angeloyloxy", "[(2Z)-2-methylbut-2-enoyl]oxy", false, false, ""),
        ("angeloyl", "[(2Z)-2-methylbut-2-enoyl]", false, false, ""),
        ("senecioyloxy", "(3-methylbut-2-enoyl)oxy", false, false, ""),
        ("senecioyl", "(3-methylbut-2-enoyl)", false, false, ""),
        ("isovaleroyloxy", "(3-methylbutanoyl)oxy", false, false, ""),
        ("isovaleroyl", "(3-methylbutanoyl)", false, false, ""),
        ("veratroyloxy", "(3,4-dimethoxybenzoyl)oxy", false, false, ""),
        ("veratroyl", "(3,4-dimethoxybenzoyl)", false, false, ""),
        ("2-methylisocrotonate", "(2Z)-2-methylbut-2-enoate", false, true, ""),
        ("angelate", "(2Z)-2-methylbut-2-enoate", false, true, ""),
        ("angeloyl", "(2Z)-2-methylbut-2-enoyl", false, true, ""),
        ("tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("tert-octyl", "(2,4,4-trimethylpentan-2-yl)", false, false, ""),
        ("2-pyridone", "pyridin-2(1H)-one", false, false, ""),
        ("4-pyridone", "pyridin-4(1H)-one", false, false, ""),
        ("benzanthrone", "7H-benz[de]anthracen-7-one", false, false, ""),
        ("farnesol", "3,7,11-trimethyldodeca-2,6,10-trien-1-ol", false, false, ""),
        ("cyclooct[", "cycloocta[", false, false, ""),
        ("cyclohept[", "cyclohepta[", false, false, ""),
        // 接合命名のアシルオキシ `cycloheptanepropionyloxy` (慣用のアシル名を系統名に)
        ("anepropionyloxy", "anepropanoyloxy", false, false, ""),
        ("aneacetyloxy", "aneethanoyloxy", false, false, ""),
        ("aneacetoxy", "aneethanoyloxy", false, false, ""),
        ("anebutyryloxy", "anebutanoyloxy", false, false, ""),
        ("enepropionyloxy", "enepropanoyloxy", false, false, ""),
        ("eneacetyloxy", "eneethanoyloxy", false, false, ""),
        ("eneacetoxy", "eneethanoyloxy", false, false, ""),
        ("enebutyryloxy", "enebutanoyloxy", false, false, ""),
        ("p-coumaric anhydride", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic anhydride", false, false, ""),
        ("sorbanilide", "(2E,4E)-N-phenylhexa-2,4-dienamide", false, false, ""),
        ("thio-glycolate", "sulfanylacetate", false, false, ""),
        ("thioglycolate", "sulfanylacetate", false, false, ""),
        ("thioglycolic acid", "sulfanylacetic acid", false, false, ""),
        // `tetrathiocyanato` は tetra(thio)cyanato ではない
        // `4-thiocyanomethyl`, `3-thiocyanoaniline`: -SCN (チオールとシアノではない)
        ("thiocyano", "thiocyanato", false, false, "at"),
        ("tetrathiocyanato", "tetrakis(thiocyanato)", false, false, ""),
        ("trithiocyanato", "tris(thiocyanato)", false, false, ""),
        ("dithiocyanato", "bis(thiocyanato)", false, false, ""),
        ("isopentenyl", "3-methylbut-3-en-1-yl", false, false, ""),
        ("trifluoacetyl", "trifluoroacetyl", false, false, ""),
        // CAS の陰イオンの電荷 `tetrafluoroborate(1-) (1:1)`
        ("tetrafluoroborate(1-)", "tetrafluoroborate", false, false, ""),
        ("tetraphenylborate(1-)", "tetraphenylborate", false, false, ""),
        ("hexafluorophosphate(1-)", "hexafluorophosphate", false, false, ""),
        ("hexafluoroantimony(1-)", "hexafluoroantimonate", false, false, ""),
        ("hexachloroantimony(1-)", "hexachloroantimonate", false, false, ""),
        ("hexachloroantimonate(1-)", "hexachloroantimonate", false, false, ""),
        ("hexafluoroantimonate(1-)", "hexafluoroantimonate", false, false, ""),
        ("hexafluoroarsenate(1-)", "hexafluoroarsenate", false, false, ""),
        ("perchlorate(1-)", "perchlorate", false, false, ""),
        // CAS の比の不明 `sulfate (1:?)`
        (" (1:?)", "", false, false, ""),
        ("pyrazyl", "pyrazinyl", false, false, ""),
        ("fiuoro", "fluoro", false, false, ""),
        ("perfluoris", "perfluorois", false, false, ""),
        ("sorbic acid", "(2E,4E)-hexa-2,4-dienoic acid", false, false, ""),
        ("sorbic anhydride", "(2E,4E)-hexa-2,4-dienoic anhydride", false, false, ""),
        ("sorbate", "(2E,4E)-hexa-2,4-dienoate", false, false, ""),
        ("p-coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("4-coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("cuminaldehyde", "4-(propan-2-yl)benzaldehyde", false, false, ""),
        ("cuminic acid", "4-(propan-2-yl)benzoic acid", false, false, ""),
        ("mandelanilide", "2-hydroxy-N,2-diphenylacetamide", false, false, ""),
        ("1-indanone", "2,3-dihydro-1H-inden-1-one", false, false, ""),
        ("2-indanone", "1,3-dihydro-2H-inden-2-one", false, false, ""),
        ("benzimidamide", "benzenecarboximidamide", false, false, ""),
        // アミドラゾン・ヒドラジジンの慣用名 (P-66.4.2.1, P-66.4.3.1)
        ("benzohydrazonamide", "benzenecarbohydrazonamide", false, false, ""),
        ("benzimidohydrazide", "benzenecarboximidohydrazide", false, false, ""),
        ("benzohydrazonohydrazide", "benzenecarbohydrazonohydrazide", false, false, ""),
        ("acetohydrazonamide", "ethanehydrazonamide", false, false, ""),
        ("acetimidohydrazide", "ethanimidohydrazide", false, false, ""),
        ("acetohydrazonohydrazide", "ethanehydrazonohydrazide", false, false, ""),
        ("formohydrazonamide", "methanehydrazonamide", false, false, ""),
        ("formimidohydrazide", "methanimidohydrazide", false, false, ""),
        ("isonicotinimidohydrazide", "pyridine-4-carboximidohydrazide", false, false, ""),
        ("isonicotinohydrazonamide", "pyridine-4-carbohydrazonamide", false, false, ""),
        ("nicotinimidohydrazide", "pyridine-3-carboximidohydrazide", false, false, ""),
        ("nicotinohydrazonamide", "pyridine-3-carbohydrazonamide", false, false, ""),
        ("picolinimidohydrazide", "pyridine-2-carboximidohydrazide", false, false, ""),
        ("picolinohydrazonamide", "pyridine-2-carbohydrazonamide", false, false, ""),
        ("isobutyrimidohydrazide", "2-methylpropanimidohydrazide", false, false, ""),
        ("isobutyrohydrazonamide", "2-methylpropanehydrazonamide", false, false, ""),
        ("butyrimidohydrazide", "butanimidohydrazide", false, false, ""),
        ("butyrohydrazonamide", "butanehydrazonamide", false, false, ""),
        ("propionimidohydrazide", "propanimidohydrazide", false, false, ""),
        ("propionohydrazonamide", "propanehydrazonamide", false, false, ""),
        ("acetimidamido", "ethanimidamido", false, false, ""),
        ("benzimidamido", "benzenecarboximidamido", false, false, ""),
        ("benzothiohydrazido", "benzenecarbothiohydrazido", false, false, ""),
        ("benzamidrazone", "benzenecarbohydrazonamide", false, false, ""),
        ("acetamidrazone", "ethanehydrazonamide", false, false, ""),
        ("formamidrazone", "methanehydrazonamide", false, false, ""),
        ("carbonohydrazonic diamide", "carbonohydrazonic-diamide", false, false, ""),
        ("benzamidinium", "benzenecarboximidamidium", false, false, ""),
        ("acetamidinium", "ethanimidamidium", false, false, ""),
        ("benzamidium", "benzenecarboxamidium", false, false, ""),
        ("silylium", "silanylium", false, false, ""),
        ("germylium", "germanylium", false, false, ""),
        ("stannylium", "stannanylium", false, false, ""),
        ("plumbylium", "plumbanylium", false, false, ""),
        ("benzoylium", "benzenecarbonylium", false, false, ""),
        ("acetylium", "ethanoylium", false, false, ""),
        ("acetamidium", "ethanamidium", false, false, ""),
        (")ester", ") ester", false, false, ""),
        ("indanone", "2,3-dihydroinden-1-one", false, false, ""),
        ("furazane", "1,2,5-oxadiazole", false, false, ""),
        ("mesitol", "2,4,6-trimethylphenol", false, false, ""),
        ("sulfolane", "1lambda6-thiolane-1,1-dione", false, false, ""),
        ("furazan", "1,2,5-oxadiazole", false, false, ""),
        ("s-triazin", "1,3,5-triazin", false, true, ""),
        ("-s-triazin", "-1,3,5-triazin", false, false, ""),
        ("ine-1-oxide", "ine 1-oxide", false, false, ""),
        ("ine-n-oxide", "ine N-oxide", false, false, ""),
        ("ine-1,1'-dioxide", "ine 1,1'-dioxide", false, false, ""),
        ("peroxyacetic acid", "ethaneperoxoic acid", false, true, ""),
        ("peroxyformic acid", "methaneperoxoic acid", false, true, ""),
        // `4-hydroperoxybenzoic acid` は HOO-C6H4-COOH
        ("hydroperoxybenzoic acid", "(hydroperoxy)benzoic acid", false, false, ""),
        ("peroxybenzoic acid", "benzenecarboperoxoic acid", false, false, ""),
        // `4-methoxypentoxy`: 接頭語は内側のアルキルに付くので alkyloxy に開く
        ("pentoxy", "pentyloxy", false, false, ""),
        ("hexoxy", "hexyloxy", false, false, ""),
        ("heptoxy", "heptyloxy", false, false, ""),
        ("octoxy", "octyloxy", false, false, ""),
        ("nonoxy", "nonyloxy", false, false, ""),
        ("decoxy", "decyloxy", false, false, ""),
        // スルホキシミンの O (PubChem の構造は S=O)
        ("yl)oxido-lambda6-sulfanylidene", "yl)oxo-lambda6-sulfanylidene", false, false, ""),
        ("cosoxy", "cosyloxy", false, false, ""),
        ("contoxy", "contyloxy", false, false, ""),
        // PubChem は縮合位置の炭素を 8 と書く (IUPAC は 7a)
        ("hydropyrrolizin-8-", "hydropyrrolizin-7a-", false, false, ""),
        ("hydro-1H-pyrrolizin-8-", "hydro-1H-pyrrolizin-7a-", false, false, ""),
        ("benzoimidazol", "benzimidazol", false, false, ""),
        // `1H-1,3-benzimidazole`: 保持名に要らない複素原子のロカント
        ("1,3-benzimidazol", "benzimidazol", false, false, ""),
        ("benzoisoxazol", "1,2-benzisoxazol", false, true, ""),
        ("1,2-benzoisothiazol", "1,2-benzisothiazol", false, false, ""),
        ("1,2-benzoisoxazol", "1,2-benzisoxazol", false, false, ""),
        ("benzoisothiazol", "1,2-benzisothiazol", false, true, ""),
        ("benzisoxazol", "1,2-benzisoxazol", false, true, ""),
        ("benzisothiazol", "1,2-benzisothiazol", false, true, ""),
        ("bis-(", "bis(", false, false, ""),
        ("tris-(", "tris(", false, false, ""),
        ("bis-[", "bis[", false, false, ""),
        ("benzothioamide", "benzenecarbothioamide", false, true, ""),
        ("benzothiohydrazide", "benzenecarbothiohydrazide", false, true, ""),
        ("benzhydrazide", "benzohydrazide", false, false, ""),
        ("furohydrazide", "furancarbohydrazide", false, false, ""),
        ("benzeneselenoamide", "benzenecarboselenoamide", false, true, ""),
        ("benzeneperoxoic acid", "benzenecarboperoxoic acid", false, true, ""),
        ("piperidone", "piperidinone", false, false, ""),
        ("isatoic anhydride", "2H-3,1-benzoxazine-2,4(1H)-dione", false, false, ""),
        ("iso-propyl", "isopropyl", false, false, ""),
        ("iso-butyl", "isobutyl", false, false, ""),
        ("iso-pentyl", "isopentyl", false, false, ""),
        ("iso-propoxy", "isopropoxy", false, false, ""),
        ("iso-butoxy", "isobutoxy", false, false, ""),
        ("pivalyl", "pivaloyl", false, false, ""),
        // acetylsalicylic acid (aspirin) は O-アセチル: 2-acetoxybenzoic acid
        ("acetylsalicylic acid", "2-acetoxybenzoic acid", false, true, ""),
        ("acetylsalicylic anhydride", "2-acetoxybenzoic anhydride", false, true, ""),
        ("o-acetylsalicylate", "2-acetoxybenzoate", false, true, ""),
        ("acetylsalicylate", "2-acetoxybenzoate", false, true, ""),
        ("acetylsalicyloyl", "2-acetoxybenzoyl", false, true, ""),
        // phytanic acid = 3,7,11,15-tetramethylhexadecanoic acid (phytanyl は C16 の飽和 phytyl)
        ("phytanyl", "(3,7,11,15-tetramethylhexadecyl)", false, false, ""),
        ("phytanoyl", "(3,7,11,15-tetramethylhexadecanoyl)", false, false, ""),
        ("phytanic acid", "3,7,11,15-tetramethylhexadecanoic acid", false, false, ""),
        ("phytanate", "3,7,11,15-tetramethylhexadecanoate", false, false, ""),
        ("phytanol", "3,7,11,15-tetramethylhexadecan-1-ol", false, true, ""),
        ("phytane", "2,6,10,14-tetramethylhexadecane", false, true, ""),
        // `N-glycolylneuraminic acid`, `9-O-lactyl` (古い acyl の綴り)
        ("glycolyl", "glycoloyl", false, false, ""),
        // `O-Isobutyl-N-methylthionocarbamate` (C=S の O-エステル)
        ("thionocarbamate", "carbamothioate", false, false, ""),
        // `5-(4-biphenoxymethyl)` (CAS) = biphenyl-4-yloxy
        ("biphenoxy", "biphenylyloxy", false, false, ""),
        ("lactyl", "lactoyl", false, true, ""),
        ("triflyl", "(trifluoromethyl)sulfonyl", false, false, ""),
        ("alpha-naphthyl", "naphthalen-1-yl", false, false, ""),
        ("beta-naphthyl", "naphthalen-2-yl", false, false, ""),
        ("tetrahydrofurfuryl", "oxolan-2-ylmethyl", false, false, ""),
        ("nitryloxy", "nitrooxy", false, false, ""),
        ("iso-amyl", "isoamyl", false, false, ""),
        ("iso-octyl", "isooctyl", false, false, ""),
        // ピコリル = ピリジルメチル, ゲンチシル = 2,5-ジヒドロキシベンジル
        ("2-picolyl", "pyridin-2-ylmethyl", false, false, ""),
        ("3-picolyl", "pyridin-3-ylmethyl", false, false, ""),
        ("4-picolyl", "pyridin-4-ylmethyl", false, false, ""),
        ("gentisyl", "2,5-dihydroxybenzyl", false, true, ""),
        // `b-chlorovinyl`: 語頭の b- は beta
        ("b-", "beta-", false, true, ""),
        ("norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene", false, false, ""),
        ("norbornene", "bicyclo[2.2.1]hept-2-ene", false, false, ""),
        ("norbornane", "bicyclo[2.2.1]heptane", false, false, ""),
        ("norbornyl", "bicyclo[2.2.1]heptyl", false, false, ""),
        // `pyrazole-3-carboxylic acid azide` (酸ハロゲン化物・アジドの古い書き方)
        // `O-octyl hydrogen dithiocarbonate`, `O-ethyl S-methyl dithiocarbonate` (キサントゲン酸エステル)
        ("dithiocarbonate", "carbonodithioate", false, true, ""),
        ("thiocarbonate", "carbonothioate", false, true, ""),
        ("carboxylic acid azide", "carbonyl azide", false, false, ""),
        ("carboxylic acid chloride", "carbonyl chloride", false, false, ""),
        ("carboxylic acid bromide", "carbonyl bromide", false, false, ""),
        ("carboxylic acid fluoride", "carbonyl fluoride", false, false, ""),
        ("sulfonic acid chloride", "sulfonyl chloride", false, false, ""),
        ("sulfonic acid fluoride", "sulfonyl fluoride", false, false, ""),
        ("oic acid chloride", "oyl chloride", false, false, ""),
        ("nicotinic acid chloride", "nicotinoyl chloride", false, false, ""),
        ("picolinic acid chloride", "picolinoyl chloride", false, false, ""),
        // 慣用の酸の `propionic acid chloride` = propionyl chloride (塩基性の N があれば `amine_acid_chloride_salt` が先に塩にする)
        ("acetic acid chloride", "acetyl chloride", false, false, ""),
        ("acetic acid bromide", "acetyl bromide", false, false, ""),
        ("acetic acid fluoride", "acetyl fluoride", false, false, ""),
        ("propionic acid chloride", "propionyl chloride", false, false, ""),
        ("propionic acid bromide", "propionyl bromide", false, false, ""),
        ("propionic acid fluoride", "propionyl fluoride", false, false, ""),
        ("butyric acid chloride", "butyryl chloride", false, false, ""),
        ("butyric acid bromide", "butyryl bromide", false, false, ""),
        ("butyric acid fluoride", "butyryl fluoride", false, false, ""),
        ("valeric acid chloride", "valeryl chloride", false, false, ""),
        ("valeric acid bromide", "valeryl bromide", false, false, ""),
        ("valeric acid fluoride", "valeryl fluoride", false, false, ""),
        ("benzoic acid chloride", "benzoyl chloride", false, false, ""),
        ("benzoic acid bromide", "benzoyl bromide", false, false, ""),
        ("benzoic acid fluoride", "benzoyl fluoride", false, false, ""),
        ("carbamic acid chloride", "carbamoyl chloride", false, false, ""),
        ("carbamic acid bromide", "carbamoyl bromide", false, false, ""),
        ("carbamic acid fluoride", "carbamoyl fluoride", false, false, ""),
        ("acrylic acid chloride", "acryloyl chloride", false, false, ""),
        ("acrylic acid bromide", "acryloyl bromide", false, false, ""),
        ("acrylic acid fluoride", "acryloyl fluoride", false, false, ""),
        ("cinnamic acid chloride", "cinnamoyl chloride", false, false, ""),
        ("orotic acid chloride", "orotoyl chloride", false, false, ""),
        ("cinchoninic acid chloride", "cinchoninoyl chloride", false, false, ""),
        ("hippuric acid chloride", "hippuroyl chloride", false, false, ""),
        ("cinnamic acid bromide", "cinnamoyl bromide", false, false, ""),
        ("cinnamic acid fluoride", "cinnamoyl fluoride", false, false, ""),
        ("crotonic acid chloride", "crotonoyl chloride", false, false, ""),
        ("crotonic acid bromide", "crotonoyl bromide", false, false, ""),
        ("crotonic acid fluoride", "crotonoyl fluoride", false, false, ""),
        // `hexaphenylbenzene` は hexaphene-yl ではなく 6 個の phenyl
        ("pentaphenyl", "pentakis(phenyl)", false, false, "ene"),
        ("hexaphenyl", "hexakis(phenyl)", false, false, "ene"),
        ("heptaphenyl", "heptakis(phenyl)", false, false, " ether"),
        ("thiosalicyloyl", "2-sulfanylbenzoyl", false, false, ""),
        // CAS `5H-benzocycloheptene` = benzo[7]annulene (番号も同じ)
        ("benzocyclohepten", "benzo[7]annulen", false, false, ""),
        ("benzocycloocten", "benzo[8]annulen", false, false, ""),
        ("dimethylethyl)dioxy", "dimethylethyl)peroxy", false, false, ""),
        ("tert-butyldioxy", "tert-butylperoxy", false, false, ""),
        ("(biphenyloxy)", "(biphenyl-2-yloxy)", false, false, ""),
        ("(2-biphenyloxy)", "(biphenyl-2-yloxy)", false, false, ""),
        ("isobutyramido", "(2-methylpropanoyl)amino", false, false, ""),
        ("isovaleramido", "(3-methylbutanoyl)amino", false, false, ""),
        ("propionamido", "propanoylamino", false, false, ""),
        ("butyramido", "butanoylamino", false, false, ""),
        // `2-(3-phenylacrylamido)benzoate`, `methacrylamido`, `cinnamamido`, `crotonamido`
        ("methacrylamido", "(2-methylprop-2-enoyl)amino", false, false, "x"),
        ("acrylamido", "prop-2-enoylamino", false, false, "x"),
        ("cinnamamido", "cinnamoylamino", false, false, "x"),
        ("crotonamido", "but-2-enoylamino", false, false, "x"),
        ("valeramido", "pentanoylamino", false, false, ""),
        ("methylnitrosamino", "[methyl(nitroso)amino]", false, false, ""),
        ("cyanimino", "cyanoimino", false, false, ""),
        ("pyrolidin", "pyrrolidin", false, false, ""),
        ("4-toluidin", "4-methylanilin", false, true, ""),
        ("3-toluidin", "3-methylanilin", false, true, ""),
        ("2-toluidin", "2-methylanilin", false, true, ""),
        ("oic acid azide", "oyl azide", false, false, ""),
        // CAS `Barbituric acid, 5-ethyl-5-phenyl-` (番号は同じ)。`thiobarbituric` は別
        ("barbituric acid", "pyrimidine-2,4,6(1H,3H,5H)-trione", false, true, ""),
        ("isethionic acid", "2-hydroxyethane-1-sulfonic acid", false, true, ""),
        ("isethionate", "2-hydroxyethane-1-sulfonate", false, true, ""),
        // CAS `Glutaric acid, monoamide, N-(2-methoxyphenyl)-, ethyl ester`: 二酸のモノアミドは -amic acid
        ("carbonic acid, monoamide, ", "carbamic acid, ", false, true, ""),
        ("oxalic acid, monoamide, ", "oxamic acid, ", false, true, ""),
        ("malonic acid, monoamide, ", "malonamic acid, ", false, true, ""),
        ("succinic acid, monoamide, ", "succinamic acid, ", false, true, ""),
        ("glutaric acid, monoamide, ", "glutaramic acid, ", false, true, ""),
        ("adipic acid, monoamide, ", "adipamic acid, ", false, true, ""),
        ("pimelic acid, monoamide, ", "pimelamic acid, ", false, true, ""),
        ("suberic acid, monoamide, ", "suberamic acid, ", false, true, ""),
        ("sebacic acid, monoamide, ", "sebacamic acid, ", false, true, ""),
        ("maleic acid, monoamide, ", "maleamic acid, ", false, true, ""),
        ("fumaric acid, monoamide, ", "fumaramic acid, ", false, true, ""),
        ("phthalic acid, monoamide, ", "phthalamic acid, ", false, true, ""),
        ("isophthalic acid, monoamide, ", "isophthalamic acid, ", false, true, ""),
        ("terephthalic acid, monoamide, ", "terephthalamic acid, ", false, true, ""),
    ];
    let mut grams = Grams::new(&n.text);
    for &(from, to, inner, head, not_after) in TABLE {
        if !grams.may_contain(from) {
            continue;
        }
        let t = n.text.clone();
        let lo = t.to_ascii_lowercase();
        // `4-(3-carbamoylpyridin-1-ium-1-yl)butanoic acid chloride`: 陽イオンがあれば酸と塩化物イオンの塩
        // (PubChem の書き方)。酸ハロゲン化物にしない
        if (from.contains("acid chloride") || from.contains("acid bromide")) && lo.contains("ium") {
            continue;
        }
        let mut pieces: Vec<Piece> = Vec::new();
        let mut last = 0;
        for (i, _) in lo.match_indices(from) {
            let prev = lo[..i].chars().next_back();
            let at_word_start = prev.is_none_or(|c| !c.is_ascii_alphanumeric() && c != '-' || c == ' ');
            if inner && prev.is_none_or(|c| matches!(c, ' ' | '(' | '[' | '{')) {
                continue;
            }
            // `5-O-toluoyl`, `3,5-di-O-toluoyl`: 大文字の O- は糖の O の位置 (o-toluoyl ではない)
            if from.starts_with("o-") && t.as_bytes()[i] == b'O' && i >= 2 && t.as_bytes()[i - 1] == b'-' && (t.as_bytes()[i - 2].is_ascii_digit() || t.as_bytes()[i - 2] == b'\'' || lo[..i].ends_with("di-") || lo[..i].ends_with("tri-") || lo[..i].ends_with("tetra-")) {
                continue;
            }
            // `oxoniobium` は oxo + niobium
            if from == "oxonio" && lo[i + from.len()..].starts_with("bium") {
                continue;
            }
            if head && !at_word_start {
                continue;
            }
            // `B-methylboronamidic acid`: 大文字の B- はホウ素の位置
            if from == "b-" && t.as_bytes()[i] == b'B' && lo[i..].contains("boronamid") {
                continue;
            }
            // `dibenzo[c,h]xanthylium`: 縮合名の xanthylium は 10 位が O ではない
            if from == "xanthylium" && matches!(prev, Some(']' | ')')) {
                let close = if prev == Some(']') { '[' } else { '(' };
                if let Some(o) = lo[..i - 1].rfind(close) {
                    let inner = &lo[o + 1..i - 1];
                    if inner.len() <= 24 && !inner.contains("yl") && !inner.contains('(') {
                        continue;
                    }
                }
            }
            if !not_after.is_empty() && lo[i + from.len()..].starts_with(not_after) {
                continue;
            }
            if i < last {
                continue;
            }
            // `N-benzyl-2-pyrimidin-2-ylthioacetamide` (PubChem): 2 位の ...ylthio (スルファニル) 基。チオアミドにしない
            if matches!(from, "thioacetamide" | "selenoacetamide") && yl_thio_at_2(&lo[..i]) {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit(if from == "thioacetamide" { "sulfanylacetamide" } else { "selanylacetamide" }, i));
                last = i + from.len();
                continue;
            }
            // `dipentoxyphosphoryl`, `dioctadecoxy`: 倍数の付いたものはそのまま (alkyloxy に開くと読めない)
            if to.ends_with("yloxy") && from != "siloxy" {
                let chunk_start = lo[..i].after_last(|c: char| !c.is_ascii_alphabetic());
                let chunk = &lo[chunk_start..i];
                const STEMS: &[&str] = &["", "un", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "icosa"];
                if ["di", "tri", "tetra", "bis", "tris"].iter().any(|m| chunk.strip_prefix(m).is_some_and(|r| STEMS.contains(&r))) {
                    continue;
                }
            }
            // `Naphthoquinone`, `2-chloronaphthoquinone`, `2-methyl-naphthoquinone`: ロカントのないものは
            // 1,4- (benzoquinone と同じ)。`1,2-naphthoquinone` はそのまま
            // `alpha-naphthoquinone` = 1,4-, `beta-` = 1,2-。`acenaphthoquinone` は別の母体
            if from == "naphthoquinone" {
                let b = lo.as_bytes();
                let before = &lo[..i];
                let greek = [("alpha-", "1,4-naphthoquinone"), ("beta-", "1,2-naphthoquinone")].into_iter().find(|(g, _)| before.ends_with(g) && before[..i - g.len()].chars().next_back().is_none_or(|c| !c.is_ascii_alphabetic()));
                // `(1,4)naphthoquinone`, `[1,4]naphthoquinone`: 括弧のロカント
                let bracket_locants = matches!(prev, Some(')' | ']')) && before[..i - 1].rfind(['(', '[']).is_some_and(|o| {
                    let inner = &before[o + 1..i - 1];
                    !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',')
                });
                let locanted = match prev {
                    Some('-') => i < 2 || !b[i - 2].is_ascii_alphabetic(),
                    Some(c) => c.is_ascii_digit() || matches!(c, ',' | '\'') || bracket_locants,
                    None => false,
                };
                if i < last || before.ends_with("ace") || (locanted && greek.is_none()) {
                    continue;
                }
                if let Some((g, lit)) = greek {
                    pieces.push(Piece::Src(last..i - g.len()));
                    pieces.push(Piece::Lit(lit, i - g.len()));
                } else {
                    pieces.push(Piece::Src(last..i));
                    pieces.push(Piece::Lit(if prev.is_some_and(|c| c.is_ascii_alphabetic() || matches!(c, ')' | ']')) { "-1,4-naphthoquinone" } else { "1,4-naphthoquinone" }, i));
                }
                last = i + from.len();
                continue;
            }
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(to, i));
            last = i + from.len();
        }
        if !pieces.is_empty() {
            pieces.push(Piece::Src(last..t.len()));
            n = assemble(&n, &pieces);
            grams = Grams::new(&n.text);
        }
    }
    n
}

/// アルコールの陰イオンの保存名 (P-63.8.1): `methoxide` → `methanolate`, `tert-butoxide` → `2-methylpropan-2-olate`,
/// 環状のシロキサン・シラザン: 環の原子の番号の列を除き、位置番号のない置換基はケイ素に均等に付ける。
pub(super) fn cyclosiloxanes(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("cyclo") {
        return n;
    }
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // `hexamethyl-[1,3,5,2,4,6]cyclotrisiloxane`: 環の原子の番号の列は要らない
    for (k, _) in lo.match_indices("]cyclo") {
        let Some(open) = lo[..k].rfind('[') else { continue };
        let ring = lo[k + 6..].split(|c: char| !c.is_ascii_lowercase()).next().unwrap_or("");
        if open > 0 && b[open - 1] == b'-' && lo[open + 1..k].bytes().all(|c| c.is_ascii_digit() || c == b',') && (ring.contains("siloxan") || ring.contains("silazan")) {
            hits.push((open - 1, k + 1, String::new()));
        }
    }
    // `hexamethylcyclotrisilazane`, `tetraethylcyclotetrasiloxane`: 位置番号がなければケイ素に均等に付く
    const TIMES: &[(&str, usize)] = &[("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6), ("hepta", 7), ("octa", 8), ("deca", 10), ("dodeca", 12)];
    for w in lo.split(' ') {
        let Some((head, ring)) = w.split_once("cyclo") else { continue };
        if !matches!(head.trim_end_matches(|c: char| c.is_ascii_lowercase()), "") {
            continue;
        }
        let of = |s: &str| TIMES.iter().filter(|x| s.starts_with(x.0)).max_by_key(|x| x.0.len()).copied();
        let (Some((_, k)), Some((rp, size))) = (of(head), of(ring)) else { continue };
        if size < 9 && matches!(&ring[rp.len()..], "siloxane" | "silazane") && (k == size || k == 2 * size) && head.ends_with("yl") {
            let locs: Vec<String> = (1..=size).flat_map(|i| std::iter::repeat_n((2 * i).to_string(), k / size)).collect();
            let at = w.as_ptr() as usize - lo.as_ptr() as usize;
            hits.push((at, at, format!("{}-", locs.join(","))));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2-ethylhexoxide` → `2-ethylhexan-1-olate`, `triethoxide` → `tris(ethanolate)`。
pub(super) fn alkoxides(n: Normalized) -> Normalized {
    // 語尾の綴り、書き換え、前に置換基か位置番号が要るか (`pentoxide` は 5 つの酸化物)
    const STEMS: &[(&str, &str, bool)] = &[
        ("tert-but", "2-methylpropan-2-olate", false),
        ("t-but", "2-methylpropan-2-olate", false),
        ("sec-but", "butan-2-olate", false),
        ("isobut", "2-methylpropan-1-olate", false),
        ("isoprop", "propan-2-olate", false),
        ("i-prop", "propan-2-olate", false),
        ("n-prop", "propan-1-olate", false),
        ("n-but", "butan-1-olate", false),
        ("n-pent", "pentan-1-olate", false),
        ("cyclopent", "cyclopentanolate", false),
        ("cyclohex", "cyclohexanolate", false),
        ("phen", "phenolate", false),
        ("meth", "methanolate", false),
        ("eth", "ethanolate", false),
        ("prop", "propan-1-olate", false),
        ("but", "butan-1-olate", false),
        ("pent", "pentan-1-olate", true),
        ("hex", "hexan-1-olate", true),
        ("oct", "octan-1-olate", true),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // `trichloroethanol`, `trifluoroethoxide`: 位置番号がなければ 2,2,2
    for x in ["trifluoroeth", "trichloroeth", "tribromoeth"] {
        for (k, _) in lo.match_indices(x) {
            let end = k + x.len();
            if (k == 0 || matches!(b[k - 1], b' ' | b';' | b'(')) && ["anol", "oxide"].iter().any(|s| lo[end..].starts_with(s)) {
                hits.push((k, k, "2,2,2-".to_string()));
            }
        }
    }
    for (k, _) in lo.match_indices("oxide") {
        let end = k + "oxide".len();
        if b.get(end).is_some_and(|c| !matches!(c, b' ' | b')' | b']' | b'}' | b';' | b',')) {
            continue;
        }
        let Some(&(stem, to, needs)) = STEMS.iter().find(|s| lo[..k].ends_with(s.0)) else { continue };
        let at = k - stem.len();
        let word = lo[..at].rfind([' ', ';']).map_or(0, |i| i + 1);
        let before = lo[word..at].trim_start_matches(['(', '[', '{']);
        // `thioethoxide` → `ethanethiolate`
        if let Some(w) = lo[word..at].strip_suffix("thio").filter(|_| stem != "phen") {
            let to = match to.split_once("an-") {
                Some((s, l)) => format!("{s}ane-{}", l.replace("olate", "thiolate")),
                None => to.replace("anolate", "anethiolate"),
            };
            hits.push((word + w.len(), end, to));
            continue;
        }
        if needs && before.is_empty() || stem == "eth" && before.ends_with('m') {
            continue;
        }
        let times = match before.trim_end_matches('-') {
            "di" => "bis",
            "tri" => "tris",
            "tetra" => "tetrakis",
            "penta" => "pentakis",
            "hexa" => "hexakis",
            _ => "",
        };
        if !times.is_empty() {
            hits.push((at - before.len(), end, format!("{times}({to})")));
        } else if stem != "phen" {
            // `2-methyl-2-butoxide`: 位置番号は O の付く炭素
            let l = &b[..at];
            let loc = (l.len() >= word + 2 && l[l.len() - 1] == b'-' && l[l.len() - 2].is_ascii_digit()).then(|| l[l.len() - 2] as char);
            match loc.filter(|_| to.contains("an-1-olate") && !(l.len() > word + 2 && l[l.len() - 3].is_ascii_digit())) {
                Some(d) => {
                    let to = to.replace("-1-", &format!("-{d}-"));
                    // `methyl-2-butoxide` の前のハイフンも消す
                    let from = if at >= word + 3 && b[at - 3] == b'-' { at - 3 } else { at - 2 };
                    hits.push((from, end, to));
                }
                None => {
                    let dash = b[word..at].last().is_some_and(|c| c.is_ascii_lowercase()) && to.starts_with(|c: char| c.is_ascii_digit());
                    hits.push((at, end, format!("{}{to}", if dash { "-" } else { "" })));
                }
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `...-2(3H)-yliden]amine` (ドイツ語式の綴り) → ylidene。末尾の `hemihydrate`, `hemioxalate` → `hydrate (2:1)`,
/// `oxalate (2:1)`、`sesquihydrate` → `hydrate (2:3)`、`urethan` → `urethane`。
pub(super) fn misc_spellings(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = lo[i..].find("yliden") {
        let k = i + off + "yliden".len();
        if b.get(k).is_none_or(|c| !c.is_ascii_lowercase()) || lo[k..].starts_with("amin") {
            hits.push((k, k, "e".to_string()));
        }
        i = k;
    }
    if let Some(k) = lo.rfind(' ') {
        let w = &lo[k + 1..];
        if let Some(rest) = w.strip_prefix("hemi").filter(|r| r.len() > 3 && r.bytes().all(|c| c.is_ascii_lowercase())) {
            hits.push((k + 1, t.len(), format!("{rest} (2:1)")));
        } else if w == "sesquihydrate" {
            hits.push((k + 1, t.len(), "hydrate (2:3)".to_string()));
        } else if w == "urethan" {
            hits.push((t.len(), t.len(), "e".to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// 業者の綴り: `3,5-bisnitrobenzoyl` (単純な基に bis) → `3,5-dinitrobenzoyl`、
/// ChemDiv の `1-phenylazoline-2,5-dione`, `2,5-dioxoazolin-3-yl` (azoline = 2,5-dihydro-1H-pyrrole) → `1H-pyrrole-2,5-dione`,
/// `2,5-dioxo-2,5-dihydro-1H-pyrrol-3-yl`
pub(super) fn vendor_bis_azoline(n: Normalized) -> Normalized {
    const SIMPLE: &[&str] = &["nitro", "chloro", "bromo", "fluoro", "iodo", "methyl", "methoxy", "amino", "hydroxy", "cyano", "ethyl", "ethoxy"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut from = 0;
    while let Some(off) = lo[from..].find("-bis") {
        let i = from + off + 1;
        from = i + 3;
        // 前は 2 つの位置番号
        let before = &lo[..i - 1];
        let locs = before.rsplit(['(', '[', '{', ' ', '-']).next().unwrap_or("");
        let two = locs.split(',').count() == 2 && locs.split(',').all(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit() || c == b'\''));
        let rest = &lo[i + 3..];
        if two && SIMPLE.iter().any(|g| rest.starts_with(g)) && b.get(i + 3).is_some_and(|c| c.is_ascii_lowercase()) {
            hits.push((i, i + 3, "di".to_string()));
        }
    }
    // (`5,7-dioxoazolino[3,4-b]pyridin-6-yl`: 縮合の接頭語の azolino = pyrrolo)
    for (pat, rep) in [("azoline-2,5-dione", "1H-pyrrole-2,5-dione"), ("2,5-dioxoazolin-3-yl", "2,5-dioxo-2,5-dihydro-1H-pyrrol-3-yl"), ("oxoazolino[", "oxopyrrolo[")] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(pat) {
            let i = from + off;
            from = i + pat.len();
            // 語の頭か、置換基の語尾 `...yl` / 括弧・ハイフンの後 (`thiazoline`, `quinazoline` は除く)
            let ok = i == 0 || matches!(b[i - 1], b'-' | b')' | b']' | b'}' | b'(' | b'[' | b'{' | b' ') || lo[..i].ends_with("yl") || pat.starts_with("oxo") && lo[..i].ends_with("di");
            if ok {
                hits.push((i, i + pat.len(), rep.to_string()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 業者の塩 `…amide, chloride`, `…amine, bromide` (母体が中性の名前): 塩酸塩・臭化水素酸塩と同じに読む。
pub(super) fn comma_halide_salt(n: Normalized) -> Normalized {
    const ENDS: &[&str] = &["ine", "ide", "one", "ol", "ole", "ate", "ketone", "ether", "urea", "ane", "ene", "ile"];
    const NOT: &[&str] = &["phosphine", "arsine", "stibine", "silane", "borane", "stannane", "plumbane", "germane", "chloride", "bromide", "iodide", "fluoride", "ammine", "alumane", "oxide"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (w, rep) in [(", chloride", " hydrochloride"), (", bromide", " hydrobromide"), (", iodide", " hydroiodide")] {
        let Some(body) = lo.strip_suffix(w) else { continue };
        // 陽イオンの名前・多価の塩はそのまま
        if ["ium", "onia", "onio", "ylia", "(1+)", "(2+)", "ide,", "metal"].iter().any(|x| body.contains(x)) || NOT.iter().any(|x| body.ends_with(x)) || !ENDS.iter().any(|x| body.ends_with(x)) {
            return n;
        }
        // `Phosphine, …` などの倒置名 (母体が先頭の語) は別
        if body.contains(", ") {
            return n;
        }
        return replace_hits(n, &t, vec![(body.len(), lo.len(), rep.to_string())]);
    }
    n
}

/// 位置番号の決まった慣用名: `p-anisaldehyde` → `4-methoxybenzaldehyde`, `6-bromoveratraldehyde` → `6-bromo-3,4-dimethoxybenzaldehyde`,
/// `thiophene-2-aldehyde` → `thiophene-2-carbaldehyde`, `1'-hydroxy-2'-acetonaphthone` → `2-acetyl-1-hydroxynaphthalene`。
pub(super) fn trivial_carbonyls(n: Normalized) -> Normalized {
    // (名前, 開いた形)
    const T: &[(&str, &str)] = &[
        ("tolualdehyde", "methylbenzaldehyde"),
        ("anisaldehyde", "methoxybenzaldehyde"),
        ("toluonitrile", "methylbenzonitrile"),
        ("tolunitrile", "methylbenzonitrile"),
        ("anisonitrile", "methoxybenzonitrile"),
        ("tolualdoxime", "methylbenzaldehyde oxime"),
        ("anisaldoxime", "methoxybenzaldehyde oxime"),
        ("tolylaldehyde", "methylbenzaldehyde"),
    ];
    const FIXED: &[(&str, &str)] = &[
        ("o-veratraldehyde", "2,3-dimethoxybenzaldehyde"),
        ("piperonaldehyde", "1,3-benzodioxole-5-carbaldehyde"),
        ("veratraldehyde", "3,4-dimethoxybenzaldehyde"),
        ("veratronitrile", "3,4-dimethoxybenzonitrile"),
        ("syringaldehyde", "4-hydroxy-3,5-dimethoxybenzaldehyde"),
        ("mesitaldehyde", "2,4,6-trimethylbenzaldehyde"),
        ("piperonylaldehyde", "1,3-benzodioxole-5-carbaldehyde"),
        ("piperonal", "1,3-benzodioxole-5-carbaldehyde"),
        ("cuminaldehyde", "4-(propan-2-yl)benzaldehyde"),
        ("p-cresidine", "2-methoxy-5-methylaniline"),
        ("deoxybenzoin", "1,2-diphenylethanone"),
    ];
    const RING: &[&str] = &["pyridine", "thiophene", "furan", "pyrrole", "indole", "quinoline", "isoquinoline", "imidazole", "pyrazole", "thiazole", "pyrimidine", "carbazole", "naphthalene", "anthracene", "benzofuran", "benzothiophene", "benzo[b]thiophene"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["ald", "unitrile", "onitrile", "aceton", "piperon", "cresidine", "benzoin", "ylidine", "olacton", "olactam", "acrolein", "ylcarb", "ylsulfonamide", "ylsulphonamide", "benzaldoxime", "tetrahydrofuryl", "in", ")ether", "glyceryl "].iter().any(|w| lo.contains(w)) {
        return n;
    }
    let b = lo.as_bytes();
    let free = |i: usize| i == 0 || !b[i - 1].is_ascii_alphanumeric();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (name, open) in T {
        for (i, _) in lo.match_indices(name) {
            let before = &lo[..i];
            let loc = [("o-", '2'), ("m-", '3'), ("p-", '4'), ("ortho-", '2'), ("meta-", '3'), ("para-", '4'), ("2-", '2'), ("3-", '3'), ("4-", '4')].iter().find(|x| before.ends_with(x.0) && free(i - x.0.len()));
            // (`3-bromo-4-anisaldehyde`, `3-bromo-p-anisaldehyde`)
            if let Some((l, d)) = loc {
                hits.push((i - l.len(), i + name.len(), format!("{d}-{open}")));
            } else if before.is_empty() && *name == "anisaldehyde" {
                hits.push((i, i + name.len(), format!("4-{open}")));
            }
        }
    }
    for (name, open) in FIXED {
        for (i, _) in lo.match_indices(name) {
            if i > 0 && b[i - 1].is_ascii_alphabetic() && !["o", "yl", "xy"].iter().any(|x| lo[..i].ends_with(x)) || lo[..i].ends_with("iso") || *name == "piperonal" && lo[i + name.len()..].starts_with("de") {
                continue;
            }
            let sep = if i > 0 && (b[i - 1].is_ascii_alphabetic() || matches!(b[i - 1], b')' | b']')) { "-" } else { "" };
            hits.push((i, i + name.len(), format!("{sep}{open}")));
        }
    }
    for (i, _) in lo.match_indices("aldehyde") {
        // `thiophene-2-aldehyde`, `2-pyridinealdehyde`, `9-anthraldehyde`
        let before = &lo[..i];
        let bare = before.strip_suffix('-').and_then(|x| x.strip_suffix(|c: char| c.is_ascii_digit())).and_then(|x| x.strip_suffix('-'));
        let located = before.strip_suffix('-').is_none() && RING.iter().any(|r| before.strip_suffix(r).is_some_and(|x| x.len() >= 2 && x.ends_with('-') && x.as_bytes()[x.len() - 2].is_ascii_digit()));
        if bare.is_some_and(|x| RING.iter().any(|r| x.ends_with(r))) || located {
            hits.push((i, i, "carb".into()));
        }
    }
    for (i, w) in lo.match_indices("acrolein") {
        if !lo[i + w.len()..].starts_with(|c: char| c.is_ascii_alphabetic()) {
            hits.push((i, i + w.len(), "acrylaldehyde".into()));
        }
    }
    for (i, w) in lo.match_indices("-anthraldehyde") {
        hits.push((i + 1, i + w.len(), "anthracenecarbaldehyde".into()));
    }
    // `3-tetrahydrofurylmethyl` → `tetrahydrofuran-3-ylmethyl`
    for (i, w) in lo.match_indices("-tetrahydrofuryl") {
        if i > 0 && matches!(b[i - 1], b'2' | b'3') && (i == 1 || !b[i - 2].is_ascii_alphanumeric() && b[i - 2] != b',') {
            hits.push((i - 1, i + w.len(), format!("tetrahydrofuran-{}-yl", b[i - 1] as char)));
        }
    }
    // `bis(2-chloroethyl)ether`
    if (lo.starts_with("bis(") || lo.starts_with("bis[")) && lo.ends_with("ether") && matching_close(&lo[3..]).is_some_and(|q| q + 9 == lo.len()) {
        hits.push((lo.len() - 5, lo.len() - 5, " ".into()));
    }
    // `glyceryl tristearate`, `glyceryl 1,2-dipalmitate`
    if let Some(r) = lo.strip_prefix("glyceryl ").filter(|r| !r.contains(' ') && (r.starts_with("tri") || r.starts_with(|c: char| c.is_ascii_digit()))) {
        const ACIDS: &[(&str, &str)] = &[
            ("acetate", "acetyl"),
            ("butyrate", "butyryl"),
            ("caprylate", "octanoyl"),
            ("octanoate", "octanoyl"),
            ("caprate", "decanoyl"),
            ("decanoate", "decanoyl"),
            ("laurate", "lauroyl"),
            ("myristate", "myristoyl"),
            ("palmitate", "palmitoyl"),
            ("stearate", "stearoyl"),
            ("oleate", "oleoyl"),
            ("linoleate", "linoleoyl"),
            ("linolenate", "linolenoyl"),
            ("benzoate", "benzoyl"),
        ];
        if r == "trinitrate" {
            return replace_hits(n, &t, vec![(0, lo.len(), "propane-1,2,3-triyl trinitrate".into())]);
        }
        let simple = |x: &str| x.bytes().all(|c| c.is_ascii_digit() || b",-".contains(&c)) || x.ends_with("di") || x.ends_with("tri") || x.ends_with("mono");
        if let Some((h, a)) = ACIDS.iter().find_map(|(w, a)| r.strip_suffix(w).filter(|h| simple(h)).map(|h| (h, a))) {
            return replace_hits(n, &t, vec![(0, lo.len(), if h == "tri" { format!("1,2,3-tris({a})glycerol") } else { format!("{h}{a}glycerol") })]);
        }
    }
    // グリセリド: `tristearin`, `1,2-dipalmitin`, `1-stearin-2-palmitin-3-olein` → `…oylglycerol`
    const FATS: &[(&str, &str)] = &[
        ("acetin", "acetyl"),
        ("butyrin", "butyryl"),
        ("caproin", "hexanoyl"),
        ("caprylin", "octanoyl"),
        ("caprin", "decanoyl"),
        ("laurin", "lauroyl"),
        ("myristin", "myristoyl"),
        ("palmitin", "palmitoyl"),
        ("stearin", "stearoyl"),
        ("olein", "oleoyl"),
        ("elaidin", "elaidoyl"),
        ("linolein", "linoleoyl"),
        ("linolenin", "linolenoyl"),
        ("arachidin", "arachidoyl"),
        ("behenin", "behenoyl"),
    ];
    let mut out = String::new();
    let mut parts = lo.split('-').peekable();
    let (mut acyls, mut fat) = (0, true);
    while let Some(p) = parts.next() {
        let digits = !p.is_empty() && p.bytes().all(|c| c.is_ascii_digit() || c == b',');
        let word = ["tri", "di", "mono", ""].iter().find_map(|m| p.strip_prefix(m).and_then(|r| FATS.iter().find(|f| f.0 == r)).map(|f| (*m, f.1)));
        if digits {
            out.push_str(p);
        } else if let Some((m, a)) = word {
            acyls += match m {
                "tri" => 3,
                "di" => 2,
                _ => 1,
            };
            // (`tridecanoyl` は C13 の酸になる)
            out.push_str(&if m == "tri" { format!("1,2,3-tris({a})") } else { format!("{m}{a}") });
        } else {
            fat = false;
            break;
        }
        if parts.peek().is_some() {
            out.push('-');
        }
    }
    if fat && acyls <= 3 && (acyls == 3 || lo.starts_with(|c: char| c.is_ascii_digit())) {
        return replace_hits(n, &t, vec![(0, lo.len(), format!("{out}glycerol"))]);
    }
    // `alpha-chloro-2-nitrobenzaldoxime` → `N-hydroxy-2-nitrobenzenecarboximidoyl chloride`
    if let Some(core) = lo.strip_suffix("benzaldoxime") {
        for (x, ion) in [("chloro", "chloride"), ("bromo", "bromide")] {
            for pat in [format!("alpha-{x}-"), format!("alpha-{x}")] {
                let at = core.find(&pat).filter(|&i| free(i) && (pat.ends_with('-') || i + pat.len() == core.len()));
                if let Some(i) = at {
                    hits.push((i, i + pat.len(), "N-hydroxy-".into()));
                    hits.push((core.len(), lo.len(), format!("benzenecarboximidoyl {ion}")));
                    break;
                }
            }
        }
    }
    // `2,4-xylidine`
    for (i, w) in lo.match_indices("-xylidine") {
        if i >= 3 && b[i - 1].is_ascii_digit() && b[i - 2] == b',' && b[i - 3].is_ascii_digit() && (i == 3 || !b[i - 4].is_ascii_alphanumeric() && b[i - 4] != b',') {
            hits.push((i + 1, i + w.len(), "dimethylaniline".into()));
        }
    }
    // ラクトン・ラクタムの大きさを言うだけのギリシャ文字
    for (name, open) in [
        ("gamma-butyrolactone", "butyrolactone"),
        ("gamma-valerolactone", "5-methyloxolan-2-one"),
        ("delta-valerolactone", "valerolactone"),
        ("epsilon-caprolactone", "caprolactone"),
        ("beta-propiolactone", "oxetan-2-one"),
        ("beta-butyrolactone", "4-methyloxetan-2-one"),
        ("delta-valerolactam", "piperidin-2-one"),
        ("gamma-butyrolactam", "pyrrolidin-2-one"),
    ] {
        for (i, w) in lo.match_indices(name) {
            if free(i) {
                hits.push((i, i + w.len(), open.into()));
            }
        }
    }
    // `1'-hydroxy-2'-acetonaphthone`: 環の位置番号はすべてプライム付き。メチル (2 位) に付くものは読まない
    for (i, w) in lo.match_indices("acetonaphthone") {
        let st = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let pre = &lo[st..i];
        let one = pre.len() == 2 && matches!(pre, "1-" | "2-");
        if one || pre.ends_with("'-") && pre.split('-').step_by(2).filter(|x| !x.is_empty()).all(|x| x.split(',').all(|y| y.ends_with('\'') && y.len() == 2)) {
            let mut head: String = pre.replace('\'', "");
            let d = head.len() - 2;
            head.insert_str(d + 2, "acetylnaphthalene");
            hits.push((st, i + w.len(), head));
        }
    }
    // `N-phenyl-2-furylcarboxamide` → `N-phenylfuran-2-carboxamide`, `6-chloro-3-pyridylcarboxylic acid`
    const YL: &[(&str, &str)] = &[
        ("furyl", "furan"),
        ("furanyl", "furan"),
        ("thienyl", "thiophene"),
        ("thiophenyl", "thiophene"),
        ("pyridyl", "pyridine"),
        ("pyridinyl", "pyridine"),
        ("naphthyl", "naphthalene"),
        ("naphthalenyl", "naphthalene"),
        ("quinolyl", "quinoline"),
        ("quinolinyl", "quinoline"),
        ("isoquinolyl", "isoquinoline"),
        ("indolyl", "indole"),
        ("pyrazinyl", "pyrazine"),
        ("pyrimidinyl", "pyrimidine"),
        ("thiazolyl", "thiazole"),
        ("piperidinyl", "piperidine"),
        ("piperidyl", "piperidine"),
        ("pyrrolidinyl", "pyrrolidine"),
        ("pyrazolyl", "pyrazole"),
    ];
    for tail in ["carboxamide", "carboxylic", "carbonitrile", "carboxylate", "carbohydrazide", "carbaldehyde", "carboxaldehyde", "carbothioamide", "carboxamidine", "sulfonamide", "sulphonamide"] {
        for (i, w) in lo.match_indices(tail) {
            // 語の終わりにあるもの (`…carboxamido` は接頭語)
            if lo[i + w.len()..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                continue;
            }
            // `N-phenylpyridin-3-ylcarboxamide` → `N-phenylpyridine-3-carboxamide`
            if let Some(st) = lo[..i].strip_suffix("-yl").map(|x| x.trim_end_matches(|c: char| c.is_ascii_digit())).and_then(|x| x.strip_suffix('-')) {
                let word = st.rsplit(|c: char| !c.is_ascii_lowercase()).next().unwrap_or("");
                let ring = ["pyridin", "furan", "thiophen", "naphthalen", "quinolin", "piperidin", "pyrrolidin", "pyrazol", "imidazol", "thiazol", "oxazol", "indol", "pyrimidin", "pyrazin", "benzofuran", "pyran", "indazol", "triazol",
                    "morpholin", "piperazin", "azolidin", "oxolan", "thiolan", "thiadiazol", "oxadiazol", "imidazolin", "pyrazolin", "tetrazol", "isothiazol", "pyrrol", "pyridazin",
                    "quinoxalin", "quinazolin", "phthalazin", "cinnolin", "naphthyridin", "phenothiazin", "phenoxazin", "xanthen", "chromen", "chroman", "chromane", "acridin", "carbazol",
                    "purin", "indolizin", "azetidin", "azepan", "indolin", "dioxolan", "dioxan", "oxan", "thian", "fluoren", "anthracen", "inden", "indan", "imidazolidin", "pyrazolidin"].iter().any(|r| word.ends_with(r));
                let on_n = st[..st.len() - word.len()].ends_with("n-") && !word.contains("yl");
                if ring && !on_n {
                    let e = if ["furan", "pyran", "chroman", "indan", "dioxan", "chromane"].iter().any(|x| word.ends_with(x)) { "" } else { "e" };
                    hits.push((st.len(), i, format!("{e}{}-", &lo[st.len()..i - 3])));
                }
                continue;
            }
            let Some((yl, ring)) = YL.iter().filter(|x| lo[..i].ends_with(x.0)).max_by_key(|x| x.0.len()) else { continue };
            let k = i - yl.len();
            if k < 2 || b[k - 1] != b'-' || !b[k - 2].is_ascii_digit() || k > 2 && !matches!(b[k - 3], b'-' | b' ') {
                continue;
            }
            // (`N-3-pyridylcarboxamide` は窒素の置換基)
            if k >= 4 && b[k - 4] == b'n' && (k == 4 || !b[k - 5].is_ascii_alphabetic()) {
                continue;
            }
            // (前の置換基の後のハイフンを取る。`N-` のような位置番号の後では残す)
            let drop = k >= 4 && b[k - 3] == b'-' && (matches!(b[k - 4], b')' | b']' | b'}') || k >= 5 && b[k - 4].is_ascii_lowercase() && b[k - 5].is_ascii_lowercase());
            hits.push((if drop { k - 3 } else { k - 2 }, i, format!("{ring}-{}-", b[k - 2] as char)));
        }
    }
    // `N-phenylcyclohexylcarboxamide` → `N-phenylcyclohexanecarboxamide`, `adamantanylcarboxamide`
    for (yl, ring) in [
        ("cyclopropylcarboxamide", "cyclopropanecarboxamide"),
        ("cyclobutylcarboxamide", "cyclobutanecarboxamide"),
        ("cyclopentylcarboxamide", "cyclopentanecarboxamide"),
        ("cyclohexylcarboxamide", "cyclohexanecarboxamide"),
        ("cycloheptylcarboxamide", "cycloheptanecarboxamide"),
        ("adamantanylcarboxamide", "adamantane-1-carboxamide"),
        ("1-adamantylcarboxamide", "adamantane-1-carboxamide"),
        ("2-adamantylcarboxamide", "adamantane-2-carboxamide"),
    ] {
        for (i, w) in lo.match_indices(yl) {
            // (`N-cyclohexylcarboxamide` は N の置換基)
            if lo[..i].ends_with("n-") || lo[..i].ends_with("di") || lo[i + w.len()..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                continue;
            }
            let st = if w.as_bytes()[0].is_ascii_digit() && i >= 2 && b[i - 1] == b'-' && !b[i - 2].is_ascii_digit() { i - 1 } else { i };
            hits.push((st, i + w.len(), ring.into()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// CAS の `alpha,alpha,alpha-trifluoro-m-toluidine`, `-p-toluic acid`, `-m-tolyl`: トルエンのメチルの α 位の置換 →
/// `3-(trifluoromethyl)aniline`, `4-(trifluoromethyl)benzoic acid`, `3-(trifluoromethyl)phenyl`
pub(super) fn alpha_trihalo_toluene(n: Normalized) -> Normalized {
    const STEMS: &[(&str, &str)] = &[
        ("toluidine", "aniline"),
        ("toluidino", "anilino"),
        ("toluic acid", "benzoic acid"),
        ("toluate", "benzoate"),
        ("toluoyl", "benzoyl"),
        ("toluamide", "benzamide"),
        ("toluamido", "benzamido"),
        ("tolualdehyde", "benzaldehyde"),
        ("tolunitrile", "benzonitrile"),
        ("toluonitrile", "benzonitrile"),
        ("tolyl", "phenyl"),
        ("cresol", "phenol"),
        // (spelling_variants の後: `3-methylaniline`)
        ("methylbenzonitrile", "benzonitrile"),
        ("methylaniline", "aniline"),
        ("methylanilino", "anilino"),
        ("methylphenyl", "phenyl"),
        ("methylphenol", "phenol"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // `alpha-(propylthio)-`, `alpha-chloro-`, `alpha,alpha-bis(4-hydroxyphenyl)-`, `alpha-piperidino-`:
    // メチルの α 位の置換基 → `[(propylthio)methyl]`, `(chloromethyl)`, `[bis(4-hydroxyphenyl)methyl]`。(接頭語, 括弧なしの中身)
    let mut singles: Vec<(String, String)> = Vec::new();
    {
        let lb = lo.as_bytes();
        let mut k = 0;
        while let Some(off) = lo[k..].find("alpha") {
            let i = k + off;
            k = i + 5;
            let lead = i == 0 || matches!(lb[i - 1], b'-' | b'(' | b'[' | b' ');
            // (`N-alpha-naphthyl-m-toluidine` の α は環の位置)
            if !lead || lo[..i].ends_with("n-") {
                continue;
            }
            let mut w0 = k;
            let mut count = 1;
            while lo[w0..].starts_with(",alpha") {
                w0 += 6;
                count += 1;
            }
            if !lo[w0..].starts_with('-') || count > 2 {
                continue;
            }
            w0 += 1;
            k = w0;
            let r = &t[w0..];
            let bis = if count == 2 && lo[w0..].starts_with("bis(") { 3 } else { 0 };
            let (g, rep) = if r[bis..].starts_with('(') {
                let Some(c) = matching_close(&r[bis..]) else { continue };
                if r.as_bytes().get(bis + c + 1) != Some(&b'-') || (count == 2) != (bis > 0) {
                    continue;
                }
                (&r[..bis + c + 1], r[..bis + c + 1].to_string())
            } else {
                let e = r.find('-').unwrap_or(0);
                let w = &r[..e];
                let wl = w.to_ascii_lowercase();
                const SMALL: &[&str] = &["chloro", "bromo", "fluoro", "iodo", "hydroxy", "methoxy", "ethoxy", "amino", "cyano", "phenyl", "methyl", "ethyl", "mercapto", "nitro"];
                if e == 0 || !w.bytes().all(|c| c.is_ascii_alphabetic()) {
                    continue;
                }
                let small = SMALL.contains(&wl.as_str());
                if count == 2 {
                    if !wl.strip_prefix("di").is_some_and(|x| SMALL.contains(&x)) {
                        continue;
                    }
                    (w, wl)
                } else if small {
                    (w, wl)
                } else if w.len() > 5 && ["yl", "oxy", "amino", "ylthio", "imino", "ino", "azo"].iter().any(|x| wl.ends_with(x)) && !wl.starts_with("hydro") {
                    (w, format!("({wl})"))
                } else {
                    continue;
                }
            };
            let full = format!("{}{}-", &lo[i..w0], g.to_ascii_lowercase());
            if !singles.iter().any(|x| x.0 == full) {
                singles.push((full, rep));
            }
        }
    }
    let fixed = [("alpha,alpha,alpha-trifluoro-".to_string(), "trifluoro".to_string()), ("alpha,alpha,alpha-trichloro-".to_string(), "trichloro".to_string())];
    // (接頭語の範囲, 母体の範囲, 中身, 位置, 母体)
    let mut cands: Vec<(usize, usize, usize, usize, String, &str, &str)> = Vec::new();
    for (pre, hal) in fixed.iter().chain(singles.iter()) {
        let pre = pre.as_str();
        let mut from = 0;
        while let Some(off) = lo[from..].find(pre) {
            let i = from + off;
            from = i + pre.len();
            // 間に別の接頭語があってもよい (CAS の倒置 `6-chloro-alpha,alpha,alpha-trifluoro-N-(...)-m-toluidine`)
            let lb = lo.as_bytes();
            let mut depth = 0i32;
            let mut p = from;
            let mut at = None;
            while p < lo.len() {
                match lb[p] {
                    b'(' | b'[' | b'{' => depth += 1,
                    b')' | b']' | b'}' => {
                        depth -= 1;
                        if depth < 0 {
                            break;
                        }
                    }
                    b' ' if depth == 0 => break,
                    _ => {}
                }
                if depth == 0 && (p == from || lb[p - 1] == b'-') && lb.get(p + 1) == Some(&b'-') && b"ompOMP234".contains(&lb[p]) && STEMS.iter().any(|(s, _)| lo[p + 2..].starts_with(s)) {
                    at = Some(p);
                    break;
                }
                p += 1;
            }
            let Some(p) = at else { continue };
            let r = &lo[p..];
            let pos = match r.as_bytes().first() {
                Some(b'o') => "2",
                Some(b'm') => "3",
                Some(b'p') => "4",
                Some(b'2') => "2",
                Some(b'3') => "3",
                Some(b'4') => "4",
                _ => continue,
            };
            if r.as_bytes().get(1) != Some(&b'-') {
                continue;
            }
            let Some(&(stem, rep)) = STEMS.iter().find(|(s, _)| r[2..].starts_with(s)) else { continue };
            let end = p + 2 + stem.len();
            // (`alpha-benzyl-4-methylphenylacetic acid` の α は酢酸の側)
            if stem.starts_with("methyl") && lb.get(end).is_some_and(u8::is_ascii_alphabetic) {
                continue;
            }
            cands.push((i, from, p, end, hal.clone(), pos, rep));
        }
    }
    // 同じ母体を 2 つの接頭語が指す (`alpha-bromo-alpha-methyl-p-tolyl`): `[(bromo)(methyl)methyl]`
    for (k, c) in cands.iter().enumerate() {
        if cands.iter().any(|d| d.0 != c.0 && d.0 < c.1 && c.0 < d.1) {
            continue;
        }
        let same: Vec<_> = cands.iter().filter(|d| d.2 == c.2).collect();
        if same.len() > 2 {
            continue;
        }
        hits.push((c.0, c.1, String::new()));
        if cands[..k].iter().any(|d| d.2 == c.2) {
            continue;
        }
        let inner = if same.len() == 1 {
            c.4.clone()
        } else {
            same.iter().map(|d| if d.4.starts_with('(') || d.4.starts_with("bis(") { d.4.clone() } else { format!("({})", d.4) }).collect()
        };
        hits.push((c.2, c.3, format!("{}-[{inner}methyl]{}", c.5, c.6)));
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `1,2,3,6-tetrahydrophthalimide`, `3,4-dibromohexahydrophthalimide`: フタル酸の番号 (1, 2 がカルボニルの付く炭素) を
/// イソインドールの番号に直す (1 → 7a, 2 → 3a, 3..6 → 4..7)。番号のない hexahydro は 3a,4,5,6,7,7a、tetrahydro は 3a,4,7,7a
pub(super) fn hydrophthalimide_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let lb = lo.as_bytes();
    let map = |x: &str| -> Option<&'static str> {
        Some(match x {
            "1" => "7a",
            "2" => "3a",
            "3" => "4",
            "4" => "5",
            "5" => "6",
            "6" => "7",
            _ => return None,
        })
    };
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (stem, def) in [("tetrahydrophthalimid", "3a,4,7,7a"), ("hexahydrophthalimid", "3a,4,5,6,7,7a"), ("dihydrophthalimid", "")] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let k = from + off;
            from = k + stem.len();
            // 語の頭
            let mut depth = 0i32;
            let mut s0 = 0;
            for i in (0..k).rev() {
                match lb[i] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => {
                        s0 = i + 1;
                        break;
                    }
                    b'(' | b'[' | b'{' => depth -= 1,
                    b' ' if depth == 0 => {
                        s0 = i + 1;
                        break;
                    }
                    _ => {}
                }
            }
            // 深さ 0 の位置番号の列を直す
            let mut local: Vec<(usize, usize, String)> = Vec::new();
            let mut hydro_locs = false;
            let mut depth = 0i32;
            let mut i = s0;
            let mut ok = true;
            while i < k {
                match lb[i] {
                    b'(' | b'[' | b'{' => depth += 1,
                    b')' | b']' | b'}' => depth -= 1,
                    _ => {}
                }
                let lead = i == s0 || matches!(lb[i - 1], b'-' | b'(' | b'[');
                if depth == 0 && lead && lb[i].is_ascii_digit() {
                    let mut j = i;
                    while j < k && (lb[j].is_ascii_digit() || lb[j] == b',') {
                        j += 1;
                    }
                    if lb.get(j) == Some(&b'-') {
                        let mapped: Option<Vec<&str>> = lo[i..j].split(',').map(map).collect();
                        let Some(mut m) = mapped else {
                            ok = false;
                            break;
                        };
                        if j + 1 == k {
                            hydro_locs = true;
                            m.sort_by_key(|x| (x.trim_end_matches('a').parse::<u32>().unwrap_or(0), x.len()));
                        }
                        local.push((i, j, m.join(",")));
                    }
                    i = j;
                    continue;
                }
                i += 1;
            }
            if !ok {
                continue;
            }
            if !hydro_locs {
                if def.is_empty() {
                    continue;
                }
                let sep = if k == s0 || lb[k - 1] == b'-' || lb[k - 1] == b'(' { "" } else { "-" };
                local.push((k, k, format!("{sep}{def}-")));
            }
            hits.extend(local);
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `4-nitrophthalimide`, `(4-bromo-1,8-naphthalimido)`: 環の置換基の番号はフタル酸・ナフタレンの番号
/// (フタルイミドの 3..6 はイソインドールの 4..7、ナフタルイミドの 2..7 はベンゾ[de]イソキノリンの 4..9)。
/// `5,6-dichlorophthalimide` のように、その番号では最小にならないものはイソインドールの番号のまま。
pub(super) fn phthalimide_locants(n: Normalized) -> Normalized {
    const SIMPLE: &[&str] = &[
        "nitro", "amino", "hydroxy", "methoxy", "ethoxy", "methyl", "ethyl", "tert-butyl", "t-butyl", "trifluoromethyl", "chloro", "bromo", "fluoro", "iodo",
        "cyano", "carboxy", "acetamido", "phenyl", "phenoxy", "dimethylamino", "diethylamino", "methylamino", "ethylamino", "butylamino", "piperidino",
        "morpholino", "hydrazino", "mercapto", "azido", "sulfo", "acetoxy", "formyl", "ethynyl", "vinyl",
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let lb = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("phthalimid") {
        let naph = lo[..k].ends_with("na");
        let k = if naph { k - 2 } else { k };
        if ["tere", "iso", "homo", "hydro", "thio"].iter().any(|x| lo[..k].ends_with(x)) {
            continue;
        }
        let end = k + if naph { 12 } else { 10 };
        // 名前の終わりの `phthalimide` か、括弧の中がそれだけの `(...phthalimido)`
        let prefix = lb.get(end) == Some(&b'o');
        let mut depth = 0i32;
        let mut s0 = 0;
        for i in (0..k).rev() {
            match lb[i] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' | b' ' if depth == 0 => {
                    s0 = i + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                _ => {}
            }
        }
        let closed = s0 > 0 && lb[s0 - 1] != b' ' && matches!(lb.get(end + 1), Some(b')' | b']' | b'}'));
        // `1,8-naphthalimide` の 1,8 はカルボニルの位置
        let peri = naph && lo[s0..k].ends_with("1,8-");
        if peri {
            hits.push((k - 4, k, String::new()));
        }
        if prefix && !closed || !prefix && lb.get(end) != Some(&b'e') {
            continue;
        }
        let stop = if peri { k - 4 } else { k };
        let mut toks: Vec<(usize, usize, Vec<u32>)> = Vec::new();
        let mut ok = true;
        let mut depth = 0i32;
        let mut i = s0;
        while i < stop {
            match lb[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            if depth != 0 || !lb[i].is_ascii_digit() || i > s0 && lb[i - 1].is_ascii_alphanumeric() {
                i += 1;
                continue;
            }
            let mut j = i;
            while j < stop && (lb[j].is_ascii_digit() || lb[j] == b',') {
                j += 1;
            }
            let locs: Option<Vec<u32>> = lo[i..j].split(',').map(|x| x.parse().ok()).collect();
            let (Some(locs), Some(b'-')) = (locs, lb.get(j)) else {
                ok = false;
                break;
            };
            // 置換基は簡単な基か括弧の基で、次は `-` か母体
            let mut a = j + 1;
            for m in ["di", "tri", "tetra", "bis"] {
                if locs.len() > 1 && lo[a..stop].starts_with(m) {
                    a += m.len();
                    break;
                }
            }
            let e = if matches!(lb.get(a), Some(b'(' | b'[' | b'{')) {
                let mut d = 0i32;
                (a..stop).find(|&x| {
                    match lb[x] {
                        b'(' | b'[' | b'{' => d += 1,
                        b')' | b']' | b'}' => d -= 1,
                        _ => {}
                    }
                    d == 0
                }).map(|x| x + 1)
            } else {
                SIMPLE.iter().filter(|x| lo[a..stop].starts_with(**x)).map(|x| a + x.len()).find(|&e| e == stop || lb[e] == b'-')
            };
            // (`3-iodo-benzylphthalimide`, `4-(...)-butylphthalimide` の番号は環のものではない)
            let next_ok = |e: usize| {
                e == stop
                    || lb[e] == b'-'
                        && (e + 1 == stop || lb[e + 1].is_ascii_digit() || matches!(lb[e + 1], b'(' | b'[' | b'{') || lo[e + 1..].starts_with("n-"))
            };
            let Some(e) = e.filter(|&e| next_ok(e)) else {
                ok = false;
                break;
            };
            toks.push((i, j, locs));
            i = e;
        }
        let mut all: Vec<u32> = toks.iter().flat_map(|x| x.2.iter().copied()).collect();
        all.sort_unstable();
        let (a, b, add) = if naph { (2, 7, 2) } else { (3, 6, 1) };
        if !ok || all.is_empty() || all.iter().any(|x| !(a..=b).contains(x)) {
            continue;
        }
        let mut flip: Vec<u32> = all.iter().map(|x| a + b - x).collect();
        flip.sort_unstable();
        if !naph && flip < all {
            continue;
        }
        // `2-(4-nitrophthalimido)acetic acid`: 括弧の中では接頭語の形で書く
        if prefix {
            let core = if naph { "1,3-dioxobenzo[de]isoquinolin-2-yl" } else { "1,3-dioxoisoindol-2-yl" };
            hits.push((k, end + 1, format!("{}{core}", if lb[stop - 1] == b'-' { "" } else { "-" })));
        }
        for (i, j, locs) in toks {
            hits.push((i, j, locs.iter().map(|x| (x + add).to_string()).collect::<Vec<_>>().join(",")));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `n,n'-diethyl-p-phenylphosphonic diamide`, `p,p-diphenylphosphinic amide`: アミドの P のロカントの小文字
pub(super) fn p_amide_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for tail in ["phosphonic-diamide", "phosphonothioic-diamide", "phosphinic-amide", "phosphinothioic-amide"] {
        for (e, _) in lo.match_indices(tail) {
            let Some(k) = t[..e].rfind("p-") else { continue };
            // `p,p-`, `n,n',p-`
            let st = t[..k].after_last(|c: char| !matches!(c, ',' | '\'' | 'n' | 'N' | 'p'));
            let lead = st == 0 || matches!(t.as_bytes()[st - 1], b'-' | b' ' | b'(');
            // 基の名前が続くところまで (`p-tolyl` は 4-メチルフェニル)
            if !lead || t[k + 2..e].contains(['-', ' ', '(']) || lo[k..].starts_with("p-tolyl") {
                continue;
            }
            hits.push((st, k + 1, t[st..k + 1].to_ascii_uppercase()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `cyclohexylmethylphosphinic acid`, `tert-butylphenylphosphinate`: P の二置換の酸の前の 2 つの基は
/// 両方 P のもの (PubChem)。環・枝分かれの基の後の methyl/ethyl/phenyl を括弧で分ける
pub(super) fn p_acid_pair(n: Normalized) -> Normalized {
    const FIRST: &[&str] = &["cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl", "tert-butyl", "isobutyl", "isopropyl", "sec-butyl", "benzyl"];
    const SECOND: &[&str] = &["methyl", "ethyl", "phenyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for acid in ["phosphinic", "phosphinate", "phosphinous", "phosphinite", "phosphinothio", "phosphinodithio"] {
        for (p, _) in lo.match_indices(acid) {
            for s in SECOND {
                let Some(sp) = p.checked_sub(s.len()).filter(|&q| lo[q..p] == **s) else { continue };
                let Some(f) = FIRST.iter().find(|f| lo[..sp].ends_with(**f)) else { continue };
                let fst = sp - f.len();
                // 語の始まり (`2-` などのロカントや他の接頭語が前に付くものは除く)
                if fst > 0 && !matches!(lo.as_bytes()[fst - 1], b' ' | b'(' | b'[') {
                    continue;
                }
                return assemble(&n, &[Piece::Src(0..sp), Piece::Lit("(", sp), Piece::Src(sp..p), Piece::Lit(")", p), Piece::Src(p..t.len())]);
            }
        }
    }
    n
}

/// 縮合記述子の区切りの点 `pyrrolo[2.3-d]pyrimidine`, `imidazo(1.2-a)pyridine` → `[2,3-d]`
pub(super) fn fusion_locant_dots(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for i in 1..b.len().saturating_sub(4) {
        // `o[2.3-d]`: 縮合接頭語の o の直後の括弧で、数字 . 数字 - 文字
        if matches!(b[i], b'[' | b'(') && b[i - 1] == b'o' && b[i + 1].is_ascii_digit() && b[i + 2] == b'.' && b[i + 3].is_ascii_digit() && b.get(i + 4) == Some(&b'-') && b.get(i + 5).is_some_and(|c| c.is_ascii_lowercase()) {
            hits.push((i + 2, i + 3, ",".to_string()));
        }
    }
    // 点で区切ったロカントの並び `1.2.4-triazolo`, `6.7-dimethyl` (1 桁の数字だけ。小数 `0.5` は数字の後に - と文字が来ない)
    let mut i = 0;
    while i < b.len() {
        let boundary = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if boundary && b[i].is_ascii_digit() {
            let mut j = i + 1;
            let mut dots = Vec::new();
            while j + 1 < b.len() && b[j] == b'.' && b[j + 1].is_ascii_digit() && !b.get(j + 2).is_some_and(|c| c.is_ascii_digit()) {
                dots.push(j);
                j += 2;
            }
            if !dots.is_empty() && b.get(j) == Some(&b'-') && b.get(j + 1).is_some_and(|c| c.is_ascii_alphabetic()) && !hits.iter().any(|h: &(usize, usize, String)| dots.contains(&h.0)) {
                hits.extend(dots.iter().map(|&d| (d, d + 1, ",".to_string())));
            }
            i = j;
        } else {
            i += 1;
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 続けて書いたエステル `ethylester`, `tert-butylester`, `acid-propargylester` → `ethyl ester`
/// (語末の -ylester だけ。前が `acid-` なら区切りを空白に)
pub(super) fn glued_alkyl_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for (p, _) in lo.match_indices("ylester") {
        let e = p + 7;
        // 語末 (空白・終わり・`,`)。`ylesters` などは除く
        if e < b.len() && !matches!(b[e], b' ' | b',' | b';' | b')') {
            continue;
        }
        // 前に語幹がある (`yl` だけの語ではない)
        if p < 2 || !b[p - 1].is_ascii_alphanumeric() && b[p - 1] != b')' {
            continue;
        }
        hits.push((p + 2, p + 2, " ".to_string()));
        // `acid-propargylester`: 酸の語とエステルの語の間のハイフン
        let ws = lo[..p].rfind([' ', '-']).unwrap_or(0);
        if lo[..ws].ends_with("acid") && b.get(ws) == Some(&b'-') {
            hits.push((ws, ws + 1, " ".to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `Benzo(B)Fluoranthene`, `5,7-Dimethyl(1,2,4)Triazolo(4,3-A)Pyrimidine` (PubChem の Title Case):
/// 縮合の文字 `(4,3-A)` を小文字にし、括弧の直後の大文字で始まる語も小文字にする
pub(super) fn title_case_fusion(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut fusion = false;
    for i in 1..b.len() {
        // `(B)` / `(4,3-A)` / `[2,3-D]`: 前が文字で、中が [数字,]- と 1 文字の大文字
        if matches!(b[i], b'(' | b'[') && b[i - 1].is_ascii_lowercase() {
            let Some(j) = b[i + 1..].iter().position(|c| matches!(c, b')' | b']')).map(|x| x + i + 1) else { continue };
            let inner = &b[i + 1..j];
            let (loc, letter) = inner.split_at(inner.len().saturating_sub(1));
            // (`Phe(4-F)` のフッ素は除く: 縮合の文字の後には環の名前が続き、ロカントは 2 つ以上)
            let ring_next = b.get(j + 1).is_some_and(u8::is_ascii_alphabetic);
            if ring_next && letter.len() == 1 && (b'A'..=b'M').contains(&letter[0]) && !matches!(letter[0], b'F' | b'H' | b'I' | b'K') && (loc.is_empty() || loc.ends_with(b"-") && loc.contains(&b',') && loc[..loc.len() - 1].iter().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\''))) {
                hits.push((j - 1, j, (letter[0] as char).to_ascii_lowercase().to_string()));
                fusion = true;
            }
        }
    }
    if !fusion {
        return n;
    }
    // 括弧の直後の `Fluoranthene`, `Triazolo`, `Pyrimidine`
    for i in 1..b.len() {
        if matches!(b[i - 1], b')' | b']') && b[i].is_ascii_uppercase() && b.get(i + 1..i + 4).is_some_and(|w| w.iter().all(u8::is_ascii_lowercase)) {
            hits.push((i, i + 1, (b[i] as char).to_ascii_lowercase().to_string()));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `3-P-Tolyl-1h-Pyrazolo...`, `M-Chlorophenyl` (PubChem の Title Case): 大文字の語が続く `P-`/`M-` は
/// パラ・メタ (`P-` はリンの化合物でなければ)
pub(super) fn title_case_para_meta(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let phos = t.to_ascii_lowercase().contains("phosph");
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..b.len().saturating_sub(5) {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ');
        if lead && (b[i] == b'M' || b[i] == b'P' && !phos) && b[i + 1] == b'-' && b[i + 2].is_ascii_uppercase() && b[i + 3..i + 6].iter().all(u8::is_ascii_lowercase) {
            hits.push((i, i + 1, (b[i] as char).to_ascii_lowercase().to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `6-chloro-s-triazolo[4,3-b]pyridazine` (symmetric = 1,2,4), `1H-v-Triazolo(4,5-d)` (vicinal = 1,2,3),
/// `as-triazino` (1,2,4), `s-triazino` (1,3,5): 縮合接頭語の古い記号
pub(super) fn sym_triazolo(n: Normalized) -> Normalized {
    const MAP: &[(&str, &str)] = &[
        ("as-triazino", "[1,2,4]triazino"),
        ("s-triazino", "[1,3,5]triazino"),
        ("s-triazolo", "[1,2,4]triazolo"),
        ("v-triazolo", "[1,2,3]triazolo"),
        // 母体の `[5,1-c]-s-triazole`
        ("s-triazol", "1,2,4-triazol"),
        ("v-triazol", "1,2,3-triazol"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ');
        let hit = MAP.iter().find(|(f, _)| lead && lo[i..].starts_with(f));
        // (`[3,2-e]-s-triazolo`: 縮合接頭語の間のハイフンは消す)
        let dash = i >= 2 && b[i - 1] == b'-' && matches!(b[i - 2], b']' | b')') && hit.is_some_and(|h| h.1.starts_with('['));
        // (`bis-triazolo`: 前の語が `bi` で終わる `s-` は除く)
        if let Some(&(f, mut to)) = hit.filter(|_| !lo[..i].ends_with("bi")) {
            // CAS の `s-Triazole-2-thiol, 1-phenyl-`: 2 位が炭素の番号付け (1,3,4)
            if to == "1,2,4-triazol" && ["e-2-", "-2-"].iter().any(|x| lo[i + f.len()..].starts_with(x)) {
                to = "1,3,4-triazol";
            }
            hits.push((if dash { i - 1 } else { i }, i + f.len(), to.to_string()));
            i += f.len();
        } else {
            i += 1;
        }
    }
    replace_hits(n, &t, hits)
}

/// `S-Allyl-N,N-diethyldithiocarbamate`, `S-(4-Chlorobenzyl)-N,N-dimethylthiocarbamate`: エステルの基と
/// 酸の N- の間のハイフン → 空白 (`S-allyl N,N-diethyldithiocarbamate`)
pub(super) fn glued_s_ester_carbamate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    if !(b.len() > 4 && matches!(b[0], b'S' | b'O') && b[1] == b'-') || lo.contains(' ') {
        return n;
    }
    if !["carbamate", "carbamothioate", "carbamodithioate"].iter().any(|w| lo.ends_with(w)) {
        return n;
    }
    if lo.contains("glucopyranos") {
        return n;
    }
    let mut depth = 0i32;
    for i in 2..b.len() - 2 {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && b[i + 1] == b'N' && matches!(b[i + 2], b',' | b'-') && (matches!(b[i - 1], b')' | b']') || b[i - 1].is_ascii_lowercase() && lo[..i].ends_with("yl")) => {
                return replace_hits(n, &t, vec![(i, i + 1, " ".to_string())]);
            }
            _ => {}
        }
    }
    n
}

/// `O-isobutyl N-methylthiocarbamate`: O-エステルの thiocarbamate は C=S (`N-(methylthio)` と読まない)
pub(super) fn o_ester_thiocarbamate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !t.starts_with("O-") || !lo.ends_with("thiocarbamate") || lo.ends_with("dithiocarbamate") {
        return n;
    }
    let e = t.len() - "thiocarbamate".len();
    // (`N-methyl`, `benzoyl(phenyl)` の後、または単独の語)
    if !(lo[..e].ends_with("yl") || lo[..e].ends_with([')', ']', '}', ' '])) {
        return n;
    }
    replace_hits(n, &t, vec![(e, t.len(), "carbamothioate".to_string())])
}

/// `Ethyl chloromethane sulfonate`, `1-propane sulfonate`: 母体の水素化物とスルホン酸の語の間の空白を除く
pub(super) fn spaced_ane_sulfonate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for w in [" sulfonate", " sulphonate", " sulfonic acid"] {
        for (k, _) in lo.match_indices(w) {
            let end = k + w.len();
            if !(end == lo.len() || lo[end..].starts_with([' ', ',', ';', ')'])) {
                continue;
            }
            if ["ane", "ene"].iter().any(|e| lo[..k].ends_with(e)) && !lo[..k].ends_with(" ene") {
                hits.push((k, k + 1, String::new()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `4,5,6,7-Tetrahydro(2H)benzotriazole`, `1,2,4,5,7,8-Hexachloro(9H)xanthene` (PubChem): 括弧の指示水素が環の名前の
/// 直前にある (重水素の `(2H)` ではない) → `...tetrahydro-2H-benzotriazole`
pub(super) fn parenthesized_indicated_h(n: Normalized) -> Normalized {
    const RING: &[&str] = &["benz", "pyr", "xanth", "quinol", "isoquinol", "indol", "indaz", "furan", "thiophen", "naphth", "chromen", "purin", "imidazol", "triazol", "tetrazol", "carbazol", "acridin", "phenanthr", "anthrac", "fluoren", "azepin", "diazepin", "thiazin", "oxazin", "pteridin", "inden", "azulen"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    // `4,4-dimethyl-[4H]-1,3-benzodioxin` (`[2H]`, `[3H]` は同位体)
    for (k, w) in t.match_indices("H]-") {
        let d = t[..k].rfind('[').map_or(k, |x| x + 1);
        let num = &t[d..k];
        if !num.is_empty() && num.bytes().all(|c| c.is_ascii_digit()) && !matches!(num, "2" | "3") && (d == 1 || matches!(b[d - 2], b'-' | b' ' | b'(')) && b.get(k + w.len()).is_some_and(|c| c.is_ascii_alphanumeric()) {
            hits.push((d - 1, k + w.len(), format!("{num}H-")));
        }
    }
    while i < b.len() {
        if b[i] != b'(' || !(i == 0 || b[i - 1].is_ascii_lowercase()) {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j == i + 1 || b.get(j) != Some(&b'H') || b.get(j + 1) != Some(&b')') || !RING.iter().any(|r| lo[j + 2..].starts_with(r)) {
            i += 1;
            continue;
        }
        let ih = &t[i + 1..j + 1];
        hits.push((i, j + 2, if i == 0 { format!("{ih}-") } else { format!("-{ih}-") }));
        i = j + 2;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-methyl-4-toluenesulfonamide`, `(4-toluenesulfonyl)amino` → `toluene-4-sulfon...` (ロカントの並びの一部は除く)
pub(super) fn numbered_toluenesulfon(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("-toluenesulfon") {
        if k == 0 || !matches!(b[k - 1], b'2' | b'3' | b'4') {
            continue;
        }
        let d = k - 1;
        if d > 0 && !matches!(b[d - 1], b'-' | b'(' | b'[' | b' ') {
            continue;
        }
        hits.push((d, k + "-toluenesulfon".len(), format!("toluene-{}-sulfon", b[d] as char)));
    }
    replace_hits(n, &t, hits)
}

/// `2-Phenylphenanthridinone` = 2-phenylphenanthridin-6(5H)-one (`6(5H)-phenanthridinone` はそのまま)
pub(super) fn bare_phenanthridinone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (k, _) in lo.match_indices("phenanthridinone") {
        if lo[..k].ends_with(")-") || lo[..k].ends_with("-") && lo[..k].trim_end_matches('-').ends_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let end = k + "phenanthridinone".len();
        if lo[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        hits.push((k, end, "phenanthridin-6(5H)-one".to_string()));
    }
    replace_hits(n, &t, hits)
}

/// `2-Amino-3-hydroxypropanoic acid chloride`, `2-Hydroxy-3-pyridin-2-ylpropanoic acid chloride` (PubChem):
/// 塩基性の窒素 (amino, azonia, imidazol, pyridin-) のある酸の `acid chloride` は酸ハロゲン化物ではなく塩
/// (酸 + 塩化物イオン)。`acid;chloride` にして `oic acid chloride` = `oyl chloride` の書き換えを避ける
pub(super) fn amine_acid_chloride_salt(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = [" acid chloride", " acid bromide", " acid iodide"].iter().find_map(|w| lo.strip_suffix(w).map(|x| x.len())) else { return n };
    let head = &lo[..k];
    let b = head.as_bytes();
    // 遊離の amino (`2-amino`, `(2-aminophenyl)`, `methylamino)`)。`acetylamino`, `benzoylamino` などアシルの N は除く
    let free_amino = head.match_indices("amino").any(|(i, _)| {
        let pre = &head[..i];
        !(pre.ends_with("yl") && (pre.ends_with("carbonyl") || pre.ends_with("oyl") || pre.ends_with("acetyl") || pre.ends_with("sulfonyl") || pre.ends_with("sulphonyl") || pre.ends_with("formyl")))
            && !head[i + 5..].starts_with("carbonyl")
            && !head[i + 5..].starts_with("sulfonyl")
            && (i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b')' | b']' | b'l' | b'o' | b'y' | b'i'))
    });
    let basic = free_amino
        || ["azonia", "imidazol", "pyridin-", "guanidin", "amidin", "piperazin", "piperidin", "morpholin", "pyrrolidin", "azepan"].iter().any(|w| head.contains(w));
    if !basic || !(head.ends_with("ic") || head.ends_with("ic acid")) {
        return n;
    }
    replace_hits(n, &t, vec![(k + 5, k + 6, ";".to_string())])
}

/// `S-Ethyl o-methyl thiocarbonate`, `o-(p-Chlorophenyl) S-(...) thiocarbonate`: S- のエステルの語と並ぶ語頭の `o-` は
/// オルトではなく O のロカント
pub(super) fn lowercase_o_ester_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let words: Vec<(usize, &str)> = t.split(' ').scan(0usize, |p, w| {
        let s = *p;
        *p += w.len() + 1;
        Some((s, w))
    }).collect();
    if words.len() < 3 || !words.iter().any(|(_, w)| w.starts_with("S-") || w.starts_with("S'-") || w.starts_with("S,S-")) {
        return n;
    }
    let last = words.last().unwrap().1.to_ascii_lowercase();
    if !last.ends_with("ate") {
        return n;
    }
    let hits: Vec<(usize, usize, String)> = words[..words.len() - 1].iter().filter(|(_, w)| w.starts_with("o-") || w.starts_with("o,")).map(|&(p, _)| (p, p + 1, "O".to_string())).collect();
    replace_hits(n, &t, hits)
}

/// `2-furfurylamine`, `(2-furfurylamino)`: 語の頭の `2-furfuryl` の 2 は furfuryl (= furan-2-ylmethyl) の重複。
/// `3-furfuryl-2-methyl-` (3 位の furfuryl) のような接頭語の並びの途中は除く
pub(super) fn redundant_furfuryl_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let hits: Vec<(usize, usize, String)> = lo
        .match_indices("2-furfuryl")
        .filter(|(k, _)| *k == 0 || matches!(b[k - 1], b'(' | b'[' | b' '))
        // 後ろが基の並び (`2-furfuryl-2-naphthyl...`) なら位置番号
        .filter(|(k, _)| {
            let r = &lo[k + 10..];
            r.is_empty() || r.starts_with([' ', ')', ']', ',']) || ["amin", "oxy", "thio", "idene", "sulf", "mercapto", " alcohol"].iter().any(|w| r.starts_with(w))
        })
        .map(|(k, _)| (k, k + 10, "furan-2-ylmethyl".to_string()))
        .collect();
    replace_hits(n, &t, hits)
}

/// CAS の古い丸括弧の縮合の接頭語のロカント `(1)Benzothieno(2,3-d)pyrimidine`, `2-methyl-(1)benzopyrano[...]`
/// → `[1]benzothieno...` (語の頭か `-` の後。後ろは英字の接頭語 `...o` と縮合の記述子の括弧)
pub(super) fn paren_fusion_prefix_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..b.len().saturating_sub(4) {
        if b[i] != b'(' || !b[i + 1].is_ascii_digit() || b[i + 2] != b')' || !(i == 0 || matches!(b[i - 1], b'-' | b' ' | b'[' | b'(')) {
            continue;
        }
        let mut j = i + 3;
        while j < b.len() && b[j].is_ascii_alphabetic() {
            j += 1;
        }
        if j < i + 7 || !b[j - 1].eq_ignore_ascii_case(&b'o') || !matches!(b.get(j), Some(b'(' | b'[')) {
            continue;
        }
        hits.push((i, i + 1, "[".to_string()));
        hits.push((i + 2, i + 3, "]".to_string()));
    }
    // `2H-(1,5)-Benzodiazepin-2-one`: 指示水素の後の複素原子のロカントの丸括弧 → `2H-1,5-benzodiazepin`
    for i in 2..b.len().saturating_sub(5) {
        if b[i] != b'(' || b[i - 1] != b'-' || b[i - 2] != b'H' || !b.get(i.wrapping_sub(3)).is_some_and(u8::is_ascii_digit) {
            continue;
        }
        let Some(off) = t[i..].find(')') else { continue };
        let c = i + off;
        let inner = &t[i + 1..c];
        if !inner.contains(',') || !inner.bytes().all(|x| x.is_ascii_digit() || x == b',') || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(u8::is_ascii_alphabetic) {
            continue;
        }
        hits.push((i, i + 1, String::new()));
        hits.push((c, c + 1, String::new()));
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2,2'-Dipyridyl`, `4,4'-dipyridyl N,N'-dioxide`: プライム付きのロカントの dipyridyl だけの化合物名は bipyridine
/// (`2,2'-dipyridyl ketone` は di(pyridin-2-yl) の ketone なので後ろに語が続けば扱わない)
pub(super) fn primed_dipyridyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("'-dipyridyl") else { return n };
    let s = lo[..k].after_last(|c: char| !(c.is_ascii_digit() || c == ',' || c == '\''));
    if s != 0 && !matches!(lo.as_bytes()[s - 1], b' ' | b'(' | b'[') {
        return n;
    }
    let e = k + 11;
    let rest = lo[e..].trim_start_matches(' ');
    let ok = rest.is_empty() || ["n,n'-dioxide", "1,1'-dioxide", "dihydrochloride", "hydrochloride", "hydrate", "dihydrate"].iter().any(|w| rest.starts_with(w));
    if !ok || e < lo.len() && !lo[e..].starts_with(' ') {
        return n;
    }
    replace_hits(n, &t, vec![(k + 2, e, "bipyridine".to_string())])
}

/// CAS の乗法名 `2,2'-[sulfonylbis(4,1-phenyleneoxy)]bisethanol`, `4,4'-(propane-2,2-diyl)bisphenol`: 括弧の後の
/// 母体の前の bis → di (`oxybisethanol` のような括弧なしの形は parser が読む。`bismuth` は元素)
pub(super) fn bracket_bis_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let hits: Vec<(usize, usize, String)> = lo
        .match_indices(")bis")
        .chain(lo.match_indices("]bis"))
        .map(|(k, _)| k + 1)
        .filter(|&k| b.get(k + 3).is_some_and(u8::is_ascii_lowercase) && !lo[k..].starts_with("bismuth"))
        .map(|k| (k, k + 3, "di".to_string()))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    replace_hits(n, &t, hits)
}

/// `4,4'-methylenedi-o-cresol`, `4,4'-butylidenedi-m-cresol`, `4,4'-methylenedi-2,6-xylenol`: 連結基の後の
/// `di-` + ロカント付きの母体 → `bis(...)` (`4,4'-isopropylidenediphenol` のようなロカントなしは parser が読む)
pub(super) fn linker_di_locant_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for (k, _) in lo.match_indices("di-") {
        if !["ylidene", "ylene", "oxy", "thio", "sulfonyl", "carbonyl", "imino"].iter().any(|w| lo[..k].ends_with(w)) {
            continue;
        }
        let s = k + 3;
        if !(b.get(s).is_some_and(u8::is_ascii_digit) || b.get(s + 1) == Some(&b'-') && matches!(b[s], b'o' | b'm' | b'p')) {
            continue;
        }
        let e = lo[s..].find(' ').map_or(lo.len(), |p| s + p);
        let inner = &lo[s..e];
        let depth = inner.bytes().fold(0i32, |d, c| d + matches!(c, b'(' | b'[').then_some(1).unwrap_or(0) - matches!(c, b')' | b']').then_some(1).unwrap_or(0));
        if depth != 0 || !inner.bytes().any(|c| c.is_ascii_lowercase() && c != b'o' && c != b'm' && c != b'p') {
            continue;
        }
        return assemble(&n, &[Piece::Src(0..k), Piece::Lit("bis(", k), Piece::Src(s..e), Piece::Lit(")", e), Piece::Src(e..t.len())]);
    }
    n
}

/// `2,6-xylenol`, `3,5-xylenol`: ロカントはメチル基の位置 (OH は 1 位) → `2,6-dimethylphenol`
pub(super) fn locant_xylenol(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let hits: Vec<(usize, usize, String)> = lo
        .match_indices("-xylenol")
        .filter(|(k, _)| *k >= 3 && b[k - 1].is_ascii_digit() && b[k - 2] == b',' && b[k - 3].is_ascii_digit())
        .map(|(k, _)| (k + 1, k + 8, "dimethylphenol".to_string()))
        .collect();
    replace_hits(n, &t, hits)
}

/// CAS の `m-Cresol, 4-chloro-, acetate`, `3,5-Xylenol, 4-chloro-, acetate` から作った `4-chloro-3-methylphenol acetate`:
/// フェノールのエステル → `4-chloro-3-methylphenyl acetate`
pub(super) fn phenol_then_ester_word(n: Normalized) -> Normalized {
    const ESTERS: &[&str] = &["acetate", "propionate", "propanoate", "butyrate", "butanoate", "benzoate", "formate", "carbamate", "methylcarbamate", "dimethylcarbamate", "isobutyrate", "pivalate"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some((head, last)) = lo.rsplit_once(' ') else { return n };
    if head.contains(' ') || !head.ends_with("methylphenol") || !ESTERS.contains(&last) {
        return n;
    }
    let k = head.len() - 2;
    replace_hits(n, &t, vec![(k, k + 2, "yl".to_string())])
}

/// `N-oxalylglycine`, `N-Oxalylcysteine` (PubChem): 1 つの N に付く oxalyl は 1 価の oxalo (HOOC-CO-)
pub(super) fn n_oxalyl_monovalent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let hits: Vec<(usize, usize, String)> = lo
        .match_indices("n-oxalyl")
        .map(|(k, _)| k)
        .filter(|&k| (k == 0 || matches!(b[k - 1], b'-' | b'(' | b'[' | b' ')) && !lo[k + 8..].starts_with("bis") && !lo[k + 8..].starts_with("di") && !lo[k + 8..].starts_with(' '))
        .map(|k| (k + 2, k + 8, "oxalo".to_string()))
        .collect();
    replace_hits(n, &t, hits)
}

/// ChemBridge の括弧に入れた環の ylidene `2-oxo(1H-benzo[d]azolin-3-ylidene)`, `5-methyl(1,3,4-oxadiazol-2-ylidene)`:
/// 接頭語の後の括弧を外す → `2-oxo-1H-indolin-3-ylidene` (yl の形は parser が読む)
pub(super) fn prefixed_paren_ylidene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 1..b.len() {
        if b[i] != b'(' || !b[i - 1].is_ascii_lowercase() {
            continue;
        }
        // 前は接頭語 (`oxo`, `methyl`) の語尾: 括弧の前の語にロカントがある
        let ws = t[..i].rfind(['(', '[', ' ', '{']).map_or(0, |p| p + 1);
        if !t[ws..i].bytes().any(|c| c.is_ascii_digit()) || !["oxo", "thioxo", "imino", "yl", "ylidene", "methyl", "chloro", "bromo", "fluoro", "nitro", "amino"].iter().any(|w| t[..i].ends_with(w)) {
            continue;
        }
        // `[morpholin-4-yl(oxan-4-ylidene)methyl]benzene` (PubChem): 前が環の yl の基なら兄弟の並び
        if t[..i].strip_suffix("yl").is_some_and(|x| x.strip_suffix('-').is_some_and(|x| x.ends_with(|c: char| c.is_ascii_digit() || c == '\''))) {
            continue;
        }
        let mut depth = 0i32;
        let mut close = None;
        for (k, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(k);
                        break;
                    }
                }
                b' ' => break,
                _ => {}
            }
        }
        let Some(c) = close else { continue };
        let inner = &t[i + 1..c];
        if b[c] != b')' || !inner.ends_with("ylidene") || !inner[..inner.len() - 7].ends_with('-') || inner.contains('(') {
            continue;
        }
        let lead = if inner.as_bytes()[0].is_ascii_digit() { "-" } else { "" };
        hits.push((i, i + 1, lead.to_string()));
        hits.push((c, c + 1, String::new()));
    }
    hits.sort();
    hits.dedup_by(|a, b| a.0 < b.1);
    replace_hits(n, &t, hits)
}

/// 位置のない `Ethylenebis(stearamide)`, `Methylenebisacrylamide`: アミドの N をつなぐ連結基 (`N,N'-` を補う)。
/// アミドの炭素側なら位置が要るので、書いていなければ N の置換
pub(super) fn alkylenebis_amide_n(n: Normalized) -> Normalized {
    const LINKERS: &[&str] = &["hexamethylene", "tetramethylene", "trimethylene", "methylene", "ethylene"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut ws = 0;
    for w in lo.split(' ') {
        let st = ws;
        ws += w.len() + 1;
        let Some(l) = LINKERS.iter().find(|l| w.starts_with(*l) && w[l.len()..].starts_with("bis")) else { continue };
        let rest = &w[l.len() + 3..];
        let body = rest.strip_prefix('(').and_then(|r| r.strip_suffix(')')).unwrap_or(rest);
        // (位置のない置換基の付いたアミド `iodoacetamide`, `p-carboxybenzamide` は PubChem でも炭素側の連結がある)
        if !body.ends_with("amide") || body.contains(' ') || ["fluoro", "chloro", "bromo", "iodo", "carboxy", "hydroxy", "amino", "nitro", "methoxy", "ethoxy", "sulfo", "cyano"].iter().any(|x| body.contains(x)) {
            continue;
        }
        // (括弧の中が 1 つのアミドの名前: 括弧が釣り合う)
        let depth = body.bytes().fold(0i32, |d, c| d + matches!(c, b'(' | b'[') as i32 - matches!(c, b')' | b']') as i32);
        if depth != 0 {
            continue;
        }
        hits.push((st, st, "N,N'-".to_string()));
        // `Methylenebisacrylamide` → `N,N'-methylenebis(acrylamide)`
        if !rest.starts_with('(') {
            let k = st + l.len() + 3;
            hits.push((k, k, "(".to_string()));
            hits.push((st + w.len(), st + w.len(), ")".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// ChemDiv の Ugi 生成物 `N-(2,4-dimethylphenyl)-1-1,2,3-thiadiazol-4-ylformamido`,
/// `N-benzyl-1-2,3-dihydro-1,4-benzodioxin-2-ylformamido`: formamido の 1 位 (炭素) に付く環の基を括弧に入れる
/// → `N-(2,4-dimethylphenyl)-1-(1,2,3-thiadiazol-4-yl)formamido`
pub(super) fn ugi_formamido_ring(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (f, _) in lo.match_indices("ylformamido") {
        // 囲む括弧 (か語) の頭の `N-`
        let mut depth = 0i32;
        let mut st = 0;
        for k in (0..f).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    st = k + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 => {
                    st = k + 1;
                    break;
                }
                _ => {}
            }
        }
        if !t[st..].starts_with("N-") {
            continue;
        }
        // N の置換基: 括弧の基か、文字だけの語 (`benzyl`)
        let mut p = st + 2;
        if matches!(b.get(p), Some(b'(' | b'[')) {
            let mut d = 0i32;
            while p < f {
                match b[p] {
                    b'(' | b'[' | b'{' => d += 1,
                    b')' | b']' | b'}' => {
                        d -= 1;
                        if d == 0 {
                            p += 1;
                            break;
                        }
                    }
                    _ => {}
                }
                p += 1;
            }
        } else {
            while p < f && b[p].is_ascii_alphabetic() {
                p += 1;
            }
        }
        if !t[p..f].starts_with("-1-") {
            continue;
        }
        let rs = p + 3;
        let ring = &t[rs..f];
        // 環の名前と位置番号 `1,2,3-thiadiazol-4-`, `2,3-dihydro-1,4-benzodioxin-6-`, `thiophen-2-`
        if ring.len() < 4 || !ring.ends_with('-') || ring.contains(['(', ')', '[', ']', ' ']) || !ring[..ring.len() - 1].rsplit('-').next().is_some_and(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit())) {
            continue;
        }
        hits.push((rs, rs, "(".to_string()));
        hits.push((f + 2, f + 2, ")".to_string()));
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// ChemDiv の位置 1 つの `hydro` は指示水素: 組み合わせの基 `4-oxo-3-hydroquinazolin-2-ylthio`,
/// `4-oxo-3-hydrothiopheno[2,3-d]pyrimidin-2-ylmethyl` の中では `3H-` にする
/// (単独の `3-hydroquinazolin-2-yl`, `-4-one` は parser が読む)
pub(super) fn chemdiv_lone_hydro_in_compound_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (h, _) in lo.match_indices("-hydro") {
        let e = h + "-hydro".len();
        let rest = &lo[e..];
        if ["xy", "gen", "chlor", "brom", "iod", "fluor", "peroxy", "lys", "carb", "quinon", "zon", "zin", "zid", "az", "sulf"].iter().any(|x| rest.starts_with(x)) || !rest.starts_with(|c: char| c.is_ascii_lowercase()) {
            continue;
        }
        // 前は境界の後の位置番号 1 つ (`3-hydro`, `(3-hydro`)
        let mut s = h;
        while s > 0 && b[s - 1].is_ascii_digit() {
            s -= 1;
        }
        if s == h || s > 0 && !matches!(b[s - 1], b'-' | b'(' | b'[' | b' ') || s >= 2 && b[s - 1] == b'-' && b[s - 2] == b',' {
            continue;
        }
        // 語の終わり (括弧の外の空白・閉じ括弧・コンマ)
        let mut depth = 0i32;
        let mut k = e;
        while k < b.len() {
            match b[k] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' if depth == 0 => break,
                b')' | b']' | b'}' => depth -= 1,
                b' ' | b',' if depth == 0 => break,
                _ => {}
            }
            k += 1;
        }
        let seg = &lo[e..k];
        if seg.contains("hydro") {
            continue;
        }
        // `-2-ylthio`, `-2-ylmethyl`: 位置の後の yl に文字が続く (ylidene は除く)
        let compound = seg.match_indices("-yl").any(|(p, _)| {
            let after = &seg[p + 3..];
            p > 0 && seg.as_bytes()[p - 1].is_ascii_digit() && after.starts_with(|c: char| c.is_ascii_lowercase()) && !after.starts_with("idene") && !after.starts_with("ium")
        });
        if !compound {
            continue;
        }
        hits.push((h, e, "H-".to_string()));
    }
    replace_hits(n, &t, hits)
}

/// `4-nitrophenyl-beta-D-glucopyranoside`, `N-methyl-3-indolyl-b-D-galactopyranoside`: 配糖体の語の前の空白が
/// ハイフンになっている → `4-nitrophenyl beta-D-glucopyranoside`
pub(super) fn glycoside_hyphen_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (pat, to) in [("yl-beta-", " "), ("yl-alpha-", " "), ("yl-b-", " beta"), ("yl-a-", " alpha")] {
        for (i, _) in lo.match_indices(pat) {
            let k = i + pat.len();
            let cut = if to == " " { i + 3 } else { i + 4 };
            let rest = &lo[k..];
            if !(rest.starts_with("d-") || rest.starts_with("l-")) {
                continue;
            }
            let w = rest.split(' ').next().unwrap_or(rest);
            // (`2,3,4,6-tetra-O-methyl-alpha-D-glucopyranoside`: O の置換基は糖の接頭語)
            let ws = t[..i].rfind(' ').map_or(0, |p| p + 1);
            // (アグリコンは名前の最初の語: `Methyl 6-stearoyl-beta-D-glucopyranoside` の 2 語目は糖の接頭語)
            if ws > 0 || t[ws..i].contains("O-") || t[ws..i].contains("N-acetyl") {
                continue;
            }
            if w.ends_with("oside") && !w.contains(['(', ')', '[', ']']) {
                hits.push((i + 2, cut, to.to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `2,6-di-tert-butylbenzo-1,4-quinone`, `naphtho-1,4-quinone` → `...-1,4-benzoquinone`, `1,4-naphthoquinone`
/// (綴りの表の前に: 表が `1,4-benzoquinone` を読む)
pub(super) fn infix_quinone_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for stem in ["benzo", "naphtho", "anthra"] {
        let mut j = 0;
        while let Some(off) = lo[j..].find(stem) {
            let s0 = j + off;
            let k = s0 + stem.len();
            j = k;
            let r = &lo[k..];
            let Some(r) = r.strip_prefix('-') else { continue };
            let nl = r.bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
            if nl < 3 || !r[nl..].starts_with("-quinon") || !r[..nl].split(',').all(|x| x.len() == 1) {
                continue;
            }
            let locs = &t[k + 1..k + 1 + nl];
            let sep = if s0 > 0 && b[s0 - 1].is_ascii_alphabetic() || s0 > 0 && matches!(b[s0 - 1], b')' | b']') { "-" } else { "" };
            hits.push((s0, k + 1 + nl + 1, format!("{sep}{locs}-{}", &t[s0..k])));
        }
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, &t, hits)
}

/// `2-norbornene`, `5-vinyl-2-norbornene`, `5-norbornene-2,3-dicarboximide`, `2,5-norbornadiene-2,3-dicarboxylic acid`,
/// `norborn-2-yl`: 前に置いた不飽和の位置を von Baeyer 名の中へ入れる
/// (`bicyclo[2.2.1]hept-2-ene`, `bicyclo[2.2.1]hepta-2,5-diene`, `bicyclo[2.2.1]hept-2-yl`)
pub(super) fn norbornene_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    let mut j = 0;
    while let Some(off) = lo[j..].find("norborn") {
        let s0 = j + off;
        let k = s0 + "norborn".len();
        j = k;
        let r = &lo[k..];
        // `norborn-2-yl` (`norborn-5-en-2-yl` は綴りの表で扱う)
        if let Some(r2) = r.strip_prefix('-') {
            let nl = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
            if nl == 1 && r2[nl..].starts_with("-yl") {
                hits.push((s0, k, "bicyclo[2.2.1]hept".to_string()));
            }
            continue;
        }
        let (dien, tail) = if r.starts_with("adien") {
            (true, "adien".len())
        } else if r.starts_with("en") && !r.starts_with("enyl") {
            (false, "en".len())
        } else {
            continue;
        };
        // `-ene` で終わるか後にロカントが続くものだけ (`5-norbornenol` の 5 は ol の位置)
        let after = &lo[k + tail..];
        let ends = |x: &str| x.is_empty() || x.starts_with([' ', ',', ')', ']', '}', ';']);
        let next_ok = after.strip_prefix('e').is_some_and(|x| ends(x) || x.starts_with('-'))
            || after.strip_prefix('-').is_some_and(|x| x.starts_with(|c: char| c.is_ascii_digit()));
        if !next_ok {
            continue;
        }
        // 直前の `L-` / `L,L-`
        if s0 < 2 || b[s0 - 1] != b'-' {
            continue;
        }
        let ls = lo[..s0 - 1].bytes().rev().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        let l0 = s0 - 1 - ls;
        let locs = &lo[l0..s0 - 1];
        let want = if dien { 2 } else { 1 };
        if ls == 0 || locs.split(',').count() != want || !locs.split(',').all(|x| x.len() == 1) {
            continue;
        }
        if l0 > 0 && !matches!(b[l0 - 1], b' ' | b'-' | b'(' | b'[' | b'{') {
            continue;
        }
        let body = if dien { format!("bicyclo[2.2.1]hepta-{locs}-dien") } else { format!("bicyclo[2.2.1]hept-{locs}-en") };
        hits.push((l0, k + tail, body));
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, &t, hits)
}

/// `cyclohexane-1,2-dicarboximide`, `5-norbornene-2,3-dicarboximide`: 環状のイミド。官能種類名
/// `...-dicarboxylic imide` にする (CAS の倒置を戻した後で)
pub(super) fn dicarboximide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    let mut j = 0;
    while let Some(off) = lo[j..].find("dicarboximide") {
        let s0 = j + off;
        let k = s0 + "dicarboximide".len();
        j = k;
        let after = &lo[k..];
        if !(after.is_empty() || after.starts_with([' ', ',', ';'])) {
            continue;
        }
        hits.push((s0, k, "dicarboxamide imide".to_string()));
    }
    replace_hits(n, &t, hits)
}

/// `12-hydroxystearic acid`, `methyl 12-hydroxystearate`, `7-keto-8-aminopelargonic acid`: 直鎖の脂肪酸の慣用名が
/// 位置番号付きの接頭語に続く形。慣用名を体系名にする (慣用名の表は語の頭だけを見る)。
/// ロカントのない `hydroxystearate` (位置が決まらない)、`methylmyristate` (エステルを続けて書いたもの)、
/// `isostearic` (別の骨格) は除く
pub(super) fn prefixed_fatty_acid(n: Normalized) -> Normalized {
    const STEMS: &[(&str, &str)] = &[
        ("stearic acid", "octadecanoic acid"),
        ("stearate", "octadecanoate"),
        ("palmitic acid", "hexadecanoic acid"),
        ("palmitate", "hexadecanoate"),
        ("lauric acid", "dodecanoic acid"),
        ("laurate", "dodecanoate"),
        ("myristic acid", "tetradecanoic acid"),
        ("myristate", "tetradecanoate"),
        ("pelargonic acid", "nonanoic acid"),
        ("pelargonate", "nonanoate"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    for &(stem, sys) in STEMS {
        let mut j = 0;
        while let Some(off) = lo[j..].find(stem) {
            let i = j + off;
            j = i + stem.len();
            if i == 0 || !b[i - 1].is_ascii_alphabetic() || lo[j..].starts_with(|c: char| c.is_ascii_alphabetic()) {
                continue;
            }
            let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |p| p + 1);
            let word = &lo[ws..i];
            if !word.contains(|c: char| c.is_ascii_digit()) || ["yl", "iso", "nor", "homo", "neo", "epi", "anteiso"].iter().any(|x| word.ends_with(x)) {
                continue;
            }
            hits.push((i, j, sys.to_string()));
        }
    }
    // 胆汁酸 (`cholic acid`, `7-ketolithocholic acid`, `methyl 3-ketolithocholate`): 語の頭でも、ロカント付きの
    // 接頭語の後でも (後ろの体系名は立体の記述子から始まるのでハイフンでつなぐ)。長い名前から先に
    const BILE: &[(&str, &str)] = &[
        ("chenodeoxycholic acid", "3alpha,7alpha-dihydroxy-5beta-cholan-24-oic acid"),
        ("chenodeoxycholate", "3alpha,7alpha-dihydroxy-5beta-cholan-24-oate"),
        ("ursodeoxycholic acid", "3alpha,7beta-dihydroxy-5beta-cholan-24-oic acid"),
        ("ursodeoxycholate", "3alpha,7beta-dihydroxy-5beta-cholan-24-oate"),
        ("deoxycholic acid", "3alpha,12alpha-dihydroxy-5beta-cholan-24-oic acid"),
        ("deoxycholate", "3alpha,12alpha-dihydroxy-5beta-cholan-24-oate"),
        ("lithocholic acid", "3alpha-hydroxy-5beta-cholan-24-oic acid"),
        ("lithocholate", "3alpha-hydroxy-5beta-cholan-24-oate"),
        ("cholic acid", "3alpha,7alpha,12alpha-trihydroxy-5beta-cholan-24-oic acid"),
        ("cholate", "3alpha,7alpha,12alpha-trihydroxy-5beta-cholan-24-oate"),
        ("cholanoic acid", "5beta-cholan-24-oic acid"),
        ("cholanic acid", "5beta-cholan-24-oic acid"),
        ("cholanoate", "5beta-cholan-24-oate"),
        ("cholanate", "5beta-cholan-24-oate"),
    ];
    let taken = |hits: &Vec<(usize, usize, String)>, i: usize, j: usize| hits.iter().any(|h| i < h.1 && h.0 < j);
    for &(stem, sys) in BILE {
        let mut j = 0;
        while let Some(off) = lo[j..].find(stem) {
            let i = j + off;
            j = i + stem.len();
            if lo[j..].starts_with(|c: char| c.is_ascii_alphabetic()) || taken(&hits, i, j) {
                continue;
            }
            if i == 0 || !b[i - 1].is_ascii_alphabetic() {
                hits.push((i, j, sys.to_string()));
                continue;
            }
            let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |p| p + 1);
            let word = &lo[ws..i];
            if !word.contains(|c: char| c.is_ascii_digit()) || ["yl", "iso", "nor", "homo", "allo", "epi", "dehydro", "tauro", "glyco"].iter().any(|x| word.ends_with(x)) {
                continue;
            }
            hits.push((i, j, format!("-{sys}")));
        }
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, &t, hits)
}

/// `acetyl-CoA`, `(S)-3-hydroxyoctadecanoyl-CoA`, `palmitoyl coenzyme A`: 補酵素 A のチオエステル →
/// `S-(acetyl)coenzymea` (`coenzymea` は補酵素 A の内部の母体名、S はチオールの位置)
pub(super) fn coa_thioester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // (最初の語の終わりの `-CoA` / ` coenzyme A`)
    let mut cut = None;
    for (k, sep) in [("-coa", 4usize), (" coenzyme a", 11)] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(k) {
            let i = from + off;
            from = i + 1;
            let e = i + sep;
            if lo[e..].is_empty() || lo[e..].starts_with([' ', ';', ',']) {
                cut = Some((i, e));
                break;
            }
        }
        if cut.is_some() {
            break;
        }
    }
    if let Some(e) = lo.strip_prefix("coenzyme a").map(|_| "coenzyme a".len()).filter(|&e| lo[e..].is_empty() || lo[e..].starts_with([' ', ';', ','])) {
        return replace_hits(n, &t, vec![(0, e, "coenzymea".to_string())]);
    }
    let Some((i, e)) = cut else { return n };
    let acyl = &t[..i];
    let al = acyl.to_ascii_lowercase();
    // (`dodeca-3,7-dienedioyl-CoA` の片方の端は酸のまま: 名前の決まらない 2 価のアシルは読まない。
    // `ethyl coenzyme A` のようなアルキルも読まない)
    let alkyl = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "benzyl", "phenyl"].iter().any(|x| al.ends_with(x));
    if !al.ends_with("yl") || al.ends_with("dioyl") || alkyl || acyl.contains(' ') {
        return n;
    }
    // 二塩基酸のアシル (`malonyl-CoA`, `2-benzylsuccinyl-CoA`, `3-hydroxy-3-methylglutaryl-CoA`): 片方の端はカルボキシ基。
    // 番号は CoA に付く炭素から数えるので、元の接頭語のロカントはそのまま
    const DI: &[(&str, &str)] = &[
        // (`methylmalonyl` を methyl + carboxyacetyl と読むとエステルになる)
        ("methylmalonyl", "2-carboxypropanoyl"),
        ("ethylmalonyl", "2-carboxybutanoyl"),
        ("malonyl", "carboxyacetyl"),
        ("succinyl", "3-carboxypropanoyl"),
        ("glutaryl", "4-carboxybutanoyl"),
        ("adipoyl", "5-carboxypentanoyl"),
        ("adipyl", "5-carboxypentanoyl"),
        ("pimeloyl", "6-carboxyhexanoyl"),
        ("suberoyl", "7-carboxyheptanoyl"),
        ("azelaoyl", "8-carboxyoctanoyl"),
        ("sebacoyl", "9-carboxynonanoyl"),
        ("oxalyl", "carboxycarbonyl"),
    ];
    let mut hits = vec![(0, 0, "S-(".to_string())];
    if let Some(&(stem, rep)) = DI.iter().find(|d| al.ends_with(d.0)) {
        let k = i - stem.len();
        let sep = if k > 0 && t.as_bytes()[k - 1].is_ascii_alphabetic() && rep.starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        hits.push((k, i, format!("{sep}{rep}")));
    }
    hits.push((i, e, ")coenzymea".to_string()));
    replace_hits(n, &t, hits)
}

/// `1D-myo-inositol 1,4,5-trisphosphate`, `L-myo-inositol`, `myo-inositol`: 番号の向き (1D/1L) を内部名で選ぶ。
/// 向きのない `myo-inositol` は 1D とする (置換のないものは meso)
pub(super) fn myo_inositol(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    let mut from = 0;
    while let Some(k) = lo[from..].find("myo-inositol") {
        let i = from + k;
        let e = i + "myo-inositol".len();
        from = e;
        let mut s0 = i;
        let mut d = 'd';
        for (p, c) in [("1d-", 'd'), ("1l-", 'l'), ("d-", 'd'), ("l-", 'l')] {
            if lo[..i].ends_with(p) && !lo[..i - p.len()].ends_with(|c: char| c.is_ascii_alphanumeric()) {
                s0 = i - p.len();
                d = c;
                break;
            }
        }
        // (`phospho-(1'-myo-inositol)` は脂質の保持名、`scyllo` などの語の一部は除く)
        if lo[..s0].ends_with("'-") || lo[..s0].ends_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        if lo[e..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        hits.push((s0, e, format!("myoinositol{d}")));
    }
    if hits.is_empty() {
        return n;
    }
    let n = replace_hits(n, &t, hits);
    inositol_phosphate_word(n)
}

/// `myoinositold 1,4,5-trisphosphate` → `1,4,5-tris(phosphono)myoinositold` (ロカントは O の位置)。
/// 同じ語の `2-O-methyl-` の `O-` も除く (O にロカントを付けてある)
fn inositol_phosphate_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(i) = t.find("myoinositol") else { return n };
    let e = i + "myoinositol".len() + 1;
    let ws = t[..i].rfind(' ').map_or(0, |p| p + 1);
    let mut hits: Vec<(usize, usize, String)> = vec![];
    // 同じ語の `-O-`
    let b = t.as_bytes();
    for k in ws..i.saturating_sub(2) {
        if b[k].is_ascii_digit() && &t[k + 1..k + 4] == "-O-" {
            hits.push((k + 1, k + 3, String::new()));
        }
    }
    let rest = &t[e..];
    let lr = rest.to_ascii_lowercase();
    if let Some(w) = lr.strip_prefix(' ') {
        let wend = w.find([' ', ';']).unwrap_or(w.len());
        let wend = if w[..wend].ends_with(',') { wend - 1 } else { wend };
        let word = &w[..wend];
        let (locs, body) = match word.split_once('-') {
            Some((l, b)) if !l.is_empty() && l.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_digit()) => (l.to_string(), b),
            _ => (String::new(), word),
        };
        let m = [("hexakis", 6), ("pentakis", 5), ("tetrakis", 4), ("tris", 3), ("tri", 3), ("bis", 2), ("di", 2), ("mono", 1), ("", 1)]
            .iter()
            .find_map(|(p, k)| body.strip_prefix(p).filter(|r| *r == "phosphate").map(|_| *k));
        if let Some(m) = m {
            let locs = if locs.is_empty() && m == 6 { "1,2,3,4,5,6".to_string() } else { locs };
            if !locs.is_empty() && locs.split(',').count() == m {
                let mult = ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis"][m];
                let pre = if m == 1 { format!("{locs}-phosphono-") } else { format!("{locs}-{mult}(phosphono)") };
                // 前の接頭語があればハイフンでつなぐ
                hits.push((ws, ws, pre));
                hits.push((e, e + 1 + wend, String::new()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// ビオチン = 5-[(3aS,4S,6aR)-2-oxohexahydrothieno[3,4-d]imidazol-4-yl]pentanoic acid (天然の D 体)。
/// `biotinyl`/`biotinoyl` (アシル)、`biotinamido`、`biotinamide`、語の `biotin` を体系名にする
pub(super) fn biotin(n: Normalized) -> Normalized {
    const B: &str = "5-[(3aS,4S,6aR)-2-oxo-1,3,3a,4,6,6a-hexahydrothieno[3,4-d]imidazol-4-yl]pentan";
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    let mut from = 0;
    while let Some(k) = lo[from..].find("biotin") {
        let mut i = from + k;
        let mut e = i + "biotin".len();
        from = e;
        let before = &lo[..i];
        // (`desthiobiotin` などの別の化合物、`(+)-biotin` の前の立体は D- だけ読む)
        if before.ends_with(|c: char| c.is_ascii_alphabetic()) {
            continue;
        }
        for p in ["d-(+)-", "(+)-", "d-"] {
            if before.ends_with(p) && !before[..before.len() - p.len()].ends_with(|c: char| c.is_ascii_alphanumeric()) {
                i -= p.len();
                break;
            }
        }
        let rest = &lo[e..];
        let r = if let Some(x) = ["yl", "oyl"].iter().find(|x| rest.starts_with(*x)) {
            e += x.len();
            format!("[{B}oyl]")
        } else if rest.starts_with("amido") {
            e += "amido".len();
            format!("[{B}oyl]amino")
        } else if rest.starts_with("amide") {
            e += "amide".len();
            format!("{B}amide")
        // (語の `biotin` は名前の終わり・塩・メチルエステルだけ: `biotin N-hydroxysuccinimide ester` などは読まない)
        } else if rest.is_empty() || rest.starts_with([',', ';', ')']) || rest.starts_with(" hydrazide") || rest.contains(" ester") || rest.starts_with(" sodium") || rest.starts_with(" hydrate") {
            // (`biotin lauryl ester`, `biotin hydrazide`)
            let ester = rest.strip_prefix(' ').and_then(|r| r.split_once(" ester")).filter(|(a, b)| a.ends_with("yl") && !a.contains([' ', '-', '(']) && (b.is_empty() || b.starts_with([',', ';'])));
            if let Some((a, _)) = ester {
                e += 1 + a.len() + " ester".len();
                format!("{} {B}oate", &t[e - " ester".len() - a.len()..e - " ester".len()])
            } else if rest.starts_with(" hydrazide") && rest[" hydrazide".len()..].is_empty() {
                e += " hydrazide".len();
                format!("{B}ehydrazide")
            } else if rest.contains(" ester") || rest.starts_with(" hydrazide") {
                continue;
            } else {
                format!("{B}oic acid")
            }
        } else {
            continue;
        };
        hits.push((i, e, r));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// カテコールアミンの立体: 保持名そのものは天然の (R) 体。`L-`/`(-)-`/`(R)-` はそのまま、
/// `DL-`/`(+/-)-`/`rac-` は立体なし、`D-`/`(+)-`/`(S)-` は (S) 体の体系名にする
pub(super) fn catecholamine_stereo(n: Normalized) -> Normalized {
    const NAMES: &[(&str, &str)] = &[
        ("norepinephrine", "4-(2-amino-1-hydroxyethyl)benzene-1,2-diol"),
        ("noradrenaline", "4-(2-amino-1-hydroxyethyl)benzene-1,2-diol"),
        ("epinephrine", "4-[1-hydroxy-2-(methylamino)ethyl]benzene-1,2-diol"),
        ("adrenaline", "4-[1-hydroxy-2-(methylamino)ethyl]benzene-1,2-diol"),
    ];
    const PRE: &[(&str, &str)] = &[
        ("dl-", ""), ("(+/-)-", ""), ("(+-)-", ""), ("(±)-", ""), ("rac-", ""), ("(rs)-", ""),
        ("l-", "="), ("(-)-", "="), ("(r)-", "="), ("levo-", "="), ("l-(-)-", "="),
        ("d-", "S"), ("(+)-", "S"), ("(s)-", "S"), ("d-(+)-", "S"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    for &(name, sys) in NAMES {
        let mut from = 0;
        while let Some(k) = lo[from..].find(name) {
            let i = from + k;
            from = i + name.len();
            // (`norepinephrine` の中の `epinephrine` は除く)
            if lo[..i].ends_with("nor") || hits.iter().any(|&(a, b, _): &(usize, usize, String)| a <= i && i < b) {
                continue;
            }
            let Some(&(p, d)) = PRE.iter().filter(|(p, _)| lo[..i].ends_with(p)).max_by_key(|(p, _)| p.len()) else { continue };
            let s0 = i - p.len();
            if s0 > 0 && lo.as_bytes()[s0 - 1].is_ascii_alphanumeric() {
                continue;
            }
            let r = match d {
                "=" => name.to_string(),
                "S" => format!("(S)-{sys}"),
                _ => sys.to_string(),
            };
            hits.push((s0, i + name.len(), r));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `epinephrine bitartrate`: 酒石酸水素塩 = L-酒石酸。PubChem は中性のアミンには酸のまま、
/// 第四級の陽イオン (`choline bitartrate`) には酒石酸水素イオンで書く
pub(super) fn bitartrate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find(" bitartrate") else { return n };
    let e = i + " bitartrate".len();
    if !(lo[e..].is_empty() || lo[e..].starts_with([' ', ',', ';'])) {
        return n;
    }
    let head = &lo[..i];
    let quaternary = head.ends_with("ium") || head.ends_with("choline") || head.ends_with("carnitine");
    let r = if quaternary { " hydrogen L-tartrate" } else { " L-tartaric acid" };
    replace_hits(n, &t, vec![(i, e, r.to_string())])
}

/// ロカントのない環の基で、既定の位置 (最小ロカント) が PubChem/OPSIN と違うもの: `morpholinyl` は N の 4-yl、
/// `1,2,3,4-tetrahydroquinolyl` は N の 1-yl (hydro の前の quinoline では N1 に H がないので 2 位に付いていた)
pub(super) fn unlocanted_n_ring_yl(n: Normalized) -> Normalized {
    const RULES: &[(&str, &str, &str)] = &[
        ("thiomorpholinyl", "thiomorpholin-4-yl", ""),
        ("morpholinyl", "morpholin-4-yl", ""),
        ("tetrahydroquinolinyl", "tetrahydroquinolin-1-yl", "1,2,3,4-"),
        ("tetrahydroquinolyl", "tetrahydroquinolin-1-yl", "1,2,3,4-"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = vec![];
    for &(w, r, need) in RULES {
        let mut from = 0;
        while let Some(k) = lo[from..].find(w) {
            let i = from + k;
            let e = i + w.len();
            from = e;
            if hits.iter().any(|h| h.0 < e && i < h.1) {
                continue;
            }
            let before = &lo[..i];
            // (`2-morpholinyl`, `4-morpholinyl` はロカント付き。`thiomorpholinyl` の中の morpholinyl、`isoquinolyl` は除く)
            if need.is_empty() && before.ends_with(|c: char| c.is_ascii_alphabetic()) {
                continue;
            }
            if !need.is_empty() && !before.ends_with(need) {
                continue;
            }
            let pre = before.strip_suffix(need).unwrap_or(before);
            if pre.ends_with(|c: char| c.is_ascii_digit()) || pre.ends_with('-') && pre[..pre.len() - 1].ends_with(|c: char| c.is_ascii_digit() || c == '\'') {
                continue;
            }
            // (後ろが yl の続き `morpholinylidene` などなら読まない)
            if lo[e..].starts_with("idene") || lo[e..].starts_with("ene") {
                continue;
            }
            hits.push((i, e, r.to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `N-methyl-4-methoxy-benzylamine` (PubChem): 番号付きの接頭語と `benzylamine` の間のハイフンを除く
/// (ハイフンで区切ると 4-methoxy が amine の兄弟になり、N- の読みが崩れる)
pub(super) fn hyphen_before_benzylamine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = vec![];
    let mut from = 0;
    while let Some(k) = lo[from..].find("-benzylamine") {
        let i = from + k;
        from = i + 1;
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |p| p + 1);
        let pre = &lo[ws..i];
        // 直前が小文字の接頭語で、その接頭語に番号のロカントがある (`4-methoxy-`)
        let last = pre.rsplit('-').next().unwrap_or("");
        let has_loc = pre.split('-').rev().nth(1).is_some_and(|l| l.split(',').all(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit())));
        if last.len() > 2 && last.bytes().all(|c| c.is_ascii_lowercase()) && has_loc {
            hits.push((i, i + 1, String::new()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `octanoylcarnitine`, `acetyl-L-carnitine`, `L-carnitine`: アシル基は 3 位の O に付く。L = 3R、D = 3S
/// (→ `(3R)-O-(acetyl)carnitine`)
pub(super) fn acylcarnitine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("carnitine") else { return n };
    let e = i + "carnitine".len();
    if !(lo[e..].is_empty() || lo[e..].starts_with([' ', ',', ';', '.'])) {
        return n;
    }
    let mut ws = lo[..i].rfind(' ').map_or(0, |p| p + 1);
    // `palmitoyl carnitine`: アシルを別の語に書いたもの
    if ws > 0 && matches!(lo[ws..i].trim_end_matches('-'), "" | "l" | "d" | "dl") {
        let pw = lo[..ws - 1].rfind(' ').map_or(0, |p| p + 1);
        let pwd = &lo[pw..ws - 1];
        let alkyl = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "benzyl", "phenyl"].iter().any(|x| pwd.ends_with(x)) && !pwd.ends_with("acetyl");
        if pwd.ends_with("yl") && !alkyl {
            ws = pw;
        }
    }
    // (別の語のアシルと立体の語 `isovaleryl l-carnitine` の間の空白は除いて見る)
    let joined = lo[ws..i].replacen(' ', "", 1);
    let mut head = joined.trim_end();
    let mut stereo = "";
    // (`levocarnitine` = L-carnitine)
    for (p, d) in [("levo", "(3R)-"), ("dl-", ""), ("l-", "(3R)-"), ("d-", "(3S)-"), ("(r)-", "(3R)-"), ("(s)-", "(3S)-"), ("(+/-)-", "")] {
        if let Some(h) = head.strip_suffix(p) {
            head = h;
            stereo = d;
            break;
        }
    }
    let acyl = head.strip_suffix('-').unwrap_or(head);
    // (`O-butanoylcarnitine`: O- は書いても書かなくても同じ)
    let (o_off, acyl) = match acyl.strip_prefix("o-") {
        Some(a) if a.ends_with("yl") => (2, a),
        _ => (0, acyl),
    };
    // 塩化物・臭化物では陽イオン (`carnitine chloride`, `palmitoylcarnitine hydrochloride`; PubChem の構造も COOH)
    let mut tail = vec![];
    for (w, r) in [(" hydrochloride", " chloride"), (" chloride", " chloride"), (" hydrobromide", " bromide"), (" bromide", " bromide"), (" iodide", " iodide")] {
        if lo[e..].starts_with(w) {
            tail = vec![(i, e + w.len(), format!("carnitiniumx{r}"))];
            break;
        }
    }
    if tail.is_empty() {
        tail = vec![(i, e, "carnitinex".to_string())];
    }
    if acyl.is_empty() {
        let mut h = vec![(ws, i, stereo.to_string())];
        h.extend(tail);
        return replace_hits(n, &t, h);
    }
    let al = acyl.to_ascii_lowercase();
    // (`O-` のロカントがもう付いたもの、アシルでないものは読まない)
    if !al.ends_with("yl") || al.starts_with("o-") || al.contains(' ') {
        return n;
    }
    let a = &t[ws + o_off..ws + o_off + acyl.len()];
    let mut h = vec![(ws, i, format!("{stereo}O-({a})"))];
    h.extend(tail);
    replace_hits(n, &t, h)
}

/// `2-Pentanone O-propyl oxime`, `... methanone O-(3-methylbenzoyl) oxime`: O-置換基と oxime の間の空白を詰める
pub(super) fn split_o_oxime(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.strip_suffix(" oxime").map(str::len) else { return n };
    let Some(ws) = lo[..k].rfind(' ').map(|p| p + 1) else { return n };
    let w = &lo[ws..k];
    if !(w.starts_with("o-") && w.len() > 2) || w.contains("oxime") {
        return n;
    }
    replace_hits(n, &t, vec![(k, k + 1, String::new())])
}

/// `2-(1E)-1-propen-1-yl-`, `N3-(9Z)-9-octadecen-1-yl-`, `2-(1E)-1-Propen-1-ylcyclobutanone`: 置換基の立体を括弧なしで
/// 置換基の前に書いた形。立体と置換基を `[...]` に入れる (`2-[(1E)-1-propen-1-yl]`)
pub(super) fn unbracketed_substituent_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = t[i..].find("-(") {
        let p = i + off;
        i = p + 2;
        // 前はロカント (`2`, `4'`, `N3`, `N`) で、その前は語頭か区切り
        let ls = t[..p].after_last(|c: char| !(c.is_ascii_alphanumeric() || c == '\''));
        let loc = &t[ls..p];
        let loc_ok = !loc.is_empty()
            && (loc.bytes().all(|c| c.is_ascii_digit() || c == b'\'') || loc.starts_with('N') && loc[1..].bytes().all(|c| c.is_ascii_digit() || c == b'\''));
        if !loc_ok || ls > 0 && !matches!(b[ls - 1], b'-' | b',' | b'(' | b'[' | b' ') {
            continue;
        }
        let Some(cl) = t[p + 2..].find(')').map(|q| p + 2 + q) else { continue };
        let st = &t[p + 2..cl];
        let st_ok = !st.is_empty() && st.split(',').all(|d| {
            let d = d.trim();
            let core = d.trim_start_matches(|c: char| c.is_ascii_digit());
            matches!(core, "E" | "Z")
        });
        if !st_ok || b.get(cl + 1) != Some(&b'-') {
            continue;
        }
        // 置換基: 括弧の外の最初の `yl` (`ylidene` まで) で終わる
        let ss = cl + 2;
        let mut d = 0i32;
        let mut end = None;
        let lo = t.to_ascii_lowercase();
        let mut k = ss;
        while k < b.len() {
            match b[k] {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => {
                    d -= 1;
                    if d < 0 {
                        break;
                    }
                }
                b' ' | b',' if d == 0 => break,
                b'y' if d == 0 && lo[k..].starts_with("yl") => {
                    end = Some(if lo[k..].starts_with("ylidene") { k + 7 } else { k + 2 });
                    break;
                }
                _ => {}
            }
            k += 1;
        }
        let Some(e) = end else { continue };
        // ロカントのない `(E)` で、置換基が括弧で閉じる入れ子の基の末尾 (`(2-methyl-3-phenyl-2-(E)-propenyl)`) なら、
        // 前の数は二重結合の位置 (`(E)-2-propenyl`): 扱わない
        let bare = !st.bytes().any(|c| c.is_ascii_digit());
        if bare && matches!(b.get(e), Some(b')' | b']' | b'}')) {
            continue;
        }
        // (`-(E)-propenyl` の `propenyl` は語の途中で終わらない)
        if b.get(e).is_some_and(|c| c.is_ascii_lowercase()) && !lo[e..].starts_with(|c: char| "cbmpehnt".contains(c)) {
            continue;
        }
        hits.push((p + 1, p + 1, "[".to_string()));
        hits.push((e, e, "]".to_string()));
        i = e;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}
