//! 構文木から方言の特徴を拾う。
//!
//! 語彙項目の方言集合 (保持名・接頭語の世代差) と、書き方の特徴
//! (ロカントの位置・hydro の並べ方・区切り記号) を見る。組み立て中に
//! 分かる特徴 (ロカント・指示水素の補完) は [`crate::build`] が出す。

use crate::ast::*;
use crate::dialect::{sets, Dialect::*, DialectFeature, DialectSet, FeatureKind};
use crate::lexicon::{IonKind, LexFeature};

struct Det<'a> {
    text: &'a str,
    out: Vec<DialectFeature>,
}

impl Det<'_> {
    fn push(&mut self, kind: FeatureKind, span: &Span, compatible: DialectSet, rule: Option<&'static str>, note: &str) {
        self.out.push(DialectFeature { kind, span: span.clone(), compatible, rule, note: note.into() });
    }

    fn txt(&self, s: &Span) -> &str {
        self.text.get(s.clone()).unwrap_or("")
    }
}

/// 構文木から特徴を集める (span は正規化後のバイト位置)。
pub fn detect(ast: &NameAst, text: &str) -> Vec<DialectFeature> {
    let mut d = Det { text, out: vec![] };
    for s in &ast.semicolons {
        d.push(FeatureKind::SemicolonComponents, s, sets::PUBCHEM, None, "components separated by ';'");
    }
    for part in &ast.parts {
        for w in &part.words {
            match w {
                WordAst::Subst(s) => subst(&mut d, s),
                WordAst::Ion { def, span, .. } => {
                    if def.kind == IonKind::Adduct {
                        d.push(FeatureKind::AdductSalt(def.names[0].into()), span, def.dialects, None, "adduct salt name");
                    } else if def.dialects != DialectSet::ALL {
                        d.push(FeatureKind::RetainedName(def.names[0].into()), span, def.dialects, None, "ion name");
                    }
                }
                WordAst::Class { .. } => {}
            }
        }
    }
    d.out
}

fn subst(d: &mut Det, s: &SubstAst) {
    // ---- ロカントの位置 ----
    if s.front_locants.is_some() {
        d.push(
            FeatureKind::LocantBeforeParent,
            &s.span,
            DialectSet::of(&[Iupac1979, Cas]),
            None,
            "locant cited before the parent name (e.g. 2-propanol)",
        );
    } else if s.suffixes.iter().any(|x| !x.locants.is_empty() && x.def.attach_order.is_none())
        || s.parent.unsat.iter().any(|u| !u.locants.is_empty())
    {
        d.push(
            FeatureKind::LocantBeforeSuffix,
            &s.parent.span,
            sets::MODERN,
            None,
            "locant cited immediately before the suffix/ending (e.g. propan-2-ol)",
        );
    }
    // ---- 綴り・保持名 ----
    match s.parent.spelling {
        Some("eicos") => d.push(
            FeatureKind::StemSpelling("eicos".into()),
            &s.parent.span,
            DialectSet::of(&[Iupac1979, Cas]),
            None,
            "'eicos' spelling (icos since 1979 revision)",
        ),
        Some("yl_alt") => {
            let t = d.txt(&s.parent.span).to_string();
            d.push(FeatureKind::RetainedName(format!("{t}yl")), &s.parent.span, sets::OLD, None, "contracted substituent name");
        }
        _ => {}
    }
    let has_subst_prefix = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Subst(_)));
    match &s.parent.kind {
        ParentKind::Ring(def) => {
            let ds = if s.is_substituent() { def.yl_dialects } else { def.dialects };
            if ds != DialectSet::ALL {
                d.push(FeatureKind::RetainedName(def.name.into()), &s.parent.span, ds, None, "retained name");
            }
            if has_subst_prefix && def.subst_dialects != def.dialects {
                d.push(
                    FeatureKind::SubstitutedRetainedName(def.name.into()),
                    &s.parent.span,
                    def.subst_dialects,
                    None,
                    "retained name that is not substitutable in all conventions",
                );
            }
        }
        ParentKind::Acid(def, _) => {
            if def.dialects != DialectSet::ALL {
                d.push(FeatureKind::RetainedName(def.ic.into()), &s.parent.span, def.dialects, None, "retained acid name");
            }
        }
        ParentKind::Group(def) => {
            let t = d.txt(&s.parent.span).to_string();
            match def.feature {
                LexFeature::Plain => {}
                LexFeature::Retained => d.push(FeatureKind::RetainedName(t), &s.parent.span, def.dialects, None, "retained prefix"),
                LexFeature::Spelling => d.push(FeatureKind::PrefixSpelling(t), &s.parent.span, def.dialects, None, "prefix spelling"),
                LexFeature::MethyleneYlidene => d.push(
                    FeatureKind::MethyleneAsYlidene,
                    &s.parent.span,
                    def.dialects,
                    None,
                    "'methylene' for =CH2 (methylidene since 2013)",
                ),
            }
        }
        _ => {}
    }
    // prop-2-enyl (結合位置の 1 を省いた不飽和の基)
    if matches!(s.parent.kind, ParentKind::Chain(_))
        && !s.parent.unsat.is_empty()
        && s.suffixes.iter().any(|x| x.def.attach_order.is_some() && x.locants.is_empty())
    {
        d.push(
            FeatureKind::YlLocantOmitted,
            &s.span,
            DialectSet::of(&[Iupac1979, Iupac1993, PubChem]),
            None,
            "free-valence locant omitted in unsaturated substituent (e.g. prop-2-enyl)",
        );
    }
    // ---- hydro の並べ方 ----
    let kinds: Vec<(bool, String)> = s
        .prefixes
        .iter()
        .filter_map(|p| match &p.body {
            PrefixBody::Hydro => Some((true, "hydro".to_string())),
            PrefixBody::Subst(sub) => Some((false, alpha_name(d.txt(&sub.span)))),
            PrefixBody::IndicatedH | PrefixBody::Dehydro | PrefixBody::Deoxy | PrefixBody::Lambda(_) | PrefixBody::Bridge(_) | PrefixBody::Isotope(_) | PrefixBody::Perhalo(_) => None,
        })
        .collect();
    if let Some(first_h) = kinds.iter().position(|k| k.0) {
        let span = s.prefixes.iter().find(|p| matches!(p.body, PrefixBody::Hydro)).map(|p| p.span.clone()).unwrap_or(s.span.clone());
        if kinds[first_h..].iter().any(|k| !k.0) {
            d.push(
                FeatureKind::HydroAlphabetized(true),
                &span,
                sets::OLD,
                None,
                "hydro prefixes alphabetized with substituent prefixes",
            );
        } else if kinds[..first_h].iter().any(|k| k.1.as_str() > "hydro") {
            d.push(
                FeatureKind::HydroAlphabetized(false),
                &span,
                sets::IUPAC2013,
                Some("P-31.1.4.2.4"),
                "hydro prefixes cited next to the parent, not alphabetized",
            );
        }
    }
    // ---- 立体 ----
    match s.stereo_qualifier {
        StereoQualifier::Rel => d.push(FeatureKind::StereoStyle("rel".into()), &s.span, sets::IUPAC2013, None, "rel- prefix"),
        StereoQualifier::Rac => {}
        StereoQualifier::None => {}
    }
    if s.stereo.iter().any(|x| x.desc.ends_with('*')) {
        let sp = s.stereo[0].span.clone();
        d.push(
            FeatureKind::StereoStyle("R*/S*".into()),
            &sp,
            DialectSet::of(&[Iupac1979, Iupac1993, Iupac2013Gin, Cas]),
            None,
            "starred relative descriptors",
        );
    }
    for p in &s.prefixes {
        if let PrefixBody::Subst(sub) = &p.body {
            subst(d, sub);
        }
    }
}

/// アルファベット順の比較に使う名前 (ロカント・括弧・倍数を除く)。
fn alpha_name(t: &str) -> String {
    let t = t.trim_start_matches(|c: char| c.is_ascii_digit() || ",-'()[]{}".contains(c));
    let lo = t.to_ascii_lowercase();
    for m in ["di", "tri", "tetra", "penta", "hexa", "bis", "tris"] {
        if let Some(rest) = lo.strip_prefix(m) {
            if rest.len() > 3 {
                return rest.to_string();
            }
        }
    }
    lo
}
