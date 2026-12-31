//! 読みの候補が複数あるときの順位付けの物差し (どの形の AST を好むか)。

use super::*;

/// 入れ子の置換基の中にある、ロカントのない接頭語の数 (trimethylpropanoyl の
/// trimethyl)。多い読みほど不自然。
/// `3,3-diethoxypropoxy` を 3,3-di(ethoxypropoxy) と読む解釈: di などの単純な倍数が、括弧のない
/// 複合の置換基 (接頭語をもつもの) に付いている数。その形はふつう書かないので後回しにする。
pub(super) fn basic_mult_compound(s: &SubstAst) -> usize {
    s.prefixes
        .iter()
        .map(|p| match &p.body {
            PrefixBody::Subst(x) => {
                let own = p.mult > 1 && p.mult_form == MultForm::Basic && !x.prefixes.is_empty() && x.span.end == p.span.end;
                usize::from(own) + basic_mult_compound(x)
            }
            _ => 0,
        })
        .sum()
}

/// `ethylmethylcarbamic acid`, `benzylmethylcarbamic acid` を propyl, phenethyl と読む解釈: 括弧のない
/// 複合の置換基で、鎖のアルキルを鎖のアルキルに、ベンジル類を鎖に、鎖を phenyl に入れ子にしたもの。
/// その形は書かないので後回しにする (OPSIN と同じ。build の regroup_variants の規則と揃える)。
pub(super) fn flat_style_compound(s: &SubstAst) -> usize {
    let plain_chain = |x: &SubstAst| {
        matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty() && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]
    };
    let group = |x: &SubstAst, names: &[&str]| matches!(&x.parent.kind, ParentKind::Group(g) if names.contains(&g.names[0])) && x.prefixes.is_empty();
    s.prefixes
        .iter()
        .map(|p| match &p.body {
            PrefixBody::Subst(x) => {
                let own = x.span.end == p.span.end
                    && x.prefixes.len() == 1
                    && x.prefixes[0].locants.is_empty()
                    && x.prefixes[0].mult == 1
                    && matches!(&x.prefixes[0].body, PrefixBody::Subst(i) if i.span.end == x.prefixes[0].span.end && {
                        let carrier = SubstAst { prefixes: vec![], ..(**x).clone() };
                        plain_chain(i) && (plain_chain(&carrier) || group(&carrier, &["phenyl", "methoxy", "ethoxy"])) || group(i, &["benzyl", "phenethyl"]) && plain_chain(&carrier)
                    })
                    // `chlorophenylethyl acetate`, `aminophenylethyl ketone`: 鎖の基の唯一の接頭語のロカントのない
                    // phenyl にロカントのない接頭語を入れ子にした読み。OPSIN/PubChem は兄弟 (2-chloro-2-phenylethyl)
                    || s.prefixes.len() == 1
                        && p.locants.is_empty()
                        && matches!(s.parent.kind, ParentKind::Chain(_))
                        && s.suffixes.iter().any(|x| x.def.names == ["yl"])
                        && x.span.end == p.span.end
                        && x.prefixes.len() == 1
                        && x.prefixes[0].locants.is_empty()
                        && matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl")
                        && matches!(&x.prefixes[0].body, PrefixBody::Subst(i) if i.span.end == x.prefixes[0].span.end);
                // `(diethylmethylazaniumyl)`: 単核の母体の原子に付く鎖に、鎖を入れ子にした読みも後回し
                let n_nest = (single_atom_parent(&s.parent.kind) || matches!(&s.parent.kind, ParentKind::Ring(d) if d.smiles.len() == 1))
                    && p.locants.is_empty()
                    && p.mult == 1
                    && x.span.end == p.span.end
                    && matches!(x.parent.kind, ParentKind::Chain(_))
                    && !x.prefixes.is_empty()
                    && x.prefixes.iter().all(|q| q.locants.is_empty() && matches!(&q.body, PrefixBody::Subst(c) if plain_chain(c)));
                usize::from(own) + usize::from(n_nest) + flat_style_compound(x)
            }
            _ => 0,
        })
        .sum()
}

/// `dimethylethylsilyloxy`, `dimethylisopropylsilyl` (PubChem): silyl の直前のアルキルにロカントのない
/// 倍数付きアルキルを入れ子にした読み ((1,1-dimethylethyl)silyl) は後回し (ethyldimethylsilyl)
pub(super) fn alkyl_nested_before_silyl(src: &str, s: &SubstAst) -> usize {
    s.prefixes
        .iter()
        .map(|p| match &p.body {
            PrefixBody::Subst(x) => {
                let next = src.get(p.span.end..).unwrap_or("").to_ascii_lowercase();
                let own = p.locants.len() <= 1
                    && p.mult == 1
                    && x.span.end == p.span.end
                    && matches!(x.parent.kind, ParentKind::Chain(_) | ParentKind::Group(_))
                    && !x.prefixes.is_empty()
                    && x.prefixes.iter().all(|q| q.locants.is_empty() && q.mult > 1 && matches!(&q.body, PrefixBody::Subst(c) if c.prefixes.is_empty() && matches!(c.parent.kind, ParentKind::Chain(_))))
                    && ["silyl", "stannyl", "germyl"].iter().any(|w| next.starts_with(w));
                usize::from(own) + alkyl_nested_before_silyl(src, x)
            }
            _ => 0,
        })
        .sum()
}

/// `dimethylsilylidenezirconium(2+)`, `dichloromethylidenezirconium` (PubChem): 括弧なしで直前にある基は金属でなく
/// ylidene の原子に付くので、金属に並べて付ける読みは後回し。
pub(super) fn split_ylidene_on_metal(src: &str, s: &SubstAst) -> usize {
    if !matches!(&s.parent.kind, ParentKind::Ring(d) if crate::lexicon::rings::is_bare_metal(d.name)) {
        return 0;
    }
    s.prefixes
        .windows(2)
        .filter(|w| w[0].span.end == w[1].span.start && ["silylidene", "germylidene", "stannylidene", "methylidene"].iter().any(|t| src.get(w[1].span.clone()).is_some_and(|x| x.eq_ignore_ascii_case(t))))
        .count()
}

pub(super) fn inner_unlocanted(s: &SubstAst) -> usize {
    let mut n = 0;
    for p in &s.prefixes {
        if let PrefixBody::Subst(x) = &p.body {
            n += x
                .prefixes
                .iter()
                .filter(|q| q.locants.is_empty() && matches!(q.body, PrefixBody::Subst(_)))
                .map(|q| q.mult as usize)
                .sum::<usize>();
            n += inner_unlocanted(x);
        }
    }
    n
}

/// 置換基の母体に置換できる位置が複数あるか (鎖 2 炭素以上・環・ロカント付きの基)。
pub(super) fn multi_position(k: &ParentKind) -> bool {
    match k {
        ParentKind::Chain(n) => *n >= 2,
        ParentKind::Group(g) => g.labels.is_some_and(|l| l.split(' ').filter(|x| x.starts_with(|c: char| c.is_ascii_digit())).count() >= 2),
        ParentKind::Amine => false,
        ParentKind::Ring(def) => def.labels != "-",
        _ => true,
    }
}

pub(crate) fn ring_kind(k: &ParentKind) -> bool {
    matches!(
        k,
        ParentKind::Ring(_)
            | ParentKind::Hw { .. }
            | ParentKind::Fused { .. }
            | ParentKind::BenzoHw { .. }
            | ParentKind::Cycle(_)
            | ParentKind::Bicyclo(_)
            | ParentKind::Polycyclo { .. }
            | ParentKind::Spiro(_)
            | ParentKind::SpiroRings { .. }
            | ParentKind::Assembly { .. }
    )
}

/// 括弧なしで先頭のロカントを内側の環の基に回した接頭語 (`3-pyridinylmethyl`) の数。
/// 普通の読み (ロカントは外側の母体のもの) を先に試すため、並べ替えの鍵にする。
pub(super) fn inner_front_locants(src: &str, s: &SubstAst) -> usize {
    s.prefixes
        .iter()
        .map(|pre| match &pre.body {
            PrefixBody::Subst(x) => {
                let own = pre.locants.is_empty()
                    // (`N'-hydrazinylbenzenecarboximidamide`: N' は外側の母体のもの)
                    && src.as_bytes().get(pre.span.start).is_some_and(|c| c.is_ascii_digit() || *c == b'N' && matches!(&x.parent.kind, ParentKind::Ring(d) if d.name == "hydrazine"))
                    && x.span.start == pre.span.start
                    // `2,3-dihydroindol-1-yl` の hydro は内側の環のもの
                    && !matches!(x.prefixes.first().map(|h| &h.body), Some(PrefixBody::Hydro))
                    // `2-azaspiro[3.3]heptan-6-yl`, `3-azabicyclo[3.1.0]hexan-6-yl`: 骨格置換のロカント
                    && !(matches!(x.parent.kind, ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. } | ParentKind::Spiro(_))
                        && x.parent.replacements.first().is_some_and(|r| r.locants.first().is_some_and(|l| l.span.start == pre.span.start)));
                usize::from(own) + inner_front_locants(src, x)
            }
            _ => 0,
        })
        .sum()
}

/// `thioxanthene-9-propylamine` を thio + xanthene... と読む数 (ロカントのない thio が次の接頭語に続けて書かれる)。
pub(super) fn glued_thio(s: &SubstAst) -> usize {
    // 入れ子の接頭語の中も数える (`(4-thiomorpholinylmethyl)benzene`)
    let inner: usize = s.prefixes.iter().map(|p| if let PrefixBody::Subst(x) = &p.body { glued_thio(x) } else { 0 }).sum();
    inner + s.prefixes
        .windows(2)
        .filter(|w| {
            // (`4-thiomorpholinylmethyl`: ロカント付きでも 4-thio + morpholinyl より thiomorpholinyl)
            (w[0].locants.is_empty() || w[0].locants.len() == 1 && matches!(&w[1].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Ring(_))))
                && w[0].mult == 1
                && w[0].span.end == w[1].span.start
                && matches!(&w[0].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "thio" | "seleno")))
        })
        .count()
}

pub(super) fn acyl_then_alkyl(s: &SubstAst) -> bool {
    let acyl = |x: &SubstAst| {
        x.prefixes.is_empty()
            && match &x.parent.kind {
                ParentKind::Group(g) => {
                    let n = g.names[0];
                    x.suffixes.is_empty() && (n.ends_with("oyl") || matches!(n, "acetyl" | "formyl" | "propionyl" | "butyryl" | "valeryl"))
                }
                // `benzoyl`, `acetyl` (酸の基の形)
                ParentKind::Acid(..) => x.suffixes.is_empty(),
                _ => x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "oyl",
            }
    };
    let alkyl = |x: &SubstAst| {
        x.prefixes.is_empty()
            && match &x.parent.kind {
                ParentKind::Chain(_) => x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "yl",
                ParentKind::Group(g) => x.suffixes.is_empty() && matches!(g.names[0], "methyl" | "ethyl"),
                _ => false,
            }
    };
    // (`N-acetylmethylamine` は methylamine の N-acetyl: アルキルが最後の接頭語なら平らに読む)
    let n = s.prefixes.len();
    s.prefixes[..n.saturating_sub(1)].windows(2).any(|w| {
        !w[0].locants.is_empty()
            && w[1].locants.is_empty()
            && w[0].mult == 1
            && w[1].mult == 1
            && matches!((&w[0].body, &w[1].body), (PrefixBody::Subst(a), PrefixBody::Subst(b)) if acyl(a) && alkyl(b))
    })
}

/// アミンの平らな読みで、ヘテロ原子の基 (`methoxy`, `chloro`, `hydroxy`) か位置番号付きの環の基 (`pyrrolidin-2-yl`) の
/// すぐ後にロカントのないアルキルが続くもの (`methoxyethylamine` = 2-methoxyethylamine, `pyrrolidin-2-ylmethyl-amine`
/// = 1-(pyrrolidin-2-yl)methanamine: OPSIN・PubChem と同じ入れ子)。`ethylmethylamine`, `benzylmethylamine` は平ら。
pub(super) fn flat_hetero_alkyl_amine(s: &SubstAst) -> usize {
    if !matches!(s.parent.kind, ParentKind::Amine) {
        return 0;
    }
    // (`methoxy` は `methyl` + `oxy` の入れ子の読みもある)
    let hetero = |x: &SubstAst| match &x.parent.kind {
        ParentKind::Group(g) => x.suffixes.is_empty() && !g.names[0].ends_with("yl") && !g.names[0].ends_with("ylidene"),
        k => x.prefixes.is_empty() && ring_kind(k) && x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "yl" && !x.suffixes[0].locants.is_empty(),
    };
    let alkyl = |x: &SubstAst| {
        x.prefixes.is_empty()
            && match &x.parent.kind {
                ParentKind::Chain(_) => x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "yl" && x.suffixes[0].locants.is_empty(),
                ParentKind::Group(g) => x.suffixes.is_empty() && matches!(g.names[0], "methyl" | "ethyl"),
                _ => false,
            }
    };
    s.prefixes
        .windows(2)
        .filter(|w| {
            w[0].mult == 1
                && w[1].mult == 1
                && w[1].locants.is_empty()
                && w[0].locants.is_empty()
                && matches!((&w[0].body, &w[1].body), (PrefixBody::Subst(a), PrefixBody::Subst(b)) if hetero(a) && alkyl(b))
        })
        .count()
}

pub(super) fn single_atom_parent(k: &ParentKind) -> bool {
    match k {
        ParentKind::Amine => true,
        ParentKind::Ring(def) => def.labels == "-" || def.name == "carbinol",
        // `dimethylcyclohexylsilyl chloride`: silyl, stannyl などの単核の基
        ParentKind::Group(g) => matches!(g.smiles, "[SiH3]" | "[SnH3]" | "[GeH3]" | "[PbH3]"),
        _ => false,
    }
}

/// `N-ethylphenoxyacetamide`, `N-ethylmorpholinoacetamide` を N-(ethylphenoxy) と読む解釈: N のロカントの
/// 接頭語で、ロカントのない鎖のアルキルを N のない基 (phenoxy, 環の `-ino` の基) に入れ子にしたもの。
/// PubChem/OPSIN は兄弟 (N-ethyl と phenoxy) で読む (build の regroup_variants の規則と揃える)
pub(super) fn alkyl_nested_after_n_locant(s: &SubstAst) -> usize {
    s.prefixes
        .iter()
        .filter(|p| {
            !p.locants.is_empty()
                && p.locants.iter().all(|l| l.text.starts_with('N'))
                && matches!(&p.body, PrefixBody::Subst(x) if x.span.end == p.span.end
                    && x.prefixes.len() == 1
                    && x.prefixes[0].locants.is_empty()
                    && matches!(&x.parent.kind, ParentKind::Group(g) if crate::build::N_FREE_CARRIERS.contains(&g.names[0]))
                    && matches!(&x.prefixes[0].body, PrefixBody::Subst(i) if matches!(i.parent.kind, ParentKind::Chain(_)) && i.prefixes.is_empty()))
        })
        .count()
}

