//! 置換命名: 母体に接頭語・接尾語・立体を付ける。


use crate::ast::*;
use crate::dialect::{Dialect, DialectSet, FeatureKind};
use super::{BuildError, Ctx, IN_MULT_UNIT, MAX_SUBST_STEPS, R, SI_GROUP_ONE, SUBST_STEPS};
use super::frag::Frag;
use super::parent::{build_conjunctive, build_parent};
use super::prefix::{add_bridges, apply_hydrogen_prefixes, apply_perhalo, attach_prefixes, imply_lambda4_by_prefixes, remove_deoxy_oxygens};
use super::regroup::{amine_numbered_prefixes, element_locants_after_carrier, front_locants_as_unsaturation, indicated_h_to_ring_prefix, methyl_one_into_ring, prefixes_into_unlocanted_pair, primed_ring_locants, regroup_variants};
use super::stereo::resolve_stereo;
use super::suffix::{apply_all_unsat, apply_isotopes, apply_suffixes, assign_front_locants, infer_suffix_sites, place_ketones_off_terminals};

/// 置換命名の語 1 つを組み立てる。
///
/// PubChem (Lexichem) は接頭語の入れ子を括弧なしでつなげて書く
/// (`2-phenylethylamino` = (2-phenylethyl)amino、`(4-nitrophenyl)sulfonylamino`)。
/// 括弧のない接頭語が前の接頭語にハイフンなしで続くときは、前の接頭語をそれに入れ子にした読みを
/// 先に試し ([`regroup_variants`])、だめなら書かれたままの読みに戻る。
pub(super) fn build_subst(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    let outside = ctx.pending_oxides.is_some();
    let flags = (ctx.no_omega, IN_MULT_UNIT.with(|c| c.get()), SI_GROUP_ONE.with(|c| c.get()));
    let id = || (format!("{s:?}"), flags.0, flags.1, flags.2);
    if !outside && !ctx.failed.is_empty() {
        if let Some(e) = ctx.failed.get(&id()) {
            return Err(e.clone());
        }
    }
    let r = build_subst_uncached(s, ctx);
    if let (Err(e), false) = (&r, outside) {
        ctx.failed.insert(id(), e.clone());
    }
    r
}

fn build_subst_uncached(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    if SUBST_STEPS.with(|c| {
        let v = c.get().saturating_add(1);
        c.set(v);
        v > MAX_SUBST_STEPS
    }) {
        return Err(BuildError::Unsupported("too many regrouping alternatives".into()));
    }
    if let Some(m) = indicated_h_to_ring_prefix(s) {
        return build_subst(&m, ctx);
    }
    if let Some(m) = amine_numbered_prefixes(s) {
        return build_subst(&m, ctx);
    }
    if let Some(m) = methyl_one_into_ring(s) {
        let mark = ctx.mark();
        if let Ok(f) = build_subst(&m, ctx) {
            return Ok(f);
        }
        ctx.rollback(mark);
    }
    let variants = regroup_variants(s);
    if variants.is_empty() {
        return build_subst_plain(s, ctx);
    }
    let mark = ctx.mark();
    let mut first_err = None;
    // 多位置の母体では、ロカントのない接頭語が既定位置に黙って付くので入れ子の読みを先にする。
    // `benzylamine` の amine を母体にした旧形式では兄弟の並び (`N-methylbenzylamine`)。
    // CAS `Silane, dimethyl(4-cyanophenoxy)butoxy-`: 単核の母体の置換基が 4 つなら全部その原子に付く
    // (`Stibine, bis(pentafluorophenyl)phenyl-`, `Phosphonium, triphenylpropyl-` も同じ: 接頭語の数が中心の原子価に等しい)
    let mono_valence = |d: &crate::lexicon::RingDef| -> Option<u32> {
        if d.labels != "-" {
            return None;
        }
        Some(match d.smiles {
            "B" | "P" | "[As]" | "[Sb]" | "[Bi]" => 3,
            "[Si]" | "[Ge]" | "[Sn]" | "[Pb]" | "[N+]" | "[P+]" | "[As+]" | "[Sb+]" => 4,
            // `...methyl-[...]oxidanium` (2013 の名前) は入れ子のまま
            _ => return None,
        })
    };
    // `[(4-methylphenyl)sulfonyl]benzylamino` (PubChem, OPSIN): amino の前の括弧の接頭語の後の benzyl, phenyl は
    // 括弧のものを受けず、両方 N に付く (`(4-chlorophenyl)methylamino` は入れ子のまま)
    let amino_bracket = matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "amino")
        && s.prefixes.len() == 2
        && s.prefixes.iter().all(|p| p.locants.is_empty() && p.mult == 1)
        && matches!(&s.prefixes[0].body, PrefixBody::Subst(x) if x.span.start > s.prefixes[0].span.start && x.span.end < s.prefixes[0].span.end)
        && matches!(&s.prefixes[1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "benzyl" | "phenyl")));
    let plain_first = matches!(s.parent.kind, ParentKind::Amine)
        || amino_bracket
        // `methylphenylcarbinol` = 1-phenylethanol: carbinol の前の基は全部その炭素に
        || matches!(s.parent.kind, ParentKind::Ring(d) if d.name == "carbinol") && s.prefixes.iter().all(|p| p.locants.is_empty())
        // (`2-ethylhexyldichlorosilane`: 単核の母体に 1 以外の番号はないので、番号付きの接頭語は入れ子に)
        // (`diphenylmethylsilyl`: silyl の 3 つの位置が埋まる)
        // (`chlorohexylmethylsilyl` は (6-chlorohexyl)methylsilyl: 炭化水素の基だけのとき)
        || matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "silyl")
            && s.prefixes.iter().map(|p| p.mult).sum::<u32>() == 3
            && s.prefixes.iter().all(|p| p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "methyl" | "ethyl"))))
        || matches!(s.parent.kind, ParentKind::Ring(d) if mono_valence(d) == Some(s.prefixes.iter().map(|p| p.mult).sum::<u32>()))
            && s.prefixes.iter().all(|p| p.locants.iter().all(|l| l.text == "1" || !l.text.starts_with(|c: char| c.is_ascii_digit())));
    // `(3,5-dimethylcyclohexyl)(ethyl)imino-λ6-sulfanone`, `(imino)methyl-λ6-sulfanone`: λ 標記の単核の母体で、
    // 書かれたままの読みで中心の原子価がちょうど埋まれば兄弟の並び
    // (O, N の陽イオン・陰イオン `oxidanium`, `azanide` は入れ子のまま)
    let mono_lambda = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-"
        && ["S", "Se", "Te", "P", "As", "Sb", "Si", "Ge", "Sn", "B", "I"].iter().any(|e| d.smiles.trim_matches(|c| c == '[' || c == ']') == *e || d.smiles.starts_with(&format!("[{e}H")) || d.smiles.starts_with(&format!("{e}(=")) || d.smiles.starts_with(&format!("[{e}+")) ));
    // `methyliminophosphane` = (methylimino)phosphane (PubChem): 括弧のない接頭語がアルファベット順でなければ
    // 兄弟の並びではない (兄弟なら imino(methyl) と書く) ので、前のものは後ろのものへ入れ子
    let alpha_name = |p: &PrefixAst| -> Option<String> {
        let PrefixBody::Subst(x) = &p.body else { return None };
        if !x.prefixes.is_empty() || p.mult != 1 || !p.locants.is_empty() {
            return None;
        }
        match &x.parent.kind {
            ParentKind::Group(g) => Some(g.names[0].to_string()),
            ParentKind::Chain(n) if x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"] && x.parent.unsat.is_empty() => {
                ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"].get((*n as usize).wrapping_sub(1)).map(|st| format!("{st}yl"))
            }
            _ => None,
        }
    };
    let out_of_order = s.prefixes.windows(2).any(|w| {
        w[0].span.end == w[1].span.start && matches!((alpha_name(&w[0]), alpha_name(&w[1])), (Some(a), Some(b)) if a > b)
    });
    if !plain_first && mono_lambda && !out_of_order {
        if let Ok(f) = build_subst_plain(s, ctx) {
            let center = (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem != "C" && f.atoms[i].elem != "H");
            if center.is_some_and(|c| f.free_valence_strict(c) == 0) {
                return Ok(f);
            }
        }
        ctx.rollback(mark);
    }
    if plain_first {
        match build_subst_plain(s, ctx) {
            Ok(f) => return Ok(f),
            Err(e) => {
                ctx.rollback(mark);
                first_err = Some(e);
            }
        }
    }
    let tail: Option<(&SubstAst, bool)> = if plain_first { None } else { Some((s, false)) };
    let outer = ctx.no_omega;
    // 直前の読み (ロカントを内側に残したもの) がロカントの誤りで失敗したら、そのロカントは内側のものでない:
    // 外へ移した読みでも末端の規則を使う (`4-nitroethylbenzene` = 4-(2-nitroethyl), OPSIN と同じ)
    let mut prev_locant_err = false;
    for (v, moved) in variants.iter().map(|(v, m)| (v, *m)).chain(tail) {
        ctx.no_omega = outer || (moved && !prev_locant_err);
        let r = build_subst_plain(v, ctx);
        ctx.no_omega = outer;
        prev_locant_err = matches!(r, Err(BuildError::Locant(_)));
        match r {
            Ok(f) => {
                if !std::ptr::eq(v, s) {
                    ctx.feature(
                        FeatureKind::UnbracketedNesting,
                        s.span.clone(),
                        DialectSet::of(&[Dialect::PubChem]),
                        "nested substituent prefixes written without enclosing marks",
                    );
                }
                return Ok(f);
            }
            Err(e) => {
                ctx.rollback(mark);
                first_err.get_or_insert(e);
            }
        }
    }
    // 書かれたままの読みのエラーを返す
    Err(build_subst_plain(s, ctx).err().or(first_err).unwrap_or(BuildError::Internal("regroup".into())))
}

pub(super) fn build_subst_plain(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    // CAS `1,1,1-triethylsilyl`: 単核の基の原子を 1 と書く (ロカント 1 を複数並べたときだけ)
    let ones = s.prefixes.iter().any(|p| p.locants.len() >= 2 && p.locants.iter().all(|l| l.text == "1"));
    let prev = SI_GROUP_ONE.with(|c| c.replace(ones));
    let r = build_subst_plain_inner(s, ctx);
    SI_GROUP_ONE.with(|c| c.set(prev));
    r
}

fn build_subst_plain_inner(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    // 基 (`benzyl`) は結合点を持っているので、結合点を作る接尾語 (`sulfonyl`) は付かない
    if matches!(s.parent.kind, ParentKind::Group(_)) && s.suffixes.iter().any(|x| x.def.attach_order.is_some()) {
        return Err(BuildError::Semantic("group with a substituent suffix".into()));
    }
    let conj = matches!(s.parent.kind, ParentKind::Conjunctive { .. });
    let mut f = if let ParentKind::Conjunctive { ring, chain, at, mult } = &s.parent.kind {
        build_conjunctive(s, ring, chain, at, *mult, ctx)?
    } else {
        build_parent(&s.parent, s, ctx)?
    };
    // 母体の番号を見て決まる構文木の読み替え
    let primed = primed_ring_locants(s, &f);
    let s = primed.as_ref().unwrap_or(s);
    let paired = prefixes_into_unlocanted_pair(s, &f);
    let s = paired.as_ref().unwrap_or(s);
    let reordered = element_locants_after_carrier(s, &f);
    let s = reordered.as_ref().unwrap_or(s);
    let fronted = front_locants_as_unsaturation(s);
    let s = fronted.as_ref().unwrap_or(s);
    reject_omitted_locants(s)?;

    remove_deoxy_oxygens(&mut f, s)?;
    let mut unsat = if conj { vec![] } else { s.parent.unsat.clone() };
    let mut suffixes = if conj { vec![] } else { s.suffixes.clone() };
    if !conj {
        assign_front_locants(s, &mut suffixes, &mut unsat)?;
    }
    apply_hydrogen_prefixes(&mut f, s, &suffixes, ctx)?;
    add_bridges(&mut f, s)?;
    place_ketones_off_terminals(&f, s, &mut suffixes, &unsat);
    apply_all_unsat(&mut f, &suffixes, &unsat, ctx)?;
    infer_suffix_sites(&mut f, s, &mut suffixes);
    apply_suffixes(&mut f, &suffixes, ctx)?;

    // 同位体 (`(18F)fluoro`, `(13C)methanol`, `(2H3)methyl`): 母体と接尾語の原子に付ける
    // PubChem `4-iodo-N,N-dimethyl(125I)aniline`: 母体に元素がなければ置換基を付けた後で付ける
    let mut deferred_isotopes: Vec<&[crate::ast::IsotopeSpec]> = Vec::new();
    for pre in &s.prefixes {
        if let PrefixBody::Isotope(specs) = &pre.body {
            let missing = specs.iter().any(|(_, el, count, locs)| locs.is_empty() && el != "H" && f.atoms.iter().filter(|a| a.elem == *el && a.isotope.is_none()).count() < *count as usize);
            if missing {
                deferred_isotopes.push(specs);
                continue;
            }
            apply_isotopes(&mut f, specs)?;
        }
    }

    reject_far_locant_on_benzene(s, &suffixes)?;
    imply_lambda4_by_prefixes(&mut f, s);
    let pre_start = attach_prefixes(&mut f, s, ctx)?;
    apply_perhalo(&mut f, s, &pre_start);

    // `(4-chlorophenyl)phenylmethanone`: methanone は置換基 2 つ (1 つなら -al の名前になる)
    if matches!(s.parent.kind, ParentKind::Chain(1)) && f.attach.is_empty() && !IN_MULT_UNIT.with(|c| c.get()) && suffixes.iter().any(|x| x.def.names.contains(&"one") || x.def.names.contains(&"thione")) {
        if let Some(c) = f.find_label("1") {
            // 置換基のない `methanone` も読まない (PubChem `Iron(5+);methanone` の methanone は CO 配位子)
            if f.free_valence(c) > 0 {
                return Err(BuildError::Semantic("methanone with one substituent".into()));
            }
        }
    }

    for specs in deferred_isotopes {
        apply_isotopes(&mut f, specs)?;
    }

    // 立体
    for st in &s.stereo {
        resolve_stereo(&mut f, st, s.stereo_qualifier, ctx);
    }
    Ok(f)
}

/// ロカントを省略できない母体で省略された名前は採らない。
fn reject_omitted_locants(s: &SubstAst) -> R<()> {
    // ステロイド・ヌクレオシドの母体ではロカントを省略しない (`cholestanone`, `stigmastenol`, `bromocytidine` は
    // 位置が決まらない。PubChem の構造も 1' 位などまちまち)
    // (テルペンの `2-pinanol`, `3-pinanone` は CAS の前置のロカント)
    if matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some() && !matches!(d.name, "pinane" | "carane" | "menthane" | "bornane" | "norpinane") || matches!(d.name, "cardenolide" | "bufadienolide") || d.labels.contains("O4'"))
        && (s.parent.unsat.iter().any(|u| u.locants.is_empty())
            || s.suffixes.iter().any(|x| x.locants.is_empty() && x.def.attach_order.is_none())
            || s.prefixes.iter().any(|p| p.locants.is_empty() && matches!(p.body, PrefixBody::Subst(_) | PrefixBody::Hydro | PrefixBody::Bridge(_))))
    {
        return Err(BuildError::Locant("locants omitted on a steroid or nucleoside parent".into()));
    }
    // 旧 CAS の `toluene-2,4-diamine`: toluene の接尾語は位置を書いたものだけ
    if matches!(&s.parent.kind, ParentKind::Ring(d) if matches!(d.name, "toluene" | "coumarin") && d.allow_suffix) && s.suffixes.iter().any(|x| x.locants.is_empty()) {
        return Err(BuildError::Locant("suffix without locant on toluene or coumarin".into()));
    }
    Ok(())
}

/// 置換基が 1 つのベンゼンにロカント 2 以上 (`2-heptynylbenzene`) はない: ロカントは置換基のもの
fn reject_far_locant_on_benzene(s: &SubstAst, suffixes: &[SuffixAst]) -> R<()> {
    if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "benzene") && suffixes.is_empty() {
        let subs: Vec<&PrefixAst> = s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_))).collect();
        // 鎖の不飽和の位置として読めるとき (`2-heptynyl` = hept-2-yn-1-yl) だけ
        let unsat_chain = |p: &PrefixAst| {
            let l: u32 = p.locants[0].text.parse().unwrap_or(0);
            matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(n) if l >= 2 && l < n) && !x.parent.unsat.is_empty() && x.parent.unsat.iter().all(|u| u.locants.is_empty()))
                // `3-benzylsulfonylpropylbenzene` = (3-benzylsulfonylpropyl)benzene
                // `2-chloroethoxybenzene`, `4-chlorophenoxybenzene`: 鎖でない基でも
                || matches!(&p.body, PrefixBody::Subst(x) if l >= 2 && !matches!(x.parent.kind, ParentKind::Chain(n) if l > n)
                    && x.parent.unsat.iter().all(|u| u.locants.is_empty())
                    && x.prefixes.iter().any(|q| matches!(q.body, PrefixBody::Subst(_)))
                    && x.prefixes.iter().all(|q| q.locants.is_empty()))
        };
        if subs.len() == 1 && subs[0].mult == 1 && subs[0].locants.len() == 1 && subs[0].locants[0].text != "1" && unsat_chain(subs[0]) {
            return Err(BuildError::Locant("single substituent on benzene with locant other than 1".into()));
        }
    }
    Ok(())
}
