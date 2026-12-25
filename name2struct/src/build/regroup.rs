//! 構文木の読み替え: 括弧のない接頭語の入れ子の候補など。

use crate::ast::*;
use crate::lexicon::AcidForm;
use super::frag::Frag;
use super::locate::atom_at;

/// `1-benzyl-1H-indol-5-ylmethanol`: 鎖などの母体の前の指示水素 `1H-` は、すぐ後の環の基のもの。
/// その基の中に移す (そうすると前の `1-benzyl` を入れ子にできる)。
pub(super) fn indicated_h_to_ring_prefix(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Chain(_) | ParentKind::Group(_) | ParentKind::Amine) {
        return None;
    }
    let ps = &s.prefixes;
    let i = (0..ps.len().saturating_sub(1)).find(|&i| {
        matches!(ps[i].body, PrefixBody::IndicatedH)
            && ps[i].span.end + 1 >= ps[i + 1].span.start
            && ps[i + 1].locants.is_empty()
            && ps[i + 1].mult == 1
            && matches!(&ps[i + 1].body, PrefixBody::Subst(x) if x.span == ps[i + 1].span && matches!(x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. }))
    })?;
    let mut m = s.clone();
    let h = m.prefixes.remove(i);
    let start = h.span.start;
    let next = &mut m.prefixes[i];
    next.span.start = start;
    if let PrefixBody::Subst(x) = &mut next.body {
        x.span.start = start;
        x.prefixes.insert(0, h);
    }
    Some(m)
}

/// `(1-phenylmethyl-1H-imidazol-4-ylmethyl)`: 1 炭素の基 (methyl) の母体には 1 のロカントは要らない。
/// 1 の付いた接頭語はハイフンで続く環の基のもの (1-(phenylmethyl)-1H-imidazol-4-yl)
pub(super) fn methyl_one_into_ring(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Chain(1)) || !s.is_substituent() || s.prefixes.len() < 2 {
        return None;
    }
    let (last, run) = s.prefixes.split_last()?;
    let PrefixBody::Subst(r) = &last.body else { return None };
    let ring = matches!(r.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::BenzoHw { .. });
    // (`1-chlorocyclopropyl-(1,2,4-triazol-1-yl)-methyl` の括弧の環は別の基)
    if !ring || !last.locants.is_empty() || last.mult != 1 || r.span.start != last.span.start {
        return None;
    }
    // 1 の付いた接頭語から始まり、ハイフンなしで続く連なり (`1-phenyl` + `methyl`) の後にハイフンと環
    let p0 = &run[0];
    if p0.locants.len() != 1 || p0.locants[0].text != "1" || p0.mult != 1 {
        return None;
    }
    if !run.windows(2).all(|w| w[0].span.end == w[1].span.start && w[1].locants.is_empty()) || !run.iter().all(|p| matches!(p.body, PrefixBody::Subst(_))) {
        return None;
    }
    let end = run.last()?.span.end;
    if last.span.start != end + 1 {
        return None;
    }
    let mut r2 = (**r).clone();
    for (k, p) in run.iter().enumerate() {
        r2.prefixes.insert(k, p.clone());
    }
    let mut q = last.clone();
    q.span = p0.span.start..last.span.end;
    q.body = PrefixBody::Subst(Box::new(r2));
    let mut out = s.clone();
    out.prefixes = vec![q];
    Some(out)
}

/// `N-ethyl-2-methyl-N-nitrosoallylamine`: amine を母体にした旧形式で、数字のロカントの接頭語は
/// N の接頭語を挟んでいても母体の直前の基 (allyl) のもの
pub(super) fn amine_numbered_prefixes(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Amine) || s.prefixes.len() < 3 {
        return None;
    }
    let last = s.prefixes.last()?;
    let PrefixBody::Subst(g) = &last.body else { return None };
    if !last.locants.is_empty() || last.mult != 1 || last.span.end != s.parent.span.start {
        return None;
    }
    let numeric = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit()));
    let n_loc = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with('N'));
    let body = &s.prefixes[..s.prefixes.len() - 1];
    // 数字のロカントの接頭語の後に N の接頭語があるときだけ (隣り合うものは regroup が扱う)
    let first_num = body.iter().position(numeric)?;
    if !body[first_num + 1..].iter().any(n_loc) || !body.iter().all(|p| numeric(p) || n_loc(p)) {
        return None;
    }
    let mut g2 = (**g).clone();
    let mut keep = Vec::new();
    for p in body {
        if numeric(p) {
            g2.prefixes.push(p.clone());
        } else {
            keep.push(p.clone());
        }
    }
    let mut l2 = last.clone();
    l2.body = PrefixBody::Subst(Box::new(g2));
    keep.push(l2);
    let mut out = s.clone();
    out.prefixes = keep;
    Some(out)
}

/// 括弧なしの入れ子の読み替え候補。carrier c ごとに、直前の接頭語の連なり (長さ 1 から) を
/// c の一番内側へ入れる。連なりのロカントを c の内側に残す読み (B) と、
/// 先頭のロカントをまとめた接頭語に移す読み (A) を両方作る。
pub(super) fn regroup_variants(s: &SubstAst) -> Vec<(SubstAst, bool)> {
    let ps = &s.prefixes;
    let joined = |i: usize| ps[i].span.end == ps[i + 1].span.start;
    let linked = |i: usize| joined(i) || (ps[i].span.end + 1 == ps[i + 1].span.start && !ps[i + 1].locants.is_empty());
    let is_sub = |i: usize| matches!(ps[i].body, PrefixBody::Subst(_));
    // (carrier, 最大の連なりの長さ)
    let mut sites = Vec::new();
    for c in 1..ps.len() {
        // `4-bromo-phenylmethyl` (PubChem): ハイフンで区切ってもロカントがあれば入れ子にできる
        let hy = ps[c - 1].span.end + 1 == ps[c].span.start && !ps[c - 1].locants.is_empty();
        if !is_carrier(&ps[c]) || !(joined(c - 1) || hy) || !is_sub(c - 1) {
            continue;
        }
        // `aminophenylethyl`, `chlorophenylethyl acetate` は 2-amino-2-phenylethyl (OPSIN/PubChem と同じ):
        // 鎖の基の直前のロカントのない phenyl には、ロカントのない接頭語を入れ子にしない
        if c == ps.len() - 1
            && matches!(s.parent.kind, ParentKind::Chain(_))
            && s.is_substituent()
            && ps[c].locants.is_empty()
            && ps[c - 1].locants.is_empty()
            && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.is_empty())
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end == ps[c - 1].span.end)
        {
            continue;
        }
        // `formylhydroxyamino` は formyl(hydroxy)amino (OPSIN と同じ): hydroxy には入れ子にしない
        if matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "hydroxy") && x.prefixes.is_empty()) {
            continue;
        }
        // `trimethylpropoxysilane` は兄弟の並び: 括弧もロカントもない倍数付きの前の接頭語は
        // 入れ子にしない (`cyclopropylmethylamino` は入れ子)
        let bracketed = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end < ps[c - 1].span.end);
        // `tert-butyldimethylsilyloxy`, `triethylsilyloxy`: silyl の基の前の倍数付きアルキルは silyl のもの
        let silyl_carrier = is_silyl_carrier(&ps[c]);
        // (`trideuterio(13C)methylamino`: 重水素は続く基のもの)
        let deut = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "deuterio" | "tritio")));
        if ps[c - 1].locants.is_empty() && !bracketed && ps[c - 1].mult > 1 && !silyl_carrier && !deut {
            continue;
        }
        // `ethylmethylamino` は ethyl(methyl)amino: 鎖のアルキルを鎖のアルキルに入れ子にすると
        // ただの長い鎖になり、その名前は使われない
        let plain_chain = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty() && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"])
        };
        if !bracketed && ps[c - 1].locants.is_empty() && plain_chain(&ps[c - 1]) && plain_chain(&ps[c]) && ps[c].locants.is_empty() {
            continue;
        }
        // `benzylmethylamino`, `methylphenylamino`, `ethylphenylcarbamoyl` は N に両方 (OPSIN と同じ):
        // 置換基を 2 つ受ける N の基では、鎖のアルキルを芳香族の基へ、ベンジル類を鎖へ入れ子にしない
        // (`cyclopropylmethylamino`, `phenylethylamino` は入れ子)
        let n_carrier = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "amino" | "carbamoyl" | "phosphinoyl" | "phosphino"))
            || matches!(&s.parent.kind, ParentKind::Acid(d, _) if d.ic == "carbamic")
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.ends_with("carbamate"));
        // `(2-chloroethyl)ethylamino`, `(2-hydroxyethyl)methylamino` も N に両方 (OPSIN と同じ。
        // `(4-chlorophenyl)methylamino` は入れ子)
        let chain_based = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)));
        if n_carrier && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && chain_based(&ps[c - 1]) && plain_chain(&ps[c]) {
            continue;
        }
        // `methyloctanoylamino`, `methylbenzoylamino` は methyl(octanoyl)amino (OPSIN と同じ): ロカントのない
        // アルキルをアシルに入れ子にしない
        let acyl = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (
                matches!(x.parent.kind, ParentKind::Chain(_)) && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["oyl"]
                || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "acetyl" | "propionyl" | "butyryl" | "isobutyryl" | "valeryl" | "benzoyl"))))
        };
        if matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "amino") && c == ps.len() - 1 && !bracketed && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && plain_chain(&ps[c - 1]) && acyl(&ps[c]) {
            continue;
        }
        let aryl_group = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "phenethyl")) && x.prefixes.is_empty());
        let benzylic = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "benzyl" | "phenethyl")) && x.prefixes.is_empty());
        if n_carrier
            && c == ps.len() - 1
            && !bracketed
            && ps[c - 1].locants.is_empty()
            && ps[c - 1].mult == 1
            && ps[c].locants.is_empty()
            && (plain_chain(&ps[c - 1]) && aryl_group(&ps[c]) || benzylic(&ps[c - 1]) && plain_chain(&ps[c]))
        {
            continue;
        }
        // `butylmethylphenylsilyl`, `p-chlorophenylmethylphenylsiloxy`, `cyclohexylmethylphenylsilyl` (CAS/PubChem・OPSIN):
        // ケイ素などの中心には炭化水素の基を並べるだけ (methylphenyl を tolyl に、phenylmethyl を benzyl にしない)
        let si_carrier = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "silyl" | "stannyl" | "germyl"))
            // `p-chlorophenylmethylphenylsiloxy`: oxy の接頭語の並びの最後が silyl
            || ps[c + 1..].iter().any(|q| q.locants.is_empty() && matches!(&q.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "silyl")))
            || matches!(&s.parent.kind, ParentKind::Ring(d) if matches!(d.name, "silane" | "germane" | "stannane"));
        let hydrocarbyl = |p: &PrefixAst| {
            p.mult == 1
                && p.locants.is_empty()
                && matches!(&p.body, PrefixBody::Subst(x) if x.suffixes.iter().all(|y| y.def.names == ["yl"]) && x.parent.replacements.is_empty() && match &x.parent.kind {
                    ParentKind::Chain(_) | ParentKind::Cycle(_) => true,
                    ParentKind::Group(g) => matches!(g.names[0], "phenyl" | "benzyl" | "methyl" | "ethyl"),
                    ParentKind::Ring(d) => d.smiles.chars().all(|ch| matches!(ch, 'C' | 'c' | '1'..='9' | '=' | '(' | ')')),
                    _ => false,
                })
        };
        // (`phenylethyldimethylsilane` の phenylethyl は入れ子のまま)
        let methyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.iter().all(|y| y.def.names == ["yl"]) && (matches!(x.parent.kind, ParentKind::Chain(1)) || matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "methyl")));
        if si_carrier && !bracketed && (hydrocarbyl(&ps[c - 1]) || ps[c - 1].locants.is_empty() && aryl_group(&ps[c - 1])) && ps[c].locants.is_empty() && (methyl(&ps[c]) || aryl_group(&ps[c])) {
            continue;
        }
        // `3-[(2-hydroxyethyl)phenylamino]`, `[(isopropylamino)phenylmethyl]`: 括弧の接頭語 + ロカントのない phenyl +
        // N の基・鎖の基は、括弧の接頭語も兄弟 (OPSIN と PubChem。CAS は接頭語を並べるだけ)
        let chain_yl = matches!(s.parent.kind, ParentKind::Chain(_)) && s.is_substituent();
        let plain_phenyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.is_empty());
        if (n_carrier || chain_yl) && c == ps.len() - 1 && bracketed && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && plain_phenyl(&ps[c]) {
            continue;
        }
        // `2-(acetylmethylamino)`, `(benzoylmethylamino)`: アシルを methyl に入れ子にしない (N-アシル-N-メチル。OPSIN と同じ)
        // (`[[2-(5-aminotetrazol-1-yl)acetyl]methylamino]`: 括弧のアシルも N に。OPSIN と同じ)
        let acyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Acid(_, AcidForm::Acyl)) && (bracketed || x.prefixes.is_empty()));
        if n_carrier && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && acyl(&ps[c - 1]) && plain_chain(&ps[c]) {
            continue;
        }
        // `N,N-dimethylmethoxyacetamide`: 元素のロカント (N, O, S) の付いた接頭語は、その元素を持たない
        // 鎖や基に入れ子にしない (N,N-di(methylmethoxy) にはしない)
        // (`N-(4-chlorophenyl)sulfonyl` は N-[(4-chlorophenyl)sulfonyl]: 括弧付きは入れ子にする)
        // (`N-biphenyl-4-ylmethyl`, `N-pyridin-2-ylmethyl`: 位置付きの環の yl に続けて書いた methyl は入れ子)
        let ring_yl_joined = joined(c - 1)
            && ps[c - 1].mult == 1
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::Assembly { .. } | ParentKind::Cycle(_) | ParentKind::BenzoHw { .. })
                && x.suffixes.last().is_some_and(|sx| sx.def.names == ["yl"] && !sx.locants.is_empty()));
        // (`N-pentadecafluorooctanoyl`: ロカントの数が倍数と合わなければ、そのロカントは入れ子全体のもの)
        let el_locs = !bracketed
            && !ring_yl_joined
            && !ps[c - 1].locants.is_empty()
            && ps[c - 1].locants.len() == ps[c - 1].mult as usize
            && ps[c - 1].locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_uppercase()));
        if el_locs {
            let els: Vec<String> = ps[c - 1].locants.iter().map(|l| l.text.chars().take_while(|ch| ch.is_ascii_alphabetic()).collect()).collect();
            let lacks = match &ps[c].body {
                PrefixBody::Subst(x) => match &x.parent.kind {
                    ParentKind::Chain(_) => x.prefixes.is_empty(),
                    ParentKind::Group(g) => x.prefixes.is_empty() && els.iter().all(|e| !g.smiles.contains(e.as_str())),
                    _ => false,
                },
                _ => false,
            };
            if lacks {
                continue;
            }
        }
        // `N-acetyl-cyclohexylamino`, `N-(butylaminocarbonyl)-cyclohexylamino`: 元素のロカントの接頭語を
        // 炭素環の基に入れ子にすると結合点 (1 位) に付いてしまう。括弧の有無によらず入れ子にしない
        let el_any = !ps[c - 1].locants.is_empty() && ps[c - 1].locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_uppercase()));
        if el_any && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Cycle(_)) && x.prefixes.is_empty() && ps[c].locants.is_empty()) {
            continue;
        }
        // `N-(phenylaminocarbonyl)-methylamino`: 元素のロカントの接頭語は炭素の鎖に入らない (括弧があっても)
        if el_any && !ring_yl_joined && n_carrier && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty()) {
            continue;
        }
        // `[(4-chlorophenyl)phenylmethylene]`: 環の基をロカントなしの phenyl に入れ子にしない (OPSIN と同じ)
        let ring_sub = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::Cycle(_))
                || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "naphthyl")))
        };
        if c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && aryl_group(&ps[c]) && ring_sub(&ps[c - 1]) {
            continue;
        }
        let mut k = 1;
        while k < c && is_sub(c - 1 - k) && linked(c - 1 - k) {
            k += 1;
        }
        sites.push((c, k, joined(c - 1)));
    }
    if sites.is_empty() || sites.len() > 3 {
        return elem_locant_forward(s).map(|s2| regroup_variants(&s2)).unwrap_or_default();
    }
    // 各 site の選択肢: (連なりの長さ, ロカントを外へ)
    let mut choices: Vec<Vec<(usize, u8)>> = Vec::new();
    for &(c, kmax, tight) in &sites {
        let mut v = Vec::new();
        // carrier の内側にさらに carrier があるか (`sulfanylethyl`): ロカントをその内側の接頭語に移す読みも作る
        let nested = matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.first().is_some_and(is_carrier));
        // ハイフンでつないだ連なり (`1-cyclohexyl-2-oxo-pyrrolidin-3-yl`) は全部を入れる
        // `2-ethyl-2-methylbutylamino`, `2-ethyl-2-methylbutanoylamino`: 数字のロカントを持つ接頭語が
        // 数字の位置のない N の基に残る読みはありえないので、全部を入れる読みを先に
        let digit_locs = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit()));
        let no_digit_parent = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "amino" | "imino" | "carbamoyl" | "sulfamoyl" | "oxy" | "sulfanyl" | "carbonyl" | "sulfonyl"));
        // `tert-butyldimethylsilyloxy`: silyl は前のロカントのないアルキルを全部受ける
        // (先頭のロカント `1-cyclohexyldimethylsilyloxy` は全体の位置: 外へ出す読みを先に)
        let silyl_all = is_silyl_carrier(&ps[c]) && (c - kmax + 1..c).all(|i| ps[i].locants.is_empty());
        let silyl_out = silyl_all && !ps[c - kmax].locants.is_empty();
        let ks: Vec<usize> = if silyl_all || tight && no_digit_parent && c == ps.len() - 1 && (c - kmax..c).all(|i| digit_locs(&ps[i])) {
            (1..=kmax).rev().collect()
        } else {
            ((if tight { 1 } else { kmax })..=kmax).collect()
        };
        for k in ks {
            if silyl_out && k == kmax {
                v.push((k, 1));
            }
            v.push((k, 0));
            // `2-ethylsulfanylethyl` = 2-(ethylsulfanyl)ethyl
            if nested && !ps[c - k].locants.is_empty() {
                v.push((k, 2));
            }
            v.push((k, 1));
        }
        // 使わない (k = 0): 後ろの site が丸ごと取り込んで内側で入れ子にする
        // (`3-(4-chlorophenyl)sulfanylpropanoylamino`)
        if sites.len() > 1 {
            v.push((0, 0));
        }
        choices.push(v);
    }
    let mut out = Vec::new();
    let mut idx = vec![0usize; sites.len()];
    'outer: loop {
        // 連なりが重ならないこと
        let mut ok = true;
        let mut prev_c: Option<usize> = None;
        let mut used = 0;
        for w in 0..sites.len() {
            let (c, _, _) = sites[w];
            let (k, _) = choices[w][idx[w]];
            if k == 0 {
                continue;
            }
            used += 1;
            if prev_c.is_some_and(|pc| c - k <= pc) {
                ok = false;
            }
            prev_c = Some(c);
        }
        // 使わなかった site が、取り込む側の範囲に丸ごと入っていること
        for w in 0..sites.len() {
            if choices[w][idx[w]].0 != 0 {
                continue;
            }
            let c0 = sites[w].0;
            let covered = (w + 1..sites.len()).any(|x| {
                let (k, _) = choices[x][idx[x]];
                k > 0 && sites[x].0 - k < c0
            });
            if !covered {
                ok = false;
            }
        }
        if used == 0 {
            ok = false;
        }
        // 内側の接頭語にロカントを移す読みは、その接頭語にロカントがないときだけ
        for w in 0..sites.len() {
            if choices[w][idx[w]].1 == 2 && !innermost_prefix(&mut ps[sites[w].0].clone()).locants.is_empty() {
                ok = false;
            }
        }
        // `1-oxo-1-phenylmethoxypropan-2-yl`: 1 炭素の carrier (methoxy, methyl) の中の 1 は意味がない。
        // ロカントを内側に残す読みは作らない (1-(phenylmethoxy))
        for w in 0..sites.len() {
            let (k, mode) = choices[w][idx[w]];
            let c = sites[w].0;
            let one_c = matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "methoxy" | "methyl" | "methylthio" | "methylsulfanyl"))
                || matches!(x.parent.kind, ParentKind::Chain(1)) && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]));
            if k > 0 && mode == 0 && one_c && ps[c].locants.is_empty() && !ps[c - k].locants.is_empty() && ps[c - k].locants.iter().all(|l| l.text == "1") {
                ok = false;
            }
        }
        if ok {
            let mut np: Vec<PrefixAst> = Vec::new();
            let mut i = 0;
            let mut si = 0;
            while i < ps.len() {
                while si < sites.len() && choices[si][idx[si]].0 == 0 {
                    si += 1;
                }
                if si < sites.len() {
                    let (c, _, _) = sites[si];
                    let (k, mode) = choices[si][idx[si]];
                    if i == c - k {
                        let mut absorbed: Vec<PrefixAst> = ps[c - k..c].to_vec();
                        let mut carrier = ps[c].clone();
                        carrier.span = ps[c - k].span.start..ps[c].span.end;
                        // mode 1: ロカントと倍数を carrier へ。mode 2: 一番内側の carrier 接頭語へ
                        let target: &mut PrefixAst = if mode == 2 { innermost_prefix(&mut carrier) } else { &mut carrier };
                        if mode != 0 {
                            // `2-dichloroacetamido`, `2-bis(2-methoxyphenyl)phosphanyl` (PubChem): ロカントの数が倍数と
                            // 合わなければ倍数は内側のもの (2-(dichloroacetamido))。ロカントだけを外へ
                            let n_loc = absorbed[0].locants.len();
                            let keep_mult = absorbed[1..].iter().all(|p| !is_carrier(p)) && n_loc > 0 && n_loc != absorbed[0].mult as usize;
                            target.locants = std::mem::take(&mut absorbed[0].locants);
                            if !keep_mult {
                                target.mult = absorbed[0].mult;
                                target.mult_form = absorbed[0].mult_form;
                                absorbed[0].mult = 1;
                                absorbed[0].mult_form = MultForm::None;
                            }
                        }
                        let inner = innermost(target);
                        let tail = std::mem::take(&mut inner.prefixes);
                        inner.prefixes = absorbed;
                        inner.prefixes.extend(tail);
                        np.push(carrier);
                        i = c + 1;
                        si += 1;
                        continue;
                    }
                }
                np.push(ps[i].clone());
                i += 1;
            }
            let mut v = s.clone();
            v.prefixes = np;
            let moved = (0..sites.len()).any(|w| choices[w][idx[w]].0 != 0 && choices[w][idx[w]].1 != 0 && !ps[sites[w].0 - choices[w][idx[w]].0].locants.is_empty());
            out.push((v, moved));
            if out.len() >= 24 {
                break 'outer;
            }
        }
        // 次の組み合わせ
        let mut w = 0;
        loop {
            if w == idx.len() {
                break 'outer;
            }
            idx[w] += 1;
            if idx[w] < choices[w].len() {
                break;
            }
            idx[w] = 0;
            w += 1;
        }
    }
    // `2-ethyl-N-methylpentanoylamino` (PubChem `2-ethyl-N-methylpentanamido`): 数字のロカントの接頭語と
    // アシルの間の N- の接頭語を前に出した並びでも入れ子を試す
    if let Some(s2) = elem_locant_forward(s) {
        out.extend(regroup_variants(&s2));
    }
    out
}

/// [数字のロカントの接頭語, 元素のロカントの接頭語, 続けて書いた担い手] → [元素, 数字, 担い手] (span は並べ替えに合わせる)。
fn elem_locant_forward(s: &SubstAst) -> Option<SubstAst> {
    let ps = &s.prefixes;
    let elem = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
    let numeric = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit()));
    for i in 1..ps.len().saturating_sub(1) {
        let acyl = matches!(&ps[i + 1].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Acid(_, AcidForm::Acyl))
            || x.suffixes.last().is_some_and(|sx| sx.def.names.iter().any(|n| n.ends_with("oyl"))));
        if !(numeric(&ps[i - 1]) && elem(&ps[i]) && acyl && is_carrier(&ps[i + 1]) && ps[i].span.end == ps[i + 1].span.start) {
            continue;
        }
        if !matches!(ps[i - 1].body, PrefixBody::Subst(_)) || !matches!(ps[i].body, PrefixBody::Subst(_)) {
            continue;
        }
        let mut s2 = s.clone();
        let (p, q, c) = (ps[i - 1].clone(), ps[i].clone(), ps[i + 1].span.start);
        let mut q2 = q.clone();
        q2.span = p.span.start..p.span.start + (q.span.end - q.span.start);
        let mut p2 = p.clone();
        let plen = p.span.end - p.span.start;
        p2.span = c - plen..c;
        s2.prefixes[i - 1] = q2;
        s2.prefixes[i] = p2;
        return Some(s2);
    }
    None
}

/// 括弧なしで書かれた、他の接頭語の入れ子を受ける接頭語 (ロカントなし・倍数なし・括弧なし)。
fn is_carrier(pre: &PrefixAst) -> bool {
    // (`(13C)methyl`: 同位体の記述子だけを前に持つ基も受ける)
    matches!(&pre.body, PrefixBody::Subst(x) if pre.locants.is_empty() && pre.mult == 1 && (x.span == pre.span || x.span.end == pre.span.end && !x.prefixes.is_empty() && x.prefixes.iter().all(|q| matches!(q.body, PrefixBody::Isotope(_)))) && !branched_group(x))
}

/// 番号のない枝分かれの慣用基 (isobutyl, isohexyloxy): 入れ子を受けない
fn branched_group(x: &SubstAst) -> bool {
    matches!(&x.parent.kind, ParentKind::Group(d) if d.labels.is_none() && d.names[0].starts_with("iso"))
}

/// 接頭語 `pre` の中の、入れ子を受ける一番内側の接頭語 (`sulfanylethyl` なら sulfanyl)。
fn innermost_prefix(pre: &mut PrefixAst) -> &mut PrefixAst {
    let nested = matches!(&pre.body, PrefixBody::Subst(x) if x.prefixes.first().is_some_and(is_carrier));
    if !nested {
        return pre;
    }
    let PrefixBody::Subst(x) = &mut pre.body else { unreachable!() };
    innermost_prefix(&mut x.prefixes[0])
}

/// 接頭語 `pre` の中の、入れ子を受ける一番内側の置換基 (`ethylamino` なら ethyl)。
fn innermost(pre: &mut PrefixAst) -> &mut SubstAst {
    let PrefixBody::Subst(x) = &mut pre.body else { unreachable!() };
    if x.prefixes.first().is_some_and(is_carrier) {
        return innermost(&mut x.prefixes[0]);
    }
    x
}

/// `silyl`, `stannyl` (と `silyloxy` = oxy に silyl を入れ子にした形): 前のアルキルを全部受ける基。
fn is_silyl_carrier(p: &PrefixAst) -> bool {
    let silyl = |x: &SubstAst| x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "silyl" | "stannyl" | "germyl" | "silylidene" | "germylidene"));
    matches!(&p.body, PrefixBody::Subst(x) if silyl(x)
        || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "oxy" | "thio"))
            && matches!(x.prefixes.as_slice(), [q] if q.locants.is_empty() && matches!(&q.body, PrefixBody::Subst(y) if silyl(y))))
}

/// PubChem `2,4-dimethylacetophenone`: 環の番号に ' のある母体で、' のない番号が 1 つでも当てはまらなければ
/// 全部 ' 付きと読む (2 は側鎖でなく 2')
pub(super) fn primed_ring_locants(s: &SubstAst, f: &Frag) -> Option<SubstAst> {
    let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
    let primed = |t: &str| digits(t) && f.find_label(t).is_none() && f.find_label(&format!("{t}'")).is_some();
    if !s.prefixes.iter().flat_map(|p| p.locants.iter()).any(|l| primed(&l.text)) {
        return None;
    }
    let mut c = s.clone();
    for p in c.prefixes.iter_mut() {
        for l in p.locants.iter_mut() {
            if digits(&l.text) && f.find_label(&format!("{}'", l.text)).is_some() {
                l.text = format!("{}'", l.text);
            }
        }
    }
    Some(c)
}

/// `4,4'-dichlorodiphenylamine`, `3,3'-dichloro-4,4'-bis(...)diphenylmethane`: 母体に無い番号は、ロカントのない
/// di の基 (phenyl) の 1 つ目 (プライムなし) と 2 つ目 (プライム) のもの
pub(super) fn prefixes_into_unlocanted_pair(s: &SubstAst, f: &Frag) -> Option<SubstAst> {
    let num = |t: &str| {
        let b = t.trim_end_matches('\'');
        t.len() - b.len() <= 1 && !b.is_empty() && b.chars().all(|c| c.is_ascii_digit())
    };
    let dup = s.prefixes.iter().position(|p| {
        p.mult == 2 && p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.is_substituent() && !matches!(x.parent.kind, ParentKind::Chain(_)) && !matches!(&x.parent.kind, ParentKind::Group(g) if g.labels.is_none()))
    });
    let others: Vec<usize> = (0..s.prefixes.len()).filter(|&i| Some(i) != dup).collect();
    let ok = dup.is_some()
        && !others.is_empty()
        && others.iter().all(|&i| {
            let p = &s.prefixes[i];
            matches!(p.body, PrefixBody::Subst(_)) && !p.locants.is_empty() && p.locants.len() == p.mult as usize && p.locants.iter().all(|l| num(&l.text))
        })
        && others.iter().flat_map(|&i| s.prefixes[i].locants.iter()).all(|l| atom_at(f, l).is_err());
    if let (true, Some(d)) = (ok, dup) {
        let mut c = s.clone();
        let PrefixBody::Subst(x) = &s.prefixes[d].body else { unreachable!() };
        let (mut xa, mut xb) = (x.clone(), x.clone());
        for &i in &others {
            let p = &s.prefixes[i];
            let (pr, un): (Vec<Locant>, Vec<Locant>) = p.locants.iter().cloned().partition(|l| l.text.ends_with('\''));
            for (dst, mut ls) in [(&mut xa, un), (&mut xb, pr)] {
                if ls.is_empty() {
                    continue;
                }
                for l in ls.iter_mut() {
                    l.text = l.text.trim_end_matches('\'').to_string();
                }
                let mut q = p.clone();
                q.mult = ls.len() as u32;
                if q.mult == 1 {
                    q.mult_form = MultForm::None;
                } else if q.mult_form == MultForm::None {
                    q.mult_form = MultForm::Basic;
                }
                q.locants = ls;
                dst.prefixes.push(q);
            }
        }
        let mut pa = s.prefixes[d].clone();
        pa.mult = 1;
        pa.mult_form = MultForm::None;
        let mut pb = pa.clone();
        pa.body = PrefixBody::Subst(xa);
        pb.body = PrefixBody::Subst(xb);
        c.prefixes = vec![pa, pb];
        Some(c)
    } else {
        None
    }
}

/// `O21-acetyl-3beta,21-dihydroxy...`, `N-methyl-4-aminobenzoic acid`: 元素のロカントの接頭語が
/// 後の hydroxy / amino の原子を指すなら、その後に付ける
pub(super) fn element_locants_after_carrier(s: &SubstAst, f: &Frag) -> Option<SubstAst> {
    let el_loc = |p: &PrefixAst| matches!(p.body, PrefixBody::Subst(_)) && !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
    let bare_carrier = |x: &SubstAst| x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "hydroxy" | "amino" | "sulfanyl" | "mercapto"));
    // `N,O-diacetyl-(2-hydroxyethyl)amine`: その基を持つ置換基でも
    let carrier = |p: &PrefixAst| {
        matches!(&p.body, PrefixBody::Subst(x) if bare_carrier(x) || x.prefixes.iter().any(|q| matches!(&q.body, PrefixBody::Subst(y) if bare_carrier(y))))
    };
    let first_el = s.prefixes.iter().position(el_loc);
    let wants = first_el.is_some_and(|i| s.prefixes[i + 1..].iter().any(carrier))
        && s.prefixes.iter().filter(|p| el_loc(p)).any(|p| p.locants.iter().any(|l| atom_at(f, l).is_err()));
    if wants {
        let mut c = s.clone();
        let (mut moved, mut rest): (Vec<PrefixAst>, Vec<PrefixAst>) = c.prefixes.drain(..).partition(|p| el_loc(p));
        rest.append(&mut moved);
        c.prefixes = rest;
        Some(c)
    } else {
        None
    }
}

/// CAS 旧形式 `4-pregnene`, `5,7-pregnadiene`, `1,3,5(10)-estratriene-16-one`: 母体の前のロカントは不飽和の位置
pub(super) fn front_locants_as_unsaturation(s: &SubstAst) -> Option<SubstAst> {
    match &s.front_locants {
        Some(fl)
            if matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some())
                && !s.parent.unsat.is_empty()
                && s.parent.unsat.iter().all(|u| u.locants.is_empty())
                && s.parent.unsat.iter().map(|u| u.mult as usize).sum::<usize>() == fl.len()
                && s.suffixes.iter().all(|x| !x.locants.is_empty() || x.def.attach_order.is_some()) =>
        {
            let mut c = s.clone();
            let mut it = fl.iter().cloned();
            for u in c.parent.unsat.iter_mut() {
                u.locants = it.by_ref().take(u.mult as usize).collect();
            }
            c.front_locants = None;
            Some(c)
        }
        _ => None,
    }
}
