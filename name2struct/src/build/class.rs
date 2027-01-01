//! 官能種類名の組み立て (ether, ketone, oxide, oxime, hydrazone, アシル)。

use super::*;

/// 置換基の語 + 共有結合性の陰イオン語 (acetyl chloride, carbonyl dibromide, thionyl chloride) の断片。
/// その形でなければ None。
pub(super) fn covalent_class(words: &[&WordAst], ctx: &mut Ctx) -> Option<R<Frag>> {
    let n_cov = words
        .iter()
        .rev()
        .take_while(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == (IonKind::Anion { covalent: true })))
        .count();
    if n_cov == 0 || words.len() != n_cov + 1 {
        return None;
    }
    let WordAst::Subst(sub) = words[0] else {
        return None;
    };
    if !sub.is_substituent() || sub.word_mult != 1 {
        return None;
    }
    Some((|| {
        let mut f = build_subst(sub, ctx)?;
        // methylene chloride: 二価の結合点は単結合 2 つとして埋める
        let mut points: Vec<(usize, u8)> = std::mem::take(&mut f.attach)
            .into_iter()
            .flat_map(|(a, o)| std::iter::repeat_n((a, 1u8), o as usize))
            .collect();
        let mut groups: Vec<(&'static str, Span)> = Vec::new();
        for w in &words[1..] {
            if let WordAst::Ion { def, mult, span, .. } = w {
                for _ in 0..*mult {
                    groups.push((def.smiles, span.clone()));
                }
            }
        }
        // `carbonyl cyanide` (= carbonyl dicyanide), `sulfonyl chloride`: 一価で定義した二価の基 + 倍数のない陰イオン語 1 つ
        let bare_divalent = sub.prefixes.is_empty()
            && matches!(&sub.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "carbonyl" | "sulfonyl" | "sulfinyl" | "thiocarbonyl" | "carbonothioyl"));
        if bare_divalent && groups.len() == 1 && n_cov == 1 && points.len() == 1 && f.free_valence_strict(points[0].0) >= 2 {
            points.push(points[0]);
        }
        // thionyl chloride: 倍数のない陰イオン語 1 つなら結合点を全部埋める
        if groups.len() == 1 && points.len() > 1 && n_cov == 1 {
            let g = groups[0].clone();
            groups = vec![g; points.len()];
        }
        if groups.len() < points.len() {
            return Err(BuildError::Semantic("too few anion groups for substituent".into()));
        }
        let sub_all: Vec<usize> = (0..f.atoms.len()).collect();
        f.annotate(sub.span.clone(), AnnotationKind::Substituent, sub_all, vec![]);
        for (k, (g, gspan)) in groups.iter().enumerate() {
            let at = points[k.min(points.len() - 1)].0;
            let mut x = template(g)?;
            x.atoms[0].charge += 1;
            x.attach = vec![(0, 1)];
            let all: Vec<usize> = (0..x.atoms.len()).collect();
            x.annotate(gspan.clone(), AnnotationKind::FunctionalClass, all, vec![]);
            f.attach_sub(at, &x)?;
        }
        Ok(f)
    })())
}

/// 官能種類語 (ether, ketone, ...) で終わる名前。
/// `dlocs` は誘導体 (oxime, hydrazone, ...) にする C=O の炭素のロカント (`3-oxime`)。
pub(super) fn class_compound(word: ClassWord, cmult: u32, dlocs: &[Locant], class_span: &Span, head: &[&WordAst], ctx: &mut Ctx) -> R<Frag> {
    let span_all = head.first().map(|w| span_of(w).start).unwrap_or(0)..head.last().map(|w| span_of(w).end).unwrap_or(0);
    match word {
        ClassWord::Oxime | ClassWord::Hydrazone | ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone => {
            // `methyl propyl ketone phenylhydrazone`, `carbazol-2-yl methyl ketone oxime`:
            // 官能種類名のケトンの誘導体
            if let [rest @ .., WordAst::Class { word: ClassWord::Ketone, mult: km, span: kspan, .. }] = head {
                if !rest.is_empty() {
                    let mut f = class_compound(ClassWord::Ketone, *km, &[], kspan, rest, ctx)?;
                    carbonyl_derivative(&mut f, word, 1, class_span)?;
                    return Ok(f);
                }
            }
            // `benzoyl chloride phenylhydrazone`, `carbonyl cyanide 4-nitrophenylhydrazone`: 酸ハロゲン化物・シアン化物の誘導体
            if let Some(r) = covalent_class(head, ctx) {
                let mut f = r?;
                carbonyl_derivative(&mut f, word, 1, class_span)?;
                return Ok(f);
            }
            // `ethyl pyruvate oxime`, `diethyl oxomalonate dimethylhydrazone`: エステルのケトンの誘導体
            if let [WordAst::Subst(r), WordAst::Subst(s)] = head {
                if !r.is_substituent() || s.is_substituent() {
                    return Err(BuildError::Semantic("derivative needs one parent word".into()));
                }
                let mut f = build_subst(s, ctx)?;
                let mut g = build_subst(r, ctx)?;
                let g_all: Vec<usize> = (0..g.atoms.len()).collect();
                g.annotate(r.span.clone(), AnnotationKind::Substituent, g_all, vec![]);
                let acids: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.atoms[a].elem == "O" && f.atoms[a].charge == -1 && f.neighbors(a).len() == 1).collect();
                let anions = f.atoms.iter().filter(|a| a.charge != 0).count();
                if g.attach.iter().map(|x| x.1).sum::<u8>() != 1 || acids.is_empty() || acids.len() != anions || acids.len() > 1 && r.prefixes.is_empty() && acids.len() != 2 {
                    return Err(BuildError::Semantic("derivative needs one parent word".into()));
                }
                carbonyl_derivative(&mut f, word, cmult.max(1), class_span)?;
                for a in acids {
                    f.atoms[a].charge = 0;
                    f.attach_sub(a, &g)?;
                }
                return Ok(f);
            }
            let [WordAst::Subst(s)] = head else {
                return Err(BuildError::Semantic("derivative needs one parent word".into()));
            };
            // 立体 (C=N の E/Z) は誘導体にした後で割り当てる。O-/N- の接頭語も後で付ける。
            let mut plain = s.clone();
            plain.stereo.clear();
            let is_el = |l: &Locant| l.text.starts_with(|c: char| c.is_ascii_uppercase());
            let (late, early): (Vec<PrefixAst>, Vec<PrefixAst>) = plain
                .prefixes
                .drain(..)
                .partition(|p| !p.locants.is_empty() && p.locants.iter().all(is_el));
            plain.prefixes = early;
            let mut f = build_subst(&plain, ctx)?;
            // `terephthalaldehyde dioxime`: 語の倍数だけ C=O を置き換える
            let n = head_mult(word, head).unwrap_or(cmult.max(1));
            if dlocs.is_empty() {
                // `7-benzoylquinoxalin-2(1H)-one oxime`: ケトン・アルデヒドの接尾語があれば、それが先
                let own = s.suffixes.iter().any(|x| x.def.names.iter().any(|w| matches!(*w, "one" | "al" | "carbaldehyde")));
                carbonyl_derivative_pref(&mut f, word, n, None, !own, class_span)?;
            } else {
                for l in dlocs {
                    let c = f.find_label(&l.text).ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?;
                    f.annotate(l.span.clone(), AnnotationKind::Locant, vec![c], vec![]);
                    carbonyl_derivative_at(&mut f, word, 1, Some(c), class_span)?;
                }
            }
            for pre in &late {
                let PrefixBody::Subst(sub) = &pre.body else {
                    return Err(BuildError::Semantic("bad prefix".into()));
                };
                let g = build_subst(sub, ctx)?;
                for l in &pre.locants {
                    let a = f.find_label(&l.text).ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?;
                    f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                    let before = f.atoms.len();
                    f.attach_sub(a, &g)?;
                    let added: Vec<usize> = (before..f.atoms.len()).collect();
                    f.annotate(sub.span.clone(), AnnotationKind::Substituent, added, vec![]);
                }
            }
            for st in &s.stereo {
                resolve_stereo(&mut f, st, s.stereo_qualifier, None, ctx);
            }
            Ok(f)
        }
        ClassWord::Imide => {
            // `...-dicarboxamide imide`: 近い 2 つのアミドの片方の NH2 を外し、その C をもう片方の N に付ける
            let [WordAst::Subst(s)] = head else {
                return Err(BuildError::Semantic("imide needs one amide word".into()));
            };
            let mut f = build_subst(s, ctx)?;
            let amides: Vec<(usize, usize)> = (0..f.atoms.len())
                .filter(|&c| f.atoms[c].elem == "C" && f.neighbors(c).iter().any(|&x| f.atoms[x].elem == "O" && f.bond_order(c, x) == 2))
                .flat_map(|c| f.neighbors(c).into_iter().filter(|&x| f.atoms[x].elem == "N" && f.bond_order(c, x) == 1).map(move |n| (c, n)).collect::<Vec<_>>())
                .collect();
            let dist = |f: &Frag, a: usize, b: usize| -> usize {
                let mut seen = vec![usize::MAX; f.atoms.len()];
                seen[a] = 0;
                let mut q = std::collections::VecDeque::from([a]);
                while let Some(x) = q.pop_front() {
                    for y in f.neighbors(x) {
                        if seen[y] == usize::MAX {
                            seen[y] = seen[x] + 1;
                            q.push_back(y);
                        }
                    }
                }
                seen[b]
            };
            let mut best: Option<(usize, usize, usize)> = None;
            for i in 0..amides.len() {
                for j in 0..amides.len() {
                    let ((ci, ni), (cj, nj)) = (amides[i], amides[j]);
                    // (外す方の N は C 1 つだけに付いた NH2)
                    if ci == cj || ni == nj || f.neighbors(nj).len() != 1 {
                        continue;
                    }
                    let d = dist(&f, ci, cj);
                    if d <= 4 && best.is_none_or(|b| d < b.0) {
                        best = Some((d, i, j));
                    }
                }
            }
            let Some((_, i, j)) = best else { return Err(BuildError::Semantic("imide needs two nearby amide groups".into())) };
            let (_, ni) = amides[i];
            let (cj, nj) = amides[j];
            f.add_bond(cj, ni, 1);
            remove_atom(&mut f, nj);
            ctx.feature(FeatureKind::FunctionalClass("imide".into()), span_all, DialectSet::ALL, "cyclic imide (dicarboximide)");
            Ok(f)
        }
        ClassWord::Anhydride => {
            // succinic anhydride, phthalic anhydride: 二塩基酸 1 つなら環状
            if let [WordAst::Subst(s)] = head {
                // `4,4'-oxydiphthalic dianhydride`, `benzene-1,2,4,5-tetracarboxylic dianhydride`: 環状の無水物を 2 つ
                if s.word_mult == 1 && cmult == 2 {
                    let mut f = build_subst(s, ctx)?;
                    for _ in 0..2 {
                        // 互いに最も近いカルボキシ基の組 (naphthalene-1,4,5,8 では 1,8 と 4,5) を閉じる
                        let cooh: Vec<(usize, usize)> = (0..f.atoms.len())
                            .filter_map(|o| {
                                let nb = f.neighbors(o);
                                let [c] = nb.as_slice() else { return None };
                                let ok = f.atoms[o].elem == "O" && f.bond_order(o, *c) == 1 && f.atoms[*c].elem == "C" && f.neighbors(*c).iter().any(|&x| f.atoms[x].elem == "O" && f.bond_order(x, *c) == 2);
                                ok.then_some((*c, o))
                            })
                            .collect();
                        let dist = |a: usize, b: usize| -> usize {
                            let mut seen = vec![usize::MAX; f.atoms.len()];
                            seen[a] = 0;
                            let mut q = std::collections::VecDeque::from([a]);
                            while let Some(x) = q.pop_front() {
                                for y in f.neighbors(x) {
                                    if seen[y] == usize::MAX {
                                        seen[y] = seen[x] + 1;
                                        q.push_back(y);
                                    }
                                }
                            }
                            seen[b]
                        };
                        let mut best: Option<(usize, usize, usize)> = None;
                        for i in 0..cooh.len() {
                            for j in i + 1..cooh.len() {
                                let d = dist(cooh[i].0, cooh[j].0);
                                if best.is_none_or(|b| d < b.0) {
                                    best = Some((d, i, j));
                                }
                            }
                        }
                        let Some((d, i, j)) = best else { return Err(BuildError::Semantic("dianhydride needs four carboxy groups".into())) };
                        if d > 4 {
                            return Err(BuildError::Semantic("carboxy groups too far for a cyclic anhydride".into()));
                        }
                        let (ca, oa) = cooh[i];
                        let (cb, ob) = cooh[j];
                        // 片方の OH を橋の O にし、もう片方を外す
                        f.add_bond(cb, oa, 1);
                        let _ = ca;
                        remove_atom(&mut f, ob);
                    }
                    ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "cyclic acid dianhydride");
                    return Ok(f);
                }
                if s.word_mult == 1 {
                    let f = build_subst(s, ctx)?;
                    if let Ok(two) = acid_to_acyl_c(f).and_then(acid_to_acyl_c) {
                        let mut o = template("O")?;
                        o.annotate(class_span.clone(), AnnotationKind::FunctionalClass, vec![0], vec![]);
                        o.attach_sub(0, &two)?;
                        ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "cyclic acid anhydride");
                        return Ok(o);
                    }
                }
            }
            let mut acyls = Vec::new();
            for w in head {
                let WordAst::Subst(s) = w else {
                    return Err(BuildError::Semantic("anhydride of non-acid".into()));
                };
                let a = acid_to_acyl(build_subst(s, ctx)?)?;
                // `diacetic butanedioic dianhydride`
                for _ in 0..if cmult > 1 { s.word_mult } else { 1 } {
                    acyls.push(a.clone());
                }
            }
            if acyls.len() == 1 {
                acyls.push(acyls[0].clone());
            }
            // `acetic butanedioic propanoic dianhydride`: 二塩基酸を中央に、一塩基酸を両側に
            // (`triacetic benzene-1,3,5-tricarboxylic trianhydride`)
            if cmult > 1 && acyls.len() == cmult as usize + 1 {
                let both: Vec<Option<Frag>> = acyls.iter().map(|a| (1..cmult).try_fold(a.clone(), |f, _| acid_to_acyl(f).ok())).collect();
                if both.iter().flatten().count() == 1 {
                    let k = both.iter().position(|b| b.is_some()).unwrap();
                    let mid = both[k].clone().unwrap();
                    let ends: Vec<Frag> = (0..acyls.len())
                        .filter(|&i| i != k)
                        .map(|i| {
                            let mut o = template("O")?;
                            o.annotate(class_span.clone(), AnnotationKind::FunctionalClass, vec![0], vec![]);
                            o.attach_sub(0, &acyls[i])?;
                            o.attach = vec![(0, 1)];
                            Ok(o)
                        })
                        .collect::<R<_>>()?;
                    let sites = mid.attach.clone();
                    let mut f = mid;
                    f.attach.clear();
                    for (site, o) in sites.iter().zip(&ends) {
                        f.attach_sub(site.0, o)?;
                    }
                    ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "mixed acid dianhydride");
                    return Ok(f);
                }
            }
            if acyls.len() != 2 {
                return Err(BuildError::Semantic("anhydride needs one or two acids".into()));
            }
            let mut f = template("O")?;
            f.annotate(class_span.clone(), AnnotationKind::FunctionalClass, vec![0], vec![]);
            for a in &acyls {
                f.attach_sub(0, a)?;
            }
            ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "acid anhydride");
            Ok(f)
        }
        ClassWord::PeroxyAnhydride
        | ClassWord::DithioperoxyAnhydride
        | ClassWord::ThioAnhydride
        | ClassWord::SelenoAnhydride
        | ClassWord::TelluroAnhydride
        | ClassWord::DiselenoperoxyAnhydride
        | ClassWord::DitelluroperoxyAnhydride => {
            let mut acyls = Vec::new();
            for w in head {
                let WordAst::Subst(s) = w else {
                    return Err(BuildError::Semantic("anhydride of non-acid".into()));
                };
                let a = acid_to_acyl(build_subst(s, ctx)?)?;
                // `bis(4-chlorobenzoic) peroxyanhydride`
                for _ in 0..s.word_mult {
                    acyls.push(a.clone());
                }
            }
            if acyls.len() == 1 {
                acyls.push(acyls[0].clone());
            }
            if cmult != 1 || acyls.len() != 2 || acyls.iter().any(|a| a.attach.len() != 1) {
                return Err(BuildError::Semantic("peroxyanhydride needs one or two acids".into()));
            }
            let mut f = template(match word {
                ClassWord::PeroxyAnhydride => "OO",
                ClassWord::ThioAnhydride => "S",
                ClassWord::SelenoAnhydride => "[Se]",
                ClassWord::TelluroAnhydride => "[Te]",
                ClassWord::DiselenoperoxyAnhydride => "[Se][Se]",
                ClassWord::DitelluroperoxyAnhydride => "[Te][Te]",
                _ => "SS",
            })?;
            let core_atoms: Vec<usize> = (0..f.atoms.len()).collect();
            f.annotate(class_span.clone(), AnnotationKind::FunctionalClass, core_atoms, vec![]);
            for (i, a) in acyls.iter().enumerate() {
                f.attach_sub(if matches!(word, ClassWord::ThioAnhydride | ClassWord::SelenoAnhydride | ClassWord::TelluroAnhydride) { 0 } else { i }, a)?;
            }
            ctx.feature(FeatureKind::FunctionalClass("peroxyanhydride".into()), span_all, DialectSet::ALL, "acid peroxyanhydride");
            Ok(f)
        }
        ClassWord::Hydrate if head.is_empty() => template("O"),
        ClassWord::Hydrate | ClassWord::Oxide | ClassWord::OxideS | ClassWord::OxideSe => Err(BuildError::Unsupported(format!("{word:?}"))),
        _ => {
            let (center, need) = match word {
                ClassWord::Ether => ("O", 2),
                ClassWord::Ketone => ("C=O", 2),
                ClassWord::Alcohol => ("O", 1),
                ClassWord::Sulfide => ("S", 2),
                ClassWord::Sulfoxide => ("S=O", 2),
                ClassWord::Selenide => ("[Se]", 2),
                ClassWord::Telluride => ("[Te]", 2),
                ClassWord::Selenoxide => ("[Se]=O", 2),
                ClassWord::Selenone => ("[Se](=O)=O", 2),
                ClassWord::Peroxide => ("OO", 2),
                ClassWord::Hydroperoxide => ("OO", 1),
                ClassWord::Isocyanate => ("N=C=O", 1),
                ClassWord::Isothiocyanate => ("N=C=S", 1),
                ClassWord::Isoselenocyanate => ("N=C=[Se]", 1),
                ClassWord::Cyanate => ("OC#N", 1),
                ClassWord::Thiocyanate => ("SC#N", 1),
                ClassWord::Selenocyanate => ("[Se]C#N", 1),
                ClassWord::Hydrosulfide => ("S", 1),
                ClassWord::Isocyanide => ("[N+]#[C-]", 1),
                _ => ("S(=O)=O", 2),
            };
            // `methionine sulfoxide`, `fenthion sulfone`: 化合物の語 1 つなら、その中のスルフィドの S を酸化する
            if matches!(word, ClassWord::Sulfoxide | ClassWord::Sulfone) && cmult == 1 && head.len() == 1 {
                if let WordAst::Subst(s0) = head[0] {
                    if !s0.is_substituent() && s0.word_mult == 1 {
                        let mut f = build_subst(s0, ctx)?;
                        let ss: Vec<usize> = (0..f.atoms.len())
                            .filter(|&i| {
                                let a = &f.atoms[i];
                                let nb = f.neighbors(i);
                                a.elem == "S" && a.charge == 0 && a.lambda.is_none() && nb.len() == 2 && nb.iter().all(|&x| f.atoms[x].elem == "C" && f.bond_order(i, x) == 1)
                            })
                            .collect();
                        if ss.len() != 1 {
                            return Err(BuildError::Semantic("sulfoxide of a compound needs one sulfide".into()));
                        }
                        let n_o = if word == ClassWord::Sulfoxide { 1 } else { 2 };
                        let mut added = Vec::new();
                        for _ in 0..n_o {
                            let o = f.add_atom(crate::build::frag::BAtom::new("O"));
                            f.add_bond(ss[0], o, 2);
                            added.push(o);
                        }
                        f.annotate(class_span.clone(), AnnotationKind::FunctionalClass, added, vec![]);
                        ctx.feature(FeatureKind::FunctionalClass("sulfoxide".into()), span_all, DialectSet::of(&[Dialect::PubChem, Dialect::Cas]), "sulfoxide/sulfone of a named sulfide");
                        return Ok(f);
                    }
                }
            }
            // `leucine chloromethyl ketone`, `N-tosyl-L-alanine diazomethyl ketone`: 酸のカルボキシの
            // 炭素がケトンの炭素になる
            if word == ClassWord::Ketone && cmult == 1 && head.len() == 2 {
                if let (WordAst::Subst(s0), WordAst::Subst(s1)) = (head[0], head[1]) {
                    if matches!(s0.parent.kind, ParentKind::Acid(_, AcidForm::Acid)) && !s0.is_substituent() && s1.is_substituent() && s1.word_mult == 1 {
                        let mut f = acid_to_acyl_c(build_subst(s0, ctx)?)?;
                        let y = build_subst(s1, ctx)?;
                        if f.attach.len() == 1 {
                            let a = f.attach[0].0;
                            f.attach.clear();
                            f.attach_sub(a, &y)?;
                            ctx.feature(FeatureKind::FunctionalClass("ketone".into()), span_all, DialectSet::of(&[Dialect::PubChem]), "acid R ketone: the carboxy carbon becomes the ketone");
                            return Ok(f);
                        }
                    }
                }
            }
            // 誘導体の ether (`4-phenylphenol methyl ether`, `ethylene glycol dimethyl ether`):
            // 先頭の語が化合物なら、そのヒドロキシの H を後の置換基で置き換える
            if word == ClassWord::Ether && cmult == 1 && head.len() >= 2 {
                if let WordAst::Subst(s0) = head[0] {
                    if !s0.is_substituent() && s0.word_mult == 1 {
                        let mut f = build_subst(s0, ctx)?;
                        let mut ohs: Vec<usize> = (0..f.atoms.len())
                            .filter(|&o| {
                                let a = &f.atoms[o];
                                let nb = f.neighbors(o);
                                a.elem == "O" && a.charge == 0 && nb.len() == 1 && f.bond_order(o, nb[0]) == 1 && f.atoms[nb[0]].elem == "C"
                            })
                            .collect();
                        // 酸のヒドロキシは後
                        ohs.sort_by_key(|&o| {
                            let c = f.neighbors(o)[0];
                            f.neighbors(c).iter().any(|&x| x != o && f.atoms[x].elem == "O" && f.bond_order(c, x) == 2)
                        });
                        let mut k = 0;
                        for w in &head[1..] {
                            let WordAst::Subst(s) = w else {
                                return Err(BuildError::Semantic("class name needs substituent words".into()));
                            };
                            if !s.is_substituent() {
                                return Err(BuildError::Semantic("class name needs substituent words".into()));
                            }
                            let y = build_subst(s, ctx)?;
                            for _ in 0..s.word_mult {
                                let o = *ohs.get(k).ok_or_else(|| BuildError::Semantic("no hydroxy for ether derivative".into()))?;
                                k += 1;
                                f.attach_sub(o, &y)?;
                            }
                        }
                        ctx.feature(FeatureKind::FunctionalClass("ether".into()), span_all, DialectSet::ALL, "ether derivative of a hydroxy compound");
                        return Ok(f);
                    }
                }
            }
            // `acetonitrile sulfide`: ニトリルオキシドと同じ C#[N+]-[S-]
            if matches!(word, ClassWord::Sulfide | ClassWord::Selenide) && cmult == 1 {
                if let [WordAst::Subst(s)] = head {
                    if !s.is_substituent() && s.word_mult == 1 {
                        let mut f = build_subst(s, ctx)?;
                        let ns: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3)).collect();
                        if let [n] = ns[..] {
                            let mut x = crate::build::frag::BAtom::new(if word == ClassWord::Sulfide { "S" } else { "Se" });
                            x.charge = -1;
                            let x = f.add_atom(x);
                            f.atoms[n].charge = 1;
                            f.add_bond(n, x, 1);
                            ctx.feature(FeatureKind::FunctionalClass("nitrile sulfide".into()), span_all, DialectSet::ALL, "nitrile sulfide");
                            return Ok(f);
                        }
                    }
                }
            }
            let mut yls = Vec::new();
            for w in head {
                let WordAst::Subst(s) = w else {
                    return Err(BuildError::Semantic("class name needs substituent words".into()));
                };
                if !s.is_substituent() {
                    return Err(BuildError::Semantic("class name needs substituent words".into()));
                }
                if let Some((a, b)) = split_primed_pair(s) {
                    yls.push(build_subst(&a, ctx)?);
                    yls.push(build_subst(&b, ctx)?);
                    continue;
                }
                // `isopropylcyclohexyl ether`, `methylethyl ketone`, `phenylethyl ketone`, `chloroethylphenyl ether`
                // (OPSIN/PubChem と同じ): 1 語で、ロカントのない炭素の基 1 つ + 基なら、2 つの基
                if head.len() == 1 && need == 2 && cmult == 1 {
                    if let Some((a, b)) = split_two_groups(s) {
                        let (fa, fb) = (build_subst(&a, ctx)?, build_subst(&b, ctx)?);
                        let carbon = |f: &Frag| f.attach.len() == 1 && f.attach[0].1 == 1 && f.atoms[f.attach[0].0].elem == "C";
                        if carbon(&fa) && carbon(&fb) {
                            yls.push(fa);
                            yls.push(fb);
                            continue;
                        }
                    }
                }
                let mut f = build_subst(s, ctx)?;
                let all: Vec<usize> = (0..f.atoms.len()).collect();
                f.annotate(s.span.clone(), AnnotationKind::Substituent, all, vec![]);
                for _ in 0..s.word_mult {
                    yls.push(f.clone());
                }
            }
            if yls.len() == 1 && need == 2 {
                let y = &yls[0];
                let total: u8 = y.attach.iter().map(|a| a.1).sum();
                if total == 2 && y.attach.iter().all(|a| a.0 == y.attach[0].0) && cmult == 1 && head.len() == 1 {
                    // carbonyl sulfide: C(=O)=S
                    let mut y2 = y.clone();
                    y2.attach = vec![(y.attach[0].0, 2)];
                    yls = vec![y2];
                } else {
                    yls.push(yls[0].clone());
                }
            }
            let have: u8 = yls.iter().map(|y| y.attach.iter().map(|a| a.1).sum::<u8>()).sum();
            if yls.len() != need && have as usize != need && !(need == 1 && have as u32 == cmult) {
                return Err(BuildError::Semantic("wrong number of substituents for class name".into()));
            }
            // `pentanedioyl diisocyanate`, `hexane-1,6-diyl diisocyanate`: 多価の基の遊離原子価ごとに 1 つ
            if cmult > 1 && need == 1 && yls.len() == 1 && have == cmult as u8 && yls[0].attach.iter().all(|a| a.1 == 1) {
                let mut f = yls[0].clone();
                let at: Vec<usize> = f.attach.drain(..).map(|a| a.0).collect();
                let mut unit = template(center)?;
                let u_atoms: Vec<usize> = (0..unit.atoms.len()).collect();
                unit.annotate(class_span.clone(), AnnotationKind::FunctionalClass, u_atoms, vec![]);
                unit.attach = vec![(0, 1)];
                for a in at {
                    f.attach_sub(a, &unit)?;
                }
                ctx.feature(FeatureKind::FunctionalClass(format!("{word:?}").to_lowercase()), span_all, crate::dialect::sets::TRADITIONAL, "functional class nomenclature");
                return Ok(f);
            }
            // disulfide, trisulfide: S の鎖
            let chain;
            let center = if cmult > 1 {
                let unit = match word {
                    ClassWord::Sulfide => "S",
                    ClassWord::Selenide => "[Se]",
                    ClassWord::Telluride => "[Te]",
                    _ => return Err(BuildError::Semantic("multiplied class word".into())),
                };
                chain = unit.repeat(cmult as usize);
                chain.as_str()
            } else {
                center
            };
            let mut f = template(center)?;
            let core_atoms: Vec<usize> = (0..f.atoms.len()).collect();
            f.annotate(class_span.clone(), AnnotationKind::FunctionalClass, core_atoms, vec![]);
            match word {
                ClassWord::Sulfoxide | ClassWord::Selenoxide => f.atoms[0].lambda = Some(4),
                ClassWord::Sulfone | ClassWord::Selenone => f.atoms[0].lambda = Some(6),
                _ => {}
            }
            let last_atom = if cmult > 1 || word == ClassWord::Peroxide { f.atoms.len() - 1 } else { 0 };
            for (i, y) in yls.iter().enumerate() {
                f.attach_sub(if i == 0 { 0 } else { last_atom }, y)?;
            }
            let name = format!("{word:?}").to_lowercase();
            ctx.feature(
                FeatureKind::FunctionalClass(name),
                span_all,
                crate::dialect::sets::TRADITIONAL,
                "functional class nomenclature",
            );
            Ok(f)
        }
    }
}

/// N-オキシド・P-オキシドなど: 指定の原子 (省略時はヘテロ原子) に O を付ける。
/// oxide を断片に付ける (Kekulé 化の前)。N は N+–O−、他は =O (λ 標記があればそれに従う)。
pub(super) fn add_oxides_frag(f: &mut Frag, mult: u32, locants: &[Locant], chalc: &str, span: &Span) -> R<()> {
    // (`2-sulfide`, `2-selenide` は位置番号付きの P, As, S の =S, =Se だけ)
    if chalc != "O" && locants.is_empty() {
        return Err(BuildError::Semantic("sulfide without locants".into()));
    }
    let mut targets: Vec<usize> = Vec::new();
    if locants.is_empty() {
        // `N-ethyl-N-methylpyridin-3-amine oxide`: 第三級アミンの N を環の N より先に (OPSIN・PubChem と同じ)
        let tertiary = |i: usize| {
            let a = &f.atoms[i];
            // (`N-hydroxy...-3-amine oxide`: OH の付いた鎖の N も。PubChem `[NH+](O)[O-]`)
            let oh = f.neighbors(i).into_iter().any(|o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 1);
            a.elem == "N" && a.charge == 0 && !a.mancude && (f.neighbors(i).len() == 3 || oh && f.neighbors(i).len() == 2) && f.bonds.iter().all(|b| (b.a != i && b.b != i) || b.order == 1)
        };
        // `pyridine-3-carbonitrile oxide`: ニトリルの N を環の N より先に (ニトリルオキシド。PubChem・OPSIN)。
        // 第三級アミンはそれより先
        let nitrile = |i: usize| f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.atoms[i].label.is_empty() && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3);
        // (`...propan-1-imine oxide` の鎖の N もニトリルより先。ニトリルが先なのは環の N に対してだけ)
        let mut order: Vec<usize> = default_order(f).into_iter().filter(|&i| tertiary(i)).collect();
        order.extend(default_order(f).into_iter().filter(|&i| !tertiary(i) && !nitrile(i) && !f.atoms[i].mancude));
        order.extend((0..f.atoms.len()).filter(|&i| nitrile(i) && !tertiary(i)));
        order.extend(default_order(f).into_iter().filter(|&i| !tertiary(i) && !nitrile(i) && f.atoms[i].mancude));
        for i in order {
            if targets.len() == mult as usize {
                break;
            }
            let a = &f.atoms[i];
            if matches!(a.elem.as_str(), "N" | "P" | "As" | "Sb" | "Bi" | "S" | "Se") && a.charge == 0 && !targets.contains(&i) {
                targets.push(i);
            }
        }
        // `benzonitrile oxide`: 番号のない N (ニトリル) も
        for i in 0..f.atoms.len() {
            if targets.len() == mult as usize {
                break;
            }
            let a = &f.atoms[i];
            if a.elem == "N" && a.charge == 0 && a.label.is_empty() && !targets.contains(&i) && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3) {
                targets.push(i);
            }
        }
    } else {
        for l in locants {
            let a = f.find_label(&l.text).or_else(|| {
                // N-oxide: 元素のロカントはその元素の原子。`N,N'-dioxide` の N' はプライムの付いた成分のもの
                let el = l.text.trim_end_matches('\'');
                let k = l.text.len() - el.len();
                let primes = |s: &str| s.len() - s.trim_end_matches('\'').len();
                let free = |i: usize| f.atoms[i].elem == el && f.atoms[i].charge == 0 && !targets.contains(&i);
                (0..f.atoms.len())
                    .find(|&i| free(i) && primes(&f.atoms[i].label) == k)
                    .or_else(|| (0..f.atoms.len()).find(|&i| free(i)))
                    // `thiane S,S-dioxide`: S が 1 つならスルホン
                    .or_else(|| (0..f.atoms.len()).find(|&i| f.atoms[i].elem == el && f.atoms[i].charge == 0))
            });
            targets.push(a.ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?);
        }
    }
    // `styrene oxide`, `1-butene oxide`, `cyclohexene oxide` (官能種類のアルケンオキシド): 酸化できる
    // ヘテロ原子がなく、芳香環でない C=C が 1 つだけならエポキシド (oxirane) にする
    // (`2-cyanoethylene oxide`, `p-cyanostyrene oxide`: ニトリルの N よりアルケンのエポキシド)
    let only_nitrile = targets.len() == 1 && f.bonds.iter().any(|b| (b.a == targets[0] || b.b == targets[0]) && b.order == 3);
    if (targets.is_empty() || only_nitrile) && locants.is_empty() && mult == 1 && chalc == "O" {
        let cc: Vec<usize> = (0..f.bonds.len())
            .filter(|&k| {
                let b = f.bonds[k];
                b.order == 2 && !b.mancude && f.atoms[b.a].elem == "C" && f.atoms[b.b].elem == "C" && !f.atoms[b.a].mancude && !f.atoms[b.b].mancude
            })
            .collect();
        if let [k] = cc[..] {
            targets.clear();
            let (a, b) = (f.bonds[k].a, f.bonds[k].b);
            f.bonds[k].order = 1;
            // (C=C が 1 つなので二重結合の記述子 (`trans-stilbene oxide` の trans) はこの結合のもの。環の立体にはしない)
            f.stereo.retain(|d| !matches!(d, crate::structure::StereoDescriptor::DoubleBond { .. }));
            let o = f.add_atom(BAtom::new("O"));
            f.add_bond(a, o, 1);
            f.add_bond(b, o, 1);
            f.annotate(span.clone(), AnnotationKind::FunctionalClass, vec![o], vec![]);
            return Ok(());
        }
    }
    // `diphenylsulfane dioxide`: S が 1 つなら 2 つとも S に (スルホン)
    if locants.is_empty() && mult == 2 && targets.len() == 1 && matches!(f.atoms[targets[0]].elem.as_str(), "S" | "Se") {
        targets.push(targets[0]);
    }
    if targets.len() != mult as usize {
        return Err(BuildError::Semantic("oxide position".into()));
    }
    if chalc != "O" && targets.iter().any(|&a| !matches!(f.atoms[a].elem.as_str(), "P" | "As" | "Sb" | "S" | "Se")) {
        return Err(BuildError::Semantic("sulfide position".into()));
    }
    for (ti, &a) in targets.iter().enumerate() {
        if let Some(l) = locants.get(ti) {
            f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
        }
    }
    let mut added_ox = Vec::new();
    for a in targets {
        let mut ox = BAtom::new(chalc);
        // `phenazin-5-ium 5-oxide`: もう陽イオンの N は N+=O (PubChem と同じ)
        if f.atoms[a].elem == "N" && f.atoms[a].charge > 0 {
            f.atoms[a].lambda = None;
            if f.atoms[a].mancude && !f.atoms[a].sat {
                f.atoms[a].sat = true;
            }
            let o = f.add_atom(ox);
            f.add_bond(a, o, 2);
            added_ox.push(o);
        } else if f.atoms[a].elem == "N" {
            f.atoms[a].charge += 1;
            f.atoms[a].lambda = None;
            ox.charge = -1;
            let o = f.add_atom(ox);
            f.add_bond(a, o, 1);
            added_ox.push(o);
        } else {
            if f.free_valence(a) < 2 {
                // λ 標記のない (または足りない) S, P の oxide: 原子価を 2 上げる
                // `dimethylphosphine oxide` = Me2P(=O)H: 水素の分も残す (もとの原子価 + 2)
                let used = f.used_valence(a) + f.atoms[a].radical;
                let base = if f.atoms[a].lambda.is_none() {
                    frag::valences(&f.atoms[a].elem, f.atoms[a].charge).iter().copied().find(|&v| v >= used).unwrap_or(used)
                } else {
                    used
                };
                f.atoms[a].lambda = Some(base + 2);
            }
            let o = f.add_atom(ox);
            f.add_bond(a, o, 2);
            added_ox.push(o);
        }
    }
    f.annotate(span.clone(), AnnotationKind::FunctionalClass, added_ox, vec![]);
    Ok(())
}

#[allow(dead_code)]
pub(super) fn add_oxides(mut comp: Component, mult: u32, locants: &[Locant]) -> R<Component> {
    let mut targets: Vec<usize> = Vec::new();
    if locants.is_empty() {
        for (i, a) in comp.atoms.iter().enumerate() {
            if targets.len() == mult as usize {
                break;
            }
            if matches!(a.element.as_str(), "N" | "P" | "As" | "Sb" | "Bi" | "S" | "Se") && a.charge == 0 {
                targets.push(i);
            }
        }
    } else {
        for l in locants {
            let a = comp.atom_by_locant(&l.text).or_else(|| {
                // N-oxide: 元素のロカントはその元素の最初の原子
                let el = l.text.trim_end_matches('\'');
                comp.atoms.iter().position(|a| a.element == el && a.charge == 0)
            });
            targets.push(a.ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?);
        }
    }
    if targets.len() != mult as usize {
        return Err(BuildError::Semantic("oxide position".into()));
    }
    for a in targets {
        let o = comp.atoms.len();
        let el = comp.atoms[a].element.clone();
        let mut ox = Atom { element: "O".into(), isotope: None, charge: 0, hydrogens: 0, radical: 0, lambda: None };
        if el == "N" {
            // N-オキシド: N+ - O-
            comp.atoms[a].charge += 1;
            ox.charge = -1;
            comp.atoms.push(ox);
            comp.bonds.push(Bond { a, b: o, order: BondOrder::Single });
        } else {
            comp.atoms.push(ox);
            comp.bonds.push(Bond { a, b: o, order: BondOrder::Double });
        }
    }
    Ok(comp)
}

pub(super) fn head_mult(_word: ClassWord, _head: &[&WordAst]) -> Option<u32> {
    None
}

/// C=O を C=N-X に置き換える (oxime, hydrazone, semicarbazone)。
pub(super) fn carbonyl_derivative(f: &mut Frag, word: ClassWord, n: u32, span: &Span) -> R<()> {
    carbonyl_derivative_pref(f, word, n, None, true, span)
}

/// `at` があればその炭素の C=O だけを誘導体にする。
fn carbonyl_derivative_at(f: &mut Frag, word: ClassWord, n: u32, at: Option<usize>, span: &Span) -> R<()> {
    carbonyl_derivative_pref(f, word, n, at, true, span)
}

/// `free_first`: ヘテロ原子の付かない C=O (ケトン・アルデヒド) を、酸・エステル・アミドの C=O より先に選ぶ。
fn carbonyl_derivative_pref(f: &mut Frag, word: ClassWord, n: u32, at: Option<usize>, free_first: bool, span: &Span) -> R<()> {
    let mut done = 0;
    // `4-oxopentanoic acid phenylhydrazone`: 酸・アミドの C=O よりケトン・アルデヒドの C=O
    let free_carbonyl = |f: &Frag, i: usize| {
        let nb = f.neighbors(i);
        f.atoms[i].elem == "O" && f.atoms[i].charge == 0 && nb.len() == 1 && f.bond_order(i, nb[0]) == 2 && f.atoms[nb[0]].elem == "C" && f.neighbors(nb[0]).iter().all(|&x| x == i || f.atoms[x].elem == "C")
    };
    let free: Vec<usize> = (0..f.atoms.len()).filter(|&i| free_carbonyl(f, i)).collect();
    for i in 0..f.atoms.len() {
        if done >= n {
            break;
        }
        if f.atoms[i].elem != "O" || f.atoms[i].charge != 0 {
            continue;
        }
        if free_first && at.is_none() && free.len() as u32 >= n && !free.contains(&i) {
            continue;
        }
        let bonds: Vec<usize> = (0..f.bonds.len()).filter(|&k| f.bonds[k].a == i || f.bonds[k].b == i).collect();
        if bonds.len() != 1 || f.bonds[bonds[0]].order != 2 {
            continue;
        }
        let b = f.bonds[bonds[0]];
        let c = if b.a == i { b.b } else { b.a };
        if f.atoms[c].elem != "C" || at.is_some_and(|x| x != c) {
            continue;
        }
        f.atoms[i].elem = "N".into();
        let tail = match word {
            ClassWord::Oxime => "O",
            ClassWord::Hydrazone => "N",
            ClassWord::Thiosemicarbazone => "NC(=S)N",
            _ => "NC(=O)N",
        };
        let g = template(tail)?;
        let off = f.absorb(&g);
        f.add_bond(i, off, 1);
        let mut deriv_atoms = vec![i];
        deriv_atoms.extend(off..off + g.atoms.len());
        f.annotate(span.clone(), AnnotationKind::FunctionalClass, deriv_atoms, vec![]);
        // semicarbazone: C=N1-N2H-C3(=O)-N4H2 (`4-methylsemicarbazone`)
        if done == 0 && matches!(word, ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone) {
            for (k, l) in [(0usize, "2"), (1, "3"), (3, "4")] {
                f.atoms[off + k].label = l.into();
                f.atoms[off + k].scope = 0;
            }
            f.atoms[i].label = "1".into();
            f.atoms[i].scope = 0;
        }
        let lab = match word {
            ClassWord::Oxime => Some("O"),
            ClassWord::Hydrazone => Some("N"),
            _ => None,
        };
        if let Some(l) = lab {
            let l = format!("{l}{}", "'".repeat(done as usize));
            // `carbamoyl cyanide phenylhydrazone`: 誘導体の N のロカントを優先 (母体の N は外す)
            for a in f.atoms.iter_mut() {
                if a.scope == 0 && a.label == l {
                    a.label.clear();
                }
            }
            f.atoms[off].label = l;
            f.atoms[off].scope = 0;
        }
        done += 1;
    }
    if done == 0 {
        return Err(BuildError::Semantic("no carbonyl group for derivative".into()));
    }
    Ok(())
}

/// カルボン酸 (COOH) の OH を外してアシル基にする (環状の無水物用: スルホ基は使わない)。
/// 接尾語 `-aminium` の N (ロカント `N`) に空きがあれば、その原子。
pub(super) fn free_aminium(f: &Frag, need: u8) -> Option<usize> {
    let a = f.find_label("N")?;
    (f.atoms[a].elem == "N" && f.atoms[a].charge == 1 && f.free_valence(a) >= need).then_some(a)
}

pub(super) fn acid_to_acyl_c(f: Frag) -> R<Frag> {
    acid_to_acyl_el(f, &["C"])
}

/// カルボン酸・スルホン酸の OH を外してアシル基にする (カルボキシを先に: `2-sulfobenzoic anhydride`)。
pub(super) fn acid_to_acyl(f: Frag) -> R<Frag> {
    acid_to_acyl_el(f, &["C", "S", "P", "As", "Sb", "B"])
}

pub(super) fn acid_to_acyl_el(mut f: Frag, els: &[&str]) -> R<Frag> {
    for el in els {
        if let Some(g) = acid_to_acyl_one(&mut f, el) {
            return Ok(g);
        }
    }
    Err(BuildError::Semantic("not a carboxylic acid".into()))
}

pub(super) fn acid_to_acyl_one(f: &mut Frag, el: &str) -> Option<Frag> {
    for i in 0..f.atoms.len() {
        if f.atoms[i].elem != "O" {
            continue;
        }
        let nb = f.neighbors(i);
        if nb.len() != 1 {
            continue;
        }
        let c = nb[0];
        let bi = f.bond_index(i, c).unwrap();
        if f.bonds[bi].order != 1 || f.atoms[c].elem != el {
            continue;
        }
        let has_oxo = f.neighbors(c).iter().any(|&o| {
            (f.atoms[o].elem == "O" || el == "C" && f.atoms[o].elem == "S") && f.bond_index(o, c).is_some_and(|k| f.bonds[k].order == 2)
        });
        if !has_oxo && matches!(el, "C" | "S") {
            continue;
        }
        let mut g = f.clone();
        remove_atom(&mut g, i);
        let c = if c > i { c - 1 } else { c };
        g.attach.push((c, 1));
        return Some(g);
    }
    None
}
