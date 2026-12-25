//! 語の組み合わせ: 塩・官能種類命名の語の並びから成分を作る。

use crate::ast::*;
use crate::dialect::{DialectSet, FeatureKind};
use crate::lexicon::IonKind;
use crate::structure::{BondOrder, Component, StereoDescriptor};
use super::{BuildError, Ctx, Piece, R, RADICALS};
use super::class::{add_oxides_frag, class_compound, covalent_class};
use super::frag::Frag;
use super::parent::{reduce_linked_attach, template};
use super::salt::{esterify_pieces, smiles_has_h};
use super::subst::build_subst;

fn piece(comp: Component, count: u32, explicit: bool) -> Piece {
    Piece { comp, count, explicit }
}

/// ラジカルとして読める基: 結合点が 1 つ (`sulfonyl` のような S, P の 2 価の基は除く)、または `boron`。
fn one_centre(f: &Frag) -> bool {
    match f.attach[..] {
        [(a, o)] => {
            let n = f.neighbors(a);
            let bare = !n.is_empty() && n.iter().all(|&b| f.bond_order(a, b) == 2);
            !(matches!(f.atoms[a].elem.as_str(), "S" | "Se" | "Te" | "P") && (o > 1 || bare))
        }
        _ => f.atoms.len() == 1 && matches!(f.atoms[0].elem.as_str(), "B" | "C" | "P" | "As") && !f.attach.is_empty(),
    }
}

/// 位置を書いた 2 つ以上の遊離原子価 (`cyclopentane-1,2,3,4,5-pentayl`): 複数の中心をもつラジカル。
fn many_centres(w: &WordAst, f: &Frag) -> bool {
    f.attach.len() > 1
        && f.attach.iter().all(|x| x.1 == 1)
        && matches!(w, WordAst::Subst(s) if matches!(&s.suffixes[..], [.., x] if x.locants.len() == f.attach.len() && x.def.attach_order == Some(1)))
}

pub(super) fn build_part(words: &[&WordAst], ctx: &mut Ctx) -> R<Vec<Piece>> {
    let mut out = Vec::new();
    let mut words: Vec<&WordAst> = words.to_vec();
    let lone = |w: &&WordAst| matches!(w, WordAst::Subst(s) if matches!(&s.parent.kind, ParentKind::Ring(d) if crate::lexicon::rings::LONE.contains(&d.name) && s.charge.is_none() && (words.len() > 1 || !s.prefixes.is_empty())
        // `germanium tetrachloride` の germanium は germane の陽イオンでない
        || d.name == "germane" && words.len() > 1 && s.prefixes.is_empty() && s.suffixes.iter().any(|x| x.def.names[0] == "ium" && x.locants.is_empty())));
    if words.iter().any(lone) {
        return Err(BuildError::Semantic("element name used as a parent".into()));
    }
    for w in &words {
        if let WordAst::Subst(s) = w {
            reject_duplicate_prefixes(s)?;
        }
    }
    // PubChem `...;dihydrate`: 水和水だけの成分にも個数がある
    if let [WordAst::Class { word: ClassWord::Hydrate, mult, .. }] = words.as_slice() {
        out.push(piece(finish(template("O")?, &(0..0), ctx)?, *mult, true));
        return Ok(out);
    }
    // 末尾の水和水・付加物
    while let Some(last) = words.last() {
        match last {
            WordAst::Class { word: ClassWord::Hydrate, mult, .. } if words.len() > 1 => {
                out.push(piece(finish(template("O")?, &(0..0), ctx)?, *mult, true));
                words.pop();
            }
            WordAst::Ion { def, mult, .. } if def.kind == IonKind::Adduct && words.len() > 1 => {
                out.push(piece(finish(template(def.smiles)?, &(0..0), ctx)?, *mult, true));
                words.pop();
            }
            _ => break,
        }
    }
    let deriv = |w: &WordAst| matches!(w, WordAst::Class { word: ClassWord::Oxide | ClassWord::Oxime | ClassWord::Hydrazone | ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone, .. });
    let anion = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && def.smiles.contains('-'));
    // CAS `Pyridinium, ...-, dibromide, oxime`: 陰イオンの後の誘導体の語は母体のもの
    // (`Benzoyl chloride phenylhydrazone`, `Carbonyl cyanide ...hydrazone` は酸ハロゲン化物の誘導体なのでそのまま)
    if words.len() >= 3
        && deriv(words[words.len() - 1])
        && anion(words[words.len() - 2])
        && matches!(words[words.len() - 3], WordAst::Subst(s) if !s.is_substituent())
    {
        let n = words.len();
        words.swap(n - 1, n - 2);
    }
    // `...ethanimine oxide hexafluorophosphate`, `...pyridinium oxime iodide`: 誘導体の語の後の陰イオンは別の成分
    if words.len() >= 3
        && deriv(words[words.len() - 2])
        && (matches!(words[words.len() - 2], WordAst::Class { word: ClassWord::Oxide, .. }) || matches!(words[words.len() - 3], WordAst::Subst(s) if !s.is_substituent()))
        && matches!(words[words.len() - 1], WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && def.smiles.contains('-'))
    {
        let ion = build_part(&words[words.len() - 1..], ctx)?;
        let mut a = build_part(&words[..words.len() - 1], ctx)?;
        a.extend(ion);
        return Ok(a);
    }
    // pyridine 1-oxide, triethylphosphane oxide
    if let Some(WordAst::Class { word: ClassWord::Oxide, mult, locants, .. }) = words.last().copied() {
        if words.len() >= 2 {
            ctx.pending_oxides = Some((*mult, locants.clone()));
            let r = build_part(&words[..words.len() - 1], ctx);
            let left = ctx.pending_oxides.take();
            let mut pieces = r?;
            if left.is_some() || (pieces.len() != out.len() + 1 && pieces.len() != 1) {
                return Err(BuildError::Semantic("oxide of a multi-component name".into()));
            }
            let main = pieces.pop().unwrap();
            out.push(main);
            out.extend(pieces);
            return Ok(out);
        }
    }
    // `ethylene glycol monomethyl ether acetate`: エーテルの誘導体の残りの OH をエステルに
    if let Some(ei) = words.iter().position(|w| matches!(w, WordAst::Class { word: ClassWord::Ether, .. })) {
        if ei > 0 && ei + 1 < words.len() && words[ei + 1..].iter().all(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())) {
            let mut a = build_part(&words[..=ei], ctx)?;
            let b = build_part(&words[ei + 1..], ctx)?;
            a.extend(b);
            if esterify_pieces(&mut a) {
                return Ok(a);
            }
            return Err(BuildError::Syntax("misplaced class word".into()));
        }
    }
    let Some(last) = words.last().copied() else {
        return Err(BuildError::Syntax("empty".into()));
    };
    let span_all = span_of(words[0]).start..span_of(last).end;
    let head = &words[..words.len() - 1];
    if let WordAst::Class { word, mult, prefixes, .. } = last {
        let mut f = class_compound(*word, *mult, head, ctx)?;
        // `4-nitrophenylhydrazone`: 数字のロカントの接頭語は次の基のもの (括弧なしの入れ子)
        let mut prefixes: Vec<PrefixAst> = prefixes.clone();
        let mut k = 0;
        while k + 1 < prefixes.len() {
            let numeric = !prefixes[k].locants.is_empty() && prefixes[k].locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit()));
            if numeric && matches!(prefixes[k + 1].body, PrefixBody::Subst(_)) && prefixes[k + 1].locants.is_empty() {
                let inner = prefixes.remove(k);
                if let PrefixBody::Subst(x) = &mut prefixes[k].body {
                    x.prefixes.insert(0, inner);
                }
                continue;
            }
            k += 1;
        }
        for pre in &prefixes {
            let PrefixBody::Subst(sub) = &pre.body else {
                return Err(BuildError::Semantic("bad prefix on class word".into()));
            };
            let g = build_subst(sub, ctx)?;
            let mut locs: Vec<String> = pre.locants.iter().map(|l| l.text.clone()).collect();
            // `acetone phenylhydrazone`, `N,N-dimethylhydrazone`, `methyloxime`: ロカントなしは末端の N' (oxime は O)
            if locs.is_empty() {
                if let Some(l) = ["O", "N'", "N"].into_iter().find(|l| f.find_label(l).is_some()) {
                    locs = vec![l.to_string(); pre.mult as usize];
                }
            }
            if locs.len() != pre.mult as usize {
                return Err(BuildError::Locant("class word prefix needs locants".into()));
            }
            // (C=O が残る `propanetrione 2-phenylhydrazone` の 2 はカルボニルの位置なので使わない)
            let oxo_left = (0..f.atoms.len()).any(|o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 1 && f.bond_order(o, f.neighbors(o)[0]) == 2);
            let dup2 = locs.iter().filter(|l| *l == "2").count() >= 2;
            for l in locs {
                // `2,2-diphenylhydrazone`: hydrazone の 2 は末端の N (C=N1-N2)
                // (母体の 2 位に空きがなければ。`acetone 2,2-dimethylhydrazone`)
                let need: u8 = g.attach.iter().map(|x| x.1).sum();
                let a = f
                    .find_label(&l)
                    .filter(|&a| !(*word == ClassWord::Hydrazone && l == "2" && (dup2 || f.free_valence(a) < need && !oxo_left) && f.find_label("N").is_some()))
                    .or_else(|| if *word == ClassWord::Hydrazone && l == "2" { f.find_label("N") } else { None })
                    .ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
                f.attach_sub(a, &g)?;
            }
        }
        out.push(piece(finish(f, &span_all, ctx)?, 1, false));
        return Ok(out);
    }
    // 名前の先頭の立体記述子 (`(2E)-methyl but-2-enoate`) は置換基の語でなく
    // 母体の語に付ける
    let moved: Vec<WordAst>;
    if let Some(WordAst::Subst(first)) = words.first() {
        // `(3S)-oxolan-3-yl acetate`, `(2S)-butan-2-yl acetate`: 置換基の語の中で記述子が
        // 解決できるなら置換基のもの
        let fits_first = || {
            let mut tmp = Ctx::default();
            build_subst(first, &mut tmp).is_ok_and(|f| !f.stereo.is_empty() && f.stereo.iter().all(|st| !matches!(st, StereoDescriptor::Unresolved { .. })))
        };
        if !first.stereo.is_empty() && first.is_substituent() && first.parent.unsat.is_empty() && first.prefixes.is_empty() && !fits_first() {
            if let Some(ti) = words.iter().rposition(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())) {
                let mut f2 = first.clone();
                let mut t2 = match words[ti] {
                    WordAst::Subst(t) => t.clone(),
                    _ => unreachable!(),
                };
                t2.stereo = std::mem::take(&mut f2.stereo);
                t2.stereo_qualifier = f2.stereo_qualifier;
                moved = vec![WordAst::Subst(f2), WordAst::Subst(t2)];
                words[0] = &moved[0];
                words[ti] = &moved[1];
            }
        }
    }
    // 置換基の語 + 共有結合性の陰イオン語 (acetyl chloride, carbonyl dibromide)
    if let Some(r) = covalent_class(&words, ctx) {
        let f = r?;
        ctx.feature(
            FeatureKind::FunctionalClass("halide".into()),
            span_all.clone(),
            DialectSet::ALL,
            "covalent functional class name",
        );
        out.push(piece(finish(f, &span_all, ctx)?, 1, false));
        return Ok(out);
    }
    // 置換基の語 (エステル・酸ハロゲン化物などの前半)
    let mut yls: Vec<(Frag, Span)> = Vec::new();
    // S-ethyl, O-methyl: エステルの結合先の原子
    let mut sites_wanted: Vec<Option<String>> = Vec::new();
    let mut rest: Vec<(&WordAst, Frag)> = Vec::new();
    let mut acid_h: Vec<()> = Vec::new();
    for w in &words {
        match w {
            WordAst::Subst(s) if s.is_substituent() => {
                // `1-O-(1-adamantyl)`: 語の O1 の後に置換基自身のロカント (1) が続く
                let el_up = |x: &Locant| x.text.starts_with(|c: char| c.is_ascii_uppercase());
                let wm = s.word_mult as usize;
                let el_front = s
                    .front_locants
                    .as_ref()
                    .filter(|l| l.len() >= wm && l[..wm].iter().all(el_up) && !l[wm..].iter().any(el_up))
                    .map(|l| &l[..wm]);
                let f = if let Some(locs) = el_front {
                    let mut s2 = s.clone();
                    let own = s.front_locants.as_ref().map(|l| l[wm..].to_vec()).unwrap_or_default();
                    s2.front_locants = (!own.is_empty()).then_some(own);
                    for l in locs {
                        sites_wanted.push(Some(l.text.clone()));
                    }
                    build_subst(&s2, ctx)?
                } else {
                    for _ in 0..s.word_mult {
                        sites_wanted.push(None);
                    }
                    build_subst(s, ctx)?
                };
                for _ in 0..s.word_mult {
                    yls.push((f.clone(), s.span.clone()));
                }
            }
            WordAst::Subst(s) => {
                // `hydrogen` は空の断片で表し、陰イオンの部位を中和する (エステルの後に割り当てる)
                for _ in 0..s.acid_h {
                    acid_h.push(());
                }
                let mut f = build_subst(s, ctx)?;
                // `chlorozinc(1+)`: 書いた電荷は母体の金属の原子に
                if let (Some(c), ParentKind::Ring(d)) = (s.charge, &s.parent.kind) {
                    let el = d.smiles.trim_matches(|c| c == '[' || c == ']');
                    let Some(i) = (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == el) else {
                        return Err(BuildError::Semantic("charged metal parent not found".into()));
                    };
                    f.atoms[i].charge = c;
                }
                rest.push((w, f))
            }
            WordAst::Ion { def, charge, .. } => {
                let mut t = template(def.smiles)?;
                if let Some(c) = charge {
                    t.atoms[0].charge = *c;
                    // `lead(0)` に水素を補わない
                    t.atoms[0].bare = t.atoms.len() == 1 && !smiles_has_h(def.smiles);
                }
                rest.push((w, t))
            }
            WordAst::Class { .. } => return Err(BuildError::Syntax("misplaced class word".into())),
        }
    }
    // `Amino betaine`: 双性イオン (全体で中性) の O- を amino のエステルにしない (2-アミノ体の書き方)
    if yls.len() == 1 && yls[0].0.atoms.len() == 1 && yls[0].0.atoms[0].elem == "N" && rest.iter().all(|(_, t)| t.atoms.iter().map(|a| a.charge as i32).sum::<i32>() == 0 && t.atoms.iter().any(|a| a.charge > 0)) && !rest.is_empty() {
        return Err(BuildError::Semantic("ester of a zwitterion".into()));
    }
    for _ in &acid_h {
        sites_wanted.push(None);
        yls.push((Frag::default(), span_all.clone()));
    }
    // 乗法のエステル `ethane-1,2-diyl bis(4-chlorobenzoate)`, `1,4-phenylenebis(methylene) diacetate`:
    // 多価の置換基の結合点ごとに陰イオンの写しを付ける
    if yls.len() == 1 && rest.len() == 1 && acid_h.is_empty() && sites_wanted.iter().all(Option::is_none) {
        let (cnt, _) = word_count(rest[0].0);
        reduce_linked_attach(&mut yls[0].0, cnt);
        let k: u32 = yls[0].0.attach.iter().map(|x| x.1 as u32).sum();
        let neg: Vec<usize> = (0..rest[0].1.atoms.len()).filter(|&i| rest[0].1.atoms[i].charge < 0).collect();
        if k >= 2 && cnt == k && neg.len() == 1 && matches!(rest[0].0, WordAst::Subst(_)) {
            let (mut f, _) = yls.pop().unwrap_or_default();
            let (_, mut t) = rest.pop().unwrap_or_else(|| unreachable!());
            t.atoms[neg[0]].charge += 1;
            t.attach = vec![(neg[0], 1)];
            let pts: Vec<usize> = std::mem::take(&mut f.attach).into_iter().flat_map(|(a, o)| std::iter::repeat_n(a, o as usize)).collect();
            for p in pts {
                f.attach_sub(p, &t)?;
            }
            out.push(piece(finish(f, &span_all, ctx)?, 1, false));
            return Ok(out);
        }
    }
    if !yls.is_empty() {
        // 置換基は最後の陰イオンの負電荷の原子に結合する。ただし陽イオンの基
        // (`(1-methylpyridin-1-ium-4-yl) N,N-dimethylcarbamate iodide`) の後ろの単原子の陰イオンは対イオン
        // `butyl 1-[...]pyridin-1-ium-3-carboxylate bromide`, `methyl N-(...)carbamate iodide`: 置換基は
        // 前のエステルの陰イオンに付け、最後のハロゲン化物は対イオン (OPSIN・PubChem と同じ)
        // `[2-(4,6-diphenylpyrylium-2-yl)phenyl] benzoate perchlorate`: 陽イオンを持つエステルの後の無機の
        // 対イオン (perchlorate, tetrafluoroborate) も同じ
        let counter_ion = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if matches!(def.names[0], "perchlorate" | "tetrafluoroborate" | "hexafluorophosphate" | "hexafluoroantimonate" | "tetraphenylborate"));
        let cationic = |f: &Frag| f.atoms.iter().any(|a| a.charge > 0 && !(a.elem == "N" && f.atoms.iter().filter(|b| b.charge < 0).count() >= 2));
        // `methyl 4-aminobenzoate formate`, `ethyl ...-carboxylate trifluoroacetate`: 最後の酸付加の語は対の酸
        // (置換基は隣の陰イオン = エステルの語に付く)
        let acid_addition = |w: &WordAst| match w {
            WordAst::Ion { def, .. } => matches!(def.names[0], "formate" | "acetate" | "trifluoroacetate" | "oxalate"),
            // `trifluoroacetate` (acetate の置換体)
            WordAst::Subst(s) => s.suffixes.is_empty() && matches!(&s.parent.kind, ParentKind::Acid(a, _) if matches!(a.ate, "formate" | "acetate" | "oxalate")) && s.prefixes.iter().all(|p| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "fluoro"))),
            _ => false,
        };
        let acid_tail = rest.len() >= 2 && yls.len() == 1 && rest.last().is_some_and(|(w, _)| acid_addition(w));
        let acid_neutral = acid_tail && !rest.iter().any(|(_, f)| cationic(f)) && !yls.iter().any(|(f, _)| cationic(f));
        let last_counter = rest.last().is_some_and(|(w, f)| f.atoms.len() == 1 && matches!(w, WordAst::Ion { .. }))
            || acid_tail
            || rest.last().is_some_and(|(w, _)| counter_ion(w)) && (rest[..rest.len() - 1].iter().any(|(_, f)| cationic(f)) || yls.iter().any(|(f, _)| cationic(f)));
        if rest.len() >= 2 && last_counter {
            if let Some(k) = (0..rest.len() - 1).rev().chain(std::iter::once(rest.len() - 1)).find(|&k| rest[k].1.atoms.len() > 1 && rest[k].1.atoms.iter().filter(|a| a.charge < 0).count() >= yls.len()) {
                let t = rest.remove(k);
                rest.push(t);
            }
            // 陽イオンのない塩基 (アミノ基のエステル) に付いた酸付加の語は中性の酸 (PubChem の構造も)
            if acid_neutral {
                let n = rest.len();
                for (w, f) in rest[..n - 1].iter_mut() {
                    if acid_addition(w) {
                        for a in f.atoms.iter_mut().filter(|a| a.charge < 0) {
                            a.charge = 0;
                        }
                    }
                }
            }
        }
        // 置換基の名前だけの成分はラジカル: `(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl`, `propan-2-yl`
        // (`9,9'-bifluorenylidene` は環集合の二重結合で、位置のない環の ylidene はカルベンと読まない)
        let yl_word = matches!(words[..], [WordAst::Subst(s)] if s.suffixes.last().is_none_or(|x| x.def.attach_order.is_some_and(|o| o == 1 || !x.locants.is_empty())))
            || yls.len() == 1 && yls[0].0.attach.iter().all(|t| !yls[0].0.atoms[t.0].mancude);
        if RADICALS.with(|c| c.get()) && yl_word && rest.is_empty() && yls.len() == 1 && acid_h.is_empty() && sites_wanted.iter().all(Option::is_none) && out.is_empty() && (one_centre(&yls[0].0) || many_centres(words[0], &yls[0].0)) {
            let (mut f, _) = yls.remove(0);
            for (a, o) in std::mem::take(&mut f.attach) {
                f.atoms[a].radical += o;
            }
            out.push(piece(finish(f, &span_all, ctx)?, 1, false));
            return Ok(out);
        }
        let Some((target_w, mut target)) = rest.pop() else {
            return Err(BuildError::Semantic("substituent without parent".into()));
        };
        let neg: Vec<usize> = (0..target.atoms.len()).filter(|&i| target.atoms[i].charge < 0).collect();
        if neg.len() < yls.len() {
            return Err(BuildError::Semantic("not enough anionic sites for substituents".into()));
        }
        if let WordAst::Ion { def, .. } = target_w {
            if def.kind == (IonKind::Anion { covalent: true }) {
                let name = def.names[0];
                ctx.feature(
                    FeatureKind::FunctionalClass(name.to_string()),
                    span_all.clone(),
                    if matches!(name, "chloride" | "bromide" | "iodide" | "fluoride") && yls.iter().all(|(f, _)| f.attach.len() == 1) {
                        // アシル基の酸ハロゲン化物はどの方言でも使う。アルキルの
                        // `methyl chloride` は旧式の官能種類名。
                        DialectSet::ALL
                    } else {
                        DialectSet::ALL
                    },
                    "covalent functional class name",
                );
            }
        }
        let mut free: Vec<usize> = neg.clone();
        let mut order: Vec<usize> = Vec::new();
        for want in &sites_wanted {
            // `O-ethyl ethanethioate`: 陰イオン C(=O)[S-] を C(=S)[O-] にして O に付ける
            if let Some(l) = want {
                let base = l.trim_end_matches('\'');
                if matches!(base, "O" | "S" | "Se") && !free.iter().any(|&i| target.atoms[i].elem == base) {
                    let swap = free.iter().enumerate().find_map(|(k, &i)| {
                        let c = *target.neighbors(i).first()?;
                        let x = target.neighbors(c).into_iter().find(|&x| x != i && target.atoms[x].elem == base && target.atoms[x].charge == 0 && target.bond_order(c, x) == 2)?;
                        Some((k, i, c, x))
                    });
                    if let Some((k, i, c, x)) = swap {
                        let bi = target.bond_index(c, i).unwrap_or(0);
                        let bx = target.bond_index(c, x).unwrap_or(0);
                        target.bonds[bi].order = 2;
                        target.bonds[bx].order = 1;
                        target.atoms[i].charge = 0;
                        target.atoms[x].charge = -1;
                        free[k] = x;
                    }
                }
            }
            let pick = match want {
                Some(l) => {
                    let base = l.trim_end_matches('\'');
                    // `1-ethyl 6-methyl hexanedioate`, `6-O-tert-butyl` (= O6): 6 位の炭素の O
                    let pos = l.trim_start_matches(|c: char| c.is_ascii_alphabetic());
                    let el = &l[..l.len() - pos.len()];
                    let near = |i: usize| {
                        let hit = |m: usize| target.atoms[m].scope == 0 && target.atoms[m].label == pos;
                        target.neighbors(i).into_iter().any(|m| hit(m) || target.neighbors(m).into_iter().any(|k| k != i && hit(k)))
                    };
                    free.iter()
                        .position(|&i| target.atoms[i].label == *l && target.atoms[i].scope == 0)
                        .or_else(|| {
                            (!pos.is_empty() && pos.starts_with(|c: char| c.is_ascii_digit()))
                                .then(|| free.iter().position(|&i| (el.is_empty() || target.atoms[i].elem == el) && near(i)))
                                .flatten()
                        })
                        .or_else(|| free.iter().position(|&i| target.atoms[i].elem == base))
                        .ok_or_else(|| BuildError::Locant(format!("no position {l}")))?
                }
                None => 0,
            };
            order.push(free.remove(pick));
        }
        for ((yl, _), &site) in yls.iter().zip(order.iter()) {
            target.atoms[site].charge += 1;
            if yl.atoms.is_empty() {
                continue;
            }
            target.attach_sub(site, yl)?;
        }
        // `methyl isophthalate`, `isophthalic acid monomethyl ester`: 対イオンがなければ残りの酸の位置は H (OPSIN・PubChem と同じ)
        if rest.is_empty() && out.is_empty() && !free.is_empty() {
            let total: i32 = target.atoms.iter().map(|a| a.charge as i32).sum();
            // カルボン酸 C(=O)[O-] だけ (炭酸・硫酸・リン酸のモノエステルは PubChem では陰イオンのまま)
            let carboxylate = |i: usize| {
                target.atoms[i].elem == "O"
                    && target.neighbors(i).first().is_some_and(|&c| {
                        target.atoms[c].elem == "C"
                            && target.neighbors(c).iter().filter(|&&x| target.atoms[x].elem == "O").count() == 2
                            && target.neighbors(c).iter().any(|&x| target.atoms[x].elem == "O" && target.bond_order(c, x) == 2)
                    })
            };
            if total == -(free.len() as i32) && free.iter().all(|&i| carboxylate(i)) {
                for &i in &free {
                    target.atoms[i].charge += 1;
                }
            }
        }
        let comp = finish(target, &span_all, ctx)?;
        out.push(piece(comp, 1, false));
        for (w, f) in rest {
            let (count, explicit) = word_count(w);
            out.push(piece(finish(f, &span_of(w), ctx)?, count, explicit));
        }
        return Ok(out);
    }
    for (w, f) in rest {
        let (count, explicit) = word_count(w);
        out.push(piece(finish(f, &span_of(w), ctx)?, count, explicit));
    }
    Ok(out)
}

pub(super) fn finish(mut f: Frag, span: &Span, ctx: &mut Ctx) -> R<Component> {
    if let Some((mult, locs)) = ctx.pending_oxides.take() {
        add_oxides_frag(&mut f, mult, &locs)?;
    }
    lambda5_n_oxo(&mut f);
    f.kekulize()?;
    // (`phenylzinc bromide`: 結合が 1 つの Zn も。PubChem は R− と [Zn+]Br。`diethylzinc` は共有結合のまま)
    let ionic = f.atoms.iter().enumerate().any(|(i, a)| (matches!(a.elem.as_str(), "Li" | "Mg") || a.elem == "Zn" && f.neighbors(i).len() == 1) && a.scope == 0 && !f.neighbors(i).is_empty());
    for &a in &f.implied_h {
        let lab = if f.atoms[a].label.is_empty() { "?".to_string() } else { f.atoms[a].label.clone() };
        ctx.feature(
            FeatureKind::IndicatedHydrogenOmitted(lab.clone()),
            span.clone(),
            DialectSet::of(&[
                crate::dialect::Dialect::Iupac1979,
                crate::dialect::Dialect::Iupac1993,
                crate::dialect::Dialect::Iupac2013Gin,
                crate::dialect::Dialect::Cas,
            ]),
            format!("indicated/added hydrogen at {lab} supplied"),
        );
    }
    let mut comp = f.into_component()?;
    if ionic {
        ionize_organometal(&mut comp);
    }
    Ok(comp)
}

/// Li・Mg と炭素・ハロゲンの結合を切ってイオンにする (`[Li+].[CH2-]CCC`, `[Mg+2].[CH3-].[Br-]`)。
fn ionize_organometal(c: &mut Component) {
    let deg = |i: usize| c.bonds.iter().filter(|b| b.a == i || b.b == i).count();
    let metals: Vec<usize> = (0..c.atoms.len()).filter(|&i| (matches!(c.atoms[i].element.as_str(), "Li" | "Mg") || c.atoms[i].element == "Zn" && deg(i) == 1) && c.atoms[i].charge == 0).collect();
    let mut keep = Vec::new();
    for b in std::mem::take(&mut c.bonds) {
        let m = if metals.contains(&b.a) { Some((b.a, b.b)) } else if metals.contains(&b.b) { Some((b.b, b.a)) } else { None };
        match m {
            Some((m, o)) if b.order == BondOrder::Single => {
                c.atoms[m].charge += 1;
                c.atoms[o].charge -= 1;
            }
            _ => keep.push(b),
        }
    }
    c.bonds = keep;
    // `phenylzinc bromide`: ハロゲン化物の語は別の成分なので Zn は 2+
    for &m in &metals {
        if c.atoms[m].element == "Zn" && c.atoms[m].charge == 1 {
            c.atoms[m].charge = 2;
        }
    }
}

/// PubChem `1-oxo-1λ5-pyridine`, `4-oxo-...-1,4λ5-benzoxazine`: 芳香環の N の λ5 オキソは N-オキシド
/// (N+–O−) として描く。環は mancude のまま (OPSIN・PubChem と同じ)。
fn lambda5_n_oxo(f: &mut Frag) {
    for a in 0..f.atoms.len() {
        if f.atoms[a].elem != "N" || f.atoms[a].lambda != Some(5) || !f.atoms[a].mancude || f.atoms[a].charge != 0 {
            continue;
        }
        let Some(bi) = (0..f.bonds.len()).find(|&k| {
            let b = f.bonds[k];
            (b.a == a || b.b == a) && b.order == 2 && !b.mancude && {
                let o = if b.a == a { b.b } else { b.a };
                f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1
            }
        }) else {
            continue;
        };
        let o = if f.bonds[bi].a == a { f.bonds[bi].b } else { f.bonds[bi].a };
        f.bonds[bi].order = 1;
        f.atoms[o].charge = -1;
        f.atoms[a].charge = 1;
        f.atoms[a].lambda = None;
        f.atoms[a].sat = false;
    }
}

/// ロカントも倍数もない同じ接頭語が続く解釈 (`methoxymethoxyethane` を
/// methoxy + methoxy と読むもの) は採らない。
fn reject_duplicate_prefixes(s: &SubstAst) -> R<()> {
    let key = |p: &PrefixAst| match &p.body {
        PrefixBody::Subst(x) if p.locants.is_empty() && p.mult == 1 && x.prefixes.is_empty() => {
            Some(format!("{:?}{:?}{:?}", x.parent.kind, x.parent.unsat, x.suffixes.iter().map(|s| (s.def.names, s.locants.iter().map(|l| l.text.as_str()).collect::<Vec<_>>())).collect::<Vec<_>>()))
        }
        _ => None,
    };
    for (i, w) in s.prefixes.windows(2).enumerate() {
        // PubChem の `...methyl-methylamino` (ハイフンで区切った別の接頭語) は対象外
        if w[1].span.start > w[0].span.end {
            continue;
        }
        // `2-ethoxyethyl(ethyl)carbamoyl`: 前のロカント付きの接頭語と入れ子になりうる
        if i > 0 && !s.prefixes[i - 1].locants.is_empty() && s.prefixes[i - 1].span.end == w[0].span.start {
            continue;
        }
        // `2-pyridylmethyl(methyl)amino`: 括弧で囲んだ後ろの接頭語 (span が長い) は別の基とはっきりしている
        if w[1].span.len() != w[0].span.len() {
            continue;
        }
        if let (Some(a), Some(b)) = (key(&w[0]), key(&w[1])) {
            if a == b {
                return Err(BuildError::Semantic("repeated identical prefix".into()));
            }
        }
    }
    for p in &s.prefixes {
        if let PrefixBody::Subst(x) = &p.body {
            reject_duplicate_prefixes(x)?;
        }
    }
    Ok(())
}

fn word_count(w: &WordAst) -> (u32, bool) {
    match w {
        WordAst::Subst(s) => (s.word_mult, s.word_mult > 1),
        WordAst::Ion { mult, .. } | WordAst::Class { mult, .. } => (*mult, *mult > 1),
    }
}

pub(super) fn span_of(w: &WordAst) -> Span {
    match w {
        WordAst::Subst(s) => s.span.clone(),
        WordAst::Ion { span, .. } | WordAst::Class { span, .. } => span.clone(),
    }
}
