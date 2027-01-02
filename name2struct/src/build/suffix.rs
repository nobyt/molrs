//! 接尾語・不飽和・同位体を母体に付ける。

use super::*;

pub(super) fn apply_isotopes(f: &mut Frag, specs: &[crate::ast::IsotopeSpec], span: &Span) -> R<()> {
    let mut tagged = Vec::new();
    for (mass, el, count, locs) in specs {
        // `(N-2H2)aniline`
        let twice = vec![locs.first().cloned().unwrap_or_default(); *count as usize];
        let locs = if locs.len() == 1 && locs[0].starts_with('N') { &twice } else { locs };
        if !locs.is_empty() {
            // `(2,3,4,5,6-2H5)phenyl`, `(1,1-2H2)`: ロカントごとに 1 つ
            if locs.len() != *count as usize {
                return Err(BuildError::Locant("isotope locant count".into()));
            }
            for l in locs {
                let at = atom_at(f, &Locant { text: l.clone(), span: 0..0, lambda: None })?;
                if el == "H" {
                    if f.free_valence(at) < 1 {
                        return Err(BuildError::Valence(format!("no hydrogen at {l} for isotope")));
                    }
                    let mut h = BAtom::new("H");
                    h.isotope = Some(*mass);
                    let i = f.add_atom(h);
                    f.add_bond(at, i, 1);
                    tagged.push(i);
                } else {
                    if f.atoms[at].elem != *el {
                        return Err(BuildError::Semantic(format!("isotope {mass}{el} at {l} is not {el}")));
                    }
                    f.atoms[at].isotope = Some(*mass);
                    tagged.push(at);
                }
            }
            continue;
        }
        if el == "H" {
            // 水素の同位体: 水素を持てる原子に明示の原子として付ける (重原子を先に、番号順)
            // mancude 環の原子は二重結合の分を引いた数だけ (`1H-imidazol-1-yl-d3` の C2 は 1 つ)。
            // 足りなければ指示水素の候補 (`imidazole-d4` の NH) にも
            let open = |f: &Frag, a: usize, strict: bool| if strict { f.free_valence_strict(a) } else { f.free_valence(a) };
            for _ in 0..*count {
                // 炭素の水素が先 (`piperidine-d10` の NH は残す)
                // (母体の原子が置換基の原子より先: `Silanetriol-d3, phenyl-` は OD)
                let parent = default_order(f);
                let mut order: Vec<usize> = parent.iter().copied().chain(0..f.atoms.len()).collect();
                order.sort_by_key(|&a| (!parent.contains(&a), f.atoms[a].elem != "C"));
                let at = order
                    .iter()
                    .copied()
                    .find(|&a| f.atoms[a].elem != "H" && open(f, a, true) >= 1)
                    .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "H" && f.atoms[a].elem != "C" && open(f, a, false) >= 1))
                    .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "H" && open(f, a, false) >= 1))
                    .ok_or_else(|| BuildError::Valence("no hydrogen for isotope".into()))?;
                let mut h = BAtom::new("H");
                h.isotope = Some(*mass);
                let i = f.add_atom(h);
                f.add_bond(at, i, 1);
                tagged.push(i);
            }
            // `nicotine-d3`, `aniline-d2`: 芳香環の一部の水素だけでは位置が決まらない
            let ring: Vec<usize> = (0..f.atoms.len()).filter(|&a| {
                let ene = || f.neighbors(a).into_iter().any(|b| f.bond_order(a, b) == 2 && bond_ring_size(f, a, b).is_some());
                f.atoms[a].elem == "C" && (f.atoms[a].mancude || ene())
            }).collect();
            let on_ring = tagged.iter().any(|&h| f.atoms[h].elem == "H" && f.neighbors(h).iter().any(|a| ring.contains(a)));
            if *count > 1 && on_ring && ring.iter().any(|&a| open(f, a, true) >= 1) {
                return Err(BuildError::Semantic(format!("no positions for the {count} isotope atoms")));
            }
            continue;
        }
        let mut cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
        // `ethyl N-methyl(18O)carbamate`: 二重結合の酸素が先 (単結合のほうは `18O-ethyl` と書く)
        if el == "O" {
            cands.sort_by_key(|&a| !f.neighbors(a).into_iter().any(|b| f.bond_order(a, b) == 2));
        }
        // `3-iodo(13C)benzonitrile`, `(14C)benzaldehyde`, `(14C)benzamide`: 1 つだけの炭素の同位体は
        // 芳香環に付いた特性基の炭素 (C#N, C=O)
        if el == "C" && *count == 1 {
            let characteristic = |a: usize| {
                !f.atoms[a].mancude
                    && f.neighbors(a).into_iter().any(|b| f.atoms[b].mancude)
                    && f.neighbors(a).into_iter().any(|b| matches!(f.atoms[b].elem.as_str(), "O" | "N") && f.bond_order(a, b) >= 2)
            };
            if let Some(&a) = cands.iter().find(|&&a| characteristic(a)) {
                cands = vec![a];
            }
        }
        if cands.is_empty() {
            cands = (0..f.atoms.len()).filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
        }
        if cands.len() < *count as usize {
            return Err(BuildError::Semantic(format!("no {el} atom for isotope {mass}")));
        }
        for &a in cands.iter().take(*count as usize) {
            f.atoms[a].isotope = Some(*mass);
            tagged.push(a);
        }
    }
    f.annotate(span.clone(), AnnotationKind::Isotope, tagged, vec![]);
    Ok(())
}

pub(super) fn pre_text(pre: &PrefixAst) -> String {
    match &pre.body {
        PrefixBody::Subst(s) => format!("{:?}", s.parent.kind).chars().take(40).collect(),
        PrefixBody::Hydro => "hydro".into(),
        PrefixBody::Dehydro => "dehydro".into(),
        PrefixBody::Deoxy => "deoxy".into(),
        PrefixBody::IndicatedH => "H".into(),
        PrefixBody::Lambda(_) => "lambda".into(),
        PrefixBody::Bridge(b) => format!("bridge {b}"),
        PrefixBody::Isotope(_) => "isotope".into(),
        PrefixBody::Perhalo(x) => format!("per{x}"),
    }
}

/// ロカント L の次の原子 (L+1、環なら 1 に戻る)。
pub(super) fn next_atom(f: &Frag, a: usize) -> Option<usize> {
    let l = &f.atoms[a].label;
    let (n, rest) = label_key(l);
    let primes = l.trim_start_matches(|c: char| c.is_ascii_digit());
    // 環集合・スピロ環の `2'` の次は `3'`
    if !primes.is_empty() && primes.bytes().all(|c| c == b'\'') && n < 10_000 {
        let nb = f.neighbors(a);
        let find = |n: usize| nb.iter().copied().find(|&b| f.atoms[b].scope == 0 && f.atoms[b].label == format!("{n}{primes}"));
        if let Some(b) = find(n as usize + 1).or_else(|| find(1)) {
            return Some(b);
        }
    }
    if !rest.is_empty() || n >= 10_000 {
        // 4a などは番号の次の原子を数字の大小で探す
        let nb = f.neighbors(a);
        return nb.into_iter().filter(|&b| f.atoms[b].scope == 0).min_by_key(|&b| label_key(&f.atoms[b].label));
    }
    let want = (n + 1).to_string();
    let nb = f.neighbors(a);
    nb.iter()
        .copied()
        .find(|&b| f.atoms[b].scope == 0 && f.atoms[b].label == want)
        .or_else(|| nb.iter().copied().find(|&b| f.atoms[b].scope == 0 && f.atoms[b].label == "1"))
}

/// ロカントのない不飽和の始点 (既定位置の順、`reserved` の原子は使わない)。
pub(super) fn unsat_starts(f: &Frag, u: &UnsatAst, reserved: &[usize]) -> Vec<usize> {
    unsat_starts_in(f, u, reserved, false)
}

/// `cumulated`: 隣り合う不飽和が原子を共有してよい (`propadiene`, `butatriene`)。
pub(super) fn unsat_starts_in(f: &Frag, u: &UnsatAst, reserved: &[usize], cumulated: bool) -> Vec<usize> {
    let mut starts: Vec<usize> = Vec::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut used: Vec<usize> = reserved.to_vec();
    for a in default_order(f) {
        if starts.len() == u.mult as usize {
            break;
        }
        let Some(b) = next_atom(f, a) else { continue };
        if cumulated {
            if reserved.contains(&a) || reserved.contains(&b) {
                continue;
            }
        } else if used.contains(&a) || used.contains(&b) {
            continue;
        }
        let Some(bi) = f.bond_index(a, b) else { continue };
        if f.bonds[bi].order != 1 || f.bonds[bi].mancude {
            continue;
        }
        // 共有する原子は既に使った分だけ原子価が減る
        let taken = |x: usize| pairs.iter().filter(|&&(p, q)| p == x || q == x).count() as u8 * (u.order - 1);
        if f.free_valence(a) + 1 < u.order + taken(a) || f.free_valence(b) + 1 < u.order + taken(b) {
            continue;
        }
        starts.push(a);
        pairs.push((a, b));
        used.push(a);
        used.push(b);
    }
    starts
}

pub(super) fn apply_unsat(f: &mut Frag, u: &UnsatAst, reserved: &[usize], ctx: &mut Ctx) -> R<()> {
    let mut starts: Vec<usize> = Vec::new();
    let mut partners: Vec<(usize, usize)> = Vec::new();
    if u.locants.is_empty() {
        starts = unsat_starts(f, u, reserved);
        if starts.len() != u.mult as usize && !reserved.is_empty() {
            starts = unsat_starts(f, u, &[]);
        }
        if starts.len() != u.mult as usize && u.mult > 1 {
            starts = unsat_starts_in(f, u, reserved, true);
        }
        if starts.len() != u.mult as usize {
            return Err(BuildError::Semantic("cannot place unsaturation".into()));
        }
        if f.atoms.iter().filter(|a| a.scope == 0).count() > 3 {
            ctx.feature(FeatureKind::LocantOmitted("ene/yne".into()), u.span.clone(), DialectSet::ALL, "unsaturation locant omitted");
        }
    } else {
        if u.locants.len() != u.mult as usize {
            return Err(BuildError::Locant("unsaturation locant count".into()));
        }
        for l in &u.locants {
            let a = atom_at(f, l)?;
            if let Some((_, rest)) = l.text.split_once('(') {
                let t = rest.trim_end_matches(')');
                let b = f.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {t}")))?;
                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a, b], vec![(a, b)]);
                partners.push((a, b));
            } else {
                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                starts.push(a);
            }
        }
    }
    let mut pairs = partners;
    for a in starts {
        let b = next_atom(f, a).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        pairs.push((a, b));
    }
    let mut unsat_atoms = Vec::with_capacity(pairs.len() * 2);
    let mut unsat_bonds = Vec::with_capacity(pairs.len());
    for (a, b) in pairs {
        let bi = f.bond_index(a, b).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        if f.bonds[bi].order != 1 || f.bonds[bi].mancude {
            return Err(BuildError::Semantic("multiple bond placed twice".into()));
        }
        if f.free_valence(a) + 1 < u.order || f.free_valence(b) + 1 < u.order {
            return Err(BuildError::Valence("no valence for multiple bond".into()));
        }
        f.bonds[bi].order = u.order;
        unsat_atoms.push(a);
        unsat_atoms.push(b);
        unsat_bonds.push((a, b));
    }
    f.annotate(u.name_span.clone(), AnnotationKind::Unsaturation, unsat_atoms, unsat_bonds);
    Ok(())
}

pub(super) fn apply_suffix(
    f: &mut Frag,
    sx: &SuffixAst,
    n_label: &mut std::collections::HashMap<&'static str, usize>,
    ctx: &mut Ctx,
) -> R<()> {
    let def = sx.def;
    let need: u8 = match def.mode {
        SufMode::AddGroup => 1,
        _ => def.groups.iter().map(|g| g.1).sum::<u8>() + def.attach_order.unwrap_or(0),
    };
    let mut atoms = Vec::new();
    if sx.locants.is_empty() {
        if def.mode == SufMode::Terminal {
            // 鎖の末端 (1 と最大番号)
            let mut ends: Vec<usize> = default_order(f)
                .into_iter()
                .filter(|&a| f.atoms[a].elem == "C" && !f.atoms[a].label.is_empty() && f.neighbors(a).iter().filter(|&&b| f.atoms[b].scope == 0).count() <= 1)
                .collect();
            if ends.len() > 1 {
                let last = *ends.last().unwrap();
                ends = vec![ends[0], last];
            }
            for &a in ends.iter().take(sx.mult as usize) {
                atoms.push(a);
            }
        } else {
            if def.charge == 0 && n_capable(f, need) > 1 && def.attach_order.is_none() {
                ctx.feature(FeatureKind::LocantOmitted("suffix".into()), sx.span.clone(), DialectSet::ALL, "suffix locant omitted");
            }
            for _ in 0..sx.mult {
                let a = if def.charge > 0 && def.names[0] == "ylium" {
                    // `methylium`: 位置を省くのは 1 原子しかないときだけ
                    let cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].scope == 0 && f.free_valence(a) >= 1).collect();
                    // `butylium` (P-73.2.2.1.1): 飽和の鎖の端
                    let alkyl = f.atoms.iter().all(|a| a.elem == "C" && !a.mancude) && f.bonds.iter().all(|b| b.order == 1) && f.bonds.len() + 1 == f.atoms.len() && (0..f.atoms.len()).all(|a| f.neighbors(a).len() < 3);
                    let end = f.find_label("1").filter(|a| alkyl && sx.mult == 1 && cands.contains(a));
                    if cands.len() == 1 || all_same(f, &cands) { Some(cands[0]) } else { end }
                } else if def.charge > 0 {
                    // `benzothiazolium` (CAS, 位置なし) は N の陽イオン
                    let order = default_order(f);
                    let free = |a: usize| !atoms.contains(&a) && f.atoms[a].charge == 0;
                    // `1-ethyl-3-methyl-1H-imidazolium`, `1-methylimidazolium`: 指示水素や置換基の付いた N ではなく、
                    // 二重結合を待つ (ピリジン型の) N を先に
                    order
                        .iter()
                        .copied()
                        .find(|&a| matches!(f.atoms[a].elem.as_str(), "N" | "P" | "As") && free(a) && f.wants_double(a))
                        .or_else(|| order.iter().copied().find(|&a| matches!(f.atoms[a].elem.as_str(), "N" | "P" | "As") && free(a)))
                        .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "C" && free(a)))
                } else if def.charge < 0 {
                    // `methanide`: 位置を省くのは 1 原子しかないときだけ
                    let cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].scope == 0 && f.free_valence(a) >= 1).collect();
                    // `benzenide` はどの位置でも同じ
                    let benzene = cands.len() == 6 && f.atoms.len() == 6 && f.atoms.iter().all(|a| a.elem == "C" && a.mancude && a.charge == 0);
                    if cands.len() == 1 || benzene || all_same(f, &cands) { Some(cands[0]) } else { None }
                } else if let Some(n) = free_aminium(f, need).filter(|_| matches!(def.names[0], "yl" | "ylidene") && sx.mult == 1) {
                    // `(N,N-dimethylmethanaminiumyl)acetate`: 遊離原子価は陽イオンの N にある (P-73.6)
                    Some(n)
                } else if def.names[0] == "-o" {
                    // `acetohydrazido` は N'、`ethanimidamido`, `ethanethioamido` は N
                    f.find_label("N").map(|n| f.neighbors(n).into_iter().find(|&b| f.atoms[b].label == "N'" && f.atoms[b].elem == "N").unwrap_or(n))
                } else if def.attach_order.is_some() && def.groups.is_empty() {
                    // 位置なしの `pyrazolyl`: 指示水素を持てる原子なら最小のロカント (pyrazol-1-yl)
                    morpholine_n(f, need, &atoms).or_else(|| pick_yl_lowest(f, need, &atoms)).or_else(|| pick_default_excluding(f, need, &atoms))
                } else {
                    pick_default_excluding(f, need, &atoms)
                };
                atoms.push(a.ok_or_else(|| BuildError::Valence("no position for suffix".into()))?);
            }
        }
        if atoms.len() != sx.mult as usize {
            return Err(BuildError::Semantic("cannot place suffix".into()));
        }
    } else {
        if sx.locants.len() != sx.mult as usize {
            return Err(BuildError::Locant("suffix locant count".into()));
        }
        for l in &sx.locants {
            let a = atom_at(f, l)?;
            f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
            atoms.push(a);
        }
    }
    let mut h_atoms: Vec<usize> = Vec::new();
    for l in &sx.added_h {
        let a = atom_at(f, l)?;
        f.atoms[a].sat = true;
        f.annotate(l.span.clone(), AnnotationKind::Hydrogen, vec![a], vec![]);
        h_atoms.push(a);
    }
    // `-4a(2H)-ol`: 付加水素の相手は接尾語の原子 (そこも sp3 になる)。付加水素が接尾語より少ない
    // `5,6-dihydropyridine-1,3(2H)-dicarboxylate` では相手はその数だけ: 環のヘテロ原子、付加水素の隣の順
    if !sx.added_h.is_empty() {
        let mut partners: Vec<usize> = atoms.iter().copied().filter(|&a| f.atoms[a].mancude).collect();
        partners.dedup();
        if sx.added_h.len() < partners.len() {
            // 2 つ付く原子 (`-5,7,7(1H)-tricarbonitrile` の 7) は必ず sp3
            let gem = |a: usize| atoms.iter().filter(|&&x| x == a).count() >= 2;
            // 橋頭の縮合炭素 (`14,17-etheno…-3,16,17(6H)-triol` の 17) も
            let full = |a: usize| f.atoms[a].elem == "C" && f.neighbors(a).iter().filter(|&&x| f.atoms[x].scope == 0).count() >= 3;
            partners.sort_by_key(|&a| (!gem(a), !full(a), f.atoms[a].elem == "C", !f.neighbors(a).iter().any(|x| h_atoms.contains(x))));
            partners.truncate(sx.added_h.len());
        }
        for a in partners {
            f.atoms[a].sat = true;
        }
    }
    // `pyrrolo[1,2-a]quinoline-3,3-dicarbonitrile`, `naphthyridine-5,5-diol` (PubChem): 同じ位置に 2 つの接尾語
    let gem_at: Vec<usize> = atoms.iter().copied().filter(|&a| atoms.iter().filter(|&&x| x == a).count() >= 2).collect();
    // `9,10-dihydroanthracene-9,10-diide`: 二つの hydro の炭素から H+ を除いても、間に二重結合はできない ([CH-])。
    // PubChem の `1,8-dihydronaphthalene-1,8-diide`, `2,5-dihydrothiophene-2,5-diide` はアリール陰イオン
    let sat_pair = def.charge != 0 && gem_at.is_empty() && keeps_hydro_pair(f, &atoms);
    let before_all = f.atoms.len();
    let anchors_all = atoms.clone();
    for a in atoms {
        if def.charge != 0 {
            f.atoms[a].charge += def.charge;
            // λ は電荷を付ける前の母体の結合数: -ide は H+ を、-ylium は H- を除き、-ium は H+ を、-uide は H- を加える
            // (`dimethyl-lambda3-iodanide` = C[I-]C, `hexafluoro-lambda5-phosphanuide` = PF6-)
            let uide = def.names[0] == "uide";
            if uide && matches!(f.atoms[a].elem.as_str(), "C" | "N" | "O") {
                return Err(BuildError::Semantic("-uide needs an atom that can take a hydride".into()));
            }
            if uide && f.atoms[a].lambda.is_none() {
                f.atoms[a].lambda = frag::valences(&f.atoms[a].elem, 0).first().copied();
            }
            // `phenylsulfanylium` = PhS+, `2-benzoylhydrazin-1-ylium` = HN(+)-: H- を除いた原子の結合は 1 つ減る
            // (二重結合を待つ環の原子は `pyridin-1-ylium` = pyridinium のまま)
            if def.names[0] == "ylium" && f.atoms[a].lambda.is_none() && f.atoms[a].elem != "C" && !f.wants_double(a) && f.free_valence(a) >= 1 {
                f.atoms[a].lambda = frag::valences(&f.atoms[a].elem, 0).first().copied();
            }
            if let Some(l) = f.atoms[a].lambda {
                f.atoms[a].lambda = Some(if uide || def.names[0] == "ium" { l + 1 } else { l.saturating_sub(1) });
            }
        }
        // PubChem の `2H-dibenzofuran-2-ide` はアリール陰イオン: 指示水素で飽和にした原子を
        // mancude に戻し、Kekulé 化で二重結合が割り当てられないときだけ (9H-fluoren-9-ide) 飽和にする
        // `5-bromo-2H-1,3-thiazol-2-ylium`, `3,7-dihydroquinazolin-7-ylium`: 指示水素の原子から H- を除くと sp2 の陽イオン
        if (def.charge < 0 || def.names[0] == "ylium") && f.atoms[a].mancude && f.atoms[a].sat && !sat_pair {
            f.atoms[a].sat = false;
            f.atoms[a].hcand = true;
            f.atoms[a].hpref = 0;
        }
        // `4H-indol-4-ylium`, `2H-pyrrol-2-ylium`: H- を除く炭素は、指示水素の既定の位置 (indole の 1H) より先に
        // 飽和の候補にする (CH+。OPSIN と同じ)。それで二重結合が割り当てられなければ (`2H-1,3-thiazol-2-ylium`,
        // N に置換基の付いた indol-4-ylium) sp2 の陽イオンのまま
        if def.names[0] == "ylium" && f.atoms[a].elem == "C" && f.atoms[a].mancude && !f.atoms[a].sat && !sat_pair {
            for (i, x) in f.atoms.iter_mut().enumerate() {
                if i != a && x.hpref == 0 {
                    x.hpref = 1;
                }
            }
            f.atoms[a].hcand = true;
            f.atoms[a].hpref = 0;
        }
        let max_order = def.groups.iter().map(|g| g.1).max().unwrap_or(0).max(def.attach_order.unwrap_or(0));
        if def.mode != SufMode::AddGroup {
            f.exocyclic_double(a, max_order);
        }
        if def.mode == SufMode::Terminal && f.atoms[a].elem != "C" {
            return Err(BuildError::Semantic("suffix needs a carbon".into()));
        }
        // PubChem `hexahydro-2H-quinoline-4a-thiol`: 縮合原子の接尾語は付加水素を省いている
        // `1lambda3,2-benziodoxol-1-yl`: λ を付けた環原子は二重結合を持たない
        // `dibenzothiophen-5-ium-5-yl`, `1,2-benzothiazol-1-ium-1-yl`: 陽イオンの環のヘテロ原子に付く基 (スルホニウム)
        let onium = f.atoms[a].charge > 0 && !matches!(f.atoms[a].elem.as_str(), "C" | "N" | "B");
        // (同じ位置の 2 つ目の接尾語は、その炭素を sp3 として読む: hydro の省略)
        let gem_c = gem_at.contains(&a) && f.atoms[a].elem == "C" && f.atoms[a].lambda.is_none() && !(def.names[0].starts_with("yl") && def.names[0] != "yl");
        // `3H-2,1-benzoxaborol-1-ol`, `2H-borinin-1-amine` (PubChem): 環の B は二重結合を持たない
        let ring_b = f.atoms[a].elem == "B" && f.atoms[a].charge == 0 && need == 1;
        if f.free_valence(a) < need && (fusion_label(&f.atoms[a].label) || f.atoms[a].lambda.is_some() || onium || gem_c || ring_b) && f.atoms[a].mancude && !f.atoms[a].sat {
            f.atoms[a].sat = true;
            if f.free_valence(a) < need {
                f.atoms[a].sat = false;
            } else {
                f.implied_h.push(a);
            }
        }
        // PubChem (Lexichem) の `[1-(2-oxooctyl)thiolan-1-yl] trifluoromethanesulfonate`: 飽和環の S に基と接頭語が
        // 付く (λ4 のスルファン。参照構造もそう)
        if f.free_valence(a) < need && matches!(f.atoms[a].elem.as_str(), "S" | "Se") && def.names[0] == "yl" && f.atoms[a].lambda.is_none() && !f.atoms[a].mancude && f.atoms[a].charge == 0 {
            f.atoms[a].lambda = Some(4);
        }
        // `N-(thian-1-ylidene)benzamide`, `ethyl 2-(thiolan-1-ylidene)acetate`: スルフィミド・スルホニウムイリド (λ4)
        // (λ は決めない: `(1-methyliminothiolan-1-ylidene)amino` は λ6)
        let sulfur_ylidene = f.free_valence(a) == 0 && matches!(f.atoms[a].elem.as_str(), "S" | "Se" | "Te") && def.names[0] == "ylidene" && f.atoms[a].lambda.is_none() && f.atoms[a].charge == 0 && f.used_valence(a) == 2;
        if f.free_valence(a) < need && !sulfur_ylidene {
            return Err(BuildError::Valence(format!("no valence for suffix at {}", f.atoms[a].label)));
        }
        let mut last = None;
        match def.mode {
            SufMode::OnAtom | SufMode::Terminal => {
                for (smi, ord) in def.groups {
                    let g = template(smi)?;
                    let off = f.absorb(&g);
                    f.add_bond(a, off, *ord);
                    last = Some(off + g.atoms.len() - 1);
                }
                if let Some(o) = def.attach_order {
                    f.attach.push((a, o));
                }
            }
            SufMode::AddGroup => {
                let (smi, _) = def.groups[0];
                let g = template(smi)?;
                let off = f.absorb(&g);
                f.add_bond(a, off, 1);
                last = Some(off + g.atoms.len() - 1);
                if let Some(o) = def.attach_order {
                    f.attach.push((off, o));
                }
            }
        }
        if let (Some(labs), Some(x)) = (def.label, last) {
            // "N,N": label the last two atoms N and N-prime (more primes for later groups)
            let parts: Vec<&'static str> = labs.split(',').collect();
            let k0 = parts.len();
            for (j, lab) in parts.into_iter().enumerate() {
                let at = x + 1 + j - k0;
                if lab == "-" {
                    continue;
                }
                let k = n_label.entry(lab).or_insert(0);
                f.atoms[at].label = format!("{lab}{}", "'".repeat(*k));
                f.atoms[at].scope = 0;
                *k += 1;
            }
        }
    }
    let suf_atoms: Vec<usize> = if f.atoms.len() > before_all {
        (before_all..f.atoms.len()).collect()
    } else {
        anchors_all
    };
    f.annotate(sx.name_span.clone(), AnnotationKind::Suffix, suf_atoms, vec![]);
    Ok(())
}

/// 接尾語 -ide, -ylium の付く二つの hydro の炭素が sp3 (CH-, CH+) のままか。二つが同じ 6 員環にあって、それに
/// ベンゼン環が縮合して残るか、どちらも炭素の奇数員環だけにあるとき (`1,4-dihydropentalene-1,4-diide`)。
fn keeps_hydro_pair(f: &Frag, atoms: &[usize]) -> bool {
    let sat: Vec<usize> = atoms.iter().copied().filter(|&a| f.atoms[a].mancude && f.atoms[a].sat && f.atoms[a].elem == "C").collect();
    if sat.len() < 2 || f.perfect_matching(&(0..f.atoms.len()).filter(|&a| f.wants_double(a)).collect::<Vec<_>>()).is_none() {
        return false;
    }
    let rings = fusion::rings_of(f);
    let carbo = |r: &[usize]| r.iter().all(|&a| f.atoms[a].elem == "C");
    let benzo = |r: &[usize]| r.len() == 6 && r.iter().all(|&a| f.atoms[a].elem == "C" && f.wants_double(a));
    let fused = |r: &[usize], q: &[usize]| r.iter().filter(|a| q.contains(a)).count() == 2;
    rings.iter().any(|r| r.len() == 6 && sat.iter().all(|a| r.contains(a)) && rings.iter().any(|q| benzo(q) && fused(r, q)))
        || sat.iter().all(|a| rings.iter().filter(|r| r.contains(a)).all(|r| r.len() % 2 == 1 && carbo(r)))
}

pub(super) fn pick_yl_lowest(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    let want: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.wants_double(a)).collect();
    for a in default_order(f) {
        if taken.contains(&a) {
            continue;
        }
        if f.free_valence_strict(a) >= need {
            return Some(a);
        }
        if f.atoms[a].mancude && f.wants_double(a) && f.free_valence(a) >= need {
            let rest: Vec<usize> = want.iter().copied().filter(|&x| x != a).collect();
            if f.perfect_matching(&want).is_none() && f.perfect_matching(&rest).is_some() {
                return Some(a);
            }
        }
    }
    None
}

/// ロカントのない `morpholinyl`, `thiomorpholinyl` の結合点は N (`4-morpholinylaniline`, PubChem・OPSIN)。最小の番号は O/S なので
/// 位置の小さい順では C2 になってしまう。
fn morpholine_n(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    let ring: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.atoms[a].scope == 0).collect();
    let hetero = |l: &str| ring.iter().copied().find(|&a| f.atoms[a].label == l && f.atoms[a].elem != "C");
    let (x, n) = (hetero("1")?, hetero("4")?);
    let plain = ring.len() == 6 && ring.iter().all(|&a| !f.atoms[a].mancude && (a == x || a == n || f.atoms[a].elem == "C"));
    (plain && need == 1 && matches!(f.atoms[x].elem.as_str(), "O" | "S") && f.atoms[n].elem == "N" && !taken.contains(&n) && f.free_valence_strict(n) >= 1).then_some(n)
}

pub(super) fn pick_default_excluding(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    pick_default_excluding_impl(f, need, taken).or_else(|| pick_default(f, need * 2).filter(|_| need > 0))
}

pub(super) fn pick_default_excluding_impl(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    let order = default_order(f);
    let ok = |a: usize| !taken.contains(&a);
    order
        .iter()
        .copied()
        .find(|&a| ok(a) && !is_formyl_carbon(f, a) && f.free_valence_strict(a) >= need)
        // ほかの炭素がなければアルデヒドの炭素でよい (`(4-methylphenyl)formamido` は N でなく C に)
        .filter(|&a| f.atoms[a].elem == "C")
        .or_else(|| order.iter().copied().find(|&a| ok(a) && f.free_valence_strict(a) >= need))
        .or_else(|| order.iter().copied().find(|&a| ok(a) && f.free_valence(a) >= need))
}
