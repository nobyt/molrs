//! 不飽和・接尾語・同位体を母体に付ける。


use crate::ast::*;
use crate::dialect::{DialectSet, FeatureKind};
use crate::lexicon::SufMode;
use super::{BuildError, Ctx, R};
use super::frag::{self, BAtom, Frag};
use super::locate::{all_same, atom_at, default_order, fusion_label, label_key, n_capable, pick_default_excluding, pick_yl_lowest};
use super::parent::template;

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
                partners.push((a, b));
            } else {
                starts.push(a);
            }
        }
    }
    let mut pairs = partners;
    for a in starts {
        let b = next_atom(f, a).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        pairs.push((a, b));
    }
    for (a, b) in pairs {
        let bi = f.bond_index(a, b).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        if f.bonds[bi].order != 1 || f.bonds[bi].mancude {
            return Err(BuildError::Semantic("multiple bond placed twice".into()));
        }
        if f.free_valence(a) + 1 < u.order || f.free_valence(b) + 1 < u.order {
            return Err(BuildError::Valence("no valence for multiple bond".into()));
        }
        f.bonds[bi].order = u.order;
    }
    Ok(())
}

/// ロカントのない不飽和の始点 (既定位置の順、`reserved` の原子は使わない)。
fn unsat_starts(f: &Frag, u: &UnsatAst, reserved: &[usize]) -> Vec<usize> {
    unsat_starts_in(f, u, reserved, false)
}

/// `cumulated`: 隣り合う不飽和が原子を共有してよい (`propadiene`, `butatriene`)。
fn unsat_starts_in(f: &Frag, u: &UnsatAst, reserved: &[usize], cumulated: bool) -> Vec<usize> {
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

/// ロカント L の次の原子 (L+1、環なら 1 に戻る)。
fn next_atom(f: &Frag, a: usize) -> Option<usize> {
    let l = &f.atoms[a].label;
    let (n, rest) = label_key(l);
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
                    if cands.len() == 1 || all_same(f, &cands) { Some(cands[0]) } else { None }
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
                } else if def.attach_order.is_some() && def.groups.is_empty() {
                    // 位置なしの `pyrazolyl`: 指示水素を持てる原子なら最小のロカント (pyrazol-1-yl)
                    pick_yl_lowest(f, need, &atoms).or_else(|| pick_default_excluding(f, need, &atoms))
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
            atoms.push(atom_at(f, l)?);
        }
    }
    let mut h_atoms: Vec<usize> = Vec::new();
    for l in &sx.added_h {
        let a = atom_at(f, l)?;
        f.atoms[a].sat = true;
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
            partners.sort_by_key(|&a| (!gem(a), f.atoms[a].elem == "C", !f.neighbors(a).iter().any(|x| h_atoms.contains(x))));
            partners.truncate(sx.added_h.len());
        }
        for a in partners {
            f.atoms[a].sat = true;
        }
    }
    // `pyrrolo[1,2-a]quinoline-3,3-dicarbonitrile`, `naphthyridine-5,5-diol` (PubChem): 同じ位置に 2 つの接尾語
    let gem_at: Vec<usize> = atoms.iter().copied().filter(|&a| atoms.iter().filter(|&&x| x == a).count() >= 2).collect();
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
            if let Some(l) = f.atoms[a].lambda {
                f.atoms[a].lambda = Some(if uide || def.names[0] == "ium" { l + 1 } else { l.saturating_sub(1) });
            }
        }
        // PubChem の `2H-dibenzofuran-2-ide` はアリール陰イオン: 指示水素で飽和にした原子を
        // mancude に戻し、Kekulé 化で二重結合が割り当てられないときだけ (9H-fluoren-9-ide) 飽和にする
        // `5-bromo-2H-1,3-thiazol-2-ylium`, `3,7-dihydroquinazolin-7-ylium`: 指示水素の原子から H- を除くと sp2 の陽イオン
        if (def.charge < 0 || def.names[0] == "ylium") && f.atoms[a].mancude && f.atoms[a].sat {
            f.atoms[a].sat = false;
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
        let gem_c = gem_at.contains(&a) && f.atoms[a].elem == "C" && f.atoms[a].lambda.is_none() && !def.names[0].starts_with("yl");
        if f.free_valence(a) < need && (fusion_label(&f.atoms[a].label) || f.atoms[a].lambda.is_some() || onium || gem_c) && f.atoms[a].mancude && !f.atoms[a].sat {
            f.atoms[a].sat = true;
            if f.free_valence(a) < need {
                f.atoms[a].sat = false;
            } else {
                f.implied_h.push(a);
            }
        }
        if f.free_valence(a) < need {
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
                let k = n_label.entry(lab).or_insert(0);
                f.atoms[at].label = format!("{lab}{}", "'".repeat(*k));
                f.atoms[at].scope = 0;
                *k += 1;
            }
        }
    }
    Ok(())
}

pub(super) fn apply_isotopes(f: &mut Frag, specs: &[crate::ast::IsotopeSpec]) -> R<()> {
    for (mass, el, count, locs) in specs {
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
                } else {
                    if f.atoms[at].elem != *el {
                        return Err(BuildError::Semantic(format!("isotope {mass}{el} at {l} is not {el}")));
                    }
                    f.atoms[at].isotope = Some(*mass);
                }
            }
            continue;
        }
        if el == "H" {
            // 水素の同位体: 水素を持てる原子に明示の原子として付ける (重原子を先に、番号順)
            for _ in 0..*count {
                let at = default_order(f)
                    .into_iter()
                    .chain(0..f.atoms.len())
                    .find(|&a| f.atoms[a].elem != "H" && f.free_valence(a) >= 1)
                    .ok_or_else(|| BuildError::Valence("no hydrogen for isotope".into()))?;
                let mut h = BAtom::new("H");
                h.isotope = Some(*mass);
                let i = f.add_atom(h);
                f.add_bond(at, i, 1);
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
        }
    }
    Ok(())
}

/// 母体の前のロカント (`2-propanol`) を接尾語か不飽和に回す
pub(super) fn assign_front_locants(s: &SubstAst, suffixes: &mut [SuffixAst], unsat: &mut [UnsatAst]) -> R<()> {
    if let Some(front) = s.front_locants.as_ref() {
        let n = front.len() as u32;
        // 置換基 `2-propenyl` (CAS, 1979) は prop-2-en-1-yl: 結合点は 1 位で、前のロカントは不飽和のもの
        // `2-propenoic acid`, `9-octadecenoic acid` (CAS): 末端の接尾語 (oic acid, al, nitrile) は 1 位なので
        // 前のロカントは不飽和のもの
        // `2-butenol`, `3-tetradecenol`, `2-cyclohexenol` (OPSIN と同じ): 不飽和にロカントがなければ
        // 前のロカントは不飽和のもの (but-2-en-1-ol)。接尾語は最小の位置
        let yl_chain = (matches!(s.parent.kind, ParentKind::Chain(_))
            && suffixes.iter().all(|x| x.def.attach_order.is_some() || (x.def.mode == SufMode::Terminal && x.locants.is_empty()))
            || suffixes.iter().all(|x| x.def.charge == 0 && x.mult == 1 && x.locants.is_empty()) && !suffixes.is_empty())
            && unsat.iter().any(|u| u.locants.is_empty() && u.mult == n);
        if yl_chain {
            if let Some(u) = unsat.iter_mut().find(|u| u.locants.is_empty() && u.mult == n) {
                u.locants = front.clone();
            }
        } else if let Some(sx) = suffixes.iter_mut().find(|x| x.locants.is_empty() && x.mult == n) {
            sx.locants = front.clone();
            // `4(3H)-quinazolinone` の付加水素
            for l in sx.locants.iter_mut() {
                if let Some((a, h)) = l.text.clone().split_once('(') {
                    if let Some(h) = h.strip_suffix(')') {
                        for x in h.split(',') {
                            if let Some(x) = x.strip_suffix('H') {
                                sx.added_h.push(Locant { text: x.to_string(), span: l.span.clone(), lambda: None });
                            }
                        }
                        l.text = a.to_string();
                    }
                }
            }
        } else if let Some(u) = unsat.iter_mut().find(|u| u.locants.is_empty() && u.mult == n) {
            u.locants = front.clone();
        } else {
            return Err(BuildError::Locant("locants before parent have nothing to apply to".into()));
        }
    }
    Ok(())
}

/// 不飽和。ロカントのない ene は、二重結合を使う接尾語の原子を避ける
/// (`propenoyl` = prop-2-enoyl, `cyclopentadien-1-ylidene` = cyclopenta-2,4-dien-1-ylidene)
pub(super) fn apply_all_unsat(f: &mut Frag, suffixes: &[SuffixAst], unsat: &[UnsatAst], ctx: &mut Ctx) -> R<()> {
    let mut reserved: Vec<usize> = Vec::new();
    for sx in suffixes {
        // `propenol` は prop-1-en-1-ol のまま (OPSIN と同じ)。二重結合を使う接尾語だけ避ける
        if sx.def.mode == SufMode::AddGroup || (sx.def.groups.iter().all(|g| g.1 < 2) && sx.def.attach_order.unwrap_or(0) < 2) {
            continue;
        }
        if sx.locants.is_empty() {
            reserved.extend(default_order(f).first().copied());
        } else {
            reserved.extend(sx.locants.iter().filter_map(|l| atom_at(f, l).ok()));
        }
    }
    for u in unsat {
        apply_unsat(f, u, &reserved, ctx)?;
    }
    Ok(())
}

/// 位置のないケトン (`butanone`, `hexenone`) は鎖の末端でない炭素に置く: 末端の炭素ではアルデヒドになる。
/// 位置付きの接頭語の付く炭素は末端と見なさない (`1-phenylpropenone` = 1-phenylprop-2-en-1-one)
/// (`1,8-dichlorooctanone` は 1,8-dichlorooctan-2-one: ハロゲン・ヘテロ原子の基の付く末端は末端のまま。
/// そこにケトンを置くと酸ハロゲン化物・エステルになる)
pub(super) fn place_ketones_off_terminals(f: &Frag, s: &SubstAst, suffixes: &mut [SuffixAst], unsat: &[UnsatAst]) {
    let hetero_group = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.smiles.starts_with("Cl") || !g.smiles.starts_with(['C', 'c', '['])));
    let pre_atoms: Vec<usize> = s.prefixes.iter().filter(|p| !hetero_group(p)).flat_map(|p| p.locants.iter()).filter_map(|l| atom_at(f, l).ok()).collect();
    // 位置の決まった不飽和の原子 (`2-pentenone` の 2,3) にはケトンを置けない
    let unsat_atoms: Vec<usize> = unsat
        .iter()
        .flat_map(|u| u.locants.iter())
        .filter_map(|l| atom_at(f, l).ok())
        .flat_map(|a| {
            let next = f.atoms[a].label.parse::<u32>().ok().map(|k| (k + 1).to_string());
            let mut v = vec![a];
            v.extend(f.neighbors(a).into_iter().filter(|&b| next.as_deref() == Some(f.atoms[b].label.as_str())));
            v
        })
        .collect();
    for sx in suffixes.iter_mut() {
        if !sx.locants.is_empty() || !matches!(sx.def.names[0], "one" | "thione" | "selone") || !sx.added_h.is_empty() {
            continue;
        }
        // 鎖 (3 炭素以上) の母体だけ。ethanone/ethenone は 1 位のまま
        if !matches!(s.parent.kind, ParentKind::Chain(n) if n >= 3) {
            continue;
        }
        let order = default_order(f);
        let inner = |a: usize| pre_atoms.contains(&a) || f.neighbors(a).iter().filter(|&&b| f.atoms[b].scope == f.atoms[a].scope).count() > 1;
        let picks: Vec<usize> = order.iter().copied().filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem == "C" && !f.atoms[a].label.is_empty() && inner(a) && !unsat_atoms.contains(&a) && f.free_valence_strict(a) >= 2).take(sx.mult as usize).collect();
        let terminal_first = order.iter().copied().find(|&a| f.atoms[a].scope == 0 && f.free_valence_strict(a) >= 2).is_some_and(|a| !inner(a));
        if terminal_first && picks.len() == sx.mult as usize {
            sx.locants = picks.iter().map(|&a| Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }).collect();
        }
    }
}

/// 接尾語の書かれていない位置と、省略された λ を、接頭語の位置から決める。
pub(super) fn infer_suffix_sites(f: &mut Frag, s: &SubstAst, suffixes: &mut [SuffixAst]) {
    if matches!(s.parent.kind, ParentKind::Assembly { .. }) {
        ium_on_assembly_nitrogens(f, s, suffixes);
    }
    yl_beside_prefixes(f, s, suffixes);
    imply_lambda_by_suffixes(f, s, suffixes);
    ium_on_substituted_nitrogen(f, s, suffixes);
}

/// `1,1'-dimethyl-4,4'-bipyridinium` (位置のない ium の環集合): 置換基の付く環の N を全部陽イオンにする (OPSIN と同じ)
fn ium_on_assembly_nitrogens(f: &Frag, s: &SubstAst, suffixes: &mut [SuffixAst]) {
    // PubChem `1,1'-dimethyl-4,4'-bipyridin-1-ium difluoride`: 1 つだけ書かれた ium も同じ (参照は両方の N+)
    if let Some(sx) = suffixes.iter_mut().find(|x| x.def.charge > 0 && x.mult == 1 && (x.locants.is_empty() || x.locants.len() == 1 && x.locants[0].text == "1")) {
        let mut locs: Vec<Locant> = Vec::new();
        for p in &s.prefixes {
            if matches!(p.body, PrefixBody::Subst(_)) {
                for l in &p.locants {
                    if atom_at(f, l).is_ok_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude) && !locs.iter().any(|x| x.text == l.text) {
                        locs.push(l.clone());
                    }
                }
            }
        }
        if locs.len() >= 2 {
            sx.mult = locs.len() as u32;
            sx.locants = locs;
        }
    }
}

/// `2-methylthienyl`: 位置のない yl は、位置付きの接頭語の付く原子を避ける (thiophen-3-yl)。
/// 避けた結果が書かれた接頭語と重ならないときだけ (`2-methylthienyl` を 2-methylthiophen-2-yl にしない)
fn yl_beside_prefixes(f: &Frag, s: &SubstAst, suffixes: &mut [SuffixAst]) {
    let pre_atoms: Vec<usize> = s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_))).flat_map(|p| p.locants.iter()).filter_map(|l| atom_at(f, l).ok()).collect();
    // ヘテロ原子が NH 1 つだけの環 (`pyrrolyl`, `indolyl`): OPSIN も PubChem も炭素 (pyrrol-2-yl) と読む。
    // N が 2 つ以上 (`3,5-dimethylpyrazolyl`, `benzotriazolyl`, `2-methylimidazolyl`) の PubChem の参照は N1
    let hetero = (0..f.atoms.len()).filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem != "C").count();
    // 母体の前のロカント (`1-pyrrolylmethanol`, `(1-azolyl)`) は yl の位置
    // (`1-azolyl` の 1 は HW のヘテロ原子の位置。yl は書かれていない)
    if hetero == 1 && s.front_locants.is_none() && s.parent.replacements.iter().all(|r| r.locants.is_empty()) {
        for sx in suffixes.iter_mut() {
            if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() {
                continue;
            }
            let first = pick_yl_lowest(f, 1, &[]);
            if first.is_some_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude) {
                let c = default_order(f).into_iter().find(|&a| !pre_atoms.contains(&a) && f.atoms[a].scope == 0 && f.atoms[a].elem == "C" && f.atoms[a].mancude && f.free_valence_strict(a) >= 1);
                if let Some(a) = c {
                    sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
                }
            }
        }
    }
    if !pre_atoms.is_empty() {
        for sx in suffixes.iter_mut() {
            if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() {
                continue;
            }
            let need = 1;
            let first = pick_yl_lowest(f, need, &[]);
            if first.is_some_and(|a| pre_atoms.contains(&a) && f.free_valence_strict(a) < 2) {
                // H を実際に持つ原子を先に (`1-tert-butyltetrazolyl` は 5-yl。N2 にすると電荷分離になる)
                let strict = default_order(f).into_iter().find(|&a| !pre_atoms.contains(&a) && f.atoms[a].scope == 0 && f.free_valence_strict(a) >= need);
                if let Some(a) = strict.or_else(|| pick_yl_lowest(f, need, &pre_atoms)) {
                    sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
                }
            }
        }
    }
}

/// 接尾語の付く環の S, Se, Te の、省略された λ を補う。
fn imply_lambda_by_suffixes(f: &mut Frag, s: &SubstAst, suffixes: &[SuffixAst]) {
    // `(1-oxothietan-1-ylidene)amino`, `1-oxo-thian-1-yl`: 接尾語の付く環の S に oxo の接頭語もあれば
    // λ の省略 (結合の数の和が λ)
    for sx in suffixes.iter() {
        let Some(order) = sx.def.attach_order else { continue };
        for l in &sx.locants {
            let Ok(a) = atom_at(f, l) else { continue };
            let x = &f.atoms[a];
            if !matches!(x.elem.as_str(), "S" | "Se" | "Te") || x.lambda.is_some() || x.charge != 0 {
                continue;
            }
            let oxo = s
                .prefixes
                .iter()
                .filter(|p| matches!(&p.body, PrefixBody::Subst(y) if y.prefixes.is_empty() && matches!(&y.parent.kind, ParentKind::Group(g) if g.names[0] == "oxo")))
                .map(|p| p.locants.iter().filter(|m| m.text == l.text).count() as u8)
                .sum::<u8>();
            let lam = f.used_valence(a) + order * sx.mult as u8 + 2 * oxo;
            if oxo > 0 && matches!(lam, 4 | 6) {
                f.atoms[a].lambda = Some(lam);
                f.atoms[a].sat = true;
            }
        }
    }
    // `3,4-dihydro-1-benzothiopyran-1,1(2H)-dione` (CAS): 環の S に =O の接尾語が 2 つ付くのは λ6 の省略
    for sx in suffixes.iter() {
        if sx.locants.len() < 2 || sx.def.mode == SufMode::AddGroup || !sx.def.groups.iter().any(|g| g.1 == 2) {
            continue;
        }
        let ats: Vec<usize> = sx.locants.iter().filter_map(|l| atom_at(f, l).ok()).collect();
        for &a in &ats {
            let x = &f.atoms[a];
            if ats.iter().filter(|&&b| b == a).count() == 2 && matches!(x.elem.as_str(), "S" | "Se" | "Te") && x.lambda.is_none() && x.charge == 0 {
                f.atoms[a].lambda = Some(6);
                f.atoms[a].sat = true;
            }
        }
    }
}

/// `1,2,3-Oxadiazolium, 3-(1-methylpropyl)-5-hydroxy-`, `benzoxazolium, 3-ethyl-...`: 位置のない ium は
/// 置換基の付く環の N (指示水素の N は除く)。置換基は接尾語の後に付くので、ここで位置を決める
/// (位置のない置換基があれば、それが N に付くかもしれないので決めない: `3-acetonyl(phenacyl)-1,2,3-triazolium-5-olate`)
fn ium_on_substituted_nitrogen(f: &Frag, s: &SubstAst, suffixes: &mut [SuffixAst]) {
    if !matches!(s.parent.kind, ParentKind::Assembly { .. }) && s.prefixes.iter().all(|p| !matches!(p.body, PrefixBody::Subst(_)) || !p.locants.is_empty()) {
        let mut sub_n: Vec<usize> = s
            .prefixes
            .iter()
            .filter(|p| matches!(p.body, PrefixBody::Subst(_)))
            .flat_map(|p| p.locants.iter())
            .filter_map(|l| atom_at(f, l).ok())
            .filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem == "N" && f.atoms[a].mancude && !f.atoms[a].sat && f.atoms[a].charge == 0 && f.wants_double(a))
            .collect();
        sub_n.sort();
        sub_n.dedup();
        if let (Some(&a), Some(sx)) = (sub_n.first(), suffixes.iter_mut().find(|x| x.def.charge > 0 && x.def.names[0] == "ium" && x.mult == 1 && x.locants.is_empty())) {
            sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
        }
    }
}

/// 接尾語を順に付け、接尾語で加えた原子の同位体を記す。
pub(super) fn apply_suffixes(f: &mut Frag, suffixes: &[SuffixAst], ctx: &mut Ctx) -> R<()> {
    let mut n_label: std::collections::HashMap<&str, usize> = Default::default();
    for sx in suffixes {
        let before = f.atoms.len();
        apply_suffix(f, sx, &mut n_label, ctx)?;
        // `propan(18O)amide`: 接尾語で加えた原子の同位体
        for (mass, el, count, locs) in &sx.isotope {
            if !locs.is_empty() || el == "H" {
                return Err(BuildError::Semantic("isotope with locants on a suffix".into()));
            }
            let mut cands: Vec<usize> = (before..f.atoms.len()).filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
            // `benzene-1,4-(18O2)dicarboxylic acid`: 同じ接尾語が複数あれば、どの基にも同じ数ずつ
            let m = (sx.mult as usize).max(1);
            if m > 1 && (*count as usize).is_multiple_of(m) && cands.len().is_multiple_of(m) {
                let (each, take) = (cands.len() / m, *count as usize / m);
                if take <= each && each > 0 {
                    cands = cands.chunks(each).flat_map(|c| c[..take].to_vec()).collect();
                }
            }
            if cands.len() < *count as usize {
                return Err(BuildError::Semantic(format!("no {el} atom in the suffix for isotope {mass}")));
            }
            for &a in cands.iter().take(*count as usize) {
                f.atoms[a].isotope = Some(*mass);
            }
        }
    }
    Ok(())
}
