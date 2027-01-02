//! 塩・エステルの成分を組み合わせる (電荷の釣り合い、カルボン酸塩、有機金属)。

use super::*;

/// CAS の酸付加塩 `Piperidine, ..., monomethanesulfonate`, `... oxalate`: 中性の塩基に陽イオンなしで
/// 陰イオンの語が付いたら、その酸 (中性) を付加物とみなす (PubChem の構造も中性の酸)。
/// `ethylene glycol diacetate`, `triethylene glycol dimethacrylate`, `glycerol triacetate`:
/// 塩基性の N を持たないアルコール 1 語 + カルボン酸陰イオンの語は、塩でなくエステル。
/// 陰イオンの数だけアルコールの OH (sp3 炭素の上) をアシル化する。
pub(super) fn esterify_diol(words: &[&WordAst], ps: &mut Vec<Piece>) -> bool {
    // 語は化合物か陰イオンだけ (陽イオンの語や置換基の語があれば塩・エステルの別の形)
    let plain = words.iter().all(|w| match w {
        WordAst::Subst(s) => !s.is_substituent(),
        WordAst::Ion { def, .. } => def.kind == (IonKind::Anion { covalent: false }),
        _ => false,
    });
    if words.len() < 2 || !plain || ps.len() < 2 {
        return false;
    }
    // PubChem の `Phenol, 4-butyl-, acetate` (フェノール 1 つ) は混合物の記録。diacetate や `-2-ol formate` はエステル
    let phenol = words.iter().any(|w| matches!(w, WordAst::Subst(s) if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "phenol")));
    esterify_pieces_with(ps, !phenol)
}

/// 中性の成分 1 つ + カルボキシラートの成分: アルコールの OH をアシル化して 1 成分にする。
pub(super) fn esterify_pieces(ps: &mut Vec<Piece>) -> bool {
    esterify_pieces_with(ps, true)
}

/// `aromatic_one`: フェノールの OH 1 つだけでもエステルにする
pub(super) fn esterify_pieces_with(ps: &mut Vec<Piece>, aromatic_one: bool) -> bool {
    let Some(bi) = ps.iter().position(|p| p.comp.charge() == 0) else { return false };
    if ps.iter().enumerate().any(|(i, p)| i != bi && p.comp.charge() >= 0) {
        return false;
    }
    let base = &ps[bi].comp;
    let nb = |c: &Component, a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    // 塩になる N (アミン・ピリジン) があれば塩と読む。アミド・ピロール型の N (`2,2'-biindole-3,3'-diol diacetate`) は除く
    let nonbasic_n = |n: usize| {
        let ns = nb(base, n);
        let has_double = |x: usize| nb(base, x).iter().any(|&(_, o)| o == 2);
        ns.iter().all(|&(_, o)| o == 1)
            && (ns.iter().any(|&(x, _)| base.atoms[x].element == "C" && nb(base, x).iter().any(|&(y, o)| o == 2 && base.atoms[y].element == "O"))
                || ns.iter().filter(|&&(x, _)| has_double(x)).count() >= 2)
    };
    // ニトロ・アジド (電荷が隣どうしで打ち消し合う N) とニトリルは塩基でない
    let paired = |i: usize| nb(base, i).iter().any(|&(x, _)| base.atoms[x].charge * base.atoms[i].charge < 0);
    if (0..base.atoms.len()).any(|i| base.atoms[i].charge != 0 && !(paired(i) && matches!(base.atoms[i].element.as_str(), "N" | "O"))) {
        return false;
    }
    let inert_n = |i: usize| base.atoms[i].charge != 0 || nb(base, i).iter().any(|&(x, o)| o == 3 || base.atoms[x].element == "N" && base.atoms[x].charge > 0);
    let basic_n = base.atoms.iter().enumerate().filter(|(i, a)| a.element == "N" && !inert_n(*i) && !nonbasic_n(*i)).count();
    // アルコールの O (H 1 つ、sp3 炭素 1 つに結合)。その後にフェノールの O (`2,6-diiodophenol acetate`)
    let oh_on = |sp3: bool| -> Vec<usize> {
        (0..base.atoms.len())
            .filter(|&o| {
                let a = &base.atoms[o];
                let n = nb(base, o);
                a.element == "O"
                    && a.hydrogens == 1
                    && n.len() == 1
                    && base.atoms[n[0].0].element == "C"
                    && nb(base, n[0].0).iter().all(|&(_, ord)| ord == 1) == sp3
                    && (sp3 || nb(base, n[0].0).iter().all(|&(x, ord)| ord == 1 || base.atoms[x].element == "C"))
            })
            .collect()
    };
    let mut ohs = oh_on(true);
    ohs.extend(oh_on(false));
    // 陰イオンはそれぞれカルボキシラート 1 つ (O- が C(=O) に付く)
    let mut acyls: Vec<(usize, usize)> = Vec::new(); // (piece, O- の原子)
    let mut need = 0usize;
    for (i, p) in ps.iter().enumerate() {
        if i == bi {
            continue;
        }
        // ニトロ基 ([N+](=O)[O-]) の電荷は数えない (`3,5-dinitrobenzoate`)
        let nitro_o = |a: usize| nb(&p.comp, a).iter().any(|&(x, _)| p.comp.atoms[x].element == "N" && p.comp.atoms[x].charge == 1);
        let neg: Vec<usize> = (0..p.comp.atoms.len()).filter(|&a| p.comp.atoms[a].charge < 0 && !nitro_o(a)).collect();
        if p.comp.charge() != -1 {
            return false;
        }
        let [o] = neg.as_slice() else { return false };
        let n = nb(&p.comp, *o);
        let carboxylate = p.comp.atoms[*o].element == "O" && p.comp.atoms[*o].charge == -1 && n.len() == 1 && {
            let c = n[0].0;
            // スルホナート (`Cyclohexanone, 3-(hydroxymethyl)-, p-toluenesulfonate`) もエステルにする
            (p.comp.atoms[c].element == "C" || p.comp.atoms[c].element == "S") && nb(&p.comp, c).iter().any(|&(x, ord)| ord == 2 && p.comp.atoms[x].element == "O")
        };
        if !carboxylate {
            return false;
        }
        need += p.count as usize;
        acyls.push((i, *o));
    }
    let n_sp3 = oh_on(true).len();
    // 塩基性の N があっても、酸の数が N より多く OH の数と同じなら (`aporphine-10,11-diol, diacetate`) エステル
    if basic_n > 0 && !(need >= 2 && need > basic_n && ohs.len() == need) {
        return false;
    }
    if need == 0 || ohs.len() < need || ps[bi].count != 1 || need > n_sp3 && need == 1 && !aromatic_one {
        return false;
    }
    let mut comp = ps[bi].comp.clone();
    let mut k = 0;
    for &(pi, o_neg) in &acyls {
        for _ in 0..ps[pi].count {
            let an = &ps[pi].comp;
            let c_acyl = nb(an, o_neg)[0].0;
            let mut map = vec![usize::MAX; an.atoms.len()];
            for (j, a) in an.atoms.iter().enumerate() {
                if j == o_neg {
                    continue;
                }
                map[j] = comp.atoms.len();
                comp.atoms.push(a.clone());
            }
            for b in &an.bonds {
                if b.a != o_neg && b.b != o_neg {
                    comp.bonds.push(Bond { a: map[b.a], b: map[b.b], order: b.order });
                }
            }
            for st in &an.stereo {
                match st {
                    StereoDescriptor::Tetrahedral { atom, cip, mode } if map[*atom] != usize::MAX => comp.stereo.push(StereoDescriptor::Tetrahedral { atom: map[*atom], cip: *cip, mode: *mode }),
                    StereoDescriptor::RingRelative { a, b, cis } if map[*a] != usize::MAX && map[*b] != usize::MAX => {
                        comp.stereo.push(StereoDescriptor::RingRelative { a: map[*a], b: map[*b], cis: *cis })
                    }
                    StereoDescriptor::DoubleBond { a, b, cip, cis_trans } if map[*a] != usize::MAX && map[*b] != usize::MAX => {
                        comp.stereo.push(StereoDescriptor::DoubleBond { a: map[*a], b: map[*b], cip: *cip, cis_trans: cis_trans.clone() })
                    }
                    _ => {}
                }
            }
            for ann in &an.annotations {
                let atoms: Vec<usize> = ann.atoms.iter().filter_map(|&j| map.get(j).copied()).filter(|&x| x != usize::MAX).collect();
                let bonds: Vec<(usize, usize)> = ann
                    .bonds
                    .iter()
                    .filter_map(|&(a, b)| {
                        let x = *map.get(a)?;
                        let y = *map.get(b)?;
                        (x != usize::MAX && y != usize::MAX).then_some((x.min(y), x.max(y)))
                    })
                    .collect();
                if !atoms.is_empty() || !bonds.is_empty() {
                    comp.annotations.push(SpanAnnotation { span: ann.span.clone(), kind: ann.kind, atoms, bonds });
                }
            }
            let o = ohs[k];
            k += 1;
            comp.atoms[o].hydrogens = 0;
            comp.bonds.push(Bond { a: o, b: map[c_acyl], order: BondOrder::Single });
        }
    }
    let count = ps[bi].count;
    ps.clear();
    ps.push(Piece { comp, count, explicit: false });
    true
}

/// CAS `Ammonium, (2-hydroxyethyl)trimethyl-, chloride, allylcarbamate`, `Piperidinium, ...-4-hydroxy-, bromide, ...valerate`:
/// 陽イオン 1 つ + ハロゲン化物などの陰イオン + カルボキシラート 1 つで負電荷が 1 余るなら、カルボキシラートは
/// 陽イオンの OH のエステル。
pub(super) fn esterify_cation_salt(ps: &mut Vec<Piece>) -> bool {
    let total: i64 = ps.iter().map(|p| p.comp.charge() as i64 * p.count as i64).sum();
    if total != -1 {
        return false;
    }
    let cations: Vec<usize> = (0..ps.len()).filter(|&i| ps[i].comp.charge() > 0).collect();
    let [ci] = cations.as_slice() else { return false };
    if ps[*ci].count != 1 {
        return false;
    }
    let nb = |c: &Component, a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    // カルボキシラート (O- が C(=O) に付く) の陰イオン
    let carbox = |c: &Component| -> Option<usize> {
        let negs: Vec<usize> = (0..c.atoms.len()).filter(|&a| c.atoms[a].charge < 0).collect();
        let [o] = negs.as_slice() else { return None };
        let n = nb(c, *o);
        (c.atoms[*o].element == "O" && n.len() == 1 && c.atoms[n[0].0].element == "C" && nb(c, n[0].0).iter().any(|&(x, ord)| ord == 2 && c.atoms[x].element == "O")).then_some(*o)
    };
    let acyls: Vec<usize> = (0..ps.len()).filter(|&i| i != *ci && ps[i].count == 1 && ps[i].comp.atoms.len() > 2 && carbox(&ps[i].comp).is_some()).collect();
    let [ai] = acyls.as_slice() else { return false };
    if !(0..ps.len()).any(|i| i != *ci && i != *ai && ps[i].comp.charge() < 0) {
        return false;
    }
    let base = &ps[*ci].comp;
    let ohs: Vec<usize> = (0..base.atoms.len())
        .filter(|&o| {
            let n = nb(base, o);
            base.atoms[o].element == "O" && base.atoms[o].hydrogens == 1 && base.atoms[o].charge == 0 && n.len() == 1 && base.atoms[n[0].0].element == "C"
        })
        .collect();
    let [o] = ohs.as_slice() else { return false };
    let an = ps[*ai].comp.clone();
    let o_neg = carbox(&an).unwrap();
    let c_acyl = nb(&an, o_neg)[0].0;
    let comp = &mut ps[*ci].comp;
    let mut map = vec![usize::MAX; an.atoms.len()];
    for (j, a) in an.atoms.iter().enumerate() {
        if j != o_neg {
            map[j] = comp.atoms.len();
            comp.atoms.push(a.clone());
        }
    }
    for b in &an.bonds {
        if b.a != o_neg && b.b != o_neg {
            comp.bonds.push(Bond { a: map[b.a], b: map[b.b], order: b.order });
        }
    }
    for st in &an.stereo {
        if let StereoDescriptor::Tetrahedral { atom, cip, mode } = st {
            if map[*atom] != usize::MAX {
                comp.stereo.push(StereoDescriptor::Tetrahedral { atom: map[*atom], cip: *cip, mode: *mode });
            }
        }
    }
    for ann in &an.annotations {
        let atoms: Vec<usize> = ann.atoms.iter().filter_map(|&j| map.get(j).copied()).filter(|&x| x != usize::MAX).collect();
        let bonds: Vec<(usize, usize)> = ann
            .bonds
            .iter()
            .filter_map(|&(a, b)| {
                let x = *map.get(a)?;
                let y = *map.get(b)?;
                (x != usize::MAX && y != usize::MAX).then_some((x.min(y), x.max(y)))
            })
            .collect();
        if !atoms.is_empty() || !bonds.is_empty() {
            comp.annotations.push(SpanAnnotation { span: ann.span.clone(), kind: ann.kind, atoms, bonds });
        }
    }
    comp.atoms[*o].hydrogens = 0;
    comp.bonds.push(Bond { a: *o, b: map[c_acyl], order: BondOrder::Single });
    ps.remove(*ai);
    true
}

pub(super) fn protonate_acid_salt(words: &[&WordAst], ps: &mut [Piece]) {
    let anion_words = words.iter().filter(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == (IonKind::Anion { covalent: false }))).count();
    let base_words = words.iter().filter(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())).count();
    // (`Guanidine, ..., sulfate, hydrate`: 水和の語は数えない)
    let hydrate_words = words.iter().filter(|w| matches!(w, WordAst::Class { word: ClassWord::Hydrate, .. })).count();
    if words.len() < 2 || anion_words + base_words + hydrate_words != words.len() {
        return;
    }
    // 陽イオンの成分があれば塩のまま (ニトロ基の N+ は数えない: 正味の電荷で見る)
    if ps.iter().any(|p| p.comp.charge() > 0) {
        return;
    }
    let neutral_org = ps.iter().any(|p| p.comp.charge() == 0 && p.comp.atoms.iter().any(|a| a.element == "C"));
    if !neutral_org {
        return;
    }
    // 負電荷が O/S/N/ハロゲン以外 (`tetrafluoroborate` の B, `hexafluorophosphate` の P) なら酸の形にしない
    let protonable = |e: &str| matches!(e, "O" | "S" | "Se" | "N" | "F" | "Cl" | "Br" | "I" | "C");
    // 陽イオンの原子を含む無機の陰イオン (nitrate) はそのまま (PubChem の書き方)。picrate (有機) は酸の形
    let inorganic_zwitter = |c: &Component| c.atoms.iter().any(|a| a.charge > 0) && !c.atoms.iter().any(|a| a.element == "C");
    for p in ps.iter_mut().filter(|p| p.comp.charge() < 0 && !inorganic_zwitter(&p.comp) && p.comp.atoms.iter().all(|a| a.charge >= 0 || protonable(&a.element))) {
        // ニトロ基・N-オキシドの O- (隣の陽イオンと対になるもの、陽イオン 1 つに 1 つ) はそのまま。
        // 硝酸イオンの余りの O- はプロトン化する
        let mut paired = vec![false; p.comp.atoms.len()];
        for c in 0..p.comp.atoms.len() {
            if p.comp.atoms[c].charge <= 0 {
                continue;
            }
            let nb = p.comp.bonds.iter().filter_map(|b| if b.a == c { Some(b.b) } else if b.b == c { Some(b.a) } else { None });
            if let Some(o) = nb.into_iter().find(|&o| p.comp.atoms[o].charge < 0 && !paired[o]) {
                paired[o] = true;
            }
        }
        for (i, a) in p.comp.atoms.iter_mut().enumerate() {
            if a.charge < 0 && !paired[i] {
                a.hydrogens += (-a.charge) as u8;
                a.charge = 0;
            }
        }
    }
}

pub(super) fn advance(idx: &mut [usize], alts: &[Vec<WordAst>]) -> bool {
    for i in (0..idx.len()).rev() {
        idx[i] += 1;
        if idx[i] < alts[i].len() {
            return true;
        }
        idx[i] = 0;
    }
    false
}

/// 置換基のないエタン・単環のシクロアルカン: どの位置に電荷を置いても同じ (`ethanide`, `cyclohexanide`)。
pub(super) fn all_same(f: &Frag, cands: &[usize]) -> bool {
    let n = f.atoms.len();
    cands.len() == n
        && f.atoms.iter().all(|a| a.elem == "C" && a.charge == 0 && !a.mancude)
        && f.bonds.iter().all(|b| b.order == 1)
        && (n == 2 || f.bonds.len() == n && (0..n).all(|a| f.neighbors(a).len() == 2))
}

/// 塩の個数をそろえる (個数が書かれていないときだけ)。
pub(super) fn balance(pieces: &mut [Piece], ctx: &mut Ctx) {
    let total: i32 = pieces.iter().map(|p| p.comp.charge() * p.count as i32).sum();
    if total == 0 {
        return;
    }
    let cats: Vec<usize> = (0..pieces.len()).filter(|&i| pieces[i].comp.charge() > 0).collect();
    let ans: Vec<usize> = (0..pieces.len()).filter(|&i| pieces[i].comp.charge() < 0).collect();
    if cats.len() == 1 && ans.len() == 1 && !pieces[cats[0]].explicit && !pieces[ans[0]].explicit {
        let qc = pieces[cats[0]].comp.charge();
        let qa = -pieces[ans[0]].comp.charge();
        let l = lcm(qc, qa);
        pieces[cats[0]].count = (l / qc) as u32;
        pieces[ans[0]].count = (l / qa) as u32;
    } else if cats.len() == 1 && ans.len() == 1 && pieces[cats[0]].explicit != pieces[ans[0]].explicit {
        // `...piperazinium dichloride`: 個数の書かれていない側をそろえる
        let (fixed, free) = if pieces[ans[0]].explicit { (ans[0], cats[0]) } else { (cats[0], ans[0]) };
        let q = pieces[fixed].comp.charge().abs() * pieces[fixed].count as i32;
        // `Glycine, N,N-bis(carboxymethyl)-, dilithium salt`, `citric acid disodium salt`: 多塩基酸は 1 分子の
        // カルボキシ基の数で合わせる (分子を増やしたり電荷を余らせたりしない。PubChem と同じ)
        if free == ans[0] && pieces[free].count == 1 {
            adjust_carboxylates(&mut pieces[free].comp, q);
        }
        let qf = pieces[free].comp.charge().abs();
        if q % qf == 0 {
            pieces[free].count = (q / qf) as u32;
        } else {
            ctx.warnings.push(format!("net charge {total:+}"));
        }
    } else {
        ctx.warnings.push(format!("net charge {total:+}"));
    }
}

/// 陰イオンの電荷が -want になるようにカルボキシ基の O を脱プロトン化・プロトン化する (できるだけ)。
pub(super) fn adjust_carboxylates(c: &mut Component, want: i32) {
    let nbrs = |c: &Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    // カルボキシの O (単結合で C に、その C は別の O と二重結合)
    let carboxy_o = |c: &Component, o: usize| -> bool {
        let a = &c.atoms[o];
        if a.element != "O" || a.isotope.is_some() {
            return false;
        }
        let ns = nbrs(c, o);
        if ns.len() != 1 || c.atoms[ns[0]].element != "C" {
            return false;
        }
        let cc = ns[0];
        c.bonds.iter().any(|b| (b.a == cc || b.b == cc) && b.order == BondOrder::Double && {
            let x = if b.a == cc { b.b } else { b.a };
            x != o && c.atoms[x].element == "O"
        })
    };
    let mut q = -c.charge();
    if want <= 0 || q <= 0 || q == want {
        return;
    }
    let idx: Vec<usize> = (0..c.atoms.len()).filter(|&i| carboxy_o(c, i)).collect();
    if q < want {
        for &i in &idx {
            if q == want {
                break;
            }
            if c.atoms[i].charge == 0 && c.atoms[i].hydrogens == 1 {
                c.atoms[i].hydrogens = 0;
                c.atoms[i].charge = -1;
                q += 1;
            }
        }
    } else {
        for &i in idx.iter().rev() {
            if q == want {
                break;
            }
            if c.atoms[i].charge == -1 && c.atoms[i].hydrogens == 0 {
                c.atoms[i].hydrogens = 1;
                c.atoms[i].charge = 0;
                q -= 1;
            }
        }
        // `(1-hydroxyethylidene)bisphosphonic acid disodium salt`: 二価になったホスホン酸・リン酸の基から 1 つずつ戻す
        let on_p = |c: &Component, i: usize| -> Option<usize> {
            let ns = nbrs(c, i);
            (c.atoms[i].element == "O" && c.atoms[i].charge == -1 && ns.len() == 1 && c.atoms[ns[0]].element == "P").then(|| ns[0])
        };
        for keep in [1usize, 0] {
            for i in (0..c.atoms.len()).rev() {
                if q == want {
                    return;
                }
                let Some(p) = on_p(c, i) else { continue };
                if (0..c.atoms.len()).filter(|&x| on_p(c, x) == Some(p)).count() > keep {
                    c.atoms[i].hydrogens = 1;
                    c.atoms[i].charge = 0;
                    q -= 1;
                }
            }
        }
    }
}

pub(super) fn lcm(a: i32, b: i32) -> i32 {
    fn gcd(a: i32, b: i32) -> i32 {
        if b == 0 {
            a
        } else {
            gcd(b, a % b)
        }
    }
    a / gcd(a, b) * b
}

/// アルカリ金属・Mg と炭素・ハロゲンの結合を切ってイオンにする (`[Li+].[CH2-]CCC`, `[Mg+2].[CH3-].[Br-]`)。
pub(super) fn ionize_organometal(c: &mut Component) {
    let deg = |i: usize| c.bonds.iter().filter(|b| b.a == i || b.b == i).count();
    let metals: Vec<usize> = (0..c.atoms.len()).filter(|&i| (matches!(c.atoms[i].element.as_str(), "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba") || c.atoms[i].element == "Zn" && deg(i) == 1) && c.atoms[i].charge == 0).collect();
    let mut keep = Vec::new();
    for b in std::mem::take(&mut c.bonds) {
        let m = if metals.contains(&b.a) { Some((b.a, b.b)) } else if metals.contains(&b.b) { Some((b.b, b.a)) } else { None };
        match m {
            // `sodiosodium`, `potassiopotassium` は 2 原子の分子
            Some((m, o)) if b.order == BondOrder::Single && c.atoms[m].element != c.atoms[o].element => {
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
