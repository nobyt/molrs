//! 接頭語 (hydro・橋・λ・置換基・perhalo ...) を母体に付ける。

use crate::ast::*;
use crate::dialect::{DialectSet, FeatureKind};
use crate::lexicon::SufMode;

use super::frag::{BAtom, Frag};
use super::locate::{alpha_amino_n, amide_n, anilino_n, atom_at, default_order, fusion_label, n_capable, omega_site, pick_default, pick_default_excluding_impl, ureido_n};
use super::subst::build_subst;
use super::{BARE_LINKER_YLIDENE, BuildError, Ctx, R};

/// deoxy: その位置の OH を外す (番号が詰まるので、ほかの操作より先に)
pub(super) fn remove_deoxy_oxygens(f: &mut Frag, s: &SubstAst) -> R<()> {
    for pre in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Deoxy)) {
        let locs: Vec<Locant> = if pre.locants.is_empty() {
            if pre.mult != 1 {
                return Err(BuildError::Locant("deoxy without locants".into()));
            }
            vec![Locant { text: "2'".into(), span: pre.span.clone(), lambda: None }]
        } else {
            pre.locants.clone()
        };
        for l in &locs {
            let a = atom_at(f, l)?;
            let o = f
                .neighbors(a)
                .into_iter()
                .find(|&o| f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1 && f.bond_order(a, o) == 1)
                .ok_or_else(|| BuildError::Semantic(format!("no OH to remove at {}", l.text)))?;
            f.remove_atom(o);
        }
    }
    Ok(())
}

/// 指示水素・hydro (Kekulé 化の前提なので先に)。指示水素を先に置いてから hydro の位置を選ぶ
pub(super) fn apply_hydrogen_prefixes(f: &mut Frag, s: &SubstAst, suffixes: &[SuffixAst], ctx: &mut Ctx) -> R<()> {
    for pre in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::IndicatedH)) {
        for l in &pre.locants {
            let a = atom_at(f, l)?;
            f.atoms[a].sat = true;
        }
    }
    for pre in &s.prefixes {
        match pre.body {
            PrefixBody::Hydro if pre.locants.is_empty() => hydro_without_locants(f, s, pre, suffixes, ctx)?,
            PrefixBody::Hydro => hydro_at_locants(f, s, pre)?,
            PrefixBody::Lambda(n) => set_lambda(f, s, pre, n)?,
            PrefixBody::Dehydro => dehydro(f, pre)?,
            _ => {}
        }
    }
    Ok(())
}

/// 位置のない hydro (`tetrahydro...`) の付く原子を選ぶ。
fn hydro_without_locants(f: &mut Frag, s: &SubstAst, pre: &PrefixAst, suffixes: &[SuffixAst], ctx: &mut Ctx) -> R<()> {
    // 接尾語の位置と付加水素 (`-4a(2H)-ol`, `-6(2H)-yl`) で飽和になる原子は除いて選ぶ
    let cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.wants_double(a)).collect();
    let mut reserved: Vec<usize> = Vec::new();
    for sx in suffixes.iter().filter(|sx| !sx.added_h.is_empty()) {
        for l in sx.locants.iter().chain(&sx.added_h) {
            if let Ok(a) = atom_at(f, l) {
                reserved.push(a);
            }
        }
    }
    // `hexahydropyrido[2,1-c][1,4]oxazine-3,4-dione`: =O の原子も後回しにする。ただし残る
    // mancude の原子が奇数になるとき (`tetrahydronaphthalen-1-one`) は =O の原子も hydro に数える
    let mut keto: Vec<usize> = Vec::new();
    for sx in suffixes.iter().filter(|sx| sx.added_h.is_empty() && sx.def.mode != SufMode::AddGroup && sx.def.groups.iter().any(|g| g.1 >= 2)) {
        keto.extend(sx.locants.iter().filter_map(|l| atom_at(f, l).ok()).filter(|a| cands.contains(a) && !reserved.contains(a)));
    }
    let rest = cands.len() as i64 - pre.mult as i64 - keto.len() as i64;
    // =O の隣の置換された N は、ケトンの (省略された) 付加水素で飽和する: hydro に数えない
    // (`1-acetyl-4-benzylhexahydro-2H-pyrrolo[3,2-b]azepin-5-one` は 4H + 2H + hexahydro で全飽和)
    let mut keto_nbr: Vec<usize> = Vec::new();
    if !keto.is_empty() && rest >= 0 && rest % 2 == 0 {
        for &k in &keto {
            keto_nbr.extend(f.neighbors(k).into_iter().filter(|&x| f.atoms[x].elem == "N" && cands.contains(&x)));
        }
        reserved.extend(keto);
    }
    // 置換基の付く環の N と、R/S の付く原子は sp3 なので先に選ぶ
    // (`(3aR,8aR)-4-benzyl-1-benzoylhexahydro-2H-pyrrolo[3,2-b]azepin-5-one` は全飽和)
    let mut prefer: Vec<usize> = Vec::new();
    for q in s.prefixes.iter().filter(|q| matches!(q.body, PrefixBody::Subst(_))) {
        prefer.extend(q.locants.iter().filter_map(|l| atom_at(f, l).ok()).filter(|&a| f.atoms[a].elem != "C"));
    }
    // 結合点 (`-5-yl`) の環の N も同じ
    for sx in suffixes.iter().filter(|sx| sx.def.mode == SufMode::AddGroup || sx.def.groups.is_empty()) {
        prefer.extend(sx.locants.iter().filter_map(|l| atom_at(f, l).ok()).filter(|&a| f.atoms[a].elem != "C"));
    }
    for st in s.stereo.iter().filter(|st| matches!(st.desc.as_str(), "R" | "S" | "R*" | "S*" | "RS" | "SR")) {
        if let Some(l) = &st.locant {
            prefer.extend(atom_at(f, l).ok());
        }
    }
    let subst_n = prefer.clone();
    prefer.retain(|a| cands.contains(a) && !reserved.contains(a) && !keto_nbr.contains(a));
    // (置換された N で =O の隣のものは最後に回す)
    for &a in &keto_nbr {
        if subst_n.contains(&a) && !reserved.contains(&a) {
            reserved.push(a);
        }
    }
    let free: Vec<usize> = cands.iter().copied().filter(|a| !reserved.contains(a) && !prefer.contains(a)).collect();
    // 足りなければ予約した原子も使う (`tetrahydro-1,3(2H)-pyridinedicarboxamide` は全飽和)
    let mut pick: Vec<usize> = Vec::new();
    for a in cands.iter().copied().filter(|a| prefer.contains(a)).chain(free.iter().copied()).chain(cands.iter().copied().filter(|a| reserved.contains(a))) {
        if !pick.contains(&a) {
            pick.push(a);
        }
    }
    // OPSIN・PubChem: 置換基の付く環の N は hydro に数えずに飽和する読みもある。書かれた読みで
    // 二重結合が 1 つだけ残り、その読みなら全部飽和するときはそちら
    // (`1-methylhexahydro-2H-pyrrolo[3,2-c]pyridine` は全飽和)
    let free_n: Vec<usize> = prefer.iter().copied().filter(|&a| f.atoms[a].elem != "C").collect();
    let n_pref = free_n.len();
    let keto_left = reserved.iter().filter(|a| f.atoms[**a].elem != "N" && cands.contains(a)).count();
    let left_strict = cands.len() as i64 - pre.mult as i64 - keto_left as i64;
    let pick: Vec<usize> = if n_pref > 0 && left_strict == 2 && left_strict - n_pref as i64 <= 1 && pick.len() >= pre.mult as usize + n_pref {
        for &a in &free_n {
            f.atoms[a].sat = true;
        }
        pick.into_iter().filter(|a| !free_n.contains(a)).collect()
    } else {
        pick
    };
    let mut chosen = 0;
    for a in pick {
        if chosen == pre.mult {
            break;
        }
        f.atoms[a].sat = true;
        chosen += 1;
    }
    // PubChem `1,3,3-trioxooctahydro-1H-3λ6-pyrrolo[2,1-d][1,2,5]thiadiazepine`: 指示水素が
    // 余分で 1 つ足りないだけで全部飽和するなら、そのまま全飽和にする
    let has_ih = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::IndicatedH) && !p.locants.is_empty());
    if chosen + 1 == pre.mult && has_ih && !(0..f.atoms.len()).any(|a| f.wants_double(a)) {
        ctx.warnings.push("indicated hydrogen plus hydro prefixes overcount; fully saturated".into());
        return Ok(());
    }
    if chosen != pre.mult {
        return Err(BuildError::Semantic("cannot place hydro prefixes".into()));
    }
    ctx.feature(FeatureKind::LocantOmitted("hydro".into()), pre.span.clone(), DialectSet::ALL, "hydro locants omitted");
    Ok(())
}

/// 位置の書かれた hydro。
fn hydro_at_locants(f: &mut Frag, s: &SubstAst, pre: &PrefixAst) -> R<()> {
    if pre.locants.len() != pre.mult as usize {
        return Err(BuildError::Locant("hydro locant count".into()));
    }
    // 二重結合を書いた保持名の母体 (`Thymidine, 5,6-dihydro-`): 隣り合う 2 原子の二重結合を単結合にする
    let kek: Vec<usize> = pre.locants.iter().filter_map(|l| atom_at(f, l).ok()).collect();
    if kek.len() == 2 && kek.iter().all(|&a| !f.atoms[a].mancude) {
        if let Some(bi) = f.bond_index(kek[0], kek[1]).filter(|&bi| f.bonds[bi].order == 2) {
            f.bonds[bi].order = 1;
            return Ok(());
        }
    }
    // 橋の原子 (`1,2,4,7,7a,13-hexahydro-4,12-methano...` の 13): 橋はあとで飽和の原子として付ける
    let max_label = f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0);
    let has_bridge = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Bridge(a) if !a.starts_with('*')));
    for l in &pre.locants {
        if has_bridge && atom_at(f, l).is_err() && l.text.parse::<u32>().is_ok_and(|k| k > max_label) {
            continue;
        }
        let a = atom_at(f, l)?;
        if !f.atoms[a].mancude || f.atoms[a].sat {
            return Err(BuildError::Semantic(format!("hydro at {} not possible", l.text)));
        }
        f.atoms[a].sat = true;
    }
    Ok(())
}

/// λ 標記。
fn set_lambda(f: &mut Frag, s: &SubstAst, pre: &PrefixAst, n: u8) -> R<()> {
    if pre.locants.is_empty() {
        let a = (0..f.atoms.len()).find(|&i| f.atoms[i].elem != "C").unwrap_or(0);
        // `lambda1-boranuide`: 母体名が既に -uide
        let uide = f.atoms[a].charge < 0 && matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.ends_with("anuide"));
        // (`lambda2-ruthenium(2+)`: 水素を補わない金属では λ は形だけ)
        if !f.atoms[a].bare {
            f.atoms[a].lambda = Some(n + u8::from(uide));
        }
    } else {
        for l in &pre.locants {
            let a = atom_at(f, l)?;
            f.atoms[a].lambda = l.lambda;
        }
    }
    Ok(())
}

/// 組ごとに結合を 1 次増やす。mancude の環で残った二重結合なら三重結合 (`4,5-didehydro...thiepine`)
fn dehydro(f: &mut Frag, pre: &PrefixAst) -> R<()> {
    for pair in pre.locants.chunks(2) {
        let [x, y] = pair else { return Err(BuildError::Locant("dehydro locants come in pairs".into())) };
        let (a, b) = (atom_at(f, x)?, atom_at(f, y)?);
        let bi = f.bond_index(a, b).ok_or_else(|| BuildError::Locant(format!("no bond {}-{} for dehydro", x.text, y.text)))?;
        let arom = f.atoms[a].mancude && !f.atoms[a].sat && f.atoms[b].mancude && !f.atoms[b].sat;
        if arom {
            f.atoms[a].sat = true;
            f.atoms[b].sat = true;
            f.bonds[bi].order = 3;
        } else if f.atoms[a].mancude && !f.atoms[a].sat || f.atoms[b].mancude && !f.atoms[b].sat {
            return Err(BuildError::Semantic("dehydro next to a mancude atom".into()));
        } else {
            f.bonds[bi].order += 1;
        }
    }
    Ok(())
}

/// 橋 (`4,7-epoxy`): 橋の原子は最大の番号の続き。橋頭が mancude なら飽和 (暗黙の hydro)
/// 橋の接頭語は分離できず、母体の直前に置く
pub(super) fn add_bridges(f: &mut Frag, s: &SubstAst) -> R<()> {
    if let Some(i) = s.prefixes.iter().position(|p| matches!(p.body, PrefixBody::Bridge(_))) {
        // CAS の鎖・単環 (`4,5-epoxy-4-methylpentyl`) では他の接頭語と並べて書く
        // ステロイド (`3-(acetyloxy)-16,17-epoxy-6-methylpregn-5-en-20-one`) も
        let detachable = matches!(s.parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_))
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some() || d.name == "morphinan")
            || matches!(s.prefixes[i].body, PrefixBody::Bridge(a) if a.starts_with('*'));
        // CAS の epoxy は分離できる接頭語 (`4,5-epoxy-6-methoxy-6,14-ethenomorphinan`): epoxy 以外の橋から後ろを見る
        let is_epoxy = |p: &PrefixAst| matches!(p.body, PrefixBody::Bridge(a) if a.trim_start_matches('*') == "O");
        // (epoxy 以外の橋もあるときだけ。`2,3-epoxypropyl4-methoxyphenyl` を bridged benzene と読まない)
        // hydro で橋頭を飽和するとき (`3,4-epoxy-3,4-dihydro-2,2-dimethyl-2H-1-benzopyran`) も epoxy は分離できる
        let hydro = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro));
        let i = s.prefixes.iter().position(|p| matches!(p.body, PrefixBody::Bridge(_)) && !is_epoxy(p)).unwrap_or(if hydro { s.prefixes.len() } else { i });
        // (`4,7-methano-1H-indene`: 指示水素は母体の一部)
        if !detachable && i < s.prefixes.len() && s.prefixes[i + 1..].iter().any(|p| !matches!(p.body, PrefixBody::Bridge(_) | PrefixBody::IndicatedH)) {
            return Err(BuildError::Semantic("bridge prefix must stand next to its parent".into()));
        }
    }
    for pre in &s.prefixes {
        let PrefixBody::Bridge(atoms0) = pre.body else { continue };
        let subst_bridge = atoms0.starts_with('*');
        let atoms = atoms0.trim_start_matches('*');
        // `1,2,5,6-diepoxy`: ロカントの組ごとに 1 本
        for pair in pre.locants.chunks(2) {
            let [la, lb] = pair else { return Err(BuildError::Locant("bridge needs locant pairs".into())) };
            let a = atom_at(f, la)?;
            let b = atom_at(f, lb)?;
            // CAS `4,4-ethylenedioxy` (ケタールのスピロ環): 同じ原子の 2 つの結合で閉じる
            if a == b && !(subst_bridge && f.free_valence(a) >= 2) {
                return Err(BuildError::Locant("bridge between the same atom".into()));
            }
            for &h in &[a, b] {
                if subst_bridge {
                    if f.free_valence(h) < 1 {
                        return Err(BuildError::Valence(format!("no free valence on {} for substituent", f.atoms[h].label)));
                    }
                } else if f.atoms[h].mancude && !f.atoms[h].sat {
                    // 橋頭は橋の結合の分だけ環の二重結合を持てなくなることがある: 足りなければ kekulize が水素を補う
                    f.atoms[h].hcand = true;
                    f.atoms[h].hpref = 0;
                }
            }
            let mut next = f
                .atoms
                .iter()
                .filter(|x| x.scope == 0)
                .filter_map(|x| x.label.parse::<u32>().ok())
                .max()
                .unwrap_or(0)
                + 1;
            let mut prev = a;
            let mut order = 1;
            for c in atoms.chars() {
                if c == '=' {
                    order = 2;
                    continue;
                }
                let mut at = BAtom::new(&c.to_string());
                if !subst_bridge {
                    at.label = next.to_string();
                }
                next += 1;
                let i = f.add_atom(at);
                f.add_bond(prev, i, order);
                order = 1;
                prev = i;
            }
            f.add_bond(prev, b, 1);
        }
    }
    Ok(())
}

/// `1,1-dihydroxy-1,2-benzothiazol-3-one` (PubChem): mancude 環の S に単結合の基が 2 つ付くのは λ4 の省略
pub(super) fn imply_lambda4_by_prefixes(f: &mut Frag, s: &SubstAst) {
    for pre in &s.prefixes {
        // 単結合で付く基だけ (`1,1-dioxo` は λ6 の省略で別の扱い)
        let single = matches!(&pre.body, PrefixBody::Subst(x) if x.suffixes.iter().all(|sx| sx.def.attach_order.is_none_or(|o| o == 1))
            && !matches!(&x.parent.kind, ParentKind::Group(d) if d.attach.iter().any(|a| a.1 != 1)));
        if !single || pre.locants.len() < 2 {
            continue;
        }
        let ats: Vec<usize> = pre.locants.iter().filter_map(|l| atom_at(f, l).ok()).collect();
        for &a in &ats {
            let x = &f.atoms[a];
            if ats.iter().filter(|&&b| b == a).count() == 2 && matches!(x.elem.as_str(), "S" | "Se" | "Te") && x.mancude && !x.sat && x.lambda.is_none() && x.charge == 0 {
                f.atoms[a].lambda = Some(4);
                f.atoms[a].sat = true;
            }
        }
    }
}

/// 置換基の接頭語を順に付ける。戻り値は接頭語ごとに加えた原子の始まり (perfluoro の範囲に使う)。
pub(super) fn attach_prefixes(f: &mut Frag, s: &SubstAst, ctx: &mut Ctx) -> R<Vec<usize>> {
    let mut pre_start: Vec<usize> = Vec::with_capacity(s.prefixes.len() + 1);
    for (k, pre) in s.prefixes.iter().enumerate() {
        pre_start.push(f.atoms.len());
        if let PrefixBody::Subst(sub_ast) = &pre.body {
            attach_prefix(f, s, k, sub_ast, ctx)?;
        }
    }
    Ok(pre_start)
}

/// `k` 番目の接頭語 (置換基 `sub_ast`) を組み立てて付ける。
fn attach_prefix(f: &mut Frag, s: &SubstAst, k: usize, sub_ast: &SubstAst, ctx: &mut Ctx) -> R<()> {
    let pre = &s.prefixes[k];
    // つなぎの基 (carbonyl, sulfonyl, oxy ...) だけの接頭語は末端にならない
    // (`methoxycarbonylamino` を methoxy + carbonyl + amino と読まない)
    if sub_ast.prefixes.is_empty() && sub_ast.suffixes.is_empty() {
        if let ParentKind::Group(d) = &sub_ast.parent.kind {
            // ほかに読めないときだけ (`1-sulfonylheptane` = heptylidene-λ6-sulfanedione, OPSIN・PubChem と同じ):
            // 末端の sulfonyl, sulfinyl, carbonyl は二重結合 1 本で付く
            // (母体の化合物の上だけ: `bis(carbonylmethyl)` のつなぎの基の中では読まない)
            let ylidene = BARE_LINKER_YLIDENE.with(|c| c.get()) && (matches!(d.names[0], "sulfonyl" | "sulfinyl") || !s.is_substituent() && d.names[0] == "carbonyl");
            if !ylidene && matches!(d.names[0], "carbonyl" | "sulfonyl" | "sulfinyl" | "seleninyl" | "selenonyl" | "tellurinyl" | "telluronyl" | "oxy" | "peroxy" | "carbonothioyl" | "dithio" | "trithio" | "tetrathio" | "azoxy") {
                return Err(BuildError::Semantic(format!("bare linker {} as a terminal prefix", d.names[0])));
            }
        }
    }
    // `1-fluoropropoxycyclohexane` (PubChem): 括弧のない入れ子の接頭語の前のロカントは
    // 内側の接頭語のものかもしれない。その中では末端に付ける規則を使わない
    let outer_omega = ctx.no_omega;
    // 元素記号のロカント (`N-hydroxyethylurea` の N) は内側の鎖のものではない
    let elem_locs = pre.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
    let maybe_inner = !pre.locants.is_empty() && !elem_locs && sub_ast.span.end == pre.span.end;
    // `3-chloropropoxycyclobutane` (PubChem, OPSIN): 位置の区別のない環 (置換基 1 つのシクロアルカン) の
    // ロカントは意味がないので、内側の最初の接頭語のもの (3-chloropropoxy)
    let equivalent_ring = s.prefixes.len() == 1
        && s.suffixes.is_empty()
        && matches!(&s.parent.kind, ParentKind::Cycle(_))
        && s.parent.unsat.is_empty()
        && s.parent.replacements.is_empty();
    if maybe_inner && equivalent_ring && pre.mult == 1 && pre.locants.iter().all(|l| l.text.parse::<u32>().is_ok_and(|k| k >= 2)) {
        let inner_ok = sub_ast.prefixes.first().is_some_and(|ip| ip.locants.is_empty() && ip.mult as usize == pre.locants.len());
        if inner_ok {
            let mut x = sub_ast.clone();
            x.prefixes[0].locants = pre.locants.clone();
            let mark = ctx.mark();
            if let Ok(sub2) = build_subst(&x, ctx) {
                let need: u8 = sub2.attach.iter().map(|t| t.1).sum();
                if let Some(a) = pick_default(f, need) {
                    f.attach_sub(a, &sub2)?;
                    return Ok(());
                }
            }
            ctx.rollback(mark);
        }
    }
    ctx.no_omega = outer_omega || maybe_inner;
    let mut sub = build_subst(sub_ast, ctx);
    ctx.no_omega = outer_omega;
    // ロカントが内側の基にない位置なら内側のものではない: 末端の規則で組み直す
    // (`4-nitroethylbenzene` = 4-(2-nitroethyl)benzene, OPSIN と同じ)
    if maybe_inner && !outer_omega {
        if let Ok(f) = &sub {
            if pre.locants.iter().any(|l| l.text.chars().all(|c| c.is_ascii_digit()) && !f.atoms.iter().any(|a| a.label == l.text)) {
                let mark = ctx.mark();
                match build_subst(sub_ast, ctx) {
                    Ok(g) => sub = Ok(g),
                    Err(_) => {
                        ctx.rollback(mark);
                    }
                }
            }
        }
    }
    let mut sub = sub?;
    if sub.attach.is_empty() {
        return Err(BuildError::Semantic("prefix is not a substituent".into()));
    }
    if BARE_LINKER_YLIDENE.with(|c| c.get())
        && sub_ast.prefixes.is_empty()
        && sub_ast.suffixes.is_empty()
        && matches!(&sub_ast.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "sulfonyl" | "sulfinyl") || !s.is_substituent() && d.names[0] == "carbonyl")
        && sub.attach.iter().all(|x| x.0 == sub.attach[0].0)
    {
        sub.attach = vec![(sub.attach[0].0, 2)];
    }
    let _need: u8 = sub.attach.iter().map(|x| x.1).sum();
    // CAS `Oxamide, ...dithio-`: 位置なしの thio は =O を =S に置き換える
    let bare_thio = matches!(&sub_ast.parent.kind, ParentKind::Group(d) if d.names[0] == "thio") && sub_ast.prefixes.is_empty();
    if pre.locants.is_empty() && bare_thio {
        let oxo: Vec<usize> = (0..f.atoms.len())
            .filter(|&o| {
                f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1 && {
                    let c = f.neighbors(o)[0];
                    f.atoms[c].elem == "C" && f.bond_order(c, o) == 2
                }
            })
            .collect();
        if oxo.len() >= pre.mult as usize {
            for &o in oxo.iter().take(pre.mult as usize) {
                f.atoms[o].elem = "S".into();
            }
            return Ok(());
        }
        // `1-methyl-5-tetrazolylthiomethyl` を methyl に SH を付けて読まない (thio は -S- の連結)
        if s.is_substituent() {
            return Err(BuildError::Semantic("bare thio prefix without an oxo to replace".into()));
        }
    }
    if pre.locants.is_empty() {
        attach_at_default(f, s, k, sub_ast, &sub, ctx)
    } else {
        attach_at_locants(f, s, pre, sub_ast, &sub, ctx)
    }
}

/// ロカントのない接頭語を既定の位置に付ける。
fn attach_at_default(f: &mut Frag, s: &SubstAst, k: usize, sub_ast: &SubstAst, sub: &Frag, ctx: &mut Ctx) -> R<()> {
    let pre = &s.prefixes[k];
    let need: u8 = sub.attach.iter().map(|x| x.1).sum();
    if n_capable(f, need) > 1 {
        ctx.feature(
            FeatureKind::LocantOmitted(pre_text(pre)),
            pre.span.clone(),
            DialectSet::ALL,
            "substituent locant omitted; lowest position used",
        );
    }
    // `chloropropyl`, `hydroxyethyl`, `phenoxyvinyl`, `chloroallyl` (OPSIN/PubChem と同じ):
    // 鎖の基にロカントのない接頭語が 1 種類だけなら、結合点から一番遠い末端に付ける
    // 括弧なしの入れ子でロカントを外へ移した読み (`1-methoxyethoxybenzene`) では使わない:
    // PubChem ではそのロカントは内側の接頭語のもの
    if let Some(t) = omega_site(s, sub_ast, f, need.saturating_mul(pre.mult.min(255) as u8)).filter(|_| !ctx.no_omega) {
        for _ in 0..pre.mult {
            f.attach_sub(t, sub)?;
        }
        return Ok(());
    }
    // 後の接頭語がロカントで指す原子の空きは残す (`2-benzylhydrazinocarbonyl-1-methylpyridinium` の N1)
    let mut named: Vec<usize> = Vec::new();
    for q in &s.prefixes[k + 1..] {
        if matches!(q.body, PrefixBody::Subst(_)) {
            // (`cyclohexyl-2-methylphenyl` (PubChem): 環の炭素も。1 つしか空きのない mancude の炭素だけ)
            named.extend(q.locants.iter().filter_map(|l| atom_at(f, l).ok()).filter(|&a| f.atoms[a].elem != "C" || f.atoms[a].mancude && f.free_valence_strict(a) == 1));
        }
    }
    let alpha_cap = f.find_label("alpha").map(|a| f.free_valence_strict(a));
    for _ in 0..pre.mult {
        let taken: Vec<usize> = named
            .iter()
            .copied()
            .filter(|&a| (f.free_valence_strict(a) as usize) < need as usize + named.iter().filter(|&&b| b == a).count())
            .collect();
        // `phenoxybenzyl alcohol`, `triiodobenzyl alcohol`: ロカントのない接頭語は benzyl の α 炭素から
        // (OPSIN・PubChem と同じ)
        // (`pentafluorobenzyl` のように α に入りきらない倍数は環)
        let benzyl_alpha = matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "benzyl")
            .then(|| f.find_label("alpha"))
            .flatten()
            .filter(|&a| alpha_cap.is_some_and(|c| pre.mult as u8 * need <= c) && f.free_valence_strict(a) >= need && !taken.contains(&a));
        let a = benzyl_alpha
            .or_else(|| alpha_amino_n(f, sub, s))
            .or_else(|| amide_n(f, sub, s))
            .or_else(|| anilino_n(f, sub).filter(|_| pre.mult == 1))
            .or_else(|| ureido_n(f, s, need))
            .or_else(|| pick_default_excluding_impl(f, need, &taken))
            .or_else(|| pick_default(f, need))
            .ok_or_else(|| BuildError::Valence("no position for substituent".into()))?;
        f.attach_sub(a, sub)?;
    }
    Ok(())
}

/// ロカントの書かれた接頭語をその位置に付ける。
fn attach_at_locants(f: &mut Frag, s: &SubstAst, pre: &PrefixAst, sub_ast: &SubstAst, sub: &Frag, ctx: &mut Ctx) -> R<()> {
    let need: u8 = sub.attach.iter().map(|x| x.1).sum();
    // 2 価の基が 2 つの位置を橋かけする: `16,17-[(1-methylethylidene)bis(oxy)]` (ステロイド)
    if pre.mult == 1 && pre.locants.len() == 2 && sub.attach.len() == 2 && sub.attach.iter().all(|x| x.1 == 1) && sub.attach[0].0 != sub.attach[1].0 {
        let (a, b) = (atom_at(f, &pre.locants[0])?, atom_at(f, &pre.locants[1])?);
        if a != b && f.free_valence(a) >= 1 && f.free_valence(b) >= 1 {
            let off = f.absorb(sub);
            f.add_bond(a, sub.attach[0].0 + off, 1);
            f.add_bond(b, sub.attach[1].0 + off, 1);
            return Ok(());
        }
    }
    // CAS の糖 `2',3'-O-(1-methylethylidene)`, `4,6-O-benzylidene`: ylidene 1 つが 2 つの O を橋かけする
    if pre.mult == 1 && pre.locants.len() == 2 && sub.attach.len() == 1 && sub.attach[0].1 == 2 {
        let (a, b) = (atom_at(f, &pre.locants[0])?, atom_at(f, &pre.locants[1])?);
        if a != b && f.free_valence(a) >= 1 && f.free_valence(b) >= 1 {
            let sa = sub.attach[0].0;
            let off = f.absorb(sub);
            f.add_bond(a, sa + off, 1);
            f.add_bond(b, sa + off, 1);
            return Ok(());
        }
    }
    // CAS のヌクレオシド `4'-thio`: 糖の環の O4' を S に置き換える
    if sub.atoms.len() == 1 && sub.atoms[0].elem == "S" && sub.atoms[0].charge == 0 && pre.locants.len() == pre.mult as usize {
        let ring_o: Option<Vec<usize>> = pre
            .locants
            .iter()
            .map(|l| f.find_label(&format!("O{}", l.text)).filter(|&o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 2))
            .collect();
        if let Some(os) = ring_o {
            for o in os {
                f.atoms[o].elem = "S".into();
            }
            return Ok(());
        }
    }
    if pre.locants.len() != pre.mult as usize {
        return Err(BuildError::Locant(format!(
            "{} locants for multiplier {}",
            pre.locants.len(),
            pre.mult
        )));
    }
    // `(2-hexyloxy)`, `2-butylthio` (CAS/PubChem): 1 原子のつなぎの基に位置 2 はないので、
    // ロカントは鎖の結合位置 (hexan-2-yloxy)
    // (括弧なしの入れ子の読み `3-pentoxy` = 3-(pentyloxy) で作った基では使わない: 基の span は接頭語の後から始まる)
    // (`N-[(Z)-2-butylideneamino]`: 前の立体記述子は飛ばす)
    let starts_here = s.span.start == pre.span.start
        || !s.stereo.is_empty() && s.stereo.iter().all(|st| st.span.end <= pre.span.start) && s.prefixes.first().is_some_and(|p0| std::ptr::eq(p0, pre));
    if pre.mult == 1
        && pre.locants.len() == 1
        && starts_here
        && atom_at(f, &pre.locants[0]).is_err()
        && f.atoms.iter().filter(|x| x.scope == 0).count() == 1
    {
        let numeric = pre.locants[0].text.parse::<u32>().is_ok_and(|k| k >= 2);
        let ylidene = sub_ast.suffixes.len() == 1 && sub_ast.suffixes[0].def.names == ["ylidene"];
        // `2-butylideneamino`, `2-bicyclo[2.2.1]heptanylideneamino`: ylidene でも同じ
        // (`2-ethylhexyldichlorosilane`: ethan-2-yl は ethyl と同じなので書かない。鎖の後半の位置も同じ)
        let chain_yl = (matches!(sub_ast.parent.kind, ParentKind::Chain(n) if pre.locants[0].text.parse::<u32>().is_ok_and(|k| k >= 2 && 2 * k <= n + 1))
            || ylidene && numeric && matches!(sub_ast.parent.kind, ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. } | ParentKind::Spiro(_))
            // `2-adamantylidene(methoxy)methyl`: 保持名の飽和の環
            || ylidene && numeric && matches!(&sub_ast.parent.kind, ParentKind::Ring(d) if !d.smiles.bytes().any(|c| c.is_ascii_lowercase() || c == b'=')))
            && sub_ast.prefixes.is_empty()
            && (sub_ast.parent.unsat.is_empty() || ylidene && sub_ast.parent.unsat.iter().all(|u| !u.locants.is_empty()))
            && sub_ast.suffixes.len() == 1
            && matches!(sub_ast.suffixes[0].def.names[0], "yl" | "ylidene")
            && sub_ast.suffixes[0].locants.is_empty();
        if chain_yl {
            let mut x = sub_ast.clone();
            x.suffixes[0].locants = pre.locants.clone();
            let sub2 = build_subst(&x, ctx)?;
            let a = pick_default(f, need).ok_or_else(|| BuildError::Valence("no position for substituent".into()))?;
            f.attach_sub(a, &sub2)?;
            return Ok(());
        }
    }
    // oxido 自身が作る陽イオン (`1,4-dioxido` の 1 位) は「ほかの陽イオンの中心」に数えない
    let cation0: Vec<bool> = f.atoms.iter().map(|x| x.scope == 0 && x.charge > 0).collect();
    for l in &pre.locants {
        let a = atom_at(f, l)?;
        // CAS の `1,1-dioxido` (S, P の上では =O、N の上では N+–O−)
        // ホウ素は =O を取れないので −O− のまま
        if is_oxido(sub_ast) && !matches!(f.atoms[a].elem.as_str(), "C" | "B") && f.atoms[a].charge == 0 {
            attach_oxido(f, s, a, l, &cation0);
            continue;
        }
        let hetero_mancude = f.atoms.iter().any(|x| x.mancude && x.scope == 0 && x.elem != "C");
        if need == 1
            && (hetero_mancude || fusion_label(&f.atoms[a].label))
            && f.free_valence(a) < need
            && f.atoms[a].mancude
            && !f.atoms[a].sat
            && f.atoms[a].lambda.is_none()
        {
            // PubChem は `9,9-diphenylacridine` のように指示水素・hydro を省くことがある
            f.atoms[a].sat = true;
            if f.free_valence(a) < need {
                f.atoms[a].sat = false;
            } else {
                f.implied_h.push(a);
            }
        }
        f.attach_sub(a, sub)?;
    }
    Ok(())
}

/// oxido を原子 `a` (ロカント `l`) に付ける。`cation0` は oxido を付ける前からの陽イオンの中心。
fn attach_oxido(f: &mut Frag, s: &SubstAst, a: usize, l: &Locant, cation0: &[bool]) {
    let el = f.atoms[a].elem.clone();
    let mut ox = BAtom::new("O");
    if el == "N" {
        // `1-oxidopiperidin-4-yl` (NH の H を置き換える) は N を中性のまま
        // `3-methyl-4-oxido-1-oxoquinoxalin-1-ium`: 陽イオンの中心がほかにあれば、環の N は
        // 飽和させて中性の N–O− にする (PubChem の描き方)
        let other_cation = (0..cation0.len()).any(|i| i != a && cation0[i]);
        if f.free_valence_strict(a) < 1 && other_cation && f.atoms[a].mancude && !f.atoms[a].sat {
            f.atoms[a].sat = true;
            if f.free_valence_strict(a) < 1 {
                f.atoms[a].sat = false;
            }
        }
        if f.free_valence_strict(a) < 1 {
            f.atoms[a].charge += 1;
        }
        ox.charge = -1;
        let o = f.add_atom(ox);
        f.add_bond(a, o, 1);
    } else {
        // `2-oxido-2-oxo-1,3,2lambda5-dioxaphosphinane`: 同じ位置に =O (=S) があれば −O−
        let paired = s.prefixes.iter().any(|p2| {
            matches!(&p2.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (matches!(&x.parent.kind, ParentKind::Group(g)
                if matches!(g.names[0], "oxo" | "sulfanylidene" | "thioxo" | "selanylidene" | "selenoxo"))
                || x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "ylidene" && matches!(&x.parent.kind, ParentKind::Ring(d) if d.smiles.len() <= 4)))
                && p2.locants.iter().any(|l2| l2.text == l.text)
        });
        if paired && f.atoms[a].lambda.is_some() {
            ox.charge = -1;
            let o = f.add_atom(ox);
            f.add_bond(a, o, 1);
            return;
        }
        if f.free_valence(a) < 2 {
            f.atoms[a].lambda = Some(f.used_valence(a) + f.atoms[a].radical + 2);
        }
        let o = f.add_atom(ox);
        f.add_bond(a, o, 2);
    }
}

/// `perfluorooctanoic acid`, `perfluoro-tert-butyl`: 炭素の水素を全部ハロゲンに
pub(super) fn apply_perhalo(f: &mut Frag, s: &SubstAst, pre_start: &[usize]) {
    for (k, pre) in s.prefixes.iter().enumerate() {
        if let PrefixBody::Perhalo(x) = pre.body {
            // `1,8-divinylperfluorooctane`: 前に置換基があれば母体の炭素だけ
            // `1,8-divinylperfluorooctane`, `N-ethylperfluorooctanesulfonamido`: 前の置換基の原子は除く
            let before: Vec<std::ops::Range<usize>> = (0..k)
                .filter(|&j| matches!(s.prefixes[j].body, PrefixBody::Subst(_)))
                .map(|j| pre_start[j]..pre_start.get(j + 1).copied().unwrap_or(f.atoms.len()))
                .collect();
            for a in 0..f.atoms.len() {
                if f.atoms[a].elem != "C" || before.iter().any(|r| r.contains(&a)) {
                    continue;
                }
                for _ in 0..f.free_valence_strict(a) {
                    let h = f.add_atom(BAtom::new(x));
                    f.add_bond(a, h, 1);
                }
            }
        }
    }
}

fn is_oxido(s: &SubstAst) -> bool {
    matches!(&s.parent.kind, ParentKind::Group(g) if g.names == ["oxido"]) && s.prefixes.is_empty()
}

fn pre_text(pre: &PrefixAst) -> String {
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
