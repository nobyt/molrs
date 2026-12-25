//! 母体の骨格: 鎖・環・縮合環・環集合・乗法命名・接合命名。


use crate::ast::*;
use crate::dialect::{Dialect, DialectSet, FeatureKind};
use crate::lexicon::AcidForm;
use crate::structure::StereoDescriptor;
use super::{fusion, BuildError, Ctx, IN_MULT_UNIT, R};
use super::frag::{self, BAtom, Frag};
use super::locate::{atom_at, default_order, label_key, n_capable};
use super::subst::{build_subst, build_subst_plain};
use super::suffix::apply_unsat;

pub(super) fn template(smiles: &str) -> R<Frag> {
    Frag::from_template(smiles, None)
}

pub(super) fn chain(n: u32) -> Frag {
    let mut f = Frag { next_scope: 1, ..Default::default() };
    for i in 0..n {
        let mut a = BAtom::new("C");
        a.label = (i + 1).to_string();
        f.add_atom(a);
        if i > 0 {
            f.add_bond(i as usize - 1, i as usize, 1);
        }
    }
    f
}

fn ring_of(n: u32) -> Frag {
    let mut f = chain(n);
    f.add_bond(n as usize - 1, 0, 1);
    f
}

/// bicyclo[a.b.c]: 1 → 主橋 a → 橋頭 a+2 → 橋 b → 1、橋 c は 1 と a+2 の間。
fn bicyclo(a: u32, b: u32, c: u32) -> Frag {
    let n = a + b + c + 2;
    let mut f = Frag { next_scope: 1, ..Default::default() };
    for i in 0..n {
        let mut at = BAtom::new("C");
        at.label = (i + 1).to_string();
        f.add_atom(at);
    }
    let idx = |l: u32| (l - 1) as usize;
    // 1 - 2 - ... - (a+1) - (a+2)
    for l in 1..=a + 1 {
        f.add_bond(idx(l), idx(l + 1), 1);
    }
    // (a+2) - (a+3) - ... - (a+b+2) - 1
    let mut prev = a + 2;
    for l in a + 3..=a + b + 2 {
        f.add_bond(idx(prev), idx(l), 1);
        prev = l;
    }
    f.add_bond(idx(prev), idx(1), 1);
    // 1 - (a+b+3) - ... - (a+b+c+2) - (a+2)
    let mut prev = 1;
    for l in a + b + 3..=n {
        f.add_bond(idx(prev), idx(l), 1);
        prev = l;
    }
    f.add_bond(idx(prev), idx(a + 2), 1);
    f
}

/// von Baeyer 多環。主環と主橋は bicyclo と同じ番号、副橋の原子はその続きの番号を、
/// 独立橋 (橋頭が主環と主橋の上) を先に、番号の大きい橋頭をもつ橋から順に (P-23.2.5.1.3)、
/// 番号の大きい橋頭に近い端から付ける。
fn polycyclo(main: [u32; 3], sec: &[[u32; 3]]) -> R<Frag> {
    let mut f = bicyclo(main[0], main[1], main[2]);
    let base = main.iter().sum::<u32>() + 2;
    let mut next = base + 1;
    let mut order: Vec<[u32; 3]> = sec.to_vec();
    order.sort_by_key(|&[_, x, y]| {
        let (lo, hi) = (x.min(y), x.max(y));
        (hi > base, std::cmp::Reverse(hi), std::cmp::Reverse(lo))
    });
    for [len, x, y] in order {
        let ax = f.find_label(&x.to_string()).ok_or_else(|| BuildError::Locant(format!("no bridgehead {x}")))?;
        let ay = f.find_label(&y.to_string()).ok_or_else(|| BuildError::Locant(format!("no bridgehead {y}")))?;
        let (lo, hi) = if x < y { (ax, ay) } else { (ay, ax) };
        let mut prev = hi;
        for _ in 0..len {
            let mut at = BAtom::new("C");
            at.label = next.to_string();
            next += 1;
            let i = f.add_atom(at);
            f.add_bond(prev, i, 1);
            prev = i;
        }
        if f.bond_index(prev, lo).is_some() {
            return Err(BuildError::Semantic("duplicate bridge".into()));
        }
        f.add_bond(prev, lo, 1);
    }
    Ok(f)
}

/// spiro[a.b]: 小さい環 1..a, スピロ原子 a+1, 大きい環 a+2..a+b+1。
fn spiro(a: u32, b: u32) -> Frag {
    let n = a + b + 1;
    let mut f = chain(n);
    // chain は 1-2-...-n。小さい環は (a+1) - 1 を閉じる。
    let idx = |l: u32| (l - 1) as usize;
    f.add_bond(idx(a + 1), idx(1), 1);
    // 大きい環: (a+1)-(a+2)-...-n-(a+1)。chain の (a+1)-(a+2) はそのまま使う
    f.add_bond(idx(n), idx(a + 1), 1);
    f
}

pub(super) fn build_parent(p: &ParentAst, s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    let mut f = match &p.kind {
        ParentKind::Chain(n) => chain(*n),
        ParentKind::Cycle(n) => ring_of(*n),
        ParentKind::Bicyclo([a, b, c]) => {
            if !(a >= b && b >= c) {
                return Err(BuildError::Semantic("bicyclo bridges must be in descending order".into()));
            }
            bicyclo(*a, *b, *c)
        }
        ParentKind::Spiro([a, b]) => spiro(*a, *b),
        ParentKind::PolySpiro { items, k } => {
            let (bonds, n) = crate::parser::lexer::polyspiro_bonds(items, *k).ok_or_else(|| BuildError::Semantic("bad polyspiro descriptor".into()))?;
            let mut f = Frag { next_scope: 1, ..Default::default() };
            for i in 0..n {
                let mut at = BAtom::new("C");
                at.label = (i + 1).to_string();
                f.add_atom(at);
            }
            for (a, b) in bonds {
                f.add_bond((a - 1) as usize, (b - 1) as usize, 1);
            }
            f
        }
        ParentKind::Assembly { comp, links } => {
            let c = build_subst_plain(comp, ctx)?;
            let mut f = c.clone();
            let mut map = f.merge_flat(&c, "'", None);
            for (i, (l1, l2)) in links.iter().enumerate() {
                // 3 つ目からの成分 (`1,1':4',1''-terphenyl`) は ' を 1 つずつ増やして足す
                if i > 0 {
                    let primes = "'".repeat(i + 1);
                    map = f.merge_flat(&c, &primes, None);
                    let t = l2.text.strip_suffix(primes.as_str()).filter(|t| !t.ends_with('\'')).ok_or_else(|| BuildError::Locant(format!("assembly locant {}", l2.text)))?;
                    let a = atom_at(&f, l1)?;
                    let b0 = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                    f.add_bond(a, map[b0], 1);
                    continue;
                }
                let a = atom_at(&f, l1)?;
                // `[3,3-bipyridin]`: 2 つ目のロカントの ' の書き落とし (1 組だけのとき)
                let t = match l2.text.strip_suffix('\'') {
                    Some(t) => t,
                    None if links.len() == 1 && !l2.text.contains('\'') => {
                        ctx.warnings.push(format!("assembly locant {} read as {}'", l2.text, l2.text));
                        l2.text.as_str()
                    }
                    None => return Err(BuildError::Locant(format!("assembly locant {}", l2.text))),
                };
                let b0 = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                f.add_bond(a, map[b0], 1);
            }
            f
        }
        ParentKind::SpiroRings { comps, links } => {
            let mut f = build_subst_plain(&comps[0], ctx)?;
            let mut prime = String::new();
            for (k, comp) in comps[1..].iter().enumerate() {
                prime.push('\'');
                let c = build_subst_plain(comp, ctx)?;
                let (l1, l2) = &links[k];
                let a = atom_at(&f, l1)?;
                let t = l2.text.strip_suffix(prime.as_str()).ok_or_else(|| BuildError::Locant(format!("spiro locant {}", l2.text)))?;
                let b = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                f.atoms[a].sat = true;
                f.atoms[a].hcand = false;
                f.merge_flat(&c, &prime, Some((a, b)));
                f.atoms[a].alias = l2.text.clone();
            }
            f
        }
        ParentKind::Polycyclo { main, sec } => polycyclo(*main, sec)?,
        ParentKind::Conjunctive { ring, chain, at, mult } => build_conjunctive(s, ring, chain, at, *mult, ctx)?,
        ParentKind::Multiplied { linker, unit, count, unit_locants } => build_multiplied(linker, unit, *count, unit_locants, ctx)?,
        ParentKind::LinkerChain(parts) => build_linker_chain(parts, ctx)?,
        ParentKind::Hw { size, saturated } => {
            let mut f = ring_of(*size);
            if !saturated {
                for a in &mut f.atoms {
                    a.mancude = true;
                }
                for b in &mut f.bonds {
                    b.mancude = true;
                }
            }
            f
        }
        ParentKind::Ring(def) => {
            if !def.allow_suffix && !s.suffixes.is_empty() {
                return Err(BuildError::Semantic(format!("{} takes no suffix", def.name)));
            }
            // f 元素などは単独の元素としてだけ (`tris(methylcyclopentadienyl)gadolinium` は共有結合でなくイオン)
            // (`oxotechnetium(3+)` は電荷まで書いてあるので読む)
            // (`trichlorolanthanum` のハロゲンや `dioxouranium(2+)` の酸素は共有結合と読む)
            let halide = |p: &PrefixAst| {
                matches!(p.body, PrefixBody::Isotope(_)) || p.locants.is_empty()
                    && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.is_empty()
                        && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "fluoro" | "chloro" | "bromo" | "iodo" | "oxo" | "oxido" | "hydroxy")))
            };
            if !s.prefixes.is_empty() && s.charge.is_none() && crate::lexicon::rings::F_BLOCK.contains(&def.name) && !s.prefixes.iter().all(halide) {
                return Err(BuildError::Semantic(format!("{} takes no substituents", def.name)));
            }
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            // `ent-pimarane` (normalize で `entpimar...`): 母体の空間配置を鏡像にする。α/β は鏡像の骨格の面で読む
            if s.parent.spelling == Some("ent") {
                for d in f.stereo.iter_mut() {
                    if let StereoDescriptor::Spatial { cw, .. } = d {
                        *cw = !*cw;
                    }
                }
            }
            if crate::lexicon::rings::BARE.contains(&def.name)
                || crate::lexicon::rings::F_BLOCK.contains(&def.name)
                || crate::lexicon::rings::LONE.contains(&def.name) {
                f.atoms[0].bare = true;
            }
            if let Some(c) = s.charge {
                f.atoms[0].charge = c;
                f.atoms[0].bare = true;
            }
            // 元素名の母体 `indium` と違って、水素化物の名前なら水素が付く
            if matches!(def.name, "indigane" | "thallane") {
                f.atoms[0].lambda = Some(3);
            }
            // phosphinic acid など: P(=O)(OH) の P は 5 価
            if (def.name.ends_with("inic acid") || def.name.ends_with("inate") || def.name == "hypophosphorous acid") && matches!(f.atoms[0].elem.as_str(), "P" | "As") {
                f.atoms[0].lambda = Some(5);
            }
            if let Some(h) = def.default_h {
                if let Some(a) = f.find_label(h) {
                    f.atoms[a].hpref = 0;
                    f.atoms[a].hcand = true;
                }
            }
            // `porphyrin` だけなら 21H,23H (完全に共役した形も Kekulé できるので、指示水素を明示的に置く)
            if matches!(def.name, "porphyrin" | "porphine") && !s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro | PrefixBody::IndicatedH)) {
                for l in ["21", "23"] {
                    if let Some(a) = f.find_label(l) {
                        f.atoms[a].sat = true;
                    }
                }
            }
            f
        }
        ParentKind::Group(def) => {
            let mut f = Frag::from_template(def.smiles, def.labels)?;
            f.attach = def.attach.to_vec();
            // thionyl (S=O, 2 結合点) などは結合点の分も含めた原子価を選ぶ
            for i in 0..f.atoms.len() {
                let used = f.used_valence(i);
                let vals = frag::valences(&f.atoms[i].elem, f.atoms[i].charge);
                if let (Some(&lo), Some(&v)) = (vals.first(), vals.iter().find(|&&v| v >= used)) {
                    if v > lo || used > lo {
                        f.atoms[i].lambda = Some(v);
                    }
                }
            }
            // `diphenylphosphinoyl` = -P(=O)Ph2: 1 価の基でも P は 5 価
            if def.names[0].starts_with("phosphino") && def.names[0] != "phosphino" {
                f.atoms[0].lambda = Some(5);
            }
            // PubChem `diethoxyphosphoryl` = -P(=O)(OEt)2: 置換基の接頭語が余った結合点を埋め、
            // 結合点は 1 つだけ残る (`phosphoryl` 単独は 3 価の連結のまま)
            let total: u8 = f.attach.iter().map(|a| a.1).sum();
            let one_atom = f.attach.iter().all(|a| a.0 == f.attach.first().map_or(0, |b| b.0) && a.1 == 1);
            let filled: u32 =
                s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_)) && p.locants.is_empty()).map(|p| p.mult).sum();
            if total > 1 && one_atom && filled > 0 && filled < total as u32 && s.prefixes.iter().all(|p| p.locants.is_empty()) {
                f.attach.truncate(total as usize - filled as usize);
            }
            // `N-hydroxy-C-methylcarbonimidoyl`: 結合点の原子のロカント (C) に付く接頭語も結合点を埋める
            if total > 1 && one_atom {
                let at_label = f.attach.first().map(|a| f.atoms[a.0].label.clone()).unwrap_or_default();
                let on_at: u32 = s
                    .prefixes
                    .iter()
                    .filter(|p| matches!(p.body, PrefixBody::Subst(_)) && !at_label.is_empty() && !p.locants.is_empty() && p.locants.iter().all(|l| l.text == at_label))
                    .map(|p| p.mult)
                    .sum();
                if on_at > 0 && on_at < total as u32 {
                    f.attach.truncate(total as usize - on_at as usize);
                }
            }
            f
        }
        ParentKind::Acid(def, form) => {
            if !s.suffixes.is_empty() {
                return Err(BuildError::Semantic("acid name takes no suffix".into()));
            }
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            // アミノ酸のアミド `N-phenylalaninamide`: N はアミドの N、α のアミノ基は N2
            if matches!(form, AcidForm::Amide | AcidForm::Hydrazide) {
                if let Some(i) = f.find_label("N") {
                    // β-アラニンのアミドの 3 位のアミノ基は N3
                    let host = f.neighbors(i).into_iter().map(|b| f.atoms[b].label.clone()).find(|l| l.parse::<u32>().is_ok());
                    f.atoms[i].label = format!("N{}", host.unwrap_or_else(|| "2".into()));
                }
            }
            let mut n_amide = 0;
            for &c in def.acid_atoms {
                let groups: &[(&str, u8)] = match form {
                    AcidForm::Acid => &[("O", 2), ("O", 1)],
                    AcidForm::Anion => &[("O", 2), ("[O-]", 1)],
                    AcidForm::Acyl => &[("O", 2)],
                    AcidForm::Amide => &[("O", 2), ("N", 1)],
                    AcidForm::Nitrile => &[("N", 3)],
                    AcidForm::Aldehyde => &[("O", 2)],
                    AcidForm::Hydrazide => &[("O", 2), ("N", 1)],
                };
                let mut last = 0;
                for (smi, ord) in groups {
                    let g = template(smi)?;
                    let off = f.absorb(&g);
                    f.add_bond(c, off, *ord);
                    last = off;
                }
                if *form == AcidForm::Amide {
                    f.atoms[last].label = format!("N{}", "'".repeat(n_amide));
                    f.atoms[last].scope = 0;
                    n_amide += 1;
                }
                if *form == AcidForm::Hydrazide {
                    f.atoms[last].label = "N".into();
                    f.atoms[last].scope = 0;
                    let mut n2 = BAtom::new("N");
                    n2.label = "N'".into();
                    let i2 = f.add_atom(n2);
                    f.add_bond(last, i2, 1);
                }
                if *form == AcidForm::Acyl {
                    f.attach.push((c, 1));
                }
            }
            f
        }
        ParentKind::Fused { prefixes, base } => {
            let mut f = build_fused(prefixes, base)?;
            steroid_numbering(&mut f, prefixes, base);
            f
        }
        ParentKind::BenzoHw { size } => benzo_hw(*size, &p.replacements)?,
        ParentKind::Amine => {
            let mut f = Frag::atom("N");
            f.atoms[0].label = "N".into();
            ctx.feature(FeatureKind::AmineParent, p.span.clone(), crate::dialect::sets::TRADITIONAL, "amine as parent hydride");
            f
        }
    };
    // 骨格原子の置き換え
    let mut replaced = false;
    let reps: &[Replacement] = if matches!(p.kind, ParentKind::BenzoHw { .. }) { &[] } else { &p.replacements };
    // ロカントを省いた HW 名 (PubChem/CAS の題名 `dithiane`, `thiazolidine`): 5 員環の
    // oxa/thia + aza は 1,3 (oxazole の慣例)、ほかは書かれた順に最小のロカント
    let mut implied: Vec<Vec<String>> = Vec::new();
    if let ParentKind::Hw { size, .. } = p.kind {
        if !reps.is_empty() && reps.iter().all(|r| r.locants.is_empty()) && (reps.len() > 1 || reps[0].mult > 1) {
            let azole = size == 5 && reps.len() == 2 && reps.iter().all(|r| r.mult == 1) && reps[1].element == "N" && reps[0].element != "N";
            // `dioxolane`, `oxathiolane` = 1,3、`dioxane`, `dithiane` = 1,4 (カルコゲン 2 つを隣り合わせない)
            let chalc = |e: &str| matches!(e, "O" | "S" | "Se");
            let n_het: u32 = reps.iter().map(|r| r.mult).sum();
            // 置換基や接尾語のロカントがその位置に来るなら (`dithiolan-3-yl`, `dithiane-4,5-diol`) 1,2
            let second = if size == 5 { "3" } else { "4" };
            let used = s.prefixes.iter().flat_map(|p| p.locants.iter()).chain(s.suffixes.iter().flat_map(|x| x.locants.iter())).chain(s.parent.unsat.iter().flat_map(|u| u.locants.iter()));
            let hit = used.map(|l| l.text.split('(').next().unwrap_or("").to_string()).any(|t| t == second);
            // S を含むもの (`dithiolane`, `oxathiane`, `dithiine`) は OPSIN も PubChem も 1,2 と読む
            let pair = n_het == 2 && reps.iter().all(|r| chalc(r.element)) && (size == 5 || size == 6) && !hit && reps.iter().all(|r| r.element == "O");
            let mut next = 1u32;
            for r in reps {
                let mut v = Vec::new();
                for _ in 0..r.mult {
                    if azole && next == 2 {
                        next = 3;
                    }
                    if pair && next == 2 {
                        next = if size == 5 { 3 } else { 4 };
                    }
                    v.push(next.to_string());
                    next += 1;
                }
                implied.push(v);
            }
            ctx.feature(FeatureKind::LocantOmitted("heteroatom".into()), p.span.clone(), DialectSet::of(&[Dialect::PubChem, Dialect::Cas]), "heteroatom locants omitted");
        }
    }
    for (ri, r) in reps.iter().enumerate() {
        let locs: Vec<(String, Option<u8>)> = if r.locants.is_empty() {
            if let Some(v) = implied.get(ri) {
                v.iter().map(|l| (l.clone(), None)).collect()
            } else if r.mult == 1 && p.replacements.len() == 1 && p.replacements[0].locants.is_empty() {
                vec![("1".into(), None)]
            } else {
                return Err(BuildError::Locant("skeletal replacement needs locants".into()));
            }
        } else {
            r.locants.iter().map(|l| (l.text.clone(), l.lambda)).collect()
        };
        if locs.len() != r.mult as usize {
            return Err(BuildError::Locant("replacement locant count".into()));
        }
        for (l, lam) in locs {
            let a = f.find_label(&l).ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
            if f.atoms[a].elem != "C" {
                return Err(BuildError::Locant(format!("position {l} replaced twice")));
            }
            set_elem(&mut f.atoms[a], r.element);
            f.atoms[a].lambda = lam;
            replaced = true;
        }
    }
    if replaced || matches!(p.kind, ParentKind::Hw { .. }) {
        f.mark_hcands();
        // `2-azafluorene` = 2-aza-9H-fluorene: 保持名の指示水素の既定は置き換えの後も
        if let ParentKind::Ring(def) = &p.kind {
            if let Some(a) = def.default_h.and_then(|h| f.find_label(h)).filter(|&a| f.atoms[a].elem == "C") {
                f.atoms[a].hpref = 0;
                f.atoms[a].hcand = true;
            }
        }
    }
    if let ParentKind::Hw { .. } = p.kind {
        if p.replacements.is_empty() {
            return Err(BuildError::Semantic("HW name without heteroatom".into()));
        }
    }
    Ok(f)
}

fn mancude_all(f: &mut Frag) {
    for a in &mut f.atoms {
        a.mancude = true;
    }
    for b in &mut f.bonds {
        b.mancude = true;
    }
}

/// 骨格原子を置き換える (`azonia` は "N+" で陽イオン)。
fn set_elem(a: &mut BAtom, el: &str) {
    if let Some(e) = el.strip_suffix('+') {
        a.elem = e.to_string();
        a.charge = 1;
    } else if let Some(e) = el.strip_suffix('-') {
        a.elem = e.to_string();
        a.charge = -1;
    } else {
        a.elem = el.to_string();
    }
}

fn apply_reps(f: &mut Frag, reps: &[Replacement]) -> R<()> {
    let mut next_default = 1u32;
    for r in reps {
        let locs: Vec<(String, Option<u8>)> = if r.locants.is_empty() {
            (0..r.mult)
                .map(|_| {
                    let l = next_default.to_string();
                    next_default += 1;
                    (l, None)
                })
                .collect()
        } else {
            r.locants.iter().map(|l| (l.text.clone(), l.lambda)).collect()
        };
        for (l, lam) in locs {
            let a = f.find_label(&l).ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
            set_elem(&mut f.atoms[a], r.element);
            f.atoms[a].lambda = lam;
        }
    }
    Ok(())
}

/// 縮合成分の断片 (成分自身のロカント付き)。
fn comp_frag(c: &FusionComp) -> R<Frag> {
    let mut f = match c {
        FusionComp::Ring(def, reps) => {
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            apply_reps(&mut f, reps)?;
            f
        }
        FusionComp::Hw { size, reps } => {
            let mut f = ring_of(*size);
            mancude_all(&mut f);
            apply_reps(&mut f, reps)?;
            f
        }
        FusionComp::Carbo(n) => {
            let mut f = ring_of(*n);
            mancude_all(&mut f);
            f
        }
        FusionComp::BenzoHw { size, reps } => benzo_hw(*size, reps)?,
    };
    f.mark_hcands();
    Ok(f)
}

fn relabel_fused(f: &mut Frag) -> R<()> {
    let labels = fusion::number_fused(f)?;
    for (i, l) in labels.into_iter().enumerate() {
        f.atoms[i].label = l;
        f.atoms[i].scope = 0;
        f.atoms[i].hpref = 9;
    }
    f.mark_hcands();
    Ok(())
}

/// benzo + 単環ヘテロ環: ヘテロ原子を置いた後の番号付けで、名前のロカントに
/// ヘテロ原子が来るような番号付けを選ぶ。
fn benzo_hw(size: u32, reps: &[Replacement]) -> R<Frag> {
    let mut f = ring_of(size);
    mancude_all(&mut f);
    let mut benz = ring_of(6);
    mancude_all(&mut benz);
    let a1 = f.find_label("1").unwrap();
    let a2 = f.find_label("2").unwrap();
    fusion::fuse_into(&mut f, &benz, &[a1, a2], &[0, 1])?;
    let want: Vec<(String, &str)> = reps
        .iter()
        .flat_map(|r| r.locants.iter().map(move |l| (l.text.clone(), r.element)))
        .collect();
    let lambdas: Vec<(String, u8)> =
        reps.iter().flat_map(|r| r.locants.iter().filter_map(|l| Some((l.text.clone(), l.lambda?)))).collect();
    for cand in fusion::numberings(&f, true)? {
        let mut g = f.clone();
        for (i, l) in cand.iter().enumerate() {
            g.atoms[i].label = l.clone();
        }
        let mut ok = true;
        for (l, el) in &want {
            // ヘテロ原子は benzo 側でなく単環ヘテロ環側 (原子 0..size) に来る
            match g.find_label(l) {
                Some(a) if g.atoms[a].elem == "C" && a < size as usize => set_elem(&mut g.atoms[a], el),
                _ => ok = false,
            }
        }
        if !ok {
            continue;
        }
        let fin = fusion::number_fused(&g)?;
        let consistent = want.iter().all(|(l, el)| {
            (0..g.atoms.len()).any(|i| fin[i] == *l && g.atoms[i].elem == *el)
        });
        if consistent {
            for (i, l) in fin.into_iter().enumerate() {
                g.atoms[i].label = l;
                g.atoms[i].scope = 0;
            }
            for (l, n) in &lambdas {
                if let Some(a) = g.find_label(l) {
                    g.atoms[a].lambda = Some(*n);
                }
            }
            g.mark_hcands();
            return Ok(g);
        }
    }
    Err(BuildError::Locant("heteroatom locants inconsistent with fusion numbering".into()))
}

/// `cyclopenta[a]phenanthrene` は縮合命名の規則でなく、ステロイドの番号 (1-17) を使う
/// (FR-5.8 の例外, P-25.3.3)。縮合の番号 (3a, 11a, ...) から付け替える。
fn steroid_numbering(f: &mut Frag, prefixes: &[FusionPrefix], base: &FusionComp) {
    let is = prefixes.len() == 1
        && prefixes[0].mult == 1
        && matches!(prefixes[0].comp, FusionComp::Carbo(5))
        && prefixes[0].links.iter().all(|l| l.letters == ['a'])
        && matches!(base, FusionComp::Ring(def, reps) if def.name == "phenanthrene" && reps.is_empty());
    if !is || f.atoms.len() != 17 {
        return;
    }
    const MAP: [(&str, &str); 17] = [
        ("3a", "14"), ("11a", "13"), ("11", "12"), ("10", "11"), ("9b", "9"), ("9a", "10"), ("9", "1"), ("8", "2"), ("7", "3"),
        ("6", "4"), ("5a", "5"), ("5", "6"), ("4", "7"), ("3b", "8"), ("1", "17"), ("2", "16"), ("3", "15"),
    ];
    let idx: Option<Vec<usize>> = MAP.iter().map(|(from, _)| f.find_label(from)).collect();
    if let Some(idx) = idx {
        for (i, (_, to)) in idx.into_iter().zip(MAP) {
            f.atoms[i].label = to.to_string();
        }
    }
}

/// 縮合命名の母体を組み立て、縮合系の番号を付け直す。
fn build_fused(prefixes: &[FusionPrefix], base: &FusionComp) -> R<Frag> {
    // PubChem の `benzo[b][1,4]benzodiazepine` (6-7-6) は FR-5 と違う番号付け (5,6 が 2 原子の橋、11 が 1 原子の橋)
    let pubchem_676 = matches!(base, FusionComp::BenzoHw { .. })
        && prefixes.iter().any(|p| matches!(&p.comp, FusionComp::Ring(d, _) if d.name == "benzene"));
    let mut f = comp_frag(base)?;
    let pb = fusion::peripheral_bonds(&f);
    // 名前で後ろの成分から (基本成分に近い順に) つなぐ。高次の成分は、すぐ後ろの成分の
    // ロカント (その成分自身の番号) に付く
    let mut next_labels: Option<std::collections::HashMap<String, usize>> = None;
    for pre in prefixes.iter().rev() {
        let mut my_labels: std::collections::HashMap<String, usize> = Default::default();
        for link in &pre.links {
            let att = comp_frag(&pre.comp)?;
            // 基本成分の側: 文字の並びの結合をつないだ原子列 (高次なら次の成分のロカント)
            let mut base_atoms: Vec<usize> = Vec::new();
            if !link.parent_locants.is_empty() {
                let labels = next_labels.as_ref().ok_or_else(|| BuildError::Locant("higher-order fusion without a parent component".into()))?;
                for l in &link.parent_locants {
                    base_atoms.push(*labels.get(l).ok_or_else(|| BuildError::Locant(format!("no fusion position {l}")))?);
                }
                for w in base_atoms.windows(2) {
                    if f.bond_index(w[0], w[1]).is_none() {
                        return Err(BuildError::Locant("fusion locants not bonded".into()));
                    }
                }
            }
            for &l in &link.letters {
                let k = if l == '*' {
                    pb.iter().position(|&(x, y)| f.atoms[x].elem == "C" && f.atoms[y].elem == "C").unwrap_or(0)
                } else {
                    (l as u8 - b'a') as usize
                };
                let &(x, y) = pb.get(k).ok_or_else(|| BuildError::Locant(format!("no peripheral bond {l}")))?;
                if base_atoms.is_empty() {
                    base_atoms.push(x);
                } else if *base_atoms.last().unwrap() != x {
                    return Err(BuildError::Locant("fusion letters not contiguous".into()));
                }
                base_atoms.push(y);
            }
            // `benzo[4,5]`: 付加成分の側は 1,2,...
            let att_atoms: Vec<usize> = if link.locants.is_empty() {
                (1..=base_atoms.len())
                    .map(|i| att.find_label(&i.to_string()))
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| BuildError::Locant("fusion prefix locants".into()))?
            } else {
                link.locants
                    .iter()
                    .map(|l| att.find_label(l))
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| BuildError::Locant("fusion prefix locants".into()))?
            };
            if att_atoms.len() != base_atoms.len() {
                return Err(BuildError::Locant("fusion locant count".into()));
            }
            // 付加成分のロカントは隣り合っていなければならない
            for w in att_atoms.windows(2) {
                if att.bond_index(w[0], w[1]).is_none() {
                    return Err(BuildError::Locant("fusion locants not bonded".into()));
                }
            }
            // `imidazo[1,2-f][1,2,4]triazine`: 向きが逆に書かれていて元素が合わないときは逆向きに (OPSIN と同じ寛容さ)
            let same_el = |aa: &[usize]| base_atoms.iter().zip(aa).all(|(&b, &a)| f.atoms[b].elem == att.atoms[a].elem);
            let att_atoms = if !same_el(&att_atoms) && same_el(&att_atoms.iter().rev().copied().collect::<Vec<_>>()) {
                att_atoms.into_iter().rev().collect()
            } else {
                att_atoms
            };
            let map = fusion::fuse_into(&mut f, &att, &base_atoms, &att_atoms)?;
            if my_labels.is_empty() {
                for (i, a) in att.atoms.iter().enumerate() {
                    if !a.label.is_empty() {
                        my_labels.insert(a.label.clone(), map[i]);
                    }
                }
            }
        }
        next_labels = Some(my_labels);
    }
    fusion::ANY_ROW.with(|c| c.set(matches!(base, FusionComp::BenzoHw { size, .. } if *size >= 8)));
    let r = relabel_fused(&mut f);
    fusion::ANY_ROW.with(|c| c.set(false));
    r?;
    if pubchem_676 {
        pubchem_676_numbering(&mut f);
    }
    Ok(f)
}

/// 6-7-6 の三環 (dibenzo[b,e]/[b,f] の 7 員環) を PubChem の番号に付け替える: 周囲を
/// 1-4, 4a, 5, 6, 6a, 7-10, 10a, 11, 11a とし、11 を 1 原子の橋に置く。向きはヘテロ原子の
/// ロカントが低い方 (同じなら O > S > N の順位)。
fn pubchem_676_numbering(f: &mut Frag) {
    const Y: [&str; 15] = ["1", "2", "3", "4", "4a", "5", "6", "6a", "7", "8", "9", "10", "10a", "11", "11a"];
    let mut cyc: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && !f.atoms[i].label.is_empty()).collect();
    if cyc.len() != 15 {
        return;
    }
    cyc.sort_by_key(|&i| label_key(&f.atoms[i].label));
    let fusion = |i: usize| f.atoms[i].label.ends_with(|c: char| c.is_ascii_lowercase());
    if cyc.iter().filter(|&&i| fusion(i)).count() != 4 {
        return;
    }
    // 周囲の並びが閉じた輪であること
    for k in 0..15 {
        if f.bond_index(cyc[k], cyc[(k + 1) % 15]).is_none() {
            return;
        }
    }
    // 1 原子の橋: 両隣が縮合原子の非縮合原子
    let singles: Vec<usize> = (0..15).filter(|&k| !fusion(cyc[k]) && fusion(cyc[(k + 14) % 15]) && fusion(cyc[(k + 1) % 15])).collect();
    if singles.len() != 1 {
        return;
    }
    let kr = singles[0] as i32;
    type Key = (Vec<(u32, String)>, Vec<(u8, (u32, String))>);
    let mut best: Option<(Key, Vec<String>)> = None;
    for d in [1i32, -1] {
        let labels: Vec<String> = (0..15i32).map(|k| Y[((13 + d * (k - kr)).rem_euclid(15)) as usize].to_string()).collect();
        // 縮合原子が文字付きの位置に来ること
        if (0..15).any(|k| fusion(cyc[k]) != labels[k].ends_with('a')) {
            continue;
        }
        let mut het: Vec<(u32, String)> = (0..15).filter(|&k| f.atoms[cyc[k]].elem != "C").map(|k| label_key(&labels[k])).collect();
        het.sort();
        let mut by_el: Vec<(u8, (u32, String))> =
            (0..15).filter(|&k| f.atoms[cyc[k]].elem != "C").map(|k| (fusion::hetero_rank(&f.atoms[cyc[k]].elem), label_key(&labels[k]))).collect();
        by_el.sort();
        let key = (het, by_el);
        if best.as_ref().is_none_or(|b| key < b.0) {
            best = Some((key, labels));
        }
    }
    if let Some((_, labels)) = best {
        for (k, l) in labels.into_iter().enumerate() {
            f.atoms[cyc[k]].label = l;
        }
    }
}

/// CAS の接合命名: 鎖 (接尾語つき) を作り、末端の炭素を環に付ける。
/// 鎖の炭素は α, β, ... (接尾語の炭素 `-oic acid`, `-nitrile` の C は数えない)。
pub(super) fn build_conjunctive(s: &SubstAst, ring: &ParentAst, chain: &ParentAst, at: &[Locant], mult: u32, ctx: &mut Ctx) -> R<Frag> {
    let at: Vec<Locant> = if at.is_empty() { s.front_locants.clone().unwrap_or_default() } else { at.to_vec() };
    if !at.is_empty() && at.len() != mult as usize || !at.is_empty() && s.front_locants.is_some() && s.front_locants.as_ref().is_some_and(|v| v.len() != mult as usize) {
        return Err(BuildError::Locant("conjunctive name takes one ring locant per chain".into()));
    }
    let bare = |parent: &ParentAst, suffixes: Vec<SuffixAst>| SubstAst {
        stereo: vec![],
        prefixes: vec![],
        front_locants: None,
        parent: parent.clone(),
        suffixes,
        ..s.clone()
    };
    let fc = build_subst_plain(&bare(chain, s.suffixes.clone()), ctx)?;
    let ring_s = bare(ring, vec![]);
    let mut f = build_parent(ring, &ring_s, ctx)?;
    for u in &ring.unsat {
        apply_unsat(&mut f, u, &[], ctx)?;
    }
    let mut carbons: Vec<(u32, usize)> = (0..fc.atoms.len())
        .filter(|&i| fc.atoms[i].scope == 0 && fc.atoms[i].elem == "C")
        .filter_map(|i| fc.atoms[i].label.parse::<u32>().ok().map(|n| (n, i)))
        .collect();
    carbons.sort();
    let &(_, last) = carbons.last().ok_or_else(|| BuildError::Semantic("conjunctive chain has no carbon".into()))?;
    let c1 = carbons[0].1;
    let acid_c = fc.bonds.iter().any(|b| (b.a == c1 || b.b == c1) && b.order >= 2 && fc.atoms[if b.a == c1 { b.b } else { b.a }].elem != "C");
    let mut fc = fc;
    for (k, &(_, i)) in carbons.iter().enumerate() {
        let g = if acid_c { k.checked_sub(1) } else { Some(k) };
        fc.atoms[i].label = g.and_then(|g| crate::parser::lexer::GREEK_LOCANTS.get(g)).map_or(String::new(), |x| x.to_string());
    }
    if carbons.len() == 1 && acid_c {
        return Err(BuildError::Semantic("conjunctive chain needs a carbon to join".into()));
    }
    // CAS `1-aziridineethanethiol`: 単一のヘテロ原子の HW 環の前の 1 は置き換えの位置ではなく鎖の結合位置
    let hw_one = at.is_empty()
        && mult == 1
        && matches!(ring.kind, ParentKind::Hw { .. })
        && matches!(ring.replacements.as_slice(), [r] if r.mult == 1 && r.locants.len() == 1 && r.locants[0].text == "1");
    let hetero_one = if hw_one { (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem != "C" && f.atoms[i].label == "1" && f.free_valence(i) >= 1) } else { None };
    let ras: Vec<usize> = if let Some(h) = hetero_one {
        vec![h]
    } else if at.is_empty() {
        // (`Piperazineethanol, 4-phenyl-` (PubChem) = 1-piperazineethanol: 飽和の環では N も)
        let saturated = !f.atoms.iter().any(|a| a.mancude);
        let mut free: Vec<usize> = (0..f.atoms.len())
            .filter(|&i| (f.atoms[i].elem == "C" || saturated && f.atoms[i].elem == "N" && f.atoms[i].charge == 0) && f.atoms[i].scope == 0 && f.free_valence(i) >= 1)
            .collect();
        free.sort_by_key(|&i| f.atoms[i].label.parse::<u32>().unwrap_or(u32::MAX));
        if free.len() < mult as usize {
            return Err(BuildError::Valence("no position for conjunctive chain".into()));
        }
        free[..mult as usize].to_vec()
    } else {
        at.iter().map(|l| atom_at(&f, l)).collect::<R<_>>()?
    };
    for (k, &ra) in ras.iter().enumerate() {
        if f.free_valence(ra) < 1 {
            return Err(BuildError::Valence(format!("no free valence on {} for conjunctive chain", f.atoms[ra].label)));
        }
        let map = f.merge_flat(&fc, &"'".repeat(k), None);
        f.add_bond(ra, map[last], 1);
        f.attach.extend(fc.attach.iter().map(|&(a, o)| (map[a], o)));
    }
    ctx.feature(FeatureKind::Conjunctive, s.parent.span.clone(), DialectSet::of(&[Dialect::Cas, Dialect::Iupac1979, Dialect::Iupac1993]), "conjunctive nomenclature (CAS; not used for 2013 PINs)");
    Ok(f)
}

/// 乗法の置換基 (`oxybis(methylene)`) の結合点のうち、中心の基に結合した原子のものは
/// その結合で 1 本使われている。合計が `count` になるときだけ減らす。
pub(super) fn reduce_linked_attach(lk: &mut Frag, count: u32) {
    let total: u32 = lk.attach.iter().map(|x| x.1 as u32).sum();
    if lk.attach.len() > 1 && total > count {
        let linked: Vec<bool> = lk.attach.iter().map(|x| lk.neighbors(x.0).iter().any(|&nb| lk.atoms[nb].scope != lk.atoms[x.0].scope)).collect();
        let reduced: Vec<(usize, u8)> = lk.attach.iter().zip(&linked).filter_map(|(&(a, o), &l)| if l { (o > 1).then_some((a, o - 1)) } else { Some((a, o)) }).collect();
        if reduced.iter().map(|x| x.1 as u32).sum::<u32>() == count {
            lk.attach = reduced;
        }
    }
}

/// 二価の基を順につないだ連結基 (`oxymethylene` = -O-CH2-)。結合点は最初の基の端と最後の基の端。
fn build_linker_chain(parts: &[SubstAst], ctx: &mut Ctx) -> R<Frag> {
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut ends: Option<(usize, usize)> = None;
    for part in parts {
        let mut lk = build_subst(part, ctx)?;
        let mut pts: Vec<usize> = lk.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect();
        // oxy, thio: 1 価の単原子の基は空いた原子価も端にする
        if pts.len() == 1 {
            let a = pts[0];
            if lk.free_valence(a) >= 1 {
                pts.push(a);
            }
        }
        if pts.len() != 2 {
            return Err(BuildError::Semantic(format!("linker chain piece has {} ends", pts.len())));
        }
        lk.attach.clear();
        let m = f.merge_flat(&lk, "", None);
        let (a, b) = (m[pts[0]], m[pts[1]]);
        ends = Some(match ends {
            None => (a, b),
            Some((first, prev)) => {
                if f.free_valence(a) < 1 || f.free_valence(prev) < 1 {
                    return Err(BuildError::Valence("no free valence in linker chain".into()));
                }
                f.add_bond(prev, a, 1);
                (first, b)
            }
        });
    }
    let (first, last) = ends.ok_or_else(|| BuildError::Semantic("empty linker chain".into()))?;
    f.attach = vec![(first, 1), (last, 1)];
    Ok(f)
}

/// 乗法命名: 単位を count 個 (2 つ目から ' を付けて) 並べ、連結基の結合点でつなぐ。
fn build_multiplied(linker: &SubstAst, unit: &SubstAst, count: u32, unit_locants: &[Locant], ctx: &mut Ctx) -> R<Frag> {
    let mut lk = build_subst(linker, ctx)?;
    // `[oxybis(methylene)]`, `[oxybis(ethane-2,1-diyl)]`: 中心の基 (oxy) に結合した原子の結合点は
    // その結合で 1 本使われている
    // `(1,2-diphenylethane-1,2-diylidene)bis(...)`: 結合点ごとに単位 1 つなら二重結合のまま
    // (置換基の付いた原子でも結合点を減らさない)
    // (`oxybis(methylene)` の methylene は単結合 2 本。接尾語の ylidene だけ)
    let ylidene = lk.attach.len() == count as usize
        && lk.attach.iter().any(|x| x.1 > 1)
        && linker.suffixes.iter().any(|x| x.def.names.iter().any(|n| n.ends_with("ylidene")));
    if !ylidene {
        reduce_linked_attach(&mut lk, count);
    }
    // 結合点: methylene (=, 1 原子に 2) も -CH2- の単結合 2 本として使う。oxy などの 1 価の
    // 単原子の基は、空いた原子価の分も結合点にする
    let orders: Vec<u8> = if ylidene { lk.attach.iter().map(|x| x.1).collect() } else { vec![] };
    let mut pts: Vec<usize> = if ylidene {
        lk.attach.iter().map(|x| x.0).collect()
    } else {
        lk.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect()
    };
    let hetero_linker = matches!(&linker.parent.kind, ParentKind::Group(g)
        if ["oxy", "peroxy", "thio", "sulfonyl", "sulfinyl", "seleninyl", "selenonyl", "tellurinyl", "telluronyl", "carbonyl", "carbonothioyl", "selanyl", "sulfanyl", "seleno", "telluro"].contains(&g.names[0]));
    if hetero_linker && pts.len() < count as usize && pts.iter().all(|&a| a == pts[0]) {
        let a = pts.first().copied().unwrap_or(0);
        let extra = lk.free_valence(a) as usize;
        pts.extend(std::iter::repeat_n(a, extra.min(count as usize - pts.len())));
    }
    if pts.len() != count as usize {
        return Err(BuildError::Semantic(format!("linker has {} attachment points for {count} units", pts.len())));
    }
    let prev = IN_MULT_UNIT.with(|c| c.replace(true));
    let u = build_subst(unit, ctx);
    IN_MULT_UNIT.with(|c| c.set(prev));
    let mut u = u?;
    // `propane-1,3-diylbis(methylimino)`: 置換された imino (=N-CH3 の二重の結合点) は、
    // 中心への単結合と外への単結合の 2 つの結合点
    if unit_locants.is_empty() && !unit.prefixes.is_empty() && matches!(u.attach.as_slice(), [(_, 2)]) && matches!(&unit.parent.kind, ParentKind::Group(g) if g.names[0] == "imino") {
        let a = u.attach[0].0;
        u.attach = vec![(a, 1), (a, 1)];
    }
    // 二価の単位 `oxybis(4,1-phenylene)`: 中心には最初の結合点 (4) で付き、残りが外への結合点
    let first_attach = (unit_locants.is_empty() && u.attach.len() >= 2 && u.attach.iter().all(|x| x.1 == 1)).then(|| u.attach.remove(0).0);
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut maps = Vec::new();
    // 単位のロカントにプライムがあれば (urea の N と N')、写しは N'' と N''' と続ける
    // (元素のロカント N, N' だけ。環集合の 1' などは数えない)
    let primes = u.atoms.iter().filter(|a| a.scope == 0 && a.label.starts_with(|c: char| c.is_ascii_uppercase())).map(|a| a.label.chars().rev().take_while(|&c| c == '\'').count()).max().unwrap_or(0) + 1;
    // (環の数字のロカントは 4, 4' のまま)
    for i in 0..count as usize {
        let m = f.merge_flat(&u, &"'".repeat(i), None);
        for &a in &m {
            if f.atoms[a].scope == 0 && f.atoms[a].label.starts_with(|c: char| c.is_ascii_uppercase()) {
                f.atoms[a].label.push_str(&"'".repeat(i * (primes - 1)));
            }
        }
        maps.push(m);
    }
    for (i, m) in maps.iter().enumerate() {
        f.attach.extend(u.attach.iter().map(|&(a, o)| (m[a], o)));
        let _ = i;
    }
    let mut pos = Vec::new();
    if unit_locants.is_empty() {
        let pu = first_attach
            .or_else(|| default_order(&u).into_iter().find(|&a| u.free_valence(a) >= 1))
            .ok_or_else(|| BuildError::Valence("no position on multiplied unit".into()))?;
        if n_capable(&u, 1) > 1 {
            ctx.feature(FeatureKind::LocantOmitted("multiplicative".into()), unit.span.clone(), DialectSet::ALL, "multiplicative locants omitted");
        }
        pos.extend(maps.iter().map(|m| m[pu]));
    } else {
        // `1,3-(...)bis(thiourea)`: プライムのないロカントが写しの数だけあれば、k 番目は k 番目の写しのもの
        let unprimed = unit_locants.len() == maps.len() && unit_locants.iter().all(|l| !l.text.contains('\''));
        // `1,1'-(ethane-1,2-diyl)bis(1,1-dichloro-1-methylsilane)`: 単核の母体 (silane) の 1, 1' は各写しのその原子
        let mono: Vec<usize> = (0..u.atoms.len()).filter(|&a| u.atoms[a].scope == 0 && u.atoms[a].label.is_empty()).collect();
        let mono_one = mono.len() == 1 && u.atoms.iter().filter(|a| a.scope == 0).count() == 1 && unit_locants.len() == maps.len();
        let mono_hit = mono_one && unit_locants.iter().enumerate().all(|(k, l)| l.text == format!("1{}", "'".repeat(k)));
        if mono_hit {
            pos.extend(maps.iter().map(|m| m[mono[0]]));
        }
        for (k, l) in unit_locants.iter().enumerate().filter(|_| !mono_hit) {
            match atom_at(&u, l) {
                Ok(a) if unprimed && k > 0 && maps[0].get(a).is_some_and(|&a0| atom_at(&f, l).ok() == Some(a0)) => pos.push(maps[k][a]),
                _ => pos.push(atom_at(&f, l)?),
            }
        }
        // `N,N'-(cyclohexane-1,3-diyl)diguanidine`, `N,N'-(1,4-phenylene)diurea`: 写しの N' (= 1 つ目の写しの N')
        // に読むと 1 つ目の写しに両方付いて 2 つ目が離れる。写しごとに 1 つなら k 番目は k 番目の写しの (プライムを除いた) 位置
        let covered = |pos: &[usize]| maps.iter().all(|m| pos.iter().any(|p| m.contains(p)));
        if !mono_hit && unit_locants.len() == maps.len() && !covered(&pos) {
            let alt: Option<Vec<usize>> = unit_locants
                .iter()
                .enumerate()
                .map(|(k, l)| {
                    let base = Locant { text: l.text.trim_end_matches('\'').to_string(), ..l.clone() };
                    atom_at(&u, &base).ok().map(|a| maps[k][a])
                })
                .collect();
            if let Some(alt) = alt {
                pos = alt;
            }
        }
    }
    let off = f.absorb(&lk);
    for (k, (&at, &la)) in pos.iter().zip(&pts).enumerate() {
        let o = orders.get(k).copied().unwrap_or(1);
        if f.free_valence(at) < o {
            return Err(BuildError::Valence(format!("no free valence on {} for linker", f.atoms[at].label)));
        }
        f.add_bond(at, la + off, o);
    }
    Ok(f)
}
