//! エステルの語の読み直し (CAS の比・位置付きのエステル、酸と基の並び)。

use crate::{ParseResult, parse, structure};
use crate::metal_salt::acidic_sites;

/// CAS `Ethanol, 2,2,2-trichloro-, phosphate (3:1)`, `Phenol, 4-nitro-, carbonate (2:1)`,
/// `Ethanol, 2-chloro-, ethanedioate (2:1)`: アミンを含まないアルコール (フェノール) と多塩基酸の比は、
/// 酸の OH をすべてそのアルコールでエステルにしたもの。アミンを含めば塩 (`Phenol, 4-amino-, sulfate (2:1)`) なので読まない
pub(crate) fn parse_cas_ratio_ester(name: &str) -> Option<ParseResult> {
    use structure::BondOrder;
    let mut body = name.trim_end();
    // 末尾の索引の版 `(8CI,9CI)`
    if let Some(k) = body.rfind(" (") {
        let t = &body[k + 2..];
        if t.ends_with(')') && t[..t.len() - 1].split(',').all(|x| x.len() == 3 && x.ends_with("CI") && x.as_bytes()[0].is_ascii_digit()) {
            body = &body[..k];
        }
    }
    let r = body.strip_suffix(":1)")?;
    let (r, n) = r.rsplit_once(" (")?;
    let n: usize = n.parse().ok().filter(|&n| (2..=4).contains(&n))?;
    let (head, word) = r.rsplit_once(", ")?;
    if !head.contains(", ") || word.contains(' ') {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    let acid = match lw.as_str() {
        "phosphate" => "phosphoric acid".to_string(),
        "phosphite" => "phosphorous acid".to_string(),
        "borate" => "boric acid".to_string(),
        "sulfite" => "sulfurous acid".to_string(),
        "sulfate" => "sulfuric acid".to_string(),
        "carbonate" => "carbonic acid".to_string(),
        w => format!("{}ic acid", w.strip_suffix("ate").filter(|s| s.len() > 2)?),
    };
    let h = parse(head).ok()?;
    let a = parse(&acid).ok()?;
    let ([hc], [ac]) = (&h.structure.components[..], &a.structure.components[..]) else {
        return None;
    };
    if hc.count != 1 || ac.count != 1 || hc.charge() != 0 || hc.atoms.iter().any(|x| x.element == "N" && x.charge == 0) {
        return None;
    }
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 酸の中心 (P, S, C, B) の OH の数が比と同じ (`phosphate (2:1)` は水素エステルなので読まない)
    let center = (0..ac.atoms.len()).find(|&i| matches!(ac.atoms[i].element.as_str(), "P" | "S" | "C" | "B") && nb(ac, i).iter().filter(|&&(o, _)| ac.atoms[o].element == "O").count() >= 2 && lw != "ethanedioate" && !lw.ends_with("dioate") && !["fumarate", "maleate", "succinate", "tartrate", "phthalate", "terephthalate", "malonate", "adipate", "glutarate"].contains(&lw.as_str()));
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nb(c, i).len() == 1;
    let acid_oh: Vec<usize> = match center {
        Some(c) => nb(ac, c).into_iter().map(|x| x.0).filter(|&o| is_oh(ac, o)).collect(),
        // ジカルボン酸: カルボキシ基の OH
        None => (0..ac.atoms.len()).filter(|&o| is_oh(ac, o) && nb(ac, nb(ac, o)[0].0).iter().any(|&(x, ord)| ord == BondOrder::Double && ac.atoms[x].element == "O")).collect(),
    };
    if acid_oh.len() != n {
        return None;
    }
    // アルコールの OH はただ 1 つ (C か Si に付き、カルボキシ基でない)。立体のあるアルコールは扱わない
    let alc_oh: Vec<usize> = (0..hc.atoms.len())
        .filter(|&o| is_oh(hc, o) && matches!(hc.atoms[nb(hc, o)[0].0].element.as_str(), "C" | "Si") && !nb(hc, nb(hc, o)[0].0).iter().any(|&(x, ord)| ord == BondOrder::Double && hc.atoms[x].element == "O"))
        .collect();
    let [ao] = alc_oh[..] else {
        return None;
    };
    if !hc.stereo.is_empty() {
        return None;
    }
    let carb = nb(hc, ao)[0].0;
    // 酸の OH の O をエステルの O にし、アルコールの O を除いた写しを足す
    let mut comp = ac.clone();
    for &o in &acid_oh {
        comp.atoms[o].hydrogens = 0;
        let off = comp.atoms.len();
        let map = |i: usize| if i < ao { off + i } else { off + i - 1 };
        for (i, at) in hc.atoms.iter().enumerate() {
            if i != ao {
                comp.atoms.push(at.clone());
            }
        }
        for b in &hc.bonds {
            if b.a != ao && b.b != ao {
                comp.bonds.push(structure::Bond { a: map(b.a), b: map(b.b), order: b.order });
            }
        }
        comp.bonds.push(structure::Bond { a: o, b: map(carb), order: BondOrder::Single });
    }
    let mut out = h;
    out.structure.components = vec![comp];
    out.name = name.to_string();
    out.warnings.push(format!("CAS ratio ester: {n} esters of the alcohol with {acid}"));
    Some(out)
}

/// CAS `Ergoline-8-methanol, 6-propyl-, methanesulfonate (ester), (8beta)-`,
/// `Ammonium, (2-hydroxyphenoxymethyl)trimethyl-, chloride, dimethylcarbamate (ester)`: 位置のない
/// `X (ester)` は、その語を除いて読んだ化合物のただ 1 つの OH (複数形 `dibenzoate` なら OH の数が同じとき全部) のエステル
pub(crate) fn parse_cas_bare_ester(name: &str) -> Option<ParseResult> {
    let k = name.find("(ester)")?;
    let pre = name[..k].trim_end();
    let ws = pre.rfind(", ")? + 2;
    let word = &pre[ws..];
    let lw = word.to_ascii_lowercase();
    if !lw.ends_with("ate") || lw.contains(' ') || lw.starts_with("hydrogen") || lw.starts_with("mono(") || lw.starts_with("dihydrogen") {
        return None;
    }
    let base = format!("{}{}", &name[..ws - 2], &name[k + "(ester)".len()..]);
    let r0 = parse(&base).ok()?;
    // `dibenzoate` は 2 つの OH、`dimethylcarbamate` は 1 つ (OH の数の合う読み)
    let mut cands: Vec<(usize, String)> = [("tetra", 4), ("tri", 3), ("di", 2)].iter().filter_map(|(m, n)| lw.strip_prefix(m).filter(|r| r.len() > 5).map(|r| (*n, r.to_string()))).collect();
    cands.push((1, lw.clone()));
    cands.into_iter().find_map(|(mult, acyl)| bare_ester_with(name, r0.clone(), mult, &acyl))
}

fn bare_ester_with(name: &str, mut r: ParseResult, mult: usize, acyl: &str) -> Option<ParseResult> {
    let a = parse(acyl).ok()?;
    let [ac] = &a.structure.components[..] else {
        return None;
    };
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let oh_sites = |c: &structure::Component| -> Vec<usize> {
        (0..c.atoms.len())
            .filter(|&i| {
                let n = nbs(c, i);
                c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && n.len() == 1 && c.atoms[n[0]].element == "C"
                    && !c.bonds.iter().any(|b| (b.a == n[0] || b.b == n[0]) && b.order == structure::BondOrder::Double && { let o = if b.a == n[0] { b.b } else { b.a }; c.atoms[o].element == "O" })
            })
            .collect()
    };
    let with_oh: Vec<usize> = (0..r.structure.components.len()).filter(|&i| !oh_sites(&r.structure.components[i]).is_empty()).collect();
    let [ci] = with_oh[..] else {
        return None;
    };
    let mut comp = r.structure.components[ci].clone();
    if oh_sites(&comp).len() != mult || comp.count != 1 {
        return None;
    }
    for _ in 0..mult {
        let site = *oh_sites(&comp).first()?;
        comp = ester_join_at(ac, &comp, "O", Some(site))?;
    }
    r.structure.components[ci] = comp;
    r.name = name.to_string();
    r.warnings.push("CAS '(ester)': esterified the OH of the compound".into());
    Some(r)
}

/// CAS `1,2-Butanediol, 2-butoxy-, 1-acetate`, `1,3-Propanediol, 1,3-dibenzoate`, `Methanediol, 1,1-dinitrate`,
/// `5beta-Bufa-20,22-dienolide, 3beta,5,14-trihydroxy-19-oxo-, 3-acetate`: 前半のアルコールの、ロカントの位置の OH を
/// 後ろの陰イオンの酸でエステルにする。
pub(crate) fn parse_cas_locant_ester(name: &str) -> Option<ParseResult> {
    if let Some(r) = parse_locant_oxoacid_ester(name) {
        return Some(r);
    }
    let k = name.rfind(", ")?;
    let (head, tail) = (&name[..k], &name[k + 2..]);
    let (locs, word) = tail.split_once('-')?;
    let locs: Vec<&str> = locs.split(',').collect();
    if locs.is_empty() || !locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'')) {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    if !lw.ends_with("ate") || lw.contains(' ') {
        return None;
    }
    let (mult, acyl) = [("tetra", 4), ("tri", 3), ("di", 2)].iter().find_map(|(m, n)| lw.strip_prefix(m).filter(|r| r.len() > 3).map(|r| (*n, r.to_string()))).unwrap_or((1, lw.clone()));
    if mult != locs.len() {
        return None;
    }
    let mut r = parse(head).ok()?;
    let a = parse(&acyl).ok()?;
    if r.structure.components.len() != 1 || a.structure.components.len() != 1 {
        return None;
    }
    let ac = a.structure.components[0].clone();
    let mut comp = r.structure.components[0].clone();
    let mut used: Vec<usize> = Vec::new();
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nbs(c, i).len() == 1;
    for l in &locs {
        // ロカントの原子 (母体のもの) の OH。接合名 (`2-Furanmethanol, ..., 2-acetate`) では環の 2 位から
        // いちばん近い OH。単核の母体 (`Silanetriol, 1-phenyl-, 1,1,1-triacetate`) でロカントがなければ中心の OH
        let lent = comp.locants.iter().filter(|x| x.label == *l).min_by_key(|x| x.parent);
        let la = match lent {
            Some(x) => x.atom,
            None => (0..comp.atoms.len()).find(|&i| comp.atoms[i].element != "H" && nbs(&comp, i).iter().filter(|&&o| is_oh(&comp, o)).count() >= locs.len())?,
        };
        // 探すときに通らない母体の他の位置の原子 (`2-Thiazolidinethione, 4-hydroxy-5-(2-hydroxyethyl)-, 5-acetate` は
        // 4 位の OH ではなく 5 位の置換基の OH)
        let parent_atoms: Vec<usize> = lent.map(|x| comp.locants.iter().filter(|y| y.parent == x.parent && y.atom != la && y.label.starts_with(|c: char| c.is_ascii_digit())).map(|y| y.atom).collect()).unwrap_or_default();
        let site = if is_oh(&comp, la) && !used.contains(&la) {
            la
        } else {
            // 幅優先で近い OH
            let mut dist = vec![usize::MAX; comp.atoms.len()];
            let mut q = std::collections::VecDeque::from([la]);
            dist[la] = 0;
            let mut found = None;
            while let Some(i) = q.pop_front() {
                if i != la && is_oh(&comp, i) && !used.contains(&i) {
                    found = Some(i);
                    break;
                }
                // OH は 1 つの C を越えた先まで (アルコールの C は環の外の鎖)
                if dist[i] >= 4 {
                    continue;
                }
                for j in nbs(&comp, i) {
                    if dist[j] == usize::MAX && !parent_atoms.contains(&j) {
                        dist[j] = dist[i] + 1;
                        q.push_back(j);
                    }
                }
            }
            found?
        };
        used.push(site);
        comp = ester_join_at(&ac, &comp, "O", Some(site))?;
    }
    r.structure.components[0] = comp;
    r.name = name.to_string();
    r.warnings.push("CAS locant ester: esterified the OH at the given locants".into());
    Some(r)
}

/// 位置付きのリン酸・硫酸エステル: `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`,
/// `Adenosine, 5'-(trihydrogen diphosphate)`, `D-glucose 6-phosphate`, `..., 1,6-bis(dihydrogen phosphate)`。
/// その位置の OH に酸を付け、後ろの金属塩は酸の OH から H+ を外す
fn parse_locant_oxoacid_ester(name: &str) -> Option<ParseResult> {
    let mut body = name;
    let mut metal: Option<(&str, i8, u32)> = None;
    if let Some(k) = name.rfind(", ") {
        let tail = name[k + 2..].to_ascii_lowercase();
        if let Some(w) = tail.strip_suffix(" salt") {
            let (m, cnt) = [("tri", 3), ("di", 2), ("mono", 1), ("", 1)].iter().find_map(|(p, c)| w.strip_prefix(p).map(|r| (r, *c)))?;
            let el = match m {
                "sodium" => "Na",
                "potassium" => "K",
                "lithium" => "Li",
                _ => return None,
            };
            metal = Some((el, 1, cnt));
            body = &name[..k];
        }
    }
    // 区切り: 最後の `, ` か、括弧の外の最後の空白 (`Adenosine 5'-(tetrahydrogen triphosphate)`)
    let outer_space = || {
        let mut d = 0i32;
        let mut last = None;
        for (i, c) in body.char_indices() {
            match c {
                '(' | '[' => d += 1,
                ')' | ']' => d -= 1,
                ' ' if d == 0 => last = Some(i),
                _ => {}
            }
        }
        last
    };
    let k = body.rfind(", ").map(|k| (k, 2)).or_else(|| outer_space().map(|k| (k, 1)))?;
    let (head, tail) = (&body[..k.0], &body[k.0 + k.1..]);
    let (locs, word) = tail.split_once('-')?;
    let locs: Vec<&str> = locs.split(',').collect();
    if !locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'')) {
        return None;
    }
    let lw = word.to_ascii_lowercase();
    let lw = lw.trim_start_matches('(').trim_end_matches(')');
    let (mult, acid_word) = match lw.strip_prefix("bis(") {
        Some(r) => (2, r.trim_end_matches(')')),
        None => (1, lw),
    };
    let (acid, het) = match acid_word {
        "dihydrogen phosphate" | "phosphate" => ("phosphoric acid", "P"),
        "trihydrogen diphosphate" | "diphosphate" | "pyrophosphate" => ("phosphono dihydrogen phosphate", "P"),
        "tetrahydrogen triphosphate" | "triphosphate" => ("[hydroxy(phosphonooxy)phosphoryl] dihydrogen phosphate", "P"),
        "hydrogen sulfate" | "sulfate" => ("sulfuric acid", "S"),
        _ => return None,
    };
    if mult != locs.len() {
        return None;
    }
    let mut r = parse(head).ok()?;
    let a = parse(acid).ok()?;
    if r.structure.components.len() != 1 || a.structure.components.len() != 1 {
        return None;
    }
    let ac = a.structure.components[0].clone();
    let mut comp = r.structure.components[0].clone();
    let nbs = |c: &structure::Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    let is_oh = |c: &structure::Component, i: usize| c.atoms[i].element == "O" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nbs(c, i).len() == 1;
    for l in &locs {
        // ロカントの C の OH か、`O6` のラベルの O
        let la = comp.locants.iter().filter(|x| x.label == *l).min_by_key(|x| x.parent)?.atom;
        let site = if is_oh(&comp, la) {
            la
        } else {
            let ol = format!("O{l}");
            match comp.locants.iter().find(|x| x.label == ol).map(|x| x.atom).filter(|&o| is_oh(&comp, o)) {
                Some(o) => o,
                None => nbs(&comp, la).into_iter().find(|&o| is_oh(&comp, o))?,
            }
        };
        comp = ester_join_at(&ac, &comp, het, Some(site))?;
    }
    if let Some((el, q, cnt)) = metal {
        let sites = acidic_sites(&comp);
        if sites.len() < cnt as usize {
            return None;
        }
        for &s in &sites[..cnt as usize] {
            comp.atoms[s].hydrogens -= 1;
            comp.atoms[s].charge -= 1;
        }
        r.structure.components = vec![
            comp,
            structure::Component {
                atoms: vec![structure::Atom { element: el.to_string(), isotope: None, charge: q, hydrogens: 0, radical: 0, lambda: None }],
                count: cnt,
                ..Default::default()
            },
        ];
    } else {
        r.structure.components[0] = comp;
    }
    r.name = name.to_string();
    r.warnings.push("locant oxoacid ester: esterified the OH at the given locants".into());
    Some(r)
}

/// CAS `Phosphorothioic acid, O,O-diethyl ester, O-ester with 3-hydroxycumarin`, `Carbonic acid, methyl ester,
/// ester with 4'-hydroxyacetanilide`, `..., S-ester with 2-mercaptoacetamide`: 前半の酸 (の残りの酸の OH) と後半の
/// 化合物のただ 1 つの OH (S-ester なら SH) でエステルを作る。酸の側の O (S) を外し、後半の O (S) に付ける。
pub(crate) fn parse_ester_with(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    let (k, kw, het) = [(", o-ester with ", "O"), (", s-ester with ", "S"), (", ester with ", "O")]
        .iter()
        .filter_map(|(w, h)| lc.rfind(w).map(|k| (k, w.len(), *h)))
        .max_by_key(|x| x.0)?;
    let (acid_name, x_name) = (&name[..k], &name[k + kw..]);
    if x_name.contains(", ") {
        return None;
    }
    let a = parse(acid_name).ok()?;
    let x = parse(x_name).ok()?;
    if a.structure.components.len() != 1 || x.structure.components.len() != 1 {
        return None;
    }
    // `Glutaric acid, 3-mercapto-, diethyl ester, S-ester with O,O-diethyl phosphorothioate`: 後半が酸
    let (comp, a, x) = match ester_join(&a.structure.components[0], &x.structure.components[0], het) {
        Some(c) => (c, a, x),
        None => (ester_join(&x.structure.components[0], &a.structure.components[0], het)?, x, a),
    };
    let mut r = x;
    r.name = name.to_string();
    r.structure.components = vec![comp];
    r.warnings.extend(a.warnings);
    r.warnings.push(format!("joined '{acid_name}' as an {het}-ester of '{x_name}'"));
    Some(r)
}

/// 酸 `ac` の OH (O-, S-ester なら SH) と `xc` のただ 1 つの OH (SH) でエステルにする。
fn ester_join(ac: &structure::Component, xc: &structure::Component, het: &str) -> Option<structure::Component> {
    ester_join_at(ac, xc, het, None)
}

/// `ester_join` で、後半の OH (SH) を `site` に決めたもの。
fn ester_join_at(ac: &structure::Component, xc: &structure::Component, het: &str, site: Option<usize>) -> Option<structure::Component> {
    use structure::{Bond, BondOrder, StereoDescriptor};
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 酸の OH / O- (S-ester なら SH / S- も): 中心原子 (C, P, S) に単結合で、中心は =O か =S を持つ
    let find_site = |el: &str| (0..ac.atoms.len()).find(|&i| {
        let at = &ac.atoms[i];
        let el_ok = at.element == el;
        let n = nb(ac, i);
        el_ok && (at.hydrogens == 1 && at.charge == 0 || at.hydrogens == 0 && at.charge == -1) && n.len() == 1 && n[0].1 == BondOrder::Single && {
            let c = n[0].0;
            matches!(ac.atoms[c].element.as_str(), "C" | "P" | "S" | "N") && nb(ac, c).iter().any(|&(o, ord)| ord == BondOrder::Double && matches!(ac.atoms[o].element.as_str(), "O" | "S"))
        }
    });
    // S-ester: 酸の SH (S-) を外す。チオ酸 (`phosphorothioic acid`) で単結合の S がなければ =S を =O にして OH を外す
    // (CAS: 成分の S が酸の S の代わり。`P(=O)(OEt)2-S-R`)
    let mut ac = ac.clone();
    let acid_site = if het == "S" {
        match find_site("S") {
            Some(i) => i,
            None => {
                let i = find_site("O")?;
                let c = nb(&ac, i)[0].0;
                let dbl = nb(&ac, c).into_iter().find(|&(o, ord)| ord == BondOrder::Double && ac.atoms[o].element == "S").map(|x| x.0)?;
                ac.atoms[dbl].element = "O".into();
                i
            }
        }
    } else {
        find_site("O")?
    };
    let ac = &ac;
    let center = nb(ac, acid_site)[0].0;
    // 後半のただ 1 つの OH (SH): 炭素に付いたもの
    let sites: Vec<usize> = (0..xc.atoms.len())
        .filter(|&i| xc.atoms[i].element == het && xc.atoms[i].hydrogens == 1 && xc.atoms[i].charge == 0 && {
            let n = nb(xc, i);
            n.len() == 1 && xc.atoms[n[0].0].element == "C" && !nb(xc, n[0].0).iter().any(|&(o, ord)| ord == BondOrder::Double && xc.atoms[o].element == "O")
        })
        .collect();
    let xs = match site {
        Some(x) => x,
        None if sites.len() == 1 => sites[0],
        None => return None,
    };
    // 成分を合わせる: 後半の原子のあとに酸の原子 (acid_site は除く)
    let mut comp = xc.clone();
    comp.atoms[xs].hydrogens = 0;
    let off = comp.atoms.len();
    let map = |i: usize| -> usize { if i < acid_site { off + i } else { off + i - 1 } };
    for (i, at) in ac.atoms.iter().enumerate() {
        if i != acid_site {
            comp.atoms.push(at.clone());
        }
    }
    for b in &ac.bonds {
        if b.a == acid_site || b.b == acid_site {
            continue;
        }
        comp.bonds.push(Bond { a: map(b.a), b: map(b.b), order: b.order });
    }
    comp.bonds.push(Bond { a: xs, b: map(center), order: BondOrder::Single });
    for st in &ac.stereo {
        let refs = |i: usize| i == acid_site;
        let s2 = match st {
            StereoDescriptor::Tetrahedral { atom, cip, mode } if !refs(*atom) => StereoDescriptor::Tetrahedral { atom: map(*atom), cip: *cip, mode: *mode },
            StereoDescriptor::DoubleBond { a, b, cip, cis_trans } if !refs(*a) && !refs(*b) => StereoDescriptor::DoubleBond { a: map(*a), b: map(*b), cip: *cip, cis_trans: cis_trans.clone() },
            StereoDescriptor::RingRelative { a, b, cis } if !refs(*a) && !refs(*b) => StereoDescriptor::RingRelative { a: map(*a), b: map(*b), cis: *cis },
            StereoDescriptor::Unresolved { .. } => st.clone(),
            _ => return None,
        };
        comp.stereo.push(s2);
    }
    Some(comp)
}
