//! 名前全体を一度に読めないときの読み直し (CAS のエステル・内部塩・環状ペプチド・語の切り直しなど)。
//! どれも名前を書き換えて `parse` を呼び直すか、組んだ構造を少し直す。

use super::*;

/// 3 文字略号の環状ペプチド `cyclo[Ala-Gly-D-Phe-Pro]` と、ジスルフィドの印 `H-Cys(1)-Tyr-...-Cys(1)-NH2`:
/// 直鎖のペプチド (`H-...-OH`, 印を外したもの) を組み、N 末端の N と C 末端のカルボキシ C を結ぶ (OH を外す)、
/// または 2 つの SH を結ぶ。印の組は 1 つだけ (どの残基かを並びから決めない)。
pub(crate) fn parse_cyclic_peptide(name: &str) -> Option<ParseResult> {
    use structure::{Bond, BondOrder};
    let (cyclo, body) = match name.strip_prefix("cyclo[").and_then(|r| r.strip_suffix(']')) {
        Some(b) => (true, b.to_string()),
        None => (false, name.to_string()),
    };
    // ジスルフィドの組: (1) は遊離の SH、(2) は S-tert-ブチル、(3) は S-アセトアミドメチルを印にして組み、後で外す
    let ss = body.matches("Cys(1)").count() + body.matches("Pen(1)").count();
    let ss2 = body.matches("Cys(2)").count();
    let ss3 = body.matches("Cys(3)").count();
    if !cyclo && ss == 0 {
        return None;
    }
    let pairs_ok = [ss, ss2, ss3].iter().all(|&k| k == 0 || k == 2) && (ss2 == 0 || ss == 2) && (ss3 == 0 || ss2 == 2);
    if !pairs_ok || body.contains("(4)") || body.matches("(1)").count() != ss || body.matches("(2)").count() != ss2 || body.matches("(3)").count() != ss3 {
        return None;
    }
    if body.contains(['[', ' ']) || ss2 > 0 && body.contains("(tBu)") || ss3 > 0 && body.contains("(Acm)") {
        return None;
    }
    let body = body.replace("Cys(1)", "Cys").replace("Pen(1)", "Pen").replace("Cys(2)", "Cys(tBu)").replace("Cys(3)", "Cys(Acm)");
    let linear = if cyclo { format!("H-{body}-OH") } else { body };
    let mut r = parse(&linear).ok()?;
    let ci = (0..r.structure.components.len()).max_by_key(|&i| r.structure.components[i].atoms.len())?;
    let c = &mut r.structure.components[ci];
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    let is_carbonyl = |c: &structure::Component, i: usize| {
        c.atoms[i].element == "C" && nb(c, i).iter().any(|&(j, o)| o == BondOrder::Double && c.atoms[j].element == "O")
    };
    let amide_n = |c: &structure::Component, i: usize| c.atoms[i].element == "N" && nb(c, i).iter().any(|&(j, _)| is_carbonyl(c, j));
    let mut del: std::collections::HashSet<usize> = Default::default();
    if ss == 2 {
        let sh: Vec<usize> = (0..c.atoms.len()).filter(|&i| c.atoms[i].element == "S" && c.atoms[i].hydrogens == 1 && c.atoms[i].charge == 0 && nb(c, i).len() == 1).collect();
        if sh.len() != 2 {
            return None;
        }
        c.atoms[sh[0]].hydrogens -= 1;
        c.atoms[sh[1]].hydrogens -= 1;
        c.bonds.push(Bond { a: sh[0], b: sh[1], order: BondOrder::Single });
    }
    let methyl = |c: &structure::Component, i: usize| c.atoms[i].element == "C" && c.atoms[i].hydrogens == 3 && nb(c, i).len() == 1;
    // 印の基 (S に付いた側の原子の組) を探す
    let marker = |c: &structure::Component, s_at: usize, kind: u8| -> Option<Vec<usize>> {
        if c.atoms[s_at].element != "S" || c.atoms[s_at].hydrogens != 0 || nb(c, s_at).len() != 2 {
            return None;
        }
        for (x, _) in nb(c, s_at) {
            let xn: Vec<usize> = nb(c, x).into_iter().map(|p| p.0).filter(|&y| y != s_at).collect();
            if kind == 2 && c.atoms[x].element == "C" && c.atoms[x].hydrogens == 0 && xn.len() == 3 && xn.iter().all(|&y| methyl(c, y)) {
                let mut g = vec![x];
                g.extend(xn);
                return Some(g);
            }
            if kind == 3 && c.atoms[x].element == "C" && c.atoms[x].hydrogens == 2 && xn.len() == 1 && c.atoms[xn[0]].element == "N" && c.atoms[xn[0]].hydrogens == 1 {
                let nn = xn[0];
                let cc: Vec<usize> = nb(c, nn).into_iter().map(|p| p.0).filter(|&y| y != x).collect();
                if cc.len() != 1 || !is_carbonyl(c, cc[0]) {
                    continue;
                }
                let rest: Vec<usize> = nb(c, cc[0]).into_iter().map(|p| p.0).filter(|&y| y != nn).collect();
                let o = rest.iter().copied().find(|&y| c.atoms[y].element == "O");
                let me = rest.iter().copied().find(|&y| methyl(c, y));
                if let (Some(o), Some(me), 2) = (o, me, rest.len()) {
                    return Some(vec![x, nn, cc[0], o, me]);
                }
            }
        }
        None
    };
    for (kind, k) in [(2u8, ss2), (3u8, ss3)] {
        if k == 0 {
            continue;
        }
        let found: Vec<(usize, Vec<usize>)> = (0..c.atoms.len()).filter_map(|i| marker(c, i, kind).map(|g| (i, g))).collect();
        if found.len() != 2 {
            return None;
        }
        for (_, g) in &found {
            del.extend(g.iter().copied());
        }
        c.bonds.push(Bond { a: found[0].0, b: found[1].0, order: BondOrder::Single });
    }
    if cyclo {
        // N 末端: アミドでない NH で、隣の炭素が C(=O)N に付く
        let nt: Vec<usize> = (0..c.atoms.len())
            .filter(|&i| {
                c.atoms[i].element == "N" && c.atoms[i].hydrogens >= 1 && c.atoms[i].charge == 0 && !amide_n(c, i)
                    && nb(c, i).iter().all(|&(_, o)| o == BondOrder::Single)
                    && nb(c, i).iter().any(|&(a, _)| nb(c, a).iter().any(|&(k, _)| k != i && is_carbonyl(c, k) && nb(c, k).iter().any(|&(m, _)| amide_n(c, m))))
            })
            .collect();
        // C 末端: C(=O)OH で、隣の炭素がアミドの N に付く
        let ct: Vec<(usize, usize)> = (0..c.atoms.len())
            .filter_map(|i| {
                if !is_carbonyl(c, i) {
                    return None;
                }
                let oh = nb(c, i).into_iter().find(|&(j, o)| o == BondOrder::Single && c.atoms[j].element == "O" && c.atoms[j].hydrogens == 1 && nb(c, j).len() == 1)?.0;
                let ca = nb(c, i).into_iter().find(|&(j, _)| c.atoms[j].element == "C")?.0;
                nb(c, ca).iter().any(|&(m, _)| amide_n(c, m)).then_some((i, oh))
            })
            .collect();
        if nt.len() != 1 || ct.len() != 1 {
            return None;
        }
        let (cc, oh) = ct[0];
        let n = nt[0];
        c.atoms[n].hydrogens -= 1;
        c.bonds.push(Bond { a: cc, b: n, order: BondOrder::Single });
        del.insert(oh);
    }
    remove_atoms(c, &del);
    r.name = name.to_string();
    Some(r)
}

/// 成分から原子の組を外し、結合・ロカント・立体記述子の番号を詰める
pub(crate) fn remove_atoms(c: &mut structure::Component, del: &std::collections::HashSet<usize>) {
    use structure::StereoDescriptor as D;
    if del.is_empty() {
        return;
    }
    let mut map = vec![usize::MAX; c.atoms.len()];
    let mut k = 0;
    for (i, m) in map.iter_mut().enumerate() {
        if !del.contains(&i) {
            *m = k;
            k += 1;
        }
    }
    let atoms = std::mem::take(&mut c.atoms);
    c.atoms = atoms.into_iter().enumerate().filter(|(i, _)| !del.contains(i)).map(|(_, a)| a).collect();
    c.bonds.retain(|b| !del.contains(&b.a) && !del.contains(&b.b));
    for b in &mut c.bonds {
        b.a = map[b.a];
        b.b = map[b.b];
    }
    c.locants.retain(|l| !del.contains(&l.atom));
    for l in &mut c.locants {
        l.atom = map[l.atom];
    }
    c.stereo.retain(|d| match d {
        D::Tetrahedral { atom, .. } | D::Spatial { atom, .. } => !del.contains(atom),
        D::DoubleBond { a, b, .. } | D::RingRelative { a, b, .. } => !del.contains(a) && !del.contains(b),
        D::Unresolved { .. } => true,
    });
    for d in &mut c.stereo {
        match d {
            D::Tetrahedral { atom, .. } => *atom = map[*atom],
            D::DoubleBond { a, b, .. } | D::RingRelative { a, b, .. } => {
                *a = map[*a];
                *b = map[*b];
            }
            D::Spatial { atom, nbrs, .. } => {
                *atom = map[*atom];
                for x in nbrs.iter_mut() {
                    *x = x.and_then(|y| (map[y] != usize::MAX).then_some(map[y]));
                }
            }
            D::Unresolved { .. } => {}
        }
    }
}

/// CAS の `1-Propanaminium, N,N,N-trimethyl-3-sulfo-, inner salt`, `..., hydroxide, inner salt`,
/// `3,5,9-Trioxa-4-phosphapentacosan-1-aminium, ..., inner salt, 4-oxide`: 双性イオン。
/// `inner salt` を除いて読み、陽電荷 1 つごとに酸の OH (C/S/P の =O の隣) の H を 1 つ外す。
pub(crate) fn parse_inner_salt(name: &str) -> Option<ParseResult> {
    use structure::BondOrder;
    let lo = name.to_ascii_lowercase();
    let k = lo.find("inner salt")?;
    let mut st = k;
    // 前の `, hydroxide,` / `, ` も外す
    let pre = lo[..k].trim_end_matches([' ', ',']);
    st = st.min(pre.len());
    let pre2 = pre.strip_suffix("hydroxide").map(|p| p.trim_end_matches([' ', ','])).unwrap_or(pre);
    st = st.min(pre2.len());
    let rest = &name[k + "inner salt".len()..];
    let cand = format!("{}{}", &name[..st], rest);
    let mut r = parse(&cand).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    let c = &mut r.structure.components[0];
    let mut need = c.charge();
    if need <= 0 {
        return None;
    }
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 強い酸から: S, P, C の順
    for center_el in ["S", "P", "C"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != "O" || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != center_el {
                continue;
            }
            if !nb(c, n[0].0).iter().any(|&(o, ord)| ord == BondOrder::Double && c.atoms[o].element == "O") {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    // メソイオン (`1,2,3-Oxadiazolium, 3-...-5-hydroxy-, inner salt`, `4-mercapto-...triazolium`):
    // 次は環 (または二重結合の炭素) の OH、SH
    for el in ["O", "S"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != el || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != "C" {
                continue;
            }
            if el == "O" && !nb(c, n[0].0).iter().any(|&(_, ord)| ord == BondOrder::Double) {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    if need != 0 {
        return None;
    }
    r.name = name.to_string();
    r.warnings.push("inner salt: removed an acidic H for each positive charge".into());
    Some(r)
}

/// CAS `1,2-Butanediol, 2-butoxy-, 1-acetate`, `1,3-Propanediol, 1,3-dibenzoate`, `Methanediol, 1,1-dinitrate`,
/// `5beta-Bufa-20,22-dienolide, 3beta,5,14-trihydroxy-19-oxo-, 3-acetate`: 前半のアルコールの、ロカントの位置の OH を
/// 後ろの陰イオンの酸でエステルにする。
/// 位置付きのリン酸・硫酸エステル: `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`,
/// `Adenosine, 5'-(trihydrogen diphosphate)`, `D-glucose 6-phosphate`, `..., 1,6-bis(dihydrogen phosphate)`。
/// その位置の OH に酸を付け、後ろの金属塩は酸の OH から H+ を外す
pub(crate) fn parse_locant_oxoacid_ester(name: &str) -> Option<ParseResult> {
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

/// `(R)-methyl phenyl sulfoxide`, `4-Chlorophenyl methyl sulfoxide, (S)-`: 基の中に中心のなかった番号なしの R/S は、
/// 2 つの基の間の S のもの
pub(crate) fn sulfoxide_centre(r: &mut ParseResult) {
    use structure::{BondOrder, StereoDescriptor};
    for c in &mut r.structure.components {
        let mut open = c.stereo.iter().enumerate().filter(|(_, d)| matches!(d, StereoDescriptor::Unresolved { .. }));
        let (Some((k, StereoDescriptor::Unresolved { text, .. })), None) = (open.next(), open.next()) else { continue };
        let Some(cip) = ['R', 'S'].into_iter().find(|x| text.eq_ignore_ascii_case(&x.to_string())) else { continue };
        let centres: Vec<usize> = (0..c.atoms.len())
            .filter(|&i| {
                let nb: Vec<(usize, BondOrder)> = c.bonds.iter().filter(|b| b.a == i || b.b == i).map(|b| (if b.a == i { b.b } else { b.a }, b.order)).collect();
                c.atoms[i].element == "S"
                    && nb.len() == 3
                    && nb.iter().filter(|x| x.1 == BondOrder::Double && c.atoms[x.0].element == "O").count() == 1
                    && nb.iter().filter(|x| x.1 == BondOrder::Single && c.atoms[x.0].element == "C").count() == 2
            })
            .collect();
        if let [atom] = centres[..] {
            c.stereo[k] = StereoDescriptor::Tetrahedral { atom, cip, mode: structure::StereoMode::Absolute };
        }
    }
}

/// CAS `Phenethylamine, N-ethyl-N-(4-hydroxybutyl)-…-, 3,4,5-trimethoxybenzoate`, `Piperidine, 1-butyl-4-hydroxy-, benzoate, hydrochloride`:
/// 置換基に hydroxy のある索引名の後の、位置のない酸の語は、塩ではなくその OH のエステル (OH の数の合うときだけ)
pub(crate) fn parse_cas_hydroxy_ester(name: &str) -> Option<ParseResult> {
    const ACIDS: &[&str] = &["benzoate", "acetate", "propionate", "propanoate", "butyrate", "butanoate", "valerate", "carbamate", "nicotinate", "cinnamate"];
    if !name.is_ascii() || name.contains(';') || name.contains("(ester)") {
        return None;
    }
    let words: Vec<&str> = name.split(", ").collect();
    let k = (2..words.len()).find(|&k| words[k - 1].ends_with('-') && words[k - 1].to_ascii_lowercase().contains("hydroxy"))?;
    let salts = |w: &&str| matches!(w.to_ascii_lowercase().as_str(), "hydrochloride" | "monohydrochloride" | "dihydrochloride" | "hydrobromide" | "monohydrobromide" | "hydriodide");
    let acid = words[k].to_ascii_lowercase();
    if words[0].contains(' ') || words[0].to_ascii_lowercase().ends_with("acid") || acid.contains(' ') || !ACIDS.iter().any(|a| acid.ends_with(a)) || !words[k + 1..].iter().all(salts) {
        return None;
    }
    // `2-acetate` は OH の位置の番号 (`3,4,5-trimethoxybenzoate` は酸の置換基の位置)
    if acid.split_once('-').is_some_and(|(l, _)| !l.is_empty() && !l.contains(',') && l.bytes().all(|c| c.is_ascii_digit() || c == b'\'') && ACIDS.contains(&&acid[l.len() + 1..])) {
        return None;
    }
    let mut base: Vec<&str> = words[..k].to_vec();
    base.extend(&words[k + 1..]);
    let r0 = parse(&base.join(", ")).ok()?;
    // `Quinolinium, 8-hydroxy-1-methyl-, acetate`: 陽イオンなら酸の語は対イオン
    if r0.structure.components.iter().flat_map(|c| c.atoms.iter().map(move |a| a.charge as i32 * c.count as i32)).sum::<i32>() != 0 {
        return None;
    }
    let mut cands: Vec<(usize, &str)> = [("tri", 3), ("di", 2)].iter().filter_map(|(m, n)| acid.strip_prefix(m).filter(|r| ACIDS.contains(r)).map(|r| (*n, r))).collect();
    if cands.is_empty() {
        cands.push((1, &acid));
    }
    cands.into_iter().find_map(|(mult, acyl)| bare_ester_with(name, r0.clone(), mult, acyl))
}

pub(crate) fn bare_ester_with(name: &str, mut r: ParseResult, mult: usize, acyl: &str) -> Option<ParseResult> {
    let mut a = parse(acyl).ok()?;
    crate::retarget_result(&mut r, name);
    crate::retarget_result(&mut a, name);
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

pub(crate) fn parse_cas_locant_ester(name: &str) -> Option<ParseResult> {
    if let Some(r) = parse_locant_oxoacid_ester(name) {
        return Some(r);
    }
    // 末尾の索引の版 `(9CI)` と、エステルの後の立体 `..., 4-acetate, (2R,4S)-` は母体に戻す
    let body = ci_tag_strip(name).unwrap_or(name);
    let (body, stereo) = match body.rsplit_once(", ") {
        Some((b, st)) if st.starts_with('(') && st.ends_with(")-") && b.ends_with(['e', ')']) => (b, format!(", {st}")),
        _ => (body, String::new()),
    };
    let k = body.rfind(", ")?;
    let (head, tail) = (format!("{}{stereo}", &body[..k]), &body[k + 2..]);
    let (locs, word) = tail.split_once('-')?;
    let locs: Vec<&str> = locs.split(',').collect();
    if locs.is_empty() || !locs.iter().all(|l| l.starts_with(|c: char| c.is_ascii_digit()) && l.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'')) {
        return None;
    }
    // `5'-(4-methylbenzenesulfonate)`, `2',3'-bis(2-methylpropanoate)`: 置換基のある酸は括弧に入る
    let bracketed = [("tetrakis(", 4), ("tris(", 3), ("bis(", 2), ("(", 1)].iter().find_map(|(m, n)| word.strip_prefix(m).and_then(|r| r.strip_suffix(')')).filter(|r| r.ends_with("ate") && !r.contains("hydrogen ") && !r.contains("phosphonate")).map(|r| (*n, r.to_string())));
    let (mult, acyl) = match bracketed {
        Some(x) => x,
        None => {
            let lw = word.to_ascii_lowercase();
            if !lw.ends_with("ate") || lw.contains(' ') {
                return None;
            }
            [("tetra", 4), ("tri", 3), ("di", 2)].iter().find_map(|(m, n)| lw.strip_prefix(m).filter(|r| r.len() > 3).map(|r| (*n, r.to_string()))).unwrap_or((1, lw.clone()))
        }
    };
    if mult != locs.len() {
        return None;
    }
    let mut r = parse(&head).ok()?;
    let mut a = parse(&acyl).ok()?;
    if r.structure.components.len() != 1 || a.structure.components.len() != 1 {
        return None;
    }
    crate::retarget_result(&mut r, name);
    crate::retarget_result(&mut a, name);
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

/// PubChem のハイフンの抜けた登録名 (`3(4Bromophenyl)1methylurea`): 区切りを戻した候補で読み直す。
pub(crate) fn parse_dehyphenated(name: &str) -> Option<ParseResult> {
    thread_local! {
        static IN_DEHYPHEN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
    // 候補をさらに戻すことはしない (区切りの増えない候補で無限に再帰しない)
    if IN_DEHYPHEN.with(|c| c.replace(true)) {
        return None;
    }
    // panic しても印を戻す
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            IN_DEHYPHEN.with(|c| c.set(false));
        }
    }
    let _reset = Reset;
    // エステルの切れ目を違えると陰イオン (`…-5-yl(4-nitrophenoxy)acetate`) になるので、中性に読める候補を先にする
    let mut anion = None;
    for c in dehyphen::candidates(name).into_iter().filter(|c| c != name) {
        let Ok(mut r) = parse(&c) else { continue };
        crate::retarget_result(&mut r, name);
        r.warnings.push(format!("read with hyphens restored as `{c}`"));
        if name.ends_with("ate") && r.structure.components.iter().map(|c| c.charge()).sum::<i32>() < 0 {
            anion.get_or_insert(r);
            continue;
        }
        return Some(r);
    }
    anion
}

/// 解決できなかった立体の記述子があるか。
pub(crate) fn any_unresolved(r: &ParseResult) -> bool {
    r.structure.components.iter().any(|c| c.stereo.iter().any(|d| matches!(d, structure::StereoDescriptor::Unresolved { .. })))
}

/// `(S)-alkyl acid-ate` の記述子を酸の語の前に移した名前。2 語のエステルだけ。
pub(crate) fn lead_stereo_on_acid(name: &str) -> Option<String> {
    let d = ["(S)-", "(R)-", "(E)-", "(Z)-"].into_iter().find(|d| name.starts_with(d))?;
    let rest = &name[d.len()..];
    let mut depth = 0i32;
    let sp = rest.char_indices().find(|&(_, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        depth == 0 && c == ' '
    })?.0;
    let (alkyl, acid) = (&rest[..sp], &rest[sp + 1..]);
    (acid.ends_with("ate") && (alkyl.ends_with("yl") || alkyl.ends_with("yl)")) && !acid.starts_with('(')).then(|| format!("{alkyl} {d}{acid}"))
}

/// 解決できなかった R/S があるか。
pub(crate) fn unresolved_rs(r: &ParseResult) -> bool {
    r.structure.components.iter().any(|c| c.stereo.iter().any(|d| matches!(d, structure::StereoDescriptor::Unresolved { text, .. } if text == "R" || text == "S")))
}

/// 1 原子だけの化学種 (`dihydridoplatinum`, `(14O)oxygen`)。`whole` なら名前全体、そうでなければ
/// `;` で区切った成分のうち 1 原子のものを別に読み、残りをふつうに読んで合わせる。
pub(crate) fn parse_mononuclear(name: &str, whole: bool) -> Option<ParseResult> {
    // 質量数も電荷もない元素名 (`oxygen`, `iron`) は、これまでどおりの読み方が先
    let read = |t: &str| mononuclear::read(t, !whole);
    let mut part_spans: Vec<(&str, usize, std::ops::Range<usize>)> = Vec::new();
    let mut pos = 0usize;
    for t in name.split(';') {
        let len = t.len();
        let trimmed = t.trim();
        let lead = t.len() - t.trim_start().len();
        part_spans.push((t, pos, (pos + lead)..(pos + lead + trimmed.len())));
        pos += len + 1;
    }
    if whole && part_spans.len() > 1 {
        return None;
    }
    let mut rest: Vec<(&str, usize)> = Vec::new();
    let mut atoms: Vec<(structure::Atom, std::ops::Range<usize>)> = Vec::new();
    for (t, raw_start, sp) in part_spans {
        match read(t) {
            Some(a) => atoms.push((a, sp)),
            None => rest.push((t, raw_start)),
        }
    }
    if atoms.is_empty() {
        return None;
    }
    let mut r = if rest.is_empty() {
        ParseResult {
            name: String::new(),
            normalized: name.trim().to_string(),
            ast: Default::default(),
            structure: Default::default(),
            features: vec![],
            dialects: DialectSet::ALL,
            warnings: vec![],
        }
    } else {
        let mut joined = String::new();
        let mut segs: Vec<(usize, usize, usize)> = Vec::new();
        for (i, &(t, orig_start)) in rest.iter().enumerate() {
            if i > 0 {
                joined.push(';');
            }
            let js = joined.len();
            joined.push_str(t);
            segs.push((js, joined.len(), orig_start));
        }
        let mut sub = parse_single(&joined).ok()?;
        crate::remap_joined_spans(&mut sub, &segs, name);
        sub
    };
    r.name = name.to_string();
    // ふつうに読んでも同じ原子なら、方言の情報 (`phosphane`) があるそちらを使う
    if let (true, [(a, _)]) = (whole, &atoms[..]) {
        let same = |s: &Structure| matches!(&s.components[..], [c] if c.count == 1 && matches!(&c.atoms[..],
            [b] if (&b.element, b.isotope, b.charge, b.hydrogens) == (&a.element, a.isotope, a.charge, a.hydrogens)));
        if let Some(p) = parse_single(name).ok().filter(|p| same(&p.structure)) {
            return Some(p);
        }
    }
    for (a, sp) in atoms {
        let mut annotations = Vec::new();
        if sp.start < sp.end {
            annotations.push(structure::SpanAnnotation {
                span: sp.clone(),
                kind: structure::AnnotationKind::Component,
                atoms: vec![0],
                bonds: vec![],
            });
            if a.isotope.is_some() {
                if let Some(close) = name[sp.clone()].find(')') {
                    if name.as_bytes()[sp.start] == b'(' {
                        annotations.push(structure::SpanAnnotation {
                            span: sp.start..(sp.start + close + 1),
                            kind: structure::AnnotationKind::Isotope,
                            atoms: vec![0],
                            bonds: vec![],
                        });
                    }
                }
            }
        }
        r.structure.components.push(structure::Component { atoms: vec![a], annotations, count: 1, ..Default::default() });
    }
    Some(r)
}

/// 置換基の名前だけの成分 (`(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl`, `...; boron`) をラジカルとして読む。
pub(crate) fn parse_radical(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    if !lc.split(';').any(|p| ["yl", "ylidene", "ylidyne", "boron", "carbon", "phosphorus", "arsenic"].iter().any(|e| p.trim_end_matches([' ', ')', ']', '}']).ends_with(e))) {
        return None;
    }
    build::RADICALS.with(|c| c.set(true));
    let r = parse_single(name);
    build::RADICALS.with(|c| c.set(false));
    r.ok()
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
pub(crate) fn ester_join(ac: &structure::Component, xc: &structure::Component, het: &str) -> Option<structure::Component> {
    ester_join_at(ac, xc, het, None)
}

/// `ester_join` で、後半の OH (SH) を `site` に決めたもの。
pub(crate) fn ester_join_at(ac: &structure::Component, xc: &structure::Component, het: &str, site: Option<usize>) -> Option<structure::Component> {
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
    for ann in &ac.annotations {
        let atoms: Vec<usize> = ann.atoms.iter().copied().filter(|&i| i != acid_site).map(&map).collect();
        let bonds: Vec<(usize, usize)> = ann
            .bonds
            .iter()
            .copied()
            .filter(|&(x, y)| x != acid_site && y != acid_site)
            .map(|(x, y)| {
                let (u, v) = (map(x), map(y));
                (u.min(v), u.max(v))
            })
            .collect();
        if !atoms.is_empty() || !bonds.is_empty() {
            comp.annotations.push(structure::SpanAnnotation {
                span: ann.span.clone(),
                kind: ann.kind,
                atoms,
                bonds,
            });
        }
    }
    Some(comp)
}

/// `4,4'-Azobisbenzoic acid`, `4,4'-methylenebisphenol`, `N,N'-ethylenebisbenzenesulfonamide` (括弧のない乗法名):
/// bis/tris の後の母体を括弧に入れて読む (`4,4'-azobis(benzoic acid)`)
pub(crate) fn parse_unbracketed_mult(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    // `Tetraethyl carbonylbisphosphonate`, `methylenebisphosphonic acid`: 最後の語 (陰イオン・酸) の bis の後を括る
    {
        let (w0, acid) = match lc.strip_suffix(" acid") {
            Some(h) => (h.rfind(' ').map_or(0, |k| k + 1), true),
            None => (lc.rfind(' ').map_or(0, |k| k + 1), false),
        };
        let w = &lc[w0..];
        if (acid || w.ends_with("ate")) && !w.contains('(') {
            for m in ["tris", "bis"] {
                if let Some(k) = w.find(m) {
                    let pre = &w[..k];
                    if k > 2 && (pre.ends_with("yl") || pre.ends_with("ylene") || pre.ends_with("ylidene") || pre.ends_with("oxy") || pre.ends_with("imino")) {
                        let st = w0 + k + m.len();
                        let cand = format!("{}({})", &name[..st], &name[st..]);
                        if let Ok(mut r) = parse_single(&cand) {
                            crate::retarget_result(&mut r, name);
                            r.warnings.push("read an unbracketed multiplied parent".into());
                            return Some(r);
                        }
                    }
                }
            }
        }
    }
    let first_end = lc.find(' ').unwrap_or(lc.len());
    let dash = lc.find('-')?;
    if !lc[..dash].contains('\'') || dash >= first_end {
        return None;
    }
    for m in ["tris", "bis"] {
        let mut from = dash + 1;
        while let Some(k) = lc[from..first_end].find(m).map(|x| x + from) {
            from = k + 1;
            let st = k + m.len();
            if st >= first_end || !lc.as_bytes()[st].is_ascii_lowercase() || !lc.as_bytes()[k - 1].is_ascii_alphabetic() {
                continue;
            }
            let rest = &name[first_end..];
            let (inner_end, tail) = match rest.strip_prefix(" acid").or_else(|| rest.strip_prefix(" Acid")) {
                Some(t) => (first_end + 5, t),
                None => (first_end, rest),
            };
            let cand = format!("{}({}){}", &name[..st], &name[st..inner_end], tail);
            if let Ok(mut r) = parse_single(&cand) {
                crate::retarget_result(&mut r, name);
                r.warnings.push("read an unbracketed multiplied parent".into());
                return Some(r);
            }
        }
    }
    None
}

/// `Cyclohexylmethyl-(4-(4-thiazolylmethoxy)phenyl) ketone`: 官能種類名の前の 2 つの基がハイフンで
/// つながったもの。`yl-` の所で語を分けて読めればそれ (分け目は 1 つ)。
pub(crate) fn parse_split_class(name: &str) -> Option<ParseResult> {
    const CLASS: &[&str] = &[" ketone", " ether", " sulfide", " sulfone", " sulfoxide"];
    let lc = name.to_ascii_lowercase();
    let cw = CLASS.iter().find(|c| lc.ends_with(*c))?;
    let head = &name[..name.len() - cw.len()];
    if head.contains(' ') || head.contains(';') || head.contains(',') && head.contains(", ") {
        return None;
    }
    let b = head.as_bytes();
    let mut depth = 0i32;
    for i in 0..b.len() {
        // `4-Butylphenyl(difluoromethyl) ether`, `Trifluoromethyl(4-phenoxybutyl) ketone`: 末尾までの括弧の基は 2 つ目の基
        if depth == 0 && matches!(b[i], b'(' | b'[') && i >= 2 && &lc.as_bytes()[i - 2..i] == b"yl" && closes_at_end(b, i) {
            let inner = &head[i + 1..head.len() - 1];
            let split = format!("{} {}{}", &head[..i], inner, cw);
            if let Ok(mut r) = parse_single(&split) {
                crate::retarget_result(&mut r, name);
                r.warnings.push("read a bracketed second group as a separate word".into());
                return Some(r);
            }
        }
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i >= 2 && &lc.as_bytes()[i - 2..i] == b"yl" && i + 1 < b.len() && !lc[i + 1..].starts_with("yl") => {
                // 後ろが基の名前で始まる (`2-...`, `p-...`, 英字) ときだけ。`-1-yl` のような位置番号の続きは除く
                // PubChem は `Cyclopentyl-2,5-dimethylphenyl ketone` を 1 つの基 (対称のケトン) と読むので、
                // 分けるのは後ろが括弧の基 (`Cyclohexylmethyl-(4-...phenyl) ketone`) のときだけ
                if b[i + 1] != b'(' {
                    continue;
                }
                let split = format!("{} {}{}", &head[..i], &head[i + 1..], cw);
                if let Ok(mut r) = parse_single(&split) {
                    crate::retarget_result(&mut r, name);
                    r.warnings.push("read with a hyphen as a word break".into());
                    return Some(r);
                }
            }
            _ => {}
        }
    }
    None
}

/// `b[open]` の括弧が文字列の最後で閉じる。
pub(crate) fn closes_at_end(b: &[u8], open: usize) -> bool {
    let mut depth = 0i32;
    for (k, &c) in b.iter().enumerate().skip(open) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return k == b.len() - 1;
                }
            }
            _ => {}
        }
    }
    false
}

pub(crate) fn parse_joined(name: &str) -> Option<ParseResult> {
    let spaces: Vec<usize> = name.match_indices(' ').map(|(i, _)| i).collect();
    if spaces.is_empty() || spaces.len() > 8 || name.contains(';') || name.contains(", ") {
        return None;
    }
    for &i in &spaces {
        let (a, b) = (&name[..i], &name[i + 1..]);
        // 語の頭が小文字か数字 (`carboxylic acid`, `anthracene`) で、前の語が完結した名前の終わりでないもの
        if !b.starts_with(|c: char| c.is_ascii_lowercase()) {
            continue;
        }
        // 官能種類命名の語 (`methyl ketone`, `ethyl ether`) を含む名前は詰めない
        const CLASS: &[&str] = &["ether", "ketone", "alcohol", "ester", "anhydride", "sulfide", "sulfone", "sulfoxide", "oxime", "hydrazone", "glycolate", "amine", "ate"];
        let lc = name.to_ascii_lowercase();
        if lc.split(' ').skip(1).any(|w| CLASS.iter().any(|c| w == *c || *c == "ate" && w.ends_with("ate") && !w.starts_with("carbox"))) {
            continue;
        }
        // 前の語が接頭語だけ (`dinitro`, `hydroxyimino`, `phenoxybutoxy`) なら位置が書かれていないので詰めない
        let last_a = a.rsplit(' ').next().unwrap_or(a).to_ascii_lowercase();
        if !last_a.contains(|c: char| c.is_ascii_digit()) && ["o", "oxy", "yl", "ino"].iter().any(|x| last_a.ends_with(x)) {
            continue;
        }
        let joined = format!("{a}{b}");
        if let Ok(mut r) = parse_single(&joined) {
            crate::retarget_result(&mut r, name);
            r.warnings.push("read with a space removed".into());
            return Some(r);
        }
    }
    None
}

/// 空白で区切った語を、それぞれ単独で読める化合物名のまとまりに分ける (まとまりの少ない順)。
pub(crate) fn parse_mixture(name: &str) -> Option<ParseResult> {
    if name.contains(',') || name.contains(';') {
        return None;
    }
    // 語の位置 (バイト)
    let mut words: Vec<(usize, usize)> = vec![];
    let mut st = None;
    for (i, c) in name.char_indices() {
        if c == ' ' {
            if let Some(s0) = st.take() {
                words.push((s0, i));
            }
        } else if st.is_none() {
            st = Some(i);
        }
    }
    if let Some(s0) = st {
        words.push((s0, name.len()));
    }
    let n = words.len();
    if !(2..=6).contains(&n) {
        return None;
    }
    // `xylitol monoallyl ether`, `sorbitol allyl ether`: 前の語の OH のエーテルで、混合物ではない
    // (`vinyl acetate butyl vinyl ether` は単量体の混合物)
    if n >= 3 && name[words[n - 1].0..].eq_ignore_ascii_case("ether") {
        let w = name[words[n - 2].0..words[n - 2].1].to_ascii_lowercase();
        let before = name[words[n - 3].0..words[n - 3].1].to_ascii_lowercase();
        if w.ends_with("yl") && (w.starts_with("mono") || before.ends_with("itol")) {
            return None;
        }
    }
    // 括弧が語をまたぐなら分けない
    let balanced = |t: &str| t.chars().map(|c| matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32).sum::<i32>() == 0;
    let mut memo: std::collections::HashMap<(usize, usize), Option<ParseResult>> = Default::default();
    let mut one = |a: usize, b: usize| -> Option<ParseResult> {
        memo.entry((a, b))
            .or_insert_with(|| {
                let t = &name[words[a].0..words[b - 1].1];
                if !balanced(t) {
                    return None;
                }
                // `benzophenone azine`, `cysteine thiol`, `… phosphine sulfide`, `cumene hydroperoxide`: 誘導体の語で、ピリジンやチオフェンではない
                if ["azine", "thiol", "sulfide", "selenide", "telluride", "peroxide", "hydroperoxide", "dihydroperoxide", "superoxide"].iter().any(|w| t.eq_ignore_ascii_case(w)) {
                    return None;
                }
                let r = parse_single(t).ok()?;
                // 置換基だけの語 (`ethyl`) や陰イオン・陽イオンだけの語は成分にしない
                (r.structure.components.iter().all(|c| c.charge() == 0) && !r.structure.components.is_empty()).then_some(r)
            })
            .clone()
    };
    // 語の間 (n-1 か所) の区切り方。まとまりの少ない順 (最大 4 つ)
    let mut masks: Vec<u32> = (1..1u32 << (n - 1)).filter(|m| m.count_ones() <= 3).collect();
    masks.sort_by_key(|m| m.count_ones());
    for m in masks {
        let bounds: Vec<usize> = std::iter::once(0).chain((1..n).filter(|g| m & (1 << (g - 1)) != 0)).chain(std::iter::once(n)).collect();
        let k = bounds.len() - 1;
        let Some(parts) = bounds.windows(2).map(|w| one(w[0], w[1])).collect::<Option<Vec<ParseResult>>>() else { continue };
        let mut out = parts[0].clone();
        out.name = name.to_string();
        for (j, r) in parts.iter().enumerate().skip(1) {
            let byte_off = words[bounds[j]].0;
            let off = name[..byte_off].chars().count();
            out.normalized.push(' ');
            out.normalized.push_str(&r.normalized);
            out.ast.parts.extend(r.ast.parts.iter().cloned());
            let mut r_shifted = r.clone();
            crate::shift_spans(&mut r_shifted, byte_off, name);
            out.structure.components.extend(r_shifted.structure.components);
            out.features.extend(r.features.iter().cloned().map(|mut f| {
                f.span = f.span.start + off..f.span.end + off;
                f
            }));
            out.warnings.extend(r.warnings.iter().cloned());
        }
        out.warnings.push(format!("read as a mixture of {k} compounds (AST spans are relative to each compound)"));
        out.dialects = dialect::overall(&out.features);
        return Some(out);
    }
    None
}

/// 名前の末尾の電荷 `(2-)`, `(1+)` (語の直後): (外した名前, 電荷)
pub(crate) fn trailing_charge(name: &str) -> Option<(&str, i32)> {
    let b = name.as_bytes();
    let n = b.len();
    if n < 6 || b[n - 1] != b')' || !matches!(b[n - 2], b'-' | b'+') || !b[n - 3].is_ascii_digit() || b[n - 4] != b'(' || !b[n - 5].is_ascii_alphabetic() {
        return None;
    }
    let k = (b[n - 3] - b'0') as i32;
    Some((&name[..n - 4], if b[n - 2] == b'-' { -k } else { k }))
}

/// CAS の `..., ion(1-)`: 外した名前と電荷 (負のときだけ)
pub(crate) fn cas_ion_suffix(name: &str) -> Option<(&str, u32)> {
    let (core, q) = name.rsplit_once(", ion(")?;
    let k = q.strip_suffix("-)")?.parse::<u32>().ok()?;
    (1..=4).contains(&k).then_some((core, k))
}

/// 酸性の強い順に `k` 個の H を外す (オキソ酸の OH, カルボン酸, フェノール・エノール・チオール,
/// イミド・スルホンアミドの NH, アルコール)。足りなければ false
pub(crate) fn deprotonate(c: &mut structure::Component, k: u32, carbon: bool) -> bool {
    // (塩・inner salt (carbon = false) ではアルコールの OH も外さない)
    use structure::BondOrder;
    let n = c.atoms.len();
    let mut nb: Vec<Vec<(usize, BondOrder)>> = vec![Vec::new(); n];
    for b in &c.bonds {
        nb[b.a].push((b.b, b.order));
        nb[b.b].push((b.a, b.order));
    }
    let doubly_o = |x: usize| nb[x].iter().any(|&(y, o)| o == BondOrder::Double && matches!(c.atoms[y].element.as_str(), "O" | "S"));
    let unsat = |x: usize| nb[x].iter().any(|&(_, o)| o != BondOrder::Single);
    let rank = |i: usize| -> Option<u32> {
        let a = &c.atoms[i];
        if a.hydrogens == 0 || a.charge != 0 {
            return None;
        }
        match a.element.as_str() {
            "O" => {
                let &(x, _) = nb[i].first()?;
                let xe = c.atoms[x].element.as_str();
                Some(if matches!(xe, "S" | "P" | "As" | "Se") && doubly_o(x) {
                    0
                } else if xe == "C" && doubly_o(x) {
                    1
                } else if xe == "C" && unsat(x) {
                    2
                } else {
                    5
                })
            }
            "S" if nb[i].len() == 1 && c.atoms[nb[i][0].0].element == "C" => Some(3),
            // 炭素酸 (`Methane, trichloro-, ion(1-)`, カルボニルの α): ほかに酸性の H がないときだけ
            "C" if carbon => {
                let halo = nb[i].iter().filter(|&&(x, _)| matches!(c.atoms[x].element.as_str(), "F" | "Cl" | "Br" | "I")).count();
                let alpha = nb[i].iter().any(|&(x, o)| o == BondOrder::Single && c.atoms[x].element == "C" && (doubly_o(x) || nb[x].iter().any(|&(_, o2)| o2 == BondOrder::Triple)));
                (halo >= 2 || alpha).then_some(6)
            }
            "N" => {
                let acyl = nb[i].iter().filter(|&&(x, _)| doubly_o(x)).count();
                (acyl >= 2 || nb[i].iter().any(|&(x, _)| c.atoms[x].element == "S" && doubly_o(x)) || acyl == 1 && nb[i].iter().any(|&(x, _)| c.atoms[x].element == "N")).then_some(4)
            }
            _ => None,
        }
    };
    let mut sites: Vec<(u32, usize)> = (0..n).filter_map(|i| rank(i).filter(|&r| carbon || r <= 4).map(|r| (r, i))).collect();
    sites.sort();
    if sites.len() < k as usize {
        return false;
    }
    for &(_, i) in sites.iter().take(k as usize) {
        c.atoms[i].hydrogens -= 1;
        c.atoms[i].charge -= 1;
    }
    true
}

/// CAS の `..., monosodium salt`, `..., dipotassium salt`: (外した名前, 個数, 金属)
pub(crate) fn cas_metal_salt_suffix(name: &str) -> Option<(&str, u32, &'static str)> {
    const SUF: &[(&str, u32, &str)] = &[
        (", monosodium salt", 1, "Na"),
        (", disodium salt", 2, "Na"),
        (", trisodium salt", 3, "Na"),
        (", tetrasodium salt", 4, "Na"),
        (", monopotassium salt", 1, "K"),
        (", dipotassium salt", 2, "K"),
        (", tripotassium salt", 3, "K"),
        (", monolithium salt", 1, "Li"),
        (", dilithium salt", 2, "Li"),
    ];
    let lo = name.to_ascii_lowercase();
    SUF.iter().find(|(s, ..)| lo.ends_with(s)).map(|&(s, k, m)| (&name[..name.len() - s.len()], k, m))
}

/// `selenoserine`, `tellurocystine`, `Selenoalanine`: 置き換えた位置が決まらないアミノ酸 (N-SeH ではない)。
pub(crate) fn chalcogen_swapped_acid(name: &str) -> bool {
    let lo = name.to_ascii_lowercase();
    let Some((seleno, r)) = lo.strip_prefix("seleno").map(|r| (true, r)).or_else(|| lo.strip_prefix("telluro").map(|r| (false, r))) else { return false };
    let r = r.strip_prefix('-').unwrap_or(r);
    let r = ["dl-", "d-", "l-"].iter().find_map(|c| r.strip_prefix(c)).unwrap_or(r);
    let sulfur = ["methionin", "ethionin", "cystein", "homocystein", "cystin", "homocystin", "lanthionin", "cystathionin"].iter().any(|w| r.starts_with(w));
    let other = ["serin", "alanin", "threonin", "glycin", "tyrosin", "prolin", "valin", "leucin", "lysin", "histidin", "tryptophan", "phenylalanin", "homoserin"].iter().any(|w| r.starts_with(w));
    other || sulfur && !seleno
}

/// `Triphenylphosphine oxide acetate`, `pyridine N-oxide nitrate`: 酸化物と酸の塩。(`oxide` を陰イオンとして
/// 読むと、ホスフィンと水と酸になる)
pub(crate) fn parse_oxide_acid_salt(name: &str) -> Option<crate::ParseResult> {
    const ACIDS: &[(&str, &str)] = &[
        ("acetate", "acetic acid"), ("formate", "formic acid"), ("trifluoroacetate", "trifluoroacetic acid"), ("nitrate", "nitric acid"), ("sulfate", "sulfuric acid"),
        ("maleate", "maleic acid"), ("fumarate", "fumaric acid"), ("oxalate", "oxalic acid"), ("citrate", "citric acid"), ("tartrate", "tartaric acid"), ("succinate", "succinic acid"),
        ("phosphate", "phosphoric acid"), ("perchlorate", "perchloric acid"), ("benzoate", "benzoic acid"), ("methanesulfonate", "methanesulfonic acid"), ("tosylate", "4-methylbenzenesulfonic acid"),
    ];
    let (base, last) = name.trim_end().rsplit_once(' ')?;
    let lo = base.to_ascii_lowercase();
    let w = lo.strip_suffix("oxide")?;
    // (`lithium oxide acetate` ではなく、P か N の酸化物)
    if !["phosphine ", "phosphane ", "arsine ", "amine ", "ine n-", "ine ", "phosphine p-"].iter().any(|x| w.ends_with(x)) || lo.contains(';') {
        return None;
    }
    let acid = ACIDS.iter().find(|(x, _)| last.eq_ignore_ascii_case(x))?.1;
    let mut r = crate::parse(base).ok().filter(|r| r.structure.components.len() == 1 && r.structure.components[0].charge() == 0)?;
    r.structure.components.extend(crate::parse(acid).ok()?.structure.components);
    r.name = name.to_string();
    Some(r)
}

/// `Sodium estradiol 3-glucuronide`: 酸の形で読んだ母体と金属の原子が並んだら、酸の H を外して塩にする。
pub(crate) fn ionize_alkali_salt(name: &str, r: Result<crate::ParseResult, crate::BuildError>) -> Result<crate::ParseResult, crate::BuildError> {
    let mut r = r?;
    // CAS `Phosphorothioic acid, S-methyl ester`: 一部だけのエステルは酸の形 (陰イオンではない)
    if let [c] = r.structure.components.as_mut_slice() {
        let lo = name.trim_end().to_ascii_lowercase();
        if c.charge() < 0 && (lo.contains("ic acid") || lo.contains("ous acid")) && lo.ends_with("ester") && c.atoms.iter().all(|x| x.charge == 0 || x.charge == -1 && matches!(x.element.as_str(), "O" | "S")) {
            for x in c.atoms.iter_mut().filter(|x| x.charge == -1) {
                x.charge = 0;
                x.hydrogens += 1;
            }
        }
    }
    let c = &r.structure.components;
    let [a, b] = c.as_slice() else { return Ok(r) };
    let first = name.split(' ').next().unwrap_or("").to_ascii_lowercase();
    let metal = |x: &structure::Component| x.atoms.len() == 1 && x.atoms[0].charge == 0 && x.atoms[0].hydrogens == 0 && matches!(x.atoms[0].element.as_str(), "Na" | "K" | "Li");
    if !matches!(first.as_str(), "sodium" | "potassium" | "lithium") || metal(a) == metal(b) {
        return Ok(r);
    }
    let (m, x) = if metal(a) { (0, 1) } else { (1, 0) };
    if r.structure.components[m].count == 1 && r.structure.components[x].count == 1 && r.structure.components[x].charge() == 0 && deprotonate(&mut r.structure.components[x], 1, false) {
        r.structure.components[m].atoms[0].charge = 1;
    }
    Ok(r)
}

/// 陽イオンの金属の成分 (`Na+` を `count` 個)
pub(crate) fn metal_cation(elem: &str, count: u32) -> structure::Component {
    structure::Component {
        atoms: vec![structure::Atom { element: elem.to_string(), isotope: None, charge: 1, hydrogens: 0, radical: 0, lambda: None }],
        bonds: vec![],
        stereo: vec![],
        locants: vec![],
        annotations: vec![],
        count,
    }
}

/// 塩基性の N (アミド・スルホンアミドでない sp3 の N) に H を 1 つ足す (`inner salt` の陽イオン側)
pub(crate) fn protonate_amine(c: &mut structure::Component) -> bool {
    use structure::BondOrder;
    let n = c.atoms.len();
    let mut nb: Vec<Vec<(usize, BondOrder)>> = vec![Vec::new(); n];
    for b in &c.bonds {
        nb[b.a].push((b.b, b.order));
        nb[b.b].push((b.a, b.order));
    }
    let withdrawing = |x: usize| nb[x].iter().any(|&(_, o)| o != BondOrder::Single) || matches!(c.atoms[x].element.as_str(), "N" | "O" | "S" | "P");
    let site = (0..n).find(|&i| {
        let a = &c.atoms[i];
        a.element == "N" && a.charge == 0 && nb[i].iter().all(|&(x, o)| o == BondOrder::Single && !withdrawing(x)) && nb[i].len() + a.hydrogens as usize == 3
    });
    let Some(i) = site else { return false };
    c.atoms[i].hydrogens += 1;
    c.atoms[i].charge += 1;
    true
}

/// PubChem (Lexichem) の塩・錯体の成分名のうち、陰イオンの電荷が名前に出ないもの。
/// `methanone` は [CH-]=O、`hydroxymethanone` は [C-](=O)O、`ethanone` は C[C-]=O (中性ならアルデヒドか酸の名前になる)。
/// `dioxidanium` は [OH3+] 2 個。`;` で区切った成分だけに使う。
pub(crate) fn parse_ligand_components(name: &str) -> Option<ParseResult> {
    const ACYL: &[(&str, &str)] = &[
        ("methanone", "oxomethanide"),
        ("ethanone", "1-oxoethan-1-ide"),
        ("propan-1-one", "1-oxopropan-1-ide"),
        ("butan-1-one", "1-oxobutan-1-ide"),
        ("2-methylpropan-1-one", "2-methyl-1-oxopropan-1-ide"),
        ("2,2-dimethylpropan-1-one", "2,2-dimethyl-1-oxopropan-1-ide"),
        ("nitroxyl anion", "oxoazanide"),
        ("oxidanium", "oxidanium"),
    ];
    const MULT: &[(&str, usize)] = &[("bis(", 2), ("tris(", 3), ("tetrakis(", 4), ("pentakis(", 5), ("hexakis(", 6), ("heptakis(", 7), ("octakis(", 8)];
    const DI: &[(&str, usize)] = &[("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6), ("hepta", 7), ("octa", 8), ("nona", 9), ("deca", 10), ("dodeca", 12)];
    if !name.contains(';') || !name.is_ascii() {
        return None;
    }
    let mut rest: Vec<(&str, usize)> = Vec::new();
    let mut ligands: Vec<(String, usize, std::ops::Range<usize>)> = Vec::new();
    let mut pos = 0usize;
    for part in name.split(';') {
        let len = part.len();
        let lead = part.len() - part.trim_start().len();
        let part_sp = (pos + lead)..(pos + lead + part.trim().len());
        let raw_start = pos;
        pos += len + 1;
        let t = part.trim().to_ascii_lowercase();
        let (core, n) = MULT.iter().find_map(|m| Some((t.strip_prefix(m.0)?.strip_suffix(')')?, m.1))).unwrap_or((t.as_str(), 1));
        let (core, n) = match core.strip_suffix("oxidanium").and_then(|d| DI.iter().find(|x| x.0 == d)) {
            Some(d) => ("oxidanium", n * d.1),
            None => (core, n),
        };
        if let Some(a) = ACYL.iter().find(|a| a.0 == core) {
            ligands.push((a.1.to_string(), n, part_sp));
            continue;
        }
        // `phenylmethanone`, `(2-methylpropan-2-yl)oxymethanone`: 置換基が 1 つだけの methanone
        if let Some(x) = core.strip_suffix("methanone").filter(|x| !x.is_empty() && !x.ends_with('-')) {
            if parse_single(core).is_err() {
                let anion = format!("({x})(oxo)methanide");
                if parse_single(&anion).is_ok() {
                    ligands.push((anion, n, part_sp));
                    continue;
                }
            }
        }
        rest.push((part, raw_start));
    }
    if ligands.is_empty() || ligands.iter().all(|l| l.0 == "oxidanium" && l.1 == 1) {
        return None;
    }
    let mut r: Option<ParseResult> = None;
    if !rest.is_empty() {
        let mut joined = String::new();
        let mut segs = Vec::new();
        for (i, &(p, orig_start)) in rest.iter().enumerate() {
            if i > 0 {
                joined.push(';');
            }
            let js = joined.len();
            joined.push_str(p);
            segs.push((js, joined.len(), orig_start));
        }
        let mut sub = parse(&joined).ok()?;
        crate::remap_joined_spans(&mut sub, &segs, name);
        r = Some(sub);
    }
    for (t, n, part_sp) in ligands {
        let mut x = parse_single(&t).ok()?;
        for c in &mut x.structure.components {
            c.count *= n as u32;
            c.annotations.clear();
            if part_sp.start < part_sp.end && !c.atoms.is_empty() {
                c.annotations.push(structure::SpanAnnotation {
                    span: part_sp.clone(),
                    kind: structure::AnnotationKind::Component,
                    atoms: (0..c.atoms.len()).collect(),
                    bonds: vec![],
                });
            }
        }
        match &mut r {
            Some(r) => r.structure.components.extend(x.structure.components),
            None => r = Some(x),
        }
    }
    let mut r = r?;
    r.name = name.to_string();
    r.normalized = name.trim().to_string();
    // 相手の陰イオンを別に読んだので、`sodium` などは中性の原子になっている
    for c in &mut r.structure.components {
        if let [a] = &mut c.atoms[..] {
            if a.charge == 0 && a.hydrogens == 0 {
                a.charge = match a.element.as_str() {
                    "Li" | "Na" | "K" | "Rb" | "Cs" => 1,
                    "Mg" | "Ca" | "Sr" | "Ba" => 2,
                    _ => 0,
                };
            }
        }
    }
    Some(r)
}
