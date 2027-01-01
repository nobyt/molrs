//! ヒドロキシ酸の名前に付いたラクトンの言葉: `Gibbane-1,10-dicarboxylic acid, 2,4a-dihydroxy-…, 1,4a-lactone, (…)-`,
//! `…-26-oic acid, 22,23-dihydroxy-…, gamma-lactone`, `… acid 16,15-lactone`。
//!
//! ラクトンの語を除いた酸を読み、カルボキシ基と OH から水を除く。組が 1 つに決まらなければ読まない。

use crate::structure::{Bond, BondOrder, Component};
use crate::ParseResult;

enum Kind {
    /// 母体の位置 2 つ (向きは問わない)
    At(String, String),
    /// OH の位置だけ (`…decanoic acid-4-lactone`)
    To(String),
    /// 環の大きさ
    Size(usize),
    Any,
}

fn kind(w: &str) -> Option<Kind> {
    let h = w.strip_suffix("lactone")?.trim_end_matches([' ', '-', ')']).trim_start_matches([' ', '(', '-']);
    Some(match h {
        "" => Kind::Any,
        "beta" => Kind::Size(4),
        "gamma" | "g" => Kind::Size(5),
        "delta" | "d" => Kind::Size(6),
        "epsilon" => Kind::Size(7),
        _ => {
            let t = h.replace("-->", ",").replace("->", ",");
            let ok = |x: &str| x.starts_with(|c: char| c.is_ascii_digit()) && x.len() <= 3 && x.bytes().all(|c| c.is_ascii_alphanumeric());
            let Some((a, b)) = t.split_once(',') else { return ok(&t).then(|| Kind::To(t.clone())) };
            if !ok(a) || !ok(b) || a == b {
                return None;
            }
            Kind::At(a.into(), b.into())
        }
    })
}

/// (ラクトンの語を除いた名前, 種類, 残りの酸のエステル)
fn split(name: &str) -> Option<(String, Kind, Option<usize>)> {
    let lo = name.to_ascii_lowercase();
    // 深さ 0 の `, ` で分ける
    let (mut depth, mut seg, mut last) = (0i32, Vec::new(), 0);
    for (i, c) in lo.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 && lo[i + 1..].starts_with(' ') => {
                seg.push(&name[last..i]);
                last = i + 2;
            }
            _ => {}
        }
    }
    seg.push(&name[last..]);
    let mut found = None;
    let mut ester = None;
    let mut out: Vec<String> = Vec::new();
    for s in seg {
        let l = s.trim().to_ascii_lowercase();
        if l.ends_with("lactone") {
            let (head, k) = match kind(&l) {
                Some(k) => (None, k),
                // `… acid 16,15-lactone`, `… acid gamma-lactone`
                None => {
                    let i = l.rfind(" acid")? + 5;
                    (Some(&s.trim()[..i]), kind(&l[i..])?)
                }
            };
            if found.replace(k).is_some() {
                return None;
            }
            out.extend(head.map(str::to_string));
            continue;
        }
        let e = l.trim_start_matches(|c: char| c.is_ascii_digit() || c == '-');
        match e {
            "methyl ester" | "ethyl ester" if ester.is_none() => ester = Some(if e.starts_with('m') { 1 } else { 2 }),
            _ => out.push(s.to_string()),
        }
    }
    let base = out.join(", ");
    (base.to_ascii_lowercase().contains("acid")).then_some((base, found?, ester))
}

fn nbrs(c: &Component, i: usize) -> Vec<(usize, BondOrder)> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
}

/// カルボキシ基 (C, OH の O)
fn carboxyls(c: &Component) -> Vec<(usize, usize)> {
    (0..c.atoms.len())
        .filter(|&i| c.atoms[i].element == "C")
        .filter_map(|i| {
            let n = nbrs(c, i);
            n.iter().find(|x| x.1 == BondOrder::Double && c.atoms[x.0].element == "O")?;
            let o = n.iter().find(|x| x.1 == BondOrder::Single && c.atoms[x.0].element == "O" && c.atoms[x.0].hydrogens == 1)?;
            (n.len() <= 3).then_some((i, o.0))
        })
        .collect()
}

/// 最短の道の結合の数
fn distance(c: &Component, a: usize, b: usize) -> Option<usize> {
    let mut d = vec![usize::MAX; c.atoms.len()];
    let mut q = std::collections::VecDeque::from([a]);
    d[a] = 0;
    while let Some(x) = q.pop_front() {
        for (y, _) in nbrs(c, x) {
            if d[y] == usize::MAX {
                d[y] = d[x] + 1;
                q.push_back(y);
            }
        }
    }
    Some(d[b]).filter(|x| *x != usize::MAX)
}

pub(crate) fn parse_acid_lactone(name: &str) -> Option<ParseResult> {
    let lo = name.to_ascii_lowercase();
    if !name.is_ascii() || name.contains(';') || !lo.contains("lactone") || !lo.contains("acid") {
        return None;
    }
    let (base, kind, ester) = split(name)?;
    let mut r = crate::parse(&base).ok()?;
    let k = (0..r.structure.components.len()).max_by_key(|&k| r.structure.components[k].atoms.len())?;
    let c = &mut r.structure.components[k];
    let acids = carboxyls(c);
    let hydroxyls: Vec<(usize, usize)> = (0..c.atoms.len())
        .filter(|&o| c.atoms[o].element == "O" && c.atoms[o].hydrogens == 1 && c.atoms[o].charge == 0 && !acids.iter().any(|a| a.1 == o))
        .filter_map(|o| match nbrs(c, o)[..] {
            [(x, _)] if c.atoms[x].element == "C" => Some((o, x)),
            _ => None,
        })
        .collect();
    let mut hits: Vec<(usize, usize, usize)> = Vec::new();
    for &(ac, oh) in &acids {
        for &(o, x) in &hydroxyls {
            // (`4a-(hydroxymethyl)-…, 1,4a-lactone`)
            let oh_at = |q: &str, x: usize| c.atom_by_locant(q).is_some_and(|i| i == x || c.atoms[x].hydrogens == 2 && !c.locants.iter().any(|l| l.atom == x && l.parent == 0) && nbrs(c, x).iter().any(|n| n.0 == i));
            let ok = match &kind {
                Kind::To(q) => oh_at(q, x),
                Kind::At(a, b) => {
                    let is = |p: &str, q: &str| {
                        let at = c.atom_by_locant(p);
                        // (`-1-carboxylic acid`: 位置番号は COOH の付く炭素)
                        (at == Some(ac) || at.is_some_and(|i| nbrs(c, ac).iter().any(|n| n.0 == i && c.atom_by_locant(p) == Some(i))) && !c.locants.iter().any(|l| l.atom == ac && l.parent == 0)) && oh_at(q, x)
                    };
                    is(a, b) || is(b, a)
                }
                Kind::Size(n) => distance(c, ac, o) == Some(n - 1),
                Kind::Any => distance(c, ac, o).is_some_and(|d| d == 4 || d == 5),
            };
            if ok {
                hits.push((ac, oh, o));
            }
        }
    }
    let [(ac, oh, o)] = hits[..] else { return None };
    c.atoms[o].hydrogens = 0;
    c.bonds.push(Bond { a: ac, b: o, order: BondOrder::Single });
    if let Some(n) = ester {
        let rest: Vec<usize> = acids.iter().filter(|a| a.0 != ac).map(|a| a.1).collect();
        let [e] = rest[..] else { return None };
        c.atoms[e].hydrogens = 0;
        let mut at = e;
        for j in 0..n {
            let mut m = c.atoms[ac].clone();
            m.hydrogens = if j + 1 == n { 3 } else { 2 };
            c.atoms.push(m);
            c.bonds.push(Bond { a: at, b: c.atoms.len() - 1, order: BondOrder::Single });
            at = c.atoms.len() - 1;
        }
    }
    crate::fallback::remove_atoms(c, &std::collections::HashSet::from([oh]));
    crate::retarget_result(&mut r, name);
    r.warnings.push("closed the lactone named after the acid".into());
    Some(r)
}
