//! `19-norpregna-4-ene` の `19-nor` などを、骨格を変えた母体の語幹に替える (`lexicon/steroid_mod.rs`)。

use super::{replace_hits, Normalized};
use crate::lexicon::steroid_mod::{register, Edit};
use crate::lexicon::{RingDef, RINGS};
use std::sync::LazyLock;

const OPS: &[&str] = &["nor", "homo", "seco", "cyclo", "aza", "oxa", "thia"];

/// 15 以上の番号と立体を持つ母体 (不飽和の語幹, 母体)
static BASES: LazyLock<Vec<(&str, &'static RingDef)>> =
    LazyLock::new(|| RINGS.iter().filter_map(|d| Some((d.unsat_stem?, d))).filter(|(_, d)| d.labels.split(' ').count() >= 15 && d.smiles.contains('@')).collect());

fn strip_greek(s: &str) -> &str {
    ["alpha", "beta", "xi"].iter().find_map(|g| s.strip_suffix(g)).unwrap_or(s)
}

/// `9beta,19` → ["9", "19"]
fn locants(s: &str) -> Option<Vec<String>> {
    s.split(',')
        .map(|x| {
            let x = strip_greek(x);
            let ring = matches!(x, "a" | "b" | "c" | "d") || x == "d(17a)";
            let num = x.bytes().next().is_some_and(|c| c.is_ascii_digit()) && x.trim_start_matches(|c: char| c.is_ascii_digit()).len() <= 1 && x.len() <= 3;
            (ring || num).then(|| if ring { x[..1].to_ascii_uppercase() } else { x.to_string() })
        })
        .collect()
}

/// 語幹の前にそのまま残す部分 (`5alpha-`, `(17alpha)-`, `4-pregnene` の `4-`)
fn keep(s: &str) -> Option<usize> {
    let t = s.strip_suffix('-')?;
    if t.ends_with(')') {
        let o = t.rfind('(')?;
        return (o == 0 || t.as_bytes()[o - 1] == b'-').then_some(o).filter(|_| t[o + 1..t.len() - 1].split(',').all(|x| x.starts_with(|c: char| c.is_ascii_digit())));
    }
    let o = t.rfind(['-', '[', '{', '(', ' ', ']', '}']).map_or(0, |i| i + 1);
    (!t[o..].is_empty() && locants(&t[o..]).is_some_and(|v| v.iter().all(|x| x.starts_with(|c: char| c.is_ascii_digit())))).then_some(o)
}

/// 変更の語 1 つ (`26,27-dinor`): (始まり, 変更)
fn op(s: &str) -> Option<(usize, Vec<Edit>)> {
    let t = s.strip_suffix('-').unwrap_or(s);
    let w = OPS.iter().find(|w| t.ends_with(**w))?;
    let t = &t[..t.len() - w.len()];
    let (t, m) = [("di", 2), ("bis", 2), ("tri", 3), ("tetra", 4)].iter().find_map(|(x, m)| Some((t.strip_suffix(x)?, *m))).unwrap_or((t, 1));
    let t = t.strip_suffix('-').unwrap_or(t);
    let mut o = t.len();
    for (i, c) in t.char_indices().rev() {
        // `d(17a)-homo`
        if matches!(c, '-' | '[' | '{' | ' ' | ']' | '}') || c == '(' && !t[i..].contains(')') {
            break;
        }
        o = i;
    }
    let v = locants(&t[o..])?;
    let pair = matches!(*w, "seco" | "cyclo");
    if v.len() != if pair { 2 * m } else { m } {
        return None;
    }
    let e = match *w {
        "nor" => v.into_iter().map(Edit::Nor).collect(),
        "homo" => v.into_iter().map(Edit::Homo).collect(),
        "seco" => v.chunks(2).map(|c| Edit::Seco(c[0].clone(), c[1].clone())).collect(),
        "cyclo" => v.chunks(2).map(|c| Edit::Cyclo(c[0].clone(), c[1].clone())).collect(),
        x => v.into_iter().map(|l| Edit::Hetero(l, match x { "aza" => "N", "oxa" => "O", _ => "S" })).collect(),
    };
    Some((o, e))
}

pub(super) fn modified_steroid(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if !lo.is_ascii() || !OPS[..if lo.contains("prosta") { OPS.len() } else { 4 }].iter().any(|w| lo.contains(w)) {
        return n;
    }
    if !BASES.iter().any(|(u, _)| lo.contains(u)) {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..lo.len() {
        let r = &lo[i..];
        let Some((u, d)) = BASES.iter().filter(|(u, _)| r.strip_prefix(u).is_some_and(|x| x.starts_with(['a', '-']))).max_by_key(|x| x.0.len()) else { continue };
        let (mut s, mut edits, mut cuts) = (i, Vec::new(), Vec::new());
        loop {
            if let Some((o, e)) = op(&lo[..s]) {
                cuts.push((o, s));
                edits.extend(e);
                s = o;
            } else if let Some(o) = keep(&lo[..s]) {
                s = o;
            } else {
                break;
            }
        }
        // ステロイドの `3-oxa-` だけの名前は構文解析器が読む (プロスタンは読まない)
        if edits.is_empty() || *u != "prost" && edits.iter().all(|e| matches!(e, Edit::Hetero(..))) {
            continue;
        }
        edits.sort_by_key(|e| match e {
            Edit::Homo(_) => 0,
            Edit::Nor(_) => 1,
            Edit::Seco(..) => 2,
            Edit::Hetero(..) => 3,
            Edit::Cyclo(..) => 4,
        });
        let Some(code) = register(d, &edits) else { continue };
        for (a, b) in cuts.into_iter().rev() {
            // `androsta` の直前に接した語は区切りのハイフンを残す
            hits.push((a, b, if b == i { code.clone() } else { String::new() }));
        }
        if !hits.iter().any(|h| h.1 == i) {
            hits.push((i, i, code));
        }
    }
    hits.sort();
    let t = n.text.clone();
    replace_hits(n, &t, hits)
}
