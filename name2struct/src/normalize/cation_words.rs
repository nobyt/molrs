//! 空白で切れた有機の陽イオン `benzyl pyridinium chloride`, `(2-chloroethyl) trimethylammonium bromide`。

use super::*;

const CATIONS: &[&str] = &["pyridinium", "ammonium", "phosphonium", "sulfonium", "imidazolium", "quinolinium", "iodonium", "morpholinium", "piperidinium", "pyrrolidinium", "thiazolium", "arsonium", "piperazinium"];
const ANIONS: &[&str] = &[
    "fluoride", "chloride", "bromide", "iodide", "hydroxide", "tetrafluoroborate", "hexafluorophosphate", "hexafluoroantimonate", "perchlorate", "tetraphenylborate", "tetraphenylborate(1-)", "tribromide", "triiodide", "dichloride", "dibromide",
    "diiodide", "cation", "ion", "triflate", "tosylate", "hydrate",
];

/// 前の語がどれも `…yl` で、後ろが単純な陰イオンのときだけつなぐ
/// (`methyl triethylammonium malonate` はエステル、`… ammonium salt` は塩)。
pub(super) fn cation_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.is_ascii() || !lo.contains("ium") || lo.contains(';') {
        return n;
    }
    let b = lo.as_bytes();
    let mut depth = 0i32;
    let mut sp = vec![];
    for (i, c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth == 0 => sp.push(i),
            _ => {}
        }
    }
    let word = |k: usize| -> (usize, usize) { (if k == 0 { 0 } else { sp[k - 1] + 1 }, sp.get(k).copied().unwrap_or(b.len())) };
    let Some(k) = (1..=sp.len()).find(|&k| {
        let (s, e) = word(k);
        let w = &lo[s..e];
        w.bytes().all(|c| c.is_ascii_lowercase()) && CATIONS.iter().any(|c| w.ends_with(c)) && (!w.starts_with("di") || w.starts_with("dimethyl") || w.starts_with("diethyl")) && !w.starts_with("bis")
    }) else {
        return n;
    };
    // `diethyl ammonium phosphate`, `butyl ammonium sulfate`: アルキルアンモニウムの塩 (前の語は 1 つだけ)
    let oxo = k == 1
        && lo[word(1).0..word(1).1] == *"ammonium"
        && k + 1 == sp.len()
        && ["phosphate", "sulfate", "sulphate", "carbonate", "bicarbonate", "phosphonate", "pyrophosphate", "acetate", "formate", "nitrate", "phthalate", "benzoate", "oxalate"].contains(&&lo[word(2).0..]);
    // `tetrabutyl phosphonium alaninate`, `dimethyl octadecyl ammonium thiosulfate`: 前の語が 2 つ以上の基なら
    // エステルの語ではなく陽イオンの一部
    let w0 = &lo[word(0).0..word(0).1];
    let bare = ["ammonium", "phosphonium", "sulfonium"].contains(&&lo[word(k).0..word(k).1]);
    let many = bare && (k > 1 || ["di", "tri", "tetra", "bis(", "bis-(", "tris(", "tris-("].iter().any(|m| w0.starts_with(m))) || lo[word(k).0..word(k).1] == *"imidazolium";
    let rest = &lo[word(k).1..];
    let oxo = oxo || many && k < sp.len() && !rest.contains("ium") && !rest.contains(" salt") && !rest.contains('-') || many && k + 1 == sp.len() && !rest.contains("ium");
    let yl = |w: &str| w.trim_end_matches([')', ']', '}']).ends_with("yl") && !w.ends_with("oyl") && !w.contains("phosph");
    if !(0..k).all(|i| yl(&lo[word(i).0..word(i).1])) || !((k + 1..=sp.len()).all(|i| ANIONS.contains(&lo[word(i).0..word(i).1].trim_matches(','))) || oxo) {
        return n;
    }
    let (cs, ce) = word(k);
    let cat = &lo[cs..ce];
    let ring = !["ammonium", "phosphonium", "sulfonium", "iodonium", "arsonium"].iter().any(|c| cat.ends_with(c));
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..k {
        let (s, e) = word(i);
        let w = &lo[s..e];
        let digit = b[s].is_ascii_digit() || w.starts_with("omega-");
        if digit && ring && i + 1 == k && w.ends_with("yl") && !w.contains('(') && w.matches(|c: char| c.is_ascii_digit()).count() == 1 && !w.starts_with('1') {
            // `4-methyl pyridinium` は環の位置、`3-hydroxybutyl pyridinium` は鎖の位置: 決めない
            return n;
        }
        // `2-chloroethyl trimethylammonium`: 括弧でくくる
        let mut d = 0;
        let dash = w.bytes().enumerate().find(|(_, c)| {
            d += i32::from(matches!(c, b'(' | b'[' | b'{')) - i32::from(matches!(c, b')' | b']' | b'}'));
            d == 0 && *c == b'-'
        });
        let multi = ["n-", "n,", "bis-", "tris-", "tri", "di", "tetra", "tert-", "sec-", "iso-"].iter().any(|m| w.starts_with(m));
        // `hexadecyl allyl ammonium`: 後の基をくくる (`hexadecylallyl` と読まない)
        let second = i > 0 && i + 1 == k && ["ammonium", "phosphonium", "sulfonium"].contains(&cat) && w.bytes().all(|c| c.is_ascii_lowercase()) && !multi;
        if !ring && !w.ends_with(')') && (digit || second || dash.is_some() && !multi && ["-methyl", "-ethyl", "-propyl"].iter().any(|x| w.ends_with(x))) {
            hits.push((s, s, "(".into()));
            if let Some((h, _)) = dash.filter(|(h, _)| !digit && b[s + h - 1] == b')') {
                hits.push((s + h, s + h + 1, String::new()));
            }
            hits.push((e, e + 1, ")".into()));
        } else if w.starts_with("n-") || w.starts_with("n,") || lo[e + 1..].starts_with("n-") || lo[e + 1..].starts_with("n,") {
            let join = if lo[e + 1..].starts_with("n-") || lo[e + 1..].starts_with("n,") { "-" } else { "" };
            hits.push((e, e + 1, join.into()));
        } else {
            hits.push((e, e + 1, String::new()));
        }
        for m in ["bis-(", "tris-("] {
            for (j, _) in w.match_indices(m) {
                hits.push((s + j + m.len() - 2, s + j + m.len() - 1, String::new()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}
