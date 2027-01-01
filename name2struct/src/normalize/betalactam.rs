//! `penicillanic acid`, `cephalosporanic acid` とその塩・エステルを penam / cephem の体系名に直す。

use super::*;

pub(super) fn penicillanic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("penicillan") && !lo.contains("cephalosporan") {
        return n;
    }
    // (語, 接頭の置換基と母体, 立体)
    const W: &[(&str, &str)] = &[
        ("desacetoxycephalosporan", "3-methylcephem-4-"),
        ("deacetoxycephalosporan", "3-methylcephem-4-"),
        ("desacetylcephalosporan", "3-(hydroxymethyl)cephem-4-"),
        ("deacetylcephalosporan", "3-(hydroxymethyl)cephem-4-"),
        ("cephalosporan", "3-(acetyloxymethyl)cephem-4-"),
        ("penicillan", "2,2-dimethylpenam-3-"),
    ];
    for (w, to) in W {
        let Some(i) = lo.find(w) else { continue };
        let mut k = i + w.len();
        let Some((e, x)) = [("oic acid", "carboxylic acid"), ("ic acid", "carboxylic acid"), ("oate", "carboxylate"), ("ate", "carboxylate"), ("amide", "carboxamide"), ("yl", "carbonyl"), ("oyl", "carbonyl")].iter().find(|(e, _)| lo[k..].starts_with(e)) else {
            return n;
        };
        k += e.len();
        let hy = if lo[..i].ends_with(|c: char| c.is_ascii_alphanumeric() || matches!(c, ')' | ']' | '}')) { "-" } else { "" };
        let to = format!("{hy}{to}{x}");
        // 天然の (3S): 語の頭に置く
        let mut depth = 0i32;
        let mut s = 0;
        for (j, c) in lo[..i].char_indices() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                ' ' if depth == 0 => s = j + 1,
                _ => {}
            }
        }
        let front = if *w == "penicillan" && !lo.contains("3s") && !lo.contains("3r") && !lo.contains("2s") && !lo.contains("2r") { "(3S)-" } else { "" };
        return assemble(&n, &[Piece::Src(0..s), Piece::Lit(front, s), Piece::Src(s..i), Piece::Lit(&to, i), Piece::Src(k..t.len())]);
    }
    n
}
