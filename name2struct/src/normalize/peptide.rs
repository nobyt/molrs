//! ペプチド (3 文字略号・アシル名の並び・p-ニトロアニリド) とアミノ酸の立体。

use crate::AfterLast;
use super::*;

/// アシル基の名前 (`alanyl`) から AA の行へ。
pub(super) fn aa_yl(stem: &str) -> String {
    match stem {
        "glycin" => "glycyl".into(),
        "tryptophan" => "tryptophyl".into(),
        "tyrosin" => "tyrosyl".into(),
        "histidin" => "histidyl".into(),
        "methionin" => "methionyl".into(),
        "selenomethionin" => "selenomethionyl".into(),
        "threonin" => "threonyl".into(),
        "prolin" => "prolyl".into(),
        "lysin" => "lysyl".into(),
        "ornithin" => "ornithyl".into(),
        "arginin" => "arginyl".into(),
        "citrullin" => "citrullyl".into(),
        "asparagin" | "glutamin" | "cystein" | "homocystein" | "selenocystein" | "selenohomocystein" => format!("{stem}yl"),
        // `L-aspartyl`, `L-glutamyl` = alpha (OPSIN と同じ)
        "aspart" | "glutam" | "gamma-glutam" | "beta-aspart" => format!("{stem}yl"),
        s if s.ends_with("in") => format!("{}yl", &s[..s.len() - 2]),
        _ => String::new(),
    }
}

/// AA の行: (語幹, L の記述子, D の記述子)
type AaRow = (&'static str, &'static str, &'static str);

/// AA の行とアシル基の名前 (アシル基の名前のない行は除く)。
fn aa_yl_rows() -> &'static [(&'static AaRow, String)] {
    static ROWS: std::sync::LazyLock<Vec<(&'static AaRow, String)>> = std::sync::LazyLock::new(|| AA.iter().map(|row| (row, aa_yl(row.0))).filter(|(_, y)| !y.is_empty()).collect());
    &ROWS
}

/// 立体の `L-`/`D-`/`DL-` と残り。
pub(super) fn aa_cfg(r: &str) -> (char, &str) {
    if let Some(x) = r.strip_prefix("DL-") {
        ('X', x)
    } else if let Some(x) = r.strip_prefix("L-") {
        ('L', x)
    } else if let Some(x) = r.strip_prefix("D-") {
        ('D', x)
    } else {
        (' ', r)
    }
}

pub(super) fn aa_desc(cfg: char, row: &(&str, &str, &str)) -> String {
    let d = match cfg {
        'L' => row.1,
        'D' => row.2,
        _ => "",
    };
    if d.is_empty() { String::new() } else { format!("({d})-") }
}

/// `(2S)-...` のような CIP の記述子で始まるか
pub(super) fn has_cip_head(r: &str) -> bool {
    r.starts_with('(') && r.find(")-").is_some_and(|e| e > 1 && r[1..e].chars().all(|c| c.is_ascii_digit() || "RSEZ,'".contains(c)))
}

/// アミノ酸の母体に続かないアシル基 `1-L-alanylpiperidine`, `N-(D-prolyl)...`: D/L を CIP の記述子に
/// (`1-[(2S)-alanyl]piperidine`)。ペプチド (`L-alanyl-L-alanine`) は `peptides` で済んでいる。
pub(super) fn aminoacyl_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        if !lead || !(t[i..].starts_with("L-") || t[i..].starts_with("D-")) {
            i += 1;
            continue;
        }
        let (cfg, r) = aa_cfg(&t[i..]);
        let off = t.len() - r.len();
        let rl = &lc[off..];
        let hit = AA.iter().find_map(|row| {
            let y = aa_yl(row.0);
            (!y.is_empty() && rl.starts_with(&y)).then(|| (aa_desc(cfg, row), y))
        });
        let Some((d, y)) = hit else {
            i += 1;
            continue;
        };
        // アシル基の後に語の文字が続けば (`alanylglycine` などは peptides の担当) 括弧で閉じる
        let end = off + y.len();
        if d.is_empty() {
            i += 1;
            continue;
        }
        // `N-[N-acetyl-L-alanyl]glycine`, `N-[N-[(phenylmethoxy)carbonyl]-L-tyrosyl]`: 括弧の最後のアシル基なら
        // 記述子は括弧の頭に (`N-[(2S)-N-acetylalanyl]`)
        if matches!(b.get(end), Some(b')' | b']' | b'}')) && i > 0 && b[i - 1] == b'-' {
            let mut depth = 0i32;
            let mut bs = None;
            for k in (0..i).rev() {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => {
                        bs = Some(k + 1);
                        break;
                    }
                    b'(' | b'[' | b'{' => depth -= 1,
                    b' ' | b';' if depth == 0 => break,
                    _ => {}
                }
            }
            if let Some(bs) = bs.filter(|&bs| bs < i - 1 && !t[bs..].starts_with('(') || bs < i - 1 && b[bs] == b'(' && !has_cip_head(&t[bs..])) {
                let head = &t[bs..i - 1];
                let glue = if head.ends_with(|c: char| c.is_ascii_digit() || c == '\'') { "-" } else { "" };
                // 入れ子 (`N-(1-(1-(...)-L-prolyl)-L-prolyl)`) は 1 つずつ直す
                let lit = format!("{d}{head}{glue}{}", &t[off..end]);
                let pieces = [Piece::Src(0..bs), Piece::Lit(&lit, bs), Piece::Src(end..t.len())];
                return aminoacyl_config(assemble(&n, &pieces));
            }
        }
        // `N-(4-chloro-D-phenylalanyl)`, `3-methyl-L-valyl`: 前の置換接頭語 1 つ (括弧の頭から) も中に入れる
        let mut st = i;
        let mut pre = String::new();
        if i >= 2 && b[i - 1] == b'-' {
            let ps = t[..i - 1].after_last(|c: char| !(c.is_ascii_alphanumeric() || c == ',' || c == '\'' || c == '-'));
            let chunk = &t[ps..i - 1];
            let head_ok = ps == 0 || matches!(b[ps - 1], b'(' | b'[' | b'{' | b' ');
            let shape = chunk.split_once('-').is_some_and(|(l, w)| {
                !l.is_empty()
                    && l.split(',').all(|x| x.chars().next().is_some_and(|c| c.is_ascii_digit()) && x.chars().all(|c| c.is_ascii_alphanumeric() || c == '\''))
                    && w.len() >= 4
                    && w.bytes().all(|c| c.is_ascii_lowercase())
                    && ["chloro", "fluoro", "bromo", "iodo", "methyl", "ethyl", "hydroxy", "nitro", "amino", "methoxy", "cyano"].iter().any(|x| w.ends_with(x))
            });
            if head_ok && shape {
                st = ps;
                pre = chunk.to_string();
            }
        }
        hits.push((st, end, format!("[{}{}{}]", d, pre, &t[off..end])));
        i = end;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (st, en, lit) in &hits {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(lit, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 略号の環の置換基 (`Phe(4-Cl)` の `Cl`, `Bn(3-OMe)` の `OMe`) の接頭語名
fn ring_group(g: &str) -> Option<&'static str> {
    Some(match g {
        "Cl" => "chloro",
        "F" => "fluoro",
        "Br" => "bromo",
        "I" => "iodo",
        "NO2" => "nitro",
        "Me" => "methyl",
        "OMe" => "methoxy",
        "OEt" => "ethoxy",
        "NH2" => "amino",
        "CN" => "cyano",
        "OH" => "hydroxy",
        "CF3" => "(trifluoromethyl)",
        "OCF3" => "(trifluoromethoxy)",
        "tBu" => "tert-butyl",
        "iPr" => "(propan-2-yl)",
        "Ph" => "phenyl",
        "Et" => "ethyl",
        "Ac" => "acetyl",
        "vinyl" => "ethenyl",
        "ethynyl" => "ethynyl",
        "CO2H" => "carboxy",
        "SMe" => "(methylsulfanyl)",
        _ => return None,
    })
}

/// 環の置換基の略号 `4-Cl`, `3,5-diI`, `2,6-diCF3` → `4-chloro`, `3,5-diiodo`, `2,6-bis(trifluoromethyl)`
fn ring_spec(spec: &str) -> Option<String> {
    // 別々の基 `2-OH,3-Me` → `2-hydroxy-3-methyl`
    if spec.contains(',') && spec.split(',').all(|p| p.contains('-')) {
        return spec.split(',').map(ring_spec).collect::<Option<Vec<_>>>().map(|v| v.join("-"));
    }
    let (locs, grp) = spec.split_once('-')?;
    if locs.is_empty() || !locs.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_digit()) {
        return None;
    }
    let k = locs.split(',').count();
    let (mult, g) = match k {
        1 => ("", grp),
        2 => ("di", grp.strip_prefix("di").unwrap_or(grp)),
        3 => ("tri", grp.strip_prefix("tri").unwrap_or(grp)),
        _ => return None,
    };
    let gname = ring_group(g)?;
    let mult = if gname.starts_with('(') && !mult.is_empty() { if k == 2 { "bis" } else { "tris" } } else { mult };
    Some(format!("{locs}-{mult}{gname}"))
}

/// ペプトイド・N-置換残基の窒素の置換基 `N(Bn(3-Me))Phe`, `N(Mes)Gly`, `N(Ph(4-F))Gly`, `N(EtPh)Abu` の中身
fn n_substituent(s: &str) -> Option<String> {
    let simple = match s {
        "Me" => "methyl",
        "Et" => "ethyl",
        "Pr" => "propyl",
        "Bu" => "butyl",
        "iPr" => "(propan-2-yl)",
        "iBu" => "(2-methylpropyl)",
        "sBu" => "(butan-2-yl)",
        "tBu" => "tert-butyl",
        "cPr" => "cyclopropyl",
        "cBu" => "cyclobutyl",
        "cPent" => "cyclopentyl",
        "cHex" => "cyclohexyl",
        "allyl" => "(prop-2-en-1-yl)",
        "ethynyl" => "ethynyl",
        // `N(Acn)` (PubChem: シアノメチル)
        "Acn" => "(cyanomethyl)",
        "pentyl" | "hexyl" | "heptyl" | "octyl" => s,
        "Bn" | "Bzl" => "benzyl",
        "Ph" => "phenyl",
        "Mbzl" => "[(4-methylphenyl)methyl]",
        "Mob" => "[(4-methoxyphenyl)methyl]",
        "EtPh" => "(2-phenylethyl)",
        "EtOH" => "(2-hydroxyethyl)",
        "Mes" => "(methanesulfonyl)",
        "Bes" => "(benzenesulfonyl)",
        "Tos" => "(4-methylbenzenesulfonyl)",
        "SO2NMe2" => "(dimethylsulfamoyl)",
        "SO2Et" => "(ethanesulfonyl)",
        _ => "",
    };
    if !simple.is_empty() {
        return Some(simple.to_string());
    }
    let (base, spec) = s.strip_suffix(')')?.split_once('(')?;
    let r = ring_spec(spec)?;
    match base {
        "Ph" => Some(format!("({r}phenyl)")),
        "Bn" => Some(format!("[({r}phenyl)methyl]")),
        _ => None,
    }
}

/// 慣用名のない残基の `{I}` に入れる、アミノ基の置換基の並び `(acyl)(3-methylbenzyl)`
fn amino_subs(inner: Option<&str>, subs: &[String]) -> String {
    inner.map(|i| format!("({i})")).into_iter().chain(subs.iter().map(|x| if x.starts_with(['(', '[']) { x.clone() } else { format!("({x})") })).collect()
}

/// 3 文字略号のペプチド `H-Ser-Met-Val-Tyr-OH`, `H-DL-Val-DL-Leu-OH`, `H-Val-Arg-Lys-Gly-Tyr-NH2` を
/// `L-seryl-L-methionyl-L-valyl-L-tyrosine` にする (略号だけなら L、`DL-`・`xi` は立体なし)。
pub(super) fn three_letter_peptide(n: Normalized) -> Normalized {
    // (三文字記号, アシル名, 母体名, キラルか)。`{c}` は L-/D-/DL- の位置
    const CODES: &[(&str, &str, &str, bool)] = &[
        ("Ala", "{c}alanyl", "{c}alanine", true),
        ("Arg", "{c}arginyl", "{c}arginine", true),
        ("Asn", "{c}asparaginyl", "{c}asparagine", true),
        ("Asp", "{c}aspartyl", "{c}aspartic acid", true),
        ("Cys", "{c}cysteinyl", "{c}cysteine", true),
        ("Gln", "{c}glutaminyl", "{c}glutamine", true),
        ("Glu", "{c}glutamyl", "{c}glutamic acid", true),
        ("Gly", "glycyl", "glycine", false),
        ("His", "{c}histidyl", "{c}histidine", true),
        ("Ile", "{c}isoleucyl", "{c}isoleucine", true),
        ("Leu", "{c}leucyl", "{c}leucine", true),
        ("Lys", "{c}lysyl", "{c}lysine", true),
        ("Met", "{c}methionyl", "{c}methionine", true),
        ("Phe", "{c}phenylalanyl", "{c}phenylalanine", true),
        ("Pro", "{c}prolyl", "{c}proline", true),
        ("Ser", "{c}seryl", "{c}serine", true),
        ("Thr", "{c}threonyl", "{c}threonine", true),
        ("Trp", "{c}tryptophyl", "{c}tryptophan", true),
        ("Tyr", "{c}tyrosyl", "{c}tyrosine", true),
        ("Val", "{c}valyl", "{c}valine", true),
        // 非標準の残基
        ("Nle", "{c}norleucyl", "{c}norleucine", true),
        ("Nva", "{c}norvalyl", "{c}norvaline", true),
        ("Orn", "{c}ornithyl", "{c}ornithine", true),
        ("Cit", "{c}citrullyl", "{c}citrulline", true),
        ("Cha", "3-cyclohexyl-{c}alanyl", "3-cyclohexyl-{c}alanine", true),
        ("Aib", "2-methylalanyl", "2-methylalanine", false),
        ("Sar", "sarcosyl", "sarcosine", false),
        ("Tle", "3-methyl-{c}valyl", "3-methyl-{c}valine", true),
        ("Nal", "3-(naphthalen-2-yl)-{c}alanyl", "3-(naphthalen-2-yl)-{c}alanine", true),
        ("2Nal", "3-(naphthalen-2-yl)-{c}alanyl", "3-(naphthalen-2-yl)-{c}alanine", true),
        ("1Nal", "3-(naphthalen-1-yl)-{c}alanyl", "3-(naphthalen-1-yl)-{c}alanine", true),
        ("2Thi", "3-(thiophen-2-yl)-{c}alanyl", "3-(thiophen-2-yl)-{c}alanine", true),
        ("3Pal", "3-(pyridin-3-yl)-{c}alanyl", "3-(pyridin-3-yl)-{c}alanine", true),
        ("Bpa", "4-benzoyl-{c}phenylalanyl", "4-benzoyl-{c}phenylalanine", true),
        ("betaAla", "beta-alanyl", "beta-alanine", false),
        ("bAla", "beta-alanyl", "beta-alanine", false),
        ("βAla", "beta-alanyl", "beta-alanine", false),
        ("gGlu", "{c}gamma-glutamyl", "", true),
        ("Pyr", "5-oxo-{c}prolyl", "", true),
        ("pGlu", "5-oxo-{c}prolyl", "", true),
        ("Glp", "5-oxo-{c}prolyl", "", true),
        // 側鎖の保護基 (`Ser(tBu)` は下で `Ser~tBu` にしてから引く)
        ("Ser~tBu", "O-tert-butyl-{c}seryl", "O-tert-butyl-{c}serine", true),
        ("Thr~tBu", "O-tert-butyl-{c}threonyl", "O-tert-butyl-{c}threonine", true),
        ("Tyr~tBu", "O-tert-butyl-{c}tyrosyl", "O-tert-butyl-{c}tyrosine", true),
        ("Ser~Bzl", "O-benzyl-{c}seryl", "O-benzyl-{c}serine", true),
        ("Thr~Bzl", "O-benzyl-{c}threonyl", "O-benzyl-{c}threonine", true),
        ("Tyr~Bzl", "O-benzyl-{c}tyrosyl", "O-benzyl-{c}tyrosine", true),
        ("Ser~Me", "O-methyl-{c}seryl", "O-methyl-{c}serine", true),
        ("Thr~Me", "O-methyl-{c}threonyl", "O-methyl-{c}threonine", true),
        ("Tyr~Me", "O-methyl-{c}tyrosyl", "O-methyl-{c}tyrosine", true),
        ("Cys~Trt", "S-trityl-{c}cysteinyl", "S-trityl-{c}cysteine", true),
        ("Cys~Bzl", "S-benzyl-{c}cysteinyl", "S-benzyl-{c}cysteine", true),
        ("Cys~Acm", "S-(acetamidomethyl)-{c}cysteinyl", "S-(acetamidomethyl)-{c}cysteine", true),
        ("Cys~Me", "S-methyl-{c}cysteinyl", "S-methyl-{c}cysteine", true),
        ("Cys~tBu", "S-tert-butyl-{c}cysteinyl", "S-tert-butyl-{c}cysteine", true),
        ("Ser~Ac", "O-acetyl-{c}seryl", "O-acetyl-{c}serine", true),
        ("Thr~Ac", "O-acetyl-{c}threonyl", "O-acetyl-{c}threonine", true),
        ("Tyr~Ac", "O-acetyl-{c}tyrosyl", "O-acetyl-{c}tyrosine", true),
        ("Cys~Ac", "S-acetyl-{c}cysteinyl", "S-acetyl-{c}cysteine", true),
        ("Lys~Boc", "N6-(tert-butoxycarbonyl)-{c}lysyl", "N6-(tert-butoxycarbonyl)-{c}lysine", true),
        ("Lys~Z", "N6-[(benzyloxy)carbonyl]-{c}lysyl", "N6-[(benzyloxy)carbonyl]-{c}lysine", true),
        ("Lys~Ac", "N6-acetyl-{c}lysyl", "N6-acetyl-{c}lysine", true),
        ("Lys~Fmoc", "N6-[(9H-fluoren-9-ylmethoxy)carbonyl]-{c}lysyl", "N6-[(9H-fluoren-9-ylmethoxy)carbonyl]-{c}lysine", true),
        ("Orn~Boc", "N5-(tert-butoxycarbonyl)-{c}ornithyl", "N5-(tert-butoxycarbonyl)-{c}ornithine", true),
        ("Orn~Z", "N5-[(benzyloxy)carbonyl]-{c}ornithyl", "N5-[(benzyloxy)carbonyl]-{c}ornithine", true),
    ];
    // 慣用名のない残基: (記号, N 末端のアシル, 他の残基が付いたアシル, 母体の語幹, 語尾の型, L の記述子, D の記述子)
    // `{I}` は前の残基のアシル (`(L-alanyl)`), `{J}` は括弧なし。語尾の型 0: -anoic acid, 1: -carboxylic acid, 2: -acetic acid
    const SYS: &[(&str, &str, &str, &str, u8, &str, &str)] = &[
        ("Abu", "2-aminobutanoyl", "2-[{I}amino]butanoyl", "2-[{I}amino]butan", 0, "(2S)-", "(2R)-"),
        ("hPhe", "2-amino-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutan", 0, "(2S)-", "(2R)-"),
        ("Hph", "2-amino-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutan", 0, "(2S)-", "(2R)-"),
        ("Dab", "2,4-diaminobutanoyl", "4-amino-2-[{I}amino]butanoyl", "4-amino-2-[{I}amino]butan", 0, "(2S)-", "(2R)-"),
        ("Dap", "2,3-diaminopropanoyl", "3-amino-2-[{I}amino]propanoyl", "3-amino-2-[{I}amino]propan", 0, "(2S)-", "(2R)-"),
        ("Dpr", "2,3-diaminopropanoyl", "3-amino-2-[{I}amino]propanoyl", "3-amino-2-[{I}amino]propan", 0, "(2S)-", "(2R)-"),
        // penicillamine: L は CIP で R (3 位の S が順位を変える)
        ("Pen", "2-amino-3-methyl-3-sulfanylbutanoyl", "3-methyl-2-[{I}amino]-3-sulfanylbutanoyl", "3-methyl-2-[{I}amino]-3-sulfanylbutan", 0, "(2R)-", "(2S)-"),
        ("Phg", "2-amino-2-phenylacetyl", "2-[{I}amino]-2-phenylacetyl", "2-[{I}amino]-2-phenylacet", 2, "(2S)-", "(2R)-"),
        ("aThr", "2-amino-3-hydroxybutanoyl", "3-hydroxy-2-[{I}amino]butanoyl", "3-hydroxy-2-[{I}amino]butan", 0, "(2S,3S)-", "(2R,3R)-"),
        ("aIle", "2-amino-3-methylpentanoyl", "3-methyl-2-[{I}amino]pentanoyl", "3-methyl-2-[{I}amino]pentan", 0, "(2S,3R)-", "(2R,3S)-"),
        ("Ac3c", "1-aminocyclopropane-1-carbonyl", "1-[{I}amino]cyclopropane-1-carbonyl", "1-[{I}amino]cyclopropane-1-carbox", 1, "", ""),
        ("Ac4c", "1-aminocyclobutane-1-carbonyl", "1-[{I}amino]cyclobutane-1-carbonyl", "1-[{I}amino]cyclobutane-1-carbox", 1, "", ""),
        ("Ac5c", "1-aminocyclopentane-1-carbonyl", "1-[{I}amino]cyclopentane-1-carbonyl", "1-[{I}amino]cyclopentane-1-carbox", 1, "", ""),
        ("Ac6c", "1-aminocyclohexane-1-carbonyl", "1-[{I}amino]cyclohexane-1-carbonyl", "1-[{I}amino]cyclohexane-1-carbox", 1, "", ""),
        ("Hyp", "4-hydroxypyrrolidine-2-carbonyl", "1-[{J}]-4-hydroxypyrrolidine-2-carbonyl", "1-[{J}]-4-hydroxypyrrolidine-2-carbox", 1, "(2S,4R)-", ""),
    ];
    // N 末端の保護基
    const CAPS: &[(&str, &str, &str)] = &[
        ("H", "", ""),
        ("Ac", "N-acetyl-", "acetyl"),
        ("Boc", "N-(tert-butoxycarbonyl)-", "tert-butoxycarbonyl"),
        ("Z", "N-[(benzyloxy)carbonyl]-", "(benzyloxy)carbonyl"),
        ("Cbz", "N-[(benzyloxy)carbonyl]-", "(benzyloxy)carbonyl"),
        ("Fmoc", "N-[(9H-fluoren-9-ylmethoxy)carbonyl]-", "(9H-fluoren-9-ylmethoxy)carbonyl"),
        ("BOC", "N-(tert-butoxycarbonyl)-", "tert-butoxycarbonyl"),
        ("Suc", "N-(3-carboxypropanoyl)-", "3-carboxypropanoyl"),
        ("Bz", "N-benzoyl-", "benzoyl"),
        ("Tos", "N-(4-methylbenzenesulfonyl)-", "4-methylbenzenesulfonyl"),
        ("Ts", "N-(4-methylbenzenesulfonyl)-", "4-methylbenzenesulfonyl"),
        ("Trt", "N-trityl-", "trityl"),
        ("Bes", "N-(benzenesulfonyl)-", "benzenesulfonyl"),
        ("Mes", "N-(methanesulfonyl)-", "methanesulfonyl"),
        ("Me2NSO2", "N-(dimethylsulfamoyl)-", "dimethylsulfamoyl"),
        // 括弧の付いた保護基 (`Bes(4-Cl)`, `deamino-Phg(3,5-diMe)`) の場所 (中身は dyn_cap)
        ("~dyn", "", ""),
        // `deamino-Cys` (N 末端の 3-sulfanylpropanoyl; 下で `deamino~Cys` にする)
        ("deamino~Cys", "N-(3-sulfanylpropanoyl)-", "3-sulfanylpropanoyl"),
    ];
    // C 末端: (記号, 前に付ける語, 母体の語尾の形)
    // 0 = 酸, 1 = アミド, 2 = エステル (`methyl ...ate`), 3 = N-メチルアミド, 4 = ヒドラジド
    const ENDS: &[(&str, &str, u8)] = &[
        ("OH", "", 0),
        ("NH2", "", 1),
        ("OMe", "methyl ", 2),
        ("OEt", "ethyl ", 2),
        ("OBzl", "benzyl ", 2),
        ("OBn", "benzyl ", 2),
        ("OtBu", "tert-butyl ", 2),
        ("OCH3", "methyl ", 2),
        ("NHMe", "N-methyl-", 3),
        ("NHEt", "N-ethyl-", 3),
        ("NHPr", "N-propyl-", 3),
        ("NHiPr", "N-(propan-2-yl)-", 3),
        ("NHBu", "N-butyl-", 3),
        ("NHiBu", "N-(2-methylpropyl)-", 3),
        ("NHtBu", "N-tert-butyl-", 3),
        ("NHcPent", "N-cyclopentyl-", 3),
        ("NHcHex", "N-cyclohexyl-", 3),
        ("NHBn", "N-benzyl-", 3),
        ("NHPh", "N-phenyl-", 3),
        ("pNA", "N-(4-nitrophenyl)-", 3),
        ("AMC", "N-(4-methyl-2-oxo-2H-chromen-7-yl)-", 3),
        ("MNA", "N-(4-methoxynaphthalen-2-yl)-", 3),
        ("NHNH2", "", 4),
    ];
    // 塩・溶媒の後置 (`.TFA`, `-hydrochloride`, ` acetate`): 別の成分に
    const SALTS: &[(&str, &str)] = &[
        ("TFA", "2,2,2-trifluoroacetic acid"),
        ("HCl", "chlorane"),
        ("hydrochloride", "chlorane"),
        ("HBr", "bromane"),
        ("H2O", "oxidane"),
        ("acetate", "acetic acid"),
        ("AcOH", "acetic acid"),
        ("CH3CO2H", "acetic acid"),
    ];
    let full = n.text.clone();
    let mut salt = "";
    let mut t = full.clone();
    for &(k, v) in SALTS {
        for sep in ['.', '-', ' '] {
            if let Some(x) = full.strip_suffix(k).and_then(|x| x.strip_suffix(sep)) {
                if !x.contains([' ', '.']) {
                    t = x.to_string();
                    salt = v;
                }
            }
        }
    }
    // N 末端の保護基で括弧の付くもの: `Bes(4-Cl)-` (置換ベンゼンスルホニル) と、`Ph(2,5-diMe)-`
    // (アリール: 最初の残基の N の置換基)
    let mut dyn_cap: Option<(String, String)> = None;
    let mut first_sub: Option<String> = None;
    // `deamino-Phg` = phenylacetyl, `deamino-Phe` = 3-phenylpropanoyl, `deamino-Gly` = acetyl (環の置換基も)
    for (base, stem) in [("deamino-Phg", "2-{}acetyl"), ("deamino-Phe", "3-{}propanoyl"), ("deamino-Gly", "")] {
        let Some(rest) = t.strip_prefix(base) else { continue };
        let (aryl, rest) = if let Some(r) = rest.strip_prefix('-') {
            ("phenyl".to_string(), r.to_string())
        } else if let Some(r) = rest.strip_prefix('(').filter(|_| !stem.is_empty()) {
            let Some((spec, r)) = r.split_once(")-") else { return n };
            let Some(sp) = ring_spec(spec) else { return n };
            (format!("({sp}phenyl)"), r.to_string())
        } else {
            return n;
        };
        let acyl = if stem.is_empty() { "acetyl".to_string() } else { stem.replace("{}", &aryl) };
        dyn_cap = Some((format!("N-[{acyl}]-"), acyl));
        t = format!("~dyn-{rest}");
        break;
    }
    // ハイフンを含む・略号でない保護基 (`fur-2-oyl-`, `naphth-1-yl-`): (前置, アシル (空なら置換基), 置換基)
    const WORD_CAPS: &[(&str, &str, &str)] = &[
        ("1,3-benzodioxol-5-yl-", "", "(2H-1,3-benzodioxol-5-yl)"),
        ("naphth-1-yl-", "", "(naphthalen-1-yl)"),
        ("naphth-2-yl-", "", "(naphthalen-2-yl)"),
        ("Me-", "", "methyl"),
        ("iPr-", "", "(propan-2-yl)"),
        ("Bn-", "", "benzyl"),
        ("Mob-", "", "[(4-methoxyphenyl)methyl]"),
        ("fur-2-oyl-", "furan-2-carbonyl", ""),
        ("then-2-oyl-", "thiophene-2-carbonyl", ""),
        ("naphth-2-ylsulfonyl-", "naphthalene-2-sulfonyl", ""),
        ("naphth-1-ylsulfonyl-", "naphthalene-1-sulfonyl", ""),
        ("1,2,3-thiadiazole-4-carbonyl-", "1,2,3-thiadiazole-4-carbonyl", ""),
        ("For-", "formyl", ""),
        ("ClAc-", "chloroacetyl", ""),
        ("BrAc-", "bromoacetyl", ""),
        ("Tfa-", "trifluoroacetyl", ""),
        ("H2NCO-", "carbamoyl", ""),
        ("HOCO-", "carboxy", ""),
        ("palmitoyl-", "hexadecanoyl", ""),
        ("myristoyl-", "tetradecanoyl", ""),
        ("stearoyl-", "octadecanoyl", ""),
        ("pyrazinoyl-", "pyrazine-2-carbonyl", ""),
        ("nicotinoyl-", "pyridine-3-carbonyl", ""),
        ("isobutyryl-", "2-methylpropanoyl", ""),
        ("propionyl-", "propanoyl", ""),
        // 前の書き換えの後の形 (`naphth-` → `naphthalen-`, `myristoyl` → `tetradecanoyl`)
        ("naphthalen-1-yl-", "", "(naphthalen-1-yl)"),
        ("naphthalen-2-yl-", "", "(naphthalen-2-yl)"),
        ("naphthalen-2-ylsulfonyl-", "naphthalene-2-sulfonyl", ""),
        ("naphthalen-1-ylsulfonyl-", "naphthalene-1-sulfonyl", ""),
        ("hexadecanoyl-", "hexadecanoyl", ""),
        ("tetradecanoyl-", "tetradecanoyl", ""),
        ("octadecanoyl-", "octadecanoyl", ""),
    ];
    if dyn_cap.is_none() {
        if let Some(&(pre, acyl, sub)) = WORD_CAPS.iter().find(|c| t.starts_with(c.0)) {
            let rest = t[pre.len()..].to_string();
            if acyl.is_empty() {
                first_sub = Some(sub.to_string());
                t = rest;
            } else {
                dyn_cap = Some((format!("N-({acyl})-"), acyl.to_string()));
                t = format!("~dyn-{rest}");
            }
        }
    }
    for base in ["Bes(", "Bz(", "Bn(", "Ph(", "Ph-"] {
        if dyn_cap.is_some() || first_sub.is_some() || !t.starts_with(base) {
            continue;
        }
        let (tok, rest) = if base == "Ph-" {
            ("Ph".to_string(), t[3..].to_string())
        } else {
            let Some(cl) = t.find(")-") else { return n };
            (t[..cl + 1].to_string(), t[cl + 2..].to_string())
        };
        if tok == "Ph" {
            first_sub = Some("phenyl".into());
        } else {
            let spec = &tok[base.len()..tok.len() - 1];
            let Some(r) = ring_spec(spec) else { return n };
            match base {
                "Bes(" => dyn_cap = Some((format!("N-({r}benzenesulfonyl)-"), format!("{r}benzenesulfonyl"))),
                "Bz(" => dyn_cap = Some((format!("N-({r}benzoyl)-"), format!("{r}benzoyl"))),
                "Bn(" => first_sub = Some(format!("[({r}phenyl)methyl]")),
                _ => first_sub = Some(format!("({r}phenyl)")),
            }
        }
        t = format!("{}{rest}", if dyn_cap.is_some() { "~dyn-" } else { "" });
        break;
    }
    // `nTyr` (PubChem: nor-tyrosine = 4-ヒドロキシフェニルグリシン)、`nTyr(3-Me)`
    if t.contains("nTyr") {
        t = t.replace("nTyr(", "Phg(4-OH,").replace("nTyr", "Phg(4-OH)");
    }
    // `N(Me)Phe`, `N(Bn(3-Me))Phe`, `N(Mes)Gly`: 残基の N の置換基 (括弧を外して `NQ<番号>Q` の印にする)
    let mut subtab: Vec<String> = Vec::new();
    let mut from = 0;
    while let Some(off) = t[from..].find("N(") {
        let i = from + off;
        if i > 0 && t.as_bytes()[i - 1] != b'-' {
            from = i + 2;
            continue;
        }
        let b = t.as_bytes();
        let (mut d, mut q) = (0i32, i + 1);
        while q < b.len() {
            match b[q] {
                b'(' => d += 1,
                b')' => {
                    d -= 1;
                    if d == 0 {
                        break;
                    }
                }
                _ => {}
            }
            q += 1;
        }
        if q >= b.len() || !b.get(q + 1).is_some_and(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'x') {
            from = i + 2;
            continue;
        }
        let Some(name) = n_substituent(&t[i + 2..q]) else { return n };
        let mark = format!("NQ{}Q", subtab.len());
        subtab.push(name);
        t = format!("{}{mark}{}", &t[..i], &t[q + 1..]);
        from = i + mark.len();
    }
    if let Some(r) = t.strip_prefix("deamino-Cys-") {
        t = format!("deamino~Cys-{r}");
    }
    // 環の置換基 `Phe(4-Cl)`, `Tyr(3,5-diI)`, `Trp(5-F)` → `Phe@4^Cl`, `Tyr@3%5^diI`
    for aa in ["Phe", "Tyr", "Trp", "Phg"] {
        let open = format!("{aa}(");
        let mut from = 0;
        while let Some(off) = t[from..].find(&open) {
            let i = from + off;
            let st = i + open.len();
            let Some(cl) = t[st..].find(')') else { break };
            let inner = t[st..st + cl].to_string();
            let ok = !inner.contains(['(', '^', '%']) && ring_spec(&inner).is_some();
            if !ok {
                from = st;
                continue;
            }
            let enc = format!("{aa}@{}", inner.replace('-', "^").replace(',', "%"));
            t = format!("{}{}{}", &t[..i], enc, &t[st + cl + 1..]);
            from = i + enc.len();
        }
    }
    for (aa, pg) in [
        ("Ser", "tBu"), ("Thr", "tBu"), ("Tyr", "tBu"), ("Cys", "tBu"),
        ("Ser", "Bzl"), ("Thr", "Bzl"), ("Tyr", "Bzl"), ("Cys", "Bzl"),
        ("Ser", "Bn"), ("Thr", "Bn"), ("Tyr", "Bn"), ("Cys", "Bn"),
        ("Ser", "Me"), ("Thr", "Me"), ("Tyr", "Me"), ("Cys", "Me"),
        ("Ser", "Ac"), ("Thr", "Ac"), ("Tyr", "Ac"), ("Cys", "Ac"),
        ("Cys", "Trt"), ("Cys", "Acm"),
        ("Lys", "Boc"), ("Lys", "Z"), ("Lys", "Cbz"), ("Lys", "Ac"), ("Lys", "Fmoc"), ("Orn", "Boc"), ("Orn", "Z"), ("Orn", "Cbz"),
    ] {
        let pg2 = match pg {
            "Bn" => "Bzl",
            "Cbz" => "Z",
            x => x,
        };
        // PubChem は側鎖の基を `Lys(Cbz)(Cbz)` と 2 度書くことがある (1 つ)
        t = t.replace(&format!("{aa}({pg})({pg})"), &format!("{aa}({pg})"));
        t = t.replace(&format!("{aa}({pg})"), &format!("{aa}~{pg2}"));
    }
    // C 末端の置換アニリド・ベンジルアミド `-NHPh(2-Me)`, `-NHPh(2,6-diMe)`, `-NHBn(4-OMe)` (Ugi 反応のライブラリ)
    let mut dyn_end = String::new();
    for (k, pat) in [("NHPh(", "N-({}phenyl)-"), ("NHBn(", "N-[({}phenyl)methyl]-")] {
        let Some(i) = t.rfind(&format!("-{k}")) else { continue };
        let Some(spec) = t[i + 1 + k.len()..].strip_suffix(')') else { continue };
        let Some(sp) = ring_spec(spec) else { continue };
        dyn_end = pat.replace("{}", &sp);
        t = format!("{}-~end", &t[..i]);
        break;
    }
    if t.contains([' ', ',', '(', '[', '.']) || !t.contains('-') {
        return n;
    }
    let mut toks: Vec<&str> = t.split('-').collect();
    let mut cap = (String::new(), String::new(), String::new());
    if let Some(&c) = CAPS.iter().find(|c| c.0 == toks[0]) {
        cap = (c.0.to_string(), c.1.to_string(), c.2.to_string());
        if let Some((pre, inner)) = &dyn_cap {
            cap = (c.0.to_string(), pre.clone(), inner.clone());
        }
        toks.remove(0);
    } else if dyn_cap.is_some() {
        return n;
    }
    let mut end = ("", "", 0u8);
    if let Some(&e) = toks.last().and_then(|l| ENDS.iter().find(|e| e.0 == *l)) {
        end = e;
        toks.pop();
    } else if !dyn_end.is_empty() && toks.last() == Some(&"~end") {
        end = ("~end", dyn_end.as_str(), 3);
        toks.pop();
    }
    let explicit = !cap.0.is_empty() || !end.0.is_empty();
    // 残基: 慣用名のもの (アシル名, 母体名) と、慣用名のないもの (SYS の行と記述子)
    enum Res {
        Trivial(String, String),
        // (行, 記述子, 環の置換基 `Phg(2-Me)` の `2-methyl`)
        Sys(&'static (&'static str, &'static str, &'static str, &'static str, u8, &'static str, &'static str), &'static str, Option<String>),
    }
    let mut res: Vec<Res> = Vec::new();
    // 残基ごとの N の置換基 (`N-methyl`, `N-(3-methylbenzyl)`)
    let mut nme: Vec<Vec<String>> = Vec::new();
    let mut cfg = "L-";
    let mut set = false;
    for tok in toks {
        match tok {
            "D" | "L" | "DL" => {
                cfg = match tok {
                    "D" => "D-",
                    "L" => "L-",
                    _ => "DL-",
                };
                set = true;
            }
            _ => {
                let mut subs: Vec<String> = Vec::new();
                if nme.is_empty() {
                    subs.extend(first_sub.take());
                }
                let tok = match tok.strip_prefix("NQ").and_then(|x| x.split_once('Q')) {
                    Some((k, x)) if !x.is_empty() => {
                        let Some(name) = k.parse::<usize>().ok().and_then(|k| subtab.get(k)) else { return n };
                        subs.push(name.clone());
                        x
                    }
                    _ => tok,
                };
                nme.push(subs);
                // `DVal`, `DAla` (D- を詰めたもの), `xiIle`
                let (c, code) = if let Some(x) = tok.strip_prefix("xi") {
                    ("DL-", x)
                } else if let Some(x) = tok.strip_prefix('D').filter(|x| x.len() >= 3 && x.starts_with(|c: char| c.is_ascii_uppercase())) {
                    ("D-", x)
                } else {
                    (cfg, tok)
                };
                if let Some(row) = SYS.iter().find(|r| r.0 == code) {
                    let d = match c {
                        "L-" => row.5,
                        "D-" => row.6,
                        _ => "",
                    };
                    // 記述子のない (アキラルな) 残基のほかは、D/L の記述子が要る
                    if d.is_empty() && c != "DL-" && !row.5.is_empty() {
                        return n;
                    }
                    res.push(Res::Sys(row, d, None));
                } else if let Some((aa, enc)) = code.split_once('@') {
                    // 環の置換基付きの Phe/Tyr/Trp/Phg
                    let Some(spec) = ring_spec(&enc.replace('^', "-").replace('%', ",")) else { return n };
                    if aa == "Phg" {
                        let Some(row) = SYS.iter().find(|r| r.0 == "Phg") else { return n };
                        let d = match c {
                            "L-" => row.5,
                            "D-" => row.6,
                            _ => "",
                        };
                        res.push(Res::Sys(row, d, Some(spec)));
                        cfg = "L-";
                        set = false;
                        continue;
                    }
                    let stem = match aa {
                        "Phe" => ("phenylalanyl", "phenylalanine"),
                        "Tyr" => ("tyrosyl", "tyrosine"),
                        _ => ("tryptophyl", "tryptophan"),
                    };
                    let c = if c != "DL-" { c } else { "" };
                    res.push(Res::Trivial(format!("{spec}-{c}{}", stem.0), format!("{spec}-{c}{}", stem.1)));
                } else {
                    let Some(&(_, yl, parent, chiral)) = CODES.iter().find(|r| r.0 == code) else { return n };
                    // DL- は立体を書かない形と同じ (入れ子の中の `3-cyclohexyl-DL-alanyl` は読めない)
                    let c = if chiral && c != "DL-" { c } else { "" };
                    res.push(Res::Trivial(yl.replace("{c}", c), parent.replace("{c}", c)));
                }
                cfg = "L-";
                set = false;
            }
        }
    }
    // 記号だけの並び (`Val-Tyr-Val`, `His-Val`) は 2 残基以上 (どの語も略号のときだけここまで来る)
    // 1 残基は `Ac-Ala-NH2`, `H-Thr-OH` (保護基と末端の両方)、`Boc-Trp` (H 以外の保護基)
    let _ = explicit;
    let single_ok = res.len() == 1 && (!cap.0.is_empty() && !end.0.is_empty() || !cap.1.is_empty());
    if set || res.is_empty() || res.len() < 2 && !single_ok {
        return n;
    }
    // ヒドラジドの官能種類名では保護基の N が決まらない
    if end.2 == 4 && !cap.1.is_empty() {
        return n;
    }
    let any_nme = nme.iter().any(|m| !m.is_empty());
    // N-置換のプロリンはない。慣用名のない残基は `{I}` の形 (`{J}` の Hyp は N-置換にできない)
    if res.iter().zip(&nme).any(|(r, m)| !m.is_empty() && match r {
        Res::Trivial(y, _) => y.contains("prolyl"),
        Res::Sys(row, ..) => !row.2.contains("{I}"),
    }) {
        return n;
    }
    // N 末端にしか来ない残基 (pyroglutamyl, gamma-glutamyl は母体にしない)
    let last = res.len() - 1;
    if let Res::Trivial(_, p) = &res[last] {
        // C 末端の `Glu-NH2`, `Asp-NH2` は α のアミド (`alpha-glutamine`, `alpha-asparagine`)
        let alpha_amide = end.2 == 1 && (p.ends_with("glutamic acid") || p.ends_with("aspartic acid"));
        if p.is_empty() || p.ends_with(" acid") && end.2 != 0 && !alpha_amide {
            return n;
        }
    }
    if matches!(&res[0], Res::Trivial(y, _) if y.contains("oxo-") && !cap.1.is_empty()) {
        return n;
    }
    // 入れ子の N-アシル名を内側から組む: `N2-[N-[N-acetyl-L-alanyl]-L-prolyl]-L-alaninamide`
    // (`2-methylalanyl` のような接頭語付きの残基でも外側の N が決まる)
    let join = |loc: &str, inner: &str, word: &str| -> String {
        let sep = if word.starts_with(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '(') { "-" } else { "" };
        format!("{loc}[{inner}]{sep}{word}")
    };
    let n_loc = |word: &str, amide: bool| -> &'static str {
        if word.starts_with("N6-") || word.starts_with("N5-") {
            "N2-"
        } else if word.ends_with("prolyl") || word.ends_with("proline") || word.ends_with("prolinamide") || word.ends_with("prolinate") {
            "1-"
        } else if amide && word.contains("beta-alanin") {
            // (`beta-alaninamide` のアミノ基は 3 位の N)
            "N3-"
        } else if amide {
            "N2-"
        } else {
            "N-"
        }
    };
    // 慣用名のない残基のアシル: 前の残基 (なければ保護基) を {I}/{J} に
    // `Phg(2-Me)`: 2-phenylacet → 2-(2-methylphenyl)acet (行の文字列だけを書き換える)
    let ringify = |x: &str, ring: &Option<String>| -> String {
        match ring {
            Some(r) => x.replace("-2-phenylacet", &format!("-2-({r}phenyl)acet")),
            None => x.to_string(),
        }
    };
    let sys_acyl = |row: &(&str, &str, &str, &str, u8, &str, &str), d: &str, ring: &Option<String>, inner: Option<&str>, subs: &[String]| -> String {
        let (r1, r2) = (ringify(row.1, ring), ringify(row.2, ring));
        match inner {
            None if subs.is_empty() => format!("{d}{r1}"),
            None => format!("{d}{}", r2.replace("{I}", &amino_subs(None, subs))),
            Some(i) => format!("{d}{}", r2.replace("{I}", &amino_subs(Some(i), subs)).replace("{J}", i)),
        }
    };
    let amide = matches!(end.2, 1 | 3);
    let mut out = String::new();
    if end.2 == 2 {
        out.push_str(end.1);
    }
    let all_trivial = res.iter().all(|r| matches!(r, Res::Trivial(..)));
    let trivial_parent = |p: &str| -> String {
        match end.2 {
            0 => p.to_string(),
            1 if p.ends_with("glutamic acid") => p.replace("glutamic acid", "alpha-glutamine"),
            1 if p.ends_with("aspartic acid") => p.replace("aspartic acid", "alpha-asparagine"),
            1 => format!("{}amide", p.trim_end_matches('e')),
            3 => format!("{}{}amide", end.1, p.trim_end_matches('e')),
            2 => format!("{}ate", p.trim_end_matches('e')),
            _ => format!("{p} hydrazide"),
        }
    };
    // 接頭語付きの残基 (`2-methylalanyl`, `3-cyclohexyl-L-alanyl`, `beta-alanyl`) が 2 番目以降になければ平らな並び
    // (`N-acetyl-L-alanyl-L-prolyl-L-alaninamide`; 入れ子は後の peptides で作る)
    let plain = |y: &str| {
        let y = y.trim_start_matches("DL-").trim_start_matches("L-").trim_start_matches("D-");
        !y.contains(['-', '('])
    };
    let flat = !any_nme && all_trivial && end.2 != 3 && res[1..].iter().all(|r| matches!(r, Res::Trivial(y, _) if plain(y)));
    if flat {
        let Res::Trivial(_, p) = &res[last] else { return n };
        let parent = trivial_parent(p);
        if res.len() == 1 {
            out.push_str(&cap.1.replacen("N-", n_loc(&parent, amide), 1));
        } else {
            out.push_str(&cap.1);
            for r in &res[..last] {
                if let Res::Trivial(y, _) = r {
                    out.push_str(y);
                    out.push('-');
                }
            }
        }
        out.push_str(&parent);
        if !salt.is_empty() {
            out = format!("{out}; {salt}");
        }
        return assemble(&n, &[Piece::Lit(&out, 0)]);
    }
    // 入れ子: 内側から
    let mut inner: Option<String> = (!cap.2.is_empty()).then(|| cap.2.to_string());
    // `N-methyl-N-[...]-L-phenylalanyl`
    let me_join = |loc: &str, inner: Option<&String>, word: &str, subs: &[String]| -> String {
        let pre: String = subs.iter().map(|x| format!("{loc}{x}-")).collect();
        match inner {
            None => format!("{pre}{word}"),
            Some(i) => format!("{pre}{}", join(loc, i, word)),
        }
    };

    for (k, r) in res[..last].iter().enumerate() {
        let acyl = match r {
            Res::Trivial(y, _) => me_join(n_loc(y, false), inner.as_ref(), y, &nme[k]),
            Res::Sys(row, d, ring) => sys_acyl(row, d, ring, inner.as_deref(), &nme[k]),
        };
        inner = Some(acyl);
    }
    match &res[last] {
        Res::Trivial(_, p) => {
            let parent = trivial_parent(p);
            out.push_str(&me_join(n_loc(&parent, amide), inner.as_ref(), &parent, &nme[last]));
        }
        Res::Sys(row, d, ring) => {
            if inner.is_none() {
                return n;
            }
            let ia = amino_subs(inner.as_deref(), &nme[last]);
            let i = inner.as_deref().unwrap_or_default();
            let ending = match (row.4, end.2) {
                (0, 0) => "oic acid",
                (1, 0) => "ylic acid",
                (2, 0) => "ic acid",
                (_, 1 | 3) => "amide",
                (0 | 1, 2) => "ylate",
                (2, 2) => "ate",
                _ => "ohydrazide",
            };
            let ending = if row.4 == 0 && end.2 == 2 { "oate" } else { ending };
            let stem = ringify(row.3, ring).replace("{I}", &ia).replace("{J}", i);
            // `-NHBu` などの N-アルキルアミド: `(2S)-N-butyl-2-[...]butanamide`
            let nal = if end.2 == 3 { end.1 } else { "" };
            out.push_str(&format!("{d}{nal}{stem}{ending}"));
        }
    }
    if !salt.is_empty() {
        out = format!("{out}; {salt}");
    }
    assemble(&n, &[Piece::Lit(&out, 0)])
}

/// 閉じていない最後の括弧の前まで (なければ空)
fn open_scope(t: &str) -> &str {
    let mut depth = 0i32;
    for (k, c) in t.bytes().enumerate().rev() {
        match c {
            b')' | b']' | b'}' => depth += 1,
            b'(' | b'[' | b'{' if depth == 0 => return &t[..k],
            b'(' | b'[' | b'{' => depth -= 1,
            _ => {}
        }
    }
    ""
}

/// ペプチド `L-alanyl-L-alanine`, `glycylglycine` を入れ子の N-アシルに直す:
/// `(2S)-N-[(2S)-alanyl]alanine`。
pub(super) fn peptides(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    // 残基のアシル名が 1 つもなければペプチドではない
    if !aa_yl_rows().iter().any(|(_, y)| lc.contains(y.as_str())) {
        return n;
    }
    let b = t.as_bytes();
    let mut i = 0;
    while i < b.len() {
        // `N-acetylalanyl-alanine` の alanyl のように接頭語に続くこともある
        // `N-(tert-butoxycarbonyl)glycyl-...` の閉じ括弧の後も
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b')' | b']') || b[i - 1].is_ascii_lowercase();
        if !lead {
            i += 1;
            continue;
        }
        // 残基の並び
        let mut pos = i;
        let mut yls: Vec<(String, String)> = Vec::new(); // (記述子, アシル名)
        let mut parent: Option<(String, usize)> = None;
        // 残基と母体の間の側鎖の接頭語 (`O-benzyl-`) の範囲
        let mut mid: Option<(usize, usize)> = None;
        let mut acyl = false;
        loop {
            let (cfg, r) = aa_cfg(&t[pos..]);
            let off = t.len() - r.len();
            let r = &lc[off..];
            let yl = aa_yl_rows().iter().find(|(_, y)| r.starts_with(y.as_str())).map(|(row, y)| (aa_desc(cfg, row), y.clone()));
            if let Some((d, y)) = yl {
                let mut q = off + y.len();
                if t[q..].starts_with('-') {
                    q += 1;
                }
                yls.push((d, y));
                pos = q;
                continue;
            }
            // 括弧の中で終わるアシル (`(benzyloxycarbonyl-D-alanyl-N6-acetyl-L-lysyl)amino`) は、最後の残基が母体
            let cyclic = open_scope(&t[..i]).to_ascii_lowercase().ends_with("cyclo");
            let find_acyl = |cfg: char, r: &str| {
                aa_yl_rows().iter().find_map(|(row, y)| {
                    let tail = r.strip_prefix(y.as_str()).filter(|_| !cyclic)?;
                    tail.starts_with([')', ']', '}']).then(|| (aa_desc(cfg, row), t.len() - tail.len()))
                })
            };
            // (側鎖の N に付いた `N6-glycyl-L-lysyl` は並びではない)
            let on_side = t[..i].strip_suffix('-').is_some_and(|h| h.ends_with(|c: char| ('3'..='9').contains(&c)) && h[..h.len() - 1].ends_with('N'));
            if yls.len() > 1 && !cyclic && !on_side && t[pos..].starts_with([')', ']', '}']) && !t[..pos].ends_with('-') {
                let (d, y) = yls.pop().unwrap();
                parent = Some((d, pos));
                pos -= y.len();
                acyl = true;
                break;
            }
            let find_parent = |cfg: char, r: &str| {
                AA.iter().find_map(|row| {
                    let rr = r.strip_prefix(row.0)?;
                    let tail = ["ic acid", "ate", "amide", "e", ""].iter().find_map(|e| rr.strip_prefix(e))?;
                    tail.chars()
                        .next()
                        .is_none_or(|c| matches!(c, ' ' | ')' | ']' | '}' | ',' | ';'))
                        .then(|| (aa_desc(cfg, row), t.len() - tail.len()))
                })
            };
            if !yls.is_empty() {
                parent = find_parent(cfg, r);
                // `glycyl-O-benzyl-L-tyrosinate`, `alanyl-S-benzyl-L-cysteine`: 母体の側鎖の接頭語を挟む
                if parent.is_none() {
                    let el = t[pos..].bytes().take_while(|c| matches!(c, b'O' | b'S' | b'N')).count();
                    let dg = t[pos + el..].bytes().take_while(|c| c.is_ascii_digit()).count();
                    // (`L-ornithyl-4-fluoro-N-quinolin-6-yl-D-phenylalaninamide` も)
                    // (側鎖の N に付いた `N5-glycyl-N2-…` は母体の N のアシルではない)
                    let side = t[..i].strip_suffix('-').is_some_and(|h| h.ends_with(|c: char| ('3'..='9').contains(&c)) && h[..h.len() - 1].ends_with('N'));
                    if (el == 1 || el == 0 && dg > 0) && !side && t[pos + el + dg..].starts_with('-') {
                        let w0 = pos + el + dg + 1;
                        for (k, _) in t[w0..].match_indices('-') {
                            let word = &t[w0..w0 + k];
                            // 釣り合った括弧と、数字のロカント、`-N-` でつないだ基だけ
                            // (`N-(4-nitrophenyl)-L-alaninamide`, `N-benzyl-N-prop-2-en-1-yl-L-…`)
                            let mut d = 0i32;
                            let mut plain = true;
                            for (i, c) in word.bytes().enumerate() {
                                match c {
                                    b'(' | b'[' | b'{' => d += 1,
                                    b')' | b']' | b'}' => d -= 1,
                                    _ if d > 0 => {}
                                    b'N' | b'O' | b'S' => plain &= i > 0 && word.as_bytes()[i - 1] == b'-' && word.as_bytes().get(i + 1).is_some_and(|c| *c == b'-' || c.is_ascii_digit()),
                                    b'A'..=b'Z' => plain &= (i == 0 || word.as_bytes()[i - 1] == b'-') && word.as_bytes().get(i + 1).is_some_and(|c| c.is_ascii_lowercase()),
                                    c => plain &= c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'-' | b',' | b'\''),
                                }
                                if d < 0 {
                                    break;
                                }
                            }
                            // 括弧の途中と、元素ロカント `…-N` の後では切れない
                            let tail = word.trim_end_matches(|c: char| c.is_ascii_digit());
                            if d > 0 || ["-N", "-O", "-S"].iter().any(|w| tail.ends_with(w)) {
                                continue;
                            }
                            if word.is_empty() || d < 0 || !plain {
                                break;
                            }
                            let q2 = w0 + k + 1;
                            let (cfg2, r2) = aa_cfg(&t[q2..]);
                            let off2 = t.len() - r2.len();
                            let (pp, yl) = match find_parent(cfg2, &lc[off2..]) {
                                None => (find_acyl(cfg2, &lc[off2..]), true),
                                p => (p, false),
                            };
                            if let Some(pp) = pp {
                                acyl = yl;
                                mid = Some((pos, q2));
                                parent = Some(pp);
                                pos = q2;
                                break;
                            }
                        }
                    }
                }
            }
            break;
        }
        let Some((pdesc, pend)) = parent else {
            i += 1;
            continue;
        };
        // 範囲の先頭: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut start = 0;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b';' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                _ => {}
            }
        }
        let parent_text = {
            let (_, r) = aa_cfg(&t[pos..pend]);
            r.to_string()
        };
        // CAS の転置 `Alanine, 3-phenyl-N-tryptophyl-` (= 3-phenyl-N-tryptophylAlanine): `N-` の前の接頭語は母体のもの
        let mut pre_start = start;
        let mut head = "";
        if i >= start + 3 && t[start..i].ends_with("-N-") && !t[start..i - 3].contains(['(', '[', ' ']) {
            head = &t[start..i - 2];
            pre_start = i - 2;
        }
        // アシルでも (`N-(S-(4-nitrophenyl)-N-L-gamma-glutamyl-L-cysteinyl)-`, `N-(N2-L-histidyl-L-lysyl)-`, `1-L-tyrosyl-L-prolyl`)
        if acyl && head.is_empty() {
            if let Some(w) = ["Nalpha-", "N2-", "1-", "N-"].into_iter().find(|w| {
                t[start..i].strip_suffix(w).is_some_and(|h| if *w == "1-" { h.is_empty() } else { h.is_empty() || h.ends_with('-') })
            }) {
                head = &t[start..i - w.len()];
                pre_start = i;
            }
        }
        // 外側の入れ子を直したときに先頭へ置いた記述子は、最後の残基のもの
        let mut pdesc = pdesc;
        if acyl && pdesc.is_empty() && t[pre_start..i].starts_with("(2") {
            if let Some(k) = t[pre_start..i].find(")-").filter(|k| t[pre_start + 1..pre_start + k].bytes().all(|c| c.is_ascii_digit() || matches!(c, b'R' | b'S' | b','))) {
                pdesc = t[pre_start..pre_start + k + 2].to_string();
                pre_start += k + 2;
            }
        }
        let mut r = pdesc + head;
        // 一番外の N は母体のもの: アミド (`glycyl-L-tyrosinamide`) では alpha の N は N2 (N はアミドの N)
        // prolinamide の環の N は 1 位
        let pl = parent_text.to_ascii_lowercase();
        // `alpha-glutamine`, `alpha-asparagine` (α のアミド) の α アミノ基も N2
        let outer = if pl.ends_with("prolinamide") { "1-[" } else if pl.ends_with("beta-alaninamide") { "N3-[" } else if pl.ends_with("amide") || pl.ends_with("alpha-glutamine") || pl.ends_with("alpha-asparagine") { "N2-[" } else { "N-[" };
        for (k, (d, _)) in yls.iter().skip(1).rev().enumerate() {
            r.push_str(if k == 0 { outer } else { "N-[" });
            r.push_str(d);
        }
        r.push_str(if yls.len() == 1 { outer } else { "N-[" });
        r.push_str(&yls[0].0);
        // `N-alanylglycine`: 先頭の N- は母体の N (外側の N-[ と同じ)
        if &t[pre_start..i] != "N-" {
            r.push_str(&t[pre_start..i]);
        }
        r.push_str(&yls[0].1);
        r.push(']');
        for (_, y) in yls.iter().skip(1) {
            r.push_str(y);
            r.push(']');
        }
        if let Some((m0, m1)) = mid {
            r.push('-');
            r.push_str(t[m0..m1].trim_end_matches('-'));
        }
        r.push_str(&parent_text);
        let pieces = [Piece::Src(0..start), Piece::Lit(&r, start), Piece::Src(pend..b.len())];
        return peptides(assemble(&n, &pieces));
    }
    n
}

/// アミノ酸の `L-`/`D-` (Fischer) を CIP の記述子に直し、その母体の範囲の先頭に置く:
/// `N-acetyl-L-leucine` → `(S)-N-acetylleucine`, `L-threonine` → `(2S,3R)-threonine`。
/// `DL-` は外す。
pub(super) fn amino_acid_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut edits: Vec<(usize, usize, String)> = Vec::new(); // (挿入位置, 消す範囲の始め, 記述子)
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        let (cfg, len) = if t[i..].starts_with("DL-") {
            ('X', 3)
        } else if t[i..].starts_with("L-") {
            ('L', 2)
        } else if t[i..].starts_with("D-") {
            ('D', 2)
        } else {
            i += 1;
            continue;
        };
        // (`sn-glycero-3-phospho-L-serine` は lexicon の母体名のまま)
        if !lead || t[..i].to_ascii_lowercase().ends_with("glycero-3-phospho-") {
            i += 1;
            continue;
        }
        let lc = t[i + len..].to_ascii_lowercase();
        let rest = lc.as_str();
        let hit = AA.iter().find_map(|&(stem, l, d)| {
            let r = rest.strip_prefix(stem)?;
            let tail = ["ic acid", "ate", "amide", "e", ""].iter().find_map(|e| r.strip_prefix(e))?;
            tail.chars().next().is_none_or(|c| matches!(c, ' ' | ')' | ']' | '}' | ',' | ';')).then_some(if cfg == 'L' { l } else { d })
        });
        let Some(desc) = hit else {
            i += 1;
            continue;
        };
        // 範囲の先頭: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut start = 0;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b';' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                _ => {}
            }
        }
        // `3-sulfanyl-L-valine` (penicillamine), `3-fluoro-L-alanine`: 3 位に O より重い原子が付くと側鎖が COOH より
        // 上位になり、L の α 炭素は R になる
        let flipped;
        // (環の番号を持つ tyrosine, phenylalanine, tryptophan, histidine の 3 は β でない)
        let aliphatic = ["alanin", "valin", "leucin", "isoleucin", "aspart", "glutam", "norvalin", "norleucin", "cystein"].iter().any(|a| rest.starts_with(a));
        let desc = if !aliphatic {
            desc
        } else if desc == "2S" && heavy_beta_substituent(&t[start..i]) {
            flipped = "2R";
            flipped
        } else if desc == "2R" && heavy_beta_substituent(&t[start..i]) && !rest.starts_with("cyst") && !rest.starts_with("selenocyst") {
            flipped = "2S";
            flipped
        } else {
            desc
        };
        let desc = if cfg == 'X' || desc.is_empty() { String::new() } else { format!("({desc})-") };
        edits.push((start, i, desc));
        i += len;
    }
    if edits.is_empty() {
        return n;
    }
    // 同じ範囲に 2 つあれば (ペプチドの `L-alanyl-L-alanine` など) 記述子は付けない
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let starts: Vec<usize> = edits.iter().map(|e| e.0).collect();
    // 範囲の先頭にすでに立体の記述子 `(2S)-` があればそのまま
    let has_stereo = |s: usize| {
        let r = &t[s..];
        r.starts_with('(')
            && r.find(")-").is_some_and(|e| e > 1 && r[1..e].chars().all(|c| c.is_ascii_digit() || "RSEZ,'".contains(c)))
    };
    // `(4R)-4-hydroxy-L-proline` → `(2S,4R)-`: 範囲の先頭の記述子に α 炭素の分がなければ足す
    let merges: Vec<Option<String>> = edits
        .iter()
        .map(|(start, _, desc)| {
            let dup = starts.iter().filter(|&&s| s == *start).count() > 1;
            if desc.is_empty() || dup || !has_stereo(*start) || !desc.starts_with("(2") {
                return None;
            }
            let inner = &desc[1..desc.len() - 2];
            let e = t[*start..].find(")-")? + start;
            let stem = |x: &str| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
            let have: Vec<String> = t[start + 1..e].split(',').map(stem).collect();
            inner.split(',').all(|x| !have.contains(&stem(x))).then(|| format!("{inner},"))
        })
        .collect();
    for (k, (start, at, desc)) in edits.iter().enumerate() {
        let dup = starts.iter().filter(|&&s| s == *start).count() > 1;
        let len = if t[*at..].starts_with("DL-") { 3 } else { 2 };
        if !desc.is_empty() && !dup && !has_stereo(*start) && *start >= last {
            pieces.push(Piece::Src(last..*start));
            pieces.push(Piece::Lit(desc, *start));
            last = *start;
        } else if let Some(lit) = &merges[k] {
            pieces.push(Piece::Src(last..start + 1));
            pieces.push(Piece::Lit(lit, start + 1));
            last = start + 1;
        }
        pieces.push(Piece::Src(last..*at));
        last = at + len;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// ペプチドの p-ニトロアニリド `Benzyloxycarbonylglycyl-glycyl-arginine-4-nitroanilide`, `Methionine 4-nitroanilide`,
/// `Succinyl-alanyl-...-valyl-4-nitroanilide` → `N-(benzyloxycarbonylglycylglycylarginyl)-4-nitroaniline`
/// (アシルの語を繋げて 1 語にする: ハイフンで切ると各アシルが同じ N に付く)。`succinyl` は生化学の慣用で 3-carboxypropanoyl。
pub(super) fn peptide_nitroanilide(n: Normalized) -> Normalized {
    const AA: &[(&str, &str)] = &[
        ("phenylalanine", "phenylalanyl"), ("isoleucine", "isoleucyl"), ("norleucine", "norleucyl"), ("norvaline", "norvalyl"),
        ("glycine", "glycyl"), ("alanine", "alanyl"), ("valine", "valyl"), ("leucine", "leucyl"), ("proline", "prolyl"),
        ("tyrosine", "tyrosyl"), ("tryptophan", "tryptophyl"), ("serine", "seryl"), ("threonine", "threonyl"),
        ("cysteine", "cysteinyl"), ("methionine", "methionyl"), ("asparagine", "asparaginyl"), ("glutamine", "glutaminyl"),
        ("lysine", "lysyl"), ("arginine", "arginyl"), ("histidine", "histidyl"), ("citrulline", "citrullyl"), ("ornithine", "ornithyl"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut found = None;
    for pat in [" p-nitroanilide", "-p-nitroanilide", " 4-nitroanilide", "-4-nitroanilide"] {
        if let Some(i) = lo.find(pat) {
            found = Some((i, i + pat.len()));
            break;
        }
    }
    let Some((st, en)) = found else { return n };
    // 後ろは塩の語だけ
    let tail = &lo[en..];
    if !(tail.is_empty() || [" hydrochloride", " dihydrochloride", " acetate", " trifluoroacetate", " hydrobromide"].contains(&tail)) {
        return n;
    }
    let body = &t[..st];
    if body.contains(' ') || body.contains(['(', '[', ',']) {
        return n;
    }
    let parts: Vec<&str> = body.split('-').collect();
    let mut out = String::new();
    for (k, p) in parts.iter().enumerate() {
        let pl = p.to_ascii_lowercase();
        let last = k + 1 == parts.len();
        // 1 文字の部分 (`N`, `L`, `D`, `O`) はハイフンを残す
        if p.len() <= 2 {
            out.push_str(p);
            out.push('-');
            continue;
        }
        let mut w = pl.clone();
        if last {
            if let Some((a, yl)) = AA.iter().find(|(a, _)| w.ends_with(a)) {
                w = format!("{}{}", &w[..w.len() - a.len()], yl);
            }
            if !w.ends_with("yl") {
                return n;
            }
        } else if !w.ends_with("yl") {
            return n;
        }
        out.push_str(&w);
    }
    let out = if let Some(r) = out.strip_prefix("methoxysuccinyl") {
        format!("(4-methoxy-4-oxobutanoyl){r}")
    } else if let Some(r) = out.strip_prefix("succinyl") {
        format!("(3-carboxypropanoyl){r}")
    } else if let Some(r) = out.strip_prefix("glutaryl") {
        format!("(4-carboxybutanoyl){r}")
    } else {
        out
    };
    let new = format!("N-({out})-4-nitroaniline");
    let pieces = [Piece::Lit(&new, 0), Piece::Src(en..t.len())];
    assemble(&n, &pieces)
}

/// アミノ酸名の前の接頭語に、3 位で O より重い原子 (F, Cl, Br, I, S, Se) で付く基があるか
/// (`3-sulfanyl-`, `3,4-dichloro-`, `3-(methylsulfanyl)-`)
fn heavy_beta_substituent(pre: &str) -> bool {
    let lo = pre.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let at_start = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[');
        // 括弧の中の別の基の位置 (`N2-[(3,4-dichlorophenyl)methyl]`) は数えない (ロカントの直前の括弧 1 つは可)
        let upto = if i > 0 && matches!(b[i - 1], b'(' | b'[') { i - 1 } else { i };
        let nested = lo[..upto].bytes().fold(0i32, |d, c| d + i32::from(matches!(c, b'(' | b'[')) - i32::from(matches!(c, b')' | b']'))) > 0;
        if !at_start || nested || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j >= b.len() || b[j] != b'-' {
            i = j.max(i + 1);
            continue;
        }
        let locs: Vec<&str> = lo[i..j].split(',').collect();
        // 次の語 (括弧の外のハイフンまで)
        let w = &lo[j + 1..];
        let mut depth = 0i32;
        let mut end = w.len();
        for (k, c) in w.char_indices() {
            match c {
                '(' | '[' => depth += 1,
                ')' | ']' => depth -= 1,
                '-' if depth == 0 => {
                    end = k;
                    break;
                }
                _ => {}
            }
        }
        let g = w[..end].trim_start_matches(['(', '[']).trim_end_matches([')', ']']);
        let g = ["tri", "di", "bis", "tris"].iter().find_map(|m| g.strip_prefix(m)).unwrap_or(g);
        let g = g.trim_start_matches(['(', '[']);
        let heavy = ["fluoro", "chloro", "bromo", "iodo", "sulfanyl", "mercapto", "selanyl"].iter().any(|h| g.starts_with(h))
            || g.ends_with("sulfanyl") || g.ends_with("thio") || g.ends_with("selanyl");
        if locs.contains(&"3") && heavy && depth == 0 {
            return true;
        }
        i = j + 1;
    }
    false
}

/// `N-(2-ethylphenyl)-N2-(furan-2-ylmethyl)asparagine` (PubChem): N2 があれば単独の N は側鎖のアミドの N
pub(super) fn asparagine_side_n(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let side = if lo.ends_with("asparagine") && !lo.ends_with("alpha-asparagine") {
        "N4"
    } else if lo.ends_with("glutamine") && !lo.ends_with("alpha-glutamine") {
        "N5"
    } else {
        return n;
    };
    let b = t.as_bytes();
    let mut depth = 0i32;
    let mut hits = Vec::new();
    let mut has_n2 = false;
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'N' if depth == 0 && (i == 0 || matches!(b[i - 1], b'-' | b',')) => {
                if t[i..].starts_with("N2") && matches!(b.get(i + 2), Some(b'-' | b',')) {
                    has_n2 = true;
                } else if matches!(b.get(i + 1), Some(b'-' | b',')) {
                    hits.push((i, i + 1, side.to_string()));
                }
            }
            _ => {}
        }
    }
    // (`N-Decanoyl-L-tryptophyl-N2-...-L-asparagine`: N はペプチドの前のアミノ酸のもの)
    let configs = ["-L-", "-D-", "-DL-"].iter().map(|c| t.matches(c).count()).sum::<usize>();
    if !has_n2 || hits.is_empty() || configs > 1 || lo.contains("yl-l-") || lo.contains("yl-d-") {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `N-Boc-piperazine` (業者の名前): N は環の 1 位 → `1-Boc-piperazine`
/// (`4-(Boc-aminomethyl)phenyl` は PubChem でも書かれたまま (Boc が炭素) に読むので触らない)
pub(super) fn protected_aminoalkyl(n: Normalized) -> Normalized {
    const PG: &[&str] = &["boc", "fmoc", "cbz", "z", "alloc", "troc", "teoc"];
    const RING: &[&str] = &["piperazine", "piperidine", "pyrrolidine", "morpholine", "azetidine", "indole", "pyrrole"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for i in 0..b.len() {
        if !(i == 0 || matches!(b[i - 1], b'(' | b'[' | b' ')) || !lo[i..].starts_with("n-") {
            continue;
        }
        if let Some(pg) = PG.iter().find(|p| lo[i + 2..].starts_with(*p) && lo[i + 2 + p.len()..].starts_with('-')) {
            let r = i + 3 + pg.len();
            if RING.iter().any(|w| lo[r..].strip_prefix(w).is_some_and(|x| x.is_empty() || x.starts_with([' ', ')', ',']))) {
                hits.push((i, i + 1, "1".to_string()));
            }
        }
    }
    replace_hits(n, &t, hits)
}

/// `D-Phenylglycine`, `L-4-hydroxyphenylglycine` (D/L の付いた慣用名): D/L は α 炭素のものなのでフェニルも α 炭素
/// → `(R)-2-phenylglycine`, `(S)-2-(4-hydroxyphenyl)glycine`。
/// D/L のない `4-Hydroxyphenylglycine`, `phenylserine` は PubChem では N-アリールのことが多いので触らない
pub(super) fn aryl_glycine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (word, loc) in [("phenylglycin", "2")] {
        for (k, _) in lo.match_indices(word) {
            let ph = k + "phenyl".len();
            // 前の接頭語の並び: 数字のロカントの付いた `4-hydroxy`, `3-fluoro-4-methoxy`, `4-(benzyloxy)` だけ
            let mut q = k;
            if k > 0 && (b[k - 1].is_ascii_alphabetic() || b[k - 1] == b')') {
                let mut i = k;
                let mut depth = 0i32;
                while i > 0 {
                    let c = b[i - 1];
                    match c {
                        b')' | b']' => depth += 1,
                        b'(' | b'[' => {
                            if depth == 0 {
                                break;
                            }
                            depth -= 1;
                        }
                        b' ' if depth == 0 => break,
                        b'-' if depth == 0 => {
                            let mut j = i - 1;
                            while j > 0 && (b[j - 1].is_ascii_digit() || b[j - 1] == b',' || b[j - 1] == b'\'') {
                                j -= 1;
                            }
                            let at_sep = j == 0 || matches!(b[j - 1], b'-' | b'(' | b'[' | b' ');
                            // `2-chloro-5-hydroxy` の chloro と 5 の間のハイフン: 前の接頭語へ進む
                            if j == i - 1 && b.get(i).is_some_and(|c| c.is_ascii_digit()) {
                                i -= 1;
                                continue;
                            }
                            if j == i - 1 || !at_sep || !b[j].is_ascii_digit() {
                                break;
                            }
                            q = j;
                            i = j;
                            continue;
                        }
                        _ => {}
                    }
                    i -= 1;
                }
                if q == k {
                    continue;
                }
            }
            // 語の頭の D-/L-: L = S, D = R
            let pre = &t[..q];
            let tag = if pre == "D-" || pre == "d-" || pre.ends_with(" D-") {
                "(R)-"
            } else if pre == "L-" || pre == "l-" || pre.ends_with(" L-") {
                "(S)-"
            } else {
                continue;
            };
            let st = q - 2;
            let lit = if q == k { format!("{tag}{loc}-phenyl") } else { format!("{tag}{loc}-({}phenyl)", &t[q..k]) };
            hits.push((st, ph, lit));
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `Nalpha-acetyl-N-benzyltryptophanamide`, `Nalpha-(L-alpha-glutamyl)-L-beta-asparagine`: α アミノ基の N。
/// アミノ酸のアミド (`...inamide`, `tryptophanamide`) では N2 (N はアミドの N)、それ以外は N
pub(super) fn n_alpha_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    // アミノ酸の名前があるときだけ (`N-alpha-methylphenethyl` の alpha は置換基の中のロカント)
    const AA: &[&str] = &["alan", "valin", "valyl", "leuc", "lysin", "lysyl", "ornith", "argin", "cystein", "seryl", "serin", "threon", "glutam", "aspar", "tyros", "trypto", "histid", "prolin", "prolyl", "glycin", "glycyl", "methion"];
    if !AA.iter().any(|a| lo.contains(a)) {
        return n;
    }
    for k in 0..b.len() {
        if b[k] != b'N' || !(k == 0 || matches!(b[k - 1], b'-' | b'(' | b'[' | b' ' | b',')) {
            continue;
        }
        // `Nalpha`, `N-alpha`, `N(alpha)` / `Nepsilon` (リシンの N6), `Ndelta` (オルニチン・アルギニンの N5)
        let Some((g, w)) = [("alpha", "alpha"), ("-alpha", "alpha"), ("(alpha)", "alpha"), ("epsilon", "epsilon"), ("-epsilon", "epsilon"), ("(epsilon)", "epsilon"), ("delta", "delta"), ("(delta)", "delta")]
            .iter()
            .find(|(g, _)| t[k + 1..].starts_with(g))
            .map(|&(g, w)| (g.len(), w))
        else {
            continue;
        };
        let end = k + 1 + g;
        if !matches!(b.get(end), Some(b'-' | b',')) {
            continue;
        }
        if w != "alpha" {
            hits.push((k, end, if w == "epsilon" { "N6" } else { "N5" }.to_string()));
            continue;
        }
        // 後ろの語のうち最初の空白まで (CAS の `L-Phenylalaninamide, ...-Nalpha-methyl-` では母体が前)
        let e = lo[k..].find(' ').map_or(lo.len(), |p| k + p);
        let head = lo.split(',').next().unwrap_or("");
        let amide = ["inamide", "phanamide"].iter().any(|w| lo[k..e].contains(w) || lo.contains(", ") && head.ends_with(w));
        hits.push((k, end, if amide { "N2" } else { "N" }.to_string()));
    }
    replace_hits(n, &t, hits)
}
