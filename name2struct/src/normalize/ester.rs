//! エステル・ラクトンの名前 (官能種類名の語順・ロカント・アルキルの語)。

use crate::AfterLast;
use super::*;

/// CAS の乗法名 `Ethanol, 2,2',2''-nitrilotris-, 1,1',1''-triacetate`, `Phenol, 4,4'-(1,2-ethanediyl)bis-, 1,1'-diacetate`:
/// 各単位の 1 位の OH のエステルなのでロカントを外す (`..., triacetate`)
pub(super) fn primed_ester_locants(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for (loc, rep) in [("bis-, 1,1'-di", "bis-, di"), ("tris-, 1,1',1''-tri", "tris-, tri")] {
        let Some(k) = lo.find(loc) else { continue };
        let rest = &lo[k + loc.len()..];
        let w = rest.split([',', ' ']).next().unwrap_or("");
        if w.ends_with("ate") && !w.contains('(') {
            // `2,2',2''-nitrilotris(ethanol) triacetate` だと塩と読まれるので `...nitrilotriethyl triacetate` に
            {
                if let Some(c) = lo.find(", ").filter(|&c| c < k) {
                    let h = &lo[..c];
                    let yl = if h == "phenol" { Some("phenyl".to_string()) } else { h.strip_suffix("anol").filter(|r| r.bytes().all(|b| b.is_ascii_lowercase())).map(|r| format!("{r}yl")) };
                    if let Some(yl) = yl {
                        let m = if rep.starts_with("tris") { "tri" } else { "di" };
                        let mid = format!("{m}{yl} {m}");
                        return assemble(&n, &[Piece::Src(c + 2..k), Piece::Lit(&mid, k), Piece::Src(k + loc.len()..n.text.len())]);
                    }
                }
            }
            return assemble(&n, &[Piece::Src(0..k), Piece::Lit(rep, k), Piece::Src(k + loc.len()..n.text.len())]);
        }
    }
    n
}

/// NIST `2-hydroxybenzyl alcohol, bis(trifluoroacetate)`: 2 つの OH を両方エステルに
/// → `2-(trifluoroacetyloxy)benzyl trifluoroacetate`
pub(super) fn hydroxy_alcohol_bis_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find(" alcohol, bis(") else { return n };
    let Some(acid) = lo[k + 14..].strip_suffix("ate)") else { return n };
    if acid.len() < 3 || !acid.bytes().all(|c| c.is_ascii_lowercase()) {
        return n;
    }
    let head = &lo[..k];
    if head.matches("hydroxy").count() != 1 || !head.ends_with("yl") || head.contains(' ') {
        return n;
    }
    let h = head.find("hydroxy").unwrap();
    // ロカントの後 (`2-hydroxy`) か語頭のみ
    if h > 0 && lo.as_bytes()[h - 1] != b'-' {
        return n;
    }
    let acyl = format!("({acid}yloxy)");
    let ester = format!(" {acid}ate");
    assemble(&n, &[Piece::Src(0..h), Piece::Lit(&acyl, h), Piece::Src(h + 7..k), Piece::Lit(&ester, k)])
}

/// NIST `2-fluorobenzyl alcohol trimethylsilyl ether`: alcohol の語を落として 2 つの基の ether にする
pub(super) fn alcohol_ether_derivative(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let w: Vec<&str> = lo.split(' ').collect();
    // (`benzyl alcohol methyl ether` = benzyl methyl ether; 2 語の成分にしない。
    // `Isopropyl alcohol isopropyl ether` は 2 つの化合物の混合物)
    if w.len() == 4 && w[1] == "alcohol" && w[3] == "ether" && w[0].ends_with("yl") && (w[2].ends_with("silyl") || w[2].ends_with("yl") && w[0] != w[2]) {
        let k = w[0].len();
        return assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 8..n.text.len())]);
    }
    n
}

/// `X acid` → `X-ate` の語尾 (ic → ate, ous → ite)。戻り値は (残す範囲, 付ける語尾)。
pub(super) fn acid_to_ate(t: &str, r: std::ops::Range<usize>) -> Option<(std::ops::Range<usize>, &'static str)> {
    let h = &t[r.clone()];
    // アミノ酸 `glycine` → glycinate, `tryptophan` → tryptophanate
    if !h.contains(' ') {
        let h = h.to_ascii_lowercase();
        for row in AA {
            if h.ends_with(&format!("{}e", row.0)) && row.0.ends_with("in") {
                return Some((r.start..r.end - 1, "ate"));
            }
            if h.ends_with(row.0) && row.0 == "tryptophan" {
                return Some((r.clone(), "ate"));
            }
        }
    }
    // `Phenol, 4-bromo-, sodium salt` → sodium 4-bromophenolate
    if !h.contains(' ') && h.ends_with("ol") {
        return Some((r, "ate"));
    }
    let stem = h.strip_suffix(" acid")?;
    // 無機酸の語幹 (`Phosphoric acid` → phosphate, `Selenious acid` → selenite)
    for (a, keep, end) in [("phosphoric", "phosph", "ate"), ("sulfuric", "sulf", "ate"), ("phosphorous", "phosph", "ite"), ("sulfurous", "sulf", "ite"), ("selenious", "selen", "ite"), ("arsenious", "arsen", "ite")] {
        if stem.eq_ignore_ascii_case(a) {
            return Some((r.start..r.start + keep.len(), end));
        }
    }
    if stem.ends_with("ic") {
        Some((r.start..r.start + stem.len() - 2, "ate"))
    } else if stem.ends_with("ous") {
        Some((r.start..r.start + stem.len() - 3, "ite"))
    } else {
        None
    }
}

/// `1,3-Bis(phenylmethyl) 2-(phenylmethylene)propanedioate`, `1,4-diethyl butanedioate` (CAS): 同じ基の
/// エステルの語の位置番号は酸の基の番号で、どれも同じなので外す → `bis(phenylmethyl) ...propanedioate`
pub(super) fn symmetric_ester_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.find(' ') else { return n };
    let w = &t[..sp];
    let last = t.rsplit(' ').next().unwrap_or("").to_ascii_lowercase();
    if !(last.ends_with("dioate") || last.ends_with("trioate") || last.ends_with("dicarboxylate") || last.ends_with("tricarboxylate")) || t[sp + 1..].contains(' ') {
        return n;
    }
    let Some(dash) = w.find('-') else { return n };
    let locs = &w[..dash];
    if !locs.contains(',') || !locs.split(',').all(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit())) {
        return n;
    }
    let k = locs.split(',').count();
    // 部分エステル (`1,2-dimethyl ...tricarboxylate`) は位置が意味を持つ
    let acids = if last.ends_with("dioate") || last.ends_with("dicarboxylate") { 2 } else { 3 };
    if k != acids {
        return n;
    }
    let rest = w[dash + 1..].to_ascii_lowercase();
    let mults: &[&str] = match k {
        2 => &["di", "bis"],
        3 => &["tri", "tris"],
        _ => return n,
    };
    if !mults.iter().any(|m| rest.starts_with(m)) || !(rest.ends_with("yl") || rest.ends_with("yl)") || rest.ends_with("yl]")) {
        return n;
    }
    assemble(&n, &[Piece::Src(dash + 1..t.len())])
}

/// `piperidine-1,4-dicarboxylic acid 1-tert-butyl ester 4-methyl ester` → `... acid 1-tert-butyl 4-methyl ester`
pub(super) fn repeated_locant_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.ends_with(" ester") || !lo.contains(" acid ") {
        return n;
    }
    let b = lo.as_bytes();
    for (k, _) in lo.match_indices(" ester ") {
        // `... acid 3-ethoxy-propyl ester methyl ester`: 後ろが 1 語の基 + ester でも
        let next_alkyl = lo[k + 7..].strip_suffix(" ester").is_some_and(|w| !w.contains(' ') && w.ends_with("yl"));
        if (b.get(k + 7).is_some_and(|c| c.is_ascii_digit()) || next_alkyl) && lo[..k].contains(" acid ") {
            return repeated_locant_ester(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 6..t.len())]));
        }
    }
    n
}

/// PubChem の `Ethyl-4-bromobutyrate`, `tert-Butyl-4-(...)piperidine-1-carboxylate`, `Methyl-2-(...)acetate`:
/// エステルのアルキルと陰イオンの語がハイフンでつながっている。名前の頭のアルキルの後に位置番号が続き、
/// 全体が `-ate` で終わるなら、ハイフンを空白にしてエステルとして読む。
pub(super) fn hyphenated_ester_alkyl(n: Normalized) -> Normalized {
    const ALKYL: &[&str] = &[
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "t-butyl", "pentyl", "hexyl", "heptyl", "octyl", "benzyl", "allyl", "phenyl", "vinyl",
        "2-ethylhexyl", "cyclohexyl", "n-butyl", "n-propyl", "phenethyl", "cyclopropyl",
        // 置換アルキル (`2,3-Dihydroxypropyl-31-hydroxyhentriacontanoate`)
        "2-hydroxyethyl", "2,3-dihydroxypropyl", "2-methoxyethyl", "2-ethoxyethyl", "2-chloroethyl", "2,2,2-trifluoroethyl",
        "4-nitrophenyl", "4-nitrobenzyl", "4-methoxybenzyl", "cyanomethyl", "(2-ethylhexyl)",
    ];
    let lc = n.text.to_ascii_lowercase();
    // `Methyl2-[(4-benzylpiperazin-1-yl)carbonyl]phenylcarbamate`: 空白もハイフンもなくロカントに続く
    let glued = ALKYL.iter().filter(|a| lc.starts_with(*a) && lc.as_bytes().get(a.len()).is_some_and(|c| c.is_ascii_digit())).max_by_key(|a| a.len());
    let (a, gap) = match glued {
        Some(a) if lc[a.len()..].trim_start_matches(|c: char| c.is_ascii_digit()).starts_with(['-', ',', '\'']) => (a, 0),
        _ => {
            let Some(a) = ALKYL.iter().filter(|a| lc.starts_with(*a) && lc.as_bytes().get(a.len()) == Some(&b'-')).max_by_key(|a| a.len()) else { return n };
            (a, 1)
        }
    };
    let k = a.len();
    // `N-butyl-N-(2,4-dimethylphenyl)carbamate`: 大文字の N- は窒素の位置
    if a.starts_with("n-") && n.text.starts_with("N-") && lc[k..].starts_with("-n-") {
        return n;
    }
    // (`Ethyl-alpha-(4-hydroxyphenyl)propionate`: Greek のロカントでも)
    let greek = gap == 1 && ["alpha-", "alpha,", "beta-", "beta,", "gamma-", "gamma,", "delta-", "omega-"].iter().any(|g| lc[k + 1..].starts_with(g));
    // `tert-butyl-[2-(4-pyridyl)ethyl]-carbamate`, `benzyl-N-[…]-carbamate`
    let carbamate = gap == 1 && lc.ends_with("carbamate") && (lc[k + 1..].starts_with(['(', '[', '{']) || lc[k + 1..].starts_with("n-"));
    // `Ethyl-(1,3-benzoxazol-2-yloxy)acetate`: 酢酸の位置は 1 つなので番号がない
    let acetate = gap == 1 && lc[k + 1..].starts_with(['(', '[']) && lc.ends_with(")acetate") | lc.ends_with("]acetate") && !lc.contains(' ');
    if !greek && !carbamate && !acetate && !lc.as_bytes().get(k + gap).is_some_and(|c| c.is_ascii_digit()) {
        return n;
    }
    // 最初の語が陰イオンの語 (`...carboxylate`, `...butyrate`)。塩の語 (`hydrochloride`) は後ろに残ってもよい。
    // 2 語なら後ろが `carboxylate` などの接尾語の語 (`Ethyl-2-isopropyl-5-pyrimidine carboxylate`)
    let words: Vec<&str> = lc.split(' ').filter(|w| !matches!(*w, "hydrochloride" | "monohydrochloride" | "hydrobromide" | "dihydrochloride" | "salt" | "hydrate")).collect();
    let ate = |w: &str| w.ends_with("ate") && !w.ends_with("hydrate");
    let ok = match words.as_slice() {
        [w] => ate(w),
        [_, w] => ["carboxylate", "sulfonate", "carbodithioate", "carbothioate"].iter().any(|x| w.ends_with(x)),
        _ => false,
    };
    // 陽イオン (`Benzyl-2-hydroxydodecyldimethylammonium benzoate`) や別のエステルの語があれば対象外
    if !ok || lc.contains("ium") || lc.contains(" ester") || lc.contains(" acid") {
        return n;
    }
    let pieces = [Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + gap..n.text.len())];
    assemble(&n, &pieces)
}

/// `methyl ethane(dithioperoxoate)`, `SO-methyl benzenecarbo(thioperoxoate)`, `ethane(thioperoxoic) OS-acid`
/// (P-65.1.5.3, P-65.6.3.2.2): 括弧と原子の記号を外し、記号は接尾語に写す (`benzenecarbosothioperoxoate`)。
fn thioperoxoate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("thioperoxo") {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = vec![];
    let word_start = |k: usize| (k == 0 || matches!(lo.as_bytes()[k - 1], b' ' | b',')) && !lo[k + 3..].starts_with("acid");
    // エステルの語の記号 (`OS-`, `OS,OS-`)
    let tag = ["so", "os"].into_iter().find(|w| lo.match_indices(&format!("{w}-")).any(|(k, _)| word_start(k)));
    for (k, w) in lo.match_indices("thioperoxoate").chain(lo.match_indices("thioperoxo)thioate")).chain(lo.match_indices("thioperoxoic) ")) {
        let di = lo[..k].ends_with("(di");
        let open = if di { k - 3 } else { k.wrapping_sub(1) };
        if lo.as_bytes().get(open) != Some(&b'(') {
            continue;
        }
        let acid = w.ends_with(' ');
        // `ethane(dithioperoxo)thioate`
        let thio = w.ends_with(")thioate");
        let close = k + w.len() - if acid { 2 } else if thio { 8 } else { 0 };
        if lo.as_bytes().get(close) != Some(&b')') {
            continue;
        }
        let after = &lo[close + 1..];
        if thio && !di {
            continue;
        }
        let (kind, end) = match (di, acid) {
            (true, _) => ("di", close + 1 + if thio { 7 } else { 0 }),
            (_, true) => match ["so", "os"].into_iter().find(|w| after.starts_with(&format!(" {w}-acid"))) {
                Some(w) => (w, close + 5),
                None => return n,
            },
            _ => match tag {
                Some(w) => (w, close + 1),
                None => return n,
            },
        };
        // `butanebis(dithioperoxoate)`
        let (from, mult) = if lo[..open].ends_with("bis") { (open - 3, "di") } else { (open, "") };
        let word = format!("{mult}{kind}{}{}", w.replace([')', ' '], ""), if acid && !di { " " } else { "" });
        hits.push((from, end, word));
    }
    if hits.is_empty() {
        return n;
    }
    if let Some(w) = tag {
        for (k, _) in lo.match_indices(&format!("{w}-")).filter(|x| word_start(x.0)) {
            let mut from = k;
            while from >= 3 && lo[..from].ends_with(&format!("{w},")) {
                from -= 3;
            }
            hits.push((from, k + 3, String::new()));
        }
    }
    // `O-ethyl SS-methyl carbono(dithioperoxoate)`
    hits.extend(lo.match_indices("ss-").filter(|x| word_start(x.0) && t[x.0..].starts_with("SS")).map(|x| (x.0, x.0 + 2, "S".to_string())));
    hits.sort();
    if hits.windows(2).any(|w| w[1].0 < w[0].1) {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `OO-tert-butyl O-ethyl carbonoperoxoate`, `O,O-tert-butyl O-ethyl …`, `O,OO-dimethyl …`: 過酸の側の OO を O' と書く。
fn oo_ester(n: Normalized) -> Normalized {
    let t = &n.text;
    // `OO-tert-butyl O,O-diethyl phosphoroperoxoate`, `O,OO-dimethyl methylphosphonoperoxoate`
    if ["phosphoroperoxoate", "phosphonoperoxoate", "phosphinoperoxoate"].iter().any(|w| t.contains(w)) {
        let hits: Vec<_> = t
            .match_indices("OO-")
            .filter(|&(k, _)| k == 0 || matches!(t.as_bytes()[k - 1], b' ' | b',' | b'(' | b'['))
            .map(|(k, _)| (k, k + 2, "O'".to_string()))
            .collect();
        if hits.is_empty() {
            return n;
        }
        let text = n.text.clone();
        return replace_hits(n, &text, hits);
    }
    if !t.to_ascii_lowercase().ends_with(" carbonoperoxoate") {
        return n;
    }
    let mut hits = vec![];
    for (k, _) in t.match_indices("OO-").chain(t.match_indices("O,O-")) {
        let start = k == 0 || matches!(t.as_bytes()[k - 1], b' ' | b',');
        let e = k + t[k..].find('-').unwrap_or(0);
        let di = t[e + 1..].starts_with("di") || t[e + 1..].starts_with("bis(");
        if start && !(t[k..].starts_with("O,") && di) {
            hits.push((k, e, "O'".to_string()));
        }
    }
    // `OO,O-dimethyl`
    hits.extend(t.match_indices("OO,O-").filter(|x| x.0 == 0).map(|x| (x.0, x.0 + 2, "O'".to_string())));
    if hits.len() != 1 {
        return n;
    }
    let text = n.text.clone();
    replace_hits(n, &text, hits)
}

/// `ethylene bis(4-nitrobenzoate)`, `propylene diacetate`: グリコールのジエステル → `ethane-1,2-diyl …`。
/// (`ethylene bis(dithiocarbamate)` は N でつながり、`diphosphate` は二リン酸でもあるので触らない)
fn alkylene_ester(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for (w, lit) in [("ethylene ", "ethane-1,2-diyl "), ("propylene ", "propane-1,2-diyl ")] {
        let Some(rest) = lo.strip_prefix(w) else { continue };
        if (rest.starts_with("di") || rest.starts_with("bis(")) && (rest.ends_with("ate") || rest.ends_with("ate)")) && !rest.contains([' ', ';']) && !matches!(rest, "bis(carbamate)" | "bis(dithiocarbamate)" | "bis(carbamodithioate)" | "bisdithiocarbamate") && !rest.contains("phosph") {
            let len = n.text.len();
            return assemble(&n, &[Piece::Lit(lit, 0), Piece::Src(w.len()..len)]);
        }
    }
    n
}

/// エステルのアルコールの語 `1,2-phenylene diacetate`, `1,4-phenylene bis(benzoate)` → `benzene-1,4-diyl ...`
pub(super) fn phenylene_ester(n: Normalized) -> Normalized {
    let n = alkylene_ester(n);
    let n = oo_ester(n);
    let n = thioperoxoate(n);
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 成分ごとに (`1,3-phenylene diacetate; methanol`)
    let mut hits = Vec::new();
    for (k, _) in lo.match_indices("-phenylene ") {
        // 前はロカントの組 `1,4` (語頭)
        let st = lo[..k].after_last(|c: char| !(c.is_ascii_digit() || c == ','));
        if k - st != 3 || !(st == 0 || lo.as_bytes()[st - 1] == b' ') {
            continue;
        }
        // (`bis(trihydrogen diphosphate)` は 1 語)
        let e = k + "-phenylene ".len();
        let after = lo[e..].split("; ").next().unwrap_or("").replace("hydrogen ", "hydrogen");
        // `1,2-phenylene diacetate dihydrochloride`
        let mut after = after.as_str();
        while let Some((a, _)) = after.rsplit_once(' ').filter(|x| ["hydrochloride", "hydrobromide", "hydroiodide", "hydriodide", "hydrofluoride", "hydrate"].iter().any(|w| x.1.ends_with(w))) {
            after = a;
        }
        if !["ate", "ate)", "ate]", "ate}", "ite", "ite)", "ite]", "ite}"].iter().any(|x| after.ends_with(x)) || after.contains(' ') {
            continue;
        }
        hits.push((st, e, format!("benzene-{}-diyl ", &t[st..k])));
    }
    if hits.is_empty() { n } else { replace_hits(n, &t, hits) }
}

/// 空白を落としたエステル `tert-Butyl(3-chloro-[1,1'-biphenyl]-2-yl)carbamate` → `tert-Butyl (...)carbamate`
/// (1 語だけの陰イオンは成分として成り立たないので、先頭のアルキルはエステルの基)。
pub(super) fn glued_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains(' ') || !lo.ends_with("ate") {
        return n;
    }
    // `Di-tert-butyl{…}imidodicarbonate`, `Bis(1,1-dimethylethyl)-[…]imidodicarbonate`
    if lo.ends_with("imidodicarbonate") {
        for a in ["di-tert-butyl", "di(tert-butyl)", "bis(1,1-dimethylethyl)", "dimethyl", "diethyl", "dibenzyl"] {
            let Some(r) = lo.strip_prefix(a) else { continue };
            let gap = usize::from(r.starts_with('-'));
            if r[gap..].starts_with(['(', '[', '{']) {
                return assemble(&n, &[Piece::Src(0..a.len()), Piece::Lit(" ", a.len()), Piece::Src(a.len() + gap..t.len())]);
            }
        }
    }
    for a in ["tert-butyl", "methyl", "ethyl", "benzyl", "propyl", "isopropyl", "butyl", "allyl"] {
        if lo.starts_with(a) && matches!(lo.as_bytes().get(a.len()), Some(b'(' | b'[')) {
            let mut close = match_close(&t, a.len());
            // `Methyl(X){Y}acetate`: 括弧が続いてもよい
            while let Some(c) = close.filter(|&c| matches!(t.as_bytes().get(c + 1), Some(b'(' | b'[' | b'{'))) {
                close = match_close(&t, c + 1);
            }
            // 括弧が語の最後の部分 (`...)carbamate`) の前で閉じるときだけ
            if close.is_some_and(|c| t[c + 1..].bytes().all(|x| x.is_ascii_lowercase())) {
                return assemble(&n, &[Piece::Src(0..a.len()), Piece::Lit(" ", a.len()), Piece::Src(a.len()..t.len())]);
            }
        }
    }
    n
}

/// 1 語のエステル `Ethyl-1-(...)cyclopentanecarboxylate`, `Methyl-2'-chloro-2,4'-bipyridine-3-carboxylate`:
/// 先頭の単純なアルキルの後のハイフンを空白にする (OPSIN・PubChem の読み)。
pub(super) fn hyphen_ester_alkyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains(' ') || lo.contains(';') || !(lo.ends_with("oate") || lo.ends_with("carboxylate") || lo.ends_with("sulfonate")) || lo.contains("ium") || lo.contains("id-") {
        return n;
    }
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "tert-butyl", "benzyl", "phenyl", "allyl"];
    // `(S)-methyl-2-amino-3-phenylpropanoate`, `(R,E)-tert-butyl-2-...`: 先頭の立体記述子は酸の語へ移す
    // (`trans-Methyl-4-…carboxylate`, `(+/-)-tert-butyl-2-…` も)
    let st = if let Some(w) = ["trans-", "cis-", "rac-", "(+/-)-", "(+)-", "(-)-"].iter().find(|w| lo.starts_with(**w)) {
        w.len()
    } else if lo.starts_with('(') {
        lo.find(")-").filter(|&c| lo[1..c].bytes().all(|x| matches!(x, b'r' | b's' | b'e' | b'z' | b',' | b'*') || x.is_ascii_digit())).map_or(0, |c| c + 2)
    } else {
        0
    };
    let body = ["di", "tri", ""].iter().find_map(|m| lo[st..].strip_prefix(m).and_then(|r| ALK.iter().find(|a| r.starts_with(&format!("{a}-"))).map(|a| st + m.len() + a.len())));
    let Some(k) = body else { return n };
    if !lo.as_bytes().get(k + 1).is_some_and(|c| c.is_ascii_digit()) {
        return n;
    }
    let pieces = [Piece::Src(st..k), Piece::Lit(" ", k), Piece::Src(0..st), Piece::Src(k + 1..t.len())];
    assemble(&n, &pieces)
}

/// `4-hydroxybenzyl alcohol 2-naphthoate`, `3-chloro-phenethyl alcohol acetate`: アルコールの後の有機酸の
/// 陰イオンの語はエステル (`4-hydroxybenzyl 2-naphthoate`)。塩基 (アミン) のある名前・無機酸は塩のまま
pub(super) fn alcohol_ester_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.rfind(" alcohol ") else { return n };
    let w = &lo[k + " alcohol ".len()..];
    // (`phthalate` などの二酸は半エステルのことがあるので対象外)
    if w.contains(' ') || !w.ends_with("ate") || w.starts_with("di") || w.starts_with("tri") || ["phthalate", "succinate", "maleate", "fumarate", "oxalate", "malonate", "tartrate", "citrate", "glutarate", "adipate"].iter().any(|x| w.ends_with(x)) {
        return n;
    }
    const INORGANIC: &[&str] = &["sulfate", "bisulfate", "nitrate", "phosphate", "perchlorate", "carbonate", "borate", "chlorate", "silicate"];
    if INORGANIC.iter().any(|x| w.ends_with(x)) {
        return n;
    }
    let head = &lo[..k];
    if ["amin", "amido", "pyrid", "piperid", "piperazin", "morpholin", "imidazol", "quinol", "pyrrolid", "azan", "guanid"].iter().any(|x| head.contains(x)) {
        return n;
    }
    replace_hits(n, &t, vec![(k, k + " alcohol".len(), String::new())])
}

pub(super) fn ol_locant_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(sp) = lo.rfind(' ') else { return n };
    let (head, tail) = (&lo[..sp], &lo[sp + 1..]);
    let Some((loc, acid)) = tail.split_once('-') else { return n };
    if loc.is_empty() || !loc.bytes().all(|c| c.is_ascii_digit()) || !acid.ends_with("ate") || !acid.bytes().all(|c| c.is_ascii_lowercase()) {
        return n;
    }
    let want = format!("-{loc}-ol");
    if !head.ends_with(&want) {
        // CAS `Cyclohexanol, 3,3,5-trimethyl-, 1-acetate` → `...cyclohexan-1-yl acetate`
        if loc == "1" && head.ends_with("anol") {
            let cut = sp - "ol".len();
            return replace_hits(n, &t, vec![(cut, sp + 1 + loc.len() + 1, "-1-yl ".to_string())]);
        }
        return n;
    }
    let cut = sp - "ol".len();
    replace_hits(n, &t, vec![(cut, sp + 1 + loc.len() + 1, "yl ".to_string())])
}

/// `di-tert-butyl dicarbonate`, `tert-butyl hydrogen dicarbonate`, `dimethyl disulfate`: エステルの語の後では二炭酸・二硫酸 (金属塩では 2 つの陰イオン)。
pub(super) fn dicarbonate_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    let mut start = 0;
    // 混合物は `;` で区切った成分ごとに
    for part in lo.split(';') {
        let end = start + part.len();
        let name = part.trim_start();
        if let Some((head, last)) = name.rsplit_once(' ') {
            let new = match last {
                "dicarbonate" => "pyrocarbonate",
                "disulfate" => "pyrosulfate",
                "diborate" => "pyroborate",
                "disilicate" => "pyrosilicate",
                "diphosphite" => "pyrophosphite",
                "diarsorate" => "pyroarsorate",
                _ => "",
            };
            let words = if last == "dicarbonate" { head.strip_suffix(" hydrogen").unwrap_or(head) } else { head };
            if !new.is_empty() && words.split(' ').all(|w| w.trim_end_matches([')', ']', '}']).ends_with("yl")) {
                hits.push((end - last.len(), end, new.to_string()));
            }
        }
        start = end + 1;
    }
    if hits.is_empty() { n } else { replace_hits(n, &t, hits) }
}

/// エステルの語の前の立体記述子 `(2S,4S)-1-benzyl 2-methyl 4-...pyrrolidine-1,2-dicarboxylate`: 記述子は母体の語のもの。
/// 一酸のエステルの語のロカント `4-ethyl 4'-hydroxy-[1,1'-biphenyl]-4-carboxylate` は落とす。
pub(super) fn ester_word_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(last_sp) = lo.rfind(' ') else { return n };
    let last = &lo[last_sp + 1..];
    let ester_end = ["carboxylate", "oate", "sulfonate", "carbothioate"].iter().any(|e| last.ends_with(e));
    if !ester_end || lo.contains(';') {
        return n;
    }
    let multi = ["dicarboxylate", "tricarboxylate", "dioate", "trioate", "disulfonate", "dicarbothioate"].iter().any(|e| last.ends_with(e));
    let is_ester_word = |w: &str| {
        let d = w.bytes().take_while(|c| c.is_ascii_digit()).count();
        d > 0 && w.as_bytes().get(d) == Some(&b'-') && w[d + 1..].ends_with("yl") && w[d + 1..].bytes().all(|c| c.is_ascii_alphabetic() || c == b'-')
    };
    // 先頭の `(2S,4S)-`
    if lo.starts_with('(') {
        if let Some(c) = lo.find(")-") {
            let inner = &lo[1..c];
            let rest = &t[c + 2..];
            let w0 = rest.split(' ').next().unwrap_or("");
            // `(2R)-2-methylheptyl (2S)-2-methylheptyl …dicarboxylate`, `(2S)-2-methylheptyl methyl …`: 2 は基のロカント
            let own = rest.split(' ').nth(1).is_some_and(|w| rest.split(' ').count() > 2 && !w.starts_with(|c: char| c.is_ascii_digit()));
            let multi = multi && !own;
            if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "rsez,'*".contains(ch)) && is_ester_word(&w0.to_ascii_lowercase()) && multi {
                // 最後の語 (母体) の前に移す
                let pieces = [Piece::Src(c + 2..last_sp + 1), Piece::Src(0..c + 2), Piece::Src(last_sp + 1..t.len())];
                return ester_word_stereo(assemble(&n, &pieces));
            }
            // `(1R,2R)-ethyl 2-aminocyclopentanecarboxylate`: 一酸のエステルの、立体中心のない単純な基の語の前の記述子も母体のもの
            let achiral = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "isopropyl", "propan-2-yl", "tert-butyl", "isobutyl", "2-methylpropyl", "benzyl", "phenyl", "allyl", "prop-2-enyl", "prop-2-en-1-yl", "cyclohexyl", "cyclopropyl"];
            if !multi && !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "rsez,'*".contains(ch)) && rest.split(' ').count() == 2 && achiral.contains(&w0.to_ascii_lowercase().as_str()) {
                let pieces = [Piece::Src(c + 2..last_sp + 1), Piece::Src(0..c + 2), Piece::Src(last_sp + 1..t.len())];
                return assemble(&n, &pieces);
            }
        }
    }
    if !multi {
        let w0 = lo.split(' ').next().unwrap_or("");
        // (ロカントが意味を持たない基で、酸の位置と同じときだけ: `2-methylpropyl` の 2 は基のもの)
        if is_ester_word(w0) && lo.split(' ').count() == 2 {
            let d = w0.find('-').unwrap();
            let simple = ["methyl", "ethyl", "tert-butyl", "benzyl", "phenyl"].contains(&&w0[d + 1..]);
            if simple && last.contains(&format!("-{}-carboxylate", &w0[..d])) {
                return assemble(&n, &[Piece::Src(d + 1..t.len())]);
            }
        }
    }
    n
}

/// 位置を付けたエステルの語 `1-ethyl 3-methyl piperidine-1,3-dicarboxylate`, `2-Tert-butyl 1-methyl ...`:
/// PubChem の `1-O-ethyl 3-O-methyl` にする (ロカントは酸の位置)。
pub(super) fn ester_word_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 混合物 (`…butanedioate; ethane`) は成分ごとに
    let mut hits: Vec<usize> = vec![];
    let mut base = 0;
    for part in lo.split(';') {
        let lead = part.len() - part.trim_start().len();
        hits.extend(ester_word_hits(part.trim()).into_iter().map(|h| base + lead + h));
        hits.extend(polyphosphate_hits(part.trim()).into_iter().map(|h| base + lead + h));
        base += part.len() + 1;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = vec![];
    let mut last_i = 0;
    for h in hits {
        // `3,4-dimethyl` → `O3,O4-dimethyl`
        let st = lo[..h].rfind(' ').map_or(0, |k| k + 1);
        if lo[st..h].contains(',') {
            pieces.push(Piece::Src(last_i..st));
            for (k, l) in lo[st..h].split(',').enumerate() {
                pieces.push(Piece::Lit(if k == 0 { "O" } else { ",O" }, st));
                pieces.push(Piece::Lit(l, st));
            }
            last_i = h;
            continue;
        }
        pieces.push(Piece::Src(last_i..h + 1));
        pieces.push(Piece::Lit("O-", h + 1));
        last_i = h + 1;
    }
    pieces.push(Piece::Src(last_i..t.len()));
    assemble(&n, &pieces)
}

/// `1,7-bis{[…]methyl} tetrahydrogen tetraphosphate`, `1-ethyl 3-methyl diphosphate`: ポリリン酸のリンの番号
/// (1, 3, 5, …。P-67.2.2.1) を付けたエステルの語。基は全体が括弧の中か、位置のない簡単なものだけ
/// (`1,3-dimethylbutyl diphosphate` は基自身のロカント)。
fn polyphosphate_hits(lo: &str) -> Vec<usize> {
    const PLAIN: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl", "tetradecyl", "hexadecyl", "octadecyl", "cyclopentyl", "cyclohexyl", "phenyl", "benzyl", "tert-butyl"];
    let mut toks: Vec<(usize, &str)> = vec![];
    let mut p = 0;
    for w in lo.split(' ') {
        toks.push((p, w));
        p += w.len() + 1;
    }
    let Some(n) = toks.pop().and_then(|t| if t.1.ends_with("imidodicarbonate") { Some(2) } else { crate::lexicon::ions::polyphosphate(t.1).map(|b| b.len() + 1) }) else { return vec![] };
    if toks.last().is_some_and(|t| t.1.ends_with("hydrogen")) {
        toks.pop();
    }
    let mut hits = vec![];
    while let Some((at, w)) = toks.pop() {
        let Some((locs, body)) = w.split_once('-') else { break };
        let nums: Vec<usize> = locs.split(',').filter_map(|x| x.parse().ok()).collect();
        if nums.len() != locs.split(',').count() || nums.iter().any(|x| x % 2 == 0 || *x > 2 * n - 1) {
            break;
        }
        let mult: &[&str] = match nums.len() {
            1 => &[""],
            2 => &["bis", "di"],
            3 => &["tris", "tri"],
            4 => &["tetrakis", "tetra"],
            _ => break,
        };
        let whole = |b: &str| {
            let mut depth = 0i32;
            b.starts_with(['(', '[', '{']) && b.char_indices().all(|(k, c)| {
                depth += matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32;
                depth > 0 || k + c.len_utf8() == b.len()
            })
        };
        if !mult.iter().filter_map(|m| body.strip_prefix(m)).any(|b| PLAIN.contains(&b.trim_start_matches('-')) || whole(b)) {
            break;
        }
        hits.push(at + locs.len());
    }
    hits.reverse();
    hits
}

/// `O-` を入れるハイフンの位置。
pub(super) fn ester_word_hits(lo: &str) -> Vec<usize> {
    let last = lo.rsplit(' ').next().unwrap_or("");
    if !["dicarboxylate", "tricarboxylate", "tetracarboxylate", "pentacarboxylate", "hexacarboxylate", "dioate", "trioate", "disulfonate", "dicarbothioate"].iter().any(|e| last.ends_with(e)) {
        return vec![];
    }
    // 先頭から続く `<数字>-<アルキル>` の語
    let mut words: Vec<usize> = vec![];
    let mut p = 0;
    let mut nested = false;
    while let Some(sp) = lo[p..].find(' ').map(|k| p + k) {
        let w = &lo[p..sp];
        let mut d = w.bytes().take_while(|c| c.is_ascii_digit()).count();
        // `4a-ethyl` (縮合原子のロカント), `1'-tert-butyl` (スピロの後ろの成分)
        if d > 0 && w.as_bytes().get(d).is_some_and(|c| c.is_ascii_lowercase()) && w.as_bytes().get(d + 1) == Some(&b'-') {
            d += 1;
        }
        while d > 0 && w.as_bytes().get(d) == Some(&b'\'') {
            d += 1;
        }
        // `2-tert-butyl 3,4-dimethyl …-2,3,4-tricarboxylate`: ロカントの並び + 倍数
        let mut body = &w[(d + 1).min(w.len())..];
        let list = w.bytes().take_while(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')).count();
        let many = ["tricarboxylate", "tetracarboxylate", "pentacarboxylate", "hexacarboxylate"].iter().any(|e| last.ends_with(e));
        if d > 0 && list > d && many && w.as_bytes().get(list) == Some(&b'-') {
            let k = w[..list].split(',').count();
            let mult: &[&str] = match k {
                2 => &["bis", "di"],
                3 => &["tris", "tri"],
                4 => &["tetrakis", "tetra"],
                5 => &["pentakis", "penta"],
                _ => &[],
            };
            let Some(m) = mult.iter().find(|m| w[list + 1..].starts_with(**m)) else { break };
            d = list;
            body = &w[list + 1 + m.len()..];
        }
        let yl = body.trim_start_matches(['(', '[', '{']).trim_end_matches([')', ']', '}']);
        if d == 0 || w.as_bytes().get(d) != Some(&b'-') || !(yl.ends_with("yl") || matches!(yl, "deuterio" | "tritio" | "nitro")) || yl.starts_with("o-") {
            break;
        }
        // `10-(2-methylbicyclo[3.2.0]heptan-3-yl)`: 語全体が括弧の中
        if body.contains(['[', '{']) || yl.contains('(') {
            let mut depth = 0i32;
            let whole = body.starts_with(['(', '[', '{']) && body.char_indices().all(|(k, c)| {
                depth += matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32;
                depth > 0 || k + 1 == body.len()
            });
            if !whole {
                break;
            }
            nested = true;
        }
        words.push(p + d);
        p = sp + 1;
    }
    // 括弧の語を含むときは、残りが酸の語だけの形に限る
    if words.len() < 2 || p >= lo.len() || nested && lo[p..].contains(' ') {
        return vec![];
    }
    // 酸の位置は重ならず、`…-1,3-dicarboxylate` の並びの中にある (`4-chlorophenyl 4-methylpentyl benzene-1,3-dicarboxylate`)
    let nums: Vec<&str> = words.iter().map(|&w| lo[..w].rfind(' ').map_or(&lo[..w], |k| &lo[k + 1..w])).collect();
    let own: Vec<&str> = last.strip_suffix("-dicarboxylate").and_then(|h| h.rsplit_once('-')).map(|(_, l)| l.split(',').collect()).unwrap_or_default();
    // (`4-ethyl 4-methyl …-4,4-dicarboxylate`, `1-tert-butyl 4-ethyl 4-methyl …-1,4,4-tricarboxylate` は、並びにある数まで重なってよい)
    let all: Vec<&str> = ["-dicarboxylate", "-tricarboxylate", "-tetracarboxylate"].iter().find_map(|e| last.strip_suffix(e)).and_then(|h| h.rsplit_once('-')).map(|(_, l)| l.split(',').collect()).unwrap_or_default();
    let count = |v: &[&str], x: &str| v.iter().filter(|y| **y == x).count();
    let gem = nums.iter().all(|x| count(&nums, x) <= count(&all, x));
    if !gem && nums.iter().enumerate().any(|(i, x)| nums[..i].contains(x)) {
        return vec![];
    }
    {
        if own.len() == 2 && own.iter().all(|x| x.bytes().all(|c| c.is_ascii_digit())) && nums.iter().any(|x| !own.contains(x)) {
            return vec![];
        }
    }
    // 位置のない鎖の二酸 (`2-butoxyethyl 2-ethylhexyl hexanedioate`): 酸の位置は 1 と末端だけ。ほかの数は基のロカント
    if !last.bytes().any(|c| c.is_ascii_digit()) {
        const STEMS: &[&str] = &["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
        let stem = last.trim_end_matches("dioate").trim_end_matches('e').trim_end_matches("an");
        let Some(len) = STEMS.iter().position(|s| stem == *s).map(|k| k + 1) else { return words };
        let ok = words.iter().all(|&w| {
            let num: String = lo[w - lo[..w].bytes().rev().take_while(|c| c.is_ascii_digit()).count()..w].to_string();
            num == "1" || num == len.to_string()
        });
        if !ok {
            return vec![];
        }
    }
    words
}

/// 糖・ヌクレオシドの CAS のエステルの語 `X 3',5'-dibenzoate`, `X 5'-triphosphate`:
/// O-アシルの接頭語にする (`O3',O5'-dibenzoyl-X`)。
pub(super) fn primed_ester_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let (base, word) = (&t[..sp], &t[sp + 1..]);
    if base.contains(' ') || base.is_empty() {
        return n;
    }
    let lc = base.to_ascii_lowercase();
    let nucleoside = ["uridine", "thymidine", "cytidine", "adenosine", "guanosine", "inosine", "xanthosine"].iter().any(|x| lc.ends_with(x));
    // ステロイド (系統名にした慣用名を含む): ' のないロカントも O の位置
    let steroid = ["estr", "gona", "androst", "pregn", "cholest", "cholan", "ergost", "stigmast"].iter().chain(TERPENE_STEMS).any(|x| lc.contains(x)) && (lc.ends_with("ol") || lc.ends_with("one"));
    // ロカント
    let b = word.as_bytes();
    let mut q = 0;
    let mut locs: Vec<&str> = vec![];
    while q < b.len() && b[q].is_ascii_digit() {
        let st = q;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        let d = q;
        while q < b.len() && b[q] == b'\'' {
            q += 1;
        }
        if q == d && !steroid {
            return n;
        }
        locs.push(&word[st..q]);
        if b.get(q) == Some(&b',') {
            q += 1;
        }
    }
    let body = if locs.is_empty() {
        if !nucleoside && !steroid {
            return n;
        }
        word
    } else {
        let Some(r) = word[q..].strip_prefix('-') else { return n };
        r
    };
    // 倍数
    let (mult, acyl) = [("tetra", 4), ("tri", 3), ("di", 2), ("mono", 1)]
        .iter()
        .find_map(|(m, k)| body.strip_prefix(m).map(|r| (*k, r)))
        .unwrap_or((1, body));
    let phos = |k: usize| -> Option<&'static str> {
        match k {
            1 => Some("phosphono"),
            2 => Some("[hydroxy(phosphonooxy)phosphoryl]"),
            3 => Some("[hydroxy-[hydroxy(phosphonooxy)phosphoryl]oxyphosphoryl]"),
            _ => None,
        }
    };
    let (yl, k_loc): (String, usize) = if acyl == "phosphate" {
        // `5'-triphosphate` は 1 つの位置の三リン酸。ロカントがなければ 5'
        let locs_n = if locs.is_empty() { 1 } else { locs.len() };
        if locs_n == 1 {
            (phos(mult).unwrap_or("").to_string(), 1)
        } else if mult == locs_n {
            ("phosphono".to_string(), locs_n)
        } else {
            return n;
        }
    } else {
        // `S-propyl 4'-pentyl[1,1'-biphenyl]-4-carbothioate`: 置換基 + 環の名前の陰イオンはエステルの語でない
        if acyl.contains('[') || acyl.contains(|c: char| c.is_ascii_digit()) {
            return n;
        }
        let yl = if let Some(x) = acyl.strip_suffix("oate") {
            format!("{x}oyl")
        } else if let Some(x) = acyl.strip_suffix("sulfonate") {
            format!("{x}sulfonyl")
        } else {
            match acyl {
                "acetate" => "acetyl".into(),
                "benzoate" => "benzoyl".into(),
                "formate" => "formyl".into(),
                "propionate" => "propionyl".into(),
                "butyrate" => "butyryl".into(),
                "isobutyrate" => "isobutyryl".into(),
                "pivalate" => "pivaloyl".into(),
                "carbamate" => "carbamoyl".into(),
                "valerate" => "pentanoyl".into(),
                "propanoate" => "propanoyl".into(),
                _ => return n,
            }
        };
        if locs.len() != mult {
            return n;
        }
        (yl, mult)
    };
    if yl.is_empty() || locs.is_empty() && !nucleoside && !steroid {
        return n;
    }
    let locs: Vec<String> = if locs.is_empty() { vec![if steroid { "3".into() } else { "5'".into() }] } else { locs.iter().map(|x| x.to_string()).collect() };
    let mult_s = match k_loc {
        1 => "",
        2 => "di",
        3 => "tri",
        _ => "tetra",
    };
    let pre = format!("{}-{mult_s}{yl}-", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
    // 全体の立体 `(3beta,17beta)-Androst-5-ene-3,17-diol` はその後ろに入れる
    let st = if base.starts_with('(') {
        base.find(")-").filter(|&c| base[1..c].chars().all(|ch| ch.is_ascii_alphanumeric() || ",'*".contains(ch))).map_or(0, |c| c + 2)
    } else {
        0
    };
    let pieces = [Piece::Src(0..st), Piece::Lit(&pre, st), Piece::Src(st..sp)];
    assemble(&n, &pieces)
}

/// ラクトンの接尾語 `-olide` (P-65.6.3.5.1): `pimara-7,15-dien-19,6-olide` は C19 のカルボキシ基と C6 の O の環状エステル。
/// `6,19-epoxypimara-7,15-dien-19-one` と同じ構造なので、そう書き直す。鎖の `butan-4-olide` は 1 と 4 の間
/// (`1,4-epoxybutan-1-one`)。
pub(super) fn olide_lactone(mut n: Normalized) -> Normalized {
    // `…cholestatrieno-26,23-lactone` = `…cholestatrien-26,23-olide`
    if let Some(h) = n.text.to_ascii_lowercase().strip_suffix("-lactone") {
        let w = h.trim_end_matches(|c: char| c.is_ascii_digit() || c == ',');
        if h.len() - w.len() >= 3 && ["eno-", "ano-", "yno-"].iter().any(|x| w.ends_with(x)) {
            let (k, e, l) = (w.len() - 2, h.len(), n.text.len());
            n = assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 1..e), Piece::Lit("-olide", e), Piece::Src(l..l)]);
        }
    }
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let Some(i) = lc.find("-olide") else { return n };
    let e = i + "-olide".len();
    if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    // 位置番号の始まり (前の `-`)
    let Some(j) = lc[..i].rfind('-') else { return n };
    let loc = &lc[j + 1..i];
    let parts: Vec<&str> = loc.split(',').collect();
    let num = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
    let face = |x: &str| {
        let d = x.find(|c: char| !c.is_ascii_digit()).unwrap_or(x.len());
        d > 0 && matches!(&x[d..], "" | "alpha" | "beta")
    };
    let (prefix, one) = match parts.as_slice() {
        [a, b] if num(a) && face(b) => (format!("{},{}-epoxy-", &t[j + 1 + a.len() + 1..i], a), a.to_string()),
        // 逆順 (`eremophil-7(11)-en-8beta,12-olide`): 面の記述子の付いた方が O の炭素、番号だけの方がカルボニル
        [a, b] if num(b) && face(a) && !num(a) => (format!("{},{}-epoxy-", &t[j + 1..j + 1 + a.len()], b), b.to_string()),
        [a] if num(a) && lc[..j].ends_with('n') => (format!("1,{a}-epoxy-"), "1".to_string()),
        _ => return n,
    };
    // 語の始め。全体の立体 `(1beta,4E,...)-` の後ろに入れる
    let w = lc[..j].rfind(' ').map_or(0, |k| k + 1);
    let ins = if lc[w..].starts_with('(') {
        let mut depth = 0;
        let mut close = None;
        for (k, c) in lc[w..j].char_indices() {
            match c {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(w + k);
                        break;
                    }
                }
                _ => {}
            }
        }
        match close {
            Some(c) if lc.as_bytes().get(c + 1) == Some(&b'-') && lc[w + 1..c].chars().all(|ch| ch.is_ascii_alphanumeric() || ",'*".contains(ch)) => c + 2,
            _ => w,
        }
    } else {
        w
    };
    let suffix = format!("{one}-one");
    let pieces = [Piece::Src(0..ins), Piece::Lit(&prefix, ins), Piece::Src(ins..j + 1), Piece::Lit(&suffix, j + 1), Piece::Src(e..t.len())];
    assemble(&n, &pieces)
}

/// `oxetan-2-yl dihydrogen phosphite` = P(OR)(OH)2: `dihydroxy(oxetan-2-yloxy)phosphane` にする。
pub(super) fn dihydrogen_phosphite(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(w) = lo.strip_suffix(" dihydrogen phosphite") else { return n };
    // `(2,2-dimethyl-3-phenoxypropyl) dihydrogen phosphite`: 語全体の括弧
    let (a, z) = if w.starts_with('(') && w.ends_with(')') && match_close(w, 0) == Some(w.len() - 1) { (1, w.len() - 1) } else { (0, w.len()) };
    let w = &w[a..z];
    if w.contains(' ') || !w.ends_with("yl") || w.ends_with("diyl") {
        return n;
    }
    let dh_start = t.len() - "dihydrogen phosphite".len();
    let dh_end = dh_start + "dihydrogen".len();
    let ph_start = t.len() - "phosphite".len();
    let pieces = [
        Piece::Map("dihydroxy", dh_start..dh_end),
        Piece::Map("(", dh_start..t.len()),
        Piece::Src(a..z),
        Piece::Map("oxy)phosphane", ph_start..t.len()),
    ];
    assemble(&n, &pieces)
}

/// `phenylboronic acid pinacol ester`, `imidazole-4-boronic acid pinacol ester`
/// = 2-(...)-4,4,5,5-tetramethyl-1,3,2-dioxaborolane
pub(super) fn pinacol_boronate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(stem) = lo.strip_suffix("boronic acid pinacol ester").or_else(|| lo.strip_suffix("boronic acid, pinacol ester")) else { return n };
    if stem.is_empty() || stem.contains(' ') {
        return n;
    }
    // 基の名前: `...phenyl` はそのまま、`...imidazole-4-` は `...imidazol-4-yl`
    let mut pieces = vec![Piece::Lit("2-[", 0)];
    if stem.ends_with("yl") {
        pieces.push(Piece::Src(0..stem.len()));
    } else if let Some(s2) = stem.strip_suffix('-') {
        let Some(h) = s2.rfind('-') else { return n };
        let ring = &s2[..h];
        let cut = if ring.ends_with('e') { h - 1 } else { h };
        pieces.push(Piece::Src(0..cut));
        pieces.push(Piece::Src(h..s2.len()));
        pieces.push(Piece::Lit("-yl", s2.len()));
    } else {
        return n;
    }
    pieces.push(Piece::Lit("]-4,4,5,5-tetramethyl-1,3,2-dioxaborolane", t.len()));
    assemble(&n, &pieces)
}

/// wwPDB の配位子名 `(2~{R},3~{S})-...`, `~{N}-(2-chloranyl-6-methylphenyl)`, `1~{H}-indol`: `~{...}` はイタリック。
/// 中身だけ残す (1 文字の記述子 r/s/n/e/z/h は大文字)
/// コリンの O-アシル (`acetylcholine`, `3,4-dimethoxycinnamoylcholine`, `phosphonocholine`):
/// 体系名 `2-[(X)oxy]-N,N,N-trimethylethan-1-aminium` に (コリンの骨格の既定の置換位置は C なので)
pub(super) fn acyl_choline(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `succinyldicholine`: 二酸のビスエステル
    if let Some(i) = lo.find("yldicholine") {
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let acyl = &t[ws..i + 2];
        if acyl.ends_with("inyl") || acyl.ends_with("oyl") || acyl.ends_with("aryl") {
            let lit = format!("N,N,N,N',N',N'-hexamethyl-2,2'-[{acyl}bis(oxy)]bis(ethan-1-aminium)");
            let e = i + "yldicholine".len();
            return assemble(&n, &[Piece::Src(0..ws), Piece::Lit(&lit, ws), Piece::Src(e..t.len())]);
        }
    }
    let Some(i) = lo.find("choline") else { return n };
    let e = i + "choline".len();
    if lo[e..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '-') {
        return n;
    }
    let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
    let mut acyl = &t[ws..i];
    if let Some(x) = acyl.strip_prefix("O-") {
        acyl = x;
    }
    let al = acyl.to_ascii_lowercase();
    const ACYL: &[&str] = &["oyl", "acetyl", "butyryl", "propionyl", "valeryl", "formyl", "carbamyl", "phosphono", "succinyl", "malonyl", "sulfo"];
    if acyl.is_empty() || al.contains("glycero") || !ACYL.iter().any(|a| al.ends_with(a)) {
        return n;
    }
    let lit = format!("2-[({acyl})oxy]-N,N,N-trimethylethan-1-aminium");
    assemble(&n, &[Piece::Src(0..ws), Piece::Lit(&lit, ws), Piece::Src(e..t.len())])
}

/// `1-(2-hydroxyethyl) (2Z)-2-Butenedioate`, `mono(2-cyanoethyl) butanedioate` (CAS の部分エステル): 置換基のない
/// 対称な二酸のエステルが 1 つだけ → `2-hydroxyethyl hydrogen (2Z)-2-butenedioate`
pub(super) fn cas_monoester_of_diacid(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.find(' ') else { return n };
    if t[sp + 1..].contains(' ') {
        return n;
    }
    let last = t[sp + 1..].to_ascii_lowercase();
    // 酸の語: (立体)-(ロカント)-語幹 + an/en + edioate (置換基なし)
    let core = last.strip_prefix('(').map_or(last.as_str(), |r| r.split_once(")-").map_or(r, |x| x.1));
    let core = core.trim_start_matches(|c: char| c.is_ascii_digit() || c == '-');
    let stems = ["ethane", "propane", "butane", "butene", "pentane", "hexane", "heptane", "octane", "nonane", "decane", "but-2-ene"];
    if !core.ends_with("dioate") || !stems.iter().any(|st| core == format!("{st}dioate")) {
        return n;
    }
    let w = &t[..sp];
    let group = if let Some(r) = w.strip_prefix("1-").or_else(|| w.strip_prefix("mono")) {
        r
    } else {
        return n;
    };
    // 1 つの基: `(2-hydroxyethyl)` か `2-propen-1-yl` などの 1 語
    let inner = if group.starts_with(['(', '[']) && group.ends_with([')', ']']) { &group[1..group.len() - 1] } else { group };
    if inner.is_empty() || !(inner.ends_with("yl") || inner.ends_with("yl)") || inner.ends_with("yl]")) || inner.starts_with(',') {
        return n;
    }
    let s0 = w.len() - group.len() + (group.len() - inner.len()) / 2;
    assemble(&n, &[Piece::Src(s0..s0 + inner.len()), Piece::Lit(" hydrogen", sp), Piece::Src(sp..t.len())])
}

/// `1-Ethyl 3-methyl malonate`, `1-(4-tert-butylphenyl) 2-phenyl phthalate`: ロカントの付いたエステルの語と慣用名の二酸
/// → 系統名 (`propanedioate`, `benzene-1,2-dicarboxylate`)。ロカントはその酸の炭素 (環なら環の位置)
pub(super) fn locant_esters_of_trivial_diacid(n: Normalized) -> Normalized {
    // (慣用名, 系統名, 2 つ目のエステルのロカント)
    const ACIDS: &[(&str, &str, u8)] = &[
        ("malonate", "propanedioate", b'3'),
        ("succinate", "butanedioate", b'4'),
        ("glutarate", "pentanedioate", b'5'),
        ("adipate", "hexanedioate", b'6'),
        ("pimelate", "heptanedioate", b'7'),
        ("suberate", "octanedioate", b'8'),
        ("azelate", "nonanedioate", b'9'),
        ("terephthalate", "benzene-1,4-dicarboxylate", b'4'),
        ("isophthalate", "benzene-1,3-dicarboxylate", b'3'),
        ("phthalate", "benzene-1,2-dicarboxylate", b'2'),
        ("fumarate", "(2E)-but-2-enedioate", b'4'),
        ("maleate", "(2Z)-but-2-enedioate", b'4'),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.rfind(' ') else { return n };
    let Some(&(_, to, hi)) = ACIDS.iter().find(|(a, _, _)| lo[k + 1..] == **a) else { return n };
    // 前の語 (2 つ以上) がどれも `1-ethyl`, `3-(...)` のようにロカントで始まる
    let words: Vec<&str> = lo[..k].split(' ').collect();
    if words.len() != 2 || !words.iter().all(|w| w.as_bytes().first().is_some_and(u8::is_ascii_digit) && w.as_bytes().get(1) == Some(&b'-') && (w.ends_with("yl") || w.ends_with(']') || w.ends_with(')'))) {
        return n;
    }
    // ロカントは 1 と末端 (`2-hydroxyethyl 4-hydroxybutyl phthalate` は置換基のロカント)
    let mut ls: Vec<u8> = words.iter().map(|w| w.as_bytes()[0]).collect();
    ls.sort();
    if ls != [b'1', hi] {
        return n;
    }
    replace_hits(n, &t, vec![(k + 1, t.len(), to.to_string())])
}

/// `2,2-difluoroethyldifluoromethyl ether`, `isopropyldichloromethyl ether`: 1 語に続けた 2 つの基。
/// アルキル・アシルの後の (ジ・トリ)ハロメチルは別の基 (`phenyldichloromethyl ether` は α-ハロベンジル)
pub(super) fn glued_halomethyl_ether(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(w) = [" ether", " sulfide", " ketone"].iter().find_map(|x| lo.strip_suffix(x)) else { return n };
    if w.contains(' ') || !w.is_ascii() {
        return n;
    }
    for h in ["fluoromethyl", "chloromethyl", "bromomethyl"] {
        let Some(r) = w.strip_suffix(h) else { continue };
        let r = r.strip_suffix("di").or_else(|| r.strip_suffix("tri")).unwrap_or(r);
        if !r.ends_with("yl") || r.len() < 5 || ["phenyl", "tolyl", "naphthyl", "pyridyl", "thienyl", "furyl", "xylyl", "mesityl", "biphenylyl"].iter().any(|x| r.ends_with(x)) {
            return n;
        }
        let k = r.len();
        return assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k..t.len())]);
    }
    n
}
