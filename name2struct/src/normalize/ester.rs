//! エステル・エーテル・ケトンの官能種類名の語。

use super::Normalized;
use super::natural::TERPENE_STEMS;
use super::rewrite::{Piece, assemble, match_close, matching_close, replace_hits};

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
        return n.removed(k..k + 8);
    }
    n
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
    replace_hits(n, vec![(k, k + " alcohol".len(), String::new())])
}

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
            return n.replaced(k..k + loc.len(), rep);
        }
    }
    n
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
    if !mults.iter().any(|m| rest.starts_with(m)) || !(rest.ends_with("yl") || rest.ends_with("yl)")) {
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
            return repeated_locant_ester(n.removed(k..k + 6));
        }
    }
    n
}

/// CAS `[1,1'-Biphenyl]-4-ol, 4'-fluoro-, 4-acetate` (倒置を戻すと `...biphenyl-4-ol 4-acetate`): 同じ位置の
/// OH のエステル `...biphenyl-4-yl acetate`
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
            return replace_hits(n, vec![(cut, sp + 1 + loc.len() + 1, "-1-yl ".to_string())]);
        }
        return n;
    }
    let cut = sp - "ol".len();
    replace_hits(n, vec![(cut, sp + 1 + loc.len() + 1, "yl ".to_string())])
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
            if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "rsez,'*".contains(ch)) && is_ester_word(&w0.to_ascii_lowercase()) && multi {
                // 最後の語 (母体) の前に移す
                let pieces = [Piece::Src(c + 2..last_sp + 1), Piece::Src(0..c + 2), Piece::Src(last_sp + 1..t.len())];
                return ester_word_stereo(assemble(&n, &pieces));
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

thread_local! {
    /// `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester`: 先頭の R/S をエステルの名前全体の前に置いて読み直す
    pub static LEAD_STEREO_FRONT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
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
        base += part.len() + 1;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = vec![];
    let mut last_i = 0;
    for h in hits {
        pieces.push(Piece::Src(last_i..h + 1));
        pieces.push(Piece::Lit("O-", h + 1));
        last_i = h + 1;
    }
    pieces.push(Piece::Src(last_i..t.len()));
    assemble(&n, &pieces)
}

/// `O-` を入れるハイフンの位置。
fn ester_word_hits(lo: &str) -> Vec<usize> {
    let last = lo.rsplit(' ').next().unwrap_or("");
    if !["dicarboxylate", "tricarboxylate", "dioate", "trioate", "disulfonate", "dicarbothioate"].iter().any(|e| last.ends_with(e)) {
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
        let body = &w[(d + 1).min(w.len())..];
        let yl = body.trim_start_matches('(').trim_end_matches(')');
        if d == 0 || w.as_bytes().get(d) != Some(&b'-') || !yl.ends_with("yl") || yl.starts_with("o-") {
            break;
        }
        // `10-(2-methylbicyclo[3.2.0]heptan-3-yl)`: 語全体が括弧の中
        if body.contains('[') || yl.contains('(') {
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

/// PubChem の `Ethyl-4-bromobutyrate`, `tert-Butyl-4-(...)piperidine-1-carboxylate`, `Methyl-2-(...)acetate`:
/// エステルのアルキルと陰イオンの語がハイフンでつながっている。名前の頭のアルキルの後に位置番号が続き、
/// 全体が `-ate` で終わるなら、ハイフンを空白にしてエステルとして読む。
pub(super) fn hyphenated_ester_alkyl(n: Normalized) -> Normalized {
    const ALKYL: &[&str] = &[
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "t-butyl", "pentyl", "hexyl", "heptyl", "octyl", "benzyl", "allyl", "phenyl", "vinyl",
        "2-ethylhexyl", "cyclohexyl", "n-butyl", "n-propyl",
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
    if !lc.as_bytes().get(k + gap).is_some_and(|c| c.is_ascii_digit()) {
        return n;
    }
    // 最初の語が陰イオンの語 (`...carboxylate`, `...butyrate`)。塩の語 (`hydrochloride`) は後ろに残ってもよい。
    // 2 語なら後ろが `carboxylate` などの接尾語の語 (`Ethyl-2-isopropyl-5-pyrimidine carboxylate`)
    let words: Vec<&str> = lc.split(' ').filter(|w| !matches!(*w, "hydrochloride" | "hydrobromide" | "dihydrochloride" | "salt" | "hydrate")).collect();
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
    n.replaced(k..k + gap, " ")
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
    let st = if lo.starts_with('(') {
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

/// 空白を落としたエステル `tert-Butyl(3-chloro-[1,1'-biphenyl]-2-yl)carbamate` → `tert-Butyl (...)carbamate`
/// (1 語だけの陰イオンは成分として成り立たないので、先頭のアルキルはエステルの基)。
pub(super) fn glued_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains(' ') || !lo.ends_with("ate") {
        return n;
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
                return n.inserted(a.len(), " ");
            }
        }
    }
    n
}

/// `...-3-carboxylic acid(2-chlorophenyl)amide`: 空白の抜け → `... acid (2-chlorophenyl)amide`
pub(super) fn glued_acid_amide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("acid(") else { return n };
    let p = k + 4;
    let b = lo.as_bytes();
    let mut depth = 0;
    for (j, &c) in b.iter().enumerate().skip(p) {
        match c {
            b'(' | b'[' => depth += 1,
            b')' | b']' => {
                depth -= 1;
                if depth == 0 {
                    if lo[j + 1..].starts_with("amide") {
                        return n.inserted(p, " ");
                    }
                    return n;
                }
            }
            _ => {}
        }
    }
    n
}

/// `[4-(trifluoromethyl)phenyl](1H-indol-2-yl) ketone`: 2 つの括弧の基を 1 語にした官能種類名 → 2 語
pub(super) fn glued_bracket_pair_class(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let class = t[sp + 1..].to_ascii_lowercase();
    if !matches!(class.as_str(), "ketone" | "ether" | "sulfide" | "sulfone" | "sulfoxide") {
        return n;
    }
    let w0 = t[..sp].rfind(' ').map_or(0, |k| k + 1);
    let w = &t.as_bytes()[w0..sp];
    if !matches!(w.first(), Some(b'(' | b'[')) || !matches!(w.last(), Some(b')' | b']')) {
        return n;
    }
    let mut depth = 0i32;
    let mut cut = None;
    for (i, &c) in w.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 && i + 1 < w.len() {
                    if cut.is_some() || !matches!(w[i + 1], b'(' | b'[') {
                        return n;
                    }
                    cut = Some(i + 1);
                }
            }
            _ => {}
        }
    }
    let Some(c) = cut else { return n };
    let k = w0 + c;
    n.inserted(k, " ")
}

/// `(trifluoromethyl)(4-methylphenyl) sulfone`: 括弧で並べた 2 つの基を語に分ける。
pub(super) fn paired_class_groups(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const CLASS: &[&str] = &[" sulfone", " sulfoxide", " sulfide", " ether", " ketone", " selenide", " disulfide"];
    let Some(cw) = CLASS.iter().find(|c| lo.ends_with(*c)) else { return n };
    let w_end = t.len() - cw.len();
    if !t.starts_with('(') || t[..w_end].contains(' ') {
        return n;
    }
    let Some(c1) = matching_close(&t[..w_end]) else { return n };
    if t.as_bytes().get(c1 + 1) != Some(&b'(') {
        return n;
    }
    let Some(c2) = matching_close(&t[c1 + 1..w_end]).map(|k| k + c1 + 1) else { return n };
    if c2 + 1 != w_end {
        return n;
    }
    let pieces = [
        Piece::Src(1..c1),
        Piece::Lit(" ", c1),
        Piece::Src(c1 + 2..c2),
        Piece::Src(w_end..t.len()),
    ];
    assemble(&n, &pieces)
}

/// 官能種類名の `mono(p-nonylphenyl) ether`, `mono-trimethylsilyl ether`: mono の付いた置換基の語から mono と括弧を外す
/// (`... glycol p-nonylphenyl ether`)。
pub(super) fn mono_class_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !(lo.ends_with(" ether") || lo.ends_with(" ester")) {
        return n;
    }
    let end = t.len() - 6;
    let Some(sp) = lo[..end].rfind(' ') else { return n };
    let w = &lo[sp + 1..end];
    let pieces = if w.starts_with("mono(") {
        if matching_close(&w[4..]) != Some(w.len() - 5) {
            return n;
        }
        vec![Piece::Src(0..sp + 1), Piece::Src(sp + 6..end - 1), Piece::Src(end..t.len())]
    } else if w.starts_with("mono-") && w.len() > 5 && w.as_bytes()[5].is_ascii_alphanumeric() {
        vec![Piece::Src(0..sp + 1), Piece::Src(sp + 6..t.len())]
    } else {
        return n;
    };
    assemble(&n, &pieces)
}

/// エステルのアルコールの語 `1,2-phenylene diacetate`, `1,4-phenylene bis(benzoate)` → `benzene-1,4-diyl ...`
pub(super) fn phenylene_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("-phenylene ") else { return n };
    // 前はロカントの組 `1,4` (語頭)
    let st = lo[..k].rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |i| i + 1);
    let locs = &lo[st..k];
    if locs.len() != 3 || !(st == 0 || lo.as_bytes()[st - 1] == b' ') {
        return n;
    }
    let after = &lo[k + "-phenylene ".len()..];
    let word = after.split(' ').next().unwrap_or("");
    if !(word.ends_with("ate") || word.ends_with("ate)")) || after.contains(' ') {
        return n;
    }
    let lit = format!("benzene-{}-diyl ", &t[st..k]);
    n.replaced(st..k + "-phenylene ".len(), &lit)
}
