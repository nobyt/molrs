//! 綴りの異形・慣用の句・倍数の書き方を揃える。

use super::Normalized;
use super::rewrite::{Piece, assemble, replace_hits};
use super::spelling_table::{Place, VARIANTS, Variant};

/// 綴りの異形を一つに揃える (`sulphate`, `carboxaldehyde`, `furan-2-carboxamido`, `2,6-xylyl`)。
pub(super) fn spelling_variants(mut n: Normalized) -> Normalized {
    let mut lo = n.text.to_ascii_lowercase();
    for &Variant { from, to, place, not_before } in VARIANTS {
        // `4-(3-carbamoylpyridin-1-ium-1-yl)butanoic acid chloride`: 陽イオンがあれば酸と塩化物イオンの塩
        // (PubChem の書き方)。酸ハロゲン化物にしない
        if (from.contains("acid chloride") || from.contains("acid bromide")) && lo.contains("ium") {
            continue;
        }
        let mut pieces: Vec<Piece> = Vec::new();
        let mut last = 0;
        for (i, _) in lo.match_indices(from) {
            let prev = lo[..i].chars().next_back();
            let at_word_start = prev.is_none_or(|c| !c.is_ascii_alphanumeric() && c != '-' || c == ' ');
            if place == Place::Inner && prev.is_none_or(|c| matches!(c, ' ' | '(' | '[' | '{')) {
                continue;
            }
            // `5-O-toluoyl`, `3,5-di-O-toluoyl`: 大文字の O- は糖の O の位置 (o-toluoyl ではない)
            if from.starts_with("o-") && n.text.as_bytes()[i] == b'O' && i >= 2 && n.text.as_bytes()[i - 1] == b'-' && (n.text.as_bytes()[i - 2].is_ascii_digit() || lo[..i].ends_with("di-") || lo[..i].ends_with("tri-") || lo[..i].ends_with("tetra-")) {
                continue;
            }
            if place == Place::Head && !at_word_start {
                continue;
            }
            // `dibenzo[c,h]xanthylium`: 縮合名の xanthylium は 10 位が O ではない
            if from == "xanthylium" && matches!(prev, Some(']' | ')')) {
                let close = if prev == Some(']') { '[' } else { '(' };
                if let Some(o) = lo[..i - 1].rfind(close) {
                    let inner = &lo[o + 1..i - 1];
                    if inner.len() <= 24 && !inner.contains("yl") && !inner.contains('(') {
                        continue;
                    }
                }
            }
            if !not_before.is_empty() && lo[i + from.len()..].starts_with(not_before) {
                continue;
            }
            if i < last {
                continue;
            }
            // `N-benzyl-2-pyrimidin-2-ylthioacetamide` (PubChem): 2 位の ...ylthio (スルファニル) 基。チオアミドにしない
            if from == "thioacetamide" && yl_thio_at_2(&lo[..i]) {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit("sulfanylacetamide", i));
                last = i + from.len();
                continue;
            }
            // `dipentoxyphosphoryl`, `dioctadecoxy`: 倍数の付いたものはそのまま (alkyloxy に開くと読めない)
            if to.ends_with("yloxy") && from != "siloxy" {
                let chunk_start = lo[..i].rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
                let chunk = &lo[chunk_start..i];
                const STEMS: &[&str] = &["", "un", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "icosa"];
                if ["di", "tri", "tetra", "bis", "tris"].iter().any(|m| chunk.strip_prefix(m).is_some_and(|r| STEMS.contains(&r))) {
                    continue;
                }
            }
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(to, i));
            last = i + from.len();
        }
        if !pieces.is_empty() {
            pieces.push(Piece::Src(last..n.text.len()));
            n = assemble(&n, &pieces);
            lo = n.text.to_ascii_lowercase();
        }
    }
    n
}

/// `...-2-phenyl` / `2-pyrimidin-2-yl`: 直前が 2 位に付いた括弧なしの ...yl 基か。
fn yl_thio_at_2(pre: &str) -> bool {
    if !pre.ends_with("yl") {
        return false;
    }
    let seg = &pre[pre.rfind([')', ']', '(', '[', ' ']).map_or(0, |k| k + 1)..];
    let b = seg.as_bytes();
    (0..b.len()).any(|p| {
        seg[p..].starts_with("2-") && (p == 0 || b[p - 1] == b'-') && !seg[p + 2..].starts_with("yl") && !seg[p + 2..].contains("yl-") && seg[p + 2..].starts_with(|c: char| c.is_ascii_alphabetic())
    })
}

/// `...-2(3H)-yliden]amine` (ドイツ語式の綴り) → ylidene。末尾の `hemihydrate`, `hemioxalate` → `hydrate (2:1)`,
/// `oxalate (2:1)`、`sesquihydrate` → `hydrate (2:3)`、`urethan` → `urethane`。
pub(super) fn misc_spellings(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = lo[i..].find("yliden") {
        let k = i + off + "yliden".len();
        if b.get(k).is_none_or(|c| !c.is_ascii_lowercase()) || lo[k..].starts_with("amin") {
            hits.push((k, k, "e".to_string()));
        }
        i = k;
    }
    if let Some(k) = lo.rfind(' ') {
        let w = &lo[k + 1..];
        if let Some(rest) = w.strip_prefix("hemi").filter(|r| r.len() > 3 && r.bytes().all(|c| c.is_ascii_lowercase())) {
            hits.push((k + 1, t.len(), format!("{rest} (2:1)")));
        } else if w == "sesquihydrate" {
            hits.push((k + 1, t.len(), "hydrate (2:3)".to_string()));
        } else if w == "urethan" {
            hits.push((t.len(), t.len(), "e".to_string()));
        }
    }
    replace_hits(n, hits)
}

/// 慣用の句 (`ethylene glycol`, `molecular hydrogen`) を体系名にする。
pub(super) fn trivial_phrases(n: Normalized) -> Normalized {
    const PHRASES: &[(&str, &str)] = &[
        ("dodecaethylene glycol", "3,6,9,12,15,18,21,24,27,30,33-undecaoxapentatriacontane-1,35-diol"),
        ("undecaethylene glycol", "3,6,9,12,15,18,21,24,27,30-decaoxadotriacontane-1,32-diol"),
        ("decaethylene glycol", "3,6,9,12,15,18,21,24,27-nonaoxanonacosane-1,29-diol"),
        ("nonaethylene glycol", "3,6,9,12,15,18,21,24-octaoxahexacosane-1,26-diol"),
        ("octaethylene glycol", "3,6,9,12,15,18,21-heptaoxatricosane-1,23-diol"),
        ("heptaethylene glycol", "3,6,9,12,15,18-hexaoxaicosane-1,20-diol"),
        ("hexaethylene glycol", "3,6,9,12,15-pentaoxaheptadecane-1,17-diol"),
        ("pentaethylene glycol", "3,6,9,12-tetraoxatetradecane-1,14-diol"),
        ("tetraethylene glycol", "3,6,9-trioxaundecane-1,11-diol"),
        ("triethylene glycol", "3,6-dioxaoctane-1,8-diol"),
        ("glycerol", "propane-1,2,3-triol"),
        ("diethylene glycol", "2,2'-oxydiethanol"),
        ("ethylene glycol", "ethane-1,2-diol"),
        ("hexapropylene glycol", "2-(2-{2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propoxy}propoxy)propan-1-ol"),
        ("pentapropylene glycol", "2-(2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propoxy)propan-1-ol"),
        ("tetrapropylene glycol", "2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propan-1-ol"),
        ("tripropylene glycol", "2-[2-(2-hydroxypropoxy)propoxy]propan-1-ol"),
        ("dipropylene glycol", "2-(2-hydroxypropoxy)propan-1-ol"),
        ("neopentyl glycol", "2,2-dimethylpropane-1,3-diol"),
        ("propylene glycol", "propane-1,2-diol"),
        // `glycol monobutyl ether`, `glycol diglycidyl ether`
        ("glycol", "ethane-1,2-diol"),
        ("chloroform", "trichloromethane"),
        ("isobutanol", "2-methylpropan-1-ol"),
        ("tert-butanol", "2-methylpropan-2-ol"),
        ("propargyl alcohol", "prop-2-yn-1-ol"),
        ("tiglic acid", "(2E)-2-methylbut-2-enoic acid"),
        ("tiglic anhydride", "(2E)-2-methylbut-2-enoic anhydride"),
        ("angelic acid", "(2Z)-2-methylbut-2-enoic acid"),
        ("angelic anhydride", "(2Z)-2-methylbut-2-enoic anhydride"),
        ("acetoin", "3-hydroxybutan-2-one"),
        ("spermine", "N,N'-bis(3-aminopropyl)butane-1,4-diamine"),
        ("spermidine", "N-(3-aminopropyl)butane-1,4-diamine"),
        ("maleimide", "1H-pyrrole-2,5-dione"),
        ("veratrole", "1,2-dimethoxybenzene"),
        ("tetralin", "1,2,3,4-tetrahydronaphthalene"),
        ("maleic anhydride", "furan-2,5-dione"),
        ("citraconic anhydride", "3-methylfuran-2,5-dione"),
        ("homophthalic anhydride", "1H-isochromene-1,3(4H)-dione"),
        ("diglycolic anhydride", "1,4-dioxane-2,6-dione"),
        ("lauric anhydride", "dodecanoic anhydride"),
        ("myristic anhydride", "tetradecanoic anhydride"),
        ("palmitic anhydride", "hexadecanoic anhydride"),
        ("stearic anhydride", "octadecanoic anhydride"),
        ("oleic anhydride", "(9Z)-octadec-9-enoic anhydride"),
        ("palmitoleic anhydride", "(9Z)-hexadec-9-enoic anhydride"),
        ("maleic acid", "(2Z)-but-2-enedioic acid"),
        ("fumaric acid", "(2E)-but-2-enedioic acid"),
        ("caffeic acid", "(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoic acid"),
        ("ferulic acid", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoic acid"),
        ("sinapic acid", "(2E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoic acid"),
        ("citric acid", "2-hydroxypropane-1,2,3-tricarboxylic acid"),
        ("mellitic acid", "benzenehexacarboxylic acid"),
        ("lauric acid", "dodecanoic acid"),
        ("myristic acid", "tetradecanoic acid"),
        ("palmitic acid", "hexadecanoic acid"),
        ("stearic acid", "octadecanoic acid"),
        ("oleic acid", "(9Z)-octadec-9-enoic acid"),
        ("hexamethyldisilazane", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine"),
        ("dibenzo-p-dioxin", "dibenzo[b,e][1,4]dioxine"),
        ("racemic-", "rac-"),
        ("racemic ", "rac-"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut i = 0;
    let mut last = 0;
    while i < lo.len() {
        let boundary = i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphanumeric();
        let hit = boundary.then(|| PHRASES.iter().find(|(f, _)| lo[i..].starts_with(f) && (!f.ends_with(|c: char| c.is_ascii_alphabetic()) || !lo[i + f.len()..].starts_with(|c: char| c.is_ascii_alphabetic())))).flatten();
        // `1-((9Z)-octadec-9-enoyl)glycerol`: 括弧の後の glycerol は接頭語の付く母体 (O の位置)
        let hit = hit.filter(|(f, _)| !(*f == "glycerol" && i > 0 && (matches!(lo.as_bytes()[i - 1], b')' | b']') || lo[..i].ends_with("sn-"))));
        if let Some((f, r)) = hit {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(r, i));
            i += f.len();
            last = i;
        } else {
            i += 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `2-ethylhexoxy`, `octa-3,5,7-trienoxy`: 鎖の語幹 + oxy の縮約を `...yloxy` にする
/// (`hexoxy` だけなら接頭語で読めるが、前に接頭語・ロカントがつくと母体として読む必要がある)。
pub(super) fn alkoxy_contraction(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const STEMS: &[&str] = &[
        "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec",
        "nonadec", "icos", "eicos", "henicos", "docos", "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos", "nonacos",
        "triacont", "hentriacont", "dotriacont", "tetratriacont", "hexatriacont", "ethen", "propen",
    ];
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("oxy") {
        let head = &lo[..i];
        let stem_hit = STEMS.iter().any(|st| {
            head.ends_with(st) && {
                // 語幹の前は語の切れ目か接頭語 (`2-ethylhexoxy`, `(octoxy)`): 前の文字が英字なら
                // `cyclohexoxy` などは除かない。`phenoxy` などの他の語は語幹が合わない
                let k = head.len() - st.len();
                k == 0
                    || !lo.as_bytes()[k - 1].is_ascii_alphabetic()
                    || head[..k].ends_with("yl")
                    || head[..k].ends_with("cyclo")
                    || (st.ends_with("en") && ["fluoro", "chloro", "bromo", "iodo"].iter().any(|h| head[..k].ends_with(h)))
            }
        });
        // `octa-3,5,7-trienoxy`, `prop-2-ynoxy`
        let unsat = (head.ends_with("en") || head.ends_with("yn")) && {
            let h2 = head.trim_end_matches("en").trim_end_matches("yn");
            let h2 = h2.trim_end_matches("di").trim_end_matches("tri").trim_end_matches("tetra");
            h2.ends_with('-') && h2[..h2.len() - 1].ends_with(|c: char| c.is_ascii_digit())
        };
        // 後ろに語が続くとき (`2-ethylhexoxymethylsilane`) は書き換えない: 接頭語の縮約として読める
        let closed = !lo[i + 3..].starts_with(|c: char| c.is_ascii_alphabetic());
        if (stem_hit || unsat) && closed && i > last {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("yl", i));
            last = i;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `n-butyl` (直鎖の n), `t-butyl`/`s-butyl`/`i-propyl` の略記と、倍数の後のハイフン
/// (`di-tert-butyl`, `di-n-octyl`) を直す。
pub(super) fn alkyl_style_prefixes(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `2-n-Butyl`, `N-t-Butyl`: 判定は小文字で
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let boundary = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',' | b';');
    for i in 0..b.len() {
        if !boundary(i) {
            continue;
        }
        let r = &lo[i..];
        if r.len() > 1 && b[i].is_ascii_uppercase() && b[i + 1] == b'-' {
            // `N-methyl` の N はロカント
            continue;
        }
        // 直鎖の n-
        // (アルキルの語幹 + yl/ane/oxy/ene/anol... のときだけ: `n-pentadecafluorooctanoyl` の n は N)
        const STEMS: &[&str] = &[
            "nonadec", "octadec", "heptadec", "hexadec", "pentadec", "tetradec", "tridec", "dodec", "undec", "eicos", "icos", "meth", "eth", "prop", "but",
            "pent", "hex", "hept", "oct", "non", "dec", "amyl",
        ];
        let alkyl = r.strip_prefix("n-").and_then(|x| STEMS.iter().find_map(|s| x.strip_prefix(s))).is_some_and(|x| {
            x.is_empty() || ["yl", "an", "oxy", "en", "yn", "oate", "oic", "oyl", "al", "yr"].iter().any(|e| x.starts_with(e)) || r.starts_with("n-amyl")
        });
        // CAS の置換基の並び `Sarcosine, n-propargyloxycarbonyl-`, `Glutamine, n-hydroxy-`, `Aniline, n-isobutyl-`:
        // アルキルでない語の前の n- は小文字にされた N-
        if !alkyl && r.starts_with("n-") && r.as_bytes().get(2).is_some_and(|c| c.is_ascii_lowercase()) && i >= 1 && matches!(b[i - 1], b' ' | b'-') && lo.contains(", ") {
            let w: String = r[2..].chars().take_while(|c| c.is_ascii_lowercase() || *c == '-').collect();
            if w.contains('-') || w.ends_with("yl") || w.ends_with("oxy") || w.ends_with("o") {
                return alkyl_style_prefixes(n.replaced(i..i + 1, "N"));
            }
        }
        if alkyl {
            // `n-methyl`, `n-ethyl` に直鎖の意味はない: 小文字にされた N-。
            if r[2..].starts_with("meth") || r[2..].starts_with("eth") {
                return alkyl_style_prefixes(n.replaced(i..i + 1, "N"));
            }
            // `N-ethyl-n-propoxycarbonyl`: 前が接頭語なら、外すとつながって入れ子に読める
            // (`ethylpropoxycarbonyl`)。括弧で区切る
            if i >= 2 && b[i - 1] == b'-' && b[i - 2].is_ascii_alphabetic() {
                let mut e = i + 2;
                while e < b.len() && b[e].is_ascii_alphabetic() {
                    e += 1;
                }
                // 後ろにまだ接頭語が続くときだけ (`1-methyl-n-butylamine` は 1-methylbutyl)
                if matches!(b.get(e), Some(b'-' | b',')) {
                    return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit("(", i), Piece::Src(i + 2..e), Piece::Lit(")", e), Piece::Src(e..b.len())]));                }
            }
            return alkyl_style_prefixes(n.removed(i..i + 2));
        }
        for (from, to) in [("t-but", "tert-but"), ("t-amyl", "tert-pentyl"), ("t-pent", "tert-pent"), ("s-but", "sec-but"), ("i-prop", "isoprop"), ("i-but", "isobut")] {
            if r.starts_with(from) {
                return alkyl_style_prefixes(n.replaced(i..i + from.len(), to));
            }
        }
        // 倍数の後のハイフン `di-tert-butyl`, `tri-isopropyl`
        for m in ["di-", "tri-", "tetra-", "penta-", "hexa-"] {
            let rest = &r[m.len().min(r.len())..];
            if r.starts_with(m) && rest.starts_with(|c: char| c.is_ascii_lowercase()) && !rest.starts_with("yl") && rest.as_bytes().get(1) != Some(&b'-') {
                let k = i + m.len() - 1;
                return alkyl_style_prefixes(n.removed(k..k + 1));
            }
        }
    }
    n
}

/// `sec-octyl` → `octan-2-yl` (sec-butyl は辞書にある)。後ろに名前が続くなら括弧で囲む
pub(super) fn sec_alkyl(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "eicos"];
    let lo = n.text.to_ascii_lowercase();
    for (i, _) in lo.match_indices("sec-") {
        if i > 0 && lo.as_bytes()[i - 1].is_ascii_alphabetic() {
            continue;
        }
        let r = &lo[i + 4..];
        // 長い語幹を先に (`hexadec` を `hex` と読まない)
        let Some(stem) = STEMS.iter().filter(|st| r.starts_with(&format!("{st}yl"))).max_by_key(|st| st.len()) else { continue };
        let e = i + 4 + stem.len() + 2;
        let wrap = lo.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphabetic());
        let body = format!("{stem}an-2-yl");
        let lit = if wrap { format!("({body})") } else { body };
        return sec_alkyl(n.replaced(i..e, &lit));
    }
    n
}

/// 試薬の溶液の表示 `tert-Butylzinc bromide solution`, `quinolin-2-ylzinc bromide, 0.25 M in THF` を落とす
pub(super) fn reagent_solution(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // `, 0.50 M in THF`, `, 0.5M in THF`, ` 0.32M in THF` (その後ろの説明も)
    for (i, _) in lo.match_indices(' ') {
        let tail = &lo[i + 1..];
        let mut it = tail.split(' ');
        let Some(w) = it.next() else { continue };
        let (num, m_glued) = match w.strip_suffix('m') {
            Some(x) => (x, true),
            None => (w, false),
        };
        if num.is_empty() || !num.bytes().all(|c| c.is_ascii_digit() || c == b'.') || !num.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let ok = if m_glued { it.next() == Some("in") } else { it.next() == Some("m") && it.next() == Some("in") };
        if ok && it.next().is_some() {
            let cut = if lo[..i].ends_with(',') { i - 1 } else { i };
            return reagent_solution(assemble(&n, &[Piece::Src(0..cut)]));
        }
    }
    if let Some(head) = lo.strip_suffix(" solution") {
        if head.contains(' ') {
            return assemble(&n, &[Piece::Src(0..head.len())]);
        }
    }
    n
}

/// PubChem の `2,5-dithia-hexane`, `3-oxa-bicyclo[3.1.0]hexane`: a 接頭語と骨格の間のハイフンを外す。
pub(super) fn a_prefix_hyphen(n: Normalized) -> Normalized {
    const A: &[&str] = &["oxa-", "thia-", "aza-", "sila-", "phospha-", "selena-", "bora-", "germa-", "stanna-"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for i in 1..b.len() {
        let Some(a) = A.iter().find(|a| lo[i..].starts_with(*a)) else { continue };
        let h = i + a.len() - 1;
        // 前はロカントのハイフンか倍数 (`di`, `tetra`)、後ろは骨格の小文字 (数字なら次のロカント)
        let prev_ok = b[i - 1] == b'-' || lo[..i].ends_with("di") || lo[..i].ends_with("tri") || lo[..i].ends_with("tetra");
        if !prev_ok || !b.get(h + 1).is_some_and(|c| c.is_ascii_lowercase()) || h < last {
            continue;
        }
        pieces.push(Piece::Src(last..h));
        last = h + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 業者の `3,5-bis-benzyloxy`, `3,5-Bis-trifluoromethyl-benzyl`: bis の後のハイフンを除く
pub(super) fn bis_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for w in ["bis-", "tris-", "tetrakis-"] {
        for (i, _) in lo.match_indices(w) {
            let e = i + w.len();
            // 語の頭か、ロカントの後 (`3,5-bis-`)、次は小文字
            let head_ok = i == 0 || matches!(lo.as_bytes()[i - 1], b'-' | b'(' | b'[' | b' ');
            // `3',5'-bis-O-[...]` (元素のロカント) は残す
            if !head_ok || !t.as_bytes().get(e).is_some_and(|c| c.is_ascii_lowercase()) || t.as_bytes().get(e + 1) == Some(&b'-') {
                continue;
            }
            pieces.push((e - 1, e));
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = vec![];
    for (a, b) in pieces {
        out.push(Piece::Src(last..a));
        last = b;
    }
    out.push(Piece::Src(last..t.len()));
    assemble(&n, &out)
}

/// 乗法命名の `1,1'-(1,4-phenylene)bis-ethanone` → `bis(ethanone)` (語の終わりまでが単位)
pub(super) fn bis_hyphen_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for m in [")bis-", ")tris-", "]bis-", "]tris-"] {
        let Some(i) = t.find(m) else { continue };
        let s = i + m.len();
        let e = t[s..].find(' ').map_or(t.len(), |x| x + s);
        let w = &t[s..e];
        if w.len() < 4 || !w.bytes().all(|c| c.is_ascii_lowercase()) {
            continue;
        }
        let pieces = [Piece::Src(0..s - 1), Piece::Lit("(", s - 1), Piece::Src(s..e), Piece::Lit(")", e), Piece::Src(e..t.len())];
        return assemble(&n, &pieces);
    }
    n
}

/// `Di-(2-chlorophenyl) ether`, `Tri-(p-chlorophenyl)`, `2,3-di-(2-naphthyl)`, 語頭の `Di(1-methylcyclobutyl) ether`:
/// 括弧の前の di/tri は bis/tris
pub(super) fn di_bracket(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        let start_ok = i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[' | b',');
        let word_start = i == 0 || b[i - 1] == b' ';
        let mut hit = None;
        for (m, rep) in [("di", "bis"), ("tri", "tris")] {
            if !start_ok || !lo[i..].starts_with(m) {
                continue;
            }
            let k = i + m.len();
            let hy = b.get(k) == Some(&b'-') && matches!(b.get(k + 1), Some(b'(' | b'['));
            let bare = word_start && b.get(k) == Some(&b'(');
            if hy || bare {
                hit = Some((rep, k + usize::from(hy)));
            }
        }
        if let Some((rep, br)) = hit {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(rep, i));
            last = br;
            i = br;
            continue;
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 語頭の `di-2-thienyl ketone`, `Di-2-ethylhexyl phthalate`, `tri-4-tolyl phosphate`
/// → `bis(2-thienyl) ketone` (倍数の後にロカント付きの置換基)。
pub(super) fn di_locant_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if i > 0 && b[i - 1] != b' ' {
            continue;
        }
        let lo = t[i..].to_ascii_lowercase();
        let Some((m, rep)) = [("di-", "bis("), ("tri-", "tris("), ("tetra-", "tetrakis(")].into_iter().find(|(m, _)| lo.starts_with(m)) else { continue };
        let j = i + m.len();
        let mut k = j;
        while k < b.len() && (b[k].is_ascii_digit() || b[k] == b',' || b[k] == b'\'') {
            k += 1;
        }
        // `di-p-tolyl`
        if k == j && matches!(b.get(j), Some(b'o' | b'm' | b'p')) && b.get(j + 1) == Some(&b'-') {
            k = j + 1;
        }
        if k == j || b.get(k) != Some(&b'-') || !b.get(k + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let end = t[k..].find(' ').map_or(b.len(), |x| k + x);
        // 語の中に括弧があれば (`di-2-pyridinyl(...)`) 触らない。語が最後なら置換基ではない
        if end == b.len() || t[j..end].contains(['(', ')', '[', ']']) || !t[..end].ends_with("yl") {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(rep, i), Piece::Src(j..end), Piece::Lit(")", end), Piece::Src(end..b.len())];
        return di_locant_word(assemble(&n, &pieces));
    }
    n
}

/// CAS/PubChem の乗法名 `2,2'-azanediyldi(ethan-1-ol)`, `2,2'-oxydi(ethan-1-ol)`, `2,2',2''-nitrilotri(ethan-1-ol)`:
/// 連結基の後の `di(` / `tri(` / `tetra(` は `bis(` / `tris(` / `tetrakis(`
pub(super) fn mult_di_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const LINK_ENDS: &[&str] = &["diyl", "triyl", "tetrayl", "ylene", "ylidene", "oxy", "imino", "thio", "nitrilo", "carbonyl", "sulfonyl", "azo", "sulfanyl", "peroxy"];
    let mut pieces = Vec::new();
    for (m, rep) in [("tetra(", "tetrakis("), ("tri(", "tris("), ("di(", "bis(")] {
        for (k, _) in lo.match_indices(m) {
            if LINK_ENDS.iter().any(|e| lo[..k].ends_with(e)) {
                pieces.push((k, m.len(), rep));
            }
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = Vec::new();
    let mut pos = 0;
    for (k, l, rep) in pieces {
        if k < pos {
            continue;
        }
        out.push(Piece::Src(pos..k));
        out.push(Piece::Lit(rep, k));
        pos = k + l;
    }
    out.push(Piece::Src(pos..t.len()));
    assemble(&n, &out)
}

/// `1-Monooleoylglycerol`, `2-monohexadecenoylglycerol`: ロカントの後の mono は落とす
pub(super) fn mono_after_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut from = 0;
    while let Some(k) = lo[from..].find("-mono").map(|x| x + from) {
        from = k + 1;
        if k > 0 && b[k - 1].is_ascii_digit() && lo[k + 5..].starts_with(|c: char| c.is_ascii_lowercase()) && !lo[k + 5..].starts_with("x") {
            return mono_after_locant(n.removed(k + 1..k + 5));
        }
    }
    n
}

/// `2-methylcyclopentanoyl` → `2-methylcyclopentanecarbonyl` (OPSIN も同じ読み。番号は環のまま、1 がカルボニルの付く炭素)
pub(super) fn cycloalkanoyl(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for stem in ["cyclopropan", "cyclobutan", "cyclopentan", "cyclohexan", "cycloheptan", "cyclooctan"] {
        let pat = format!("{stem}oyl");
        if let Some(i) = lo.find(&pat) {
            let j = i + stem.len();
            return cycloalkanoyl(n.replaced(j..j + 1, "ecarbon"));
        }
    }
    n
}
