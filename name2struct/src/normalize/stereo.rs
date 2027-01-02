//! 立体記述子の書き方の揺れ (E/Z・cis/trans・ギリシャ文字・ent-・前置の旋光度)。

use super::*;

/// `fumaramic acid` / `maleamic acid` (CAS `Fumaric acid, monoamide, ...`) の二重結合は (2E) / (2Z):
/// 立体の書かれていない語の頭に付ける (`ethyl (2E)-N-phenylfumaramate`)
pub(super) fn amic_acid_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for (stem, ez) in [("fumaram", "(2E)-"), ("maleam", "(2Z)-")] {
        for (i, _) in lo.match_indices(stem) {
            let after = &lo[i + stem.len()..];
            if !(after.starts_with("ate") || after.starts_with("ic acid")) {
                continue;
            }
            let ws = lo[..i].rfind([' ', ';']).map_or(0, |k| k + 1);
            let word = &lo[ws..i];
            // 括弧の中 (置換基の一部) と、立体の書かれた語は除く
            if word.contains(['(', '[']) && !word.starts_with("n-") || word.contains("e)") || word.contains("z)") {
                continue;
            }
            hits.push((ws, ws, ez.to_string()));
        }
    }
    hits.sort();
    hits.dedup();
    replace_hits(n, &t, hits)
}

/// `[2-(trimethylsilyl)-(1E)-vinyl]` → `[(1E)-2-(trimethylsilyl)vinyl]`: 括弧の中の途中の E/Z を括弧の頭へ
pub(super) fn mid_bracket_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let is_ez = |x: &str| !x.is_empty() && x.split(',').all(|d| d.len() >= 2 && d.ends_with(['E', 'Z']) && d[..d.len() - 1].bytes().all(|c| c.is_ascii_digit()));
    for i in 1..b.len() {
        if b[i] != b'(' || b[i - 1] != b'-' {
            continue;
        }
        let Some(c) = t[i..].find(')').map(|x| x + i) else { continue };
        if !is_ez(&t[i + 1..c]) || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(|x| x.is_ascii_lowercase()) {
            continue;
        }
        // 直前の開き括弧 (同じ深さ)
        let mut d = 0i32;
        let mut open = None;
        for k in (0..i - 1).rev() {
            match b[k] {
                b')' | b']' => d += 1,
                b'(' | b'[' if d == 0 => {
                    open = Some(k);
                    break;
                }
                b'(' | b'[' => d -= 1,
                b' ' => break,
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        // (`[(S)-(1E)-prop-1-ene-1-sulfinyl]…` の (S) は S の記述子)
        if matches!(&t[o + 1..i], "(R)-" | "(S)-") || o + 1 >= i - 1 || t[o + 1..i].starts_with('(') && t[o + 1..i].contains(")-(") {
            continue;
        }
        let desc = &t[i..c + 2];
        let pieces = [Piece::Src(0..o + 1), Piece::Lit(desc, o + 1), Piece::Src(o + 1..i - 1), Piece::Src(c + 2..t.len())];
        return mid_bracket_ez(assemble(&n, &pieces));
    }
    n
}

/// 名前の先頭で続く立体記述子 `(E)-(S)-ethyl ...` → `(E,S)-ethyl ...`
pub(super) fn stacked_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let is_desc = |x: &str| !x.is_empty() && x.split(',').all(|d| {
        let d = d.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
        matches!(d, "E" | "Z" | "R" | "S" | "R*" | "S*" | "RS" | "SR" | "alpha" | "beta")
    });
    if !t.starts_with('(') {
        return n;
    }
    let Some(c1) = t.find(")-(") else { return n };
    let Some(c2) = t[c1 + 3..].find(")-").map(|x| x + c1 + 3) else { return n };
    if !is_desc(&t[1..c1]) || !is_desc(&t[c1 + 3..c2]) {
        return n;
    }
    let pieces = [Piece::Src(0..c1), Piece::Lit(",", c1), Piece::Src(c1 + 3..t.len())];
    stacked_stereo(assemble(&n, &pieces))
}

/// CAS `Benzamide, 3,4-dimethoxy-N-(3-dimethylaminopropyl)thio-`: 置換基の最後の `thio-` はアミドの O を S に
/// 業者の `Z-2-(benzoylamino)...prop-2-enoic acid`, `E-4-fluorostyryl`: 括弧のない E/Z の立体記号
/// (語頭で、後ろが数字か小文字)。`Z-Ala` (ベンジルオキシカルボニル) は大文字が続くので除く。
pub(super) fn bare_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    for i in 0..b.len().saturating_sub(2) {
        if matches!(b[i], b'E' | b'Z') && b[i + 1] == b'-' && (i == 0 || matches!(b[i - 1], b' ' | b'(' | b'[')) && (b[i + 2].is_ascii_digit() || b[i + 2].is_ascii_lowercase()) {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("(", i));
            pieces.push(Piece::Src(i..i + 1));
            pieces.push(Piece::Lit(")", i + 1));
            last = i + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS の `[5alpha,7alpha(R)]-`, `(5-alpha,7-alpha(R))-`: 7α の置換基の α 炭素 (`7-methanol` の C) の R/S
/// → `(5alpha,7alpha,alphaR)-`
pub(super) fn greek_carbinol_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for pat in ["alpha(r)", "alpha(s)", "beta(r)", "beta(s)"] {
        let Some(k) = lo.find(pat) else { continue };
        // 前は数字 (`7alpha(R)`, `7-alpha(R)`)
        let pre = lo[..k].trim_end_matches('-');
        if !pre.ends_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let g = &pat[..pat.len() - 3];
        let e = k + pat.len();
        let cip = t[e - 2..e - 1].to_ascii_uppercase();
        let lit = format!("{g},alpha{cip}");
        let mut pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k)];
        // 外側の角括弧 `[5alpha,...]-` は丸括弧に
        let open = lo[..k].rfind('[').filter(|&o| !lo[o..k].contains(']') && lo[e..].starts_with("]"));
        if let Some(o) = open {
            pieces = vec![Piece::Src(0..o), Piece::Lit("(", o), Piece::Src(o + 1..k), Piece::Lit(&lit, k), Piece::Lit(")", e), Piece::Src(e + 1..t.len())];
            return greek_carbinol_stereo(assemble(&n, &pieces));
        }
        pieces.push(Piece::Src(e..t.len()));
        return greek_carbinol_stereo(assemble(&n, &pieces));
    }
    n
}

/// 複数語の名前の先頭の旋光の記号 `(+/-)-Bis(2-butyl) ether` は外す (構造には関わらない)。
pub(super) fn leading_rotation(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `(+/-)Linalool, ...`: ハイフンの抜け
    for r in ["(+)", "(-)", "(+/-)", "(+-)"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_uppercase()) && rest[1..].starts_with(|c: char| c.is_ascii_lowercase()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
        }
    }
    // `(+/-)-cis-2-...`, `(+/-)-(1R,2R,3S)-...`: 1 語の名前でも後に立体の接頭語が続くなら rac-
    for r in ["(+/-)-", "(+-)-", "(\u{b1})-"] {
        if let Some(rest) = t.strip_prefix(r) {
            let lo = rest.to_ascii_lowercase();
            let stereo_paren = rest.starts_with('(') && rest.find(")-").is_some_and(|c| {
                let inner = &rest[1..c];
                !inner.is_empty() && !inner.contains('(') && inner.split(',').all(|x| {
                    let d = x.trim().trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c.is_ascii_lowercase() && c != 'r' && c != 's').trim_end_matches('*');
                    matches!(d, "R" | "S" | "E" | "Z" | "r" | "s" | "cis" | "trans")
                })
            });
            if lo.starts_with("cis-") || lo.starts_with("trans-") || stereo_paren {
                return assemble(&n, &[Piece::Lit("rac-", 0), Piece::Src(r.len()..t.len())]);
            }
        }
    }
    for r in ["(+)-", "(-)-", "(+/-)-", "(+-)-"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_alphabetic()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
            // `(+)-(5S,7S)-...`: 旋光の後に立体記述子 (rac は +/- の意味なので残す)
            if r != "(+/-)-" && r != "(+-)-" && rest.starts_with('(') {
                if let Some(c) = rest.find(")-") {
                    let inner = &rest[1..c];
                    let stereo = !inner.is_empty()
                        && inner.split(',').all(|x| {
                            let d = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c.is_ascii_lowercase() && c != 'r' && c != 's');
                            matches!(d, "R" | "S" | "E" | "Z" | "r" | "s") || x.len() > 4 && x.starts_with(|c: char| c.is_ascii_digit()) && (x.ends_with("alpha") || x.ends_with("beta"))
                        });
                    if stereo {
                        return assemble(&n, &[Piece::Src(r.len()..t.len())]);
                    }
                }
            }
        }
    }
    n
}

/// ステロイドの名前の中の記述子 `17beta-hydroxy`, `3alpha,4beta,7alpha-trihydroxy`, `androstan-17beta-ol`:
/// ロカントから外して名前の前の立体の部分に集める (`(17beta)-17-hydroxy...`)。
pub(super) fn inline_greek_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();

    let mut found: Vec<String> = vec![];
    // 記述子の指す基が炭素の基か (`17alpha-methyl`, `17alpha-ethynyl`)
    let mut carbon: Vec<bool> = vec![];
    // 母体の直前の記述子 (`17alpha-pregnane`): 側鎖の向き
    let mut own_parent: Vec<bool> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b',' | b'(' | b'[' | b' ');
        if !lead || !b[i].is_ascii_digit() || i > 0 && b[i - 1].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut q = i;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        let Some(g) = ["alpha", "beta", "xi"].iter().find(|g| t[q..].starts_with(**g)) else {
            i = q;
            continue;
        };
        let e = q + g.len();
        // 立体の部分 `(3beta,5alpha)-` の中は除く
        let in_block = t[..i].rfind('(').is_some_and(|o| t[o..].find(')').is_some_and(|c| o + c > e && t.get(o..o + c + 2).is_some_and(|x| stereo_block(x) || stereo_block(&x.replace("r,", "R,").replace("r)", "R)").replace("s,", "S,").replace("s)", "S)")))));
        if !matches!(b.get(e), Some(b'-' | b',')) || in_block {
            i = e;
            continue;
        }
        found.push(t[i..e].to_string());
        let grp = t[e..].find('-').map(|h| t[e + h + 1..].to_ascii_lowercase()).unwrap_or_default();
        carbon.push(["methyl", "ethyl", "ethynyl", "ethenyl", "vinyl", "propyl", "propenyl", "propynyl", "prop-", "allyl", "butyl", "phenyl", "cyano", "trifluoromethyl", "chloroethynyl"].iter().any(|g| grp.starts_with(g)));
        // `5alpha-androstane`, `5beta-cholan-24-oic acid`: 母体の直前なら位置ごと外す
        // (`5alpha,17alpha-pregnane` は並びの全部、`5alpha-1,2-epoxyandrostane` はエポキシの前)
        let mut last = e;
        while b[last] == b',' {
            let d = t[last + 1..].bytes().take_while(u8::is_ascii_digit).count();
            match ["alpha", "beta", "xi"].iter().find(|g| d > 0 && t[last + 1 + d..].starts_with(**g)) {
                Some(g) if matches!(b.get(last + 1 + d + g.len()), Some(b'-' | b',')) => last += 1 + d + g.len(),
                _ => break,
            }
        }
        let next = t[last + 1..].to_ascii_lowercase();
        let pair = next.bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        let bridge = pair > 2 && next[pair..].starts_with("-epoxy");
        let next = next.strip_prefix("zq").and_then(|r| r.split_once("zq")).map_or(next.as_str(), |r| r.1);
        let parent_next = b[last] == b'-' && (bridge || ["prosta", "estr", "gon", "androst", "pregn", "chol", "ergost", "stigmast", "lanost", "dammar", "kaur", "abiet", "podocarp", "pimar", "isopimar", "labd", "drim", "cycloart", "cucurbit", "eudesm", "eremophil", "trichothec", "tax-", "taxa-", "taxan", "olean", "urs", "lup", "hop", "spirost", "furost", "cardenolid", "card-20", "bufadienolid", "bufa-20", "cinchonan", "morphinan", "tropan", "nortropan", "ergolin", "yohimban", "dihydrocinchonan", "10,11-dihydrocinchonan"].iter().any(|x| next.starts_with(x)));
        own_parent.push(parent_next && !bridge);
        cuts.push(if parent_next { (i, e + 1) } else { (q, e) });
        i = e;
    }
    if found.is_empty() {
        return n;
    }
    // `4-(17beta-hydroxy-5alpha-androstan-3beta-yl)phenol`, `phenyl 5alpha-pregnan-3beta-yl ether`: 母体の語幹を
    // 直接含む括弧・語の頭に置く (なければ名前の頭)
    let low = t.to_ascii_lowercase();
    let stem_in = |x: &str| {
        let mut depth = 0i32;
        let flat: String = x
            .chars()
            .map(|c| {
                match c {
                    '(' | '[' | '{' => depth += 1,
                    ')' | ']' | '}' => {
                        depth -= 1;
                        return ' ';
                    }
                    _ => {}
                }
                if depth > 0 { ' ' } else { c }
            })
            .collect();
        ["estr", "gona", "androst", "pregn", "chol", "ergost", "stigmast", "lanost", "spirost", "furost", "cardenolid", "bufadienolid", "olean", "ursan", "lupan", "morphinan", "ergolin", "yohimban"].iter().any(|w| flat.contains(w))
    };
    let home = |c: usize| -> usize {
        let mut depth = 0i32;
        for k in (0..c).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth > 0 => depth -= 1,
                b'(' | b'[' | b'{' => {
                    let mut d = 1;
                    let Some(e) = (k + 1..b.len()).find(|&e| {
                        match b[e] {
                            b'(' | b'[' | b'{' => d += 1,
                            b')' | b']' | b'}' => d -= 1,
                            _ => {}
                        }
                        d == 0
                    }) else {
                        return 0;
                    };
                    // (リンカーに付いた基 `(…-yl)oxy` も括弧の中だけで完結する)
                    if stem_in(&low[k + 1..e]) {
                        return k + 1;
                    }
                }
                _ => {}
            }
        }
        0
    };
    let homes: Vec<usize> = cuts.iter().map(|c| home(c.0)).collect();
    // 側鎖 (C20) のある母体の `17alpha-hydroxy` は OH の向き。まとめた形 `(17alpha)-` は CAS の書き方で側鎖の向きを指す
    // ので、反対の面にして入れる。`17alpha-pregnan-17beta-ol` は側鎖の向きが書いてあるので、そちらだけを残す
    let side_chain = ["pregn", "cholan", "chol-", "chola-", "cholest", "ergost", "stigmast", "lanost", "dammar", "cucurbit", "card-", "carda-", "bufa-", "cardenolid", "bufadienolid"].iter().any(|w| low.contains(w))
        && !low.replace("cholest", "").contains("estr")
        && !["androst", "gona", "spirost", "furost"].iter().any(|w| low.contains(w));
    let at17 = |x: &str| x.starts_with("17") && x[2..].starts_with(|c: char| c.is_ascii_alphabetic());
    let chain_given = (0..found.len()).any(|i| own_parent[i] && at17(&found[i]));
    if side_chain && !chain_given {
        for x in found.iter_mut().filter(|x| at17(x)) {
            *x = match x.as_str() {
                "17alpha" => "17beta".to_string(),
                "17beta" => "17alpha".to_string(),
                _ => continue,
            };
        }
    }
    // `17alpha-vinylestradiol` (= 17alpha-vinyl ... 17beta-diol): 同じ位置の記述子は後の (接尾語の) ものを残す。
    // 環の面の規則が OH を指す基に選び、もう 1 つの基は反対の面になる
    let loc = |x: &str| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
    // ただし前の記述子がヘテロ原子の基 (`17beta-hydroxy-17alpha-methyl`) で後ろが炭素の基なら前を残す
    let keep = |i: usize| {
        let x = &found[i];
        let same: Vec<usize> = (0..found.len()).filter(|&j| j != i && homes[j] == homes[i] && loc(&found[j]) == loc(x)).collect();
        if same.is_empty() {
            return true;
        }
        if side_chain && chain_given && at17(x) {
            return own_parent[i];
        }
        let het_i = !carbon[i];
        let any_het_other = same.iter().any(|&j| !carbon[j]);
        if het_i && !any_het_other {
            return true;
        }
        if !het_i && same.iter().any(|&j| !carbon[j]) {
            return false;
        }
        !same.iter().any(|&j| j > i)
    };
    let kept: Vec<(String, usize)> = (0..found.len()).filter(|&i| keep(i)).map(|i| (found[i].clone(), homes[i])).collect();
    // `sodium 3alpha-hydroxy-5beta-cholan-24-oate`, `benzyldimethylhexadecylammonium cholate`: 陽イオンの語の後
    // (陰イオンの語の前) に置く: 最初の記述子のある語の頭 (括弧の外の空白の後)
    let at = cuts.first().map_or(0, |c| {
        let mut depth = 0i32;
        let mut ws = 0;
        for (k, ch) in t[..c.0].char_indices() {
            match ch {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                ' ' if depth == 0 => ws = k + 1,
                _ => {}
            }
        }
        let first = t[..ws].trim_end().to_ascii_lowercase();
        // (陽イオン・金属の語のときだけ)
        let cation = first.ends_with("ium") || ["sodium", "potassium", "lithium", "calcium", "magnesium", "zinc", "barium", "cesium", "caesium"].iter().any(|m| first.ends_with(m));
        // `phenyl 5alpha-pregnan-3beta-yl ether`: 母体の語の前
        let own = ws > 0 && first.ends_with("yl") && !stem_in(&first) && t[ws..].split(' ').next().is_some_and(|w| w.ends_with("yl") && stem_in(&w.to_ascii_lowercase()));
        // `beta-D-glucopyranosyl 3beta-hydroxyolean-12-en-28-oate`: 糖の語ではなく酸の語の前
        // (名前の頭に置くと糖の位置として読まれ、立体が落ちる)
        let acyl = ws > 0 && (first.contains("pyranos") || first.contains("furanos")) && first.ends_with(['l', ')', ']', '}']) && t[ws..].split(' ').next().is_some_and(|w| {
            let w = w.to_ascii_lowercase();
            w.ends_with("oate") && (stem_in(&w) || ["urs-", "lup-"].iter().any(|x| w.contains(x)))
        });
        if cation || own || acyl { ws } else { 0 }
    });
    let mut blocks: std::collections::BTreeMap<usize, Vec<String>> = Default::default();
    for (x, h) in kept {
        blocks.entry(if h == 0 { at } else { h }).or_default().push(x);
    }
    // 既に立体の部分があればその中に入れる (`[(25R)-spirost-5-en-3beta-yl]oxy` → `[(25R,3beta)-…`)
    let mut blocks: Vec<(usize, String)> = blocks
        .into_iter()
        .map(|(a, v)| {
            let v = v.join(",");
            let inside = (a > 0 && b[a] == b'(').then(|| t[a..].find(")-").map(|c| a + c)).flatten();
            match inside.filter(|&c| stereo_block(&t[a..c + 2]) || !t[a..c].contains("a") && stereo_block(&t[a..c + 2].to_ascii_uppercase())) {
                Some(c) => (c, format!(",{v}")),
                None => (a, format!("({v})-")),
            }
        })
        .collect();
    blocks.sort();
    let mut pieces = vec![];
    let mut last = 0;
    let mut bi = blocks.iter().peekable();
    for &(st, en) in &cuts {
        while let Some((a, x)) = bi.next_if(|x| x.0 <= st) {
            pieces.push(Piece::Src(last..*a));
            pieces.push(Piece::Lit(x, *a));
            last = *a;
        }
        pieces.push(Piece::Src(last..st));
        last = en;
    }
    pieces.push(Piece::Src(last..b.len()));
    let out = assemble(&n, &pieces);
    // `(-)-2alpha-tropan-2-ol`: 旋光の記号より前に置いた。記号は外す (ラセミは `rac-`)
    if at == 0 && blocks.first().is_some_and(|x| x.0 == 0) {
        let e = blocks[0].1.len();
        for (r, v) in [("(-)-", ""), ("(+)-", ""), ("(+-)-", "rac-"), ("(+/-)-", "rac-")] {
            if out.text[e..].starts_with(r) {
                return assemble(&out, &[Piece::Lit(v, 0), Piece::Src(0..e), Piece::Src(e + r.len()..out.text.len())]);
            }
        }
    }
    out
}

/// CAS の略記 `, (3b,5a)-`, `, (11a)-`: ステロイドの α/β に戻す。
pub(super) fn greek_abbrev(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(o) = t.rfind(", (") else { return n };
    let o = o + 2;
    let Some(c) = t[o..].find(")-").map(|c| o + c) else { return n };
    if c + 2 != t.len() {
        return n;
    }
    let items: Vec<&str> = t[o + 1..c].split(',').collect();
    let abbr = |it: &str| {
        let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
        d.len() < it.len() && matches!(d, "a" | "b")
    };
    // `(8a,9R)-`, `(8b)-`: R/S と混ざった形は α/β で数える天然物の母体だけ
    let lt = t.to_ascii_lowercase();
    let natural = ["cinchonan", "ergolin", "morphinan", "tropan", "yohimban", "androst", "estr", "pregn", "chol", "card-20", "bufa-20", "spirost", "olean", "ursan", "lupan"].iter().any(|w| lt.contains(w));
    let rs = |it: &str| {
        let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
        d.len() < it.len() && matches!(d, "R" | "S" | "E" | "Z" | "alpha" | "beta")
    };
    if natural && items.iter().any(|it| abbr(it)) && items.iter().all(|it| abbr(it) || rs(it)) {
        let out: Vec<String> = items.iter().map(|it| if abbr(it) { format!("{}{}", &it[..it.len() - 1], if it.ends_with('a') { "alpha" } else { "beta" }) } else { it.to_string() }).collect();
        let lit = out.join(",");
        return assemble(&n, &[Piece::Src(0..o + 1), Piece::Lit(&lit, o + 1), Piece::Src(c..t.len())]);
    }
    if !items.iter().all(|it| abbr(it)) {
        return n;
    }
    let out: Vec<String> = items
        .iter()
        .map(|it| {
            let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
            format!("{}{}", &it[..it.len() - d.len()], if d == "a" { "alpha" } else { "beta" })
        })
        .collect();
    let lit = out.join(",");
    let pieces = [Piece::Src(0..o + 1), Piece::Lit(&lit, o + 1), Piece::Src(c..t.len())];
    assemble(&n, &pieces)
}

/// CAS の後置の立体の部分 `(R)-`, `(3beta,5alpha)-`, `(2E,4Z)-` (置換基の部分ではない)。
pub(super) fn stereo_block(x: &str) -> bool {
    let Some(inner) = x.strip_prefix('(').and_then(|r| r.strip_suffix(")-")) else { return false };
    !inner.is_empty()
        && inner.split(',').all(|it| {
            let it = it.trim_start_matches(|c: char| c.is_ascii_digit());
            let it = it.trim_start_matches('\'');
            matches!(it, "R" | "S" | "E" | "Z" | "R*" | "S*" | "RS" | "SR" | "alpha" | "beta" | "xi" | "alphaR" | "alphaS")
        })
}

/// `(2S,4EZ)-`, `(E/Z)-`, `(4EZ)-`: E/Z を決めない記述子は落とす (残りが空なら括弧ごと)。
pub(super) fn unspecified_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = t[i..].find('(') {
        let open = i + off;
        i = open + 1;
        let Some(close_off) = t[open..].find(')') else { break };
        let close = open + close_off;
        let inner = &t[open + 1..close];
        if !(inner.contains("EZ") || inner.contains("E/Z") || inner.contains("ZE")) || inner.contains(['(', ' ']) {
            continue;
        }
        let items: Vec<&str> = inner.split(',').collect();
        let ez = |x: &str| {
            let body = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
            let body = body.strip_prefix(|c: char| c.is_ascii_lowercase()).filter(|r| r.starts_with(['E', 'Z'])).unwrap_or(body);
            matches!(body, "EZ" | "E/Z" | "ZE" | "Z/E")
        };
        if !items.iter().any(|x| ez(x)) {
            continue;
        }
        let keep: Vec<&str> = items.iter().copied().filter(|x| !ez(x)).collect();
        if keep.is_empty() {
            // `(4EZ)-...`: 後ろのハイフンも
            let end = if b.get(close + 1) == Some(&b'-') { close + 2 } else { close + 1 };
            hits.push((open, end, String::new()));
        } else {
            hits.push((open + 1, close, keep.join(",")));
        }
        i = close;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// 慣用名に含まれる二重結合の配置 (OPSIN・PubChem と同じ): `geranyl` = (E), `neryl` = (Z)。
/// 名前に E/Z の記述子がもうあれば付けない (`chalcone` は PubChem では立体なしが多いので付けない)。
pub(super) fn trivial_double_bond_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let has_ez = ["(e)", "(z)", "e)-", "z)-", "e,", "z,", "trans", "cis"].iter().any(|x| lo.contains(x));
    if has_ez {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (name, d) in [("geranyl", "E"), ("neryl", "Z")] {
        for (k, _) in lo.match_indices(name) {
            let before = &lo[..k];
            let after = &lo[k + name.len()..];
            // `geranylgeranyl` は別 (立体の付け方が違う)
            if before.ends_with("geranyl") || after.starts_with("geranyl") || before.ends_with(|c: char| c.is_ascii_lowercase() && name == "neryl") {
                continue;
            }
            hits.push((k, k + name.len(), format!("[({d})-{}]", &t[k..k + name.len()])));
        }
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, &t, hits)
}

/// 置換基の途中の E/Z `[2-(4-chlorophenyl)-(E)-vinyl]`: 記述子を置換基の頭へ (`[(E)-2-(4-chlorophenyl)vinyl]`)。
pub(super) fn inline_vinyl_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    for pat in ["-(e)-vinyl", "-(z)-vinyl", "-(e)-ethenyl", "-(z)-ethenyl"] {
        let Some(i) = lc.find(pat) else { continue };
        let b = t.as_bytes();
        let mut depth = 0i32;
        let mut ins = None;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => {
                    if depth == 0 {
                        ins = Some(k + 1);
                        break;
                    }
                    depth -= 1;
                }
                b' ' if depth == 0 => {
                    ins = Some(k + 1);
                    break;
                }
                _ => {}
            }
        }
        let ins = ins.unwrap_or(0);
        let d = &t[i + 1..i + 5]; // `(E)-`
        let pieces = [Piece::Src(0..ins), Piece::Lit(d, ins), Piece::Src(ins..i), Piece::Lit("-", i), Piece::Src(i + 5..t.len())];
        return inline_vinyl_stereo(assemble(&n, &pieces));
    }
    n
}

/// crotonic acid は (E)-but-2-enoic acid (OPSIN、PubChem の多く)。E/Z の書かれていない名前の
/// `croton...` の語 (接頭語を含む) の頭に `(E)-` を足す
pub(super) fn croton_e(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(i) = lo.find("croton") else { return n };
    if lo.contains("isocroton") || lo.contains("trans") || lo.contains("cis") || lo.contains("rel-") || lo.contains("crotonyl") || lo[i..].starts_with("crotonitrile") {
        return n;
    }
    let b = lo.as_bytes();
    // E/Z の記述子 `(E)`, `(2E)`, `(E,S)`, `,E)`
    for k in 0..b.len() {
        if matches!(b[k], b'e' | b'z') && k > 0 && matches!(b[k - 1], b'(' | b',' | b'0'..=b'9') && matches!(b.get(k + 1), Some(b')' | b',')) {
            return n;
        }
    }
    // 語の頭 (空白・開き括弧の直後、文字列の頭)
    let mut st = i;
    while st > 0 && !matches!(b[st - 1], b' ' | b'(' | b'[' | b'{') {
        st -= 1;
    }
    // `3-methylcrotonic acid` は立体のない二重結合
    if lo[st..i].contains("3-") || lo[st..i].contains("3,") {
        return n;
    }
    assemble(&n, &[Piece::Src(0..st), Piece::Lit("(E)-", st), Piece::Src(st..n.text.len())])
}

/// `ent-3beta-hydroxypimar-8(14)-ene`, `7-oxo-ent-abieta-8,11,13-triene`: 鏡像の母体。`ent-` を母体の語幹の直前に
/// 寄せて `entpimar` とし、parser が鏡像の母体として読む (kaurane は CAS の母体が ent なので ent_to_parent で済む)
pub(super) fn ent_glue(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &[
        "isopimar", "pimar", "abiet", "podocarp", "labd", "drim", "eudesm", "eremophil", "germacr", "cycloart", "cucurbit", "trichothec", "olean", "urs", "lup", "hop",
        "lanost", "dammar",
    ];
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = lc.as_bytes();
    let Some(i) = (0..lc.len()).find(|&k| lc.is_char_boundary(k) && lc[k..].starts_with("ent-") && (k == 0 || !b[k - 1].is_ascii_alphabetic())) else { return n };
    let rest = &lc[i + 4..];
    // 語幹の最初の出現 (語の途中の `labd` などは前が英字でも置換基の後ろなので可)
    let Some((off, _)) = STEMS.iter().filter_map(|st| rest.find(st).map(|o| (o, st))).min_by_key(|x| x.0) else { return n };
    // 間に空白 (別の語) があれば対象外
    if rest[..off].contains(' ') {
        return n;
    }
    let at = i + 4 + off;
    let pieces = [Piece::Src(0..i), Piece::Src(i + 4..at), Piece::Lit("ent", at), Piece::Src(at..t.len())];
    assemble(&n, &pieces)
}

/// IUPAC の `ent-...kaurane` (`ent-6alpha,9alpha-dihydroxy-15-oxokaur-16-en-19-oic acid`, `16beta-hydroxy-ent-kauran-19-oic acid`):
/// CAS の kaurane が ent の骨格なので、`ent-` を除き番号の付いた α/β を入れ替える (R/S はそのまま)
pub(super) fn ent_to_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("kaur") {
        return n;
    }
    let Some(k) = lo.find("ent-").filter(|&k| k == 0 || matches!(lo.as_bytes()[k - 1], b'-' | b'(' | b' ')) else { return n };
    let b = lo.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if i == k {
            pieces.push(Piece::Src(last..k));
            last = k + 4;
            i = k + 4;
            continue;
        }
        let digit_before = i > 0 && (b[i - 1].is_ascii_digit() || b[i - 1] == b'-' && i >= 2 && b[i - 2].is_ascii_digit() || b[i - 1] == b',' || b[i - 1] == b'(');
        let g = if lo[i..].starts_with("alpha") { Some(("alpha", "beta")) } else if lo[i..].starts_with("beta") { Some(("beta", "alpha")) } else { None };
        // 番号の付いた記述子 (`7alpha`, `(4beta,7beta)`) だけ。糖の `beta-D-` は除く
        if let (Some((from, to)), true) = (g, digit_before) {
            let e = i + from.len();
            let sugar = lo[e..].starts_with("-d-") || lo[e..].starts_with("-l-");
            let numbered = b[i - 1].is_ascii_digit() || b[i - 1] == b'-' || lo[..i].ends_with("(") && lo[e..].starts_with([',', ')']);
            if !sugar && numbered {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit(to, i));
                last = e;
                i = e;
                continue;
            }
        }
        i += 1;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}
