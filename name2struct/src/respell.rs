//! ほかの読み方がすべて失敗した名前の、最後の書き直し: 語の途中の大文字、余分なハイフンと空白、
//! 種類の合わない括弧、二重のプライム、ドイツ語の語尾。
//!
//! 直し方ごとに PubChem の表題で構造と比べ、合うものがほとんどの場合だけを入れてある。

type Rule = fn(&[char]) -> Option<String>;

pub(crate) fn candidates(name: &str) -> Vec<String> {
    const RULES: &[Rule] = &[patent_prefix, mojibake_prime, small_symbols, salt_words, abbreviations, capitals, locant_hyphen, brackets, double_primes, locant_comma_space, split_words, acid_ester_hyphen, german_ending, double_hyphen, hyphen_after_ring, multiplier_hyphen, latin_greek, class_word_space, parent_in_brackets, old_group_words, hetero_bracket, relative_ester, spiro_brackets];
    let c: Vec<char> = name.chars().collect();
    let mut out: Vec<String> = Vec::new();
    let mut all = c.clone();
    for f in RULES {
        if let Some(x) = f(&all) {
            all = x.chars().collect();
        }
        if let Some(x) = f(&c) {
            out.push(x);
        }
    }
    // (糖の `5-O-toluoyl` を o-toluoyl にしない)
    if !c.windows(4).any(|w| digit(w[0]) && w[1..] == ['-', 'O', '-']) {
        out.push(name.to_ascii_lowercase());
    }
    out.insert(0, all.into_iter().collect());
    let mut seen: Vec<String> = Vec::new();
    for x in out {
        if x != name && !seen.contains(&x) {
            seen.push(x);
        }
    }
    seen.truncate(6);
    seen
}

fn digit(c: char) -> bool {
    c.is_ascii_digit()
}

fn at(c: &[char], i: usize) -> char {
    c.get(i).copied().unwrap_or(' ')
}

/// 特許の番号 `US8754233, 4-(5-…`, `US9670193, 20 (S)-N-(…` (後ろの数は化合物の番号)
fn patent_prefix(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    let (n, rest) = s.strip_prefix("US")?.split_once(", ")?;
    if n.len() < 7 || !n.chars().all(|c| c.is_ascii_alphanumeric()) {
        return None;
    }
    let rest = match rest.split_once(' ') {
        Some((k, r)) if k.len() < 5 && k.ends_with(digit) && k.trim_start_matches(|c: char| c.is_ascii_uppercase()).chars().all(digit) => r,
        _ => rest,
    };
    let rest = rest.rsplit_once(" [").filter(|x| x.1.strip_suffix(']').is_some_and(|n| n.chars().all(digit))).map_or(rest, |x| x.0);
    Some(rest.to_string())
}

/// 文字化けしたプライム `2,2 inverted exclamation mark-Bis(…)`, `5 inverted exclamation marka-Guanylic acid`
fn mojibake_prime(c: &[char]) -> Option<String> {
    const M: &str = " inverted exclamation mark";
    let s: String = c.iter().collect();
    if !s.contains(M) {
        return None;
    }
    let mut out = String::new();
    let mut rest = s.as_str();
    while let Some(i) = rest.find(M) {
        out.push_str(&rest[..i]);
        out.push('\'');
        rest = &rest[i + M.len()..];
        // `marka-` の a は文字化けの 2 文字目、`mark H-spiro`, `mark S)` の空白も元はない
        if rest.starts_with("a-") || rest.starts_with("a,") || rest.starts_with(' ') {
            rest = &rest[1..];
        }
    }
    Some(out + rest)
}

/// `n1-(3-…phenyl)-1,3-propanediamine` の N、ChemDraw の `-l6-sulfanone` の λ、頭の `(rac)-`、全体の引用符
fn small_symbols(c: &[char]) -> Option<String> {
    let mut o = String::new();
    for i in 0..c.len() {
        let free = i == 0 || matches!(c[i - 1], '-' | ',' | '(' | '[');
        if free && digit(at(c, i + 1)) && c[i] == 'n' && matches!(at(c, i + 2), '-' | ',') {
            o.push('N');
        } else if (free || digit(c[i - 1])) && c[i] == 'l' && matches!(at(c, i + 1), '4' | '5' | '6') && at(c, i + 2) == '-' {
            o.push_str("lambda");
        } else {
            o.push(c[i]);
        }
    }
    let t = o.trim_matches(['"', ' ']);
    let t = ["(rac)-", "[rac]-", "[Rac]-", "(Rac)-"].iter().find_map(|p| t.strip_prefix(p)).unwrap_or(t);
    t.chars().ne(c.iter().copied()).then(|| t.to_string())
}

/// 試薬カタログの略記 `2-(4-CL-PH)-5-ME-…`, `3,4-DI-Meo-benzylidene`, `((…)amino)AC)`, `ME 4-…benzoate`
fn abbreviations(c: &[char]) -> Option<String> {
    const WORDS: &[(&str, &str)] = &[
        ("PH", "phenyl"), ("ME", "methyl"), ("ET", "ethyl"), ("BU", "butyl"), ("PR", "propyl"), ("AC", "acetyl"), ("CL", "chloro"), ("BR", "bromo"), ("F", "fluoro"), ("I", "iodo"),
        ("HO", "hydroxy"), ("MEO", "methoxy"), ("Meo", "methoxy"), ("meo", "methoxy"), ("MeO", "methoxy"), ("ETO", "ethoxy"), ("Eto", "ethoxy"), ("eto", "ethoxy"), ("ACO", "acetoxy"), ("Aco", "acetoxy"),
        ("NO2", "nitro"), ("DI", "di"), ("di", "di"), ("TRI", "tri"), ("tri", "tri"), ("TETRA", "tetra"), ("tetra", "tetra"),
    ];
    const MULT: &[&str] = &["di", "tri", "tetra"];
    let s: String = c.iter().collect();
    // ほかの略記と紛れる 1 文字は、2 文字以上の略記のある名前だけ
    let b = s.as_bytes();
    let mut out = String::new();
    let (mut i, mut sure) = (0, false);
    while i < s.len() {
        let start = i == 0 || matches!(b[i - 1], b'-' | b'(' | b')' | b'[' | b']' | b' ');
        let hit = start.then(|| WORDS.iter().filter(|(w, _)| s[i..].starts_with(w) && b.get(i + w.len()).is_none_or(|x| matches!(x, b'-' | b'(' | b')' | b']' | b' '))).max_by_key(|x| x.0.len())).flatten();
        let Some((w, full)) = hit else {
            let ch = s[i..].chars().next()?;
            out.push(ch);
            i += ch.len_utf8();
            continue;
        };
        let mult = MULT.contains(full);
        // 元素記号 1 文字は `2-F-` のようにロカントの後だけ
        if w.len() == 1 && !(out.ends_with('-') && out[..out.len() - 1].ends_with(|c: char| c.is_ascii_digit()) || MULT.iter().any(|m| out.ends_with(m))) {
            out.push_str(w);
            i += w.len();
            continue;
        }
        sure |= w.len() > 1 && !mult;
        out.push_str(full);
        i += w.len();
        // `CL-PH` = chlorophenyl, `DI-Meo` = dimethoxy: 後ろがロカントや 1 文字の記号でなければつなぐ
        let next = s[i..].strip_prefix('-').unwrap_or("");
        let run = next.chars().take_while(|c| c.is_ascii_alphabetic()).count();
        if run > 1 || mult && run > 0 || run == 1 && next.starts_with("F-") {
            i += 1;
            // 続く語の頭の大文字
            let known = WORDS.iter().any(|(w, _)| next.starts_with(w) && !next[w.len()..].starts_with(|c: char| c.is_ascii_alphanumeric()));
            if known {
                // `chloro` の後の略記は、ここから始まる語として読む
                let (w2, f2) = WORDS.iter().filter(|(w, _)| next.starts_with(w) && !next[w.len()..].starts_with(|c: char| c.is_ascii_alphanumeric())).max_by_key(|x| x.0.len())?;
                out.push_str(f2);
                sure |= w2.len() > 1 && !MULT.contains(f2);
                i += w2.len();
                let after = s[i..].strip_prefix('-').unwrap_or("");
                if after.chars().take_while(|c| c.is_ascii_alphabetic()).count() > 1 {
                    i += 1;
                    let ch = s[i..].chars().next()?;
                    if let Some((w3, f3)) = WORDS.iter().filter(|(w, _)| after.starts_with(w) && !after[w.len()..].starts_with(|c: char| c.is_ascii_alphanumeric())).max_by_key(|x| x.0.len()) {
                        out.push_str(f3);
                        sure |= w3.len() > 1 && !MULT.contains(f3);
                        i += w3.len();
                    } else {
                        out.push(ch.to_ascii_lowercase());
                        i += 1;
                    }
                }
            } else {
                out.push(next.chars().next()?.to_ascii_lowercase());
                i += 1;
            }
        }
    }
    sure.then(|| out.replace("-YL", "-yl"))
}

/// 末尾の塩の略記と慣用の語: `… hcl`, `… 2HCl`, `… TFA`, `… (hydrochloride)`, `… hemifumarate`, `…, picolinyl ester`
fn salt_words(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    let low = s.to_ascii_lowercase();
    const ENDS: &[(&str, &str)] = &[
        (" hcl salt", " hydrochloride"),
        (" hydrochloric acid salt", " hydrochloride"),
        (" dihydrochloric acid salt", " dihydrochloride"),
        (" hcl", " hydrochloride"),
        (" 2hcl", " dihydrochloride"),
        (" 3hcl", " trihydrochloride"),
        (" hbr", " hydrobromide"),
        ("; tfa", ";trifluoroacetic acid"),
        (" tfa", " trifluoroacetate"),
        (" (hydrochloride)", " hydrochloride"),
        (" (dihydrochloride)", " dihydrochloride"),
        (" (hydrobromide)", " hydrobromide"),
        (" (trifluoroacetate)", " trifluoroacetate"),
        (" hydrocbromide", " hydrobromide"),
        (" xhydrate", " hydrate"),
        (" x-hydrate", " hydrate"),
        (" mono-hydrate", " monohydrate"),
        (" hexafluorophosphate(v)", " hexafluorophosphate"),
        (" dicyanamide", " dicyanoazanide"),
        (" hemifumarate", " fumarate (2:1)"),
        (" hemioxalate", " oxalate (2:1)"),
        (" hemisuccinate", " succinate (2:1)"),
        (" hemitartrate", " tartrate (2:1)"),
        (" hemimaleate", " maleate (2:1)"),
        (" carboniodidate", " carbonoiodidate"),
        (" picolinyl ester", " pyridin-3-ylmethyl ester"),
    ];
    // `… fumaric acid salt` = fumaric acid との塩 (成分 2 つのまま書く)
    if low.ends_with("ic acid salt") && low.matches("acid").count() == 1 {
        return Some(s[..s.len() - 5].to_string());
    }
    // (`X hemisuccinate` は半エステルのことが多いので、塩基性の N のある名前だけ)
    // NIST の `X, TFA` はトリフルオロアセチル化したもの
    if low.ends_with(", tfa") {
        return None;
    }
    if let Some((e, to)) = ENDS.iter().filter(|(e, _)| low.ends_with(e)).max_by_key(|x| x.0.len()) {
        if low.ends_with("hemisuccinate") && !["amin", "azin", "idin", "azol"].iter().any(|x| low.contains(x)) {
            return None;
        }
        return Some(format!("{}{to}", &s[..s.len() - e.len()]));
    }
    // 脂肪酸の GC-MS の `picolinyl` は 3-ピリジルメチル
    if low.starts_with("picolinyl ") && low.ends_with("oate") {
        return Some(format!("pyridin-3-ylmethyl {}", &s[10..]));
    }
    // `octadecenoic acid pyrrolidide`: 環の N のアミド
    for (w, ring) in [("pyrrolidide", "pyrrolidine"), ("piperidide", "piperidine"), ("morpholide", "morpholine")] {
        let Some(acid) = low.strip_suffix(w) else { continue };
        let acid = &s[..acid.trim_end_matches([' ', ',']).len()];
        if let Some(stem) = acid.strip_suffix("oic acid") {
            return Some(format!("1-({stem}oyl){ring}").replace(&format!("1-({stem}oyl)morpholine"), &format!("4-({stem}oyl)morpholine")));
        }
    }
    None
}

/// `[1,2,4]Oxadiazole`, `propanoic Acid, Methyl Ester`, `Toluene-3,5-D2`, `(3As,7aR)-`, `1 H-indol`
fn capitals(c: &[char]) -> Option<String> {
    let mut o: Vec<char> = c.to_vec();
    for i in 0..c.len() {
        let prev = if i == 0 { ' ' } else { c[i - 1] };
        if !c[i].is_ascii_uppercase() {
            continue;
        }
        // 語 (大文字 1 つと小文字 2 つ以上)
        if !prev.is_ascii_alphabetic() && at(c, i + 1).is_ascii_lowercase() && at(c, i + 2).is_ascii_lowercase() {
            o[i] = c[i].to_ascii_lowercase();
        }
        // 重水素の数 `-D5`
        if c[i] == 'D' && prev == '-' && digit(at(c, i + 1)) {
            o[i] = 'd';
        }
        // 立体の記号の中の橋頭の文字 `3As` = 3aS、ラセミの `2Rs` = 2RS
        if digit(prev) && matches!(at(c, i + 1), 'r' | 's' | 'R' | 'S') && matches!(at(c, i + 2), ',' | ')') {
            if ('A'..='H').contains(&c[i]) {
                o[i] = c[i].to_ascii_lowercase();
            }
            if matches!(c[i], 'A'..='H' | 'R' | 'S') {
                o[i + 1] = c[i + 1].to_ascii_uppercase();
            }
        }
    }
    // `1 H-indol` の空白
    let mut s = String::new();
    for i in 0..o.len() {
        if o[i] == ' ' && i > 0 && digit(o[i - 1]) && at(&o, i + 1) == 'H' && at(&o, i + 2) == '-' {
            continue;
        }
        s.push(o[i]);
    }
    (s.chars().ne(c.iter().copied())).then_some(s)
}

/// 語や括弧にじかに続くロカント: `ethyl]1,3-diazinane`, `but-3-en1-ol`, `cis4-[…]`
fn locant_hyphen(c: &[char]) -> Option<String> {
    let mut s = String::new();
    let mut hit = false;
    for i in 0..c.len() {
        if i > 0 && digit(c[i]) && (c[i - 1].is_ascii_lowercase() && i > 2 && c[i - 2].is_ascii_lowercase() || matches!(c[i - 1], ')' | ']')) {
            let end = (i..c.len()).find(|&k| !(digit(c[k]) || matches!(c[k], ',' | '\''))).unwrap_or(c.len());
            if at(c, end) == '-' && digit(c[end - 1]) || at(c, end) == '-' && c[end - 1] == '\'' {
                s.push('-');
                hit = true;
            }
        }
        s.push(c[i]);
    }
    hit.then_some(s)
}

/// 種類の合わない括弧 `N-{3-[…]-phenyl)-acrylamide`: 数が合うなら丸括弧にそろえる。
/// 縮合や環の大きさ `[1,3]`, `[2.2.1]`, `[b]` の角括弧はそのまま
fn brackets(c: &[char]) -> Option<String> {
    let mut stack: Vec<usize> = Vec::new();
    let mut o = c.to_vec();
    let mut hit = false;
    for i in 0..c.len() {
        match c[i] {
            '(' | '[' | '{' => stack.push(i),
            ')' | ']' | '}' => {
                let a = stack.pop()?;
                if !matches!((c[a], c[i]), ('(', ')') | ('[', ']') | ('{', '}')) {
                    hit = true;
                    o[a] = '(';
                    o[i] = ')';
                }
            }
            _ => {}
        }
    }
    (hit && stack.is_empty()).then(|| o.into_iter().collect())
}

/// `[1,1''-biphenyl]-3''-yl` で 1 つのプライムがどこにもない: 引用符 `"` から来た二重のプライム
fn double_primes(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    (s.contains("''") && !s.replace("''", "").contains('\'')).then(|| s.replace("''", "'"))
}

/// `N, N-dimethyl`, `1H-1, 2, 3-benzotriazol`, `spiro[…-5(6H), 5'(2'H)-…]`
fn locant_comma_space(c: &[char]) -> Option<String> {
    let mut s = String::new();
    let mut hit = false;
    for i in 0..c.len() {
        if c[i] == ' ' && i > 1 && c[i - 1] == ',' {
            let (p, q) = (c[i - 2], at(c, i + 1));
            let locant = |x: char| digit(x) || matches!(x, 'N' | '(' | '\'');
            if (digit(p) || matches!(p, 'N' | 'H' | ')' | '\'')) && locant(q) || s.ends_with("alpha,") && c[i + 1..].starts_with(&['a', 'l', 'p', 'h', 'a']) {
                hit = true;
                continue;
            }
        }
        s.push(c[i]);
    }
    hit.then_some(s)
}

/// 語の中のハイフン: `cyclopropane-carboxylic acid`, `dimeth-ylpyrimidin`, `cyclo-butylidene`, `benzene-sulfonamide`
fn split_words(c: &[char]) -> Option<String> {
    const BEFORE: &[&str] = &["cyclo", "meth", "zene", "fluoro", "benz", "hexa", "tetra", "mono", "idine", "azine", "propane", "hexane", "butane", "pentane"];
    const AFTER: &[&str] = &["carboxylic", "carboxylate", "carboxamide", "carbonitrile", "carbaldehyde", "sulfonamide", "sulfonic", "sulfonyl", "amide", "azol", "hydrofuran", "propionic"];
    let s: String = c.iter().collect();
    let mut out = String::new();
    let mut from = 0;
    for (i, _) in s.match_indices('-') {
        let (a, b) = (&s[..i], &s[i + 1..]);
        if a.ends_with(|x: char| x.is_ascii_lowercase()) && b.starts_with(|x: char| x.is_ascii_lowercase()) && (BEFORE.iter().any(|w| a.ends_with(w)) || AFTER.iter().any(|w| b.starts_with(w))) {
            out.push_str(&s[from..i]);
            from = i + 1;
        }
    }
    (from > 0).then(|| out + &s[from..])
}

/// `…carbamic acid-tert-butyl ester`
fn acid_ester_hyphen(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    (s.matches(" acid-").count() == 1 && s.trim_end().ends_with("ester")).then(|| s.replace(" acid-", " acid "))
}

/// ドイツ語の語尾: `pyrrolon`, `acetamid`, `nitril`, `naphthaldehyd`, `thion` (`acetat` は陰イオンと区別できないので直さない)
fn german_ending(c: &[char]) -> Option<String> {
    const ENDS: &[&str] = &["-on", "non", "lon", "enon", "amid", "imid", "amin", "ehyd", "nitril", "olin", "dion", "thion", "azid"];
    let s: String = c.iter().collect();
    ENDS.iter().any(|e| s.ends_with(e)).then(|| s + "e")
}

/// 抜けた文字の跡の `--` (`2--cyanoethyl`)
fn double_hyphen(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    (s.contains("--") && !s.contains("-->") && !s.contains("---")).then(|| s.replace("--", "-"))
}

/// 環の角括弧の後の余分なハイフン `bicyclo[3.2.0]-hept-2-ene`, `thiadiazolo[2',3':2,3]-imidazo[4,5-c]pyridine`
fn hyphen_after_ring(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    let mut out = String::with_capacity(s.len());
    for (k, ch) in s.char_indices() {
        if ch == '-' && out.ends_with(']') && s[k + 1..].starts_with(|x: char| x.is_ascii_lowercase()) {
            continue;
        }
        out.push(ch);
    }
    (out != s).then_some(out)
}

/// `tetrakis-(4-methylphenyl)`, `nonakis-phenyl`: 倍数接頭語の後の余分なハイフン
fn multiplier_hyphen(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    let low = s.to_ascii_lowercase();
    if low.len() != s.len() {
        return None;
    }
    let (b, lb) = (s.as_bytes(), low.as_bytes());
    let mut out = String::with_capacity(s.len());
    let mut from = 0;
    for k in 3..b.len().saturating_sub(1) {
        if b[k] != b'-' || !(low[..k].ends_with("kis") || low[..k].ends_with("tris") || low[..k].ends_with("bis")) {
            continue;
        }
        if matches!(b[k + 1], b'(' | b'[' | b'{') || lb[k + 1].is_ascii_lowercase() && low[..k].ends_with("kis") {
            out.push_str(&s[from..k]);
            from = k + 1;
        }
    }
    out.push_str(&s[from..]);
    (from > 0).then_some(out)
}

/// `a-methyl-`, `4-butyl-b-oxo-` = alpha, beta; `rac.-` = rac-
fn latin_greek(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    // `difluoromethyl-a-naphthyl ketone` は 2 つの基のケトン
    if s.ends_with("ketone") || s.ends_with("ether") {
        return None;
    }
    let t = s.strip_prefix("rac.-").or_else(|| s.strip_prefix("Rac.-")).unwrap_or(&s);
    let b = t.as_bytes();
    let mut out = String::with_capacity(t.len() + 8);
    let mut k = 0;
    while k < t.len() {
        let free = k == 0 || matches!(b[k - 1], b'-' | b',');
        // (`a,a-dimethyl` も)
        let end = b.get(k + 1) == Some(&b'-') && b.get(k + 2).is_some_and(|x| x.is_ascii_lowercase() || matches!(x, b'(' | b'[')) || b.get(k + 1) == Some(&b',') && b.get(k + 2) == Some(&b[k]) && b.get(k + 3) == Some(&b'-');
        if free && end && b[k] == b'a' {
            out.push_str("alpha");
        } else if free && end && b[k] == b'b' {
            out.push_str("beta");
        } else {
            let ch = t[k..].chars().next()?;
            out.push(ch);
            k += ch.len_utf8();
            continue;
        }
        k += 1;
    }
    (out != s).then_some(out)
}

/// `bis(10-carboxydecyl)disulfide`, `4-hydroxylphenyl`, `hydroxylamino`
fn class_word_space(c: &[char]) -> Option<String> {
    let s: String = c.iter().collect();
    for w in ["sulfide", "disulfide", "sulfone", "sulfoxide", "ether", "ester", "chloride", "bromide", "iodide"] {
        if let Some(h) = s.strip_suffix(w) {
            if h.ends_with([')', ']']) {
                return Some(format!("{h} {w}"));
            }
        }
    }
    let t = s.replace("ydroxylamino", "ydroxyamino").replace("ydroxylphenyl", "ydroxyphenyl").replace("ydroxyl-3", "ydroxy-3").replace("ydroxylmethyl", "ydroxymethyl");
    (t != s).then_some(t)
}

/// `[(4-methylbenzene)sulfonyl]`, `((1-methylpyrazole)-4-sulfonamido)`: 母体だけを括る括弧を接尾語まで広げる。
/// 前に基があれば N の置換基 (`[benzyl(4-methoxybenzene)sulfonamido]` = N-benzyl-4-methoxybenzenesulfonamido)
fn parent_in_brackets(c: &[char]) -> Option<String> {
    const SUFFIXES: &[&str] = &["sulfonamido", "sulfonamide", "sulfinyl", "sulfonyl", "carbonyl", "carboxamido"];
    let mut s: String = c.iter().collect();
    if !s.is_ascii() {
        return None;
    }
    let mut hit = false;
    let mut i = 0;
    while i < s.len() {
        let b = s.as_bytes();
        i += 1;
        if !matches!(b[i - 1], b')' | b']' | b'}') {
            continue;
        }
        let k = i - 1;
        // `)-4-sulfonamido`
        let mut w = i;
        let mut loc = false;
        if at_byte(b, w) == b'-' && at_byte(b, w + 1).is_ascii_digit() {
            let d = w + 1 + b[w + 1..].iter().take_while(|x| x.is_ascii_digit()).count();
            if at_byte(b, d) == b'-' {
                w = d + 1;
                loc = true;
            }
        }
        let Some(suffix) = SUFFIXES.iter().find(|x| s[w..].starts_with(**x)) else { continue };
        let Some(open) = open_of(b, k) else { continue };
        let inner = &s[open + 1..k];
        let parent = ["benzene", "pyridine", "thiophene", "pyrazole", "imidazole", "furan", "naphthalene", "indole", "pyrimidine", "thiazole", "oxazole", "pyrrole", "quinoline", "pyridazine", "pyrazine", "piperidine", "pyrrolidine", "cyclohexane", "cyclopropane"];
        if !inner.starts_with(|x: char| x.is_ascii_digit() || matches!(x, '(' | '[' | '{')) || !parent.iter().any(|p| inner.ends_with(p)) || !loc && !inner.ends_with("benzene") && !inner.ends_with("cyclohexane") && !inner.ends_with("cyclopropane") {
            continue;
        }
        let close = b[k] as char;
        let end = w + suffix.len();
        // 前が基なら、この基を含む括弧の中は `N-基-母体スルホンアミド`
        let before = &s[..open];
        let mut head = before.to_string();
        let mut bare = false;
        if before.ends_with(|x: char| x.is_ascii_alphabetic() || matches!(x, ')' | ']' | '}')) {
            if !suffix.starts_with("sulfonam") && !suffix.starts_with("carboxam") {
                continue;
            }
            let Some(o) = enclosing(before.as_bytes()) else { continue };
            if before[o + 1..].starts_with(|x: char| x.is_ascii_digit()) || before[o + 1..].contains('-') && !before[o + 1..].starts_with(['(', '[', '{']) {
                continue;
            }
            head = format!("{}N-{}-", &before[..o + 1], &before[o + 1..]);
            bare = true;
        }
        let middle = if bare { format!("{inner}{}", &s[k + 1..end]) } else { format!("{}{inner}{}{close}", &s[open..open + 1], &s[k + 1..end]) };
        let next = head.len() + middle.len();
        s = format!("{head}{middle}{}", &s[end..]);
        i = next;
        hit = true;
    }
    hit.then_some(s)
}

fn at_byte(b: &[u8], i: usize) -> u8 {
    b.get(i).copied().unwrap_or(b' ')
}

/// 閉じ括弧 `k` の相手
fn open_of(b: &[u8], k: usize) -> Option<usize> {
    enclosing(&b[..k])
}

/// `b` の終わりでまだ閉じていない、最も内側の開き括弧
fn enclosing(b: &[u8]) -> Option<usize> {
    let mut d = 0;
    for i in (0..b.len()).rev() {
        match b[i] {
            b')' | b']' | b'}' => d += 1,
            b'(' | b'[' | b'{' => {
                if d == 0 {
                    return Some(i);
                }
                d -= 1;
            }
            _ => {}
        }
    }
    None
}

/// 小文字にしても長さの変わらない名前だけ: (元の文字列, 小文字)
fn lowered(c: &[char]) -> Option<(String, String)> {
    let s: String = c.iter().collect();
    s.is_ascii().then(|| {
        let l = s.to_ascii_lowercase();
        (s, l)
    })
}

/// `phenethoxy`, `adamant-1-yl`, `[1]pyrindine` (= cyclopenta[b]pyridine), `2-tetrahydropyranyloxy`,
/// `2-furanoyl`, `(3,4-methylenedioxyphenethyl…`
fn old_group_words(c: &[char]) -> Option<String> {
    const WORDS: &[(&str, &str)] = &[
        ("phenethoxy", "phenethyloxy"),
        ("adamant-1-yl", "adamantan-1-yl"),
        ("adamant-2-yl", "adamantan-2-yl"),
        ("[1]pyrindin", "cyclopenta[b]pyridin"),
        ("[2]pyrindin", "cyclopenta[c]pyridin"),
        ("1-pyrindin", "cyclopenta[b]pyridin"),
        ("2-pyrindin", "cyclopenta[c]pyridin"),
        ("naphtyl", "naphthyl"),
        ("dioxo-1-thiomorpholin", "dioxothiomorpholin"),
        ("1-oxo-1-thiomorpholin", "1-oxothiomorpholin"),
        ("o-trimethylsilyl ", "O-(trimethylsilyl) "),
        ("o-triethylsilyl ", "O-(triethylsilyl) "),
        ("o-triphenylsilyl ", "O-(triphenylsilyl) "),
        ("-1-naphthohydrazide", "naphthalene-1-carbohydrazide"),
        ("-2-naphthohydrazide", "naphthalene-2-carbohydrazide"),
        ("-3-naphthohydrazide", "naphthalene-3-carbohydrazide"),
        ("2-furanoyl", "2-furoyl"),
        ("3-furanoyl", "3-furoyl"),
        ("2-tetrahydropyranyl", "tetrahydropyran-2-yl"),
        ("3-tetrahydropyranyl", "tetrahydropyran-3-yl"),
        ("4-tetrahydropyranyl", "tetrahydropyran-4-yl"),
        ("(3,4-methylenedioxyphenethyl", "(2-(1,3-benzodioxol-5-yl)ethyl"),
        ("(3,4-ethylenedioxyphenethyl", "(2-(2,3-dihydro-1,4-benzodioxin-6-yl)ethyl"),
    ];
    let (s, l) = lowered(c)?;
    let b = l.as_bytes();
    let mut out = String::new();
    let mut from = 0;
    let mut i = 0;
    while i < s.len() {
        let hit = WORDS.iter().find(|w| l[i..].starts_with(w.0)).filter(|w| {
            // (`3,4-tetrahydropyranyl` の 4 や `12-…` は位置の一部)
            // `4-tetrahydropyranylcyclopent-2-enone` の 4 は母体の位置なので、開き括弧の直後だけ
            if w.0.ends_with("tetrahydropyranyl") {
                return i > 0 && matches!(b[i - 1], b'(' | b'[' | b'{');
            }
            i == 0 || !w.0.starts_with(|x: char| x.is_ascii_digit()) || !(b[i - 1].is_ascii_digit() || b[i - 1] == b',')
        });
        match hit {
            Some(w) => {
                out.push_str(&s[from..i]);
                out.push_str(w.1);
                i += w.0.len();
                from = i;
            }
            None => i += 1,
        }
    }
    (from > 0).then(|| out + &s[from..])
}

/// `5-methyl[1,2,4]oxadiazole`, `7,8-dihydro[1,6]naphthyridine`: 基の後の位置の角括弧
/// (縮合の `benzo[1,3]dioxole` は除く)
fn hetero_bracket(c: &[char]) -> Option<String> {
    const BEFORE: &[&str] = &["yl", "hydro", "bromo", "chloro", "fluoro", "iodo", "amino", "oxo", "oxy", "nitro", "cyano", "thio", "sulfanyl", ")"];
    const RINGS: &[&str] = &["oxadiaz", "thiadiaz", "naphthyrid", "diox", "triaz", "oxathi", "dithi", "oxaz", "thiaz", "diazep", "oxazep", "tetraz"];
    let (s, l) = lowered(c)?;
    let mut out = String::new();
    let mut from = 0;
    for (k, _) in l.match_indices('[') {
        let Some(e) = l[k..].find(']').map(|e| e + k) else { continue };
        let inner = &l[k + 1..e];
        let locants = inner.contains(',') && inner.split(',').all(|x| !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit()));
        if locants && BEFORE.iter().any(|w| l[..k].ends_with(w)) && RINGS.iter().any(|r| l[e + 1..].starts_with(r)) {
            out.push_str(&s[from..k]);
            out.push_str(&format!("-{inner}-"));
            from = e + 1;
        }
    }
    (from > 0).then(|| out + &s[from..])
}

/// `trans-1-benzyl 3-methyl 2-methylpiperidine-1,3-dicarboxylate`: 立体の語は酸のもの
fn relative_ester(c: &[char]) -> Option<String> {
    let (s, l) = lowered(c)?;
    let mut k = 0;
    for w in ["(+/-)-", "(+-)-", "rac-"] {
        if l[k..].starts_with(w) {
            k += w.len();
        }
    }
    let start = k;
    if let Some(w) = ["trans-", "cis-"].iter().find(|w| l[k..].starts_with(**w)) {
        k += w.len();
    } else if l[k..].starts_with('(') {
        let e = l[k..].find(")-")? + k;
        if !s[k + 1..e].bytes().all(|b| matches!(b, b'0'..=b'9' | b',' | b'R' | b'S' | b'E' | b'Z' | b'a' | b'b')) {
            return None;
        }
        k = e + 2;
    }
    let descriptor = &s[start..k];
    let words: Vec<&str> = s[k..].split(' ').collect();
    let [a, b, acid] = words.as_slice() else { return None };
    let located = |w: &str| w.len() > 3 && w.as_bytes()[0].is_ascii_digit() && w.as_bytes()[1] == b'-' && (w.ends_with("yl") || w.ends_with("yl)"));
    (!descriptor.is_empty() && located(a) && located(b) && acid.ends_with("dicarboxylate") && !acid.starts_with('(')).then(|| format!("{a} {b} {descriptor}{acid}"))
}

/// `spiro(piperidine-4,2'-quinazoline)`: 丸括弧のスピロ
fn spiro_brackets(c: &[char]) -> Option<String> {
    let (s, l) = lowered(c)?;
    let mut o = s.clone().into_bytes();
    let mut hit = false;
    for (k, _) in l.match_indices("spiro(") {
        let a = k + 5;
        let mut d = 0;
        for i in a..o.len() {
            match o[i] {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => {
                    d -= 1;
                    if d == 0 {
                        if o[i] == b')' {
                            o[a] = b'[';
                            o[i] = b']';
                            hit = true;
                        }
                        break;
                    }
                }
                _ => {}
            }
        }
    }
    hit.then(|| String::from_utf8(o).ok()).flatten()
}
