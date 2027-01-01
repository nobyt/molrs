//! 読めなかった名前の書き方を直して読み直す (`2-O,2-O'-diethyl … -2,2-dicarboxylate`, `Benzene,1,4-bis[…]-`,
//! `tricyclo[5,2,1,0 2,6]decane`, `Rel-diethyl (2R,3S)-…`)。どの規則も書き手の決まった癖だけを直す。

type Rule = fn(&str) -> Option<String>;

/// 直した名前の候補: 全部の規則を順に当てたもの、次に 1 つだけ当てたもの
pub(crate) fn candidates(name: &str) -> Vec<String> {
    const RULES: &[Rule] = &[
        registry_prefix,
        wrapped_lines,
        mojibake_greek,
        starred_descriptor,
        sup_locants,
        spaced_descriptor,
        lower_l_amino_acid,
        amino_acid_n_field,
        bare_ring_on_n,
        inverted_glycoside,
        multiple_salt,
        ester_oxygen_primes,
        paired_ester_words,
        von_baeyer_commas,
        lost_bridgehead,
        lost_bridgehead_five,
        replacement_before_spiro,
        locant_before_spiro,
    thieno_two_four,
        cas_comma_space,
        leading_rel,
        small_words,
        glued_descriptor,
        inner_descriptor,
        round_fusion,
        s_mercapto,
        n_amino,
        n_protected_amino,
        hyphened_ester_words,
        hyphened_glycoside,
        greek_steroid,
        diazolin,
        ring_in_round_brackets,
        purine_f,
        purine_g,
        diphosphine,
        yl_thiol,
        cas_bare_prefix,
        cas_acid_amide,
        cas_sugar,
        azoxy_nno,
        round_benz,
        spaced_locant,
        lower_ez_block,
        greek_numbered_group,
    ];
    let mut out: Vec<String> = Vec::new();
    let mut all = name.to_string();
    for f in RULES {
        if let Some(x) = f(&all) {
            all = x;
        }
        if let Some(x) = f(name) {
            out.push(x);
        }
    }
    out.insert(0, all);
    let mut seen: Vec<String> = Vec::new();
    for x in out {
        if x != name && !seen.contains(&x) {
            seen.push(x);
        }
    }
    seen.truncate(5);
    seen
}

/// 78 字ごとの折り返しの空白 (0 起点で 78, 157, …) を外した名前
/// (`…-5-(1, 3-thiazolidin…`, `…[7.3.0.0 <3,7>]…`: 記号の間でも折り返す)
fn wrapped_lines(name: &str) -> Option<String> {
    // (混合物の成分の間の語の区切り `… methyl 5-fluoro…; …` と取り違えない)
    if name.contains(';') {
        return None;
    }
    let c: Vec<char> = name.chars().collect();
    let cuts: Vec<usize> = (0..)
        .map(|k| 78 + 79 * k)
        .take_while(|&i| i + 1 < c.len() && c[i] == ' ' && !matches!(c[i - 1], ' ' | ';') && c[i + 1] != ' ')
        .collect();
    (!cuts.is_empty()).then(|| c.iter().enumerate().filter(|(i, _)| !cuts.contains(i)).map(|x| x.1).collect())
}

/// 文字化けしたギリシャ文字とプライム: `I+/--methyl` = alpha-methyl、`I(2)-D-` = beta-D-、`2,2a(2)-bi` = 2,2'-bi、
/// `(1a3)` = (1->3)
fn mojibake_greek(name: &str) -> Option<String> {
    let carot = name.to_ascii_lowercase().contains("carot");
    if !["I+/-", "I(2)", "I(3)", "a(2)", "(1a"].iter().any(|x| name.contains(x)) && !(carot && name.contains("Imicro")) {
        return None;
    }
    // カロテノイドの端の環 (`Imicro,I-Caroten-3-ol`): ε と ψ
    let src = if carot { name.replace("Imicro", "epsilon").replace(",I-", ",psi-").replace("-I,I-", "-psi,psi-") } else { name.to_string() };
    let mut out = src.replace("I+/-", "alpha").replace("I(2)", "beta").replace("I(3)", "gamma").replace("a(2)", "'");
    for a in 1..=9 {
        for b in 1..=9 {
            out = out.replace(&format!("({a}a{b})"), &format!("({a}->{b})"));
        }
    }
    (out != name).then_some(out)
}

/// 古い CAS の `[S-(R*,S*)]-` = (S,R)-、`(3S-(3R*,4S*))-` = (3S,4R)-: 外の記号が基準の中心 (番号がなければ最初の `*`) の
/// 絶対配置で、星つきの記号はそれに合わせてそのままか全部逆にする
fn starred_descriptor(name: &str) -> Option<String> {
    let mut out = name.to_string();
    let mut from = 0;
    let mut changed = false;
    while let Some(i) = out[from..].find("-(").map(|i| i + from) {
        from = i + 2;
        let Some(open) = out[..i].rfind(['(', '[']) else { continue };
        let head = &out[open + 1..i];
        let loc = head.trim_end_matches(['R', 'S']);
        if head.len() != loc.len() + 1 || !loc.chars().all(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        let Some(end) = close_of(&out, i + 1) else { continue };
        // 外の括弧もすぐ閉じる
        if !out[end + 1..].starts_with([')', ']']) || !out[i + 2..end].contains('*') {
            continue;
        }
        let items: Vec<&str> = out[i + 2..end].split(',').map(str::trim).collect();
        let starred = |x: &str| x.strip_suffix('*').and_then(|y| y.strip_suffix(['R', 'S'])).map(str::to_string);
        // 入れ子 (`4S*(R*)`) や環の alpha/beta は扱わない
        if items.iter().any(|x| starred(x).is_none() && !(x.ends_with(['E', 'Z']) && x[..x.len() - 1].chars().all(|c| c.is_ascii_alphanumeric()))) {
            continue;
        }
        let Some(key) = items.iter().find(|x| starred(x).is_some_and(|l| loc.is_empty() || l == loc)) else { continue };
        let flip = !key[..key.len() - 1].ends_with(&head[loc.len()..]);
        let new: Vec<String> = items
            .iter()
            .map(|x| match (starred(x), x.contains("R*") == flip) {
                (None, _) => x.to_string(),
                (Some(l), true) => l + "S",
                (Some(l), false) => l + "R",
            })
            .collect();
        let new = format!("({})", new.join(","));
        out.replace_range(open..end + 2, &new);
        from = open + new.len();
        changed = true;
    }
    changed.then_some(out)
}

/// 上付きの末尾の字が落ちた橋の番号 `tricyclo[7.4.0.0(2),]trideca-1(9),2(7),…` = 0(2,7)、
/// `tetracyclo[7.7.0.0(2),.0(1)(1),(1)]hexadeca-…,11(16)-…` = 0(2,7).0(11,16)
fn lost_bridgehead(name: &str) -> Option<String> {
    lost_bridge_numbers(name, false)
}

/// `[7.4.0.0(2),]` は 0(2,7) がほとんどだが、二重結合の番号と合わなければ 0(2,6) (`…-1(9),3,5,7-tetraen`)
fn lost_bridgehead_five(name: &str) -> Option<String> {
    lost_bridge_numbers(name, true)
}

fn lost_bridge_numbers(name: &str, five: bool) -> Option<String> {
    // 1 つ目の橋の相手: 二重結合の番号に現れないときは、環の大きさの並びごとに決まっている
    const TABLE: &[(&str, u32)] = &[
        ("7.4.0.0(2)", 7),
        ("7.3.0.0(2)", 6),
        ("6.2.1.0(1)", 6),
        ("6.4.0.0(2)", 6),
        ("8.4.0.0(2)", 7),
        ("8.4.0.0(3)", 7),
        ("7.2.1.0(2)", 7),
        ("5.2.1.0(1)", 5),
        ("15.3.1.0(3)", 8),
        ("7.3.0.0(3)", 7),
        ("15.4.0.0(3)", 8),
        ("7.4.0.0(3)", 7),
        ("14.4.0.0(3)", 8),
        ("7.3.1.0(2)", 7),
        ("16.4.0.0(3)", 8),
        ("14.3.1.1(3)", 7),
        ("17.4.0.0(3)", 8),
        ("3.3.1.1(3)", 7),
        ("5.2.1.0(2)", 6),
        ("6.4.0.0(3)", 5),
        ("6.3.0.0(2)", 6),
        ("7.5.0.0(3)", 7),
        ("7.7.0.0(2)", 7),
        ("8.7.0.0(2)", 7),
        ("8.7.0.0(3)", 8),
    ];
    let at = name.find("),]").or_else(|| name.find("),.0(1)("))?;
    let open = name[..at].rfind('[')?;
    let close = open + name[open..].find(']')?;
    let first_end = open + name[open..close].find("),")? + 1;
    let head = &name[open + 1..first_end];
    let rest = &name[first_end + 1..close];
    let tail = &name[close + 1..];
    let (sizes, a) = head.strip_suffix(')')?.rsplit_once('(')?;
    if !sizes.chars().all(|c| c.is_ascii_digit() || c == '.') || a.is_empty() || !a.chars().all(digit) {
        return None;
    }
    // `…-1(9),2(7),…`, スピロでは `1'(9'),2'(7')`
    let partner = |a: &str| -> Option<u32> {
        [format!("{a}("), format!("{a}'(")].iter().find_map(|k| {
            let i = tail.find(k.as_str()).filter(|&i| i > 0 && matches!(tail.as_bytes()[i - 1], b'-' | b','))?;
            let n: String = tail[i + k.len()..].chars().take_while(|c| digit(*c)).collect();
            let after = &tail[i + k.len() + n.len()..];
            (after.starts_with(')') || after.starts_with("')")).then(|| n.parse().ok())?
        })
    };
    let first = match partner(a) {
        Some(_) if five => return None,
        Some(n) => n,
        None if five => matches!(head, "7.4.0.0(2)" | "7.7.0.0(2)").then_some(6)?,
        // `…-1(9),2,4,7-tetraen`: 7 番が 8 番との二重結合に使われるので、橋頭は 6 番 (N)
        None if matches!(head, "7.4.0.0(2)" | "7.7.0.0(2)") && tail.contains(",2,4,7") => 6,
        None => {
            let n = TABLE.iter().find(|(k, _)| *k == head)?.1;
            // 8 番ではなく 7 番に R/S があれば、橋頭は 7 番 (`(7'S)-…-3'-aza…[15.4.0.0(3),]…`: ピロリジン)
            let stereo = |n: u32| ["R", "S", "'R", "'S"].iter().any(|x| [format!("({n}{x}"), format!(",{n}{x}")].iter().any(|k| name.contains(k.as_str())));
            if n == 8 && stereo(7) && !stereo(8) { 7 } else { n }
        }
    };
    let second = if rest.is_empty() {
        String::new()
    } else {
        // `.0(1)(1),(1)` = 0(11,1?)
        let d = rest.strip_prefix(".0(1)(")?.strip_suffix("),(1)").filter(|d| d.len() == 1)?;
        let b = format!("1{d}");
        let n = partner(&b).or_else(|| b.parse::<u32>().ok().map(|b| b + 5)).filter(|n| (12..20).contains(n))?;
        format!(".0({b},{n})")
    };
    Some(format!("{}{sizes}({a},{first}){second}{}", &name[..=open], &name[close..]))
}

/// `dihydropyrano[2,3]thieno[2,4-b]pyrimidin-4-one` (ある命名ソフトの登録名): チオフェンの 2,4 位は隣り合わないので
/// 縮合できない。SMILES と照らすと、どれも `pyrano[4',3':4,5]thieno[2,3-d]` (`6,9-dihydro` のものだけ
/// `pyrano[3',4':4,5]thieno[3,2-d]`、ピリジン環が芳香族なら `pyrido[3',2':4,5]thieno[3,2-d]`) で、ほかのロカントはその環の番号どおり。
fn thieno_two_four(name: &str) -> Option<String> {
    let at = name.find("[2,3]thieno[2,4-")?;
    let tail = name[at + 16..].strip_prefix(['b', 'd'])?.strip_prefix(']')?;
    if !["pyrimid", "[1,3]oxazin", "triazin"].iter().any(|w| tail.starts_with(w)) {
        return None;
    }
    let head = &name[..at];
    let tail = if tail.starts_with("triazin") { format!("[1,2,3]{tail}") } else { tail.to_string() };
    let saturated = ["5H-pyrido", "6H-pyrido", "hexahydropyrido", "tetrahydropyrido", "6,8-dihydropyrido"].iter().any(|w| head.ends_with(w));
    let fused = if head.ends_with("pyrido") && !saturated { "[3',2':4,5]thieno[3,2-d]" } else if head.ends_with("pyrano") && head.contains("6,9-dihydro") { "[3',4':4,5]thieno[3,2-d]" } else { "[4',3':4,5]thieno[2,3-d]" };
    ["pyrano", "pyrido", "cyclopenta", "cyclohepta", "cycloocta", "benzo"].iter().any(|w| head.ends_with(w)).then(|| format!("{head}{fused}{tail}"))
}

/// Lexichem の古い書き方 `…-7-methoxy-1'-spiro[…indole-4,4'-piperidine]carboxamide`, `3-spiro[…]yl`:
/// 接尾語の位置を角括弧の後ろへ戻す
fn locant_before_spiro(name: &str) -> Option<String> {
    let mut from = 0;
    while let Some(at) = name[from..].find("-spiro[").map(|i| i + from) {
        from = at + 1;
        let ls = name[..at].rfind(|c: char| !(digit(c) || c == '\'')).map_or(0, |i| i + 1);
        let loc = &name[ls..at];
        if !loc.starts_with(digit) || ls > 0 && !matches!(name.as_bytes()[ls - 1], b'-' | b'[' | b'(') {
            continue;
        }
        let close = close_of(name, at + 6)?;
        let tail = &name[close + 1..];
        if !["yl", "one", "ol", "amine", "imine", "thione", "carbo"].iter().any(|w| tail.starts_with(w)) {
            continue;
        }
        // 前が置換基ならそのハイフンも外す
        let head = name[..ls].strip_suffix('-').filter(|h| h.ends_with(|c: char| c.is_ascii_lowercase() || matches!(c, ')' | ']'))).unwrap_or(&name[..ls]);
        // `(1S)-3-spiro[…` の記述子の後はハイフンを残す
        let descriptor = head.len() < ls && head.ends_with(')') && open_of(head, head.len() - 1).is_some_and(|o| head[o + 1..].starts_with(|c: char| digit(c) || matches!(c, 'R' | 'S' | 'E' | 'Z')) && head[o + 1..head.len() - 1].chars().all(|c| digit(c) || matches!(c, 'R' | 'S' | 'E' | 'Z' | ',' | '\'' | 'a' | 'b')));
        let head = if descriptor { &name[..ls] } else { head };
        return Some(format!("{head}{}-{loc}-{tail}", &name[at + 1..=close]));
    }
    None
}

/// スピロの前に出した骨格置換と、括弧の後ろの二重結合を、von Baeyer の成分に戻す:
/// `3',9'-dioxaspiro[piperidine-4,5'-tricyclo[8.4.0.0^{2,7}]tetradecane]-1'(10'),11',13'-triene`
/// = `spiro[piperidine-4,5'-3,9-dioxatricyclo[8.4.0.0^{2,7}]tetradeca-1(10),11,13-triene]`
fn replacement_before_spiro(name: &str) -> Option<String> {
    const COUNT: &[&str] = &["di", "tri", "tetra", "penta", "hexa", ""];
    const HETERO: &[&str] = &["oxa", "aza", "thia", "sila", "selena", "phospha", "bora"];
    let lower = name.to_ascii_lowercase();
    let at = lower.find("spiro[")?;
    let is_hetero = |w: &str| COUNT.iter().any(|c| w.strip_prefix(c).is_some_and(|r| HETERO.contains(&r)));
    // `9',16'-dioxa-3'-aza` を後ろから 1 組ずつ
    let mut start = at;
    let mut primes: Option<usize> = None;
    let mut cited: Vec<String> = Vec::new();
    loop {
        let before = lower[..start].strip_suffix('-').filter(|_| start < at).unwrap_or(&lower[..start]);
        let Some((left, word)) = before.rsplit_once('-') else { break };
        if !is_hetero(word) {
            break;
        }
        let ls = left.rfind(|c: char| !(digit(c) || c == '\'' || c == ',')).map_or(0, |i| i + 1);
        let locs = &left[ls..];
        for l in locs.split(',') {
            let n = l.trim_end_matches('\'').len();
            if n == 0 || primes.is_some_and(|p| p != l.len() - n) {
                return None;
            }
            primes = Some(l.len() - n);
        }
        cited.insert(0, format!("{}-{word}", locs.replace('\'', "")));
        start = ls;
    }
    let primes = primes.filter(|&p| p < 2)?;
    let open = at + 5;
    let close = close_of(name, open)?;
    let body = &lower[open + 1..close];
    // スピロ原子の番号 `-4,5'-` で成分に分ける
    let mut depth = 0;
    let mut cut = None;
    for (i, c) in body.char_indices() {
        match c {
            '[' | '(' | '{' => depth += 1,
            ']' | ')' | '}' => depth -= 1,
            '-' if depth == 0 => {
                let e = body[i + 1..].find('-').map_or(body.len(), |e| i + 1 + e);
                if let Some((a, b)) = body[i + 1..e].split_once(',') {
                    let b = b.strip_suffix('\'');
                    if e < body.len() && a.chars().all(digit) && b.is_some_and(|b| b.chars().all(digit)) {
                        cut = Some((i, e + 1));
                        break;
                    }
                }
            }
            _ => {}
        }
    }
    let (a, b) = cut?;
    let mut parts = [body[..a].to_string(), body[b..].to_string()];
    let part = &mut parts[primes];
    if !["bicyclo[", "tricyclo[", "tetracyclo[", "pentacyclo["].iter().any(|x| part.starts_with(x)) {
        return None;
    }
    // 括弧の後ろの二重結合 `-1'(10'),11',13'-trien`
    let mut tail = name[close + 1..].to_string();
    let e = tail.char_indices().skip(1).find(|&(_, c)| !(digit(c) || matches!(c, '\'' | ',' | '(' | ')'))).map_or(tail.len(), |x| x.0);
    if tail.starts_with('-') && tail[e..].starts_with('-') {
        let word: String = tail[e + 1..].chars().take_while(|c| c.is_ascii_alphabetic()).collect();
        let stem = word.strip_suffix('e').unwrap_or(&word);
        let locs = &tail[1..e];
        let own = locs.split([',', '(', ')']).filter(|x| !x.is_empty()).all(|l| l.chars().filter(|c| *c == '\'').count() == primes);
        if own && ["en", "dien", "trien", "tetraen", "pentaen", "hexaen"].contains(&stem) {
            let alkane = part.strip_suffix("ane").or_else(|| part.strip_suffix("an"))?.to_string();
            let a = if stem == "en" { "" } else { "a" };
            *part = format!("{alkane}{a}-{}-{word}", locs.replace('\'', ""));
            tail = tail[e + 1 + word.len()..].to_string();
        }
    }
    *part = format!("{}{part}", cited.join("-"));
    Some(format!("{}spiro[{}{}{}]{tail}", &name[..start], parts[0], &body[a..b], parts[1]))
}

/// 上付きを書き下したもの: `tricyclo(3.3.1.1(sup 3,7))decane` = `[3.3.1.1^{3,7}]`、`N(sup 4)-` = `N4-`
fn sup_locants(name: &str) -> Option<String> {
    let mut out = name.to_string();
    while let Some(i) = out.find("(sup ") {
        let e = i + out[i..].find(')')?;
        let inner = out[i + 5..e].trim().replace(' ', "");
        if inner.is_empty() || !inner.chars().all(|c| digit(c) || matches!(c, ',' | '\'')) {
            return None;
        }
        if inner.contains(',') {
            // 橋の番号。`(3.3.1.1(sup 3,7))` の丸括弧は角括弧に、`o(sup` は 0 に
            let open = out[..i].rfind(['(', '[']).filter(|&k| out[..k].ends_with("cyclo"))?;
            let close = close_of(&out, open)?;
            out.replace_range(close..close + 1, "]");
            out.replace_range(i..e + 1, &format!("^{{{inner}}}"));
            out.replace_range(open..open + 1, "[");
            if out[..i].ends_with('o') {
                out.replace_range(i - 1..i, "0");
            }
        } else if inner == "1" && out[..i].ends_with('N') && out.to_ascii_lowercase().contains("urea") {
            // `Urea, N-aryl-N(sup 1)-methyl-`: もう一方の N
            out.replace_range(i..e + 1, "'");
        } else {
            out.replace_range(i..e + 1, &inner);
        }
    }
    (out != name).then_some(out)
}

/// ACD の `N~1~-1,3-thiazol-2-ylglycinamide`, `N5-1-naphthyl-…` = N1-(1,3-thiazol-2-yl)glycinamide:
/// 番号つきの N に、番号で始まる環の基が括弧なしで続く
fn bare_ring_on_n(name: &str) -> Option<String> {
    let b = name.as_bytes();
    let mut from = 0;
    while let Some(i) = name[from..].find('N').map(|i| i + from) {
        from = i + 1;
        if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            continue;
        }
        let rest = name[i + 1..].trim_start_matches('~');
        let after = rest.trim_start_matches(|c: char| c.is_ascii_digit());
        if after.len() == rest.len() {
            continue;
        }
        let Some(group) = after.trim_start_matches('~').strip_prefix('-') else { continue };
        if !group.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let start = name.len() - group.len();
        // 最初の `yl` まで (途中の括弧は飛ばす)
        let mut depth = 0i32;
        let end = (start..name.len()).find(|&k| {
            match b[k] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            depth == 0 && name.is_char_boundary(k) && name[k..].starts_with("yl") && !name[start..k].ends_with("eth") && !name[start..k].ends_with("prop")
        })?;
        return (depth == 0).then(|| format!("{}({}){}", &name[..start], &name[start..end + 2], &name[end + 2..]));
    }
    None
}

/// `(2R, 4R)-4-benzyloxy-…`, `1, 5-dihydro`: ロカントの間の空白
fn spaced_descriptor(name: &str) -> Option<String> {
    let c: Vec<char> = name.chars().collect();
    let mut out = String::new();
    let mut hit = false;
    for i in 0..c.len() {
        if c[i] == ' ' && i > 1 && c[i - 1] == ',' && c.get(i + 1).copied().is_some_and(digit) {
            // 前後とも `2R`, `1`, `3a`, `2'` のような短いロカント
            let is_loc = |x: &[char]| !x.is_empty() && x.len() < 5 && digit(x[0]) && x.iter().all(|c| digit(*c) || matches!(c, 'R' | 'S' | 'E' | 'Z' | 'H' | 'a' | 'b' | '\''));
            let p = c[..i - 1].iter().rposition(|x| !x.is_alphanumeric() && *x != '\'').map_or(0, |k| k + 1);
            let q = c[i + 1..].iter().position(|x| !x.is_alphanumeric() && *x != '\'').map_or(c.len(), |k| k + i + 1);
            if is_loc(&c[p..i - 1]) && is_loc(&c[i + 1..q]) && c.get(q).is_some_and(|x| matches!(x, ',' | ')' | '-')) {
                hit = true;
                continue;
            }
        }
        out.push(c[i]);
    }
    hit.then_some(out)
}

/// `l-Norvalyl-l-norvaline` = L-…: 小文字の l- / d- / dl-
fn lower_l_amino_acid(name: &str) -> Option<String> {
    const ACIDS: &[&str] = &[
        "alan", "valyl", "valin", "leuc", "isoleuc", "norval", "norleuc", "prol", "phenylalan", "methion", "tyros", "tryptoph", "ser", "threon", "lys", "histid", "argin", "aspar", "glutam", "ornith", "cyst", "pipecol", "homoser",
    ];
    let low = name.to_ascii_lowercase();
    let mut out = name.to_string();
    for (from, to) in [("dl-", "DL-"), ("l-", "L-"), ("d-", "D-")] {
        for (i, _) in name.match_indices(from) {
            let start = i == 0 || matches!(name.as_bytes()[i - 1], b'-' | b' ' | b'(' | b'[');
            if start && ACIDS.iter().any(|a| low[i + from.len()..].starts_with(a)) {
                out.replace_range(i..i + from.len(), to);
            }
        }
    }
    (out != name).then_some(out)
}

/// `6-Aminocaproic acid, N-allyloxycarbonyl-, dodecyl ester`: アミノ基の N の基を接頭語に
/// = `6-[(allyloxycarbonyl)amino]caproic acid, dodecyl ester`。ピペコリン酸は環の N
fn amino_acid_n_field(name: &str) -> Option<String> {
    let fields = outer_fields(name);
    let [head, group, rest @ ..] = fields.as_slice() else { return None };
    let x = group.strip_prefix("N-").or_else(|| group.strip_prefix("n-"))?.strip_suffix('-').unwrap_or(&group[2..]);
    let low = head.to_ascii_lowercase();
    let new = if low.ends_with("pipecolic acid") && !low.contains("yl") {
        format!("{}piperidine-2-carboxylic acid, 1-[{x}]-", &head[..head.len() - "pipecolic acid".len()])
    } else {
        if !low.ends_with(" acid") || low.matches("amino").count() != 1 {
            return None;
        }
        let i = low.find("amino")?;
        if !low[..i].strip_suffix('-').is_some_and(|l| l.ends_with(digit)) || !x.ends_with("yl") || x.contains("N-") {
            return None;
        }
        format!("{}[({x})amino]{}", &head[..i], &head[i + 5..])
    };
    let mut out = new;
    for r in rest {
        out.push_str(", ");
        out.push_str(r);
    }
    Some(out)
}

/// 括弧の外の `, ` で区切る
fn outer_fields(s: &str) -> Vec<&str> {
    let mut depth = 0i32;
    let mut out = Vec::new();
    let mut st = 0;
    let b = s.as_bytes();
    for i in 0..b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && b.get(i + 1) == Some(&b' ') => {
                out.push(&s[st..i]);
                st = i + 2;
            }
            _ => {}
        }
    }
    out.push(&s[st..]);
    out
}

/// CAS の倒置したグリコシド `beta-D-Galactopyranoside, ethyl 1-thio-, 2,4,6-tribenzoate` →
/// `ethyl 1-thio-beta-D-galactopyranoside, 2,4,6-tribenzoate`、`beta-D-Glucopyranosiduronic acid, 4-nitrophenyl` →
/// `4-nitrophenyl beta-D-glucopyranosiduronic acid`。文字化けした α, β (`I+/-`, `I(2)`) も直す
fn inverted_glycoside(name: &str) -> Option<String> {
    let (first, _) = name.split_once(", ")?;
    let lf = first.to_ascii_lowercase();
    let acid = lf.ends_with("osiduronic acid");
    if !(acid || lf.ends_with("oside")) || lf.contains(['(', ' ']) && !acid {
        return None;
    }
    let text = name.to_string();
    let text = text.split_once(" (9CI)").map_or(text.clone(), |x| x.0.to_string());
    let mut fields = outer_fields(&text);
    let mut sugar = fields.remove(0).to_string();
    // 後ろの立体 `…, beta-D-`
    if let Some(c) = fields.last().filter(|c| matches!(c.to_ascii_lowercase().as_str(), "alpha-d-" | "beta-d-" | "alpha-l-" | "beta-l-")) {
        sugar = format!("{c}{sugar}");
        fields.pop();
    }
    let low = sugar.to_ascii_lowercase();
    let (cfg, body) = match low.find("-d-").or_else(|| low.find("-l-")) {
        Some(k) if matches!(&low[..k], "alpha" | "beta" | "a" | "b") => {
            let anomer = if low.starts_with('a') { "alpha" } else { "beta" };
            (format!("{anomer}-{}-", low[k + 1..k + 2].to_ascii_uppercase()), low[k + 3..].to_string())
        }
        _ => match sugar.split_once('-') {
            Some((c @ ("D" | "L"), r)) => (format!("{c}-"), r.to_ascii_lowercase()),
            _ => (String::new(), low.clone()),
        },
    };
    if !body.bytes().all(|c| c.is_ascii_lowercase() || c == b' ') || fields.is_empty() {
        return None;
    }
    let second = fields.remove(0);
    // アルコールの基と、糖の接頭語
    let mut depth = 0i32;
    let cut = second.char_indices().find(|&(_, c)| {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        depth == 0 && c == ' '
    });
    let (alcohol, prefix) = match cut {
        Some((k, _)) => (&second[..k], &second[k + 1..]),
        // `methyl-4-O-decyl-`
        None => match ["methyl-", "ethyl-", "phenyl-"].iter().find(|m| second.starts_with(**m) && second[m.len()..].starts_with(digit)) {
            Some(m) => (&second[..m.len() - 1], &second[m.len()..]),
            None => (second.trim_end_matches('-'), ""),
        },
    };
    if !alcohol.trim_end_matches(')').ends_with("yl") && !alcohol.ends_with(')') || prefix.contains(' ') {
        return None;
    }
    let dash = if prefix.is_empty() || prefix.ends_with('-') { "" } else { "-" };
    let ester = fields.first().and_then(|f| f.strip_suffix(" ester")).filter(|e| acid && !e.contains(' '));
    let mut out = match ester {
        Some(e) => {
            let e = e.to_string();
            fields.remove(0);
            format!("{e} ({alcohol} {prefix}{dash}{cfg}{})uronate", body.strip_suffix("uronic acid")?)
        }
        None => format!("{alcohol} {prefix}{dash}{cfg}{body}"),
    };
    for f in fields {
        out.push_str(", ");
        out.push_str(f);
    }
    Some(out)
}

/// `… dimaleate`, `…, mono(2-hydroxybenzoate)`: 塩の語の倍数
fn multiple_salt(name: &str) -> Option<String> {
    let (head, w) = name.rsplit_once(' ')?;
    // (`ethyl …propionate difumarate` は fumarate のエステルと読まれる。`gallium dicitrate` は電荷が合わない)
    if !head.contains(digit) || head.ends_with("ate") || head.contains(" ester") {
        return None;
    }
    for a in ["maleate", "fumarate", "tartrate", "malate", "succinate", "citrate", "salicylate"] {
        for (m, n) in [("di", "bis"), ("tri", "tris")] {
            if w.strip_prefix(m) == Some(a) {
                return Some(format!("{head} {n}({a})"));
            }
        }
    }
    let inner = w.strip_prefix("mono(")?.strip_suffix(')')?;
    inner.ends_with("ate").then(|| format!("{head} {inner}"))
}

/// `2-phenazinyl thiol` = `2-phenazinyl mercaptan`
fn yl_thiol(name: &str) -> Option<String> {
    let n = name.len().checked_sub(6)?;
    let (head, w) = name.is_char_boundary(n).then(|| name.split_at(n))?;
    (w.eq_ignore_ascii_case(" thiol") && head.ends_with("yl") && !head.contains([' ', ';'])).then(|| format!("{head} mercaptan"))
}

/// `tetramethyldiphosphine` = diphosphane (P-P)。`… disulfide` は両方の P に
/// (`ethylenediphosphine` のような連結基の付いた名前は、そのまま読める)
fn diphosphine(name: &str) -> Option<String> {
    let lo = name.to_ascii_lowercase();
    let (w, r) = [("diphosphine", "diphosphane"), ("diarsine", "diarsane"), ("distibine", "distibane")].into_iter().find(|x| lo.contains(x.0))?;
    let i = lo.find(w)?;
    if lo.contains("ylene") || lo.contains("diyl") || lo.contains(';') {
        return None;
    }
    let rest = &name[i + w.len()..];
    let rest = match rest.trim_start().to_ascii_lowercase().as_str() {
        "disulfide" | "disulphide" | "1,2-disulfide" => " 1,2-disulfide",
        "dioxide" | "1,2-dioxide" => " 1,2-dioxide",
        "" => "",
        // CAS `Diphosphine, tetramethyl-`
        _ if i == 0 && rest.starts_with(", ") => rest,
        _ => return None,
    };
    Some(format!("{}{r}{rest}", &name[..i]))
}

/// ACD の `…-1,2-diazolin-5-one` = 2-pyrazolin, `1,3-diazolin` = 2-imidazolin。
/// 番号のない `5-oxo-2-phenyl(1,3-diazolinyl)` の結合点は N1
fn diazolin(name: &str) -> Option<String> {
    name.contains("-diazolin").then(|| name.replace("diazolinyl", "diazolin-1-yl").replace("1,2-diazolin", "2-pyrazolin").replace("1,3-diazolin", "2-imidazolin")).filter(|x| x != name)
}

/// ACD の `2-(4-oxo(3-hydroquinazolin-2-yl))phenol`: 接頭語の後で丸括弧に入れた環の基が、囲む基の終わりにあるもの
/// → `2-(4-oxo-3-hydroquinazolin-2-yl)phenol`。`1-methyl-2-oxo(3-hydroquinolyl)` の 3 は結合点
fn ring_in_round_brackets(name: &str) -> Option<String> {
    const BEFORE: &[&str] = &["oxo", "yl", "imino", "amino", "cyano", "nitro", "fluoro", "chloro", "bromo", "iodo", "oxy", "thio", "ylidene"];
    const OLD_YL: &[&str] = &["quinolyl", "isoquinolyl", "pyridyl", "quinolylidene", "pyridylidene", "isoquinolylidene"];
    let mut cuts: Vec<(usize, usize, String)> = Vec::new();
    for (i, _) in name.match_indices('(') {
        let ws = name[..i].rfind(['(', '[', '{', ' ']).map_or(0, |p| p + 1);
        // (`[2-(3-methylphenyl)(2-hydrobenzotriazol-5-yl)]amino`: 前の接頭語が括弧)
        let bracket = name[..i].ends_with([')', ']']) && open_of(name, i - 1).is_some_and(|o| name[..o].strip_suffix('-').is_some_and(|x| x.ends_with(digit)));
        if !bracket && (!name[ws..i].contains(digit) || !BEFORE.iter().any(|w| name[..i].ends_with(w))) {
            continue;
        }
        let Some(e) = close_of(name, i) else { continue };
        let inner = &name[i + 1..e];
        if !inner.starts_with(digit) || inner.contains(['(', ' ']) || !name[e + 1..].starts_with([')', ']', '}']) {
            continue;
        }
        if !["yl", "ylidene", "ylthio", "yloxy", "ylamino", "ylmethyl"].iter().any(|w| inner.ends_with(w)) {
            continue;
        }
        let inner = match inner.split_once("-hydro") {
            Some((l, r)) if l.len() <= 2 && OLD_YL.contains(&r) => format!("{l}-{r}"),
            _ => inner.to_string(),
        };
        cuts.push((i, e + 1, format!("-{inner}")));
    }
    if cuts.is_empty() {
        return None;
    }
    let mut out = name.to_string();
    for (a, b, x) in cuts.into_iter().rev() {
        out.replace_range(a..b, &x);
    }
    Some(out)
}

fn digit(c: char) -> bool {
    c.is_ascii_digit()
}

/// 開き括弧 `open` に対する閉じ括弧の位置
fn close_of(s: &str, open: usize) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s[open..].char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(open + i);
                }
            }
            _ => {}
        }
    }
    None
}

/// 閉じ括弧 `close` に対する開き括弧の位置
fn open_of(s: &str, close: usize) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in s[..=close].char_indices().rev() {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// 先頭の基 1 つ (`benzyl`, `(1,2-dichlorovinyl)`, `tert-butyl`) と `-` の後の残り
fn first_group(s: &str) -> Option<(&str, &str)> {
    if s.starts_with(['(', '[', '{']) {
        let e = close_of(s, 0)? + 1;
        return Some((&s[..e], s[e..].strip_prefix('-').unwrap_or(&s[e..])));
    }
    let skip = ["tert-", "sec-", "n-"].iter().find(|x| s.starts_with(**x)).map_or(0, |x| x.len());
    let e = skip + s[skip..].find('-')?;
    (e > skip && s[skip..e].chars().all(|c| c.is_ascii_alphabetic())).then_some((&s[..e], &s[e + 1..]))
}

/// 1 語の置き換え
fn small_words(name: &str) -> Option<String> {
    let mut t = name.to_string();
    for (a, b) in [
        ("-1-benzo[b]thio", "-benzo[b]thio"),
        ("-1-benzo[b]furan", "-benzo[b]furan"),
        ("ethinyl", "ethynyl"),
        ("Ethinyl", "Ethynyl"),
        ("propinyl", "propynyl"),
        ("butinyl", "butynyl"),
        ("amfetamine", "amphetamine"),
        (" dimesylate", " dimethanesulfonate"),
        (" ditosylate", " bis(4-methylbenzenesulfonate)"),
        ("trifluormethyl", "trifluoromethyl"),
        (")m-", ")-m-"),
        (")p-", ")-p-"),
        (")o-", ")-o-"),
        (")N-", ")-N-"),
        ("n,n-", "N,N-"),
        ("n,n'-", "N,N'-"),
    ] {
        if t.contains(a) {
            t = t.replace(a, b);
        }
    }
    // `1-(2-pyridyl)-2-(3-pyridyl)ethylene` = ethene
    if let Some(h) = t.strip_suffix("ethylene").filter(|h| h.ends_with([')', ']', '-', 'o', 'l']) && h.starts_with(digit)) {
        t = format!("{}ethene", h.strip_suffix('-').unwrap_or(h));
    }
    // ドイツ語の `but-2-in-1-ol`
    for (i, _) in t.clone().match_indices("-in-") {
        if t[..i].ends_with(digit) && t[i + 4..].starts_with(digit) && t.is_char_boundary(i + 3) {
            t.replace_range(i + 1..i + 3, "yn");
        }
    }
    if let Some(r) = t.strip_prefix("n-").filter(|r| r.starts_with(['(', '['])) {
        t = format!("N-{r}");
    }
    (t != name).then_some(t)
}

/// `(S)1-(3-…)`: 記述子の後のハイフンが抜けたもの
fn glued_descriptor(name: &str) -> Option<String> {
    let e = name.strip_prefix('(')?.find(')')? + 2;
    let d = &name[1..e - 1];
    let ok = !d.is_empty() && d.split(',').all(|x| x.ends_with(['R', 'S', 'E', 'Z']) && x[..x.len() - 1].chars().all(|c| c.is_ascii_alphanumeric()));
    (ok && name[e..].starts_with(|c: char| c.is_ascii_alphanumeric())).then(|| format!("{}-{}", &name[..e], &name[e..]))
}

/// `4,4,4-trifluoro-(E)-crotonic acid`: 途中の記述子をその括弧の中の先頭に
fn inner_descriptor(name: &str) -> Option<String> {
    for d in ["-(E)-", "-(Z)-", "-(R)-", "-(S)-"] {
        let mut it = name.match_indices(d);
        let Some((i, _)) = it.next() else { continue };
        if it.next().is_some() {
            continue;
        }
        // その深さの始まり
        let mut depth = 0i32;
        let mut start = 0;
        for (k, c) in name[..i].char_indices().rev() {
            match c {
                ')' | ']' | '}' => depth += 1,
                '(' | '[' | '{' => depth -= 1,
                _ => {}
            }
            if depth < 0 || depth == 0 && c == ' ' {
                start = k + 1;
                break;
            }
        }
        let head = &name[start..i];
        if head.starts_with('(') && head.contains(")-") && head[1..].starts_with(|c: char| "RSEZ123456789".contains(c)) && head.find(')').is_some_and(|e| head[1..e].ends_with(['R', 'S', 'E', 'Z'])) {
            continue;
        }
        // 直前が位置番号なら、それは記述子の後ろの基の番号 (`2-(R)-amino`)
        if head.rsplit('-').next().is_some_and(|x| x.is_empty() || x.chars().all(|c| c.is_ascii_digit() || c == ',')) {
            continue;
        }
        // 番号の付いた接頭語と母体の間だけ (`methyl-(S)-4-(…)butyrate`, `Boc-(R)-3-amino-…`, `meth-(E)-ylidene` は別物)
        let next = &name[i + 5..];
        if !head.starts_with(digit) || !next.starts_with(|c: char| c.is_ascii_lowercase()) || ["yl", "amino", "idene"].iter().any(|x| next.starts_with(x)) {
            continue;
        }
        return Some(format!("{}{}{head}{next}", &name[..start], &d[1..]));
    }
    None
}

/// `Cyclohepta(de)naphthalene`: 縮合の丸括弧
fn round_fusion(name: &str) -> Option<String> {
    let b = name.as_bytes();
    let mut t = name.to_string();
    for (i, _) in name.match_indices('(') {
        let Some(e) = name[i..].find(')').map(|k| i + k) else { continue };
        let x = &b[i + 1..e];
        let run = (1..=4).contains(&x.len()) && x.iter().all(u8::is_ascii_lowercase) && x.windows(2).all(|w| w[1] == w[0] + 1);
        if run && i > 3 && b[i - 4..i].iter().all(u8::is_ascii_alphabetic) && matches!(b[i - 1], b'o' | b'a') && b.get(e + 1).is_some_and(u8::is_ascii_lowercase) {
            t.replace_range(i..i + 1, "[");
            t.replace_range(e..e + 1, "]");
        }
    }
    (t != name).then_some(t)
}

/// `S-benzyl-3-mercaptopropionic acid` = `3-(benzylthio)propionic acid`
fn s_mercapto(name: &str) -> Option<String> {
    let (x, rest) = first_group(name.strip_prefix("S-")?)?;
    if name.matches("mercapto").count() != 1 {
        return None;
    }
    let x = x.strip_prefix(['(', '[']).and_then(|y| y.strip_suffix([')', ']'])).unwrap_or(x);
    Some(rest.replace("mercapto", &format!("[({x})thio]")))
}

/// `N,N-diethyl-2-aminonorbornane` = `2-(diethylamino)norbornane`
fn n_amino(name: &str) -> Option<String> {
    let (two, r) = match name.strip_prefix("N,N-") {
        Some(r) => (true, r),
        None => (false, name.strip_prefix("N-")?),
    };
    let (x, rest) = first_group(r)?;
    if rest.matches("amino").count() != 1 || rest.contains("N-") || two != (x.starts_with("di") || x.starts_with("bis")) {
        return None;
    }
    let i = rest.find("amino")?;
    if !rest[..i].ends_with('-') || !rest[..i - 1].ends_with(digit) {
        return None;
    }
    Some(format!("{}[{x}amino]{}", &rest[..i], &rest[i + 5..]))
}

/// `4-N-Boc-amino-` = `4-(Boc-amino)-`
fn n_protected_amino(name: &str) -> Option<String> {
    let mut t = name.to_string();
    for g in ["Boc", "BOC", "Cbz", "CBZ", "Fmoc", "FMOC", "Z"] {
        for w in ["-amino", "-Amino", "amino"] {
            let from = format!("-N-{g}{w}");
            if let Some(i) = t.find(&from).filter(|&i| t[..i].ends_with(digit)) {
                t.replace_range(i..i + from.len(), &format!("-({g}-amino)"));
            }
        }
    }
    (t != name).then_some(t)
}

/// `1-tert-butyl-2-methyl (2S,4R)-…-1,2-dicarboxylate`: 2 つのエステルの語の間がハイフン
fn hyphened_ester_words(name: &str) -> Option<String> {
    if !name.contains("dicarboxylate") {
        return None;
    }
    let (w, rest) = name.split_once(' ')?;
    let n = w.find('-').filter(|&i| w[..i].chars().all(digit))?;
    let (x, y) = first_group(&w[n + 1..])?;
    let m = y.find('-').filter(|&i| i > 0 && y[..i].chars().all(digit))?;
    (y[m + 1..].ends_with("yl") || y[m + 1..].ends_with("yl)")).then(|| format!("{}-{x} {y} {rest}", &w[..n]))
}

/// `Genistein-4'-glucoside` = `genistein 4'-glucoside`
fn hyphened_glycoside(name: &str) -> Option<String> {
    if !name.ends_with("oside") || name.contains(' ') {
        return None;
    }
    let n = name.bytes().take_while(u8::is_ascii_alphabetic).count();
    (n > 4 && name[n..].starts_with('-') && name[n + 1..].starts_with(digit)).then(|| format!("{} {}", &name[..n], &name[n + 1..]))
}

/// `9a-Hydroxyestra-1,3,5(10)-triene`, `5b-cholestane`: ステロイドの α/β を a/b で書いたもの
fn greek_steroid(name: &str) -> Option<String> {
    if !["estr", "androst", "pregn", "chol", "ergost", "stigmast", "lanost", "spirost", "furost", "olean", "ursan", "urs-", "lupan", "lup-", "kaur", "morphinan", "cycloart", "dammar", "eudesm", "hopan", "tropan", "yohimban", "card-20", "bufa-20"].iter().any(|x| name.to_ascii_lowercase().contains(x)) {
        return None;
    }
    // `5-alpha-Pregnane-20-beta,21-diol`, `11beta-OH-`
    let mut n = name.to_string();
    for g in ["-alpha", "-beta", "-Alpha", "-Beta"] {
        while let Some(i) = n.match_indices(g).map(|x| x.0).find(|&i| n[..i].ends_with(digit) && n[i + g.len()..].starts_with(['-', ',', ')'])) {
            n.replace_range(i..i + g.len(), &g[1..].to_ascii_lowercase());
        }
    }
    // `3ss,16ss-diol` (ß の崩れ)
    while let Some(i) = n.match_indices("ss").map(|x| x.0).find(|&i| n[..i].ends_with(digit) && n[i + 2..].starts_with(['-', ',', ')'])) {
        n.replace_range(i..i + 2, "beta");
    }
    let b = n.as_bytes();
    // GC-MS の表の大文字 `5A-Estran-3A,17B-diol, 17A-ethyl`
    let mut t = String::new();
    for (i, c) in n.char_indices() {
        let hit = matches!(c, 'a' | 'b' | 'A' | 'B') && i > 0 && b[i - 1].is_ascii_digit() && b.get(i + 1).is_some_and(|x| matches!(x, b'-' | b',' | b')'));
        // (`17a-aza-D-homo`, `24a-homo` はロカント)
        let ring = hit && ["-aza", "-homo", "-oxa", "-thia"].iter().any(|x| n[i + 1..].starts_with(x));
        match (hit && !ring, c) {
            (true, 'a' | 'A') => t.push_str("alpha"),
            (true, _) => t.push_str("beta"),
            _ => t.push(c),
        }
    }
    (t != name).then_some(t)
}

/// `2-O,2-O'-diethyl`: 同じ位置番号の 2 つ目のエステルの O に ' を付けたもの。母体に `2'` があるときは位置番号の '
/// (`3-O-ethyl 3-O'-methyl spiro[…]-3,3'-dicarboxylate`)
fn ester_oxygen_primes(name: &str) -> Option<String> {
    if !name.contains("-O'") || !name.contains("carboxylate") && !name.ends_with("oate") || name.contains("-O''") {
        return None;
    }
    let tail = &name[name.trim_end_matches(|c: char| c.is_ascii_lowercase()).len().saturating_sub(24)..].to_string();
    let locs = tail.trim_end_matches(|c: char| c.is_ascii_lowercase()).trim_end_matches('-');
    let locs = &locs[locs.rfind(|c: char| !c.is_ascii_digit() && !matches!(c, ',' | '\'' | 'a'..='c')).map_or(0, |i| i + 1)..];
    let locs: Vec<&str> = locs.split(',').collect();
    let mut out = String::new();
    let mut rest = name;
    while let Some(i) = rest.find("-O'") {
        let start = rest[..i].rfind(|c: char| !c.is_ascii_alphanumeric()).map_or(0, |k| k + 1);
        let n = &rest[start..i];
        if !n.starts_with(|c: char| c.is_ascii_digit()) {
            return None;
        }
        out.push_str(&rest[..i]);
        out.push_str(if locs.contains(&format!("{n}'").as_str()) { "'-O" } else { "-O" });
        rest = &rest[i + 3..];
    }
    out.push_str(rest);
    Some(out)
}

/// `imidazo[1,2-g]purine` (ChemAxon): 7,8 の結合を g と数えたもの。周辺の順に数える規則では f で、向きは逆
fn purine_g(name: &str) -> Option<String> {
    let e = name.find("-g]purin").or_else(|| name.find("-G]purin"))?;
    let o = name[..e].rfind('[')?;
    let (a, b) = name[o + 1..e].split_once(',')?;
    Some(format!("{}[{b},{a}-f]{}", &name[..o], &name[e + 3..]))
}

/// `pyrazolo[5,1-f]purine` (Lexichem): 6,1 の結合を f と数えたもの。規則では i
fn purine_f(name: &str) -> Option<String> {
    name.contains("-f]purin").then(|| name.replace("-f]purin", "-i]purin"))
}

/// `1-O,2-O-diethyl 4-O,5-O-dimethyl …`: 位置番号の組が 2 つ以上あるエステルの語は `O1,O2-diethyl O4,O5-dimethyl`
fn paired_ester_words(name: &str) -> Option<String> {
    let mut multi = 0;
    let words: Vec<String> = name
        .split(' ')
        .map(|w| {
            let mut locs = Vec::new();
            let mut r = w;
            while let Some((n, x)) = r.split_once("-O").filter(|(n, _)| n.starts_with(|c: char| c.is_ascii_digit()) && n.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'\'')) {
                locs.push(format!("O{n}"));
                match x.strip_prefix(',') {
                    Some(y) => r = y,
                    None => {
                        let Some(y) = x.strip_prefix('-') else { break };
                        multi += usize::from(locs.len() > 1);
                        return format!("{}-{y}", locs.join(","));
                    }
                }
            }
            w.to_string()
        })
        .collect();
    (multi > 1).then(|| words.join(" "))
}

/// `bicyclo(3,2,0)`, `tricyclo[5,2,1,0 2,6]`, `tricyclo[3,3,1,13,7]`: 橋の数をコンマで区切ったもの
fn von_baeyer_commas(name: &str) -> Option<String> {
    let lower = name.to_ascii_lowercase();
    let mut out = String::new();
    let mut done = 0;
    let mut any = false;
    for (i, _) in lower.match_indices("cyclo") {
        let at = i + 5;
        let Some(open) = name[at..].chars().next().filter(|c| matches!(c, '[' | '(')) else { continue };
        let close = if open == '[' { ']' } else { ')' };
        let Some(e) = name[at..].find(close).map(|k| at + k) else { continue };
        let body = &name[at + 1..e];
        if !body.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | ' ')) {
            continue;
        }
        let words: Vec<&str> = body.split([',', ' ']).filter(|w| !w.is_empty()).collect();
        if words.len() < 3 || words[..3].iter().any(|w| w.parse::<u32>().is_err()) {
            continue;
        }
        let mut v = words[..3].join(".");
        // 副橋: `0 2,6` は 3 語、`13,7` / `02,6` は 2 語
        let mut k = 3;
        while k < words.len() {
            let (n, a, b) = if words[k].len() == 1 && k + 2 < words.len() && words[k..].len() % 3 == 0 {
                k += 3;
                (words[k - 3], words[k - 2], words[k - 1])
            } else if words[k].len() >= 2 && k + 1 < words.len() {
                k += 2;
                (&words[k - 2][..1], &words[k - 2][1..], words[k - 1])
            } else {
                return None;
            };
            v.push_str(&format!(".{n}({a},{b})"));
        }
        out.push_str(&name[done..at]);
        out.push_str(&format!("[{v}]"));
        done = e + 1;
        any = true;
        // `bicyclo(3,2,0)-hept-2-ene`
        if name[done..].starts_with('-') && name[done + 1..].starts_with(|c: char| c.is_ascii_lowercase()) {
            done += 1;
        }
    }
    out.push_str(&name[done..]);
    any.then_some(out)
}

/// CAS の倒置名のコンマの後の空白が抜けたもの `Benzene,1,4-bis[…]-2,5-dimethoxy-,(S)-`
fn cas_comma_space(name: &str) -> Option<String> {
    let b = name.as_bytes();
    let mut depth = 0i32;
    let mut out = String::new();
    let mut hits = 0;
    let inverted = name.ends_with('-') || name.contains("-,") || name.contains("-, ");
    for (i, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        out.push(c);
        if c != ',' || depth != 0 || i < 4 || b.get(i + 1).is_none_or(|n| *n == b' ') {
            continue;
        }
        let word = b[i - 3..i].iter().all(|x| x.is_ascii_lowercase());
        if (hits == 0 && word || hits > 0 && b[i - 1] == b'-') && inverted {
            out.push(' ');
            hits += 1;
        }
    }
    (hits > 0).then_some(out)
}

/// `Rel-diethyl (2R,3S)-2,3-dihydroxysuccinate`: 頭の rel- を記述子の前に
fn leading_rel(name: &str) -> Option<String> {
    let rest = name.strip_prefix("rel-").or_else(|| name.strip_prefix("Rel-")).filter(|r| !r.starts_with('('))?;
    let i = rest.match_indices('(').map(|x| x.0).find(|&i| {
        let d = rest[i + 1..].split(')').next().unwrap_or("");
        !d.is_empty() && d.split(',').all(|x| x.len() > 1 && x.ends_with(['R', 'S', 'r', 's']) && x.starts_with(|c: char| c.is_ascii_digit()))
    })?;
    Some(format!("{}rel-{}", &rest[..i], &rest[i..]))
}

/// ヘテロ原子で置き換えたステロイド `3-oxo-4-aza-5alpha-androst-1-ene-17beta-carboxamide`: 炭素のままの名前を読み、
/// その番号の C を N / O / S にする
pub(crate) fn hetero_steroid(name: &str) -> Option<crate::ParseResult> {
    let low = name.to_ascii_lowercase();
    let stem = ["estra", "androst", "pregn", "cholest", "cholan", "ergost", "stigmast", "spirost", "gona"].iter().filter_map(|x| low.find(x)).min()?;
    let mut t = name.to_string();
    let mut hits: Vec<(String, &str)> = Vec::new();
    for (w, el) in [("aza", "N"), ("oxa", "O"), ("thia", "S")] {
        while let Some(i) = t.to_ascii_lowercase()[..stem.min(t.len())].rfind(&format!("-{w}")) {
            let start = t[..i].rfind(|c: char| !digit(c)).map_or(0, |k| k + 1);
            if start == i || start > 0 && !t[..start].ends_with(['-', ' ']) {
                return None;
            }
            hits.push((t[start..i].to_string(), el));
            let rest = t[i + 1 + w.len()..].trim_start_matches('-').to_string();
            let head = &t[..start];
            // 後ろが番号なら `-` を残す
            t = if rest.starts_with(digit) { format!("{head}{rest}") } else { format!("{}{rest}", head.strip_suffix('-').unwrap_or(head)) };
        }
    }
    if hits.is_empty() {
        return None;
    }
    let mut r = crate::parse(&t).ok()?;
    if r.structure.components.is_empty() {
        return None;
    }
    let c = &mut r.structure.components[0];
    for (l, el) in hits {
        let at = c.atom_by_locant(&l)?;
        let need = match el {
            "N" => 1,
            _ => 2,
        };
        if c.atoms[at].element != "C" || c.atoms[at].hydrogens < need || c.atoms[at].charge != 0 {
            return None;
        }
        c.atoms[at].element = el.to_string();
        c.atoms[at].hydrogens -= need;
        c.stereo.retain(|d| !matches!(d, crate::structure::StereoDescriptor::Spatial { atom, .. } | crate::structure::StereoDescriptor::Tetrahedral { atom, .. } if *atom == at));
    }
    Some(r)
}

/// CAS の見出しで接頭語の後ろのハイフンが落ちたもの: `Benzoic acid, 2-chloro, dodecyl ester`。
fn cas_bare_prefix(n: &str) -> Option<String> {
    let lo = n.to_ascii_lowercase();
    let k = lo.find("acid, ")? + 6;
    if !lo.ends_with(" ester") || lo[..k].matches(' ').count() > 2 {
        return None;
    }
    let p = lo[k..].split(", ").next()?;
    let e = k + p.len();
    if e == lo.len() || p.contains(' ') || !p.starts_with(|c: char| c.is_ascii_digit()) || !["yl", "oxy", "o", "amino", ")"].iter().any(|w| p.ends_with(w)) {
        return None;
    }
    Some(format!("{}-{}", &n[..e], &n[e..]))
}

/// ハイフンの代わりの空白: `1-Cyclohexyl-5 phenyltetrazole`, `1 h-xanthene-1,8(2 h)-dione`。
fn spaced_locant(n: &str) -> Option<String> {
    let b = n.as_bytes();
    let mut out = String::with_capacity(n.len());
    let mut hit = false;
    for (i, c) in n.char_indices() {
        if c == ' ' && i > 0 && b[i - 1].is_ascii_digit() && i + 2 < b.len() {
            let start = b[..i].iter().rposition(|x| !x.is_ascii_digit() && *x != b',').map_or(0, |k| k + 1);
            // (`Impurity 5 phenyl…` のような語の中の数は直さない)
            let locant = start == 0 || matches!(b[start - 1], b'-' | b'(' | b'[');
            if locant && matches!(b[i + 1], b'h' | b'H') && matches!(b[i + 2], b'-' | b')') {
                hit = true;
                continue;
            }
            if locant && b[i + 1].is_ascii_lowercase() && b[i + 2].is_ascii_lowercase() {
                hit = true;
                out.push('-');
                continue;
            }
        }
        out.push(c);
    }
    hit.then_some(out)
}

/// 小文字の立体の並び: `(1r,3r,7e,17beta)-…` → `(1R,3R,7E,17beta)-…`。E/Z を含むものだけ。
fn lower_ez_block(n: &str) -> Option<String> {
    let mut out = n.to_string();
    let mut from = 0;
    while let Some(o) = n[from..].find('(').map(|k| k + from) {
        let c = o + n[o..].find(')')?;
        from = o + 1;
        let (mut text, mut ez, mut up) = (Vec::new(), false, false);
        for x in n[o + 1..c].split(',') {
            let d = x.trim_start_matches(|c: char| c.is_ascii_digit());
            let w = d.trim_start_matches(['a', 'b', 'c', '\'']);
            if d.len() == x.len() {
                text.clear();
                break;
            }
            up |= w.starts_with(|c: char| c.is_ascii_uppercase());
            ez |= matches!(w, "e" | "z");
            text.push(match w {
                "r" | "s" | "e" | "z" => format!("{}{}", &x[..x.len() - 1], w.to_ascii_uppercase()),
                _ if matches!(d, "alpha" | "beta") => x.to_string(),
                _ => {
                    text.clear();
                    break;
                }
            });
        }
        if ez && !up && !text.is_empty() {
            out.replace_range(o + 1..c, &text.join(","));
        }
    }
    (out != n).then_some(out)
}

/// 登録番号と分子式の前置き: `NCGC00385575-01_C25H34O6_(1S,…)-…`。
fn registry_prefix(n: &str) -> Option<String> {
    let r = n.strip_prefix("NCGC")?;
    let (id, r) = r.split_once('_')?;
    let (formula, r) = r.split_once('_')?;
    let ok = id.bytes().all(|c| c.is_ascii_digit() || c == b'-') && formula.starts_with('C') && formula.bytes().all(|c| c.is_ascii_alphanumeric());
    (ok && !r.is_empty()).then(|| r.to_string())
}

/// 角括弧・丸括弧の外の `, ` で分ける。
fn heading_fields(n: &str) -> Vec<&str> {
    let b = n.as_bytes();
    let (mut depth, mut from, mut out) = (0i32, 0, Vec::new());
    for (i, c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && b.get(i + 1) == Some(&b' ') => {
                out.push(&n[from..i]);
                from = i + 2;
            }
            _ => {}
        }
    }
    out.push(&n[from..]);
    out
}

/// 接頭語の並び `3,5-dichloro-` を母体の前に付ける。
fn join_prefix(body: &str, parent: &str) -> String {
    let p = parent.as_bytes();
    let b = body.trim_end_matches('-');
    if p[0].is_ascii_alphabetic() {
        // (母体の頭の大文字は文の頭のもの。`D-` のような 1 字の立体は残す)
        let low = if p.get(1).is_some_and(u8::is_ascii_lowercase) { parent[..1].to_ascii_lowercase() + &parent[1..] } else { format!("-{parent}") };
        format!("{b}{low}")
    } else {
        format!("{b}-{parent}")
    }
}

/// 倒置した酸のアミド・ヒドラジド: `1H-Indole-3-carboxylic acid, 1-methyl-, (aryl)amide`。
fn cas_acid_amide(n: &str) -> Option<String> {
    let f = heading_fields(n);
    let [acid, body, tail] = f[..] else { return None };
    let lo = tail.to_ascii_lowercase();
    if !acid.ends_with("ic acid") || acid.matches(' ').count() != 1 || !body.ends_with('-') || body.contains(' ') || n.contains(';') {
        return None;
    }
    let ok = ["amide", "hydrazide", "anilide"].iter().any(|e| lo.ends_with(e)) && !tail.contains(' ');
    ok.then(|| format!("{} {tail}", join_prefix(body, acid)))
}

/// 倒置した糖: `Xylofuranose, 1,2:3,5-di-O-isopropylidene-, alpha-D-`。
fn cas_sugar(n: &str) -> Option<String> {
    let f = heading_fields(n);
    let sugar = f[0];
    let lo = sugar.to_ascii_lowercase();
    if f.len() < 2 || f.len() > 3 || !(lo.ends_with("furanose") || lo.ends_with("pyranose") || lo.ends_with("furanoside") || lo.ends_with("pyranoside")) || n.contains(';') {
        return None;
    }
    let body = f[1].strip_suffix('-')?;
    let (agl, sugar) = sugar.rsplit_once(' ').map_or(("", sugar), |(a, s)| (a, s));
    let conf = match f.get(2) {
        Some(c) => {
            let c = c.strip_suffix('-')?;
            if !matches!(c.to_ascii_lowercase().as_str(), "d" | "l" | "alpha-d" | "beta-d" | "alpha-l" | "beta-l" | "alpha" | "beta") {
                return None;
            }
            format!("{c}-")
        }
        None => String::new(),
    };
    let base = if conf.is_empty() { sugar.to_string() } else { sugar.to_ascii_lowercase() };
    let gap = if agl.is_empty() { "" } else { " " };
    Some(format!("{agl}{gap}{body}-{conf}{base}"))
}

/// `(t-butyl-NNO-azoxy)` = R-N=N(O)-、`R-ONN-azoxy` = R-N(O)=N- (P-68.3.1.3)。
fn azoxy_nno(n: &str) -> Option<String> {
    let lo = n.to_ascii_lowercase();
    let mut out = n.to_string();
    let mut hit = false;
    for (i, w) in lo.match_indices("-azoxy").collect::<Vec<_>>().into_iter().rev() {
        let end = i + w.len();
        let Some(h) = lo[..i].strip_suffix("nno").or_else(|| lo[..i].strip_suffix("onn")) else { continue };
        let first = lo[h.len()..i].starts_with('o');
        // 基の頭: 囲む括弧、なければ語の頭
        let b = lo.as_bytes();
        let (mut d, mut st) = (0i32, 0);
        for j in (0..h.len()).rev() {
            match b[j] {
                b')' | b']' | b'}' => d += 1,
                b'(' | b'[' | b'{' if d == 0 => {
                    st = j + 1;
                    break;
                }
                b'(' | b'[' | b'{' => d -= 1,
                b' ' if d == 0 => {
                    st = j + 1;
                    break;
                }
                _ => {}
            }
        }
        let mut g = out[st..h.len()].trim_end_matches('-').to_string();
        let mut lead = String::new();
        // `1-(Z)-methyl-NNO-`, `4-[(Z)-…`: 幾何異性は 2 つの N の間
        for s in ["(Z)-", "(E)-"] {
            if let Some(r) = g.strip_prefix(s) {
                g = r.to_string();
                lead = s.to_string();
            }
        }
        if g.is_empty() {
            continue;
        }
        let new = if first { format!("{lead}2-({g})-2-oxidodiazen-2-ium-1-yl") } else { format!("{lead}2-({g})-1-oxidodiazen-1-ium-1-yl") };
        // (接頭語としてそのまま母体が続くときは括弧に入れる)
        let closed = b.get(end).is_some_and(|c| matches!(c, b')' | b']' | b'}'));
        out.replace_range(st..end, &if closed { new } else { format!("({new})") });
        hit = true;
    }
    hit.then_some(out)
}

/// 丸括弧の縮合位置 `benz(de)isoquinoline`, `dibenz(b,f)azepine`, `benzo(1,2-b:4,5-b')dithiophene`。
fn round_benz(n: &str) -> Option<String> {
    let lo = n.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut out = n.to_string();
    for (i, _) in lo.match_indices('(') {
        if !(lo[..i].ends_with("benz") || lo[..i].ends_with("benzo") || lo[..i].ends_with("naphth")) {
            continue;
        }
        let Some(e) = close_of(n, i) else { continue };
        let inner = &lo[i + 1..e];
        let ok = !inner.is_empty() && inner.split(',').all(|x| (1..=3).contains(&x.len()) && x.bytes().all(|c| c.is_ascii_lowercase()));
        if ok && b.get(e + 1).is_some_and(u8::is_ascii_lowercase) {
            out.replace_range(i..i + 1, "[");
            out.replace_range(e..e + 1, "]");
            out.replace_range(i + 1..e, inner);
        }
    }
    (out != n).then_some(out)
}

/// CAS の `alpha-2-propen-1-ylbenzenemethanol`, `alpha-1H-tetrazol-5-yl-`, `.alpha.-hydroxy-alpha-2-thienyl-`:
/// ギリシャ文字のロカントの後に、括弧のない番号つきの基 → `alpha-(2-propen-1-yl)benzenemethanol`
fn greek_numbered_group(name: &str) -> Option<String> {
    let lo = name.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut out = String::new();
    let mut last = 0;
    for w in ["alpha-", "beta-", "gamma-"] {
        if !lo.contains(w) {
            continue;
        }
        let mut from = 0;
        while let Some(k) = lo[from..].find(w).map(|k| k + from) {
            from = k + w.len();
            let s = from;
            if k < last || !b.get(s).is_some_and(u8::is_ascii_digit) || k > 0 && !matches!(b[k - 1], b'-' | b'(' | b'[' | b' ' | b',') {
                continue;
            }
            // 基の終わり: 最初の `yl` (`methyl` などの置換基は後に続く環の接頭語なので越える)
            let mut e = s;
            let end = loop {
                let Some(y) = lo[e..].find("yl").map(|y| y + e) else { break None };
                let g = &lo[s..y + 2];
                if g.contains([' ', '(', ')', ';']) {
                    break None;
                }
                let simple = ["methyl", "ethyl", "propyl", "butyl", "phenyl"].iter().any(|x| g.ends_with(x));
                if simple && b.get(y + 2) == Some(&b'-') && b.get(y + 3).is_some_and(u8::is_ascii_digit) {
                    e = y + 2;
                    continue;
                }
                break Some(y + 2);
            };
            let Some(e) = end else { continue };
            let r = &lo[e..];
            if ["idene", "oxy", "amino", "thio", "ene", "sulf", "carb", "ium", "ate", "ox", "ic", "am"].iter().any(|x| r.starts_with(x)) {
                continue;
            }
            out.push_str(&name[last..s]);
            out.push('(');
            out.push_str(&name[s..e]);
            out.push(')');
            // `-2-pyridinyl-3-pyridinemethanol`, `-2-thienyl-`: 後ろのハイフンは数字の前と名前の終わりだけ残す
            last = e;
            if r.starts_with('-') && r[1..].starts_with(|c: char| c.is_ascii_lowercase()) {
                last += 1;
            }
            from = e;
        }
    }
    if last == 0 {
        return None;
    }
    out.push_str(&name[last..]);
    Some(out)
}
