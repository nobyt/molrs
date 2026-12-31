//! 読めなかった名前の書き方を直して読み直す (`2-O,2-O'-diethyl … -2,2-dicarboxylate`, `Benzene,1,4-bis[…]-`,
//! `tricyclo[5,2,1,0 2,6]decane`, `Rel-diethyl (2R,3S)-…`)。どの規則も書き手の決まった癖だけを直す。

/// 直した名前。直すところがなければ `None`
pub(crate) fn repaired(name: &str) -> Option<String> {
    let mut t = name.to_string();
    for f in [ester_oxygen_primes, paired_ester_words, von_baeyer_commas, cas_comma_space, leading_rel] {
        if let Some(x) = f(&t) {
            t = x;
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
