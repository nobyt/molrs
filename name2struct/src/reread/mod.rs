//! そのままでは読めない名前の読み直し: 書き方を直した名前をもう一度 [`parse`] に渡す。

pub(crate) mod ester;

use crate::{DialectSet, ParseResult, Structure, build, dehyphen, dialect, mononuclear, parse, parse_single, structure};

/// exo/endo/syn/anti の記述子を外した名前: `(3-exo,8-syn)-`, `exo-`, `3-endo-`
pub(crate) fn strip_exo_endo(name: &str) -> Option<String> {
    const WORDS: &[&str] = &["exo", "endo", "syn", "anti"];
    let lc = name.to_ascii_lowercase();
    let b = lc.as_bytes();
    let is_word = |s: &str| WORDS.contains(&s);
    // `3-exo`, `exo`, `8-syn`
    let is_item = |s: &str| {
        let s = s.trim();
        let w = s.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c == '-');
        is_word(w) && (w.len() == s.len() || s[..s.len() - w.len()].ends_with('-'))
    };
    let mut out = String::new();
    let mut i = 0;
    let mut hit = false;
    while i < name.len() {
        let lead = i == 0 || matches!(b[i - 1], b'(' | b'[' | b' ' | b'-' | b',');
        // 括弧の記述子 `(3-endo)-`, `(3-exo,8-syn)-`
        if b[i] == b'(' {
            if let Some(e) = lc[i..].find(")-") {
                let inner = &lc[i + 1..i + e];
                if !inner.is_empty() && inner.split(',').all(is_item) {
                    hit = true;
                    i += e + 2;
                    continue;
                }
            }
        }
        if lead {
            // `exo-`, `endo-` (語の先頭) と `3-exo-` の exo- の部分
            if let Some(w) = WORDS.iter().find(|w| lc[i..].starts_with(&format!("{w}-")) && lc[i + w.len() + 1..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '(' || c == '[')) {
                hit = true;
                i += w.len() + 1;
                continue;
            }
        }
        let c = name[i..].chars().next()?;
        out.push(c);
        i += c.len_utf8();
    }
    hit.then_some(out)
}

/// 名前の後ろの化合物番号 ` (10b)`, ` (IIIg)`, ` (38)` を外した残り
pub(crate) fn compound_label_strip(name: &str) -> Option<&str> {
    let body = name.strip_suffix(')')?;
    let open = body.rfind(" (")?;
    let label = &body[open + 2..];
    let core = name[..open].trim_end();
    if core.is_empty() || label.is_empty() || label.len() > 6 {
        return None;
    }
    // 数字 (+ 小文字/プライム) か、ローマ数字 + 小文字
    let digits = label.bytes().take_while(|c| c.is_ascii_digit()).count();
    let rest = &label[digits..];
    let num = digits > 0 && digits <= 3 && rest.bytes().all(|c| c.is_ascii_lowercase() || c == b'\'');
    let roman_len = label.bytes().take_while(|c| matches!(c, b'I' | b'V' | b'X')).count();
    let roman = roman_len > 0 && roman_len < label.len() && label[roman_len..].bytes().all(|c| c.is_ascii_lowercase()) && label.len() - roman_len <= 2;
    (num || roman).then_some(core)
}

/// 解決できなかった R/S があるか。
pub(crate) fn unresolved_rs(r: &ParseResult) -> bool {
    r.structure.components.iter().any(|c| c.stereo.iter().any(|d| matches!(d, structure::StereoDescriptor::Unresolved { text, .. } if text == "R" || text == "S")))
}

/// CAS の `1-Propanaminium, N,N,N-trimethyl-3-sulfo-, inner salt`, `..., hydroxide, inner salt`,
/// `3,5,9-Trioxa-4-phosphapentacosan-1-aminium, ..., inner salt, 4-oxide`: 双性イオン。
/// `inner salt` を除いて読み、陽電荷 1 つごとに酸の OH (C/S/P の =O の隣) の H を 1 つ外す。
pub(crate) fn parse_inner_salt(name: &str) -> Option<ParseResult> {
    use structure::BondOrder;
    let lo = name.to_ascii_lowercase();
    let k = lo.find("inner salt")?;
    let mut st = k;
    // 前の `, hydroxide,` / `, ` も外す
    let pre = lo[..k].trim_end_matches([' ', ',']);
    st = st.min(pre.len());
    let pre2 = pre.strip_suffix("hydroxide").map(|p| p.trim_end_matches([' ', ','])).unwrap_or(pre);
    st = st.min(pre2.len());
    let rest = &name[k + "inner salt".len()..];
    let cand = format!("{}{}", &name[..st], rest);
    let mut r = parse(&cand).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    let c = &mut r.structure.components[0];
    let mut need = c.charge();
    if need <= 0 {
        return None;
    }
    let nb = |c: &structure::Component, i: usize| -> Vec<(usize, BondOrder)> {
        c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
    };
    // 強い酸から: S, P, C の順
    for center_el in ["S", "P", "C"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != "O" || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != center_el {
                continue;
            }
            if !nb(c, n[0].0).iter().any(|&(o, ord)| ord == BondOrder::Double && c.atoms[o].element == "O") {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    // メソイオン (`1,2,3-Oxadiazolium, 3-...-5-hydroxy-, inner salt`, `4-mercapto-...triazolium`):
    // 次は環 (または二重結合の炭素) の OH、SH
    for el in ["O", "S"] {
        for i in 0..c.atoms.len() {
            if need == 0 {
                break;
            }
            let at = &c.atoms[i];
            if at.element != el || at.hydrogens != 1 || at.charge != 0 {
                continue;
            }
            let n = nb(c, i);
            if n.len() != 1 || c.atoms[n[0].0].element != "C" {
                continue;
            }
            if el == "O" && !nb(c, n[0].0).iter().any(|&(_, ord)| ord == BondOrder::Double) {
                continue;
            }
            c.atoms[i].hydrogens = 0;
            c.atoms[i].charge = -1;
            need -= 1;
        }
    }
    if need != 0 {
        return None;
    }
    r.name = name.to_string();
    r.warnings.push("inner salt: removed an acidic H for each positive charge".into());
    Some(r)
}

/// PubChem のハイフンの抜けた登録名 (`3(4Bromophenyl)1methylurea`): 区切りを戻した候補で読み直す。
pub(crate) fn parse_dehyphenated(name: &str) -> Option<ParseResult> {
    thread_local! {
        static IN_DEHYPHEN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
    // 候補をさらに戻すことはしない (区切りの増えない候補で無限に再帰しない)
    if IN_DEHYPHEN.with(|c| c.replace(true)) {
        return None;
    }
    // panic しても印を戻す
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            IN_DEHYPHEN.with(|c| c.set(false));
        }
    }
    let _reset = Reset;
    dehyphen::candidates(name).into_iter().filter(|c| c != name).find_map(|c| {
        let mut r = parse(&c).ok()?;
        r.name = name.to_string();
        r.warnings.push(format!("read with hyphens restored as `{c}`"));
        Some(r)
    })
}

/// 1 原子だけの化学種 (`dihydridoplatinum`, `(14O)oxygen`)。`whole` なら名前全体、そうでなければ
/// `;` で区切った成分のうち 1 原子のものを別に読み、残りをふつうに読んで合わせる。
pub(crate) fn parse_mononuclear(name: &str, whole: bool) -> Option<ParseResult> {
    // 質量数も電荷もない元素名 (`oxygen`, `iron`) は、これまでどおりの読み方が先
    let read = |t: &str| mononuclear::read(t, !whole);
    let parts: Vec<&str> = name.split(';').collect();
    if whole && parts.len() > 1 {
        return None;
    }
    let (rest, atoms): (Vec<&str>, Vec<structure::Atom>) = parts.iter().fold(Default::default(), |mut acc: (Vec<&str>, Vec<_>), t| {
        match read(t) {
            Some(a) => acc.1.push(a),
            None => acc.0.push(t),
        }
        acc
    });
    if atoms.is_empty() {
        return None;
    }
    let mut r = if rest.is_empty() {
        ParseResult {
            name: String::new(),
            normalized: name.trim().to_string(),
            ast: Default::default(),
            structure: Default::default(),
            features: vec![],
            dialects: DialectSet::ALL,
            warnings: vec![],
        }
    } else {
        parse_single(&rest.join(";")).ok()?
    };
    r.name = name.to_string();
    // ふつうに読んでも同じ原子なら、方言の情報 (`phosphane`) があるそちらを使う
    if let (true, [a]) = (whole, &atoms[..]) {
        let same = |s: &Structure| matches!(&s.components[..], [c] if c.count == 1 && matches!(&c.atoms[..],
            [b] if (&b.element, b.isotope, b.charge, b.hydrogens) == (&a.element, a.isotope, a.charge, a.hydrogens)));
        if let Some(p) = parse_single(name).ok().filter(|p| same(&p.structure)) {
            return Some(p);
        }
    }
    for a in atoms {
        r.structure.components.push(structure::Component { atoms: vec![a], count: 1, ..Default::default() });
    }
    Some(r)
}

/// 置換基の名前だけの成分 (`(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl`, `...; boron`) をラジカルとして読む。
pub(crate) fn parse_radical(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    if !lc.split(';').any(|p| ["yl", "ylidene", "ylidyne", "boron", "carbon", "phosphorus", "arsenic"].iter().any(|e| p.trim_end_matches([' ', ')', ']', '}']).ends_with(e))) {
        return None;
    }
    build::RADICALS.with(|c| c.set(true));
    let r = parse_single(name);
    build::RADICALS.with(|c| c.set(false));
    r.ok()
}

/// `4,4'-Azobisbenzoic acid`, `4,4'-methylenebisphenol`, `N,N'-ethylenebisbenzenesulfonamide` (括弧のない乗法名):
/// bis/tris の後の母体を括弧に入れて読む (`4,4'-azobis(benzoic acid)`)
pub(crate) fn parse_unbracketed_mult(name: &str) -> Option<ParseResult> {
    let lc = name.to_ascii_lowercase();
    // `Tetraethyl carbonylbisphosphonate`, `methylenebisphosphonic acid`: 最後の語 (陰イオン・酸) の bis の後を括る
    {
        let (w0, acid) = match lc.strip_suffix(" acid") {
            Some(h) => (h.rfind(' ').map_or(0, |k| k + 1), true),
            None => (lc.rfind(' ').map_or(0, |k| k + 1), false),
        };
        let w = &lc[w0..];
        if (acid || w.ends_with("ate")) && !w.contains('(') {
            for m in ["tris", "bis"] {
                if let Some(k) = w.find(m) {
                    let pre = &w[..k];
                    if k > 2 && (pre.ends_with("yl") || pre.ends_with("ylene") || pre.ends_with("ylidene") || pre.ends_with("oxy") || pre.ends_with("imino")) {
                        let st = w0 + k + m.len();
                        let cand = format!("{}({})", &name[..st], &name[st..]);
                        if let Ok(mut r) = parse_single(&cand) {
                            r.name = name.to_string();
                            r.warnings.push("read an unbracketed multiplied parent".into());
                            return Some(r);
                        }
                    }
                }
            }
        }
    }
    let first_end = lc.find(' ').unwrap_or(lc.len());
    let dash = lc.find('-')?;
    if !lc[..dash].contains('\'') || dash >= first_end {
        return None;
    }
    for m in ["tris", "bis"] {
        let mut from = dash + 1;
        while let Some(k) = lc[from..first_end].find(m).map(|x| x + from) {
            from = k + 1;
            let st = k + m.len();
            if st >= first_end || !lc.as_bytes()[st].is_ascii_lowercase() || !lc.as_bytes()[k - 1].is_ascii_alphabetic() {
                continue;
            }
            let rest = &name[first_end..];
            let (inner_end, tail) = match rest.strip_prefix(" acid").or_else(|| rest.strip_prefix(" Acid")) {
                Some(t) => (first_end + 5, t),
                None => (first_end, rest),
            };
            let cand = format!("{}({}){}", &name[..st], &name[st..inner_end], tail);
            if let Ok(mut r) = parse_single(&cand) {
                r.name = name.to_string();
                r.warnings.push("read an unbracketed multiplied parent".into());
                return Some(r);
            }
        }
    }
    None
}

/// `Cyclohexylmethyl-(4-(4-thiazolylmethoxy)phenyl) ketone`: 官能種類名の前の 2 つの基がハイフンで
/// つながったもの。`yl-` の所で語を分けて読めればそれ (分け目は 1 つ)。
pub(crate) fn parse_split_class(name: &str) -> Option<ParseResult> {
    const CLASS: &[&str] = &[" ketone", " ether", " sulfide", " sulfone", " sulfoxide"];
    let lc = name.to_ascii_lowercase();
    let cw = CLASS.iter().find(|c| lc.ends_with(*c))?;
    let head = &name[..name.len() - cw.len()];
    if head.contains(' ') || head.contains(';') || head.contains(',') && head.contains(", ") {
        return None;
    }
    let b = head.as_bytes();
    let mut depth = 0i32;
    for i in 0..b.len() {
        // `4-Butylphenyl(difluoromethyl) ether`, `Trifluoromethyl(4-phenoxybutyl) ketone`: 末尾までの括弧の基は 2 つ目の基
        if depth == 0 && matches!(b[i], b'(' | b'[') && i >= 2 && &lc[i - 2..i] == "yl" && closes_at_end(b, i) {
            let inner = &head[i + 1..head.len() - 1];
            let split = format!("{} {}{}", &head[..i], inner, cw);
            if let Ok(mut r) = parse_single(&split) {
                r.name = name.to_string();
                r.warnings.push("read a bracketed second group as a separate word".into());
                return Some(r);
            }
        }
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i >= 2 && &lc[i - 2..i] == "yl" && i + 1 < b.len() && !lc[i + 1..].starts_with("yl") => {
                // 後ろが基の名前で始まる (`2-...`, `p-...`, 英字) ときだけ。`-1-yl` のような位置番号の続きは除く
                // PubChem は `Cyclopentyl-2,5-dimethylphenyl ketone` を 1 つの基 (対称のケトン) と読むので、
                // 分けるのは後ろが括弧の基 (`Cyclohexylmethyl-(4-...phenyl) ketone`) のときだけ
                if b[i + 1] != b'(' {
                    continue;
                }
                let split = format!("{} {}{}", &head[..i], &head[i + 1..], cw);
                if let Ok(mut r) = parse_single(&split) {
                    r.name = name.to_string();
                    r.warnings.push("read with a hyphen as a word break".into());
                    return Some(r);
                }
            }
            _ => {}
        }
    }
    None
}

/// `b[open]` の括弧が文字列の最後で閉じる。
fn closes_at_end(b: &[u8], open: usize) -> bool {
    let mut depth = 0i32;
    for (k, &c) in b.iter().enumerate().skip(open) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return k == b.len() - 1;
                }
            }
            _ => {}
        }
    }
    false
}

pub(crate) fn parse_joined(name: &str) -> Option<ParseResult> {
    let spaces: Vec<usize> = name.match_indices(' ').map(|(i, _)| i).collect();
    if spaces.is_empty() || spaces.len() > 8 || name.contains(';') || name.contains(", ") {
        return None;
    }
    for &i in &spaces {
        let (a, b) = (&name[..i], &name[i + 1..]);
        // 語の頭が小文字か数字 (`carboxylic acid`, `anthracene`) で、前の語が完結した名前の終わりでないもの
        if !b.starts_with(|c: char| c.is_ascii_lowercase()) {
            continue;
        }
        // 官能種類命名の語 (`methyl ketone`, `ethyl ether`) を含む名前は詰めない
        const CLASS: &[&str] = &["ether", "ketone", "alcohol", "ester", "anhydride", "sulfide", "sulfone", "sulfoxide", "oxime", "hydrazone", "glycolate", "amine", "ate"];
        let lc = name.to_ascii_lowercase();
        if lc.split(' ').skip(1).any(|w| CLASS.iter().any(|c| w == *c || *c == "ate" && w.ends_with("ate") && !w.starts_with("carbox"))) {
            continue;
        }
        // 前の語が接頭語だけ (`dinitro`, `hydroxyimino`, `phenoxybutoxy`) なら位置が書かれていないので詰めない
        let last_a = a.rsplit(' ').next().unwrap_or(a).to_ascii_lowercase();
        if !last_a.contains(|c: char| c.is_ascii_digit()) && ["o", "oxy", "yl", "ino"].iter().any(|x| last_a.ends_with(x)) {
            continue;
        }
        let joined = format!("{a}{b}");
        if let Ok(mut r) = parse_single(&joined) {
            r.name = name.to_string();
            r.warnings.push("read with a space removed".into());
            return Some(r);
        }
    }
    None
}

/// 空白で区切った語を、それぞれ単独で読める化合物名のまとまりに分ける (まとまりの少ない順)。
pub(crate) fn parse_mixture(name: &str) -> Option<ParseResult> {
    if name.contains(',') || name.contains(';') {
        return None;
    }
    // 語の位置 (バイト)
    let mut words: Vec<(usize, usize)> = vec![];
    let mut st = None;
    for (i, c) in name.char_indices() {
        if c == ' ' {
            if let Some(s0) = st.take() {
                words.push((s0, i));
            }
        } else if st.is_none() {
            st = Some(i);
        }
    }
    if let Some(s0) = st {
        words.push((s0, name.len()));
    }
    let n = words.len();
    if !(2..=6).contains(&n) {
        return None;
    }
    // 括弧が語をまたぐなら分けない
    let balanced = |t: &str| t.chars().map(|c| matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32).sum::<i32>() == 0;
    let mut memo: std::collections::HashMap<(usize, usize), Option<ParseResult>> = Default::default();
    let mut one = |a: usize, b: usize| -> Option<ParseResult> {
        memo.entry((a, b))
            .or_insert_with(|| {
                let t = &name[words[a].0..words[b - 1].1];
                if !balanced(t) {
                    return None;
                }
                let r = parse_single(t).ok()?;
                // 置換基だけの語 (`ethyl`) や陰イオン・陽イオンだけの語は成分にしない
                (r.structure.components.iter().all(|c| c.charge() == 0) && !r.structure.components.is_empty()).then_some(r)
            })
            .clone()
    };
    // 語の間 (n-1 か所) の区切り方。まとまりの少ない順 (最大 4 つ)
    let mut masks: Vec<u32> = (1..1u32 << (n - 1)).filter(|m| m.count_ones() <= 3).collect();
    masks.sort_by_key(|m| m.count_ones());
    for m in masks {
        let bounds: Vec<usize> = std::iter::once(0).chain((1..n).filter(|g| m & (1 << (g - 1)) != 0)).chain(std::iter::once(n)).collect();
        let k = bounds.len() - 1;
        let Some(parts) = bounds.windows(2).map(|w| one(w[0], w[1])).collect::<Option<Vec<ParseResult>>>() else { continue };
        let mut out = parts[0].clone();
        out.name = name.to_string();
        for (j, r) in parts.iter().enumerate().skip(1) {
            let off = name[..words[bounds[j]].0].chars().count();
            out.normalized.push(' ');
            out.normalized.push_str(&r.normalized);
            out.ast.parts.extend(r.ast.parts.iter().cloned());
            out.structure.components.extend(r.structure.components.iter().cloned());
            out.features.extend(r.features.iter().cloned().map(|mut f| {
                f.span = f.span.start + off..f.span.end + off;
                f
            }));
            out.warnings.extend(r.warnings.iter().cloned());
        }
        out.warnings.push(format!("read as a mixture of {k} compounds (AST spans are relative to each compound)"));
        out.dialects = dialect::overall(&out.features);
        return Some(out);
    }
    None
}
