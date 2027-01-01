//! フェノール性の天然物の慣用名 (フラボノイド、アントラキノン、スチルベン) の置換基の読み方。
//!
//! `3'-methylquercetin` のメチルは 3' の OH の酸素に付く。位置のない `triacetylemodin`, `quercetin bromide` は
//! 構造が決まらないので読まない。フラバン-3-オールの符号 `(+)-epicatechin` は鏡像体を選ぶ。

/// 母体と OH のある位置
const PARENTS: &[(&str, &[&str])] = &[
    ("chrysin", &["5", "7"]),
    ("apigenin", &["5", "7", "4'"]),
    ("luteolin", &["5", "7", "3'", "4'"]),
    ("kaempferol", &["3", "5", "7", "4'"]),
    ("quercetin", &["3", "5", "7", "3'", "4'"]),
    ("myricetin", &["3", "5", "7", "3'", "4'", "5'"]),
    ("galangin", &["3", "5", "7"]),
    ("fisetin", &["3", "7", "3'", "4'"]),
    ("baicalein", &["5", "6", "7"]),
    ("quercetagetin", &["3", "5", "6", "7", "3'", "4'"]),
    ("gossypetin", &["3", "5", "7", "8", "3'", "4'"]),
    ("morin", &["3", "5", "7", "2'", "4'"]),
    ("genistein", &["5", "7", "4'"]),
    ("daidzein", &["7", "4'"]),
    ("scutellarein", &["5", "6", "7", "4'"]),
    ("isoscutellarein", &["5", "7", "8", "4'"]),
    ("hypolaetin", &["5", "7", "8", "3'", "4'"]),
    ("tricetin", &["5", "7", "3'", "4'", "5'"]),
    ("herbacetin", &["3", "5", "7", "8", "4'"]),
    ("orobol", &["5", "7", "3'", "4'"]),
    ("naringenin", &["5", "7", "4'"]),
    ("eriodictyol", &["5", "7", "3'", "4'"]),
    ("pinocembrin", &["5", "7"]),
    ("taxifolin", &["3", "5", "7", "3'", "4'"]),
    ("liquiritigenin", &["7", "4'"]),
    ("vitexin", &["5", "7", "6''", "4''", "3''", "2''", "4'"]),
    ("isovitexin", &["5", "6''", "4''", "3''", "2''", "7", "4'"]),
    ("orientin", &["5", "7", "6''", "4''", "3''", "2''", "3'", "4'"]),
    ("isoorientin", &["5", "6''", "4''", "3''", "2''", "7", "3'", "4'"]),
    ("emodin", &["1", "6", "8"]),
    ("rhein", &["1", "8"]),
    ("aloe-emodin", &["1", "11", "8"]),
    ("chrysophanol", &["1", "8"]),
    ("resveratrol", &["4'", "3", "5"]),
    ("oxyresveratrol", &["2'", "4'", "3", "5"]),
    ("catechin", &["3", "5", "7", "3'", "4'"]),
    ("epicatechin", &["3", "5", "7", "3'", "4'"]),
    ("gallocatechin", &["3", "5", "7", "3'", "4'", "5'"]),
    ("epigallocatechin", &["3", "5", "7", "3'", "4'", "5'"]),
    ("afzelechin", &["3", "5", "7", "4'"]),
    ("epiafzelechin", &["3", "5", "7", "4'"]),
];

/// 位置のない置換基を読まない母体 (以前からあるフラボノイドは、位置のない基を小さい番号に置いて読む)
const STRICT: &[&str] = &["rhein", "liquiritigenin", "vitexin", "orientin", "emodin", "chrysophanol", "resveratrol", "catechin", "afzelechin"];
/// 位置のない基・酸の語を読まないステロイドとトリテルペン
const SAPOGENINS: &[&str] = &["ecdysone", "quinovic acid", "echinocystic acid", "gypsogenin", "ruscogenin", "pennogenin"];

/// 酸素に付く基
const ON_OXYGEN: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "benzyl", "allyl", "acetyl", "benzoyl", "galloyl", "hydroxyethyl", "methoxy", "ethoxy", "benzyloxy", "acetoxy"];
const MULT: &[(&str, usize)] = &[("di", 2), ("tri", 3), ("tetra", 4), ("penta", 5), ("hexa", 6), ("hepta", 7)];
/// 母体の後に位置なしで続いてよい語
const FREE_WORDS: &[&str] = &["hydrate", "monohydrate", "dihydrate", "trihydrate", "hemihydrate"];

/// `3-O-gallate`, `7,3'-di-O-gallate`, `3-sulfate`, `3',4'-dimethyl ether` → `O3-galloyl`, …
fn located_words(t: &str, oh: &[&str]) -> Option<String> {
    const GROUPS: &[(&str, &str)] = &[
        ("gallate", "galloyl"), ("acetate", "acetyl"), ("benzoate", "benzoyl"), ("sulfate", "sulfo"), ("sulphate", "sulfo"), ("malonate", "malonyl"), ("caffeate", "caffeoyl"),
        ("methyl ether", "methyl"), ("ethyl ether", "ethyl"), ("monomethyl ether", "methyl"), ("monogallate", "galloyl"),
    ];
    let (locs, word) = t.split_once('-')?;
    let l: Vec<&str> = locs.split(',').collect();
    if !l.iter().all(|x| oh.contains(x)) || (1..l.len()).any(|i| l[..i].contains(&l[i])) {
        return None;
    }
    let m = MULT.iter().find(|m| m.1 == l.len()).map_or("", |m| m.0);
    let w = word.strip_prefix(m)?;
    let w = w.trim_start_matches('-');
    let w = w.strip_prefix("o-").unwrap_or(w);
    let g = GROUPS.iter().find(|g| g.0 == w)?.1;
    Some(format!("{}-{m}{g}", l.iter().map(|x| format!("O{x}")).collect::<Vec<_>>().join(",")))
}

/// プロアントシアニジン `epicatechin-(4beta->8)-catechin` → `8-(4-deoxy-betaepicatechinos-4-yl)catechin`。
/// 直鎖の B 型だけ (二重に結合した A 型 `(2beta->7,4beta->8)` と、逆向きの枝 `(8->4alpha)` は読まない)
fn proanthocyanidin(name: &str) -> Option<String> {
    const UNITS: &[&str] = &["epigallocatechin", "gallocatechin", "epiafzelechin", "epicatechin", "afzelechin", "catechin"];
    let low = name.trim().to_ascii_lowercase().replace("-->", "->").replace("(4b->", "(4beta->").replace("(4a->", "(4alpha->");
    const TRIVIAL: &[(&str, &str)] = &[
        ("b1", "epicatechin-(4beta->8)-catechin"), ("b2", "epicatechin-(4beta->8)-epicatechin"), ("b3", "catechin-(4alpha->8)-catechin"), ("b4", "catechin-(4alpha->8)-epicatechin"),
        ("b5", "epicatechin-(4beta->6)-epicatechin"), ("b6", "catechin-(4alpha->6)-catechin"), ("b7", "epicatechin-(4beta->6)-catechin"), ("b8", "catechin-(4alpha->6)-epicatechin"),
        ("c1", "epicatechin-(4beta->8)-epicatechin-(4beta->8)-epicatechin"), ("c2", "catechin-(4alpha->8)-catechin-(4alpha->8)-catechin"),
    ];
    let low = match low.strip_prefix("procyanidin ").and_then(|t| TRIVIAL.iter().find(|x| x.0 == t)) {
        Some(x) => x.1.to_string(),
        None => low,
    };
    if !low.contains("->") {
        return None;
    }
    let mut rest = low.as_str();
    let mut up: Option<(String, &str)> = None;
    loop {
        // 単位: 符号、ent-、母体
        let mut ent = false;
        let sign = [("(+)-", true), ("(-)-", false)].into_iter().find_map(|(x, v)| rest.strip_prefix(x).map(|r| (v, r)));
        if let Some((_, r)) = sign {
            rest = r;
        }
        if let Some(r) = rest.strip_prefix("ent-") {
            (ent, rest) = (true, r);
        }
        let unit = UNITS.iter().find(|u| rest.starts_with(**u))?;
        rest = &rest[unit.len()..];
        if let Some((plus, _)) = sign {
            if ent {
                return None;
            }
            ent = plus == unit.starts_with("epi");
        }
        let pre = match up.take() {
            Some((u, at)) => format!("{at}-[{u}]"),
            None => String::new(),
        };
        if rest.is_empty() {
            return (!pre.is_empty()).then(|| format!("{pre}{}{unit}", if ent { "-ent-" } else { "" }));
        }
        let r = rest.strip_prefix('-').unwrap_or(rest).strip_prefix("(4")?;
        let (link, r) = r.split_once(')')?;
        let (face, at) = link.split_once("->")?;
        if !matches!(face, "alpha" | "beta") || !matches!(at, "6" | "8") {
            return None;
        }
        rest = r.strip_prefix('-').unwrap_or(r);
        let inner = if pre.is_empty() { String::new() } else { format!("{pre}-") };
        up = Some((format!("{inner}4-deoxy-{face}{}{unit}os-4-yl", if ent { "ent" } else { "" }), if at == "6" { "6" } else { "8" }));
    }
}

pub(crate) enum Reading {
    AsIs,
    Respelled(String),
    Unplaced,
}

fn mult(s: &str) -> (usize, &str) {
    MULT.iter().find_map(|m| s.strip_prefix(m.0).map(|r| (m.1, r))).unwrap_or((1, s))
}

fn is_locant(l: &str) -> bool {
    let d = l.trim_end_matches('\'');
    !d.is_empty() && d.chars().all(|c| c.is_ascii_digit())
}

pub(crate) fn reading(name: &str) -> Reading {
    if !name.is_ascii() {
        return Reading::AsIs;
    }
    if let Some(t) = proanthocyanidin(name) {
        return Reading::Respelled(t);
    }
    let low = name.to_ascii_lowercase();
    for w in SAPOGENINS {
        if let Some(i) = low.find(w) {
            let (h, t) = (&low[..i], low[i + w.len()..].trim_start());
            let word = t.chars().all(|c| c.is_ascii_alphabetic() || c == ' ') && !t.is_empty() && !FREE_WORDS.contains(&t);
            // (`pennogenin-3-yl`: 基の名前では 3 位の OH が残ってしまう)
            let residue = t.trim_start_matches(|c: char| c == '-' || c.is_ascii_digit()).starts_with("yl") && t.starts_with('-');
            return if word || residue || h == "o-acetyl" { Reading::Unplaced } else { Reading::AsIs };
        }
    }
    // 最も長い母体の語。2 つ以上ある名前 (プロアントシアニジン) はここでは扱わない
    let hits = |w: &str| low.match_indices(w).filter(|(i, _)| !low.as_bytes().get(i + w.len()).is_some_and(|c| c.is_ascii_alphabetic())).map(|x| x.0)
        // `methoxyresveratrol` は `oxyresveratrol` ではない
        .filter(|&i| w != "oxyresveratrol" || i == 0 || !low.as_bytes()[i - 1].is_ascii_alphabetic())
        .collect::<Vec<_>>();
    let Some((w, oh, at)) = PARENTS.iter().filter_map(|(w, oh)| Some((*w, *oh, hits(w))).filter(|x| !x.2.is_empty())).max_by_key(|x| x.0.len()) else {
        return Reading::AsIs;
    };
    let [i] = at[..] else { return Reading::AsIs };
    let (mut head, tail) = (name[..i].to_string(), &name[i + w.len()..]);
    let mut parent = w.to_string();
    let mut changed = false;
    let strict = STRICT.iter().any(|x| w.ends_with(x));
    if head.to_ascii_lowercase().ends_with("ent-") {
        return Reading::AsIs;
    }
    // 符号: カテキンは (+)、エピカテキンは (-) が天然型 (既定)
    if w.ends_with("catechin") || w.ends_with("afzelechin") {
        for (sign, plus) in [("(+)-", true), ("(-)-", false)] {
            if let Some(r) = head.strip_prefix(sign).or_else(|| head.strip_prefix(&sign[..3])) {
                let r = r.trim_start();
                if plus == w.starts_with("epi") {
                    parent = format!("ent-{w}");
                }
                head = r.to_string();
                changed = true;
                break;
            }
        }
    }
    // `resveratrol` は E 体
    if w.ends_with("resveratrol") && !["cis", "trans", "(e)", "(z)", "dihydro"].iter().any(|x| low.contains(x)) {
        head = format!("trans-{head}");
        changed = true;
    }
    // 後の語
    let t = tail.trim_start().to_ascii_lowercase();
    if strict && tail.starts_with(' ') && !t.contains(|c: char| c.is_ascii_digit()) && !FREE_WORDS.contains(&t.as_str()) && !t.ends_with(" salt") && !(w == "rhein" && (t.ends_with(" ester") || t.starts_with("acyl"))) {
        let first = t.split(' ').next().unwrap_or("");
        let (n, word) = mult(first);
        // (`catechin gallate` は 3-O-ガラート、`catechin pentaacetate` は全ての OH)
        let flavanol = word == "gallate" && n == 1 && head.trim_end_matches('-').is_empty() && w.contains("echin") && (t == first || FREE_WORDS.contains(&t[first.len()..].trim_start()));
        if flavanol {
            // `epigallocatechin gallate hydrate`
            return Reading::Respelled(format!("O3-galloyl{parent}{}", &tail[1 + first.len()..]));
        }
        if n != oh.len() || !matches!(word, "acetate" | "benzoate" | "methyl" | "ethyl") {
            return Reading::Unplaced;
        }
    }
    if strict && t.starts_with('(') && tail.starts_with(' ') {
        return Reading::Unplaced;
    }
    if let Some(p) = tail.strip_prefix([' ', '-']).and_then(|t| located_words(&t.to_ascii_lowercase(), oh)).filter(|_| head.trim_end_matches('-').is_empty() || head == "trans-") {
        return Reading::Respelled(format!("{head}{p}{parent}"));
    }
    // 前の置換基
    if strict && head.ends_with(|c: char| c == ' ') && head.trim_end().ends_with(|c: char| c.is_ascii_alphabetic()) {
        head = head.trim_end().to_string();
        changed = true;
    }
    // OH のある炭素に付く基 (`5-farnesyl-`, `3-(3-methylbut-2-enyl)-`): 番号が母体と合っていない
    if strict {
        let h = head.to_ascii_lowercase();
        for l in oh {
            for (i, _) in h.match_indices(&format!("{l}-")) {
                if i > 0 && !matches!(h.as_bytes()[i - 1], b'-' | b' ') {
                    continue;
                }
                let r = &h[i + l.len() + 1..];
                let word = r.split(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
                let depth_ok = h[..i].matches(['(', '[']).count() == h[..i].matches([')', ']']).count();
                let group = (word.ends_with("yl") && !ON_OXYGEN.contains(&word) && !word.ends_with("osyl")) || (r.starts_with('(') && h.ends_with(')'));
                if depth_ok && group {
                    return Reading::Unplaced;
                }
            }
        }
    }
    let hl = head.to_ascii_lowercase();
    let b = hl.trim_end_matches('-');
    if w == "emodin" && b.ends_with(')') && !b.contains("-o-") && !b.contains("osyl") {
        return Reading::Unplaced;
    }
    if b.ends_with(|c: char| c.is_ascii_alphabetic()) {
        let k = b.rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
        let word = &b[k..];
        let located = b[..k].strip_suffix('-').map(|p| {
            let s = p.rfind(|c: char| !(c.is_ascii_digit() || c == '\'' || c == ',')).map_or(0, |x| x + 1);
            (s, &p[s..])
        });
        // `O3',O4'-dimethyl`: 書き直した形
        if located.is_some_and(|(s, l)| !l.is_empty() && s > 0 && b.as_bytes()[s - 1].is_ascii_alphabetic()) {
            return Reading::AsIs;
        }
        // `5-O-methyl`, `3,3'-di-O-methyl` は酸素の位置が書いてある。`homo…`, `iso…` は別の慣用名
        if b[..k].ends_with("-o-") || (head.ends_with(|c: char| c.is_ascii_alphabetic()) && matches!(word, "homo" | "iso" | "neo" | "nor")) {
            return Reading::AsIs;
        }
        let (n, group) = mult(word);
        let word = word.to_string();
        match located {
            Some((s, locs)) if !locs.is_empty() && locs.split(',').all(is_locant) => {
                let l: Vec<&str> = locs.split(',').collect();
                // (`2''-acetylorientin`: 糖の位置も OH の表にある)
                if ON_OXYGEN.contains(&group) && l.len() == n {
                    let on = l.iter().filter(|x| oh.contains(x)).count();
                    if on == n {
                        let group = match group {
                            "methoxy" => "methyl",
                            "ethoxy" => "ethyl",
                            "benzyloxy" => "benzyl",
                            "acetoxy" => "acetyl",
                            g => g,
                        };
                        let m = MULT.iter().find(|m| m.1 == n).map_or("", |m| m.0);
                        let os = l.iter().map(|x| format!("O{x}")).collect::<Vec<_>>().join(",");
                        head = format!("{}{os}-{m}{group}", &head[..s]);
                        changed = true;
                    } else if on > 0 && strict {
                        return Reading::Unplaced;
                    }
                }
                // エモジンの番号は 2 通りあり、炭素に付く基ではどちらか決まらない
                if w == "emodin" && !changed && !matches!(group, "hydroxy" | "chloro") {
                    return Reading::Unplaced;
                }
            }
            // `O-methyl`, `triacetyl`, `dihydro`: 位置がない
            _ if strict && n == oh.len() && ON_OXYGEN.contains(&group) && b[..k].trim_end_matches("trans-").is_empty() => {
                let os = oh.iter().map(|x| format!("O{x}")).collect::<Vec<_>>().join(",");
                head = format!("{}{os}-{word}", &head[..k]);
                changed = true;
            }
            _ if strict && !matches!(word.as_str(), "ent" | "rel" | "rac" | "cis" | "trans" | "o" | "c" | "d" | "l" | "e" | "z" | "and" | "alpha" | "beta") && !word.ends_with("osyl") => {
                if head.ends_with(|c: char| c.is_ascii_alphabetic() || c == '-') && (k == 0 || hl.as_bytes()[k - 1] == b'-' || hl.as_bytes()[k - 1] == b' ') {
                    return Reading::Unplaced;
                }
            }
            _ => {}
        }
    }
    if changed {
        Reading::Respelled(format!("{head}{parent}{tail}"))
    } else {
        Reading::AsIs
    }
}
