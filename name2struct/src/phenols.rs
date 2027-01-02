//! フェノール性の天然物の慣用名 (フラボノイド、アントラキノン、スチルベン) の置換基の読み方。
//!
//! `3'-methylquercetin` のメチルは 3' の OH の酸素に付く。位置のない `triacetylemodin`, `quercetin bromide` は
//! 構造が決まらないので読まない。フラバン-3-オールの符号 `(+)-epicatechin` は鏡像体を選ぶ。

use crate::AfterLast;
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
    ("phloretin", &["4", "2'", "4'", "6'"]),
    ("phlorizin", &["4", "2'", "4'", "6''", "4''", "3''", "2''"]),
    ("curcumin", &["4'", "4''"]),
    ("bisdemethoxycurcumin", &["4'", "4''"]),
    ("demethoxycurcumin", &[]),
    ("tetrahydrocurcumin", &["4'", "4''"]),
    ("isoliquiritigenin", &["4", "2'", "4'"]),
    ("artemisinin", &[]),
    ("andrographolide", &[]),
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
    ("arctigenin", &["4'"]),
    ("matairesinol", &["4", "4'"]),
    ("pinoresinol", &["4", "4'"]),
    // (位置の番号の向きが文献で一致しないので、母体だけ)
    ("lariciresinol", &[]),
    ("secoisolariciresinol", &["4", "4'", "9", "9'"]),
    ("isolariciresinol", &[]),
    ("podophyllotoxin", &["4"]),
    ("demethylpodophyllotoxin", &["4", "4'"]),
    ("epipodophyllotoxin", &["4"]),
    ("demethylepipodophyllotoxin", &["4", "4'"]),
    ("picropodophyllotoxin", &["4"]),
    ("deoxypodophyllotoxin", &[]),
    ("demethyldeoxypodophyllotoxin", &["4'"]),
    ("sesamin", &[]),
    ("magnolol", &[]),
    ("honokiol", &[]),
    ("colchicine", &[]),
    ("deacetylcolchicine", &[]),
    ("thiocolchicine", &[]),
    ("deacetylthiocolchicine", &[]),
    ("camptothecin", &["20"]),
    ("cytisine", &[]),
    ("nicotine", &[]),
    ("nornicotine", &[]),
    ("cotinine", &[]),
    ("quinine", &["9"]),
    ("quinidine", &["9"]),
    ("cinchonidine", &["9"]),
    ("cinchonine", &["9"]),
    ("hydroquinine", &["9"]),
    ("hydroquinidine", &["9"]),
    ("hydrocinchonidine", &["9"]),
    ("hydrocinchonine", &["9"]),
    ("dihydroquinine", &["9"]),
    ("dihydroquinidine", &["9"]),
    ("dihydrocinchonidine", &["9"]),
    ("dihydrocinchonine", &["9"]),
    ("alpha-tocopherol", &["6"]),
    ("beta-tocopherol", &["6"]),
    ("delta-tocopherol", &["6"]),
    ("gamma-tocopherol", &["6"]),
    ("berberine", &[]),
    ("berberrubine", &["9"]),
    ("dihydroberberine", &[]),
    ("oxyberberine", &[]),
    ("palmatine", &[]),
    ("yohimbine", &[]),
    ("strychnine", &[]),
    ("brucine", &[]),
    ("papaverine", &[]),
    ("sparteine", &[]),
    ("lycorine", &[]),
];

/// 位置のない置換基を読まない母体 (以前からあるフラボノイドは、位置のない基を小さい番号に置いて読む)
const STRICT: &[&str] = &["phloretin", "phlorizin", "curcumin", "artemisinin", "andrographolide", "rhein", "liquiritigenin", "vitexin", "orientin", "emodin", "chrysophanol", "resveratrol", "catechin", "afzelechin",
    "arctigenin", "matairesinol", "pinoresinol", "lariciresinol", "podophyllotoxin", "sesamin", "magnolol", "honokiol", "colchicine",
    "camptothecin", "cytisine", "nicotine", "cotinine", "quinine", "quinidine", "cinchonidine", "cinchonine", "tocopherol", "berberine", "berberrubine", "palmatine", "yohimbine", "strychnine", "brucine", "papaverine", "sparteine", "lycorine"];
/// 天然型の旋光の符号 (true: +)。逆の符号は鏡像体 `ent-`
const SIGNS: &[(&str, bool)] = &[("arctigenin", false), ("matairesinol", false), ("pinoresinol", true), ("lariciresinol", true), ("secoisolariciresinol", false), ("isolariciresinol", true), ("sesamin", true)];
/// 位置のない基・酸の語を読まないステロイドとトリテルペン
const SAPOGENINS: &[&str] = &["ecdysone", "quinovic acid", "echinocystic acid", "gypsogenin", "ruscogenin", "pennogenin", "calcitriol", "protopanaxadiol", "protopanaxatriol",
    "erythrodiol", "uvaol", "soyasapogenol a", "soyasapogenol b", "soyasapogenol e", "protoaescigenin", "theasapogenol b", "barringtogenol c", "primulagenin a", "camelliagenin a",
    "quillaic acid", "bayogenin", "polygalacic acid", "platycodigenin", "caulophyllogenin", "arjunolic acid", "tormentic acid", "euscaphic acid", "presenegenin", "medicagenic acid", "alphitolic acid", "madecassic acid", "arjungenin", "rotundic acid", "spathodic acid", "siaresinolic acid", "sumaresinolic acid", "ilexgenin a"];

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

/// 位置つきの語が並ぶフラボノイド `quercetin 3-glucuronide-7-sulfate`, `hesperetin 7-sulfate`,
/// `6,8-di-C-methylluteolin 7-methyl ether` → 酸素上の接頭語と糖に分ける。読めなかった名前だけに使う
pub(crate) fn located_tail(name: &str) -> Option<String> {
    /// 一部がメチル化された母体
    const METHYLATED: &[(&str, &str, &str)] = &[
        ("hesperetin", "eriodictyol", "4'"), ("homoeriodictyol", "eriodictyol", "3'"), ("diosmetin", "luteolin", "4'"), ("chrysoeriol", "luteolin", "3'"),
        ("isorhamnetin", "quercetin", "3'"), ("tamarixetin", "quercetin", "4'"), ("rhamnetin", "quercetin", "7"), ("kaempferide", "kaempferol", "4'"),
        ("rhamnocitrin", "kaempferol", "7"), ("acacetin", "apigenin", "4'"), ("genkwanin", "apigenin", "7"), ("isosakuranetin", "naringenin", "4'"),
        ("sakuranetin", "naringenin", "7"), ("biochanin a", "genistein", "4'"), ("prunetin", "genistein", "7"), ("pratensein", "orobol", "4'"),
    ];
    const GROUPS: &[(&str, &str)] = &[
        ("sulfate", "sulfo"), ("sulphate", "sulfo"), ("methyl ether", "methyl"), ("ethyl ether", "ethyl"), ("benzyl ether", "benzyl"), ("prenyl ether", "(3-methylbut-2-en-1-yl)"),
        ("acetate", "acetyl"), ("benzoate", "benzoyl"), ("gallate", "galloyl"), ("phosphate", "phosphono"),
    ];
    const SUGARS: &[&str] = &["glucoside", "galactoside", "rhamnoside", "xyloside", "glucuronide", "galacturonide", "rutinoside", "neohesperidoside", "glucopyranoside", "galactopyranoside", "glucopyranosiduronic acid"];
    if !name.is_ascii() {
        return None;
    }
    let low = name.trim().to_ascii_lowercase();
    // 最も早く始まる最長の母体
    let plain = PARENTS.iter().filter(|p| !STRICT.iter().any(|x| p.0.ends_with(x))).map(|p| (p.0, p.0, ""));
    let (at, word, base, me) = METHYLATED.iter().copied().chain(plain).filter_map(|(w, b, m)| low.find(w).map(|i| (i, w, b, m))).min_by_key(|x| (x.0, usize::MAX - x.1.len()))?;
    let oh = PARENTS.iter().find(|p| p.0 == base)?.1;
    let mut free: Vec<&str> = oh.iter().copied().filter(|x| *x != me).collect();
    // 前: 何もないか、番号つきの簡単な基 (`8-C-methyl`, `6-methoxy`, `7-O-methyl`, `(2S)-`)
    let mut pre = String::new();
    let mut added: Vec<String> = Vec::new();
    let mut head = &low[..at];
    for d in ["(2s)-", "(s)-", "(2r)-", "(r)-"] {
        if let Some(r) = head.strip_prefix(d) {
            pre = d.to_ascii_uppercase();
            head = r;
        }
    }
    if !head.is_empty() {
        let (locs, w) = head.trim_end_matches('-').split_once('-')?;
        let l: Vec<&str> = locs.split(',').collect();
        if !l.iter().all(|x| is_locant(x)) {
            return None;
        }
        let (n, w) = mult(w);
        let m = MULT.iter().find(|m| m.1 == n).map_or("", |m| m.0);
        let w = w.trim_start_matches('-');
        let on_c = w.strip_prefix("c-");
        let on_o = w.strip_prefix("o-");
        let g = on_c.or(on_o).unwrap_or(w);
        if n != l.len() || !matches!(g, "methyl" | "methoxy" | "hydroxy" | "chloro" | "bromo" | "prenyl") {
            return None;
        }
        let hit = l.iter().filter(|x| oh.contains(x)).count();
        let oxygen = on_o.is_some() || (on_c.is_none() && hit == n && matches!(g, "methyl" | "methoxy"));
        if oxygen != (hit == n) || (!oxygen && hit > 0) {
            return None;
        }
        if oxygen {
            if !l.iter().all(|x| free.contains(x)) {
                return None;
            }
            free.retain(|x| !l.contains(x));
        }
        if g == "hydroxy" {
            // `6-hydroxyluteolin 6-sulfate`: 加わった OH にも付く
            added = l.iter().map(|x| x.to_string()).collect();
        } else {
            let os = l.iter().map(|x| if oxygen { format!("O{x}") } else { x.to_string() }).collect::<Vec<_>>().join(",");
            let (m, g) = match g {
                "prenyl" => (if n == 2 { "bis" } else { m }, "(3-methylbut-2-en-1-yl)"),
                _ if oxygen => (m, "methyl"),
                g => (m, g),
            };
            pre += &format!("{os}-{m}{g}-");
        }
    }
    let mut tail = low[at + word.len()..].trim().to_string();
    // `(2-)`: 硫酸エステルの数だけ陰イオン
    let mut charge = 0;
    if let Some((t, c)) = tail.strip_suffix("-)").and_then(|t| t.rsplit_once('(')) {
        charge = c.parse().ok()?;
        tail = t.trim().to_string();
    }
    let mut groups: Vec<(Vec<String>, &str)> = Vec::new();
    let mut sugars: Vec<String> = Vec::new();
    let mut done = 0;
    let mut rest = tail.as_str();
    while !rest.is_empty() {
        rest = rest.trim_start_matches([' ', '-']);
        let (locs, r) = rest.split_once('-')?;
        let l: Vec<&str> = locs.split(',').collect();
        if !l.iter().all(|x| free.contains(x) || added.iter().any(|a| a == x)) || (1..l.len()).any(|i| l[..i].contains(&l[i])) {
            return None;
        }
        free.retain(|x| !l.contains(x));
        let on_added: Vec<&str> = l.iter().copied().filter(|x| added.iter().any(|a| a == x)).collect();
        // 語は次の「区切り + 数字」まで
        let b = r.as_bytes();
        let end = (1..b.len()).find(|&i| b[i].is_ascii_digit() && matches!(b[i - 1], b' ' | b'-')).map_or(r.len(), |i| i - 1);
        let (w, next) = r.split_at(end);
        rest = next;
        let m = MULT.iter().find(|m| m.1 == l.len()).map_or("", |m| m.0);
        let bis = if l.len() == 2 { "bis" } else if l.len() == 3 { "tris" } else { "-" };
        let w = w.strip_prefix(m).or_else(|| w.strip_prefix(bis))?;
        let w = w.trim_start_matches('-').strip_prefix("o-").unwrap_or(w.trim_start_matches('-'));
        if let Some(g) = GROUPS.iter().find(|g| g.0 == w) {
            for x in &on_added {
                let w = match g.1 {
                    "sulfo" => "(sulfooxy)",
                    "methyl" => "methoxy",
                    "acetyl" => "acetyloxy",
                    _ => return None,
                };
                pre += &format!("{x}-{w}-");
                done += 1;
            }
            added.retain(|x| !l.contains(&x.as_str()));
            let old: Vec<String> = l.iter().filter(|x| !on_added.contains(x)).map(|x| x.to_string()).collect();
            if !old.is_empty() {
                groups.push((old, g.1));
            }
        } else if on_added.is_empty() && SUGARS.iter().any(|x| w.strip_suffix(x).is_some_and(|p| matches!(p, "" | "beta-d-" | "alpha-l-" | "beta-" | "alpha-"))) {
            sugars.push(format!("{locs}-{m}{}{w}", if r.starts_with("o-") { "O-" } else { "" }));
        } else {
            return None;
        }
    }
    let sulfates: usize = groups.iter().filter(|g| g.1 == "sulfo").map(|g| g.0.len()).sum();
    if groups.is_empty() && done == 0 || (charge != 0 && (done > 0 || charge != sulfates)) {
        return None;
    }
    if !me.is_empty() {
        groups.push((vec![me.to_string()], "methyl"));
    }
    for x in &added {
        pre += &format!("{x}-hydroxy-");
    }
    let mut out = pre;
    for (i, (l, g)) in groups.iter().enumerate() {
        let m = MULT.iter().find(|m| m.1 == l.len()).map_or("", |m| m.0);
        let g = if *g == "sulfo" && charge > 0 { "sulfonato" } else { g };
        out += &format!("{}{}-{m}{g}", if i > 0 { "-" } else { "" }, l.iter().map(|x| format!("O{x}")).collect::<Vec<_>>().join(","));
    }
    if groups.is_empty() {
        out.pop();
    }
    out += base;
    for g in sugars {
        out += &format!(" {g}");
    }
    Some(out).filter(|o| *o != low)
}

/// C-配糖体と C-メチル体 `6-C-glucosylapigenin`, `6,8-di-C-glucosylluteolin`, `8-C-methylquercetin 3-xyloside` を、
/// 読める形 `apigenin 6-C-glucoside`, `8-methylquercetin 3-xyloside` に直す。読めなかった名前だけに使う
pub(crate) fn c_glycosyls(name: &str) -> Option<String> {
    const SUGARS: &[&str] = &["gluco", "galacto", "rhamno", "xylo", "arabino", "fuco"];
    const AGLYCONES: &[&str] = &[
        "homoeriodictyol", "isosakuranetin", "isoscutellarein", "hesperetin", "diosmetin", "chrysoeriol", "isorhamnetin", "tamarixetin", "rhamnetin", "kaempferide", "acacetin", "genkwanin",
        "biochanin a", "formononetin",
    ];
    if !name.is_ascii() {
        return None;
    }
    let low = name.trim().to_ascii_lowercase();
    // `beta-D-glucosyl` / `beta-D-glucopyranosyl` → `beta-d-glucoside`
    let side = |w: &str| -> Option<String> {
        let at = SUGARS.iter().filter_map(|g| w.find(g)).min()?;
        let (pre, core) = w.split_at(at);
        let g = SUGARS.iter().find(|g| core.starts_with(**g))?;
        let pre = pre.trim_start_matches('-');
        if !matches!(pre, "" | "beta-d-" | "alpha-l-" | "beta-" | "alpha-") {
            return None;
        }
        let stem = g.trim_end_matches('o');
        let ring = match &core[g.len()..] {
            "syl" | "side" => format!("{stem}oside"),
            "pyranosyl" | "pyranoside" => format!("{stem}opyranoside"),
            _ => return None,
        };
        let pre = pre.replace("-d-", "-D-").replace("-l-", "-L-");
        Some(format!("{pre}{ring}"))
    };
    let split = |locs: &str, w: &str| -> Option<Vec<String>> {
        let l: Vec<&str> = locs.split(',').collect();
        let (n, w) = if l.len() == 2 { (2, w.strip_prefix("di-c-").or_else(|| w.strip_prefix("c-di-"))?) } else { (1, w.strip_prefix("c-")?) };
        if l.len() != n || !l.iter().all(|x| matches!(*x, "3" | "6" | "8")) || (n == 2 && l[0] == l[1]) {
            return None;
        }
        let g = side(w)?;
        Some(l.iter().map(|x| format!("{x}-C-{g}")).collect())
    };
    let (at, ag) = PARENTS
        .iter()
        .filter(|p| !STRICT.iter().any(|x| p.0.ends_with(x)))
        .map(|p| p.0)
        .chain(AGLYCONES.iter().copied())
        .filter_map(|w| low.find(w).map(|i| (i, w)))
        .min_by_key(|x| (x.0, usize::MAX - x.1.len()))?;
    let mut head = low[..at].trim_end_matches([' ', '-']);
    let tail = &low[at + ag.len()..];
    let mut pre = String::new();
    for d in ["(2s)-", "(s)-", "(2r)-", "(r)-"] {
        if let Some(r) = low[..at].strip_prefix(d) {
            pre = d.to_ascii_uppercase();
            head = r.trim_end_matches([' ', '-']);
        }
    }
    let mut sugars: Vec<String> = Vec::new();
    let mut methyls = String::new();
    while !head.is_empty() {
        let (locs, r) = head.split_once('-')?;
        // 次の「-数字」まで
        let b = r.as_bytes();
        let end = (1..b.len()).find(|&i| b[i].is_ascii_digit() && b[i - 1] == b'-').map_or(r.len(), |i| i - 1);
        let w = &r[..end];
        head = r[end..].trim_start_matches('-');
        if matches!(w, "c-methyl" | "di-c-methyl") && locs.split(',').all(|x| matches!(x, "6" | "8")) && locs.split(',').count() == if w == "c-methyl" { 1 } else { 2 } {
            methyls += &format!("{locs}-{}-", w.replace("-c-", "").replace("c-", ""));
        } else {
            sugars.extend(split(locs, w)?);
        }
    }
    // 後: `-6,8-di-C-glucoside` を分ける
    let mut rest = tail.to_string();
    let t = tail.trim_start_matches([' ', '-']);
    if let Some((locs, w)) = t.split_once('-').filter(|(l, _)| l.contains(',')) {
        let end = w.find(' ').unwrap_or(w.len());
        if let Some(v) = split(locs, &w[..end]) {
            sugars.extend(v);
            rest = w[end..].to_string();
        }
    }
    // 糖の位置 (`2''-O-…`) はどの糖か決まらないので扱わない
    if (sugars.is_empty() && methyls.is_empty()) || rest.contains("''") {
        return None;
    }
    let mut at: Vec<&str> = sugars.iter().filter_map(|g| g.split('-').next()).collect();
    at.extend(methyls.split(['-', ',']).filter(|x| matches!(*x, "6" | "8")));
    at.sort_unstable();
    if at.windows(2).any(|w| w[0] == w[1]) {
        return None;
    }
    let methyls = methyls.trim_end_matches('-');
    let mut out = format!("{pre}{methyls}{ag}");
    for g in sugars {
        out += &format!(" {g}");
    }
    let rest = rest.trim_start_matches([' ', '-']);
    if !rest.is_empty() {
        out += &format!(" {rest}");
    }
    Some(out).filter(|o| !o.eq_ignore_ascii_case(&low))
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

/// ビタミン D: `1alpha,25-dihydroxycholecalciferol`, `25-hydroxyvitamin D3/25-hydroxycholecalciferol`
fn vitamin_d(name: &str) -> Option<String> {
    const PARENTS: &[(&str, &str, &str)] = &[
        ("cholecalciferol", "5Z,7E", "9,10-secocholesta-5,7,10(19)-trien-3beta-ol"),
        ("ergocalciferol", "5Z,7E,22E", "9,10-secoergosta-5,7,10(19),22-tetraen-3beta-ol"),
        ("calcitriol", "5Z,7E", "9,10-secocholesta-5,7,10(19)-triene-1alpha,3beta,25-triol"),
    ];
    let mut t = name;
    let low = name.to_ascii_lowercase();
    // 2 つの書き方の並記: 接頭語が同じものだけ
    if let Some((a, b)) = low.split_once('/') {
        let pre = a.strip_suffix("vitamin d3").map(|x| (x, "cholecalciferol")).or_else(|| a.strip_suffix("vitamin d2").map(|x| (x, "ergocalciferol")))?;
        if b.strip_suffix(pre.1)? != pre.0 {
            return None;
        }
        t = &name[a.len() + 1..];
    }
    let low = t.to_ascii_lowercase();
    let (w, ez, sys) = PARENTS.iter().find(|p| low.contains(p.0))?;
    let i = low.find(w)?;
    let (head, tail) = (&t[..i], &t[i + w.len()..]);
    // 配置の書いてあるもの (`(5E)-`, `5,6-trans-`) と前後に語のあるもの、位置のない接頭語 (`hydroxy-`, `homo`, `epi`) は扱わない
    let hl = head.to_ascii_lowercase();
    if !tail.is_empty() && !matches!(tail.to_ascii_lowercase().as_str(), " acetate" | " benzoate" | " palmitate" | " sulfate" | " hydrate" | " monohydrate") {
        return None;
    }
    if tail.starts_with(|c: char| c.is_ascii_alphanumeric()) || ["5e", "5z", "7e", "7z", "trans", "epi", "homo", "nor", "pre"].iter().any(|x| hl.contains(x)) || hl.contains(' ') {
        return None;
    }
    if !(head.is_empty() || head.starts_with(|c: char| c.is_ascii_digit() || c == '(')) && !hl.starts_with("alpha-") {
        return None;
    }
    let glue = if head.is_empty() || head.ends_with('-') { "" } else { "-" };
    Some(format!("({ez})-{head}{glue}{sys}{tail}"))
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

fn sugar_word(t: &str) -> bool {
    t.contains("osid") || t.contains("uronid")
}

fn lignan_like(w: &str) -> bool {
    SIGNS.iter().any(|x| x.0 == w) || w.ends_with("podophyllotoxin") || w.ends_with("colchicine")
}

/// 位置番号を持たせていない母体: 置換基の付いた名前は読まない
const UNNUMBERED: &[&str] = &["dihydroberberine", "oxyberberine", "palmatine", "yohimbine", "strychnine", "brucine", "papaverine", "sparteine", "lycorine"];
const CINCHONA: &[&str] = &["quinine", "quinidine", "cinchonidine", "cinchonine"];
/// 塩基の塩の語
const SALTS: &[&str] = &[
    "hydrochloride", "dihydrochloride", "hydrobromide", "dihydrobromide", "hydroiodide", "hydriodide", "chloride", "bromide", "iodide", "sulfate", "hemisulfate", "nitrate", "phosphate", "tartrate", "citrate", "gluconate",
    "salicylate", "maleate", "fumarate", "oxalate", "perchlorate", "hydrogen", "hydrate", "monohydrate", "dihydrate", "trihydrate",
];

/// アルカロイドとトコフェロール。None: ほかの母体と同じ規則で読む
fn alkaloid(w: &str, head: &str, tail: &str) -> Option<Reading> {
    let cinchona = CINCHONA.iter().any(|x| w.ends_with(x));
    let bare = UNNUMBERED.contains(&w);
    if !(cinchona || bare || w.ends_with("tocopherol") || matches!(w, "camptothecin" | "cytisine" | "nicotine" | "nornicotine" | "cotinine" | "berberine" | "berberrubine")) {
        return None;
    }
    let (h, t) = (head.to_ascii_lowercase(), tail.to_ascii_lowercase());
    // 天然型の符号は落とし、逆の符号は鏡像体
    let plus = matches!(w, "camptothecin" | "quinidine" | "cinchonine" | "hydroquinidine" | "dihydroquinidine" | "hydrocinchonine" | "dihydrocinchonine" | "yohimbine") || w.ends_with("tocopherol");
    if let Some(sign @ ("(+)-" | "(-)-")) = h.get(..4) {
        return Some(if (sign == "(+)-") != plus || w.contains("berberine") {
            Reading::Unplaced
        } else {
            match reading(&format!("{}{w}{tail}", &head[4..])) {
                Reading::AsIs => Reading::Respelled(format!("{}{w}{tail}", &head[4..])),
                r => r,
            }
        });
    }
    if bare && !h.is_empty() || t.contains("selen") || t.starts_with(", (") || cinchona && (t.contains("oxide") || t.starts_with("-d")) || w.ends_with("tocopherol") && h.contains("'-carboxy") {
        return Some(Reading::Unplaced);
    }
    // `9-Nitro-20(S)-camptothecin`: 天然型の立体
    if w == "camptothecin" {
        for x in ["20(s)-", "20-(s)-", "(20s)-", "20s-"] {
            if let Some(i) = h.find(x) {
                let n = format!("{}{}{w}{tail}", &head[..i], &head[i + x.len()..]);
                return Some(match reading(&n) {
                    Reading::AsIs => Reading::Respelled(n),
                    r => r,
                });
            }
        }
    }
    // キナアルカロイドのプライムのない 2, 4-8 位はキノリンとキヌクリジンのどちらか決まらない
    let low_locant = |x: &str| {
        let n = x.trim_start_matches([',', ' ']);
        n.split('-').next().is_some_and(|l| !l.is_empty() && l.split(',').any(|l| matches!(l, "1" | "2" | "4" | "5" | "6" | "7" | "8")))
    };
    let odd = h.starts_with('(') && !["(r)-", "(s)-", "(+/-)-", "(+-)-", "(3r)-", "(3s)-", "(1'", "(2'", "(20", "(r,s)-", "(rs)-"].iter().any(|x| h.starts_with(x)) && !h.contains("o-");
    if cinchona && (low_locant(&h) || t.starts_with(',') && low_locant(&t) || h.contains("diyl"))
        || odd
        || h.ends_with('(')
        || t.ends_with("(+)-")
        || t.ends_with("(-)-")
        || w.ends_with("nicotine") && (t.contains("n-oxide") || h.contains("trans") || h.contains("cis"))
        || w.ends_with("tocopherol") && h.contains("thio")
        || w == "cytisine" && (t.starts_with(", [") || t.contains("a(2)"))
    {
        return Some(Reading::Unplaced);
    }
    let acyl = |a: &str| match a {
        "palmit" | "stear" | "laur" | "myrist" | "ole" | "benz" => Some(format!("{a}oyl")),
        "propion" | "acet" | "butyr" => Some(format!("{a}yl")),
        a if a.ends_with("ano") => Some(format!("{a}yl")),
        _ => None,
    };
    // `Camptothecin-20-O-propionate`
    if let (true, Some(a)) = (w == "camptothecin" && h.is_empty(), t.strip_prefix("-20-o-").or_else(|| t.strip_prefix(" 20-o-"))) {
        return Some(a.strip_suffix("ate").and_then(acyl).map_or(Reading::Unplaced, |a| Reading::Respelled(format!("O20-{a}{w}"))));
    }
    // 不斉配位子: `Hydroquinine 4-chlorobenzoate`, `Hydroquinidine 9-phenanthryl ether`
    if cinchona && h.is_empty() {
        let group = match t.trim_start() {
            "4-chlorobenzoate" => "(4-chlorobenzoyl)",
            "9-phenanthryl ether" => "(phenanthren-9-yl)",
            "4-methyl-2-quinolyl ether" => "(4-methylquinolin-2-yl)",
            _ => "",
        };
        if !group.is_empty() {
            return Some(Reading::Respelled(format!("O9-{group}{w}")));
        }
    }
    // 位置のない基。酸素に付くのはアシル基だけで、`Ethyl-10-hydroxy…` のように始まる名前は決まらない
    let b = h.trim_end_matches(['-', ' ']);
    let first = b.split('-').next().unwrap_or("");
    let word = |x: &str| x.len() > 2 && x.chars().all(|c| c.is_ascii_alphabetic()) && !matches!(x, "rac" | "ent" | "cis" | "trans");
    if word(first) && !(first == b && matches!(b, "acetyl" | "benzoyl" | "propionyl") && !cinchona && !w.contains("nicotine") && w != "cytisine") {
        return Some(Reading::Unplaced);
    }
    // `4-Vinylbenzoyl dihydroquinine`
    if cinchona && b.ends_with("yl") && !b.contains("o-") && h.ends_with(' ') || h.contains(")-o-") {
        return Some(Reading::Unplaced);
    }
    // `12-(2-hydroxypropyl)cytisine`: 12 位は N
    if let (true, Some(r)) = (w == "cytisine", h.strip_prefix("12-")) {
        return Some(Reading::Respelled(format!("N-{}{w}{tail}", &head[head.len() - r.len()..])));
    }
    // `N-Acetylcytisine`, `N'-Nitrosonornicotine`: 2 級アミンの N は 1 つだけ
    if matches!(w, "cytisine" | "nornicotine") {
        for x in ["n-", "n'-", "1'-"] {
            if let Some(r) = h.strip_prefix(x).filter(|r| !r.is_empty() && (r.ends_with(')') || r.ends_with(']') || r.chars().all(|c| c.is_ascii_alphabetic()))) {
                let g = &head[head.len() - r.len()..];
                let n = format!("N-{g}{w}{tail}");
                return Some(if n == format!("{head}{w}{tail}") { Reading::AsIs } else { Reading::Respelled(n) });
            }
        }
    }
    // 塩の語
    let words = t.trim_start_matches([',', ' ']);
    if !words.is_empty() && t.starts_with([',', ' ']) && words.split(' ').all(|x| SALTS.contains(&x)) {
        return Some(Reading::AsIs);
    }
    None
}

/// コルヒチンとポドフィロトキシンの書き方をそろえる: `Colchicine, N-deacetyl-N-benzoyl-` → `N-benzoyldeacetylcolchicine`,
/// `3-Acetyl-3-demethylthiocolchicine` → `O3-acetyl-3-demethylthiocolchicine`, `4'-O-demethylpodophyllotoxin` → `demethylpodophyllotoxin`
fn alkaloid_forms(name: &str) -> Option<String> {
    let low = name.to_ascii_lowercase();
    if low.contains("podophyllotoxin") {
        let t = low.strip_prefix("(-)-").unwrap_or(&low);
        let t = t.replace("4'-o-demethyl-", "demethyl").replace("4'-o-demethyl", "demethyl").replace("4'-demethyl-", "demethyl").replace("4'-demethyl", "demethyl").replace("desoxypodo", "deoxypodo");
        let t = if t.contains("demethyl") { t } else { t.strip_prefix("4-deoxypodo").map_or(t.clone(), |r| format!("deoxypodo{r}")) };
        return (t != low).then_some(t);
    }
    if low.matches("colchicine").count() != 1 || low.contains(' ') && !low.starts_with("colchicine, ") && !low.starts_with("thiocolchicine, ") {
        return None;
    }
    let (word, inv) = match ["colchicine, ", "thiocolchicine, "].iter().find(|w| low.starts_with(**w)) {
        Some(w) => (w.trim_end_matches(", "), low[w.len()..].trim_end_matches('-')),
        None => ("colchicine", low.strip_suffix("colchicine")?),
    };
    let mut h = inv.trim_start_matches("(-)-").replace("o(sup ", "o").replace(")-demethyl", "-demethyl").replace("desacetyl", "deacetyl").replace("n-deacetyl", "deacetyl");
    let mut thio = word.starts_with("thio");
    for t in ["10-thio", "thio"] {
        if let Some(r) = h.strip_suffix(t) {
            h = r.trim_end_matches('-').to_string();
            thio = true;
            break;
        }
    }
    let deacetyl = h.contains("deacetyl");
    h = h.replacen("deacetyl", "", 1);
    let mut demethyl = None;
    for n in ["2", "3"] {
        for f in [format!("o{n}-demethyl"), format!("{n}-o-demethyl"), format!("{n}-demethyl")] {
            if demethyl.is_none() && h.contains(&f) {
                h = h.replacen(&f, "", 1);
                demethyl = Some(n);
            }
        }
    }
    if h.contains("demethyl") || deacetyl && demethyl.is_some() || !deacetyl && demethyl.is_none() {
        return None;
    }
    let h = h.trim_matches('-').replace("--", "-");
    // 残りは N か、脱メチルの位置の O に付く基 1 つだけ
    let group = match (h.as_str(), demethyl) {
        ("", _) => String::new(),
        (g, None) => format!("N-{}", g.strip_prefix("n-")?),
        (g, Some(n)) => {
            let g = g.strip_prefix(n)?.strip_prefix('-')?;
            if !g.ends_with("yl") {
                return None;
            }
            format!("O{n}-{}", g.strip_prefix("o-").unwrap_or(g))
        }
    };
    let depth0 = |g: &str| {
        let mut d = 0;
        g.char_indices().skip(3).all(|(_, c)| {
            d += match c {
                '(' | '[' => 1,
                ')' | ']' => -1,
                _ => 0,
            };
            d > 0 || !matches!(c, ',' | '-')
        })
    };
    if !depth0(&group) {
        return None;
    }
    let core = format!("{}{}colchicine", if deacetyl { "deacetyl" } else { "demethyl" }, if thio { "thio" } else { "" });
    let out = match demethyl {
        Some(n) if group.is_empty() => format!("{n}-{core}"),
        Some(n) => format!("{group}-{n}-{core}"),
        None => format!("{group}{core}"),
    };
    (out != name).then_some(out)
}

pub(crate) fn reading(name: &str) -> Reading {
    if !name.is_ascii() {
        return Reading::AsIs;
    }
    // `Deoxyartemisinin`, `Dehydroandrographolide`: 置換基ではなく別の天然物の名前
    if let Some(n) = crate::repair_sugar::NATURAL.iter().find(|n| n.0.eq_ignore_ascii_case(name)) {
        return Reading::Respelled(n.1.to_string());
    }
    // (`Fluorometholone`: fluoroformic と読まれる)
    if name.to_ascii_lowercase().contains("fluorometholone") {
        return crate::steroid_names::rewrite(name).map_or(Reading::Unplaced, Reading::Respelled);
    }
    if let Some(t) = alkaloid_forms(name) {
        return match reading(&t) {
            Reading::AsIs => Reading::Respelled(t),
            r => r,
        };
    }
    if let Some(t) = proanthocyanidin(name) {
        return Reading::Respelled(t);
    }
    let low = name.to_ascii_lowercase();
    // 位置のない `cholestanehexol` (hexyl + ol とは読まない)、`bacteriohopanetetrol glucosamine` (混合物ではない)
    if ["stanehexol", "hopanehexol", "lupanehexol", "dammaranehexol"].iter().any(|w| low.ends_with(w))
        || low.split_once("bacteriohopanetetrol ").is_some_and(|(_, t)| !FREE_WORDS.contains(&t) && !t.ends_with("acetate"))
    {
        return Reading::Unplaced;
    }
    // `3-acetoxyoleanolic acid`, `28-acetoxyerythrodiol`: OH のある位置なので、その O のアセチル
    for w in ["oleanolic acid", "ursolic acid", "betulinic acid", "erythrodiol", "uvaol", "hederagenin", "echinocystic acid", "quillaic acid", "lupeol", "maslinic acid", "corosolic acid", "pomolic acid", "beta-amyrin", "alpha-amyrin"] {
        if let Some(h) = low.find(w).and_then(|i| low[..i].trim_end_matches('-').strip_suffix("-acetoxy")) {
            let oh: &[&str] = if w.ends_with("diol") || w == "uvaol" { &["3", "28"] } else { &["3", "3beta", "3b"] };
            let i = low.find(w).unwrap_or(0);
            return if oh.contains(&h) { Reading::Respelled(format!("{}-O-acetyl{}", h.trim_end_matches(|c: char| c.is_ascii_alphabetic()), &name[i..])) } else { Reading::AsIs };
        }
    }
    for w in SAPOGENINS {
        if let Some(i) = low.find(w) {
            let (h, t) = (&low[..i], low[i + w.len()..].trim_start());
            let word = t.chars().all(|c| c.is_ascii_alphabetic() || c == ' ') && !t.is_empty() && !FREE_WORDS.contains(&t);
            // (`pennogenin-3-yl`: 基の名前では 3 位の OH が残ってしまう)
            let residue = t.trim_start_matches(|c: char| c == '-' || c.is_ascii_digit()).starts_with("yl") && t.starts_with('-');
            // (`21-angeloyl-protoaescigenin`: O が書かれず、炭素に付くと読まれる)
            let bare = h.trim_end_matches('-').ends_with("oyl") && !h.contains("o-") && !h.contains("oxo");
            if word || residue || h == "o-acetyl" || bare {
                return Reading::Unplaced;
            }
            if *w != "calcitriol" {
                return Reading::AsIs;
            }
        }
    }
    if let Some(t) = vitamin_d(name) {
        return Reading::Respelled(t);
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
    if let Some(r) = alkaloid(w, &head, tail) {
        return r;
    }
    let colchicine = w.ends_with("colchicine");
    if lignan_like(w) {
        // `Arctigenin, (+)-`
        if let Some(sign @ ("(+)-" | "(-)-")) = tail.strip_prefix(", ") {
            return match SIGNS.iter().find(|x| x.0 == w && head.is_empty()) {
                Some(x) if x.1 == (sign == "(+)-") => Reading::Respelled(w.to_string()),
                Some(_) => Reading::Respelled(format!("ent-{w}")),
                None => Reading::Unplaced,
            };
        }
        let h = head.to_ascii_lowercase();
        let h = h.trim_start_matches("(-)-").trim_start_matches("(+)-");
        // 位置のない基 (`butyryldeacetylcolchicine` は N、`oxocolchicine` は不明) と、OH のある C4 の基
        let free = match w {
            "deacetylcolchicine" | "deacetylthiocolchicine" => h.is_empty() || h.starts_with("n-"),
            _ if colchicine && h.contains("demethyl") => matches!(h, "2-demethyl" | "3-demethyl") || h.starts_with("o2-") && h.ends_with("-2-demethyl") || h.starts_with("o3-") && h.ends_with("-3-demethyl"),
            _ if colchicine => h.is_empty() || h.starts_with(|c: char| c.is_ascii_digit()) && !h.contains("oyl"),
            _ => !(h.contains("4alpha-") || h.contains("4beta-")) && !(oh.is_empty() && w.ends_with("ariciresinol") && !h.is_empty()),
        };
        let t = tail.to_ascii_lowercase();
        // 配糖体は OH のある位置だけ (`-3alpha-O-…` は炭素の別の番号)
        let at = t.trim_start_matches([' ', '-']);
        let at = at.split(|c: char| !(c.is_ascii_digit() || c == '\'')).next().unwrap_or("");
        let on_head = h.starts_with(&format!("{at}-hydroxy")) || h.contains("demethyl") && h.contains(&format!("{at}-"));
        let sugar = sugar_word(&t) && !at.is_empty() && !(oh.contains(&at) || on_head);
        if !free || sugar || t.starts_with(", ") {
            return Reading::Unplaced;
        }
        if colchicine && (tail.is_empty() || sugar_word(&t)) && !head.starts_with("(-)-") {
            return Reading::AsIs;
        }
    }
    // 符号: カテキンは (+)、エピカテキンは (-) が天然型 (既定)
    let lignan = SIGNS.iter().find(|x| x.0 == w).map(|x| x.1);
    if w.ends_with("catechin") || w.ends_with("afzelechin") || lignan.is_some() {
        for (sign, plus) in [("(+)-", true), ("(-)-", false)] {
            if let Some(r) = head.strip_prefix(sign).or_else(|| head.strip_prefix(&sign[..3])) {
                let r = r.trim_start();
                if lignan.map_or(plus == w.starts_with("epi"), |natural| plus != natural) {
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
    // 二重結合は E (`cis-curcumin` などの記述があれば触らない)
    let ez = match w {
        "curcumin" | "demethoxycurcumin" | "bisdemethoxycurcumin" => "(1E,6E)-",
        "isoliquiritigenin" => "trans-",
        "andrographolide" => "(12E)-",
        _ => "",
    };
    if !ez.is_empty() && !["cis", "trans", "e)-", "z)-"].iter().any(|x| low.contains(x)) {
        head = format!("{ez}{head}");
        changed = true;
    }
    let bare = head.strip_prefix(ez).unwrap_or(&head).to_string();
    if strict {
        let d = tail.strip_prefix("-d").is_some_and(|t| t.starts_with(|c: char| c.is_ascii_digit()));
        let h = bare.to_ascii_lowercase();
        // 位置のない重水素、`Di-(tert-butyldimethylsilyl)`、`3,4-difluorobenzylidene-` (数字は基の中の位置)
        let fresh = w.ends_with("curcumin") || w.starts_with("phlor");
        // (天然のアルテミシニンは (+))
        let mirror = w == "artemisinin" && h.starts_with("(-)");
        if mirror || d && fresh || h.starts_with("di-(") || h.trim_end_matches(['-', ' ']).ends_with("benzylidene") || fresh && h.ends_with(") ") {
            return Reading::Unplaced;
        }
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
        // OH が 1 つだけ: `Arctigenin hexanoate`
        if let ([l], true, Some(acyl)) = (oh, t == first && head.is_empty() && (n == 1 || first.contains("ano")), first.strip_suffix("ate")) {
            let acyl = match acyl {
                "palmit" | "stear" | "laur" | "myrist" | "ole" => format!("{acyl}oyl"),
                "propion" | "acet" | "butyr" => format!("{acyl}yl"),
                a if a.ends_with("ano") => format!("{a}yl"),
                a if a.ends_with("nicotin") || a.ends_with("picolin") => format!("{a}oyl"),
                _ => return Reading::Unplaced,
            };
            return Reading::Respelled(format!("O{l}-{acyl}{parent}"));
        }
        if n != oh.len() || !matches!(word, "acetate" | "benzoate" | "methyl" | "ethyl") {
            return Reading::Unplaced;
        }
    }
    if strict && t.starts_with('(') && tail.starts_with(' ') {
        return Reading::Unplaced;
    }
    if let Some(p) = tail.strip_prefix([' ', '-']).and_then(|t| located_words(&t.to_ascii_lowercase(), oh)).filter(|_| head.trim_end_matches('-').is_empty() || bare.is_empty() || head == "trans-") {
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
                let group = (["nitro", "amino", "fluoro", "chloro", "bromo", "iodo", "azido", "deoxy"].iter().any(|g| word.starts_with(g)) && !word.contains("benz")) || (word.ends_with("yl") && !ON_OXYGEN.contains(&word) && !word.ends_with("osyl")) || (r.starts_with('(') && h.ends_with(')'));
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
        let k = b.after_last(|c: char| !c.is_ascii_alphabetic());
        let word = &b[k..];
        let located = b[..k].strip_suffix('-').map(|p| {
            let s = p.after_last(|c: char| !(c.is_ascii_digit() || c == '\'' || c == ','));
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
            _ if strict && n == oh.len() && ON_OXYGEN.contains(&group) && matches!(&b[..k], "" | "trans-" | "(1e,6e)-") => {
                let os = oh.iter().map(|x| format!("O{x}")).collect::<Vec<_>>().join(",");
                let word = word.replace("methoxy", "methyl").replace("ethoxy", "ethyl").replace("benzyloxy", "benzyl").replace("acetoxy", "acetyl");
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

/// `fucosterol methyl ether` がステロールとジメチルエーテルの混合物に読まれている
pub(crate) fn stray_ether(name: &str, r: &crate::ParseResult) -> bool {
    let low = name.to_ascii_lowercase();
    let small = |c: &crate::structure::Component| c.atoms.iter().all(|x| matches!(x.element.as_str(), "C" | "O" | "H")) && c.atoms.iter().filter(|x| x.element != "H").count() == 3 && c.atoms.iter().filter(|x| x.element == "O" && x.hydrogens == 0).count() == 1;
    low.ends_with("sterol methyl ether") && r.structure.components.len() == 2 && small(&r.structure.components[1])
}

/// `testosterone sulfate triethylamine salt` → (`testosterone sulfate`, `triethylamine`)
pub(crate) fn sulfate_amine_salt(name: &str) -> Option<(&str, &str)> {
    let low = name.to_ascii_lowercase();
    let base = low.strip_suffix(" triethylamine salt").filter(|b| b.ends_with(" sulfate") && b.matches(' ').count() == 1 && !b.contains(';'))?;
    Some((&name[..base.len()], "triethylamine"))
}

/// `cholesterol sulfate`, `phenol sulfate`: 窒素がなく OH が 1 つの化合物の硫酸エステル (アミンのアルコールでは塩)
pub(crate) fn sulfate_ester(name: &str, r: &crate::ParseResult) -> Option<String> {
    let low = name.to_ascii_lowercase();
    let base = [" sulfate", " sulphate"].iter().find_map(|w| low.strip_suffix(w)).filter(|b| !b.ends_with(" hydrogen") && !b.contains([';', ' ']))?;
    // 系統名の `tetradecan-1-ol sulfate` は硫酸との組のまま (PubChem もそう登録している)
    let stem = base.strip_suffix("ol").or_else(|| base.strip_suffix("one")).unwrap_or(base).trim_end_matches("alpha").trim_end_matches("beta");
    if base.ends_with("ethanol") || base.ends_with("dione") || stem.ends_with('-') || stem.ends_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let [a, b] = &r.structure.components[..] else { return None };
    let is_acid = |c: &crate::structure::Component| c.atoms.len() == 5 && c.atoms.iter().any(|x| x.element == "S") && c.atoms.iter().filter(|x| x.element == "O").count() == 4;
    if !is_acid(b) || b.charge() != 0 || a.charge() != 0 || a.count != 1 || b.count != 1 {
        return None;
    }
    let oh = a.atoms.iter().filter(|x| x.element == "O" && x.hydrogens == 1).count();
    (oh == 1 && a.atoms.iter().all(|x| matches!(x.element.as_str(), "C" | "H" | "O" | "F" | "Cl" | "Br" | "I"))).then(|| format!("{} hydrogen sulfate", &name[..base.len()]))
}
