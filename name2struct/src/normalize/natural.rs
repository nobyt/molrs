//! 天然物の母体: ステロイド・テルペン・アルカロイド・フラボノイド。

use super::Normalized;
use super::rewrite::{Piece, assemble};

/// ステロイドと同じ扱いの骨格の母体 (テルペノイド)。語幹の部分一致で見る
pub(super) const TERPENE_STEMS: &[&str] = &[
    "abiet", "podocarp", "pimar", "labd", "drim", "eudesm", "eremophil", "germacr", "guaian", "guai-", "guaia-", "cycloart", "cucurbit", "trichothec", "lanost", "dammar", "kaur", "olean",
    "ursan", "urs-", "lupan", "lup-", "hopan", "hop-", "spirost", "furost", "tax-", "taxa-", "taxan",
];

/// ステロイドの慣用名を系統名にする (立体はステロイドの記述子で書き、後で前にまとめる)。
const STEROID_TRIVIAL: &[(&str, &str)] = &[
    ("dehydroepiandrosterone", "3beta-hydroxyandrost-5-en-17-one"),
    // ジテルペン (長い名前を先に)
    ("dehydroabietic acid", "abieta-8,11,13-trien-18-oic acid"),
    ("neoabietic acid", "abieta-8(14),13(15)-dien-18-oic acid"),
    ("levopimaric acid", "abieta-8(14),12-dien-18-oic acid"),
    ("palustric acid", "abieta-8,13-dien-18-oic acid"),
    ("abietic acid", "abieta-7,13-dien-18-oic acid"),
    ("sandaracopimaric acid", "isopimara-8(14),15-dien-18-oic acid"),
    ("isopimaric acid", "isopimara-7,15-dien-18-oic acid"),
    ("pimaric acid", "pimara-8(14),15-dien-18-oic acid"),
    ("podocarpic acid", "12-hydroxypodocarpa-8,11,13-trien-16-oic acid"),
    ("dehydroabietylamine", "abieta-8,11,13-trien-18-amine"),
    ("cycloartenol", "cycloart-24-en-3beta-ol"),
    ("sclareol", "labd-14-ene-8,13-diol"),
    // ステロール
    ("brassicasterol", "(22E)-ergosta-5,22-dien-3beta-ol"),
    ("campesterol", "(24R)-ergost-5-en-3beta-ol"),
    ("ergosterol", "(22E)-ergosta-5,7,22-trien-3beta-ol"),
    ("stigmasterol", "(22E)-stigmasta-5,22-dien-3beta-ol"),
    ("beta-sitosterol", "stigmast-5-en-3beta-ol"),
    ("sitosterol", "stigmast-5-en-3beta-ol"),
    // 五環性トリテルペン
    ("oleanolic acid", "3beta-hydroxyolean-12-en-28-oic acid"),
    ("ursolic acid", "3beta-hydroxyurs-12-en-28-oic acid"),
    ("betulinic acid", "3beta-hydroxylup-20(29)-en-28-oic acid"),
    ("maslinic acid", "2alpha,3beta-dihydroxyolean-12-en-28-oic acid"),
    ("corosolic acid", "2alpha,3beta-dihydroxyurs-12-en-28-oic acid"),
    ("asiatic acid", "2alpha,3beta,23-trihydroxyurs-12-en-28-oic acid"),
    ("hederagenin", "3beta,23-dihydroxyolean-12-en-28-oic acid"),
    ("glycyrrhetinic acid", "3beta-hydroxy-11-oxoolean-12-en-30-oic acid"),
    ("betulin", "lup-20(29)-ene-3beta,28-diol"),
    ("lupeol", "lup-20(29)-en-3beta-ol"),
    ("beta-amyrin", "olean-12-en-3beta-ol"),
    ("alpha-amyrin", "urs-12-en-3beta-ol"),
    ("epiandrosterone", "3beta-hydroxy-5alpha-androstan-17-one"),
    ("androsterone", "3alpha-hydroxy-5alpha-androstan-17-one"),
    ("androstenedione", "androst-4-ene-3,17-dione"),
    ("testosterone", "17beta-hydroxyandrost-4-en-3-one"),
    ("estradiol", "estra-1,3,5(10)-triene-3,17beta-diol"),
    ("oestradiol", "estra-1,3,5(10)-triene-3,17beta-diol"),
    ("estriol", "estra-1,3,5(10)-triene-3,16alpha,17beta-triol"),
    ("estrone", "3-hydroxyestra-1,3,5(10)-trien-17-one"),
    ("oestrone", "3-hydroxyestra-1,3,5(10)-trien-17-one"),
    ("cholestanol", "5alpha-cholestan-3beta-ol"),
    ("cholesterol", "cholest-5-en-3beta-ol"),
    ("pregnenolone", "3beta-hydroxypregn-5-en-20-one"),
    ("progesterone", "pregn-4-ene-3,20-dione"),
    ("hydrocortisone", "11beta,17,21-trihydroxypregn-4-ene-3,20-dione"),
    ("cortisol", "11beta,17,21-trihydroxypregn-4-ene-3,20-dione"),
    ("cortisone", "17,21-dihydroxypregn-4-ene-3,11,20-trione"),
    ("corticosterone", "11beta,21-dihydroxypregn-4-ene-3,20-dione"),
    ("prednisolone", "11beta,17,21-trihydroxypregna-1,4-diene-3,20-dione"),
    ("prednisone", "17,21-dihydroxypregna-1,4-diene-3,11,20-trione"),
    ("dexamethasone", "9-fluoro-11beta,17,21-trihydroxy-16alpha-methylpregna-1,4-diene-3,20-dione"),
];

pub(super) fn steroid_trivial(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    // `oleanolic acid` の陰イオン・エステルの語 (`methyl oleanolate`): `-oic acid` を `-oate` にする
    let ates: Vec<(String, String)> = STEROID_TRIVIAL
        .iter()
        .filter_map(|(name, sys)| Some((format!("{}ate", name.strip_suffix("ic acid")?), format!("{}ate", sys.strip_suffix("ic acid")?))))
        .collect();
    let all = STEROID_TRIVIAL.iter().map(|&(a, b)| (a, b)).chain(ates.iter().map(|(a, b)| (a.as_str(), b.as_str())));
    for (name, sys) in all {
        let Some(i) = lc.find(name) else { continue };
        let e = i + name.len();
        // 語の終わり (`estradiol 3-methyl ether`, `cholesteryl` は別)
        if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        // `beta-estradiol`, `17beta-estradiol`: 慣用名の立体の重複
        let mut st = i;
        for pre in ["17beta-", "17-beta-", "beta-", "17b-", "d-"] {
            if lc[..i].ends_with(pre) && (i == pre.len() || !lc.as_bytes()[i - pre.len() - 1].is_ascii_alphanumeric()) {
                st = i - pre.len();
            }
        }
        // 前に接頭語が続く (`2-ethoxyestradiol`, `1-methoxyestrone`): 系統名が数字で始まればハイフンを入れる
        let glue = st > 0 && lc.as_bytes()[st - 1].is_ascii_alphabetic() && sys.starts_with(|c: char| c.is_ascii_digit());
        let lit = if glue { format!("-{sys}") } else { sys.to_string() };
        return n.replaced(st..e, &lit);
    }
    n
}

/// ステロイドの `X 3-methyl ether`, `X trimethylsilyl ether`: O の位置の接頭語にする (`O3-methyl-X`)。
pub(super) fn steroid_ether_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(body) = t.strip_suffix(" ether") else { return n };
    let Some(sp) = body.rfind(' ') else { return n };
    let (base, word) = (&body[..sp], &body[sp + 1..]);
    let lc = base.to_ascii_lowercase();
    if base.contains(' ') || !["estr", "gona", "androst", "pregn", "cholest", "cholan", "ergost", "stigmast"].iter().chain(TERPENE_STEMS).any(|x| lc.contains(x)) || !(lc.ends_with("ol") || lc.ends_with("one")) {
        return n;
    }
    let (loc, alkyl) = match word.split_once('-') {
        Some((l, a)) if !l.is_empty() && l.chars().all(|c| c.is_ascii_digit()) => (l.to_string(), a),
        _ => ("3".to_string(), word),
    };
    // `diol, dimethyl ether` (両方の O) は既存の読みに任せる
    if alkyl.is_empty() || !alkyl.ends_with("yl") || ["di", "bis", "tri"].iter().any(|m| alkyl.starts_with(m) && !alkyl.starts_with("dimethyl(")) && !word.contains('-') {
        return n;
    }
    let pre = format!("O{loc}-({alkyl})-");
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

const FLAVONOIDS: [&str; 14] = ["chrysin", "apigenin", "luteolin", "kaempferol", "quercetin", "myricetin", "galangin", "fisetin", "baicalein", "quercetagetin", "gossypetin", "morin", "genistein", "daidzein"];

/// フラボノイドの配糖体の語 `Apigenin 7-methyl ether 4'-glucoside`, `Quercetin 3,7-diglucoside`,
/// `Myricetin 7-rhamnoside-3'-xyloside`: O-グリコシルの接頭語にする。糖は PubChem の既定
/// (β-D-gluco/galacto/xylopyranosyl, α-L-rhamnopyranosyl, β-D-glucopyranuronosyl) を系統名と CIP で書く。
pub(super) fn flavonoid_glycoside_word(n: Normalized) -> Normalized {
    const SUGARS: [(&str, &str); 5] = [
        ("glucoside", "(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("galactoside", "(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("rhamnoside", "(2S,3R,4R,5R,6S)-3,4,5-trihydroxy-6-methyloxan-2-yl"),
        ("xyloside", "(2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl"),
        ("glucuronide", "(2S,3R,4S,5S,6S)-6-carboxy-3,4,5-trihydroxyoxan-2-yl"),
    ];
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let (base, word) = (&t[..sp], &t[sp + 1..]);
    let head = base.split(' ').next().unwrap_or("").to_ascii_lowercase();
    let rest = &base[head.len()..];
    // 母体は 1 語、続いてよいのは ` 7-methyl ether` だけ
    if !FLAVONOIDS.iter().any(|x| head.ends_with(x)) || !(rest.is_empty() || rest.ends_with(" ether") && rest.matches(' ').count() == 2) {
        return n;
    }
    let lw = word.to_ascii_lowercase();
    let mut pre = String::new();
    let mut q = 0usize;
    while q < lw.len() {
        // ロカント
        let st = q;
        while q < lw.len() && (lw.as_bytes()[q].is_ascii_digit() || matches!(lw.as_bytes()[q], b'\'' | b',')) {
            q += 1;
        }
        let locs: Vec<&str> = word[st..q].split(',').collect();
        if q == st || lw.as_bytes().get(q) != Some(&b'-') || !locs.iter().all(|l| !l.is_empty() && !l.starts_with('\'') && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit())) {
            return n;
        }
        q += 1;
        if lw[q..].starts_with("o-") {
            q += 2;
        }
        let mult = match locs.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return n,
        };
        if !lw[q..].starts_with(mult) {
            return n;
        }
        q += mult.len();
        let Some(&(name, sys)) = SUGARS.iter().find(|(nm, _)| lw[q..].starts_with(nm)) else { return n };
        q += name.len();
        if q < lw.len() {
            if lw.as_bytes()[q] != b'-' {
                return n;
            }
            q += 1;
        }
        let ol = locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(",");
        let m = match locs.len() {
            1 => "",
            2 => "bis",
            _ => "tris",
        };
        pre.push_str(&format!("{ol}-{m}[{sys}]-"));
    }
    if pre.is_empty() {
        return n;
    }
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

/// フラボノイドの `luteolin 7-methyl ether`, `quercetin 3,4'-dimethyl ether`: O の位置の接頭語にする
/// (`O7-methylluteolin`, `O3,O4'-dimethylquercetin`)。
pub(super) fn flavonoid_ether_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(body) = t.strip_suffix(" ether") else { return n };
    let Some(sp) = body.rfind(' ') else { return n };
    let (base, word) = (&body[..sp], &body[sp + 1..]);
    let lc = base.to_ascii_lowercase();
    if base.contains(' ') || !FLAVONOIDS.iter().any(|x| lc.ends_with(x)) {
        return n;
    }
    let Some((locs, alkyl)) = word.split_once('-') else { return n };
    let locs: Vec<&str> = locs.split(',').collect();
    if !locs.iter().all(|l| !l.is_empty() && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit()) && !l.starts_with('\'')) {
        return n;
    }
    let mult = match locs.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        _ => return n,
    };
    let alkyl = alkyl.to_ascii_lowercase();
    let Some(r) = alkyl.strip_prefix(mult) else { return n };
    if !["methyl", "ethyl", "propyl", "butyl", "benzyl", "acetyl"].contains(&r) {
        return n;
    }
    let pre = format!("{}-{alkyl}-", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

/// PubChem のヨヒンバン (mancude, 別の番号): `...-dodecahydroyohimban`, `decahydro-1H-yohimban`, `2H-yohimban-13-ium`
/// → `yohimban-pc`。`16,17-didehydroyohimban` (CAS の飽和の母体) はそのまま
pub(super) fn pubchem_yohimban(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("yohimban") else { return n };
    if lo[k..].starts_with("yohimban-pc") {
        return n;
    }
    let before = &lo[..k];
    let hydro = before.ends_with("hydro") && !before.ends_with("dehydro");
    let ind_h = before.ends_with("h-") && before[..before.len() - 2].ends_with(|c: char| c.is_ascii_digit());
    if !hydro && !ind_h {
        return n;
    }
    let e = k + "yohimban".len();
    n.inserted(e, "-pc")
}

/// aporphine は 6-メチル (N-メチル) を含む: `2-methoxy-N-methylaporphine` の `N-methyl` は母体のもの。
/// N (6 位) の別の置換基 (`6-formyl-...aporphine`, `N-propylaporphine`) は noraporphine の置換基
pub(super) fn aporphine_n_substituent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("aporphin") else { return n };
    if lo[..k].ends_with("nor") {
        return n;
    }
    let b = lo.as_bytes();
    let site = (0..k).find(|&j| {
        (lo[j..].starts_with("n-") || lo[j..].starts_with("6-"))
            && (j == 0 || matches!(b[j - 1], b'-' | b'(' | b' '))
            && lo[j + 2..].starts_with(|c: char| c.is_ascii_alphabetic() || c == '(')
            && !lo[j + 2..].starts_with("n-")
    });
    let Some(j) = site else { return n };
    let me = j + 2 + "methyl".len();
    if lo[j + 2..].starts_with("methyl") && !lo[me..].starts_with(|c: char| c.is_ascii_alphabetic()) {
        // `N-methyl` を除く (後のハイフンも)
        let e = if lo[me..].starts_with('-') { me + 1 } else { me };
        let s0 = if e == me && j > 0 && b[j - 1] == b'-' { j - 1 } else { j };
        return n.removed(s0..e);
    }
    n.inserted(k, "nor")
}

/// ロカントのない `pinanediol` (ボロン酸のエステルの (+)-pinanediol) は pinane-2,3-diol
pub(super) fn bare_pinanediol(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(k) = lo.find("pinanediol") else { return n };
    // (`2,3-pinanediol` はそのまま。立体の部分 `(1S,...)-` の後は置き換える)
    let b = lo.as_bytes();
    if k > 0 && (b[k - 1].is_ascii_lowercase() || b[k - 1] == b'-' && !(k >= 2 && b[k - 2] == b')')) {
        return n;
    }
    let e = k + "pinanediol".len();
    n.replaced(k..e, "pinane-2,3-diol")
}
