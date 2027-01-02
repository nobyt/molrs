//! PubChem の一部の登録名はハイフン・カンマ・空白が全部抜けている
//! (`3(4Bromophenyl)1(4methoxybenzyl)1methylurea`, `13Dimethyl7phenacyl8sulfanylidene9hpurine26dione`)。
//! 読めなかったときだけ、ロカントの区切りを推定して戻した名前の候補を作る。
//!
//! - 倍数接頭語 (di, tri, ..., bis) の前の数字列は、その数のロカントに分ける (`123788ahexahydro` = 1,2,3,7,8,8a)。
//! - 複素環の名前 (`13thiazol`, `134oxadiazol`) の前の 1 桁ずつの昇順の数字列も分ける。
//! - 数字の後の `h` は指示水素 (`4hpyridine` = 4H-pyridine)、`2(1H)one` は付加水素。
//! - 括弧の中の数字だけ (`(124)triazolo`) は `[1,2,4]`、`(32e)` は縮合記述子 `[3,2-e]`、`(2R3R)` は立体記述子。
//! - 元素ロカント `N(`、`Nn` (= N,N)、`chloron(` (= chloro-N-()。

const MULTIPLIERS: &[(&str, usize)] = &[
    ("tetrakis", 4),
    ("tris", 3),
    ("bis", 2),
    ("tetra", 4),
    ("penta", 5),
    ("hexa", 6),
    ("hepta", 7),
    ("octa", 8),
    ("nona", 9),
    ("deca", 10),
    ("tri", 3),
    ("di", 2),
];

/// 1 桁ずつのロカントを取る複素環の名前の頭
const HETERO_RINGS: &[&str] = &[
    "thiazol", "oxazol", "dioxol", "oxathiol", "oxadiazol", "thiadiazol", "triazol", "tetrazol", "triazin", "oxazin", "thiazin", "dioxan", "dioxin", "dioxep", "benzodioxol", "benzoxazol", "benzothiazol", "benzodioxin", "benzodioxan", "benzoxazin", "benzothiazin", "benzodiazepin", "diazepin", "benzoxadiazol", "benzothiadiazol", "benzisoxazol", "benzisothiazol", "oxazinan", "thiazinan", "oxazolidin", "thiazolidin", "imidazolidin", "diazinan", "naphthyridin", "dithiol", "dithian", "oxathian", "benzoxathiol", "benzoxazepin", "benzothiazepin", "benzothiadiazin", "benzoxadiazin", "benzotriazin", "benzotriazol", "benzodithiol", "benzoselenadiazol", "selenadiazol", "oxazepan", "diazepan", "thiazepan", "oxazepin", "thiazepin", "triazinan", "thiadiazin", "oxadiazin", "triazolidin", "oxathiolan", "dithiolan", "benzodioxepin", "diazaspiro", "oxazaspiro", "oxadiazolidin", "diazabicyclo", "dioxa", "diaza", "dithia",
];

/// 元素ロカント N の後に来るアルキル・アシルの頭 (`dimethoxynmethylsulfonyl`)
const N_ALKYL: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "benzyl", "phenyl", "acetyl", "allyl", "cyclohexyl", "cyclopropyl", "cyclopentyl", "isopropyl", "hydroxy", "methoxy", "propan", "butan", "ptolyl", "mtolyl", "otolyl", "pyridin", "furan", "thiophen", "naphthalen", "benzoyl", "tertbutyl", "adamantan", "phenethyl", "pentyl", "hexyl", "heptyl", "octyl", "benzhydryl", "pentan", "hexan", "heptan", "octan", "prop2", "but2", "but3", "naphthyl", "cycloheptyl", "cyclooctyl", "cyclobutyl", "isobutyl", "secbutyl", "isopentyl", "isoamyl", "pyrimidin", "pyridyl", "pyrazin", "quinolin", "oxolan", "thiazol", "thiophen", "furfuryl", "bicyclo", "anilino", "amino", "nitro", "fluoro", "chloro", "trifluoro", "morpholin", "piperidin"];

/// 2 つのロカントを取る橋の接頭語 (`910ethenoanthracene` = 9,10-etheno)
const BRIDGES: &[&str] = &["etheno", "ethano", "methano", "epoxy", "epithio", "benzeno", "propano", "butano", "epimino", "epidioxy"];

/// エステルのアルキルの語 (`Ethyl5acetyl...carboxylate` = ethyl 5-acetyl-...)
const ESTER_ALKYLS: &[&str] = &["dimethyl", "diethyl", "dipropyl", "dibutyl", "dibenzyl", "methyl", "ethyl", "propyl", "isopropyl", "butyl", "benzyl", "phenyl", "allyl", "tertbutyl"];

fn starts(lc: &[char], i: usize, w: &str) -> bool {
    w.chars().enumerate().all(|(j, c)| lc.get(i + j) == Some(&c))
}

fn multiplier_at(lc: &[char], i: usize) -> Option<usize> {
    MULTIPLIERS.iter().find(|(w, _)| starts(lc, i, w)).map(|(_, n)| *n)
}

/// 数字列 (途中に a-c の文字を含みうる, `4a5`) を n 個のロカントに分ける。値が昇順 (同じ値も可) になる分け方。
fn split_locants(units: &[(String, Option<char>)], n: usize) -> Option<Vec<String>> {
    if units.len() == n {
        return Some(units.iter().map(|(d, l)| format!("{}{}", d, l.map(String::from).unwrap_or_default())).collect());
    }
    if units.len() < n {
        return None;
    }
    // 文字の付かない隣り合う数字を合わせて 2 桁にする (`891011` = 8,9,10,11)
    fn go(units: &[(String, Option<char>)], n: usize, prev: u32, acc: &mut Vec<String>) -> bool {
        if units.is_empty() {
            return acc.len() == n;
        }
        if acc.len() >= n {
            return false;
        }
        let (d, l) = &units[0];
        // 1 桁
        let v: u32 = d.parse().unwrap_or(0);
        if v >= prev || l.is_some() {
            acc.push(format!("{}{}", d, l.map(String::from).unwrap_or_default()));
            if go(&units[1..], n, v, acc) {
                return true;
            }
            acc.pop();
        }
        // 2 桁
        if l.is_none() && units.len() >= 2 && d != "0" {
            let (d2, l2) = &units[1];
            let v2: u32 = format!("{d}{d2}").parse().unwrap_or(0);
            if v2 >= prev && v2 <= 40 {
                acc.push(format!("{d}{d2}{}", l2.map(String::from).unwrap_or_default()));
                if go(&units[2..], n, v2, acc) {
                    return true;
                }
                acc.pop();
            }
        }
        false
    }
    let mut acc = Vec::new();
    go(units, n, 0, &mut acc).then_some(acc)
}

/// 括弧の中身の特別な形。置き換える文字列を返す。
fn paren_content(c: &[char], next: Option<char>) -> Option<String> {
    let s: String = c.iter().collect();
    if s.is_empty() {
        return None;
    }
    // 立体 `(2R3R)`, `(8S8aS)`, `(1E2Z)`
    let mut parts = Vec::new();
    let mut k = 0;
    let mut ok = true;
    while k < c.len() {
        let st = k;
        while k < c.len() && c[k].is_ascii_digit() {
            k += 1;
        }
        if k > st && k < c.len() && c[k].is_ascii_lowercase() && "abc".contains(c[k]) && k + 1 < c.len() && "RSEZ".contains(c[k + 1]) {
            k += 1;
        }
        if k < c.len() && ("RSEZ".contains(c[k]) || k > st && "rs".contains(c[k]) && c.get(k + 1).is_none_or(|x| x.is_ascii_digit())) {
            k += 1;
            parts.push(c[st..k].iter().collect::<String>());
        } else {
            ok = false;
            break;
        }
    }
    if ok && !parts.is_empty() {
        return Some(format!("({})", parts.join(",")));
    }
    // von Baeyer の記述子の点が抜けた形 `(6650~27~0~914~0~1519~)` = [6.6.5.0~2,7~.0~9,14~.0~15,19~]
    if s.contains('~') && next.is_some_and(|x| x.is_ascii_alphabetic()) {
        if let Some(v) = von_baeyer_squashed(&s) {
            return Some(v);
        }
    }
    // 付加水素がいくつか `(1H5H)`, `(5H6aH)` = (1H,5H)
    {
        let mut hs = Vec::new();
        let mut k = 0;
        while k < c.len() {
            let d0 = k;
            while k < c.len() && c[k].is_ascii_digit() {
                k += 1;
            }
            if k > d0 && k + 1 < c.len() && matches!(c[k], 'a'..='d') && matches!(c[k + 1], 'H' | 'h') {
                k += 1;
            }
            if k == d0 || k >= c.len() || !matches!(c[k], 'H' | 'h') {
                hs.clear();
                break;
            }
            hs.push(format!("{}H", c[d0..k].iter().collect::<String>()));
            k += 1;
        }
        if hs.len() >= 2 {
            return Some(format!("({})", hs.join(",")));
        }
    }
    // 付加水素 `(1H)` / 同位体 `(13C)` はそのまま
    if c.len() >= 2 && c[..c.len() - 1].iter().all(|x| x.is_ascii_digit()) && matches!(c[c.len() - 1], 'H' | 'h') {
        return Some(format!("({}H)", c[..c.len() - 1].iter().collect::<String>()));
    }
    // `(124)triazolo` = [1,2,4]
    let next_letter = next.is_some_and(|x| x.is_ascii_alphabetic());
    // (縮合記述子が続く `isochromeno(34F)(13)benzoxazine`: 次が `(` でもよい)
    let next_fusion = next_letter || next == Some('(');
    // `pyrido(4345)thieno` = [4',3':4,5] (プライムとコロンの抜けた付加成分側のロカント)
    if c.len() == 4 && c.iter().all(|x| x.is_ascii_digit()) && next_fusion {
        return Some(format!("[{}',{}':{},{}]", c[0], c[1], c[2], c[3]));
    }
    // (`(1)benzothieno` = [1]: 1 桁も)
    if !c.is_empty() && c.iter().all(|x| x.is_ascii_digit()) && (c.len() >= 2 && next_fusion || c.len() == 1 && next_letter) {
        return Some(format!("[{}]", c.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")));
    }
    // `(32e)thieno`, `(43c)pyrimidine` = [3,2-e]
    if c.len() >= 3 && c[..c.len() - 1].iter().all(|x| x.is_ascii_digit()) && c[c.len() - 1].is_ascii_alphabetic() && next_fusion {
        let d: Vec<String> = c[..c.len() - 1].iter().map(|x| x.to_string()).collect();
        return Some(format!("[{}-{}]", d.join(","), c[c.len() - 1].to_ascii_lowercase()));
    }
    // `benzoxepino(432cd)indole` = [4,3,2-cd]
    let nd = c.iter().take_while(|x| x.is_ascii_digit()).count();
    if (2..=3).contains(&nd) && (c.len() == nd + 2 || nd == 3 && c.len() == 6) && c[nd..].iter().all(|x| x.is_ascii_alphabetic()) && next_fusion {
        let d: Vec<String> = c[..nd].iter().map(|x| x.to_string()).collect();
        return Some(format!("[{}-{}]", d.join(","), s[nd..].to_ascii_lowercase()));
    }
    // `dipyrido(12a23d)pyrimidine` = [1,2-a:2',3'-d]
    if c.len() == 6 && c[0].is_ascii_digit() && c[1].is_ascii_digit() && c[2].is_ascii_alphabetic() && c[3].is_ascii_digit() && c[4].is_ascii_digit() && c[5].is_ascii_alphabetic() && next_fusion {
        return Some(format!("[{},{}-{}:{}',{}'-{}]", c[0], c[1], c[2].to_ascii_lowercase(), c[3], c[4], c[5].to_ascii_lowercase()));
    }
    // `benzo(DE)isoquinoline`, `(b)`, `(cd)`
    if c.len() <= 3 && c.iter().all(|x| x.is_ascii_alphabetic()) && next_letter && !s.eq_ignore_ascii_case("nh") {
        return Some(fusion_letters(&s));
    }
    None
}

/// `(b)` = [b]、`(de)` = [de] (peri 縮合)、`dibenzo(bd)furan` = [b,d] (隣り合わない 2 辺)
fn fusion_letters(s: &str) -> String {
    let l = s.to_ascii_lowercase();
    let b = l.as_bytes();
    if b.len() == 2 && b[1] > b[0] + 1 {
        return format!("[{},{}]", b[0] as char, b[1] as char);
    }
    format!("[{l}]")
}

/// `6650~27~0~914~0~1519~`: 主環の 3 つの橋と 2 次の橋の長さは 1 桁、上付きの 2 つのロカントは昇順で原子数以下になる分け方
fn von_baeyer_squashed(s: &str) -> Option<String> {
    let t: Vec<&str> = s.split('~').collect();
    if t.len() < 3 || !t.last()?.is_empty() || t.iter().any(|x| !x.bytes().all(|c| c.is_ascii_digit())) {
        return None;
    }
    // t[0] = 主環の 3 つ + 最初の 2 次の橋, 以降 (上付き, 2 次の橋) の繰り返し, 最後は上付き
    let head = t[0].as_bytes();
    if head.len() != 4 || t.len() % 2 != 1 {
        return None;
    }
    let main: Vec<usize> = head[..3].iter().map(|c| (c - b'0') as usize).collect();
    let mut sec: Vec<usize> = vec![(head[3] - b'0') as usize];
    let mut sup: Vec<&str> = Vec::new();
    for (k, x) in t[1..t.len() - 1].iter().enumerate() {
        if k % 2 == 0 {
            sup.push(x);
        } else {
            if x.len() != 1 {
                return None;
            }
            sec.push(x.parse().ok()?);
        }
    }
    if sup.len() != sec.len() {
        return None;
    }
    let total: usize = main.iter().sum::<usize>() + sec.iter().sum::<usize>() + 2;
    let mut parts: Vec<String> = vec![main.iter().map(|m| m.to_string()).collect::<Vec<_>>().join(".")];
    for (b, x) in sec.iter().zip(&sup) {
        // 昇順で原子数以下になる分け方がただ 1 つ
        let splits: Vec<(usize, usize)> = (1..x.len())
            .filter(|&k| !x[k..].starts_with('0'))
            .filter_map(|k| Some((x[..k].parse::<usize>().ok()?, x[k..].parse::<usize>().ok()?)))
            .filter(|&(a, c)| a >= 1 && a < c && c <= total)
            .collect();
        let [(a, c)] = splits[..] else { return None };
        parts.push(format!("{b}~{a},{c}~"));
    }
    Some(format!("[{}]", parts.join(".")))
}

/// ハイフンの抜けた名前なら、区切りを戻した候補を返す。
pub fn candidates(name: &str) -> Vec<String> {
    if name.contains(['-', ',', ' ', ';', '\'']) || !name.is_ascii() {
        return Vec::new();
    }
    let b = name.as_bytes();
    let glued = b.windows(2).any(|w| (w[0].is_ascii_alphabetic() && w[1].is_ascii_digit()) || (w[0].is_ascii_digit() && w[1].is_ascii_alphabetic()) || (w[0] == b')' && w[1].is_ascii_digit()))
        // `2((4(acetylamino)benzoyl)amino)benzoicacid`: 番号の後がどれも括弧
        || b.first().is_some_and(u8::is_ascii_digit) && b.get(1) == Some(&b'(');
    if !glued || name.len() < 8 {
        return Vec::new();
    }
    let mut t = name.to_string();
    // 末尾の注記 `(nonpreferredname)`
    if let Some(k) = t.to_ascii_lowercase().rfind("(nonpreferredname)") {
        if k + 18 == t.len() {
            t.truncate(k);
        }
    }
    // `carboxylicacid`, `benzoicacid`
    for (f, r) in [("icacid", "ic acid"), ("icAcid", "ic acid"), ("betacarbolin", "beta-carbolin"), ("alphacarbolin", "alpha-carbolin"), ("gammacarbolin", "gamma-carbolin")] {
        if let Some(k) = t.rfind(f) {
            t = format!("{}{}{}", &t[..k], r, &t[k + f.len()..]);
        }
    }
    // `…carboxylicacidethylester`, `…aceticacid(4fluorobenzylidene)hydrazide`
    if let Some(k) = t.find("ic acid").map(|k| k + 7).filter(|&k| k < t.len()) {
        let rest = t[k..].to_ascii_lowercase();
        let rest = rest.strip_suffix("ester").unwrap_or(&rest);
        if ESTER_ALKYLS.contains(&rest) || rest == "tertbutyl" {
            t = format!("{} {rest} ester", &t[..k]);
        } else if rest.starts_with('(') {
            t.insert(k, ' ');
        }
    }
    let t = t.replace("(tertbut", "(tert-but").replace("Tertbut", "tert-but");
    let t = added_h_locants(&t);
    let base = spiro_locants(&bis_primes(&yl_bracket(&amino_acid_config(&prime_chained_fusion(&n_prime(&rehyphen(&t)))))));
    let mut out = Vec::new();
    // プライムを戻した候補が先 (gem 二置換の環としても読めてしまう)
    if let Some(p) = biaryl_primes(&base) {
        out.extend(finish(p));
    }
    out.extend(finish(base));
    out.dedup();
    out
}

/// エステルの語の切れ目を試した候補と、そのままの候補。
fn finish(base: String) -> Vec<String> {
    let mut out = Vec::new();
    let lc = base.to_ascii_lowercase();
    if lc.ends_with("ate") && !lc.contains("ium") {
        // エステルのアルキルの語 (`Ethyl5acetyl...carboxylate`, `methylN((1E)...)tryptophanate`)
        if let Some(a) = ESTER_ALKYLS.iter().find(|a| lc.starts_with(*a) && lc[a.len()..].starts_with(['-', '(', '['])) {
            let rest = base[a.len()..].trim_start_matches('-');
            out.push(format!("{} {}", &base[..a.len()], rest));
        }
        // `2Fluorophenyl5benzotriazolyl5oxopentanoate`, `(4(...)phenyl)24dichlorobenzoate`,
        // `2((...)amino)ethyl345trimethoxybenzoate`, `2ethoxyphenylacetate`: 括弧の外の ...yl (または ...yl)) の後で切った
        // エステル。切る位置は左から順に試す (`4-methyl phenylacetate` はロカントが読めず落ちる)
        let bb = base.as_bytes();
        let mut depth = 0i32;
        let mut splits = 0;
        for k in 0..bb.len() {
            if splits >= 4 {
                break;
            }
            match bb[k] {
                b'(' | b'[' => depth += 1,
                b')' | b']' => {
                    depth -= 1;
                    // `(4-(...)phenyl)` の後
                    if depth == 0 && bb[0] == b'(' && lc[..k].ends_with("yl") && k + 1 < bb.len() && (bb[k + 1].is_ascii_alphanumeric() || bb[k + 1] == b'-') && is_outer_group(&base, k) && !lc[k + 1..].contains("yl-") {
                        out.push(format!("{} {}", &base[..=k], base[k + 1..].trim_start_matches('-')));
                        splits += 1;
                    }
                }
                _ => {}
            }
            // (`(` はここまでに深さを 1 増やしている)
            // ホスフィン酸塩の `...-2-yl(hydroxy(phenyl)methyl)phosphinate` は P の 2 つの置換基なので、残りの置換基が 1 つなら `(` の前では切らない
            if depth == i32::from(bb[k] == b'(' && !lc.strip_suffix("phosphinate").is_some_and(|h| h.ends_with(')') && is_outer_group(&h[k..], h.len() - k - 1))) && k >= 2 && lc[..k].ends_with("yl") && (bb[k] == b'-' && bb.get(k + 1).is_some_and(|c| c.is_ascii_digit() || *c == b'N') || bb[k] == b'(' || bb[k].is_ascii_lowercase() && !["idene", "ene", "oxy", "amino", "sulfanyl", "thio", "carbonyl", "sulfonyl", "methyl", "ethyl", "phenyl", "yl", "ium", "amine", "amide", "azo", "diazen", "imino", "ide", "ylidene", "en", "in", "an", "o", "idine", "ox", "sulf"].iter().any(|w| lc[k..].starts_with(w)) && lc[k..].len() >= 7) {
                let rest = base[k..].trim_start_matches('-');
                out.push(format!("{} {}", &base[..k], rest));
                splits += 1;
            }
        }
    }
    out.push(base);
    out.dedup();
    out
}

/// `pyrimidine246(1H3H5H)trione`, `isoindole13(2H)dione`: 付加水素の前の数字列を、後の倍数接頭語の数のロカントに分ける
fn added_h_locants(s: &str) -> String {
    let c: Vec<char> = s.chars().collect();
    let lc: Vec<char> = s.to_ascii_lowercase().chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < c.len() {
        if c[i].is_ascii_digit() && (i == 0 || !c[i - 1].is_ascii_digit()) {
            let st = i;
            let mut j = i;
            while j < c.len() && c[j].is_ascii_digit() {
                j += 1;
            }
            if j < c.len() && c[j] == '(' && j - st >= 2 {
                if let Some(e) = c[j..].iter().position(|&x| x == ')').map(|e| j + e) {
                    // 中身は `1H3H5H` のような (数字 H) の並び
                    let inner: String = c[j + 1..e].iter().collect();
                    let mut hs = Vec::new();
                    let mut k = 0;
                    let ib: Vec<char> = inner.chars().collect();
                    let mut ok = !ib.is_empty();
                    while k < ib.len() {
                        let d0 = k;
                        while k < ib.len() && ib[k].is_ascii_digit() {
                            k += 1;
                        }
                        // (`6aH`)
                        if k > d0 && k + 1 < ib.len() && matches!(ib[k], 'a'..='d') && matches!(ib[k + 1], 'H' | 'h') {
                            k += 1;
                        }
                        if k == d0 || k >= ib.len() || !matches!(ib[k], 'H' | 'h') {
                            ok = false;
                            break;
                        }
                        hs.push(format!("{}H", ib[d0..k].iter().collect::<String>()));
                        k += 1;
                    }
                    if ok && multiplier_at(&lc, e + 1) == Some(j - st) {
                        let locs: Vec<String> = c[st..j].iter().map(|x| x.to_string()).collect();
                        // (括弧の中は `paren_content` が `(1H,5H)` にする)
                        out.push_str(&format!("{}({})", locs.join(","), hs.concat()));
                        i = e + 1;
                        continue;
                    }
                }
            }
            out.extend(&c[st..j]);
            i = j;
            continue;
        }
        out.push(c[i]);
        i += 1;
    }
    out
}

/// `morpholin-4-yl[1,3,5]triazin-2-yl` = `morpholin-4-yl-[1,3,5]triazin-2-yl` (置換基の後の角括弧の複素環のロカント)
fn yl_bracket(s: &str) -> String {
    let mut out = s.to_string();
    let mut from = 0;
    while let Some(k) = out[from..].find("yl[").map(|k| from + k) {
        let rest = &out[k + 3..];
        let close = rest.find(']').unwrap_or(0);
        if close > 0 && rest[..close].bytes().all(|c| c.is_ascii_digit() || c == b',') && rest[close + 1..].starts_with(|c: char| c.is_ascii_lowercase()) {
            out.insert(k + 2, '-');
        }
        from = k + 3;
    }
    out
}

/// 環の集合の、同じ数字 2 つのロカント `3,3-dimethylbiphenyl-4,4-diyl`, `22-bithiophen` の 2 つ目はプライムが抜けている。
/// 両側の窒素の `N,N-bis((...)methylidene)...diamine`, `NN(...diyl)di...amide` も N,N'-。
fn biaryl_primes(s: &str) -> Option<String> {
    const UNITS: &[&str] = &["biphenyl", "bipyridin", "bithiophen", "binaphth", "bifuran", "bipyrimidin", "biquinolin", "bipyrrol", "bithiazol", "bibenzimidazol", "biindol"];
    let lc = s.to_ascii_lowercase();
    let (k, unit) = UNITS.iter().find_map(|u| lc.find(u).map(|k| (k, *u)))?;
    if UNITS.iter().any(|u| lc[k + unit.len()..].contains(u)) {
        return None;
    }
    let b = s.as_bytes();
    // 環の集合の名前と同じ括弧の中の範囲 (角括弧 `[1,1-biphenyl]` の外は見ない)
    let scope = |from: usize, to: usize| {
        let (mut from, mut to) = (from, to);
        let mut depth = 0;
        while from > 0 && !(depth == 0 && matches!(b[from - 1], b'(' | b'[')) {
            from -= 1;
            depth += i32::from(matches!(b[from], b')' | b']')) - i32::from(matches!(b[from], b'(' | b'['));
        }
        depth = 0;
        while to < b.len() && !(depth == 0 && matches!(b[to], b')' | b']')) {
            depth += i32::from(matches!(b[to], b'(' | b'[')) - i32::from(matches!(b[to], b')' | b']'));
            to += 1;
        }
        (from, to)
    };
    let (mut from, mut to) = scope(k, k);
    // `3,5-dinitro(2,2-bithiophen)-5-yl`: 環の集合だけの括弧は外して見る
    let mut own = (usize::MAX, usize::MAX);
    if from > 0 && to < b.len() && !lc[from..k].contains(|c: char| c.is_ascii_alphabetic()) && !lc[k..to].contains(|c: char| c.is_ascii_digit()) {
        own = (from - 1, to);
        (from, to) = scope(from - 1, to + 1);
    }
    let level = |i: usize| if i == own.0 || i == own.1 { 0 } else { i32::from(matches!(b[i], b'(' | b'[')) - i32::from(matches!(b[i], b')' | b']')) };
    let mut out = s[..from].to_string();
    let mut n = 0;
    let mut i = from;
    let mut depth = 0;
    while i < to {
        depth += level(i);
        if depth == 0 && b[i].is_ascii_digit() && (i == from || !(b[i - 1].is_ascii_digit() || b[i - 1] == b',')) {
            let e = i + s[i..].find(|c: char| !(c.is_ascii_digit() || c == ',')).unwrap_or(s.len() - i);
            let digits: Vec<char> = s[i..e].chars().filter(|c| *c != ',').collect();
            let tail = s[e..].trim_start_matches('-');
            // `2,2,6,6-tetra`: どの位置も 2 つずつ
            let pairs = digits.len() % 2 == 0 && digits.chunks(2).all(|p| p[0] == p[1]) && digits.chunks(2).map(|p| p[0]).collect::<std::collections::BTreeSet<_>>().len() * 2 == digits.len();
            if pairs && (multiplier_at(&tail.chars().take(8).collect::<Vec<_>>(), 0) == Some(digits.len()) || e <= k && digits.len() == 2 && lc[k..] == tail.to_ascii_lowercase()) {
                let l: Vec<String> = digits.chunks(2).map(|p| format!("{0},{0}'", p[0])).collect();
                out.push_str(&l.join(","));
                out.push('-');
                i = s.len() - tail.len();
                n += 1;
                continue;
            }
        }
        out.push(b[i] as char);
        i += 1;
    }
    // `4-nitrobiphenyl-4-yl`, `2-carbamoylbiphenyl-2-carboxylic acid`: 主特性基と同じロカントの置換基は、もう一方の環 (4'-nitro)
    let tail = lc[k + unit.len()..to].trim_start_matches(|c: char| !c.is_ascii_digit());
    // (`45bipyrimidin` のように違う位置でつながるものは決まらない)
    let joint: Vec<char> = lc[..k].trim_end_matches(['-', ')', ']']).chars().rev().take_while(|c| c.is_ascii_digit() || *c == ',').filter(|c| *c != ',').collect();
    let even = joint.len() < 2 || joint[0] == joint[1];
    if let Some((at, _)) = tail.split_once('-').filter(|(at, word)| even && at.len() == 1 && !word.ends_with("ium") && word.chars().all(|c| c.is_ascii_alphabetic() || c == ' ') && !word.starts_with("di")) {
        let mut d = 0;
        let hits: Vec<usize> = (from..k)
            .filter(|&i| {
                d += level(i);
                d == 0 && b[i] == at.as_bytes()[0] && b[i + 1] == b'-' && (i == from || b[i - 1] == b'-' || b[i - 1].is_ascii_alphabetic())
            })
            .collect();
        // 置換基の位置は、前に足したプライムの数だけずれる
        if let [i] = hits[..] {
            let pre = s[i..k].to_string();
            if let Some(q) = out.rfind(&pre).filter(|_| n == 0).or_else(|| out[from..].find(&s[i..(i + 6).min(k)]).map(|q| q + from)) {
                out.insert(q + 1, '\'');
                n += 1;
            }
        }
    }
    out.push_str(&s[to..]);
    if n == 0 {
        return None;
    }
    // `biphenyl-4,4'-diylbis(3-nitrobenzoate)`: ジオールのエステル
    if let Some(q) = out.find("-diylbis(").filter(|q| out.ends_with("ate)") && is_outer_group(&out[q + 8..], out.len() - q - 9) && !out[..*q].contains('(')) {
        out.insert(q + 5, ' ');
    }
    // 窒素 1 つに `...ylidene` は 1 つだけ
    for (f, r) in [("N,N-bis(", "N,N'-bis("), ("NN-bis(", "N,N'-bis("), ("N,N-(", "N,N'-("), ("NN-(", "N,N'-("), ("NN(", "N,N'-(")] {
        if let Some(j) = out.find(f).filter(|j| *j == 0 || out.as_bytes()[j - 1] == b'-') {
            if !f.contains("bis") || out.contains("ylidene)") && out.ends_with("diamine") {
                out.replace_range(j..j + f.len(), r);
            }
            break;
        }
    }
    Some(out)
}

/// 乗法名の前の同じ数字 2 つ `44-(propane-1,1-diyl)bis(`, `33-benzene-1,4-diylbis(` = `4,4'-`、`nn(...)bis(` = `N,N'-`
fn bis_primes(s: &str) -> String {
    let b = s.as_bytes();
    if !s.contains("bis(") {
        return s.to_string();
    }
    if b.len() > 3 && b[0].is_ascii_digit() && b[1] == b[0] && b[2] == b'-' {
        return format!("{},{}'-{}", b[0] as char, b[0] as char, &s[3..]);
    }
    if let Some(r) = s.strip_prefix("nn(").or_else(|| s.strip_prefix("NN(")) {
        return format!("N,N'-({r}");
    }
    // `nnbenzene-1,2-diylbis(` = N,N'-benzene-1,2-diylbis(
    if let Some(r) = s.strip_prefix("nn").or_else(|| s.strip_prefix("NN")) {
        if r.starts_with(|c: char| c.is_ascii_lowercase()) && r.find("diylbis(").is_some_and(|k| !r[..k].contains('(')) {
            return format!("N,N'-{r}");
        }
    }
    s.to_string()
}

/// `spiro(6H-benzo[h]quinazoline-51-cyclohexane)` = spiro[6H-benzo[h]quinazoline-5,1'-cyclohexane]。
/// プライムが抜けているので、どちらの環の置換基か決められる 2 つ目の環だけ: 無置換のシクロアルカン・oxane・thiane と、
/// 1 位の置換基を N のものと見る piperidine。
fn spiro_locants(s: &str) -> String {
    let Some(at) = s.find("spiro(") else { return s.to_string() };
    let open = at + 5;
    let mut depth = 0i32;
    let Some(close) = s[open..].bytes().position(|b| {
        depth += i32::from(matches!(b, b'(' | b'[')) - i32::from(matches!(b, b')' | b']'));
        depth == 0
    }) else {
        return s.to_string();
    };
    let inner = &s[open + 1..open + close];
    let Some(k) = inner.rfind('-') else { return s.to_string() };
    let (ring, second) = (&inner[k + 1..], &inner[..k]);
    let pos = match ring.trim_end_matches('e') {
        "cyclopropan" | "cyclobutan" | "cyclopentan" | "cyclohexan" | "cycloheptan" | "cyclooctan" => '1',
        "oxan" | "thian" | "piperidin" => '4',
        _ => return s.to_string(),
    };
    let Some(d) = second.rfind('-') else { return s.to_string() };
    let locs = &second[d + 1..];
    let Some(first) = locs.strip_suffix(pos).filter(|f| f.starts_with(|c: char| c.is_ascii_digit())) else { return s.to_string() };
    let mut head = s[..at].to_string();
    let mut tail = s[open + close + 1..].to_string();
    if ring.starts_with("piperidin") {
        // spiro と同じ深さの `1-` (`1-benzyl-2-phenyl-…spiro(`, `6-amino-1-benzyl-…`) と、後の `-1-yl`
        let b = head.as_bytes();
        let mut depth = 0i32;
        let mut hit = None;
        for k in (0..b.len()).rev() {
            match b[k] {
                b')' | b']' => depth += 1,
                b'(' | b'[' if depth == 0 => break,
                b'(' | b'[' => depth -= 1,
                b'1' if depth == 0 && b.get(k + 1) == Some(&b'-') && (k == 0 || matches!(b[k - 1], b'-' | b'(' | b'[')) => hit = Some(k),
                _ => {}
            }
        }
        if let Some(k) = hit {
            head.insert(k + 1, '\'');
        } else if let Some(t) = tail.strip_prefix("-1-yl") {
            tail = format!("-1'-yl{t}");
        }
    }
    format!("{head}spiro[{}-{first},{pos}'-{ring}]{}", &second[..d], tail)
}

/// アミノ酸の名前
const AMINO_ACIDS: &[&str] = &[
    "alanin", "arginin", "asparagin", "aspart", "cystein", "cystin", "glutamin", "glutam", "glycin", "histidin", "isoleucin", "leucin", "lysin", "methionin", "phenylalanin", "prolin", "serin",
    "threonin", "tryptophan", "tyrosin", "valin", "ornithin", "norleucin", "norvalin", "homocystein", "citrullin",
];

/// `)lcysteine`, `)Dvaline` = `)-L-cysteine`; 先頭の `s(` (= `S-(`, 小文字にされたチオエーテルの元素ロカント)
fn amino_acid_config(s: &str) -> String {
    let mut out = String::new();
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let boundary = i == 0 || matches!(b[i - 1], b')' | b']' | b'-');
        if boundary && matches!(b[i], b'l' | b'L' | b'd' | b'D') {
            let rest = s[i + 1..].to_ascii_lowercase();
            if AMINO_ACIDS.iter().any(|a| rest.starts_with(a)) {
                if i > 0 && b[i - 1] != b'-' {
                    out.push('-');
                }
                out.push(b[i].to_ascii_uppercase() as char);
                out.push('-');
                i += 1;
                continue;
            }
        }
        let ch = s[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    // (`s(...)-L-cysteine`: アミノ酸の名前があるときだけ)
    if out.starts_with("s(") && AMINO_ACIDS.iter().any(|a| out.to_ascii_lowercase().contains(a)) {
        out = format!("S-{}", &out[1..]);
    }
    out
}

/// 付加成分が鎖になった縮合名のプライムを戻す。右 (母体側) から数えて k 段目の付加成分の 4 つのロカント
/// `[4',3':4,5]` は `[a(k),b(k):c(k-1),d(k-1)]`、2 つのロカント `[4,5]` は右隣の段と同じプライム:
/// `cyclopenta[4,5]pyrido[3',2':4,5]thieno` → `cyclopenta[4',5']pyrido...`,
/// `pyrano[4',3':4,5]pyrido[3',2':4,5]furo` → `pyrano[4'',3'':4',5']pyrido[3',2':4,5]furo`。
fn prime_chained_fusion(s: &str) -> String {
    #[derive(Clone, Copy, PartialEq)]
    enum K {
        P4([char; 4]),
        P2([char; 2]),
        Other,
    }
    // 角括弧の位置と種類
    let b = s.as_bytes();
    let mut toks: Vec<(usize, usize, K)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'[' {
            if let Some(e) = s[i..].find(']').map(|e| i + e) {
                let body: Vec<char> = s[i + 1..e].chars().collect();
                let d = |k: usize| body.get(k).is_some_and(|c| c.is_ascii_digit());
                let kind = if body.len() == 9 && d(0) && body[1] == '\'' && body[2] == ',' && d(3) && body[4] == '\'' && body[5] == ':' && d(6) && body[7] == ',' && d(8) {
                    K::P4([body[0], body[3], body[6], body[8]])
                } else if body.len() == 3 && d(0) && body[1] == ',' && d(2) {
                    K::P2([body[0], body[2]])
                } else {
                    K::Other
                };
                toks.push((i, e + 1, kind));
                i = e + 1;
                continue;
            }
        }
        i += 1;
    }
    let mut rep: Vec<Option<String>> = vec![None; toks.len()];
    // 右から: 次の角括弧との間が小文字の成分名だけなら同じ鎖
    let mut level = 0usize;
    for t in (0..toks.len()).rev() {
        let linked = t + 1 < toks.len() && {
            let gap = &s[toks[t].1..toks[t + 1].0];
            !gap.is_empty() && gap.bytes().all(|c| c.is_ascii_lowercase())
        };
        if !linked {
            level = 0;
        }
        let p = |n: usize| "'".repeat(n);
        match toks[t].2 {
            K::P4(c) => {
                level = if linked { level + 1 } else { 1 };
                if level >= 2 {
                    rep[t] = Some(format!("[{}{},{}{}:{}{},{}{}]", c[0], p(level), c[1], p(level), c[2], p(level - 1), c[3], p(level - 1)));
                }
            }
            K::P2(c) => {
                if linked && level >= 1 {
                    rep[t] = Some(format!("[{}{},{}{}]", c[0], p(level), c[1], p(level)));
                }
                level = 0;
            }
            K::Other => level = 0,
        }
    }
    let mut out = String::new();
    let mut last = 0;
    for (t, r) in toks.iter().zip(rep) {
        if let Some(r) = r {
            out.push_str(&s[last..t.0]);
            out.push_str(&r);
            last = t.1;
        }
    }
    out.push_str(&s[last..]);
    out
}

/// 先頭の `(` がこの位置 `k` の `)` と対応するか。
fn is_outer_group(s: &str, k: usize) -> bool {
    let mut d = 0i32;
    for (i, c) in s.bytes().enumerate() {
        match c {
            b'(' | b'[' => d += 1,
            b')' | b']' => {
                d -= 1;
                if d == 0 {
                    return i == k;
                }
            }
            _ => {}
        }
    }
    false
}

/// ジアミド (`butanediamide`, `...dicarboxamide`) の括弧の外の 2 つ目の `N-` は N' (プライムが抜けている)。
fn n_prime(s: &str) -> String {
    let lc = s.to_ascii_lowercase();
    // `N(5Nitro2oxoindol3YL)quinoline2carbohydrazide` (PubChem: N'-): ヒドラジドのただ 1 つの N- は N'
    let hydrazide = lc.ends_with("hydrazide") && !lc.ends_with("dicarbohydrazide");
    // `N(...)NNdimethylpropane13diamine` = N',N'-dimethylpropane-1,3-diamine (鎖のジアミンだけ: 環では位置が決まらない)
    let chain_diamine = lc.strip_suffix("diamine").map(|h| h.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '-'))).is_some_and(|h| ["ethane", "propane", "butane", "pentane", "hexane"].iter().any(|w| h.ends_with(w)) && !h.ends_with("methane"));
    if !hydrazide && !chain_diamine && !["diamide", "dicarboxamide", "disulfonamide", "dicarbohydrazide", "dicarbothioamide", "oxamide", "malonamide", "succinamide"].iter().any(|e| lc.ends_with(e) && !(*e == "oxamide" && lc.ends_with("carboxamide"))) {
        return s.to_string();
    }
    // `NNbis(3nitrophenyl)...dicarboxamide` = N,N'-bis
    if !hydrazide {
        if let Some(r) = s.strip_prefix("N,N-").filter(|_| !chain_diamine) {
            return format!("N,N'-{r}");
        }
    }
    let b = s.as_bytes();
    let mut depth = 0i32;
    let mut hits = Vec::new();
    for k in 0..b.len() {
        match b[k] {
            b'(' | b'[' => depth += 1,
            b')' | b']' => depth -= 1,
            b'N' if depth == 0 && b.get(k + 1) == Some(&b'-') && (k == 0 || b[k - 1] == b'-') => hits.push(k),
            _ => {}
        }
    }
    // `N-(...)-N,N-bis(2-hydroxyethyl)butanediamide` = N',N'-bis
    if !hydrazide && hits.len() == 1 && hits[0] == 0 {
        if let Some(p) = s.find(")-N,N-") {
            return format!("{}-N',N'-{}", &s[..=p], &s[p + 6..]);
        }
    }
    let k = match (hydrazide, hits.len()) {
        (true, 1) => hits[0],
        (false, 2) => hits[1],
        _ => return s.to_string(),
    };
    format!("{}N'{}", &s[..k], &s[k + 1..])
}

/// `(4methoxyphenyl)sulfonylmethylamino` (PubChem `...sulfonyl-methylamino`): N-スルホニル-N-アルキルのアミノ
fn sulfonyl_alkylamino(s: String) -> String {
    let mut out = s;
    for alk in ["methyl", "ethyl", "propyl", "butyl", "benzyl", "phenethyl", "phenyl", "prop-2-enyl", "allyl"] {
        let pat = format!("sulfonyl{alk}amino");
        let rep = format!("sulfonyl-{alk}amino");
        let mut k = 0;
        while let Some(i) = out[k..].find(&pat) {
            let i = k + i;
            // `)sulfonyl...` (括弧付きのアリールスルホニル) か `phenylsulfonyl` の後だけ
            if out[..i].ends_with(')') || out[..i].ends_with("yl") {
                out = format!("{}{}{}", &out[..i], rep, &out[i + pat.len()..]);
                k = i + rep.len();
            } else {
                k = i + pat.len();
            }
        }
    }
    // `2((4chlorophenyl)methanesulfonylamino)…` = N-アリール-N-メタンスルホニル (Beilstein の
    // `[(4-chloro-phenyl)-methanesulfonyl-amino]`。ベンジルスルホニルなら `phenylmethylsulfonylamino` と書く)
    out.replace("phenyl)methanesulfonylamino", "phenyl)(methanesulfonyl)amino")
}

fn rehyphen(name: &str) -> String {
    join_indicated_h(sulfonyl_alkylamino(rehyphen0(name)))
}

/// `4H-5H-6H-7H-8H-cyclohepta` (Lexichem の `4H,5H,6H,7H,8H-`) を 1 つの指示水素の並びに戻す。
fn join_indicated_h(s: String) -> String {
    let b = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'H' && b.get(i + 1) == Some(&b'-') && i > 0 && b[i - 1].is_ascii_alphanumeric() {
            // 続くのが `<数字>[a-c]?H-` なら `,`
            let mut j = i + 2;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j < b.len() && b[j] == b'a' {
                j += 1;
            }
            if j > i + 2 && b.get(j) == Some(&b'H') && matches!(b.get(j + 1), Some(b'-')) {
                out.push_str("H,");
                i += 2;
                continue;
            }
        }
        out.push(b[i] as char);
        i += 1;
    }
    out
}

fn rehyphen0(name: &str) -> String {
    let c: Vec<char> = name.chars().collect();
    let lc: Vec<char> = c.iter().map(|x| x.to_ascii_lowercase()).collect();
    let n = c.len();
    let mut o: Vec<char> = Vec::new();
    // 区切りの直後にハイフンが要るか (立体の括弧の後)
    let mut stereo_close = false;
    let need_hyphen = |o: &Vec<char>| o.last().is_some_and(|p| p.is_ascii_alphabetic() || *p == ')' || *p == ']');
    let mut i = 0;
    while i < n {
        let ch = c[i];
        if stereo_close {
            stereo_close = false;
            if ch.is_ascii_alphabetic() || ch == '(' || ch == '[' {
                o.push('-');
            }
        }
        if ch == '(' || ch == '[' {
            // 対応する閉じ括弧
            let close = if ch == '(' { ')' } else { ']' };
            let mut depth = 0;
            let mut j = i;
            while j < n {
                if c[j] == ch {
                    depth += 1;
                } else if c[j] == close {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                j += 1;
            }
            // 縮合の接頭語の後の `benzo(c)(12)benzothiazine`, `pyrazolo(43E)(124)triazolo`: (E) などと紛れるが縮合記述子
            let inner = &c[i + 1..j.min(n)];
            let fused_next = c.get(j + 1) == Some(&'(') && c.get(j + 2).is_some_and(|x| x.is_ascii_digit()) || inner.len() == 3 && c.get(j + 1).is_some_and(|x| x.is_ascii_alphabetic());
            if j < n && o.last() == Some(&'o') && fused_next && (matches!(inner.len(), 1 | 3) || inner.len() == 2 && inner[0].is_ascii_alphabetic() && c.get(j + 1) == Some(&'(')) && inner[inner.len() - 1].is_ascii_alphabetic() && (inner.len() == 2 || inner[..inner.len() - 1].iter().all(|x| x.is_ascii_digit())) {
                let l = inner[inner.len() - 1].to_ascii_lowercase();
                o.extend(if inner.len() <= 2 { fusion_letters(&inner.iter().collect::<String>()) } else { format!("[{},{}-{l}]", inner[0], inner[1]) }.chars());
                i = j + 1;
                continue;
            }
            if j < n {
                if let Some(rep) = paren_content(&c[i + 1..j], c.get(j + 1).copied()) {
                    let is_stereo = rep.starts_with('(') && rep[1..].starts_with(|x: char| x.is_ascii_digit() || "RSEZ".contains(x)) && !rep.ends_with("H)");
                    let added_h = rep.ends_with("H)") && rep.starts_with('(');
                    if is_stereo && need_hyphen(&o) {
                        o.push('-');
                    }
                    o.extend(rep.chars());
                    i = j + 1;
                    if is_stereo {
                        stereo_close = true;
                    } else if added_h && i < n && c[i].is_ascii_alphabetic() {
                        // `quinolin2(1H)one`
                        o.push('-');
                    }
                    continue;
                }
            }
            o.push(ch);
            i += 1;
            continue;
        }
        if ch.is_ascii_digit() {
            // 数字列 (a-c の文字を挟みうる)
            let mut units: Vec<(String, Option<char>)> = Vec::new();
            let mut j = i;
            while j < n && c[j].is_ascii_digit() {
                let mut l = None;
                let d = c[j].to_string();
                j += 1;
                if j < n && "abc".contains(lc[j]) && (j + 1 < n && (c[j + 1].is_ascii_digit() || multiplier_at(&lc, j + 1).is_some() || c[j + 1] == 'H' && c.get(j + 2).is_some_and(|x| x.is_ascii_alphanumeric() || *x == '('))) {
                    l = Some(lc[j]);
                    j += 1;
                }
                units.push((d, l));
            }
            let mult = multiplier_at(&lc, j).or_else(|| BRIDGES.iter().any(|w| starts(&lc, j, w)).then_some(2));
            let hetero = HETERO_RINGS.iter().any(|w| starts(&lc, j, w));
            // `44bipiperidin`, `22bipyridin`: 環集合の 2 つ目のロカントはプライムつき
            const PAIRS: &[&str] = &["bipy", "bipi", "bithi", "biphenyl", "binaph", "biquin", "bifur", "bi1h", "biindol", "bioxaz", "biimidaz", "bibenz"];
            let pair = units.len() == 2 && units.iter().all(|u| u.1.is_none());
            let assembly = pair && PAIRS.iter().any(|w| starts(&lc, j, w))
                // `22biquinoline44dicarboxamide`, `44bis(…)22biquinoline`: 同じ数字 2 つは両方の環の位置
                || pair && units[0].0 == units[1].0 && multiplier_at(&lc, j) == Some(2) && (0..n).any(|k| k > 1 && c[k - 1].is_ascii_digit() && c[k - 2].is_ascii_digit() && PAIRS.iter().any(|w| starts(&lc, k, w)));
            if assembly {
                if need_hyphen(&o) {
                    o.push('-');
                }
                o.extend(format!("{},{}'-", units[0].0, units[1].0).chars());
                i = j;
                continue;
            }
            let locs = mult
                .and_then(|m| split_locants(&units, m))
                .or_else(|| {
                    // (ベンゾ縮合の複素環は `3,1-benzoxazin`, `2,1,3-benzothiadiazol` のように降順もある: 数字が全部違えばよい)
                    let benzo = lc[j..].iter().collect::<String>().starts_with("benz");
                    let distinct = units.iter().enumerate().all(|(a, u)| units[..a].iter().all(|v| v.0 != u.0));
                    (hetero && units.len() >= 2 && units.len() <= 4 && units.iter().all(|u| u.1.is_none()) && (units.windows(2).all(|w| w[0].0 < w[1].0) || benzo && distinct))
                        .then(|| units.iter().map(|u| u.0.clone()).collect())
                })
                .unwrap_or_else(|| vec![units.iter().map(|(d, l)| format!("{}{}", d, l.map(String::from).unwrap_or_default())).collect::<String>()]);
            if need_hyphen(&o) {
                o.push('-');
            }
            o.extend(locs.join(",").chars());
            i = j;
            // 指示水素 `4hpyridine`, `5Hcyclohepta`
            if i + 1 < n && lc[i] == 'h' && (c[i + 1].is_ascii_alphabetic() && !"ye".contains(lc[i + 1]) || c[i + 1] == '[' || c[i + 1] == '(' && c.get(i + 2).is_some_and(|x| x.is_ascii_digit()) || c[i + 1].is_ascii_digit()) {
                o.push('H');
                o.push('-');
                i += 1;
                continue;
            }
            // 付加水素 `quinolin2(1H)one`
            if i < n && c[i] == '(' {
                let rest: String = c[i..n.min(i + 16)].iter().collect();
                if let Some(k) = rest.find(')') {
                    let inner = &rest[1..k];
                    // (`(1H)`, `(3aH)`, いくつかなら `(1H5H)` = (1H,5H))
                    let inner_c: Vec<char> = inner.chars().collect();
                    let multi = paren_content(&inner_c, None).filter(|p| p.contains("H,"));
                    let one = inner.len() >= 2 && inner.ends_with(['H', 'h']) && {
                        let body = &inner[..inner.len() - 1];
                        let digits = body.trim_end_matches(['a', 'b', 'c', 'd']);
                        !digits.is_empty() && digits.chars().all(|x| x.is_ascii_digit()) && body.len() - digits.len() <= 1
                    };
                    if one || multi.is_some() {
                        match multi {
                            Some(m) => o.extend(m.chars()),
                            None => {
                                o.push('(');
                                o.extend(inner[..inner.len() - 1].chars());
                                o.push('H');
                                o.push(')');
                            }
                        }
                        i += k + 1;
                        if i < n && c[i].is_ascii_alphabetic() {
                            o.push('-');
                        }
                        continue;
                    }
                }
            }
            if i < n && (c[i].is_ascii_alphabetic() || c[i] == '(' || c[i] == '[') {
                o.push('-');
            }
            continue;
        }
        // 元素ロカント N
        if lc[i] == 'n' {
            let prev = o.last().copied();
            let at_start = prev.is_none() || matches!(prev, Some('(') | Some('[') | Some('-'));
            let after_prefix = prev.is_some_and(|p| "oly".contains(p)) && o.len() >= 3;
            let after_close = matches!(prev, Some(')') | Some(']')) && (ch == 'N' || N_ALKYL.iter().any(|w| starts(&lc, i + 1, w)) || c.get(i + 1) == Some(&'('));
            // `N13trimethyl` = N,1,3-trimethyl, `N2bis(4ethoxyphenyl)` = N,2-bis(...)
            if (at_start || after_prefix || after_close) && ch == 'N' {
                // (`NN6trimethyl` = N,N,6-trimethyl)
                let two = c.get(i + 1) == Some(&'N');
                let st = i + 1 + usize::from(two);
                let e = (st..n).find(|&k| !c[k].is_ascii_digit()).unwrap_or(n);
                let units: Vec<(String, Option<char>)> = c[st..e].iter().map(|d| (d.to_string(), None)).collect();
                if let Some(locs) = multiplier_at(&lc, e).filter(|_| !units.is_empty()).and_then(|m| split_locants(&units, m.checked_sub(1 + usize::from(two))?)) {
                    if after_prefix || after_close {
                        o.push('-');
                    }
                    o.extend(format!("{}{}-", if two { "N,N," } else { "N," }, locs.join(",")).chars());
                    i = e;
                    continue;
                }
            }
            // `nnntrimethyl` = N,N,N-trimethyl
            if (at_start || after_prefix || after_close) && i + 3 < n && lc[i + 1] == 'n' && lc[i + 2] == 'n' && multiplier_at(&lc, i + 3).is_some() {
                if after_prefix || after_close {
                    o.push('-');
                }
                o.extend("N,N,N-".chars());
                i += 3;
                continue;
            }
            // `Nndibenzyl` = N,N-dibenzyl, `...yl)nnbis(2hydroxyethyl)` = ...yl)-N,N-bis(...)
            let close_mult = matches!(prev, Some(')') | Some(']')) && i + 2 < n && lc[i + 1] == 'n' && multiplier_at(&lc, i + 2).is_some();
            if (at_start || after_prefix || close_mult) && i + 2 < n && lc[i + 1] == 'n' && (multiplier_at(&lc, i + 2).is_some() || N_ALKYL.iter().any(|w| starts(&lc, i + 2, w))) {
                if after_prefix || close_mult {
                    o.push('-');
                }
                o.extend("N,N-".chars());
                i += 2;
                continue;
            }
            if (at_start || after_prefix || after_close) && i + 1 < n && c[i + 1] == '(' && (ch == 'N' || after_prefix) {
                if after_prefix || after_close {
                    o.push('-');
                }
                o.extend("N-".chars());
                i += 1;
                continue;
            }
            if (after_prefix || after_close || at_start) && N_ALKYL.iter().any(|w| starts(&lc, i + 1, w)) && !starts(&lc, i, "naphth") {
                if after_prefix || after_close {
                    o.push('-');
                }
                o.extend("N-".chars());
                i += 1;
                continue;
            }
        }
        // `ptolyl` = p-tolyl
        if ("omp".contains(lc[i]) && starts(&lc, i + 1, "tolyl") && !(lc[i] == 'o' && o.last().is_some_and(|x| x.is_ascii_alphabetic())) || lc[i] == 'p' && (starts(&lc, i + 1, "chlorophenyl") || starts(&lc, i + 1, "methoxyphenyl"))) && !o.last().is_some_and(|x| x.is_ascii_alphabetic() && !o.ends_with(&['d', 'i'])) {
            // `5ptolyl` = 5-p-tolyl, `14diptolyl` = 1,4-di-p-tolyl
            if need_hyphen(&o) {
                o.push('-');
            }
            o.push(lc[i]);
            o.push('-');
            i += 1;
            continue;
        }
        if ch.is_ascii_alphabetic() {
            o.push(lc[i]);
        } else {
            o.push(ch);
        }
        i += 1;
    }
    o.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::candidates;

    fn last(n: &str) -> String {
        candidates(n).pop().unwrap_or_default()
    }

    #[test]
    fn rehyphenate() {
        assert_eq!(last("3(4Bromophenyl)1(4methoxybenzyl)1methylurea"), "3-(4-bromophenyl)-1-(4-methoxybenzyl)-1-methylurea");
        assert_eq!(last("13Dimethyl7phenacyl8sulfanylidene9hpurine26dione"), "1,3-dimethyl-7-phenacyl-8-sulfanylidene-9H-purine-2,6-dione");
        assert_eq!(last("3((E)(cyclohexylimino)methyl)quinolin2(1H)one"), "3-((E)-(cyclohexylimino)methyl)quinolin-2(1H)-one");
        assert_eq!(last("(2R3R)5Amino2(4fluorobenzoyl)3(4fluorophenyl)23dihydrothiophene4carbonitrile"), "(2R,3R)-5-amino-2-(4-fluorobenzoyl)-3-(4-fluorophenyl)-2,3-dihydrothiophene-4-carbonitrile");
        assert_eq!(last("2(N(Benzenesulfonyl)24dichloroanilino)N(4chloro2methylphenyl)acetamide"), "2-(N-(benzenesulfonyl)-2,4-dichloroanilino)-N-(4-chloro-2-methylphenyl)acetamide");
        assert_eq!(last("3Chloron(4((3methylbenzoyl)amino)phenyl)1benzothiophene2carboxamide"), "3-chloro-N-(4-((3-methylbenzoyl)amino)phenyl)-1-benzothiophene-2-carboxamide");
        assert_eq!(last("(8S8aS)6amino77dicyano2methyl8(5methylfuran2yl)123788ahexahydroisoquinoline5carboxylicacid"), "(8S,8aS)-6-amino-7,7-dicyano-2-methyl-8-(5-methylfuran-2-yl)-1,2,3,7,8,8a-hexahydroisoquinoline-5-carboxylic acid");
        assert_eq!(last("1Morpholin4YL3(5ptolyl(134)oxadiazol2ylsulfanyl)propan1one"), "1-morpholin-4-yl-3-(5-p-tolyl-[1,3,4]oxadiazol-2-ylsulfanyl)propan-1-one");
        assert_eq!(candidates("Ethyl5acetyl2(((4chloro35dimethylphenoxy)acetyl)amino)4methylthiophene3carboxylate")[0], "ethyl 5-acetyl-2-(((4-chloro-3,5-dimethylphenoxy)acetyl)amino)-4-methylthiophene-3-carboxylate");
        assert_eq!(last("Nndibenzyl2(25dimethoxynmethylsulfonylanilino)acetamide"), "N,N-dibenzyl-2-(2,5-dimethoxy-N-methylsulfonylanilino)acetamide");
        assert_eq!(candidates("2Fluorophenyl5benzotriazolyl5oxopentanoate")[0], "2-fluorophenyl 5-benzotriazolyl-5-oxopentanoate");
        assert_eq!(candidates("(4(Pyrrolidine1carbothioyl)phenyl)24dichlorobenzoate")[0], "(4-(pyrrolidine-1-carbothioyl)phenyl) 2,4-dichlorobenzoate");
        assert_eq!(last("N(2Ethoxyphenyl)N(5propan2YL134thiadiazol2YL)butanediamide"), "N-(2-ethoxyphenyl)-N'-(5-propan-2-yl-1,3,4-thiadiazol-2-yl)butanediamide");
        assert!(candidates("4((E)(3(34dimethylphenyl)4oxo2thioxo13thiazolidin5ylidene)methyl)2ethoxyphenylacetate").iter().any(|c| c.ends_with("2-ethoxyphenyl acetate")));
        assert_eq!(last("N(4Bromo3methylphenyl)4((4methoxyphenyl)sulfonylmethylamino)benzamide"), "N-(4-bromo-3-methylphenyl)-4-((4-methoxyphenyl)sulfonyl-methylamino)benzamide");
        assert_eq!(last("N(5Nitro2oxoindol3YL)quinoline2carbohydrazide"), "N'-(5-nitro-2-oxoindol-3-yl)quinoline-2-carbohydrazide");
        assert_eq!(last("NNbis(3nitrophenyl)benzene13dicarboxamide"), "N,N'-bis(3-nitrophenyl)benzene-1,3-dicarboxamide");
        assert_eq!(last("propan2yl2(2methylfuran3amido)4h5h6h7h8Hcyclohepta(b)thiophene3carboxylate"), "propan-2-yl-2-(2-methylfuran-3-amido)-4H,5H,6H,7H,8H-cyclohepta[b]thiophene-3-carboxylate");
        assert_eq!(last("910Dihydro910ethenoanthracene11carboxylicacid"), "9,10-dihydro-9,10-ethenoanthracene-11-carboxylic acid");
        assert_eq!(last("N((2oxo1Hquinolin3yl)methyl)npropan2ylacetamide"), "N-((2-oxo-1H-quinolin-3-yl)methyl)-N-propan-2-ylacetamide");
        assert_eq!(last("2(benzenesulfonyl(3chloro4methoxyphenyl)amino)nptolylacetamide"), "2-(benzenesulfonyl(3-chloro-4-methoxyphenyl)amino)-N-p-tolylacetamide");
        assert_eq!(last("(1r4r)4methylcyclohexane1carboxylicacid"), "(1r,4r)-4-methylcyclohexane-1-carboxylic acid");
        assert_eq!(candidates("(3(4(Trifluoromethoxy)phenyl)124oxadiazol5yl)methyl35difluorobenzoate")[0], "(3-(4-(trifluoromethoxy)phenyl)-1,2,4-oxadiazol-5-yl)methyl 3,5-difluorobenzoate");
        assert_eq!(last("N(furan2ylmethyl)6methyl55dioxobenzo(c)(12)benzothiazine9carboxamide"), "N-(furan-2-ylmethyl)-6-methyl-5,5-dioxobenzo[c][1,2]benzothiazine-9-carboxamide");
        assert_eq!(last("NcyclohexylN13trimethyl6phenylpyrazolo(34b)pyridine4carboxamide"), "N-cyclohexyl-N,1,3-trimethyl-6-phenylpyrazolo[3,4-b]pyridine-4-carboxamide");
        assert_eq!(last("9methyl5679tetrahydro1H(124)triazolo(51b)quinazolin8one"), "9-methyl-5,6,7,9-tetrahydro-1H-[1,2,4]triazolo[5,1-b]quinazolin-8-one");
        assert_eq!(last("2phenyl7hpyrazolo(43E)(124)triazolo(15C)pyrimidine"), "2-phenyl-7H-pyrazolo[4,3-e][1,2,4]triazolo[1,5-c]pyrimidine");
        assert_eq!(last("1Ethyl44bipiperidine"), "1-ethyl-4,4'-bipiperidine");
        assert!(candidates("propan-2-ol").is_empty());
    }
}
