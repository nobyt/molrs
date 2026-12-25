//! CAS の索引名: 倒置を戻し、CAS だけの書き方を直す。

use super::Normalized;
use super::ester::LEAD_STEREO_FRONT;
use super::peptide::AA;
use super::rewrite::{Piece, assemble, matching_close, open_bracket, replace_hits, split_top};
use super::stereo::stereo_block;

/// CAS の倒置名 `Decanal, 10-fluoro-`, `Pyridine, 3-fluoro-, 1-oxide`,
/// `Benzoic acid, 4-methyl-, ethyl ester`, `X acid methyl ester` を普通の順に直す。
pub(super) fn uninvert(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts = split_top(&t, ", ");
    let mut pieces: Vec<Piece> = Vec::new();
    if parts.len() >= 2 {
        let head = parts[0].clone();
        let mut rest = &parts[1..];
        let mut subs: Option<std::ops::Range<usize>> = None;
        // `Bis(2-butyl) ether, (+/-)-`: 旋光の記号だけの部分は置換基でなく立体
        let rot = |x: &str| matches!(x, "(+)-" | "(-)-" | "(+/-)-" | "(+-)-" | "(+)/(-)-");
        // (`Tyrosine, D-`: L/D だけの部分も立体)
        let ld_only = |x: &str| matches!(x, "L-" | "D-" | "DL-");
        if t[rest[0].clone()].ends_with('-') && !t[rest[0].clone()].contains(' ') && !rot(&t[rest[0].clone()]) && !stereo_block(&t[rest[0].clone()]) && !ld_only(&t[rest[0].clone()]) {
            subs = Some(rest[0].clone());
            rest = &rest[1..];
        }
        let mut stereo = Vec::new();
        let mut esters = Vec::new();
        let mut salts = Vec::new();
        let mut mods = Vec::new();
        for r in rest {
            let x = &t[r.clone()];
            if let Some(e) = x.strip_suffix(" ester") {
                esters.push(r.start..r.start + e.len());
            } else if let Some(c) = x.strip_suffix(" salt") {
                salts.push(r.start..r.start + c.len());
            } else if x.ends_with('-') && !x.contains(' ') {
                stereo.push(r.clone());
            } else {
                mods.push(r.clone());
            }
        }
        // `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`: 位置付きのリン酸・硫酸エステルは
        // ここでは読まない (lib の parse_cas_locant_ester が読む。捨てて塩だけ読むと別物になる)
        if !salts.is_empty() && mods.iter().any(|m| {
            let x = t[m.clone()].to_ascii_lowercase();
            x.starts_with(|c: char| c.is_ascii_digit()) && (x.contains("phosphate") || x.contains("sulfate"))
        }) {
            return n;
        }
        // `Ethanethiol, 2-propylamino-, hydrogen sulfate (ester)` = R-S-SO3H (S-sulfo)、
        // `Ethanol, 2-...-, 1-(hydrogen sulfate)` = 2-...ethyl hydrogen sulfate
        if let [m] = mods.as_slice() {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            if matches!(x, "hydrogen sulfate (ester)" | "1-(hydrogen sulfate)" | "hydrogen sulfate") && stereo.is_empty() && esters.is_empty() && salts.is_empty() {
                if h.ends_with("thiol") && !h.contains(' ') {
                    pieces.push(Piece::Lit("S-sulfo-", head.start));
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.clone()));
                    }
                    pieces.push(Piece::Src(head.clone()));
                    return assemble(&n, &pieces);
                }
                if h.ends_with("anol") && !h.contains(' ') {
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.start..sb.end - 1));
                    }
                    pieces.push(Piece::Src(head.start..head.end - 2));
                    pieces.push(Piece::Lit("yl hydrogen sulfate", head.end));
                    return assemble(&n, &pieces);
                }
            }
        }
        // `1-tetradecanol, hydrogen sulfate, sodium salt`, `1-Naphthalenol, dihydrogen phosphate, disodium salt`,
        // `9-Octadecen-1-ol, hydrogen phosphate` (= ジエステル), `Cholestan-3-ol, dihydrogen phosphate`:
        // アルコールの OH のエステル → `1-tetradecanyl hydrogen sulfate sodium salt`
        if let [m] = mods.as_slice() {
            let x = t[m.clone()].to_ascii_lowercase();
            let h = t[head.clone()].to_ascii_lowercase();
            let acid = match x.trim_end_matches(" (ester)").trim_end_matches(" ester") {
                "hydrogen sulfate" => Some(("hydrogen sulfate", false)),
                "dihydrogen phosphate" => Some(("dihydrogen phosphate", false)),
                "hydrogen phosphate" => Some(("hydrogen phosphate", true)),
                _ => None,
            };
            // 1 価の金属・アンモニウムの塩だけ (2 価は酸 2 つ)
            let salt_ok = salts.len() <= 1
                && salts.iter().all(|r| {
                    let w = t[r.clone()].to_ascii_lowercase();
                    let w = w.trim_start_matches("mono").trim_start_matches("di");
                    matches!(w, "sodium" | "potassium" | "lithium" | "ammonium")
                });
            let yl_cut = if h == "phenol"
                || !h.contains(' ') && h.bytes().all(|c| c.is_ascii_alphanumeric() || b"-,()'".contains(&c)) && (h.ends_with("anol") || h.ends_with("enol") && !h.ends_with("phenol") || h.ends_with("-ol") || h.ends_with("thalenol")) {
                Some(head.end - 2)
            } else {
                None
            };
            if let (Some((aw, diester)), true, Some(cut), true) = (acid, salt_ok, yl_cut, stereo.is_empty() && esters.is_empty()) {
                if x.starts_with("hydrogen sulfate") && h.ends_with("thiol") {
                    return n;
                }
                if diester {
                    pieces.push(Piece::Lit("bis(", head.start));
                }
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                pieces.push(Piece::Src(head.start..cut));
                let tail = if diester { format!("yl) {aw}") } else { format!("yl {aw}") };
                pieces.push(Piece::Lit(&tail, head.end));
                let sw: String;
                if let Some(r) = salts.first() {
                    sw = format!(" {} salt", &t[r.clone()]);
                    pieces.push(Piece::Lit(&sw, r.start));
                    return assemble(&n, &pieces);
                }
                return assemble(&n, &pieces);
            }
        }
        // `Phenol, 2,6-dichloro-, 1-acetate`, `Ethanol, 2-chloro-, 1-benzoate`, `Benzenemethanol, 4-chloro-, 1-acetate`:
        // 位置付きの酸の陰イオン名はその OH のエステル → `2,6-dichlorophenyl acetate`
        // `Ethanol, ...-, 3,4,5-trimethoxybenzoate, dihydrochloride`:
        // 位置のない陰イオン名も (後ろの付加塩の語はそのまま残す)
        let salt_word = |x: &str| matches!(x.to_ascii_lowercase().as_str(), "hydrochloride" | "monohydrochloride" | "dihydrochloride" | "hydrobromide" | "monohydrobromide");
        let tail_salts = mods.iter().skip(1).all(|m| salt_word(&t[m.clone()]));
        if let Some(m) = mods.first().filter(|_| tail_salts) {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            // CAS `Ethanol, 2-...-, benzoate (ester)`, `..., methylcarbamate (ester)` も同じ (1 つの OH)
            let bare = |r: &str| !r.starts_with("di") && !r.starts_with("bis") && !r.starts_with("tri") && !r.contains(' ')
                // (`N-(7-chloro-4-quinolyl)anthranilate`: 酸の N の置換は可)
                && (!r.starts_with(|c: char| c.is_ascii_uppercase()) || r.starts_with("N-") || r.starts_with("N,N-"))
                // `2-acetate` は別の OH の位置。`3,4,5-trimethoxybenzoate` (複数のロカント + 置換基) は酸の側の置換
                && (!r.starts_with(|c: char| c.is_ascii_digit()) || r.split_once('-').is_some_and(|(l, _)| l.contains(',')));
            let (skip, acyl) = match x.strip_suffix(" (ester)") {
                Some(r) if bare(r) => (0, Some(r)),
                _ if x.starts_with("1-") => (2, x.strip_prefix("1-")),
                // `Benzenepropanol, ...-, alpha-acetate`: α 位 (= 1 位) の OH
                _ if x.starts_with("alpha-") && h.ends_with("anol") => (6, x.strip_prefix("alpha-")),
                // `Phenol, 4-butyl-, acetate`: CAS の索引名ではエステル (4-butylphenyl acetate)。PubChem の参照は
                // 混合物 (フェノール + 酢酸) とエステルがほぼ半々 (48:41) だが、命名の規則に従ってエステルにする
                _ if bare(x) && (h.ends_with("anol") || h == "phenol") && !salt_word(x) => (0, Some(x)),
                // ただしカルバマート・炭酸エステル・置換された酸 (`methylcarbamate`, `2-chloroethylcarbonate`,
                // `2,6-dimethylbenzoate`, `p-methoxybenzoate`) はエステル (PubChem)
                _ if h == "phenol"
                    && !x.contains(' ')
                    && !x.starts_with("di")
                    && !x.starts_with("bis")
                    && !x.starts_with("tri")
                    && !x.contains("carboxylate")
                    && (x.ends_with("carbamate") || x.ends_with("carbonate") || x.contains('-'))
                    && !salt_word(x) =>
                {
                    (0, Some(x))
                }
                _ => (2, None),
            };
            let acyl_ok = acyl.is_some_and(|r| r.ends_with("ate") && r.len() > 4 && r.bytes().all(|c| c.is_ascii_alphanumeric() || b"(),-'".contains(&c)));
            let yl: Option<(usize, &str)> = if h == "phenol" {
                Some((0, "phenyl"))
            } else if h == "benzenemethanol" || h == "benzyl alcohol" {
                Some((0, "benzyl"))
            } else if h.ends_with("anol") && h.bytes().all(|c| c.is_ascii_lowercase()) {
                Some((h.len() - 4, "yl"))
            } else {
                None
            };
            if let (true, Some((keep, lit)), true, true) = (acyl_ok, yl, stereo.is_empty(), esters.is_empty() && salts.is_empty()) {
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                if keep > 0 {
                    pieces.push(Piece::Src(head.start..head.start + keep));
                }
                pieces.push(Piece::Lit(lit, head.end));
                pieces.push(Piece::Lit(" ", m.start));
                pieces.push(Piece::Src(m.start + skip..m.start + skip + acyl.map_or(0, str::len)));
                for m2 in mods.iter().skip(1) {
                    pieces.push(Piece::Lit(" ", m2.start));
                    pieces.push(Piece::Src(m2.clone()));
                }
                return assemble(&n, &pieces);
            }
        }
        // NIST の誘導体名 `2-bromobenzyl alcohol, 3-methylbutyl ether`, `4-phenylphenol, acetate`,
        // `..., TMS`: 置換基を並べた ether に書き換える (ヒドロキシの H を置き換える)
        if subs.is_none() && stereo.is_empty() && esters.is_empty() && salts.is_empty() && !mods.is_empty() {
            let h_is_alcohol = t[head.clone()].ends_with(" alcohol");
            let deriv = |x: &str| -> Option<(usize, &'static str)> {
                if x.contains(' ') {
                    let r = x.strip_suffix(" ether")?;
                    return (!r.is_empty() && !r.contains(' ')).then_some((r.len(), ""));
                }
                // `2,5-difluorobenzyl alcohol, n-pentyl`: アルキルの語だけなら ether
                if h_is_alcohol && x.len() > 4 && x.ends_with("yl") && x.bytes().all(|c| c.is_ascii_lowercase() || c == b'-') && !x.ends_with("oyl") && !x.ends_with("carbonyl") {
                    return Some((x.len(), ""));
                }
                match x {
                    "TMS" | "TMS derivative" => return Some((0, "trimethylsilyl")),
                    "TBDMS" => return Some((0, "tert-butyldimethylsilyl")),
                    _ => {}
                }
                let r = x.strip_suffix("ate")?;
                (r.len() > 2 && r.chars().all(|c| c.is_ascii_alphanumeric() || "()-,'".contains(c))).then_some((r.len(), "yl"))
            };
            let ds: Vec<Option<(usize, &str)>> = mods.iter().map(|m| deriv(&t[m.clone()])).collect();
            if ds.iter().all(|d| d.is_some()) {
                let h = &t[head.clone()];
                let hend = if h.ends_with(" alcohol") { head.end - 8 } else { head.end };
                pieces.push(Piece::Src(head.start..hend));
                for (m, d) in mods.iter().zip(&ds) {
                    let (len, lit) = d.unwrap();
                    pieces.push(Piece::Lit(" ", m.start));
                    if len > 0 {
                        pieces.push(Piece::Src(m.start..m.start + len));
                    }
                    if !lit.is_empty() {
                        pieces.push(Piece::Lit(lit, m.start + len));
                    }
                }
                pieces.push(Piece::Lit(" ether", head.end));
                return assemble(&n, &pieces);
            }
        }
        let head_letter = t[head.clone()].starts_with(|c: char| c.is_ascii_alphabetic())
            && !["L-", "D-", "DL-"].iter().any(|x| t[head.clone()].starts_with(x));
        // `Benzylphenethylamine, N-methoxycarbonyl-`: 母体が置換基で始まるならハイフンを残す
        // (methoxycarbonylbenzyl とつながらないように)
        let head_is_prefixed = {
            let h = t[head.clone()].to_ascii_lowercase();
            ["benzyl", "phenethyl"].iter().any(|p| h.starts_with(p) && h.len() > p.len() + 7)
                && t[subs.clone().unwrap_or(0..0)].trim_end_matches('-').ends_with(|c: char| c.is_ascii_lowercase())
        };
        // `Glycine, N-acetyl-, L-` → N-acetyl-L-glycine: アミノ酸の L/D は母体の直前
        let is_ld = |r: &std::ops::Range<usize>| matches!(&t[r.clone()], "L-" | "D-" | "DL-");
        let front = |pieces: &mut Vec<Piece>| {
            for st in stereo.iter().filter(|r| !is_ld(r)) {
                pieces.push(Piece::Src(st.clone()));
            }
            let ld: Vec<_> = stereo.iter().filter(|r| is_ld(r)).collect();
            if let Some(sb) = &subs {
                if !ld.is_empty() {
                    pieces.push(Piece::Src(sb.clone()));
                } else if head_letter && !head_is_prefixed {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                } else {
                    pieces.push(Piece::Src(sb.clone()));
                }
            }
            for st in ld {
                pieces.push(Piece::Src(st.clone()));
            }
        };
        if esters.is_empty() && !salts.is_empty() && acid_to_ate(&t, head.clone()).is_none() {
            // 酸でない母体 `Octanamide, N-hydroxy-, potassium salt` → `N-hydroxyOctanamide potassium salt`
            // (金属の塩は組み立ての後で最も酸性の H を除く)
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
            for sl in &salts {
                pieces.push(Piece::Lit(" ", sl.start));
                pieces.push(Piece::Src(sl.start..sl.end + 5));
            }
            return assemble(&n, &pieces);
        }
        if !esters.is_empty() || !salts.is_empty() {
            let Some((keep, ending)) = acid_to_ate(&t, head.clone()) else { return n };
            for (i, e) in esters.iter().chain(salts.iter()).enumerate() {
                if i > 0 {
                    pieces.push(Piece::Lit(" ", e.start));
                }
                pieces.push(Piece::Src(e.clone()));
            }
            // `Carbamic acid, dimethyl-, 1,2-phenylene ester`: 2 価・3 価のアルコールの基は酸の数を明示する
            // (`1,2-phenylene bis(dimethylcarbamate)`; `dimethylcarbamate` の di を倍数と読まない)
            let mult = match esters.as_slice() {
                [e] if salts.is_empty() && !t[e.clone()].contains(' ') => {
                    let w = t[e.clone()].to_ascii_lowercase();
                    if w.ends_with("triyl") {
                        Some("tris(")
                    } else if w.ends_with("diyl") || w.ends_with("ylene") {
                        Some("bis(")
                    } else {
                        None
                    }
                }
                _ => None,
            };
            pieces.push(Piece::Lit(" ", head.start));
            if let Some(m) = mult {
                pieces.push(Piece::Lit(m, head.start));
            }
            front(&mut pieces);
            pieces.push(Piece::Src(keep.clone()));
            pieces.push(Piece::Lit(ending, keep.end));
            if mult.is_some() {
                pieces.push(Piece::Lit(")", keep.end));
            }
        } else if let Some((sb, close_at)) = subs.clone().and_then(|sb| closed_mult(&t[sb.clone()]).map(|c| (sb.clone(), sb.start + c))) {
            // `Piperazine, 1,1'-methylenebis(4-phenyl)-` → 1,1'-methylenebis(4-phenylpiperazine)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            pieces.push(Piece::Src(sb.start..close_at));
            pieces.push(Piece::Src(head.clone()));
            pieces.push(Piece::Src(close_at..close_at + 1));
        } else if let Some(sb) = subs.clone().filter(|sb| {
            let x = &t[sb.clone()];
            ["bis-", "tris-", "tetrakis-"].iter().any(|m| x.ends_with(m)) || open_bracket(x)
        }) {
            // CAS の乗法 `Benzene, 1,1'-methylenebis-` → 1,1'-methylenebis(benzene);
            // `Benzamide, N,N'-(...)bis(4-chloro-` → ...bis(4-chlorobenzamide)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if open_bracket(&t[sb.clone()]) {
                // 閉じる括弧は開いた括弧に合わせる (`6,6'-oxybis[2,3-diphenyl-`)
                let x = &t[sb.clone()];
                let mut depth = 0i32;
                let mut close = ")";
                for c in x.chars().rev() {
                    match c {
                        ')' | ']' | '}' => depth += 1,
                        '(' | '[' | '{' if depth == 0 => {
                            close = match c {
                                '[' => "]",
                                '{' => "}",
                                _ => ")",
                            };
                            break;
                        }
                        '(' | '[' | '{' => depth -= 1,
                        _ => {}
                    }
                }
                // `bis[trimethyl-` + Silane → bis[trimethylsilane] (語の末尾のハイフンは落とす)
                let xb = x.as_bytes();
                let drop_hy = head_letter && xb.len() >= 2 && xb[xb.len() - 1] == b'-' && xb[xb.len() - 2].is_ascii_lowercase();
                pieces.push(Piece::Src(sb.start..sb.end - usize::from(drop_hy)));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(close, head.end));
            } else {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit("(", head.start));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(")", head.end));
            }
        } else if matches!(
            t[head.clone()].to_ascii_lowercase().as_str(),
            "ether" | "ketone" | "sulfide" | "disulfide" | "sulfone" | "sulfoxide" | "peroxide" | "selenide"
        ) && (subs.is_some() || !mods.is_empty())
        {
            // `Ether, bis(m-nitrobenzyl)-` → bis(m-nitrobenzyl) ether; `Ketone, methyl phenyl`
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if let Some(sb) = &subs {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit(" ", sb.end));
            }
            for m in &mods {
                pieces.push(Piece::Src(m.clone()));
                pieces.push(Piece::Lit(" ", m.end));
            }
            pieces.push(Piece::Src(head.clone()));
            return assemble(&n, &pieces);
        } else if subs.is_some() || !stereo.is_empty() {
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
        } else if !mods.is_empty()
            && mods.iter().all(|m| {
                // `Pyridine, 1-oxide`, `1,2,3-Oxathiazin-4(3H)-one, 2,2-dioxide`: 置換基なしで N-オキシドだけ
                let x = t[m.clone()].to_ascii_lowercase();
                x.split_once('-').is_some_and(|(l, w)| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || c == b',' || c == b'\'') && matches!(w, "oxide" | "dioxide" | "trioxide" | "tetraoxide"))
            })
        {
            pieces.push(Piece::Src(head.clone()));
        } else {
            return n;
        }
        let hyd_mod = mods.len() == 1 && t[mods[0].clone()].ends_with("hydrazide");
        for m in mods {
            pieces.push(Piece::Lit(" ", m.start));
            pieces.push(Piece::Src(m));
        }
        let out = assemble(&n, &pieces);
        // `Glycine, N-methyl-, 2-(benzylidene)hydrazide`: 戻した名前をアミノ酸のヒドラジドに
        if hyd_mod && !out.text.contains(", ") {
            return uninvert(out);
        }
        return out;
    }
    // `5-ethylthiophene-2-carboxylic acid methyl ester`, `glycine ethyl ester hydrochloride`
    let salt_tail = [" hydrochloride", " hydrobromide", " monohydrochloride", " dihydrochloride", " tosylate", " p-toluenesulfonate", " trifluoroacetate"]
        .iter()
        .find(|s| t.ends_with(*s))
        .copied()
        .unwrap_or("");
    let body_end = t.len() - salt_tail.len();
    // `4-(...)butyric acid sodium salt` → sodium 4-(...)butyrate
    for cat in ["sodium", "potassium", "lithium", "disodium", "dipotassium", "calcium", "magnesium", "ammonium"] {
        let tail = format!(" {cat} salt");
        if let Some(body) = t.strip_suffix(tail.as_str()) {
            if body.ends_with(" acid") && !body[..body.len() - 5].contains(' ') {
                if let Some((keep, ending)) = acid_to_ate(&t, 0..body.len()) {
                    let cat_r = body.len() + 1..body.len() + 1 + cat.len();
                    pieces.push(Piece::Src(cat_r));
                    pieces.push(Piece::Lit(" ", 0));
                    pieces.push(Piece::Src(keep.clone()));
                    pieces.push(Piece::Lit(ending, keep.end));
                    return assemble(&n, &pieces);
                }
            }
        }
    }
    if t[..body_end].ends_with(" ester") {
        let ester_end = body_end - 6;
        let head = t.rfind(" acid ").map(|k| 0..k + 5).or_else(|| t.find(' ').map(|k| 0..k));
        if let Some(head) = head.filter(|h| h.end < ester_end) {
            let est = head.end + 1..ester_end;
            // 先頭の立体記述子 `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester` は全体の前に残す
            // (どちらの語の立体中心かは組み立てで決まる)
            // ロカントのない R/S 1 つだけ (`(2S,4R)-` は酸の側の番号、`(E)-` は酸の側の二重結合のことが多い)。
            // 酸の側で立体中心が見つからなかったときの読み直し (LEAD_STEREO_FRONT) でだけ
            let lead = if LEAD_STEREO_FRONT.with(|c| c.get()) && (t.starts_with("(S)-") || t.starts_with("(R)-")) { 4 } else { 0 };
            let head = lead..head.end;
            if let Some((keep, ending)) = acid_to_ate(&t, head) {
                if lead > 0 {
                    pieces.push(Piece::Src(0..lead));
                }
                pieces.push(Piece::Src(est));
                pieces.push(Piece::Lit(" ", 0));
                pieces.push(Piece::Src(keep.clone()));
                pieces.push(Piece::Lit(ending, keep.end));
                pieces.push(Piece::Src(body_end..t.len()));
                return assemble(&n, &pieces);
            }
        }
    }
    // `thiophene-2-carboxylic acid (2-p-tolyl-ethyl)-amide`, `benzoic acid cyclopropylamide`,
    // `propane-2-sulfonic acid phenylamide`: N 置換アミドに直す
    // `benzoic acid [benzylidene]-hydrazide`, `acetic acid 2-phenylhydrazide`: N'-置換ヒドラジド
    let hyd = t[..body_end].ends_with("hydrazide");
    if t[..body_end].ends_with("amide") || hyd {
        // `N-methylglycine 2-(benzylidene)hydrazide` → 1-(N-methylglycyl)-2-(benzylidene)hydrazine
        // (glycine の N と hydrazide の N を分けるためアシルにする)
        let aa = if hyd && !t[..body_end].contains(" acid ") {
            t.find(' ').filter(|&k| {
                let w = t[..k].to_ascii_lowercase();
                k < body_end && !t[k + 1..body_end].contains(' ') && ["glycine", "alanine", "valine", "leucine", "proline", "serine", "sarcosine"].iter().any(|a| w.ends_with(a))
            })
        } else {
            None
        };
        if let Some(k) = aa {
            let mut r0 = k + 1;
            if t[r0..].starts_with("2-") || t[r0..].starts_with("N'-") {
                r0 = t[r0..].find('-').map_or(r0, |x| r0 + x + 1);
            }
            let mut r1 = body_end - 9;
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            // 先頭の立体記述子 `(Z)-` は前に残す
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    if t[1..c].chars().all(|ch| ch.is_ascii_digit() || "RSEZrs,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            pieces.push(Piece::Lit("1-(", lead));
            pieces.push(Piece::Src(lead..k - 3));
            pieces.push(Piece::Lit("yl)", k - 3));
            if r1 > r0 {
                pieces.push(Piece::Lit("-2-(", r0));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit(")", r1));
            }
            pieces.push(Piece::Lit("hydrazine", body_end));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
        // `biphenyl-4-sulfonic acid-(4-hydroxybutyl)-methyl-amide`: acid の後の空白がハイフン
        if let Some(k) = t[..body_end].rfind(" acid ").or_else(|| t[..body_end].rfind(" acid-").filter(|&k| !hyd && t[k + 6..body_end].contains(|c: char| c.is_ascii_lowercase()))) {
            let stem = &t[..k];
            let lo = stem.to_ascii_lowercase();
            let (cut, ending) = if lo.ends_with("carboxylic") {
                if hyd { (k - 6, "ohydrazide") } else { (k - 4, "amide") }
            } else if lo.ends_with("sulfonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("oic") && !lo.ends_with("carbamic") {
                (k - 3, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("ic") && !lo.ends_with("carbamic") && !lo.ends_with("sulfamic") && !lo.ends_with("carbonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else {
                return n;
            };
            let mut r0 = k + 6;
            if hyd && t[r0..].starts_with("2-") {
                r0 += 2;
            }
            // `acetic acid N'-(3-chloro-2-methylphenyl)hydrazide`: N' は書き足すので落とす
            if hyd && t[r0..].starts_with("N'-") {
                r0 += 3;
            }
            let mut r1 = body_end - if hyd { 9 } else { 5 };
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            let r = &t[r0..r1.max(r0)];
            if r.contains(' ') {
                return n;
            }
            // 先頭の立体記述子 `(2S,5R)-` の後に N-置換基を置く
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    let inner = &t[1..c];
                    if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "RSEZrsac,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            // `acid (2-hydroxy-ethyl)-methyl-amide`, `acid isobutyl-[2-(...)ethyl]-amide`: 置換基 2 つ (N,N)
            let parts = amide_n_parts(r);
            if !hyd && parts.len() == 2 {
                for (a, b) in &parts {
                    let x = &r[*a..*b];
                    let wrapped = matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1);
                    pieces.push(Piece::Lit("N-", lead));
                    if !wrapped {
                        pieces.push(Piece::Lit("(", lead));
                    }
                    pieces.push(Piece::Src(r0 + a..r0 + b));
                    if !wrapped {
                        pieces.push(Piece::Lit(")", lead));
                    }
                    pieces.push(Piece::Lit("-", lead));
                }
            } else if !hyd && (r.starts_with("di") && !r.starts_with("diphenylmethyl") || r.starts_with("bis")) && !r[2..].contains('-') {
                // `acid dimethylamide`, `acid diethyl-amide` = N,N-
                pieces.push(Piece::Lit("N,N-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && ["N-", "N'-", "N,N-", "N',N'-", "N,N'-"].iter().any(|x| r.starts_with(x)) {
                // `quinoxaline-6-carboxylic acid N-methylhydrazide`: 自分のロカントを持つ
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && (r.contains("-N'-") || r.contains("-N-")) {
                // `benzoic acid N'-acetyl-N'-isopropyl-hydrazide`: 置換基の並びにロカントがある
                pieces.push(Piece::Lit("N'-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if !r.is_empty() {
                let wrapped = matches!(r.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(r) == Some(r.len() - 1);
                pieces.push(Piece::Lit(if hyd { "N'-" } else { "N-" }, lead));
                if !wrapped {
                    pieces.push(Piece::Lit("(", lead));
                }
                pieces.push(Piece::Src(r0..r1));
                if !wrapped {
                    pieces.push(Piece::Lit(")", lead));
                }
                pieces.push(Piece::Lit("-", lead));
            }
            pieces.push(Piece::Src(lead..cut));
            pieces.push(Piece::Lit(ending, cut));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
    }
    n
}

/// `X acid` → `X-ate` の語尾 (ic → ate, ous → ite)。戻り値は (残す範囲, 付ける語尾)。
fn acid_to_ate(t: &str, r: std::ops::Range<usize>) -> Option<(std::ops::Range<usize>, &'static str)> {
    let h = &t[r.clone()];
    // アミノ酸 `glycine` → glycinate, `tryptophan` → tryptophanate
    if !h.contains(' ') {
        let h = h.to_ascii_lowercase();
        for row in AA {
            if h.ends_with(&format!("{}e", row.0)) && row.0.ends_with("in") {
                return Some((r.start..r.end - 1, "ate"));
            }
            if h.ends_with(row.0) && row.0 == "tryptophan" {
                return Some((r.clone(), "ate"));
            }
        }
    }
    // `Phenol, 4-bromo-, sodium salt` → sodium 4-bromophenolate
    if !h.contains(' ') && h.ends_with("ol") {
        return Some((r, "ate"));
    }
    let stem = h.strip_suffix(" acid")?;
    if stem.ends_with("ic") {
        Some((r.start..r.start + stem.len() - 2, "ate"))
    } else if stem.ends_with("ous") {
        Some((r.start..r.start + stem.len() - 3, "ite"))
    } else {
        None
    }
}

/// アミドの語の N 置換基 `(2-hydroxy-ethyl)-methyl` を最上位の `-` で分ける。
/// 分けた各部分は括弧で包まれているか、数字を含まない `...yl` であること。
fn amide_n_parts(r: &str) -> Vec<(usize, usize)> {
    let b = r.as_bytes();
    let mut depth = 0i32;
    let mut cuts = vec![];
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i + 1 < b.len() && (b[i + 1].is_ascii_lowercase() || matches!(b[i + 1], b'(' | b'[')) => cuts.push(i),
            _ => {}
        }
    }
    let mut parts = vec![];
    let mut last = 0;
    for c in cuts.into_iter().chain(std::iter::once(b.len())) {
        parts.push((last, c));
        last = c + 1;
    }
    let ok = |&(a, e): &(usize, usize)| {
        let x = &r[a..e];
        !x.is_empty() && (matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1) || x.ends_with("yl") && !x.contains(|c: char| c.is_ascii_digit() || c == '-'))
    };
    if parts.len() >= 2 && parts.iter().all(ok) {
        parts
    } else {
        vec![]
    }
}

/// CAS の置換基の並びが `...bis(4-phenyl)-` (乗法の括弧を閉じている) なら、その閉じ括弧の位置。
fn closed_mult(x: &str) -> Option<usize> {
    let b = x.as_bytes();
    if b.len() < 4 || b[b.len() - 1] != b'-' || !matches!(b[b.len() - 2], b')' | b']') {
        return None;
    }
    let close = b.len() - 2;
    let mut depth = 0i32;
    let mut open = None;
    for i in (0..=close).rev() {
        match b[i] {
            b')' | b']' | b'}' => depth += 1,
            b'(' | b'[' | b'{' => {
                depth -= 1;
                if depth == 0 {
                    open = Some(i);
                    break;
                }
            }
            _ => {}
        }
    }
    let open = open?;
    let pre = x[..open].to_ascii_lowercase();
    let m = ["bis", "tris", "tetrakis"].iter().find(|m| pre.ends_with(**m))?;
    // 乗法なら倍数の前に多価の基 (`methylenebis`, `(...diyl)bis`)。`N,N'-bis(4-hydroxyphenyl)-` は置換基
    let before = pre[..pre.len() - m.len()].bytes().last()?;
    if !(before.is_ascii_alphabetic() || matches!(before, b')' | b']')) {
        return None;
    }
    // 中身は置換基の接頭語で終わる (`4-phenyl`, `2-chloro`)。`bis(2-chloroethyl)-` のような置換基そのものは除く
    let inner = &x[open + 1..close];
    let last = inner.bytes().last()?;
    if !last.is_ascii_alphabetic() || !inner.contains('-') || !inner.as_bytes()[0].is_ascii_digit() {
        return None;
    }
    // 乗法の母体の前には多価の基 (`methylene`, `(...diyl)`, `oxy`) が要る: `1,1'-` のようにプライム付きの
    // ロカントで始まる
    if !x.contains('\'') {
        return None;
    }
    Some(close)
}

/// 倒置を戻した後の CAS の形: 後ろに置いた `(3R,4R)-rel-` を前へ、`hydrochloride (1:2)` を
/// `dihydrochloride` に、`...dimethylPropylamine` (頭の語) を `propan-1-amine` にする。
pub(super) fn cas_after_uninvert(mut n: Normalized) -> Normalized {
    // `(3R,4R)-rel-3-methyl...` → `rel-(3R,4R)-3-methyl...`
    {
        let t = n.text.clone();
        if t.starts_with('(') {
            if let Some(c) = matching_close(&t) {
                for q in ["-rel-", "-rac-"] {
                    if t[c + 1..].starts_with(q) {
                        let pieces = [Piece::Lit(&q[1..], 0), Piece::Src(0..c + 2), Piece::Src(c + 1 + q.len()..t.len())];
                        n = assemble(&n, &pieces);
                        break;
                    }
                }
            }
        }
    }
    for (salt, mult) in [(" hydrochloride (1:2)", "di"), (" hydrochloride (1:3)", "tri"), (" hydrobromide (1:2)", "di")] {
        let t = n.text.clone();
        if let Some(k) = t.find(salt) {
            let word = &salt[1..salt.len() - 6];
            let pieces = [Piece::Src(0..k + 1), Piece::Lit(mult, k + 1), Piece::Lit(word, k + 1), Piece::Src(k + salt.len()..t.len())];
            n = assemble(&n, &pieces);
        }
    }
    for (head, to) in [("Methylamine", "methanamine"), ("Ethylamine", "ethanamine"), ("Propylamine", "propan-1-amine"), ("Butylamine", "butan-1-amine")] {
        let t = n.text.clone();
        if let Some(k) = t.find(head) {
            let end = k + head.len();
            let closed = t[end..].chars().next().is_none_or(|c| !c.is_ascii_alphanumeric());
            if k > 0 && closed {
                n = n.replaced(k..end, to);
            }
        }
    }
    n
}

/// CAS の索引の版 `(9CI)`, `(8CI)` を落とす。
pub(super) fn drop_cas_index(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut pieces = Vec::new();
    let mut last = 0;
    // `(9CI)`, `(7CI,8CI)`, `(8CI,9CI)`
    let b = t.as_bytes();
    let mut k = 0;
    while let Some(off) = t[k..].find('(') {
        let st = k + off;
        let mut q = st + 1;
        let mut n = 0;
        while q + 3 <= b.len() && b[q].is_ascii_digit() && &b[q + 1..q + 3] == b"CI" {
            n += 1;
            q += 3;
            if b.get(q) == Some(&b',') {
                q += 1;
            } else {
                break;
            }
        }
        if n > 0 && b.get(q) == Some(&b')') {
            let start = if st > 0 && b[st - 1] == b' ' { st - 1 } else { st };
            if start >= last {
                pieces.push(Piece::Src(last..start));
                last = q + 1;
            }
            k = q + 1;
        } else {
            k = st + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS `Benzamide, 3,4-dimethoxy-N-(3-dimethylaminopropyl)thio-`: 置換基の最後の `thio-` はアミドの O を S に
/// 置き換える (thiobenzamide)。`)thio-` と `-oxythio-` (`p-propoxythio-`) のときだけ。
pub(super) fn cas_thioamide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let head = &t[..k];
    let hl = head.to_ascii_lowercase();
    if !head.bytes().all(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    let new_head: String = if hl == "benzamide" {
        "benzenecarbothioamide".into()
    } else if hl == "acetamide" {
        "ethanethioamide".into()
    } else if let Some(r) = hl.strip_suffix("carboxamide") {
        format!("{r}carbothioamide")
    } else if let Some(r) = hl.strip_suffix("anamide") {
        format!("{r}anethioamide")
    } else {
        return n;
    };
    let rest = &t[k + 2..];
    let end = rest.find(", ").unwrap_or(rest.len());
    let subs = &rest[..end];
    let Some(body) = subs.strip_suffix("thio-") else { return n };
    if !(body.ends_with(')') || body.ends_with("oxy")) || body.contains(' ') {
        return n;
    }
    let s0 = k + 2;
    let pieces = vec![
        Piece::Lit(&new_head, 0),
        Piece::Src(k..s0 + body.len()),
        Piece::Lit("-", s0 + body.len()),
        Piece::Src(s0 + subs.len()..t.len()),
    ];
    assemble(&n, &pieces)
}

/// CAS の `Urea, 1-phenyl-2-thio-` (= `1-phenyl-2-thiourea`), `Pseudourea, 2-ethyl-2-thio-`:
/// 2 位 (C=O の O) を S にした urea は thiourea, pseudourea は isothiourea。
pub(super) fn cas_thio_urea(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (from, to) in [("2-thiopseudourea", "isothiourea"), ("2-thiourea", "thiourea")] {
        if let Some(k) = lo.find(from) {
            if k > 0 && !matches!(t.as_bytes()[k - 1], b'-' | b' ' | b'(' | b'[') {
                continue;
            }
            // 前のハイフンも外す (`1-phenyl-2-thiourea` → `1-phenylthiourea`)
            let s0 = if k > 0 && t.as_bytes()[k - 1] == b'-' { k - 1 } else { k };
            return cas_thio_urea(n.replaced(s0..k + from.len(), to));
        }
    }
    // `1-ethyl-2-thio-1-(o-tolyl)urea` (CAS の倒置を戻したもの): 2-thio- が途中にある
    for (tail, to) in [("pseudourea", "isothiourea"), ("urea", "thiourea")] {
        if !lo.ends_with(tail) || lo.ends_with(&format!("thio{tail}")) {
            continue;
        }
        let e = t.len() - tail.len();
        let b = lo.as_bytes();
        let mut depth = 0i32;
        let mut hit = None;
        for i in 0..e {
            match b[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            if depth == 0 && lo[i..].starts_with("2-thio-") && (i == 0 || b[i - 1] == b'-') && i + 7 <= e {
                hit = Some(i);
                break;
            }
        }
        if let Some(i) = hit {
            return assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 7..e), Piece::Lit(to, e)]);
        }
    }
    n
}

/// CAS の見出し `Phenylacetamide, N-ethyl-N-(3-methylphenyl)-`: 元素のロカントの接頭語だけなら
/// phenyl は酢酸の 2 位 (`(3-methylphenyl)phenyl` と入れ子に読まない)。
/// 数字のロカント (`Phenylacetic acid, 4-chloro-`) は環のものなのでそのまま。
pub(super) fn cas_phenylacet_heading(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find("Phenylacet") else { return n };
    if k == 0 {
        return n;
    }
    let head = &t[..k];
    let mut depth = 0;
    let mut digit = false;
    for c in head.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() => digit = true,
            _ => {}
        }
    }
    if digit || head.contains(' ') {
        return n;
    }
    let lit = if head.ends_with('-') { "2-p" } else { "-2-p" };
    n.replaced(k..k + 1, lit)
}

/// CAS の見出しの区切りの空白の抜け `Cholestan-6-one,3-hydroxy-, (3b,5a)-`: 語 (小文字 2 字) の後の
/// `,` + 数字は区切り (ロカントの並び `3,17` や `4a,8a` は数字の後)。後の部分がハイフンで終わるときだけ。
pub(super) fn cas_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    if !t.contains(", ") {
        return n;
    }
    let mut at = vec![];
    for i in 2..b.len().saturating_sub(1) {
        let depth: i32 = b[..i].iter().map(|&c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum();
        // `alpha,3,3-trimethyl` (CAS の鎖の位置) は区切りでない
        let word_start = t[..i].rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
        let greek = matches!(&t[word_start..i], "alpha" | "beta" | "gamma" | "delta" | "epsilon" | "omega");
        if depth == 0 && !greek && b[i] == b',' && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase() && b[i + 1].is_ascii_digit() {
            // 次の区切りまでがハイフンで終わる部分 (置換基の部分)
            let rest = &t[i + 1..];
            let seg = rest.find(", ").map_or(rest, |e| &rest[..e]);
            if seg.ends_with('-') && !seg.contains(' ') {
                at.push(i + 1);
            }
        }
    }
    if at.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for &p in &at {
        pieces.push(Piece::Src(last..p));
        pieces.push(Piece::Lit(" ", p));
        last = p;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS `Benzenemethanol, ..., methanesulfonate (salt)`, `Ethanamine, ..., ethanedioate (salt)`: 中性の塩基と酸の
/// 塩 → `..., compd. with methanesulfonic acid` (成分の並び)。陽イオンの母体 (`Phosphonium, ..., formate (salt)`)
/// は陰イオンのまま。`..., acetate (+-)-` (コンマのない旋光の記号) は `..., acetate, (+-)-` に
pub(super) fn cas_salt_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for r in [" (+-)-", " (+/-)-", " (+)-", " (-)-"] {
        if let Some(body) = t.strip_suffix(r) {
            let last = body.rsplit(", ").next().unwrap_or("");
            if body.contains(", ") && !last.contains(' ') && (last.ends_with("ate") || last.ends_with("ide")) {
                let k = body.len();
                return cas_salt_word(n.inserted(k, ","));
            }
        }
    }
    let Some(body) = t.strip_suffix(" (salt)") else { return n };
    let Some(c) = body.rfind(", ") else { return n };
    let y = &body[c + 2..];
    let head = body.split(", ").next().unwrap_or("").to_ascii_lowercase();
    if head.ends_with("ium") {
        return assemble(&n, &[Piece::Src(0..body.len())]);
    }
    let ly = y.to_ascii_lowercase();
    let acid = match ly.as_str() {
        "sulfate" => "sulfuric acid".to_string(),
        "phosphate" => "phosphoric acid".to_string(),
        "tartrate" => "tartaric acid".to_string(),
        _ if !ly.contains(' ') && ly.ends_with("ate") && ly.len() > 4 => format!("{}ic acid", &y[..y.len() - 3]),
        _ => return n,
    };
    let lit = format!(", compd. with {acid}");
    assemble(&n, &[Piece::Src(0..c), Piece::Lit(&lit, c)])
}

/// CAS の閉じていない乗法 `Ammonium, (2-butynylene)bis(triethyl-, dichloride`,
/// `Silane, 1,1'-(1,2-ethanediyl)bis(1,1-dichloro-1-methyl-`: 開いた bis( の中に母体を入れて閉じる
/// (`(2-butynylene)bis(triethylammonium) dichloride`)。後ろの語は対イオンだけ
pub(super) fn cas_open_multiplied(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts: Vec<&str> = t.split(", ").collect();
    if parts.len() < 2 {
        return n;
    }
    let parent = parts[0];
    let subs = parts[1];
    if parent.is_empty() || !parent.bytes().all(|c| c.is_ascii_alphabetic()) || !subs.ends_with('-') {
        return n;
    }
    // 閉じていない括弧が 1 つで、その前が bis/tris
    let mut stack: Vec<usize> = Vec::new();
    for (k, c) in subs.char_indices() {
        match c {
            '(' | '[' => stack.push(k),
            ')' | ']' if stack.pop().is_none() => return n,
            _ => {}
        }
    }
    let [open] = stack.as_slice() else { return n };
    let lo = subs[..*open].to_ascii_lowercase();
    if !["bis", "tris", "tetrakis"].iter().any(|m| lo.ends_with(m)) {
        return n;
    }
    let rest = &parts[2..];
    let ion = |w: &str| {
        let w = w.trim().to_ascii_lowercase();
        let w = ["di-", "tri-", "tetra-", "di", "tri", "tetra"].iter().find_map(|m| w.strip_prefix(m)).unwrap_or(&w).to_string();
        w.ends_with("ide") || w.ends_with("ate") && !w.contains(' ')
    };
    if !rest.iter().all(|w| ion(w)) {
        return n;
    }
    let close = if subs.as_bytes()[*open] == b'(' { ")" } else { "]" };
    let mut out = format!("{}{}{}", &subs[..subs.len() - 1], parent.to_ascii_lowercase(), close);
    for w in rest {
        out.push(' ');
        out.push_str(w.trim());
    }
    // 写像は全体を 1 つの置き換えにする
    replace_hits(n, vec![(0, t.len(), out)])
}

/// CAS `5-(3-heptanon-1-yl)` → `5-(3-oxoheptan-1-yl)`。
pub(super) fn cas_alkanonyl(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let d = lo[i..].bytes().take_while(|c| c.is_ascii_digit()).count();
        let q = i + d;
        let Some(rest) = lo[q..].strip_prefix('-') else {
            i += 1;
            continue;
        };
        let Some(stem) = STEMS.iter().filter(|st| rest.starts_with(&format!("{st}anon-"))).max_by_key(|st| st.len()) else {
            i += 1;
            continue;
        };
        let r2 = &rest[stem.len() + 5..];
        let d2 = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
        if d2 == 0 || !r2[d2..].starts_with("-yl") || r2[d2 + 3..].starts_with("idene") || r2[d2 + 3..].starts_with("ene") {
            i += 1;
            continue;
        }
        let end = q + 1 + stem.len() + 5 + d2 + 3;
        hits.push((i, end, format!("{}-oxo{}an-{}-yl", &lo[i..q], stem, &r2[..d2])));
        i = end;
    }
    replace_hits(n, hits)
}

/// CAS `2,4-cyclopentadien-1-ylidenemethyl` → `cyclopenta-2,4-dien-1-ylidenemethyl` (前のロカントが
/// 外の基のものと読まれないように)。括弧に入っていない入れ子のときだけ要る。
pub(super) fn cas_cycloalkenyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let ll = lo[i..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        let locs = &lo[i..i + ll];
        let q = i + ll;
        let Some(rest) = lo[q..].strip_prefix("-cyclo") else {
            i += 1;
            continue;
        };
        let stem_len = rest.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let word = &rest[..stem_len];
        let n_locs = locs.split(',').filter(|x| !x.is_empty()).count();
        let found = [("trien", 3usize), ("dien", 2), ("en", 1)].iter().find_map(|(e, k)| word.strip_suffix(e).map(|st| (st, *e, *k)));
        let Some((stem, ending, k)) = found else {
            i += 1;
            continue;
        };
        // `cyclopentadien` = cyclopenta + dien
        let stem = if k > 1 { stem.strip_suffix('a').unwrap_or(stem) } else { stem };
        // 語の後は `-1-yl` / `-1-ylidene`
        let after = &rest[stem_len..];
        let yl_ok = after.strip_prefix('-').is_some_and(|x| {
            let d = x.bytes().take_while(|c| c.is_ascii_digit()).count();
            d > 0 && x[d..].starts_with("-yl")
        });
        if k != n_locs || !yl_ok || !matches!(stem, "prop" | "but" | "pent" | "hex" | "hept" | "oct" | "non" | "dec") {
            i += 1;
            continue;
        }
        let a = if k > 1 { "a" } else { "" };
        let end = q + 6 + stem_len;
        hits.push((i, end, format!("cyclo{stem}{a}-{locs}-{ending}")));
        i = end;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (st, en, lit) in &hits {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(lit, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS・PubChem の `2-benzofuranyl`, `3-benzothienyl` は benzofuran-2-yl (`2-benzofuran` = isobenzofuran と読まない)
pub(super) fn cas_benzofuranyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for stem in ["benzofuranyl", "benzothienyl", "benzothiophenyl"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let base = &stem[..stem.len() - 2];
            let base = if base == "benzothien" { "benzothiophen" } else { base };
            let lit = format!("1-{base}-{}-yl", b[i - 2] as char);
            return cas_benzofuranyl(n.replaced(i - 2..i + stem.len(), &lit));
        }
    }
    // `2-benzofuranol`, `3-benzothiophenecarboxylic acid` (CAS): 接尾語が続く。`2-benzofuran` (isobenzofuran) ではない
    for (stem, base) in [("benzofuran", "benzofuran"), ("benzothiophene", "benzothiophen"), ("benzothiophen", "benzothiophen")] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            let j = i + stem.len();
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let rest = &lo[j..];
            if !rest.starts_with(|c: char| c.is_ascii_lowercase()) || rest.starts_with("yl") || rest.starts_with('e') || rest.starts_with("one") {
                continue;
            }
            let lit = format!("1-{base}-{}-", b[i - 2] as char);
            return cas_benzofuranyl(n.replaced(i - 2..j, &lit));
        }
    }
    n
}

/// CAS の `3,4-dihydro-1(2H)-quinolinyl` = `3,4-dihydro-2H-quinolin-1-yl` (付加水素付きの環の基)。
pub(super) fn cas_added_h_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // (ロカントの始め, 付加水素, 語幹の始め, 語幹の終わり, ロカント)
    let mut edits: Vec<(usize, String, usize, usize, String)> = vec![];
    let mut skip_to: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_lowercase() && b.get(j + 1) == Some(&b'(') {
            j += 1;
        }
        let Some(rest) = t[j..].strip_prefix('(') else {
            i = j.max(i + 1);
            continue;
        };
        let Some(close) = rest.find(')') else { break };
        let h = &rest[..close];
        let hok = h.len() >= 2 && h.len() <= 4 && h.ends_with('H') && h[..h.len() - 1].bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase());
        let ws = j + 1 + close + 1;
        if !hok || b.get(ws) != Some(&b'-') {
            i = j + 1;
            continue;
        }
        let ws = ws + 1;
        let wl = t[ws..].bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let w = &t[ws..ws + wl];
        // `octahydro-1(2H)-quinolin-1-yl` → octahydro-2H-quinolin-1-yl;
        // `4-phenyl-1(2H)-phthalazinon-2-yl` → 4-phenyl-1-oxophthalazin-2(1H)-yl
        let after = &t[ws + wl..];
        let yl_loc = after.strip_prefix('-').and_then(|r| {
            let d = r.bytes().take_while(|c| c.is_ascii_digit()).count();
            (d > 0 && r[d..].starts_with("-yl") && !r[d + 3..].starts_with(|c: char| c.is_ascii_lowercase() && c != 'i' && c != 'a' && c != 'm' && c != 'o' && c != 's' && c != 'c')).then(|| &r[..d])
        });
        if let Some(m) = yl_loc {
            let loc = &t[i..j];
            if w.len() > 6 && ["in", "en", "ol"].iter().any(|e| w.ends_with(e)) && m == loc {
                edits.push((i, h.to_string() + "-", ws, ws + wl, String::new()));
                i = ws + wl;
                continue;
            }
            if w.len() > 8 && ["inon", "olon"].iter().any(|e| w.ends_with(e)) && m != loc && loc.bytes().all(|c| c.is_ascii_digit()) {
                let end = ws + wl + 1 + m.len() + 3;
                edits.push((i, format!("{loc}-oxo"), ws, ws + wl - 2, format!("-{m}({loc}H)-yl")));
                // e.3 からの残りは `-M-yl` の後ろから
                edits.last_mut().unwrap().3 = ws + wl - 2;
                skip_to.push((ws + wl - 2, end));
                i = end;
                continue;
            }
        }
        // `quinolinyl`, `naphthalenylcarbonyl`: 語幹は in/en/ol で終わり、その後ろが yl
        let cut = w.find("yl").filter(|&k| k >= 4 && ["in", "en", "ol"].iter().any(|e| w[..k].ends_with(e)) && !["carbon", "sulfon", "acet"].iter().any(|x| w[..k].contains(x)));
        let Some(k) = cut else {
            i = j + 1;
            continue;
        };
        edits.push((i, h.to_string() + "-", ws, ws + k, format!("-{}-", &t[i..j])));
        i = ws + k;
    }
    if edits.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for e in &edits {
        pieces.push(Piece::Src(last..e.0));
        pieces.push(Piece::Lit(&e.1, e.0));
        pieces.push(Piece::Src(e.2..e.3));
        pieces.push(Piece::Lit(&e.4, e.3));
        last = skip_to.iter().find(|s| s.0 == e.3).map_or(e.3, |s| s.1);
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS の `N-1-naphthalenyl-`, `N'-5-isoquinolinyl-` (元素のロカントの後の置換基が自分の
/// ロカントを持つ) を `N-(1-naphthalenyl)-` にする。
pub(super) fn cas_element_locant_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 4 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if !(lead && matches!(b[i], b'N' | b'O' | b'S')) {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j] == b'\'' {
            j += 1;
        }
        if b.get(j) != Some(&b'-') {
            i += 1;
            continue;
        }
        let k0 = j + 1;
        let mut k = k0;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k == k0 {
            i += 1;
            continue;
        }
        if k < b.len() && b[k].is_ascii_lowercase() && b.get(k + 1) == Some(&b'-') {
            k += 1;
        }
        if b.get(k) != Some(&b'-') {
            if b.get(k) == Some(&b',') {
                if let Some(w) = cas_yl_extent(b, k0) {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
            }
            i += 1;
            continue;
        }
        let w0 = k + 1;
        let mut w = w0;
        while w < b.len() && b[w].is_ascii_lowercase() {
            w += 1;
        }
        if w - w0 < 4 || !t[w0..w].ends_with("yl") || !matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 置換基がさらにロカントや括弧を含む `N-1-oxa-9-azaspiro[5.5]undec-5-yl-`,
            // `N-1,1'-bi(cyclopropyl)-1-yl-`: 括弧の外で最初の `yl` + 区切りまで
            match cas_yl_extent(b, k0) {
                Some(w) => {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
                None => {
                    i += 1;
                    continue;
                }
            }
        }
        let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
        return cas_element_locant_yl(assemble(&n, &pieces));
    }
    n
}

/// `cas_element_locant_yl` の長い置換基の終わり (`yl` の次)。途中に別の元素ロカント
/// (`-N-`) や空白があれば None。
fn cas_yl_extent(b: &[u8], k0: usize) -> Option<usize> {
    let mut depth = 0i32;
    let mut w = k0;
    while w < b.len() {
        match b[w] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth < 0 {
                    return None;
                }
            }
            b' ' | b';' => return None,
            b'-' if depth == 0 && w > k0 && b.get(w + 1).is_some_and(|c| c.is_ascii_uppercase()) => return None,
            _ => {}
        }
        w += 1;
        if depth == 0 && w - k0 >= 6 && b[w - 2..w] == *b"yl" && matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 中身に英字の語と、少なくとも 1 つ内側のロカントか括弧
            let inner = &b[k0..w];
            let has_inner = inner.iter().skip_while(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')).any(|c| c.is_ascii_digit() || matches!(c, b'(' | b'['));
            return has_inner.then_some(w);
        }
    }
    None
}

/// CAS の転置後の `1-(2-methyl-1-naphthyl)methylTetrazol-5-amine` → `1-[(2-methyl-1-naphthyl)methyl]Tetrazol-5-amine`
pub(super) fn cas_bracket_then_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if i < 2 || b[i] != b'(' || b[i - 1] != b'-' || !b[i - 2].is_ascii_digit() {
            continue;
        }
        if i >= 3 && !matches!(b[i - 3], b'(' | b'[' | b',' | b'-' | b' ') && !b[i - 3].is_ascii_digit() {
            continue;
        }
        let mut d = 0i32;
        let mut close = None;
        for (j, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' => d += 1,
                b')' | b']' => {
                    d -= 1;
                    if d == 0 {
                        close = Some(j);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(c) = close else { continue };
        let w = b[c + 1..].iter().take_while(|x| x.is_ascii_lowercase()).count();
        let e = c + 1 + w;
        let word = &t[c + 1..e];
        if !["methyl", "ethyl", "propyl", "butyl", "carbonyl", "sulfonyl", "oxy", "thio", "amino"].contains(&word) || !b.get(e).is_some_and(|x| x.is_ascii_uppercase()) {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i..e), Piece::Lit("]", e), Piece::Src(e..t.len())];
        return cas_bracket_then_yl(assemble(&n, &pieces));
    }
    n
}

/// CAS の縮合名 `pyrimido[5,4-e]-1,2,4-triazine` と `imidazo[5,1-f][1,2,4]-triazine` を
/// `pyrimido[5,4-e][1,2,4]triazine` にする (縮合記述子の後の基本成分の複素原子ロカント)。
pub(super) fn cas_fusion_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i - 1] != b']' {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (`5,4-e`, `1,2-a`) または複素原子ロカント (`1,2,4`)
        let Some(o) = t[..i - 1].rfind('[') else { continue };
        let inner = &t[o + 1..i - 1];
        let fusion = inner.rsplit_once('-').is_some_and(|(l, r)| {
            !l.is_empty() && !r.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'' | b':')) && r.split(',').all(|x| (1..=2).contains(&x.len()) && x.bytes().all(|c| c.is_ascii_lowercase()))
        });
        let hetero = !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',');
        if !fusion && !hetero {
            continue;
        }
        if b[i] == b'-' && fusion {
            // `]-1,2,4-triazin`
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if j > i + 1 && b.get(j) == Some(&b'-') && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..j), Piece::Lit("]", j), Piece::Src(j + 1..b.len())];
                return cas_fusion_locants(assemble(&n, &pieces));
            }
        }
        if b[i] == b'-' && fusion && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `thieno[2,3-b]-pyridine`
            return cas_fusion_locants(n.removed(i..i + 1));
        }
        if b[i] == b'-' && hetero && o > 0 && b[o - 1] == b']' && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `[5,1-f][1,2,4]-triazin`
            return cas_fusion_locants(n.removed(i..i + 1));
        }
    }
    n
}

/// CAS のスピロの成分に付いた付加水素 `spiro[benzofuran-2(3H),1'-cycloheptane]`,
/// `spiro[isobenzofuran-1(3H),9'-[9H]xanthen]-3-one`: 括弧の付加水素を名前の頭の指示水素 `3H-spiro[...]` にする。
pub(super) fn cas_spiro_added_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("spiro[") else { return n };
    if lo[..i].ends_with("di") || lo[..i].ends_with("tri") {
        return n;
    }
    let Some(c) = matching_close(&t[i + 5..]).map(|k| i + 5 + k) else { return n };
    let b = t.as_bytes();
    let mut ind: Vec<String> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut depth = 0;
    let mut comp = 0;
    let mut k = i + 6;
    while k < c {
        match b[k] {
            b'(' | b'[' | b'{' => {
                // `-2(3H)` / `-[9H]`: 中が `数字[英字]'*H`
                let close = matching_close(&t[k..]).map(|x| k + x);
                if let Some(e) = close {
                    let inner = &t[k + 1..e];
                    let h = inner.strip_suffix(['H', 'h']).is_some_and(|x| !x.is_empty() && x.starts_with(|ch: char| ch.is_ascii_digit()) && x.chars().all(|ch| ch.is_ascii_alphanumeric() || ch == '\''));
                    let after_loc = b[k] == b'(' && k > 0 && (b[k - 1].is_ascii_digit() || b[k - 1] == b'\'') && matches!(b.get(e + 1), Some(b',' | b']' | b'-'));
                    let lead = b[k] == b'[' && k > 0 && b[k - 1] == b'-' && b.get(e + 1).is_some_and(|ch| ch.is_ascii_lowercase());
                    if h && (after_loc || lead) {
                        if after_loc {
                            let mut hh = inner.to_string();
                            if comp > 0 && !hh.contains('\'') {
                                hh.insert(hh.len() - 1, '\'');
                            }
                            ind.push(hh);
                        }
                        cuts.push((k, e + 1));
                        k = e + 1;
                        continue;
                    }
                }
                depth += 1;
            }
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 => comp += 1,
            _ => {}
        }
        k += 1;
    }
    if cuts.is_empty() {
        return n;
    }
    // 名前の頭 (spiro の前の hydro などを含む語の頭) に指示水素を置く
    let mut head = 0;
    let mut dep = 0i32;
    for (x, ch) in lo[..i].char_indices().rev() {
        match ch {
            ')' | ']' | '}' => dep += 1,
            '(' | '[' | '{' if dep == 0 => {
                head = x + 1;
                break;
            }
            '(' | '[' | '{' => dep -= 1,
            ' ' if dep == 0 => {
                head = x + 1;
                break;
            }
            _ => {}
        }
    }
    let lit = if ind.is_empty() { String::new() } else { format!("{}-", ind.join(",")) };
    let mut pieces: Vec<Piece> = vec![Piece::Src(0..head), Piece::Lit(&lit, head)];
    let mut last = head;
    for &(a, e) in &cuts {
        pieces.push(Piece::Src(last..a));
        last = e;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}
