//! 塩と混合物の言葉の書き方の違い: カンマのない `… acid triethylamine salt`、カンマのある `…, fumarate salt`、
//! CAS の `A, mixt. with B and C`、`2'-Deoxyadenosine-5'-triphosphate`。

use crate::ParseResult;

/// `5-Iodo-2'-deoxyuridine Triphosphate`, `2'-Deoxyadenosine-5'-triphosphate trisodium salt`
/// → `… 5'-triphosphate …`。(そのまま読むと、ヌクレオシドと遊離の三リン酸の混合物になる)
pub(crate) fn nucleotide(name: &str) -> Option<String> {
    let lo = name.to_ascii_lowercase();
    for nuc in ["adenosine", "guanosine", "cytidine", "uridine", "thymidine", "inosine", "xanthosine"] {
        let Some(at) = lo.find(nuc) else { continue };
        let e = at + nuc.len();
        // 位置のない `Trinitrophenyl-adenosine-…`, `Lead cytidine-…`, `Lysine guanosine-…` は決められない
        let head = lo[..at].trim_end_matches("deoxy").trim_end_matches("-");
        if !(head.is_empty() || head.contains('-') && head.starts_with(|c: char| c.is_ascii_digit() || matches!(c, 'n' | '(' | '[')) || head.chars().all(|c| c.is_ascii_digit() || matches!(c, '\'' | ',')))
            || tail_is_silylated(&lo)
        {
            return None;
        }
        let rest = &lo[e..];
        let Some(r) = rest.strip_prefix([' ', '-']) else { continue };
        let r = r.strip_prefix("5'-").or_else(|| r.strip_prefix("5'")).unwrap_or(r);
        let Some(p) = ["monophosphate", "diphosphate", "triphosphate"].into_iter().find(|p| r.starts_with(p)) else { continue };
        let tail = &name[name.len() - (r.len() - p.len())..];
        // (`uridine 5'-diphosphate glucose` のような糖ヌクレオチドは触らない)
        let tl = tail.to_ascii_lowercase();
        if !(tail.is_empty() || tl.ends_with(" salt") || tl.ends_with(" hydrate")) {
            return None;
        }
        let t = format!("{} 5'-{p}{tail}", &name[..e]);
        return (t != name).then_some(t);
    }
    None
}

/// GC-MS の誘導体の注記 `…, TMS`
fn tail_is_silylated(lo: &str) -> bool {
    lo.ends_with("tms")
}

/// 括弧の外の空白の位置 (後ろから)
fn outer_spaces(t: &str) -> Vec<usize> {
    let (mut depth, mut v) = (0i32, Vec::new());
    for (i, c) in t.bytes().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth == 0 => v.push(i),
            _ => {}
        }
    }
    v.reverse();
    v
}

fn components(r: &ParseResult) -> u32 {
    r.structure.components.iter().map(|c| c.count.max(1) as u32).sum()
}

thread_local! {
    /// 書き直した名前を読んでいる間 (カンマのある形とない形が互いを呼ばないように)
    static IN_SALT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

const METALS: &[&str] = &["sodium", "potassium", "lithium", "calcium", "magnesium", "barium", "zinc", "silver", "copper", "cesium", "rubidium", "strontium", "aluminum", "lead", "cadmium"];

/// 読めなかった `X [,] W salt`: W を塩基 (アミン・陽イオン・金属) か酸として書き直す
pub(crate) fn parse_salt_words(name: &str) -> Option<ParseResult> {
    if IN_SALT.with(|c| c.replace(true)) {
        return None;
    }
    let r = salt_words(name);
    IN_SALT.with(|c| c.set(false));
    r
}

fn salt_words(name: &str) -> Option<ParseResult> {
    let n = name.trim_end();
    let cut = n.len().checked_sub(5)?;
    if !n.is_char_boundary(cut) || !n[cut..].eq_ignore_ascii_case(" salt") || n.contains(';') {
        return None;
    }
    let body = &n[..cut];
    for i in outer_spaces(body).into_iter().take(2) {
        let base = body[..i].trim_end_matches([',', ' ']);
        let w = body[i + 1..].trim();
        if base.is_empty() || w.is_empty() {
            continue;
        }
        let w = match w.to_ascii_lowercase().as_str() {
            "cf3cooh" | "cf3co2h" => "trifluoroacetic acid".to_string(),
            "hydrochloric acid" => "hydrochloride".into(),
            "hydrobromic acid" => "hydrobromide".into(),
            "(d)-tartrate" => "D-tartrate".into(),
            "(l)-tartrate" => "L-tartrate".into(),
            _ => w.replace("-ammonium", "ammonium"),
        };
        // `m-cresol sulfate potassium salt`: 硫酸・リン酸の抱合体の塩。遊離の酸の塩に分けない
        let lw = w.to_ascii_lowercase();
        if ["sulfate ", "sulphate ", "phosphate ", "glucuronide "].iter().any(|x| lw.contains(x)) {
            break;
        }
        // 塩の語だけで読めること (`triethylamine`, `cyclohexylammonium`, `p-toluenesulfonate`, `sodium`)。
        // 母体が読めないときに時間を使わないように、先に見る
        let metal = METALS.iter().any(|m| lw.ends_with(m));
        let word = lw.strip_prefix("bis(").and_then(|x| x.strip_suffix(')')).unwrap_or(&lw);
        if !metal && crate::parse(word).is_err() {
            continue;
        }
        // 母体だけで読めること (`benzyl ester p-toluenesulfonate` の途中で切らない)
        let Some(b) = crate::parse(base).ok().filter(|b| components(b) == 1) else { continue };
        let n0 = components(&b);
        // (金属が原子のまま残った読みは採らない)
        let bare = |r: &ParseResult| r.structure.components.iter().any(|c| matches!(c.atoms.as_slice(), [a] if a.charge == 0 && a.hydrogens == 0));
        for (k, t) in [format!("{base}, {w} salt"), format!("{base} {w} salt"), format!("{base} {w}")].into_iter().enumerate() {
            // (`… sodium` だけでは中性の金属と読まれる)
            if t == n || metal && k == 2 {
                continue;
            }
            if let Ok(mut r) = crate::parse(&t) {
                let q: i32 = r.structure.components.iter().map(|c| c.charge() * c.count.max(1) as i32).sum();
                if components(&r) > n0 && q == 0 && !bare(&r) {
                    crate::retarget_result(&mut r, name);
                    return Some(r);
                }
            }
        }
        // `Adenosine 5'-triphosphate triethylammonium salt`: 陽イオンの数だけ酸の H を外す
        let (k, ion) = [("bis(", 2), ("tris(", 3), ("tetrakis(", 4)].iter().find_map(|(p, k)| Some((*k, lw.strip_prefix(p)?.strip_suffix(')')?))).unwrap_or((1, lw.as_str()));
        if let Some([x]) = crate::parse(ion).ok().as_ref().map(|r| r.structure.components.as_slice()) {
            let mut b = b;
            if x.charge() == 1 && x.count <= 1 && b.structure.components[0].charge() == 0 && crate::fallback::deprotonate(&mut b.structure.components[0], k, false) {
                crate::retarget_result(&mut b, name);
                let mut ion_c = x.clone();
                let sp = crate::trim_byte_span(name, base.len()..name.len());
                if sp.start < sp.end && !ion_c.atoms.is_empty() {
                    ion_c.annotations = vec![crate::structure::SpanAnnotation {
                        span: sp,
                        kind: crate::structure::AnnotationKind::Component,
                        atoms: (0..ion_c.atoms.len()).collect(),
                        bonds: vec![],
                    }];
                }
                b.structure.components.extend(std::iter::repeat_n(ion_c, k as usize));
                return Some(b);
            }
        }
    }
    None
}

/// CAS の `A, mixt. with B`, `A mixt. with B and C`
pub(crate) fn parse_mixt(name: &str) -> Option<ParseResult> {
    let (a, b) = name.split_once(" mixt. with ")?;
    let mut parts = vec![a.trim_end_matches(',')];
    parts.extend(b.split(" and ").flat_map(|x| x.split(" mixt. with ")).map(|x| x.trim().trim_end_matches(',')));
    let mut out: Option<ParseResult> = None;
    for p in parts {
        let mut r = crate::parse(p).ok()?;
        crate::retarget_result(&mut r, name);
        match out.as_mut() {
            None => out = Some(r),
            Some(o) => {
                o.structure.components.extend(r.structure.components);
                o.warnings.extend(r.warnings);
            }
        }
    }
    let mut r = out?;
    r.name = name.to_string();
    Some(r)
}

/// 読めなかった `Tropan-3-alpha-ol, diphenylglycolate, hydrochloride`: 塩を作る酸でなければ CAS のエステル
pub(crate) fn tropanol_ester(name: &str) -> Option<String> {
    const SALTS: &[&str] = &["maleate", "fumarate", "oxalate", "tartrate", "phosphate", "sulfate", "citrate", "succinate", "nitrate", "perchlorate", "picrate", "chlorate", "bromate", "methanesulfonate", "trifluoroacetate"];
    let lo = name.to_ascii_lowercase();
    let mut parts: Vec<String> = name.split(", ").map(str::to_string).collect();
    let head = lo.split(", ").next()?;
    if parts.len() < 2 || !head.contains("tropan-") || !head.ends_with("-ol") {
        return None;
    }
    let mut w = parts[1].clone();
    for x in ["(-)-", "(+)-", "(+-)-", "(+/-)-"] {
        w = w.strip_prefix(x).unwrap_or(&w).to_string();
    }
    let lw = w.to_ascii_lowercase();
    if !lw.ends_with("ate") || lw.contains(' ') || SALTS.iter().any(|x| lw.ends_with(x)) {
        return None;
    }
    parts[1] = format!("{w} (ester)");
    Some(parts.join(", "))
}

/// 読めなかった `… acid ethyl ester tartrate`, `… ester, maleate`: アミンの酸付加塩 (1:1)
pub(crate) fn parse_ester_salt(name: &str) -> Option<ParseResult> {
    const ACIDS: &[(&str, &str)] = &[
        ("tartrate", "tartaric acid"), ("l-tartrate", "L-tartaric acid"), ("maleate", "maleic acid"), ("fumarate", "fumaric acid"), ("oxalate", "oxalic acid"), ("citrate", "citric acid"),
        ("succinate", "succinic acid"), ("mesylate", "methanesulfonic acid"), ("methanesulfonate", "methanesulfonic acid"), ("tosylate", "4-methylbenzenesulfonic acid"), ("p-toluenesulfonate", "4-methylbenzenesulfonic acid"),
        ("phosphate", "phosphoric acid"), ("sulfate", "sulfuric acid"), ("trifluoroacetate", "trifluoroacetic acid"),
    ];
    let n = name.trim_end();
    let (base, w) = n.rsplit_once(' ')?;
    // (`…acridin-1-ol, maleate`: カンマがあればエステルでなくてもよい)
    let comma = base.ends_with(',');
    let base = base.trim_end_matches(',');
    if n.contains(';') || !comma && !base.to_ascii_lowercase().ends_with(" ester") {
        return None;
    }
    let acid = ACIDS.iter().find(|a| a.0 == w.to_ascii_lowercase())?.1;
    let mut b = crate::parse(base).ok().filter(|b| components(b) == 1)?;
    let c = &b.structure.components[0];
    if c.charge() != 0 || !c.atoms.iter().any(|a| a.element == "N") {
        return None;
    }
    let a = crate::parse(acid).ok()?;
    crate::retarget_result(&mut b, name);
    let mut ac = a.structure.components.into_iter().next()?;
    ac.annotations = vec![crate::structure::SpanAnnotation {
        span: n.len() - w.len()..n.len(),
        kind: crate::structure::AnnotationKind::Component,
        atoms: (0..ac.atoms.len()).collect(),
        bonds: vec![],
    }];
    b.structure.components.push(ac);
    Some(b)
}

/// 末尾の `(mixture of diastereomers)`, `, mixture of isomers`, `(E/Z mixture)` を外した名前
pub(crate) fn mixture_note(name: &str) -> Option<&str> {
    let t = name.trim_end();
    let (core, note) = match t.strip_suffix(')') {
        Some(x) => x.rsplit_once('(')?,
        None => t.rsplit_once(',')?,
    };
    let n: String = note.to_ascii_lowercase().chars().filter(|c| *c != ' ').collect();
    const KINDS: &[&str] = &["isomers", "diastereomers", "diasteromers", "diastereoisomers", "stereoisomers", "enantiomers", "zandeisomers", "eandzisomers", "e/zisomers", "2diastereomers"];
    let ok = n.strip_prefix("mixtureof").is_some_and(|k| KINDS.contains(&k))
        || ["racemicmixture", "e/zmixture", "z/emixture", "e/z-mixture", "cis/transmixture", "mixture", "cis-andtrans-mixture", "diastereomericmixture"].contains(&n.as_str());
    let core = core.trim_end().trim_end_matches(',').trim_end();
    (ok && !core.is_empty()).then_some(core)
}
