//! ボロン酸のジオールエステルとトリフルオロボラート:
//! `(3-chloro-1H-indol-6-yl)boronic acid pinacol ester`, `… neopentylglycol ester`, `… MIDA ester`,
//! `…-2,7-diboronic acid bis(pinacol) ester`, `Potassium 2-thiophenetrifluoroborate`, `trans-Tetralin-1,2-diol, butylboronate`。

use crate::structure::{Bond, BondOrder, Component};
use crate::ParseResult;

/// エステルの語とジオール
const DIOLS: &[(&str, &str)] = &[
    ("pinacol cyclic", "2,3-dimethylbutane-2,3-diol"),
    ("pinacol", "2,3-dimethylbutane-2,3-diol"),
    ("dipinacol", "2,3-dimethylbutane-2,3-diol"),
    ("bis(pinacol)", "2,3-dimethylbutane-2,3-diol"),
    ("bispinacol", "2,3-dimethylbutane-2,3-diol"),
    ("neopentyl glycol cyclic", "2,2-dimethylpropane-1,3-diol"),
    ("neopentyl glycol", "2,2-dimethylpropane-1,3-diol"),
    ("neopentylglycol", "2,2-dimethylpropane-1,3-diol"),
    ("bis(neopentyl glycol)", "2,2-dimethylpropane-1,3-diol"),
    ("1,3-propanediol", "propane-1,3-diol"),
    ("1,3-propanediol cyclic", "propane-1,3-diol"),
    ("ethylene glycol", "ethane-1,2-diol"),
    ("catechol", "benzene-1,2-diol"),
    ("n-phenyldiethanolamine", "2,2'-(phenylimino)diethanol"),
    ("n-methyldiethanolamine", "2,2'-(methylimino)diethanol"),
    ("mida", "2,2'-(methylimino)diacetic acid"),
    ("n-methyliminodiacetic acid", "2,2'-(methylimino)diacetic acid"),
];

/// ボロン酸のアミノ酸 `(R)-BoroLeu-(+)-Pinanediol-HCl` の側鎖まで
const BORO_AA: &[(&str, &str)] = &[
    ("gly", "aminomethyl"), ("ala", "1-aminoethyl"), ("val", "1-amino-2-methylpropyl"), ("valine", "1-amino-2-methylpropyl"), ("leu", "1-amino-3-methylbutyl"), ("leucine", "1-amino-3-methylbutyl"), ("nva", "1-aminobutyl"), ("nle", "1-aminopentyl"),
    ("phe", "1-amino-2-phenylethyl"), ("phenylalanine", "1-amino-2-phenylethyl"), ("phg", "amino(phenyl)methyl"), ("pro", "pyrrolidin-2-yl"), ("alg", "1-aminobut-3-en-1-yl"), ("cpg", "amino(cyclopropyl)methyl"), ("chg", "amino(cyclohexyl)methyl"),
];

/// `(+)-pinanediol`, `(1S,2S,3R,5S)-(+)-2,3-pinanediol` → 母体の名前
fn pinanediol(d: &str) -> Option<String> {
    let h = d.strip_suffix("pinanediol")?;
    let h = h.strip_suffix("2,3-").unwrap_or(h);
    let h = h.trim_end_matches(['-', ' ']);
    let b = match h {
        "" => "",
        "(+)" | "(1s,2s,3r,5s)-(+)" | "(1s,2s,3r,5s)" | "(+)-(1s,2s,3r,5s)" => "(1S,2S,3R,5S)-",
        "(-)" | "(1r,2r,3s,5r)-(-)" | "(1r,2r,3s,5r)" | "(-)-(1r,2r,3s,5r)" => "(1R,2R,3S,5R)-",
        _ => return None,
    };
    Some(format!("{b}pinanediol"))
}

/// `(R)-BoroLeu-(+)-Pinanediol-HCl`
fn boro_amino_acid(name: &str) -> Option<ParseResult> {
    let lo = name.to_ascii_lowercase();
    let (body, salt) = [("-hcl", "hydrochloride"), (" hcl", "hydrochloride"), (" hydrochloride", "hydrochloride"), ("-hydrochloride", "hydrochloride")].iter().find_map(|(w, s)| lo.strip_suffix(w).map(|b| (b, *s))).unwrap_or((&lo, ""));
    let (rs, r) = [("(r)-", "R"), ("(s)-", "S"), ("", "")].iter().find_map(|(w, x)| body.strip_prefix(w).map(|r| (*x, r)))?;
    let r = r.strip_prefix("boro")?.trim_end_matches(" ester");
    let k = r.find(|c: char| !c.is_ascii_alphabetic())?;
    let side = BORO_AA.iter().find(|x| x.0 == &r[..k])?.1;
    let d = r[k..].trim_start_matches('-');
    pinanediol(d)?;
    let st = match rs {
        "" => String::new(),
        x if side.starts_with("1-") => format!("(1{x})-"),
        x if side.starts_with("pyrr") => format!("(2{x})-"),
        x => format!("({x})-"),
    };
    let text = format!("[{st}{side}]boronic acid {d} ester {salt}");
    let mut parts = diol_ester(text.trim_end())?.structure.components.into_iter();
    let mut r = crate::cyclic::wrap(name, parts.next()?)?;
    r.structure.components.extend(parts);
    Some(r)
}

fn one(t: &str) -> Option<Component> {
    let [c] = <[Component; 1]>::try_from(crate::parse(t).ok()?.structure.components).ok()?;
    (c.count <= 1 && c.charge() == 0).then_some(c)
}

fn nbrs(c: &Component, i: usize) -> Vec<usize> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect()
}

/// 遊離のボロン酸の中心 (B, 2 つの OH)
fn boronic(c: &Component) -> Vec<(usize, [usize; 2])> {
    (0..c.atoms.len())
        .filter(|&i| c.atoms[i].element == "B")
        .filter_map(|i| {
            let oh: Vec<usize> = nbrs(c, i).into_iter().filter(|&x| c.atoms[x].element == "O" && c.atoms[x].hydrogens == 1).collect();
            <[usize; 2]>::try_from(oh).ok().map(|v| (i, v))
        })
        .collect()
}

fn diol_ester(name: &str) -> Option<ParseResult> {
    let lo = name.to_ascii_lowercase();
    // 塩の語 `… ester hydrochloride`, `… ester HCl`
    let (body, hcl) = [" hydrochloride", ", hydrochloride", " hcl"].iter().find_map(|w| lo.strip_suffix(w)).map_or((lo.as_str(), false), |b| (b, true));
    let w = body.strip_suffix(" ester")?;
    let i = w.rfind("boronic acid")? + "boronic acid".len();
    let d = w[i..].trim_start_matches(',').trim();
    let d = d.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(d);
    let pin = pinanediol(d);
    let (word, diol) = match &pin {
        Some(p) => ("pinanediol", p.as_str()),
        None => DIOLS.iter().find(|x| x.0 == d).copied()?,
    };
    // ピナコールは、接頭語の形の名前に書き直す規則 (`normalize::pinacol_boronate`) で 1 成分に読めればそれ
    if d == "pinacol" {
        if let Ok(r) = crate::parse_single(name) {
            if r.structure.components.len() == 1 {
                return Some(r);
            }
        }
    }
    let mut c = one(&name[..i])?;
    let sites = boronic(&c);
    // (ほかの B-OH は残らないこと。`bis(pinacol)` は 2 つのボロン酸)
    if sites.is_empty() || sites.len() > 4 || sites.len() > 1 && !["diboronic", "triboronic", "di(boronic", "tetraboronic"].iter().any(|w| lo.contains(w)) || (word.starts_with("bis") || word.starts_with("di")) && sites.len() != 2 {
        return None;
    }
    let x = one(diol)?;
    let os: Vec<usize> = (0..x.atoms.len()).filter(|&a| x.atoms[a].element == "O" && x.atoms[a].hydrogens == 1).collect();
    if os.len() != 2 {
        return None;
    }
    let mut gone = Vec::new();
    for (b, oh) in sites {
        let n = crate::cyclic::absorb(&mut c, x.clone());
        for &o in &os {
            c.atoms[o + n].hydrogens = 0;
            c.bonds.push(Bond { a: o + n, b, order: BondOrder::Single });
        }
        gone.extend(oh);
    }
    crate::cyclic::remove(&mut c, &gone);
    let mut r = crate::cyclic::wrap(name, c)?;
    if hcl {
        r.structure.components.extend(crate::parse("hydrogen chloride").ok()?.structure.components);
    }
    Some(r)
}

/// `Potassium 2-thiophenetrifluoroborate`, `Potassium (R)trifluoroborate`, `potassium trifluoro(R)borate`
fn trifluoroborate(name: &str) -> Option<ParseResult> {
    let t = name.trim_end();
    let lo = t.to_ascii_lowercase();
    let (body, metal) = if let Some(m) = ["potassium", "sodium", "lithium", "cesium"].iter().find(|m| lo.starts_with(**m)) {
        (t[m.len()..].trim_start(), *m)
    } else {
        let m = ["potassium", "sodium", "lithium"].iter().find(|m| lo.ends_with(&format!("{m} salt")))?;
        (t[..t.len() - m.len() - 5].trim_end_matches([' ', ',']), *m)
    };
    let lb = body.to_ascii_lowercase();
    let r = if let Some(r) = lb.strip_suffix("trifluoroborate") {
        body[..r.len()].trim_end_matches([' ', '-'])
    } else {
        // `trifluoro(2-phenylcyclopropyl)boronate`
        let r = lb.strip_prefix("trifluoro(")?;
        let e = r.strip_suffix(")borate").or_else(|| r.strip_suffix(")boronate")).or_else(|| r.strip_suffix(")boranuide"))?;
        &body["trifluoro(".len()..]["".len()..e.len()]
    };
    if r.is_empty() || r.contains(';') {
        return None;
    }
    let plain = r.strip_prefix(['(', '[']).and_then(|x| x.strip_suffix([')', ']'])).filter(|x| balanced(x));
    let mut forms = vec![format!("{r}boronic acid"), format!("({r})boronic acid"), format!("{r}-boronic acid")];
    if let Some(p) = plain {
        forms.insert(1, format!("({p})boronic acid"));
        forms.push(format!("{p}boronic acid"));
    }
    let mut c = forms.iter().find_map(|f| one(f).filter(|c| boronic(c).len() == 1))?;
    let (b, oh) = boronic(&c)[0];
    c.atoms[b].charge = -1;
    for o in oh {
        c.atoms[o].element = "F".into();
        c.atoms[o].hydrogens = 0;
    }
    let mut f = c.atoms[oh[0]].clone();
    f.hydrogens = 0;
    c.atoms.push(f);
    let k = c.atoms.len() - 1;
    c.bonds.push(Bond { a: b, b: k, order: BondOrder::Single });
    let mut r = crate::cyclic::wrap(name, c)?;
    let m = match metal {
        "potassium" => "K",
        "sodium" => "Na",
        "lithium" => "Li",
        _ => "Cs",
    };
    r.structure.components.insert(0, crate::fallback::metal_cation(m, 1));
    Some(r)
}

fn balanced(t: &str) -> bool {
    let mut d = 0;
    t.chars().all(|c| {
        match c {
            '(' | '[' => d += 1,
            ')' | ']' => d -= 1,
            _ => {}
        }
        d >= 0
    }) && d == 0
}

/// `trans-Tetralin-1,2-diol, butylboronate`: OH がちょうど 2 つの母体と、位置のないボロン酸エステル
fn diol_boronate(name: &str) -> Option<ParseResult> {
    let (base, w) = name.rsplit_once(", ")?;
    if !w.to_ascii_lowercase().ends_with("boronate") || w.contains(' ') || !base.to_ascii_lowercase().ends_with("diol") {
        return None;
    }
    crate::cyclic::parse_cyclic(&format!("{base}, cyclic {w}"))
}

/// 母体の前に読む (そのままでは、ボロン酸とジオールの混合物に読まれる)
pub(crate) fn parse_boron(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let lo = name.to_ascii_lowercase();
    if lo.contains("boronic acid") && lo.contains(" ester") {
        return diol_ester(name);
    }
    if lo.contains("pinanediol") && lo.contains("boro") {
        return boro_amino_acid(name);
    }
    None
}

/// ほかの規則で読めなかったとき
pub(crate) fn parse_boron_late(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') || !name.to_ascii_lowercase().contains("bor") {
        return None;
    }
    trifluoroborate(name).or_else(|| diol_boronate(name))
}
