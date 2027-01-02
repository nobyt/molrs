//! アルドン酸とその誘導体: `D-ribono-1,4-lactone`、`2,3:5,6-di-O-isopropylidene-D-mannono-1,4-lactone`、
//! `D-Ribonic acid, 2-C-methyl-, gamma-lactone, 2,3,5-tribenzoate`、`N-dodecyl-D-gluconamide`、`methyl 2-deoxy-D-erythro-pentonate`。
//!
//! 鎖は `alditol.rs` で C1 を CH2OH として作り、そこをカルボキシ基に変える。

use crate::AfterLast;
use crate::alditol;
use crate::cyclic::{absorb, remove, wrap};
use crate::polyacid::{attach, nbrs, one};
use crate::structure::{Bond, BondOrder, Component, StereoDescriptor};
use crate::ParseResult;

/// 酸の語幹 (`on` の前) とアルジトールの名前
const STEMS: &[(&str, &str)] = &[
    ("arabin", "arabinitol"), ("rib", "ribitol"), ("xyl", "xylitol"), ("lyx", "lyxitol"), ("altr", "altritol"), ("all", "allitol"),
    ("gluc", "glucitol"), ("mann", "mannitol"), ("gul", "gulitol"), ("id", "iditol"), ("galact", "galactitol"), ("tal", "talitol"),
    ("rhamn", "rhamnitol"), ("fuc", "fucitol"), ("erythr", "erythro-tetritol"), ("thre", "threo-tetritol"), ("tetr", "tetritol"),
    ("pent", "pentitol"), ("hex", "hexitol"), ("hept", "heptitol"), ("oct", "octitol"), ("non", "nonitol"),
];

#[derive(Clone, Copy, PartialEq)]
enum Form {
    Acid,
    Lactone(usize),
    Ate,
    Amide,
}

fn lactone(s: &str) -> Option<usize> {
    let s = s.trim_matches([' ', ',', '-']).strip_suffix("lactone")?.trim_end_matches([' ', '-']);
    Some(match s {
        "1,4" | "1-4" | "gamma" | "g" => 4,
        "1,5" | "1-5" | "delta" => 5,
        "1,6" | "epsilon" => 6,
        _ => return None,
    })
}

/// `3,5-di-O-isopropylidene-D-ribon` + `o-1,4-lactone` / `ic acid …` / `ate` / `amide`
fn split(t: &str) -> Option<(String, Form)> {
    for (i, _) in t.match_indices("on").collect::<Vec<_>>().into_iter().rev() {
        let (h, r) = (&t[..i], &t[i + 2..]);
        let form = match r {
            "ic acid" => Form::Acid,
            "ate" => Form::Ate,
            "amide" => Form::Amide,
            _ => match r.strip_prefix("ic acid").or_else(|| r.strip_prefix("o-")).or_else(|| r.strip_prefix('o').filter(|r| *r == "lactone")).and_then(lactone) {
                Some(k) => Form::Lactone(k),
                None => continue,
            },
        };
        let (s, a) = STEMS.iter().find(|s| h.ends_with(s.0) && !h[..h.len() - s.0.len()].ends_with(|c: char| c.is_ascii_alphabetic()) || h.ends_with(s.0) && ["deoxy", "ribo", "xylo", "lyxo", "arabino", "erythro", "threo"].iter().any(|c| h[..h.len() - s.0.len()].ends_with(c)))?;
        let h = &h[..h.len() - s.len()];
        // `5-deoxygluconic acid`
        return Some((format!("{h}{}{a}", if h.ends_with("deoxy") { "-" } else { "" }), form));
    }
    None
}

/// `3,5-dibenzoate` → `3,5-di-O-(benzoyl)-`
fn ester_prefix(e: &str) -> Option<String> {
    const M: &[&str] = &["", "", "di", "tri", "tetra", "penta"];
    const B: &[&str] = &["", "", "bis", "tris", "tetrakis", "pentakis"];
    let n = e.bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
    let g = e[n..].strip_prefix('-')?;
    let k = e[..n].split(',').count();
    let g = if k == 1 { g } else { g.strip_prefix(M.get(k)?).filter(|g| !g.starts_with('(')).or_else(|| g.strip_prefix(B.get(k)?))? };
    let g = g.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(g).strip_suffix("ate")?;
    (["acet", "benzo", "sulfon"].iter().any(|x| g.ends_with(x)) || g.ends_with("propano")).then(|| format!("{}-{}{}O-({g}yl)-", &e[..n], M[if k == 1 { 0 } else { k }], if k == 1 { "" } else { "-" }))
}

/// CAS の倒置と後ろのエステル: `D-Ribonic acid, 2-C-methyl-, gamma-lactone, 2,3,5-tribenzoate`
fn straight(t: &str) -> Option<String> {
    // `… gamma-lactone 3,5-dibenzoate`
    if let Some((h, e)) = t.rsplit_once(' ').filter(|(h, e)| h.ends_with("lactone") && e.ends_with("ate") && e.starts_with(|c: char| c.is_ascii_digit())) {
        return Some(format!("{}{}", ester_prefix(e)?, h.trim_end_matches(',')));
    }
    let Some((head, rest)) = t.split_once(", ") else { return Some(t.to_string()) };
    if !(head.ends_with("onic acid") || head.ends_with("onamide")) {
        return None;
    }
    let (mut front, mut lac) = (String::new(), String::new());
    for s in rest.split(", ") {
        if s.ends_with("lactone") {
            lac = format!(" {s}");
        } else if let Some(p) = ester_prefix(s) {
            front = format!("{p}{front}");
        } else if s.ends_with('-') {
            front = format!("{front}{s}");
        } else {
            return None;
        }
    }
    Some(format!("{front}{head}{lac}"))
}

/// `2,3:5,6-di-O-isopropylidene-` を外す: (残り, O の組, カルボニル化合物の名前)
#[allow(clippy::type_complexity)]
fn acetals(t: &str) -> Option<(String, Vec<(usize, usize)>, &'static str)> {
    const G: &[(&str, &str)] = &[
        ("isopropylidene", "propan-2-one"), ("(1-methylethylidene)", "propan-2-one"), ("benzylidene", "benzaldehyde"), ("(phenylmethylene)", "benzaldehyde"),
        ("cyclohexylidene", "cyclohexanone"), ("cyclopentylidene", "cyclopentanone"), ("(3-pentylidene)", "pentan-3-one"), ("ethylidene", "acetaldehyde"), ("methylene", "formaldehyde"),
    ];
    for (g, ketone) in G {
        let Some(k) = t.find(&format!("-O-{g}-")) else { continue };
        let end = k + 4 + g.len();
        let h = &t[..k];
        let (h, m) = [("-di", 2), ("-bis", 2), ("-tri", 3)].iter().find_map(|(x, m)| Some((h.strip_suffix(x)?, *m))).unwrap_or((h, 1));
        let s = h.after_last(|c: char| !c.is_ascii_digit() && c != ',' && c != ':');
        let pairs = h[s..].split(':').map(|p| p.split_once(',').and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?)))).collect::<Option<Vec<_>>>()?;
        return (pairs.len() == m).then(|| (format!("{}{}", &t[..s], &t[end..]), pairs, *ketone));
    }
    Some((t.to_string(), Vec::new(), ""))
}

/// 2 つの OH をケタールにする
fn bridge(c: &mut Component, (a, b): (usize, usize), ketone: &str) -> Option<()> {
    let free = |c: &Component, p: usize| {
        let p = c.atom_by_locant(&p.to_string())?;
        nbrs(c, p).into_iter().map(|n| n.0).find(|&o| c.atoms[o].element == "O" && c.atoms[o].hydrogens == 1)
    };
    let (oa, ob) = (free(c, a)?, free(c, b)?);
    let mut x = one(ketone)?;
    let o = (0..x.atoms.len()).find(|&i| x.atoms[i].element == "O")?;
    let link = nbrs(&x, o).first()?.0;
    x.locants.clear();
    let n = absorb(c, x);
    for h in [oa, ob] {
        c.atoms[h].hydrogens = 0;
        c.bonds.push(Bond { a: h, b: link + n, order: BondOrder::Single });
    }
    remove(c, &[o + n]);
    Some(())
}

/// C1 の CH2OH をカルボキシ基にする: (炭素, OH)
fn oxidize(c: &mut Component) -> Option<(usize, usize)> {
    let at = c.atom_by_locant("1")?;
    let [oh] = nbrs(c, at).into_iter().map(|n| n.0).filter(|&o| c.atoms[o].element == "O").collect::<Vec<_>>()[..] else { return None };
    if nbrs(c, at).len() != 2 || c.atoms[oh].hydrogens != 1 {
        return None;
    }
    let mut o = c.atoms[oh].clone();
    o.hydrogens = 0;
    c.atoms[at].hydrogens = 0;
    c.atoms.push(o);
    c.bonds.push(Bond { a: at, b: c.atoms.len() - 1, order: BondOrder::Double });
    Some((at, oh))
}

pub(crate) fn parse_aldonic(name: &str) -> Option<ParseResult> {
    let lo = name.to_ascii_lowercase();
    if !name.is_ascii() || name.contains(';') || !["onic acid", "lactone", "onate", "onamide"].iter().any(|x| lo.contains(x)) {
        return None;
    }
    let mut t = alditol::lower_words(name).replace("-d-", "-D-").replace("-l-", "-L-").replace("desoxy", "deoxy").replace("-o-", "-O-").replace(" d-", " D-").replace(" l-", " L-");
    for (a, b) in [("d-", "D-"), ("l-", "L-")] {
        if let Some(r) = t.strip_prefix(a) {
            t = format!("{b}{r}");
        }
    }
    let mut t = straight(t.trim())?;
    // `methyl …onate`, `sodium …onate`
    let mut ester = None;
    if t.ends_with("onate") {
        if let Some((g, r)) = t.split_once(' ') {
            ester = Some(g.to_string());
            t = r.to_string();
        }
    }
    if let Some((h, e)) = t.rsplit_once("ic acid ") {
        if let Some(g) = e.strip_suffix(" ester").filter(|g| !g.contains(' ')) {
            ester = Some(g.to_string());
            t = format!("{h}ate");
        }
    }
    // `N-dodecyl-D-gluconamide`
    let mut amine = None;
    if t.ends_with("onamide") && t.starts_with("N-") {
        let k = t.rfind("-D-").or_else(|| t.rfind("-L-"))?;
        let k = t[..k].find("-O-").map_or(Some(k), |_| None)?;
        amine = Some(t[..k].to_string());
        t = t[k + 1..].to_string();
    }
    if t.contains(' ') && !t.contains("onic acid") {
        return None;
    }
    let (mut base, form) = split(&t)?;
    // D/L のない名前は立体なし
    let k = base.find(|c| matches!(c, 'D' | 'L')).filter(|&k| base[k + 1..].starts_with('-'));
    // (`gluconic acid` だけは D 体を指す)
    let flat = k.is_none() && !base.ends_with("glucitol");
    if flat {
        let (_, a) = STEMS.iter().filter(|s| base.ends_with(s.1)).max_by_key(|s| s.1.len())?;
        let mut i = base.len() - a.len();
        for c in ["ribo-", "xylo-", "lyxo-", "arabino-", "gluco-", "manno-", "galacto-"] {
            if base[..i].ends_with(c) {
                i -= c.len();
            }
        }
        base.insert_str(i, "D-");
    }
    let (base, pairs, ketone) = acetals(&base)?;
    let mut r = alditol::build(&base)?;
    let mut c = r.structure.components.pop()?;
    for p in pairs {
        if p.0 == 1 || p.1 == 1 {
            return None;
        }
        bridge(&mut c, p, ketone)?;
    }
    let (at, oh) = oxidize(&mut c)?;
    if flat {
        c.stereo.retain(|s| !matches!(s, StereoDescriptor::Spatial { .. }));
    }
    match form {
        Form::Acid => {}
        Form::Lactone(k) => {
            let p = c.atom_by_locant(&k.to_string())?;
            let o = nbrs(&c, p).into_iter().map(|n| n.0).find(|&o| c.atoms[o].element == "O" && c.atoms[o].hydrogens == 1)?;
            c.atoms[o].hydrogens = 0;
            c.bonds.push(Bond { a: at, b: o, order: BondOrder::Single });
            remove(&mut c, &[oh]);
        }
        Form::Ate => match ester.as_deref() {
            None => {
                c.atoms[oh].hydrogens = 0;
                c.atoms[oh].charge = -1;
            }
            Some(m @ ("sodium" | "potassium" | "lithium")) => {
                c.atoms[oh].hydrogens = 0;
                c.atoms[oh].charge = -1;
                let mut r = wrap(name, c)?;
                let mut s = crate::parse(&format!("{m} chloride")).ok()?.structure.components;
                s.retain(|x| x.charge() > 0);
                r.structure.components.append(&mut s);
                return (r.structure.components.len() == 2).then_some(r);
            }
            Some(g) => {
                let x = one(&format!("{g} formate"))?;
                let gone = attach(&mut c, at, oh, x, "O")?;
                remove(&mut c, &gone);
            }
        },
        Form::Amide => match amine {
            None => {
                c.atoms[oh].element = "N".into();
                c.atoms[oh].hydrogens = 2;
            }
            Some(g) => {
                let x = one(&format!("{g}formamide")).or_else(|| one(&format!("{g}-formamide")))?;
                let gone = attach(&mut c, at, oh, x, "N")?;
                remove(&mut c, &gone);
            }
        },
    }
    wrap(name, c)
}
