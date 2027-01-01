//! 母体の名前 + 糖の語: `Testosterone beta-D-glucuronide`, `Valproic acid acyl glucuronide`,
//! `beta-Sitosterol 3-O-beta-D-glucoside`, `Ethyl glucoside`, `… glucuronide sodium salt / methyl ester`。
//! 母体の OH が 1 つに決まるときだけ、その O に糖の C1 を結ぶ。

use crate::structure::{Bond, BondOrder, Component};
use crate::ParseResult;

/// 糖の語と、ピラノースの名前
const SUGARS: &[(&str, &str)] = &[
    ("glucopyranosiduronic acid", "D-glucopyranuronic acid"),
    ("glucopyranuronoside", "D-glucopyranuronic acid"),
    ("glucuronide", "D-glucopyranuronic acid"),
    ("glucuronoside", "D-glucopyranuronic acid"),
    ("glucopyranoside", "D-glucopyranose"),
    ("glucoside", "D-glucopyranose"),
    ("galactopyranoside", "D-galactopyranose"),
    ("galactoside", "D-galactopyranose"),
    ("mannopyranoside", "D-mannopyranose"),
    ("xylopyranoside", "D-xylopyranose"),
    ("xyloside", "D-xylopyranose"),
];

struct Tail<'a> {
    /// 糖の前の部分 (`Estradiol 3-O-beta-D-`)
    head: &'a str,
    sugar: &'static str,
    acid: bool,
    methyl: bool,
    salt: Option<&'static str>,
}

fn tail(name: &str) -> Option<Tail<'_>> {
    let lo = name.to_ascii_lowercase();
    let (i, w, s) = SUGARS.iter().filter_map(|(w, s)| lo.rfind(w).map(|i| (i, *w, *s))).min_by_key(|x| (x.0, std::cmp::Reverse(x.1.len())))?;
    let acid = s.ends_with("acid");
    let rest = lo[i + w.len()..].trim_start_matches(',').trim();
    let (methyl, rest) = match rest.strip_prefix("methyl ester") {
        Some(r) => (true, r.trim_start_matches(',').trim()),
        None => (false, rest),
    };
    let salt = match rest.trim_matches(['(', ')']) {
        "" => None,
        "1-" => Some(""),
        "sodium salt" | "monosodium salt" | "sodium" => Some("Na"),
        "potassium salt" | "monopotassium salt" => Some("K"),
        "lithium salt" => Some("Li"),
        _ => return None,
    };
    if (methyl || salt.is_some()) && !acid || methyl && salt.is_some() {
        return None;
    }
    Some(Tail { head: &name[..i], sugar: s, acid, methyl, salt })
}

/// 糖の前から `beta-D-`, `O-`, `acyl`, 位置番号を順に外す
#[derive(Default)]
struct Link {
    anomer: Option<&'static str>,
    acyl: bool,
    loc: Option<String>,
}

fn link(head: &str) -> Option<(String, Link)> {
    let mut t = head.trim_end_matches([' ', '-']).to_string();
    let mut k = Link::default();
    let cut = |t: &mut String, w: &str| -> bool {
        let n = t.len().wrapping_sub(w.len());
        if n < t.len() && t.is_char_boundary(n) && t[n..].eq_ignore_ascii_case(w) && t[..n].ends_with([' ', '-', '(']) {
            t.truncate(n);
            let m = t.trim_end_matches([' ', '-']).len();
            t.truncate(m);
            true
        } else {
            false
        }
    };
    if cut(&mut t, "L") {
        return None;
    }
    cut(&mut t, "D");
    for (w, a) in [("beta", "beta"), ("alpha", "alpha"), ("b", "beta"), ("a", "alpha")] {
        if cut(&mut t, w) {
            k.anomer = Some(a);
            break;
        }
    }
    // (N- と C- の配糖体は結合する原子が決まらない)
    if cut(&mut t, "N") || cut(&mut t, "C") || cut(&mut t, "S") {
        return None;
    }
    cut(&mut t, "O");
    k.acyl = cut(&mut t, "acyl");
    // 位置番号 `3`, `4'`, `17beta`
    if let Some(p) = t.rfind([' ', '-']) {
        let w = t[p + 1..].trim_end_matches("beta").trim_end_matches("alpha").trim_end_matches('b').trim_end_matches('a');
        if w.starts_with(|c: char| c.is_ascii_digit()) && w.trim_start_matches(|c: char| c.is_ascii_digit()).chars().all(|c| c == '\'') {
            k.loc = Some(w.to_string());
            let m = t[..p].trim_end_matches([' ', '-']).len();
            t.truncate(m);
        }
    }
    Some((t, k))
}

fn nbrs(c: &Component, i: usize) -> Vec<(usize, BondOrder)> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).collect()
}

/// (カルボキシの OH, そのほかの C-OH)
fn hydroxyls(c: &Component) -> (Vec<usize>, Vec<usize>) {
    let (mut acid, mut other) = (vec![], vec![]);
    for i in 0..c.atoms.len() {
        if c.atoms[i].element != "O" || c.atoms[i].hydrogens != 1 || c.atoms[i].charge != 0 {
            continue;
        }
        let Some(&(a, _)) = nbrs(c, i).first() else { continue };
        if c.atoms[a].element != "C" {
            continue;
        }
        let acyl = nbrs(c, a).iter().any(|&(x, o)| o == BondOrder::Double && c.atoms[x].element == "O");
        if acyl { &mut acid } else { &mut other }.push(i);
    }
    (acid, other)
}

fn one(t: &str) -> Option<Component> {
    let [c] = <[Component; 1]>::try_from(crate::parse(t).ok()?.structure.components).ok()?;
    (c.count <= 1 && c.charge() == 0).then_some(c)
}

pub(crate) fn parse_glycoside(name: &str) -> Option<ParseResult> {
    if !name.is_ascii() || name.contains(';') {
        return None;
    }
    let t = tail(name)?;
    let (agl, k) = link(t.head)?;
    let la = agl.to_ascii_lowercase();
    if agl.is_empty() || la.contains("gluc") || la.contains("oside") || la.ends_with("oyl") || la.ends_with("acetyl") {
        return None;
    }
    let sugar = format!("{}-{}", k.anomer.unwrap_or("beta"), t.sugar);
    // `Ethyl glucoside`, `1-butylhexyl beta-D-glucoside`: 基の名前はアルコールにしてから
    let mut c = if la.ends_with("yl") && k.loc.is_none() && !k.acyl {
        one(&format!("{agl} alcohol"))?
    } else {
        one(&agl)?
    };
    let (acid, other) = hydroxyls(&c);
    let o = match &k.loc {
        Some(l) => {
            let a = c.atom_by_locant(l)?;
            *other.iter().chain(&acid).find(|&&x| x == a || nbrs(&c, x).iter().any(|n| n.0 == a))?
        }
        None if k.acyl => (acid.len() == 1).then(|| acid[0])?,
        None if other.len() == 1 => other[0],
        None if other.is_empty() && acid.len() == 1 => acid[0],
        None => return None,
    };
    // (`3-hydroxy-…pregnenolone 3-glucoside` のように、母体の読みが gem-ジオールなら信用しない)
    let on = nbrs(&c, o).first()?.0;
    if c.atoms[on].radical > 0 || !acid.contains(&o) && nbrs(&c, on).iter().filter(|n| c.atoms[n.0].element == "O" && c.atoms[n.0].hydrogens == 1).count() > 1 {
        return None;
    }
    let mut s = one(&sugar)?;
    // 糖の C1 の OH は、O 2 つを持つ飽和の炭素の上にある
    let (sa, so) = hydroxyls(&s);
    let o1 = *so.iter().find(|&&x| {
        let a = nbrs(&s, x)[0].0;
        nbrs(&s, a).iter().filter(|n| s.atoms[n.0].element == "O").count() == 2
    })?;
    let c1 = nbrs(&s, o1)[0].0;
    if t.acid {
        let oh = *sa.first()?;
        if t.methyl {
            let m = one("methane")?;
            s.atoms.extend(m.atoms);
            let k = s.atoms.len() - 1;
            s.atoms[k].hydrogens = 3;
            s.atoms[oh].hydrogens = 0;
            s.bonds.push(Bond { a: oh, b: k, order: BondOrder::Single });
        }
        if t.salt.is_some() {
            s.atoms[oh].hydrogens = 0;
            s.atoms[oh].charge = -1;
        }
    }
    // 糖の O1 を残して母体の O を外すのではなく、母体の O を糖の C1 に結び、糖の O1 を外す。
    // (立体の隣接原子は、外した O1 の代わりに母体の O)
    let n = crate::cyclic::absorb(&mut c, s);
    c.atoms[o].hydrogens = 0;
    for st in c.stereo.iter_mut() {
        if let crate::structure::StereoDescriptor::Spatial { nbrs, .. } = st {
            for x in nbrs.iter_mut().flatten().filter(|x| **x == o1 + n) {
                *x = o;
            }
        }
    }
    c.bonds.push(Bond { a: o, b: c1 + n, order: BondOrder::Single });
    crate::cyclic::remove(&mut c, &[o1 + n]);
    let mut r = crate::cyclic::wrap(name, c)?;
    if k.anomer.is_none() {
        r.warnings.push("anomer not given: read as beta".into());
    }
    if let Some(m) = t.salt.filter(|m| !m.is_empty()) {
        r.structure.components.push(crate::fallback::metal_cation(m, 1));
    }
    Some(r)
}
