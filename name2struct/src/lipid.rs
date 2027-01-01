//! LIPID MAPS の略記 (PubChem の登録名 `PC(16:0/18:1(9Z))`, `TG(16:0/18:1(9Z)/18:2(9Z,12Z))`,
//! `PE(P-18:0/22:6(...))`, `CL(a/b/c/d)`) を系統名に書き直して読む。ここで読めないもの (PI, スフィンゴ脂質,
//! `CL(1'-(...),3'-(...))`, 脂肪酸の略記) は `normalize::lipid` の書き換えで読む。
//!
//! 鎖は `N:M(位置と E/Z)` (アシル)、`O-N:M` (アルキルエーテル)、`P-N:M` (1Z-アルケニルエーテル。書いた二重結合のほかに 1 位)、
//! `i-N:0` / `a-N:0` (iso / anteiso)、`0:0` (OH)。二重結合の位置を書かない `18:1` は構造が決まらないので読まない。
//! グリセロールの 2 位の立体は sn の向き (sn-1 を上にした Fischer 投影で 2 位の O が左) の空間配置で置く
//! (長い鎖では CIP の順位が遠くでしか決まらないので CIP の記述子にはしない)。`[rac]` も PubChem と同じく片方の鏡像体。

use crate::structure::StereoDescriptor;
use crate::ParseResult;

const STEMS: [&str; 40] = [
    "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "henicos", "docos",
    "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos", "nonacos", "triacont", "hentriacont", "dotriacont", "tritriacont", "tetratriacont", "pentatriacont", "hexatriacont", "heptatriacont",
    "octatriacont", "nonatriacont", "tetracont",
];
const MULT: [&str; 7] = ["", "", "di", "tri", "tetra", "penta", "hexa"];

enum Kind {
    Acyl,
    Alkyl,
    Alkenyl,
}

/// 鎖の略記 → 酸素に付く接頭語 (`(hexadecanoyl)oxy`, `[(9Z)-octadec-9-enoyl]oxy`, `hydroxy`)。
/// LIPID MAPS の名前で書くエイコサノイドのアシル (`PE(PGE2/18:0)`, `PC(16:0/Txb2)`)
const EICOSANOIDS: &[(&str, &str)] = &[
    ("PGE2", "(Z)-7-[(1R,2R,3R)-3-hydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]-5-oxocyclopentyl]hept-5-enoyl"),
    ("PGE1", "7-[(1R,2R,3R)-3-hydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]-5-oxocyclopentyl]heptanoyl"),
    ("PGD2", "(Z)-7-[(1R,2R,5S)-5-hydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]-3-oxocyclopentyl]hept-5-enoyl"),
    ("PGD1", "7-[(1R,2R,5S)-5-hydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]-3-oxocyclopentyl]heptanoyl"),
    ("PGF2alpha", "(Z)-7-[(1R,2R,3R,5S)-3,5-dihydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]cyclopentyl]hept-5-enoyl"),
    ("PGF1alpha", "7-[(1R,2R,3R,5S)-3,5-dihydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]cyclopentyl]heptanoyl"),
    ("6 keto-PGF1alpha", "7-[(1R,2R,3R,5S)-3,5-dihydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]cyclopentyl]-6-oxoheptanoyl"),
    ("PGJ2", "(Z)-7-[(1S,5R)-5-[(E,3S)-3-hydroxyoct-1-enyl]-4-oxocyclopent-2-en-1-yl]hept-5-enoyl"),
    ("TXB2", "(Z)-7-[(2R,3S,4S)-4,6-dihydroxy-2-[(E,3S)-3-hydroxyoct-1-enyl]oxan-3-yl]hept-5-enoyl"),
    // (LTE4 は PubChem (LIPID MAPS) ではシステインのカルボキシ基でエステルにしてある)
    ("LTE4", "(2R)-2-amino-3-[(4S,5R,6E,8E,10Z,13Z)-1-carboxy-4-hydroxynonadeca-6,8,10,13-tetraen-5-yl]sulfanylpropanoyl"),
];

/// 鎖の `oxy` 接頭語 (`0:0` は hydroxy)
fn chain_oxy(spec: &str) -> Option<String> {
    if spec == "0:0" {
        return Some("hydroxy".into());
    }
    let (name, square) = chain_name(spec)?;
    Some(if square { format!("[{name}]oxy") } else { format!("({name})oxy") })
}

/// 鎖の基名 (`hexadecanoyl`, `(9Z)-octadec-9-enoyl`) と、それを囲む括弧が角括弧か (中に丸括弧があるか)
fn chain_name(spec: &str) -> Option<(String, bool)> {
    // (`Pge2`, `Txb2` のように 2 文字目から小文字でも同じ)
    if let Some((_, acyl)) = EICOSANOIDS.iter().find(|(k, _)| k.eq_ignore_ascii_case(spec)) {
        return Some((acyl.to_string(), true));
    }
    // (`o-` も O- (エーテル))
    let (kind, branch, rest) = if let Some(r) = spec.strip_prefix("O-").or_else(|| spec.strip_prefix("o-")) {
        (Kind::Alkyl, None, r)
    } else if let Some(r) = spec.strip_prefix("P-") {
        (Kind::Alkenyl, None, r)
    } else if let Some(r) = spec.strip_prefix("i-") {
        (Kind::Acyl, Some(2), r)
    } else if let Some(r) = spec.strip_prefix("a-") {
        (Kind::Acyl, Some(3), r)
    } else {
        (Kind::Acyl, None, spec)
    };
    // 鎖の後ろの修飾: `-OH(15S)`, `-2OH(5S,15S)`, `-3OH(5,6,15)` (ヒドロキシ), `+=O(5)` (オキソ)
    let (rest, mods) = match rest.find(['-', '+']) {
        Some(k) => (&rest[..k], Some(&rest[k..])),
        None => (rest, None),
    };
    let mut hydroxy: Vec<(usize, Option<char>)> = Vec::new();
    let mut oxo: Vec<usize> = Vec::new();
    // エポキシ `-O(14R,15S)`, `-O(12,13)`: 隣り合う 2 つの炭素
    let mut epoxy: Vec<(usize, Option<char>)> = Vec::new();
    let mut ms = mods.unwrap_or("");
    while !ms.is_empty() {
        let sign = ms.as_bytes()[0];
        let r = &ms[1..];
        let digits = r.bytes().take_while(u8::is_ascii_digit).count();
        let cnt: usize = if digits == 0 { 1 } else { r[..digits].parse().ok()? };
        let r = &r[digits..];
        if let (b'-', 1, Some(r)) = (sign, cnt, r.strip_prefix("O(")) {
            let close = r.find(')')?;
            let mut pair = Vec::new();
            for x in r[..close].split(',') {
                let x = x.trim();
                let geo = x.chars().last().filter(|c| matches!(c, 'R' | 'S'));
                pair.push((x.trim_end_matches(['R', 'S']).parse::<usize>().ok()?, geo));
            }
            if pair.len() != 2 || pair[1].0 != pair[0].0 + 1 {
                return None;
            }
            epoxy.extend(pair);
            ms = &r[close + 1..];
            continue;
        }
        let (is_oh, r) = match (sign, r.strip_prefix("OH("), r.strip_prefix("=O(")) {
            (b'-', Some(r), _) => (true, r),
            (b'+', _, Some(r)) => (false, r),
            _ => return None,
        };
        let close = r.find(')')?;
        let mut n_here = 0;
        for x in r[..close].split(',') {
            let x = x.trim();
            let geo = x.chars().last().filter(|c| matches!(c, 'R' | 'S'));
            let p: usize = x.trim_end_matches(['R', 'S']).parse().ok()?;
            if is_oh {
                hydroxy.push((p, geo));
            } else if geo.is_none() {
                oxo.push(p);
            } else {
                return None;
            }
            n_here += 1;
        }
        if n_here != cnt {
            return None;
        }
        ms = &r[close + 1..];
    }
    if !(hydroxy.is_empty() && oxo.is_empty() && epoxy.is_empty()) && !matches!(kind, Kind::Acyl) {
        return None;
    }
    let (nm, dbl) = match rest.find('(') {
        Some(k) => (&rest[..k], Some(rest[k + 1..].strip_suffix(')')?)),
        None => (rest, None),
    };
    let (n, m) = nm.split_once(':')?;
    let n: usize = n.parse().ok()?;
    let m: usize = m.parse().ok()?;
    // (二重結合: 位置と幾何)
    let mut bonds: Vec<(usize, Option<char>)> = Vec::new();
    if let Some(d) = dbl {
        for x in d.split(',') {
            let geo = x.chars().last().filter(|c| matches!(c, 'Z' | 'E'));
            let p: usize = x.trim_end_matches(['Z', 'E']).parse().ok()?;
            bonds.push((p, geo));
        }
    }
    if bonds.len() != m {
        return None;
    }
    if let Kind::Alkenyl = kind {
        bonds.insert(0, (1, Some('Z')));
    }
    if branch.is_some() && !bonds.is_empty() {
        return None;
    }
    // 主鎖の炭素数 (iso / anteiso は 1 つ少ない鎖にメチル)
    let len = n - usize::from(branch.is_some());
    if len < 1 || len > STEMS.len() || bonds.iter().any(|&(p, _)| p < 1 || p >= len) || bonds.len() >= MULT.len() {
        return None;
    }
    // (ヒドロキシは 2 位以降、オキソはアシルの 1 位以外。同じ位置に 2 つは付けない)
    let mut subs: Vec<usize> = hydroxy.iter().map(|h| h.0).chain(oxo.iter().copied()).chain(epoxy.iter().map(|e| e.0)).collect();
    subs.sort_unstable();
    if subs.iter().any(|&p| p < 2 || p > len) || subs.windows(2).any(|w| w[0] == w[1]) || hydroxy.len() >= MULT.len() || oxo.len() >= MULT.len() {
        return None;
    }
    let stem = STEMS[len - 1];
    let locs = bonds.iter().map(|b| b.0.to_string()).collect::<Vec<_>>().join(",");
    let (body, ending) = match kind {
        Kind::Acyl => ("oyl", "an"),
        _ => ("yl", "an"),
    };
    let core = if bonds.is_empty() {
        match kind {
            Kind::Acyl => format!("{stem}{ending}{body}"),
            _ => format!("{stem}{body}"),
        }
    } else {
        let a = if bonds.len() >= 2 { "a" } else { "" };
        let en = format!("{}en", MULT[bonds.len()]);
        match kind {
            Kind::Acyl => format!("{stem}{a}-{locs}-{en}{body}"),
            _ => format!("{stem}{a}-{locs}-{en}-1-{body}"),
        }
    };
    // 接頭語はアルファベット順 (hydroxy, methyl, oxo)
    let mut prefix = String::new();
    let loc_list = |v: &mut Vec<usize>| {
        v.sort_unstable();
        v.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(",")
    };
    if epoxy.len() > 2 {
        return None;
    }
    if !epoxy.is_empty() {
        prefix += &format!("{},{}-epoxy", epoxy[0].0, epoxy[1].0);
    }
    if !hydroxy.is_empty() {
        if !prefix.is_empty() {
            prefix.push('-');
        }
        let mut v: Vec<usize> = hydroxy.iter().map(|h| h.0).collect();
        prefix += &format!("{}-{}hydroxy", loc_list(&mut v), if v.len() > 1 { MULT[v.len()] } else { "" });
    }
    if let Some(b) = branch {
        if !prefix.is_empty() {
            prefix.push('-');
        }
        prefix += &format!("{}-methyl", len + 1 - b);
    }
    if !oxo.is_empty() {
        if !prefix.is_empty() {
            prefix.push('-');
        }
        let mut v = oxo.clone();
        prefix += &format!("{}-{}oxo", loc_list(&mut v), if v.len() > 1 { MULT[v.len()] } else { "" });
    }
    let mut geo: Vec<(usize, String)> = bonds.iter().filter_map(|&(p, g)| g.map(|g| (p, format!("{p}{g}")))).collect();
    if !geo.is_empty() && geo.len() != bonds.len() {
        return None;
    }
    let chir: Vec<(usize, String)> = hydroxy.iter().chain(epoxy.iter()).filter_map(|&(p, g)| g.map(|g| (p, format!("{p}{g}")))).collect();
    // (`-2OH(7S,17)`: 立体の書いてない位置は記述子なし)
    geo.extend(chir);
    geo.sort_by_key(|g| g.0);
    let geo: Vec<String> = geo.into_iter().map(|g| g.1).collect();
    let name = if geo.is_empty() { format!("{prefix}{core}") } else { format!("({})-{prefix}{core}", geo.join(",")) };
    Some((name, !geo.is_empty()))
}

/// 2 本鎖のグリセロリン脂質の頭部 (sn-3 の O に付く基)。
fn head(class: &str) -> Option<&'static str> {
    Some(match class {
        "PA" => "phosphonooxy",
        "PC" => "[2-(trimethylazaniumyl)ethoxy(oxido)phosphoryl]oxy",
        "PE" => "[2-aminoethoxy(hydroxy)phosphoryl]oxy",
        "PE-NMe" => "[2-(methylamino)ethoxy(hydroxy)phosphoryl]oxy",
        "PE-NMe2" => "[2-(dimethylamino)ethoxy(hydroxy)phosphoryl]oxy",
        "PS" => "[(2S)-2-amino-2-carboxyethoxy(hydroxy)phosphoryl]oxy",
        "PG" => "[(2S)-2,3-dihydroxypropoxy(hydroxy)phosphoryl]oxy",
        // PubChem の構造に合わせ、イノシトールは一部の立体だけを書く
        "PI" => "[hydroxy-[(2R,3S,5R,6R)-2,3,4,5,6-pentahydroxycyclohexyl]oxyphosphoryl]oxy",
        "PIP" => "[hydroxy-[(1S,3R)-2,4,5,6-tetrahydroxy-3-phosphonooxycyclohexyl]oxyphosphoryl]oxy",
        "CDP-DG" => "[[[(2R,3S,4R,5R)-5-(4-amino-2-oxopyrimidin-1-yl)-3,4-dihydroxyoxolan-2-yl]methoxy-hydroxyphosphoryl]oxy-hydroxyphosphoryl]oxy",
        "PGP" => "[hydroxy-[(2S)-2-hydroxy-3-phosphonooxypropoxy]phosphoryl]oxy",
        _ => return None,
    })
}

/// スフィンゴ脂質 `Cer(d18:1/16:0)`, `SM(d18:0/18:1(9Z))`, `GlcCer(t18:1(8Z)/25:0(2OH[R]))`, `CerP(...)`, `GalCer(...)`。
/// 塩基は `d` (1,3-ジオール, 2S,3R) と `t` (1,3,4-トリオール, 2S,3S,4R)。位置のない `d18:1` は 4E。
/// アシルの後ろの `(2OH[R])` は 2 位のヒドロキシ
fn parse_sphingo(name: &str, class: &str, body: &str) -> Option<ParseResult> {
    let head = match class {
        "Cer" => None,
        "SM" => Some("[2-(trimethylazaniumyl)ethoxy(oxido)phosphoryl]oxy"),
        "CerP" => Some("phosphonooxy"),
        "GlcCer" => Some("beta-D-glucopyranosyloxy"),
        "GalCer" => Some("beta-D-galactopyranosyloxy"),
        _ => return None,
    };
    let (base, acyl) = body.split_once('/')?;
    if acyl.contains('/') {
        return None;
    }
    // 塩基
    // (`m` は 1-デオキシ: 1 位がメチル。頭部は付かない)
    let (tri, deoxy, b) = match base.as_bytes().first()? {
        b'd' => (false, false, &base[1..]),
        b't' => (true, false, &base[1..]),
        b'm' if head.is_none() => (false, true, &base[1..]),
        _ => return None,
    };
    let (nm, dbl) = match b.find('(') {
        Some(k) => (&b[..k], Some(b[k + 1..].strip_suffix(')')?)),
        None => (b, None),
    };
    let (n, m) = nm.split_once(':')?;
    let (len, m): (usize, usize) = (n.parse().ok()?, m.parse().ok()?);
    let mut bonds: Vec<(usize, char)> = Vec::new();
    match dbl {
        Some(d) => {
            for x in d.split(',') {
                let g = x.chars().last().filter(|c| matches!(c, 'E' | 'Z'))?;
                bonds.push((x[..x.len() - 1].parse().ok()?, g));
            }
        }
        None if m == 1 && !tri => bonds.push((4, 'E')),
        // (位置のない `d18:2` は 4E,14Z のスフィンガジエニン)
        None if m == 2 && !tri && len == 18 => bonds.extend([(4, 'E'), (14, 'Z')]),
        None if m == 0 => {}
        None => return None,
    }
    let first = if tri { 5 } else { 4 };
    if bonds.len() != m || len < 6 || len > STEMS.len() || bonds.iter().any(|&(p, _)| p < first || p >= len) || m >= MULT.len() {
        return None;
    }
    // アシル (`(2OH[R])`, `(2OH)` は `-OH(2R)` に)
    let mut acyl = acyl.to_string();
    for (from, to) in [("(2OH[R])", "-OH(2R)"), ("(2OH[S])", "-OH(2S)"), ("(2OH)", "-OH(2)")] {
        if let Some(a) = acyl.strip_suffix(from) {
            acyl = format!("{a}{to}");
        }
    }
    let amino = if acyl == "0:0" {
        "amino".to_string()
    } else {
        let (a, sq) = chain_name(&acyl)?;
        if sq { format!("[{a}amino]") } else { format!("({a}amino)") }
    };
    let mut desc: Vec<(usize, String)> = vec![(2, "2S".into()), (3, if tri { "3S" } else { "3R" }.into())];
    if tri {
        desc.push((4, "4R".into()));
    }
    desc.extend(bonds.iter().map(|&(p, g)| (p, format!("{p}{g}"))));
    desc.sort_by_key(|d| d.0);
    let desc: Vec<String> = desc.into_iter().map(|d| d.1).collect();
    let stem = STEMS[len - 1];
    let locs: Vec<String> = bonds.iter().map(|b| b.0.to_string()).collect();
    let chain = if bonds.is_empty() {
        format!("{stem}an")
    } else {
        format!("{stem}{}-{}-{}en", if bonds.len() > 1 { "a" } else { "" }, locs.join(","), MULT[bonds.len()])
    };
    let text = match head {
        None if deoxy => format!("({})-2-{amino}{chain}-3-ol", desc.join(",")),
        None => format!("({})-2-{amino}{chain}e-{}", desc.join(","), if tri { "1,3,4-triol" } else { "1,3-diol" }),
        Some(h) => format!("({})-2-{amino}-1-{h}{chain}-{}", desc.join(","), if tri { "3,4-diol" } else { "3-ol" }),
    };
    let mut r = crate::parse(&text).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    r.name = name.to_string();
    for c in &mut r.structure.components {
        c.annotations = vec![crate::structure::SpanAnnotation {
            span: 0..name.len(),
            kind: crate::structure::AnnotationKind::Component,
            atoms: (0..c.atoms.len()).collect(),
            bonds: vec![],
        }];
    }
    r.warnings.push(format!("LIPID MAPS shorthand read as {text}"));
    Some(r)
}

/// LIPID MAPS 2020 の種レベルの略記 `Cer 18:1;2O/16:0;(3OH)(FA 17:0)`, `Cer 18:0;3O/22:0;(2OH)`, `Cer 18:1;2O/24:0`。
/// 二重結合の位置が決まる形だけ (塩基は飽和か `:1` = 4E (トリオールは 8E)、アシルと FA は飽和)。立体は書かない
/// (この表記は立体を決めない)。`;2O` は 1,3-ジオール、`;3O` は 1,3,4-トリオール
fn parse_cer_species(name: &str) -> Option<ParseResult> {
    let body = name.strip_prefix("Cer ")?;
    let (base, acyl) = body.split_once('/')?;
    let (bnm, box_) = base.split_once(';')?;
    let tri = match box_ {
        "2O" => false,
        "3O" => true,
        _ => return None,
    };
    let (bl, bm) = bnm.split_once(':')?;
    let (bl, bm): (usize, usize) = (bl.parse().ok()?, bm.parse().ok()?);
    // (`:1` は 1,3-ジオールなら 4E、1,3,4-トリオールなら 8E (PubChem))
    if bm > 1 || bl < 10 || bl > STEMS.len() {
        return None;
    }
    // アシル `16:0`, `16:0;(3OH)`, `16:0;(3OH)(FA 17:0)`
    let (anm, amod) = match acyl.split_once(';') {
        Some((a, m)) => (a, Some(m)),
        None => (acyl, None),
    };
    let (al, am) = anm.split_once(':')?;
    let al: usize = al.parse().ok()?;
    if am != "0" || al < 2 || al > STEMS.len() {
        return None;
    }
    let mut oh = None;
    let mut fa = None;
    if let Some(m) = amod {
        let r = m.strip_prefix('(')?;
        let (pos, rest) = r.split_once("OH)")?;
        let pos: usize = pos.parse().ok()?;
        if pos < 2 || pos > al {
            return None;
        }
        oh = Some(pos);
        if !rest.is_empty() {
            let f = rest.strip_prefix("(FA ")?.strip_suffix(')')?;
            let (fl, fm) = f.split_once(':')?;
            let fl: usize = fl.parse().ok()?;
            if fm != "0" || fl < 1 || fl > STEMS.len() {
                return None;
            }
            fa = Some(fl);
        }
    }
    let acyl_name = match (oh, fa) {
        (None, _) => format!("{}anoyl", STEMS[al - 1]),
        (Some(p), None) => format!("{p}-hydroxy{}anoyl", STEMS[al - 1]),
        (Some(p), Some(f)) => {
            let fan = if f == 1 { "formyl".to_string() } else { format!("{}anoyl", STEMS[f - 1]) };
            format!("{p}-({fan}oxy){}anoyl", STEMS[al - 1])
        }
    };
    let db = if tri { 8 } else { 4 };
    let chain = if bm == 1 { format!("({db}E)-2-[({acyl_name})amino]{}-{db}-ene", STEMS[bl - 1]) } else { format!("2-[({acyl_name})amino]{}ane", STEMS[bl - 1]) };
    let text = format!("{chain}-{}", if tri { "1,3,4-triol" } else { "1,3-diol" });
    let mut r = crate::parse(&text).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    r.name = name.to_string();
    for c in &mut r.structure.components {
        c.annotations = vec![crate::structure::SpanAnnotation {
            span: 0..name.len(),
            kind: crate::structure::AnnotationKind::Component,
            atoms: (0..c.atoms.len()).collect(),
            bonds: vec![],
        }];
    }
    r.warnings.push(format!("LIPID MAPS species shorthand read as {text}"));
    Some(r)
}

pub(crate) fn parse_lipid(name: &str) -> Option<ParseResult> {
    if name.starts_with("Cer ") {
        return parse_cer_species(name);
    }
    let open = name.find('(')?;
    // (PubChem の登録名は `Pgp(`, `Cdp-DG(`, `Pip(` のように書き、リゾ体は `LysoPE(18:0/0:0)`)
    let class = match &name[..open] {
        "Pgp" => "PGP",
        "Cdp-DG" => "CDP-DG",
        "Pip" => "PIP",
        "LysoPE" if name.contains("0:0") => "PE",
        "LysoPC" if name.contains("0:0") => "PC",
        "LysoPA" if name.contains("0:0") => "PA",
        c => c,
    };
    if matches!(class, "Cer" | "SM" | "CerP" | "GlcCer" | "GalCer") {
        return parse_sphingo(name, class, name[open + 1..].strip_suffix(')')?);
    }
    if !matches!(class, "TG" | "DG" | "MG" | "PA" | "PC" | "PE" | "PE-NMe" | "PE-NMe2" | "PS" | "PG" | "PGP" | "PI" | "PIP" | "CDP-DG" | "CL") {
        return None;
    }
    // 後ろの `[rac]` (ラセミ: 2 位の立体なし), `[iso2]`, `[iso6]` (位置異性体の混合の代表: そのまま)
    let (body, tag) = match name.rfind(")[") {
        Some(k) if name.ends_with(']') => (&name[open + 1..k], &name[k + 2..name.len() - 1]),
        _ => (name[open + 1..].strip_suffix(')')?, ""),
    };
    // (PubChem の `[rac]` の構造も片方の鏡像体で描いてある。それに合わせる)
    match tag {
        "" | "rac" => {}
        t if t.starts_with("iso") && t[3..].bytes().all(|c| c.is_ascii_digit()) => {}
        _ => return None,
    }
    // 鎖は `/` (括弧の外) で分ける
    let mut chains: Vec<&str> = Vec::new();
    let (mut depth, mut st) = (0i32, 0usize);
    for (i, c) in body.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            '/' if depth == 0 => {
                chains.push(&body[st..i]);
                st = i + 1;
            }
            '_' => return None,
            _ => {}
        }
    }
    chains.push(&body[st..]);
    let glycerides = matches!(class, "TG" | "DG" | "MG");
    let want = match class {
        "CL" => 4,
        _ if glycerides => 3,
        _ => 2,
    };
    if chains.len() != want {
        return None;
    }
    // (修飾のない PI は PubChem では立体の書き方が違う。`normalize::lipid` で読む)
    if class == "PI" && !chains.iter().any(|c| !c.starts_with("O-") && !c.starts_with("P-") && (c.contains(['-', '+']) || c.starts_with(|c: char| c.is_ascii_alphabetic()))) {
        return None;
    }
    let mut parts: Vec<String> = chains.iter().map(|c| chain_oxy(c)).collect::<Option<_>>()?;
    let zeros = chains.iter().filter(|c| **c == "0:0").count();
    match class {
        "TG" if zeros != 0 => return None,
        "DG" if zeros != 1 => return None,
        "MG" if zeros != 2 => return None,
        _ => {}
    }
    let text = if class == "CL" {
        // カルジオリピン: 1',3'-ビス(1,2-ジアシル-sn-グリセロ-3-ホスホ)グリセロール。2 つ目のグリセロールは sn-3 の C1 で付ける
        format!(
            "1-{}-2-{}-3-[hydroxy[2-hydroxy-3-[hydroxy(3-{}-2-{}propoxy)phosphoryl]oxypropoxy]phosphoryl]oxypropane",
            parts[0], parts[1], parts[2], parts[3]
        )
    } else {
        if !glycerides {
            parts.push(head(class)?.to_string());
        }
        format!("1-{}-2-{}-3-{}propane", parts[0], parts[1], parts[2])
    };
    let mut r = crate::parse(&text).ok()?;
    if r.structure.components.len() != 1 {
        return None;
    }
    let c = &mut r.structure.components[0];
    // PubChem (LIPID MAPS) の向き: `sn1-C[C@H](C-sn3)O-sn2` (sn-1 から見て H, sn-3, O2 が反時計回り)
    if glycerides {
        // sn-1 と sn-3 が同じなら 2 位は立体中心でない。TG は (位置異性体の代表 `[isoN]` を除いて) 逆の向きに描いてある
        let reversed = class == "TG" && !tag.starts_with("iso");
        if parts[0] != parts[2] {
            let lab = |l: &str| c.locants.iter().find(|x| x.parent == 0 && x.label == l).map(|x| x.atom);
            let (c1, c2, c3) = (lab("1")?, lab("2")?, lab("3")?);
            let o2 = neighbors(c, c2).into_iter().find(|&o| c.atoms[o].element == "O")?;
            c.stereo.push(StereoDescriptor::Spatial { atom: c2, nbrs: [Some(c1), None, Some(c3), Some(o2)], cw: reversed });
        }
    } else {
        // リン脂質のグリセロール: O-P の腕が sn-3。もう片方の O は P に付かない (アシル・エーテル・OH)。
        // 頭部の立体中心 (記述子が付いたもの) とカルジオリピンの中央のグリセロール (両腕が O-P) は除く
        let has_p = |c: &crate::structure::Component, o: usize| neighbors(c, o).into_iter().any(|x| c.atoms[x].element == "P");
        let mut add = Vec::new();
        for c2 in 0..c.atoms.len() {
            if c.atoms[c2].element != "C" || c.stereo.iter().any(|d| matches!(d, StereoDescriptor::Tetrahedral { atom, .. } if *atom == c2)) {
                continue;
            }
            let nb = neighbors(c, c2);
            let os: Vec<usize> = nb.iter().copied().filter(|&x| c.atoms[x].element == "O").collect();
            let cs: Vec<usize> = nb.iter().copied().filter(|&x| c.atoms[x].element == "C").collect();
            if nb.len() != 3 || os.len() != 1 || cs.len() != 2 || has_p(c, os[0]) {
                continue;
            }
            let arm_o = |x: usize| neighbors(c, x).into_iter().find(|&o| c.atoms[o].element == "O" && neighbors(c, x).len() == 2);
            let (Some(oa), Some(ob)) = (arm_o(cs[0]), arm_o(cs[1])) else { continue };
            let (sn1, sn3) = match (has_p(c, oa), has_p(c, ob)) {
                (false, true) => (cs[0], cs[1]),
                (true, false) => (cs[1], cs[0]),
                _ => continue,
            };
            add.push(StereoDescriptor::Spatial { atom: c2, nbrs: [Some(sn1), None, Some(sn3), Some(os[0])], cw: false });
        }
        c.stereo.extend(add);
        // カルジオリピンの中央のグリセロール: 前の組 (a/b) の側の C1' から見て H, C3', OH が時計回り (PubChem)。
        // 2 つの組が同じなら立体中心でない
        if class == "CL" && (&parts[0], &parts[1]) != (&parts[2], &parts[3]) {
            let lab3 = c.locants.iter().find(|x| x.parent == 0 && x.label == "3").map(|x| x.atom)?;
            let step = |from: usize, at: usize, el: &str| neighbors(c, at).into_iter().find(|&x| x != from && c.atoms[x].element == el);
            let o = step(usize::MAX, lab3, "O")?;
            let p = step(lab3, o, "P")?;
            let o2 = neighbors(c, p).into_iter().find(|&x| x != o && c.atoms[x].element == "O" && neighbors(c, x).len() == 2)?;
            let c1 = step(p, o2, "C")?;
            let mid = step(o2, c1, "C")?;
            let c3 = step(c1, mid, "C")?;
            let oh = step(usize::MAX, mid, "O")?;
            c.stereo.push(StereoDescriptor::Spatial { atom: mid, nbrs: [Some(c1), None, Some(c3), Some(oh)], cw: true });
        }
    }
    r.name = name.to_string();
    for c in &mut r.structure.components {
        c.annotations = vec![crate::structure::SpanAnnotation {
            span: 0..name.len(),
            kind: crate::structure::AnnotationKind::Component,
            atoms: (0..c.atoms.len()).collect(),
            bonds: vec![],
        }];
    }
    r.warnings.push(format!("LIPID MAPS shorthand read as {text}"));
    Some(r)
}

fn neighbors(c: &crate::structure::Component, i: usize) -> Vec<usize> {
    c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect()
}
