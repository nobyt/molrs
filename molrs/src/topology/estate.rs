//! 電子位相状態 (E-state) 指数。

use super::mol::{outer_electrons, period, TopoGraph};
use super::Out;
use crate::elements::atomic_number;

/// Hall-Kier の原子型。接頭辞 s/d/t/a が単/二重/三重/芳香族結合の並び、
/// 続いて元素記号と H 数 (JCICS 1995, 35, 1039)。
const TYPES: [&str; 79] = [
    "sLi", "ssBe", "ssssBe", "ssBH", "sssB", "ssssB", "sCH3", "dCH2", "ssCH2", "tCH", "dsCH",
    "aaCH", "sssCH", "ddC", "tsC", "dssC", "aasC", "aaaC", "ssssC", "sNH3", "sNH2", "ssNH2", "dNH",
    "ssNH", "aaNH", "tN", "sssNH", "dsN", "aaN", "sssN", "ddsN", "aasN", "ssssN", "sOH", "dO",
    "ssO", "aaO", "sF", "sSiH3", "ssSiH2", "sssSiH", "ssssSi", "sPH2", "ssPH", "sssP", "dsssP",
    "sssssP", "sSH", "dS", "ssS", "aaS", "dssS", "ddssS", "sCl", "sGeH3", "ssGeH2", "sssGeH",
    "ssssGe", "sAsH2", "ssAsH", "sssAs", "sssdAs", "sssssAs", "sSeH", "dSe", "ssSe", "aaSe",
    "dssSe", "ddssSe", "sBr", "sSnH3", "ssSnH2", "sssSnH", "ssssSn", "sI", "sPbH3", "ssPbH2",
    "sssPbH", "ssssPb",
];

struct AtomType {
    z: u8,
    /// H 数。電子不足元素で SMARTS が H を指定しない型は `None`
    hs: Option<usize>,
    /// 結合記号 (ソート済み)
    bonds: Vec<u8>,
}

fn parse_type(name: &str) -> AtomType {
    let at = name
        .find(|c: char| c.is_ascii_uppercase())
        .expect("element symbol");
    let (prefix, rest) = name.split_at(at);
    let mut bonds = prefix.as_bytes().to_vec();
    bonds.sort_unstable();
    // "SiH2" のように元素記号の後ろに H 数が付く (元素 H 自体は型にない)
    let (symbol, hs) = match rest.find('H') {
        Some(h) => (&rest[..h], rest[h + 1..].parse().unwrap_or(1)),
        None => (rest, 0),
    };
    let z = atomic_number(symbol).expect("known element");
    AtomType {
        z,
        hs: (hs > 0 || z > 5).then_some(hs),
        bonds,
    }
}

fn bond_symbol(order: f64) -> u8 {
    match order {
        1.0 => b's',
        1.5 => b'a',
        2.0 => b'd',
        3.0 => b't',
        _ => b'?',
    }
}

fn matches(g: &TopoGraph, i: usize, name: &str, t: &AtomType) -> bool {
    if g.z[i] != t.z || g.degree(i) != t.bonds.len() || t.hs.is_some_and(|h| h != g.hs[i]) {
        return false;
    }
    let mut bonds: Vec<u8> = g.adj[i]
        .iter()
        .map(|&(_, b)| bond_symbol(g.bonds[b].order))
        .collect();
    let terminal_o = |j: usize| g.z[j] == 8 && g.degree(j) == 1 && g.hs[j] == 0;
    match name {
        // ニトロ基・スルホニル基は、末端 O への結合を電荷分離形でも d とみなす
        "ddsN" | "ddssS" => {
            let n_o = g.adj[i].iter().filter(|&&(j, _)| terminal_o(j)).count();
            let doubles = g.adj[i]
                .iter()
                .filter(|&&(j, b)| {
                    let s = bond_symbol(g.bonds[b].order);
                    s != b's' && !(name == "ddsN" && s == b'a') && !terminal_o(j)
                })
                .count();
            let multiple_o = bonds.iter().filter(|&&s| s == b'd').count();
            n_o >= 2 && doubles == 0 && multiple_o <= 2
        }
        // 縮合位の N は 3 本目が芳香族結合でもよい
        "aasN" => {
            bonds.sort_unstable();
            bonds == b"aas" || bonds == b"aaa"
        }
        _ => {
            bonds.sort_unstable();
            bonds == t.bonds
        }
    }
}

/// 原子ごとの E-state: S_i = I_i + Σ_j (I_i - I_j) / (d_ij + 1)^2。
fn indices(g: &TopoGraph) -> Vec<f64> {
    let intrinsic: Vec<f64> = (0..g.n)
        .map(|i| {
            let d = g.degree(i) as f64;
            if d == 0.0 {
                return 0.0;
            }
            let dv = outer_electrons(g.z[i]).map_or(0.0, |zv| zv - g.hs[i] as f64);
            (4.0 / period(g.z[i]).powi(2) * dv + 1.0) / d
        })
        .collect();
    let mut s = intrinsic.clone();
    for (i, j, d) in g.dist().upper() {
        if d.is_finite() {
            let delta = (intrinsic[i] - intrinsic[j]) / (d + 1.0).powi(2);
            s[i] += delta;
            s[j] -= delta;
        }
    }
    s
}

pub(super) fn calculate(g: &TopoGraph, out: &mut Out) {
    let s = indices(g);
    let max = |v: &mut dyn Iterator<Item = f64>| v.reduce(f64::max).unwrap_or(f64::NAN);
    let min = |v: &mut dyn Iterator<Item = f64>| v.reduce(f64::min).unwrap_or(f64::NAN);
    out.push("MaxEStateIndex", max(&mut s.iter().copied()));
    out.push("MinEStateIndex", min(&mut s.iter().copied()));
    out.push("MaxAbsEStateIndex", max(&mut s.iter().map(|x| x.abs())));
    out.push("MinAbsEStateIndex", min(&mut s.iter().map(|x| x.abs())));
    out.push("SumEStateIndex", s.iter().sum());
    for name in TYPES {
        let t = parse_type(name);
        let hits: Vec<f64> = (0..g.n)
            .filter(|&i| matches(g, i, name, &t))
            .map(|i| s[i])
            .collect();
        out.push(format!("N{name}"), hits.len() as f64);
        out.push(format!("S{name}"), hits.iter().sum());
        out.push(format!("MAX{name}"), max(&mut hits.iter().copied()));
        out.push(format!("MIN{name}"), min(&mut hits.iter().copied()));
    }
}
