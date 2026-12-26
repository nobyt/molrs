//! SMILES → 3D → XYZ → 結合予測 → SMILES の往復検査。
//!
//! 結合予測は XYZ の**テキスト**だけを受け取る。原子の並びと分子の向きは乱数で
//! 変えてあるので、元の SMILES の書き順が答えの手がかりになることはない。
//! 照合にだけ、並べ替えの対応表を使う。

use std::collections::BTreeMap;

use crate::canon::to_canonical_smiles;
use crate::conformer::{component_of, embed_molecule, Conformer, EmbedError, EmbedParams};
use crate::geometry::{SeededRng, Vec3};
use crate::graph::{build_molecule_graph, MoleculeGraph};
use crate::perceive::{perceive, PerceiveError, Perceived};
use crate::stereo::written_stereo;
use crate::xyz::Xyz;
use crate::ChemError;

/// 元の分子と予測の一致の度合い。
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Agreement {
    /// 結合・水素・電荷の位置・指定された立体が全て一致
    Exact,
    /// 同じ分子だが、非局在化した電荷や二重結合を別の極限構造で書いている
    /// (骨格・原子ごとの H の数・成分ごとの電荷と不対電子の数は一致する)
    Resonance,
    /// 結合・水素・電荷は一致するが、指定された立体のどれかが違う
    Stereo,
    /// 結合・水素・電荷のどれかが違う
    Constitution,
}

/// 往復できなかった理由。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RoundtripError {
    /// 元の SMILES を読めない
    Input(ChemError),
    /// 3D 座標を作れない
    Embed(EmbedError),
    /// 結合を予測できない
    Perceive(PerceiveError),
}

impl std::fmt::Display for RoundtripError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RoundtripError::Input(e) => write!(f, "input: {e}"),
            RoundtripError::Embed(e) => write!(f, "embed: {e}"),
            RoundtripError::Perceive(e) => write!(f, "perceive: {e}"),
        }
    }
}

impl std::error::Error for RoundtripError {}

/// 往復の結果。
#[derive(Debug, Clone)]
pub struct Roundtrip {
    pub xyz: String,
    pub perceived: Perceived,
    pub agreement: Agreement,
}

/// 往復検査の設定。
#[derive(Debug, Clone)]
pub struct RoundtripParams {
    pub embed: EmbedParams,
    /// XYZ のコメント行に全電荷を書くか
    pub write_charge: bool,
}

impl Default for RoundtripParams {
    fn default() -> Self {
        RoundtripParams {
            embed: EmbedParams::default(),
            write_charge: true,
        }
    }
}

/// SMILES を 1 往復させ、元の分子と照合する。
pub fn roundtrip(smiles: &str, params: &RoundtripParams) -> Result<Roundtrip, RoundtripError> {
    let g = build_molecule_graph(smiles).map_err(RoundtripError::Input)?;
    let conf = embed_molecule(&g, &params.embed).map_err(RoundtripError::Embed)?;
    let mut rng = SeededRng::new(params.embed.seed ^ 0x5CAB1E);
    // 出力の並び順 → 元の原子 idx
    let mut source: Vec<usize> = (0..g.atoms.len()).collect();
    for i in (1..source.len()).rev() {
        source.swap(i, (rng.next_u64() % (i as u64 + 1)) as usize);
    }
    let mut xyz = Xyz::from_conformer(&g, &rotated(&conf, &mut rng));
    xyz.atoms = source.iter().map(|&i| xyz.atoms[i]).collect();
    xyz.coords = source.iter().map(|&i| xyz.coords[i]).collect();
    if !params.write_charge {
        xyz.charge = None;
    }
    let text = xyz.to_string();

    let read = Xyz::parse(&text).expect("our own XYZ is readable");
    let perceived = perceive(&read).map_err(RoundtripError::Perceive)?;
    let agreement = compare(&g, smiles, &source, &perceived);
    Ok(Roundtrip {
        xyz: text,
        perceived,
        agreement,
    })
}

/// 乱数で選んだ向きに回す。
fn rotated(conf: &Conformer, rng: &mut SeededRng) -> Conformer {
    let mut random = || {
        Vec3::new(
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
        )
    };
    let x = random().normalized().unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    let z = x.cross(random()).normalized().unwrap_or(Vec3::ZERO);
    let y = z.cross(x);
    Conformer {
        coords: conf
            .coords
            .iter()
            .map(|c| x * c.x + y * c.y + z * c.z)
            .collect(),
    }
}

/// 立体と同位体の記述を SMILES から取り除く。
fn flat(smiles: &str) -> String {
    let mut out = String::new();
    let mut after_bracket = false;
    for c in smiles.chars() {
        match c {
            '@' | '/' | '\\' => {}
            _ if after_bracket && c.is_ascii_digit() => continue,
            _ => out.push(c),
        }
        after_bracket = c == '[';
    }
    out
}

/// `source` は XYZ の並び順 → 元の原子 idx。
fn compare(g: &MoleculeGraph, smiles: &str, source: &[usize], p: &Perceived) -> Agreement {
    let canon = |s: &str| build_molecule_graph(&flat(s)).map(|g| to_canonical_smiles(&g));
    let same = canon(smiles).is_ok_and(|a| Ok(a) == canon(&p.smiles));
    let q = build_molecule_graph(&p.smiles).expect("perceive() returns readable SMILES");
    // 元の原子 idx → 予測のグラフの idx (暗黙に書かれた H は None)
    let mut to_pred = vec![None; g.atoms.len()];
    for (pi, &x) in p.atom_order.iter().enumerate() {
        to_pred[source[x]] = q.parser_to_graph[pi];
    }
    if !same && !same_up_to_resonance(g, &q, &to_pred) {
        return Agreement::Constitution;
    }
    if !same_stereo(g, &q, &to_pred) {
        return Agreement::Stereo;
    }
    if same {
        Agreement::Exact
    } else {
        Agreement::Resonance
    }
}

/// 骨格の結合と原子ごとの H の数が同じで、連結成分ごとに電荷と不対電子の数も同じか。
/// 核の配置と電子の数が同じなら、違いは極限構造の書き方だけである。
fn same_up_to_resonance(g: &MoleculeGraph, q: &MoleculeGraph, to_pred: &[Option<usize>]) -> bool {
    let mut from_pred = vec![None; q.atoms.len()];
    for (i, p) in to_pred.iter().enumerate() {
        if let Some(p) = p {
            from_pred[*p] = Some(i);
        }
    }
    let skeleton = (0..g.atoms.len()).all(|i| {
        let Some(p) = to_pred[i] else { return true };
        // 暗黙の H どうしは区別しない (どちらも None)
        let mut a: Vec<_> = g.adjacency[i]
            .iter()
            .map(|&j| to_pred[j].map(|_| j))
            .collect();
        let mut b: Vec<_> = q.adjacency[p].iter().map(|&j| from_pred[j]).collect();
        a.sort_unstable();
        b.sort_unstable();
        a == b
    });
    if !skeleton {
        return false;
    }
    let component = component_of(g);
    let mut electrons: BTreeMap<usize, [(i32, usize); 2]> = BTreeMap::new();
    for (i, p) in to_pred.iter().enumerate() {
        let Some(p) = *p else { continue };
        for (side, (g, a)) in [(g, i), (q, p)].into_iter().enumerate() {
            let slot = &mut electrons.entry(component[i]).or_default()[side];
            slot.0 += g.atoms[a].formal_charge as i32;
            slot.1 += unpaired(g, a);
        }
    }
    electrons.values().all(|[a, b]| a == b)
}

/// 典型元素の原子の不対電子の数 (0 か 1)。
fn unpaired(g: &MoleculeGraph, a: usize) -> usize {
    let group = match g.atoms[a].atomic_num {
        1 => 1,
        z @ 5..=9 => z as i32 - 2,
        z @ 13..=17 => z as i32 - 10,
        z @ 31..=35 => z as i32 - 28,
        z @ 49..=53 => z as i32 - 46,
        _ => return 0,
    };
    let bonds: f64 = g
        .bonds
        .iter()
        .zip(&g.kekule_bond_orders)
        .filter(|(b, _)| b.begin_idx == a || b.end_idx == a)
        .map(|(b, order)| order * b.share(a))
        .sum();
    (group - g.atoms[a].formal_charge as i32 - bonds as i32).rem_euclid(2) as usize
}

/// 元の SMILES に書かれた立体が、予測でも全て同じ向きか。
/// 元に書かれていない中心は、座標がどちらか一方に決めるので問わない。
/// 元が立体中心でない原子に `@` を付けていれば、予測に無いので不一致とする (厳しい側)。
fn same_stereo(g: &MoleculeGraph, q: &MoleculeGraph, to_pred: &[Option<usize>]) -> bool {
    let want = written_stereo(g);
    let got = written_stereo(q);
    // `a` が暗黙の H なら、`near` に付いた H
    let map = |a: usize, near: usize| {
        to_pred[a].or_else(|| {
            q.adjacency[to_pred[near]?]
                .iter()
                .copied()
                .find(|&x| q.atoms[x].atomic_num == 1)
        })
    };
    let is_h = |a: usize| g.atoms[a].atomic_num == 1;
    let centers = want.centers.iter().all(|&(c, quad, positive)| {
        // `[C@]([2H])([H])` のように同位体だけで決まる中心は XYZ に残らない
        if g.adjacency[c].iter().filter(|&&a| is_h(a)).count() > 1 {
            return true;
        }
        let Some(&(_, other, sign)) = got.centers.iter().find(|x| Some(x.0) == to_pred[c]) else {
            return false;
        };
        let mapped = quad.map(|a| map(a, c));
        let mut swaps = 0;
        let mut seq: Vec<usize> = Vec::new();
        for m in mapped {
            match other.iter().position(|&o| Some(o) == m) {
                Some(k) => seq.push(k),
                None => return false,
            }
        }
        for i in 0..4 {
            swaps += (0..i).filter(|&j| seq[j] > seq[i]).count();
        }
        (swaps % 2 == 0) == (sign == positive)
    });
    centers
        && want.bonds.iter().all(|&([i, j, k, l], cis)| {
            let (pj, pk) = (to_pred[j], to_pred[k]);
            got.bonds.iter().any(|&([a, b, c, d], other)| {
                let (a, d) = if (Some(b), Some(c)) == (pj, pk) {
                    (a, d)
                } else if (Some(c), Some(b)) == (pj, pk) {
                    (d, a)
                } else {
                    return false;
                };
                cis == (other ^ (Some(a) != map(i, j)) ^ (Some(d) != map(l, k)))
            })
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 照合器が違いを見逃さないこと。並びは元のまま、予測だけを差し替える。
    fn judge(original: &str, predicted: &str) -> Agreement {
        let g = build_molecule_graph(original).unwrap();
        let source: Vec<usize> = (0..g.atoms.len()).collect();
        let heavy = build_molecule_graph(predicted).unwrap().parser_to_graph;
        let p = Perceived {
            smiles: predicted.to_string(),
            atom_order: heavy.iter().map(|x| x.unwrap()).collect(),
        };
        compare(&g, original, &source, &p)
    }

    #[test]
    fn differences_are_noticed() {
        use Agreement::*;
        for (a, b, want) in [
            ("N[C@@H](C)O", "N[C@@H](C)O", Exact),
            ("N[C@@H](C)O", "N[C@H](C)O", Stereo),
            ("N[C@@H](C)O", "NC(C)O", Stereo),
            ("NC(C)O", "N[C@H](C)O", Exact),
            ("F/C=C/F", "F/C=C\\F", Stereo),
            ("F/C=C/F", "FC=CF", Stereo),
            ("C[C@H]1CC[C@@H](O)CC1", "C[C@H]1CC[C@H](O)CC1", Stereo),
            ("CC=O", "CCO", Constitution),
            ("CC=CC", "C=CCC", Constitution),
            ("CC[O-]", "CC[O]", Constitution),
            ("[Na+].[Cl-]", "[Na].[Cl]", Constitution),
            ("CCn1cc[n+](C)c1", "CC[n+]1ccn(C)c1", Resonance),
            ("C=C[O-]", "[CH2-]C=O", Resonance),
            // 電荷の合計は同じでも、水素の位置が違えば互変異性体
            ("CC(=O)C", "CC(O)=C", Constitution),
            // 開殻と閉殻は極限構造の関係ではない
            ("C=C", "[CH2][CH2]", Constitution),
        ] {
            assert_eq!(judge(a, b), want, "{a} vs {b}");
        }
    }
}
