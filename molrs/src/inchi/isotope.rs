//! InChI 同位体層 `/i` (I37、I132 で交換性 H と同位体込みの立体に対応)。
//!
//! 重原子の同位体と、炭素などに固定された D/T は `/i` に番号付きで並ぶ。
//! ヘテロ原子上の交換性の D/T は位置を持たず、個数だけが構造全体で 1 個の
//! `/h` (`/i.../hD2`) に出る。番号と立体は同位体を区別して選び直し
//! ([`super::stereo::stereo_layers`])、主層と違うときだけ `/i` の後ろに出る。

use crate::graph::MoleculeGraph;

/// 同位体の種類 1 つぶん: (質量差、T の数、D の数)。
/// 並び順は実 InChI の `make_iso_sort_key` と同じ。
type Label = (Option<i32>, usize, usize);

/// 分子中の同位体。
pub(crate) struct Isotopes {
    /// 原子 idx → 種類の番号 (0 = 同位体なし)。番号は `make_iso_sort_key` の昇順
    /// で、立体パリティの値 (1〜4) と重ならないよう 5 から始まる。
    pub kind: Vec<u8>,
    labels: Vec<Label>,
    /// 交換性の (T, D) の数
    exchangeable: (usize, usize),
}

const FIRST_KIND: u8 = 5;

impl Isotopes {
    /// `original` は電荷正規化の前のグラフ。正規化で外れるプロトンが D でも、
    /// 個数は `/h` に残る。原子の添字は `g` と共通。同位体が無ければ `None`。
    pub fn new(original: &MoleculeGraph, g: &MoleculeGraph, tgroup: &[bool]) -> Option<Self> {
        let mut exchangeable = (0, 0);
        let mut per_atom: Vec<Option<Label>> = vec![None; g.atoms.len()];
        for (i, slot) in per_atom.iter_mut().enumerate() {
            if g.atoms[i].symbol == "H" {
                continue;
            }
            let count = |mass: u16| {
                original.adjacency[i]
                    .iter()
                    .filter(|&&x| Self::hydrogen(original, x) == Some(mass))
                    .count()
            };
            let (mut t, mut d) = (count(3), count(2));
            if t + d > 0 && has_exchangeable_h(g, i, tgroup) {
                exchangeable.0 += t;
                exchangeable.1 += d;
                (t, d) = (0, 0);
            }
            let delta = isotope_of(original, i)
                .zip(standard_mass(&g.atoms[i].symbol))
                .map(|(iso, std)| iso as i32 - std as i32);
            if delta.is_some() || t + d > 0 {
                *slot = Some((delta, t, d));
            }
        }
        let mut labels: Vec<Label> = per_atom.iter().copied().flatten().collect();
        labels.sort_unstable();
        labels.dedup();
        if labels.is_empty() && exchangeable == (0, 0) {
            return None;
        }
        let kind = per_atom
            .iter()
            .map(|l| {
                l.map_or(0, |l| {
                    let k = labels.binary_search(&l).expect("label exists");
                    FIRST_KIND.saturating_add(k as u8)
                })
            })
            .collect();
        Some(Isotopes {
            kind,
            labels,
            exchangeable,
        })
    }

    /// 同位体を指定した水素 (D/T) の質量数。普通の H や重原子は `None`。
    pub fn hydrogen(g: &MoleculeGraph, x: usize) -> Option<u16> {
        if g.atoms[x].symbol != "H" {
            return None;
        }
        isotope_of(g, x).filter(|&m| m > 1)
    }

    /// 1 成分ぶんの `/i` 本体。例: `4+1,5T2,12D2`
    pub fn render(&self, atoms: &[(usize, u8)]) -> String {
        atoms
            .iter()
            .map(|&(c, kind)| {
                let (delta, t, d) = self.labels[(kind - FIRST_KIND) as usize];
                let delta = delta.map_or(String::new(), |x| format!("{x:+}"));
                format!("{c}{delta}{}", hydrogens(t, d))
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    /// 交換性 D/T の `/h` 本体。無ければ空文字列
    pub fn exchangeable_h(&self) -> String {
        hydrogens(self.exchangeable.0, self.exchangeable.1)
    }
}

fn hydrogens(t: usize, d: usize) -> String {
    [('T', t), ('D', d)]
        .iter()
        .map(|&(sym, n)| match n {
            0 => String::new(),
            1 => sym.to_string(),
            _ => format!("{sym}{n}"),
        })
        .collect()
}

/// 原子 `i` に付いた H が交換性か (`ichitaut.c` の `MakeIsotopicHGroup`)。
///
/// 可動 H 群の端点と、N・カルコゲン・ハロゲン上の H。ただし O-H は、隣が O か
/// 多重結合を持つ原子のときだけ (アルコールやシラノールの D は固定)。
fn has_exchangeable_h(g: &MoleculeGraph, i: usize, tgroup: &[bool]) -> bool {
    if tgroup[i] {
        return true;
    }
    match g.atoms[i].symbol.as_str() {
        "N" | "S" | "Se" | "Te" | "F" | "Cl" | "Br" | "I" => true,
        "O" => g.adjacency[i]
            .iter()
            .filter(|&&x| g.atoms[x].symbol != "H")
            .all(|&x| {
                g.atoms[x].symbol == "O"
                    || g.bonds.iter().enumerate().any(|(bi, b)| {
                        (b.begin_idx == x || b.end_idx == x) && g.kekule_bond_orders[bi] >= 2.0
                    })
            }),
        _ => false,
    }
}

/// 同位体情報は `AtomInfo` に無く SMILES パース結果にしか無いので逆引きする。
/// `[2H]`/`[3H]` は `build_molecule_graph` の H マージ対象外で原子として残る。
fn isotope_of(g: &MoleculeGraph, atom: usize) -> Option<u16> {
    let parsed = g.parser_to_graph.iter().position(|&x| x == Some(atom))?;
    g.parsed.atoms.get(parsed)?.isotope
}

/// InChI が同位体差の基準に使う質量数 (最も存在比の高い同位体)。
fn standard_mass(sym: &str) -> Option<u16> {
    Some(match sym {
        "H" => 1,
        "B" => 11,
        "C" => 12,
        "N" => 14,
        "O" => 16,
        "F" => 19,
        "Si" => 28,
        "P" => 31,
        "S" => 32,
        "Cl" => 35,
        "As" => 75,
        "Se" => 80,
        "Br" => 79,
        "I" => 127,
        _ => return None,
    })
}
