//! 金属結合の切断 (標準 InChI の disconnected-metal 表現、I20)。
//!
//! 標準 InChI は有機金属化合物を「金属を切り離した形」で表現する
//! (再結合形 `/r` 層は非標準オプション `RecMet` 専用なので標準には現れない)。
//! 例: `C[Hg]C` → `InChI=1S/2CH3.Hg`、`[BiH3]` → `InChI=1S/Bi.3H`。
//!
//! 切断時の電荷配分は結合相手の電気陰性度で決まる ([`super::preclean`]):
//! - 金属-C / 金属-H → **等方開裂**。双方中性のまま (メチルラジカル等)。
//!   `C[Hg]C` に `/q` が付かないのはこのため。
//! - 金属-ヘテロ原子 (ハロゲン・O・N・S 等) → **異方開裂**。配位子が
//!   陰イオン、金属が同数の陽イオンになる。`C[Hg]Cl` が
//!   `/q;;+1/p-1` (Cl⁻ は後段の [`super::normalize`] で HCl + `/p-1` に
//!   中性化され、Hg⁺ が `/q` に残る) となるのはこのため。
//!
//! 金属-H の切断で生じた H は、どの重原子にも結合しない**独立した H 成分**に
//! なる (`[BiH3]` の式 `Bi.3H`)。この孤立 H 成分は c/h 層には何も寄与しない。

use std::cmp::Reverse;

use crate::graph::MoleculeGraph;

/// 金属原子に接続する全ての結合を切断したグラフを返す。電荷は動かさない
/// ([`super::preclean::disconnect_metals`] が決める)。
pub(crate) fn disconnect_metals(g: &MoleculeGraph) -> MoleculeGraph {
    let mut out = g.clone();
    let is_m = |i: usize| super::preclean::is_metal(g.atoms[i].atomic_num);
    if !g.bonds.iter().any(|b| is_m(b.begin_idx) || is_m(b.end_idx)) {
        return out;
    }
    let keep: Vec<bool> =
        g.bonds.iter().map(|b| !is_m(b.begin_idx) && !is_m(b.end_idx)).collect();
    let mut k = keep.iter();
    out.bonds.retain(|_| *k.next().expect("one flag per bond"));
    let mut k = keep.iter();
    out.kekule_bond_orders.retain(|_| *k.next().expect("one flag per bond"));
    out.adjacency = vec![Vec::new(); g.atoms.len()];
    out.bond_orders.clear();
    for b in &out.bonds {
        let (i, j) = (b.begin_idx, b.end_idx);
        out.adjacency[i].push(j);
        out.adjacency[j].push(i);
        out.bond_orders.insert((i.min(j), i.max(j)), b.bond_order);
    }
    out
}

/// H だけの連結成分。
struct HydrogenComponent {
    size: usize,
    charge: i32,
    /// 最も重い H の質量数と、残りの T, D, `[1H]` の個数。同位体の指定が無ければ `None`
    isotope: Option<(u16, usize, usize, usize)>,
}

/// 重原子を一切含まない H だけの連結成分のサイズ一覧 (H 原子数)。
///
/// 金属水素化物の切断で生じた H は互いに結合していないのでサイズ 1 の成分が
/// 並ぶ (`[BiH3]` → `[1,1,1]` → 式 `3H`)。一方、水素分子 `[H][H]` は 2 個の H
/// が結合したサイズ 2 の成分 1 つで、実 InChI はこれを「骨格原子 1 個 +
/// その結合水素 1 個」として `InChI=1S/H2/h1H` と表現する。
/// H だけの各連結成分を (サイズ, 正味電荷) で走査する共通ヘルパ。
/// サイズ 1 かつ電荷が正の成分 (`[H+]` のように、他に結合先の重原子が
/// 一切ない裸のプロトン) は実 InChI では物質として数えない —
/// `[H+]` 単独が `InChI=1S/p+1` (式なし) になり、`[H+].[H-]` でも
/// H- 側だけが `H` の式として残り余った `[H+]` は `/p+1` に回るのが
/// その根拠 (I64)。これらは呼び出し側で `/p` に繰り込む。
fn hydrogen_components(g: &MoleculeGraph) -> Vec<HydrogenComponent> {
    let n = g.atoms.len();
    let is_lone_h = |i: usize| {
        g.atoms[i].symbol == "H" && !g.adjacency[i].iter().any(|&nb| g.atoms[nb].symbol != "H")
    };
    let mut seen = vec![false; n];
    let mut out = Vec::new();
    for start in 0..n {
        if !is_lone_h(start) || seen[start] {
            continue;
        }
        let mut size = 0usize;
        let mut charge = 0i32;
        let mut masses = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(v) = stack.pop() {
            size += 1;
            charge += g.atoms[v].formal_charge as i32;
            masses.extend(super::isotope::isotope_of(g, v));
            for &nb in &g.adjacency[v] {
                if is_lone_h(nb) && !seen[nb] {
                    seen[nb] = true;
                    stack.push(nb);
                }
            }
        }
        // 骨格原子は最も重い H。残りの H の同位体は T, D, H の数で書く
        masses.sort_unstable();
        let isotope = masses.pop().map(|m| {
            let count = |k: u16| masses.iter().filter(|&&x| x == k).count();
            (m, count(3), count(2), count(1))
        });
        out.push(HydrogenComponent { size, charge, isotope });
    }
    // 重原子の成分と同じ規則 (`CompINChI2`): 大きい成分、同位体を持つもの、電荷の無いものが先
    out.sort_by_key(|c| (Reverse(c.size), Reverse(c.isotope), c.charge != 0, c.charge));
    out
}

fn is_bare_proton(c: &HydrogenComponent) -> bool {
    c.size == 1 && c.charge > 0
}

pub(crate) fn hydrogen_component_sizes(g: &MoleculeGraph) -> Vec<usize> {
    hydrogen_components(g)
        .into_iter()
        .filter(|c| !is_bare_proton(c))
        .map(|c| c.size)
        .collect()
}

/// [`hydrogen_component_sizes`] と同じ走査順で、H だけの各連結成分の
/// 正味電荷を返す。ほとんどの場合 0 (金属水素化物切断由来・水素分子) だが、
/// `[H-]` のように入力 SMILES が孤立 H 自体に電荷を持たせるケースがある
/// (`[H-].C(=O)O[O-].[K+]` 等) — その場合だけ /q 層にこの成分の電荷を出す
/// 必要がある。
pub(crate) fn hydrogen_component_charges(g: &MoleculeGraph) -> Vec<i32> {
    hydrogen_components(g)
        .into_iter()
        .filter(|c| !is_bare_proton(c))
        .map(|c| c.charge)
        .collect()
}

/// [`hydrogen_component_sizes`] と同じ順の同位体層。`[2H][2H]` は `1+1D`、`[2HH]` は `1+1`。
pub(crate) fn hydrogen_component_isotopes(g: &MoleculeGraph) -> Vec<String> {
    hydrogen_components(g)
        .into_iter()
        .filter(|c| !is_bare_proton(c))
        .map(|c| {
            c.isotope.map_or(String::new(), |(m, t, d, h)| {
                format!("1+{}{}", m - 1, super::isotope::hydrogens(&[('T', t), ('D', d), ('H', h)]))
            })
        })
        .collect()
}

/// 裸のプロトンのうち T と D の個数 (`/i/h` に出る)。
pub(crate) fn bare_proton_isotopes(g: &MoleculeGraph) -> (usize, usize) {
    let count = |m: u16| {
        hydrogen_components(g)
            .iter()
            .filter(|c| is_bare_proton(c) && c.isotope.is_some_and(|i| i.0 == m))
            .count()
    };
    (count(3), count(2))
}

/// 裸のプロトン (他に結合先の重原子を持たない `[H+]`) の電荷合計。
/// `/p` 層に繰り込む (I64)。
pub(crate) fn bare_proton_charge(g: &MoleculeGraph) -> i32 {
    hydrogen_components(g)
        .into_iter()
        .filter(is_bare_proton)
        .map(|c| c.charge)
        .sum()
}

/// H だけの成分の式 (サイズ 1 なら `H`、2 なら `H2`)。
pub(crate) fn hydrogen_component_formula(size: usize) -> String {
    if size > 1 {
        format!("H{size}")
    } else {
        "H".to_string()
    }
}

/// H だけの成分の h 層 (骨格原子 1 個に残り (size-1) 個がぶら下がる)。
/// サイズ 1 (孤立 H 原子) は h 層に何も出さない。
pub(crate) fn hydrogen_component_h_layer(size: usize) -> String {
    match size {
        0 | 1 => String::new(),
        2 => "1H".to_string(),
        k => format!("1H{}", k - 1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::inchi::inchi_of;
    use crate::graph::build_molecule_graph;

    #[test]
    fn metal_ligand_charges() {
        // 等方開裂: 電荷なし。多重結合のカルコゲンも中性 (I71)
        assert_eq!(inchi_of("C[Hg]C").unwrap(), "InChI=1S/2CH3.Hg/h2*1H3;");
        assert_eq!(inchi_of("S=[Mo]").unwrap(), "InChI=1S/Mo.S");
        // 異方開裂: 配位子が陰イオン、金属が陽イオン
        assert_eq!(inchi_of("C[Hg]Cl").unwrap(), "InChI=1S/CH3.ClH.Hg/h1H3;1H;/q;;+1/p-1");
        assert!(inchi_of("CO[Mo]").unwrap().ends_with("/q-1;+1"));
    }

    #[test]
    fn metal_hydride_yields_lone_hydrogens() {
        let g = build_molecule_graph("[BiH3]").unwrap();
        let d = disconnect_metals(&g);
        assert_eq!(hydrogen_component_sizes(&d), vec![1, 1, 1]);
        assert!(d.atoms.iter().all(|a| a.formal_charge == 0));
    }

    #[test]
    fn non_metals_are_left_connected() {
        for smi in ["Br[SiH2]C", "CC[AsH2]", "CB(O)O"] {
            let g = build_molecule_graph(smi).unwrap();
            let d = disconnect_metals(&g);
            assert_eq!(d.bonds.len(), g.bonds.len(), "{smi}");
        }
    }
}
