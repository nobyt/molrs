//! InChI 立体層 `/b`・`/t`・`/m`・`/s` の生成 (I6/I7)。
//!
//! molrs のグラフは E/Z (CIP 基準) と R/S (CIP) を持つが、InChI の立体記述は
//! **正準番号** 基準のパリティで表す。ここでは正準番号 (number.rs) と CIP
//! ランク (stereo.rs) を使って InChI パリティに変換する。
//!
//! v1 の対象: 非環・単純な四面体中心と二重結合。累積二重結合・sp3 以外の
//! 立体・立体中心の相互依存 (擬似不斉) は未対応。

use crate::graph::MoleculeGraph;
use crate::stereo::cip_ranks;

use super::automorph::{Descriptor, Element, Site, StereoGraph, EVEN, ODD, UNDEF};
use super::layers::Component;

/// 原子 → 正準番号 (1..=n) を単一成分の Component から引く。
fn canon_of(comp: &Component, orig: usize) -> usize {
    comp.num[orig]
}

/// 二重結合の一端 `end` (相手 `other`) の非水素・非相手隣接一覧。
fn ez_neighbors(g: &MoleculeGraph, end: usize, other: usize) -> Vec<usize> {
    g.adjacency[end]
        .iter()
        .copied()
        .filter(|&nb| nb != other && g.atoms[nb].symbol != "H")
        .collect()
}

/// 定義済み二重結合立体 (`/b` の `?` を含まない部分) を `(hi, lo, parity)` で返す。
/// `double_bond_layer` と [`is_achiral`] (鏡像自己同型探索で E/Z 保存を検証する
/// ために使う) の両方から呼ぶ共通ロジック。
fn defined_double_bonds(g: &MoleculeGraph, comp: &Component) -> Vec<(usize, usize, char)> {
    let ranks = cip_ranks(g);
    let tgroup = super::number::tautomer_group_members(g);
    let nitro_hubs = super::number::nitro_relay_hub_atoms(g);
    let mut entries: Vec<(usize, usize, char)> = Vec::new();

    for b in &g.bonds {
        let Some(ez) = b.stereo else { continue };
        let (a, c) = (b.begin_idx, b.end_idx);
        // 成分内かつ番号付け済み
        if comp.num.get(a).copied().unwrap_or(0) == 0 || comp.num.get(c).copied().unwrap_or(0) == 0
        {
            continue;
        }
        // 可動 H 群のメンバーを端点に持つ二重結合 (アミジン/グアニジンの C=N
        // 等) は、二重結合の位置自体が互変異性で動くので E/Z を持たない
        // (I32)。従来この除外は未定義 (`?`) 側にしか掛かっておらず、SMILES で
        // `/N=C(\c1ccccc1)/N` のように**構成が明示されていても** `/b` に出して
        // しまっていた。実 InChI はこの結合を `/b` に載せない。
        if tgroup[a] || tgroup[c] || nitro_hubs.contains(&a) || nitro_hubs.contains(&c) {
            continue;
        }
        let na = ez_neighbors(g, a, c);
        let nc = ez_neighbors(g, c, a);
        if na.is_empty() || nc.is_empty() {
            continue;
        }
        // CIP 最高隣接 (molrs の E/Z の基準)
        let cip_hi = |ns: &[usize]| *ns.iter().max_by_key(|&&x| ranks[x]).unwrap();
        // 正準番号最高隣接 (InChI の基準)
        let canon_hi = |ns: &[usize]| *ns.iter().max_by_key(|&&x| canon_of(comp, x)).unwrap();
        let flip_a = cip_hi(&na) != canon_hi(&na);
        let flip_c = cip_hi(&nc) != canon_hi(&nc);
        let opposite_cip = ez == 'E'; // E = CIP 最高が反対側
        let opposite_canon = opposite_cip ^ flip_a ^ flip_c;
        let parity = if opposite_canon { '+' } else { '-' };

        let (ca, cc) = (canon_of(comp, a), canon_of(comp, c));
        let (hi, lo) = (ca.max(cc), ca.min(cc));
        entries.push((hi, lo, parity));
    }
    entries
}

/// 定義済みと、定義済みが 1 つでもあるときは未定義 (`?`) 候補の二重結合。
/// 候補が本当に立体源性かは [`StereoGraph::prune_nonstereo`] が決める。
fn double_bond_entries(g: &MoleculeGraph, comp: &Component) -> Vec<(usize, usize, char)> {
    let tgroup = super::number::tautomer_group_members(g);
    let nitro_hubs = super::number::nitro_relay_hub_atoms(g);
    let mut entries = defined_double_bonds(g, comp);

    // 未定義の立体源性二重結合 (`?`): 定義済みの立体二重結合が 1 つでも
    // ある場合のみ、立体源性だが SMILES で構成が指定されていない二重結合
    // (代表例: イミン/ヒドラゾンの C=N) を `hi-lo?` として併記する
    // (実 InChI/RDKit の挙動。未定義のみの分子では /b 層自体が省略される)。
    if !entries.is_empty() {
        let listed: std::collections::HashSet<(usize, usize)> =
            entries.iter().map(|&(hi, lo, _)| (hi, lo)).collect();
        for (bi, b) in g.bonds.iter().enumerate() {
            if b.stereo.is_some() || g.kekule_bond_orders[bi] != 2.0 {
                continue;
            }
            let (a, c) = (b.begin_idx, b.end_idx);
            if g.atoms[a].is_aromatic || g.atoms[c].is_aromatic {
                continue;
            }
            if tgroup[a] || tgroup[c] || nitro_hubs.contains(&a) || nitro_hubs.contains(&c) {
                continue;
            }
            // 小環内二重結合は対象外 (8 員未満は幾何学的に E/Z を持てない)。
            // 8 員以上の大環 (マクロ環) は実 InChI も E/Z を認識するため除外
            // しない。
            let smallest_ring_size = g
                .ring_atom_sets
                .iter()
                .filter(|ring| ring.contains(&a) && ring.contains(&c))
                .map(|ring| ring.len())
                .min();
            if smallest_ring_size.is_some_and(|n| n < 8) {
                continue;
            }
            if comp.num.get(a).copied().unwrap_or(0) == 0
                || comp.num.get(c).copied().unwrap_or(0) == 0
            {
                continue;
            }
            // 累積二重結合 (アレン等) の中心は対象外
            let has_other_multiple = |end: usize| {
                g.bonds.iter().enumerate().any(|(bj, bb)| {
                    bj != bi
                        && (bb.begin_idx == end || bb.end_idx == end)
                        && g.kekule_bond_orders[bj] >= 2.0
                })
            };
            if has_other_multiple(a) || has_other_multiple(c) {
                continue;
            }
            // 両端がそれぞれ立体源性 (2 つの置換基 — H・孤立電子対を含む —
            // が互いに異なる) であること。
            let end_stereogenic = |end: usize, other: usize| -> bool {
                let sym = g.atoms[end].symbol.as_str();
                let heavy = ez_neighbors(g, end, other);
                let n_h = g.adjacency[end]
                    .iter()
                    .filter(|&&x| g.atoms[x].symbol == "H")
                    .count();
                match (sym, heavy.len()) {
                    // C: 置換基 2 個が等価かは自己同型で判定する (I129)。
                    // =CH2 (H 2 個) は非立体源性。
                    ("C", 2) => true,
                    ("C", 1) => n_h == 1,
                    // N: 孤立電子対が 2 つ目の置換基となるため、置換基
                    // (重原子または H) が 1 個なら常に立体源性。
                    ("N", 1) => n_h == 0,
                    ("N", 0) => n_h == 1,
                    _ => false,
                }
            };
            if !end_stereogenic(a, c) || !end_stereogenic(c, a) {
                continue;
            }
            let (ca, cc) = (canon_of(comp, a), canon_of(comp, c));
            let (hi, lo) = (ca.max(cc), ca.min(cc));
            if !listed.contains(&(hi, lo)) {
                entries.push((hi, lo, '?'));
            }
        }
    }

    entries
}

/// 置換のパリティ (偶=0/奇=1)。src, dst は同一要素の並び。
pub(crate) fn perm_parity(src: &[usize], dst: &[usize]) -> usize {
    let mut work = src.to_vec();
    let mut sw = 0usize;
    for i in 0..dst.len() {
        if work[i] != dst[i] {
            let j = (i + 1..work.len()).find(|&j| work[j] == dst[i]).unwrap();
            work.swap(i, j);
            sw += 1;
        }
    }
    sw % 2
}

/// 四面体中心 1 個の生パリティ ('+'/'-')。四面体中心でなければ None。
/// raw = '-' iff (rs_bit XOR perm(CIP昇順→正準昇順)) == 1。
/// H は正準番号最大・CIP 最下位の仮想隣接として 4 番目に加える。
fn tetra_raw_parity(
    g: &MoleculeGraph,
    comp: &Component,
    ranks: &[usize],
    center: usize,
) -> Option<char> {
    let rs = g.atoms[center].chiral_tag?;
    let heavy: Vec<usize> = g.adjacency[center]
        .iter()
        .copied()
        .filter(|&nb| g.atoms[nb].symbol != "H")
        .collect();
    let n_h = g.adjacency[center]
        .iter()
        .filter(|&&nb| g.atoms[nb].symbol == "H")
        .count();
    // 4 heavy、3 heavy + 1 H、または 3 heavy + 孤立電子対 (スルホキシド等)。
    let mut items: Vec<(i64, i64, usize)> = heavy
        .iter()
        .map(|&nb| (canon_of(comp, nb) as i64, ranks[nb] as i64, nb))
        .collect();
    if heavy.len() == 3 {
        // 仮想の 4 番目: 暗黙 H、または孤立電子対 (I34)。どちらも CIP 最下位・
        // 正準番号最大として扱う。スルホキシド `[S@](=O)` のような孤立電子対
        // 中心は R/S 側 (`assign_atom_chiral_codes` の `legal`) が既にタグを
        // 付けているので、ここで受け入れれば `/t` に載る。
        items.push((i64::MAX, -1, usize::MAX));
    } else if heavy.len() != 4 {
        return None;
    }
    // CIP 昇順・正準昇順の原子 id 列
    let mut cip_asc = items.clone();
    cip_asc.sort_by_key(|&(_, r, id)| (r, id as i64));
    let mut canon_asc = items.clone();
    canon_asc.sort_by_key(|&(c, _, id)| (c, id as i64));
    let src: Vec<usize> = cip_asc.iter().map(|&(_, _, id)| id).collect();
    let dst: Vec<usize> = canon_asc.iter().map(|&(_, _, id)| id).collect();
    let pp = perm_parity(&src, &dst);
    let rs_bit = if rs == 'R' { 1 } else { 0 };
    // R/S 側 (`crate::stereo::assign_atom_chiral_codes`) は **隣接 3 個 + 暗黙 H**
    // のときだけ `n_swaps += 1` の補正を入れる。こちらの仮想 4 番目 (CIP 最下位 =
    // 並びの先頭、正準番号最大 = 並びの末尾) を 4 要素の置換に含めると、その
    // 補正とちょうど打ち消し合う。よって R/S 側が補正を入れなかった場合
    // — 重原子 4 個 (第四級) と、3 重原子 + 孤立電子対 (スルホキシド) —
    // だけ、打ち消す相手がないぶん符号が 1 つずれるので反転する (I30/I34)。
    //
    // 最小再現: `C[C@](N)(O)CC` は実 InChI が `/t4-/m0/s1`、補正なしだと
    // `/m1` になる。`C[C@H](N)C(=O)O` (3 重原子 + H) は補正なしで正しい。
    let needs_flip = usize::from(!(heavy.len() == 3 && n_h == 1));
    Some(if (rs_bit ^ pp ^ needs_flip) == 1 {
        '-'
    } else {
        '+'
    })
}

/// SMILES で配置が指定されていない四面体中心の**候補**か (I30)。
///
/// 元素・接続数だけを見る。実 InChI は立体源性のものを `/t` に `12?` と
/// 列挙するが、置換基が区別できるかは [`StereoGraph::prune_nonstereo`] が
/// 自己同型で判定する (I129)。
fn is_undefined_tetra(
    g: &MoleculeGraph,
    center: usize,
) -> bool {
    let a = &g.atoms[center];
    if a.chiral_tag.is_some() || a.is_aromatic {
        return false;
    }
    let heavy: Vec<usize> = g.adjacency[center]
        .iter()
        .copied()
        .filter(|&nb| g.atoms[nb].symbol != "H")
        .collect();
    let n_h = g.adjacency[center].len() - heavy.len();
    // 四面体になりうる中心元素。炭素以外は実 InChI が扱う範囲に絞る。
    // 孤立電子対を 4 番目の置換基に数える中心 (スルホキシド `S(=O)` や
    // ホスフィンオキシド) は重原子 3 個・H 0 個で立体源性になる (I34、
    // `crate::stereo::assign_atom_chiral_codes` の `legal` と同じ範囲)。
    let lone_pair_center = heavy.len() == 3 && n_h == 0;
    let ok_elem = match a.symbol.as_str() {
        "C" | "Si" | "Ge" | "Sn" => !lone_pair_center,
        // P(V)/As(V) (ホスホン酸エステル・ホスホルアミド酸型: 重原子 4 個、
        // うち 1 個が実二重結合 =O でも四面体幾何のまま、カルボニル炭素の
        // ような平面 sp2 にはならない) も四面体源性になりうる (I43)。
        // ただし置換基のどれかが電荷を持つ (ホスホン酸/ホスファートの
        // 脱プロトン化アニオン `P(=O)(O)[O-]` 等) 場合は除外する — この
        // =O と -O⁻ は共鳴で等価 (カルボン酸の 2 個の O が常に等価なのと
        // 同じ) だが、`colors` 側の初期キーが `formal_charge` を含むため
        // 区別されてしまい、実際には立体源性でない中心を誤って `?` に
        // してしまう (共鳴等価性まで考慮した色付けは別途必要、未実装)。
        "P" | "As" => {
            lone_pair_center
                || (heavy.len() == 4
                    && n_h == 0
                    && heavy.iter().all(|&nb| g.atoms[nb].formal_charge == 0))
        }
        // S/Se は原子価 4 (スルホキシド) か、原子価 3 のカチオン
        "S" | "Se" => {
            if lone_pair_center {
                let val: f64 = g
                    .bonds
                    .iter()
                    .enumerate()
                    .filter(|(_, b)| b.begin_idx == center || b.end_idx == center)
                    .map(|(bi, _)| g.kekule_bond_orders[bi])
                    .sum();
                val == 4.0 || (val == 3.0 && a.formal_charge == 1)
            } else {
                a.formal_charge > 0
            }
        }
        "N" => {
            if a.formal_charge > 0 {
                !lone_pair_center
            } else {
                // 中性 N でも 3 員環 (アジリジン型) なら反転が立体的に
                // 阻害され立体源性になる (`inchi-1` で実測: N-アルキル
                // アジリジンは `?` が付くが、鎖状第三級アミンや 4 員環
                // 以上 (アゼチジン等) の N は付かない)。孤立電子対中心
                // (重原子 3・H 0) かつ、重原子隣接のうち 2 個が互いに
                // 直接結合していること (= その 2 個と N で 3 員環) を
                // 要求する。
                lone_pair_center
                    && heavy.iter().enumerate().any(|(i, &nb1)| {
                        heavy[i + 1..]
                            .iter()
                            .any(|&nb2| g.adjacency[nb1].contains(&nb2))
                    })
            }
        }
        _ => false,
    };
    if !ok_elem {
        return false;
    }
    // 4 heavy / 3 heavy + 1 H / 3 heavy + 孤立電子対 のいずれか
    // (二重結合を持つ通常の中心は接続数が 4 未満で弾かれる)
    if !(heavy.len() == 4 && n_h == 0 || heavy.len() == 3 && n_h <= 1) {
        return false;
    }
    true
}

/// 1 成分ぶんの立体層。`/m` は `None` なら鏡像と一致 (メソ体) か中心なし。
pub(crate) struct StereoLayers {
    /// 出力する (小さい方の) 記述子
    pub descriptor: Descriptor,
    pub m: Option<char>,
}

impl StereoLayers {
    /// `/b` 層の本体
    pub fn b(&self) -> String {
        self.render(|site| match site {
            Site::Bond(hi, lo) => Some(format!("{hi}-{lo}")),
            Site::Center(_) => None,
        })
    }

    /// `/t` 層の本体
    pub fn t(&self) -> String {
        self.render(|site| match site {
            Site::Center(c) => Some(c.to_string()),
            Site::Bond(..) => None,
        })
    }

    fn render(&self, label: impl Fn(Site) -> Option<String>) -> String {
        self.descriptor
            .iter()
            .filter_map(|&(site, p)| {
                let sign = match p {
                    ODD => '-',
                    EVEN => '+',
                    _ => '?',
                };
                label(site).map(|l| format!("{l}{sign}"))
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    /// 成分の並べ替えで接続表・H まで一致したときの比較
    /// (`ichimake.c` の `CompareInchiStereo`、大きい方が先)。
    pub fn cmp_for_order(&self, other: &Self) -> std::cmp::Ordering {
        let split = |d: &Descriptor| -> (Descriptor, Descriptor) {
            d.iter().partition(|(s, _)| matches!(s, Site::Bond(..)))
        };
        let (ab, at) = split(&self.descriptor);
        let (bb, bt) = split(&other.descriptor);
        // 片方だけ立体を持つなら、持つ方が先
        self.descriptor
            .is_empty()
            .cmp(&other.descriptor.is_empty())
            .then_with(|| bb.cmp(&ab))
            .then_with(|| bt.cmp(&at))
            .then_with(|| (other.m == Some('1')).cmp(&(self.m == Some('1'))))
    }
}

/// `/b`・`/t`・`/m` を求める (I129)。
///
/// 実 InChI と同じく、構造と鏡像のそれぞれについて、接続表を変えない番号の
/// 付け替えの中で最小の記述子を求め、小さい方を出力する。鏡像側が小さければ
/// `/m1`、元の構造側なら `/m0`、一致すれば (メソ体) `/m`・`/s` は出ない。
pub(crate) fn stereo_layers(g: &MoleculeGraph, comp: &Component, tgroup: &[bool]) -> StereoLayers {
    let code = |p: char| match p {
        '-' => ODD,
        '+' => EVEN,
        _ => UNDEF,
    };
    let mut elements: Vec<Element> = double_bond_entries(g, comp)
        .into_iter()
        .map(|(hi, lo, p)| Element {
            site: Site::Bond(hi, lo),
            parity: code(p),
        })
        .collect();
    // 未定義の中心は、定義済みの中心が 1 つでもある場合のみ併記する (I30)。
    // `CC(CN)O` の実 InChI に `/t3?` は付かない。`/b` 側も同じ規則。
    let ranks = cip_ranks(g);
    let mut centers = Vec::new();
    let mut any_defined = false;
    for &orig in &comp.inv {
        let parity = match tetra_raw_parity(g, comp, &ranks, orig) {
            Some(p) => {
                any_defined = true;
                code(p)
            }
            None if is_undefined_tetra(g, orig) => UNDEF,
            None => continue,
        };
        centers.push(Element {
            site: Site::Center(canon_of(comp, orig)),
            parity,
        });
    }
    if any_defined {
        elements.extend(centers);
    }
    if elements.is_empty() {
        return StereoLayers {
            descriptor: Vec::new(),
            m: None,
        };
    }
    let graph = StereoGraph::new(g, comp, tgroup);
    graph.prune_nonstereo(&mut elements);
    let (abs, inv) = graph.minimal(&elements);
    let (descriptor, m) = match inv.cmp(&abs) {
        std::cmp::Ordering::Less => (inv, Some('1')),
        std::cmp::Ordering::Greater => (abs, Some('0')),
        std::cmp::Ordering::Equal => (abs, None),
    };
    StereoLayers { descriptor, m }
}

#[cfg(test)]
mod tests {
    use super::super::layers::build_components;
    use super::*;
    use crate::graph::build_molecule_graph;

    fn layers_of(smiles: &str) -> StereoLayers {
        let g = build_molecule_graph(smiles).unwrap();
        let comps = build_components(&g);
        let tgroup = super::super::number::tautomer_group_members(&g);
        stereo_layers(&g, &comps[0], &tgroup)
    }

    fn b_layer(smiles: &str) -> String {
        layers_of(smiles).b()
    }

    fn tms(smiles: &str) -> String {
        let l = layers_of(smiles);
        let mut out = String::new();
        if !l.t().is_empty() {
            out.push_str(&format!("t{}", l.t()));
        }
        if let Some(m) = l.m {
            out.push_str(&format!("/m{m}/s1"));
        }
        out
    }

    /// 期待値はすべて公式 `inchi-1` の出力 (I129)。
    #[test]
    fn undefined_center_depends_on_the_other_centers() {
        // 4-メチルシクロヘキシルの C1/C4 は互いがあるから立体源性
        assert_eq!(tms("C[C@H](N)C(=O)OC1CCC(C)CC1"), "t7?,8-,9?/m0/s1");
        assert_eq!(tms("C[C@H](N)C(=O)OC1CCCCC1"), "t7-/m0/s1");
        // 中央の炭素: 両隣が未定義なら ?、同じ配置なら非立体、逆なら ?
        assert_eq!(tms("C[C@H](N)C(=O)OC(C(C)O)C(C)O"), "t4-,5?,6?,7?/m0/s1");
        assert_eq!(
            tms("C[C@H](N)C(=O)OC([C@@H](C)O)[C@@H](C)O"),
            "t4-,5+,6+/m0/s1"
        );
        assert_eq!(
            tms("C[C@H](N)C(=O)OC([C@@H](C)O)[C@H](C)O"),
            "t4-,5-,6+,7?/m0/s1"
        );
    }

    #[test]
    fn equivalent_numberings_pick_the_smallest_descriptor() {
        // 対称な番号付けの選択が構造と鏡像で異なる例 (PubChem)
        assert_eq!(
            tms("C[C@@H]1CN(C[C@@H](S1)C)C(=O)N[C@H](C)C2=CSC(=N2)C3CC3"),
            "t9-,10+,11-/m1/s1"
        );
        assert_eq!(
            tms("C1C[C@@H]2CN(C[C@H](C1)C2O)C(=O)[C@@H]3C[C@@H]3C4=CC=C(C=C4)F"),
            "t12-,13+,15-,16-,17?/m1/s1"
        );
    }

    #[test]
    fn tetrahedral() {
        assert_eq!(tms("C[C@H](N)C(=O)O"), "t2-/m0/s1");
        assert_eq!(tms("C[C@@H](N)C(=O)O"), "t2-/m1/s1");
        assert_eq!(tms("C[C@H](O)CC"), "t4-/m0/s1");
        assert_eq!(tms("C[C@@H](O)CC"), "t4-/m1/s1");
        assert_eq!(tms("F[C@H](Cl)Br"), "t1-/m0/s1");
        assert_eq!(tms("F[C@@H](Cl)Br"), "t1-/m1/s1");
        assert_eq!(tms("C[C@H](O)[C@@H](O)C"), "t3-,4-/m0/s1");
    }

    /// メソ体 (鏡像が自分自身と一致) は `/t` だけで `/m`・`/s` を出さない。
    /// 対称に等価な 2 中心が逆パリティを持ち、両者を入れ替える自己同型が
    /// 全パリティ反転を実現する場合。
    #[test]
    fn meso_compounds_omit_m_and_s() {
        // メソ酒石酸
        assert_eq!(tms("OC(=O)[C@@H](O)[C@@H](O)C(=O)O"), "t1-,2+");
        // cis-シクロヘキサン-1,2-ジオール
        assert_eq!(tms("O[C@@H]1CCCC[C@@H]1O"), "t5-,6+");
        assert_eq!(tms("[C@@H](F)([C@H](F)Cl)Cl"), "t1-,2+");
    }

    /// I40: トポロジーだけでは対称な 2 つの置換基でも、片方にだけ**定義済み
    /// 立体中心**があれば区別できる (ジアステレオトピック) — その分岐を
    /// 持つ第四級中心自体は未定義立体源性として `?` で併記されるべき。
    ///
    /// 環の 2 つの分岐が単なるグラフ構造としては対称なピペリジン誘導体で、
    /// 分岐の片方に定義済み立体中心 (環融合炭素) がある。従来の 1-WL 色は
    /// 既知の立体を見ないため 2 分岐を「同じ」と誤判定し、四級中心 (C1)
    /// が未定義立体源性として一切出力されなかった。
    #[test]
    fn diastereotopic_branch_via_defined_neighbor_stereocenter() {
        let smi = "CC(=O)OC1(C[C@H]2CC[C@@H](C1)N2C)C(=O)OC";
        let g = build_molecule_graph(smi).unwrap();
        let h = crate::inchi::to_inchi(&g).unwrap();
        assert!(h.ends_with("/t9-,10+,12?"), "got: {h}");
    }

    /// 逆に、光学活性な (対称でない、あるいは同符号の) 分子では /m・/s が
    /// 残ること — メソ判定が広すぎないことの回帰テスト。
    #[test]
    fn chiral_compounds_keep_m_and_s() {
        // (R,R)/(S,S)-酒石酸は光学活性
        assert_eq!(tms("OC(=O)[C@@H](O)[C@H](O)C(=O)O"), "t1-,2-/m0/s1");
        assert_eq!(tms("O[C@@H]1CCCC[C@H]1O"), "t5-,6-/m1/s1");
        assert_eq!(tms("C[C@H](N)C(=O)O"), "t2-/m0/s1");
    }

    #[test]
    fn simple_ez() {
        assert_eq!(b_layer("C/C=C/C"), "4-3+"); // E
        assert_eq!(b_layer("C/C=C\\C"), "4-3-"); // Z
        assert_eq!(b_layer("F/C=C/Cl"), "2-1+");
        assert_eq!(b_layer("CC/C=C/CC"), "6-5+");
    }

    #[test]
    fn conjugated_diene() {
        assert_eq!(b_layer("C/C=C/C=C/C"), "5-3+,6-4+");
    }

    #[test]
    fn no_stereo() {
        assert_eq!(b_layer("CCCC"), "");
        assert_eq!(b_layer("C=C"), "");
    }

    #[test]
    fn undefined_stereogenic_cn_gets_question_mark() {
        // I18: 定義済みの立体二重結合がある分子では、立体源性だが未定義の
        // C=N (イミン/ヒドラゾン) を `?` として併記する。
        assert_eq!(b_layer("C/C=C/C(=N)OC"), "4-3+,6-5?");
        assert_eq!(b_layer("C/C=C/CC(=NN)C"), "4-3+,8-6?");
        // 未定義のみの分子では /b 層自体を省略する。
        assert_eq!(b_layer("CC(=NN)C"), "");
        // 可動 H 群のメンバー (アミジンの C=N) は対象外。
        assert_eq!(b_layer("C/C=C/C(=N)N"), "3-2+");
    }
}
