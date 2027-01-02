//! InChI 立体層 `/b`・`/t`・`/m`・`/s` の生成 (I6/I7)。
//!
//! molrs のグラフは E/Z (CIP 基準) と R/S (CIP) を持つが、InChI の立体記述は
//! **正準番号** 基準のパリティで表す。ここでは正準番号 (number.rs) と CIP
//! ランク (stereo.rs) を使って InChI パリティに変換する。
//!
//! 対象は四面体中心と二重結合。累積二重結合は未定義 (`?`) としてだけ載せる。

use crate::graph::MoleculeGraph;
use crate::stereo::StereoReference;

use super::automorph::{Descriptor, Element, Site, StereoGraph, EVEN, ODD, UNDEF};
use super::isotope::Isotopes;
use super::layers::Component;
use std::collections::HashSet;

/// 原子 → 正準番号 (1..=n) を単一成分の Component から引く。
fn canon_of(comp: &Component, orig: usize) -> usize {
    comp.num[orig]
}

/// 二重結合の一端 `end` (相手 `other`) の非水素・非相手隣接一覧。
///
/// =NH の端では H を返す。同位体層 (`iso`) では、非水素の隣接が無い端 (`CHD=`) の D/T も数える。
fn ez_neighbors(g: &MoleculeGraph, end: usize, other: usize, iso: Option<&Isotopes>) -> Vec<usize> {
    let pick = |keep: &dyn Fn(usize) -> bool| -> Vec<usize> {
        g.adjacency[end]
            .iter()
            .copied()
            .filter(|&nb| nb != other && keep(nb))
            .collect()
    };
    let heavy = pick(&|nb| g.atoms[nb].symbol != "H");
    // イミンの H (`[H]/N=C(/C)C…`) は、もう一方が孤立電子対なので向きを決める
    if heavy.is_empty() && g.atoms[end].symbol == "N" {
        let h = pick(&|_| true);
        if h.len() == 1 {
            return h;
        }
    }
    if !heavy.is_empty() || iso.is_none() {
        return heavy;
    }
    let labelled = pick(&|nb| Isotopes::hydrogen(g, nb).is_some());
    if labelled.len() == 1 {
        labelled
    } else {
        heavy
    }
}

/// 二重結合の炭素端 `end` の置換基が (H を含めて) 1 個だけか。金属を切り離した
/// ビニルスズ `C=C(C)[Sn]` などで起こり、構成が書かれていても向きは決まらない。
/// N は孤立電子対が 2 つ目の置換基になるので含めない。
fn lone_substituent(g: &MoleculeGraph, end: usize, other: usize) -> bool {
    g.atoms[end].symbol != "N" && g.adjacency[end].iter().filter(|&&x| x != other).count() == 1
}

/// 定義済み二重結合立体 (`/b` の `?` を含まない部分) を `(hi, lo, parity)` で返す。
/// `double_bond_layer` と [`is_achiral`] (鏡像自己同型探索で E/Z 保存を検証する
/// ために使う) の両方から呼ぶ共通ロジック。
fn defined_double_bonds(
    g: &MoleculeGraph,
    comp: &Component,
    reference: &StereoReference,
    stereo_bonds: &HashSet<(usize, usize)>,
    iso: Option<&Isotopes>,
) -> Vec<(usize, usize, char)> {
    let ranks = &reference.ranks;
    let mut entries: Vec<(usize, usize, char)> = Vec::new();

    for b in &g.bonds {
        let (a, c) = (b.begin_idx, b.end_idx);
        let Some(&ez) = reference.bonds.get(&(a.min(c), a.max(c))) else {
            continue;
        };
        // 成分内かつ番号付け済み
        if comp.num.get(a).copied().unwrap_or(0) == 0 || comp.num.get(c).copied().unwrap_or(0) == 0
        {
            continue;
        }
        // 可動 H・可動電荷で位置が動く二重結合は、構成が書かれていても載せない
        if !stereo_bonds.contains(&(a.min(c), a.max(c))) {
            continue;
        }
        let na = ez_neighbors(g, a, c, iso);
        let nc = ez_neighbors(g, c, a, iso);
        if na.is_empty() || nc.is_empty() {
            continue;
        }
        // 向きの決まらない端は未定義 (`double_bond_entries` が `?` として加える)
        if lone_substituent(g, a, c) || lone_substituent(g, c, a) {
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

/// 結合 `a-c` が 7 員以下の環に入るか (結合を除いた最短経路が 6 本以下)。
fn in_small_ring(g: &MoleculeGraph, a: usize, c: usize) -> bool {
    let mut seen = HashSet::from([a]);
    let mut front = vec![a];
    for step in 0..6 {
        let mut next = Vec::new();
        for &x in &front {
            for &y in &g.adjacency[x] {
                if step == 0 && y == c {
                    continue;
                }
                if y == c {
                    return true;
                }
                if seen.insert(y) {
                    next.push(y);
                }
            }
        }
        front = next;
    }
    false
}

/// 端 `end` が立体源性 (2 つの置換基 — H・孤立電子対を含む — が互いに異なる) でありうるか。
fn end_stereogenic(g: &MoleculeGraph, end: usize, other: usize, iso: Option<&Isotopes>) -> bool {
    if lone_substituent(g, end, other) {
        return true;
    }
    let sym = g.atoms[end].symbol.as_str();
    let mut heavy = ez_neighbors(g, end, other, None);
    heavy.retain(|&x| g.atoms[x].symbol != "H");
    let n_h = g.adjacency[end]
        .iter()
        .filter(|&&x| g.atoms[x].symbol == "H")
        .count();
    match (sym, heavy.len()) {
        // C: 置換基 2 個が等価かは自己同型で判定する (I129)。
        // =CH2 (H 2 個) は非立体源性。
        ("C" | "Si" | "Ge", 2) => true,
        ("C" | "Si" | "Ge", 1) => n_h == 1,
        ("C" | "Si" | "Ge", 0) => ez_neighbors(g, end, other, iso).len() == 1,
        // N: 孤立電子対が 2 つ目の置換基となるため、置換基
        // (重原子または H) が 1 個なら常に立体源性。
        ("N", 1) => n_h == 0,
        ("N", 0) => n_h == 1,
        _ => false,
    }
}

/// 未定義の累積二重結合: アレンは中央の原子、ブタトリエンは両端の組 (`>C=C=C=C<` は E/Z を持つ)。
/// SMILES の `@` で書いたアレンの向きは読まない (RDKit と同じ) ので、いつも `?`。
fn cumulenes(
    g: &MoleculeGraph,
    comp: &Component,
    stereo_bonds: &HashSet<(usize, usize)>,
    iso: Option<&Isotopes>,
) -> Vec<Site> {
    let inside = |x: usize| comp.num.get(x).is_some_and(|&n| n != 0);
    let mut out = Vec::new();
    for &(a, b) in stereo_bonds {
        if !inside(a) || !inside(b) || g.adjacency[a].contains(&b) {
            continue;
        }
        let chain = |x: usize| g.adjacency[x].iter().copied().filter(|&y| g.adjacency[y].len() == 2);
        let link = chain(a).find_map(|p| {
            let q = chain(b).find(|&q| p == q || g.adjacency[p].contains(&q))?;
            Some((p, q))
        });
        let Some((p, q)) = link else { continue };
        if in_small_ring(g, a, p) || !end_stereogenic(g, a, p, iso) || !end_stereogenic(g, b, q, iso) {
            continue;
        }
        let (ca, cb) = (canon_of(comp, a), canon_of(comp, b));
        out.push(if p == q { Site::Center(canon_of(comp, p)) } else { Site::Bond(ca.max(cb), ca.min(cb)) });
    }
    out.sort_unstable();
    out
}

/// 定義済みと未定義 (`?`) 候補の二重結合。
/// 候補が本当に立体源性かは [`StereoGraph::prune_nonstereo`] が決める。
fn double_bond_entries(
    g: &MoleculeGraph,
    comp: &Component,
    reference: &StereoReference,
    stereo_bonds: &HashSet<(usize, usize)>,
    iso: Option<&Isotopes>,
) -> Vec<(usize, usize, char)> {
    let mut entries = defined_double_bonds(g, comp, reference, stereo_bonds, iso);

    // 未定義の立体源性二重結合 (代表例: イミン/ヒドラゾンの C=N) を `hi-lo?` の
    // 候補として加える。定義済みが 1 つもなければ [`stereo_layers`] が後で捨てる。
    let listed: std::collections::HashSet<(usize, usize)> =
        entries.iter().map(|&(hi, lo, _)| (hi, lo)).collect();
    for b in &g.bonds {
        let (a, c) = (b.begin_idx, b.end_idx);
        // `stereo_bonds` は二重結合のほか、大環 (シクロオクタテトラエン・
        // ポルフィリン) の交替結合も含む。後者は単結合の側も候補になる。
        if !stereo_bonds.contains(&(a.min(c), a.max(c))) {
            continue;
        }
        // 小環内二重結合は対象外 (8 員未満は幾何学的に E/Z を持てない)。
        // 8 員以上の大環 (マクロ環) は実 InChI も E/Z を認識するため除外
        // しない。
        if in_small_ring(g, a, c) {
            continue;
        }
        if comp.num.get(a).copied().unwrap_or(0) == 0
            || comp.num.get(c).copied().unwrap_or(0) == 0
        {
            continue;
        }
        if !end_stereogenic(g, a, c, iso) || !end_stereogenic(g, c, a, iso) {
            continue;
        }
        let (ca, cc) = (canon_of(comp, a), canon_of(comp, c));
        let (hi, lo) = (ca.max(cc), ca.min(cc));
        if !listed.contains(&(hi, lo)) {
            entries.push((hi, lo, '?'));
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
/// 暗黙 H と孤立電子対は正準番号最大・CIP 最下位の仮想隣接として 4 番目に
/// 加える。同位体 H (D/T) は CIP ランクを持つ本物の隣接で、正準順では重原子の
/// 前に質量の昇順で来る。D/T を H と区別しない主層 (`iso == None`) では、
/// 重原子が 3 個未満の中心は対象にならない。
fn tetra_raw_parity(
    g: &MoleculeGraph,
    comp: &Component,
    reference: &StereoReference,
    center: usize,
    iso: Option<&Isotopes>,
) -> Option<char> {
    let rs = reference.atoms[center]?;
    let ranks = &reference.ranks;
    let labelled = |x: usize| Isotopes::hydrogen(g, x);
    let mut items: Vec<(i64, i64, usize)> = Vec::new();
    let mut n_heavy = 0;
    for &nb in &g.adjacency[center] {
        if g.atoms[nb].symbol != "H" {
            n_heavy += 1;
            items.push((canon_of(comp, nb) as i64, ranks[nb] as i64, nb));
        } else if let Some(mass) = labelled(nb) {
            items.push((i64::from(mass) - 10, ranks[nb] as i64, nb));
        }
    }
    if n_heavy < 3 && iso.is_none() {
        return None;
    }
    let explicit = items.len();
    match explicit {
        3 => items.push((i64::MAX, -1, usize::MAX)),
        4 => {}
        _ => return None,
    }
    // CIP 昇順・正準昇順の原子 id 列
    let mut cip_asc = items.clone();
    cip_asc.sort_by_key(|&(_, r, id)| (r, id as i64));
    let mut canon_asc = items;
    canon_asc.sort_by_key(|&(c, _, id)| (c, id as i64));
    let src: Vec<usize> = cip_asc.iter().map(|&(_, _, id)| id).collect();
    let dst: Vec<usize> = canon_asc.iter().map(|&(_, _, id)| id).collect();
    let pp = perm_parity(&src, &dst);
    let rs_bit = usize::from(rs == 'R');
    // R/S 側 (`crate::stereo::atom_chiral_codes`) は**隣接 3 個** (暗黙 H または
    // 孤立電子対が 4 番目) のとき `n_swaps += 1` の補正を入れる。こちらの仮想
    // 4 番目 (CIP 最下位 = 並びの先頭、正準番号最大 = 並びの末尾) を 4 要素の
    // 置換に含めると、その補正とちょうど打ち消し合う。補正が入らない隣接 4 個の
    // ときだけ符号が 1 つずれるので反転する (I30)。
    let needs_flip = usize::from(explicit == 4);
    Some(if (rs_bit ^ pp ^ needs_flip) == 1 {
        '-'
    } else {
        '+'
    })
}

/// 四面体立体中心の**候補**か (I30)。
///
/// 元素・接続数だけを見る。実 InChI は立体源性のものを `/t` に `12?` と
/// 列挙するが、置換基が区別できるかは [`StereoGraph::prune_nonstereo`] が
/// 自己同型で判定する (I129)。
fn can_be_stereocenter(g: &MoleculeGraph, center: usize, iso: Option<&Isotopes>) -> bool {
    let a = &g.atoms[center];
    // 芳香環と判定された環の S オキシド (`C1=CC(=O)N[S+]1[O-]`) の S は中心になる
    if a.is_aromatic && !matches!(a.symbol.as_str(), "S" | "Se") {
        return false;
    }
    let heavy: Vec<usize> = g.adjacency[center]
        .iter()
        .copied()
        .filter(|&nb| g.atoms[nb].symbol != "H")
        .collect();
    let n_h = g.adjacency[center].len() - heavy.len();
    let order_sum: f64 = g
        .bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| b.begin_idx == center || b.end_idx == center)
        .map(|(bi, _)| g.kekule_bond_orders[bi])
        .sum();
    // `ichister.c` の `bCanInpAtomBeAStereoCenter` の表 (I130)。
    // (電荷, 結合数 + H, 原子価 + H)。鍵の後ろの bool は「末端 H 不可」。
    let shape = (a.formal_charge, heavy.len() + n_h, order_sum as usize);
    let (listed, no_h) = match a.symbol.as_str() {
        "C" | "Si" | "Ge" | "Sn" => (shape == (0, 4, 4), false),
        "B" => (shape == (-1, 4, 4), false),
        "S" | "Se" => (
            matches!(shape, (0, 3, 4) | (0, 4, 6) | (1, 3, 3) | (1, 4, 5)),
            true,
        ),
        "N" => (
            matches!(shape, (0, 4, 5) | (1, 4, 4))
                || shape == (0, 3, 3) && in_three_ring(g, &heavy),
            true,
        ),
        // 3 配位のホスフィン・アルシンだけは H が付いていてもよい。公式は H が原子として
        // 書かれているときだけ数える。PubChem の構造は H を原子として持つので、それに合わせる
        // (H を省いた molfile や RDKit からの `CPOC` には `?` が付かない)
        "P" => (
            matches!(shape, (1, 4, 4) | (0, 4, 5) | (0, 3, 3)),
            shape.1 == 4,
        ),
        "As" => (matches!(shape, (1, 4, 4) | (0, 3, 3)), shape.1 == 4),
        _ => (false, false),
    };
    // H は 1 個まで。同位体層では H・D・T が 1 個ずつなら互いに区別できる。
    let mut masses: Vec<Option<u16>> = g.adjacency[center]
        .iter()
        .filter(|&&x| g.atoms[x].symbol == "H")
        .map(|&x| iso.and_then(|_| Isotopes::hydrogen(g, x)))
        .collect();
    masses.sort_unstable();
    masses.dedup();
    if !listed || masses.len() < n_h || (no_h && n_h > 0) {
        return false;
    }
    if matches!(a.symbol.as_str(), "C" | "Si" | "Ge" | "Sn" | "B") {
        return true;
    }
    // 同じ元素の末端 -X と -XH (や -X⁻) は互変異性・共鳴で区別できない
    let terminal: Vec<&str> = heavy
        .iter()
        .filter(|&&nb| {
            let heavy_nb = g.adjacency[nb].iter().filter(|&&x| g.atoms[x].symbol != "H");
            heavy_nb.count() == 1
                && matches!(g.atoms[nb].symbol.as_str(), "O" | "S" | "Se" | "Te" | "N")
        })
        .map(|&nb| g.atoms[nb].symbol.as_str())
        .collect();
    (1..terminal.len()).all(|k| !terminal[..k].contains(&terminal[k]))
}

/// 隣接 `heavy` のうち 2 個が直接結合しているか (= 中心は 3 員環の中)。
fn in_three_ring(g: &MoleculeGraph, heavy: &[usize]) -> bool {
    heavy
        .iter()
        .enumerate()
        .any(|(i, &x)| heavy[i + 1..].iter().any(|&y| g.adjacency[x].contains(&y)))
}

/// 1 成分ぶんの立体層 (主層、または同位体込みの層)。
pub(crate) struct StereoLayers {
    /// 出力する (小さい方の) 記述子
    pub descriptor: Descriptor,
    /// `/m` の値。`None` なら鏡像と一致 (メソ体) か、中心なし
    pub m: Option<char>,
}

impl StereoLayers {
    /// `/b` 層の本体
    pub fn b(&self) -> String {
        self.render(|site| match site {
            Site::Bond(hi, lo) => Some(format!("{hi}-{lo}")),
            _ => None,
        })
    }

    /// `/t` 層の本体
    pub fn t(&self) -> String {
        self.render(|site| match site {
            Site::Center(c) => Some(c.to_string()),
            _ => None,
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

    /// 同位体を持つ原子の (正準番号, 種類)
    pub fn isotopes(&self) -> Vec<(usize, u8)> {
        self.descriptor
            .iter()
            .filter_map(|&(site, k)| match site {
                Site::Isotope(c) => Some((c, k)),
                _ => None,
            })
            .collect()
    }

    /// 成分の並べ替えで接続表・H まで一致したときの比較 (`ichimake.c` の
    /// `CompareInchiStereo` と同位体の比較、どちらも大きい方が先)。
    pub fn cmp_for_order(&self, other: &Self) -> std::cmp::Ordering {
        let part = |d: &Descriptor, k: usize| -> Descriptor {
            d.iter()
                .copied()
                .filter(|(s, _)| {
                    k == match s {
                        Site::Isotope(_) => 0,
                        Site::Bond(..) => 1,
                        Site::Center(_) => 2,
                    }
                })
                .collect()
        };
        let (a, b) = (&self.descriptor, &other.descriptor);
        // 同位体の多い方、立体を持つ方が先
        part(b, 0)
            .len()
            .cmp(&part(a, 0).len())
            .then_with(|| part(b, 0).cmp(&part(a, 0)))
            .then_with(|| a.is_empty().cmp(&b.is_empty()))
            .then_with(|| part(b, 1).cmp(&part(a, 1)))
            .then_with(|| part(b, 2).cmp(&part(a, 2)))
            .then_with(|| (other.m == Some('1')).cmp(&(self.m == Some('1'))))
    }
}

/// `/b`・`/t`・`/m` を求める (I129)。`iso` を渡すと同位体も区別する (I132)。
///
/// 実 InChI と同じく、構造と鏡像のそれぞれについて、接続表を変えない番号の
/// 付け替えの中で最小の記述子を求め、小さい方を出力する。鏡像側が小さければ
/// `/m1`、元の構造側なら `/m0`、一致すれば (メソ体) `/m`・`/s` は出ない。
pub(crate) fn stereo_layers(
    g: &MoleculeGraph,
    comp: &Component,
    reference: &StereoReference,
    tgroup: &[bool],
    stereo_bonds: &HashSet<(usize, usize)>,
    iso: Option<&Isotopes>,
) -> StereoLayers {
    let code = |p: char| match p {
        '-' => ODD,
        '+' => EVEN,
        _ => UNDEF,
    };
    let mut elements: Vec<Element> = double_bond_entries(g, comp, reference, stereo_bonds, iso)
        .into_iter()
        .map(|(hi, lo, p)| Element {
            site: Site::Bond(hi, lo),
            parity: code(p),
        })
        .collect();
    let chains = cumulenes(g, comp, stereo_bonds, iso);
    let allenes: Vec<usize> = chains
        .iter()
        .filter_map(|s| match s {
            Site::Center(c) => Some(*c),
            _ => None,
        })
        .collect();
    elements.extend(chains.into_iter().map(|site| Element { site, parity: UNDEF }));
    for &orig in &comp.inv {
        if !can_be_stereocenter(g, orig, iso) {
            continue;
        }
        let parity = tetra_raw_parity(g, comp, reference, orig, iso).map_or(UNDEF, code);
        elements.push(Element {
            site: Site::Center(canon_of(comp, orig)),
            parity,
        });
    }
    // 未定義の中心は、定義済みの中心が 1 つでもある場合のみ併記する (I30)。
    // `CC(CN)O` の実 InChI に `/t3?` は付かない。二重結合も同じ規則。
    // 未定義どうしが互いを支えることがある (4-メチルシクロヘキシリデンの環の
    // 二重結合と 4 位) ので、立体源性の判定を済ませてから捨てる。
    let label = |orig: usize| iso.map_or(0, |i| i.kind[orig]);
    if elements.iter().any(|e| e.parity != UNDEF) {
        StereoGraph::new(g, comp, tgroup, label).with_allenes(&allenes).prune_nonstereo(&mut elements);
    }
    for bond in [false, true] {
        let kind = |e: &Element| matches!(e.site, Site::Bond(..)) == bond;
        if !elements.iter().any(|e| kind(e) && e.parity != UNDEF) {
            elements.retain(|e| !kind(e));
        }
    }
    // 番号の付け替えは同位体を区別しない自己同型で行い、まず同位体の付いた
    // 番号を最小にする。
    let graph = StereoGraph::new(g, comp, tgroup, |_| 0).with_allenes(&allenes);
    let mut fixed: Descriptor = Vec::new();
    if iso.is_some() {
        let kind_at = |c: usize| label(comp.inv[c - 1]);
        for c in (1..=comp.inv.len()).filter(|&c| kind_at(c) != 0) {
            let same_class = (1..=comp.inv.len()).filter(|&x| graph.color(x) == graph.color(c));
            // 移りうる原子が全部同じ同位体なら番号の選択に効かない
            // (重水素化フェニルが多い分子で探索が膨らむのを防ぐ)
            if same_class.clone().all(|x| kind_at(x) == kind_at(c)) {
                fixed.push((Site::Isotope(c), kind_at(c)));
            } else {
                elements.push(Element {
                    site: Site::Isotope(c),
                    parity: kind_at(c),
                });
            }
        }
    }
    let (abs, inv) = graph.minimal(&elements);
    let (mut descriptor, m) = match inv.cmp(&abs) {
        std::cmp::Ordering::Less => (inv, Some('1')),
        std::cmp::Ordering::Greater => (abs, Some('0')),
        std::cmp::Ordering::Equal => (abs, None),
    };
    descriptor.extend(fixed);
    descriptor.sort_unstable();
    StereoLayers { descriptor, m }
}

#[cfg(test)]
mod tests {
    use super::super::layers::build_components;
    use super::*;
    use crate::graph::build_molecule_graph;

    fn layers_of(smiles: &str) -> StereoLayers {
        let g = build_molecule_graph(smiles).unwrap();
        let n = super::super::normalize::normalize(&g, &g);
        let comps = build_components(&n.graph, &n.groups);
        let tgroup = super::super::number::tautomer_group_members(&n.graph, &n.groups);
        let reference = crate::stereo::stereo_reference(&g);
        stereo_layers(&n.graph, &comps[0], &reference, &tgroup, &n.stereo_bonds, None)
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
    fn imine_hydrogen() {
        let b = |s: &str| crate::inchi::inchi_of(s).unwrap();
        assert!(b("[H]/N=C(/C)c1ccccc1").ends_with("/b9-7-"));
        assert!(b("[H]/N=N/[H]").ends_with("/b2-1+"));
        assert!(b("N=C(C)CC/C=C/C").ends_with("/b4-3+,8-7?"));
        // アミジンの H は動き、=NH2+ には向きがない
        assert!(!b("[H]/N=C(/C)N").contains("/b"));
        assert!(!b("[H]/[NH+]=C(/C)CC").contains("/b"));
    }

    /// 期待値は公式 InChI (RDKit 経由) の値
    #[test]
    fn undefined_cumulenes() {
        let t = |s: &str| crate::inchi::inchi_of(s).unwrap();
        for (smi, want) in [
            ("C[C@H](F)CC=C=CC", "/t4?,7-/m0/s1"),
            ("C[C@H](F)CC=C=C(C)C", "/t8-/m0/s1"),
            ("C/C=C/CC=C=C=CC", "/b5-3+,9-4?"),
            ("C[C@H](F)CC1CCC(=C=CC)CC1", "/t4?,10-,12?/m0/s1"),
            ("C[C@H](F)CC1CC=C=CCC1", "/t9-,10?/m0/s1"),
            ("C[C@H](F)CC1CCC=C=CCC1", "/t2?,10-/m0/s1"),
            ("C[C@H](F)CC=C=C([C@H](C)F)[C@H](C)F", "/t7-,8-,9-/m0/s1"),
            ("C[C@H](F)CC=C=C([C@H](C)F)[C@@H](C)F", "/t6?,7-,8-,9+/m0/s1"),
            ("C[C@H](F)CC=C=C[2H]", "/t6-/m0/s1/i1D/t3?,6-"),
            ("C[C@H](F)C1=CC(=O)N[S+]1[O-]", "/t3-,10?/m0/s1"),
        ] {
            let got = t(smi);
            assert!(got.ends_with(want), "{smi}: {got}");
        }
        assert!(!t("CC(F)CC=C=CC").contains("/t"));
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

    /// C2 対称のスピロ中心 (公式 InChI の値)。環が対称なら立体源性はない。
    #[test]
    fn spiro_center_between_equal_rings() {
        assert_eq!(tms("C1CCO[C@]2(C1)CCCCO2"), "t9-/m0/s1");
        assert_eq!(tms("C1CCO[C@@]2(C1)CCCCO2"), "t9-/m1/s1");
        assert_eq!(tms("C1CC[C@]2(C1)CCCC2"), "");
        assert_eq!(tms("C1CC[C@]2(C1)OCCO2"), "");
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
