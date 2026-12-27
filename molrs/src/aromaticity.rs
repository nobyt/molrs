//! ケクレ化と芳香族認識 (S1.3)。RDKit デフォルトモデル互換。
//!
//! RDKit の MolFromSmiles サニタイズと同じ 2 段階:
//! 1. **ケクレ化**: 芳香族表記の原子のうち「二重結合を 1 本必要とする」原子を
//!    環内芳香族結合上の完全マッチングで対にする (できなければ不正 SMILES)。
//! 2. **芳香族認識**: ケクレ構造に対し電子供与タイプを判定し、SSSR 環と
//!    縮合環ユニオンに Hückel 則 (π 電子数 ≡ 2 mod 4) を適用して
//!    原子・結合の芳香族フラグを付け直す。
//!
//! これにより `O=c1ccc(=O)cc1` (キノン) は芳香族表記でも非芳香族に、
//! `C1=CC=CC=C1` はケクレ表記でも芳香族になる (RDKit と同じ挙動)。
//!
//! 環内のワイルドカード `*` (Markush 構造の可変原子) は、二重結合を受けてもよいが
//! 必須ではない原子として扱う。電子数は、環内に二重結合があれば 1、なければ 1 か 2 の
//! どちらでもよい。

use crate::ChemError;

/// ケクレ化・認識対象の原子メタデータ (グラフ構築中の中間表現)。
pub(crate) struct AromAtom<'a> {
    pub symbol: &'a str,
    pub charge: i8,
    /// SMILES 上で芳香族表記だったか
    pub input_aromatic: bool,
    /// 総 H 数 (暗黙 + 明示 + マージ)
    pub num_hs: u8,
}

/// 結合の中間表現。order はケクレ化前は芳香族候補 = 1.0。
pub(crate) struct AromBond {
    pub a: usize,
    pub b: usize,
    pub order: f64,
    /// SMILES 上の芳香族候補 (小文字原子間の省略結合 or `:` 結合)
    pub aromatic_candidate: bool,
    /// 環内結合か (非橋エッジ)
    pub in_ring: bool,
    /// 配位結合 (供与側は a)
    pub dative: bool,
}

impl AromBond {
    /// 原子 i の原子価のうち、この結合が使う分。
    fn valence(&self, i: usize) -> i32 {
        if self.dative && self.a == i {
            0
        } else {
            self.order as i32
        }
    }
}

/// 電荷調整済みのデフォルト原子価 (ケクレ化の「二重結合が必要か」判定用)。
/// `edit` モジュール (I45) も帯電原子の暗黙 H 再計算に再利用する。
pub(crate) fn adjusted_valence(symbol: &str, charge: i8) -> Option<i32> {
    let v = match symbol {
        "C" | "Si" => 4 - charge.abs() as i32,
        "N" | "P" | "As" => 3 + charge as i32,
        "O" | "S" | "Se" | "Te" => 2 + charge as i32,
        "B" => 3 - charge as i32,
        _ => return None,
    };
    Some(v)
}

/// 最外殻電子数 (RDKit の getNouterElecs 相当; 芳香族関連元素のみ)。
fn outer_electrons(symbol: &str) -> Option<i32> {
    Some(match symbol {
        "B" => 3,
        "C" | "Si" => 4,
        "N" | "P" | "As" => 5,
        "O" | "S" | "Se" | "Te" => 6,
        "F" | "Cl" | "Br" | "I" => 7,
        "H" => 1,
        _ => return None,
    })
}

/// 任意原子か。
fn is_wildcard(symbol: &str) -> bool {
    symbol == "*"
}

/// 芳香族になり得る元素 (RDKit デフォルトモデル)。
fn arom_allowed(symbol: &str) -> bool {
    matches!(
        symbol,
        "C" | "Si" | "N" | "O" | "S" | "Se" | "Te" | "P" | "B"
    )
}

/// ケクレ化: 芳香族表記原子に環内二重結合を割り当てる。
/// `bonds` の order を書き換える (選ばれた結合 → 2.0)。`rings` は SSSR (原子列)。
pub(crate) fn kekulize(
    atoms: &[AromAtom<'_>],
    bonds: &mut [AromBond],
    rings: &[Vec<usize>],
) -> Result<(), ChemError> {
    let n = atoms.len();

    // 芳香族原子が環内にあるかチェック
    let mut in_ring_atom = vec![false; n];
    for b in bonds.iter() {
        if b.in_ring {
            in_ring_atom[b.a] = true;
            in_ring_atom[b.b] = true;
        }
    }
    for (i, a) in atoms.iter().enumerate() {
        if a.input_aromatic && !in_ring_atom[i] {
            return Err(ChemError::InvalidSmiles(format!(
                "aromatic atom {i} is not in a ring"
            )));
        }
    }

    if !atoms.iter().any(|a| a.input_aromatic) && !bonds.iter().any(|b| b.aromatic_candidate) {
        return Ok(());
    }
    let mut bonded = vec![0; n]; // 結合次数の和。芳香族候補は 1
    for b in bonds.iter() {
        bonded[b.a] += b.valence(b.a);
        bonded[b.b] += b.valence(b.b);
    }

    // 二重結合を必要とする原子 (needs == 1 以上)
    let mut needy = vec![false; n];
    for (i, a) in atoms.iter().enumerate() {
        if !a.input_aromatic {
            continue;
        }
        let Some(adj_val) = adjusted_valence(a.symbol, a.charge) else {
            continue;
        };
        needy[i] = adj_val - a.num_hs as i32 - bonded[i] >= 1;
    }

    let wildcards = kekule_wildcards(atoms, bonds, rings);
    let mut usable = needy.clone();
    for &i in &wildcards {
        usable[i] = true;
    }

    // マッチング対象エッジ: 環内の結合で両端が使えるもの。芳香族候補結合か、
    // `*` に付く結合 (`*` は小文字で書けないので省略結合が候補にならない)
    let cand_edges: Vec<usize> = (0..bonds.len())
        .filter(|&ei| {
            let b = &bonds[ei];
            let wild = is_wildcard(atoms[b.a].symbol) || is_wildcard(atoms[b.b].symbol);
            (b.aromatic_candidate || wild) && b.in_ring && usable[b.a] && usable[b.b]
        })
        .collect();
    let mut cand_adj: Vec<Vec<usize>> = vec![Vec::new(); n]; // atom -> cand edge idx
    for &ei in &cand_edges {
        cand_adj[bonds[ei].a].push(ei);
        cand_adj[bonds[ei].b].push(ei);
    }

    let needy_atoms: Vec<usize> = (0..n).filter(|&i| needy[i]).collect();
    let mut matched = vec![false; n];
    let mut chosen: Vec<usize> = Vec::new();
    if !backtrack_matching(&needy_atoms, &cand_adj, bonds, &mut matched, &mut chosen) {
        return Err(ChemError::InvalidSmiles(
            "cannot kekulize aromatic system".into(),
        ));
    }
    if !wildcards.is_empty() {
        cover_wildcards(&needy_atoms, &wildcards, &cand_adj, bonds, &mut chosen);
    }
    for ei in chosen {
        bonds[ei].order = 2.0;
    }
    Ok(())
}

/// 二重結合を受けてもよい `*`。RDKit の `markDbondCands` と同じく、芳香族表記の原子を
/// 含む環にあり、環内の隣に非芳香族の原子が多すぎないもの。すでに多重結合を持つものは除く。
fn kekule_wildcards(
    atoms: &[AromAtom<'_>],
    bonds: &[AromBond],
    rings: &[Vec<usize>],
) -> Vec<usize> {
    if !atoms.iter().any(|a| is_wildcard(a.symbol)) {
        return Vec::new();
    }
    let n = atoms.len();
    // 芳香族表記の原子と、`:` の結合が付いた原子
    let mut aromatic: Vec<bool> = atoms.iter().map(|a| a.input_aromatic).collect();
    for b in bonds.iter().filter(|b| b.aromatic_candidate) {
        aromatic[b.a] = true;
        aromatic[b.b] = true;
    }
    let mut plain_neighbors = vec![0; n];
    let mut multiple = vec![false; n];
    for b in bonds {
        for (i, j) in [(b.a, b.b), (b.b, b.a)] {
            multiple[i] |= b.order >= 2.0;
            if b.in_ring && !aromatic[j] && !is_wildcard(atoms[j].symbol) {
                plain_neighbors[i] += 1;
            }
        }
    }
    let mut n_rings = vec![0; n];
    for &i in rings.iter().flatten() {
        n_rings[i] += 1;
    }
    let mut in_aromatic_ring = vec![false; n];
    for ring in rings {
        if ring.iter().any(|&i| aromatic[i] && n_rings[i] == 1) {
            for &i in ring {
                in_aromatic_ring[i] = true;
            }
        }
    }
    (0..n)
        .filter(|&i| {
            is_wildcard(atoms[i].symbol)
                && in_aromatic_ring[i]
                && plain_neighbors[i] < n_rings[i]
                && !multiple[i]
        })
        .collect()
}

/// `needy` を覆ったまま、二重結合を持つ `*` をできるだけ増やす。
/// 覆える頂点の集合はマトロイドなので、1 個ずつ足せるものを足していけば最多になる。
fn cover_wildcards(
    needy: &[usize],
    wildcards: &[usize],
    cand_adj: &[Vec<usize>],
    bonds: &[AromBond],
    chosen: &mut Vec<usize>,
) {
    let mut done = vec![false; cand_adj.len()];
    for &start in wildcards {
        if done[start] {
            continue;
        }
        // 候補結合でつながった範囲ごとに解く
        let mut part = vec![start];
        done[start] = true;
        let mut k = 0;
        while k < part.len() {
            for &ei in &cand_adj[part[k]] {
                for i in [bonds[ei].a, bonds[ei].b] {
                    if !std::mem::replace(&mut done[i], true) {
                        part.push(i);
                    }
                }
            }
            k += 1;
        }
        let mut required: Vec<usize> =
            needy.iter().copied().filter(|i| part.contains(i)).collect();
        let mut best: Vec<usize> =
            chosen.iter().copied().filter(|&ei| part.contains(&bonds[ei].a)).collect();
        chosen.retain(|ei| !best.contains(ei));
        for &w in wildcards.iter().filter(|w| part.contains(w)) {
            required.push(w);
            if best.iter().any(|&ei| bonds[ei].a == w || bonds[ei].b == w) {
                continue;
            }
            let mut matched = vec![false; cand_adj.len()];
            let mut trial = Vec::new();
            if backtrack_matching(&required, cand_adj, bonds, &mut matched, &mut trial) {
                best = trial;
            } else {
                required.pop();
            }
        }
        chosen.extend(best);
    }
}

/// needy 原子全部を被覆する完全マッチングをバックトラッキングで探す。
fn backtrack_matching(
    needy: &[usize],
    cand_adj: &[Vec<usize>],
    bonds: &[AromBond],
    matched: &mut [bool],
    chosen: &mut Vec<usize>,
) -> bool {
    // 未マッチで候補数最小の原子を選ぶ (枝刈り)
    let mut best: Option<(usize, usize)> = None; // (候補数, atom)
    for &u in needy {
        if matched[u] {
            continue;
        }
        let cnt = cand_adj[u]
            .iter()
            .filter(|&&ei| {
                let b = &bonds[ei];
                !matched[b.a] && !matched[b.b]
            })
            .count();
        if cnt == 0 {
            return false; // この原子はもうマッチできない
        }
        if best.is_none() || cnt < best.unwrap().0 {
            best = Some((cnt, u));
        }
    }
    let Some((_, u)) = best else {
        return true; // 全員マッチ済み
    };
    for &ei in &cand_adj[u] {
        let (a, b) = (bonds[ei].a, bonds[ei].b);
        if matched[a] || matched[b] {
            continue;
        }
        matched[a] = true;
        matched[b] = true;
        chosen.push(ei);
        if backtrack_matching(needy, cand_adj, bonds, matched, chosen) {
            return true;
        }
        chosen.pop();
        matched[a] = false;
        matched[b] = false;
    }
    false
}

/// 電子供与タイプ: 原子が環系に供出する π 電子数の (下限, 上限)。None = 芳香族になれない。
/// 下限と上限が違うのは、環内に多重結合を持たない `*` だけ (1 か 2)。
fn donation(
    atoms: &[AromAtom<'_>],
    bonds: &[AromBond],
    around: &[usize],
    i: usize,
) -> Option<(u32, u32)> {
    if !is_wildcard(atoms[i].symbol) {
        return electron_contribution(atoms, bonds, around, i).map(|e| (e, e));
    }
    let multiple = || around.iter().map(|&b| &bonds[b]).filter(|b| b.order >= 2.0);
    match multiple().count() {
        0 | 1 if multiple().any(|b| b.in_ring) => Some((1, 1)),
        0 | 1 => Some((1, 2)),
        _ => None,
    }
}

/// `*` 以外の原子が環系に供出する π 電子数。
///
/// RDKit の `isAtomCandForArom`・`countAtomElec`・`getAtomDonorTypeArom` と同じ規則:
/// - 原子価がその元素の標準 (電荷込み) を超える原子 (スルホキシドの S)、多重結合を
///   2 本以上持つ原子、ヘテロ原子や荷電炭素のラジカルは候補外。
/// - 環内の多重結合 (どの環かは問わない) → 1 電子。三重結合も 1 電子。
///   アントラセン中央環の原子は二重結合が外環側にあっても 1 電子と数える。
/// - 環に属さない二重結合 → 相手がより電気陰性なら 0 電子 (キノンの C=O)、
///   そうでなければ 1 電子 (p-キノジメタンの C=C。このため `C=C1C=CC(=C)C=C1` の
///   環は 6 電子で芳香族になる)。
/// - 多重結合なし → 孤立電子対の 2 電子 (ピロール N)、カチオン炭素は 0 電子
///   (トロピリウム)。電子も多重結合もない原子 (3 配位の B) は候補外。
fn electron_contribution(
    atoms: &[AromAtom<'_>],
    bonds: &[AromBond],
    around: &[usize],
    i: usize,
) -> Option<u32> {
    let a = &atoms[i];
    if !arom_allowed(a.symbol) {
        return None;
    }
    let mut degree = i32::from(a.num_hs);
    let mut valence = degree;
    let mut n_multiple = 0;
    let mut in_ring_multiple = false;
    let mut exo_partner = None;
    for b in around.iter().map(|&b| &bonds[b]) {
        if b.valence(i) == 0 {
            continue; // 配位に使った電子対は、もともと π 電子に数えない
        }
        degree += 1;
        valence += b.valence(i);
        if b.order >= 2.0 {
            n_multiple += 1;
            if b.in_ring {
                in_ring_multiple = true;
            } else {
                exo_partner = Some(if b.a == i { b.b } else { b.a });
            }
        }
    }
    let charge = i32::from(a.charge);
    let normal = adjusted_valence(a.symbol, a.charge)?;
    let radicals = (normal - valence).max(0);
    if degree > 3
        || n_multiple > 1
        || valence > normal
        || (radicals > 0 && (a.symbol != "C" || charge != 0))
    {
        return None;
    }
    // σ 結合に使わない電子の数
    let neutral = adjusted_valence(a.symbol, 0)?;
    let lone = (outer_electrons(a.symbol)? - neutral - charge).max(0);
    let mut electrons = neutral - degree + lone - radicals;
    if electrons > 1 && valence - degree > 1 {
        electrons = 1; // 三重結合
    }
    let steals = |p: usize| match (outer_electrons(atoms[p].symbol), outer_electrons(a.symbol)) {
        _ if is_wildcard(atoms[p].symbol) => false, // `C=*` の炭素は 1 電子のまま
        (Some(p), Some(a)) => p > a,
        _ => true,
    };
    match electrons {
        i32::MIN..=-1 => None,
        0 if exo_partner.is_some() => Some(0),
        0 => in_ring_multiple.then_some(1),
        1 => match exo_partner {
            Some(p) => Some(u32::from(!steals(p))),
            None if n_multiple > 0 => Some(1),
            None => (charge == 1).then_some(0),
        },
        _ => {
            let left = electrons - i32::from(exo_partner.is_some_and(steals));
            Some(if left % 2 == 1 { 1 } else { 2 })
        }
    }
}

/// 縮合環として合算する環の大きさの上限 (RDKit の `maxFusedAromaticRingSize`)。
const MAX_FUSED_RING_SIZE: usize = 24;
/// 合算する環の個数の上限 (RDKit の `maxNumFusedRings`)。
const MAX_FUSED_RINGS: usize = 6;

/// 芳香族認識。返り値: (原子ごとの芳香族フラグ, 結合ごとの芳香族フラグ)。
/// `rings` は SSSR (原子列)。
pub(crate) fn perceive_aromaticity(
    atoms: &[AromAtom<'_>],
    bonds: &[AromBond],
    rings: &[Vec<usize>],
) -> (Vec<bool>, Vec<bool>) {
    let n = atoms.len();
    let mut atom_arom = vec![false; n];
    let mut bond_arom = vec![false; bonds.len()];
    if rings.is_empty() {
        return (atom_arom, bond_arom);
    }

    // 結合インデックスの逆引き
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, b) in bonds.iter().enumerate() {
        around[b.a].push(i);
        around[b.b].push(i);
    }
    let bond_index = |u: usize, v: usize| -> Option<usize> {
        let to_v = |&&b: &&usize| bonds[b].a == v || bonds[b].b == v;
        around[u].iter().find(to_v).copied()
    };

    // 環ごとの結合集合 (SSSR 環のうち結合が引けるもの)
    struct RingInfo {
        atom_set: Vec<usize>,
        bond_set: Vec<usize>,
    }
    let mut ring_infos: Vec<RingInfo> = Vec::new();
    for ring in rings {
        let mut bond_set = Vec::new();
        let mut ok = true;
        for k in 0..ring.len() {
            let (u, v) = (ring[k], ring[(k + 1) % ring.len()]);
            match bond_index(u, v) {
                Some(bi) => bond_set.push(bi),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            ring_infos.push(RingInfo {
                atom_set: ring.clone(),
                bond_set,
            });
        }
    }
    if ring_infos.is_empty() {
        return (atom_arom, bond_arom);
    }

    let mut contrib: Vec<Option<(u32, u32)>> = vec![None; n]; // 環の外の原子は使わない
    for &i in ring_infos.iter().flat_map(|r| &r.atom_set) {
        contrib[i] = donation(atoms, bonds, &around[i], i);
    }

    // Hückel 判定: 全原子が候補で π 電子和 ≡ 2 mod 4 (2 電子を含む)。
    // 電子数の決まらない `*` は 1 個まで (RDKit と同じ)。
    let huckel = |atom_set: &[usize]| -> bool {
        let (mut low, mut high) = (0, 0);
        for &i in atom_set {
            let Some((l, h)) = contrib[i] else {
                return false;
            };
            low += l;
            high += h;
        }
        match high - low {
            0 => low % 4 == 2,
            1 => high == 2 || (high >= 6 && (low % 4 == 2 || high % 4 == 2)),
            _ => false,
        }
    };
    // 縮合環系 (RDKit の `applyHuckelToFused`): 環 1 個から始めて、つながった環の
    // 組を小さい順に最大 6 個まで試す。
    // - 縮合とみなすのは結合をちょうど 1 本共有する環どうし。大環に架橋した
    //   ピロール (N を挟む 2 本を共有) は大環と合算しない。NH が 4 つの
    //   ポルフィリン (大環 20 電子) の大環はこのため芳香族にならない
    // - 組の 3 個以上の環に属する原子 (フェナレンの中心) は電子に数えない
    // - 合格した組は周縁結合 (ちょうど 1 つの環に属する結合) とその両端の原子を
    //   マークする。共有結合 (アズレンの縮合結合) と、共有結合しか持たない原子はそのまま
    // - 環系の結合がすべて芳香族になったら打ち切る
    // `*` だけの環は対象にしない
    ring_infos.retain(|r| {
        r.atom_set.iter().all(|&i| contrib[i].is_some())
            && r.atom_set.iter().any(|&i| !is_wildcard(atoms[i].symbol))
    });
    let nr = ring_infos.len();
    let fused = |i: usize, j: usize| {
        let (a, b) = (&ring_infos[i].bond_set, &ring_infos[j].bond_set);
        a.len().max(b.len()) <= MAX_FUSED_RING_SIZE
            && a.iter().filter(|x| b.contains(x)).count() == 1
    };
    let neighbors: Vec<Vec<usize>> = (0..nr)
        .map(|i| (0..nr).filter(|&j| j != i && fused(i, j)).collect())
        .collect();
    let mut seen = vec![false; nr];
    let (mut atom_count, mut bond_count) = (vec![0u8; n], vec![0u8; bonds.len()]);
    let (mut counted, mut rim) = (Vec::new(), Vec::new());
    for start in 0..nr {
        if seen[start] {
            continue;
        }
        // 縮合環系を 1 つ集める
        let mut system = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < system.len() {
            for &j in &neighbors[system[k]] {
                if !std::mem::replace(&mut seen[j], true) {
                    system.push(j);
                }
            }
            k += 1;
        }
        let mut open: Vec<usize> =
            system.iter().flat_map(|&r| ring_infos[r].bond_set.iter().copied()).collect();
        let mut level: std::collections::BTreeSet<Vec<usize>> =
            system.iter().map(|&r| vec![r]).collect();
        for size in 1..=system.len().min(MAX_FUSED_RINGS) {
            for combo in &level {
                for &r in combo {
                    for &a in &ring_infos[r].atom_set {
                        atom_count[a] += 1;
                    }
                    for &b in &ring_infos[r].bond_set {
                        bond_count[b] += 1;
                    }
                }
                // 数えた回数を取り出しながら 0 に戻す
                counted.clear();
                rim.clear();
                for &r in combo {
                    for &a in &ring_infos[r].atom_set {
                        if matches!(std::mem::take(&mut atom_count[a]), 1 | 2) {
                            counted.push(a);
                        }
                    }
                    for &b in &ring_infos[r].bond_set {
                        if std::mem::take(&mut bond_count[b]) == 1 {
                            rim.push(b);
                        }
                    }
                }
                if !huckel(&counted) {
                    continue;
                }
                for &b in &rim {
                    // 三重結合は芳香環の中でも三重結合のまま (RDKit と同じ)
                    if bonds[b].order <= 2.0 {
                        bond_arom[b] = true;
                        atom_arom[bonds[b].a] = true;
                        atom_arom[bonds[b].b] = true;
                    }
                }
                open.retain(|b| !rim.contains(b));
            }
            if open.is_empty() || size == system.len().min(MAX_FUSED_RINGS) {
                break;
            }
            level = level
                .iter()
                .flat_map(|combo| {
                    combo.iter().flat_map(|&r| &neighbors[r]).filter(|j| !combo.contains(j)).map(|&j| {
                        let mut next = combo.clone();
                        next.push(j);
                        next.sort_unstable();
                        next
                    })
                })
                .collect();
        }
    }
    (atom_arom, bond_arom)
}

#[cfg(test)]
mod tests {
    /// 芳香族原子の数。期待値は RDKit。
    #[test]
    fn aromatic_atom_counts_match_rdkit() {
        for (smiles, want) in [
            ("C=C1C=CC(=C)C=C1", 6),                            // p-キノジメタン
            ("C=C1C=CC=C1", 0),                                 // フルベン
            ("O=C1C=CC(=O)C=C1", 0),                            // キノン
            ("C=C1SC2=NC=CN2C1=O", 8),                          // 環外 C=C のチアゾロン
            ("CN1C=CS2=C1C=NC=N2", 0),                          // 原子価超過の S
            ("C1=CC=S(C)C=C1", 0),
            ("C1=CC=C([As]2C=CC=C2)C=C1", 6),                   // As は対象外
            ("C1=CC=[SiH]C=C1", 6),
            ("c1cc[siH]cc1", 6),
            ("B1C=CC=CN1", 0),                                  // 3 配位の B
            ("C1=CC=C2C=CC=C2C=C1", 10),                        // アズレン
            ("C1=CC2=CC=CC3=CC=CC(=C1)[C+]23", 0),              // フェナレニル
            ("CC1=C(O)C(=O)C1=O", 4),                           // スクエア酸 (2 電子)
            ("C1#CC=CC=C1", 6),                                 // ベンザイン
            // 組の共有結合しか持たない原子は芳香族にならない
            ("O=C1C2=C3N4NC=CC4=C2N13", 8),
            ("C1=NN2C=C3C4=CC1=CCN4N3C=N2", 11),
            ("C1=CC2=CC=CC3=NC(=C3)[N+]2=C1", 9),
            // NH が 4 つのポルフィリンの大環は芳香族でない
            ("C1=CC2=CC3=CC=C(N3)C=C3C=CC(N3)=CC3=CC=C(N3)C=C1N2", 20),
        ] {
            let g = crate::graph::build_molecule_graph(smiles).unwrap();
            assert_eq!(g.atoms.iter().filter(|a| a.is_aromatic).count(), want, "{smiles}");
        }
    }

    /// 環内の `*`。(二重結合の数, 芳香族原子の数) の期待値は RDKit。
    #[test]
    fn wildcards_in_aromatic_rings_match_rdkit() {
        for (smiles, doubles, aromatic) in [
            ("c1cc*cc1", 3, 6),
            ("C1=CC=*C=C1", 3, 6),
            ("c1c*cc*1", 3, 6),
            ("c1***cc1", 3, 6),
            ("c1****c1", 3, 6),
            ("c1:*:*:*:*:*:1", 3, 6),
            ("c1cc*c1", 2, 5),           // フラン型: `*` が 2 電子を出す
            ("C1=C*C=C1", 2, 5),
            ("c1*cc[nH]1", 2, 5),        // ピロール型: `*` が二重結合を持つ
            ("Cc1n(C)*:*:*1", 2, 5),
            ("c1ccc2*ccc2c1", 4, 9),
            ("c1ccc2c(c1)*c1ccccc1*2", 6, 12), // 決まらない `*` が 2 個の環は芳香族でない
            ("c1ccc2c(c1)CC*2", 3, 6),
            ("O=c1cc*cc1", 3, 6),
            ("*=C1C=CC=C1", 3, 0),       // `=*` は電子を引かない (フルベンと同じ)
            ("*=C1C=CC(=*)C=C1", 4, 6),
            ("c1cc[*+]cc1", 3, 6),
            ("O=C1N***1", 1, 0),
            ("*1:*:*:C:C:*:1", 2, 0),    // 大文字の C は二重結合を受けない
            ("*1*****1", 0, 0),
            ("C1CC*CC1", 0, 0),
            ("C1=C*C=CC1", 2, 0),
        ] {
            let g = crate::graph::build_molecule_graph(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
            let got = (
                g.kekule_bond_orders.iter().filter(|&&o| o == 2.0).count(),
                g.atoms.iter().filter(|a| a.is_aromatic).count(),
            );
            assert_eq!(got, (doubles, aromatic), "{smiles}");
            let written = crate::canon::to_canonical_smiles(&g);
            let again = crate::graph::build_molecule_graph(&written).unwrap_or_else(|e| panic!("{written}: {e}"));
            assert_eq!(crate::canon::to_canonical_smiles(&again), written, "{smiles}");
        }
        // `*` があっても、割り当てられない環は誤りのまま
        assert!(crate::graph::build_molecule_graph("*c1cccc1").is_err());
    }

    /// 芳香環の中の三重結合は三重結合のまま残り、SMILES を書いて読んでも変わらない。
    /// 期待値 (三重結合と芳香族結合の数) は RDKit。
    #[test]
    fn triple_bonds_in_aromatic_rings_stay_triple() {
        for (smiles, triple, aromatic) in [
            ("C1#CC=CC=C1", 1, 5),
            ("c1ccccc#1", 1, 5),
            ("c1ccc2c(c1)C#CC=C2", 1, 10),
            ("C1#CC=CO1", 1, 4),
            ("C1=CC#CC=CC#CC=C1", 2, 8),
        ] {
            let count = |s: &str| {
                let g = crate::graph::build_molecule_graph(s).unwrap();
                let n = |o: f64| g.bonds.iter().filter(|b| b.bond_order == o).count();
                (n(3.0), n(1.5), g.atoms.len())
            };
            let first = count(smiles);
            assert_eq!((first.0, first.1), (triple, aromatic), "{smiles}");
            let written = crate::canon::to_canonical_smiles(&crate::graph::build_molecule_graph(smiles).unwrap());
            assert_eq!(count(&written), first, "{smiles} -> {written}");
        }
    }
}
