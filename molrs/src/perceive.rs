//! 座標だけの分子 (XYZ) から結合・結合次数・電荷・立体を予測する。
//!
//! 1. **接続**: 共有結合半径の和と距離を比べる ([`connect`])
//! 2. **結合次数と形式電荷**: 「結合長から見た次数とのずれ」と「原子価状態の不自然さ」の
//!    合計が最小になる割当てを、グラフの走査幅に沿った動的計画法で厳密に解く
//!    ([`assign_orders`])。ケクレ構造の行き止まりや貪欲法の取りこぼしは起きない。
//!    全電荷が与えられていれば、それを満たす割当てだけを選ぶ
//! 3. **立体**: 四面体中心と二重結合の向きを座標から読み、`@` と `/` `\` で書く
//!
//! 結果は SMILES で返す。同位体は XYZ に無いので復元できない。

use std::collections::{BTreeMap, HashMap};

use crate::charge_counts::CHARGE_COUNTS;
use crate::conformer::uff::typical_length;
use crate::elements::{covalent_radius, SYMBOLS};
use crate::geometry::Vec3;
use crate::graph::{build_molecule_graph, default_valences, MoleculeGraph};
use crate::stereo::written_stereo;
use crate::xyz::Xyz;

/// 予測された分子。
#[derive(Debug, Clone, PartialEq)]
pub struct Perceived {
    /// 立体つき SMILES
    pub smiles: String,
    /// SMILES に現れる順の、XYZ の原子 idx (暗黙に書いた H は含まない)
    pub atom_order: Vec<usize>,
}

/// 結合予測の失敗。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PerceiveError {
    /// 与えられた全電荷を満たす結合の割当てが無い
    NoAssignment { charge: Option<i32> },
    /// 環が密に絡みすぎて厳密解を求められない
    TooEntangled,
    /// 組み立てた SMILES を読み戻せない
    Unreadable(String),
}

impl std::fmt::Display for PerceiveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PerceiveError::NoAssignment { charge: Some(q) } => {
                write!(f, "no bond assignment gives the total charge {q}")
            }
            PerceiveError::NoAssignment { charge: None } => write!(f, "no valid bond assignment"),
            PerceiveError::TooEntangled => write!(f, "ring system is too entangled"),
            PerceiveError::Unreadable(e) => write!(f, "perceived structure is unreadable: {e}"),
        }
    }
}

impl std::error::Error for PerceiveError {}

/// XYZ から結合を予測し、立体つき SMILES を返す。
pub fn perceive(xyz: &Xyz) -> Result<Perceived, PerceiveError> {
    let edges = connect(xyz);
    let (orders, charges) = assign_orders(xyz, &edges)?;
    let mol = Mol::new(xyz, &edges, &orders, charges);
    mol.to_smiles()
}

fn symbol(z: u8) -> &'static str {
    if z == 0 {
        "*"
    } else {
        SYMBOLS[z as usize - 1]
    }
}

/// 結合の相手の数に上限がある元素。
fn max_neighbors(z: u8) -> usize {
    match z {
        1 => 1,
        6 | 7 => 4,
        8 => 3,
        9 => 1,
        _ => usize::MAX,
    }
}

fn is_metal(z: u8) -> bool {
    matches!(z, 3 | 4 | 11..=13 | 19..=31 | 37..=50 | 55..=84 | 87..)
}

/// 距離から結合の有無を決める。返り値は (i, j, 距離) で i < j。
fn connect(xyz: &Xyz) -> Vec<(usize, usize, f64)> {
    let n = xyz.atoms.len();
    let radius: Vec<f64> = xyz.atoms.iter().map(|&z| covalent_radius(z)).collect();
    let mut nbrs: Vec<Vec<(f64, usize)>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            let sum = radius[i] + radius[j];
            let d = xyz.coords[i].distance(xyz.coords[j]);
            // 結合は 1.10 倍以内、非結合は 1.24 倍以上に分かれる (PubChem 2,000 分子の配座)
            if d < 1.2 * sum {
                nbrs[i].push((d / sum, j));
                nbrs[j].push((d / sum, i));
            }
        }
    }
    let ratio = |i: usize, j: usize, nbrs: &[Vec<(f64, usize)>]| {
        nbrs[i].iter().find(|x| x.1 == j).map(|x| x.0)
    };
    let mut out = Vec::new();
    for i in 0..n {
        for &(r, j) in &nbrs[i] {
            if j < i {
                continue;
            }
            // 小さい環の対角 (B…B, Si…Si, ビシクロ[1.1.1] の橋頭など): 間にもっと
            // しっかりした 2 本の結合を持つ原子があれば、少し長いだけの対は結合ではない
            let bridged = nbrs[i]
                .iter()
                .any(|&(a, k)| k != j && ratio(k, j, &nbrs).is_some_and(|b| a.max(b) + 0.06 < r));
            // C・N・O・F どうしの 1,3 距離は 1.2 倍を超えるので、1.15 倍までは
            // ひずんだ小員環の結合とみなす
            let light = |i: usize| (6..=9).contains(&xyz.atoms[i]);
            let limit = if light(i) && light(j) { 1.15 } else { 1.1 };
            if r > limit && bridged {
                continue;
            }
            out.push((i, j, r));
        }
    }
    // 近い順に採用し、相手の数の上限を守る
    out.sort_by(|a, b| a.2.total_cmp(&b.2));
    let mut deg = vec![0usize; n];
    let mut kept = Vec::new();
    for (i, j, _) in out {
        if deg[i] < max_neighbors(xyz.atoms[i]) && deg[j] < max_neighbors(xyz.atoms[j]) {
            deg[i] += 1;
            deg[j] += 1;
            kept.push((i, j, xyz.coords[i].distance(xyz.coords[j])));
        }
    }
    kept.sort_by_key(|e| (e.0, e.1));
    kept
}

/// 結合長から見た結合次数 (1〜3 の実数)。単・芳香族・二重・三重の代表長を折れ線で結ぶ。
fn apparent_order(za: u8, zb: u8, d: f64) -> f64 {
    let len = |o: f64| typical_length(symbol(za), symbol(zb), o);
    let knots = [
        (1.0, len(1.0)),
        (1.5, len(1.5)),
        (2.0, len(2.0)),
        (3.0, len(3.0)),
    ];
    if d >= knots[0].1 {
        return 1.0;
    }
    let raw = knots
        .windows(2)
        .find(|w| d >= w[1].1 && w[0].1 > w[1].1)
        .map_or(3.0, |w| {
            let ((o1, l1), (o2, l2)) = (w[0], w[1]);
            o2 + (o1 - o2) * (d - l2) / (l1 - l2)
        });
    // 芳香環の中の細かい長短は環のひずみで決まり、ケクレ構造の根拠にならない。
    // 1.25〜1.75 はどれも 1.5 とみなす
    match raw {
        r if r < 1.5 => (2.0 * r - 1.0).min(1.5),
        r if r < 2.0 => (2.0 * r - 2.0).max(1.5),
        r => r,
    }
}

/// 末端の O・S・Se・Te。
fn is_oxo(z: u8, degree: usize) -> bool {
    degree == 1 && matches!(z, 8 | 16 | 34 | 52)
}

/// 末端のオキソ基と短い結合を作り、電荷を非局在化させる中心 (P・S・ハロゲンとその下)。
/// スルホン酸イオンの S–O は 3 本とも約 1.45 Å、リン酸イオンの末端 P–O はどれも約 1.50 Å で、
/// 単結合と書かれる側も二重結合と同じ長さになる。短い結合はどちらの次数の根拠にもせず、
/// 原子価と電荷に決めさせる。
fn is_hypervalent(z: u8) -> bool {
    matches!(z, 15..=17 | 33..=35 | 51..=53)
}

/// 結合次数のずれ 1 あたりの罰則。
const LENGTH_WEIGHT: f64 = 8.0;

/// 原子価状態の罰則を変える局所的な形。
#[derive(Clone, Copy, PartialEq, Eq)]
enum Shape {
    Plain,
    /// 2 配位で曲がっている: 直線になるはずの =X= や −X≡ ではない
    Bent,
    /// 5 員環の中で炭素 2 個に挟まれ、結合が両方とも芳香族の長さ: ピロリドの N⁻。
    /// 隣が N・O・S の環 (フラザン、2H-インダゾール) は中性に書けるので含めない
    Aromatic,
    /// 3 配位の炭素で、3 配位の炭素 2 個以上と単結合の長さで並ぶ: 局在したラジカル
    /// (PubChem は η5-シクロペンタジエニルを `[CH]1[CH][CH][CH][CH]1` と書くことがある)
    AllSingle,
    /// 孤立した Sn・Hg と一緒に居る炭素。PubChem はこの 2 元素のアルキル・アリールだけを
    /// ラジカルで書き (Sn では 97%)、他の金属ではカルバニオンで書く
    Radical,
    /// [`Shape::Radical`] かつ [`Shape::Bent`]
    BentRadical,
}

/// 孤立原子と金属の (形式電荷, 罰則)。PubChem での頻度の、最頻の電荷に対する比の
/// 対数で決める (結合次数の選び方には影響しないよう、最頻の電荷を基準にする)。
/// 数えられていない電荷も、全電荷を合わせるために高い罰則で許す。
fn counted_states(z: u8, v: u8) -> Option<Vec<(i8, f64)>> {
    let row = CHARGE_COUNTS
        .binary_search_by_key(&(z, v), |r| (r.0, r.1))
        .ok()?;
    let counts = CHARGE_COUNTS[row].2;
    let (usual, most) = counts[0];
    Some(
        (-6..=8)
            .map(|q: i8| {
                let cost = match counts.iter().find(|c| c.0 == q) {
                    Some(c) => -0.7 * (c.1 as f64 / most as f64).ln(),
                    None => 9.0 + (q - usual).abs() as f64,
                };
                // 孤立した金属の 0 価の多くは、他の成分も中性に書かれた分子にある。
                // 電荷を受け取れる配位子が居るなら、金属はイオンのほうがずっと多い
                let neutral = v == 0 && q == 0 && is_metal(z);
                (q, 1.0 + cost + if neutral { 1.0 } else { 0.0 })
            })
            .collect(),
    )
}

/// 同じ元素の孤立原子 `n` 個をまとめて、電荷の合計 → (罰則, 電荷 `a` の個数, `a`, 残りの `b`)。
/// PubChem では 95% の分子で同じ金属の電荷が揃っているので、2 種類に分かれるなら罰則を足す。
fn isolated_group(z: u8, n: usize) -> BTreeMap<i32, (f64, usize, i8, i8)> {
    const MIXED: f64 = 2.0;
    let options = states(z, 0, 0, Shape::Plain);
    let mut out: BTreeMap<i32, (f64, usize, i8, i8)> = BTreeMap::new();
    for &(a, ca) in &options {
        for &(b, cb) in &options {
            for k in 1..=n {
                if (a == b) != (k == n) {
                    continue;
                }
                let rest = n - k;
                let q = a as i32 * k as i32 + b as i32 * rest as i32;
                let cost = ca * k as f64 + cb * rest as f64 + if rest > 0 { MIXED } else { 0.0 };
                if out.get(&q).is_none_or(|x| cost < x.0 - 1e-9) {
                    out.insert(q, (cost, k, a, b));
                }
            }
        }
    }
    out
}

/// 原子番号 `z`、結合次数の和 `v` の原子が取り得る (形式電荷, 罰則)。
fn states(z: u8, v: u8, degree: usize, shape: Shape) -> Vec<(i8, f64)> {
    if matches!(shape, Shape::Bent | Shape::BentRadical | Shape::Aromatic) && v >= 4 {
        return states(z, v, degree, Shape::Plain)
            .into_iter()
            .map(|(q, c)| (q, c + 6.0))
            .collect();
    }
    if degree == 0 || is_metal(z) {
        if let Some(s) = counted_states(z, v) {
            return s;
        }
    }
    let table: &[(i8, f64)] = match (z, v) {
        (6, 3) if matches!(shape, Shape::Radical | Shape::BentRadical) => {
            &[(0, 3.0), (-1, 6.0), (1, 6.0)]
        }
        (6, 3) if shape == Shape::AllSingle => &[(0, 2.5), (-1, 4.0), (1, 5.5)],
        (0, _) => &[(0, 0.0)],
        (1, 0) => &[(1, 2.0), (-1, 2.5), (0, 4.0)],
        (1, 1) => &[(0, 0.0)],
        (2 | 10 | 18 | 36 | 54 | 86, _) => &[(0, 0.0)],
        (5, 3) => &[(0, 0.0)],
        (5, 4) => &[(-1, 0.5)],
        (5, 0..=2) => &[(0, 5.0), (-1, 7.0), (1, 7.0)],
        (5, 5..) => &[(0, 8.0), (-1, 9.0)],
        (6, 4) => &[(0, 0.0)],
        (6, 3) => &[(-1, 3.0), (1, 5.5), (0, 6.0)],
        (6, 2) => &[(0, 7.0), (-1, 9.0), (-2, 9.0), (1, 12.0)],
        (6, 0 | 1) => &[(0, 12.0), (-1, 14.0)],
        (6, _) => &[],
        (7, 3) => &[(0, 0.0)],
        (7, 4) => &[(1, 1.5)],
        (7, 2) if shape == Shape::Aromatic => &[(-1, 0.3), (0, 5.0), (1, 9.0)],
        (7, 2) => &[(-1, 2.5), (0, 5.0), (1, 9.0)],
        (7, 1) => &[(-2, 6.0), (0, 8.0), (-1, 8.0)],
        (7, 0) => &[(-3, 5.0), (0, 9.0)],
        (7, 5) => &[(0, 8.0)],
        (8, 2) => &[(0, 0.0)],
        (8, 1) => &[(-1, 1.5), (0, 5.5)],
        (8, 3) => &[(1, 5.4)],
        (8, 0) => &[(-2, 3.0), (0, 8.0)],
        (9, 1) => &[(0, 0.0)],
        (9 | 17 | 35 | 53 | 85, 0) => &[(-1, 1.0), (0, 4.0), (1, 6.0)],
        (17 | 35 | 53 | 85, 1) => &[(0, 0.0)],
        (17 | 35 | 53 | 85, 2) => &[(1, 3.0), (-1, 3.5), (0, 6.0)],
        (17 | 35 | 53 | 85, 3 | 5 | 7) => &[(0, 1.5)],
        (17 | 35 | 53 | 85, 4 | 6) => &[(-1, 4.0), (1, 4.0)],
        (16 | 34 | 52, 2) => &[(0, 0.0)],
        (16 | 34 | 52, 4) => &[(0, 1.0)],
        (16 | 34 | 52, 6) => &[(0, 1.0)],
        (16 | 34 | 52, 1) => &[(-1, 1.5), (0, 5.5)],
        (16 | 34 | 52, 3) => &[(1, 2.5), (-1, 5.0), (0, 6.0)],
        (16 | 34 | 52, 5) => &[(1, 3.5), (-1, 4.0), (0, 6.0)],
        (16 | 34 | 52, 0) => &[(-2, 3.0), (0, 5.0)],
        (15 | 33 | 51 | 83, 3) => &[(0, 0.0), (1, 9.0)],
        (15 | 33 | 51 | 83, 5) => &[(0, 0.0)],
        (15 | 33 | 51 | 83, 4) => &[(1, 1.5), (-1, 5.0), (0, 6.0)],
        (15 | 33 | 51 | 83, 2) => &[(-1, 2.5), (1, 5.0), (0, 5.0)],
        (15 | 33 | 51 | 83, 6) => &[(-1, 2.0)],
        (15 | 33 | 51 | 83, 1) => &[(-2, 5.0), (0, 7.0), (-1, 7.0)],
        (15 | 33 | 51 | 83, 0) => &[(3, 4.0), (0, 5.0), (-3, 5.0), (5, 6.0)],
        (14 | 32, 4) => &[(0, 0.0)],
        (14 | 32, 3) => &[(-1, 4.0), (1, 5.0), (0, 4.0)],
        (14 | 32, 5) => &[(-1, 2.0)],
        (14 | 32, 6) => &[(-2, 3.0)],
        (14 | 32, 0..=2) => &[(0, 5.0), (4, 7.0)],
        // 中性で残るなら、電気陽性なこれらより下の遷移金属 (0 価は 4.2 以下)
        (3 | 11 | 19 | 37 | 55 | 87, 0) => &[(1, 0.5), (0, 5.0)],
        (4 | 12 | 20 | 38 | 56 | 88, 0) => &[(2, 0.5), (0, 5.0)],
        _ => &[],
    };
    if !table.is_empty() || !is_metal(z) {
        return table.to_vec();
    }
    // 金属: よくある酸化数を少しだけ優先し、あとは全電荷に決めさせる。
    // 酸化数がほぼ 1 つしかない元素は強く優先する
    let (usual, stiffness): (i8, f64) = match z {
        3 | 11 | 19 | 37 | 55 | 87 | 47 => (1, 0.5),
        13 | 21 | 39 | 49 | 57..=61 | 64..=69 | 71 => (3, 0.5),
        30 | 48 => (2, 0.5),
        40 | 72 => (4, 0.35),
        31 | 62 | 63 | 70 | 89..=103 | 79 | 24 | 27 | 45 | 77 => (3, 0.15),
        22 | 50 => (4, 0.15),
        _ => (2, 0.15),
    };
    if degree == 0 {
        (0..=8)
            .map(|q| match q {
                // 錯体の中心は 0 価のことも多い
                0 if stiffness < 0.3 => (0, 2.5),
                0 => (0, 4.2),
                // 閉殻でない 1 価・3 価の Zn/Cd/Hg/Sn/Pb はまれ
                _ if q % 2 == 1 && matches!(z, 30 | 48 | 50 | 80 | 82) => (q, 5.0),
                _ => (q, 1.0 + stiffness * ((q - usual) as f64).powi(2)),
            })
            .collect()
    } else {
        (-6..=6)
            .map(|q: i8| {
                let slope = match z {
                    _ if q > 0 => 0.3,
                    // 13 族は −1 (AlH4⁻) までで、−2 は無い
                    13 | 31 | 49 => 2.0,
                    _ => 1.5,
                };
                let q2 = (q as f64).powi(2);
                (q, 1.0 + slope * (q as f64).abs() + 0.05 * q2)
            })
            .collect()
    }
}

/// 動的計画法で同時に開いておける原子の数 (u128 に 4 bit ずつ詰める)。
const MAX_OPEN: usize = 30;
/// 走査の各段で残す状態数の上限。
const MAX_STATES: usize = 20_000;
/// 最良の状態からこれ以上悪い状態は捨てる。
const COST_MARGIN: f64 = 60.0;

#[derive(Clone, Copy)]
enum Choice {
    Start,
    Order { edge: usize, order: u8 },
    Charge { atom: usize, charge: i8 },
}

/// 各結合の次数と各原子の形式電荷を決める。
fn assign_orders(
    xyz: &Xyz,
    edges: &[(usize, usize, f64)],
) -> Result<(Vec<u8>, Vec<i8>), PerceiveError> {
    let n = xyz.atoms.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (e, &(i, j, _)) in edges.iter().enumerate() {
        adj[i].push((j, e));
        adj[j].push((i, e));
    }
    // 結合ごとの (次数, 罰則)
    let options: Vec<Vec<(u8, f64)>> = edges
        .iter()
        .map(|&(i, j, d)| {
            let (a, b) = (xyz.atoms[i], xyz.atoms[j]);
            if [a, b].iter().any(|&z| z == 1 || z == 9) {
                return vec![(1, 0.0)];
            }
            // オキソ基との共鳴 (l: 中心の相手)。単・二重それぞれの追加の罰則を決める
            let mut s = apparent_order(a, b, d);
            let mut extra = [0.0; 2];
            for (x, l) in [(i, j), (j, i)] {
                let z = xyz.atoms[l];
                if !is_hypervalent(xyz.atoms[x]) {
                    continue;
                }
                if is_oxo(z, adj[l].len()) {
                    s = s.min(1.5);
                    // S=P-[O-] は O=P-[S-] の 18 倍ある。S=P-[S-] が S=[P-]=S に負けない大きさにする
                    extra[0] = if z == 8 { 0.0 } else { 0.3 };
                } else if matches!(z, 6 | 7)
                    && adj[x]
                        .iter()
                        .any(|y| is_oxo(xyz.atoms[y.0], adj[y.0].len()))
                {
                    // [N-]S(=O)=O は N=S(=O)[O-] の 30 倍以上ある
                    if z == 7 {
                        s = s.min(1.5);
                    }
                    extra[1] = 3.0;
                }
            }
            (1..=3u8)
                .map(|o| (o, (s - o as f64).abs()))
                .filter(|x| x.1 < 1.6)
                .map(|(o, off)| {
                    let more = extra.get(o as usize - 1).unwrap_or(&0.0);
                    (o, LENGTH_WEIGHT * off * off + more)
                })
                .collect()
        })
        .collect();

    // a の隣 x, y の先どうしが結合していれば 5 員環
    let in_five_ring = |a: usize, x: usize, y: usize| {
        adj[x].iter().any(|&(p, _)| {
            p != a
                && adj[p]
                    .iter()
                    .any(|&(q, _)| q != x && adj[y].iter().any(|r| r.0 == q && q != a))
        })
    };
    let radicals = (0..n).any(|a| adj[a].is_empty() && matches!(xyz.atoms[a], 50 | 80));
    let shapes: Vec<Shape> = (0..n)
        .map(|a| match adj[a][..] {
            [(x, e), (y, f)] => {
                let to = |b: usize| (xyz.coords[b] - xyz.coords[a]).normalized();
                let cos = to(x).zip(to(y)).map_or(-1.0, |(u, v)| u.dot(v));
                let mid = |b: usize, e: usize| {
                    apparent_order(xyz.atoms[a], xyz.atoms[b], edges[e].2) == 1.5
                };
                if cos <= -0.85 {
                    Shape::Plain
                } else if xyz.atoms[x] == 6
                    && xyz.atoms[y] == 6
                    && mid(x, e)
                    && mid(y, f)
                    && in_five_ring(a, x, y)
                {
                    Shape::Aromatic
                } else if radicals && xyz.atoms[a] == 6 {
                    Shape::BentRadical
                } else {
                    Shape::Bent
                }
            }
            [_, _, _] if xyz.atoms[a] == 6 => {
                let carbons = || {
                    adj[a]
                        .iter()
                        .filter(|x| xyz.atoms[x.0] == 6 && adj[x.0].len() == 3)
                };
                let single =
                    |&(b, e): &(usize, usize)| apparent_order(6, xyz.atoms[b], edges[e].2) < 1.2;
                if carbons().count() >= 2
                    && adj[a].iter().filter(|x| xyz.atoms[x.0] != 1).all(single)
                {
                    Shape::AllSingle
                } else if radicals {
                    Shape::Radical
                } else {
                    Shape::Plain
                }
            }
            _ => Shape::Plain,
        })
        .collect();

    // 成分ごとに「電荷 → (罰則, 選択の履歴)」を求め、全電荷で組み合わせる
    let mut seen = vec![false; n];
    let mut log: Vec<(usize, Choice)> = vec![(0, Choice::Start)];
    let mut total: BTreeMap<i32, (f64, Vec<usize>)> = BTreeMap::from([(0, (0.0, Vec::new()))]);
    let mut isolated: BTreeMap<u8, Vec<usize>> = BTreeMap::new();
    for a in (0..n).filter(|&a| adj[a].is_empty()) {
        isolated.entry(xyz.atoms[a]).or_default().push(a);
        seen[a] = true;
    }
    let mut parts: Vec<BTreeMap<i32, (f64, usize)>> = Vec::new();
    for (z, atoms) in isolated {
        let part = isolated_group(z, atoms.len())
            .into_iter()
            .map(|(q, (cost, k, a, b))| {
                let mut at = 0;
                for (i, &atom) in atoms.iter().enumerate() {
                    let charge = if i < k { a } else { b };
                    log.push((at, Choice::Charge { atom, charge }));
                    at = log.len() - 1;
                }
                (q, (cost, at))
            })
            .collect();
        parts.push(part);
    }
    for start in 0..n {
        if seen[start] {
            continue;
        }
        parts.push(solve_component(
            xyz, &adj, &options, &shapes, start, &mut seen, &mut log,
        )?);
    }
    for part in &parts {
        let mut next: BTreeMap<i32, (f64, Vec<usize>)> = BTreeMap::new();
        for (q0, (c0, h0)) in &total {
            for (&q1, &(c1, h1)) in part {
                let (q, c) = (q0 + q1, c0 + c1);
                if next.get(&q).is_none_or(|x| c < x.0 - 1e-9) {
                    let mut h = h0.clone();
                    h.push(h1);
                    next.insert(q, (c, h));
                }
            }
        }
        total = next;
    }
    let best = match xyz.charge {
        Some(q) => total.remove(&q),
        None => total
            .into_iter()
            .min_by(|a, b| {
                let cost = |x: &(i32, (f64, Vec<usize>))| x.1 .0 + 0.5 * x.0.abs() as f64;
                cost(a).total_cmp(&cost(b))
            })
            .map(|x| x.1),
    };
    let (_, heads) = best.ok_or(PerceiveError::NoAssignment { charge: xyz.charge })?;
    let mut orders = vec![1u8; edges.len()];
    let mut charges = vec![0i8; n];
    for mut at in heads {
        while at != 0 {
            let (prev, choice) = log[at];
            match choice {
                Choice::Start => {}
                Choice::Order { edge, order } => orders[edge] = order,
                Choice::Charge { atom, charge } => charges[atom] = charge,
            }
            at = prev;
        }
    }
    Ok((orders, charges))
}

/// 走査中の状態: (開いている原子ごとの結合次数の和, ここまでの電荷) → (罰則, 履歴)。
type Layer = BTreeMap<(u128, i32), (f64, usize)>;

fn relax(layer: &mut Layer, key: (u128, i32), cost: f64, at: usize) {
    let slot = layer.entry(key).or_insert((f64::INFINITY, 0));
    if cost < slot.0 - 1e-9 {
        *slot = (cost, at);
    }
}

fn solve_component(
    xyz: &Xyz,
    adj: &[Vec<(usize, usize)>],
    options: &[Vec<(u8, f64)>],
    shapes: &[Shape],
    start: usize,
    seen: &mut [bool],
    log: &mut Vec<(usize, Choice)>,
) -> Result<BTreeMap<i32, (f64, usize)>, PerceiveError> {
    let mut slot_of: HashMap<usize, usize> = HashMap::new();
    let mut free: Vec<usize> = (0..MAX_OPEN).rev().collect();
    // まだ閉じていない原子 (古い順) と、それぞれの未処理の隣接数
    let mut open: Vec<usize> = Vec::new();
    let mut pending: HashMap<usize, usize> = HashMap::new();
    let mut layer: Layer = BTreeMap::from([((0, 0), (0.0, 0))]);
    let mut next = Some(start);
    while let Some(v) = next {
        seen[v] = true;
        let slot = free.pop().ok_or(PerceiveError::TooEntangled)?;
        slot_of.insert(v, slot);
        open.push(v);
        pending.insert(v, adj[v].iter().filter(|x| !seen[x.0]).count());
        let get = |key: u128, s: usize| (key >> (4 * s)) as u8 & 15;

        for &(u, e) in &adj[v] {
            let Some(&su) = slot_of.get(&u) else { continue };
            *pending.get_mut(&u).expect("open atom") -= 1;
            let mut out = Layer::new();
            for (&(key, q), &(cost, at)) in &layer {
                for &(order, c) in &options[e] {
                    if get(key, su) + order > 15 || get(key, slot) + order > 15 {
                        continue;
                    }
                    let k = key + ((order as u128) << (4 * su)) + ((order as u128) << (4 * slot));
                    let at = if options[e].len() > 1 {
                        log.push((at, Choice::Order { edge: e, order }));
                        log.len() - 1
                    } else {
                        at
                    };
                    relax(&mut out, (k, q), cost + c, at);
                }
            }
            layer = out;
        }
        // 隣接が全て済んだ原子の原子価状態を決めて閉じる
        let done: Vec<usize> = open.iter().copied().filter(|a| pending[a] == 0).collect();
        for a in done {
            let s = slot_of.remove(&a).expect("open atom");
            open.retain(|&x| x != a);
            let mut out = Layer::new();
            for (&(key, q), &(cost, at)) in &layer {
                let v = get(key, s);
                for (charge, c) in states(xyz.atoms[a], v, adj[a].len(), shapes[a]) {
                    let at = if charge != 0 {
                        log.push((at, Choice::Charge { atom: a, charge }));
                        log.len() - 1
                    } else {
                        at
                    };
                    let k = key & !(15u128 << (4 * s));
                    relax(&mut out, (k, q + charge as i32), cost + c, at);
                }
            }
            layer = out;
            free.push(s);
        }
        prune(&mut layer);

        // 次は、開いている原子が増えにくい隣を選ぶ
        next = open
            .iter()
            .flat_map(|&a| adj[a].iter().map(|x| x.0))
            .filter(|&x| !seen[x])
            .min_by_key(|&x| {
                let opens = adj[x].iter().any(|y| !seen[y.0] && y.0 != x) as isize;
                let closes = adj[x]
                    .iter()
                    .filter(|y| pending.get(&y.0) == Some(&1) && slot_of.contains_key(&y.0))
                    .count() as isize;
                opens - closes
            });
    }
    Ok(layer.into_iter().map(|((_, q), v)| (q, v)).collect())
}

fn prune(layer: &mut Layer) {
    let best = layer.values().map(|v| v.0).fold(f64::INFINITY, f64::min);
    layer.retain(|_, v| v.0 <= best + COST_MARGIN);
    if layer.len() > MAX_STATES {
        let mut costs: Vec<f64> = layer.values().map(|v| v.0).collect();
        costs.sort_by(f64::total_cmp);
        let limit = costs[MAX_STATES];
        layer.retain(|_, v| v.0 < limit);
    }
}

/// 結合次数まで決まった分子。
struct Mol<'a> {
    xyz: &'a Xyz,
    charges: Vec<i8>,
    /// 原子 → (隣接原子, 次数)
    adj: Vec<Vec<(usize, u8)>>,
}

/// SMILES に書く立体。
#[derive(Default, Clone)]
struct Marks {
    /// 中心 → `@@` で書くか
    centers: BTreeMap<usize, bool>,
    /// i−j=k−l と、i と l が同じ側か
    bonds: Vec<([usize; 4], bool)>,
}

impl<'a> Mol<'a> {
    fn new(
        xyz: &'a Xyz,
        edges: &[(usize, usize, f64)],
        orders: &[u8],
        charges: Vec<i8>,
    ) -> Mol<'a> {
        let mut adj = vec![Vec::new(); xyz.atoms.len()];
        for (&(i, j, _), &o) in edges.iter().zip(orders) {
            adj[i].push((j, o));
            adj[j].push((i, o));
        }
        Mol { xyz, charges, adj }
    }

    fn is_h(&self, a: usize) -> bool {
        self.xyz.atoms[a] == 1
    }

    /// 相手の原子の中に書き込める H か (H+ や架橋 H は独立した原子として書く)。
    fn is_implicit_h(&self, a: usize) -> bool {
        // H2 は `[HH]` と書く
        self.is_h(a) && matches!(self.adj[a][..], [(x, _)] if !self.is_h(x) || x < a)
    }

    fn to_smiles(&self) -> Result<Perceived, PerceiveError> {
        let build = |s: &str| {
            build_molecule_graph(s).map_err(|e| PerceiveError::Unreadable(format!("{s}: {e}")))
        };
        let (plain, order) = self.write(&Marks::default());
        let g = build(&plain)?;
        let mut marks = self.find_stereo(&g, &order);
        if marks.centers.is_empty() && marks.bonds.is_empty() {
            return Ok(Perceived {
                smiles: plain,
                atom_order: order,
            });
        }
        // いったん全ての中心を `@` で書き、読み手の解釈と座標が食い違う中心を `@@` に直す。
        // 環閉じや孤立電子対の並び順の規則を二重に実装しないで済む。
        let (smiles, order) = self.write(&marks);
        let g = build(&smiles)?;
        let from_graph = graph_to_xyz(&g, &order);
        for (c, quad, positive) in written_stereo(&g).centers {
            let center = from_graph[c].expect("a written atom");
            let points = quad.map(|a| match from_graph.get(a).copied().flatten() {
                Some(x) => x,
                None => self.the_h(center).expect("the implicit H"),
            });
            marks
                .centers
                .insert(center, (self.volume(&points) > 0.0) != positive);
        }
        let (smiles, atom_order) = self.write(&marks);
        build(&smiles)?;
        Ok(Perceived { smiles, atom_order })
    }

    fn the_h(&self, a: usize) -> Option<usize> {
        self.adj[a].iter().map(|x| x.0).find(|&x| self.is_h(x))
    }

    fn volume(&self, q: &[usize; 4]) -> f64 {
        let [a, b, c, d] = q.map(|i| self.xyz.coords[i]);
        (a - d).dot((b - d).cross(c - d))
    }

    /// i と l が結合 j=k の同じ側なら正。
    fn same_side(&self, [i, j, k, l]: [usize; 4]) -> f64 {
        let p = |a: usize| self.xyz.coords[a];
        let axis = (p(k) - p(j)).normalized().unwrap_or(Vec3::ZERO);
        let off = |v: Vec3| {
            let w = v - axis * v.dot(axis);
            w.normalized().unwrap_or(Vec3::ZERO)
        };
        off(p(i) - p(j)).dot(off(p(l) - p(k)))
    }

    /// 立体中心と立体のある二重結合を探す。`g` は立体なしの SMILES から作ったグラフ
    /// (環と芳香族の情報に使う)。中心の向きはまだ決めない。
    fn find_stereo(&self, g: &MoleculeGraph, order: &[usize]) -> Marks {
        let n = self.adj.len();
        let from_graph = graph_to_xyz(g, order);
        let rings: Vec<Vec<usize>> = g
            .ring_atom_sets
            .iter()
            .map(|r| r.iter().filter_map(|&a| from_graph[a]).collect())
            .collect();
        let mut aromatic = vec![false; n];
        for (a, x) in g.atoms.iter().zip(&from_graph) {
            if let Some(x) = x {
                aromatic[*x] = a.is_aromatic;
            }
        }
        let share_ring = |a: usize, b: usize| {
            rings
                .iter()
                .filter(|r| r.contains(&a) && r.contains(&b))
                .map(|r| r.len())
                .min()
        };
        let ring_bonds = |a: usize| {
            self.adj[a]
                .iter()
                .filter(|x| share_ring(a, x.0).is_some())
                .count()
        };

        // 四面体になり得る原子
        let centers: Vec<usize> = (0..n)
            .filter(|&a| {
                let nbrs = &self.adj[a];
                let hs = nbrs.iter().filter(|x| self.is_h(x.0)).count();
                if hs > 1 || aromatic[a] {
                    return false;
                }
                match (self.xyz.atoms[a], nbrs.len()) {
                    (6 | 14 | 32 | 5 | 15 | 16 | 33 | 34 | 50, 4) => true,
                    (7, 4) => hs == 0 || ring_bonds(a) >= 3,
                    (15 | 16 | 33 | 34 | 52, 3) => true,
                    (7, 3) => {
                        ring_bonds(a) >= 3 || rings.iter().any(|r| r.len() == 3 && r.contains(&a))
                    }
                    _ => false,
                }
            })
            .collect();
        // 二重結合になり得る (j, k)
        let doubles: Vec<(usize, usize)> = (0..n)
            .flat_map(|j| self.adj[j].iter().map(move |&(k, o)| (j, k, o)))
            .filter(|&(j, k, o)| {
                let end = |a: usize| {
                    let nbrs = &self.adj[a];
                    nbrs.iter().filter(|x| x.1 > 1).count() == 1
                        && match self.xyz.atoms[a] {
                            6 => nbrs.len() == 3,
                            7 => nbrs.len() == 2 || nbrs.len() == 3,
                            16 | 34 => nbrs.len() == 3,
                            _ => false,
                        }
                };
                j < k
                    && o == 2
                    && end(j)
                    && end(k)
                    && !(aromatic[j] && aromatic[k] && share_ring(j, k).is_some())
                    && share_ring(j, k).is_none_or(|m| m >= 8)
            })
            .map(|(j, k, _)| (j, k))
            .collect();

        // 対称性の類。立体を見つけるたびに向きを不変量へ足し、
        // 立体だけが違う置換基 (擬不斉中心など) も区別する
        // (元素, 隣接数, 電荷・多重結合・二重結合の向き, 中心の向き)。
        // 芳香環の電荷と二重結合の置き場所は書き方次第なので数えない
        let mut label: Vec<(u8, usize, usize, i8)> = (0..n)
            .map(|a| {
                let most = self.adj[a].iter().map(|x| x.1).max().unwrap_or(0) as usize;
                let local = if aromatic[a] {
                    0
                } else {
                    1000 * (self.charges[a] + 9) as usize + 100 * most
                };
                (self.xyz.atoms[a], self.adj[a].len(), local, 0)
            })
            .collect();
        let mut marks = Marks::default();
        loop {
            let class = self.refine(&label);
            let before = marks.centers.len() + marks.bonds.len();
            for &c in &centers {
                if marks.centers.contains_key(&c) {
                    continue;
                }
                let mut quad: Vec<usize> = self.adj[c].iter().map(|x| x.0).collect();
                quad.sort_by_key(|&x| std::cmp::Reverse(class[x]));
                if quad.windows(2).any(|w| class[w[0]] == class[w[1]]) {
                    continue;
                }
                let quad = [quad[0], quad[1], quad[2], *quad.get(3).unwrap_or(&c)];
                marks.centers.insert(c, false);
                label[c].3 = if self.volume(&quad) > 0.0 { 1 } else { -1 };
            }
            for &(j, k) in &doubles {
                if marks.bonds.iter().any(|b| (b.0[1], b.0[2]) == (j, k)) {
                    continue;
                }
                let top = |a: usize, other: usize| {
                    let mut s: Vec<usize> = self.adj[a]
                        .iter()
                        .map(|x| x.0)
                        .filter(|&x| x != other)
                        .collect();
                    s.sort_by_key(|&x| std::cmp::Reverse(class[x]));
                    (s.len() == 1 || class[s[0]] != class[s[1]]).then_some(s[0])
                };
                if let (Some(i), Some(l)) = (top(j, k), top(k, j)) {
                    let quad = [i, j, k, l];
                    let cis = self.same_side(quad) > 0.0;
                    marks.bonds.push((quad, cis));
                    let v = if cis { 1 } else { 2 };
                    label[j].2 += v;
                    label[k].2 += v;
                }
            }
            if marks.centers.len() + marks.bonds.len() == before {
                // 1,4-二置換シクロヘキサンのように、環の両腕が同じ中心が
                // 同じ環に 2 つ以上あれば互いの向きに意味がある
                let tied: Vec<usize> = centers
                    .iter()
                    .copied()
                    .filter(|c| !marks.centers.contains_key(c))
                    .filter(|&c| {
                        let s: Vec<usize> = self.adj[c].iter().map(|x| x.0).collect();
                        (0..s.len()).all(|a| {
                            (0..a).all(|b| {
                                class[s[a]] != class[s[b]]
                                    || rings.iter().any(|r| {
                                        r.contains(&c) && r.contains(&s[a]) && r.contains(&s[b])
                                    })
                            })
                        })
                    })
                    .collect();
                for &c in &tied {
                    let partner = |x: &usize| *x != c && share_ring(c, *x).is_some();
                    if tied.iter().any(partner) {
                        marks.centers.insert(c, false);
                    }
                }
                return marks;
            }
        }
    }

    /// 隣接の類で反復精緻化した対称性の類 (大きい原子番号ほど大きい)。
    fn refine(&self, label: &[(u8, usize, usize, i8)]) -> Vec<usize> {
        fn rank<T: Ord>(keys: &[T]) -> (Vec<usize>, usize) {
            let mut idx: Vec<usize> = (0..keys.len()).collect();
            idx.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
            let mut out = vec![0; keys.len()];
            let mut r = 0;
            for w in 0..idx.len() {
                if w > 0 && keys[idx[w]] != keys[idx[w - 1]] {
                    r += 1;
                }
                out[idx[w]] = r;
            }
            (out, r + 1)
        }
        let (mut class, mut count) = rank(label);
        loop {
            let keys: Vec<(usize, Vec<usize>)> = (0..class.len())
                .map(|a| {
                    let mut s: Vec<usize> = self.adj[a].iter().map(|x| class[x.0]).collect();
                    s.sort_unstable();
                    (class[a], s)
                })
                .collect();
            let (next, c) = rank(&keys);
            if c == count {
                return class;
            }
            (class, count) = (next, c);
        }
    }

    /// SMILES を書く。返り値は (SMILES, 書いた順の原子 idx)。
    fn write(&self, marks: &Marks) -> (String, Vec<usize>) {
        let n = self.adj.len();
        // `[H]/N=C` のように向きの基準になる H は独立した原子として書く
        let mut explicit = vec![false; n];
        for (q, _) in &marks.bonds {
            explicit[q[0]] = true;
            explicit[q[3]] = true;
        }
        let written: Vec<bool> = (0..n)
            .map(|a| explicit[a] || !self.is_implicit_h(a))
            .collect();

        // 深さ優先の木を先に作り、環閉じ結合を数える
        let mut order = Vec::new();
        let mut rank = vec![usize::MAX; n];
        let mut children: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut roots = Vec::new();
        for start in 0..n {
            if !written[start] || self.is_implicit_h(start) || rank[start] != usize::MAX {
                continue;
            }
            roots.push(start);
            let mut stack = vec![(start, usize::MAX)];
            while let Some((a, parent)) = stack.pop() {
                if rank[a] != usize::MAX {
                    continue;
                }
                rank[a] = order.len();
                order.push(a);
                if parent != usize::MAX {
                    children[parent].push(a);
                }
                for &(b, _) in self.adj[a].iter().rev() {
                    if written[b] && rank[b] == usize::MAX {
                        stack.push((b, a));
                    }
                }
            }
        }
        let mut closures: Vec<Vec<usize>> = vec![Vec::new(); n];
        for a in 0..n {
            for &(b, _) in &self.adj[a] {
                let tree = children[a].contains(&b) || children[b].contains(&a);
                if written[a] && written[b] && !tree {
                    closures[a].push(b);
                }
            }
            closures[a].sort_by_key(|&b| rank[b]);
        }

        let dirs = self.directions(marks, &rank);
        let bond = |a: usize, b: usize| -> &'static str {
            let o = self.adj[a].iter().find(|x| x.0 == b).map_or(1, |x| x.1);
            match (o, dirs.get(&(a, b))) {
                (2, _) => "=",
                (3, _) => "#",
                (_, Some(true)) => "/",
                (_, Some(false)) => "\\",
                _ => "",
            }
        };

        let mut out = String::new();
        let mut digits: HashMap<(usize, usize), usize> = HashMap::new();
        let mut used: Vec<bool> = vec![true];
        enum Step {
            Atom(usize, usize),
            Text(&'static str),
        }
        for (i, &root) in roots.iter().enumerate() {
            if i > 0 {
                out.push('.');
            }
            let mut stack = vec![Step::Atom(root, usize::MAX)];
            while let Some(step) = stack.pop() {
                let (a, parent) = match step {
                    Step::Text(t) => {
                        out.push_str(t);
                        continue;
                    }
                    Step::Atom(a, parent) => (a, parent),
                };
                if parent != usize::MAX {
                    out.push_str(bond(parent, a));
                }
                let hs = self.adj[a].iter().filter(|x| !written[x.0]).count();
                out.push_str(&self.atom_text(a, hs, marks.centers.get(&a).copied()));
                // 先に開いた環を閉じてから新しい環を開く
                let mut freed = Vec::new();
                for &b in &closures[a] {
                    let key = (a.min(b), a.max(b));
                    let d = match digits.remove(&key) {
                        Some(d) => {
                            freed.push(d);
                            d
                        }
                        None => {
                            let d = used.iter().position(|u| !u).unwrap_or(used.len());
                            if d == used.len() {
                                used.push(true);
                            }
                            used[d] = true;
                            digits.insert(key, d);
                            out.push_str(bond(a, b));
                            d
                        }
                    };
                    if d < 10 {
                        out.push_str(&d.to_string());
                    } else {
                        out.push_str(&format!("%{d:02}"));
                    }
                }
                for d in freed {
                    used[d] = false;
                }
                for (k, &c) in children[a].iter().enumerate().rev() {
                    let last = k + 1 == children[a].len();
                    if !last {
                        stack.push(Step::Text(")"));
                    }
                    stack.push(Step::Atom(c, a));
                    if !last {
                        stack.push(Step::Text("("));
                    }
                }
            }
        }
        (out, order)
    }

    fn atom_text(&self, a: usize, hs: usize, mark: Option<bool>) -> String {
        let z = self.xyz.atoms[a];
        let sym = symbol(z);
        let q = self.charges[a];
        let v: usize = self.adj[a].iter().map(|x| x.1 as usize).sum();
        let organic = matches!(z, 5..=9 | 15..=17 | 35 | 53);
        let implicit_ok = organic
            && default_valences(sym)
                .iter()
                .find(|&&d| d as usize >= v - hs)
                .is_some_and(|&d| d as usize == v);
        if q == 0 && mark.is_none() && implicit_ok {
            return sym.to_string();
        }
        let mut s = format!("[{sym}");
        match mark {
            Some(true) => s.push_str("@@"),
            Some(false) => s.push('@'),
            None => {}
        }
        match hs {
            0 => {}
            1 => s.push('H'),
            _ => s.push_str(&format!("H{hs}")),
        }
        match q {
            0 => {}
            1 => s.push('+'),
            -1 => s.push('-'),
            _ => s.push_str(&format!("{q:+}")),
        }
        s.push(']');
        s
    }

    /// 二重結合の立体を表す `/` (true) と `\` (false)。キーは書かれる向きの (前, 後)。
    fn directions(&self, marks: &Marks, rank: &[usize]) -> HashMap<(usize, usize), bool> {
        // 単結合 (前, 後) の向きを変数とし、「等しい/逆」の制約で連結な組ごとに決める
        let var = |x: usize, y: usize| {
            // 環閉じも木の結合も、先に書かれる原子から見た向きで書く
            if rank[x] < rank[y] {
                ((x, y), false)
            } else {
                ((y, x), true)
            }
        };
        type Key = (usize, usize);
        let mut links: BTreeMap<Key, Vec<(Key, bool)>> = BTreeMap::new();
        let mut link = |a: (Key, bool), b: (Key, bool), differ: bool| {
            let d = a.1 ^ b.1 ^ differ;
            links.entry(a.0).or_default().push((b.0, d));
            links.entry(b.0).or_default().push((a.0, d));
        };
        for &([i, j, k, l], cis) in &marks.bonds {
            link(var(j, i), var(k, l), !cis);
        }
        // 同じ端に付く 2 本とも向きを持つなら、互いに反対側
        for &([i, j, k, l], _) in &marks.bonds {
            for (a, r, other) in [(j, i, k), (k, l, j)] {
                for &(x, _) in &self.adj[a] {
                    if x != r && x != other && rank[x] != usize::MAX {
                        link(var(a, r), var(a, x), true);
                    }
                }
            }
        }
        let mut dirs: HashMap<Key, bool> = HashMap::new();
        for &start in links.keys() {
            if dirs.contains_key(&start) {
                continue;
            }
            dirs.insert(start, true);
            let mut stack = vec![start];
            while let Some(a) = stack.pop() {
                for &(b, differ) in &links[&a] {
                    if !dirs.contains_key(&b) {
                        dirs.insert(b, dirs[&a] ^ differ);
                        stack.push(b);
                    }
                }
            }
        }
        dirs
    }
}

/// グラフの原子 idx → XYZ の原子 idx (付加 H は None)。
fn graph_to_xyz(g: &MoleculeGraph, order: &[usize]) -> Vec<Option<usize>> {
    let mut out = vec![None; g.atoms.len()];
    for (p, gi) in g.parser_to_graph.iter().enumerate() {
        if let Some(gi) = gi {
            out[*gi] = Some(order[p]);
        }
    }
    out
}
