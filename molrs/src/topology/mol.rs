//! 指数計算用の分子グラフ表現と基本行列。

use super::data;
use super::linalg::{sym_eigen, Eigen, Matrix};
use crate::graph::MoleculeGraph;
use std::cell::OnceCell;
use std::collections::VecDeque;

/// 結合 (`order` は芳香族 = 1.5、`kekule` はケクレ形の次数)。
#[derive(Debug, Clone, Copy)]
pub(super) struct TBond {
    pub a: usize,
    pub b: usize,
    pub order: f64,
    pub kekule: f64,
}

/// 指数計算用グラフ。水素省略グラフと全原子グラフの両方をこの型で表す。
pub(super) struct TopoGraph {
    pub n: usize,
    pub z: Vec<u8>,
    pub charge: Vec<i32>,
    /// 結合している H の総数 (グラフの頂点かどうかを問わない)
    pub hs: Vec<usize>,
    pub aromatic: Vec<bool>,
    pub in_ring: Vec<bool>,
    pub bonds: Vec<TBond>,
    /// 原子 → (隣接原子, 結合 idx)
    pub adj: Vec<Vec<(usize, usize)>>,
    /// 対称化 SSSR の環数
    pub n_rings: usize,
    pub connected: bool,
    dist: OnceCell<Matrix>,
    adj_eigen: OnceCell<Eigen>,
}

impl TopoGraph {
    /// `explicit_h = false` なら、非水素原子に 1 本だけ結合した H を頂点から外す。
    /// 同位体標識 (`[2H]`) は区別しない: 位相指数は同位体に依存すべきでないため。
    /// `[H][H]` や `[H+]`、架橋 H はそのまま頂点として残る。
    pub fn new(g: &MoleculeGraph, explicit_h: bool) -> TopoGraph {
        let total = g.atoms.len();
        let is_h = |i: usize| g.atoms[i].atomic_num == 1;
        let mut map = vec![usize::MAX; total];
        let mut kept = Vec::new();
        for (i, slot) in map.iter_mut().enumerate() {
            let nb = &g.adjacency[i];
            if explicit_h || !(is_h(i) && nb.len() == 1 && !is_h(nb[0])) {
                *slot = kept.len();
                kept.push(i);
            }
        }
        let n = kept.len();
        let mut bonds = Vec::new();
        let mut adj = vec![Vec::new(); n];
        for (b, &kekule) in g.bonds.iter().zip(&g.kekule_bond_orders) {
            let (a, c) = (map[b.begin_idx], map[b.end_idx]);
            if a == usize::MAX || c == usize::MAX {
                continue;
            }
            adj[a].push((c, bonds.len()));
            adj[c].push((a, bonds.len()));
            bonds.push(TBond {
                a,
                b: c,
                order: b.bond_order,
                kekule,
            });
        }
        let connected = n > 0 && bfs(&adj, 0).iter().all(|d| d.is_finite());
        TopoGraph {
            n,
            z: kept.iter().map(|&i| g.atoms[i].atomic_num).collect(),
            charge: kept
                .iter()
                .map(|&i| g.atoms[i].formal_charge as i32)
                .collect(),
            hs: kept
                .iter()
                .map(|&i| g.adjacency[i].iter().filter(|&&j| is_h(j)).count())
                .collect(),
            aromatic: kept.iter().map(|&i| g.atoms[i].is_aromatic).collect(),
            in_ring: kept.iter().map(|&i| g.atoms[i].in_ring).collect(),
            bonds,
            adj,
            n_rings: g.ring_atom_sets.len(),
            connected,
            dist: OnceCell::new(),
            adj_eigen: OnceCell::new(),
        }
    }

    pub fn m(&self) -> usize {
        self.bonds.len()
    }

    pub fn degree(&self, i: usize) -> usize {
        self.adj[i].len()
    }

    pub fn degrees(&self) -> Vec<f64> {
        self.adj.iter().map(|a| a.len() as f64).collect()
    }

    /// 位相距離行列 (非連結対は無限大)。
    pub fn dist(&self) -> &Matrix {
        self.dist.get_or_init(|| {
            let mut m = Matrix::zeros(self.n);
            for i in 0..self.n {
                m.row_mut(i).copy_from_slice(&bfs(&self.adj, i));
            }
            m
        })
    }

    /// 隣接行列。
    pub fn adjacency_matrix(&self) -> Matrix {
        let mut m = Matrix::zeros(self.n);
        for b in &self.bonds {
            m.set_sym(b.a, b.b, 1.0);
        }
        m
    }

    /// 隣接行列の固有分解 (複数の族で共有)。
    pub fn adj_eigen(&self) -> &Eigen {
        self.adj_eigen
            .get_or_init(|| sym_eigen(&self.adjacency_matrix()))
    }

    /// 結合ごとの重み (正) を使った最短距離行列 (非連結対は無限大)。
    /// 重みに NaN があれば全体が NaN。
    pub fn weighted_dist(&self, weight: impl Fn(&TBond) -> f64) -> Matrix {
        let w: Vec<f64> = self.bonds.iter().map(weight).collect();
        if w.iter().any(|x| x.is_nan()) {
            return Matrix::filled(self.n, f64::NAN);
        }
        let mut m = Matrix::filled(self.n, f64::INFINITY);
        for s in 0..self.n {
            // 疎グラフなので、改善した頂点だけを積み直す緩和法で十分速い
            let d = m.row_mut(s);
            d[s] = 0.0;
            let mut queue = VecDeque::from([s]);
            let mut queued = vec![false; self.n];
            while let Some(u) = queue.pop_front() {
                queued[u] = false;
                for &(v, b) in &self.adj[u] {
                    let via = d[u] + w[b];
                    if via < d[v] {
                        d[v] = via;
                        if !queued[v] {
                            queued[v] = true;
                            queue.push_back(v);
                        }
                    }
                }
            }
        }
        m
    }

    /// 原子価電子デルタ (Kier-Hall δv): (Zv - q - h) / (Z - Zv - 1)。
    pub fn delta_v(&self, i: usize) -> f64 {
        let z = self.z[i];
        if z == 1 {
            return 0.0;
        }
        let Some(zv) = outer_electrons(z) else {
            return f64::NAN;
        };
        (zv - self.charge[i] as f64 - self.hs[i] as f64) / (z as f64 - zv - 1.0)
    }

    /// 非水素隣接数 (Kier-Hall δ)。
    pub fn delta(&self, i: usize) -> f64 {
        self.adj[i].iter().filter(|&&(j, _)| self.z[j] != 1).count() as f64
    }

    /// E-state 固有状態 I = ((2/N)^2 δv + 1) / δ。
    pub fn intrinsic_state(&self, i: usize) -> f64 {
        let d = self.delta(i);
        if d == 0.0 || self.z[i] == 0 {
            return f64::NAN;
        }
        ((2.0 / period(self.z[i])).powi(2) * self.delta_v(i) + 1.0) / d
    }
}

fn bfs(adj: &[Vec<(usize, usize)>], start: usize) -> Vec<f64> {
    let mut d = vec![f64::INFINITY; adj.len()];
    d[start] = 0.0;
    let mut q = VecDeque::from([start]);
    while let Some(u) = q.pop_front() {
        for &(v, _) in &adj[u] {
            if d[v].is_infinite() {
                d[v] = d[u] + 1.0;
                q.push_back(v);
            }
        }
    }
    d
}

pub(super) fn outer_electrons(z: u8) -> Option<f64> {
    table_index(z).map(|i| data::OUTER_ELECTRONS[i] as f64)
}

/// 周期 (主量子数)。
pub(super) fn period(z: u8) -> f64 {
    match z {
        0..=2 => 1.0,
        3..=10 => 2.0,
        11..=18 => 3.0,
        19..=36 => 4.0,
        37..=54 => 5.0,
        55..=86 => 6.0,
        _ => 7.0,
    }
}

fn table_index(z: u8) -> Option<usize> {
    (1..=118).contains(&z).then(|| z as usize - 1)
}

/// 行列・自己相関の重み付けに使う原子特性。`suffix` は指数名に付く略号。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Prop {
    ValenceElectrons,
    SigmaElectrons,
    IntrinsicState,
    AtomicNumber,
    Mass,
    VdwVolume,
    SandersonEn,
    PaulingEn,
    AllredRochowEn,
    Polarizability,
    IonizationPotential,
}

impl Prop {
    /// 元素だけで決まる特性。
    pub const ELEMENTAL: [Prop; 8] = [
        Prop::AtomicNumber,
        Prop::Mass,
        Prop::VdwVolume,
        Prop::SandersonEn,
        Prop::PaulingEn,
        Prop::AllredRochowEn,
        Prop::Polarizability,
        Prop::IonizationPotential,
    ];
    pub const ALL: [Prop; 11] = [
        Prop::ValenceElectrons,
        Prop::SigmaElectrons,
        Prop::IntrinsicState,
        Prop::AtomicNumber,
        Prop::Mass,
        Prop::VdwVolume,
        Prop::SandersonEn,
        Prop::PaulingEn,
        Prop::AllredRochowEn,
        Prop::Polarizability,
        Prop::IonizationPotential,
    ];

    pub fn suffix(self) -> &'static str {
        match self {
            Prop::ValenceElectrons => "dv",
            Prop::SigmaElectrons => "d",
            Prop::IntrinsicState => "s",
            Prop::AtomicNumber => "Z",
            Prop::Mass => "m",
            Prop::VdwVolume => "v",
            Prop::SandersonEn => "se",
            Prop::PaulingEn => "pe",
            Prop::AllredRochowEn => "are",
            Prop::Polarizability => "p",
            Prop::IonizationPotential => "i",
        }
    }

    /// 元素特性の値 (欠測・グラフ依存特性は NaN)。
    pub fn of_element(self, z: u8) -> f64 {
        let Some(i) = table_index(z) else {
            return f64::NAN;
        };
        match self {
            Prop::AtomicNumber => z as f64,
            Prop::Mass => data::MASS[i],
            Prop::VdwVolume => 4.0 / 3.0 * std::f64::consts::PI * data::VDW_RADIUS[i].powi(3),
            Prop::SandersonEn => data::SANDERSON_EN[i],
            Prop::PaulingEn => data::PAULING_EN[i],
            Prop::AllredRochowEn => data::ALLRED_ROCHOW_EN[i],
            Prop::Polarizability => data::POLARIZABILITY[i],
            Prop::IonizationPotential => data::IONIZATION_POTENTIAL[i],
            _ => f64::NAN,
        }
    }

    pub fn values(self, g: &TopoGraph) -> Vec<f64> {
        (0..g.n)
            .map(|i| match self {
                Prop::ValenceElectrons => g.delta_v(i),
                Prop::SigmaElectrons => g.delta(i),
                Prop::IntrinsicState => g.intrinsic_state(i),
                _ => self.of_element(g.z[i]),
            })
            .collect()
    }
}
