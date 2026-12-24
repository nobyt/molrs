//! 釣り合いネットワーク探索 (BNS) — 公式 InChI `ichi_bns.c` の移植 (I136)。
//!
//! 結合次数・可動 H・可動電荷を 1 つの流れネットワークとして扱い、
//! 「端点 A の H を端点 B へ動かす交互路があるか」を厳密に判定する。
//! 原子は頂点、結合は辺 (流れ = 結合次数 - 1)、互変異性群と電荷群は
//! 仮想頂点になる。判定の順序と結合への印の付け方が結果に影響するため、
//! 関数の分割と走査順は C 実装に合わせてある。

/// C の `NO_VERTEX`。
pub(super) const NO_VERTEX: i32 = -2;
const BLOSSOM_BASE: i32 = -1;
const S: i32 = 0;
const T: i32 = 1;
const MAX_BOND_EDGE_CAP: i32 = 2;
const MAX_ALTP: usize = 16;

/// ネットワーク処理のエラー (C の `BNS_*_ERR`)。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BnsErr {
    WrongParms,
    Program,
    Bond,
    SetAltp,
    CPoint,
    CantSetBond,
    CapFlow,
    Radical,
    AltBond,
    TautGroup,
}
pub(super) type Res<T> = Result<T, BnsErr>;

// 頂点の種類
pub(super) const VT_ATOM: u32 = 0x0001;
pub(super) const VT_ENDPOINT: u32 = 0x0002;
pub(super) const VT_TGROUP: u32 = 0x0004;
pub(super) const VT_C_POINT: u32 = 0x0008;
pub(super) const VT_C_GROUP: u32 = 0x0010;
pub(super) const VT_SUPER_TGROUP: u32 = 0x0020;
pub(super) const VT_TEMP: u32 = 0x0040;
pub(super) const VT_C_NEGATIVE: u32 = 0x0100;
pub(super) const VT_ACID: u32 = 0x0200;
const VT_ANY_GROUP: u32 = VT_TGROUP | VT_C_GROUP | VT_SUPER_TGROUP;

// 流れの変更方法
pub(super) const EF_CHNG_FLOW: u32 = 1;
pub(super) const EF_RSTR_FLOW: u32 = 2;
pub(super) const EF_CHNG_RSTR: u32 = 3;
pub(super) const EF_CHNG_BONDS: u32 = 4;
pub(super) const EF_ALTR_BONDS: u32 = 8;
pub(super) const EF_UPD_RAD_ORI: u32 = 16;
pub(super) const EF_SET_NOSTEREO: u32 = 32;
pub(super) const EF_UPD_H_CHARGE: u32 = 64;
const EF_RAD_SRCH: u32 = 128;
pub(super) const EF_SAVE_ALL: u32 = EF_CHNG_FLOW | EF_CHNG_BONDS | EF_UPD_RAD_ORI;
pub(super) const EF_ALTR_NS: u32 = EF_ALTR_BONDS | EF_SET_NOSTEREO;

// 結合の種類 (下位 4 bit) と印 (上位)
pub(super) const BOND_SINGLE: u8 = 1;
pub(super) const BOND_DOUBLE: u8 = 2;
pub(super) const BOND_TRIPLE: u8 = 3;
pub(super) const BOND_ALTERN: u8 = 4;
const BOND_ALT_123: u8 = 5;
const BOND_ALT_13: u8 = 6;
const BOND_ALT_23: u8 = 7;
pub(super) const BOND_TAUTOM: u8 = 8;
pub(super) const BOND_ALT12NS: u8 = 9;
pub(super) const BOND_TYPE_MASK: u8 = 0x0f;
pub(super) const BOND_MARK_MASK: u8 = 0x70;
const MARK_ALT12: u8 = 0x10;
const MARK_ALT123: u8 = 0x20;
const MARK_ALT13: u8 = 0x30;
const MARK_ALT23: u8 = 0x40;
const MARK_ALT12NS: u8 = 0x50;

pub(super) const RADICAL_DOUBLET: u8 = 2;
const RADICAL_TRIPLET: u8 = 3;

/// 正規化中の重原子 (C の `inp_ATOM` の必要部分)。
#[derive(Debug, Clone, Default)]
pub(super) struct Atom {
    pub el: u8,
    pub charge: i32,
    /// 付いている H の総数 (D/T を含む)
    pub num_h: i32,
    /// そのうち同位体 H (¹H 指定, D, T)
    pub iso_h: [i32; 3],
    pub radical: u8,
    /// 結合次数の合計 (H を除く)
    pub cbv: i32,
    pub nbr: Vec<usize>,
    pub bt: Vec<u8>,
    /// 互変異性群の番号 (0 = 端点でない)
    pub endpoint: usize,
    /// 電荷群の番号 (0 = 電荷点でない)
    pub c_point: usize,
    pub at_type: u32,
    pub ring_sys: usize,
    pub num_in_ring: usize,
    /// 切断点 (外すと成分が分かれる原子) か
    pub cut: bool,
}

impl Atom {
    pub fn val(&self) -> i32 {
        self.nbr.len() as i32
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct Vert {
    pub cap: i32,
    pub cap0: i32,
    pub flow: i32,
    pub flow0: i32,
    pass: i32,
    path_mark: bool,
    pub ty: u32,
    pub iedge: Vec<usize>,
}

#[derive(Debug, Clone, Default)]
pub(super) struct Edge {
    n1: usize,
    n12: usize,
    neigh_ord: [usize; 2],
    pub cap: i32,
    pub cap0: i32,
    pub flow: i32,
    pub flow0: i32,
    pass: i32,
    path_mark: bool,
    pub forbidden: bool,
}

#[derive(Debug, Clone)]
struct AltPath {
    delta: i32,
    start: i32,
    end: i32,
    path: Vec<(usize, usize)>,
}

impl AltPath {
    fn new() -> Self {
        AltPath { delta: 0, start: NO_VERTEX, end: NO_VERTEX, path: Vec::new() }
    }
}

/// 1 結合の流れを仮に変えたときの復元情報 (`BNS_FLOW_CHANGES`)。
#[derive(Debug, Clone)]
pub(super) struct FlowChange {
    iedge: usize,
    flow: i32,
    cap: i32,
    v1: usize,
    flow_st1: i32,
    cap_st1: i32,
    v2: Option<(usize, i32, i32)>,
}

/// 交互路判定のための一時頂点・容量変更の記録 (`ALT_PATH_CHANGES`)。
#[derive(Debug, Default)]
struct Apc {
    new_vert: Vec<usize>,
    /// (頂点, 元の st 容量, 元の辺容量...)
    old_caps: Vec<(usize, Vec<i32>)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RadMode {
    Norm,
    FromFict,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum PathMode {
    Tautom,
    Charge,
    Salt4,
    Salt4v2,
    Rem2hChg,
    Add2hChg,
    Rem2hTst,
    Add2hTst,
    RemProton,
}

pub(super) enum SetPath {
    NoPath,
    SameTGroup,
    SameVertex,
    Ok,
}

pub(super) struct Net {
    pub vert: Vec<Vert>,
    pub edge: Vec<Edge>,
    pub num_atoms: usize,
    num_bonds: usize,
    altp: Vec<AltPath>,
    num_altp: usize,
    cur: usize,
    pub tot_cap: i32,
    pub tot_flow: i32,
    pub type_tacn: u32,
    pub type_t: u32,
    pub type_cn: u32,
    not_simple: i32,
    base: Vec<i32>,
    sw: Vec<(i32, i32)>,
    tree: Vec<u8>,
    scanq: Vec<i32>,
    rad_mode: RadMode,
    rad_endp: Vec<(i32, i32)>,
    rad_edges: Vec<usize>,
}

const NOT_IN_M: u8 = 0;
const IN_2: u8 = 1;
const IN_2BLOSS: u8 = 2;
const IN_1: u8 = 3;

fn prim(v: i32) -> i32 {
    v ^ 1
}

enum EdgeRef {
    /// (頂点, s_or_t)
    St(usize, i32),
    Bond(usize),
}

pub(super) fn is_centerpoint_elem(el: u8) -> bool {
    matches!(el, 6 | 7 | 15 | 16 | 53 | 33 | 51 | 34 | 52 | 17 | 35)
}

pub(super) fn endpoint_valence(el: u8) -> i32 {
    match el {
        8 | 16 | 34 | 52 => 2,
        7 => 3,
        _ => 0,
    }
}

impl Net {
    /// `AllocateAndInitBnStruct`。
    pub fn new(at: &mut [Atom]) -> Net {
        let n = at.len();
        let max_flow = |a: &Atom| {
            a.cbv - a.val()
                + i32::from(
                    (is_centerpoint_elem(a.el) || endpoint_valence(a.el) != 0)
                        && a.radical == RADICAL_DOUBLET,
                )
        };
        let caps: Vec<i32> = at.iter().map(max_flow).collect();
        let mut vert: Vec<Vert> = (0..n)
            .map(|i| Vert {
                ty: VT_ATOM,
                iedge: vec![0; at[i].nbr.len()],
                cap: caps[i],
                cap0: caps[i],
                ..Vert::default()
            })
            .collect();
        let mut edge: Vec<Edge> = Vec::new();
        let (mut tot_cap, mut tot_flow) = (0, 0);
        for i in 0..n {
            let mut st_flow = 0;
            for j in 0..at[i].nbr.len() {
                let nb = at[i].nbr[j];
                let k = at[nb].nbr.iter().position(|&x| x == i).unwrap();
                let mut bt = at[i].bt[j] & BOND_TYPE_MASK;
                if !(1..=3).contains(&bt) {
                    bt = 1;
                    at[i].bt[j] = (at[i].bt[j] & !BOND_TYPE_MASK) | 1;
                }
                if nb > i {
                    let flow = bt as i32 - 1;
                    let cap = caps[i].min(caps[nb]).min(MAX_BOND_EDGE_CAP);
                    let e = edge.len();
                    edge.push(Edge {
                        n1: i,
                        n12: i ^ nb,
                        neigh_ord: [j, k],
                        cap,
                        cap0: cap,
                        flow,
                        flow0: flow,
                        ..Edge::default()
                    });
                    vert[i].iedge[j] = e;
                    vert[nb].iedge[k] = e;
                    st_flow += flow;
                } else {
                    st_flow += edge[vert[nb].iedge[k]].flow;
                }
            }
            vert[i].flow = st_flow;
            vert[i].flow0 = st_flow;
            tot_cap += caps[i];
            tot_flow += st_flow;
        }
        let num_bonds = edge.len();
        Net {
            vert,
            edge,
            num_atoms: n,
            num_bonds,
            altp: vec![AltPath::new(); MAX_ALTP],
            num_altp: 0,
            cur: 0,
            tot_cap,
            tot_flow,
            type_tacn: 0,
            type_t: 0,
            type_cn: 0,
            not_simple: 0,
            base: Vec::new(),
            sw: Vec::new(),
            tree: Vec::new(),
            scanq: Vec::new(),
            rad_mode: RadMode::Norm,
            rad_endp: Vec::new(),
            rad_edges: Vec::new(),
        }
    }

    pub fn other(&self, e: usize, v: usize) -> usize {
        self.edge[e].n12 ^ v
    }

    // ---- 探索の基本操作 ----

    fn vertex_degree(&self, v: i32) -> usize {
        let i = v / 2 - 1;
        if i >= 0 {
            let x = &self.vert[i as usize];
            if x.cap > 0 { x.iedge.len() + 1 } else { 0 }
        } else {
            self.vert.len()
        }
    }

    fn vertex_neighbor(&self, v: i32, neigh: usize) -> Option<(i32, i32)> {
        let i = v - 2;
        if i >= 0 {
            if neigh > 0 {
                let ie = self.vert[(i / 2) as usize].iedge[neigh - 1];
                let e = &self.edge[ie];
                if e.cap == 0 || e.forbidden {
                    return None;
                }
                Some(((i ^ (2 * e.n12 as i32 + 1)) + 2, ie as i32))
            } else {
                let nb = v & 1;
                Some((nb, -(nb + 1)))
            }
        } else {
            if self.vert[neigh].cap == 0 {
                return None;
            }
            let nb = 2 * neigh as i32 + 2 + (v & 1);
            Some((nb, -(nb + 1)))
        }
    }

    fn edge_ref(&self, u: i32, v: i32, iuv: i32) -> Res<(EdgeRef, bool)> {
        let i = u / 2 - 1;
        let j = v / 2 - 1;
        if i >= 0 {
            if j >= 0 {
                if (u + v) % 2 != 0 {
                    return Ok((EdgeRef::Bond(iuv as usize), u & 1 != 0));
                }
            } else if v >= 0 && (u + v) % 2 == 0 {
                return Ok((EdgeRef::St(i as usize, v + 3), v & 1 == 0));
            }
        } else if j >= 0 && u >= 0 && (u + v) % 2 == 0 {
            return Ok((EdgeRef::St(j as usize, u + 1), u & 1 != 0));
        }
        Err(BnsErr::WrongParms)
    }

    fn rescap(&self, u: i32, v: i32, iuv: i32) -> Res<i32> {
        let (r, back) = self.edge_ref(u, v, iuv)?;
        let (cap, flow) = match r {
            EdgeRef::St(x, _) => (self.vert[x].cap, self.vert[x].flow),
            EdgeRef::Bond(e) => (self.edge[e].cap, self.edge[e].flow),
        };
        Ok(if back { flow } else { cap - flow })
    }

    fn rescap_mark(&mut self, u: i32, v: i32, iuv: i32) -> Res<i32> {
        let mut f = self.rescap(u, v, iuv)?;
        let mark = match self.edge_ref(u, v, iuv)?.0 {
            EdgeRef::St(x, _) => &mut self.vert[x].path_mark,
            EdgeRef::Bond(e) => &mut self.edge[e].path_mark,
        };
        if *mark {
            self.not_simple += 1;
            f /= 2;
        } else {
            *mark = true;
        }
        Ok(f)
    }

    /// `SwitchEdge_Vert2`。
    fn sw2(&self, u: i32) -> i32 {
        let (v1, ie) = self.sw[u as usize];
        if ie >= 0 {
            ((v1 - 2) ^ (2 * self.edge[ie as usize].n12 as i32 + 1)) + 2
        } else {
            -(1 + ie)
        }
    }

    fn find_base(&mut self, u: i32) -> i32 {
        let b = self.base[u as usize];
        if b == NO_VERTEX {
            NO_VERTEX
        } else if b == BLOSSOM_BASE {
            u
        } else {
            let r = self.find_base(b);
            self.base[u as usize] = r;
            r
        }
    }

    fn path_to_s(&mut self, mut x: i32) -> Res<Vec<i32>> {
        let mut p = vec![x];
        while x != S {
            let v1 = self.sw[x as usize].0;
            if v1 < 0 || p.len() > 2 * self.vert.len() + 4 {
                return Err(BnsErr::WrongParms);
            }
            x = self.find_base(v1);
            if x < 0 {
                return Err(BnsErr::WrongParms);
            }
            p.push(x);
        }
        Ok(p)
    }

    fn mark_tree(&mut self, v: i32, m: u8) {
        let t = &mut self.tree[v as usize];
        if *t < m {
            *t = m;
        }
    }

    fn reachable(&self, v: i32) -> bool {
        self.tree[v as usize] >= IN_2BLOSS
    }

    fn make_blossom(&mut self, u: i32, v: i32, iuv: i32, b_u: i32, b_v: i32) -> Res<i32> {
        let pu = self.path_to_s(b_u)?;
        let pv = self.path_to_s(b_v)?;
        let mut i = pu.len() as i32 - 1;
        let mut j = pv.len() as i32 - 1;
        while i >= 0 && j >= 0 && pu[i as usize] == pv[j as usize] {
            i -= 1;
            j -= 1;
        }
        i += 1;
        let mut w = pu[i as usize];
        while w != S {
            let (z, izw) = self.sw[w as usize];
            // C はここの rescap のエラーを負値として扱い、比較が偽になる
            if self.rescap(z, w, izw).unwrap_or(-1) < 2 {
                break;
            }
            i += 1;
            w = pu[i as usize];
        }
        let mut enqueue = |net: &mut Net, pz: i32, from: i32| {
            if !net.reachable(pz) {
                net.sw[pz as usize] = (from, iuv);
                net.scanq.push(pz);
                net.mark_tree(pz, IN_2BLOSS);
            }
        };
        for k in (0..i).rev() {
            let z = pu[k as usize];
            self.base[z as usize] = w;
            self.base[prim(z) as usize] = w;
            enqueue(self, prim(z), prim(v));
        }
        for k in (0..=j).rev() {
            let z = pv[k as usize];
            self.base[z as usize] = w;
            self.base[prim(z) as usize] = w;
            enqueue(self, prim(z), u);
        }
        enqueue(self, prim(w), u);
        Ok(w)
    }

    fn find_path_cap(&mut self, x: i32, y: i32, mut delta: i32) -> Res<i32> {
        let (w, iwz) = self.sw[y as usize];
        let z = self.sw2(y);
        delta = delta.min(self.rescap_mark(w, z, iwz)?);
        if w != x {
            delta = delta.min(self.find_path_cap(x, w, delta)?);
        }
        if z != y {
            delta = delta.min(self.find_path_cap(prim(y), prim(z), delta)?);
        }
        Ok(delta)
    }

    fn pull_flow(&mut self, x: i32, y: i32, delta: i32, rev: bool, cf: u32) -> Res<()> {
        let (w, iwz) = self.sw[y as usize];
        let z = self.sw2(y);
        if rev {
            if z != y {
                self.pull_flow(prim(y), prim(z), delta, !rev, cf)?;
            }
            self.augment(w, z, iwz, delta, rev, cf)?;
            if w != x {
                self.pull_flow(x, w, delta, rev, cf)?;
            }
        } else {
            if w != x {
                self.pull_flow(x, w, delta, rev, cf)?;
            }
            self.augment(w, z, iwz, delta, rev, cf)?;
            if z != y {
                self.pull_flow(prim(y), prim(z), delta, !rev, cf)?;
            }
        }
        Ok(())
    }

    fn augment(&mut self, u: i32, v: i32, iuv: i32, delta: i32, rev: bool, cf: u32) -> Res<()> {
        let (r, back) = self.edge_ref(u, v, iuv)?;
        let delta = if back { -delta } else { delta };
        match r {
            EdgeRef::St(x, st) => {
                let vx = &mut self.vert[x];
                vx.path_mark = false;
                if delta == 0 {
                    return Ok(());
                }
                let f = vx.flow + delta;
                if f < 0 || f > vx.cap {
                    return Err(BnsErr::WrongParms);
                }
                if cf & EF_CHNG_FLOW != 0 {
                    vx.pass += 1;
                    vx.flow = f;
                }
                let ap = &mut self.altp[self.cur];
                match (rev, st) {
                    (true, 1) => ap.end = v / 2 - 1,
                    (true, 4) => {
                        ap.start = u / 2 - 1;
                        ap.delta = delta;
                    }
                    (false, 1) => {
                        ap.start = v / 2 - 1;
                        ap.delta = delta;
                    }
                    (false, 4) => ap.end = u / 2 - 1,
                    _ => return Err(BnsErr::WrongParms),
                }
            }
            EdgeRef::Bond(e) => {
                let ed = &mut self.edge[e];
                ed.path_mark = false;
                if delta == 0 {
                    return Ok(());
                }
                let f = ed.flow + delta;
                if f < 0 || f > ed.cap {
                    return Err(BnsErr::WrongParms);
                }
                if cf & EF_CHNG_FLOW != 0 {
                    ed.pass += 1;
                    ed.flow = f;
                }
                let (iu, iv) = (u / 2 - 1, v / 2 - 1);
                let idx = usize::from(ed.n1 as i32 == if rev { iv } else { iu });
                let step = (ed.neigh_ord[1 - idx], ed.neigh_ord[idx]);
                self.altp[self.cur].path.push(step);
            }
        }
        Ok(())
    }

    fn reinit_search(&mut self) {
        for u in std::mem::take(&mut self.scanq) {
            for x in [u, prim(u)] {
                self.base[x as usize] = NO_VERTEX;
                self.sw[x as usize].0 = NO_VERTEX;
                self.tree[x as usize] = NOT_IN_M;
            }
        }
    }

    fn reinit_altp(&mut self) {
        for a in &mut self.altp {
            *a = AltPath::new();
        }
        self.num_altp = 0;
        self.cur = 0;
    }

    fn has_all(&self, v: i32, ty: u32) -> bool {
        self.vert[(v / 2 - 1) as usize].ty & ty == ty
    }

    fn ignore_nontacn_atom(&self, u: i32, v: i32) -> bool {
        if self.type_tacn == 0
            || u <= 1
            || v <= 1
            || self.vert[(v / 2 - 1) as usize].ty & self.type_tacn != 0
            || self.type_t == 0
            || self.type_cn == 0
        {
            return false;
        }
        let u_taut = self.has_all(u, self.type_t);
        if !u_taut && !self.has_all(u, self.type_cn) {
            return false;
        }
        let (mut allowed, mut groups) = (0, 0);
        for i in 0..self.vertex_degree(v) {
            let Some((w, ivw)) = self.vertex_neighbor(v, i) else { continue };
            if w <= 1 {
                continue;
            }
            if w != u && self.rescap(v, w, ivw).unwrap_or(-1) > 0 {
                allowed += 1;
                if self.has_all(w, if u_taut { self.type_cn } else { self.type_t }) {
                    groups += 1;
                }
            }
        }
        groups > 0 && allowed == 1
    }

    fn ignore_nontacn_group(&self, v: i32, w: i32) -> bool {
        if v <= 1
            || w <= 1
            || self.type_tacn == 0
            || self.vert[(v / 2 - 1) as usize].ty & self.type_tacn != 0
            || self.type_t == 0
            || self.type_cn == 0
        {
            return false;
        }
        let Some((u, iuv)) = self.prev_vertex(v) else { return false };
        if iuv < 0 || u < 2 {
            return false;
        }
        let e = &self.edge[iuv as usize];
        let (a, b) = ((u / 2 - 1) as usize, (v / 2 - 1) as usize);
        if (e.n1 != a && e.n1 != b) || e.n12 ^ a != b {
            return false;
        }
        let ut = self.has_all(u, self.type_t);
        let wt = self.has_all(w, self.type_t);
        (ut || self.has_all(u, self.type_cn))
            && (wt || self.has_all(w, self.type_cn))
            && ut != wt
    }

    /// `GetPrevVertex`: (直前の頂点, 辺)。
    fn prev_vertex(&self, y: i32) -> Option<(i32, i32)> {
        let (w, iwy) = self.sw[y as usize];
        if w == NO_VERTEX {
            return None;
        }
        if self.sw2(y) == y {
            return Some((w, iwy));
        }
        let x2 = prim(y);
        let mut y2 = prim(self.sw2(y));
        while y2 != NO_VERTEX {
            let (w, iwy) = self.sw[y2 as usize];
            if w == NO_VERTEX {
                return None;
            }
            let z = self.sw2(y2);
            if w == x2 {
                return Some((if (y + z) % 2 != 0 { z } else { prim(z) }, iwy));
            }
            if w == y2 {
                return None;
            }
            y2 = w;
        }
        None
    }

    fn balanced_search(&mut self, cf: u32) -> Res<i32> {
        let size = 2 * self.vert.len() + 4;
        if self.base.len() < size {
            self.base.resize(size, NO_VERTEX);
            self.sw.resize(size, (NO_VERTEX, 0));
            self.tree.resize(size, NOT_IN_M);
        }
        let rad_search = cf & EF_RAD_SRCH != 0;
        let mut mode = RadMode::Norm;
        let mut prelim = false;
        if rad_search {
            self.rad_endp.clear();
            mode = self.rad_mode;
            prelim = self.type_tacn != 0 && mode == RadMode::Norm;
        }
        let na = self.num_atoms as i32;
        self.scanq.clear();
        self.scanq.push(S);
        self.base[T as usize] = S;
        self.base[S as usize] = BLOSSOM_BASE;
        self.tree[S as usize] = IN_1;
        let mut k = 0;
        while k < self.scanq.len() {
            let u = self.scanq[k];
            let mut b_u = self.find_base(u);
            let mut n = 0;
            for i in 0..self.vertex_degree(u) {
                let Some((v, iuv)) = self.vertex_neighbor(u, i) else { continue };
                if k == 0 && mode == RadMode::FromFict && v / 2 <= na {
                    continue;
                }
                if prelim && v / 2 > na {
                    continue;
                }
                if self.sw[u as usize].0 == v && self.sw2(u) == u {
                    continue;
                }
                if self.rescap(u, v, iuv)? <= 0 {
                    continue;
                }
                if self.type_tacn != 0
                    && (self.ignore_nontacn_atom(u, v) || self.ignore_nontacn_group(u, v))
                {
                    continue;
                }
                let b_v = self.find_base(v);
                if b_v == NO_VERTEX {
                    self.scanq.push(v);
                    self.mark_tree(v, IN_1);
                    self.mark_tree(prim(v), IN_2);
                    self.sw[v as usize] = (u, iuv);
                    self.base[prim(v) as usize] = v;
                    self.base[v as usize] = BLOSSOM_BASE;
                    n += 1;
                } else if self.reachable(prim(v))
                    && !(self.sw[prim(u) as usize].0 == prim(v) && self.sw2(prim(u)) == prim(u))
                    && b_u != b_v
                    && !(self.type_tacn != 0 && self.ignore_nontacn_group(prim(v), u))
                {
                    n += 1;
                    let w = self.make_blossom(u, v, iuv, b_u, b_v)?;
                    b_u = w;
                    if prim(w) == T {
                        let delta = self.find_path_cap(S, T, 10000)?;
                        self.pull_flow(S, T, delta, false, cf)?;
                        return Ok(delta);
                    }
                }
            }
            if rad_search && n == 0 {
                self.register_rad_endpoint(u);
            }
            k += 1;
        }
        Ok(0)
    }

    fn run_search(&mut self, cf: u32) -> Res<i32> {
        let mut sum = 0;
        for pass in 0..MAX_ALTP {
            self.cur = pass;
            let d = self.balanced_search(cf);
            self.reinit_search();
            let d = d?;
            if d <= 0 {
                break;
            }
            self.num_altp += 1;
            sum += d;
        }
        Ok(sum)
    }

    // ---- ラジカル ----

    fn free(&self, v: i32) -> i32 {
        let x = &self.vert[v as usize];
        x.cap - x.flow
    }

    fn rad_changes_type(&self, v: i32) -> bool {
        let Some((v1, _)) = self.prev_vertex(v) else { return false };
        let na = self.num_atoms as i32;
        let vo = v1 / 2 - 1;
        if vo < 0 || vo >= na {
            return false;
        }
        let Some(&e1) = self.vert[vo as usize].iedge.get(1) else { return false };
        if self.vert[self.other(e1, vo as usize)].ty & VT_ATOM != 0 {
            return false;
        }
        let Some((v2, _)) = self.prev_vertex(v1) else { return false };
        let vc = v2 / 2 - 1;
        vc >= na && self.vert[vc as usize].ty & (VT_TGROUP | VT_C_GROUP) != 0
    }

    fn register_rad_endpoint(&mut self, u0: i32) {
        let na = self.num_atoms as i32;
        let prev = |net: &Net, x: i32| net.prev_vertex(x).map_or(NO_VERTEX, |p| p.0);
        match self.rad_mode {
            RadMode::Norm => {
                let mut u = u0;
                while u > T && (u % 2 != 0 || u / 2 > na) {
                    u = prev(self, u);
                }
                let w = u / 2 - 1;
                if u <= T || w >= na || self.free(w) != 0 {
                    return;
                }
                let u_last = u;
                let mut v = u;
                while v > T {
                    u = v;
                    v = prev(self, u);
                }
                if u % 2 != 0 || u <= T {
                    return;
                }
                let u = u / 2 - 1;
                if u >= na || self.free(u) <= 0 {
                    return;
                }
                let mut v = u_last;
                while v > T {
                    let v2 = v / 2 - 1;
                    if v % 2 == 0
                        && v2 < na
                        && self.free(v2) == 0
                        && !(self.type_tacn != 0 && self.rad_changes_type(v))
                        && !self.rad_endp.contains(&(u, v2))
                    {
                        self.rad_endp.push((u, v2));
                    }
                    v = prev(self, v);
                }
            }
            RadMode::FromFict => {
                let (mut v, mut w, mut u) = (u0, NO_VERTEX, NO_VERTEX);
                while v > T {
                    u = v;
                    if v % 2 == 0 && v / 2 <= na && self.free(v / 2 - 1) < 2 {
                        w = v;
                    }
                    v = prev(self, u);
                }
                if w == NO_VERTEX || u == NO_VERTEX || w % 2 != 0 || u == w {
                    return;
                }
                let v = u / 2 - 1;
                let w = w / 2 - 1;
                if v < na || self.free(v) == 0 || w >= na {
                    return;
                }
                if !self.rad_endp.contains(&(v, w)) {
                    self.rad_endp.push((v, w));
                }
            }
        }
    }

    fn add_new_edge(&mut self, a: usize, b: usize, cap: i32, flow: i32) -> usize {
        let ie = self.edge.len();
        let mut e = Edge {
            n1: a.min(b),
            n12: a ^ b,
            cap,
            cap0: cap,
            flow,
            flow0: flow,
            ..Edge::default()
        };
        e.neigh_ord[usize::from(a > b)] = self.vert[a].iedge.len();
        e.neigh_ord[usize::from(a < b)] = self.vert[b].iedge.len();
        self.edge.push(e);
        for v in [a, b] {
            let x = &mut self.vert[v];
            x.iedge.push(ie);
            x.flow += flow;
            x.cap = x.cap.max(x.flow);
        }
        ie
    }

    /// `bAddNewVertex`: v2 に一時頂点をつなぐ。
    fn add_new_vertex(&mut self, v2: usize, cap: i32, flow: i32, dots: &mut i32) -> usize {
        let vnew = self.vert.len();
        self.vert.push(Vert {
            cap,
            cap0: cap,
            flow,
            flow0: flow,
            ty: VT_TEMP,
            ..Vert::default()
        });
        let ie = self.edge.len();
        self.edge.push(Edge {
            n1: v2,
            n12: v2 ^ vnew,
            neigh_ord: [self.vert[v2].iedge.len(), 0],
            cap,
            cap0: cap,
            flow,
            flow0: flow,
            ..Edge::default()
        });
        *dots += cap - flow;
        self.vert[vnew].iedge.push(ie);
        let x = &mut self.vert[v2];
        x.iedge.push(ie);
        *dots -= x.cap - x.flow;
        x.flow += flow;
        x.cap = x.cap.max(x.flow);
        *dots += x.cap - x.flow;
        vnew
    }

    /// 見つけたラジカル中心の組から仮想頂点を張る。
    fn attach_radicals(&mut self) -> usize {
        let pairs = self.rad_endp.clone();
        let mut dots = 0;
        let mut groups: Vec<(usize, Vec<i32>)> = Vec::new();
        let mut i = 0;
        while i < pairs.len() {
            let w = pairs[i].0;
            let delta = self.free(w).max(1);
            let vr = self.add_new_vertex(w as usize, delta, delta, &mut dots);
            self.rad_edges.push(self.vert[vr].iedge[0]);
            let mut ends = Vec::new();
            while i < pairs.len() && pairs[i].0 == w {
                ends.push(pairs[i].1);
                i += 1;
            }
            groups.push((vr, ends));
        }
        for (vr, ends) in &groups {
            for &e in ends {
                if e == -1 {
                    continue;
                }
                let (v, flow) = if e < 0 { (-e - 2, 1) } else { (e, 0) };
                let ie = self.add_new_edge(*vr, v as usize, 1, flow);
                self.rad_edges.push(ie);
            }
        }
        groups.len()
    }

    fn rad_pass(&mut self, mode: RadMode) -> Res<i32> {
        self.rad_endp.clear();
        self.rad_edges.clear();
        self.rad_mode = mode;
        self.cur = 0;
        let r = self.balanced_search(EF_RAD_SRCH);
        self.reinit_search();
        self.reinit_altp();
        self.rad_mode = RadMode::Norm;
        r
    }

    pub fn set_rad_endpoints(&mut self, mode: RadMode) -> Res<usize> {
        if self.tot_cap <= self.tot_flow {
            return Ok(0);
        }
        let r = self.rad_pass(mode)?;
        if r == 0 && !self.rad_endp.is_empty() {
            self.rad_endp.sort();
            return Ok(self.attach_radicals());
        }
        Ok(0)
    }

    fn set_rad_endpoints2(&mut self) -> Res<()> {
        if self.tot_cap <= self.tot_flow {
            return Ok(());
        }
        let mut rads: Vec<usize> = Vec::new();
        for i in 0..self.num_atoms {
            if self.vert[i].cap - 1 == self.vert[i].flow {
                self.vert[i].cap -= 1;
                self.tot_cap -= 1;
                rads.push(i);
            }
        }
        let ok = self.tot_cap - self.tot_flow <= rads.len() as i32;
        let mut sets: Vec<std::collections::BTreeSet<usize>> = Vec::new();
        let mut err = if ok { None } else { Some(BnsErr::CapFlow) };
        for &i in &rads {
            if err.is_some() {
                break;
            }
            self.vert[i].cap += 1;
            self.tot_cap += 1;
            let r = self.rad_pass(RadMode::Norm);
            self.vert[i].cap -= 1;
            self.tot_cap -= 1;
            match r {
                Err(e) => err = Some(e),
                Ok(x) if x != 0 => err = Some(BnsErr::Radical),
                Ok(_) => {
                    if self.rad_endp.iter().any(|p| p.0 != i as i32) {
                        err = Some(BnsErr::Radical);
                    }
                    sets.push(
                        self.rad_endp
                            .iter()
                            .map(|p| p.1 as usize)
                            .filter(|v| !rads.contains(v))
                            .collect(),
                    );
                }
            }
        }
        for &i in &rads {
            self.vert[i].cap += 1;
            self.tot_cap += 1;
        }
        if let Some(e) = err {
            return Err(e);
        }
        let m = rads.len();
        let mut equ: Vec<usize> = (0..m).collect();
        for i in 0..m {
            if equ[i] != i {
                continue;
            }
            loop {
                let mut n = 0;
                for j in i + 1..m {
                    if equ[j] == j && !sets[i].is_disjoint(&sets[j]) {
                        let sj = sets[j].clone();
                        sets[i].extend(sj);
                        equ[j] = i;
                        n += 1;
                    }
                }
                if n == 0 {
                    break;
                }
            }
        }
        let mut out: Vec<(i32, i32)> = Vec::new();
        for i in 0..m {
            if equ[i] != i {
                continue;
            }
            let r = rads[i] as i32;
            if sets[i].is_empty() {
                out.push((r, -1));
                continue;
            }
            for j in i + 1..m {
                if equ[j] == i {
                    out.push((r, -(rads[j] as i32) - 2));
                }
            }
            out.extend(sets[i].iter().map(|&v| (r, v as i32)));
        }
        self.rad_endp = out;
        self.rad_edges.clear();
        if !self.rad_endp.is_empty() {
            self.attach_radicals();
        }
        Ok(())
    }

    pub fn remove_rad_endpoints(&mut self, mut at: Option<&mut [Atom]>) -> Res<()> {
        for ie in std::mem::take(&mut self.rad_edges).into_iter().rev() {
            if ie + 1 != self.edge.len() {
                return Err(BnsErr::Program);
            }
            let e = self.edge.pop().unwrap();
            let (v1, v2) = (e.n1, e.n1 ^ e.n12);
            for v in [v2, v1] {
                if self.vert[v].iedge.pop() != Some(ie) {
                    return Err(BnsErr::Program);
                }
                self.vert[v].flow -= e.flow;
            }
            for v in [v2, v1] {
                if v >= self.num_atoms && self.vert[v].iedge.is_empty() {
                    if v + 1 != self.vert.len() {
                        return Err(BnsErr::Program);
                    }
                    self.vert.pop();
                }
            }
            if let Some(at) = at.as_deref_mut() {
                if v1 < self.num_atoms {
                    let d = self.vert[v1].cap - self.vert[v1].flow;
                    set_radical_from_free(&mut at[v1], d);
                }
            }
        }
        self.rad_mode = RadMode::Norm;
        Ok(())
    }

    fn restore_radicals_only(&self, at: &mut [Atom]) {
        for &ie in self.rad_edges.iter().rev() {
            let e = &self.edge[ie];
            let v1 = e.n1;
            if v1 < self.num_atoms {
                let d = self.vert[v1].cap - self.vert[v1].flow + e.flow;
                set_radical_from_free(&mut at[v1], d);
            }
        }
    }

    // ---- 流れ → 結合 ----

    fn set_atom_rad_val(&self, at: &mut [Atom], v: usize) -> Res<bool> {
        let x = &self.vert[v];
        if x.pass == 0 {
            return Ok(false);
        }
        let a = &mut at[v];
        let mut ch = false;
        let c = a.cbv - a.val();
        if c >= 0 && c != x.flow {
            a.cbv = a.val() + x.flow;
            ch = true;
        }
        let r = match x.cap - x.flow {
            0 => 0,
            1 => RADICAL_DOUBLET,
            2 => RADICAL_TRIPLET,
            _ => return Err(BnsErr::Bond),
        };
        if r != a.radical {
            a.radical = r;
            ch = true;
        }
        Ok(ch)
    }

    /// 戻り値の bit0 = 結合が変わった、bit1 = ラジカルが動く経路。
    pub fn set_bonds_from_flow(&mut self, at: &mut [Atom], cf0: u32) -> Res<i32> {
        let na = self.num_atoms as i32;
        let cf = cf0 & !EF_SET_NOSTEREO;
        let save = cf & EF_CHNG_RSTR != EF_CHNG_RSTR && cf & EF_SAVE_ALL == EF_SAVE_ALL;
        let mut ret = 0;
        let mut err = None;
        for pass in (0..self.num_altp).rev() {
            let ap = self.altp[pass].clone();
            let mut v1 = ap.start;
            let mut delta = ap.delta;
            let open0 = |net: &Net, v: i32| {
                let x = &net.vert[v as usize];
                x.cap0 > x.flow0
            };
            let mut add = 0;
            if cf0 & EF_SET_NOSTEREO != 0 && (open0(self, v1) || open0(self, ap.end)) {
                add = EF_SET_NOSTEREO;
                ret |= 2;
            }
            let mut fix = |net: &Net, at: &mut [Atom], v: i32| {
                if save && v < na {
                    match net.set_atom_rad_val(at, v as usize) {
                        Ok(c) => ret |= i32::from(c),
                        Err(_) => err = Some(BnsErr::Program),
                    }
                }
            };
            fix(self, at, v1);
            self.vert[v1 as usize].pass = 0;
            let (mut v0, mut v2) = (NO_VERTEX, NO_VERTEX);
            for &(n1, n2) in &ap.path {
                let ie = self.vert[v1 as usize].iedge[n1];
                v2 = self.other(ie, v1 as usize) as i32;
                if cf & EF_CHNG_BONDS != 0 && v1 < na {
                    if v0 >= na && v2 < na {
                        at[v1 as usize].cbv += delta;
                    } else if v0 < na && v2 >= na && v0 != NO_VERTEX {
                        at[v1 as usize].cbv -= delta;
                    }
                }
                if self.edge[ie].pass != 0 {
                    if v1 < na && v2 < na {
                        let (a, b) = (v1 as usize, v2 as usize);
                        if n1 < at[a].nbr.len() && n2 < at[b].nbr.len() {
                            if cf0 & EF_ALTR_NS == EF_ALTR_NS && cf0 & EF_SAVE_ALL == EF_SAVE_ALL {
                                add = if at[a].ring_sys != at[b].ring_sys { EF_ALTR_NS } else { 0 };
                            }
                            match self.set_atom_bond_type(ie, at[a].bt[n1], delta, cf | add) {
                                Ok(Some(t)) => {
                                    at[a].bt[n1] = t;
                                    at[b].bt[n2] = t;
                                    ret |= 1;
                                }
                                Ok(None) => {}
                                Err(_) => err = Some(BnsErr::Program),
                            }
                        }
                    }
                    self.edge[ie].pass = 0;
                }
                delta = -delta;
                v0 = v1;
                v1 = v2;
            }
            if v2 != ap.end {
                err = Some(BnsErr::Program);
            } else if save && v2 < na {
                match self.set_atom_rad_val(at, v2 as usize) {
                    Ok(c) => ret |= i32::from(c),
                    Err(_) => err = Some(BnsErr::Program),
                }
            }
            if v2 >= 0 {
                self.vert[v2 as usize].pass = 0;
            }
        }
        err.map_or(Ok(ret), Err)
    }

    /// `SetAtomBondType`: 新しい結合種別 (変わらなければ None)。
    fn set_atom_bond_type(&self, ie: usize, cur: u8, delta: i32, cf: u32) -> Res<Option<u8>> {
        let e = &self.edge[ie];
        if e.pass == 0 {
            return Ok(None);
        }
        let (mut f1, mut f2) = if cf & EF_CHNG_FLOW == 0 {
            (e.flow0, e.flow0 + delta)
        } else {
            (e.flow0, e.flow)
        };
        if cf & EF_CHNG_BONDS != 0 && cf & EF_ALTR_NS != EF_ALTR_NS {
            let nt = (f2 + 1) as u8;
            return Ok((cur != nt).then_some(nt));
        }
        if cf & EF_ALTR_BONDS == 0 || f1 == f2 {
            return Ok(None);
        }
        if f1 > f2 {
            std::mem::swap(&mut f1, &mut f2);
        }
        let ns = cf & EF_SET_NOSTEREO != 0;
        let mut ty = cur & BOND_TYPE_MASK;
        let mark;
        match ty {
            BOND_SINGLE | BOND_DOUBLE | BOND_TRIPLE => {
                (mark, ty) = match (f1, f2) {
                    (0, 1) if ns => (MARK_ALT12NS, BOND_ALT12NS),
                    (0, 1) => (MARK_ALT12, BOND_ALTERN),
                    (0, 2) => (MARK_ALT13, BOND_ALT_13),
                    (1, 2) => (MARK_ALT23, BOND_ALT_23),
                    _ => return Err(BnsErr::Bond),
                };
            }
            BOND_TAUTOM => {
                mark = match (f1, f2) {
                    (0, 1) => MARK_ALT12NS,
                    (1, 2) => MARK_ALT23,
                    _ => return Err(BnsErr::Bond),
                };
            }
            _ => {
                let mut nt = ty;
                let mut m = cur & BOND_MARK_MASK;
                match m {
                    MARK_ALT12 if ns && (f1, f2) == (0, 1) => {
                        m = MARK_ALT12NS;
                        nt = BOND_ALT12NS;
                    }
                    MARK_ALT12 | MARK_ALT12NS => {
                        if f1 == 2 || f2 == 2 {
                            m = MARK_ALT123;
                            nt = BOND_ALT_123;
                        }
                    }
                    MARK_ALT13 => {
                        if f1 == 1 || f2 == 1 {
                            m = MARK_ALT123;
                            nt = BOND_ALT_123;
                        }
                    }
                    MARK_ALT23 => {
                        if f1 == 0 || f2 == 0 {
                            m = MARK_ALT123;
                            nt = BOND_ALT_123;
                        }
                    }
                    MARK_ALT123 => {}
                    0 => {
                        m = match (f1, f2) {
                            (0, 1) => MARK_ALT12,
                            (0, 2) => MARK_ALT13,
                            (1, 2) => MARK_ALT23,
                            _ => return Err(BnsErr::Bond),
                        }
                    }
                    _ => return Err(BnsErr::Bond),
                }
                mark = m;
                if !(BOND_ALTERN..=BOND_ALT_23).contains(&ty) && ty != BOND_ALT12NS {
                    return Err(BnsErr::Bond);
                }
                ty = nt;
            }
        }
        let nt = ty | mark;
        Ok((nt != cur).then_some(nt))
    }

    /// `RestoreBnStructFlow`。
    pub fn restore_flow(&mut self, cf: u32) -> Res<()> {
        let rstr = cf & EF_CHNG_RSTR == EF_CHNG_RSTR;
        let save = !rstr && cf & EF_SAVE_ALL == EF_SAVE_ALL;
        let mut err = None;
        for pass in (0..self.num_altp).rev() {
            let ap = self.altp[pass].clone();
            let mut v1 = ap.start as usize;
            let mut delta = ap.delta;
            if rstr {
                self.vert[v1].flow -= delta;
            } else if save {
                self.vert[v1].flow0 = self.vert[v1].flow;
            }
            for &(n1, _) in &ap.path {
                let ie = self.vert[v1].iedge[n1];
                let e = &mut self.edge[ie];
                if rstr {
                    e.flow -= delta;
                } else if cf & EF_CHNG_RSTR == EF_CHNG_FLOW {
                    e.flow0 = e.flow;
                }
                e.pass = 0;
                v1 ^= e.n12;
                delta = -delta;
            }
            if v1 as i32 != ap.end || ap.path.is_empty() {
                err = Some(BnsErr::Program);
            } else if rstr {
                self.vert[v1].flow += delta;
            } else if save {
                self.vert[v1].flow0 = self.vert[v1].flow;
            }
        }
        err.map_or(Ok(()), Err)
    }

    /// `BnsAdjustFlowBondsRad`: 結合次数の過不足を最大流で解消する。
    pub fn adjust_flow(&mut self, at: &mut [Atom]) -> Res<i32> {
        let mut total = 0;
        loop {
            let r = self.run_search(EF_CHNG_FLOW)?;
            total += r;
            let removed = self.num_altp;
            if r > 0 {
                self.set_bonds_from_flow(at, EF_SAVE_ALL)?;
                self.restore_flow(EF_SAVE_ALL)?;
            }
            self.reinit_altp();
            if removed != MAX_ALTP {
                break;
            }
        }
        Ok(total)
    }

    // ---- 1 結合ずつの交互結合テスト ----

    fn min_flow(&self, ie: usize) -> i32 {
        let e = &self.edge[ie];
        if e.flow <= 0 {
            return 0;
        }
        let free = |v: usize| -> i32 {
            self.vert[v]
                .iedge
                .iter()
                .filter(|&&x| x != ie)
                .map(|&x| self.edge[x].cap - self.edge[x].flow)
                .sum()
        };
        e.flow - free(e.n1).min(free(e.n1 ^ e.n12)).min(e.flow)
    }

    fn set_flow_one_bond(&mut self, ie: usize, flow: i32, fcd: &mut Vec<FlowChange>) -> Res<i32> {
        let (v1, v2) = (self.edge[ie].n1, self.edge[ie].n1 ^ self.edge[ie].n12);
        let f12 = self.edge[ie].flow;
        let first = FlowChange {
            iedge: ie,
            flow: f12,
            cap: self.edge[ie].cap,
            v1,
            flow_st1: self.vert[v1].flow,
            cap_st1: self.vert[v1].cap,
            v2: Some((v2, self.vert[v2].flow, self.vert[v2].cap)),
        };
        let mut dots = 0;
        if f12 < flow {
            if self.vert[v1].cap < flow || self.vert[v2].cap < flow {
                return Err(BnsErr::CantSetBond);
            }
            if self.vert[v1].flow < f12 || self.vert[v2].flow < f12 {
                return Err(BnsErr::CapFlow);
            }
            fcd.push(first);
            self.edge[ie].pass |= 64;
            for v in [v1, v2] {
                self.vert[v].cap -= f12;
                self.vert[v].flow -= f12;
            }
            self.edge[ie].flow = 0;
            self.edge[ie].cap = 0;
            let mut left = [flow - f12; 2];
            for (v, d) in [v1, v2].into_iter().zip(left.iter_mut()) {
                let k = (self.vert[v].cap - self.vert[v].flow).max(0).min(*d);
                self.vert[v].cap -= k;
                *d -= k;
                dots -= k;
            }
            for (v, d) in [v1, v2].into_iter().zip(left.iter_mut()) {
                for i in 0..self.vert[v].iedge.len() {
                    if *d == 0 {
                        break;
                    }
                    let ei = self.vert[v].iedge[i];
                    if ei == ie || self.edge[ei].forbidden || self.edge[ei].flow == 0 {
                        continue;
                    }
                    let vi = self.other(ei, v);
                    fcd.push(FlowChange {
                        iedge: ei,
                        flow: self.edge[ei].flow,
                        cap: self.edge[ei].cap,
                        v1: vi,
                        flow_st1: self.vert[vi].flow,
                        cap_st1: self.vert[vi].cap,
                        v2: None,
                    });
                    self.edge[ei].pass |= 64;
                    let k = self.edge[ei].flow.min(*d);
                    self.edge[ei].flow -= k;
                    self.vert[vi].flow -= k;
                    self.vert[v].cap -= k;
                    self.vert[v].flow -= k;
                    dots += k;
                    *d -= k;
                }
            }
            if left != [0, 0] {
                return Err(BnsErr::CantSetBond);
            }
        } else {
            if self.vert[v1].flow < f12
                || self.vert[v2].flow < f12
                || self.vert[v1].cap < flow
                || self.vert[v2].cap < flow
            {
                return Err(BnsErr::CapFlow);
            }
            fcd.push(first);
            self.edge[ie].pass |= 64;
            for v in [v1, v2] {
                self.vert[v].flow -= f12;
                self.vert[v].cap -= flow;
            }
            self.edge[ie].flow = 0;
            self.edge[ie].cap = 0;
            dots = 2 * (f12 - flow);
        }
        Ok(dots)
    }

    fn restore_one_bond(&mut self, fcd: &[FlowChange]) {
        for c in fcd.iter().rev() {
            let e = &mut self.edge[c.iedge];
            e.flow = c.flow;
            e.cap = c.cap;
            e.pass = 0;
            let v = &mut self.vert[c.v1];
            v.flow = c.flow_st1;
            v.cap = c.cap_st1;
            v.pass = 0;
            if let Some((v2, f, cap)) = c.v2 {
                let v = &mut self.vert[v2];
                v.flow = f;
                v.cap = cap;
                v.pass = 0;
            }
        }
    }

    fn set_bonds_one_bond(
        &mut self,
        fcd: &[FlowChange],
        test_flow: i32,
        at: &mut [Atom],
        cf0: u32,
    ) -> Res<bool> {
        let cf0 = cf0 & !EF_CHNG_RSTR;
        if cf0 == 0 {
            return Ok(false);
        }
        let mut cf = cf0 & !EF_SET_NOSTEREO;
        let na = self.num_atoms;
        let new_flow = |net: &Net, k: usize, ie: usize| {
            if k == 0 && test_flow >= 0 { test_flow } else { net.edge[ie].flow }
        };
        if cf0 & EF_SET_NOSTEREO != 0 {
            for (k, c) in fcd.iter().enumerate() {
                let e = &self.edge[c.iedge];
                if e.pass == 0 {
                    continue;
                }
                let (v1, v2) = (e.n1, e.n1 ^ e.n12);
                if v1 < na && v2 < na && new_flow(self, k, c.iedge) != e.flow0 {
                    let moved = |v: usize| {
                        let x = &self.vert[v];
                        (x.cap0 == x.flow0) != (x.cap == x.flow)
                    };
                    if moved(v1) || moved(v2) {
                        cf |= EF_SET_NOSTEREO;
                    }
                }
            }
        }
        let mut changed = false;
        let mut err = None;
        for (k, c) in fcd.iter().enumerate().rev() {
            let ie = c.iedge;
            if self.edge[ie].pass == 0 {
                continue;
            }
            let nf = new_flow(self, k, ie);
            let e = &self.edge[ie];
            let (v1, v2) = (e.n1, e.n1 ^ e.n12);
            if v1 < na && v2 < na && cf != 0 && nf != e.flow0 {
                let [n1, n2] = e.neigh_ord;
                match self.set_atom_bond_type(ie, at[v1].bt[n1], nf - e.flow0, cf) {
                    Ok(Some(t)) => {
                        at[v1].bt[n1] = t;
                        at[v2].bt[n2] = t;
                        changed = true;
                    }
                    Ok(None) => {}
                    Err(x) => err = Some(x),
                }
            }
            self.edge[ie].pass = 0;
        }
        err.map_or(Ok(changed), Err)
    }

    /// `BnsTestAndMarkAltBonds`。
    pub fn mark_alt_bonds(&mut self, at: &mut [Atom], cf: u32) -> Res<i32> {
        let mut changes = 0;
        let rad = self.tot_cap > self.tot_flow;
        for i in 0..self.num_atoms {
            for j in 0..at[i].nbr.len() {
                if at[i].nbr[j] < i {
                    continue;
                }
                let ie = self.vert[i].iedge[j];
                if self.edge[ie].forbidden {
                    continue;
                }
                let mut lo = self.min_flow(ie);
                let hi = self.edge[ie].cap.min(MAX_BOND_EDGE_CAP);
                let cur = self.edge[ie].flow;
                if lo == hi {
                    if hi != 0 && rad {
                        lo = (hi - (self.tot_cap - self.tot_flow)).max(0);
                    } else {
                        continue;
                    }
                }
                for tf in lo..=hi {
                    if tf == cur || !need_test_flow(at[i].bt[j], tf, rad) {
                        continue;
                    }
                    let mut fcd = Vec::new();
                    match self.set_flow_one_bond(ie, tf, &mut fcd) {
                        Err(BnsErr::CantSetBond) => {
                            self.restore_one_bond(&fcd);
                            continue;
                        }
                        Err(e) => return Err(e),
                        Ok(dots) if dots > 0 => {
                            let r = self.run_search(cf)?;
                            if r > 0 {
                                if 2 * r == dots {
                                    changes +=
                                        i32::from(self.set_bonds_one_bond(&fcd, tf, at, cf)?);
                                    changes += self.set_bonds_from_flow(at, cf)? & 1;
                                }
                                self.restore_flow(cf & EF_CHNG_RSTR)?;
                            }
                            self.reinit_altp();
                        }
                        Ok(0) => {
                            changes += i32::from(self.set_bonds_one_bond(&fcd, tf, at, cf)?);
                        }
                        Ok(_) => {}
                    }
                    self.restore_one_bond(&fcd);
                }
            }
        }
        Ok(changes)
    }

    // ---- 群の仮想頂点 ----

    /// `ReInitBnStruct`: 仮想頂点を外し、初期の流れに戻す。
    pub fn reinit(&mut self, at: &[Atom]) {
        for vf in self.num_atoms..self.vert.len() {
            for kf in 0..self.vert[vf].iedge.len() {
                let ep = self.other(self.vert[vf].iedge[kf], vf);
                for k in 0..self.vert[ep].iedge.len() {
                    let ie = self.vert[ep].iedge[k];
                    let c = self.other(ie, ep);
                    let e = &mut self.edge[ie];
                    e.cap = e.cap0;
                    e.flow = e.flow0;
                    e.pass = 0;
                    self.vert[c].cap = self.vert[c].cap0;
                    self.vert[c].flow = self.vert[c].flow0;
                }
                let x = &mut self.vert[ep];
                x.cap = x.cap0;
                x.flow = x.flow0;
                x.ty &= VT_ATOM;
            }
        }
        self.vert.truncate(self.num_atoms);
        self.edge.truncate(self.num_bonds);
        for (v, a) in self.vert.iter_mut().zip(at) {
            v.iedge.truncate(a.nbr.len());
        }
        self.reinit_altp();
    }

    fn link_group(&mut self, v: usize, fict: usize, donor: bool) {
        let ie = self.edge.len();
        let flow = i32::from(donor);
        let e = Edge {
            n1: v,
            n12: v ^ fict,
            neigh_ord: [self.vert[v].iedge.len(), self.vert[fict].iedge.len()],
            cap: 1,
            cap0: 1,
            flow,
            flow0: flow,
            ..Edge::default()
        };
        self.edge.push(e);
        for x in [v, fict] {
            self.vert[x].iedge.push(ie);
            self.vert[x].flow += flow;
            self.vert[x].cap += flow;
        }
    }

    fn push_groups(&mut self, n: usize, ty: u32) -> usize {
        let base = self.vert.len();
        for _ in 0..n {
            self.vert.push(Vert { ty, ..Vert::default() });
        }
        base
    }

    /// `AddCGroups2BnStruct`。
    pub fn add_c_groups(&mut self, at: &[Atom], num_groups: usize) {
        if num_groups == 0 {
            return;
        }
        let base = self.push_groups(num_groups, VT_C_GROUP);
        for (v, a) in at.iter().enumerate() {
            if a.c_point == 0 {
                continue;
            }
            self.vert[v].ty |= VT_C_POINT;
            // C と同じ順序: 端点の容量を増やしてから結合の容量を見直す
            let donor = a.charge != 1;
            let cap = self.vert[v].cap + i32::from(donor);
            for k in 0..self.vert[v].iedge.len() {
                let ie = self.vert[v].iedge[k];
                let c = self.other(ie, v);
                if self.edge[ie].cap == 0 && c < self.num_atoms && self.vert[c].cap >= 1 {
                    self.edge[ie].cap = cap.min(self.vert[c].cap).min(MAX_BOND_EDGE_CAP);
                }
            }
            self.link_group(v, base + a.c_point - 1, donor);
        }
    }

    /// `AddTGroups2BnStruct`。`donor(i)` は端点 i が供与側か (端点でなければ None)。
    pub fn add_t_groups(
        &mut self,
        at: &[Atom],
        num_groups: usize,
        donor: impl Fn(usize) -> Option<bool>,
    ) -> Res<()> {
        if num_groups == 0 {
            return Ok(());
        }
        let base = self.push_groups(num_groups, VT_TGROUP);
        for (v, a) in at.iter().enumerate() {
            if a.endpoint == 0 {
                continue;
            }
            let d = donor(v).ok_or(BnsErr::Bond)?;
            self.vert[v].ty |= VT_ENDPOINT;
            for k in 0..self.vert[v].iedge.len() {
                let ie = self.vert[v].iedge[k];
                let c = self.other(ie, v);
                if self.edge[ie].cap == 0 && c < self.num_atoms && self.vert[c].cap >= 1 {
                    let bt = a.bt[k] & BOND_TYPE_MASK;
                    if matches!(bt, BOND_TAUTOM | BOND_ALTERN | BOND_ALT12NS | BOND_SINGLE) {
                        self.edge[ie].cap = 1;
                    }
                }
            }
            self.link_group(v, base + a.endpoint - 1, d);
        }
        Ok(())
    }

    /// 新しい群頂点を 1 つ作る (プロトン移動用; `Create[CT]GroupInBnStruct`)。
    pub fn new_group(&mut self, ty: u32) -> usize {
        self.push_groups(1, ty)
    }

    /// 端点を群頂点につなぐ (プロトン移動用)。流れの分だけ両端の容量も増やす。
    pub fn link_group_flow(&mut self, v: usize, fict: usize, cap: i32, flow: i32) {
        for x in [v, fict] {
            self.vert[x].flow += flow;
            self.vert[x].cap += flow;
        }
        for k in 0..self.vert[v].iedge.len() {
            let ie = self.vert[v].iedge[k];
            let c = self.other(ie, v);
            if self.edge[ie].cap == 0 && c < self.num_atoms && self.vert[c].cap >= 1 {
                self.edge[ie].cap =
                    self.vert[c].cap.min(self.vert[v].cap).min(MAX_BOND_EDGE_CAP);
            }
        }
        let ie = self.edge.len();
        self.edge.push(Edge {
            n1: v,
            n12: v ^ fict,
            neigh_ord: [self.vert[v].iedge.len(), self.vert[fict].iedge.len()],
            cap,
            cap0: cap,
            flow,
            flow0: flow,
            ..Edge::default()
        });
        self.vert[v].iedge.push(ie);
        self.vert[fict].iedge.push(ie);
    }

    /// 仮想頂点を外す。端点の容量・流れからは群との辺の分だけを引く
    /// (`RemoveLastGroupFromBnStruct`)。
    pub fn drop_groups(&mut self) {
        while self.vert.len() > self.num_atoms {
            let g = self.vert.pop().expect("group vertex");
            for &ie in g.iedge.iter().rev() {
                let e = self.edge.pop().expect("group edge");
                debug_assert_eq!(ie, self.edge.len());
                let v = &mut self.vert[e.n1];
                v.cap -= e.flow;
                v.flow -= e.flow;
                v.cap0 = v.cap;
                v.flow0 = v.flow;
                v.ty &= !VT_ACID;
                v.iedge.pop();
            }
        }
    }

    /// 結合に流れを通さない印を付ける。
    pub fn forbid(&mut self, i: usize, j: usize) {
        let e = self.vert[i].iedge[j];
        self.edge[e].forbidden = true;
    }

    /// `SetInitCapFlowToCurrent`。
    pub fn commit(&mut self) {
        for v in &mut self.vert {
            v.cap0 = v.cap;
            v.flow0 = v.flow;
        }
        for e in &mut self.edge {
            e.cap0 = e.cap;
            e.flow0 = e.flow;
        }
    }

    // ---- 交互路の存在判定 ----

    /// `GetGroupVertex`: 端点種別が合わないときは Err(Bond)。
    fn group_vertex(&self, v: usize, ty: u32) -> Res<Option<usize>> {
        if v >= self.num_atoms {
            return Ok(None);
        }
        let ty2 = match ty {
            VT_ENDPOINT => VT_TGROUP,
            VT_C_POINT => VT_C_GROUP,
            _ => 0,
        };
        if self.vert[v].ty & ty == ty {
            for &ie in self.vert[v].iedge.iter().rev() {
                let v2 = self.other(ie, v);
                if self.vert[v2].ty == ty2 {
                    return Ok((!self.edge[ie].forbidden).then_some(v2));
                }
            }
        }
        Err(BnsErr::Bond)
    }

    fn edge_to_group(&self, v: usize, ty: u32) -> Option<usize> {
        if v >= self.num_atoms {
            return None;
        }
        for &ie in self.vert[v].iedge.iter().rev() {
            if self.vert[self.other(ie, v)].ty == ty {
                return (!self.edge[ie].forbidden).then_some(ie);
            }
        }
        None
    }

    pub fn is_bns_endpoint(&self, v: usize) -> bool {
        if v < self.num_atoms && self.vert[v].ty & VT_ENDPOINT != 0 {
            for &ie in self.vert[v].iedge.iter().rev() {
                if self.vert[self.other(ie, v)].ty & VT_TGROUP != 0 {
                    return !self.edge[ie].forbidden;
                }
            }
        }
        false
    }

    fn add_st_cap(&mut self, v1: usize, v2: usize, dots: &mut i32, adj: bool, apc: &mut Apc) {
        let mut old = vec![self.vert[v1].cap];
        self.vert[v1].cap += 1;
        *dots += 1;
        if self.vert[v1].ty & VT_ANY_GROUP == 0 {
            for i in 0..self.vert[v1].iedge.len() {
                let ie = self.vert[v1].iedge[i];
                old.push(self.edge[ie].cap);
                let v = self.other(ie, v1);
                if (v == v2 && !adj) || self.vert[v].ty & VT_ANY_GROUP != 0 {
                    continue;
                }
                self.edge[ie].cap = self.vert[v].cap.min(self.vert[v1].cap).min(MAX_BOND_EDGE_CAP);
            }
        }
        apc.old_caps.push((v1, old));
    }

    fn set_for_alt_path(
        &mut self,
        v2: usize,
        v1: usize,
        ty: u32,
        mode: PathMode,
        apc: &mut Apc,
        fcd: &mut Vec<FlowChange>,
        dots: &mut i32,
    ) -> Res<SetPath> {
        use PathMode::*;
        let two_h = matches!(mode, Rem2hChg | Add2hChg | Rem2hTst | Add2hTst);
        if self.vert[v2].flow == 0 && !two_h {
            return Ok(SetPath::NoPath);
        }
        *dots = 0;
        let check = |d: i32| {
            if d < 0 || d % 2 != 0 { Err(BnsErr::SetAltp) } else { Ok(SetPath::Ok) }
        };
        if mode == Salt4v2 && ty & VT_ENDPOINT != 0 {
            if v1 == v2 {
                return Ok(SetPath::SameVertex);
            }
            let open = self.vert[v1].iedge.iter().any(|&ie| {
                let v = self.other(ie, v1);
                v != v2 && self.vert[v].cap > 0
            });
            if !open {
                return Ok(SetPath::NoPath);
            }
            let grp = |net: &Net, v: usize| -> Res<Option<usize>> {
                if net.vert[v].ty & ty == ty { net.group_vertex(v, ty) } else { Ok(None) }
            };
            let v1t = grp(self, v1)?;
            let v2t = grp(self, v2)?;
            if v1t.is_some() && v1t == v2t {
                return Ok(SetPath::SameTGroup);
            }
            if let Some(t) = v1t {
                let x = self.add_new_vertex(t, 1, 0, dots);
                apc.new_vert.push(x);
            }
            if v2t.is_none() {
                let x = self.add_new_vertex(v2, 1, 0, dots);
                apc.new_vert.push(x);
            }
            if v1t.is_none() {
                self.add_st_cap(v1, v2t.unwrap_or(v2), dots, false, apc);
            }
            if let Some(t) = v2t {
                self.add_st_cap(t, v1t.unwrap_or(v1), dots, false, apc);
            }
            return check(*dots);
        }
        if two_h {
            let donors = matches!(mode, Rem2hChg | Rem2hTst);
            let probe = |net: &Net, a: usize, b: usize| {
                let (mut n, mut adj) = (false, false);
                for &ie in &net.vert[a].iedge {
                    let v = net.other(ie, a);
                    let f = net.edge[ie].flow;
                    n |= if donors { net.vert[v].cap > 0 } else { f > 0 };
                    adj |= donors && v == b && f < MAX_BOND_EDGE_CAP;
                }
                (n, adj)
            };
            let (n, adj) = probe(self, v1, v2);
            if !n && !adj {
                return Ok(SetPath::NoPath);
            }
            let (n, adj) = probe(self, v2, v1);
            if !n && !adj {
                return Ok(SetPath::NoPath);
            }
            let grp = |net: &Net, v: usize| {
                if net.vert[v].ty & ty == ty {
                    net.group_vertex(v, ty).unwrap_or(None)
                } else {
                    None
                }
            };
            let v1t = grp(self, v1);
            let v2t = grp(self, v2);
            let a1 = v1t.unwrap_or(v1);
            let a2 = v2t.unwrap_or(v2);
            let cap = if v1t.is_some() && v1t == v2t { 2 } else { 1 };
            let set1 = donors == v1t.is_some();
            let set2 = donors == v2t.is_some();
            if set1 {
                let x = self.add_new_vertex(a1, cap, 0, dots);
                apc.new_vert.push(x);
            }
            if set2 && cap == 1 {
                let x = self.add_new_vertex(a2, cap, 0, dots);
                apc.new_vert.push(x);
            }
            if !set1 {
                self.add_st_cap(a1, a2, dots, adj, apc);
            }
            if !set2 {
                self.add_st_cap(a2, a1, dots, adj, apc);
            }
            return check(*dots);
        }
        if mode == RemProton
            && self.vert[v1].ty & VT_ANY_GROUP != 0
            && self.vert[v2].ty & VT_ANY_GROUP != 0
        {
            if self.vert[v1].ty & VT_C_GROUP != 0
                && self.vert[v1].flow == 2 * self.vert[v1].iedge.len() as i32
            {
                return Ok(SetPath::NoPath);
            }
            let x = self.add_new_vertex(v2, 1, 0, dots);
            apc.new_vert.push(x);
            self.add_st_cap(v1, v2, dots, false, apc);
            return Ok(SetPath::Ok);
        }
        if ty & VT_ENDPOINT != 0 {
            for (v, gt, f) in [
                (v1, VT_C_GROUP, 1),
                (v2, VT_C_GROUP, 1),
                (v1, VT_TGROUP, 1),
                (v2, VT_TGROUP, 0),
            ] {
                if let Some(ie) = self.edge_to_group(v, gt) {
                    *dots += self.set_flow_one_bond(ie, f, fcd)?;
                }
            }
        }
        let x = self.add_new_vertex(v2, 1, 0, dots);
        apc.new_vert.push(x);
        self.add_st_cap(v1, v2, dots, false, apc);
        check(*dots)
    }

    fn restore_after_path(&mut self, apc: &Apc, keep_flow: bool) {
        let old_caps = |net: &mut Net| {
            for (v, caps) in apc.old_caps.iter().rev() {
                if keep_flow && net.vert[*v].flow > caps[0] {
                    continue;
                }
                net.vert[*v].cap = caps[0];
                for (j, &c) in caps[1..].iter().enumerate() {
                    if let Some(&ie) = net.vert[*v].iedge.get(j) {
                        net.edge[ie].cap = c;
                    }
                }
            }
        };
        if !keep_flow {
            old_caps(self);
        }
        for &vn in apc.new_vert.iter().rev() {
            for ie in std::mem::take(&mut self.vert[vn].iedge) {
                let vo = self.other(ie, vn);
                if keep_flow {
                    let f = self.edge[ie].flow;
                    self.vert[vo].flow -= f;
                    self.vert[vo].cap -= f;
                }
                self.vert[vo].iedge.pop();
                self.edge.pop();
            }
            self.vert.pop();
        }
        if keep_flow {
            old_caps(self);
        }
    }

    /// `bExistsAltPath`。戻り値は C と同じ (bit0 = 経路あり, bit1 = 結合変更,
    /// 4 の位以上 = 余剰流量)。
    ///
    /// `vd` は二重結合側 (受容体)、`vs` は単結合側 (供与体)。
    pub fn exists_alt_path(
        &mut self,
        at: &mut Vec<Atom>,
        vd: usize,
        vs: usize,
        mode: PathMode,
        hook: &mut dyn PathHook,
    ) -> Res<i32> {
        use PathMode::*;
        let (ty, cf) = match mode {
            Tautom => (VT_ENDPOINT, EF_CHNG_RSTR),
            Charge => (VT_C_POINT, EF_CHNG_RSTR | EF_ALTR_BONDS),
            Salt4 | Salt4v2 | Rem2hChg | Add2hChg => (VT_ENDPOINT, EF_CHNG_RSTR | EF_ALTR_BONDS),
            Rem2hTst | Add2hTst => (VT_ENDPOINT, EF_CHNG_RSTR),
            RemProton => (0, EF_SAVE_ALL | EF_UPD_H_CHARGE | EF_ALTR_NS),
        };
        if ty == VT_ENDPOINT {
            // (vs は供与体か, vd は供与体か)
            let (sd, dd) = match mode {
                Rem2hChg | Rem2hTst => (true, true),
                Add2hChg | Add2hTst => (false, false),
                _ => (true, false),
            };
            for (v, want) in [(vs, sd), (vd, dd)] {
                let already =
                    if mode == Tautom { at[v].endpoint != 0 } else { self.is_bns_endpoint(v) };
                if !already && hook.donor(at, v) != Some(want) {
                    return Ok(0);
                }
            }
        }
        self.set_rad_endpoints2().inspect_err(|_| self.rad_edges.clear())?;
        let mut apc = Apc::default();
        let mut fcd = Vec::new();
        let mut dots = 0;
        let mut success = 0;
        let mut n_delta = 0;
        let mut err = None;
        let adjust_rad = mode == RemProton;
        match self.set_for_alt_path(vd, vs, ty, mode, &mut apc, &mut fcd, &mut dots) {
            Ok(SetPath::NoPath) => {
                self.remove_rad_endpoints(None)?;
                return Ok(0);
            }
            Ok(SetPath::SameVertex) => {
                self.remove_rad_endpoints(None)?;
                return Ok(1);
            }
            Ok(SetPath::SameTGroup) => success = 1,
            Err(BnsErr::CantSetBond) => {}
            Err(e) => return Err(e),
            Ok(SetPath::Ok) => {
                match self.path_search(at, vd, vs, cf, dots, &fcd, adjust_rad, hook) {
                    Ok((s, d)) => {
                        success = s;
                        n_delta = d;
                    }
                    Err(e) => err = Some(e),
                }
            }
        }
        self.restore_after_path(&apc, cf & EF_UPD_H_CHARGE != 0);
        self.restore_one_bond(&fcd);
        let r = self.remove_rad_endpoints(if adjust_rad { Some(at) } else { None });
        self.reinit_altp();
        if let Some(e) = err {
            return Err(e);
        }
        r?;
        Ok(success + 4 * n_delta)
    }

    #[allow(clippy::too_many_arguments)]
    fn path_search(
        &mut self,
        at: &mut Vec<Atom>,
        vd: usize,
        vs: usize,
        cf: u32,
        dots: i32,
        fcd: &[FlowChange],
        adjust_rad: bool,
        hook: &mut dyn PathHook,
    ) -> Res<(i32, i32)> {
        let r = self.run_search(cf)?;
        if r <= 0 {
            return Ok((0, 0));
        }
        let mut err = None;
        let (mut success, mut n_delta) = (0, 0);
        if 2 * r >= dots {
            n_delta = 2 * r - dots;
            let upd = cf & EF_UPD_H_CHARGE != 0;
            let moves = if upd { self.h_charge_moves()? } else { Vec::new() };
            if upd {
                hook.move_h_charge(at, &moves);
            }
            if upd || hook.accept(self, vs, vd)? {
                let a = self.set_bonds_one_bond(fcd, -1, at, cf);
                let b = self.set_bonds_from_flow(at, cf);
                match (a, b) {
                    (Ok(a), Ok(b)) => {
                        if !a && b & 1 == 0 {
                            success = 1;
                        } else if cf & (EF_ALTR_BONDS | EF_UPD_H_CHARGE) != 0 {
                            success = 3;
                        } else {
                            err = Some(BnsErr::Bond);
                        }
                    }
                    (Err(e), _) | (_, Err(e)) => err = Some(e),
                }
                if err.is_none() && upd {
                    if adjust_rad {
                        self.restore_radicals_only(at);
                    }
                    hook.retype(at, &moves);
                    self.eliminate_plus_minus();
                }
            }
        }
        self.restore_flow(cf & EF_CHNG_RSTR)?;
        err.map_or(Ok((success, n_delta)), Err)
    }

    /// 経路上で H 数・電荷が変わる原子 (原子, ΔH, Δ電荷)。
    fn h_charge_moves(&self) -> Res<Vec<(usize, i32, i32)>> {
        let na = self.num_atoms as i32;
        let mut out = Vec::new();
        for pass in (0..self.num_altp).rev() {
            let ap = &self.altp[pass];
            let (mut v0, mut v1, mut delta) = (NO_VERTEX, ap.start, ap.delta);
            for &(n1, _) in &ap.path {
                let v2 = self.other(self.vert[v1 as usize].iedge[n1], v1 as usize) as i32;
                if v1 < na && (v0 >= na || v2 >= na) {
                    let (mut dh, mut dc) = (0, 0);
                    for (v, sg) in [(v0, -1), (v2, 1)] {
                        if v >= na {
                            let t = self.vert[v as usize].ty;
                            if t & VT_TGROUP != 0 {
                                dh += sg * delta;
                            } else if t & VT_C_GROUP != 0 {
                                dc -= sg * delta;
                            }
                        }
                    }
                    if dh != 0 || dc != 0 {
                        out.push((v1 as usize, dh, dc));
                    }
                }
                delta = -delta;
                v0 = v1;
                v1 = v2;
            }
            if v1 != ap.end {
                return Err(BnsErr::Program);
            }
        }
        Ok(out)
    }

    /// `EliminatePlusMinusChargeAmbiguity`。
    fn eliminate_plus_minus(&mut self) {
        let na = self.num_atoms;
        for pass in (0..self.num_altp).rev() {
            let ap = self.altp[pass].clone();
            let (mut v0, mut v1) = (None::<usize>, ap.start as usize);
            for &(n1, _) in &ap.path {
                let v2 = self.other(self.vert[v1].iedge[n1], v1);
                let cg = |v: usize| v >= na && self.vert[v].ty & VT_C_GROUP != 0;
                if v1 < na && (v0.is_some_and(cg) || cg(v2)) {
                    let (mut pos, mut neg, mut found) = (None, None, 0);
                    for &ie in self.vert[v1].iedge.iter().rev() {
                        if pos.is_some() && neg.is_some() {
                            break;
                        }
                        let v = self.other(ie, v1);
                        if self.vert[v].ty & VT_C_GROUP != 0 {
                            found += 1;
                            if self.vert[v].ty & VT_C_NEGATIVE != 0 {
                                neg = Some((v, ie));
                            } else {
                                pos = Some((v, ie));
                            }
                        }
                    }
                    if let (2, Some((vp, ep)), Some((vn, en))) = (found, pos, neg) {
                        let d = self.edge[en].flow - self.edge[ep].flow;
                        if d > 0 {
                            self.edge[ep].flow += d;
                            self.vert[vp].cap += d;
                            self.vert[vp].flow += d;
                            self.edge[en].flow -= d;
                            self.vert[vn].cap -= d;
                            self.vert[vn].flow -= d;
                        }
                    }
                }
                v0 = Some(v1);
                v1 = v2;
            }
        }
    }

    /// `MarkAtomsAtTautGroups`: 塩型の移動で経路の端になる 4 原子を求める。
    /// ちょうど 4 原子でなければ None。
    pub fn atoms_at_t_groups(
        &self,
        marked: &dyn Fn(usize) -> bool,
        end1: usize,
        end2: usize,
    ) -> Res<Option<Vec<usize>>> {
        let na = self.num_atoms as i32;
        let (mut end1, mut end2) = (end1 as i32, end2 as i32);
        let mut deltas: Vec<(i32, usize)> = Vec::new();
        let mut found: Vec<usize> = Vec::new();
        for pass in (0..self.num_altp).rev() {
            let ap = &self.altp[pass];
            found.clear();
            if end1 != ap.start && end1 != ap.end {
                end1 = -1;
            }
            if end2 != ap.start && end2 != ap.end {
                end2 = -1;
            }
            let mut v1 = ap.start;
            let mut delta = ap.delta;
            let grp = |v: i32| v >= na && self.vert[v as usize].ty & (VT_TGROUP | VT_TEMP) != 0;
            for &(n1, _) in &ap.path {
                let v2 = self.other(self.vert[v1 as usize].iedge[n1], v1 as usize) as i32;
                if grp(v1) && v2 < na {
                    deltas.push((delta, v2 as usize));
                } else if grp(v2) && v1 < na {
                    deltas.push((delta, v1 as usize));
                } else if v1 == end1 || (v1 == end2 && v2 < na) {
                    deltas.push((-delta, v1 as usize));
                } else if v2 == end1 || (v2 == end2 && v1 < na) {
                    deltas.push((-delta, v2 as usize));
                }
                delta = -delta;
                v1 = v2;
            }
            if v1 != ap.end {
                return Err(BnsErr::Program);
            }
            let mut last = None;
            let mut pairs = Vec::new();
            let mut num = 0;
            for i in 1..deltas.len() {
                if deltas[i - 1].0.signum() * deltas[i].0.signum() > 0 {
                    if last == Some(i - 1) {
                        return Ok(None);
                    }
                    for v in [deltas[i - 1].1, deltas[i].1] {
                        num += i32::from(!marked(v));
                        pairs.push(v);
                    }
                    last = Some(i);
                }
            }
            if num != 4 {
                return Ok(None);
            }
            for v in pairs {
                if !marked(v) && !found.contains(&v) {
                    found.push(v);
                }
            }
        }
        Ok(Some(found))
    }
}

/// 交互路探索から化学的な判断を呼び出すための窓口。
pub(super) trait PathHook {
    /// 端点なら Some(供与体か)。
    fn donor(&self, at: &[Atom], v: usize) -> Option<bool>;
    /// H・電荷を経路に沿って動かす。
    fn move_h_charge(&mut self, _at: &mut [Atom], _moves: &[(usize, i32, i32)]) {}
    /// 動かした原子の種別を数え直す。
    fn retype(&mut self, _at: &mut [Atom], _moves: &[(usize, i32, i32)]) {}
    /// 経路を採用するか (塩型の移動で 4 原子を記録する)。
    fn accept(&mut self, _net: &Net, _vs: usize, _vd: usize) -> Res<bool> {
        Ok(true)
    }
}

fn set_radical_from_free(a: &mut Atom, d: i32) {
    match d {
        0 if a.radical == RADICAL_DOUBLET => a.radical = 0,
        1 => a.radical = RADICAL_DOUBLET,
        _ => {}
    }
}

fn need_test_flow(bond: u8, flow: i32, nonstereo: bool) -> bool {
    let ty = bond & BOND_TYPE_MASK;
    let m = bond & BOND_MARK_MASK;
    if m == 0 && ty != BOND_ALTERN && ty != BOND_ALT12NS {
        return true;
    }
    let alt12 = m == MARK_ALT12NS || (!nonstereo && m == MARK_ALT12);
    !match flow {
        0 => alt12 || m == MARK_ALT123 || m == MARK_ALT13,
        1 => alt12 || m == MARK_ALT123 || m == MARK_ALT23,
        2 => m == MARK_ALT13 || m == MARK_ALT123 || m == MARK_ALT23,
        _ => false,
    }
}
