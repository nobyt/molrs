// Portions ported from IUPAC-InChI v1.07 (ichi_bns.c, ichitaut.c, ichiqueu.c, ichinorm.c).
// Copyright (c) 2024 InChI Project.
// Licensed under the MIT License; see THIRD_PARTY_LICENSES.md.

//! 可動 H・可動電荷の正規化 (公式 InChI `ichi_bns.c`・`ichitaut.c`・
//! `ichiqueu.c` の移植、I136)。
//!
//! 1 成分ごとに次の順で行う (`mark_alt_bonds_and_taut_groups`):
//!
//! 1. プロトンの除去・付加で成分をできるだけ中性にする ([`Mover`])
//! 2. 正電荷が動ける原子を電荷群にまとめる
//! 3. 交互結合に印を付ける
//! 4. H が動ける原子を互変異性群にまとめる (1,3 移動と環経由の移動)
//! 5. 酸・塩の間で H と負電荷が動ける原子を同じ群に入れる
//!
//! 走査順と、群ができるたびにネットワークを作り直す点が結果に影響するので、
//! C 実装の順序をそのまま守っている。

use super::network::*;
use super::preclean::{back, ion_group, is_metal, nm_bonds, nm_neigh, nm_valence};
use super::preclean::{C, N, O, P, S, SE, TE};
use super::valence::el_valence;

// ---- 原子の種別 (`GetAtomChargeType`) ----

const T_CO: u32 = 0x0001;
const T_S: u32 = 0x0002;
const T_OO: u32 = 0x0004;
const T_ZOO: u32 = 0x0008;
const T_NO: u32 = 0x0010;
const T_N_O: u32 = 0x0020;
const T_N: u32 = 0x0040;
const T_P: u32 = 0x0080;
const T_NEG_O: u32 = 0x0100;
const T_ZO: u32 = 0x0200;
const T_OH_MINUS: u32 = 0x0400;
const T_O_PLUS: u32 = 0x0800;
const T_PROTON: u32 = 0x1000;
const T_HAL_ANION: u32 = 0x2000;
const T_HAL_ACID: u32 = 0x4000;
const T_NP_MINUS: u32 = 0x8000;

const B_NP_PLUS: u32 = 1;
const B_NP_PROTON: u32 = 1 << 1;
const B_NP_H: u32 = 1 << 2;
const B_N_MINUS: u32 = 1 << 3;
const B_NP: u32 = 1 << 4;
const B_ON: u32 = 1 << 5;
const B_COH: u32 = 1 << 6;
const B_CSH: u32 = 1 << 7;
const B_ZOH: u32 = 1 << 8;
const B_OOH: u32 = 1 << 9;
const B_ZOOH: u32 = 1 << 10;
const B_NOH: u32 = 1 << 11;
const B_N_OH: u32 = 1 << 12;
const B_CO: u32 = 1 << 13;
const B_ZO: u32 = 1 << 14;
const B_NO: u32 = 1 << 15;
const B_N_O: u32 = 1 << 16;
const B_CO_MINUS: u32 = 1 << 17;
const B_CS_MINUS: u32 = 1 << 18;
const B_ZO_MINUS: u32 = 1 << 19;
const B_OO_MINUS: u32 = 1 << 20;
const B_ZOO_MINUS: u32 = 1 << 21;
const B_NO_MINUS: u32 = 1 << 22;
const B_N_O_MINUS: u32 = 1 << 23;
const B_O_MINUS: u32 = 1 << 24;
const B_OH_PLUS: u32 = 1 << 25;
const B_O_PLUS: u32 = 1 << 26;
const B_PROTON: u32 = 1 << 27;
const B_HAL_ANION: u32 = 1 << 28;
const B_HAL_ACID: u32 = 1 << 29;
const B_ERRORS: u32 = 1 << 30;

/// N/P の状態すべて (ビット 0〜4) と O/S の状態すべて (6〜23)。
const M_NP: u32 = 0x1f;
const M_OS: u32 = 0x00ff_ffc0;
const T_OS: u32 = T_CO | T_S | T_OO | T_ZOO | T_NO | T_ZO;
const T_ACIDIC: u32 = T_CO | T_S | T_OO | T_ZOO | T_NO;
/// 酸性度の高い O (カルボニル・オキシム型)
const M_ACID: u32 = B_CO | B_NO;
const T_ACID: u32 = T_CO | T_NO;

/// プロトンを外せる種別 (`ArTypMask`) と付けられる種別 (`AaTypMask`)。
const REMOVABLE: [(u32, u32); 1] = [(
    T_CO | T_S | T_OO | T_ZOO | T_NO | T_HAL_ACID,
    B_COH | B_CSH | B_OOH | B_ZOOH | B_NOH | B_HAL_ACID,
)];
const ADDABLE: [(u32, u32); 2] = [
    (
        T_CO | T_S | T_OO | T_ZOO | T_NO | T_OH_MINUS | T_HAL_ANION,
        B_CO_MINUS | B_CS_MINUS | B_OO_MINUS | B_ZOO_MINUS | B_NO_MINUS | B_O_MINUS | B_HAL_ANION,
    ),
    (T_NP_MINUS, B_N_MINUS),
];

fn chalcogen(el: u8) -> bool {
    matches!(el, O | S | SE | TE)
}

/// `detect_unusual_el_valence`。
fn unusual_valence(a: &Atom) -> bool {
    if a.nbr.is_empty() && a.num_h == 0 {
        return false;
    }
    if !(-2..=2).contains(&a.charge) || el_valence(a.el, a.charge, 0) == 0 {
        return a.cbv != a.val();
    }
    let adj = match a.radical {
        2 => 1,
        1 | 3 => 2,
        _ => 0,
    };
    !(0..5).any(|k| {
        let v = el_valence(a.el, a.charge, k) - adj;
        v > 0 && v == a.cbv + a.num_h
    })
}

/// 荷電状態ごとの原子数の集計。
#[derive(Default, Clone)]
struct Totals {
    n: [i32; 31],
    charge: i32,
    charged: i32,
}

/// `GetAtomChargeType`: (種別, 状態ビット)。`count` があれば集計に `sign` 倍で
/// 足す。
fn atom_type(at: &[Atom], i: usize, count: Option<(&mut Totals, i32)>) -> (u32, u32) {
    let Some((ty, mask)) = classify(at, i) else { return (0, 0) };
    if let Some((t, sign)) = count {
        if mask & B_ERRORS != 0 {
            t.n[30] += 1;
        } else {
            for (b, n) in t.n.iter_mut().enumerate() {
                if mask >> b & 1 != 0 {
                    *n += sign;
                }
            }
        }
        if at[i].charge != 0 {
            t.charge += sign * at[i].charge;
            t.charged += sign;
        }
    }
    if mask & B_ERRORS != 0 { (0, mask) } else { (ty, mask) }
}

/// [`atom_type`] の本体。`None` は集計にも入れない原子。
fn classify(at: &[Atom], i: usize) -> Option<(u32, u32)> {
    let a = &at[i];
    if a.radical > 1 || is_metal(a.el) || a.charge.abs() > 1 {
        return None;
    }
    let alone = a.nbr.is_empty();
    let halogen = matches!(a.el, 9 | 17 | 35 | 53);
    if alone && a.charge == 1 && a.num_h == 0 && a.el == 1 {
        return Some((T_PROTON, B_PROTON));
    }
    if alone && a.charge == -1 && a.num_h == 0 && halogen {
        return Some((T_HAL_ANION, B_HAL_ANION));
    }
    if alone
        && a.charge == 0
        && ((a.num_h == 1 && halogen) || (a.num_h == 2 && chalcogen(a.el)))
    {
        return Some((T_HAL_ACID, B_HAL_ACID));
    }
    if unusual_valence(a) {
        return None;
    }
    let (mut z, mut m, mut o, mut terminal_o) = (0, 0, 0, 0);
    for &n in &a.nbr {
        let b = &at[n];
        if b.charge.abs() > 1 {
            return None;
        }
        if b.charge != 0 && a.charge != 0 {
            return Some((0, 0)); // 種別なしで電荷だけ数える
        }
        if unusual_valence(b) {
            return None;
        }
        z += i32::from(is_z(b.el));
        m += i32::from(is_metal(b.el));
        o += i32::from(b.el == O);
        if a.el == N
            && a.val() == 2
            && a.charge == 0
            && b.val() == 1
            && b.cbv == 2
            && chalcogen(b.el)
        {
            terminal_o += 1;
        }
    }
    if chalcogen(a.el) {
        if a.charge == 1 {
            return Some((T_O_PLUS, if a.num_h > 0 { B_OH_PLUS } else { B_O_PLUS }));
        }
        if a.val() > 1 {
            return None;
        }
        if alone {
            return Some(if a.charge == -1 && a.num_h == 1 {
                (T_OH_MINUS, B_O_MINUS)
            } else {
                (0, 0)
            });
        }
        if z == 0 && o == 0 {
            return if m == a.val() { None } else { Some((0, 0)) };
        }
        return Some(chalcogen_type(at, i));
    }
    if matches!(a.el, N | P) && a.val() <= 3 && a.cbv + a.num_h == 3 + a.charge {
        if !alone && z == 0 {
            return if m == a.val() { None } else { Some((0, 0)) };
        }
        let mut ty = if a.el == N { T_N } else { T_P };
        let mut mask = 0;
        match a.charge {
            -1 if a.el == N => {
                mask = B_N_MINUS;
                if a.num_h > 0 {
                    mask |= B_NP_H;
                } else if a.val() == 1 && a.cbv >= 2 && a.bt[0] & BOND_MARK_MASK != 0 {
                    ty |= T_NP_MINUS;
                }
            }
            -1 => {}
            0 if a.num_h > 0 => mask = B_NP_H,
            0 => mask = if terminal_o == 1 { B_ON } else { B_NP },
            _ if a.num_h > 0 => mask = B_NP_PROTON,
            _ if a.cbv > a.val() => mask = B_NP_PLUS,
            _ => ty = 0,
        }
        return Some((ty, mask));
    }
    Some((0, 0))
}

fn is_z(el: u8) -> bool {
    matches!(el, C | N | P | 33 | 51 | S | SE | TE | 17 | 35 | 53)
}

/// 重原子 1 個に付いた O/S/Se/Te の種別。
fn chalcogen_type(at: &[Atom], i: usize) -> (u32, u32) {
    let a = &at[i];
    let b = &at[a.nbr[0]];
    // (OH, O-, それ以外) の状態から選ぶ
    let pick = |oh: u32, om: u32, other: u32| {
        if a.num_h == 1 {
            oh
        } else if a.charge == -1 {
            om
        } else {
            other
        }
    };
    let saturated = b.cbv == b.val();
    if b.charge == 0 && b.el == C && b.cbv > b.val() {
        let other = if a.num_h == 0 && a.charge == 0 { B_CO } else { B_ERRORS };
        (T_CO, pick(B_COH, B_CO_MINUS, other))
    } else if b.charge == 0 && chalcogen(b.el) && saturated {
        (T_OO, pick(B_OOH, B_OO_MINUS, B_ERRORS))
    } else if b.charge == 0 && saturated && b.el == C && a.el != O {
        (T_S, pick(B_CSH, B_CS_MINUS, B_ERRORS))
    } else if b.el == N && b.val() == 2 && (b.num_h == 0 || (b.num_h == 1 && b.charge == 1)) {
        let other = if b.charge >= 0 { B_NO } else { B_ERRORS };
        (T_NO, pick(B_NOH, B_NO_MINUS, other))
    } else if b.el == N {
        let other = if b.charge == 1 { B_N_O } else { B_ERRORS };
        (T_N_O, pick(B_N_OH, B_N_O_MINUS, other))
    } else if b.el != C && b.el != O && !is_metal(b.el) && b.cbv > b.val() {
        // Z(=O)-O: 隣に他の =O があれば酸
        let zox = b.nbr.iter().any(|&n| {
            let x = &at[n];
            n != i && x.val() == 1 && x.cbv == 2 && x.charge == 0 && x.radical == 0 && chalcogen(x.el)
        });
        if a.cbv == 1 && zox {
            (T_ZOO, pick(B_ZOOH, B_ZOO_MINUS, B_ERRORS))
        } else {
            let other = if a.num_h == 0 { B_ZO } else { B_ERRORS };
            (T_ZO, pick(B_ZOH, B_ZO_MINUS, other))
        }
    } else if a.charge == -1 && !is_metal(b.el) {
        (T_NEG_O, B_O_MINUS)
    } else {
        (0, 0)
    }
}

fn type_is(at: &[Atom], i: usize, ty: u32, mask: u32) -> bool {
    let (t, m) = atom_type(at, i, None);
    t & ty != 0 && m & mask != 0
}

// ---- 端点と電荷点 ----

/// `ENDPOINT_INFO`。
struct Endpoint {
    valence: i32,
    /// H を渡す側か (偽なら受け取る側)
    donor: bool,
    /// H と負電荷を除いた結合次数
    neutral_bonds: i32,
    charged: bool,
}

const SUB_H_ACCEPT: u8 = 4;
const SUB_H_DONOR: u8 = 8;
const SUB_NEUTRAL: u8 = 16;

/// `nGetEndpointInfo`: 可動 H の端点になれるか。
fn endpoint_info(at: &[Atom], i: usize) -> Option<Endpoint> {
    let a = &at[i];
    let ev = endpoint_valence(a.el);
    if a.radical > 1 || ev <= a.val() {
        return None;
    }
    if a.charge == 0 || a.charge == -1 {
        let mobile = a.num_h - a.charge;
        if ev < a.cbv || mobile + a.cbv != ev {
            return None;
        }
        let donor = match a.cbv - a.val() {
            0 => true,
            1 => false,
            _ => return None,
        };
        return Some(Endpoint { valence: ev, donor, neutral_bonds: ev - mobile, charged: false });
    }
    if a.c_point == 0 {
        return None;
    }
    let (_, sub) = charge_type(at, i)?;
    let donor = if sub & SUB_H_ACCEPT != 0 {
        false
    } else if sub & SUB_H_DONOR != 0 {
        true
    } else {
        return None;
    };
    Some(Endpoint { valence: ev, donor, neutral_bonds: ev - a.num_h, charged: a.charge != 0 })
}

/// `GetChargeType`: 正電荷を持てる (受け取れる) 原子の (元素別種別, 状態)。
fn charge_type(at: &[Atom], i: usize) -> Option<(u8, u8)> {
    let a = &at[i];
    if a.charge.abs() > 1 {
        return None;
    }
    if a.charge != 0
        && a.nbr.iter().any(|&n| {
            let q = at[n].charge;
            (q + a.charge).abs() < (q - a.charge).abs() && at[n].endpoint == 0
        })
    {
        return None;
    }
    let (ty, neutral) = match a.el {
        N => (0, 3),
        P => (1, 3),
        O => (2, 2),
        S => (3, 2),
        SE => (4, 2),
        TE => (5, 2),
        _ => return None,
    };
    if ty >= 2 && !(a.val() == 2 && a.num_in_ring >= 5) {
        return None;
    }
    Some((ty, c_point_state(a, neutral)?))
}

/// `bCanBeACPoint` (中性での結合次数と原子価は、対象元素では常に等しい)。
fn c_point_state(a: &Atom, neutral: i32) -> Option<u8> {
    let taut = endpoint_valence(a.el) != 0;
    if a.charge == 1 {
        if a.val() >= a.cbv || a.cbv + a.num_h != neutral + 1 {
            return None;
        }
        let bonds = a.val() + a.num_h;
        return if bonds == neutral {
            Some(if a.val() == neutral || !taut { 0 } else { SUB_H_DONOR | 1 })
        } else if bonds == neutral - 1 {
            Some(match (taut, a.num_h > 0) {
                (false, _) => 0,
                (true, true) => SUB_H_ACCEPT | 1,
                (true, false) => SUB_H_ACCEPT,
            })
        } else {
            None
        };
    }
    let neg = -a.charge;
    if a.cbv + a.num_h + neg != neutral {
        return None;
    }
    let bonds = a.val() + a.num_h + neg;
    if bonds == neutral {
        Some(if a.val() == neutral || !taut {
            SUB_NEUTRAL
        } else if a.num_h > 0 {
            SUB_NEUTRAL | SUB_H_DONOR
        } else {
            SUB_NEUTRAL | SUB_H_ACCEPT
        })
    } else if bonds == neutral - 1 {
        Some(if taut { SUB_NEUTRAL | SUB_H_ACCEPT | 2 } else { SUB_NEUTRAL })
    } else {
        None
    }
}

/// `bIsCenterPointStrict`: H の移動を仲介する中心になれるか。
fn is_center(a: &Atom) -> bool {
    if a.val() == a.cbv {
        let ev = endpoint_valence(a.el);
        return ev != 0
            && ((ev > a.val() && (a.num_h > 0 || a.charge == -1))
                || (a.charge == 0 && a.c_point != 0));
    }
    a.val() + 1 == a.cbv && matches!(a.el, C | N | P | 33 | 51)
}

// ---- 群 ----

/// 互変異性群。番号は `Taut::t` の添字 + 1。
#[derive(Clone, Default)]
struct TGroup {
    /// 可動 H と負電荷の合計、そのうち負電荷
    num: [i32; 2],
    n: usize,
}

#[derive(Clone, Default)]
struct CGroup {
    points: i32,
    charged: i32,
}

/// `T_ENDPOINT`。
#[derive(Clone)]
struct Ep {
    atom: usize,
    group: usize,
    equ: usize,
    num: [i32; 2],
}

type BondPos = (usize, usize);

fn endpoint_of(at: &[Atom], i: usize) -> Ep {
    let neg = i32::from(at[i].charge == -1);
    Ep {
        atom: i,
        group: at[i].endpoint,
        equ: 0,
        num: if at[i].endpoint != 0 { [0, 0] } else { [neg + at[i].num_h, neg] },
    }
}

fn mobile(a: &Atom) -> i32 {
    a.num_h + i32::from(a.charge == -1)
}

const SALT_DONOR_H: u8 = 1;
const SALT_DONOR_NEG: u8 = 2;
const SALT_ACCEPTOR: u8 = 4;
const SALT_P_DONOR: u8 = 8;
const SALT_P_ACCEPTOR: u8 = 16;

#[derive(Clone, Default)]
struct SaltCand {
    atom: usize,
    ty: i32,
    sub: u8,
    endpoint: usize,
}

/// H の供与・受容だけを答える [`PathHook`] (電荷は動かさない経路用)。
struct Donors;

impl PathHook for Donors {
    fn donor(&self, at: &[Atom], v: usize) -> Option<bool> {
        endpoint_info(at, v).map(|e| e.donor)
    }
}

/// プロトンと電荷を実際に動かす [`PathHook`]。
#[derive(Default)]
struct Mover {
    totals: Totals,
    /// 外したプロトン数 (付けた分は負)
    removed: i32,
}

/// `AddOrRemoveExplOrImplH`。
fn change_h(a: &mut Atom, delta: i32, removed: &mut i32) {
    if delta >= 0 {
        a.num_h += delta;
        // C は個数によらず 1 だけ数える
        *removed -= i32::from(delta > 0);
        return;
    }
    let mut left = -delta;
    let plain = left.min((a.num_h - a.iso_h.iter().sum::<i32>()).max(0));
    a.num_h -= plain;
    *removed += plain;
    left -= plain;
    for h in &mut a.iso_h {
        let k = left.min(*h).min(a.num_h);
        *h -= k;
        a.num_h -= k;
        *removed += k;
        left -= k;
    }
}

impl PathHook for Mover {
    fn donor(&self, at: &[Atom], v: usize) -> Option<bool> {
        Donors.donor(at, v)
    }

    fn move_h_charge(&mut self, at: &mut [Atom], moves: &[(usize, i32, i32)]) {
        for i in distinct(moves) {
            atom_type(at, i, Some((&mut self.totals, -1)));
        }
        for &(i, dh, dq) in moves {
            at[i].charge += dq;
            if dh != 0 {
                change_h(&mut at[i], dh, &mut self.removed);
            }
        }
    }

    fn retype(&mut self, at: &mut [Atom], moves: &[(usize, i32, i32)]) {
        for i in distinct(moves) {
            at[i].at_type = atom_type(at, i, Some((&mut self.totals, 1))).0;
        }
    }
}

fn distinct(moves: &[(usize, i32, i32)]) -> Vec<usize> {
    let mut v: Vec<usize> = moves.iter().map(|m| m.0).collect();
    v.sort_unstable();
    v.dedup();
    v
}

impl Mover {
    /// 原子 1 個の H と電荷を変え、集計を更新する。
    fn shift(&mut self, at: &mut [Atom], i: usize, dq: i32, dh: i32) {
        atom_type(at, i, Some((&mut self.totals, -1)));
        at[i].charge += dq;
        change_h(&mut at[i], dh, &mut self.removed);
        atom_type(at, i, Some((&mut self.totals, 1)));
    }

    /// `SimpleRemoveHplusNPO`: NH+・PH+・OH+ の H+ を全部外す。
    fn strip_onium(&mut self, at: &mut [Atom]) {
        for i in 0..at.len() {
            if type_is(at, i, T_N | T_P | T_O_PLUS, B_NP_PROTON | B_OH_PLUS) {
                self.shift(at, i, -1, -1);
            }
        }
    }

    /// `SimpleRemoveAcidicProtons` / `SimpleAddAcidicProtons`。
    /// `want` 個まで酸の H を外す (`add` なら陰イオンに H を付ける)。
    fn simple_acid(&mut self, at: &mut [Atom], want: i32, add: bool) -> i32 {
        let kinds: &[(u32, u32)] = if add { &ADDABLE } else { &REMOVABLE };
        let kind_of = |at: &[Atom], i: usize, limit: usize| {
            let a = &at[i];
            let candidate = if add { a.charge == -1 } else { a.charge == 0 && a.num_h > 0 };
            if !candidate {
                return None;
            }
            let (t, m) = atom_type(at, i, None);
            // C の `mask && ...` どおり、状態は 0 でないことだけを見る
            kinds[..limit].iter().position(|k| t & k.0 != 0 && m != 0)
        };
        let mut num = vec![0; kinds.len()];
        for i in 0..at.len() {
            if let Some(j) = kind_of(at, i, kinds.len()) {
                num[j] += 1;
            }
        }
        let mut limit = kinds.len();
        let mut total = 0;
        for (j, n) in num.iter().enumerate() {
            total += n;
            if total >= want {
                limit = j + 1;
                break;
            }
        }
        let mut done = 0;
        for i in 0..at.len() {
            if done >= want {
                break;
            }
            if kind_of(at, i, limit).is_some() {
                let d = if add { 1 } else { -1 };
                self.shift(at, i, d, d);
                done += 1;
            }
        }
        done
    }

    fn path(&mut self, net: &mut Net, at: &mut Vec<Atom>, vd: usize, vs: usize) -> Res<bool> {
        Ok(net.exists_alt_path(at, vd, vs, PathMode::RemProton, self)? & 1 != 0)
    }

    /// 残っている正負の電荷の組を打ち消す。
    fn cancel(
        &mut self,
        net: &mut Net,
        at: &mut Vec<Atom>,
        minus: Option<usize>,
        plus: Option<usize>,
    ) -> Res<bool> {
        let before = self.totals.charged;
        if let (Some(m), Some(p)) = (minus, plus) {
            if self.totals.charged > self.totals.charge.abs() {
                while self.path(net, at, m, p)? {}
            }
        }
        Ok(self.totals.charged < before)
    }

    /// `HardRemoveHplusNP`: H の無い N+ の電荷を、離れた H と一緒に外す。
    fn hard_remove_onium(&mut self, net: &mut Net, at: &mut Vec<Atom>) -> Res<bool> {
        begin_groups(net);
        let plus = charge_group(net, at, T_N, M_NP, 1);
        let minus = charge_group(net, at, T_N | T_OS, M_NP | M_OS, -1);
        let h = h_group(net, at, T_N | T_OS, M_NP | M_OS);
        let mut changed = false;
        if let (Some(h), Some(p)) = (h, plus) {
            while self.path(net, at, h, p)? {
                changed = true;
            }
            changed |= self.cancel(net, at, minus, plus)?;
        }
        end_groups(net);
        Ok(changed)
    }

    /// `HardRemoveAcidicProtons`: H を酸性の O へ動かし、外せる形にする。
    fn hard_remove_acid(&mut self, net: &mut Net, at: &mut Vec<Atom>, want: i32) -> Res<i32> {
        begin_groups(net);
        let plus = charge_group(net, at, T_N, M_NP, 1);
        let minus = charge_group(net, at, T_N | T_OS, M_NP | M_OS, -1);
        let other = h_group(net, at, T_N | T_OS, (M_NP | M_OS) & !M_ACID);
        let acid = h_group(net, at, T_ACID, M_ACID);
        let n = self.shuttle(net, at, other, acid, want)?;
        if n > 0 {
            self.cancel(net, at, minus, plus)?;
        }
        end_groups(net);
        Ok(n)
    }

    /// `HardAddAcidicProtons`: 負電荷を酸性の O へ動かし、H を付けられる形にする。
    fn hard_add_acid(&mut self, net: &mut Net, at: &mut Vec<Atom>, want: i32) -> Res<i32> {
        begin_groups(net);
        let plus = charge_group(net, at, T_N, M_NP, 1);
        let minus_co = charge_group(net, at, T_ACID, M_ACID, -1);
        let minus = charge_group(net, at, T_N | T_OS, (M_NP | M_OS) & !M_ACID, -1);
        h_group(net, at, T_N | T_OS, M_NP | M_OS);
        let n = self.shuttle(net, at, minus, minus_co, want)?;
        if n > 0 {
            self.cancel(net, at, minus, plus)?;
        }
        end_groups(net);
        Ok(n)
    }

    fn shuttle(
        &mut self,
        net: &mut Net,
        at: &mut Vec<Atom>,
        from: Option<usize>,
        to: Option<usize>,
        want: i32,
    ) -> Res<i32> {
        let mut n = 0;
        if let (Some(f), Some(t)) = (from, to) {
            while self.path(net, at, f, t)? {
                n += 1;
                if n >= want {
                    break;
                }
            }
        }
        Ok(n)
    }
}

fn begin_groups(net: &mut Net) {
    net.type_cn = VT_C_GROUP | VT_C_NEGATIVE;
    net.type_t = VT_TGROUP;
    net.type_tacn = VT_ACID;
}

/// `RemoveLastGroupFromBnStruct` を全部の群に行う。
fn end_groups(net: &mut Net) {
    net.drop_groups();
    net.type_cn = 0;
    net.type_t = 0;
    net.type_tacn = 0;
}

/// `CreateCGroupInBnStruct`: 電荷 `q` (±1) が動ける原子を仮想頂点につなぐ。
fn charge_group(net: &mut Net, at: &[Atom], ty: u32, mask: u32, q: i32) -> Option<usize> {
    let pts: Vec<(usize, u32)> = (0..at.len())
        .filter_map(|i| {
            let (t, m) = atom_type(at, i, None);
            (t & ty != 0 && m & mask != 0).then_some((i, t))
        })
        .collect();
    if pts.is_empty() {
        return None;
    }
    let g = net.new_group(VT_C_GROUP | if q < 0 { VT_C_NEGATIVE } else { 0 });
    for (i, t) in pts {
        net.vert[i].ty |= VT_C_POINT;
        if t & T_ACIDIC != 0 && q < 0 {
            net.vert[i].ty |= net.type_tacn;
        }
        let flow = i32::from((q == 1) == (at[i].charge != q));
        net.link_group_flow(i, g, 1, flow);
    }
    Some(g)
}

/// `CreateTGroupInBnStruct`: H が動ける原子を仮想頂点につなぐ。
fn h_group(net: &mut Net, at: &[Atom], ty: u32, mask: u32) -> Option<usize> {
    let pts: Vec<usize> = (0..at.len()).filter(|&i| type_is(at, i, ty, mask)).collect();
    if pts.is_empty() {
        return None;
    }
    let g = net.new_group(VT_TGROUP);
    for i in pts {
        let a = &at[i];
        let nv = a.cbv + a.num_h - a.charge;
        if nv != 2 && nv != 3 {
            break;
        }
        let cap = nv - a.val() + i32::from(nv == 3 && a.val() > 1);
        net.vert[i].ty |= VT_ENDPOINT;
        net.link_group_flow(i, g, cap, a.num_h.min(cap));
    }
    Some(g)
}

/// 正規化の結果。
pub(super) struct Outcome {
    pub removed: i32,
    /// 互変異性群: (端点, 可動 H 数, 負電荷数)
    pub groups: Vec<(Vec<usize>, u8, u8)>,
    /// 1 つのケクレ構造での結合次数 (`Atom::nbr` と同じ並び)
    pub orders: Vec<Vec<i32>>,
    /// E/Z を持てる結合 (両端の原子、累積二重結合では鎖の両端)
    pub stereo_bonds: Vec<(usize, usize)>,
}

struct Taut {
    at: Vec<Atom>,
    net: Net,
    t: Vec<TGroup>,
    c: Vec<CGroup>,
    c_cand: Option<Vec<(u8, u8, usize)>>,
    /// `s_group_info->num_candidates` (負なら塩の移動は対象外)
    salt_off: bool,
    salt_cand: Vec<SaltCand>,
    /// プロトンを遠くから動かした成分は、負電荷が無くても塩の移動を調べる
    force_salt: bool,
}

/// `mark_alt_bonds_and_taut_groups`: 1 成分を正規化する。
/// 失敗した段階までの結果は `at` に残る。
pub(super) fn normalize_component(at: &mut Vec<Atom>) -> Outcome {
    mark_rings(at);
    let net = Net::new(at);
    let n = at.len();
    let mut s = Taut {
        at: std::mem::take(at),
        net,
        t: Vec::new(),
        c: Vec::new(),
        c_cand: None,
        salt_off: false,
        salt_cand: vec![SaltCand::default(); n],
        force_salt: false,
    };
    let mut mover = Mover::default();
    let _failed = s.run(&mut mover).is_err();
    #[cfg(test)]
    assert!(!_failed, "BNS error");
    mark_non_stereo_bonds(&mut s.at);
    let stereo_bonds = stereo_bonds(&s.at);
    s.net.reinit(&s.at);
    let orders = (0..n)
        .map(|i| s.net.vert[i].iedge.iter().map(|&e| s.net.edge[e].flow + 1).collect())
        .collect();
    let groups = (0..s.t.len())
        .filter(|&g| s.t[g].num[0] > s.t[g].num[1])
        .map(|g| {
            let eps = (0..n).filter(|&i| s.at[i].endpoint == g + 1).collect();
            let [all, neg] = s.t[g].num;
            (eps, (all - neg) as u8, neg as u8)
        })
        .collect();
    *at = s.at;
    Outcome { removed: mover.removed, groups, orders, stereo_bonds }
}

impl Taut {
    fn run(&mut self, mover: &mut Mover) -> Res<()> {
        forbid_edges(&mut self.net, &self.at);
        let r = self.net.adjust_flow(&mut self.at)?;
        self.net.tot_flow += 2 * r;
        let mut cf = EF_CHNG_RSTR | EF_ALTR_BONDS;
        if self.net.tot_cap > self.net.tot_flow {
            cf |= EF_SET_NOSTEREO;
        }
        for i in 0..self.at.len() {
            self.at[i].at_type = atom_type(&self.at, i, Some((&mut mover.totals, 1))).0;
        }
        if mover.totals.charged != 0 && self.move_protons(mover)? {
            self.net.commit();
        }
        while self.charge_groups()? > 0 {
            self.net.add_c_groups(&self.at, self.c.len());
        }
        self.net.mark_alt_bonds(&mut self.at, cf)?;

        let (mut salt_pass, mut salt_step, mut salt_found) = (0, false, false);
        loop {
            let mut changes = 0;
            loop {
                let mut found = false;
                while self.tautomer_groups()? > 0 {
                    found = true;
                }
                if found || salt_found {
                    self.rebuild()?;
                    loop {
                        let r = self.charge_groups()?;
                        changes += r;
                        if r == 0 {
                            break;
                        }
                        self.rebuild()?;
                    }
                    changes += self.net.mark_alt_bonds(&mut self.at, cf)?;
                }
                salt_found = false;
                if !found {
                    break;
                }
            }
            if changes == 0 && salt_pass > 0 && salt_step {
                break;
            }
            if !salt_step {
                salt_found = self.salt_groups()? > 0;
                salt_step = !salt_found;
            }
            if salt_step {
                salt_found = self.salt_groups2()? > 0;
            }
            salt_pass += 1;
            if !salt_found {
                break;
            }
        }
        self.merge_salt_groups()
    }

    /// `RemoveNPProtonsAndAcidCharges`。何か動かしたら true。
    fn move_protons(&mut self, m: &mut Mover) -> Res<bool> {
        let mut changed = false;
        if m.totals.n[1] + m.totals.n[25] > 0 {
            m.strip_onium(&mut self.at);
            changed = true;
        }
        if m.totals.n[0] > 0 {
            let removed = m.removed;
            changed |= m.hard_remove_onium(&mut self.net, &mut self.at)?;
            self.force_salt |= m.removed > removed;
        }
        let add = m.totals.charge < 0;
        let left = |m: &Mover| if add { -m.totals.charge } else { m.totals.charge };
        if left(m) > 0 {
            changed |= m.simple_acid(&mut self.at, left(m), add) > 0;
            if left(m) > 0 {
                let want = left(m);
                let before = m.totals.charged;
                let n = if add {
                    m.hard_add_acid(&mut self.net, &mut self.at, want)?
                } else {
                    m.hard_remove_acid(&mut self.net, &mut self.at, want)?
                };
                changed |= m.totals.charged != before;
                if n > 0 {
                    if m.simple_acid(&mut self.at, n, add) != n {
                        return Err(BnsErr::Program);
                    }
                    self.force_salt = true;
                    changed = true;
                }
            }
        }
        Ok(changed)
    }

    /// `ReInitBnStructAddGroups`。
    fn rebuild(&mut self) -> Res<()> {
        self.net.reinit(&self.at);
        self.net.add_c_groups(&self.at, self.c.len());
        let at = &self.at;
        self.net.add_t_groups(at, self.t.len(), |i| Donors.donor(at, i))
    }

    fn path(&mut self, vd: usize, vs: usize, mode: PathMode) -> Res<i32> {
        self.net.exists_alt_path(&mut self.at, vd, vs, mode, &mut Donors)
    }

    /// `bExistsAnyAltPath`: どちらかの向きに H を動かせるか。
    fn any_path(&mut self, a: usize, b: usize) -> Res<bool> {
        let r1 = self.path(a, b, PathMode::Tautom);
        if matches!(r1, Ok(x) if x > 0) {
            return Ok(true);
        }
        let r2 = self.path(b, a, PathMode::Tautom);
        if matches!(r2, Ok(x) if x > 0) {
            return Ok(true);
        }
        r1.and(r2).map(|_| false)
    }

    // ---- 電荷群 ----

    /// `MarkChargeGroups`。
    fn charge_groups(&mut self) -> Res<i32> {
        let mut cands = match self.c_cand.take() {
            Some(c) => c,
            None => (0..self.at.len())
                .filter_map(|i| charge_type(&self.at, i).map(|(t, s)| (t, s, i)))
                .collect(),
        };
        if cands.len() <= 1 {
            return Ok(0);
        }
        cands.sort_unstable();
        let mut changes = 0;
        let mut tested = false;
        'all: for ty in 0..6 {
            let of = |neutral: bool| -> Vec<usize> {
                cands
                    .iter()
                    .filter(|c| c.0 == ty && (c.1 & SUB_NEUTRAL != 0) == neutral)
                    .map(|c| c.2)
                    .collect()
            };
            let (charged, neutral) = (of(false), of(true));
            for &i in &charged {
                for &j in &neutral {
                    tested = true;
                    if self.at[i].c_point != 0 && self.at[i].c_point == self.at[j].c_point {
                        continue;
                    }
                    let r = self.path(i, j, PathMode::Charge)?;
                    if r & 1 != 0 {
                        changes += r & 2;
                        self.join_c_points(i, j);
                        if r >> 2 != 0 {
                            break 'all;
                        }
                    }
                }
            }
        }
        // C と同じく、一度調べた候補は状態が変わっても作り直さない
        if tested {
            self.c_cand = Some(cands);
        }
        Ok(changes)
    }

    /// `RegisterCPoints`。
    fn join_c_points(&mut self, i: usize, j: usize) {
        let q = |a: &Atom| i32::from(a.charge == 1);
        let (mut i, mut j) = (i, j);
        if self.at[i].c_point > self.at[j].c_point {
            (i, j) = (j, i);
        }
        let (gi, gj) = (self.at[i].c_point, self.at[j].c_point);
        if gj == 0 {
            self.c.push(CGroup { points: 2, charged: q(&self.at[i]) + q(&self.at[j]) });
            self.at[i].c_point = self.c.len();
            self.at[j].c_point = self.c.len();
        } else if gi == 0 {
            self.at[i].c_point = gj;
            self.c[gj - 1].points += 1;
            self.c[gj - 1].charged += q(&self.at[i]);
        } else if gi != gj {
            let old = self.c.remove(gj - 1);
            self.c[gi - 1].points += old.points;
            self.c[gi - 1].charged += old.charged;
            for a in &mut self.at {
                if a.c_point > gj {
                    a.c_point -= 1;
                } else if a.c_point == gj {
                    a.c_point = gi;
                }
            }
        }
    }

    // ---- 互変異性群 ----

    fn allowed(&self, i: usize, j: usize) -> bool {
        !self.net.edge[self.net.vert[i].iedge[j]].forbidden
    }

    fn bond(&self, i: usize, j: usize) -> u8 {
        self.at[i].bt[j] & BOND_TYPE_MASK
    }

    /// `MarkTautomerGroups`: 新しく見つけた群・結合の数。
    fn tautomer_groups(&mut self) -> Res<i32> {
        let mut total = 0;
        for i in 0..self.at.len() {
            // C と同じく、端点かどうかは最初に 1 度だけ調べる
            if endpoint_info(&self.at, i).is_none() {
                continue;
            }
            for j in 0..self.at[i].nbr.len() {
                let c = self.at[i].nbr[j];
                if matches!(self.bond(i, j), BOND_DOUBLE | BOND_ALTERN | BOND_ALT12NS | BOND_TAUTOM)
                    && is_centerpoint_elem(self.at[c].el)
                    && self.allowed(i, j)
                {
                    total += self.shift_1_3(c)?;
                }
            }
        }
        if total == 0 {
            total += self.shift_in_rings()?;
        }
        Ok(total)
    }

    /// 中心 `c` をはさむ 1,3 移動。
    fn shift_1_3(&mut self, c: usize) -> Res<i32> {
        let mut eps: Vec<Ep> = Vec::new();
        let mut pos: Vec<BondPos> = Vec::new();
        let (mut donors, mut acceptors, mut movable) = (0, 0, 0);
        let (mut last, mut diff) = (usize::MAX, -1);
        for k in 0..self.at[c].nbr.len() {
            if !self.allowed(c, k) {
                continue;
            }
            let e = self.at[c].nbr[k];
            let bt = self.bond(c, k);
            let Some(info) = endpoint_info(&self.at, e) else { continue };
            let a = &self.at[e];
            let grouped = a.endpoint != 0;
            let (d, acc) = match bt {
                BOND_SINGLE => (mobile(a) > 0 || grouped, false),
                BOND_DOUBLE => (false, true),
                BOND_ALTERN | BOND_ALT12NS | BOND_TAUTOM => {
                    (grouped || info.donor, grouped || info.neutral_bonds > a.val())
                }
                _ => continue,
            };
            if !d && !acc {
                continue;
            }
            donors += i32::from(d);
            acceptors += i32::from(acc);
            movable += i32::from(mobile(a) > 0 || grouped);
            if last != a.endpoint {
                diff += 1;
                last = a.endpoint;
            }
            eps.push(endpoint_of(&self.at, e));
            pos.push((c, k));
        }
        if eps.len() < 2 || movable == 0 || donors == 0 || acceptors == 0 {
            return Ok(0);
        }
        self.accessible(&mut eps, &mut pos)?;
        if eps.is_empty() {
            return Ok(0);
        }
        let mut n = 0;
        if last == 0 || diff > 0 {
            n += i32::from(self.register(&mut eps)? > 0);
        }
        Ok(n + i32::from(self.set_taut_bonds(&pos) > 0))
    }

    /// `SetTautomericBonds`。
    fn set_taut_bonds(&mut self, pos: &[BondPos]) -> i32 {
        let mut n = 0;
        for &(c, k) in pos {
            if self.bond(c, k) != BOND_TAUTOM {
                let b = self.at[c].bt[k] & BOND_MARK_MASK | BOND_TAUTOM;
                let (x, y) = (self.at[c].nbr[k], back(&self.at, c, k));
                self.at[c].bt[k] = b;
                self.at[x].bt[y] = b;
                n += 1;
            }
        }
        n
    }

    /// `GetNeutralRepsIfNeeded`: 同じ電荷群の 2 端点を調べるとき、可能なら
    /// 電荷群に入っていない代表に替える。
    fn neutral_reps(&self, i: usize, j: usize, eps: &[Ep]) -> (usize, usize) {
        let at = &self.at;
        let cp = at[i].c_point;
        if cp == 0
            || at[j].c_point != cp
            || (at[i].charge != 1 && at[j].charge != 1)
            || self.c[cp - 1].points - self.c[cp - 1].charged >= 2
        {
            return (i, j);
        }
        let scan = |it: &mut dyn Iterator<Item = usize>, from: usize, avoid: Option<usize>| {
            let mut r = from;
            for x in it {
                if x == from || at[x].endpoint != at[from].endpoint {
                    continue;
                }
                if at[x].c_point == 0 {
                    return x;
                }
                if at[x].c_point != cp
                    && at[r].c_point == cp
                    && avoid.is_none_or(|a| at[x].c_point != at[a].c_point)
                {
                    r = x;
                }
            }
            r
        };
        let (mut ri, mut rj) = (i, j);
        if at[j].endpoint != 0 {
            rj = scan(&mut eps.iter().map(|e| e.atom), j, None);
            if rj == j {
                rj = scan(&mut (0..at.len()), j, None);
            }
        }
        if at[i].endpoint != 0 {
            ri = scan(&mut eps.iter().map(|e| e.atom), i, Some(rj));
            if ri == i && at[rj].endpoint != 0 {
                ri = scan(&mut (0..at.len()), i, Some(rj));
            }
        }
        (ri, rj)
    }

    /// `FindAccessibleEndPoints`: 互いに H を渡せる端点だけを残し、同じ組に
    /// 入るものに同じ `equ` を付ける。
    fn accessible(&mut self, eps: &mut Vec<Ep>, pos: &mut Vec<BondPos>) -> Res<()> {
        /// 組: (代表の原子, equ, eps での位置)
        fn merge(sets: &mut [(usize, usize, usize)], eps: &mut [Ep], a: usize, b: usize) {
            let (lo, hi) = (a.min(b), a.max(b));
            for s in sets.iter_mut().filter(|s| s.1 == hi) {
                s.1 = lo;
            }
            for e in eps.iter_mut().filter(|e| e.equ == hi) {
                e.equ = lo;
            }
        }
        let mut sets: Vec<(usize, usize, usize)> = Vec::new();
        for (k, e) in eps.iter_mut().enumerate() {
            e.equ = e.group;
            if e.group != 0 && !sets.iter().any(|s| s.1 == e.group) {
                sets.push((e.atom, e.group, k));
            }
        }
        for i in 0..sets.len() {
            for j in i + 1..sets.len() {
                let (a, b) = self.neutral_reps(sets[i].0, sets[j].0, eps);
                if self.any_path(a, b)? {
                    let (x, y) = (sets[i].1, sets[j].1);
                    merge(&mut sets, eps, x, y);
                }
            }
        }
        let mut seen = Vec::new();
        sets.retain(|s| !seen.contains(&s.1) && { seen.push(s.1); true });
        let grouped = sets.len();
        for (k, e) in eps.iter().enumerate() {
            if e.equ == 0 {
                sets.push((e.atom, 0, k));
            }
        }
        let mut next = self.at.len() + 1;
        for i in 0..sets.len() {
            for j in i + 1..sets.len() {
                let (x, y) = (sets[i].1, sets[j].1);
                if !((x != y && (i >= grouped || j >= grouped)) || (x == 0 && y == 0)) {
                    continue;
                }
                let (a, b) = self.neutral_reps(sets[i].0, sets[j].0, eps);
                if !self.any_path(a, b)? {
                    continue;
                }
                if x != 0 && y != 0 {
                    merge(&mut sets, eps, x, y);
                    continue;
                }
                let equ = if x != 0 {
                    x
                } else if y != 0 {
                    y
                } else {
                    next += 1;
                    next - 1
                };
                for k in [i, j] {
                    if sets[k].1 == 0 {
                        sets[k].1 = equ;
                        eps[sets[k].2].equ = equ;
                    }
                }
            }
        }
        let keep: Vec<bool> = eps
            .iter()
            .map(|e| e.equ != 0 && eps.iter().filter(|x| x.equ == e.equ).count() > 1)
            .collect();
        let mut k = keep.iter();
        eps.retain(|_| *k.next().unwrap());
        let mut k = keep.iter();
        pos.retain(|_| *k.next().unwrap());
        Ok(())
    }

    /// `RegisterEndPoints`: 端点を群に登録し、必要なら群を併合する。
    fn register(&mut self, eps: &mut [Ep]) -> Res<i32> {
        let Some(first) = eps.first() else { return Ok(0) };
        let (g0, q0) = (first.group, first.equ);
        if g0 != 0 && eps.iter().all(|e| e.group == g0 && e.equ == q0) {
            return Ok(0);
        }
        let old_n = self.t.len();
        let zero = eps.iter().filter(|e| e.equ == 0).count();
        let mut fresh: Vec<usize> = Vec::new();
        if zero == 0 {
            for e in eps.iter_mut().filter(|e| e.equ > old_n) {
                let k = fresh.iter().position(|&x| x == e.equ).unwrap_or_else(|| {
                    fresh.push(e.equ);
                    fresh.len() - 1
                });
                e.equ = old_n + 1 + k;
            }
        } else if zero == eps.len() {
            let least = eps.iter().map(|e| e.group).filter(|&g| g != 0).min();
            if least.is_none() {
                fresh.push(0);
            }
            for e in eps.iter_mut() {
                e.equ = least.unwrap_or(old_n + 1);
            }
        } else {
            return Err(BnsErr::TautGroup);
        }
        self.t.resize(old_n + fresh.len(), TGroup::default());

        let mut merges: Vec<(usize, usize)> = Vec::new();
        let mut diff = 0;
        for e in eps.iter() {
            if e.group == 0 {
                let g = &mut self.t[e.equ - 1];
                g.n += 1;
                g.num[0] += e.num[0];
                g.num[1] += e.num[1];
                self.at[e.atom].endpoint = e.equ;
                diff += 1;
            } else if e.group != e.equ {
                match merges.iter().find(|m| m.0 == e.group) {
                    Some(m) if m.1 != e.equ => return Err(BnsErr::TautGroup),
                    Some(_) => {}
                    None => merges.push((e.group, e.equ)),
                }
            }
        }
        diff += merges.len() as i32;
        if diff == 0 {
            return Ok(0);
        }
        if !merges.is_empty() {
            for &(from, to) in &merges {
                let f = std::mem::take(&mut self.t[from - 1]);
                let g = &mut self.t[to - 1];
                g.n += f.n;
                g.num[0] += f.num[0];
                g.num[1] += f.num[1];
            }
            let gone = |g: usize| merges.iter().any(|m| m.0 == g);
            let mut renum = vec![0; self.t.len() + 1];
            let mut n = 0;
            for g in 1..renum.len() {
                if !gone(g) {
                    n += 1;
                    renum[g] = n;
                }
            }
            for &(from, to) in &merges {
                renum[from] = renum[to];
            }
            let mut g = 0;
            self.t.retain(|_| {
                g += 1;
                !gone(g)
            });
            for a in &mut self.at {
                a.endpoint = renum[a.endpoint];
            }
        }
        self.rebuild()?;
        Ok(diff)
    }

    // ---- 環を通る移動 ----

    /// 1,3 移動が見つからないときだけ調べる環経由の移動。
    fn shift_in_rings(&mut self) -> Res<i32> {
        let n = self.at.len();
        let mut total = 0;
        // 4-ヒドロキシピリジン型 (1,5)
        for i in 0..n {
            if self.ring_n(i, 6) {
                total += self.ring_shift(Ring::Six, i, None, None)?;
            }
        }
        // ピラゾール型 (1,2)
        for i in 0..n {
            for j in 0..self.at[i].nbr.len() {
                if !self.ring_n(i, 5) {
                    break;
                }
                let k = self.at[i].nbr[j];
                let (a, b) = (&self.at[i], &self.at[k]);
                if k >= i
                    || a.ring_sys != b.ring_sys
                    || !self.not_double(i, j)
                    || b.val() != 2
                    || endpoint_info(&self.at, k).is_none_or(|e| e.valence != 3)
                    || (a.endpoint == 0 && b.endpoint == 0 && mobile(a) + mobile(b) != 1)
                {
                    continue;
                }
                total += self.ring_shift(Ring::Five, i, Some(j), None)?;
            }
        }
        // トロポロン型 (1,4)
        for i in 0..n {
            if !self.tropolone_center(i) {
                continue;
            }
            for j in 0..self.at[i].nbr.len() {
                let i2 = self.at[i].nbr[j];
                if self.at[i2].ring_sys != self.at[i].ring_sys
                    || !self.tropolone_center(i2)
                    || !self.not_double(i, j)
                {
                    continue;
                }
                for k in 0..self.at[i].nbr.len() {
                    for m in 0..self.at[i2].nbr.len() {
                        if !self.tropolone_pair(i, i2, k, m) {
                            continue;
                        }
                        for (size, ring) in [(7, Ring::Seven), (5, Ring::FiveFused)] {
                            if self.at[i].num_in_ring >= size {
                                total += self.ring_shift(ring, i, Some(j), Some((k, m)))?;
                            }
                        }
                    }
                }
            }
        }
        Ok(total)
    }

    fn ring_n(&self, i: usize, size: usize) -> bool {
        self.at[i].val() == 2
            && self.at[i].num_in_ring >= size
            && endpoint_info(&self.at, i).is_some_and(|e| e.valence == 3)
    }

    fn not_double(&self, i: usize, j: usize) -> bool {
        matches!(self.bond(i, j), BOND_SINGLE | BOND_TAUTOM | BOND_ALT12NS | BOND_ALTERN)
    }

    fn tropolone_center(&self, i: usize) -> bool {
        let a = &self.at[i];
        a.num_in_ring >= 5 && is_center(a) && a.cut && a.val() == 3 && a.endpoint == 0
    }

    /// 隣り合う中心 `i1`・`i2` の外側の原子どうしで H を渡せる見込みがあるか。
    fn tropolone_pair(&self, i1: usize, i2: usize, k: usize, m: usize) -> bool {
        let (e1, e2) = (self.at[i1].nbr[k], self.at[i2].nbr[m]);
        let outside = |e: usize, c: usize| self.at[e].ring_sys != self.at[c].ring_sys;
        if e1 == i2 || e2 == i1 || !outside(e1, i1) || !outside(e2, i2) {
            return false;
        }
        let (Some(f1), Some(f2)) = (endpoint_info(&self.at, e1), endpoint_info(&self.at, e2))
        else {
            return false;
        };
        let (a1, a2) = (&self.at[e1], &self.at[e2]);
        if mobile(a1) + a1.cbv != f1.valence {
            return false;
        }
        let (b1, b2) = (self.bond(i1, k), self.bond(i2, m));
        let known = |b| {
            matches!(b, BOND_SINGLE | BOND_DOUBLE | BOND_TAUTOM | BOND_ALT12NS | BOND_ALTERN)
        };
        if !known(b1) || !known(b2) || !self.allowed(i1, k) || !self.allowed(i2, m) {
            return false;
        }
        let gives = |a: &Atom, b| (a.endpoint != 0 || mobile(a) > 0) && b != BOND_DOUBLE;
        let takes =
            |a: &Atom, f: &Endpoint, b| (a.endpoint != 0 || f.neutral_bonds > a.val()) && b != BOND_SINGLE;
        ((gives(a1, b1) && takes(a2, &f2, b2)) || (gives(a2, b2) && takes(a1, &f1, b1)))
            && !(b1 == b2 && matches!(b1, BOND_SINGLE | BOND_DOUBLE))
    }

    /// 1 つの始点について環を探し、見つかった端点と結合を登録する。
    fn ring_shift(
        &mut self,
        ring: Ring,
        start: usize,
        first: Option<usize>,
        exo: Option<(usize, usize)>,
    ) -> Res<i32> {
        let mut eps: Vec<Ep> = Vec::new();
        let mut pos: Vec<BondPos> = Vec::new();
        let found = self.find_ring(ring, start, first, exo, &mut eps, &mut pos)?;
        if found <= 0 {
            return Ok(0);
        }
        let mut n = 0;
        if !eps.is_empty() {
            n += i32::from(self.register(&mut eps)? > 0);
        }
        Ok(n + i32::from(self.set_taut_bonds(&pos) > 0))
    }

    /// `DFS_FindTautInARing`: `start` を通る決まった長さの環をすべて試す。
    fn find_ring(
        &mut self,
        ring: Ring,
        start: usize,
        first: Option<usize>,
        exo: Option<(usize, usize)>,
        eps: &mut Vec<Ep>,
        pos: &mut Vec<BondPos>,
    ) -> Res<i32> {
        let len = ring.len();
        // path[k] = (原子, 次の原子への結合番号)
        let mut path: Vec<BondPos> = vec![(start, 0)];
        let mut next: Vec<usize> = vec![0];
        let mut avoid = Vec::new();
        let mut min = 1;
        if let Some(j) = first {
            let i2 = self.at[start].nbr[j];
            path[0].1 = j;
            path.push((i2, 0));
            next.push(0);
            min = 2;
            if let Some((k, m)) = exo {
                avoid = vec![self.at[start].nbr[k], self.at[i2].nbr[m]];
            }
        }
        let mut found = 0;
        while path.len() >= min {
            let top = path.len() - 1;
            let cur = path[top].0;
            let j = next[top];
            if j >= self.at[cur].nbr.len() {
                path.pop();
                next.pop();
                continue;
            }
            next[top] += 1;
            path[top].1 = j;
            let x = self.at[cur].nbr[j];
            if avoid.contains(&x) {
                continue;
            }
            if path.iter().any(|p| p.0 == x) {
                if x == start && path.len() == len {
                    found += self.check_ring(ring, &path, exo, eps, pos)?;
                }
            } else if path.len() < len && is_center(&self.at[x]) {
                path.push((x, 0));
                next.push(0);
            }
        }
        Ok(found)
    }

    /// `Check5/6/7MembTautRing`: 環が交互結合で、端点間で H を渡せるか。
    fn check_ring(
        &mut self,
        ring: Ring,
        path: &[BondPos],
        exo: Option<(usize, usize)>,
        eps: &mut Vec<Ep>,
        pos: &mut Vec<BondPos>,
    ) -> Res<i32> {
        let len = path.len();
        let bond = |s: &Self, p: BondPos| s.bond(p.0, p.1);
        let mut bonds: Vec<BondPos> = Vec::new();
        let (a, b);
        match ring {
            Ring::Six => {
                a = path[0].0;
                let mid = path[3].0;
                if self.at[mid].val() != 3 || !self.at[mid].cut {
                    return Ok(0);
                }
                let Some(k) = (0..3).find(|&k| {
                    let x = self.at[mid].nbr[k];
                    x != path[2].0 && x != path[4].0
                }) else {
                    return Ok(0);
                };
                b = self.at[mid].nbr[k];
                let bt = self.bond(mid, k);
                if bt == 3 {
                    return Ok(0);
                }
                let (Some(fo), Some(fn_)) =
                    (endpoint_info(&self.at, b), endpoint_info(&self.at, a))
                else {
                    return Ok(0);
                };
                let (ao, an) = (&self.at[b], &self.at[a]);
                let (go, gn) = (ao.endpoint != 0, an.endpoint != 0);
                let o_to_n =
                    (go || fo.donor) && bt != BOND_DOUBLE && (gn || fn_.neutral_bonds > an.val());
                let n_to_o =
                    (gn || fn_.donor) && bt != BOND_SINGLE && (go || fo.neutral_bonds > ao.val());
                if (bt == BOND_SINGLE && !fo.donor && !go) || (!o_to_n && !n_to_o) {
                    return Ok(0);
                }
                let mut sides = [vec![bt], vec![bt]];
                bonds.push((mid, k));
                for j in 0..3 {
                    for (side, q) in [(0, 2 - j), (1, 3 + j)] {
                        sides[side].push(bond(self, path[q]));
                        bonds.push(path[q]);
                    }
                }
                if sides.iter().any(|s| alternation(s).is_none())
                    || !self.can_exchange(a, b)?
                {
                    return Ok(0);
                }
                for (i, f) in [(b, &fo), (a, &fn_)] {
                    let x = &self.at[i];
                    if x.endpoint == 0 && mobile(x) + f.neutral_bonds != f.valence {
                        return Ok(0);
                    }
                }
            }
            Ring::Five => {
                a = path[0].0;
                b = path[1].0;
                let (Some(f1), Some(f2)) =
                    (endpoint_info(&self.at, a), endpoint_info(&self.at, b))
                else {
                    return Ok(0);
                };
                let (x, y) = (&self.at[a], &self.at[b]);
                if x.endpoint == 0 && y.endpoint == 0 && mobile(x) + mobile(y) != 1 {
                    return Ok(0);
                }
                if !self.can_exchange(a, b)? {
                    return Ok(0);
                }
                bonds.extend(&path[1..len]);
                let types: Vec<u8> = bonds.iter().map(|&p| bond(self, p)).collect();
                // 最後の結合が単結合なら a が H を持つ側
                if !self.ends_fit(&types, (a, &f1), (b, &f2)) {
                    return Ok(0);
                }
            }
            Ring::Seven | Ring::FiveFused => {
                let (k, m) = exo.expect("exocyclic bonds");
                b = self.at[path[1].0].nbr[m];
                a = self.at[path[0].0].nbr[k];
                let (Some(f1), Some(f2)) =
                    (endpoint_info(&self.at, b), endpoint_info(&self.at, a))
                else {
                    return Ok(0);
                };
                bonds.push((path[1].0, m));
                bonds.extend(&path[1..len]);
                bonds.push((path[0].0, k));
                let types: Vec<u8> = bonds.iter().map(|&p| bond(self, p)).collect();
                if !self.ends_fit(&types, (a, &f2), (b, &f1)) {
                    return Ok(0);
                }
            }
        }
        let (n_eps, n_pos) = (eps.len(), pos.len());
        for p in bonds {
            if !matches!(bond(self, p), BOND_SINGLE | BOND_DOUBLE | BOND_ALTERN | BOND_ALT12NS) {
                continue;
            }
            let q = (self.at[p.0].nbr[p.1], back(&self.at, p.0, p.1));
            if !pos.contains(&p) && !pos.contains(&q) {
                pos.push(p);
            }
        }
        for i in [b, a] {
            if !eps.iter().any(|e| e.atom == i) {
                eps.push(endpoint_of(&self.at, i));
            }
        }
        let grew = eps.len() > n_eps || pos.len() > n_pos;
        if grew
            && matches!(ring, Ring::Seven | Ring::FiveFused)
            && !self.can_exchange(b, a)?
        {
            return Ok(0);
        }
        Ok(i32::from(grew))
    }

    fn can_exchange(&mut self, a: usize, b: usize) -> Res<bool> {
        let (x, y) = (self.at[a].endpoint, self.at[b].endpoint);
        if x == y && x != 0 { Ok(true) } else { self.any_path(a, b) }
    }

    /// 交互に並んだ結合列の末尾が `last`、先頭が `head` の端点に合うか。
    fn ends_fit(&self, types: &[u8], last: (usize, &Endpoint), head: (usize, &Endpoint)) -> bool {
        let is = |(i, f): (usize, &Endpoint), donor: bool| {
            self.at[i].endpoint != 0 || f.donor == donor
        };
        match alternation(types) {
            None => false,
            Some(BOND_SINGLE) => is(last, true) && is(head, false),
            Some(BOND_DOUBLE) => is(last, false) && is(head, true),
            Some(_) => true,
        }
    }

    // ---- 酸・塩の群 ----

    fn group_salt_type(&self, g: usize) -> u8 {
        let [all, neg] = self.t[g - 1].num;
        SALT_ACCEPTOR
            | if all > neg { SALT_DONOR_H } else { 0 }
            | if neg != 0 { SALT_DONOR_NEG } else { 0 }
    }

    /// `GetSaltChargeType`: 不飽和炭素に付いた O/S (種別 0)。
    fn salt_co(&self, i: usize) -> Option<u8> {
        let a = &self.at[i];
        if a.val() != 1
            || a.radical > 1
            || a.charge < -1
            || (a.charge > 0 && a.c_point == 0)
            || !chalcogen(a.el)
            || a.cbv + a.num_h != el_valence(a.el, a.charge, 0)
        {
            return None;
        }
        let c = &self.at[a.nbr[0]];
        if c.el != C || c.cbv + c.num_h != 4 || c.charge != 0 || c.radical > 1 || c.val() == c.cbv {
            return None;
        }
        if a.endpoint != 0 {
            return Some(self.group_salt_type(a.endpoint));
        }
        let mut s = 0;
        if a.charge == -1 {
            s |= SALT_DONOR_NEG;
        }
        if a.num_h > 0 && (a.charge <= 0 || (a.charge == 1 && a.cbv == 2)) {
            s |= SALT_DONOR_H;
        }
        if a.charge == 0 && a.cbv == 2 {
            s |= SALT_ACCEPTOR;
        }
        Some(s)
    }

    /// `GetOtherSaltChargeType`: それ以外の端点 (種別 1)。
    fn salt_other(&self, i: usize) -> Option<u8> {
        let f = endpoint_info(&self.at, i)?;
        let a = &self.at[i];
        let near_center = (0..a.nbr.len()).any(|j| {
            let bt = self.bond(i, j);
            let c = &self.at[a.nbr[j]];
            (matches!(bt, BOND_ALTERN | BOND_ALT12NS | BOND_TAUTOM)
                || bt == if f.donor { BOND_SINGLE } else { BOND_DOUBLE })
                && (c.cbv > c.val() || (c.cbv == c.val() && (c.endpoint != 0 || c.c_point != 0)))
                && is_centerpoint_elem(c.el)
        });
        if !near_center {
            return None;
        }
        if a.endpoint != 0 {
            return Some(self.group_salt_type(a.endpoint));
        }
        let mut s = 0;
        if !f.donor {
            s |= SALT_ACCEPTOR;
        } else {
            if a.charge == -1 {
                s |= SALT_DONOR_NEG;
            }
            if a.num_h > 0 {
                s |= SALT_DONOR_H;
            }
        }
        Some(s)
    }

    /// `GetOtherSaltType`: 飽和炭素に付いたチオール・チオラート (種別 2)。
    fn salt_thiol(&self, i: usize) -> Option<u8> {
        let a = &self.at[i];
        if a.val() != 1
            || a.cbv != 1
            || (a.num_h == 1) == (a.charge == -1)
            || !matches!(a.el, S | SE | TE)
        {
            return None;
        }
        let f = endpoint_info(&self.at, i)?;
        let c = &self.at[a.nbr[0]];
        if (f.charged && a.c_point == 0)
            || !f.donor
            || c.el != C
            || c.charge != 0
            || c.radical > 1
            || c.val() != c.cbv
        {
            return None;
        }
        Some(if a.num_h == 1 { SALT_P_DONOR } else { SALT_P_ACCEPTOR })
    }

    fn salt_basic(&self, i: usize) -> Option<(i32, u8)> {
        self.salt_co(i)
            .map(|s| (0, s))
            .or_else(|| self.salt_other(i).map(|s| (1, s)))
            .or_else(|| self.salt_thiol(i).map(|s| (2, s)))
    }

    /// `bIsHardRemHCandidate` (種別 4)。
    fn salt_hard(&self, i: usize) -> Option<(i32, u8)> {
        let at = &self.at;
        let a = &at[i];
        if !type_is(at, i, T_N | T_OS, M_NP | M_OS) {
            return None;
        }
        let nv = a.cbv + a.num_h - a.charge;
        if nv != 2 && nv != 3 {
            return None;
        }
        let mut s = 0;
        let mut add = |cap: i32, have: i32, donor: u8| {
            let flow = have.min(cap);
            if cap != 0 {
                if cap > flow {
                    s |= SALT_ACCEPTOR;
                }
                if flow != 0 {
                    s |= donor;
                }
            }
        };
        add(nv - a.val(), a.num_h, SALT_DONOR_H);
        add(nv - a.val() - a.num_h, i32::from(a.charge == -1), SALT_DONOR_NEG);
        (s != 0).then_some((4, s))
    }

    /// 候補を集める。戻り値は (個数, 状態の和, 種別 1 の個数)。
    fn collect_salts(&mut self, hard: bool) -> (usize, u8, usize) {
        let (mut n, mut all, mut others) = (0, 0, 0);
        for i in 0..self.at.len() {
            let c = self.salt_basic(i).or_else(|| if hard { self.salt_hard(i) } else { None });
            if let Some((ty, sub)) = c {
                self.salt_cand[n] = SaltCand { atom: i, ty, sub, endpoint: self.at[i].endpoint };
                n += 1;
                all |= sub;
                others += usize::from(ty == 1);
            }
        }
        (n, all, others)
    }

    fn salts_useless(&self, (n, all, others): (usize, u8, usize)) -> bool {
        n <= 1
            || all & SALT_ACCEPTOR == 0
            || if self.force_salt {
                all & (SALT_DONOR_NEG | SALT_DONOR_H) == 0
            } else {
                all & SALT_DONOR_NEG == 0 || others == n
            }
    }

    /// `MarkSaltChargeGroups`: 供与体と受容体の対を 1 組ずつ調べる。
    fn salt_groups(&mut self) -> Res<i32> {
        if self.salt_off {
            return Ok(0);
        }
        let info = self.collect_salts(false);
        if self.salts_useless(info) {
            self.salt_off = true;
            return Ok(0);
        }
        let n = info.0;
        let mut total = 0;
        let mut tested = false;
        loop {
            let mut changes = 0;
            for i in 0..n {
                for j in i + 1..n {
                    let (a, b) = (self.salt_cand[i].atom, self.salt_cand[j].atom);
                    if self.at[a].endpoint != 0 && self.at[a].endpoint == self.at[b].endpoint {
                        continue;
                    }
                    for (x, y) in [(i, j), (j, i)] {
                        let (d, acc) = (self.salt_cand[x].clone(), self.salt_cand[y].clone());
                        if d.sub & (SALT_DONOR_NEG | SALT_DONOR_H) == 0
                            || acc.sub & SALT_ACCEPTOR == 0
                        {
                            continue;
                        }
                        tested = true;
                        let r = self.path(acc.atom, d.atom, PathMode::Salt4)?;
                        if r & 1 == 0 {
                            continue;
                        }
                        changes += r & 2;
                        let mut eps =
                            [endpoint_of(&self.at, d.atom), endpoint_of(&self.at, acc.atom)];
                        let k = self.register(&mut eps)?;
                        if r >> 2 != 0 {
                            return Err(BnsErr::Radical);
                        }
                        changes += i32::from(k > 0);
                        break;
                    }
                }
            }
            total += changes;
            if changes == 0 {
                break;
            }
        }
        self.salt_off = !tested;
        Ok(total)
    }

    /// `MarkSaltChargeGroups2`: H を 2 個同時に動かせる組を探す。
    fn salt_groups2(&mut self) -> Res<i32> {
        let info = self.collect_salts(self.force_salt);
        self.salt_off = false;
        if self.salts_useless(info) {
            return Ok(0);
        }
        let n = info.0;
        // 同じ群の候補は 1 個だけ残す。C は種別 2 の判定で配列の末尾の次を
        // 見ているので、前回の内容が残っていれば全部が対象外になる
        let stale = self.salt_cand.get(n).is_some_and(|c| c.ty == 2);
        let mut c: Vec<SaltCand> = Vec::new();
        for i in 0..n {
            let x = &self.salt_cand[i];
            let dup = x.endpoint != 0
                && self.salt_cand[..i].iter().any(|y| y.endpoint == x.endpoint);
            if stale || dup {
                self.salt_cand[i].ty -= 16;
            } else {
                c.push(x.clone());
            }
        }
        self.salt_cand[..n].sort_by_key(|x| {
            (x.ty < 0, if x.endpoint == 0 { usize::MAX } else { x.endpoint }, x.atom)
        });
        c.sort_by_key(|x| (if x.endpoint == 0 { usize::MAX } else { x.endpoint }, x.atom));
        let m = c.len();
        const ACC: u8 = 1;
        const DON: u8 = 2;
        let mut pair = vec![0u8; m * m];
        let test = |s: &mut Self, i: usize, j: usize, kind: u8, change: bool| -> Res<bool> {
            let (bits, mode) = match (kind, change) {
                (ACC, false) => (SALT_ACCEPTOR, PathMode::Add2hTst),
                (ACC, true) => (SALT_ACCEPTOR, PathMode::Add2hChg),
                (_, false) => (SALT_DONOR_H | SALT_DONOR_NEG, PathMode::Rem2hTst),
                (_, true) => (SALT_DONOR_H | SALT_DONOR_NEG, PathMode::Rem2hChg),
            };
            if c[i].sub & bits == 0 || c[j].sub & bits == 0 {
                return Ok(false);
            }
            let r = s.path(c[i].atom, c[j].atom, mode)?;
            if r & 1 != 0 && r >> 2 != 0 {
                return Err(BnsErr::Radical);
            }
            Ok(r & 1 != 0)
        };
        let mut hit = None;
        'search: for i in 0..m {
            for j in 0..=i {
                if i == j && c[i].endpoint == 0 {
                    continue;
                }
                for kind in [ACC, DON] {
                    if test(self, i, j, kind, false)? {
                        pair[i * m + j] |= kind;
                    }
                }
                for (kind, other) in [(ACC, DON), (DON, ACC)] {
                    if pair[i * m + j] & kind != 0
                        && (0..i).any(|a| {
                            (0..=a).any(|b| b != j && a != j && pair[a * m + b] & other != 0)
                        })
                    {
                        hit = Some((i, j));
                        break 'search;
                    }
                }
            }
        }
        let Some(hit) = hit else { return Ok(0) };
        let mut selected = vec![false; m];
        for i in 0..m {
            for j in 0..=i {
                let tested = (i, j) <= hit;
                for kind in [ACC, DON] {
                    if (!tested || pair[i * m + j] & kind != 0) && test(self, i, j, kind, true)? {
                        pair[i * m + j] |= kind;
                        selected[i] = true;
                        selected[j] = true;
                    }
                }
            }
        }
        for x in &mut self.salt_cand[..n] {
            if x.ty < 0 {
                x.ty += 16;
            }
        }
        let mut eps: Vec<Ep> = (0..m)
            .filter(|&i| selected[i])
            .map(|i| endpoint_of(&self.at, c[i].atom))
            .collect();
        Ok(i32::from(self.register(&mut eps)? > 0))
    }

    /// `MergeSaltTautGroups`: 酸の H・負電荷を持つ群と孤立した酸を 1 群にする。
    fn merge_salt_groups(&mut self) -> Res<()> {
        let mut c: Vec<(usize, u8)> = Vec::new();
        let mut all = 0;
        for i in 0..self.at.len() {
            let a = &self.at[i];
            let has = |neg: bool| {
                let kinds: &[(u32, u32)] = if neg { &ADDABLE } else { &REMOVABLE };
                kinds.iter().any(|k| type_is(&self.at, i, k.0, k.1))
            };
            let sub = if let Some((_, s)) = self.salt_basic(i) {
                s
            } else if a.charge == 0 && a.num_h > 0 && has(false) {
                SALT_P_DONOR
            } else if a.charge == -1 && has(true) {
                SALT_P_ACCEPTOR
            } else {
                continue;
            };
            if (a.endpoint == 0 && (a.el == N || sub & SALT_ACCEPTOR != 0))
                || sub & !SALT_ACCEPTOR == 0
            {
                continue;
            }
            c.push((i, sub));
            all |= sub;
        }
        let both = all & (SALT_DONOR_NEG | SALT_P_ACCEPTOR) != 0
            && all & (SALT_DONOR_H | SALT_P_DONOR) != 0;
        if c.len() <= 1 || (!both && !(self.force_salt && !self.t.is_empty())) {
            return Ok(());
        }
        let mut eps = Vec::new();
        let mut last = usize::MAX;
        for &(i, _) in &c {
            let g = self.at[i].endpoint;
            if g != last || g == 0 {
                eps.push(endpoint_of(&self.at, i));
            }
            last = g;
        }
        if eps.len() > 1 {
            self.register(&mut eps)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum Ring {
    Six,
    Five,
    Seven,
    FiveFused,
}

impl Ring {
    fn len(self) -> usize {
        match self {
            Ring::Six => 6,
            Ring::Five | Ring::FiveFused => 5,
            Ring::Seven => 7,
        }
    }
}

/// `are_alt_bonds`: 単・二重が交互なら、最後の結合の種類 (決まらなければ
/// `BOND_ALTERN`)。交互でなければ `None`。
fn alternation(b: &[u8]) -> Option<u8> {
    let flip = |x| if x == BOND_SINGLE { BOND_DOUBLE } else { BOND_SINGLE };
    let mut next = match b[0] {
        BOND_SINGLE | BOND_DOUBLE => flip(b[0]),
        BOND_ALTERN | BOND_TAUTOM | BOND_ALT12NS => 0,
        _ => return None,
    };
    for &x in &b[1..] {
        let any = matches!(x, BOND_ALTERN | BOND_TAUTOM | BOND_ALT12NS);
        if next != 0 {
            if x != next && !any {
                return None;
            }
            next = flip(next);
        } else if matches!(x, BOND_SINGLE | BOND_DOUBLE) {
            next = flip(x);
        } else if !any {
            return None;
        }
    }
    Some(if next == 0 { BOND_ALTERN } else { flip(next) })
}

/// `MarkRingSystemsInp`: 環系の番号・大きさと切断点を求める。
fn mark_rings(at: &mut [Atom]) {
    let n = at.len();
    let mut num = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut t = 0;
    let mut sys = 0;
    for start in 0..n {
        if num[start] != 0 {
            continue;
        }
        // (原子, 次に見る隣接, 親)
        let mut stack = vec![(start, 0, usize::MAX)];
        let mut open = vec![start];
        t += 1;
        num[start] = t;
        low[start] = t;
        let mut roots = 0;
        while let Some(&mut (i, ref mut j, parent)) = stack.last_mut() {
            if *j < at[i].nbr.len() {
                let u = at[i].nbr[*j];
                *j += 1;
                if num[u] == 0 {
                    t += 1;
                    num[u] = t;
                    low[u] = t;
                    stack.push((u, 0, i));
                    open.push(u);
                } else if u != parent {
                    low[i] = low[i].min(num[u]);
                }
                continue;
            }
            stack.pop();
            if low[i] == num[i] {
                sys += 1;
                let k = open.iter().rposition(|&x| x == i).expect("on stack");
                let size = open.len() - k;
                for x in open.drain(k..) {
                    at[x].ring_sys = sys;
                    at[x].num_in_ring = size;
                }
            }
            if parent != usize::MAX {
                if low[i] >= num[parent] {
                    if parent == start {
                        roots += 1;
                    } else {
                        at[parent].cut = true;
                    }
                }
                low[parent] = low[parent].min(low[i]);
            }
        }
        at[start].cut = roots > 1;
    }
}

/// `SetForbiddenEdges`: 流れを通さない結合に印を付ける。
fn forbid_edges(net: &mut Net, at: &[Atom]) {
    for (i, a) in at.iter().enumerate() {
        // R-C(=O)O と R-NO2 の R との結合
        let carboxyl = a.el == C && a.val() == 3 && a.cbv == 4;
        let nitro = a.el == N && a.val() == 3 && matches!(a.cbv, 4 | 5);
        if !carboxyl && !nitro {
            continue;
        }
        let is_o = |j: &usize| at[a.nbr[*j]].el == O && at[a.nbr[*j]].val() == 1;
        let bt = |j: usize| i32::from(a.bt[j] & BOND_TYPE_MASK);
        let rest: Vec<usize> = (0..3).filter(|j| !is_o(j)).collect();
        let sum: i32 = (0..3).filter(is_o).map(bt).sum();
        if rest.len() == 1 && bt(rest[0]) == 1 && (sum == 3 || (nitro && sum == 4)) {
            net.forbid(i, rest[0]);
        }
    }
    fix_special_bonds(net, at);
}

/// `fix_special_bonds`: 超原子価の N・P・S まわりで動かさない結合。
fn fix_special_bonds(net: &mut Net, at: &[Atom]) {
    // C の NUMH は同位体 H を二重に数えるが、結果を変えない範囲なので総数に統一
    let nh = |i: usize| at[i].num_h;
    let nb = |i: usize| nm_bonds(at, i, nh(i));
    let nv = |i: usize| nm_valence(at, i, nh(i));
    let gr = |i: usize| ion_group(at[i].el);
    for (i, a) in at.iter().enumerate() {
        if a.charge != 0 || a.radical != 0 || nh(i) != 0 {
            continue;
        }
        let std = el_valence(a.el, 0, 0);
        let bt = |j: usize| a.bt[j] & BOND_TYPE_MASK;
        let over = nv(i) - std;
        if a.cbv - std >= 2 && over == 2 && gr(i) == N {
            match nb(i) {
                2 => {
                    let Some(i1) = nm_neigh(at, i, &[]) else { continue };
                    let Some(i2) = nm_neigh(at, i, &[a.nbr[i1]]) else { continue };
                    net.forbid(i, i1);
                    net.forbid(i, i2);
                    let n3 = a.nbr[if bt(i1) == BOND_DOUBLE { i1 } else { i2 }];
                    if nh(n3) == 0 && nb(n3) == 2 && nv(n3) == 3 && gr(n3) == N {
                        if let Some(k) = nm_neigh(at, n3, &[i]) {
                            net.forbid(n3, k);
                        }
                    }
                }
                3 => {
                    let j: Vec<usize> =
                        (0..a.nbr.len()).filter(|&k| !is_metal(at[a.nbr[k]].el)).collect();
                    if j.len() < 3 {
                        continue;
                    }
                    let ns: Vec<usize> =
                        j[..3].iter().copied().filter(|&k| gr(a.nbr[k]) == N).collect();
                    let os: Vec<usize> = j[..3]
                        .iter()
                        .copied()
                        .filter(|&k| gr(a.nbr[k]) == O && nb(a.nbr[k]) == 1)
                        .collect();
                    let neutral_double = |k: usize| {
                        let x = &at[a.nbr[k]];
                        x.charge == 0 && x.radical == 0 && bt(k) == BOND_DOUBLE
                    };
                    if os.len() == 1 && neutral_double(os[0]) {
                        net.forbid(i, os[0]);
                    } else if os.len() <= 1 && ns.len() == 1 && neutral_double(ns[0]) {
                        net.forbid(i, ns[0]);
                    }
                }
                4 => {
                    let ns: Vec<usize> = (0..a.nbr.len())
                        .filter(|&k| {
                            bt(k) == BOND_DOUBLE && !is_metal(at[a.nbr[k]].el) && gr(a.nbr[k]) == N
                        })
                        .collect();
                    if let [k] = ns[..] {
                        let n2 = a.nbr[k];
                        if nh(n2) == 0 && nb(n2) == 2 && nv(n2) == 3 {
                            if let Some(i3) = nm_neigh(at, n2, &[i]) {
                                if at[n2].bt[i3] & BOND_TYPE_MASK == BOND_SINGLE {
                                    net.forbid(n2, i3);
                                    net.forbid(i, k);
                                }
                            }
                        }
                    }
                }
                _ => {}
            }
            continue;
        }
        if a.el == O || gr(i) != O {
            continue;
        }
        let js: Vec<usize> = (0..a.nbr.len()).filter(|&k| !is_metal(at[a.nbr[k]].el)).collect();
        if a.cbv - std >= 2 && over == 2 && nb(i) == 3 {
            // スルフィン酸・スルフィンアミド型
            let mut dbl = Vec::new();
            let (mut num_o, mut acid, mut other) = (0, 0, Vec::new());
            for &k in &js {
                let x = a.nbr[k];
                if bt(k) == BOND_DOUBLE {
                    dbl.push(k);
                    num_o += i32::from(gr(x) == O);
                } else if bt(k) == BOND_SINGLE && nb(x) == 1 && nv(x) == 1 && gr(x) == O {
                    acid += 1;
                } else {
                    other.push(k);
                }
            }
            let [i2] = dbl[..] else { continue };
            if num_o == 1 && acid == 1 {
                if let [k] = other[..] {
                    net.forbid(i, k);
                }
            } else if acid == 0 {
                let n2 = a.nbr[i2];
                let el = at[n2].el;
                if a.nbr.iter().enumerate().any(|(k, &x)| {
                    k != i2 && at[x].el == el && at[x].ring_sys == at[n2].ring_sys
                }) {
                    continue;
                }
                let found: Vec<usize> = (0..a.nbr.len())
                    .filter(|&k| {
                        let x = &at[a.nbr[k]];
                        gr(n2) == N
                            && bt(k) == BOND_SINGLE
                            && (x.num_h != 0 || x.charge == -1)
                            && x.el == el
                    })
                    .collect();
                match found[..] {
                    [] => net.forbid(i, i2),
                    [k] => {
                        if let Some(i4) = nm_neigh(at, i, &[n2, a.nbr[k]]) {
                            net.forbid(i, i4);
                        }
                    }
                    _ => {}
                }
            }
            continue;
        }
        // スルホン酸型 (=O 2 個) と、その上の原子価 (=O 3 個)
        for (extra, bonds, want) in [(4, 4, 2), (6, 5, 3)] {
            if a.cbv - std < extra || over != extra || nb(i) != bonds {
                continue;
            }
            let (mut dbl, mut num_o, mut single, mut other) = (0, 0, 0, 0);
            let mut link = Vec::new();
            for &k in &js {
                let x = a.nbr[k];
                let y = &at[x];
                if bt(k) == BOND_DOUBLE {
                    dbl += 1;
                    num_o += i32::from(
                        (y.charge == 0 || (y.charge == 1 && y.val() == 2))
                            && y.radical == 0
                            && y.num_h == 0
                            && gr(x) == O
                            && nb(x) == 1,
                    );
                } else if bt(k) == BOND_SINGLE {
                    single += 1;
                    if nb(x) > 1 {
                        link.push(k);
                    }
                } else {
                    other += 1;
                }
            }
            if dbl == num_o && num_o == want && single == 2 && other == 0 {
                for k in link {
                    net.forbid(i, k);
                }
            }
        }
    }
}

/// `MarkNonStereoAltBns`: 交互結合だけの環に入らない交互結合と、端点に付いた
/// 交互結合は E/Z を持たない。
fn mark_non_stereo_bonds(at: &mut [Atom]) {
    let alt = |a: &Atom, j: usize| a.bt[j] & BOND_TYPE_MASK == BOND_ALTERN;
    // 端点に触れない交互結合だけのグラフで橋を探す
    let usable = |at: &[Atom], i: usize, j: usize| {
        alt(&at[i], j) && at[i].endpoint == 0 && at[at[i].nbr[j]].endpoint == 0
    };
    let mut marks = Vec::new();
    for i in 0..at.len() {
        for j in 0..at[i].nbr.len() {
            let x = at[i].nbr[j];
            if i > x || !alt(&at[i], j) {
                continue;
            }
            if !usable(at, i, j) || is_bridge(at, i, x, &usable) {
                marks.push((i, j));
            }
        }
    }
    for (i, j) in marks {
        let (x, k) = (at[i].nbr[j], back(at, i, j));
        at[i].bt[j] = BOND_ALT12NS;
        at[x].bt[k] = BOND_ALT12NS;
    }
}

/// 結合 `a`-`b` が `usable` な結合だけの環に入らないか。C は 3 原子以下の
/// ブロックも同じ扱いにするが、3 員環の結合はどのみち E/Z を持たない。
fn is_bridge(
    at: &[Atom],
    a: usize,
    b: usize,
    usable: &dyn Fn(&[Atom], usize, usize) -> bool,
) -> bool {
    let mut seen = vec![false; at.len()];
    seen[a] = true;
    let mut stack = vec![a];
    while let Some(i) = stack.pop() {
        for (j, &x) in at[i].nbr.iter().enumerate() {
            if !seen[x] && usable(at, i, j) && !(i == a && x == b) {
                seen[x] = true;
                stack.push(x);
            }
        }
    }
    !seen[b]
}

/// `set_stereo_bonds_parity` の結合の型による選別 (環の大きさと置換基の
/// 等価性は含まない)。累積二重結合 (アレン・ブタトリエン) は両端の組。
fn stereo_bonds(at: &[Atom]) -> Vec<(usize, usize)> {
    let bond = |i: usize, j: usize| match at[i].bt[j] & BOND_TYPE_MASK {
        b @ (BOND_SINGLE | BOND_DOUBLE | BOND_ALTERN) => b,
        _ => 0,
    };
    let metalloid = |a: &Atom| matches!(a.el, C | 14 | 32) && a.charge == 0 && a.radical <= 1;
    let end_atom =
        |a: &Atom| metalloid(a) || (a.el == N && matches!(a.charge, 0 | 1) && a.radical <= 1);
    let middle = |i: usize| {
        at[i].num_h == 0 && at[i].val() == 2 && (0..2).all(|j| bond(i, j) == BOND_DOUBLE)
    };
    let count = |i: usize, b: u8| (0..at[i].nbr.len()).filter(|&j| bond(i, j) == b).count();
    // 5 価の N (ニトロン・アジンオキシド): 1 = -N=, 2 = >N(=)=
    let n_type = |i: usize| {
        let a = &at[i];
        match (a.num_h, a.charge, a.radical, endpoint_valence(a.el), a.val(), a.cbv) {
            (0, 0, 0, 3, 2, 3) => 1,
            (0, 0, 0, 3, 3, 5) => 2,
            _ => 0,
        }
    };
    let hetero = |i: usize| {
        let a = &at[i];
        let ev = endpoint_valence(a.el);
        let full = a.charge == 0 && a.radical <= 1 && ev > 0 && ev == a.cbv + a.num_h;
        full && matches!((ev, a.val(), a.num_h), (2, 1, 0) | (3, 1, 1) | (3, 2, 0))
    };
    let oxide = |i: usize| {
        let a = &at[i];
        a.nbr.iter().enumerate().any(|(j, &x)| {
            let y = &at[x];
            y.val() == 1
                && endpoint_valence(y.el) == 2
                && match a.bt[j] & BOND_TYPE_MASK {
                    BOND_DOUBLE => y.charge == 0 && y.num_h == 0 && y.radical == 0,
                    BOND_TAUTOM | BOND_ALT12NS => true,
                    _ => false,
                }
        })
    };
    // 片端として使えるか (`chain` は累積二重結合の端)
    let end_ok = |i: usize, chain: bool| {
        let a = &at[i];
        let n = a.nbr.len() as i32 + a.num_h;
        let (dbl, alt, bad) = (count(i, BOND_DOUBLE), count(i, BOND_ALTERN), count(i, 0));
        if !(2..=3).contains(&n)
            || !(if chain { metalloid(a) } else { end_atom(a) })
            || a.c_point != 0
            || middle(i)
            || (alt > 0) == (dbl > 0)
            || (chain && alt > 0)
            || bad > 1
            || (bad > 0 && a.val() <= 2)
        {
            return false;
        }
        dbl <= 1
            || (dbl == 2
                && !chain
                && n == 3
                && a.cbv + a.num_h == 5
                && endpoint_valence(a.el) == 3
                && (0..a.nbr.len()).any(|j| bond(i, j) == BOND_DOUBLE && hetero(a.nbr[j])))
    };
    let mut out = Vec::new();
    for i in 0..at.len() {
        for j in 0..at[i].nbr.len() {
            let mut x = at[i].nbr[j];
            let (mut prev, mut chain) = (i, 0);
            match bond(i, j) {
                BOND_ALTERN if at[i].ring_sys == at[x].ring_sys => {}
                BOND_DOUBLE => {
                    while metalloid(&at[i]) && middle(x) && metalloid(&at[x]) && chain < 3 {
                        let next = at[x].nbr[usize::from(at[x].nbr[0] == prev)];
                        prev = std::mem::replace(&mut x, next);
                        chain += 1;
                    }
                }
                _ => continue,
            }
            if i > x || chain > 2 || !end_ok(i, chain > 0) || !end_ok(x, chain > 0) {
                continue;
            }
            let (t, u) = (n_type(i), n_type(x));
            if t | u == 3 && ((t == 2 && !oxide(i)) || (u == 2 && !oxide(x))) {
                continue;
            }
            out.push((i, x));
        }
    }
    out
}
