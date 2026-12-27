// Portions ported from IUPAC-InChI v1.07 (strutil.c).
// Copyright (c) 2024 InChI Project.
// Licensed under the MIT License; see THIRD_PARTY_LICENSES.md.

//! 入力構造の描き方の揺れをそろえる前処理 (公式 InChI `strutil.c` の移植、I136)。
//!
//! 電荷分離で描かれた結合 (ニトロ・イリド・アジド等) を中性の多重結合に直し、
//! 金属結合を切って電荷を配る。関数名と順序は C 実装に合わせてある。

use super::network::{endpoint_valence, Atom, BOND_DOUBLE, BOND_SINGLE, RADICAL_DOUBLET};
use super::valence::el_valence;

pub(super) const C: u8 = 6;
pub(super) const N: u8 = 7;
pub(super) const O: u8 = 8;
pub(super) const P: u8 = 15;
pub(super) const S: u8 = 16;
pub(super) const SE: u8 = 34;
pub(super) const TE: u8 = 52;

/// 金属か (公式 InChI の元素表。半金属は Sb・Sn・Bi・Po だけが金属)。
pub(super) fn is_metal(el: u8) -> bool {
    matches!(
        el,
        3 | 4 | 11..=13 | 19..=31 | 37..=51 | 55..=84 | 87..=118
    )
}

/// `ion_el_group`: 電荷の扱いが同じ元素の代表 (無ければ 0)。
pub(super) fn ion_group(el: u8) -> u8 {
    match el {
        C | 14 => C,
        N | P | 33 | 51 => N,
        O | S | SE | TE => O,
        _ => 0,
    }
}

/// i の j 番目の結合に対応する、相手側の番号。
pub(super) fn back(at: &[Atom], i: usize, j: usize) -> usize {
    let n = at[i].nbr[j];
    at[n].nbr.iter().position(|&x| x == i).expect("symmetric bond")
}

/// i の j 番目の結合の次数を `d` だけ変える。
fn bump(at: &mut [Atom], i: usize, j: usize, d: i32) {
    let (n, k) = (at[i].nbr[j], back(at, i, j));
    for (a, b) in [(i, j), (n, k)] {
        at[a].bt[b] = (i32::from(at[a].bt[b]) + d) as u8;
        at[a].cbv += d;
    }
}

/// 金属結合を除いた (結合数, 結合次数の合計)。
fn no_metal(at: &[Atom], i: usize, num_h: i32) -> (i32, i32) {
    let a = &at[i];
    let std = el_valence(a.el, a.charge, 0);
    let (mut n, mut v) = (0, 0);
    for (&x, &b) in a.nbr.iter().zip(&a.bt) {
        if is_metal(at[x].el) {
            n += 1;
            v += i32::from(b & 0x0f);
        }
    }
    let total = a.cbv + num_h;
    let drop = if total > std {
        total - v == std
    } else {
        a.charge == 1 && endpoint_valence(a.el) == 2 && total == std && v == 1
    };
    if drop {
        (a.val() - n, a.cbv - v)
    } else {
        (a.val(), a.cbv)
    }
}

/// `nNoMetalNumBonds`。`num_h` は C の `NUMH`。
pub(super) fn nm_bonds(at: &[Atom], i: usize, num_h: i32) -> i32 {
    no_metal(at, i, num_h).0
}

/// `nNoMetalBondsValence`。
pub(super) fn nm_valence(at: &[Atom], i: usize, num_h: i32) -> i32 {
    no_metal(at, i, num_h).1
}

/// `skip` 以外で金属でない最初の隣接の番号 (`nNoMetal*NeighIndex*`)。
pub(super) fn nm_neigh(at: &[Atom], i: usize, skip: &[usize]) -> Option<usize> {
    at[i].nbr.iter().position(|x| !skip.contains(x) && !is_metal(at[*x].el))
}

/// `fix_odd_things`。
pub(super) fn fix_odd_things(at: &mut [Atom]) {
    fix_oxoanions(at);
    fix_amidiniums(at);
    let no_rad = |a: &Atom| a.radical <= 1;
    let std = |a: &Atom| el_valence(a.el, a.charge, 0) == a.cbv + a.num_h;
    let en = [N, P, 33, 51, O, S, SE, TE];
    // X+=C-X- → X-C=X
    for i in 0..at.len() {
        let a = &at[i];
        if a.charge != 1
            || !no_rad(a)
            || a.val() != 1
            || a.bt[0] != BOND_DOUBLE
            || !en.contains(&a.el)
            || !std(a)
        {
            continue;
        }
        let c = a.nbr[0];
        let hit = (0..at[c].nbr.len()).find(|&k| {
            let b = &at[at[c].nbr[k]];
            b.val() == 1
                && b.charge == -1
                && b.el == at[i].el
                && no_rad(b)
                && b.bt[0] == BOND_SINGLE
                && std(b)
        });
        if let Some(k) = hit {
            let j = at[c].nbr[k];
            at[i].charge = 0;
            at[j].charge = 0;
            bump(at, i, 0, -1);
            bump(at, j, 0, 1);
        }
    }
    // S(2+)(O-)(O-) → S(=O)(=O)
    let is_om = |a: &Atom| {
        a.val() == 1
            && a.charge == -1
            && no_rad(a)
            && a.num_h == 0
            && a.bt[0] == BOND_SINGLE
            && en[4..].contains(&a.el)
    };
    for i in 0..at.len() {
        if !is_om(&at[i]) {
            continue;
        }
        let c = at[i].nbr[0];
        let x = &at[c];
        if x.charge != 2
            || !en[5..].contains(&x.el)
            || x.val() != 4
            || !no_rad(x)
            || x.cbv != 4
            || x.num_h != 0
        {
            continue;
        }
        if let Some(&j) = x.nbr.iter().find(|&&j| j != i && is_om(&at[j])) {
            for k in [i, j] {
                bump(at, k, 0, 1);
                at[k].charge += 1;
                at[c].charge -= 1;
            }
        }
    }
    // 隣り合う 2 個のラジカルを結合に
    for i in 0..at.len() {
        let only = |at: &[Atom], i: usize| {
            let mut it = (0..at[i].nbr.len()).filter(|&k| at[at[i].nbr[k]].radical == RADICAL_DOUBLET);
            it.next().filter(|_| it.next().is_none())
        };
        if at[i].radical != RADICAL_DOUBLET {
            continue;
        }
        if let Some(k) = only(at, i) {
            let j = at[i].nbr[k];
            if only(at, j).is_some() && at[i].bt[k] <= BOND_DOUBLE {
                bump(at, i, k, 1);
                at[i].radical = 0;
                at[j].radical = 0;
            }
        }
    }
    remove_ion_pairs(at);
}

/// `fix_non_uniform_drawn_oxoanions`: `[Cl-](=O)(=O)=O` 型を O 上の負電荷に直す。
fn fix_oxoanions(at: &mut [Atom]) {
    for i in 0..at.len() {
        let a = &at[i];
        let el = a.el;
        let center = matches!(el, 17 | 35 | 53 | 85) || (matches!(el, S | SE | TE) && a.cbv >= 7);
        if a.charge != -1 || !center || a.radical > 1 {
            continue;
        }
        let best = (0..a.nbr.len())
            .filter(|&k| {
                let t = &at[a.nbr[k]];
                t.val() == 1
                    && a.bt[k] == BOND_DOUBLE
                    && t.charge == 0
                    && t.radical <= 1
                    && match t.el {
                        O => true,
                        S => matches!(el, SE | 85 | TE),
                        SE => matches!(el, 85 | TE),
                        TE => el == 85,
                        _ => false,
                    }
            })
            .min_by_key(|&k| (at[a.nbr[k]].el, k));
        if let Some(k) = best {
            let j = at[i].nbr[k];
            at[i].charge = 0;
            at[j].charge = -1;
            bump(at, i, k, -1);
        }
    }
}

/// `fix_non_uniform_drawn_amidiniums`: `N[C+]N` を `N=C-N` 型の陽イオンに直す。
fn fix_amidiniums(at: &mut [Atom]) {
    for i in 0..at.len() {
        let a = &at[i];
        if a.charge != 1
            || !matches!(a.el, C | S | P)
            || a.val() != 3
            || a.cbv != 3
            || a.radical > 1
            || a.nbr.iter().any(|&j| {
                let b = &at[j];
                b.charge != 0 || (b.el == N && (b.val() > 3 || b.cbv > 3))
            })
        {
            continue;
        }
        let ns: Vec<usize> = (0..3).filter(|&k| at[a.nbr[k]].el == N).collect();
        if ns.len() != 2 || ns.iter().all(|&k| at[a.nbr[k]].num_h == 0) {
            continue;
        }
        let j = a.nbr[ns[0]];
        at[i].charge = 0;
        at[j].charge = 1;
        bump(at, i, ns[0], 1);
    }
}

/// `has_other_ion_neigh`: `i` に `ion` 以外で同じ電荷の隣接があるか。
fn other_ion_neigh(at: &[Atom], i: usize, ion: usize) -> bool {
    at[i]
        .nbr
        .iter()
        .any(|&n| n != ion && at[n].charge == at[ion].charge && ion_group(at[n].el) != 0)
}

/// `has_other_ion_in_sphere_2`: `i` から 2 結合以内に `ion` 以外で同じ電荷の
/// 原子があるか。
fn other_ion_sphere2(at: &[Atom], i: usize, ion: usize) -> bool {
    let mut q = vec![i];
    let mut found = false;
    let mut start = 0;
    for _ in 0..2 {
        let end = q.len();
        for iq in start..end {
            for &n in &at[q[iq]].nbr {
                if !q.contains(&n) && at[n].val() <= 3 && ion_group(at[n].el) != 0 {
                    q.push(n);
                    found |= n != ion && at[n].charge == at[ion].charge;
                }
            }
        }
        start = end;
    }
    found
}

/// `nFindOneOM`: 負電荷 O のうち中性化する 1 個を選ぶ。
fn find_one_om(at: &[Atom], i: usize, om: &[usize]) -> Option<usize> {
    if om.len() <= 1 {
        return om.first().copied();
    }
    let key = |k: &usize| (at[at[i].nbr[*k]].val(), at[at[i].nbr[*k]].el);
    let best = om.iter().map(key).min()?;
    let ties: Vec<usize> = om.iter().copied().filter(|k| key(k) == best).collect();
    if ties.len() > 1 && best.0 > 1 {
        return None;
    }
    ties.first().copied()
}

/// `remove_ion_pairs`: 隣り合う (または O/N を挟んだ) 逆符号の電荷を消す。
/// 18 種類の型を C と同じ順に試す。
pub(super) fn remove_ion_pairs(at: &mut [Atom]) {
    let ig = |a: &Atom| ion_group(a.el);
    let is_c2 = |a: &Atom| {
        a.charge == 0 && a.cbv + a.num_h == 2 && el_valence(a.el, 0, 0) == 4 && ig(a) == C
    };
    if !at.iter().any(|a| (a.charge.abs() == 1 && ig(a) != 0) || is_c2(a)) {
        return;
    }
    let nb = |at: &[Atom], i: usize| nm_bonds(at, i, at[i].num_h);
    let nv = |at: &[Atom], i: usize| nm_valence(at, i, at[i].num_h);
    // 電荷を打ち消して結合次数を 1 上げる
    let join = |at: &mut [Atom], i: usize, k: usize| {
        let n = at[i].nbr[k];
        let d = at[i].charge;
        at[i].charge -= d;
        at[n].charge += d;
        bump(at, i, k, 1);
    };

    // 型 1: ニトロ型 N+/O-、四配位 P+/O-
    for i in 0..at.len() {
        if at[i].charge != 1 || nb(at, i) != 3 || nv(at, i) != 4 || ig(&at[i]) != N {
            continue;
        }
        let (mut om, mut n_o, mut other) = (Vec::new(), 0, 0);
        for k in 0..at[i].nbr.len() {
            let n = at[i].nbr[k];
            if nb(at, n) == 1 && at[n].num_h == 0 && ig(&at[n]) == O {
                if at[i].bt[k] == BOND_SINGLE && at[n].charge == -1 {
                    om.push(k);
                } else if at[n].bt[0] == BOND_DOUBLE && at[n].charge == 0 {
                    n_o += 1;
                } else {
                    other += 1;
                }
            }
        }
        if n_o > 0 && other == 0 {
            if let Some(k) = find_one_om(at, i, &om) {
                join(at, i, k);
                at[i].radical = 0;
                let n = at[i].nbr[k];
                at[n].radical = 0;
            }
        }
    }
    for i in 0..at.len() {
        if at[i].charge != 1
            || nb(at, i) != 4
            || nv(at, i) != 4
            || at[i].el == N
            || ig(&at[i]) != N
        {
            continue;
        }
        let om: Vec<usize> = (0..at[i].nbr.len())
            .filter(|&k| {
                let n = at[i].nbr[k];
                nb(at, n) == 1
                    && at[n].num_h == 0
                    && ig(&at[n]) == O
                    && at[i].bt[k] == BOND_SINGLE
                    && at[n].charge == -1
            })
            .collect();
        if let Some(k) = find_one_om(at, i, &om) {
            join(at, i, k);
            at[i].radical = 0;
            let n = at[i].nbr[k];
            at[n].radical = 0;
        }
    }

    for ty in 2..=9 {
        for i in 0..at.len() {
            let g = ig(&at[i]);
            let Some(k) = nm_neigh(at, i, &[]) else { continue };
            let n = at[i].nbr[k];
            let gn = ig(&at[n]);
            let h0 = at[i].num_h == 0;
            let hn0 = at[n].num_h == 0;
            if at[i].charge == 0 && nb(at, i) == 1 && nv(at, i) == 2 && h0 && g == O {
                let Some(k2) = nm_neigh(at, n, &[i]) else { continue };
                let n2 = at[n].nbr[k2];
                if ty == 2 {
                    // O=N-C: → O=N≡C-
                    if at[n].charge == 0
                        && nb(at, n) == 2
                        && nv(at, n) == 3
                        && hn0
                        && gn == N
                        && at[n2].charge == 0
                        && at[n2].val() == 2
                        && at[n2].cbv == 2
                        && at[n2].num_h == 0
                        && ig(&at[n2]) == C
                    {
                        bump(at, n, k2, 3 - i32::from(at[n].bt[k2]));
                        at[n2].radical = 0;
                    }
                } else if ty == 3
                    && at[n].charge == 1
                    && nb(at, n) == 2
                    && nv(at, n) == 3
                    && hn0
                    && gn == O
                    && at[n2].charge == -1
                    && nb(at, n2) <= 3
                    && nv(at, n2) + at[n2].num_h == 3
                    && ig(&at[n2]) == C
                {
                    join(at, n, k2);
                }
            } else if at[i].charge == -1 && nb(at, i) == 1 && nv(at, i) == 1 && h0 && g == O {
                let plus = at[n].charge == 1 && nb(at, n) <= 3 && hn0;
                if (ty == 4 && plus && nv(at, n) == 4 && gn == N)
                    || (ty == 5 && plus && nv(at, n) == 3 && gn == O)
                {
                    join(at, i, k);
                } else if ty == 6
                    && at[n].charge == 0
                    && nb(at, n) == 2
                    && nv(at, n) == 2
                    && hn0
                    && gn == O
                {
                    let Some(k2) = nm_neigh(at, n, &[i]) else { continue };
                    let n2 = at[n].nbr[k2];
                    if at[n2].charge == 1
                        && nb(at, n2) <= 3
                        && nv(at, n2) + at[n2].num_h == 3
                        && ig(&at[n2]) == C
                    {
                        at[i].charge = 0;
                        at[n2].charge = 0;
                        bump(at, i, k, 1);
                        bump(at, n, k2, 1);
                    }
                }
            } else if at[i].charge == -1
                && nb(at, i) == 1
                && nv(at, i) + at[i].num_h == 2
                && g == N
                && at[n].charge == 1
                && hn0
                && ((ty == 7 && nb(at, n) <= 3 && nv(at, n) == 4 && gn == N)
                    || (ty == 8 && nb(at, n) == 2 && nv(at, n) == 3 && gn == O)
                    || (ty == 9 && at[n].val() == 2 && at[n].cbv == 3 && gn == C))
            {
                join(at, i, k);
            }
        }
    }

    for ty in 10..=15 {
        for i in 0..at.len() {
            if at[i].charge != 1 || at[i].num_h != 0 {
                continue;
            }
            let ok = if ty <= 12 {
                nb(at, i) <= 4 && nv(at, i) == 4 && ig(&at[i]) == N
            } else {
                nb(at, i) <= 3 && nv(at, i) == 3 && ig(&at[i]) == O
            };
            if !ok {
                continue;
            }
            let hits: Vec<usize> = (0..at[i].nbr.len())
                .filter(|&k| {
                    let n = at[i].nbr[k];
                    let a = &at[n];
                    if a.charge != -1 {
                        return false;
                    }
                    if matches!(ty, 12 | 15) {
                        nb(at, n) <= 2
                            && nv(at, n) + a.num_h == 2
                            && at[i].bt[k] == BOND_SINGLE
                            && ig(a) == N
                    } else {
                        let want = if matches!(ty, 10 | 13) { BOND_SINGLE } else { BOND_DOUBLE };
                        a.val() <= 3 && a.cbv + a.num_h == 3 && at[i].bt[k] == want && ig(a) == C
                    }
                })
                .collect();
            if let [k] = hits[..] {
                let n = at[i].nbr[k];
                if !other_ion_neigh(at, i, n) && !other_ion_neigh(at, n, i) {
                    join(at, i, k);
                }
            }
        }
    }

    // 型 16: C+ -O- N- → C=O=N
    for i in 0..at.len() {
        if at[i].charge != 0 || nb(at, i) != 2 || nv(at, i) != 2 || at[i].num_h != 0 {
            continue;
        }
        if ig(&at[i]) != O {
            continue;
        }
        let Some(j0) = nm_neigh(at, i, &[]) else { continue };
        let m0 = at[i].nbr[j0];
        let Some(j1) = nm_neigh(at, i, &[m0]) else { continue };
        let m1 = at[i].nbr[j1];
        if at[m0].charge == 0
            || at[m0].charge + at[m1].charge != 0
            || nv(at, m0) + nv(at, m1) > 5
        {
            continue;
        }
        let pick = |want: bool| {
            [(m0, j0), (m1, j1)].into_iter().find(|&(m, _)| {
                let a = &at[m];
                if want {
                    a.charge == 1 && a.cbv + a.num_h == 3 && ig(a) == C
                } else {
                    a.charge == -1 && nb(at, m) + a.num_h == 2 && ig(a) == N
                }
            })
        };
        let (Some((c, jc)), Some((n, jn))) = (pick(true), pick(false)) else { continue };
        if other_ion_sphere2(at, c, n) || other_ion_sphere2(at, n, c) {
            continue;
        }
        bump(at, i, jn, 1);
        bump(at, i, jc, 1);
        at[n].charge += 1;
        at[c].charge -= 1;
    }
    // 型 17: C+ -N(R)- C- → C=N(R)=C
    for i in 0..at.len() {
        if at[i].charge != 0 || nb(at, i) != 3 || nv(at, i) != 3 || at[i].num_h != 0 {
            continue;
        }
        if ig(&at[i]) != N {
            continue;
        }
        let j: Vec<usize> =
            (0..at[i].nbr.len()).filter(|&k| !is_metal(at[at[i].nbr[k]].el)).collect();
        if j.len() < 3 {
            continue;
        }
        let j = &j[..3];
        let charged: Vec<usize> =
            j.iter().copied().filter(|&k| at[at[i].nbr[k]].charge != 0).collect();
        if charged.len() != 2
            || charged.iter().map(|&k| at[at[i].nbr[k]].charge).sum::<i32>() != 0
            || charged.iter().any(|&k| {
                let a = &at[at[i].nbr[k]];
                a.cbv + a.num_h != 3 || ig(a) != C || a.charge.abs() != 1
            })
        {
            continue;
        }
        let (a, b) = (at[i].nbr[charged[0]], at[i].nbr[charged[1]]);
        if other_ion_sphere2(at, a, b) || other_ion_sphere2(at, b, a) {
            continue;
        }
        for k in charged {
            bump(at, i, k, 1);
        }
        at[a].charge = 0;
        at[b].charge = 0;
    }
    // 型 18: C≡N+ -C- / C: 型 (ニトリリウムイリド・イソシアニド)
    let any = |at: &[Atom], q: i32| at.iter().any(|a| a.charge == q && ig(a) == C);
    if !(any(at, 1) && any(at, -1)) && !at.iter().any(is_c2) {
        return;
    }
    for i in 0..at.len() {
        if at[i].charge != 0
            || nb(at, i) != 2
            || nv(at, i) != 3
            || at[i].num_h != 0
            || ig(&at[i]) != N
        {
            continue;
        }
        let Some(j0) = nm_neigh(at, i, &[]) else { continue };
        let m0 = at[i].nbr[j0];
        let Some(j1) = nm_neigh(at, i, &[m0]) else { continue };
        let (m, j) = ([m0, at[i].nbr[j1]], [j0, j1]);
        let v = m.map(|x| at[x].cbv + at[x].num_h);
        if at[m[0]].charge + at[m[1]].charge != 0
            || v[0] + v[1] != 6
            || (v[0] - v[1]).abs() > 2
            || m.iter().any(|&x| ig(&at[x]) != C)
        {
            continue;
        }
        let (mut cp, mut cm) = (None, None);
        for k in 0..2 {
            let bt = at[i].bt[j[k]];
            if v[k] == 4 || (v[k] == 3 && bt == BOND_SINGLE) {
                cm = Some(k);
            } else if v[k] == 2 || (v[k] == 3 && bt == BOND_DOUBLE) {
                cp = Some(k);
            }
        }
        let (Some(kp), Some(km)) = (cp, cm) else { continue };
        let (p, q) = (m[kp], m[km]);
        if at[p].val() + at[p].num_h != 2 {
            continue;
        }
        if v[kp] == 2 || at[p].charge == 0 {
            if at[p].val() == 2 {
                let x = at[p].nbr[usize::from(at[p].nbr[0] == i)];
                if ig(&at[x]) == N {
                    continue;
                }
            }
        } else if other_ion_sphere2(at, p, q) || other_ion_sphere2(at, q, p) {
            continue;
        }
        for k in [km, kp] {
            if v[k] < 4 {
                bump(at, i, j[k], 4 - v[k]);
                at[m[k]].charge = 0;
                at[m[k]].radical = 0;
            }
        }
        at[i].charge = 0;
        at[i].radical = 0;
    }
}

/// `DisconnectMetals`: 金属結合を全部切り、配位子が標準原子価になるように
/// 電荷を移す。1 本でも切ったら true。
pub(super) fn disconnect_metals(at: &mut [Atom]) -> bool {
    let mut cut = false;
    for m in 0..at.len() {
        if !is_metal(at[m].el) {
            continue;
        }
        at[m].num_h = 0; // 金属の H は独立した成分になる
        at[m].iso_h = [0; 3];
        while let Some(&lig) = at[m].nbr.last() {
            cut = true;
            let metals: Vec<usize> =
                at[lig].nbr.iter().copied().filter(|&x| is_metal(at[x].el)).collect();
            for &x in &metals {
                for (a, b) in [(lig, x), (x, lig)] {
                    let k = at[a].nbr.iter().position(|&y| y == b).expect("symmetric bond");
                    at[a].nbr.remove(k);
                    let order = i32::from(at[a].bt.remove(k));
                    at[a].cbv -= order;
                }
            }
            let l = &at[lig];
            let halogen = matches!(l.el, 9 | 17 | 35 | 53 | 85);
            if l.radical > 1
                || !(halogen || matches!(l.el, 5 | N | P | 33 | O | S | SE | TE))
            {
                continue;
            }
            let val = l.cbv + l.num_h;
            let new = if val == 0 {
                halogen.then_some(-1)
            } else {
                (-1..=1).find(|&q| val == el_valence(l.el, q, 0))
            };
            let Some(new) = new else { continue };
            if new != l.charge
                && metals.len() == 1
                && !(new == 1 && val == 4 && l.val() == 2 && l.cbv == 4 && l.bt[0] == l.bt[1])
            {
                at[metals[0]].charge -= new - at[lig].charge;
                at[lig].charge = new;
            }
        }
    }
    cut
}
