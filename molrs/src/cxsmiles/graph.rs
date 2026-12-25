//! 拡張部を反映した分子グラフの構築。

use super::*;
use crate::graph::build_graph_from_parsed;
use crate::rings::symmetrized_sssr;
use crate::smiles::BondKind;

pub(super) fn build(cx: &CxSmiles) -> Result<MoleculeGraph, ChemError> {
    let mut mol = cx.mol.clone();
    for d in &cx.ext.drawn_bonds {
        if d.kind == DrawnBondKind::Wavy {
            mol.atoms[d.atom].chirality = None;
        }
    }
    // 結合を抜くと番号が変わるので、番号で指す環内二重結合が先
    apply_ring_double_bonds(&mut mol, &cx.ext.ring_double_bonds)?;
    let mut dropped = vec![false; mol.bonds.len()];
    for b in cx.ext.coordinate_bonds.iter().chain(&cx.ext.hydrogen_bonds) {
        dropped[b.bond] = true;
    }
    if dropped.contains(&true) {
        drop_bonds(&mut mol, &dropped);
    }
    build_graph_from_parsed(mol, &cx.smiles)
}

/// 結合を取り除く。配位数が変わる原子の `@` は意味を失うので外す。
fn drop_bonds(mol: &mut ParsedMolecule, dropped: &[bool]) {
    let mut renumbered = Vec::with_capacity(dropped.len());
    let mut next = 0;
    for &d in dropped {
        renumbered.push(next);
        next += usize::from(!d);
    }
    for (atom, order) in mol.atoms.iter_mut().zip(&mut mol.neighbor_order) {
        let before = order.len();
        order.retain(|&b| !dropped[b]);
        if order.len() != before {
            atom.chirality = None;
        }
        for b in order {
            *b = renumbered[*b];
        }
    }
    let mut i = 0;
    mol.bonds.retain(|_| {
        i += 1;
        !dropped[i - 1]
    });
}

/// `c:` / `t:` を、隣の単結合の `/` `\` に置き換える。
///
/// 7 員環以下の環内二重結合は必ずシスで、グラフ側も立体を持たないので触らない。
fn apply_ring_double_bonds(
    mol: &mut ParsedMolecule,
    marks: &[RingDoubleBonds],
) -> Result<(), ChemError> {
    let listed: Vec<(usize, bool)> = marks
        .iter()
        .filter(|m| m.stereo != RingBondStereo::Unspecified)
        .flat_map(|m| {
            let trans = m.stereo == RingBondStereo::Trans;
            m.bonds.iter().map(move |&b| (b, trans))
        })
        .collect();
    if listed.is_empty() {
        return Ok(());
    }
    let edges: Vec<(usize, usize)> = mol.bonds.iter().map(|b| (b.a, b.b)).collect();
    let rings = symmetrized_sssr(mol.atoms.len(), &edges);
    let in_small_ring = |b: usize| {
        let (x, y) = edges[b];
        let has = |r: &&Vec<usize>| r.contains(&x) && r.contains(&y);
        rings.iter().filter(has).any(|r| r.len() < 8)
    };

    // 結合 b が a→b 向きに `/` かどうかを変数とし、2 変数の一致・不一致の制約を集める。
    // `outward(b, x)` は「原子 x から出ていく向きでは反転するか」
    let outward = |b: usize, x: usize| edges[b].1 == x;
    let singles = |x: usize, except: usize| -> Vec<usize> {
        let mut v: Vec<usize> = mol.neighbor_order[x].clone();
        v.retain(|&b| b != except);
        v.sort_by_key(|&b| edges[b].0 + edges[b].1 - x); // 相手の原子番号順
        v
    };
    let markable = |b: usize| {
        use BondKind::*;
        matches!(mol.bonds[b].kind, Elided | Single | Up | Down)
    };
    let mut constraints: Vec<(usize, usize, bool)> = Vec::new(); // (b1, b2, 異なる)
    let mut specified = Vec::new();
    for &(b, trans) in &listed {
        if mol.bonds[b].kind != BondKind::Double || in_small_ring(b) {
            continue;
        }
        let (j, k) = edges[b];
        let (Some(&i), Some(&l)) = (singles(j, b).first(), singles(k, b).first()) else {
            continue;
        };
        if !markable(i) || !markable(l) {
            continue;
        }
        specified.push(b);
        constraints.push((i, l, trans ^ outward(i, j) ^ outward(l, k)));
    }
    // 同じ sp2 原子の 2 つの置換基は反対側にある
    for (b, _) in edges.iter().enumerate() {
        if mol.bonds[b].kind != BondKind::Double {
            continue;
        }
        for x in [edges[b].0, edges[b].1] {
            if let [p, q] = singles(x, b)[..] {
                if markable(p) && markable(q) {
                    constraints.push((p, q, !(outward(p, x) ^ outward(q, x))));
                }
            }
        }
    }

    let mut up: Vec<Option<bool>> = mol
        .bonds
        .iter()
        .map(|b| match b.kind {
            BondKind::Up => Some(true),
            BondKind::Down => Some(false),
            _ => None,
        })
        .collect();
    let conflict = || ChemError::InvalidSmiles("CXSMILES: contradictory c:/t: features".into());
    // `c:` / `t:` の制約 (先頭側) だけが新しい印を付ける。残りは矛盾の検査に使う
    let (assign, exclusive) = constraints.split_at(specified.len());
    let settle = |up: &mut Vec<Option<bool>>| -> Result<bool, ChemError> {
        let mut changed = false;
        for (n, &(p, q, differ)) in assign.iter().chain(exclusive).enumerate() {
            match (up[p], up[q]) {
                (Some(x), Some(y)) if (x != y) != differ => return Err(conflict()),
                (Some(x), None) if n < assign.len() || needed(assign, q) => {
                    up[q] = Some(x ^ differ);
                    changed = true;
                }
                (None, Some(y)) if n < assign.len() || needed(assign, p) => {
                    up[p] = Some(y ^ differ);
                    changed = true;
                }
                _ => {}
            }
        }
        Ok(changed)
    };
    loop {
        while settle(&mut up)? {}
        // まだ決まっていない組は、向きを 1 つ任意に選んでよい
        match assign.iter().find(|c| up[c.0].is_none()) {
            Some(c) => up[c.0] = Some(true),
            None => break,
        }
    }

    // 印は隣の二重結合にも効く。指定のない結合に立体を与えてしまうなら諦める
    let marked =
        |x: usize, b: usize, up: &[Option<bool>]| singles(x, b).iter().any(|&s| up[s].is_some());
    let before: Vec<Option<bool>> = mol
        .bonds
        .iter()
        .map(|b| matches!(b.kind, BondKind::Up | BondKind::Down).then_some(true))
        .collect();
    for (b, &(x, y)) in edges.iter().enumerate() {
        let both = |up: &[Option<bool>]| marked(x, b, up) && marked(y, b, up);
        if mol.bonds[b].kind == BondKind::Double
            && !specified.contains(&b)
            && !in_small_ring(b)
            && both(&up)
            && !both(&before)
        {
            return Err(ChemError::Unsupported(
                "ring double bond of unspecified geometry between specified ones".into(),
            ));
        }
    }
    for (bond, up) in mol.bonds.iter_mut().zip(up) {
        if let Some(up) = up {
            bond.kind = if up { BondKind::Up } else { BondKind::Down };
        }
    }
    Ok(())
}

fn needed(assign: &[(usize, usize, bool)], b: usize) -> bool {
    assign.iter().any(|c| c.0 == b || c.1 == b)
}
