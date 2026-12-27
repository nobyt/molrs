//! 拡張部を反映した分子グラフの構築。

use super::*;
use crate::graph::build_graph_from_parsed;
use crate::rings::symmetrized_sssr;
use crate::smiles::BondKind;

/// 座標・くさび・波線・`c:` / `t:` を `@` と `/` `\` に反映した分子。結合番号は変わらない。
pub(super) fn with_stereo(cx: &CxSmiles) -> Result<ParsedMolecule, ChemError> {
    let mut mol = cx.mol.clone();
    coords::apply_centers(&mut mol, &cx.ext);
    for d in &cx.ext.drawn_bonds {
        if d.kind == DrawnBondKind::Wavy {
            mol.atoms[d.atom].chirality = None;
        }
    }
    apply_double_bonds(&mut mol, &cx.ext)?;
    Ok(mol)
}

pub(super) fn build(cx: &CxSmiles) -> Result<MoleculeGraph, ChemError> {
    let mut mol = with_stereo(cx)?;
    mark_dative(&mut mol, &cx.ext.coordinate_bonds);
    let mut dropped = vec![false; mol.bonds.len()];
    for b in &cx.ext.hydrogen_bonds {
        dropped[b.bond] = true;
    }
    if dropped.contains(&true) {
        drop_bonds(&mut mol, &dropped);
    }
    build_graph_from_parsed(mol, &cx.smiles)
}

/// `C:` の結合を、書かれた次数によらず `->` / `<-` にする。
pub(super) fn mark_dative(mol: &mut ParsedMolecule, coordinate_bonds: &[AtomBond]) {
    for c in coordinate_bonds {
        move_mark(mol, c.bond);
        let bond = &mut mol.bonds[c.bond];
        bond.kind = if bond.a == c.atom {
            BondKind::Dative
        } else {
            BondKind::DativeReverse
        };
    }
}

/// 結合 `b` の `/` `\` を、二重結合の同じ端にあるもう 1 つの置換基に移す。
fn move_mark(mol: &mut ParsedMolecule, b: usize) {
    let up = match mol.bonds[b].kind {
        BondKind::Up => true,
        BondKind::Down => false,
        _ => return,
    };
    let double = |x: usize| {
        let mut around = mol.neighbor_order[x].iter();
        around.any(|&e| mol.bonds[e].kind == BondKind::Double)
    };
    let mut moved = Vec::new();
    for x in [mol.bonds[b].a, mol.bonds[b].b] {
        if !double(x) {
            continue;
        }
        for &e in &mol.neighbor_order[x] {
            let bond = &mol.bonds[e];
            let free = matches!(bond.kind, BondKind::Elided | BondKind::Single);
            // 隣にも二重結合があれば、そちらの立体まで決めてしまう
            if e != b && free && !double(bond.a + bond.b - x) {
                // 同じ原子の 2 つの置換基は反対側にある
                moved.push((e, up ^ (mol.bonds[b].b == x) ^ (bond.b != x)));
            }
        }
    }
    for (e, up) in moved {
        mol.bonds[e].kind = if up { BondKind::Up } else { BondKind::Down };
    }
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

/// SMILES の `/` `\` が表す向き。両端で番号の最も小さい隣接原子が同じ側なら true。
pub(super) fn written_cis(mol: &ParsedMolecule, b: usize) -> Option<bool> {
    // 端 x から見て、番号の最も小さい隣接原子が `/` の側か
    let side = |x: usize| {
        let others = mol.neighbor_order[x].iter().filter(|&&e| e != b);
        let other = |e: usize| mol.bonds[e].a + mol.bonds[e].b - x;
        let smallest = others.clone().map(|&e| other(e)).min()?;
        others.clone().find_map(|&e| {
            let up = match mol.bonds[e].kind {
                BondKind::Up => true,
                BondKind::Down => false,
                _ => return None,
            };
            Some(up ^ (mol.bonds[e].b == x) ^ (other(e) != smallest))
        })
    };
    Some(side(mol.bonds[b].a)? == side(mol.bonds[b].b)?)
}

/// 二重結合の立体を拡張部 (座標, `c:` / `t:` / `ctu:`, `w:`) に合わせて `/` `\` で書き直す。
///
/// 7 員環以下の環内二重結合は必ずシスで、グラフ側も立体を持たないので触らない。
fn apply_double_bonds(mol: &mut ParsedMolecule, ext: &CxExtension) -> Result<(), ChemError> {
    // SMILES に書かれている立体と、拡張部を反映した立体 (Some(シス))
    let before: Vec<Option<bool>> = (0..mol.bonds.len())
        .map(|b| match mol.bonds[b].kind {
            BondKind::Double => written_cis(mol, b),
            _ => None,
        })
        .collect();
    let mut after = before.clone();
    if !ext.coords.is_empty() {
        for (b, cis) in after.iter_mut().enumerate() {
            if cis.is_some() {
                *cis = coords::is_cis(mol, ext, b).or(*cis);
            }
        }
    }
    for m in &ext.ring_double_bonds {
        for &b in &m.bonds {
            after[b] = match m.stereo {
                RingBondStereo::Cis => Some(true),
                RingBondStereo::Trans => Some(false),
                RingBondStereo::Unspecified => None,
            };
        }
    }
    for d in &ext.drawn_bonds {
        // 波線が二重結合の端から出ていれば、その二重結合は不明
        for &b in &mol.neighbor_order[d.atom] {
            if d.kind == DrawnBondKind::Wavy && d.bond != Some(b) {
                after[b] = None;
            }
        }
    }
    if after == before {
        return Ok(());
    }
    for b in &mut mol.bonds {
        if matches!(b.kind, BondKind::Up | BondKind::Down) {
            b.kind = BondKind::Single;
        }
    }
    let listed: Vec<(usize, bool)> = after
        .iter()
        .enumerate()
        .filter_map(|(b, cis)| Some((b, !(*cis)?)))
        .collect();
    mark_double_bonds(mol, &listed)
}

/// 二重結合 (番号, トランスか) を、隣の単結合の `/` `\` で表す。
pub(super) fn mark_double_bonds(
    mol: &mut ParsedMolecule,
    listed: &[(usize, bool)],
) -> Result<(), ChemError> {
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
        matches!(mol.bonds[b].kind, Elided | Single)
    };
    let mut constraints: Vec<(usize, usize, bool)> = Vec::new(); // (b1, b2, 異なる)
    let mut specified = Vec::new();
    for &(b, trans) in listed {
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

    let mut up: Vec<Option<bool>> = vec![None; mol.bonds.len()];
    let conflict = || ChemError::InvalidSmiles("CXSMILES: contradictory double bond stereo".into());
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
    for (b, &(x, y)) in edges.iter().enumerate() {
        if mol.bonds[b].kind == BondKind::Double
            && !specified.contains(&b)
            && !in_small_ring(b)
            && marked(x, b, &up)
            && marked(y, b, &up)
        {
            return Err(ChemError::Unsupported(
                "double bond of unspecified geometry between specified ones".into(),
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

/// 原子ごとの断片の番号 (`.` で区切った順)。
pub(super) fn fragments(mol: &ParsedMolecule) -> Vec<usize> {
    let mut of = vec![usize::MAX; mol.atoms.len()];
    let mut count = 0;
    for start in 0..of.len() {
        if of[start] != usize::MAX {
            continue;
        }
        of[start] = count;
        let mut stack = vec![start];
        while let Some(x) = stack.pop() {
            for &b in &mol.neighbor_order[x] {
                let y = mol.bonds[b].a + mol.bonds[b].b - x;
                if of[y] == usize::MAX {
                    of[y] = count;
                    stack.push(y);
                }
            }
        }
        count += 1;
    }
    of
}
