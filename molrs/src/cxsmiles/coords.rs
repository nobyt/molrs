//! 座標とくさび結合 (`wU:` / `wD:`) から立体を読む。
//!
//! 仕様では座標が SMILES の立体表記より優先される。四面体中心は `@` / `@@` に、
//! 二重結合は隣の単結合の `/` `\` に直し、以降の処理は SMILES と共通にする。

use super::*;
use crate::smarts::lone_pair_slot;
use crate::smiles::{BondKind, Chirality};

type V3 = [f64; 3];

/// 平面図でこれより小さい向き (正規化後) は判定不能とみなす。
const FLAT: f64 = 1e-2;
/// 2 本の結合をほぼ一直線とみなす sin の上限 (約 5 度)。
const STRAIGHT: f64 = 0.087;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// (a−d)·((b−d)×(c−d))
fn volume([a, b, c, d]: [V3; 4]) -> f64 {
    let (a, b, c) = (sub(a, d), sub(b, d), sub(c, d));
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// 四面体中心の向きを座標で決め直す。
///
/// 平面図ではくさびの始点になっている原子、立体座標では `@` の付いた原子が対象。
/// 座標から判定できない中心は SMILES の表記を残す。USPTO-MOL-M の約 2.5 万中心で
/// SMILES の `@` と突き合わせ、違いは対称な環の等価な書き方と金属錯体だけだった。
pub(super) fn apply_centers(mol: &mut ParsedMolecule, ext: &CxExtension) {
    if ext.coords.is_empty() {
        return;
    }
    let flat = ext.coords.iter().all(|c| c[2] == 0.0);
    let mut wedge = vec![0.0; mol.bonds.len()];
    let mut starts = vec![false; mol.atoms.len()];
    for d in &ext.drawn_bonds {
        let z = match d.kind {
            DrawnBondKind::Up => 1.0,
            DrawnBondKind::Down => -1.0,
            DrawnBondKind::Wavy => continue,
        };
        if let Some(b) = d.bond {
            // 終点側から見た z は逆だが、終点は対象にしない
            wedge[b] = if mol.bonds[b].a == d.atom { z } else { -z };
            starts[d.atom] = true;
        }
    }
    for (c, &starts_wedge) in starts.iter().enumerate() {
        let wanted = if flat {
            starts_wedge
        } else {
            mol.atoms[c].chirality.is_some()
        };
        if wanted {
            if let Some(ccw) = center(mol, ext, c, flat, &wedge) {
                mol.atoms[c].chirality = Some(if ccw {
                    Chirality::Anticlockwise
                } else {
                    Chirality::Clockwise
                });
            }
        }
    }
}

/// 隣が 3 つの中心で、書かれていない H か孤立電子対を SMILES の何番目に数えるか。
pub(super) fn implicit_slot(mol: &ParsedMolecule, c: usize) -> usize {
    use BondKind::*;
    let order = &mol.neighbor_order[c];
    if mol.atoms[c].explicit_h == Some(0) {
        let closures = order
            .iter()
            .filter(|&&b| mol.bonds[b].ring_closure.is_some());
        let saturated = |&b: &usize| {
            matches!(
                mol.bonds[b].kind,
                Elided | Single | Up | Down | Dative | DativeReverse
            )
        };
        lone_pair_slot(closures.count(), order.iter().all(saturated))
    } else {
        // H は直前の原子の次に数える
        let first = &mol.bonds[order[0]];
        usize::from(first.b == c && first.ring_closure.is_none())
    }
}

/// 中心 `c` が `@` (反時計回り) か。
fn center(
    mol: &ParsedMolecule,
    ext: &CxExtension,
    c: usize,
    flat: bool,
    wedge: &[f64],
) -> Option<bool> {
    use BondKind::*;
    let order = &mol.neighbor_order[c];
    let sp3 = |&b: &usize| {
        matches!(
            mol.bonds[b].kind,
            Elided | Single | Up | Down | Dative | DativeReverse
        ) || !matches!(mol.atoms[c].symbol.as_str(), "C" | "N")
    };
    if !(3..=4).contains(&order.len()) || !order.iter().all(sp3) || mol.atoms[c].aromatic {
        return None;
    }
    let mut points: Vec<V3> = Vec::with_capacity(4);
    for &b in order {
        let bond = &mol.bonds[b];
        let other = if bond.a == c { bond.b } else { bond.a };
        let mut v = sub(ext.coords[other], ext.coords[c]);
        let len = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if len < 1e-6 {
            return None;
        }
        v = v.map(|x| x / len);
        if flat {
            // 相手側から描いたくさびは、この中心の立体を表さない
            let starts_here = ext
                .drawn_bonds
                .iter()
                .any(|d| d.atom == c && d.bond == Some(b));
            if starts_here {
                v[2] = if bond.a == c { wedge[b] } else { -wedge[b] };
            }
        }
        points.push(v);
    }
    if points.len() == 3 {
        // T 字形 (くさびの付いていない 2 本が一直線) は手前と奥の区別が付かない
        // 曖昧な描き方で、下の体積も 0 に近い
        let plain: Vec<&V3> = points.iter().filter(|p| p[2] == 0.0).collect();
        if let (true, [p, q]) = (flat, &plain[..]) {
            if (p[0] * q[1] - p[1] * q[0]).abs() < STRAIGHT {
                return None;
            }
        }
        // 書かれていない H か孤立電子対は残りの逆側にある
        let rest = [0, 1, 2].map(|k| -points.iter().map(|p| p[k]).sum::<f64>());
        points.insert(implicit_slot(mol, c), rest);
    }
    let v = volume([points[0], points[1], points[2], points[3]]);
    (v.abs() > FLAT).then_some(v > 0.0)
}

/// 二重結合 `b` の両端で番号の最も小さい隣接原子が同じ側にあるか。
pub(super) fn is_cis(mol: &ParsedMolecule, ext: &CxExtension, b: usize) -> Option<bool> {
    let (j, k) = (mol.bonds[b].a, mol.bonds[b].b);
    let smallest = |x: usize| {
        let others = mol.neighbor_order[x].iter().filter(|&&e| e != b);
        others.map(|&e| mol.bonds[e].a + mol.bonds[e].b - x).min()
    };
    let p = |i: usize| ext.coords[i];
    let axis = sub(p(k), p(j));
    let len2 = axis.iter().map(|x| x * x).sum::<f64>();
    // 軸に垂直な成分
    let perp = |i: usize, x: usize| {
        let v = sub(p(i), p(x));
        let t = (0..3).map(|n| v[n] * axis[n]).sum::<f64>() / len2;
        let w = [0, 1, 2].map(|n| v[n] - t * axis[n]);
        let len = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        (len > 0.1 * len2.sqrt()).then_some(w)
    };
    let (u, v) = (perp(smallest(j)?, j)?, perp(smallest(k)?, k)?);
    let dot = (0..3).map(|n| u[n] * v[n]).sum::<f64>();
    Some(dot > 0.0)
}
