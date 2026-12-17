//! 内部表現 → SMILES。
//!
//! 立体は「書いて確かめる」: いったん @ や / を仮に置いた SMILES を
//! molrs で読み直し、molrs の CIP 判定が名前の記述子と食い違う中心だけ
//! 反転する。CIP は中心どうしで依存し得るので、一致するまで繰り返す。

use std::collections::HashMap;

use molrs::graph::build_molecule_graph;

use crate::structure::{Atom, Component, StereoDescriptor, StereoMode, Structure};

use super::WriteError;

const ORGANIC: &[&str] = &["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];

fn implicit_h(elem: &str, used: u8) -> Option<u8> {
    let vals: &[u8] = match elem {
        "B" => &[3],
        "C" => &[4],
        "N" => &[3],
        "O" => &[2],
        "P" => &[3, 5],
        "S" => &[2, 4, 6],
        "F" => &[1],
        "Cl" | "Br" | "I" => &[1, 3, 5, 7],
        _ => return None,
    };
    Some(vals.iter().find(|&&v| v >= used).map(|v| v - used).unwrap_or(0))
}

/// 立体の書き方の指定 (成分ごと)。
#[derive(Default, Clone)]
struct StereoMarks {
    /// 原子 → 反時計回り (@) なら false, 時計回り (@@) なら true。
    chiral: HashMap<usize, bool>,
    /// 結合 → '/' (false) / '\' (true)。向きは結合の a → b。
    dir: HashMap<usize, bool>,
}

struct Writer<'a> {
    c: &'a Component,
    adj: Vec<Vec<(usize, usize)>>,
    marks: &'a StereoMarks,
    out: String,
    /// 成分の原子 → SMILES 中の原子番号 (全成分通し)
    pos: Vec<usize>,
    next_pos: usize,
    children: Vec<Vec<(usize, usize)>>,
    ring_bonds: Vec<Vec<usize>>,
    order: Vec<usize>,
    ring_digit: HashMap<usize, usize>,
    free_digits: Vec<usize>,
}

impl<'a> Writer<'a> {
    fn new(c: &'a Component, marks: &'a StereoMarks, start_pos: usize) -> Writer<'a> {
        let n = c.atoms.len();
        let mut adj = vec![vec![]; n];
        for (i, b) in c.bonds.iter().enumerate() {
            adj[b.a].push((b.b, i));
            adj[b.b].push((b.a, i));
        }
        Writer {
            c,
            adj,
            marks,
            out: String::new(),
            pos: vec![usize::MAX; n],
            next_pos: start_pos,
            children: vec![vec![]; n],
            ring_bonds: vec![vec![]; n],
            order: vec![usize::MAX; n],
            ring_digit: HashMap::new(),
            free_digits: (1..100).rev().collect(),
        }
    }

    /// 深さ優先で木と環閉じ結合を決める (反復版)。
    fn plan(&mut self, root: usize, counter: &mut usize) {
        let mut stack = vec![(root, usize::MAX)];
        let mut tree_bond = vec![usize::MAX; self.c.atoms.len()];
        while let Some((u, via)) = stack.pop() {
            if self.order[u] != usize::MAX {
                continue;
            }
            self.order[u] = *counter;
            *counter += 1;
            if via != usize::MAX {
                let b = self.c.bonds[via];
                let p = if b.a == u { b.b } else { b.a };
                self.children[p].push((u, via));
                tree_bond[u] = via;
            }
            let nb: Vec<(usize, usize)> = self.adj[u].clone();
            for &(v, bi) in nb.iter().rev() {
                if self.order[v] == usize::MAX {
                    stack.push((v, bi));
                }
            }
        }
        for (bi, b) in self.c.bonds.iter().enumerate() {
            if tree_bond[b.a] != bi && tree_bond[b.b] != bi {
                self.ring_bonds[b.a].push(bi);
                self.ring_bonds[b.b].push(bi);
            }
        }
    }

    fn bond_sym(&self, bi: usize, from: usize) -> String {
        let b = self.c.bonds[bi];
        match b.order.as_u8() {
            2 => "=".into(),
            3 => "#".into(),
            4 => "$".into(),
            _ => match self.marks.dir.get(&bi) {
                Some(&d) => {
                    let d = if from == b.a { d } else { !d };
                    if d { "\\".into() } else { "/".into() }
                }
                None => String::new(),
            },
        }
    }

    fn atom_text(&self, i: usize) -> String {
        let a: &Atom = &self.c.atoms[i];
        let used: u8 = self.adj[i].iter().map(|&(_, bi)| self.c.bonds[bi].order.as_u8()).sum();
        let chir = self.marks.chiral.get(&i);
        let organic = ORGANIC.contains(&a.element.as_str());
        let plain = organic
            && a.charge == 0
            && a.isotope.is_none()
            && a.radical == 0
            && chir.is_none()
            && implicit_h(&a.element, used) == Some(a.hydrogens);
        if plain {
            return a.element.clone();
        }
        let mut s = String::from("[");
        if let Some(iso) = a.isotope {
            s.push_str(&iso.to_string());
        }
        s.push_str(&a.element);
        if let Some(&cw) = chir {
            s.push_str(if cw { "@@" } else { "@" });
        }
        if a.hydrogens > 0 {
            s.push('H');
            if a.hydrogens > 1 {
                s.push_str(&a.hydrogens.to_string());
            }
        }
        match a.charge {
            0 => {}
            1 => s.push('+'),
            -1 => s.push('-'),
            q if q > 0 => s.push_str(&format!("+{q}")),
            q => s.push_str(&format!("-{}", -q)),
        }
        s.push(']');
        s
    }

    fn emit(&mut self, u: usize) {
        self.pos[u] = self.next_pos;
        self.next_pos += 1;
        let t = self.atom_text(u);
        self.out.push_str(&t);
        // 環閉じ
        let mut rbs = self.ring_bonds[u].clone();
        rbs.sort_by_key(|&bi| {
            let b = self.c.bonds[bi];
            let v = if b.a == u { b.b } else { b.a };
            self.order[v]
        });
        for bi in rbs {
            let b = self.c.bonds[bi];
            let v = if b.a == u { b.b } else { b.a };
            if self.order[v] > self.order[u] {
                let d = self.free_digits.pop().unwrap_or(99);
                let sym = self.bond_sym(bi, u);
                self.out.push_str(&sym);
                self.out.push_str(&digit(d));
                self.ring_digit.insert(bi, d);
            } else if let Some(d) = self.ring_digit.remove(&bi) {
                self.out.push_str(&digit(d));
                self.free_digits.push(d);
                self.free_digits.sort_by(|a, b| b.cmp(a));
            }
        }
        let kids = self.children[u].clone();
        let n = kids.len();
        for (k, (v, bi)) in kids.into_iter().enumerate() {
            let sym = self.bond_sym(bi, u);
            if k + 1 < n {
                self.out.push('(');
                self.out.push_str(&sym);
                self.emit(v);
                self.out.push(')');
            } else {
                self.out.push_str(&sym);
                self.emit(v);
            }
        }
    }

    fn write(mut self) -> (String, Vec<usize>, usize) {
        let mut counter = 0;
        let mut first = true;
        for root in 0..self.c.atoms.len() {
            if self.order[root] != usize::MAX {
                continue;
            }
            self.plan(root, &mut counter);
            if !first {
                self.out.push('.');
            }
            first = false;
            self.emit(root);
        }
        (self.out, self.pos, self.next_pos)
    }
}

fn digit(d: usize) -> String {
    if d < 10 {
        d.to_string()
    } else {
        format!("%{d}")
    }
}

/// 立体なしでよければ、成分を 1 回書くだけ。
fn write_all(s: &Structure, marks: &[StereoMarks]) -> (String, Vec<Vec<usize>>) {
    let mut parts = Vec::new();
    let mut maps = Vec::new();
    let mut next = 0;
    for (ci, c) in s.components.iter().enumerate() {
        for k in 0..c.count.max(1) {
            let (smi, pos, nx) = Writer::new(c, &marks[ci], next).write();
            next = nx;
            if k == 0 {
                maps.push(pos);
            }
            parts.push(smi);
        }
    }
    (parts.join("."), maps)
}

/// 内部表現を SMILES にする。立体が表せなかったものは warnings に入る。
pub fn to_smiles(s: &Structure) -> Result<(String, Vec<String>), WriteError> {
    let mut warnings = Vec::new();
    let mut marks: Vec<StereoMarks> = vec![StereoMarks::default(); s.components.len()];
    // 反転させる結合 (二重結合の記述子ごと)
    let mut flip_bond: Vec<Vec<Option<usize>>> = vec![];
    for (ci, c) in s.components.iter().enumerate() {
        let mut fb = vec![];
        for d in &c.stereo {
            match d {
                StereoDescriptor::Tetrahedral { atom, mode, .. } => {
                    match mode {
                        StereoMode::Racemic => warnings.push("racemic descriptor not expressible in SMILES; omitted".into()),
                        StereoMode::Relative => {
                            warnings.push("relative configuration written as absolute".into());
                            marks[ci].chiral.insert(*atom, false);
                        }
                        StereoMode::Absolute => {
                            marks[ci].chiral.insert(*atom, false);
                        }
                    }
                    fb.push(None);
                }
                StereoDescriptor::DoubleBond { a, b, .. } => {
                    let pick = |x: usize, y: usize| -> Option<usize> {
                        c.bonds
                            .iter()
                            .enumerate()
                            .filter(|(_, bd)| bd.order.as_u8() == 1 && (bd.a == x || bd.b == x) && bd.a != y && bd.b != y)
                            .map(|(i, _)| i)
                            .min_by_key(|i| marks[ci].dir.contains_key(i))
                    };
                    let (Some(ba), Some(bb)) = (pick(*a, *b), pick(*b, *a)) else {
                        warnings.push("double bond stereo: no substituent to mark".into());
                        fb.push(None);
                        continue;
                    };
                    marks[ci].dir.entry(ba).or_insert(false);
                    let flip = if marks[ci].dir.contains_key(&bb) { ba } else { bb };
                    marks[ci].dir.entry(bb).or_insert(false);
                    fb.push(Some(flip));
                }
                StereoDescriptor::Unresolved { text, reason } => {
                    warnings.push(format!("stereo descriptor {text} not applied: {reason}"));
                    fb.push(None);
                }
            }
        }
        flip_bond.push(fb);
    }
    let has_stereo = marks.iter().any(|m| !m.chiral.is_empty() || !m.dir.is_empty());
    if !has_stereo {
        return Ok((write_all(s, &marks).0, warnings));
    }
    for _ in 0..12 {
        let (smi, maps) = write_all(s, &marks);
        let g = build_molecule_graph(&smi).map_err(|e| WriteError::Invalid(format!("{smi}: {e}")))?;
        let mut changed = false;
        let mut unmatched = vec![];
        for (ci, c) in s.components.iter().enumerate() {
            for (k, d) in c.stereo.iter().enumerate() {
                match d {
                    StereoDescriptor::Tetrahedral { atom, cip, mode } if *mode != StereoMode::Racemic => {
                        let Some(gi) = g.parser_to_graph.get(maps[ci][*atom]).copied().flatten() else { continue };
                        let want = cip.to_ascii_uppercase();
                        match g.atoms[gi].chiral_tag {
                            Some(t) if t == want => {}
                            Some(_) => {
                                let e = marks[ci].chiral.get_mut(atom).unwrap();
                                *e = !*e;
                                changed = true;
                            }
                            None => {
                                unmatched.push(format!("atom {atom} is not a stereocentre for {cip}"));
                                // 立体中心でない原子の @ は書かない (`[C@H2]`)
                                if marks[ci].chiral.remove(atom).is_some() {
                                    changed = true;
                                }
                            }
                        }
                    }
                    StereoDescriptor::DoubleBond { a, b, cip, .. } => {
                        let Some(fbi) = flip_bond[ci][k] else { continue };
                        let ga = g.parser_to_graph.get(maps[ci][*a]).copied().flatten();
                        let gb = g.parser_to_graph.get(maps[ci][*b]).copied().flatten();
                        let (Some(ga), Some(gb)) = (ga, gb) else { continue };
                        let bond = g.bonds.iter().find(|x| (x.begin_idx == ga && x.end_idx == gb) || (x.begin_idx == gb && x.end_idx == ga));
                        match bond.and_then(|x| x.stereo) {
                            Some(t) if t == *cip => {}
                            Some(_) => {
                                let e = marks[ci].dir.get_mut(&fbi).unwrap();
                                *e = !*e;
                                changed = true;
                            }
                            None => unmatched.push(format!("double bond {a}-{b} is not stereogenic for {cip}")),
                        }
                    }
                    _ => {}
                }
            }
        }
        if !changed {
            for u in unmatched {
                warnings.push(u.clone());
            }
            // 立体として成り立たなかった印は外して書き直す
            return Ok((smi, warnings));
        }
    }
    warnings.push("stereo assignment did not converge".into());
    Ok((write_all(s, &marks).0, warnings))
}
