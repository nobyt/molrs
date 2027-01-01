//! 組み立て中の分子断片。
//!
//! mancude 環の結合は次数を決めずに持ち、すべての置換を済ませた後で
//! [`Frag::kekulize`] が単結合 / 二重結合を割り当てる。水素数も最後に
//! [`Frag::into_component`] で原子価から決める。

use molrs::smiles::{parse_smiles, BondKind};

use super::BuildError;
use crate::ast::Span;
use crate::structure::{AnnotationKind, Atom, Bond, BondOrder, Component, LocantLabel, SpanAnnotation, StereoDescriptor};

/// 接頭語 `ylo` を表す仮の水素の質量数。
pub const YLO: u16 = 999;
/// 金属の上の水素の接頭語 `hydrido` (`chloro(hydrido)ruthenium(2+)`) を表す仮の水素の質量数。
pub const HYDRIDO: u16 = 997;

#[derive(Debug, Clone)]
pub struct BAtom {
    pub elem: String,
    pub charge: i8,
    pub isotope: Option<u16>,
    pub lambda: Option<u8>,
    pub radical: u8,
    /// mancude 環の原子 (二重結合を 1 本受け持つ候補)。
    pub mancude: bool,
    /// 指示水素・hydro・付加水素で飽和された。
    pub sat: bool,
    /// Kekulé 化できないときに水素を補ってよい原子か (指示水素・付加水素の省略)。
    pub hcand: bool,
    /// 水素を補う優先度 (小さいほど先)。
    pub hpref: u8,
    /// 主母体のロカント。
    pub label: String,
    /// もう 1 つのロカント (スピロ原子 `spiro[indoline-3,1'-...]` の 1')。
    pub alias: String,
    /// ロカントの名前空間 (0 = 今の断片の母体)。
    pub scope: u32,
    /// 名前空間ごとの通し番号 (LocantLabel 用)。
    pub scope_id: u32,
    /// 水素を補わない (PubChem の元素名の母体 `dihexoxytin` = `[Sn](OR)OR`)。
    pub bare: bool,
}

impl BAtom {
    pub fn new(elem: &str) -> BAtom {
        BAtom {
            elem: elem.to_string(),
            charge: 0,
            isotope: None,
            lambda: None,
            radical: 0,
            mancude: false,
            sat: false,
            hcand: false,
            hpref: 9,
            label: String::new(),
            alias: String::new(),
            scope: 0,
            scope_id: 0,
            bare: false,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BBond {
    pub a: usize,
    pub b: usize,
    pub order: u8,
    pub mancude: bool,
}

/// 二重結合の相手が未定 (ylidene の置換基 `N'-[(E)-phenylmethylidene]...` は、付けたときに相手が決まる)。
pub const PENDING: usize = usize::MAX;
/// 二重結合の相手が Kekulé 化の後に決まる (部分水素化した中員環 `(3E,7E)-...-2,5,6,9-tetrahydroazonine`)。
pub const PENDING_KEKULE: usize = usize::MAX - 1;

/// 水素を補う原子と、残りの二重結合 (`find_drop`)。
type Drop = (Vec<usize>, Vec<(usize, usize)>);

/// 空間配置 (Spatial) の隣で、もとから水素だった位置。
pub const SLOT_H: usize = usize::MAX - 2;
/// 空間配置の隣で、deoxy などで外した原子の位置 (次に付く置換基が先に入る)。
pub const SLOT_VACANT: usize = usize::MAX - 3;

/// 組み立て中の断片。
#[derive(Debug, Clone, Default)]
pub struct Frag {
    pub atoms: Vec<BAtom>,
    pub bonds: Vec<BBond>,
    /// 置換基の結合点 (原子, 次数)。
    pub attach: Vec<(usize, u8)>,
    pub stereo: Vec<StereoDescriptor>,
    /// 補った指示水素などの記録 (原子)。
    pub implied_h: Vec<usize>,
    /// 名前のバイト範囲と原子・結合の対応。
    pub annotations: Vec<SpanAnnotation>,
    /// 次に割り当てる名前空間番号。
    pub next_scope: u32,
    /// ステロイドなどの β 面の向き (基準の原子の立体を変える前に決めたもの)。
    pub face_cw: Option<bool>,
}

/// 元素・電荷ごとの許される原子価 (小さい順)。等電子の元素に読み替える。
pub fn valences(elem: &str, charge: i8) -> &'static [u8] {
    let e = match (elem, charge) {
        (e, 0) => e,
        ("N", 1) | ("B" | "Al" | "Ga" | "In" | "Tl", -1) => "C",
        ("P", 1) | ("As", 1) | ("Sb", 1) | ("Bi", 1) => "Si",
        // `diethylboranylium`: 結合 2 本の陽イオン
        ("B" | "Al" | "Ga" | "In" | "Tl", 1) => "O",
        ("N", -1) => "O",
        // 価数 2 (phosphanide) と 6 (hexafluorophosphate)
        ("P", -1) | ("As", -1) | ("Sb", -1) => "S",
        ("O", 1) | ("C", -1) => "N",
        ("S", 1) | ("Se", 1) | ("Te", 1) => "P",
        ("I", 1) | ("Br", 1) | ("Cl", 1) => "O",
        ("O", -1) | ("S", -1) | ("Se", -1) => "F",
        ("C", 1) | ("Si", 1) | ("Ge", 1) | ("Sn", 1) => "B",
        // `trimethylsilanide` (3), `pentafluorosilanuide` (5)
        ("Si" | "Ge" | "Sn" | "Pb", -1) => "P",
        // `propane-2,2-bis(ylium)`, `ethane-1,1-bis(ylium)` = CH3-CH(2+)
        ("C", 2) => "O",
        ("N", -2) | ("O", -2) | ("S", -2) => "F0",
        _ => "",
    };
    match e {
        "H" => &[1],
        "B" | "Al" | "Ga" | "In" | "Tl" => &[3],
        "Hg" | "Zn" | "Cd" | "Mg" => &[2],
        "Li" => &[1],
        "C" | "Si" | "Ge" | "Sn" | "Pb" => &[4],
        "N" => &[3],
        "P" | "As" | "Sb" => &[3, 5],
        "Bi" => &[3],
        "O" => &[2],
        "S" | "Se" | "Te" | "Po" => &[2, 4, 6],
        "F" => &[1],
        "Cl" | "Br" | "I" => &[1, 3, 5, 7],
        "F0" => &[0],
        _ => &[],
    }
}

impl Frag {
    /// ロカント順 SMILES のテンプレートから断片を作る。
    /// `labels` は原子ごとのロカント ("-" はなし)。
    pub fn from_template(smiles: &str, labels: Option<&str>) -> Result<Frag, BuildError> {
        let p = parse_smiles(smiles).map_err(|e| BuildError::Internal(format!("{smiles}: {e}")))?;
        let lab: Vec<&str> = labels.map(|l| l.split(' ').collect()).unwrap_or_default();
        let mut f = Frag { next_scope: 1, ..Default::default() };
        // `9^E`: この原子の二重結合の立体
        let mut geo: Vec<(usize, char)> = Vec::new();
        for (i, a) in p.atoms.iter().enumerate() {
            let mut b = BAtom::new(&a.symbol);
            b.charge = a.charge;
            b.isotope = a.isotope;
            b.mancude = a.aromatic;
            if let Some(&l) = lab.get(i) {
                let l = l.split_once('^').map_or(l, |(l, g)| {
                    geo.extend(g.chars().next().map(|g| (i, g)));
                    l
                });
                if l != "-" {
                    // `N6|N`: ロカントと別名
                    let (l, alias) = l.split_once('|').unwrap_or((l, ""));
                    b.label = l.to_string();
                    b.alias = alias.to_string();
                }
            }
            f.atoms.push(b);
        }
        for b in &p.bonds {
            let both_arom = p.atoms[b.a].aromatic && p.atoms[b.b].aromatic;
            let (order, mancude) = match b.kind {
                BondKind::Double => (2, false),
                BondKind::Triple => (3, false),
                BondKind::Quadruple => (4, false),
                BondKind::Aromatic => (1, true),
                BondKind::Elided => (1, both_arom),
                _ => (1, false),
            };
            f.bonds.push(BBond { a: b.a, b: b.b, order, mancude });
        }
        for (a, cip) in geo {
            if let Some(x) = f.bonds.iter().find(|x| x.order == 2 && (x.a == a || x.b == a)) {
                f.stereo.push(StereoDescriptor::DoubleBond { a, b: x.a + x.b - a, cip, cis_trans: None });
            }
        }
        // `[C@H]`, `[C@@]`: 保持名の母体に固定された空間配置
        for (i, a) in p.atoms.iter().enumerate() {
            let Some(ch) = a.chirality else { continue };
            let mut nb: Vec<usize> = p.neighbor_order[i].iter().map(|&bi| if p.bonds[bi].a == i { p.bonds[bi].b } else { p.bonds[bi].a }).collect();
            if a.explicit_h == Some(1) {
                // 暗黙の H は前の原子の直後 (前の原子がなければ先頭)
                let first = p.neighbor_order[i].first().copied();
                let has_prev = first.is_some_and(|bi| p.bonds[bi].ring_closure.is_none() && nb[0] < i);
                nb.insert(usize::from(has_prev), SLOT_H);
            }
            let Ok(nbrs) = <[usize; 4]>::try_from(nb) else { continue };
            let cw = matches!(ch, molrs::smiles::Chirality::Clockwise);
            f.stereo.push(StereoDescriptor::Spatial { atom: i, nbrs: nbrs.map(Some), cw });
        }
        f.mark_hcands();
        Ok(f)
    }

    /// 単一原子の断片。
    pub fn atom(elem: &str) -> Frag {
        Frag { atoms: vec![BAtom::new(elem)], next_scope: 1, ..Default::default() }
    }

    pub fn add_atom(&mut self, a: BAtom) -> usize {
        self.atoms.push(a);
        self.atoms.len() - 1
    }

    /// 名前スパンと原子・結合の対応を記録する。空スパンや空対象は無視する。
    pub fn annotate(&mut self, span: Span, kind: AnnotationKind, atoms: Vec<usize>, bonds: Vec<(usize, usize)>) {
        if span.start >= span.end || (atoms.is_empty() && bonds.is_empty()) {
            return;
        }
        self.annotations.push(SpanAnnotation { span, kind, atoms, bonds });
    }

    /// 原子 `from` を指すアノテーションを `to` に付け替える (仮の水素除去前用)。
    fn redirect_annotations(&mut self, from: usize, to: usize) {
        for ann in &mut self.annotations {
            for a in &mut ann.atoms {
                if *a == from {
                    *a = to;
                }
            }
            ann.bonds.retain(|&(x, y)| x != from && y != from);
        }
    }

    pub fn add_bond(&mut self, a: usize, b: usize, order: u8) {
        self.bonds.push(BBond { a, b, order, mancude: false });
        // 空間配置の原子に付く置換基は、外した原子の位置か水素の位置に入る
        for (x, y) in [(a, b), (b, a)] {
            for d in self.stereo.iter_mut() {
                if let StereoDescriptor::Spatial { atom, nbrs, .. } = d {
                    if *atom == x {
                        let slot = nbrs.iter().position(|n| *n == Some(SLOT_VACANT)).or_else(|| nbrs.iter().position(|n| *n == Some(SLOT_H)));
                        if let Some(k) = slot {
                            nbrs[k] = Some(y);
                        }
                    }
                }
            }
        }
    }

    /// 原子を 1 つ取り除き、番号を詰める。空間配置の隣だったなら、その位置は空き (SLOT_VACANT) になる。
    pub fn remove_atom(&mut self, i: usize) {
        self.atoms.remove(i);
        self.bonds.retain(|b| b.a != i && b.b != i);
        let fix = |x: usize| if x > i && x < SLOT_VACANT { x - 1 } else { x };
        for b in &mut self.bonds {
            b.a = fix(b.a);
            b.b = fix(b.b);
        }
        for a in &mut self.attach {
            a.0 = fix(a.0);
        }
        self.implied_h.retain(|&x| x != i);
        for x in &mut self.implied_h {
            *x = fix(*x);
        }
        for ann in &mut self.annotations {
            ann.atoms.retain(|&x| x != i);
            for x in &mut ann.atoms {
                *x = fix(*x);
            }
            ann.bonds.retain(|&(a, b)| a != i && b != i);
            for (a, b) in &mut ann.bonds {
                *a = fix(*a);
                if *b < PENDING_KEKULE {
                    *b = fix(*b);
                }
            }
        }
        self.annotations.retain(|ann| !ann.atoms.is_empty() || !ann.bonds.is_empty());
        let old = std::mem::take(&mut self.stereo);
        for d in old {
            let d = match d {
                StereoDescriptor::Spatial { atom, .. } if atom == i => continue,
                StereoDescriptor::Spatial { atom, nbrs, cw } => StereoDescriptor::Spatial {
                    atom: fix(atom),
                    nbrs: nbrs.map(|n| n.map(|v| if v == i { SLOT_VACANT } else { fix(v) })),
                    cw,
                },
                StereoDescriptor::Tetrahedral { atom, .. } | StereoDescriptor::RingRelative { a: atom, .. } if atom == i => continue,
                StereoDescriptor::RingRelative { b, .. } if b == i => continue,
                StereoDescriptor::DoubleBond { a, b, .. } if a == i || b == i => continue,
                StereoDescriptor::Tetrahedral { atom, cip, mode } => StereoDescriptor::Tetrahedral { atom: fix(atom), cip, mode },
                StereoDescriptor::RingRelative { a, b, cis } => StereoDescriptor::RingRelative { a: fix(a), b: fix(b), cis },
                StereoDescriptor::DoubleBond { a, b, cip, cis_trans } => StereoDescriptor::DoubleBond { a: fix(a), b: if b >= PENDING_KEKULE { b } else { fix(b) }, cip, cis_trans },
                u => u,
            };
            self.stereo.push(d);
        }
    }

    pub fn bond_index(&self, a: usize, b: usize) -> Option<usize> {
        self.bonds
            .iter()
            .position(|x| (x.a == a && x.b == b) || (x.a == b && x.b == a))
    }

    pub fn bond_order(&self, a: usize, b: usize) -> u8 {
        self.bond_index(a, b).map_or(0, |i| self.bonds[i].order)
    }

    pub fn neighbors(&self, a: usize) -> Vec<usize> {
        self.bonds
            .iter()
            .filter_map(|b| {
                if b.a == a {
                    Some(b.b)
                } else if b.b == a {
                    Some(b.a)
                } else {
                    None
                }
            })
            .collect()
    }

    /// 主母体 (scope 0) でロカント `label` を持つ原子。
    pub fn find_label(&self, label: &str) -> Option<usize> {
        self.atoms
            .iter()
            .position(|a| a.scope == 0 && a.label == label)
            // (別名は `|` 区切りで複数: biguanide の `1|N1|N`)
            .or_else(|| self.atoms.iter().position(|a| a.scope == 0 && a.alias.split('|').any(|x| x == label)))
    }

    /// 結合次数の和 (mancude 結合は 1 と数える)。
    /// 環の原子か (結合をたどって、別の結合から戻れる)
    fn on_cycle(&self, a: usize) -> bool {
        let ns = self.neighbors(a);
        ns.iter().any(|&start| {
            let mut seen = vec![false; self.atoms.len()];
            seen[a] = true;
            seen[start] = true;
            let mut stack = vec![start];
            while let Some(x) = stack.pop() {
                for y in self.neighbors(x) {
                    if !seen[y] {
                        seen[y] = true;
                        stack.push(y);
                    }
                }
            }
            ns.iter().any(|&o| o != start && seen[o])
        })
    }

    pub fn used_valence(&self, a: usize) -> u8 {
        self.bonds
            .iter()
            .filter(|b| b.a == a || b.b == a)
            .map(|b| b.order)
            .sum::<u8>()
            + self.attach.iter().filter(|x| x.0 == a).map(|x| x.1).sum::<u8>()
    }

    fn normal_valence(&self, a: usize) -> Option<u8> {
        let at = &self.atoms[a];
        if let Some(l) = at.lambda {
            return Some(l);
        }
        valences(&at.elem, at.charge).first().copied()
    }

    /// mancude 原子が環内の二重結合を 1 本受け持つか。
    pub fn wants_double(&self, a: usize) -> bool {
        let at = &self.atoms[a];
        if !at.mancude || at.sat {
            return false;
        }
        match self.normal_valence(a) {
            Some(v) => self.used_valence(a) + 1 + at.radical <= v,
            None => false,
        }
    }

    /// 原子 a にあと何本の結合 (水素の置き換え) を付けられるか。
    /// 水素を補える mancude 原子 (pyrrole の N など) は二重結合の分を引かない。
    pub fn free_valence(&self, a: usize) -> u8 {
        self.free_valence_impl(a, false)
    }

    /// 二重結合の分を必ず引く版 (省略ロカントの既定位置を選ぶときに使う)。
    pub fn free_valence_strict(&self, a: usize) -> u8 {
        self.free_valence_impl(a, true)
    }

    fn free_valence_impl(&self, a: usize, strict: bool) -> u8 {
        let at = &self.atoms[a];
        let used = self.used_valence(a) + at.radical;
        let pending = if self.wants_double(a) && (strict || !at.hcand) { 1 } else { 0 };
        let vals: &[u8] = match at.lambda {
            Some(_) => &[],
            None => valences(&at.elem, at.charge),
        };
        let v = at.lambda.or_else(|| vals.iter().copied().find(|&v| v >= used + pending).or(vals.first().copied()));
        match v {
            Some(v) => v.saturating_sub(used + pending),
            // 元素名の母体の遷移金属 (`dichloropalladium`): 原子価の表がないので 8 まで
            None if at.bare || at.charge == 0 && at.lambda.is_none() => 8u8.saturating_sub(used + pending),
            None => 0,
        }
    }

    /// 水素を補う候補の印を付ける。mancude 系 (連結成分) の Kekulé 構造が
    /// そのままでは作れない (原子数が奇数など) なら系の全原子を候補にし、
    /// そうでなければ N, P, As だけを候補にする (付加水素の省略に備える)。
    pub fn mark_hcands(&mut self) {
        let n = self.atoms.len();
        let mut comp = vec![usize::MAX; n];
        let mut comps: Vec<Vec<usize>> = Vec::new();
        for s in 0..n {
            if !self.atoms[s].mancude || comp[s] != usize::MAX {
                continue;
            }
            let id = comps.len();
            let mut stack = vec![s];
            comp[s] = id;
            let mut members = vec![];
            while let Some(x) = stack.pop() {
                members.push(x);
                for b in &self.bonds {
                    if !b.mancude {
                        continue;
                    }
                    let y = if b.a == x {
                        b.b
                    } else if b.b == x {
                        b.a
                    } else {
                        continue;
                    };
                    if comp[y] == usize::MAX {
                        comp[y] = id;
                        stack.push(y);
                    }
                }
            }
            comps.push(members);
        }
        for members in comps {
            let want: Vec<usize> = members.iter().copied().filter(|&a| self.wants_double(a)).collect();
            let ok = self.perfect_matching(&want).is_some();
            for &a in &members {
                self.atoms[a].hcand = false;
                let hetero = matches!(self.atoms[a].elem.as_str(), "N" | "P" | "As");
                if !ok || hetero {
                    self.atoms[a].hcand = true;
                }
                self.atoms[a].hpref = if hetero { 1 } else { 2 };
            }
        }
    }

    /// `want` の原子どうしを mancude 結合で完全マッチングする (バックトラック)。
    pub fn perfect_matching(&self, want: &[usize]) -> Option<Vec<(usize, usize)>> {
        if want.len() % 2 == 1 {
            return None;
        }
        let set: std::collections::HashSet<usize> = want.iter().copied().collect();
        let mut adj: std::collections::HashMap<usize, Vec<usize>> = Default::default();
        for b in &self.bonds {
            if b.mancude && set.contains(&b.a) && set.contains(&b.b) {
                adj.entry(b.a).or_default().push(b.b);
                adj.entry(b.b).or_default().push(b.a);
            }
        }
        let mut mate: std::collections::HashMap<usize, usize> = Default::default();
        let mut budget = 200_000usize;
        fn rec(
            want: &[usize],
            adj: &std::collections::HashMap<usize, Vec<usize>>,
            mate: &mut std::collections::HashMap<usize, usize>,
            budget: &mut usize,
        ) -> bool {
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            // 候補の最も少ない未マッチ原子を選ぶ
            let mut best: Option<(usize, Vec<usize>)> = None;
            for &a in want {
                if mate.contains_key(&a) {
                    continue;
                }
                let opts: Vec<usize> = adj
                    .get(&a)
                    .map(|v| v.iter().copied().filter(|y| !mate.contains_key(y)).collect())
                    .unwrap_or_default();
                if best.as_ref().is_none_or(|(_, o)| opts.len() < o.len()) {
                    best = Some((a, opts));
                }
            }
            let Some((a, opts)) = best else { return true };
            for y in opts {
                mate.insert(a, y);
                mate.insert(y, a);
                if rec(want, adj, mate, budget) {
                    return true;
                }
                mate.remove(&a);
                mate.remove(&y);
            }
            false
        }
        if rec(want, &adj, &mut mate, &mut budget) {
            let mut pairs: Vec<(usize, usize)> =
                mate.iter().filter(|(a, b)| a < b).map(|(a, b)| (*a, *b)).collect();
            pairs.sort();
            Some(pairs)
        } else {
            None
        }
    }

    /// mancude 結合に二重結合を割り当てる。そのままでは割り当てられなければ、
    /// 候補原子に水素を補って (指示水素・付加水素の省略) 再試行する。
    pub fn kekulize(&mut self) -> Result<(), BuildError> {
        let want: Vec<usize> = (0..self.atoms.len()).filter(|&a| self.wants_double(a)).collect();
        // `1-methyl-1-oxo-3H-1lambda6,2-benzothiazole`: =O と置換基の付いた λ6 の S に残る 1 本は環の S=N
        let sulfur: Vec<usize> = (0..self.atoms.len())
            .filter(|&a| {
                let x = &self.atoms[a];
                x.mancude && x.sat && x.charge == 0 && matches!(x.elem.as_str(), "S" | "Se" | "Te") && x.lambda == Some(self.used_valence(a) + x.radical + 1)
            })
            .collect();
        if !sulfur.is_empty() {
            let more: Vec<usize> = (0..self.atoms.len()).filter(|a| want.contains(a) || sulfur.contains(a)).collect();
            if let Some(p) = self.perfect_matching(&more) {
                self.apply_matching(&p);
                return Ok(());
            }
            let mut cands: Vec<usize> = more.iter().copied().filter(|&a| self.atoms[a].hcand && !sulfur.contains(&a)).collect();
            cands.sort_by_key(|&a| (self.atoms[a].hpref, super::label_key(&self.atoms[a].label), a));
            if self.try_drop(&more, &cands) {
                return Ok(());
            }
        }
        if want.is_empty() {
            self.clear_mancude();
            return Ok(());
        }
        if let Some(p) = self.perfect_matching(&want) {
            let p = self.preferred_matching(&want).unwrap_or(p);
            self.apply_matching(&p);
            return Ok(());
        }
        if super::skeleton_only() {
            self.clear_mancude();
            return Ok(());
        }
        // `thiophen-1-ium` = [SH+]: H+ の付いた O, S (`2H-thiophen-1-ium` は S+=C)
        let onium: Vec<usize> = want.iter().copied().filter(|&a| self.atoms[a].charge == 1 && matches!(self.atoms[a].elem.as_str(), "O" | "S" | "Se" | "Te")).collect();
        if !onium.is_empty() && self.try_drop(&want, &onium) {
            return Ok(());
        }
        let mut cands: Vec<usize> = want.iter().copied().filter(|&a| self.atoms[a].hcand).collect();
        // 同じ優先度なら最小のロカント (`pyrazolo[3,4-b]pyridine` は 1H。原子の順ではない)。
        // 付加水素が書かれていて残りの水素を補うときも最小のロカント (`imidazo[4,5-d]pyridazin-2(1H)-one` は
        // 1,3-ジヒドロ。OPSIN と同じ)
        cands.sort_by_key(|&a| (self.atoms[a].hpref, if self.atoms[a].scope == 0 { super::label_key(&self.atoms[a].label) } else { super::label_key("") }, a));
        if self.try_drop(&want, &cands) {
            return Ok(());
        }
        // 候補で足りなければ (環の N に置換基が付いたなど)、mancude の炭素ならどこでも
        let mut any: Vec<usize> = want.iter().copied().filter(|&a| self.atoms[a].elem == "C").collect();
        any.sort_by_key(|&a| (super::label_key(&self.atoms[a].label), a));
        if self.try_drop(&want, &any) {
            return Ok(());
        }
        // 互いに繋がらない環系が多い (`H-His-His-His-His-OH`: 補う水素が 4 つ以上): 環系ごとに補う
        let comps = self.mancude_components(&want);
        // (縮合環の中で飽和の原子に切られた組は同じ環系: 組とその隣の原子が重ならないときだけ)
        let hulls: Vec<std::collections::HashSet<usize>> = comps
            .iter()
            .map(|c| c.iter().flat_map(|&a| std::iter::once(a).chain(self.neighbors(a))).collect())
            .collect();
        let separate = (0..hulls.len()).all(|i| (i + 1..hulls.len()).all(|j| hulls[i].is_disjoint(&hulls[j])));
        if comps.len() > 1 && separate {
            let mut combo_all: Vec<usize> = Vec::new();
            let mut pairs_all: Vec<(usize, usize)> = Vec::new();
            for comp in &comps {
                if let Some(p) = self.perfect_matching(comp) {
                    pairs_all.extend(p);
                    continue;
                }
                let c1: Vec<usize> = cands.iter().copied().filter(|a| comp.contains(a)).collect();
                let c2: Vec<usize> = any.iter().copied().filter(|a| comp.contains(a)).collect();
                let Some((combo, p)) = self.find_drop(comp, &c1).or_else(|| self.find_drop(comp, &c2)) else {
                    return Err(BuildError::Kekulize);
                };
                combo_all.extend(combo);
                pairs_all.extend(p);
            }
            for &a in &combo_all {
                self.atoms[a].sat = true;
                self.implied_h.push(a);
                self.note_implied(a);
            }
            self.apply_matching(&pairs_all);
            return Ok(());
        }
        Err(BuildError::Kekulize)
    }

    /// 二重結合の置き方が決まる環: `(5Z,7Z)-benzo[8]annulene` の E/Z は 5=6, 7=8 のもの。8 員環などの隣の
    /// ベンゼン環は、二重結合を環の中に 3 本持つ。どちらもなければ None
    fn preferred_matching(&self, want: &[usize]) -> Option<Vec<(usize, usize)>> {
        let mut fixed: Vec<(usize, usize)> = Vec::new();
        let free = |fixed: &[(usize, usize)], a: usize| want.contains(&a) && !fixed.iter().any(|p| p.0 == a || p.1 == a);
        let mancude = |a: usize, b: usize| self.bond_index(a, b).is_some_and(|k| self.bonds[k].mancude);
        let rest = |fixed: &[(usize, usize)]| self.perfect_matching(&want.iter().copied().filter(|&a| free(fixed, a)).collect::<Vec<_>>());
        // E/Z の位置番号ごとの相手 (番号の大きい隣)。全部を満たす置き方がなければ、前から順に満たせるものだけ
        let ends: Vec<(usize, Vec<usize>)> = self
            .stereo
            .iter()
            .filter_map(|d| if let StereoDescriptor::DoubleBond { a, b: PENDING_KEKULE, .. } = d { Some(*a) } else { None })
            .map(|a| {
                let key = |x: usize| super::label_key(&self.atoms[x].label);
                let mut l: Vec<usize> = self.neighbors(a).into_iter().filter(|&b| self.atoms[b].scope == self.atoms[a].scope && mancude(a, b) && free(&[], b) && key(b) > key(a)).collect();
                l.sort_by_key(|&b| key(b));
                (a, l)
            })
            .collect();
        fn place(ends: &[(usize, Vec<usize>)], fixed: &mut Vec<(usize, usize)>, ok: &dyn Fn(&[(usize, usize)]) -> bool, budget: &mut usize) -> bool {
            let Some(((a, l), more)) = ends.split_first() else { return true };
            for &b in l {
                if *budget == 0 || fixed.iter().any(|p| [p.0, p.1].iter().any(|x| x == a || *x == b)) {
                    continue;
                }
                *budget -= 1;
                fixed.push((*a, b));
                if ok(fixed) && place(more, fixed, ok, budget) {
                    return true;
                }
                fixed.pop();
            }
            false
        }
        let ok = |f: &[(usize, usize)]| rest(f).is_some();
        if !place(&ends, &mut fixed, &ok, &mut 200) {
            fixed.clear();
            for e in &ends {
                if free(&fixed, e.0) {
                    place(std::slice::from_ref(e), &mut fixed, &ok, &mut 20);
                }
            }
        }
        let rings = super::fusion::rings_of(self);
        let all = |r: &Vec<usize>| r.iter().all(|a| want.contains(a));
        if rings.iter().any(|r| r.len() % 4 == 0 && r.iter().filter(|a| want.contains(a)).count() > 2) {
            for r in rings.iter().filter(|r| r.len() == 6 && all(r)) {
                // (環の原子を結合の順に)
                let mut path = vec![r[0]];
                while let Some(&n) = r.iter().find(|&&x| !path.contains(&x) && mancude(x, path[path.len() - 1])) {
                    path.push(n);
                }
                if path.len() != 6 || !mancude(path[0], path[5]) {
                    continue;
                }
                for s in 0..2 {
                    let mut f = fixed.clone();
                    let ok = (0..3).all(|k| {
                        let (a, b) = (path[2 * k + s], path[(2 * k + s + 1) % 6]);
                        let have = f.iter().any(|&p| p == (a, b) || p == (b, a));
                        if !have && free(&f, a) && free(&f, b) {
                            f.push((a, b));
                            return true;
                        }
                        have
                    });
                    if ok && rest(&f).is_some() {
                        fixed = f;
                        break;
                    }
                }
            }
        }
        if fixed.is_empty() {
            return None;
        }
        let mut p = rest(&fixed)?;
        p.extend(fixed);
        Some(p)
    }

    /// mancude 結合で繋がった `want` の原子の組 (原子の順)
    fn mancude_components(&self, want: &[usize]) -> Vec<Vec<usize>> {
        let set: std::collections::HashSet<usize> = want.iter().copied().collect();
        let mut seen: std::collections::HashSet<usize> = Default::default();
        let mut out = Vec::new();
        for &s in want {
            if !seen.insert(s) {
                continue;
            }
            let mut comp = vec![s];
            let mut i = 0;
            while i < comp.len() {
                let x = comp[i];
                i += 1;
                for b in &self.bonds {
                    let y = if b.a == x { b.b } else if b.b == x { b.a } else { continue };
                    if b.mancude && set.contains(&y) && seen.insert(y) {
                        comp.push(y);
                    }
                }
            }
            comp.sort_unstable();
            out.push(comp);
        }
        out
    }

    /// `try_drop` の探索だけ (書き換えない): 水素を補う原子と、残りの二重結合
    fn find_drop(&self, want: &[usize], cands: &[usize]) -> Option<Drop> {
        for k in 1..=3usize {
            if (want.len() - k.min(want.len())) % 2 == 1 {
                continue;
            }
            let mut found: Option<Drop> = None;
            combinations(cands, k, &mut |combo| {
                let rest: Vec<usize> = want.iter().copied().filter(|a| !combo.contains(a)).collect();
                if let Some(p) = self.perfect_matching(&rest) {
                    found = Some((combo.to_vec(), p));
                    true
                } else {
                    false
                }
            });
            if found.is_some() {
                return found;
            }
        }
        None
    }

    /// 名前にない水素を、縮合の位置かその隣の炭素に補ったことを記録する
    fn note_implied(&self, a: usize) {
        let fusion = |x: usize| self.atoms[x].label.ends_with(|c: char| c.is_ascii_lowercase());
        if self.atoms[a].elem == "C" && (fusion(a) || self.neighbors(a).iter().any(|&b| self.atoms[b].mancude && fusion(b))) {
            super::IMPLIED_CH.with(|c| c.set(true));
        }
    }

    fn try_drop(&mut self, want: &[usize], cands: &[usize]) -> bool {
        for k in 1..=3usize {
            if (want.len() - k.min(want.len())) % 2 == 1 {
                continue;
            }
            let mut found: Option<Vec<usize>> = None;
            combinations(cands, k, &mut |combo| {
                let rest: Vec<usize> = want.iter().copied().filter(|a| !combo.contains(a)).collect();
                if self.perfect_matching(&rest).is_some() {
                    found = Some(combo.to_vec());
                    true
                } else {
                    false
                }
            });
            if let Some(combo) = found {
                for &a in &combo {
                    self.atoms[a].sat = true;
                    self.implied_h.push(a);
                    self.note_implied(a);
                }
                let rest: Vec<usize> = want.iter().copied().filter(|a| !combo.contains(a)).collect();
                let p = self.perfect_matching(&rest).expect("checked");
                self.apply_matching(&p);
                return true;
            }
        }
        false
    }

    fn apply_matching(&mut self, pairs: &[(usize, usize)]) {
        for &(a, b) in pairs {
            if let Some(i) = self.bond_index(a, b) {
                self.bonds[i].order = 2;
            }
        }
        self.clear_mancude();
    }

    fn clear_mancude(&mut self) {
        for b in &mut self.bonds {
            b.mancude = false;
        }
        for a in &mut self.atoms {
            a.mancude = false;
        }
    }

    /// 断片 `sub` を取り込み、`sub` の原子番号のずれを返す。
    /// 取り込んだ原子のロカントは別の名前空間に移す。
    pub fn absorb(&mut self, sub: &Frag) -> usize {
        let off = self.atoms.len();
        let scope = self.next_scope;
        self.next_scope += sub.next_scope.max(1);
        for a in &sub.atoms {
            let mut a = a.clone();
            a.scope += scope;
            self.atoms.push(a);
        }
        for b in &sub.bonds {
            self.bonds.push(BBond { a: b.a + off, b: b.b + off, ..*b });
        }
        for s in &sub.stereo {
            self.stereo.push(shift_stereo(s, off));
        }
        self.implied_h.extend(sub.implied_h.iter().map(|x| x + off));
        for ann in &sub.annotations {
            self.annotations.push(SpanAnnotation {
                span: ann.span.clone(),
                kind: ann.kind,
                atoms: ann.atoms.iter().map(|&a| a + off).collect(),
                bonds: ann
                    .bonds
                    .iter()
                    .map(|&(a, b)| (a + off, if b >= PENDING_KEKULE { b } else { b + off }))
                    .collect(),
            });
        }
        off
    }

    /// 同じ名前空間で断片をつなげる (環集合・スピロの成分)。`other` のロカントには `prime` を付け、
    /// `join` = (self の原子, other の原子) なら 2 つを 1 原子にまとめる。戻り値は other の原子の新しい番号。
    pub fn merge_flat(&mut self, other: &Frag, prime: &str, join: Option<(usize, usize)>) -> Vec<usize> {
        let base = self.next_scope;
        self.next_scope += other.next_scope.max(1);
        let mut map = vec![usize::MAX; other.atoms.len()];
        for (j, a) in other.atoms.iter().enumerate() {
            if let Some((x, y)) = join {
                if j == y {
                    map[j] = x;
                    continue;
                }
            }
            let mut a = a.clone();
            if a.scope == 0 {
                if !a.label.is_empty() {
                    a.label.push_str(prime);
                    // 縮合環の内部の炭素の別名 (`9b'`)
                    if !prime.is_empty() && a.alias.starts_with(|c: char| c.is_ascii_digit()) && a.label.contains(|c: char| c.is_ascii_lowercase() || c == '^') {
                        a.alias = a.alias.split('|').map(|x| format!("{x}{prime}")).collect::<Vec<_>>().join("|");
                    }
                }
            } else {
                a.scope += base;
            }
            map[j] = self.atoms.len();
            self.atoms.push(a);
        }
        for b in &other.bonds {
            self.bonds.push(BBond { a: map[b.a], b: map[b.b], ..*b });
        }
        for d in &other.stereo {
            // 写し (`N,N'-carbonylbis(L-alanine)`) にも立体を持たせる
            let m = |v: usize| if v >= PENDING_KEKULE.min(SLOT_VACANT) || v >= map.len() { v } else { map[v] };
            match d {
                StereoDescriptor::Spatial { atom, nbrs, cw } => {
                    let m = |v: usize| if v >= SLOT_VACANT { v } else { map[v] };
                    self.stereo.push(StereoDescriptor::Spatial { atom: map[*atom], nbrs: nbrs.map(|n| n.map(m)), cw: *cw });
                }
                StereoDescriptor::Tetrahedral { atom, cip, mode } => self.stereo.push(StereoDescriptor::Tetrahedral { atom: map[*atom], cip: *cip, mode: *mode }),
                StereoDescriptor::DoubleBond { a, b, cip, cis_trans } => self.stereo.push(StereoDescriptor::DoubleBond { a: m(*a), b: m(*b), cip: *cip, cis_trans: cis_trans.clone() }),
                StereoDescriptor::RingRelative { a, b, cis } => self.stereo.push(StereoDescriptor::RingRelative { a: map[*a], b: map[*b], cis: *cis }),
                _ => {}
            }
        }
        self.implied_h.extend(other.implied_h.iter().map(|&x| map[x]));
        for ann in &other.annotations {
            let m = |v: usize| if v >= PENDING_KEKULE.min(SLOT_VACANT) || v >= map.len() { v } else { map[v] };
            self.annotations.push(SpanAnnotation {
                span: ann.span.clone(),
                kind: ann.kind,
                atoms: ann.atoms.iter().filter_map(|&a| map.get(a).copied()).collect(),
                bonds: ann.bonds.iter().map(|&(a, b)| (m(a), m(b))).collect(),
            });
        }
        map
    }

    /// mancude 環の原子に環外の二重結合 (=O, ylidene) が付くなら、
    /// その原子は環内の二重結合を受け持たない。
    pub fn exocyclic_double(&mut self, at: usize, order: u8) {
        if order >= 2 && self.atoms[at].mancude {
            self.atoms[at].sat = true;
        }
    }

    /// λ 標記のない S, P, ハロゲンなどが、高い原子価なら `need` 本を受けられるか
    /// (PubChem の `1,1-dioxothiolan-3-yl` は λ を書かない)。
    fn hypervalent_room(&self, at: usize, need: u8) -> bool {
        let a = &self.atoms[at];
        if a.lambda.is_some() || a.charge != 0 || !matches!(a.elem.as_str(), "S" | "Se" | "Te" | "P" | "As" | "Sb" | "I" | "Br" | "Cl") {
            return false;
        }
        // 芳香環の S に単結合の置換基 (`3-methylnaphtho[1,2-d]isothiazole` の誤った位置) は許さない
        if a.mancude && need < 2 {
            return false;
        }
        let used = self.used_valence(at) + a.radical;
        let pending = u8::from(self.wants_double(at));
        valences(&a.elem, 0).last().is_some_and(|&v| v >= used + pending + need)
    }

    /// 置換基 `sub` を原子 `at` に結合する (sub の結合点を全部使う)。
    pub fn attach_sub(&mut self, at: usize, sub: &Frag) -> Result<(), BuildError> {
        if sub.attach.is_empty() {
            return Err(BuildError::Semantic("substituent has no attachment point".into()));
        }
        let need: u8 = sub.attach.iter().map(|x| x.1).sum();
        self.exocyclic_double(at, sub.attach.iter().map(|x| x.1).max().unwrap_or(1));
        // `1,1-dihydroxy-4H-1lambda4,2,4-benzothiadiazine`: λ の環原子に置換基が付くと環の二重結合を受け持たない
        if self.free_valence(at) < need && self.atoms[at].mancude && self.atoms[at].lambda.is_some() && !self.atoms[at].sat {
            self.atoms[at].sat = true;
            if self.free_valence(at) < need {
                self.atoms[at].sat = false;
            }
        }
        // PubChem `9,9-dimethylspiro[anthracene-10,9'-fluorene]`, `5,5-dimethyl-6H-naphthalen-2-amine`:
        // mancude 環の炭素に 2 つ目の置換基が付くと、その原子は水素化されたものとして読む (hydro の省略)
        if self.free_valence(at) < need
            && self.atoms[at].mancude
            && !self.atoms[at].sat
            && self.atoms[at].elem == "C"
            && self.atoms[at].lambda.is_none()
            // (基の結合点 `1-(3-methylbutyl)-2,4-dioxonaphthalen-1-yl` の 1 も: 結合点と置換基で sp3)
            && (self.neighbors(at).iter().any(|&n| !self.atoms[n].mancude || self.atoms[n].sat || self.atoms[n].scope != self.atoms[at].scope)
                || self.attach.iter().any(|t| t.0 == at && t.1 == 1)
                    // 縮合環の原子 (隣に縮合原子) だけ: 環集合 `biphenyl-4-yl` では読まない
                    && self.neighbors(at).iter().any(|&n| self.atoms[n].mancude && self.atoms[n].scope == self.atoms[at].scope && self.neighbors(n).iter().filter(|&&m| self.atoms[m].mancude && self.atoms[m].scope == self.atoms[at].scope).count() == 3))
            // 単環のベンゼン (`1,1-diphenoxy...benzene`) では読まない
            && self.atoms.iter().filter(|a| a.mancude && a.scope == self.atoms[at].scope).count() > 6
        {
            self.atoms[at].sat = true;
            if self.free_valence(at) < need {
                self.atoms[at].sat = false;
            } else {
                self.implied_h.push(at);
            }
        }
        if self.free_valence(at) < need && !self.hypervalent_room(at, need) {
            // CAS の置換接頭語 `3-thiosemicarbazide`, `2-thiohydantoin`: その位置の =O を =S にする
            if sub.atoms.len() == 1 && sub.atoms[0].elem == "S" && sub.atoms[0].charge == 0 {
                let oxo = self.neighbors(at).into_iter().find(|&o| {
                    self.atoms[o].elem == "O" && self.atoms[o].charge == 0 && self.bond_order(at, o) == 2 && self.neighbors(o).len() == 1
                });
                if let Some(o) = oxo {
                    self.atoms[o].elem = "S".into();
                    return Ok(());
                }
            }
            return Err(BuildError::Valence(format!(
                "no free valence on {} for substituent",
                self.atoms[at].label
            )));
        }
        let off = self.absorb(sub);
        for &(sa, order) in &sub.attach {
            self.add_bond(at, sa + off, order);
            if order == 2 {
                for d in self.stereo.iter_mut() {
                    if let StereoDescriptor::DoubleBond { a, b, .. } = d {
                        if *a == sa + off && *b == PENDING {
                            *b = at;
                        }
                    }
                }
                for ann in self.annotations.iter_mut() {
                    let mut hit = false;
                    for (a, b) in &mut ann.bonds {
                        if *a == sa + off && *b == PENDING {
                            *b = at;
                            hit = true;
                        }
                    }
                    if hit {
                        ann.atoms.push(at);
                    }
                }
            }
        }
        Ok(())
    }

    /// 水素数を決めて内部表現にする。
    pub fn into_component(mut self) -> Result<Component, BuildError> {
        // `ylo`: 付いた原子の不対電子にする
        while let Some(i) = self.atoms.iter().position(|a| a.isotope == Some(YLO)) {
            let ns = self.neighbors(i);
            for &n in &ns {
                self.atoms[n].radical += 1;
            }
            if let Some(&n) = ns.first() {
                self.redirect_annotations(i, n);
            }
            self.remove_atom(i);
        }
        // `hydrido`: 付いた金属の水素の数にする
        let mut hydrides: Vec<(usize, u8)> = Vec::new();
        while let Some(i) = self.atoms.iter().position(|a| a.isotope == Some(HYDRIDO)) {
            let ns = self.neighbors(i);
            let &[n] = ns.as_slice() else { return Err(BuildError::Semantic("hydrido needs one metal atom".into())) };
            if matches!(self.atoms[n].elem.as_str(), "H" | "C" | "N" | "O" | "F" | "P" | "S" | "Cl" | "Br" | "I" | "Se" | "Si") {
                return Err(BuildError::Semantic(format!("hydrido on {}", self.atoms[n].elem)));
            }
            self.redirect_annotations(i, n);
            self.remove_atom(i);
            let n = if n > i { n - 1 } else { n };
            for h in hydrides.iter_mut().filter(|h| h.0 > i) {
                h.0 -= 1;
            }
            match hydrides.iter_mut().find(|h| h.0 == n) {
                Some(h) => h.1 += 1,
                None => hydrides.push((n, 1)),
            }
        }
        for (n, k) in hydrides {
            self.atoms[n].lambda = Some(self.used_valence(n) + k);
        }
        self.kekulize()?;
        let mut atoms = Vec::with_capacity(self.atoms.len());
        for i in 0..self.atoms.len() {
            let a = &self.atoms[i];
            let used = self.used_valence(i) + a.radical;
            let h = match a.lambda {
                Some(l) => {
                    if used > l {
                        return Err(BuildError::Valence(format!("{} exceeds lambda {}", a.elem, l)));
                    }
                    l - used
                }
                None => {
                    let vals = valences(&a.elem, a.charge);
                    // 金属 (`cyclohexylmercury`) には水素を補わない (`indiganuide` は [InH4-])
                    if vals.is_empty() || a.bare || a.lambda.is_none() && a.charge >= 0 && matches!(a.elem.as_str(), "Hg" | "Zn" | "Cd" | "Tl" | "In") && !(matches!(a.elem.as_str(), "Tl" | "In") && self.on_cycle(i)) {
                        0
                    } else {
                        match vals.iter().find(|&&v| v >= used) {
                            Some(&v) => v - used,
                            None => {
                                return Err(BuildError::Valence(format!(
                                    "valence {used} too high for {}{}",
                                    a.elem,
                                    if a.label.is_empty() { String::new() } else { format!(" ({})", a.label) }
                                )))
                            }
                        }
                    }
                }
            };
            atoms.push(Atom {
                element: a.elem.clone(),
                isotope: a.isotope,
                charge: a.charge,
                hydrogens: h,
                radical: a.radical,
                lambda: a.lambda,
            });
        }
        let bonds = self
            .bonds
            .iter()
            .map(|b| Bond { a: b.a, b: b.b, order: BondOrder::from_u8(b.order) })
            .collect();
        let locants = self
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| !a.label.is_empty())
            .map(|(i, a)| LocantLabel { atom: i, parent: a.scope, label: a.label.clone() })
            .collect();
        // 相手の決まらなかった ylidene の E/Z。Kekulé 化で決まる環の二重結合は相手を探す
        let bonds_now = &self.bonds;
        let stereo = self
            .stereo
            .into_iter()
            .map(|d| match d {
                StereoDescriptor::DoubleBond { a, b: PENDING_KEKULE, cip, cis_trans } => {
                    let partners: Vec<usize> = bonds_now.iter().filter(|x| x.order == 2 && (x.a == a || x.b == a)).map(|x| if x.a == a { x.b } else { x.a }).collect();
                    match partners.as_slice() {
                        [p] => StereoDescriptor::DoubleBond { a, b: *p, cip, cis_trans },
                        _ => StereoDescriptor::Unresolved { text: cip.to_string(), reason: "no stereogenic double bond".into() },
                    }
                }
                StereoDescriptor::DoubleBond { b: PENDING, cip, .. } => {
                    StereoDescriptor::Unresolved { text: cip.to_string(), reason: "no stereogenic double bond".into() }
                }
                StereoDescriptor::Spatial { atom, nbrs, cw } => {
                    // 水素が 2 つになった (deoxy) か、二重結合になった (didehydro) 原子は立体中心でない
                    let nbrs = nbrs.map(|n| n.filter(|&v| v < SLOT_VACANT));
                    let hs = nbrs.iter().filter(|n| n.is_none()).count();
                    let double = bonds_now.iter().any(|x| x.order >= 2 && (x.a == atom || x.b == atom));
                    if hs > 1 || double {
                        StereoDescriptor::Unresolved { text: "spatial".into(), reason: "not a stereocentre after modification".into() }
                    } else {
                        StereoDescriptor::Spatial { atom, nbrs, cw }
                    }
                }
                d => d,
            })
            .filter(|d| !matches!(d, StereoDescriptor::Unresolved { text, .. } if text == "spatial"))
            .collect();
        let n_atoms = atoms.len();
        let mut annotations = Vec::with_capacity(self.annotations.len());
        for mut ann in self.annotations {
            let mut resolved_bonds = Vec::with_capacity(ann.bonds.len());
            for (a, b) in ann.bonds {
                if b == PENDING_KEKULE {
                    let partners: Vec<usize> = bonds_now
                        .iter()
                        .filter(|x| x.order == 2 && (x.a == a || x.b == a))
                        .map(|x| if x.a == a { x.b } else { x.a })
                        .collect();
                    if let [p] = partners.as_slice() {
                        ann.atoms.push(*p);
                        resolved_bonds.push((a.min(*p), a.max(*p)));
                    }
                } else if b != PENDING && a < n_atoms && b < n_atoms && a != b {
                    resolved_bonds.push((a.min(b), a.max(b)));
                }
            }
            ann.atoms.retain(|&a| a < n_atoms);
            ann.atoms.sort_unstable();
            ann.atoms.dedup();
            resolved_bonds.sort_unstable();
            resolved_bonds.dedup();
            ann.bonds = resolved_bonds;
            if ann.span.start < ann.span.end && (!ann.atoms.is_empty() || !ann.bonds.is_empty()) {
                annotations.push(ann);
            }
        }
        Ok(Component { atoms, bonds, stereo, locants, annotations, count: 1 })
    }
}

pub fn shift_stereo(s: &StereoDescriptor, off: usize) -> StereoDescriptor {
    match s {
        StereoDescriptor::Tetrahedral { atom, cip, mode } => {
            StereoDescriptor::Tetrahedral { atom: atom + off, cip: *cip, mode: *mode }
        }
        StereoDescriptor::DoubleBond { a, b, cip, cis_trans } => StereoDescriptor::DoubleBond {
            a: a + off,
            b: if *b >= PENDING_KEKULE { *b } else { b + off },
            cip: *cip,
            cis_trans: cis_trans.clone(),
        },
        StereoDescriptor::RingRelative { a, b, cis } => StereoDescriptor::RingRelative { a: a + off, b: b + off, cis: *cis },
        StereoDescriptor::Spatial { atom, nbrs, cw } => StereoDescriptor::Spatial {
            atom: atom + off,
            nbrs: nbrs.map(|n| n.map(|v| if v >= SLOT_VACANT { v } else { v + off })),
            cw: *cw,
        },
        other => other.clone(),
    }
}

/// k 個の組み合わせを辞書順に列挙し、f が true を返したら止める。
fn combinations(items: &[usize], k: usize, f: &mut dyn FnMut(&[usize]) -> bool) {
    fn rec(items: &[usize], k: usize, start: usize, cur: &mut Vec<usize>, f: &mut dyn FnMut(&[usize]) -> bool) -> bool {
        if cur.len() == k {
            return f(cur);
        }
        for i in start..items.len() {
            cur.push(items[i]);
            if rec(items, k, i + 1, cur, f) {
                return true;
            }
            cur.pop();
        }
        false
    }
    rec(items, k, 0, &mut Vec::new(), f);
}
