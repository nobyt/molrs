//! CXSMILES パーサ。

use super::*;
use crate::smiles::{parse_smiles, BondKind};
use std::borrow::Cow;

/// CXSMILES をパースする。拡張部のない SMILES もそのまま受け付ける。
///
/// 仕様書にない書式・項目と、範囲外の原子/結合番号は [`ChemError::InvalidSmiles`]。
/// `Sg:` 末尾の `:` の省略は仕様書の例自体にあるので許す。
const MAX_RG_DEPTH: usize = 16;

pub fn parse_cxsmiles(input: &str) -> Result<CxSmiles, ChemError> {
    parse_with_depth(input, false, 0)
}

/// [`parse_cxsmiles`] に加えて、実データにある次の崩れを許す。
///
/// - 空の項目 (`|$..$,,|`) と、原子欄ごと省いた `Sg:n:n:ht` / `SgD:名前:..` (RDKit が書く)
/// - エスケープされていない非 ASCII 文字と、下付きの中の `,` (`Sg:n:0:1,2:ht`)
/// - 原子数に合わないラベル・座標の数 (余りは空のときだけ)
/// - 空の下付きを欄ごと省いた `Sg:n:3,4:ht:9::` (RDKit が書く。`ht` は上付きとみなす)
/// - 閉じの `|` がない、項目間の `,` がない (`c:47t:18`)
/// - 仕様書にない項目 (`名前:値`。[`CxExtension::unknown`] に入る)
pub fn parse_cxsmiles_lenient(input: &str) -> Result<CxSmiles, ChemError> {
    parse_with_depth(input, true, 0)
}

fn parse_with_depth(input: &str, lenient: bool, depth: usize) -> Result<CxSmiles, ChemError> {
    if depth > MAX_RG_DEPTH {
        return Err(ChemError::InvalidSmiles(
            "CXSMILES: RG nesting depth exceeded".into(),
        ));
    }
    let (smiles, rest) = split_skeleton(input, lenient)?;
    let smiles = smiles.as_ref();
    let (mol, reaction) = parse_skeleton(smiles)?;
    let bonds: Vec<Bond> = mol
        .bonds
        .iter()
        .map(|b| (b.a, b.b, b.kind == BondKind::Double))
        .collect();
    let (ext, name) = parse_extension(smiles, rest, mol.atoms.len(), &bonds, lenient, depth)?;
    Ok(CxSmiles {
        smiles: smiles.to_string(),
        mol,
        reaction,
        ext,
        name,
    })
}

/// (両端の原子, 二重結合か)
pub(super) type Bond = (usize, usize, bool);

/// 反応の `>` で分ける。配位結合 `->` の `>` では分けない。
pub(super) fn split_roles(smiles: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut from = 0;
    for (i, _) in smiles.match_indices('>') {
        if !smiles[..i].ends_with('-') {
            parts.push(&smiles[from..i]);
            from = i + 1;
        }
    }
    parts.push(&smiles[from..]);
    parts
}

/// 最初の空白で、骨格とその後ろに分ける。
///
/// RDKit は `A >> B` のように `>` と `.` の前後の空白を許すが、仕様では最初の空白までが
/// 骨格なので、そのまま読むと反応物だけの式になってしまう。lenient では空白を除いて
/// 読み、そうでなければエラーにする。
pub(super) fn split_skeleton(input: &str, lenient: bool) -> Res<(Cow<'_, str>, &str)> {
    let input = input.trim();
    let Some(i) = input.find(char::is_whitespace) else {
        return Ok((input.into(), ""));
    };
    let first = &input[..i];
    if split_roles(first).len() < 3 {
        let end = spaced_skeleton_end(input);
        let joined: String = input[..end].split_whitespace().collect();
        if split_roles(&joined).len() == 3 {
            if !lenient {
                return Err(ChemError::InvalidSmiles(format!(
                    "CXSMILES: whitespace inside the reaction {:?}",
                    &input[..end]
                )));
            }
            return Ok((joined.into(), input[end..].trim_start()));
        }
    }
    Ok((first.into(), input[i..].trim_start()))
}

/// `>` か `.` に接する空白をまたいで続く部分の終わり。
fn spaced_skeleton_end(input: &str) -> usize {
    let joins = |c: Option<char>| matches!(c, Some('>' | '.'));
    let mut end = 0;
    loop {
        let token = &input[end..];
        let start = end + token.len() - token.trim_start().len();
        let word = &input[start..];
        if end > 0 && !joins(input[..end].chars().last()) && !joins(word.chars().next()) {
            return end;
        }
        if word.is_empty() || word.starts_with('|') {
            return end;
        }
        end = start + word.find(char::is_whitespace).unwrap_or(word.len());
    }
}

/// 骨格の後ろ (`|...| 名前`) を読む。
pub(super) fn parse_extension(
    skeleton: &str,
    rest: &str,
    n_atoms: usize,
    bonds: &[Bond],
    lenient: bool,
    depth: usize,
) -> Res<(CxExtension, Option<String>)> {
    let (ext, name, _) = extension(skeleton, rest, n_atoms, bonds, lenient, false, depth)?;
    Ok((ext, name))
}

/// CXSMARTS の [`parse_extension`]。`RG:` のメンバーは CXSMARTS として読み、
/// `ext.r_groups` ではなく 3 つ目の返り値に入れる。
pub(super) fn parse_query_extension(
    skeleton: &str,
    rest: &str,
    n_atoms: usize,
    bonds: &[Bond],
    lenient: bool,
    depth: usize,
) -> Res<(CxExtension, Option<String>, Vec<QueryRGroup>)> {
    extension(skeleton, rest, n_atoms, bonds, lenient, true, depth)
}

fn extension(
    skeleton: &str,
    rest: &str,
    n_atoms: usize,
    bonds: &[Bond],
    lenient: bool,
    query: bool,
    depth: usize,
) -> Res<(CxExtension, Option<String>, Vec<QueryRGroup>)> {
    let (ext, name, groups) = if rest.starts_with('|') {
        let mut p = Parser {
            src: rest,
            pos: 1,
            lenient,
            n_atoms,
            bonds,
            n_fragments: split_roles(skeleton)
                .iter()
                .flat_map(|role| role.split('.'))
                .filter(|s| !s.is_empty())
                .count(),
            ext: CxExtension::default(),
            query,
            depth,
            query_groups: Vec::new(),
        };
        p.run()?;
        (p.ext, rest[p.pos..].trim(), p.query_groups)
    } else {
        (CxExtension::default(), rest, Vec::new())
    };
    let name = (!name.is_empty()).then(|| name.to_string());
    Ok((ext, name, groups))
}

/// SMILES または反応 SMILES (`反応物>試薬>生成物`)。
pub(super) fn parse_skeleton(smiles: &str) -> Res<(ParsedMolecule, Option<Reaction>)> {
    let parts = split_roles(smiles);
    if parts.len() == 1 {
        return Ok((parse_smiles(smiles)?, None));
    }
    let &[r, a, p] = &parts[..] else {
        return Err(ChemError::InvalidSmiles(format!(
            "CXSMILES: a reaction needs exactly two '>' in {smiles:?}"
        )));
    };
    let mut mol = ParsedMolecule {
        atoms: Vec::new(),
        bonds: Vec::new(),
        neighbor_order: Vec::new(),
    };
    let mut add = |part: &str| -> Res<Range<usize>> {
        let (first, bonds) = (mol.atoms.len(), mol.bonds.len());
        if !part.is_empty() {
            let mut m = parse_smiles(part)?;
            for b in &mut m.bonds {
                b.a += first;
                b.b += first;
            }
            m.neighbor_order
                .iter_mut()
                .flatten()
                .for_each(|b| *b += bonds);
            mol.atoms.append(&mut m.atoms);
            mol.bonds.append(&mut m.bonds);
            mol.neighbor_order.append(&mut m.neighbor_order);
        }
        Ok(first..mol.atoms.len())
    };
    let reaction = Reaction {
        reactants: add(r)?,
        agents: add(a)?,
        products: add(p)?,
    };
    Ok((mol, Some(reaction)))
}

struct Parser<'a> {
    src: &'a str,
    pos: usize,
    lenient: bool,
    n_atoms: usize,
    bonds: &'a [Bond],
    n_fragments: usize,
    /// CXSMARTS の拡張部か
    query: bool,
    depth: usize,
    query_groups: Vec<QueryRGroup>,
    ext: CxExtension,
}

type Res<T> = Result<T, ChemError>;

impl<'a> Parser<'a> {
    fn err(&self, msg: impl std::fmt::Display) -> ChemError {
        ChemError::InvalidSmiles(format!(
            "CXSMILES: {msg} at position {} in {:?}",
            self.pos, self.src
        ))
    }

    fn rest(&self) -> &'a str {
        &self.src[self.pos..]
    }

    fn peek(&self) -> Option<u8> {
        self.src.as_bytes().get(self.pos).copied()
    }

    fn eat(&mut self, s: &str) -> bool {
        let hit = self.rest().starts_with(s);
        if hit {
            self.pos += s.len();
        }
        hit
    }

    fn expect(&mut self, s: &str) -> Res<()> {
        if self.eat(s) {
            Ok(())
        } else {
            Err(self.err(format_args!("expected {s:?}")))
        }
    }

    /// 項目の終わり (`,` / `|` / 入力末尾) か。
    fn at_end(&self) -> bool {
        matches!(self.peek(), None | Some(b',' | b'|'))
    }

    fn run(&mut self) -> Res<()> {
        let strict = !self.lenient;
        if strict && self.rest().starts_with('|') {
            return Err(self.err("empty extension"));
        }
        loop {
            match self.peek() {
                Some(b'|') => {
                    self.pos += 1;
                    break;
                }
                None if self.lenient => break,
                None => return Err(self.err("missing closing '|'")),
                Some(b',') if self.lenient => self.pos += 1,
                Some(_) => {
                    self.feature()?;
                    if strict && self.peek() != Some(b'|') {
                        self.expect(",")?;
                        if self.peek() == Some(b'|') {
                            return Err(self.err("empty feature"));
                        }
                    }
                }
            }
        }
        let n = self.ext.sgroups.len();
        let bad = |&i: &usize| i >= n;
        if self
            .ext
            .sgroup_hierarchy
            .iter()
            .any(|(p, c)| bad(p) || c.iter().any(bad))
        {
            return Err(self.err("SgH index out of range"));
        }
        Ok(())
    }

    fn feature(&mut self) -> Res<()> {
        if self.eat("(") {
            return self.coords();
        }
        if self.eat("$_AV:") {
            self.ext.atom_values = self.labels()?;
        } else if self.eat("$") {
            self.ext.atom_labels = self.labels()?;
        } else if self.eat("atomProp:") || self.eat("atomprop:") {
            self.atom_props()?;
        } else if self.eat("SgD:") {
            self.data_sgroup()?;
        } else if self.eat("SgH:") {
            self.each(|p| {
                let parent = p.number()?;
                p.expect(":")?;
                let children = p.dotted()?;
                p.ext.sgroup_hierarchy.push((parent, children));
                Ok(())
            })?;
        } else if self.eat("Sg:") {
            self.polymer_sgroup()?;
        } else if self.eat("RG:") {
            self.r_groups()?;
        } else if self.eat("LOG={") {
            self.r_logic()?;
        } else if self.eat("LN:") {
            self.each(Self::link_node)?;
        } else if self.eat("LO:") {
            self.each(|p| {
                let center = p.atom()?;
                p.expect(":")?;
                let ligands = p.dotted_atoms()?;
                p.ext.ligand_orders.push((center, ligands));
                Ok(())
            })?;
        } else if self.eat("LP:") {
            let v = self.atom_list()?;
            self.ext.bonded_lone_pairs.extend(v);
        } else if self.eat("lp:") {
            self.each(|p| {
                let a = p.atom()?;
                p.expect(":")?;
                let n = p.number_u32()?;
                p.ext.lone_pairs.push((a, n));
                Ok(())
            })?;
        } else if self.eat("m:") {
            self.each(|p| {
                let atom = p.atom()?;
                p.expect(":")?;
                let endpoints = p.dotted_atoms()?;
                p.ext.multicenters.push(Multicenter { atom, endpoints });
                Ok(())
            })?;
        } else if self.eat("f:") {
            self.each(|p| {
                let g = p.dotted()?;
                if let Some(i) = g.iter().find(|&&i| i >= p.n_fragments) {
                    return Err(p.err(format_args!("fragment index {i} out of range")));
                }
                p.ext.fragment_groups.push(g);
                Ok(())
            })?;
        } else if self.eat("C:") {
            self.each(|p| {
                let ab = p.atom_bond()?;
                p.ext.coordinate_bonds.push(ab);
                Ok(())
            })?;
        } else if self.eat("H:") {
            self.each(|p| {
                let ab = p.atom_bond()?;
                p.ext.hydrogen_bonds.push(ab);
                Ok(())
            })?;
        } else if self.eat("ctu:") {
            self.ring_double_bonds(RingBondStereo::Unspecified)?;
        } else if self.eat("c:") {
            self.ring_double_bonds(RingBondStereo::Cis)?;
        } else if self.eat("t:") {
            self.ring_double_bonds(RingBondStereo::Trans)?;
        } else if self.eat("wU:") {
            self.drawn_bonds(DrawnBondKind::Up)?;
        } else if self.eat("wD:") {
            self.drawn_bonds(DrawnBondKind::Down)?;
        } else if self.eat("w:") {
            self.drawn_bonds(DrawnBondKind::Wavy)?;
        } else if self.eat("a:") {
            self.stereo_group(StereoGroupKind::Absolute)?;
        } else if self.eat("r:") {
            let v = self.collect(Self::fragment)?;
            self.ext.relative_stereo = Some(RelativeStereo::Fragments(v));
        } else if matches!(self.rest().as_bytes(), [b'r'] | [b'r', b',' | b'|', ..]) {
            self.pos += 1;
            self.ext.relative_stereo = Some(RelativeStereo::Molecule);
        } else if let Some(kind) = self.numbered_prefix("o") {
            self.stereo_group(StereoGroupKind::Or(kind))?;
        } else if let Some(kind) = self.numbered_prefix("&") {
            self.stereo_group(StereoGroupKind::And(kind))?;
        } else if let Some(kind) = self.numbered_prefix("^") {
            if !(1..=7).contains(&kind) {
                return Err(self.err("radical kind must be 1-7"));
            }
            let atoms = self.atom_list()?;
            self.ext.radicals.push(Radical {
                kind: kind as u8,
                atoms,
            });
        } else if self.eat("@:") {
            self.local_parity(false)?;
        } else if self.eat("@@:") {
            self.local_parity(true)?;
        } else if self.eat("THB:") {
            self.bicyclo_stereo(BicycloSide::HigherBridge)?;
        } else if self.eat("TLB:") {
            self.bicyclo_stereo(BicycloSide::LowerBridge)?;
        } else if self.eat("TEB:") {
            self.bicyclo_stereo(BicycloSide::EitherBridge)?;
        } else if self.eat("rb:") {
            self.each(|p| {
                let v = p.query_count()?;
                p.ext.ring_bond_counts.push(v);
                Ok(())
            })?;
        } else if self.eat("s:") {
            self.each(|p| {
                let v = p.query_count()?;
                p.ext.substitution_counts.push(v);
                Ok(())
            })?;
        } else if self.eat("u:") {
            let v = self.atom_list()?;
            self.ext.unsaturated_atoms.extend(v);
        } else if let Some(kind) = self.numbered_prefix("AP_") {
            if !(1..=3).contains(&kind) {
                return Err(self.err("attachment point type must be 1-3"));
            }
            let atoms = self.atom_list()?;
            self.ext.legacy_attachment_points.push((kind as u8, atoms));
        } else if self.lenient {
            self.unknown()?;
        } else {
            return Err(self.err("unknown feature"));
        }
        Ok(())
    }

    /// `o12:` のような「接頭辞 + 番号 + `:`」。合わなければ何も消費しない。
    fn numbered_prefix(&mut self, prefix: &str) -> Option<u32> {
        let r = self.rest().strip_prefix(prefix)?;
        let (num, _) = r.split_once(':')?;
        if !num.bytes().all(|c| c.is_ascii_digit()) {
            return None;
        }
        let n = num.parse().ok()?;
        self.pos += prefix.len() + num.len() + 1;
        Some(n)
    }

    // ---- 数値と列 ----

    fn at_digit(&self) -> bool {
        self.peek().is_some_and(|c| c.is_ascii_digit())
    }

    fn number(&mut self) -> Res<usize> {
        let r = self.rest();
        let len = r.bytes().take_while(u8::is_ascii_digit).count();
        let n = r[..len]
            .parse()
            .map_err(|_| self.err("expected a number"))?;
        self.pos += len;
        Ok(n)
    }

    fn number_u32(&mut self) -> Res<u32> {
        let n = self.number()?;
        u32::try_from(n).map_err(|_| self.err("number too large"))
    }

    fn atom(&mut self) -> Res<usize> {
        let i = self.number()?;
        if i >= self.n_atoms {
            return Err(self.err(format_args!("atom index {i} out of range")));
        }
        Ok(i)
    }

    fn bond(&mut self) -> Res<usize> {
        let i = self.number()?;
        if i >= self.bonds.len() {
            return Err(self.err(format_args!("bond index {i} out of range")));
        }
        Ok(i)
    }

    fn fragment(&mut self) -> Res<usize> {
        let i = self.number()?;
        if i >= self.n_fragments {
            return Err(self.err(format_args!("fragment index {i} out of range")));
        }
        Ok(i)
    }

    fn atom_bond(&mut self) -> Res<AtomBond> {
        let atom = self.atom()?;
        self.expect(".")?;
        let bond = self.bond()?;
        let (a, b, _) = self.bonds[bond];
        if a != atom && b != atom {
            return Err(self.err(format_args!("bond {bond} is not on atom {atom}")));
        }
        Ok(AtomBond { atom, bond })
    }

    fn query_count(&mut self) -> Res<(usize, QueryCount)> {
        let atom = self.atom()?;
        self.expect(":")?;
        let count = if self.eat("*") {
            QueryCount::AsDrawn
        } else {
            QueryCount::Exactly(self.number_u32()?)
        };
        Ok((atom, count))
    }

    fn local_parity(&mut self, even: bool) -> Res<()> {
        let atoms = self.atom_list()?;
        self.ext.local_parities.push(LocalParity { even, atoms });
        Ok(())
    }

    fn bicyclo_stereo(&mut self, side: BicycloSide) -> Res<()> {
        self.each(|p| {
            let ligand = p.atom()?;
            p.expect(":")?;
            let atom = p.atom()?;
            p.expect(":")?;
            let first = p.dotted_atoms()?;
            p.expect(":")?;
            let second = p.dotted_atoms()?;
            p.ext.bicyclo_stereo.push(BicycloStereo {
                side,
                ligand,
                atom,
                bridges: [first, second],
            });
            Ok(())
        })
    }

    /// `,` 区切りで `item` を繰り返す。`,` の次が数字でなければそこで終わり、
    /// その `,` は項目の区切りとして残す。
    fn each(&mut self, mut item: impl FnMut(&mut Self) -> Res<()>) -> Res<()> {
        if !self.at_digit() {
            return if self.lenient && self.at_end() {
                Ok(())
            } else {
                Err(self.err("expected a number"))
            };
        }
        loop {
            item(self)?;
            let next = self.src.as_bytes().get(self.pos + 1);
            if self.peek() == Some(b',') && next.is_some_and(u8::is_ascii_digit) {
                self.pos += 1;
            } else {
                return Ok(());
            }
        }
    }

    fn collect(&mut self, mut item: impl FnMut(&mut Self) -> Res<usize>) -> Res<Vec<usize>> {
        let mut v = Vec::new();
        self.each(|p| {
            v.push(item(p)?);
            Ok(())
        })?;
        Ok(v)
    }

    fn atom_list(&mut self) -> Res<Vec<usize>> {
        self.collect(Self::atom)
    }

    fn dotted(&mut self) -> Res<Vec<usize>> {
        let mut v = vec![self.number()?];
        while self.eat(".") {
            v.push(self.number()?);
        }
        Ok(v)
    }

    fn dotted_atoms(&mut self) -> Res<Vec<usize>> {
        let v = self.dotted()?;
        match v.iter().find(|&&i| i >= self.n_atoms) {
            Some(i) => Err(self.err(format_args!("atom index {i} out of range"))),
            None => Ok(v),
        }
    }

    // ---- 各項目 ----

    fn coords(&mut self) -> Res<()> {
        let body = self.take_until(b')')?;
        let mut out = Vec::with_capacity(self.n_atoms);
        for triple in body.split(';') {
            if self.lenient && triple.is_empty() && out.len() >= self.n_atoms {
                continue; // 末尾の ';'
            }
            let mut xyz = [0.0; 3];
            for (k, t) in triple.split(',').enumerate() {
                let v = self.coordinate(t)?;
                match xyz.get_mut(k) {
                    Some(slot) => *slot = v,
                    None if t.is_empty() => {}
                    None => return Err(self.err("more than 3 coordinates for an atom")),
                }
            }
            out.push(xyz);
        }
        if out.len() > self.n_atoms || (!self.lenient && out.len() < self.n_atoms) {
            return Err(self.err("the number of coordinates differs from the number of atoms"));
        }
        out.resize(self.n_atoms, [0.0; 3]);
        self.ext.coords = out;
        Ok(())
    }

    /// 座標の 1 成分。0 は省略される。
    fn coordinate(&self, t: &str) -> Res<f64> {
        if t.is_empty() {
            return Ok(0.0);
        }
        t.parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
            .ok_or_else(|| self.err(format_args!("bad coordinate {t:?}")))
    }

    /// `end` までを取り出し、`end` も消費する。
    fn take_until(&mut self, end: u8) -> Res<&'a str> {
        let r = self.rest();
        let i = r
            .bytes()
            .position(|c| c == end)
            .ok_or_else(|| self.err(format_args!("missing {:?}", end as char)))?;
        self.pos += i + 1;
        Ok(&r[..i])
    }

    /// 開きの `$` の直後から閉じの `$` まで。`;` 区切りで原子順。
    fn labels(&mut self) -> Res<Vec<String>> {
        let body = self.take_until(b'$')?;
        self.check_ascii(body)?;
        let mut out: Vec<String> = split_escaped(body, b';').map(unescape).collect();
        if !self.lenient && out.len() != self.n_atoms {
            return Err(self.err("the number of labels differs from the number of atoms"));
        }
        if out.iter().skip(self.n_atoms).any(|s| !s.is_empty()) {
            return Err(self.err("more atom labels than atoms"));
        }
        out.resize(self.n_atoms, String::new());
        Ok(out)
    }

    fn check_ascii(&self, s: &str) -> Res<()> {
        if self.lenient || s.is_ascii() {
            Ok(())
        } else {
            Err(self.err("unescaped non-ASCII character"))
        }
    }

    /// 項目中の 1 欄。区切り (`:` `,` `|`) は消費しない。
    fn field(&mut self) -> Res<String> {
        let r = self.rest();
        let end = r
            .bytes()
            .position(|c| matches!(c, b':' | b',' | b'|'))
            .unwrap_or(r.len());
        self.check_ascii(&r[..end])?;
        self.pos += end;
        Ok(unescape(&r[..end]))
    }

    /// 次の欄 (消費しない)。エスケープされていない `,` を含む下付き
    /// (`Sg:n:3,5:m,:ht`, `Sg:n:0:1,2:ht`) が実データにあるので、`,` の後ろが
    /// 次の項目の始まりに見えないときは `:` までを 1 欄とみなす。
    fn loose_field(&self) -> &'a str {
        let r = self.rest();
        let end = r.find([':', '|']).unwrap_or(r.len());
        let text = &r[..end];
        let Some((_, last)) = text.rsplit_once(',') else {
            return text;
        };
        let after = r[end..].strip_prefix(':');
        if after.is_some_and(|after| !starts_feature(last, after)) {
            return text;
        }
        text.split(',').next().unwrap_or(text)
    }

    fn subscript(&mut self) -> Res<String> {
        if !self.lenient {
            return self.field();
        }
        let f = self.loose_field();
        self.pos += f.len();
        Ok(unescape(f))
    }

    fn atom_props(&mut self) -> Res<()> {
        loop {
            let atom = self.atom()?;
            self.expect(".")?;
            let f = self.rest();
            let end = f
                .bytes()
                .position(|c| matches!(c, b':' | b',' | b'|'))
                .unwrap_or(f.len());
            let (k, v) = f[..end]
                .split_once('.')
                .ok_or_else(|| self.err("atomProp needs atom.key.value"))?;
            self.check_ascii(&f[..end])?;
            self.pos += end;
            self.ext.atom_props.push(AtomProp {
                atom,
                key: unescape(k),
                value: unescape(v),
            });
            if !self.eat(":") {
                return Ok(());
            }
        }
    }

    /// `Sg:` の交差結合欄。仕様書の例 (`6,0,:4,2,|`) のように末尾に `,` が付くことがある。
    fn crossing_bonds(&mut self) -> Res<Vec<usize>> {
        if self.at_end() || self.peek() == Some(b':') {
            return Ok(Vec::new());
        }
        let v = self.collect(Self::bond)?;
        if [",:", ",|", ",,"]
            .iter()
            .any(|s| self.rest().starts_with(s))
        {
            self.pos += 1;
        }
        Ok(v)
    }

    fn polymer_sgroup(&mut self) -> Res<()> {
        let keyword = self.field()?;
        let mut g = PolymerSgroup {
            kind: PolymerKind::from_keyword(&keyword)
                .ok_or_else(|| self.err(format_args!("unknown Sgroup type {keyword:?}")))?,
            ..Default::default()
        };
        self.expect(":")?;
        // 原子なしのとき RDKit は原子欄ごと省いて `Sg:n:下付き:...` と書く
        let first = self.loose_field();
        if !self.lenient || first.bytes().all(|c| c.is_ascii_digit() || c == b',') {
            if !self.at_end() && self.peek() != Some(b':') {
                g.atoms = self.atom_list()?;
            }
            if self.eat(":") {
                g.subscript = self.subscript()?;
            }
        } else {
            g.subscript = self.subscript()?;
        }
        // 下付きが空のとき RDKit は欄ごと省いて `Sg:n:原子:ht:交差結合:...` と書く
        let shifted = self.lenient && is_connectivity(&g.subscript) && !g.subscript.is_empty() && {
            let next = self.rest().strip_prefix(':').unwrap_or("");
            let end = next.find([':', ',', '|']).unwrap_or(next.len());
            next[..end].is_empty() || !is_connectivity(&next[..end])
        };
        if shifted {
            g.superscript = std::mem::take(&mut g.subscript);
        } else if self.eat(":") {
            g.superscript = self.field()?;
            if !is_connectivity(&g.superscript) {
                return Err(self.err(format_args!("bad connectivity {:?}", g.superscript)));
            }
        }
        if self.eat(":") {
            g.head_bonds = self.crossing_bonds()?;
        }
        if self.eat(":") {
            g.tail_bonds = self.crossing_bonds()?;
        }
        if self.eat(":") {
            g.brackets = self.brackets()?;
        }
        self.ext.sgroups.push(Sgroup::Polymer(g));
        Ok(())
    }

    fn brackets(&mut self) -> Res<Vec<Bracket>> {
        let Some(body) = self.parenthesized()? else {
            return Ok(Vec::new());
        };
        let one = |s: &str| -> Res<Bracket> {
            let bad = || self.err(format_args!("bad bracket {s:?}"));
            let f: Vec<&str> = s.split(',').collect();
            // 仕様書の例は 4 点のあとにも `,` が付く
            let f = match &f[..] {
                [f @ .., ""] if f.len() == 10 => f,
                f if f.len() == 10 => f,
                _ => return Err(bad()),
            };
            let mut corners = [[0.0; 2]; 4];
            for (slot, t) in corners.iter_mut().flatten().zip(&f[2..]) {
                *slot = self.coordinate(t)?;
            }
            Ok(Bracket {
                double: match f[0] {
                    "s" => false,
                    "d" => true,
                    _ => return Err(bad()),
                },
                style: match f[1] {
                    "b" => BracketStyle::Braces,
                    "c" => BracketStyle::Chevrons,
                    "r" => BracketStyle::Round,
                    "s" => BracketStyle::Square,
                    _ => return Err(bad()),
                },
                corners,
            })
        };
        body.split(';').filter(|s| !s.is_empty()).map(one).collect()
    }

    fn parenthesized(&mut self) -> Res<Option<String>> {
        if self.eat("(") {
            Ok(Some(self.take_until(b')')?.to_string()))
        } else {
            Ok(None)
        }
    }

    fn data_sgroup(&mut self) -> Res<()> {
        let mut g = DataSgroup::default();
        // 原子なしのとき RDKit は原子欄ごと省いて `SgD:名前:...` と書く
        if self.at_digit() {
            g.atoms = self.atom_list()?;
            self.expect(":")?;
        } else if !self.eat(":") && !self.lenient {
            return Err(self.err("expected atom indexes"));
        }
        g.name = self.field()?;
        for slot in [&mut g.data, &mut g.query_op, &mut g.unit, &mut g.tag] {
            if !self.eat(":") {
                break;
            }
            *slot = self.field()?;
        }
        if self.eat(":") {
            g.coords = self.parenthesized()?;
        }
        self.ext.sgroups.push(Sgroup::Data(g));
        Ok(())
    }

    fn link_node(&mut self) -> Res<()> {
        let atom = self.atom()?;
        self.expect(":")?;
        let min = self.number_u32()?;
        self.expect(".")?;
        let max = self.number_u32()?;
        let outer = if self.eat(".") {
            let a = self.atom()?;
            self.expect(".")?;
            Some((a, self.atom()?))
        } else {
            None
        };
        self.ext.link_nodes.push(LinkNode {
            atom,
            min,
            max,
            outer,
        });
        Ok(())
    }

    fn ring_double_bonds(&mut self, stereo: RingBondStereo) -> Res<()> {
        let mut bonds = self.collect(Self::bond)?;
        let double = |&b: &usize| self.bonds[b].2;
        if self.lenient {
            // RDKit は芳香族にした環の結合にも書く。二重結合でなければ立体の意味はない
            bonds.retain(double);
            if bonds.is_empty() {
                return Ok(());
            }
        } else if !bonds.iter().all(double) {
            return Err(self.err("c:/t:/ctu: on a bond that is not double"));
        }
        self.ext
            .ring_double_bonds
            .push(RingDoubleBonds { stereo, bonds });
        Ok(())
    }

    fn drawn_bonds(&mut self, kind: DrawnBondKind) -> Res<()> {
        self.each(|p| {
            let atom = p.atom()?;
            let bond = if p.eat(".") { Some(p.bond()?) } else { None };
            if bond.is_some_and(|b| p.bonds[b].0 != atom && p.bonds[b].1 != atom) {
                return Err(p.err("drawn bond is not on its atom"));
            }
            p.ext.drawn_bonds.push(DrawnBond { kind, atom, bond });
            Ok(())
        })
    }

    fn stereo_group(&mut self, kind: StereoGroupKind) -> Res<()> {
        let atoms = self.atom_list()?;
        self.ext.stereo_groups.push(StereoGroup { kind, atoms });
        Ok(())
    }

    /// `_R1={C},{N},_R2={O}`
    fn r_groups(&mut self) -> Res<()> {
        loop {
            let (label, _) = self
                .rest()
                .split_once('=')
                .filter(|(l, _)| l.starts_with("_R") && !l.contains([',', '|', '{']))
                .ok_or_else(|| self.err("expected _Rn="))?;
            self.pos += label.len() + 1;
            let label = label.to_string();
            let mut sources = Vec::new();
            loop {
                self.expect("{")?;
                sources.push(self.braced()?);
                if !self.rest().starts_with(",{") {
                    break;
                }
                self.pos += 1;
            }
            let sources = sources.into_iter();
            if self.query {
                let members = sources.map(|s| super::smarts::parse(s, self.lenient, self.depth + 1));
                let members = members.collect::<Res<_>>()?;
                self.query_groups.push(QueryRGroup { label, members });
            } else {
                let members = sources.map(|s| parse_with_depth(s, self.lenient, self.depth + 1));
                let members = members.collect::<Res<_>>()?;
                self.ext.r_groups.push(RGroup { label, members });
            }
            if !self.rest().starts_with(",_R") {
                return Ok(());
            }
            self.pos += 1;
        }
    }

    /// 開きの `{` の直後から対応する `}` まで。
    fn braced(&mut self) -> Res<&'a str> {
        let r = self.rest();
        let mut depth = 1;
        for (i, c) in r.bytes().enumerate() {
            match c {
                b'{' => depth += 1,
                b'}' => depth -= 1,
                _ => {}
            }
            if depth == 0 {
                self.pos += i + 1;
                return Ok(&r[..i]);
            }
        }
        Err(self.err("missing '}'"))
    }

    fn r_logic(&mut self) -> Res<()> {
        for item in self.braced()?.split('.') {
            let parsed = item.split_once(':').and_then(|(label, rest)| {
                let mut f = rest.splitn(3, ';');
                Some(RLogic {
                    label: label.to_string(),
                    then: f.next()?.to_string(),
                    rest_h: match f.next()? {
                        "" => false,
                        "H" => true,
                        _ => return None,
                    },
                    range: f.next()?.to_string(),
                })
            });
            let logic =
                parsed.ok_or_else(|| self.err(format_args!("bad R-logic item {item:?}")))?;
            self.ext.r_logic.push(logic);
        }
        Ok(())
    }

    /// 仕様書にない項目。`,` の次が数字でない所までを 1 項目とみなす。
    fn unknown(&mut self) -> Res<()> {
        let r = self.rest();
        let b = r.as_bytes();
        let end = (0..b.len())
            .find(|&i| match b[i] {
                b'|' => true,
                b',' => !b.get(i + 1).is_some_and(u8::is_ascii_digit),
                _ => false,
            })
            .unwrap_or(b.len());
        let text = &r[..end];
        // 「名前:値」の形だけを受け付け、壊れた項目を見逃さない
        let ok = text.split_once(':').is_some_and(|(k, _)| {
            !k.is_empty()
                && k.bytes()
                    .all(|c| c.is_ascii_alphanumeric() || b"@_".contains(&c))
        });
        if !ok {
            return Err(self.err("unknown feature"));
        }
        self.pos += end;
        self.ext.unknown.push(text.to_string());
        Ok(())
    }
}

/// `Sg:` の上付き欄の値 (接続様式と反転 `f`) か。
fn is_connectivity(s: &str) -> bool {
    s.split(',')
        .all(|t| ["", "ht", "hh", "eu", "f"].contains(&t))
}

/// `key:after...` が項目の始まりに見えるか。
fn starts_feature(key: &str, after: &str) -> bool {
    if key.starts_with(['$', '(']) || ["Sg", "SgD", "RG", "atomProp", "atomprop"].contains(&key) {
        return true;
    }
    let known = [
        "m", "f", "C", "H", "c", "t", "ctu", "w", "wU", "wD", "a", "r", "LN", "LO", "LP", "lp",
        "SgH", "s", "u", "rb", "@", "@@", "THB", "TLB", "TEB",
    ];
    let numbered = key
        .strip_prefix(['o', '&', '^'])
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit()));
    // `Sg:n:0:n,m:ht` の `m` は下付きの一部
    (known.contains(&key) || numbered) && after.starts_with(|c: char| c.is_ascii_digit())
}

/// `&#数字;` の長さ (先頭が該当しなければ None)。
fn escape_len(s: &str) -> Option<usize> {
    let r = s.strip_prefix("&#")?;
    let n = r.bytes().take_while(u8::is_ascii_digit).count();
    (n > 0 && r.as_bytes().get(n) == Some(&b';')).then_some(n + 3)
}

/// `sep` で分割する。`&#n;` の `;` では切らない。
fn split_escaped(s: &str, sep: u8) -> impl Iterator<Item = &str> {
    let mut parts = Vec::new();
    let (mut start, mut i) = (0, 0);
    let b = s.as_bytes();
    while i < b.len() {
        if b[i] == b'&' {
            if let Some(n) = escape_len(&s[i..]) {
                i += n;
                continue;
            }
        }
        if b[i] == sep {
            parts.push(&s[start..i]);
            start = i + 1;
        }
        i += 1;
    }
    parts.push(&s[start..]);
    parts.into_iter()
}

fn unescape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut r = s;
    while let Some(i) = r.find('&') {
        out.push_str(&r[..i]);
        r = &r[i..];
        let decoded =
            escape_len(r).and_then(|n| Some((n, char::from_u32(r[2..n - 1].parse().ok()?)?)));
        match decoded {
            Some((n, c)) => {
                out.push(c);
                r = &r[n..];
            }
            None => {
                out.push('&');
                r = &r[1..];
            }
        }
    }
    out.push_str(r);
    out
}
