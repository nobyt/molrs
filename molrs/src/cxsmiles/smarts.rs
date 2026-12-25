//! CXSMARTS (クエリ式 + 拡張部)。

use super::parser::{parse_extension, split_skeleton, Bond};
use super::*;
use crate::graph::find_bridges;
use crate::smarts::{parse_smarts, smarts_matches_with_stereo, AtomExpr, BondExpr, SmartsPattern};

/// CXSMARTS 1 件。
#[derive(Debug, Clone)]
pub struct CxSmarts {
    /// 拡張部を除いた SMARTS (入力のまま)
    pub smarts: String,
    /// `smarts` のパース結果。反応では全成分を並べたもの
    pub pattern: SmartsPattern,
    pub reaction: Option<Reaction>,
    pub ext: CxExtension,
    pub name: Option<String>,
}

/// CXSMARTS をパースする。拡張部の扱いは [`parse_cxsmiles`] と同じ。
///
/// `RG:` のメンバーは CXSMILES として読めるものに限る。
pub fn parse_cxsmarts(input: &str) -> Result<CxSmarts, ChemError> {
    parse(input, false)
}

/// [`parse_cxsmiles_lenient`] と同じ崩れを許す。
pub fn parse_cxsmarts_lenient(input: &str) -> Result<CxSmarts, ChemError> {
    parse(input, true)
}

fn parse(input: &str, lenient: bool) -> Result<CxSmarts, ChemError> {
    let (smarts, rest) = split_skeleton(input);
    let bad = |e: String| ChemError::InvalidSmiles(format!("CXSMARTS: {e}"));
    let (pattern, reaction) = if smarts.contains('>') {
        let parts: Vec<&str> = smarts.split('>').collect();
        let &[r, a, p] = &parts[..] else {
            return Err(bad(format!(
                "a reaction needs exactly two '>' in {smarts:?}"
            )));
        };
        // 役割をまたぐ環閉じや括弧を見逃さないよう、別々にも読む
        let mut ends = [0; 4];
        for (i, part) in [r, a, p].into_iter().enumerate() {
            let n = match part {
                "" => 0,
                part => parse_smarts(part).map_err(bad)?.atoms.len(),
            };
            ends[i + 1] = ends[i] + n;
        }
        let kept: Vec<&str> = [r, a, p].into_iter().filter(|s| !s.is_empty()).collect();
        let reaction = Reaction {
            reactants: 0..ends[1],
            agents: ends[1]..ends[2],
            products: ends[2]..ends[3],
        };
        (parse_smarts(&kept.join(".")).map_err(bad)?, Some(reaction))
    } else {
        (parse_smarts(smarts).map_err(bad)?, None)
    };
    let bonds: Vec<Bond> = pattern
        .bonds
        .iter()
        .map(|(a, b, e)| (*a, *b, matches!(e, BondExpr::Double)))
        .collect();
    let (ext, name) = parse_extension(smarts, rest, pattern.atoms.len(), &bonds, lenient)?;
    Ok(CxSmarts {
        smarts: smarts.to_string(),
        pattern,
        reaction,
        ext,
        name,
    })
}

impl std::str::FromStr for CxSmarts {
    type Err = ChemError;
    fn from_str(s: &str) -> Result<Self, ChemError> {
        parse_cxsmarts(s)
    }
}

impl CxSmarts {
    /// 分子 `g` の中の一致をすべて返す。各要素はクエリ原子順のグラフ原子番号。
    ///
    /// SMARTS の式 (立体を含む) に加えて、`rb:` / `s:` / `u:` と、特殊原子のラベル
    /// (`Q_e`, `AH_p`, `QH_p`, `M_p`, `MH_p`, `X_p`, `XH_p`) を条件に使う。水素を名指し
    /// しないクエリ原子は、グラフの明示 H (`[2H]` などを除く) には一致しない。
    ///
    /// 反応と、1 つのパターンで表せない項目 (`RG:`, `m:`, `LN:`, `C:`, `H:`) を含む
    /// クエリは [`ChemError::Unsupported`]。
    pub fn matches(&self, g: &MoleculeGraph) -> Result<Vec<Vec<usize>>, ChemError> {
        let x = &self.ext;
        let used = [
            (self.reaction.is_some(), "a reaction"),
            (!x.r_groups.is_empty(), "RG:"),
            (!x.multicenters.is_empty(), "m:"),
            (!x.link_nodes.is_empty(), "LN:"),
            (!x.coordinate_bonds.is_empty(), "C:"),
            (!x.hydrogen_bonds.is_empty(), "H:"),
        ];
        if let Some((_, what)) = used.iter().find(|(on, _)| *on) {
            return Err(ChemError::Unsupported(format!(
                "matching a CXSMARTS query with {what}"
            )));
        }
        Ok(smarts_matches_with_stereo(g, &self.query()))
    }

    /// 拡張部の条件を原子の式に加えたパターン。
    fn query(&self) -> SmartsPattern {
        let mut pat = self.pattern.clone().with_smallest_ring_sizes();
        let n = pat.atoms.len();
        let is_h: Vec<bool> = pat.atoms.iter().map(names_hydrogen).collect();
        let edges: Vec<(usize, usize)> = pat.bonds.iter().map(|b| (b.0, b.1)).collect();
        let bridge = find_bridges(n, &edges);
        // 描かれたとおり (`*`) の環結合数と置換数
        let mut drawn = vec![(0u32, 0u32); n];
        for (e, &(a, b)) in edges.iter().enumerate() {
            for (x, y) in [(a, b), (b, a)] {
                drawn[x].0 += u32::from(!bridge[e]);
                drawn[x].1 += u32::from(!is_h[y]);
            }
        }
        let mut extra: Vec<Vec<AtomExpr>> = vec![Vec::new(); n];
        // MDL の定義で、最大の値は「それ以上」を表す
        let count = |value: QueryCount, drawn: u32, open: u32, make: fn(u8) -> AtomExpr| {
            let k = match value {
                QueryCount::AsDrawn => return make(drawn as u8),
                QueryCount::Exactly(k) => k,
            };
            if k < open {
                make(k as u8)
            } else {
                let fewer = (0..k.min(255)).map(|i| make(i as u8)).collect();
                AtomExpr::Not(Box::new(AtomExpr::Or(fewer)))
            }
        };
        for &(a, v) in &self.ext.ring_bond_counts {
            extra[a].push(count(v, drawn[a].0, 4, AtomExpr::RingBondCount));
        }
        for &(a, v) in &self.ext.substitution_counts {
            extra[a].push(count(v, drawn[a].1, 6, AtomExpr::Degree));
        }
        for &a in &self.ext.unsaturated_atoms {
            extra[a].push(AtomExpr::Unsaturated);
        }
        for (i, e) in extra.iter_mut().enumerate() {
            let label = self.ext.atom_labels.get(i).map_or("", String::as_str);
            match special_atom(label) {
                Some(q) => e.push(q),
                None if !is_h[i] => e.push(not(AtomExpr::And(vec![
                    AtomExpr::AtomicNum(1),
                    AtomExpr::Isotope(0),
                    AtomExpr::Charge(0),
                    AtomExpr::TotalConn(1),
                ]))),
                None => {}
            }
        }
        for (atom, mut extra) in pat.atoms.iter_mut().zip(extra) {
            if !extra.is_empty() {
                extra.insert(0, std::mem::replace(atom, AtomExpr::Any));
                *atom = AtomExpr::And(extra);
            }
        }
        pat
    }
}

fn not(e: AtomExpr) -> AtomExpr {
    AtomExpr::Not(Box::new(e))
}

fn names_hydrogen(e: &AtomExpr) -> bool {
    match e {
        AtomExpr::AtomicNum(1) | AtomExpr::ElemAliphatic(1) => true,
        AtomExpr::And(v) | AtomExpr::Or(v) => v.iter().any(names_hydrogen),
        _ => false,
    }
}

/// 特殊原子のラベル。`H` の付くものは水素でもよい。
fn special_atom(label: &str) -> Option<AtomExpr> {
    let any_of = |v: &[u8]| AtomExpr::Or(v.iter().map(|&z| AtomExpr::AtomicNum(z)).collect());
    let or_h = |e: AtomExpr| AtomExpr::Or(vec![e, AtomExpr::AtomicNum(1)]);
    let halogen = any_of(&[9, 17, 35, 53, 85]);
    // 金属: 非金属・半金属 (B, Si, Ge, As, Sb, Te, At) と貴ガス以外。0 は `*`
    let metal = not(any_of(&[
        0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 85, 86,
    ]));
    Some(match label {
        "AH_p" => AtomExpr::Any,
        "Q_e" | "Q_p" => not(any_of(&[1, 6])),
        "QH_p" => not(AtomExpr::AtomicNum(6)),
        "X_p" => halogen,
        "XH_p" => or_h(halogen),
        "M_p" => metal,
        "MH_p" => or_h(metal),
        _ => return None,
    })
}
