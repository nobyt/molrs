//! XYZ 形式の読み書き。
//!
//! XYZ が持つのは元素と座標だけで、結合・結合次数・原子ごとの電荷・立体の記述は
//! 失われる。コメント行には量子化学計算の入力と同じく全電荷だけを `charge=N` と
//! 書く。同位体は表せない。結合は [`crate::perceive`] で予測し直す。

use crate::conformer::Conformer;
use crate::elements::{atomic_number, SYMBOLS};
use crate::geometry::Vec3;
use crate::graph::MoleculeGraph;

/// XYZ 1 フレーム。
#[derive(Debug, Clone, PartialEq)]
pub struct Xyz {
    /// 原子番号。ダミー原子 (`*`, `X`) は 0
    pub atoms: Vec<u8>,
    pub coords: Vec<Vec3>,
    /// コメント行の `charge=N`。書かれていなければ None
    pub charge: Option<i32>,
}

/// XYZ の読み取りエラー。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct XyzError(pub String);

impl std::fmt::Display for XyzError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "invalid XYZ: {}", self.0)
    }
}

impl std::error::Error for XyzError {}

impl Xyz {
    /// 分子グラフと配座から、結合を捨てて元素・座標・全電荷だけを取り出す。
    pub fn from_conformer(g: &MoleculeGraph, conf: &Conformer) -> Xyz {
        assert_eq!(
            conf.coords.len(),
            g.atoms.len(),
            "coordinate count mismatch"
        );
        Xyz {
            atoms: g.atoms.iter().map(|a| a.atomic_num).collect(),
            coords: conf.coords.clone(),
            charge: Some(g.atoms.iter().map(|a| a.formal_charge as i32).sum()),
        }
    }

    /// 1 フレームを読む。元素は記号か原子番号。5 列目以降は無視する。
    pub fn parse(text: &str) -> Result<Xyz, XyzError> {
        let mut lines = text.lines();
        let n: usize = lines
            .next()
            .and_then(|l| l.trim().parse().ok())
            .ok_or_else(|| XyzError("the first line must be the number of atoms".into()))?;
        let comment = lines.next().unwrap_or("");
        let charge = comment
            .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
            .find_map(|w| w.strip_prefix("charge="))
            .and_then(|v| v.parse().ok());
        let mut atoms = Vec::new();
        let mut coords = Vec::new();
        for line in lines.by_ref().take(n) {
            let bad = || XyzError(format!("bad atom line {line:?}"));
            let f: Vec<&str> = line.split_whitespace().collect();
            let [sym, x, y, z, ..] = f[..] else {
                return Err(bad());
            };
            atoms.push(element(sym).ok_or_else(bad)?);
            let num = |s: &str| s.parse::<f64>().ok().filter(|v| v.is_finite());
            match (num(x), num(y), num(z)) {
                (Some(x), Some(y), Some(z)) => coords.push(Vec3::new(x, y, z)),
                _ => return Err(bad()),
            }
        }
        if atoms.len() != n {
            return Err(XyzError(format!(
                "expected {n} atoms, found {}",
                atoms.len()
            )));
        }
        Ok(Xyz {
            atoms,
            coords,
            charge,
        })
    }
}

fn element(s: &str) -> Option<u8> {
    if let Ok(z) = s.parse::<u8>() {
        return (z as usize <= SYMBOLS.len()).then_some(z);
    }
    let mut c = s.chars();
    let norm: String = c
        .next()?
        .to_uppercase()
        .chain(c.flat_map(char::to_lowercase))
        .collect();
    match norm.as_str() {
        "*" | "X" | "Xx" => Some(0),
        "D" | "T" => Some(1),
        _ => atomic_number(&norm),
    }
}

impl std::fmt::Display for Xyz {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "{}", self.atoms.len())?;
        match self.charge {
            Some(q) => writeln!(f, "charge={q}")?,
            None => writeln!(f)?,
        }
        for (&z, c) in self.atoms.iter().zip(&self.coords) {
            let sym = if z == 0 { "X" } else { SYMBOLS[z as usize - 1] };
            writeln!(f, "{sym:<2} {:12.5} {:12.5} {:12.5}", c.x, c.y, c.z)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformer::{embed_molecule, EmbedParams};
    use crate::graph::build_molecule_graph;

    #[test]
    fn write_then_read() {
        let g = build_molecule_graph("CC(=O)[O-]").unwrap();
        let conf = embed_molecule(&g, &EmbedParams::default()).unwrap();
        let text = Xyz::from_conformer(&g, &conf).to_string();
        assert!(text.starts_with("7\ncharge=-1\nC "));
        let back = Xyz::parse(&text).unwrap();
        assert_eq!(back.atoms, [6, 6, 8, 8, 1, 1, 1]);
        assert_eq!(back.charge, Some(-1));
        for (a, b) in back.coords.iter().zip(&conf.coords) {
            assert!(a.distance(*b) < 1e-4);
        }
    }

    #[test]
    fn reads_common_variants() {
        let x = Xyz::parse("2\nany comment\n8 0 0 0 0.1 0.2\nh 0.0 0.0 0.96\n").unwrap();
        assert_eq!((x.atoms, x.charge), (vec![8, 1], None));
        for bad in [
            "",
            "x\n\n",
            "2\n\nC 0 0 0\n",
            "1\n\nQq 0 0 0\n",
            "1\n\nC 0 0 nan\n",
        ] {
            assert!(Xyz::parse(bad).is_err(), "{bad:?}");
        }
    }
}
