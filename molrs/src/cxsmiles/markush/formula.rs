//! `CH2CF3` や `NHCOCH3` のような示性式を SMILES にする。

/// 結合点から順に書かれた 1 価の基。原子価が合わなければ None。
pub(super) fn smiles(text: &str) -> Option<String> {
    let mut text = text.trim_start_matches('-').to_string();
    while let Some(at) = text.find("(CH2)") {
        // 2 価の単位の繰り返しは、その数だけ並べる
        let rest = &text[at + 5..];
        let n = rest.len() - rest.trim_start_matches(|c: char| c.is_ascii_digit()).len();
        let count: usize = rest[..n].parse().ok().filter(|&n| n <= 50)?;
        text = format!("{}{}{}", &text[..at], "CH2".repeat(count), &rest[n..]);
    }
    let mut reader = Reader {
        text: text.as_bytes(),
        at: 0,
        depth: 0,
    };
    let group = reader.chain(1)?;
    (reader.at == text.len()).then(|| format!("*{group}"))
}

struct Reader<'a> {
    text: &'a [u8],
    at: usize,
    depth: usize,
}

const TERMINAL: &[(&str, &str)] = &[
    ("Cl", "Cl"),
    ("Br", "Br"),
    ("Ph", "c1ccccc1"),
    ("Me", "C"),
    ("Et", "CC"),
    ("F", "F"),
    ("I", "I"),
    ("D", "[2H]"),
];

impl Reader<'_> {
    fn take(&mut self, s: &str) -> bool {
        let found = self.text[self.at..].starts_with(s.as_bytes());
        if found {
            self.at += s.len();
        }
        found
    }

    /// 書かれていなければ 1。
    fn count(&mut self) -> Option<usize> {
        let digits = self.text[self.at..].iter();
        let n = digits.take_while(|c| c.is_ascii_digit()).count();
        let s = std::str::from_utf8(&self.text[self.at..self.at + n]).ok()?;
        self.at += n;
        if n == 0 {
            return Some(1);
        }
        s.parse().ok().filter(|&n| n > 0)
    }

    fn end(&self) -> bool {
        matches!(self.text.get(self.at), None | Some(b')'))
    }

    fn terminal(&mut self) -> Option<&'static str> {
        let found = TERMINAL.iter().find(|t| self.take(t.0));
        found.map(|t| t.1)
    }

    /// 前の原子と次数 `order` で結合した原子から、終わりか `)` まで。
    fn chain(&mut self, order: usize) -> Option<String> {
        self.depth += 1;
        if self.depth > 200 {
            return None;
        }
        if let Some(t) = self.terminal() {
            return (order == 1 && self.end()).then(|| t.to_string());
        }
        let (mut symbol, mut free) = [("C", 4usize), ("N", 3), ("O", 2), ("S", 2)]
            .into_iter()
            .find(|e| self.take(e.0))?;
        free = free.checked_sub(order)?;
        let mut branches = String::new();
        // `SO2`, `S(=O)2`, `NO2`
        if symbol == "S"
            && order == 1
            && (self.take("O2") || self.take("(O)2") || self.take("(=O)2"))
        {
            branches.push_str("(=O)(=O)");
        } else if symbol == "N" && order == 1 && self.take("O2") {
            return self.end().then(|| "[N+](=O)[O-]".to_string());
        }
        loop {
            if self.take("H") {
                free = free.checked_sub(self.count()?)?;
            } else if symbol == "C" && free >= 2 && (self.take("(=O)") || self.take("(O)")) {
                free -= 2;
                branches.push_str("(=O)");
            } else if self.take("(") {
                let group = self.chain(1)?;
                if !self.take(")") {
                    return None;
                }
                let n = self.count()?;
                free = free.checked_sub(n)?;
                branches.push_str(&format!("({group})").repeat(n));
            } else if let Some(t) = self.terminal() {
                let n = self.count()?;
                free = free.checked_sub(n)?;
                branches.push_str(&format!("({t})").repeat(n));
            } else if symbol == "C" && free == 3 && self.take("O") {
                // `COCH3`, `COOH`, `CO2H`
                free = 1;
                branches.push_str("(=O)");
                if self.take("2") {
                    self.at -= 1;
                    let rest = self.ester()?;
                    return Some(format!("C{branches}{rest}"));
                }
            } else {
                break;
            }
        }
        // `SOCH3` は S(=O)CH3 とも S-O-CH3 ともとれる
        if symbol == "S" && self.text[self.at..].starts_with(b"O") {
            return None;
        }
        let last = |r: &Self, s: &[u8]| {
            let rest = r.text[r.at..].strip_prefix(s);
            rest.is_some_and(|rest| matches!(rest.first(), None | Some(b')')))
        };
        if self.end() {
            return (free == 0).then(|| format!("{symbol}{branches}"));
        }
        let (bond, order) = if self.take("=") {
            ("=", 2)
        } else if self.take("#") || (symbol == "C" && free == 3 && last(self, b"N")) {
            ("#", 3)
        } else if symbol == "C" && free == 2 && last(self, b"O") {
            ("=", 2)
        } else {
            self.take("-");
            ("", 1)
        };
        if free != order {
            return None;
        }
        symbol = if symbol == "S" && order != 1 {
            return None;
        } else {
            symbol
        };
        let rest = self.chain(order)?;
        Some(format!("{symbol}{branches}{bond}{rest}"))
    }

    /// `CO2` の 2 つ目の O から先。
    fn ester(&mut self) -> Option<String> {
        self.take("2");
        if self.take("H") {
            return self.end().then(|| "O".to_string());
        }
        self.take("-");
        Some(format!("O{}", self.chain(1)?))
    }
}

#[cfg(test)]
mod tests {
    use super::smiles;

    #[test]
    fn condensed_formulas() {
        for (text, want) in [
            ("CH2CF3", "*CC(F)(F)(F)"),
            ("-CH(CH3)2", "*C(C)(C)"),
            ("CCl2H", "*C(Cl)(Cl)"),
            ("NHCOCH3", "*NC(=O)C"),
            ("NHC(=O)CH3", "*NC(=O)C"),
            ("C(O)NH2", "*C(=O)N"),
            ("CO2CH2CH3", "*C(=O)OCC"),
            ("NHCH2COOH", "*NCC(=O)O"),
            ("CH2CN", "*CC#N"),
            ("CH2CHO", "*CC=O"),
            ("CH=CH2", "*C=C"),
            ("SO2N(CH3)2", "*S(=O)(=O)N(C)(C)"),
            ("O(CH2)3OH", "*OCCCO"),
            ("CD3", "*C([2H])([2H])([2H])"),
            ("CH2NO2", "*C[N+](=O)[O-]"),
        ] {
            assert_eq!(smiles(text).as_deref(), Some(want), "{text}");
        }
        for text in [
            "",
            "-",
            "C",
            "N",
            "NH",
            "CH2",
            "CO",
            "SO2",
            "SOCH3",
            "CH4",
            "C6H5",
            "CF",
            "CH2(",
            "CH3)",
            "(CH3)2",
            "C1-6",
            "CH0",
            "C(CH3)99999999999999999999",
            "(CH2)99999",
            "NC",
            "Ph2",
        ] {
            assert_eq!(smiles(text), None, "{text}");
        }
    }
}
