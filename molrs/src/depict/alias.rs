//! CXSMILES の原子ラベル (`R1`, `OCF3`, `CO2Me` など) の組版。
//!
//! 元素記号の後ろの数は個数なので下付き、R や X など可変基の後ろの番号は
//! 上付きにする (CR²R³, CO₂R¹)。結合が右から来る位置では、結合する原子が
//! 右端に来るように並べ替える (OCF₃ → F₃CO)。

/// 文字の高さ。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Script {
    Normal,
    Sub,
    Super,
}

/// 並べ替えの単位 (元素と個数、可変基と番号など)。
#[derive(Debug, Clone, PartialEq, Eq)]
struct Unit {
    parts: Vec<(String, Script)>,
    kind: Kind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Hydrogen,
    /// 結合を 1 本しか作らない基 (F, Me, Boc, R¹ など)
    Terminal,
    /// 結合を 2 本以上作れる元素、かっこでくくった部分
    Inner,
    /// 並べ替えられない文字
    Other,
}

/// 組版した原子ラベル。
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Alias {
    /// 書かれたとおりの順
    pub written: Vec<(String, Script)>,
    /// 結合する文字が左端に来る順
    pub right: Vec<(String, Script)>,
    /// 結合する文字が右端に来る順
    pub left: Vec<(String, Script)>,
}

/// よく使われる 1 価の基の略号。長いものから照合する。
const GROUPS: [&str; 46] = [
    "TBDPS", "TIPS", "Fmoc", "Troc", "Alloc", "Teoc", "BPin", "Bpin", "TBS", "TMS", "TES", "SEM",
    "PMB", "THP", "MOM", "Boc", "BOC", "Cbz", "CBZ", "iPr", "nPr", "cPr", "tBu", "nBu", "iBu",
    "sBu", "Hal", "Alk", "Het", "Me", "Et", "Pr", "Bu", "Ph", "Ar", "Bn", "Bz", "Ac", "Ts", "Tf",
    "Ms", "Cy", "PG", "Pg", "LG", "Tr",
];
const HALOGENS: [&str; 5] = ["Cl", "Br", "F", "I", "Na"];
const ELEMENTS: [&str; 15] = [
    "Si", "Se", "Sn", "Li", "Zn", "Mg", "Al", "Te", "Ge", "C", "N", "O", "S", "P", "K",
];

impl Alias {
    pub fn new(text: &str) -> Alias {
        let text: String = text
            .chars()
            .map(|c| match c {
                '′' | '’' | '‘' | '`' => '\'',
                '−' => '–',
                c => c,
            })
            .collect();
        if text == "OHC" {
            // ホルミル基は CHO と書き、逆順でも COH とはしない
            let formyl = Alias::new("CHO");
            return Alias {
                written: formyl.left.clone(),
                ..formyl
            };
        }
        let units = parse(&text);
        let written = join(units.iter());
        let movable = units.len() > 1 && units.iter().all(|u| u.kind != Kind::Other);
        if !movable {
            return Alias {
                right: written.clone(),
                left: written.clone(),
                written,
            };
        }
        // MeO, H2N, CH3O のように、結合する原子が右端に書かれているか
        let last = units[units.len() - 1].kind;
        let methyl = units[0].text() == "C" && units.len() > 2 && units[1].text() == "H3";
        let nitro = units.len() == 2 && units[0].text() == "O2";
        let leads = matches!(units[0].kind, Kind::Hydrogen | Kind::Terminal);
        if last == Kind::Inner && (leads || methyl || nitro) {
            // 水素は、直前の重原子と組のまま逆順にする
            let mut groups: Vec<Vec<&Unit>> = Vec::new();
            for u in &units {
                match groups.last_mut() {
                    Some(g) if u.kind == Kind::Hydrogen && g[0].kind == Kind::Inner => g.push(u),
                    _ => groups.push(vec![u]),
                }
            }
            return Alias {
                right: join(groups.into_iter().rev().flatten()),
                left: written.clone(),
                written,
            };
        }
        Alias {
            right: written.clone(),
            left: join(units.iter().rev()),
            written,
        }
    }

    /// 結合する側の先頭の文字 (添え字の前まで)。
    pub fn first_letters(&self) -> String {
        self.right.first().map_or(String::new(), |p| p.0.clone())
    }

    /// 高さを区別しない文字列。
    pub fn plain(&self) -> String {
        self.written.iter().map(|(t, _)| t.as_str()).collect()
    }
}

impl Unit {
    fn text(&self) -> String {
        self.parts.iter().map(|(t, _)| t.as_str()).collect()
    }
}

/// 隣り合う同じ高さの文字をまとめる。
fn join<'a>(units: impl Iterator<Item = &'a Unit>) -> Vec<(String, Script)> {
    let mut out: Vec<(String, Script)> = Vec::new();
    for (t, s) in units.flat_map(|u| &u.parts) {
        match out.last_mut() {
            Some((prev, script)) if script == s => prev.push_str(t),
            _ => out.push((t.clone(), *s)),
        }
    }
    out
}

/// 先頭から `ok` の続く長さ。
fn span(s: &str, ok: impl Fn(char) -> bool) -> usize {
    s.find(|c| !ok(c)).unwrap_or(s.len())
}

/// 個数。`3`, `1-6` と、`)` の後ろなら `n` や `m1` も。
fn count_len(s: &str, letters: bool) -> usize {
    let n = span(s, |c| c.is_ascii_digit());
    if n > 0 {
        let rest = &s[n..];
        let more = rest
            .strip_prefix(['-', '–'])
            .map_or(0, |r| span(r, |c| c.is_ascii_digit()));
        return if more > 0 {
            s.len() - rest.len() + rest.chars().next().map_or(0, char::len_utf8) + more
        } else {
            n
        };
    }
    if letters && s.starts_with(|c: char| c.is_ascii_lowercase()) {
        let n = 1 + span(&s[1..], |c| c.is_ascii_digit());
        // 続きがあれば単語
        if !s[n..].starts_with(|c: char| c.is_ascii_lowercase()) {
            return n;
        }
    }
    0
}

/// 可変基の番号。`1`, `2a`, `1'`, `10-1` と、末尾の `A` (`RA`, `R1B`)。
fn index_len(s: &str) -> usize {
    let mut n = span(s, |c| {
        c.is_ascii_digit() || c.is_ascii_lowercase() || c == '\''
    });
    let more = count_len(s[n..].strip_prefix('-').unwrap_or(""), false);
    if n > 0 && more > 0 {
        n += 1 + more;
    }
    let mut rest = s[n..].chars();
    // R1O や RN は別の原子が続いている
    if let (Some(c), None) = (rest.next(), rest.next()) {
        if c.is_ascii_uppercase() && !"CNOSHFPI".contains(c) {
            n += 1;
        }
    }
    n
}

fn parse(text: &str) -> Vec<Unit> {
    use Script::{Normal, Sub, Super};
    // 元素記号 1 文字と番号だけ (C1, P2) は、アジドと水素を除いて可変基
    let mut chars = text.chars();
    let alone = chars.next().is_some_and(|c| c.is_ascii_uppercase())
        && chars.as_str().starts_with(|c: char| c.is_ascii_digit())
        && chars.all(|c| c.is_ascii_digit() || c == '\'')
        && !matches!(text, "N3" | "H2" | "H3");

    let mut units: Vec<Unit> = Vec::new();
    let mut s = text;
    while let Some(c) = s.chars().next() {
        let first = units.is_empty();
        let known = |list: &[&'static str]| list.iter().copied().find(|w| s.starts_with(w));
        let mut unit = |len: usize, extra: usize, script: Script, kind: Kind| {
            let mut parts = vec![(s[..len].to_string(), Normal)];
            if extra > 0 {
                parts.push((s[len..len + extra].to_string(), script));
            }
            units.push(Unit { parts, kind });
            len + extra
        };
        let used = if alone {
            unit(1, s.len() - 1, Super, Kind::Terminal)
        } else if let Some(w) = known(&GROUPS) {
            let rest = &s[w.len()..];
            // Ar1, PG2 は番号、Me2 は個数
            let variable = matches!(w, "Ar" | "Het" | "Hal" | "Alk" | "PG" | "Pg" | "LG" | "Cy");
            if variable {
                let n = span(rest, |c| c.is_ascii_digit() || c == '\'');
                unit(w.len(), n, Super, Kind::Terminal)
            } else {
                unit(w.len(), count_len(rest, false), Sub, Kind::Terminal)
            }
        } else if let Some(w) = known(&HALOGENS) {
            unit(
                w.len(),
                count_len(&s[w.len()..], false),
                Sub,
                Kind::Terminal,
            )
        } else if c == 'H' || (c == 'D' && !first) {
            unit(1, count_len(&s[1..], false), Sub, Kind::Hydrogen)
        } else if let Some(w) = known(&ELEMENTS) {
            // C(=O) などの後ろに小文字が続くのは単語 (Cyclo...)
            if s[w.len()..].starts_with(|c: char| c.is_ascii_lowercase()) {
                let n = span(&s[1..], |c| c.is_ascii_lowercase());
                unit(1 + n, 0, Normal, Kind::Other)
            } else {
                unit(w.len(), count_len(&s[w.len()..], false), Sub, Kind::Inner)
            }
        } else if c.is_ascii_uppercase() {
            let n = index_len(&s[1..]);
            let word = s[1..1 + n].chars().take_while(|c| c.is_ascii_lowercase());
            if word.count() > 2 {
                unit(1 + n, 0, Normal, Kind::Other)
            } else {
                unit(1, n, Super, Kind::Terminal)
            }
        } else if c == '(' || c == '[' {
            // 対応するかっこまでを 1 つの単位にする
            let mut depth = 0;
            let end = s.find(|c| {
                depth += i32::from(c == '(' || c == '[') - i32::from(c == ')' || c == ']');
                depth == 0
            });
            match end {
                Some(end) => {
                    let mut parts = vec![(s[..1].to_string(), Normal)];
                    parts.extend(join(parse(&s[1..end]).iter()));
                    parts.push((s[end..=end].to_string(), Normal));
                    let n = count_len(&s[end + 1..], true);
                    if n > 0 {
                        parts.push((s[end + 1..end + 1 + n].to_string(), Sub));
                    }
                    let kind = Kind::Inner;
                    units.push(Unit { parts, kind });
                    end + 1 + n
                }
                None => unit(1, 0, Normal, Kind::Other),
            }
        } else if matches!(c, '+' | '-' | '–') && s.len() == c.len_utf8() && !first {
            let text = if c == '+' { "+" } else { "–" };
            units.push(Unit {
                parts: vec![(text.to_string(), Super)],
                kind: Kind::Other,
            });
            c.len_utf8()
        } else {
            let n = span(s, |c| c.is_lowercase()).max(c.len_utf8());
            unit(n, 0, Normal, Kind::Other)
        };
        s = &s[used..];
    }
    units
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 下付きは `_`、上付きは `^` を付けて表す。
    fn show(parts: &[(String, Script)]) -> String {
        parts
            .iter()
            .map(|(t, s)| match s {
                Script::Normal => t.clone(),
                Script::Sub => format!("_{t}"),
                Script::Super => format!("^{t}"),
            })
            .collect()
    }

    #[test]
    fn numbers_go_up_or_down() {
        for (text, want) in [
            ("R1", "R^1"),
            ("R2a", "R^2a"),
            ("R'", "R^'"),
            ("RA", "R^A"),
            ("X", "X"),
            ("Y12", "Y^12"),
            ("Ar1", "Ar^1"),
            ("CF3", "CF_3"),
            ("N3", "N_3"),
            ("P1", "P^1"),
            ("CO2R1", "CO_2R^1"),
            ("CR2R3", "CR^2R^3"),
            ("(CH2)n", "(CH_2)_n"),
            ("N(CH3)2", "N(CH_3)_2"),
            ("C1-6alkyl", "C_1-6alkyl"),
            ("OCD3", "OCD_3"),
            ("CO2-", "CO_2^–"),
            ("Linker", "Linker"),
            ("", ""),
        ] {
            assert_eq!(show(&Alias::new(text).written), want, "{text}");
        }
    }

    #[test]
    fn the_bonded_atom_comes_next_to_the_bond() {
        for (text, right, left) in [
            ("OCF3", "OCF_3", "F_3CO"),
            ("CO2Me", "CO_2Me", "MeO_2C"),
            ("COOH", "COOH", "HOOC"),
            ("NHBoc", "NHBoc", "BocHN"),
            ("SCH3", "SCH_3", "H_3CS"),
            ("OR1", "OR^1", "R^1O"),
            ("MeO", "OMe", "MeO"),
            ("CH3O", "OCH_3", "CH_3O"),
            ("CH3CH2O", "OCH_2CH_3", "CH_3CH_2O"),
            ("R1O", "OR^1", "R^1O"),
            ("H2N", "NH_2", "H_2N"),
            ("BocHN", "NHBoc", "BocHN"),
            ("HO2C", "CO_2H", "HO_2C"),
            ("O2N", "NO_2", "O_2N"),
            ("OHC", "CHO", "OHC"),
            ("N(CH3)2", "N(CH_3)_2", "(CH_3)_2N"),
            ("R1", "R^1", "R^1"),
            ("alkyl", "alkyl", "alkyl"),
        ] {
            let a = Alias::new(text);
            assert_eq!(show(&a.right), right, "{text}");
            assert_eq!(show(&a.left), left, "{text}");
        }
    }

    /// どんな文字列でも、文字を失わない。
    #[test]
    fn nothing_is_lost() {
        for text in [
            "R1-2",
            "[R3",
            "(X",
            ")n",
            "C1-",
            "ArCH2(",
            "日本語",
            "R&2",
            "é1",
            "Rα",
            "C–",
            "--",
            "((A)2)3",
            "R1–3",
            "H",
            "1",
            "OR'",
            "SO3Na",
            "Cy1",
            "Hal",
            "R10-",
        ] {
            let a = Alias::new(text);
            let sorted = |s: &str| {
                let mut v: Vec<char> = s.replace('-', "–").chars().collect();
                v.sort_unstable();
                v
            };
            for order in [&a.written, &a.right, &a.left] {
                let joined: String = order.iter().map(|(t, _)| t.as_str()).collect();
                assert_eq!(sorted(&joined), sorted(text), "{text}");
            }
        }
    }
}
