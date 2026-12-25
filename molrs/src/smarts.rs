//! SMARTS のパーサとマッチャ (C10 / RDKIT_RUST_PLAN.md R2.1 の前倒し)。
//!
//! ETKDG トーションライブラリ (365 パターン) と CXSMARTS ([`crate::cxsmiles`]) が使う:
//!
//! - 原子プリミティブ: `*` `a` `A`、元素 (大文字=脂肪族, 小文字=芳香族)、同位体、
//!   `#n` (原子番号)、`X<n>` (総結合数)、`D<n>` (`h` の H を除く結合数)、`v<n>` (原子価)、
//!   `H<n>` (総 H 数)、`h<n>` (同位体を除く H 数)、`x<n>` (環結合数)、`@` / `@@`、
//!   `r<n>` / `r` (n 員環に属する / 環内)、`R<n>` (所属環数)、`^<n>` (混成)、
//!   電荷 `+`/`-`/`+n`、再帰 SMARTS `$(...)` (入れ子可)、原子マップ `:n`
//! - 論理: `!` (否定) > `&`・隣接 (AND) > `,` (OR) > `;` (AND)
//! - 結合: `-` `=` `#` `:` `~` `@` と同じ論理演算子。無指定は「単結合または芳香族」
//! - 分岐 `()`、環閉じ数字 (`%nn` を含む)、成分の区切り `.`
//!
//! - 成分のグループ化 `(A.B).(C)`: 同じ括弧の中は同じ成分、別の括弧は別の成分に一致
//!
//! [`smarts_matches`] は立体 (`@`, `/`, `\`) を無視する。立体も見るのは
//! [`smarts_matches_with_stereo`]。`@?` と `/?` は「その向きか、向きの指定なし」。
//!
//! マッチは `MoleculeGraph` の全原子 (明示 H 含む) に対して行う。
//! H 数・結合数は明示 H ノードを数えるので RDKit の AddHs 済み分子と同じ意味になる。

use std::collections::HashMap;

use crate::graph::MoleculeGraph;
use crate::stereo::WrittenStereo;

// ---------------------------------------------------------------------------
// クエリ表現
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum AtomExpr {
    Any,               // *
    Aromatic,          // a
    Aliphatic,         // A
    AtomicNum(u8),     // #n (芳香族性を問わない)
    ElemAliphatic(u8), // C, N, ...
    ElemAromatic(u8),  // c, n, ...
    TotalConn(u8),     // X<n>
    TotalH(u8),        // H<n>
    RingBondCount(u8), // x<n>
    InRingSize(u8),    // r<n>
    SmallestRing(u8),  // 最小の環が n 員環 (Daylight の r<n>)
    InRing,            // r / R (数字なし)
    RingCount(u8),     // R<n>
    Hybridization(u8), // ^<n> (1=sp, 2=sp2, 3=sp3)
    Charge(i8),
    PlainH(u8),  // h<n> (`[2H]` などを数えない)
    Degree(u8),  // D<n> (H 以外の結合数)
    Valence(u8), // v<n>
    Isotope(u16),
    Unsaturated, // 多重結合か芳香族結合を持つ (CXSMARTS の `u:`)
    /// `@@` なら true。[`smarts_matches`] では無視する
    Chiral(bool),
    ChiralOrUnspecified(bool), // `@?` / `@@?`
    Recursive(usize),          // recursives[idx] のパターンに根付きマッチ
    Not(Box<AtomExpr>),
    And(Vec<AtomExpr>),
    Or(Vec<AtomExpr>),
}

#[derive(Debug, Clone)]
pub enum BondExpr {
    Single,
    Up,                // / (照合では単結合。向きは smarts_matches_with_stereo が見る)
    Down,              // \
    UpOrUnspecified,   // /?
    DownOrUnspecified, // \?
    Double,
    Triple,
    AromaticB,
    Any,     // ~
    Ring,    // @
    Default, // 無指定: 単結合または芳香族
    Not(Box<BondExpr>),
    And(Vec<BondExpr>),
    Or(Vec<BondExpr>),
}

#[derive(Debug, Clone, Default)]
pub struct SmartsPattern {
    pub atoms: Vec<AtomExpr>,
    /// 原子マップ番号 (`[C:2]` → Some(2))
    pub atom_maps: Vec<Option<u32>>,
    /// マップが `[C:?2]` の形か (分子側にマップがなくてもよい)
    pub optional_maps: Vec<bool>,
    pub bonds: Vec<(usize, usize, BondExpr)>,
    /// 原子が属する成分グループ (`(A).(B)` の括弧の番号)
    pub groups: Vec<Option<usize>>,
    /// 再帰 SMARTS の内部パターン
    pub(crate) recursives: Vec<SmartsPattern>,
    pub(crate) adj: Vec<Vec<(usize, usize)>>, // atom → [(相手, bond idx)]
    /// 原子 → 結合 idx (出現順。環閉じは数字の位置)
    pub(crate) neighbor_order: Vec<Vec<usize>>,
    /// 隣が 3 つの中心で、書かれていない H を並びの何番目に数えるか
    pub(crate) hydrogen_slot: Vec<usize>,
    /// 同じく孤立電子対
    pub(crate) lone_pair_slot: Vec<usize>,
    /// `/` `\` で書かれた二重結合の立体
    pub(crate) doubles: Vec<QueryDouble>,
    /// 仮想原子 → 候補の原子。候補のどれかと同じ原子に一致し、自分の式は見ない
    pub(crate) aliases: Vec<(usize, Vec<usize>)>,
    /// 式に `@` を含む原子 (再帰 SMARTS の中を除く)
    pub(crate) chiral: Vec<usize>,
}

/// 二重結合 `atoms[1]=atoms[2]` の立体。
#[derive(Debug, Clone)]
pub(crate) struct QueryDouble {
    /// (基準の隣, 端, 端, 基準の隣)
    pub atoms: [usize; 4],
    /// 2 つの基準の隣が同じ側か
    pub same_side: bool,
    /// 分子側に立体が書かれていなくてもよい (`/?`)
    pub optional: bool,
}

// ---------------------------------------------------------------------------
// パーサ
// ---------------------------------------------------------------------------

struct Parser<'a> {
    b: &'a [u8],
    pos: usize,
    recursives: Vec<SmartsPattern>,
}

pub fn parse_smarts(s: &str) -> Result<SmartsPattern, String> {
    let mut p = Parser {
        b: s.as_bytes(),
        pos: 0,
        recursives: Vec::new(),
    };
    let mut pat = p.parse_chain(true)?;
    if p.pos != p.b.len() {
        return Err(format!("unexpected char at {} in {s:?}", p.pos));
    }
    pat.recursives = p.recursives;
    Ok(pat)
}

impl<'a> Parser<'a> {
    fn peek(&self) -> Option<u8> {
        self.b.get(self.pos).copied()
    }

    fn err(&self, msg: &str) -> String {
        format!(
            "{msg} at {} in {:?}",
            self.pos,
            std::str::from_utf8(self.b).unwrap_or("")
        )
    }

    fn num(&mut self) -> Option<u32> {
        let start = self.pos;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
        }
        if self.pos == start {
            None
        } else {
            std::str::from_utf8(&self.b[start..self.pos])
                .ok()?
                .parse()
                .ok()
        }
    }

    /// 鎖 (分岐・環閉じ込み) をパースしてパターンを返す。成分のグループ化は最上位だけ。
    fn parse_chain(&mut self, top: bool) -> Result<SmartsPattern, String> {
        let mut atoms: Vec<AtomExpr> = Vec::new();
        let mut maps: Vec<Option<u32>> = Vec::new();
        let mut bonds: Vec<(usize, usize, BondExpr)> = Vec::new();
        let mut prev: Option<usize> = None;
        let mut stack: Vec<usize> = Vec::new();
        let mut pending: Option<BondExpr> = None;
        // 番号 → (原子, 結合, neighbor_order での位置)
        let mut ring_open: HashMap<u32, (usize, Option<BondExpr>, usize)> = HashMap::new();
        let mut neighbor_order: Vec<Vec<usize>> = Vec::new();
        let mut has_previous: Vec<bool> = Vec::new();
        let mut closures: Vec<usize> = Vec::new();
        let mut optional_maps = Vec::new();
        let mut groups: Vec<Option<usize>> = Vec::new();
        let mut group_count = 0;
        let mut in_group = false;

        loop {
            match self.peek() {
                None => break,
                Some(b')') if !stack.is_empty() => {
                    self.pos += 1;
                    prev = Some(stack.pop().expect("checked"));
                }
                Some(b')') if in_group => {
                    if prev.take().is_none() || pending.is_some() {
                        return Err(self.err("misplaced ')'"));
                    }
                    self.pos += 1;
                    in_group = false;
                    match self.peek() {
                        None => break,
                        Some(b'.') if self.pos + 1 < self.b.len() => self.pos += 1,
                        _ => return Err(self.err("expected '.' after a component group")),
                    }
                }
                Some(b'(') if top && prev.is_none() && !in_group => {
                    self.pos += 1;
                    in_group = true;
                    group_count += 1;
                }
                Some(b')') => break, // 再帰 SMARTS の終端 (呼び出し側が消費)
                Some(b'(') => {
                    self.pos += 1;
                    let p = prev.ok_or_else(|| self.err("branch without atom"))?;
                    stack.push(p);
                }
                Some(c @ (b'-' | b'=' | b'#' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\'))
                    if self.is_bond_context(c) =>
                {
                    if pending.is_some() {
                        return Err(self.err("duplicate bond expr"));
                    }
                    pending = Some(self.parse_bond_expr()?);
                }
                Some(b'.') => {
                    if prev.take().is_none() || pending.is_some() || !stack.is_empty() {
                        return Err(self.err("misplaced '.'"));
                    }
                    self.pos += 1;
                    if matches!(self.peek(), None | Some(b')')) {
                        return Err(self.err("empty component"));
                    }
                }
                Some(c @ (b'0'..=b'9' | b'%')) => {
                    // 環閉じ
                    let d = if c == b'%' {
                        let two = self.b.get(self.pos + 1..self.pos + 3);
                        let two = two.filter(|d| d.iter().all(u8::is_ascii_digit));
                        let two = two.ok_or_else(|| self.err("'%' needs two digits"))?;
                        self.pos += 3;
                        ((two[0] - b'0') * 10 + two[1] - b'0') as u32
                    } else {
                        self.pos += 1;
                        (c - b'0') as u32
                    };
                    let cur = prev.ok_or_else(|| self.err("ring digit without atom"))?;
                    closures[cur] += 1;
                    let bexpr = pending.take();
                    if let Some((open_atom, open_bond, slot)) = ring_open.remove(&d) {
                        // 閉じ側の `/` は閉じる原子から見た向きなので、結合の向きに直す
                        let bexpr = bexpr.map(|b| match b {
                            BondExpr::Up => BondExpr::Down,
                            BondExpr::Down => BondExpr::Up,
                            BondExpr::UpOrUnspecified => BondExpr::DownOrUnspecified,
                            BondExpr::DownOrUnspecified => BondExpr::UpOrUnspecified,
                            b => b,
                        });
                        let be = bexpr.or(open_bond).unwrap_or(BondExpr::Default);
                        neighbor_order[open_atom][slot] = bonds.len();
                        neighbor_order[cur].push(bonds.len());
                        bonds.push((open_atom, cur, be));
                    } else {
                        ring_open.insert(d, (cur, bexpr, neighbor_order[cur].len()));
                        neighbor_order[cur].push(usize::MAX); // 閉じたときに埋める
                    }
                }
                _ => {
                    let (expr, map, optional) = self.parse_atom()?;
                    let idx = atoms.len();
                    atoms.push(expr);
                    maps.push(map);
                    optional_maps.push(optional);
                    groups.push(in_group.then_some(group_count));
                    neighbor_order.push(Vec::new());
                    has_previous.push(prev.is_some());
                    closures.push(0);
                    if let Some(p) = prev {
                        neighbor_order[p].push(bonds.len());
                        neighbor_order[idx].push(bonds.len());
                        bonds.push((p, idx, pending.take().unwrap_or(BondExpr::Default)));
                    } else if pending.is_some() {
                        return Err(self.err("bond without preceding atom"));
                    }
                    prev = Some(idx);
                }
            }
        }
        if !ring_open.is_empty() {
            return Err(self.err("unclosed ring bond"));
        }
        if !stack.is_empty() || in_group {
            return Err(self.err("unclosed branch"));
        }
        if atoms.is_empty() {
            return Err(self.err("empty pattern"));
        }
        let slot = |(q, order): (usize, &Vec<usize>)| {
            let single = |b: &usize| !matches!(bonds[*b].2, BondExpr::Double);
            lone_pair_slot(closures[q], order.iter().all(single))
        };
        let lone_pair_slot = neighbor_order.iter().enumerate().map(slot).collect();
        let doubles = written_doubles(&bonds, &neighbor_order);
        Ok(SmartsPattern {
            atoms,
            atom_maps: maps,
            optional_maps,
            bonds,
            groups,
            neighbor_order,
            hydrogen_slot: has_previous.into_iter().map(usize::from).collect(),
            lone_pair_slot,
            doubles,
            ..Default::default() // recursives はトップレベルで設定
        }
        .indexed())
    }

    /// 現在位置の記号が結合表現か (原子の '!' 等と区別するための文脈判定)。
    /// 結合表現は原子の直後 (または閉じ括弧の直後) にだけ現れる。
    fn is_bond_context(&self, c: u8) -> bool {
        match c {
            b'-' | b'=' | b':' | b'~' | b'@' | b'/' | b'\\' => true,
            // '#' は結合 (三重) と #n (原子番号) の両方があるが、
            // ブラケット外の '#' は結合のみ
            b'#' => true,
            // '!' は結合否定 (!@ 等)。ブラケット外の ! は結合表現
            b'!' => true,
            _ => false,
        }
    }

    /// 結合表現 (論理込み)。
    fn parse_bond_expr(&mut self) -> Result<BondExpr, String> {
        // ; 低位 AND
        let mut semi: Vec<BondExpr> = vec![self.parse_bond_or()?];
        while self.peek() == Some(b';') {
            self.pos += 1;
            semi.push(self.parse_bond_or()?);
        }
        Ok(if semi.len() == 1 {
            semi.pop().expect("one")
        } else {
            BondExpr::And(semi)
        })
    }

    fn parse_bond_or(&mut self) -> Result<BondExpr, String> {
        let mut or: Vec<BondExpr> = vec![self.parse_bond_and()?];
        while self.peek() == Some(b',') {
            self.pos += 1;
            or.push(self.parse_bond_and()?);
        }
        Ok(if or.len() == 1 {
            or.pop().expect("one")
        } else {
            BondExpr::Or(or)
        })
    }

    fn parse_bond_and(&mut self) -> Result<BondExpr, String> {
        let mut and: Vec<BondExpr> = vec![self.parse_bond_factor()?];
        loop {
            match self.peek() {
                Some(b'&') => {
                    self.pos += 1;
                    and.push(self.parse_bond_factor()?);
                }
                // 隣接 = 暗黙 AND (例: `!@-`)
                Some(b'-' | b'=' | b'#' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\') => {
                    and.push(self.parse_bond_factor()?);
                }
                _ => break,
            }
        }
        Ok(if and.len() == 1 {
            and.pop().expect("one")
        } else {
            BondExpr::And(and)
        })
    }

    fn parse_bond_factor(&mut self) -> Result<BondExpr, String> {
        match self.peek() {
            Some(b'!') => {
                self.pos += 1;
                Ok(BondExpr::Not(Box::new(self.parse_bond_factor()?)))
            }
            Some(b'-') => {
                self.pos += 1;
                Ok(BondExpr::Single)
            }
            Some(c @ (b'/' | b'\\')) => {
                self.pos += 1;
                let optional = self.peek() == Some(b'?');
                self.pos += usize::from(optional);
                Ok(match (c, optional) {
                    (b'/', false) => BondExpr::Up,
                    (b'/', true) => BondExpr::UpOrUnspecified,
                    (_, false) => BondExpr::Down,
                    (_, true) => BondExpr::DownOrUnspecified,
                })
            }
            Some(b'=') => {
                self.pos += 1;
                Ok(BondExpr::Double)
            }
            Some(b'#') => {
                self.pos += 1;
                Ok(BondExpr::Triple)
            }
            Some(b':') => {
                self.pos += 1;
                Ok(BondExpr::AromaticB)
            }
            Some(b'~') => {
                self.pos += 1;
                Ok(BondExpr::Any)
            }
            Some(b'@') => {
                self.pos += 1;
                Ok(BondExpr::Ring)
            }
            _ => Err(self.err("expected bond primitive")),
        }
    }

    /// 原子 1 つ ([...] または裸の有機サブセット/a/A/*): (式, マップ, マップが `:?n` か)。
    fn parse_atom(&mut self) -> Result<(AtomExpr, Option<u32>, bool), String> {
        match self.peek() {
            Some(b'[') => {
                self.pos += 1;
                let expr = self.parse_atom_expr()?;
                // 原子マップ
                let mut optional = false;
                let map = if self.peek() == Some(b':') {
                    self.pos += 1;
                    optional = self.peek() == Some(b'?');
                    self.pos += usize::from(optional);
                    Some(self.num().ok_or_else(|| self.err("map number expected"))?)
                } else {
                    None
                };
                if self.peek() != Some(b']') {
                    return Err(self.err("expected ']'"));
                }
                self.pos += 1;
                Ok((expr, map, optional))
            }
            Some(b'*') => {
                self.pos += 1;
                Ok((AtomExpr::Any, None, false))
            }
            Some(b'a') => {
                self.pos += 1;
                Ok((AtomExpr::Aromatic, None, false))
            }
            Some(b'A') => {
                self.pos += 1;
                Ok((AtomExpr::Aliphatic, None, false))
            }
            _ => {
                // 裸の有機サブセット元素
                let e = self.parse_bare_element()?;
                Ok((e, None, false))
            }
        }
    }

    fn parse_bare_element(&mut self) -> Result<AtomExpr, String> {
        let rest = &self.b[self.pos..];
        let two = |s: &mut Self, n: u8| {
            s.pos += 2;
            AtomExpr::ElemAliphatic(n)
        };
        if rest.starts_with(b"Cl") {
            return Ok(two(self, 17));
        }
        if rest.starts_with(b"Br") {
            return Ok(two(self, 35));
        }
        let e = match rest.first() {
            Some(b'B') => AtomExpr::ElemAliphatic(5),
            Some(b'C') => AtomExpr::ElemAliphatic(6),
            Some(b'N') => AtomExpr::ElemAliphatic(7),
            Some(b'O') => AtomExpr::ElemAliphatic(8),
            Some(b'P') => AtomExpr::ElemAliphatic(15),
            Some(b'S') => AtomExpr::ElemAliphatic(16),
            Some(b'F') => AtomExpr::ElemAliphatic(9),
            Some(b'I') => AtomExpr::ElemAliphatic(53),
            Some(b'b') => AtomExpr::ElemAromatic(5),
            Some(b'c') => AtomExpr::ElemAromatic(6),
            Some(b'n') => AtomExpr::ElemAromatic(7),
            Some(b'o') => AtomExpr::ElemAromatic(8),
            Some(b'p') => AtomExpr::ElemAromatic(15),
            Some(b's') => AtomExpr::ElemAromatic(16),
            _ => return Err(self.err("expected atom")),
        };
        self.pos += 1;
        Ok(e)
    }

    /// ブラケット内の原子式 (マップ・']' の手前まで)。
    fn parse_atom_expr(&mut self) -> Result<AtomExpr, String> {
        // RDKit 互換: ブラケット式の先頭が 'H' なら水素原子 (#1) を意味する
        // ([H:4] はトーションライブラリで明示 H を指す)。
        // それ以外の位置の H は「総 H 数」プリミティブ
        if self.peek() == Some(b'H')
            && matches!(
                self.b.get(self.pos + 1),
                None | Some(b']' | b':' | b';' | b',' | b'&' | b'+' | b'-')
            )
        {
            self.pos += 1;
            let h = AtomExpr::AtomicNum(1);
            return match self.peek() {
                None | Some(b']' | b':') => Ok(h),
                Some(b'+' | b'-') => {
                    let charge = self.parse_atom_factor()?;
                    Ok(AtomExpr::And(vec![h, charge]))
                }
                Some(b'&' | b';') => {
                    self.pos += 1;
                    Ok(AtomExpr::And(vec![h, self.parse_atom_expr()?]))
                }
                _ => {
                    self.pos += 1;
                    Ok(AtomExpr::Or(vec![h, self.parse_atom_expr()?]))
                }
            };
        }
        // ; 低位 AND
        let mut semi = vec![self.parse_atom_or()?];
        while self.peek() == Some(b';') {
            self.pos += 1;
            semi.push(self.parse_atom_or()?);
        }
        Ok(if semi.len() == 1 {
            semi.pop().expect("one")
        } else {
            AtomExpr::And(semi)
        })
    }

    fn parse_atom_or(&mut self) -> Result<AtomExpr, String> {
        let mut or = vec![self.parse_atom_and()?];
        while self.peek() == Some(b',') {
            self.pos += 1;
            or.push(self.parse_atom_and()?);
        }
        Ok(if or.len() == 1 {
            or.pop().expect("one")
        } else {
            AtomExpr::Or(or)
        })
    }

    fn parse_atom_and(&mut self) -> Result<AtomExpr, String> {
        let mut and = vec![self.parse_atom_factor()?];
        loop {
            match self.peek() {
                Some(b'&') => {
                    self.pos += 1;
                    and.push(self.parse_atom_factor()?);
                }
                // 隣接 = 暗黙 AND。式の終端記号以外なら続きのプリミティブ
                Some(c) if c != b';' && c != b',' && c != b']' && c != b':' => {
                    and.push(self.parse_atom_factor()?);
                }
                _ => break,
            }
        }
        Ok(if and.len() == 1 {
            and.pop().expect("one")
        } else {
            AtomExpr::And(and)
        })
    }

    /// 個数つきプリミティブ。数字がなければ `default`。
    fn counted(&mut self, default: AtomExpr, make: fn(u8) -> AtomExpr) -> AtomExpr {
        self.pos += 1;
        self.num().map_or(default, |n| make(n.min(255) as u8))
    }

    fn parse_atom_factor(&mut self) -> Result<AtomExpr, String> {
        // 2 文字の元素は 1 文字のプリミティブより優先する (`Xe`, `Rh`, `As`, `Hg`, `se`)
        if let Some(two) = self.b.get(self.pos..self.pos + 2) {
            let two = std::str::from_utf8(two).unwrap_or("");
            let lower = |sym: &str| crate::elements::atomic_number(sym);
            let found = if two.as_bytes().first().is_some_and(u8::is_ascii_uppercase) {
                lower(two).map(AtomExpr::ElemAliphatic)
            } else {
                crate::elements::aromatic_symbol(two)
                    .and_then(lower)
                    .map(AtomExpr::ElemAromatic)
            };
            if let Some(e) = found {
                self.pos += 2;
                return Ok(e);
            }
        }
        match self.peek() {
            Some(b'0'..=b'9') => {
                let n = self.num().and_then(|n| u16::try_from(n).ok());
                let isotope = AtomExpr::Isotope(n.ok_or_else(|| self.err("bad isotope"))?);
                // `[2H]` の H は個数ではなく元素
                if self.peek() == Some(b'H')
                    && !self.b.get(self.pos + 1).is_some_and(u8::is_ascii_digit)
                {
                    self.pos += 1;
                    return Ok(AtomExpr::And(vec![isotope, AtomExpr::AtomicNum(1)]));
                }
                Ok(isotope)
            }
            Some(b'@') => {
                self.pos += 1;
                let clockwise = self.peek() == Some(b'@');
                self.pos += usize::from(clockwise);
                if matches!(
                    self.b.get(self.pos..self.pos + 2),
                    Some(b"TH" | b"AL" | b"SP" | b"TB" | b"OH")
                ) {
                    return Err(self.err("unsupported chirality class"));
                }
                if self.peek() == Some(b'?') {
                    self.pos += 1;
                    return Ok(AtomExpr::ChiralOrUnspecified(clockwise));
                }
                Ok(AtomExpr::Chiral(clockwise))
            }
            Some(b'D') => Ok(self.counted(AtomExpr::Degree(1), AtomExpr::Degree)),
            Some(b'v') => Ok(self.counted(AtomExpr::Valence(1), AtomExpr::Valence)),
            Some(b'h') => {
                let some = AtomExpr::Not(Box::new(AtomExpr::PlainH(0)));
                Ok(self.counted(some, AtomExpr::PlainH))
            }
            Some(b'!') => {
                self.pos += 1;
                Ok(AtomExpr::Not(Box::new(self.parse_atom_factor()?)))
            }
            Some(b'$') => {
                self.pos += 1;
                if self.peek() != Some(b'(') {
                    return Err(self.err("expected '(' after '$'"));
                }
                self.pos += 1;
                let inner = self.parse_chain(false)?;
                if self.peek() != Some(b')') {
                    return Err(self.err("expected ')' after recursive SMARTS"));
                }
                self.pos += 1;
                // 入れ子の $() は同じパーサを通るため self.recursives に
                // 正しい ID で登録済み。ここでは inner 自身を登録するだけでよい
                let id = self.recursives.len();
                self.recursives.push(inner);
                Ok(AtomExpr::Recursive(id))
            }
            Some(b'*') => {
                self.pos += 1;
                Ok(AtomExpr::Any)
            }
            Some(b'#') => {
                self.pos += 1;
                let n = self
                    .num()
                    .ok_or_else(|| self.err("atomic number expected"))?;
                Ok(AtomExpr::AtomicNum(n as u8))
            }
            Some(b'X') => {
                self.pos += 1;
                let n = self.num().unwrap_or(1);
                Ok(AtomExpr::TotalConn(n as u8))
            }
            Some(b'H') => {
                // H は「総 H 数」プリミティブ。ただし他のプリミティブが
                // 先行しない位置では水素元素 ([H:4] 等)
                self.pos += 1;
                match self.num() {
                    Some(n) => Ok(AtomExpr::TotalH(n as u8)),
                    None => Ok(AtomExpr::TotalH(1)),
                }
            }
            Some(b'x') => {
                self.pos += 1;
                match self.num() {
                    Some(n) => Ok(AtomExpr::RingBondCount(n as u8)),
                    None => Ok(AtomExpr::InRing),
                }
            }
            Some(b'r') => {
                self.pos += 1;
                match self.num() {
                    Some(n) => Ok(AtomExpr::InRingSize(n as u8)),
                    None => Ok(AtomExpr::InRing),
                }
            }
            Some(b'R') => {
                self.pos += 1;
                match self.num() {
                    Some(0) => Ok(AtomExpr::Not(Box::new(AtomExpr::InRing))),
                    Some(n) => Ok(AtomExpr::RingCount(n as u8)),
                    None => Ok(AtomExpr::InRing),
                }
            }
            Some(b'^') => {
                self.pos += 1;
                let n = self.num().ok_or_else(|| self.err("^ needs a digit"))?;
                Ok(AtomExpr::Hybridization(n as u8))
            }
            Some(b'+') => {
                self.pos += 1;
                let mut c = 1i8;
                while self.peek() == Some(b'+') {
                    self.pos += 1;
                    c += 1;
                }
                if let Some(n) = self.num() {
                    c = n as i8;
                }
                Ok(AtomExpr::Charge(c))
            }
            Some(b'-') => {
                self.pos += 1;
                let mut c = -1i8;
                while self.peek() == Some(b'-') {
                    self.pos += 1;
                    c -= 1;
                }
                if let Some(n) = self.num() {
                    c = -(n as i8);
                }
                Ok(AtomExpr::Charge(c))
            }
            Some(b'a') => {
                self.pos += 1;
                Ok(AtomExpr::Aromatic)
            }
            Some(b'A') => {
                self.pos += 1;
                Ok(AtomExpr::Aliphatic)
            }
            Some(c) if c.is_ascii_uppercase() => {
                // 1 文字の元素。2 文字の元素と H は上で処理済み
                let n = crate::elements::atomic_number(&(c as char).to_string())
                    .ok_or_else(|| self.err("unknown element"))?;
                self.pos += 1;
                Ok(AtomExpr::ElemAliphatic(n))
            }
            Some(c) if c.is_ascii_lowercase() => {
                let n = match c {
                    b'b' => 5,
                    b'c' => 6,
                    b'n' => 7,
                    b'o' => 8,
                    b'p' => 15,
                    b's' => 16,
                    _ => return Err(self.err("unknown aromatic element")),
                };
                self.pos += 1;
                Ok(AtomExpr::ElemAromatic(n))
            }
            _ => Err(self.err("expected atom primitive")),
        }
    }
}

/// 結合の `/` `\` から、二重結合の立体を読み取る。
fn written_doubles(
    bonds: &[(usize, usize, BondExpr)],
    neighbor_order: &[Vec<usize>],
) -> Vec<QueryDouble> {
    // (隣, `/` の側か, `?` 付きか)
    let side_of = |x: usize, double: usize| {
        neighbor_order[x].iter().find_map(|&b| {
            let (p, q, ref e) = bonds[b];
            let (up, optional) = match e {
                BondExpr::Up => (true, false),
                BondExpr::Down => (false, false),
                BondExpr::UpOrUnspecified => (true, true),
                BondExpr::DownOrUnspecified => (false, true),
                _ => return None,
            };
            (b != double).then_some((p + q - x, up ^ (q == x), optional))
        })
    };
    let doubles = bonds.iter().enumerate();
    doubles
        .filter(|(_, b)| matches!(b.2, BondExpr::Double))
        .filter_map(|(bi, &(j, k, _))| {
            let ((i, u, x), (l, v, y)) = (side_of(j, bi)?, side_of(k, bi)?);
            Some(QueryDouble {
                atoms: [i, j, k, l],
                same_side: u == v,
                optional: x || y,
            })
        })
        .collect()
}

impl SmartsPattern {
    /// 原子と結合から決まる索引を作る。それらを変えたら呼び直す。
    pub(crate) fn indexed(mut self) -> Self {
        self.adj = vec![Vec::new(); self.atoms.len()];
        for (ei, &(a, b, _)) in self.bonds.iter().enumerate() {
            self.adj[a].push((b, ei));
            self.adj[b].push((a, ei));
        }
        let chiral = |&q: &usize| contains_chirality(&self.atoms[q]);
        self.chiral = (0..self.atoms.len()).filter(chiral).collect();
        self
    }

    /// `r<n>` を Daylight / RDKit と同じ「最小の環が n 員環」に読み替える。
    ///
    /// [`parse_smarts`] の `r<n>` は「n 員環のどれかに属する」で、トーション
    /// ライブラリがこの意味に依存しているため、必要な側で読み替える。
    pub fn with_smallest_ring_sizes(mut self) -> Self {
        fn convert(e: &mut AtomExpr) {
            match e {
                AtomExpr::InRingSize(n) => *e = AtomExpr::SmallestRing(*n),
                AtomExpr::Not(x) => convert(x),
                AtomExpr::And(v) | AtomExpr::Or(v) => v.iter_mut().for_each(convert),
                _ => {}
            }
        }
        let nested = self.recursives.iter_mut().flat_map(|r| &mut r.atoms);
        self.atoms.iter_mut().chain(nested).for_each(convert);
        self
    }
}

pub(crate) fn contains_chirality(e: &AtomExpr) -> bool {
    match e {
        AtomExpr::Chiral(_) | AtomExpr::ChiralOrUnspecified(_) => true,
        AtomExpr::Not(x) => contains_chirality(x),
        AtomExpr::And(v) | AtomExpr::Or(v) => v.iter().any(contains_chirality),
        _ => false,
    }
}

// ---------------------------------------------------------------------------
// マッチャ
// ---------------------------------------------------------------------------

/// 分子側の前処理済みビュー (SMARTS 評価に必要な原子性質)。
pub struct MolView {
    pub n: usize,
    atomic_num: Vec<u8>,
    aromatic: Vec<bool>,
    charge: Vec<i8>,
    degree: Vec<u8>,
    total_h: Vec<u8>,
    plain_h: Vec<u8>,
    valence: Vec<u8>,
    isotope: Vec<Option<u16>>,
    ring_bond_count: Vec<u8>,
    ring_count: Vec<u8>,
    ring_sizes: Vec<Vec<u8>>,
    hyb: Vec<u8>,                     // 1/2/3
    adj: Vec<Vec<(usize, u8, bool)>>, // (相手, 次数クラス 0単/1芳香/2二重/3三重, 環内か)
    component: Vec<usize>,
}

/// RDKit 互換の混成 (SMARTS `^n` 用): 立体数 = 結合数 + 孤立電子対。
/// チオカルボニル S は sp2、スルホキシド/スルホン S は sp3 になる
/// (配座生成用の perceive_hybridization とは目的が異なる別実装)。
fn rdkit_like_hybridization(g: &MoleculeGraph, i: usize) -> u8 {
    let a = &g.atoms[i];
    if a.is_aromatic {
        return 2;
    }
    let outer: i32 = match a.atomic_num {
        1 => 1,
        5 => 3,
        6 | 14 => 4,
        7 | 15 | 33 | 51 | 83 => 5,
        8 | 16 | 34 | 52 => 6,
        9 | 17 | 35 | 53 => 7,
        _ => return 3,
    };
    let mut order_sum = 0.0f64;
    let mut degree = 0i32;
    for b in &g.bonds {
        if b.begin_idx == i || b.end_idx == i {
            order_sum += b.bond_order;
            degree += 1;
        }
    }
    let lone_pairs = ((outer - a.formal_charge as i32 - order_sum.round() as i32) / 2).max(0);
    match degree + lone_pairs {
        0..=2 => 1, // sp
        3 => 2,     // sp2
        _ => 3,     // sp3 以上
    }
}

fn order_class(order: f64) -> u8 {
    if order == 1.5 {
        1
    } else if order == 2.0 {
        2
    } else if order == 3.0 {
        3
    } else {
        0
    }
}

impl MolView {
    pub fn build(g: &MoleculeGraph) -> MolView {
        let n = g.atoms.len();
        // 環結合の判定 (対称化 SSSR の辺)
        let mut ring_bond: HashMap<(usize, usize), bool> = HashMap::new();
        let mut ring_count = vec![0u8; n];
        let mut ring_sizes: Vec<Vec<u8>> = vec![Vec::new(); n];
        for ring in &g.ring_atom_sets {
            for (t, &a) in ring.iter().enumerate() {
                ring_count[a] = ring_count[a].saturating_add(1);
                if !ring_sizes[a].contains(&(ring.len() as u8)) {
                    ring_sizes[a].push(ring.len() as u8);
                }
                let b = ring[(t + 1) % ring.len()];
                ring_bond.insert((a.min(b), a.max(b)), true);
            }
        }
        let mut adj: Vec<Vec<(usize, u8, bool)>> = vec![Vec::new(); n];
        let mut ring_bond_count = vec![0u8; n];
        for b in &g.bonds {
            let (i, j) = (b.begin_idx, b.end_idx);
            let in_ring = ring_bond.contains_key(&(i.min(j), i.max(j)));
            let oc = order_class(b.bond_order);
            adj[i].push((j, oc, in_ring));
            adj[j].push((i, oc, in_ring));
            if in_ring {
                ring_bond_count[i] += 1;
                ring_bond_count[j] += 1;
            }
        }

        let total_h: Vec<u8> = (0..n)
            .map(|i| {
                g.adjacency[i]
                    .iter()
                    .filter(|&&x| g.atoms[x].symbol == "H")
                    .count() as u8
            })
            .collect();
        let mut valence = vec![0.0; n];
        for (b, order) in g.bonds.iter().zip(&g.kekule_bond_orders) {
            valence[b.begin_idx] += order;
            valence[b.end_idx] += order;
        }
        let valence = valence.into_iter().map(|v: f64| v.round() as u8).collect();
        let mut isotope = vec![None; n];
        for (a, gi) in g.parsed.atoms.iter().zip(&g.parser_to_graph) {
            if let Some(gi) = gi {
                isotope[*gi] = a.isotope;
            }
        }
        let plain = |&&x: &&usize| g.atoms[x].symbol == "H" && isotope[x].is_none();
        let plain_h: Vec<u8> = (0..n)
            .map(|i| g.adjacency[i].iter().filter(plain).count() as u8)
            .collect();
        let mut component = vec![usize::MAX; n];
        for start in 0..n {
            let mut stack = vec![start];
            while let Some(x) = stack.pop() {
                if component[x] == usize::MAX {
                    component[x] = start;
                    stack.extend(&g.adjacency[x]);
                }
            }
        }
        MolView {
            n,
            component,
            atomic_num: (0..n).map(|i| g.atoms[i].atomic_num).collect(),
            aromatic: (0..n).map(|i| g.atoms[i].is_aromatic).collect(),
            charge: (0..n).map(|i| g.atoms[i].formal_charge).collect(),
            degree: (0..n).map(|i| g.adjacency[i].len() as u8).collect(),
            total_h,
            plain_h,
            valence,
            isotope,
            ring_bond_count,
            ring_count,
            ring_sizes,
            hyb: (0..n).map(|i| rdkit_like_hybridization(g, i)).collect(),
            adj,
        }
    }
}

/// 照合の相手と条件。
#[derive(Clone, Copy)]
struct Env<'a> {
    view: &'a MolView,
    recursives: &'a [SmartsPattern],
    /// 分子に書かれた立体。None なら立体を無視する
    stereo: Option<&'a WrittenStereo>,
    /// (クエリ原子, 分子の原子) の組を許すか
    allowed: Option<&'a dyn Fn(usize, usize) -> bool>,
}

/// 一致のもとでの中心の向き。
#[derive(Clone, Copy, PartialEq)]
enum Handedness {
    /// 立体はあるが、クエリの隣が足りず向きを比べられない
    Undefined,
    /// 分子側に立体が書かれていない
    Unspecified,
    Clockwise(bool),
}

/// 式の真偽。向き (`hand`) がまだ分からず決まらなければ None。
fn evaluate(e: &AtomExpr, env: &Env, t: usize, hand: Option<Handedness>) -> Option<bool> {
    let view = env.view;
    Some(match e {
        AtomExpr::Any => true,
        AtomExpr::Aromatic => view.aromatic[t],
        AtomExpr::Aliphatic => !view.aromatic[t],
        AtomExpr::AtomicNum(n) => view.atomic_num[t] == *n,
        AtomExpr::ElemAliphatic(n) => view.atomic_num[t] == *n && !view.aromatic[t],
        AtomExpr::ElemAromatic(n) => view.atomic_num[t] == *n && view.aromatic[t],
        AtomExpr::TotalConn(n) => view.degree[t] == *n,
        AtomExpr::TotalH(n) => view.total_h[t] == *n,
        AtomExpr::RingBondCount(n) => view.ring_bond_count[t] == *n,
        AtomExpr::InRingSize(n) => view.ring_sizes[t].contains(n),
        AtomExpr::SmallestRing(n) => view.ring_sizes[t].iter().min() == Some(n),
        AtomExpr::PlainH(n) => view.plain_h[t] == *n,
        AtomExpr::InRing => view.ring_count[t] > 0,
        AtomExpr::RingCount(n) => view.ring_count[t] == *n,
        AtomExpr::Hybridization(n) => view.hyb[t] == *n,
        AtomExpr::Charge(c) => view.charge[t] == *c,
        AtomExpr::Degree(n) => view.degree[t] - view.plain_h[t] == *n,
        AtomExpr::Valence(n) => view.valence[t] == *n,
        AtomExpr::Isotope(n) => view.isotope[t].unwrap_or(0) == *n,
        AtomExpr::Unsaturated => view.adj[t].iter().any(|&(_, oc, _)| oc != 0),
        AtomExpr::Chiral(cw) => match hand? {
            Handedness::Undefined => true,
            h => h == Handedness::Clockwise(*cw),
        },
        AtomExpr::ChiralOrUnspecified(cw) => hand? != Handedness::Clockwise(!cw),
        AtomExpr::Recursive(id) => rooted_match(env, &env.recursives[*id], t),
        AtomExpr::Not(inner) => !evaluate(inner, env, t, hand)?,
        AtomExpr::And(v) => return all_true(v, true, |x| evaluate(x, env, t, hand)),
        AtomExpr::Or(v) => return all_true(v, false, |x| evaluate(x, env, t, hand)),
    })
}

/// `and` なら全部真か、そうでなければ 1 つでも真か (未定を含む 3 値)。
fn all_true(v: &[AtomExpr], and: bool, f: impl Fn(&AtomExpr) -> Option<bool>) -> Option<bool> {
    let mut known = true;
    for x in v {
        match f(x) {
            Some(b) if b != and => return Some(!and),
            Some(_) => {}
            None => known = false,
        }
    }
    known.then_some(and)
}

fn bond_matches(e: &BondExpr, oc: u8, in_ring: bool) -> bool {
    match e {
        BondExpr::Single
        | BondExpr::Up
        | BondExpr::Down
        | BondExpr::UpOrUnspecified
        | BondExpr::DownOrUnspecified => oc == 0,
        BondExpr::Double => oc == 2,
        BondExpr::Triple => oc == 3,
        BondExpr::AromaticB => oc == 1,
        BondExpr::Any => true,
        BondExpr::Ring => in_ring,
        BondExpr::Default => oc == 0 || oc == 1,
        BondExpr::Not(inner) => !bond_matches(inner, oc, in_ring),
        BondExpr::And(v) => v.iter().all(|x| bond_matches(x, oc, in_ring)),
        BondExpr::Or(v) => v.iter().any(|x| bond_matches(x, oc, in_ring)),
    }
}

/// 原子ごとの、属する断片の順位 (小さいほど先に探す): 仮想原子を含まないもの、原子の多いもの。
fn fragment_ranks(pat: &SmartsPattern) -> Vec<(bool, std::cmp::Reverse<usize>)> {
    let n = pat.atoms.len();
    let mut rank = vec![Default::default(); n];
    let mut seen = vec![false; n];
    for start in 0..n {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut fragment = vec![start];
        let mut next = 0;
        while let Some(&i) = fragment.get(next) {
            next += 1;
            for &(j, _) in &pat.adj[i] {
                if !std::mem::replace(&mut seen[j], true) {
                    fragment.push(j);
                }
            }
        }
        let floating = fragment
            .iter()
            .any(|i| pat.aliases.iter().any(|a| a.0 == *i));
        for &i in &fragment {
            rank[i] = (floating, std::cmp::Reverse(fragment.len()));
        }
    }
    rank
}

/// VF2 バックトラッキングの共通部。root が Some なら
/// クエリ原子 0 をその原子に固定する (再帰 SMARTS 用)。
fn backtrack_all(
    env: &Env,
    pat: &SmartsPattern,
    root: Option<usize>,
    first_only: bool,
    results: &mut Vec<Vec<usize>>,
) {
    let view = env.view;
    let nq = pat.atoms.len();
    // 探索順: 既出隣接優先。仮想原子は候補がすべて決まってから
    let alias = |i: usize| pat.aliases.iter().find(|a| a.0 == i).map(|a| &a.1);
    let mut order = Vec::with_capacity(nq);
    let mut placed = vec![false; nq];
    // 仮想原子があれば、それを含まない大きい断片から始める。置換基のほうから始めると、
    // 骨格のどこに付くかを確かめるのが最後になり、組み合わせが膨らむ
    let rank = if pat.aliases.is_empty() {
        Vec::new()
    } else {
        fragment_ranks(pat)
    };
    let rank = |i: usize| rank.get(i).copied().unwrap_or_default();
    let first = (0..nq)
        .filter(|&i| alias(i).is_none())
        .min_by_key(|&i| rank(i));
    let first = first.unwrap_or(0);
    order.push(first);
    placed[first] = true;
    while order.len() < nq {
        let ready =
            |&i: &usize| !placed[i] && alias(i).is_none_or(|ends| ends.iter().all(|&e| placed[e]));
        let next = (0..nq)
            .filter(ready)
            .find(|&i| alias(i).is_some() || pat.adj[i].iter().any(|&(j, _)| placed[j]))
            .or_else(|| (0..nq).filter(ready).min_by_key(|&i| rank(i)))
            .expect("aliases do not refer to aliases");
        placed[next] = true;
        order.push(next);
    }

    const MAX_MATCHES: usize = 100_000;
    let mut mapping = vec![usize::MAX; nq];
    let mut used = vec![false; view.n];

    #[allow(clippy::too_many_arguments)]
    fn rec(
        depth: usize,
        order: &[usize],
        env: &Env,
        pat: &SmartsPattern,
        root: Option<usize>,
        first_only: bool,
        mapping: &mut [usize],
        used: &mut [bool],
        results: &mut Vec<Vec<usize>>,
    ) -> bool {
        if results.len() >= MAX_MATCHES {
            return true;
        }
        let view = env.view;
        if depth == order.len() {
            if env
                .stereo
                .is_some_and(|w| !stereo_matches(env, w, pat, mapping))
            {
                return false;
            }
            results.push(mapping.to_vec());
            return first_only;
        }
        let qi = order[depth];
        let alias = pat.aliases.iter().find(|a| a.0 == qi).map(|a| &a.1);
        let candidates: Vec<usize> = if let Some(ends) = alias {
            // クエリですでに結合している候補には、もう 1 本は付けられない
            let bonded = |e: usize| {
                let mut around = pat.adj[qi].iter();
                around.any(|&(s, _)| pat.adj[s].iter().any(|&(x, _)| x == e))
            };
            let free = ends.iter().filter(|&&e| !bonded(e));
            free.map(|&e| mapping[e]).collect()
        } else if depth == 0 {
            match root {
                Some(r) => vec![r],
                None => (0..view.n).collect(),
            }
        } else {
            let anchor = pat.adj[qi]
                .iter()
                .find(|&&(j, _)| mapping[j] != usize::MAX)
                .map(|&(j, _)| mapping[j]);
            match anchor {
                Some(ta) => view.adj[ta].iter().map(|&(v, _, _)| v).collect(),
                None => (0..view.n).collect(),
            }
        };
        'cand: for ti in candidates {
            if alias.is_none()
                && (used[ti]
                    || env.allowed.is_some_and(|f| !f(qi, ti))
                    || evaluate(&pat.atoms[qi], env, ti, None) == Some(false)
                    || !group_matches(view, pat, mapping, qi, ti))
            {
                continue;
            }
            for &(qj, ei) in &pat.adj[qi] {
                let tj = mapping[qj];
                if tj == usize::MAX {
                    continue;
                }
                let Some(&(_, oc, in_ring)) = view.adj[ti].iter().find(|&&(v, _, _)| v == tj)
                else {
                    continue 'cand;
                };
                if !bond_matches(&pat.bonds[ei].2, oc, in_ring) {
                    continue 'cand;
                }
            }
            mapping[qi] = ti;
            used[ti] = true;
            let stop = rec(
                depth + 1,
                order,
                env,
                pat,
                root,
                first_only,
                mapping,
                used,
                results,
            );
            mapping[qi] = usize::MAX;
            used[ti] = alias.is_some(); // 仮想原子の相手は候補が使っている
            if stop {
                return true;
            }
        }
        false
    }
    rec(
        0,
        &order,
        env,
        pat,
        root,
        first_only,
        &mut mapping,
        &mut used,
        results,
    );
}

/// `(A).(B)` の条件: 同じグループは同じ成分、違うグループは違う成分。
fn group_matches(
    view: &MolView,
    pat: &SmartsPattern,
    mapping: &[usize],
    qi: usize,
    ti: usize,
) -> bool {
    let Some(group) = pat.groups[qi] else {
        return true;
    };
    mapping.iter().zip(&pat.groups).all(|(&t, other)| {
        let Some(other) = other.filter(|_| t != usize::MAX) else {
            return true;
        };
        (other == group) == (view.component[t] == view.component[ti])
    })
}

/// 再帰 SMARTS の根付き判定。
fn rooted_match(env: &Env, pat: &SmartsPattern, root: usize) -> bool {
    let env = Env {
        allowed: None,
        ..*env
    };
    let mut results = Vec::new();
    backtrack_all(&env, pat, Some(root), true, &mut results);
    !results.is_empty()
}

/// 全マッチ列挙 (uniquify なし)。タプルはクエリ原子順。
pub fn smarts_matches(view: &MolView, pat: &SmartsPattern) -> Vec<Vec<usize>> {
    let env = Env {
        view,
        recursives: &pat.recursives,
        stereo: None,
        allowed: None,
    };
    let mut results = Vec::new();
    backtrack_all(&env, pat, None, false, &mut results);
    results
}

/// 3 配位の中心の孤立電子対を、SMILES の並びの何番目に数えるか。
///
/// H と違い、中心が先頭に書かれていても 1 つ目の隣の次に数える。環閉じが 1 つで
/// 多重結合のない中心だけ例外で先頭になる ([`crate::stereo`] と同じ RDKit の規則)。
pub(crate) fn lone_pair_slot(closures: usize, saturated: bool) -> usize {
    usize::from(!(closures == 1 && saturated))
}

/// [`smarts_matches`] のうち、`@` / `@@` と `/` `\` が表す立体も一致するもの。
///
/// 分子側に立体が書かれていなければ、立体を指定したクエリには一致しない。
pub fn smarts_matches_with_stereo(g: &MoleculeGraph, pat: &SmartsPattern) -> Vec<Vec<usize>> {
    restricted_matches(g, pat, &|_, _| true)
}

/// [`smarts_matches_with_stereo`] のうち、(クエリ原子, 分子の原子) の組がすべて
/// `allowed` を満たすもの。
pub(crate) fn restricted_matches(
    g: &MoleculeGraph,
    pat: &SmartsPattern,
    allowed: &dyn Fn(usize, usize) -> bool,
) -> Vec<Vec<usize>> {
    let env = Env {
        view: &MolView::build(g),
        recursives: &pat.recursives,
        stereo: Some(&crate::stereo::written_stereo(g)),
        allowed: Some(allowed),
    };
    let mut results = Vec::new();
    backtrack_all(&env, pat, None, false, &mut results);
    results
}

/// 全原子が決まった一致 `m` で、立体の条件が成り立つか。
fn stereo_matches(env: &Env, written: &WrittenStereo, pat: &SmartsPattern, m: &[usize]) -> bool {
    pat.chiral.iter().all(|&q| {
        let hand = handedness(written, pat, m, q);
        evaluate(&pat.atoms[q], env, m[q], Some(hand)) == Some(true)
    }) && pat.doubles.iter().all(|d| {
        let [i, j, k, l] = d.atoms.map(|q| m[q]);
        let found = written.bonds.iter().find_map(|&([wi, wj, wk, wl], w)| {
            let (wi, wl) = match (wj, wk) {
                _ if (wj, wk) == (j, k) => (wi, wl),
                _ if (wk, wj) == (j, k) => (wl, wi),
                _ => return None,
            };
            Some(w ^ (wi != i) ^ (wl != l))
        });
        found.map_or(d.optional, |same| same == d.same_side)
    })
}

/// 一致 `m` のもとで、クエリの並びから見た中心 `q` の向き。
fn handedness(written: &WrittenStereo, pat: &SmartsPattern, m: &[usize], q: usize) -> Handedness {
    let mut around: Vec<usize> = pat.neighbor_order[q]
        .iter()
        .map(|&b| m[pat.bonds[b].0 + pat.bonds[b].1 - q])
        .collect();
    let Some((_, points, positive)) = written.centers.iter().find(|c| c.0 == m[q]) else {
        return Handedness::Unspecified;
    };
    if around.len() < 3 {
        return Handedness::Undefined;
    }
    if around.len() == 3 {
        let Some(&rest) = points.iter().find(|p| !around.contains(p)) else {
            return Handedness::Unspecified;
        };
        let slot = if rest != m[q] {
            pat.hydrogen_slot[q]
        } else {
            pat.lone_pair_slot[q]
        };
        around.insert(slot, rest);
    }
    let places = around.iter().map(|a| points.iter().position(|p| p == a));
    let Some(perm) = places.collect::<Option<Vec<usize>>>() else {
        return Handedness::Unspecified;
    };
    let inversions = (0..perm.len())
        .flat_map(|i| (0..i).map(move |j| (j, i)))
        .filter(|&(j, i)| perm[j] > perm[i])
        .count();
    Handedness::Clockwise(*positive == (inversions % 2 == 1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_molecule_graph;

    fn matches(target: &str, smarts: &str) -> Vec<Vec<usize>> {
        let g = build_molecule_graph(target).expect("target");
        let view = MolView::build(&g);
        let pat = parse_smarts(smarts).expect("smarts");
        smarts_matches(&view, &pat)
    }

    #[test]
    fn primitives() {
        // X4H2: メチレン炭素
        assert_eq!(matches("CCC", "[CX4H2]").len(), 1);
        // H 数
        assert_eq!(matches("CC(C)C", "[CX4H1]").len(), 1);
        // 環サイズ r
        assert_eq!(matches("C1CC1CCC1CCCC1", "[C&r3]").len(), 3);
        assert_eq!(matches("C1CC1CCC1CCCC1", "[C&r5]").len(), 5);
        // 環結合数 x0
        assert_eq!(matches("c1ccccc1C", "[CX4x0]").len(), 1);
        // 混成 ^2
        assert_eq!(matches("CC=CC", "[C^2]").len(), 2);
        // 電荷
        assert_eq!(matches("CC(=O)[O-]", "[O-]").len(), 1);
        // 論理: OR と NOT
        assert_eq!(matches("CCO", "[C,O]").len(), 3);
        assert_eq!(matches("CCO", "[!#1;!O]").len(), 2);
        // 芳香族 a / 脂肪族 A
        assert_eq!(matches("c1ccccc1C", "[a]").len(), 6);
        assert_eq!(matches("c1ccccc1C", "[A]").len(), 1 + 5 + 3); // C + H×8
                                                                  // D / v / h / x / 同位体 / 1・2 文字の元素
        assert_eq!(matches("CC(C)C", "[D3]").len(), 1);
        assert_eq!(matches("CC(C)C", "[CD]").len(), 3);
        assert_eq!(matches("CS(=O)(=O)C", "[v6]").len(), 1);
        assert_eq!(matches("CN(C)C", "[#7,#6;h]").len(), 3);
        assert_eq!(matches("C1CC1C", "[x]").len(), 3);
        assert_eq!(matches("[13CH3]C", "[13C]").len(), 1);
        assert_eq!(matches("[2H]C", "[2H]C").len(), 1);
        assert_eq!(matches("[Xe].[Rh].[U]", "[Xe].[Rh].[U]").len(), 1);
        assert_eq!(matches("c1cc[se]c1", "[se]").len(), 1);
        assert_eq!(matches("[H+].O", "[H+]").len(), 1);
        assert_eq!(matches("CO", "[H,O]").len(), 5);
        assert_eq!(matches("C1CC1", "C%12CC%12").len(), 6);
        for s in [
            "C.",
            ".C",
            "C%1C",
            "[C@TH1]",
            "(C)C",
            "(C.C",
            "[$((C).C)]",
            "[Q]",
            "C1CC",
        ] {
            assert!(parse_smarts(s).is_err(), "{s}");
        }
    }

    #[test]
    fn component_groups() {
        // Daylight の理論マニュアルの表
        for (smarts, target, hit) in [
            ("C.C", "CCCC", true),
            ("(C.C)", "CCCC", true),
            ("(C).(C)", "CCCC", false),
            ("(C).(C)", "CCCC.CCCC", true),
            ("(C).C", "CCCC", true),
            ("(C).(C).C", "CCCC.CCCC", true),
            ("(C(C)C).(C1CC1)", "CC(C)C1CC1", false),
        ] {
            assert_eq!(
                !matches(target, smarts).is_empty(),
                hit,
                "{smarts} {target}"
            );
        }
    }

    #[test]
    fn stereo_in_expressions() {
        let n = |target: &str, smarts: &str| {
            let g = build_molecule_graph(target).expect("target");
            let pat = parse_smarts(smarts).expect("smarts");
            smarts_matches_with_stereo(&g, &pat).len()
        };
        let (r, s, u) = ("F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I", "FC(Cl)(Br)I");
        let all = |q: &str| (n(r, q), n(s, q), n(u, q));
        assert_eq!(all("F[C@](Cl)(Br)I"), (1, 0, 0));
        assert_eq!(all("F[C@?](Cl)(Br)I"), (1, 0, 1));
        assert_eq!(all("F[C;!@](Cl)(Br)I"), (0, 1, 1));
        assert_eq!(all("F[C@,C@@](Cl)(Br)I"), (1, 1, 0));
        assert_eq!(all("[$([C@](F)(Cl)(Br)I)]"), all("[C@](F)(Cl)(Br)I"));
        assert_eq!(all("[$(F[C@](Cl)(Br)I)]"), (1, 0, 0));
        let (e, z, u) = ("F/C=C/F", "F/C=C\\F", "FC=CF");
        let all = |q: &str| (n(e, q), n(z, q), n(u, q));
        assert_eq!(all("F/C=C/F"), (2, 0, 0));
        assert_eq!(all("F/?C=C/F"), (2, 0, 2));
        assert_eq!(all("[$(F/C=C/F)]"), (2, 0, 0));
    }

    #[test]
    fn stereo() {
        let n = |target: &str, smarts: &str| {
            let g = build_molecule_graph(target).expect("target");
            smarts_matches_with_stereo(&g, &parse_smarts(smarts).expect("smarts")).len()
        };
        // 同じ中心の書き方を変えても一致し、鏡像と立体のない分子には一致しない
        let l_ala = ["N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O", "[C@@H](C)(N)C(=O)O"];
        for q in [
            "N[C@@H](C)C(=O)O",
            "C[C@H](N)C(=O)O",
            "[C@H](N)(C)C=O",
            "O=C[C@H](C)N",
        ] {
            for t in l_ala {
                assert_eq!(n(t, q), 1, "{q} {t}");
            }
            assert_eq!(n("N[C@H](C)C(=O)O", q), 0, "{q}");
            assert_eq!(n("NC(C)C(=O)O", q), 0, "{q}");
        }
        assert_eq!(n("N[C@H](C)C(=O)O", "NC(C)C=O"), 1);
        // 環閉じ
        assert_eq!(n("C[C@H]1CCCO1", "C[C@H]1CCCO1"), 1);
        assert_eq!(n("C[C@H]1CCCO1", "O1[C@@H](C)CCC1"), 1);
        assert_eq!(n("C[C@H]1CCCO1", "C[C@@H]1CCCO1"), 0);
        // 孤立電子対は中心が先頭でも 1 つ目の隣の次に数える
        assert_eq!(n("C[S@](=O)CC", "[S@](C)(=O)CC"), 1);
        assert_eq!(n("C[S@](=O)CC", "[S@@](C)(=O)CC"), 0);
        // 二重結合
        assert_eq!(n("F/C=C/Cl", "F/C=C/Cl"), 1);
        assert_eq!(n("F/C=C/Cl", "F\\C=C\\Cl"), 1);
        assert_eq!(n("F/C=C\\Cl", "F/C=C/Cl"), 0);
        assert_eq!(n("FC=CCl", "F/C=C/Cl"), 0);
        assert_eq!(n("F/C(Br)=C/Cl", "Br/C=C\\Cl"), 1);
        assert_eq!(n("FC=CCl", "FC=CCl"), 1);
    }

    #[test]
    fn bonds_and_ring_bonds() {
        // !@;- : 環外単結合
        assert_eq!(matches("c1ccccc1c1ccccc1", "[c]!@;-[c]").len(), 2); // 両向き
        assert_eq!(matches("c1ccccc1", "[c]!@;-[c]").len(), 0);
        // ~ 任意
        assert_eq!(matches("C=C", "[C]~[C]").len(), 2);
        // @ 環内
        assert_eq!(matches("C1CC1C", "[C]@[C]").len(), 6);
    }

    #[test]
    fn recursive_smarts() {
        // カルボニル炭素に隣接する O
        let m = matches("CC(=O)OC", "[$(C=O)][O]");
        assert_eq!(m.len(), 1);
        // ネスト再帰
        let m = matches("NC(=O)NC", "[$([C](=O)[$([NX3H2])])]");
        assert_eq!(m.len(), 1);
        // 否定つき再帰
        let m = matches("CC(=O)C", "[CX4;!$(C=O)]");
        assert_eq!(m.len(), 2);
    }

    #[test]
    fn atom_maps_and_h_atom() {
        let pat = parse_smarts("[O:1]=[C:2]!@;-[NX3H1:3][!#1:4]").expect("parses");
        assert_eq!(pat.atom_maps[0], Some(1));
        assert_eq!(pat.atom_maps[3], Some(4));
        // N-メチルアセトアミド: O=C-N-C
        let m = matches("CC(=O)NC", "[O:1]=[C:2]!@;-[NX3H1:3][!#1:4]");
        assert_eq!(m.len(), 1);
        // [H:4] は明示 H にマッチ
        let m = matches("CC(=O)NC", "[O:1]=[C:2]!@;-[NX3H1:3][H:4]");
        assert_eq!(m.len(), 1);
    }
}
