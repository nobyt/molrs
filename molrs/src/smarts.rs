//! SMARTS のパーサとマッチャ (C10 / RDKIT_RUST_PLAN.md R2.1 の前倒し)。
//!
//! ETKDG トーションライブラリ (365 パターン) と CXSMARTS ([`crate::cxsmiles`]) が使う:
//!
//! - 原子プリミティブ: `*` `a` `A`、元素 (大文字=脂肪族, 小文字=芳香族)、同位体、
//!   `#n` (原子番号)、`X<n>` (総結合数)、`D<n>` (`h` の H を除く結合数)、`v<n>` (原子価)、
//!   `H<n>` (総 H 数)、`h<n>` (同位体を除く H 数)、`x<n>` (環結合数)、`@` / `@@`、
//!   `r<n>` / `r` (n 員環に属する / 環内)、`R<n>` (所属環数)、`^<n>` (混成)、
//!   RDKit の拡張 `d<n>` (`D<n>` と同じ)、`k<n>` (どれかの環が n 員環)、`z<n>` / `Z<n>`
//!   (ヘテロ原子の隣の数 / そのうち芳香族でないもの)、個数の範囲 `D{2-3}` `x{2-}` `+{-1}`、
//!   電荷 `+`/`-`/`+n`、再帰 SMARTS `$(...)` (入れ子可)、原子マップ `:n`
//! - 論理: `!` (否定) > `&`・隣接 (AND) > `,` (OR) > `;` (AND)
//! - 結合: `-` `=` `#` `$` `:` `~` `@` と同じ論理演算子。無指定は「単結合または芳香族」
//! - 分岐 `()`、環閉じ数字 (`%nn` を含む)、成分の区切り `.`
//!
//! - 成分のグループ化 `(A.B).(C)`: 同じ括弧の中は同じ成分、別の括弧は別の成分に一致
//!
//! [`smarts_matches`] は立体 (`@`, `/`, `\`) を無視する。立体も見るのは
//! [`smarts_matches_with_stereo`]。`@?` と `/?` は「その向きか、向きの指定なし」。
//!
//! マッチは `MoleculeGraph` の全原子 (明示 H 含む) に対して行う。
//! H 数・結合数は明示 H ノードを数えるので RDKit の AddHs 済み分子と同じ意味になる。

mod plan;

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::OnceLock;

use self::plan::{bond_state, Plan, Step, Traits};
use crate::graph::{MoleculeGraph, ACCEPTS, DONATES};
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
    AnyRingSize(u8),   // k<n>: n 員環のどれかに属する
    SmallestRing(u8),  // r<n>: 最小の環が n 員環
    InRing,            // r / R (数字なし)
    RingCount(u8),     // R<n>
    Hybridization(u8), // ^<n> (0=s, 1=sp, 2=sp2, 3=sp3, 4=sp3d, 5=sp3d2)
    Charge(i8),
    PlainH(u8),                   // h<n> (`[2H]` などを数えない)
    Degree(u8),                   // D<n> (H 以外の結合数)
    Valence(u8),                  // v<n>
    HeteroNeighbors(u8),          // z<n> (C と H 以外の隣の数)
    AliphaticHeteroNeighbors(u8), // Z<n> (そのうち芳香族でないもの)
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
    Quadruple, // $
    AromaticB,
    Dative,        // -> (書かれた順に、前の原子が供与側)
    DativeReverse, // <-
    Any,           // ~
    Ring,          // @
    Default,       // 無指定: 単結合または芳香族
    Not(Box<BondExpr>),
    And(Vec<BondExpr>),
    Or(Vec<BondExpr>),
}

impl BondExpr {
    pub(crate) fn mentions_dative(&self) -> bool {
        match self {
            BondExpr::Dative | BondExpr::DativeReverse => true,
            BondExpr::Not(e) => e.mentions_dative(),
            BondExpr::And(v) | BondExpr::Or(v) => v.iter().any(BondExpr::mentions_dative),
            _ => false,
        }
    }

    /// 結合を逆の端から読んだ式 (配位結合の向きだけが変わる)。
    fn reversed_datives(self) -> BondExpr {
        let all = |v: Vec<BondExpr>| v.into_iter().map(BondExpr::reversed_datives).collect();
        match self {
            BondExpr::Dative => BondExpr::DativeReverse,
            BondExpr::DativeReverse => BondExpr::Dative,
            BondExpr::Not(e) => BondExpr::Not(Box::new(e.reversed_datives())),
            BondExpr::And(v) => BondExpr::And(all(v)),
            BondExpr::Or(v) => BondExpr::Or(all(v)),
            e => e,
        }
    }
}

/// パース済みの SMARTS。
///
/// 最初の照合で、式を照合用に翻訳したものを中に作って使い回す。公開フィールドは読むための
/// もので、照合したあとに書き換えても結果には反映されない。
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
    /// 隣が 3 つの中心で、式に書かれた H (`[C@H]`) を並びの何番目に数えるか。
    /// H が書かれていなければ `lone_pair_slot` と同じ
    pub(crate) hydrogen_slot: Vec<usize>,
    /// 同じく孤立電子対
    pub(crate) lone_pair_slot: Vec<usize>,
    /// `/` `\` で書かれた二重結合の立体
    pub(crate) doubles: Vec<QueryDouble>,
    /// 仮想原子 → 候補の原子。候補のどれかと同じ原子に一致し、自分の式は見ない
    pub(crate) aliases: Vec<(usize, Vec<usize>)>,
    /// 式に `@` を含む原子 (再帰 SMARTS の中を除く)
    pub(crate) chiral: Vec<usize>,
    pub(crate) plan: OnceLock<Plan>,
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

const MAX_PARSE_DEPTH: usize = 64;

struct Parser<'a> {
    b: &'a [u8],
    pos: usize,
    depth: usize,
    recursives: Vec<SmartsPattern>,
}

pub fn parse_smarts(s: &str) -> Result<SmartsPattern, String> {
    let mut p = Parser {
        b: s.as_bytes(),
        pos: 0,
        depth: 0,
        recursives: Vec::new(),
    };
    let mut pat = p.parse_chain(true)?;
    if p.pos != p.b.len() {
        return Err(format!("unexpected char at {} in {s:?}", p.pos));
    }
    pat.recursives = p.recursives;
    Ok(pat)
}

/// 個数の範囲の (下限, 上限)。
type Bounds = (Option<u8>, Option<u8>);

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

    fn with_depth<T>(
        &mut self,
        f: impl FnOnce(&mut Self) -> Result<T, String>,
    ) -> Result<T, String> {
        if self.depth >= MAX_PARSE_DEPTH {
            return Err(self.err("SMARTS nesting depth exceeded"));
        }
        self.depth += 1;
        let res = f(self);
        self.depth -= 1;
        res
    }

    /// 256 以上は、どの原子も満たさない 255 とみなす。
    fn small(&mut self) -> Option<u8> {
        self.num().map(|n| n.min(255) as u8)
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
        // 分岐の `(` の直後か。次は (結合と) 原子でなければならない
        let mut opened = false;

        loop {
            match self.peek() {
                Some(b')' | b'(' | b'0'..=b'9' | b'%') if opened => {
                    return Err(self.err("expected an atom after '('"));
                }
                Some(b')' | b'(') if pending.is_some() => {
                    return Err(self.err("expected an atom after a bond"));
                }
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
                    opened = true;
                }
                Some(
                    c @ (b'-' | b'=' | b'#' | b'$' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\'
                    | b'<'),
                ) if self.is_bond_context(c) => {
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
                            b => b.reversed_datives(),
                        });
                        let bonded = |b: &(usize, usize, BondExpr)| {
                            (b.0, b.1) == (open_atom, cur) || (b.0, b.1) == (cur, open_atom)
                        };
                        if open_atom == cur || bonds.iter().any(bonded) {
                            return Err(self.err("ring bond between bonded atoms"));
                        }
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
                    opened = false;
                }
            }
        }
        if pending.is_some() {
            return Err(self.err("expected an atom after a bond"));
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
        let lone_pair_slot: Vec<usize> = neighbor_order.iter().enumerate().map(slot).collect();
        // `[C@](F)(Cl)Br` のように H の書かれていない中心では、書かれていない隣を
        // 孤立電子対と同じ場所に数える (RDKit が断片を書き出すときの規則でもある)
        let slot = |q: usize| match states_hydrogen(&atoms[q]) {
            true => usize::from(has_previous[q]),
            false => lone_pair_slot[q],
        };
        let hydrogen_slot = (0..atoms.len()).map(slot).collect();
        let doubles = written_doubles(&bonds, &neighbor_order);
        Ok(SmartsPattern {
            atoms,
            atom_maps: maps,
            optional_maps,
            bonds,
            groups,
            neighbor_order,
            hydrogen_slot,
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
            b'-' | b'=' | b'$' | b':' | b'~' | b'@' | b'/' | b'\\' | b'<' => true,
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
                Some(
                    b'-' | b'=' | b'#' | b'$' | b':' | b'~' | b'@' | b'!' | b'/' | b'\\' | b'<',
                ) => {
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
                let inner = self.with_depth(|p| p.parse_bond_factor())?;
                Ok(BondExpr::Not(Box::new(inner)))
            }
            Some(b'-') => {
                self.pos += 1;
                if self.peek() == Some(b'>') {
                    self.pos += 1;
                    return Ok(BondExpr::Dative);
                }
                Ok(BondExpr::Single)
            }
            Some(b'<') if self.b.get(self.pos + 1) == Some(&b'-') => {
                self.pos += 2;
                Ok(BondExpr::DativeReverse)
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
            Some(b'$') => {
                self.pos += 1;
                Ok(BondExpr::Quadruple)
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
                    let rest = self.with_depth(|p| p.parse_atom_expr())?;
                    Ok(AtomExpr::And(vec![h, rest]))
                }
                _ => {
                    self.pos += 1;
                    let rest = self.with_depth(|p| p.parse_atom_expr())?;
                    Ok(AtomExpr::Or(vec![h, rest]))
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

    /// 個数つきプリミティブ。範囲 (`{2-3}`) も読み、個数がなければ `default`。
    fn counted(
        &mut self,
        default: AtomExpr,
        make: impl Fn(u8) -> AtomExpr,
    ) -> Result<AtomExpr, String> {
        self.pos += 1;
        let Some((low, high)) = self.range()? else {
            return Ok(self.small().map_or(default, make));
        };
        let any = |low: u8, high: u8| AtomExpr::Or((low..=high).map(&make).collect());
        Ok(match (low, high) {
            (low, Some(high)) => any(low.unwrap_or(0), high),
            (Some(low @ 1..), None) => AtomExpr::Not(Box::new(any(0, low - 1))),
            (_, None) => AtomExpr::Any,
        })
    }

    /// `{2-3}`、`{2-}`、`{-3}`: (下限, 上限)。どちらかは必要。
    fn range(&mut self) -> Result<Option<Bounds>, String> {
        if self.peek() != Some(b'{') {
            return Ok(None);
        }
        self.pos += 1;
        let low = self.small();
        if self.peek() != Some(b'-') {
            return Err(self.err("expected '-' in a range"));
        }
        self.pos += 1;
        let high = self.small();
        if self.peek() != Some(b'}') || (low.is_none() && high.is_none()) {
            return Err(self.err("bad range"));
        }
        self.pos += 1;
        Ok(Some((low, high)))
    }

    /// `+` / `-` のあと。繰り返し (`++`)、数字、範囲 (`+{1-2}`) を読む。
    fn charge(&mut self, symbol: u8) -> Result<AtomExpr, String> {
        // これより大きい電荷の原子はない
        const MOST: i8 = 20;
        self.pos += 1;
        let sign = if symbol == b'+' { 1 } else { -1 };
        if let Some((low, high)) = self.range()? {
            let bound = |n: u8| n.min(MOST as u8) as i8;
            let values = low.map_or(-MOST, bound)..=high.map_or(MOST, bound);
            return Ok(AtomExpr::Or(
                values.map(|n| AtomExpr::Charge(sign * n)).collect(),
            ));
        }
        let mut n = 1i8;
        while self.peek() == Some(symbol) {
            self.pos += 1;
            n = n.saturating_add(1);
        }
        if let Some(k) = self.num() {
            n = k.min(127) as i8;
        }
        Ok(AtomExpr::Charge(sign * n))
    }

    fn parse_atom_factor(&mut self) -> Result<AtomExpr, String> {
        // 2 文字の元素は 1 文字のプリミティブより優先する (`Xe`, `Rh`, `As`, `Hg`, `se`)
        let two = self.b.get(self.pos..self.pos + 2);
        if let Some(two) = two.filter(|t| t[1].is_ascii_lowercase()) {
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
            Some(b'D' | b'd') => self.counted(AtomExpr::Degree(1), AtomExpr::Degree),
            Some(b'v') => self.counted(AtomExpr::Valence(1), AtomExpr::Valence),
            Some(b'h') => {
                let some = AtomExpr::Not(Box::new(AtomExpr::PlainH(0)));
                self.counted(some, AtomExpr::PlainH)
            }
            Some(b'z') => {
                let some = AtomExpr::Not(Box::new(AtomExpr::HeteroNeighbors(0)));
                self.counted(some, AtomExpr::HeteroNeighbors)
            }
            Some(b'Z') => {
                let some = AtomExpr::Not(Box::new(AtomExpr::AliphaticHeteroNeighbors(0)));
                self.counted(some, AtomExpr::AliphaticHeteroNeighbors)
            }
            Some(b'!') => {
                self.pos += 1;
                let inner = self.with_depth(|p| p.parse_atom_factor())?;
                Ok(AtomExpr::Not(Box::new(inner)))
            }
            Some(b'$') => {
                self.pos += 1;
                if self.peek() != Some(b'(') {
                    return Err(self.err("expected '(' after '$'"));
                }
                self.pos += 1;
                let inner = self.with_depth(|p| p.parse_chain(false))?;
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
                    .small()
                    .ok_or_else(|| self.err("atomic number expected"))?;
                Ok(AtomExpr::AtomicNum(n))
            }
            Some(b'X') => self.counted(AtomExpr::TotalConn(1), AtomExpr::TotalConn),
            // 式の先頭の H (水素) は `parse_atom_expr` が処理済み。ここでは総 H 数
            Some(b'H') => self.counted(AtomExpr::TotalH(1), AtomExpr::TotalH),
            Some(b'x') => self.counted(AtomExpr::InRing, AtomExpr::RingBondCount),
            Some(b'r') => self.counted(AtomExpr::InRing, |n| match n {
                0 => AtomExpr::Not(Box::new(AtomExpr::InRing)),
                n => AtomExpr::SmallestRing(n),
            }),
            Some(b'k') => {
                // 「n 員環以上」は「n 員環未満でない」と違うので、範囲を展開しておく
                if self.b[self.pos + 1..].starts_with(b"{") {
                    self.pos += 1;
                    let (low, high) = self.range()?.expect("checked");
                    // 環の外の原子は、下限がなくても含まない
                    let sizes = low.unwrap_or(0).max(3)..=high.unwrap_or(254);
                    let any = sizes.map(AtomExpr::AnyRingSize).collect();
                    return Ok(AtomExpr::Or(any));
                }
                self.counted(AtomExpr::InRing, AtomExpr::AnyRingSize)
            }
            Some(b'R') => self.counted(AtomExpr::InRing, |n| match n {
                0 => AtomExpr::Not(Box::new(AtomExpr::InRing)),
                n => AtomExpr::RingCount(n),
            }),
            Some(b'^') => {
                self.pos += 1;
                let n = self.small().ok_or_else(|| self.err("^ needs a digit"))?;
                Ok(AtomExpr::Hybridization(n))
            }
            Some(c @ (b'+' | b'-')) => self.charge(c),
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
        self.forget_plans();
        self.adj = vec![Vec::new(); self.atoms.len()];
        for (ei, &(a, b, _)) in self.bonds.iter().enumerate() {
            self.adj[a].push((b, ei));
            self.adj[b].push((a, ei));
        }
        let chiral = |&q: &usize| contains_chirality(&self.atoms[q]);
        self.chiral = (0..self.atoms.len()).filter(chiral).collect();
        self
    }

    /// 式を書き換えたあとに、翻訳し直させる。
    fn forget_plans(&mut self) {
        self.plan = OnceLock::new();
        for r in &mut self.recursives {
            r.plan = OnceLock::new();
        }
    }

    /// 立体の指定があるか (再帰 SMARTS の中を含む)。
    pub(crate) fn has_stereo(&self) -> bool {
        let stereo = |p: &SmartsPattern| !p.chiral.is_empty() || !p.doubles.is_empty();
        stereo(self) || self.recursives.iter().any(stereo)
    }
}

/// 式が「H を 1 つ持つ」と書いているか (`[C@H]`、`[C@;H1]`)。
fn states_hydrogen(e: &AtomExpr) -> bool {
    match e {
        AtomExpr::TotalH(1) => true,
        AtomExpr::And(v) => v.iter().any(states_hydrogen),
        _ => false,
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

/// 原子ごとの結合を 1 本の配列に並べたもの。
struct Links {
    /// 原子 i の分は `all[first[i]..first[i + 1]]`
    first: Vec<usize>,
    /// (相手, `bond_state`)
    all: Vec<(usize, u8)>,
}

impl Links {
    #[inline]
    fn of(&self, t: usize) -> &[(usize, u8)] {
        &self.all[self.first[t]..self.first[t + 1]]
    }
}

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
    /// 原子 i の属する環の大きさは `ring_sizes[ring_first[i]..ring_first[i + 1]]`
    ring_first: Vec<usize>,
    ring_sizes: Vec<u8>,
    hyb: Vec<u8>,
    unsaturated: Vec<bool>,
    links: Links,
    component: Vec<usize>,
    /// 原子の性質 ([`Traits::bits`])
    traits: Vec<u128>,
    /// 性質の種類と、その原子の数
    kinds: Vec<(u128, u32)>,
}

/// RDKit の周期表の (既定の原子価, 最外殻の電子数)。既定の原子価がなければ -1。
#[rustfmt::skip]
const VALENCE_SHELL: [(i32, i32); 118] = [
    (1, 1), (0, 2), (1, 1), (2, 2), (3, 3), (4, 4), (3, 5), (2, 6), (1, 7), (0, 8),
    (1, 1), (2, 2), (3, 3), (4, 4), (3, 5), (2, 6), (1, 7), (0, 8), (1, 1), (2, 2),
    (-1, 3), (-1, 4), (-1, 5), (-1, 6), (-1, 7), (-1, 8), (-1, 9), (-1, 10), (-1, 11), (-1, 2),
    (3, 3), (4, 4), (3, 5), (2, 6), (1, 7), (0, 8), (1, 1), (2, 2), (-1, 3), (-1, 4),
    (-1, 5), (-1, 6), (-1, 7), (-1, 8), (-1, 9), (-1, 10), (-1, 11), (-1, 2), (3, 3), (2, 4),
    (3, 5), (2, 6), (1, 7), (0, 8), (1, 1), (2, 2), (-1, 3), (-1, 4), (-1, 3), (-1, 4),
    (-1, 5), (-1, 6), (-1, 7), (-1, 8), (-1, 9), (-1, 10), (-1, 11), (-1, 12), (-1, 13), (-1, 14),
    (-1, 15), (-1, 4), (-1, 5), (-1, 6), (-1, 7), (-1, 8), (-1, 9), (-1, 10), (-1, 11), (-1, 2),
    (-1, 3), (2, 4), (3, 5), (2, 6), (1, 7), (0, 8), (1, 1), (2, 2), (-1, 3), (-1, 4),
    (-1, 3), (-1, 4), (-1, 5), (-1, 6), (-1, 7), (-1, 8), (-1, 9), (-1, 10), (-1, 11), (-1, 12),
    (-1, 13), (-1, 14), (-1, 15), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2),
    (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2), (-1, 2),
];

/// SMARTS の `^n` (0=s, 1=sp, 2=sp2, 3=sp3, 4=sp3d, 5=sp3d2, それ以外は `u8::MAX`)。
///
/// RDKit `setConjugation` / `setHybridization` と同じ規則: 結合数と孤立電子対の和で決め、
/// 4 なら、3 配位以下で共役した結合を持つもの (アミドの N、エステルの O) を sp2 に下げる。
/// 配座生成用の perceive_hybridization とは目的が異なる別実装。
fn hybridizations(g: &MoleculeGraph, links: &Links, valence: &[u8]) -> Vec<u8> {
    let n = g.atoms.len();
    let multiple = |state: u8| (1..=4).contains(&(state / 2));
    let aromatic = |state: u8| state / 2 == 1;
    // (原子価の残りの電子, ラジカル電子)
    let electrons = |i: usize| {
        let (default, outer) = VALENCE_SHELL[g.atoms[i].atomic_num as usize - 1];
        let used = valence[i] as i32 + g.atoms[i].formal_charge as i32;
        let radicals = if default == -1 {
            if links.of(i).is_empty() {
                (outer - used).max(0) % 2
            } else {
                0
            }
        } else {
            let octet = if g.atoms[i].atomic_num <= 2 { 2 } else { 8 };
            let missing = octet - outer - used + 2 * g.atoms[i].formal_charge as i32;
            // 電子が足りない (価電子より多く使う) ときは、RDKit は上限を設けない
            let limit = if outer >= used {
                outer - used
            } else {
                i32::MAX
            };
            missing.min(limit).max(0)
        };
        (outer - used, radicals)
    };
    // π 電子を出せて、共役に加われる原子か (`isAtomConjugCand`)
    let conjugates = |i: usize| {
        let (z, charge) = (g.atoms[i].atomic_num, g.atoms[i].formal_charge as i32);
        if z == 0 {
            return false;
        }
        let (default, outer) = VALENCE_SHELL[z as usize - 1];
        let degree = links.of(i).len() as i32;
        let hypervalent = charge == 0 && valence[i] as i32 > default;
        default > 1
            && degree <= 3
            && !hypervalent
            && (z <= 10 || !matches!(outer, 5 | 6) || (outer == 6 && degree < 2))
            && default - degree + (outer - default - charge).max(0) > electrons(i).1
    };
    let conjugates: Vec<bool> = (0..n).map(conjugates).collect();
    // 共役した結合を持つ原子
    let mut conjugated = vec![false; n];
    for i in 0..n {
        let around = links.of(i);
        conjugated[i] |= around.iter().any(|l| aromatic(l.1));
        if !conjugates[i] || !matches!(around.len(), 2 | 3) {
            continue;
        }
        let partners = || around.iter().filter(|l| conjugates[l.0]);
        if partners().count() >= 2 && partners().any(|l| multiple(l.1)) {
            conjugated[i] = true;
            partners().for_each(|l| conjugated[l.0] = true);
        }
    }
    let class = |i: usize| {
        // 供与に使う電子対は孤立電子対として数えるので、結合には数えない
        let bonds = links.of(i).iter().filter(|l| l.1 / 2 != DONATES);
        let (z, degree) = (g.atoms[i].atomic_num, bonds.count() as i32);
        let orbitals = match z {
            0 => return u8::MAX,
            1 | 89.. => degree,
            _ => {
                let (free, radicals) = electrons(i);
                let filled = VALENCE_SHELL[z as usize - 1].1 + valence[i] as i32
                    - g.atoms[i].formal_charge as i32;
                if filled < 8 {
                    degree + (free - radicals) / 2 + radicals
                } else {
                    degree + free / 2
                }
            }
        };
        match orbitals {
            0 | 1 => 0,
            4 if links.of(i).len() <= 3 && conjugated[i] => 2,
            2..=6 => orbitals as u8 - 1,
            _ => u8::MAX,
        }
    };
    (0..n).map(class).collect()
}

impl MolView {
    pub fn build(g: &MoleculeGraph) -> MolView {
        let n = g.atoms.len();
        // 原子 a の環は `rings_of[ring_first[a]..ring_first[a + 1]]`: (環の大きさ, 環の中で次の原子)
        let mut ring_first = vec![0; n + 1];
        for &a in g.ring_atom_sets.iter().flatten() {
            ring_first[a + 1] += 1;
        }
        let ring_count = ring_first[1..].iter().map(|&c| c.min(255) as u8).collect();
        for i in 0..n {
            ring_first[i + 1] += ring_first[i];
        }
        let mut free = ring_first.clone();
        let mut rings_of = vec![(0u8, 0usize); ring_first[n]];
        for ring in &g.ring_atom_sets {
            let size = ring.len().min(255) as u8;
            for (t, &a) in ring.iter().enumerate() {
                rings_of[free[a]] = (size, ring[(t + 1) % ring.len()]);
                free[a] += 1;
            }
        }
        let rings = |a: usize| &rings_of[ring_first[a]..ring_first[a + 1]];
        let follows = |a: usize, b: usize| rings(a).iter().any(|r| r.1 == b);
        let mut first = vec![0; n + 1];
        for b in &g.bonds {
            first[b.begin_idx + 1] += 1;
            first[b.end_idx + 1] += 1;
        }
        for i in 0..n {
            first[i + 1] += first[i];
        }
        let mut free = first.clone();
        let mut all = vec![(0, 0); 2 * g.bonds.len()];
        let mut ring_bond_count = vec![0u8; n];
        let mut unsaturated = vec![false; n];
        for b in &g.bonds {
            let (i, j) = (b.begin_idx, b.end_idx);
            let in_ring = follows(i, j) || follows(j, i);
            for (x, y) in [(i, j), (j, i)] {
                let class = b.class_from(x);
                all[free[x]] = (y, bond_state(class, in_ring));
                free[x] += 1;
                ring_bond_count[x] = ring_bond_count[x].saturating_add(in_ring as u8);
                unsaturated[x] |= (1..=4).contains(&class);
            }
        }

        let links = Links { first, all };
        let mut valence = vec![0.0; n];
        for (b, order) in g.bonds.iter().zip(&g.kekule_bond_orders) {
            valence[b.begin_idx] += order * b.share(b.begin_idx);
            valence[b.end_idx] += order * b.share(b.end_idx);
        }
        let valence: Vec<u8> = valence
            .into_iter()
            .map(|v: f64| v.round().clamp(0.0, 255.0) as u8)
            .collect();
        let mut isotope = vec![None; n];
        for (a, gi) in g.parsed.atoms.iter().zip(&g.parser_to_graph) {
            if let Some(gi) = gi {
                isotope[*gi] = a.isotope;
            }
        }
        let (mut total_h, mut plain_h) = (vec![0u8; n], vec![0u8; n]);
        for (h, a) in g.atoms.iter().enumerate() {
            if a.atomic_num == 1 {
                for &(x, _) in links.of(h) {
                    total_h[x] = total_h[x].saturating_add(1);
                    plain_h[x] = plain_h[x].saturating_add(isotope[h].is_none() as u8);
                }
            }
        }
        let mut component = vec![usize::MAX; n];
        let mut stack = Vec::new();
        for start in 0..n {
            stack.push(start);
            while let Some(x) = stack.pop() {
                if component[x] == usize::MAX {
                    component[x] = start;
                    stack.extend(links.of(x).iter().map(|l| l.0));
                }
            }
        }
        let mut view = MolView {
            n,
            component,
            atomic_num: g.atoms.iter().map(|a| a.atomic_num).collect(),
            aromatic: g.atoms.iter().map(|a| a.is_aromatic).collect(),
            charge: g.atoms.iter().map(|a| a.formal_charge).collect(),
            degree: g.adjacency.iter().map(|a| a.len().min(255) as u8).collect(),
            total_h,
            plain_h,
            isotope,
            ring_bond_count,
            ring_count,
            ring_sizes: rings_of.iter().map(|r| r.0).collect(),
            ring_first,
            hyb: hybridizations(g, &links, &valence),
            valence,
            unsaturated,
            links,
            traits: Vec::new(),
            kinds: Vec::new(),
        };
        view.index_traits();
        view
    }

    /// 付加 H を原子として数えないビュー (RDKit の `MolFromSmiles` 直後の H 抑制分子と同じ意味)。
    /// `[2H]` など SMILES に書かれた H 原子は残る。
    /// H 数 (`H`)・総結合数 (`X`)・原子価 (`v`) には付加 H も入り、`D` はビュー内の結合数、
    /// `h` は外した H の数になる。
    pub fn build_heavy(g: &MoleculeGraph) -> MolView {
        let n = g.parser_to_graph.iter().flatten().count();
        let mut view = Self::build(g);
        if n == view.n {
            return view;
        }
        // 付加 H は parsed 原子より後ろに並ぶ ([`crate::graph`])
        let mut first = vec![0; n + 1];
        let mut all = Vec::new();
        for t in 0..n {
            all.extend(view.links.of(t).iter().filter(|l| l.0 < n));
            first[t + 1] = all.len();
        }
        view.plain_h = (0..n)
            .map(|t| {
                view.degree[t]
                    .saturating_sub((first[t + 1] - first[t]).min(255) as u8)
            })
            .collect();
        view.links = Links { first, all };
        view.n = n;
        view.atomic_num.truncate(n);
        view.aromatic.truncate(n);
        view.charge.truncate(n);
        view.degree.truncate(n);
        view.total_h.truncate(n);
        view.valence.truncate(n);
        view.isotope.truncate(n);
        view.ring_bond_count.truncate(n);
        view.ring_count.truncate(n);
        view.ring_first.truncate(n + 1);
        view.hyb.truncate(n);
        view.unsaturated.truncate(n);
        view.component.truncate(n);
        view.index_traits();
        view
    }

    /// 照合の前処理用に、原子の性質 ([`Traits::bits`]) と種類ごとの数を数え直す。
    fn index_traits(&mut self) {
        self.traits = (0..self.n).map(|t| self.traits_of(t).bits()).collect();
        self.kinds.clear();
        for &bits in &self.traits {
            match self.kinds.iter_mut().find(|k| k.0 == bits) {
                Some(k) => k.1 += 1,
                None => self.kinds.push((bits, 1)),
            }
        }
    }

    fn ring_sizes(&self, t: usize) -> &[u8] {
        &self.ring_sizes[self.ring_first[t]..self.ring_first[t + 1]]
    }

    /// C と H 以外の隣の数。
    fn hetero_neighbors(&self, t: usize, aliphatic: bool) -> usize {
        let hetero = |x: usize| !matches!(self.atomic_num[x], 1 | 6);
        let around = self.links.of(t).iter().map(|l| l.0);
        around
            .filter(|&x| hetero(x) && !(aliphatic && self.aromatic[x]))
            .count()
    }

    fn traits_of(&self, t: usize) -> Traits<'_> {
        Traits {
            atomic_num: self.atomic_num[t],
            aromatic: self.aromatic[t],
            charge: self.charge[t],
            connections: self.degree[t],
            total_h: self.total_h[t],
            plain_h: self.plain_h[t],
            valence: self.valence[t],
            ring_bonds: self.ring_bond_count[t],
            ring_count: self.ring_count[t],
            ring_sizes: self.ring_sizes(t),
            hybridization: self.hyb[t],
            isotope: self.isotope[t],
            unsaturated: self.unsaturated[t],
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
    /// 再帰 SMARTS の判定の控え (番号 × 分子の原子)
    known: &'a RefCell<Vec<Option<bool>>>,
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
        AtomExpr::AnyRingSize(n) => view.ring_sizes(t).contains(n),
        AtomExpr::SmallestRing(n) => view.ring_sizes(t).iter().min() == Some(n),
        AtomExpr::PlainH(n) => view.plain_h[t] == *n,
        AtomExpr::InRing => view.ring_count[t] > 0,
        AtomExpr::RingCount(n) => view.ring_count[t] == *n,
        AtomExpr::Hybridization(n) => view.hyb[t] == *n,
        AtomExpr::Charge(c) => view.charge[t] == *c,
        AtomExpr::Degree(n) => view.degree[t].saturating_sub(view.plain_h[t]) == *n,
        AtomExpr::Valence(n) => view.valence[t] == *n,
        AtomExpr::HeteroNeighbors(n) => view.hetero_neighbors(t, false) == *n as usize,
        AtomExpr::AliphaticHeteroNeighbors(n) => view.hetero_neighbors(t, true) == *n as usize,
        AtomExpr::Isotope(n) => view.isotope[t].unwrap_or(0) == *n,
        AtomExpr::Unsaturated => view.unsaturated[t],
        AtomExpr::Chiral(cw) => match hand? {
            Handedness::Undefined => true,
            h => h == Handedness::Clockwise(*cw),
        },
        AtomExpr::ChiralOrUnspecified(cw) => hand? != Handedness::Clockwise(!cw),
        AtomExpr::Recursive(id) => rooted_match(env, *id, t),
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

/// `oc` はクエリの結合の始点に当たる原子から見た [`crate::graph::BondInfo::class_from`]。
fn bond_matches(e: &BondExpr, oc: u8, in_ring: bool) -> bool {
    match e {
        BondExpr::Single
        | BondExpr::Up
        | BondExpr::Down
        | BondExpr::UpOrUnspecified
        | BondExpr::DownOrUnspecified => oc == 0,
        BondExpr::Double => oc == 2,
        BondExpr::Triple => oc == 3,
        BondExpr::Quadruple => oc == 4,
        BondExpr::AromaticB => oc == 1,
        BondExpr::Dative => oc == DONATES,
        BondExpr::DativeReverse => oc == ACCEPTS,
        BondExpr::Any => true,
        BondExpr::Ring => in_ring,
        BondExpr::Default => oc == 0 || oc == 1,
        BondExpr::Not(inner) => !bond_matches(inner, oc, in_ring),
        BondExpr::And(v) => v.iter().all(|x| bond_matches(x, oc, in_ring)),
        BondExpr::Or(v) => v.iter().any(|x| bond_matches(x, oc, in_ring)),
    }
}

/// これ以上の一致は数えない
const MAX_MATCHES: usize = 100_000;

/// バックトラッキングの途中の状態。
struct Search<'a> {
    env: &'a Env<'a>,
    pat: &'a SmartsPattern,
    plan: &'a Plan,
    steps: &'a [Step],
    /// 1 段目の相手を決めておくとき
    root: Option<usize>,
    /// クエリ原子 → 分子の原子
    mapping: &'a mut [usize],
    /// 使用中の分子の原子 (ビット)
    used: &'a mut [u64],
    /// 一致を受け取る。true を返すと探索をやめる
    found: &'a mut dyn FnMut(&[usize]) -> bool,
}

impl Search<'_> {
    /// `depth` 段目から先を探す。やめるときに true。
    fn run(&mut self, depth: usize) -> bool {
        let (env, steps) = (self.env, self.steps);
        let Some(step) = steps.get(depth) else {
            let agrees = |w| stereo_matches(env, w, self.pat, self.mapping);
            return env.stereo.is_none_or(agrees) && (self.found)(self.mapping);
        };
        if step.alias {
            return self.place_alias(step, depth);
        }
        if let Some((q, states)) = step.anchor {
            for &(t, state) in env.view.links.of(self.mapping[q]) {
                if states >> state & 1 == 1 && self.fits(step, t) && self.place(step, t, depth) {
                    return true;
                }
            }
            return false;
        }
        let all = match self.root.filter(|_| depth == 0) {
            Some(t) => t..t + 1,
            None => 0..env.view.n,
        };
        for t in all {
            if self.fits(step, t) && self.place(step, t, depth) {
                return true;
            }
        }
        false
    }

    fn place(&mut self, step: &Step, t: usize, depth: usize) -> bool {
        self.mapping[step.atom] = t;
        self.used[t / 64] |= 1 << (t % 64);
        let stop = self.run(depth + 1);
        self.mapping[step.atom] = usize::MAX;
        self.used[t / 64] &= !(1 << (t % 64));
        stop
    }

    /// 仮想原子を、候補のどれかが一致した原子に重ねる。
    fn place_alias(&mut self, step: &Step, depth: usize) -> bool {
        let (pat, q) = (self.pat, step.atom);
        let alias = pat.aliases.iter().find(|a| a.0 == q);
        for &end in &alias.expect("an alias").1 {
            // クエリですでに結合している候補には、もう 1 本は付けられない
            let mut around = pat.adj[q].iter();
            if around.any(|&(s, _)| pat.adj[s].iter().any(|&(x, _)| x == end)) {
                continue;
            }
            let t = self.mapping[end];
            if self.bonded(step, t) {
                self.mapping[q] = t;
                let stop = self.run(depth + 1);
                self.mapping[q] = usize::MAX;
                if stop {
                    return true;
                }
            }
        }
        false
    }

    /// 起点以外の決定済みの隣とも、条件どおりに結合しているか。
    fn bonded(&self, step: &Step, t: usize) -> bool {
        step.bonds.iter().all(|&(q, states)| {
            let mut links = self.env.view.links.of(t).iter();
            let link = links.find(|l| l.0 == self.mapping[q]);
            link.is_some_and(|l| states >> l.1 & 1 == 1)
        })
    }

    fn fits(&self, step: &Step, t: usize) -> bool {
        let (env, q) = (self.env, step.atom);
        let test = &self.plan.atoms[q];
        let holds = |e: &AtomExpr| evaluate(e, env, t, None) != Some(false);
        test.admits(env.view.traits[t])
            && self.used[t / 64] >> (t % 64) & 1 == 0
            && self.bonded(step, t)
            && env.allowed.is_none_or(|f| f(q, t))
            && (!self.plan.grouped || group_matches(env.view, self.pat, self.mapping, q, t))
            && test.residual.iter().all(holds)
    }
}

/// `steps` の順に探し、一致ごとに `found` を呼ぶ。
fn search(
    env: &Env,
    pat: &SmartsPattern,
    plan: &Plan,
    steps: &[Step],
    root: Option<usize>,
    found: &mut dyn FnMut(&[usize]) -> bool,
) {
    // 再帰 SMARTS では何度も呼ばれるので、小さければヒープを使わない
    let (mut few_atoms, mut few_words) = ([usize::MAX; 24], [0u64; 8]);
    let (mut many_atoms, mut many_words);
    let (nq, words) = (pat.atoms.len(), env.view.n.div_ceil(64));
    let mapping = if nq <= few_atoms.len() {
        &mut few_atoms[..nq]
    } else {
        many_atoms = vec![usize::MAX; nq];
        &mut many_atoms[..]
    };
    let used = if words <= few_words.len() {
        &mut few_words[..words]
    } else {
        many_words = vec![0; words];
        &mut many_words[..]
    };
    let mut search = Search {
        env,
        pat,
        plan,
        steps,
        root,
        mapping,
        used,
        found,
    };
    search.run(0);
}

/// 一致を探し始めるのによいクエリ原子。分子に相手のない原子があれば None。
///
/// 書かれた順の最初の原子 `drawn` と大差なければ `drawn` を返す。
fn best_start(view: &MolView, plan: &Plan, drawn: usize) -> Option<usize> {
    let count = |q: usize| -> u32 {
        let test = &plan.atoms[q];
        let kinds = view.kinds.iter().filter(|k| test.admits(k.0));
        kinds.map(|k| k.1).sum()
    };
    let mut best = (u32::MAX, drawn);
    for &(q, needed) in &plan.needs {
        let n = count(q);
        if n < needed {
            return None;
        }
        if n < best.0 {
            best = (n, q);
        }
    }
    Some(if best.0.saturating_mul(2) > count(drawn) {
        drawn
    } else {
        best.1
    })
}

/// 全マッチを、書かれた順の探索で見つかる順に返す。
fn all_matches(env: &Env, pat: &SmartsPattern) -> Vec<Vec<usize>> {
    let view = env.view;
    let plan = pat.plan.get_or_init(|| Plan::new(pat, env.recursives));
    let mut results: Vec<Vec<usize>> = Vec::new();
    let drawn = plan.steps[0].atom;
    let Some(start) = best_start(view, plan, drawn) else {
        return results;
    };
    let mut collect = |steps: &[Step]| {
        results.clear();
        search(env, pat, plan, steps, None, &mut |m| {
            results.push(m.to_vec());
            results.len() >= MAX_MATCHES
        });
        results.len()
    };
    if start == drawn || !pat.aliases.is_empty() || collect(plan.from(pat, start)) >= MAX_MATCHES {
        // 打ち切るときは、書かれた順で先に見つかるものを残す
        collect(&plan.steps);
        return results;
    }
    results.sort_unstable_by(|a, b| {
        let differs = |s: &&Step| a[s.atom] != b[s.atom];
        let Some(step) = plan.steps.iter().find(differs) else {
            return std::cmp::Ordering::Equal;
        };
        let (x, y) = (a[step.atom], b[step.atom]);
        let Some((q, _)) = step.anchor else {
            return x.cmp(&y);
        };
        let place = |t: usize| view.links.of(a[q]).iter().position(|l| l.0 == t);
        place(x).cmp(&place(y))
    });
    results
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

/// 再帰 SMARTS `id` が原子 `root` から始まる一致を持つか。
fn rooted_match(env: &Env, id: usize, root: usize) -> bool {
    let slot = id * env.view.n + root;
    if let Some(known) = env.known.borrow().get(slot).copied().flatten() {
        return known;
    }
    let env = Env {
        allowed: None,
        ..*env
    };
    let pat = &env.recursives[id];
    let plan = pat.plan.get_or_init(|| Plan::new(pat, env.recursives));
    let mut hit = false;
    // 1 原子めが合わなければ、手順を用意するまでもない
    if plan.atoms[0].admits(env.view.traits[root]) {
        search(&env, pat, plan, plan.from(pat, 0), Some(root), &mut |_| {
            hit = true;
            true
        });
    }
    let mut known = env.known.borrow_mut();
    if known.is_empty() {
        known.resize(env.recursives.len() * env.view.n, None);
    }
    known[slot] = Some(hit);
    hit
}

/// 全マッチ列挙 (uniquify なし)。タプルはクエリ原子順。
pub fn smarts_matches(view: &MolView, pat: &SmartsPattern) -> Vec<Vec<usize>> {
    let env = Env {
        view,
        recursives: &pat.recursives,
        stereo: None,
        allowed: None,
        known: &RefCell::default(),
    };
    all_matches(&env, pat)
}

/// 一致が 1 つでもあるか。[`smarts_matches`] で全部を集めるより速い。
pub fn smarts_has_match(view: &MolView, pat: &SmartsPattern) -> bool {
    let env = Env {
        view,
        recursives: &pat.recursives,
        stereo: None,
        allowed: None,
        known: &RefCell::default(),
    };
    let plan = pat.plan.get_or_init(|| Plan::new(pat, env.recursives));
    let Some(start) = best_start(view, plan, plan.steps[0].atom) else {
        return false;
    };
    let steps = if pat.aliases.is_empty() {
        plan.from(pat, start)
    } else {
        &plan.steps
    };
    let mut hit = false;
    search(&env, pat, plan, steps, None, &mut |_| {
        hit = true;
        true
    });
    hit
}

/// [`smarts_has_match`] の別名 (フィンガープリント用)。
pub fn has_match(view: &MolView, pat: &SmartsPattern) -> bool {
    smarts_has_match(view, pat)
}

/// マッチごとに `visit` を呼ぶ (件数上限なし、順序は不定)。`visit` が true を返せば打ち切る。
pub fn for_each_match(
    view: &MolView,
    pat: &SmartsPattern,
    mut visit: impl FnMut(&[usize]) -> bool,
) {
    let env = Env {
        view,
        recursives: &pat.recursives,
        stereo: None,
        allowed: None,
        known: &RefCell::default(),
    };
    let plan = pat.plan.get_or_init(|| Plan::new(pat, env.recursives));
    let Some(start) = best_start(view, plan, plan.steps[0].atom) else {
        return;
    };
    let steps = if pat.aliases.is_empty() {
        plan.from(pat, start)
    } else {
        &plan.steps
    };
    search(&env, pat, plan, steps, None, &mut visit);
}

/// 原子集合の異なるマッチの数 (RDKit `uniquify=True`)。`limit` に達したら打ち切る。
pub fn count_unique_matches(view: &MolView, pat: &SmartsPattern, limit: usize) -> usize {
    if limit == 0 {
        return 0;
    }
    let mut seen = std::collections::HashSet::new();
    for_each_match(view, pat, |m| {
        let mut key = m.to_vec();
        key.sort_unstable();
        seen.insert(key);
        seen.len() >= limit
    });
    seen.len()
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
    let stereo = pat.has_stereo().then(|| crate::stereo::written_stereo(g));
    restricted_matches(&MolView::build(g), stereo.as_ref(), pat, &|_, _| true)
}

/// [`smarts_matches_with_stereo`] のうち、(クエリ原子, 分子の原子) の組がすべて
/// `allowed` を満たすもの。`pat` に立体の指定があれば `stereo` が要る。
pub(crate) fn restricted_matches(
    view: &MolView,
    stereo: Option<&WrittenStereo>,
    pat: &SmartsPattern,
    allowed: &dyn Fn(usize, usize) -> bool,
) -> Vec<Vec<usize>> {
    debug_assert!(stereo.is_some() || !pat.has_stereo());
    let env = Env {
        view,
        recursives: &pat.recursives,
        stereo,
        allowed: Some(allowed),
        known: &RefCell::default(),
    };
    all_matches(&env, pat)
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
    fn heavy_view_degree_and_valence() {
        // H 抑制ビューでは重原子だけを数える
        let g = build_molecule_graph("CC(C)C").expect("target");
        let heavy = MolView::build_heavy(&g);
        let count = |s| smarts_matches(&heavy, &parse_smarts(s).expect("smarts")).len();
        assert_eq!(count("[CD3]"), 1);
        assert_eq!(count("[CD1H3X4]"), 3);
        assert_eq!(count("*"), 4);
        // 芳香族は RDKit と同じくケクレ形の原子価になる
        assert_eq!(matches("c1ccoc1", "[ov2]").len(), 1);
        assert_eq!(matches("CS(=O)(=O)C", "[Sv6]").len(), 1);
        assert_eq!(matches("C[N+](C)(C)C", "[Nv4+]").len(), 1);
    }

    #[test]
    fn unique_match_counting() {
        let g = build_molecule_graph("c1ccccc1C").expect("target");
        let heavy = MolView::build_heavy(&g);
        let ring = parse_smarts("*1~*~*~*~*~*~1").expect("smarts");
        assert_eq!(smarts_matches(&heavy, &ring).len(), 12);
        assert_eq!(count_unique_matches(&heavy, &ring, usize::MAX), 1);
        let mut seen = 0;
        for_each_match(&heavy, &ring, |_| {
            seen += 1;
            false
        });
        assert_eq!(seen, 12);
        assert!(has_match(&heavy, &ring));
        assert!(!has_match(&heavy, &parse_smarts("[#7]").expect("smarts")));
    }

    #[test]
    fn two_letter_elements_with_primitive_letters() {
        for (smiles, smarts) in [
            ("[Hf]", "[Hf]"),
            ("[Xe]", "[Xe]"),
            ("[Dy]", "[Dy]"),
            ("[Rb+]", "[Rb+]"),
            ("[Ag]", "[Ag]"),
            ("[Al]", "[Al]"),
        ] {
            assert_eq!(matches(smiles, smarts).len(), 1, "{smarts}");
        }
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
        // 縮環の原子では、r は最小の環だけ、k はどの環でも
        for (smarts, n) in [
            ("[r5]", 5),
            ("[r6]", 4),
            ("[k5]", 5),
            ("[k6]", 6),
            ("[!r6]", 5),
        ] {
            assert_eq!(
                matches("c1ccc2sccc2c1", &format!("[#6,#16;{}", &smarts[1..])).len(),
                n,
                "{smarts}"
            );
        }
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
    fn hybridization() {
        // 共役した N と O は sp2 (RDKit と同じ)
        for (target, sp2) in [
            ("CC(=O)NC", vec![1, 2, 3]),
            ("CC(=O)OC", vec![1, 2, 3]),
            ("CNC", vec![]),
            ("C=CN", vec![0, 1, 2]),
            ("CP(C)c1ccccc1", (3..9).collect()),
            ("CS(=O)C", vec![2]),
        ] {
            let found = matches(target, "[^2]").into_iter().flatten();
            assert_eq!(found.collect::<Vec<_>>(), sp2, "{target}");
        }
        assert_eq!(matches("C", "[^0]").len(), 4);
        assert_eq!(matches("FP(F)(F)(F)F", "[P^4]").len(), 1);
    }

    #[test]
    fn rdkit_extensions() {
        // 期待値は RDKit (H を除いた原子)
        let target = "OC(=O)c1ccc2[nH]ccc2c1CC1CC1N(C)C(F)(F)F";
        let heavy = |smarts: &str| -> Vec<usize> {
            let g = build_molecule_graph(target).expect("target");
            let pat = parse_smarts(smarts).expect(smarts);
            let found = smarts_matches(&MolView::build(&g), &pat);
            found.iter().map(|m| m[0]).filter(|&i| i < 22).collect()
        };
        for (smarts, want) in [
            ("[d{2-3}]", (1..17).filter(|&i| i != 2).collect()),
            ("[D{2-3}&C]", vec![1, 12, 13, 14, 15]),
            ("[!d{1-3}]", vec![18]),
            ("[R{2-}]", vec![6, 10]),
            ("[x{3-}]", vec![6, 10]),
            ("[r{5-6}]", (3..12).collect()),
            ("[r{6-}]", vec![3, 4, 5, 11]),
            ("[k6]", vec![3, 4, 5, 6, 10, 11]),
            ("[k{6-}]", vec![3, 4, 5, 6, 10, 11]),
            ("[k{-5}]", vec![6, 7, 8, 9, 10, 13, 14, 15]),
            ("[z]", vec![1, 6, 8, 15, 17, 18]),
            ("[z2]", vec![1]),
            ("[z{1-2}]", vec![1, 6, 8, 15, 17]),
            ("[Z]", vec![1, 15, 17, 18]),
            ("[Z1]", vec![15, 17]),
            ("[d{3-2}]", vec![]),
        ] {
            assert_eq!(heavy(smarts), want, "{smarts}");
        }
        let salt = |smarts: &str| {
            let found = matches("CC(=O)[O-].[NH4+].[Fe+2]", smarts);
            found.iter().map(|m| m[0]).filter(|&i| i < 6).collect()
        };
        for (smarts, want) in [
            ("[+{0-1}]", vec![0, 1, 2, 4]),
            ("[-{0-1}]", vec![0, 1, 2, 3]),
            ("[+{1-}]", vec![4, 5]),
            ("[+{-1}]", vec![0, 1, 2, 3, 4]),
        ] {
            let found: Vec<usize> = salt(smarts);
            assert_eq!(found, want, "{smarts}");
        }
        assert_eq!(matches("C$C", "C$C").len(), 2);
        assert_eq!(matches("C#C", "C$C").len(), 0);
        for s in [
            "C-", "C(-)C", "C()C", "C((C))C", "C(1)CC1", "C11", "C1C-1", "C(C-)C", "C-(C)C",
            "[$(C=)]", "[D{2}]", "[D{-}]", "[D{2-3]",
        ] {
            assert!(parse_smarts(s).is_err(), "{s}");
        }
    }

    #[test]
    fn numbers_and_orders_that_are_not_confused() {
        assert_eq!(matches("C", "[#257]").len(), 0); // 1 (水素) に化けない
        assert_eq!(matches("C", "[#6H260]").len(), 0);
        assert_eq!(matches("C$C", "C-C").len(), 0);
        assert_eq!(matches("C$C", "C~C").len(), 2);
    }

    #[test]
    fn matches_come_in_drawn_order() {
        // まれな原子から探しても、書かれた順に探したときの並びで返す
        assert_eq!(matches("CCO.CCO", "CCO"), [[0, 1, 2], [3, 4, 5]]);
        let found = matches("CC(C)(C)CC(=O)N", "[#6]~[#6]~*");
        let mut sorted = found.clone();
        sorted.sort_by_key(|m| m[0]);
        assert_eq!(found, sorted);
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
        // H を書かない中心では、残りの隣を孤立電子対と同じ場所に数える (期待値は RDKit)
        for (t, q, hit) in [
            ("[C@H](F)(Cl)Br", "[C@H](F)(Cl)Br", 1),
            ("[C@H](F)(Cl)Br", "[C@](F)(Cl)Br", 0),
            ("[C@@H](F)(Cl)Br", "[C@](F)(Cl)Br", 1),
            ("F[C@H](Cl)Br", "F[C@](Cl)Br", 1),
            ("C[C@H]1CCCO1", "C[C@]1CCCO1", 0),
            ("[C@H]1(C)CCCO1", "[C@]1(C)CCCO1", 1),
            ("[C@](F)(Cl)(Br)I", "[C@](F)(Cl)Br", 1),
        ] {
            assert_eq!(n(t, q), hit, "{q} {t}");
        }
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
    #[test]
    fn dative_bonds() {
        let n = |q: &str, t: &str| matches(t, q).len();
        for t in ["N->[Fe]", "[Fe]<-N"] {
            for q in [
                "N->[#26]",
                "[#26]<-N",
                "N~[#26]",
                "N!-[#26]",
                "N-,->[#26]",
                "[ND1X4v3]",
            ] {
                assert_eq!(n(q, t), 1, "{q}");
            }
            for q in [
                "[#26]->N",
                "N-[#26]",
                "N[#26]",
                "N<-[#26]",
                "N!->[#26]",
                "N->;@[#26]",
            ] {
                assert_eq!(n(q, t), 0, "{q}");
            }
            assert_eq!(n("[*]->[*]", t), 1);
        }
        assert_eq!(n("N->[#26]", "N[Fe]"), 0);
        assert_eq!(n("[$([#26]<-N)]", "N->[Fe](Cl)Cl"), 1);
        // どの原子から探し始めても向きは変わらない
        assert_eq!(n("CN->[#29](<-O)Cl", "O->[Cu](Cl)(Cl)<-NC"), 2);
        // 環閉じの両側
        for q in ["N1CCN->[#29]<-1", "N->1CCN->[#29]1", "[#29]<-1<-NCCN->1"] {
            assert_eq!(n(q, "C1CN->[Cu]<-N1"), 2, "{q}");
        }
        assert_eq!(n("N<-1CCN->[#29]1", "C1CN->[Cu]<-N1"), 0);
        for bad in ["N<[Fe]", "N>[Fe]", "N->", "N<-"] {
            assert!(parse_smarts(bad).is_err(), "{bad}");
        }
    }
}
