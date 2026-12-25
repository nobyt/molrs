//! 書き換えの道具: 元の位置を保った組み立てと、括弧の対応。

use super::Normalized;

/// 文字列の断片 (元のバイト範囲か、置き換えの文字列と対応させる位置)。
pub(super) enum Piece<'a> {
    Src(std::ops::Range<usize>),
    Lit(&'a str, usize),
}

/// 断片を順につなぐ。
pub(super) fn assemble(n: &Normalized, pieces: &[Piece]) -> Normalized {
    let mut text = String::new();
    let mut to_orig = Vec::new();
    for p in pieces {
        match p {
            Piece::Src(r) => {
                text.push_str(&n.text[r.clone()]);
                to_orig.extend_from_slice(&n.to_orig[r.clone()]);
            }
            Piece::Lit(s, at) => {
                text.push_str(s);
                let o = n.to_orig[(*at).min(n.to_orig.len() - 1)];
                to_orig.extend(std::iter::repeat_n(o, s.len()));
            }
        }
    }
    to_orig.push(*n.to_orig.last().unwrap_or(&0));
    Normalized { text, to_orig }
}

/// `(始め, 終わり, 置き換え)` の並び (位置の順) をまとめて置き換える。
pub(super) fn replace_hits(n: Normalized, hits: Vec<(usize, usize, String)>) -> Normalized {
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (st, en, lit) in &hits {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(lit, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..n.text.len()));
    assemble(&n, &pieces)
}

impl Normalized {
    /// バイト範囲を `lit` に置き換えたもの (`lit` は範囲の始めの文字に対応させる)。
    pub(super) fn replaced(&self, r: std::ops::Range<usize>, lit: &str) -> Normalized {
        assemble(self, &[Piece::Src(0..r.start), Piece::Lit(lit, r.start), Piece::Src(r.end..self.text.len())])
    }

    /// `at` の前に `lit` を入れたもの。
    pub(super) fn inserted(&self, at: usize, lit: &str) -> Normalized {
        self.replaced(at..at, lit)
    }

    /// バイト範囲を除いたもの。
    pub(super) fn removed(&self, r: std::ops::Range<usize>) -> Normalized {
        self.replaced(r, "")
    }
}

/// 括弧の外の `sep` で分ける (バイト範囲)。
pub(super) fn split_top(t: &str, sep: &str) -> Vec<std::ops::Range<usize>> {
    let b = t.as_bytes();
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut st = 0;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // CAS の閉じていない置換基の部分 `bis(4-methyl-, dichloride` の後でも切る
        if (depth == 0 || depth == 1 && i > 0 && b[i - 1] == b'-' && sep == ", ") && t[i..].starts_with(sep) {
            depth = 0;
            out.push(st..i);
            i += sep.len();
            st = i;
            continue;
        }
        i += 1;
    }
    out.push(st..b.len());
    out
}

/// 閉じていない ( で終わる置換基の部分 (`bis(4-chloro-`)。
pub(super) fn open_bracket(x: &str) -> bool {
    let mut depth = 0i32;
    for c in x.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
    }
    depth == 1 && x.ends_with('-')
}

/// 先頭の括弧に対応する閉じ括弧の位置。
pub(super) fn matching_close(x: &str) -> Option<usize> {
    match_close(x, 0)
}

/// `open` 以降で最初に開いた括弧に対応する閉じ括弧の位置。
pub(super) fn match_close(t: &str, open: usize) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in t.bytes().enumerate().skip(open) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}
