//! 開発用: 読めない名前のうち、原因になっている括弧の中身を探す。
//! 括弧で囲まれた置換基を `methyl` に置き換えて読めるようになれば、その括弧の中に原因がある。
//! いちばん内側まで下りて、その中身 (と、括弧を全部置き換えても読めないときは骨格) を出す。
//!
//! ```text
//! cut -f4 fails.tsv | cargo run --release -p name2struct --example culprit > culprit.tsv
//! ```

use std::io::BufRead;

fn parses(name: &str) -> bool {
    name2struct::parse(name).is_ok_and(|r| r.to_smiles().is_ok())
}

/// 深さ 0 の括弧の範囲 (開き括弧の位置, 閉じ括弧の位置)。
fn top_brackets(s: &str) -> Vec<(usize, usize)> {
    let mut out = vec![];
    let mut depth = 0;
    let mut start = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => {
                if depth == 0 {
                    start = i;
                }
                depth += 1;
            }
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    out.push((start, i));
                }
                if depth < 0 {
                    return vec![];
                }
            }
            _ => {}
        }
    }
    out
}

/// 置換基らしい括弧か (中身が英字を含み、縮合記述子・立体記述子・ロカントだけではない)。
fn substituent_like(inner: &str) -> bool {
    inner.chars().filter(|c| c.is_ascii_alphabetic()).count() >= 4 && inner.contains("yl") || inner.ends_with("o") && inner.len() > 4
}

/// 名前 `name` の中の範囲 `lo..hi` (括弧の中身) に原因があるとき、さらに内側を探す。
fn locate(name: &str, lo: usize, hi: usize) -> String {
    let inner = &name[lo..hi];
    for (a, b) in top_brackets(inner) {
        let x = &inner[a + 1..b];
        if !substituent_like(x) {
            continue;
        }
        let trial = format!("{}{}{}", &name[..lo + a + 1], "methyl", &name[lo + b..]);
        if parses(&trial) {
            return locate(name, lo + a + 1, lo + b);
        }
    }
    inner.to_string()
}

fn main() {
    for line in std::io::stdin().lock().lines() {
        let name = line.unwrap();
        if name.is_empty() || parses(&name) {
            continue;
        }
        // 置換基の括弧をひとつずつ置き換える
        let mut found = None;
        for (a, b) in top_brackets(&name) {
            let x = &name[a + 1..b];
            if !substituent_like(x) {
                continue;
            }
            let trial = format!("{}methyl{}", &name[..a + 1], &name[b..]);
            if parses(&trial) {
                found = Some(locate(&name, a + 1, b));
                break;
            }
        }
        let culprit = found.unwrap_or_else(|| {
            // 骨格: 括弧を全部 methyl にした名前
            let mut s = name.clone();
            for (a, b) in top_brackets(&name).into_iter().rev() {
                if substituent_like(&name[a + 1..b]) {
                    s = format!("{}methyl{}", &s[..a + 1], &s[b..]);
                }
            }
            format!("TOP:{s}")
        });
        println!("{name}\t{culprit}");
    }
}
