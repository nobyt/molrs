//! 読めない名前の、原因になっている所を探す。

use std::ops::Range;

/// 試し読みの回数の上限 (名前 1 つの読みには時間の上限があるが、括弧の数だけ繰り返すため)。
const MAX_TRIALS: usize = 24;

/// 読めない名前 `name` の中で、原因になっている括弧の中身の範囲 (バイト位置)。
///
/// 括弧で囲まれた置換基を 1 つずつ `methyl` に置き換え、読めるようになれば原因はその括弧の中にある。
/// いちばん内側まで下りて、その中身の範囲を返す。名前が読めるとき、原因が括弧の外か 2 つ以上の括弧に
/// あるときは `None`。
///
/// ```
/// let name = "1-[4-(foobaryl)phenyl]ethanone";
/// let part = name2struct::unread_part(name).unwrap();
/// assert_eq!(&name[part], "foobaryl");
/// assert_eq!(name2struct::unread_part("propan-2-ol"), None);
/// ```
pub fn unread_part(name: &str) -> Option<Range<usize>> {
    if reads(name) {
        return None;
    }
    let mut trials = 0;
    let mut found = None;
    let mut within = 0..name.len();
    'deeper: loop {
        for (open, close) in top_brackets(&name[within.clone()]) {
            let part = within.start + open + 1..within.start + close;
            if !substituent_like(&name[part.clone()]) {
                continue;
            }
            trials += 1;
            if trials > MAX_TRIALS {
                return found;
            }
            if reads(&format!("{}methyl{}", &name[..part.start], &name[part.end..])) {
                found = Some(part.clone());
                within = part;
                continue 'deeper;
            }
        }
        return found;
    }
}

fn reads(name: &str) -> bool {
    crate::parse(name).is_ok_and(|r| r.to_smiles().is_ok())
}

/// 深さ 0 の括弧 (開き括弧と閉じ括弧の位置)。釣り合わなければ空。
fn top_brackets(s: &str) -> Vec<(usize, usize)> {
    let mut out = vec![];
    let (mut depth, mut start) = (0usize, 0);
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => {
                if depth == 0 {
                    start = i;
                }
                depth += 1;
            }
            ')' | ']' | '}' => {
                if depth == 0 {
                    return vec![];
                }
                depth -= 1;
                if depth == 0 {
                    out.push((start, i));
                }
            }
            _ => {}
        }
    }
    out
}

/// 置換基らしい中身か (立体記述子・縮合記述子・ロカントだけの括弧ではない)。
fn substituent_like(inner: &str) -> bool {
    inner.chars().filter(char::is_ascii_alphabetic).count() >= 4 && (inner.contains("yl") || inner.ends_with('o'))
}

#[cfg(test)]
mod tests {
    use super::unread_part;

    fn part(name: &str) -> Option<&str> {
        unread_part(name).map(|r| &name[r])
    }

    #[test]
    fn finds_the_innermost_unreadable_group() {
        assert_eq!(part("N-[(4-chlorophenyl)methyl]-2-[3-(quxyl)phenoxy]acetamide"), Some("quxyl"));
        // 括弧の外が読めない
        assert_eq!(part("2-(4-chlorophenyl)quxane"), None);
        // 読める名前、釣り合わない括弧、ASCII でない文字
        assert_eq!(part("2-(4-chlorophenyl)ethanol"), None);
        assert_eq!(part("2-(quxyl))ethanol"), None);
        assert_eq!(part("2-(é-quxyl)ethanol"), Some("é-quxyl"));
    }
}
