//! 開発用: 「名前<TAB>SMILES<TAB>ほかの読み手の SMILES」を読み、同じ構造かを判定する。
use std::io::BufRead;
fn main() {
    let mut t: std::collections::BTreeMap<&str, usize> = Default::default();
    for l in std::io::stdin().lock().lines().map_while(Result::ok) {
        let f: Vec<&str> = l.split('\t').collect();
        let v = if f.len() < 3 || f[2].is_empty() {
            "unread"
        } else {
            match (molrs::inchi::inchi_of(f[1]), molrs::inchi::inchi_of(f[2])) {
                (Ok(a), Ok(b)) if a == b => "ok",
                (Ok(a), Ok(b)) => {
                    let s = |i: &str| i.split('/').filter(|l| !matches!(l.chars().next(), Some('t' | 'm' | 's' | 'b'))).collect::<Vec<_>>().join("/");
                    if s(&a) == s(&b) { "stereo" } else { "wrong" }
                }
                _ => "error",
            }
        };
        *t.entry(v).or_default() += 1;
        println!("{v}\t{l}");
    }
    eprintln!("{t:?}");
}
