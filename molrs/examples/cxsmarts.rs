//! 標準入力の CXSMILES (1 行 1 件) を CXSMARTS のクエリと照合する。
//!
//! ```bash
//! echo 'CC(O)c1ccccc1' | cargo run --release -p molrs --example cxsmarts -- '[#6] |s:0:3|' '[OH]'
//! ```
//!
//! 出力は 1 行につき 1 分子で、クエリごとの一致数をタブ区切りで並べる
//! (向きの違う一致も別に数える)。読めない分子の行は `ERROR`。

use std::io::BufRead;

use molrs::cxsmiles::{parse_cxsmarts, parse_cxsmiles_lenient, CxSmarts};

fn main() {
    let fail = |e: String| -> ! {
        eprintln!("{e}");
        std::process::exit(2);
    };
    let queries: Vec<CxSmarts> = std::env::args()
        .skip(1)
        .map(|q| parse_cxsmarts(&q).unwrap_or_else(|e| fail(e.to_string())))
        .collect();
    if queries.is_empty() {
        fail("usage: cxsmarts QUERY...".into());
    }
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("stdin is UTF-8");
        let Ok(g) = parse_cxsmiles_lenient(&line).and_then(|cx| cx.to_graph()) else {
            println!("ERROR");
            continue;
        };
        let counts: Vec<String> = queries
            .iter()
            .map(|q| match q.matches(&g) {
                Ok(m) => m.len().to_string(),
                Err(e) => fail(e.to_string()),
            })
            .collect();
        println!("{}", counts.join("\t"));
    }
}
