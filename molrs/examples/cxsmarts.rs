//! CXSMARTS のクエリを CXSMILES の分子や反応と照合する。
//!
//! ```bash
//! echo 'CC(O)c1ccccc1' | cargo run --release -p molrs --example cxsmarts -- '[#6] |s:0:3|' '[OH]'
//! ```
//!
//! 標準入力の 1 行を 1 分子 (か 1 反応) とし、クエリごとの一致数をタブ区切りで出す
//! (向きの違う一致も別に数える)。読めない分子の行は `ERROR`、照合できないクエリは `-`。
//!
//! - `--file FILE`: クエリを引数ではなくファイル (1 行 1 件) から読む
//! - `--pairs`: 標準入力の各行を `クエリ<TAB>分子` として照合する
//! - `--check`: 標準入力の CXSMARTS を読み、原子数と仕様どおりに書き直した式を出す

use std::io::BufRead;

use molrs::cxsmiles::{parse_cxsmarts_lenient, parse_cxsmiles_lenient, CxSmarts, CxSmiles};
use molrs::{graph::MoleculeGraph, ChemError};

fn target(line: &str) -> Result<(CxSmiles, MoleculeGraph), ChemError> {
    let cx = parse_cxsmiles_lenient(line)?;
    let g = cx.to_graph()?;
    Ok((cx, g))
}

fn count(q: &CxSmarts, (cx, g): &(CxSmiles, MoleculeGraph)) -> String {
    let found = match cx.reaction {
        Some(_) => q.matches_reaction(cx),
        None => q.matches(g),
    };
    found.map_or("-".into(), |m| m.len().to_string())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let lines = std::io::stdin().lock().lines();
    let mut lines = lines.map(|l| l.expect("stdin is UTF-8"));
    let read = |q: &str| {
        parse_cxsmarts_lenient(q).unwrap_or_else(|e| {
            eprintln!("{e}");
            std::process::exit(2)
        })
    };
    let queries: Vec<CxSmarts> = match args[..] {
        [] => {
            eprintln!("usage: cxsmarts QUERY... | --file FILE | --pairs | --check");
            std::process::exit(2)
        }
        ["--check"] => {
            for line in lines {
                match parse_cxsmarts_lenient(&line) {
                    Ok(q) => println!("OK\t{}\t{q}", q.pattern.atoms.len()),
                    Err(e) => println!("ERROR\t{e}"),
                }
            }
            return;
        }
        ["--pairs"] => {
            for line in lines {
                let (q, t) = line.split_once('\t').expect("QUERY<TAB>TARGET");
                match (parse_cxsmarts_lenient(q), target(t)) {
                    (Ok(q), Ok(t)) => println!("{}", count(&q, &t)),
                    _ => println!("ERROR"),
                }
            }
            return;
        }
        ["--file", file] => {
            let text = std::fs::read_to_string(file).expect("readable query file");
            text.lines().map(read).collect()
        }
        _ => args.iter().copied().map(read).collect(),
    };
    lines.by_ref().for_each(|line| match target(&line) {
        Ok(t) => {
            let counts: Vec<String> = queries.iter().map(|q| count(q, &t)).collect();
            println!("{}", counts.join("\t"));
        }
        Err(_) => println!("ERROR"),
    });
}
