//! 標準入力の CXSMILES (1 行 1 件) を読み、正規化した CXSMILES を書き出す。
//!
//! ```bash
//! echo '*CC* |$R1;;;R2$,Sg:n:1:m:ht|' | cargo run --release -p molrs --example cxsmiles
//! ```
//!
//! - `--lenient`: RDKit が書く空の項目や、閉じの `|` がないなどの崩れを許す
//!   (出力は常に仕様どおりなので、実データの正規化に使える)
//! - `--expand`: 可変部分 (`RG:`, `m:`, `Sg:`, `LN:`) を展開し、1 件の結果をタブ区切りで出す
//! - `--graph`: 分子グラフも構築できるか確かめる
//!
//! 失敗した行は `ERROR\t理由\t入力` として出し、件数を標準エラーに出す。

use std::io::{BufRead, Write};

use molrs::cxsmiles::{parse_cxsmiles, parse_cxsmiles_lenient, ExpandOptions};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let has = |f: &str| args.iter().any(|a| a == f);
    if let Some(a) = args
        .iter()
        .find(|a| !["--lenient", "--expand", "--graph"].contains(&a.as_str()))
    {
        eprintln!("unknown option {a}");
        std::process::exit(2);
    }
    let (lenient, expand, graph) = (has("--lenient"), has("--expand"), has("--graph"));
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let (mut n, mut failed, mut changed) = (0, 0, 0);
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("stdin is UTF-8");
        if line.trim().is_empty() {
            continue;
        }
        n += 1;
        let parsed = if lenient {
            parse_cxsmiles_lenient(&line)
        } else {
            parse_cxsmiles(&line)
        };
        let checked = parsed.and_then(|cx| {
            if graph {
                cx.to_graph()?;
            }
            Ok(cx)
        });
        match checked {
            Ok(cx) => {
                if expand {
                    match cx.expand(&ExpandOptions::default()) {
                        Ok(v) => {
                            let v: Vec<String> = v.iter().map(|x| x.to_string()).collect();
                            writeln!(out, "{}", v.join("\t")).unwrap();
                        }
                        Err(e) => {
                            failed += 1;
                            writeln!(out, "ERROR\t{e}\t{line}").unwrap();
                        }
                    }
                    continue;
                }
                let text = cx.to_string();
                if parse_cxsmiles(&text).as_ref() != Ok(&cx) {
                    changed += 1;
                    writeln!(out, "ERROR\tround trip changed the value: {text}\t{line}").unwrap();
                } else {
                    writeln!(out, "{text}").unwrap();
                }
            }
            Err(e) => {
                failed += 1;
                writeln!(out, "ERROR\t{e}\t{line}").unwrap();
            }
        }
    }
    eprintln!("{n} lines, {failed} failed, {changed} changed by a round trip");
}
