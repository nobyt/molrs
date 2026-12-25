//! 反応 CXSMARTS を反応物に当てはめ、生成物を書き出す。
//!
//! ```bash
//! cargo run --release -p molrs --example cxreact -- '[C:1][OH:2]>>[C:1][NH2:2]' CCO
//! ```
//!
//! 引数で渡した場合は、一致ごとに 1 行、生成物の成分を `.` でつないで出す。
//!
//! - `--pairs`: 標準入力の各行を `クエリ<TAB>反応物<TAB>反応物...` として処理し、
//!   1 行に 1 件の結果を出す (一致ごとの生成物をタブ区切り)。読めない行は `ERROR`

use std::io::BufRead;

use molrs::cxsmiles::{parse_cxsmarts_lenient, parse_cxsmiles_lenient, CxSmiles};

fn run(query: &str, molecules: &[&str]) -> Result<Vec<String>, String> {
    let q = parse_cxsmarts_lenient(query).map_err(|e| e.to_string())?;
    let mols: Vec<CxSmiles> = molecules
        .iter()
        .map(|m| parse_cxsmiles_lenient(m).map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    let refs: Vec<&CxSmiles> = mols.iter().collect();
    let sets = q.run(&refs).map_err(|e| e.to_string())?;
    let line = |set: &Vec<CxSmiles>| {
        let parts: Vec<String> = set.iter().map(|x| x.to_string()).collect();
        parts.join(".")
    };
    Ok(sets.iter().map(line).collect())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    match args[..] {
        ["--pairs"] => {
            for line in std::io::stdin().lock().lines() {
                let line = line.expect("stdin is UTF-8");
                let fields: Vec<&str> = line.split('\t').collect();
                match run(fields[0], &fields[1..]) {
                    Ok(sets) => println!("{}", sets.join("\t")),
                    Err(e) => println!("ERROR\t{e}"),
                }
            }
        }
        [query, ref molecules @ ..] if !molecules.is_empty() => match run(query, molecules) {
            Ok(sets) => sets.iter().for_each(|s| println!("{s}")),
            Err(e) => {
                eprintln!("{e}");
                std::process::exit(1)
            }
        },
        _ => {
            eprintln!("usage: cxreact QUERY MOLECULE... | --pairs");
            std::process::exit(2)
        }
    }
}
