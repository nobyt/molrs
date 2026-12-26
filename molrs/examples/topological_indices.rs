//! SMILES の位相指数を JSON Lines で出力する。
//!
//! ```bash
//! cargo run --release --example topological_indices -- 'CC(C)C' c1ccccc1
//! cargo run --release --example topological_indices < smiles.txt
//! ```
//!
//! 引数がなければ標準入力から 1 行 1 SMILES で読む。定義できない指数は `null`。

use molrs::graph::build_molecule_graph;
use molrs::topology::topological_indices;
use std::io::{BufRead, Write};

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input: Box<dyn Iterator<Item = String>> = if args.is_empty() {
        Box::new(std::io::stdin().lock().lines().map_while(Result::ok))
    } else {
        Box::new(args.into_iter())
    };
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for smiles in input.filter(|s| !s.trim().is_empty()) {
        let smiles = smiles.trim();
        let record = match build_molecule_graph(smiles) {
            Ok(g) => {
                let values: serde_json::Map<String, serde_json::Value> = topological_indices(&g)
                    .into_iter()
                    .map(|x| (x.name, x.value.into()))
                    .collect();
                serde_json::json!({ "smiles": smiles, "indices": values })
            }
            Err(e) => serde_json::json!({ "smiles": smiles, "error": e.to_string() }),
        };
        writeln!(out, "{record}")?;
    }
    out.flush()
}
