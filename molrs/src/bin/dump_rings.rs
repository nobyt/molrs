//! S1.4 開発用: コーパス全分子の ring_atom_sets を JSONL で出力する。
//! tools/compare_rings.py が RDKit ダンプと突き合わせる。

use std::io::{BufRead, Write};

fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn main() {
    let stdin = std::io::stdin();
    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    for line in stdin.lock().lines() {
        let line = line.expect("stdin");
        let smiles = line.trim();
        if smiles.is_empty() {
            continue;
        }
        match molrs::graph::build_molecule_graph(smiles) {
            Ok(g) => {
                let rings: Vec<String> = g
                    .ring_atom_sets
                    .iter()
                    .map(|r| {
                        let items: Vec<String> = r.iter().map(|a| a.to_string()).collect();
                        format!("[{}]", items.join(","))
                    })
                    .collect();
                writeln!(
                    out,
                    "{{\"s\":{},\"r\":[{}]}}",
                    json_str(smiles),
                    rings.join(",")
                )
                .unwrap();
            }
            Err(e) => {
                writeln!(
                    out,
                    "{{\"s\":{},\"error\":{}}}",
                    json_str(smiles),
                    json_str(&e.to_string())
                )
                .unwrap();
            }
        }
    }
}
