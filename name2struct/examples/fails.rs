//! 開発用: corpus/names.jsonl.gz のうち読めない・誤る名前を TSV で書き出す。
//!
//! ```text
//! cargo run --release -p name2struct --example fails > fails.tsv
//! ```

use std::io::Read;

fn main() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/names.jsonl.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    for line in text.lines() {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let (s, name) = (v["s"].as_str().unwrap(), v["name"].as_str().unwrap_or(""));
        if name.is_empty() {
            continue;
        }
        let want = molrs::inchi::inchi_of(s).unwrap_or_default();
        let got = name2struct::parse(name)
            .map_err(|e| e.to_string())
            .and_then(|r| r.to_smiles().map_err(|e| e.to_string()));
        match got {
            Ok(g) => {
                if molrs::inchi::inchi_of(&g).unwrap_or_default() != want {
                    println!("WRONG\t{name}\t{s}\t{g}");
                }
            }
            Err(e) => println!("FAIL\t{name}\t{s}\t{e}"),
        }
    }
}
