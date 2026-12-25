//! CXSMARTS ゲート: 一致数が RDKit 2026.03 (uniquify なし、立体あり) と等しいこと。
//!
//! `corpus/cxsmarts_rdkit.jsonl.gz` のクエリは、SmartReact (MolecularAI, Apache-2.0) の
//! 反応テンプレートの各辺と、RDKit (BSD-3-Clause) の FilterCatalog の SMARTS。相手の
//! 分子は SmartReact の反応例。明示 H を名指しするクエリと立体のクエリは含まない。

use std::io::{BufRead, BufReader};

use molrs::cxsmiles::{parse_cxsmarts, parse_cxsmiles};
use serde_json::Value;

#[test]
fn match_counts_agree_with_rdkit() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/cxsmarts_rdkit.jsonl.gz"
    );
    let file = std::fs::File::open(path).expect("corpus");
    let lines = BufReader::new(flate2::read::GzDecoder::new(file)).lines();
    let (mut n, mut bad) = (0, Vec::new());
    for line in lines {
        let rec: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let (query, target) = (
            rec["query"].as_str().unwrap(),
            rec["target"].as_str().unwrap(),
        );
        let g = parse_cxsmiles(target).unwrap().to_graph().unwrap();
        let q = parse_cxsmarts(query).unwrap_or_else(|e| panic!("{query}: {e}"));
        let found = q.matches(&g).unwrap().len() as u64;
        n += 1;
        if rec["count"] != found {
            bad.push(format!("{query} {target}: {} / {found}", rec["count"]));
        }
    }
    assert!(n > 2000, "{n}");
    assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad.join("\n"));
}
