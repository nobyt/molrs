//! Markush ゲート: 化合物が Markush 構造に含まれるかの判定が、RDKit だけで求めた答えと等しいこと。
//!
//! `corpus/markush_rdkit.jsonl.gz` の Markush 構造は MarkushGrapher-2-Datasets (CC BY 4.0) の
//! もの。`rg` は R 基に乱数で選んだメンバーを `RG:` で与え、全組み合わせを組み立てた
//! 正準 SMILES の集合に化合物があるかを答えとする (立体を含む)。`free` は定義のない R 基で、
//! 骨格の次数を固定した部分構造検索から求めた。化合物は、R 基に置換基を入れたものと、
//! それに余分な置換基を付けたり原子を変えたりしたもの。

use std::io::{BufRead, BufReader};

use molrs::cxsmiles::{parse_cxsmiles_lenient, MarkushOptions, MarkushTarget};
use molrs::graph::build_molecule_graph;
use serde_json::Value;

#[test]
fn membership_agrees_with_rdkit() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/markush_rdkit.jsonl.gz"
    );
    let file = std::fs::File::open(path).expect("corpus");
    let lines = BufReader::new(flate2::read::GzDecoder::new(file)).lines();
    let (mut n, mut hits, mut bad) = (0, 0, Vec::new());
    for line in lines {
        let rec: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let cx = rec["markush"].as_str().unwrap();
        // `free` は、`OMe` のようなラベルも任意の基として求めた答え
        let options = MarkushOptions {
            abbreviations: false,
            stereo: rec["kind"] == "rg",
            ..Default::default()
        };
        let markush = parse_cxsmiles_lenient(cx).and_then(|c| c.markush(&options));
        let markush = markush.unwrap_or_else(|e| panic!("{cx}: {e}"));
        for pair in rec["compounds"].as_array().unwrap() {
            let smiles = pair[0].as_str().unwrap();
            let expected = pair[1].as_bool().unwrap();
            let target = MarkushTarget::new(build_molecule_graph(smiles).unwrap());
            n += 1;
            hits += usize::from(expected);
            if markush.is_match(&target).unwrap() != expected {
                bad.push(format!("{cx} {smiles}: expected {expected}"));
            }
        }
    }
    assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad.join("\n"));
    assert!(n > 5000 && hits > 2000, "{n} {hits}");
}
