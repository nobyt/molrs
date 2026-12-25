//! 反応 CXSMARTS 実行ゲート: 生成物が RDKit 2026.03 の `RunReactants` と一致すること。
//!
//! `corpus/cxreact_rdkit.jsonl.gz` のクエリは SmartReact (MolecularAI, Apache-2.0) の
//! 反応テンプレートと、AiZynthFinder の USPTO retro テンプレート (MIT)。反応物は
//! SmartReact の反応例と `corpus/corpus.jsonl` の分子。生成物は RDKit の InChI で持つ。
//!
//! 立体を指定した反応物クエリは含まない。molrs は分子側に立体が書かれていなければ
//! 一致させないが、RDKit の `RunReactants` は既定で立体を見ないため。

use std::io::{BufRead, BufReader};

use molrs::cxsmiles::{parse_cxsmarts, parse_cxsmiles, CxSmiles};
use serde_json::Value;

#[test]
fn products_agree_with_rdkit() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/cxreact_rdkit.jsonl.gz"
    );
    let file = std::fs::File::open(path).expect("corpus");
    let lines = BufReader::new(flate2::read::GzDecoder::new(file)).lines();
    let (mut n, mut bad) = (0, Vec::new());
    for line in lines {
        let rec: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let query = rec["query"].as_str().unwrap();
        let molecules: Vec<CxSmiles> = rec["reactants"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| parse_cxsmiles(s.as_str().unwrap()).expect("reactant"))
            .collect();
        let refs: Vec<&CxSmiles> = molecules.iter().collect();
        let q = parse_cxsmarts(query).unwrap_or_else(|e| panic!("{query}: {e}"));
        n += 1;
        let inchi = |x: &CxSmiles| {
            let g = x.to_graph().ok()?;
            molrs::inchi::to_inchi(&g).ok()
        };
        let sets = match q.run(&refs) {
            Ok(sets) => sets,
            Err(e) => {
                bad.push(format!("{query} {:?}: {e}", rec["reactants"]));
                continue;
            }
        };
        let mut found: Vec<Vec<String>> = Vec::new();
        for set in &sets {
            let mut keys: Vec<String> = set.iter().filter_map(inchi).collect();
            keys.sort();
            found.push(keys);
        }
        found.sort();
        let want: Vec<Vec<String>> = rec["products"]
            .as_array()
            .unwrap()
            .iter()
            .map(|set| {
                let keys = set.as_array().unwrap().iter();
                keys.map(|k| k.as_str().unwrap().to_string()).collect()
            })
            .collect();
        if found != want {
            bad.push(format!(
                "{query} {:?}:\n  rdkit {want:?}\n  molrs {found:?}",
                rec["reactants"]
            ));
        }
    }
    assert!(n > 500, "{n}");
    assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad.join("\n"));
}
