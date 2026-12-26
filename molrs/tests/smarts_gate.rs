//! SMARTS ゲート: 人工の式と分子で、一致する原子の組が RDKit 2026.03 と等しいこと。
//!
//! `corpus/smarts_synthetic.jsonl.gz` は、断片を乱数でつないだ分子と、その部分構造から
//! 乱数で作った式 (論理演算、入れ子の再帰 SMARTS、環閉じ、`.`) に、RDKit が AddHs 済みの
//! 分子で返す一致を付けたもの。`D` と `h` は同じ意味になる `d` と `H` に直して照合した。

use std::io::{BufRead, BufReader};

use molrs::graph::build_molecule_graph;
use molrs::smarts::{parse_smarts, smarts_has_match, smarts_matches, MolView};
use serde_json::Value;

#[test]
fn matches_agree_with_rdkit() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/smarts_synthetic.jsonl.gz"
    );
    let file = std::fs::File::open(path).expect("corpus");
    let lines = BufReader::new(flate2::read::GzDecoder::new(file)).lines();
    let (mut n, mut hits, mut bad) = (0, 0, Vec::new());
    for line in lines {
        let rec: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let smarts = rec["smarts"].as_str().unwrap();
        let query = parse_smarts(smarts).unwrap_or_else(|e| panic!("{smarts}: {e}"));
        let query = query.with_smallest_ring_sizes();
        for target in rec["targets"].as_array().unwrap() {
            let smiles = target[0].as_str().unwrap();
            let expected: Vec<Vec<usize>> = serde_json::from_value(target[1].clone()).unwrap();
            let view = MolView::build(&build_molecule_graph(smiles).unwrap());
            let mut found = smarts_matches(&view, &query);
            found.sort_unstable();
            n += 1;
            hits += usize::from(!expected.is_empty());
            if found != expected || smarts_has_match(&view, &query) == expected.is_empty() {
                bad.push(format!("{smarts} {smiles}: {expected:?} / {found:?}"));
            }
        }
    }
    assert!(n > 5000 && hits > 1500, "{n} {hits}");
    assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad.join("\n"));
}
