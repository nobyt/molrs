//! SMARTS ゲート: 人工の式と分子で、一致する原子の組が RDKit 2026.03 と等しいこと。
//!
//! `corpus/smarts_synthetic.jsonl.gz` は、断片を乱数でつないだ分子と、その部分構造から
//! 乱数で作った式 (論理演算、入れ子の再帰 SMARTS、環閉じ、`.`) に、RDKit が AddHs 済みの
//! 分子で返す一致を付けたもの。`D` と `h` は同じ意味になる `d` と `H` に直して照合した。
//!
//! `corpus/smarts_stereo.jsonl.gz` は `@` と `/` `\` を含む式を `useChirality` で照合したもの。
//! RDKit の答えが `$(...)` で囲むだけで変わる再帰 SMARTS と、P-H の中心は含まない。

use std::io::{BufRead, BufReader};

use molrs::graph::{build_molecule_graph, MoleculeGraph};
use molrs::smarts::{
    parse_smarts, smarts_has_match, smarts_matches, smarts_matches_with_stereo, MolView,
    SmartsPattern,
};
use serde_json::Value;

/// コーパスの全組で `find` の一致が RDKit と等しいことを確かめ、(組, 一致のある組) を返す。
fn compare(
    corpus: &str,
    find: impl Fn(&MoleculeGraph, &SmartsPattern) -> Vec<Vec<usize>>,
) -> (usize, usize) {
    let path = format!("{}/../corpus/{corpus}", env!("CARGO_MANIFEST_DIR"));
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
            let mut found = find(&build_molecule_graph(smiles).unwrap(), &query);
            found.sort_unstable();
            n += 1;
            hits += usize::from(!expected.is_empty());
            if found != expected {
                bad.push(format!("{smarts} {smiles}: {expected:?} / {found:?}"));
            }
        }
    }
    assert!(bad.is_empty(), "{} of {n}\n{}", bad.len(), bad.join("\n"));
    (n, hits)
}

#[test]
fn matches_agree_with_rdkit() {
    let (n, hits) = compare("smarts_synthetic.jsonl.gz", |g, query| {
        let view = MolView::build(g);
        let found = smarts_matches(&view, query);
        assert_eq!(smarts_has_match(&view, query), !found.is_empty());
        found
    });
    assert!(n > 5000 && hits > 1500, "{n} {hits}");
}

#[test]
fn stereo_matches_agree_with_rdkit() {
    let (n, hits) = compare("smarts_stereo.jsonl.gz", smarts_matches_with_stereo);
    assert!(n > 4000 && hits > 1500, "{n} {hits}");
}
