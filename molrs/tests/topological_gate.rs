//! 位相指数ゲート: `corpus/topological_indices.jsonl.gz` (mordred / RDKit /
//! 独立な Python 参照実装の値。採取は `tools/topological_oracle.py`) との全数照合と、
//! 文献値・不変性・未定義値の扱いの検査。

use flate2::read::GzDecoder;
use molrs::graph::build_molecule_graph;
use molrs::topology::{topological_index, topological_indices, topological_indices_of, Family};
use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::path::PathBuf;

/// バックミンスターフラーレン
const C60: &str = "c12c3c4c5c1c6c7c8c2c9c1c3c2c3c4c4c%10c5c5c6c6c7c7c%11c8c9c8c9c1c2c1c2c3c4c3c4c%10c5c5c6c6c7c7c%11c8c8c9c1c1c2c3c2c4c5c6c3c7c8c1c23";

fn values(smiles: &str) -> HashMap<String, Option<f64>> {
    let g = build_molecule_graph(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
    topological_indices(&g)
        .into_iter()
        .map(|x| (x.name, x.value))
        .collect()
}

fn close(a: Option<f64>, b: Option<f64>, tol: f64) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => (a - b).abs() <= tol * a.abs().max(1.0),
        (None, None) => true,
        _ => false,
    }
}

#[test]
fn matches_reference_values() {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../corpus/topological_indices.jsonl.gz");
    let file = std::fs::File::open(&path).expect("open fixture");
    let mut text = String::new();
    GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("gunzip");

    let mut covered = HashSet::new();
    let mut names = HashSet::new();
    let mut failures = Vec::new();
    let mut checked = 0usize;
    for line in text.lines() {
        let record: serde_json::Value = serde_json::from_str(line).expect("json");
        let smiles = record["s"].as_str().expect("s");
        let ours = values(smiles);
        for (name, reference) in record["v"].as_object().expect("v") {
            // 迂回行列の対角は常に 0 なので SM1_Dt は提供しない
            if name == "SM1_Dt" {
                continue;
            }
            let value = ours
                .get(name)
                .unwrap_or_else(|| panic!("missing index {name}"));
            covered.insert(name.clone());
            checked += 1;
            if !close(reference.as_f64(), *value, 1e-6) {
                failures.push(format!("{smiles}: {name} {value:?} != {reference}"));
            }
        }
        names.extend(ours.into_keys());
    }
    assert!(checked > 150_000, "fixture looks truncated: {checked}");
    let mut unchecked: Vec<_> = names.difference(&covered).collect();
    unchecked.sort();
    assert!(
        unchecked.is_empty(),
        "indices without a reference: {unchecked:?}"
    );
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures[..failures.len().min(30)].join("\n")
    );
}

#[test]
fn literature_values() {
    for (smiles, name, expected) in [
        ("CCCC", "WPath", 10.0),
        ("CC(C)C", "WPath", 9.0),
        ("c1ccccc1", "Kirchhoff", 17.5), // (n^3 - n) / 12
        ("CCCCCCCC", "HosoyaZ", 34.0),   // Fibonacci 数
        ("CCCCCCCC", "MerrifieldSimmons", 55.0),
        ("c1ccc2cc3ccccc3cc2c1", "PerfectMatchings", 4.0),
        ("c1ccc2c(c1)ccc1ccccc12", "PerfectMatchings", 5.0),
        (C60, "WPath", 8340.0),
        (C60, "PerfectMatchings", 12500.0),
        (C60, "HosoyaZ", 1417036634543488.0),
    ] {
        let g = build_molecule_graph(smiles).unwrap();
        let v = topological_index(&g, name);
        assert!(close(Some(expected), v, 1e-9), "{smiles} {name}: {v:?}");
    }
}

#[test]
fn independent_of_atom_order_and_kekule_form() {
    for (a, b) in [
        ("Cc1ccccc1C", "CC1=C(C)C=CC=C1"),
        ("Cc1ccccc1C", "CC=1C(C)=CC=CC1"),
        ("c1ccc2nnccc2c1", "C1=CC2=CC=NN=C2C=C1"),
        ("c1ccc2nnccc2c1", "N1=NC2=CC=CC=C2C=C1"),
        ("CC(=O)Oc1ccccc1C(=O)O", "OC(=O)C1=CC=CC=C1OC(C)=O"),
        ("[2H]C([2H])([2H])O", "OC"),
    ] {
        let (x, y) = (values(a), values(b));
        for (name, v) in &x {
            assert!(
                close(*v, y[name], 1e-9),
                "{a} / {b}: {name} {v:?} {:?}",
                y[name]
            );
        }
    }
}

#[test]
fn undefined_values_are_none() {
    // 非連結: 距離の和は未定義、次数の和は定義できる
    let salt = values("CC[NH3+].[Cl-]");
    for name in ["WPath", "BalabanJ", "Kirchhoff", "SpMax_Dt", "ETA_alpha"] {
        assert_eq!(salt[name], None, "{name}");
    }
    assert_eq!(salt["Zagreb1"], Some(6.0));
    assert_eq!(salt["WPol"], Some(0.0));
    // 全原子の特性が等しければ Moran/Geary 係数の分母は 0
    assert_eq!(values("[H][H]")["MATS1Z"], None);
    // 名前の並びは分子によらず一定で重複がなく、値は全て有限
    let list = |s: &str| -> Vec<String> {
        topological_indices(&build_molecule_graph(s).unwrap())
            .into_iter()
            .map(|x| {
                assert!(x.value.is_none_or(f64::is_finite), "{s}: {}", x.name);
                x.name
            })
            .collect()
    };
    let expected = list("CCO");
    assert_eq!(
        expected.iter().collect::<HashSet<_>>().len(),
        expected.len()
    );
    for smiles in [
        "*",
        "[Na+].[Cl-]",
        "[H+]",
        "[H][H]",
        "[He]",
        "C*",
        "[U]",
        "[2H]C",
    ] {
        assert_eq!(list(smiles), expected, "{smiles}");
    }
}

#[test]
fn family_selection() {
    let g = build_molecule_graph("CCO").unwrap();
    let only = topological_indices_of(&g, &[Family::Degree]);
    assert!(!only.is_empty() && only.iter().all(|x| x.family == Family::Degree));
    assert_eq!(topological_index(&g, "NoSuchIndex"), None);
}
