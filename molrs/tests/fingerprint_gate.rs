//! RDKit 互換性ゲート: corpus/maccs_fixture.jsonl.gz 等と molrs::fingerprint を
//! 7,453 分子で突き合わせる。

use flate2::read::GzDecoder;
use std::io::Read;
use std::path::PathBuf;

fn load_jsonl_gz(name: &str) -> Vec<serde_json::Value> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join(name);
    let file = std::fs::File::open(&path)
        .unwrap_or_else(|e| panic!("cannot open {}: {e}", path.display()));
    let mut text = String::new();
    GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("gunzip");
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).expect("fixture line"))
        .collect()
}

#[test]
fn maccs_matches_rdkit_corpus() {
    let dump = load_jsonl_gz("corpus/maccs_fixture.jsonl.gz");
    assert!(dump.len() > 7000, "fixture looks truncated: {}", dump.len());

    let mut failures = Vec::new();
    for rec in &dump {
        let smiles = rec["s"].as_str().expect("s");
        let expected: Vec<usize> = rec["maccs"]
            .as_array()
            .expect("maccs")
            .iter()
            .map(|v| v.as_u64().expect("bit") as usize)
            .collect();
        let g = molrs::graph::build_molecule_graph(smiles)
            .unwrap_or_else(|e| panic!("{smiles}: build error: {e}"));
        let got: Vec<usize> = molrs::fingerprint::maccs_keys(&g).on_bits().collect();
        if got != expected {
            if failures.len() < 20 {
                failures.push(format!("{smiles}: got {got:?}, expected {expected:?}"));
            }
        }
    }
        assert!(
        failures.is_empty(),
        "MACCS mismatches ({} shown):\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn morgan_matches_rdkit_corpus() {
    use molrs::fingerprint::{morgan_bits, MorganOptions};

    let dump = load_jsonl_gz("corpus/morgan_fixture.jsonl.gz");
    assert!(dump.len() > 7000, "fixture looks truncated: {}", dump.len());

    let ecfp4_opts = MorganOptions::default();
    let fcfp4_opts = MorganOptions {
        use_features: true,
        ..Default::default()
    };
    let chiral_opts = MorganOptions {
        use_chirality: true,
        ..Default::default()
    };

    let mut failures = Vec::new();
    for rec in &dump {
        let smiles = rec["s"].as_str().expect("s");
        let g = molrs::graph::build_molecule_graph(smiles)
            .unwrap_or_else(|e| panic!("{smiles}: build error: {e}"));

        for (label, opts, key) in [
            ("ecfp4", &ecfp4_opts, "ecfp4"),
            ("fcfp4", &fcfp4_opts, "fcfp4"),
            ("chiral", &chiral_opts, "chiral"),
        ] {
            let expected: Vec<usize> = rec[key]
                .as_array()
                .expect(key)
                .iter()
                .map(|v| v.as_u64().expect("bit") as usize)
                .collect();
            let got: Vec<usize> = morgan_bits(&g, opts).unwrap().on_bits().collect();
            if got != expected && failures.len() < 20 {
                failures.push(format!("{smiles} [{label}]: got {got:?}, expected {expected:?}"));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "Morgan mismatches ({} shown):\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn atom_pair_and_torsion_match_rdkit_corpus() {
    use molrs::fingerprint::{
        atom_pair_bits, topological_torsion_bits, AtomPairOptions, TopologicalTorsionOptions,
    };

    let dump = load_jsonl_gz("corpus/ap_tt_fixture.jsonl.gz");
    assert!(dump.len() > 7000, "fixture looks truncated: {}", dump.len());

    let ap_opts = AtomPairOptions::default();
    let tt_opts = TopologicalTorsionOptions::default();
    let mut failures = Vec::new();

    for rec in &dump {
        let smiles = rec["s"].as_str().expect("s");
        let g = molrs::graph::build_molecule_graph(smiles)
            .unwrap_or_else(|e| panic!("{smiles}: build error: {e}"));

        let ap_exp: Vec<usize> = rec["ap"]
            .as_array()
            .expect("ap")
            .iter()
            .map(|v| v.as_u64().expect("bit") as usize)
            .collect();
        let ap_got: Vec<usize> = atom_pair_bits(&g, &ap_opts).unwrap().on_bits().collect();
        if ap_got != ap_exp && failures.len() < 20 {
            failures.push(format!("{smiles} [ap]: got {ap_got:?}, expected {ap_exp:?}"));
        }

        let tt_exp: Vec<usize> = rec["tt"]
            .as_array()
            .expect("tt")
            .iter()
            .map(|v| v.as_u64().expect("bit") as usize)
            .collect();
        let tt_got: Vec<usize> = topological_torsion_bits(&g, &tt_opts)
            .unwrap()
            .on_bits()
            .collect();
        if tt_got != tt_exp && failures.len() < 20 {
            failures.push(format!("{smiles} [tt]: got {tt_got:?}, expected {tt_exp:?}"));
        }
    }
    assert!(
        failures.is_empty(),
        "AP/TT mismatches ({} shown):\n{}",
        failures.len(),
        failures.join("\n")
    );
}
