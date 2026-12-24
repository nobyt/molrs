//! SMILES → 3D → XYZ → 結合予測 → SMILES の往復ゲート。
//!
//! `corpus/struct2name_pubchem.tsv.gz` (PubChem の無作為標本 1,000 分子) の全分子が
//! 元と同じ分子に戻ること。原子の並びと向きは `roundtrip` が乱数で変える。
//! 大きな標本は `examples/xyz_roundtrip.rs` で測る。

use flate2::read::GzDecoder;
use molrs::roundtrip::{roundtrip, Agreement, RoundtripParams};
use std::io::Read;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

fn agreement(smiles: &str) -> Result<Agreement, String> {
    roundtrip(smiles, &RoundtripParams::default())
        .map(|r| r.agreement)
        .map_err(|e| e.to_string())
}

#[test]
fn representative_structures_come_back_exactly() {
    for smiles in [
        "[HH]",
        "[Na+].[Cl-]",
        "C[N+](=O)[O-]",
        "CC(=O)[O-]",
        "CN=[N+]=[N-]",
        "[C-]#[O+]",
        "C[N+]#[C-]",
        "CS(=O)(=O)NP(=O)(O)O",
        "FS(F)(F)(F)(F)F",
        "O=C1C=CC(=O)C=C1",
        "c1ccc2c(c1)[nH]c1ccccc12",
        // 環のひずみ: ビシクロ[1.1.1]ペンタン、キュバン、メタシクロファン
        "C1C2CC1C2",
        "C12C3C4C1C5C2C3C45",
        "C1C2=CC=C3C1=C(C=C2)C(=O)NC3=O",
        // 立体: 四面体、S、二重結合、H だけのイミン、環の cis/trans、擬不斉中心
        "N[C@@H](C)C(=O)O",
        "C[S@](=O)CC",
        "C/C=C/C=C\\C",
        "[H]/N=C(/N)\\C",
        "C[C@H]1CC[C@@H](O)CC1",
        "C[C@H]1CC[C@H](O)CC1",
        "O[C@H](C)[C@@H](Cl)[C@H](C)O",
        "O[C@H](C)[C@H](Cl)[C@H](C)O",
        // 局在したラジカルとして書かれた η5-シクロペンタジエニル
        "[CH]1[CH][CH][CH][CH]1.[CH]1[CH][CH][CH][CH]1.[Fe]",
        "[CH-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2]",
    ] {
        assert_eq!(agreement(smiles), Ok(Agreement::Exact), "{smiles}");
    }
}

/// 等価な極限構造は選びようがないが、別の分子とは区別する。
#[test]
fn equivalent_resonance_forms_are_the_same_molecule() {
    let got = agreement("CCn1cc[n+](C)c1").unwrap();
    assert!(got <= Agreement::Resonance, "{got:?}");
}

#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "slow: run with `cargo test --release --test xyz_roundtrip_gate`"
)]
fn pubchem_sample_comes_back() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/struct2name_pubchem.tsv.gz"
    );
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(path).expect("corpus"))
        .read_to_string(&mut text)
        .expect("gzip");
    let rows: Vec<&str> = text.lines().collect();
    let next = AtomicUsize::new(0);
    let failures = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..std::thread::available_parallelism().map_or(4, |n| n.get()) {
            s.spawn(|| {
                while let Some(row) = rows.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let smiles = row.split('\t').next_back().expect("SMILES column");
                    let got = agreement(smiles);
                    if !matches!(got, Ok(Agreement::Exact | Agreement::Resonance)) {
                        failures.lock().unwrap().push(format!("{got:?}\t{row}"));
                    }
                }
            });
        }
    });
    let failures = failures.into_inner().unwrap();
    assert!(rows.len() >= 1000);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
