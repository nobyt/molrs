//! 逆変換ゲート: corpus/names.jsonl.gz (smiles2iupac が付けた 2013 風の名前) を
//! name2struct で構造に戻し、元の SMILES と molrs InChI で一致するかを見る。
//!
//! 比較は両方とも molrs の InChI なので、InChI 実装の差は入らない。
//! 誤った構造 (wrong) は出さないのが方針。読めない名前 (failed) は段階的に減らす。

use std::collections::BTreeMap;
use std::io::Read;
use std::path::PathBuf;

use flate2::read::GzDecoder;

/// ratchet: 段階ごとに引き上げる。
/// wrong の多くはコーパス側の名前の誤り (OPSIN とは一致する)。例: コーパスは [Na+] を
/// "sodium" と呼ぶが、単独の "sodium" は単体 (中性原子) と読むのが正しい。
/// 6868 -> 6852: 付加水素の残りの水素を最小のロカントに補うようにした (`pyrazolo[4,5-d]pyridazin-4(1H)-one` など
/// 16 件はコーパスの構造の水素の位置が名前と合わず、OPSIN は新しい読みと一致する。OPSIN ゲートは 6802 -> 6822)
const MIN_OK: usize = 6852;
const MAX_WRONG: usize = 570;

#[test]
fn names_roundtrip() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../corpus/names.jsonl.gz");
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(&path).expect("open")).read_to_string(&mut text).expect("gunzip");
    let (mut n, mut ok, mut wrong, mut failed, mut skipped) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut errs: BTreeMap<String, (usize, String)> = BTreeMap::new();
    let mut wrongs = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let smiles = v["s"].as_str().unwrap();
        let Some(name) = v["name"].as_str().filter(|s| !s.is_empty()) else { continue };
        let Ok(want) = molrs::inchi::inchi_of(smiles) else {
            skipped += 1;
            continue;
        };
        n += 1;
        let got = name2struct::parse(name)
            .map_err(|e| e.to_string())
            .and_then(|r| r.to_smiles().map_err(|e| e.to_string()))
            .and_then(|s| molrs::inchi::inchi_of(&s).map(|i| (s, i)).map_err(|e| format!("inchi: {e}")));
        match got {
            Ok((_, i)) if i == want => ok += 1,
            Ok((s, _)) => {
                wrong += 1;
                if wrongs.len() < 40 {
                    wrongs.push(format!("{name}\n      want {smiles}\n      got  {s}"));
                }
            }
            Err(e) => {
                failed += 1;
                let key: String = e.chars().take_while(|&c| c != ':').collect();
                let ent = errs.entry(key).or_insert((0, String::new()));
                ent.0 += 1;
                if ent.1.is_empty() {
                    ent.1 = format!("{name} -> {e}");
                }
            }
        }
    }
    println!("names_roundtrip: ok {ok} / {n} ({:.1}%), wrong {wrong}, failed {failed}, skipped {skipped}", ok as f64 * 100.0 / n as f64);
    let mut ev: Vec<_> = errs.into_iter().collect();
    ev.sort_by_key(|e| std::cmp::Reverse(e.1 .0));
    for (k, (c, ex)) in ev.iter().take(15) {
        println!("  FAIL {c:5} {k}  e.g. {ex}");
    }
    for w in &wrongs {
        println!("  WRONG {w}");
    }
    assert!(ok >= MIN_OK, "ok {ok} < {MIN_OK}");
    assert!(wrong <= MAX_WRONG, "wrong {wrong} > {MAX_WRONG}");
}
