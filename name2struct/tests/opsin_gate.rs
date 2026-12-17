//! OPSIN 差分ゲート: tools/opsin_fixture.py が OPSIN 2.9.0 で作った {name, opsin} と
//! name2struct の構造を molrs InChI で比べる。
//!
//! OPSIN の出力はリポジトリに含めない。ファイルは $NAME2STRUCT_OPSIN
//! (既定 ~/.cache/name2struct/opsin.jsonl.gz) から読み、無ければこのテストは飛ばす。
//!
//! OPSIN が読めなかった名前 (opsin = "") は飛ばす。テストでは JVM を使わない。
//! names_roundtrip と違って名前の側に誤りは少ないので、wrong は本当の誤りに近い。
//! ただし OPSIN の既定 (アミノ酸を L とするなど) とは意図的に違うものもある。

use std::collections::BTreeMap;
use std::io::Read;
use std::path::PathBuf;

use flate2::read::GzDecoder;

/// ratchet: 段階ごとに引き上げる。
const MIN_OK: usize = 6710;
const MAX_WRONG: usize = 118;

#[test]
fn opsin_gate() {
    let path = std::env::var_os("NAME2STRUCT_OPSIN").map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from(std::env::var_os("HOME").unwrap_or_default()).join(".cache/name2struct/opsin.jsonl.gz")
    });
    if !path.exists() {
        eprintln!("opsin_gate: {} not found; skipped (run tools/opsin_fixture.py)", path.display());
        return;
    }
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(&path).expect("open")).read_to_string(&mut text).expect("gunzip");
    let (mut n, mut ok, mut wrong, mut failed, mut skipped) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut errs: BTreeMap<String, (usize, String)> = BTreeMap::new();
    let mut wrongs = Vec::new();
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let name = v["name"].as_str().unwrap();
        let opsin = v["opsin"].as_str().unwrap_or("");
        let Some(want) = Some(opsin).filter(|s| !s.is_empty()).and_then(|s| molrs::inchi::inchi_of(s).ok()) else {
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
                wrongs.push(format!("{name}\n      opsin {opsin}\n      got   {s}"));
            }
            Err(e) => {
                failed += 1;
                let key = e.split(':').next().unwrap_or("").to_string();
                let ent = errs.entry(key).or_insert((0, String::new()));
                ent.0 += 1;
                if ent.1.is_empty() {
                    ent.1 = format!("{name} -> {e}");
                }
            }
        }
    }
    println!(
        "opsin_gate: ok {ok} / {n} ({:.1}%), wrong {wrong}, failed {failed}, skipped {skipped}",
        ok as f64 * 100.0 / n.max(1) as f64
    );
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
