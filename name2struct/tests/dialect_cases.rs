//! 方言ケース: tests/data/dialect_cases.jsonl の名前ごとに、方言の積集合が
//! `in` を全部含み `out` を 1 つも含まないこと、`feature` の種類の特徴が出ること、
//! `smiles` があれば構造が一致することを見る。
//!
//! 方言の略記: 1979, 1993, PIN (2013 PIN), GIN (2013 GIN), PubChem, CAS。

use name2struct::dialect::Dialect;

fn dialect(tag: &str) -> Dialect {
    match tag {
        "1979" => Dialect::Iupac1979,
        "1993" => Dialect::Iupac1993,
        "PIN" => Dialect::Iupac2013Pin,
        "GIN" => Dialect::Iupac2013Gin,
        "PubChem" => Dialect::PubChem,
        "CAS" => Dialect::Cas,
        _ => panic!("unknown dialect tag {tag}"),
    }
}

#[test]
fn dialect_cases() {
    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/dialect_cases.jsonl");
    let text = std::fs::read_to_string(path).expect("read fixture");
    let mut bad = Vec::new();
    let mut n = 0;
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        n += 1;
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        let name = v["name"].as_str().unwrap();
        let r = match name2struct::parse(name) {
            Ok(r) => r,
            Err(e) => {
                bad.push(format!("{name}: {e}"));
                continue;
            }
        };
        let tags = |k: &str| -> Vec<String> {
            v[k].as_array().map(|a| a.iter().map(|x| x.as_str().unwrap().to_string()).collect()).unwrap_or_default()
        };
        for t in tags("in") {
            if !r.dialects.contains(dialect(&t)) {
                bad.push(format!("{name}: expected {t} in {}", r.dialects));
            }
        }
        for t in tags("out") {
            if r.dialects.contains(dialect(&t)) {
                bad.push(format!("{name}: expected {t} not in {}", r.dialects));
            }
        }
        if let Some(kind) = v["feature"].as_str() {
            if !r.features.iter().any(|f| format!("{:?}", f.kind).starts_with(kind)) {
                bad.push(format!("{name}: no {kind} feature"));
            }
        }
        if let Some(want) = v["smiles"].as_str() {
            let got = r.to_smiles().map_err(|e| e.to_string());
            let same = got.as_ref().ok().and_then(|g| molrs::inchi::inchi_of(g).ok()) == molrs::inchi::inchi_of(want).ok();
            if !same {
                bad.push(format!("{name}: structure {got:?} != {want}"));
            }
        }
    }
    assert!(n >= 40, "fixture has only {n} cases");
    for b in &bad {
        println!("  {b}");
    }
    assert!(bad.is_empty(), "{} of {n} dialect cases failed", bad.len());
}
