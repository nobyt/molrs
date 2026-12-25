//! CXSMILES ゲート: 実データの拡張部を RDKit 2022.09 と同じ値に読むこと。
//!
//! `corpus/cxsmiles_rdkit.jsonl.gz` は MarkushGrapher-2-Datasets (docling-project,
//! CC BY 4.0; IP5-M / M2S / USPTO-Markush / USPTO-MOL-M) の標本に、RDKit が読んだ
//! ラベル・座標・Sgroup・位置可変結合・配位結合を付けたもの。RDKit が書く空の項目
//! など仕様外の書式を含むので lenient で読み、書き出しは仕様どおりになることも見る。

use std::io::{BufRead, BufReader};

use molrs::cxsmiles::{parse_cxsmiles, parse_cxsmiles_lenient, CxSmiles, PolymerKind, Sgroup};
use serde_json::{json, Value};

fn sgroups(cx: &CxSmiles) -> Value {
    let one = |g: &Sgroup| match g {
        Sgroup::Polymer(g) => {
            let kind = match g.kind {
                PolymerKind::Sru => "SRU".to_string(),
                k => k.keyword().to_uppercase(),
            };
            // 接続様式の指定がないとき RDKit は EU を補う
            let connect = match g.superscript.as_str() {
                "" => "EU".to_string(),
                s => s.to_uppercase(),
            };
            json!([kind, g.atoms, g.subscript, connect])
        }
        Sgroup::Data(g) => json!(["DAT", g.atoms, g.name, ""]),
    };
    // 原子なしの SgD は、RDKit が自分で `SgD:名前:...` と書くのに読むときは捨てる
    let kept = |g: &&Sgroup| !matches!(g, Sgroup::Data(d) if d.atoms.is_empty());
    cx.ext.sgroups.iter().filter(kept).map(one).collect()
}

/// RDKit は空の下付きを欄ごと省いて `Sg:n:原子:ht` と書き、読むときは `ht` を下付きと
/// 取り違える。上付きに直して比べる。
fn rdkit_sgroups(rec: &Value) -> Value {
    let mut v = rec["sgroups"].clone();
    for g in v.as_array_mut().unwrap() {
        if g[0] != "DAT" && g[2] == "ht" && g[3] == "EU" {
            (g[2], g[3]) = (json!(""), json!("HT"));
        }
    }
    v
}

/// 位置可変結合を、RDKit と同じ「仮想原子が端にある結合」の番号順で比べる形にする。
fn multicenters(cx: &CxSmiles) -> Vec<(Vec<usize>, Vec<usize>)> {
    let mut v: Vec<_> = cx
        .ext
        .multicenters
        .iter()
        .map(|m| {
            let b = cx.mol.bonds.iter().find(|b| b.a == m.atom || b.b == m.atom);
            let b = b.expect("bonded multicenter");
            let mut ends = vec![b.a, b.b];
            ends.sort_unstable();
            (ends, m.endpoints.clone())
        })
        .collect();
    v.sort();
    v
}

#[test]
fn matches_rdkit() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../corpus/cxsmiles_rdkit.jsonl.gz"
    );
    let file = std::fs::File::open(path).expect("fixture");
    let mut failures = Vec::new();
    let mut n = 0;
    for line in BufReader::new(flate2::read::GzDecoder::new(file)).lines() {
        let rec: Value = serde_json::from_str(&line.unwrap()).unwrap();
        let text = rec["cx"].as_str().unwrap();
        n += 1;
        let cx = match parse_cxsmiles_lenient(text) {
            Ok(cx) => cx,
            Err(e) => {
                failures.push(e.to_string());
                continue;
            }
        };
        let mut check = |what: &str, ok: bool| {
            if !ok {
                failures.push(format!("{what}: {text}"));
            }
        };
        check(
            "spec-conforming output",
            parse_cxsmiles(&cx.to_string()).as_ref() == Ok(&cx),
        );
        let labels: Vec<&str> = (0..cx.mol.atoms.len())
            .map(|i| cx.atom_label(i).unwrap_or(""))
            .collect();
        check("labels", json!(labels) == rec["labels"]);
        if let Some(want) = rec["coords"].as_array() {
            let same = want.len() == cx.ext.coords.len()
                && want
                    .iter()
                    .zip(&cx.ext.coords)
                    .all(|(w, c)| (0..3).all(|k| (w[k].as_f64().unwrap() - c[k]).abs() < 1e-5));
            check("coords", same);
        }
        check("sgroups", sgroups(&cx) == rdkit_sgroups(&rec));
        let mut want: Vec<(Vec<usize>, Vec<usize>)> =
            serde_json::from_value(rec["multicenters"].clone()).unwrap();
        for (ends, _) in &mut want {
            ends.sort_unstable();
        }
        want.sort();
        check("multicenters", multicenters(&cx) == want);
        let mut dative: Vec<[usize; 2]> = cx
            .ext
            .coordinate_bonds
            .iter()
            .map(|c| {
                let b = &cx.mol.bonds[c.bond];
                [c.atom, if b.a == c.atom { b.b } else { b.a }]
            })
            .collect();
        dative.sort_unstable();
        let mut want: Vec<[usize; 2]> = serde_json::from_value(rec["dative"].clone()).unwrap();
        want.sort_unstable();
        check("dative", dative == want);
    }
    assert!(n > 300, "only {n} records");
    assert!(
        failures.is_empty(),
        "{} failures in {n} records:\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .map(|f| format!("{:.600}", f))
            .collect::<Vec<_>>()
            .join("\n")
    );
}
