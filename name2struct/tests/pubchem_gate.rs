//! PubChem ゲート: corpus/name2struct_pubchem.tsv.gz (tools/pubchem_sample.py が PubChem の
//! CID-Title-SMILES からパターン別に抜いた名前と、PubChem 自身の SMILES) を molrs InChI で比べる。
//!
//! 参照構造は PubChem の SMILES なので OPSIN は使わない。題名には慣用名・商品名・
//! 誤った名前・成分数の省略 (`ethane;...` で CC.CC) も含まれるので、wrong は必ずしも
//! name2struct の誤りではない。bucket ごとの集計を出し、全体を ratchet する。
//!
//! 12,000 件あるので release でだけ走らせる (`cargo test --release`)。

use std::collections::BTreeMap;
use std::io::Read;
use std::path::PathBuf;

use flate2::read::GzDecoder;

/// ratchet: 段階ごとに引き上げる。
const MIN_OK: usize = 10623;
/// 参照の誤りで数えるもの: `1,2-Bisdiazoacetylethane` (参照は 1-diazo-3,3-diazo の別物)、
/// `...thiopheno[2,3-d]pyrimi din-4-ol` (参照は別の位置の置換基)、
/// `1,4-Dihydroinden-7a-ylium-4-ide` (参照はアレンを含む) など。
// 208: `6,9-Guaiadiene` は参照の SMILES の二重結合が 1(5) にあり名前と合わない (guaiane を足して fail から wrong へ)
// 208: `Glutamyl-glycyl-arginine chloromethyl ketone` (参照は glycine の N が 2 つのカルボニルに付く別物。
// ペプチドの glutamyl を読めるようにして fail から wrong へ)
// 210: `Piperazinone, 1,1',1''-(1,3,5-triazine-2,4,6-triyltris((cyclohexylimino)-2,1-ethanediyl))tris…` は
// 参照が imino を C=N と取った別物 (名前は N(シクロヘキシル)-CH2CH2-)。連結基を読めるようにして fail から wrong へ
// 211: `Nickelocene, 1,1'-di-4-pentenyl-` は参照の片方の環が 5 つの陰イオンの炭素からなる別物。
// nickelocene を母体に足して fail から wrong へ
const MAX_WRONG: usize = 211;

/// molrs InChI の同位体層は対称な原子の番号を選び直さない (`/i1D` と `/i4D` が同じ分子でも出る)。
/// 同位体層だけが違うときは molrs の正準 SMILES で比べる。
fn same_isotopomer(a_smi: &str, a: &str, b_smi: &str, b: &str) -> bool {
    let strip = |i: &str| i.split('/').filter(|l| !l.starts_with('i')).collect::<Vec<_>>().join("/");
    if strip(a) != strip(b) || !a.contains("/i") {
        return false;
    }
    let can = |s: &str| molrs::graph::build_molecule_graph(s).map(|g| molrs::canon::to_canonical_smiles(&g)).ok();
    can(a_smi).is_some() && can(a_smi) == can(b_smi)
}

/// PubChem の SMILES は擬似不斉の中心 (小文字の r/s) を記録しない (`(1R,3r,5S)-…octane` の 3 位)。
/// 名前から小文字の記述子だけを除く。
fn without_pseudo(name: &str) -> String {
    let mut out = String::new();
    let mut rest = name;
    while let Some(open) = rest.find('(') {
        let Some(len) = rest[open..].find(')') else { break };
        let inner = &rest[open + 1..open + len];
        let is = |t: &str, ends: &[char]| t.starts_with(|c: char| c.is_ascii_digit()) && t.ends_with(ends);
        if !inner.is_empty() && inner.split(',').all(|t| is(t, &['r', 's', 'R', 'S', 'E', 'Z'])) {
            let kept: Vec<&str> = inner.split(',').filter(|t| !is(t, &['r', 's'])).collect();
            out.push_str(&rest[..open]);
            rest = &rest[open + len + 1..];
            if kept.is_empty() {
                rest = rest.strip_prefix('-').unwrap_or(rest);
            } else {
                out.push_str(&format!("({})", kept.join(",")));
            }
        } else {
            out.push_str(&rest[..=open]);
            rest = &rest[open + 1..];
        }
    }
    out + rest
}

fn no_stereo(i: &str) -> String {
    i.split('/').filter(|l| !matches!(l.chars().next(), Some('t' | 'm' | 's' | 'b'))).collect::<Vec<_>>().join("/")
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow in debug builds; run with --release")]
fn pubchem_gate() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../corpus/name2struct_pubchem.tsv.gz");
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(&path).expect("open")).read_to_string(&mut text).expect("gunzip");
    // bucket -> [ok, stereo, wrong, fail]
    let mut tally: BTreeMap<&str, [usize; 4]> = BTreeMap::new();
    let mut skipped = 0usize;
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let [bucket, _cid, name, smiles] = f[..] else { panic!("bad line: {line}") };
        let Ok(want) = molrs::inchi::inchi_of(smiles) else {
            skipped += 1;
            continue;
        };
        let read = |name: &str| {
            let s = name2struct::parse(name).ok()?.to_smiles().ok()?;
            let i = molrs::inchi::inchi_of(&s).ok()?;
            Some((s, i))
        };
        let got = read(name).map(|g| match without_pseudo(name) {
            bare if g.1 != want && bare != name => read(&bare).filter(|b| b.1 == want).unwrap_or(g),
            _ => g,
        });
        let k = match got {
            Some((s, i)) if i == want || same_isotopomer(&s, &i, smiles, &want) => 0,
            Some((_, i)) if no_stereo(&i) == no_stereo(&want) => 1,
            Some(_) => 2,
            None => 3,
        };
        tally.entry(bucket).or_default()[k] += 1;
    }
    let mut tot = [0usize; 4];
    println!("{:<18} {:>5} {:>6} {:>6} {:>6} {:>6}  ok%", "bucket", "n", "ok", "stereo", "wrong", "fail");
    for (b, t) in &tally {
        let n: usize = t.iter().sum();
        println!("{b:<18} {n:>5} {:>6} {:>6} {:>6} {:>6}  {:.1}", t[0], t[1], t[2], t[3], t[0] as f64 * 100.0 / n as f64);
        for (a, x) in tot.iter_mut().zip(t) {
            *a += x;
        }
    }
    let n: usize = tot.iter().sum();
    println!(
        "pubchem_gate: ok {} / {n} ({:.1}%), stereo {}, wrong {}, failed {}, skipped {skipped}",
        tot[0],
        tot[0] as f64 * 100.0 / n.max(1) as f64,
        tot[1],
        tot[2],
        tot[3]
    );
    assert!(tot[0] >= MIN_OK, "ok {} < {MIN_OK}", tot[0]);
    assert!(tot[2] <= MAX_WRONG, "wrong {} > {MAX_WRONG}", tot[2]);
}
