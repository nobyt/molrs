//! 開発用: 標準入力の「bucket<TAB>cid<TAB>名前<TAB>参照 SMILES」(tools/pubchem_sample.py の出力)
//! を読み、name2struct の構造を参照 SMILES と molrs InChI で比べる。
//!
//! 判定: ok (InChI 一致) / stereo (立体層を除けば一致) / wrong / fail。
//! 標準出力の各行は「判定<TAB>bucket<TAB>cid<TAB>名前<TAB>参照<TAB>結果またはエラー」、
//! 最後に bucket ごとの集計を標準エラーへ出す。
//! `cargo run --release -p name2struct --example vs_ref < sample.tsv > out.tsv`
use std::collections::BTreeMap;
use std::io::BufRead;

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

/// 立体の層 (/t /m /s /b) を落とした InChI。
fn no_stereo(i: &str) -> String {
    i.split('/').filter(|l| !matches!(l.chars().next(), Some('t' | 'm' | 's' | 'b'))).collect::<Vec<_>>().join("/")
}

fn main() {
    let mut tally: BTreeMap<String, [usize; 4]> = BTreeMap::new();
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let f: Vec<&str> = line.split('\t').collect();
        let [bucket, cid, name, refsmi] = f[..] else { continue };
        let Ok(want) = molrs::inchi::inchi_of(refsmi) else { continue };
        let got = name2struct::parse(name)
            .map_err(|e| e.to_string())
            .and_then(|r| r.to_smiles().map_err(|e| e.to_string()))
            .and_then(|s| molrs::inchi::inchi_of(&s).map(|i| (s, i)).map_err(|e| format!("inchi: {e}")));
        let (k, verdict, detail) = match got {
            Ok((s, i)) if i == want || same_isotopomer(&s, &i, refsmi, &want) => (0, "ok", s),
            Ok((s, i)) if no_stereo(&i) == no_stereo(&want) => (1, "stereo", s),
            Ok((s, _)) => (2, "wrong", s),
            Err(e) => (3, "fail", e),
        };
        tally.entry(bucket.to_string()).or_default()[k] += 1;
        println!("{verdict}\t{bucket}\t{cid}\t{name}\t{refsmi}\t{detail}");
    }
    let mut tot = [0usize; 4];
    eprintln!("{:<18} {:>5} {:>6} {:>6} {:>6} {:>6}  ok%", "bucket", "n", "ok", "stereo", "wrong", "fail");
    for (b, t) in &tally {
        let n: usize = t.iter().sum();
        eprintln!("{b:<18} {n:>5} {:>6} {:>6} {:>6} {:>6}  {:.1}", t[0], t[1], t[2], t[3], t[0] as f64 * 100.0 / n as f64);
        for (a, x) in tot.iter_mut().zip(t) {
            *a += x;
        }
    }
    let n: usize = tot.iter().sum();
    eprintln!("{:<18} {n:>5} {:>6} {:>6} {:>6} {:>6}  {:.1}", "TOTAL", tot[0], tot[1], tot[2], tot[3], tot[0] as f64 * 100.0 / n.max(1) as f64);
}
