//! 開発用: 「CID<TAB>SMILES」ごとに、命名だけの時間と読み戻しの時間を出す。
use std::io::BufRead;
use std::time::Instant;
fn main() {
    for l in std::io::stdin().lock().lines().map_while(Result::ok) {
        let f: Vec<&str> = l.split('\t').collect();
        let t = Instant::now();
        let n = struct2name::first_candidate(f[1]);
        let a = t.elapsed().as_millis();
        eprintln!("{} name {a} ms: {}", f[0], n.as_deref().map_or("-", |n| &n[..n.len().min(300)]));
        if let Ok(n) = n {
            let t = Instant::now();
            let r = name2struct::parse(&n).map(|r| r.to_smiles().is_ok());
            eprintln!("  parse {} ms {r:?}", t.elapsed().as_millis());
            let t = Instant::now();
            let v = struct2name::verify(&n, f[1]);
            eprintln!("  verify {} ms ok={}", t.elapsed().as_millis(), v.is_ok());
        }
    }
}
