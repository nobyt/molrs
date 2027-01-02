//! 開発用: 標準入力の名前 1 つずつの読みの時間。`ミリ秒<TAB>ok|fail<TAB>名前` を遅い順に出し、最後に集計を出す。
//!
//! ```text
//! cut -f4 sample.tsv | cargo run --release -p name2struct --example timing | head
//! ```

use std::io::BufRead;
use std::time::Instant;

fn main() {
    let mut rows: Vec<(f64, bool, String)> = std::io::stdin()
        .lock()
        .lines()
        .map_while(Result::ok)
        .map(|n| {
            let t = Instant::now();
            let ok = name2struct::parse(&n).is_ok();
            (t.elapsed().as_secs_f64() * 1e3, ok, n)
        })
        .collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (ms, ok, n) in &rows {
        println!("{ms:.3}\t{}\t{n}", if *ok { "ok" } else { "fail" });
    }
    let total: f64 = rows.iter().map(|r| r.0).sum();
    let at = |q: f64| rows.get(((1.0 - q) * rows.len() as f64) as usize).map_or(0.0, |r| r.0);
    let top: f64 = rows.iter().take(rows.len() / 100).map(|r| r.0).sum();
    eprintln!("{} names, {total:.0} ms; median {:.3}, 90% {:.3}, 99% {:.3} ms; slowest 1% take {:.0}% of the time", rows.len(), at(0.5), at(0.9), at(0.99), 100.0 * top / total.max(1e-9));
}
