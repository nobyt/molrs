//! SMARTS の照合結果と速度を調べる。
//!
//! ```bash
//! printf 'c[OX2H]\tOc1ccccc1\n' | cargo run --release -p molrs --example smarts -- --pairs
//! cargo run --release -p molrs --example smarts -- --bench PATTERNS MOLECULES
//! ```
//!
//! - `--pairs`: 標準入力の各行 `SMARTS<TAB>SMILES` の一致を、見つかった順に
//!   `原子,原子 原子,原子` の形で出す (`r<n>` は最小の環の大きさ、立体は無視)
//! - `--stereo-pairs`: 同じ形で、`@` と `/` `\` の立体も見る
//! - `--bench`: 2 つのファイル (行の最初の欄だけ読む) の総当たりを 1 スレッドで計る

use std::hash::{DefaultHasher, Hash, Hasher};
use std::io::BufRead;
use std::time::Instant;

use molrs::graph::build_molecule_graph;
use molrs::smarts::{
    parse_smarts, smarts_has_match, smarts_matches, smarts_matches_with_stereo, MolView,
};

fn column(path: &str) -> Vec<String> {
    let text = std::fs::read_to_string(path).expect("readable file");
    let first = |l: &str| l.split(['\t', ' ']).next().unwrap_or("").to_string();
    text.lines().map(first).filter(|s| !s.is_empty()).collect()
}

fn bench(patterns: &str, molecules: &str) {
    let report = |what: &str, start: Instant, n: usize| {
        let t = start.elapsed().as_secs_f64();
        println!("{what}\t{t:.3} s\t{:.3} us each", t * 1e6 / n as f64);
    };
    let (patterns, molecules) = (column(patterns), column(molecules));
    let start = Instant::now();
    let read = |s: &String| parse_smarts(s).expect("SMARTS").with_smallest_ring_sizes();
    let queries: Vec<_> = patterns.iter().map(read).collect();
    report("parse SMARTS", start, queries.len());
    let start = Instant::now();
    let build = |s: &String| build_molecule_graph(s).expect("SMILES");
    let graphs: Vec<_> = molecules.iter().map(build).collect();
    report("build graphs", start, graphs.len());
    let start = Instant::now();
    let views: Vec<_> = graphs.iter().map(MolView::build).collect();
    report("build views", start, views.len());
    let pairs = queries.len() * graphs.len();
    // 同じ結果を同じ順に返しているかを、版をまたいで比べるためのハッシュ
    let (mut hits, mut total, mut hash) = (0, 0, DefaultHasher::new());
    let mut slowest = Vec::new();
    let start = Instant::now();
    for (q, text) in queries.iter().zip(&patterns) {
        let (start, before) = (Instant::now(), total);
        for v in &views {
            let found = smarts_matches(v, q);
            hits += usize::from(!found.is_empty());
            total += found.len();
            found.hash(&mut hash);
        }
        slowest.push((start.elapsed(), total - before, text));
    }
    report("match", start, pairs);
    println!(
        "{pairs} pairs, {hits} hit, {total} matches, {:016x}",
        hash.finish()
    );
    slowest.sort_unstable_by_key(|s| std::cmp::Reverse(s.0));
    for (time, found, text) in &slowest[..slowest.len().min(8)] {
        println!("  {time:.1?}\t{found} matches\t{text}");
    }
    let start = Instant::now();
    let has = |q| views.iter().filter(|v| smarts_has_match(v, q)).count();
    let found: usize = queries.iter().map(has).sum();
    report("has match", start, pairs);
    assert_eq!(found, hits);
    let mut hash = DefaultHasher::new();
    let few = queries.len().min(100);
    let start = Instant::now();
    for q in &queries[..few] {
        for g in &graphs {
            smarts_matches_with_stereo(g, q).hash(&mut hash);
        }
    }
    report("match with stereo, from graphs", start, few * graphs.len());
    println!("{:016x}", hash.finish());
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["--bench", patterns, molecules] => bench(patterns, molecules),
        [mode @ ("--pairs" | "--stereo-pairs")] => {
            for line in std::io::stdin().lock().lines() {
                let line = line.expect("stdin is UTF-8");
                let (q, t) = line.split_once('\t').expect("SMARTS<TAB>SMILES");
                match (parse_smarts(q), build_molecule_graph(t)) {
                    (Ok(q), Ok(g)) => {
                        let q = q.with_smallest_ring_sizes();
                        let found = match mode {
                            "--pairs" => smarts_matches(&MolView::build(&g), &q),
                            _ => smarts_matches_with_stereo(&g, &q),
                        };
                        let join = |m: &Vec<usize>| {
                            let m: Vec<String> = m.iter().map(usize::to_string).collect();
                            m.join(",")
                        };
                        println!("{}", found.iter().map(join).collect::<Vec<_>>().join(" "));
                    }
                    (Err(e), _) => println!("ERROR\t{e}"),
                    (_, Err(e)) => println!("ERROR\t{e}"),
                }
            }
        }
        _ => {
            eprintln!("usage: smarts --pairs | --stereo-pairs | --bench PATTERNS MOLECULES");
            std::process::exit(2)
        }
    }
}
