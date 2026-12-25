//! SMILES → 3D → XYZ → 結合予測 → SMILES の往復一致率を測る。
//!
//! 標準入力は 1 行 1 分子。タブ区切りなら最後の列を SMILES とみなす。
//! 一致しなかった行を標準出力へ「判定<TAB>元の行<TAB>予測」で出し、集計を標準エラーへ出す。
//!
//! ```bash
//! zcat corpus/struct2name_pubchem.tsv.gz | cargo run --release -p molrs --example xyz_roundtrip
//! cargo run --release -p molrs --example xyz_roundtrip -- --xyz 'CC(=O)[O-]'   # XYZ を見る
//! ```
//! `--no-charge` で全電荷も隠す。`--seed N` で配座を変える。
use molrs::roundtrip::{roundtrip, RoundtripError, RoundtripParams};
use std::collections::BTreeMap;
use std::io::BufRead;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let after = |name: &str| {
        let i = args.iter().position(|a| a == name)?;
        args.get(i + 1)
    };
    let mut params = RoundtripParams {
        write_charge: !args.iter().any(|a| a == "--no-charge"),
        ..Default::default()
    };
    if let Some(s) = after("--seed") {
        params.embed.seed = s.parse().expect("--seed takes an integer");
    }
    if let Some(smiles) = after("--xyz") {
        match roundtrip(smiles, &params) {
            Ok(r) => println!("{}{:?}\t{}", r.xyz, r.agreement, r.perceived.smiles),
            Err(e) => println!("{e}"),
        }
        return;
    }

    let lines: Vec<String> = std::io::stdin()
        .lock()
        .lines()
        .map_while(Result::ok)
        .collect();
    let next = AtomicUsize::new(0);
    let tally = Mutex::new(BTreeMap::<String, usize>::new());
    std::panic::set_hook(Box::new(|_| {}));
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                while let Some(line) = lines.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let smiles = line.split('\t').next_back().unwrap_or("").trim();
                    let t = std::time::Instant::now();
                    let r = std::panic::catch_unwind(|| roundtrip(smiles, &params));
                    let (verdict, note) = match r {
                        Ok(Ok(r)) => (format!("{:?}", r.agreement), r.perceived.smiles),
                        Ok(Err(e)) => (
                            match e {
                                RoundtripError::Input(_) => "InputError",
                                RoundtripError::Embed(_) => "EmbedError",
                                RoundtripError::Perceive(_) => "PerceiveError",
                            }
                            .to_string(),
                            e.to_string(),
                        ),
                        Err(_) => ("Panic".to_string(), String::new()),
                    };
                    let secs = t.elapsed().as_secs_f64();
                    let mut tally = tally.lock().unwrap();
                    if secs > 5.0 {
                        eprintln!("slow {secs:.1} s: {smiles}");
                    }
                    if verdict != "Exact" {
                        println!("{verdict}\t{line}\t{note}");
                    }
                    *tally.entry(verdict).or_default() += 1;
                }
            });
        }
    });
    let tally = tally.into_inner().unwrap();
    let ok = ["Exact", "Resonance"]
        .iter()
        .filter_map(|k| tally.get(*k))
        .sum::<usize>();
    eprintln!(
        "{tally:?}  same molecule {ok}/{} = {:.3}%",
        lines.len(),
        ok as f64 * 100.0 / lines.len().max(1) as f64
    );
}
