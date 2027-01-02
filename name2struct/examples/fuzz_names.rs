//! 標準入力の名前 (1 行 1 つ) をそれぞれ壊して読み、panic する入力を探す。
//! `cargo run --release --example fuzz_names < names.txt`

use std::io::BufRead;

fn main() {
    std::panic::set_hook(Box::new(|_| {}));
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |n: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % n.max(1) as u64) as usize
    };
    let (mut tried, mut bad) = (0u64, 0u64);
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let c: Vec<char> = line.chars().collect();
        if c.len() < 2 {
            continue;
        }
        for kind in 0..5 {
            let (i, j) = (next(c.len()), next(c.len()));
            let (a, b) = (i.min(j), i.max(j));
            let s: String = match kind {
                0 => c[..b].iter().collect(),
                1 => c[a..].iter().collect(),
                2 => c[..a].iter().chain(&c[a + 1..]).collect(),
                3 => c[..a].iter().chain(&c[b..]).collect(),
                _ => c[..b].iter().chain(&c[a..]).collect(),
            };
            tried += 1;
            if std::panic::catch_unwind(|| name2struct::parse(&s).is_ok()).is_err() {
                bad += 1;
                println!("{s}");
            }
        }
    }
    eprintln!("{tried} tried, {bad} panics");
}
