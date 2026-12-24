//! 開発用: 標準入力の「CID<TAB>SMILES<TAB>...」を命名し、「判定<TAB>CID<TAB>SMILES<TAB>名前かエラー」を出す。
use std::io::BufRead;
fn main() {
    let lines: Vec<String> = std::io::stdin().lock().lines().map_while(Result::ok).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out: Vec<std::sync::Mutex<String>> = lines.iter().map(|_| Default::default()).collect();
    std::panic::set_hook(Box::new(|_| {}));
    std::thread::scope(|s| {
        for _ in 0..std::thread::available_parallelism().map_or(4, |n| n.get()) {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(s, || loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(l) = lines.get(i) else { break };
                    let f: Vec<&str> = l.split('\t').collect();
                    let t = std::time::Instant::now();
                    let r = std::panic::catch_unwind(|| struct2name::smiles_to_iupac(f[1]));
                    let ms = t.elapsed().as_millis();
                    let (v, n) = match r {
                        Ok(Ok(n)) => ("ok", n),
                        Ok(Err(struct2name::NameError::NotVerified { name, reason })) => match reason {
                            struct2name::Mismatch::Unreadable(e) => ("unread", format!("{name}\t{e}")),
                            struct2name::Mismatch::Constitution => ("wrong", name),
                            struct2name::Mismatch::Stereo => ("stereo", name),
                        },
                        Ok(Err(e)) => ("unsup", e.to_string()),
                        Err(_) => ("panic", String::new()),
                    };
                    if ms > 2000 { eprintln!("slow {ms} ms: {}", f[1]); }
                    *out[i].lock().unwrap() = format!("{v}\t{}\t{}\t{ms}\t{n}", f[0], f[1]);
                })
                .unwrap();
        }
    });
    let mut t: std::collections::BTreeMap<String, usize> = Default::default();
    for o in &out {
        let o = o.lock().unwrap();
        *t.entry(o.split('\t').next().unwrap().to_string()).or_default() += 1;
        println!("{o}");
    }
    let ok = t.get("ok").copied().unwrap_or(0);
    eprintln!("{t:?}  ok {:.2}%", ok as f64 * 100.0 / lines.len().max(1) as f64);
}
