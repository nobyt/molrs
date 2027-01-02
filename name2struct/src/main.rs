//! name2struct CLI。
//!
//! ```text
//! name2struct [--format smiles|can|inchi|key|molfile|json] [--dialects] [--explain] NAME...
//! ```
//! `--explain` は、読めない名前の原因になっている括弧の中身も出す。
//! NAME を省くと標準入力から 1 行 1 名で読む。出力は 1 行 1 結果 (タブ区切りで名前を続ける)。

use std::io::BufRead;

fn main() {
    let mut format = "smiles".to_string();
    let mut dialects = false;
    let mut explain = false;
    let mut names = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--format" | "-f" => format = args.next().unwrap_or_default(),
            "--dialects" | "-d" => dialects = true,
            "--explain" | "-e" => explain = true,
            "--help" | "-h" => {
                eprintln!("usage: name2struct [--format smiles|can|inchi|key|molfile|json] [--dialects] [--explain] NAME...");
                return;
            }
            _ => names.push(a),
        }
    }
    if names.is_empty() {
        for line in std::io::stdin().lock().lines().map_while(Result::ok) {
            if !line.trim().is_empty() {
                names.push(line);
            }
        }
    }
    let mut failed = false;
    for name in &names {
        // 1 つの名前の panic で残りの名前を落とさない
        let res = std::panic::catch_unwind(|| name2struct::parse(name)).unwrap_or_else(|_| Err(name2struct::BuildError::Semantic("internal panic".into())));
        match res {
            Ok(r) => {
                let out = match format.as_str() {
                    "can" => r.to_canonical_smiles().map_err(|e| e.to_string()),
                    "inchi" => r.to_inchi().map_err(|e| e.to_string()),
                    "key" => r.to_inchi_key().map_err(|e| e.to_string()),
                    "molfile" => r.to_molfile().map_err(|e| e.to_string()),
                    "json" => Ok(r.to_json()),
                    _ => r.to_smiles().map_err(|e| e.to_string()),
                };
                match out {
                    Ok(s) if format == "molfile" || format == "json" => println!("{s}"),
                    Ok(s) => println!("{s}\t{name}"),
                    Err(e) => {
                        failed = true;
                        println!("\t{name}\tERROR {e}");
                    }
                }
                if dialects && format != "json" {
                    println!("  dialects: {}", r.dialects);
                    for f in &r.features {
                        let txt: String = name.chars().skip(f.span.start).take(f.span.end - f.span.start).collect();
                        println!("  - {:?} '{}' -> {}{}", f.kind, txt, f.compatible, f.rule.map(|x| format!(" ({x})")).unwrap_or_default());
                    }
                }
            }
            Err(e) => {
                failed = true;
                println!("\t{name}\tERROR {e}");
                if let Some(part) = explain.then(|| name2struct::unread_part(name)).flatten() {
                    println!("  unread part: {}", &name[part]);
                }
            }
        }
    }
    if failed {
        std::process::exit(1);
    }
}
