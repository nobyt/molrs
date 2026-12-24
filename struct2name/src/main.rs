//! `struct2name <SMILES>` / `struct2name -` (標準入力から 1 行に 1 つ)。

use std::io::BufRead;
use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input] = &args[..] else {
        eprintln!("usage: struct2name <SMILES | ->");
        return ExitCode::from(2);
    };
    let mut ok = true;
    let mut run = |s: &str| match struct2name::smiles_to_iupac(s) {
        Ok(n) => println!("{n}"),
        Err(e) => {
            // 行の対応が崩れないように、失敗した行は空行を出す
            println!();
            eprintln!("error: {s}: {e}");
            ok = false;
        }
    };
    if input == "-" {
        for l in std::io::stdin().lock().lines() {
            match l {
                Ok(l) => run(l.trim()),
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::FAILURE;
                }
            }
        }
    } else {
        run(input);
    }
    if ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
