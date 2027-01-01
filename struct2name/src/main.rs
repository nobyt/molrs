//! `struct2name [--annotate | --json] <SMILES | ->` (標準入力から 1 行に 1 つ)。

use std::io::BufRead;
use std::process::ExitCode;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Plain,
    Annotate,
    Json,
}

fn print_annotated(ann: &struct2name::AnnotatedName) {
    println!("{}", ann.name);
    for a in &ann.annotations {
        let text = ann.text(a);
        let atoms: Vec<String> = a.atoms.iter().map(|i| i.to_string()).collect();
        if a.bonds.is_empty() {
            println!(
                "  [{}..{}] {:?} ({}) -> atoms=[{}]",
                a.span.start,
                a.span.end,
                text,
                a.kind.as_str(),
                atoms.join(",")
            );
        } else {
            let bonds: Vec<String> = a.bonds.iter().map(|b| format!("{}-{}", b[0], b[1])).collect();
            println!(
                "  [{}..{}] {:?} ({}) -> atoms=[{}] bonds=[{}]",
                a.span.start,
                a.span.end,
                text,
                a.kind.as_str(),
                atoms.join(","),
                bonds.join(",")
            );
        }
    }
}

fn main() -> ExitCode {
    let mut mode = Mode::Plain;
    let mut pos = Vec::new();
    for arg in std::env::args().skip(1) {
        match arg.as_str() {
            "--annotate" => mode = Mode::Annotate,
            "--json" => mode = Mode::Json,
            "-h" | "--help" => {
                eprintln!("usage: struct2name [--annotate | --json] <SMILES | ->");
                return ExitCode::SUCCESS;
            }
            _ => pos.push(arg),
        }
    }
    let [input] = &pos[..] else {
        eprintln!("usage: struct2name [--annotate | --json] <SMILES | ->");
        return ExitCode::from(2);
    };
    let mut ok = true;
    let mut run = |s: &str| match mode {
        Mode::Plain => match struct2name::smiles_to_iupac(s) {
            Ok(n) => println!("{n}"),
            Err(e) => {
                // 行の対応が崩れないように、失敗した行は空行を出す
                println!();
                eprintln!("error: {s}: {e}");
                ok = false;
            }
        },
        Mode::Annotate => match struct2name::smiles_to_iupac_annotated(s) {
            Ok(ann) => print_annotated(&ann),
            Err(e) => {
                println!();
                eprintln!("error: {s}: {e}");
                ok = false;
            }
        },
        Mode::Json => match struct2name::smiles_to_iupac_annotated(s) {
            Ok(ann) => println!("{}", ann.to_json()),
            Err(e) => {
                println!();
                eprintln!("error: {s}: {e}");
                ok = false;
            }
        },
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
