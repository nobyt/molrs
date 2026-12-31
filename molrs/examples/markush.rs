//! 化合物が Markush 構造の CXSMILES に含まれるかを調べ、R 基への割り当てを出す。
//!
//! ```bash
//! echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs --example markush -- \
//!     '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' 'R1=*OC,*O' 'R2=F,Cl'
//! ```
//!
//! 標準入力の 1 行を 1 化合物とし、一致ごとに `R1=*OC R2=*Cl` のように出す (割り当てる R 基が
//! なければ `match`)。含まれなければ `-`、読めなければ `ERROR`。`R1=...` は R 基の定義 (`,` 区切り)。
//!
//! `R1:=C1-6 alkyl or halogen` のように `:=` を使うと、言葉で定義できる
//! ([`MarkushOptions::describe`])。
//!
//! - `--linked`: R 基どうしが環を作ることを許す
//! - `--extra`: 骨格に、図にない置換基が付くことを許す
//! - `--no-hydrogen`: 定義のない R 基が H になることを許さない
//! - `--no-stereo`: 立体を問わない
//! - `--no-abbreviations`: `OMe` のようなラベルを略号として読まない
//! - `--pairs`: 標準入力の各行を `Markush<TAB>化合物` とし、一致数を出す

use std::io::BufRead;

use molrs::cxsmiles::{parse_cxsmiles_lenient, Markush, MarkushOptions, MarkushTarget};
use molrs::ChemError;

fn target(line: &str) -> Result<MarkushTarget, ChemError> {
    MarkushTarget::from_cxsmiles(&parse_cxsmiles_lenient(line)?)
}

fn fail(e: ChemError) -> ! {
    eprintln!("{e}");
    std::process::exit(2)
}

fn main() {
    let mut options = MarkushOptions::default();
    let mut query = None;
    let mut pairs = false;
    for arg in std::env::args().skip(1) {
        match (arg.as_str(), &query) {
            ("--linked", _) => options.linked = true,
            ("--extra", _) => options.extra = true,
            ("--either-direction", _) => options.either_direction = true,
            ("--no-hydrogen", _) => options.hydrogen = false,
            ("--no-stereo", _) => options.stereo = false,
            ("--no-abbreviations", _) => options.abbreviations = false,
            ("--pairs", _) => pairs = true,
            (_, None) if !pairs => query = Some(arg),
            _ => {
                if let Some((label, text)) = arg.split_once(":=") {
                    options.describe(label, text).unwrap_or_else(|e| fail(e));
                    continue;
                }
                let (label, members) = arg.split_once('=').expect("LABEL=MEMBER,...");
                for m in members.split(',') {
                    options.define(label, m).unwrap_or_else(|e| fail(e));
                }
            }
        }
    }
    let read = |q: &str| parse_cxsmiles_lenient(q)?.markush(&options);
    let show = |m: &Markush, t: &MarkushTarget| -> Result<String, ChemError> {
        let found = m.matches(t)?;
        if found.is_empty() {
            return Ok("-".into());
        }
        let line = |m: &molrs::cxsmiles::MarkushMatch| {
            let groups = m.groups.iter();
            let names = groups.map(|g| format!("{}={}", g.label, t.group_smiles(g)));
            let names = names.collect::<Vec<_>>().join(" ");
            if names.is_empty() {
                "match".into()
            } else {
                names
            }
        };
        Ok(found.iter().map(line).collect::<Vec<_>>().join("\t"))
    };
    let lines = std::io::stdin().lock().lines();
    let lines = lines.map(|l| l.expect("stdin is UTF-8"));
    if pairs {
        for line in lines {
            let (q, t) = line.split_once('\t').expect("MARKUSH<TAB>COMPOUND");
            let count = read(q).and_then(|m| Ok(m.matches(&target(t)?)?.len()));
            match count {
                Ok(n) => println!("{n}"),
                Err(e) => println!("ERROR\t{e}"),
            }
        }
        return;
    }
    let Some(query) = query else {
        eprintln!("usage: markush MARKUSH [LABEL=MEMBER,...]... [LABEL:=WORDS]... < compounds");
        std::process::exit(2)
    };
    let markush = read(&query).unwrap_or_else(|e| fail(e));
    for what in markush.ignored() {
        eprintln!("not checked: {what}");
    }
    for line in lines {
        match target(&line).and_then(|t| show(&markush, &t)) {
            Ok(s) => println!("{s}"),
            Err(_) => println!("ERROR"),
        }
    }
}
