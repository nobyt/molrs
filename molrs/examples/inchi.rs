//! 標準入力の SMILES (1 行 1 個) の InChI を `SMILES<TAB>InChI` で出力する。
use std::io::BufRead;

fn main() {
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let smi = line.trim();
        match molrs::inchi::inchi_of(smi) {
            Ok(i) => println!("{smi}\t{i}"),
            Err(e) => println!("{smi}\tERROR {e:?}"),
        }
    }
}
