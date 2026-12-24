//! 開発用: 標準入力の名前を 1 行ずつ読み、SMILES (またはエラー) を出す。
use std::io::BufRead;
fn main() {
    for l in std::io::stdin().lock().lines().map_while(Result::ok) {
        match name2struct::parse(&l).map_err(|e| e.to_string()).and_then(|r| r.to_smiles().map_err(|e| e.to_string())) {
            Ok(s) => println!("ok\t{l}\t{s}"),
            Err(e) => println!("ERR\t{l}\t{e}"),
        }
    }
}
