//! 開発用: 標準入力の「名前<TAB>OPSIN の SMILES」を読み、name2struct の結果と
//! molrs InChI で比べる。
use std::io::BufRead;
fn main() {
    let (mut ok, mut bad) = (0, 0);
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let mut it = line.splitn(2, '\t');
        let (name, opsin) = (it.next().unwrap_or(""), it.next().unwrap_or(""));
        if opsin.is_empty() { continue; }
        let want = molrs::inchi::inchi_of(opsin).unwrap_or_default();
        let got = name2struct::parse(name).map_err(|e| e.to_string()).and_then(|r| r.to_smiles().map_err(|e| e.to_string()));
        match got {
            Ok(g) if molrs::inchi::inchi_of(&g).unwrap_or_default() == want => ok += 1,
            Ok(g) => { bad += 1; println!("WRONG\t{name}\t{opsin}\t{g}"); }
            Err(e) => { bad += 1; println!("FAIL\t{name}\t{opsin}\t{e}"); }
        }
    }
    println!("ok {ok} bad {bad}");
}
