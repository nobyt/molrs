//! SMILES の各原子の CIP ラベル (molrs) を表示する。デバッグ用。
fn main() {
    for line in std::io::stdin().lines() {
        let smi = line.unwrap();
        match molrs::graph::build_molecule_graph(&smi) {
            Ok(g) => {
                let labels: Vec<String> = g.atoms.iter().enumerate().filter_map(|(i, a)| a.chiral_tag.map(|t| format!("{i}:{t}"))).collect();
                let ez: Vec<String> = g.bonds.iter().filter_map(|b| b.stereo.map(|t| format!("{}-{}:{t}", b.begin_idx, b.end_idx))).collect();
                println!("{smi}\t{} {}", labels.join(" "), ez.join(" "));
            }
            Err(e) => println!("{smi}\tERR {e}"),
        }
    }
}
