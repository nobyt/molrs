//! 縮合環の別の番号付けを順に表示する (デバッグ用): `altnum NAME`
fn main() {
    let name = std::env::args().nth(1).expect("name");
    for k in 0..12 {
        name2struct::build::fusion::ALT_NUMBERING.with(|c| c.set(k));
        match name2struct::parse(&name) {
            Ok(r) => {
                let c = &r.structure.components[0];
                let mut v: Vec<String> = c.locants.iter().map(|l| format!("{}{}", c.atoms[l.atom].element, l.label)).collect();
                v.sort();
                println!("{k}\t{}\t{}", v.join(" "), r.to_smiles().unwrap_or_default());
            }
            Err(e) => println!("{k}\t{e}"),
        }
    }
}
