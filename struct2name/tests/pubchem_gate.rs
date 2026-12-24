//! PubChem から一様に抜き出した 1000 件で、命名できて元の構造に戻る割合の下限を見張る。
//! (`smiles_to_iupac` は読み戻しに失敗した名前を返さないので、`Ok` の数だけを数えればよい)

use std::io::Read;

const FLOOR: usize = 995;

#[test]
fn pubchem_gate() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/struct2name_pubchem.tsv.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap()).read_to_string(&mut text).unwrap();
    let rows: Vec<(&str, &str)> = text.lines().filter_map(|l| l.split_once('\t')).collect();
    assert_eq!(rows.len(), 1000);
    let n = std::thread::available_parallelism().map_or(4, |n| n.get());
    let failed: Vec<String> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..n)
            .map(|k| {
                let rows = &rows;
                // 深い入れ子の名前の再帰に備えて、スタックを大きくとる
                std::thread::Builder::new()
                    .stack_size(64 << 20)
                    .spawn_scoped(s, move || {
                        rows.iter()
                            .skip(k)
                            .step_by(n)
                            .filter_map(|(cid, smi)| struct2name::smiles_to_iupac(smi).err().map(|e| format!("{cid}\t{smi}\t{e}")))
                            .collect::<Vec<_>>()
                    })
                    .unwrap()
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let ok = rows.len() - failed.len();
    eprintln!("{ok} / {}\n{}", rows.len(), failed.join("\n"));
    assert!(ok >= FLOOR, "{ok} < {FLOOR}");
}
