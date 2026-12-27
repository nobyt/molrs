//! SMILES / CXSMILES / 反応 SMILES を構造式の画像にする。拡張子で SVG / PNG を選ぶ。
//!
//! ```text
//! cargo run --release -p molrs --example depict -- 'CC(=O)Oc1ccccc1C(=O)O' aspirin.png 300
//! ```
//!
//! `--circle` を付けると、芳香環を円で描く。

use molrs::depict::{depict_png, depict_svg, Style};

fn main() {
    let (flags, args): (Vec<String>, Vec<String>) =
        std::env::args().skip(1).partition(|a| a == "--circle");
    let (Some(smiles), Some(path)) = (args.first(), args.get(1)) else {
        eprintln!("usage: depict [--circle] SMILES OUT.svg|OUT.png [DPI (default 300)]");
        std::process::exit(2);
    };
    let mut style = Style::acs_1996();
    style.aromatic_circles = !flags.is_empty();
    let image = if path.ends_with(".png") {
        let dpi = args.get(2).map_or(Ok(300.0), |d| d.parse());
        match dpi {
            Ok(dpi) => depict_png(smiles, &style, dpi),
            Err(e) => {
                eprintln!("DPI: {e}");
                std::process::exit(2);
            }
        }
    } else {
        depict_svg(smiles, &style).map(String::into_bytes)
    };
    let written = image
        .map_err(|e| e.to_string())
        .and_then(|bytes| std::fs::write(path, bytes).map_err(|e| format!("{path}: {e}")));
    if let Err(e) = written {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
