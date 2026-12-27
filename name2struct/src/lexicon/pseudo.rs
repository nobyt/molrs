//! 擬ハロゲン (アジド・シアニド・イソシアナート・イソチオシアナート) の無機酸の母体。
//! 塩化物の母体 (`phosphorochloridate`) から作る: `phosphorazidate`, `phosphorocyanidate`,
//! `phosphorisocyanatidate`, `phosphorisothiocyanatidate` (P-67.1.2.3, P-67.1.2.5)。

use super::{IonDef, RingDef};

/// (挿入語, 種類の語, 語頭の SMILES, 途中の SMILES, 増える原子の数)
const PSEUDO: [(&str, &str, &str, &str, usize); 4] = [
    ("azid", "azide", "N(=[N+]=[N-])", "N=[N+]=[N-]", 2),
    ("cyanid", "cyanide", "C(#N)", "C#N", 1),
    ("isocyanatid", "isocyanate", "N(=C=O)", "N=C=O", 2),
    ("isothiocyanatid", "isothiocyanate", "N(=C=S)", "N=C=S", 2),
];

fn leak(s: String) -> &'static str {
    Box::leak(s.into_boxed_str())
}

fn ours(name: &str) -> bool {
    name.contains("chlorid") && ["phosph", "sulfuro", "carbono", "hydrogen phosph"].iter().any(|w| name.starts_with(w))
}

/// 名前の塩化物を置き換える。母音の前の o は落とす (`phosphorazidate`)。
fn rename(name: &str, id: &str, word: &str) -> String {
    if name.ends_with("-dichloride") || name.ends_with("-chloride") {
        return name.replace("chloride", word);
    }
    let t = name.replace("chlorid", id);
    if id.starts_with(['a', 'i']) { t.replace(&format!("o{id}"), id) } else { t }
}

/// SMILES の Cl を置き換え、増えた原子の分のロカントを足す。
fn swap(smiles: &str, labels: &str, p: &(&str, &str, &str, &str, usize)) -> (String, String) {
    let mut l: Vec<&str> = labels.split(' ').collect();
    // Cl の原子番号 (後ろから入れる)
    let mut at = Vec::new();
    let mut n = 0;
    let b = smiles.as_bytes();
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'[' => {
                n += 1;
                i += smiles[i..].find(']').unwrap_or(0);
            }
            b'C' if b.get(i + 1) == Some(&b'l') => {
                at.push(n);
                n += 1;
                i += 1;
            }
            c if c.is_ascii_alphabetic() => n += 1,
            _ => {}
        }
        i += 1;
    }
    if !labels.is_empty() {
        for &k in at.iter().rev() {
            for _ in 0..p.4 {
                l.insert(k + 1, "-");
            }
        }
    }
    let s = match smiles.strip_prefix("Cl") {
        Some(r) => format!("{}{}", p.2, r.replace("Cl", p.3)),
        None => smiles.replace("Cl", p.3),
    };
    (s, l.join(" "))
}

pub(super) fn ions(table: &[IonDef]) -> Vec<IonDef> {
    let mut out = Vec::new();
    for d in table {
        for name in d.names.iter().filter(|n| ours(n)) {
            for p in &PSEUDO {
                let (smiles, _) = swap(d.smiles, "", p);
                out.push(IonDef { names: Box::leak(Box::new([leak(rename(name, p.0, p.1))])), smiles: leak(smiles), kind: d.kind, dialects: d.dialects });
            }
        }
    }
    out
}

pub(super) fn rings(table: &[RingDef]) -> Vec<RingDef> {
    let mut out = Vec::new();
    let mut push = |base: &RingDef, name: String, smiles: String, labels: String| {
        let name = leak(name);
        out.push(RingDef { name, stem: name, smiles: leak(smiles), labels: leak(labels), ..*base });
    };
    for d in table.iter().filter(|d| ours(d.name)) {
        for p in &PSEUDO {
            let (smiles, labels) = swap(d.smiles, d.labels, p);
            push(d, rename(d.name, p.0, p.1), smiles, labels);
        }
    }
    // 残りがハロゲンのもの: `phosphorisocyanatidic dichloride`, `sulfurisocyanatidic fluoride`,
    // `N,N-dimethylphosphoramidisocyanatidic chloride`
    let Some(base) = table.iter().find(|d| d.name == "phosphoramidic-dichloride") else { return out };
    for p in &PSEUDO {
        for (h, word) in [("F", "fluoride"), ("Cl", "chloride"), ("Br", "bromide")] {
            for (stem, tail, smiles, labels) in [
                ("phosphoro", "ic-di", format!("ClP(=O)({h}){h}"), "- - - - -"),
                ("phosphoro", "othioic-di", format!("ClP(=S)({h}){h}"), "- - - - -"),
                ("phosphoramido", "ic-", format!("NP(=O)(Cl){h}"), "N - - - -"),
                ("sulfuro", "ic-", format!("ClS(=O)(=O){h}"), "- - - - -"),
                ("carbono", "ic-", format!("ClC(=O){h}"), "- - - -"),
            ] {
                // 置き換える Cl は最初の 1 つだけ
                let mark = smiles.replacen("Cl", "Cl\u{1}", 1);
                let (a, b) = mark.split_once('\u{1}').unwrap_or((&smiles, ""));
                let (s, _) = swap(a, "", p);
                // 語頭の Cl だけは後ろに P が続く
                let k = a.trim_end_matches("Cl").chars().filter(|c| c.is_ascii_uppercase()).count();
                let mut l: Vec<&str> = labels.split(' ').collect();
                for _ in 0..p.4 {
                    l.insert(k + 1, "-");
                }
                push(base, format!("{}{tail}{word}", rename(&format!("{stem}chlorid"), p.0, p.1)), format!("{s}{b}"), l.join(" "));
            }
        }
    }
    out
}
