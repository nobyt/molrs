//! 書き方だけを変えた名前が同じ構造になること。
//!
//! corpus/name2struct_pubchem.tsv.gz の名前のうち読めるものを、同じ意味の別の書き方 (特殊なハイフン、大文字、
//! `p-`/`para-`、エステルや塩の語順、立体の前置きの括弧など) に変えて読み直し、元の名前の読みと InChI で比べる。
//! 比べる相手は自分の元の読みなので、参照構造の誤りには影響されない。
//!
//! 書き換えは機械的なので、意味の変わる名前 (もともと曖昧なもの) も少し混ざる。件数を ratchet する。

use std::collections::BTreeMap;
use std::io::Read;
use std::path::PathBuf;

use flate2::read::GzDecoder;

/// ratchet: 読めなくなった数。下げることはあっても上げない (別の構造になるものは 1 つも許さない)。
const MAX_LOST: usize = 7;

/// `from` の後ろが英小文字でない所だけを置き換える。
fn replace_word(name: &str, from: &str, to: &str) -> String {
    let mut out = String::new();
    let mut rest = name;
    while let Some(i) = rest.find(from) {
        let after = &rest[i + from.len()..];
        out.push_str(&rest[..i]);
        out.push_str(if after.starts_with(|c: char| c.is_ascii_lowercase()) { from } else { to });
        rest = after;
    }
    out + rest
}

/// 先頭の立体の前置き `(2R,3S)-` の中身と残り。
fn stereo_block(name: &str) -> Option<(&str, &str)> {
    let (inner, rest) = name.strip_prefix('(')?.split_once(")-")?;
    (!inner.contains(['(', ')']) && inner.split(',').all(|t| t.len() > 1 && t.starts_with(|c: char| c.is_ascii_digit()) && t.ends_with(['R', 'S']))).then_some((inner, rest))
}

/// (書き換えの種類, 書き換えた名前)
fn variants(name: &str) -> Vec<(&'static str, String)> {
    let mut v: Vec<(&'static str, String)> = vec![
        ("unicode hyphen", name.replace('-', "\u{2010}")),
        ("unicode prime", name.replace('\'', "\u{2032}")),
        ("no-break space", name.replace(' ', "\u{a0}")),
        ("sulphonyl", name.replace("sulfonyl", "sulphonyl")),
        ("isopropyl", if name.contains("propan-2-yl") { name.replace("(propan-2-yl)", "(isopropyl)").replace("-propan-2-ylphenyl", "-isopropylphenyl") } else { name.into() }),
        ("morpholino", replace_word(name, "morpholin-4-yl", "morpholino")),
        ("piperidino", replace_word(name, "piperidin-1-yl", "piperidino")),
    ];
    for x in ["chloro", "bromo", "fluoro", "methoxy", "nitro"] {
        let from = format!("(4-{x}phenyl)");
        v.push(("p-", name.replace(&from, &format!("(p-{x}phenyl)"))));
        v.push(("para-", name.replace(&from, &format!("(para-{x}phenyl)"))));
    }
    if name.starts_with(|c: char| c.is_ascii_lowercase()) {
        v.push(("capital", name[..1].to_uppercase() + &name[1..]));
    }
    if let Some((s, rest)) = stereo_block(name) {
        v.push(("(2R) x", format!("({s}) {rest}")));
        v.push(("[2R]-x", format!("[{s}]-{rest}")));
        v.push(("(2R)x", format!("({s}){rest}")));
        if rest.starts_with(|c: char| c.is_ascii_digit()) && s.contains(',') {
            v.push(("2R,3S-x", format!("{s}-{rest}")));
        }
    }
    if let Some(base) = name.strip_suffix(";hydrochloride").filter(|b| !b.contains(';')) {
        for (k, tail) in [("hydrochloride", " hydrochloride"), ("x HCl", " x HCl"), (".HCl", ".HCl"), ("(hydrochloride)", " (hydrochloride)"), ("monohydrochloride", " monohydrochloride")] {
            v.push((k, format!("{base}{tail}")));
        }
    }
    for alkyl in ["methyl", "ethyl", "tert-butyl", "benzyl"] {
        let Some(acid) = name.strip_prefix(alkyl).and_then(|r| r.strip_prefix(' ')).and_then(|r| r.strip_suffix("carboxylate")).filter(|r| !r.contains([' ', ';'])) else { continue };
        v.push(("acid ethyl ester", format!("{acid}carboxylic acid {alkyl} ester")));
        v.push(("acid ethyl-ester", format!("{acid}carboxylic acid {alkyl}-ester")));
        v.push(("ethyl ester of acid", format!("{alkyl} ester of {acid}carboxylic acid")));
        v.push(("Acid, ethyl Ester", format!("{acid}carboxylic Acid, {alkyl} Ester")));
    }
    if !name.contains([' ', ';']) {
        if let Some(h) = name.strip_suffix("carbonitrile") {
            v.push(("acid nitrile", format!("{h}carboxylic acid nitrile")));
        }
        for ring in ["pyridin", "pyrimidin", "quinolin", "quinazolin"] {
            for k in 2..=8 {
                if let Some(h) = name.strip_suffix(&format!("{ring}-{k}-amine")) {
                    v.push(("ring-ylamine", format!("{h}{ring}-{k}-ylamine")));
                }
            }
        }
        if name.ends_with("-one") {
            v.push(("-on", name[..name.len() - 1].to_string()));
        }
    }
    // `-2,2-dimethyl` → `-2, 2-dimethyl`
    for d in 2..=6 {
        v.push(("2, 2-", name.replace(&format!("-{d},{d}-di"), &format!("-{d}, {d}-di"))));
    }
    v.retain(|(_, n)| n != name);
    v
}

fn inchi(name: &str) -> Option<String> {
    molrs::inchi::inchi_of(&name2struct::parse(name).ok()?.to_smiles().ok()?).ok()
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow in debug builds; run with --release")]
fn spelling_variants_keep_the_structure() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../corpus/name2struct_pubchem.tsv.gz");
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(&path).expect("open")).read_to_string(&mut text).expect("gunzip");
    let names: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).filter_map(|l| l.split('\t').nth(2)).filter(|n| n.is_ascii()).collect();
    // 種類 -> [同じ, 別の構造, 読めない]
    type Tally = BTreeMap<&'static str, [usize; 3]>;
    let check = |names: &[&str]| {
        let (mut tally, mut shown) = (Tally::new(), vec![]);
        for name in names {
            let vs = variants(name);
            if vs.is_empty() {
                continue;
            }
            let Some(want) = inchi(name) else { continue };
            for (kind, n) in vs {
                let k = match inchi(&n) {
                    Some(got) if got == want => 0,
                    Some(_) => 1,
                    None => 2,
                };
                tally.entry(kind).or_default()[k] += 1;
                if k > 0 {
                    shown.push(format!("{} [{kind}] {n}", if k == 1 { "changed" } else { "lost   " }));
                }
            }
        }
        (tally, shown)
    };
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get()).min(8);
    let parts: Vec<(Tally, Vec<String>)> = std::thread::scope(|s| {
        let hs: Vec<_> = names.chunks(names.len().div_ceil(threads)).map(|c| s.spawn(|| check(c))).collect();
        hs.into_iter().map(|h| h.join().expect("worker")).collect()
    });
    let mut tally = Tally::new();
    let mut shown = vec![];
    for (t, s) in parts {
        for (kind, c) in t {
            let e = tally.entry(kind).or_default();
            (0..3).for_each(|k| e[k] += c[k]);
        }
        shown.extend(s);
    }
    let sum = |k: usize| tally.values().map(|t| t[k]).sum::<usize>();
    for (kind, t) in &tally {
        println!("{kind:24} same {:6} changed {:4} lost {:4}", t[0], t[1], t[2]);
    }
    for s in &shown {
        println!("{s}");
    }
    println!("spelling_variants: same {}, changed {}, lost {}", sum(0), sum(1), sum(2));
    assert!(sum(0) > 0);
    assert_eq!(sum(1), 0, "a spelling variant gives another structure");
    assert!(sum(2) <= MAX_LOST, "lost {} > {MAX_LOST}", sum(2));
}
