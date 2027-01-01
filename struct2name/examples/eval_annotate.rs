//! 大規模アノテーション検証ツール。
//!
//! 使い方:
//!   cargo run --release -p struct2name --example eval_annotate -- [names_rs | pubchem | corpus | all]

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Read;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use molrs::graph::build_molecule_graph;
use struct2name::{annotate_name, smiles_to_iupac_annotated, AnnotatedName, AnnotationKind, NameError};

#[derive(Default)]
struct Report {
    total: usize,
    named_ok: usize,
    named_err: usize,
    align_err: Vec<String>,
    panic_err: Vec<String>,
    uncovered: Vec<String>,
    bad_span: Vec<String>,
    bad_bond: Vec<String>,
    bad_unsat: Vec<String>,
    bad_iso: Vec<String>,
    bad_rep: Vec<String>,
    bad_stereo: Vec<String>,
    weird_punct: Vec<String>,
    suspicious: Vec<String>,
    bad_json: Vec<String>,
    slow: Vec<String>,
}

fn check_annotated(id: &str, smi: &str, ann: &AnnotatedName, r: &mut Report) {
    let g = match build_molecule_graph(smi.trim()) {
        Ok(g) => g,
        Err(_) => return,
    };
    let n_kept = g.parser_to_graph.iter().flatten().count();
    if ann.atom_count != n_kept {
        r.bad_span.push(format!("{id}\t{smi}\t{}\tatom_count {} != {n_kept}", ann.name, ann.atom_count));
        return;
    }

    let mut back: Vec<Option<usize>> = vec![None; n_kept];
    for (pi, gi) in g.parser_to_graph.iter().enumerate() {
        if let Some(gi) = gi {
            if *gi < n_kept {
                back[*gi] = Some(pi);
            }
        }
    }
    let iso_of = |a: usize| back[a].and_then(|p| g.parsed.atoms[p].isotope);

    let mut bond_order: HashMap<[usize; 2], f64> = HashMap::new();
    for b in &g.bonds {
        if b.begin_idx < n_kept && b.end_idx < n_kept {
            let k = [b.begin_idx.min(b.end_idx), b.begin_idx.max(b.end_idx)];
            bond_order.insert(k, b.bond_order);
        }
    }

    let mut covered = vec![false; n_kept];
    let mut covered_struct = vec![false; n_kept];

    for a in &ann.annotations {
        if a.span.start >= a.span.end
            || a.span.end > ann.name.len()
            || !ann.name.is_char_boundary(a.span.start)
            || !ann.name.is_char_boundary(a.span.end)
        {
            r.bad_span.push(format!("{id}\t{smi}\t{}\tinvalid span {:?}", ann.name, a.span));
            continue;
        }
        let txt = ann.text(a);
        if a.atoms.is_empty() && a.bonds.is_empty() {
            r.bad_span.push(format!("{id}\t{smi}\t{}\tempty {:?} {:?}", ann.name, a.kind, txt));
        }

        // 先頭・末尾に意図しないハイフン・カンマ・空白がないかチェック
        if txt.starts_with(['-', ',', ' ']) || txt.ends_with(['-', ',', ' ']) {
            r.weird_punct.push(format!(
                "{id}\t{}\t{:?}\t{:?}\t{:?}",
                ann.name, a.kind, a.span, txt
            ));
        }

        // 構造トークンが1文字の英小文字・記号だけになっていないか、または非アルファベットだけになっていないかチェック
        if matches!(
            a.kind,
            AnnotationKind::Parent
                | AnnotationKind::FusionComponent
                | AnnotationKind::Substituent
                | AnnotationKind::Linker
                | AnnotationKind::Suffix
                | AnnotationKind::FunctionalClass
                | AnnotationKind::Bridge
                | AnnotationKind::Replacement
                | AnnotationKind::Unsaturation
                | AnnotationKind::Hydrogen
        ) {
            let has_alpha = txt.chars().any(|c| c.is_alphabetic());
            let tiny_lower = txt.chars().count() == 1 && !txt.chars().next().unwrap().is_ascii_uppercase();
            if !has_alpha || tiny_lower {
                r.suspicious.push(format!(
                    "{id}\t{}\t{:?}\t{:?}\t{:?}\tatoms={:?}",
                    ann.name, a.kind, a.span, txt, a.atoms
                ));
            }
        }

        for &at in &a.atoms {
            if at >= n_kept {
                r.bad_span.push(format!("{id}\t{smi}\t{}\toob atom {at}", ann.name));
            } else {
                covered[at] = true;
                if matches!(
                    a.kind,
                    AnnotationKind::Component
                        | AnnotationKind::Parent
                        | AnnotationKind::FusionComponent
                        | AnnotationKind::Substituent
                        | AnnotationKind::Linker
                        | AnnotationKind::Suffix
                        | AnnotationKind::FunctionalClass
                        | AnnotationKind::Bridge
                        | AnnotationKind::Isotope
                ) {
                    covered_struct[at] = true;
                }
            }
        }
        for &bd in &a.bonds {
            if bd[0] >= bd[1] || !bond_order.contains_key(&bd) {
                r.bad_bond.push(format!(
                    "{id}\t{smi}\t{}\tinvalid bond {bd:?} in {:?} {:?}",
                    ann.name, a.kind, txt
                ));
            }
        }

        match a.kind {
            AnnotationKind::Unsaturation => {
                // 不飽和結合は入力グラフ上で bond_order >= 1.5 のはず (芳香族環内の場合は 1.5)
                if a.bonds.is_empty() {
                    r.bad_unsat.push(format!("{id}\t{}\tno bonds for unsat {:?}", ann.name, txt));
                } else {
                    for &bd in &a.bonds {
                        let o = bond_order.get(&bd).copied().unwrap_or(0.0);
                        if o < 1.5 {
                            r.bad_unsat.push(format!("{id}\t{smi}\t{}\tunsat {:?} bond {bd:?} order={o}", ann.name, txt));
                        }
                    }
                }
            }
            AnnotationKind::Isotope => {
                let any_iso = a.atoms.iter().any(|&at| iso_of(at).is_some());
                if !any_iso {
                    r.bad_iso.push(format!("{id}\t{smi}\t{}\tiso {:?} atoms={:?} have no isotope", ann.name, txt, a.atoms));
                }
            }
            AnnotationKind::Replacement => {
                let any_c = a.atoms.iter().any(|&at| g.atoms[at].symbol == "C");
                if any_c {
                    r.bad_rep.push(format!("{id}\t{smi}\t{}\trep {:?} maps to C: atoms={:?}", ann.name, txt, a.atoms));
                }
            }
            AnnotationKind::Stereo => {
                // E/Z は結合を持ち、R/S は 1 原子を持つ (相対配置 cis/trans 環は 2 原子)
                if (txt.ends_with('E') || txt.ends_with('Z')) && a.bonds.is_empty() && a.atoms.len() != 2 {
                    r.bad_stereo.push(format!("{id}\t{smi}\t{}\tEZ {:?} without bond: atoms={:?}", ann.name, txt, a.atoms));
                }
            }
            _ => {}
        }
    }

    let uncov: Vec<(usize, &str)> = (0..n_kept)
        .filter(|&i| !covered_struct[i])
        .map(|i| (i, g.atoms[i].symbol.as_str()))
        .collect();
    if !uncov.is_empty() {
        r.uncovered.push(format!("{id}\t{smi}\t{}\tuncovered={uncov:?}", ann.name));
    }

    let js = ann.to_json();
    if let Err(e) = serde_json::from_str::<serde_json::Value>(&js) {
        r.bad_json.push(format!("{id}\t{}\t{e}", ann.name));
    }
}

fn run_batch(label: &str, items: &[(String, String, Option<String>)]) {
    let start = std::time::Instant::now();
    let next = AtomicUsize::new(0);
    let report = Mutex::new(Report::default());
    let nthreads = std::thread::available_parallelism().map_or(4, |n| n.get());

    std::thread::scope(|s| {
        for _ in 0..nthreads {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(s, || {
                    let mut local = Report::default();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some((id, smi, fixed_name)) = items.get(i) else { break };
                        local.total += 1;
                        let t0 = std::time::Instant::now();
                        let res = std::panic::catch_unwind(|| match fixed_name {
                            Some(name) => annotate_name(name, smi),
                            None => smiles_to_iupac_annotated(smi),
                        });
                        let ms = t0.elapsed().as_millis();
                        match res {
                            Ok(Ok(ann)) => {
                                local.named_ok += 1;
                                if ms > 1500 {
                                    local.slow.push(format!("{id}\t{ms}ms\t{smi}\t{}", ann.name));
                                }
                                check_annotated(id, smi, &ann, &mut local);
                            }
                            Ok(Err(NameError::Unsupported(msg))) if msg.starts_with("could not align") => {
                                local.named_ok += 1;
                                local.align_err.push(format!("{id}\t{smi}\t{msg}"));
                            }
                            Ok(Err(_)) => {
                                local.named_err += 1;
                            }
                            Err(_) => {
                                local.panic_err.push(format!("{id}\t{smi}"));
                            }
                        }
                    }
                    let mut g = report.lock().unwrap();
                    g.total += local.total;
                    g.named_ok += local.named_ok;
                    g.named_err += local.named_err;
                    g.align_err.extend(local.align_err);
                    g.panic_err.extend(local.panic_err);
                    g.uncovered.extend(local.uncovered);
                    g.bad_span.extend(local.bad_span);
                    g.bad_bond.extend(local.bad_bond);
                    g.bad_unsat.extend(local.bad_unsat);
                    g.bad_iso.extend(local.bad_iso);
                    g.bad_rep.extend(local.bad_rep);
                    g.bad_stereo.extend(local.bad_stereo);
                    g.weird_punct.extend(local.weird_punct);
                    g.suspicious.extend(local.suspicious);
                    g.bad_json.extend(local.bad_json);
                    g.slow.extend(local.slow);
                })
                .unwrap();
        }
    });

    let r = report.into_inner().unwrap();
    let secs = start.elapsed().as_secs_f64();
    println!("================ {label} ({secs:.2}s) ================");
    println!(
        "total={}  ok={}  named_err={}  align_err={}  panic={}",
        r.total,
        r.named_ok,
        r.named_err,
        r.align_err.len(),
        r.panic_err.len()
    );
    println!(
        "uncovered={}  bad_span={}  bad_bond={}  bad_unsat={}  bad_iso={}  bad_rep={}  bad_stereo={}  weird_punct={}  suspicious={}  bad_json={}  slow(>1.5s)={}",
        r.uncovered.len(),
        r.bad_span.len(),
        r.bad_bond.len(),
        r.bad_unsat.len(),
        r.bad_iso.len(),
        r.bad_rep.len(),
        r.bad_stereo.len(),
        r.weird_punct.len(),
        r.suspicious.len(),
        r.bad_json.len(),
        r.slow.len(),
    );
    let show = |tag: &str, v: &[String]| {
        if !v.is_empty() {
            println!("--- {tag} ({} total, showing up to 15) ---", v.len());
            for line in v.iter().take(15) {
                println!("  {line}");
            }
        }
    };
    show("PANIC", &r.panic_err);
    show("ALIGN_ERR", &r.align_err);
    show("BAD_SPAN", &r.bad_span);
    show("BAD_BOND", &r.bad_bond);
    show("UNCOVERED", &r.uncovered);
    show("BAD_UNSAT", &r.bad_unsat);
    show("BAD_ISO", &r.bad_iso);
    show("BAD_REP", &r.bad_rep);
    show("BAD_STEREO", &r.bad_stereo);
    show("WEIRD_PUNCT", &r.weird_punct);
    show("SUSPICIOUS", &r.suspicious);
    show("BAD_JSON", &r.bad_json);
    show("SLOW", &r.slow);
}

fn load_names_rs() -> Vec<(String, String, Option<String>)> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/names.rs");
    let text = std::fs::read_to_string(path).unwrap();
    let mut out = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for (ln, line) in text.lines().enumerate() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix("(\"") {
            // Rust 文字列リテラル内のエスケープ (\\) をアンエスケープ
            let mut smi = String::new();
            let mut chars = rest.chars();
            let mut closed = false;
            while let Some(c) = chars.next() {
                if c == '\\' {
                    if let Some(nx) = chars.next() {
                        smi.push(nx);
                    }
                } else if c == '"' {
                    closed = true;
                    break;
                } else {
                    smi.push(c);
                }
            }
            if closed && !smi.is_empty() && seen.insert(smi.clone()) {
                out.push((format!("L{}", ln + 1), smi, None));
            }
        }
    }
    out
}

fn load_pubchem() -> Vec<(String, String, Option<String>)> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/struct2name_pubchem.tsv.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text.lines()
        .filter_map(|l| l.split_once('\t'))
        .map(|(cid, smi)| (cid.to_string(), smi.to_string(), None))
        .collect()
}

fn load_corpus_names() -> Vec<(String, String, Option<String>)> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/names.jsonl.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if let Ok(v) = serde_json::from_str::<BTreeMap<String, String>>(line) {
            if let (Some(s), Some(n)) = (v.get("s"), v.get("name")) {
                out.push((format!("N{i}"), s.clone(), Some(n.clone())));
            }
        }
    }
    out
}

fn load_pubchem_names() -> Vec<(String, String, Option<String>)> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/name2struct_pubchem.tsv.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() >= 4 {
            out.push((format!("{}:{}", cols[0], cols[1]), cols[3].to_string(), Some(cols[2].to_string())));
        }
    }
    out
}

fn load_pubchem_inchi() -> Vec<(String, String, Option<String>)> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../corpus/pubchem_inchi.jsonl.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut out = Vec::new();
    for line in text.lines() {
        if let Ok(v) = serde_json::from_str::<BTreeMap<String, String>>(line) {
            if let (Some(cid), Some(s)) = (v.get("cid"), v.get("s")) {
                out.push((format!("CID{cid}"), s.clone(), None));
            }
        }
    }
    out
}

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_else(|| "all".into());
    if matches!(mode.as_str(), "names_rs" | "all" | "mega") {
        let items = load_names_rs();
        run_batch("struct2name/tests/names.rs", &items);
    }
    if matches!(mode.as_str(), "pubchem" | "all" | "mega") {
        let items = load_pubchem();
        run_batch("corpus/struct2name_pubchem.tsv.gz (1000 PubChem)", &items);
    }
    if matches!(mode.as_str(), "corpus" | "all" | "mega") {
        let items = load_corpus_names();
        run_batch("corpus/names.jsonl.gz (annotate_name)", &items);
    }
    if matches!(mode.as_str(), "pubchem_names" | "mega") {
        let items = load_pubchem_names();
        run_batch("corpus/name2struct_pubchem.tsv.gz (PubChem names)", &items);
    }
    if matches!(mode.as_str(), "pubchem_inchi" | "mega") {
        let items = load_pubchem_inchi();
        run_batch("corpus/pubchem_inchi.jsonl.gz (PubChem InChI SMILES)", &items);
    }
}
