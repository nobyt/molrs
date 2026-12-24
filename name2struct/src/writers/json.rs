//! 内部表現と方言の特徴を JSON で書き出す (外部依存なし)。

use crate::dialect::{DialectFeature, DialectSet};
use crate::structure::{StereoDescriptor, StereoMode, Structure};

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn set(d: DialectSet) -> String {
    let v: Vec<String> = d.iter().map(|x| esc(x.as_str())).collect();
    format!("[{}]", v.join(","))
}

/// 構造・方言の特徴・両立する方言を 1 つの JSON にする。
pub fn to_json(name: &str, s: &Structure, features: &[DialectFeature], dialects: DialectSet, warnings: &[String]) -> String {
    let mut comps = Vec::new();
    for c in &s.components {
        let atoms: Vec<String> = c
            .atoms
            .iter()
            .map(|a| {
                let mut f = vec![format!("\"el\":{}", esc(&a.element)), format!("\"h\":{}", a.hydrogens)];
                if a.charge != 0 {
                    f.push(format!("\"charge\":{}", a.charge));
                }
                if let Some(i) = a.isotope {
                    f.push(format!("\"isotope\":{i}"));
                }
                if a.radical != 0 {
                    f.push(format!("\"radical\":{}", a.radical));
                }
                if let Some(l) = a.lambda {
                    f.push(format!("\"lambda\":{l}"));
                }
                format!("{{{}}}", f.join(","))
            })
            .collect();
        let bonds: Vec<String> = c.bonds.iter().map(|b| format!("[{},{},{}]", b.a, b.b, b.order.as_u8())).collect();
        let stereo: Vec<String> = c
            .stereo
            .iter()
            .map(|d| match d {
                StereoDescriptor::Tetrahedral { atom, cip, mode } => format!(
                    "{{\"type\":\"tetrahedral\",\"atom\":{atom},\"cip\":\"{cip}\",\"mode\":\"{}\"}}",
                    match mode {
                        StereoMode::Absolute => "absolute",
                        StereoMode::Relative => "relative",
                        StereoMode::Racemic => "racemic",
                    }
                ),
                StereoDescriptor::DoubleBond { a, b, cip, .. } => {
                    format!("{{\"type\":\"double_bond\",\"atoms\":[{a},{b}],\"cip\":\"{cip}\"}}")
                }
                StereoDescriptor::RingRelative { a, b, cis } => {
                    format!("{{\"type\":\"ring_relative\",\"atoms\":[{a},{b}],\"cis\":{cis}}}")
                }
                StereoDescriptor::Spatial { atom, nbrs, cw } => {
                    let n: Vec<String> = nbrs.iter().map(|x| x.map_or("null".to_string(), |v| v.to_string())).collect();
                    format!("{{\"type\":\"spatial\",\"atom\":{atom},\"neighbors\":[{}],\"clockwise\":{cw}}}", n.join(","))
                }
                StereoDescriptor::Unresolved { text, reason } => {
                    format!("{{\"type\":\"unresolved\",\"text\":{},\"reason\":{}}}", esc(text), esc(reason))
                }
            })
            .collect();
        let locants: Vec<String> = c
            .locants
            .iter()
            .map(|l| format!("{{\"atom\":{},\"parent\":{},\"label\":{}}}", l.atom, l.parent, esc(&l.label)))
            .collect();
        comps.push(format!(
            "{{\"count\":{},\"atoms\":[{}],\"bonds\":[{}],\"stereo\":[{}],\"locants\":[{}]}}",
            c.count,
            atoms.join(","),
            bonds.join(","),
            stereo.join(","),
            locants.join(",")
        ));
    }
    let feats: Vec<String> = features
        .iter()
        .map(|f| {
            format!(
                "{{\"kind\":{},\"span\":[{},{}],\"compatible\":{},\"rule\":{},\"note\":{}}}",
                esc(&format!("{:?}", f.kind)),
                f.span.start,
                f.span.end,
                set(f.compatible),
                f.rule.map(esc).unwrap_or_else(|| "null".into()),
                esc(&f.note)
            )
        })
        .collect();
    let warns: Vec<String> = warnings.iter().map(|w| esc(w)).collect();
    format!(
        "{{\"name\":{},\"formula\":{},\"dialects\":{},\"features\":[{}],\"warnings\":[{}],\"components\":[{}]}}",
        esc(name),
        esc(&s.formula()),
        set(dialects),
        feats.join(","),
        warns.join(","),
        comps.join(",")
    )
}
