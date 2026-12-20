//! name2struct: IUPAC 名 → フォーマット非依存の内部表現。
//!
//! IUPAC 1993 Guide・2013 勧告 (PIN / GIN)・PubChem の書き方に対応し、
//! 名前のどの特徴がどの方言に由来するかも返す。
//!
//! ```
//! let r = name2struct::parse("propan-2-ol").unwrap();
//! assert_eq!(r.to_smiles().unwrap(), "CC(C)O");
//! assert!(r.dialects.contains(name2struct::dialect::Dialect::Iupac2013Pin));
//! ```

pub mod ast;
pub mod build;
mod detect;
pub mod dialect;
pub mod lexicon;
pub mod normalize;
pub mod parser;
pub mod structure;
pub mod writers;

pub use build::BuildError;
pub use dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
pub use structure::Structure;
pub use writers::WriteError;

/// 名前の解析結果。
#[derive(Debug, Clone)]
pub struct ParseResult {
    /// 入力そのまま。
    pub name: String,
    /// 正規化した名前 (AST の span はこの文字列のバイト位置)。
    pub normalized: String,
    pub ast: ast::NameAst,
    pub structure: Structure,
    /// 方言の特徴 (span は入力の文字位置)。
    pub features: Vec<DialectFeature>,
    /// すべての特徴と両立する方言。
    pub dialects: DialectSet,
    pub warnings: Vec<String>,
}

/// 名前を解析して内部表現を作る。
pub fn parse(name: &str) -> Result<ParseResult, BuildError> {
    let n = normalize::normalize(name);
    if n.text.is_empty() {
        return Err(BuildError::Syntax("empty name".into()));
    }
    // 末尾の成分比 `sulfate (2:1)`, `ethanedioate (1:3)`, `(1:1:1)`: 外して組み立て、成分の数が
    // 比の項数と同じなら各成分の個数にする
    let (body, ratio) = split_ratio(&n.text);
    let p = parser::Parser::new(body);
    let mut built = build::build(&p.parse())?;
    if let Some(r) = ratio {
        if r.len() == built.structure.components.len() {
            for (c, k) in built.structure.components.iter_mut().zip(r) {
                c.count = k;
            }
        } else if r.iter().any(|&k| k != 1) {
            built.warnings.push(format!("ratio with {} terms for {} components ignored", r.len(), built.structure.components.len()));
        }
    }
    let mut features = detect::detect(&built.ast, &n.text);
    features.extend(built.features);
    let mut seen = std::collections::HashSet::new();
    features.retain(|f| seen.insert((format!("{:?}", f.kind), f.span.clone())));
    for f in &mut features {
        f.span = n.orig_span(f.span.clone());
    }
    features.sort_by_key(|f| (f.span.start, f.span.end));
    let dialects = dialect::overall(&features);
    Ok(ParseResult {
        name: name.to_string(),
        normalized: n.text,
        ast: built.ast,
        structure: built.structure,
        features,
        dialects,
        warnings: built.warnings,
    })
}

/// `... sulfate (2:1)` → (`... sulfate`, [2, 1])。比は 2 項以上で各項 1..=9。
fn split_ratio(t: &str) -> (&str, Option<Vec<u32>>) {
    let Some(inner) = t.strip_suffix(')') else { return (t, None) };
    let Some(k) = inner.rfind(" (") else { return (t, None) };
    let terms: Vec<&str> = inner[k + 2..].split(':').collect();
    if terms.len() < 2 || !terms.iter().all(|s| s.len() == 1 && s.as_bytes()[0].is_ascii_digit() && *s != "0") {
        return (t, None);
    }
    let body = t[..k].trim_end_matches(',');
    (body, Some(terms.iter().map(|s| s.parse().unwrap_or(1)).collect()))
}

impl ParseResult {
    /// SMILES (内部表現から直接書く。立体は molrs で確かめて決める)。
    pub fn to_smiles(&self) -> Result<String, WriteError> {
        writers::to_smiles(&self.structure).map(|x| x.0)
    }

    pub fn to_canonical_smiles(&self) -> Result<String, WriteError> {
        writers::to_canonical_smiles(&self.structure)
    }

    pub fn to_inchi(&self) -> Result<String, WriteError> {
        writers::to_inchi(&self.structure)
    }

    pub fn to_inchi_key(&self) -> Result<String, WriteError> {
        writers::to_inchi_key(&self.structure)
    }

    pub fn to_molfile(&self) -> Result<String, WriteError> {
        writers::to_molfile(&self.structure, &self.name)
    }

    pub fn to_json(&self) -> String {
        let mut warnings = self.warnings.clone();
        if let Ok((_, w)) = writers::to_smiles(&self.structure) {
            warnings.extend(w);
        }
        writers::to_json(&self.name, &self.structure, &self.features, self.dialects, &warnings)
    }
}
