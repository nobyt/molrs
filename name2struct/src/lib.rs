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
mod budget;
pub mod build;
pub mod dehyphen;
mod detect;
pub mod dialect;
pub mod lexicon;
mod metal_salt;
pub mod mononuclear;
pub mod normalize;
pub mod parser;
mod reread;
pub mod structure;
pub mod writers;

pub use build::BuildError;
pub use dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
pub use structure::Structure;
pub use writers::WriteError;

use budget::{ParseClockGuard, over_budget};
use metal_salt::{metal_salt_components, split_metal_salt, split_ratio};
use reread::{compound_label_strip, parse_dehyphenated, parse_inner_salt, parse_joined, parse_mixture, parse_mononuclear, parse_radical, parse_split_class, parse_unbracketed_mult, strip_exo_endo, unresolved_rs};
use reread::ester::{parse_cas_bare_ester, parse_cas_locant_ester, parse_cas_ratio_ester, parse_ester_with};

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
///
/// 名前全体として読めなければ、空白で区切った完結した化合物名の並び (混合物の記録
/// `Diethyl ether methanol`, `Toluene isopropyl alcohol`) として読む。
pub fn parse(name: &str) -> Result<ParseResult, BuildError> {
    let _clock = ParseClockGuard::enter();
    if over_budget() {
        return Err(BuildError::Unsupported("parse time budget exceeded".into()));
    }
    if let Some(r) = parse_mononuclear(name, true) {
        return Ok(r);
    }
    if let Some(r) = parse_cas_ratio_ester(name) {
        return Ok(r);
    }
    let (first, cut) = parser::watch_cut(|| parse_single(name));
    let err = match first {
        // `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester`: 先頭の R/S が酸の側に立体中心を見つけられなければ、
        // エステル全体の前に置いて読み直す
        Ok(r) if (name.starts_with("(S)-") || name.starts_with("(R)-")) && name.to_ascii_lowercase().contains(" ester") && unresolved_rs(&r) => {
            normalize::LEAD_STEREO_FRONT.with(|c| c.set(true));
            let r2 = parse_single(name);
            normalize::LEAD_STEREO_FRONT.with(|c| c.set(false));
            return Ok(match r2 {
                Ok(r2) if !unresolved_rs(&r2) => r2,
                _ => r,
            });
        }
        Ok(r) => return Ok(r),
        Err(e) => e,
    };
    if cut {
        if let Ok(r) = parser::wide(3, || parse_single(name)) {
            return Ok(r);
        }
    }
    if over_budget() {
        return Err(err);
    }
    // `...-benzenesulfonamide (10b)`, `...oxazol-5(4H)-one (IIIg)`: 論文の化合物番号の後置は読み捨てる
    if let Some(core) = compound_label_strip(name) {
        if let Ok(mut r) = parse(core) {
            r.name = name.to_string();
            r.warnings.push("ignored a trailing compound label".into());
            return Ok(r);
        }
    }
    // `trans 4-Isobutoxycyclohexanamine`: 頭の cis/trans の後の空白をハイフンに
    for w in ["cis ", "trans ", "Cis ", "Trans ", "CIS ", "TRANS "] {
        if let Some(rest) = name.strip_prefix(w) {
            if rest.starts_with(|c: char| c.is_ascii_digit()) {
                if let Ok(mut r) = parse(&format!("{}-{rest}", w.trim_end())) {
                    r.name = name.to_string();
                    return Ok(r);
                }
            }
        }
    }
    // `(3-endo)-3-methoxy-8-azabicyclo[3.2.1]octane`, `exo-2-norbornanol`: 橋かけ環の exo/endo/syn/anti は
    // 立体を決めないで読む
    if let Some(core) = strip_exo_endo(name) {
        if let Ok(mut r) = parse(&core) {
            r.name = name.to_string();
            r.warnings.push("exo/endo/syn/anti descriptors not applied".into());
            return Ok(r);
        }
    }
    // `3-Bromo-6-fluoro-2-methoxypyridine-4,5-d2`: 重水素の記述子を母体の直前に置き直して読む
    if matches!(err, BuildError::Locant(_)) && name.contains("-d") {
        for shift in 1..40 {
            normalize::DEUT_SHIFT.with(|c| c.set(shift));
            let r = parse_single(name);
            let out = normalize::DEUT_SHIFT.with(|c| c.replace(0)) == usize::MAX;
            if let Ok(r) = r {
                return Ok(r);
            }
            if out {
                break;
            }
        }
    }
    // `(Z)-N'-(p-tolyl)thiazole-2-carbohydrazonoyl cyanide`: hydrazonoyl の末端の N を N' と書いたもの
    // (`=N-` には置換できないので N' は末端の N のこと)
    if matches!(&err, BuildError::Locant(m) if m.contains("no position N'")) && name.contains("hydrazonoyl") && !name.contains("N-") {
        if let Ok(mut r) = parse_single(&name.replace("N'-", "N-")) {
            r.name = name.to_string();
            r.warnings.push("read N' of a hydrazonoyl group as its terminal N".into());
            return Ok(r);
        }
    }
    // `trans-[2-(4-chloro-2-nitroanilino)-2-oxoethyl] (1S,2S)-2-methylcyclopropane-1-carboxylate`: エステルの
    // アルキルの括弧の前の cis/trans (後ろの (R,S) と同じ環の相対配置) は読み捨てる
    for p in ["cis-", "trans-", "Cis-", "Trans-"] {
        if let Some(rest) = name.strip_prefix(p).filter(|r| r.starts_with(['[', '(']) && r.contains(") ") || r.contains("] ")) {
            if let Ok(mut r) = parse_single(rest) {
                r.name = name.to_string();
                r.warnings.push(format!("ignored the leading '{p}' before an ester group"));
                return Ok(r);
            }
        }
    }
    if let Some(r) = parse_inner_salt(name) {
        return Ok(r);
    }
    // PubChem の一部の登録名は 78 文字目で折り返した空白が残っている
    // (`...methyl]pi perazinyl ketone`, `...phen yl phenyl ketone`): 語の途中のその空白を詰める
    let b = name.as_bytes();
    if b.len() > 80 && b[78] == b' ' && b[77].is_ascii_alphabetic() && b[79].is_ascii_lowercase() {
        let joined = format!("{}{}", &name[..78], &name[79..]);
        if let Ok(mut r) = parse(&joined) {
            r.name = name.to_string();
            r.warnings.push("read with a line-wrap space at column 78 removed".into());
            return Ok(r);
        }
    }
    // 語の中に入った空白 (`cyclohexane carboxylic acid`, `hydrazine carboxylate`, `9,10-dihydro anthracene`):
    // 空白を 1 つ詰めて読めればそれ
    if let Some(r) = parse_mixture(name).or_else(|| parse_mononuclear(name, false)) {
        return Ok(r);
    }
    parse_joined(name)
        .or_else(|| parse_split_class(name))
        .or_else(|| parse_unbracketed_mult(name))
        .or_else(|| parse_ester_with(name))
        .or_else(|| parse_radical(name))
        .or_else(|| parse_cas_locant_ester(name))
        .or_else(|| parse_cas_bare_ester(name))
        .or_else(|| parse_dehyphenated(name))
        .ok_or(err)
}

fn parse_single(name: &str) -> Result<ParseResult, BuildError> {
    if over_budget() {
        return Err(BuildError::Unsupported("parse time budget exceeded".into()));
    }
    let n = normalize::normalize(name);
    if n.text.is_empty() {
        return Err(BuildError::Syntax("empty name".into()));
    }
    // 写像で ASCII にならない文字は読めない (parser はバイト位置で切るので先に断る)
    if let Some(c) = n.text.chars().find(|c| !c.is_ascii()) {
        return Err(BuildError::Syntax(format!("unsupported character '{c}'")));
    }
    // 末尾の成分比 `sulfate (2:1)`, `ethanedioate (1:3)`, `(1:1:1)`: 外して組み立て、成分の数が
    // 比の項数と同じなら各成分の個数にする
    let (body, mut ratio) = split_ratio(&n.text);
    // `Octanamide, N-hydroxy-, potassium salt`, `N-acetylmethionine magnesium salt (2:1)`:
    // 金属の塩は、中性の化合物から最も酸性の H を除いた陰イオンと金属イオン
    let (body, metal_salt) = split_metal_salt(body);
    let p = parser::Parser::new(body);
    let parsed = p.parse();
    let mut built = match build::build(&parsed) {
        Ok(b) => b,
        // PubChem の縮合環の番号が規則の番号と違う (`2,3a-dihydro-1H-pyrrolo[2,3-b]indole` の 8b): ロカントが
        // 見つからなければ、配向規則を満たす他の番号付けを順に試す
        Err(BuildError::Locant(m)) if m.starts_with("no position") && body.contains('[') => {
            let mut res = Err(BuildError::Locant(m));
            for k in 1..6 {
                build::fusion::ALT_NUMBERING.with(|c| c.set(k));
                let r = build::build(&parsed);
                build::fusion::ALT_NUMBERING.with(|c| c.set(0));
                if let Ok(b) = r {
                    res = Ok(b);
                    break;
                }
                if matches!(&r, Err(BuildError::Locant(x)) if x.starts_with("no alternative")) {
                    break;
                }
            }
            res?
        }
        // `1-sulfonylheptane`, `1,5-disulfonylnaphthalene`: 末端の sulfonyl を =S(=O)=O として読み直す
        Err(BuildError::Semantic(m)) if ["sulfonyl", "sulfinyl", "carbonyl"].iter().any(|x| m == format!("bare linker {x} as a terminal prefix")) => {
            build::BARE_LINKER_YLIDENE.with(|c| c.set(true));
            let r = build::build(&parsed);
            build::BARE_LINKER_YLIDENE.with(|c| c.set(false));
            r.map_err(|_| BuildError::Semantic(m))?
        }
        Err(e) => return Err(e),
    };
    // PubChem の `...;methylidenezirconium(2+);cyclopenta-1,3-diene;dichloride` は配位子の陰イオン (-ide) を
    // 書いていない。どの炭素が負かも名前からは決まらないので、中性のジエンにせず誤りにする
    let charged_metal = built.ast.parts.iter().flat_map(|p| &p.words).any(|w| matches!(w, ast::WordAst::Subst(s) if s.charge.is_some()));
    if charged_metal
        && body.to_ascii_lowercase().split(';').any(|p| ["1,3", "1,4", "2,4"].iter().any(|l| p.contains(&format!("cyclopenta-{l}-dien"))) && !p.contains("-id"))
    {
        return Err(BuildError::Semantic("cyclopentadiene ligand of a metal cation has no charge".into()));
    }
    if let Some((elem, q, mult)) = metal_salt {
        metal_salt_components(&mut built, elem, q, mult, ratio.take())?;
    }
    if let Some(mut r) = ratio {
        // `glycine hydrate (2:1)`, `... hydrochloride (2:1)`: 比は名前の順 (化合物 : 付加物)。水・HCl は成分の
        // 先頭に来るので、炭素のない成分が先で炭素のある成分が後なら逆にあてる
        let comps = &built.structure.components;
        let has_c = |c: &structure::Component| c.atoms.iter().any(|a| a.element == "C");
        // (`X, hydrochloride, hydrate (1:2:2)` の成分は water, HCl, X の順 = 名前の逆)
        let k = comps.len();
        if r.len() == k && k >= 2 && has_c(&comps[k - 1]) && comps[..k - 1].iter().all(|c| !has_c(c)) && comps.iter().all(|c| c.charge() == 0) {
            r.reverse();
        }
        // `... chloride hemihydrate` → `... chloride hydrate (2:1)`: 水が 1 つ、ほかの成分 (塩) は 2 倍
        let is_water = |c: &structure::Component| c.atoms.len() == 1 && c.atoms[0].element == "O" && c.atoms[0].hydrogens == 2;
        let n_water = built.structure.components.iter().filter(|c| is_water(c)).count();
        if r.len() == 2 && built.structure.components.len() > 2 && n_water == 1 {
            for c in built.structure.components.iter_mut() {
                c.count = if is_water(c) { r[1] } else { c.count * r[0] };
            }
        } else if r.len() == built.structure.components.len() {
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
