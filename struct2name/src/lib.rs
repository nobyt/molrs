//! struct2name: 構造 (SMILES) から系統的な IUPAC 名を作る。[`name2struct`] の逆変換。
//!
//! 名前は必ず name2struct で読み戻し、入力と同じ構造になることを確かめてから返す。
//! 書き方の候補をすべて試しても元に戻らないときは、誤った名前を返さずエラーにする。
//!
//! ```
//! assert_eq!(struct2name::smiles_to_iupac("CC(C)O").unwrap(), "propan-2-ol");
//! ```

mod bridge;
mod bridged;
mod functional;
mod fused;
mod groups;
mod inorganic;
mod loc;
mod mol;
mod name;
mod rings;
mod text;

use molrs::graph::{build_molecule_graph, MoleculeGraph};

use mol::Mol;
use name::{Namer, Options};

/// 命名できなかった理由。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NameError {
    /// SMILES として読めない。
    InvalidSmiles(String),
    /// この構造の命名には対応していない。
    Unsupported(String),
    /// 作った名前を読み戻すと別の構造になった (最初に作った名前)。
    NotVerified { name: String, reason: Mismatch },
}

/// 読み戻した構造と入力の違い。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Mismatch {
    /// 名前が読めない。
    Unreadable(String),
    /// 結合・水素数・電荷・同位体のどれかが違う。
    Constitution,
    /// 立体だけが違う。
    Stereo,
}

impl std::fmt::Display for NameError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NameError::InvalidSmiles(s) => write!(f, "invalid SMILES: {s}"),
            NameError::Unsupported(s) => write!(f, "unsupported structure: {s}"),
            NameError::NotVerified { name, reason } => {
                let r = match reason {
                    Mismatch::Unreadable(e) => format!("cannot be read back ({e})"),
                    Mismatch::Constitution => "reads back as a different structure".into(),
                    Mismatch::Stereo => "reads back with different stereochemistry".into(),
                };
                write!(f, "generated name '{name}' {r}")
            }
        }
    }
}

impl std::error::Error for NameError {}

/// 比べるための正規形: 立体込みの InChI と、立体を除いた正準 SMILES。
///
/// InChI だけでは互変異性体を区別しないので、水素の位置まで見る正準 SMILES も比べる。
struct Reference {
    inchi: String,
    /// 立体中心でない橋頭の `@` を外したときの InChI。InChI はアダマンタンのような橋頭にも
    /// 印を付けるが、CIP の記述子がないので名前には書けない
    bare: Option<String>,
    flat: String,
    /// 重原子の同位体があるとき、それを除いた `flat`
    cold: Option<String>,
}

fn strip_stereo(smiles: &str) -> String {
    // 立体を表す記号は角括弧の中の @ と、結合の / \ だけ
    smiles.chars().filter(|c| !matches!(c, '@' | '/' | '\\')).collect()
}

/// `atoms` 番目の原子の `@` を消した SMILES。
fn without_marks(smiles: &str, atoms: &[usize]) -> String {
    let mut out = String::new();
    let mut n = 0;
    let mut bracket = false;
    let mut chars = smiles.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '[' => bracket = true,
            ']' => {
                bracket = false;
                n += 1;
            }
            '@' if bracket && atoms.contains(&n) => continue,
            _ if bracket => {}
            'C' if chars.peek() == Some(&'l') => n += 1,
            'B' if chars.peek() == Some(&'r') => n += 1,
            'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' | 'b' | 'c' | 'n' | 'o' | 'p' | 's' | '*' => n += 1,
            _ => {}
        }
        out.push(c);
    }
    out
}

fn flat(smiles: &str) -> Option<String> {
    let g = build_molecule_graph(&strip_stereo(smiles)).ok()?;
    let mut parts: Vec<String> = molrs::canon::to_canonical_smiles(&g).split('.').map(str::to_string).collect();
    parts.sort();
    Some(parts.join("."))
}

/// 橋のかかった環では芳香族の判定が SMILES の書き方で変わることがあるので、正準形を何度か
/// 読み直し、行き着いた形 (2 つの形を行き来することもある) のうち辞書順で最初のものを返す。
fn settle(s: String) -> String {
    let mut seen = vec![s];
    for _ in 0..6 {
        let Some(t) = flat(&seen[seen.len() - 1]) else { break };
        if let Some(k) = seen.iter().position(|x| *x == t) {
            return seen.drain(k..).min().unwrap();
        }
        seen.push(t);
    }
    seen.pop().unwrap()
}

/// 重原子の同位体を除いた `flat` (同位体がなければ None)。
fn cold(smiles: &str) -> Option<String> {
    let mut out = String::new();
    let mut any = false;
    let mut rest = smiles;
    while let Some(k) = rest.find('[') {
        let body = &rest[k + 1..];
        let el = body.trim_start_matches(|c: char| c.is_ascii_digit());
        out.push_str(&rest[..=k]);
        // 重水素・三重水素は水素の数に響くので残す
        let heavy = !el.starts_with('H') || el.starts_with("He") || el.starts_with("Hg") || el.starts_with("Ho") || el.starts_with("Hf");
        any |= heavy && el.len() < body.len();
        rest = if heavy { el } else { body };
    }
    out.push_str(rest);
    if any { flat(&out) } else { None }
}

fn no_stereo(i: &str) -> String {
    i.split('/').filter(|l| !matches!(l.chars().next(), Some('t' | 'm' | 's' | 'b'))).collect::<Vec<_>>().join("/")
}

impl Reference {
    fn new(smiles: &str, g: &MoleculeGraph) -> Result<Reference, NameError> {
        let inchi = molrs::inchi::to_inchi(g).map_err(|e| NameError::Unsupported(format!("InChI: {e}")))?;
        Ok(Reference { inchi, bare: None, cold: cold(smiles), flat: flat(smiles).ok_or_else(|| NameError::InvalidSmiles(smiles.into()))? })
    }

    /// 立体中心でない橋頭 (`idle`) の印を外した形でも照合できるようにする。
    fn ignoring(mut self, smiles: &str, parts: &[Mol]) -> Reference {
        let idle: Vec<usize> = parts.iter().flat_map(|m| m.idle.iter().copied()).collect();
        if !idle.is_empty() {
            self.bare = molrs::inchi::inchi_of(&without_marks(smiles, &idle)).ok();
        }
        self
    }

    fn check(&self, name: &str) -> Result<(), Mismatch> {
        let bad = |e: String| Mismatch::Unreadable(e);
        let r = name2struct::parse(name).map_err(|e| bad(e.to_string()))?;
        let s = r.to_smiles().map_err(|e| bad(e.to_string()))?;
        let i = molrs::inchi::inchi_of(&s).map_err(|e| bad(e.to_string()))?;
        // 動く水素を挟んだ標識 (`C(=[18O])O` と `C(=O)[18OH]`) は同じ物質で、名前でも区別しない
        let same = || {
            let f = flat(&s);
            f.as_deref() == Some(&self.flat) || self.cold.is_some() && cold(&s) == self.cold || f.is_some_and(|f| settle(f) == settle(self.flat.clone()))
        };
        if no_stereo(&i) != no_stereo(&self.inchi) || !same() {
            return Err(Mismatch::Constitution);
        }
        if i != self.inchi && self.bare.as_ref() != Some(&i) {
            return Err(Mismatch::Stereo);
        }
        Ok(())
    }
}

/// 名前 `name` を name2struct で読むと `smiles` と同じ構造になるか。
pub fn verify(name: &str, smiles: &str) -> Result<(), NameError> {
    let smiles = &halogen_oxides(smiles.trim());
    let g = build_molecule_graph(smiles).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let parts = Mol::from_graph(&g).unwrap_or_default();
    Reference::new(smiles, &g)?.ignoring(smiles, &parts).check(name).map_err(|reason| NameError::NotVerified { name: name.into(), reason })
}

/// PubChem の `[O-][Cl+3]([O-])([O-])[O-]` は過塩素酸イオン `[O-]Cl(=O)(=O)=O` の別の書き方。
fn halogen_oxides(smiles: &str) -> String {
    let mut s = smiles.to_string();
    for x in ["Cl", "Br", "I"] {
        // RDKit の正準 SMILES は酸も電荷を分けて書く (`[O-][I+2]([O-])O`)
        s = s.replace(&format!("[O-][{x}+3]([O-])([O-])O"), &format!("O={x}(=O)(=O)O"));
        s = s.replace(&format!("[O-][{x}+2]([O-])"), &format!("O={x}(=O)")).replace(&format!("[{x}+2]([O-])[O-]"), &format!("{x}(=O)=O"));
        s = s.replace(&format!("[{x}+3]([O-])([O-])[O-]"), &format!("{x}(=O)(=O)=O"));
    }
    s
}

/// SMILES から IUPAC 名を作る。返す名前は name2struct で元の構造に戻ることを確かめてある。
pub fn smiles_to_iupac(smiles: &str) -> Result<String, NameError> {
    let smiles = &halogen_oxides(smiles.trim());
    let g = build_molecule_graph(smiles).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let parts = Mol::from_graph(&g)?;
    let reference = Reference::new(smiles, &g)?.ignoring(smiles, &parts);
    let mut first: Option<NameError> = None;
    let mut tried: Vec<String> = Vec::new();
    for opt in variants() {
        for joined in [Join::Words, Join::Semicolon, Join::Neutral] {
            let name = match assemble(&parts, opt, joined) {
                Ok(n) => n,
                Err(e) => {
                    first.get_or_insert(e);
                    continue;
                }
            };
            if tried.contains(&name) {
                continue;
            }
            match reference.check(&name) {
                Ok(()) => return Ok(name),
                Err(reason) => {
                    if !matches!(first, Some(NameError::NotVerified { .. })) {
                        first = Some(NameError::NotVerified { name: name.clone(), reason });
                    }
                }
            }
            tried.push(name);
        }
    }
    Err(first.unwrap_or_else(|| NameError::Unsupported("empty structure".into())))
}

/// 確かめる前の名前 (規則どおりの第一候補)。開発・診断用。
pub fn first_candidate(smiles: &str) -> Result<String, NameError> {
    let g = build_molecule_graph(smiles.trim()).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    assemble(&Mol::from_graph(&g)?, Options::default(), Join::Words)
}

/// 試す書き方の順。
fn variants() -> Vec<Options> {
    let mut v = Vec::new();
    for skip in 0..3 {
        for ring_alt in 0..2 {
            for plain_h in [false, true] {
                v.push(Options { ring_alt, plain_h, skip });
            }
        }
    }
    v
}

fn one(m: &Mol, opt: Options) -> Result<String, NameError> {
    // 1 原子だけの化学種: 慣用の名前が読み戻せなければ (第 2 候補から)、元素名か水素化物の語尾で書く
    let single = || match &m.atoms[..] {
        [a] => name2struct::mononuclear::name(&a.el, a.iso, i32::from(a.q), i32::from(a.h)),
        _ => None,
    };
    if let Some(n) = single().filter(|_| opt.skip > 0) {
        return Ok(n);
    }
    if let Some(n) = inorganic::name(m) {
        return Ok(n);
    }
    if m.atoms.len() > 400 {
        return Err(NameError::Unsupported("too many atoms".into()));
    }
    Namer::new(m, opt).component()
}

/// 成分のつなぎ方。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Join {
    /// `sodium(1+) acetate`
    Words,
    /// `sodium(1+); acetate`
    Semicolon,
    /// 陰イオンと並ぶ中性の金属を `copper(0)` と書く (`copper` だけではイオンとも読める)
    Neutral,
}

/// 成分の名前をつなぐ。塩は陽イオン → 陰イオン、付加物は `hydrochloride` などの語。
fn assemble(parts: &[Mol], opt: Options, join: Join) -> Result<String, NameError> {
    let mut names: Vec<(i32, bool, String, usize)> = Vec::new();
    for m in parts {
        let q: i32 = m.atoms.iter().map(|a| a.q as i32).sum();
        // 上位の候補の飛ばし方は成分ごと: その順位に書ける候補のない成分は次の順位で
        let mut n = one(m, opt).or_else(|e| (0..5).filter(|&k| k != opt.skip).find_map(|skip| one(m, Options { skip, ..opt }).ok()).ok_or(e))?;
        if join == Join::Neutral && m.atoms.len() == 1 && q == 0 && m.atoms[0].h == 0 && inorganic::metal(&m.atoms[0].el).is_some() {
            n.push_str("(0)");
        }
        let small = inorganic::name(m).is_some();
        match names.iter_mut().find(|x| x.2 == n) {
            Some(x) => x.3 += 1,
            None => names.push((q, small, n, 1)),
        }
    }
    if names.len() == 1 && names[0].3 == 1 {
        return Ok(names.remove(0).2);
    }
    if join != Join::Words {
        // 陽イオン、大きい成分、付加物の順
        names.sort_by_key(|x| (x.0 <= 0, x.0 == 0 && x.1, x.2.clone()));
        return Ok(names.iter().flat_map(|x| std::iter::repeat_n(x.2.as_str(), x.3)).collect::<Vec<_>>().join("; "));
    }
    let salt = names.iter().any(|x| x.0 > 0) && names.iter().any(|x| x.0 < 0);
    names.sort_by_key(|x| (if x.0 > 0 { 0 } else if x.0 < 0 { 1 } else if !x.1 { if salt { 3 } else { 0 } } else { 2 }, x.2.clone()));
    let organics = names.iter().filter(|x| !x.1).count();
    if organics > 1 && !salt || names.iter().any(|x| x.3 > 1 && !x.1) || salt && names.iter().any(|x| x.0 == 0 && !x.1) {
        return Err(NameError::Unsupported("mixture".into()));
    }
    let mut out = Vec::new();
    for (_, _, n, k) in &names {
        // `diazanium` `triazanide` `disulfanide` は鎖の母体の名前でもある
        out.push(match *k {
            1 => n.clone(),
            k if n.ends_with("anium") || ["az", "phosph", "ars", "sulf", "sel", "tell", "sil", "bor"].iter().any(|s| n.strip_suffix("anide") == Some(s)) => format!("{}({n})", text::bis(k)),
            k => format!("{}{n}", text::di(k)),
        });
    }
    Ok(out.join(" "))
}
