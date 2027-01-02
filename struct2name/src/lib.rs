//! struct2name: 構造 (SMILES) から系統的な IUPAC 名を作る。[`name2struct`] の逆変換。
//!
//! 名前は必ず name2struct で読み戻し、入力と同じ構造になることを確かめてから返す。
//! 書き方の候補をすべて試しても元に戻らないときは、誤った名前を返さずエラーにする。
//!
//! ```
//! assert_eq!(struct2name::smiles_to_iupac("CC(C)O").unwrap(), "propan-2-ol");
//! ```

mod annotate;
mod assembly;
mod bridge;
mod bridged;
mod functional;
mod fused;
mod groups;
mod inorganic;
mod loc;
mod mol;
mod name;
mod ocene;
mod rings;
mod text;

use molrs::graph::{build_molecule_graph, MoleculeGraph};

use mol::Mol;
use name::{Namer, Options};

pub use annotate::{AnnotatedName, AnnotationKind, NameAnnotation};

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
    smiles: String,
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
    edit_marks(smiles, atoms, false)
}

/// `atoms` 番目の原子の `@` を消すか (`flip` なら) `@` と `@@` を入れ替えた SMILES。
fn edit_marks(smiles: &str, atoms: &[usize], flip: bool) -> String {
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
            '@' if bracket && atoms.contains(&n) => {
                let two = chars.next_if_eq(&'@').is_some();
                if flip {
                    out.push_str(if two { "@" } else { "@@" });
                }
                continue;
            }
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

/// `@` の付いた原子の番号。
fn marked(smiles: &str) -> Vec<usize> {
    let n = smiles.chars().filter(|c| c.is_ascii_alphabetic() || *c == '*').count();
    (0..n).filter(|&a| without_marks(smiles, &[a]).len() < smiles.len()).collect()
}

fn flat(smiles: &str) -> Option<String> {
    canonical(&strip_stereo(smiles))
}

/// 成分ごとに並べた正準 SMILES (立体も書く)。
fn canonical(smiles: &str) -> Option<String> {
    let g = build_molecule_graph(smiles).ok()?;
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

/// 二重結合の置き方 (ケクレ構造) によらない正準形。どの原子の水素の数、電荷、結合次数の和も残るので、
/// 互変異性体やラジカルは区別する。芳香族と見なされない共役環 (`biphenylene` の 4 員環、`[8]annulene`)
/// では、名前は二重結合の置き方を決めない。`spread` ならアミジニウム・グアニジニウムの電荷の位置にもよらない。
/// マグネシウムの共有結合はイオンに分けて比べる (`C[Mg]Br` の名前 `bromo(methyl)magnesium` を name2struct は
/// PubChem と同じ `[Mg+2].[Br-].[CH3-]` に読む)。
fn kekule_free(smiles: &str, spread: bool) -> Option<String> {
    let g = build_molecule_graph(&strip_stereo(smiles)).ok()?;
    let n = g.atoms.len();
    let heavy = |i: usize| g.atoms[i].symbol != "H";
    let mut sum = vec![0.0; n];
    for (k, b) in g.bonds.iter().enumerate() {
        let o = g.kekule_bond_orders.get(k).copied().unwrap_or(b.bond_order);
        sum[b.begin_idx] += o;
        sum[b.end_idx] += o;
    }
    let mut charge: Vec<i32> = g.atoms.iter().map(|a| a.formal_charge as i32).collect();
    let mg = |i: usize| g.atoms[i].symbol == "Mg";
    let ionic: Vec<bool> = g.bonds.iter().map(|b| heavy(b.begin_idx) && heavy(b.end_idx) && mg(b.begin_idx) != mg(b.end_idx) && charge[b.begin_idx] >= 0 && charge[b.end_idx] >= 0).collect();
    for (k, b) in g.bonds.iter().enumerate().filter(|x| ionic[x.0]) {
        let o = g.kekule_bond_orders.get(k).copied().unwrap_or(b.bond_order);
        for i in [b.begin_idx, b.end_idx] {
            sum[i] -= o;
            charge[i] += if mg(i) { o.round() as i32 } else { -(o.round() as i32) };
        }
    }
    // シクロペンタジエニドの電荷は 5 つの炭素のどこに書いても同じ (電荷の数は InChI が見る)
    let order = |a: usize, b: usize| {
        let k = g.bonds.iter().position(|x| (x.begin_idx, x.end_idx) == (a, b) || (x.begin_idx, x.end_idx) == (b, a));
        k.map_or(0, |k| g.kekule_bond_orders.get(k).copied().unwrap_or(g.bonds[k].bond_order).round() as i32)
    };
    let carbons = |a: usize, o: i32| -> Vec<usize> { g.adjacency[a].iter().copied().filter(|&b| g.atoms[b].symbol == "C" && order(a, b) == o).collect() };
    for a in (0..n).filter(|&a| g.atoms[a].symbol == "C" && g.atoms[a].formal_charge == -1) {
        let diene = |b: usize, c: usize| carbons(b, 2).iter().any(|&d| carbons(c, 2).iter().any(|&e| d != e && order(d, e) == 1));
        let side = carbons(a, 1);
        if side.iter().any(|&b| side.iter().any(|&c| b < c && diene(b, c))) {
            charge[a] = 0;
            sum[a] += 1.0;
        }
    }
    if spread {
        let mut any = false;
        for (k, b) in g.bonds.iter().enumerate() {
            let o = g.kekule_bond_orders.get(k).copied().unwrap_or(b.bond_order);
            for (c, x) in [(b.begin_idx, b.end_idx), (b.end_idx, b.begin_idx)] {
                let amino = |j: usize| j != x && g.atoms[j].symbol == "N" && g.atoms[j].formal_charge == 0;
                if o.round() == 2.0 && g.atoms[c].symbol == "C" && g.atoms[x].symbol == "N" && charge[x] == 1 && g.adjacency[c].iter().any(|&j| amino(j)) {
                    charge[x] = 0;
                    sum[x] -= 1.0;
                    sum[c] -= 1.0;
                    any = true;
                }
            }
        }
        if !any {
            return None;
        }
    }
    // 結合を単結合だけにし、結合次数の和は同位体の数字の所に書いておく
    let mut s = String::new();
    for i in (0..n).filter(|&i| heavy(i)) {
        let a = &g.atoms[i];
        let h = g.adjacency[i].iter().filter(|&&j| !heavy(j)).count();
        s.push_str(if s.is_empty() { "" } else { "." });
        s.push_str(&format!("[{}{}", sum[i].round() as u32 + 1, a.symbol));
        if h > 0 {
            s.push_str(&format!("H{h}"));
        }
        if charge[i] != 0 {
            s.push_str(&format!("{:+}", charge[i]));
        }
        s.push(']');
        for (k, b) in g.bonds.iter().enumerate() {
            if (b.begin_idx == i || b.end_idx == i) && heavy(b.begin_idx) && heavy(b.end_idx) && !ionic[k] {
                if k + 10 > 99 {
                    s.push_str(&format!("%({})", k + 10));
                } else {
                    s.push_str(&format!("%{}", k + 10));
                }
            }
        }
    }
    flat(&s)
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
        Ok(Reference { smiles: smiles.into(), inchi, bare: None, cold: cold(smiles), flat: flat(smiles).ok_or_else(|| NameError::InvalidSmiles(smiles.into()))? })
    }

    /// 立体中心でない橋頭 (`idle`) の印を外した形でも照合できるようにする。
    fn ignoring(mut self, smiles: &str, parts: &[Mol]) -> Reference {
        let mut idle: Vec<usize> = parts.iter().flat_map(|m| m.idle.iter().copied()).collect();
        // 反転しても同じ分子になる印には意味がない
        let same = |a: usize| molrs::inchi::inchi_of(&edit_marks(smiles, &[a], true)).is_ok_and(|i| i == self.inchi);
        idle.extend(parts.iter().flat_map(|m| m.loose.iter().copied()).filter(|&a| same(a)));
        if !idle.is_empty() {
            self.bare = molrs::inchi::inchi_of(&without_marks(smiles, &idle)).ok();
        }
        self
    }

    /// 反転しても同じ分子になる `@` (`C(Cl)(A)(A)B` の中心) をすべて外した SMILES。そういう印がなければ None。
    fn meaningful(&self) -> Option<String> {
        let mut s = self.smiles.clone();
        for a in marked(&self.smiles) {
            if molrs::inchi::inchi_of(&edit_marks(&s, &[a], true)).is_ok_and(|i| i == self.inchi) {
                s = without_marks(&s, &[a]);
            }
        }
        (s != self.smiles).then_some(s)
    }

    fn check_parsed(&self, name: &str) -> Result<name2struct::ParseResult, Mismatch> {
        let bad = |e: String| Mismatch::Unreadable(e);
        let r = name2struct::parse(name).map_err(|e| bad(e.to_string()))?;
        let s = r.to_smiles().map_err(|e| bad(e.to_string()))?;
        let i = molrs::inchi::inchi_of(&s).map_err(|e| bad(e.to_string()))?;
        // 動く水素を挟んだ標識 (`C(=[18O])O` と `C(=O)[18OH]`) は同じ物質で、名前でも区別しない
        let same = || {
            let f = flat(&s);
            f.as_deref() == Some(&self.flat) || self.cold.is_some() && cold(&s) == self.cold || f.is_some_and(|f| settle(f) == settle(self.flat.clone()))
                || self.smiles.contains('+') && self.smiles.contains(['N', 'n']) && kekule_free(&s, true).is_some_and(|k| Some(k) == kekule_free(&self.smiles, true))
                || (self.smiles.contains(['1', '%']) || self.smiles.contains("[Mg]")) && kekule_free(&s, false).is_some_and(|k| Some(k) == kekule_free(&self.smiles, false))
        };
        // 共有結合の Mg の InChI は、C-Mg を切ったイオンの InChI と電荷の層だけが違う
        let mg = self.smiles.contains("[Mg]");
        let layers = |i: &str| if mg { i.split('/').filter(|l| !l.starts_with(['q', 'p'])).collect::<Vec<_>>().join("/") } else { i.to_string() };
        if no_stereo(&layers(&i)) != no_stereo(&layers(&self.inchi)) {
            // `1,3,5,2lambda5-triazaphosphinine` の環では、InChI の動く水素の層が二重結合の置き方で変わる
            let h = |i: &str| i.split('/').filter(|l| !l.starts_with('h')).collect::<Vec<_>>().join("/");
            let shifted = !mg && h(&i) == h(&self.inchi) && kekule_free(&s, false).is_some_and(|k| Some(k) == kekule_free(&self.smiles, false));
            // InChI のプロトンの出し入れは原子の並び順に左右されることがある (電荷のある色素と酸の複合体)
            let exact = || canonical(&s).is_some_and(|c| Some(c) == canonical(&self.smiles));
            return if shifted || exact() { Ok(r) } else { Err(Mismatch::Constitution) };
        }
        if !same() {
            return Err(Mismatch::Constitution);
        }
        if layers(&i) != layers(&self.inchi) && self.bare.as_ref() != Some(&i) {
            return Err(Mismatch::Stereo);
        }
        Ok(r)
    }
}

/// 名前 `name` を name2struct で読むと `smiles` と同じ構造になるか。
pub fn verify(name: &str, smiles: &str) -> Result<(), NameError> {
    verify_parsed(name, smiles).map(|_| ())
}

fn verify_parsed(name: &str, smiles: &str) -> Result<name2struct::ParseResult, NameError> {
    let smiles = &normalized(smiles.trim());
    let g = build_molecule_graph(smiles).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let parts = Mol::from_graph(&g).unwrap_or_default();
    let reference = Reference::new(smiles, &g)?.ignoring(smiles, &parts);
    reference.check_parsed(name).or_else(|reason| match reference.meaningful().filter(|_| reason == Mismatch::Stereo) {
        Some(s) => verify_parsed(name, &s),
        None => Err(NameError::NotVerified { name: name.into(), reason }),
    })
}

/// 既存の IUPAC 名 `name` と SMILES `smiles` の対応を検証し、原子・結合アノテーションを返す。
pub fn annotate_name(name: &str, smiles: &str) -> Result<AnnotatedName, NameError> {
    let g_orig = build_molecule_graph(smiles.trim()).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let parsed = verify_parsed(name, smiles)?;
    annotate::annotate_parsed(name, &parsed, &g_orig).or_else(|e| {
        // 共有結合で書いた水素化物などは、書き方をそろえた形なら合う
        let g = build_molecule_graph(&normalized(smiles.trim())).ok().filter(|g| g.atoms.len() == g_orig.atoms.len()).ok_or(e.clone())?;
        annotate::annotate_parsed(name, &parsed, &g).map(|a| annotate::fold_added_hydrides(a, &g_orig)).map_err(|_| e)
    })
}

/// 原子の対応番号を除いた SMILES: `[CH3:1][O-:2]` → `[CH3][O-]`。
fn without_maps(smiles: &str) -> String {
    let (mut out, mut bracket, mut skip) = (String::with_capacity(smiles.len()), false, false);
    for c in smiles.chars() {
        match c {
            '[' => bracket = true,
            ']' => (bracket, skip) = (false, false),
            ':' if bracket => skip = true,
            _ => {}
        }
        if !skip {
            out.push(c);
        }
    }
    out
}

/// 原子の、SMILES の中の範囲 (原子の番号順)。
fn atom_spans(smiles: &str) -> Vec<std::ops::Range<usize>> {
    let b = smiles.as_bytes();
    let (mut out, mut i) = (Vec::new(), 0);
    while i < b.len() {
        match b[i] {
            b'[' => {
                let end = b[i..].iter().position(|&c| c == b']').map_or(b.len(), |k| i + k + 1);
                out.push(i..end);
                i = end;
                continue;
            }
            b'%' if b.get(i + 1) == Some(&b'(') => {
                i += b[i..].iter().position(|&c| c == b')').map_or(b.len() - i, |k| k + 1);
                continue;
            }
            _ => {}
        }
        let two = matches!((b[i], b.get(i + 1)), (b'C', Some(b'l')) | (b'B', Some(b'r')));
        let end = i + 1 + usize::from(two);
        if b[i].is_ascii_alphabetic() || b[i] == b'*' {
            out.push(i..end);
        }
        i = end;
    }
    out
}

/// 電荷を分けて書いた S・Se・P・As の酸化物を `=O` に直す: `C[S+](C)[O-]` → `C[S](C)=O` (ChEMBL のスルホキシド)。
/// 電荷が `[O-]` の数だけある中心だけ (スルホニウムイリドなどは残す)。
fn neutral_oxides(smiles: &str) -> Option<String> {
    if !smiles.contains("[O-]") || !["[S", "[P", "[As"].iter().any(|w| smiles.contains(w)) || !smiles.contains('+') {
        return None;
    }
    let p = build_molecule_graph(smiles).ok()?.parsed;
    let spans = atom_spans(smiles);
    if spans.len() != p.atoms.len() {
        return None;
    }
    let nbrs = |a: usize| p.bonds.iter().filter(move |b| b.a == a || b.b == a).map(move |b| if b.a == a { b.b } else { b.a });
    let mut edits: Vec<(std::ops::Range<usize>, String)> = Vec::new();
    for c in 0..p.atoms.len() {
        let text = &smiles[spans[c].clone()];
        let Some(el) = ["Se", "As", "S", "P"].iter().find(|e| text.starts_with(&format!("[{e}"))) else { continue };
        let os: Vec<usize> = nbrs(c).filter(|&o| &smiles[spans[o].clone()] == "[O-]" && nbrs(o).count() == 1).collect();
        let sign = if p.atoms[c].charge == 1 { "+".to_string() } else { format!("+{}", p.atoms[c].charge) };
        let whole = matches!(*el, "S" | "Se") || nbrs(c).count() + p.atoms[c].explicit_h.unwrap_or(0) as usize == 4;
        if p.atoms[c].charge < 1 || os.is_empty() || p.atoms[c].charge as usize > os.len() || !whole || !text.ends_with(&format!("{sign}]")) {
            continue;
        }
        let mut new = text.replace(&format!("{sign}]"), "]");
        // 環を 1 つ閉じる 3 配位の中心は、多重結合がないと `@` を逆に読む (molrs・RDKit)
        let closures = p.bonds.iter().filter(|b| (b.a == c || b.b == c) && b.ring_closure.is_some()).count();
        let multiple = p.bonds.iter().any(|b| (b.a == c || b.b == c) && matches!(b.kind, molrs::smiles::BondKind::Double | molrs::smiles::BondKind::Triple));
        if nbrs(c).count() == 3 && p.atoms[c].explicit_h.unwrap_or(0) == 0 && closures == 1 && !multiple && new.contains('@') {
            new = if new.contains("@@") { new.replace("@@", "@") } else { new.replace('@', "@@") };
        }
        edits.push((spans[c].clone(), new));
        for &o in os.iter().take(p.atoms[c].charge as usize) {
            // (`-` で書いた単結合 `[S+]-[O-]` は二重結合に替える)
            let r = spans[o].clone();
            let dash = |i: Option<usize>| i.is_some_and(|i| smiles.as_bytes().get(i) == Some(&b'-'));
            edits.push(if o < c { (r.start..r.end + usize::from(dash(Some(r.end))), "O=".into()) } else { (r.start - usize::from(dash(r.start.checked_sub(1)))..r.end, "=O".into()) });
        }
    }
    if edits.is_empty() {
        return None;
    }
    edits.sort_by_key(|e| std::cmp::Reverse(e.0.start));
    let mut s = smiles.to_string();
    for (r, t) in edits {
        s.replace_range(r, &t);
    }
    build_molecule_graph(&s).is_ok().then_some(s)
}

/// 5 価で書いた N (`CN(=O)=O`・`CN=N#N`・`C=N#N`・`c1ccn(=O)cc1`) を電荷で書き直し、電荷の位置が違うアジド・
/// ジアゾ化合物 (`C[N-][N+]#N`・`[CH2-][N+]#N`) を `=[N+]=[N-]` にそろえる。前者は RDKit も同じ形に直す。
fn charged_nitrogen(smiles: &str) -> Option<String> {
    use molrs::smiles::BondKind;
    let p = molrs::smiles::parse_smiles(smiles).ok()?;
    let spans = atom_spans(smiles);
    if spans.len() != p.atoms.len() {
        return None;
    }
    let text = |a: usize| &smiles[spans[a].clone()];
    let of = |a: usize| p.bonds.iter().filter(move |b| b.a == a || b.b == a).map(move |b| (if b.a == a { b.b } else { b.a }, b.kind));
    let degree = |a: usize| of(a).count();
    let order = |k: BondKind| match k {
        BondKind::Double => 2,
        BondKind::Triple => 3,
        _ => 1,
    };
    let b = smiles.as_bytes();
    // `c` に `sym` で結んだ末端の原子を、`to` の結合と `new` に替える
    let end = |c: usize, x: usize, sym: u8, to: &str, new: &str| {
        let r = spans[x].clone();
        if x > c {
            (r.start > 0 && b[r.start - 1] == sym).then(|| (r.start - 1..r.end, format!("{to}{new}")))
        } else {
            (b.get(r.end) == Some(&sym)).then(|| (r.start..r.end + 1, format!("{new}{to}")))
        }
    };
    let mut edits: Vec<(std::ops::Range<usize>, String)> = Vec::new();
    for c in 0..p.atoms.len() {
        let plain = matches!(text(c), "N" | "n" | "[N]" | "[n]" | "[N@]" | "[N@@]");
        if !plain && text(c) != "[N+]" {
            continue;
        }
        let nitrogen = of(c).find(|&(x, k)| k == BondKind::Triple && matches!(text(x), "N" | "[N]") && degree(x) == 1).map(|(x, _)| x);
        if plain {
            let sum: usize = of(c).map(|(_, k)| order(k)).sum();
            let aromatic = text(c).contains('n') && degree(c) == 3;
            if sum != 5 && !(aromatic && sum == 4) {
                continue;
            }
            let oxygen = of(c).find(|&(x, k)| k == BondKind::Double && matches!(text(x), "O" | "[O]") && degree(x) == 1).map(|(x, _)| x);
            let edit = match (oxygen, nitrogen) {
                (Some(o), _) => end(c, o, b'=', "", "[O-]")?,
                (_, Some(n)) => end(c, n, b'#', "=", "[N-]")?,
                _ => continue,
            };
            edits.push(edit);
            edits.push((spans[c].clone(), format!("[{}+]", text(c).trim_matches(['[', ']']))));
        } else if let (Some(n), 2) = (nitrogen, degree(c)) {
            let Some((y, BondKind::Elided)) = of(c).find(|&(x, _)| x != n) else { continue };
            let neutral = match text(y) {
                "[N-]" if degree(y) == 2 => "N",
                "[CH2-]" | "[CH-]" | "[C-]" if of(y).all(|(_, k)| order(k) == 1) => "C",
                _ => continue,
            };
            // 環を閉じる結合には `=` を書き足せない
            if p.bonds.iter().any(|b| b.ring_closure.is_some() && (b.a, b.b) == (c.min(y), c.max(y)) || b.ring_closure.is_some() && (b.b, b.a) == (c.min(y), c.max(y))) {
                continue;
            }
            edits.push(end(c, n, b'#', "=", "[N-]")?);
            let (first, last) = if y < c { (neutral, "=[N+]".to_string()) } else { ("[N+]", format!("={neutral}")) };
            edits.push((spans[c.min(y)].clone(), first.into()));
            edits.push((spans[c.max(y)].clone(), last));
        }
    }
    if edits.is_empty() {
        return None;
    }
    edits.sort_by_key(|e| std::cmp::Reverse(e.0.start));
    let mut s = smiles.to_string();
    for (r, t) in edits {
        s.replace_range(r, &t);
    }
    build_molecule_graph(&s).is_ok().then_some(s)
}

/// 負電荷を中心に書いたオキソ酸イオンを、O に電荷のある形に直す: `C[S-](=O)=O` → `CS(=O)[O-]` (PubChem のスルフィン酸塩)。
/// スルフィンアミドのアニオン `RC(=O)N=[S-](=O)R'` は N に置く (`RC(=O)[N-]S(=O)R'`)。
fn oxoanions(smiles: &str) -> Option<String> {
    use molrs::smiles::BondKind;
    const CENTERS: [&str; 11] = ["[S-]", "[SH-]", "[Se-]", "[SeH-]", "[P-]", "[PH-]", "[PH2-]", "[As-]", "[Cl-]", "[Br-]", "[I-]"];
    if !smiles.contains("=O") && !smiles.contains("O=") || !CENTERS.iter().any(|c| smiles.contains(c)) {
        return None;
    }
    let p = molrs::smiles::parse_smiles(smiles).ok()?;
    let spans = atom_spans(smiles);
    if spans.len() != p.atoms.len() {
        return None;
    }
    let text = |a: usize| &smiles[spans[a].clone()];
    let of = |a: usize| p.bonds.iter().filter(move |b| b.a == a || b.b == a).map(move |b| (if b.a == a { b.b } else { b.a }, b.kind));
    let mut edits: Vec<(std::ops::Range<usize>, String)> = Vec::new();
    for c in (0..p.atoms.len()).filter(|&c| CENTERS.contains(&text(c))) {
        let sum: usize = usize::from(p.atoms[c].explicit_h.unwrap_or(0))
            + of(c).map(|(_, k)| match k {
                BondKind::Double => 2,
                BondKind::Triple => 3,
                _ => 1,
            }).sum::<usize>();
        // 二重結合を 1 本減らして普通の原子価になること
        let usual = match p.atoms[c].symbol.as_str() {
            "S" | "Se" => matches!(sum, 3 | 5 | 7),
            "P" | "As" => matches!(sum, 4 | 6),
            _ => matches!(sum, 2 | 4 | 6 | 8),
        };
        let oxygen = of(c).find(|&(x, k)| k == BondKind::Double && text(x) == "O" && of(x).count() == 1).map(|(x, _)| x);
        let (true, Some(o)) = (usual, oxygen) else { continue };
        let oxides = of(c).filter(|&(x, k)| k == BondKind::Double && text(x) == "O").count();
        let nitrogen = of(c).find(|&(x, k)| k == BondKind::Double && text(x) == "N" && of(x).count() <= 2).map(|(x, _)| x);
        if let (Some(n), 1, "[S-]") = (nitrogen, oxides, text(c)) {
            let later = spans[n.max(c)].clone();
            if later.start > 0 && smiles.as_bytes()[later.start - 1] == b'=' {
                let (center, anion) = ("[S]".to_string(), if of(n).count() == 1 { "[NH-]" } else { "[N-]" }.to_string());
                let (first, last) = if n < c { (anion, center) } else { (center, anion) };
                edits.push((spans[n.min(c)].clone(), first));
                edits.push((later.start - 1..later.end, last));
                continue;
            }
        }
        let r = spans[o].clone();
        let (range, sign) = if o > c { (r.start.checked_sub(1)?..r.end, r.start - 1) } else { (r.start..r.end + 1, r.end) };
        if smiles.as_bytes().get(sign) != Some(&b'=') {
            continue;
        }
        edits.push((range, "[O-]".into()));
        edits.push((spans[c].clone(), text(c).replace("-]", "]")));
    }
    if edits.is_empty() {
        return None;
    }
    edits.sort_by_key(|e| std::cmp::Reverse(e.0.start));
    let mut s = smiles.to_string();
    for (r, t) in edits {
        s.replace_range(r, &t);
    }
    build_molecule_graph(&s).is_ok().then_some(s)
}

/// 共有結合で書いたアルカリ金属・アルカリ土類金属の塩をイオンに分ける: `CC(=O)O[Na]` → `CC(=O)[O-].[Na+]`。
/// 相手が O・S・Se・N・ハロゲン・シアン化物の C のときだけ (`CCCC[Li]` や `C[Mg]Br` は有機金属のまま)。
fn ionic_salts(smiles: &str) -> Option<String> {
    use molrs::smiles::BondKind;
    // (金属, 結合の数)。Ag からの 6 つは O・S・N との結合だけ (PubChem はハロゲン化物を共有結合で書き、
    // これらと O・S・N の結合は書かない。Fe・Co・Ni などは両方の書き方がある)
    const METALS: [(&str, &[usize]); 15] = [
        ("[Li]", &[1]), ("[Na]", &[1]), ("[K]", &[1]), ("[Rb]", &[1]), ("[Cs]", &[1]),
        ("[Mg]", &[2]), ("[Ca]", &[2]), ("[Sr]", &[2]), ("[Ba]", &[2]),
        ("[Ag]", &[1]), ("[Cu]", &[1, 2]), ("[Zn]", &[2]), ("[Cd]", &[2]), ("[Pd]", &[2]), ("[Pt]", &[2, 4]),
    ];
    if !METALS.iter().any(|(m, _)| smiles.contains(m)) {
        return None;
    }
    let p = molrs::smiles::parse_smiles(smiles).ok()?;
    let spans = atom_spans(smiles);
    if spans.len() != p.atoms.len() {
        return None;
    }
    let text = |a: usize| &smiles[spans[a].clone()];
    let of = |a: usize| p.bonds.iter().filter(move |b| b.a == a || b.b == a).map(move |b| (if b.a == a { b.b } else { b.a }, b));
    let sum = |a: usize| -> usize {
        of(a).map(|(_, b)| match b.kind {
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => 1,
        }).sum()
    };
    // 負電荷を受ける原子の (価数, 元素)
    let donor = |a: usize| -> Option<(usize, &str)> {
        let t = text(a);
        let valence = match t {
            "O" | "S" | "[Se]" | "[Te]" => 2,
            "N" | "n" => 3,
            "F" | "Cl" | "Br" | "I" => 1,
            // シアン化物
            "C" if of(a).any(|(x, b)| b.kind == BondKind::Triple && matches!(text(x), "N" | "[N]")) => 4,
            _ => return None,
        };
        (sum(a) <= valence && (!matches!(t, "n" | "C") || sum(a) == valence)).then(|| (valence, t.trim_matches(['[', ']'])))
    };
    let mut charge = vec![0usize; p.atoms.len()];
    let mut edits: Vec<(std::ops::Range<usize>, String)> = Vec::new();
    let mut dots = Vec::new();
    for m in 0..p.atoms.len() {
        let Some(at) = METALS.iter().position(|(t, _)| *t == text(m)) else { continue };
        let (name, bonds) = METALS[at];
        let k = of(m).count();
        let donor = |x: usize| donor(x).filter(|(_, el)| at < 9 || matches!(*el, "O" | "S" | "N" | "n"));
        let single = |b: &molrs::smiles::BondSpec| matches!(b.kind, BondKind::Elided | BondKind::Single) && b.ring_closure.is_none();
        if !bonds.contains(&k) || !of(m).all(|(x, b)| single(b) && donor(x).is_some()) {
            // 環を閉じる塩 (`O1[Ca]OC1=O`) は分けない。ほかの金属だけを分けることもしない
            if bonds.contains(&k) && of(m).all(|(x, _)| donor(x).is_some()) {
                return None;
            }
            continue;
        }
        charge[m] = k;
        edits.push((spans[m].clone(), format!("{}{}]", name.trim_end_matches(']'), if k == 1 { "+".to_string() } else { format!("+{k}") })));
        for (x, _) in of(m) {
            charge[x] += 1;
            dots.push(x.max(m));
        }
    }
    if edits.is_empty() {
        return None;
    }
    for x in (0..p.atoms.len()).filter(|&x| charge[x] > 0) {
        let Some((valence, el)) = donor(x) else { continue };
        let h = match valence - sum(x) {
            0 => String::new(),
            1 => "H".to_string(),
            n => format!("H{n}"),
        };
        let q = if charge[x] == 1 { "-".to_string() } else { format!("-{}", charge[x]) };
        edits.push((spans[x].clone(), format!("[{el}{h}{q}]")));
    }
    for (r, t) in &mut edits {
        if dots.iter().any(|&d| spans[d] == *r) {
            // 書いてある `-` は `.` に替える
            r.start -= usize::from(r.start > 0 && smiles.as_bytes()[r.start - 1] == b'-');
            t.insert(0, '.');
        }
    }
    edits.sort_by_key(|e| std::cmp::Reverse(e.0.start));
    let mut s = smiles.to_string();
    for (r, t) in edits {
        s.replace_range(r, &t);
    }
    build_molecule_graph(&s).is_ok().then_some(s)
}

/// 共有結合で書いた金属水素化物の成分をイオンに分ける: `[NaH]`・`[Na][H]` → `[Na+].[H-]`。
/// 書かれていなかった H は末尾に足し、ほかの原子の番号を変えない。
fn metal_hydrides(smiles: &str) -> Option<String> {
    const METALS: [(&str, usize); 9] =
        [("Li", 1), ("Na", 1), ("K", 1), ("Rb", 1), ("Cs", 1), ("Mg", 2), ("Ca", 2), ("Sr", 2), ("Ba", 2)];
    if !smiles.contains('H') {
        return None;
    }
    let mut added = 0;
    let mut changed = false;
    let mut parts: Vec<String> = Vec::new();
    for c in smiles.split('.') {
        let new = METALS.iter().find_map(|&(m, n)| {
            let (h, q) = if n == 1 { ("H", "+") } else { ("H2", "+2") };
            if c == format!("[{m}{h}]") {
                added += n;
                Some(format!("[{m}{q}]"))
            } else if n == 1 && c == format!("[{m}][H]") {
                Some(format!("[{m}+].[H-]"))
            } else if n == 1 && c == format!("[H][{m}]") {
                Some(format!("[H-].[{m}+]"))
            } else if n == 2 && c == format!("[H][{m}][H]") {
                Some(format!("[H-].[{m}+2].[H-]"))
            } else {
                None
            }
        });
        changed |= new.is_some();
        parts.push(new.unwrap_or_else(|| c.to_string()));
    }
    parts.extend(std::iter::repeat_n("[H-]".to_string(), added));
    let s = parts.join(".");
    (changed && build_molecule_graph(&s).is_ok()).then_some(s)
}

/// 入力の書き方の違い (原子の対応番号・電荷の分け方・塩の結合) をそろえる。原子の順は変えない。
fn normalized(smiles: &str) -> String {
    let s = halogen_oxides(smiles);
    // 5 価の N が残っていると、後の 2 つは構造として読めず何もしない
    let s = charged_nitrogen(&s).unwrap_or(s);
    let s = metal_hydrides(&s).unwrap_or(s);
    let s = ionic_salts(&s).unwrap_or(s);
    oxoanions(&s).unwrap_or(s)
}

/// 電荷を分けて書いたハロゲンのオキソ酸 (とその陰イオン) の成分を `=O` の書き方にする。原子の順は変えない。
fn halogen_oxo(c: &str, x: &str) -> Option<String> {
    let (k, centre) = [(1, format!("[{x}+]")), (2, format!("[{x}+2]")), (3, format!("[{x}+3]"))].into_iter().find(|t| c.matches(&t.1).count() == 1)?;
    let rest = c.replacen(&centre, "", 1).replace("[O-]", "").replace("[OH]", "");
    let (minus, oh) = (c.matches("[O-]").count(), rest.matches('O').count() + c.matches("[OH]").count());
    if !rest.bytes().all(|b| matches!(b, b'(' | b')' | b'O')) || oh > 1 || minus + oh != k + 1 || minus < k {
        return None;
    }
    // 後ろの k 個を `=O` に
    let mut out = c.replacen(&centre, x, 1);
    for _ in 0..k {
        let i = out.rfind("[O-]")?;
        out.replace_range(i..i + 4, if i == 0 { "O=" } else { "=O" });
    }
    Some(out)
}

/// PubChem の `[O-][Cl+3]([O-])([O-])[O-]` は過塩素酸イオン `[O-]Cl(=O)(=O)=O` の別の書き方。
fn halogen_oxides(smiles: &str) -> String {
    let mut s = without_maps(smiles);
    if s.contains("[H][H]") {
        s = s.split('.').map(|c| if c == "[H][H]" { "[HH]" } else { c }).collect::<Vec<_>>().join(".");
    }
    for x in ["Cl", "Br", "I"].into_iter().filter(|x| smiles.contains(&format!("[{x}+"))) {
        // 中心と O だけの成分は、どこから書いても同じ (`[O-][Cl+3]([O-])(O)[O-]`, `[Cl+3]([O-])([O-])([O-])[O-]`)
        let parts: Vec<String> = s.split('.').map(|c| halogen_oxo(c, x).unwrap_or_else(|| c.to_string())).collect();
        s = parts.join(".");
        // RDKit の正準 SMILES は酸も電荷を分けて書く (`[O-][I+2]([O-])O`)
        s = s.replace(&format!("[O-][{x}+3]([O-])([O-])O"), &format!("O={x}(=O)(=O)O"));
        s = s.replace(&format!("[O-][{x}+2]([O-])"), &format!("O={x}(=O)")).replace(&format!("[{x}+2]([O-])[O-]"), &format!("{x}(=O)=O"));
        s = s.replace(&format!("[{x}+3]([O-])([O-])[O-]"), &format!("{x}(=O)(=O)=O"));
    }
    neutral_oxides(&s).unwrap_or(s)
}

/// SMILES から IUPAC 名を作る。返す名前は name2struct で元の構造に戻ることを確かめてある。
pub fn smiles_to_iupac(smiles: &str) -> Result<String, NameError> {
    smiles_to_iupac_parsed(smiles).map(|(name, _)| name)
}

/// SMILES から IUPAC 名と、名前の部分文字列 ↔ 入力原子・結合のアノテーションを返す。
///
/// 原子インデックスは入力 SMILES の保持原子 (`molrs::graph::MoleculeGraph` の `0..atom_count`) に一致する。
pub fn smiles_to_iupac_annotated(smiles: &str) -> Result<AnnotatedName, NameError> {
    let g_orig = build_molecule_graph(smiles.trim())
        .or_else(|e| build_molecule_graph(&normalized(smiles.trim())).map_err(|_| e))
        .map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let (name, parsed) = smiles_to_iupac_parsed(smiles)?;
    // 名前を作るのに使った、書き方をそろえた形で合わせる (原子の番号は変わらない)
    let same = build_molecule_graph(&normalized(smiles.trim())).ok().filter(|g| g.atoms.len() == g_orig.atoms.len());
    if let Some(a) = same.and_then(|g| annotate::annotate_parsed(&name, &parsed, &g).ok()) {
        return Ok(annotate::fold_added_hydrides(a, &g_orig));
    }
    annotate::annotate_parsed(&name, &parsed, &g_orig)
}

fn smiles_to_iupac_parsed(smiles: &str) -> Result<(String, name2struct::ParseResult), NameError> {
    let smiles = &normalized(smiles.trim());
    let g = build_molecule_graph(smiles).map_err(|e| NameError::InvalidSmiles(e.to_string()))?;
    let parts = Mol::from_graph(&g)?;
    let reference = Reference::new(smiles, &g)?.ignoring(smiles, &parts);
    let mut first: Option<NameError> = None;
    let mut cleaned = false;
    let mut only_stereo = true;
    let mut tried: Vec<String> = Vec::new();
    let mut queue: std::collections::VecDeque<Options> = variants().into();
    let mut n = 0;
    while let Some(opt) = queue.pop_front() {
        n += 1;
        // 規則どおりの名前が読み戻せないとき: 混合物は成分ごとに、1 つの成分なら環系ごとに書き方を変える
        if n == 5 {
            if let [m] = &parts[..] {
                queue.push_front(opt);
                // アダマンタンの `@` がありえない組み合わせなら、ほかの環の名前を変えても同じ
                if only_stereo && tried.iter().any(|n| n.contains("adamantan")) {
                    continue;
                }
                ring_variants(m).into_iter().rev().for_each(|o| queue.push_front(o));
                continue;
            }
            if let Some((names, parts)) = pieces(smiles, &parts).and_then(|(s, p)| Some((each(&s)?, p))) {
                for joined in [Join::Salt, Join::Words, Join::Semicolon, Join::Neutral] {
                    if let Some(name) = join_names(&parts, names.clone(), joined).ok().filter(|n| !tried.contains(n)) {
                        if let Ok(parsed) = reference.check_parsed(&name) {
                            return Ok((name, parsed));
                        }
                        tried.push(name);
                    }
                }
            }
        }
        for joined in [Join::Salt, Join::Words, Join::Semicolon, Join::Neutral] {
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
            match reference.check_parsed(&name) {
                Ok(parsed) => return Ok((name, parsed)),
                Err(reason) => {
                    only_stereo &= reason == Mismatch::Stereo;
                    // 意味のない `@` は隣の中心の R/S にも響く
                    if reason == Mismatch::Stereo && !std::mem::replace(&mut cleaned, true) {
                        if let Some(res) = reference.meaningful().and_then(|s| smiles_to_iupac_parsed(&s).ok()) {
                            return Ok(res);
                        }
                    }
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
    assemble(&Mol::from_graph(&g)?, Options::default(), Join::Salt)
}

/// 成分ごとの SMILES (`.` で分けたもの) とその構造。`.` をまたぐ環の閉じ方があれば None。
fn pieces(smiles: &str, parts: &[Mol]) -> Option<(Vec<String>, Vec<Mol>)> {
    let mut v = (Vec::new(), Vec::new());
    for s in smiles.split('.') {
        let mut p = Mol::from_graph(&build_molecule_graph(s).ok()?).ok()?;
        if p.len() != 1 {
            return None;
        }
        v.0.push(s.to_string());
        v.1.push(p.remove(0));
    }
    // `parts` の並びは SMILES の順とは限らない
    let sizes = |p: &[Mol]| {
        let mut n: Vec<usize> = p.iter().map(|m| m.atoms.len()).collect();
        n.sort();
        n
    };
    (sizes(&v.1) == sizes(parts)).then_some(v)
}

/// 環系を 1 種類だけ第 2 候補以下の名前にする書き方 (読み戻せない環のせいで、ほかの環まで
/// `1-azacyclohexa-1,3,5-triene` にしない)。
fn ring_variants(m: &Mol) -> Vec<Options> {
    let mut groups: Vec<(String, u64, usize)> = Vec::new();
    for (i, s) in m.systems.iter().enumerate().take(64) {
        let Ok(v) = rings::system_names(m, s) else { continue };
        if v.len() < 2 {
            continue;
        }
        let first = v[0].comps.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join("/");
        match groups.iter_mut().find(|g| g.0 == first) {
            Some(g) => g.1 |= 1 << i,
            None => groups.push((first, 1 << i, v.len())),
        }
    }
    // 大きい環系ほど読み戻せないことが多い
    groups.sort_by_key(|g| std::cmp::Reverse(m.systems[g.1.trailing_zeros() as usize].len()));
    let mut out = Vec::new();
    for (_, bits, n) in groups.iter().take(8) {
        for alt in 1..*n {
            for plain_h in [false, true] {
                out.push(Options { only: (*bits, alt), plain_h, full: true, ..Options::default() });
            }
        }
    }
    out
}

/// 試す書き方の順。
fn variants() -> Vec<Options> {
    let mut v = Vec::new();
    v.push(Options::default());
    v.push(Options { single: true, ..Options::default() });
    for skip in 0..3 {
        for ring_alt in 0..2 {
            for plain_h in [false, true] {
                v.push(Options { ring_alt: ring_alt * usize::MAX, plain_h, skip, only: (0, 0), full: true, single: true });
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
    if m.atoms.len() > 1000 {
        return Err(NameError::Unsupported("too many atoms".into()));
    }
    if opt.full {
        return Namer::new(m, opt).component();
    }
    // `(2H3)ammonia`, `(2H4)silane`, `(2H4)azanium`
    let heavy = |a: usize| m.el(a) == "H" && m.adj[a].len() == 1 && m.atoms[a].iso.is_some_and(|i| i <= 3);
    if let Some(c) = (0..m.atoms.len()).find(|&a| !heavy(a)).filter(|&c| m.atoms.len() > 1 && !matches!(m.el(c), "C" | "H") && m.adj[c].len() + 1 == m.atoms.len() && m.adj[c].iter().all(|x| x.1 == 1 && heavy(x.0))) {
        let (a, k) = (&m.atoms[c], m.adj[c].len());
        let light = Mol { atoms: vec![mol::Atom { h: a.h + k as u8, iso: None, ..a.clone() }], adj: vec![vec![]], sys_of: vec![None], ..Mol::default() };
        // (`(2H)hydrogen chloride` は読めない)
        let known = inorganic::name(&light).filter(|n| !n.contains(' '));
        if let Some(n) = known.or_else(|| name2struct::mononuclear::name(&a.el, None, i32::from(a.q), i32::from(light.atoms[0].h))).filter(|_| a.rad == 0) {
            let mut t = text::nuclides(&m.nuclides(0..m.atoms.len()), 1);
            if k == 1 && a.h > 0 {
                t = t.replacen('H', "H1", 1);
            }
            let n = match n.as_str() {
                "azane" => "ammonia",
                "oxidane" | "hydrate" => "water",
                "oxidanide" => "hydroxide",
                n => n,
            };
            return Ok(format!("{t}{n}"));
        }
    }
    let folded = m.fold();
    let m = folded.as_ref().unwrap_or(m);
    let opened = m.dehydro();
    let m = opened.as_ref().unwrap_or(m);
    let mut w = assembly::join(m).unwrap_or_else(|| m.clone());
    w.oxides = rings::ring_oxides(&w);
    w.ylium = !opt.single;
    if w.ylium {
        for a in 0..w.atoms.len() {
            if w.atoms[a].q == 1 && w.atoms[a].rad == 2 && matches!(w.el(a), "N" | "O") && !w.adj[a].is_empty() {
                w.atoms[a].rad = 0;
                if !w.hydride_lost(a) {
                    w.atoms[a].rad = 2;
                }
            }
        }
    }
    let n = Namer::new(&w, opt).component()?;
    if let Some(n) = lone_sulfoxide(&n) {
        return Ok(n);
    }
    // 置換されていないときだけの保存名 (P-22.1.3, P-63.2.4.1, P-63.8.1)
    Ok(match n.as_str() {
        "tetradeuteriourea" => "(2H4)urea".into(),
        "methylbenzene" => "toluene".into(),
        "1,2-dimethylbenzene" => "1,2-xylene".into(),
        "1,3-dimethylbenzene" => "1,3-xylene".into(),
        "1,4-dimethylbenzene" => "1,4-xylene".into(),
        "methoxybenzene" => "anisole".into(),
        "1-chlorocoronene" | "1-bromocoronene" | "1-fluorocoronene" | "1-iodocoronene" => n[2..].into(),
        "propan-1-olate" => "propoxide".into(),
        "butan-1-olate" => "butoxide".into(),
        "2-methylpropan-2-olate" => "tert-butoxide".into(),
        // `thiacyclododecane`: 番号がほかに要らなければヘテロ原子の 1 も書かない (P-22.2.3.2.1)
        s if s.strip_prefix("1-").is_some_and(|s| s.ends_with("ane") && s.bytes().all(|c| c.is_ascii_lowercase()) && s.split_once("acyclo").is_some_and(|x| x.0.len() < 7)) => n[2..].into(),
        _ => n,
    })
}

/// `(S)-(methanesulfinyl)benzene` (P-93.2): ロカントの要らない母体にスルフィニル基が 1 つだけなら、
/// 記述子を名前の先頭に書く (`[(S)-methanesulfinyl]benzene` ではなく)。
fn lone_sulfoxide(n: &str) -> Option<String> {
    let mark = n.get(1..5).filter(|x| n.starts_with('[') && matches!(*x, "(R)-" | "(S)-"))?;
    let (acyl, parent) = n[5..].split_once(']')?;
    let plain = acyl.ends_with("sulfinyl") && acyl.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'-' | b','));
    (plain && !parent.is_empty() && parent.bytes().all(|c| c.is_ascii_lowercase())).then(|| format!("{mark}({acyl}){parent}"))
}

/// 成分のつなぎ方。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Join {
    /// `sodium acetate`, `ammonium potassium hexanedioate`
    Salt,
    /// `sodium(1+) acetate`
    Words,
    /// `sodium(1+); acetate`
    Semicolon,
    /// 陰イオンと並ぶ中性の金属を `copper(0)` と書く (`copper` だけではイオンとも読める)
    Neutral,
}

/// 成分の名前をつなぐ。塩は陽イオン → 陰イオン、付加物は `hydrochloride` などの語。
fn assemble(parts: &[Mol], opt: Options, join: Join) -> Result<String, NameError> {
    text::TIES.set(!opt.full);
    let joined = if opt.full { None } else { ocene::join(parts) };
    let parts = joined.as_deref().unwrap_or(parts);
    // 上位の候補の飛ばし方は成分ごと: その順位に書ける候補のない成分は次の順位で
    let each = |m| one(m, opt).or_else(|e| (0..5).filter(|&k| k != opt.skip).find_map(|skip| one(m, Options { skip, ..opt }).ok()).ok_or(e));
    join_names(parts, parts.iter().map(each).collect::<Result<_, _>>()?, join)
}

/// 成分を 1 つずつ命名して確かめた名前。
fn each(pieces: &[String]) -> Option<Vec<String>> {
    let mut known: std::collections::HashMap<&str, String> = Default::default();
    for p in pieces {
        if !known.contains_key(p.as_str()) {
            known.insert(p, smiles_to_iupac(p).ok()?);
        }
    }
    Some(pieces.iter().map(|p| known[p.as_str()].clone()).collect())
}

/// 縮合した多核の陰イオンのあるオキソ酸の陰イオン。
const POLY: &[&str] = &[
    "sulfate", "sulfite", "thiosulfate", "phosphate", "phosphite", "carbonate", "borate", "silicate", "arsorate", "arsorite", "stiborate", "stiborite", "selenate", "selenite", "tellurate", "tellurite", "chromate", "molybdate", "tungstate", "manganate",
];

/// 置換基のある酸の陰イオン: `zinc bis(dimethylcarbamodithioate)`, `calcium bis(phenylacetate)` (P-16.3.4)。
fn substituted_anion(n: &str) -> bool {
    ["di", "tri", "tetra"].iter().any(|m| n.starts_with(m))
        || n == "sulfamate"
        // `dipotassium bis(carbamodithioate)`, `beryllium bis(carbonofluoridate)`
        || n.starts_with("carbam") || n.starts_with("carbono")
        || ["yl", "fluoro", "chloro", "bromo", "iodo", "amino", "anilino", "hydroxy", "oxo", "nitro", "cyano", "phenoxy", "sulfido", "phosphoro", "phosphono"].iter().any(|s| n.contains(s))
        || ["methoxy", "ethoxy", "propoxy", "butoxy"].iter().any(|s| n.contains(s))
        // `disodium bis(sulfinoacetate)`, `calcium bis(4-sulfobenzoate)` (`disulfo…` は 1 つの酸に見える)
        || [("sulfo", 'n'), ("sulfino", ' '), ("carboxy", 'l')].iter().any(|&(s, no)| n.match_indices(s).any(|(i, _)| n[i + s.len()..].chars().next().is_some_and(|c| c != no)))
        // `calcium bis(benzamidoacetate)`
        || n.contains("amidoacet")
}

fn join_names(parts: &[Mol], each: Vec<String>, join: Join) -> Result<String, NameError> {
    let mut names: Vec<(i32, bool, String, usize)> = Vec::new();
    for (m, mut n) in parts.iter().zip(each) {
        let q: i32 = m.atoms.iter().map(|a| a.q as i32).sum();
        if join == Join::Neutral && m.atoms.len() == 1 && q == 0 && m.atoms[0].h == 0 && inorganic::metal(&m.atoms[0].el).is_some() {
            n.push_str("(0)");
        }
        let small = inorganic::name(m).is_some();
        match names.iter_mut().find(|x| x.2 == n) {
            Some(x) => x.3 += 1,
            None => names.push((q, small, n, 1)),
        }
    }
    // `hydrate`, `hydrochloride` は付加物の語。それだけのときは普通の名前で (P-21.1.1.2)
    let plain = |n: &str| match n {
        "hydrate" => Some("water"),
        "azane" => Some("ammonia"),
        "sulfane" => Some("hydrogen sulfide"),
        "hydrofluoride" => Some("hydrogen fluoride"),
        "hydrochloride" => Some("hydrogen chloride"),
        "hydrobromide" => Some("hydrogen bromide"),
        "hydroiodide" => Some("hydrogen iodide"),
        _ => None,
    };
    if names.iter().all(|x| plain(&x.2).is_some()) {
        let mut v: Vec<&str> = names.iter().flat_map(|x| std::iter::repeat_n(plain(&x.2).unwrap_or_default(), x.3)).collect();
        // 水は最後 (P-68.1.6)
        v.sort_by_key(|n| (*n == "water", *n));
        return Ok(v.join("; "));
    }
    if names.len() == 1 && names[0].3 == 1 {
        return Ok(names.remove(0).2);
    }
    // 付加物の語になるのは水和物とハロゲン化水素だけ。ほかの小さな分子は `; ` で分ける (`acetic acid; ammonia`)
    for x in &mut names {
        if matches!(x.2.as_str(), "azane" | "sulfane") {
            x.2 = plain(&x.2).unwrap_or_default().into();
        }
    }
    if !matches!(join, Join::Salt | Join::Words) {
        // 陽イオン、大きい成分、付加物の順
        names.sort_by_key(|x| (x.0 <= 0, x.0 == 0 && x.1, x.2.clone()));
        // 付加物の語は個数でまとめる: `calcium(2+); ethanol; dihydrate`
        let word = |x: &(i32, bool, String, usize)| match x.3 {
            k if k > 1 && plain(&x.2).is_some() => vec![format!("{}{}", text::di(k), x.2)],
            k => vec![x.2.clone(); k],
        };
        return Ok(names.iter().flat_map(word).collect::<Vec<_>>().join("; "));
    }
    let salt = names.iter().any(|x| x.0 > 0) && names.iter().any(|x| x.0 < 0);
    names.sort_by_key(|x| (if x.0 > 0 { 0 } else if x.0 < 0 { 1 } else if !x.1 { if salt { 3 } else { 0 } } else { 2 }, x.2.clone()));
    // 塩と中性の有機物の混合物: 塩はまとめ、ほかは `; ` で分ける (`sodium chloride; ethanol`)
    let mut solvents: Vec<String> = Vec::new();
    if join == Join::Salt && salt && names.iter().any(|x| x.0 == 0 && !x.1) && names.iter().map(|x| x.0 * x.3 as i32).sum::<i32>() == 0 {
        for (_, _, n, k) in names.extract_if(.., |x| x.0 == 0) {
            solvents.extend(std::iter::repeat_n(plain(&n).map_or(n, str::to_string), k));
        }
        solvents.sort_by_key(|n| (n == "water", n.clone()));
    }
    // 相手のイオンがなければ塩の語ではない: `sodium(1+); ethanol`
    if !salt && names.iter().any(|x| x.0 != 0) && names.iter().filter(|x| plain(&x.2).is_none()).count() > 1 {
        return Err(NameError::Unsupported("ions of one sign".into()));
    }
    let organics = names.iter().filter(|x| !x.1).count();
    if join == Join::Salt {
        if !salt {
            return Err(NameError::Unsupported("not a salt".into()));
        }
        // 電荷の決まった金属には電荷を書かない
        for x in names.iter_mut().filter(|x| x.0 > 0) {
            const FIXED: [&str; 14] = ["lithium(1+)", "sodium(1+)", "potassium(1+)", "rubidium(1+)", "cesium(1+)", "silver(1+)", "beryllium(2+)", "magnesium(2+)", "calcium(2+)", "strontium(2+)", "barium(2+)", "radium(2+)", "zinc(2+)", "aluminum(3+)"];
            if FIXED.contains(&x.2.as_str()) {
                x.2.truncate(x.2.len() - 4);
            } else if x.2 == "azanium" {
                x.2 = "ammonium".into();
            }
        }
    }
    let many = |x: &(i32, bool, String, usize)| x.3 > 1 && !x.1 && (join != Join::Salt || x.0 == 0);
    if organics > 1 && !salt || names.iter().any(many) || salt && names.iter().any(|x| x.0 == 0 && !x.1) {
        return Err(NameError::Unsupported("mixture".into()));
    }
    let mut out = Vec::new();
    let mut apart: Vec<&str> = Vec::new();
    for (q, small, n, k) in &names {
        if *q == 0 && *small && plain(n).is_none() {
            apart.extend(std::iter::repeat_n(n.as_str(), *k));
            continue;
        }
        // `diazanium` `triazanide` `disulfanide` は鎖の母体の名前でもある
        out.push(match *k {
            1 => n.clone(),
            // `diethanaminium` は `ethane-1,2-diaminium` とも読める: `bis(ethanaminium)`
            k if *q > 0 && !small && n.chars().all(|c| c.is_ascii_lowercase()) => format!("{}({n})", text::bis(k)),
            k if n.ends_with("anium") || n.ends_with("inide") || ["az", "phosph", "ars", "sulf", "sel", "tell", "sil", "bor"].iter().any(|s| n.strip_suffix("anide") == Some(s)) => format!("{}({n})", text::bis(k)),
            // `calcium bis[(18F)fluoride]`
            k if *q < 0 && *small && n.starts_with('(') => format!("{}{}", text::bis(k), text::wrap(n)),
            // `copper bis(tetrafluoroborate)`, `iron tris(hexafluorophosphate)`
            k if *q < 0 && *small && ["di", "tri", "tetra", "penta", "hexa"].iter().any(|m| n.starts_with(m)) => format!("{}({n})", text::bis(k)),
            // `disulfate`, `triphosphate`, `triiodide` は 1 つの多核の陰イオンの名前 (P-16.3.6, IR-5.4.2.3)
            k if k > 2 && n == "iodide" || POLY.iter().any(|w| n == w || n.strip_suffix(w).is_some_and(|h| h.ends_with("hydrogen "))) => format!("{}({n})", text::bis(k)),
            k if !small && (!n.chars().all(|c| c.is_ascii_lowercase()) || *q < 0 && substituted_anion(n)) => format!("{}{}", text::bis(k), text::wrap(n)),
            k => format!("{}{n}", text::di(k)),
        });
    }
    if names.iter().all(|x| x.0 == 0 && x.1) {
        // `molecular nitrogen; water`
        apart.extend(names.iter().filter_map(|x| Some(std::iter::repeat_n(plain(&x.2)?, x.3))).flatten());
        return Ok(apart.join("; "));
    }
    let head = out.join(" ");
    Ok(std::iter::once(head.as_str()).chain(apart).chain(solvents.iter().map(String::as_str)).collect::<Vec<_>>().join("; "))
}
