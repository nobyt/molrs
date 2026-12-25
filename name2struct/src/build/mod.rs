//! 構文木から内部表現 ([`Structure`]) を組み立てる。

mod class;
mod compound;
pub mod frag;
pub mod fusion;
mod locate;
mod parent;
mod prefix;
mod regroup;
mod salt;
mod stereo;
mod subst;
mod suffix;

use std::collections::HashMap;

use crate::ast::*;
use crate::parser::ParsedName;
use crate::dialect::{DialectFeature, DialectSet, FeatureKind};
use crate::lexicon::IonKind;
use crate::structure::{Component, Structure};
use compound::build_part;
use salt::{balance, esterify_cation_salt, esterify_diol, protonate_acid_salt, smiles_has_h};

/// 組み立ての失敗。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BuildError {
    /// 名前として読めなかった。
    Syntax(String),
    /// 読めたが構造として意味をなさない。
    Semantic(String),
    /// ロカントが母体にない・数が合わない。
    Locant(String),
    /// 原子価を超えた。
    Valence(String),
    /// mancude 環に二重結合を割り当てられなかった。
    Kekulize,
    /// 未対応の構文。
    Unsupported(String),
    /// 内部の誤り (語彙表の誤りなど)。
    Internal(String),
}

impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BuildError::Syntax(s) => write!(f, "cannot parse name: {s}"),
            BuildError::Semantic(s) => write!(f, "invalid structure: {s}"),
            BuildError::Locant(s) => write!(f, "bad locant: {s}"),
            BuildError::Valence(s) => write!(f, "valence error: {s}"),
            BuildError::Kekulize => write!(f, "cannot assign double bonds in ring system"),
            BuildError::Unsupported(s) => write!(f, "unsupported: {s}"),
            BuildError::Internal(s) => write!(f, "internal error: {s}"),
        }
    }
}

impl std::error::Error for BuildError {}

type R<T> = Result<T, BuildError>;

/// 組み立ての結果。
pub struct Built {
    pub structure: Structure,
    pub ast: NameAst,
    /// 組み立て中に見つかった特徴 (span は正規化後のバイト位置)。
    pub features: Vec<DialectFeature>,
    pub warnings: Vec<String>,
}

#[derive(Default)]
struct Ctx {
    features: Vec<DialectFeature>,
    warnings: Vec<String>,
    /// `pyridine 1-oxide` の oxide: 次に仕上げる断片に Kekulé 化の前に付ける。
    pending_oxides: Option<(u32, Vec<Locant>)>,
    /// 括弧なしの入れ子でロカントを外へ移した読みを組み立て中 (`1-methoxyethoxybenzene`):
    /// ロカントのない接頭語を鎖の末端に付ける規則 ([`locate::omega_site`]) を使わない
    no_omega: bool,
    /// 組み立てに失敗した読み。外側の読みを変えるたびに同じ内側を試し直すと、入れ子の深さに対して指数的になる
    failed: HashMap<(String, bool, bool, bool), BuildError>,
}

impl Ctx {
    fn feature(&mut self, kind: FeatureKind, span: Span, compatible: DialectSet, note: impl Into<String>) {
        self.features.push(DialectFeature { kind, span, compatible, rule: None, note: note.into() });
    }

    /// 試しの読みの前の印。だめなら [`Ctx::rollback`] で、その間に集めた特徴と警告を捨てる。
    fn mark(&self) -> (usize, usize) {
        (self.features.len(), self.warnings.len())
    }

    fn rollback(&mut self, mark: (usize, usize)) {
        self.features.truncate(mark.0);
        self.warnings.truncate(mark.1);
    }
}

/// 成分 1 つ分 (個数と、個数が名前に書かれていたか)。
struct Piece {
    comp: Component,
    count: u32,
    explicit: bool,
}

const MAX_TRIES: usize = 4000;

thread_local! {
    /// 1 回の build での build_subst の呼び出し数。入れ子の読み直し ([`regroup::regroup_variants`]) は深い所で
    /// 失敗すると段ごとに掛け算で増える (600 文字の核酸の名前で終わらない) ので上限で打ち切る
    static SUBST_STEPS: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

const MAX_SUBST_STEPS: u32 = 200_000;

/// 陽イオンの表にない元素の中性の原子 (PubChem の `argon;...`, `uranium;...` の成分名)
const BARE_ONLY_ELEMENTS: &[&str] = &[
    "He", "Ne", "Ar", "Kr", "Xe", "Rn", "Tc", "Po", "At", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
    "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn",
];

/// 構文解析の候補から、構造として成り立つ最初の解釈を組み立てる。
pub fn build(parsed: &ParsedName) -> R<Built> {
    SUBST_STEPS.with(|c| c.set(0));
    let mut ctx = Ctx::default();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut parts_ast = Vec::new();
    for (alts, span) in &parsed.parts {
        if alts.iter().any(|a| a.is_empty()) {
            let bad: Vec<usize> = alts.iter().enumerate().filter(|(_, a)| a.is_empty()).map(|(i, _)| i).collect();
            return Err(BuildError::Syntax(format!("word {} not understood", bad[0] + 1)));
        }
        // 語ごとの候補の直積を順に試す
        let mut idx = vec![0usize; alts.len()];
        let mut last_err = BuildError::Syntax("no interpretation".into());
        let mut tries = 0;
        let mut done = false;
        // CAS `Silane, diethyldecyloxyhexyloxy-`: 単核の母体 (silane) の置換基は全部その原子に付く。
        // 中心に H が残る解釈 ((decyloxy)hexyloxy の入れ子) は、H の残らない解釈がなければ使う
        let mut fallback: Option<(Vec<Piece>, Ctx, Vec<WordAst>)> = None;
        loop {
            tries += 1;
            let words: Vec<&WordAst> = idx.iter().enumerate().map(|(i, &k)| &alts[i][k]).collect();
            let mut sub = Ctx { failed: std::mem::take(&mut ctx.failed), ..Ctx::default() };
            let built = build_part(&words, &mut sub);
            ctx.failed = std::mem::take(&mut sub.failed);
            match built {
                // `uranium hexafluoride`, `xenon difluoride`: 陽イオンの表にない元素の原子 (PubChem の成分名) と
                // 陰イオンの語の組み合わせは塩ではない (共有結合の化合物)。読めないことにする
                // (`uranium(4+)` の表の陽イオンでも、書いた数の陰イオンとつり合わなければ同じ)
                Ok(ps) if ps.iter().any(|p| p.comp.atoms.len() == 1 && BARE_ONLY_ELEMENTS.contains(&p.comp.atoms[0].element.as_str())
                        && (p.comp.atoms[0].charge == 0 || ps.iter().any(|q| q.explicit && q.comp.charge() < 0) && ps.iter().map(|q| q.comp.charge() * q.count.max(1) as i32).sum::<i32>() != 0))
                    && ps.iter().any(|p| p.comp.charge() < 0) =>
                {
                    last_err = BuildError::Semantic("element name with an anion word".into());
                }
                Ok(mut ps) => {
                    if parsed.semicolons.is_empty() && !esterify_diol(&words, &mut ps) && !esterify_cation_salt(&mut ps) {
                        protonate_acid_salt(&words, &mut ps);
                    }
                    let mono = |w: &&WordAst| matches!(w, WordAst::Subst(x) if matches!(x.parent.kind, ParentKind::Ring(d) if matches!(d.name, "silane" | "germane" | "stannane")) && !x.prefixes.is_empty());
                    let mono_h = words.iter().any(mono) && ps.iter().any(|p| p.comp.atoms.iter().any(|a| matches!(a.element.as_str(), "Si" | "Ge" | "Sn") && a.hydrogens > 0));
                    if mono_h && alts.iter().any(|a| a.len() > 1) {
                        if fallback.is_none() {
                            fallback = Some((ps, sub, words.into_iter().cloned().collect()));
                        }
                    } else {
                        pieces.extend(ps);
                        ctx.features.extend(sub.features);
                        ctx.warnings.extend(sub.warnings);
                        parts_ast.push(PartAst { words: words.into_iter().cloned().collect(), span: span.clone() });
                        done = true;
                        break;
                    }
                }
                Err(e) => {
                    // 構文以外の誤りのほうが手がかりになる
                    if !matches!(e, BuildError::Syntax(_)) || matches!(last_err, BuildError::Syntax(_)) {
                        last_err = e;
                    }
                }
            }
            if tries >= MAX_TRIES || !advance(&mut idx, alts) {
                break;
            }
        }
        if !done {
            let Some((ps, sub, words)) = fallback else { return Err(last_err) };
            pieces.extend(ps);
            ctx.features.extend(sub.features);
            ctx.warnings.extend(sub.warnings);
            parts_ast.push(PartAst { words, span: span.clone() });
        }
    }
    // `sodium` だけの名前は単体 (イオンではない)
    let lone_cation = parts_ast.len() == 1
        && matches!(parts_ast[0].words.as_slice(), [WordAst::Ion { def, mult: 1, charge: None, .. }] if def.kind == IonKind::Cation && !smiles_has_h(def.smiles));
    if lone_cation && pieces.len() == 1 {
        for a in &mut pieces[0].comp.atoms {
            a.charge = 0;
        }
    } else if !parsed.semicolons.is_empty() {
        // PubChem の `iridium;...-ide;...`: 成分はそのまま 1 つずつ。電荷を書いていない金属は、
        // 表の電荷で全体がつり合わないなら中性の原子 (PubChem の SMILES と同じ)
        let total: i32 = pieces.iter().map(|p| p.comp.charge() * p.count as i32).sum();
        if total != 0 {
            let bare: Vec<&str> = parts_ast
                .iter()
                .flat_map(|p| p.words.iter())
                .filter_map(|w| match w {
                    WordAst::Ion { def, charge: None, .. } if def.kind == IonKind::Cation && !smiles_has_h(def.smiles) => Some(def.smiles),
                    _ => None,
                })
                .collect();
            // 金属だけの名前 (`Calcium;lutetium`, 合金) はすべて中性
            let all_metal = pieces.iter().all(|p| p.comp.atoms.len() == 1 && p.comp.atoms[0].charge > 0);
            for p in &mut pieces {
                if p.comp.atoms.len() == 1 && p.comp.atoms[0].charge > 0 {
                    let el = p.comp.atoms[0].element.clone();
                    // アルカリ・アルカリ土類金属と Al は、つり合わなくても PubChem では常に陽イオン
                    // (100k 件の標本で sodium 1201/1201, lithium 530/530, magnesium 218/218)
                    if !all_metal && matches!(el.as_str(), "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba" | "Al") {
                        continue;
                    }
                    if bare.iter().any(|s| s.trim_start_matches(|c: char| c == '[' || c.is_ascii_digit()).starts_with(el.as_str())) {
                        p.comp.atoms[0].charge = 0;
                    }
                }
            }
            // `sodium(1+); methyl phosphate`: 電荷まで書いてあれば個数も書いたとおり
            let mut cations = parts_ast.iter().flat_map(|p| p.words.iter()).filter_map(|w| match w {
                WordAst::Ion { def, charge, .. } if def.kind == IonKind::Cation => Some(charge.is_some()),
                // `chlorocobalt(2+); ethanethiolate`
                WordAst::Subst(s) if s.charge.is_some() => Some(true),
                _ => None,
            });
            let written = cations.next().is_some_and(|c| c) && cations.all(|c| c);
            if written || pieces.iter().any(|p| p.comp.atoms.len() == 1 && p.comp.atoms[0].element != "C" && p.comp.atoms[0].charge > 1) {
                ctx.warnings.push(format!("net charge {:+}", pieces.iter().map(|p| p.comp.charge() * p.count as i32).sum::<i32>()));
            } else {
                balance(&mut pieces, &mut ctx);
            }
        }
    } else {
        balance(&mut pieces, &mut ctx);
    }
    let mut structure = Structure::default();
    for p in pieces {
        let mut c = p.comp;
        c.count = p.count;
        structure.components.push(c);
    }
    Ok(Built {
        structure,
        ast: NameAst { parts: parts_ast, semicolons: parsed.semicolons.clone() },
        features: ctx.features,
        warnings: ctx.warnings,
    })
}

fn advance(idx: &mut [usize], alts: &[Vec<WordAst>]) -> bool {
    for i in (0..idx.len()).rev() {
        idx[i] += 1;
        if idx[i] < alts[i].len() {
            return true;
        }
        idx[i] = 0;
    }
    false
}

/// `f` の中で読む環の名前は、骨格と番号だけを正しく組み立てる (指示水素の足りない縮合環の名前も読める)。
pub fn skeleton<T>(f: impl FnOnce() -> T) -> T {
    let prev = SKELETON.with(|c| c.replace(true));
    let r = f();
    SKELETON.with(|c| c.set(prev));
    r
}

pub(crate) fn skeleton_only() -> bool {
    SKELETON.with(|c| c.get())
}

thread_local! {
    /// 置換基の名前だけの成分をラジカルとして読む (ほかの読みが全部だめなときの再試行)。
    pub static RADICALS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// 環の骨格と番号だけが要るとき: 二重結合を割り当てられない環を飽和のまま組み立てる ([`skeleton`])。
    static SKELETON: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// 末端の bare な sulfonyl/sulfinyl/carbonyl を =X として読む (ほかの読みが全部だめなときの再試行)。
    pub static BARE_LINKER_YLIDENE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// 乗法命名の単位を組み立てている最中 (`...diyl)bis(phenylmethanone)` の methanone は単位の結合点で 2 つ目の置換基を得る)
    static IN_MULT_UNIT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// いま組み立てている置換の名前に `1,1,1-` のような 1 だけのロカントの並びがある
    static SI_GROUP_ONE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}
