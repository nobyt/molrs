//! 構文木から内部表現 ([`Structure`]) を組み立てる。

pub mod frag;
pub mod fusion;
mod stereo;
mod salts;
mod class;
mod parent;
mod suffix;
use stereo::*;
use salts::*;
use class::*;
use parent::*;
use suffix::*;

use std::collections::HashMap;

use crate::ast::*;
use crate::dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
use crate::lexicon::{AcidForm, IonKind, SufMode};
use crate::parser::ParsedName;
use crate::structure::{AnnotationKind, Atom, Bond, BondOrder, Component, SpanAnnotation, StereoDescriptor, StereoMode, Structure};
use frag::{BAtom, Frag};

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
    pending_oxides: Option<(u32, Vec<Locant>, &'static str, Span)>,
    /// 括弧なしの入れ子でロカントを外へ移した読みを組み立て中 (`1-methoxyethoxybenzene`):
    /// ロカントのない接頭語を鎖の末端に付ける規則 ([`omega_site`]) を使わない
    no_omega: bool,
    /// 組み立てに失敗した読み。外側の読みを変えるたびに同じ内側を試し直すと、入れ子の深さに対して指数的になる
    failed: HashMap<(String, bool, bool, bool), BuildError>,
}

impl Ctx {
    fn feature(&mut self, kind: FeatureKind, span: Span, compatible: DialectSet, note: impl Into<String>) {
        self.features.push(DialectFeature { kind, span, compatible, rule: None, note: note.into() });
    }
}

/// 成分 1 つ分 (個数と、個数が名前に書かれていたか)。
struct Piece {
    comp: Component,
    count: u32,
    explicit: bool,
}

const MAX_TRIES: usize = 4000;

/// 塩で普通に見られる金属の酸化数。表にない金属と電荷は、陰イオンの個数から決めない。
fn common_charge(element: &str, q: i32) -> bool {
    let allowed: &[i32] = match element {
        "Fe" | "Co" | "Eu" | "Sm" | "Yb" => &[2, 3],
        "Sn" | "Pb" | "Pd" => &[2, 4],
        "Sb" | "Bi" => &[3, 5],
        "Ti" | "Zr" | "Hf" => &[2, 3, 4],
        "V" | "Nb" | "Ta" => &[2, 3, 4, 5],
        "Cr" | "Mo" | "W" | "Ir" | "Rh" => &[2, 3, 4, 5, 6],
        "Mn" => &[2, 3, 4, 7],
        "Ni" => &[2, 3, 4],
        "Au" | "Tl" => &[3],
        "Pt" => &[2, 4, 6],
        "Ru" | "Os" => &[2, 3, 4, 5, 6, 8],
        "Re" => &[3, 4, 5, 6, 7],
        "Ce" | "Pr" | "Tb" => &[3, 4],
        "U" | "Np" | "Pu" => &[3, 4, 5, 6],
        _ => &[],
    };
    allowed.contains(&q)
}

thread_local! {
    /// 1 回の build での build_subst の呼び出し数。入れ子の読み直し ([`regroup_variants`]) は深い所で
    /// 失敗すると段ごとに掛け算で増える (600 文字の核酸の名前で終わらない) ので上限で打ち切る
    static SUBST_STEPS: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

const MAX_SUBST_STEPS: u32 = 200_000;

/// 陽イオンの表にない元素の中性の原子 (PubChem の `argon;...`, `uranium;...` の成分名)
const BARE_ONLY_ELEMENTS: &[&str] = &[
    "He", "Ne", "Ar", "Kr", "Xe", "Rn", "Tc", "Po", "At", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
    "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn",
];

thread_local! {
    /// hydro のロカントが二重結合を持てない環の O/S に当たった (Lexichem の別の番号付けの印)
    /// 名前に書いていない水素を縮合環の炭素に補ったか
    pub static IMPLIED_CH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub static HYDRO_ON_DIVALENT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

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
                // `cumene hydroperoxide`: 位置の書いていない誘導体で、過酸化水素との混合物ではない
                Ok(ps) if words.len() > 1 && !ps.iter().any(|p| p.comp.charge() > 0)
                    && words.iter().any(|w| matches!(w, WordAst::Ion { def, .. } if matches!(def.smiles, "O[O-]" | "[O-][O-]" | "[O-][O]")))
                    && ps.iter().any(|p| p.comp.atoms.iter().any(|a| a.element != "O")) =>
                {
                    last_err = BuildError::Semantic("peroxide of a compound without a position".into());
                }
                Ok(mut ps) => {
                    // `potassium hydrogen fluoride` は KHF2: 陽イオンの後の HX には X- が付いている
                    if let (true, [c, h]) = (parsed.semicolons.is_empty(), &ps[..]) {
                        if c.comp.charge() == 1 && h.comp.atoms.len() == 1 && h.comp.charge() == 0 && matches!(h.comp.atoms[0].element.as_str(), "F" | "Cl" | "Br" | "I") && words.last().is_some_and(|w| matches!(w, WordAst::Subst(_))) {
                            let mut x = h.comp.clone();
                            x.atoms[0].charge = -1;
                            x.atoms[0].hydrogens = 0;
                            ps.insert(1, piece(x, 1, false));
                        }
                    }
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
            // 元素ごとの、電荷を書いていない語かどうか
            let mut words: HashMap<String, Vec<bool>> = HashMap::new();
            for w in parts_ast.iter().flat_map(|p| p.words.iter()) {
                if let WordAst::Ion { def, charge, .. } = w {
                    if def.kind == IonKind::Cation && !smiles_has_h(def.smiles) {
                        let el = def.smiles.trim_start_matches(|c: char| c == '[' || c.is_ascii_digit()).trim_end_matches(|c: char| !c.is_ascii_alphabetic());
                        words.entry(el.to_string()).or_default().push(charge.is_none());
                    }
                }
            }
            let bare: Vec<String> = words.iter().filter(|w| w.1.contains(&true)).map(|w| w.0.clone()).collect();
            let mut pieces_of: HashMap<String, usize> = HashMap::new();
            for p in pieces.iter().filter(|p| p.comp.atoms.len() == 1 && p.comp.atoms[0].charge > 0) {
                *pieces_of.entry(p.comp.atoms[0].element.clone()).or_default() += 1;
            }
            let mut nth: HashMap<String, usize> = HashMap::new();
            // 金属だけの名前 (`Calcium;lutetium`, 合金) はすべて中性
            let all_metal = pieces.iter().all(|p| p.comp.atoms.len() == 1 && p.comp.atoms[0].charge > 0);
            // 亜鉛とビスマスは陰イオンがあれば陽イオン、中性の成分だけとなら中性
            let anion = pieces.iter().any(|p| p.comp.atoms.iter().any(|a| matches!(a.element.as_str(), "O" | "F" | "Cl" | "Br" | "I") && a.charge < 0) && p.comp.charge() < 0);
            for p in &mut pieces {
                if p.comp.atoms.len() == 1 && p.comp.atoms[0].charge > 0 {
                    let el = p.comp.atoms[0].element.clone();
                    // アルカリ・アルカリ土類金属と Al は、つり合わなくても PubChem では常に陽イオン
                    // (100k 件の標本で sodium 1201/1201, lithium 530/530, magnesium 218/218)
                    if !all_metal && matches!(el.as_str(), "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba" | "Al")
                        || anion && matches!(el.as_str(), "Zn" | "Bi")
                    {
                        continue;
                    }
                    // `antimony(5+); ...; antimony`: 電荷を書いた語はそのまま。語と成分は同じ順に並ぶ
                    let k = nth.entry(el.clone()).or_insert(0);
                    let own = words.get(&el).filter(|w| w.len() == pieces_of[&el]).map(|w| w[*k]);
                    *k += 1;
                    if own.unwrap_or_else(|| bare.contains(&el)) {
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
            // `…azaniumyl)octyl]azanium;iodide`, `Disodium;dodecyl sulfate`: 炭素のないイオンの語 (金属・ハロゲン化物・硫酸) の
            // 個数は、PubChem では 2 つ以上なら必ず書く (`2,2,2-trifluoroacetate` などの有機のイオンと hydride (`Disodium;…;hydride`) は書かないことがある)
            let plain = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && !has_carbon(def.smiles) && !def.names[0].contains(' '));
            let hydron = parts_ast.iter().flat_map(|p| p.words.iter()).any(|w| matches!(w, WordAst::Ion { def, .. } if matches!(def.smiles, "[H+]" | "[H-]")));
            let written = written || !hydron && parts_ast.iter().any(|p| matches!(&p.words[..], [w] if plain(w)));
            if written || pieces.iter().any(|p| p.comp.atoms.len() == 1 && p.comp.atoms[0].element != "C" && p.comp.atoms[0].charge > 1) {
                ctx.warnings.push(format!("net charge {:+}", pieces.iter().map(|p| p.comp.charge() * p.count as i32).sum::<i32>()));
            } else {
                balance(&mut pieces, &mut ctx);
            }
        }
    } else {
        // `iron trichloride`, `tin tetrachloride`: 電荷を書いていない 1 つの金属の電荷は、陰イオンの個数で決まる
        let one_bare_metal = {
            let mut c = parts_ast.iter().flat_map(|p| p.words.iter()).filter_map(|w| match w {
                WordAst::Ion { def, mult, charge, .. } if def.kind == IonKind::Cation => Some(*mult == 1 && charge.is_none() && !smiles_has_h(def.smiles)),
                _ => None,
            });
            c.next() == Some(true) && c.next().is_none()
        };
        let metal: Vec<usize> = (0..pieces.len()).filter(|&i| pieces[i].comp.charge() > 0).collect();
        if let (true, &[k]) = (one_bare_metal, &metal[..]) {
            let anions: Vec<&Piece> = pieces.iter().filter(|p| p.comp.charge() < 0).collect();
            let q: i32 = anions.iter().map(|p| -p.comp.charge() * p.count as i32).sum();
            let monoatomic = anions.iter().all(|p| p.comp.atoms.len() == 1);
            let several = !matches!(pieces[k].comp.atoms[0].element.as_str(), "Li" | "Na" | "K" | "Rb" | "Cs" | "Ag" | "Tl" | "Mg" | "Ca" | "Sr" | "Ba" | "Zn" | "Cd" | "Al")
                && anions.iter().all(|p| p.comp.charge() == -1 || p.comp.atoms.len() > 4 && p.comp.atoms.iter().any(|a| a.element == "C"));
            let written = !anions.is_empty() && anions.iter().all(|p| p.explicit && p.count > 1);
            let p = &mut pieces[k];
            if written && !p.explicit && p.comp.atoms.len() == 1 {
                if common_charge(&p.comp.atoms[0].element, q) {
                    p.comp.atoms[0].charge = q as i8;
                } else if !monoatomic && several {
                    // `copper bis(ethane-1,2-dithiolate)`: 錯体の名前。金属は 1 つ
                    p.explicit = true;
                }
            }
        }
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

/// SMILES に炭素があるか。`[Cl-]`, `[Ca+2]` の C は元素記号の一部。
fn has_carbon(s: &str) -> bool {
    let b = s.as_bytes();
    (0..b.len()).any(|i| b[i] == b'c' && !(i > 0 && b[i - 1].is_ascii_uppercase()) || b[i] == b'C' && !b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase() && *c != b'c'))
}

/// SMILES に水素 (`[NH4+]`, `[H+]`) があるか。`[Hg+2]`, `[Hf+4]` の H は元素記号の一部。
fn smiles_has_h(s: &str) -> bool {
    let b = s.as_bytes();
    (0..b.len()).any(|i| b[i] == b'H' && !b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()))
}

// ----------------------------------------------------------------------
// 語の組み合わせ (官能種類命名・塩)
// ----------------------------------------------------------------------

fn template(smiles: &str) -> R<Frag> {
    Frag::from_template(smiles, None)
}

fn finish(mut f: Frag, span: &Span, ctx: &mut Ctx) -> R<Component> {
    if let Some((mult, locs, chalc, ospan)) = ctx.pending_oxides.take() {
        add_oxides_frag(&mut f, mult, &locs, chalc, &ospan)?;
    }
    lambda5_n_oxo(&mut f);
    f.kekulize()?;
    // (`phenylzinc bromide`: 結合が 1 つの Zn も。PubChem は R− と [Zn+]Br。`diethylzinc` は共有結合のまま)
    let ionic = f.atoms.iter().enumerate().any(|(i, a)| {
        // (`2'-sodiosulfo`: 接頭語の中のアルカリ金属も)
        // (母体の `(2-hydroxyethyl)sodium` は共有結合のまま: struct2name の名前の読み戻し)
        ((matches!(a.elem.as_str(), "Li" | "Mg" | "K" | "Rb" | "Cs" | "Ca" | "Sr" | "Ba") || a.elem == "Zn" && f.neighbors(i).len() == 1) && a.scope == 0
            || a.elem == "Na" && a.scope != 0)
            && !f.neighbors(i).is_empty()
    });
    for &a in &f.implied_h {
        let lab = if f.atoms[a].label.is_empty() { "?".to_string() } else { f.atoms[a].label.clone() };
        ctx.feature(
            FeatureKind::IndicatedHydrogenOmitted(lab.clone()),
            span.clone(),
            DialectSet::of(&[
                crate::dialect::Dialect::Iupac1979,
                crate::dialect::Dialect::Iupac1993,
                crate::dialect::Dialect::Iupac2013Gin,
                crate::dialect::Dialect::Cas,
            ]),
            format!("indicated/added hydrogen at {lab} supplied"),
        );
    }
    let mut comp = f.into_component()?;
    if ionic {
        ionize_organometal(&mut comp);
    }
    Ok(comp)
}

/// PubChem `1-oxo-1λ5-pyridine`, `4-oxo-...-1,4λ5-benzoxazine`: 芳香環の N の λ5 オキソは N-オキシド
/// (N+–O−) として描く。環は mancude のまま (OPSIN・PubChem と同じ)。
fn lambda5_n_oxo(f: &mut Frag) {
    for a in 0..f.atoms.len() {
        if f.atoms[a].elem != "N" || f.atoms[a].lambda != Some(5) || !f.atoms[a].mancude || f.atoms[a].charge != 0 {
            continue;
        }
        let Some(bi) = (0..f.bonds.len()).find(|&k| {
            let b = f.bonds[k];
            (b.a == a || b.b == a) && b.order == 2 && !b.mancude && {
                let o = if b.a == a { b.b } else { b.a };
                f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1
            }
        }) else {
            continue;
        };
        let o = if f.bonds[bi].a == a { f.bonds[bi].b } else { f.bonds[bi].a };
        f.bonds[bi].order = 1;
        f.atoms[o].charge = -1;
        f.atoms[a].charge = 1;
        f.atoms[a].lambda = None;
        f.atoms[a].sat = false;
    }
}

fn piece(comp: Component, count: u32, explicit: bool) -> Piece {
    Piece { comp, count, explicit }
}

/// ラジカルとして読める基: 結合点が 1 つ (`sulfonyl` のような S, P の 2 価の基は除く)、または `boron`。
fn one_centre(f: &Frag) -> bool {
    match f.attach[..] {
        [(a, o)] => {
            let n = f.neighbors(a);
            let bare = !n.is_empty() && n.iter().all(|&b| f.bond_order(a, b) == 2);
            !(matches!(f.atoms[a].elem.as_str(), "S" | "Se" | "Te" | "P") && (o > 1 && !(o == 2 && !bare && !n.is_empty() && f.atoms[a].elem == "P") || bare))
        }
        _ => f.atoms.len() == 1 && matches!(f.atoms[0].elem.as_str(), "B" | "C" | "P" | "As") && !f.attach.is_empty(),
    }
}

/// 位置を書いた 2 つ以上の遊離原子価 (`cyclopentane-1,2,3,4,5-pentayl`): 複数の中心をもつラジカル。
fn many_centres(w: &WordAst, f: &Frag) -> bool {
    f.attach.len() > 1
        && f.attach.iter().all(|x| x.1 == 1)
        && matches!(w, WordAst::Subst(s) if matches!(&s.suffixes[..], [.., x] if x.locants.len() == f.attach.len() && x.def.attach_order == Some(1)))
}

fn build_part(words: &[&WordAst], ctx: &mut Ctx) -> R<Vec<Piece>> {
    let mut out = Vec::new();
    let mut words: Vec<&WordAst> = words.to_vec();
    let lone = |w: &&WordAst| matches!(w, WordAst::Subst(s) if matches!(&s.parent.kind, ParentKind::Ring(d) if crate::lexicon::rings::LONE.contains(&d.name) && s.charge.is_none() && (words.len() > 1 || !s.prefixes.is_empty())
        // `germanium tetrachloride` の germanium は germane の陽イオンでない
        || d.name == "germane" && words.len() > 1 && s.prefixes.is_empty() && s.suffixes.iter().any(|x| x.def.names[0] == "ium" && x.locants.is_empty())));
    if words.iter().any(lone) {
        return Err(BuildError::Semantic("element name used as a parent".into()));
    }
    for w in &words {
        if let WordAst::Subst(s) = w {
            reject_duplicate_prefixes(s)?;
        }
    }
    // PubChem `...;dihydrate`: 水和水だけの成分にも個数がある
    if let [WordAst::Class { word: ClassWord::Hydrate, mult, span, .. }] = words.as_slice() {
        let mut t = template("O")?;
        t.annotate(span.clone(), AnnotationKind::Component, vec![0], vec![]);
        out.push(piece(finish(t, span, ctx)?, *mult, true));
        return Ok(out);
    }
    // 末尾の水和水・付加物
    while let Some(last) = words.last() {
        match last {
            WordAst::Class { word: ClassWord::Hydrate, mult, span, .. } if words.len() > 1 => {
                let mut t = template("O")?;
                t.annotate(span.clone(), AnnotationKind::Component, vec![0], vec![]);
                out.push(piece(finish(t, span, ctx)?, *mult, true));
                words.pop();
            }
            WordAst::Ion { def, mult, span, .. } if def.kind == IonKind::Adduct && words.len() > 1 => {
                let mut t = template(def.smiles)?;
                let all: Vec<usize> = (0..t.atoms.len()).collect();
                t.annotate(span.clone(), AnnotationKind::Component, all, vec![]);
                out.push(piece(finish(t, span, ctx)?, *mult, true));
                words.pop();
            }
            _ => break,
        }
    }
    let deriv = |w: &WordAst| matches!(w, WordAst::Class { word: ClassWord::Oxide | ClassWord::OxideS | ClassWord::OxideSe | ClassWord::Oxime | ClassWord::Hydrazone | ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone, .. });
    let anion = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && def.smiles.contains('-'));
    // CAS `Pyridinium, ...-, dibromide, oxime`: 陰イオンの後の誘導体の語は母体のもの
    // (`Benzoyl chloride phenylhydrazone`, `Carbonyl cyanide ...hydrazone` は酸ハロゲン化物の誘導体なのでそのまま)
    if words.len() >= 3
        && deriv(words[words.len() - 1])
        && anion(words[words.len() - 2])
        && matches!(words[words.len() - 3], WordAst::Subst(s) if !s.is_substituent())
    {
        let n = words.len();
        words.swap(n - 1, n - 2);
    }
    // `...ethanimine oxide hexafluorophosphate`, `...pyridinium oxime iodide`: 誘導体の語の後の陰イオンは別の成分
    if words.len() >= 3
        && deriv(words[words.len() - 2])
        && (matches!(words[words.len() - 2], WordAst::Class { word: ClassWord::Oxide | ClassWord::OxideS | ClassWord::OxideSe, .. }) || matches!(words[words.len() - 3], WordAst::Subst(s) if !s.is_substituent()))
        && matches!(words[words.len() - 1], WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && def.smiles.contains('-'))
    {
        let ion = build_part(&words[words.len() - 1..], ctx)?;
        let mut a = build_part(&words[..words.len() - 1], ctx)?;
        a.extend(ion);
        return Ok(a);
    }
    // pyridine 1-oxide, triethylphosphane oxide
    if let Some(WordAst::Class { word: ow @ (ClassWord::Oxide | ClassWord::OxideS | ClassWord::OxideSe), mult, locants, span: ospan, .. }) = words.last().copied() {
        let chalc = match ow {
            ClassWord::OxideS => "S",
            ClassWord::OxideSe => "Se",
            _ => "O",
        };
        // `lithium X-carboxylate 2,2-dioxide`: 前の金属の陽イオンの語は別に組み立てる (oxide は後ろの化合物のもの)
        let lead = words.iter().take_while(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == IonKind::Cation)).count();
        if lead > 0 && words.len() >= lead + 2 {
            let cat = build_part(&words[..lead], ctx)?;
            let mut rest = build_part(&words[lead..], ctx)?;
            let mut all = cat;
            all.append(&mut rest);
            return Ok(all);
        }
        if words.len() >= 2 {
            let body_span = match locants.last() {
                Some(l) if l.span.end + 1 < ospan.end => (l.span.end + 1)..ospan.end,
                _ => ospan.clone(),
            };
            ctx.pending_oxides = Some((*mult, locants.clone(), chalc, body_span));
            let r = build_part(&words[..words.len() - 1], ctx);
            let left = ctx.pending_oxides.take();
            let mut pieces = r?;
            if left.is_some() || (pieces.len() != out.len() + 1 && pieces.len() != 1) {
                return Err(BuildError::Semantic("oxide of a multi-component name".into()));
            }
            let main = pieces.pop().unwrap();
            out.push(main);
            out.extend(pieces);
            return Ok(out);
        }
    }
    // `ethylene glycol monomethyl ether acetate`: エーテルの誘導体の残りの OH をエステルに
    if let Some(ei) = words.iter().position(|w| matches!(w, WordAst::Class { word: ClassWord::Ether, .. })) {
        if ei > 0 && ei + 1 < words.len() && words[ei + 1..].iter().all(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())) {
            let mut a = build_part(&words[..=ei], ctx)?;
            let b = build_part(&words[ei + 1..], ctx)?;
            a.extend(b);
            if esterify_pieces(&mut a) {
                return Ok(a);
            }
            return Err(BuildError::Syntax("misplaced class word".into()));
        }
    }
    let Some(last) = words.last().copied() else {
        return Err(BuildError::Syntax("empty".into()));
    };
    let span_all = span_of(words[0]).start..span_of(last).end;
    let head = &words[..words.len() - 1];
    if let WordAst::Class { word, mult, prefixes, locants, span: cspan, .. } = last {
        let cbody = match locants.last() {
            Some(l) if l.span.end + 1 < cspan.end => (l.span.end + 1)..cspan.end,
            _ => cspan.clone(),
        };
        let mut f = class_compound(*word, *mult, locants, &cbody, head, ctx)?;
        // `4-nitrophenylhydrazone`: 数字のロカントの接頭語は次の基のもの (括弧なしの入れ子)
        let mut prefixes: Vec<PrefixAst> = prefixes.clone();
        let mut k = 0;
        while k + 1 < prefixes.len() {
            let numeric = !prefixes[k].locants.is_empty() && prefixes[k].locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit()));
            if numeric && matches!(prefixes[k + 1].body, PrefixBody::Subst(_)) && prefixes[k + 1].locants.is_empty() {
                let inner = prefixes.remove(k);
                if let PrefixBody::Subst(x) = &mut prefixes[k].body {
                    x.prefixes.insert(0, inner);
                }
                continue;
            }
            k += 1;
        }
        for pre in &prefixes {
            let PrefixBody::Subst(sub) = &pre.body else {
                return Err(BuildError::Semantic("bad prefix on class word".into()));
            };
            // `1,3-benzodioxole-5-carbaldehyde 2-quinolinylhydrazone` (PubChem, OPSIN): 1 つの数字のロカントと
            // ロカントのない環の yl は quinolin-2-yl (母体の 2 位ではない)
            if matches!(word, ClassWord::Hydrazone | ClassWord::Oxime) && pre.mult == 1 && pre.locants.len() == 1 && pre.locants[0].text.starts_with(|c: char| c.is_ascii_digit())
                && crate::parser::ring_kind(&sub.parent.kind) && sub.prefixes.is_empty()
                && matches!(sub.suffixes.as_slice(), [x] if x.def.names[0] == "yl" && x.locants.is_empty())
            {
                let mut s2 = (**sub).clone();
                s2.suffixes[0].locants = pre.locants.clone();
                if let Ok(g) = build_subst(&s2, ctx) {
                    if let Some(a) = ["O", "N'", "N"].into_iter().find_map(|l| f.find_label(l)) {
                        f.attach_sub(a, &g)?;
                        continue;
                    }
                }
            }
            let g = build_subst(sub, ctx)?;
            let mut locs: Vec<String> = pre.locants.iter().map(|l| l.text.clone()).collect();
            // `butane-2,3-dione bis(phenylhydrazone)`, `bis(O-methyloxime)`: 誘導体の 1 つずつに同じ基
            if *mult > 1 && matches!(word, ClassWord::Hydrazone | ClassWord::Oxime) {
                let el = if *word == ClassWord::Oxime { "O" } else { "N" };
                // (番号は全部 `N`, `O` そのもの。`N,N'` は 1 つずつに分けた書き方なので読まない)
                if locs.iter().any(|l| l != el) || !locs.is_empty() && locs.len() != pre.mult as usize {
                    return Err(BuildError::Locant("located prefix on a multiplied class word".into()));
                }
                for k in 0..*mult as usize {
                    let l = format!("{el}{}", "'".repeat(k));
                    let a = f.find_label(&l).ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
                    for _ in 0..pre.mult {
                        f.attach_sub(a, &g)?;
                    }
                }
                continue;
            }
            // `acetone phenylhydrazone`, `N,N-dimethylhydrazone`, `methyloxime`: ロカントなしは末端の N' (oxime は O)
            if locs.is_empty() {
                if let Some(l) = ["O", "N'", "N"].into_iter().find(|l| f.find_label(l).is_some()) {
                    locs = vec![l.to_string(); pre.mult as usize];
                }
            }
            if locs.len() != pre.mult as usize {
                return Err(BuildError::Locant("class word prefix needs locants".into()));
            }
            // (C=O が残る `propanetrione 2-phenylhydrazone` の 2 はカルボニルの位置なので使わない)
            let oxo_left = (0..f.atoms.len()).any(|o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 1 && f.bond_order(o, f.neighbors(o)[0]) == 2);
            let dup2 = locs.iter().filter(|l| *l == "2").count() >= 2;
            for l in locs {
                // `2,2-diphenylhydrazone`: hydrazone の 2 は末端の N (C=N1-N2)
                // (母体の 2 位に空きがなければ。`acetone 2,2-dimethylhydrazone`)
                let need: u8 = g.attach.iter().map(|x| x.1).sum();
                let a = f
                    .find_label(&l)
                    .filter(|&a| !(*word == ClassWord::Hydrazone && l == "2" && (dup2 || f.free_valence(a) < need && !oxo_left) && f.find_label("N").is_some()))
                    .or_else(|| if *word == ClassWord::Hydrazone && l == "2" { f.find_label("N") } else { None })
                    .ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
                f.attach_sub(a, &g)?;
            }
        }
        out.push(piece(finish(f, &span_all, ctx)?, 1, false));
        return Ok(out);
    }
    // 名前の先頭の立体記述子 (`(2E)-methyl but-2-enoate`) は置換基の語でなく
    // 母体の語に付ける
    let moved: Vec<WordAst>;
    if let Some(WordAst::Subst(first)) = words.first() {
        // `(3S)-oxolan-3-yl acetate`, `(2S)-butan-2-yl acetate`: 置換基の語の中で記述子が
        // 解決できるなら置換基のもの
        let fits_first = || {
            let fits = |s: &SubstAst| build_subst(s, &mut Ctx::default()).is_ok_and(|f| !f.stereo.is_empty() && f.stereo.iter().all(|st| !matches!(st, StereoDescriptor::Unresolved { .. })));
            // `1-[(2S)-butan-2-yl] 4-methyl (2R)-2-chlorobutanedioate`: 前のロカントは酸の位置
            let bare = || {
                let mut s = first.clone();
                let own = s.front_locants.take().map(|l| l.into_iter().skip(s.word_mult as usize).collect::<Vec<_>>()).filter(|l| !l.is_empty());
                s.front_locants = own;
                s
            };
            fits(first) || first.front_locants.is_some() && fits(&bare())
        };
        if !first.stereo.is_empty() && first.is_substituent() && first.parent.unsat.is_empty() && first.prefixes.is_empty() && !fits_first() {
            if let Some(ti) = words.iter().rposition(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())) {
                let mut f2 = first.clone();
                let mut t2 = match words[ti] {
                    WordAst::Subst(t) => t.clone(),
                    _ => unreachable!(),
                };
                t2.stereo = std::mem::take(&mut f2.stereo);
                t2.stereo_qualifier = f2.stereo_qualifier;
                moved = vec![WordAst::Subst(f2), WordAst::Subst(t2)];
                words[0] = &moved[0];
                words[ti] = &moved[1];
            }
        }
    }
    // `ethane-1,2-diyl bis(phosphate)`, `1,4-phenylene bis(trihydrogen diphosphate)`: 結合点ごとに陰イオンを 1 つずつ
    let lead = words.iter().take_while(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == IonKind::Cation)).count();
    if let [WordAst::Subst(s), WordAst::Ion { def, mult, charge: None, iso_span, span: ispan, .. }] = words[lead..] {
        if *mult > 1 && s.is_substituent() && s.word_mult == 1 && def.kind == (IonKind::Anion { covalent: false }) {
            let mut f = build_subst(s, ctx)?;
            let sub_all: Vec<usize> = (0..f.atoms.len()).collect();
            f.annotate(s.span.clone(), AnnotationKind::Substituent, sub_all, vec![]);
            // `…diylbis(methylene) bis(phosphate)`
            reduce_linked_attach(&mut f, *mult);
            let points: Vec<usize> = f.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect();
            if points.len() == *mult as usize {
                f.attach.clear();
                for a in points {
                    let mut x = template(def.smiles)?;
                    let Some(o) = (0..x.atoms.len()).find(|&i| x.atoms[i].charge < 0) else { return Err(BuildError::Semantic("not enough anionic sites for substituents".into())) };
                    x.atoms[o].charge += 1;
                    x.attach = vec![(o, 1)];
                    let x_all: Vec<usize> = (0..x.atoms.len()).collect();
                    x.annotate(ispan.clone(), AnnotationKind::Component, x_all, vec![]);
                    if let Some(isp) = iso_span {
                        let iso_atoms: Vec<usize> = (0..x.atoms.len()).filter(|&i| x.atoms[i].isotope.is_some()).collect();
                        x.annotate(isp.clone(), AnnotationKind::Isotope, iso_atoms, vec![]);
                    }
                    f.attach_sub(a, &x)?;
                }
                if lead > 0 {
                    out.extend(build_part(&words[..lead], ctx)?);
                }
                out.push(piece(finish(f, &span_all, ctx)?, 1, false));
                return Ok(out);
            }
        }
    }
    // `propane-1,3-diyl bis(hydrogen phosphonate)`: 陰イオンごとに部位の 1 つがエステル、もう 1 つが酸
    if let [WordAst::Subst(s), WordAst::Subst(acid)] = words[..] {
        if acid.word_mult > 1 && acid.acid_h == 1 && !acid.is_substituent() && s.is_substituent() && s.word_mult == 1 {
            let mut f = build_subst(s, ctx)?;
            let sub_all: Vec<usize> = (0..f.atoms.len()).collect();
            f.annotate(s.span.clone(), AnnotationKind::Substituent, sub_all, vec![]);
            let points: Vec<usize> = f.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect();
            if points.len() != acid.word_mult as usize {
                return Err(BuildError::Semantic("ester groups do not match the number of anions".into()));
            }
            f.attach.clear();
            let one = build_subst(acid, ctx)?;
            let sites: Vec<usize> = (0..one.atoms.len()).filter(|&i| one.atoms[i].charge < 0).collect();
            let &[o, h] = &sites[..] else { return Err(BuildError::Semantic("hydrogen ester needs two anionic sites".into())) };
            for a in points {
                let mut x = one.clone();
                x.atoms[o].charge += 1;
                x.atoms[h].charge += 1;
                x.attach = vec![(o, 1)];
                f.attach_sub(a, &x)?;
            }
            out.push(piece(finish(f, &span_all, ctx)?, 1, false));
            return Ok(out);
        }
    }
    // 置換基の語 + 共有結合性の陰イオン語 (acetyl chloride, carbonyl dibromide)
    if let Some(r) = covalent_class(&words, ctx) {
        let f = r?;
        ctx.feature(
            FeatureKind::FunctionalClass("halide".into()),
            span_all.clone(),
            DialectSet::ALL,
            "covalent functional class name",
        );
        out.push(piece(finish(f, &span_all, ctx)?, 1, false));
        return Ok(out);
    }
    // 置換基の語 (エステル・酸ハロゲン化物などの前半)
    let mut yls: Vec<(Frag, Span)> = Vec::new();
    // S-ethyl, O-methyl: エステルの結合先の原子
    let mut sites_wanted: Vec<Option<String>> = Vec::new();
    let mut rest: Vec<(&WordAst, Frag)> = Vec::new();
    let mut acid_h: Vec<Option<&'static str>> = Vec::new();
    for w in &words {
        match w {
            WordAst::Subst(s) if s.is_substituent() => {
                // `1-O-(1-adamantyl)`: 語の O1 の後に置換基自身のロカント (1) が続く
                let el_up = |x: &Locant| x.text.starts_with(|c: char| c.is_ascii_uppercase());
                let wm = s.word_mult as usize;
                let el_front = s
                    .front_locants
                    .as_ref()
                    .filter(|l| l.len() >= wm && l[..wm].iter().all(el_up) && !l[wm..].iter().any(el_up))
                    .map(|l| &l[..wm]);
                let mut f = if let Some(locs) = el_front {
                    let mut s2 = s.clone();
                    let own = s.front_locants.as_ref().map(|l| l[wm..].to_vec()).unwrap_or_default();
                    s2.front_locants = (!own.is_empty()).then_some(own);
                    for l in locs {
                        sites_wanted.push(Some(l.text.clone()));
                    }
                    build_subst(&s2, ctx)?
                } else {
                    for _ in 0..s.word_mult {
                        sites_wanted.push(None);
                    }
                    build_subst(s, ctx)?
                };
                let all_yl: Vec<usize> = (0..f.atoms.len()).collect();
                f.annotate(s.span.clone(), AnnotationKind::Substituent, all_yl, vec![]);
                for _ in 0..s.word_mult {
                    yls.push((f.clone(), s.span.clone()));
                }
            }
            WordAst::Subst(s) => {
                // `hydrogen` は空の断片で表し、陰イオンの部位を中和する (エステルの後に割り当てる)
                match s.acid_site.filter(|x| x.contains(',')) {
                    Some(l) => acid_h.extend(l.split(',').map(Some)),
                    None => acid_h.extend((0..s.acid_h).map(|_| s.acid_site)),
                }
                let mut f = build_subst(s, ctx)?;
                // `chlorozinc(1+)`: 書いた電荷は母体の金属の原子に
                if let (Some(c), ParentKind::Ring(d)) = (s.charge, &s.parent.kind) {
                    let el = d.smiles.trim_matches(|c| c == '[' || c == ']');
                    let Some(i) = (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == el) else {
                        return Err(BuildError::Semantic("charged metal parent not found".into()));
                    };
                    f.atoms[i].charge = c;
                }
                rest.push((w, f))
            }
            WordAst::Ion { def, charge, stereo, iso_span, span, .. } => {
                let mut t = template(def.smiles)?;
                // 超酸化物イオンの中性の O はラジカル
                if def.smiles == "[O-][O]" {
                    t.atoms[1].radical = 1;
                }
                // `1,3-dimethyl dihydrogen diphosphate`: リンに 1, 3, 5, … の番号を付け、水素はエステルの後に割り当てる
                let located = sites_wanted.iter().flatten().any(|s| s.starts_with('O') && s.ends_with(|c: char| c.is_ascii_digit()));
                let (hyd, ate) = def.names[0].rsplit_once(' ').unwrap_or(("", def.names[0]));
                if let (true, Some(bridges)) = (located, crate::lexicon::ions::polyphosphate(ate)) {
                    let k = ["hydrogen", "dihydrogen", "trihydrogen", "tetrahydrogen", "pentahydrogen", "hexahydrogen", "heptahydrogen"].iter().position(|h| *h == hyd).map_or(0, |k| k + 1);
                    t = template(&format!("[O-]P(=O)([O-]){}[O-]", bridges.iter().map(|b| format!("{b}P(=O)([O-])")).collect::<String>()))?;
                    for (i, p) in (0..t.atoms.len()).filter(|&i| t.atoms[i].elem == "P").collect::<Vec<_>>().into_iter().enumerate() {
                        t.atoms[p].label = (2 * i + 1).to_string();
                    }
                    acid_h.extend(vec![None; k]);
                }
                if let (Some(cip), Some(atom)) = (stereo, ["P", "S"].iter().find_map(|e| t.atoms.iter().position(|a| a.elem == *e))) {
                    t.stereo.push(StereoDescriptor::Tetrahedral { atom, cip: *cip, mode: StereoMode::Absolute });
                }
                if let Some(c) = charge {
                    t.atoms[0].charge = *c;
                    // `lead(0)` に水素を補わない
                    t.atoms[0].bare = t.atoms.len() == 1 && !smiles_has_h(def.smiles);
                }
                let all_t: Vec<usize> = (0..t.atoms.len()).collect();
                t.annotate(span.clone(), AnnotationKind::Component, all_t, vec![]);
                if let Some(isp) = iso_span {
                    let iso_atoms: Vec<usize> = (0..t.atoms.len()).filter(|&i| t.atoms[i].isotope.is_some()).collect();
                    t.annotate(isp.clone(), AnnotationKind::Isotope, iso_atoms, vec![]);
                }
                rest.push((w, t))
            }
            WordAst::Class { .. } => return Err(BuildError::Syntax("misplaced class word".into())),
        }
    }
    // `Amino betaine`: 双性イオン (全体で中性) の O- を amino のエステルにしない (2-アミノ体の書き方)
    if yls.len() == 1 && yls[0].0.atoms.len() == 1 && yls[0].0.atoms[0].elem == "N" && rest.iter().all(|(_, t)| t.atoms.iter().map(|a| a.charge as i32).sum::<i32>() == 0 && t.atoms.iter().any(|a| a.charge > 0)) && !rest.is_empty() {
        return Err(BuildError::Semantic("ester of a zwitterion".into()));
    }
    // `N,N-dimethylsulfamoyl azide`: アジドの N に 2 つの `methylsulfamoyl` ではない
    if rest.iter().any(|(w, _)| matches!(w, WordAst::Ion { def, .. } if def.names.contains(&"azide"))) && sites_wanted.iter().any(|s| s.as_deref().is_some_and(|s| s.starts_with('N'))) {
        return Err(BuildError::Semantic("azide with an N locant".into()));
    }
    // `toluene diisocyanate`: 陽イオンがなければイソシアン酸の塩ではない (位置の分からない置換体)
    let nco = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if matches!(def.names[0], "isocyanate" | "isothiocyanate"));
    if rest.len() > 1 && rest.iter().any(|(w, _)| nco(w)) && !rest.iter().any(|(_, t)| t.atoms.iter().any(|a| a.charge > 0)) {
        return Err(BuildError::Semantic("isocyanate without a cation".into()));
    }
    for site in &acid_h {
        sites_wanted.push(site.map(str::to_string));
        yls.push((Frag::default(), span_all.clone()));
    }
    // 乗法のエステル `ethane-1,2-diyl bis(4-chlorobenzoate)`, `1,4-phenylenebis(methylene) diacetate`:
    // 多価の置換基の結合点ごとに陰イオンの写しを付ける
    if yls.len() == 1 && rest.len() == 1 && acid_h.is_empty() && sites_wanted.iter().all(Option::is_none) {
        let (cnt, _) = word_count(rest[0].0);
        reduce_linked_attach(&mut yls[0].0, cnt);
        // `carbonyl dibenzoate`, `sulfonyl diacetate`: つなぎの基の結合点は 2 つ
        let linker = words.iter().any(|w| matches!(w, WordAst::Subst(s) if s.prefixes.is_empty() && s.suffixes.is_empty() && matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "carbonyl" | "sulfonyl" | "sulfinyl" | "carbonothioyl"))));
        if let (2, true, [(a, 1)]) = (cnt, linker, &yls[0].0.attach[..]) {
            let a = *a;
            yls[0].0.attach.push((a, 1));
        }
        let k: u32 = yls[0].0.attach.iter().map(|x| x.1 as u32).sum();
        let mut neg: Vec<usize> = acid_anions(&rest[0].1);
        // `propane-1,2,3-triyl trinitrate`, `methylene dithiocyanate`: 1 価の無機の陰イオン
        let ion = matches!(rest[0].0, WordAst::Ion { charge: None, .. }) && rest[0].1.atoms.iter().map(|a| i32::from(a.charge)).sum::<i32>() == -1 && !neg.is_empty();
        if ion {
            neg.truncate(1);
        }
        if k >= 2 && cnt == k && neg.len() == 1 && (ion || matches!(rest[0].0, WordAst::Subst(_))) {
            let (mut f, _) = yls.pop().unwrap_or_default();
            let (_, mut t) = rest.pop().unwrap_or_else(|| unreachable!());
            t.atoms[neg[0]].charge += 1;
            t.attach = vec![(neg[0], 1)];
            let pts: Vec<usize> = std::mem::take(&mut f.attach).into_iter().flat_map(|(a, o)| std::iter::repeat_n(a, o as usize)).collect();
            for p in pts {
                f.attach_sub(p, &t)?;
            }
            out.push(piece(finish(f, &span_all, ctx)?, 1, false));
            return Ok(out);
        }
    }
    if !yls.is_empty() {
        // 置換基は最後の陰イオンの負電荷の原子に結合する。ただし陽イオンの基
        // (`(1-methylpyridin-1-ium-4-yl) N,N-dimethylcarbamate iodide`) の後ろの単原子の陰イオンは対イオン
        // `butyl 1-[...]pyridin-1-ium-3-carboxylate bromide`, `methyl N-(...)carbamate iodide`: 置換基は
        // 前のエステルの陰イオンに付け、最後のハロゲン化物は対イオン (OPSIN・PubChem と同じ)
        // `[2-(4,6-diphenylpyrylium-2-yl)phenyl] benzoate perchlorate`: 陽イオンを持つエステルの後の無機の
        // 対イオン (perchlorate, tetrafluoroborate) も同じ
        let counter_ion = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if matches!(def.names[0], "perchlorate" | "tetrafluoroborate" | "hexafluorophosphate" | "hexafluoroantimonate" | "tetraphenylborate" | "nitrate"));
        // (ニトロ基・N-オキシドのように負電荷の原子と隣り合う正電荷は数えない)
        let cationic = |f: &Frag| {
            (0..f.atoms.len()).any(|i| f.atoms[i].charge > 0 && !(f.atoms[i].elem == "N" && f.atoms.iter().filter(|b| b.charge < 0).count() >= 2) && !f.neighbors(i).iter().any(|&x| f.atoms[x].charge < 0))
        };
        // `methyl 4-aminobenzoate formate`, `ethyl ...-carboxylate trifluoroacetate`: 最後の酸付加の語は対の酸
        // (置換基は隣の陰イオン = エステルの語に付く)
        let acid_addition = |w: &WordAst| match w {
            WordAst::Ion { def, .. } => matches!(def.names[0], "formate" | "acetate" | "trifluoroacetate" | "oxalate"),
            // `trifluoroacetate` (acetate の置換体)
            WordAst::Subst(s) => s.suffixes.is_empty() && matches!(&s.parent.kind, ParentKind::Acid(a, _) if matches!(a.ate, "formate" | "acetate" | "oxalate")) && s.prefixes.iter().all(|p| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "fluoro"))),
            _ => false,
        };
        // `ethyl 4-aminobenzoate methanesulfonate`, `... benzoate 4-methylbenzenesulfonate`: 最後のスルホナート
        // (O- 1 つが S(=O)2 に付いた炭素の酸) も対の酸
        let sulfonate = |f: &Frag| {
            let neg: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.atoms[a].charge != 0).collect();
            matches!(neg.as_slice(), [o] if f.atoms[*o].elem == "O" && f.atoms[*o].charge == -1 && {
                let nb = f.neighbors(*o);
                matches!(nb.as_slice(), [sx] if f.atoms[*sx].elem == "S" && f.neighbors(*sx).iter().filter(|&&x| f.atoms[x].elem == "O" && f.bond_order(*sx, x) == 2).count() == 2 && f.neighbors(*sx).iter().any(|&x| f.atoms[x].elem == "C"))
            })
        };
        let acid_tail = rest.len() >= 2 && yls.len() == 1 && rest.last().is_some_and(|(w, f)| acid_addition(w) || sulfonate(f));
        let acid_neutral = acid_tail && !rest.iter().any(|(_, f)| cationic(f)) && !yls.iter().any(|(f, _)| cationic(f));
        let last_counter = rest.last().is_some_and(|(w, f)| f.atoms.len() == 1 && matches!(w, WordAst::Ion { .. }))
            || acid_tail
            || rest.last().is_some_and(|(w, _)| counter_ion(w)) && (rest[..rest.len() - 1].iter().any(|(_, f)| cationic(f)) || yls.iter().any(|(f, _)| cationic(f)));
        if rest.len() >= 2 && last_counter {
            if let Some(k) = (0..rest.len() - 1).rev().chain(std::iter::once(rest.len() - 1)).find(|&k| rest[k].1.atoms.len() > 1 && rest[k].1.atoms.iter().filter(|a| a.charge < 0).count() >= yls.len()) {
                let t = rest.remove(k);
                rest.push(t);
            }
            // 陽イオンのない塩基 (アミノ基のエステル) に付いた酸付加の語は中性の酸 (PubChem の構造も)
            if acid_neutral {
                let n = rest.len();
                for (w, f) in rest[..n - 1].iter_mut() {
                    if acid_addition(w) || sulfonate(f) {
                        for a in f.atoms.iter_mut().filter(|a| a.charge < 0) {
                            a.charge = 0;
                        }
                    }
                }
            }
        }
        // 置換基の名前だけの成分はラジカル: `(2,2,6,6-tetramethylpiperidin-1-yl)oxidanyl`, `propan-2-yl`
        // (`9,9'-bifluorenylidene` は環集合の二重結合で、位置のない環の ylidene はカルベンと読まない)
        let yl_word = matches!(words[..], [WordAst::Subst(s)] if s.suffixes.last().is_none_or(|x| x.def.attach_order.is_some_and(|o| o == 1 || !x.locants.is_empty())))
            || yls.len() == 1 && yls[0].0.attach.iter().all(|t| !yls[0].0.atoms[t.0].mancude);
        if RADICALS.with(|c| c.get()) && yl_word && rest.is_empty() && yls.len() == 1 && acid_h.is_empty() && sites_wanted.iter().all(Option::is_none) && out.is_empty() && (one_centre(&yls[0].0) || many_centres(words[0], &yls[0].0)) {
            let (mut f, _) = yls.remove(0);
            for (a, o) in std::mem::take(&mut f.attach) {
                f.atoms[a].radical += o;
            }
            out.push(piece(finish(f, &span_all, ctx)?, 1, false));
            return Ok(out);
        }
        let Some((target_w, mut target)) = rest.pop() else {
            return Err(BuildError::Semantic("substituent without parent".into()));
        };
        let mut neg: Vec<usize> = acid_anions(&target);
        if neg.len() < yls.len() {
            neg = (0..target.atoms.len()).filter(|&i| target.atoms[i].charge < 0).collect();
        }
        // `methyl …-1,4,2-oxazaborol-4-ium-2-uide-3-carboxylate`: ウイドのホウ素でなくカルボキシラートの O に
        if neg.iter().filter(|&&i| target.atoms[i].elem != "B").count() >= yls.len() {
            neg.retain(|&i| target.atoms[i].elem != "B");
        }
        if neg.len() < yls.len() {
            return Err(BuildError::Semantic("not enough anionic sites for substituents".into()));
        }
        // `methylene trimethylammonium chloride`: 塩化物イオンのハロゲンに二重結合の基は付かない
        if target.atoms.len() == 1 && matches!(target.atoms[0].elem.as_str(), "F" | "Cl" | "Br" | "I") && yls.iter().any(|(f, _)| f.attach.iter().any(|t| t.1 > 1)) {
            return Err(BuildError::Semantic("ylidene group on a halide ion".into()));
        }
        if let WordAst::Ion { def, .. } = target_w {
            if def.kind == (IonKind::Anion { covalent: true }) {
                let name = def.names[0];
                ctx.feature(
                    FeatureKind::FunctionalClass(name.to_string()),
                    span_all.clone(),
                    if matches!(name, "chloride" | "bromide" | "iodide" | "fluoride") && yls.iter().all(|(f, _)| f.attach.len() == 1) {
                        // アシル基の酸ハロゲン化物はどの方言でも使う。アルキルの
                        // `methyl chloride` は旧式の官能種類名。
                        DialectSet::ALL
                    } else {
                        DialectSet::ALL
                    },
                    "covalent functional class name",
                );
            }
        }
        let mut free: Vec<usize> = neg.clone();
        let mut order: Vec<usize> = Vec::new();
        for (want, (yl, _)) in sites_wanted.iter().zip(&yls) {
            // `O-ethyl ethanethioate`: 陰イオン C(=O)[S-] を C(=S)[O-] にして O に付ける
            if let Some(l) = want {
                let base = l.trim_end_matches('\'');
                if matches!(base, "O" | "S" | "Se") && !free.iter().any(|&i| target.atoms[i].elem == base) {
                    let swap = free.iter().enumerate().find_map(|(k, &i)| {
                        let c = *target.neighbors(i).first()?;
                        let x = target.neighbors(c).into_iter().find(|&x| x != i && target.atoms[x].elem == base && target.atoms[x].charge == 0 && target.bond_order(c, x) == 2)?;
                        Some((k, i, c, x))
                    });
                    if let Some((k, i, c, x)) = swap {
                        let bi = target.bond_index(c, i).unwrap_or(0);
                        let bx = target.bond_index(c, x).unwrap_or(0);
                        target.bonds[bi].order = 2;
                        target.bonds[bx].order = 1;
                        target.atoms[i].charge = 0;
                        target.atoms[x].charge = -1;
                        free[k] = x;
                    }
                }
            }
            let pick = match want {
                Some(l) => {
                    let base = l.trim_end_matches('\'');
                    // `1-ethyl 6-methyl hexanedioate`, `6-O-tert-butyl` (= O6): 6 位の炭素の O
                    let pos = l.trim_start_matches(|c: char| c.is_ascii_alphabetic());
                    let el = &l[..l.len() - pos.len()];
                    let near = |i: usize| {
                        let hit = |m: usize| target.atoms[m].scope == 0 && target.atoms[m].label == pos;
                        target.neighbors(i).into_iter().any(|m| hit(m) || target.neighbors(m).into_iter().any(|k| k != i && hit(k)))
                    };
                    free.iter()
                        .position(|&i| target.atoms[i].label == *l && target.atoms[i].scope == 0)
                        .or_else(|| {
                            (!pos.is_empty() && pos.starts_with(|c: char| c.is_ascii_digit()))
                                .then(|| free.iter().position(|&i| (el.is_empty() || target.atoms[i].elem == el) && near(i)))
                                .flatten()
                        })
                        .or_else(|| free.iter().position(|&i| target.atoms[i].elem == base))
                        .ok_or_else(|| BuildError::Locant(format!("no position {l}")))?
                }
                // `disodium dihydrogen (hydroxymethylene)bis(phosphonate)`: 酸の水素はリンごとに 1 つずつ
                None if yl.atoms.is_empty() => {
                    let centre = |i: usize| target.neighbors(i).first().copied().filter(|&c| target.atoms[c].elem == "P");
                    let left = |i: usize| centre(i).map_or(0, |c| free.iter().filter(|&&j| centre(j) == Some(c)).count());
                    let most = free.iter().map(|&i| left(i)).max().unwrap_or(0);
                    if free.first().is_some_and(|&i| centre(i).is_some()) { free.iter().position(|&i| left(i) == most).unwrap_or(0) } else { 0 }
                }
                None => 0,
            };
            order.push(free.remove(pick));
        }
        for ((yl, _), &site) in yls.iter().zip(order.iter()) {
            target.atoms[site].charge += 1;
            if yl.atoms.is_empty() {
                continue;
            }
            target.attach_sub(site, yl)?;
        }
        // `methyl isophthalate`, `isophthalic acid monomethyl ester`: 対イオンがなければ残りの酸の位置は H (OPSIN・PubChem と同じ)
        if rest.is_empty() && out.is_empty() && !free.is_empty() {
            let total: i32 = target.atoms.iter().map(|a| a.charge as i32).sum();
            // カルボン酸 C(=O)[O-] だけ (炭酸・硫酸・リン酸のモノエステルは PubChem では陰イオンのまま)
            let carboxylate = |i: usize| {
                target.atoms[i].elem == "O"
                    && target.neighbors(i).first().is_some_and(|&c| {
                        target.atoms[c].elem == "C"
                            && target.neighbors(c).iter().filter(|&&x| target.atoms[x].elem == "O").count() == 2
                            && target.neighbors(c).iter().any(|&x| target.atoms[x].elem == "O" && target.bond_order(c, x) == 2)
                    })
            };
            if total == -(free.len() as i32) && free.iter().all(|&i| carboxylate(i)) {
                for &i in &free {
                    target.atoms[i].charge += 1;
                }
            }
        }
        let comp = finish(target, &span_all, ctx)?;
        out.push(piece(comp, 1, false));
        for (w, f) in rest {
            let (count, explicit) = word_count(w);
            out.push(piece(finish(f, &span_of(w), ctx)?, count, explicit));
        }
        return Ok(out);
    }
    for (w, f) in rest {
        let (count, explicit) = word_count(w);
        out.push(piece(finish(f, &span_of(w), ctx)?, count, explicit));
    }
    Ok(out)
}

/// ロカントも倍数もない同じ接頭語が続く解釈 (`methoxymethoxyethane` を
/// methoxy + methoxy と読むもの) は採らない。
fn reject_duplicate_prefixes(s: &SubstAst) -> R<()> {
    let key = |p: &PrefixAst| match &p.body {
        PrefixBody::Subst(x) if p.locants.is_empty() && p.mult == 1 && x.prefixes.is_empty() => {
            // (`[(2R)-butan-2-yl][(2S)-butan-2-yl]` は別の基)
            let stereo: Vec<(Option<&str>, &str)> = x.stereo.iter().map(|d| (d.locant.as_ref().map(|l| l.text.as_str()), d.desc.as_str())).collect();
            Some(format!("{stereo:?}{:?}{:?}{:?}", x.parent.kind, x.parent.unsat, x.suffixes.iter().map(|s| (s.def.names, s.locants.iter().map(|l| l.text.as_str()).collect::<Vec<_>>())).collect::<Vec<_>>()))
        }
        _ => None,
    };
    for (i, w) in s.prefixes.windows(2).enumerate() {
        // PubChem の `...methyl-methylamino` (ハイフンで区切った別の接頭語) は対象外
        if w[1].span.start > w[0].span.end {
            continue;
        }
        // `2-ethoxyethyl(ethyl)carbamoyl`: 前のロカント付きの接頭語と入れ子になりうる
        if i > 0 && !s.prefixes[i - 1].locants.is_empty() && s.prefixes[i - 1].span.end == w[0].span.start {
            continue;
        }
        // `2-pyridylmethyl(methyl)amino`: 括弧で囲んだ後ろの接頭語 (span が長い) は別の基とはっきりしている
        if w[1].span.len() != w[0].span.len() {
            continue;
        }
        if let (Some(a), Some(b)) = (key(&w[0]), key(&w[1])) {
            if a == b {
                return Err(BuildError::Semantic("repeated identical prefix".into()));
            }
        }
    }
    for p in &s.prefixes {
        if let PrefixBody::Subst(x) = &p.body {
            reject_duplicate_prefixes(x)?;
        }
    }
    Ok(())
}

/// 酸の陰イオンの原子。ニトロ基・アジド基のように陽電荷の原子の隣の負電荷は数えない
/// (`ethane-1,2-diyl bis(4-nitrobenzoate)`)。
fn acid_anions(f: &Frag) -> Vec<usize> {
    let mut v: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].charge < 0 && !f.neighbors(i).into_iter().any(|x| f.atoms[x].charge > 0)).collect();
    // `methyl ferrocenecarboxylate`: シクロペンタジエニドの炭素でなく酸の酸素
    if v.iter().any(|&i| f.atoms[i].elem != "C") {
        v.retain(|&i| f.atoms[i].elem != "C");
    }
    // `methyl piperidin-1-ide-4-carboxylate`: アミドの N でなく酸の酸素
    if v.iter().any(|&i| matches!(f.atoms[i].elem.as_str(), "O" | "S" | "Se" | "Te")) {
        v.retain(|&i| f.atoms[i].elem != "N");
    }
    v
}

fn word_count(w: &WordAst) -> (u32, bool) {
    match w {
        WordAst::Subst(s) => (s.word_mult, s.word_mult > 1),
        WordAst::Ion { mult, .. } | WordAst::Class { mult, .. } => (*mult, *mult > 1),
    }
}

fn span_of(w: &WordAst) -> Span {
    match w {
        WordAst::Subst(s) => s.span.clone(),
        WordAst::Ion { span, .. } | WordAst::Class { span, .. } => span.clone(),
    }
}

/// `2,2',4-trichlorodiphenyl`: 語の倍数 2 の置換基の接頭語を、プライムのないロカントの組 (1 つ目)
/// とプライムのロカントの組 (2 つ目) に分ける。
fn split_primed_pair(s: &SubstAst) -> Option<(SubstAst, SubstAst)> {
    // `3-bromodiphenyl ether`: プライムがなくても、語の倍数より前に書いた接頭語 (語の頭から始まる) は 1 つ目の基だけ
    let before_mult = s.prefixes.first().is_some_and(|p| p.span.start == s.span.start && !p.locants.is_empty());
    if s.word_mult != 2 || !(before_mult || s.prefixes.iter().any(|p| p.locants.iter().any(|l| l.text.ends_with('\'')))) {
        return None;
    }
    let mut a = s.clone();
    let mut b = s.clone();
    a.word_mult = 1;
    b.word_mult = 1;
    a.prefixes.clear();
    b.prefixes.clear();
    for p in &s.prefixes {
        if p.locants.is_empty() || p.locants.len() != p.mult as usize {
            return None;
        }
        let (pr, un): (Vec<Locant>, Vec<Locant>) = p.locants.iter().cloned().partition(|l| l.text.ends_with('\''));
        for (dst, mut ls) in [(&mut a, un), (&mut b, pr)] {
            if ls.is_empty() {
                continue;
            }
            for l in ls.iter_mut() {
                l.text = l.text.trim_end_matches('\'').to_string();
            }
            let mut q = p.clone();
            q.mult = ls.len() as u32;
            if q.mult == 1 {
                q.mult_form = MultForm::None;
            } else if q.mult_form == MultForm::None {
                q.mult_form = MultForm::Basic;
            }
            q.locants = ls;
            dst.prefixes.push(q);
        }
    }
    Some((a, b))
}

fn remove_atom(f: &mut Frag, i: usize) {
    f.remove_atom(i);
}

// ----------------------------------------------------------------------
// 置換命名
// ----------------------------------------------------------------------

/// ロカントの並び順のキー (数字, 文字, プライム数)。元素ロカントは数字の後。
fn label_key(l: &str) -> (u32, String) {
    let digits: String = l.chars().take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        (10_000, l.to_string())
    } else {
        (digits.parse().unwrap_or(9_999), l[digits.len()..].to_string())
    }
}

/// 既定位置の候補の順 (主母体のロカント順 → ロカントのない主母体原子)。
fn default_order(f: &Frag) -> Vec<usize> {
    let mut lab: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && !f.atoms[i].label.is_empty()).collect();
    // ' のない番号を先に (`nitrosoantipyrine` は 4 位。フェニルの 2' でなく)
    // `phenylphosphonic diamide` は P に
    lab.sort_by_key(|&i| (f.atoms[i].label != "P", f.atoms[i].label.contains('\''), label_key(&f.atoms[i].label)));
    lab.extend((0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].label.is_empty()));
    lab
}

fn atom_at(f: &Frag, l: &Locant) -> R<usize> {
    let t = l.text.split('(').next().unwrap_or("");
    f.find_label(t)
        .or_else(|| element_locant_alias(f, t))
        .or_else(|| {
            // PubChem `3-N'-phenyl-...-spirobi[fluorene]-3,3'-diamine`: N'3 は 3' の位置のアミンの N (N3')
            let (el, rest) = t.split_at(t.find('\'')?);
            let num = rest.strip_prefix('\'')?;
            (!el.is_empty() && el.chars().all(|c| c.is_ascii_uppercase()) && !num.is_empty() && num.chars().all(|c| c.is_ascii_digit()))
                .then(|| {
                    let alt = format!("{el}{num}'");
                    f.find_label(&alt).or_else(|| element_locant_alias(f, &alt))
                })
                .flatten()
        })
        .or_else(|| {
            // `N,N-dimethylammonium`, `N,N,N-trimethylazanium`, `P-methylphosphonium`: 単核の陽イオンの母体
            let mut own = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0);
            match (own.next(), own.next()) {
                (Some(a), None) if f.atoms[a].elem == t && f.atoms[a].charge > 0 && f.attach.is_empty() => Some(a),
                _ => None,
            }
        })
        .or_else(|| {
            // ロカントのない基 (`N-methyl-S-phenylsulfonimidoyl`): 元素記号のロカントは、母体にその元素の
            // 原子が 1 つだけで、どの原子にも番号がなければその原子
            if !matches!(t, "N" | "S" | "O" | "P" | "Se")
                || f.atoms.iter().any(|a| a.scope == 0 && !a.label.is_empty())
                || f.atoms.iter().filter(|a| a.scope == 0).count() < 3
            {
                return None;
            }
            let mut it = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == t);
            match (it.next(), it.next()) {
                (Some(a), None) => Some(a),
                _ => None,
            }
        })
        .or_else(|| {
            // PubChem `3-methylacetophenone`, `4-bromophenacyl` (= 3', 4'): ' を付ければ当てはまる番号
            let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
            // ' を外す向き (`4-(3'-isopropyl-4'-methoxyphenoxy)`) は置換基の中だけ。母体では
            // `3'-...-biphenyl-3-yl...benzene` の 3' が母体の 3 に付いてしまう
            if digits(t) {
                f.find_label(&format!("{t}'"))
            } else if !f.attach.is_empty() {
                t.strip_suffix('\'').filter(|x| digits(x)).and_then(|x| f.find_label(x))
            } else {
                None
            }
        })
        .or_else(|| {
            // `2''-sulfamoylbiphenyl-4-yl` (PubChem の名前の文字化け): '' のつく番号のない母体では ' と読む
            let base = t.trim_end_matches('\'');
            if t.len() - base.len() < 2 || base.is_empty() || !base.chars().all(|c| c.is_ascii_digit()) || f.atoms.iter().any(|a| a.label.ends_with("''")) {
                return None;
            }
            f.find_label(&format!("{base}'"))
        })
        .or_else(|| {
            // `beta-hydroxyethyl`, `bis(beta-chloroethyl)`: 1 位で付く鎖の基では α = 1, β = 2, ...
            let n = ["alpha", "beta", "gamma", "delta", "epsilon"].iter().position(|g| *g == t)? + 1;
            if f.atoms.iter().any(|a| a.scope == 0 && ["alpha", "beta", "gamma", "delta", "epsilon"].contains(&a.label.as_str())) {
                return None;
            }
            let one = f.find_label("1")?;
            // カルボン酸とアシル基 (`beta-methyllysyl`, `gamma-chlorolysine`) では C2 が α
            let acyl = f.neighbors(one).iter().any(|&o| f.atoms[o].elem == "O" && f.bond_order(one, o) == 2);
            // `beta-methoxyethoxy`: 酸素などで付く鎖の基も
            let linked = f.attach.iter().any(|x| x.0 == one || f.atoms[x.0].scope == 0 && matches!(f.atoms[x.0].elem.as_str(), "O" | "S" | "N" | "Se") && f.atoms[x.0].label.is_empty() && f.neighbors(x.0).contains(&one));
            if !acyl && !linked || f.atoms[one].elem != "C" {
                return None;
            }
            f.find_label(&(n + acyl as usize).to_string()).filter(|&a| f.atoms[a].elem == "C")
        })
        .or_else(|| {
            // `omega-(3-indolyl)undecanoic acid`, `omega-cyclohexyloctyl`: 鎖の末端の炭素
            if t != "omega" {
                return None;
            }
            let mut n = 0;
            let mut last = None;
            while let Some(a) = f.find_label(&(n + 1).to_string()) {
                if f.atoms[a].elem != "C" || last.is_some_and(|l| !f.neighbors(l).contains(&a)) {
                    return None;
                }
                last = Some(a);
                n += 1;
            }
            let end = last.filter(|_| n > 2)?;
            // 環でない
            (f.neighbors(end).iter().filter(|&&x| f.atoms[x].scope == 0).count() == 1).then_some(end)
        })
        .or_else(|| {
            // `N3-methylthymine`, `3-N-(7-bromoheptyl)thymine`: 環の 3 位そのものが N
            let x = t.strip_prefix('N').filter(|x| x.starts_with(|c: char| c.is_ascii_digit()))?;
            f.find_label(x).filter(|&a| f.atoms[a].elem == "N")
        })
        .or_else(|| {
            // CAS の `2'-C-methyl` (糖の炭素)
            let x = t.strip_prefix('C').filter(|x| x.starts_with(|c: char| c.is_ascii_digit()))?;
            f.find_label(x).filter(|&a| f.atoms[a].elem == "C")
        })
        .or_else(|| {
            // `N'1,N'2-...ethanediimidamide` (`1-N',2-N'-`): 主鎖の k 位の炭素に付いた接尾語の N のうちプライムの付いた方
            let r = t.strip_prefix('N')?;
            let np = r.len() - r.trim_start_matches('\'').len();
            let k = &r[np..];
            if np == 0 || k.is_empty() || !k.bytes().all(|c| c.is_ascii_digit()) {
                return None;
            }
            let mut c = f.find_label(k)?;
            // `N'1,N'4-...benzene-1,4-dicarboximidamide`: k 位に付いた接尾語の炭素
            // (`N'1,N'2-…ethanedihydrazonamide`, `N'1,N'4-…dicarboximidohydrazide`: N の先の N も)
            let own = |i: usize| f.atoms[i].scope == 0 && f.atoms[i].elem == "N" && f.atoms[i].label.starts_with('N') && f.atoms[i].label[1..].bytes().all(|b| b == b'\'');
            let group = |a: usize| -> Vec<usize> {
                let mut v: Vec<usize> = Vec::new();
                for i in f.neighbors(a).into_iter().filter(|&i| f.atoms[i].elem == "N") {
                    v.extend(std::iter::once(i).chain(f.neighbors(i).into_iter().filter(|&j| j != a)).filter(|&j| own(j)));
                }
                v
            };
            let amidine = |a: usize| group(a).len() >= 2;
            if !amidine(c) {
                let mut it = f.neighbors(c).into_iter().filter(|&a| f.atoms[a].elem == "C" && amidine(a));
                if let (Some(a), None) = (it.next(), it.next()) {
                    c = a;
                }
            }
            let primes = |l: &str| l.len() - l.trim_end_matches('\'').len();
            let mut ns: Vec<(usize, usize)> = group(c)
                .into_iter()
                .map(|i| (primes(&f.atoms[i].label), i))
                .collect();
            ns.sort();
            ns.get(np).map(|x| x.1)
        })
        .or_else(|| {
            // `N''-(2-nitrophenyl)…propanehydrazonamide`: 置換できない =N- も数えた書き方 (= N')
            let a = f.find_label(t.strip_suffix('\'').filter(|x| matches!(*x, "N'" | "N''"))?)?;
            f.neighbors(a).into_iter().any(|i| f.atoms[i].elem == "N" && f.atoms[i].label.is_empty() && f.neighbors(i).len() == 2).then_some(a)
        })
        .or_else(|| {
            // `N1-..., N2-...oxalamide` = N, N'
            let n: usize = t.strip_prefix('N')?.parse().ok()?;
            (1..=3).contains(&n).then(|| f.find_label(&format!("N{}", "'".repeat(n - 1)))).flatten()
        })
        .or_else(|| {
            // `O-methylisourea`, `S-methylisothiourea`, `N-methylisatoic anhydride`: 母体にその元素の原子が 1 つだけ
            if !matches!(t, "O" | "S" | "Se" | "N") {
                return None;
            }
            let mut it = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == t && !f.atoms[i].label.is_empty());
            let i = it.next()?;
            it.next().is_none().then_some(i)
        })
        .or_else(|| {
            // `N-trityltetrazol-5-yl`, `N-formylpiperazino`, `N-nitroacetylpyrazole`: 母体の環の N が複数なら
            // H の付ける最小番号の N (OPSIN と同じ)
            // 置換基の中だけ (母体では N- の接頭語は後から付く接尾語の N のものかもしれない)
            if t != "N" || f.attach.is_empty() || f.atoms.iter().any(|a| a.elem == "N" && a.label.starts_with('N')) {
                return None;
            }
            (0..f.atoms.len())
                .filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.free_valence(i) >= 1)
                .filter_map(|i| f.atoms[i].label.parse::<u32>().ok().map(|k| (k, i)))
                .min()
                .map(|(_, i)| i)
        })
        .or_else(|| {
            // `N,O-diacetylethanolamine` (= 2-hydroxyethylamine): 接頭語の hydroxy の O がただ 1 つ
            // (`ethyl 4-amino-N-methylbenzoate`: 接頭語の amino の N には基の中のラベルがある。母体のラベルだけを見る)
            if !matches!(t, "O" | "S" | "N") || f.atoms.iter().any(|a| a.elem == t && !a.label.is_empty() && (t != "N" || a.scope == 0))
                // (`5-(4'-aminomethylphenyl)-N-methyltetrazole` の N は環の N)
                || t == "N" && f.attach.is_empty() && f.atoms.iter().any(|a| a.scope == 0 && a.elem == "N" && a.mancude)
            {
                return None;
            }
            let mut it = (0..f.atoms.len()).filter(|&i| f.atoms[i].elem == t && f.atoms[i].charge == 0 && f.neighbors(i).len() == 1 && f.free_valence(i) >= 1);
            if let Some(i) = it.next() {
                return it.next().is_none().then_some(i);
            }
            // `N-benzyl-2-(ethylamino)ethanol`: 第二級アミンの N がただ 1 つ
            let mut it = (0..f.atoms.len()).filter(|&i| {
                t == "N" && f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && !f.atoms[i].mancude && f.neighbors(i).len() == 2 && f.free_valence(i) == 1 && f.neighbors(i).iter().all(|&x| f.atoms[x].elem == "C")
            });
            let i = it.next()?;
            it.next().is_none().then_some(i)
        })
        .or_else(|| {
            // `2,2'-bipyridine N,N'-dioxide`: プライムの数で環集合の成分を選び、その中の唯一の N
            let el = t.trim_end_matches('\'');
            let k = t.len() - el.len();
            if !matches!(el, "N" | "O" | "S") {
                return None;
            }
            let primes = |l: &str| l.len() - l.trim_end_matches('\'').len();
            let mut it = (0..f.atoms.len()).filter(|&i| {
                let a = &f.atoms[i];
                a.scope == 0 && a.elem == el && a.label.starts_with(|c: char| c.is_ascii_digit()) && primes(&a.label) == k
            });
            let i = it.next()?;
            it.next().is_none().then_some(i)
        })
        .or_else(|| {
            // `1,2-diethylhydrazino`: ヒドラジンの N, N' は 1, 2 とも書く
            let want = match t {
                "1" => "N",
                "2" => "N'",
                _ => return None,
            };
            let n1 = f.find_label("N")?;
            let n2 = f.find_label("N'")?;
            (f.atoms[n1].elem == "N" && f.atoms[n2].elem == "N" && f.bond_order(n1, n2) == 1).then(|| f.find_label(want)).flatten()
        })
        .or_else(|| {
            // `3-phenylureido`, `1-methyl-3-pentylureido`: 尿素の N, N' は 1, 3 とも書く
            let want = match t {
                "1" => "N",
                "3" => "N'",
                _ => return None,
            };
            let n1 = f.find_label("N")?;
            let n2 = f.find_label("N'")?;
            let urea = f.atoms[n1].elem == "N"
                && f.atoms[n2].elem == "N"
                && (0..f.atoms.len()).any(|c| f.atoms[c].elem == "C" && f.bond_order(n1, c) == 1 && f.bond_order(n2, c) == 1);
            urea.then(|| f.find_label(want)).flatten()
        })
        .or_else(|| {
            // CAS `1,1,1-trimethylsilanamine`: 単核の母体の原子は 1
            if t != "1" {
                return None;
            }
            let mut it = f.atoms.iter().enumerate().filter(|(_, a)| a.scope == 0 && (a.label.is_empty() || a.label == "-") && !matches!(a.elem.as_str(), "O" | "S"));
            let (i, _) = it.next()?;
            // 接尾語の原子 (silanamine の N、`1,1-dimethylsilanediol` の O) があるときだけ。`1-iodosulfanyl` の 1 は環のもの
            let suffixed = f.atoms.iter().any(|a| a.scope == 0 && a.label.starts_with('N'))
                // (silyl などの基 (結合点のあるもの) では使わない: `1-(...)oxysilylbut-2-en-1-one` の 1 は butenone の)
                || matches!(f.atoms[i].elem.as_str(), "Si" | "Ge" | "Sn") && (f.attach.is_empty() || SI_GROUP_ONE.with(|c| c.get()));
            (it.next().is_none() && suffixed).then_some(i)
        })
        .or_else(|| {
            // `S,S-diethyl-N-phenyl-lambda4-sulfanimine`: λ 標記の単核の母体の原子
            let mut it = f.atoms.iter().enumerate().filter(|(_, a)| a.scope == 0 && (a.label.is_empty() || a.label == "-") && a.lambda.is_some() && a.elem == t);
            let (i, _) = it.next()?;
            (matches!(t, "S" | "Se" | "Te" | "P") && it.next().is_none() && f.atoms.iter().any(|a| a.scope == 0 && a.label.starts_with('N'))).then_some(i)
        })
        .ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))
}

/// `N2` (2 位に付いた N) を、ラベルが N, N' などの原子から探す。
fn element_locant_alias(f: &Frag, t: &str) -> Option<usize> {
    let el_len = t.find(|c: char| c.is_ascii_digit())?;
    let (el, pos) = t.split_at(el_len);
    // `N'1`: 1 位の hydrazide の N' (N の先の N)
    let primed = el.ends_with('\'');
    let primes = el.len() - el.trim_end_matches('\'').len();
    let el = el.trim_end_matches('\'');
    if el.is_empty() || !el.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let host = f.find_label(pos)?;
    // 接尾語 -ol の O (ロカントなし) も: `O3-methylestradiol`, `3-O-acetyl...-3-ol`
    let hit = |b: usize| {
        f.atoms[b].elem == el
            && (f.atoms[b].scope == 0 && f.atoms[b].label.trim_end_matches('\'') == el
                || el == "O" && !primed && f.atoms[b].label.is_empty() && f.neighbors(b).len() == 1 && f.bond_order(host, b) == 1)
    };
    // 直接 (アミン) か、1 原子おいて (カルボキサミド) 付いたもの
    let n1 = f.neighbors(host);
    // `ethene-1,1-diamine` の `1-N'`: 同じ原子に N と N' が直接付く
    let exact = if primed { format!("{el}'") } else { el.to_string() };
    let gem: Vec<usize> = n1.iter().copied().filter(|&b| f.atoms[b].scope == 0 && f.atoms[b].elem == el && f.atoms[b].label.trim_end_matches('\'') == el).collect();
    if gem.len() >= 2 {
        // `hexane-2,3,3-triamine` の `N3,N'3`: ラベルは N' と N''。3 位の中の順で選ぶ
        let mut v = gem.clone();
        v.sort_by_key(|&b| f.atoms[b].label.len());
        // (`ethane-1,1,1,2-tetramine` の `N''1` は 3 つめ)
        if let Some(&b) = v.get(primes) {
            return Some(b);
        }
    }
    // `cyclopropane-1,1-dicarboxamide` の `1-N'`: 同じ原子の 2 つのカルボキサミドの N と N'
    let gem2: Vec<usize> = n1
        .iter()
        .filter(|&&m| f.atoms[m].label.is_empty() || f.atoms[m].scope != 0)
        .flat_map(|&m| f.neighbors(m))
        .filter(|&b| b != host && f.atoms[b].scope == 0 && f.atoms[b].elem == el && f.atoms[b].label.trim_end_matches('\'') == el)
        .collect();
    if gem2.len() >= 2 {
        if let Some(&b) = gem2.iter().find(|&&b| f.atoms[b].label == exact && primes < 2) {
            return Some(b);
        }
        // `pyrrolidine-2,2,5,5-tetracarboxamide` の `N5,N'5`: ラベルのプライムは 2 つと 3 つ。5 位の中の順で選ぶ
        let mut v = gem2.clone();
        v.sort_by_key(|&b| f.atoms[b].label.len());
        if let Some(&b) = v.get(primes) {
            return Some(b);
        }
    }
    let n = n1.iter().copied().find(|&b| hit(b)).or_else(|| {
        n1.iter().filter(|&&m| f.atoms[m].label.is_empty() || f.atoms[m].scope != 0).flat_map(|&m| f.neighbors(m)).find(|&b| b != host && hit(b))
    })?;
    if !primed {
        return Some(n);
    }
    f.neighbors(n).into_iter().find(|&b| b != host && hit(b))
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

/// scope 0 の原子からの距離がいちばん小さい候補 (ただ 1 つのときだけ)。
fn nearest_unique(f: &Frag, cands: &[usize]) -> Option<usize> {
    let mut dist: Vec<usize> = f.atoms.iter().map(|a| if a.scope == 0 { 0 } else { usize::MAX }).collect();
    let mut q: std::collections::VecDeque<usize> = (0..f.atoms.len()).filter(|&i| dist[i] == 0).collect();
    while let Some(a) = q.pop_front() {
        for n in f.neighbors(a) {
            if dist[n] == usize::MAX {
                dist[n] = dist[a] + 1;
                q.push_back(n);
            }
        }
    }
    let best = cands.iter().map(|&c| dist[c]).min()?;
    let mut it = cands.iter().filter(|&&c| dist[c] == best);
    match (it.next(), it.next()) {
        (Some(&c), None) if best != usize::MAX => Some(c),
        _ => None,
    }
}

/// 縮合原子のロカント (`4a`, `8b`, `10a'`)。
fn fusion_label(l: &str) -> bool {
    // (`3a1`, `4^1`: 内部の炭素)
    let t = l.trim_end_matches('\'').trim_start_matches(|c: char| c.is_ascii_digit());
    l.starts_with(|c: char| c.is_ascii_digit()) && t.starts_with(|c: char| c.is_ascii_lowercase() || c == '^')
}

/// 自分の位置を書いた環の yl (`indol-3-yl`)。
fn located_ring_yl(x: &SubstAst) -> bool {
    crate::parser::ring_kind(&x.parent.kind) && x.suffixes.last().is_some_and(|y| y.def.names == ["yl"] && !y.locants.is_empty())
}

/// 既定位置を 1 つ選ぶ。
/// 鎖の基 (`propyl`, `vinyl`, `allyl`) の、ロカントのない唯一の接頭語を付ける末端の原子。
fn omega_site(s: &SubstAst, sub_ast: &SubstAst, f: &Frag, need: u8) -> Option<usize> {
    // 接頭語は全部ロカントなし (`aminophenylethyl` は 2-amino-2-phenylethyl: OPSIN/PubChem と同じ)
    // `cyclohexyl-2-(4-methylphenyl)ethyl` (OPSIN/PubChem と同じ): 末端を指すロカントの接頭語は一緒に置ける
    let omega_loc = |p: &PrefixAst| matches!(s.parent.kind, ParentKind::Chain(n) if !p.locants.is_empty() && p.locants.iter().all(|l| l.text == n.to_string()));
    if s.prefixes.is_empty()
        || s.prefixes.iter().any(|p| !p.locants.is_empty() && !omega_loc(p) || !matches!(p.body, PrefixBody::Subst(_)))
        || s.prefixes.iter().all(|p| !p.locants.is_empty())
        || f.attach.len() != 1
    {
        return None;
    }
    let plain_alkyl = |x: &SubstAst| matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"];
    // (`dimethylallyl` = 3,3-dimethylallyl は OPSIN/PubChem と同じく末端に)
    // (`methylethoxy` = 1-methylethoxy (CAS の isopropoxy) も)
    let alkoxy = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "ethoxy" | "propoxy" | "butoxy"));
    if (matches!(s.parent.kind, ParentKind::Chain(_)) || alkoxy) && s.prefixes.iter().any(|p| matches!(&p.body, PrefixBody::Subst(x) if plain_alkyl(x))) {
        return None;
    }
    let chain_parent = match &s.parent.kind {
        ParentKind::Chain(n) => {
            *n >= 2 && s.parent.unsat.iter().all(|u| u.locants.is_empty()) && s.suffixes.len() == 1 && s.suffixes[0].def.names == ["yl"] && s.suffixes[0].locants.iter().all(|l| l.text == "1")
        }
        // `methoxyethoxy`, `chloroethoxy` (OPSIN と同じ): アルコキシの鎖も末端に
        ParentKind::Group(g) => matches!(g.names[0], "vinyl" | "ethenyl" | "allyl" | "propargyl" | "ethoxy" | "propoxy" | "butoxy") && s.suffixes.is_empty(),
        _ => false,
    };
    if !chain_parent {
        return None;
    }
    // アルキルを鎖に付けると長い鎖になるだけ (`methylbutyl` は OPSIN でも曖昧): 使わない (上で除いた)
    let _ = sub_ast;
    // 内側にロカントがあれば (`1-phenylmethoxyundecyl` の 1-phenyl)、それは外の鎖のものかもしれない
    // (`1H-indol-3-ylethyl`, `1,3-dihydroisoindol-2-ylethyl`: 指示水素とヒドロの番号は環のもの)
    // (`1-methylindol-3-ylethyl`, `1-benzylpiperidin-4-ylcarbonylethyl`: 位置付きの環の yl の中の番号も環のもの)
    // (`[(1-allylbenzimidazol-2-yl)ethyl]` (PubChem) は 1 位: 括弧で囲んだ環は対象にしない)
    fn has_locants(x: &SubstAst, bracketed: bool) -> bool {
        if !bracketed && located_ring_yl(x) {
            return false;
        }
        // (`1-methylindol-3-ylthio` は組み直す前は 1-methyl と indol-3-yl の並び: 環の yl より前の番号は環のもの)
        let from = x.prefixes.iter().rposition(|p| p.locants.is_empty() && !in_brackets(p) && innermost_ref(p).is_some_and(located_ring_yl)).unwrap_or(0);
        x.prefixes[from..].iter().any(|p| matches!(&p.body, PrefixBody::Subst(y) if p.locants.iter().any(|l| l.text == "1") || has_locants(y, in_brackets(p))))
    }
    fn in_brackets(p: &PrefixAst) -> bool {
        matches!(&p.body, PrefixBody::Subst(x) if x.span.end < p.span.end)
    }
    let bracketed = s.prefixes.iter().any(|p| in_brackets(p) && matches!(&p.body, PrefixBody::Subst(x) if x.span == sub_ast.span));
    if has_locants(sub_ast, bracketed) {
        return None;
    }
    // 全部の接頭語が末端に入ること (入らなければ全部を最小の位置に: `difluorodiazoethyl` = 2-diazo-1,1-difluoroethyl)
    let total: u32 = s
        .prefixes
        .iter()
        .map(|p| {
            let two = matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "oxo" | "imino" | "diazo" | "thioxo" | "hydroxyimino" | "methylidene" | "methylene" | "hydrazono" | "hydrazinylidene" | "selenoxo" | "nitrilo"))
                || x.suffixes.iter().any(|y| y.def.names.iter().any(|n| n.ends_with("ylidene"))));
            p.mult * if two { 2 } else { 1 }
        })
        .sum();
    let start = f.attach[0].0;
    let mut dist = vec![usize::MAX; f.atoms.len()];
    dist[start] = 0;
    let mut q = std::collections::VecDeque::from([start]);
    while let Some(a) = q.pop_front() {
        for n in f.neighbors(a) {
            if f.atoms[n].scope == 0 && f.atoms[n].elem == "C" && dist[n] == usize::MAX {
                dist[n] = dist[a] + 1;
                q.push_back(n);
            }
        }
    }
    let far = (0..f.atoms.len()).filter(|&a| dist[a] != usize::MAX).map(|a| dist[a]).max()?;
    if far == 0 {
        return None;
    }
    let ends: Vec<usize> = (0..f.atoms.len()).filter(|&a| dist[a] == far).collect();
    let [t] = ends.as_slice() else { return None };
    // 末端の H の数 (最初の接頭語を付ける前の数で比べる: 付けた後は need だけ見る)
    let placed = f.neighbors(*t).iter().filter(|&&n| f.atoms[n].scope != 0).count() as u32;
    (f.free_valence_strict(*t) >= need && u32::from(f.free_valence_strict(*t)) + placed >= total).then_some(*t)
}

/// 官能種類名の 1 語 `isopropylcyclohexyl` を isopropyl と cyclohexyl に分ける。
/// 接頭語がロカントも倍数もない置換基 1 つだけのとき。
fn split_two_groups(s: &SubstAst) -> Option<(SubstAst, SubstAst)> {
    if s.word_mult != 1 || s.front_locants.is_some() || s.prefixes.len() != 1 || !s.parent.unsat.iter().all(|u| u.locants.is_empty()) {
        return None;
    }
    let p = &s.prefixes[0];
    if !p.locants.is_empty() || p.mult != 1 {
        return None;
    }
    let PrefixBody::Subst(x) = &p.body else { return None };
    if !x.is_substituent() || x.suffixes.iter().any(|y| y.def.names.iter().any(|n| n.ends_with("ylidene") || n.ends_with("diyl"))) {
        return None;
    }
    // `nitrophenylbenzyl ether` は分けない (OPSIN は曖昧、PubChem は α-nitro-α-phenylbenzyl)
    if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.iter().any(|q| q.locants.is_empty()) {
        return None;
    }
    let mut b = s.clone();
    b.prefixes.clear();
    b.span = x.span.end.max(s.span.start)..s.span.end;
    Some(((**x).clone(), b))
}

fn pick_default(f: &Frag, need: u8) -> Option<usize> {
    pick_default_excluding_impl(f, need, &[])
}

/// アルデヒドの炭素 (C=O で H の残るもの): ロカントのない接頭語はここに付けない
/// (`chloroacetaldehyde` は 2-chloro。1 位に付けると酸ハロゲン化物になる)
fn is_formyl_carbon(f: &Frag, a: usize) -> bool {
    f.atoms[a].elem == "C" && f.neighbors(a).into_iter().any(|n| matches!(f.atoms[n].elem.as_str(), "O" | "S") && f.bond_index(a, n).is_some_and(|b| f.bonds[b].order == 2))
}

/// α-アミノ酸の N (`acetyl-L-alanine`, `hydroxymethylglycinate`, `nitrolysine`, `iodoalanine`):
/// 位置のない 1 価の接頭語はここに (OPSIN・PubChem と同じ)。
fn alpha_amino_n(f: &Frag, sub: &Frag, s: &SubstAst) -> Option<usize> {
    if !matches!(sub.attach.as_slice(), [(_, 1)]) {
        return None;
    }
    // α-アミノ酸の母体 (鋳型に N を持つ): `benzamide`・`benzohydrazide` の N はここでは見ない
    let acid = matches!(&s.parent.kind, ParentKind::Acid(def, _) if def.smiles.contains('N'));
    // `benzoyl-beta-alanine`: アシル基は β-アラニンでも N に (carboxy は除く)
    let beta = matches!(&s.parent.kind, ParentKind::Acid(def, _) if def.ic == "beta-alanine")
        && is_formyl_carbon(sub, sub.attach[0].0)
        && !(sub.atoms.len() == 3 && sub.atoms.iter().filter(|a| a.elem == "O").count() == 2);
    if beta {
        if let Some(n) = f.find_label("N").filter(|&n| f.atoms[n].scope == 0 && f.free_valence_strict(n) >= 1) {
            return Some(n);
        }
    }
    (0..f.atoms.len()).find(|&a| {
        let x = &f.atoms[a];
        x.scope == 0
            && x.elem == "N"
            && x.label == "N"
            && f.free_valence_strict(a) >= 1
            // (`phenylalanine`, `tyrosine`, `tryptophan`: 環の番号が残っていて α 炭素には番号がない)
            && f.neighbors(a).iter().any(|&c| f.atoms[c].scope == 0 && (f.atoms[c].label == "2" || f.atoms[c].label == "alpha" || acid && f.atoms[c].label.is_empty() && f.atoms[c].elem == "C" && !f.atoms[c].mancude && !is_formyl_carbon(f, c)))
    })
}

/// `methylanilino`: 位置のない炭素の基 1 つは結合点の N に (OPSIN・PubChem と同じ)。
/// `dimethylformamide`, `methylformamide`, `dimethylacetamide` (PubChem・OPSIN と同じ): ロカントのない
/// 置換基は amide の N に付ける。formamide では何でも、acetamide では単純なアルキル基だけ
/// (`chloroacetamide`, `phenylacetamide` は 2 位)。
fn amide_n(f: &Frag, sub: &Frag, s: &SubstAst) -> Option<usize> {
    if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "thioformamide") {
        let n = f.find_label("N")?;
        return (f.attach.is_empty() && f.free_valence_strict(n) >= 1).then_some(n);
    }
    let ParentKind::Acid(def, AcidForm::Amide) = &s.parent.kind else { return None };
    // N- の付く接頭語が別にあれば (`(...pyrrolidinyl)-N-(...)formamide`) ロカントのない基は C
    if !f.attach.is_empty() || !matches!(def.ic, "formic" | "acetic") || s.prefixes.iter().any(|p| p.locants.iter().any(|l| l.text.starts_with('N'))) {
        return None;
    }
    let alkyl = sub.atoms.iter().all(|a| a.elem == "C" && !a.mancude) && sub.bonds.iter().all(|b| b.order == 1) && matches!(sub.attach.as_slice(), [(_, 1)]);
    if def.ic == "acetic" && !alkyl {
        return None;
    }
    let n = (0..f.atoms.len()).find(|&i| f.atoms[i].elem == "N" && f.atoms[i].scope == 0 && f.bond_order(i, f.neighbors(i)[0]) == 1 && f.atoms[f.neighbors(i)[0]].elem == "C")?;
    (f.free_valence(n) >= 1).then_some(n)
}

/// `(3-chlorophenyl)ureido`, `phenylureido`: ロカントのない基は末端の N' (3 位) に (OPSIN・PubChem と同じ)。
fn ureido_n(f: &Frag, s: &SubstAst, need: u8) -> Option<usize> {
    // `phenylhydrazinyl`, `dimethylhydrazinyl` も先の N' から (OPSIN・PubChem と同じ)
    // (`hydrazinyl` は hydrazine + yl と読むので 2 位)
    let hyd = matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "hydrazine") && s.is_substituent() && f.attach.len() == 1 && f.atoms[f.attach[0].0].label == "1";
    if hyd {
        let n = f.find_label("2")?;
        return (f.free_valence_strict(n) >= need).then_some(n);
    }
    if !matches!(&s.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "ureido" | "hydrazinyl" | "hydrazino")) {
        return None;
    }
    let n = f.find_label("N'")?;
    (f.free_valence_strict(n) >= need).then_some(n)
}

fn anilino_n(f: &Frag, sub: &Frag) -> Option<usize> {
    // (`4-methyl(phenylsulfonyl)anilino`: スルホニルも N に。OPSIN・PubChem と同じ)
    let sulfonyl = |p: usize| sub.atoms[p].elem == "S" && sub.neighbors(p).iter().filter(|&&o| sub.atoms[o].elem == "O" && sub.bond_order(p, o) == 2).count() == 2;
    if !matches!(sub.attach.as_slice(), [(p, 1)] if sub.atoms[*p].elem == "C" || sulfonyl(*p)) {
        return None;
    }
    let &[(a, 1)] = f.attach.as_slice() else { return None };
    let x = &f.atoms[a];
    (x.scope == 0 && x.elem == "N" && x.label == "N" && f.free_valence_strict(a) >= 1 && f.neighbors(a).iter().any(|&c| f.atoms[c].mancude)).then_some(a)
}

fn n_capable(f: &Frag, need: u8) -> usize {
    default_order(f).into_iter().filter(|&a| f.free_valence_strict(a) >= need).count()
}

/// `N-ethyl-2-methyl-N-nitrosoallylamine`: amine を母体にした旧形式で、数字のロカントの接頭語は
/// N の接頭語を挟んでいても母体の直前の基 (allyl) のもの
fn amine_numbered_prefixes(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Amine) || s.prefixes.len() < 3 {
        return None;
    }
    let last = s.prefixes.last()?;
    let PrefixBody::Subst(g) = &last.body else { return None };
    if !last.locants.is_empty() || last.mult != 1 || last.span.end != s.parent.span.start {
        return None;
    }
    let numeric = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit()));
    let n_loc = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with('N'));
    let body = &s.prefixes[..s.prefixes.len() - 1];
    // 数字のロカントの接頭語の後に N の接頭語があるときだけ (隣り合うものは regroup が扱う)
    let first_num = body.iter().position(numeric)?;
    if !body[first_num + 1..].iter().any(n_loc) || !body.iter().all(|p| numeric(p) || n_loc(p)) {
        return None;
    }
    let mut g2 = (**g).clone();
    let mut keep = Vec::new();
    for p in body {
        if numeric(p) {
            g2.prefixes.push(p.clone());
        } else {
            keep.push(p.clone());
        }
    }
    let mut l2 = last.clone();
    l2.body = PrefixBody::Subst(Box::new(g2));
    keep.push(l2);
    let mut out = s.clone();
    out.prefixes = keep;
    Some(out)
}

/// 置換命名の語を断片にする。
/// 置換命名の語 1 つを組み立てる。
///
/// PubChem (Lexichem) は接頭語の入れ子を括弧なしでつなげて書く
/// (`2-phenylethylamino` = (2-phenylethyl)amino、`(4-nitrophenyl)sulfonylamino`)。
/// 括弧のない接頭語が前の接頭語にハイフンなしで続くときは、前の接頭語をそれに入れ子にした読みを
/// 先に試し ([`regroup_variants`])、だめなら書かれたままの読みに戻る。
/// 置換基 1 つが、外の文脈なしで組み立てられるか (parser が括弧の中の読みを絞るのに使う)。
pub(crate) fn substituent_builds(s: &SubstAst) -> bool {
    SUBST_STEPS.with(|c| c.set(0));
    build_subst(s, &mut Ctx::default()).is_ok()
}

fn build_subst(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    let outside = ctx.pending_oxides.is_some();
    let flags = (ctx.no_omega, IN_MULT_UNIT.with(|c| c.get()), SI_GROUP_ONE.with(|c| c.get()));
    let id = || (format!("{s:?}"), flags.0, flags.1, flags.2);
    if !outside && !ctx.failed.is_empty() {
        if let Some(e) = ctx.failed.get(&id()) {
            return Err(e.clone());
        }
    }
    let r = build_subst_uncached(s, ctx);
    if let (Err(e), false) = (&r, outside) {
        ctx.failed.insert(id(), e.clone());
    }
    r
}

fn build_subst_uncached(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    if SUBST_STEPS.with(|c| {
        let v = c.get().saturating_add(1);
        c.set(v);
        v > MAX_SUBST_STEPS
    }) {
        return Err(BuildError::Unsupported("too many regrouping alternatives".into()));
    }
    // 生体アミンの保持名 (`dimethyltryptamine` = N,N-dimethyl, `acetylserotonin`): ロカントのないアルキル・アシルは
    // アミノ基の N に付ける。それ以外のロカントのない接頭語 (`diiodotyramine`) は位置が決まらない
    if let Some(m) = biogenic_amine_n_prefixes(s)? {
        return build_subst(&m, ctx);
    }
    if let Some(m) = indicated_h_to_ring_prefix(s) {
        return build_subst(&m, ctx);
    }
    if let Some(m) = amine_ring_prefixes(s) {
        let mark = (ctx.features.len(), ctx.warnings.len());
        if let Ok(f) = build_subst(&m, ctx) {
            return Ok(f);
        }
        ctx.features.truncate(mark.0);
        ctx.warnings.truncate(mark.1);
    }
    if let Some(m) = amine_numbered_prefixes(s) {
        return build_subst(&m, ctx);
    }
    if let Some(m) = methyl_one_into_ring(s) {
        let mark = (ctx.features.len(), ctx.warnings.len());
        if let Ok(f) = build_subst(&m, ctx) {
            return Ok(f);
        }
        ctx.features.truncate(mark.0);
        ctx.warnings.truncate(mark.1);
    }
    let variants = regroup_variants(s);
    if variants.is_empty() {
        return build_subst_plain(s, ctx);
    }
    let mark = (ctx.features.len(), ctx.warnings.len());
    let mut first_err = None;
    // 多位置の母体では、ロカントのない接頭語が既定位置に黙って付くので入れ子の読みを先にする。
    // `benzylamine` の amine を母体にした旧形式では兄弟の並び (`N-methylbenzylamine`)。
    // CAS `Silane, dimethyl(4-cyanophenoxy)butoxy-`: 単核の母体の置換基が 4 つなら全部その原子に付く
    // (`Stibine, bis(pentafluorophenyl)phenyl-`, `Phosphonium, triphenylpropyl-` も同じ: 接頭語の数が中心の原子価に等しい)
    let mono_valence = |d: &crate::lexicon::RingDef| -> Option<u32> {
        if d.labels != "-" {
            return None;
        }
        Some(match d.smiles {
            "B" | "P" | "[As]" | "[Sb]" | "[Bi]" => 3,
            "[Si]" | "[Ge]" | "[Sn]" | "[Pb]" | "[N+]" | "[P+]" | "[As+]" | "[Sb+]" => 4,
            // `...methyl-[...]oxidanium` (2013 の名前) は入れ子のまま
            _ => return None,
        })
    };
    // `[(4-methylphenyl)sulfonyl]benzylamino` (PubChem, OPSIN): amino の前の括弧の接頭語の後の benzyl, phenyl は
    // 括弧のものを受けず、両方 N に付く (`(4-chlorophenyl)methylamino` は入れ子のまま)
    let amino_bracket = matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "amino")
        && s.prefixes.len() == 2
        && s.prefixes.iter().all(|p| p.locants.is_empty() && p.mult == 1)
        && matches!(&s.prefixes[0].body, PrefixBody::Subst(x) if x.span.start > s.prefixes[0].span.start && x.span.end < s.prefixes[0].span.end)
        && matches!(&s.prefixes[1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "benzyl" | "phenyl")));
    // `Chloromethyldimethylsilane` (PubChem) = (chloromethyl)dimethylsilane: 1 つのハロゲンの直後の 1 つの
    // methyl は、後ろにまだ接頭語があれば入れ子 (`dichloromethylsilane`, `trichloromethylsilane` は兄弟)
    let halo_methyl = s.prefixes.windows(3).any(|w| {
        let g = |p: &PrefixAst, names: &[&str]| p.mult == 1 && p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if names.contains(&g.names[0])));
        let methyl = |p: &PrefixAst| p.mult == 1 && p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Chain(1)) && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]);
        g(&w[0], &["chloro", "bromo", "iodo", "fluoro"]) && (g(&w[1], &["methyl"]) || methyl(&w[1])) && w[0].span.end == w[1].span.start
    });
    // `(3-morpholinophenyl)methylamine`, `(1,3-diphenyl-1H-pyrazol-4-yl)methylamine` (PubChem の多数, OPSIN): 括弧の
    // 置換された環の基 1 つと methyl だけのアミンは (環)メタンアミン。鎖の基 (`(3-aminopropyl)methylamine`) は N に両方
    let ring_methyl_amine = matches!(s.parent.kind, ParentKind::Amine)
        && s.prefixes.len() == 2
        && s.prefixes.iter().all(|p| p.locants.is_empty() && p.mult == 1)
        && matches!(&s.prefixes[0].body, PrefixBody::Subst(x) if x.span.start > s.prefixes[0].span.start && x.span.end < s.prefixes[0].span.end
            && (crate::parser::ring_kind(&x.parent.kind) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "naphthyl" | "adamantyl")))
            && (!x.prefixes.is_empty() || x.suffixes.iter().any(|f| f.def.names[0] == "yl" && !f.locants.is_empty())))
        && matches!(&s.prefixes[1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Chain(1)) && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]);
    // `2-propyl-quinazolin-4-ylamine`: アミンに番号の位置はないので、位置付きの環の yl の前の番号付きの接頭語は環のもの
    // (N-イソプロピルではない)
    let ring_ylamine = matches!(s.parent.kind, ParentKind::Amine)
        && s.prefixes.len() >= 2
        && s.prefixes.split_last().is_some_and(|(last, rest)| {
            last.locants.is_empty()
                && last.mult == 1
                && matches!(&last.body, PrefixBody::Subst(x) if crate::parser::ring_kind(&x.parent.kind) && x.span == last.span && x.suffixes.last().is_some_and(|y| y.def.names == ["yl"] && !y.locants.is_empty()))
                // (`N-methyl-1-phenyl-1H-pyrazol-4-ylamine`: N- の基はアミンに残る)
                && rest.iter().all(|p| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit() || c == 'N')))
                && rest.iter().any(|p| p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_digit())))
        });
    // `phenylethylamine`, `1H-indol-3-ylmethylamine`, `N-methyl-cyclohexylmethylamine`: 環の基に続けて書いた鎖の
    // アルキルは入れ子 (`N-phenylethylamine`, `dicyclohexylmethylamine`, `[...sulfonyl]cyclohexylethylamine` は N に両方)
    let ring_alkyl_amine = matches!(s.parent.kind, ParentKind::Amine)
        && matches!(s.prefixes.as_slice(), [rest @ .., r, a]
            if rest.iter().all(|p| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with('N')))
                && [r, a].iter().all(|p| p.locants.is_empty() && p.mult == 1)
                && r.span.end == a.span.start
                && matches!(&r.body, PrefixBody::Subst(x) if x.span == r.span
                    && (crate::parser::ring_kind(&x.parent.kind) || matches!(x.parent.kind, ParentKind::Cycle(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "naphthyl"))))
                && matches!(&a.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Chain(_)) && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"] && x.suffixes[0].locants.is_empty()));
    let plain_first = matches!(s.parent.kind, ParentKind::Amine) && !ring_methyl_amine && !ring_ylamine && !ring_alkyl_amine
        || amino_bracket
        // `methylphenylcarbinol` = 1-phenylethanol: carbinol の前の基は全部その炭素に
        || matches!(s.parent.kind, ParentKind::Ring(d) if d.name == "carbinol") && s.prefixes.iter().all(|p| p.locants.is_empty())
        // (`2-ethylhexyldichlorosilane`: 単核の母体に 1 以外の番号はないので、番号付きの接頭語は入れ子に)
        // (`diphenylmethylsilyl`: silyl の 3 つの位置が埋まる)
        // (`chlorohexylmethylsilyl` は (6-chlorohexyl)methylsilyl: 炭化水素の基だけのとき)
        || matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "silyl")
            && s.prefixes.iter().map(|p| p.mult).sum::<u32>() == 3
            && s.prefixes.iter().all(|p| p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "methyl" | "ethyl"))))
        // `methylphenylvinylsilane`, `methylvinylethoxysilane`, `diphenylvinylsilyloxy`: ケイ素の母体の括弧のない
        // 炭化水素基・アルコキシ基は、原子価に収まれば全部ケイ素に (phenylvinyl を styryl にしない)。
        // ハロゲンは除く (`chloromethyldimethylsilane` は (chloromethyl))
        || {
            let cap = match &s.parent.kind {
                ParentKind::Ring(d) if d.name == "silane" => 4,
                ParentKind::Group(g) if g.names[0] == "silyl" => 3,
                _ => 0,
            };
            const SIMPLE: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "vinyl", "ethenyl", "allyl", "isopropyl", "isobutyl", "tert-butyl", "methoxy", "ethoxy", "propoxy", "butoxy", "isopropoxy", "phenoxy", "vinyloxy", "ethenyloxy", "allyloxy"];
            let simple = |p: &PrefixAst| {
                p.locants.is_empty()
                    && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty()
                        && (matches!(&x.parent.kind, ParentKind::Group(g) if SIMPLE.contains(&g.names[0]))
                            || matches!(&x.parent.kind, ParentKind::Chain(_)) && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]))
            };
            cap > 0 && s.prefixes.len() >= 2 && s.prefixes.iter().all(simple) && s.prefixes.iter().map(|p| p.mult).sum::<u32>() <= cap
                && s.prefixes.iter().any(|p| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "vinyl" | "ethenyl" | "allyl" | "phenyl" | "benzyl"))))
                // `ethoxymethylsilane`, `butoxymethoxysilane` (PubChem) は alkoxyalkyl / alkoxyalkoxy の入れ子
                && !s.prefixes.windows(2).any(|w| {
                    let oxy = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0].ends_with("oxy")));
                    let alkyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Chain(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "methyl" | "ethyl" | "propyl" | "butyl" | "isopropyl" | "isobutyl")));
                    oxy(&w[0]) && w[0].mult == 1 && (alkyl(&w[1]) || oxy(&w[1]))
                })
        }
        || matches!(s.parent.kind, ParentKind::Ring(d) if mono_valence(d) == Some(s.prefixes.iter().map(|p| p.mult).sum::<u32>()))
            && s.prefixes.iter().all(|p| p.locants.iter().all(|l| l.text == "1" || !l.text.starts_with(|c: char| c.is_ascii_digit())))
            // `Chloromethyldimethylsilane` (PubChem) = (chloromethyl)dimethylsilane: 1 つのハロゲンの直後の 1 つの
            // methyl は、後ろにまだ接頭語があれば入れ子 (`dichloromethylsilane`, `trichloromethylsilane` は兄弟)
            && !halo_methyl;
    // `(3,5-dimethylcyclohexyl)(ethyl)imino-λ6-sulfanone`, `(imino)methyl-λ6-sulfanone`: λ 標記の単核の母体で、
    // 書かれたままの読みで中心の原子価がちょうど埋まれば兄弟の並び
    // (O, N の陽イオン・陰イオン `oxidanium`, `azanide` は入れ子のまま)
    let mono_lambda = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-"
        && ["S", "Se", "Te", "P", "As", "Sb", "Si", "Ge", "Sn", "B", "I"].iter().any(|e| d.smiles.trim_matches(|c| c == '[' || c == ']') == *e || d.smiles.starts_with(&format!("[{e}H")) || d.smiles.starts_with(&format!("{e}(=")) || d.smiles.starts_with(&format!("[{e}+")) ));
    // `methyliminophosphane` = (methylimino)phosphane (PubChem): 括弧のない接頭語がアルファベット順でなければ
    // 兄弟の並びではない (兄弟なら imino(methyl) と書く) ので、前のものは後ろのものへ入れ子
    let alpha_name = |p: &PrefixAst| -> Option<String> {
        let PrefixBody::Subst(x) = &p.body else { return None };
        if !x.prefixes.is_empty() || p.mult != 1 || !p.locants.is_empty() {
            return None;
        }
        match &x.parent.kind {
            ParentKind::Group(g) => Some(g.names[0].to_string()),
            ParentKind::Chain(n) if x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"] && x.parent.unsat.is_empty() => {
                ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"].get((*n as usize).wrapping_sub(1)).map(|st| format!("{st}yl"))
            }
            _ => None,
        }
    };
    let out_of_order = s.prefixes.windows(2).any(|w| {
        w[0].span.end == w[1].span.start && matches!((alpha_name(&w[0]), alpha_name(&w[1])), (Some(a), Some(b)) if a > b)
    });
    if !plain_first && mono_lambda && !out_of_order && !halo_methyl {
        if let Ok(f) = build_subst_plain(s, ctx) {
            let center = (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem != "C" && f.atoms[i].elem != "H");
            if center.is_some_and(|c| f.free_valence_strict(c) == 0) {
                return Ok(f);
            }
        }
        ctx.features.truncate(mark.0);
        ctx.warnings.truncate(mark.1);
    }
    if plain_first {
        match build_subst_plain(s, ctx) {
            Ok(f) => return Ok(f),
            Err(e) => {
                ctx.features.truncate(mark.0);
                ctx.warnings.truncate(mark.1);
                first_err = Some(e);
            }
        }
    }
    let tail: Option<(&SubstAst, bool)> = if plain_first { None } else { Some((s, false)) };
    let outer = ctx.no_omega;
    // 直前の読み (ロカントを内側に残したもの) がロカントの誤りで失敗したら、そのロカントは内側のものでない:
    // 外へ移した読みでも末端の規則を使う (`4-nitroethylbenzene` = 4-(2-nitroethyl), OPSIN と同じ)
    let mut prev_locant_err = false;
    for (v, moved) in variants.iter().map(|(v, m)| (v, *m)).chain(tail) {
        ctx.no_omega = outer || (moved && !prev_locant_err);
        let r = build_subst_plain(v, ctx);
        ctx.no_omega = outer;
        prev_locant_err = matches!(r, Err(BuildError::Locant(_)));
        match r {
            Ok(f) => {
                if !std::ptr::eq(v, s) {
                    ctx.feature(
                        FeatureKind::UnbracketedNesting,
                        s.span.clone(),
                        DialectSet::of(&[Dialect::PubChem]),
                        "nested substituent prefixes written without enclosing marks",
                    );
                }
                return Ok(f);
            }
            Err(e) => {
                ctx.features.truncate(mark.0);
                ctx.warnings.truncate(mark.1);
                first_err.get_or_insert(e);
            }
        }
    }
    // 書かれたままの読みのエラーを返す
    Err(build_subst_plain(s, ctx).err().or(first_err).unwrap_or(BuildError::Internal("regroup".into())))
}

/// CAS の接合命名: 鎖 (接尾語つき) を作り、末端の炭素を環に付ける。
/// 鎖の炭素は α, β, ... (接尾語の炭素 `-oic acid`, `-nitrile` の C は数えない)。
fn build_conjunctive(s: &SubstAst, ring: &ParentAst, chain: &ParentAst, at: &[Locant], mult: u32, ctx: &mut Ctx) -> R<Frag> {
    let at: Vec<Locant> = if at.is_empty() { s.front_locants.clone().unwrap_or_default() } else { at.to_vec() };
    if !at.is_empty() && at.len() != mult as usize || !at.is_empty() && s.front_locants.is_some() && s.front_locants.as_ref().is_some_and(|v| v.len() != mult as usize) {
        return Err(BuildError::Locant("conjunctive name takes one ring locant per chain".into()));
    }
    let bare = |parent: &ParentAst, suffixes: Vec<SuffixAst>| SubstAst {
        stereo: vec![],
        prefixes: vec![],
        front_locants: None,
        parent: parent.clone(),
        suffixes,
        ..s.clone()
    };
    let fc = build_subst_plain(&bare(chain, s.suffixes.clone()), ctx)?;
    let ring_s = bare(ring, vec![]);
    let mut f = build_parent(ring, &ring_s, ctx)?;
    fusion::interior_labels(&mut f);
    for u in &ring.unsat {
        apply_unsat(&mut f, u, &[], ctx)?;
    }
    let mut carbons: Vec<(u32, usize)> = (0..fc.atoms.len())
        .filter(|&i| fc.atoms[i].scope == 0 && fc.atoms[i].elem == "C")
        .filter_map(|i| fc.atoms[i].label.parse::<u32>().ok().map(|n| (n, i)))
        .collect();
    carbons.sort();
    let &(_, last) = carbons.last().ok_or_else(|| BuildError::Semantic("conjunctive chain has no carbon".into()))?;
    let c1 = carbons[0].1;
    let acid_c = fc.bonds.iter().any(|b| (b.a == c1 || b.b == c1) && b.order >= 2 && fc.atoms[if b.a == c1 { b.b } else { b.a }].elem != "C");
    // イミンの炭素は酸と違って鎖の α 炭素 (`alpha-methylbenzenemethanimine` = PhC(CH3)=NH)
    let imine_c = {
        let het: Vec<u8> = fc.bonds.iter().filter(|b| b.a == c1 || b.b == c1).filter_map(|b| {
            let x = if b.a == c1 { b.b } else { b.a };
            (fc.atoms[x].elem != "C").then_some(if fc.atoms[x].elem == "N" { b.order } else { 9 })
        }).collect();
        // (`…ethanimidoyl` は酸の側)
        het == [2] && !fc.attach.iter().any(|a| a.0 == c1)
    };
    let acid_c = acid_c && !imine_c;
    let mut fc = fc;
    for (k, &(_, i)) in carbons.iter().enumerate() {
        let g = if acid_c { k.checked_sub(1) } else { Some(k) };
        fc.atoms[i].label = g.and_then(|g| crate::parser::lexer::GREEK_LOCANTS.get(g)).map_or(String::new(), |x| x.to_string());
    }
    if carbons.len() == 1 && acid_c {
        return Err(BuildError::Semantic("conjunctive chain needs a carbon to join".into()));
    }
    // CAS `1-aziridineethanethiol`: 単一のヘテロ原子の HW 環の前の 1 は置き換えの位置ではなく鎖の結合位置
    let hw_one = at.is_empty()
        && mult == 1
        && matches!(ring.kind, ParentKind::Hw { .. })
        && matches!(ring.replacements.as_slice(), [r] if r.mult == 1 && r.locants.len() == 1 && r.locants[0].text == "1");
    let hetero_one = if hw_one { (0..f.atoms.len()).find(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem != "C" && f.atoms[i].label == "1" && f.free_valence(i) >= 1) } else { None };
    let ras: Vec<usize> = if let Some(h) = hetero_one {
        vec![h]
    } else if at.is_empty() {
        // (`Piperazineethanol, 4-phenyl-` (PubChem) = 1-piperazineethanol: 飽和の環では N も)
        let saturated = !f.atoms.iter().any(|a| a.mancude);
        let mut free: Vec<usize> = (0..f.atoms.len())
            .filter(|&i| (f.atoms[i].elem == "C" || saturated && f.atoms[i].elem == "N" && f.atoms[i].charge == 0) && f.atoms[i].scope == 0 && f.free_valence(i) >= 1)
            .collect();
        free.sort_by_key(|&i| f.atoms[i].label.parse::<u32>().unwrap_or(u32::MAX));
        if free.len() < mult as usize {
            return Err(BuildError::Valence("no position for conjunctive chain".into()));
        }
        free[..mult as usize].to_vec()
    } else {
        at.iter().map(|l| atom_at(&f, l)).collect::<R<_>>()?
    };
    for (k, &ra) in ras.iter().enumerate() {
        if f.free_valence(ra) < 1 {
            return Err(BuildError::Valence(format!("no free valence on {} for conjunctive chain", f.atoms[ra].label)));
        }
        let map = f.merge_flat(&fc, &"'".repeat(k), None);
        f.add_bond(ra, map[last], 1);
        f.attach.extend(fc.attach.iter().map(|&(a, o)| (map[a], o)));
    }
    ctx.feature(FeatureKind::Conjunctive, s.parent.span.clone(), DialectSet::of(&[Dialect::Cas, Dialect::Iupac1979, Dialect::Iupac1993]), "conjunctive nomenclature (CAS; not used for 2013 PINs)");
    Ok(f)
}

/// 乗法命名: 単位を count 個 (2 つ目から ' を付けて) 並べ、連結基の結合点でつなぐ。
/// 乗法の置換基 (`oxybis(methylene)`) の結合点のうち、中心の基に結合した原子のものは
/// その結合で 1 本使われている。合計が `count` になるときだけ減らす。
fn reduce_linked_attach(lk: &mut Frag, count: u32) {
    let total: u32 = lk.attach.iter().map(|x| x.1 as u32).sum();
    if lk.attach.len() > 1 && total > count {
        let linked: Vec<bool> = lk.attach.iter().map(|x| lk.neighbors(x.0).iter().any(|&nb| lk.atoms[nb].scope != lk.atoms[x.0].scope)).collect();
        let reduced: Vec<(usize, u8)> = lk.attach.iter().zip(&linked).filter_map(|(&(a, o), &l)| if l { (o > 1).then_some((a, o - 1)) } else { Some((a, o)) }).collect();
        if reduced.iter().map(|x| x.1 as u32).sum::<u32>() == count {
            lk.attach = reduced;
        }
    }
}

/// 二価の基を順につないだ連結基 (`oxymethylene` = -O-CH2-)。結合点は最初の基の端と最後の基の端。
fn build_linker_chain(parts: &[SubstAst], ctx: &mut Ctx) -> R<Frag> {
    let r = linker_chain_from(parts, 1, ctx);
    if matches!(&r, Err(BuildError::Semantic(m)) if m == DOUBLE_INTO_SINGLE) {
        // `methanediylidenebis(azanylylidene-4,1-phenylene)`: 中心への端が二重結合
        if let Ok(f) = linker_chain_from(parts, 2, ctx) {
            return Ok(f);
        }
    }
    r
}

const DOUBLE_INTO_SINGLE: &str = "a double bond into a singly bonded piece";

fn linker_chain_from(parts: &[SubstAst], start: u8, ctx: &mut Ctx) -> R<Frag> {
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut ends: Option<(usize, usize)> = None;
    // 前の基から出る結合の次数 (`azanylylidene(phenylmethanylylidene)` の間は二重結合)
    let mut way = start;
    // 最後の三価の N (`methyleneazanetriyl`) は外への端が 2 つ
    let mut extra = false;
    let mut other = None;
    for (pi, part) in parts.iter().enumerate() {
        let mut lk = build_subst(part, ctx)?;
        let mut pts: Vec<usize> = lk.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect();
        let enter = way;
        if let [(a, 1), (b, 2)] = lk.attach[..] {
            pts = if enter == 1 { vec![a, b] } else { vec![b, a] };
            way = 3 - enter;
        }
        if enter == 2 && way == 2 {
            return Err(BuildError::Semantic(DOUBLE_INTO_SINGLE.into()));
        }
        // oxy, thio: 1 価の単原子の基は空いた原子価も端にする
        if pts.len() == 1 {
            let a = pts[0];
            if lk.free_valence(a) >= 1 {
                pts.push(a);
            }
        }
        // (`oxy(benzene-5,1,3-triyl)`: 最後の環も、最初の結合点で中心の側に付く)
        let ring3 = pi + 1 == parts.len() && pi > 0 && lk.attach.len() == 3 && lk.attach.iter().all(|x| x.1 == 1);
        let branch = pi + 1 == parts.len() && pi > 0 && pts.len() == 3 && lk.atoms.len() == 1 || ring3;
        if pts.len() != 2 && !branch {
            return Err(BuildError::Semantic(format!("linker chain piece has {} ends", pts.len())));
        }
        extra = branch;
        let third = if ring3 { Some(pts[2]) } else { None };
        lk.attach.clear();
        let m = f.merge_flat(&lk, "", None);
        let (a, b) = (m[pts[0]], m[pts[1]]);
        other = third.map(|x| m[x]);
        ends = Some(match ends {
            None => (a, b),
            Some((first, prev)) => {
                if f.free_valence(a) < enter || f.free_valence(prev) < enter {
                    return Err(BuildError::Valence("no free valence in linker chain".into()));
                }
                f.add_bond(prev, a, enter);
                (first, b)
            }
        });
    }
    let (first, last) = ends.ok_or_else(|| BuildError::Semantic("empty linker chain".into()))?;
    f.attach = vec![(first, start), (last, way)];
    if extra {
        f.attach.push((other.unwrap_or(last), 1));
    }
    Ok(f)
}

/// `ethane-1,2-diylbis(azanylylidene)`: 外への結合が二重結合の連結基。
fn ends_in_ylylidene(s: &SubstAst) -> bool {
    let mixed = |x: &SubstAst| matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.attach, [(_, 1), (_, 2)]));
    let ParentKind::Multiplied { unit, .. } = &s.parent.kind else { return false };
    mixed(unit) || matches!(&unit.parent.kind, ParentKind::LinkerChain(v) if v.last().is_some_and(mixed))
}

fn build_multiplied(linker: &SubstAst, unit: &SubstAst, count: u32, unit_locants: &[Locant], ctx: &mut Ctx) -> R<Frag> {
    let mut lk = build_subst(linker, ctx)?;
    // `[oxybis(methylene)]`, `[oxybis(ethane-2,1-diyl)]`: 中心の基 (oxy) に結合した原子の結合点は
    // その結合で 1 本使われている
    // `(1,2-diphenylethane-1,2-diylidene)bis(...)`: 結合点ごとに単位 1 つなら二重結合のまま
    // (置換基の付いた原子でも結合点を減らさない)
    // (`oxybis(methylene)` の methylene は単結合 2 本。接尾語の ylidene だけ)
    let ylidene = lk.attach.len() == count as usize
        && lk.attach.iter().any(|x| x.1 > 1)
        && (linker.suffixes.iter().any(|x| x.def.names.iter().any(|n| n.ends_with("ylidene"))) || ends_in_ylylidene(linker));
    if !ylidene {
        reduce_linked_attach(&mut lk, count);
    }
    // 結合点: methylene (=, 1 原子に 2) も -CH2- の単結合 2 本として使う。oxy などの 1 価の
    // 単原子の基は、空いた原子価の分も結合点にする
    let orders: Vec<u8> = if ylidene { lk.attach.iter().map(|x| x.1).collect() } else { vec![] };
    let mut pts: Vec<usize> = if ylidene {
        lk.attach.iter().map(|x| x.0).collect()
    } else {
        lk.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect()
    };
    let hetero_linker = matches!(&linker.parent.kind, ParentKind::Group(g)
        if ["oxy", "peroxy", "thio", "sulfonyl", "sulfinyl", "seleninyl", "selenonyl", "tellurinyl", "telluronyl", "carbonyl", "carbonothioyl", "selanyl", "sulfanyl", "seleno", "telluro"].contains(&g.names[0]));
    if hetero_linker && pts.len() < count as usize && pts.iter().all(|&a| a == pts[0]) {
        let a = pts.first().copied().unwrap_or(0);
        // `1,1'-peroxydi(cyclohexan-1-ol)`: 2 つ目の結合点は反対側の O
        // (`peroxydisulfuric acid` は保持名のほうで読む)
        let acid = matches!(&unit.parent.kind, ParentKind::Ring(d) if d.name.ends_with(" acid"));
        if !acid && matches!(&linker.parent.kind, ParentKind::Group(g) if g.names[0] == "peroxy") {
            pts.extend((0..lk.atoms.len()).filter(|&x| x != a && lk.atoms[x].elem == "O" && lk.free_valence(x) > 0));
        }
        let extra = lk.free_valence(a) as usize;
        pts.extend(std::iter::repeat_n(a, extra.min((count as usize).saturating_sub(pts.len()))));
    }
    // `{ethane-1,2-diylbis[nitrilobis(methylene)]}tetrakis(phosphonic acid)`: 外へ続く単位の付いた三価の N は、
    // 残りの 1 本で中心の側に付く
    let mut inward = None;
    if pts.len() == count as usize + 1 && lk.atoms.len() == 1 && unit_locants.is_empty() && matches!(lk.atoms[0].elem.as_str(), "N" | "P" | "As") {
        inward = pts.pop();
    } else if count == 2 && lk.attach.len() == 3 && lk.attach.iter().all(|x| x.1 == 1) && unit_locants.is_empty() && crate::parser::ring_kind(&linker.parent.kind) {
        // `oxybis[benzene-5,1,3-triylbis(methylene)]`: 最初の結合点で中心の側に付く
        inward = Some(pts.remove(0));
    }
    if pts.len() != count as usize {
        return Err(BuildError::Semantic(format!("linker has {} attachment points for {count} units", pts.len())));
    }
    let prev = IN_MULT_UNIT.with(|c| c.replace(true));
    let u = build_subst(unit, ctx);
    IN_MULT_UNIT.with(|c| c.set(prev));
    let mut u = u?;
    // `propane-1,3-diylbis(methylimino)`: 置換された imino (=N-CH3 の二重の結合点) は、
    // 中心への単結合と外への単結合の 2 つの結合点
    if unit_locants.is_empty() && !unit.prefixes.is_empty() && matches!(u.attach.as_slice(), [(_, 2)])
        && matches!(&unit.parent.kind, ParentKind::Group(g) if g.names[0] == "imino" || g.names[0] == "methylene" && u.free_valence(u.attach[0].0) == 0)
    {
        // (`1,4-phenylenebis(difluoromethylene)`: H の残らない methylene も同じ)
        let a = u.attach[0].0;
        u.attach = vec![(a, 1), (a, 1)];
    }
    // 二価の単位 `oxybis(4,1-phenylene)`: 中心には最初の結合点 (4) で付き、残りが外への結合点
    let mixed = matches!(u.attach.as_slice(), [(_, 1), (_, 2)]);
    // `methanediylidenebis(azanylylidene-4,1-phenylene)`: 中心には二重結合の端で付く
    let double_in = orders.first() == Some(&2) && matches!(u.attach.as_slice(), [(_, 2), (_, 1)]) && matches!(unit.parent.kind, ParentKind::LinkerChain(_));
    let first_attach = if double_in && unit_locants.is_empty() {
        Some(u.attach.remove(0).0)
    } else if mixed && unit_locants.is_empty() {
        // `hydrazinediylidenebis(methanylylidene)`: 中心の結合と同じ次数の結合点を中心に使う
        let i = usize::from(orders.first() == Some(&2));
        Some(u.attach.remove(i).0)
    } else {
        (unit_locants.is_empty() && u.attach.len() >= 2 && u.attach.iter().all(|x| x.1 == 1)).then(|| u.attach.remove(0).0)
    };
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut maps = Vec::new();
    // 単位のロカントにプライムがあれば (urea の N と N')、写しは N'' と N''' と続ける
    // (元素のロカント N, N' だけ。環集合の 1' などは数えない)
    let primes = u.atoms.iter().filter(|a| a.scope == 0 && a.label.starts_with(|c: char| c.is_ascii_uppercase())).map(|a| a.label.chars().rev().take_while(|&c| c == '\'').count()).max().unwrap_or(0) + 1;
    // 環集合やスピロの単位 (1' などをもつ) の数字のロカントも同じ: `4',4'''-oxybis([1,1'-biphenyl]-4-amine)`,
    // `2,2''-methylenedi([1,1'-biphenyl]-4-carboxylic acid)`
    let digit = |l: &str| l.starts_with(|c: char| c.is_ascii_digit());
    let ring_step = u.atoms.iter().filter(|a| a.scope == 0 && digit(&a.label)).map(|a| a.label.chars().rev().take_while(|&c| c == '\'').count()).max().unwrap_or(0) + 1;
    for i in 0..count as usize {
        let m = f.merge_flat(&u, &"'".repeat(i), None);
        for &a in &m {
            if f.atoms[a].scope == 0 && f.atoms[a].label.starts_with(|c: char| c.is_ascii_uppercase()) {
                f.atoms[a].label.push_str(&"'".repeat(i * (primes - 1)));
            } else if f.atoms[a].scope == 0 && digit(&f.atoms[a].label) {
                f.atoms[a].label.push_str(&"'".repeat(i * (ring_step - 1)));
            }
        }
        maps.push(m);
    }
    for (i, m) in maps.iter().enumerate() {
        f.attach.extend(u.attach.iter().map(|&(a, o)| (m[a], o)));
        let _ = i;
    }
    let mut pos = Vec::new();
    if unit_locants.is_empty() {
        let pu = first_attach
            .or_else(|| default_order(&u).into_iter().find(|&a| u.free_valence(a) >= 1))
            .ok_or_else(|| BuildError::Valence("no position on multiplied unit".into()))?;
        if n_capable(&u, 1) > 1 {
            ctx.feature(FeatureKind::LocantOmitted("multiplicative".into()), unit.span.clone(), DialectSet::ALL, "multiplicative locants omitted");
        }
        pos.extend(maps.iter().map(|m| m[pu]));
    } else {
        // `1,3-(...)bis(thiourea)`: プライムのないロカントが写しの数だけあれば、k 番目は k 番目の写しのもの
        let unprimed = unit_locants.len() == maps.len() && unit_locants.iter().all(|l| !l.text.contains('\''));
        // `1,1'-(ethane-1,2-diyl)bis(1,1-dichloro-1-methylsilane)`: 単核の母体 (silane) の 1, 1' は各写しのその原子
        let mono: Vec<usize> = (0..u.atoms.len()).filter(|&a| u.atoms[a].scope == 0 && u.atoms[a].label.is_empty()).collect();
        let mono_one = mono.len() == 1 && u.atoms.iter().filter(|a| a.scope == 0).count() == 1 && unit_locants.len() == maps.len();
        let mono_hit = mono_one && unit_locants.iter().enumerate().all(|(k, l)| l.text == format!("1{}", "'".repeat(k)));
        if mono_hit {
            pos.extend(maps.iter().map(|m| m[mono[0]]));
        }
        // 見つからないロカントの誤りは、下の読み替えを試してから返す
        let mut missing: Option<BuildError> = None;
        for (k, l) in unit_locants.iter().enumerate().filter(|_| !mono_hit) {
            match atom_at(&u, l) {
                Ok(a) if unprimed && k > 0 && maps[0].get(a).is_some_and(|&a0| atom_at(&f, l).ok() == Some(a0)) => pos.push(maps[k][a]),
                _ => match atom_at(&f, l) {
                    Ok(a) => pos.push(a),
                    Err(e) => {
                        missing.get_or_insert(e);
                        pos.push(usize::MAX);
                    }
                },
            }
        }
        // `4',4''-methylenebis([1,1'-biphenyl]-4-amine)` のように写しごとに ' を 1 つだけ足した書き方:
        // それで全部が同じ位置になるときはそう読む
        if ring_step > 1 && unit_locants.len() == maps.len() && unit_locants.iter().all(|l| digit(&l.text)) {
            let index = |k: usize, p: usize| maps[k].iter().position(|&x| x == p);
            let same = |pos: &[usize]| pos.iter().enumerate().all(|(k, &p)| index(k, p).is_some() && index(k, p) == index(0, pos[0]));
            if !same(&pos) {
                let alt: Option<Vec<usize>> = unit_locants
                    .iter()
                    .enumerate()
                    .map(|(k, l)| {
                        let base = Locant { text: l.text.strip_suffix("'".repeat(k).as_str())?.to_string(), ..l.clone() };
                        atom_at(&u, &base).ok().map(|a| maps[k][a])
                    })
                    .collect();
                if let Some(alt) = alt.filter(|a| same(a)) {
                    pos = alt;
                }
            }
        }
        // `N,N'-(cyclohexane-1,3-diyl)diguanidine`, `N,N'-(1,4-phenylene)diurea`: 写しの N' (= 1 つ目の写しの N')
        // に読むと 1 つ目の写しに両方付いて 2 つ目が離れる。写しごとに 1 つなら k 番目は k 番目の写しの (プライムを除いた) 位置
        let covered = |pos: &[usize]| maps.iter().all(|m| pos.iter().any(|p| m.contains(p)));
        // `4',4'''-oxybis([1,1'-biphenyl]-4-amine)` (CAS): 2 つ目の写しは、写しの番号の ' の数 + 1 だけ ' を足して書く
        // (biphenyl の 4' は 4''')
        if !mono_hit && unit_locants.len() == maps.len() && !covered(&pos) {
            let step = u.atoms.iter().map(|a| a.label.chars().rev().take_while(|&c| c == '\'').count()).max().unwrap_or(0) + 1;
            let alt: Option<Vec<usize>> = unit_locants
                .iter()
                .enumerate()
                .map(|(k, l)| {
                    let n = l.text.chars().rev().take_while(|&c| c == '\'').count();
                    let strip = k * step;
                    if step < 2 || n < strip {
                        return None;
                    }
                    let base = Locant { text: l.text[..l.text.len() - strip].to_string(), ..l.clone() };
                    atom_at(&u, &base).ok().map(|a| maps[k][a])
                })
                .collect();
            if let Some(alt) = alt.filter(|a| covered(a)) {
                pos = alt;
            }
        }
        if !mono_hit && unit_locants.len() == maps.len() && !covered(&pos) {
            let alt: Option<Vec<usize>> = unit_locants
                .iter()
                .enumerate()
                .map(|(k, l)| {
                    let base = Locant { text: l.text.trim_end_matches('\'').to_string(), ..l.clone() };
                    atom_at(&u, &base).ok().map(|a| maps[k][a])
                })
                .collect();
            if let Some(alt) = alt {
                pos = alt;
            }
        }
        if let Some(e) = missing.filter(|_| pos.contains(&usize::MAX)) {
            return Err(e);
        }
    }
    let off = f.absorb(&lk);
    let lk_atoms: Vec<usize> = (off..off + lk.atoms.len()).collect();
    f.annotate(linker.span.clone(), AnnotationKind::Linker, lk_atoms, vec![]);
    for (k, (&at, &la)) in pos.iter().zip(&pts).enumerate() {
        if let Some(l) = unit_locants.get(k) {
            f.annotate(l.span.clone(), AnnotationKind::Locant, vec![at], vec![]);
        }
        let o = orders.get(k).copied().unwrap_or(1);
        // `5,5'-(ethane-1,2-diyl)bis(thianthren-5-ium)`: スルホニウムは環の二重結合を受け持たない
        if f.free_valence(at) < o && f.atoms[at].mancude && f.atoms[at].charge > 0 && !f.atoms[at].sat && f.atoms[at].elem != "C" {
            f.atoms[at].sat = true;
        }
        if f.free_valence(at) < o {
            return Err(BuildError::Valence(format!("no free valence on {} for linker", f.atoms[at].label)));
        }
        f.add_bond(at, la + off, o);
    }
    if let Some(a) = inward {
        // 単位の methylene の 1 本は N との結合に使った
        for x in f.attach.iter_mut().filter(|x| x.1 > 1) {
            x.1 -= 1;
        }
        f.attach.insert(0, (a + off, 1));
    }
    Ok(f)
}

fn is_oxido(s: &SubstAst) -> bool {
    matches!(&s.parent.kind, ParentKind::Group(g) if g.names == ["oxido"]) && s.prefixes.is_empty()
}

/// 括弧なしで書かれた、他の接頭語の入れ子を受ける接頭語 (ロカントなし・倍数なし・括弧なし)。
fn is_carrier(pre: &PrefixAst) -> bool {
    // (`(13C)methyl`: 同位体の記述子だけを前に持つ基も受ける)
    matches!(&pre.body, PrefixBody::Subst(x) if pre.locants.is_empty() && pre.mult == 1 && (x.span == pre.span || x.span.end == pre.span.end && !x.prefixes.is_empty() && x.prefixes.iter().all(|q| matches!(q.body, PrefixBody::Isotope(_)))) && !branched_group(x))
}

/// 番号のない枝分かれの慣用基 (isobutyl, isohexyloxy): 入れ子を受けない
fn branched_group(x: &SubstAst) -> bool {
    matches!(&x.parent.kind, ParentKind::Group(d) if d.labels.is_none() && d.names[0].starts_with("iso"))
}

/// 接頭語 `p` の先頭から入れ子をたどった一番内側の置換基 (`pyridin-2-ylmethyl` なら pyridine)。
fn innermost_ref(p: &PrefixAst) -> Option<&SubstAst> {
    match &p.body {
        PrefixBody::Subst(x) => match x.prefixes.first() {
            // (`1H-benzimidazol-2-yl` の先頭は指示水素で、入れ子の基ではない)
            Some(q) if x.span.start == q.span.start && matches!(q.body, PrefixBody::Subst(_)) => innermost_ref(q),
            _ => Some(x),
        },
        _ => None,
    }
}

/// 接頭語 `pre` の中の、入れ子を受ける一番内側の接頭語 (`sulfanylethyl` なら sulfanyl)。
fn innermost_prefix(pre: &mut PrefixAst) -> &mut PrefixAst {
    let nested = matches!(&pre.body, PrefixBody::Subst(x) if x.prefixes.first().is_some_and(is_carrier));
    if !nested {
        return pre;
    }
    let PrefixBody::Subst(x) = &mut pre.body else { unreachable!() };
    innermost_prefix(&mut x.prefixes[0])
}

/// 接頭語 `pre` の中の、入れ子を受ける一番内側の置換基 (`ethylamino` なら ethyl)。
fn innermost(pre: &mut PrefixAst) -> &mut SubstAst {
    let PrefixBody::Subst(x) = &mut pre.body else { unreachable!() };
    if x.prefixes.first().is_some_and(is_carrier) {
        return innermost(&mut x.prefixes[0]);
    }
    x
}

/// 括弧なしの入れ子の読み替え候補。carrier c ごとに、直前の接頭語の連なり (長さ 1 から) を
/// c の一番内側へ入れる。連なりのロカントを c の内側に残す読み (B) と、
/// 先頭のロカントをまとめた接頭語に移す読み (A) を両方作る。
/// `silyl`, `stannyl` (と `silyloxy` = oxy に silyl を入れ子にした形): 前のアルキルを全部受ける基。
fn is_silyl_carrier(p: &PrefixAst) -> bool {
    let silyl = |x: &SubstAst| x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "silyl" | "stannyl" | "germyl" | "silylidene" | "germylidene"));
    matches!(&p.body, PrefixBody::Subst(x) if silyl(x)
        || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "oxy" | "thio"))
            && matches!(x.prefixes.as_slice(), [q] if q.locants.is_empty() && matches!(&q.body, PrefixBody::Subst(y) if silyl(y))))
}

/// `5-chloro-N-methylpyridin-2-ylamine`, `6-(aryl)sulfanyl-N,2-dimethylpyrimidin-4-ylamine`, `2-propyl-6-phenoxypyrimidin-4-ylamine`:
/// アミンに数字の位置はないので、位置付きの環の yl の前の数字のロカントの接頭語 (と、続けて書いた番号のない接頭語) は
/// 全部環のもの。N のロカントの分だけを外に残す。
fn amine_ring_prefixes(s: &SubstAst) -> Option<SubstAst> {
    let (ring, rest) = s.prefixes.split_last()?;
    let PrefixBody::Subst(g) = &ring.body else { return None };
    if !matches!(s.parent.kind, ParentKind::Amine) || !located_ring_yl(g) || g.span != ring.span || !ring.locants.is_empty() || ring.mult != 1 {
        return None;
    }
    let digit = |l: &Locant| l.text.starts_with(|c: char| c.is_ascii_digit());
    let (mut outer, mut inner): (Vec<PrefixAst>, Vec<PrefixAst>) = (vec![], vec![]);
    let mut to_inner = false;
    for (i, p) in rest.iter().enumerate() {
        if p.locants.is_empty() {
            // 番号のない接頭語は、続けて書いた前の接頭語と同じ側へ
            if i == 0 || rest[i - 1].span.end != p.span.start {
                return None;
            }
            if to_inner {
                inner.push(p.clone());
                continue;
            }
            // `N-(aryl)sulfanyl`, `N-methylperoxysulfanyl`: N の基はつなぎの基に入れ子にしてから N に付ける
            let linker = matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "sulfanyl" | "thio" | "sulfinyl" | "sulfonyl" | "oxy" | "carbonyl"))
                // (スルファン + yl と読んだ sulfanyl も)
                || matches!(&x.parent.kind, ParentKind::Ring(d) if matches!(d.smiles, "S" | "[Se]")) && x.prefixes.is_empty());
            if !linker || p.mult != 1 {
                outer.push(p.clone());
                continue;
            }
            let mut prev = outer.pop()?;
            if prev.mult != 1 {
                return None;
            }
            let mut c = p.clone();
            c.span = prev.span.start..p.span.end;
            c.locants = std::mem::take(&mut prev.locants);
            innermost(&mut c).prefixes.insert(0, prev);
            outer.push(c);
            continue;
        }
        if !p.locants.iter().all(|l| digit(l) || l.text == "N") {
            return None;
        }
        let (d, n): (Vec<Locant>, Vec<Locant>) = p.locants.iter().cloned().partition(digit);
        // `N,N,2-trimethyl`: 番号の種類で分ける
        if !d.is_empty() && !n.is_empty() && p.mult as usize != p.locants.len() {
            return None;
        }
        to_inner = !d.is_empty();
        let part = |ls: Vec<Locant>| {
            let mut q = p.clone();
            if ls.len() != p.locants.len() {
                q.mult = ls.len() as u32;
                if q.mult == 1 {
                    q.mult_form = MultForm::None;
                }
                q.locants = ls;
            }
            q
        };
        if !n.is_empty() {
            outer.push(part(n));
        }
        if !d.is_empty() {
            inner.push(part(d));
        }
    }
    if inner.is_empty() {
        return None;
    }
    let mut g2 = (**g).clone();
    inner.append(&mut g2.prefixes);
    g2.prefixes = inner;
    let mut r2 = ring.clone();
    r2.body = PrefixBody::Subst(Box::new(g2));
    outer.push(r2);
    let mut s2 = s.clone();
    s2.prefixes = outer;
    Some(s2)
}

fn regroup_variants(s: &SubstAst) -> Vec<(SubstAst, bool)> {
    let ps = &s.prefixes;
    let joined = |i: usize| ps[i].span.end == ps[i + 1].span.start;
    // (`5-methyl-1,3,4-thiadiazol-2-ylthiomethyl`, `1-methyl-1H-tetrazol-5-ylthiomethyl`,
    // `1,3-dioxo-1,3-dihydroisoindol-2-ylmethylamino`: 自分の番号で始まる
    // 環の yl の前のハイフンも続き)
    let own_numbers = |p: &PrefixAst| {
        matches!(&p.body, PrefixBody::Subst(x) if (matches!(x.parent.kind, ParentKind::Hw { .. }) || matches!(x.prefixes.first(), Some(PrefixAst { body: PrefixBody::IndicatedH | PrefixBody::Hydro, .. })) || matches!(&x.parent.kind, ParentKind::Ring(d) if d.name.starts_with(|c: char| c.is_ascii_digit())))
            && x.suffixes.last().is_some_and(|y| y.def.names == ["yl"] && !y.locants.is_empty()))
    };
    let linked = |i: usize| joined(i) || (ps[i].span.end + 1 == ps[i + 1].span.start && (!ps[i + 1].locants.is_empty() || !ps[i].locants.is_empty() && own_numbers(&ps[i + 1])));
    let is_sub = |i: usize| matches!(ps[i].body, PrefixBody::Subst(_));
    // (carrier, 最大の連なりの長さ)
    let mut sites = Vec::new();
    for c in 1..ps.len() {
        // `4-bromo-phenylmethyl` (PubChem): ハイフンで区切ってもロカントがあれば入れ子にできる
        // (`6-tert-butoxycarbonylamino-pyridin-2-ylmethyl`: 続けて書いた連なりの先頭のロカントでもよい)
        let mut head = c - 1;
        while ps[head].locants.is_empty() && head > 0 && is_sub(head - 1) && joined(head - 1) {
            head -= 1;
        }
        // (受けるのは自分のロカントを持つ環の基だけ: `2-phenylethyl-methylamino` の methyl は兄弟)
        let located_ring = |p: &PrefixAst| {
            let x = innermost_ref(p);
            x.is_some_and(|x| matches!(&x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. }) && x.suffixes.last().is_some_and(|y| !y.locants.is_empty()) || matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl"))
        };
        // (`2-(dimethylamino)ethyl-phenylsulfamoyl`: 連なりの中の鎖や環が先頭の番号を自分の位置にできれば兄弟)
        let owns = |i: usize| {
            // (`2-aryloxyethyl-pyridin-2-ylcarbamic acid`: 外側の ethyl も見る)
            let outer = matches!(&ps[i].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(n) if n > 1 && ps[head].locants.iter().all(|l| l.text.parse::<usize>().is_ok_and(|k| k <= n as usize))));
            // `2-ethoxycarbonylmethyl-quinolin-4-yl`: アルコキシカルボニルの前の番号はエトキシの位置ではない
            let ester = i + 1 < c && innermost_ref(&ps[i]).is_some_and(|x| matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0].ends_with("oxy"))) && innermost_ref(&ps[i + 1]).is_some_and(|x| matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "carbonyl"));
            !ester && (outer || innermost_ref(&ps[i]).is_none_or(|x| match &x.parent.kind {
                ParentKind::Chain(n) => *n > 1 && ps[head].locants.iter().all(|l| l.text.parse::<usize>().is_ok_and(|k| k <= *n as usize)),
                ParentKind::Group(g) => matches!(g.names[0], "phenyl" | "benzyl" | "phenoxy" | "ethoxy" | "propoxy" | "butoxy"),
                _ => true,
            }))
        };
        let hy = ps[c - 1].span.end + 1 == ps[c].span.start && !ps[head].locants.is_empty() && (head == c - 1 || located_ring(&ps[c]) && !(head..c).any(owns));
        if !is_carrier(&ps[c]) || !(joined(c - 1) || hy) || !is_sub(c - 1) {
            continue;
        }
        // `aminophenylethyl`, `chlorophenylethyl acetate` は 2-amino-2-phenylethyl (OPSIN/PubChem と同じ):
        // 鎖の基の直前のロカントのない phenyl には、ロカントのない接頭語を入れ子にしない
        if c == ps.len() - 1
            && matches!(s.parent.kind, ParentKind::Chain(_))
            && s.is_substituent()
            && ps[c].locants.is_empty()
            && ps[c - 1].locants.is_empty()
            && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.is_empty())
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end == ps[c - 1].span.end)
        {
            continue;
        }
        // `bis(4-methoxyphenyl)phenylmethyl` (DMT) は bis(4-methoxyphenyl)(phenyl)methyl (OPSIN と同じ): ロカントのない
        // bis(...) は、位置の決まらない環の基には入れ子にしない
        if ps[c - 1].mult >= 2 && ps[c - 1].mult_form == MultForm::Complex && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty()
            && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.is_empty())
        {
            continue;
        }
        // `N-ethylphenoxyacetamide`, `N,N-diethylmorpholinoacetamide` (PubChem, OPSIN): N のロカントの付いた接頭語は、
        // N のない基 (phenoxy, 環の `-ino` の基) には入れ子にしない (N-ethyl と phenoxy は兄弟)
        // (前のものは括弧のない鎖のアルキルだけ: `N-(4-methylphenyl)sulfonyl` は入れ子)
        if !ps[c - 1].locants.is_empty()
            && ps[c - 1].locants.iter().all(|l| l.text.starts_with('N'))
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end == ps[c - 1].span.end && x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Chain(_)))
            && matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if N_FREE_CARRIERS.contains(&g.names[0])))
        {
            continue;
        }
        // `formylhydroxyamino` は formyl(hydroxy)amino (OPSIN と同じ): hydroxy には入れ子にしない
        // (`chlorosulfophenyl` も 2-chloro-...-sulfophenyl (OPSIN): 酸の基 sulfo, carboxy, phosphono にも入れ子にしない)
        if matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "hydroxy" | "sulfo" | "carboxy" | "phosphono")) && x.prefixes.is_empty()) {
            continue;
        }
        // `trimethylpropoxysilane` は兄弟の並び: 括弧もロカントもない倍数付きの前の接頭語は
        // 入れ子にしない (`cyclopropylmethylamino` は入れ子)
        let bracketed = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end < ps[c - 1].span.end);
        // `tert-butyldimethylsilyloxy`, `triethylsilyloxy`: silyl の基の前の倍数付きアルキルは silyl のもの
        let silyl_carrier = is_silyl_carrier(&ps[c]);
        // (`trideuterio(13C)methylamino`: 重水素は続く基のもの)
        let deut = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "deuterio" | "tritio" | "protio")));
        // (`diphenylphosphinoylmethyl`, `diethylphosphinothioylmethyl`: P の 2 つの空きは前の 2 つの基のもの)
        // (`dimethylaminomethylbenzene` = (dimethylaminomethyl)benzene, OPSIN と同じ: amino の 2 つの空きも)
        let p_carrier = ps[c - 1].mult == 2
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty())
            && {
                // (`aminomethyl` は methyl に amino を入れ子にした形: 一番内側の受け手を見る)
                let mut cp = ps[c].clone();
                let inner = innermost(&mut cp);
                inner.prefixes.is_empty() && matches!(&inner.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phosphinoyl" | "phosphinothioyl" | "phosphinoselenoyl" | "phosphinimyl" | "phosphinimidoyl" | "phosphoryl" | "arsoryl" | "amino" | "phosphanyl" | "phosphino" | "arsanyl" | "arsino" | "boryl"))
            };
        if ps[c - 1].locants.is_empty() && !bracketed && ps[c - 1].mult > 1 && !silyl_carrier && !deut && !p_carrier {
            continue;
        }
        // `ethylmethylamino` は ethyl(methyl)amino: 鎖のアルキルを鎖のアルキルに入れ子にすると
        // ただの長い鎖になり、その名前は使われない
        let plain_chain = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty() && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"])
        };
        if !bracketed && ps[c - 1].locants.is_empty() && plain_chain(&ps[c - 1]) && plain_chain(&ps[c]) && ps[c].locants.is_empty() {
            continue;
        }
        // `benzylmethylamino`, `methylphenylamino`, `ethylphenylcarbamoyl` は N に両方 (OPSIN と同じ):
        // 置換基を 2 つ受ける N の基では、鎖のアルキルを芳香族の基へ、ベンジル類を鎖へ入れ子にしない
        // (`cyclopropylmethylamino`, `phenylethylamino` は入れ子)
        let n_carrier = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "amino" | "carbamoyl" | "phosphinoyl" | "phosphinimyl" | "phosphino"))
            || matches!(&s.parent.kind, ParentKind::Acid(d, _) if matches!(d.ic, "carbamic" | "carbamothioic" | "carbamodithioic" | "carbamoselenoic"))
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.ends_with("carbamate") || d.name.starts_with("carbamo"));
        // `(2-chloroethyl)ethylamino`, `(2-hydroxyethyl)methylamino` も N に両方 (OPSIN と同じ。
        // `(4-chlorophenyl)methylamino` は入れ子)
        let chain_based = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)));
        // `[(4-chlorobenzyl)methylamino]` も (benzyl を伸ばす読みは phenethyl と書く)
        // (`[4-...benzyl]ethylamino` は PubChem でも入れ子)
        let plain_methyl = |p: &PrefixAst| plain_chain(p) && matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(1)));
        let benzyl_based = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "benzyl"));
        if n_carrier && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && (chain_based(&ps[c - 1]) && plain_chain(&ps[c]) || benzyl_based(&ps[c - 1]) && plain_methyl(&ps[c])) {
            continue;
        }
        // `[(5-cyanohexyl)tosylamino]`, `[(2-chloroethyl)acetylamino]`: 括弧の鎖の基とアシル・スルホニルは N に両方
        let n_acyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "tosyl" | "mesyl" | "acetyl" | "benzoyl")));
        let in_brackets = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end < ps[c - 1].span.end);
        if n_carrier && c == ps.len() - 1 && in_brackets && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && chain_based(&ps[c - 1]) && n_acyl(&ps[c]) {
            continue;
        }
        // `methyloctanoylamino`, `methylbenzoylamino` は methyl(octanoyl)amino (OPSIN と同じ): ロカントのない
        // アルキルをアシルに入れ子にしない
        let acyl = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (
                matches!(x.parent.kind, ParentKind::Chain(_)) && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["oyl"]
                || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "acetyl" | "propionyl" | "butyryl" | "isobutyryl" | "valeryl" | "benzoyl"))))
        };
        if matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "amino") && c == ps.len() - 1 && !bracketed && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && plain_chain(&ps[c - 1]) && acyl(&ps[c]) {
            continue;
        }
        let aryl_group = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "phenethyl")) && x.prefixes.is_empty());
        // `(3-oxopropyl)phenylphosphinic acid`, `methylphenylphosphinate` (CAS `Phosphinic acid, (2-methylpropyl)phenyl-`):
        // 置換基を 2 つ受ける P の酸では、最後のロカントのない phenyl/鎖の基に前の基を入れ子にしない
        let p_acid = matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.starts_with("phosphinic") || d.name.starts_with("phosphinate") || d.name.starts_with("phosphinothio") || d.name.starts_with("phosphinodithio") || d.name.starts_with("phosphinoperoxo") || d.name.starts_with("arsin") || d.name.starts_with("stibin"));
        if p_acid && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && (aryl_group(&ps[c]) || plain_chain(&ps[c])) {
            continue;
        }
        let benzylic = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "benzyl" | "phenethyl")) && x.prefixes.is_empty());
        if n_carrier
            && c == ps.len() - 1
            && !bracketed
            && ps[c - 1].locants.is_empty()
            && ps[c - 1].mult == 1
            && ps[c].locants.is_empty()
            && (plain_chain(&ps[c - 1]) && aryl_group(&ps[c]) || benzylic(&ps[c - 1]) && plain_chain(&ps[c]))
        {
            continue;
        }
        // `butylmethylphenylsilyl`, `p-chlorophenylmethylphenylsiloxy`, `cyclohexylmethylphenylsilyl` (CAS/PubChem・OPSIN):
        // ケイ素などの中心には炭化水素の基を並べるだけ (methylphenyl を tolyl に、phenylmethyl を benzyl にしない)
        let si_carrier = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "silyl" | "stannyl" | "germyl"))
            // `p-chlorophenylmethylphenylsiloxy`: oxy の接頭語の並びの最後が silyl
            || ps[c + 1..].iter().any(|q| q.locants.is_empty() && matches!(&q.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "silyl")))
            || matches!(&s.parent.kind, ParentKind::Ring(d) if matches!(d.name, "silane" | "germane" | "stannane"));
        let hydrocarbyl = |p: &PrefixAst| {
            p.mult == 1
                && p.locants.is_empty()
                && matches!(&p.body, PrefixBody::Subst(x) if x.suffixes.iter().all(|y| y.def.names == ["yl"]) && x.parent.replacements.is_empty() && match &x.parent.kind {
                    ParentKind::Chain(_) | ParentKind::Cycle(_) => true,
                    ParentKind::Group(g) => matches!(g.names[0], "phenyl" | "benzyl" | "methyl" | "ethyl"),
                    ParentKind::Ring(d) => d.smiles.chars().all(|ch| matches!(ch, 'C' | 'c' | '1'..='9' | '=' | '(' | ')')),
                    _ => false,
                })
        };
        // (`phenylethyldimethylsilane` の phenylethyl は入れ子のまま)
        let methyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.iter().all(|y| y.def.names == ["yl"]) && (matches!(x.parent.kind, ParentKind::Chain(1)) || matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "methyl")));
        if si_carrier && !bracketed && (hydrocarbyl(&ps[c - 1]) || ps[c - 1].locants.is_empty() && aryl_group(&ps[c - 1])) && ps[c].locants.is_empty() && (methyl(&ps[c]) || aryl_group(&ps[c])) {
            continue;
        }
        // `3-[(2-hydroxyethyl)phenylamino]`, `[(isopropylamino)phenylmethyl]`: 括弧の接頭語 + ロカントのない phenyl +
        // N の基・鎖の基は、括弧の接頭語も兄弟 (OPSIN と PubChem。CAS は接頭語を並べるだけ)
        let chain_yl = matches!(s.parent.kind, ParentKind::Chain(_)) && s.is_substituent();
        let plain_phenyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "phenyl") && x.prefixes.is_empty());
        if (n_carrier || chain_yl) && c == ps.len() - 1 && bracketed && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && plain_phenyl(&ps[c]) {
            continue;
        }
        // `2-(acetylmethylamino)`, `(benzoylmethylamino)`: アシルを methyl に入れ子にしない (N-アシル-N-メチル。OPSIN と同じ)
        // (`[[2-(5-aminotetrazol-1-yl)acetyl]methylamino]`: 括弧のアシルも N に。OPSIN と同じ)
        let acyl = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Acid(_, AcidForm::Acyl)) && (bracketed || x.prefixes.is_empty()));
        if n_carrier && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && acyl(&ps[c - 1]) && plain_chain(&ps[c]) {
            continue;
        }
        // `N,N-dimethylmethoxyacetamide`: 元素のロカント (N, O, S) の付いた接頭語は、その元素を持たない
        // 鎖や基に入れ子にしない (N,N-di(methylmethoxy) にはしない)
        // (`N-(4-chlorophenyl)sulfonyl` は N-[(4-chlorophenyl)sulfonyl]: 括弧付きは入れ子にする)
        // (`N-biphenyl-4-ylmethyl`, `N-pyridin-2-ylmethyl`: 位置付きの環の yl に続けて書いた methyl は入れ子)
        let ring_yl_joined = joined(c - 1)
            && ps[c - 1].mult == 1
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::Assembly { .. } | ParentKind::Cycle(_) | ParentKind::BenzoHw { .. })
                && x.suffixes.last().is_some_and(|sx| sx.def.names == ["yl"] && !sx.locants.is_empty()));
        // (`N-cyclopentylmethylcarbamoyl`, `N-cyclopropylmethylamino`: シクロアルキルに続けて書いた methyl も入れ子)
        let ring_yl_joined = ring_yl_joined
            || n_carrier
                && joined(c - 1)
                && ps[c - 1].mult == 1
                && ps[c - 1].locants.len() == 1
                && ps[c].locants.is_empty()
                && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Cycle(_)))
                && matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(x.parent.kind, ParentKind::Chain(1)));
        // (`N-pentadecafluorooctanoyl`: ロカントの数が倍数と合わなければ、そのロカントは入れ子全体のもの)
        let el_locs = !bracketed
            && !ring_yl_joined
            && !ps[c - 1].locants.is_empty()
            && ps[c - 1].locants.len() == ps[c - 1].mult as usize
            && ps[c - 1].locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_uppercase()));
        if el_locs {
            let els: Vec<String> = ps[c - 1].locants.iter().map(|l| l.text.chars().take_while(|ch| ch.is_ascii_alphabetic()).collect()).collect();
            let lacks = match &ps[c].body {
                PrefixBody::Subst(x) => match &x.parent.kind {
                    ParentKind::Chain(_) => x.prefixes.is_empty(),
                    ParentKind::Group(g) => x.prefixes.is_empty() && els.iter().all(|e| !g.smiles.contains(e.as_str())),
                    _ => false,
                },
                _ => false,
            };
            // `5-chloro-2-methoxy-N-phenylmethoxycarbonylanilino` (PubChem): ほかの接頭語に数字のロカントがあるのに
            // ロカントのない接頭語は、母体の置換基ではなく前の接頭語の入れ子 (N-(phenylmethoxycarbonyl))
            let numbered = ps.iter().any(|p| p.locants.iter().any(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit())));
            // `4-[N'-phenylmethoxycarbonylcarbamimidoyl]phenyl` (PubChem): 炭素の位置のない基では、続けて書いた
            // alkoxy は前の接頭語を受ける (`N-methylmethoxyacetamide` の methoxy は母体に付く)
            let oxy = matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0].ends_with("oxy")));
            let no_carbon = n_carrier || matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "carbamimidoyl" | "carbamothioyl" | "sulfamoyl"))
                // (`2-(N-phenylmethoxycarbonylanilino)propanoyl`: anilino の環にはロカントなしで付けない。
                // `4-(N-phenylmethoxyacetamido)piperidine` (フェンタニル類) は N-フェニルとメトキシアセチル)
                || aryl_group(&ps[c - 1]) && matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "anilino");
            if lacks && !((numbered || oxy && no_carbon) && ps[c - 1].mult == 1 && ps[c].locants.is_empty() && joined(c - 1)) {
                continue;
            }
        }
        // `N,N-dimethyl-octoxyphosphonamidic acid`: ハイフンで離れた N のロカントのアルキルは、後の鎖の基とは兄弟
        if !joined(c - 1)
            && !ps[c - 1].locants.is_empty()
            && ps[c - 1].locants.iter().all(|l| l.text.starts_with('N'))
            // (`N-(3-cyanobenzyl)-methylglycine`: benzyl も)
            && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "benzyl"))
            && innermost_ref(&ps[c]).is_some_and(|x| matches!(x.parent.kind, ParentKind::Chain(_)) || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenoxy" | "benzyloxy")))
        {
            continue;
        }
        // `N-acetyl-cyclohexylamino`, `N-(butylaminocarbonyl)-cyclohexylamino`: 元素のロカントの接頭語を
        // 炭素環の基に入れ子にすると結合点 (1 位) に付いてしまう。括弧の有無によらず入れ子にしない
        let el_any = !ps[c - 1].locants.is_empty() && ps[c - 1].locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_uppercase()));
        if el_any && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Cycle(_)) && x.prefixes.is_empty() && ps[c].locants.is_empty()) {
            continue;
        }
        // `N-(phenylaminocarbonyl)-methylamino`: 元素のロカントの接頭語は炭素の鎖に入らない (括弧があっても)
        if el_any && !ring_yl_joined && n_carrier && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)) && x.prefixes.is_empty()) {
            continue;
        }
        // `[(4-chlorophenyl)phenylmethylene]`: 環の基をロカントなしの phenyl に入れ子にしない (OPSIN と同じ)
        let ring_sub = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::Cycle(_))
                || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl" | "naphthyl")))
        };
        if c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && aryl_group(&ps[c]) && ring_sub(&ps[c - 1]) {
            continue;
        }
        let mut k = 1;
        // `N,N-diethyl-4-methyl-2-pentynylamine`: N のロカントの接頭語は、番号の付いた鎖の基の連なりには入らない
        let n_loc = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with('N'));
        // `N-methyl-1-phenyl-1H-pyrazol-4-ylamine`: アミンの N- の基は、位置付きの環の yl の連なりにも入らない
        let amine_ring = matches!(s.parent.kind, ParentKind::Amine)
            && matches!(&ps[c].body, PrefixBody::Subst(x) if crate::parser::ring_kind(&x.parent.kind) && x.suffixes.last().is_some_and(|y| y.def.names == ["yl"] && !y.locants.is_empty()));
        if amine_ring && !joined(c - 1) && n_loc(&ps[c - 1]) {
            continue;
        }
        let chain_run = !n_loc(&ps[c - 1]) && !ps[c - 1].locants.is_empty() && innermost_ref(&ps[c]).is_some_and(|x| matches!(x.parent.kind, ParentKind::Chain(_)));
        while k < c && is_sub(c - 1 - k) && linked(c - 1 - k) && !((chain_run || amine_ring) && n_loc(&ps[c - 1 - k])) {
            k += 1;
        }
        // `2-methyl-4-tert-butyldimethylsilyloxypiperidine`: ケイ素に数字の位置はないので、silyl が受けるのは
        // 数字のロカントを持つ最後の接頭語から後ろだけ
        if is_silyl_carrier(&ps[c]) {
            if let Some(i) = (c - k..c).rev().find(|&i| ps[i].locants.iter().any(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit()))) {
                k = c - i;
            }
        }
        sites.push((c, k, joined(c - 1)));
    }
    // `ethylsulfanylmethylsulfanylmethylsulfanylmethylsulfanyl...`: 受ける基が 4 つ以上続くときは、最後の基が
    // 連なりを全部受ける読みだけを試す (内側は再帰で分ける)
    let long_run = (4..=10).contains(&sites.len()) && sites.last().is_some_and(|&(c, k, tight)| tight && c - k < sites[0].0 && ps[c - k].locants.is_empty());
    if long_run {
        sites.drain(..sites.len() - 1);
    }
    if sites.is_empty() || sites.len() > 3 {
        return elem_locant_forward(s).map(|s2| regroup_variants(&s2)).unwrap_or_default();
    }
    // 各 site の選択肢: (連なりの長さ, ロカントを外へ)
    let mut choices: Vec<Vec<(usize, u8)>> = Vec::new();
    for &(c, kmax, tight) in &sites {
        let mut v = Vec::new();
        // carrier の内側にさらに carrier があるか (`sulfanylethyl`): ロカントをその内側の接頭語に移す読みも作る
        let nested = matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.first().is_some_and(is_carrier));
        // ハイフンでつないだ連なり (`1-cyclohexyl-2-oxo-pyrrolidin-3-yl`) は全部を入れる
        // `2-ethyl-2-methylbutylamino`, `2-ethyl-2-methylbutanoylamino`: 数字のロカントを持つ接頭語が
        // 数字の位置のない N の基に残る読みはありえないので、全部を入れる読みを先に
        let digit_locs = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit()));
        let no_digit_parent = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "amino" | "imino" | "carbamoyl" | "sulfamoyl" | "oxy" | "sulfanyl" | "carbonyl" | "sulfonyl"));
        // `tert-butyldimethylsilyloxy`: silyl は前のロカントのないアルキルを全部受ける
        // (先頭のロカント `1-cyclohexyldimethylsilyloxy` は全体の位置: 外へ出す読みを先に)
        let silyl_all = is_silyl_carrier(&ps[c]) && (c - kmax + 1..c).all(|i| ps[i].locants.is_empty());
        let silyl_out = silyl_all && !ps[c - kmax].locants.is_empty();
        // `2-cyano-4-bromophenylethoxy`: 番号の違う接頭語が続けて phenyl の前に並べば、全部がベンゼン環のもの
        // (エチルの 2 位と環の 4 位には分けない。分けるときは phenyl に自分の番号が付く: `2-cyano-2-phenylethyl`)
        let ring_run = tight && kmax > 1 && {
            let locs: Vec<&str> = (c - kmax..c).flat_map(|i| ps[i].locants.iter().map(|l| l.text.as_str())).collect();
            let distinct = locs.iter().collect::<std::collections::BTreeSet<_>>().len() == locs.len();
            let short_kind = |k: &ParentKind| matches!(k, ParentKind::Chain(1 | 2)) || matches!(k, ParentKind::Group(g) if matches!(g.names[0], "ethoxy" | "methoxy"));
            // (phenyl が独立した接頭語で、エチルが母体のときも)
            let short = matches!(&ps[c].body, PrefixBody::Subst(x) if short_kind(&x.parent.kind)) || c == ps.len() - 1 && s.is_substituent() && short_kind(&s.parent.kind);
            (c - kmax..c).all(|i| !ps[i].locants.is_empty())
                && distinct
                && locs.iter().all(|l| matches!(*l, "2" | "3" | "4" | "5" | "6"))
                && short
                && innermost_ref(&ps[c]).is_some_and(|x| matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phenyl" | "benzyl")))
        };
        let ks: Vec<usize> = if ring_run {
            (1..=kmax).rev().collect()
        } else if long_run {
            vec![kmax]
        } else if silyl_all || tight && no_digit_parent && c == ps.len() - 1 && (c - kmax..c).all(|i| digit_locs(&ps[i])) {
            (1..=kmax).rev().collect()
        } else {
            ((if tight { 1 } else { kmax })..=kmax).collect()
        };
        for k in ks {
            if silyl_out && k == kmax {
                v.push((k, 1));
            }
            v.push((k, 0));
            // ロカントのない長い連なりは読みが 1 つ (段ごとに候補が増えないように)
            if long_run {
                continue;
            }
            // `2-ethylsulfanylethyl` = 2-(ethylsulfanyl)ethyl
            if nested && !ps[c - k].locants.is_empty() {
                v.push((k, 2));
            }
            v.push((k, 1));
        }
        // 使わない (k = 0): 後ろの site が丸ごと取り込んで内側で入れ子にする
        // (`3-(4-chlorophenyl)sulfanylpropanoylamino`)
        if sites.len() > 1 {
            v.push((0, 0));
        }
        choices.push(v);
    }
    let mut out = Vec::new();
    let mut idx = vec![0usize; sites.len()];
    'outer: loop {
        // 連なりが重ならないこと
        let mut ok = true;
        let mut prev_c: Option<usize> = None;
        let mut used = 0;
        for w in 0..sites.len() {
            let (c, _, _) = sites[w];
            let (k, _) = choices[w][idx[w]];
            if k == 0 {
                continue;
            }
            used += 1;
            if prev_c.is_some_and(|pc| c - k <= pc) {
                ok = false;
            }
            prev_c = Some(c);
        }
        // 使わなかった site が、取り込む側の範囲に丸ごと入っていること
        for w in 0..sites.len() {
            if choices[w][idx[w]].0 != 0 {
                continue;
            }
            let c0 = sites[w].0;
            let covered = (w + 1..sites.len()).any(|x| {
                let (k, _) = choices[x][idx[x]];
                k > 0 && sites[x].0 - k < c0
            });
            if !covered {
                ok = false;
            }
        }
        if used == 0 {
            ok = false;
        }
        // 内側の接頭語にロカントを移す読みは、その接頭語にロカントがないときだけ
        for w in 0..sites.len() {
            if choices[w][idx[w]].1 == 2 && !innermost_prefix(&mut ps[sites[w].0].clone()).locants.is_empty() {
                ok = false;
            }
        }
        // `1-oxo-1-phenylmethoxypropan-2-yl`: 1 炭素の carrier (methoxy, methyl) の中の 1 は意味がない。
        // ロカントを内側に残す読みは作らない (1-(phenylmethoxy))
        for w in 0..sites.len() {
            let (k, mode) = choices[w][idx[w]];
            let c = sites[w].0;
            let one_c = matches!(&ps[c].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "methoxy" | "methyl" | "methylthio" | "methylsulfanyl"))
                || matches!(x.parent.kind, ParentKind::Chain(1)) && x.suffixes.len() == 1 && x.suffixes[0].def.names == ["yl"]));
            // (`1-phenylmethoxycarbonylindazole`: methoxycarbonyl も同じ)
            let one_c = one_c
                || matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "carbonyl")
                    && x.prefixes.len() == 1
                    && x.prefixes[0].locants.is_empty()
                    && matches!(&x.prefixes[0].body, PrefixBody::Subst(y) if y.prefixes.is_empty() && matches!(&y.parent.kind, ParentKind::Group(g) if g.names[0] == "methoxy")));
            // `1-benzyloxymethylindazole`: 1 は methyl の中の位置ではない (1-(benzyloxy)methyl ではなく 1-((benzyloxy)methyl))
            let on_methyl = matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(1)) && x.prefixes.len() == 1 && x.prefixes[0].locants.is_empty()
                // (`1-Boc-piperidin-4-ylmethyl`, `1-phenylethoxymethyl` の 1 は内側の基の位置)
                && matches!(&x.prefixes[0].body, PrefixBody::Subst(y) if y.prefixes.is_empty() && matches!(&y.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "oxy" | "thio" | "sulfanyl" | "sulfinyl" | "sulfonyl" | "carbonyl"))));
            if k == 1 && mode != 1 && on_methyl && ps[c - 1].mult == 1 && ps[c].locants.is_empty() && !ps[c - 1].locants.is_empty() && ps[c - 1].locants.iter().all(|l| l.text == "1") {
                ok = false;
            }
            // (`1-phenyl-1H-pyrazol-4-ylmethoxymethyl`: 連なりの中に番号のない位置付きの環の yl があれば、1 はその環のもの)
            let ring_head = k > 1 && ps[c - k + 1..c].iter().any(|p| p.locants.is_empty() && innermost_ref(p).is_some_and(located_ring_yl));
            if k > 0 && mode == 0 && one_c && !ring_head && ps[c].locants.is_empty() && !ps[c - k].locants.is_empty() && ps[c - k].locants.iter().all(|l| l.text == "1") {
                ok = false;
            }
        }
        // `2-(3-tert-butyldiphenylsilyloxyphenyl)oxolane`: ケイ素に数字の位置はなく、diphenyl の片方だけに付く
        // 置換基もない。ロカントを silyl の内側に残す読みは作らない
        for w in 0..sites.len() {
            let (k, mode) = choices[w][idx[w]];
            let c = sites[w].0;
            if k == 1
                && mode == 0
                && ps[c - 1].mult == 1
                && ps[c - 1].locants.iter().any(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit()))
                && matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty())
                && matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "silyl") && x.prefixes.first().is_some_and(|p| p.mult == 2 && p.locants.is_empty()))
            {
                ok = false;
            }
        }
        // `4-(1-ethyl-4-hydroxypiperidin-4-ylmethoxy)benzoic acid`: 1 炭素の母体に数字のロカントはいらないので、
        // 位置付きの環の yl の前の接頭語はどれも環のもの
        let one_c_parent = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "methoxy" | "methyl")) || matches!(s.parent.kind, ParentKind::Chain(1));
        if one_c_parent {
            for w in 0..sites.len() {
                let (k, _) = choices[w][idx[w]];
                let (c, kmax, _) = sites[w];
                let located_yl = matches!(&ps[c].body, PrefixBody::Subst(x) if x.suffixes.last().is_some_and(|y| y.def.names == ["yl"] && !y.locants.is_empty()));
                let digit = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|ch: char| ch.is_ascii_digit()));
                // (`1-phenyl-3-methoxycarbonylpiperidin-4-ylmethyl`: 番号のない続きの carbonyl は前の methoxy のもの)
                if k > 0 && k < kmax && c == ps.len() - 1 && located_yl && ps[c].locants.is_empty() && digit(&ps[c - kmax]) && (c - kmax..c).all(|i| digit(&ps[i]) || ps[i].locants.is_empty()) {
                    ok = false;
                }
            }
        }
        if ok {
            let mut np: Vec<PrefixAst> = Vec::new();
            let mut i = 0;
            let mut si = 0;
            while i < ps.len() {
                while si < sites.len() && choices[si][idx[si]].0 == 0 {
                    si += 1;
                }
                if si < sites.len() {
                    let (c, _, _) = sites[si];
                    let (k, mode) = choices[si][idx[si]];
                    if i == c - k {
                        let mut absorbed: Vec<PrefixAst> = ps[c - k..c].to_vec();
                        let mut carrier = ps[c].clone();
                        carrier.span = ps[c - k].span.start..ps[c].span.end;
                        // mode 1: ロカントと倍数を carrier へ。mode 2: 一番内側の carrier 接頭語へ
                        let target: &mut PrefixAst = if mode == 2 { innermost_prefix(&mut carrier) } else { &mut carrier };
                        if mode != 0 {
                            // `2-dichloroacetamido`, `2-bis(2-methoxyphenyl)phosphanyl` (PubChem): ロカントの数が倍数と
                            // 合わなければ倍数は内側のもの (2-(dichloroacetamido))。ロカントだけを外へ
                            let n_loc = absorbed[0].locants.len();
                            let keep_mult = absorbed[1..].iter().all(|p| !is_carrier(p)) && n_loc > 0 && n_loc != absorbed[0].mult as usize;
                            target.locants = std::mem::take(&mut absorbed[0].locants);
                            if !keep_mult {
                                target.mult = absorbed[0].mult;
                                target.mult_form = absorbed[0].mult_form;
                                absorbed[0].mult = 1;
                                absorbed[0].mult_form = MultForm::None;
                            }
                        }
                        let inner = innermost(target);
                        let tail = std::mem::take(&mut inner.prefixes);
                        inner.prefixes = absorbed;
                        inner.prefixes.extend(tail);
                        np.push(carrier);
                        i = c + 1;
                        si += 1;
                        continue;
                    }
                }
                np.push(ps[i].clone());
                i += 1;
            }
            let mut v = s.clone();
            v.prefixes = np;
            // (`3-chloropropoxyacetophenone`, `4-butoxyethoxybenzoic acid`: 1 より大きいロカントは、外のものなら
            // 内側の鎖は末端に付き、内側のものでも末端なので、末端の規則を使ってよい)
            let moved = (0..sites.len()).any(|w| {
                let (k, mode) = choices[w][idx[w]];
                let ls = &ps[sites[w].0 - k].locants;
                k != 0 && mode != 0 && !ls.is_empty() && !ls.iter().all(|l| l.text.parse::<u32>().is_ok_and(|x| x >= 3))
            });
            out.push((v, moved));
            if out.len() >= 24 {
                break 'outer;
            }
        }
        // 次の組み合わせ
        let mut w = 0;
        loop {
            if w == idx.len() {
                break 'outer;
            }
            idx[w] += 1;
            if idx[w] < choices[w].len() {
                break;
            }
            idx[w] = 0;
            w += 1;
        }
    }
    // `2-ethyl-N-methylpentanoylamino` (PubChem `2-ethyl-N-methylpentanamido`): 数字のロカントの接頭語と
    // アシルの間の N- の接頭語を前に出した並びでも入れ子を試す
    if let Some(s2) = elem_locant_forward(s) {
        out.extend(regroup_variants(&s2));
    }
    out
}

/// [数字のロカントの接頭語, 元素のロカントの接頭語, 続けて書いた担い手] → [元素, 数字, 担い手] (span は並べ替えに合わせる)。
fn elem_locant_forward(s: &SubstAst) -> Option<SubstAst> {
    let ps = &s.prefixes;
    let is_elem = |l: &Locant| l.text.starts_with(|c: char| c.is_ascii_uppercase());
    let is_num = |l: &Locant| l.text.starts_with(|c: char| c.is_ascii_digit());
    let elem = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(is_elem);
    let numeric = |p: &PrefixAst| !p.locants.is_empty() && p.locants.iter().all(is_num);
    let acyl_carrier = |p: &PrefixAst| {
        is_carrier(p)
            && matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Acid(_, AcidForm::Acyl))
                || x.suffixes.last().is_some_and(|sx| sx.def.names.iter().any(|n| n.ends_with("oyl") || n.ends_with("carbonyl"))))
    };
    // `N,4,4-trimethylhexanamido`, `N,3-dimethylthiophene-2-carboxamido` (PubChem): 元素と数字のロカントを
    // 一つに書いた接頭語は、数字の分 (アシルに入れ子) と元素の分 (外) に分ける
    for i in 0..ps.len().saturating_sub(1) {
        let p = &ps[i];
        let (ne, nn) = (p.locants.iter().filter(|l| is_elem(l)).count(), p.locants.iter().filter(|l| is_num(l)).count());
        if ne == 0 || nn == 0 || ne + nn != p.locants.len() || p.mult as usize != p.locants.len() || !matches!(p.body, PrefixBody::Subst(_)) {
            continue;
        }
        if !acyl_carrier(&ps[i + 1]) || p.span.end != ps[i + 1].span.start || p.span.end - p.span.start < 2 {
            continue;
        }
        let form = |n: usize| if n == 1 { MultForm::None } else { p.mult_form };
        let mid = p.span.start + 1;
        let mut num = p.clone();
        num.locants = p.locants.iter().filter(|l| is_num(l)).cloned().collect();
        num.mult = nn as u32;
        num.mult_form = form(nn);
        let mut el = p.clone();
        el.locants = p.locants.iter().filter(|l| is_elem(l)).cloned().collect();
        el.mult = ne as u32;
        el.mult_form = form(ne);
        // 元素の分は、アシルに続けて書いた数字のロカントの接頭語の連なりの前へ (`6-(...)-N,4,4-trimethylhexanamido`)
        let mut j = i;
        while j > 0 && numeric(&ps[j - 1]) && matches!(ps[j - 1].body, PrefixBody::Subst(_)) && ps[j - 1].span.end + 1 >= ps[j].span.start {
            j -= 1;
        }
        let floor = if j > 0 { ps[j - 1].span.end + 2 } else { 0 };
        let mut s2 = s.clone();
        if j == i {
            el.span = p.span.start..mid;
            num.span = mid..p.span.end;
            s2.prefixes.splice(i..=i, [el, num]);
        } else {
            // 前後の接頭語とつながらない位置に置く
            if ps[j].span.start < floor + 3 {
                continue;
            }
            let at = ps[j].span.start - 3;
            el.span = at..at + 1;
            s2.prefixes[i] = num;
            s2.prefixes.insert(j, el);
        }
        return Some(s2);
    }
    for i in 1..ps.len().saturating_sub(1) {
        // `2-chloro-N-ethenyl-3-methylbutanoylamino`: N- の接頭語の後ろにも数字のロカントの接頭語が続くことがある
        let mut c = i + 1;
        while c + 1 < ps.len() && numeric(&ps[c]) && matches!(ps[c].body, PrefixBody::Subst(_)) && ps[c - 1].span.end + 1 == ps[c].span.start {
            c += 1;
        }
        if !(numeric(&ps[i - 1]) && elem(&ps[i]) && acyl_carrier(&ps[c]) && ps[c - 1].span.end == ps[c].span.start) {
            continue;
        }
        if !matches!(ps[i - 1].body, PrefixBody::Subst(_)) || !matches!(ps[i].body, PrefixBody::Subst(_)) {
            continue;
        }
        // 数字のロカントの接頭語の連なり全体の前へ (`3-ethoxy-4-(...)-N-methylbutanamido`)
        let mut j = i - 1;
        while j > 0 && numeric(&ps[j - 1]) && matches!(ps[j - 1].body, PrefixBody::Subst(_)) && ps[j - 1].span.end + 1 >= ps[j].span.start {
            j -= 1;
        }
        let mut s2 = s.clone();
        let (q, c) = (ps[i].clone(), ps[i].span.end);
        let delta = c - ps[i - 1].span.end;
        let mut q2 = q.clone();
        q2.span = ps[j].span.start..ps[j].span.start + (q.span.end - q.span.start);
        for t in (j..i).rev() {
            let mut p2 = ps[t].clone();
            p2.span = ps[t].span.start + delta..ps[t].span.end + delta;
            s2.prefixes[t + 1] = p2;
        }
        s2.prefixes[j] = q2;
        return Some(s2);
    }
    None
}

fn build_subst_plain(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    // CAS `1,1,1-triethylsilyl`: 単核の基の原子を 1 と書く (ロカント 1 を複数並べたときだけ)
    let ones = s.prefixes.iter().any(|p| p.locants.len() >= 2 && p.locants.iter().all(|l| l.text == "1"));
    let prev = SI_GROUP_ONE.with(|c| c.replace(ones));
    let r = build_subst_plain_inner(s, ctx);
    SI_GROUP_ONE.with(|c| c.set(prev));
    r
}

fn build_subst_plain_inner(s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    // 基 (`benzyl`) は結合点を持っているので、結合点を作る接尾語 (`sulfonyl`) は付かない
    if matches!(s.parent.kind, ParentKind::Group(_)) && s.suffixes.iter().any(|x| x.def.attach_order.is_some()) {
        return Err(BuildError::Semantic("group with a substituent suffix".into()));
    }
    let conj = matches!(s.parent.kind, ParentKind::Conjunctive { .. });
    let mut f = if let ParentKind::Conjunctive { ring, chain, at, mult } = &s.parent.kind {
        build_conjunctive(s, ring, chain, at, *mult, ctx)?
    } else {
        let mut f = build_parent(&s.parent, s, ctx)?;
        // (`aporphine` などの慣用の番号はそのまま)
        if match &s.parent.kind {
            ParentKind::Ring(d) => !matches!(d.name, "aporphine" | "noraporphine" | "triptycene"),
            ParentKind::Fused { .. } => true,
            _ => false,
        } {
            fusion::interior_labels(&mut f);
        }
        f
    };
    // PubChem `2,4-dimethylacetophenone`: 環の番号に ' のある母体で、' のない番号が 1 つでも当てはまらなければ
    // 全部 ' 付きと読む (2 は側鎖でなく 2')
    let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
    let primed = |t: &str| digits(t) && f.find_label(t).is_none() && f.find_label(&format!("{t}'")).is_some();
    let s_owned;
    let s = if s.prefixes.iter().flat_map(|p| p.locants.iter()).any(|l| primed(&l.text)) {
        let mut c = s.clone();
        for p in c.prefixes.iter_mut() {
            for l in p.locants.iter_mut() {
                if digits(&l.text) && f.find_label(&format!("{}'", l.text)).is_some() {
                    l.text = format!("{}'", l.text);
                }
            }
        }
        s_owned = c;
        &s_owned
    } else {
        s
    };
    // `4,4'-dichlorodiphenylamine`, `3,3'-dichloro-4,4'-bis(...)diphenylmethane`: 母体に無い番号は、ロカントのない
    // di の基 (phenyl) の 1 つ目 (プライムなし) と 2 つ目 (プライム) のもの。tri (`4,4',4''-...triphenylmethane`) は 3 つ目が ''
    let s_dup;
    let s = {
        let num = |t: &str| {
            let b = t.trim_end_matches('\'');
            t.len() - b.len() <= 2 && !b.is_empty() && b.chars().all(|c| c.is_ascii_digit())
        };
        let dup = s.prefixes.iter().position(|p| {
            matches!(p.mult, 2 | 3) && p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.is_substituent() && !matches!(x.parent.kind, ParentKind::Chain(_)) && !matches!(&x.parent.kind, ParentKind::Group(g) if g.labels.is_none()))
        });
        let others: Vec<usize> = (0..s.prefixes.len()).filter(|&i| Some(i) != dup).collect();
        let ok = dup.is_some()
            && !others.is_empty()
            && others.iter().all(|&i| {
                let p = &s.prefixes[i];
                matches!(p.body, PrefixBody::Subst(_))
                    && !p.locants.is_empty()
                    && p.locants.len() == p.mult as usize
                    && p.locants.iter().all(|l| num(&l.text) && l.text.len() - l.text.trim_end_matches('\'').len() < s.prefixes[dup.unwrap()].mult as usize)
            })
            && others.iter().flat_map(|&i| s.prefixes[i].locants.iter()).all(|l| atom_at(&f, l).is_err());
        if let (true, Some(d)) = (ok, dup) {
            let mut c = s.clone();
            let PrefixBody::Subst(x) = &s.prefixes[d].body else { unreachable!() };
            let k = s.prefixes[d].mult as usize;
            let mut xs: Vec<Box<SubstAst>> = vec![x.clone(); k];
            for &i in &others {
                let p = &s.prefixes[i];
                let primes = |l: &Locant| l.text.len() - l.text.trim_end_matches('\'').len();
                for (np, dst) in xs.iter_mut().enumerate() {
                    let mut ls: Vec<Locant> = p.locants.iter().filter(|l| primes(l) == np).cloned().collect();
                    if ls.is_empty() {
                        continue;
                    }
                    for l in ls.iter_mut() {
                        l.text = l.text.trim_end_matches('\'').to_string();
                    }
                    let mut q = p.clone();
                    q.mult = ls.len() as u32;
                    if q.mult == 1 {
                        q.mult_form = MultForm::None;
                    } else if q.mult_form == MultForm::None {
                        q.mult_form = MultForm::Basic;
                    }
                    q.locants = ls;
                    dst.prefixes.push(q);
                }
            }
            let mut pa = s.prefixes[d].clone();
            pa.mult = 1;
            pa.mult_form = MultForm::None;
            c.prefixes = xs
                .into_iter()
                .map(|x| {
                    let mut q = pa.clone();
                    q.body = PrefixBody::Subst(x);
                    q
                })
                .collect();
            s_dup = c;
            &s_dup
        } else {
            s
        }
    };
    // `O21-acetyl-3beta,21-dihydroxy...`, `N-methyl-4-aminobenzoic acid`: 元素のロカントの接頭語が
    // 後の hydroxy / amino の原子を指すなら、その後に付ける
    let s_moved;
    let s = {
        let el_loc = |p: &PrefixAst| matches!(p.body, PrefixBody::Subst(_)) && !p.locants.is_empty() && p.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
        let bare_carrier = |x: &SubstAst| x.prefixes.is_empty() && x.suffixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "hydroxy" | "amino" | "sulfanyl" | "mercapto"));
        // `N,O-diacetyl-(2-hydroxyethyl)amine`: その基を持つ置換基でも
        let carrier = |p: &PrefixAst| {
            matches!(&p.body, PrefixBody::Subst(x) if bare_carrier(x) || x.prefixes.iter().any(|q| matches!(&q.body, PrefixBody::Subst(y) if bare_carrier(y))))
        };
        let first_el = s.prefixes.iter().position(el_loc);
        let wants = first_el.is_some_and(|i| s.prefixes[i + 1..].iter().any(carrier))
            && s.prefixes.iter().filter(|p| el_loc(p)).any(|p| p.locants.iter().any(|l| atom_at(&f, l).is_err()));
        if wants {
            let mut c = s.clone();
            let (moved, mut rest): (Vec<PrefixAst>, Vec<PrefixAst>) = c.prefixes.drain(..).partition(|p| el_loc(p));
            // hydro と橋 (`...octahydro-3a,6-sulfanoisoindole`) は母体のすぐ前に残す
            let i = rest.iter().rposition(|p| matches!(p.body, PrefixBody::Subst(_))).map_or(0, |i| i + 1);
            rest.splice(i..i, moved);
            c.prefixes = rest;
            s_moved = c;
            &s_moved
        } else {
            s
        }
    };
    // CAS 旧形式 `4-pregnene`, `5,7-pregnadiene`, `1,3,5(10)-estratriene-16-one`: 母体の前のロカントは不飽和の位置
    let s_unsat;
    let s = match &s.front_locants {
        Some(fl)
            if matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some())
                && !s.parent.unsat.is_empty()
                && s.parent.unsat.iter().all(|u| u.locants.is_empty())
                && s.parent.unsat.iter().map(|u| u.mult as usize).sum::<usize>() == fl.len()
                && s.suffixes.iter().all(|x| !x.locants.is_empty() || x.def.attach_order.is_some()) =>
        {
            let mut c = s.clone();
            let mut it = fl.iter().cloned();
            for u in c.parent.unsat.iter_mut() {
                u.locants = it.by_ref().take(u.mult as usize).collect();
            }
            c.front_locants = None;
            s_unsat = c;
            &s_unsat
        }
        _ => s,
    };
    // ステロイド・ヌクレオシドの母体ではロカントを省略しない (`cholestanone`, `stigmastenol`, `bromocytidine` は
    // 位置が決まらない。PubChem の構造も 1' 位などまちまち)
    // (テルペンの `2-pinanol`, `3-pinanone` は CAS の前置のロカント)
    if matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some() && !matches!(d.name, "pinane" | "carane" | "menthane" | "bornane" | "norpinane") || matches!(d.name, "cardenolide" | "bufadienolide") || d.labels.contains("O4'"))
        && (s.parent.unsat.iter().any(|u| u.locants.is_empty())
            || s.suffixes.iter().any(|x| x.locants.is_empty() && x.def.attach_order.is_none())
            || s.prefixes.iter().any(|p| p.locants.is_empty() && matches!(p.body, PrefixBody::Subst(_) | PrefixBody::Hydro | PrefixBody::Bridge(_))))
    {
        return Err(BuildError::Locant("locants omitted on a steroid or nucleoside parent".into()));
    }
    // 旧 CAS の `toluene-2,4-diamine`: toluene の接尾語は位置を書いたものだけ
    if matches!(&s.parent.kind, ParentKind::Ring(d) if matches!(d.name, "toluene" | "coumarin") && d.allow_suffix) && s.suffixes.iter().any(|x| x.locants.is_empty()) {
        return Err(BuildError::Locant("suffix without locant on toluene or coumarin".into()));
    }
    // deoxy: その位置の OH を外す (番号が詰まるので、ほかの操作より先に)
    for pre in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Deoxy)) {
        let locs: Vec<Locant> = if pre.locants.is_empty() {
            if pre.mult != 1 {
                return Err(BuildError::Locant("deoxy without locants".into()));
            }
            vec![Locant { text: "2'".into(), span: pre.span.clone(), lambda: None }]
        } else {
            pre.locants.clone()
        };
        for l in &locs {
            let a = atom_at(&f, l)?;
            let o = f
                .neighbors(a)
                .into_iter()
                .find(|&o| f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1 && f.bond_order(a, o) == 1)
                .ok_or_else(|| BuildError::Semantic(format!("no OH to remove at {}", l.text)))?;
            f.remove_atom(o);
        }
    }
    let mut unsat = if conj { vec![] } else { s.parent.unsat.clone() };
    let mut suffixes = if conj { vec![] } else { s.suffixes.clone() };

    // 母体の前のロカント (`2-propanol`) を接尾語か不飽和に回す
    if let Some(front) = s.front_locants.as_ref().filter(|_| !conj) {
        let n = front.len() as u32;
        // 置換基 `2-propenyl` (CAS, 1979) は prop-2-en-1-yl: 結合点は 1 位で、前のロカントは不飽和のもの
        // `2-propenoic acid`, `9-octadecenoic acid` (CAS): 末端の接尾語 (oic acid, al, nitrile) は 1 位なので
        // 前のロカントは不飽和のもの
        // `2-butenol`, `3-tetradecenol`, `2-cyclohexenol` (OPSIN と同じ): 不飽和にロカントがなければ
        // 前のロカントは不飽和のもの (but-2-en-1-ol)。接尾語は最小の位置
        let yl_chain = (matches!(s.parent.kind, ParentKind::Chain(_))
            && suffixes.iter().all(|x| x.def.attach_order.is_some() || (x.def.mode == SufMode::Terminal && x.locants.is_empty()))
            || suffixes.iter().all(|x| x.def.charge == 0 && x.mult == 1 && x.locants.is_empty()) && !suffixes.is_empty())
            && unsat.iter().any(|u| u.locants.is_empty() && u.mult == n);
        if yl_chain {
            if let Some(u) = unsat.iter_mut().find(|u| u.locants.is_empty() && u.mult == n) {
                u.locants = front.clone();
            }
        } else if let Some(sx) = suffixes.iter_mut().find(|x| x.locants.is_empty() && x.mult == n) {
            sx.locants = front.clone();
            // `4(3H)-quinazolinone` の付加水素
            for l in sx.locants.iter_mut() {
                if let Some((a, h)) = l.text.clone().split_once('(') {
                    if let Some(h) = h.strip_suffix(')') {
                        let base = l.span.start;
                        let mut off = base + a.len() + 1;
                        for x in h.split(',') {
                            if let Some(loc) = x.strip_suffix('H') {
                                let sp = if off + x.len() <= l.span.end { off..off + x.len() } else { l.span.clone() };
                                sx.added_h.push(Locant { text: loc.to_string(), span: sp, lambda: None });
                            }
                            off += x.len() + 1;
                        }
                        if base + a.len() <= l.span.end {
                            l.span = base..base + a.len();
                        }
                        l.text = a.to_string();
                    }
                }
            }
        } else if let Some(u) = unsat.iter_mut().find(|u| u.locants.is_empty() && u.mult == n) {
            u.locants = front.clone();
        } else {
            return Err(BuildError::Locant("locants before parent have nothing to apply to".into()));
        }
    }

    // 環の橋 (`9,10-[1,2]benzenoanthracene`) の原子には hydro や指示水素が付くので先に足す
    let starts = ring_bridges(&mut f, s)?;

    // 指示水素・hydro (Kekulé 化の前提なので先に)。指示水素を先に置いてから hydro の位置を選ぶ
    for pre in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::IndicatedH)) {
        let mut ih_atoms = Vec::new();
        for l in &pre.locants {
            let a = atom_at(&f, l)?;
            f.atoms[a].sat = true;
            f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
            ih_atoms.push(a);
        }
        f.annotate(pre.span.clone(), AnnotationKind::Hydrogen, ih_atoms, vec![]);
    }
    let body_span = |pre: &PrefixAst| -> Span {
        match pre.locants.last() {
            Some(l) if l.span.end + 1 < pre.span.end => (l.span.end + 1)..pre.span.end,
            _ => pre.span.clone(),
        }
    };
    for pre in &s.prefixes {
        match pre.body {
            PrefixBody::IndicatedH => {
                // `5H-benzo[d][1,3,2]benzodioxaphosphocine` (Lexichem): 規則の番号の 5 は O。別の番号付けの印
                for l in &pre.locants {
                    if let Ok(a) = atom_at(&f, l) {
                        if f.atoms[a].mancude && matches!(f.atoms[a].elem.as_str(), "O" | "S" | "Se" | "Te") && f.atoms[a].charge == 0 && f.atoms[a].lambda.is_none() && !f.wants_double(a) {
                            HYDRO_ON_DIVALENT.with(|c| c.set(true));
                        }
                    }
                }
            }
            // `perhydro`: 残りの二重結合を全部なくす
            PrefixBody::Hydro if pre.mult == 0 => {
                let mut hs = Vec::new();
                for a in 0..f.atoms.len() {
                    if f.wants_double(a) {
                        f.atoms[a].sat = true;
                        hs.push(a);
                    }
                }
                f.annotate(pre.span.clone(), AnnotationKind::Hydrogen, hs, vec![]);
            }
            PrefixBody::Hydro => {
                if pre.locants.is_empty() {
                    // 接尾語の位置と付加水素 (`-4a(2H)-ol`, `-6(2H)-yl`) で飽和になる原子は除いて選ぶ
                    let cands: Vec<usize> = default_order(&f).into_iter().filter(|&a| f.wants_double(a)).collect();
                    let mut reserved: Vec<usize> = Vec::new();
                    for sx in suffixes.iter().filter(|sx| !sx.added_h.is_empty()) {
                        for l in sx.locants.iter().chain(&sx.added_h) {
                            if let Ok(a) = atom_at(&f, l) {
                                reserved.push(a);
                            }
                        }
                    }
                    // `hexahydropyrido[2,1-c][1,4]oxazine-3,4-dione`: =O の原子も後回しにする。ただし残る
                    // mancude の原子が奇数になるとき (`tetrahydronaphthalen-1-one`) は =O の原子も hydro に数える
                    let mut keto: Vec<usize> = Vec::new();
                    for sx in suffixes.iter().filter(|sx| sx.added_h.is_empty() && sx.def.mode != SufMode::AddGroup && sx.def.groups.iter().any(|g| g.1 >= 2)) {
                        keto.extend(sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|a| cands.contains(a) && !reserved.contains(a)));
                    }
                    // 環状イミド・無水物 (`tetrahydrofuro[3,4-c]pyrrole-1,3-dione`, `4,6-dioxotetrahydropyrrolo[3,4-c]pyrrole`):
                    // =O の 2 炭素とそのあいだの N/O は hydro に数えない。残りと 1 つ違いなら全飽和
                    // 置換基が 2 つ付く環の炭素と置換された N も数えない読みで、ちょうど全部になるとき
                    // (`2,2,5-trimethyl-1-phenylhexahydropyrrolo[3,2-c]pyridine`)
                    if pre.mult >= 4 && reserved.is_empty() {
                        let sub = |want: &dyn Fn(&SubstAst) -> bool| -> Vec<usize> {
                            s.prefixes.iter().filter(|q| matches!(&q.body, PrefixBody::Subst(x) if want(x))).flat_map(|q| q.locants.iter().filter_map(|l| atom_at(&f, l).ok())).filter(|a| cands.contains(a)).collect()
                        };
                        let is_oxo = |x: &SubstAst| matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "oxo");
                        let mut co = sub(&is_oxo);
                        co.extend(keto.iter().copied());
                        co.retain(|&a| f.atoms[a].elem == "C");
                        let mid = (0..f.atoms.len()).find(|&m| f.atoms[m].scope == 0 && f.atoms[m].mancude && matches!(f.atoms[m].elem.as_str(), "N" | "O") && f.neighbors(m).iter().filter(|x| co.contains(x)).count() == 2);
                        let imide = co.len() == 2 && mid.is_some_and(|m| (pre.mult as usize..=pre.mult as usize + 1).contains(&(cands.len() - 2 - usize::from(cands.contains(&m)))));
                        let others = sub(&|x| !is_oxo(x));
                        let mut gem: Vec<usize> = others.iter().copied().filter(|a| f.atoms[*a].elem == "C" && others.iter().filter(|b| *b == a).count() == 2).collect();
                        gem.sort();
                        gem.dedup();
                        let ns = others.iter().filter(|a| f.atoms[**a].elem == "N").count();
                        let full = co.is_empty() && !gem.is_empty() && cands.len() == pre.mult as usize + gem.len() + ns;
                        if imide || full {
                            for &a in &cands {
                                f.atoms[a].sat = true;
                            }
                            ctx.feature(FeatureKind::LocantOmitted("hydro".into()), pre.span.clone(), DialectSet::ALL, "hydro locants omitted");
                            continue;
                        }
                    }
                    let rest = cands.len() as i64 - pre.mult as i64 - keto.len() as i64;
                    // `5-methyldihydrofuran-2-one`, `dihydropyran-3-one` (PubChem): O か S が 1 つの単環で、=O と hydro の
                    // ほかに原子が 1 つだけ残るなら、それは省略された付加水素の位置 (全部飽和)
                    let pyran3 = rest == 2 && keto.len() == 1 && cands.len() == 5 && matches!(f.atoms[keto[0]].label.as_str(), "3" | "5");
                    if pre.mult == 2 && keto.len() == 1 && (rest == 1 || pyran3) {
                        let ring: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].mancude).collect();
                        let hetero: Vec<&str> = ring.iter().map(|&a| f.atoms[a].elem.as_str()).filter(|e| *e != "C").collect();
                        if ring.len() <= 6 && matches!(hetero.as_slice(), ["O"] | ["S"]) {
                            for &a in &cands {
                                f.atoms[a].sat = true;
                            }
                            continue;
                        }
                    }
                    // =O の隣の置換された N は、ケトンの (省略された) 付加水素で飽和する: hydro に数えない
                    // (`1-acetyl-4-benzylhexahydro-2H-pyrrolo[3,2-b]azepin-5-one` は 4H + 2H + hexahydro で全飽和)
                    let mut keto_nbr: Vec<usize> = Vec::new();
                    if !keto.is_empty() && rest >= 0 && rest % 2 == 0 {
                        for &k in &keto {
                            keto_nbr.extend(f.neighbors(k).into_iter().filter(|&x| f.atoms[x].elem == "N" && cands.contains(&x)));
                        }
                        reserved.extend(keto);
                    }
                    // 置換基の付く環の N と、R/S の付く原子は sp3 なので先に選ぶ
                    // (`(3aR,8aR)-4-benzyl-1-benzoylhexahydro-2H-pyrrolo[3,2-b]azepin-5-one` は全飽和)
                    let mut prefer: Vec<usize> = Vec::new();
                    for q in s.prefixes.iter().filter(|q| matches!(q.body, PrefixBody::Subst(_))) {
                        prefer.extend(q.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|&a| f.atoms[a].elem != "C"));
                    }
                    // 結合点 (`-5-yl`) の環の N も同じ
                    for sx in suffixes.iter().filter(|sx| sx.def.mode == SufMode::AddGroup || sx.def.groups.is_empty()) {
                        prefer.extend(sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|&a| f.atoms[a].elem != "C"));
                    }
                    for st in s.stereo.iter().filter(|st| matches!(st.desc.as_str(), "R" | "S" | "R*" | "S*" | "RS" | "SR")) {
                        if let Some(l) = &st.locant {
                            prefer.extend(atom_at(&f, l).ok());
                        }
                    }
                    // 橋・置換基・`-ium` の付く環の N (`1,10-dimethylhexahydro-1,10-ethanoimidazo…-1,10-diium`) は結合が
                    // 4 本で、これも hydro に数えない
                    let quat = |a: usize| {
                        let here = |ls: &[Locant]| ls.iter().any(|l| atom_at(&f, l).ok() == Some(a));
                        f.atoms[a].elem == "N"
                            && f.neighbors(a).len() == 2
                            && suffixes.iter().any(|sx| sx.def.names.contains(&"ium") && here(&sx.locants))
                            && s.prefixes.iter().any(|q| matches!(q.body, PrefixBody::Subst(_)) && here(&q.locants))
                    };
                    // 環の結合が 3 本ある橋頭 (`3a,6-epoxyisoindole` の 3a) は橋で飽和するので hydro に数えない
                    let heads: Vec<usize> = s
                        .prefixes
                        .iter()
                        .filter(|q| matches!(&q.body, PrefixBody::Bridge(b) if !b.starts_with('*')))
                        .flat_map(|q| q.locants.iter().filter_map(|l| atom_at(&f, l).ok()))
                        .filter(|&a| f.atoms[a].elem == "C" && f.neighbors(a).len() >= 3 || quat(a))
                        .collect();
                    prefer.retain(|a| !heads.contains(a));
                    // `decahydro-5,7a-methano…-2,2a,6,8,9,9a,11(1aH,3H)-heptol`: 縮合炭素の接尾語 (2a, 9a) と付加水素を
                    // 足すとちょうど全部になるなら全飽和 (ほかの接尾語の炭素は hydro に数えてある)
                    let mut fixed: Vec<usize> = Vec::new();
                    for sx in suffixes.iter().filter(|sx| !sx.added_h.is_empty() && sx.def.groups.iter().all(|g| g.1 < 2)) {
                        fixed.extend(sx.added_h.iter().filter_map(|l| atom_at(&f, l).ok()));
                        fixed.extend(sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|&a| f.atoms[a].elem == "C" && f.neighbors(a).len() >= 3));
                    }
                    fixed.sort();
                    fixed.dedup();
                    fixed.retain(|a| cands.contains(a) && !heads.contains(a));
                    if !fixed.is_empty() && cands.iter().filter(|a| !heads.contains(a)).count() == pre.mult as usize + fixed.len() {
                        for &a in cands.iter().filter(|a| !heads.contains(a)) {
                            f.atoms[a].sat = true;
                        }
                        ctx.feature(FeatureKind::LocantOmitted("hydro".into()), pre.span.clone(), DialectSet::ALL, "hydro locants omitted");
                        continue;
                    }
                    // 同じ位置に 2 つある接尾語 (`hexahydro…-3,3,4-tricarbonitrile` の 3) の炭素: それを除くと
                    // ちょうど全飽和になるときだけ
                    let mut gem: Vec<usize> = Vec::new();
                    for sx in suffixes.iter().filter(|sx| sx.added_h.is_empty() && sx.def.mode == SufMode::AddGroup) {
                        let at: Vec<usize> = sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).collect();
                        gem.extend(at.iter().copied().filter(|a| f.atoms[*a].elem == "C" && at.iter().filter(|b| *b == a).count() == 2 && cands.contains(a) && !reserved.contains(a)));
                    }
                    // 1 価の基の接尾語 (`(hexahydro-1H-4,7-methanoindene-3a,4-diyl)dimethanol` の yl, `ol` も)
                    let single = |sx: &SuffixAst| sx.def.mode == SufMode::AddGroup || sx.def.mode == SufMode::OnAtom && sx.def.charge == 0 && sx.def.attach_order.unwrap_or(1) == 1 && sx.def.groups.iter().all(|g| g.1 < 2);
                    // 接尾語の付いた橋頭 (同じ名前の 4) も
                    for l in s.prefixes.iter().filter(|q| matches!(&q.body, PrefixBody::Bridge(b) if !b.starts_with('*'))).flat_map(|q| &q.locants) {
                        let on = suffixes.iter().any(|sx| sx.added_h.is_empty() && single(sx) && sx.locants.iter().any(|x| x.text == l.text));
                        gem.extend(atom_at(&f, l).ok().filter(|a| on && cands.contains(a) && !reserved.contains(a) && !heads.contains(a)));
                    }
                    // 環の結合が 3 本ある縮合炭素の接尾語 (`octahydronaphthalene-4a,8a-diol`) も
                    for sx in suffixes.iter().filter(|sx| sx.added_h.is_empty() && single(sx)) {
                        gem.extend(sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|&a| f.atoms[a].elem == "C" && f.neighbors(a).len() >= 3 && cands.contains(&a) && !reserved.contains(&a) && !heads.contains(&a)));
                    }
                    gem.sort();
                    gem.dedup();
                    let open = cands.iter().filter(|a| !heads.contains(a) && !reserved.contains(a)).count();
                    if !gem.is_empty() && open == pre.mult as usize + gem.len() {
                        for &a in &gem {
                            f.atoms[a].sat = true;
                        }
                        reserved.extend(gem);
                    }
                    let subst_n = prefer.clone();
                    prefer.retain(|a| cands.contains(a) && !reserved.contains(a) && !keto_nbr.contains(a));
                    // (置換された N で =O の隣のものは最後に回す)
                    for &a in &keto_nbr {
                        if subst_n.contains(&a) && !reserved.contains(&a) {
                            reserved.push(a);
                        }
                    }
                    let free: Vec<usize> = cands.iter().copied().filter(|a| !reserved.contains(a) && !prefer.contains(a) && !heads.contains(a)).collect();
                    // 足りなければ予約した原子も使う (`tetrahydro-1,3(2H)-pyridinedicarboxamide` は全飽和)
                    let mut pick: Vec<usize> = Vec::new();
                    for a in cands.iter().copied().filter(|a| prefer.contains(a)).chain(free.iter().copied()).chain(cands.iter().copied().filter(|a| reserved.contains(a))).chain(heads.iter().copied().filter(|a| cands.contains(a))) {
                        if !pick.contains(&a) {
                            pick.push(a);
                        }
                    }
                    // OPSIN・PubChem: 置換基の付く環の N は hydro に数えずに飽和する読みもある。書かれた読みで
                    // 二重結合が 1 つだけ残り、その読みなら全部飽和するときはそちら
                    // (`1-methylhexahydro-2H-pyrrolo[3,2-c]pyridine` は全飽和)
                    let free_n: Vec<usize> = prefer.iter().copied().filter(|&a| f.atoms[a].elem != "C").collect();
                    let n_pref = free_n.len();
                    let keto_left = reserved.iter().filter(|a| f.atoms[**a].elem != "N" && cands.contains(a)).count();
                    let left_strict = cands.len() as i64 - pre.mult as i64 - keto_left as i64;
                    let pick: Vec<usize> = if n_pref > 0 && left_strict == 2 && left_strict - n_pref as i64 <= 1 && pick.len() >= pre.mult as usize + n_pref {
                        for &a in &free_n {
                            f.atoms[a].sat = true;
                        }
                        pick.into_iter().filter(|a| !free_n.contains(a)).collect()
                    } else {
                        pick
                    };
                    let mut chosen = 0;
                    let mut hs = Vec::new();
                    for a in pick {
                        if chosen == pre.mult {
                            break;
                        }
                        f.atoms[a].sat = true;
                        hs.push(a);
                        chosen += 1;
                    }
                    // PubChem `1,3,3-trioxooctahydro-1H-3λ6-pyrrolo[2,1-d][1,2,5]thiadiazepine`: 指示水素が
                    // 余分で 1 つ足りないだけで全部飽和するなら、そのまま全飽和にする
                    let has_ih = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::IndicatedH) && !p.locants.is_empty());
                    if chosen + 1 == pre.mult && has_ih && !(0..f.atoms.len()).any(|a| f.wants_double(a)) {
                        f.annotate(pre.span.clone(), AnnotationKind::Hydrogen, hs, vec![]);
                        ctx.warnings.push("indicated hydrogen plus hydro prefixes overcount; fully saturated".into());
                        continue;
                    }
                    // `1,1-dioxooctahydro-1lambda6-cyclopenta[b]thiophene`: λ の S も二重結合を持てる環の原子に数える
                    let hyper: Vec<usize> = s
                        .prefixes
                        .iter()
                        .filter(|p| matches!(p.body, PrefixBody::Lambda(_)))
                        .flat_map(|p| p.locants.iter().filter_map(|l| atom_at(&f, l).ok()))
                        .filter(|&a| f.atoms[a].mancude && !f.atoms[a].sat && !f.wants_double(a))
                        .collect();
                    if chosen < pre.mult && chosen as usize + hyper.len() == pre.mult as usize && !(0..f.atoms.len()).any(|a| f.wants_double(a)) {
                        for a in hyper {
                            f.atoms[a].sat = true;
                            hs.push(a);
                        }
                        f.annotate(pre.span.clone(), AnnotationKind::Hydrogen, hs, vec![]);
                        continue;
                    }
                    if chosen != pre.mult {
                        return Err(BuildError::Semantic("cannot place hydro prefixes".into()));
                    }
                    f.annotate(pre.span.clone(), AnnotationKind::Hydrogen, hs, vec![]);
                    ctx.feature(FeatureKind::LocantOmitted("hydro".into()), pre.span.clone(), DialectSet::ALL, "hydro locants omitted");
                } else {
                    if pre.locants.len() != pre.mult as usize {
                        return Err(BuildError::Locant("hydro locant count".into()));
                    }
                    // 二重結合を書いた保持名の母体 (`Thymidine, 5,6-dihydro-`): 隣り合う 2 原子の二重結合を単結合にする
                    let kek: Vec<usize> = pre.locants.iter().filter_map(|l| atom_at(&f, l).ok()).collect();
                    if kek.len() == 2 && kek.iter().all(|&a| !f.atoms[a].mancude) {
                        if let Some(bi) = f.bond_index(kek[0], kek[1]).filter(|&bi| f.bonds[bi].order == 2) {
                            f.bonds[bi].order = 1;
                            for (l, &a) in pre.locants.iter().zip(&kek) {
                                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                            }
                            f.annotate(body_span(pre), AnnotationKind::Hydrogen, kek, vec![]);
                            continue;
                        }
                    }
                    // 橋の原子 (`1,2,4,7,7a,13-hexahydro-4,12-methano...` の 13): 橋はあとで飽和の原子として付ける
                    let max_label = f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0);
                    let has_bridge = s.prefixes.iter().any(|p| matches!(&p.body, PrefixBody::Bridge(a) if !a.starts_with('*')));
                    let mut hs = Vec::new();
                    for l in &pre.locants {
                        if has_bridge && atom_at(&f, l).is_err() && l.text.parse::<u32>().is_ok_and(|k| k > max_label) {
                            continue;
                        }
                        let a = atom_at(&f, l)?;
                        // `1,3-dihydrospiro[isobenzofuran-1,4'-piperidine]`: スピロ原子はもう飽和なので数えるだけ
                        if f.atoms[a].mancude && f.atoms[a].sat && !f.atoms[a].alias.is_empty() && pre.locants.len() > 1 {
                            continue;
                        }
                        if !f.atoms[a].mancude || f.atoms[a].sat {
                            return Err(BuildError::Semantic(format!("hydro at {} not possible", l.text)));
                        }
                        // 二重結合を持てない環の O/S (`1,2-dihydro-[1,3]thiazolo[3,2-a]benzimidazole` の規則の番号の S1):
                        // Lexichem の番号付けでは 1 が C (lib.rs が別の番号付けで読み直す)。`2,3,4,5-tetrahydro-1H-2-benzoxepine`
                        // のように O を数える書き方もあるので、誤りにはしない
                        if matches!(f.atoms[a].elem.as_str(), "O" | "S" | "Se" | "Te") && f.atoms[a].charge == 0 && f.atoms[a].lambda.is_none() && !f.wants_double(a) {
                            HYDRO_ON_DIVALENT.with(|c| c.set(true));
                        }
                        f.atoms[a].sat = true;
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                        hs.push(a);
                    }
                    f.annotate(body_span(pre), AnnotationKind::Hydrogen, hs, vec![]);
                }
            }
            PrefixBody::Lambda(n) => {
                if pre.locants.is_empty() {
                    let a = (0..f.atoms.len()).find(|&i| f.atoms[i].elem != "C").unwrap_or(0);
                    // 炭素が 5 価以上になる読みはない
                    if f.atoms[a].elem == "C" && n > 4 {
                        return Err(BuildError::Valence("lambda on carbon".into()));
                    }
                    // `lambda1-boranuide`: 母体名が既に -uide
                    let uide = f.atoms[a].charge < 0 && matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.ends_with("anuide"));
                    // (`lambda2-ruthenium(2+)`: 水素を補わない金属では λ は形だけ)
                    if !f.atoms[a].bare {
                        f.atoms[a].lambda = Some(n + u8::from(uide));
                    }
                    f.annotate(pre.span.clone(), AnnotationKind::Lambda, vec![a], vec![]);
                } else {
                    for l in &pre.locants {
                        let a = atom_at(&f, l)?;
                        f.atoms[a].lambda = l.lambda;
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                        f.annotate(l.span.clone(), AnnotationKind::Lambda, vec![a], vec![]);
                        // `…-2'lambda5,4'lambda5,6'lambda5-spiro[[1,3,2]benzodioxaphosphole-2,2'-[1,3,5,2,4,6]triazatriphosphinine]`:
                        // λ5 のスピロ原子の 5 本目は環の二重結合 (合わなければ H を補う)
                        if matches!(s.parent.kind, ParentKind::SpiroRings { .. }) && !f.atoms[a].alias.is_empty() {
                            spiro_phosphorane(&mut f, a, s);
                        }
                    }
                }
            }
            PrefixBody::Dehydro => {
                // 組ごとに結合を 1 次増やす。mancude の環で残った二重結合なら三重結合 (`4,5-didehydro...thiepine`)
                let mut dh_atoms = Vec::new();
                let mut dh_bonds = Vec::new();
                for pair in pre.locants.chunks(2) {
                    let [x, y] = pair else { return Err(BuildError::Locant("dehydro locants come in pairs".into())) };
                    let (a, b) = (atom_at(&f, x)?, atom_at(&f, y)?);
                    let bi = f.bond_index(a, b).ok_or_else(|| BuildError::Locant(format!("no bond {}-{} for dehydro", x.text, y.text)))?;
                    let arom = f.atoms[a].mancude && !f.atoms[a].sat && f.atoms[b].mancude && !f.atoms[b].sat;
                    if arom {
                        f.atoms[a].sat = true;
                        f.atoms[b].sat = true;
                        f.bonds[bi].order = 3;
                    } else if f.atoms[a].mancude && !f.atoms[a].sat || f.atoms[b].mancude && !f.atoms[b].sat {
                        return Err(BuildError::Semantic("dehydro next to a mancude atom".into()));
                    } else {
                        f.bonds[bi].order += 1;
                    }
                    f.annotate(x.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                    f.annotate(y.span.clone(), AnnotationKind::Locant, vec![b], vec![]);
                    dh_atoms.push(a);
                    dh_atoms.push(b);
                    dh_bonds.push((a, b));
                }
                f.annotate(body_span(pre), AnnotationKind::Hydrogen, dh_atoms, dh_bonds);
            }
            PrefixBody::Subst(_) | PrefixBody::Bridge(_) | PrefixBody::Isotope(_) | PrefixBody::Perhalo(_) | PrefixBody::Deoxy => {}
        }
    }
    // 橋 (`4,7-epoxy`): 橋の原子は最大の番号の続き。橋頭が mancude なら飽和 (暗黙の hydro)
    // 橋の接頭語は分離できず、母体の直前に置く
    if let Some(i) = s.prefixes.iter().position(|p| matches!(p.body, PrefixBody::Bridge(_))) {
        // CAS の鎖・単環 (`4,5-epoxy-4-methylpentyl`) では他の接頭語と並べて書く
        // ステロイド (`3-(acetyloxy)-16,17-epoxy-6-methylpregn-5-en-20-one`) も
        let detachable = matches!(s.parent.kind, ParentKind::Chain(_) | ParentKind::Cycle(_))
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some() || matches!(d.name, "morphinan" | "aspidospermidine" | "strychnidine" | "eburnamenine" | "ajmalan" | "aconitane" | "gibbane" | "crinan" | "ibogamine" | "senecionan" | "sarpagan" | "vobasan" | "pyrrolizidine" | "corynan" | "curan" | "hasubanan" | "cephalotaxane" | "veratraman" | "matridine" | "oxayohimban" | "conanine" | "erythrinan" | "galanthan" | "formosanan"))
            || matches!(&s.prefixes[i].body, PrefixBody::Bridge(a) if a.starts_with('*'));
        // CAS の epoxy は分離できる接頭語 (`4,5-epoxy-6-methoxy-6,14-ethenomorphinan`): epoxy 以外の橋から後ろを見る
        let is_epoxy = |p: &PrefixAst| matches!(&p.body, PrefixBody::Bridge(a) if a.trim_start_matches('*') == "O");
        // (epoxy 以外の橋もあるときだけ。`2,3-epoxypropyl4-methoxyphenyl` を bridged benzene と読まない)
        // hydro で橋頭を飽和するとき (`3,4-epoxy-3,4-dihydro-2,2-dimethyl-2H-1-benzopyran`) も epoxy は分離できる
        let hydro = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro));
        let i = s.prefixes.iter().position(|p| matches!(p.body, PrefixBody::Bridge(_)) && !is_epoxy(p)).unwrap_or(if hydro { s.prefixes.len() } else { i });
        // (`4,7-methano-1H-indene`: 指示水素は母体の一部)
        if !detachable && i < s.prefixes.len() && s.prefixes[i + 1..].iter().any(|p| !matches!(p.body, PrefixBody::Bridge(_) | PrefixBody::IndicatedH)) {
            return Err(BuildError::Semantic("bridge prefix must stand next to its parent".into()));
        }
    }
    // `1,2,5,6-diepoxy`: ロカントの組ごとに 1 本
    let mut bridges: Vec<(usize, usize, &str, Span)> = Vec::new();
    for pre in &s.prefixes {
        let PrefixBody::Bridge(atoms) = &pre.body else { continue };
        let subst_bridge = atoms.starts_with('*');
        let bspan = body_span(pre);
        for pair in pre.locants.chunks(2) {
            let [la, lb] = pair else { return Err(BuildError::Locant("bridge needs locant pairs".into())) };
            let a = atom_at(&f, la)?;
            let b = atom_at(&f, lb)?;
            // CAS `4,4-ethylenedioxy` (ケタールのスピロ環): 同じ原子の 2 つの結合で閉じる
            if a == b && !(subst_bridge && f.free_valence(a) >= 2) {
                return Err(BuildError::Locant("bridge between the same atom".into()));
            }
            // `2H-2lambda5,4-epoxy[1,3,2]benzodioxaphosphol-2-one`
            for (h, l) in [(a, la), (b, lb)] {
                // (`5H-5lambda4,11-methanodibenzo[b,f][1,4]thiazepine`: 指示水素の付いた λ4 の S は SH のままで、
                // 環の二重結合を受け持たない)
                let thiol = f.atoms[h].sat && l.lambda == Some(4) && matches!(f.atoms[h].elem.as_str(), "S" | "Se" | "Te");
                if l.lambda.is_some() && f.atoms[h].lambda.is_none() && !thiol {
                    f.atoms[h].lambda = l.lambda;
                }
                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![h], vec![]);
            }
            bridges.push((a, b, atoms, bspan.clone()));
        }
    }
    // 番号は、高いロカントの橋頭に付く橋から、その橋頭の側の原子から付ける (P-25.4.4, P-25.4.5.2)
    bridges.sort_by_cached_key(|&(a, b, _, _)| {
        let mut k = [label_key(&f.atoms[a].label), label_key(&f.atoms[b].label)];
        k.sort();
        k.reverse();
        std::cmp::Reverse(k)
    });
    for (k, (a, b, atoms, bspan)) in bridges.into_iter().enumerate() {
        let subst_bridge = atoms.starts_with('*');
        let shared = atoms.contains('~');
        for &h in &[a, b] {
            if subst_bridge {
                if f.free_valence(h) < 1 {
                    return Err(BuildError::Valence(format!("no free valence on {} for substituent", f.atoms[h].label)));
                }
            } else if f.atoms[h].mancude && !f.atoms[h].sat && !shared {
                // 橋頭は橋の結合の分だけ環の二重結合を持てなくなることがある: 足りなければ kekulize が水素を補う
                f.atoms[h].hcand = true;
                f.atoms[h].hpref = 0;
            }
        }
        if atoms.starts_with('@') {
            continue;
        }
        let next = starts.get(k).copied().unwrap_or_else(|| f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0) + 1);
        let mut prev = a;
        let mut order = 1;
        let mut added = Vec::new();
        let mut it = atoms.trim_start_matches('*').chars().peekable();
        while let Some(c) = it.next() {
            if c == '=' {
                order = 2;
                continue;
            }
            let mut el = if c == '~' { String::new() } else { c.to_string() };
            if c == '~' {
                el.extend(it.next());
            }
            el.extend(it.next_if(|x| x.is_ascii_lowercase()));
            let mut at = BAtom::new(&el);
            at.mancude = c == '~';
            let i = f.add_atom(at);
            f.add_bond(prev, i, order);
            order = 1;
            prev = i;
            added.push(i);
        }
        f.add_bond(prev, b, 1);
        if shared {
            let k = f.bonds.len();
            for bond in &mut f.bonds[k - 2..] {
                bond.mancude = bond.a == prev || bond.b == prev;
            }
        }
        if !subst_bridge {
            if label_key(&f.atoms[b].label) > label_key(&f.atoms[a].label) {
                added.reverse();
            }
            for (k, &i) in added.iter().enumerate() {
                f.atoms[i].label = (next + k as u32).to_string();
            }
        }
        f.annotate(bspan, AnnotationKind::Bridge, added, vec![]);
    }

    // 不飽和。ロカントのない ene は、二重結合を使う接尾語の原子を避ける
    // (`propenoyl` = prop-2-enoyl, `cyclopentadien-1-ylidene` = cyclopenta-2,4-dien-1-ylidene)
    let mut reserved: Vec<usize> = Vec::new();
    // 位置のないケトン (`butanone`, `hexenone`) は鎖の末端でない炭素に置く: 末端の炭素ではアルデヒドになる。
    // 位置付きの接頭語の付く炭素は末端と見なさない (`1-phenylpropenone` = 1-phenylprop-2-en-1-one)
    // (`1,8-dichlorooctanone` は 1,8-dichlorooctan-2-one: ハロゲン・ヘテロ原子の基の付く末端は末端のまま。
    // そこにケトンを置くと酸ハロゲン化物・エステルになる)
    let hetero_group = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.smiles.starts_with("Cl") || !g.smiles.starts_with(['C', 'c', '['])));
    let pre_atoms: Vec<usize> = s.prefixes.iter().filter(|p| !hetero_group(p)).flat_map(|p| p.locants.iter()).filter_map(|l| atom_at(&f, l).ok()).collect();
    // 位置の決まった不飽和の原子 (`2-pentenone` の 2,3) にはケトンを置けない
    let unsat_atoms: Vec<usize> = unsat
        .iter()
        .flat_map(|u| u.locants.iter())
        .filter_map(|l| atom_at(&f, l).ok())
        .flat_map(|a| {
            let next = f.atoms[a].label.parse::<u32>().ok().map(|k| (k + 1).to_string());
            let mut v = vec![a];
            v.extend(f.neighbors(a).into_iter().filter(|&b| next.as_deref() == Some(f.atoms[b].label.as_str())));
            v
        })
        .collect();
    for sx in suffixes.iter_mut() {
        if !sx.locants.is_empty() || !matches!(sx.def.names[0], "one" | "thione" | "selone") || !sx.added_h.is_empty() {
            continue;
        }
        // 鎖 (3 炭素以上) の母体だけ。ethanone/ethenone は 1 位のまま
        if !matches!(s.parent.kind, ParentKind::Chain(n) if n >= 3) {
            continue;
        }
        let order = default_order(&f);
        let inner = |a: usize| pre_atoms.contains(&a) || f.neighbors(a).iter().filter(|&&b| f.atoms[b].scope == f.atoms[a].scope).count() > 1;
        let picks: Vec<usize> = order.iter().copied().filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem == "C" && !f.atoms[a].label.is_empty() && inner(a) && !unsat_atoms.contains(&a) && f.free_valence_strict(a) >= 2).take(sx.mult as usize).collect();
        let terminal_first = order.iter().copied().find(|&a| f.atoms[a].scope == 0 && f.free_valence_strict(a) >= 2).is_some_and(|a| !inner(a));
        if terminal_first && picks.len() == sx.mult as usize {
            sx.locants = picks.iter().map(|&a| Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }).collect();
        }
    }
    for sx in &suffixes {
        // `propenol` は prop-1-en-1-ol のまま (OPSIN と同じ)。二重結合を使う接尾語だけ避ける
        if sx.def.mode == SufMode::AddGroup || (sx.def.groups.iter().all(|g| g.1 < 2) && sx.def.attach_order.unwrap_or(0) < 2) {
            continue;
        }
        if sx.locants.is_empty() {
            reserved.extend(default_order(&f).first().copied());
        } else {
            reserved.extend(sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()));
        }
    }
    for u in &unsat {
        apply_unsat(&mut f, u, &reserved, ctx)?;
    }

    // `1,1'-dimethyl-4,4'-bipyridinium` (位置のない ium の環集合): 置換基の付く環の N を全部陽イオンにする (OPSIN と同じ)
    if matches!(s.parent.kind, ParentKind::Assembly { .. }) {
        // PubChem `1,1'-dimethyl-4,4'-bipyridin-1-ium difluoride`: 1 つだけ書かれた ium も同じ (参照は両方の N+)
        if let Some(sx) = suffixes.iter_mut().find(|x| x.def.charge > 0 && x.mult == 1 && (x.locants.is_empty() || x.locants.len() == 1 && x.locants[0].text == "1")) {
            let mut locs: Vec<Locant> = Vec::new();
            for p in &s.prefixes {
                if matches!(p.body, PrefixBody::Subst(_)) {
                    for l in &p.locants {
                        if atom_at(&f, l).is_ok_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude && !f.atoms[a].sat) && !locs.iter().any(|x| x.text == l.text) {
                            locs.push(l.clone());
                        }
                    }
                }
            }
            if locs.len() >= 2 {
                sx.mult = locs.len() as u32;
                sx.locants = locs;
            }
        }
    }
    // `2-methylthienyl`: 位置のない yl は、位置付きの接頭語の付く原子を避ける (thiophen-3-yl)。
    // 避けた結果が書かれた接頭語と重ならないときだけ (`2-methylthienyl` を 2-methylthiophen-2-yl にしない)
    {
        let pre_atoms: Vec<usize> = s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_))).flat_map(|p| p.locants.iter()).filter_map(|l| atom_at(&f, l).ok()).collect();
        // ヘテロ原子が NH 1 つだけの環 (`pyrrolyl`, `indolyl`): OPSIN も PubChem も炭素 (pyrrol-2-yl) と読む。
        // N が 2 つ以上 (`3,5-dimethylpyrazolyl`, `benzotriazolyl`, `2-methylimidazolyl`) の PubChem の参照は N1
        let hetero = (0..f.atoms.len()).filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem != "C").count();
        // 母体の前のロカント (`1-pyrrolylmethanol`, `(1-azolyl)`) は yl の位置
        // (`1-azolyl` の 1 は HW のヘテロ原子の位置。yl は書かれていない)
        // ただし単環の `pyrrolyl` (`2,5-dimethylpyrrolyl`, `4-pyrrolyl-5-thioxo...`) は PubChem の参照の大半 (112:5) が N1
        // (`3-benzylpyrrolyl`, `2-benzoylpyrrolyl`, HW の `azolyl` は炭素のまま。2,5 の両方が置換されていれば N1)
        let pre_labels: Vec<&str> = pre_atoms.iter().map(|&a| f.atoms[a].label.as_str()).collect();
        let mono_pyrrole = matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "pyrrole")
            && (pre_labels.is_empty() || pre_labels.contains(&"2") || pre_labels.contains(&"5"));
        // `2,3-dimethylindolyl`: 3 位がふさがったインドールの位置のない yl も N1
        let mono_pyrrole = mono_pyrrole || matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "indole") && !pre_labels.contains(&"1") && (pre_labels.contains(&"3") || s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro) && ["4", "5", "6", "7"].iter().all(|x| p.locants.iter().any(|l| l.text == *x))));
        // `2,2,4-trimethyl(1,2-dihydroquinolyl)`: NH になった N1
        if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "quinoline") && !pre_labels.contains(&"1") && s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro) && p.locants.iter().any(|l| l.text == "1")) {
            for sx in suffixes.iter_mut() {
                if sx.locants.is_empty() && sx.mult == 1 && sx.def.names[0] == "yl" && s.front_locants.is_none() {
                    sx.locants = vec![Locant { text: "1".into(), span: sx.span.clone(), lambda: None }];
                }
            }
        }
        if hetero == 1 && !mono_pyrrole && s.front_locants.is_none() && s.parent.replacements.iter().all(|r| r.locants.is_empty()) {
            for sx in suffixes.iter_mut() {
                if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() || sx.def.names[0] == "-o" {
                    continue;
                }
                let first = pick_yl_lowest(&f, 1, &[]);
                if first.is_some_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude) {
                    let c = default_order(&f).into_iter().find(|&a| !pre_atoms.contains(&a) && f.atoms[a].scope == 0 && f.atoms[a].elem == "C" && f.atoms[a].mancude && f.free_valence_strict(a) >= 1);
                    // `2,3-diphenylbenzo[g]indolyl`: 五員環の炭素がふさがっていれば N のまま
                    if let Some(a) = c.filter(|&a| pre_labels.is_empty() || matches!(f.atoms[a].label.as_str(), "2" | "3")) {
                        sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
                    }
                }
            }
        }
        if !pre_atoms.is_empty() {
            for sx in suffixes.iter_mut() {
                if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() || sx.def.names[0] == "-o" {
                    continue;
                }
                let need = 1;
                let first = pick_yl_lowest(&f, need, &[]);
                if first.is_some_and(|a| pre_atoms.contains(&a) && f.free_valence_strict(a) < 2) {
                    // H を実際に持つ原子を先に (`1-tert-butyltetrazolyl` は 5-yl。N2 にすると電荷分離になる)
                    let strict = default_order(&f).into_iter().find(|&a| !pre_atoms.contains(&a) && f.atoms[a].scope == 0 && f.free_valence_strict(a) >= need);
                    if let Some(a) = strict.or_else(|| pick_yl_lowest(&f, need, &pre_atoms)) {
                        sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
                    }
                }
            }
        }
    }
    // `(1-oxothietan-1-ylidene)amino`, `1-oxo-thian-1-yl`: 接尾語の付く環の S に oxo の接頭語もあれば
    // λ の省略 (結合の数の和が λ)
    for sx in suffixes.iter() {
        let Some(order) = sx.def.attach_order else { continue };
        for l in &sx.locants {
            let Ok(a) = atom_at(&f, l) else { continue };
            let x = &f.atoms[a];
            if !matches!(x.elem.as_str(), "S" | "Se" | "Te") || x.lambda.is_some() || x.charge != 0 {
                continue;
            }
            let oxo = s
                .prefixes
                .iter()
                .filter(|p| matches!(&p.body, PrefixBody::Subst(y) if y.prefixes.is_empty() && matches!(&y.parent.kind, ParentKind::Group(g) if g.names[0] == "oxo")))
                .map(|p| p.locants.iter().filter(|m| m.text == l.text).count() as u8)
                .sum::<u8>();
            let lam = f.used_valence(a) + order * sx.mult as u8 + 2 * oxo;
            if oxo > 0 && matches!(lam, 4 | 6) {
                f.atoms[a].lambda = Some(lam);
                f.atoms[a].sat = true;
            }
        }
    }
    // `3,4-dihydro-1-benzothiopyran-1,1(2H)-dione` (CAS): 環の S に =O の接尾語が 2 つ付くのは λ6 の省略
    for sx in suffixes.iter() {
        if sx.locants.len() < 2 || sx.def.mode == SufMode::AddGroup || !sx.def.groups.iter().any(|g| g.1 == 2) {
            continue;
        }
        let ats: Vec<usize> = sx.locants.iter().filter_map(|l| atom_at(&f, l).ok()).collect();
        for &a in &ats {
            let x = &f.atoms[a];
            if ats.iter().filter(|&&b| b == a).count() == 2 && matches!(x.elem.as_str(), "S" | "Se" | "Te") && x.lambda.is_none() && x.charge == 0 {
                f.atoms[a].lambda = Some(6);
                f.atoms[a].sat = true;
            }
        }
    }
    // `1,2,3-Oxadiazolium, 3-(1-methylpropyl)-5-hydroxy-`, `benzoxazolium, 3-ethyl-...`: 位置のない ium は
    // 置換基の付く環の N (指示水素の N は除く)。置換基は接尾語の後に付くので、ここで位置を決める
    // (位置のない置換基があれば、それが N に付くかもしれないので決めない: `3-acetonyl(phenacyl)-1,2,3-triazolium-5-olate`)
    if !matches!(s.parent.kind, ParentKind::Assembly { .. }) && s.prefixes.iter().all(|p| !matches!(p.body, PrefixBody::Subst(_)) || !p.locants.is_empty()) {
        let mut sub_n: Vec<usize> = s
            .prefixes
            .iter()
            .filter(|p| matches!(p.body, PrefixBody::Subst(_)))
            .flat_map(|p| p.locants.iter())
            .filter_map(|l| atom_at(&f, l).ok())
            .filter(|&a| f.atoms[a].scope == 0 && f.atoms[a].elem == "N" && f.atoms[a].mancude && !f.atoms[a].sat && f.atoms[a].charge == 0 && f.wants_double(a))
            .collect();
        sub_n.sort();
        sub_n.dedup();
        if let (Some(&a), Some(sx)) = (sub_n.first(), suffixes.iter_mut().find(|x| x.def.charge > 0 && x.def.names[0] == "ium" && x.mult == 1 && x.locants.is_empty())) {
            sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
        }
    }
    // 接尾語
    let mut n_label: std::collections::HashMap<&str, usize> = Default::default();
    // `piperidin-1-yl-2,2,3,4,4,5,5,6,6-d9`: 接尾語の後の重水素とロカント付きの同位体は母体の原子のもの
    let mut parent_iso: Vec<(crate::ast::IsotopeSpec, Span)> = Vec::new();
    for sx in &suffixes {
        let before = f.atoms.len();
        apply_suffix(&mut f, sx, &mut n_label, ctx)?;
        let iso_span = sx.iso_span.clone().unwrap_or_else(|| sx.span.clone());
        let mut sx_iso_atoms = Vec::new();
        // `propan(18O)amide`: 接尾語で加えた原子の同位体
        for (mass, el, count, locs) in &sx.isotope {
            // `butan-1-(2H2)amine` = ND2, `[1,1'-biphenyl]-2,2'-(2H2)diol` = OD (P-82: 接尾語の前の同位体は
            // 接尾語のもの)。接尾語の原子に水素の余地がなければ母体に付ける
            if locs.is_empty() && el == "H" {
                let heavy: Vec<usize> = (before..f.atoms.len()).filter(|&a| f.atoms[a].elem != "H").collect();
                let room: usize = heavy.iter().map(|&a| f.free_valence_strict(a) as usize).sum();
                if room >= *count as usize && !heavy.is_empty() {
                    let mut left = *count as usize;
                    while left > 0 {
                        for &a in &heavy {
                            if left > 0 && f.free_valence_strict(a) >= 1 {
                                let mut h = BAtom::new("H");
                                h.isotope = Some(*mass);
                                let i = f.add_atom(h);
                                f.add_bond(a, i, 1);
                                sx_iso_atoms.push(i);
                                left -= 1;
                            }
                        }
                    }
                    continue;
                }
            }
            if !locs.is_empty() || el == "H" {
                parent_iso.push(((*mass, el.clone(), *count, locs.clone()), iso_span.clone()));
                continue;
            }
            let mut cands: Vec<usize> = (before..f.atoms.len()).filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
            // `benzene-1,4-(18O2)dicarboxylic acid`: 同じ接尾語が複数あれば、どの基にも同じ数ずつ
            let m = (sx.mult as usize).max(1);
            if m > 1 && (*count as usize).is_multiple_of(m) && cands.len().is_multiple_of(m) {
                let (each, take) = (cands.len() / m, *count as usize / m);
                if take <= each && each > 0 {
                    cands = cands.chunks(each).flat_map(|c| c[..take].to_vec()).collect();
                }
            }
            if cands.len() < *count as usize {
                return Err(BuildError::Semantic(format!("no {el} atom in the suffix for isotope {mass}")));
            }
            for &a in cands.iter().take(*count as usize) {
                f.atoms[a].isotope = Some(*mass);
                sx_iso_atoms.push(a);
            }
        }
        f.annotate(iso_span, AnnotationKind::Isotope, sx_iso_atoms, vec![]);
    }

    // 同位体 (`(18F)fluoro`, `(13C)methanol`, `(2H3)methyl`): 母体と接尾語の原子に付ける
    // PubChem `4-iodo-N,N-dimethyl(125I)aniline`: 母体に元素がなければ置換基を付けた後で付ける
    let mut deferred_isotopes: Vec<(&[crate::ast::IsotopeSpec], Span)> = Vec::new();
    for pre in &s.prefixes {
        if let PrefixBody::Isotope(specs) = &pre.body {
            // `1-methyl-1H-pyrrole-d4`: 位置のない重水素は置換基を付けた後 (置換基の位置に付けない)
            let missing = specs.iter().any(|(_, el, count, locs)| locs.is_empty() && (el == "H" || f.atoms.iter().filter(|a| a.elem == *el && a.isotope.is_none()).count() < *count as usize));
            if missing {
                deferred_isotopes.push((specs, pre.span.clone()));
                continue;
            }
            apply_isotopes(&mut f, specs, &pre.span)?;
        }
    }

    // 置換基が 1 つのベンゼンにロカント 2 以上 (`2-heptynylbenzene`) はない: ロカントは置換基のもの
    if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "benzene") && suffixes.is_empty() {
        let subs: Vec<&PrefixAst> = s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_))).collect();
        // 鎖の不飽和の位置として読めるとき (`2-heptynyl` = hept-2-yn-1-yl) だけ
        let unsat_chain = |p: &PrefixAst| {
            let l: u32 = p.locants[0].text.parse().unwrap_or(0);
            matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(n) if l >= 2 && l < n) && !x.parent.unsat.is_empty() && x.parent.unsat.iter().all(|u| u.locants.is_empty()))
                // `3-benzylsulfonylpropylbenzene` = (3-benzylsulfonylpropyl)benzene
                // `2-chloroethoxybenzene`, `4-chlorophenoxybenzene`: 鎖でない基でも
                || matches!(&p.body, PrefixBody::Subst(x) if l >= 2 && !matches!(x.parent.kind, ParentKind::Chain(n) if l > n)
                    && x.parent.unsat.iter().all(|u| u.locants.is_empty())
                    && x.prefixes.iter().any(|q| matches!(q.body, PrefixBody::Subst(_)))
                    && x.prefixes.iter().all(|q| q.locants.is_empty()))
        };
        // (`1,1'-oxybis[3-(phenylsulfanyl)benzene]`: 乗法の単位では連結の位置が 1)
        let unit = IN_MULT_UNIT.with(|c| c.get());
        if !unit && subs.len() == 1 && subs[0].mult == 1 && subs[0].locants.len() == 1 && subs[0].locants[0].text != "1" && unsat_chain(subs[0]) {
            return Err(BuildError::Locant("single substituent on benzene with locant other than 1".into()));
        }
    }

    // `1,1-dihydroxy-1,2-benzothiazol-3-one` (PubChem): mancude 環の S に単結合の基が 2 つ付くのは λ4 の省略
    for pre in &s.prefixes {
        // 単結合で付く基だけ (`1,1-dioxo` は λ6 の省略で別の扱い)
        let single = matches!(&pre.body, PrefixBody::Subst(x) if x.suffixes.iter().all(|sx| sx.def.attach_order.is_none_or(|o| o == 1))
            && !matches!(&x.parent.kind, ParentKind::Group(d) if d.attach.iter().any(|a| a.1 != 1)));
        if !single || pre.locants.len() < 2 {
            continue;
        }
        let ats: Vec<usize> = pre.locants.iter().filter_map(|l| atom_at(&f, l).ok()).collect();
        for &a in &ats {
            let x = &f.atoms[a];
            if ats.iter().filter(|&&b| b == a).count() == 2 && matches!(x.elem.as_str(), "S" | "Se" | "Te") && x.mancude && !x.sat && x.lambda.is_none() && x.charge == 0 {
                f.atoms[a].lambda = Some(4);
                f.atoms[a].sat = true;
            }
        }
    }
    // 置換基の接頭語
    // 接頭語ごとに加えた原子の始まり (perfluoro の範囲に使う)
    let mut pre_start: Vec<usize> = Vec::with_capacity(s.prefixes.len() + 1);
    for pre in &s.prefixes {
        pre_start.push(f.atoms.len());
        let PrefixBody::Subst(sub_ast) = &pre.body else { continue };
        // つなぎの基 (carbonyl, sulfonyl, oxy ...) だけの接頭語は末端にならない
        // (`methoxycarbonylamino` を methoxy + carbonyl + amino と読まない)
        if sub_ast.prefixes.is_empty() && sub_ast.suffixes.is_empty() {
            if let ParentKind::Group(d) = &sub_ast.parent.kind {
                // ほかに読めないときだけ (`1-sulfonylheptane` = heptylidene-λ6-sulfanedione, OPSIN・PubChem と同じ):
                // 末端の sulfonyl, sulfinyl, carbonyl は二重結合 1 本で付く
                // (母体の化合物の上だけ: `bis(carbonylmethyl)` のつなぎの基の中では読まない)
                let ylidene = BARE_LINKER_YLIDENE.with(|c| c.get()) && (matches!(d.names[0], "sulfonyl" | "sulfinyl") || !s.is_substituent() && d.names[0] == "carbonyl");
                if !ylidene && matches!(d.names[0], "carbonyl" | "sulfonyl" | "sulfinyl" | "seleninyl" | "selenonyl" | "tellurinyl" | "telluronyl" | "oxy" | "peroxy" | "carbonothioyl" | "dithio" | "trithio" | "tetrathio" | "azoxy") {
                    return Err(BuildError::Semantic(format!("bare linker {} as a terminal prefix", d.names[0])));
                }
            }
        }
        // `1-fluoropropoxycyclohexane` (PubChem): 括弧のない入れ子の接頭語の前のロカントは
        // 内側の接頭語のものかもしれない。その中では末端に付ける規則を使わない
        let outer_omega = ctx.no_omega;
        // 元素記号のロカント (`N-hydroxyethylurea` の N) は内側の鎖のものではない
        let elem_locs = pre.locants.iter().all(|l| l.text.starts_with(|c: char| c.is_ascii_uppercase()));
        let maybe_inner = !pre.locants.is_empty() && !elem_locs && sub_ast.span.end == pre.span.end;
        // `3-chloropropoxycyclobutane` (PubChem, OPSIN): 位置の区別のない環 (置換基 1 つのシクロアルカン) の
        // ロカントは意味がないので、内側の最初の接頭語のもの (3-chloropropoxy)
        let equivalent_ring = s.prefixes.len() == 1
            && s.suffixes.is_empty()
            && matches!(&s.parent.kind, ParentKind::Cycle(_))
            && s.parent.unsat.is_empty()
            && s.parent.replacements.is_empty();
        if maybe_inner && equivalent_ring && pre.mult == 1 && pre.locants.iter().all(|l| l.text.parse::<u32>().is_ok_and(|k| k >= 2)) {
            let inner_ok = sub_ast.prefixes.first().is_some_and(|ip| ip.locants.is_empty() && ip.mult as usize == pre.locants.len());
            if inner_ok {
                let mut x = (**sub_ast).clone();
                x.prefixes[0].locants = pre.locants.clone();
                let mark = (ctx.features.len(), ctx.warnings.len());
                if let Ok(sub2) = build_subst(&x, ctx) {
                    let need: u8 = sub2.attach.iter().map(|t| t.1).sum();
                    if let Some(a) = pick_default(&f, need) {
                        f.attach_sub(a, &sub2)?;
                        continue;
                    }
                }
                ctx.features.truncate(mark.0);
                ctx.warnings.truncate(mark.1);
            }
        }
        // (`4-butoxyethoxybenzoic acid`, `3-chloropropoxyacetophenone`: 3 以上のロカントは、内側のものだとしても末端)
        let far_locant = pre.locants.iter().all(|l| l.text.trim_end_matches('\'').parse::<u32>().is_ok_and(|k| k >= 3));
        ctx.no_omega = outer_omega || maybe_inner && !far_locant;
        let mut sub = build_subst(sub_ast, ctx);
        ctx.no_omega = outer_omega;
        // ロカントが内側の基にない位置なら内側のものではない: 末端の規則で組み直す
        // (`4-nitroethylbenzene` = 4-(2-nitroethyl)benzene, OPSIN と同じ)
        if maybe_inner && !outer_omega {
            if let Ok(f) = &sub {
                if pre.locants.iter().any(|l| l.text.chars().all(|c| c.is_ascii_digit()) && !f.atoms.iter().any(|a| a.label == l.text)) {
                    let mark = (ctx.features.len(), ctx.warnings.len());
                    match build_subst(sub_ast, ctx) {
                        Ok(g) => sub = Ok(g),
                        Err(_) => {
                            ctx.features.truncate(mark.0);
                            ctx.warnings.truncate(mark.1);
                        }
                    }
                }
            }
        }
        let mut sub = sub?;
        if sub.attach.is_empty() {
            return Err(BuildError::Semantic("prefix is not a substituent".into()));
        }
        let all_sub: Vec<usize> = (0..sub.atoms.len()).collect();
        sub.annotate(sub_ast.span.clone(), AnnotationKind::Substituent, all_sub, vec![]);
        if BARE_LINKER_YLIDENE.with(|c| c.get())
            && sub_ast.prefixes.is_empty()
            && sub_ast.suffixes.is_empty()
            && matches!(&sub_ast.parent.kind, ParentKind::Group(d) if matches!(d.names[0], "sulfonyl" | "sulfinyl") || !s.is_substituent() && d.names[0] == "carbonyl")
            && sub.attach.iter().all(|x| x.0 == sub.attach[0].0)
        {
            sub.attach = vec![(sub.attach[0].0, 2)];
        }
        let need: u8 = sub.attach.iter().map(|x| x.1).sum();
        // CAS `Oxamide, ...dithio-`: 位置なしの thio は =O を =S に置き換える
        let bare_thio = matches!(&sub_ast.parent.kind, ParentKind::Group(d) if d.names[0] == "thio") && sub_ast.prefixes.is_empty();
        if pre.locants.is_empty() && bare_thio {
            let oxo: Vec<usize> = (0..f.atoms.len())
                .filter(|&o| {
                    f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1 && {
                        let c = f.neighbors(o)[0];
                        f.atoms[c].elem == "C" && f.bond_order(c, o) == 2
                    }
                })
                .collect();
            if oxo.len() >= pre.mult as usize {
                for &o in oxo.iter().take(pre.mult as usize) {
                    f.atoms[o].elem = "S".into();
                }
                continue;
            }
            // `1-methyl-5-tetrazolylthiomethyl` を methyl に SH を付けて読まない (thio は -S- の連結)
            if s.is_substituent() {
                return Err(BuildError::Semantic("bare thio prefix without an oxo to replace".into()));
            }
        }
        // `methyl 4-thio-alpha-D-glucopyranoside`: 糖 (OH の付いた炭素が 2 つ以上) の thio は OH の O を S に置き換える
        let bare_seleno = matches!(&sub_ast.parent.kind, ParentKind::Group(d) if d.names[0] == "seleno") && sub_ast.prefixes.is_empty();
        if (bare_thio || bare_seleno) && !pre.locants.is_empty() {
            let hydroxy_on = |f: &Frag, a: usize| -> Option<usize> {
                (f.atoms[a].elem == "C" && !f.atoms[a].mancude).then_some(())?;
                f.neighbors(a).into_iter().find(|&o| f.atoms[o].elem == "O" && f.atoms[o].charge == 0 && f.neighbors(o).len() == 1 && f.bond_order(a, o) == 1)
            };
            let sites: Option<Vec<usize>> = pre.locants.iter().map(|l| atom_at(&f, l).ok().and_then(|a| hydroxy_on(&f, a))).collect();
            if let Some(sites) = sites.filter(|_| matches!(&s.parent.kind, ParentKind::Ring(d) if d.smiles.contains('@')) && (0..f.atoms.len()).filter(|&a| hydroxy_on(&f, a).is_some()).count() >= 2) {
                for o in sites {
                    f.atoms[o].elem = if bare_seleno { "Se" } else { "S" }.into();
                }
                continue;
            }
        }
        if pre.locants.is_empty() {
            if n_capable(&f, need) > 1 {
                ctx.feature(
                    FeatureKind::LocantOmitted(pre_text(pre)),
                    pre.span.clone(),
                    DialectSet::ALL,
                    "substituent locant omitted; lowest position used",
                );
            }
            // `chloropropyl`, `hydroxyethyl`, `phenoxyvinyl`, `chloroallyl` (OPSIN/PubChem と同じ):
            // 鎖の基にロカントのない接頭語が 1 種類だけなら、結合点から一番遠い末端に付ける
            // 括弧なしの入れ子でロカントを外へ移した読み (`1-methoxyethoxybenzene`) では使わない:
            // PubChem ではそのロカントは内側の接頭語のもの
            if let Some(t) = omega_site(s, sub_ast, &f, need.saturating_mul(pre.mult.min(255) as u8)).filter(|_| !ctx.no_omega) {
                for _ in 0..pre.mult {
                    f.attach_sub(t, &sub)?;
                }
                continue;
            }
            // 後の接頭語がロカントで指す原子の空きは残す (`2-benzylhydrazinocarbonyl-1-methylpyridinium` の N1)
            let idx = pre_start.len() - 1;
            let mut named: Vec<usize> = Vec::new();
            for q in &s.prefixes[idx + 1..] {
                if matches!(q.body, PrefixBody::Subst(_)) {
                    // (`cyclohexyl-2-methylphenyl` (PubChem): 環の炭素も。1 つしか空きのない mancude の炭素だけ)
                    named.extend(q.locants.iter().filter_map(|l| atom_at(&f, l).ok()).filter(|&a| f.atoms[a].elem != "C" || f.atoms[a].mancude && f.free_valence_strict(a) == 1));
                }
            }
            let alpha_cap = f.find_label("alpha").map(|a| f.free_valence_strict(a));
            for _ in 0..pre.mult {
                let taken: Vec<usize> = named
                    .iter()
                    .copied()
                    .filter(|&a| (f.free_valence_strict(a) as usize) < need as usize + named.iter().filter(|&&b| b == a).count())
                    .collect();
                // `phenoxybenzyl alcohol`, `triiodobenzyl alcohol`: ロカントのない接頭語は benzyl の α 炭素から
                // (OPSIN・PubChem と同じ)
                // (`pentafluorobenzyl` のように α に入りきらない倍数は環)
                let benzyl_alpha = matches!(&s.parent.kind, ParentKind::Group(g) if g.names[0] == "benzyl")
                    .then(|| f.find_label("alpha"))
                    .flatten()
                    .filter(|&a| alpha_cap.is_some_and(|c| pre.mult as u8 * need <= c) && f.free_valence_strict(a) >= need && !taken.contains(&a));
                // `trimethylsilanecarboxamide`: 単核の母体の原子に空きがあればそこ (N に付く基には N を書く)
                let centre = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-" && (matches!(f.atoms[0].elem.as_str(), "Si" | "Ge" | "Sn" | "P" | "As" | "B") || f.atoms[0].lambda.is_some() && matches!(f.atoms[0].elem.as_str(), "S" | "Se" | "Te"))) && f.free_valence_strict(0) >= need && !taken.contains(&0);
                // `1-amino-2-chloropropylphosphonic acid`: 酸の母体 (phosphonic acid など) では、ロカントのない基は中心の原子だけに付く
                // (OH の O に付けると入れ子の誤った読みが通ってしまう)
                let acid_centre = matches!(&s.parent.kind, ParentKind::Ring(d) if matches!(d.name, "phosphonic acid" | "phosphinic acid" | "boronic acid" | "borinic acid" | "arsonic acid"));
                if acid_centre && (f.free_valence_strict(0) < need || taken.contains(&0)) {
                    return Err(BuildError::Valence("no free valence on the acid's central atom".into()));
                }
                let a = benzyl_alpha
                    .or_else(|| alpha_amino_n(&f, &sub, s))
                    .or_else(|| centre.then_some(0))
                    // `diphenylphosphinimyl`: N でなく P に (P は 5 価まで)
                    .or_else(|| (matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "phosphinimyl" | "phosphinimidoyl")) && f.used_valence(0) + need <= 4).then_some(0))
                    .or_else(|| amide_n(&f, &sub, s))
                    .or_else(|| anilino_n(&f, &sub).filter(|_| pre.mult == 1))
                    .or_else(|| ureido_n(&f, s, need))
                    .or_else(|| pick_default_excluding_impl(&f, need, &taken))
                    .or_else(|| pick_default(&f, need))
                    .ok_or_else(|| BuildError::Valence("no position for substituent".into()))?;
                f.attach_sub(a, &sub)?;
            }
        } else {
            // 2 価の基が 2 つの位置を橋かけする: `16,17-[(1-methylethylidene)bis(oxy)]` (ステロイド)
            if pre.mult == 1 && pre.locants.len() == 2 && sub.attach.len() == 2 && sub.attach.iter().all(|x| x.1 == 1) && sub.attach[0].0 != sub.attach[1].0 {
                let (a, b) = (atom_at(&f, &pre.locants[0])?, atom_at(&f, &pre.locants[1])?);
                if a != b && f.free_valence(a) >= 1 && f.free_valence(b) >= 1 {
                    let off = f.absorb(&sub);
                    f.add_bond(a, sub.attach[0].0 + off, 1);
                    f.add_bond(b, sub.attach[1].0 + off, 1);
                    continue;
                }
            }
            // CAS の糖 `2',3'-O-(1-methylethylidene)`, `4,6-O-benzylidene`: ylidene 1 つが 2 つの O を橋かけする
            if pre.mult == 1 && pre.locants.len() == 2 && sub.attach.len() == 1 && sub.attach[0].1 == 2 {
                let (a, b) = (atom_at(&f, &pre.locants[0])?, atom_at(&f, &pre.locants[1])?);
                if a != b && f.free_valence(a) >= 1 && f.free_valence(b) >= 1 {
                    let sa = sub.attach[0].0;
                    let off = f.absorb(&sub);
                    f.add_bond(a, sa + off, 1);
                    f.add_bond(b, sa + off, 1);
                    continue;
                }
            }
            // CAS のヌクレオシド `4'-thio`: 糖の環の O4' を S に置き換える
            // (`phenyl 1-seleno-beta-D-glucopyranoside` の Se も)
            if sub.atoms.len() == 1 && (sub.atoms[0].elem == "S" || bare_seleno && matches!(&s.parent.kind, ParentKind::Ring(d) if d.smiles.contains('@'))) && sub.atoms[0].charge == 0 && pre.locants.len() == pre.mult as usize {
                let ring_o: Option<Vec<usize>> = pre
                    .locants
                    .iter()
                    .map(|l| f.find_label(&format!("O{}", l.text)).filter(|&o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 2))
                    .collect();
                if let Some(os) = ring_o {
                    for o in os {
                        f.atoms[o].elem = sub.atoms[0].elem.clone();
                    }
                    continue;
                }
            }
            if pre.locants.len() != pre.mult as usize {
                return Err(BuildError::Locant(format!(
                    "{} locants for multiplier {}",
                    pre.locants.len(),
                    pre.mult
                )));
            }
            // `(2-hexyloxy)`, `2-butylthio` (CAS/PubChem): 1 原子のつなぎの基に位置 2 はないので、
            // ロカントは鎖の結合位置 (hexan-2-yloxy)
            // (括弧なしの入れ子の読み `3-pentoxy` = 3-(pentyloxy) で作った基では使わない: 基の span は接頭語の後から始まる)
            // (`N-[(Z)-2-butylideneamino]`: 前の立体記述子は飛ばす)
            let starts_here = s.span.start == pre.span.start
                || !s.stereo.is_empty() && s.stereo.iter().all(|st| st.span.end <= pre.span.start) && s.prefixes.first().is_some_and(|p0| std::ptr::eq(p0, pre));
            if pre.mult == 1
                && pre.locants.len() == 1
                && starts_here
                && atom_at(&f, &pre.locants[0]).is_err()
                && f.atoms.iter().filter(|x| x.scope == 0).count() == 1
            {
                let numeric = pre.locants[0].text.parse::<u32>().is_ok_and(|k| k >= 2);
                let ylidene = sub_ast.suffixes.len() == 1 && sub_ast.suffixes[0].def.names == ["ylidene"];
                // `2-butylideneamino`, `2-bicyclo[2.2.1]heptanylideneamino`: ylidene でも同じ
                // (`2-ethylhexyldichlorosilane`: ethan-2-yl は ethyl と同じなので書かない。鎖の後半の位置も同じ)
                let chain_yl = (matches!(sub_ast.parent.kind, ParentKind::Chain(n) if pre.locants[0].text.parse::<u32>().is_ok_and(|k| k >= 2 && 2 * k <= n + 1))
                    || ylidene && numeric && matches!(sub_ast.parent.kind, ParentKind::Bicyclo(_) | ParentKind::Polycyclo { .. } | ParentKind::Spiro(_))
                    // `2-adamantylidene(methoxy)methyl`: 保持名の飽和の環
                    || ylidene && numeric && matches!(&sub_ast.parent.kind, ParentKind::Ring(d) if !d.smiles.bytes().any(|c| c.is_ascii_lowercase() || c == b'=')))
                    && sub_ast.prefixes.is_empty()
                    && (sub_ast.parent.unsat.is_empty() || ylidene && sub_ast.parent.unsat.iter().all(|u| !u.locants.is_empty()))
                    && sub_ast.suffixes.len() == 1
                    && matches!(sub_ast.suffixes[0].def.names[0], "yl" | "ylidene")
                    && sub_ast.suffixes[0].locants.is_empty();
                if chain_yl {
                    let mut x = (**sub_ast).clone();
                    x.suffixes[0].locants = pre.locants.clone();
                    let sub2 = build_subst(&x, ctx)?;
                    let a = pick_default(&f, need).ok_or_else(|| BuildError::Valence("no position for substituent".into()))?;
                    f.attach_sub(a, &sub2)?;
                    continue;
                }
            }
            // oxido 自身が作る陽イオン (`1,4-dioxido` の 1 位) は「ほかの陽イオンの中心」に数えない
            let cation0: Vec<bool> = f.atoms.iter().map(|x| x.scope == 0 && x.charge > 0).collect();
            for l in &pre.locants {
                let a = atom_at(&f, l)?;
                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                // CAS の `1,1-dioxido` (S, P の上では =O、N の上では N+–O−)
                // ホウ素は =O を取れないので −O− のまま
                if is_oxido(sub_ast) && !matches!(f.atoms[a].elem.as_str(), "C" | "B") && f.atoms[a].charge == 0 {
                    let el = f.atoms[a].elem.clone();
                    let mut ox = BAtom::new("O");
                    if el == "N" {
                        // `1-oxidopiperidin-4-yl` (NH の H を置き換える) は N を中性のまま
                        // `3-methyl-4-oxido-1-oxoquinoxalin-1-ium`: 陽イオンの中心がほかにあれば、環の N は
                        // 飽和させて中性の N–O− にする (PubChem の描き方)
                        let other_cation = (0..cation0.len()).any(|i| i != a && cation0[i]);
                        if f.free_valence_strict(a) < 1 && other_cation && f.atoms[a].mancude && !f.atoms[a].sat {
                            f.atoms[a].sat = true;
                            if f.free_valence_strict(a) < 1 {
                                f.atoms[a].sat = false;
                            }
                        }
                        if f.free_valence_strict(a) < 1 {
                            f.atoms[a].charge += 1;
                        }
                        ox.charge = -1;
                        let o = f.add_atom(ox);
                        f.add_bond(a, o, 1);
                        f.annotate(sub_ast.span.clone(), AnnotationKind::Substituent, vec![o], vec![]);
                    } else {
                        // `2-oxido-2-oxo-1,3,2lambda5-dioxaphosphinane`: 同じ位置に =O (=S) があれば −O−
                        let paired = s.prefixes.iter().any(|p2| {
                            matches!(&p2.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (matches!(&x.parent.kind, ParentKind::Group(g)
                                if matches!(g.names[0], "oxo" | "sulfanylidene" | "thioxo" | "selanylidene" | "selenoxo"))
                                || x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "ylidene" && matches!(&x.parent.kind, ParentKind::Ring(d) if d.smiles.len() <= 4)))
                                && p2.locants.iter().any(|l2| l2.text == l.text)
                        });
                        // `sodium 2-oxido-1,3,2-dioxaphosphinane 2-oxide` (PubChem): 同じ位置の語 oxide が =O
                        let oxide_word = ctx.pending_oxides.as_ref().is_some_and(|(_, ls, _, _)| ls.iter().any(|x| x.text == l.text)) && f.free_valence(a) >= 1;
                        // λ のない `2-oxido-2-oxo-1,3,2-dioxaphosphinane` (PubChem の環状リン酸の陰イオン) も。
                        // ほかに基のない `2-oxido-1,3,2-dioxaphosphinane` は P(III) の −O−
                        let phosphorus = el == "P" && f.atoms[a].lambda.is_none() && f.neighbors(a).len() == 2;
                        let alone = s.prefixes.iter().filter(|p2| p2.locants.iter().any(|l2| l2.text == l.text)).count() == 1
                            && !s.suffixes.iter().any(|x| x.locants.iter().any(|l2| l2.text == l.text));
                        if phosphorus && paired {
                            f.atoms[a].lambda = Some(5);
                        }
                        if paired && f.atoms[a].lambda.is_some() || oxide_word || phosphorus && alone && pre.mult == 1 {
                            ox.charge = -1;
                            let o = f.add_atom(ox);
                            f.add_bond(a, o, 1);
                            f.annotate(sub_ast.span.clone(), AnnotationKind::Substituent, vec![o], vec![]);
                            continue;
                        }
                        if f.free_valence(a) < 2 {
                            f.atoms[a].lambda = Some(f.used_valence(a) + f.atoms[a].radical + 2);
                        }
                        let o = f.add_atom(ox);
                        f.add_bond(a, o, 2);
                        f.annotate(sub_ast.span.clone(), AnnotationKind::Substituent, vec![o], vec![]);
                    }
                    continue;
                }
                let hetero_mancude = f.atoms.iter().any(|x| x.mancude && x.scope == 0 && x.elem != "C");
                if need == 1
                    && (hetero_mancude || fusion_label(&f.atoms[a].label))
                    && f.free_valence(a) < need
                    && f.atoms[a].mancude
                    && !f.atoms[a].sat
                    && f.atoms[a].lambda.is_none()
                {
                    // PubChem は `9,9-diphenylacridine` のように指示水素・hydro を省くことがある
                    f.atoms[a].sat = true;
                    if f.free_valence(a) < need {
                        f.atoms[a].sat = false;
                    } else {
                        f.implied_h.push(a);
                    }
                }
                f.attach_sub(a, &sub)?;
            }
        }
    }

    // `perfluorooctanoic acid`, `perfluoro-tert-butyl`: 炭素の水素を全部ハロゲンに
    for (k, pre) in s.prefixes.iter().enumerate() {
        if let PrefixBody::Perhalo(x) = pre.body {
            // `1,8-divinylperfluorooctane`: 前に置換基があれば母体の炭素だけ
            // `1,8-divinylperfluorooctane`, `N-ethylperfluorooctanesulfonamido`: 前の置換基の原子は除く
            let before: Vec<std::ops::Range<usize>> = (0..k)
                .filter(|&j| matches!(s.prefixes[j].body, PrefixBody::Subst(_)))
                .map(|j| pre_start[j]..pre_start.get(j + 1).copied().unwrap_or(f.atoms.len()))
                .collect();
            let mut added_halos = Vec::new();
            for a in 0..f.atoms.len() {
                if f.atoms[a].elem != "C" || before.iter().any(|r| r.contains(&a)) {
                    continue;
                }
                for _ in 0..f.free_valence_strict(a) {
                    let h = f.add_atom(BAtom::new(x));
                    f.add_bond(a, h, 1);
                    added_halos.push(h);
                }
            }
            f.annotate(pre.span.clone(), AnnotationKind::Substituent, added_halos, vec![]);
        }
    }

    // `(4-chlorophenyl)phenylmethanone`: methanone は置換基 2 つ (1 つなら -al の名前になる)
    if matches!(s.parent.kind, ParentKind::Chain(1)) && f.attach.is_empty() && !IN_MULT_UNIT.with(|c| c.get()) && suffixes.iter().any(|x| x.def.names.contains(&"one") || x.def.names.contains(&"thione")) {
        if let Some(c) = f.find_label("1") {
            // 置換基のない `methanone` も読まない (PubChem `Iron(5+);methanone` の methanone は CO 配位子)
            if f.free_valence(c) > 0 {
                return Err(BuildError::Semantic("methanone with one substituent".into()));
            }
        }
    }

    for (spec, span) in &parent_iso {
        apply_isotopes(&mut f, std::slice::from_ref(spec), span)?;
    }
    for (specs, span) in deferred_isotopes {
        apply_isotopes(&mut f, specs, &span)?;
    }

    // 立体
    // ロカントのある記述子を先に: `(S)-(1S)-1-chloroethane-1-sulfinamide` の (S) は残った S の中心
    // `(S)-2-amino-3,3-dimethylbutane-1-sulfinyl`: 鎖の炭素なら番号が付くので、番号のない記述子は結合点の S
    // (`(S)-4-(quinolin-3-yl)-2-methylpentane-2-sulfinamide` の S も)
    // `(R)-N-ethyl-N,2-dimethyl-N-propylbutan-1-aminium` の N も
    let ends = ["sulfin", "sulfonimid", "aminium", "amine"];
    let centre = s.suffixes.iter().find(|x| ends.iter().any(|e| x.def.names[0].contains(e))).and_then(|x| match x.locants.as_slice() {
        [l] => {
            let a = f.find_label(&l.text)?;
            f.neighbors(a).into_iter().find(|&b| f.atoms[b].elem == "S" && f.atoms[b].scope != 0 || f.atoms[b].label.starts_with('N') && f.atoms[b].charge > 0 && f.neighbors(b).len() == 4)
        }
        _ => None,
    });
    // `(R)-N-ethyl-N-methyloxolan-3-amine N-oxide`: O はこの後に付く
    let oxide = ctx.pending_oxides.as_ref().is_some_and(|(m, ls, x, _)| *m == 1 && *x == "O" && ls.iter().all(|l| l.text == "N"));
    let centre = centre.or_else(|| {
        let a = f.find_label("N").filter(|_| oxide && s.suffixes.iter().any(|x| x.def.names[0].ends_with("amine")))?;
        (f.atoms[a].elem == "N" && f.atoms[a].charge == 0 && f.neighbors(a).len() == 3).then_some(a)
    });
    for st in s.stereo.iter().filter(|x| x.locant.is_some()).chain(s.stereo.iter().filter(|x| x.locant.is_none())) {
        resolve_stereo(&mut f, st, s.stereo_qualifier, centre, ctx);
    }
    Ok(f)
}

/// 原子の対称の類 (元素・次数・結合次数からの反復ハッシュ)。結合点は区別のために数える。
fn sym_classes(f: &Frag) -> Vec<u64> {
    classes(f, &|_| None)
}

/// 決まっている R/S も区別する [`sym_classes`]。
fn stereo_classes(f: &Frag) -> Vec<u64> {
    classes(f, &|i| f.stereo.iter().find_map(|d| if let StereoDescriptor::Tetrahedral { atom, cip, .. } = d { (*atom == i).then_some(*cip) } else { None }))
}

fn classes(f: &Frag, mark: &dyn Fn(usize) -> Option<char>) -> Vec<u64> {
    use std::hash::{Hash, Hasher};
    let h = |x: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        x(&mut s);
        s.finish()
    };
    let mut cls: Vec<u64> = (0..f.atoms.len())
        .map(|i| {
            let a = &f.atoms[i];
            let att = f.attach.iter().filter(|t| t.0 == i).count();
            // (mancude の環は結合次数がまだ決まっていないので、phenyl と cyclohexyl を分けるのに印を使う)
            h(&|s| (a.elem.as_str(), a.charge, a.isotope, f.neighbors(i).len(), att, i * usize::from(att > 0), a.mancude && !a.sat, mark(i)).hash(s))
        })
        .collect();
    for _ in 0..f.atoms.len().min(12) {
        cls = (0..f.atoms.len())
            .map(|i| {
                let mut ns: Vec<(u64, u8)> = f.neighbors(i).into_iter().map(|n| (cls[n], f.bond_index(i, n).map_or(0, |b| f.bonds[b].order))).collect();
                ns.sort();
                h(&|s| (cls[i], &ns).hash(s))
            })
            .collect();
    }
    cls
}

/// ステロイドの環 (向きをそろえた並び: 隣り合う環は共有する辺を逆向きにたどる)。
/// (後ろは D-ホモ・A-ホモ・B-ホモ・C-ホモ、A-ノル・B-ノル・C-ノル)
const STEROID_RINGS: [&[&str]; 11] = [
    &["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["13", "14", "15", "16", "17"],
    &["13", "14", "15", "16", "17", "17a"], &["1", "2", "3", "4", "4a", "5", "10"], &["10", "5", "6", "7", "7a", "8", "9"], &["9", "8", "14", "13", "12a", "12", "11"],
    &["1", "2", "3", "5", "10"], &["10", "5", "6", "8", "9"], &["9", "8", "14", "13", "11"],
];

/// ステロイド以外の環の面の系: 環 (隣り合う環は共有する辺を逆向きにたどる)、判定用の結合と N の位置、
/// 面の基準の原子・その環外の環原子・基準の原子の H が β か。
struct FaceSystem {
    rings: &'static [&'static [&'static str]],
    bonds: &'static [(&'static str, &'static str)],
    nitrogens: &'static [&'static str],
    ref_atom: &'static str,
    /// 基準の原子の β / α の手 (None は H)
    ref_up: Option<&'static str>,
    ref_down: Option<&'static str>,
}

const FACE_SYSTEMS: [FaceSystem; 23] = [
    // セバン (C-ノル-D-ホモステロイド): C10 の C19 が β
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "12", "11"], &["12", "14", "15", "16", "17", "13"], &["13", "17", "20", "22", "28", "18"], &["28", "22", "23", "24", "25", "26"]],
        bonds: &[("5", "10"), ("8", "14"), ("12", "14"), ("13", "17"), ("13", "18"), ("10", "19"), ("22", "28")],
        nitrogens: &["28"],
        ref_atom: "10",
        ref_up: Some("19"),
        ref_down: Some("9"),
    },
    // エルゴリン: D 環 (5..10) と C 環。天然の 5R,10R で H-5 が β
    FaceSystem {
        rings: &[&["5", "6", "7", "8", "9", "10"], &["5", "10", "11", "16", "3", "4"]],
        bonds: &[("5", "10"), ("3", "16"), ("11", "16"), ("5", "6"), ("10", "11")],
        nitrogens: &["6"],
        ref_atom: "5",
        ref_up: None,
        ref_down: Some("4"),
    },
    // ヨヒンバン: D 環 (3, 4, 21, 20, 15, 14), E 環, C 環。H-15 が α
    FaceSystem {
        rings: &[&["3", "4", "21", "20", "15", "14"], &["15", "20", "19", "18", "17", "16"], &["4", "3", "2", "7", "6", "5"]],
        bonds: &[("3", "14"), ("15", "20"), ("2", "7"), ("3", "4"), ("20", "21")],
        nitrogens: &["1", "4"],
        ref_atom: "15",
        ref_up: Some("16"),
        ref_down: None,
    },
    // モルヒナン: C 環 (13, 5, 6, 7, 8, 14), B 環, D 環。C13 のエタンアミンの橋 (C15) が β
    FaceSystem {
        rings: &[&["13", "5", "6", "7", "8", "14"], &["13", "14", "9", "10", "11", "12"], &["9", "14", "13", "15", "16", "17"]],
        bonds: &[("13", "5"), ("13", "15"), ("9", "17"), ("14", "9"), ("4", "12")],
        nitrogens: &["17"],
        ref_atom: "13",
        ref_up: Some("15"),
        ref_down: Some("12"),
    },
    // シンコナン: キヌクリジンの環 (8, 1, 2, 3, 4, 7)。C4 の C5 の橋を基準に (8α = キニーネの C8)
    FaceSystem {
        rings: &[&["8", "1", "2", "3", "4", "7"]],
        bonds: &[("8", "9"), ("4", "7"), ("3", "10"), ("1", "8"), ("4", "5")],
        nitrogens: &["1", "1'"],
        ref_atom: "4",
        ref_up: None,
        ref_down: Some("5"),
    },
    // トロパン: ピペリジン環 (1..5, 8) とピロリジン環。C1 の C7 (2 炭素の橋) を基準に
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "8"], &["1", "7", "6", "5", "8"]],
        bonds: &[("1", "2"), ("1", "7"), ("5", "6"), ("6", "7"), ("1", "8"), ("5", "8")],
        nitrogens: &["8"],
        ref_atom: "1",
        ref_up: None,
        ref_down: Some("7"),
    },
    // 五環性トリテルペン (A..D はステロイドと同じ並び; C10 の C25 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["13", "14", "15", "16", "17", "18"], &["18", "17", "22", "21", "20", "19"]],
        bonds: &[("5", "10"), ("8", "14"), ("13", "18"), ("17", "18"), ("10", "25"), ("18", "19"), ("20", "21"), ("17", "22")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("25"),
        ref_down: Some("9"),
    },
    // 五環性トリテルペン (A..D はステロイドと同じ並び; C10 の C25 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["13", "14", "15", "16", "17", "18"], &["18", "17", "22", "21", "19"]],
        bonds: &[("5", "10"), ("8", "14"), ("13", "18"), ("17", "18"), ("10", "25"), ("18", "19"), ("19", "21"), ("17", "22")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("25"),
        ref_down: Some("9"),
    },
    // 五環性トリテルペン (A..D はステロイドと同じ並び; C10 の C25 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["13", "14", "15", "16", "17", "18"], &["18", "17", "21", "20", "19"]],
        bonds: &[("5", "10"), ("8", "14"), ("13", "18"), ("17", "18"), ("10", "25"), ("18", "19"), ("17", "21"), ("20", "21")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("25"),
        ref_down: Some("9"),
    },
    // カウラン (CAS の母体 = ent の骨格。C10 の C20 は α)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["14", "8", "15", "16", "13"]],
        bonds: &[("5", "10"), ("8", "15"), ("13", "16"), ("8", "14"), ("10", "20")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("9"),
        ref_down: Some("20"),
    },
    // 三環性ジテルペン (アビエタン、ピマラン、ポドカルパン; C10 の C20 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"]],
        bonds: &[("5", "10"), ("8", "14"), ("13", "14"), ("9", "11"), ("10", "20")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("20"),
        ref_down: Some("9"),
    },
    // ラブダン (C9 の側鎖 C11, C8 の C17)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"]],
        bonds: &[("5", "10"), ("9", "11"), ("8", "17"), ("10", "20")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("20"),
        ref_down: Some("9"),
    },
    // ドリマン (C10 の C15 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"]],
        bonds: &[("5", "10"), ("9", "11"), ("8", "12"), ("10", "15")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("15"),
        ref_down: Some("9"),
    },
    // オイデスマン (C10 の C14 が β)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"]],
        bonds: &[("5", "10"), ("10", "14"), ("7", "11"), ("4", "15")],
        nitrogens: &[],
        ref_atom: "10",
        ref_up: Some("14"),
        ref_down: Some("9"),
    },
    // トリコテカン
    FaceSystem {
        rings: &[&["6", "7", "8", "9", "10", "11"], &["2", "1", "11", "6", "5", "12"], &["2", "3", "4", "5", "12"]],
        bonds: &[("5", "14"), ("6", "15"), ("12", "13"), ("9", "16")],
        nitrogens: &[],
        ref_atom: "6",
        ref_up: Some("15"),
        ref_down: Some("7"),
    },
    // タキサン (C8 の C19 が β)
    FaceSystem {
        rings: &[&["3", "4", "5", "6", "7", "8"], &["1", "2", "3", "8", "9", "10", "11", "15"], &["1", "15", "11", "12", "13", "14"]],
        bonds: &[("8", "19"), ("4", "20"), ("12", "18"), ("15", "16")],
        nitrogens: &[],
        ref_atom: "8",
        ref_up: Some("19"),
        ref_down: Some("9"),
    },
    // プロスタン: 5 員環 (8..12)。C8 の鎖 (C7) が α
    FaceSystem {
        rings: &[&["8", "9", "10", "11", "12"]],
        bonds: &[("7", "8"), ("8", "9"), ("8", "12"), ("10", "11"), ("12", "13")],
        nitrogens: &[],
        ref_atom: "8",
        ref_up: None,
        ref_down: Some("7"),
    },
    // セファム・セフェム: 6 員環と β-ラクタム。C6 の H が α
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "6"], &["6", "5", "8", "7"]],
        bonds: &[("1", "6"), ("5", "6"), ("5", "8"), ("6", "7"), ("7", "8")],
        nitrogens: &["5"],
        ref_atom: "6",
        ref_up: Some("7"),
        ref_down: None,
    },
    // ペナム・ペネム: 5 員環と β-ラクタム。C5 の H が α
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5"], &["5", "4", "7", "6"]],
        bonds: &[("1", "5"), ("4", "5"), ("4", "7"), ("5", "6"), ("6", "7")],
        nitrogens: &["4"],
        ref_atom: "5",
        ref_up: Some("6"),
        ref_down: None,
    },
    // アコニタン: A 環から順に縮合環をたどる
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "5", "11"], &["5", "6", "7", "17", "11"], &["7", "8", "9", "10", "11", "17"], &["8", "15", "16", "13", "14", "9"], &["9", "14", "13", "12", "10"]],
        bonds: &[("4", "19"), ("5", "11"), ("7", "17"), ("8", "15"), ("13", "16")],
        nitrogens: &["20"],
        ref_atom: "4",
        ref_up: Some("19"),
        ref_down: None,
    },
    // ジベラン: A, B, C, D 環
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "4a", "10a"], &["4a", "4b", "9a", "10", "10a"], &["4b", "5", "6", "7", "11", "9a"], &["7", "8", "9", "9a", "11"]],
        bonds: &[("4a", "4b"), ("10", "10a"), ("9a", "11"), ("7", "8")],
        nitrogens: &[],
        ref_atom: "9a",
        ref_up: Some("11"),
        ref_down: Some("9"),
    },
    // エブルナメニン: D, C, E 環。C16 のエチルが α
    FaceSystem {
        rings: &[&["3", "4", "19", "18", "17", "16"], &["3", "2", "7", "6", "5", "4"], &["2", "3", "16", "15", "14", "1"]],
        bonds: &[("3", "16"), ("2", "3"), ("1", "14"), ("4", "19")],
        nitrogens: &["1", "4"],
        ref_atom: "16",
        ref_up: Some("15"),
        ref_down: Some("20"),
    },
    // クリナン: C 環。C10b のエタノ橋 (C11)
    FaceSystem {
        rings: &[&["1", "2", "3", "4", "4a", "10b"]],
        bonds: &[("10b", "11"), ("4", "4a"), ("5", "12"), ("10a", "10b")],
        nitrogens: &["5"],
        ref_atom: "10b",
        ref_up: Some("11"),
        ref_down: Some("10a"),
    },
];


/// 環の橋の原子を足す。番号は、ほかの橋も含めて高いロカントの橋頭に付くものから。橋ごとの最初の番号を返す
/// (環の橋がなければ空)。
fn ring_bridges(f: &mut Frag, s: &SubstAst) -> R<Vec<u32>> {
    // `6,9-(epoxyethano)-8,9b-methano…`: 橋頭を内部の炭素の前の番号 (9b) で書いた名前は、橋の原子の番号も前の番号の順
    for l in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Bridge(_))).flat_map(|p| &p.locants) {
        if l.text.ends_with(|c: char| c.is_ascii_lowercase()) && f.find_label(&l.text).is_none_or(|a| f.atoms[a].label != l.text) {
            if let Some(x) = f.atoms.iter_mut().find(|x| x.scope == 0 && x.alias.split('|').any(|t| t == l.text)) {
                x.alias = format!("{}|{}", x.alias, x.label);
                x.label = l.text.clone();
            }
        }
    }
    let own = |p: &PrefixAst| matches!(&p.body, PrefixBody::Bridge(b) if b.starts_with('@'));
    if !s.prefixes.iter().any(own) {
        return Ok(vec![]);
    }
    let mut all: Vec<(usize, usize, &str, Span)> = Vec::new();
    for pre in &s.prefixes {
        let PrefixBody::Bridge(b) = &pre.body else { continue };
        let bspan = match pre.locants.last() {
            Some(l) if l.span.end + 1 < pre.span.end => (l.span.end + 1)..pre.span.end,
            _ => pre.span.clone(),
        };
        for pair in pre.locants.chunks(2) {
            let [la, lb] = pair else { return Err(BuildError::Locant("bridge needs locant pairs".into())) };
            all.push((atom_at(f, la)?, atom_at(f, lb)?, b, bspan.clone()));
        }
    }
    all.sort_by_cached_key(|&(a, b, _, _)| {
        let mut k = [label_key(&f.atoms[a].label), label_key(&f.atoms[b].label)];
        k.sort();
        k.reverse();
        std::cmp::Reverse(k)
    });
    let mut next = f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0) + 1;
    let mut starts = Vec::new();
    for (a, b, text, bspan) in all {
        starts.push(next);
        let Some((ring, at)) = text.strip_prefix('@').and_then(|t| t.split_once('@')) else {
            next += text.chars().filter(char::is_ascii_uppercase).count() as u32;
            continue;
        };
        let els: Vec<&str> = ring.split(' ').collect();
        let n = els.len();
        let at: Vec<usize> = at.split(',').filter_map(|x| x.parse().ok()).filter(|x| (1..=n).contains(x)).collect();
        let [x, y] = at[..] else { return Err(BuildError::Locant("bridge ring locants".into())) };
        if x == y || a == b {
            return Err(BuildError::Locant("bridge between the same atom".into()));
        }
        let ids: Vec<usize> = els
            .iter()
            .map(|el| {
                let mut t = BAtom::new(el);
                t.mancude = true;
                f.add_atom(t)
            })
            .collect();
        f.annotate(bspan, AnnotationKind::Bridge, ids.clone(), vec![]);
        for i in 0..n {
            f.add_bond(ids[i], ids[(i + 1) % n], 1);
            if let Some(b) = f.bonds.last_mut() {
                b.mancude = true;
            }
        }
        f.add_bond(a, ids[x - 1], 1);
        f.add_bond(b, ids[y - 1], 1);
        // 高いロカントの橋頭に付く原子から環をまわる: ヘテロ原子が低く、次にもう 1 つの付け根が低い向き (P-25.4.4.1)
        let (from, to) = if label_key(&f.atoms[b].label) > label_key(&f.atoms[a].label) { (y - 1, x - 1) } else { (x - 1, y - 1) };
        let way = |step: usize| -> Vec<usize> { (0..n).map(|k| (from + k * step) % n).collect() };
        let key = |v: &Vec<usize>| {
            let het: Vec<usize> = (0..n).filter(|&i| els[v[i]] != "C").collect();
            (het, v.iter().position(|&i| i == to))
        };
        let v = std::cmp::min_by_key(way(1), way(n - 1), key);
        for (k, i) in v.into_iter().enumerate() {
            f.atoms[ids[i]].label = (next + k as u32).to_string();
        }
        next += n as u32;
    }
    Ok(starts)
}

/// 生体アミンの保持名のロカントのない接頭語 (`build_subst_uncached` の注を参照)。書き換えたら Some
fn biogenic_amine_n_prefixes(s: &SubstAst) -> R<Option<SubstAst>> {
    const AMINES: &[&str] = &["tryptamine", "histamine", "tyramine", "dopamine", "serotonin", "octopamine", "putrescine", "cadaverine"];
    // (カテコールアミンのロカントのない接頭語は α 位・O・N のどれにも書かれる: `ethylnorepinephrine` は α-エチル)
    // (ビタミンの保持名も位置が決まらない)
    const NO_DEFAULT: &[&str] = &[
        "epinephrine", "adrenaline", "norepinephrine", "noradrenaline", "thiamine", "thiamin", "pyridoxine", "pyridoxal", "pyridoxamine", "riboflavin",
        "folic acid", "creatine", "creatinine", "niacin", "pantothenic acid", "pantothenate", "glutathione",
    ];
    let ParentKind::Ring(d) = &s.parent.kind else { return Ok(None) };
    if s.prefixes.iter().all(|p| !p.locants.is_empty()) {
        return Ok(None);
    }
    if NO_DEFAULT.contains(&d.name) {
        return Err(BuildError::Locant("unlocanted prefix on a retained name".into()));
    }
    if !AMINES.contains(&d.name) {
        return Ok(None);
    }
    let diamine = matches!(d.name, "putrescine" | "cadaverine");
    let n_group = |p: &PrefixAst| {
        matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (
            matches!(x.parent.kind, ParentKind::Chain(_)) && x.parent.unsat.is_empty() && x.suffixes.len() == 1 && matches!(x.suffixes[0].def.names[0], "yl" | "oyl")
            || matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "acetyl" | "methyl" | "ethyl" | "benzyl" | "formyl" | "propionyl" | "butyryl" | "benzoyl"))
            // (`acetyl` は酢酸のアシル形)
            || matches!(&x.parent.kind, ParentKind::Acid(..))))
    };
    // (前の接頭語に続けて書いたもの `2-pentafluoroethyl` は入れ子の読みがあるので、ここでは決めない)
    let joined = (1..s.prefixes.len()).any(|i| s.prefixes[i].locants.is_empty() && s.prefixes[i - 1].span.end == s.prefixes[i].span.start);
    if joined {
        return Ok(None);
    }
    let mut m = s.clone();
    for p in m.prefixes.iter_mut().filter(|p| p.locants.is_empty()) {
        if !n_group(p) || p.mult > 2 || diamine && p.mult > 1 {
            return Err(BuildError::Locant("unlocanted prefix on a biogenic amine".into()));
        }
        p.locants = (0..p.mult).map(|_| Locant { text: "N".into(), span: p.span.clone(), lambda: None }).collect();
    }
    Ok(Some(m))
}

/// N のロカントの鎖のアルキルを入れ子にしない基 (`regroup_variants` と parser の rank で同じもの)
pub(crate) const N_FREE_CARRIERS: &[&str] = &["phenoxy", "benzyloxy", "morpholino", "piperidino", "pyrrolidino", "thiomorpholino"];

