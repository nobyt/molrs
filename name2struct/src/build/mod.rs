//! 構文木から内部表現 ([`Structure`]) を組み立てる。

pub mod frag;
pub mod fusion;

use std::collections::HashMap;

use crate::ast::*;
use crate::dialect::{Dialect, DialectFeature, DialectSet, FeatureKind};
use crate::lexicon::{AcidForm, IonKind, SufMode};
use crate::parser::ParsedName;
use crate::structure::{Atom, Bond, BondOrder, Component, StereoDescriptor, StereoMode, Structure};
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
    pending_oxides: Option<(u32, Vec<Locant>)>,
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

/// SMILES に水素 (`[NH4+]`, `[H+]`) があるか。`[Hg+2]`, `[Hf+4]` の H は元素記号の一部。
fn smiles_has_h(s: &str) -> bool {
    let b = s.as_bytes();
    (0..b.len()).any(|i| b[i] == b'H' && !b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()))
}

/// CAS の酸付加塩 `Piperidine, ..., monomethanesulfonate`, `... oxalate`: 中性の塩基に陽イオンなしで
/// 陰イオンの語が付いたら、その酸 (中性) を付加物とみなす (PubChem の構造も中性の酸)。
/// `ethylene glycol diacetate`, `triethylene glycol dimethacrylate`, `glycerol triacetate`:
/// 塩基性の N を持たないアルコール 1 語 + カルボン酸陰イオンの語は、塩でなくエステル。
/// 陰イオンの数だけアルコールの OH (sp3 炭素の上) をアシル化する。
fn esterify_diol(words: &[&WordAst], ps: &mut Vec<Piece>) -> bool {
    // 語は化合物か陰イオンだけ (陽イオンの語や置換基の語があれば塩・エステルの別の形)
    let plain = words.iter().all(|w| match w {
        WordAst::Subst(s) => !s.is_substituent(),
        WordAst::Ion { def, .. } => def.kind == (IonKind::Anion { covalent: false }),
        _ => false,
    });
    if words.len() < 2 || !plain || ps.len() < 2 {
        return false;
    }
    // PubChem の `Phenol, 4-butyl-, acetate` (フェノール 1 つ) は混合物の記録。diacetate や `-2-ol formate` はエステル
    let phenol = words.iter().any(|w| matches!(w, WordAst::Subst(s) if matches!(&s.parent.kind, ParentKind::Ring(d) if d.name == "phenol")));
    esterify_pieces_with(ps, !phenol)
}

/// 中性の成分 1 つ + カルボキシラートの成分: アルコールの OH をアシル化して 1 成分にする。
fn esterify_pieces(ps: &mut Vec<Piece>) -> bool {
    esterify_pieces_with(ps, true)
}

/// `aromatic_one`: フェノールの OH 1 つだけでもエステルにする
fn esterify_pieces_with(ps: &mut Vec<Piece>, aromatic_one: bool) -> bool {
    let Some(bi) = ps.iter().position(|p| p.comp.charge() == 0) else { return false };
    if ps.iter().enumerate().any(|(i, p)| i != bi && p.comp.charge() >= 0) {
        return false;
    }
    let base = &ps[bi].comp;
    let nb = |c: &Component, a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    // 塩になる N (アミン・ピリジン) があれば塩と読む。アミド・ピロール型の N (`2,2'-biindole-3,3'-diol diacetate`) は除く
    let nonbasic_n = |n: usize| {
        let ns = nb(base, n);
        let has_double = |x: usize| nb(base, x).iter().any(|&(_, o)| o == 2);
        ns.iter().all(|&(_, o)| o == 1)
            && (ns.iter().any(|&(x, _)| base.atoms[x].element == "C" && nb(base, x).iter().any(|&(y, o)| o == 2 && base.atoms[y].element == "O"))
                || ns.iter().filter(|&&(x, _)| has_double(x)).count() >= 2)
    };
    if base.atoms.iter().any(|a| a.charge != 0) {
        return false;
    }
    let basic_n = base.atoms.iter().enumerate().filter(|(i, a)| a.element == "N" && !nonbasic_n(*i)).count();
    // アルコールの O (H 1 つ、sp3 炭素 1 つに結合)。その後にフェノールの O (`2,6-diiodophenol acetate`)
    let oh_on = |sp3: bool| -> Vec<usize> {
        (0..base.atoms.len())
            .filter(|&o| {
                let a = &base.atoms[o];
                let n = nb(base, o);
                a.element == "O"
                    && a.hydrogens == 1
                    && n.len() == 1
                    && base.atoms[n[0].0].element == "C"
                    && nb(base, n[0].0).iter().all(|&(_, ord)| ord == 1) == sp3
                    && (sp3 || nb(base, n[0].0).iter().all(|&(x, ord)| ord == 1 || base.atoms[x].element == "C"))
            })
            .collect()
    };
    let mut ohs = oh_on(true);
    ohs.extend(oh_on(false));
    // 陰イオンはそれぞれカルボキシラート 1 つ (O- が C(=O) に付く)
    let mut acyls: Vec<(usize, usize)> = Vec::new(); // (piece, O- の原子)
    let mut need = 0usize;
    for (i, p) in ps.iter().enumerate() {
        if i == bi {
            continue;
        }
        // ニトロ基 ([N+](=O)[O-]) の電荷は数えない (`3,5-dinitrobenzoate`)
        let nitro_o = |a: usize| nb(&p.comp, a).iter().any(|&(x, _)| p.comp.atoms[x].element == "N" && p.comp.atoms[x].charge == 1);
        let neg: Vec<usize> = (0..p.comp.atoms.len()).filter(|&a| p.comp.atoms[a].charge < 0 && !nitro_o(a)).collect();
        if p.comp.charge() != -1 {
            return false;
        }
        let [o] = neg.as_slice() else { return false };
        let n = nb(&p.comp, *o);
        let carboxylate = p.comp.atoms[*o].element == "O" && p.comp.atoms[*o].charge == -1 && n.len() == 1 && {
            let c = n[0].0;
            // スルホナート (`Cyclohexanone, 3-(hydroxymethyl)-, p-toluenesulfonate`) もエステルにする
            (p.comp.atoms[c].element == "C" || p.comp.atoms[c].element == "S") && nb(&p.comp, c).iter().any(|&(x, ord)| ord == 2 && p.comp.atoms[x].element == "O")
        };
        if !carboxylate {
            return false;
        }
        need += p.count as usize;
        acyls.push((i, *o));
    }
    let n_sp3 = oh_on(true).len();
    // 塩基性の N があっても、酸の数が N より多く OH の数と同じなら (`aporphine-10,11-diol, diacetate`) エステル
    if basic_n > 0 && !(need >= 2 && need > basic_n && ohs.len() == need) {
        return false;
    }
    if need == 0 || ohs.len() < need || ps[bi].count != 1 || need > n_sp3 && need == 1 && !aromatic_one {
        return false;
    }
    let mut comp = ps[bi].comp.clone();
    let mut k = 0;
    for &(pi, o_neg) in &acyls {
        for _ in 0..ps[pi].count {
            let an = &ps[pi].comp;
            let c_acyl = nb(an, o_neg)[0].0;
            let mut map = vec![usize::MAX; an.atoms.len()];
            for (j, a) in an.atoms.iter().enumerate() {
                if j == o_neg {
                    continue;
                }
                map[j] = comp.atoms.len();
                comp.atoms.push(a.clone());
            }
            for b in &an.bonds {
                if b.a != o_neg && b.b != o_neg {
                    comp.bonds.push(Bond { a: map[b.a], b: map[b.b], order: b.order });
                }
            }
            for st in &an.stereo {
                match st {
                    StereoDescriptor::Tetrahedral { atom, cip, mode } if map[*atom] != usize::MAX => comp.stereo.push(StereoDescriptor::Tetrahedral { atom: map[*atom], cip: *cip, mode: *mode }),
                    StereoDescriptor::RingRelative { a, b, cis } if map[*a] != usize::MAX && map[*b] != usize::MAX => {
                        comp.stereo.push(StereoDescriptor::RingRelative { a: map[*a], b: map[*b], cis: *cis })
                    }
                    StereoDescriptor::DoubleBond { a, b, cip, cis_trans } if map[*a] != usize::MAX && map[*b] != usize::MAX => {
                        comp.stereo.push(StereoDescriptor::DoubleBond { a: map[*a], b: map[*b], cip: *cip, cis_trans: cis_trans.clone() })
                    }
                    _ => {}
                }
            }
            let o = ohs[k];
            k += 1;
            comp.atoms[o].hydrogens = 0;
            comp.bonds.push(Bond { a: o, b: map[c_acyl], order: BondOrder::Single });
        }
    }
    let count = ps[bi].count;
    ps.clear();
    ps.push(Piece { comp, count, explicit: false });
    true
}

/// CAS `Ammonium, (2-hydroxyethyl)trimethyl-, chloride, allylcarbamate`, `Piperidinium, ...-4-hydroxy-, bromide, ...valerate`:
/// 陽イオン 1 つ + ハロゲン化物などの陰イオン + カルボキシラート 1 つで負電荷が 1 余るなら、カルボキシラートは
/// 陽イオンの OH のエステル。
fn esterify_cation_salt(ps: &mut Vec<Piece>) -> bool {
    let total: i64 = ps.iter().map(|p| p.comp.charge() as i64 * p.count as i64).sum();
    if total != -1 {
        return false;
    }
    let cations: Vec<usize> = (0..ps.len()).filter(|&i| ps[i].comp.charge() > 0).collect();
    let [ci] = cations.as_slice() else { return false };
    if ps[*ci].count != 1 {
        return false;
    }
    let nb = |c: &Component, a: usize| -> Vec<(usize, u8)> {
        c.bonds
            .iter()
            .filter_map(|b| if b.a == a { Some((b.b, b.order.as_u8())) } else if b.b == a { Some((b.a, b.order.as_u8())) } else { None })
            .collect()
    };
    // カルボキシラート (O- が C(=O) に付く) の陰イオン
    let carbox = |c: &Component| -> Option<usize> {
        let negs: Vec<usize> = (0..c.atoms.len()).filter(|&a| c.atoms[a].charge < 0).collect();
        let [o] = negs.as_slice() else { return None };
        let n = nb(c, *o);
        (c.atoms[*o].element == "O" && n.len() == 1 && c.atoms[n[0].0].element == "C" && nb(c, n[0].0).iter().any(|&(x, ord)| ord == 2 && c.atoms[x].element == "O")).then_some(*o)
    };
    let acyls: Vec<usize> = (0..ps.len()).filter(|&i| i != *ci && ps[i].count == 1 && ps[i].comp.atoms.len() > 2 && carbox(&ps[i].comp).is_some()).collect();
    let [ai] = acyls.as_slice() else { return false };
    if !(0..ps.len()).any(|i| i != *ci && i != *ai && ps[i].comp.charge() < 0) {
        return false;
    }
    let base = &ps[*ci].comp;
    let ohs: Vec<usize> = (0..base.atoms.len())
        .filter(|&o| {
            let n = nb(base, o);
            base.atoms[o].element == "O" && base.atoms[o].hydrogens == 1 && base.atoms[o].charge == 0 && n.len() == 1 && base.atoms[n[0].0].element == "C"
        })
        .collect();
    let [o] = ohs.as_slice() else { return false };
    let an = ps[*ai].comp.clone();
    let o_neg = carbox(&an).unwrap();
    let c_acyl = nb(&an, o_neg)[0].0;
    let comp = &mut ps[*ci].comp;
    let mut map = vec![usize::MAX; an.atoms.len()];
    for (j, a) in an.atoms.iter().enumerate() {
        if j != o_neg {
            map[j] = comp.atoms.len();
            comp.atoms.push(a.clone());
        }
    }
    for b in &an.bonds {
        if b.a != o_neg && b.b != o_neg {
            comp.bonds.push(Bond { a: map[b.a], b: map[b.b], order: b.order });
        }
    }
    for st in &an.stereo {
        if let StereoDescriptor::Tetrahedral { atom, cip, mode } = st {
            if map[*atom] != usize::MAX {
                comp.stereo.push(StereoDescriptor::Tetrahedral { atom: map[*atom], cip: *cip, mode: *mode });
            }
        }
    }
    comp.atoms[*o].hydrogens = 0;
    comp.bonds.push(Bond { a: *o, b: map[c_acyl], order: BondOrder::Single });
    ps.remove(*ai);
    true
}

fn protonate_acid_salt(words: &[&WordAst], ps: &mut [Piece]) {
    let anion_words = words.iter().filter(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == (IonKind::Anion { covalent: false }))).count();
    let base_words = words.iter().filter(|w| matches!(w, WordAst::Subst(s) if !s.is_substituent())).count();
    // (`Guanidine, ..., sulfate, hydrate`: 水和の語は数えない)
    let hydrate_words = words.iter().filter(|w| matches!(w, WordAst::Class { word: ClassWord::Hydrate, .. })).count();
    if words.len() < 2 || anion_words + base_words + hydrate_words != words.len() {
        return;
    }
    // 陽イオンの成分があれば塩のまま (ニトロ基の N+ は数えない: 正味の電荷で見る)
    if ps.iter().any(|p| p.comp.charge() > 0) {
        return;
    }
    let neutral_org = ps.iter().any(|p| p.comp.charge() == 0 && p.comp.atoms.iter().any(|a| a.element == "C"));
    if !neutral_org {
        return;
    }
    // 負電荷が O/S/N/ハロゲン以外 (`tetrafluoroborate` の B, `hexafluorophosphate` の P) なら酸の形にしない
    let protonable = |e: &str| matches!(e, "O" | "S" | "Se" | "N" | "F" | "Cl" | "Br" | "I" | "C");
    // 陽イオンの原子を含む無機の陰イオン (nitrate) はそのまま (PubChem の書き方)。picrate (有機) は酸の形
    let inorganic_zwitter = |c: &Component| c.atoms.iter().any(|a| a.charge > 0) && !c.atoms.iter().any(|a| a.element == "C");
    for p in ps.iter_mut().filter(|p| p.comp.charge() < 0 && !inorganic_zwitter(&p.comp) && p.comp.atoms.iter().all(|a| a.charge >= 0 || protonable(&a.element))) {
        // ニトロ基・N-オキシドの O- (隣の陽イオンと対になるもの、陽イオン 1 つに 1 つ) はそのまま。
        // 硝酸イオンの余りの O- はプロトン化する
        let mut paired = vec![false; p.comp.atoms.len()];
        for c in 0..p.comp.atoms.len() {
            if p.comp.atoms[c].charge <= 0 {
                continue;
            }
            let nb = p.comp.bonds.iter().filter_map(|b| if b.a == c { Some(b.b) } else if b.b == c { Some(b.a) } else { None });
            if let Some(o) = nb.into_iter().find(|&o| p.comp.atoms[o].charge < 0 && !paired[o]) {
                paired[o] = true;
            }
        }
        for (i, a) in p.comp.atoms.iter_mut().enumerate() {
            if a.charge < 0 && !paired[i] {
                a.hydrogens += (-a.charge) as u8;
                a.charge = 0;
            }
        }
    }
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

/// 置換基のないエタン・単環のシクロアルカン: どの位置に電荷を置いても同じ (`ethanide`, `cyclohexanide`)。
fn all_same(f: &Frag, cands: &[usize]) -> bool {
    let n = f.atoms.len();
    cands.len() == n
        && f.atoms.iter().all(|a| a.elem == "C" && a.charge == 0 && !a.mancude)
        && f.bonds.iter().all(|b| b.order == 1)
        && (n == 2 || f.bonds.len() == n && (0..n).all(|a| f.neighbors(a).len() == 2))
}

/// 塩の個数をそろえる (個数が書かれていないときだけ)。
fn balance(pieces: &mut [Piece], ctx: &mut Ctx) {
    let total: i32 = pieces.iter().map(|p| p.comp.charge() * p.count as i32).sum();
    if total == 0 {
        return;
    }
    let cats: Vec<usize> = (0..pieces.len()).filter(|&i| pieces[i].comp.charge() > 0).collect();
    let ans: Vec<usize> = (0..pieces.len()).filter(|&i| pieces[i].comp.charge() < 0).collect();
    if cats.len() == 1 && ans.len() == 1 && !pieces[cats[0]].explicit && !pieces[ans[0]].explicit {
        let qc = pieces[cats[0]].comp.charge();
        let qa = -pieces[ans[0]].comp.charge();
        let l = lcm(qc, qa);
        pieces[cats[0]].count = (l / qc) as u32;
        pieces[ans[0]].count = (l / qa) as u32;
    } else if cats.len() == 1 && ans.len() == 1 && pieces[cats[0]].explicit != pieces[ans[0]].explicit {
        // `...piperazinium dichloride`: 個数の書かれていない側をそろえる
        let (fixed, free) = if pieces[ans[0]].explicit { (ans[0], cats[0]) } else { (cats[0], ans[0]) };
        let q = pieces[fixed].comp.charge().abs() * pieces[fixed].count as i32;
        // `Glycine, N,N-bis(carboxymethyl)-, dilithium salt`, `citric acid disodium salt`: 多塩基酸は 1 分子の
        // カルボキシ基の数で合わせる (分子を増やしたり電荷を余らせたりしない。PubChem と同じ)
        if free == ans[0] && pieces[free].count == 1 {
            adjust_carboxylates(&mut pieces[free].comp, q);
        }
        let qf = pieces[free].comp.charge().abs();
        if q % qf == 0 {
            pieces[free].count = (q / qf) as u32;
        } else {
            ctx.warnings.push(format!("net charge {total:+}"));
        }
    } else {
        ctx.warnings.push(format!("net charge {total:+}"));
    }
}

/// 陰イオンの電荷が -want になるようにカルボキシ基の O を脱プロトン化・プロトン化する (できるだけ)。
fn adjust_carboxylates(c: &mut Component, want: i32) {
    let nbrs = |c: &Component, i: usize| -> Vec<usize> { c.bonds.iter().filter_map(|b| if b.a == i { Some(b.b) } else if b.b == i { Some(b.a) } else { None }).collect() };
    // カルボキシの O (単結合で C に、その C は別の O と二重結合)
    let carboxy_o = |c: &Component, o: usize| -> bool {
        let a = &c.atoms[o];
        if a.element != "O" || a.isotope.is_some() {
            return false;
        }
        let ns = nbrs(c, o);
        if ns.len() != 1 || c.atoms[ns[0]].element != "C" {
            return false;
        }
        let cc = ns[0];
        c.bonds.iter().any(|b| (b.a == cc || b.b == cc) && b.order == BondOrder::Double && {
            let x = if b.a == cc { b.b } else { b.a };
            x != o && c.atoms[x].element == "O"
        })
    };
    let mut q = -c.charge();
    if want <= 0 || q <= 0 || q == want {
        return;
    }
    let idx: Vec<usize> = (0..c.atoms.len()).filter(|&i| carboxy_o(c, i)).collect();
    if q < want {
        for &i in &idx {
            if q == want {
                break;
            }
            if c.atoms[i].charge == 0 && c.atoms[i].hydrogens == 1 {
                c.atoms[i].hydrogens = 0;
                c.atoms[i].charge = -1;
                q += 1;
            }
        }
    } else {
        for &i in idx.iter().rev() {
            if q == want {
                break;
            }
            if c.atoms[i].charge == -1 && c.atoms[i].hydrogens == 0 {
                c.atoms[i].hydrogens = 1;
                c.atoms[i].charge = 0;
                q -= 1;
            }
        }
    }
}

fn lcm(a: i32, b: i32) -> i32 {
    fn gcd(a: i32, b: i32) -> i32 {
        if b == 0 {
            a
        } else {
            gcd(b, a % b)
        }
    }
    a / gcd(a, b) * b
}

// ----------------------------------------------------------------------
// 語の組み合わせ (官能種類命名・塩)
// ----------------------------------------------------------------------

fn template(smiles: &str) -> R<Frag> {
    Frag::from_template(smiles, None)
}

fn finish(mut f: Frag, span: &Span, ctx: &mut Ctx) -> R<Component> {
    if let Some((mult, locs)) = ctx.pending_oxides.take() {
        add_oxides_frag(&mut f, mult, &locs)?;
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

/// アルカリ金属・Mg と炭素・ハロゲンの結合を切ってイオンにする (`[Li+].[CH2-]CCC`, `[Mg+2].[CH3-].[Br-]`)。
fn ionize_organometal(c: &mut Component) {
    let deg = |i: usize| c.bonds.iter().filter(|b| b.a == i || b.b == i).count();
    let metals: Vec<usize> = (0..c.atoms.len()).filter(|&i| (matches!(c.atoms[i].element.as_str(), "Li" | "Na" | "K" | "Rb" | "Cs" | "Mg" | "Ca" | "Sr" | "Ba") || c.atoms[i].element == "Zn" && deg(i) == 1) && c.atoms[i].charge == 0).collect();
    let mut keep = Vec::new();
    for b in std::mem::take(&mut c.bonds) {
        let m = if metals.contains(&b.a) { Some((b.a, b.b)) } else if metals.contains(&b.b) { Some((b.b, b.a)) } else { None };
        match m {
            Some((m, o)) if b.order == BondOrder::Single => {
                c.atoms[m].charge += 1;
                c.atoms[o].charge -= 1;
            }
            _ => keep.push(b),
        }
    }
    c.bonds = keep;
    // `phenylzinc bromide`: ハロゲン化物の語は別の成分なので Zn は 2+
    for &m in &metals {
        if c.atoms[m].element == "Zn" && c.atoms[m].charge == 1 {
            c.atoms[m].charge = 2;
        }
    }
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
            !(matches!(f.atoms[a].elem.as_str(), "S" | "Se" | "Te" | "P") && (o > 1 || bare))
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
    if let [WordAst::Class { word: ClassWord::Hydrate, mult, .. }] = words.as_slice() {
        out.push(piece(finish(template("O")?, &(0..0), ctx)?, *mult, true));
        return Ok(out);
    }
    // 末尾の水和水・付加物
    while let Some(last) = words.last() {
        match last {
            WordAst::Class { word: ClassWord::Hydrate, mult, .. } if words.len() > 1 => {
                out.push(piece(finish(template("O")?, &(0..0), ctx)?, *mult, true));
                words.pop();
            }
            WordAst::Ion { def, mult, .. } if def.kind == IonKind::Adduct && words.len() > 1 => {
                out.push(piece(finish(template(def.smiles)?, &(0..0), ctx)?, *mult, true));
                words.pop();
            }
            _ => break,
        }
    }
    let deriv = |w: &WordAst| matches!(w, WordAst::Class { word: ClassWord::Oxide | ClassWord::Oxime | ClassWord::Hydrazone | ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone, .. });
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
        && (matches!(words[words.len() - 2], WordAst::Class { word: ClassWord::Oxide, .. }) || matches!(words[words.len() - 3], WordAst::Subst(s) if !s.is_substituent()))
        && matches!(words[words.len() - 1], WordAst::Ion { def, .. } if def.kind != IonKind::Adduct && def.smiles.contains('-'))
    {
        let ion = build_part(&words[words.len() - 1..], ctx)?;
        let mut a = build_part(&words[..words.len() - 1], ctx)?;
        a.extend(ion);
        return Ok(a);
    }
    // pyridine 1-oxide, triethylphosphane oxide
    if let Some(WordAst::Class { word: ClassWord::Oxide, mult, locants, .. }) = words.last().copied() {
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
            ctx.pending_oxides = Some((*mult, locants.clone()));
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
    if let WordAst::Class { word, mult, prefixes, .. } = last {
        let mut f = class_compound(*word, *mult, head, ctx)?;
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
            let g = build_subst(sub, ctx)?;
            let mut locs: Vec<String> = pre.locants.iter().map(|l| l.text.clone()).collect();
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
            let mut tmp = Ctx::default();
            build_subst(first, &mut tmp).is_ok_and(|f| !f.stereo.is_empty() && f.stereo.iter().all(|st| !matches!(st, StereoDescriptor::Unresolved { .. })))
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
    let mut acid_h: Vec<()> = Vec::new();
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
                let f = if let Some(locs) = el_front {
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
                for _ in 0..s.word_mult {
                    yls.push((f.clone(), s.span.clone()));
                }
            }
            WordAst::Subst(s) => {
                // `hydrogen` は空の断片で表し、陰イオンの部位を中和する (エステルの後に割り当てる)
                for _ in 0..s.acid_h {
                    acid_h.push(());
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
            WordAst::Ion { def, charge, .. } => {
                let mut t = template(def.smiles)?;
                if let Some(c) = charge {
                    t.atoms[0].charge = *c;
                    // `lead(0)` に水素を補わない
                    t.atoms[0].bare = t.atoms.len() == 1 && !smiles_has_h(def.smiles);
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
    for _ in &acid_h {
        sites_wanted.push(None);
        yls.push((Frag::default(), span_all.clone()));
    }
    // 乗法のエステル `ethane-1,2-diyl bis(4-chlorobenzoate)`, `1,4-phenylenebis(methylene) diacetate`:
    // 多価の置換基の結合点ごとに陰イオンの写しを付ける
    if yls.len() == 1 && rest.len() == 1 && acid_h.is_empty() && sites_wanted.iter().all(Option::is_none) {
        let (cnt, _) = word_count(rest[0].0);
        reduce_linked_attach(&mut yls[0].0, cnt);
        let k: u32 = yls[0].0.attach.iter().map(|x| x.1 as u32).sum();
        let mut neg: Vec<usize> = (0..rest[0].1.atoms.len()).filter(|&i| rest[0].1.atoms[i].charge < 0).collect();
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
        let counter_ion = |w: &WordAst| matches!(w, WordAst::Ion { def, .. } if matches!(def.names[0], "perchlorate" | "tetrafluoroborate" | "hexafluorophosphate" | "hexafluoroantimonate" | "tetraphenylborate"));
        let cationic = |f: &Frag| f.atoms.iter().any(|a| a.charge > 0 && !(a.elem == "N" && f.atoms.iter().filter(|b| b.charge < 0).count() >= 2));
        // `methyl 4-aminobenzoate formate`, `ethyl ...-carboxylate trifluoroacetate`: 最後の酸付加の語は対の酸
        // (置換基は隣の陰イオン = エステルの語に付く)
        let acid_addition = |w: &WordAst| match w {
            WordAst::Ion { def, .. } => matches!(def.names[0], "formate" | "acetate" | "trifluoroacetate" | "oxalate"),
            // `trifluoroacetate` (acetate の置換体)
            WordAst::Subst(s) => s.suffixes.is_empty() && matches!(&s.parent.kind, ParentKind::Acid(a, _) if matches!(a.ate, "formate" | "acetate" | "oxalate")) && s.prefixes.iter().all(|p| matches!(&p.body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "fluoro"))),
            _ => false,
        };
        let acid_tail = rest.len() >= 2 && yls.len() == 1 && rest.last().is_some_and(|(w, _)| acid_addition(w));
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
                    if acid_addition(w) {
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
        let neg: Vec<usize> = (0..target.atoms.len()).filter(|&i| target.atoms[i].charge < 0).collect();
        if neg.len() < yls.len() {
            return Err(BuildError::Semantic("not enough anionic sites for substituents".into()));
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
        for want in &sites_wanted {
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
            Some(format!("{:?}{:?}{:?}", x.parent.kind, x.parent.unsat, x.suffixes.iter().map(|s| (s.def.names, s.locants.iter().map(|l| l.text.as_str()).collect::<Vec<_>>())).collect::<Vec<_>>()))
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

/// 置換基の語 + 共有結合性の陰イオン語 (acetyl chloride, carbonyl dibromide, thionyl chloride) の断片。
/// その形でなければ None。
fn covalent_class(words: &[&WordAst], ctx: &mut Ctx) -> Option<R<Frag>> {
    let n_cov = words
        .iter()
        .rev()
        .take_while(|w| matches!(w, WordAst::Ion { def, .. } if def.kind == (IonKind::Anion { covalent: true })))
        .count();
    if n_cov == 0 || words.len() != n_cov + 1 {
        return None;
    }
    let WordAst::Subst(sub) = words[0] else {
        return None;
    };
    if !sub.is_substituent() || sub.word_mult != 1 {
        return None;
    }
    Some((|| {
        let mut f = build_subst(sub, ctx)?;
        // methylene chloride: 二価の結合点は単結合 2 つとして埋める
        let mut points: Vec<(usize, u8)> = std::mem::take(&mut f.attach)
            .into_iter()
            .flat_map(|(a, o)| std::iter::repeat_n((a, 1u8), o as usize))
            .collect();
        let mut groups: Vec<&'static str> = Vec::new();
        for w in &words[1..] {
            if let WordAst::Ion { def, mult, .. } = w {
                for _ in 0..*mult {
                    groups.push(def.smiles);
                }
            }
        }
        // `carbonyl cyanide` (= carbonyl dicyanide), `sulfonyl chloride`: 一価で定義した二価の基 + 倍数のない陰イオン語 1 つ
        let bare_divalent = sub.prefixes.is_empty()
            && matches!(&sub.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "carbonyl" | "sulfonyl" | "sulfinyl" | "thiocarbonyl" | "carbonothioyl"));
        if bare_divalent && groups.len() == 1 && n_cov == 1 && points.len() == 1 && f.free_valence_strict(points[0].0) >= 2 {
            points.push(points[0]);
        }
        // thionyl chloride: 倍数のない陰イオン語 1 つなら結合点を全部埋める
        if groups.len() == 1 && points.len() > 1 && n_cov == 1 {
            let g = groups[0];
            groups = vec![g; points.len()];
        }
        if groups.len() < points.len() {
            return Err(BuildError::Semantic("too few anion groups for substituent".into()));
        }
        for (k, g) in groups.iter().enumerate() {
            let at = points[k.min(points.len() - 1)].0;
            let mut x = template(g)?;
            x.atoms[0].charge += 1;
            x.attach = vec![(0, 1)];
            f.attach_sub(at, &x)?;
        }
        Ok(f)
    })())
}

/// 官能種類語 (ether, ketone, ...) で終わる名前。
fn class_compound(word: ClassWord, cmult: u32, head: &[&WordAst], ctx: &mut Ctx) -> R<Frag> {
    let span_all = head.first().map(|w| span_of(w).start).unwrap_or(0)..head.last().map(|w| span_of(w).end).unwrap_or(0);
    match word {
        ClassWord::Oxime | ClassWord::Hydrazone | ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone => {
            // `methyl propyl ketone phenylhydrazone`, `carbazol-2-yl methyl ketone oxime`:
            // 官能種類名のケトンの誘導体
            if let [rest @ .., WordAst::Class { word: ClassWord::Ketone, mult: km, .. }] = head {
                if !rest.is_empty() {
                    let mut f = class_compound(ClassWord::Ketone, *km, rest, ctx)?;
                    carbonyl_derivative(&mut f, word, 1)?;
                    return Ok(f);
                }
            }
            // `benzoyl chloride phenylhydrazone`, `carbonyl cyanide 4-nitrophenylhydrazone`: 酸ハロゲン化物・シアン化物の誘導体
            if let Some(r) = covalent_class(head, ctx) {
                let mut f = r?;
                carbonyl_derivative(&mut f, word, 1)?;
                return Ok(f);
            }
            let [WordAst::Subst(s)] = head else {
                return Err(BuildError::Semantic("derivative needs one parent word".into()));
            };
            // 立体 (C=N の E/Z) は誘導体にした後で割り当てる。O-/N- の接頭語も後で付ける。
            let mut plain = s.clone();
            plain.stereo.clear();
            let is_el = |l: &Locant| l.text.starts_with(|c: char| c.is_ascii_uppercase());
            let (late, early): (Vec<PrefixAst>, Vec<PrefixAst>) = plain
                .prefixes
                .drain(..)
                .partition(|p| !p.locants.is_empty() && p.locants.iter().all(is_el));
            plain.prefixes = early;
            let mut f = build_subst(&plain, ctx)?;
            // `terephthalaldehyde dioxime`: 語の倍数だけ C=O を置き換える
            let n = head_mult(word, head).unwrap_or(cmult.max(1));
            carbonyl_derivative(&mut f, word, n)?;
            for pre in &late {
                let PrefixBody::Subst(sub) = &pre.body else {
                    return Err(BuildError::Semantic("bad prefix".into()));
                };
                let g = build_subst(sub, ctx)?;
                for l in &pre.locants {
                    let a = f.find_label(&l.text).ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?;
                    f.attach_sub(a, &g)?;
                }
            }
            for st in &s.stereo {
                resolve_stereo(&mut f, st, s.stereo_qualifier, ctx);
            }
            Ok(f)
        }
        ClassWord::Anhydride => {
            // succinic anhydride, phthalic anhydride: 二塩基酸 1 つなら環状
            if let [WordAst::Subst(s)] = head {
                // `4,4'-oxydiphthalic dianhydride`, `benzene-1,2,4,5-tetracarboxylic dianhydride`: 環状の無水物を 2 つ
                if s.word_mult == 1 && cmult == 2 {
                    let mut f = build_subst(s, ctx)?;
                    for _ in 0..2 {
                        // 互いに最も近いカルボキシ基の組 (naphthalene-1,4,5,8 では 1,8 と 4,5) を閉じる
                        let cooh: Vec<(usize, usize)> = (0..f.atoms.len())
                            .filter_map(|o| {
                                let nb = f.neighbors(o);
                                let [c] = nb.as_slice() else { return None };
                                let ok = f.atoms[o].elem == "O" && f.bond_order(o, *c) == 1 && f.atoms[*c].elem == "C" && f.neighbors(*c).iter().any(|&x| f.atoms[x].elem == "O" && f.bond_order(x, *c) == 2);
                                ok.then_some((*c, o))
                            })
                            .collect();
                        let dist = |a: usize, b: usize| -> usize {
                            let mut seen = vec![usize::MAX; f.atoms.len()];
                            seen[a] = 0;
                            let mut q = std::collections::VecDeque::from([a]);
                            while let Some(x) = q.pop_front() {
                                for y in f.neighbors(x) {
                                    if seen[y] == usize::MAX {
                                        seen[y] = seen[x] + 1;
                                        q.push_back(y);
                                    }
                                }
                            }
                            seen[b]
                        };
                        let mut best: Option<(usize, usize, usize)> = None;
                        for i in 0..cooh.len() {
                            for j in i + 1..cooh.len() {
                                let d = dist(cooh[i].0, cooh[j].0);
                                if best.is_none_or(|b| d < b.0) {
                                    best = Some((d, i, j));
                                }
                            }
                        }
                        let Some((d, i, j)) = best else { return Err(BuildError::Semantic("dianhydride needs four carboxy groups".into())) };
                        if d > 4 {
                            return Err(BuildError::Semantic("carboxy groups too far for a cyclic anhydride".into()));
                        }
                        let (ca, oa) = cooh[i];
                        let (cb, ob) = cooh[j];
                        // 片方の OH を橋の O にし、もう片方を外す
                        f.add_bond(cb, oa, 1);
                        let _ = ca;
                        remove_atom(&mut f, ob);
                    }
                    ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "cyclic acid dianhydride");
                    return Ok(f);
                }
                if s.word_mult == 1 {
                    let f = build_subst(s, ctx)?;
                    if let Ok(two) = acid_to_acyl_c(f).and_then(acid_to_acyl_c) {
                        let mut o = template("O")?;
                        o.attach_sub(0, &two)?;
                        ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "cyclic acid anhydride");
                        return Ok(o);
                    }
                }
            }
            let mut acyls = Vec::new();
            for w in head {
                let WordAst::Subst(s) = w else {
                    return Err(BuildError::Semantic("anhydride of non-acid".into()));
                };
                let f = build_subst(s, ctx)?;
                acyls.push(acid_to_acyl(f)?);
            }
            if acyls.len() == 1 {
                acyls.push(acyls[0].clone());
            }
            // `acetic butanedioic propanoic dianhydride`: 二塩基酸を中央に、一塩基酸を両側に
            if acyls.len() == 3 && cmult == 2 {
                let both: Vec<Option<Frag>> = acyls.iter().map(|a| acid_to_acyl(a.clone()).ok()).collect();
                if both.iter().flatten().count() == 1 {
                    let k = both.iter().position(|b| b.is_some()).unwrap();
                    let mid = both[k].clone().unwrap();
                    let ends: Vec<Frag> = (0..3)
                        .filter(|&i| i != k)
                        .map(|i| {
                            let mut o = template("O")?;
                            o.attach_sub(0, &acyls[i])?;
                            o.attach = vec![(0, 1)];
                            Ok(o)
                        })
                        .collect::<R<_>>()?;
                    let sites = mid.attach.clone();
                    let mut f = mid;
                    f.attach.clear();
                    for (site, o) in sites.iter().zip(&ends) {
                        f.attach_sub(site.0, o)?;
                    }
                    ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "mixed acid dianhydride");
                    return Ok(f);
                }
            }
            if acyls.len() != 2 {
                return Err(BuildError::Semantic("anhydride needs one or two acids".into()));
            }
            let mut f = template("O")?;
            for a in &acyls {
                f.attach_sub(0, a)?;
            }
            ctx.feature(FeatureKind::FunctionalClass("anhydride".into()), span_all, DialectSet::ALL, "acid anhydride");
            Ok(f)
        }
        ClassWord::Hydrate if head.is_empty() => template("O"),
        ClassWord::Hydrate | ClassWord::Oxide => Err(BuildError::Unsupported(format!("{word:?}"))),
        _ => {
            let (center, need) = match word {
                ClassWord::Ether => ("O", 2),
                ClassWord::Ketone => ("C=O", 2),
                ClassWord::Alcohol => ("O", 1),
                ClassWord::Sulfide => ("S", 2),
                ClassWord::Sulfoxide => ("S=O", 2),
                ClassWord::Selenide => ("[Se]", 2),
                ClassWord::Telluride => ("[Te]", 2),
                ClassWord::Selenoxide => ("[Se]=O", 2),
                ClassWord::Selenone => ("[Se](=O)=O", 2),
                ClassWord::Peroxide => ("OO", 2),
                ClassWord::Hydroperoxide => ("OO", 1),
                ClassWord::Isocyanate => ("N=C=O", 1),
                ClassWord::Isothiocyanate => ("N=C=S", 1),
                ClassWord::Isoselenocyanate => ("N=C=[Se]", 1),
                ClassWord::Cyanate => ("OC#N", 1),
                ClassWord::Thiocyanate => ("SC#N", 1),
                ClassWord::Isocyanide => ("[N+]#[C-]", 1),
                _ => ("S(=O)=O", 2),
            };
            // `methionine sulfoxide`, `fenthion sulfone`: 化合物の語 1 つなら、その中のスルフィドの S を酸化する
            if matches!(word, ClassWord::Sulfoxide | ClassWord::Sulfone) && cmult == 1 && head.len() == 1 {
                if let WordAst::Subst(s0) = head[0] {
                    if !s0.is_substituent() && s0.word_mult == 1 {
                        let mut f = build_subst(s0, ctx)?;
                        let ss: Vec<usize> = (0..f.atoms.len())
                            .filter(|&i| {
                                let a = &f.atoms[i];
                                let nb = f.neighbors(i);
                                a.elem == "S" && a.charge == 0 && a.lambda.is_none() && nb.len() == 2 && nb.iter().all(|&x| f.atoms[x].elem == "C" && f.bond_order(i, x) == 1)
                            })
                            .collect();
                        if ss.len() != 1 {
                            return Err(BuildError::Semantic("sulfoxide of a compound needs one sulfide".into()));
                        }
                        let n_o = if word == ClassWord::Sulfoxide { 1 } else { 2 };
                        for _ in 0..n_o {
                            let o = f.add_atom(crate::build::frag::BAtom::new("O"));
                            f.add_bond(ss[0], o, 2);
                        }
                        ctx.feature(FeatureKind::FunctionalClass("sulfoxide".into()), span_all, DialectSet::of(&[Dialect::PubChem, Dialect::Cas]), "sulfoxide/sulfone of a named sulfide");
                        return Ok(f);
                    }
                }
            }
            // `leucine chloromethyl ketone`, `N-tosyl-L-alanine diazomethyl ketone`: 酸のカルボキシの
            // 炭素がケトンの炭素になる
            if word == ClassWord::Ketone && cmult == 1 && head.len() == 2 {
                if let (WordAst::Subst(s0), WordAst::Subst(s1)) = (head[0], head[1]) {
                    if matches!(s0.parent.kind, ParentKind::Acid(_, AcidForm::Acid)) && !s0.is_substituent() && s1.is_substituent() && s1.word_mult == 1 {
                        let mut f = acid_to_acyl_c(build_subst(s0, ctx)?)?;
                        let y = build_subst(s1, ctx)?;
                        if f.attach.len() == 1 {
                            let a = f.attach[0].0;
                            f.attach.clear();
                            f.attach_sub(a, &y)?;
                            ctx.feature(FeatureKind::FunctionalClass("ketone".into()), span_all, DialectSet::of(&[Dialect::PubChem]), "acid R ketone: the carboxy carbon becomes the ketone");
                            return Ok(f);
                        }
                    }
                }
            }
            // 誘導体の ether (`4-phenylphenol methyl ether`, `ethylene glycol dimethyl ether`):
            // 先頭の語が化合物なら、そのヒドロキシの H を後の置換基で置き換える
            if word == ClassWord::Ether && cmult == 1 && head.len() >= 2 {
                if let WordAst::Subst(s0) = head[0] {
                    if !s0.is_substituent() && s0.word_mult == 1 {
                        let mut f = build_subst(s0, ctx)?;
                        let mut ohs: Vec<usize> = (0..f.atoms.len())
                            .filter(|&o| {
                                let a = &f.atoms[o];
                                let nb = f.neighbors(o);
                                a.elem == "O" && a.charge == 0 && nb.len() == 1 && f.bond_order(o, nb[0]) == 1 && f.atoms[nb[0]].elem == "C"
                            })
                            .collect();
                        // 酸のヒドロキシは後
                        ohs.sort_by_key(|&o| {
                            let c = f.neighbors(o)[0];
                            f.neighbors(c).iter().any(|&x| x != o && f.atoms[x].elem == "O" && f.bond_order(c, x) == 2)
                        });
                        let mut k = 0;
                        for w in &head[1..] {
                            let WordAst::Subst(s) = w else {
                                return Err(BuildError::Semantic("class name needs substituent words".into()));
                            };
                            if !s.is_substituent() {
                                return Err(BuildError::Semantic("class name needs substituent words".into()));
                            }
                            let y = build_subst(s, ctx)?;
                            for _ in 0..s.word_mult {
                                let o = *ohs.get(k).ok_or_else(|| BuildError::Semantic("no hydroxy for ether derivative".into()))?;
                                k += 1;
                                f.attach_sub(o, &y)?;
                            }
                        }
                        ctx.feature(FeatureKind::FunctionalClass("ether".into()), span_all, DialectSet::ALL, "ether derivative of a hydroxy compound");
                        return Ok(f);
                    }
                }
            }
            // `acetonitrile sulfide`: ニトリルオキシドと同じ C#[N+]-[S-]
            if matches!(word, ClassWord::Sulfide | ClassWord::Selenide) && cmult == 1 {
                if let [WordAst::Subst(s)] = head {
                    if !s.is_substituent() && s.word_mult == 1 {
                        let mut f = build_subst(s, ctx)?;
                        let ns: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3)).collect();
                        if let [n] = ns[..] {
                            let mut x = crate::build::frag::BAtom::new(if word == ClassWord::Sulfide { "S" } else { "Se" });
                            x.charge = -1;
                            let x = f.add_atom(x);
                            f.atoms[n].charge = 1;
                            f.add_bond(n, x, 1);
                            ctx.feature(FeatureKind::FunctionalClass("nitrile sulfide".into()), span_all, DialectSet::ALL, "nitrile sulfide");
                            return Ok(f);
                        }
                    }
                }
            }
            let mut yls = Vec::new();
            for w in head {
                let WordAst::Subst(s) = w else {
                    return Err(BuildError::Semantic("class name needs substituent words".into()));
                };
                if !s.is_substituent() {
                    return Err(BuildError::Semantic("class name needs substituent words".into()));
                }
                if let Some((a, b)) = split_primed_pair(s) {
                    yls.push(build_subst(&a, ctx)?);
                    yls.push(build_subst(&b, ctx)?);
                    continue;
                }
                // `isopropylcyclohexyl ether`, `methylethyl ketone`, `phenylethyl ketone`, `chloroethylphenyl ether`
                // (OPSIN/PubChem と同じ): 1 語で、ロカントのない炭素の基 1 つ + 基なら、2 つの基
                if head.len() == 1 && need == 2 && cmult == 1 {
                    if let Some((a, b)) = split_two_groups(s) {
                        let (fa, fb) = (build_subst(&a, ctx)?, build_subst(&b, ctx)?);
                        let carbon = |f: &Frag| f.attach.len() == 1 && f.attach[0].1 == 1 && f.atoms[f.attach[0].0].elem == "C";
                        if carbon(&fa) && carbon(&fb) {
                            yls.push(fa);
                            yls.push(fb);
                            continue;
                        }
                    }
                }
                let f = build_subst(s, ctx)?;
                for _ in 0..s.word_mult {
                    yls.push(f.clone());
                }
            }
            if yls.len() == 1 && need == 2 {
                let y = &yls[0];
                let total: u8 = y.attach.iter().map(|a| a.1).sum();
                if total == 2 && y.attach.iter().all(|a| a.0 == y.attach[0].0) && cmult == 1 && head.len() == 1 {
                    // carbonyl sulfide: C(=O)=S
                    let mut y2 = y.clone();
                    y2.attach = vec![(y.attach[0].0, 2)];
                    yls = vec![y2];
                } else {
                    yls.push(yls[0].clone());
                }
            }
            let have: u8 = yls.iter().map(|y| y.attach.iter().map(|a| a.1).sum::<u8>()).sum();
            if yls.len() != need && have as usize != need {
                return Err(BuildError::Semantic("wrong number of substituents for class name".into()));
            }
            // disulfide, trisulfide: S の鎖
            let chain;
            let center = if cmult > 1 {
                let unit = match word {
                    ClassWord::Sulfide => "S",
                    ClassWord::Selenide => "[Se]",
                    ClassWord::Telluride => "[Te]",
                    _ => return Err(BuildError::Semantic("multiplied class word".into())),
                };
                chain = unit.repeat(cmult as usize);
                chain.as_str()
            } else {
                center
            };
            let mut f = template(center)?;
            match word {
                ClassWord::Sulfoxide | ClassWord::Selenoxide => f.atoms[0].lambda = Some(4),
                ClassWord::Sulfone | ClassWord::Selenone => f.atoms[0].lambda = Some(6),
                _ => {}
            }
            let last_atom = if cmult > 1 || word == ClassWord::Peroxide { f.atoms.len() - 1 } else { 0 };
            for (i, y) in yls.iter().enumerate() {
                f.attach_sub(if i == 0 { 0 } else { last_atom }, y)?;
            }
            let name = format!("{word:?}").to_lowercase();
            ctx.feature(
                FeatureKind::FunctionalClass(name),
                span_all,
                crate::dialect::sets::TRADITIONAL,
                "functional class nomenclature",
            );
            Ok(f)
        }
    }
}

/// N-オキシド・P-オキシドなど: 指定の原子 (省略時はヘテロ原子) に O を付ける。
/// oxide を断片に付ける (Kekulé 化の前)。N は N+–O−、他は =O (λ 標記があればそれに従う)。
fn add_oxides_frag(f: &mut Frag, mult: u32, locants: &[Locant]) -> R<()> {
    let mut targets: Vec<usize> = Vec::new();
    if locants.is_empty() {
        // `N-ethyl-N-methylpyridin-3-amine oxide`: 第三級アミンの N を環の N より先に (OPSIN・PubChem と同じ)
        let tertiary = |i: usize| {
            let a = &f.atoms[i];
            // (`N-hydroxy...-3-amine oxide`: OH の付いた鎖の N も。PubChem `[NH+](O)[O-]`)
            let oh = f.neighbors(i).into_iter().any(|o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 1);
            a.elem == "N" && a.charge == 0 && !a.mancude && (f.neighbors(i).len() == 3 || oh && f.neighbors(i).len() == 2) && f.bonds.iter().all(|b| (b.a != i && b.b != i) || b.order == 1)
        };
        // `pyridine-3-carbonitrile oxide`: ニトリルの N を環の N より先に (ニトリルオキシド。PubChem・OPSIN)。
        // 第三級アミンはそれより先
        let nitrile = |i: usize| f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.atoms[i].label.is_empty() && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3);
        // (`...propan-1-imine oxide` の鎖の N もニトリルより先。ニトリルが先なのは環の N に対してだけ)
        let mut order: Vec<usize> = default_order(f).into_iter().filter(|&i| tertiary(i)).collect();
        order.extend(default_order(f).into_iter().filter(|&i| !tertiary(i) && !nitrile(i) && !f.atoms[i].mancude));
        order.extend((0..f.atoms.len()).filter(|&i| nitrile(i) && !tertiary(i)));
        order.extend(default_order(f).into_iter().filter(|&i| !tertiary(i) && !nitrile(i) && f.atoms[i].mancude));
        for i in order {
            if targets.len() == mult as usize {
                break;
            }
            let a = &f.atoms[i];
            if matches!(a.elem.as_str(), "N" | "P" | "As" | "Sb" | "Bi" | "S" | "Se") && a.charge == 0 && !targets.contains(&i) {
                targets.push(i);
            }
        }
        // `benzonitrile oxide`: 番号のない N (ニトリル) も
        for i in 0..f.atoms.len() {
            if targets.len() == mult as usize {
                break;
            }
            let a = &f.atoms[i];
            if a.elem == "N" && a.charge == 0 && a.label.is_empty() && !targets.contains(&i) && f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 3) {
                targets.push(i);
            }
        }
    } else {
        for l in locants {
            let a = f.find_label(&l.text).or_else(|| {
                // N-oxide: 元素のロカントはその元素の原子。`N,N'-dioxide` の N' はプライムの付いた成分のもの
                let el = l.text.trim_end_matches('\'');
                let k = l.text.len() - el.len();
                let primes = |s: &str| s.len() - s.trim_end_matches('\'').len();
                let free = |i: usize| f.atoms[i].elem == el && f.atoms[i].charge == 0 && !targets.contains(&i);
                (0..f.atoms.len())
                    .find(|&i| free(i) && primes(&f.atoms[i].label) == k)
                    .or_else(|| (0..f.atoms.len()).find(|&i| free(i)))
                    // `thiane S,S-dioxide`: S が 1 つならスルホン
                    .or_else(|| (0..f.atoms.len()).find(|&i| f.atoms[i].elem == el && f.atoms[i].charge == 0))
            });
            targets.push(a.ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?);
        }
    }
    // `diphenylsulfane dioxide`: S が 1 つなら 2 つとも S に (スルホン)
    if locants.is_empty() && mult == 2 && targets.len() == 1 && matches!(f.atoms[targets[0]].elem.as_str(), "S" | "Se") {
        targets.push(targets[0]);
    }
    if targets.len() != mult as usize {
        return Err(BuildError::Semantic("oxide position".into()));
    }
    for a in targets {
        let mut ox = BAtom::new("O");
        // `phenazin-5-ium 5-oxide`: もう陽イオンの N は N+=O (PubChem と同じ)
        if f.atoms[a].elem == "N" && f.atoms[a].charge > 0 {
            f.atoms[a].lambda = None;
            if f.atoms[a].mancude && !f.atoms[a].sat {
                f.atoms[a].sat = true;
            }
            let o = f.add_atom(ox);
            f.add_bond(a, o, 2);
        } else if f.atoms[a].elem == "N" {
            f.atoms[a].charge += 1;
            f.atoms[a].lambda = None;
            ox.charge = -1;
            let o = f.add_atom(ox);
            f.add_bond(a, o, 1);
        } else {
            if f.free_valence(a) < 2 {
                // λ 標記のない (または足りない) S, P の oxide: 原子価を 2 上げる
                // `dimethylphosphine oxide` = Me2P(=O)H: 水素の分も残す (もとの原子価 + 2)
                let used = f.used_valence(a) + f.atoms[a].radical;
                let base = if f.atoms[a].lambda.is_none() {
                    frag::valences(&f.atoms[a].elem, f.atoms[a].charge).iter().copied().find(|&v| v >= used).unwrap_or(used)
                } else {
                    used
                };
                f.atoms[a].lambda = Some(base + 2);
            }
            let o = f.add_atom(ox);
            f.add_bond(a, o, 2);
        }
    }
    Ok(())
}

#[allow(dead_code)]
fn add_oxides(mut comp: Component, mult: u32, locants: &[Locant]) -> R<Component> {
    let mut targets: Vec<usize> = Vec::new();
    if locants.is_empty() {
        for (i, a) in comp.atoms.iter().enumerate() {
            if targets.len() == mult as usize {
                break;
            }
            if matches!(a.element.as_str(), "N" | "P" | "As" | "Sb" | "Bi" | "S" | "Se") && a.charge == 0 {
                targets.push(i);
            }
        }
    } else {
        for l in locants {
            let a = comp.atom_by_locant(&l.text).or_else(|| {
                // N-oxide: 元素のロカントはその元素の最初の原子
                let el = l.text.trim_end_matches('\'');
                comp.atoms.iter().position(|a| a.element == el && a.charge == 0)
            });
            targets.push(a.ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))?);
        }
    }
    if targets.len() != mult as usize {
        return Err(BuildError::Semantic("oxide position".into()));
    }
    for a in targets {
        let o = comp.atoms.len();
        let el = comp.atoms[a].element.clone();
        let mut ox = Atom { element: "O".into(), isotope: None, charge: 0, hydrogens: 0, radical: 0, lambda: None };
        if el == "N" {
            // N-オキシド: N+ - O-
            comp.atoms[a].charge += 1;
            ox.charge = -1;
            comp.atoms.push(ox);
            comp.bonds.push(Bond { a, b: o, order: BondOrder::Single });
        } else {
            comp.atoms.push(ox);
            comp.bonds.push(Bond { a, b: o, order: BondOrder::Double });
        }
    }
    Ok(comp)
}

fn head_mult(_word: ClassWord, _head: &[&WordAst]) -> Option<u32> {
    None
}

/// C=O を C=N-X に置き換える (oxime, hydrazone, semicarbazone)。
fn carbonyl_derivative(f: &mut Frag, word: ClassWord, n: u32) -> R<()> {
    let mut done = 0;
    for i in 0..f.atoms.len() {
        if done >= n {
            break;
        }
        if f.atoms[i].elem != "O" || f.atoms[i].charge != 0 {
            continue;
        }
        let bonds: Vec<usize> = (0..f.bonds.len()).filter(|&k| f.bonds[k].a == i || f.bonds[k].b == i).collect();
        if bonds.len() != 1 || f.bonds[bonds[0]].order != 2 {
            continue;
        }
        let b = f.bonds[bonds[0]];
        let c = if b.a == i { b.b } else { b.a };
        if f.atoms[c].elem != "C" {
            continue;
        }
        f.atoms[i].elem = "N".into();
        let tail = match word {
            ClassWord::Oxime => "O",
            ClassWord::Hydrazone => "N",
            ClassWord::Thiosemicarbazone => "NC(=S)N",
            _ => "NC(=O)N",
        };
        let g = template(tail)?;
        let off = f.absorb(&g);
        f.add_bond(i, off, 1);
        // semicarbazone: C=N1-N2H-C3(=O)-N4H2 (`4-methylsemicarbazone`)
        if done == 0 && matches!(word, ClassWord::Semicarbazone | ClassWord::Thiosemicarbazone) {
            for (k, l) in [(0usize, "2"), (1, "3"), (3, "4")] {
                f.atoms[off + k].label = l.into();
                f.atoms[off + k].scope = 0;
            }
            f.atoms[i].label = "1".into();
            f.atoms[i].scope = 0;
        }
        let lab = match word {
            ClassWord::Oxime => Some("O"),
            ClassWord::Hydrazone => Some("N"),
            _ => None,
        };
        if let Some(l) = lab {
            let l = format!("{l}{}", "'".repeat(done as usize));
            // `carbamoyl cyanide phenylhydrazone`: 誘導体の N のロカントを優先 (母体の N は外す)
            for a in f.atoms.iter_mut() {
                if a.scope == 0 && a.label == l {
                    a.label.clear();
                }
            }
            f.atoms[off].label = l;
            f.atoms[off].scope = 0;
        }
        done += 1;
    }
    if done == 0 {
        return Err(BuildError::Semantic("no carbonyl group for derivative".into()));
    }
    Ok(())
}

/// カルボン酸 (COOH) の OH を外してアシル基にする (環状の無水物用: スルホ基は使わない)。
/// 接尾語 `-aminium` の N (ロカント `N`) に空きがあれば、その原子。
fn free_aminium(f: &Frag, need: u8) -> Option<usize> {
    let a = f.find_label("N")?;
    (f.atoms[a].elem == "N" && f.atoms[a].charge == 1 && f.free_valence(a) >= need).then_some(a)
}

fn acid_to_acyl_c(f: Frag) -> R<Frag> {
    acid_to_acyl_el(f, &["C"])
}

/// カルボン酸・スルホン酸の OH を外してアシル基にする (カルボキシを先に: `2-sulfobenzoic anhydride`)。
fn acid_to_acyl(f: Frag) -> R<Frag> {
    acid_to_acyl_el(f, &["C", "S"])
}

fn acid_to_acyl_el(mut f: Frag, els: &[&str]) -> R<Frag> {
    for el in els {
        if let Some(g) = acid_to_acyl_one(&mut f, el) {
            return Ok(g);
        }
    }
    Err(BuildError::Semantic("not a carboxylic acid".into()))
}

fn acid_to_acyl_one(f: &mut Frag, el: &str) -> Option<Frag> {
    for i in 0..f.atoms.len() {
        if f.atoms[i].elem != "O" {
            continue;
        }
        let nb = f.neighbors(i);
        if nb.len() != 1 {
            continue;
        }
        let c = nb[0];
        let bi = f.bond_index(i, c).unwrap();
        if f.bonds[bi].order != 1 || f.atoms[c].elem != el {
            continue;
        }
        let has_oxo = f.neighbors(c).iter().any(|&o| {
            f.atoms[o].elem == "O" && f.bond_index(o, c).is_some_and(|k| f.bonds[k].order == 2)
        });
        if !has_oxo {
            continue;
        }
        let mut g = f.clone();
        remove_atom(&mut g, i);
        let c = if c > i { c - 1 } else { c };
        g.attach.push((c, 1));
        return Some(g);
    }
    None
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
            if !f.attach.iter().any(|x| x.0 == one) || f.atoms[one].elem != "C" {
                return None;
            }
            f.find_label(&n.to_string()).filter(|&a| f.atoms[a].elem == "C")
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
            let c = f.find_label(k)?;
            let primes = |l: &str| l.len() - l.trim_end_matches('\'').len();
            let mut ns: Vec<(usize, usize)> = f
                .neighbors(c)
                .into_iter()
                .filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].elem == "N" && f.atoms[i].label.starts_with('N') && f.atoms[i].label[1..].bytes().all(|b| b == b'\''))
                .map(|i| (primes(&f.atoms[i].label), i))
                .collect();
            ns.sort();
            ns.get(np).map(|x| x.1)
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
            if !matches!(t, "O" | "S" | "N") || f.atoms.iter().any(|a| a.elem == t && !a.label.is_empty()) {
                return None;
            }
            let mut it = (0..f.atoms.len()).filter(|&i| f.atoms[i].elem == t && f.atoms[i].charge == 0 && f.neighbors(i).len() == 1 && f.free_valence(i) >= 1);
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
        .ok_or_else(|| BuildError::Locant(format!("no position {}", l.text)))
}

/// `N2` (2 位に付いた N) を、ラベルが N, N' などの原子から探す。
fn element_locant_alias(f: &Frag, t: &str) -> Option<usize> {
    let el_len = t.find(|c: char| c.is_ascii_digit())?;
    let (el, pos) = t.split_at(el_len);
    // `N'1`: 1 位の hydrazide の N' (N の先の N)
    let primed = el.ends_with('\'');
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
        if let Some(&b) = gem.iter().find(|&&b| f.atoms[b].label == exact) {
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
        if let Some(&b) = gem2.iter().find(|&&b| f.atoms[b].label == exact) {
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
    let t = l.trim_end_matches('\'');
    t.len() >= 2 && t.ends_with(|c: char| c.is_ascii_lowercase()) && t.starts_with(|c: char| c.is_ascii_digit())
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
    fn has_locants(x: &SubstAst) -> bool {
        x.prefixes.iter().any(|p| p.locants.iter().any(|l| l.text == "1") || matches!(&p.body, PrefixBody::Subst(y) if has_locants(y)))
    }
    if has_locants(sub_ast) {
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
    (0..f.atoms.len()).find(|&a| {
        let x = &f.atoms[a];
        x.scope == 0
            && x.elem == "N"
            && x.label == "N"
            && f.free_valence_strict(a) >= 1
            // (`phenylalanine`, `tyrosine`, `tryptophan`: 環の番号が残っていて α 炭素には番号がない)
            && f.neighbors(a).iter().any(|&c| f.atoms[c].scope == 0 && (f.atoms[c].label == "2" || acid && f.atoms[c].label.is_empty() && f.atoms[c].elem == "C" && !f.atoms[c].mancude && !is_formyl_carbon(f, c)))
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

fn pick_default_excluding_impl(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    let order = default_order(f);
    let ok = |a: usize| !taken.contains(&a);
    order
        .iter()
        .copied()
        .find(|&a| ok(a) && !is_formyl_carbon(f, a) && f.free_valence_strict(a) >= need)
        // ほかの炭素がなければアルデヒドの炭素でよい (`(4-methylphenyl)formamido` は N でなく C に)
        .filter(|&a| f.atoms[a].elem == "C")
        .or_else(|| order.iter().copied().find(|&a| ok(a) && f.free_valence_strict(a) >= need))
        .or_else(|| order.iter().copied().find(|&a| ok(a) && f.free_valence(a) >= need))
}

fn n_capable(f: &Frag, need: u8) -> usize {
    default_order(f).into_iter().filter(|&a| f.free_valence_strict(a) >= need).count()
}

fn chain(n: u32) -> Frag {
    let mut f = Frag { next_scope: 1, ..Default::default() };
    for i in 0..n {
        let mut a = BAtom::new("C");
        a.label = (i + 1).to_string();
        f.add_atom(a);
        if i > 0 {
            f.add_bond(i as usize - 1, i as usize, 1);
        }
    }
    f
}

fn ring_of(n: u32) -> Frag {
    let mut f = chain(n);
    f.add_bond(n as usize - 1, 0, 1);
    f
}

/// bicyclo[a.b.c]: 1 → 主橋 a → 橋頭 a+2 → 橋 b → 1、橋 c は 1 と a+2 の間。
fn bicyclo(a: u32, b: u32, c: u32) -> Frag {
    let n = a + b + c + 2;
    let mut f = Frag { next_scope: 1, ..Default::default() };
    for i in 0..n {
        let mut at = BAtom::new("C");
        at.label = (i + 1).to_string();
        f.add_atom(at);
    }
    let idx = |l: u32| (l - 1) as usize;
    // 1 - 2 - ... - (a+1) - (a+2)
    for l in 1..=a + 1 {
        f.add_bond(idx(l), idx(l + 1), 1);
    }
    // (a+2) - (a+3) - ... - (a+b+2) - 1
    let mut prev = a + 2;
    for l in a + 3..=a + b + 2 {
        f.add_bond(idx(prev), idx(l), 1);
        prev = l;
    }
    f.add_bond(idx(prev), idx(1), 1);
    // 1 - (a+b+3) - ... - (a+b+c+2) - (a+2)
    let mut prev = 1;
    for l in a + b + 3..=n {
        f.add_bond(idx(prev), idx(l), 1);
        prev = l;
    }
    f.add_bond(idx(prev), idx(a + 2), 1);
    f
}

/// von Baeyer 多環。主環と主橋は bicyclo と同じ番号、副橋の原子はその続きの番号を、
/// 独立橋 (橋頭が主環と主橋の上) を先に、番号の大きい橋頭をもつ橋から順に (P-23.2.5.1.3)、
/// 番号の大きい橋頭に近い端から付ける。
fn polycyclo(main: [u32; 3], sec: &[[u32; 3]]) -> R<Frag> {
    let mut f = bicyclo(main[0], main[1], main[2]);
    let base = main.iter().sum::<u32>() + 2;
    let mut next = base + 1;
    let mut order: Vec<[u32; 3]> = sec.to_vec();
    order.sort_by_key(|&[_, x, y]| {
        let (lo, hi) = (x.min(y), x.max(y));
        (hi > base, std::cmp::Reverse(hi), std::cmp::Reverse(lo))
    });
    for [len, x, y] in order {
        let ax = f.find_label(&x.to_string()).ok_or_else(|| BuildError::Locant(format!("no bridgehead {x}")))?;
        let ay = f.find_label(&y.to_string()).ok_or_else(|| BuildError::Locant(format!("no bridgehead {y}")))?;
        let (lo, hi) = if x < y { (ax, ay) } else { (ay, ax) };
        let mut prev = hi;
        for _ in 0..len {
            let mut at = BAtom::new("C");
            at.label = next.to_string();
            next += 1;
            let i = f.add_atom(at);
            f.add_bond(prev, i, 1);
            prev = i;
        }
        if f.bond_index(prev, lo).is_some() {
            return Err(BuildError::Semantic("duplicate bridge".into()));
        }
        f.add_bond(prev, lo, 1);
    }
    Ok(f)
}

/// spiro[a.b]: 小さい環 1..a, スピロ原子 a+1, 大きい環 a+2..a+b+1。
fn spiro(a: u32, b: u32) -> Frag {
    let n = a + b + 1;
    let mut f = chain(n);
    // chain は 1-2-...-n。小さい環は (a+1) - 1 を閉じる。
    let idx = |l: u32| (l - 1) as usize;
    f.add_bond(idx(a + 1), idx(1), 1);
    // 大きい環: (a+1)-(a+2)-...-n-(a+1)。chain の (a+1)-(a+2) はそのまま使う
    f.add_bond(idx(n), idx(a + 1), 1);
    f
}

fn build_parent(p: &ParentAst, s: &SubstAst, ctx: &mut Ctx) -> R<Frag> {
    let mut f = match &p.kind {
        ParentKind::Chain(n) => chain(*n),
        ParentKind::Cycle(n) => ring_of(*n),
        ParentKind::Bicyclo([a, b, c]) => {
            if !(a >= b && b >= c) {
                return Err(BuildError::Semantic("bicyclo bridges must be in descending order".into()));
            }
            bicyclo(*a, *b, *c)
        }
        ParentKind::Spiro([a, b]) => spiro(*a, *b),
        ParentKind::PolySpiro { items, k } => {
            let (bonds, n) = crate::parser::lexer::polyspiro_bonds(items, *k).ok_or_else(|| BuildError::Semantic("bad polyspiro descriptor".into()))?;
            let mut f = Frag { next_scope: 1, ..Default::default() };
            for i in 0..n {
                let mut at = BAtom::new("C");
                at.label = (i + 1).to_string();
                f.add_atom(at);
            }
            for (a, b) in bonds {
                f.add_bond((a - 1) as usize, (b - 1) as usize, 1);
            }
            f
        }
        ParentKind::Assembly { comp, links, double } => {
            let c = build_subst_plain(comp, ctx)?;
            let mut f = c.clone();
            let mut map = f.merge_flat(&c, "'", None);
            for (i, (l1, l2)) in links.iter().enumerate() {
                // 3 つ目からの成分 (`1,1':4',1''-terphenyl`) は ' を 1 つずつ増やして足す
                if i > 0 {
                    let primes = "'".repeat(i + 1);
                    map = f.merge_flat(&c, &primes, None);
                    let t = l2.text.strip_suffix(primes.as_str()).filter(|t| !t.ends_with('\'')).ok_or_else(|| BuildError::Locant(format!("assembly locant {}", l2.text)))?;
                    let a = atom_at(&f, l1)?;
                    let b0 = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                    f.add_bond(a, map[b0], 1);
                    continue;
                }
                let a = atom_at(&f, l1)?;
                // `[3,3-bipyridin]`: 2 つ目のロカントの ' の書き落とし (1 組だけのとき)
                let t = match l2.text.strip_suffix('\'') {
                    Some(t) => t,
                    None if links.len() == 1 && !l2.text.contains('\'') => {
                        ctx.warnings.push(format!("assembly locant {} read as {}'", l2.text, l2.text));
                        l2.text.as_str()
                    }
                    None => return Err(BuildError::Locant(format!("assembly locant {}", l2.text))),
                };
                let b0 = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                if *double {
                    // 環の二重結合の分の H を外し、二重結合でつなぐ (mancude の環では sp2 の位置になる)
                    for x in [a, map[b0]] {
                        f.atoms[x].mancude = false;
                        f.atoms[x].sat = true;
                        f.atoms[x].hcand = false;
                    }
                    f.add_bond(a, map[b0], 2);
                } else {
                    f.add_bond(a, map[b0], 1);
                }
            }
            f
        }
        ParentKind::SpiroRings { comps, links } => {
            let mut f = build_subst_plain(&comps[0], ctx)?;
            let mut prime = String::new();
            for (k, comp) in comps[1..].iter().enumerate() {
                prime.push('\'');
                let c = build_subst_plain(comp, ctx)?;
                let (l1, l2) = &links[k];
                let a = atom_at(&f, l1)?;
                let t = l2.text.strip_suffix(prime.as_str()).ok_or_else(|| BuildError::Locant(format!("spiro locant {}", l2.text)))?;
                let b = c.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {}", l2.text)))?;
                f.atoms[a].sat = true;
                f.atoms[a].hcand = false;
                f.merge_flat(&c, &prime, Some((a, b)));
                f.atoms[a].alias = l2.text.clone();
            }
            f
        }
        ParentKind::Polycyclo { main, sec } => polycyclo(*main, sec)?,
        ParentKind::Conjunctive { ring, chain, at, mult } => build_conjunctive(s, ring, chain, at, *mult, ctx)?,
        ParentKind::Multiplied { linker, unit, count, unit_locants } => build_multiplied(linker, unit, *count, unit_locants, ctx)?,
        ParentKind::LinkerChain(parts) => build_linker_chain(parts, ctx)?,
        ParentKind::Hw { size, saturated } => {
            let mut f = ring_of(*size);
            if !saturated {
                for a in &mut f.atoms {
                    a.mancude = true;
                }
                for b in &mut f.bonds {
                    b.mancude = true;
                }
            }
            f
        }
        ParentKind::Ring(def) => {
            if !def.allow_suffix && !s.suffixes.is_empty() {
                return Err(BuildError::Semantic(format!("{} takes no suffix", def.name)));
            }
            // f 元素などは単独の元素としてだけ (`tris(methylcyclopentadienyl)gadolinium` は共有結合でなくイオン)
            // (`oxotechnetium(3+)` は電荷まで書いてあるので読む)
            // (`trichlorolanthanum` のハロゲンや `dioxouranium(2+)` の酸素は共有結合と読む)
            let halide = |p: &PrefixAst| {
                matches!(p.body, PrefixBody::Isotope(_)) || p.locants.is_empty()
                    && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.suffixes.is_empty()
                        && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "fluoro" | "chloro" | "bromo" | "iodo" | "oxo" | "oxido" | "hydroxy")))
            };
            if !s.prefixes.is_empty() && s.charge.is_none() && crate::lexicon::rings::F_BLOCK.contains(&def.name) && !s.prefixes.iter().all(halide) {
                return Err(BuildError::Semantic(format!("{} takes no substituents", def.name)));
            }
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            // `ent-pimarane` (normalize で `entpimar...`): 母体の空間配置を鏡像にする。α/β は鏡像の骨格の面で読む
            if s.parent.spelling == Some("ent") {
                for d in f.stereo.iter_mut() {
                    if let StereoDescriptor::Spatial { cw, .. } = d {
                        *cw = !*cw;
                    }
                }
            }
            if crate::lexicon::rings::BARE.contains(&def.name)
                || crate::lexicon::rings::F_BLOCK.contains(&def.name)
                || crate::lexicon::rings::LONE.contains(&def.name) {
                f.atoms[0].bare = true;
            }
            if let Some(c) = s.charge {
                f.atoms[0].charge = c;
                f.atoms[0].bare = true;
            }
            // 元素名の母体 `indium` と違って、水素化物の名前なら水素が付く
            if matches!(def.name, "indigane" | "thallane") {
                f.atoms[0].lambda = Some(3);
            }
            // phosphinic acid など: P(=O)(OH) の P は 5 価
            if (def.name.ends_with("inic acid") || def.name.ends_with("inate") || matches!(def.name, "hypophosphorous acid" | "phosphinic-amide")) && matches!(f.atoms[0].elem.as_str(), "P" | "As") {
                f.atoms[0].lambda = Some(5);
            }
            if let Some(h) = def.default_h {
                if let Some(a) = f.find_label(h) {
                    f.atoms[a].hpref = 0;
                    f.atoms[a].hcand = true;
                }
            }
            // `porphyrin` だけなら 21H,23H (完全に共役した形も Kekulé できるので、指示水素を明示的に置く)
            if matches!(def.name, "porphyrin" | "porphine") && !s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::Hydro | PrefixBody::IndicatedH)) {
                for l in ["21", "23"] {
                    if let Some(a) = f.find_label(l) {
                        f.atoms[a].sat = true;
                    }
                }
            }
            f
        }
        ParentKind::Group(def) => {
            let mut f = Frag::from_template(def.smiles, def.labels)?;
            f.attach = def.attach.to_vec();
            // thionyl (S=O, 2 結合点) などは結合点の分も含めた原子価を選ぶ
            for i in 0..f.atoms.len() {
                let used = f.used_valence(i);
                let vals = frag::valences(&f.atoms[i].elem, f.atoms[i].charge);
                if let (Some(&lo), Some(&v)) = (vals.first(), vals.iter().find(|&&v| v >= used)) {
                    if v > lo || used > lo {
                        f.atoms[i].lambda = Some(v);
                    }
                }
            }
            // `diphenylphosphinoyl` = -P(=O)Ph2: 1 価の基でも P は 5 価
            if def.names[0].starts_with("phosphino") && def.names[0] != "phosphino" {
                f.atoms[0].lambda = Some(5);
            }
            // PubChem `diethoxyphosphoryl` = -P(=O)(OEt)2: 置換基の接頭語が余った結合点を埋め、
            // 結合点は 1 つだけ残る (`phosphoryl` 単独は 3 価の連結のまま)
            let total: u8 = f.attach.iter().map(|a| a.1).sum();
            let one_atom = f.attach.iter().all(|a| a.0 == f.attach.first().map_or(0, |b| b.0) && a.1 == 1);
            let filled: u32 =
                s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::Subst(_)) && p.locants.is_empty()).map(|p| p.mult).sum();
            if total > 1 && one_atom && filled > 0 && filled < total as u32 && s.prefixes.iter().all(|p| p.locants.is_empty()) {
                f.attach.truncate(total as usize - filled as usize);
            }
            // `N-hydroxy-C-methylcarbonimidoyl`: 結合点の原子のロカント (C) に付く接頭語も結合点を埋める
            if total > 1 && one_atom {
                let at_label = f.attach.first().map(|a| f.atoms[a.0].label.clone()).unwrap_or_default();
                let on_at: u32 = s
                    .prefixes
                    .iter()
                    .filter(|p| matches!(p.body, PrefixBody::Subst(_)) && !at_label.is_empty() && !p.locants.is_empty() && p.locants.iter().all(|l| l.text == at_label))
                    .map(|p| p.mult)
                    .sum();
                if on_at > 0 && on_at < total as u32 {
                    f.attach.truncate(total as usize - on_at as usize);
                }
            }
            f
        }
        ParentKind::Acid(def, form) => {
            if !s.suffixes.is_empty() {
                return Err(BuildError::Semantic("acid name takes no suffix".into()));
            }
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            // アミノ酸のアミド `N-phenylalaninamide`: N はアミドの N、α のアミノ基は N2
            if matches!(form, AcidForm::Amide | AcidForm::Hydrazide) {
                if let Some(i) = f.find_label("N") {
                    // β-アラニンのアミドの 3 位のアミノ基は N3
                    let host = f.neighbors(i).into_iter().map(|b| f.atoms[b].label.clone()).find(|l| l.parse::<u32>().is_ok());
                    f.atoms[i].label = format!("N{}", host.unwrap_or_else(|| "2".into()));
                }
            }
            let mut n_amide = 0;
            for &c in def.acid_atoms {
                let groups: &[(&str, u8)] = match form {
                    AcidForm::Acid => &[("O", 2), ("O", 1)],
                    AcidForm::Anion => &[("O", 2), ("[O-]", 1)],
                    AcidForm::Acyl => &[("O", 2)],
                    AcidForm::Amide => &[("O", 2), ("N", 1)],
                    AcidForm::Nitrile => &[("N", 3)],
                    AcidForm::Aldehyde => &[("O", 2)],
                    AcidForm::Hydrazide => &[("O", 2), ("N", 1)],
                };
                let mut last = 0;
                for (smi, ord) in groups {
                    let g = template(smi)?;
                    let off = f.absorb(&g);
                    f.add_bond(c, off, *ord);
                    last = off;
                }
                if *form == AcidForm::Amide {
                    f.atoms[last].label = format!("N{}", "'".repeat(n_amide));
                    f.atoms[last].scope = 0;
                    n_amide += 1;
                }
                if *form == AcidForm::Hydrazide {
                    f.atoms[last].label = "N".into();
                    f.atoms[last].scope = 0;
                    let mut n2 = BAtom::new("N");
                    n2.label = "N'".into();
                    let i2 = f.add_atom(n2);
                    f.add_bond(last, i2, 1);
                }
                if *form == AcidForm::Acyl {
                    f.attach.push((c, 1));
                }
            }
            f
        }
        ParentKind::Fused { prefixes, base } => {
            let mut f = build_fused(prefixes, base)?;
            steroid_numbering(&mut f, prefixes, base);
            f
        }
        ParentKind::BenzoHw { size } => benzo_hw(*size, &p.replacements)?,
        ParentKind::Amine => {
            let mut f = Frag::atom("N");
            f.atoms[0].label = "N".into();
            ctx.feature(FeatureKind::AmineParent, p.span.clone(), crate::dialect::sets::TRADITIONAL, "amine as parent hydride");
            f
        }
    };
    // 骨格原子の置き換え
    let mut replaced = false;
    let reps: &[Replacement] = if matches!(p.kind, ParentKind::BenzoHw { .. }) { &[] } else { &p.replacements };
    // ロカントを省いた HW 名 (PubChem/CAS の題名 `dithiane`, `thiazolidine`): 5 員環の
    // oxa/thia + aza は 1,3 (oxazole の慣例)、ほかは書かれた順に最小のロカント
    let mut implied: Vec<Vec<String>> = Vec::new();
    if let ParentKind::Hw { size, .. } = p.kind {
        if !reps.is_empty() && reps.iter().all(|r| r.locants.is_empty()) && (reps.len() > 1 || reps[0].mult > 1) {
            let azole = size == 5 && reps.len() == 2 && reps.iter().all(|r| r.mult == 1) && reps[1].element == "N" && reps[0].element != "N";
            // `dioxolane`, `oxathiolane` = 1,3、`dioxane`, `dithiane` = 1,4 (カルコゲン 2 つを隣り合わせない)
            let chalc = |e: &str| matches!(e, "O" | "S" | "Se");
            let n_het: u32 = reps.iter().map(|r| r.mult).sum();
            // 置換基や接尾語のロカントがその位置に来るなら (`dithiolan-3-yl`, `dithiane-4,5-diol`) 1,2
            let second = if size == 5 { "3" } else { "4" };
            let used = s.prefixes.iter().flat_map(|p| p.locants.iter()).chain(s.suffixes.iter().flat_map(|x| x.locants.iter())).chain(s.parent.unsat.iter().flat_map(|u| u.locants.iter()));
            let hit = used.map(|l| l.text.split('(').next().unwrap_or("").to_string()).any(|t| t == second);
            // S を含むもの (`dithiolane`, `oxathiane`, `dithiine`) は OPSIN も PubChem も 1,2 と読む
            let pair = n_het == 2 && reps.iter().all(|r| chalc(r.element)) && (size == 5 || size == 6) && !hit && reps.iter().all(|r| r.element == "O");
            let mut next = 1u32;
            for r in reps {
                let mut v = Vec::new();
                for _ in 0..r.mult {
                    if azole && next == 2 {
                        next = 3;
                    }
                    if pair && next == 2 {
                        next = if size == 5 { 3 } else { 4 };
                    }
                    v.push(next.to_string());
                    next += 1;
                }
                implied.push(v);
            }
            ctx.feature(FeatureKind::LocantOmitted("heteroatom".into()), p.span.clone(), DialectSet::of(&[Dialect::PubChem, Dialect::Cas]), "heteroatom locants omitted");
        }
    }
    for (ri, r) in reps.iter().enumerate() {
        let locs: Vec<(String, Option<u8>)> = if r.locants.is_empty() {
            if let Some(v) = implied.get(ri) {
                v.iter().map(|l| (l.clone(), None)).collect()
            } else if r.mult == 1 && p.replacements.len() == 1 && p.replacements[0].locants.is_empty() {
                vec![("1".into(), None)]
            } else {
                return Err(BuildError::Locant("skeletal replacement needs locants".into()));
            }
        } else {
            r.locants.iter().map(|l| (l.text.clone(), l.lambda)).collect()
        };
        if locs.len() != r.mult as usize {
            return Err(BuildError::Locant("replacement locant count".into()));
        }
        for (l, lam) in locs {
            let a = f.find_label(&l).ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
            if f.atoms[a].elem != "C" {
                return Err(BuildError::Locant(format!("position {l} replaced twice")));
            }
            set_elem(&mut f.atoms[a], r.element);
            f.atoms[a].lambda = lam;
            replaced = true;
        }
    }
    if replaced || matches!(p.kind, ParentKind::Hw { .. }) {
        f.mark_hcands();
        // `2-azafluorene` = 2-aza-9H-fluorene: 保持名の指示水素の既定は置き換えの後も
        if let ParentKind::Ring(def) = &p.kind {
            if let Some(a) = def.default_h.and_then(|h| f.find_label(h)).filter(|&a| f.atoms[a].elem == "C") {
                f.atoms[a].hpref = 0;
                f.atoms[a].hcand = true;
            }
        }
    }
    if let ParentKind::Hw { .. } = p.kind {
        if p.replacements.is_empty() {
            return Err(BuildError::Semantic("HW name without heteroatom".into()));
        }
    }
    Ok(f)
}

fn mancude_all(f: &mut Frag) {
    for a in &mut f.atoms {
        a.mancude = true;
    }
    for b in &mut f.bonds {
        b.mancude = true;
    }
}

/// 骨格原子を置き換える (`azonia` は "N+" で陽イオン)。
fn set_elem(a: &mut BAtom, el: &str) {
    if let Some(e) = el.strip_suffix('+') {
        a.elem = e.to_string();
        a.charge = 1;
    } else if let Some(e) = el.strip_suffix('-') {
        a.elem = e.to_string();
        a.charge = -1;
    } else {
        a.elem = el.to_string();
    }
}

fn apply_reps(f: &mut Frag, reps: &[Replacement]) -> R<()> {
    let mut next_default = 1u32;
    for r in reps {
        let locs: Vec<(String, Option<u8>)> = if r.locants.is_empty() {
            (0..r.mult)
                .map(|_| {
                    let l = next_default.to_string();
                    next_default += 1;
                    (l, None)
                })
                .collect()
        } else {
            r.locants.iter().map(|l| (l.text.clone(), l.lambda)).collect()
        };
        for (l, lam) in locs {
            let a = f.find_label(&l).ok_or_else(|| BuildError::Locant(format!("no position {l}")))?;
            set_elem(&mut f.atoms[a], r.element);
            f.atoms[a].lambda = lam;
        }
    }
    Ok(())
}

/// 縮合成分の断片 (成分自身のロカント付き)。
fn comp_frag(c: &FusionComp) -> R<Frag> {
    let mut f = match c {
        FusionComp::Ring(def, reps) => {
            let mut f = Frag::from_template(def.smiles, Some(def.labels))?;
            apply_reps(&mut f, reps)?;
            f
        }
        FusionComp::Hw { size, reps } => {
            let mut f = ring_of(*size);
            mancude_all(&mut f);
            apply_reps(&mut f, reps)?;
            f
        }
        FusionComp::Carbo(n) => {
            let mut f = ring_of(*n);
            mancude_all(&mut f);
            f
        }
        FusionComp::BenzoHw { size, reps } => benzo_hw(*size, reps)?,
    };
    f.mark_hcands();
    Ok(f)
}

/// 部分水素化した縮合環の 8 員環以上の部分に、隣り合う不飽和の炭素の組がただ 1 つ残っているとき、その片方。
fn lone_macro_ene(f: &Frag) -> Option<usize> {
    let free = |i: usize| {
        let a = &f.atoms[i];
        a.mancude && !a.sat && a.elem == "C" && f.neighbors(i).iter().all(|&n| bond_ring_size(f, i, n).is_none_or(|k| k >= 8))
    };
    let left: Vec<usize> = (0..f.atoms.len()).filter(|&i| free(i)).collect();
    let [a, b] = left[..] else { return None };
    f.neighbors(a).contains(&b).then_some(a)
}

fn relabel_fused(f: &mut Frag) -> R<()> {
    let labels = fusion::number_fused(f)?;
    for (i, l) in labels.into_iter().enumerate() {
        f.atoms[i].label = l;
        f.atoms[i].scope = 0;
        f.atoms[i].hpref = 9;
    }
    f.mark_hcands();
    Ok(())
}

/// benzo + 単環ヘテロ環: ヘテロ原子を置いた後の番号付けで、名前のロカントに
/// ヘテロ原子が来るような番号付けを選ぶ。
fn benzo_hw(size: u32, reps: &[Replacement]) -> R<Frag> {
    let mut f = ring_of(size);
    mancude_all(&mut f);
    let mut benz = ring_of(6);
    mancude_all(&mut benz);
    let a1 = f.find_label("1").unwrap();
    let a2 = f.find_label("2").unwrap();
    fusion::fuse_into(&mut f, &benz, &[a1, a2], &[0, 1])?;
    let want: Vec<(String, &str)> = reps
        .iter()
        .flat_map(|r| r.locants.iter().map(move |l| (l.text.clone(), r.element)))
        .collect();
    let lambdas: Vec<(String, u8)> =
        reps.iter().flat_map(|r| r.locants.iter().filter_map(|l| Some((l.text.clone(), l.lambda?)))).collect();
    for cand in fusion::numberings(&f, true)? {
        let mut g = f.clone();
        for (i, l) in cand.iter().enumerate() {
            g.atoms[i].label = l.clone();
        }
        let mut ok = true;
        for (l, el) in &want {
            // ヘテロ原子は benzo 側でなく単環ヘテロ環側 (原子 0..size) に来る
            match g.find_label(l) {
                Some(a) if g.atoms[a].elem == "C" && a < size as usize => set_elem(&mut g.atoms[a], el),
                _ => ok = false,
            }
        }
        if !ok {
            continue;
        }
        // (別の番号付けを試すのは外側の縮合系だけ。benzo 複素環の番号は規則どおり)
        let alt = fusion::ALT_NUMBERING.with(|c| c.replace(0));
        let fin = fusion::number_fused(&g);
        fusion::ALT_NUMBERING.with(|c| c.set(alt));
        let fin = fin?;
        let consistent = want.iter().all(|(l, el)| {
            (0..g.atoms.len()).any(|i| fin[i] == *l && g.atoms[i].elem == *el)
        });
        if consistent {
            for (i, l) in fin.into_iter().enumerate() {
                g.atoms[i].label = l;
                g.atoms[i].scope = 0;
            }
            for (l, n) in &lambdas {
                if let Some(a) = g.find_label(l) {
                    g.atoms[a].lambda = Some(*n);
                }
            }
            g.mark_hcands();
            return Ok(g);
        }
    }
    Err(BuildError::Locant("heteroatom locants inconsistent with fusion numbering".into()))
}

/// 縮合命名の母体を組み立て、縮合系の番号を付け直す。
/// `cyclopenta[a]phenanthrene` は縮合命名の規則でなく、ステロイドの番号 (1-17) を使う
/// (FR-5.8 の例外, P-25.3.3)。縮合の番号 (3a, 11a, ...) から付け替える。
fn steroid_numbering(f: &mut Frag, prefixes: &[FusionPrefix], base: &FusionComp) {
    let is = prefixes.len() == 1
        && prefixes[0].mult == 1
        && matches!(prefixes[0].comp, FusionComp::Carbo(5))
        && prefixes[0].links.iter().all(|l| l.letters == ['a'])
        && matches!(base, FusionComp::Ring(def, reps) if def.name == "phenanthrene" && reps.is_empty());
    if !is || f.atoms.len() != 17 {
        return;
    }
    const MAP: [(&str, &str); 17] = [
        ("3a", "14"), ("11a", "13"), ("11", "12"), ("10", "11"), ("9b", "9"), ("9a", "10"), ("9", "1"), ("8", "2"), ("7", "3"),
        ("6", "4"), ("5a", "5"), ("5", "6"), ("4", "7"), ("3b", "8"), ("1", "17"), ("2", "16"), ("3", "15"),
    ];
    let idx: Option<Vec<usize>> = MAP.iter().map(|(from, _)| f.find_label(from)).collect();
    if let Some(idx) = idx {
        for (i, (_, to)) in idx.into_iter().zip(MAP) {
            f.atoms[i].label = to.to_string();
        }
    }
}

/// 縮合位置として書かれたロカントの間で省かれた縮合炭素を補う (P-25.3.8.4: `naphtho[1,8-bc]furan` の 8a)。
/// `lettered` は文字付きのロカントをもつ炭素か。補えないところは元のまま返す。
fn fill_fusion_carbons(f: &Frag, path: Vec<usize>, lettered: &dyn Fn(usize) -> bool) -> Vec<usize> {
    let mut out: Vec<usize> = Vec::new();
    for &t in &path {
        if let Some(&s) = out.last() {
            if f.bond_index(s, t).is_none() {
                let mut ways = vec![vec![s]];
                let mut found = None;
                while found.is_none() && !ways.is_empty() && ways[0].len() < 6 {
                    let mut next = Vec::new();
                    for w in ways {
                        let l = *w.last().unwrap();
                        if w.len() > 1 && f.bond_index(l, t).is_some() {
                            found = Some(w);
                            break;
                        }
                        for y in f.neighbors(l) {
                            if lettered(y) && !w.contains(&y) && !path.contains(&y) && !out.contains(&y) {
                                let mut w2 = w.clone();
                                w2.push(y);
                                next.push(w2);
                            }
                        }
                    }
                    ways = next;
                }
                if let Some(w) = found {
                    out.extend(&w[1..]);
                }
            }
        }
        out.push(t);
    }
    out
}

fn build_fused(prefixes: &[FusionPrefix], base: &FusionComp) -> R<Frag> {
    // PubChem の `benzo[b][1,4]benzodiazepine` (6-7-6) は FR-5 と違う番号付け (5,6 が 2 原子の橋、11 が 1 原子の橋)
    let pubchem_676 = matches!(base, FusionComp::BenzoHw { .. })
        && prefixes.iter().any(|p| matches!(&p.comp, FusionComp::Ring(d, _) if d.name == "benzene"));
    let mut f = comp_frag(base)?;
    let pb = fusion::peripheral_bonds(&f);
    // 多重母体の 2 つ目からの基本成分の周囲の結合
    let mut more_pb: Vec<Vec<(usize, usize)>> = Vec::new();
    // 名前で後ろの成分から (基本成分に近い順に) つなぐ。高次の成分は、すぐ後ろの成分の
    // ロカント (その成分自身の番号) に付く
    // 後ろから順に (次数, ロカント→原子)。同じ成分に高次の成分が 2 つ付くとき (`furo[..]benzo[..]oxepino[..]`) は
    // プライムの数で相手を選ぶ
    let mut done: Vec<(usize, std::collections::HashMap<String, usize>)> = Vec::new();
    for pre in prefixes.iter().rev() {
        let mut my_labels: std::collections::HashMap<String, usize> = Default::default();
        let my_level = pre.links.iter().filter(|l| !l.parent_locants.is_empty()).map(|l| l.parent_level + 1).max().unwrap_or(0);
        for link in &pre.links {
            let att = comp_frag(&pre.comp)?;
            // 基本成分の側: 文字の並びの結合をつないだ原子列 (高次なら次の成分のロカント)
            let mut base_atoms: Vec<usize> = Vec::new();
            if !link.parent_locants.is_empty() {
                let labels = done
                    .iter()
                    .rev()
                    .find(|d| d.0 == link.parent_level)
                    .or(done.last())
                    .map(|d| &d.1)
                    .ok_or_else(|| BuildError::Locant("higher-order fusion without a parent component".into()))?;
                for l in &link.parent_locants {
                    base_atoms.push(*labels.get(l).ok_or_else(|| BuildError::Locant(format!("no fusion position {l}")))?);
                }
                let fc: std::collections::HashSet<usize> =
                    labels.iter().filter(|(l, _)| l.ends_with(|c: char| c.is_ascii_lowercase())).map(|(_, &a)| a).collect();
                base_atoms = fill_fusion_carbons(&f, base_atoms, &|a| fc.contains(&a) && f.atoms[a].elem == "C");
                for w in base_atoms.windows(2) {
                    if f.bond_index(w[0], w[1]).is_none() {
                        return Err(BuildError::Locant("fusion locants not bonded".into()));
                    }
                }
            }
            let pb = if link.parent_level > 0 { more_pb.get(link.parent_level - 1).unwrap_or(&pb) } else { &pb };
            for &l in &link.letters {
                let k = if l == '*' {
                    pb.iter().position(|&(x, y)| f.atoms[x].elem == "C" && f.atoms[y].elem == "C").unwrap_or(0)
                } else {
                    (l as u8 - b'a') as usize
                };
                let &(x, y) = pb.get(k).ok_or_else(|| BuildError::Locant(format!("no peripheral bond {l}")))?;
                if base_atoms.is_empty() {
                    base_atoms.push(x);
                } else if *base_atoms.last().unwrap() != x {
                    return Err(BuildError::Locant("fusion letters not contiguous".into()));
                }
                base_atoms.push(y);
            }
            // `benzo[4,5]`: 付加成分の側は 1,2,...
            let att_atoms: Vec<usize> = if link.locants.is_empty() {
                (1..=base_atoms.len())
                    .map(|i| att.find_label(&i.to_string()))
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| BuildError::Locant("fusion prefix locants".into()))?
            } else {
                link.locants
                    .iter()
                    .map(|l| att.find_label(l))
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(|| BuildError::Locant("fusion prefix locants".into()))?
            };
            let att_atoms = fill_fusion_carbons(&att, att_atoms, &|a| {
                att.atoms[a].elem == "C" && att.atoms[a].label.ends_with(|c: char| c.is_ascii_lowercase())
            });
            if att_atoms.len() != base_atoms.len() {
                return Err(BuildError::Locant("fusion locant count".into()));
            }
            // 付加成分のロカントは隣り合っていなければならない
            for w in att_atoms.windows(2) {
                if att.bond_index(w[0], w[1]).is_none() {
                    return Err(BuildError::Locant("fusion locants not bonded".into()));
                }
            }
            // `imidazo[1,2-f][1,2,4]triazine`: 向きが逆に書かれていて元素が合わないときは逆向きに (OPSIN と同じ寛容さ)
            let same_el = |aa: &[usize]| base_atoms.iter().zip(aa).all(|(&b, &a)| f.atoms[b].elem == att.atoms[a].elem);
            let att_atoms = if !same_el(&att_atoms) && same_el(&att_atoms.iter().rev().copied().collect::<Vec<_>>()) {
                att_atoms.into_iter().rev().collect()
            } else {
                att_atoms
            };
            let map = fusion::fuse_into(&mut f, &att, &base_atoms, &att_atoms)?;
            if my_labels.is_empty() {
                for (i, a) in att.atoms.iter().enumerate() {
                    if !a.label.is_empty() {
                        my_labels.insert(a.label.clone(), map[i]);
                    }
                }
            }
        }
        // 多重母体: 2 つ目からの基本成分を、この成分の側に付ける
        for link in &pre.parents {
            let more = comp_frag(base)?;
            let mut theirs: Vec<usize> = Vec::new();
            for &l in &link.letters {
                let &(x, y) = pb.get((l as u8 - b'a') as usize).ok_or_else(|| BuildError::Locant(format!("no peripheral bond {l}")))?;
                if theirs.is_empty() {
                    theirs.push(x);
                } else if theirs.last() != Some(&x) {
                    return Err(BuildError::Locant("fusion letters not contiguous".into()));
                }
                theirs.push(y);
            }
            let mine = link
                .locants
                .iter()
                .map(|l| my_labels.get(l).copied())
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| BuildError::Locant("fusion prefix locants".into()))?;
            let fc: std::collections::HashSet<usize> = my_labels.iter().filter(|(l, _)| l.ends_with(|c: char| c.is_ascii_lowercase())).map(|(_, &a)| a).collect();
            let mine = fill_fusion_carbons(&f, mine, &|a| fc.contains(&a) && f.atoms[a].elem == "C");
            if mine.len() != theirs.len() || mine.windows(2).any(|w| f.bond_index(w[0], w[1]).is_none()) {
                return Err(BuildError::Locant("fusion locants not bonded".into()));
            }
            let map = fusion::fuse_into(&mut f, &more, &mine, &theirs)?;
            more_pb.push(pb.iter().map(|&(x, y)| (map[x], map[y])).collect());
        }
        done.push((my_level, my_labels));
    }
    fusion::ANY_ROW.with(|c| c.set(matches!(base, FusionComp::BenzoHw { size, .. } if *size >= 8)));
    let r = relabel_fused(&mut f);
    fusion::ANY_ROW.with(|c| c.set(false));
    r?;
    if pubchem_676 {
        pubchem_676_numbering(&mut f);
    }
    Ok(f)
}

/// 6-7-6 の三環 (dibenzo[b,e]/[b,f] の 7 員環) を PubChem の番号に付け替える: 周囲を
/// 1-4, 4a, 5, 6, 6a, 7-10, 10a, 11, 11a とし、11 を 1 原子の橋に置く。向きはヘテロ原子の
/// ロカントが低い方 (同じなら O > S > N の順位)。
fn pubchem_676_numbering(f: &mut Frag) {
    const Y: [&str; 15] = ["1", "2", "3", "4", "4a", "5", "6", "6a", "7", "8", "9", "10", "10a", "11", "11a"];
    let mut cyc: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && !f.atoms[i].label.is_empty()).collect();
    if cyc.len() != 15 {
        return;
    }
    cyc.sort_by_key(|&i| label_key(&f.atoms[i].label));
    let fusion = |i: usize| f.atoms[i].label.ends_with(|c: char| c.is_ascii_lowercase());
    if cyc.iter().filter(|&&i| fusion(i)).count() != 4 {
        return;
    }
    // 周囲の並びが閉じた輪であること
    for k in 0..15 {
        if f.bond_index(cyc[k], cyc[(k + 1) % 15]).is_none() {
            return;
        }
    }
    // 1 原子の橋: 両隣が縮合原子の非縮合原子
    let singles: Vec<usize> = (0..15).filter(|&k| !fusion(cyc[k]) && fusion(cyc[(k + 14) % 15]) && fusion(cyc[(k + 1) % 15])).collect();
    if singles.len() != 1 {
        return;
    }
    let kr = singles[0] as i32;
    type Key = (Vec<(u32, String)>, Vec<(u8, (u32, String))>);
    let mut best: Option<(Key, Vec<String>)> = None;
    for d in [1i32, -1] {
        let labels: Vec<String> = (0..15i32).map(|k| Y[((13 + d * (k - kr)).rem_euclid(15)) as usize].to_string()).collect();
        // 縮合原子が文字付きの位置に来ること
        if (0..15).any(|k| fusion(cyc[k]) != labels[k].ends_with('a')) {
            continue;
        }
        let mut het: Vec<(u32, String)> = (0..15).filter(|&k| f.atoms[cyc[k]].elem != "C").map(|k| label_key(&labels[k])).collect();
        het.sort();
        let mut by_el: Vec<(u8, (u32, String))> =
            (0..15).filter(|&k| f.atoms[cyc[k]].elem != "C").map(|k| (fusion::hetero_rank(&f.atoms[cyc[k]].elem), label_key(&labels[k]))).collect();
        by_el.sort();
        let key = (het, by_el);
        if best.as_ref().is_none_or(|b| key < b.0) {
            best = Some((key, labels));
        }
    }
    if let Some((_, labels)) = best {
        for (k, l) in labels.into_iter().enumerate() {
            f.atoms[cyc[k]].label = l;
        }
    }
}

/// `1-benzyl-1H-indol-5-ylmethanol`: 鎖などの母体の前の指示水素 `1H-` は、すぐ後の環の基のもの。
/// その基の中に移す (そうすると前の `1-benzyl` を入れ子にできる)。
fn indicated_h_to_ring_prefix(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Chain(_) | ParentKind::Group(_) | ParentKind::Amine) {
        return None;
    }
    let ps = &s.prefixes;
    let i = (0..ps.len().saturating_sub(1)).find(|&i| {
        matches!(ps[i].body, PrefixBody::IndicatedH)
            && ps[i].span.end + 1 >= ps[i + 1].span.start
            && ps[i + 1].locants.is_empty()
            && ps[i + 1].mult == 1
            && matches!(&ps[i + 1].body, PrefixBody::Subst(x) if x.span == ps[i + 1].span && matches!(x.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. }))
    })?;
    let mut m = s.clone();
    let h = m.prefixes.remove(i);
    let start = h.span.start;
    let next = &mut m.prefixes[i];
    next.span.start = start;
    if let PrefixBody::Subst(x) = &mut next.body {
        x.span.start = start;
        x.prefixes.insert(0, h);
    }
    Some(m)
}

/// `(1-phenylmethyl-1H-imidazol-4-ylmethyl)`: 1 炭素の基 (methyl) の母体には 1 のロカントは要らない。
/// 1 の付いた接頭語はハイフンで続く環の基のもの (1-(phenylmethyl)-1H-imidazol-4-yl)
fn methyl_one_into_ring(s: &SubstAst) -> Option<SubstAst> {
    if !matches!(s.parent.kind, ParentKind::Chain(1)) || !s.is_substituent() || s.prefixes.len() < 2 {
        return None;
    }
    let (last, run) = s.prefixes.split_last()?;
    let PrefixBody::Subst(r) = &last.body else { return None };
    let ring = matches!(r.parent.kind, ParentKind::Ring(_) | ParentKind::Hw { .. } | ParentKind::Fused { .. } | ParentKind::BenzoHw { .. });
    // (`1-chlorocyclopropyl-(1,2,4-triazol-1-yl)-methyl` の括弧の環は別の基)
    if !ring || !last.locants.is_empty() || last.mult != 1 || r.span.start != last.span.start {
        return None;
    }
    // 1 の付いた接頭語から始まり、ハイフンなしで続く連なり (`1-phenyl` + `methyl`) の後にハイフンと環
    let p0 = &run[0];
    if p0.locants.len() != 1 || p0.locants[0].text != "1" || p0.mult != 1 {
        return None;
    }
    if !run.windows(2).all(|w| w[0].span.end == w[1].span.start && w[1].locants.is_empty()) || !run.iter().all(|p| matches!(p.body, PrefixBody::Subst(_))) {
        return None;
    }
    let end = run.last()?.span.end;
    if last.span.start != end + 1 {
        return None;
    }
    let mut r2 = (**r).clone();
    for (k, p) in run.iter().enumerate() {
        r2.prefixes.insert(k, p.clone());
    }
    let mut q = last.clone();
    q.span = p0.span.start..last.span.end;
    q.body = PrefixBody::Subst(Box::new(r2));
    let mut out = s.clone();
    out.prefixes = vec![q];
    Some(out)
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
    if let Some(m) = indicated_h_to_ring_prefix(s) {
        return build_subst(&m, ctx);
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
    let plain_first = matches!(s.parent.kind, ParentKind::Amine)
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
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut ends: Option<(usize, usize)> = None;
    for part in parts {
        let mut lk = build_subst(part, ctx)?;
        let mut pts: Vec<usize> = lk.attach.iter().flat_map(|&(a, o)| std::iter::repeat_n(a, o as usize)).collect();
        // oxy, thio: 1 価の単原子の基は空いた原子価も端にする
        if pts.len() == 1 {
            let a = pts[0];
            if lk.free_valence(a) >= 1 {
                pts.push(a);
            }
        }
        if pts.len() != 2 {
            return Err(BuildError::Semantic(format!("linker chain piece has {} ends", pts.len())));
        }
        lk.attach.clear();
        let m = f.merge_flat(&lk, "", None);
        let (a, b) = (m[pts[0]], m[pts[1]]);
        ends = Some(match ends {
            None => (a, b),
            Some((first, prev)) => {
                if f.free_valence(a) < 1 || f.free_valence(prev) < 1 {
                    return Err(BuildError::Valence("no free valence in linker chain".into()));
                }
                f.add_bond(prev, a, 1);
                (first, b)
            }
        });
    }
    let (first, last) = ends.ok_or_else(|| BuildError::Semantic("empty linker chain".into()))?;
    f.attach = vec![(first, 1), (last, 1)];
    Ok(f)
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
        && linker.suffixes.iter().any(|x| x.def.names.iter().any(|n| n.ends_with("ylidene")));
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
        let extra = lk.free_valence(a) as usize;
        pts.extend(std::iter::repeat_n(a, extra.min(count as usize - pts.len())));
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
    if unit_locants.is_empty() && !unit.prefixes.is_empty() && matches!(u.attach.as_slice(), [(_, 2)]) && matches!(&unit.parent.kind, ParentKind::Group(g) if g.names[0] == "imino") {
        let a = u.attach[0].0;
        u.attach = vec![(a, 1), (a, 1)];
    }
    // 二価の単位 `oxybis(4,1-phenylene)`: 中心には最初の結合点 (4) で付き、残りが外への結合点
    let first_attach = (unit_locants.is_empty() && u.attach.len() >= 2 && u.attach.iter().all(|x| x.1 == 1)).then(|| u.attach.remove(0).0);
    let mut f = Frag { next_scope: 1, ..Default::default() };
    let mut maps = Vec::new();
    // 単位のロカントにプライムがあれば (urea の N と N')、写しは N'' と N''' と続ける
    // (元素のロカント N, N' だけ。環集合の 1' などは数えない)
    let primes = u.atoms.iter().filter(|a| a.scope == 0 && a.label.starts_with(|c: char| c.is_ascii_uppercase())).map(|a| a.label.chars().rev().take_while(|&c| c == '\'').count()).max().unwrap_or(0) + 1;
    // (環の数字のロカントは 4, 4' のまま)
    for i in 0..count as usize {
        let m = f.merge_flat(&u, &"'".repeat(i), None);
        for &a in &m {
            if f.atoms[a].scope == 0 && f.atoms[a].label.starts_with(|c: char| c.is_ascii_uppercase()) {
                f.atoms[a].label.push_str(&"'".repeat(i * (primes - 1)));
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
    for (k, (&at, &la)) in pos.iter().zip(&pts).enumerate() {
        let o = orders.get(k).copied().unwrap_or(1);
        if f.free_valence(at) < o {
            return Err(BuildError::Valence(format!("no free valence on {} for linker", f.atoms[at].label)));
        }
        f.add_bond(at, la + off, o);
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

fn regroup_variants(s: &SubstAst) -> Vec<(SubstAst, bool)> {
    let ps = &s.prefixes;
    let joined = |i: usize| ps[i].span.end == ps[i + 1].span.start;
    let linked = |i: usize| joined(i) || (ps[i].span.end + 1 == ps[i + 1].span.start && !ps[i + 1].locants.is_empty());
    let is_sub = |i: usize| matches!(ps[i].body, PrefixBody::Subst(_));
    // (carrier, 最大の連なりの長さ)
    let mut sites = Vec::new();
    for c in 1..ps.len() {
        // `4-bromo-phenylmethyl` (PubChem): ハイフンで区切ってもロカントがあれば入れ子にできる
        let hy = ps[c - 1].span.end + 1 == ps[c].span.start && !ps[c - 1].locants.is_empty();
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
        // `formylhydroxyamino` は formyl(hydroxy)amino (OPSIN と同じ): hydroxy には入れ子にしない
        if matches!(&ps[c].body, PrefixBody::Subst(x) if matches!(&x.parent.kind, ParentKind::Group(g) if g.names[0] == "hydroxy") && x.prefixes.is_empty()) {
            continue;
        }
        // `trimethylpropoxysilane` は兄弟の並び: 括弧もロカントもない倍数付きの前の接頭語は
        // 入れ子にしない (`cyclopropylmethylamino` は入れ子)
        let bracketed = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.span.end < ps[c - 1].span.end);
        // `tert-butyldimethylsilyloxy`, `triethylsilyloxy`: silyl の基の前の倍数付きアルキルは silyl のもの
        let silyl_carrier = is_silyl_carrier(&ps[c]);
        // (`trideuterio(13C)methylamino`: 重水素は続く基のもの)
        let deut = matches!(&ps[c - 1].body, PrefixBody::Subst(x) if x.prefixes.is_empty() && matches!(&x.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "deuterio" | "tritio")));
        if ps[c - 1].locants.is_empty() && !bracketed && ps[c - 1].mult > 1 && !silyl_carrier && !deut {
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
        let n_carrier = matches!(&s.parent.kind, ParentKind::Group(g) if matches!(g.names[0], "amino" | "carbamoyl" | "phosphinoyl" | "phosphino"))
            || matches!(&s.parent.kind, ParentKind::Acid(d, _) if d.ic == "carbamic")
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.name.ends_with("carbamate"));
        // `(2-chloroethyl)ethylamino`, `(2-hydroxyethyl)methylamino` も N に両方 (OPSIN と同じ。
        // `(4-chlorophenyl)methylamino` は入れ子)
        let chain_based = |p: &PrefixAst| matches!(&p.body, PrefixBody::Subst(x) if matches!(x.parent.kind, ParentKind::Chain(_)));
        if n_carrier && c == ps.len() - 1 && ps[c - 1].mult == 1 && ps[c - 1].locants.is_empty() && ps[c].locants.is_empty() && chain_based(&ps[c - 1]) && plain_chain(&ps[c]) {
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
            if lacks && !(numbered && ps[c - 1].mult == 1 && ps[c].locants.is_empty() && joined(c - 1)) {
                continue;
            }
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
        while k < c && is_sub(c - 1 - k) && linked(c - 1 - k) {
            k += 1;
        }
        sites.push((c, k, joined(c - 1)));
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
        let ks: Vec<usize> = if silyl_all || tight && no_digit_parent && c == ps.len() - 1 && (c - kmax..c).all(|i| digit_locs(&ps[i])) {
            (1..=kmax).rev().collect()
        } else {
            ((if tight { 1 } else { kmax })..=kmax).collect()
        };
        for k in ks {
            if silyl_out && k == kmax {
                v.push((k, 1));
            }
            v.push((k, 0));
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
            if k > 0 && mode == 0 && one_c && ps[c].locants.is_empty() && !ps[c - k].locants.is_empty() && ps[c - k].locants.iter().all(|l| l.text == "1") {
                ok = false;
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
            let moved = (0..sites.len()).any(|w| choices[w][idx[w]].0 != 0 && choices[w][idx[w]].1 != 0 && !ps[sites[w].0 - choices[w][idx[w]].0].locants.is_empty());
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
        if !(numeric(&ps[i - 1]) && elem(&ps[i]) && acyl_carrier(&ps[i + 1]) && ps[i].span.end == ps[i + 1].span.start) {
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
        let (q, c) = (ps[i].clone(), ps[i + 1].span.start);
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
        build_parent(&s.parent, s, ctx)?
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
    // di の基 (phenyl) の 1 つ目 (プライムなし) と 2 つ目 (プライム) のもの
    let s_dup;
    let s = {
        let num = |t: &str| {
            let b = t.trim_end_matches('\'');
            t.len() - b.len() <= 1 && !b.is_empty() && b.chars().all(|c| c.is_ascii_digit())
        };
        let dup = s.prefixes.iter().position(|p| {
            p.mult == 2 && p.locants.is_empty() && matches!(&p.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && x.is_substituent() && !matches!(x.parent.kind, ParentKind::Chain(_)) && !matches!(&x.parent.kind, ParentKind::Group(g) if g.labels.is_none()))
        });
        let others: Vec<usize> = (0..s.prefixes.len()).filter(|&i| Some(i) != dup).collect();
        let ok = dup.is_some()
            && !others.is_empty()
            && others.iter().all(|&i| {
                let p = &s.prefixes[i];
                matches!(p.body, PrefixBody::Subst(_)) && !p.locants.is_empty() && p.locants.len() == p.mult as usize && p.locants.iter().all(|l| num(&l.text))
            })
            && others.iter().flat_map(|&i| s.prefixes[i].locants.iter()).all(|l| atom_at(&f, l).is_err());
        if let (true, Some(d)) = (ok, dup) {
            let mut c = s.clone();
            let PrefixBody::Subst(x) = &s.prefixes[d].body else { unreachable!() };
            let (mut xa, mut xb) = (x.clone(), x.clone());
            for &i in &others {
                let p = &s.prefixes[i];
                let (pr, un): (Vec<Locant>, Vec<Locant>) = p.locants.iter().cloned().partition(|l| l.text.ends_with('\''));
                for (dst, mut ls) in [(&mut xa, un), (&mut xb, pr)] {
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
            let mut pb = pa.clone();
            pa.body = PrefixBody::Subst(xa);
            pb.body = PrefixBody::Subst(xb);
            c.prefixes = vec![pa, pb];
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
            let (mut moved, mut rest): (Vec<PrefixAst>, Vec<PrefixAst>) = c.prefixes.drain(..).partition(|p| el_loc(p));
            rest.append(&mut moved);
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
                        for x in h.split(',') {
                            if let Some(x) = x.strip_suffix('H') {
                                sx.added_h.push(Locant { text: x.to_string(), span: l.span.clone(), lambda: None });
                            }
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

    // 指示水素・hydro (Kekulé 化の前提なので先に)。指示水素を先に置いてから hydro の位置を選ぶ
    for pre in s.prefixes.iter().filter(|p| matches!(p.body, PrefixBody::IndicatedH)) {
        for l in &pre.locants {
            let a = atom_at(&f, l)?;
            f.atoms[a].sat = true;
        }
    }
    for pre in &s.prefixes {
        match pre.body {
            PrefixBody::IndicatedH => {}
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
                    let rest = cands.len() as i64 - pre.mult as i64 - keto.len() as i64;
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
                    let subst_n = prefer.clone();
                    prefer.retain(|a| cands.contains(a) && !reserved.contains(a) && !keto_nbr.contains(a));
                    // (置換された N で =O の隣のものは最後に回す)
                    for &a in &keto_nbr {
                        if subst_n.contains(&a) && !reserved.contains(&a) {
                            reserved.push(a);
                        }
                    }
                    let free: Vec<usize> = cands.iter().copied().filter(|a| !reserved.contains(a) && !prefer.contains(a)).collect();
                    // 足りなければ予約した原子も使う (`tetrahydro-1,3(2H)-pyridinedicarboxamide` は全飽和)
                    let mut pick: Vec<usize> = Vec::new();
                    for a in cands.iter().copied().filter(|a| prefer.contains(a)).chain(free.iter().copied()).chain(cands.iter().copied().filter(|a| reserved.contains(a))) {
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
                    for a in pick {
                        if chosen == pre.mult {
                            break;
                        }
                        f.atoms[a].sat = true;
                        chosen += 1;
                    }
                    // PubChem `1,3,3-trioxooctahydro-1H-3λ6-pyrrolo[2,1-d][1,2,5]thiadiazepine`: 指示水素が
                    // 余分で 1 つ足りないだけで全部飽和するなら、そのまま全飽和にする
                    let has_ih = s.prefixes.iter().any(|p| matches!(p.body, PrefixBody::IndicatedH) && !p.locants.is_empty());
                    if chosen + 1 == pre.mult && has_ih && !(0..f.atoms.len()).any(|a| f.wants_double(a)) {
                        ctx.warnings.push("indicated hydrogen plus hydro prefixes overcount; fully saturated".into());
                        continue;
                    }
                    if chosen != pre.mult {
                        return Err(BuildError::Semantic("cannot place hydro prefixes".into()));
                    }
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
                            continue;
                        }
                    }
                    // 橋の原子 (`1,2,4,7,7a,13-hexahydro-4,12-methano...` の 13): 橋はあとで飽和の原子として付ける
                    let max_label = f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0);
                    let has_bridge = s.prefixes.iter().any(|p| matches!(&p.body, PrefixBody::Bridge(a) if !a.starts_with('*')));
                    for l in &pre.locants {
                        if has_bridge && atom_at(&f, l).is_err() && l.text.parse::<u32>().is_ok_and(|k| k > max_label) {
                            continue;
                        }
                        let a = atom_at(&f, l)?;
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
                    }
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
                } else {
                    for l in &pre.locants {
                        let a = atom_at(&f, l)?;
                        f.atoms[a].lambda = l.lambda;
                    }
                }
            }
            PrefixBody::Dehydro => {
                // 組ごとに結合を 1 次増やす。mancude の環で残った二重結合なら三重結合 (`4,5-didehydro...thiepine`)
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
                }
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
            || matches!(&s.parent.kind, ParentKind::Ring(d) if d.unsat_stem.is_some() || d.name == "morphinan")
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
    let mut bridges: Vec<(usize, usize, &str)> = Vec::new();
    for pre in &s.prefixes {
        let PrefixBody::Bridge(atoms) = &pre.body else { continue };
        let subst_bridge = atoms.starts_with('*');
        for pair in pre.locants.chunks(2) {
            let [la, lb] = pair else { return Err(BuildError::Locant("bridge needs locant pairs".into())) };
            let a = atom_at(&f, la)?;
            let b = atom_at(&f, lb)?;
            // CAS `4,4-ethylenedioxy` (ケタールのスピロ環): 同じ原子の 2 つの結合で閉じる
            if a == b && !(subst_bridge && f.free_valence(a) >= 2) {
                return Err(BuildError::Locant("bridge between the same atom".into()));
            }
            bridges.push((a, b, atoms));
        }
    }
    // 番号は、高いロカントの橋頭に付く橋から、その橋頭の側の原子から付ける (P-25.4.4, P-25.4.5.2)
    bridges.sort_by_cached_key(|&(a, b, _)| {
        let mut k = [label_key(&f.atoms[a].label), label_key(&f.atoms[b].label)];
        k.sort();
        k.reverse();
        std::cmp::Reverse(k)
    });
    for (a, b, atoms) in bridges {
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
        let next = f.atoms.iter().filter(|x| x.scope == 0).filter_map(|x| x.label.parse::<u32>().ok()).max().unwrap_or(0) + 1;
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
                        if atom_at(&f, l).is_ok_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude) && !locs.iter().any(|x| x.text == l.text) {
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
            && (pre_labels.is_empty() || pre_labels.contains(&"2") && pre_labels.contains(&"5"));
        if hetero == 1 && !mono_pyrrole && s.front_locants.is_none() && s.parent.replacements.iter().all(|r| r.locants.is_empty()) {
            for sx in suffixes.iter_mut() {
                if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() {
                    continue;
                }
                let first = pick_yl_lowest(&f, 1, &[]);
                if first.is_some_and(|a| f.atoms[a].elem == "N" && f.atoms[a].mancude) {
                    let c = default_order(&f).into_iter().find(|&a| !pre_atoms.contains(&a) && f.atoms[a].scope == 0 && f.atoms[a].elem == "C" && f.atoms[a].mancude && f.free_valence_strict(a) >= 1);
                    if let Some(a) = c {
                        sx.locants = vec![Locant { text: f.atoms[a].label.clone(), span: sx.span.clone(), lambda: None }];
                    }
                }
            }
        }
        if !pre_atoms.is_empty() {
            for sx in suffixes.iter_mut() {
                if !sx.locants.is_empty() || sx.mult != 1 || sx.def.attach_order != Some(1) || !sx.def.groups.is_empty() {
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
    let mut parent_iso: Vec<crate::ast::IsotopeSpec> = Vec::new();
    for sx in &suffixes {
        let before = f.atoms.len();
        apply_suffix(&mut f, sx, &mut n_label, ctx)?;
        // `propan(18O)amide`: 接尾語で加えた原子の同位体
        for (mass, el, count, locs) in &sx.isotope {
            if !locs.is_empty() || el == "H" {
                parent_iso.push((*mass, el.clone(), *count, locs.clone()));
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
            }
        }
    }

    // 同位体 (`(18F)fluoro`, `(13C)methanol`, `(2H3)methyl`): 母体と接尾語の原子に付ける
    // PubChem `4-iodo-N,N-dimethyl(125I)aniline`: 母体に元素がなければ置換基を付けた後で付ける
    let mut deferred_isotopes: Vec<&[crate::ast::IsotopeSpec]> = Vec::new();
    if !parent_iso.is_empty() {
        deferred_isotopes.push(&parent_iso);
    }
    for pre in &s.prefixes {
        if let PrefixBody::Isotope(specs) = &pre.body {
            // `1-methyl-1H-pyrrole-d4`: 位置のない重水素は置換基を付けた後 (置換基の位置に付けない)
            let missing = specs.iter().any(|(_, el, count, locs)| locs.is_empty() && (el == "H" || f.atoms.iter().filter(|a| a.elem == *el && a.isotope.is_none()).count() < *count as usize));
            if missing {
                deferred_isotopes.push(specs);
                continue;
            }
            apply_isotopes(&mut f, specs)?;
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
        if subs.len() == 1 && subs[0].mult == 1 && subs[0].locants.len() == 1 && subs[0].locants[0].text != "1" && unsat_chain(subs[0]) {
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
        ctx.no_omega = outer_omega || maybe_inner;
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
                let centre = matches!(&s.parent.kind, ParentKind::Ring(d) if d.labels == "-" && matches!(f.atoms[0].elem.as_str(), "Si" | "Ge" | "Sn" | "P" | "As" | "B")) && f.free_valence_strict(0) >= need && !taken.contains(&0);
                let a = benzyl_alpha
                    .or_else(|| alpha_amino_n(&f, &sub, s))
                    .or_else(|| centre.then_some(0))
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
            if sub.atoms.len() == 1 && sub.atoms[0].elem == "S" && sub.atoms[0].charge == 0 && pre.locants.len() == pre.mult as usize {
                let ring_o: Option<Vec<usize>> = pre
                    .locants
                    .iter()
                    .map(|l| f.find_label(&format!("O{}", l.text)).filter(|&o| f.atoms[o].elem == "O" && f.neighbors(o).len() == 2))
                    .collect();
                if let Some(os) = ring_o {
                    for o in os {
                        f.atoms[o].elem = "S".into();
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
                    } else {
                        // `2-oxido-2-oxo-1,3,2lambda5-dioxaphosphinane`: 同じ位置に =O (=S) があれば −O−
                        let paired = s.prefixes.iter().any(|p2| {
                            matches!(&p2.body, PrefixBody::Subst(x) if x.prefixes.is_empty() && (matches!(&x.parent.kind, ParentKind::Group(g)
                                if matches!(g.names[0], "oxo" | "sulfanylidene" | "thioxo" | "selanylidene" | "selenoxo"))
                                || x.suffixes.len() == 1 && x.suffixes[0].def.names[0] == "ylidene" && matches!(&x.parent.kind, ParentKind::Ring(d) if d.smiles.len() <= 4)))
                                && p2.locants.iter().any(|l2| l2.text == l.text)
                        });
                        if paired && f.atoms[a].lambda.is_some() {
                            ox.charge = -1;
                            let o = f.add_atom(ox);
                            f.add_bond(a, o, 1);
                            continue;
                        }
                        if f.free_valence(a) < 2 {
                            f.atoms[a].lambda = Some(f.used_valence(a) + f.atoms[a].radical + 2);
                        }
                        let o = f.add_atom(ox);
                        f.add_bond(a, o, 2);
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
            for a in 0..f.atoms.len() {
                if f.atoms[a].elem != "C" || before.iter().any(|r| r.contains(&a)) {
                    continue;
                }
                for _ in 0..f.free_valence_strict(a) {
                    let h = f.add_atom(BAtom::new(x));
                    f.add_bond(a, h, 1);
                }
            }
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

    for specs in deferred_isotopes {
        apply_isotopes(&mut f, specs)?;
    }

    // 立体
    for st in &s.stereo {
        resolve_stereo(&mut f, st, s.stereo_qualifier, ctx);
    }
    Ok(f)
}

fn apply_isotopes(f: &mut Frag, specs: &[crate::ast::IsotopeSpec]) -> R<()> {
    for (mass, el, count, locs) in specs {
        if !locs.is_empty() {
            // `(2,3,4,5,6-2H5)phenyl`, `(1,1-2H2)`: ロカントごとに 1 つ
            if locs.len() != *count as usize {
                return Err(BuildError::Locant("isotope locant count".into()));
            }
            for l in locs {
                let at = atom_at(f, &Locant { text: l.clone(), span: 0..0, lambda: None })?;
                if el == "H" {
                    if f.free_valence(at) < 1 {
                        return Err(BuildError::Valence(format!("no hydrogen at {l} for isotope")));
                    }
                    let mut h = BAtom::new("H");
                    h.isotope = Some(*mass);
                    let i = f.add_atom(h);
                    f.add_bond(at, i, 1);
                } else {
                    if f.atoms[at].elem != *el {
                        return Err(BuildError::Semantic(format!("isotope {mass}{el} at {l} is not {el}")));
                    }
                    f.atoms[at].isotope = Some(*mass);
                }
            }
            continue;
        }
        if el == "H" {
            // 水素の同位体: 水素を持てる原子に明示の原子として付ける (重原子を先に、番号順)
            // mancude 環の原子は二重結合の分を引いた数だけ (`1H-imidazol-1-yl-d3` の C2 は 1 つ)。
            // 足りなければ指示水素の候補 (`imidazole-d4` の NH) にも
            let open = |f: &Frag, a: usize, strict: bool| if strict { f.free_valence_strict(a) } else { f.free_valence(a) };
            for _ in 0..*count {
                // 炭素の水素が先 (`piperidine-d10` の NH は残す)
                // (母体の原子が置換基の原子より先: `Silanetriol-d3, phenyl-` は OD)
                let parent = default_order(f);
                let mut order: Vec<usize> = parent.iter().copied().chain(0..f.atoms.len()).collect();
                order.sort_by_key(|&a| (!parent.contains(&a), f.atoms[a].elem != "C"));
                let at = order
                    .iter()
                    .copied()
                    .find(|&a| f.atoms[a].elem != "H" && open(f, a, true) >= 1)
                    .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "H" && f.atoms[a].elem != "C" && open(f, a, false) >= 1))
                    .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "H" && open(f, a, false) >= 1))
                    .ok_or_else(|| BuildError::Valence("no hydrogen for isotope".into()))?;
                let mut h = BAtom::new("H");
                h.isotope = Some(*mass);
                let i = f.add_atom(h);
                f.add_bond(at, i, 1);
            }
            continue;
        }
        let mut cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
        // `ethyl N-methyl(18O)carbamate`: 二重結合の酸素が先 (単結合のほうは `18O-ethyl` と書く)
        if el == "O" {
            cands.sort_by_key(|&a| !f.neighbors(a).into_iter().any(|b| f.bond_order(a, b) == 2));
        }
        // `3-iodo(13C)benzonitrile`, `(14C)benzaldehyde`, `(14C)benzamide`: 1 つだけの炭素の同位体は
        // 芳香環に付いた特性基の炭素 (C#N, C=O)
        if el == "C" && *count == 1 {
            let characteristic = |a: usize| {
                !f.atoms[a].mancude
                    && f.neighbors(a).into_iter().any(|b| f.atoms[b].mancude)
                    && f.neighbors(a).into_iter().any(|b| matches!(f.atoms[b].elem.as_str(), "O" | "N") && f.bond_order(a, b) >= 2)
            };
            if let Some(&a) = cands.iter().find(|&&a| characteristic(a)) {
                cands = vec![a];
            }
        }
        if cands.is_empty() {
            cands = (0..f.atoms.len()).filter(|&a| f.atoms[a].elem == *el && f.atoms[a].isotope.is_none()).collect();
        }
        if cands.len() < *count as usize {
            return Err(BuildError::Semantic(format!("no {el} atom for isotope {mass}")));
        }
        for &a in cands.iter().take(*count as usize) {
            f.atoms[a].isotope = Some(*mass);
        }
    }
    Ok(())
}

fn pre_text(pre: &PrefixAst) -> String {
    match &pre.body {
        PrefixBody::Subst(s) => format!("{:?}", s.parent.kind).chars().take(40).collect(),
        PrefixBody::Hydro => "hydro".into(),
        PrefixBody::Dehydro => "dehydro".into(),
        PrefixBody::Deoxy => "deoxy".into(),
        PrefixBody::IndicatedH => "H".into(),
        PrefixBody::Lambda(_) => "lambda".into(),
        PrefixBody::Bridge(b) => format!("bridge {b}"),
        PrefixBody::Isotope(_) => "isotope".into(),
        PrefixBody::Perhalo(x) => format!("per{x}"),
    }
}

/// ロカント L の次の原子 (L+1、環なら 1 に戻る)。
fn next_atom(f: &Frag, a: usize) -> Option<usize> {
    let l = &f.atoms[a].label;
    let (n, rest) = label_key(l);
    if !rest.is_empty() || n >= 10_000 {
        // 4a などは番号の次の原子を数字の大小で探す
        let nb = f.neighbors(a);
        return nb.into_iter().filter(|&b| f.atoms[b].scope == 0).min_by_key(|&b| label_key(&f.atoms[b].label));
    }
    let want = (n + 1).to_string();
    let nb = f.neighbors(a);
    nb.iter()
        .copied()
        .find(|&b| f.atoms[b].scope == 0 && f.atoms[b].label == want)
        .or_else(|| nb.iter().copied().find(|&b| f.atoms[b].scope == 0 && f.atoms[b].label == "1"))
}

/// ロカントのない不飽和の始点 (既定位置の順、`reserved` の原子は使わない)。
fn unsat_starts(f: &Frag, u: &UnsatAst, reserved: &[usize]) -> Vec<usize> {
    unsat_starts_in(f, u, reserved, false)
}

/// `cumulated`: 隣り合う不飽和が原子を共有してよい (`propadiene`, `butatriene`)。
fn unsat_starts_in(f: &Frag, u: &UnsatAst, reserved: &[usize], cumulated: bool) -> Vec<usize> {
    let mut starts: Vec<usize> = Vec::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut used: Vec<usize> = reserved.to_vec();
    for a in default_order(f) {
        if starts.len() == u.mult as usize {
            break;
        }
        let Some(b) = next_atom(f, a) else { continue };
        if cumulated {
            if reserved.contains(&a) || reserved.contains(&b) {
                continue;
            }
        } else if used.contains(&a) || used.contains(&b) {
            continue;
        }
        let Some(bi) = f.bond_index(a, b) else { continue };
        if f.bonds[bi].order != 1 || f.bonds[bi].mancude {
            continue;
        }
        // 共有する原子は既に使った分だけ原子価が減る
        let taken = |x: usize| pairs.iter().filter(|&&(p, q)| p == x || q == x).count() as u8 * (u.order - 1);
        if f.free_valence(a) + 1 < u.order + taken(a) || f.free_valence(b) + 1 < u.order + taken(b) {
            continue;
        }
        starts.push(a);
        pairs.push((a, b));
        used.push(a);
        used.push(b);
    }
    starts
}

fn apply_unsat(f: &mut Frag, u: &UnsatAst, reserved: &[usize], ctx: &mut Ctx) -> R<()> {
    let mut starts: Vec<usize> = Vec::new();
    let mut partners: Vec<(usize, usize)> = Vec::new();
    if u.locants.is_empty() {
        starts = unsat_starts(f, u, reserved);
        if starts.len() != u.mult as usize && !reserved.is_empty() {
            starts = unsat_starts(f, u, &[]);
        }
        if starts.len() != u.mult as usize && u.mult > 1 {
            starts = unsat_starts_in(f, u, reserved, true);
        }
        if starts.len() != u.mult as usize {
            return Err(BuildError::Semantic("cannot place unsaturation".into()));
        }
        if f.atoms.iter().filter(|a| a.scope == 0).count() > 3 {
            ctx.feature(FeatureKind::LocantOmitted("ene/yne".into()), u.span.clone(), DialectSet::ALL, "unsaturation locant omitted");
        }
    } else {
        if u.locants.len() != u.mult as usize {
            return Err(BuildError::Locant("unsaturation locant count".into()));
        }
        for l in &u.locants {
            let a = atom_at(f, l)?;
            if let Some((_, rest)) = l.text.split_once('(') {
                let t = rest.trim_end_matches(')');
                let b = f.find_label(t).ok_or_else(|| BuildError::Locant(format!("no position {t}")))?;
                partners.push((a, b));
            } else {
                starts.push(a);
            }
        }
    }
    let mut pairs = partners;
    for a in starts {
        let b = next_atom(f, a).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        pairs.push((a, b));
    }
    for (a, b) in pairs {
        let bi = f.bond_index(a, b).ok_or_else(|| BuildError::Locant("no bond for unsaturation".into()))?;
        if f.bonds[bi].order != 1 || f.bonds[bi].mancude {
            return Err(BuildError::Semantic("multiple bond placed twice".into()));
        }
        if f.free_valence(a) + 1 < u.order || f.free_valence(b) + 1 < u.order {
            return Err(BuildError::Valence("no valence for multiple bond".into()));
        }
        f.bonds[bi].order = u.order;
    }
    Ok(())
}

fn apply_suffix(
    f: &mut Frag,
    sx: &SuffixAst,
    n_label: &mut std::collections::HashMap<&'static str, usize>,
    ctx: &mut Ctx,
) -> R<()> {
    let def = sx.def;
    let need: u8 = match def.mode {
        SufMode::AddGroup => 1,
        _ => def.groups.iter().map(|g| g.1).sum::<u8>() + def.attach_order.unwrap_or(0),
    };
    let mut atoms = Vec::new();
    if sx.locants.is_empty() {
        if def.mode == SufMode::Terminal {
            // 鎖の末端 (1 と最大番号)
            let mut ends: Vec<usize> = default_order(f)
                .into_iter()
                .filter(|&a| f.atoms[a].elem == "C" && !f.atoms[a].label.is_empty() && f.neighbors(a).iter().filter(|&&b| f.atoms[b].scope == 0).count() <= 1)
                .collect();
            if ends.len() > 1 {
                let last = *ends.last().unwrap();
                ends = vec![ends[0], last];
            }
            for &a in ends.iter().take(sx.mult as usize) {
                atoms.push(a);
            }
        } else {
            if def.charge == 0 && n_capable(f, need) > 1 && def.attach_order.is_none() {
                ctx.feature(FeatureKind::LocantOmitted("suffix".into()), sx.span.clone(), DialectSet::ALL, "suffix locant omitted");
            }
            for _ in 0..sx.mult {
                let a = if def.charge > 0 && def.names[0] == "ylium" {
                    // `methylium`: 位置を省くのは 1 原子しかないときだけ
                    let cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].scope == 0 && f.free_valence(a) >= 1).collect();
                    // `butylium` (P-73.2.2.1.1): 飽和の鎖の端
                    let alkyl = f.atoms.iter().all(|a| a.elem == "C" && !a.mancude) && f.bonds.iter().all(|b| b.order == 1) && f.bonds.len() + 1 == f.atoms.len() && (0..f.atoms.len()).all(|a| f.neighbors(a).len() < 3);
                    let end = f.find_label("1").filter(|a| alkyl && sx.mult == 1 && cands.contains(a));
                    if cands.len() == 1 || all_same(f, &cands) { Some(cands[0]) } else { end }
                } else if def.charge > 0 {
                    // `benzothiazolium` (CAS, 位置なし) は N の陽イオン
                    let order = default_order(f);
                    let free = |a: usize| !atoms.contains(&a) && f.atoms[a].charge == 0;
                    // `1-ethyl-3-methyl-1H-imidazolium`, `1-methylimidazolium`: 指示水素や置換基の付いた N ではなく、
                    // 二重結合を待つ (ピリジン型の) N を先に
                    order
                        .iter()
                        .copied()
                        .find(|&a| matches!(f.atoms[a].elem.as_str(), "N" | "P" | "As") && free(a) && f.wants_double(a))
                        .or_else(|| order.iter().copied().find(|&a| matches!(f.atoms[a].elem.as_str(), "N" | "P" | "As") && free(a)))
                        .or_else(|| order.iter().copied().find(|&a| f.atoms[a].elem != "C" && free(a)))
                } else if def.charge < 0 {
                    // `methanide`: 位置を省くのは 1 原子しかないときだけ
                    let cands: Vec<usize> = default_order(f).into_iter().filter(|&a| f.atoms[a].scope == 0 && f.free_valence(a) >= 1).collect();
                    // `benzenide` はどの位置でも同じ
                    let benzene = cands.len() == 6 && f.atoms.len() == 6 && f.atoms.iter().all(|a| a.elem == "C" && a.mancude && a.charge == 0);
                    if cands.len() == 1 || benzene || all_same(f, &cands) { Some(cands[0]) } else { None }
                } else if let Some(n) = free_aminium(f, need).filter(|_| def.names[0] == "yl" && sx.mult == 1) {
                    // `(N,N-dimethylmethanaminiumyl)acetate`: 遊離原子価は陽イオンの N にある (P-73.6)
                    Some(n)
                } else if def.attach_order.is_some() && def.groups.is_empty() {
                    // 位置なしの `pyrazolyl`: 指示水素を持てる原子なら最小のロカント (pyrazol-1-yl)
                    pick_yl_lowest(f, need, &atoms).or_else(|| pick_default_excluding(f, need, &atoms))
                } else {
                    pick_default_excluding(f, need, &atoms)
                };
                atoms.push(a.ok_or_else(|| BuildError::Valence("no position for suffix".into()))?);
            }
        }
        if atoms.len() != sx.mult as usize {
            return Err(BuildError::Semantic("cannot place suffix".into()));
        }
    } else {
        if sx.locants.len() != sx.mult as usize {
            return Err(BuildError::Locant("suffix locant count".into()));
        }
        for l in &sx.locants {
            atoms.push(atom_at(f, l)?);
        }
    }
    let mut h_atoms: Vec<usize> = Vec::new();
    for l in &sx.added_h {
        let a = atom_at(f, l)?;
        f.atoms[a].sat = true;
        h_atoms.push(a);
    }
    // `-4a(2H)-ol`: 付加水素の相手は接尾語の原子 (そこも sp3 になる)。付加水素が接尾語より少ない
    // `5,6-dihydropyridine-1,3(2H)-dicarboxylate` では相手はその数だけ: 環のヘテロ原子、付加水素の隣の順
    if !sx.added_h.is_empty() {
        let mut partners: Vec<usize> = atoms.iter().copied().filter(|&a| f.atoms[a].mancude).collect();
        partners.dedup();
        if sx.added_h.len() < partners.len() {
            // 2 つ付く原子 (`-5,7,7(1H)-tricarbonitrile` の 7) は必ず sp3
            let gem = |a: usize| atoms.iter().filter(|&&x| x == a).count() >= 2;
            partners.sort_by_key(|&a| (!gem(a), f.atoms[a].elem == "C", !f.neighbors(a).iter().any(|x| h_atoms.contains(x))));
            partners.truncate(sx.added_h.len());
        }
        for a in partners {
            f.atoms[a].sat = true;
        }
    }
    // `pyrrolo[1,2-a]quinoline-3,3-dicarbonitrile`, `naphthyridine-5,5-diol` (PubChem): 同じ位置に 2 つの接尾語
    let gem_at: Vec<usize> = atoms.iter().copied().filter(|&a| atoms.iter().filter(|&&x| x == a).count() >= 2).collect();
    for a in atoms {
        if def.charge != 0 {
            f.atoms[a].charge += def.charge;
            // λ は電荷を付ける前の母体の結合数: -ide は H+ を、-ylium は H- を除き、-ium は H+ を、-uide は H- を加える
            // (`dimethyl-lambda3-iodanide` = C[I-]C, `hexafluoro-lambda5-phosphanuide` = PF6-)
            let uide = def.names[0] == "uide";
            if uide && matches!(f.atoms[a].elem.as_str(), "C" | "N" | "O") {
                return Err(BuildError::Semantic("-uide needs an atom that can take a hydride".into()));
            }
            if uide && f.atoms[a].lambda.is_none() {
                f.atoms[a].lambda = frag::valences(&f.atoms[a].elem, 0).first().copied();
            }
            // `phenylsulfanylium` = PhS+, `2-benzoylhydrazin-1-ylium` = HN(+)-: H- を除いた原子の結合は 1 つ減る
            // (二重結合を待つ環の原子は `pyridin-1-ylium` = pyridinium のまま)
            if def.names[0] == "ylium" && f.atoms[a].lambda.is_none() && f.atoms[a].elem != "C" && !f.wants_double(a) && f.free_valence(a) >= 1 {
                f.atoms[a].lambda = frag::valences(&f.atoms[a].elem, 0).first().copied();
            }
            if let Some(l) = f.atoms[a].lambda {
                f.atoms[a].lambda = Some(if uide || def.names[0] == "ium" { l + 1 } else { l.saturating_sub(1) });
            }
        }
        // PubChem の `2H-dibenzofuran-2-ide` はアリール陰イオン: 指示水素で飽和にした原子を
        // mancude に戻し、Kekulé 化で二重結合が割り当てられないときだけ (9H-fluoren-9-ide) 飽和にする
        // `5-bromo-2H-1,3-thiazol-2-ylium`, `3,7-dihydroquinazolin-7-ylium`: 指示水素の原子から H- を除くと sp2 の陽イオン
        if (def.charge < 0 || def.names[0] == "ylium") && f.atoms[a].mancude && f.atoms[a].sat {
            f.atoms[a].sat = false;
            f.atoms[a].hcand = true;
            f.atoms[a].hpref = 0;
        }
        let max_order = def.groups.iter().map(|g| g.1).max().unwrap_or(0).max(def.attach_order.unwrap_or(0));
        if def.mode != SufMode::AddGroup {
            f.exocyclic_double(a, max_order);
        }
        if def.mode == SufMode::Terminal && f.atoms[a].elem != "C" {
            return Err(BuildError::Semantic("suffix needs a carbon".into()));
        }
        // PubChem `hexahydro-2H-quinoline-4a-thiol`: 縮合原子の接尾語は付加水素を省いている
        // `1lambda3,2-benziodoxol-1-yl`: λ を付けた環原子は二重結合を持たない
        // `dibenzothiophen-5-ium-5-yl`, `1,2-benzothiazol-1-ium-1-yl`: 陽イオンの環のヘテロ原子に付く基 (スルホニウム)
        let onium = f.atoms[a].charge > 0 && !matches!(f.atoms[a].elem.as_str(), "C" | "N" | "B");
        // (同じ位置の 2 つ目の接尾語は、その炭素を sp3 として読む: hydro の省略)
        let gem_c = gem_at.contains(&a) && f.atoms[a].elem == "C" && f.atoms[a].lambda.is_none() && !def.names[0].starts_with("yl");
        if f.free_valence(a) < need && (fusion_label(&f.atoms[a].label) || f.atoms[a].lambda.is_some() || onium || gem_c) && f.atoms[a].mancude && !f.atoms[a].sat {
            f.atoms[a].sat = true;
            if f.free_valence(a) < need {
                f.atoms[a].sat = false;
            } else {
                f.implied_h.push(a);
            }
        }
        // PubChem (Lexichem) の `[1-(2-oxooctyl)thiolan-1-yl] trifluoromethanesulfonate`: 飽和環の S に基と接頭語が
        // 付く (λ4 のスルファン。参照構造もそう)
        if f.free_valence(a) < need && matches!(f.atoms[a].elem.as_str(), "S" | "Se") && def.names[0] == "yl" && f.atoms[a].lambda.is_none() && !f.atoms[a].mancude && f.atoms[a].charge == 0 {
            f.atoms[a].lambda = Some(4);
        }
        if f.free_valence(a) < need {
            return Err(BuildError::Valence(format!("no valence for suffix at {}", f.atoms[a].label)));
        }
        let mut last = None;
        match def.mode {
            SufMode::OnAtom | SufMode::Terminal => {
                for (smi, ord) in def.groups {
                    let g = template(smi)?;
                    let off = f.absorb(&g);
                    f.add_bond(a, off, *ord);
                    last = Some(off + g.atoms.len() - 1);
                }
                if let Some(o) = def.attach_order {
                    f.attach.push((a, o));
                }
            }
            SufMode::AddGroup => {
                let (smi, _) = def.groups[0];
                let g = template(smi)?;
                let off = f.absorb(&g);
                f.add_bond(a, off, 1);
                last = Some(off + g.atoms.len() - 1);
                if let Some(o) = def.attach_order {
                    f.attach.push((off, o));
                }
            }
        }
        if let (Some(labs), Some(x)) = (def.label, last) {
            // "N,N": label the last two atoms N and N-prime (more primes for later groups)
            let parts: Vec<&'static str> = labs.split(',').collect();
            let k0 = parts.len();
            for (j, lab) in parts.into_iter().enumerate() {
                let at = x + 1 + j - k0;
                let k = n_label.entry(lab).or_insert(0);
                f.atoms[at].label = format!("{lab}{}", "'".repeat(*k));
                f.atoms[at].scope = 0;
                *k += 1;
            }
        }
    }
    Ok(())
}

fn pick_yl_lowest(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    let want: Vec<usize> = (0..f.atoms.len()).filter(|&a| f.wants_double(a)).collect();
    for a in default_order(f) {
        if taken.contains(&a) {
            continue;
        }
        if f.free_valence_strict(a) >= need {
            return Some(a);
        }
        if f.atoms[a].mancude && f.wants_double(a) && f.free_valence(a) >= need {
            let rest: Vec<usize> = want.iter().copied().filter(|&x| x != a).collect();
            if f.perfect_matching(&want).is_none() && f.perfect_matching(&rest).is_some() {
                return Some(a);
            }
        }
    }
    None
}

fn pick_default_excluding(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    pick_default_excluding_impl(f, need, taken).or_else(|| pick_default(f, need * 2).filter(|_| need > 0))
}

/// 原子の対称の類 (元素・次数・結合次数からの反復ハッシュ)。結合点は区別のために数える。
fn sym_classes(f: &Frag) -> Vec<u64> {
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
            h(&|s| (a.elem.as_str(), a.charge, a.isotope, f.neighbors(i).len(), att, i * usize::from(att > 0), a.mancude && !a.sat).hash(s))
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

/// 結合 x-y を含む最小の環の大きさ (環になければ None)。
fn bond_ring_size(f: &Frag, x: usize, y: usize) -> Option<usize> {
    let mut dist = vec![usize::MAX; f.atoms.len()];
    let mut q = std::collections::VecDeque::from([x]);
    dist[x] = 0;
    while let Some(u) = q.pop_front() {
        for v in f.neighbors(u) {
            if (u == x && v == y) || dist[v] != usize::MAX {
                continue;
            }
            dist[v] = dist[u] + 1;
            if v == y {
                return Some(dist[v] + 1);
            }
            q.push_back(v);
        }
    }
    None
}

/// 環の cis/trans の相手: 同じ環にある sp3 の原子で、環の外の重原子 1 つと H を持つものがちょうど 2 つ。
fn ring_pair(f: &Frag) -> Option<(usize, usize)> {
    let n = f.atoms.len();
    // 環の結合: その結合を除いても両端がつながっている
    let connected_without = |x: usize, y: usize| {
        let mut seen = vec![false; n];
        let mut st = vec![x];
        seen[x] = true;
        while let Some(u) = st.pop() {
            for v in f.neighbors(u) {
                if (u == x && v == y) || (u == y && v == x) || seen[v] {
                    continue;
                }
                if v == y {
                    return true;
                }
                seen[v] = true;
                st.push(v);
            }
        }
        false
    };
    let ring_nb = |i: usize| -> Vec<usize> { f.neighbors(i).into_iter().filter(|&j| connected_without(i, j)).collect() };
    let cand_in = |sub: bool| -> Vec<usize> {
        (0..n)
            .filter(|&i| {
                let a = &f.atoms[i];
                // 置換基の結合点 (`trans-4-...tetrahydro-2H-pyran-3-yl`) も置換として数える
                let at = f.attach.iter().filter(|t| t.0 == i).map(|t| t.1 as usize).sum::<usize>();
                if (a.scope != 0) != sub || (a.mancude && !a.sat) || f.free_valence(i) as usize != 1 + at && f.free_valence(i) != 1 || f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order != 1) || at > 1 {
                    return false;
                }
                // 縮合の橋頭 (`cis-7-amino-...-1-azabicyclo[4.2.0]oct-2-ene` の 6) も H 1 つなら中心
                let rn = ring_nb(i);
                (rn.len() == 2 || rn.len() == 3) && f.neighbors(i).len() + at == 3
            })
            .collect()
    };
    // 3 つ以上なら、環の結合で隣り合う組がただ 1 つのとき (`cis-octahydro-2H,2'H-3,4'-bipyran-4-yl` の 3, 4)
    let pick = |c: &[usize]| -> Option<(usize, usize)> {
        if let [a, b] = c {
            return Some((*a, *b));
        }
        let pairs: Vec<(usize, usize)> = c.iter().enumerate().flat_map(|(k, &a)| c[k + 1..].iter().map(move |&b| (a, b))).filter(|&(a, b)| f.bond_index(a, b).is_some() && connected_without(a, b)).collect();
        if let [p] = pairs.as_slice() { Some(*p) } else { None }
    };
    let cands = cand_in(false);
    if !cands.is_empty() {
        return pick(&cands);
    }
    // `cis-decahydronaphthalene`, `cis-...-4a,5,6,10b-octahydrobenzo[f]quinoline`: 隣り合う 2 つの縮合原子 (CH) の相対配置
    let fusion: Vec<usize> = (0..n)
        .filter(|&i| {
            let a = &f.atoms[i];
            a.scope == 0
                && a.elem == "C"
                && !(a.mancude && !a.sat)
                && f.free_valence(i) == 1
                && !f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order != 1)
                && f.neighbors(i).len() == 3
                && ring_nb(i).len() == 3
        })
        .collect();
    if let [a, b] = fusion.as_slice() {
        return f.bond_index(*a, *b).map(|_| (*a, *b));
    }
    if !fusion.is_empty() {
        return None;
    }
    // CAS `Quinoline, ...-1-((2-phenylcyclopropyl)sulfonyl)-, trans-`: 母体になければ置換基の環の 2 つの中心
    pick(&cand_in(true))
}

/// ステロイドの環 (向きをそろえた並び: 隣り合う環は共有する辺を逆向きにたどる)。
const STEROID_RINGS: [&[&str]; 4] = [&["1", "2", "3", "4", "5", "10"], &["10", "5", "6", "7", "8", "9"], &["9", "8", "14", "13", "12", "11"], &["13", "14", "15", "16", "17"]];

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

const FACE_SYSTEMS: [FaceSystem; 15] = [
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
];

fn face_system(f: &Frag) -> Option<&'static FaceSystem> {
    if is_steroid(f) {
        return None;
    }
    FACE_SYSTEMS.iter().find(|sys| {
        sys.bonds.iter().all(|(a, b)| matches!((f.find_label(a), f.find_label(b)), (Some(x), Some(y)) if f.bond_index(x, y).is_some()))
            && sys.nitrogens.iter().all(|l| f.find_label(l).is_some_and(|x| f.atoms[x].elem == "N"))
    })
}

fn is_ergoline(f: &Frag) -> bool {
    face_system(f).is_some()
}

/// 環の面の基準の系 (ステロイドか FACE_SYSTEMS)。
fn face_rings(f: &Frag) -> &'static [&'static [&'static str]] {
    match face_system(f) {
        Some(sys) => sys.rings,
        None => &STEROID_RINGS,
    }
}

/// 原子 `k` の環の前後の原子 (最初に含む環の向きで)。
fn steroid_ring_nbrs(f: &Frag, k: usize) -> Option<(usize, usize)> {
    let lab = &f.atoms[k].label;
    for ring in face_rings(f) {
        let Some(i) = ring.iter().position(|x| x == lab) else { continue };
        let n = ring.len();
        let (p, q) = (f.find_label(ring[(i + n - 1) % n])?, f.find_label(ring[(i + 1) % n])?);
        return (f.bond_index(k, p).is_some() && f.bond_index(k, q).is_some()).then_some((p, q));
    }
    None
}

fn is_steroid(f: &Frag) -> bool {
    // D 環 (14-15, 16-17) まで見る (ピマランは C13 に C17 のメチルがあるが D 環はない)
    [("5", "10"), ("8", "14"), ("13", "14"), ("13", "17"), ("9", "10"), ("14", "15"), ("16", "17")]
        .iter()
        .all(|(a, b)| matches!((f.find_label(a), f.find_label(b)), (Some(x), Some(y)) if f.bond_index(x, y).is_some()))
}

/// `[p, q, β, α]` の並びの手 (SMILES の @@ なら true)。母体に固定された C13 の C18 (β) から決める。
fn steroid_beta_cw(f: &Frag) -> Option<bool> {
    if is_ergoline(f) {
        return ergoline_beta_cw(f);
    }
    let c13 = f.find_label("13")?;
    let (p, q) = steroid_ring_nbrs(f, c13)?;
    let other = f.find_label("17").filter(|&x| f.bond_index(c13, x).is_some())?;
    // gonane (C18 がない): 13 のもう 1 つの手 (置換基か H) が β
    let c18 = f.find_label("18").filter(|&x| f.bond_index(c13, x).is_some()).or_else(|| f.neighbors(c13).into_iter().find(|&x| x != p && x != q && x != other)).or(Some(frag::SLOT_H));
    let want = [Some(p), Some(q), c18, Some(other)];
    f.stereo.iter().find_map(|d| match d {
        StereoDescriptor::Spatial { atom, nbrs, cw } if *atom == c13 => {
            let idx: Vec<usize> = want.iter().map(|w| nbrs.iter().position(|n| n == w)).collect::<Option<_>>()?;
            let inv = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| idx[i] > idx[j]).count();
            Some(*cw ^ (inv % 2 == 1))
        }
        _ => None,
    })
}

/// FACE_SYSTEMS の `[p, q, β, α]` の手: 母体に固定された基準の原子の H の向きから決める。
fn ergoline_beta_cw(f: &Frag) -> Option<bool> {
    let sys = face_system(f)?;
    let c = f.find_label(sys.ref_atom)?;
    let (p, q) = steroid_ring_nbrs(f, c)?;
    let hand = |l: Option<&str>| -> Option<usize> {
        match l {
            None => Some(frag::SLOT_H),
            Some(l) => f.find_label(l).filter(|&x| f.bond_index(c, x).is_some()),
        }
    };
    let want = [Some(p), Some(q), Some(hand(sys.ref_up)?), Some(hand(sys.ref_down)?)];
    f.stereo.iter().find_map(|d| match d {
        StereoDescriptor::Spatial { atom, nbrs, cw } if *atom == c => {
            let idx: Vec<usize> = want.iter().map(|w| nbrs.iter().position(|n| n == w)).collect::<Option<_>>()?;
            let inv = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| idx[i] > idx[j]).count();
            Some(*cw ^ (inv % 2 == 1))
        }
        _ => None,
    })
}

/// ステロイドの `3beta`, `5alpha`, `(17alpha)`: その位置の置換基 (なければ H) を環の面の上 (β) / 下 (α) に置く。
fn steroid_face(f: &mut Frag, k: usize, beta: bool) -> Result<(), &'static str> {
    let cw = steroid_beta_cw(f).ok_or("no reference centre")?;
    let (p, q) = steroid_ring_nbrs(f, k).ok_or("not a ring atom")?;
    let mut exo: Vec<usize> = f.neighbors(k).into_iter().filter(|&x| x != p && x != q).collect();
    exo.extend(std::iter::repeat_n(frag::SLOT_VACANT, f.attach.iter().filter(|t| t.0 == k).count()));
    let heavy = exo.len();
    if heavy > 2 || f.bonds.iter().any(|b| (b.a == k || b.b == k) && b.order >= 2 && !b.mancude) {
        return Err("not a stereocentre");
    }
    let rings = face_rings(f);
    let ring_atom = |x: usize| x < frag::SLOT_VACANT && f.atoms[x].scope == 0 && rings.iter().any(|r| r.contains(&f.atoms[x].label.as_str()));
    // 記述子の指す基: 環外の重原子が 1 つならそれ。2 つなら側鎖の C20 (CAS の pregnane の 17α)、なければヘテロ原子
    let (x, y) = match exo.as_slice() {
        [] => return Err("two hydrogens"),
        [a] if ring_atom(*a) => (frag::SLOT_H, *a),
        [a] => (*a, frag::SLOT_H),
        // 縮合原子の置換基 (`5alpha-...-5-ol`): 環外の基が記述子の指す基
        [a, b] if ring_atom(*a) && ring_atom(*b) => return Err("not a stereocentre"),
        [a, b] if ring_atom(*b) => (*a, *b),
        [a, b] if ring_atom(*a) => (*b, *a),
        [a, b] => {
            let steroid = is_steroid(f);
            let side = |x: usize| steroid && x < frag::SLOT_VACANT && f.atoms[x].scope == 0 && f.atoms[x].label == "20";
            let het = |x: usize| x < frag::SLOT_VACANT && f.atoms[x].elem != "C";
            if side(*a) || !side(*b) && het(*a) && !het(*b) {
                (*a, *b)
            } else if side(*b) || het(*b) && !het(*a) {
                (*b, *a)
            } else if let (Some(la), Some(lb)) = (skel_num(f, *a), skel_num(f, *b)) {
                // 母体の 2 つのメチル (`(4alpha)-kaur-16-en-18-oic acid`): 記述子は番号の小さい炭素 (C18)
                if la < lb { (*a, *b) } else { (*b, *a) }
            } else {
                return Err("two substituents");
            }
        }
        _ => unreachable!(),
    };
    let (x, y) = if beta { (x, y) } else { (y, x) };
    f.stereo.retain(|d| !matches!(d, StereoDescriptor::Spatial { atom, .. } if *atom == k));
    f.stereo.push(StereoDescriptor::Spatial { atom: k, nbrs: [Some(p), Some(q), Some(x), Some(y)], cw });
    Ok(())
}

/// 母体の骨格の原子の番号 (数字だけのロカント)
fn skel_num(f: &Frag, x: usize) -> Option<u32> {
    (x < frag::SLOT_VACANT && f.atoms[x].scope == 0).then(|| f.atoms[x].label.parse().ok()).flatten()
}

/// 二重結合 x=other の x の側の 2 つの隣が、分子グラフの不変量 (元素・電荷・結合の次数で精錬) で同じか
fn symmetric_end(f: &Frag, x: usize, other: usize) -> bool {
    let ns: Vec<usize> = f.neighbors(x).into_iter().filter(|&n| n != other).collect();
    if ns.len() != 2 || f.attach.iter().any(|t| t.0 == x) {
        return false;
    }
    let n = f.atoms.len();
    let mut inv: Vec<u64> = (0..n)
        .map(|i| {
            let a = &f.atoms[i];
            let mut h: u64 = a.elem.bytes().fold(1469598103934665603u64, |h, c| (h ^ c as u64).wrapping_mul(1099511628211));
            h = h.wrapping_mul(31).wrapping_add((a.charge as i64 + 8) as u64);
            h = h.wrapping_mul(31).wrapping_add(a.isotope.unwrap_or(0) as u64);
            h.wrapping_mul(31).wrapping_add(f.attach.iter().filter(|t| t.0 == i).count() as u64 * 7)
        })
        .collect();
    for _ in 0..n.min(40) {
        let mut next = inv.clone();
        for (i, nx) in next.iter_mut().enumerate() {
            let mut nb: Vec<u64> = f.bonds.iter().filter_map(|b| if b.a == i { Some((b.b, b.order)) } else if b.b == i { Some((b.a, b.order)) } else { None }).map(|(j, o)| inv[j].wrapping_mul(17).wrapping_add(o as u64)).collect();
            nb.sort_unstable();
            *nx = nb.iter().fold(inv[i].wrapping_mul(1000003), |h, v| (h ^ v).wrapping_mul(1099511628211));
        }
        inv = next;
    }
    inv[ns[0]] == inv[ns[1]]
}

fn resolve_stereo(f: &mut Frag, st: &StereoAst, q: StereoQualifier, ctx: &mut Ctx) {
    let unresolved = |reason: &str| StereoDescriptor::Unresolved { text: st.desc.clone(), reason: reason.into() };
    let d = st.desc.as_str();
    if matches!(d, "alpha" | "beta" | "xi") {
        let Some(k) = st.locant.as_ref().and_then(|l| f.find_label(&l.text)).filter(|_| is_steroid(f) || is_ergoline(f)) else {
            f.stereo.push(unresolved("alpha/beta outside a steroid"));
            return;
        };
        if d == "xi" {
            f.stereo.retain(|x| !matches!(x, StereoDescriptor::Spatial { atom, .. } if *atom == k));
            return;
        }
        if let Err(e) = steroid_face(f, k, d == "beta") {
            f.stereo.push(unresolved(e));
        }
        return;
    }
    let atom = match &st.locant {
        Some(l) => {
            // `((1S,3S)-3-aminocyclopentyloxy)`: 記述子は連結基 (oxy) に付いた置換基の番号。
            // 内側の番号でただ 1 つに決まるならそれ
            let inner: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope != 0 && f.atoms[i].label == l.text).collect();
            // 複数あれば sp3 の立体中心になりうるもの (`(1R,2S)-1-(3,5-difluorobenzyl)-2-hydroxyhexylcarbamate` の hexyl)。
            // R/S なら四面体、E/Z なら二重結合の端
            let tetra = matches!(st.desc.as_str(), "R" | "S" | "r" | "s" | "R*" | "S*");
            let fits = |i: usize| {
                let deg = f.neighbors(i).len() + f.attach.iter().filter(|t| t.0 == i).count();
                let single = f.bonds.iter().all(|b| (b.a != i && b.b != i) || b.order == 1);
                if tetra {
                    // 末端のメチルが 2 つの原子 (`N-(propan-2-yl)` の 2) は立体中心にならない
                    let methyls = f
                        .neighbors(i)
                        .into_iter()
                        .filter(|&n| f.atoms[n].elem == "C" && f.neighbors(n).len() == 1 && !f.attach.iter().any(|t| t.0 == n) && f.atoms[n].charge == 0 && f.atoms[n].isotope.is_none())
                        .count();
                    deg >= 3 && single && f.free_valence(i) <= 1 && (!f.atoms[i].mancude || f.atoms[i].sat) && methyls < 2
                } else {
                    f.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2 && !b.mancude)
                }
            };
            let fit: Vec<usize> = inner.iter().copied().filter(|&i| fits(i)).collect();
            match f.find_label(&l.text) {
                // 母体の原子が芳香環などで立体中心になれず、内側にただ 1 つ当てはまる原子があればそちら
                // (`(1S,2R)-4'-(2-hydroxy-1-methyl-...butoxy)biphenyl-3-sulfonamide` の 1, 2)
                // 母体は水素化していない炭素だけの芳香環 (biphenyl, benzene) のときだけ。ヘテロ環は付加水素で
                // sp3 になりうる (`(2R)-2-methyl-...-1,4-benzoxazin-3-one`)
                Some(a)
                    if tetra
                        && f.atoms[a].mancude
                        && fit.len() == 1
                        && !f.atoms[a].sat
                        // λ4 の環の S (`(3R)-...-1,3λ4-benzoxathiole 3-oxide`) は後で付く oxide で立体中心になる
                        && f.atoms[a].lambda.is_none()
                        && (!f.atoms[a].hcand || f.atoms[a].elem != "C")
                        // 隣が環外の二重結合 (C=O) を持てば付加水素で sp3 になる (`(2R)-2-methyl...thiophen-3-one`)
                        && !f.neighbors(a).iter().any(|&n| f.bonds.iter().any(|b| (b.a == n || b.b == n) && b.order == 2 && !b.mancude)) =>
                {
                    Some(fit[0])
                }
                // 母体の飽和の原子が立体中心になれない (`(1S,9aR)-octahydro-2H-quinolizin-1-ylmethanol` の methanol の 1)
                Some(a) if tetra && f.atoms[a].elem == "C" && !f.atoms[a].mancude && !fits(a) && fit.len() == 1 => Some(fit[0]),
                Some(a) => Some(a),
                // この階層の原子の読み替え (`(2E)-2-butylidenehydrazinyl` の 2 は hydrazinyl の N') が当てはまればそれ
                None if atom_at(f, l).is_ok_and(|a| f.atoms[a].scope == 0 && fits(a)) => atom_at(f, l).ok(),
                None if inner.len() == 1 => Some(inner[0]),
                None if fit.len() == 1 => Some(fit[0]),
                // 内側に同じ番号が複数 (`(2S,3R)-2-(2-methylpropanoylamino)-3-hydroxyoctadecoxy` の
                // octadecyl の 2 と propanoyl の 2): この階層の原子にいちばん近いもの
                None if fit.len() > 1 && nearest_unique(f, &fit).is_some() => nearest_unique(f, &fit),
                // 接頭語と同じ読み替え (`(1Z)-1-(...-2-ylidene)-3-phenylurea` の 1 は urea の N)
                None if atom_at(f, l).is_ok_and(|a| f.atoms[a].scope == 0) => atom_at(f, l).ok(),
                None => {
                    f.stereo.push(unresolved("no such locant"));
                    return;
                }
            }
        }
        None => None,
    };
    match d {
        "E" | "Z" | "cis" | "trans" => {
            let cip = match d {
                "E" | "trans" => 'E',
                _ => 'Z',
            };
            let candidates: Vec<(usize, usize)> = f
                .bonds
                .iter()
                .filter(|b| b.order == 2 && !b.mancude)
                .filter(|b| atom.is_none_or(|a| b.a == a || b.b == a))
                // 既に記述子のある二重結合は除く (`(E)-{(5E)-5-...methylidene-...-2-ylidene}amino` の (E) は C=N)
                .filter(|b| {
                    atom.is_some()
                        || !f.stereo.iter().any(|d| matches!(d, StereoDescriptor::DoubleBond { a, b: bb, .. } if (*a == b.a && *bb == b.b) || (*a == b.b && *bb == b.a)))
                })
                // 位置番号のない E/Z は 8 員環より小さい環の二重結合には付かない
                // (`(Z)-[6-bicyclo[3.2.0]hept-2-enylidene]amino` の (Z) は C=N)
                .filter(|b| atom.is_some() || bond_ring_size(f, b.a, b.b).is_none_or(|n| n >= 8))
                // 置換基 `(E)-prop-1-enyl` の結合点も相手として数える
                .filter(|b| {
                    let deg = |x: usize| f.neighbors(x).len() + f.attach.iter().filter(|t| t.0 == x).count();
                    deg(b.a) >= 2 && deg(b.b) >= 2
                })
                // 片端に同じメチル基が 2 つ (`propan-2-ylidene`) なら立体にならない
                .filter(|b| {
                    let methyl = |x: usize| {
                        f.atoms[x].elem == "C" && f.atoms[x].isotope.is_none() && f.neighbors(x).len() == 1 && !f.attach.iter().any(|t| t.0 == x)
                    };
                    let gem = |x: usize, other: usize| {
                        let ns: Vec<usize> = f.neighbors(x).into_iter().filter(|&n| n != other).collect();
                        ns.len() == 2 && ns.iter().all(|&n| methyl(n))
                    };
                    atom.is_some() || !(gem(b.a, b.b) || gem(b.b, b.a))
                })
                // 片端の 2 つの隣が対称 (`5-(3-arylallylidene)pyrimidine-2,4,6-trione` の環の C5、`cyclohexylidene`):
                // 位置番号のない E/Z はその結合のものでない
                .filter(|b| atom.is_some() || !(symmetric_end(f, b.a, b.b) || symmetric_end(f, b.b, b.a)))
                .map(|b| (b.a, b.b))
                .collect();
            // 位置番号がなければ、この階層の原子の二重結合を先に (`(Z)-(2-phenylimino-...-5-ylidene)methyl` の
            // (Z) は methylidene の C=C で、括弧の中の C=N ではない)
            let mut candidates = candidates;
            if atom.is_none() {
                candidates.sort_by_key(|&(a, b)| f.atoms[a].scope != 0 && f.atoms[b].scope != 0);
            }
            match candidates.first() {
                Some(&(a, b)) => {
                    if d == "cis" || d == "trans" {
                        ctx.feature(FeatureKind::StereoStyle(d.into()), st.span.clone(), DialectSet::ALL, "cis/trans read as Z/E");
                    }
                    f.stereo.push(StereoDescriptor::DoubleBond {
                        a,
                        b,
                        cip,
                        cis_trans: if d.len() > 1 { Some(d.to_string()) } else { None },
                    });
                }
                // 部分水素化した中員環 (`(3E,7E)-...-2,5,6,9-tetrahydroazonin-1-ium`): 環の二重結合は Kekulé 化で決まる
                None if atom.is_some_and(|a| f.atoms[a].mancude && !f.atoms[a].sat) && !(d == "cis" || d == "trans") => {
                    f.stereo.push(StereoDescriptor::DoubleBond { a: atom.unwrap(), b: frag::PENDING_KEKULE, cip, cis_trans: None });
                }
                // `N'-[(E)-phenylmethylidene]acetohydrazide`: ylidene の置換基。付けたときに相手が決まる
                None if matches!(f.attach.as_slice(), [(_, 2)]) && atom.is_none_or(|a| a == f.attach[0].0) && !(d == "cis" || d == "trans") => {
                    f.stereo.push(StereoDescriptor::DoubleBond { a: f.attach[0].0, b: frag::PENDING, cip, cis_trans: None });
                }
                // `(E)-...-5,6,15,16-tetrahydrobenzo[c]pyrido[4,3-j][1]azacyclododecin-14(9H)-one`: 大きい環に残った
                // ただ 1 つの二重結合
                None if atom.is_none() && d.len() == 1 && lone_macro_ene(f).is_some() => {
                    f.stereo.push(StereoDescriptor::DoubleBond { a: lone_macro_ene(f).unwrap(), b: frag::PENDING_KEKULE, cip, cis_trans: None });
                }
                None => match ring_pair(f).filter(|_| atom.is_none() && (d == "cis" || d == "trans")) {
                    // `trans-2-methylcyclohexanol`, CAS `Cyclohexanol, 2-(3-butenyl)-, trans-`: 環の 2 つの中心の相対配置
                    Some((a, b)) => {
                        ctx.feature(FeatureKind::StereoStyle(d.into()), st.span.clone(), DialectSet::ALL, "cis/trans on a ring: relative configuration");
                        f.stereo.push(StereoDescriptor::RingRelative { a, b, cis: d == "cis" });
                    }
                    None => f.stereo.push(unresolved("no stereogenic double bond")),
                },
            }
        }
        _ => {
            let mode = if d.ends_with('*') || q == StereoQualifier::Rel {
                StereoMode::Relative
            } else if d == "RS" || d == "SR" || q == StereoQualifier::Rac {
                StereoMode::Racemic
            } else {
                StereoMode::Absolute
            };
            // `(RS)`, `(1RS,2SR)`: ラセミ体。構造には配置を描かない (PubChem と同じ)。
            // `rac-(3S,4R)` は相対配置として片方の鏡像で書く
            if d == "RS" || d == "SR" {
                f.stereo.push(unresolved("racemic (RS) descriptor: no configuration drawn"));
                return;
            }
            let cip = d.chars().next().unwrap_or('R');
            if !matches!(cip, 'R' | 'S' | 'r' | 's') {
                f.stereo.push(unresolved("unsupported descriptor"));
                return;
            }
            let a = atom.or_else(|| {
                // 置換基 `(S)-oxan-4-yl(phenyl)methyl` の結合点も相手として数える
                let deg = |i: usize| f.neighbors(i).len() + f.attach.iter().filter(|t| t.0 == i).count();
                let cls = sym_classes(f);
                // 同じ形の隣が 2 つある原子 (`leucine` のイソプロピルの CH) は立体中心でない
                let distinct = |i: usize| {
                    let mut ns: Vec<u64> = f.neighbors(i).into_iter().map(|n| cls[n]).collect();
                    let k = ns.len();
                    ns.sort();
                    ns.dedup();
                    ns.len() == k
                };
                // 既に記述子の付いた原子 (`(R)-N-((S)-1-...ethyl)-...sulfinamide` の (S) の炭素) は除く
                let taken: Vec<usize> = f.stereo.iter().filter_map(|d| if let StereoDescriptor::Tetrahedral { atom, .. } = d { Some(*atom) } else { None }).collect();
                let center = |i: usize| {
                    !taken.contains(&i)
                        && distinct(i)
                        // 水素化した環の原子 (`2,3-dihydro-1H-inden-1-amine` の 1) は sp3
                        && (!f.atoms[i].mancude || f.atoms[i].sat)
                        && deg(i) >= 3
                        && f.free_valence(i) <= 1
                        && (f.bonds.iter().all(|b| (b.a != i && b.b != i) || b.order == 1) || matches!(f.atoms[i].elem.as_str(), "S" | "Se" | "P"))
                };
                // 母体の原子を先に。母体になければ、置換基の中のただ 1 つの炭素の中心
                // (`tert-butyl (R)-6-(1-aminoethyl)-...carboxylate`)
                let in_parent = (0..f.atoms.len()).any(|i| center(i) && f.atoms[i].scope == 0 && f.atoms[i].elem == "C");
                let anywhere: Vec<usize> = (0..f.atoms.len()).filter(|&i| center(i) && f.atoms[i].elem == "C").collect();
                // 接尾語の S (`(R)-2-methylpropane-2-sulfinamide`): 炭素の中心がなく、S/Se/P の中心がただ 1 つ
                let het: Vec<usize> = (0..f.atoms.len()).filter(|&i| center(i) && matches!(f.atoms[i].elem.as_str(), "S" | "Se" | "P")).collect();
                let ok = |i: usize| {
                    center(i) && (f.atoms[i].scope == 0 || !in_parent && anywhere.len() == 1 || !in_parent && anywhere.is_empty() && het == [i])
                };
                // 炭素 (と 4 配位の原子) を先に: 3 配位の N は立体中心にならない
                // 母体の S の中心 (`(R)-N-[...-3'-yl]-2-methylpropane-2-sulfinamide`) は置換基の炭素より先
                // 母体の中では番号の小さい方 (`(S)-3-hydroxy-2-...-butyramide` の 2: 原子の並びは逆のことがある)
                (0..f.atoms.len())
                    .filter(|&i| ok(i) && f.atoms[i].scope == 0 && (f.atoms[i].elem == "C" || deg(i) == 4))
                    .min_by_key(|&i| (f.atoms[i].label.is_empty(), label_key(&f.atoms[i].label), i))
                    .or_else(|| het.first().copied().filter(|&i| !in_parent && het.len() == 1 && (f.atoms[i].scope == 0 || f.neighbors(i).iter().any(|&n| f.atoms[n].scope == 0))))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i) && (f.atoms[i].elem == "C" || deg(i) == 4)))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i) && f.atoms[i].elem != "N"))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i)))
            });
            match a {
                Some(a) => f.stereo.push(StereoDescriptor::Tetrahedral { atom: a, cip, mode }),
                None => f.stereo.push(unresolved("no stereocentre found")),
            }
        }
    }
}
