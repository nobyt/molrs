//! ロカントから原子を引き、書かれていない位置を選ぶ。

use crate::ast::*;
use crate::lexicon::AcidForm;
use super::{BuildError, R, SI_GROUP_ONE};
use super::frag::Frag;

/// ロカントの並び順のキー (数字, 文字, プライム数)。元素ロカントは数字の後。
pub(super) fn label_key(l: &str) -> (u32, String) {
    let digits: String = l.chars().take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        (10_000, l.to_string())
    } else {
        (digits.parse().unwrap_or(9_999), l[digits.len()..].to_string())
    }
}

/// 既定位置の候補の順 (主母体のロカント順 → ロカントのない主母体原子)。
pub(super) fn default_order(f: &Frag) -> Vec<usize> {
    let mut lab: Vec<usize> = (0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && !f.atoms[i].label.is_empty()).collect();
    // ' のない番号を先に (`nitrosoantipyrine` は 4 位。フェニルの 2' でなく)
    lab.sort_by_key(|&i| (f.atoms[i].label.contains('\''), label_key(&f.atoms[i].label)));
    lab.extend((0..f.atoms.len()).filter(|&i| f.atoms[i].scope == 0 && f.atoms[i].label.is_empty()));
    lab
}

pub(super) fn atom_at(f: &Frag, l: &Locant) -> R<usize> {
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

/// 縮合原子のロカント (`4a`, `8b`, `10a'`)。
pub(super) fn fusion_label(l: &str) -> bool {
    let t = l.trim_end_matches('\'');
    t.len() >= 2 && t.ends_with(|c: char| c.is_ascii_lowercase()) && t.starts_with(|c: char| c.is_ascii_digit())
}

/// 鎖の基 (`propyl`, `vinyl`, `allyl`) の、ロカントのない唯一の接頭語を付ける末端の原子。
pub(super) fn omega_site(s: &SubstAst, sub_ast: &SubstAst, f: &Frag, need: u8) -> Option<usize> {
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

/// 既定位置を 1 つ選ぶ。
pub(super) fn pick_default(f: &Frag, need: u8) -> Option<usize> {
    pick_default_excluding_impl(f, need, &[])
}

pub(super) fn pick_default_excluding(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
    pick_default_excluding_impl(f, need, taken).or_else(|| pick_default(f, need * 2).filter(|_| need > 0))
}

pub(super) fn pick_default_excluding_impl(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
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

pub(super) fn pick_yl_lowest(f: &Frag, need: u8, taken: &[usize]) -> Option<usize> {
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

pub(super) fn n_capable(f: &Frag, need: u8) -> usize {
    default_order(f).into_iter().filter(|&a| f.free_valence_strict(a) >= need).count()
}

/// アルデヒドの炭素 (C=O で H の残るもの): ロカントのない接頭語はここに付けない
/// (`chloroacetaldehyde` は 2-chloro。1 位に付けると酸ハロゲン化物になる)
fn is_formyl_carbon(f: &Frag, a: usize) -> bool {
    f.atoms[a].elem == "C" && f.neighbors(a).into_iter().any(|n| matches!(f.atoms[n].elem.as_str(), "O" | "S") && f.bond_index(a, n).is_some_and(|b| f.bonds[b].order == 2))
}

/// α-アミノ酸の N (`acetyl-L-alanine`, `hydroxymethylglycinate`, `nitrolysine`, `iodoalanine`):
/// 位置のない 1 価の接頭語はここに (OPSIN・PubChem と同じ)。
pub(super) fn alpha_amino_n(f: &Frag, sub: &Frag, s: &SubstAst) -> Option<usize> {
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

/// `dimethylformamide`, `methylformamide`, `dimethylacetamide` (PubChem・OPSIN と同じ): ロカントのない
/// 置換基は amide の N に付ける。formamide では何でも、acetamide では単純なアルキル基だけ
/// (`chloroacetamide`, `phenylacetamide` は 2 位)。
pub(super) fn amide_n(f: &Frag, sub: &Frag, s: &SubstAst) -> Option<usize> {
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
pub(super) fn ureido_n(f: &Frag, s: &SubstAst, need: u8) -> Option<usize> {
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

/// `methylanilino`: 位置のない炭素の基 1 つは結合点の N に (OPSIN・PubChem と同じ)。
pub(super) fn anilino_n(f: &Frag, sub: &Frag) -> Option<usize> {
    // (`4-methyl(phenylsulfonyl)anilino`: スルホニルも N に。OPSIN・PubChem と同じ)
    let sulfonyl = |p: usize| sub.atoms[p].elem == "S" && sub.neighbors(p).iter().filter(|&&o| sub.atoms[o].elem == "O" && sub.bond_order(p, o) == 2).count() == 2;
    if !matches!(sub.attach.as_slice(), [(p, 1)] if sub.atoms[*p].elem == "C" || sulfonyl(*p)) {
        return None;
    }
    let &[(a, 1)] = f.attach.as_slice() else { return None };
    let x = &f.atoms[a];
    (x.scope == 0 && x.elem == "N" && x.label == "N" && f.free_valence_strict(a) >= 1 && f.neighbors(a).iter().any(|&c| f.atoms[c].mancude)).then_some(a)
}

/// 置換基のないエタン・単環のシクロアルカン: どの位置に電荷を置いても同じ (`ethanide`, `cyclohexanide`)。
pub(super) fn all_same(f: &Frag, cands: &[usize]) -> bool {
    let n = f.atoms.len();
    cands.len() == n
        && f.atoms.iter().all(|a| a.elem == "C" && a.charge == 0 && !a.mancude)
        && f.bonds.iter().all(|b| b.order == 1)
        && (n == 2 || f.bonds.len() == n && (0..n).all(|a| f.neighbors(a).len() == 2))
}
