//! 立体記述子を原子・結合に割り当てる。

use crate::ast::*;
use crate::dialect::{DialectSet, FeatureKind};
use crate::structure::{StereoDescriptor, StereoMode};
use super::Ctx;
use super::frag::{self, Frag};
use super::locate::{atom_at, label_key};

pub(super) fn resolve_stereo(f: &mut Frag, st: &StereoAst, q: StereoQualifier, ctx: &mut Ctx) {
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
                    deg >= 3 && single && f.free_valence(i) <= 1 && (!f.atoms[i].mancude || f.atoms[i].sat)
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
