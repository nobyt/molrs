//! 立体記述子を原子に割り当てる (CIP の記述子、ステロイド・エルゴリンの α/β 面)。

use super::*;

/// `centre` は、番号のない R/S の記述子が先に当てはまる原子。
pub(super) fn resolve_stereo(f: &mut Frag, st: &StereoAst, q: StereoQualifier, centre: Option<usize>, ctx: &mut Ctx) {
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
        } else {
            f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![k], vec![]);
            if let Some(l) = &st.locant {
                f.annotate(l.span.clone(), AnnotationKind::Locant, vec![k], vec![]);
            }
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
            let mut fit: Vec<usize> = inner.iter().copied().filter(|&i| fits(i)).collect();
            // 3 配位の N は、ほかに候補があれば立体中心でない
            // (`[(2S,3S)-3-methyl-2-(4-oxoquinazolin-3(4H)-yl)pentanamido]…` の 3S は quinazoline の N3 でない)
            let flat = |i: usize| tetra && f.atoms[i].elem == "N" && f.atoms[i].charge == 0 && f.neighbors(i).len() < 4;
            if fit.iter().any(|&i| !flat(i)) {
                fit.retain(|&i| !flat(i));
            }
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
                        // 結合が 4 本の橋頭の N+ (`(4S)-4-(4-phenylpiperazin-1-yl)-3H-pyrrolizin-4-ium`) は sp3
                        && f.neighbors(a).len() < 4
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
                    // (`(1E)-1-phenylethan-1-imine` の =NH: H と孤立電子対で向きが決まる)
                    let imine = |x: usize| atom.is_some() && f.atoms[x].elem == "N" && f.atoms[x].charge == 0;
                    (deg(b.a) >= 2 || imine(b.a)) && (deg(b.b) >= 2 || imine(b.b))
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
            // `1-ethyl 3-methyl (E)-[(4-methoxyphenyl)methylidene]propanedioate`: エステルの語が付くまで
            // 2 つの CO2- が同じに見える
            let mut candidates: Vec<(usize, usize)> = candidates;
            if atom.is_none() && candidates.is_empty() && matches!(d, "E" | "Z") {
                let acid = |n: usize| f.atoms[n].elem == "C" && f.neighbors(n).iter().any(|&o| f.atoms[o].elem == "O" && f.atoms[o].charge == -1);
                let two = |x: usize, y: usize| f.atoms[x].scope == 0 && f.neighbors(x).into_iter().filter(|&n| n != y && acid(n)).count() == 2;
                let hit: Vec<(usize, usize)> = f.bonds.iter().filter(|b| b.order == 2 && !b.mancude && (two(b.a, b.b) && !symmetric_end(f, b.b, b.a) || two(b.b, b.a) && !symmetric_end(f, b.a, b.b))).map(|b| (b.a, b.b)).collect();
                if hit.len() == 1 {
                    candidates = hit;
                }
            }
            // `(E)-diazene`, `(Z)-ethanimidoyl chloride`: ほかに二重結合がなければ =NH
            if atom.is_none() && candidates.is_empty() && matches!(d, "E" | "Z") && f.attach.iter().all(|t| t.1 == 1) {
                let deg = |x: usize| f.neighbors(x).len() + f.attach.iter().filter(|t| t.0 == x).count();
                let nh = |x: usize| f.atoms[x].elem == "N" && f.atoms[x].charge == 0 && deg(x) == 1;
                let end = |x: usize, y: usize| nh(x) || deg(x) > 1 && !symmetric_end(f, x, y);
                let hit: Vec<(usize, usize)> = f.bonds.iter().filter(|b| b.order == 2 && !b.mancude && (nh(b.a) || nh(b.b)) && end(b.a, b.b) && end(b.b, b.a)).map(|b| (b.a, b.b)).collect();
                if hit.len() == 1 {
                    candidates = hit;
                }
            }
            // 位置番号がなければ、この階層の原子の二重結合を先に (`(Z)-(2-phenylimino-...-5-ylidene)methyl` の
            // (Z) は methylidene の C=C で、括弧の中の C=N ではない)
            if atom.is_none() {
                candidates.sort_by_key(|&(a, b)| f.atoms[a].scope != 0 && f.atoms[b].scope != 0);
            }
            // `N'-{(Z)-[2-hydroxy-5-(phenyldiazenyl)phenyl]methylidene}…`: ylidene の結合点が母体にあれば、
            // 括弧の中の二重結合より先
            if let (None, "E" | "Z", &[(x, 2)]) = (atom, d, f.attach.as_slice()) {
                let ns = f.neighbors(x);
                let cls = sym_classes(f);
                let acyclic = f.atoms[x].scope == 0 && ns.iter().all(|&n| bond_ring_size(f, x, n).is_none());
                let open = acyclic && (ns.len() == 1 || matches!(ns[..], [p, q] if cls[p] != cls[q]));
                if open && candidates.iter().all(|&(a, b)| f.atoms[a].scope != 0 && f.atoms[b].scope != 0) {
                    candidates.clear();
                }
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
                    f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a, b], vec![(a, b)]);
                    if let (Some(l), Some(loc_a)) = (&st.locant, atom) {
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![loc_a], vec![]);
                    }
                }
                // 部分水素化した中員環 (`(3E,7E)-...-2,5,6,9-tetrahydroazonin-1-ium`): 環の二重結合は Kekulé 化で決まる
                None if atom.is_some_and(|a| f.atoms[a].mancude && !f.atoms[a].sat) && !(d == "cis" || d == "trans") => {
                    let a = atom.unwrap();
                    f.stereo.push(StereoDescriptor::DoubleBond { a, b: frag::PENDING_KEKULE, cip, cis_trans: None });
                    f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a], vec![(a, frag::PENDING_KEKULE)]);
                    if let Some(l) = &st.locant {
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                    }
                }
                // `N'-[(E)-phenylmethylidene]acetohydrazide`: ylidene の置換基。付けたときに相手が決まる
                None if matches!(f.attach.as_slice(), [(_, 2)]) && atom.is_none_or(|a| a == f.attach[0].0) && !(d == "cis" || d == "trans") => {
                    let a = f.attach[0].0;
                    f.stereo.push(StereoDescriptor::DoubleBond { a, b: frag::PENDING, cip, cis_trans: None });
                    f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a], vec![(a, frag::PENDING)]);
                    if let Some(l) = &st.locant {
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                    }
                }
                // `(E)-...-5,6,15,16-tetrahydrobenzo[c]pyrido[4,3-j][1]azacyclododecin-14(9H)-one`: 大きい環に残った
                // ただ 1 つの二重結合
                None if atom.is_none() && d.len() == 1 && lone_macro_ene(f).is_some() => {
                    let a = lone_macro_ene(f).unwrap();
                    f.stereo.push(StereoDescriptor::DoubleBond { a, b: frag::PENDING_KEKULE, cip, cis_trans: None });
                    f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a], vec![(a, frag::PENDING_KEKULE)]);
                }
                None => match ring_pair(f).filter(|_| atom.is_none() && (d == "cis" || d == "trans")) {
                    // `trans-2-methylcyclohexanol`, CAS `Cyclohexanol, 2-(3-butenyl)-, trans-`: 環の 2 つの中心の相対配置
                    Some((a, b)) => {
                        ctx.feature(FeatureKind::StereoStyle(d.into()), st.span.clone(), DialectSet::ALL, "cis/trans on a ring: relative configuration");
                        f.stereo.push(StereoDescriptor::RingRelative { a, b, cis: d == "cis" });
                        f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a, b], vec![]);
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
            let find = |f: &Frag, cls: Vec<u64>| -> Option<usize> {
                // 置換基 `(S)-oxan-4-yl(phenyl)methyl` の結合点も相手として数える
                let deg = |i: usize| f.neighbors(i).len() + f.attach.iter().filter(|t| t.0 == i).count();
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
                let het: Vec<usize> = (0..f.atoms.len()).filter(|&i| center(i) && (matches!(f.atoms[i].elem.as_str(), "S" | "Se" | "P" | "As" | "Si" | "Ge") || f.atoms[i].elem == "N" && f.atoms[i].charge > 0 && deg(i) == 4)).collect();
                let ok = |i: usize| {
                    center(i) && (f.atoms[i].scope == 0 || !in_parent && anywhere.len() == 1 || !in_parent && anywhere.is_empty() && het == [i])
                };
                // 炭素 (と 4 配位の原子) を先に: 3 配位の N は立体中心にならない
                // 母体の S の中心 (`(R)-N-[...-3'-yl]-2-methylpropane-2-sulfinamide`) は置換基の炭素より先
                // 母体の中では番号の小さい方 (`(S)-3-hydroxy-2-...-butyramide` の 2: 原子の並びは逆のことがある)
                // 記述子のない炭素の中心が残っていれば、N の記述子とは読まない
                // (`(R)-N-ethyl-N-methyl-1-phenylethan-1-amine N-oxide` の R は 1 位)
                centre
                    .filter(|&i| center(i) && (f.atoms[i].elem != "N" || anywhere.is_empty()))
                    .or_else(|| {
                        (0..f.atoms.len())
                            .filter(|&i| ok(i) && f.atoms[i].scope == 0 && (f.atoms[i].elem == "C" || deg(i) == 4))
                            .min_by_key(|&i| (f.atoms[i].label.is_empty(), label_key(&f.atoms[i].label), i))
                    })
                    // `methyl hydrogen (R)-ethylphosphonate`, `O-ethyl S-propyl (R)-methylphosphonothioate`: エステルの語が付くまで
                    // 酸の O が同じに見える。`(ethane-1,2-diyl)bis[(R)-methyl(phenyl)phosphane]`: 連結基が付くまで 2 本。
                    // `2-cyanoethyl methyl (R)-N,N-di(propan-2-yl)phosphoramidite` は 3 本
                    .or_else(|| {
                        let unit = IN_MULT_UNIT.with(|c| c.get());
                        let mut it = (0..f.atoms.len()).filter(|&i| {
                            let ns = f.neighbors(i);
                            let mut rest: Vec<u64> = ns.iter().filter(|&&n| f.atoms[n].charge != -1).map(|&n| cls[n]).collect();
                            let k = rest.len();
                            rest.sort();
                            rest.dedup();
                            f.atoms[i].scope == 0 && (f.atoms[i].elem == "P" || unit && f.atoms[i].elem == "Si") && !taken.contains(&i) && !f.atoms[i].mancude && rest.len() == k && (ns.len() == 4 || ns.len() == 3 && k == 1 || unit && ns.len() == 2)
                        });
                        let i = it.next()?;
                        it.next().is_none().then_some(i)
                    })
                    .or_else(|| het.first().copied().filter(|&i| !in_parent && het.len() == 1 && (f.atoms[i].scope == 0 || f.neighbors(i).iter().any(|&n| f.atoms[n].scope == 0))))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i) && (f.atoms[i].elem == "C" || deg(i) == 4)))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i) && f.atoms[i].elem != "N"))
                    .or_else(|| (0..f.atoms.len()).find(|&i| ok(i)))
                    .or_else(|| {
                        // `1-ethyl 3-methyl (R)-chloropropanedioate`: エステルの語が付くまで 2 つの CO2- が同じに見える
                        let acid = |n: usize| f.atoms[n].elem == "C" && f.neighbors(n).iter().any(|&o| f.atoms[o].elem == "O" && f.atoms[o].charge == -1);
                        let mut it = (0..f.atoms.len()).filter(|&i| {
                            f.atoms[i].scope == 0
                                && f.atoms[i].elem == "C"
                                && !taken.contains(&i)
                                && !f.atoms[i].mancude
                                && deg(i) >= 3
                                && f.free_valence(i) <= 1
                                && f.bonds.iter().all(|b| (b.a != i && b.b != i) || b.order == 1)
                                && f.neighbors(i).into_iter().filter(|&n| acid(n)).count() == 2
                        });
                        let i = it.next()?;
                        it.next().is_none().then_some(i)
                    })
                    // `…carbonyl[(R)-phenylmethylene]`: 連結基の中の methylene (単結合 2 本)
                    .or_else(|| match f.attach.as_slice() {
                        &[(i, 2)] if f.atoms[i].elem == "C" && f.neighbors(i).len() == 1 && !f.atoms[i].mancude && !taken.contains(&i) => Some(i),
                        _ => None,
                    })
            };
            // `(r)-[(2R)-butan-2-yl][(2S)-butan-2-yl](phenyl)phosphane`: 立体だけが違う二つの隣
            let a = atom.or_else(|| find(f, sym_classes(f))).or_else(|| find(f, stereo_classes(f)));
            match a {
                Some(a) => {
                    f.stereo.push(StereoDescriptor::Tetrahedral { atom: a, cip, mode });
                    f.annotate(st.span.clone(), AnnotationKind::Stereo, vec![a], vec![]);
                    if let Some(l) = &st.locant {
                        f.annotate(l.span.clone(), AnnotationKind::Locant, vec![a], vec![]);
                    }
                }
                None => f.stereo.push(unresolved("no stereocentre found")),
            }
        }
    }
}

/// 二重結合 x=other の x の側の 2 つの隣が、分子グラフの不変量 (元素・電荷・結合の次数で精錬) で同じか
pub(super) fn symmetric_end(f: &Frag, x: usize, other: usize) -> bool {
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
            // `1,2,3,4-tetrahydro-9H-fluoren-9-ylidene` の 2 つの環
            h = h.wrapping_mul(31).wrapping_add(u64::from(a.sat));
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

/// 環の cis/trans の相手: 同じ環にある sp3 の原子で、環の外の重原子 1 つと H を持つものがちょうど 2 つ。
pub(super) fn ring_pair(f: &Frag) -> Option<(usize, usize)> {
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

/// 結合 x-y を含む最小の環の大きさ (環になければ None)。
pub(super) fn bond_ring_size(f: &Frag, x: usize, y: usize) -> Option<usize> {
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

pub(super) fn face_system(f: &Frag) -> Option<&'static FaceSystem> {
    if is_steroid(f) {
        return None;
    }
    FACE_SYSTEMS.iter().find(|sys| {
        sys.bonds.iter().all(|(a, b)| matches!((f.find_label(a), f.find_label(b)), (Some(x), Some(y)) if f.bond_index(x, y).is_some()))
            && sys.nitrogens.iter().all(|l| f.find_label(l).is_some_and(|x| f.atoms[x].elem == "N"))
    })
}

pub(super) fn is_ergoline(f: &Frag) -> bool {
    face_system(f).is_some()
}

/// 環の面の基準の系 (ステロイドか FACE_SYSTEMS)。
pub(super) fn face_rings(f: &Frag) -> &'static [&'static [&'static str]] {
    match face_system(f) {
        Some(sys) => sys.rings,
        None => &STEROID_RINGS,
    }
}

/// 原子 `k` の環の前後の原子 (最初に含む環の向きで)。
pub(super) fn steroid_ring_nbrs(f: &Frag, k: usize) -> Option<(usize, usize)> {
    let lab = &f.atoms[k].label;
    for ring in face_rings(f) {
        let Some(i) = ring.iter().position(|x| x == lab) else { continue };
        let n = ring.len();
        let (Some(p), Some(q)) = (f.find_label(ring[(i + n - 1) % n]), f.find_label(ring[(i + 1) % n])) else { continue };
        if f.bond_index(k, p).is_some() && f.bond_index(k, q).is_some() {
            return Some((p, q));
        }
    }
    None
}

pub(super) fn is_steroid(f: &Frag) -> bool {
    // D 環 (14-15, 16-17) まで見る (ピマランは C13 に C17 のメチルがあるが D 環はない)
    // (D-ホモは 13-17a、9,10-セコは 9-10 がない)
    let bond = |a: &str, b: &str| matches!((f.find_label(a), f.find_label(b)), (Some(x), Some(y)) if f.bond_index(x, y).is_some());
    [("5", "10"), ("8", "14"), ("13", "14"), ("14", "15"), ("16", "17")].iter().all(|(a, b)| bond(a, b))
        && (bond("13", "17") || bond("13", "17a") && bond("17", "17a"))
        && (bond("9", "10") || f.find_label("9").is_some_and(|x| f.neighbors(x).len() == 2))
}

/// `[p, q, β, α]` の並びの手 (SMILES の @@ なら true)。母体に固定された C13 の C18 (β) から決める。
pub(super) fn steroid_beta_cw(f: &Frag) -> Option<bool> {
    if is_ergoline(f) {
        return ergoline_beta_cw(f);
    }
    let bonded = |a: &str, b: &str| f.find_label(a).zip(f.find_label(b)).filter(|&(x, y)| f.bond_index(x, y).is_some());
    // 14 位にメチルのあるトリテルペン (ラノスタン、オイファン、プロトスタン) は C10 の C19 を基準に: オイファンの C18 は α、
    // プロトスタンの C13 にはメチルがない
    let (c13, other, up) = match bonded("14", "30").and(bonded("10", "19")).filter(|_| bonded("10", "9").is_some()) {
        Some((c10, c19)) => (c10, f.find_label("9")?, Some(c19)),
        None => {
            let c13 = f.find_label("13")?;
            (c13, f.find_label("17").filter(|&x| f.bond_index(c13, x).is_some())?, None)
        }
    };
    let (p, q) = steroid_ring_nbrs(f, c13)?;
    // gonane (C18 がない): 13 のもう 1 つの手 (置換基か H) が β
    let c18 = up.or_else(|| f.find_label("18")).filter(|&x| f.bond_index(c13, x).is_some()).or_else(|| f.neighbors(c13).into_iter().find(|&x| x != p && x != q && x != other)).or(Some(frag::SLOT_H));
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
pub(super) fn ergoline_beta_cw(f: &Frag) -> Option<bool> {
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
pub(super) fn steroid_face(f: &mut Frag, k: usize, beta: bool) -> Result<(), &'static str> {
    // (`8beta,9alpha`, `13alpha,14beta`: 基準の原子そのものを反転しても面は変わらない)
    let cw = f.face_cw.or_else(|| steroid_beta_cw(f)).ok_or("no reference centre")?;
    f.face_cw = Some(cw);
    // フロスタンの 22α-OH (O 環の中の 16-O, 20、側鎖の 23): PubChem の構造に合わせた向き
    if f.atoms[k].label == "22" && f.neighbors(k).len() == 4 {
        let (c20, c23) = (f.find_label("20"), f.find_label("23"));
        let c16 = f.find_label("16").ok_or("not a ring atom")?;
        let ns = f.neighbors(k);
        let ring_o = ns.iter().copied().find(|&o| f.atoms[o].elem == "O" && f.neighbors(o).contains(&c16));
        let x = ns.iter().copied().find(|&x| Some(x) != ring_o && Some(x) != c20 && Some(x) != c23);
        // (スピロスタンでは 26-O が環の中にあり、親の立体が既に決まっている)
        let c26 = f.find_label("26");
        if let (Some(o), Some(a), Some(b), Some(x)) = (ring_o, c20, c23, x.filter(|&x| !c26.is_some_and(|c| f.neighbors(x).contains(&c)))) {
            f.stereo.retain(|d| !matches!(d, StereoDescriptor::Spatial { atom, .. } if *atom == k));
            f.stereo.push(StereoDescriptor::Spatial { atom: k, nbrs: [Some(o), Some(a), Some(b), Some(x)], cw: !beta });
            return Ok(());
        }
    }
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
            // スピロスタン・フロスタンの C20 は E 環の中にある: 17α は環外の OH
            let e_ring = f.find_label("16").zip(f.find_label("22")).is_some_and(|(a, b)| f.neighbors(a).into_iter().any(|o| f.atoms[o].elem == "O" && f.neighbors(o).contains(&b)));
            let steroid = is_steroid(f) && !e_ring;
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
pub(super) fn skel_num(f: &Frag, x: usize) -> Option<u32> {
    (x < frag::SLOT_VACANT && f.atoms[x].scope == 0).then(|| f.atoms[x].label.parse().ok()).flatten()
}

/// 部分水素化した縮合環の 8 員環以上の部分に、隣り合う不飽和の炭素の組がただ 1 つ残っているとき、その片方。
pub(super) fn lone_macro_ene(f: &Frag) -> Option<usize> {
    let free = |i: usize| {
        let a = &f.atoms[i];
        a.mancude && !a.sat && a.elem == "C" && f.neighbors(i).iter().all(|&n| bond_ring_size(f, i, n).is_none_or(|k| k >= 8))
    };
    let left: Vec<usize> = (0..f.atoms.len()).filter(|&i| free(i)).collect();
    let [a, b] = left[..] else { return None };
    f.neighbors(a).contains(&b).then_some(a)
}
