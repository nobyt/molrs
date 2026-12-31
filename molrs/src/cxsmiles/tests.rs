use super::*;
use std::collections::HashMap;

fn parse(s: &str) -> CxSmiles {
    parse_cxsmiles(s).unwrap_or_else(|e| panic!("{s}: {e}"))
}

/// 書き出して読み戻すと同じ値になる。
fn round_trip(s: &str) -> CxSmiles {
    check(parse(s), s)
}

/// 仕様書にない書式を読み、書き出しは仕様どおりになる。
fn lenient(s: &str) -> CxSmiles {
    assert!(parse_cxsmiles(s).is_err(), "strict must reject {s}");
    let cx = parse_cxsmiles_lenient(s).unwrap_or_else(|e| panic!("{s}: {e}"));
    check(cx, s)
}

fn check(cx: CxSmiles, s: &str) -> CxSmiles {
    let text = cx.to_string();
    assert_eq!(parse(&text), cx, "{s} -> {text}");
    cx
}

/// 仕様書の例。文書の変換で崩れた SMILES (`br`, 消えた `*`) だけ直した。
#[test]
fn examples_of_the_specification() {
    for s in [
        "[Fe]", // 拡張部なし
        "c12c3c4c5c1[Fe]23451234c5c1c2c3c45 |C:4.5,0.6,1.7,2.8,3.9,7.12,6.10,9.16,10.18,8.14|",
        "CNC |atomprop:0.key1.value1:0.key2.value2:1.key3.value3|",
        "CCCC* |$;;;;pseudo_p$|",
        "*C(*)CC(*)CC(*)* |$;;Pol_p;;;Q_e;;;star_e;M_p$|",
        "*C(*)CC(*)CC(*)* |$Q_e;;AH_p;;;X_p;;;QH_p;XH_p$|",
        "CCC |LP:1,lp:0:1,2:2|",
        "CO(C)[H]N1C=CC=C1 |c:5,7,H:3.2|",
        "CCCC |Sg:gen:0,1,2:|",
        "CCCC |Sg:n:0,1,2:3-6:eu|",
        "*CC(*)C(*)N* |$star_e;;;star_e;;star_e;;star_e$,Sg:n:6,1,2,4::hh&#44;f:6,0,:4,2,|",
        "C1=CC=CC=C1 |c:0,2,4,(-4.62,1.05,;-3.29,.28,;-3.29,-1.27,;-4.62,-2.04,;-5.95,-1.27,;-5.95,.28,),Sg:mon:0,5,4,3,2,1:::::(d,s,-7.03,2.12,-2.21,2.12,-2.21,-3.11,-7.03,-3.11,)|",
        "CC(N)C=O |SgD:3,2,1,0:name:data:like:unit:t:(-1)|",
        "CC(N)C=O |Sg:gen:0::,Sg:mon:1,2,4,0,3::,SgH:1:0|",
        "C1CCCCC1 |SgD:0,1,2,3,4,5:f:34::::,Sg:mon:0,1,2,3,4,5::,SgH:1:0|",
        "C.C |SgD:1::::::,SgD:0,1::::::,SgD:0::::::,SgD:0::::::,Sg:gen:0::,Sg:gen:1::,Sg:gen:1::,SgH:5:6,6:0,2:4.3|",
        "C1O[*]CO[*]1 |$;;_R2;;;_R1$,RG:_R1={C},{N},_R2={C},{N}|",
        "Cl[*](Br)I |$;_R1;;$,RG:_R1={*CCCC(C*)CC* |$_AP3;;;;;;_AP2;;;_AP1$|},{*CCCN(C*)CC* |$_AP3;;;;;;_AP2;;;_AP1$|},LO:1:0.2.3|",
        "[*]C1CCCCC1[*] |$_R1;;;;;;;_R2$,RG:_R1={CCC},_R2={N},LOG={_R1:;;>0._R2:_R1;H;0,1}|",
        "C[C@H](N*)C(*)=O |$;;;_AP1;;_AP2;$|",
        "C[C@H](N)[C]=O |AP_1:2,AP_2:3|",
        "CCCCC |rb:1:2,2:*,4:2|",
        "CCCCCC |u:3,4,5|",
        "[H][C@]12CCC[C@@]([H])(CC(C)C1)C2(S)Cl |r,TLB:13:11:2.4.3:7.10.8,THB:12:11:2.4.3:7.10.8,9:8:11:2.4.3|",
    ] {
        round_trip(s);
    }
}

#[test]
fn reactions() {
    let cx = round_trip("CC.[Na+].[Cl-]>O.CO>C1CC1C.N |f:1.2,r:0,4,m:7:8,C:10.5,$;;;;;;;;;;R;$|");
    let r = cx.reaction.clone().unwrap();
    assert_eq!((r.reactants, r.agents, r.products), (0..4, 4..7, 7..12));
    // 生成物の環閉じ (7-9) は反応全体の結合番号 4、メチルは 5
    assert_eq!((cx.mol.bonds[4].a, cx.mol.bonds[4].b), (7, 9));
    assert_eq!((cx.mol.bonds[5].a, cx.mol.bonds[5].b), (9, 10));
    assert_eq!(cx.mol.neighbor_order[10], [5]);
    assert_eq!(cx.to_graph().unwrap().parser_to_graph.len(), 12);
    let cx = round_trip("C>>C");
    assert_eq!(cx.reaction.unwrap().agents, 1..1);
    for s in ["C>C", "C>>C>C", "C>>C |f:0.2|", "C>>C |r:2|"] {
        assert!(parse_cxsmiles(s).is_err(), "{s}");
    }
}

#[test]
fn escaping_follows_the_specification() {
    // 仕様書の「エスケープしない文字」の一覧
    let plain = "azAZ09><\"!@#%()[]./\\?-+*^_~= ";
    let mut cx = parse("C");
    cx.ext.atom_labels = vec![format!("{plain},:")];
    cx.ext.atom_values = vec!["$;|{}&'`α".into()];
    cx.ext.sgroups = vec![Sgroup::Data(DataSgroup {
        atoms: vec![0],
        name: format!("{plain}$"),
        data: ",;|{}:&'".into(),
        ..Default::default()
    })];
    assert_eq!(
        cx.to_string(),
        format!(
            "C |${plain},:$,$_AV:&#36;&#59;&#124;&#123;&#125;&#38;&#39;&#96;&#945;$,\
             SgD:0:{plain}$:&#44;&#59;&#124;&#123;&#125;&#58;&#38;&#39;::::|"
        )
    );
    assert_eq!(parse(&cx.to_string()), cx);
}

/// 拡張部つきの分子と、同じものを普通の SMILES で書いた分子の InChI が一致する。
fn same_graph(cx: &str, plain: &str) {
    let inchi = |g: &MoleculeGraph| crate::inchi::to_inchi(g).unwrap();
    let want = crate::graph::build_molecule_graph(plain).unwrap();
    assert_eq!(inchi(&parse(cx).to_graph().unwrap()), inchi(&want), "{cx}");
}

#[test]
fn graph_applies_the_extension() {
    // 水素結合は含めない。配位結合は `->` と同じ
    same_graph("CO(C)[H]N1C=CC=C1 |c:5,7,H:3.2|", "COC.[H]N1C=CC=C1");
    for (cx, plain) in [
        ("CN(C)(C)B(F)(F)F |C:1.3|", "CN(C)(C)->B(F)(F)F"),
        ("[Fe]NC |C:1.0|", "CN->[Fe]"),
        ("[Fe]NC |C:0.0|", "CN<-[Fe]"),
        // 書かれた次数にも、SMILES の矢印にもよらない
        ("N=[Fe] |C:0.0|", "N->[Fe]"),
        ("N->[Fe] |C:1.0|", "N<-[Fe]"),
        ("n1(ccccc1)[Fe] |C:0.6|", "[Fe]<-n1ccccc1"),
        ("C1CN[Cu]N1 |C:2.2,4.3|", "C1CN->[Cu]<-N1"),
    ] {
        let canonical = crate::canon::to_canonical_smiles;
        let want = canonical(&crate::graph::build_molecule_graph(plain).unwrap());
        assert_eq!(canonical(&parse(cx).to_graph().unwrap()), want, "{cx}");
        assert_eq!(canonical(&crate::graph::build_molecule_graph(&want).unwrap()), want);
    }
    // 配位結合に書かれた `/` は、もう 1 つの置換基の `\\` と同じ
    same_graph("[B]/N(OC)=C(/C)F |C:1.0|", "[B]<-N(/OC)=C(/C)F");
    same_graph("C/C(F)=N(/[Fe])O |C:3.3|", "C/C(F)=N(\\O)->[Fe]");
    // 波線は中心の立体を外す
    same_graph("C[C@H](O)F |w:1.0|", "CC(O)F");
    same_graph("C[C@H](O)F |wU:1.0|", "C[C@H](O)F");
    // 環内二重結合: 10 員環の 5=6
    same_graph("C1CCCCC=CCCC1 |t:5|", "C1CCCC/C=C/CCC1");
    same_graph("C1CCCCC=CCCC1 |c:5|", "C1CCCC/C=C\\CCC1");
    same_graph("C1CCCCC=CCCC1 |ctu:5|", "C1CCCCC=CCCC1");
    // 置換基のある側と共役ジエン。a1, a4 は番号の小さい隣接原子
    same_graph("C1CCCCC(F)=C(Cl)CCC1 |t:6|", "C1CCCC/C(F)=C(Cl)\\CCC1");
    same_graph("C1CCCCC=CC=CCC1 |t:5,c:7|", "C1CCCC/C=C/C=C\\CC1");
    same_graph("C1CCCCC=CC=CCC1 |c:5,t:7|", "C1CCCC/C=C\\C=C\\CC1");
    // 小さい環では何も変わらない
    same_graph("C1CC=CCC1 |c:2|", "C1CC=CCC1");
    // 立体を書き分けられない組は黙って誤らない
    assert!(parse("C1CCCC=CC=CC=CCC1 |t:4,8,ctu:6|").to_graph().is_err());
}

fn polymer(cx: &CxSmiles, i: usize) -> &PolymerSgroup {
    match &cx.ext.sgroups[i] {
        Sgroup::Polymer(g) => g,
        g => panic!("{g:?}"),
    }
}

#[test]
fn plain_smiles_and_name() {
    let cx = round_trip("CCO");
    assert!(cx.ext.is_empty() && cx.name.is_none());
    assert_eq!(cx.to_string(), "CCO");
    assert_eq!(
        round_trip("CCO ethyl alcohol").name.as_deref(),
        Some("ethyl alcohol")
    );
    let cx = round_trip("CCO |$;;OH$| ethanol");
    assert_eq!(cx.name.as_deref(), Some("ethanol"));
    assert_eq!(cx.atom_label(2), Some("OH"));
}

#[test]
fn labels() {
    let cx = round_trip("*CC* |$_R1;;a&#59;b&#36;;_AP2$,$_AV:;v;;$|");
    assert_eq!(cx.atom_label(2), Some("a;b$"));
    assert_eq!(cx.ext.atom_values, ["", "v", "", ""]);
    assert_eq!(LabelKind::of("_R1"), LabelKind::RGroup(1));
    assert_eq!(LabelKind::of("_AP2"), LabelKind::AttachmentPoint(Some(2)));
    assert_eq!(LabelKind::of("_AP"), LabelKind::AttachmentPoint(None));
    assert_eq!(LabelKind::of("AH_p"), LabelKind::Pseudo("AH"));
    assert_eq!(LabelKind::of("star_e"), LabelKind::Query("star"));
    assert_eq!(LabelKind::of("R1"), LabelKind::Alias("R1"));
    // 足りない分は空、余分は空なら許す
    assert_eq!(lenient("*CC |$R1$|").ext.atom_labels, ["R1", "", ""]);
    assert_eq!(lenient("*C |$R1;;$|").ext.atom_labels, ["R1", ""]);
    // 非 ASCII と、もとからある "&#" を保つ
    let mut cx = lenient("*C |$α;$|");
    assert_eq!(cx.to_string(), "*C |$&#945;;$|");
    cx.ext.atom_labels[1] = "&#65;".into();
    assert_eq!(parse(&cx.to_string()), cx);
}

#[test]
fn labels_follow_the_graph_order() {
    // 素の [H] はグラフで隣の原子にマージされる
    let cx = parse("[H]C(*)N |$;;R1;$|");
    let g = cx.to_graph().unwrap();
    let labels = cx.graph_labels(&g);
    let i = labels.iter().position(|l| *l == Some("R1")).unwrap();
    assert_eq!(g.atoms[i].symbol, "*");
    assert_eq!(labels.iter().flatten().count(), 1);
}

#[test]
fn coordinates() {
    let cx = lenient("CCO |(1.5,;)|");
    assert_eq!(cx.ext.coords[2], [0.0; 3]);
    let cx = round_trip("CCO |(1.5,-.25,;,,;3,4,5)|");
    assert_eq!(
        cx.ext.coords,
        [[1.5, -0.25, 0.0], [0.0; 3], [3.0, 4.0, 5.0]]
    );
}

#[test]
fn polymer_sgroups() {
    // 末尾の ':' の有無と省略欄
    for s in ["CCCC |Sg:n:1,2:3-6:eu|", "CCCC |Sg:n:1,2:3-6:eu:::|"] {
        let g = round_trip(s);
        let g = polymer(&g, 0);
        assert_eq!((g.kind, &g.atoms[..]), (PolymerKind::Sru, &[1, 2][..]));
        assert_eq!(
            (g.subscript.as_str(), g.superscript.as_str()),
            ("3-6", "eu")
        );
    }
    // 仕様書の例 (梯子型: 交差結合の末尾に ',' が付く)
    let cx = round_trip(
        "*CC(*)C(*)N* |$star_e;;;star_e;;star_e;;star_e$,Sg:n:6,1,2,4::hh&#44;f:6,0,:4,2,|",
    );
    let g = polymer(&cx, 0);
    assert_eq!(g.superscript, "hh,f");
    assert_eq!(
        (&g.head_bonds[..], &g.tail_bonds[..]),
        (&[6, 0][..], &[4, 2][..])
    );
    let cx = round_trip("CC |Sg:mon:0,1:::::(d,s,-7,2.5,,2,,-3,-7,-3,;s,r,1,2,3,4,5,6,7,8)|");
    let b = &polymer(&cx, 0).brackets;
    assert_eq!(
        (b.len(), b[0].double, b[0].style),
        (2, true, BracketStyle::Square)
    );
    assert_eq!(
        b[0].corners,
        [[-7.0, 2.5], [0.0, 2.0], [0.0, -3.0], [-7.0, -3.0]]
    );
    assert!(polymer(&parse("CC |Sg:gen:::::|"), 0).atoms.is_empty());
}

#[test]
fn polymer_sgroups_with_unescaped_commas_or_no_atoms() {
    let g = |s: &str| {
        let cx = lenient(s);
        let g = polymer(&cx, 0);
        (g.atoms.clone(), g.subscript.clone(), g.superscript.clone())
    };
    let ht = |atoms: &[usize], sub: &str| (atoms.to_vec(), sub.to_string(), "ht".to_string());
    assert_eq!(g("CCC |Sg:n:0,1:1,2:ht|"), ht(&[0, 1], "1,2"));
    assert_eq!(
        g("CCC |Sg:n:0,1:m = 1, 2:ht:::,m:0:1|"),
        ht(&[0, 1], "m = 1, 2")
    );
    assert_eq!(g("CCC |Sg:n:0:m,:ht:::,Sg:n:1:n:ht|"), ht(&[0], "m,"));
    assert_eq!(g("CCC |Sg:n:0:n,m:ht|"), ht(&[0], "n,m"));
    assert_eq!(g("CCC |Sg:n:n:ht:::|"), ht(&[], "n"));
    assert_eq!(g("CCC |Sg:n:1-n:ht:::|"), ht(&[], "1-n"));
    // 空の下付きの欄ごとの省略。`ht` は上付き、続きは交差結合
    let cx = lenient("CCC |Sg:n:1:ht:0:1:,Sg:n:0:ht:1,m:0:1,,|");
    let (a, b) = (polymer(&cx, 0), polymer(&cx, 1));
    assert_eq!((a.subscript.as_str(), a.superscript.as_str()), ("", "ht"));
    assert_eq!((&a.head_bonds[..], &a.tail_bonds[..]), (&[0][..], &[1][..]));
    assert_eq!(
        (b.superscript.as_str(), &b.head_bonds[..]),
        ("ht", &[1][..])
    );
    // 下付きの直後が次の項目
    let cx = round_trip("CCC |Sg:n:0:2,m:0:1.2,Sg:n:1:3,r,^1:2|");
    assert_eq!(
        (
            polymer(&cx, 0).subscript.as_str(),
            cx.ext.multicenters.len()
        ),
        ("2", 1)
    );
    assert_eq!(
        (polymer(&cx, 1).subscript.as_str(), cx.ext.radicals.len()),
        ("3", 1)
    );
}

#[test]
fn data_sgroups_and_hierarchy() {
    let cx = round_trip(
        "CC(N)C=O |SgD:3,2,1,0:name:a&#44;b:like:unit:t:(-1),Sg:mon:1,2,4,0,3::,SgH:1:0|",
    );
    let Sgroup::Data(d) = &cx.ext.sgroups[0] else {
        panic!()
    };
    assert_eq!((d.data.as_str(), d.unit.as_str()), ("a,b", "unit"));
    assert_eq!(d.coords.as_deref(), Some("-1"));
    assert_eq!(cx.ext.sgroup_hierarchy, [(1, vec![0])]);
    // SgH が先に来ても、SgD の原子欄がなくてもよい
    round_trip("CC |SgH:0:1,Sg:n:0,1:x:ht,Sg:n:1:n:ht|");
    let cx = lenient("CC |SgD:Text:m::::|");
    assert!(matches!(&cx.ext.sgroups[0], Sgroup::Data(d) if d.name == "Text" && d.data == "m"));
}

#[test]
fn index_features() {
    let cx =
        round_trip("CCC(C)C1CC1 |m:0:6.5.4,2:1.3,C:0.0,2.1,H:3.2,LP:1,lp:0:1,2:2,f:0,^1:0,3,^4:1|");
    assert_eq!(cx.ext.multicenters.len(), 2);
    assert_eq!(cx.ext.coordinate_bonds[1], AtomBond { atom: 2, bond: 1 });
    assert_eq!(cx.ext.lone_pairs, [(0, 1), (2, 2)]);
    assert_eq!(cx.ext.radicals[0].atoms, [0, 3]);
    let cx = round_trip("CNC |atomProp:0.key1.v&#58;1:0.key2.a.b:1.key3.value3|");
    assert_eq!(cx.ext.atom_props[0].value, "v:1");
    assert_eq!(cx.ext.atom_props[1].value, "a.b");
    let cx = round_trip("CC(C)CC(C)C |LN:1:1.5.0.2,4:1.2,LO:1:0.2.3|");
    assert_eq!(cx.ext.link_nodes[0].outer, Some((0, 2)));
    assert_eq!(cx.ext.link_nodes[1].outer, None);
}

#[test]
fn stereo_features() {
    let cx = round_trip("C[C@H](F)[C@H](Cl)[C@@H](O)N |r,a:1,o1:3,&2:5,wU:1.0,wD:3.2,w:5|");
    assert_eq!(cx.ext.relative_stereo, Some(RelativeStereo::Molecule));
    assert_eq!(cx.ext.stereo_groups[1].kind, StereoGroupKind::Or(1));
    assert_eq!(cx.ext.stereo_groups[2].kind, StereoGroupKind::And(2));
    assert_eq!(cx.ext.drawn_bonds[2].bond, None);
}

#[test]
fn r_groups() {
    let cx = round_trip("Cl*(Br)I |$;_R1;;$,RG:_R1={*CCCC(C*)CC* |$_AP3;;;;;;_AP2;;;_AP1$|},{N},_R2={C},LO:1:0.2.3|");
    assert_eq!(cx.ext.r_groups.len(), 2);
    assert_eq!(cx.ext.r_groups[0].members[0].atom_label(6), Some("_AP2"));
    assert_eq!(cx.ext.r_groups[0].members[1].smiles, "N");
    let cx = round_trip("*C* |$_R1;;_R2$,RG:_R1={CCC},_R2={N},LOG={_R1:;;>0._R2:_R1;H;0,1}|");
    assert_eq!(cx.ext.r_logic[1].then, "_R1");
    assert!(cx.ext.r_logic[1].rest_h);
    assert_eq!(cx.ext.r_logic[1].range, "0,1");
}

#[test]
fn parity_bicyclo_and_query_features() {
    let cx = round_trip("CCCC |@:1,2,@@:0,TEB:3:1:2.0:1.2,0:1:2:3,rb:1:*,s:2:3,u:0,1,AP_3:2|");
    assert_eq!(cx.ext.local_parities[1].atoms, [0]);
    assert!(cx.ext.local_parities[1].even && !cx.ext.local_parities[0].even);
    assert_eq!(cx.ext.bicyclo_stereo[0].bridges, [[2, 0], [1, 2]]);
    assert_eq!(cx.ext.bicyclo_stereo[1].side, BicycloSide::EitherBridge);
    assert_eq!(cx.ext.ring_bond_counts, [(1, QueryCount::AsDrawn)]);
    assert_eq!(cx.ext.substitution_counts, [(2, QueryCount::Exactly(3))]);
    assert_eq!(cx.ext.unsaturated_atoms, [0, 1]);
    assert_eq!(cx.ext.legacy_attachment_points, [(3, vec![2])]);
}

#[test]
fn errors() {
    for s in [
        "CC |$R1;$",         // 閉じの '|' なし
        "CC |$R1;|",         // 閉じの '$' なし
        "CC |$;;X$|",        // ラベルが原子数を超える
        "CC |m:0:2|",        // 原子番号が範囲外
        "CC |m:0|",          // 結合先なし
        "CC |C:0.1|",        // 結合番号が範囲外
        "CC |(1,2,;x,,)|",   // 数でない座標
        "CC |(,,;,,;1,1,)|", // 座標が原子数を超える
        "CC |SgH:0:1|",      // 存在しない Sgroup
        "CC |^9:0|",         // ラジカル種別
        "CC |c:0t:0|",       // 項目間の ',' なし
        "CC |RG:_R1={C|",    // 閉じの '}' なし
        "CC |foo|",          // 未知
        "CC |foo:1|",
        "CC ||",
        "CC |$R1;$,|", // 空の項目
        "CC |$R1;$,,m:0:1|",
        "CC |Sg:zz:0:n:ht|", // 型
        "CC |Sg:n:0:n:xx|",  // 接続様式
        "CC |c:0|",          // 二重結合でない
        "CCC |C:0.1|",       // 原子に付いていない結合
        "CC |AP_4:0|",
        "CC |s:0:x|",
        "CC |m:99999999999999999999999:0|",
    ] {
        assert!(parse_cxsmiles(s).is_err(), "expected error for {s:?}");
    }
}

#[test]
fn lenient_accepts_known_breakage() {
    let cx = lenient("*C |$R1;$,m:1:0");
    assert_eq!(cx.ext.multicenters[0].endpoints, [0]);
    lenient("*C |$R1;$,,,|");
    let cx = parse_cxsmiles_lenient("CC |foo:1,2|").unwrap();
    assert_eq!(cx.ext.unknown, ["foo:1,2"]);
    let cx = lenient("C=CC=C |c:0t:2|");
    assert_eq!(cx.ext.ring_double_bonds.len(), 2);
    // 二重結合でない番号は捨てる
    let cx = lenient("C=CC=C |c:0,1t:1|");
    assert_eq!(cx.ext.ring_double_bonds.len(), 1);
    assert_eq!(cx.ext.ring_double_bonds[0].bonds, [0]);
    assert!(parse_cxsmiles_lenient("CC |m:0:2").is_err());
}

#[test]
fn graph_reads_stereo_from_coordinates() {
    // 平面図のくさび: O が手前、F と C が左右、H は奥
    let xyz = "(-1,-.6,;,,;,1,;1,-.6,)";
    let flat = |wedge: &str| format!("CC(O)F |{xyz},{wedge}|");
    same_graph(&flat("wU:1.1"), "C[C@@H](O)F");
    same_graph(&flat("wD:1.1"), "C[C@H](O)F");
    // 座標が SMILES より優先される。くさびがなければ SMILES のまま
    same_graph(&format!("C[C@H](O)F |{xyz},wU:1.1|"), "C[C@@H](O)F");
    same_graph(&format!("C[C@H](O)F |{xyz}|"), "C[C@H](O)F");
    // T 字形は曖昧なので SMILES のまま
    let t = "(-1,,;,,;,1,;1,,)";
    same_graph(&format!("CC(O)F |{t},wU:1.1|"), "CC(O)F");
    same_graph(&format!("C[C@H](O)F |{t},wU:1.1|"), "C[C@H](O)F");
    // 立体座標は @ の付いた中心を決め直す
    let xyz = "(-1,-.6,-.3;,,;,1,.9;1,-.6,-.3)";
    same_graph(&format!("C[C@H](O)F |{xyz}|"), "C[C@@H](O)F");
    // 孤立電子対
    let xyz = "(-1,-.6,;,,;,1,;1,-.6,)";
    same_graph(&format!("CS(=O)F |{xyz},wU:1.1|"), "C[S@@](=O)F");
    // 二重結合
    let z = "(-1,1,;,,;1,,;2,1,)";
    same_graph(&format!("C/C=C/C |{z}|"), "C/C=C\\C");
    same_graph(&format!("CC=CC |{z}|"), "CC=CC");
    same_graph("C/C=C/C |w:1.0|", "CC=CC");
    // 隣の二重結合の立体は残る
    same_graph("C/C=C/C(/Cl)=C/C |w:1.0|", "CC=C/C(Cl)=C/C");
}

#[test]
fn cxsmarts() {
    let q = |s: &str| {
        let q = parse_cxsmarts(s).unwrap_or_else(|e| panic!("{s}: {e}"));
        assert_eq!(parse_cxsmarts(&q.to_string()).unwrap().ext, q.ext, "{s}");
        q
    };
    let n = |s: &str, target: &str| {
        let g = crate::graph::build_molecule_graph(target).unwrap();
        q(s).matches(&g).unwrap().len()
    };
    let cx = q("[#6;R]!@[$(C=O),N]~* |$;;R1$,s:0:*,rb:0:2| query");
    assert_eq!(
        (cx.pattern.atoms.len(), cx.name.as_deref()),
        (3, Some("query"))
    );
    // 水素を名指ししない限り明示 H には一致しない
    assert_eq!(n("*~C", "CO"), 1);
    assert_eq!(n("[H]C", "CO"), 3);
    // 置換数・環結合数・不飽和
    let t = "CC(C)c1ccc2ccccc2c1";
    assert_eq!(
        (n("C |s:0:1|", t), n("C |s:0:3|", t), n("CC |s:0:*|", t)),
        (2, 1, 2)
    );
    assert_eq!((n("[#6] |rb:0:3|", t), n("[#6] |rb:0:0|", t)), (2, 3));
    assert_eq!(
        n("[#6]1[#6][#6][#6][#6][#6]1 |rb:0:*,1:*,2:*,3:*|", t),
        2 * 2
    );
    assert_eq!(
        (n("[#6] |u:0|", "CC=CC#N"), n("[#7] |u:0|", "CC=CC#N")),
        (3, 1)
    );
    // MDL の上限値は「以上」
    assert_eq!(n("* |rb:0:4|", "C1CC12CC2"), 1);
    // 特殊原子
    let t = "[Na]OC(F)Cl";
    assert_eq!(
        (n("* |$X_p$|", t), n("* |$M_p$|", t), n("* |$Q_e$|", t)),
        (2, 1, 4)
    );
    assert_eq!(
        (
            n("*C |$XH_p;$|", t),
            n("*C |$AH_p;$|", t),
            n("*C |$star_e;$|", t)
        ),
        (3, 4, 3)
    );
    // 立体
    assert_eq!(n("N[C@@H](C)C=O", "C[C@H](N)C(=O)O"), 1);
    assert_eq!(n("N[C@H](C)C=O", "C[C@H](N)C(=O)O"), 0);
    // 反応は分子とは照合できない
    let cx = q("[C:1]=[O:2].[N:3]>>[C:1]-[N:3] |f:0.1|");
    assert_eq!(cx.reaction.as_ref().unwrap().products, 3..5);
    let g = crate::graph::build_molecule_graph("CC").unwrap();
    assert!(cx.matches(&g).is_err());
    assert!(q("O[H][#7] |H:1.0|").matches(&g).is_err());
    for s in ["C1>>C1", "C>C", "[C", "C |m:0:5|", "C-C |c:0|"] {
        assert!(parse_cxsmarts(s).is_err(), "{s}");
    }
}

fn hits(query: &str, target: &str) -> Vec<Vec<Option<usize>>> {
    let q = parse_cxsmarts(query).unwrap_or_else(|e| panic!("{query}: {e}"));
    let again = parse_cxsmarts(&q.to_string()).unwrap();
    assert_eq!(again.to_string(), q.to_string());
    let target = parse(target);
    let found = match target.reaction {
        None if q.ext.multicenters.is_empty() && q.ext.hydrogen_bonds.is_empty() => {
            q.matches(&target.to_graph().unwrap())
        }
        _ => q.matches_cxsmiles(&target),
    };
    found.unwrap_or_else(|e| panic!("{query}: {e}"))
}

/// Daylight の SMARTS 理論マニュアル 4.6 節の表。
#[test]
fn reaction_queries() {
    let mapped = "[CH3:7][CH3:8]>>[CH3:7][CH3:8]";
    for (query, target, n) in [
        ("C>>", "CC>>CN", 2),
        (">C>", "CC>>CN", 0),
        (">>C", "CC>>CN", 1),
        ("C", "CC>>CN", 3),
        ("C>>C", "CC>>CC", 4),
        ("C>>C", mapped, 4),
        ("[C:1]>>C", mapped, 4),
        ("[C:1]>>[C:1]", "CC>>CC", 0),
        ("[C:?1]>>[C:?1]", "CC>>CC", 4),
        ("[C:1]>>[C:1]", mapped, 2),
        ("[C:1]>>[C:2]", mapped, 4),
        ("[C:1][C:1]>>[C:1]", "[CH3:7][CH3:7]>>[CH3:7][CH3:7]", 4),
        ("[C:1][C:1]>>[C:1]", mapped, 4),
        ("[C:1][C:1]>>[C:1]", "[CH3:7][CH3:7]>>[CH3:7][CH3:8]", 2),
        // 試薬
        (">[Pd]>", "CC>[Pd].O>CN", 1),
        ("[Pd]>>", "CC>[Pd].O>CN", 0),
    ] {
        assert_eq!(hits(query, target).len(), n, "{query} / {target}");
    }
    // 分子内と分子間のエステル化
    let (inter, intra) = ("CC(=O)O.OCC>>CC(=O)OCC.O", "OCCCC(=O)O>>O=C1CCCO1.O");
    let yes = |q: &str, t: &str| !hits(q, t).is_empty();
    let product = ">>C(=O)OCC.O";
    for (q, a, b) in [
        ("C(=O)O.OCC", true, true),
        ("(C(=O)O).(OCC)", true, false),
        ("(C(=O)O.OCC)", false, true),
    ] {
        let q = format!("{q}{product}");
        assert_eq!((yes(&q, inter), yes(&q, intra)), (a, b), "{q}");
    }
}

#[test]
fn coordinate_bond_queries() {
    let n = |q: &str, t: &str| hits(q, t).len();
    // C: の原子は供与側
    let t = "[Fe](OC)(NC)Cl |C:1.0,3.2|";
    assert_eq!(n("[Fe]* |C:1.0|", t), 2);
    assert_eq!(n("[Fe]O |C:1.0|", t), 1);
    assert_eq!(n("[Fe]Cl |C:1.0|", t), 0);
    assert_eq!(n("[Fe]O |C:0.0|", t), 0);
    assert_eq!(n("[Fe](O)N |C:1.0,2.1|", t), 1);
    // `->` と `C:` は同じ結合の 2 通りの書き方
    for t in [t, "[Fe](<-OC)(<-NC)Cl", "[Fe](OC)(<-NC)Cl |C:1.0|"] {
        for q in ["[#26](<-O)<-N", "[Fe](O)N |C:1.0,2.1|", "N->[#26]O |C:2.1|"] {
            assert_eq!(n(q, t), 1, "{q} {t}");
        }
        assert_eq!((n("[#26]->O", t), n("[#26]-,=O", t), n("[#26]~*", t)), (0, 0, 3));
    }
    // 普通の結合と配位結合は区別する
    assert_eq!((n("[Fe]Cl", t), n("[Fe]O", t)), (1, 0));
    // 水素結合
    let t = "CO(C)[H]N1C=CC=C1 |H:3.2|";
    assert_eq!((n("O[H][#7] |H:1.0|", t), n("O[H][#7] |H:1.1|", t)), (1, 0));
    // 可変部分と一緒に使う
    let t = "[Fe](OC)(NC)Cl |C:1.0,3.2|";
    let q = "[Fe]* |$;_R1$,C:1.0,RG:_R1={O},{Cl}|";
    assert_eq!((n(q, t), n(q, "[Fe](O)Cl")), (1, 0));
    let q = "[Fe]* |$;_R1$,RG:_R1={*N |$_AP1;$|},{*Cl |$_AP1;$|}|";
    assert_eq!(n(q, t), 1);
    assert_eq!(n("[Fe]NCO |C:1.0,LN:2:1.2|", "[Fe]NCCO |C:1.0|"), 1);
    // ハプト配位は候補の原子の集合まで同じでなければならない
    let t = "[Fe]*.C1=CC=CC1 |m:1:2.3.4.5,C:1.0|";
    let q = |ends: &str| n(&format!("[Fe]*.C1=CC=CC1 |m:1:{ends},C:1.0|"), t);
    assert_eq!((q("2.3.4.5"), q("2.3"), q("2.3.4.6")), (2, 0, 0));
    assert_eq!(
        n("[Fe]*.C1=CC=CC1 |m:1:2.3.4.5,C:1.0|", "[Fe].C1=CC=CC1"),
        0
    );
    // フェロセンの骨格 (飽和環で書いたもの) は自分自身に一致する
    let t = "C12C3C4C5C1[Fe]23451234C5C1C2C3C45 |C:4.5,0.6,1.7,2.8,3.9,7.12,6.10,9.16,10.18,8.14|";
    assert!(n(t, t) > 0);
}

#[test]
fn dative_bonds() {
    // `->` の `>` は反応の区切りではない
    let cx = round_trip("CN->[Fe]>>CN.[Fe] |f:1.2|");
    let r = cx.reaction.as_ref().unwrap();
    assert_eq!((r.reactants.clone(), r.products.clone()), (0..3, 3..6));
    assert!(round_trip("[Fe]<-NC |$R1;;$|").reaction.is_none());
    assert_eq!(parse("N->[Fe] name").name.as_deref(), Some("name"));
    let q: CxSmarts = "[N:1]->[#26]>>[N:1]".parse().unwrap();
    assert!(q.reaction.is_some());
    assert_eq!(hits("[N:1]->[#26]>>[N:1]", "[NH3:1]->[Fe]>>[NH3:1]").len(), 1);
    assert_eq!(hits("[N:1]->[#26]>>[N:1]", "[NH2:1][Fe]>>[NH3:1]").len(), 0);

    // 展開しても向きは変わらない
    expands_to("*CN->[Fe] |$_R1;;;$,RG:_R1={*F |$_AP1;$|}|", &["FCN->[Fe]"]);
    expands_to("[Fe](<-N*) |$;;_R1$,RG:_R1={*F |$_AP1;$|}|", &["FN->[Fe]"]);
    // 反応は、書かれた配位結合を作り、残りを引き継ぐ
    reacts_to("[N:1].[Fe:2]>>[N:1]->[Fe:2]", &["CCN", "[Fe]"], &["CCN->[Fe]"]);
    reacts_to("[C:1]Cl>>[C:1]Br", &["ClCCN->[Fe]"], &["BrCCN->[Fe]"]);
    reacts_to("[C:1]Cl>>[C:1]Br", &["[Fe]<-NCCCl"], &["BrCCN->[Fe]"]);
}

#[test]
fn spaces_inside_reactions() {
    for s in [
        "CBr.CO >> CC",
        "CBr . CO>>CC",
        "CBr.CO > [Pd] > CC |$A;;;;;;$| name",
    ] {
        assert!(
            parse_cxsmiles(s).is_err() && parse_cxsmarts(s).is_err(),
            "{s}"
        );
        let joined: String = s.split(" |").next().unwrap().split(' ').collect();
        assert_eq!(parse_cxsmiles_lenient(s).unwrap().smiles, joined);
        assert_eq!(parse_cxsmarts_lenient(s).unwrap().smarts, joined);
    }
    // 名前は骨格に含めない
    for (s, name) in [
        ("CC >5 mg", ">5 mg"),
        ("CC>>CO a>b", "a>b"),
        ("CC .x", ".x"),
    ] {
        assert_eq!(
            parse_cxsmiles_lenient(s).unwrap().name.as_deref(),
            Some(name)
        );
    }
}

#[test]
fn variable_queries() {
    let n = |q: &str, t: &str| hits(q, t).len();
    // RG: のメンバーは SMARTS。`_Rn` は結合した原子を指す
    let q = "c-* |$;_R1$,RG:_R1={[F,Cl]},{*-C(=O)[OH] |$_AP1;;;$|}|";
    assert_eq!(n(q, "Fc1ccc(Cl)cc1Br"), 2);
    assert_eq!(hits(q, "OC(=O)c1ccccc1"), [[Some(3), Some(1)]]);
    assert_eq!(n(q, "COC(=O)c1ccccc1"), 0);
    // メンバーの再帰 SMARTS は本体のものと混ざらない
    let q = "[$(C=O)]-* |$;_R1$,RG:_R1={[$(NC)]},{[$(O[CX4]C)]}|";
    assert_eq!(
        (n(q, "CC(=O)NC"), n(q, "CC(=O)OCC"), n(q, "CC(=O)OC")),
        (1, 1, 0)
    );
    // 2 つの基は別の原子に一致しなければならない
    let q = "*C* |$_R1;;_R1$,RG:_R1={F}|";
    assert_eq!((n(q, "FCF"), n(q, "FCCl")), (2, 0));
    // 2 価の基
    let q = "[#6]*[#6] |$;_R1;$,RG:_R1={*OS* |$_AP1;;;_AP2$|},LO:1:2.0|";
    assert_eq!(hits(q, "CSOCC"), [[Some(0), Some(2), Some(3)]]);
    // LOG: 0 か 1 個。restH なら空いた位置は H だけ
    let q = "*C* |$_R1;;_R1$,RG:_R1={F},LOG={_R1:;H;0,1}|";
    assert_eq!((n(q, "CF"), n(q, "ClCF"), n(q, "C")), (2, 0, 1));
    let q = "*C* |$_R1;;_R1$,RG:_R1={F},LOG={_R1:;;1}|";
    assert_eq!(n(q, "ClCF"), 2);
    // m: 仮想原子は選ばれた候補を指す
    let q = "[n]1ccccc1.*Cl |m:6:1.2|";
    assert_eq!(n(q, "Clc1ccccn1"), 1);
    assert_eq!(n(q, "Clc1ccncc1"), 0);
    let m = &hits(q, "Clc1cccnc1")[0];
    assert_eq!((m[6], m[7]), (Some(1), Some(0)));
    // 置換基が多くても展開で膨らまない
    let each = |k: usize| format!("{}:0.1.2.3.4.5", 7 + 2 * k);
    let ends: Vec<String> = (0..6).map(each).collect();
    let q = format!("c1ccccc1{} |m:{}|", ".F*".repeat(6), ends.join(","));
    assert_eq!(n(&q, "Fc1c(F)c(F)c(F)c(F)c1F"), 12 * 720);
    assert_eq!(n(&q, "Fc1c(F)c(F)c(F)c(F)c1Cl"), 0);
    // 候補の条件が置換基で変わる場合
    let q = "[C@H](F)(Cl)Br.*C |m:4:0|";
    let (r, s) = ("[C@](C)(F)(Cl)Br", "[C@@](C)(F)(Cl)Br");
    assert_eq!((n(q, r), n(q, s)), (0, 0)); // `H` の条件は残る
    // `m:` は本体だけの一致 (期待値は RDKit) を絞るだけで、向きを変えない
    for q in ["[C@](F)(Cl)Br", "[C@](F)(Cl)Br.*C |m:4:0|"] {
        assert_eq!((n(q, r), n(q, s)), (0, 1), "{q}");
    }
    let q = "CC.*O |m:2:0.1,s:0:*|";
    assert_eq!((n(q, "CCO"), n(q, "OCCO")), (2, 2));
    // LN: と数字の Sg:n
    let ln = "NCO |LN:1:1.3|";
    let sg = "NCO |Sg:n:1:1-3:ht|";
    for q in [ln, sg] {
        let count = |t: &str| n(q, t);
        assert_eq!((count("NCO"), count("NCCCO"), count("NCCCCO")), (1, 1, 0));
    }
    // 立体は `_Rn` の位置を挟んでも保たれる
    let q = "F[C@H](*)Cl |$;;_R1;$,RG:_R1={Br},{I}|";
    assert_eq!((n(q, "F[C@H](I)Cl"), n(q, "F[C@@H](I)Cl")), (1, 0));
    let q = "F/C=C/* |$;;;_R1$,RG:_R1={Br}|";
    assert_eq!(
        (n(q, "F/C=C/Br"), n(q, "F/C=C\\Br"), n(q, "FC=CBr")),
        (1, 0, 0)
    );
    let q = "F/C=*/Cl |$;;_R1;$,RG:_R1={C},{N}|";
    assert_eq!((n(q, "F/C=C/Cl"), n(q, "F/C=C\\Cl")), (1, 0));
    // 特殊原子のラベルや置換数はメンバーにも効く
    let q = "C* |$;_R1$,RG:_R1={*N |$_AP1;$,s:1:1|}|";
    assert_eq!((n(q, "CN"), n(q, "CNC")), (1, 0));
}

fn expand(s: &str, options: &ExpandOptions) -> Vec<CxSmiles> {
    let cx = parse_cxsmiles(s).unwrap_or_else(|e| panic!("{s}: {e}"));
    let out = cx.expand(options).unwrap_or_else(|e| panic!("{s}: {e}"));
    for x in &out {
        round_trip(&x.to_string());
    }
    out
}

/// 展開結果が、並べた分子と (重複と順序を除いて) 一致する。
fn expands_to(s: &str, want: &[&str]) {
    let key = |g: &MoleculeGraph| match crate::inchi::to_inchi(g) {
        Ok(s) => s,
        Err(_) => crate::canon::to_canonical_smiles(g),
    };
    let set = |v: Vec<String>| v.into_iter().collect::<std::collections::BTreeSet<_>>();
    let got = expand(s, &ExpandOptions::default());
    let got = set(got.iter().map(|x| key(&x.to_graph().unwrap())).collect());
    let plain = |w: &&str| key(&crate::graph::build_molecule_graph(w).unwrap());
    assert_eq!(got, set(want.iter().map(plain).collect()), "{s}");
}

#[test]
fn expand_r_groups() {
    expands_to("OC* |$;;_R1$,RG:_R1={F},{Cl}|", &["OCF", "OCCl"]);
    // 同じ R1 は別々に選ぶ
    expands_to(
        "*O* |$_R1;;_R1$,RG:_R1={C* |$;_AP1$|},{CC* |$;;_AP1$|}|",
        &["COC", "CCOC", "CCOCC"],
    );
    // 2 価の基と結合点の順。LO: があればそれに従う
    let two = "F*Cl |$;_R1;$,RG:_R1={*CO* |$_AP1;;;_AP2$|}";
    expands_to(&format!("{two}|"), &["FCOCl"]);
    expands_to(&format!("{two},LO:1:2.0|"), &["ClCOF"]);
    // 入れ子の定義
    expands_to(
        "C* |$;_R1$,RG:_R1={*O* |$_AP1;;_R2$|},_R2={F},{Br}|",
        &["COF", "COBr"],
    );
    // 立体: 中心がつながっても向きが保たれる
    expands_to("F[C@H](*)Cl |$;;_R1;$,RG:_R1={Br}|", &["F[C@H](Br)Cl"]);
    expands_to(
        "C* |$;_R1$,RG:_R1={[C@@H](*)(F)Cl |$;_AP1;;$|}|",
        &["[C@@H](C)(F)Cl"],
    );
    expands_to(
        "F/C=C/* |$;;;_R1$,RG:_R1={*/C=C\\Cl |$_AP1;;;$|}|",
        &["F/C=C/C=C\\Cl"],
    );
    // 二重結合の端そのものが置き換わる
    expands_to(
        "F/C=*/Cl |$;;_R1;$,RG:_R1={C},{N}|",
        &["F/C=C/Cl", "F/C=N/Cl"],
    );
    expands_to(
        "F/C=*/Cl |$;;_R1;$,RG:_R1={*CC* |$_AP1;;;_AP2$|}|",
        &["FC=CCCl"],
    );
    // LOG: 1 か所か 2 か所を埋め、残りは H
    expands_to(
        "*CO* |$_R1;;;_R1$,RG:_R1={F},LOG={_R1:;H;>0}|",
        &["FCO", "COF", "FCOF"],
    );
    // R1 があれば R2 も必要
    expands_to(
        "*CO* |$_R1;;;_R2$,RG:_R1={F},_R2={Cl},LOG={_R1:_R2;H;0,1._R2:;H;0,1}|",
        &["CO", "COCl", "FCOCl"],
    );
    let options = ExpandOptions::default();
    for s in [
        "C*C |$;_R1;$,RG:_R1={*F |$_AP1;$|}|",    // 結合点が足りない
        "C* |$;_R1$,RG:_R1={*O* |$_AP1;;_R1$|}|", // 自分自身を含む
    ] {
        assert!(parse(s).expand(&options).is_err(), "{s}");
    }
    // 配位結合の供与側が置き換わる
    let out = expand("[Fe]* |$;_R1$,C:1.0,RG:_R1={O},{*N |$_AP1;$|}|", &options);
    let text: Vec<String> = out.iter().map(|x| x.to_string()).collect();
    assert_eq!(text, ["[Fe]O |C:1.0|", "[Fe]N |C:1.0|"]);
    // 定義のない基は残る
    let out = expand("C* |$;_R2$,RG:_R1={F}|", &options);
    assert_eq!(out[0].ext.atom_labels, ["", "_R2"]);
}

#[test]
fn expand_reactions() {
    let options = ExpandOptions::default();
    let texts =
        |s: &str| -> Vec<String> { expand(s, &options).iter().map(|x| x.to_string()).collect() };
    // 書き順によらない比較: 原子マップは同位体に置き換えて正準 SMILES に残す
    let same = |got: Vec<String>, want: &[&str]| {
        let key = |s: &str| -> Vec<Vec<String>> {
            let side = |s: &str| {
                let mut v: Vec<String> = s
                    .split('.')
                    .filter(|f| !f.is_empty())
                    .map(|f| {
                        let mut mol = crate::smiles::parse_smiles(f).unwrap();
                        for a in &mut mol.atoms {
                            a.isotope = a.atom_class.map(|c| c as _).or(a.isotope);
                        }
                        let cx = CxSmiles {
                            smiles: String::new(),
                            mol,
                            reaction: None,
                            ext: CxExtension::default(),
                            name: None,
                        };
                        crate::canon::to_canonical_smiles(&cx.to_graph().unwrap())
                    })
                    .collect();
                v.sort();
                v
            };
            s.split(" |").next().unwrap().split('>').map(side).collect()
        };
        let got_keys: Vec<_> = got.iter().map(|s| key(s)).collect();
        let want_keys: Vec<_> = want.iter().map(|s| key(s)).collect();
        assert_eq!(got_keys, want_keys, "{got:?}");
    };
    let fails = |s: &str| parse_cxsmiles(s).unwrap().expand(&options).is_err();
    // 左右の同じ `_R1` は同じ基、違うラベルは別々
    same(
        texts("*Br.*O>[Na]>*O* |$_R1;;_R2;;;_R1;;_R2$,RG:_R1={C},{N},_R2={F},{Cl}|"),
        &[
            "CBr.FO>[Na]>COF",
            "CBr.ClO>[Na]>COCl",
            "NBr.FO>[Na]>NOF",
            "NBr.ClO>[Na]>NOCl",
        ],
    );
    // メンバーの中の可変部分も左右でそろう。マップ番号は結合点の相手に移る
    same(
        texts("[*:1]Br>>[*:1]I |$_R1;;_R1;$,RG:_R1={*CO |$_AP1;;$,Sg:n:1:1-2:ht|}|"),
        &["[CH2:1](O)Br>>[CH2:1](O)I", "[CH2:1](CO)Br>>[CH2:1](CO)I"],
    );
    // f: の番号は断片が減っても合わせ直す
    let q = "C*.O.[Na+].[Cl-]>>N* |$;_R1;;;;;_R1$,f:2.3,RG:_R1={F}|";
    same(texts(q), &["CF.O.[Na+].[Cl-]>>NF"]);
    assert!(texts(q)[0].ends_with("|f:2.3|"));
    let q = "*C.C1CC1.[Na+].[Cl-]>>O |m:0:2.3.4,f:2.3|";
    assert_eq!(texts(q).len(), 3);
    assert!(texts(q).iter().all(|x| x.ends_with("|f:1.2|")));
    // m: は原子マップで対にする
    let q = "[cH:1]1[cH:2]cccn1.*[F:9]>>[cH:2]1[cH:1]nccc1.*[F:9] |m:6:0.1,14:8.9|";
    let out = texts(q);
    assert_eq!(out.len(), 2, "{out:?}");
    for x in &out {
        let (left, right) = x.split_once(">>").unwrap();
        let plain = |s: &str| {
            let g = crate::graph::build_molecule_graph(s).unwrap();
            crate::inchi::to_inchi(&g).unwrap()
        };
        assert_eq!(plain(left), plain(right), "{x}");
    }
    assert!(fails("c1ccccn1.*F>>c1ccccn1.*F |m:6:0.1,14:8.9|"));
    // 2 個付くとき、番号を持つ元の置換基は両辺で同じ位置に入る
    let q = "[cH:1]1[cH:2]cccn1.*[F:9]>>[cH:2]1[cH:1]nccc1.*[F:9] |m:6:0.1,14:8.9,Sg:n:7:2:ht,Sg:n:15:2:ht|";
    let want = "[c:1]1([F:9])[c:2](F)cccn1>>[c:2]1(F)[c:1]([F:9])nccc1";
    same(texts(q), &[want]);
    // 回数も同じ
    let q = "C[CH2:1]O>>C[CH2:1]N |Sg:n:1:1-2:ht:::,Sg:n:4:1-2:ht:::|";
    // (増えた単位はマップ番号を持たない)
    same(
        texts(q),
        &["C[CH2:1]O>>C[CH2:1]N", "C[CH2:1]CO>>C[CH2:1]CN"],
    );
    assert!(fails("CCO>>CCN |Sg:n:1:1-2:ht:::,Sg:n:4:1-2:ht:::|"));
    assert_eq!(texts("C[CH2:1]O>>C[CH2:1]N |LN:1:1.3,4:1.3|").len(), 3);
    assert_eq!(texts("CCO>>CCN |LN:1:1.3|").len(), 3);
    // LOG: どの辺でも H になるか、どの辺でも埋まる
    let q = "C*>>N* |$;_R1;;_R1$,RG:_R1={F},LOG={_R1:;H;0-1}|";
    assert_eq!(texts(q), ["CF>>NF", "C>>N"]);
    assert!(fails(
        "*C*>>N* |$_R1;;_R1;;_R1$,RG:_R1={F},LOG={_R1:;H;0-1}|"
    ));
}

#[test]
fn expand_positions() {
    // 置換できる位置だけに付く
    expands_to(
        "CC1=CN=CC=C1.*Cl |m:7:1.2.3.4.5.6|",
        &[
            "CC1=C(Cl)N=CC=C1",
            "CC1=CN=C(Cl)C=C1",
            "CC1=CN=CC(Cl)=C1",
            "CC1=CN=CC=C1Cl",
        ],
    );
    expands_to(
        "c1cc[nH]c1.*F |m:5:0.1.2.3.4|",
        &["c1cc[nH]c1F", "c1c(F)c[nH]c1", "c1ccn(F)c1"],
    );
    // 置換基の数
    expands_to(
        "C1=CC=CC=C1.*F |m:6:0.1.2.3.4.5,Sg:n:7:0-2:ht|",
        &[
            "c1ccccc1",
            "Fc1ccccc1",
            "Fc1ccccc1F",
            "Fc1cccc(F)c1",
            "Fc1ccc(F)cc1",
        ],
    );
    // キラル中心の H を置き換えても向きが保たれる
    expands_to("F[C@H](Cl)Br.*C |m:4:1|", &["F[C@](C)(Cl)Br"]);
    // 何の原子か分からない環原子にも付く
    expands_to("*1CC1.*F |m:3:0|", &["F*1CC1"]);
    // 両端とも可変の架橋は、環の 2 つの原子を結ぶ
    expands_to("C1CCC1.** |m:4:0.1.2.3,5:0.1.2.3|", &["C12CC1C2"]);
    // ハプト配位の m: は、候補すべてへの配位結合になる
    let out = expand(
        "[Fe]*.C1=CC=CC1 |m:1:2.3.4.5.6,C:1.0|",
        &ExpandOptions::default(),
    );
    assert_eq!(
        (
            out.len(),
            out[0].ext.multicenters.len(),
            out[0].ext.coordinate_bonds.len()
        ),
        (1, 0, 5)
    );
    // 水素結合の m: も同じ
    let out = expand(
        "O*.C1=CC=CC1 |m:1:2.3.4.5.6,H:1.0|",
        &ExpandOptions::default(),
    );
    assert_eq!((out.len(), out[0].ext.hydrogen_bonds.len()), (1, 5));
    assert!(parse("CC(C)(C)C.*F |m:5:1|")
        .expand(&ExpandOptions::default())
        .is_err());
}

#[test]
fn expand_repeats() {
    expands_to("CCO |Sg:n:1:0-2:ht|", &["CO", "CCO", "CCCO"]);
    expands_to("NCOF |Sg:n:1,2:1&#44;3:ht|", &["NCOF", "NCOCOCOF"]);
    expands_to("NCOF |Sg:n:1,2:3:hh|", &["NCOOCCOF"]);
    // 枝と環を含む単位、立体
    expands_to(
        "CN[C@@H](C)C(=O)O |Sg:n:1,2,3,4,5:2:ht|",
        &["CN[C@@H](C)C(=O)N[C@@H](C)C(=O)O"],
    );
    expands_to("FC(C)(Br)Cl |Sg:n:1,2,3:2:ht|", &["FC(C)(Br)C(C)(Br)Cl"]);
    expands_to(
        "F[C@](C)(Br)Cl |Sg:n:1,2,3:3:ht|",
        &["F[C@](C)(Br)[C@](C)(Br)[C@](C)(Br)Cl"],
    );
    expands_to("F/C=C/Cl |Sg:n:1,2:2:ht|", &["F/C=C/C=C/Cl"]);
    // 入れ子
    expands_to("FCOCl |Sg:n:1:2:ht,Sg:n:1,2:2:ht|", &["FCCOCCOCl"]);
    // 梯子型: head と tail の欄が交差結合を対にする
    let ladder = "*C1C(*)C(*)N1*";
    expands_to(
        &format!("{ladder} |Sg:n:1,2,4,6:2:ht:0,7:2,4:|"),
        &["*C1C2C(N1*)N1C(*)C(*)C12"],
    );
    // `f` はつなぐたびに 2 本の鎖を入れ替える
    expands_to(
        &format!("{ladder} |Sg:n:1,2,4,6:2:ht&#44;f:0,7:2,4:|"),
        &["*C1C2C(N1*)C1C(*)C(*)N12"],
    );
    expands_to(
        &format!("{ladder} |Sg:n:1,2,4,6:2:hh:0,7:2,4:|"),
        &["*C1C2C(N1*)C1C2C(*)N1*"],
    );
    // 0 回なら入口と出口の外側どうしをつなぐ
    expands_to(
        &format!("{ladder} |Sg:n:1,2,4,6:0:ht:0,7:2,4:|"),
        &["**.**"],
    );
    // つなぎ方が決まらないものは残る
    let out = expand(
        &format!("{ladder} |Sg:n:1,2,4,6:2:eu:0,7:2,4:|"),
        &ExpandOptions::default(),
    );
    assert_eq!((out.len(), out[0].ext.sgroups.len()), (1, 1));
    let out = expand(
        &format!("{ladder} |Sg:n:1,2,4,6:2:ht|"),
        &ExpandOptions::default(),
    );
    assert_eq!((out.len(), out[0].ext.sgroups.len()), (1, 1));
    // リンクノード (枝ごと)
    expands_to(
        "CCOC(F)CC |LN:3:1.3.2.5|",
        &["CCOC(F)CC", "CCOC(F)C(F)CC", "CCOC(F)C(F)C(F)CC"],
    );
    expands_to("C1CCO1 |LN:1:1.2|", &["C1CCO1", "C1CCCO1"]);
    // 記号の回数は値を渡したときだけ展開し、同じ記号には同じ値が入る
    let s = "FCOCCl |Sg:n:1:n:ht,Sg:n:3:n:ht|";
    let out = expand(s, &ExpandOptions::default());
    assert_eq!((out.len(), out[0].ext.sgroups.len()), (1, 2));
    let counts = [("n".to_string(), vec![1, 2])].into();
    let options = ExpandOptions {
        counts,
        ..Default::default()
    };
    let sizes: Vec<usize> = expand(s, &options)
        .iter()
        .map(|x| x.mol.atoms.len())
        .collect();
    assert_eq!(sizes, [5, 7]);
    let options = ExpandOptions {
        max_results: 3,
        ..Default::default()
    };
    assert!(parse("CCO |Sg:n:1:1-9:ht|").expand(&options).is_err());
}

#[test]
fn expand_stereo_groups() {
    let s = "C[C@H](F)[C@H](Cl)[C@@H](O)N |a:1,o1:3,&2:5|";
    let out = expand(s, &ExpandOptions::default());
    assert_eq!((out.len(), out[0].ext.stereo_groups.len()), (1, 3));
    let options = ExpandOptions {
        stereo: true,
        ..Default::default()
    };
    let out = expand(s, &options);
    let inchi = |x: &CxSmiles| crate::inchi::to_inchi(&x.to_graph().unwrap()).unwrap();
    let distinct: std::collections::HashSet<String> = out.iter().map(inchi).collect();
    assert_eq!((out.len(), distinct.len()), (4, 4));
    // 1 つの基の中心はまとめて反転する
    let out = expand("C[C@H](F)[C@H](Cl)O |&1:1,3|", &options);
    assert_eq!(out.len(), 2);
    same_graph(&out[1].to_string(), "C[C@@H](F)[C@@H](Cl)O");
}

/// 反応クエリを当てはめ、一致ごとの生成物を正規 SMILES で返す。
fn products(query: &str, molecules: &[&str]) -> Vec<String> {
    let q: CxSmarts = query.parse().expect("query");
    let mols: Vec<CxSmiles> = molecules.iter().map(|m| parse(m)).collect();
    let refs: Vec<&CxSmiles> = mols.iter().collect();
    let canonical = |x: &CxSmiles| {
        let g = x.to_graph().expect("the product is a molecule");
        crate::canon::to_canonical_smiles(&g)
    };
    let sets = q.run(&refs).expect("the reaction runs");
    let line = |set: &Vec<CxSmiles>| {
        let mut parts: Vec<String> = set.iter().map(canonical).collect();
        parts.sort();
        parts.join(".")
    };
    sets.iter().map(line).collect()
}

fn reacts_to(query: &str, molecules: &[&str], want: &[&str]) {
    // 期待値も同じ正規形に直してから比べる
    let canonical = |s: &&str| {
        let parts: Vec<&str> = s.split('.').collect();
        let mut parts: Vec<String> = parts
            .iter()
            .map(|p| crate::canon::to_canonical_smiles(&parse(p).to_graph().expect("molecule")))
            .collect();
        parts.sort();
        parts.join(".")
    };
    let want: Vec<String> = want.iter().map(canonical).collect();
    assert_eq!(products(query, molecules), want, "{query}");
}

#[test]
fn reaction_products() {
    // マップのある原子は反応物を引き継ぎ、一致しなかった側も付いてくる
    reacts_to("[C:1][OH:2]>>[C:1][NH2:2]", &["CCO"], &["CCN"]);
    reacts_to(
        "[C:1](=[O:2])[OH]>>[C:1](=[O:2])Cl",
        &["CC(=O)O"],
        &["CC(=O)Cl"],
    );
    // 成分ごとに 1 分子を渡す。生成物の成分は `.` でつなぐ
    reacts_to(
        "[C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6]>>[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1",
        &["C=C", "C=CC=C"],
        &["C1=CCCCC1"; 4],
    );
    reacts_to(
        "[N:1][C:2]=[O:3]>>[N:1].[C:2](=[O:3])O",
        &["CNC(=O)c1ccccc1"],
        &["CN.O=C(O)c1ccccc1"],
    );
    // 芳香環はそのまま、電荷が変われば H 数は数え直す
    reacts_to("[c:1][Br:2]>>[c:1][OH]", &["Brc1ccccc1C"], &["Cc1ccccc1O"]);
    reacts_to("[N:1]>>[N+:1]", &["CN"], &["C[NH3+]"]);
    // 立体は、周りが変わらない原子と結合では残る
    reacts_to("[C:1]=[O:2]>>[C:1]=[S:2]", &["C/C=C/C=O"], &["C/C=C/C=S"]);
    reacts_to(
        "[C:1][OH:2]>>[C:1][NH2:2]",
        &["O[C@@H](F)CCO"],
        &["N[C@@H](F)CCO", "NCC[C@@H](O)F"],
    );
    // 反応物のクエリにあって生成物のクエリにない結合は切れる。クエリになかった
    // 原子どうしの結合 (環の閉じなど) は残る
    reacts_to(
        "[CH3:1][c:2]>>[CH3:1]O[c:2]",
        &["Cc1ccccc1"],
        &["COc1ccccc1"],
    );
    reacts_to(
        "[N:1][CH2:2][CH2:3][C:4]=[C:5]>>[N:1][CH:2]=[CH:3][C:4]=[C:5]",
        &["C1=CCCN1"],
        &["c1cc[nH]c1"],
    );
    // 反応でないクエリ、成分の数が合わない呼び出し、可変部分はエラー
    let q: CxSmarts = "[C:1][OH:2]".parse().unwrap();
    assert!(q.run(&[&parse("CCO")]).is_err());
    let q: CxSmarts = "[C:1][OH:2]>>[C:1]Cl".parse().unwrap();
    assert!(q.run(&[&parse("CCO"), &parse("CCO")]).is_err());
    let q: CxSmarts = parse_cxsmarts("[C:1]*>>[C:1]O |m:1:0|").unwrap();
    assert!(q.run(&[&parse("CCO")]).is_err());
}

#[test]
fn matcher_agrees_with_matches_cxsmiles() {
    let targets = ["CC(O)c1ccccc1", "F[C@](Cl)(Br)I", "[CH3:1]O>>[CH3:1]Cl"];
    for q in [
        "[#6] |s:0:3|",
        "F[C@](Cl)(Br)I",
        "*c1ccccc1 |$_R1;;;;;;$,RG:_R1={C},{O}|",
        "[C:1]O>>[C:1]Cl",
        "C[CH2]O |LN:1:1.3|",
    ] {
        let Ok(q) = parse_cxsmarts(q) else {
            panic!("{q}");
        };
        let matcher = q.matcher().unwrap();
        for t in targets {
            let t = parse_cxsmiles(t).unwrap();
            let direct = q.matches_cxsmiles(&t).unwrap();
            assert_eq!(matcher.matches(&CxTarget::new(&t).unwrap()).unwrap(), direct);
        }
    }
}

/// 一致ごとの `R1=*C R2=*Cl`。
fn assigned(markush: &str, options: &MarkushOptions, compound: &str) -> Vec<String> {
    let markush = parse(markush).markush(options).unwrap();
    let target = MarkushTarget::new(parse(compound).to_graph().unwrap());
    let found = markush.matches(&target).unwrap();
    assert_eq!(markush.is_match(&target).unwrap(), !found.is_empty());
    let show = |m: &MarkushMatch| {
        let groups = m.groups.iter();
        let names = groups.map(|g| format!("{}={}", g.label, target.group_smiles(g)));
        names.collect::<Vec<_>>().join(" ")
    };
    found.iter().map(show).collect()
}

fn defined(definitions: &[(&str, &str)]) -> MarkushOptions {
    let mut options = MarkushOptions::default();
    for (label, member) in definitions {
        options.define(label, member).unwrap();
    }
    options
}

#[test]
fn markush_fixed_and_floating_groups() {
    let free = MarkushOptions::default();
    let phenyl = "*C1=CC=CC=C1 |$_R1;;;;;;$|";
    assert_eq!(assigned(phenyl, &free, "Cc1ccccc1"), ["_R1=*C"]);
    assert_eq!(assigned(phenyl, &free, "c1ccccc1"), ["_R1=[H]*"]);
    // 図にない置換基は認めない
    assert!(assigned(phenyl, &free, "Cc1ccc(Cl)cc1").is_empty());
    let extra = MarkushOptions {
        extra: true,
        ..Default::default()
    };
    assert!(!assigned(phenyl, &extra, "Cc1ccc(Cl)cc1").is_empty());
    let given = MarkushOptions {
        hydrogen: false,
        ..Default::default()
    };
    assert!(assigned(phenyl, &given, "c1ccccc1").is_empty());

    let one = "*C.CC1=CN=CC=C1 |$_R3;;;;;;;;$,m:1:3.4.5.6.7.8|";
    assert_eq!(assigned(one, &free, "Cc1cncc(Cl)c1"), ["_R3=*Cl"]);
    assert_eq!(assigned(one, &free, "Cc1cnccc1"), [""]);
    assert!(assigned(one, &free, "Cc1c(F)ncc(Cl)c1").is_empty());
    let many = "*C.CC1=CC=CC=C1 |$R;;;;;;;;$,Sg:n:0:n:ht:::,m:1:3.4.5.6.7.8|";
    let halogen = defined(&[("R", "F"), ("R", "Cl")]);
    let compound = "Cc1c(F)cc(Cl)cc1";
    assert_eq!(assigned(many, &halogen, compound), ["R=*F R=*Cl"]);
    assert!(assigned(many, &halogen, "Cc1c(F)cc(Br)cc1").is_empty());
}

#[test]
fn markush_definitions() {
    let drawn = "*c1ccccc1 |$_R1;;;;;;$,RG:_R1={Cl* |$;_AP1$|},{Br* |$;_AP1$|}|";
    let free = MarkushOptions::default();
    assert_eq!(assigned(drawn, &free, "Clc1ccccc1"), ["_R1=*Cl"]);
    assert!(assigned(drawn, &free, "Cc1ccccc1").is_empty());
    assert!(assigned(drawn, &free, "c1ccccc1").is_empty());
    // 外から与えた定義が優先する
    let methyl = defined(&[("R1", "*C"), ("R1", "[H]*")]);
    assert_eq!(assigned(drawn, &methyl, "Cc1ccccc1"), ["_R1=*C"]);
    assert_eq!(assigned(drawn, &methyl, "c1ccccc1"), ["_R1=[H]*"]);
    assert!(assigned(drawn, &methyl, "Clc1ccccc1").is_empty());
    // 単結合で描いた R 基に入るオキソ基
    let ketone = "CC(*)C |$;;Z;$|";
    let oxo = defined(&[("Z", "*=O"), ("Z", "*O")]);
    assert_eq!(assigned(ketone, &oxo, "CC(=O)C"), ["Z=*=O"]);
    assert_eq!(assigned(ketone, &oxo, "CC(O)C"), ["Z=*O"]);
    assert!(assigned(ketone, &defined(&[("Z", "*O")]), "CC(=O)C").is_empty());
    // メンバーの中の R 基
    let nested = defined(&[("R1", "*O* |$_AP1;;R2$|"), ("R2", "*C")]);
    assert_eq!(assigned(drawn, &nested, "COc1ccccc1"), ["_R1=*OC"]);
    assert!(assigned(drawn, &nested, "CCOc1ccccc1").is_empty());
    // 略号
    let methoxy = "*C1=CC=CC=C1 |$MeO;;;;;;$|";
    assert_eq!(assigned(methoxy, &free, "COc1ccccc1"), ["MeO=*OC"]);
    assert!(assigned(methoxy, &free, "CCc1ccccc1").is_empty());
    for (_, smiles) in super::markush::ABBREVIATIONS {
        assert!(smiles.is_empty() || parse(smiles).to_graph().is_ok(), "{smiles}");
    }
}

#[test]
fn markush_ring_atoms_and_linkers() {
    let free = MarkushOptions::default();
    let ring = "*1C=CC=C1 |$X;;;;$|";
    assert_eq!(assigned(ring, &defined(&[("X", "S")]), "c1ccsc1"), ["X=*s*"]);
    assert_eq!(assigned(ring, &defined(&[("X", "N")]), "c1cc[nH]c1"), ["X=*[nH]*"]);
    assert!(assigned(ring, &defined(&[("X", "O")]), "c1ccsc1").is_empty());
    assert_eq!(assigned(ring, &free, "C1C=CC=C1"), [""]);
    let linker = "CO*C(=O)O |$;;L;;;$|";
    assert_eq!(assigned(linker, &free, "COCCC(=O)O"), ["L=*CC*"]);
    let given = defined(&[("L", "*CCC*")]);
    assert!(assigned(linker, &given, "COCCC(=O)O").is_empty());
    // 隣り合う R 基は、定義のあるほうを先に決める
    let chain = "**C1=CC=CC=C1 |$R1;X;;;;;;$|";
    assert_eq!(assigned(chain, &free, "CCNc1ccccc1"), ["R1-X=*NCC"]);
    let given = defined(&[("X", "*O*"), ("X", "*N*")]);
    assert_eq!(assigned(chain, &given, "CCNc1ccccc1"), ["R1=*CC"]);
    assert!(assigned(chain, &given, "CCSc1ccccc1").is_empty());
    // R 基どうしの環
    let amide = "*N(*)C(C)=O |$R1;;R2;;;$|";
    assert!(assigned(amide, &free, "CC(=O)N1CCCC1").is_empty());
    let linked = MarkushOptions {
        linked: true,
        ..Default::default()
    };
    assert!(!assigned(amide, &linked, "CC(=O)N1CCCC1").is_empty());
}

#[test]
fn markush_repeats_and_logic() {
    let free = MarkushOptions::default();
    let chain = "OC(=O)CN |Sg:n:3:n:ht:::|";
    assert_eq!(assigned(chain, &free, "OC(=O)CCCN"), [""]);
    assert_eq!(assigned(chain, &free, "OC(=O)N"), [""]);
    let two = "OC(=O)CN |Sg:n:3:1-2:ht:::|";
    assert!(assigned(two, &free, "OC(=O)CCCN").is_empty());
    let counts = MarkushOptions {
        counts: HashMap::from([("n".to_string(), vec![2])]),
        ..Default::default()
    };
    assert!(assigned(chain, &counts, "OC(=O)CCCN").is_empty());
    assert_eq!(assigned(chain, &counts, "OC(=O)CCN"), [""]);
    // 2 か所の _R1 のうち 1 か所だけ、残りは H
    let one = "*c1ccc(*)cc1 |$_R1;;;;;_R1;;$,RG:_R1={Cl* |$;_AP1$|},LOG={_R1:;H;1}|";
    assert!(!assigned(one, &free, "Clc1ccccc1").is_empty());
    assert!(assigned(one, &free, "Clc1ccc(Cl)cc1").is_empty());
}

#[test]
fn markush_stereo_and_other_fragments() {
    let free = MarkushOptions::default();
    let acid = "*[C@H](C)C(=O)O |$R1;;;;;$|";
    assert_eq!(assigned(acid, &free, "N[C@H](C)C(=O)O"), ["R1=*N"]);
    assert!(assigned(acid, &free, "N[C@@H](C)C(=O)O").is_empty());
    assert!(assigned(acid, &free, "NC(C)C(=O)O").is_empty());
    // R 基が隣と同じになれば、もう立体中心ではない
    assert_eq!(assigned(acid, &free, "CC(C)C(=O)O"), ["R1=*C", "R1=*C"]);
    assert_eq!(assigned(acid, &free, "CCC(=O)O"), ["R1=[H]*"]);
    let any = MarkushOptions {
        stereo: false,
        ..Default::default()
    };
    assert_eq!(assigned(acid, &any, "N[C@@H](C)C(=O)O"), ["R1=*N"]);
    let alkene = "*/C=C/C |$R1;;;$|";
    assert_eq!(assigned(alkene, &free, "F/C=C/C"), ["R1=*F"]);
    assert_eq!(assigned(alkene, &free, "[H]/C=C/C"), ["R1=[H]*"]);
    assert!(assigned(alkene, &free, "F/C=C\\C").is_empty());

    let markush = parse("*N |$R1;$|").markush(&free).unwrap();
    let salt = MarkushTarget::new(parse("CCN.Cl").to_graph().unwrap());
    let found = markush.matches(&salt).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].atoms, [None, Some(2)]);
    assert_eq!(found[0].rest, [3]);
}

#[test]
fn markush_reports_what_it_cannot_check() {
    let free = MarkushOptions::default();
    let ignored = |s: &str| parse(s).markush(&free).unwrap().ignored().to_vec();
    assert!(ignored("*C1=CC=CC=C1 |$_R1;;;;;;$|").is_empty());
    assert_eq!(ignored("*[C@H](C)O |$R1;;;$,&1:1|"), ["relative stereo (o1:, &1:)"]);
    assert_eq!(ignored("*.CC |$A;;$|"), ["* without a bond to the structure"]);
    for bad in ["*** |$R1;X;R2$|", "*C>>*O |$R1;;R1;$|"] {
        assert!(parse(bad).markush(&free).is_err(), "{bad}");
    }
    let steps = MarkushOptions {
        max_steps: 3,
        ..Default::default()
    };
    let markush = parse("CCCCC").markush(&steps).unwrap();
    let target = MarkushTarget::new(parse("CCCCC").to_graph().unwrap());
    assert!(markush.matches(&target).is_err());
}

fn described(label: &str, text: &str) -> MarkushOptions {
    let mut options = MarkushOptions::default();
    options.describe(label, text).unwrap();
    options
}

/// `text` に当てはまる基と、当てはまらない基。
fn check_words(text: &str, yes: &[&str], no: &[&str]) {
    let options = described("R1", text);
    for (groups, wanted) in [(yes, true), (no, false)] {
        for group in groups {
            let compound = group.replacen('*', "[SiH3]", 1);
            let found = assigned("*[SiH3] |$R1;$|", &options, &compound);
            assert_eq!(!found.is_empty(), wanted, "{text}: {group}");
        }
    }
}

#[test]
fn markush_words() {
    check_words("C1-6 alkyl", &["*C", "*C(C)(C)C"], &["*CCCCCCC", "*C=C", "*CF", "*C1CC1", "*[H]"]);
    check_words("水素、ハロゲン、炭素数1〜3のアルキル基", &["*[H]", "*Cl", "*CCC"], &["*CCCC", "*O"]);
    check_words("C2-4 alkenyl", &["*CC=C"], &["*CC", "*C#C", "*CCCC=C"]);
    check_words("5- or 6-membered heteroaryl", &["*c1ccncc1", "*n1cccc1"], &["*c1ccccc1", "*N1CCCC1"]);
    check_words("C1-6ハロアルコキシ", &["*OC(F)(F)F", "*OCCCl"], &["*OC", "*CF"]);
    check_words("di(C1-6 alkyl)amino", &["*N(C)CC"], &["*NC", "*N1CCCC1"]);
    check_words("mono- or di-C1-4 alkylamino", &["*N(C)CC", "*NC"], &["*N"]);
    check_words("C1-4 alkoxycarbonyl", &["*C(=O)OC"], &["*OC(C)=O", "*C(=O)O"]);
    check_words("C2-3 alkanoyl", &["*C(C)=O", "*C(=O)CC"], &["*C=O", "*C(=O)CCC"]);
    check_words("炭素数7〜8のアラルキル", &["*Cc1ccccc1"], &["*CCCc1ccccc1", "*c1ccccc1"]);
    check_words("isopropyl or CF3", &["*C(C)C", "*C(F)(F)F"], &["*CCC", "*C(F)F"]);
    check_words("CH2CF3, —CH(CH₃)₂又はNHCOCH3", &["*CC(F)(F)F", "*C(C)C", "*NC(C)=O"], &["*CCF", "*CC"]);
    check_words("phenyl substituted with CH2OH", &["*c1ccc(CO)cc1"], &["*c1ccccc1", "*c1ccc(CCO)cc1"]);
    check_words("alkyl optionally substituted with alkyl", &["*CC(C)C"], &["*CO"]);
}

#[test]
fn markush_words_with_substituents() {
    let chloro = ["*c1ccccc1", "*c1ccc(Cl)c(F)c1"];
    let others = ["*c1ccc(O)cc1", "*c1ccncc1", "*c1ccc(CCl)cc1"];
    for text in [
        "phenyl optionally substituted with halogen",
        "phenyl (optionally substituted with 1 to 3 halogen atoms)",
        "ハロゲンで置換されていてもよいフェニル",
        "フェニル基（1〜3個のハロゲンで置換されていてもよい）",
    ] {
        check_words(text, &chloro, &others);
    }
    let many = "*c1cc(F)c(F)c(F)c1F";
    check_words("1〜3個のハロゲンで置換されていてもよいフェニル", &[], &[many]);
    check_words("置換又は無置換のアリール基", &["*c1ccc(CCl)cc1", many], &["*c1ccncc1"]);
    check_words("halogen-substituted phenyl", &chloro[1..], &chloro[..1]);
    let each = "phenyl or pyridyl, each optionally substituted with halogen; cyano";
    check_words(each, &["*c1ccc(F)cc1", "*c1ccnc(F)c1", "*C#N"], &["*c1ccc(C)cc1"]);
}

#[test]
fn markush_words_in_structures() {
    let linker = "OC(=O)*c1ccccc1 |$;;;L;;;;;;$|";
    let alkylene = described("L", "C1-3 alkylene or arylene");
    assert_eq!(assigned(linker, &alkylene, "OC(=O)CC(C)c1ccccc1"), ["L=*CC(*)C"]);
    assert!(!assigned(linker, &alkylene, "OC(=O)c1ccc(cc1)c1ccccc1").is_empty());
    assert!(assigned(linker, &alkylene, "OC(=O)CCCCc1ccccc1").is_empty());
    let ketone = "CC(*)C |$;;Z;$|";
    assert_eq!(assigned(ketone, &described("Z", "oxo"), "CC(=O)C"), ["Z=*=O"]);
    // 図のラベルに書かれた言葉。設定で切れる
    let drawn = "*OC |$C1-C6 alkyl;;$|";
    assert_eq!(assigned(drawn, &MarkushOptions::default(), "CCOC").len(), 1);
    assert!(assigned(drawn, &MarkushOptions::default(), "c1ccccc1OC").is_empty());
    let plain = MarkushOptions {
        abbreviations: false,
        ..Default::default()
    };
    assert_eq!(assigned(drawn, &plain, "c1ccccc1OC").len(), 1);
    // SMILES の定義と合わせて使う。番号は続きになる
    let mut both = defined(&[("R1", "*O")]);
    both.describe("R1", "halogen or methyl").unwrap();
    let markush = parse("*CC |$R1;;$|").markush(&both).unwrap();
    let target = MarkushTarget::new(parse("CCC").to_graph().unwrap());
    let member = markush.matches(&target).unwrap()[0].groups[0].member;
    assert_eq!(member, Some(2));
}

#[test]
fn markush_dative_bonds() {
    let none = MarkushOptions::default();
    let core = "*CN->[Fe] |$R1;;;$|";
    assert_eq!(assigned(core, &none, "[Fe]<-NCC"), ["R1=*C"]);
    assert!(assigned(core, &none, "CCN[Fe]").is_empty());
    // R 基が供与側にも受容側にもなる
    assert_eq!(assigned("*->[Fe] |$R1;$|", &none, "CN->[Fe]"), ["R1=*<-NC"]);
    assert!(assigned("*->[Fe] |$R1;$|", &none, "CN[Fe]").is_empty());
    assert!(assigned("*[Fe] |$R1;$|", &none, "CN->[Fe]").is_empty());
    // `C:` で描いても同じ
    for t in ["[Fe]<-NCC", "[Fe]NCC |C:1.0|"] {
        assert_eq!(assigned("*CN[Fe] |$R1;;;$,C:2.2|", &none, t), ["R1=*C"], "{t}");
    }
    // 単結合で描かれた定義は、配位結合でつながる基に一致しない
    let amino = described("R1", "amino or methylamino");
    assert_eq!(assigned("*[Fe] |$R1;$|", &amino, "CN[Fe]"), ["R1=*NC"]);
    assert!(assigned("*[Fe] |$R1;$|", &amino, "CN->[Fe]").is_empty());
}

#[test]
fn markush_directed_linkers() {
    let (ester, reverse) = ("CCOC(=O)c1ccccc1", "CCC(=O)Oc1ccccc1");
    let left = "CC*c1ccccc1 |$;;L;;;;;;$|";
    let right = "c1ccccc1*CC |$;;;;;;L;;$|";
    let fits = |figure: &str, options: &MarkushOptions, compound: &str| {
        !assigned(figure, options, compound).is_empty()
    };
    // 言葉でも SMILES でも、左の端は先に書かれた隣につながる
    for options in [described("L", "-O-CO-"), defined(&[("L", "*OC(=O)*")])] {
        for (figure, yes, no) in [(left, ester, reverse), (right, reverse, ester)] {
            assert!(fits(figure, &options, yes) && !fits(figure, &options, no), "{figure}");
            let either = MarkushOptions {
                either_direction: true,
                ..options.clone()
            };
            assert!(fits(figure, &either, yes) && fits(figure, &either, no), "{figure}");
            assert!(!fits(figure, &either, "CCSC(=O)c1ccccc1"));
        }
    }
    for (words, yes, no) in [
        ("-CO-O-", reverse, ester),
        ("-COO-", reverse, ester),
        ("-CO2-", reverse, ester),
        ("-CONH-", "CCC(=O)Nc1ccccc1", "CCNC(=O)c1ccccc1"),
        ("-NHC(O)-", "CCNC(=O)c1ccccc1", "CCC(=O)Nc1ccccc1"),
        ("-SO2NH-", "CCS(=O)(=O)Nc1ccccc1", "CCNS(=O)(=O)c1ccccc1"),
        ("-CH2-O-", "CCCOc1ccccc1", "CCOCc1ccccc1"),
        ("-O(CH2)2-", "CCOCCc1ccccc1", "CCCCOc1ccccc1"),
        ("O or -OCH2-", "CCOCc1ccccc1", "CCCOc1ccccc1"),
        ("-(CH2)1-3-O-", "CCCCCOc1ccccc1", "CCOCc1ccccc1"),
        ("-(CH2)1-3-O-", "CCCOc1ccccc1", "CCCCCCOc1ccccc1"),
        ("-O-(CH2)0-2-", "CCOc1ccccc1", "CCOCCCc1ccccc1"),
        ("-(CH2)2-4-", "CCCCCc1ccccc1", "CCCc1ccccc1"),
        ("-O-C1-4 alkylene-", "CCOC(C)Cc1ccccc1", "CCC(C)COc1ccccc1"),
        ("-C1-4 alkylene-NH-CO-", "CCCCNC(=O)c1ccccc1", "CCNC(=O)c1ccccc1"),
        ("-O-linear C2-4 alkylene-", "CCOCCCc1ccccc1", "CCOC(C)c1ccccc1"),
        ("-O-C2-4 alkylene-O-", "CCOCC(C)Oc1ccccc1", "CCOCOc1ccccc1"),
    ] {
        let options = described("L", words);
        assert!(fits(left, &options, yes), "{words}");
        assert!(!fits(left, &options, no), "{words}");
    }
    // 1 価の基や、カルボキシラートかもしれない `CO2` は、つなぎとして読まない
    for (words, compound) in [
        ("CONH2", "NC(=O)c1ccccc1"),
        ("CH2OH", "OCc1ccccc1"),
        ("-CH2-OCH3", "COCc1ccccc1"),
        ("COOH", "OC(=O)c1ccccc1"),
    ] {
        assert!(fits("*c1ccccc1 |$L;;;;;;$|", &described("L", words), compound), "{words}");
    }
    assert!(MarkushOptions::default().describe("L", "CO2").is_err());
}

#[test]
fn markush_haptic_bonds() {
    let fits = |figure: &str, options: &MarkushOptions, compound: &str| {
        let target = MarkushTarget::from_cxsmiles(&parse(compound)).unwrap();
        parse(figure).markush(options).unwrap().is_match(&target).unwrap()
    };
    let ferrocene = "*[Fe+2]*.C1=CC=C[CH-]1.C1=CC=C[CH-]1 |m:0:3.4.5.6.7,2:8.9.10.11.12,C:0.0,2.1|";
    let methyl = "*[Fe+2]*.C1=CC=C[CH-]1.CC1=CC=C[CH-]1 |m:0:3.4.5.6.7,2:9.10.11.12.13,C:0.0,2.1|";
    // 同じ化合物で、負電荷の位置が違う
    let moved = "*[Fe+2]*.C1=CC=C[CH-]1.C[C-]1C=CC=C1 |m:0:3.4.5.6.7,2:9.10.11.12.13,C:0.0,2.1|";
    let ruthenium = methyl.replace("Fe", "Ru");
    let half = "*[Fe+2].C1=CC=C[CH-]1.CC1=CC=C[CH-]1 |m:0:3.4.5.6.7,C:0.0|";
    let none = MarkushOptions::default();
    assert!(fits(ferrocene, &none, ferrocene));
    assert!(!fits(ferrocene, &none, methyl));
    let figure = "*[Fe+2]*.C1=CC=C[CH-]1.*C1=CC=C[CH-]1 |$;;;;;;;;R1;;;;;$,m:0:3.4.5.6.7,2:9.10.11.12.13,C:0.0,2.1|";
    let r1 = described("R1", "C1-4 alkyl");
    for (compound, expected) in [(methyl, true), (moved, true), (ferrocene, false), (&ruthenium, false), (half, false)] {
        assert_eq!(fits(figure, &r1, compound), expected, "{compound}");
    }
    // 置換基の位置も決まっていないアレーン錯体
    let figure = "Cl[Ru]*.C1=CC=CC=C1.** |$;;;;;;;;;;R1$,m:2:3.4.5.6.7.8,9:3.4.5.6.7.8,C:2.1|";
    let ethyl = "Cl[Ru]*.C1=CC=C(CC)C=C1 |m:2:3.4.5.6.9.10,C:2.1|";
    assert!(fits(figure, &r1, ethyl));
    assert!(!fits(figure, &r1, "Cl[Ru]*.C1=CC=CC=C1 |m:2:3.4.5.6.7.8,C:2.1|"));
    // 一部の原子だけの配位や、エテンの配位は別のもの
    assert!(!fits(figure, &r1, "Cl[Ru]*.C1=CC=C(CC)C=C1 |m:2:3.4.5.6,C:2.1|"));
    let ethene = "Cl[Pt]*.C=C |m:2:3.4,C:2.1|";
    assert!(fits(ethene, &none, ethene));
    assert!(!fits(ethene, &none, "Cl[Pt]*.CC |m:2:3.4,C:2.1|"));
    // 金属のない環でも、負電荷の位置は問わない
    assert!(fits("C[C-]1C=CC=C1", &none, "CC1=CC=C[CH-]1"));
}

#[test]
fn markush_words_with_positions() {
    let fits = |words: &str, group: &str| {
        let compound = group.replacen('*', "[Ge](C)(C)(C)", 1);
        let options = described("R1", words);
        !assigned("*[Ge](C)(C)C |$R1;;;;$|", &options, &compound).is_empty()
    };
    for (words, yes, no) in [
        ("4-fluorophenyl", "*c1ccc(F)cc1", "*c1c(F)c(F)c(F)c(F)c1"),
        ("4-fluorophenyl", "*c1ccc(F)cc1", "*c1cccc(F)c1"),
        ("3,4-difluorophenyl", "*c1ccc(F)c(F)c1", "*c1cc(F)cc(F)c1"),
        ("2-chloro-4-methoxyphenyl", "*c1ccc(OC)cc1Cl", "*c1ccc(Cl)cc1OC"),
        ("4-hydroxy-2,3-bis(trifluoromethyl)phenyl", "*c1ccc(O)c(C(F)(F)F)c1C(F)(F)F", "*c1ccc(O)cc1"),
        ("4-(4-fluorophenoxy)phenyl", "*c1ccc(Oc2ccc(F)cc2)cc1", "*c1ccc(Oc2ccccc2F)cc1"),
        ("4-C1-4 alkoxybenzyl", "*Cc1ccc(OCC)cc1", "*Cc1cccc(OCC)c1"),
        ("3-ピリジル", "*c1cccnc1", "*c1ccccn1"),
        ("5-chloropyridin-2-yl", "*c1ccc(Cl)cn1", "*c1cc(Cl)ccn1"),
        ("5-chloro-2-pyridylmethyl", "*Cc1ccc(Cl)cn1", "*Cc1ccncc1Cl"),
        ("4-morpholinophenyl", "*c1ccc(N2CCOCC2)cc1", "*c1cccc(N2CCOCC2)c1"),
        ("1-methyl-1H-pyrazol-4-yl", "*c1cnn(C)c1", "*c1ccnn1C"),
        ("5-fluoro-1H-indol-3-yl", "*c1c[nH]c2ccc(F)cc12", "*c1c[nH]c2cc(F)ccc12"),
        ("4,4-difluoropiperidin-1-yl", "*N1CCC(F)(F)CC1", "*N1CCC(F)CC1"),
        ("s-butyl", "*C(C)CC", "*SCCCC"),
        ("-S-butyl", "*SCCCC", "*C(C)CC"),
        ("dimethoxymethyl", "*C(OC)OC", "*COC"),
        ("dibenzylamino", "*N(Cc1ccccc1)Cc1ccccc1", "*NC(c1ccccc1)c1ccccc1"),
        ("bis(methylsulfonyl)amino", "*N(S(C)(=O)=O)S(C)(=O)=O", "*NS(C)(=O)=O"),
        ("N,N-dimethylamino", "*N(C)C", "*NC"),
        ("-N(C1-4 alkyl)2", "*N(C)CC", "*NCC"),
        ("-NHCO(C2-4 alkenyl)", "*NC(=O)C=C", "*C(=O)NC=C"),
        ("NHSO2-phenyl", "*NS(=O)(=O)c1ccccc1", "*S(=O)(=O)Nc1ccccc1"),
        ("-O-CO-alkyl", "*OC(=O)CC", "*C(=O)OCC"),
        ("phenyl, 3,4-difluorophenyl or 2-thienyl", "*c1cccs1", "*c1ccsc1"),
        ("5- or 6-membered heteroaryl", "*c1ccsc1", "*c1ccc2ccccc2n1"),
        ("2-hydroxyethyl", "*CCO", "*C(C)O"),
        ("2,2,2-trifluoroethyl", "*CC(F)(F)F", "*C(F)C(F)F"),
        ("1-methylethyl", "*C(C)C", "*CCC"),
        ("2-oxopropyl", "*CC(C)=O", "*CCC=O"),
        ("2-phenylethylamino", "*NCCc1ccccc1", "*NC(C)c1ccccc1"),
        ("3-(dimethylamino)propyl", "*CCCN(C)C", "*CC(C)N(C)C"),
        ("2-methoxyethoxymethyl", "*COCCOC", "*COC(C)OC"),
        ("2-C1-4 alkoxyethoxy", "*OCCOCC", "*OC(C)OCC"),
        ("4-(2-hydroxyethyl)phenyl", "*c1ccc(CCO)cc1", "*c1ccc(C(C)O)cc1"),
        ("4-hydroxymethylphenyl", "*c1ccc(CO)cc1", "*c1cccc(CO)c1"),
        ("2-ヒドロキシエチル", "*CCO", "*C(C)O"),
        ("o-chlorophenyl", "*c1ccccc1Cl", "*Oc1ccccc1Cl"),
        ("p-tolyl", "*c1ccc(C)cc1", "*c1cccc(C)c1"),
        ("-O-phenyl, O-ethyl", "*OCC", "*c1ccccc1CC"),
        ("biphenyl", "*c1ccccc1-c1ccccc1", "*c1ccccc1"),
        // 左の端に `-` があれば、左でつながる
        ("-C1-4 alkyl-phenyl", "*CCc1ccccc1", "*c1ccc(CC)cc1"),
        ("C1-4 alkyl-phenyl", "*c1ccc(CC)cc1", "*CCc1ccccc1"),
        ("-O-C1-4 alkyl-phenyl", "*OCCc1ccccc1", "*Oc1ccc(CC)cc1"),
        ("-CH2-C(O)-O-C1-4 alkyl", "*CC(=O)OCC", "*OC(=O)CCC"),
        ("-C1-4 alkyl-NH-C(O)-phenyl", "*CCNC(=O)c1ccccc1", "*CCC(=O)Nc1ccccc1"),
        ("phenyl-C(O)-", "*C(=O)c1ccccc1", "*c1ccccc1C=O"),
        ("phenyl-CH2-", "*Cc1ccccc1", "*c1ccccc1C"),
        ("C1-4 alkyl-SO2-NH-", "*NS(=O)(=O)C", "*S(=O)(=O)NC"),
        ("CO2-C1-4 alkyl", "*C(=O)OCC", "*OC(=O)CC"),
        ("-tert-butyl", "*C(C)(C)C", "*CCCC"),
        ("-4-fluorophenyl", "*c1ccc(F)cc1", "*c1cccc(F)c1"),
        ("linear C1-4 alkyl", "*CCC", "*C(C)C"),
        ("C2-6 straight-chain alkyl", "*CCCC", "*C(C)CC"),
        ("branched C3-6 alkyl", "*CC(C)C", "*CCC"),
        ("linear C1-4 alkoxy", "*OCCC", "*OC(C)C"),
        ("直鎖のC1-4アルキル", "*CCC", "*C(C)C"),
        ("分岐鎖状C3-6アルキル", "*C(C)C", "*CCC"),
        ("直鎖又は分岐C1-4アルキル", "*C(C)C", "*CCCCC"),
        ("linear C1-4 alkyl substituted with hydroxy", "*CC(O)C", "*C(C)CO"),
        ("6-membered heteroaryl ring having 1 or 2 nitrogen atoms", "*c1ccncn1", "*c1ncncn1"),
        ("heteroaryl containing 1 to 2 heteroatoms selected from N and O", "*c1cnco1", "*c1cncs1"),
        ("N-methylcarbamoyl", "*C(=O)NC", "*NC(C)=O"),
        ("2-, 3- or 4-pyridyl", "*c1cccnc1", "*c1ccccc1"),
        ("2- or 4-pyridyl", "*c1ccncc1", "*c1cccnc1"),
        ("2- or 4-pyridyl optionally substituted with halogen", "*c1cccc(F)n1", "*c1cncc(F)c1"),
        ("2,3- or 3,4-difluorophenyl", "*c1cccc(F)c1F", "*c1cc(F)cc(F)c1"),
        ("C1-6 alkyl optionally substituted with up to three halogen atoms", "*C(F)C(F)F", "*C(F)(F)C(F)F"),
        ("each independently hydrogen or C1-4 alkyl", "*CC", "*O"),
        ("5-10 membered heteroaryl containing 1 to 3 heteroatoms", "*c1cccs1", "*c1nnnn1C"),
        (
            "5-membered heteroaryl having 1-2 heteroatoms selected from N, O and S",
            "*c1cccs1",
            "*c1ccc[se]1",
        ),
        ("trifluoroacetamido", "*NC(=O)C(F)(F)F", "*NC(C)=O"),
        ("C1-4 alkylsulfonamido", "*NS(=O)(=O)CC", "*S(=O)(=O)NCC"),
    ] {
        assert_eq!((fits(words, yes), fits(words, no)), (true, false), "{words}");
    }
    for text in ["O-", "O-CO-", "-alkyl", "(phenyl)", "2-", "di(", "C1-4 alkyl-NH-"] {
        // 長い並びでも時間が掛かりすぎない
        let _ = MarkushOptions::default().describe("R1", &text.repeat(60));
    }
    for words in [
        "2- or phenyl",
        "heteroaryl containing 1 to 3 heteroatoms selected from N and P",
        "5-membered heteroaryl having 1 or 2 nitrogen atoms", // O や S もあってよいか
        "linear, branched alkyl",
        "linear phenyl",
        "linear branched alkyl",
        "N-methylpiperazinylamino",
        "((((((((((((((((((((((((((((((((((((((((phenyl foo))))))))))))))))))))))))))))))))))))))))",
        "7-fluorophenyl",
        "1-fluorophenyl",
        "3,4-fluorophenyl",
        "3-hydroxyethyl",
        "3-chloropropylphenyl", // どちらの番号とも読める
        "2-chloroethoxypropyl",
        "2-hydroxy-C2-4 alkyl",
        "o-C1-4 alkyl",
        "2-chloroisopropyl",
        "chlorotolyl",
        "4-chloro-2-tolyl",
        "4-fluorobiphenyl",
        "chloro-4-methoxyphenyl",
        "2,3-",
        "4-phenyl",
        "2-adamantyl",
        "pyridin-7-yl",
        "N(methyl)",
    ] {
        let read = MarkushOptions::default().describe("R1", words);
        assert!(read.is_err(), "{words}");
    }
}

#[test]
fn markush_linker_words() {
    let chain = "c1ccccc1*c1ccccc1 |$;;;;;;X;;;;;;$|";
    let five = "*1C=CC=C1 |$X;;;;$|";
    let six = "C1=CC=*C=C1 |$;;;X;;$|";
    let x = |figure: &str, words: &str, compound: &str| {
        !assigned(figure, &described("X", words), compound).is_empty()
    };
    for (figure, words, yes, no) in [
        (chain, "O, S or NH", "c1ccccc1Oc1ccccc1", "c1ccccc1Cc1ccccc1"),
        (chain, "O, S or NH", "c1ccccc1Nc1ccccc1", "c1ccccc1N(C)c1ccccc1"),
        (chain, "-CH2- or -SO2-", "c1ccccc1S(=O)(=O)c1ccccc1", "c1ccccc1S(=O)c1ccccc1"),
        (chain, "C=O", "c1ccccc1C(=O)c1ccccc1", "c1ccccc1C(O)c1ccccc1"),
        (chain, "a single bond or O", "c1ccccc1-c1ccccc1", "c1ccccc1Sc1ccccc1"),
        (chain, "O or C1-3 alkylene", "c1ccccc1CCc1ccccc1", "c1ccccc1OCc1ccccc1"),
        (chain, "N-C1-4 alkyl", "c1ccccc1N(CC)c1ccccc1", "c1ccccc1Nc1ccccc1"),
        (chain, "N-C1-4 alkyl", "c1ccccc1N(C)c1ccccc1", "c1ccccc1N(c1ccccc1)c1ccccc1"),
        (chain, "methylene optionally substituted with halogen", "c1ccccc1C(F)(F)c1ccccc1", "c1ccccc1C(C)c1ccccc1"),
        (chain, "C2-4 linear alkylene", "c1ccccc1CCCc1ccccc1", "c1ccccc1CC(C)c1ccccc1"),
        (chain, "linear alkylene", "c1ccccc1Cc1ccccc1", "c1ccccc1C(C)c1ccccc1"),
        (chain, "ethylene optionally substituted with methyl", "c1ccccc1CC(C)c1ccccc1", "c1ccccc1C(CC)c1ccccc1"),
        (chain, "ethylene optionally substituted with halogen", "c1ccccc1CCc1ccccc1", "c1ccccc1C(C)c1ccccc1"),
        (chain, "-CH2- substituted with methyl", "c1ccccc1C(C)c1ccccc1", "c1ccccc1Cc1ccccc1"),
        (chain, "optionally substituted methylene", "c1ccccc1C(O)c1ccccc1", "c1ccccc1CCc1ccccc1"),
        (chain, "substituted methylene", "c1ccccc1C(O)c1ccccc1", "c1ccccc1Cc1ccccc1"),
        (chain, "NH optionally substituted with C1-4 alkyl", "c1ccccc1Nc1ccccc1", "c1ccccc1N(O)c1ccccc1"),
        (chain, "NH optionally substituted with C1-4 alkyl", "c1ccccc1N(CC)c1ccccc1", "c1ccccc1Cc1ccccc1"),
        (chain, "NH substituted with methyl", "c1ccccc1N(C)c1ccccc1", "c1ccccc1Nc1ccccc1"),
        (chain, "O or NH optionally substituted with methyl", "c1ccccc1Oc1ccccc1", "c1ccccc1N(CC)c1ccccc1"),
        (five, "oxygen, sulfur", "c1ccoc1", "c1cc[nH]c1"),
        (five, "NH or N-methyl", "Cn1cccc1", "CCn1cccc1"),
        (five, "酸素原子又は硫黄原子", "c1ccsc1", "c1cc[nH]c1"),
        (six, "N or CH", "c1ccncc1", "Cc1ccccc1"),
        (six, "N or CH", "c1ccccc1", "c1cc[nH+]cc1"),
        (six, "CF", "Fc1ccccc1", "Clc1ccccc1"),
        (six, "N", "c1ccncc1", "c1ccccc1"),
    ] {
        assert_eq!((x(figure, words, yes), x(figure, words, no)), (true, false), "{words} {yes}");
    }
    // 示性式だけが違う 2 つの定義を取り違えない
    let mut both = described("X", "NH substituted with CH2CF3");
    both.describe("Y", "NH substituted with CH2CH2OH").unwrap();
    let two = "c1ccccc1*c1ccc(*c2ccccc2)cc1 |$;;;;;;X;;;;;Y;;;;;;;;$|";
    let yes = "c1ccccc1N(CC(F)(F)F)c1ccc(N(CCO)c2ccccc2)cc1";
    let no = "c1ccccc1N(CC(F)(F)F)c1ccc(N(CC(F)(F)F)c2ccccc2)cc1";
    assert!(!assigned(two, &both, yes).is_empty());
    assert!(assigned(two, &both, no).is_empty());
    // 1 か所でつながる位置では使われず、向きの決まらない基は読まない
    assert!(assigned("*c1ccccc1 |$X;;;;;;$|", &described("X", "O"), "Oc1ccccc1").is_empty());
    for words in ["-O-alkylene-", "-O-C1-20 alkylene-", "-(CH2)0-3-", "-(CH2)n-O-", "optionally substituted NH", "SO2 optionally substituted with alkyl", "NH substituted with two alkyl"] {
        assert!(MarkushOptions::default().describe("X", words).is_err(), "{words}");
    }
}

#[test]
fn markush_bond_linkers() {
    let linker = "OC(=O)*c1ccccc1 |$;;;L;;;;;;$|";
    let (none, one) = ("OC(=O)c1ccccc1", "OC(=O)Cc1ccccc1");
    for options in [
        defined(&[("L", "**"), ("L", "*C*")]),
        described("L", "a single bond or C1-3 alkylene"),
        described("L", "単結合又は炭素数1〜3のアルキレン基"),
    ] {
        assert_eq!(assigned(linker, &options, none), [""]);
        assert_eq!(assigned(linker, &options, one), ["L=*C*"]);
        assert!(assigned(linker, &options, "OC(=O)Oc1ccccc1").is_empty());
    }
    let only = defined(&[("L", "**")]);
    assert_eq!(assigned(linker, &only, none), [""]);
    assert!(assigned(linker, &only, one).is_empty());
    // 2 か所のリンカーは別々に決まる
    let two = "Oc1ccc(*C*Cl)cc1 |$;;;;;L;;L;;;$|";
    let options = described("L", "bond or C1-2 alkylene");
    for compound in ["Oc1ccc(CCl)cc1", "Oc1ccc(CCCCCCl)cc1"] {
        assert!(!assigned(two, &options, compound).is_empty(), "{compound}");
    }
    assert!(assigned(two, &options, "Oc1ccc(CCCCCCCl)cc1").is_empty());
    // 芳香環どうしは単結合でつながる。R 基が隣でもよい
    assert_eq!(assigned("c1ccccc1*c1ccccc1 |$;;;;;;L;;;;;;$|", &only, "c1ccccc1-c1ccccc1"), [""]);
    assert_eq!(assigned("**c1ccccc1 |$R1;L;;;;;;$|", &only, "Cc1ccccc1"), ["R1=*C"]);
    // 環の中の X がなければ、環が 1 つ小さくなる
    assert_eq!(assigned("C1CC*CO1 |$;;;X;;$|", &defined(&[("X", "**")]), "C1CCCO1"), [""]);
    // 立体は、つないだ相手に引き継がれる
    let chiral = "N[C@H](C)*C(=O)O |$;;;L;;;$|";
    assert_eq!(assigned(chiral, &only, "N[C@H](C)C(=O)O"), [""]);
    assert!(assigned(chiral, &only, "N[C@@H](C)C(=O)O").is_empty());
}

#[test]
fn markush_words_that_cannot_be_read() {
    for text in [
        "",
        "alkyl with aryl",
        "heteroalkyl",
        "C6-1 alkyl",
        "(alkyl",
        "di",
        "oxy",
        "phenyl substituted with a single bond",
        "エステル",
        "as defined in claim 1",
        "C99999999999999999999999 alkyl",
        "水素、ハロゲンで置換されていてもよいフェニル",
        "alkyl phenyl optionally substituted with 1-2 halogen",
    ] {
        assert!(MarkushOptions::default().describe("R1", text).is_err(), "{text}");
    }
}
