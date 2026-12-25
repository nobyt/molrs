use super::*;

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
    // 水素結合・配位結合は原子価に数えない
    same_graph("CO(C)[H]N1C=CC=C1 |c:5,7,H:3.2|", "COC.[H]N1C=CC=C1");
    same_graph("CN(C)(C)B(F)(F)F |C:1.3|", "CN(C)C.FB(F)F");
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
    // 反応は読めるが照合はしない
    let cx = q("[C:1]=[O:2].[N:3]>>[C:1]-[N:3] |f:0.1|");
    assert_eq!(cx.reaction.as_ref().unwrap().products, 3..5);
    let g = crate::graph::build_molecule_graph("CC").unwrap();
    assert!(cx.matches(&g).is_err());
    assert!(q("*C |m:0:1|").matches(&g).is_err());
    for s in ["C1>>C1", "C>C", "[C", "C |m:0:5|", "C-C |c:0|"] {
        assert!(parse_cxsmarts(s).is_err(), "{s}");
    }
}
