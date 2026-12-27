#[test]
fn deeply_nested_parentheses_do_not_overflow_stack() {
    let deep_parens = format!("{}methyl{}methane", "(".repeat(2000), ")".repeat(2000));
    assert!(name2struct::parse(&deep_parens).is_err());

    let deep_bis = format!("{}methyl{}methane", "bis(".repeat(500), ")".repeat(500));
    assert!(name2struct::parse(&deep_bis).is_err());
}

/// 上限と大きいスタック: 普通のスレッドからでも深い正しい名前は読める
#[test]
fn deep_valid_names_still_parse() {
    // ポリエチレングリコール 40 段
    let mut s = "methoxy".to_string();
    for i in 0..40 {
        s = match i % 3 {
            0 => format!("2-({s})ethoxy"),
            1 => format!("2-[{s}]ethoxy"),
            _ => format!("2-{{{s}}}ethoxy"),
        };
    }
    let r = name2struct::parse(&format!("{s}benzene")).expect("deep name");
    assert_eq!(r.to_smiles().unwrap().matches('O').count(), 41);
    // 70 残基のペプチド (括弧はないが、残基の数だけ深くなる)
    assert!(name2struct::parse(&format!("H-{}OH", "Ala-Gly-".repeat(35))).is_ok());
    // 括弧 12 段、300 文字未満 (PubChem の構造の名前)
    assert!(name2struct::parse("4-[(6-{[1-carboxy-4-({4-carboxy-1-oxo-1-[(2-{2-[2-oxo-2-({2-[2-(2-oxo-2-{[2-oxo-2-(propylamino)ethyl]amino}ethoxy)ethoxy]ethyl}amino)ethoxy]ethoxy}ethyl)amino]butan-2-yl}amino)-4-oxobutyl]amino}-2,2,4,4-tetramethyl-6-oxohexyl)oxy]benzoic acid").is_ok());
}

#[test]
fn hostile_flat_and_nested_names_do_not_overflow() {
    for n in [100, 160, 161, 5000] {
        let _ = name2struct::parse(&format!("{}methyl{}methane", "(".repeat(n), ")".repeat(n)));
    }
    let _ = name2struct::parse(&format!("{}methane", "methyl".repeat(2000)));
}
