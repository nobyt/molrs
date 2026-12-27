#[test]
fn deeply_nested_parentheses_do_not_overflow_stack() {
    let deep_parens = format!("{}methyl{}methane", "(".repeat(2000), ")".repeat(2000));
    assert!(name2struct::parse(&deep_parens).is_err());

    let deep_bis = format!("{}methyl{}methane", "bis(".repeat(500), ")".repeat(500));
    assert!(name2struct::parse(&deep_bis).is_err());
}
