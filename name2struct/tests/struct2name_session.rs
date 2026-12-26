//! struct2name の往復で見つけた読み取りの誤りと、追加した母体。
//! (`session_regressions.rs` はほかの作業と末尾で衝突するので、こちらに分ける)

fn same(name: &str, want: &str) {
    let got = name2struct::parse(name).unwrap_or_else(|e| panic!("{name}: {e}")).to_smiles().unwrap();
    let (a, b) = (molrs::inchi::inchi_of(&got).unwrap(), molrs::inchi::inchi_of(want).unwrap());
    assert_eq!(a, b, "{name}: got {got}, want {want}");
}

/// 括弧に入った連結基の後の `di(` / `tri(`。
#[test]
fn simple_multiplier_after_a_bracketed_linker() {
    same("2,2'-(1,4-phenylene)di(ethan-1-ol)", "OCCc1ccc(CCO)cc1");
    same("3,3'-(piperazine-1,4-diyl)di(propan-1-ol)", "OCCCN1CCN(CCCO)CC1");
    same("3,3'-[1,4-phenylenebis(oxy)]di(propan-1-amine)", "NCCCOc1ccc(OCCCN)cc1");
    same("2,2',2''-(benzene-1,3,5-triyl)tri(ethan-1-ol)", "OCCc1cc(CCO)cc(CCO)c1");
    same("3,3'-(1,1,3,3-tetramethyldisiloxane-1,3-diyl)di(propan-1-amine)", "NCCC[Si](C)(C)O[Si](C)(C)CCCN");
    // 1 価の基の並びはそのまま
    same("tert-butyldi(methyl)phosphane", "CP(C)C(C)(C)C");
}

/// セレンを含む炭酸の誘導体と、λ 硫黄の置換基の位置 (P-68.4.3.3)。
#[test]
fn selenocarbonates_and_sulfimides() {
    same("O-ethyl Se-methyl carbonoselenoate", "CCOC(=O)[Se]C");
    same("Se-methyl dimethylcarbamoselenoate", "CN(C)C(=O)[Se]C");
    same("S,Se-dimethyl carbonoselenothioate", "CSC(=O)[Se]C");
    same("S,S-diethyl-N-phenyl-lambda4-sulfanimine", "CCS(CC)=Nc1ccccc1");
    same("dimethyl-lambda4-sulfanimine", "CS(C)=N");
}

/// 最後の成分の電荷を、全体の電荷 (`adipate(2-)`) と取り違えない。
#[test]
fn trailing_charge_belongs_to_the_last_component() {
    same("arsenic(3+); cerium(3+)", "[As+3].[Ce+3]");
    same("cerium(3+); arsenic(3+)", "[As+3].[Ce+3]");
    same("adipate(2-)", "[O-]C(=O)CCCCC(=O)[O-]");
}
