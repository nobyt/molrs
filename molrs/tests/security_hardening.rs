//! Security hardening regression tests covering integer overflows, recursion
//! depth caps, resource bounds, and output escaping/sanitization.

use molrs::conformer::{embed_molecule, molblock::to_mol_block, EmbedParams};
use molrs::cxsmiles::{parse_cxsmarts, parse_cxsmiles, ExpandOptions};
use molrs::depict::{compute_coords_2d, to_mol_block_2d, to_png, to_svg, LayoutParams, Style};
use molrs::fingerprint::{morgan_counts, BitFingerprint, MorganOptions};
use molrs::graph::build_molecule_graph;
use molrs::inchi::inchi_key_from_string;
use molrs::smarts::{parse_smarts, smarts_has_match, MolView};
use molrs::smiles::parse_smiles;

#[test]
fn smiles_bracket_integer_overflows_rejected() {
    for bad in [
        "[CH9999999999]",
        "[C+9999999999]",
        "[C-9999999999]",
        "[C+4294967297]",
        "[C:99999999999]",
        "[9999999999C]",
    ] {
        assert!(parse_smiles(bad).is_err(), "expected error for {bad}");
    }
}

#[test]
fn high_degree_atom_does_not_overflow_u8() {
    // 260 explicit hydrogens on a wildcard atom
    let mut smi = String::from("[*]");
    for _ in 0..260 {
        smi.push_str("([H])");
    }
    let g = build_molecule_graph(&smi).expect("wildcard with many H should parse");
    let full = MolView::build(&g);
    let heavy = MolView::build_heavy(&g);
    let pat = parse_smarts("[*D0]").unwrap();
    let _ = smarts_has_match(&full, &pat);
    let _ = smarts_has_match(&heavy, &pat);
}

#[test]
fn smarts_recursion_depth_capped() {
    let deep_not = format!("[{}C]", "!".repeat(200));
    assert!(parse_smarts(&deep_not).is_err());

    let deep_bond_not = format!("C{}C", "!".repeat(200));
    assert!(parse_smarts(&deep_bond_not).is_err());

    let deep_h = format!("[{}]", vec!["H"; 200].join(";"));
    assert!(parse_smarts(&deep_h).is_err());

    let mut deep_rec = String::from("C");
    for _ in 0..100 {
        deep_rec = format!("[$( {deep_rec} )]").replace(' ', "");
    }
    assert!(parse_smarts(&deep_rec).is_err());
}

#[test]
fn cxsmiles_and_cxsmarts_rg_depth_capped() {
    let mut nested = String::from("C");
    for _ in 0..30 {
        nested = format!("* |$_R1$,RG:_R1={{{nested}}}|");
    }
    assert!(parse_cxsmiles(&nested).is_err());
    assert!(parse_cxsmarts(&nested).is_err());
}

#[test]
fn cxsmiles_huge_link_node_range_respects_max_results() {
    let cx = parse_cxsmiles("CCC |LN:1:1.100000000|").expect("valid syntax");
    let opts = ExpandOptions {
        max_results: 16,
        ..ExpandOptions::default()
    };
    assert!(cx.expand(&opts).is_err());
}

#[test]
fn svg_escapes_quotes_and_guards_hash_spacing() {
    let g = build_molecule_graph("C[C@H](O)CC").unwrap();
    let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();

    let mut style = Style::acs_1996();
    style.font_family = "Arial\" onload=\"alert('xss')";
    style.hash_spacing_pt = 0.0;
    let svg = to_svg(&g, &c, &style);
    assert!(!svg.contains("onload=\"alert"), "unescaped attribute: {svg}");
    assert!(svg.contains("&quot;"), "expected escaped quote: {svg}");
    assert!(svg.matches("<line ").count() < 2000);

    style.hash_spacing_pt = 1e-300;
    let svg_tiny = to_svg(&g, &c, &style);
    assert!(svg_tiny.matches("<line ").count() <= 1050);
}

#[test]
fn png_rejects_invalid_drawing_dimensions() {
    let g = build_molecule_graph("CCO").unwrap();
    let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
    let mut style = Style::acs_1996();
    style.bond_length_pt = f64::NAN;
    assert!(to_png(&g, &c, &style, 150.0).is_err());
}

#[test]
fn molblock_sanitizes_title_newlines() {
    let g = build_molecule_graph("CCO").unwrap();
    let c2 = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
    let m2 = to_mol_block_2d(&g, &c2, "line1\nINJECTED\rLINE");
    let lines2: Vec<&str> = m2.lines().collect();
    assert_eq!(lines2[0], "line1 INJECTED LINE");
    assert_eq!(lines2[1], "  molrs 2D");
    assert!(lines2[3].contains("V2000"));

    let c3 = embed_molecule(&g, &EmbedParams::default()).unwrap();
    let m3 = to_mol_block(&g, &c3, "line1\nINJECTED\rLINE");
    let lines3: Vec<&str> = m3.lines().collect();
    assert_eq!(lines3[0], "line1 INJECTED LINE");
    assert_eq!(lines3[1], "  molrs 3D");
    assert!(lines3[3].contains("V2000"));
}

#[test]
fn inchi_key_extreme_proton_layer_does_not_overflow() {
    for inchi in [
        "InChI=1S/CH4/p+2147483647",
        "InChI=1S/CH4/p-2147483648",
        "InChI=1S/CH4/p+999",
    ] {
        let key = inchi_key_from_string(inchi);
        assert!(key.ends_with("-*"), "{key}");
    }
}

#[test]
fn fingerprint_hardening_from_hex_and_morgan_radius() {
    assert!(BitFingerprint::from_hex(usize::MAX, "").is_none());

    let g = build_molecule_graph("CCO").unwrap();
    let opts = MorganOptions {
        radius: u32::MAX,
        ..MorganOptions::default()
    };
    let fp = morgan_counts(&g, &opts).expect("early exit on dead atoms");
    assert!(!fp.is_empty());
}
