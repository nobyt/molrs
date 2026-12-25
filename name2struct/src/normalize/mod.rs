//! 入力名の正規化。
//!
//! まず文字の揺れ (プライム、ダッシュ、ギリシャ文字、上付き数字、全角) を ASCII 寄りの一つの形にそろえ
//! ([`charset::fold`])、続けて名前の書き方の揺れを直す規則 ([`PASSES`]) を順に当てる。
//! 元の文字位置へ戻せるように対応表を保持する。

mod cas;
mod charset;
mod ester;
mod functional;
mod isotope;
mod lipid;
mod locant;
mod natural;
mod peptide;
mod rewrite;
mod ring;
mod salt;
mod spelling;
mod spelling_table;
mod stereo;
mod sugar;

pub use ester::LEAD_STEREO_FRONT;
pub use isotope::DEUT_SHIFT;

/// 正規化した名前と、元の文字位置への対応表。
#[derive(Debug, Clone)]
pub struct Normalized {
    /// 正規化後の文字列。
    pub text: String,
    /// 正規化後のバイト位置 → 元の文字位置 (char 単位)。長さは text.len() + 1。
    pub to_orig: Vec<usize>,
}

impl Normalized {
    /// 正規化後のバイト範囲を元の文字範囲へ戻す。
    pub fn orig_span(&self, r: std::ops::Range<usize>) -> std::ops::Range<usize> {
        let last = self.to_orig.len() - 1;
        let s = self.to_orig[r.start.min(last)];
        if r.end <= r.start {
            return s..s;
        }
        let e = self.to_orig[(r.end - 1).min(last)] + 1;
        s..e.max(s)
    }
}

type Pass = fn(Normalized) -> Normalized;

/// 書き換えの規則。前の規則の出力を次の規則が読むので、並び順に意味がある。
const PASSES: &[Pass] = &[
    charset::pdb_italic_braces,
    salt::kis_charged_ion,
    stereo::cas_abs_cis_trans,
    functional::hydroxamic_acid,
    salt::kis_components,
    sugar::carbohydrates,
    lipid::lipid_shorthand,
    lipid::sphingoid,
    lipid::lipid_sn,
    stereo::greek_carbinol_stereo,
    stereo::hyphenated_face_locant,
    natural::bare_pinanediol,
    natural::aporphine_n_substituent,
    ester::phenylene_ester,
    ring::olide_lactone,
    ester::hyphenated_ester_alkyl,
    functional::thiobenzoic,
    functional::bare_carboxamide,
    ring::bare_mono_hydro,
    spelling::mult_di_paren,
    stereo::ent_to_parent,
    stereo::ent_glue,
    salt::dot_salt_suffix,
    ester::repeated_locant_ester,
    natural::pubchem_yohimban,
    ring::ene_before_yne,
    ester::symmetric_ester_locants,
    ester::glued_bracket_pair_class,
    ester::glued_acid_amide,
    functional::boronic_b_locant,
    cas::cas_salt_word,
    functional::multiplied_phosphine_oxide,
    locant::primed_omp_locants,
    locant::element_locant_word_yl,
    locant::n_locant_ring_yl,
    locant::indicated_h_hyphen,
    spelling::reagent_solution,
    locant::lower_n_locant,
    stereo::hyphen_greek_locant,
    lipid::lipid_ez_acyl,
    lipid::hyphen_glycerol,
    functional::sulfonyl_imide_anion,
    spelling::mono_after_locant,
    ester::alcohol_ether_derivative,
    ester::hydroxy_alcohol_bis_ester,
    ester::primed_ester_locants,
    functional::metal_ic_ous,
    spelling::sec_alkyl,
    charset::case_fixes,
    charset::class_word_case,
    stereo::stacked_stereo,
    salt::comma_hydrate,
    salt::strip_solvate,
    functional::lambda_missing_digit,
    ring::hyphen_mult_ring_yl,
    cas::cas_cycloalkenyl,
    cas::cas_alkanonyl,
    locant::elem_locant_paren,
    functional::alkyl_phenyl_silyl,
    functional::n_alkyl_acylamino,
    stereo::trivial_double_bond_config,
    isotope::isotope_after_mult,
    locant::misplaced_locant_bracket,
    ring::fused_cycloalkene,
    cas::cas_open_multiplied,
    functional::ring_amido,
    locant::locant_paren_hyphen,
    ring::vendor_ring_brackets,
    cas::cas_benzofuranyl,
    ring::oline_rings,
    locant::elided_one_yl,
    ring::ethylene_parent,
    spelling::di_bracket,
    spelling::alkoxy_contraction,
    functional::isatoic_locants,
    salt::halide_acid_salt,
    spelling::spelling_variants,
    functional::acyl_choline,
    locant::glued_locants,
    functional::yl_dithio,
    cas::cas_added_h_yl,
    functional::pinacol_boronate,
    spelling::bis_hyphen,
    ring::ene_quinone,
    locant::spaced_locants,
    stereo::bare_ez,
    spelling::trivial_phrases,
    functional::hyphen_oxide,
    ester::paired_class_groups,
    ring::spirobi,
    ring::vb_descriptor_spacing,
    ring::vb_old_superscripts,
    ring::fusion_bracket_hyphens,
    cas::drop_cas_index,
    salt::drop_one_to_one,
    ester::glued_ester,
    spelling::alkyl_style_prefixes,
    spelling::a_prefix_hyphen,
    isotope::cas_deuterium,
    cas::cas_fusion_locants,
    spelling::di_locant_word,
    ring::bi_indicated_h,
    ring::bracketed_ring_locants,
    cas::cas_element_locant_yl,
    cas::cas_comma_space,
    charset::greek_abbrev,
    cas::cas_thioamide,
    stereo::unspecified_ez,
    peptide::lowercase_fischer,
    functional::grignard,
    spelling::misc_spellings,
    cas::uninvert,
    cas::cas_after_uninvert,
    ester::ol_locant_ester,
    ester::alcohol_ester_word,
    ring::bare_fusion_hetero_locants,
    locant::element_locant_parens,
    // CAS `Ethylene, 1,1-diphenyl-2-methyl-` は戻した後に
    ring::ethylene_parent,
    salt::compound_with,
    sugar::sugar_o_locants,
    natural::steroid_trivial,
    natural::steroid_ether_word,
    natural::flavonoid_glycoside_word,
    natural::flavonoid_ether_word,
    lipid::glycerol_o_locants,
    ring::unlocanted_bi,
    stereo::inline_vinyl_stereo,
    locant::added_h_gap,
    ring::fusion_hetero_locants,
    cas::cas_spiro_added_h,
    ester::mono_class_word,
    functional::dihydrogen_phosphite,
    locant::mixed_n_locant_ylamine,
    ester::hyphen_ester_alkyl,
    locant::primed_locant_hyphen,
    locant::n_locant_aryl,
    ester::ester_word_stereo,
    ester::ester_word_locants,
    ester::primed_ester_word,
    stereo::inline_greek_stereo,
    cas::cas_thio_urea,
    cas::cas_phenylacet_heading,
    functional::phosphine_sulfide,
    stereo::leading_rotation,
    locant::omp_locants,
    ring::substituted_phenylene,
    peptide::three_letter_peptide,
    peptide::peptides,
    peptide::aminoacyl_config,
    peptide::amino_acid_config,
    ring::bi_brackets,
    ring::bracket_assembly_locants,
    ring::bracket_assembly_diyl,
    stereo::stacked_stereo,
    spelling::bis_hyphen_word,
    cas::cas_bracket_then_yl,
    functional::metal_parent_halide,
    ring::locant_then_biphenylyl,
    spelling::cycloalkanoyl,
    stereo::croton_e,
    locant::primed_locant_paren,
    stereo::mid_bracket_ez,
    // CAS の `Benzoic acid, 1,2-phenylene ester` から作られた形も
    ester::phenylene_ester,
];

/// 名前を正規化する。前後の空白を除き、連続する空白は 1 つにまとめる。
pub fn normalize(name: &str) -> Normalized {
    let n = charset::fold(name);
    // 写像で ASCII にならない文字 (`Süchembl...`, `☆`, `™`) が残れば書き換えはしない: 以下の書き換えは
    // バイト位置で切るので文字の途中で切って panic しうる。parser はその文字を読めずに失敗する
    if !n.text.is_ascii() {
        return n;
    }
    PASSES.iter().fold(n, |n, pass| pass(n))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_dashes_and_spans() {
        let n = normalize("  N\u{2032},N\u{2033}\u{2013}dimethyl  ");
        assert_eq!(n.text, "N',N''-dimethyl");
        // "dimethyl" は元の文字位置 9.. に対応する
        let p = n.text.find("dimethyl").unwrap();
        assert_eq!(n.orig_span(p..p + 8), 8..16);
    }

    #[test]
    fn lambda_and_superscripts() {
        assert_eq!(normalize("1λ⁶-thiane").text, "1lambda6-thiane");
    }
}
