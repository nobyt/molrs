//! 入力名の正規化。
//!
//! 文字の揺れ (プライム、ダッシュ、ギリシャ文字、上付き数字、全角) を ASCII 寄りの
//! 一つの形にそろえる。元の文字位置へ戻せるように対応表を保持する。

use crate::AfterLast;
mod alkaloid;
mod alpha_acid;
mod betalactam;
mod lactone;
mod prostaglandin;
mod steroid_mod;
mod sysname;
mod bridged;
mod peptide;
mod bicyclic;
mod carbohydrate;
mod carotenoid;
mod glyco_branch;
mod flavonoid;
mod lipid;
mod case;
mod oline;
mod spelling;
mod cas;
mod cation_words;
use peptide::*;
use carbohydrate::*;
use lipid::*;
use case::*;
use oline::*;
use spelling::*;
mod stereo;
mod ester;
mod locants;
mod salts;
use stereo::*;
use ester::*;
use locants::*;
use salts::*;
use cas::*;

/// 正規化した名前と、元の文字位置への対応表。
#[derive(Debug, Clone)]
pub struct Normalized {
    /// 正規化後の文字列。
    pub text: String,
    /// 正規化後のバイト位置 → 元の文字位置の開始 (char 単位)。長さは text.len() + 1。
    pub to_orig: Vec<usize>,
    /// 正規化後のバイト位置 → 元の文字位置の終端 (排他的, char 単位)。長さは text.len() + 1。
    pub to_orig_end: Vec<usize>,
}

impl Normalized {
    /// 正規化後のバイト範囲を元の文字範囲へ戻す。
    pub fn orig_span(&self, r: std::ops::Range<usize>) -> std::ops::Range<usize> {
        let last = self.to_orig.len() - 1;
        let s = self.to_orig[r.start.min(last)];
        if r.end <= r.start {
            return s..s;
        }
        let e = self.to_orig_end[(r.end - 1).min(last)];
        s..e.max(s)
    }
}

fn map_char(c: char) -> Option<&'static str> {
    Some(match c {
        '\u{2032}' | '\u{2019}' | '\u{2018}' | '\u{00B4}' | '`' => "'",
        '\u{201C}' | '\u{201D}' => "''",
        // 幅のない空白・BOM は捨てる
        '\u{200B}' | '\u{FEFF}' | '\u{200C}' | '\u{200D}' | '\u{00AD}' => "",
        // `4"-trifluoromethyl` (ASCII の二重引用符を二重プライムに)
        '\u{2033}' | '"' => "''",
        '\u{2034}' => "'''",
        '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2014}' | '\u{2212}'
        | '\u{FE63}' | '\u{FF0D}' => "-",
        '\u{00A0}' | '\u{2009}' | '\u{3000}' | '\t' | '\n' | '\r' => " ",
        '\u{00B7}' | '\u{2022}' | '\u{22C5}' => ".",
        '\u{00B1}' => "+-",
        // 糖の結合 `(1→4)`
        '\u{2192}' | '\u{27F6}' => "->",
        'α' => "alpha",
        'β' => "beta",
        'γ' => "gamma",
        'δ' => "delta",
        'ω' => "omega",
        'ξ' => "xi",
        'Λ' | 'λ' => "lambda",
        '⁰' | '₀' => "0",
        '¹' | '₁' => "1",
        '²' | '₂' => "2",
        '³' | '₃' => "3",
        '⁴' | '₄' => "4",
        '⁵' | '₅' => "5",
        '⁶' | '₆' => "6",
        '⁷' | '₇' => "7",
        '⁸' | '₈' => "8",
        '⁹' | '₉' => "9",
        _ => return None,
    })
}

/// 名前を正規化する。前後の空白を除き、連続する空白は 1 つにまとめる。
pub fn normalize(name: &str) -> Normalized {
    let mut text = String::new();
    let mut to_orig = Vec::new();
    let mut to_orig_end = Vec::new();
    let mut last_space = true; // 先頭の空白を捨てる
    let mut n_chars = 0usize;
    let chars: Vec<char> = name.chars().collect();
    let mut skip = false;
    for (ci, &c) in chars.iter().enumerate() {
        n_chars = ci + 1;
        if std::mem::take(&mut skip) {
            continue;
        }
        let mut buf = [0u8; 4];
        // PubChem の文字化け `|A-D-arabinofuranosyl` (β の崩れ; 参照構造では β が多数)。
        // `|A-Darabino` はハイフンも落ちている
        let bar_a = c == '|' && chars.get(ci + 1) == Some(&'A') && chars.get(ci + 2) == Some(&'-') && matches!(chars.get(ci + 3), Some('D' | 'L'));
        let at = |k: usize| chars.get(ci + k).copied();
        let digit_before = {
            let mut k = ci;
            while k > 0 && matches!(chars[k - 1], 'a'..='d' | '\'') {
                k -= 1;
            }
            k > 0 && chars[k - 1].is_ascii_digit()
        };
        // `(3|A,5|A)-`, `3|A-hydroxy`: α と β が同じ字に崩れていて決められない → ξ。
        // 番号のない `|A-methylbenzene…`, `N|A-`, `(|AS)-` は α。`|EN1` は κ、`2|E5` は λ
        let garbled = c == '|'
            && !bar_a
            && match (at(1), at(2)) {
                (Some('A'), Some(',' | '-' | ')' | 'H')) => true,
                (Some('A'), Some('R' | 'S')) => !digit_before && at(3).is_some_and(|x| matches!(x, ',' | ')')),
                (Some('E'), Some('N' | 'O' | 'C' | 'S' | 'P')) => !digit_before,
                (Some('E'), Some('4' | '5' | '6')) => digit_before,
                _ => false,
            };
        let sugar: String = chars[(ci + 3).min(chars.len())..].iter().take(16).collect();
        let rep: &str = if garbled {
            skip = true;
            match (at(1), digit_before) {
                (Some('A'), true) => "xi",
                (Some('A'), false) => "alpha",
                (_, true) => "lambda",
                _ => "kappa",
            }
        } else if bar_a {
            skip = true;
            if ["L-rhamno", "L-Rhamno", "L-arabinopyranos", "L-Arabinopyranos"].iter().any(|x| sugar.starts_with(x)) { "alpha" } else { "beta" }
        } else if let Some(r) = map_char(c) {
            r
        } else if ('\u{FF01}'..='\u{FF5E}').contains(&c) {
            // 全角 ASCII
            let a = char::from_u32(c as u32 - 0xFEE0).unwrap_or(c);
            a.encode_utf8(&mut buf)
        } else {
            c.encode_utf8(&mut buf)
        };
        let rep = rep.to_string();
        if rep == " " {
            if last_space {
                continue;
            }
            last_space = true;
        } else {
            last_space = false;
        }
        let end_ci = if bar_a || garbled { ci + 2 } else { ci + 1 };
        for _ in 0..rep.len() {
            to_orig.push(ci);
            to_orig_end.push(end_ci);
        }
        text.push_str(&rep);
    }
    while text.ends_with(' ') {
        text.pop();
        to_orig.pop();
        to_orig_end.pop();
    }
    // λ の上付き数字の書き方 `lambda~6~`, `lambda*6*`, `lambda(6)`, `lambda^6`, `lambda{6}` → `lambda6`
    let mut i = 0;
    while let Some(off) = text[i..].find("lambda") {
        let p = i + off + 6;
        let b = text.as_bytes();
        let open = b.get(p).copied();
        let close = match open {
            Some(b'~') => Some(b'~'),
            Some(b'*') => Some(b'*'),
            Some(b'(') => Some(b')'),
            Some(b'{') => Some(b'}'),
            Some(b'^') => None,
            _ => {
                i = p;
                continue;
            }
        };
        let mut q = p + 1;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        if q == p + 1 {
            i = p;
            continue;
        }
        let mut del = vec![p];
        if let Some(c) = close {
            if b.get(q) != Some(&c) {
                i = p;
                continue;
            }
            del.push(q);
        }
        for &d in del.iter().rev() {
            text.remove(d);
            to_orig.remove(d);
            to_orig_end.remove(d);
        }
        i = p;
    }
    // 元素ロカントの上付き `N~1~`, `N~3a~`, `O~2~`, `N^3^` → `N1`, `N3a`, `O2`, `N3`
    let mut i = 1;
    while i + 2 < text.len() {
        let b = text.as_bytes();
        let c = b[i];
        // `N'~1~` (hydrazide の N') も
        let mut e = i;
        while e > 1 && b[e - 1] == b'\'' {
            e -= 1;
        }
        // `N*4*-cyclohexyl`, `N*2*,N*2*-dimethyl` (CAS 風の上付き)。`(1R*,2S*)` の R*, S* とは別:
        // 前が R/S/E/Z でなく、中は数字 (+ 小文字 1 つ) だけ
        if c == b'*' && b[e - 1].is_ascii_uppercase() && !matches!(b[e - 1], b'R' | b'S' | b'E' | b'Z') && (e < 2 || !b[e - 2].is_ascii_alphabetic()) {
            let mut q = i + 1;
            while q < b.len() && b[q].is_ascii_digit() {
                q += 1;
            }
            if q < b.len() && b[q].is_ascii_lowercase() && q > i + 1 {
                q += 1;
            }
            if q > i + 1 && b.get(q) == Some(&b'*') {
                text.remove(q);
                to_orig.remove(q);
                to_orig_end.remove(q);
                text.remove(i);
                to_orig.remove(i);
                to_orig_end.remove(i);
                continue;
            }
        }
        if (c == b'~' || c == b'^') && b[e - 1].is_ascii_alphabetic() && (b[e - 1].is_ascii_uppercase() || b.get(e.wrapping_sub(2)).is_some_and(|x| x.is_ascii_uppercase())) {
            let mut q = i + 1;
            while q < b.len() && (b[q].is_ascii_alphanumeric() || b[q] == b'\'') {
                q += 1;
            }
            if q > i + 1 && b[i + 1].is_ascii_digit() && b.get(q) == Some(&c) {
                // `N~3A~`: ロカントの文字は小文字
                let low = text[i + 1..q].to_ascii_lowercase();
                text.replace_range(i + 1..q, &low);
                text.remove(q);
                to_orig.remove(q);
                to_orig_end.remove(q);
                text.remove(i);
                to_orig.remove(i);
                to_orig_end.remove(i);
                continue;
            }
        }
        i += 1;
    }
    // 同位体の上付き・下付き `(~2~H_5_)`, `(~13~C_3_)`, `(~227~Pa)`, `(2,2,3,3-~2~H_4_)` → `(2H5)`, `(13C3)`, `(227Pa)`, `(2,2,3,3-2H4)`
    let mut i = 0;
    while i + 3 < text.len() {
        let b = text.as_bytes();
        if b[i] == b'~' && (i == 0 || matches!(b[i - 1], b'(' | b',' | b'-')) && b[i + 1].is_ascii_digit() {
            let mut q = i + 1;
            while q < b.len() && b[q].is_ascii_digit() {
                q += 1;
            }
            if b.get(q) == Some(&b'~') && b.get(q + 1).is_some_and(|c| c.is_ascii_uppercase()) {
                let mut e = q + 2;
                if b.get(e).is_some_and(|c| c.is_ascii_lowercase()) {
                    e += 1;
                }
                let mut del = vec![i, q];
                if b.get(e) == Some(&b'_') {
                    let mut f = e + 1;
                    while f < b.len() && b[f].is_ascii_digit() {
                        f += 1;
                    }
                    if f > e + 1 && b.get(f) == Some(&b'_') {
                        del.push(e);
                        del.push(f);
                    }
                }
                if matches!(text.as_bytes().get(e).copied(), Some(b')' | b',' | b'_')) || del.len() == 4 {
                    for &d in del.iter().rev() {
                        text.remove(d);
                        to_orig.remove(d);
                        to_orig_end.remove(d);
                    }
                    continue;
                }
            }
        }
        i += 1;
    }
    to_orig.push(n_chars);
    to_orig_end.push(n_chars);
    let mut n = Normalized { text, to_orig, to_orig_end };
    // 写像で ASCII にならない文字 (`Süchembl...`, `☆`, `™`) が残れば書き換えはしない: 以下の書き換えは
    // バイト位置で切るので文字の途中で切って panic しうる。parser はその文字を読めずに失敗する
    if !n.text.is_ascii() {
        return n;
    }
    n = sysname::systematic(n);
    n = prostaglandin::prostaglandins(n);
    n = betalactam::penicillanic(n);
    n = cation_words::cation_words(n);
    n = alkaloid::alkaloid_heads(n);
    n = alkaloid::ergolinyl(n);
    n = alkaloid::tropanes(n);
    n = alkaloid::natural_stereo_blocks(n);
    n = carotenoid::carotenoid_words(n);
    n = bicyclic::bicyclic_trivials(n);
    n = lactone::lactones(n);
    n = lactone::greek_ring_position(n);
    n = lactone::alpha_phenylmethyl(n);
    n = alpha_acid::short_heterocycles(n);
    n = mojibake_prime(n);
    n = n_oxalyl_monovalent(n);
    n = n_alpha_locant(n);
    n = bridged::amino_amide_acyl(n);
    n = bridged::bridged_nitrogen(n);
    n = bridged::squashed_ester_word(bridged::glued_last_words(n));
    n = bridged::implied_positions(bridged::misplaced_groups(alpha_acid::alpha_phenylacetic(alpha_acid::alpha_ring_acetic(n))));
    n = bridged::diacid_bisamide(n);
    n = cas_acid_comma_space(n);
    n = shouting_name(n);
    n = upper_ortho_meta_para(n);
    n = alkylene_oxide(n);
    n = n_carbamoylalkyl(n);
    n = alkylenebis_amide_n(n);
    n = ugi_formamido_ring(n);
    n = chemdiv_lone_hydro_in_compound_yl(n);
    n = flavonoid::flavonoid_glycoside(n);
    n = glycosyl_halide_esters(n);
    n = glyco_branch::sapogenins(n);
    n = glyco_branch::glyco_branch(n);
    n = glycoside_hyphen_space(n);
    n = ortho_class_pair(n);
    n = paren_fusion_prefix_locant(n);
    n = primed_dipyridyl(n);
    n = bracket_bis_parent(n);
    n = locant_xylenol(n);
    n = cas_comma_without_space(n);
    n = cas_substituted_hydrazide(n);
    n = cas_toluenesulfon_heading(n);
    n = cas_heading_stereo_first(n);
    n = cas_hyphen_comma_space(n);
    n = cas_missing_trailing_hyphen(n);
    n = peptide_nitroanilide(n);
    n = trivial_carbonyls(n);
    n = comma_halide_salt(n);
    n = cas_bare_functional_modifier(n);
    n = lipidmaps_tg(n);
    n = bare_alditol(n);
    n = hydrophthalimide_locants(n);
    n = phthalimide_locants(n);
    n = substituted_trehalose(n);
    n = neuraminic_forms(n);
    n = alpha_trihalo_toluene(n);
    n = vendor_bis_azoline(n);
    n = yl_locant_hyphen(n);
    n = amino_two_groups(n);
    n = cas_listed_ring_prefixes(n);
    n = cas_onium_carboxy_ester(n);
    n = cas_onium_bis(n);
    n = biphenylylene(n);
    n = ring_onio(n);
    n = picene_double_6a(n);
    n = cardiolipin(n);
    n = polyene_enoxy(n);
    n = cas_inorganic_ester(n);
    n = comma_addition_salt(n);
    n = acylmethyl_hyphen_amino(n);
    n = pdb_italic_braces(n);
    n = kis_charged_ion(n);
    n = cas_abs_cis_trans(n);
    n = hydroxamic_acid(n);
    n = kis_components(n);
    n = nucleoside_thio(n);
    n = carbohydrates(n);
    n = lipid_shorthand(n);
    n = sphingoid(n);
    n = lipid_sn(n);
    n = greek_carbinol_stereo(n);
    n = hyphenated_face_locant(n);
    n = bare_pinanediol(n);
    n = aporphine_n_substituent(n);
    n = phenylene_ester(n);
    n = olide_lactone(n);
    n = hyphenated_ester_alkyl(n);
    n = thiobenzoic(n);
    n = bare_carboxamide(n);
    n = amido_imidoyl(n);
    n = bare_mono_hydro(oxohydro_n_yl(n));
    n = bracket_leading_linker(n);
    n = mult_di_paren(n);
    n = ent_to_parent(n);
    n = ent_glue(n);
    n = dot_salt_suffix(n);
    n = repeated_locant_ester(n);
    n = pubchem_yohimban(n);
    n = ene_before_yne(n);
    n = symmetric_ester_locants(n);
    n = glued_bracket_pair_class(n);
    n = glued_acid_amide(n);
    n = boronic_b_locant(n);
    n = cas_salt_word(n);
    n = multiplied_phosphine_oxide(n);
    n = primed_omp_locants(n);
    n = element_locant_word_yl(n);
    n = n_locant_ring_yl(n);
    n = primed_n_locant_ring_yl(n);
    n = redundant_furfuryl_locant(n);
    n = indicated_h_hyphen(n);
    n = reagent_solution(n);
    n = lower_n_locant(n);
    n = hyphen_greek_locant(n);
    n = steroid_mod::modified_steroid(n);
    n = carotenoid::carotenoid(n);
    n = lipid_ez_acyl(n);
    n = locant_paren_descriptor(n);
    n = inline_locant_descriptors(n);
    n = hyphen_glycerol(n);
    n = sulfonyl_imide_anion(n);
    n = mono_after_locant(n);
    n = glued_halomethyl_ether(n);
    n = alcohol_ether_derivative(n);
    n = hydroxy_alcohol_bis_ester(n);
    n = primed_ester_locants(n);
    n = metal_ic_ous(n);
    n = sec_alkyl(n);
    n = lowercased_name(n);
    n = fusion_locant_dots(n);
    n = title_case_fusion(n);
    n = title_case_para_meta(n);
    n = sym_triazolo(n);
    n = glued_s_ester_carbamate(n);
    n = o_ester_thiocarbamate(n);
    n = spaced_ane_sulfonate(n);
    n = parenthesized_indicated_h(n);
    n = isotope_before_h(n);
    n = isotope_before_bracket(n);
    n = isotope_on_amido(n);
    n = numbered_toluenesulfon(n);
    n = bare_phenanthridinone(n);
    n = glued_alkyl_ester(n);
    n = case_fixes(n);
    n = added_h_hyphen(n);
    n = class_word_case(n);
    n = stacked_stereo(n);
    n = comma_hydrate(n);
    n = strip_solvate(n);
    n = lambda_missing_digit(n);
    n = lambda_benzo_locant(n);
    n = hyphen_mult_ring_yl(n);
    n = cas_cycloalkenyl(n);
    n = cas_alkanonyl(n);
    n = elem_locant_paren(n);
    n = alkyl_phenyl_silyl(n);
    n = substituted_sulfonamido(n);
    n = n_block_last(n);
    n = prefixed_n_sulfonamido(n);
    n = n_alkyl_acylamino(n);
    n = asparagine_side_n(n);
    n = protected_aminoalkyl(n);
    n = trivial_double_bond_config(n);
    n = isotope_after_mult(n);
    n = misplaced_locant_bracket(n);
    n = fused_cycloalkene(n);
    n = cas_open_multiplied(n);
    n = ring_amido(n);
    n = locant_paren_hyphen(n);
    n = vendor_ring_brackets(n);
    n = cas_benzofuranyl(n);
    n = oline_rings(n);
    n = elided_one_yl(n);
    n = ethylene_parent(n);
    n = di_bracket(n);
    n = double_paren_mult(n);
    n = alkoxy_contraction(n);
    n = isatoic_locants(n);
    n = halide_acid_salt(n);
    n = ester_acid_salt(n);
    n = trifluoroborate_salt(n);
    n = aza_perhydro(n);
    n = acetimidate(n);
    n = primed_ring_substituent(n);
    n = chalcogen_amino_acids(n);
    n = lowercase_o_ester_locant(n);
    n = amine_acid_chloride_salt(n);
    n = pseudo_halide_words(n);
    n = fatty_acid_amides(n);
    n = split_o_oxime(n);
    n = unbracketed_substituent_stereo(n);
    n = infix_quinone_locants(n);
    n = norbornene_locants(n);
    n = coa_thioester(n);
    n = unlocanted_n_ring_yl(n);
    n = hyphen_before_benzylamine(n);
    n = myo_inositol(n);
    n = biotin(n);
    n = catecholamine_stereo(n);
    n = bitartrate(n);
    n = acylcarnitine(n);
    n = prefixed_fatty_acid(n);
    n = spelling_variants(n);
    n = p_amide_locant(n);
    n = metal_cation_mult(n);
    n = ester_anion_mult(n);
    n = p_acid_pair(n);
    n = amic_n_sub_hyphen(n);
    n = acyl_choline(n);
    n = glued_locants(n);
    n = yl_dithio(n);
    n = cas_added_h_yl(n);
    n = pinacol_boronate(n);
    n = bis_hyphen(n);
    n = ene_quinone(n);
    n = spaced_locants(n);
    n = bare_ez(n);
    n = trivial_phrases(n);
    n = hyphen_oxide(n);
    n = paired_class_groups(n);
    n = spirobi(n);
    n = vb_descriptor_spacing(n);
    n = vb_old_superscripts(n);
    n = fusion_bracket_hyphens(n);
    n = glued_ester_stereo(n);
    n = l_lambda(n);
    n = drop_cas_index(n);
    n = drop_one_to_one(n);
    n = locant_esters_of_trivial_diacid(n);
    n = glued_ester(n);
    n = alkyl_style_prefixes(n);
    n = a_prefix_hyphen(n);
    n = cas_deuterium(n);
    n = cas_fusion_locants(n);
    n = di_locant_word(n);
    n = bi_indicated_h(n);
    n = cyclosiloxanes(n);
    n = cas_ring_bridge(n);
    n = bracketed_ring_locants(n);
    n = cas_element_locant_yl(n);
    n = cas_comma_space(n);
    n = greek_abbrev(n);
    n = cas_thioamide(n);
    n = unspecified_ez(n);
    n = leading_racemic_tag(n);
    n = aryl_glycine(n);
    n = lowercase_fischer(n);
    n = grignard(n);
    n = alkoxides(n);
    n = misc_spellings(n);
    n = cas_locant_diester(n);
    n = uninvert(n);
    n = cas_after_uninvert(n);
    // (`Adenosine, 5'-S-methyl-5'-thio-` は戻した後で)
    n = nucleoside_thio(n);
    n = dicarboximide(n);
    // (`Butanedioic acid, 1,4-dipropyl ester` の倒置を戻した後も)
    n = symmetric_ester_locants(n);
    n = cas_monoester_of_diacid(n);
    n = alpha_trihalo_toluene(n);
    n = ol_locant_ester(n);
    n = alcohol_ester_word(n);
    n = bare_fusion_hetero_locants(n);
    n = element_locant_parens(n);
    // CAS `Ethylene, 1,1-diphenyl-2-methyl-` は戻した後に
    n = ethylene_parent(n);
    n = compound_with(n);
    n = sugar_o_locants(n);
    n = steroid_trivial(n);
    n = steroid_ether_word(n);
    n = flavonoid_glycoside_word(n);
    n = flavonoid_ether_word(n);
    n = glycerol_o_locants(n);
    n = unlocanted_bi(n);
    n = inline_vinyl_stereo(n);
    n = added_h_gap(n);
    n = fusion_hetero_locants(n);
    n = cas_spiro_added_h(n);
    n = mono_class_word(n);
    n = dihydrogen_phosphite(n);
    n = mixed_n_locant_ylamine(n);
    n = hyphen_ester_alkyl(n);
    n = primed_locant_hyphen(n);
    n = n_locant_aryl(n);
    n = dicarbonate_ester(n);
    n = ester_word_stereo(n);
    n = ester_word_locants(n);
    n = primed_ester_word(n);
    n = glyco_branch::aglycone_block(n);
    n = inline_greek_stereo(n);
    n = cas_thio_urea(n);
    n = cas_phenylacet_heading(n);
    n = phosphine_sulfide(n);
    n = leading_rotation(n);
    n = omp_locants(n);
    n = phenylenediamine(n);
    n = substituted_phenylene(n);
    n = bridge_brackets(n);
    n = assembly_and_amido_words(n);
    n = three_letter_peptide(n);
    n = peptides(n);
    n = aminoacyl_config(n);
    n = amino_acid_config(n);
    n = bi_brackets(n);
    n = bracket_assembly_locants(n);
    n = bracket_assembly_diyl(n);
    n = stacked_stereo(n);
    n = bis_hyphen_word(n);
    n = cas_bracket_then_yl(n);
    n = metal_parent_halide(n);
    n = locant_then_biphenylyl(n);
    n = cycloalkanoyl(n);
    n = croton_e(n);
    n = primed_locant_paren(n);
    n = mid_bracket_ez(n);
    // CAS の `Benzoic acid, 1,2-phenylene ester` から作られた形も
    n = phenylene_ester(n);
    n = amic_acid_ez(n);
    n = linker_di_locant_parent(n);
    n = prefixed_paren_ylidene(n);
    n = phenol_then_ester_word(n);
    n = leftover_racemic_dl(n);
    n = trailing_salt_note(n);
    n
}

/// `1,2-thiazinane-1,1-dioxide`, `phenothiazine-5,5-dioxide` (語の末尾): oxide は別の語 → `... 1,1-dioxide`
fn hyphen_oxide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for m in ["-tetroxide", "-trioxide", "-dioxide", "-oxide"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(m) {
            let e = from + off;
            from = e + 1;
            let after = e + m.len();
            if !(after == b.len() || matches!(b[after], b' ' | b',')) {
                continue;
            }
            // 前はロカントの並び (数字・プライム・コンマ・N) で、その前がハイフンと英字
            let mut k = e;
            while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'\'' | b'N')) {
                k -= 1;
            }
            if k == e || k < 2 || b[k - 1] != b'-' || !b[k - 2].is_ascii_lowercase() {
                continue;
            }
            let pieces = [Piece::Src(0..k - 1), Piece::Lit(" ", k - 1), Piece::Src(k..b.len())];
            return hyphen_oxide(assemble(&n, &pieces));
        }
    }
    n
}

/// `pyridazin-3(2H)-on-6-yl`, `isoxazol-5-on-4-yl`: 母音の落ちた one の後の基の接尾語 → `-one-6-yl`
fn elided_one_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = t[from..].find("-on-") {
        let i = from + off;
        from = i + 1;
        let mut j = i + 4;
        while j < b.len() && (b[j].is_ascii_digit() || matches!(b[j], b',' | b'\'') || (b[j].is_ascii_lowercase() && j > i + 4 && b[j - 1].is_ascii_digit() && b.get(j + 1) == Some(&b'-'))) {
            j += 1;
        }
        if j > i + 4 && b.get(j) == Some(&b'-') && t[j + 1..].starts_with("yl") {
            let pieces = [Piece::Src(0..i + 3), Piece::Lit("e", i + 3), Piece::Src(i + 3..t.len())];
            return elided_one_yl(assemble(&n, &pieces));
        }
    }
    n
}

/// 旧名の部分飽和の 5 員環 `2-pyrazoline`, `3-pyrrolin-2-one`, `2-imidazolin-2-yl`, `(2-pyrazolinyl)`:
/// 位置の数字は残る二重結合。hydro と指示水素の名前にする (`2-pyrazolin` = `4,5-dihydro-1H-pyrazol`)。
/// 数字のない `imidazoline`, `oxazoline`, `thiazoline`, `pyrazoline` は 2- のもの
type OlineRow = (&'static str, &'static str, &'static [(u8, &'static str)]);

/// 語末の `ethylene` を置換基のついた母体として読む: `1,2-dichloroethylene`, `tetrafluoroethylene`,
/// `1,1-diphenylethylene` = ethene (`polyethylene`, `vinylethylene` は扱わない)
fn ethylene_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("ethylene") {
        let i = from + off;
        from = i + 1;
        let end = i + "ethylene".len();
        if end < b.len() && !matches!(b[end], b' ' | b',' | b';') {
            continue;
        }
        // 戻した CAS `1,1-diphenyl-2-(4-fluorophenyl)Ethylene`: 括弧の置換基の直後
        let paren = i > 0 && b[i - 1] == b')' && b[lo[..i].rfind(' ').map_or(0, |k| k + 1)].is_ascii_digit() && b[i].is_ascii_uppercase();
        if paren {
            let pieces = [Piece::Src(0..i), Piece::Lit("ethene", i), Piece::Src(end..t.len())];
            return ethylene_parent(assemble(&n, &pieces));
        }
        if i == 0 || !b[i - 1].is_ascii_alphabetic() {
            continue;
        }
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let head = &lo[ws..i];
        if ["poly", "vinyl", "di", "tri", "tetra", "m", "cyclo"].contains(&head) || !(head.ends_with('o') || head.ends_with("yl")) {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit("ethene", i), Piece::Src(end..t.len())];
        return ethylene_parent(assemble(&n, &pieces));
    }
    n
}

/// `bis(([1,1'-biphenyl]-3,5-dicarboxylic acid))` (CAS 風): 倍数の後の二重の丸括弧を一重に
fn double_paren_mult(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("((") {
        if !["bis", "tris", "kis"].iter().any(|m| lo[..i].ends_with(m)) || i < last {
            continue;
        }
        // 内側の括弧の閉じが外側の閉じの直前
        let mut depth = 0i32;
        let mut close = None;
        for (k, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => {
                    depth -= 1;
                    if depth == 1 {
                        close = Some(k);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(k) = close else { continue };
        if b[k] != b')' || b.get(k + 1) != Some(&b')') {
            continue;
        }
        pieces.push(Piece::Src(last..i + 1));
        pieces.push(Piece::Src(i + 2..k));
        last = k + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 業者の `3-(carbamoylmethyl-amino)`: ハイフンで切ったアシルメチルは 1 つの基 ((carbamoylmethyl)amino)。
/// ハイフンのない `acetylmethylamino` は CAS の N-アシル-N-アルキル
fn acylmethyl_hyphen_amino(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("methyl-amino") {
        let head = &lo[..i];
        let Some(acyl) = ["carbamoyl", "carboxy"].iter().find(|a| head.ends_with(*a)) else { continue };
        // 基の頭: 括弧・ハイフン・空白・語頭の後
        let start = head.rfind(['(', '[', '{', '-', ' ']).map_or(0, |k| k + 1);
        if start >= i || i - start < acyl.len() || start < last {
            continue;
        }
        pieces.push(Piece::Src(last..start));
        pieces.push(Piece::Lit("(", start));
        pieces.push(Piece::Src(start..i + "methyl".len()));
        pieces.push(Piece::Lit(")", i + "methyl".len()));
        last = i + "methyl-".len();
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// Lexichem の `(3Z,6Z,9Z,12Z,15Z)-octadeca-3,6,9,12,15-pentaenoxy`: ポリエンの -enoxy は -enyloxy と同じ。
/// 括弧の中では `octa` × `deca...` に読まれてしまうので -enyloxy に書き換える
fn polyene_enoxy(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains("aenoxy") {
        return n;
    }
    let mut hits = Vec::new();
    for m in ["dienoxy", "trienoxy", "tetraenoxy", "pentaenoxy", "hexaenoxy", "heptaenoxy", "octaenoxy"] {
        let mut from = 0;
        while let Some(k) = t[from..].find(m).map(|k| k + from) {
            from = k + m.len();
            // `-3,6,9,12,15-pentaenoxy` のようにロカントの後
            if k > 0 && t.as_bytes()[k - 1] == b'-' && t[..k - 1].ends_with(|c: char| c.is_ascii_digit()) {
                let st = k + m.len() - "oxy".len();
                hits.push((st, st + 3, "yloxy".to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// CAS `Oxalic acid, monoamide, n-propyl, undecyl ester` (→ `oxamic acid, n-propyl, ...`): N の置換基の後の
/// ハイフンが落ちている。-amic acid の直後の `N-...,` / `N,N-...,` に補う
fn amic_n_sub_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("amic acid, ") else { return n };
    if lo[..k].contains(' ') {
        return n;
    }
    let st = k + "amic acid, ".len();
    let rest = &lo[st..];
    if !(rest.starts_with("n-") || rest.starts_with("n,n-")) {
        return n;
    }
    let Some(e) = rest.find(", ") else { return n };
    let seg = &rest[..e];
    if seg.ends_with('-') || seg.contains(' ') || !seg.ends_with(|c: char| c.is_ascii_alphabetic() || c == ')') {
        return n;
    }
    replace_hits(n, &t, vec![(st + e, st + e, "-".to_string())])
}

/// `4-[2-hydroxyethyl](methyl)amino`, `3-(2-phenylethyl)(methyl)amino`: 括弧の基 2 つと amino は 1 つの置換基
/// (`4-{[2-hydroxyethyl](methyl)amino}`)。括弧を足して、基が別々の置換基として読まれないようにする
fn amino_two_groups(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        let lead = i == 0 || matches!(b[i - 1], b'-' | b' ' | b',');
        if !(lead && matches!(c, b'(' | b'[')) {
            i += 1;
            continue;
        }
        let Some(q1) = matching_close(&t[i..]).map(|q| q + i) else { break };
        let x = &t[i + 1..q1];
        if !x.ends_with("yl") || !matches!(b.get(q1 + 1), Some(b'(' | b'[')) {
            i += 1;
            continue;
        }
        let Some(q2) = matching_close(&t[q1 + 1..]).map(|q| q + q1 + 1) else { break };
        let y = &t[q1 + 2..q2];
        if !y.ends_with("yl") || !t[q2 + 1..].starts_with("amino") {
            i += 1;
            continue;
        }
        let end = q2 + 1 + "amino".len();
        hits.push((i, i, "{".to_string()));
        hits.push((end, end, "}".to_string()));
        i = end;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// CAS `4,4'-biphenylylene`, `4,4'-biphenylene` (プライムのあるロカント) = biphenyl-4,4'-diyl
/// (プライムのない `biphenylene` は環の名前)
fn biphenylylene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits = Vec::new();
    for word in ["biphenylylene", "biphenylene"] {
        for (i, _) in t.match_indices(word) {
            if !t[..i].ends_with("'-") {
                continue;
            }
            let lst = t[..i - 1].after_last(|c: char| !(c.is_ascii_digit() || c == ',' || c == '\'' || c == 'p' || c == 'm' || c == 'o'));
            let locs = match &t[lst..i - 1] {
                "p,p'" => "4,4'",
                "m,m'" => "3,3'",
                "o,o'" => "2,2'",
                l => l,
            };
            if locs.contains(['p', 'm', 'o']) {
                continue;
            }
            if locs.split(',').count() != 2 || !locs.contains('\'') || hits.iter().any(|h: &(usize, usize, String)| h.0 <= lst && lst < h.1) {
                continue;
            }
            // `biphenylylene` の中の `biphenylene` を二重に数えない
            if word == "biphenylene" && t[..i + word.len()].ends_with("biphenylylene") {
                continue;
            }
            hits.push((lst, i + word.len(), format!("biphenyl-{locs}-diyl")));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// CAS の環の陽イオン接頭語 `(1-pyridinio)`, `(4-methylpyridinio)`, `1-methyl-2-pyridinio`, `morpholinio`
/// = `pyridin-1-ium-1-yl` など。直前の位置番号 (`2-pyridinio`) は付く位置で、電荷は環の N。
fn ring_onio(n: Normalized) -> Normalized {
    // (語, 語幹, 陽イオンの N の位置, 指示水素)
    const RINGS: &[(&str, &str, &str, &str)] = &[
        ("isoquinolinio", "isoquinolin", "2", ""),
        ("quinolinio", "quinolin", "1", ""),
        ("pyridinio", "pyridin", "1", ""),
        ("piperidinio", "piperidin", "1", ""),
        ("pyrrolidinio", "pyrrolidin", "1", ""),
        ("morpholinio", "morpholin", "4", ""),
        ("piperazinio", "piperazin", "1", ""),
        ("pyrazolio", "pyrazol", "1", ""),
        ("pyridazinio", "pyridazin", "1", ""),
        ("pyrimidinio", "pyrimidin", "1", ""),
        ("pyrazinio", "pyrazin", "1", ""),
        ("thiazolio", "thiazol", "3", ""),
        ("imidazolio", "imidazol", "3", "1H-"),
    ];
    let t = n.text.clone();
    let lower = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for &(word, stem, nloc, ih) in RINGS {
        for (i, _) in lower.match_indices(word) {
            if hits.iter().any(|h| h.0 <= i && i < h.1) {
                continue;
            }
            let before = &lower[..i];
            // 縮合名 (`[3,4-c]pyridinio`)、`benzimidazolio`、`isoquinolinio` の中の `quinolinio`、`tetrahydro...` は扱わない
            if before.ends_with(']') || before.ends_with("benz") || before.ends_with("benzo") || before.ends_with("iso") || before.ends_with("hydro") {
                continue;
            }
            let mut st = i;
            let mut at = if nloc == "3" && ih == "1H-" { "1".to_string() } else { nloc.to_string() };
            // 直前の `L-` (語の始め、括弧・空白・ハイフンの後) が付く位置
            // (`3-pyridiniopropyl`, `2-pyridinio-phenolate` の位置番号は後の母体のもの: 語が括弧で閉じるときだけ)
            let closed = matches!(b.get(i + word.len()), Some(b')' | b']' | b'}'));
            if closed && i >= 2 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() {
                let ls = i - 2;
                // (`2,6-dimethylpyridinio` の `6-` は違う: 前が `,` のときは位置番号の並び)
                if ls == 0 || matches!(b[ls - 1], b'(' | b'[' | b'{' | b' ' | b'-') {
                    at = (b[ls] as char).to_string();
                    st = ls;
                }
            }
            hits.push((st, i + word.len(), format!("{ih}{stem}-{nloc}-ium-{at}-yl")));
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// PubChem (Lexichem) の picene (トリテルペン) の名前は 12b を `6a` と書く: `(4aS,6aR,6aS,6bR,...)`,
/// `4,4,6a,6a,14b-pentamethyl`。同じロカントの組の 2 つの `6a` の片方を 12b に戻す
fn picene_double_6a(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("picen") || !lo.contains("6a") {
        return n;
    }
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i + 5 < b.len() {
        // `6a` + 任意の R/S + `,6a` (前は区切り)
        let head_ok = i == 0 || matches!(b[i - 1], b'(' | b',' | b'-' | b' ' | b'[');
        if head_ok && &t[i..i + 2] == "6a" {
            let k = i + 2 + usize::from(matches!(b.get(i + 2), Some(b'R' | b'S')));
            if b.get(k) == Some(&b',') && t[k + 1..].starts_with("6a") && !t[k + 3..].starts_with(|c: char| c.is_ascii_digit()) {
                // (前の方が 12b: 参照構造と比べて 300 件中 284 件が一致、後ろだと 71 件)
                let at = i;
                pieces.push(Piece::Src(last..at));
                pieces.push(Piece::Lit("12b", at));
                last = at + 2;
                i = k + 3;
                continue;
            }
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// PubChem の文字化け `3a(2)-deoxy`, `[1,1a(2)-biphenyl]` (′ の崩れ): 数字の後の `a(2)` は '
fn mojibake_prime(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains("a(2)") {
        return n;
    }
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 1;
    while i + 4 <= b.len() {
        // 前は数字か、すでに置き換えた ' (`2a(2)a(2)` = 2'')
        let after_digit = b[i - 1].is_ascii_digit() || i >= 4 && &t[i - 4..i] == "a(2)" && last == i;
        if after_digit && &t[i..i + 4] == "a(2)" && b.get(i + 4).is_none_or(|c| !c.is_ascii_alphanumeric() || *c == b'a') {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("'", i));
            last = i + 4;
            i += 4;
            continue;
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `Di-(2-chlorophenyl) ether`, `Tri-(p-chlorophenyl)`, `2,3-di-(2-naphthyl)`, 語頭の `Di(1-methylcyclobutyl) ether`:
/// 括弧の前の di/tri は bis/tris
fn di_bracket(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        let start_ok = i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[' | b',');
        let word_start = i == 0 || b[i - 1] == b' ';
        let mut hit = None;
        for (m, rep) in [("di", "bis"), ("tri", "tris")] {
            if !start_ok || !lo[i..].starts_with(m) {
                continue;
            }
            let k = i + m.len();
            let hy = b.get(k) == Some(&b'-') && matches!(b.get(k + 1), Some(b'(' | b'['));
            let bare = word_start && b.get(k) == Some(&b'(');
            if hy || bare {
                hit = Some((rep, k + usize::from(hy)));
            }
        }
        if let Some((rep, br)) = hit {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(rep, i));
            last = br;
            i = br;
            continue;
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// 化合物カタログ式の `5-methyl(2-furyl)`, `1-benzyl(4-piperidyl)`, `5-(2,5-dichlorophenyl)(2-furyl)`,
/// `1-phenyl(1,2,3,4-tetraazol-5-ylthio)`: 括弧の環の基は、その前に書いた (ロカント付きの) 接頭語を受ける。
/// 括弧を外して `5-methyl-2-furyl` にする。前の接頭語にロカントがなく (`dimethyl(2-pyridyl)silane`)、
/// あるいは括弧の後に文字が続く (`bis(4-chlorophenyl)(2-pyridyl)methanol`) ときは兄弟の並びなので触らない。
fn vendor_ring_brackets(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &[
        "fur", "thien", "thiophen", "pyrid", "piperid", "piperazin", "pyrrol", "pyrazol", "imidazol", "thiazol", "oxazol", "isoxazol",
        "isothiazol", "triazol", "tetrazol", "tetraazol", "pyrimid", "pyrazin", "pyridazin", "quinol", "isoquinol", "indol", "naphth",
        "morpholin", "benzimidazol", "benzothiazol", "benzoxazol", "benzofur", "benzothien", "thiadiazol", "oxadiazol", "pyran",
        "azepan", "azetidin", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl", "1,3-dithiol", "dithiol",
        "thiolan", "oxolan", "dioxolan", "pyrrolidin",
    ];
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for i in 1..b.len() {
        // `5-[(2-chlorophenyl)methyl](1,3-thiazol-2-yl)`: 前が角括弧でも
        if b[i] != b'(' || !(b[i - 1].is_ascii_lowercase() || matches!(b[i - 1], b')' | b']' | b'}')) {
            continue;
        }
        // `bis(5-phenyl-1H-1,2,4-triazol-3-yl)`: 倍数の括弧
        let lo_before = t[..i].to_ascii_lowercase();
        if ["bis", "kis", "tris", "di", "tri"].iter().any(|m| lo_before.ends_with(m)) {
            continue;
        }
        let Some(j) = (i + 1..b.len()).find(|&k| matches!(b[k], b'(' | b')' | b'[' | b']' | b'{' | b'}' | b' ')) else { continue };
        // `3-methyl([1,2,4]triazolo[3,4-b][1,3,4]thiadiazol-6-yl)`, `6-methyl(imidazo[2,1-b][1,3]thiazol-3-yl)`: 縮合名の角括弧は中に入れる
        let fused_close = if b[j] == b'[' || b[j] == b']' { matching_close(&t[i..]).map(|q| i + q).filter(|&q| b[q] == b')' && !t[i + 1..q].contains([' ', '('])) } else { None };
        let j = fused_close.unwrap_or(j);
        if b[j] != b')' || b.get(j + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let content = t[i + 1..j].to_ascii_lowercase();
        let ylish = ["yl", "ylthio", "yloxy", "ylsulfanyl", "ylsulfonyl", "ylcarbonyl", "ylmethyl", "ylamino"].iter().any(|e| content.ends_with(e));
        if fused_close.is_some() {
            // (縮合名: `...o[` を含み、位置番号付きの yl で終わる)
            if !ylish || !content.contains("o[") || !content.trim_end_matches(|c: char| c.is_ascii_alphabetic()).ends_with('-') {
                continue;
            }
        } else if content.starts_with(|c: char| c.is_ascii_digit()) {
            let Some(dash) = content.find('-') else { continue };
            let name = content[dash + 1..].trim_start_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '-');
            if !ylish || !RINGS.iter().any(|r| name.starts_with(r)) {
                continue;
            }
        } else {
            // `3-methyl(benzothiazol-2-yl)`: 位置番号のない環の名前で始まり、`-L-yl` で終わる
            let Some(name_end) = content.find('-') else { continue };
            let tail = &content[name_end + 1..];
            let loc_yl = tail.bytes().take_while(|c| c.is_ascii_digit()).count() > 0 && tail.trim_start_matches(|c: char| c.is_ascii_digit()).starts_with("-yl");
            if !ylish || !loc_yl || !RINGS.iter().any(|r| content.starts_with(r)) {
                continue;
            }
        }
        // 前の接頭語の並びの頭 (同じ括弧の深さで直前の開き括弧・空白・語頭) がロカントで始まること
        let mut depth = 0i32;
        let mut k = i;
        while k > 0 {
            match b[k - 1] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => break,
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' if depth == 0 => break,
                _ => {}
            }
            k -= 1;
        }
        if !b[k].is_ascii_digit() || k + 1 >= i {
            continue;
        }
        pieces.push(Piece::Src(last..i));
        pieces.push(Piece::Lit("-", i));
        pieces.push(Piece::Src(i + 1..j));
        last = j + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `sec-octyl` → `octan-2-yl` (sec-butyl は辞書にある)。後ろに名前が続くなら括弧で囲む
fn sec_alkyl(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "eicos"];
    let lo = n.text.to_ascii_lowercase();
    for (i, _) in lo.match_indices("sec-") {
        if i > 0 && lo.as_bytes()[i - 1].is_ascii_alphabetic() {
            continue;
        }
        let r = &lo[i + 4..];
        // 長い語幹を先に (`hexadec` を `hex` と読まない)
        let Some(stem) = STEMS.iter().filter(|st| r.starts_with(&format!("{st}yl"))).max_by_key(|st| st.len()) else { continue };
        let e = i + 4 + stem.len() + 2;
        let wrap = lo.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphabetic());
        let body = format!("{stem}an-2-yl");
        let lit = if wrap { format!("({body})") } else { body };
        return sec_alkyl(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(e..n.text.len())]));
    }
    n
}

/// `3(2H)pyridazinone`: 指示水素の括弧の後のハイフンの抜け → `3(2H)-pyridazinone`
fn indicated_h_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(4) {
        if b[i] == b'(' && b[i - 1].is_ascii_digit() {
            let mut j = i + 1;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j > i + 1 && b.get(j) == Some(&b'H') && b.get(j + 1) == Some(&b')') && b.get(j + 2).is_some_and(|c| c.is_ascii_lowercase()) {
                let e = j + 2;
                // ロカントだけが前にある (`6-...-3(2H)pyridazinone`, 語頭の `3(2H)pyridazinone`)
                let mut s0 = i - 1;
                while s0 > 0 && b[s0 - 1].is_ascii_digit() {
                    s0 -= 1;
                }
                if s0 == 0 || matches!(b[s0 - 1], b'-' | b' ' | b'(') {
                    return indicated_h_hyphen(assemble(&n, &[Piece::Src(0..e), Piece::Lit("-", e), Piece::Src(e..t.len())]));
                }
            }
        }
    }
    n
}

/// `ethane-1,2-diylbis(diphenylphosphine oxide)`, `1,4-phenylenebis(diphenylphosphine oxide)`: 乗法の括弧の中の
/// 官能種類の語を外に出す → `...bis(diphenylphosphine) dioxide`
fn multiplied_phosphine_oxide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (w, out) in [(" oxide)", "oxide"), (" sulfide)", "sulfide")] {
        let Some(inner) = lo.strip_suffix(w) else { continue };
        if !inner.ends_with("phosphine") && !inner.ends_with("phosphane") && !inner.ends_with("arsine") {
            continue;
        }
        // 対応する開き括弧
        let b = lo.as_bytes();
        let mut depth = 0i32;
        let mut open = None;
        for i in (0..lo.len()).rev() {
            match b[i] {
                b')' => depth += 1,
                b'(' => {
                    depth -= 1;
                    if depth == 0 {
                        open = Some(i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        let m = if lo[..o].ends_with("bis") { "di" } else if lo[..o].ends_with("tris") { "tri" } else if lo[..o].ends_with("tetrakis") { "tetra" } else { continue };
        let k = inner.len();
        let lit = format!(") {m}{out}");
        return assemble(&n, &[Piece::Src(0..k), Piece::Lit(&lit, k)]);
    }
    n
}

/// `1-myristoyl-2-behenoyl-3-pentadecanoyl-glycerol`, `...-sn-glycerol`: ハイフンの後の glycerol も接頭語の付く母体
fn hyphen_glycerol(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for pat in ["-sn-glycerol", "-glycerol"] {
        if let Some(k) = lo.find(pat) {
            let end = k + pat.len();
            if lo[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                continue;
            }
            let pre = &lo[..k];
            if pre.ends_with("yl") || pre.ends_with(')') || pre.ends_with(']') {
                // `-sn-glycerol` は立体の決まった母体 `sn-glycerol`
                let g = if pat == "-sn-glycerol" { k + 1 } else { end - "glycerol".len() };
                return assemble(&n, &[Piece::Src(0..k), Piece::Src(g..n.text.len())]);
            }
        }
    }
    n
}

/// ステロイドと同じ扱いの骨格の母体 (テルペノイド)。語幹の部分一致で見る
const TERPENE_STEMS: &[&str] = &[
    "abiet", "podocarp", "pimar", "labd", "drim", "eudesm", "eremophil", "germacr", "guaian", "guai-", "guaia-", "cadinan", "cadina-", "cadin-", "amorphan", "amorpha-", "amorph-", "muurolan", "muurola-", "muurol-", "cycloart", "cucurbit", "trichothec", "lanost", "dammar", "kaur", "olean",
    "ursan", "urs-", "lupan", "lup-", "hopan", "hop-", "spirost", "furost", "tax-", "taxa-", "taxan", "atis", "thuj", "cedr", "picras", "spirosol", "solanid", "cevan", "gibb", "clerod", "beyer", "trachylob", "cembr", "friedel", "taraxast", "protost", "euphan", "eupha-", "tirucall", "verticill", "cassan", "cassa-", "dolabell", "ambros",
];

/// `2-methylcyclopentanoyl` → `2-methylcyclopentanecarbonyl` (OPSIN も同じ読み。番号は環のまま、1 がカルボニルの付く炭素)
fn cycloalkanoyl(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for stem in ["cyclopropan", "cyclobutan", "cyclopentan", "cyclohexan", "cycloheptan", "cyclooctan"] {
        let pat = format!("{stem}oyl");
        if let Some(i) = lo.find(&pat) {
            let j = i + stem.len();
            return cycloalkanoyl(assemble(&n, &[Piece::Src(0..j), Piece::Lit("ecarbon", j), Piece::Src(j + 1..n.text.len())]));
        }
    }
    n
}

/// 乗法命名の `1,1'-(1,4-phenylene)bis-ethanone` → `bis(ethanone)` (語の終わりまでが単位)
fn bis_hyphen_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for m in [")bis-", ")tris-", "]bis-", "]tris-"] {
        let Some(i) = t.find(m) else { continue };
        let s = i + m.len();
        let e = t[s..].find(' ').map_or(t.len(), |x| x + s);
        let w = &t[s..e];
        if w.len() < 4 || !w.bytes().all(|c| c.is_ascii_lowercase()) {
            continue;
        }
        let pieces = [Piece::Src(0..s - 1), Piece::Lit("(", s - 1), Piece::Src(s..e), Piece::Lit(")", e), Piece::Src(e..t.len())];
        return assemble(&n, &pieces);
    }
    n
}

/// `imidazole-2,5(1H,3H)diimine`, `2,4(3H,5H)pyrimidinedione`: 付加水素の括弧の後のハイフンの抜け
/// (句読点を全部落とした名前 `78dihydro4Hcyclopenta(45)...` は扱わない: 名前にコンマかハイフンがあること)
fn added_h_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains(',') || !t.contains('-') {
        return n;
    }
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        if c != b'(' || i == 0 || !b[i - 1].is_ascii_digit() {
            continue;
        }
        let Some(off) = b[i + 1..].iter().position(|&c| c == b')') else { continue };
        let j = i + 1 + off;
        let inner = &t[i + 1..j];
        let ok = !inner.is_empty() && inner.split(',').all(|x| x.ends_with('H') && x[..x.len() - 1].trim_end_matches(|c: char| c.is_ascii_lowercase() || c == '\'').chars().all(|c| c.is_ascii_digit()) && x.len() >= 2);
        if ok && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            hits.push(j + 1);
        }
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces = Vec::new();
    let mut last = 0;
    for h in hits {
        pieces.push(Piece::Src(last..h));
        pieces.push(Piece::Lit("-", h));
        last = h;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `...-2-phenyl` / `2-pyrimidin-2-yl`: 直前が 2 位に付いた括弧なしの ...yl 基か。
fn yl_thio_at_2(pre: &str) -> bool {
    if !pre.ends_with("yl") {
        return false;
    }
    let seg = &pre[pre.rfind([')', ']', '(', '[', ' ']).map_or(0, |k| k + 1)..];
    let b = seg.as_bytes();
    (0..b.len()).any(|p| {
        seg[p..].starts_with("2-") && (p == 0 || b[p - 1] == b'-') && !seg[p + 2..].starts_with("yl") && !seg[p + 2..].contains("yl-") && seg[p + 2..].starts_with(|c: char| c.is_ascii_alphabetic())
    })
}

/// `2-ethylhexoxy`, `octa-3,5,7-trienoxy`: 鎖の語幹 + oxy の縮約を `...yloxy` にする
/// (`hexoxy` だけなら接頭語で読めるが、前に接頭語・ロカントがつくと母体として読む必要がある)。
fn alkoxy_contraction(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const STEMS: &[&str] = &[
        "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec",
        "nonadec", "icos", "eicos", "henicos", "docos", "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos", "nonacos",
        "triacont", "hentriacont", "dotriacont", "tetratriacont", "hexatriacont", "ethen", "propen",
    ];
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("oxy") {
        let head = &lo[..i];
        let stem_hit = STEMS.iter().any(|st| {
            head.ends_with(st) && {
                // 語幹の前は語の切れ目か接頭語 (`2-ethylhexoxy`, `(octoxy)`): 前の文字が英字なら
                // `cyclohexoxy` などは除かない。`phenoxy` などの他の語は語幹が合わない
                let k = head.len() - st.len();
                k == 0
                    || !lo.as_bytes()[k - 1].is_ascii_alphabetic()
                    || head[..k].ends_with("yl")
                    || head[..k].ends_with("cyclo")
                    || (st.ends_with("en") && ["fluoro", "chloro", "bromo", "iodo"].iter().any(|h| head[..k].ends_with(h)))
            }
        });
        // `(2-phenoxyethynoxy)`, `(2-aminoethynoxy)`
        let stem_hit = stem_hit || head.ends_with("ethyn") && !head.ends_with("methyn");
        // `(cyclopropoxy)`: cyclo + propoxy と読まれないように
        let stem_hit = stem_hit || head.ends_with("cycloprop") || head.ends_with("cyclobut");
        // `octa-3,5,7-trienoxy`, `prop-2-ynoxy`
        let unsat = (head.ends_with("en") || head.ends_with("yn")) && {
            let h2 = head.trim_end_matches("en").trim_end_matches("yn");
            let h2 = h2.trim_end_matches("di").trim_end_matches("tri").trim_end_matches("tetra");
            h2.ends_with('-') && h2[..h2.len() - 1].ends_with(|c: char| c.is_ascii_digit())
        };
        // 後ろに語が続くとき (`2-ethylhexoxymethylsilane`) は書き換えない: 接頭語の縮約として読める
        let closed = !lo[i + 3..].starts_with(|c: char| c.is_ascii_alphabetic());
        if (stem_hit || unsat) && closed && i > last {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Map("yloxy", i..i + 3));
            last = i + 3;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `(trifluoromethyl)(4-methylphenyl) sulfone`: 括弧で並べた 2 つの基を語に分ける。
fn paired_class_groups(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const CLASS: &[&str] = &[" sulfone", " sulfoxide", " sulfide", " ether", " ketone", " selenide", " disulfide"];
    let Some(cw) = CLASS.iter().find(|c| lo.ends_with(*c)) else { return n };
    let w_end = t.len() - cw.len();
    if !t.starts_with('(') || t[..w_end].contains(' ') {
        return n;
    }
    let Some(c1) = matching_close(&t[..w_end]) else { return n };
    if t.as_bytes().get(c1 + 1) != Some(&b'(') {
        return n;
    }
    let Some(c2) = matching_close(&t[c1 + 1..w_end]).map(|k| k + c1 + 1) else { return n };
    if c2 + 1 != w_end {
        return n;
    }
    let pieces = [
        Piece::Src(1..c1),
        Piece::Lit(" ", c1),
        Piece::Src(c1 + 2..c2),
        Piece::Src(w_end..t.len()),
    ];
    assemble(&n, &pieces)
}

/// 慣用の句 (`ethylene glycol`, `molecular hydrogen`) を体系名にする。
fn trivial_phrases(n: Normalized) -> Normalized {
    const PHRASES: &[(&str, &str)] = &[
        ("dodecaethylene glycol", "3,6,9,12,15,18,21,24,27,30,33-undecaoxapentatriacontane-1,35-diol"),
        ("undecaethylene glycol", "3,6,9,12,15,18,21,24,27,30-decaoxadotriacontane-1,32-diol"),
        ("decaethylene glycol", "3,6,9,12,15,18,21,24,27-nonaoxanonacosane-1,29-diol"),
        ("nonaethylene glycol", "3,6,9,12,15,18,21,24-octaoxahexacosane-1,26-diol"),
        ("octaethylene glycol", "3,6,9,12,15,18,21-heptaoxatricosane-1,23-diol"),
        ("heptaethylene glycol", "3,6,9,12,15,18-hexaoxaicosane-1,20-diol"),
        ("hexaethylene glycol", "3,6,9,12,15-pentaoxaheptadecane-1,17-diol"),
        ("pentaethylene glycol", "3,6,9,12-tetraoxatetradecane-1,14-diol"),
        ("tetraethylene glycol", "3,6,9-trioxaundecane-1,11-diol"),
        ("triethylene glycol", "3,6-dioxaoctane-1,8-diol"),
        ("glycerol", "propane-1,2,3-triol"),
        ("diethylene glycol", "2,2'-oxydiethanol"),
        ("ethylene glycol", "ethane-1,2-diol"),
        ("hexapropylene glycol", "2-(2-{2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propoxy}propoxy)propan-1-ol"),
        ("pentapropylene glycol", "2-(2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propoxy)propan-1-ol"),
        ("tetrapropylene glycol", "2-{2-[2-(2-hydroxypropoxy)propoxy]propoxy}propan-1-ol"),
        ("tripropylene glycol", "2-[2-(2-hydroxypropoxy)propoxy]propan-1-ol"),
        ("dipropylene glycol", "2-(2-hydroxypropoxy)propan-1-ol"),
        ("neopentyl glycol", "2,2-dimethylpropane-1,3-diol"),
        ("propylene glycol", "propane-1,2-diol"),
        // `glycol monobutyl ether`, `glycol diglycidyl ether`
        ("glycol", "ethane-1,2-diol"),
        ("chloroform", "trichloromethane"),
        ("isobutanol", "2-methylpropan-1-ol"),
        ("tert-butanol", "2-methylpropan-2-ol"),
        ("propargyl alcohol", "prop-2-yn-1-ol"),
        ("tiglic acid", "(2E)-2-methylbut-2-enoic acid"),
        ("tiglic anhydride", "(2E)-2-methylbut-2-enoic anhydride"),
        ("angelic acid", "(2Z)-2-methylbut-2-enoic acid"),
        ("angelic anhydride", "(2Z)-2-methylbut-2-enoic anhydride"),
        ("acetoin", "3-hydroxybutan-2-one"),
        ("spermine", "N,N'-bis(3-aminopropyl)butane-1,4-diamine"),
        ("spermidine", "N-(3-aminopropyl)butane-1,4-diamine"),
        ("maleimide", "1H-pyrrole-2,5-dione"),
        ("veratrole", "1,2-dimethoxybenzene"),
        ("tetralin", "1,2,3,4-tetrahydronaphthalene"),
        ("maleic anhydride", "furan-2,5-dione"),
        ("citraconic anhydride", "3-methylfuran-2,5-dione"),
        ("homophthalic anhydride", "1H-isochromene-1,3(4H)-dione"),
        ("diglycolic anhydride", "1,4-dioxane-2,6-dione"),
        ("lauric anhydride", "dodecanoic anhydride"),
        ("myristic anhydride", "tetradecanoic anhydride"),
        ("palmitic anhydride", "hexadecanoic anhydride"),
        ("stearic anhydride", "octadecanoic anhydride"),
        ("oleic anhydride", "(9Z)-octadec-9-enoic anhydride"),
        ("palmitoleic anhydride", "(9Z)-hexadec-9-enoic anhydride"),
        ("maleic acid", "(2Z)-but-2-enedioic acid"),
        ("fumaric acid", "(2E)-but-2-enedioic acid"),
        ("caffeic acid", "(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoic acid"),
        ("ferulic acid", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoic acid"),
        ("sinapic acid", "(2E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-enoic acid"),
        ("citric acid", "2-hydroxypropane-1,2,3-tricarboxylic acid"),
        ("mellitic acid", "benzenehexacarboxylic acid"),
        ("lauric acid", "dodecanoic acid"),
        ("myristic acid", "tetradecanoic acid"),
        ("palmitic acid", "hexadecanoic acid"),
        ("stearic acid", "octadecanoic acid"),
        ("oleic acid", "(9Z)-octadec-9-enoic acid"),
        ("hexamethyldisilazane", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine"),
        ("dibenzo-p-dioxin", "dibenzo[b,e][1,4]dioxine"),
        ("racemic-", "rac-"),
        ("racemic ", "rac-"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut i = 0;
    let mut last = 0;
    while i < lo.len() {
        let boundary = i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphanumeric();
        let hit = boundary.then(|| PHRASES.iter().find(|(f, _)| lo[i..].starts_with(f) && (!f.ends_with(|c: char| c.is_ascii_alphabetic()) || !lo[i + f.len()..].starts_with(|c: char| c.is_ascii_alphabetic())))).flatten();
        // `1-((9Z)-octadec-9-enoyl)glycerol`: 括弧の後の glycerol は接頭語の付く母体 (O の位置)
        let hit = hit.filter(|(f, _)| !(*f == "glycerol" && i > 0 && (matches!(lo.as_bytes()[i - 1], b')' | b']') || lo[..i].ends_with("sn-") || lo[..i].ends_with("rac-"))));
        if let Some((f, r)) = hit {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(r, i));
            i += f.len();
            last = i;
        } else {
            i += 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `9,9'-spirobi[fluorene]` → `spiro[fluorene-9,9'-fluorene]`。
/// von Baeyer / スピロ記述子のまわりの空白・ハイフンと区切りのコンマ:
/// `bicyclo [3.1.0] hexane`, `bicyclo-[4,2,0]octane`, `spiro [4.5]decane` → `bicyclo[3.1.0]hexane`。
/// コンマを点にするのは数字 3 つ (bicyclo) か 2 つ (spiro) のときだけ (上付きのコンマと区別)。
fn vb_descriptor_spacing(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let mut cands: Vec<usize> = Vec::new();
    for kw in ["cyclo", "spiro"] {
        let mut s = 0;
        while let Some(k) = lo[s..].find(kw) {
            cands.push(s + k + kw.len());
            s += k + kw.len();
        }
    }
    cands.sort_unstable();
    for e in cands {
        let mut o = e;
        if matches!(b.get(o), Some(b' ' | b'-')) {
            o += 1;
        }
        let paren = b.get(o) == Some(&b'(');
        if b.get(o) != Some(&b'[') && !paren {
            continue;
        }
        let Some(c) = t[o..].find(if paren { ')' } else { ']' }).map(|x| x + o) else { continue };
        let inner = &t[o + 1..c];
        // `tricyclo[6,2,1,0(2,6)]decane`: 括弧の外のコンマは点
        if !paren && !inner.contains('.') && inner.contains(",0(") && inner.bytes().all(|x| x.is_ascii_digit() || matches!(x, b',' | b'(' | b')')) {
            let mut d = 0i32;
            let new: String = inner
                .chars()
                .map(|x| {
                    d += i32::from(x == '(') - i32::from(x == ')');
                    if x == ',' && d == 0 { '.' } else { x }
                })
                .collect();
            let pieces = vec![Piece::Src(0..o + 1), Piece::Lit(&new, o + 1), Piece::Src(c..t.len())];
            return vb_descriptor_spacing(assemble(&n, &pieces));
        }
        if inner.is_empty() || !inner.bytes().all(|x| x.is_ascii_digit() || x == b'.' || x == b',') {
            continue;
        }
        // CAS の丸括弧 `spiro(3.4)octane` は点で区切った数字のときだけ
        if paren && (!inner.contains('.') || !b.get(c + 1).is_some_and(|x| x.is_ascii_lowercase())) {
            continue;
        }
        let parts: Vec<&str> = inner.split(',').collect();
        let comma_dots = !inner.contains('.') && (parts.len() == 3 || (parts.len() == 2 && lo[..e].ends_with("spiro")));
        let space_after = b.get(c + 1) == Some(&b' ') && b.get(c + 2).is_some_and(|x| x.is_ascii_lowercase());
        if o == e && !comma_dots && !space_after && !paren {
            continue;
        }
        let new_inner = if comma_dots { inner.replace(',', ".") } else { inner.to_string() };
        let lit = format!("[{new_inner}]");
        let rest = if space_after { c + 2 } else { c + 1 };
        let pieces = vec![Piece::Src(0..e), Piece::Lit(&lit, o), Piece::Src(rest..t.len())];
        return vb_descriptor_spacing(assemble(&n, &pieces));
    }
    n
}

/// 上付きのない古い von Baeyer・スピロの書き方: `tricyclo[6.2.1.0,2,6]`, `tricyclo[4.4.0.0(4,9)]` →
/// `0^2,6`。`dispiro[2.1.2.4]` (1979 SP-2: 末端環・中の環の片側・末端環・もう片側) →
/// `dispiro[2.1.2^5.4^3]`。
fn vb_old_superscripts(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for kw in ["cyclo[", "spiro["] {
        let mut s = 0;
        while let Some(k) = lo[s..].find(kw) {
            let o = s + k + kw.len() - 1;
            s = o + 1;
            let Some(c) = t[o..].find(']').map(|x| x + o) else { continue };
            let inner = &t[o + 1..c];
            if inner.is_empty() || !inner.bytes().all(|x| x.is_ascii_digit() || matches!(x, b'.' | b',' | b'(' | b')')) {
                continue;
            }
            let parts: Vec<&str> = inner.split('.').collect();
            let num = |x: &str| -> Option<u32> { (!x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())).then(|| x.parse().ok()).flatten() };
            let new_inner = if kw == "spiro[" {
                if !lo[..o].ends_with("dispiro") || parts.len() != 4 {
                    continue;
                }
                let Some(v) = parts.iter().map(|p| num(p)).collect::<Option<Vec<u32>>>() else { continue };
                // PubChem の上付きを詰めた形 `dispiro[4.2.48.25]` (= 4.2.4^8.2^5) はそのまま
                let compact = |p: &str, sup: u32| p.len() > sup.to_string().len() && p.ends_with(&sup.to_string());
                if compact(parts[2], v[0] + v[1] + 2) && compact(parts[3], v[0] + 1) {
                    continue;
                }
                format!("{}.{}.{}^{}.{}^{}", v[0], v[1], v[2], v[0] + v[1] + 2, v[3], v[0] + 1)
            } else {
                if parts.len() < 4 {
                    continue;
                }
                let mut changed = false;
                let mut out: Vec<String> = parts[..3].iter().map(|x| x.to_string()).collect();
                for p in &parts[3..] {
                    let q: Vec<&str> = p.split(',').collect();
                    if q.len() == 3 && q.iter().all(|x| num(x).is_some()) {
                        out.push(format!("{}^{},{}", q[0], q[1], q[2]));
                        changed = true;
                    } else if let Some((a, rest)) = p.split_once('(') {
                        let Some(inside) = rest.strip_suffix(')') else { break };
                        let r: Vec<&str> = inside.split(',').collect();
                        if num(a).is_none() || r.len() != 2 || r.iter().any(|x| num(x).is_none()) {
                            break;
                        }
                        out.push(format!("{a}^{},{}", r[0], r[1]));
                        changed = true;
                    } else {
                        out.push(p.to_string());
                    }
                }
                if !changed || out.len() != parts.len() {
                    continue;
                }
                out.join(".")
            };
            let lit = format!("[{new_inner}]");
            let pieces = vec![Piece::Src(0..o), Piece::Lit(&lit, o), Piece::Src(c + 1..t.len())];
            return vb_old_superscripts(assemble(&n, &pieces));
        }
    }
    n
}

/// ChemDraw の λ が l に化けたもの `4l5-dinaphtho[2,1-d:1',2'-f][1,3,2]dioxaphosphepine` → `4lambda5-`
fn l_lambda(n: Normalized) -> Normalized {
    let b = n.text.as_bytes();
    let hit = (1..b.len().saturating_sub(2)).find(|&i| {
        let k = b[..i].iter().rposition(|c| !c.is_ascii_digit()).map_or(0, |x| x + 1);
        b[i] == b'l' && k < i && (k == 0 || matches!(b[k - 1], b'-' | b',' | b'(' | b'[' | b' ')) && matches!(b[i + 1], b'3'..=b'8') && matches!(b[i + 2], b'-' | b',')
    });
    match hit {
        Some(i) => l_lambda(assemble(&n, &[Piece::Src(0..i), Piece::Lit("lambda", i), Piece::Src(i + 1..n.text.len())])),
        None => n,
    }
}

/// `tert-butyl(2aR)-7-bromo-…-carboxylate`: エステルのアルキルと、酸の名前の先頭の立体記述子の間の空白がない
fn glued_ester_stereo(n: Normalized) -> Normalized {
    let t = &n.text;
    let Some(o) = t.find('(') else { return n };
    let lo = t[..o].to_ascii_lowercase();
    if !["methyl", "ethyl", "propyl", "isopropyl", "butyl", "tert-butyl", "t-butyl", "benzyl", "allyl"].contains(&lo.as_str()) || !t.ends_with("ate") || t.contains(' ') {
        return n;
    }
    let Some(c) = t[o..].find(")-").map(|x| x + o) else { return n };
    let desc = |x: &str| {
        let x = x.trim_start_matches(|c: char| c.is_ascii_digit());
        let x = x.strip_prefix(|c: char| ('a'..='h').contains(&c)).unwrap_or(x);
        matches!(x.trim_start_matches(|c: char| c == '\'' || c.is_ascii_digit()), "R" | "S" | "E" | "Z")
    };
    if !t[o + 1..c].split(',').all(desc) {
        return n;
    }
    assemble(&n, &[Piece::Src(0..o), Piece::Lit(" ", o), Piece::Src(o..t.len())])
}

/// 縮合名の角括弧のまわりの余分なハイフン: `[1,2,4]-triazolo-[3,4-b][1,3,4]-thiadiazole`
/// → `[1,2,4]triazolo[3,4-b][1,3,4]thiadiazole`。`]-` は中身が数字とコンマだけで後ろが英小文字、
/// `o-[` は中身が縮合記述子 (`3,4-b`, `b`) のとき。
fn fusion_bracket_hyphens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(1) {
        // `6,7-dihydro-1H, 5H-pyrido[1,2,3-de]quinoxaline`: 指示水素の並びの中の空白
        if b[i] == b' ' && i > 2 && b[i - 1] == b',' && b[i - 2] == b'H' && b[i - 3].is_ascii_digit() {
            let k = i + 1 + b[i + 1..].iter().take_while(|c| c.is_ascii_digit()).count();
            if k > i + 1 && t[k..].starts_with("H-") {
                return fusion_bracket_hyphens(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 1..t.len())]));
            }
        }
        if b[i] != b'-' {
            continue;
        }
        if b[i - 1] == b']' && b[i + 1].is_ascii_lowercase() {
            let Some(o) = t[..i - 1].rfind('[') else { continue };
            let inner = &t[o + 1..i - 1];
            if !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',') && inner.contains(',') {
                return fusion_bracket_hyphens(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 1..t.len())]));
            }
        }
        // `cyclopenta-[1,2-c:3,4-c']dipyrazole` も
        let cyclo = || t[..i].rfind("cyclo").is_some_and(|k| i - k > 8 && t[k..i].ends_with('a') && t[k..i].bytes().all(|c| c.is_ascii_lowercase()));
        if b[i + 1] == b'[' && (b[i - 1] == b'o' || cyclo()) {
            let Some(c) = t[i + 1..].find(']').map(|x| x + i + 1) else { continue };
            let inner = &t[i + 2..c];
            let letters = inner.rsplit('-').next().unwrap_or("");
            // (`pyrrolo-[3,2,1-jk][1,4]benzodiazepine`: 続いた文字も)
            let desc = !letters.is_empty() && letters.split(',').all(|x| {
                    let x = x.trim_end_matches('\'');
                    !x.is_empty() && x.bytes().all(|c| c.is_ascii_lowercase()) && x.as_bytes().windows(2).all(|w| w[1] == w[0] + 1)
                });
            if desc && inner.bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() || matches!(c, b',' | b'-' | b'\'' | b':')) {
                return fusion_bracket_hyphens(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 1..t.len())]));
            }
        }
    }
    n
}

fn spirobi(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("spirobi[") else { return n };
    let b = t.as_bytes();
    let mut depth = 0;
    let mut j = None;
    for (k, &c) in b.iter().enumerate().skip(i + 7) {
        match c {
            b'[' => depth += 1,
            b']' => {
                depth -= 1;
                if depth == 0 {
                    j = Some(k);
                    break;
                }
            }
            _ => {}
        }
    }
    let Some(j) = j else { return n };
    // 前のロカント `9,9'-`
    if i < 2 || b[i - 1] != b'-' {
        return n;
    }
    let mut k = i - 1;
    while k > 0 && (b[k - 1].is_ascii_alphanumeric() || matches!(b[k - 1], b',' | b'\'')) {
        k -= 1;
    }
    let locs = &t[k..i - 1];
    if !locs.contains(',') || !locs.contains('\'') || !locs.as_bytes()[0].is_ascii_digit() {
        return n;
    }
    let x = &t[i + 8..j];
    // `2,2-difluoro-2lambda6,2'-spirobi[[1,3,2]benzodioxathiole]`: λ はスピロ原子のもの
    // → `2,2-difluoro-2lambda6-spiro[…-2,2'-…]`
    let lam = locs.split(',').next().filter(|l| l.contains("lambda") && !l.contains('\'')).map(str::to_string);
    let plain = locs.split(',').map(|l| l.split("lambda").next().unwrap_or(l)).collect::<Vec<_>>().join(",");
    let lit = match lam {
        Some(l) => format!("{l}-spiro[{x}-{plain}-{x}]"),
        None => format!("spiro[{x}-{locs}-{x}]"),
    };
    let pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(j + 1..t.len())];
    // (`7-(9,9'-spirobi[fluoren]-2-yl)-9,9'-spirobi[fluoren]-2-amine`)
    spirobi(assemble(&n, &pieces))
}

/// 文字列の断片 (元のバイト範囲か、置き換えの文字列と対応させる位置/範囲)。
enum Piece<'a> {
    Src(std::ops::Range<usize>),
    Lit(&'a str, usize),
    Map(&'a str, std::ops::Range<usize>),
}

fn assemble(n: &Normalized, pieces: &[Piece]) -> Normalized {
    let mut text = String::new();
    let mut to_orig = Vec::new();
    let mut to_orig_end = Vec::new();
    let last_idx = n.to_orig.len().saturating_sub(1);
    for (pi, p) in pieces.iter().enumerate() {
        match p {
            Piece::Src(r) => {
                text.push_str(&n.text[r.clone()]);
                to_orig.extend_from_slice(&n.to_orig[r.clone()]);
                to_orig_end.extend_from_slice(&n.to_orig_end[r.clone()]);
            }
            Piece::Map(s, r) => {
                text.push_str(s);
                let (o_start, o_end) = if r.start < r.end {
                    (n.to_orig[r.start.min(last_idx)], n.to_orig_end[(r.end - 1).min(last_idx)])
                } else {
                    let k = r.start.min(last_idx);
                    (n.to_orig[k], n.to_orig_end[k])
                };
                to_orig.extend(std::iter::repeat_n(o_start, s.len()));
                to_orig_end.extend(std::iter::repeat_n(o_end, s.len()));
            }
            Piece::Lit(s, at) => {
                text.push_str(s);
                // 直前の Src の終端と直後の Src の始端のあいだに置き換えられた区間があれば、
                // その区間全体をこのリテラルの元範囲として引き継ぐ (区切り記号 1 文字に潰れないようにする)
                let prev_end = pieces[..pi].iter().rev().find_map(|x| match x {
                    Piece::Src(r) => Some(r.end),
                    Piece::Lit(_, _) | Piece::Map(_, _) => None,
                }).unwrap_or(0);
                let next_start = pieces[pi + 1..].iter().find_map(|x| match x {
                    Piece::Src(r) => Some(r.start),
                    Piece::Lit(_, _) | Piece::Map(_, _) => None,
                }).unwrap_or(n.text.len());
                let (o_start, o_end) = if prev_end < next_start && *at >= prev_end && *at <= next_start {
                    let mut a = prev_end;
                    let mut b = next_start;
                    let bytes = n.text.as_bytes();
                    while a < b && matches!(bytes[a], b'-' | b',' | b' ') && !s.as_bytes().starts_with(&[bytes[a]]) {
                        a += 1;
                    }
                    while a < b && matches!(bytes[b - 1], b'-' | b',' | b' ') && !s.as_bytes().ends_with(&[bytes[b - 1]]) {
                        b -= 1;
                    }
                    if a < b {
                        (n.to_orig[a.min(last_idx)], n.to_orig_end[(b - 1).min(last_idx)])
                    } else {
                        let k = (*at).min(last_idx);
                        (n.to_orig[k], n.to_orig_end[k])
                    }
                } else {
                    let k = (*at).min(last_idx);
                    (n.to_orig[k], n.to_orig_end[k])
                };
                to_orig.extend(std::iter::repeat_n(o_start, s.len()));
                to_orig_end.extend(std::iter::repeat_n(o_end, s.len()));
            }
        }
    }
    to_orig.push(*n.to_orig.last().unwrap_or(&0));
    to_orig_end.push(*n.to_orig_end.last().unwrap_or(&0));
    Normalized { text, to_orig, to_orig_end }
}

/// 括弧の外の `sep` で分ける (バイト範囲)。
fn split_top(t: &str, sep: &str) -> Vec<std::ops::Range<usize>> {
    let b = t.as_bytes();
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut st = 0;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // CAS の閉じていない置換基の部分 `bis(4-methyl-, dichloride` の後でも切る
        if (depth == 0 || depth == 1 && i > 0 && b[i - 1] == b'-' && sep == ", ") && t[i..].starts_with(sep) {
            depth = 0;
            out.push(st..i);
            i += sep.len();
            st = i;
            continue;
        }
        i += 1;
    }
    out.push(st..b.len());
    out
}

/// CAS の倒置名 `Decanal, 10-fluoro-`, `Pyridine, 3-fluoro-, 1-oxide`,
/// `Benzoic acid, 4-methyl-, ethyl ester`, `X acid methyl ester` を普通の順に直す。
/// 閉じていない ( で終わる置換基の部分 (`bis(4-chloro-`)。
fn open_bracket(x: &str) -> bool {
    let mut depth = 0i32;
    for c in x.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
    }
    depth == 1 && x.ends_with('-')
}

/// アミドの語の N 置換基 `(2-hydroxy-ethyl)-methyl` を最上位の `-` で分ける。
/// 分けた各部分は括弧で包まれているか、数字を含まない `...yl` であること。
/// (`acid methoxy-methyl-amide` (Weinreb アミド) の methoxy も 1 つの置換基)
fn amide_n_parts(r: &str) -> Vec<(usize, usize)> {
    let b = r.as_bytes();
    let mut depth = 0i32;
    let mut cuts: Vec<usize> = vec![];
    // `propyl-tert-butyl`: `tert-`, `sec-` の後のハイフンは基の中
    let prefix = |i: usize| ["tert", "sec"].iter().any(|w| r[..i].strip_suffix(w).is_some_and(|h| h.is_empty() || h.ends_with('-')));
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i + 1 < b.len() && (b[i + 1].is_ascii_lowercase() || matches!(b[i + 1], b'(' | b'[')) && !prefix(i) => cuts.push(i),
            _ => {}
        }
    }
    let mut parts = vec![];
    let mut last = 0;
    for c in cuts.into_iter().chain(std::iter::once(b.len())) {
        parts.push((last, c));
        last = c + 1;
    }
    let ok = |&(a, e): &(usize, usize)| {
        let x = &r[a..e];
        !x.is_empty() && (matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1) || (x.ends_with("yl") || x.ends_with("oxy")) && !x.strip_prefix("tert-").or_else(|| x.strip_prefix("sec-")).unwrap_or(x).contains(|c: char| c.is_ascii_digit() || c == '-'))
    };
    if parts.len() >= 2 && parts.iter().all(ok) {
        parts
    } else {
        vec![]
    }
}

/// 先頭の括弧に対応する閉じ括弧の位置。
fn matching_close(x: &str) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in x.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// `2,2'-bithiophene-5,5'-diyldimethanol`: 乗法命名の結合子になる環集合を括弧で囲む
/// (`[2,2'-bithiophene]-5,5'-diyl`)。
fn bracket_assembly_diyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (k, _) in lo.match_indices("'-bi") {
        // 前のロカント `2,2` の始まり
        let mut s = k;
        while s > 0 && (b[s - 1].is_ascii_digit() || b[s - 1] == b',' || b[s - 1] == b'\'') {
            s -= 1;
        }
        // `bis(oxy[1,1'-biphenyl]-2,5-diyl)`: 連結基の続き
        let linked = s > 1 && b[s - 1] == b'-' && ["oxy", "sulfanediyl", "azanediyl", "methylene", "phenylene", "carbonyl", "sulfonyl", "sulfinyl", "-diyl"].iter().any(|w| lo[..s - 1].ends_with(w));
        // `[…-diylbis[(phenylazanediyl)[1,1'-biphenyl]-4',4-diyl] …`
        let glued = s > 1 && ["diyl)", "diyl]", "diyl}", "ylene)", "ylene]"].iter().any(|w| lo[..s].ends_with(w));
        if s == k || s < last || !(s == 0 || linked || glued || matches!(b[s - 1], b'(' | b'[' | b'{' | b' ')) || !lo[s..k].contains(',') {
            continue;
        }
        let s = if linked { s - 1 } else { s };
        // 環集合の名前の終わり (`-` + ロカント + `-diyl`/`-triyl`)
        let name_start = k + 2;
        // (`5,5'-bi-1,3-thiazole-2,2'-diyl`: 環の名前の中のハイフンは飛ばす)
        let Some(dash) = lo[name_start..].match_indices('-').map(|(d, _)| d + name_start).find(|&d| {
            let q = d + 1 + b[d + 1..].iter().take_while(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')).count();
            q > d + 1 && ["-diyl", "-triyl", "-tetrayl", "-pentayl", "-hexayl"].iter().any(|w| lo[q..].starts_with(w))
        }) else {
            continue;
        };
        let ring = &lo[name_start..dash];
        if ring.contains(['(', '[', '{', ' ', ')', ']', '}']) || ring.contains('-') && !ring.starts_with("bi-") {
            continue;
        }
        // biphenyl は保持名の環: `1,1'-biphenyl-4,4'-diylbis(oxy)` → biphenyl-4,4'-diylbis(oxy)
        if &lo[name_start..dash] == "biphenyl" {
            if lo[s..k].trim_start_matches('-') == "1,1" {
                pieces.push(Piece::Src(last..s));
                last = name_start;
            }
            continue;
        }
        pieces.push(Piece::Src(last..s));
        pieces.push(Piece::Lit("[", s));
        pieces.push(Piece::Src(s + usize::from(linked)..dash));
        pieces.push(Piece::Lit("]", dash));
        last = dash;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// ロカントで始まる置換基の並び (`2-(benzyloxy)`, `2-hydroxy-5-(phenyldiazenyl)`) か。
/// 二価の基 (`…diyl`, `…ylene`) が混じれば連結の語。
fn only_substituents(s: &str) -> bool {
    let b = s.as_bytes();
    let (mut depth, mut top) = (0i32, String::new());
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => {
                // 括弧はロカントか倍数の後 (`2-(…)`, `2,5-bis(…)`, `2-tert-butyldi(methyl)…` は括弧の中だけ)
                if depth == 0 && !(top.ends_with('-') || ["bis", "tris", "di", "tri"].iter().any(|m| top.ends_with(&format!("-{m}")))) {
                    return false;
                }
                depth += 1;
            }
            b')' | b']' | b'}' => {
                depth -= 1;
                let inner = s[..i].trim_end_matches([')', ']', '}']);
                if depth == 0 && ["diyl", "ylene", "ylidene"].iter().any(|w| inner.ends_with(w)) {
                    return false;
                }
            }
            _ if depth == 0 => top.push(c as char),
            _ => {}
        }
    }
    depth == 0 && b.first().is_some_and(u8::is_ascii_digit) && !["diyl", "ylene", "ylidene", "imino", "azo"].iter().any(|w| top.contains(w))
}

/// `N,N-dimethyl-p-phenylenediamine`, `N,N'-diphenyl-1,4-phenylenediamine` → `N,N-dimethylbenzene-1,4-diamine`
/// (phenylene は二価の基なので N のロカントを持てない)
fn phenylenediamine(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let Some(k) = lo.find("phenylenediamine") else { return n };
    let end = k + "phenylenediamine".len();
    if b.get(end).is_some_and(|c| c.is_ascii_alphanumeric()) || k < 2 || b[k - 1] != b'-' {
        return n;
    }
    let st = lo[..k - 1].after_last(|c: char| !(c.is_ascii_alphanumeric() || c == ','));
    let locs = match &lo[st..k - 1] {
        "o" | "ortho" => "1,2",
        "m" | "meta" => "1,3",
        "p" | "para" => "1,4",
        x if x.len() == 3 && x.as_bytes()[1] == b',' && x.as_bytes()[0].is_ascii_digit() && x.as_bytes()[2].is_ascii_digit() => x,
        _ => return n,
    };
    // 前の置換基との間のハイフンは落とす
    let cut = if st >= 2 && b[st - 1] == b'-' && (b[st - 2].is_ascii_alphabetic() || matches!(b[st - 2], b')' | b']' | b'}')) { st - 1 } else { st };
    let lit = format!("benzene-{locs}-diamine");
    assemble(&n, &[Piece::Src(0..cut), Piece::Lit(&lit, st), Piece::Src(end..n.text.len())])
}

/// 置換基の付いた phenylene `(2-methyl-1,4-phenylene)bis(...)`, `2,3,5,6-tetramethyl-1,4-phenylenediboronic acid`:
/// `benzene-1,4-diyl` にする (phenylene は置換基を持たない二価の基としてしか読まないので)。
/// 括弧に入っていなければ括弧で囲む。
fn substituted_phenylene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("phenylene") {
        let k = from + off;
        from = k + "phenylene".len();
        if lo[from..].starts_with("di") && lo[from..].starts_with("diyl") {
            continue;
        }
        // 直前の `1,4-`
        if k < 5 || b[k - 1] != b'-' {
            continue;
        }
        let ls = t[..k - 1].after_last(|c: char| !(c.is_ascii_digit() || c == ','));
        let locs = &t[ls..k - 1];
        if locs.split(',').count() != 2 || locs.split(',').any(|x| x.is_empty()) || ls < 2 || b[ls - 1] != b'-' {
            continue;
        }
        // 直前は置換基の接頭語 (`2-methyl-`, `2,5-dichloro-`, `tetramethyl-`)。`imino-p-phenyleneimino`,
        // `tetramethylenedi-p-phenylene` のような連結の語は除く
        const SUBS: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "chloro", "bromo", "fluoro", "iodo", "nitro", "methoxy", "ethoxy", "hydroxy", "cyano", "phenyl", "isopropyl", "tert-butyl", "deuterio", "tritio", "sulfo", "phosphono"];
        let w0 = lo[..ls - 1].after_last(|c: char| !c.is_ascii_lowercase());
        let chunk = &lo[w0..ls - 1];
        let chunk = ["di", "tri", "tetra", "bis"].iter().find_map(|m| chunk.strip_prefix(m)).unwrap_or(chunk);
        // `[2-(benzyloxy)-1,4-phenylene]dimethanol`, `(3-amino-1,2-phenylene)…`: 括弧の中がロカントで始まる
        // 置換基だけのとき (連結の語は `…diyl`, `…ylene` で終わるか、括弧の前にロカントがない)
        let listed = SUBS.contains(&chunk);
        let wide = matches!(b[ls - 2], b')' | b']' | b'}') || !["carbonyl", "sulfonyl", "sulfinyl", "ylene"].iter().any(|w| chunk.ends_with(w)) && ["yl", "oxy", "amino", "amido", "ido", "nato", "oso", "yano"].iter().any(|w| chunk.ends_with(w));
        if !listed && !wide {
            continue;
        }
        // 置換基の始まり: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut st = 0;
        for x in (0..ls).rev() {
            match b[x] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    st = x + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b',' if depth == 0 && b[x] == b' ' => {
                    st = x + 1;
                    break;
                }
                _ => {}
            }
        }
        // (`3,6-dicyclopentyl-1,2-phenylene dibenzoate`: エステルのアルコールの語)
        let own_word = (st == 0 || b[st - 1] == b' ') && b.get(from) == Some(&b' ');
        if !listed && !((st > 0 && matches!(b[st - 1], b'(' | b'[' | b'{') || own_word) && only_substituents(&lo[st..ls - 1])) {
            continue;
        }
        let e = from;
        let closed = st > 0 && matches!(b[st - 1], b'(' | b'[' | b'{') && matches!(b.get(e), Some(b')' | b']' | b'}'));
        let follows_word = b.get(e).is_some_and(|c| c.is_ascii_alphabetic());
        let body = format!("{}benzene-{locs}-diyl", &t[st..ls - 1]);
        let lit = if !closed && follows_word { format!("({body})") } else { body };
        let pieces = [Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(e..t.len())];
        return substituted_phenylene(assemble(&n, &pieces));
    }
    n
}

/// アミノ酸 (母体の語幹, L の記述子, D の記述子)。
const AA: &[(&str, &str, &str)] = &[
    ("alpha-asparagin", "2S", "2R"),
    ("alpha-glutamin", "2S", "2R"),
    ("allylglycin", "2S", "2R"),
    ("glycin", "", ""),
    ("sarcosin", "", ""),
    // `glycyl-beta-alanine`, `Carbobenzyloxy-beta-alanyl-beta-alanine` (N は 3 位の窒素)
    ("beta-alanin", "", ""),
    ("phenylalanin", "S", "R"),
    ("alloisoleucin", "2S,3R", "2R,3S"),
    ("isoleucin", "2S,3S", "2R,3R"),
    ("norleucin", "2S", "2R"),
    ("leucin", "2S", "2R"),
    ("norvalin", "2S", "2R"),
    ("valin", "2S", "2R"),
    ("alanin", "2S", "2R"),
    ("homoserin", "2S", "2R"),
    ("serin", "2S", "2R"),
    ("threonin", "2S,3R", "2R,3S"),
    ("selenomethionin", "2S", "2R"),
    ("selenoethionin", "2S", "2R"),
    ("selenohomocystein", "2S", "2R"),
    ("selenocystein", "2R", "2S"),
    ("selenohomocystin", "2S,2'S", "2R,2'R"),
    ("selenocystin", "2R,2'R", "2S,2'S"),
    ("selenolanthionin", "2R,2'R", "2S,2'S"),
    ("selenocystathionin", "2R,2'S", "2S,2'R"),
    ("homocystin", "2S,2'S", "2R,2'R"),
    ("cystin", "2R,2'R", "2S,2'S"),
    ("lanthionin", "2R,2'R", "2S,2'S"),
    ("cystathionin", "2R,2'S", "2S,2'R"),
    ("methionin", "2S", "2R"),
    ("ethionin", "2S", "2R"),
    ("homocystein", "2S", "2R"),
    ("cystein", "2R", "2S"),
    ("tyrosin", "S", "R"),
    ("tryptophan", "S", "R"),
    ("histidin", "S", "R"),
    ("prolin", "2S", "2R"),
    ("lysin", "2S", "2R"),
    ("ornithin", "2S", "2R"),
    ("arginin", "2S", "2R"),
    ("asparagin", "2S", "2R"),
    ("glutamin", "2S", "2R"),
    ("citrullin", "2S", "2R"),
    ("gamma-glutam", "2S", "2R"),
    ("beta-aspart", "2S", "2R"),
    ("aspart", "2S", "2R"),
    ("glutam", "2S", "2R"),
];

/// `seleno-L-methionine` → `L-selenomethionine`。番号のない `Di-Boc-L-cystine`, `Dimethylcystine`,
/// `Bis(Fmoc)-cystine` の 2 つの基は 2 つの N に 1 つずつ (`N,N'-`)。
fn chalcogen_amino_acids(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    if !["cystin", "lanthionin", "cystathionin", "seleno-"].iter().any(|w| lo.contains(w)) {
        return n;
    }
    for (i, _) in lo.match_indices("seleno-") {
        let r = &lo[i + 7..];
        let cfg = ["dl-", "d-", "l-"].iter().find(|c| r.starts_with(**c)).map_or(0, |c| c.len());
        if cfg > 0 && ["methionin", "ethionin", "cystein", "homocystein", "cystin", "homocystin", "lanthionin", "cystathionin"].iter().any(|w| r[cfg..].starts_with(w)) && (i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphanumeric()) {
            return chalcogen_amino_acids(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 7..i + 7 + cfg), Piece::Src(i..i + 6), Piece::Src(i + 7 + cfg..lo.len())]));
        }
    }
    let first = lo.split(' ').next().unwrap_or("");
    let acid = ["cystin", "lanthionin", "cystathionin"].iter().filter_map(|w| first.find(w)).min();
    if let Some(at) = acid {
        let head = &first[..at];
        let two = head.starts_with("bis(") || head.starts_with("bis-") || head.starts_with("di") && !head.starts_with("dia") || head.starts_with("diac");
        if two && !head.contains('\'') && !head.bytes().any(|c| c.is_ascii_digit()) && !head.contains("n-") {
            return assemble(&n, &[Piece::Lit("N,N'-", 0), Piece::Src(0..lo.len())]);
        }
    }
    n
}

/// `n-butyl` (直鎖の n), `t-butyl`/`s-butyl`/`i-propyl` の略記と、倍数の後のハイフン
/// (`di-tert-butyl`, `di-n-octyl`) を直す。
fn alkyl_style_prefixes(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `2-n-Butyl`, `N-t-Butyl`: 判定は小文字で
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let boundary = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',' | b';');
    for i in 0..b.len() {
        if !boundary(i) {
            continue;
        }
        let r = &lo[i..];
        if r.len() > 1 && b[i].is_ascii_uppercase() && b[i + 1] == b'-' {
            // `N-methyl` の N はロカント
            continue;
        }
        // 直鎖の n-
        // (アルキルの語幹 + yl/ane/oxy/ene/anol... のときだけ: `n-pentadecafluorooctanoyl` の n は N)
        const STEMS: &[&str] = &[
            "nonadec", "octadec", "heptadec", "hexadec", "pentadec", "tetradec", "tridec", "dodec", "undec", "eicos", "icos", "meth", "eth", "prop", "but",
            "pent", "hex", "hept", "oct", "non", "dec", "amyl",
        ];
        let alkyl = r.strip_prefix("n-").and_then(|x| STEMS.iter().find_map(|s| x.strip_prefix(s))).is_some_and(|x| {
            x.is_empty() || ["yl", "an", "oxy", "en", "yn", "oate", "oic", "oyl", "al", "yr"].iter().any(|e| x.starts_with(e)) || r.starts_with("n-amyl")
        });
        // CAS の置換基の並び `Sarcosine, n-propargyloxycarbonyl-`, `Glutamine, n-hydroxy-`, `Aniline, n-isobutyl-`:
        // アルキルでない語の前の n- は小文字にされた N-
        if !alkyl && r.starts_with("n-") && r.as_bytes().get(2).is_some_and(|c| c.is_ascii_lowercase()) && i >= 1 && matches!(b[i - 1], b' ' | b'-') && lo.contains(", ") {
            let w: String = r[2..].chars().take_while(|c| c.is_ascii_lowercase() || *c == '-').collect();
            if w.contains('-') || w.ends_with("yl") || w.ends_with("oxy") || w.ends_with("o") {
                return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit("N", i), Piece::Src(i + 1..b.len())]));
            }
        }
        if alkyl {
            // 小文字にされた名前 `4-chloro-n-propylbenzenesulfonamide`, `n-butyl-2-chloro-n-phenylacetamide`,
            // `n-methyl-n-propylcyclopropanamine`: アミド・アミンの母体の前で、ロカントの直後でも括弧の中でもない
            // n-アルキルは N- (アルキルがそのまま母体のアミン `n-propylamine`, `1-methyl-n-butylamine` は直鎖)
            let w: String = r[2..].chars().take_while(|c| c.is_ascii_lowercase()).collect();
            let last = lo.rsplit(' ').next().unwrap_or("");
            let amide_parent = ["amide", "amine", "aniline"].iter().any(|e| last.ends_with(e)) && !lo.contains(", ");
            // (前の語が接頭語のときだけ。`di-n-propyl`, `N-n-butyl` の n は直鎖)
            let prev_tok = lo[..i.saturating_sub(1)].rsplit(['-', '(', '[', ' ', ',']).next().unwrap_or("");
            let after_prefix = i == 0
                || i >= 2 && b[i - 1] == b'-' && (b[i - 2].is_ascii_lowercase() && prev_tok.len() >= 3 || matches!(b[i - 2], b')' | b']'))
                    && !["di", "tri", "tetra", "penta", "hexa", "bis", "tris"].contains(&prev_tok);
            let open = lo[..i].matches(['(', '[', '{']).count() > lo[..i].matches([')', ']', '}']).count();
            let alkyl_end = w.find("yl").map(|k| k + 2).unwrap_or(w.len());
            let continues = b.get(i + 2 + w.len()) == Some(&b'-') && alkyl_end == w.len() || alkyl_end < w.len() && !["amine", "amide"].contains(&&w[alkyl_end..]);
            // (先頭の 1 語 `n-butylbenzamide` は直鎖のまま: 後ろに接頭語が続くときだけ)
            let head_ok = i > 0 || b.get(i + 2 + w.len()) == Some(&b'-');
            if amide_parent && after_prefix && head_ok && !open && continues && w.contains("yl") {
                return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit("N", i), Piece::Src(i + 1..b.len())]));
            }
            // `n-methyl`, `n-ethyl` に直鎖の意味はない: 小文字にされた N-。
            if r[2..].starts_with("meth") || r[2..].starts_with("eth") {
                return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit("N", i), Piece::Src(i + 1..b.len())]));
            }
            // `N-ethyl-n-propoxycarbonyl`: 前が接頭語なら、外すとつながって入れ子に読める
            // (`ethylpropoxycarbonyl`)。括弧で区切る
            if i >= 2 && b[i - 1] == b'-' && b[i - 2].is_ascii_alphabetic() {
                let mut e = i + 2;
                while e < b.len() && b[e].is_ascii_alphabetic() {
                    e += 1;
                }
                // 後ろにまだ接頭語が続くときだけ (`1-methyl-n-butylamine` は 1-methylbutyl)
                if matches!(b.get(e), Some(b'-' | b',')) {
                    return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit("(", i), Piece::Src(i + 2..e), Piece::Lit(")", e), Piece::Src(e..b.len())]));                }
            }
            return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 2..b.len())]));
        }
        for (from, to) in [("t-but", "tert-but"), ("t-amyl", "tert-pentyl"), ("t-pent", "tert-pent"), ("s-but", "sec-but"), ("i-prop", "isoprop"), ("i-but", "isobut")] {
            if r.starts_with(from) {
                return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..i), Piece::Lit(to, i), Piece::Src(i + from.len()..b.len())]));
            }
        }
        // 倍数の後のハイフン `di-tert-butyl`, `tri-isopropyl`
        for m in ["di-", "tri-", "tetra-", "penta-", "hexa-", "hepta-", "octa-", "nona-", "deca-", "undeca-", "dodeca-", "trideca-", "tetradeca-", "pentadeca-", "hexadeca-", "heptadeca-", "octadeca-", "icosa-"] {
            let rest = &r[m.len().min(r.len())..];
            if r.starts_with(m) && rest.starts_with(|c: char| c.is_ascii_lowercase()) && !rest.starts_with("yl") && rest.as_bytes().get(1) != Some(&b'-') {
                let k = i + m.len() - 1;
                return alkyl_style_prefixes(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 1..b.len())]));
            }
        }
    }
    n
}

/// CAS の `2,5'-bi-1H-benzimidazole` → `1H,1'H-2,5'-bibenzimidazole` (環集合の指示水素は前に)。
fn bi_indicated_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    // `3,3'-bi(1H-1,2,4-triazole)`, `3,3'-bi(1H-pyrazole)` も (括弧は外す)
    // `5,5'-Bi-1H-pyrazole`, `5,5'-bi[1H-pyrazole]` も
    let lc = t.to_ascii_lowercase();
    let next_bi = |from: usize| -> Option<usize> { ["-bi-", "-bi(", "-bi["].iter().filter_map(|pat| lc[from..].find(pat).map(|x| x + from)).min() };
    while let Some(i) = next_bi(from) {
        from = i + 1;
        let paren = matches!(b[i + 3], b'(' | b'[');
        let j = i + 4;
        let mut d = j;
        while d < b.len() && b[d].is_ascii_digit() {
            d += 1;
        }
        // `2,2'-Bi-pyridine`: ハイフンだけ外す
        if d == j && !paren && b.get(j).is_some_and(|c| c.is_ascii_lowercase()) && t[..i].ends_with(|c: char| c.is_ascii_digit() || c == '\'') {
            let pieces = [Piece::Src(0..i + 3), Piece::Src(j..b.len())];
            return bi_indicated_h(assemble(&n, &pieces));
        }
        // `[4,4'-bi-1lambda4-thiopyran]-1,1'-bis(ylium)` → `1lambda4,1'lambda4-[4,4'-bithiopyran]…`
        if let Some(r) = lc[d..].strip_prefix("lambda").filter(|_| d > j && !paren) {
            let v = r.bytes().take_while(u8::is_ascii_digit).count();
            let e = d + 6 + v;
            let k = t[..i].after_last(|c: char| !(c.is_ascii_digit() || c == ',' || c == '\''));
            if v == 1 && b.get(e) == Some(&b'-') && b.get(e + 1).is_some_and(u8::is_ascii_lowercase) && t[k..i].contains('\'')
                // `1,1'-bi-2lambda5-benzophosphole`: 番号はベンゾ環の名前のもの
                && !(lc[e + 1..].starts_with("benz") && !lc[e + 1..].starts_with("benzo[")) {
                let k = if k > 0 && b[k - 1] == b'[' { k - 1 } else { k };
                let glue = if k > 0 && b[k] == b'[' && (b[k - 1].is_ascii_alphabetic() || b[k - 1] == b')') { "-" } else { "" };
                let (l, v) = (&t[j..d], &t[d..e]);
                let lit = format!("{glue}{l}{v},{l}'{v}-");
                let pieces = [Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(k..i + 3), Piece::Src(e + 1..b.len())];
                return bi_indicated_h(assemble(&n, &pieces));
            }
        }
        // `1H-1,2,4-triazole`: 指示水素の後に元素のロカント
        let mut e = d + 2;
        while e < b.len() && (b[e].is_ascii_digit() || b[e] == b',') {
            e += 1;
        }
        let loc_ring = e > d + 2 && b.get(e) == Some(&b'-') && b.get(e + 1).is_some_and(|c| c.is_ascii_lowercase());
        if d == j || !t[d..].starts_with("H-") || !(b.get(d + 2).is_some_and(|c| c.is_ascii_lowercase()) || loc_ring) {
            continue;
        }
        let close = if paren {
            let Some(c) = (d + 2..b.len()).find(|&x| matches!(b[x], b'(' | b')' | b'[' | b']' | b' ')) else { continue };
            let want = if b[i + 3] == b'[' { b']' } else { b')' };
            if b[c] != want || b.get(c + 1).is_some_and(|x| x.is_ascii_alphabetic()) {
                continue;
            }
            Some(c)
        } else {
            None
        };
        let mut k = i;
        while k > 0 && (b[k - 1].is_ascii_digit() || b[k - 1] == b',' || b[k - 1] == b'\'') {
            k -= 1;
        }
        if k == i || !t[k..i].contains('\'') {
            continue;
        }
        let h = &t[j..d];
        // `[2,2'-bi-1H-indene]-1,1'-dione`, `1-phenyl[3,4'-bi-1H-pyrazol]-5-amine`: 母体の括弧の外に出す
        let k = if k > 0 && b[k - 1] == b'[' { k - 1 } else { k };
        let glue = if k > 0 && b[k] == b'[' && (b[k - 1].is_ascii_alphabetic() || b[k - 1] == b')') { "-" } else { "" };
        let lit = format!("{glue}{h}H,{h}'H-");
        let mut pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(k..i + 3)];
        if loc_ring {
            pieces.push(Piece::Lit("-", i + 3));
        }
        match close {
            Some(c) => {
                pieces.push(Piece::Src(d + 2..c));
                pieces.push(Piece::Src(c + 1..b.len()));
            }
            None => pieces.push(Piece::Src(d + 2..b.len())),
        }
        return bi_indicated_h(assemble(&n, &pieces));
    }
    n
}

/// PubChem の `2,5-dithia-hexane`, `3-oxa-bicyclo[3.1.0]hexane`: a 接頭語と骨格の間のハイフンを外す。
fn a_prefix_hyphen(n: Normalized) -> Normalized {
    const A: &[&str] = &["oxa-", "thia-", "aza-", "sila-", "phospha-", "selena-", "bora-", "germa-", "stanna-"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for i in 1..b.len() {
        let Some(a) = A.iter().find(|a| lo[i..].starts_with(*a)) else { continue };
        let h = i + a.len() - 1;
        // 前はロカントのハイフンか倍数 (`di`, `tetra`)、後ろは骨格の小文字 (数字なら次のロカント)
        let prev_ok = b[i - 1] == b'-' || lo[..i].ends_with("di") || lo[..i].ends_with("tri") || lo[..i].ends_with("tetra");
        if !prev_ok || !b.get(h + 1).is_some_and(|c| c.is_ascii_lowercase()) || h < last {
            continue;
        }
        pieces.push(Piece::Src(last..h));
        last = h + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `triphenylphosphine sulfide` → `triphenyl-lambda5-phosphanethione` (P=S。oxide は別に扱う)。
fn phosphine_sulfide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (w, r) in [
        ("phosphine sulfide", "-lambda5-phosphanethione"),
        ("phosphine selenide", "-lambda5-phosphaneselone"),
        ("arsine sulfide", "-lambda5-arsanethione"),
        ("arsine selenide", "-lambda5-arsaneselone"),
        ("stibine sulfide", "-lambda5-stibanethione"),
    ] {
        let Some(i) = lo.find(w) else { continue };
        let j = i + w.len();
        let prev_ok = i > 0 && (lo.as_bytes()[i - 1].is_ascii_alphabetic() || matches!(lo.as_bytes()[i - 1], b')' | b']' | b'}'));
        if prev_ok && (j == lo.len() || lo.as_bytes()[j] == b' ') {
            return assemble(&n, &[Piece::Src(0..i), Piece::Lit(r, i), Piece::Src(j..t.len())]);
        }
    }
    phosphorane(n)
}

/// ロカントのない `4-methyl-2-oxohydroquinolyl`, `2-oxo-1,2-dihydropyridyl` は N で付く (C で付くものはロカントを書く)
/// → `4-methyl-2-oxoquinolin-1(2H)-yl`。
fn oxohydro_n_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("oxo") {
        // ケトンの位置
        let d = if lo[..i].ends_with("thi") { i - 3 } else { i };
        if i < last || d < 2 || b[d - 1] != b'-' || !b[d - 2].is_ascii_digit() || d > 2 && (b[d - 3].is_ascii_digit() || b[d - 3] == b',') {
            continue;
        }
        let at = b[d - 2] as char;
        let j = i + 3;
        let rest = lo[j..].trim_start_matches('-');
        let k = lo.len() - rest.len();
        let Some(h) = ["hydro".to_string(), format!("1,{at}-dihydro")].iter().find(|h| rest.starts_with(h.as_str())).map(|h| k + h.len()) else { continue };
        let Some((w, stem, ok)) = [
            ("pyridyl", "pyridin", "24"),
            ("pyridinyl", "pyridin", "24"),
            ("quinolyl", "quinolin", "24"),
            ("quinolinyl", "quinolin", "24"),
            ("pyrimidinyl", "pyrimidin", "26"),
            ("pyridazinyl", "pyridazin", "6"),
            ("quinoxalinyl", "quinoxalin", "2"),
        ]
        .into_iter()
        .find(|x| lo[h..].starts_with(x.0)) else { continue };
        // `6-oxohydropyridyl` は 1(6H) でなく 1(2H) と書くべきだが、同じ位置を指す
        if !(ok.contains(at) || at == '6' && stem == "pyridin") || lo[h + w.len()..].starts_with(|c: char| c.is_ascii_alphabetic()) && lo[h + w.len()..].starts_with("idene") {
            continue;
        }
        pieces.push(Piece::Src(last..j));
        pieces.push(Piece::Lit(stem, h));
        pieces.push(Piece::Lit(["-1(2H)-yl", "-1(4H)-yl", "-1(6H)-yl"][(at as usize - '2' as usize) / 2], h));
        last = h + w.len();
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `triphenylphosphorane`, `triphenylphosphoranylidene` → `triphenyl-lambda5-phosphane`, `...-lambda5-phosphanylidene`。
fn phosphorane(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while let Some(off) = lo[i..].find("phosphoran") {
        let k = i + off;
        let j = k + "phosphoran".len();
        let rest = &lo[j..];
        let tail = if rest.starts_with('e') && !rest[1..].starts_with(|c: char| c.is_ascii_alphabetic()) {
            Some(("e", "lambda5-phosphane"))
        } else if rest.starts_with("yl") {
            Some(("", "lambda5-phosphan"))
        } else {
            None
        };
        if let Some((eat, rep)) = tail {
            let glued = k > 0 && (lo.as_bytes()[k - 1].is_ascii_alphabetic() || matches!(lo.as_bytes()[k - 1], b')' | b']' | b'}'));
            pieces.push(Piece::Src(last..k));
            if glued {
                pieces.push(Piece::Lit("-", k));
            }
            pieces.push(Piece::Lit(rep, k));
            last = j + eat.len();
        }
        i = j;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// PubChem のヨヒンバン (mancude, 別の番号): `...-dodecahydroyohimban`, `decahydro-1H-yohimban`, `2H-yohimban-13-ium`
/// → `yohimban-pc`。`16,17-didehydroyohimban` (CAS の飽和の母体) はそのまま
fn pubchem_yohimban(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("yohimban") else { return n };
    if lo[k..].starts_with("yohimban-pc") {
        return n;
    }
    let before = &lo[..k];
    let hydro = before.ends_with("hydro") && !before.ends_with("dehydro");
    let ind_h = before.ends_with("h-") && before[..before.len() - 2].ends_with(|c: char| c.is_ascii_digit());
    if !hydro && !ind_h {
        return n;
    }
    let e = k + "yohimban".len();
    assemble(&n, &[Piece::Src(0..e), Piece::Lit("-pc", e), Piece::Src(e..t.len())])
}

/// `hexa-1,5-diene-3-yne`: yne の前の ene の e の残り → `hexa-1,5-dien-3-yne`
fn ene_before_yne(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for (k, _) in lo.match_indices("ene-") {
        let mut j = k + 4;
        if !b.get(j).is_some_and(|c| c.is_ascii_digit()) {
            continue;
        }
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if b.get(j) != Some(&b'-') {
            continue;
        }
        let r = &lo[j + 1..];
        if ["yn", "diyn", "triyn", "tetrayn", "pentayn", "hexayn", "heptayn", "octayn", "nonayn", "decayn", "undecayn", "dodecayn", "tridecayn", "tetradecayn", "pentadecayn", "hexadecayn", "octadecayn", "icosayn"].iter().any(|y| r.starts_with(y)) {
            return ene_before_yne(assemble(&n, &[Piece::Src(0..k + 2), Piece::Src(k + 3..t.len())]));
        }
    }
    n
}

/// `1-Bromocyclopentyl-o-chlorophenyl ketone`, `p-Nitrophenyl-m-tolyl ether`: 官能種類名の前の `…yl-[omp]-…phenyl` は
/// 2 つの基 (1 つの基なら 2 か所の位置が要る) → 2 語
fn ortho_class_pair(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some((w, rest)) = lo.split_once(' ') else { return n };
    let class = rest.split(',').next().unwrap_or("");
    if !matches!(class, "ketone" | "ether" | "sulfide" | "sulfone" | "sulfoxide" | "selenide") {
        return n;
    }
    let Some(k) = ["yl-o-", "yl-m-", "yl-p-"].iter().filter_map(|x| w.rfind(x)).max() else { return n };
    let (a, b) = (&w[..k + 2], &w[k + 5..]);
    let plain = |x: &str| x.bytes().all(|c| c.is_ascii_lowercase());
    if !plain(b) || !["phenyl", "tolyl", "anisyl"].iter().any(|e| b.ends_with(e)) || a.starts_with("bis") || a.starts_with("di-") || a.starts_with("di(") {
        return n;
    }
    assemble(&n, &[Piece::Src(0..k + 2), Piece::Lit(" ", k + 2), Piece::Src(k + 3..t.len())])
}

/// `[4-(trifluoromethyl)phenyl](1H-indol-2-yl) ketone`: 2 つの括弧の基を 1 語にした官能種類名 → 2 語
fn glued_bracket_pair_class(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let class = t[sp + 1..].to_ascii_lowercase();
    if !matches!(class.as_str(), "ketone" | "ether" | "sulfide" | "sulfone" | "sulfoxide") {
        return n;
    }
    let w0 = t[..sp].rfind(' ').map_or(0, |k| k + 1);
    let w = &t.as_bytes()[w0..sp];
    if !matches!(w.first(), Some(b'(' | b'[')) || !matches!(w.last(), Some(b')' | b']')) {
        return n;
    }
    let mut depth = 0i32;
    let mut cut = None;
    for (i, &c) in w.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 && i + 1 < w.len() {
                    if cut.is_some() || !matches!(w[i + 1], b'(' | b'[') {
                        return n;
                    }
                    cut = Some(i + 1);
                }
            }
            _ => {}
        }
    }
    let Some(c) = cut else { return n };
    let k = w0 + c;
    assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k..t.len())])
}

/// `4-chlorothiobenzoic acid`, `S-phenyl p-nitrothiobenzoate`, `2-hydroxydithiobenzoic acid`: チオ安息香酸 (PubChem では
/// S-酸 C(=O)SH、エステルは S-エステル)。`4-(chlorothio)benzoic acid` と読まない。アルキル・アリールの後
/// (`4-phenylthiobenzoate` = 4-(phenylsulfanyl)benzoate) はそのまま
/// PubChem `(2,5-difluorophenyl)-N-(4-phenoxyphenyl)carboxamide`: 母体のない carboxamide は C(=O)N (formamide の C に置換)。
fn bare_carboxamide(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for (suf, to) in [("carboxamide", "formamide"), ("carbothioamide", "methanethioamide")] {
        if lo.ends_with(suf) {
            let i = lo.len() - suf.len();
            // (`pyridine-2-(13C)carboxamide`, `pyrazine(11C)carboxamide`: 同位体の記述子は接尾語のもの)
            let isotope = lo[..i].rfind('(').is_some_and(|o| {
                let d = n.text.get(o + 1..i - 1).unwrap_or("");
                d.starts_with(|c: char| c.is_ascii_digit()) && d.trim_start_matches(|c: char| c.is_ascii_digit()).chars().all(|c| c.is_ascii_alphanumeric()) && d.ends_with(|c: char| c.is_ascii_uppercase())
            });
            if i > 0 && !isotope && matches!(lo.as_bytes()[i - 1], b')' | b']' | b'}') && !lo.contains(' ') {
                return assemble(&n, &[Piece::Src(0..i), Piece::Lit(to, i)]);
            }
            // ChemBridge `(4-heptylphenyl)-N-prop-2-enylcarboxamide`: 括弧の基の後の N の基 (括弧なし) を括弧に入れる
            if i > 0 && !isotope && !lo.contains(' ') && lo.starts_with(['(', '[']) && lo[..i].ends_with("yl") {
                if let Some(p) = lo[..i].rfind(")-n-").or_else(|| lo[..i].rfind("]-n-")) {
                    let s = p + 4;
                    let seg = &lo[s..i];
                    let depth0 = lo[..p + 1].bytes().fold(0i32, |d, c| d + matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32) == 0;
                    if depth0 && !seg.is_empty() && !seg.contains(['(', ')', '[', ']', '{', '}']) {
                        return assemble(&n, &[Piece::Src(0..s), Piece::Lit("(", s), Piece::Src(s..i), Piece::Lit(")", i), Piece::Lit(to, i)]);
                    }
                }
            }
        }
    }
    n
}

/// `4-(N-propanamidoethanimidoyl)benzoic acid`: N のアミドの基を括弧に入れる
/// (`(propanoylaminoeth)animidoyl` と読まない)。
fn amido_imidoyl(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let mut out = Vec::new();
    let mut pos = 0;
    for (k, _) in lo.match_indices("animidoyl") {
        let Some(j) = lo[..k].rfind("amido").map(|j| j + 5) else { continue };
        let st = j - 5 - lo[..j - 5].bytes().rev().take_while(|c| c.is_ascii_lowercase()).count();
        let stem = ["meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec"].contains(&&lo[j..k]);
        if stem && st >= pos && n.text[..st].ends_with("N-") && j - st > 6 {
            out.extend([Piece::Src(pos..st), Piece::Lit("(", st), Piece::Src(st..j), Piece::Lit(")", j)]);
            pos = j;
        }
    }
    if out.is_empty() {
        return n;
    }
    out.push(Piece::Src(pos..n.text.len()));
    assemble(&n, &out)
}

/// ChemDiv 風の数のない `hydro` (`1,6-dimethylhydropyridin-2-one`, `1-ethylhydroquinolin-2-one`, `2,6-dioxohydropyridine`):
/// 接尾語の =O や oxo の分の指示水素 1 つ。名前から外す (`pyridin-2-one` は 2(1H) になる)。
fn bare_mono_hydro(n: Normalized) -> Normalized {
    const RINGS: &[&str] = &["pyridin", "quinolin", "isoquinolin", "pyrimidin", "quinazolin", "pyrazin", "pyridazin", "quinoxalin", "phthalazin", "cinnolin", "naphthalen", "chromen", "pyran"];
    const MULTS: &[&str] = &["di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca", "per", "de"];
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut from = 0;
    while let Some(off) = lo[from..].find("hydro") {
        let i = from + off;
        from = i + 5;
        let rest = &lo[i + 5..];
        if !RINGS.iter().any(|r| rest.starts_with(r)) {
            continue;
        }
        // 前は英字か括弧 (数字・ロカントや倍数は数のある hydro)
        if i == 0 || !(b[i - 1].is_ascii_alphabetic() || matches!(b[i - 1], b')' | b']')) || MULTS.iter().any(|m| lo[..i].ends_with(m)) {
            continue;
        }
        // =O / oxo / ylidene がある名前だけ
        if !(lo.contains("one") || lo.contains("oxo") || lo.contains("thione") || lo.contains("thioxo")) {
            continue;
        }
        return bare_mono_hydro(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 5..n.text.len())]));
    }
    n
}

fn thiobenzoic(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    for (from, to) in [
        ("dithiobenzoic acid", "benzenecarbodithioic acid"),
        ("dithiobenzoate", "benzenecarbodithioate"),
        ("thiobenzoic acid", "benzenecarbothioic S-acid"),
        ("thiobenzoate", "benzenecarbothioate"),
    ] {
        let Some(i) = lc.find(from) else { continue };
        let e = i + from.len();
        if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        let before = lc[..i].trim_end_matches('-');
        if before.ends_with("yl") || before.ends_with("di") || before.ends_with("tri") {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(to, i), Piece::Src(e..t.len())];
        return assemble(&n, &pieces);
    }
    n
}

thread_local! {
    /// `cas_deuterium` の挿入位置のずれ (語頭から)。`usize::MAX` は語の外に出たしるし。
    pub static DEUT_SHIFT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// DEUT_SHIFT を位置のない重水素 (`chlorobenzene-d5`) にも使う
    pub static DEUT_SHIFT_BARE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

thread_local! {
    /// `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester`: 先頭の R/S をエステルの名前全体の前に置いて読み直す
    pub static LEAD_STEREO_FRONT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// aporphine は 6-メチル (N-メチル) を含む: `2-methoxy-N-methylaporphine` の `N-methyl` は母体のもの。
/// N (6 位) の別の置換基 (`6-formyl-...aporphine`, `N-propylaporphine`) は noraporphine の置換基
fn aporphine_n_substituent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("aporphin") else { return n };
    if lo[..k].ends_with("nor") {
        return n;
    }
    let b = lo.as_bytes();
    let site = (0..k).find(|&j| {
        (lo[j..].starts_with("n-") || lo[j..].starts_with("6-"))
            && (j == 0 || matches!(b[j - 1], b'-' | b'(' | b' '))
            && lo[j + 2..].starts_with(|c: char| c.is_ascii_alphabetic() || c == '(')
            && !lo[j + 2..].starts_with("n-")
    });
    let Some(j) = site else { return n };
    let me = j + 2 + "methyl".len();
    if lo[j + 2..].starts_with("methyl") && !lo[me..].starts_with(|c: char| c.is_ascii_alphabetic()) {
        // `N-methyl` を除く (後のハイフンも)
        let e = if lo[me..].starts_with('-') { me + 1 } else { me };
        let s0 = if e == me && j > 0 && b[j - 1] == b'-' { j - 1 } else { j };
        return assemble(&n, &[Piece::Src(0..s0), Piece::Src(e..t.len())]);
    }
    assemble(&n, &[Piece::Src(0..k), Piece::Lit("nor", k), Piece::Src(k..t.len())])
}

/// ロカントのない `pinanediol` (ボロン酸のエステルの (+)-pinanediol) は pinane-2,3-diol
fn bare_pinanediol(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(k) = lo.find("pinanediol") else { return n };
    // (`2,3-pinanediol` はそのまま。立体の部分 `(1S,...)-` の後は置き換える)
    let b = lo.as_bytes();
    if k > 0 && (b[k - 1].is_ascii_lowercase() || b[k - 1] == b'-' && !(k >= 2 && b[k - 2] == b')')) {
        return n;
    }
    let e = k + "pinanediol".len();
    assemble(&n, &[Piece::Src(0..k), Piece::Lit("pinane-2,3-diol", k), Piece::Src(e..n.text.len())])
}

/// `...-3-carboxylic acid(2-chlorophenyl)amide`: 空白の抜け → `... acid (2-chlorophenyl)amide`
fn glued_acid_amide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("acid(") else { return n };
    let p = k + 4;
    let b = lo.as_bytes();
    let mut depth = 0;
    for (j, &c) in b.iter().enumerate().skip(p) {
        match c {
            b'(' | b'[' => depth += 1,
            b')' | b']' => {
                depth -= 1;
                if depth == 0 {
                    if lo[j + 1..].starts_with("amide") {
                        return assemble(&n, &[Piece::Src(0..p), Piece::Lit(" ", p), Piece::Src(p..t.len())]);
                    }
                    return n;
                }
            }
            _ => {}
        }
    }
    n
}

fn match_close(t: &str, open: usize) -> Option<usize> {
    let mut depth = 0i32;
    for (i, c) in t.bytes().enumerate().skip(open) {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// `5,6-chrysenequinone`, `9,10-phenanthrenequinone` = chrysene-5,6-dione
/// `N-propylcarbamoylmethyl-benzamide`, `N-cyclopentylcarbamoylmethyl-acetamide` (PubChem): 元素のロカントは
/// 入れ子全体 (methyl) のもの → `N-[(propylcarbamoyl)methyl]-` (OPSIN と同じ)。前の基は括弧もロカントもない 1 語
fn n_carbamoylalkyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while let Some(off) = t[i..].find("carbamoylmethyl") {
        let k = i + off;
        let end = k + "carbamoylmethyl".len();
        i = end;
        // 後は `-` か母体の語の先頭の文字
        if !b.get(end).is_some_and(|&c| c == b'-' || c.is_ascii_lowercase()) || t[end..].starts_with("-carb") {
            continue;
        }
        // 前の基: 小文字だけで `yl` で終わる
        let mut s0 = k;
        while s0 > 0 && b[s0 - 1].is_ascii_lowercase() {
            s0 -= 1;
        }
        if k - s0 < 4 || !t[s0..k].ends_with("yl") {
            continue;
        }
        // その前は `N-` / `N1-` (先頭か区切りの後)
        if s0 < 2 || b[s0 - 1] != b'-' {
            continue;
        }
        let mut e = s0 - 1;
        while e > 0 && b[e - 1].is_ascii_digit() {
            e -= 1;
        }
        if e == 0 || b[e - 1] != b'N' || (e >= 2 && !matches!(b[e - 2], b'-' | b'(' | b'[' | b' ')) {
            continue;
        }
        pieces.push(Piece::Src(last..s0));
        pieces.push(Piece::Lit("[(", s0));
        pieces.push(Piece::Src(s0..k + "carbamoyl".len()));
        pieces.push(Piece::Lit(")", k + 9));
        pieces.push(Piece::Src(k + 9..end));
        pieces.push(Piece::Lit("]", end));
        last = end;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `1,4-Bis(P-tolyl)-1,3-butadiene`, `M-cresol`, `(O-tolyl)`: 大文字で書いた o-/m-/p-。
/// M- はロカントにならないので常に、P- は名前に P がなければ、O- は O に付かない基 (tolyl など) の前だけ
fn upper_ortho_meta_para(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let lo = t.to_ascii_lowercase();
    let has_p = lo.contains("phosph") || lo.contains("phospha") || lo.contains("phosphor");
    const ARENE: &[&str] = &["tolyl", "xylyl", "xylene", "phenylene", "cresol", "toluidin", "toluic", "toluene", "toluoyl", "terphenyl", "quaterphenyl", "anisyl", "anisidin", "cymene", "hydroxyphenyl", "aminophenyl", "nitrophenyl", "chlorophenyl", "bromophenyl", "methoxyphenyl", "fluorophenyl", "methylphenyl", "tolu"];
    const SUB: &[&str] = &["chloro", "bromo", "iodo", "fluoro", "nitro", "methoxy", "methyl", "ethyl", "hydroxy", "amino", "cyano", "carboxy", "phenyl"];
    let mut hits: Vec<usize> = Vec::new();
    for i in 0..b.len().saturating_sub(2) {
        if !matches!(b[i], b'O' | b'M' | b'P') || b[i + 1] != b'-' || i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'\'' || b[i - 1] == b',') {
            continue;
        }
        // (後ろのロカントの並び `O,O-` は元素のロカント)
        let rest = &lo[i + 2..];
        let arene = ARENE.iter().any(|w| rest.starts_with(w));
        let sub = SUB.iter().any(|w| rest.starts_with(w)) && (rest.contains("benz") || rest.contains("phen") || rest.contains("anilin") || rest.contains("tolu") || rest.contains("pyridin"));
        let ok = match b[i] {
            b'M' => arene || sub,
            b'P' => !has_p && (arene || sub),
            _ => arene && !rest.starts_with("tolu") || rest.starts_with("toluidin") || rest.starts_with("toluic") || rest.starts_with("tolyl"),
        };
        if ok {
            hits.push(i);
        }
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces = Vec::new();
    let mut last = 0;
    let lows: Vec<String> = hits.iter().map(|&i| (b[i + 2] as char).to_ascii_lowercase().to_string()).collect();
    for (k, &i) in hits.iter().enumerate() {
        pieces.push(Piece::Src(last..i));
        pieces.push(Piece::Lit(match b[i] { b'O' => "o", b'M' => "m", _ => "p" }, i));
        pieces.push(Piece::Src(i + 1..i + 2));
        // (`P-Chlorophenyl`: 続く語頭の大文字も)
        pieces.push(Piece::Lit(&lows[k], i + 2));
        last = i + 3;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 官能種類の `ethylene oxide`, `propylene oxide`, `isobutylene oxide` (アルキレンの語のエポキシド) と、
/// `4-quinolylethylene oxide`, `styrylethylene oxide` (1 価の基の付いた ethylene oxide) → oxirane
fn alkylene_oxide(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(body) = lo.strip_suffix(" oxide") else { return n };
    const WHOLE: &[(&str, &str)] = &[
        ("ethylene", "oxirane"),
        ("propylene", "2-methyloxirane"),
        ("1,2-propylene", "2-methyloxirane"),
        ("butylene", "2-ethyloxirane"),
        ("1,2-butylene", "2-ethyloxirane"),
        ("2,3-butylene", "2,3-dimethyloxirane"),
        ("2-butylene", "2,3-dimethyloxirane"),
        ("isobutylene", "2,2-dimethyloxirane"),
        ("hexafluoropropylene", "2,2,3-trifluoro-3-(trifluoromethyl)oxirane"),
    ];
    if let Some(&(_, to)) = WHOLE.iter().find(|w| w.0 == body) {
        return assemble(&n, &[Piece::Lit(to, 0)]);
    }
    // `Xylethylene oxide`: 前が 1 価の基 (…yl) で、括弧の外にロカントのない 1 語
    let Some(pre) = body.strip_suffix("ethylene") else { return n };
    if pre.len() < 4 || !pre.ends_with("yl") || pre.contains(' ') || pre.ends_with("methyl") || pre.ends_with("propyl") {
        return n;
    }
    let mut d = 0i32;
    for c in pre.bytes() {
        match c {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            _ => {}
        }
        if d < 0 {
            return n;
        }
    }
    if d != 0 {
        return n;
    }
    let k = pre.len();
    assemble(&n, &[Piece::Lit("2-[", 0), Piece::Src(0..k), Piece::Lit("]oxirane", k)])
}

fn ene_quinone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(q) = lo.find("enequinone") else { return n };
    let e = q + "enequinone".len();
    // 語幹の始めの前にロカント 2 つ `a,b-`
    let ws = lo[..q].after_last(|c: char| !c.is_ascii_lowercase());
    let Some(lead) = lo[..ws].strip_suffix('-') else { return n };
    let ls = lead.after_last(|c: char| !(c.is_ascii_alphanumeric() || c == ','));
    let locs = &lead[ls..];
    if locs.split(',').count() != 2 || !locs.split(',').all(|x| x.starts_with(|c: char| c.is_ascii_digit())) || e < lo.len() && lo.as_bytes()[e].is_ascii_alphabetic() {
        return n;
    }
    let pieces = [
        Piece::Src(0..ls),
        Piece::Src(ws..q + 3),
        Piece::Lit("-", q + 3),
        Piece::Src(ls..ws - 1),
        Piece::Lit("-dione", e),
        Piece::Src(e..t.len()),
    ];
    assemble(&n, &pieces)
}

/// 業者の `3,5-bis-benzyloxy`, `3,5-Bis-trifluoromethyl-benzyl`: bis の後のハイフンを除く
fn bis_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for w in ["bis-", "tris-", "tetrakis-", "pentakis-", "hexakis-", "heptakis-", "octakis-"] {
        for (i, _) in lo.match_indices(w) {
            let e = i + w.len();
            // 語の頭か、ロカントの後 (`3,5-bis-`)、次は小文字
            let head_ok = i == 0 || matches!(lo.as_bytes()[i - 1], b'-' | b'(' | b'[' | b' ');
            // `3',5'-bis-O-[...]` (元素のロカント) は残す
            if !head_ok || !t.as_bytes().get(e).is_some_and(|c| c.is_ascii_lowercase()) || t.as_bytes().get(e + 1) == Some(&b'-') {
                continue;
            }
            pieces.push((e - 1, e));
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = vec![];
    for (a, b) in pieces {
        out.push(Piece::Src(last..a));
        last = b;
    }
    out.push(Piece::Src(last..t.len()));
    assemble(&n, &out)
}

/// CAS の `hexyldithio`, `acetyldithio`, `methyldithiomethane` = 二硫化物の基 `-SS-R` (`disulfanyl`)。
/// `diethyldithiocarbamate` のような dithio 酸は残す。
fn yl_dithio(n: Normalized) -> Normalized {
    let t = n.text.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for (i, _) in t.match_indices("yldithio") {
        let after = &t[i + 8..];
        let ok = after.is_empty()
            || after.starts_with([')', ']', '}', ' '])
            || after.starts_with('-') && !after[1..].starts_with([',', ' ']) && after.len() > 1
            || ["methane", "ethane", "propane", "butane", "benzene", "methyl", "ethyl"].iter().any(|w| after.starts_with(w));
        if !ok {
            continue;
        }
        pieces.push(Piece::Src(last..i + 2));
        pieces.push(Piece::Lit("disulfanyl", i + 2));
        last = i + 8;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// ステロイドの慣用名を系統名にする (立体はステロイドの記述子で書き、後で前にまとめる)。
pub(crate) const STEROID_TRIVIAL: &[(&str, &str)] = &[
    ("dehydroepiandrosterone", "3beta-hydroxyandrost-5-en-17-one"),
    // ジテルペン (長い名前を先に)
    ("dehydroabietic acid", "abieta-8,11,13-trien-18-oic acid"),
    ("neoabietic acid", "abieta-8(14),13(15)-dien-18-oic acid"),
    ("levopimaric acid", "abieta-8(14),12-dien-18-oic acid"),
    ("palustric acid", "abieta-8,13-dien-18-oic acid"),
    ("abietic acid", "abieta-7,13-dien-18-oic acid"),
    ("sandaracopimaric acid", "isopimara-8(14),15-dien-18-oic acid"),
    ("isopimaric acid", "isopimara-7,15-dien-18-oic acid"),
    ("pimaric acid", "pimara-8(14),15-dien-18-oic acid"),
    ("podocarpic acid", "12-hydroxypodocarpa-8,11,13-trien-16-oic acid"),
    ("dehydroabietylamine", "abieta-8,11,13-trien-18-amine"),
    ("cycloartenol", "cycloart-24-en-3beta-ol"),
    ("sclareol", "labd-14-ene-8,13-diol"),
    // ステロール
    ("24,25-dihydrolanosterol", "lanost-8-en-3beta-ol"),
    ("dihydrolanosterol", "lanost-8-en-3beta-ol"),
    ("lanosterol", "lanosta-8,24-dien-3beta-ol"),
    ("24-methylenecycloartanol", "24-methylidenecycloartan-3beta-ol"),
    ("cycloartanol", "cycloartan-3beta-ol"),
    ("friedelin", "friedelan-3-one"),
    ("pomolic acid", "3beta,19alpha-dihydroxyurs-12-en-28-oic acid"),
    ("medicagenic acid", "2beta,3beta-dihydroxyolean-12-ene-23,28-dioic acid"),
    ("gitoxigenin", "3beta,14,16beta-trihydroxy-5beta-card-20(22)-enolide"),
    ("digoxigenin", "3beta,12beta,14-trihydroxy-5beta-card-20(22)-enolide"),
    ("diginatigenin", "3beta,12beta,14,16beta-tetrahydroxy-5beta-card-20(22)-enolide"),
    ("oleandrigenin", "16beta-acetoxy-3beta,14-dihydroxy-5beta-card-20(22)-enolide"),
    ("strophanthidin", "3beta,5,14-trihydroxy-19-oxo-5beta-card-20(22)-enolide"),
    ("strophanthidol", "3beta,5,14,19-tetrahydroxy-5beta-card-20(22)-enolide"),
    ("cannogenin", "3beta,14-dihydroxy-19-oxo-5beta-card-20(22)-enolide"),
    ("periplogenin", "3beta,5,14-trihydroxy-5beta-card-20(22)-enolide"),
    ("uzarigenin", "3beta,14-dihydroxy-5alpha-card-20(22)-enolide"),
    ("coroglaucigenin", "3beta,14,19-trihydroxy-5alpha-card-20(22)-enolide"),
    ("corotoxigenin", "3beta,14-dihydroxy-19-oxo-5alpha-card-20(22)-enolide"),
    ("calotropagenin", "2alpha,3beta,14-trihydroxy-19-oxo-5alpha-card-20(22)-enolide"),
    ("sarmentogenin", "3beta,11alpha,14-trihydroxy-5beta-card-20(22)-enolide"),
    ("ouabagenin", "1beta,3beta,5,11alpha,14,19-hexahydroxy-5beta-card-20(22)-enolide"),
    ("acovenosigenin a", "1beta,3beta,14-trihydroxy-5beta-card-20(22)-enolide"),
    ("bufalin", "3beta,14-dihydroxy-5beta-bufa-20,22-dienolide"),
    ("gamabufotalin", "3beta,11alpha,14-trihydroxy-5beta-bufa-20,22-dienolide"),
    ("telocinobufagin", "3beta,5,14-trihydroxy-5beta-bufa-20,22-dienolide"),
    ("hellebrigenin", "3beta,5,14-trihydroxy-19-oxo-5beta-bufa-20,22-dienolide"),
    ("hellebrigenol", "3beta,5,14,19-tetrahydroxy-5beta-bufa-20,22-dienolide"),
    ("bufotalin", "16beta-acetoxy-3beta,14-dihydroxy-5beta-bufa-20,22-dienolide"),
    ("desacetylbufotalin", "3beta,14,16beta-trihydroxy-5beta-bufa-20,22-dienolide"),
    ("arenobufagin", "3beta,11alpha,14-trihydroxy-12-oxo-5beta-bufa-20,22-dienolide"),
    ("resibufogenin", "3beta-hydroxy-14,15beta-epoxy-5beta-bufa-20,22-dienolide"),
    ("marinobufagenin", "3beta,5-dihydroxy-14,15beta-epoxy-5beta-bufa-20,22-dienolide"),
    ("cinobufagin", "16beta-acetoxy-3beta-hydroxy-14,15beta-epoxy-5beta-bufa-20,22-dienolide"),
    ("cinobufotalin", "16beta-acetoxy-3beta,5-dihydroxy-14,15beta-epoxy-5beta-bufa-20,22-dienolide"),
    ("desacetylcinobufagin", "3beta,16beta-dihydroxy-14,15beta-epoxy-5beta-bufa-20,22-dienolide"),
    ("taraxerol", "(3beta,13alpha)-13-methyl-27-norolean-14-en-3-ol"),
    ("taraxerone", "(13alpha)-13-methyl-27-norolean-14-en-3-one"),
    ("taraxasterol", "18alpha,19alpha-urs-20(30)-en-3beta-ol"),
    ("pseudotaraxasterol", "18alpha,19alpha-urs-20-en-3beta-ol"),
    ("dammarenediol ii", "(20S)-dammar-24-ene-3beta,20-diol"),
    ("dammarenediol i", "(20R)-dammar-24-ene-3beta,20-diol"),
    ("kaurenoic acid", "ent-kaur-16-en-19-oic acid"),
    ("steviol", "ent-13-hydroxykaur-16-en-19-oic acid"),
    ("totarol", "(4bS,8aS)-4b,8,8-trimethyl-1-(propan-2-yl)-4b,5,6,7,8,8a,9,10-octahydrophenanthren-2-ol"),
    ("cucurbitacin b", "(23E)-25-acetoxy-2beta,16alpha,20-trihydroxycucurbita-5,23-diene-3,11,22-trione"),
    ("cucurbitacin d", "(23E)-2beta,16alpha,20,25-tetrahydroxycucurbita-5,23-diene-3,11,22-trione"),
    ("cucurbitacin e", "(23E)-25-acetoxy-2,16alpha,20-trihydroxycucurbita-1,5,23-triene-3,11,22-trione"),
    ("cucurbitacin i", "(23E)-2,16alpha,20,25-tetrahydroxycucurbita-1,5,23-triene-3,11,22-trione"),
    ("quillaic acid", "3beta,16alpha-dihydroxy-23-oxoolean-12-en-28-oic acid"),
    ("bayogenin", "2beta,3beta,23-trihydroxyolean-12-en-28-oic acid"),
    ("gypsogenic acid", "3beta-hydroxyolean-12-ene-23,28-dioic acid"),
    ("protoaescigenin", "olean-12-ene-3beta,16alpha,21beta,22alpha,24,28-hexol"),
    ("polygalacic acid", "2beta,3beta,16alpha,23-tetrahydroxyolean-12-en-28-oic acid"),
    ("platycodigenin", "2beta,3beta,16alpha,23,24-pentahydroxyolean-12-en-28-oic acid"),
    ("soyasapogenol a", "olean-12-ene-3beta,21beta,22beta,24-tetrol"),
    ("soyasapogenol b", "olean-12-ene-3beta,22beta,24-triol"),
    ("soyasapogenol e", "3beta,24-dihydroxyolean-12-en-22-one"),
    ("uvaol", "urs-12-ene-3beta,28-diol"),
    ("erythrodiol", "olean-12-ene-3beta,28-diol"),
    ("caulophyllogenin", "3beta,16alpha,23-trihydroxyolean-12-en-28-oic acid"),
    ("arjunolic acid", "2alpha,3beta,23-trihydroxyolean-12-en-28-oic acid"),
    ("tormentic acid", "2alpha,3beta,19alpha-trihydroxyurs-12-en-28-oic acid"),
    ("euscaphic acid", "2alpha,3alpha,19alpha-trihydroxyurs-12-en-28-oic acid"),
    ("presenegenin", "2beta,3beta,27-trihydroxyolean-12-ene-23,28-dioic acid"),
    ("epilupeol", "lup-20(29)-en-3alpha-ol"),
    ("lupenone", "lup-20(29)-en-3-one"),
    ("betulinaldehyde", "3beta-hydroxylup-20(29)-en-28-al"),
    ("betulinic aldehyde", "3beta-hydroxylup-20(29)-en-28-al"),
    ("betulone", "28-hydroxylup-20(29)-en-3-one"),
    ("epibetulinic acid", "3alpha-hydroxylup-20(29)-en-28-oic acid"),
    ("alphitolic acid", "2alpha,3beta-dihydroxylup-20(29)-en-28-oic acid"),
    ("madecassic acid", "2alpha,3beta,6beta,23-tetrahydroxyurs-12-en-28-oic acid"),
    ("delta-amyrin", "olean-13(18)-en-3beta-ol"),
    ("germanicol", "olean-18-en-3beta-ol"),
    ("moronic acid", "3-oxoolean-18-en-28-oic acid"),
    ("morolic acid", "3beta-hydroxyolean-18-en-28-oic acid"),
    ("theasapogenol b", "olean-12-ene-3beta,16alpha,21beta,22alpha,28-pentol"),
    ("barringtogenol c", "olean-12-ene-3beta,16alpha,21beta,22alpha,28-pentol"),
    ("primulagenin a", "olean-12-ene-3beta,16alpha,28-triol"),
    ("camelliagenin a", "olean-12-ene-3beta,16alpha,22alpha,28-tetrol"),
    ("ursonic acid", "3-oxours-12-en-28-oic acid"),
    ("oleanonic acid", "3-oxoolean-12-en-28-oic acid"),
    ("betulonic acid", "3-oxolup-20(29)-en-28-oic acid"),
    ("sumaresinolic acid", "3beta,6beta-dihydroxyolean-12-en-28-oic acid"),
    ("siaresinolic acid", "3beta,19alpha-dihydroxyolean-12-en-28-oic acid"),
    ("arjungenin", "2alpha,3beta,19alpha,23-tetrahydroxyolean-12-en-28-oic acid"),
    ("rotundic acid", "3beta,19alpha,23-trihydroxyurs-12-en-28-oic acid"),
    ("spathodic acid", "3beta,19alpha,24-trihydroxyolean-12-en-28-oic acid"),
    ("ilexgenin a", "3beta,19alpha-dihydroxyurs-12-ene-24,28-dioic acid"),
    ("beta-boswellic acid", "3alpha-hydroxyurs-12-en-24-oic acid"),
    ("alpha-boswellic acid", "3alpha-hydroxyolean-12-en-24-oic acid"),
    ("alpha-spinasterol", "(22E)-5alpha-stigmasta-7,22-dien-3beta-ol"),
    ("spinasterol", "(22E)-5alpha-stigmasta-7,22-dien-3beta-ol"),
    ("isofucosterol", "(24Z)-stigmasta-5,24(28)-dien-3beta-ol"),
    ("fucosterol", "(24E)-stigmasta-5,24(28)-dien-3beta-ol"),
    ("desmosterol", "cholesta-5,24-dien-3beta-ol"),
    ("lathosterol", "5alpha-cholest-7-en-3beta-ol"),
    ("zymosterol", "5alpha-cholesta-8,24-dien-3beta-ol"),
    ("7-dehydrocholesterol", "cholesta-5,7-dien-3beta-ol"),
    ("24-methylenecholesterol", "24-methylidenecholest-5-en-3beta-ol"),
    ("32,33,34,35-bacteriohopanetetrol", "(32R,33R,34S)-bacteriohopane-32,33,34,35-tetrol"),
    ("bacteriohopanetetrol", "(32R,33R,34S)-bacteriohopane-32,33,34,35-tetrol"),
    ("protopanaxadiol", "dammar-24-ene-3beta,12beta,20-triol"),
    ("protopanaxatriol", "dammar-24-ene-3beta,6alpha,12beta,20-tetrol"),
    ("stigmastanol", "5alpha-stigmastan-3beta-ol"),
    ("sitostanol", "5alpha-stigmastan-3beta-ol"),
    ("brassicasterol", "(22E)-ergosta-5,22-dien-3beta-ol"),
    ("campesterol", "(24R)-ergost-5-en-3beta-ol"),
    ("ergosterol", "(22E)-ergosta-5,7,22-trien-3beta-ol"),
    ("stigmasterol", "(22E)-stigmasta-5,22-dien-3beta-ol"),
    ("beta-sitosterol", "stigmast-5-en-3beta-ol"),
    ("sitosterol", "stigmast-5-en-3beta-ol"),
    // 五環性トリテルペン
    ("oleanolic acid", "3beta-hydroxyolean-12-en-28-oic acid"),
    ("ursolic acid", "3beta-hydroxyurs-12-en-28-oic acid"),
    ("betulinic acid", "3beta-hydroxylup-20(29)-en-28-oic acid"),
    ("maslinic acid", "2alpha,3beta-dihydroxyolean-12-en-28-oic acid"),
    ("corosolic acid", "2alpha,3beta-dihydroxyurs-12-en-28-oic acid"),
    ("asiatic acid", "2alpha,3beta,23-trihydroxyurs-12-en-28-oic acid"),
    ("hederagenin", "3beta,23-dihydroxyolean-12-en-28-oic acid"),
    ("echinocystic acid", "3beta,16alpha-dihydroxyolean-12-en-28-oic acid"),
    ("quinovic acid", "3beta-hydroxyurs-12-ene-27,28-dioic acid"),
    ("gypsogenin", "3beta-hydroxy-23-oxoolean-12-en-28-oic acid"),
    ("neoruscogenin", "spirosta-5,25(27)-diene-1beta,3beta-diol"),
    ("ruscogenin", "(25R)-spirost-5-ene-1beta,3beta-diol"),
    ("pennogenin", "(25R)-spirost-5-ene-3beta,17alpha-diol"),
    ("diosgenin", "(25R)-spirost-5-en-3beta-ol"),
    ("tigogenin", "(25R)-5alpha-spirostan-3beta-ol"),
    ("digitoxigenin", "3beta,14-dihydroxy-5beta-card-20(22)-enolide"),
    ("20-hydroxyecdysone", "(22R)-2beta,3beta,14alpha,20,22,25-hexahydroxy-5beta-cholest-7-en-6-one"),
    ("alpha-ecdysone", "(22R)-2beta,3beta,14alpha,22,25-pentahydroxy-5beta-cholest-7-en-6-one"),
    ("ecdysone", "(22R)-2beta,3beta,14alpha,22,25-pentahydroxy-5beta-cholest-7-en-6-one"),
    ("glycyrrhetinic acid", "3beta-hydroxy-11-oxoolean-12-en-30-oic acid"),
    ("betulin", "lup-20(29)-ene-3beta,28-diol"),
    ("lupeol", "lup-20(29)-en-3beta-ol"),
    ("beta-amyrin", "olean-12-en-3beta-ol"),
    ("alpha-amyrin", "urs-12-en-3beta-ol"),
    ("epiandrosterone", "3beta-hydroxy-5alpha-androstan-17-one"),
    ("androsterone", "3alpha-hydroxy-5alpha-androstan-17-one"),
    ("androstenedione", "androst-4-ene-3,17-dione"),
    ("testosterone", "17beta-hydroxyandrost-4-en-3-one"),
    ("estradiol", "estra-1,3,5(10)-triene-3,17beta-diol"),
    ("oestradiol", "estra-1,3,5(10)-triene-3,17beta-diol"),
    ("estriol", "estra-1,3,5(10)-triene-3,16alpha,17beta-triol"),
    ("estrone", "3-hydroxyestra-1,3,5(10)-trien-17-one"),
    ("oestrone", "3-hydroxyestra-1,3,5(10)-trien-17-one"),
    ("cholestanol", "5alpha-cholestan-3beta-ol"),
    ("cholesterol", "cholest-5-en-3beta-ol"),
    ("pregnenolone", "3beta-hydroxypregn-5-en-20-one"),
    ("progesterone", "pregn-4-ene-3,20-dione"),
    ("hydrocortisone", "11beta,17,21-trihydroxypregn-4-ene-3,20-dione"),
    ("cortisol", "11beta,17,21-trihydroxypregn-4-ene-3,20-dione"),
    ("cortisone", "17,21-dihydroxypregn-4-ene-3,11,20-trione"),
    ("corticosterone", "11beta,21-dihydroxypregn-4-ene-3,20-dione"),
    ("prednisolone", "11beta,17,21-trihydroxypregna-1,4-diene-3,20-dione"),
    ("prednisone", "17,21-dihydroxypregna-1,4-diene-3,11,20-trione"),
    ("dexamethasone", "9-fluoro-11beta,17,21-trihydroxy-16alpha-methylpregna-1,4-diene-3,20-dione"),
];

fn steroid_trivial(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    // `oleanolic acid` の陰イオン・エステルの語 (`methyl oleanolate`): `-oic acid` を `-oate` にする
    static ATES: std::sync::LazyLock<Vec<(String, String)>> = std::sync::LazyLock::new(|| {
        STEROID_TRIVIAL
            .iter()
            .filter_map(|(name, sys)| Some((format!("{}ate", name.strip_suffix("ic acid")?), format!("{}ate", sys.strip_suffix("ic acid")?))))
            .collect()
    });
    let all = STEROID_TRIVIAL.iter().map(|&(a, b)| (a, b)).chain(ATES.iter().map(|(a, b)| (a.as_str(), b.as_str())));
    for (name, sys) in all {
        let Some(i) = lc.find(name) else { continue };
        let e = i + name.len();
        // 語の終わり (`estradiol 3-methyl ether`, `cholesteryl` は別)
        if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        // `beta-estradiol`, `17beta-estradiol`: 慣用名の立体の重複
        let mut st = i;
        for pre in ["17beta-", "17-beta-", "beta-", "17b-", "d-"] {
            if lc[..i].ends_with(pre) && (i == pre.len() || !lc.as_bytes()[i - pre.len() - 1].is_ascii_alphanumeric()) {
                st = i - pre.len();
            }
        }
        // 系統名の二重結合の記述子は名前の先頭へ (`25-hydroxycholecalciferol` → `(5Z,7E)-25-hydroxy-9,10-seco…`)
        if let Some(k) = sys.find(")-").filter(|_| sys.starts_with('(') && st > 0) {
            let (ez, core) = (&sys[..k + 2], &sys[k + 2..]);
            let glue = lc.as_bytes()[st - 1].is_ascii_alphabetic() && core.starts_with(|c: char| c.is_ascii_digit());
            let lit = if glue { format!("-{core}") } else { core.to_string() };
            let pieces = [Piece::Lit(ez, 0), Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(e..t.len())];
            return assemble(&n, &pieces);
        }
        // 前に接頭語が続く (`2-ethoxyestradiol`, `1-methoxyestrone`): 系統名が数字で始まればハイフンを入れる
        let glue = st > 0 && lc.as_bytes()[st - 1].is_ascii_alphabetic() && sys.starts_with(|c: char| c.is_ascii_digit());
        let lit = if glue { format!("-{sys}") } else { sys.to_string() };
        let pieces = [Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(e..t.len())];
        return assemble(&n, &pieces);
    }
    n
}

/// ステロイドの `X 3-methyl ether`, `X trimethylsilyl ether`: O の位置の接頭語にする (`O3-methyl-X`)。
fn steroid_ether_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(body) = t.strip_suffix(" ether") else { return n };
    let Some(sp) = body.rfind(' ') else { return n };
    let (base, word) = (&body[..sp], &body[sp + 1..]);
    let lc = base.to_ascii_lowercase();
    if base.contains(' ') || !["estr", "gona", "androst", "pregn", "cholest", "cholan", "ergost", "stigmast"].iter().chain(TERPENE_STEMS).any(|x| lc.contains(x)) || !(lc.ends_with("ol") || lc.ends_with("one")) {
        return n;
    }
    let (loc, alkyl) = match word.split_once('-') {
        Some((l, a)) if !l.is_empty() && l.chars().all(|c| c.is_ascii_digit()) => (l.to_string(), a),
        _ => ("3".to_string(), word),
    };
    // `diol, dimethyl ether` (両方の O) は既存の読みに任せる
    if alkyl.is_empty() || !alkyl.ends_with("yl") || ["di", "bis", "tri"].iter().any(|m| alkyl.starts_with(m) && !alkyl.starts_with("dimethyl(")) && !word.contains('-') {
        return n;
    }
    let pre = format!("O{loc}-({alkyl})-");
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

/// 環集合の `2,2'-bi(1,3,4-thiadiazole)`, `4,4'-bi[1,3-dioxolan]-5-yl`, `1,1'-bi(cyclohexane)`: 括弧を外して `bi-` にする。
fn bi_brackets(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for i in 0..b.len().saturating_sub(4) {
        if !(lo[i..].starts_with("bi(") || lo[i..].starts_with("bi[")) || i < 2 || !(b[i - 1] == b'-' && (b[i - 2].is_ascii_digit() || b[i - 2] == b'\'')) {
            continue;
        }
        let Some(c) = matching_close(&lo[i + 2..]).map(|c| i + 2 + c) else { continue };
        let inner = &lo[i + 3..c];
        if inner.contains(['(', '[', ' ']) || !inner.ends_with(|ch: char| ch.is_ascii_alphabetic()) {
            continue;
        }
        if !matches!(b.get(c + 1), None | Some(b'-' | b' ' | b')' | b']' | b',')) {
            continue;
        }
        let lit = if inner.as_bytes()[0].is_ascii_digit() { "-" } else { "" };
        let pieces = [Piece::Src(0..i + 2), Piece::Lit(lit, i + 2), Piece::Src(i + 3..c), Piece::Src(c + 1..t.len())];
        return bi_brackets(assemble(&n, &pieces));
    }
    n
}

/// `[4,8'-bi-1-benzopyran]`, `[2,3'-bi-1-benzofuran]`: 環集合の成分を括弧で囲む (`bi(1-benzofuran)`、ベンゾピランは
/// `bichromene`)。`(dimethyl-1,2-oxazole-4-carboxamido)`: ロカントのない接頭語が N に付かないようにアシル基にする。
/// `X-diyl dicarbonochloridate` は `bis(carbonochloridate)`。
fn assembly_and_amido_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (p, w) in lo.match_indices("bi-").chain(lo.match_indices("bi[")) {
        // `-bi-1-benzo…`, `[…-bi[1]benzo…`
        if p == 0 || b[p - 1] != b'-' {
            continue;
        }
        let q = p + w.len();
        let d = lo[q..].bytes().take_while(u8::is_ascii_digit).count();
        let e = q + d + 1;
        if d == 0 || !matches!((w, b.get(q + d)), ("bi-", Some(b'-')) | ("bi[", Some(b']'))) || !lo[e..].starts_with("benz") {
            continue;
        }
        let len = lo[e..].bytes().take_while(u8::is_ascii_lowercase).count();
        let stem = ["benzothiophene", "benzopyran", "benzofuran", "benzoselenophene", "benzothiopyran"].iter().find(|s| lo[e..e + len].starts_with(**s));
        let Some(stem) = stem else { continue };
        let loc = &lo[q..q + d];
        let text = if *stem == "benzopyran" && loc == "1" { "bichromene".to_string() } else { format!("bi({loc}-{stem})") };
        // `[2,2'-bi-1-benzofuranylidene]`
        if lo[e + stem.len()..].starts_with("ylidene]") {
            hits.push((p, e + stem.len() + 7, format!("bi({loc}-{stem}ylidene)")));
            continue;
        }
        hits.push((p, e + stem.len(), text));
    }
    for (word, acyl) in [("-carboxamido", "-carbonyl)amino"), ("-sulfonamido", "-sulfonyl)amino"), ("-carbonylamino", "-carbonyl)amino"), ("-sulfonylamino", "-sulfonyl)amino")] {
        for (k, _) in lo.match_indices(word) {
            let Some(open) = lo[..k].rfind(['(', '[', '{', ')', ']', '}']).filter(|&x| matches!(b[x], b'(' | b'[' | b'{')) else { continue };
            let head = &lo[open + 1..k];
            let mult = ["dimethyl-", "trimethyl-", "diethyl-", "dichloro-", "trichloro-", "dibromo-", "difluoro-", "trifluoro-", "tetrafluoro-", "diphenyl-"].iter().find(|m| head.starts_with(**m));
            let end = k + word.len();
            if mult.is_some_and(|m| head[m.len()..].starts_with(|c: char| c.is_ascii_digit())) && matches!(b.get(end), Some(b')' | b']' | b'}')) {
                hits.push((open + 1, open + 1, "(".into()));
                hits.push((k, end, acyl.into()));
            }
        }
    }
    // `(1,4-dihydro-1,4-methanonaphthalene-9-carboxamido)`, `(1,4-methanonaphthalen-9-yloxy)`: 橋の接頭語は環の名前の
    // もので、N や O の側の接頭語ではない
    const BRIDGE: &[&str] = &["methano", "ethano", "propano", "butano", "etheno", "metheno", "epoxy", "sulfano", "epidioxy", "epithio", "epimino", "azano", "benzeno", "propeno", "buta"];
    for (word, inner) in [("-carboxamido", "-carbonyl)amino"), ("-sulfonamido", "-sulfonyl)amino"), ("-carbonylamino", "-carbonyl)amino"), ("-sulfonylamino", "-sulfonyl)amino"), ("-yloxy", "-yl)oxy")] {
        for (k, _) in lo.match_indices(word) {
            let end = k + word.len();
            if !matches!(b.get(end), Some(b')' | b']' | b'}')) {
                continue;
            }
            // 開いている括弧の直後から `word` まで
            let mut depth = 0i32;
            let open = (0..k).rev().find(|&i| {
                match b[i] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' => depth -= 1,
                    _ => {}
                }
                depth < 0
            });
            let Some(open) = open else { continue };
            let head = &lo[open + 1..k];
            let bridged = BRIDGE.iter().any(|w| {
                head.match_indices(w).any(|(i, _)| {
                    let at = head[..i].strip_suffix('(').unwrap_or(&head[..i]);
                    // `1,4:5,8-dimethanonaphthalene`
                    let at = at.strip_suffix("di").or(at.strip_suffix("tri")).filter(|h| h.ends_with('-')).unwrap_or(at);
                    let locs = at.strip_suffix('-').map_or("", |h| &h[h.after_last(|c: char| !c.is_ascii_alphanumeric() && c != ',')..]);
                    locs.split(',').count() == 2 && locs.split(',').all(|x| x.starts_with(|c: char| c.is_ascii_digit())) && at.matches(['(', '[', '{']).count() == at.matches([')', ']', '}']).count()
                })
            });
            // `(10,10-dioxo-9,10-dihydro-10lambda6-thioxanthene-3-carboxamido)` の λ も環のもの
            let lambda = head.match_indices("lambda").any(|(i, _)| {
                head[..i].ends_with(|c: char| c.is_ascii_digit()) && head[i + 6..].starts_with(|c: char| c.is_ascii_digit()) && head[i + 7..].starts_with(['-', ',']) && head[..i].matches(['(', '[', '{']).count() == head[..i].matches([')', ']', '}']).count()
            });
            if (bridged || lambda) && !hits.iter().any(|h| h.0 == k) {
                hits.push((open + 1, open + 1, "(".into()));
                hits.push((k, end, inner.into()));
            }
        }
    }
    for w in ["carbonochloridate", "carbamimidate", "carbonofluoridate", "carbonobromidate", "carbonazidate"] {
        if let Some(h) = lo.strip_suffix(&format!(" di{w}")) {
            if ["diyl", "ylene", "ylene)", "diyl)", "diyl]"].iter().any(|e| h.ends_with(e)) {
                hits.push((h.len() + 1, lo.len(), format!("bis({w})")));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// 角括弧の付け根のロカントの後が環の橋の名前か (`[1,2]benzenoanthracene`, `[3,4]epipyrroloanthracene`)。
fn ring_bridge(after: &str) -> bool {
    let after = after.to_ascii_lowercase();
    let word = |w: &str| after.strip_prefix(w).is_some_and(|r| r.starts_with(|c: char| c.is_ascii_lowercase() || c == '['));
    crate::lexicon::BRIDGE_RINGS.iter().any(|(w, _)| word(w))
}

/// CAS の `9,10[3',4']-furanoanthracene`, `9,10-[1',2']benzenoanthracene` → `9,10-[3,4]furanoanthracene`
fn cas_ring_bridge(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for (p, _) in t.match_indices('[') {
        let Some(q) = t[p..].find(']').map(|x| x + p) else { continue };
        let primed = t[p + 1..q].split(',').count() == 2 && t[p + 1..q].split(',').all(|x| x.strip_suffix('\'').is_some_and(|d| d.len() == 1 && d.as_bytes()[0].is_ascii_digit()));
        let word = q + 1 + usize::from(b.get(q + 1) == Some(&b'-'));
        let before = t[..p].strip_suffix('-').unwrap_or(&t[..p]);
        let known = |w: &str| ring_bridge(w);
        if primed && known(&t[word..]) && before.ends_with(|c: char| c.is_ascii_digit() || c == 'a' || c == 'b') {
            hits.push((before.len(), word, format!("-[{}]", t[p + 1..q].replace('\'', ""))));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `octahydro-4,7-methano[2]benzofuran` (P-25.4.3.4.1), `spiro[[3a,8]propanoazulene-1,2'-…]`: 橋の接頭語の後の
/// `[2]benzo…` は `-2-benzo…`、角括弧に入った橋のロカントは括弧なしで読む。
fn bridge_brackets(n: Normalized) -> Normalized {
    const BRIDGE: &[&str] = &["methano", "ethano", "propano", "butano", "etheno", "metheno", "epoxy", "epidioxy", "epithio", "sulfano", "epimino", "azano", "epoxymethano", "nitrilo", "benzeno", "azeno", "diazeno", "diazano", "epidithio", "disulfano", "phosphano", "silano", "borano"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for (p, _) in lo.match_indices('[') {
        let Some(q) = lo[p..].find(']').map(|x| x + p) else { continue };
        let locs = &lo[p + 1..q];
        let numeric = !locs.is_empty() && locs.split([',', ':']).all(|x| x.starts_with(|c: char| c.is_ascii_digit()) && x.bytes().all(|c| c.is_ascii_alphanumeric()));
        if !numeric {
            continue;
        }
        let head = lo[..p].trim_end_matches(')');
        let after = &lo[q + 1..];
        if ring_bridge(after) {
            continue;
        }
        // (`methano[1]benzofuro[3,2-b]pyridine` の角括弧は縮合の接頭語のもの)
        let word = after.bytes().take_while(u8::is_ascii_lowercase).count();
        if (after.starts_with("benz") || after.starts_with("naphthyridin")) && !after[word..].starts_with('[') && head.ends_with(|c: char| c.is_ascii_lowercase()) && BRIDGE.iter().any(|w| head.ends_with(w)) {
            hits.push((p, q + 1, format!("-{locs}-")));
        } else if lo[..p].ends_with(['[', '-']) && locs.contains(',') && BRIDGE.iter().any(|w| (if locs.contains(':') { after.strip_prefix("di").or(after.strip_prefix("tri")).unwrap_or(after) } else { after }).trim_start_matches('(').starts_with(w)) {
            hits.push((p, q + 1, format!("{locs}-")));
        }
    }
    replace_hits(n, &t, hits)
}

/// `6-chloropyridazine-3-amido`, `[1,1'-biphenyl]-4-amido` (PubChem): 環の名前の後の `-3-amido` は
/// carboxamido (環の C に付く C(=O)NH-)
fn ring_amido(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    let mut from = 0;
    while let Some(p) = lo[from..].find("-amido").map(|x| x + from) {
        from = p + 1;
        // 前は `<環の名前>-<ロカント>`
        let head = &lo[..p];
        let ls = head.rfind('-').unwrap_or(0);
        let loc = &head[ls + 1..];
        if ls == 0 || loc.is_empty() || !loc.bytes().all(|c| c.is_ascii_digit()) {
            continue;
        }
        let stem = &head[..ls];
        let ring = stem.ends_with(']') || ["furan", "pyran", "ene", "ine", "ole", "ane", "azine", "azole"].iter().any(|x| stem.ends_with(x)) && !["ethene", "propene", "ethane", "propane", "butane", "pentane", "hexane", "methane"].iter().any(|x| stem.ends_with(x));
        if ring {
            hits.push((p + 1, p + 6, "carboxamido".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `dibenzo[a,d]cycloheptene` (1993 以前の縮合の母体) = dibenzo[a,d][7]annulene。
/// 角括弧が縮合記述子 (前が縮合の接頭語 `...o`、中が `a,d` や `1,2-b`) のときだけ
fn fused_cycloalkene(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for (k, m) in [("cyclohepten", "[7]annulen"), ("cycloocten", "[8]annulen")] {
        let mut from = 0;
        while let Some(p) = lo[from..].find(&format!("]{k}")).map(|x| x + from) {
            from = p + 1;
            let Some(open) = lo[..p].rfind('[') else { continue };
            let inner = &lo[open + 1..p];
            let desc = !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase() && inner.len() <= 9 || b",'-".contains(&c)) && inner.split(',').all(|x| x.len() <= 5);
            if desc && open > 0 && lo.as_bytes()[open - 1] == b'o' {
                hits.push((p + 1, p + 1 + k.len(), m.to_string()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `i` 番目の文字が、核種を並べた括弧 `(3-13C,6-14C)` の中の元素記号か。
fn in_isotopes(b: &[u8], i: usize) -> bool {
    let Some(open) = b[..i].iter().rposition(|&c| matches!(c, b'(' | b')')).filter(|&k| b[k] == b'(') else { return false };
    let Some(close) = b[i..].iter().position(|&c| matches!(c, b'(' | b')')).map(|k| i + k).filter(|&k| b[k] == b')') else { return false };
    let Ok(t) = std::str::from_utf8(&b[open + 1..close]) else { return false };
    let mut any = false;
    for x in t.split(',') {
        let x = x.rsplit_once('-').map_or(x, |y| y.1);
        let k = x.bytes().take_while(u8::is_ascii_digit).count();
        let el = x[k..].trim_end_matches(|c: char| c.is_ascii_digit());
        if el.is_empty() {
            continue;
        }
        let known = matches!(el, "H" | "C" | "N" | "O" | "F" | "P" | "S" | "Cl" | "Br" | "I" | "Se" | "Si" | "B");
        if !known || !x[..k].parse::<u16>().is_ok_and(|m| m >= 8 || el == "H" && m > 0) {
            return false;
        }
        any = true;
    }
    any
}

/// 括弧の中身が同位体の記述子 (`2,3-2H2,15N`) か。
fn is_isotopes(x: &str) -> bool {
    let last = x.rsplit(['-', ',']).next().unwrap_or_default();
    let el = last.trim_start_matches(|c: char| c.is_ascii_digit());
    let mass = &last[..last.len() - el.len()];
    !x.contains([')', ']', '}']) && !mass.is_empty() && el.starts_with(|c: char| c.is_ascii_uppercase()) && !el.starts_with(['R', 'E', 'Z']) && (el != "S" || mass.starts_with('3'))
}

/// `2-methyl(N-2H)propanamido` → `2-methyl-N-deuteriopropanamido`: アミド基では鎖の接頭語と N の接頭語を分けて読む。
fn isotope_on_amido(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (w, d) in [("(N-2H)", "N-deuterio"), ("(N-3H)", "N-tritio")] {
        for (i, _) in t.match_indices(w) {
            let rest = &t[i + w.len()..];
            let word = rest.bytes().take_while(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'-' | b',')).count();
            let Some(e) = rest[..word].find("amido").filter(|&e| rest.starts_with(|c: char| c.is_ascii_lowercase()) && !rest[..e].ends_with("sulfon")) else { continue };
            let e = i + w.len() + e + 5;
            // `4-(N-2H)propanamidobenzoic acid`: 前の数字は外側のロカント
            if t[..i].ends_with('-') {
                hits.push((i, i + w.len(), format!("[{d}")));
                hits.push((e, e, "]".into()));
            } else {
                let dash = if i == 0 || t[..i].ends_with([' ', '(', '[', '{']) { "" } else { "-" };
                hits.push((i, i + w.len(), format!("{dash}{d}")));
            }
        }
    }
    hits.sort();
    if hits.is_empty() { n } else { replace_hits(n, &t, hits) }
}

/// `(4'-3H)[1,1'-biphenyl]-4-ol`: 環集合の角括弧の前にハイフンを補う。
fn isotope_before_bracket(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let hits: Vec<(usize, usize, String)> = t
        .match_indices(")[")
        .filter(|(i, _)| t[i + 2..].starts_with(|c: char| c.is_ascii_digit()) && t[..*i].rfind('(').is_some_and(|o| is_isotopes(&t[o + 1..*i])))
        .map(|(i, _)| (i, i + 1, ")-".to_string()))
        .collect();
    if hits.is_empty() { n } else { replace_hits(n, &t, hits) }
}

/// `diphenylphosphinic azide`, `N,N-dimethylphosphoramidisocyanatidic chloride`,
/// `diethyl phosphor(isothiocyanatidate)`: 擬ハロゲンの酸の語を、塩化物と同じ内部の綴りに。
fn pseudo_halide_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (i, _) in lo.match_indices("(isothiocyanatid") {
        let stem = ["phosphor", "phosphoramid", "phosphon", "sulfur", "carbon"].iter().any(|w| lo[..i].ends_with(w));
        if let (true, Some(e)) = (stem, lo[i..].find(')')) {
            hits.push((i, i + 1, String::new()));
            hits.push((i + e, i + e + 1, String::new()));
        }
    }
    if !hits.is_empty() {
        return pseudo_halide_words(replace_hits(n, &t, hits));
    }
    const PSEUDO: [&str; 4] = ["azide", "cyanide", "isocyanate", "isothiocyanate"];
    for (i, _) in lo.match_indices(' ') {
        let (head, tail) = (&lo[..i], &lo[i + 1..]);
        let word = tail.split([' ', ';']).next().unwrap_or("");
        let (di, one) = word.strip_prefix("di").map_or((false, word), |w| (true, w));
        if PSEUDO.contains(&one) {
            // 語の置き換えか、空白をハイフンに
            let swap = [("phosphinic", "phosphinoyl", false), ("phosphinothioic", "phosphinothioyl", false), ("phosphonic", "phosphoryl", true), ("phosphonothioic", "phosphorothioyl", true)];
            if let Some(w) = swap.iter().find(|w| w.2 == di && head.ends_with(w.0)) {
                hits.push((i - w.0.len(), i, w.1.to_string()));
                continue;
            }
            let glue = [("phosphonamidic", false), ("phosphonamidothioic", false), ("phosphorodiamidic", false), ("phosphorodiamidothioic", false), ("phosphinous", false), ("phosphorodiamidous", false), ("phosphoramidic", true), ("phosphoramidothioic", true), ("phosphonous", true), ("phosphoramidous", true), ("phosphinimidic", false), ("phosphonimidic", true)];
            if glue.iter().any(|w| w.1 == di && head.ends_with(w.0)) {
                hits.push((i, i + 1, "-".into()));
            }
        } else if head.ends_with("phosphorimidic") && word.strip_prefix("tri").is_some_and(|w| PSEUDO.contains(&w) || ["amide", "chloride", "fluoride", "bromide"].contains(&w))
            || (head.ends_with("phosphonimidic") && di || head.ends_with("phosphinimidic") && !di) && ["amide", "chloride", "fluoride", "bromide"].contains(&one)
            || ["chloride", "fluoride", "bromide"].contains(&one) && PSEUDO.iter().any(|w| head.ends_with(&format!("{}ic", w.trim_end_matches('e').replace("cyanat", "cyanatid"))) || head.ends_with(&format!("{}othioic", w.trim_end_matches('e').replace("cyanat", "cyanatid"))))
        {
            hits.push((i, i + 1, "-".into()));
        }
    }
    if hits.is_empty() { n } else { replace_hits(n, &t, hits) }
}

/// `(15N)-1H-indole`, `2,3-dihydro(2,3-2H2,15N)-1H-indole`: 指示水素の前の同位体 (P-82.2.3) を後ろに。
fn isotope_before_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut from = 0;
    while let Some(i) = t[from..].find(")-").map(|i| i + from) {
        from = i + 2;
        let Some(open) = t[..i].rfind('(') else { continue };
        if !is_isotopes(&t[open + 1..i]) {
            continue;
        }
        // `1H-`, `2H,4H-`, `1'H-`
        let run = t[i + 2..].bytes().take_while(|c| c.is_ascii_digit() || matches!(c, b'H' | b',' | b'\'' | b'a'..=b'd')).count();
        let h = &t[i + 2..i + 2 + run];
        let e = i + 2 + run;
        if h.is_empty() || !h.split(',').all(|x| x.len() > 1 && x.ends_with('H') && x.starts_with(|c: char| c.is_ascii_digit())) || !t[e..].starts_with('-') {
            continue;
        }
        let dash = if t[..open].is_empty() || t[..open].ends_with(['-', ' ', '(', '[', '{']) { "" } else { "-" };
        // `(4-3H)-1H-1,2,3-triazole`
        let next = if t[e + 1..].starts_with(|c: char| c.is_ascii_digit()) { "-" } else { "" };
        return isotope_before_h(assemble(&n, &[Piece::Src(0..open), Piece::Lit(dash, open), Piece::Src(i + 2..e + 1), Piece::Src(open..i + 1), Piece::Lit(next, e), Piece::Src(e + 1..t.len())]));
    }
    n
}

/// `2,2,2-tri(18F)fluoro`, `8,9-di(18F)fluoro`: 倍数の後の同位体の記述を前に (`(18F)trifluoro`)。
fn isotope_after_mult(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || !b[i - 1].is_ascii_alphabetic();
        let Some(m) = ["di", "tri", "tetra", "penta", "hexa", "bis", "tris"].iter().filter(|m| lead && lo[i..].starts_with(*m)).max_by_key(|m| m.len()) else {
            i += 1;
            continue;
        };
        let q = i + m.len();
        // `(18F)`, `(2H)`: 数字 + 元素記号の括弧
        let iso = t[q..].strip_prefix('(').and_then(|x| {
            let d = x.bytes().take_while(|c| c.is_ascii_digit()).count();
            let e = x[d..].bytes().take_while(|c| c.is_ascii_alphabetic()).count();
            (d > 0 && (1..=2).contains(&e) && x[d..].starts_with(|c: char| c.is_ascii_uppercase()) && x[d + e..].starts_with(')')).then_some(d + e + 2)
        });
        let Some(len) = iso else {
            i += 1;
            continue;
        };
        // 後ろは元素の接頭語 (`fluoro`, `chloro`, `bromo`, `iodo`)
        if !["fluoro", "chloro", "bromo", "iodo"].iter().any(|x| lo[q + len..].starts_with(x)) {
            i += 1;
            continue;
        }
        let mm = match *m {
            "bis" => "di",
            "tris" => "tri",
            x => x,
        };
        hits.push((i, q + len, format!("{}{mm}", &t[q..q + len])));
        i = q + len;
    }
    replace_hits(n, &t, hits)
}

/// `(4-chloro-N-phenylbenzene-1-sulfonamido)`, `(N,3-dimethylthiophene-2-sulfonamido)`: 括弧の中に N のロカントがある
/// 規則どおりのスルホンアミドの基は、`…sulfonamide` の名前のまま読んで N に結合点を作る (`Parser::amido_suffix`)。
/// ほかの書き換えに掛からないように、内部の綴り `sulfonamizo` にする。
fn substituted_sulfonamido(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (word, new) in [("sulfonamido", "sulfonamizo"), ("sulfinamido", "sulfinamizo"), ("carboxamido", "carboxamizo")] {
        for (e, _) in t.match_indices(word) {
            if !matches!(b.get(e + word.len()), Some(b')' | b']' | b'}')) {
                continue;
            }
            let mut depth = 0i32;
            let mut s = e;
            // 深さ 0 の文字。括弧の中は `*`
            let mut top = Vec::new();
            while s > 0 {
                match b[s - 1] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => break,
                    b'(' | b'[' | b'{' => {
                        depth -= 1;
                        top.push(b'*');
                    }
                    c if depth == 0 => top.push(c),
                    _ => {}
                }
                s -= 1;
            }
            top.reverse();
            let at = |i: usize| top.get(i).copied();
            let n_loc = (0..top.len()).any(|i| top[i] == b'N' && (i == 0 || matches!(top[i - 1], b'-' | b',')) && matches!(at(i + 1), Some(b'-' | b',')));
            // `benzene-1-sulfonamido`, `methanesulfonamido` (`phenylsulfonamido` は除く)
            let head = String::from_utf8_lossy(&top).into_owned();
            let stem = head.trim_end_matches(|c: char| c.is_ascii_digit() || matches!(c, '-' | '\''));
            let root = stem.ends_with('e') || head.ends_with('-') && head.len() >= stem.len() + 3;
            if s > 0 && n_loc && root {
                hits.push((e, e + word.len(), new.to_string()));
            }
        }
    }
    hits.sort();
    replace_hits(n, &t, hits)
}

/// `(4-chloro-N-(2-chlorobenzyl)phenylsulfonamido)` (PubChem): N の前の接頭語はスルホニルの環に付く
/// → `(N-(2-chlorobenzyl)-N-(4-chlorophenylsulfonyl)amino)`
fn prefixed_n_sulfonamido(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(e) = t[from..].find("sulfonamido").map(|x| x + from) {
        from = e + 11;
        if !matches!(b.get(from), Some(b')' | b']' | b'}')) {
            continue;
        }
        // 囲む括弧の始め s と、深さ 0 の文字
        let mut depth = 0i32;
        let mut s = e;
        let mut top = Vec::new();
        while s > 0 {
            match b[s - 1] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => break,
                b'(' | b'[' | b'{' => depth -= 1,
                _ if depth == 0 => top.push(s - 1),
                _ => {}
            }
            s -= 1;
        }
        if s == 0 {
            continue;
        }
        let Some(&p) = top.iter().find(|&&i| i > s && b[i] == b'N' && b[i - 1] == b'-' && b.get(i + 1) == Some(&b'-') && b.get(i + 2) == Some(&b'(')) else { continue };
        // N-(...) の括弧の終わり
        let mut d = 0i32;
        let mut be = None;
        for (k, &c) in b[p + 2..e].iter().enumerate() {
            match c {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => {
                    d -= 1;
                    if d == 0 {
                        be = Some(p + 2 + k + 1);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(be) = be else { continue };
        let word = &t[be..e];
        if !["phenyl", "benzene", "naphthalene", "naphthyl", "thiophene", "methane", "ethane"].iter().any(|w| word.ends_with(w)) || !word.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == b'-') {
            continue;
        }
        let pieces = [Piece::Src(0..s), Piece::Lit("N-", p), Piece::Src(p + 2..be), Piece::Lit("-N-(", be), Piece::Src(s..p - 1), Piece::Src(be..e), Piece::Lit("sulfonyl)amino", e), Piece::Src(e + 11..b.len())];
        return prefixed_n_sulfonamido(assemble(&n, &pieces));
    }
    n
}

/// `N-methylacetylamino`, `N-phenylbenzenesulfonylamino` (`...sulfonamido` から) (OPSIN・PubChem):
/// N-methyl と acetyl の 2 つの接頭語。`N-(methylacetyl)amino` と読まないように括弧を補う。
fn n_alkyl_acylamino(n: Normalized) -> Normalized {
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "sec-butyl", "cyclopropyl", "cyclobutyl", "cyclopentyl", "cyclohexyl", "cycloheptyl", "phenyl", "benzyl", "allyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl", "dodecyl", "hydroxy", "methoxy", "ethoxy", "benzyloxy", "phenoxy"];
    const ACYL_END: &[&str] = &["oyl", "acetyl", "formyl", "sulfonyl", "carbonyl"];
    const BARE: &[&str] = &["sulfonyl", "carbonyl", "sulfinyl", "thiocarbonyl"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' ');
        if !(lead && t[i..].starts_with("N-")) {
            i += 1;
            continue;
        }
        let q = i + 2;
        // `N-(4-hydroxynaphthalen-1-yl)-[1,1'-biphenyl]-4-ylsulfonamido`: 括弧の基でもよい
        let bracket_end = matches!(b[q], b'(' | b'[' | b'{').then(|| {
            let mut d = 0i32;
            for (k, c) in lo[q..].bytes().enumerate() {
                match c {
                    b'(' | b'[' | b'{' => d += 1,
                    b')' | b']' | b'}' => {
                        d -= 1;
                        if d == 0 {
                            return Some(q + k + 1);
                        }
                    }
                    _ => {}
                }
            }
            None
        }).flatten()
        // (`N-[(benzyloxy)carbonyl]-1-benzofuran-2-carboxamido` も。`N-[1,1'-biphenyl]-4-yl…` は環集合の括弧)
        .filter(|&e| b[q] == b'(' || lo[..e - 1].ends_with("yl") && !lo[q + 1..e].trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'')).starts_with("-bi") && !lo[q + 1..e].trim_start_matches(|c: char| c.is_ascii_digit() || matches!(c, ',' | '\'' | ':')).starts_with("-ter"));
        let alk = ALK.iter().filter(|a| lo[q..].starts_with(*a)).max_by_key(|a| a.len()).copied();
        let (a, r) = match (bracket_end, alk) {
            (Some(e), _) if lo[e..].starts_with('-') => ("()", e),
            // `[N-(2-methoxyphenyl)benzenesulfonamido]`: 括弧の基の直後にアシル (スルホニル) が続く
            (Some(e), _) if lo[e..].starts_with(|c: char| c.is_ascii_lowercase()) && lo[e..].split(|c: char| !c.is_ascii_lowercase()).next().is_some_and(|w| w.ends_with("sulfonamido") || w.ends_with("sulfonylamino") || w.ends_with("ecarboxamido")) => ("()", e),
            (None, Some(a)) => (a, q + a.len()),
            _ => {
                i += 1;
                continue;
            }
        };
        // 次の `amino` (か `sulfonamido`) まで (括弧の中に入らない)
        let ka = lo[r..].find("amino");
        let ks = lo[r..].find("sulfonamido").filter(|&x| ka.is_none_or(|y| x < y));
        // `N-methylthiophene-2-carboxamido` (PubChem) = N-methyl-N-(thiophene-2-carbonyl)amino
        // (`N-methyloxiranecarboxamido`, `N-methylpyrazinecarboxamido` は環の名前に直接続く)
        let kc = lo[r..].find("-carboxamido").or_else(|| lo[r..].find("ecarboxamido").filter(|&x| x > 4)).filter(|&x| ka.is_none_or(|y| x < y) && ks.is_none_or(|y| x < y));
        let (k, tail, acyl_s) = match (kc, ks, ka) {
            (Some(x), _, _) => (x, "-carboxamido".len(), format!("{}carbonyl", &t[r..r + x + 1])),
            (None, Some(x), _) => (x, "sulfonamido".len(), format!("{}sulfonyl", &t[r..r + x])),
            (None, None, Some(y)) => (y, "amino".len(), t[r..r + y].to_string()),
            _ => {
                i += 1;
                continue;
            }
        };
        let acyl_lc = acyl_s.to_ascii_lowercase();
        let acyl = acyl_lc.as_str();
        // `[1,1'-biphenyl]-4-yl` の括弧と ' は許す (CAS 風の `biphenyl-4-ylsulfonyl`)
        let balanced = {
            let mut d = 0i32;
            acyl.bytes().all(|c| {
                if c == b'[' {
                    d += 1;
                } else if c == b']' {
                    d -= 1;
                }
                d >= 0
            }) && d == 0
        };
        let plain = !acyl.is_empty()
            && balanced
            // 大文字は指示水素 `1H` だけ (`N-ethyl-1H-indole-3-carboxamido`)
            // (`N-methyl-3-oxo-3,4-dihydro-2H-1,4-benzoxazine-6-sulfonamido` も)
            && acyl_s.char_indices().all(|(k, c)| !c.is_ascii_uppercase() || c == 'H' && (kc.is_some() || ks.is_some()) && k > 0 && acyl_s.as_bytes()[k - 1].is_ascii_digit())
            && acyl.bytes().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || matches!(c, b'-' | b',' | b'[' | b']' | b'\''));
        let ends = ACYL_END.iter().any(|e| acyl.ends_with(e));
        // `phenylacetylamino` (= phenylacetyl) などアシルに付く読みが普通のものは除く
        let aryl_acetyl = matches!(a, "phenyl" | "benzyl" | "cyclohexyl" | "cyclopropyl") && matches!(acyl, "acetyl" | "propanoyl" | "butanoyl");
        let core = acyl.trim_start_matches('-');
        // (環の N を持つ `...-6-sulfonamido` は、N- を環の N に付けないように書き換える)
        let ring_n_sulfonyl = ks.is_some() && kc.is_none() && (core.contains("aza") || core.contains("azine") || core.contains("azol") || core.contains("quinolin") || core.contains("indol") || core.contains("pyrid") || core.contains("pyrrol"));
        let bare = BARE.contains(&core) || core.starts_with(|c: char| c.is_ascii_digit()) && kc.is_none() && !ring_n_sulfonyl || aryl_acetyl || core.is_empty();
        if !plain || !ends || bare {
            i += 1;
            continue;
        }
        let acyl_out = acyl_s.trim_start_matches('-');
        hits.push((r, r + k + tail, format!("-N-({acyl_out})amino")));
        i = r + k + tail;
    }
    replace_hits(n, &t, hits)
}

/// `dimethylphenylsilyl` (OPSIN・PubChem): dimethyl(phenyl)silyl。括弧のない `dimethylphenyl` を
/// キシリルに読まないように。倍数のあるアルキルの後に `phenyl` + 多価のヘテロ原子の基が続くときだけ。
fn alkyl_phenyl_silyl(n: Normalized) -> Normalized {
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "hexyl", "octyl", "vinyl", "allyl"];
    const HET: &[&str] = &["silyl", "stannyl", "germyl", "plumbyl", "silanyl", "stannanyl", "germanyl", "silane", "stannane", "germane"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || !b[i - 1].is_ascii_alphanumeric();
        let Some(m) = ["di", "tri"].iter().find(|m| lead && lo[i..].starts_with(*m)) else {
            i += 1;
            continue;
        };
        let q = i + m.len();
        let Some(a) = ALK.iter().filter(|a| lo[q..].starts_with(*a)).max_by_key(|a| a.len()) else {
            i += 1;
            continue;
        };
        let r = q + a.len();
        let pm = ["diphenyl", "phenyl"].iter().find(|p| lo[r..].starts_with(*p)).copied();
        let Some(pm) = pm else {
            i += 1;
            continue;
        };
        let h = r + pm.len();
        if !HET.iter().any(|x| lo[h..].starts_with(x)) {
            i += 1;
            continue;
        }
        hits.push((r, h, format!("({})", &t[r..h])));
        i = h;
    }
    replace_hits(n, &t, hits)
}

/// 名前の先頭の `bis(chloropalladium(1+))`, `tris(dioxouranium(2+))`: 成分を並べて書いたのと同じ。
fn metal_cation_mult(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let Some((open, k)) = [("bis", 2usize), ("tris", 3), ("tetrakis", 4), ("pentakis", 5), ("hexakis", 6)].iter().find(|x| t.starts_with(x.0)).map(|x| (x.0.len(), x.1)) else { return n };
    if !matches!(b.get(open), Some(b'(' | b'[' | b'{')) {
        return n;
    }
    let mut depth = 0;
    let Some(close) = (open..b.len()).find(|&i| {
        depth += i32::from(matches!(b[i], b'(' | b'[' | b'{')) - i32::from(matches!(b[i], b')' | b']' | b'}'));
        depth == 0
    }) else {
        return n;
    };
    let inner = &t[open + 1..close];
    let Some((head, q)) = inner.rsplit_once('(') else { return n };
    let charge = q.strip_suffix("+)").is_some_and(|d| !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()));
    let metal = head.get(head.after_last(|c: char| !c.is_ascii_lowercase())..).is_some_and(|w| ["um", "mercury", "zinc"].iter().any(|m| w.ends_with(m)) || crate::lexicon::rings::BARE.iter().any(|m| w.ends_with(m)));
    if !charge || !metal || inner.contains(' ') || b.get(close + 1) != Some(&b' ') {
        return n;
    }
    let lit = vec![inner; k].join("; ");
    replace_hits(n, &t, vec![(0, close + 1, lit)])
}

/// `magnesium bis(octyl sulfate)`, `zinc(2+) bis(O,O-diethyl phosphorodithioate)`: 括弧の中が 2 語のエステルの陰イオンは
/// 成分を並べて書いたのと同じ。2 価の基のエステル `propane-1,3-diyl bis(diphenyl phosphate)` は前の語が金属でないので触らない
fn ester_anion_mult(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (m, k) in [(" bis", 2usize), (" tris", 3), (" tetrakis", 4), (" pentakis", 5), (" hexakis", 6)] {
        for (p, _) in lo.match_indices(m) {
            let open = p + m.len();
            let b = t.as_bytes();
            if !matches!(b.get(open), Some(b'(' | b'[' | b'{')) || lo[..p].contains(';') {
                continue;
            }
            let mut depth = 0;
            let Some(close) = (open..b.len()).find(|&i| {
                depth += i32::from(matches!(b[i], b'(' | b'[' | b'{')) - i32::from(matches!(b[i], b')' | b']' | b'}'));
                depth == 0
            }) else {
                continue;
            };
            if !matches!(b.get(close + 1), None | Some(b' ')) {
                continue;
            }
            let cation = |w: &str| {
                let e = w.split_once('(').filter(|x| x.1.ends_with("+)") || x.1.chars().all(|c| "iv)".contains(c))).map_or(w, |x| x.0);
                // `digold(3+)`
                let one = ["di", "tri", "tetra"].iter().find_map(|m| e.strip_prefix(m)).filter(|_| e != w);
                crate::lexicon::rings::is_bare_metal(e) || one.is_some_and(crate::lexicon::rings::is_bare_metal) || matches!(e, "magnesium" | "lithium" | "bismuth") || e != w && e.ends_with("ium")
                    // `bis(1-methylpyridin-1-ium) bis(methyl sulfate)`
                    || w.trim_end_matches([')', ']', '}']).ends_with("ium")
            };
            if !lo[..p].split(' ').all(cation) {
                continue;
            }
            // 中の最後の空白の前がエステルの基
            let inner = &t[open + 1..close];
            let Some(sp) = inner.rfind(' ') else { continue };
            let ester = inner[..sp].ends_with("yl") || inner[..sp].ends_with(')') || inner[..sp].ends_with("yl hydrogen");
            // カルボン酸のエステル (`isooctyl thioglycolate`) は陰イオンではない
            let last = lo[open + 1 + sp + 1..close].to_string();
            let acid = ["phosph", "sulfate", "sulfite", "sulfuro", "carbono", "carbonate", "xanthate", "arson", "borate", "boronate", "borinate", "silicate"].iter().any(|w| last.contains(w));
            if !ester || !acid || !(inner.ends_with("ate") || inner.ends_with("ite")) {
                continue;
            }
            let mut pieces = vec![Piece::Src(0..p), Piece::Lit("; ", p)];
            for i in 0..k {
                if i > 0 {
                    pieces.push(Piece::Lit("; ", open + 1));
                }
                pieces.push(Piece::Src(open + 1..close));
            }
            let mut end = close + 1;
            if b.get(end) == Some(&b' ') {
                pieces.push(Piece::Lit("; ", end));
                end += 1;
            }
            pieces.push(Piece::Src(end..t.len()));
            return assemble(&n, &pieces);
        }
    }
    n
}

fn replace_hits(n: Normalized, t: &str, hits: Vec<(usize, usize, String)>) -> Normalized {
    // 重なる書き換えがあれば何もしない
    if hits.is_empty() || hits.windows(2).any(|w| w[1].0 < w[0].1) {
        return n;
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (st, en, lit) in &hits {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(lit, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `di-1H-pyrrol-2-ylmethyl`, `di-morpholin-4-yl`: 倍数の後にハイフンで続く環の基を括弧に入れる
/// (`di(1H-pyrrol-2-yl)methyl`)。
fn hyphen_mult_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        let m = ["tri-", "di-"].iter().find(|m| lo[i..].starts_with(**m) && (i == 0 || !b[i - 1].is_ascii_alphabetic()));
        let Some(m) = m else {
            i += 1;
            continue;
        };
        let st = i + m.len();
        let mut q = st;
        // 指示水素 `1H-`
        let d = lo[q..].bytes().take_while(|c| c.is_ascii_digit()).count();
        if d > 0 && lo[q + d..].starts_with("h-") {
            q += d + 2;
        }
        // ヘテロ原子のロカント `1,2,4-triazol`
        let ll = lo[q..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        if ll >= 3 && lo[q..q + ll].contains(',') && lo[q + ll..].starts_with('-') {
            q += ll + 1;
        }
        let w = lo[q..].bytes().take_while(|c| c.is_ascii_lowercase()).count();
        q += w;
        // `-2-yl`, `-4-yl`
        let ok_loc = b.get(q) == Some(&b'-') && {
            let d2 = lo[q + 1..].bytes().take_while(|c| c.is_ascii_digit()).count();
            d2 > 0 && lo[q + 1 + d2..].starts_with("-yl") && {
                q += 1 + d2 + 3;
                true
            }
        };
        if w < 4 || !ok_loc || lo[q..].starts_with("idene") || lo[q..].starts_with("ene") {
            i += 1;
            continue;
        }
        pieces.push(Piece::Src(last..st - 1));
        pieces.push(Piece::Lit("(", st - 1));
        pieces.push(Piece::Src(st..q));
        pieces.push(Piece::Lit(")", q));
        last = q;
        i = q;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `2H-2lambda6-benzothiophene-2,2-dione`: λ のロカントは複素原子のもの (`2lambda6-2-benzothiophene`)。
fn lambda_benzo_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let mut hits = Vec::new();
    for w in ["benzothiophen", "benzothiopyran", "benzoselenophen", "benzoselenopyran", "benzotellurophen"] {
        for (k, _) in lo.match_indices(w) {
            // `…2lambda6-` の数字 (1 はもとの読みと同じ)
            let Some(h) = lo[..k].strip_suffix('-') else { continue };
            let Some(h) = h.strip_suffix(|c: char| c.is_ascii_digit()).and_then(|h| h.strip_suffix("lambda")) else { continue };
            let rest = h.trim_end_matches(|c: char| c.is_ascii_digit());
            let loc = &h[rest.len()..];
            if loc.len() == 1 && loc != "1" && !rest.ends_with(',') {
                hits.push((k, rest.len()));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    let mut out = Vec::new();
    let mut pos = 0;
    for (k, l) in hits {
        out.extend([Piece::Src(pos..k), Piece::Lit(&lo[l..l + 1], k), Piece::Lit("-", k)]);
        pos = k;
    }
    out.push(Piece::Src(pos..n.text.len()));
    assemble(&n, &out)
}

/// 数字の落ちた λ `1,1-dioxo-1lambda,2-thiazinan-2-yl`: 同じ位置に `1,1-dioxo` (`-1,1-dione`, `1,1-dioxide`)
/// があれば λ6。
fn lambda_missing_digit(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for (i, _) in lo.match_indices("lambda") {
        let after = i + 6;
        if after >= b.len() || !matches!(b[after], b',' | b'-') {
            continue;
        }
        let st = lo[..i].after_last(|c: char| !c.is_ascii_digit());
        let loc = &lo[st..i];
        if loc.is_empty() {
            continue;
        }
        let dioxo = [format!("{loc},{loc}-dioxo"), format!("-{loc},{loc}-dione"), format!("{loc},{loc}-dioxide")];
        if !dioxo.iter().any(|d| lo.contains(d.as_str())) {
            continue;
        }
        pieces.push(Piece::Src(last..after));
        pieces.push(Piece::Lit("6", after));
        last = after;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS の置換基の並びが `...bis(4-phenyl)-` (乗法の括弧を閉じている) なら、その閉じ括弧の位置。
fn closed_mult(x: &str) -> Option<usize> {
    let b = x.as_bytes();
    if b.len() < 4 || b[b.len() - 1] != b'-' || !matches!(b[b.len() - 2], b')' | b']') {
        return None;
    }
    let close = b.len() - 2;
    let mut depth = 0i32;
    let mut open = None;
    for i in (0..=close).rev() {
        match b[i] {
            b')' | b']' | b'}' => depth += 1,
            b'(' | b'[' | b'{' => {
                depth -= 1;
                if depth == 0 {
                    open = Some(i);
                    break;
                }
            }
            _ => {}
        }
    }
    let open = open?;
    let pre = x[..open].to_ascii_lowercase();
    let m = ["bis", "tris", "tetrakis"].iter().find(|m| pre.ends_with(**m))?;
    // 乗法なら倍数の前に多価の基 (`methylenebis`, `(...diyl)bis`)。`N,N'-bis(4-hydroxyphenyl)-` は置換基
    let before = pre[..pre.len() - m.len()].bytes().last()?;
    if !(before.is_ascii_alphabetic() || matches!(before, b')' | b']')) {
        return None;
    }
    // 中身は置換基の接頭語で終わる (`4-phenyl`, `2-chloro`)。`bis(2-chloroethyl)-` のような置換基そのものは除く
    let inner = &x[open + 1..close];
    let last = inner.bytes().last()?;
    if !last.is_ascii_alphabetic() || !inner.contains('-') || !inner.as_bytes()[0].is_ascii_digit() {
        return None;
    }
    // 乗法の母体の前には多価の基 (`methylene`, `(...diyl)`, `oxy`) が要る: `1,1'-` のようにプライム付きの
    // ロカントで始まる
    if !x.contains('\'') {
        return None;
    }
    Some(close)
}

/// 官能種類名の `mono(p-nonylphenyl) ether`, `mono-trimethylsilyl ether`: mono の付いた置換基の語から mono と括弧を外す
/// (`... glycol p-nonylphenyl ether`)。
fn mono_class_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !(lo.ends_with(" ether") || lo.ends_with(" ester")) {
        return n;
    }
    let end = t.len() - 6;
    let Some(sp) = lo[..end].rfind(' ') else { return n };
    let w = &lo[sp + 1..end];
    let pieces = if w.starts_with("mono(") {
        if matching_close(&w[4..]) != Some(w.len() - 5) {
            return n;
        }
        vec![Piece::Src(0..sp + 1), Piece::Src(sp + 6..end - 1), Piece::Src(end..t.len())]
    } else if w.starts_with("mono-") && w.len() > 5 && w.as_bytes()[5].is_ascii_alphanumeric() {
        vec![Piece::Src(0..sp + 1), Piece::Src(sp + 6..t.len())]
    } else {
        return n;
    };
    assemble(&n, &pieces)
}

/// 付加水素の前の空白・ハイフン `naphthyridin-1 (2H)-one`, `3,4-dihydro-1-(2H)-naphthalenone` を詰める。
fn added_h_gap(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(4) {
        if !(b[i] == b' ' || b[i] == b'-') || !b[i - 1].is_ascii_digit() || b[i + 1] != b'(' {
            continue;
        }
        // `(2H)`, `(4aH)` の後が `-` か `)`
        let Some(close) = t[i + 1..].find(')').map(|k| i + 1 + k) else { continue };
        let inner = &t[i + 2..close];
        let ok = inner.ends_with('H') && inner.len() >= 2 && inner[..inner.len() - 1].chars().all(|c| c.is_ascii_alphanumeric() || c == ',') && inner.starts_with(|c: char| c.is_ascii_digit());
        // ハイフンのときは前が `-1-` の形 (`1-(2H)-naphthalenone`)
        let hy_ok = b[i] == b' ' || (i >= 2 && b[i - 2] == b'-');
        if ok && hy_ok && matches!(b.get(close + 1), Some(b'-') | Some(b')') | Some(b' ')) {
            let pieces = [Piece::Src(0..i), Piece::Src(i + 1..t.len())];
            return added_h_gap(assemble(&n, &pieces));
        }
    }
    n
}

/// 位置のない環集合 `2-iodobithiophene`, `bithiophene` → `2,2'-bithiophene` (OPSIN と同じ)。
fn unlocanted_bi(n: Normalized) -> Normalized {
    const BI: [&str; 3] = ["bithiophene", "biselenophene", "bifuran"];
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    for w in BI {
        for (i, _) in lc.match_indices(w) {
            let prev = lc[..i].chars().last();
            if prev.is_none_or(|c| c.is_ascii_alphabetic() || c == ' ' || c == '(' || c == '[') {
                pieces.push((i, w));
            }
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = vec![];
    for (i, _) in &pieces {
        out.push(Piece::Src(last..*i));
        out.push(Piece::Lit("2,2'-", *i));
        last = *i;
    }
    out.push(Piece::Src(last..t.len()));
    assemble(&n, &out)
}

/// `[1,3,5-triazine-2,4-diylbis(oxy)]…`, `[9H-fluorene-9,9-diyldi(4,1-phenylene)]…`: ロカントや指示水素で始まる
/// 中心の連結基を括弧で囲む (`[(9H-fluorene-9,9-diyl)di(…)]`)。囲まないと、前のロカントが全体のものと区別できない。
fn bracket_leading_linker(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize)> = Vec::new();
    // (`[1,1'-biphenyl]-4,4'-dicarbonylbis(azanediyl)` も)
    let acyl = ["dicarbonyl", "tricarbonyl", "tetracarbonyl", "dicarbothioyl", "tricarbothioyl", "disulfonyl", "trisulfonyl", "disulfinyl"];
    for tail in ["diyl", "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl"].into_iter().chain(acyl) {
        for (k, _) in t.match_indices(tail) {
            // `triyl` の前は `-<ロカント>-`
            let locs = t[..k].strip_suffix('-').and_then(|h| h.rsplit_once('-'));
            if !locs.is_some_and(|(_, l)| l.contains(',') && l.bytes().all(|c| c.is_ascii_alphanumeric() || matches!(c, b',' | b'\''))) {
                continue;
            }
            let e = k + tail.len();
            let Some(m) = ["bis(", "tris(", "tetrakis(", "di(", "tri(", "tetra(", "bis[", "tris[", "bis{", "tris{", "di[", "di{", "tri[", "tri{", "pentakis(", "pentakis[", "pentakis{", "hexakis(", "hexakis[", "hexakis{"].iter().find(|m| t[e..].starts_with(**m)) else { continue };
            // 連結基の始まり: 閉じていない括弧の直後か語の先頭
            let mut depth = 0i32;
            let mut st = 0;
            for x in (0..k).rev() {
                match b[x] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth > 0 => depth -= 1,
                    b'(' | b'[' | b'{' | b' ' if depth == 0 => {
                        st = x + 1;
                        break;
                    }
                    _ => {}
                }
            }
            // (`[1]benzothieno[3,2-b][1]benzothiophene-2,7-diyl` も)
            let ring = t[st..].strip_prefix('[').and_then(|r| r.split_once(']')).is_some_and(|(l, r)| l.bytes().all(|c| c.is_ascii_digit() || c == b',') && r.starts_with(|c: char| c.is_ascii_lowercase()));
            let ring = ring || acyl.contains(&tail) && b[st] == b'[';
            if !(b[st].is_ascii_digit() || ring) || t[st..e].contains(['(', '{']) {
                continue;
            }
            // 倍数の括弧が、外の括弧か語 (エステルのアルコールの語) の終わりまで続くとき
            let mut depth = 0i32;
            let close = (e + m.len() - 1..b.len()).find(|&x| {
                depth += matches!(b[x], b'(' | b'[' | b'{') as i32 - matches!(b[x], b')' | b']' | b'}') as i32;
                depth == 0
            });
            let inner = st > 0 && b[st - 1] != b' ';
            let next = close.and_then(|c| b.get(c + 1));
            if inner && matches!(next, Some(b')' | b']' | b'}')) || !inner && next == Some(&b' ') && !t[st..k].contains('\'') {
                hits.push((st, e));
            }
        }
    }
    if hits.is_empty() {
        return n;
    }
    hits.sort();
    let mut out = Vec::new();
    let mut pos = 0;
    for (s, e) in hits {
        if s < pos {
            continue;
        }
        out.extend([Piece::Src(pos..s), Piece::Lit("(", s), Piece::Src(s..e), Piece::Lit(")", e)]);
        pos = e;
    }
    out.push(Piece::Src(pos..t.len()));
    assemble(&n, &out)
}

/// CAS/PubChem の乗法名 `2,2'-azanediyldi(ethan-1-ol)`, `2,2'-oxydi(ethan-1-ol)`, `2,2',2''-nitrilotri(ethan-1-ol)`:
/// 連結基の後の `di(` / `tri(` / `tetra(` は `bis(` / `tris(` / `tetrakis(`
fn mult_di_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const LINK_ENDS: &[&str] = &["diyl", "triyl", "tetrayl", "ylene", "ylidene", "oxy", "imino", "thio", "nitrilo", "carbonyl", "sulfonyl", "sulfinyl", "azo", "sulfanyl", "peroxy", "pentayl", "hexayl", "heptayl", "octayl", "anedioyl", "enedioyl", "carbonothioyl", "carbothioyl"];
    let mut pieces = Vec::new();
    for (m, rep) in [("octa(", "octakis("), ("octa[", "octakis["), ("hepta(", "heptakis("), ("hepta[", "heptakis["), ("hexa(", "hexakis("), ("hexa[", "hexakis["), ("penta(", "pentakis("), ("penta[", "pentakis["), ("tetra(", "tetrakis("), ("tri(", "tris("), ("di(", "bis("), ("tetra[", "tetrakis["), ("tri[", "tris["), ("di[", "bis[")] {
        for (k, _) in lo.match_indices(m) {
            // `2,2'-(1,4-phenylene)di(ethan-1-ol)`, `3,3'-[1,4-phenylenebis(oxy)]di(propan-1-amine)`: 括弧の中の連結基
            // (`(methoxy)di(methyl)silyl` は 1 価の基の並び)
            let body = lo[..k].trim_end_matches([')', ']', '}']);
            let linked = body.len() < k && {
                // 括弧の中が倍数でつないだ連結基 (`…diylbis(…)`, `methylenedi(…)`, `…diyldinitrilo`) か、二価の基で終わる
                let mut d = 0i32;
                let open = (0..k).rev().find(|&x| {
                    d += matches!(lo.as_bytes()[x], b')' | b']' | b'}') as i32 - matches!(lo.as_bytes()[x], b'(' | b'[' | b'{') as i32;
                    d == 0
                });
                let inner = open.map_or("", |o| &lo[o + 1..k - 1]);
                ["diylbis", "diyldi", "diyl)bis", "diyl]bis", "methylene}bis", "methylene]bis", "methylene)bis", "sulfonylbis", "sulfinylbis", "triyltris", "triyltri", "ylenebis", "ylene)bis", "ylene]bis", "ylenedi", "oxybis", "oxydi", "sulfanediylbis", "carbonylbis", "tetrayltetrakis"].iter().any(|w| inner.contains(w))
                    || ["diyl", "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "ylene", "ylidene", "diylidene", "dinitrilo", "anedioyl", "enedioyl", "ynedioyl", "dicarbonyl", "tricarbonyl", "tetracarbonyl", "dicarbothioyl", "tricarbothioyl", "disulfonyl", "trisulfonyl", "disulfinyl"].iter().any(|e| body.ends_with(e))
                    || LINK_ENDS.iter().any(|e| body.strip_suffix(e).is_some_and(|b| ["bis(", "tris(", "tetrakis(", "phenylene", "diyl"].iter().any(|m| b.ends_with(m))))
            };
            // `butane-1,2,3,4-tetrayl tetra(prop-2-enoate)`: エステルの酸の語 (`tetraprop…` とつなげない)
            let ester = m == "tetra(" && lo[..k].ends_with("tetrayl ") && lo.ends_with("ate)");
            if ester || linked || LINK_ENDS.iter().any(|e| lo[..k].ends_with(e)) {
                pieces.push((k, m.len(), rep));
            }
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.sort();
    let mut out = Vec::new();
    let mut pos = 0;
    for (k, l, rep) in pieces {
        if k < pos {
            continue;
        }
        out.push(Piece::Src(pos..k));
        out.push(Piece::Lit(rep, k));
        pos = k + l;
    }
    out.push(Piece::Src(pos..t.len()));
    assemble(&n, &out)
}

/// `Acetohydroxamic acid`, `N-methylbenzohydroxamic acid`, `adamantanecarbohydroxamic acid`,
/// `...-3-hydroxamic acid`: ヒドロキサム酸 = N-ヒドロキシアミド (`N-hydroxy` は語の頭に)
fn hydroxamic_acid(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(k) = lo.find("hydroxamic acid") else { return n };
    let end = k + "hydroxamic acid".len();
    // (語の終わり)
    if lo[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) || lo[end..].starts_with('-') && !lo[end..].starts_with("-,") {
        return n;
    }
    let ws = lo[..k].rfind(' ').map_or(0, |i| i + 1);
    let stem = &lo[ws..k];
    if stem.is_empty() {
        return n;
    }
    let t = &n.text;
    // `2,4-pyridinedicarbohydroxamic acid`, `suberohydroxamic acid` (二塩基酸): 両方の N-ヒドロキシアミド
    const DIOIC: &[(&str, &str)] = &[
        ("oxalo", "ethanediamide"), ("malono", "propanediamide"), ("succino", "butanediamide"), ("glutaro", "pentanediamide"),
        ("adipo", "hexanediamide"), ("pimelo", "heptanediamide"), ("subero", "octanediamide"), ("azelao", "nonanediamide"), ("sebaco", "decanediamide"),
    ];
    if let Some(&(_, diamide)) = DIOIC.iter().find(|(w, _)| stem == *w) {
        return assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N,N'-dihydroxy", ws), Piece::Lit(diamide, ws), Piece::Src(end..t.len())]);
    }
    if let Some(s2) = stem.strip_suffix("dicarbo") {
        let cut = ws + s2.len();
        return assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N,N'-dihydroxy-", ws), Piece::Src(ws..cut), Piece::Lit("dicarboxamide", cut), Piece::Src(end..t.len())]);
    }
    // 語幹: `aceto` → acetamide, `carbo` → carboxamide, `-3-` → -3-carboxamide, `salicyl` → salicylamide
    let (cut, amide) = if let Some(s2) = stem.strip_suffix("carbo") {
        (ws + s2.len(), "carboxamide")
    } else if stem.ends_with('-') && stem[..stem.len() - 1].ends_with(|c: char| c.is_ascii_digit()) {
        (k, "carboxamide")
    } else if let Some(s2) = stem.strip_suffix('o') {
        (ws + s2.len(), "amide")
    } else if ["ane", "ene", "yne"].iter().any(|e| stem.ends_with(e)) {
        // `hexanehydroxamic acid`, `but-2-enehydroxamic acid` → `N-hydroxyhexanamide`
        (k - 1, "amide")
    } else if stem.ends_with("yl") || stem.ends_with("ic") || stem.ends_with("ion") {
        (k, "amide")
    } else {
        return n;
    };
    assemble(&n, &[Piece::Src(0..ws), Piece::Lit("N-hydroxy-", ws), Piece::Src(ws..cut), Piece::Lit(amide, cut), Piece::Src(end..t.len())])
}

fn pdb_italic_braces(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `5,1$l^{6},2-benzoxathiazepin`, `1$l^{4}-benzothiepine`: λ の標記
    if let Some(k) = t.find("$l^{") {
        if let Some(e) = t[k..].find('}').map(|e| e + k) {
            let d = &t[k + 4..e];
            if !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()) {
                let lit = format!("lambda{d}");
                return pdb_italic_braces(assemble(&n, &[Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(e + 1..t.len())]));
            }
        }
    }
    // (`{N}-(2-aminoethyl)`, `1{H}-pyrazol`, `[2,3-{b}]` (PubChem): `~` のない `{N}` も。中が短い文字だけのとき)
    let bare = |k: usize| -> Option<usize> {
        let e = t[k..].find('}').map(|e| e + k)?;
        let inner = &t[k + 1..e];
        let prev_ok = k == 0 || matches!(t.as_bytes()[k - 1], b'-' | b'(' | b'[' | b',' | b' ' | b'\'' | b'0'..=b'9');
        (prev_ok && !inner.is_empty() && inner.len() <= 3 && inner.bytes().all(|c| c.is_ascii_alphabetic() || c == b'\'')).then_some(e)
    };
    if !t.contains("~{") && !(0..t.len()).any(|k| t.as_bytes()[k] == b'{' && bare(k).is_some()) {
        return n;
    }
    let mut pieces = Vec::new();
    let mut pos = 0;
    let mut lits: Vec<(usize, String)> = Vec::new();
    while let Some(k) = t[pos..].find('{').map(|k| k + pos) {
        let tilde = k > 0 && t.as_bytes()[k - 1] == b'~';
        let (st, e) = if tilde {
            let Some(e) = t[k..].find('}').map(|e| e + k) else { break };
            (k - 1, e)
        } else if let Some(e) = bare(k) {
            (k, e)
        } else {
            pos = k + 1;
            continue;
        };
        let inner = &t[k + 1..e];
        let k = st;
        let rep = if inner.len() == 1 && "rsnezhRSNEZH".contains(inner) { inner.to_ascii_uppercase() } else { inner.to_string() };
        lits.push((k, rep));
        pieces.push((pos, k, e + 1));
        pos = e + 1;
    }
    let mut out = Vec::new();
    for (i, &(st, k, _)) in pieces.iter().enumerate() {
        out.push(Piece::Src(st..k));
        out.push(Piece::Lit(&lits[i].1, k));
    }
    out.push(Piece::Src(pos..t.len()));
    assemble(&n, &out)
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
