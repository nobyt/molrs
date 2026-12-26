//! 入力名の正規化。
//!
//! 文字の揺れ (プライム、ダッシュ、ギリシャ文字、上付き数字、全角) を ASCII 寄りの
//! 一つの形にそろえる。元の文字位置へ戻せるように対応表を保持する。

mod peptide;
mod carbohydrate;
mod lipid;
mod case;
mod oline;
mod spelling;
mod cas;
use peptide::*;
use carbohydrate::*;
use lipid::*;
use case::*;
use oline::*;
use spelling::*;
use cas::*;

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
        let rep: &str = if bar_a {
            skip = true;
            "beta"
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
        for _ in 0..rep.len() {
            to_orig.push(ci);
        }
        text.push_str(&rep);
    }
    while text.ends_with(' ') {
        text.pop();
        to_orig.pop();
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
                text.remove(i);
                to_orig.remove(i);
                continue;
            }
        }
        i += 1;
    }
    to_orig.push(n_chars);
    let mut n = Normalized { text, to_orig };
    // 写像で ASCII にならない文字 (`Süchembl...`, `☆`, `™`) が残れば書き換えはしない: 以下の書き換えは
    // バイト位置で切るので文字の途中で切って panic しうる。parser はその文字を読めずに失敗する
    if !n.text.is_ascii() {
        return n;
    }
    n = mojibake_prime(n);
    n = cas_hyphen_comma_space(n);
    n = cas_missing_trailing_hyphen(n);
    n = peptide_nitroanilide(n);
    n = cas_bare_functional_modifier(n);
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
    n = bare_mono_hydro(n);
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
    n = indicated_h_hyphen(n);
    n = reagent_solution(n);
    n = lower_n_locant(n);
    n = hyphen_greek_locant(n);
    n = lipid_ez_acyl(n);
    n = hyphen_glycerol(n);
    n = sulfonyl_imide_anion(n);
    n = mono_after_locant(n);
    n = alcohol_ether_derivative(n);
    n = hydroxy_alcohol_bis_ester(n);
    n = primed_ester_locants(n);
    n = metal_ic_ous(n);
    n = sec_alkyl(n);
    n = lowercased_name(n);
    n = case_fixes(n);
    n = added_h_hyphen(n);
    n = class_word_case(n);
    n = stacked_stereo(n);
    n = comma_hydrate(n);
    n = strip_solvate(n);
    n = lambda_missing_digit(n);
    n = hyphen_mult_ring_yl(n);
    n = cas_cycloalkenyl(n);
    n = cas_alkanonyl(n);
    n = elem_locant_paren(n);
    n = alkyl_phenyl_silyl(n);
    n = n_block_last(n);
    n = n_alkyl_acylamino(n);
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
    n = spelling_variants(n);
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
    n = drop_cas_index(n);
    n = drop_one_to_one(n);
    n = glued_ester(n);
    n = alkyl_style_prefixes(n);
    n = a_prefix_hyphen(n);
    n = cas_deuterium(n);
    n = cas_fusion_locants(n);
    n = di_locant_word(n);
    n = bi_indicated_h(n);
    n = bracketed_ring_locants(n);
    n = cas_element_locant_yl(n);
    n = cas_comma_space(n);
    n = greek_abbrev(n);
    n = cas_thioamide(n);
    n = unspecified_ez(n);
    n = lowercase_fischer(n);
    n = grignard(n);
    n = misc_spellings(n);
    n = uninvert(n);
    n = cas_after_uninvert(n);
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
    n = inline_greek_stereo(n);
    n = cas_thio_urea(n);
    n = cas_phenylacet_heading(n);
    n = phosphine_sulfide(n);
    n = leading_rotation(n);
    n = omp_locants(n);
    n = substituted_phenylene(n);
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
    n
}

/// `fumaramic acid` / `maleamic acid` (CAS `Fumaric acid, monoamide, ...`) の二重結合は (2E) / (2Z):
/// 立体の書かれていない語の頭に付ける (`ethyl (2E)-N-phenylfumaramate`)
fn amic_acid_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut hits = Vec::new();
    for (stem, ez) in [("fumaram", "(2E)-"), ("maleam", "(2Z)-")] {
        for (i, _) in lo.match_indices(stem) {
            let after = &lo[i + stem.len()..];
            if !(after.starts_with("ate") || after.starts_with("ic acid")) {
                continue;
            }
            let ws = lo[..i].rfind([' ', ';']).map_or(0, |k| k + 1);
            let word = &lo[ws..i];
            // 括弧の中 (置換基の一部) と、立体の書かれた語は除く
            if word.contains(['(', '[']) && !word.starts_with("n-") || word.contains("e)") || word.contains("z)") {
                continue;
            }
            hits.push((ws, ws, ez.to_string()));
        }
    }
    hits.sort();
    hits.dedup();
    replace_hits(n, &t, hits)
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

/// `3-diethylaminopropyl chloride maleate`, `benzenesulfonyl chloride sulfate`: ハロゲン化物の後の酸の陰イオン名は
/// 別の成分の酸 (塩基性の部分との塩。PubChem と OPSIN) → `3-diethylaminopropyl chloride;maleic acid`。
fn halide_acid_salt(n: Normalized) -> Normalized {
    const ACIDS: &[(&str, &str)] = &[
        ("maleate", "maleic acid"),
        ("fumarate", "fumaric acid"),
        ("oxalate", "oxalic acid"),
        ("sulfate", "sulfuric acid"),
        ("tosylate", "4-methylbenzenesulfonic acid"),
        ("mesylate", "methanesulfonic acid"),
        ("succinate", "succinic acid"),
        ("tartrate", "tartaric acid"),
        ("citrate", "citric acid"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let words: Vec<&str> = lo.split(' ').collect();
    if words.len() < 2 || t.contains(';') {
        return n;
    }
    let hal = ["chloride", "bromide", "iodide"];
    if words.len() != 3 || !hal.contains(&words[1]) || !(words[0].ends_with("yl") || words[0].ends_with("yl)")) {
        return n;
    }
    let Some(&(_, acid)) = ACIDS.iter().find(|(a, _)| words[2] == *a) else { return n };
    let at = words[0].len() + 1 + words[1].len();
    assemble(&n, &[Piece::Src(0..at), Piece::Lit(";", at), Piece::Lit(acid, at + 1)])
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

/// `Dimethylamine, hydrochloride`, `Ethyl 4-(...)piperazine-1-carboxylate, dihydrochloride`: 倒置のない名前の後の
/// `, 付加塩` はただの付加塩 (`, ` を空白に)
fn comma_addition_salt(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.rfind(", ") else { return n };
    let tail = &lo[k + 2..];
    let salts = ["hydrochloride", "monohydrochloride", "dihydrochloride", "trihydrochloride", "hydrobromide", "monohydrobromide", "dihydrobromide", "hydroiodide", "hydrofluoride"];
    if !salts.contains(&tail) {
        return n;
    }
    // 頭の部分に深さ 0 の `, ` がない (CAS の倒置名は uninvert が読む)
    let mut depth = 0i32;
    let hb = &lo.as_bytes()[..k];
    for (i, &c) in hb.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 && hb.get(i + 1) == Some(&b' ') => return n,
            _ => {}
        }
    }
    if depth != 0 || lo[..k].ends_with('-') {
        return n;
    }
    assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())])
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

/// `N-methyl3-oxo-...-sulfonamido`, `5-methyl2-furoate`, `ethyl5-amino-...-carboxylate`: yl の後のハイフン
/// (エステルの語なら空白) の抜け。`yl` + ロカント + `-` + 文字のときだけ
fn yl_locant_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    let mut i = 2;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && b[i - 1] == b'l' && b[i - 2] == b'y') {
            i += 1;
            continue;
        }
        let mut e = i;
        while e < b.len() && (b[e].is_ascii_digit() || b[e] == b',' || b[e] == b'\'') {
            e += 1;
        }
        // `2,6-dimethyl` / `4-methyl` (数字の後のハイフンと文字)、`1H-` は除く
        if !(e + 1 < b.len() && b[e] == b'-' && b[e + 1].is_ascii_alphabetic() && b[e - 1].is_ascii_digit()) {
            i = e.max(i + 1);
            continue;
        }
        // 語 (空白で区切った部分) の括弧の外の yl で、語が -ate で終わればエステルの語
        // (`2-Methoxyphenyl3,4-dimethylbenzoate`, `Diethyl4-chlorobenzylphosphonate`)
        let tok_start = t[..i].rfind(' ').map_or(0, |k| k + 1);
        let depth: i32 = b[tok_start..i].iter().map(|&c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum();
        let tok_end = t[i..].find(' ').map_or(t.len(), |k| k + i);
        // (前に語があれば、その語がエステルの語: `Ethyl 4-(...)-5-methyl2-furoate` はハイフン)
        let ester = tok_start == 0 && depth == 0 && t[..tok_end].ends_with("ate");
        hits.push((i, i, if ester { " " } else { "-" }.to_string()));
        i = e;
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
            let lst = t[..i - 1].rfind(|c: char| !(c.is_ascii_digit() || c == ',' || c == '\'' || c == 'p' || c == 'm' || c == 'o')).map_or(0, |k| k + 1);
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

/// 試薬の溶液の表示 `tert-Butylzinc bromide solution`, `quinolin-2-ylzinc bromide, 0.25 M in THF` を落とす
fn reagent_solution(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // `, 0.50 M in THF`, `, 0.5M in THF`, ` 0.32M in THF` (その後ろの説明も)
    for (i, _) in lo.match_indices(' ') {
        let tail = &lo[i + 1..];
        let mut it = tail.split(' ');
        let Some(w) = it.next() else { continue };
        let (num, m_glued) = match w.strip_suffix('m') {
            Some(x) => (x, true),
            None => (w, false),
        };
        if num.is_empty() || !num.bytes().all(|c| c.is_ascii_digit() || c == b'.') || !num.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let ok = if m_glued { it.next() == Some("in") } else { it.next() == Some("m") && it.next() == Some("in") };
        if ok && it.next().is_some() {
            let cut = if lo[..i].ends_with(',') { i - 1 } else { i };
            return reagent_solution(assemble(&n, &[Piece::Src(0..cut)]));
        }
    }
    if let Some(head) = lo.strip_suffix(" solution") {
        if head.contains(' ') {
            return assemble(&n, &[Piece::Src(0..head.len())]);
        }
    }
    n
}

/// CAS の乗法名 `Ethanol, 2,2',2''-nitrilotris-, 1,1',1''-triacetate`, `Phenol, 4,4'-(1,2-ethanediyl)bis-, 1,1'-diacetate`:
/// 各単位の 1 位の OH のエステルなのでロカントを外す (`..., triacetate`)
fn primed_ester_locants(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    for (loc, rep) in [("bis-, 1,1'-di", "bis-, di"), ("tris-, 1,1',1''-tri", "tris-, tri")] {
        let Some(k) = lo.find(loc) else { continue };
        let rest = &lo[k + loc.len()..];
        let w = rest.split([',', ' ']).next().unwrap_or("");
        if w.ends_with("ate") && !w.contains('(') {
            // `2,2',2''-nitrilotris(ethanol) triacetate` だと塩と読まれるので `...nitrilotriethyl triacetate` に
            {
                if let Some(c) = lo.find(", ").filter(|&c| c < k) {
                    let h = &lo[..c];
                    let yl = if h == "phenol" { Some("phenyl".to_string()) } else { h.strip_suffix("anol").filter(|r| r.bytes().all(|b| b.is_ascii_lowercase())).map(|r| format!("{r}yl")) };
                    if let Some(yl) = yl {
                        let m = if rep.starts_with("tris") { "tri" } else { "di" };
                        let mid = format!("{m}{yl} {m}");
                        return assemble(&n, &[Piece::Src(c + 2..k), Piece::Lit(&mid, k), Piece::Src(k + loc.len()..n.text.len())]);
                    }
                }
            }
            return assemble(&n, &[Piece::Src(0..k), Piece::Lit(rep, k), Piece::Src(k + loc.len()..n.text.len())]);
        }
    }
    n
}

/// NIST `2-hydroxybenzyl alcohol, bis(trifluoroacetate)`: 2 つの OH を両方エステルに
/// → `2-(trifluoroacetyloxy)benzyl trifluoroacetate`
fn hydroxy_alcohol_bis_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find(" alcohol, bis(") else { return n };
    let Some(acid) = lo[k + 14..].strip_suffix("ate)") else { return n };
    if acid.len() < 3 || !acid.bytes().all(|c| c.is_ascii_lowercase()) {
        return n;
    }
    let head = &lo[..k];
    if head.matches("hydroxy").count() != 1 || !head.ends_with("yl") || head.contains(' ') {
        return n;
    }
    let h = head.find("hydroxy").unwrap();
    // ロカントの後 (`2-hydroxy`) か語頭のみ
    if h > 0 && lo.as_bytes()[h - 1] != b'-' {
        return n;
    }
    let acyl = format!("({acid}yloxy)");
    let ester = format!(" {acid}ate");
    assemble(&n, &[Piece::Src(0..h), Piece::Lit(&acyl, h), Piece::Src(h + 7..k), Piece::Lit(&ester, k)])
}

/// NIST `2-fluorobenzyl alcohol trimethylsilyl ether`: alcohol の語を落として 2 つの基の ether にする
fn alcohol_ether_derivative(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let w: Vec<&str> = lo.split(' ').collect();
    // (`benzyl alcohol methyl ether` = benzyl methyl ether; 2 語の成分にしない。
    // `Isopropyl alcohol isopropyl ether` は 2 つの化合物の混合物)
    if w.len() == 4 && w[1] == "alcohol" && w[3] == "ether" && w[0].ends_with("yl") && (w[2].ends_with("silyl") || w[2].ends_with("yl") && w[0] != w[2]) {
        let k = w[0].len();
        return assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 8..n.text.len())]);
    }
    n
}

/// `1-Monooleoylglycerol`, `2-monohexadecenoylglycerol`: ロカントの後の mono は落とす
fn mono_after_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut from = 0;
    while let Some(k) = lo[from..].find("-mono").map(|x| x + from) {
        from = k + 1;
        if k > 0 && b[k - 1].is_ascii_digit() && lo[k + 5..].starts_with(|c: char| c.is_ascii_lowercase()) && !lo[k + 5..].starts_with("x") {
            return mono_after_locant(assemble(&n, &[Piece::Src(0..k + 1), Piece::Src(k + 5..n.text.len())]));
        }
    }
    n
}

/// エステルの語 `S-1-hexynyl`, `O-2-propenyl`, `S-9-thiabicyclo(3.3.1)non-6-en-2-yl` (CAS): 元素のロカントの後の
/// 置換基のロカントを括弧に入れる → `S-(1-hexynyl)`
fn element_locant_word_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut start = 0;
    for w in t.split(' ') {
        let ws = start;
        start += w.len() + 1;
        let wb = w.as_bytes();
        if wb.len() < 6 || !matches!(wb[0], b'O' | b'S') || wb[1] != b'-' || !wb[2].is_ascii_digit() {
            continue;
        }
        let lo = w.to_ascii_lowercase();
        if !lo.ends_with("yl") || ws + w.len() >= b.len() {
            continue;
        }
        // ロカントの後のハイフン
        let mut j = 2;
        while j < wb.len() && (wb[j].is_ascii_digit() || wb[j] == b',' || wb[j] == b'\'') {
            j += 1;
        }
        if wb.get(j) != Some(&b'-') || !wb.get(j + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        return element_locant_word_yl(assemble(&n, &[Piece::Src(0..ws + 2), Piece::Lit("(", ws + 2), Piece::Src(ws + 2..ws + w.len()), Piece::Lit(")", ws + w.len()), Piece::Src(ws + w.len()..t.len())]));
    }
    n
}

/// `N-1,3,4-thiadiazol-2-ylpropanamide`, `N-1,3-thiazol-2-ylacetamide`: N のロカントの後のロカント付きの環の基を
/// 括弧に入れる → `N-(1,3,4-thiadiazol-2-yl)propanamide`。基の後に名前が続くときだけ
fn n_locant_ring_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 3 < b.len() {
        let at_start = i == 0 || matches!(b[i - 1], b' ' | b'-' | b'(' | b'[');
        if !(at_start && b[i] == b'N' && b[i + 1] == b'-' && b[i + 2].is_ascii_digit()) {
            i += 1;
            continue;
        }
        let st = i + 2;
        // ロカントの並び `1,3,4-` (2 つ以上)
        let mut j = st;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if b.get(j) != Some(&b'-') || !t[st..j].contains(',') {
            i += 1;
            continue;
        }
        // 環の名前 (英字のみ) の後に `-\d+-yl`
        let mut k = j + 1;
        while k < b.len() && b[k].is_ascii_lowercase() {
            k += 1;
        }
        let mut m = k + 1;
        if b.get(k) == Some(&b'-') {
            while m < b.len() && b[m].is_ascii_digit() {
                m += 1;
            }
        }
        if k > j + 3 && m > k + 1 && t.get(m..m + 3) == Some("-yl") && b.get(m + 3).is_some_and(|c| c.is_ascii_lowercase()) {
            let e = m + 3;
            // `-ylidene`, `-ylene` は対象外
            if t[e..].starts_with("idene") || t[e..].starts_with("ene") {
                i += 1;
                continue;
            }
            return n_locant_ring_yl(assemble(&n, &[Piece::Src(0..st), Piece::Lit("(", st), Piece::Src(st..e), Piece::Lit(")", e), Piece::Src(e..t.len())]));
        }
        i += 1;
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

/// `p,p'-octylidenebisphenol`, `o,p'-DDT`: 2 つの環の o/m/p (小文字だけ。`O,O'-`, `P,P'-` は元素のロカント)
fn primed_omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for (w, to) in [("p,p'-", "4,4'-"), ("m,m'-", "3,3'-"), ("o,o'-", "2,2'-"), ("o,p'-", "2,4'-")] {
        if let Some(k) = t.find(w) {
            if k == 0 || matches!(t.as_bytes()[k - 1], b' ' | b'(' | b'[' | b'-') {
                return primed_omp_locants(assemble(&n, &[Piece::Src(0..k), Piece::Lit(to, k), Piece::Src(k + w.len()..t.len())]));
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

/// イオン液体の陰イオン `... bis(trifluoromethylsulfonyl)imide`, `bis(fluorosulfonyl)amide`, `triflimide`
/// → `...azanide` (後ろの語のとき)
fn sulfonyl_imide_anion(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(sp) = lo.rfind(' ') else { return n };
    let w = &lo[sp + 1..];
    if w == "triflimide" {
        return assemble(&n, &[Piece::Src(0..sp + 1), Piece::Lit("bis(trifluoromethylsulfonyl)azanide", sp + 1)]);
    }
    for suf in ["sulfonyl)imide", "sulfonyl)amide", "sulfonyl))imide", "sulfonyl))amide"] {
        if w.starts_with("bis(") && w.ends_with(suf) {
            let cut = t.len() - 5;
            return assemble(&n, &[Piece::Src(0..cut), Piece::Lit("azanide", cut)]);
        }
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
    "abiet", "podocarp", "pimar", "labd", "drim", "eudesm", "eremophil", "germacr", "guaian", "guai-", "guaia-", "cycloart", "cucurbit", "trichothec", "lanost", "dammar", "kaur", "olean",
    "ursan", "urs-", "lupan", "lup-", "hopan", "hop-", "spirost", "furost", "tax-", "taxa-", "taxan",
];

/// ステロイド・モルフィナンなどの CAS・PubChem `4,5-alpha-epoxy`, `17-beta-hydroxy`, `5-alpha-pregnan`,
/// `16-alpha-YL` → `4,5alpha-epoxy`, `17beta-hydroxy` (環の立体の位置)。`1-alpha-carboxybenzyl` (α 炭素) は残す
fn hyphen_greek_locant(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["morphinan", "pregn", "androst", "cholest", "estra", "estr-", "ergolin", "olean", "lupan", "lup-", "ursan", "urs-", "gonan", "cardanolide", "card-", "spirost", "furost", "bufa", "yohimban", "stigmast", "ergost", "campest", "lanost", "cholan", "chol-", "kauran", "gibban", "abietan", "labdan"];
    let lo = n.text.to_ascii_lowercase();
    if !STEMS.iter().chain(TERPENE_STEMS).any(|s| lo.contains(s)) {
        return n;
    }
    let b = lo.as_bytes();
    for g in ["-alpha-", "-beta-", "-alpha,", "-beta,", "-alpha)", "-beta)"] {
        let mut from = 0;
        while let Some(k) = lo[from..].find(g).map(|x| x + from) {
            from = k + 1;
            if k == 0 || !b[k - 1].is_ascii_alphanumeric() {
                continue;
            }
            // 直前はロカント (`5`, `4a`, `3,4` の 4) で、その前は語の区切り
            let mut j = k;
            while j > 0 && b[j - 1].is_ascii_alphanumeric() {
                j -= 1;
            }
            let loc = &lo[j..k];
            if !loc.starts_with(|c: char| c.is_ascii_digit()) || loc.len() > 3 || !(j == 0 || matches!(b[j - 1], b'-' | b',' | b'(' | b'[' | b' ')) {
                continue;
            }
            // `-alpha-` の後は接頭語・母体の語。`1-alpha-carboxybenzyl` のように後が置換基の語で母体でもないものは避けにくいので、
            // ロカントの前が `,` か名前の先頭・`-`・`(` で、後ろがステロイド位置らしい (数字 1-3 桁) ものに限る
            let after = &lo[k + g.len()..];
            if g.ends_with('-') && after.starts_with("carboxy") {
                continue;
            }
            return hyphen_greek_locant(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 1..n.text.len())]));
        }
    }
    n
}

/// 旧式の金属の酸化数の語 `ferric chloride` → `iron(3+) chloride`, `stannous chloride` → `tin(2+) chloride`
fn metal_ic_ous(n: Normalized) -> Normalized {
    const W: &[(&str, &str)] = &[
        ("ferric", "iron(3+)"), ("ferrous", "iron(2+)"), ("cupric", "copper(2+)"), ("cuprous", "copper(1+)"),
        ("stannic", "tin(4+)"), ("stannous", "tin(2+)"), ("mercuric", "mercury(2+)"), ("mercurous", "mercury(1+)"),
        ("cobaltic", "cobalt(3+)"), ("cobaltous", "cobalt(2+)"), ("manganic", "manganese(3+)"), ("manganous", "manganese(2+)"),
        ("nickelous", "nickel(2+)"), ("auric", "gold(3+)"), ("aurous", "gold(1+)"), ("plumbic", "lead(4+)"), ("plumbous", "lead(2+)"),
        ("chromic", "chromium(3+)"), ("chromous", "chromium(2+)"), ("titanous", "titanium(3+)"), ("ceric", "cerium(4+)"), ("cerous", "cerium(3+)"),
    ];
    let lo = n.text.to_ascii_lowercase();
    let mut st = 0;
    for w in lo.split(' ') {
        let en = st + w.len();
        if let Some((_, to)) = W.iter().find(|(f, _)| *f == w) {
            // 後ろに語が続くときだけ (`Cobaltic cation` も)
            if en < lo.len() {
                return metal_ic_ous(assemble(&n, &[Piece::Src(0..st), Piece::Lit(to, st), Piece::Src(en..n.text.len())]));
            }
        }
        st = en + 1;
    }
    n
}

/// CAS `B-(2-cyano-4-thiazolyl)boronic acid`: boronic acid の置換基の B ロカントは要らない
fn boronic_b_locant(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    // CAS の倒置 `Boronic acid, B-(4-methylphenyl)-`
    if let Some(r) = lo.strip_prefix("boronic acid, ") {
        if r.starts_with("b-(") || r.starts_with("b-[") {
            let i = "boronic acid, ".len();
            return assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 2..n.text.len())]);
        }
        return n;
    }
    if !lo.starts_with("b-(") && !lo.starts_with("b-[") {
        return n;
    }
    let Some(c) = match_close(&n.text, 2) else { return n };
    if !lo[c + 1..].starts_with("boronic acid") {
        return n;
    }
    assemble(&n, &[Piece::Src(2..n.text.len())])
}

/// `4'(3-methyl-1,2,4-oxadiazol-5-yl)-biphenyl`: プライム付きのロカントと括弧の間のハイフンの抜け
/// (`4'(1H)` のような指示水素は除く)
fn primed_locant_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 2..b.len() {
        if b[i] != b'(' || b[i - 1] != b'\'' {
            continue;
        }
        let mut k = i - 1;
        while k > 0 && b[k] == b'\'' {
            k -= 1;
        }
        if !b[k].is_ascii_digit() || k > 0 && b[k - 1].is_ascii_alphabetic() {
            continue;
        }
        let Some(c) = match_close(&t, i) else { continue };
        let inner = &t[i + 1..c];
        let ih = inner.split(',').all(|q| q.ends_with(['H', 'h']) && q[..q.len() - 1].bytes().all(|x| x.is_ascii_digit() || x == b'\'' || x.is_ascii_lowercase()));
        if ih || !inner.bytes().next().is_some_and(|x| x.is_ascii_alphanumeric()) || inner.len() < 3 {
            continue;
        }
        return primed_locant_paren(assemble(&n, &[Piece::Src(0..i), Piece::Lit("-", i), Piece::Src(i..t.len())]));
    }
    n
}

/// crotonic acid は (E)-but-2-enoic acid (OPSIN、PubChem の多く)。E/Z の書かれていない名前の
/// `croton...` の語 (接頭語を含む) の頭に `(E)-` を足す
fn croton_e(n: Normalized) -> Normalized {
    let lo = n.text.to_ascii_lowercase();
    let Some(i) = lo.find("croton") else { return n };
    if lo.contains("isocroton") || lo.contains("trans") || lo.contains("cis") || lo.contains("rel-") || lo.contains("crotonyl") || lo[i..].starts_with("crotonitrile") {
        return n;
    }
    let b = lo.as_bytes();
    // E/Z の記述子 `(E)`, `(2E)`, `(E,S)`, `,E)`
    for k in 0..b.len() {
        if matches!(b[k], b'e' | b'z') && k > 0 && matches!(b[k - 1], b'(' | b',' | b'0'..=b'9') && matches!(b.get(k + 1), Some(b')' | b',')) {
            return n;
        }
    }
    // 語の頭 (空白・開き括弧の直後、文字列の頭)
    let mut st = i;
    while st > 0 && !matches!(b[st - 1], b' ' | b'(' | b'[' | b'{') {
        st -= 1;
    }
    // `3-methylcrotonic acid` は立体のない二重結合
    if lo[st..i].contains("3-") || lo[st..i].contains("3,") {
        return n;
    }
    assemble(&n, &[Piece::Src(0..st), Piece::Lit("(E)-", st), Piece::Src(st..n.text.len())])
}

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

/// `3-4-biphenylylbutan-2-ol` (`3-p-biphenylyl` から) → `3-(4-biphenylyl)butan-2-ol`
fn locant_then_biphenylyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for (i, _) in t.match_indices("-biphenylyl") {
        if i < 3 || !matches!(b[i - 1], b'2' | b'3' | b'4') || b[i - 2] != b'-' || !b[i - 3].is_ascii_digit() {
            continue;
        }
        let s0 = i - 1;
        let e = i + "-biphenylyl".len();
        let pieces = [Piece::Src(0..s0), Piece::Lit("(", s0), Piece::Src(s0..e), Piece::Lit(")", e), Piece::Src(e..t.len())];
        return locant_then_biphenylyl(assemble(&n, &pieces));
    }
    n
}

/// `[2-(trimethylsilyl)-(1E)-vinyl]` → `[(1E)-2-(trimethylsilyl)vinyl]`: 括弧の中の途中の E/Z を括弧の頭へ
fn mid_bracket_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let is_ez = |x: &str| !x.is_empty() && x.split(',').all(|d| d.len() >= 2 && d.ends_with(['E', 'Z']) && d[..d.len() - 1].bytes().all(|c| c.is_ascii_digit()));
    for i in 1..b.len() {
        if b[i] != b'(' || b[i - 1] != b'-' {
            continue;
        }
        let Some(c) = t[i..].find(')').map(|x| x + i) else { continue };
        if !is_ez(&t[i + 1..c]) || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(|x| x.is_ascii_lowercase()) {
            continue;
        }
        // 直前の開き括弧 (同じ深さ)
        let mut d = 0i32;
        let mut open = None;
        for k in (0..i - 1).rev() {
            match b[k] {
                b')' | b']' => d += 1,
                b'(' | b'[' if d == 0 => {
                    open = Some(k);
                    break;
                }
                b'(' | b'[' => d -= 1,
                b' ' => break,
                _ => {}
            }
        }
        let Some(o) = open else { continue };
        if o + 1 >= i - 1 || t[o + 1..i].starts_with('(') && t[o + 1..i].contains(")-(") {
            continue;
        }
        let desc = &t[i..c + 2];
        let pieces = [Piece::Src(0..o + 1), Piece::Lit(desc, o + 1), Piece::Src(o + 1..i - 1), Piece::Src(c + 2..t.len())];
        return mid_bracket_ez(assemble(&n, &pieces));
    }
    n
}

/// `diethylaluminum chloride` → `chlorodiethylaluminum`, `diethoxyaluminum hydride` → `diethoxyaluminum`:
/// 有機の 13・14・15 族金属の母体の後のハロゲン化物は共有結合 (PubChem)
fn metal_parent_halide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 最初の 2 語 (`Diisobutylaluminum chloride water` の water は残す)
    let mut it = lo.splitn(3, ' ');
    let (Some(w), Some(cls)) = (it.next(), it.next()) else { return n };
    let metal = ["aluminum", "aluminium", "gallium", "indium", "thallium"].iter().find(|m| w.ends_with(*m) && w.len() > m.len());
    // `phenylmercury chloride`, `trimethyltin chloride`, `2-ethoxyethylthiomercury chloride`, `phenylmercury acetate`:
    // PubChem は共有結合 (`C[Hg]Cl`, `CC(=O)O[Hg]c1ccccc1`)。`chloro(phenyl)mercury` にする
    if metal.is_none() {
        let Some(m) = ["mercury", "tin", "lead"].iter().find(|m| w.ends_with(*m)) else { return n };
        let head = &w[..w.len() - m.len()];
        if !(head.ends_with("yl") || head.ends_with("yl)") || head.ends_with("yl]") || head.ends_with("ylthio")) {
            return n;
        }
        let x = match cls {
            "chloride" => "chloro",
            "dichloride" => "dichloro",
            "trichloride" => "trichloro",
            "bromide" => "bromo",
            "dibromide" => "dibromo",
            "iodide" => "iodo",
            "fluoride" => "fluoro",
            "acetate" => "(acetyloxy)",
            // `dibutyltin diacetate`, `Lead, dipentyl-, diacetate` (単数の acetate と同じく共有結合)
            "diacetate" => "bis(acetyloxy)",
            "triacetate" => "tris(acetyloxy)",
            _ => return n,
        };
        if cls != "chloride" && cls != "bromide" && cls != "iodide" && *m != "tin" && !cls.ends_with("acetate") {
            return n;
        }
        let rest = w.len() + 1 + cls.len();
        let lit = format!("{x}(");
        let pieces = [Piece::Lit(&lit, 0), Piece::Src(0..head.len()), Piece::Lit(")", head.len()), Piece::Src(head.len()..w.len()), Piece::Src(rest..t.len())];
        return assemble(&n, &pieces);
    }
    let (mult, x) = match cls {
        "chloride" => ("", "chloro"),
        "dichloride" => ("di", "chloro"),
        "bromide" => ("", "bromo"),
        "dibromide" => ("di", "bromo"),
        "iodide" => ("", "iodo"),
        "fluoride" => ("", "fluoro"),
        "hydride" => ("", ""),
        _ => return n,
    };
    let lit = format!("{mult}{x}");
    let rest = w.len() + 1 + cls.len();
    let pieces = [Piece::Lit(&lit, 0), Piece::Src(0..w.len()), Piece::Src(rest..t.len())];
    assemble(&n, &pieces)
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

/// 名前の先頭で続く立体記述子 `(E)-(S)-ethyl ...` → `(E,S)-ethyl ...`
fn stacked_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let is_desc = |x: &str| !x.is_empty() && x.split(',').all(|d| {
        let d = d.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
        matches!(d, "E" | "Z" | "R" | "S" | "R*" | "S*" | "alpha" | "beta")
    });
    if !t.starts_with('(') {
        return n;
    }
    let Some(c1) = t.find(")-(") else { return n };
    let Some(c2) = t[c1 + 3..].find(")-").map(|x| x + c1 + 3) else { return n };
    if !is_desc(&t[1..c1]) || !is_desc(&t[c1 + 3..c2]) {
        return n;
    }
    let pieces = [Piece::Src(0..c1), Piece::Lit(",", c1), Piece::Src(c1 + 3..t.len())];
    stacked_stereo(assemble(&n, &pieces))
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
            pieces.push(Piece::Lit("yl", i));
            last = i;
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
        let hit = hit.filter(|(f, _)| !(*f == "glycerol" && i > 0 && (matches!(lo.as_bytes()[i - 1], b')' | b']') || lo[..i].ends_with("sn-"))));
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

/// 縮合名の角括弧のまわりの余分なハイフン: `[1,2,4]-triazolo-[3,4-b][1,3,4]-thiadiazole`
/// → `[1,2,4]triazolo[3,4-b][1,3,4]thiadiazole`。`]-` は中身が数字とコンマだけで後ろが英小文字、
/// `o-[` は中身が縮合記述子 (`3,4-b`, `b`) のとき。
fn fusion_bracket_hyphens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(1) {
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
            let desc = !letters.is_empty() && letters.split(',').all(|x| {
                    let x = x.trim_end_matches('\'');
                    x.len() == 1 && x.as_bytes()[0].is_ascii_lowercase()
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
    let lit = format!("spiro[{x}-{locs}-{x}]");
    let pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k), Piece::Src(j + 1..t.len())];
    assemble(&n, &pieces)
}

/// 文字列の断片 (元のバイト範囲か、置き換えの文字列と対応させる位置)。
enum Piece<'a> {
    Src(std::ops::Range<usize>),
    Lit(&'a str, usize),
}

fn assemble(n: &Normalized, pieces: &[Piece]) -> Normalized {
    let mut text = String::new();
    let mut to_orig = Vec::new();
    for p in pieces {
        match p {
            Piece::Src(r) => {
                text.push_str(&n.text[r.clone()]);
                to_orig.extend_from_slice(&n.to_orig[r.clone()]);
            }
            Piece::Lit(s, at) => {
                text.push_str(s);
                let o = n.to_orig[(*at).min(n.to_orig.len() - 1)];
                to_orig.extend(std::iter::repeat_n(o, s.len()));
            }
        }
    }
    to_orig.push(*n.to_orig.last().unwrap_or(&0));
    Normalized { text, to_orig }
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

/// `X acid` → `X-ate` の語尾 (ic → ate, ous → ite)。戻り値は (残す範囲, 付ける語尾)。
fn acid_to_ate(t: &str, r: std::ops::Range<usize>) -> Option<(std::ops::Range<usize>, &'static str)> {
    let h = &t[r.clone()];
    // アミノ酸 `glycine` → glycinate, `tryptophan` → tryptophanate
    if !h.contains(' ') {
        let h = h.to_ascii_lowercase();
        for row in AA {
            if h.ends_with(&format!("{}e", row.0)) && row.0.ends_with("in") {
                return Some((r.start..r.end - 1, "ate"));
            }
            if h.ends_with(row.0) && row.0 == "tryptophan" {
                return Some((r.clone(), "ate"));
            }
        }
    }
    // `Phenol, 4-bromo-, sodium salt` → sodium 4-bromophenolate
    if !h.contains(' ') && h.ends_with("ol") {
        return Some((r, "ate"));
    }
    let stem = h.strip_suffix(" acid")?;
    // 無機酸の語幹 (`Phosphoric acid` → phosphate, `Selenious acid` → selenite)
    for (a, keep, end) in [("phosphoric", "phosph", "ate"), ("sulfuric", "sulf", "ate"), ("phosphorous", "phosph", "ite"), ("sulfurous", "sulf", "ite"), ("selenious", "selen", "ite"), ("arsenious", "arsen", "ite")] {
        if stem.eq_ignore_ascii_case(a) {
            return Some((r.start..r.start + keep.len(), end));
        }
    }
    if stem.ends_with("ic") {
        Some((r.start..r.start + stem.len() - 2, "ate"))
    } else if stem.ends_with("ous") {
        Some((r.start..r.start + stem.len() - 3, "ite"))
    } else {
        None
    }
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

/// CAS `Benzamide, 3,4-dimethoxy-N-(3-dimethylaminopropyl)thio-`: 置換基の最後の `thio-` はアミドの O を S に
/// 業者の `Z-2-(benzoylamino)...prop-2-enoic acid`, `E-4-fluorostyryl`: 括弧のない E/Z の立体記号
/// (語頭で、後ろが数字か小文字)。`Z-Ala` (ベンジルオキシカルボニル) は大文字が続くので除く。
fn bare_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    for i in 0..b.len().saturating_sub(2) {
        if matches!(b[i], b'E' | b'Z') && b[i + 1] == b'-' && (i == 0 || matches!(b[i - 1], b' ' | b'(' | b'[')) && (b[i + 2].is_ascii_digit() || b[i + 2].is_ascii_lowercase()) {
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit("(", i));
            pieces.push(Piece::Src(i..i + 1));
            pieces.push(Piece::Lit(")", i + 1));
            last = i + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// アミドの語の N 置換基 `(2-hydroxy-ethyl)-methyl` を最上位の `-` で分ける。
/// 分けた各部分は括弧で包まれているか、数字を含まない `...yl` であること。
fn amide_n_parts(r: &str) -> Vec<(usize, usize)> {
    let b = r.as_bytes();
    let mut depth = 0i32;
    let mut cuts = vec![];
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b'-' if depth == 0 && i + 1 < b.len() && (b[i + 1].is_ascii_lowercase() || matches!(b[i + 1], b'(' | b'[')) => cuts.push(i),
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
        !x.is_empty() && (matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1) || x.ends_with("yl") && !x.contains(|c: char| c.is_ascii_digit() || c == '-'))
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

/// o-, m-, p- のロカント (ベンゼン環の 2, 3, 4 位) を数字にする。
/// `[2,3']bipyridinyl` (ロカントだけを括弧に入れた環集合) → `2,3'-bipyridinyl`。
fn bracket_assembly_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'[' || b[i] == b'(' || b[i] == b'{' {
            let close = match b[i] {
                b'[' => ']',
                b'{' => '}',
                _ => ')',
            };
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',' || b[j] == b'\'') {
                j += 1;
            }
            // `[2,2'-bipyridine]-4,4'-diol`, `[1,4'-bipiperidine]-1'-yl`, `(1,1'-Biphenyl)-4-yl`: 環集合の名前を囲む括弧を外す
            if j > i + 1 && j + 3 < b.len() && b[j] == b'-' && t[i + 1..j].contains(',') && (lc[j + 1..].starts_with("bi") || lc[j + 1..].starts_with("ter")) {
                if let Some(k) = t[j..].find(close).map(|k| j + k) {
                    let inner = &t[j + 1..k];
                    let after = t[k + 1..].chars().next();
                    // `(1,4'-bipiperidin-1'-yl)` は置換基の括弧なので外さない
                    let plain = close != ')' || !inner.contains('-');
                    // `[1,1'-Biphenyl]2-yl`: 閉じ括弧の直後のロカントの前にハイフンを入れる
                    let digit_after = close != ')' && after.is_some_and(|c| c.is_ascii_digit());
                    if plain && !inner.contains(['[', '(', ' ']) && (matches!(after, None | Some('-' | ' ' | ',' | ')')) || digit_after) {
                        pieces.push(Piece::Src(last..i));
                        // `dimethoxy[1,1'-biphenyl]` → dimethoxy-1,1'-biphenyl
                        // (倍数 `Di[1,1'-biphenyl]-2-yl` の後には入れない)
                        let word = lc[..i].rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
                        let mult = ["di", "tri", "tetra", "bis", "tris", "tetrakis"].contains(&word);
                        if i > 0 && b[i - 1].is_ascii_alphabetic() && !mult {
                            pieces.push(Piece::Lit("-", i));
                        }
                        pieces.push(Piece::Src(i + 1..k));
                        if digit_after {
                            pieces.push(Piece::Lit("-", k));
                        }
                        last = k + 1;
                        i = k + 1;
                        continue;
                    }
                }
            }
            // `[2,3']bipyridinyl`, `(1,1')binaphthalenyl`
            if j > i + 1 && j + 2 < b.len() && b[j] == close as u8 && &lc[j + 1..j + 3] == "bi" && t[i + 1..j].contains(',') {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Src(i + 1..j));
                pieces.push(Piece::Lit("-", j));
                last = j + 1;
                i = j + 1;
                continue;
            }
        }
        i += 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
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
        if s == k || s < last || !(s == 0 || matches!(b[s - 1], b'(' | b'[' | b' ')) || !lo[s..k].contains(',') {
            continue;
        }
        // 環集合の名前の終わり (`-` + ロカント + `-diyl`/`-triyl`)
        let name_start = k + 2;
        let Some(dash) = lo[name_start..].find('-').map(|d| d + name_start) else { continue };
        let mut q = dash + 1;
        while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',' || b[q] == b'\'') {
            q += 1;
        }
        if q == dash + 1 || !(lo[q..].starts_with("-diyl") || lo[q..].starts_with("-triyl") || lo[q..].starts_with("-tetrayl")) {
            continue;
        }
        if lo[name_start..dash].contains(['(', '[', ' ']) {
            continue;
        }
        // biphenyl は保持名の環: `1,1'-biphenyl-4,4'-diylbis(oxy)` → biphenyl-4,4'-diylbis(oxy)
        if &lo[name_start..dash] == "biphenyl" {
            if &lo[s..k] == "1,1" {
                pieces.push(Piece::Src(last..s));
                last = name_start;
            }
            continue;
        }
        pieces.push(Piece::Src(last..s));
        pieces.push(Piece::Lit("[", s));
        pieces.push(Piece::Src(s..dash));
        pieces.push(Piece::Lit("]", dash));
        last = dash;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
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
        let ls = t[..k - 1].rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |x| x + 1);
        let locs = &t[ls..k - 1];
        if locs.split(',').count() != 2 || locs.split(',').any(|x| x.is_empty()) || ls < 2 || b[ls - 1] != b'-' {
            continue;
        }
        // 直前は置換基の接頭語 (`2-methyl-`, `2,5-dichloro-`, `tetramethyl-`)。`imino-p-phenyleneimino`,
        // `tetramethylenedi-p-phenylene` のような連結の語は除く
        const SUBS: &[&str] = &["methyl", "ethyl", "propyl", "butyl", "chloro", "bromo", "fluoro", "iodo", "nitro", "methoxy", "ethoxy", "hydroxy", "cyano", "phenyl", "isopropyl", "tert-butyl"];
        let w0 = lo[..ls - 1].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |x| x + 1);
        let chunk = &lo[w0..ls - 1];
        let chunk = ["di", "tri", "tetra", "bis"].iter().find_map(|m| chunk.strip_prefix(m)).unwrap_or(chunk);
        if !SUBS.contains(&chunk) {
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

fn omp_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    // `m-hydroxycrotonanilide` (CAS `Crotonanilide, m-hydroxy-`): 括弧の外の o/m/p はアニリドのフェニル (2'/3'/4')
    let lo = t.to_ascii_lowercase();
    let anilide = lo.rsplit([' ', '-', ',']).next().is_some_and(|w| w.ends_with("anilide") && w.len() > 7);
    let depth_at = |i: usize| b[..i].iter().map(|&c| match c { b'(' | b'[' | b'{' => 1i32, b')' | b']' | b'}' => -1, _ => 0 }).sum::<i32>();
    for i in 0..b.len().saturating_sub(2) {
        let lead_ok = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',');
        if lead_ok && matches!(b[i], b'o' | b'm' | b'p') && b[i + 1] == b'-' && (b[i + 2].is_ascii_alphabetic() || matches!(b[i + 2], b'(' | b'[')) {
            pieces.push(Piece::Src(last..i));
            // `p-phenylene` は二価: 1,4-phenylene
            let phenylene = t[i + 2..].to_ascii_lowercase().starts_with("phenylene");
            let primed = anilide && !phenylene && depth_at(i) == 0;
            pieces.push(Piece::Lit(
                match (b[i], phenylene) {
                    (b'o', false) if primed => "2'",
                    (b'm', false) if primed => "3'",
                    (_, false) if primed => "4'",
                    (b'o', false) => "2",
                    (b'm', false) => "3",
                    (_, false) => "4",
                    (b'o', true) => "1,2",
                    (b'm', true) => "1,3",
                    (_, true) => "1,4",
                },
                i,
            ));
            last = i + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// アミノ酸 (母体の語幹, L の記述子, D の記述子)。
const AA: &[(&str, &str, &str)] = &[
    ("allylglycin", "2S", "2R"),
    ("glycin", "", ""),
    ("sarcosin", "", ""),
    ("phenylalanin", "S", "R"),
    ("isoleucin", "2S,3S", "2R,3R"),
    ("norleucin", "2S", "2R"),
    ("leucin", "2S", "2R"),
    ("norvalin", "2S", "2R"),
    ("valin", "2S", "2R"),
    ("alanin", "2S", "2R"),
    ("homoserin", "2S", "2R"),
    ("serin", "2S", "2R"),
    ("threonin", "2S,3R", "2R,3S"),
    ("methionin", "2S", "2R"),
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

/// 語頭の `di-2-thienyl ketone`, `Di-2-ethylhexyl phthalate`, `tri-4-tolyl phosphate`
/// → `bis(2-thienyl) ketone` (倍数の後にロカント付きの置換基)。
fn di_locant_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if i > 0 && b[i - 1] != b' ' {
            continue;
        }
        let lo = t[i..].to_ascii_lowercase();
        let Some((m, rep)) = [("di-", "bis("), ("tri-", "tris("), ("tetra-", "tetrakis(")].into_iter().find(|(m, _)| lo.starts_with(m)) else { continue };
        let j = i + m.len();
        let mut k = j;
        while k < b.len() && (b[k].is_ascii_digit() || b[k] == b',' || b[k] == b'\'') {
            k += 1;
        }
        // `di-p-tolyl`
        if k == j && matches!(b.get(j), Some(b'o' | b'm' | b'p')) && b.get(j + 1) == Some(&b'-') {
            k = j + 1;
        }
        if k == j || b.get(k) != Some(&b'-') || !b.get(k + 1).is_some_and(|c| c.is_ascii_alphabetic()) {
            continue;
        }
        let end = t[k..].find(' ').map_or(b.len(), |x| k + x);
        // 語の中に括弧があれば (`di-2-pyridinyl(...)`) 触らない。語が最後なら置換基ではない
        if end == b.len() || t[j..end].contains(['(', ')', '[', ']']) || !t[..end].ends_with("yl") {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(rep, i), Piece::Src(j..end), Piece::Lit(")", end), Piece::Src(end..b.len())];
        return di_locant_word(assemble(&n, &pieces));
    }
    n
}

/// 環の名前の前の角括弧のロカント `[1,3]thiazolidine`, `[2]benzopyran` (縮合名の成分の書き方)
/// を `1,3-thiazolidine` にする。縮合の接頭語の後 (`benzo[1,3]dioxole`) と環集合 (`[2,3']bi...`) はそのまま。
fn bracketed_ring_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if b[i] != b'[' || !(i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j == i + 1 || b.get(j) != Some(&b']') || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            continue;
        }
        if t[j + 1..].starts_with("bi") || t[j + 1..].starts_with("ter") {
            continue;
        }
        // 多重母体の基本成分 `benzo[1,2-d:4,5-d']bis([1,3]thiazole)`
        if i > 0 && b[i - 1] == b'(' && ["]bis", "]tris", "]tetrakis"].iter().any(|w| t[..i - 1].ends_with(w)) {
            continue;
        }
        // 縮合の接頭語 `[1,2,4]triazolo[4,3-a]`: 語の後に縮合記述子が続く
        let w = t[j + 1..].find(|c: char| !c.is_ascii_lowercase()).map_or(b.len(), |k| j + 1 + k);
        if matches!(b.get(w), Some(b'[' | b'(')) || t[j + 1..w].ends_with('o') && w < b.len() && b[w] != b']' && b[w] != b'-' {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Src(i + 1..j), Piece::Lit("-", j), Piece::Src(j + 1..b.len())];
        return bracketed_ring_locants(assemble(&n, &pieces));
    }
    n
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
        let prev_ok = i > 0 && (lo.as_bytes()[i - 1].is_ascii_alphabetic() || lo.as_bytes()[i - 1] == b')');
        if prev_ok && (j == lo.len() || lo.as_bytes()[j] == b' ') {
            return assemble(&n, &[Piece::Src(0..i), Piece::Lit(r, i), Piece::Src(j..t.len())]);
        }
    }
    phosphorane(n)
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
            let glued = k > 0 && (lo.as_bytes()[k - 1].is_ascii_alphabetic() || lo.as_bytes()[k - 1] == b')');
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

/// `1,3-Bis(phenylmethyl) 2-(phenylmethylene)propanedioate`, `1,4-diethyl butanedioate` (CAS): 同じ基の
/// エステルの語の位置番号は酸の基の番号で、どれも同じなので外す → `bis(phenylmethyl) ...propanedioate`
fn symmetric_ester_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.find(' ') else { return n };
    let w = &t[..sp];
    let last = t.rsplit(' ').next().unwrap_or("").to_ascii_lowercase();
    if !(last.ends_with("dioate") || last.ends_with("trioate") || last.ends_with("dicarboxylate") || last.ends_with("tricarboxylate")) || t[sp + 1..].contains(' ') {
        return n;
    }
    let Some(dash) = w.find('-') else { return n };
    let locs = &w[..dash];
    if !locs.contains(',') || !locs.split(',').all(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit())) {
        return n;
    }
    let k = locs.split(',').count();
    // 部分エステル (`1,2-dimethyl ...tricarboxylate`) は位置が意味を持つ
    let acids = if last.ends_with("dioate") || last.ends_with("dicarboxylate") { 2 } else { 3 };
    if k != acids {
        return n;
    }
    let rest = w[dash + 1..].to_ascii_lowercase();
    let mults: &[&str] = match k {
        2 => &["di", "bis"],
        3 => &["tri", "tris"],
        _ => return n,
    };
    if !mults.iter().any(|m| rest.starts_with(m)) || !(rest.ends_with("yl") || rest.ends_with("yl)")) {
        return n;
    }
    assemble(&n, &[Piece::Src(dash + 1..t.len())])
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
        if ["yn", "diyn", "triyn", "tetrayn"].iter().any(|y| r.starts_with(y)) {
            return ene_before_yne(assemble(&n, &[Piece::Src(0..k + 2), Piece::Src(k + 3..t.len())]));
        }
    }
    n
}

/// `piperidine-1,4-dicarboxylic acid 1-tert-butyl ester 4-methyl ester` → `... acid 1-tert-butyl 4-methyl ester`
fn repeated_locant_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.ends_with(" ester") || !lo.contains(" acid ") {
        return n;
    }
    let b = lo.as_bytes();
    for (k, _) in lo.match_indices(" ester ") {
        // `... acid 3-ethoxy-propyl ester methyl ester`: 後ろが 1 語の基 + ester でも
        let next_alkyl = lo[k + 7..].strip_suffix(" ester").is_some_and(|w| !w.contains(' ') && w.ends_with("yl"));
        if (b.get(k + 7).is_some_and(|c| c.is_ascii_digit()) || next_alkyl) && lo[..k].contains(" acid ") {
            return repeated_locant_ester(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 6..t.len())]));
        }
    }
    n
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
            if i > 0 && matches!(lo.as_bytes()[i - 1], b')' | b']') && !lo.contains(' ') {
                return assemble(&n, &[Piece::Src(0..i), Piece::Lit(to, i)]);
            }
        }
    }
    n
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

/// PubChem の `Ethyl-4-bromobutyrate`, `tert-Butyl-4-(...)piperidine-1-carboxylate`, `Methyl-2-(...)acetate`:
/// エステルのアルキルと陰イオンの語がハイフンでつながっている。名前の頭のアルキルの後に位置番号が続き、
/// 全体が `-ate` で終わるなら、ハイフンを空白にしてエステルとして読む。
fn hyphenated_ester_alkyl(n: Normalized) -> Normalized {
    const ALKYL: &[&str] = &[
        "methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "sec-butyl", "tert-butyl", "t-butyl", "pentyl", "hexyl", "heptyl", "octyl", "benzyl", "allyl", "phenyl", "vinyl",
        "2-ethylhexyl", "cyclohexyl", "n-butyl", "n-propyl",
    ];
    let lc = n.text.to_ascii_lowercase();
    // `Methyl2-[(4-benzylpiperazin-1-yl)carbonyl]phenylcarbamate`: 空白もハイフンもなくロカントに続く
    let glued = ALKYL.iter().filter(|a| lc.starts_with(*a) && lc.as_bytes().get(a.len()).is_some_and(|c| c.is_ascii_digit())).max_by_key(|a| a.len());
    let (a, gap) = match glued {
        Some(a) if lc[a.len()..].trim_start_matches(|c: char| c.is_ascii_digit()).starts_with(['-', ',', '\'']) => (a, 0),
        _ => {
            let Some(a) = ALKYL.iter().filter(|a| lc.starts_with(*a) && lc.as_bytes().get(a.len()) == Some(&b'-')).max_by_key(|a| a.len()) else { return n };
            (a, 1)
        }
    };
    let k = a.len();
    if !lc.as_bytes().get(k + gap).is_some_and(|c| c.is_ascii_digit()) {
        return n;
    }
    // 最初の語が陰イオンの語 (`...carboxylate`, `...butyrate`)。塩の語 (`hydrochloride`) は後ろに残ってもよい。
    // 2 語なら後ろが `carboxylate` などの接尾語の語 (`Ethyl-2-isopropyl-5-pyrimidine carboxylate`)
    let words: Vec<&str> = lc.split(' ').filter(|w| !matches!(*w, "hydrochloride" | "hydrobromide" | "dihydrochloride" | "salt" | "hydrate")).collect();
    let ate = |w: &str| w.ends_with("ate") && !w.ends_with("hydrate");
    let ok = match words.as_slice() {
        [w] => ate(w),
        [_, w] => ["carboxylate", "sulfonate", "carbodithioate", "carbothioate"].iter().any(|x| w.ends_with(x)),
        _ => false,
    };
    // 陽イオン (`Benzyl-2-hydroxydodecyldimethylammonium benzoate`) や別のエステルの語があれば対象外
    if !ok || lc.contains("ium") || lc.contains(" ester") || lc.contains(" acid") {
        return n;
    }
    let pieces = [Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + gap..n.text.len())];
    assemble(&n, &pieces)
}

/// ラクトンの接尾語 `-olide` (P-65.6.3.5.1): `pimara-7,15-dien-19,6-olide` は C19 のカルボキシ基と C6 の O の環状エステル。
/// `6,19-epoxypimara-7,15-dien-19-one` と同じ構造なので、そう書き直す。鎖の `butan-4-olide` は 1 と 4 の間
/// (`1,4-epoxybutan-1-one`)。
fn olide_lactone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let Some(i) = lc.find("-olide") else { return n };
    let e = i + "-olide".len();
    if lc.as_bytes().get(e).is_some_and(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    // 位置番号の始まり (前の `-`)
    let Some(j) = lc[..i].rfind('-') else { return n };
    let loc = &lc[j + 1..i];
    let parts: Vec<&str> = loc.split(',').collect();
    let num = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
    let face = |x: &str| {
        let d = x.find(|c: char| !c.is_ascii_digit()).unwrap_or(x.len());
        d > 0 && matches!(&x[d..], "" | "alpha" | "beta")
    };
    let (prefix, one) = match parts.as_slice() {
        [a, b] if num(a) && face(b) => (format!("{},{}-epoxy-", &t[j + 1 + a.len() + 1..i], a), a.to_string()),
        // 逆順 (`eremophil-7(11)-en-8beta,12-olide`): 面の記述子の付いた方が O の炭素、番号だけの方がカルボニル
        [a, b] if num(b) && face(a) && !num(a) => (format!("{},{}-epoxy-", &t[j + 1..j + 1 + a.len()], b), b.to_string()),
        [a] if num(a) && lc[..j].ends_with('n') => (format!("1,{a}-epoxy-"), "1".to_string()),
        _ => return n,
    };
    // 語の始め。全体の立体 `(1beta,4E,...)-` の後ろに入れる
    let w = lc[..j].rfind(' ').map_or(0, |k| k + 1);
    let ins = if lc[w..].starts_with('(') {
        let mut depth = 0;
        let mut close = None;
        for (k, c) in lc[w..j].char_indices() {
            match c {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(w + k);
                        break;
                    }
                }
                _ => {}
            }
        }
        match close {
            Some(c) if lc.as_bytes().get(c + 1) == Some(&b'-') && lc[w + 1..c].chars().all(|ch| ch.is_ascii_alphanumeric() || ",'*".contains(ch)) => c + 2,
            _ => w,
        }
    } else {
        w
    };
    let suffix = format!("{one}-one");
    let pieces = [Piece::Src(0..ins), Piece::Lit(&prefix, ins), Piece::Src(ins..j + 1), Piece::Lit(&suffix, j + 1), Piece::Src(e..t.len())];
    assemble(&n, &pieces)
}

/// `ent-3beta-hydroxypimar-8(14)-ene`, `7-oxo-ent-abieta-8,11,13-triene`: 鏡像の母体。`ent-` を母体の語幹の直前に
/// 寄せて `entpimar` とし、parser が鏡像の母体として読む (kaurane は CAS の母体が ent なので ent_to_parent で済む)
fn ent_glue(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &[
        "isopimar", "pimar", "abiet", "podocarp", "labd", "drim", "eudesm", "eremophil", "germacr", "cycloart", "cucurbit", "trichothec", "olean", "urs", "lup", "hop",
        "lanost", "dammar",
    ];
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = lc.as_bytes();
    let Some(i) = (0..lc.len()).find(|&k| lc.is_char_boundary(k) && lc[k..].starts_with("ent-") && (k == 0 || !b[k - 1].is_ascii_alphabetic())) else { return n };
    let rest = &lc[i + 4..];
    // 語幹の最初の出現 (語の途中の `labd` などは前が英字でも置換基の後ろなので可)
    let Some((off, _)) = STEMS.iter().filter_map(|st| rest.find(st).map(|o| (o, st))).min_by_key(|x| x.0) else { return n };
    // 間に空白 (別の語) があれば対象外
    if rest[..off].contains(' ') {
        return n;
    }
    let at = i + 4 + off;
    let pieces = [Piece::Src(0..i), Piece::Src(i + 4..at), Piece::Lit("ent", at), Piece::Src(at..t.len())];
    assemble(&n, &pieces)
}

/// IUPAC の `ent-...kaurane` (`ent-6alpha,9alpha-dihydroxy-15-oxokaur-16-en-19-oic acid`, `16beta-hydroxy-ent-kauran-19-oic acid`):
/// CAS の kaurane が ent の骨格なので、`ent-` を除き番号の付いた α/β を入れ替える (R/S はそのまま)
fn ent_to_parent(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !lo.contains("kaur") {
        return n;
    }
    let Some(k) = lo.find("ent-").filter(|&k| k == 0 || matches!(lo.as_bytes()[k - 1], b'-' | b'(' | b' ')) else { return n };
    let b = lo.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    let mut i = 0;
    while i < b.len() {
        if i == k {
            pieces.push(Piece::Src(last..k));
            last = k + 4;
            i = k + 4;
            continue;
        }
        let digit_before = i > 0 && (b[i - 1].is_ascii_digit() || b[i - 1] == b'-' && i >= 2 && b[i - 2].is_ascii_digit() || b[i - 1] == b',' || b[i - 1] == b'(');
        let g = if lo[i..].starts_with("alpha") { Some(("alpha", "beta")) } else if lo[i..].starts_with("beta") { Some(("beta", "alpha")) } else { None };
        // 番号の付いた記述子 (`7alpha`, `(4beta,7beta)`) だけ。糖の `beta-D-` は除く
        if let (Some((from, to)), true) = (g, digit_before) {
            let e = i + from.len();
            let sugar = lo[e..].starts_with("-d-") || lo[e..].starts_with("-l-");
            let numbered = b[i - 1].is_ascii_digit() || b[i - 1] == b'-' || lo[..i].ends_with("(") && lo[e..].starts_with([',', ')']);
            if !sugar && numbered {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit(to, i));
                last = e;
                i = e;
                continue;
            }
        }
        i += 1;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// エステルのアルコールの語 `1,2-phenylene diacetate`, `1,4-phenylene bis(benzoate)` → `benzene-1,4-diyl ...`
fn phenylene_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.find("-phenylene ") else { return n };
    // 前はロカントの組 `1,4` (語頭)
    let st = lo[..k].rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |i| i + 1);
    let locs = &lo[st..k];
    if locs.len() != 3 || !(st == 0 || lo.as_bytes()[st - 1] == b' ') {
        return n;
    }
    let after = &lo[k + "-phenylene ".len()..];
    let word = after.split(' ').next().unwrap_or("");
    if !(word.ends_with("ate") || word.ends_with("ate)")) || after.contains(' ') {
        return n;
    }
    let lit = format!("benzene-{}-diyl ", &t[st..k]);
    assemble(&n, &[Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(k + "-phenylene ".len()..t.len())])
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

/// アルカロイドの母体の名前の `3-alpha-(4-chlorophenyl)tropane`, `2-beta-carbomethoxy`: ロカントと面の記述子の間の
/// ハイフンを除く (`3alpha-(4-chlorophenyl)`)。母体が面の系のときだけ
fn hyphenated_face_locant(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if !["tropan", "morphinan", "cinchonan", "ergolin", "yohimban"].iter().any(|p| lo.contains(p)) {
        return n;
    }
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    for (k, _) in lo.match_indices('-') {
        if k == 0 || !b[k - 1].is_ascii_digit() || k >= 2 && b[k - 2].is_ascii_alphabetic() {
            continue;
        }
        let Some(g) = ["alpha-", "beta-"].iter().find(|g| lo[k + 1..].starts_with(**g)) else { continue };
        // `alpha-` の後は基の名前 (文字か括弧)
        if !lo[k + 1 + g.len()..].starts_with(|c: char| c.is_ascii_alphabetic() || c == '(' || c == '[') {
            continue;
        }
        pieces.push(Piece::Src(last..k));
        last = k + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// CAS の `[5alpha,7alpha(R)]-`, `(5-alpha,7-alpha(R))-`: 7α の置換基の α 炭素 (`7-methanol` の C) の R/S
/// → `(5alpha,7alpha,alphaR)-`
fn greek_carbinol_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for pat in ["alpha(r)", "alpha(s)", "beta(r)", "beta(s)"] {
        let Some(k) = lo.find(pat) else { continue };
        // 前は数字 (`7alpha(R)`, `7-alpha(R)`)
        let pre = lo[..k].trim_end_matches('-');
        if !pre.ends_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        let g = &pat[..pat.len() - 3];
        let e = k + pat.len();
        let cip = t[e - 2..e - 1].to_ascii_uppercase();
        let lit = format!("{g},alpha{cip}");
        let mut pieces = vec![Piece::Src(0..k), Piece::Lit(&lit, k)];
        // 外側の角括弧 `[5alpha,...]-` は丸括弧に
        let open = lo[..k].rfind('[').filter(|&o| !lo[o..k].contains(']') && lo[e..].starts_with("]"));
        if let Some(o) = open {
            pieces = vec![Piece::Src(0..o), Piece::Lit("(", o), Piece::Src(o + 1..k), Piece::Lit(&lit, k), Piece::Lit(")", e), Piece::Src(e + 1..t.len())];
            return greek_carbinol_stereo(assemble(&n, &pieces));
        }
        pieces.push(Piece::Src(e..t.len()));
        return greek_carbinol_stereo(assemble(&n, &pieces));
    }
    n
}

/// `...spiro[...]-4-one.hydrochloride`, `X.HCl`, `X.TFA`, `X.H2O`: 点でつないだ塩・付加物 → 語
fn dot_salt_suffix(n: Normalized) -> Normalized {
    const MAP: &[(&str, &str)] = &[
        ("HCl", "hydrochloride"),
        ("2HCl", "dihydrochloride"),
        ("3HCl", "trihydrochloride"),
        ("hydrochloride", "hydrochloride"),
        ("dihydrochloride", "dihydrochloride"),
        ("HBr", "hydrobromide"),
        ("2HBr", "dihydrobromide"),
        ("hydrobromide", "hydrobromide"),
        ("HI", "hydroiodide"),
        ("H2O", "hydrate"),
        ("TFA", "compd. with trifluoroacetic acid"),
        ("CH3CO2H", "compd. with acetic acid"),
        ("AcOH", "compd. with acetic acid"),
        ("H2SO4", "compd. with sulfuric acid"),
        ("TsOH", "compd. with 4-methylbenzenesulfonic acid"),
        ("NH3", "compd. with ammonia"),
        ("MeOH", "compd. with methanol"),
    ];
    let t = n.text.clone();
    let Some(k) = t.rfind('.') else { return n };
    let tail = &t[k + 1..];
    let Some(&(_, word)) = MAP.iter().find(|(a, _)| *a == tail) else { return n };
    let before = t[..k].bytes().last();
    if k == 0 || !before.is_some_and(|c| c.is_ascii_alphanumeric() || matches!(c, b')' | b']')) || t[..k].ends_with("compd") {
        return n;
    }
    // `.MeOH` の前にも点の付加物があれば繰り返す。語に直したものは後ろに並べる
    let head = dot_salt_suffix(assemble(&n, &[Piece::Src(0..k)]));
    let w = format!(" {word}");
    let hl = head.text.len();
    assemble(&head, &[Piece::Src(0..hl), Piece::Lit(&w, hl)])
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

/// 複数語の名前の先頭の旋光の記号 `(+/-)-Bis(2-butyl) ether` は外す (構造には関わらない)。
fn leading_rotation(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `(+/-)Linalool, ...`: ハイフンの抜け
    for r in ["(+)", "(-)", "(+/-)", "(+-)"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_uppercase()) && rest[1..].starts_with(|c: char| c.is_ascii_lowercase()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
        }
    }
    for r in ["(+)-", "(-)-", "(+/-)-", "(+-)-"] {
        if let Some(rest) = t.strip_prefix(r) {
            if rest.contains(' ') && rest.starts_with(|c: char| c.is_ascii_alphabetic()) {
                return assemble(&n, &[Piece::Src(r.len()..t.len())]);
            }
            // `(+)-(5S,7S)-...`: 旋光の後に立体記述子 (rac は +/- の意味なので残す)
            if r != "(+/-)-" && r != "(+-)-" && rest.starts_with('(') {
                if let Some(c) = rest.find(")-") {
                    let inner = &rest[1..c];
                    let stereo = !inner.is_empty()
                        && inner.split(',').all(|x| {
                            let d = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'' || c.is_ascii_lowercase() && c != 'r' && c != 's');
                            matches!(d, "R" | "S" | "E" | "Z" | "r" | "s")
                        });
                    if stereo {
                        return assemble(&n, &[Piece::Src(r.len()..t.len())]);
                    }
                }
            }
        }
    }
    n
}

/// 空白を落としたエステル `tert-Butyl(3-chloro-[1,1'-biphenyl]-2-yl)carbamate` → `tert-Butyl (...)carbamate`
/// (1 語だけの陰イオンは成分として成り立たないので、先頭のアルキルはエステルの基)。
fn glued_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains(' ') || !lo.ends_with("ate") {
        return n;
    }
    for a in ["tert-butyl", "methyl", "ethyl", "benzyl", "propyl", "isopropyl", "butyl", "allyl"] {
        if lo.starts_with(a) && matches!(lo.as_bytes().get(a.len()), Some(b'(' | b'[')) {
            let mut close = match_close(&t, a.len());
            // `Methyl(X){Y}acetate`: 括弧が続いてもよい
            while let Some(c) = close.filter(|&c| matches!(t.as_bytes().get(c + 1), Some(b'(' | b'[' | b'{'))) {
                close = match_close(&t, c + 1);
            }
            // 括弧が語の最後の部分 (`...)carbamate`) の前で閉じるときだけ
            if close.is_some_and(|c| t[c + 1..].bytes().all(|x| x.is_ascii_lowercase())) {
                return assemble(&n, &[Piece::Src(0..a.len()), Piece::Lit(" ", a.len()), Piece::Src(a.len()..t.len())]);
            }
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

/// `5-bromo-6-fluoroisatoic anhydride`: 慣用名の番号はアントラニル酸のもの (N の付く炭素が 2)。
/// 3,1-ベンゾオキサジンの番号に直す (3→8, 4→7, 5→6, 6→5)。OPSIN・PubChem と同じ。
fn isatoic_locants(n: Normalized) -> Normalized {
    const ISATOIC: [&str; 7] = ["", "", "", "8", "7", "6", "5"];
    // `2-hexyl-3-methylmaleic anhydride`: マレイン酸の 2, 3 は furan-2,5-dione の 3, 4
    const MALEIC: [&str; 7] = ["", "", "3", "4", "", "", ""];
    let n = trivial_anhydride_locants(n, "isatoic anhydride", &ISATOIC);
    let n = trivial_anhydride_locants(n, "maleic anhydride", &MALEIC);
    // 接頭語の付いた `methylmaleic anhydride` (語の頭でないので慣用句の表では置き換わらない)
    let lo = n.text.to_ascii_lowercase();
    match lo.find("maleic anhydride") {
        Some(k) if k > 0 && n.text.as_bytes()[k - 1].is_ascii_alphabetic() || k > 0 && n.text.as_bytes()[k - 1] == b')' => {
            let e = k + "maleic anhydride".len();
            assemble(&n, &[Piece::Src(0..k), Piece::Lit("furan-2,5-dione", k), Piece::Src(e..n.text.len())])
        }
        _ => n,
    }
}

fn trivial_anhydride_locants(n: Normalized, word: &str, map: &[&'static str; 7]) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(end) = lo.find(word) else { return n };
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = Vec::new();
    let last0 = 0;
    let mut depth = 0i32;
    // 同じ語の中だけ (`3,3-dimethoxypropene maleic anhydride` の 3,3 は別の成分)
    let mut i = {
        let mut d = 0i32;
        let mut k = end;
        while k > 0 {
            match b[k - 1] {
                b')' | b']' | b'}' => d += 1,
                b'(' | b'[' | b'{' => d -= 1,
                b' ' if d == 0 => break,
                _ => {}
            }
            k -= 1;
        }
        k
    };
    let mut last = last0;
    while i < end {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            _ => {}
        }
        // 外側の位置番号の並び `5-`, `5,6-`
        let lead = i == 0 || matches!(b[i - 1], b'-' | b' ');
        if depth == 0 && lead && b[i].is_ascii_digit() {
            let mut j = i;
            while j < end && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if b.get(j) == Some(&b'-') && t[i..j].split(',').all(|x| x.parse::<usize>().is_ok_and(|d| d < 7 && !map[d].is_empty())) {
                for (k, x) in t[i..j].split(',').enumerate() {
                    let at = i + t[i..j].split(',').take(k).map(|y| y.len() + 1).sum::<usize>();
                    pieces.push(Piece::Src(last..at));
                    pieces.push(Piece::Lit(map[x.parse::<usize>().unwrap_or(0)], at));
                    last = at + 1;
                }
            }
            i = j;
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

/// 塩の比 ` (1:1)` (`hydrochloride (1:1)`) は成分 1 つずつなので外す。
/// CAS の付加物 `A--hydrogen chloride (1/1)` → `A hydrochloride`, `A--bromide (1/1)` → `A bromide`。
fn drop_one_to_one(n: Normalized) -> Normalized {
    let t = n.text.clone();
    // `..., hydrochloride salt`, `... sodium salt`: 末尾の salt は成分名に何も足さない
    if let Some(body) = t.strip_suffix(" salt").or_else(|| t.strip_suffix(" Salt")) {
        let last = body.rsplit([' ', ',']).next().unwrap_or("").to_ascii_lowercase();
        if last.ends_with("ide") || last.ends_with("ate") || last.ends_with("ite") {
            return drop_one_to_one(assemble(&n, &[Piece::Src(0..body.len())]));
        }
    }
    // `2-chloro-5-methylbenzamide, hydrochloride`: コンマの後が陰イオンの語 1 つだけ
    if t.matches(", ").count() == 1 && !t.contains(';') {
        let k = t.find(", ").unwrap_or(0);
        let tail = &t[k + 2..];
        let lo = tail.to_ascii_lowercase();
        let anion = !tail.contains([' ', '-', '(', ',']) && (lo.ends_with("chloride") || lo.ends_with("bromide") || lo.ends_with("iodide") || lo.ends_with("fluoride") || lo.ends_with("sulfate") || lo.ends_with("nitrate") || lo.ends_with("maleate") || lo.ends_with("fumarate") || lo.ends_with("tartrate") || lo.ends_with("citrate") || lo.ends_with("mesylate") || lo.ends_with("acetate") || lo.ends_with("oxalate") || lo.ends_with("phosphate"));
        let head = &t[..k];
        if anion && !head.ends_with('-') && !head.contains(' ') && head.contains(|c: char| c.is_ascii_digit()) {
            return drop_one_to_one(assemble(&n, &[Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())]));
        }
    }
    if let Some(body) = t.strip_suffix(" (1/1)") {
        if body.matches("--").count() == 1 {
            let k = body.find("--").unwrap_or(0);
            let b = &body[k + 2..];
            let mut pieces = vec![Piece::Src(0..k), Piece::Lit(" ", k)];
            if let Some(rest) = b.strip_prefix("hydrogen ") {
                if !rest.contains(' ') {
                    pieces.push(Piece::Lit("hydro", k + 2));
                    pieces.push(Piece::Src(k + 11..body.len()));
                    return assemble(&n, &pieces);
                }
            }
        }
    }
    // CAS の付加物の一般形 `A--B (1/2)`, `5,7-Dibromo-2-methylquinolin-8-yl benzoate--5,7-dibromoquinolin-8-ol (1/1)`:
    // `;` 区切りの成分にして比の数だけ並べる (`hydrogen chloride` は `chlorane`)。空白で並べると
    // 前の成分の最後の語 (`benzoate`) と次の成分が 1 つの名前に読まれる
    if let Some(open) = t.rfind(" (").filter(|_| t.ends_with(')') && t.contains("--")) {
        let ratio: Vec<usize> = t[open + 2..t.len() - 1].split('/').map(|x| x.parse().unwrap_or(0)).collect();
        let body = &t[..open];
        let parts: Vec<(usize, usize)> = {
            let mut v = Vec::new();
            let mut st = 0;
            for (k, _) in body.match_indices("--") {
                v.push((st, k));
                st = k + 2;
            }
            v.push((st, body.len()));
            v
        };
        if ratio.len() >= 2 && ratio.len() == parts.len() && ratio.iter().all(|&r| (1..=6).contains(&r)) && parts.iter().all(|&(a, b)| b > a) {
            let mut pieces = Vec::new();
            for (&(a, b), &r) in parts.iter().zip(&ratio) {
                let lo = body[a..b].to_ascii_lowercase();
                let hx = match lo.as_str() {
                    "hydrogen chloride" => Some("chlorane"),
                    "hydrogen bromide" => Some("bromane"),
                    "hydrogen iodide" => Some("iodane"),
                    "hydrogen fluoride" => Some("fluorane"),
                    _ => None,
                };
                for _ in 0..r {
                    if !pieces.is_empty() {
                        pieces.push(Piece::Lit(";", a));
                    }
                    match hx {
                        Some(h) => pieces.push(Piece::Lit(h, a)),
                        None => pieces.push(Piece::Src(a..b)),
                    }
                }
            }
            return assemble(&n, &pieces);
        }
    }
    // CAS の 1 価の陽イオン `Benzenediazonium, 2-methoxy-, sulfate (1:1)`: 1:1 なので硫酸水素イオン
    // `Ethanaminium, ..., carbonate (1:1)` = HCO3-, `phosphate (1:1)` = H2PO4-
    for (an, h) in [("sulfate", "hydrogen "), ("carbonate", "hydrogen "), ("sulfite", "hydrogen "), ("phosphate", "dihydrogen ")] {
        let suf = format!(", {an} (1:1)");
        if let Some(body) = t.strip_suffix(suf.as_str()) {
            let head = body.split(',').next().unwrap_or("");
            if !head.contains(' ') && (head.ends_with("ium") || head.ends_with("onium")) && !head.ends_with("diium") {
                let k = body.len();
                return assemble(&n, &[Piece::Src(0..k + 2), Piece::Lit(h, k + 2), Piece::Src(k + 2..k + 2 + an.len())]);
            }
        }
    }
    // `Tetramethylammonium phosphate (1:1)`, `tetrabutylammonium sulfate (1:1)`: 1 語の 1 価の陽イオンも同じ
    for (an, h) in [("sulfate", "hydrogen "), ("carbonate", "hydrogen "), ("sulfite", "hydrogen "), ("phosphate", "dihydrogen ")] {
        let suf = format!(" {an} (1:1)");
        if let Some(body) = t.strip_suffix(suf.as_str()) {
            let lo = body.to_ascii_lowercase();
            let mono = ["onium", "inium", "olium", "azolium", "idinium", "aminium"].iter().any(|x| lo.ends_with(x))
                || ["sodium", "potassium", "lithium", "cesium", "caesium", "rubidium"].contains(&lo.as_str());
            if !body.contains([' ', ',', ';']) && mono && !lo.ends_with("diium") && !lo.ends_with("triium") && !lo.contains("bis(") {
                let k = body.len();
                return assemble(&n, &[Piece::Src(0..k + 1), Piece::Lit(h, k + 1), Piece::Src(k + 1..k + 1 + an.len())]);
            }
        }
    }
    // `Quinolinium, 1-ethyl-, triiodide`: 陽イオンの後の triiodide は I3- (`phosphorus triiodide` は PI3)
    for pat in ["ium, triiodide", "ium triiodide"] {
        let cas = pat.contains(',') && t.split(',').next().is_some_and(|h| !h.contains(' ') && h.ends_with("ium")) && t.ends_with(", triiodide");
        if let Some(k) = t.rfind(pat).filter(|&k| k + pat.len() == t.len()).or_else(|| cas.then(|| t.len() - pat.len())) {
            let at = k + pat.len() - "triiodide".len();
            return assemble(&n, &[Piece::Src(0..at), Piece::Lit("triiodanide", at)]);
        }
    }
    let Some(k) = t.find(" (1:1)") else { return n };
    let after = &t[k + 6..];
    if !(after.is_empty() || after.starts_with(',') || after.starts_with(';') || after.starts_with(' ')) {
        return n;
    }
    drop_one_to_one(assemble(&n, &[Piece::Src(0..k), Piece::Src(k + 6..t.len())]))
}

/// ステロイドの名前の中の記述子 `17beta-hydroxy`, `3alpha,4beta,7alpha-trihydroxy`, `androstan-17beta-ol`:
/// ロカントから外して名前の前の立体の部分に集める (`(17beta)-17-hydroxy...`)。
fn inline_greek_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();

    let mut found: Vec<String> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b',' | b'(' | b'[' | b' ');
        if !lead || !b[i].is_ascii_digit() || i > 0 && b[i - 1].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut q = i;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        let Some(g) = ["alpha", "beta"].iter().find(|g| t[q..].starts_with(**g)) else {
            i = q;
            continue;
        };
        let e = q + g.len();
        // 立体の部分 `(3beta,5alpha)-` の中は除く
        let in_block = t[..i].rfind('(').is_some_and(|o| t[o..].find(')').is_some_and(|c| o + c > e && t.get(o..o + c + 2).is_some_and(stereo_block)));
        if !matches!(b.get(e), Some(b'-' | b',')) || in_block {
            i = e;
            continue;
        }
        found.push(t[i..e].to_string());
        // `5alpha-androstane`, `5beta-cholan-24-oic acid`: 母体の直前なら位置ごと外す
        let next = t[e + 1..].to_ascii_lowercase();
        let parent_next = b[e] == b'-' && ["estr", "gon", "androst", "pregn", "chol", "ergost", "stigmast", "lanost", "dammar", "kaur", "abiet", "podocarp", "pimar", "isopimar", "labd", "drim", "cycloart", "cucurbit", "eudesm", "eremophil", "trichothec", "tax-", "taxa-", "taxan", "olean", "urs", "lup", "hop", "spirost", "furost", "cardenolid", "card-20", "bufadienolid", "bufa-20", "cinchonan", "morphinan", "tropan", "nortropan", "ergolin", "yohimban", "dihydrocinchonan", "10,11-dihydrocinchonan"].iter().any(|x| next.starts_with(x));
        cuts.push(if parent_next { (i, e + 1) } else { (q, e) });
        i = e;
    }
    if found.is_empty() {
        return n;
    }
    // `17alpha-vinylestradiol` (= 17alpha-vinyl ... 17beta-diol): 同じ位置の記述子は後の (接尾語の) ものを残す。
    // 環の面の規則が OH を指す基に選び、もう 1 つの基は反対の面になる
    let loc = |x: &str| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
    let found: Vec<String> = found.iter().enumerate().filter(|(i, x)| !found[i + 1..].iter().any(|y| loc(y) == loc(x))).map(|(_, x)| x.clone()).collect();
    let block = format!("({})-", found.join(","));
    let mut pieces = vec![Piece::Lit(&block, 0)];
    let mut last = 0;
    for &(st, en) in &cuts {
        pieces.push(Piece::Src(last..st));
        last = en;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// CAS の略記 `, (3b,5a)-`, `, (11a)-`: ステロイドの α/β に戻す。
fn greek_abbrev(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(o) = t.rfind(", (") else { return n };
    let o = o + 2;
    let Some(c) = t[o..].find(")-").map(|c| o + c) else { return n };
    if c + 2 != t.len() {
        return n;
    }
    let items: Vec<&str> = t[o + 1..c].split(',').collect();
    let abbr = |it: &str| {
        let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
        d.len() < it.len() && matches!(d, "a" | "b")
    };
    if !items.iter().all(|it| abbr(it)) {
        return n;
    }
    let out: Vec<String> = items
        .iter()
        .map(|it| {
            let d = it.trim_start_matches(|ch: char| ch.is_ascii_digit());
            format!("{}{}", &it[..it.len() - d.len()], if d == "a" { "alpha" } else { "beta" })
        })
        .collect();
    let lit = out.join(",");
    let pieces = [Piece::Src(0..o + 1), Piece::Lit(&lit, o + 1), Piece::Src(c..t.len())];
    assemble(&n, &pieces)
}

/// CAS の後置の立体の部分 `(R)-`, `(3beta,5alpha)-`, `(2E,4Z)-` (置換基の部分ではない)。
fn stereo_block(x: &str) -> bool {
    let Some(inner) = x.strip_prefix('(').and_then(|r| r.strip_suffix(")-")) else { return false };
    !inner.is_empty()
        && inner.split(',').all(|it| {
            let it = it.trim_start_matches(|c: char| c.is_ascii_digit());
            let it = it.trim_start_matches('\'');
            matches!(it, "R" | "S" | "E" | "Z" | "R*" | "S*" | "RS" | "SR" | "alpha" | "beta" | "xi" | "alphaR" | "alphaS")
        })
}

/// 括弧の中の `(1, 2, 4-triazol-1-yl)`, `(4 Cyanobenzyl)`: ロカントの間の空白を詰める
fn spaced_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces = vec![];
    let mut last = 0;
    let mut depth = 0i32;
    for i in 0..b.len() {
        // `2,2-difluorobenzo [d][1,3]dioxol-5-yl`, `imidazo [1,2-b]pyrazol-1-yl`: 縮合接頭語と縮合記述子の間の空白
        if b[i] == b' ' && i >= 4 && i + 1 < b.len() && b[i + 1] == b'[' && b[i - 1].eq_ignore_ascii_case(&b'o') && b[i - 4..i].iter().all(|c| c.is_ascii_alphabetic()) {
            let close = t[i + 1..].find(']').map(|k| i + 1 + k);
            let desc_ok = close.is_some_and(|c| {
                c > i + 2 && t[i + 2..c].bytes().all(|x| x.is_ascii_alphanumeric() || matches!(x, b',' | b'-' | b'\'' | b':')) && b.get(c + 1).is_some_and(|x| x.is_ascii_alphabetic() || *x == b'[')
            });
            if desc_ok {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        // `4,6-bis (1,1-dimethylethyl)`: 倍数と括弧の間の空白
        if b[i] == b' ' && i + 1 < b.len() && b[i + 1] == b'(' {
            let w = t[..i].rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("").to_ascii_lowercase();
            if matches!(w.as_str(), "bis" | "tris" | "tetrakis" | "pentakis" | "hexakis") {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        // `[4-(bromomethyl) benzoyl]`, `(2-isopropyl phenyl)`, `[t-butyl(dimethyl)silyl] oxybutyl` (括弧の中): 語の切れ目の空白
        if b[i] == b' ' && depth > 0 && i >= 2 && i + 1 < b.len() && b[i + 1].is_ascii_lowercase() {
            let prev_bracket = matches!(b[i - 1], b')' | b']');
            let prev_yl = t[..i].ends_with("yl") && !t[..i].ends_with("acyl");
            let next_word: String = t[i + 1..].chars().take_while(|c| c.is_ascii_lowercase()).collect();
            // 次の語全体 (空白か、この括弧の閉じまで): `pentyl prop-2-enoate` のエステルは空白のまま
            let mut d = 0i32;
            let tok: String = t[i + 1..]
                .chars()
                .take_while(|&c| {
                    match c {
                        '(' | '[' | '{' => d += 1,
                        ')' | ']' | '}' => d -= 1,
                        _ => {}
                    }
                    c != ' ' && d >= 0
                })
                .collect::<String>()
                .to_ascii_lowercase();
            let class_word = ["acid", "ester", "ether", "ketone", "salt", "and", "or", "compound", "with", "hydrochloride", "acetate", "chloride", "bromide", "iodide"].contains(&next_word.as_str())
                || ["ate", "ide", "ite"].iter().any(|x| tok.ends_with(x));
            if (prev_bracket || prev_yl) && !class_word && next_word.len() >= 3 {
                pieces.push(Piece::Src(last..i));
                last = i + 1;
                continue;
            }
        }
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            b' ' if depth > 0 && i >= 2 && i + 1 < b.len() => {
                if b[i - 1] == b',' && b[i - 2].is_ascii_digit() && b[i + 1].is_ascii_digit() {
                    pieces.push(Piece::Src(last..i));
                    last = i + 1;
                } else if b[i - 1].is_ascii_digit() && matches!(b[i - 2], b'(' | b'[') && b[i + 1].is_ascii_alphabetic() {
                    pieces.push(Piece::Src(last..i));
                    pieces.push(Piece::Lit("-", i));
                    last = i + 1;
                }
            }
            _ => {}
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// `5,6-chrysenequinone`, `9,10-phenanthrenequinone` = chrysene-5,6-dione
fn ene_quinone(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(q) = lo.find("enequinone") else { return n };
    let e = q + "enequinone".len();
    // 語幹の始めの前にロカント 2 つ `a,b-`
    let ws = lo[..q].rfind(|c: char| !c.is_ascii_lowercase()).map_or(0, |k| k + 1);
    let Some(lead) = lo[..ws].strip_suffix('-') else { return n };
    let ls = lead.rfind(|c: char| !(c.is_ascii_alphanumeric() || c == ',')).map_or(0, |k| k + 1);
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

/// `phenylboronic acid pinacol ester`, `imidazole-4-boronic acid pinacol ester`
/// = 2-(...)-4,4,5,5-tetramethyl-1,3,2-dioxaborolane
fn pinacol_boronate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(stem) = lo.strip_suffix("boronic acid pinacol ester").or_else(|| lo.strip_suffix("boronic acid, pinacol ester")) else { return n };
    if stem.is_empty() || stem.contains(' ') {
        return n;
    }
    // 基の名前: `...phenyl` はそのまま、`...imidazole-4-` は `...imidazol-4-yl`
    let mut pieces = vec![Piece::Lit("2-[", 0)];
    if stem.ends_with("yl") {
        pieces.push(Piece::Src(0..stem.len()));
    } else if let Some(s2) = stem.strip_suffix('-') {
        let Some(h) = s2.rfind('-') else { return n };
        let ring = &s2[..h];
        let cut = if ring.ends_with('e') { h - 1 } else { h };
        pieces.push(Piece::Src(0..cut));
        pieces.push(Piece::Src(h..s2.len()));
        pieces.push(Piece::Lit("-yl", s2.len()));
    } else {
        return n;
    }
    pieces.push(Piece::Lit("]-4,4,5,5-tetramethyl-1,3,2-dioxaborolane", t.len()));
    assemble(&n, &pieces)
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

/// 置き換えでつながった `2-phenylamino3,4-dihydronaphthalen...`: 小文字の語の直後のロカント列 + `-` の前にハイフンを入れる。
fn glued_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut at = vec![];
    for i in 3..b.len() {
        if !(b[i].is_ascii_digit() && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase() && b[i - 3].is_ascii_lowercase()) {
            continue;
        }
        if t[..i].ends_with("lambda") {
            continue;
        }
        let mut q = i;
        while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',') {
            q += 1;
        }
        if b.get(q) == Some(&b'-') && b.get(q + 1).is_some_and(|c| c.is_ascii_lowercase()) && b[q - 1].is_ascii_digit() {
            at.push(i);
        }
    }
    if at.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for &p in &at {
        pieces.push(Piece::Src(last..p));
        pieces.push(Piece::Lit("-", p));
        last = p;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
}

/// ステロイドの慣用名を系統名にする (立体はステロイドの記述子で書き、後で前にまとめる)。
const STEROID_TRIVIAL: &[(&str, &str)] = &[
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
    let ates: Vec<(String, String)> = STEROID_TRIVIAL
        .iter()
        .filter_map(|(name, sys)| Some((format!("{}ate", name.strip_suffix("ic acid")?), format!("{}ate", sys.strip_suffix("ic acid")?))))
        .collect();
    let all = STEROID_TRIVIAL.iter().map(|&(a, b)| (a, b)).chain(ates.iter().map(|(a, b)| (a.as_str(), b.as_str())));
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

/// 1 語のエステル `Ethyl-1-(...)cyclopentanecarboxylate`, `Methyl-2'-chloro-2,4'-bipyridine-3-carboxylate`:
/// 先頭の単純なアルキルの後のハイフンを空白にする (OPSIN・PubChem の読み)。
fn hyphen_ester_alkyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains(' ') || lo.contains(';') || !(lo.ends_with("oate") || lo.ends_with("carboxylate") || lo.ends_with("sulfonate")) || lo.contains("ium") || lo.contains("id-") {
        return n;
    }
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "tert-butyl", "benzyl", "phenyl", "allyl"];
    // `(S)-methyl-2-amino-3-phenylpropanoate`, `(R,E)-tert-butyl-2-...`: 先頭の立体記述子は酸の語へ移す
    let st = if lo.starts_with('(') {
        lo.find(")-").filter(|&c| lo[1..c].bytes().all(|x| matches!(x, b'r' | b's' | b'e' | b'z' | b',' | b'*') || x.is_ascii_digit())).map_or(0, |c| c + 2)
    } else {
        0
    };
    let body = ["di", "tri", ""].iter().find_map(|m| lo[st..].strip_prefix(m).and_then(|r| ALK.iter().find(|a| r.starts_with(&format!("{a}-"))).map(|a| st + m.len() + a.len())));
    let Some(k) = body else { return n };
    if !lo.as_bytes().get(k + 1).is_some_and(|c| c.is_ascii_digit()) {
        return n;
    }
    let pieces = [Piece::Src(st..k), Piece::Lit(" ", k), Piece::Src(0..st), Piece::Src(k + 1..t.len())];
    assemble(&n, &pieces)
}

/// `N-2-naphthylbenzamide`, `3-(allyloxy)-N-2-biphenylylbenzamide`: N- の後のロカント付きの基を括弧で囲む。
fn n_locant_aryl(n: Normalized) -> Normalized {
    const ARYL: &[&str] = &[
        "biphenylyl", "naphthyl", "naphthalenyl", "pyridyl", "pyridinyl", "quinolyl", "quinolinyl", "isoquinolyl", "thienyl", "furyl", "anthryl", "phenanthryl",
        "thiazolyl", "pyrimidinyl", "pyrazinyl", "indolyl", "imidazolyl", "benzothiazolyl", "benzimidazolyl", "fluorenyl", "adamantyl", "norbornyl", "furanyl", "thiophenyl",
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut pieces: Vec<Piece> = vec![];
    let mut last = 0;
    let mut i = 0;
    while i + 4 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if !(lead && t.as_bytes()[i] == b'N' && b[i + 1] == b'-' && b[i + 2].is_ascii_digit()) {
            i += 1;
            continue;
        }
        let mut q = i + 2;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        if b.get(q) != Some(&b'-') {
            i += 1;
            continue;
        }
        let Some(a) = ARYL.iter().filter(|a| lo[q + 1..].starts_with(**a)).max_by_key(|a| a.len()) else {
            i += 1;
            continue;
        };
        let e = q + 1 + a.len();
        // 後ろに母体の語が続く (`...ylbenzamide`); `N-2-naphthyl-` や語末なら不要
        // `N-3-pyridinylmethylamine` は (ピリジルメチル)アミンとも読めるので触らない
        if !b.get(e).is_some_and(|c| c.is_ascii_lowercase()) || ["methyl", "ethyl", "propyl", "butyl", "oxy", "thio", "amino", "carbonyl", "sulfonyl"].iter().any(|x| lo[e..].starts_with(x)) {
            i += 1;
            continue;
        }
        pieces.push(Piece::Src(last..i + 2));
        pieces.push(Piece::Lit("(", i + 2));
        pieces.push(Piece::Src(i + 2..e));
        pieces.push(Piece::Lit(")", e));
        last = e;
        i = e;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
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

/// CAS `[1,1'-Biphenyl]-4-ol, 4'-fluoro-, 4-acetate` (倒置を戻すと `...biphenyl-4-ol 4-acetate`): 同じ位置の
/// OH のエステル `...biphenyl-4-yl acetate`
/// `benzo[e]1,4-thiazin-4-yl`, `chromeno[6,7-e]1,3-oxazin-8-one`: 縮合記述子の直後の複素環のロカントを括弧に
/// (`benzo[e][1,4]thiazin`)
/// `N(6)-benzoyl` → `N6-benzoyl`; CAS の `N-(9Z)-9-octadecen-1-yl-` → `N-[(9Z)-9-octadecen-1-yl]-`
/// (置換基の立体記述子が括弧なしで並びの中にある)。
fn element_locant_parens(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len().saturating_sub(3) {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if lead && matches!(b[i], b'N' | b'O' | b'S') && b[i + 1] == b'(' {
            let d = b[i + 2..].iter().take_while(|c| c.is_ascii_digit()).count();
            if d > 0 && b.get(i + 2 + d) == Some(&b')') && b.get(i + 3 + d) == Some(&b'-') {
                let pieces = [Piece::Src(0..i + 1), Piece::Src(i + 2..i + 2 + d), Piece::Src(i + 3 + d..t.len())];
                return element_locant_parens(assemble(&n, &pieces));
            }
        }
        // `N-(9Z)-9-octadecen-1-yl`
        if b[i] == b'-' && b[i + 1] == b'(' && i >= 1 && b[i - 1].is_ascii_uppercase() {
            let Some(c) = t[i + 1..].find(')').map(|x| x + i + 1) else { continue };
            let inner = &t[i + 2..c];
            let ez = !inner.is_empty() && inner.split(',').all(|x| x.len() >= 2 && x.ends_with(['E', 'Z']) && x[..x.len() - 1].bytes().all(|c| c.is_ascii_digit()));
            if !ez || b.get(c + 1) != Some(&b'-') || !b.get(c + 2).is_some_and(|x| x.is_ascii_digit()) {
                continue;
            }
            // 基の終わり: 最初の `yl` の後に `-`・大文字・語の終わりが来るところ
            let lo = t.to_ascii_lowercase();
            let mut k = c + 2;
            let mut end = None;
            while let Some(off) = lo[k..].find("yl") {
                let e = k + off + 2;
                match b.get(e) {
                    None | Some(b'-' | b' ' | b',') => {
                        end = Some(e);
                        break;
                    }
                    Some(x) if x.is_ascii_uppercase() => {
                        end = Some(e);
                        break;
                    }
                    _ => k = e,
                }
            }
            let Some(e) = end else { continue };
            let pieces = [Piece::Src(0..i + 1), Piece::Lit("[", i + 1), Piece::Src(i + 1..e), Piece::Lit("]", e), Piece::Src(e..t.len())];
            return element_locant_parens(assemble(&n, &pieces));
        }
    }
    n
}

fn bare_fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    for i in 1..b.len() {
        if b[i - 1] != b']' || !b[i].is_ascii_digit() {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (文字で終わる: `[e]`, `[6,7-e]`, `[b]`) で、その前が `o`
        let Some(open) = t[..i - 1].rfind('[') else { continue };
        let desc = &t[open + 1..i - 1];
        if !desc.ends_with(|c: char| c.is_ascii_lowercase()) || desc.contains(['[', ']']) || !t[..open].ends_with('o') {
            continue;
        }
        let mut j = i;
        while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
            j += 1;
        }
        if j >= b.len() || b[j] != b'-' || !b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) || !t[i..j].contains(',') {
            continue;
        }
        hits.push((i, j + 1, format!("[{}]", &t[i..j])));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// `4-hydroxybenzyl alcohol 2-naphthoate`, `3-chloro-phenethyl alcohol acetate`: アルコールの後の有機酸の
/// 陰イオンの語はエステル (`4-hydroxybenzyl 2-naphthoate`)。塩基 (アミン) のある名前・無機酸は塩のまま
fn alcohol_ester_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = lo.rfind(" alcohol ") else { return n };
    let w = &lo[k + " alcohol ".len()..];
    // (`phthalate` などの二酸は半エステルのことがあるので対象外)
    if w.contains(' ') || !w.ends_with("ate") || w.starts_with("di") || w.starts_with("tri") || ["phthalate", "succinate", "maleate", "fumarate", "oxalate", "malonate", "tartrate", "citrate", "glutarate", "adipate"].iter().any(|x| w.ends_with(x)) {
        return n;
    }
    const INORGANIC: &[&str] = &["sulfate", "bisulfate", "nitrate", "phosphate", "perchlorate", "carbonate", "borate", "chlorate", "silicate"];
    if INORGANIC.iter().any(|x| w.ends_with(x)) {
        return n;
    }
    let head = &lo[..k];
    if ["amin", "amido", "pyrid", "piperid", "piperazin", "morpholin", "imidazol", "quinol", "pyrrolid", "azan", "guanid"].iter().any(|x| head.contains(x)) {
        return n;
    }
    replace_hits(n, &t, vec![(k, k + " alcohol".len(), String::new())])
}

/// `methylmagnesium bromide` → `bromo(methyl)magnesium` (Grignard 試薬: ハロゲンも Mg に)。
fn grignard(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (hal, pre) in [(" bromide", "bromo"), (" chloride", "chloro"), (" iodide", "iodo")] {
        let w = format!("magnesium{hal}");
        let Some(i) = lo.find(&w) else { continue };
        let j = i + w.len();
        if j != lo.len() || i == 0 || !lo.as_bytes()[i - 1].is_ascii_alphabetic() && lo.as_bytes()[i - 1] != b')' {
            continue;
        }
        let start = lo[..i].rfind(' ').map_or(0, |k| k + 1);
        if start == i {
            continue;
        }
        let rep = format!("{pre}({})magnesium", &t[start..i]);
        return replace_hits(n, &t, vec![(start, j, rep)]);
    }
    n
}

/// `(2S,4EZ)-`, `(E/Z)-`, `(4EZ)-`: E/Z を決めない記述子は落とす (残りが空なら括弧ごと)。
fn unspecified_ez(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = t[i..].find('(') {
        let open = i + off;
        i = open + 1;
        let Some(close_off) = t[open..].find(')') else { break };
        let close = open + close_off;
        let inner = &t[open + 1..close];
        if !(inner.contains("EZ") || inner.contains("E/Z") || inner.contains("ZE")) || inner.contains(['(', ' ']) {
            continue;
        }
        let items: Vec<&str> = inner.split(',').collect();
        let ez = |x: &str| {
            let body = x.trim_start_matches(|c: char| c.is_ascii_digit() || c == '\'');
            let body = body.strip_prefix(|c: char| c.is_ascii_lowercase()).filter(|r| r.starts_with(['E', 'Z'])).unwrap_or(body);
            matches!(body, "EZ" | "E/Z" | "ZE" | "Z/E")
        };
        if !items.iter().any(|x| ez(x)) {
            continue;
        }
        let keep: Vec<&str> = items.iter().copied().filter(|x| !ez(x)).collect();
        if keep.is_empty() {
            // `(4EZ)-...`: 後ろのハイフンも
            let end = if b.get(close + 1) == Some(&b'-') { close + 2 } else { close + 1 };
            hits.push((open, end, String::new()));
        } else {
            hits.push((open + 1, close, keep.join(",")));
        }
        i = close;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

fn ol_locant_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(sp) = lo.rfind(' ') else { return n };
    let (head, tail) = (&lo[..sp], &lo[sp + 1..]);
    let Some((loc, acid)) = tail.split_once('-') else { return n };
    if loc.is_empty() || !loc.bytes().all(|c| c.is_ascii_digit()) || !acid.ends_with("ate") || !acid.bytes().all(|c| c.is_ascii_lowercase()) {
        return n;
    }
    let want = format!("-{loc}-ol");
    if !head.ends_with(&want) {
        // CAS `Cyclohexanol, 3,3,5-trimethyl-, 1-acetate` → `...cyclohexan-1-yl acetate`
        if loc == "1" && head.ends_with("anol") {
            let cut = sp - "ol".len();
            return replace_hits(n, &t, vec![(cut, sp + 1 + loc.len() + 1, "-1-yl ".to_string())]);
        }
        return n;
    }
    let cut = sp - "ol".len();
    replace_hits(n, &t, vec![(cut, sp + 1 + loc.len() + 1, "yl ".to_string())])
}

/// `di-tert-butyl dicarbonate`, `dimethyl disulfate`: エステルの語の後では二炭酸・二硫酸 (金属塩では 2 つの陰イオン)。
fn dicarbonate_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some((head, last)) = lo.rsplit_once(' ') else { return n };
    let new = match last {
        "dicarbonate" => "pyrocarbonate",
        "disulfate" => "pyrosulfate",
        _ => return n,
    };
    if lo.contains(';') || !head.split(' ').all(|w| w.trim_end_matches(')').ends_with("yl")) {
        return n;
    }
    replace_hits(n, &t, vec![(head.len() + 1, t.len(), new.to_string())])
}

/// エステルの語の前の立体記述子 `(2S,4S)-1-benzyl 2-methyl 4-...pyrrolidine-1,2-dicarboxylate`: 記述子は母体の語のもの。
/// 一酸のエステルの語のロカント `4-ethyl 4'-hydroxy-[1,1'-biphenyl]-4-carboxylate` は落とす。
fn ester_word_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(last_sp) = lo.rfind(' ') else { return n };
    let last = &lo[last_sp + 1..];
    let ester_end = ["carboxylate", "oate", "sulfonate", "carbothioate"].iter().any(|e| last.ends_with(e));
    if !ester_end || lo.contains(';') {
        return n;
    }
    let multi = ["dicarboxylate", "tricarboxylate", "dioate", "trioate", "disulfonate", "dicarbothioate"].iter().any(|e| last.ends_with(e));
    let is_ester_word = |w: &str| {
        let d = w.bytes().take_while(|c| c.is_ascii_digit()).count();
        d > 0 && w.as_bytes().get(d) == Some(&b'-') && w[d + 1..].ends_with("yl") && w[d + 1..].bytes().all(|c| c.is_ascii_alphabetic() || c == b'-')
    };
    // 先頭の `(2S,4S)-`
    if lo.starts_with('(') {
        if let Some(c) = lo.find(")-") {
            let inner = &lo[1..c];
            let rest = &t[c + 2..];
            let w0 = rest.split(' ').next().unwrap_or("");
            if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "rsez,'*".contains(ch)) && is_ester_word(&w0.to_ascii_lowercase()) && multi {
                // 最後の語 (母体) の前に移す
                let pieces = [Piece::Src(c + 2..last_sp + 1), Piece::Src(0..c + 2), Piece::Src(last_sp + 1..t.len())];
                return ester_word_stereo(assemble(&n, &pieces));
            }
            // `(1R,2R)-ethyl 2-aminocyclopentanecarboxylate`: 一酸のエステルの、立体中心のない単純な基の語の前の記述子も母体のもの
            let achiral = ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "isopropyl", "propan-2-yl", "tert-butyl", "isobutyl", "2-methylpropyl", "benzyl", "phenyl", "allyl", "prop-2-enyl", "prop-2-en-1-yl", "cyclohexyl", "cyclopropyl"];
            if !multi && !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "rsez,'*".contains(ch)) && rest.split(' ').count() == 2 && achiral.contains(&w0.to_ascii_lowercase().as_str()) {
                let pieces = [Piece::Src(c + 2..last_sp + 1), Piece::Src(0..c + 2), Piece::Src(last_sp + 1..t.len())];
                return assemble(&n, &pieces);
            }
        }
    }
    if !multi {
        let w0 = lo.split(' ').next().unwrap_or("");
        // (ロカントが意味を持たない基で、酸の位置と同じときだけ: `2-methylpropyl` の 2 は基のもの)
        if is_ester_word(w0) && lo.split(' ').count() == 2 {
            let d = w0.find('-').unwrap();
            let simple = ["methyl", "ethyl", "tert-butyl", "benzyl", "phenyl"].contains(&&w0[d + 1..]);
            if simple && last.contains(&format!("-{}-carboxylate", &w0[..d])) {
                return assemble(&n, &[Piece::Src(d + 1..t.len())]);
            }
        }
    }
    n
}

/// 位置を付けたエステルの語 `1-ethyl 3-methyl piperidine-1,3-dicarboxylate`, `2-Tert-butyl 1-methyl ...`:
/// PubChem の `1-O-ethyl 3-O-methyl` にする (ロカントは酸の位置)。
fn ester_word_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // 混合物 (`…butanedioate; ethane`) は成分ごとに
    let mut hits: Vec<usize> = vec![];
    let mut base = 0;
    for part in lo.split(';') {
        let lead = part.len() - part.trim_start().len();
        hits.extend(ester_word_hits(part.trim()).into_iter().map(|h| base + lead + h));
        base += part.len() + 1;
    }
    if hits.is_empty() {
        return n;
    }
    let mut pieces: Vec<Piece> = vec![];
    let mut last_i = 0;
    for h in hits {
        pieces.push(Piece::Src(last_i..h + 1));
        pieces.push(Piece::Lit("O-", h + 1));
        last_i = h + 1;
    }
    pieces.push(Piece::Src(last_i..t.len()));
    assemble(&n, &pieces)
}

/// `O-` を入れるハイフンの位置。
fn ester_word_hits(lo: &str) -> Vec<usize> {
    let last = lo.rsplit(' ').next().unwrap_or("");
    if !["dicarboxylate", "tricarboxylate", "dioate", "trioate", "disulfonate", "dicarbothioate"].iter().any(|e| last.ends_with(e)) {
        return vec![];
    }
    // 先頭から続く `<数字>-<アルキル>` の語
    let mut words: Vec<usize> = vec![];
    let mut p = 0;
    let mut nested = false;
    while let Some(sp) = lo[p..].find(' ').map(|k| p + k) {
        let w = &lo[p..sp];
        let mut d = w.bytes().take_while(|c| c.is_ascii_digit()).count();
        // `4a-ethyl` (縮合原子のロカント), `1'-tert-butyl` (スピロの後ろの成分)
        if d > 0 && w.as_bytes().get(d).is_some_and(|c| c.is_ascii_lowercase()) && w.as_bytes().get(d + 1) == Some(&b'-') {
            d += 1;
        }
        while d > 0 && w.as_bytes().get(d) == Some(&b'\'') {
            d += 1;
        }
        let body = &w[(d + 1).min(w.len())..];
        let yl = body.trim_start_matches('(').trim_end_matches(')');
        if d == 0 || w.as_bytes().get(d) != Some(&b'-') || !yl.ends_with("yl") || yl.starts_with("o-") {
            break;
        }
        // `10-(2-methylbicyclo[3.2.0]heptan-3-yl)`: 語全体が括弧の中
        if body.contains('[') || yl.contains('(') {
            let mut depth = 0i32;
            let whole = body.starts_with(['(', '[', '{']) && body.char_indices().all(|(k, c)| {
                depth += matches!(c, '(' | '[' | '{') as i32 - matches!(c, ')' | ']' | '}') as i32;
                depth > 0 || k + 1 == body.len()
            });
            if !whole {
                break;
            }
            nested = true;
        }
        words.push(p + d);
        p = sp + 1;
    }
    // 括弧の語を含むときは、残りが酸の語だけの形に限る
    if words.len() < 2 || p >= lo.len() || nested && lo[p..].contains(' ') {
        return vec![];
    }
    words
}

/// プライムの後に語がそのまま続く `5'Bromo-2,2'-bifuran`, `2'fluoro-5-...`: ハイフンを入れる。
fn primed_locant_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut pieces: Vec<Piece> = vec![];
    let mut last = 0;
    for k in 1..b.len().saturating_sub(2) {
        if b[k] != b'\'' || !b[k - 1].is_ascii_digit() || !b[k + 1].is_ascii_alphabetic() || !b[k + 2].is_ascii_lowercase() {
            continue;
        }
        // ロカントの始まり: 語頭か区切りの後 (`1,2'...` の続きも)
        let mut st = k - 1;
        while st > 0 && (b[st - 1].is_ascii_digit() || matches!(b[st - 1], b',' | b'\'')) {
            st -= 1;
        }
        if st > 0 && !matches!(b[st - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            continue;
        }
        // 語は 3 文字以上の英字 (`1'lambda6` の λ 標記は除く)
        let run = b[k + 1..].iter().take_while(|c| c.is_ascii_alphabetic()).count();
        if run < 3 || t[k + 1..].to_ascii_lowercase().starts_with("lambda") {
            continue;
        }
        pieces.push(Piece::Src(last..k + 1));
        pieces.push(Piece::Lit("-", k + 1));
        last = k + 1;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// `Lanthanum chloride, monohydrate`: CAS の倒置のない名前の水和物の前のコンマを外す。
fn comma_hydrate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(c) = lo.rfind(", ") else { return n };
    let last = &lo[c + 2..];
    if !last.ends_with("hydrate") || last.contains(' ') || lo[..c].contains(", ") {
        return n;
    }
    let pieces = [Piece::Src(0..c), Piece::Src(c + 1..t.len())];
    assemble(&n, &pieces)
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
        let ring = stem.ends_with(']') || ["ene", "ine", "ole", "ane", "azine", "azole"].iter().any(|x| stem.ends_with(x)) && !["ethene", "propene", "ethane", "propane", "butane", "pentane", "hexane", "methane"].iter().any(|x| stem.ends_with(x));
        if ring {
            hits.push((p + 1, p + 6, "carboxamido".to_string()));
        }
    }
    replace_hits(n, &t, hits)
}

/// `4(aminomethyl)phenyl` (PubChem): ロカントと括弧の間のハイフンの抜け
fn locant_paren_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for i in 1..b.len().saturating_sub(2) {
        if b[i] != b'(' || !b[i - 1].is_ascii_digit() || !b[i + 1].is_ascii_lowercase() {
            continue;
        }
        let ds = t[..i].rfind(|c: char| !c.is_ascii_digit()).map_or(0, |k| k + 1);
        if ds > 0 && !matches!(b[ds - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            continue;
        }
        // 閉じ括弧の後は語が続く (接頭語)
        let mut depth = 0;
        let mut close = None;
        for (k, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(k);
                        break;
                    }
                }
                _ => {}
            }
        }
        if close.is_some_and(|c| b.get(c + 1).is_some_and(|x| x.is_ascii_lowercase())) {
            hits.push((i, i, "-".to_string()));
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

/// `[(2-diethylamino)ethyl]`, `(3-trifluoromethyl)phenyl`: ロカント 1 つ + 倍数の基の括弧。
/// ロカントは外の鎖・環のもの (`2-(diethylamino)ethyl`)。
fn misplaced_locant_bracket(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 3 < b.len() {
        // `bis(2-diphenylphosphino)ethyl` の括弧は倍数のもの
        if b[i] != b'(' || i > 0 && b[i - 1].is_ascii_alphabetic() {
            i += 1;
            continue;
        }
        let d = lo[i + 1..].bytes().take_while(|c| c.is_ascii_digit()).count();
        let q = i + 1 + d;
        if d == 0 || !lo[q..].starts_with('-') || lo[q + 1..].starts_with(|c: char| c.is_ascii_digit()) {
            i += 1;
            continue;
        }
        let w = &lo[q + 1..];
        let Some(m) = ["di", "tri", "tetra", "bis", "tris"].iter().find(|m| w.starts_with(*m)) else {
            i += 1;
            continue;
        };
        let wl = w.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let close = q + 1 + wl;
        // 倍数の後は語 (`diethylamino`)。閉じ括弧の後は鎖・環の語 (`ethyl`, `phenyl`)
        if wl <= m.len() + 3 || !lo[close..].starts_with(')') || !lo[close + 1..].starts_with(|c: char| c.is_ascii_lowercase()) {
            i += 1;
            continue;
        }
        // 中は決まった形だけ: `diethylamino`, `trifluoromethyl`, `diphenylphosphino`
        let inner = &w[m.len()..wl];
        let alk = ["methyl", "ethyl", "propyl", "isopropyl", "butyl", "benzyl", "phenyl"];
        let inner_ok = alk.iter().any(|a| inner == format!("{a}amino") || inner == format!("{a}phosphino") || inner == format!("{a}phosphanyl"))
            || ["fluoromethyl", "chloromethyl", "bromomethyl"].contains(&inner);
        if !inner_ok {
            i += 1;
            continue;
        }
        let tail = &lo[close + 1..];
        let tw = tail.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let word = &tail[..tw];
        if !["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "pentyl", "hexyl"].iter().any(|x| word.starts_with(x)) {
            i += 1;
            continue;
        }
        hits.push((i, close + 1, format!("{}-({})", &t[i + 1..q], &t[q + 1..close])));
        i = close + 1;
    }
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

/// 慣用名に含まれる二重結合の配置 (OPSIN・PubChem と同じ): `geranyl` = (E), `neryl` = (Z)。
/// 名前に E/Z の記述子がもうあれば付けない (`chalcone` は PubChem では立体なしが多いので付けない)。
fn trivial_double_bond_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let has_ez = ["(e)", "(z)", "e)-", "z)-", "e,", "z,", "trans", "cis"].iter().any(|x| lo.contains(x));
    if has_ez {
        return n;
    }
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    for (name, d) in [("geranyl", "E"), ("neryl", "Z")] {
        for (k, _) in lo.match_indices(name) {
            let before = &lo[..k];
            let after = &lo[k + name.len()..];
            // `geranylgeranyl` は別 (立体の付け方が違う)
            if before.ends_with("geranyl") || after.starts_with("geranyl") || before.ends_with(|c: char| c.is_ascii_lowercase() && name == "neryl") {
                continue;
            }
            hits.push((k, k + name.len(), format!("[({d})-{}]", &t[k..k + name.len()])));
        }
    }
    hits.sort_by_key(|h| h.0);
    replace_hits(n, &t, hits)
}

/// `[N,3-dimethyl-2-(...)butanamido]`: N を含む接頭語を母体のすぐ前に移す (`2-(...)-N,3-dimethylbutanamido`)。
fn n_block_last(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut from = 0;
    while let Some(e) = t[from..].find("amido").map(|x| x + from) {
        from = e + 5;
        if !matches!(b.get(from), Some(b')' | b']' | b'}')) || ["sulfon", "sulphon"].iter().any(|w| t[..e].ends_with(w)) {
            continue;
        }
        // 括弧の始めと、その深さの文字の位置
        let mut depth = 0i32;
        let mut top = Vec::new();
        let mut s = e;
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
        top.reverse();
        let at = |i: usize| top.binary_search(&i).is_ok();
        let Some(&p) = top.iter().find(|&&i| b[i] == b'N' && matches!(b.get(i + 1), Some(b',' | b'-')) && (i == s || b[i - 1] == b'-')) else { continue };
        // ロカントの終わりのハイフン → 接頭語 → 次のロカントの前のハイフン
        let Some(h) = (p..e).find(|&i| b[i] == b'-') else { continue };
        if !t[p + 1..h].bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')) {
            continue;
        }
        // `1-methyl-N-phenyl-1H-indole-5-carboxamido` → `N-phenyl-N-(1-methyl-1H-indole-5-carbonyl)amino`
        let pyridine = ["isonicotin", "nicotin", "picolin"].iter().any(|w| t[..e].ends_with(w));
        if let Some(c) = t[..e].strip_suffix("-carbox").map(str::len).or(pyridine.then_some(e)) {
            // 接頭語の終わりと、残りの始め。`N-(...)thiophene-2-carboxamido` はハイフンなしで母体が続く
            let Some(q) = (h + 1..c).find(|&i| at(i) && b[i] == b'-') else { continue };
            let word = &t[h + 1..q];
            let (q, rest) = if word.ends_with("yl") || word.ends_with([')', ']', '}']) {
                (q, q + 1)
            } else if let Some(w) = (h + 2..q).find(|&i| at(i + 1) && matches!(b[i], b')' | b']' | b'}')).filter(|_| word.starts_with(['(', '[', '{'])) {
                (w + 1, w + 1)
            } else {
                continue;
            };
            // ほかの接頭語のない `N-methyl-1H-indole-5-carboxamido` は `n_alkyl_acylamino` で読む
            let single = h == p + 1;
            let bare = p == s && !t[rest..c].contains(['(', '[', '{']) && !["methyl", "ethyl", "oxy", "oxo", "fluoro", "chloro", "bromo", "iodo", "amino", "nitro", "yl"].iter().any(|w| t[rest..c].contains(w));
            if single && bare {
                continue;
            }
            let k = t[p + 1..h].matches(',').count();
            let less = [("tetrakis", "tris"), ("tetra", "tri"), ("tris", "bis"), ("tri", "di"), ("bis", ""), ("di", "")];
            let mult = less.iter().find(|x| k > 0 && t[h + 1..q].starts_with(x.0));
            if k > 0 && mult.is_none() {
                continue;
            }
            let x = h + 1 + mult.map_or(0, |m| m.0.len());
            let mut v = vec![Piece::Src(0..s), Piece::Lit("N-", p), Piece::Src(x..q), Piece::Lit("-N-(", q), Piece::Src(s..p)];
            if let Some(m) = mult {
                v.extend([Piece::Src(p + 2..h + 1), Piece::Lit(m.1, h), Piece::Src(x..q), Piece::Lit("-", q)]);
            }
            v.extend([Piece::Src(rest..c), Piece::Lit(if pyridine { "oyl)amino" } else { "-carbonyl)amino" }, c), Piece::Src(e + 5..b.len())]);
            return n_block_last(assemble(&n, &v));
        }
        let Some(q) = (h + 1..e).find(|&i| at(i) && b[i] == b'-' && b[i + 1].is_ascii_digit()) else { continue };
        // 残りの接頭語の終わり: 最後の置換基の後ろ (`)butanamido`)
        let Some(z) = (q + 1..e).rev().find(|&i| matches!(b[i], b')' | b']' | b'}')) else { continue };
        if !t[z + 1..e].bytes().all(|c| c.is_ascii_lowercase()) || z + 1 == e {
            continue;
        }
        let pieces = [Piece::Src(0..p), Piece::Src(q + 1..z + 1), Piece::Lit("-", z), Piece::Src(p..q), Piece::Src(z + 1..b.len())];
        return n_block_last(assemble(&n, &pieces));
    }
    n
}

/// `N-methylacetylamino`, `N-phenylbenzenesulfonylamino` (`...sulfonamido` から) (OPSIN・PubChem):
/// N-methyl と acetyl の 2 つの接頭語。`N-(methylacetyl)amino` と読まないように括弧を補う。
fn n_alkyl_acylamino(n: Normalized) -> Normalized {
    const ALK: &[&str] = &["methyl", "ethyl", "propyl", "isopropyl", "butyl", "isobutyl", "tert-butyl", "cyclopropyl", "cyclohexyl", "phenyl", "benzyl", "allyl", "hexyl", "octyl"];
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
        let bracket_end = (b[q] == b'(').then(|| {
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
        }).flatten();
        let alk = ALK.iter().filter(|a| lo[q..].starts_with(*a)).max_by_key(|a| a.len()).copied();
        let (a, r) = match (bracket_end, alk) {
            (Some(e), _) if lo[e..].starts_with('-') => ("()", e),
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
        let kc = lo[r..].find("-carboxamido").filter(|&x| ka.is_none_or(|y| x < y) && ks.is_none_or(|y| x < y));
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

/// `N'(2-chloro-4-methylphenyl)-N,N-dimethyl...`: 元素のロカントの後のハイフンの抜け。
fn elem_locant_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b' ' | b'-' | b',');
        if !(lead && b[i] == b'N') {
            i += 1;
            continue;
        }
        let p = t[i + 1..].bytes().take_while(|&c| c == b'\'').count();
        let q = i + 1 + p;
        if p == 0 || q + 1 >= b.len() || b[q] != b'(' || !(b[q + 1].is_ascii_digit() || b[q + 1].is_ascii_lowercase()) {
            i += 1;
            continue;
        }
        hits.push((q, q, "-".to_string()));
        i = q + 1;
    }
    replace_hits(n, &t, hits)
}

fn replace_hits(n: Normalized, t: &str, hits: Vec<(usize, usize, String)>) -> Normalized {
    if hits.is_empty() {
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
        let st = lo[..i].rfind(|c: char| !c.is_ascii_digit()).map_or(0, |k| k + 1);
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

/// `X compound with Y`, CAS `X, compd. with Y (1:1)`: 成分の並び (`X;Y`)。
fn compound_with(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for pat in [", compd. with ", " compd. with ", ", compound with ", " compound with "] {
        if let Some(k) = lo.find(pat) {
            if lo[k + pat.len()..].contains(" with ") {
                return n;
            }
            return assemble(&n, &[Piece::Src(0..k), Piece::Lit(";", k), Piece::Src(k + pat.len()..t.len())]);
        }
    }
    n
}

/// `X methanol solvate`, `X dimethyl sulfoxide monosolvate`: 溶媒 1 分子との混合物 (`X methanol`) として読む。
fn strip_solvate(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for suf in [" monosolvate", " solvate"] {
        if lo.ends_with(suf) && lo.len() > suf.len() {
            return assemble(&n, &[Piece::Src(0..t.len() - suf.len())]);
        }
    }
    n
}

/// `N,1-dimethylcyclohexylamine` (置換基 + amine の名前): N と環の位置を混ぜた倍数の接頭語は
/// `N-methyl-1-methylcyclohexylamine` に分ける (amine の N と置換基の環の位置は別の母体)。
fn mixed_n_locant_ylamine(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let body = lo.split(' ').next().unwrap_or("");
    if !body.ends_with("ylamine") {
        return n;
    }
    let b = lo.as_bytes();
    // 先頭か区切りの後の `N,1-di` / `1,N-di`
    for i in 0..b.len() {
        if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[') {
            continue;
        }
        let Some(dash) = lo[i..].find('-').map(|k| i + k) else { break };
        let locs: Vec<&str> = lo[i..dash].split(',').collect();
        if locs.len() != 2 || !locs.contains(&"n") || !locs.iter().any(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit())) {
            continue;
        }
        let rest = &lo[dash + 1..];
        let Some(x) = rest.strip_prefix("di") else { continue };
        // 単純な置換基 (methyl, ethyl, ...) だけ
        let Some(name) = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl", "allyl"].into_iter().find(|w| x.starts_with(w)) else { continue };
        let tail = dash + 3 + name.len();
        let l0 = &t[i..i + locs[0].len()];
        let l1 = &t[i + locs[0].len() + 1..dash];
        let x0 = &t[dash + 3..tail];
        let s = format!("{l0}-{x0}-{l1}-{x0}");
        return assemble(&n, &[Piece::Src(0..i), Piece::Lit(&s, i), Piece::Src(tail..t.len())]);
    }
    n
}

/// `oxetan-2-yl dihydrogen phosphite` = P(OR)(OH)2: `dihydroxy(oxetan-2-yloxy)phosphane` にする。
fn dihydrogen_phosphite(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(w) = lo.strip_suffix(" dihydrogen phosphite") else { return n };
    // `(2,2-dimethyl-3-phenoxypropyl) dihydrogen phosphite`: 語全体の括弧
    let (a, z) = if w.starts_with('(') && w.ends_with(')') && match_close(w, 0) == Some(w.len() - 1) { (1, w.len() - 1) } else { (0, w.len()) };
    let w = &w[a..z];
    if w.contains(' ') || !w.ends_with("yl") || w.ends_with("diyl") {
        return n;
    }
    let pieces = [Piece::Lit("dihydroxy(", 0), Piece::Src(a..z), Piece::Lit("oxy)phosphane", z)];
    assemble(&n, &pieces)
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

/// 縮合名の `benzo[c]-2,6-naphthyridin`, `pyrido[2,3-d]-1,3-oxazine`: 縮合記述子の後のロカントを角括弧にする。
/// `3(2H) pyridazinone`: 付加水素の後の空白をハイフンに。
fn fusion_hetero_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len().saturating_sub(5) {
        if b[i] == b'-' && b[i - 1] == b']' && b[i + 1].is_ascii_digit() {
            // 前の [..] は縮合記述子 (英字を含む)
            let Some(o) = t[..i - 1].rfind('[') else { continue };
            // `[c]`, `[2,3-d]`: 数字・記号と 1 文字ずつの英字だけ
            let d = &b[o + 1..i - 1];
            let desc = d.iter().any(|c| c.is_ascii_lowercase())
                && d.iter().all(|&c| c.is_ascii_digit() || b",'-:".contains(&c) || c.is_ascii_lowercase())
                && d.windows(2).all(|w| !(w[0].is_ascii_lowercase() && w[1].is_ascii_lowercase()));
            if !desc {
                continue;
            }
            let mut q = i + 1;
            while q < b.len() && (b[q].is_ascii_digit() || b[q] == b',') {
                q += 1;
            }
            if q - (i + 1) < 3 || b.get(q) != Some(&b'-') || !b.get(q + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                continue;
            }
            let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..q), Piece::Lit("]", q), Piece::Src(q + 1..t.len())];
            return fusion_hetero_locants(assemble(&n, &pieces));
        }
        if b[i] == b')' && b[i - 1] == b'H' && b.get(i + 1) == Some(&b' ') && b.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()) {
            // `3(2H) pyridazinone` (直前が `数字(` で始まる付加水素)
            let Some(o) = t[..i].rfind('(') else { continue };
            if o == 0 || !b[o - 1].is_ascii_digit() || !t[o + 1..i - 1].bytes().all(|c| c.is_ascii_alphanumeric() || c == b',') {
                continue;
            }
            let lc = t[i + 2..].to_ascii_lowercase();
            if !(lc.contains("one") || lc.contains("ine") || lc.contains("ol")) || lc.starts_with("hydrochloride") || lc.starts_with("dihydro") {
                continue;
            }
            let pieces = [Piece::Src(0..i + 1), Piece::Lit("-", i + 1), Piece::Src(i + 2..t.len())];
            return fusion_hetero_locants(assemble(&n, &pieces));
        }
    }
    n
}

/// 置換基の途中の E/Z `[2-(4-chlorophenyl)-(E)-vinyl]`: 記述子を置換基の頭へ (`[(E)-2-(4-chlorophenyl)vinyl]`)。
fn inline_vinyl_stereo(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    for pat in ["-(e)-vinyl", "-(z)-vinyl", "-(e)-ethenyl", "-(z)-ethenyl"] {
        let Some(i) = lc.find(pat) else { continue };
        let b = t.as_bytes();
        let mut depth = 0i32;
        let mut ins = None;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' => {
                    if depth == 0 {
                        ins = Some(k + 1);
                        break;
                    }
                    depth -= 1;
                }
                b' ' if depth == 0 => {
                    ins = Some(k + 1);
                    break;
                }
                _ => {}
            }
        }
        let ins = ins.unwrap_or(0);
        let d = &t[i + 1..i + 5]; // `(E)-`
        let pieces = [Piece::Src(0..ins), Piece::Lit(d, ins), Piece::Src(ins..i), Piece::Lit("-", i), Piece::Src(i + 5..t.len())];
        return inline_vinyl_stereo(assemble(&n, &pieces));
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

/// 接頭語の付く glycerol の O ロカント `1-O-hexadecylglycerol` → `1-hexadecylglycerol`
/// (glycerol の 1, 2, 3 は O の位置)。
fn glycerol_o_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let mut pieces = vec![];
    let mut last = 0;
    let mut start = 0;
    for (w_end, _) in lc.match_indices("glycerol") {
        let end = w_end + "glycerol".len();
        if w_end == 0 || !lc.as_bytes()[w_end - 1].is_ascii_alphabetic() || lc[end..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
            continue;
        }
        let ws = lc[..w_end].rfind(' ').map_or(0, |i| i + 1).max(start);
        let b = t.as_bytes();
        for i in ws + 1..w_end.saturating_sub(2) {
            if b[i] == b'-' && b[i + 1] == b'O' && b[i + 2] == b'-' && b[i - 1].is_ascii_digit() {
                pieces.push(Piece::Src(last..i + 1));
                last = i + 3;
            }
        }
        start = end;
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 糖・ヌクレオシドの CAS のエステルの語 `X 3',5'-dibenzoate`, `X 5'-triphosphate`:
/// O-アシルの接頭語にする (`O3',O5'-dibenzoyl-X`)。
fn primed_ester_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let (base, word) = (&t[..sp], &t[sp + 1..]);
    if base.contains(' ') || base.is_empty() {
        return n;
    }
    let lc = base.to_ascii_lowercase();
    let nucleoside = ["uridine", "thymidine", "cytidine", "adenosine", "guanosine", "inosine", "xanthosine"].iter().any(|x| lc.ends_with(x));
    // ステロイド (系統名にした慣用名を含む): ' のないロカントも O の位置
    let steroid = ["estr", "gona", "androst", "pregn", "cholest", "cholan", "ergost", "stigmast"].iter().chain(TERPENE_STEMS).any(|x| lc.contains(x)) && (lc.ends_with("ol") || lc.ends_with("one"));
    // ロカント
    let b = word.as_bytes();
    let mut q = 0;
    let mut locs: Vec<&str> = vec![];
    while q < b.len() && b[q].is_ascii_digit() {
        let st = q;
        while q < b.len() && b[q].is_ascii_digit() {
            q += 1;
        }
        let d = q;
        while q < b.len() && b[q] == b'\'' {
            q += 1;
        }
        if q == d && !steroid {
            return n;
        }
        locs.push(&word[st..q]);
        if b.get(q) == Some(&b',') {
            q += 1;
        }
    }
    let body = if locs.is_empty() {
        if !nucleoside && !steroid {
            return n;
        }
        word
    } else {
        let Some(r) = word[q..].strip_prefix('-') else { return n };
        r
    };
    // 倍数
    let (mult, acyl) = [("tetra", 4), ("tri", 3), ("di", 2), ("mono", 1)]
        .iter()
        .find_map(|(m, k)| body.strip_prefix(m).map(|r| (*k, r)))
        .unwrap_or((1, body));
    let phos = |k: usize| -> Option<&'static str> {
        match k {
            1 => Some("phosphono"),
            2 => Some("[hydroxy(phosphonooxy)phosphoryl]"),
            3 => Some("[hydroxy-[hydroxy(phosphonooxy)phosphoryl]oxyphosphoryl]"),
            _ => None,
        }
    };
    let (yl, k_loc): (String, usize) = if acyl == "phosphate" {
        // `5'-triphosphate` は 1 つの位置の三リン酸。ロカントがなければ 5'
        let locs_n = if locs.is_empty() { 1 } else { locs.len() };
        if locs_n == 1 {
            (phos(mult).unwrap_or("").to_string(), 1)
        } else if mult == locs_n {
            ("phosphono".to_string(), locs_n)
        } else {
            return n;
        }
    } else {
        // `S-propyl 4'-pentyl[1,1'-biphenyl]-4-carbothioate`: 置換基 + 環の名前の陰イオンはエステルの語でない
        if acyl.contains('[') || acyl.contains(|c: char| c.is_ascii_digit()) {
            return n;
        }
        let yl = if let Some(x) = acyl.strip_suffix("oate") {
            format!("{x}oyl")
        } else if let Some(x) = acyl.strip_suffix("sulfonate") {
            format!("{x}sulfonyl")
        } else {
            match acyl {
                "acetate" => "acetyl".into(),
                "benzoate" => "benzoyl".into(),
                "formate" => "formyl".into(),
                "propionate" => "propionyl".into(),
                "butyrate" => "butyryl".into(),
                "isobutyrate" => "isobutyryl".into(),
                "pivalate" => "pivaloyl".into(),
                "carbamate" => "carbamoyl".into(),
                "valerate" => "pentanoyl".into(),
                "propanoate" => "propanoyl".into(),
                _ => return n,
            }
        };
        if locs.len() != mult {
            return n;
        }
        (yl, mult)
    };
    if yl.is_empty() || locs.is_empty() && !nucleoside && !steroid {
        return n;
    }
    let locs: Vec<String> = if locs.is_empty() { vec![if steroid { "3".into() } else { "5'".into() }] } else { locs.iter().map(|x| x.to_string()).collect() };
    let mult_s = match k_loc {
        1 => "",
        2 => "di",
        3 => "tri",
        _ => "tetra",
    };
    let pre = format!("{}-{mult_s}{yl}-", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
    // 全体の立体 `(3beta,17beta)-Androst-5-ene-3,17-diol` はその後ろに入れる
    let st = if base.starts_with('(') {
        base.find(")-").filter(|&c| base[1..c].chars().all(|ch| ch.is_ascii_alphanumeric() || ",'*".contains(ch))).map_or(0, |c| c + 2)
    } else {
        0
    };
    let pieces = [Piece::Src(0..st), Piece::Lit(&pre, st), Piece::Src(st..sp)];
    assemble(&n, &pieces)
}

/// CAS/PubChem の乗法名 `2,2'-azanediyldi(ethan-1-ol)`, `2,2'-oxydi(ethan-1-ol)`, `2,2',2''-nitrilotri(ethan-1-ol)`:
/// 連結基の後の `di(` / `tri(` / `tetra(` は `bis(` / `tris(` / `tetrakis(`
fn mult_di_paren(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    const LINK_ENDS: &[&str] = &["diyl", "triyl", "tetrayl", "ylene", "ylidene", "oxy", "imino", "thio", "nitrilo", "carbonyl", "sulfonyl", "azo", "sulfanyl", "peroxy"];
    let mut pieces = Vec::new();
    for (m, rep) in [("tetra(", "tetrakis("), ("tri(", "tris("), ("di(", "bis(")] {
        for (k, _) in lo.match_indices(m) {
            if LINK_ENDS.iter().any(|e| lo[..k].ends_with(e)) {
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

/// wwPDB の配位子名 `(2~{R},3~{S})-...`, `~{N}-(2-chloranyl-6-methylphenyl)`, `1~{H}-indol`: `~{...}` はイタリック。
/// 中身だけ残す (1 文字の記述子 r/s/n/e/z/h は大文字)
/// コリンの O-アシル (`acetylcholine`, `3,4-dimethoxycinnamoylcholine`, `phosphonocholine`):
/// 体系名 `2-[(X)oxy]-N,N,N-trimethylethan-1-aminium` に (コリンの骨格の既定の置換位置は C なので)
fn acyl_choline(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `succinyldicholine`: 二酸のビスエステル
    if let Some(i) = lo.find("yldicholine") {
        let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
        let acyl = &t[ws..i + 2];
        if acyl.ends_with("inyl") || acyl.ends_with("oyl") || acyl.ends_with("aryl") {
            let lit = format!("N,N,N,N',N',N'-hexamethyl-2,2'-[{acyl}bis(oxy)]bis(ethan-1-aminium)");
            let e = i + "yldicholine".len();
            return assemble(&n, &[Piece::Src(0..ws), Piece::Lit(&lit, ws), Piece::Src(e..t.len())]);
        }
    }
    let Some(i) = lo.find("choline") else { return n };
    let e = i + "choline".len();
    if lo[e..].starts_with(|c: char| c.is_ascii_alphanumeric() || c == '-') {
        return n;
    }
    let ws = lo[..i].rfind([' ', '(', '[']).map_or(0, |k| k + 1);
    let mut acyl = &t[ws..i];
    if let Some(x) = acyl.strip_prefix("O-") {
        acyl = x;
    }
    let al = acyl.to_ascii_lowercase();
    const ACYL: &[&str] = &["oyl", "acetyl", "butyryl", "propionyl", "valeryl", "formyl", "carbamyl", "phosphono", "succinyl", "malonyl", "sulfo"];
    if acyl.is_empty() || al.contains("glycero") || !ACYL.iter().any(|a| al.ends_with(a)) {
        return n;
    }
    let lit = format!("2-[({acyl})oxy]-N,N,N-trimethylethan-1-aminium");
    assemble(&n, &[Piece::Src(0..ws), Piece::Lit(&lit, ws), Piece::Src(e..t.len())])
}

/// PubChem の `;` の成分全体の `(yttrium)` は括弧を外し、`bis(methyl prop-2-enoate)` (空白を含む成分の
/// 複合倍数) は `methyl prop-2-enoate;methyl prop-2-enoate` に並べる (parser の複合倍数は 1 語の中だけ)
fn kis_components(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.contains(';') {
        return n;
    }
    let b = t.as_bytes();
    // 深さ 0 の `;` で切る
    let mut comps = vec![];
    let mut d = 0i32;
    let mut st = 0;
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => d += 1,
            b')' | b']' | b'}' => d -= 1,
            b';' if d == 0 => {
                comps.push((st, i));
                st = i + 1;
            }
            _ => {}
        }
    }
    comps.push((st, b.len()));
    // 先頭の開き括弧に対応する閉じ括弧が成分の最後か
    let wraps = |a: usize, z: usize| -> bool {
        let mut d = 0i32;
        for (k, &c) in b[a..z].iter().enumerate() {
            match c {
                b'(' | b'[' | b'{' => d += 1,
                b')' | b']' | b'}' => {
                    d -= 1;
                    if d == 0 {
                        return a + k == z - 1;
                    }
                }
                _ => {}
            }
        }
        false
    };
    for &(a, z) in &comps {
        let a = a + b[a..z].iter().take_while(|c| **c == b' ').count();
        if z <= a + 2 {
            continue;
        }
        if b[a] == b'(' && wraps(a, z) {
            let inner = &t[a + 1..z - 1];
            // `(yttrium)`, `(2S)-...` は除く (括弧の後に何もないものだけ)。中に空白・`;` のない 1 語
            if inner.bytes().all(|c| c.is_ascii_alphabetic()) {
                return kis_components(assemble(&n, &[Piece::Src(0..a), Piece::Src(a + 1..z - 1), Piece::Src(z..t.len())]));
            }
        }
        let lo = t[a..z].to_ascii_lowercase();
        if let Some(&(m, k)) = crate::lexicon::COMPLEX_MULT.iter().find(|(m, _)| lo.starts_with(&format!("{m}("))) {
            let ps = a + m.len();
            if !wraps(ps, z) {
                continue;
            }
            let inner = &t[ps + 1..z - 1];
            // 括弧の外の空白がある (複数語の) 成分だけ
            let mut dd = 0i32;
            let spaced = inner.bytes().any(|c| {
                match c {
                    b'(' | b'[' | b'{' => dd += 1,
                    b')' | b']' | b'}' => dd -= 1,
                    _ => {}
                }
                c == b' ' && dd == 0
            });
            if !spaced || k > 12 {
                continue;
            }
            let rep = vec![inner; k as usize].join(";");
            return kis_components(assemble(&n, &[Piece::Src(0..a), Piece::Lit(&rep, a), Piece::Src(z..t.len())]));
        }
    }
    n
}

/// PubChem `tris(platinum(2+))`, `bis(iron(3+))`: 電荷を書いた単原子イオンの複合倍数 → `triplatinum(2+)`
fn kis_charged_ion(n: Normalized) -> Normalized {
    const KIS: &[(&str, &str)] = &[
        ("bis(", "di"),
        ("tris(", "tri"),
        ("tetrakis(", "tetra"),
        ("pentakis(", "penta"),
        ("hexakis(", "hexa"),
        ("heptakis(", "hepta"),
        ("octakis(", "octa"),
        ("nonakis(", "nona"),
        ("decakis(", "deca"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    for &(k, m) in KIS {
        let mut from = 0;
        while let Some(i) = lo[from..].find(k).map(|x| x + from) {
            from = i + 1;
            if i > 0 && !matches!(b[i - 1], b';' | b' ' | b'.') {
                continue;
            }
            let ws = i + k.len();
            let mut q = ws;
            while q < b.len() && b[q].is_ascii_lowercase() {
                q += 1;
            }
            if q - ws < 3 || b.get(q) != Some(&b'(') {
                continue;
            }
            let cs = q + 1;
            let mut r = cs;
            while r < b.len() && b[r].is_ascii_digit() {
                r += 1;
            }
            if !(b.get(r).is_some_and(|c| matches!(c, b'+' | b'-')) && b.get(r + 1) == Some(&b')') && b.get(r + 2) == Some(&b')')) {
                continue;
            }
            // 中身は陽イオンの語 1 つ (`bis(ethylaluminum(2+))` は置換基の付いた金属なので対象外)。
            // `bis(oxygen(2-))` などは別の行で読む
            let word = &lo[ws..q];
            if !crate::lexicon::IONS.iter().any(|d| d.names.contains(&word)) {
                continue;
            }
            return kis_charged_ion(assemble(&n, &[Piece::Src(0..i), Piece::Lit(m, i), Piece::Src(ws..r + 2), Piece::Src(r + 3..t.len())]));
        }
    }
    n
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
    if !t.contains("~{") {
        return n;
    }
    let mut pieces = Vec::new();
    let mut pos = 0;
    let mut lits: Vec<(usize, String)> = Vec::new();
    while let Some(k) = t[pos..].find("~{").map(|k| k + pos) {
        let Some(e) = t[k..].find('}').map(|e| e + k) else { break };
        let inner = &t[k + 2..e];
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
