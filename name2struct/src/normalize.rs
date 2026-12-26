//! 入力名の正規化。
//!
//! 文字の揺れ (プライム、ダッシュ、ギリシャ文字、上付き数字、全角) を ASCII 寄りの
//! 一つの形にそろえる。元の文字位置へ戻せるように対応表を保持する。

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

/// CAS・PubChem の `2-benzofuranyl`, `3-benzothienyl` は benzofuran-2-yl (`2-benzofuran` = isobenzofuran と読まない)
fn cas_benzofuranyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for stem in ["benzofuranyl", "benzothienyl", "benzothiophenyl"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let base = &stem[..stem.len() - 2];
            let base = if base == "benzothien" { "benzothiophen" } else { base };
            let lit = format!("1-{base}-{}-yl", b[i - 2] as char);
            let pieces = [Piece::Src(0..i - 2), Piece::Lit(&lit, i - 2), Piece::Src(i + stem.len()..t.len())];
            return cas_benzofuranyl(assemble(&n, &pieces));
        }
    }
    // `2-benzofuranol`, `3-benzothiophenecarboxylic acid` (CAS): 接尾語が続く。`2-benzofuran` (isobenzofuran) ではない
    for (stem, base) in [("benzofuran", "benzofuran"), ("benzothiophene", "benzothiophen"), ("benzothiophen", "benzothiophen")] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            let j = i + stem.len();
            if i < 2 || b[i - 1] != b'-' || !matches!(b[i - 2], b'2'..=b'7') || (i >= 3 && (b[i - 3].is_ascii_alphanumeric() || b[i - 3] == b',')) {
                continue;
            }
            let rest = &lo[j..];
            if !rest.starts_with(|c: char| c.is_ascii_lowercase()) || rest.starts_with("yl") || rest.starts_with('e') || rest.starts_with("one") {
                continue;
            }
            let lit = format!("1-{base}-{}-", b[i - 2] as char);
            let pieces = [Piece::Src(0..i - 2), Piece::Lit(&lit, i - 2), Piece::Src(j..t.len())];
            return cas_benzofuranyl(assemble(&n, &pieces));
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

/// ヘテロ原子のロカントの付いた `-oline` (ChemDiv 風の `2-aryl-1,3-oxazolin-5-one`, `1,3-thiazolin-2-ylidene`,
/// `N-(1,3-thiazolin-2-yl)`, `...-1,3-thiazoline`): 環の二重結合 1 つ。接尾語 (=O, =S, ylidene) の付く位置 p の
/// 隣の炭素 (なければ窒素) に付加水素を置く `p(qH)` の名前にする (`1,3-oxazol-5(4H)-one`, `1,3-thiazol-2(3H)-ylidene`)。
fn hetero_oline(n: Normalized) -> Normalized {
    // (語幹, ヘテロ原子のロカント, 母体, 環の原子 1..5 の元素)
    const RINGS: &[(&str, &str, &str, [u8; 5])] = &[
        ("oxazolin", "1,3-", "1,3-oxazol", *b"OCNCC"),
        ("thiazolin", "1,3-", "1,3-thiazol", *b"SCNCC"),
        ("oxadiazolin", "1,3,4-", "1,3,4-oxadiazol", *b"OCNNC"),
        ("thiadiazolin", "1,3,4-", "1,3,4-thiadiazol", *b"SCNNC"),
        ("oxadiazolin", "1,2,4-", "1,2,4-oxadiazol", *b"ONCNC"),
        ("thiadiazolin", "1,2,4-", "1,2,4-thiadiazol", *b"SNCNC"),
        ("triazolin", "1,2,4-", "1,2,4-triazol", *b"NNCNC"),
        ("selenazolin", "1,3-", "1,3-selenazol", *b"[CNCC"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for &(stem, locs, base, atoms) in RINGS {
        let pat = format!("{locs}{stem}");
        let Some(i) = lo.find(&pat) else { continue };
        // ロカントの前は語の区切り (`2,4-dimethyl-1,3-thiazoline` の `-`, 括弧, 先頭)
        if i > 0 && !matches!(lo.as_bytes()[i - 1], b'-' | b'(' | b'[' | b' ') {
            continue;
        }
        let e = i + pat.len();
        let rest = &lo[e..];
        // `-5-one`, `-2-thione`, `-2-ylidene`, `-2-imine`
        let pos = |r: &str| -> Option<(usize, usize)> {
            let r = r.strip_prefix('-')?;
            let d = r.as_bytes().first().filter(|c| (b'1'..=b'5').contains(c))?;
            r.as_bytes().get(1).filter(|c| **c == b'-')?;
            Some(((d - b'0') as usize, 3))
        };
        let lit;
        let end;
        if let Some((p, skip)) = pos(rest).filter(|(_, k)| ["one", "thione", "ylidene", "imine", "selone"].iter().any(|w| rest[*k..].starts_with(w))) {
            let el = |k: usize| atoms[(k + 4) % 5];
            if el(p) != b'C' {
                continue;
            }
            let (a, b) = (if p == 1 { 5 } else { p - 1 }, if p == 5 { 1 } else { p + 1 });
            let q = if el(b) == b'C' { b } else if el(a) == b'C' { a } else if el(b) == b'N' { b } else if el(a) == b'N' { a } else { continue };
            lit = format!("{base}-{p}({q}H)-");
            end = e + skip;
        } else if let Some((p, skip)) = pos(rest).filter(|(_, k)| rest[*k..].starts_with("yl") && !rest[*k..].starts_with("ylidene")) {
            // `N-(1,3-thiazolin-2-yl)` = 4,5-dihydro-1,3-thiazol-2-yl、`3-acetyl-2-(arylimino)-1,3-thiazolin-4-yl acetate` = 2,3-dihydro-...-4-yl
            if !matches!(stem, "oxazolin" | "thiazolin") {
                continue;
            }
            let pre = &lo[..i];
            let two_ene = p != 2 && (pre.contains("ylidene") || pre.contains("imino") || pre.contains("azamethylene") || pre.contains("2-oxo") || pre.contains("2-thioxo"));
            lit = format!("{}{base}-{p}-", if two_ene { "2,3-dihydro-" } else { "4,5-dihydro-" });
            end = e + skip;
        } else if rest.starts_with('e') && !rest.starts_with("es") {
            // 語末の `...-1,3-thiazoline`: 2 位に ylidene / 2-oxo などがあれば 2,3-ジヒドロ (Δ4)、なければ 4,5-ジヒドロ (Δ2)
            if !matches!(stem, "oxazolin" | "thiazolin") {
                continue;
            }
            let pre = &lo[..i];
            let two_ene = pre.contains("ylidene") || pre.contains("imino") || pre.contains("azamethylene") || pre.contains("2-oxo") || pre.contains("2-thioxo") || pre.contains("2-sulfanylidene");
            lit = format!("{}{base}e", if two_ene { "2,3-dihydro-" } else { "4,5-dihydro-" });
            end = e + 1;
        } else {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())];
        return hetero_oline(assemble(&n, &pieces));
    }
    n
}

/// 環のロカントの付いた -oline (二重結合 1 つの 5 員環) の位置の組み立て。ring は 1..5 の元素、exo は環外の二重結合の位置、
/// subst は置換された位置、attach は付く位置。戻り値は `4,5-dihydro-1H-` (指示水素が要るときだけ H)。
fn oline_hydro(ring: &[u8; 5], exo: &[usize], subst: &[usize], attach: Option<usize>, ind_pref: Option<usize>) -> Option<String> {
    let ok = |p: usize| -> bool {
        let el = ring[p - 1];
        if exo.contains(&p) {
            return false;
        }
        let k = subst.iter().filter(|&&q| q == p).count() + usize::from(attach == Some(p));
        match el {
            b'N' => k == 0,
            b'C' => k <= 1,
            _ => false,
        }
    };
    // 二重結合の置き方のうち hydro (と指示水素) の位置がいちばん小さいもの (`2,3-dihydro-1,3,4-thiadiazole`)
    let sat: Vec<usize> = (1..=5)
        .map(|i| (i, i % 5 + 1))
        .filter(|&(a, b)| ok(a) && ok(b))
        // (N=N より C=N: `5-ethoxy-5-methyl-1,3,4-oxadiazolin-2-yl` = 4,5-dihydro)
        .min_by_key(|&(a, b)| (ring[a - 1] == b'N' && ring[b - 1] == b'N', (1..=5).filter(|&p| p != a && p != b && matches!(ring[p - 1], b'N' | b'C')).collect::<Vec<_>>()))
        .map(|(a, b)| (1..=5).filter(|&p| p != a && p != b).collect::<Vec<usize>>())?;
    // O, S を含む環は指示水素なし。窒素と炭素だけの環は 1 つが指示水素
    let chalc: Vec<usize> = sat.iter().copied().filter(|&p| !matches!(ring[p - 1], b'N' | b'C')).collect();
    let (ind, hyd): (Option<usize>, Vec<usize>) = if let [c] = chalc[..] {
        (None, sat.iter().copied().filter(|&p| p != c).collect())
    } else if chalc.is_empty() {
        let i = ind_pref.filter(|p| sat.contains(p)).or_else(|| attach.filter(|p| sat.contains(p))).unwrap_or(sat[0]);
        (Some(i), sat.iter().copied().filter(|&p| p != i).collect())
    } else {
        return None;
    };
    let mut out = format!("{},{}-dihydro-", hyd[0], hyd[1]);
    if let Some(i) = ind {
        out.push_str(&format!("{i}H-"));
    }
    Some(out)
}

/// 位置番号付きの接頭語の並び `3-phenyl-4-pyrrolyl-5-thioxo` (深さ 0) から (位置, 語) を取り出す
fn top_prefix_entries(x: &str) -> Vec<(Vec<usize>, String)> {
    let b = x.as_bytes();
    let mut marks: Vec<(usize, usize)> = Vec::new(); // (locs start, word start)
    let mut depth = 0i32;
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() && (i == 0 || b[i - 1] == b'-') => {
                let mut j = i;
                while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                    j += 1;
                }
                // (`prop-2-enyl`, `but-3-ynyl` の 2- は語の中の位置)
                let inner = ["en", "yn", "yl", "ol", "one"].iter().any(|w| x[j + 1.min(x.len() - j)..].starts_with(w));
                if j < b.len() && b[j] == b'-' && !inner {
                    marks.push((i, j + 1));
                    i = j;
                }
            }
            _ => {}
        }
        i += 1;
    }
    let mut out = Vec::new();
    for (k, &(ls, ws)) in marks.iter().enumerate() {
        let we = marks.get(k + 1).map_or(x.len(), |m| m.0);
        let locs = x[ls..ws - 1].split(',').filter_map(|l| l.parse().ok()).collect();
        out.push((locs, x[ws..we].trim_end_matches('-').to_ascii_lowercase()));
    }
    out
}

/// ChemDiv 風の `-oline`: `2-(3-phenyl-4-pyrrolyl-5-thioxo(1,2,4-triazolinyl))acetamide`
/// (= 5-thioxo-4,5-dihydro-1H-1,2,4-triazol-1-yl)、`5-acetyl-3-aryl-2-imino-1,3,4-thiadiazoline`、
/// `3-...-5-(2-furyl)-1,3,4-oxadiazoline-2-thione`: 置換基の位置から二重結合 1 つの位置を決めて hydro の名前にする。
fn hw_oline_ring(n: Normalized) -> Normalized {
    const RINGS: &[(&str, &str, [u8; 5])] = &[
        ("1,2,4-triazolin", "1,2,4-triazol", *b"NNCNC"),
        ("1,2,3-triazolin", "1,2,3-triazol", *b"NNNCC"),
        ("1,3,4-thiadiazolin", "1,3,4-thiadiazol", *b"SCNNC"),
        ("1,3,4-oxadiazolin", "1,3,4-oxadiazol", *b"OCNNC"),
        ("1,2,4-oxadiazolin", "1,2,4-oxadiazol", *b"ONCNC"),
        ("1,2,4-thiadiazolin", "1,2,4-thiadiazol", *b"SNCNC"),
        ("1,2,3-thiadiazolin", "1,2,3-thiadiazol", *b"SNNCC"),
    ];
    const EXO: &[&str] = &["oxo", "thioxo", "imino", "ylidene", "sulfanylidene", "selenoxo", "azamethylene", "methylene"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    // 縮合の前の成分 `1,2,4-triazolino[4,3-b]...`, `1,3,4-thiadiazolino[3,2-a]...` = triazolo, thiadiazolo
    for stem in ["triazolino[", "thiadiazolino[", "oxadiazolino["] {
        if let Some(i) = lo.find(stem) {
            let k = i + stem.len() - "ino[".len();
            let pieces = [Piece::Src(0..k), Piece::Lit("o[", k), Piece::Src(i + stem.len()..t.len())];
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    // 縮合名の後ろの成分 `triazolo[3,4-b]1,3,4-thiadiazoline`, `imidazo[2,1-b]1,3,4-thiadiazolin-2-yl` = [1,3,4]thiadiazole
    for &(stem, base, _) in RINGS {
        for (i, _) in lo.match_indices(stem) {
            if i == 0 || b[i - 1] != b']' {
                continue;
            }
            let e = i + stem.len();
            let (locs, name) = base.split_at(base.find(|c: char| c.is_ascii_alphabetic()).unwrap_or(0));
            let lit = format!("[{}]{name}", locs.trim_end_matches('-'));
            let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(e..t.len())];
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    for &(stem, base, ring) in RINGS {
        for (i, _) in lo.match_indices(stem) {
            if i > 0 && !matches!(b[i - 1], b'-' | b'(' | b' ' | b'[') {
                continue;
            }
            let e = i + stem.len();
            let rest = &lo[e..];
            // 囲む括弧の始まり (なければ語の始まり) から接頭語の並び
            let mut depth = 0i32;
            let mut rs = 0;
            for k in (0..i).rev() {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => {
                        rs = k + 1;
                        break;
                    }
                    b'(' | b'[' | b'{' => depth -= 1,
                    b' ' if depth == 0 => {
                        rs = k + 1;
                        break;
                    }
                    _ => {}
                }
            }
            // 形: (A) `LEAD(stem-yl)` の yl (位置なし), (B) 語末の `stem-e` と `stem-e-2-thione`
            let paren = i > 0 && b[i - 1] == b'(';
            let dash = i > 0 && b[i - 1] == b'-';
            // `(5-phenyl(1,3,4-thiadiazolin-2-yl))`: 位置の付いた yl
            let loc_yl = rest.strip_prefix('-').and_then(|r| {
                let d = r.bytes().take_while(|c| c.is_ascii_digit()).count();
                let w = r[d..].strip_prefix('-')?;
                (d == 1 && w.starts_with("yl") && !w.starts_with("ylidene") && (paren && w.starts_with("yl)") || dash)).then(|| r[..1].parse::<usize>().ok()).flatten()
            });
            let (lead_end, is_yl, sfx): (usize, bool, Option<(usize, usize, String)>) = if (rest.starts_with("yl)") && paren || rest.starts_with("yl") && dash) && !rest.starts_with("ylidene") || loc_yl.is_some() {
                (i - 1, true, None)
            } else if let Some(r) = rest.strip_prefix('e') {
                if r.is_empty() || r.starts_with([' ', ')', ']', ',', ';']) {
                    (i, false, None)
                } else if let Some(r2) = r.strip_prefix('-') {
                    let d = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
                    // `-3,5-dione`, `-3,5-dithione`: 2 つ目の位置も環外の二重結合
                    if r2.as_bytes().get(d) == Some(&b',') && r2.as_bytes().get(d + 1).is_some_and(|c| c.is_ascii_digit()) {
                        let w = &r2[d + 2..];
                        let Some(w) = w.strip_prefix('-') else { continue };
                        let Some(sw) = ["dithione", "dione"].iter().find(|x| w.starts_with(*x)) else { continue };
                        let (Ok(p), Ok(q)) = (r2[..d].parse::<usize>(), r2[d + 1..d + 2].parse::<usize>()) else { continue };
                        if d != 1 {
                            continue;
                        }
                        let lead = if rs < i { &t[rs..i] } else { "" };
                        let mut exo = vec![p, q];
                        let mut subst = Vec::new();
                        for (locs, w2) in top_prefix_entries(lead) {
                            if EXO.iter().any(|x| w2.ends_with(x)) {
                                exo.extend(locs);
                            } else {
                                subst.extend(locs);
                            }
                        }
                        let Some(h) = oline_hydro(&ring, &exo, &subst, None, Some(p)) else { continue };
                        let lit = format!("{h}{base}-{p},{q}-{sw}");
                        let end = e + 1 + 1 + 3 + 1 + sw.len();
                        let pieces = [Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())];
                        return hw_oline_ring(assemble(&n, &pieces));
                    }
                    let w = &r2[d..];
                    let Some(w) = w.strip_prefix('-') else { continue };
                    let sw = ["thione", "one", "imine", "ylidene", "selone", "ylamine", "amine", "yl"].iter().find(|x| w.starts_with(*x));
                    let (Some(sw), Ok(p)) = (sw, r2[..d].parse::<usize>()) else { continue };
                    // (`-3-ylamine` = 3-yl + amine は扱わない)
                    if *sw == "ylamine" || *sw == "amine" || *sw == "yl" {
                        continue;
                    }
                    (i, false, Some((p, e + 1 + 1 + d + 1, sw.to_string())))
                } else {
                    continue;
                }
            } else {
                continue;
            };
            let lead = if rs < lead_end { &t[rs..lead_end] } else { "" };
            let ents = top_prefix_entries(lead);
            let mut exo = Vec::new();
            let mut subst = Vec::new();
            for (locs, w) in &ents {
                if EXO.iter().any(|x| w.ends_with(x)) && !w.ends_with("methylidene") || w.ends_with("methylidene") {
                    exo.extend(locs.iter().copied());
                } else {
                    subst.extend(locs.iter().copied());
                }
            }
            if exo.iter().chain(&subst).any(|&p| p == 0 || p > 5) {
                continue;
            }
            let mut ind_pref = None;
            let tail_lit: String;
            let end: usize;
            let attach = if is_yl {
                let a = loc_yl.or_else(|| (1..=5).find(|p| !exo.contains(p) && !subst.contains(p) && ring[p - 1] != b'S' && ring[p - 1] != b'O'));
                let Some(a) = a.filter(|a| (1..=5).contains(a)) else { continue };
                tail_lit = format!("-{a}-yl");
                end = if loc_yl.is_some() { e + 5 } else { e + 2 };
                Some(a)
            } else if let Some((p, se, sw)) = &sfx {
                if !(1..=5).contains(p) {
                    continue;
                }
                if *sw != "yl" {
                    exo.push(*p);
                    ind_pref = Some(*p);
                }
                tail_lit = format!("-{p}-{sw}");
                end = se + sw.len();
                None
            } else {
                tail_lit = "e".to_string();
                end = e + 1;
                None
            };
            let Some(h) = oline_hydro(&ring, &exo, &subst, attach, ind_pref) else { continue };
            let lit = format!("{}{h}{base}{tail_lit}", if is_yl && !lead.is_empty() { "-" } else { "" });
            let pieces: Vec<Piece> = if is_yl && lead.is_empty() {
                // `2-(1,2,4-triazolinyl)acetamide`: 括弧はそのまま
                vec![Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())]
            } else if is_yl && dash {
                vec![Piece::Src(0..i - 1), Piece::Lit(&lit, i - 1), Piece::Src(end..t.len())]
            } else if is_yl {
                // `5-thioxo(1,2,4-triazolinyl))` → `5-thioxo-4,5-dihydro-1H-1,2,4-triazol-1-yl)`
                vec![Piece::Src(0..i - 1), Piece::Lit(&lit, i - 1), Piece::Src(end + 1..t.len())]
            } else {
                vec![Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(end..t.len())]
            };
            return hw_oline_ring(assemble(&n, &pieces));
        }
    }
    n
}

fn oline_rings(n: Normalized) -> Normalized {
    let n = hw_oline_ring(n);
    let n = hetero_oline(n);
    const TABLE: &[OlineRow] = &[
        ("pyrrolin", "pyrrol", &[(b'1', "4,5-dihydro-3H-"), (b'2', "2,3-dihydro-1H-"), (b'3', "2,5-dihydro-1H-")]),
        ("pyrazolin", "pyrazol", &[(b'1', "4,5-dihydro-3H-"), (b'2', "4,5-dihydro-1H-"), (b'3', "2,5-dihydro-1H-")]),
        ("imidazolin", "imidazol", &[(b'2', "4,5-dihydro-1H-"), (b'3', "2,5-dihydro-1H-"), (b'4', "2,3-dihydro-1H-")]),
        ("isoxazolin", "1,2-oxazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("isothiazolin", "1,2-thiazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("oxazolin", "1,3-oxazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
        ("thiazolin", "1,3-thiazol", &[(b'2', "4,5-dihydro-"), (b'3', "2,5-dihydro-"), (b'4', "2,3-dihydro-")]),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    for &(stem, base, forms) in TABLE {
        let mut from = 0;
        while let Some(off) = lo[from..].find(stem) {
            let i = from + off;
            from = i + 1;
            // `isoxazolin` の中の `oxazolin` は別の行で扱う
            if i >= 3 && &lo[i - 3..i] == "iso" && !stem.starts_with("iso") {
                continue;
            }
            let rest = &lo[i + stem.len()..];
            // 後ろは -e (語末), -yl, -ylidene, -one, -2-one, -2-thione, -1-yl
            let tail_ok = rest.starts_with("e") && !rest.starts_with("es") || rest.starts_with("yl") || rest.starts_with("-") || rest.starts_with("one");
            if !tail_ok {
                continue;
            }
            // 前の位置番号 `2-` (前が英数字でない)
            let (cut, prefix) = if i >= 2 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() && (i < 3 || !b[i - 3].is_ascii_alphanumeric() && b[i - 3] != b',') {
                match forms.iter().find(|f| f.0 == b[i - 2]) {
                    Some(f) => (i - 2, f.1),
                    None => continue,
                }
            } else if i == 0 || !b[i - 1].is_ascii_digit() {
                // 数字なし: 2- (pyrroline は曖昧、`isothiazolinone` は 4-isothiazolin-3-one なので扱わない)
                if stem == "pyrrolin" || rest.starts_with("one") || (i > 0 && b[i - 1].is_ascii_alphanumeric() && (!rest.starts_with('e') || !lo[..i].ends_with("yl"))) {
                    continue;
                }
                match forms.iter().find(|f| f.0 == b'2') {
                    Some(f) => (i, f.1),
                    None => continue,
                }
            } else {
                continue;
            };
            // `tetramethylimidazoline`: 前が英字ならハイフンを入れる
            let hy = if cut > 0 && b[cut - 1].is_ascii_alphabetic() { "-" } else { "" };
            // `3-(2-imidazolinyl)`, `2-oxazolinyl` (PubChem): 2-イミダゾリンの 2 位の基 (imidazolin-2-yl)
            let two_yl = cut + 2 == i && b[i - 2] == b'2' && rest.starts_with("yl") && !rest.starts_with("ylidene") && matches!(stem, "imidazolin" | "oxazolin" | "thiazolin");
            let lit = if two_yl { format!("{hy}{prefix}{base}-2-") } else { format!("{hy}{prefix}{base}") };
            let pieces = [Piece::Src(0..cut), Piece::Lit(&lit, cut), Piece::Src(i + stem.len()..t.len())];
            return oline_rings(assemble(&n, &pieces));
        }
    }
    n
}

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

/// CAS `Phosphoric acid, diethyl 2,2,2-trichloroethyl ester`, `Phosphoric acid, monooctyl ester`,
/// `Phosphonic acid, P-dodecyl-, diethyl ester`, `Sulfuric acid, monododecyl ester`: 多塩基の無機酸のエステル。
/// 残る OH は hydrogen / dihydrogen にする (`octyl dihydrogen phosphate`)
fn cas_inorganic_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let (acid, oh, rest) = if let Some(r) = lo.strip_prefix("phosphoric acid, ") {
        ("phosphate", 3, r)
    } else if let Some(r) = lo.strip_prefix("phosphonic acid, ") {
        ("phosphonate", 2, r)
    } else if let Some(r) = lo.strip_prefix("sulfuric acid, ") {
        ("sulfate", 2, r)
    } else {
        return n;
    };
    // 後ろの `, compd. with ...`, `, dihydrate`, `, sodium salt (1:1)` はそのまま残す
    let (rest, tail) = match rest.find(" ester, ") {
        Some(k) if !rest[..k].contains(" ester") => (&rest[..k], &t[rest[k..].as_ptr() as usize - lo.as_ptr() as usize + " ester".len()..]),
        _ => match rest.strip_suffix(" ester") {
            Some(r) => (r, ""),
            None => return n,
        },
    };
    // P の置換基 `P-dodecyl-, ` / `(2-chloroethyl)-, `
    let (psub, esters) = match rest.split_once("-, ") {
        Some((p, e)) if acid == "phosphonate" && !e.contains(", ") => (Some(p.strip_prefix("p-").unwrap_or(p)), e),
        Some(_) => return n,
        None => (None, rest),
    };
    if esters.contains(", ") || esters.contains(';') || esters.is_empty() {
        return n;
    }
    // 深さ 0 の空白で語に分ける
    let mut words: Vec<&str> = Vec::new();
    let (mut depth, mut st) = (0i32, 0usize);
    for (i, c) in esters.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => {
                words.push(&esters[st..i]);
                st = i + 1;
            }
            _ => {}
        }
    }
    words.push(&esters[st..]);
    // (`tridecyl`, `tricosyl` は鎖の名前)
    let chain_after = |w: &str| ["decyl", "cosyl", "acontyl"].contains(&w);
    let mut k = 0;
    let mut out: Vec<String> = Vec::new();
    for w in &words {
        let src = &t[w.as_ptr() as usize - lo.as_ptr() as usize..][..w.len()];
        let (m, body) = if let Some(b) = w.strip_prefix("mono") {
            (1, &src[4..][..b.len()])
        } else if let Some(b) = w.strip_prefix("bis(").or_else(|| w.strip_prefix("di")) {
            let _ = b;
            (2, src)
        } else if let Some(b) = w.strip_prefix("tris(").or_else(|| w.strip_prefix("tri")).filter(|b| !chain_after(b)) {
            let _ = b;
            (3, src)
        } else {
            (1, src)
        };
        if !body.ends_with("yl") && !body.ends_with("yl)") && !body.ends_with("ylene") {
            return n;
        }
        k += m;
        out.push(body.to_string());
    }
    if k > oh || k == 0 {
        return n;
    }
    let h = match oh - k {
        0 => "",
        1 => " hydrogen",
        _ => " dihydrogen",
    };
    let p = match psub {
        Some(p) => {
            let ps = &t[p.as_ptr() as usize - lo.as_ptr() as usize..][..p.len()];
            if ps.contains(['-', ',']) { format!("({ps})") } else { ps.to_string() }
        }
        None => String::new(),
    };
    let text = format!("{}{h} {p}{acid}{tail}", out.join(" "));
    assemble(&n, &[Piece::Lit(&text, 0)])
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

/// CAS の区切りの後の空白が落ちた形 (`...-4-piperidinyl)-,monohydrochloride`, `(E)` の後のハイフン抜け `, (E)`) を直す
fn cas_hyphen_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = Vec::new();
    for i in 1..b.len().saturating_sub(2) {
        if b[i - 1] == b'-' && b[i] == b',' && (b[i + 1].is_ascii_lowercase() || b[i + 1].is_ascii_uppercase() && b[i + 2].is_ascii_lowercase()) {
            hits.push((i + 1, i + 1, " ".to_string()));
        }
    }
    for tail in [", (E)", ", (Z)", ", (R)", ", (S)", ", (E,E)", ", (Z,Z)", ", (E,Z)", ", (Z,E)"] {
        if t.ends_with(tail) {
            hits.push((t.len(), t.len(), "-".to_string()));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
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

/// CAS の乗法の陽イオン `Ammonium, hexamethylenebis(trimethyl-, dibromide` (括弧は閉じない) →
/// `hexamethylenebis(trimethylammonium) dibromide`
fn cas_onium_bis(n: Normalized) -> Normalized {
    // (Pyridinium, Phosphonium などは別の経路で読める)
    const HEADS: &[&str] = &["Ammonium"];
    let t = n.text.clone();
    let Some(head) = HEADS.iter().find(|h| t.starts_with(&format!("{h}, "))) else { return n };
    let body_st = head.len() + 2;
    // 本体は次の深さ 0 の `, ` まで。ただし `bis(` の括弧は閉じないので、深さは `bis(` を数えずに測る
    let rest = &t[body_st..];
    let Some(k) = rest.find("-, ") else { return n };
    let body = &rest[..k + 1];
    // 閉じていない最後の `bis(` / `tris(`
    let b = body.as_bytes();
    let mut stack: Vec<usize> = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        match c {
            b'(' | b'[' | b'{' => stack.push(i),
            b')' | b']' | b'}' => {
                stack.pop();
            }
            _ => {}
        }
    }
    if stack.len() != 1 {
        return n;
    }
    let open = stack[0];
    if !(body[..open].ends_with("bis") || body[..open].ends_with("tris")) {
        return n;
    }
    let close = match b[open] {
        b'[' => ']',
        b'{' => '}',
        _ => ')',
    };
    let tail = format!("{}{close} ", head.to_ascii_lowercase());
    // `oxalylbis(iminoethylene)bis(trimethyl-`: 括弧のない複合の連結基は括弧に入れる
    let mult_len = if body[..open].ends_with("tris") { 4 } else { 3 };
    let linker = &body[..open - mult_len];
    let wrap = linker.contains("bis(") && !(linker.starts_with(['(', '[']) && matching_close(linker) == Some(linker.len() - 1));
    let link_end = body_st + open - mult_len;
    // `hexamethylenebis(1-methyl-3-(...)propyl)bis(dimethyl-`: 連結基の bis(...) の中が 1 価の基 (yl) なら、
    // それは各 N の置換基: `hexamethylenebis[(1-methyl-3-(...)propyl)dimethylammonium]`
    if wrap && linker.ends_with("yl)") {
        if let Some(bo) = linker.rfind("bis(").filter(|&p| matching_close(&linker[p + 3..]).map(|q| q + p + 3) == Some(linker.len() - 1)) {
            let x_st = body_st + bo + 4;
            let x_end = body_st + linker.len() - 1;
            let tail2 = format!("{}] ", head.to_ascii_lowercase());
            let pieces = [Piece::Src(body_st..x_st - 1), Piece::Lit("[(", x_st - 1), Piece::Src(x_st..x_end), Piece::Lit(")", x_end), Piece::Src(body_st + open + 1..body_st + k), Piece::Lit(&tail2, body_st + k), Piece::Src(body_st + k + 3..t.len())];
            return assemble(&n, &pieces);
        }
    }
    let pieces: Vec<Piece> = if wrap {
        vec![Piece::Lit("(", body_st), Piece::Src(body_st..link_end), Piece::Lit(")", link_end), Piece::Src(link_end..body_st + k), Piece::Lit(&tail, body_st + k), Piece::Src(body_st + k + 3..t.len())]
    } else {
        vec![Piece::Src(body_st..body_st + k), Piece::Lit(&tail, body_st + k), Piece::Src(body_st + k + 3..t.len())]
    };
    assemble(&n, &pieces)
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

/// CAS の陽イオンの名前のエステル修飾 `Ammonium, (2-carboxyethyl)trimethyl-, iodide, ethyl ester`:
/// 本体にひとつだけある carboxy を (ethoxycarbonyl) にする
fn cas_onium_carboxy_ester(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(c1) = t.find(", ") else { return n };
    let head = &t[..c1];
    if !(head.ends_with("ium") && head.starts_with(|c: char| c.is_ascii_uppercase()) && !head.contains(' ')) {
        return n;
    }
    // (word, 置き換え, 修飾の終わり k)
    let (word, rep, k) = if let Some(e) = t.strip_suffix(" ester") {
        let Some(k) = e.rfind(", ") else { return n };
        let alkyl = &e[k + 2..];
        // (`diethyl ester` は 2 つの carboxy 用なので扱わない)
        // (`hexamethylenebis((carboxymethyl)dimethyl-, dichloride, didecyl ester`: 乗法の名前なら di- の付いたエステル)
        let multi = ["di", "bis", "tri", "tetra"].iter().any(|m| alkyl.starts_with(m)) && !matches!(alkyl, "decyl" | "dodecyl" | "tridecyl" | "tetradecyl");
        let alkyl = if multi && alkyl.starts_with("di") && t[c1..k].contains("bis(") { &alkyl[2..] } else { alkyl };
        if !alkyl.ends_with("yl") || !alkyl.bytes().all(|b| b.is_ascii_lowercase()) || multi && !t[c1..k].contains("bis(") || alkyl.len() < 4 {
            return n;
        }
        let rep = match alkyl {
            "methyl" | "ethyl" | "propyl" | "butyl" => format!("({}oxycarbonyl)", alkyl.trim_end_matches("yl")),
            _ => format!("({alkyl}oxycarbonyl)"),
        };
        ("carboxy", rep, k)
    } else {
        // `Ammonium, (3-hydroxyphenyl)trimethyl-, iodide, methylcarbamate`: 陰イオンの後のアシルのエステルは hydroxy のもの
        let e = t.strip_suffix(" (ester)").unwrap_or(&t);
        let Some(k) = e.rfind(", ") else { return n };
        // (陰イオンがその前にあること: `-, iodide, acetate`。`-, acetate` だけなら陰イオン)
        if !t[..k].contains("-, ") || t[..k].ends_with('-') {
            return n;
        }
        let acyl = match &e[k + 2..] {
            "acetate" => "(acetyloxy)".to_string(),
            "benzoate" => "(benzoyloxy)".to_string(),
            "propionate" => "(propanoyloxy)".to_string(),
            "butyrate" => "(butanoyloxy)".to_string(),
            "carbamate" => "(carbamoyloxy)".to_string(),
            w => match w.strip_suffix("carbamate") {
                Some(r) if !r.is_empty() && r.bytes().all(|b| b.is_ascii_lowercase()) && !r.starts_with("bis") && !(r.starts_with("di") && !r.starts_with("dimethyl") && !r.starts_with("diethyl")) => format!("[({r}carbamoyl)oxy]"),
                _ => return n,
            },
        };
        ("hydroxy", acyl, k)
    };
    let wl = word.len();
    let Some(body_end) = t[..k].find("-, ") else { return n };
    let body = &t[c1 + 2..body_end + 1];
    let carb: Vec<usize> = body.match_indices(word).map(|(i, _)| i).filter(|&i| !matches!(body.as_bytes().get(i + wl), Some(b'l' | b'a'))).collect();
    if carb.len() != 1 || body.contains("carboxyl") || body.contains("carboxam") {
        return n;
    }
    let at = c1 + 2 + carb[0];
    // `(m-hydroxyphenyl)`: o/m/p は位置番号にする (フェニルとベンジルのときだけ。ほかは読まない)
    let omp = if word == "hydroxy" && at >= 2 && t.as_bytes()[at - 1] == b'-' && (at == 2 || !t.as_bytes()[at - 3].is_ascii_alphanumeric()) {
        match t.as_bytes()[at - 2] {
            b'o' => Some("2-"),
            b'm' => Some("3-"),
            b'p' => Some("4-"),
            _ => None,
        }
    } else {
        None
    };
    if let Some(loc) = omp {
        if !(t[at + wl..].starts_with("phenyl") || t[at + wl..].starts_with("benzyl")) {
            return n;
        }
        let pieces = [Piece::Src(0..at - 2), Piece::Lit(loc, at - 2), Piece::Lit(&rep, at), Piece::Src(at + wl..k)];
        return assemble(&n, &pieces);
    }
    // `1-carboxymethyl-` (括弧なしの複合の接頭語) は全体を括弧に入れる: `1-[(methoxycarbonyl)methyl]-`
    let tb = t.as_bytes();
    let alk = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl"].iter().find(|a| t[at + wl..].starts_with(*a)).map_or(0, |a| a.len());
    let run_end = at + wl + alk;
    // (`(2-carboxyethyl)`: 括弧の中が位置番号とこの語だけなら、もう括弧に入っている)
    let lead = t[..at].trim_end_matches(|c: char| c.is_ascii_digit() || c == ',' || c == '-' || c == '\'');
    let wrapped = lead.ends_with('(') && matches!(tb.get(run_end), Some(b')'));
    if run_end > at + wl && !wrapped {
        let open = format!("[{rep}");
        let pieces = [Piece::Src(0..at), Piece::Lit(&open, at), Piece::Src(at + wl..run_end), Piece::Lit("]", run_end), Piece::Src(run_end..k)];
        return assemble(&n, &pieces);
    }
    let pieces = [Piece::Src(0..at), Piece::Lit(&rep, at), Piece::Src(at + wl..k)];
    assemble(&n, &pieces)
}

/// CAS の古い書き方 `((3-hydroxy-4-ethyl)phenyl)`, `(5-hydroxy-2-methyl)benzyl`: 環の置換基の並びを括弧に入れたもの
/// → `3-hydroxy-4-ethylphenyl`。最後の置換基がその前の鎖の位置で読めないもの
/// (`2-methyl`, `4-ethyl`, `hydroxy`) のときだけ (`(2-hydroxy-2-propyl)phenyl` は 2-hydroxypropan-2-yl)。
fn cas_listed_ring_prefixes(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["phenyl", "benzyl", "phenoxy", "naphthyl", "benzoyl", "anilino", "phenethyl", "pyridyl", "phenylthio"];
    const NONCHAIN: &[&str] = &["hydroxy", "chloro", "bromo", "fluoro", "iodo", "nitro", "amino", "methoxy", "ethoxy", "cyano", "carboxy", "mercapto", "tert-butyl", "trifluoromethyl", "cyclopentyl", "cyclohexyl", "phenyl", "acetyl", "benzyloxy", "dimethylamino"];
    let t = n.text.clone();
    let b = t.as_bytes();
    let cas_inverted = t.find(", ").is_some_and(|k| t[..k].starts_with(|c: char| c.is_ascii_uppercase()) && !t[..k].contains([' ', '(', '-']));
    let mut hits = Vec::new();
    for (i, &c) in b.iter().enumerate() {
        if c != b'(' || !b.get(i + 1).is_some_and(|d| d.is_ascii_digit()) {
            continue;
        }
        let Some(rel) = t[i + 1..].find(')') else { continue };
        let close = i + 1 + rel;
        let inner = &t[i + 1..close];
        if inner.contains(['(', '[', ' ']) || !STEMS.iter().any(|s| t[close + 1..].starts_with(s)) {
            continue;
        }
        // 前は `(`、語頭、空白 (`4-(...)phenyl` のような位置の付いたものは扱わない)
        if i > 0 && !matches!(b[i - 1], b'(' | b'[' | b' ') {
            continue;
        }
        // L-w-L-w... (2 つ以上、どれも位置付き)
        let parts: Vec<&str> = inner.split('-').collect();
        if parts.len() < 4 || !parts.len().is_multiple_of(2) && !inner.contains("tert-") {
            continue;
        }
        let Some(last_dash) = inner.rfind(|ch: char| ch.is_ascii_digit()).and_then(|p| inner[p..].find('-').map(|q| p + q)) else { continue };
        let (lloc, lword) = (&inner[..last_dash], &inner[last_dash + 1..]);
        let lloc = lloc.rsplit('-').next().unwrap_or("");
        let Ok(ln) = lloc.parse::<usize>() else { continue };
        let chain_len = match lword {
            "methyl" => 1,
            "ethyl" => 2,
            "propyl" | "isopropyl" => 3,
            "butyl" => 4,
            "pentyl" => 5,
            "hexyl" => 6,
            "heptyl" => 7,
            "octyl" => 8,
            w if NONCHAIN.contains(&w) => 0,
            _ => continue,
        };
        // CAS の倒置名 (`Ammonium, ((4-hydroxy-2-butyl)phenyl)...`) の中では鎖の位置の書き方 (`2-butyl`) はしないので並び
        if chain_len > 0 && ln <= chain_len && !cas_inverted {
            continue;
        }
        let nloc = inner.bytes().filter(|ch| ch.is_ascii_digit()).count();
        if nloc < 2 {
            continue;
        }
        hits.push((i, close + 1, inner.to_string()));
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// CAS の倒置名の置換基の後ろのハイフンの抜け `Benzene, 1,3-dimethoxy-5-butyl`, `Eicosane, 7-ethyl` → `...-5-butyl-`
/// (位置付きの修飾 `Erythrose, 4-phosphate`, `Pyridine, 1-oxide` は除く)
fn cas_missing_trailing_hyphen(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let (head, rest) = (&t[..k], &t[k + 2..]);
    if !head.starts_with(|c: char| c.is_ascii_uppercase()) || head.contains([' ', '(', '[', ',']) || rest.contains(", ") || rest.contains(' ') {
        return n;
    }
    if !rest.starts_with(|c: char| c.is_ascii_digit()) || !rest.ends_with(|c: char| c.is_ascii_lowercase()) {
        return n;
    }
    let lo = rest.to_ascii_lowercase();
    // 最後の語 (最後のハイフンの後) が置換基の語尾
    let last = lo.rsplit(['-', ')']).next().unwrap_or("");
    let subst_end = ["yl", "o", "oxy", "thio", "ylidene", "ylthio", "yloxy", "amino", "ene"].iter().any(|e| last.ends_with(e));
    let modifier = ["ate", "ide", "ite", "ester", "ether", "salt", "one", "ol", "amine"].iter().any(|e| last.ends_with(e));
    if !subst_end || modifier || head.eq_ignore_ascii_case("sodium") || head.eq_ignore_ascii_case("potassium") {
        return n;
    }
    // (括弧の釣り合わない `1-ethynylthio)-2-methyl` は扱わない)
    if lo.matches('(').count() != lo.matches(')').count() {
        return n;
    }
    let pieces = [Piece::Src(0..t.len()), Piece::Lit("-", t.len() - 1)];
    assemble(&n, &pieces)
}

/// 修飾語の語の書き換え (空白かコンマの後の 1 語):
/// - `3-thiosemicarbazone` → `thiosemicarbazone` (3 は既定の位置)
/// - `4-phenylsemicarbazone`, `4-(p-tolyl)-3-thiosemicarbazone`, `4,4-dimethylsemicarbazone` → `(phenylcarbamoyl)hydrazone`,
///   `[(p-tolyl)carbamothioyl]hydrazone`, `(dimethylcarbamoyl)hydrazone` (N4 はアミドの N)
/// - `5-chloro-2-methylphenylhydrazone` → `(5-chloro-2-methylphenyl)hydrazone` (位置付きの置換基はフェニルのもの)
/// - `o-methyloxime`, `o-(2-thenoyl)oxime` → `O-...` (オルトでない)
fn semicarbazone_words(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let b = t.as_bytes();
    let mut st = 0;
    while st < t.len() {
        if st > 0 && b[st - 1] != b' ' {
            st += 1;
            continue;
        }
        let w = &t[st..];
        // 語の終わり: 括弧の外の空白かコンマ
        let mut depth = 0i32;
        let mut end = w.len();
        for (i, c) in w.char_indices() {
            match c {
                '(' | '[' => depth += 1,
                ')' | ']' => depth -= 1,
                ' ' if depth == 0 => {
                    end = i;
                    break;
                }
                ',' if depth == 0 && w[i + 1..].starts_with(' ') => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        let word = &w[..end];
        let rep = rewrite_modifier_word(word);
        if let Some(r) = rep {
            hits.push((st, st + end, r));
        }
        st += end.max(1);
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

fn rewrite_modifier_word(word: &str) -> Option<String> {
    if let Some(r) = word.strip_prefix("o-").filter(|r| r.ends_with("oxime") && !r.starts_with(|c: char| c.is_ascii_digit())) {
        return Some(format!("O-{r}"));
    }
    for (sc, acyl) in [("thiosemicarbazone", "carbamothioyl"), ("semicarbazone", "carbamoyl")] {
        let Some(head) = word.strip_suffix(sc) else { continue };
        // `-3-` / `3-` のロカント (thio の位置) を落とす
        let head = if sc.starts_with("thio") { head.strip_suffix("3-").unwrap_or(head) } else { head };
        let head = head.strip_suffix('-').unwrap_or(head);
        if head.is_empty() {
            return (word != sc).then(|| sc.to_string());
        }
        // `4-phenyl`, `4-(p-tolyl)`, `4,4-dimethyl`, `4-methyl-4-phenyl`: 位置がすべて 4
        let mut rest = head;
        let mut subs = String::new();
        loop {
            let r = rest.strip_prefix("4,4-").or_else(|| rest.strip_prefix("4-"))?;
            let mul = if rest.starts_with("4,4-") { "di" } else { "" };
            // 次の `-4-` まで
            let mut depth = 0i32;
            let mut cut = r.len();
            for (i, c) in r.char_indices() {
                match c {
                    '(' | '[' => depth += 1,
                    ')' | ']' => depth -= 1,
                    '-' if depth == 0 && (r[i + 1..].starts_with("4-") || r[i + 1..].starts_with("4,4-")) => {
                        cut = i;
                        break;
                    }
                    _ => {}
                }
            }
            let g = &r[..cut];
            if g.is_empty() || g.contains(|c: char| c.is_ascii_digit()) && !g.starts_with('(') {
                return None;
            }
            // (`4,4-dimethyl` の di は語に含まれる)
            if !mul.is_empty() && !g.starts_with("di") && !g.starts_with("bis") {
                return None;
            }
            subs.push_str(g);
            if cut == r.len() {
                break;
            }
            rest = &r[cut + 1..];
        }
        return Some(if subs.contains(['(', '[']) { format!("[{subs}{acyl}]hydrazone") } else { format!("({subs}{acyl})hydrazone") });
    }
    if let Some(head) = word.strip_suffix("phenylhydrazone") {
        // 位置付きの置換基 (位置は 2-6、コンマ区切りも)
        let loc_ok = head.starts_with(|c: char| c.is_ascii_digit()) && head.ends_with(|c: char| c.is_ascii_lowercase() || c == ')');
        let first = head.split('-').next().unwrap_or("");
        let locs_ok = !first.is_empty() && first.split(',').all(|x| x.len() == 1 && matches!(x.as_bytes()[0], b'2'..=b'6'));
        if loc_ok && locs_ok && head.matches('(').count() == head.matches(')').count() && !head.starts_with('(') {
            return Some(format!("({head}phenyl)hydrazone"));
        }
    }
    None
}

/// ペプチドの p-ニトロアニリド `Benzyloxycarbonylglycyl-glycyl-arginine-4-nitroanilide`, `Methionine 4-nitroanilide`,
/// `Succinyl-alanyl-...-valyl-4-nitroanilide` → `N-(benzyloxycarbonylglycylglycylarginyl)-4-nitroaniline`
/// (アシルの語を繋げて 1 語にする: ハイフンで切ると各アシルが同じ N に付く)。`succinyl` は生化学の慣用で 3-carboxypropanoyl。
fn peptide_nitroanilide(n: Normalized) -> Normalized {
    const AA: &[(&str, &str)] = &[
        ("phenylalanine", "phenylalanyl"), ("isoleucine", "isoleucyl"), ("norleucine", "norleucyl"), ("norvaline", "norvalyl"),
        ("glycine", "glycyl"), ("alanine", "alanyl"), ("valine", "valyl"), ("leucine", "leucyl"), ("proline", "prolyl"),
        ("tyrosine", "tyrosyl"), ("tryptophan", "tryptophyl"), ("serine", "seryl"), ("threonine", "threonyl"),
        ("cysteine", "cysteinyl"), ("methionine", "methionyl"), ("asparagine", "asparaginyl"), ("glutamine", "glutaminyl"),
        ("lysine", "lysyl"), ("arginine", "arginyl"), ("histidine", "histidyl"), ("citrulline", "citrullyl"), ("ornithine", "ornithyl"),
    ];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let mut found = None;
    for pat in [" p-nitroanilide", "-p-nitroanilide", " 4-nitroanilide", "-4-nitroanilide"] {
        if let Some(i) = lo.find(pat) {
            found = Some((i, i + pat.len()));
            break;
        }
    }
    let Some((st, en)) = found else { return n };
    // 後ろは塩の語だけ
    let tail = &lo[en..];
    if !(tail.is_empty() || [" hydrochloride", " dihydrochloride", " acetate", " trifluoroacetate", " hydrobromide"].contains(&tail)) {
        return n;
    }
    let body = &t[..st];
    if body.contains(' ') || body.contains(['(', '[', ',']) {
        return n;
    }
    let parts: Vec<&str> = body.split('-').collect();
    let mut out = String::new();
    for (k, p) in parts.iter().enumerate() {
        let pl = p.to_ascii_lowercase();
        let last = k + 1 == parts.len();
        // 1 文字の部分 (`N`, `L`, `D`, `O`) はハイフンを残す
        if p.len() <= 2 {
            out.push_str(p);
            out.push('-');
            continue;
        }
        let mut w = pl.clone();
        if last {
            if let Some((a, yl)) = AA.iter().find(|(a, _)| w.ends_with(a)) {
                w = format!("{}{}", &w[..w.len() - a.len()], yl);
            }
            if !w.ends_with("yl") {
                return n;
            }
        } else if !w.ends_with("yl") {
            return n;
        }
        out.push_str(&w);
    }
    let out = if let Some(r) = out.strip_prefix("methoxysuccinyl") {
        format!("(4-methoxy-4-oxobutanoyl){r}")
    } else if let Some(r) = out.strip_prefix("succinyl") {
        format!("(3-carboxypropanoyl){r}")
    } else if let Some(r) = out.strip_prefix("glutaryl") {
        format!("(4-carboxybutanoyl){r}")
    } else {
        out
    };
    let new = format!("N-({out})-4-nitroaniline");
    let pieces = [Piece::Lit(&new, 0), Piece::Src(en..t.len())];
    assemble(&n, &pieces)
}

/// CAS の官能の修飾だけの倒置名 `Acetaldehyde, methylhydrazone`, `Acetophenone, oxime`, `Acetone, semicarbazone`
/// → `Acetaldehyde methylhydrazone`。ヒドラゾンの N のロカント `2-butylhydrazone`, `2,2-dimethylhydrazone` は
/// 末端の N (置換基の付く既定の位置) なので落とす。
fn cas_bare_functional_modifier(n: Normalized) -> Normalized {
    const MODS: &[&str] = &["hydrazone", "oxime", "semicarbazone", "thiosemicarbazone", "azine", "dioxime", "bis(hydrazone)", "acetal", "o-methyloxime"];
    let n = semicarbazone_words(n);
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // ヒドラゾンの位置番号 (空白の後の `2-` / `2,2-`)
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    for pat in [" 2,2-", ", 2,2-", " 2-", ", 2-"] {
        let mut from = 0;
        while let Some(off) = lo[from..].find(pat) {
            let i = from + off;
            from = i + pat.len();
            let w = &lo[i + pat.len()..];
            // (`2-(6-(4-chlorophenyl)-1,2,4-triazin-3-yl)hydrazone`: 括弧の中のコンマは語の区切りでない)
            let wend = if w.starts_with('(') {
                matching_close(w).map(|q| q + 1 + w[q + 1..].find([' ', ',']).unwrap_or(w.len() - q - 1)).unwrap_or(w.len())
            } else {
                w.find([' ', ',']).unwrap_or(w.len())
            };
            let word = &w[..wend];
            // (`2-(2-bromophenyl)hydrazone`: 括弧の基 1 つ + hydrazone も)
            let bracket_one = word.starts_with('(') && matching_close(word).is_some_and(|q| word[q + 1..] == *"hydrazone");
            // (カルボニルが複数の母体 `Propanetrione, 1-(2-furyl)-, 2-phenylhydrazone` の 2 はカルボニルの位置)
            let multi_co = ["dione", "trione", "dial", "dialdehyde", "oxo", "dicarbox"].iter().any(|k| lo[..i].contains(k));
            if !multi_co && word.ends_with("hydrazone") && word.len() > "hydrazone".len() && (word.bytes().all(|c| c.is_ascii_lowercase()) || bracket_one) && i + 1 >= last {
                let loc_st = i + pat.len() - pat.trim_start_matches([',', ' ']).len();
                pieces.push(Piece::Src(last..loc_st));
                last = i + pat.len();
            }
        }
    }
    let n = if pieces.is_empty() {
        n
    } else {
        pieces.push(Piece::Src(last..t.len()));
        assemble(&n, &pieces)
    };
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(k) = t.find(", ") else { return n };
    let (head, rest) = (&t[..k], &lo[k + 2..]);
    if !head.starts_with(|c: char| c.is_ascii_uppercase()) || head.contains([' ', ',']) || rest.contains(", ") {
        return n;
    }
    // (`O-ethyloxime`, `(2-pyridinyl)hydrazone` も。置換基の並び `4-methoxy-, oxime` は前の段で読む)
    let word_ok = MODS.iter().any(|m| rest.ends_with(m)) && rest.bytes().all(|c| c.is_ascii_alphanumeric() || b"(),'-".contains(&c)) && !rest.ends_with('-') && !rest.starts_with(|c: char| c.is_ascii_digit());
    if !word_ok {
        return n;
    }
    let pieces = [Piece::Src(0..k), Piece::Lit(" ", k), Piece::Src(k + 2..t.len())];
    assemble(&n, &pieces)
}

/// LIPID MAPS のカルジオリピン `1'-[1,2-di...-sn-glycero-3-phospho],3'-[1-...,2-...-sn-glycero-3-phospho]-sn-glycerol`
/// (`-rac-glycerol`): 2 つのジアシルグリセロリン酸を、中心のグリセロールを含む母体 (辞書の内部名) の接頭語にする。
/// 後ろの方のアシル基のロカント 1, 2 は 1'', 2''
fn cardiolipin(n: Normalized) -> Normalized {
    let t = n.text.clone();
    if !t.starts_with("1'-[") || !t.contains("sn-glycero-3-phospho],3'-[") {
        return n;
    }
    let (core, rest) = if let Some(r) = t.strip_suffix("-sn-glycero-3-phospho]-sn-glycerol") {
        ("cardiolipin-sn-core", r)
    } else if let Some(r) = t.strip_suffix("-sn-glycero-3-phospho]-rac-glycerol") {
        ("cardiolipin-rac-core", r)
    } else {
        return n;
    };
    let Some((a, b)) = rest[4..].split_once("-sn-glycero-3-phospho],3'-[") else { return n };
    if a.contains('[') || b.contains('[') {
        return n;
    }
    // 深さ 0 の `,2-` (`1-pentadecanoyl,2-(...)`) はハイフンにし、b のロカント 1, 2 は 1'', 2'' にする
    let fix = |s: &str, primes: bool| -> Option<String> {
        let mut out = String::new();
        let mut depth = 0i32;
        let cs: Vec<char> = s.chars().collect();
        let mut i = 0;
        while i < cs.len() {
            let c = cs[i];
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                _ => {}
            }
            let start = i == 0 || matches!(cs[i - 1], '-' | ',');
            if depth == 0 && start && matches!(c, '1' | '2') && matches!(cs.get(i + 1), Some('-' | ',')) {
                if i > 0 && cs[i - 1] == ',' && cs.get(i + 1) == Some(&'-') && !out[..out.len() - 1].ends_with(|ch: char| ch.is_ascii_digit() || ch == '\'') {
                    // `pentadecanoyl,2-` の , は区切りのハイフン
                    out.pop();
                    out.push('-');
                }
                out.push(c);
                if primes {
                    out.push_str("''");
                }
                i += 1;
                continue;
            }
            out.push(c);
            i += 1;
        }
        (depth == 0).then_some(out)
    };
    let (Some(a), Some(b)) = (fix(a, false), fix(b, true)) else { return n };
    let text = format!("{a}-{b}-{core}");
    assemble(&n, &[Piece::Lit(&text, 0)])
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

/// 大文字小文字の崩れを直す (長さは変えない): `[3,4-D]` の縮合文字、`-YL`, `3AR`, `N~3A~` の
/// ロカント文字、`1h-indole` の指示水素。
/// CAS の転置後の `1-(2-methyl-1-naphthyl)methylTetrazol-5-amine` → `1-[(2-methyl-1-naphthyl)methyl]Tetrazol-5-amine`
fn cas_bracket_then_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if i < 2 || b[i] != b'(' || b[i - 1] != b'-' || !b[i - 2].is_ascii_digit() {
            continue;
        }
        if i >= 3 && !matches!(b[i - 3], b'(' | b'[' | b',' | b'-' | b' ') && !b[i - 3].is_ascii_digit() {
            continue;
        }
        let mut d = 0i32;
        let mut close = None;
        for (j, &c) in b.iter().enumerate().skip(i) {
            match c {
                b'(' | b'[' => d += 1,
                b')' | b']' => {
                    d -= 1;
                    if d == 0 {
                        close = Some(j);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(c) = close else { continue };
        let w = b[c + 1..].iter().take_while(|x| x.is_ascii_lowercase()).count();
        let e = c + 1 + w;
        let word = &t[c + 1..e];
        if !["methyl", "ethyl", "propyl", "butyl", "carbonyl", "sulfonyl", "oxy", "thio", "amino"].contains(&word) || !b.get(e).is_some_and(|x| x.is_ascii_uppercase()) {
            continue;
        }
        let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i..e), Piece::Lit("]", e), Piece::Src(e..t.len())];
        return cas_bracket_then_yl(assemble(&n, &pieces));
    }
    n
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

/// LIPID MAPS 風の `9Z-octadecenoyl`, `11Z,14Z-eicosadienoyl`, `5Z,8Z,11Z,14Z-eicosatetraenoic acid`
/// → `((9Z)-octadec-9-enoyl)`, `((11Z,14Z)-eicosa-11,14-dienoyl)`
fn lipid_ez_acyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'\'') {
            i += 1;
            continue;
        }
        // 位置と E/Z の並び
        let mut j = i;
        let mut locs: Vec<&str> = Vec::new();
        let mut ok = false;
        loop {
            let s0 = j;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j == s0 || j >= b.len() || !matches!(b[j], b'E' | b'Z') {
                break;
            }
            locs.push(&t[s0..j]);
            j += 1;
            if j < b.len() && b[j] == b',' {
                j += 1;
                continue;
            }
            ok = j < b.len() && b[j] == b'-';
            break;
        }
        if !ok {
            i += 1;
            continue;
        }
        let ws = j + 1;
        let we = t[ws..].find(|c: char| !c.is_ascii_alphabetic()).map_or(t.len(), |x| x + ws);
        let w = &t[ws..we];
        let lw = w.to_ascii_lowercase();
        let mult = ["", "", "di", "tri", "tetra", "penta", "hexa"].get(locs.len()).copied();
        let Some(mult) = mult else {
            i += 1;
            continue;
        };
        // 不飽和の語の位置: `dec` + `enoyl`, `eicosa` + `dienoyl`
        let key = format!("{mult}en");
        let tails = ["oyl", "oic", "oate", "yl", "e", "ol", "al", "amide", "amine"];
        let at = lw.match_indices(&key).map(|(k, _)| k).find(|&k| k >= 3 && tails.iter().any(|x| lw[k + key.len()..].starts_with(x)));
        let Some(k) = at else {
            i += 1;
            continue;
        };
        let head = &w[..k];
        // 1 つなら語幹は子音で終わる (`octadec`)、複数なら `a` で終わる (`eicosa`)
        if mult.is_empty() == head.ends_with('a') {
            i += 1;
            continue;
        }
        let ez: Vec<String> = locs.iter().zip(t[i..j].split(',')).map(|(_, d)| d.to_string()).collect();
        let desc = format!("({})-", ez.join(","));
        let body = format!("{head}-{}-{}", locs.join(","), &w[k..]);
        let wrap = !(i > 0 && b[i - 1] == b'(' && we < b.len() && b[we] == b')') && lw[k..].contains("yl");
        let lit = if wrap { format!("({desc}{body})") } else { format!("{desc}{body}") };
        return lipid_ez_acyl(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(we..t.len())]));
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

/// CAS `Benzenemethanol, ..., methanesulfonate (salt)`, `Ethanamine, ..., ethanedioate (salt)`: 中性の塩基と酸の
/// 塩 → `..., compd. with methanesulfonic acid` (成分の並び)。陽イオンの母体 (`Phosphonium, ..., formate (salt)`)
/// は陰イオンのまま。`..., acetate (+-)-` (コンマのない旋光の記号) は `..., acetate, (+-)-` に
fn cas_salt_word(n: Normalized) -> Normalized {
    let t = n.text.clone();
    for r in [" (+-)-", " (+/-)-", " (+)-", " (-)-"] {
        if let Some(body) = t.strip_suffix(r) {
            let last = body.rsplit(", ").next().unwrap_or("");
            if body.contains(", ") && !last.contains(' ') && (last.ends_with("ate") || last.ends_with("ide")) {
                let k = body.len();
                return cas_salt_word(assemble(&n, &[Piece::Src(0..k), Piece::Lit(",", k), Piece::Src(k..t.len())]));
            }
        }
    }
    let Some(body) = t.strip_suffix(" (salt)") else { return n };
    let Some(c) = body.rfind(", ") else { return n };
    let y = &body[c + 2..];
    let head = body.split(", ").next().unwrap_or("").to_ascii_lowercase();
    if head.ends_with("ium") {
        return assemble(&n, &[Piece::Src(0..body.len())]);
    }
    let ly = y.to_ascii_lowercase();
    let acid = match ly.as_str() {
        "sulfate" => "sulfuric acid".to_string(),
        "phosphate" => "phosphoric acid".to_string(),
        "tartrate" => "tartaric acid".to_string(),
        _ if !ly.contains(' ') && ly.ends_with("ate") && ly.len() > 4 => format!("{}ic acid", &y[..y.len() - 3]),
        _ => return n,
    };
    let lit = format!(", compd. with {acid}");
    assemble(&n, &[Piece::Src(0..c), Piece::Lit(&lit, c)])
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

/// 小文字にされた N ロカント `n-(2-bromophenyl)benzamide`, `n,n'-...`, `n-hydroxy` → `N-`
/// (`n-butyl` などの直鎖の n は残す)
fn lower_n_locant(n: Normalized) -> Normalized {
    lower_n_locant_impl(n, false)
}

fn lower_n_locant_impl(n: Normalized, strong_before: bool) -> Normalized {
    const CHAIN: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "eicos", "docos", "amyl", "alk", "acyl", "paraffin"];
    let t = n.text.clone();
    let b = t.as_bytes();
    // `1-dodecanaminium, n-(carboxymethyl)-n-dodecyl-n-methyl-`: 確かな小文字の N ロカント (`n,n-`, `n'-`, `n-(`)
    // があれば、`n-dodecyl` の n も N
    let strong_n = strong_before || (0..b.len()).any(|j| {
        b[j] == b'n'
            && (j == 0 || matches!(b[j - 1], b'-' | b'(' | b'[' | b'{' | b',' | b' '))
            && match (b.get(j + 1), b.get(j + 2)) {
                (Some(b','), Some(c)) => c.is_ascii_digit() || *c == b'n',
                (Some(b'\''), Some(c)) => matches!(c, b'-' | b',' | b'\''),
                (Some(b'-'), Some(c)) => matches!(c, b'(' | b'['),
                _ => false,
            }
    });
    for i in 0..b.len() {
        if b[i] != b'n' || i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b',') {
            continue;
        }
        // `n-`, `n'-`, `n,n-`, `n,n'-` の並び
        let mut k = i;
        let mut ns = vec![];
        loop {
            if b.get(k) != Some(&b'n') {
                break;
            }
            ns.push(k);
            k += 1;
            while b.get(k) == Some(&b'\'') {
                k += 1;
            }
            if b.get(k) == Some(&b',') && b.get(k + 1) == Some(&b'n') {
                k += 1;
                continue;
            }
            break;
        }
        if ns.is_empty() || b.get(k) != Some(&b'-') {
            continue;
        }
        let rest = t[k + 1..].to_ascii_lowercase();
        if CHAIN.iter().any(|c| rest.starts_with(c)) && !(strong_n && i > 0) || rest.is_empty() || rest.starts_with(' ') || ns.len() == 1 && rest.starts_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        // 括弧の基でなければ、N の付く母体のある名前だけ (`n-Methylpyridyl ether` は残す)
        const NWORDS: &[&str] = &["amide", "amin", "urea", "anilin", "carbamate", "hydrazide", "imide", "glycin", "alanin", "glutamin", "leucin", "valin", "serin", "prolin", "purin", "amidine", "guanidin"];
        let lo = t.to_ascii_lowercase();
        if !rest.starts_with(['(', '[', '{']) && !NWORDS.iter().any(|w| lo.contains(w)) {
            continue;
        }
        let mut pieces = vec![];
        let mut last = 0;
        for &q in &ns {
            pieces.push(Piece::Src(last..q));
            pieces.push(Piece::Lit("N", q));
            last = q + 1;
        }
        pieces.push(Piece::Src(last..t.len()));
        return lower_n_locant_impl(assemble(&n, &pieces), strong_n);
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

/// 2 語目以降の大文字の官能種類の語 `benzoic Acid Ethyl Ester` を小文字に。末尾の `HCl`, `2HCl`, `HBr` は塩の語に。
fn class_word_case(n: Normalized) -> Normalized {
    const WORDS: &[&str] = &[
        "acid", "ester", "ether", "ketone", "anhydride", "amide", "hydrazide", "oxime", "salt", "hydrate", "alcohol", "aldehyde",
        "hydrochloride", "hydrobromide", "dihydrochloride", "sulfide", "sulfone", "sulfoxide", "chloride", "bromide", "iodide",
    ];
    let t = n.text.clone();
    let mut hits: Vec<(usize, usize, String)> = vec![];
    let mut pos = 0;
    let words: Vec<&str> = t.split(' ').collect();
    // 前の語が ...ic (`benzoic`) か、ester/ether の前の基の語
    for (k, w) in words.iter().enumerate() {
        let start = pos;
        pos += w.len() + 1;
        if k > 0 && k + 1 == words.len() {
            let rep = match *w {
                "HCl" => "hydrochloride",
                "2HCl" | "diHCl" | "2HCL" => "dihydrochloride",
                "HCL" => "hydrochloride",
                "HBr" => "hydrobromide",
                _ => "",
            };
            if !rep.is_empty() {
                hits.push((start, start + w.len(), rep.to_string()));
                continue;
            }
        }
        if k == 0 || !w.starts_with(|c: char| c.is_ascii_uppercase()) {
            continue;
        }
        let lw = w.to_ascii_lowercase();
        if WORDS.contains(&lw.as_str()) && w[1..].bytes().all(|c| c.is_ascii_lowercase()) || WORDS.contains(&lw.as_str()) && w.bytes().all(|c| c.is_ascii_uppercase()) {
            hits.push((start, start + w.len(), lw));
        } else if k + 1 < words.len() && ["ester", "ether"].contains(&words[k + 1].to_ascii_lowercase().as_str()) && lw.ends_with("yl") && w[1..].bytes().all(|c| c.is_ascii_lowercase()) {
            // `Ethyl Ester`
            hits.push((start, start + w.len(), lw));
        }
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
}

/// 全部小文字にされた名前 (`quinolin-2(1h)-one` のような小文字の指示水素があり、大文字の指示水素がない):
/// 立体の記号 `(5r,9r,11e)`, `(z)`, `(4as,8ar)` を大文字に、`tetra-o-acetyl`, `5-o-[...]` の O、`beta-d-gluco` の D を大文字に (長さは変えない)
fn lowercased_name(mut n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b0 = t.as_bytes();
    let low_h = (1..b0.len()).any(|i| b0[i] == b'h' && b0[i - 1].is_ascii_digit() && b0.get(i + 1).is_some_and(|c| matches!(c, b')' | b',' | b'-')));
    let up_h = (1..b0.len()).any(|i| b0[i] == b'H' && b0[i - 1].is_ascii_digit() && b0.get(i + 1).is_some_and(|c| matches!(c, b')' | b',' | b'-')));
    if !low_h || up_h {
        return n;
    }
    let mut b = t.clone().into_bytes();
    let len = b.len();
    // 立体の括弧: 中が `L?[a-g]?'*[rsez]` のコンマ区切り、後ろが `-`
    let mut i = 0;
    while i < len {
        if b[i] == b'(' && (i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            if let Some(off) = b[i + 1..].iter().position(|&c| c == b')') {
                let j = i + 1 + off;
                let inner = &t[i + 1..j];
                let item_ok = |x: &str| {
                    let xb = x.as_bytes();
                    let Some((&last, head)) = xb.split_last() else { return false };
                    let d = head.iter().take_while(|c| c.is_ascii_digit()).count();
                    let rest = &head[d..];
                    let rest_ok = rest.iter().all(|&c| c == b'\'') || rest.first().is_some_and(|c| matches!(c.to_ascii_lowercase(), b'a'..=b'g')) && rest[1..].iter().all(|&c| c == b'\'');
                    matches!(last.to_ascii_lowercase(), b'r' | b's' | b'e' | b'z') && rest_ok && (d > 0 || head.is_empty())
                };
                if b.get(j + 1) == Some(&b'-') && !inner.is_empty() && inner.split(',').all(item_ok) {
                    let mut k = i + 1;
                    for item in inner.split(',') {
                        let e = k + item.len();
                        for c in &mut b[k..e - 1] {
                            *c = c.to_ascii_lowercase();
                        }
                        b[e - 1] = b[e - 1].to_ascii_uppercase();
                        k = e + 1;
                    }
                    i = j;
                }
            }
        }
        i += 1;
    }
    // `-o-acetyl`, `5-o-[`, `tetra-o-` の O、`-d-gluco`, `beta-d-` の D/L
    for i in 1..len.saturating_sub(2) {
        if b[i - 1] == b'-' && b[i + 1] == b'-' {
            let lo_t = t.to_ascii_lowercase();
            let before = &lo_t[..i - 1];
            let after = &lo_t[i + 2..];
            if b[i] == b'o' && (before.ends_with(|c: char| c.is_ascii_digit()) || ["di", "tri", "tetra", "penta"].iter().any(|m| before.ends_with(m))) {
                b[i] = b'O';
            }
            if matches!(b[i], b'd' | b'l') && (before.ends_with("alpha") || before.ends_with("beta") || ["gluc", "galac", "manno", "ribo", "xylo", "arabino", "fructo", "glycero", "erythro", "threo", "lyxo", "allo", "altro", "gulo", "ido", "talo"].iter().any(|s| after.starts_with(s))) {
                b[i] = b[i].to_ascii_uppercase();
            }
        }
    }
    n.text = String::from_utf8(b).unwrap_or_else(|_| n.text.clone());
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

fn case_fixes(mut n: Normalized) -> Normalized {
    let mut b: Vec<u8> = n.text.clone().into_bytes();
    let len = b.len();
    // PubChem の `3'a` (プライムが文字の前) → `3a'`
    for i in 1..len {
        if !b[i - 1].is_ascii_digit() || b[i] != b'\'' {
            continue;
        }
        let mut j = i;
        while j < len && b[j] == b'\'' {
            j += 1;
        }
        // `2'h-` は小文字の指示水素 (下で 2'H にする)
        if j + 1 < len && matches!(b[j], b'a'..=b'g') && (matches!(b[j + 1], b',' | b'-' | b')' | b'R' | b'S' | b'E' | b'Z' | b'H') || b[j + 1] == b'\'') {
            let letter = b[j];
            b.copy_within(i..j, i + 1);
            b[i] = letter;
        }
    }
    // CAS の丸括弧の縮合記述子 `benzo(b)thiophene`, `thieno(2,3-b)pyridine` → 角括弧
    for i in 1..len {
        // `cyclopenta(c)pyran`, `benz(a)anthracene` も
        if b[i] != b'(' || !matches!(b[i - 1], b'o' | b'a' | b'z' | b't') {
            continue;
        }
        let Some(off) = b[i + 1..].iter().position(|&c| c == b')') else { continue };
        let j = i + 1 + off;
        let inner = std::str::from_utf8(&b[i + 1..j]).unwrap_or("");
        let (nums, letters) = match inner.rsplit_once('-') {
            Some((n, l)) => (Some(n), l),
            None => (None, inner),
        };
        let nums_ok = nums.is_none_or(|n| !n.is_empty() && n.split(',').all(|x| !x.is_empty() && x.trim_end_matches('\'').bytes().all(|c| c.is_ascii_digit())));
        let letters_ok = !letters.is_empty() && letters.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_alphabetic());
        if nums_ok && letters_ok && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase() || matches!(c, b'(' | b'[') && nums.is_some()) {
            b[i] = b'[';
            b[j] = b']';
        }
    }
    // ヘテロ原子のロカントの丸括弧 `pyrido[3,2-b](1,4)benzothiazine`, `(1,2,4)triazolo(4,3-a)pyridine` → 角括弧
    for i in 0..len {
        // (`2H-(1,3)oxazino(5,6-h)quinoline`: 指示水素の後も。後ろが縮合の接頭語のときだけ)
        // `2-(4-iodobenzylidene)(1,3)thiazolo(3,2-a)benzimidazole`: 置換基の括弧の後も (後ろが縮合の接頭語のときだけ)
        let after_hyphen = i > 0 && matches!(b[i - 1], b'-' | b')');
        // 多重母体 `benzo[1,2-d:4,5-d']bis(1,3)dioxole`
        let multi = [&b"]bis"[..], b"]tris"].iter().any(|w| b[..i].ends_with(w));
        if b[i] != b'(' || !(i == 0 || matches!(b[i - 1], b'o' | b']' | b' ' | b'[') || after_hyphen || multi) {
            continue;
        }
        let Some(off) = b[i + 1..].iter().position(|&c| c == b')') else { continue };
        let j = i + 1 + off;
        let inner = &b[i + 1..j];
        let ok = inner.len() >= 3 && inner.split(|&c| c == b',').all(|x| x.len() == 1 && x[0].is_ascii_digit());
        // 後ろは環の名前 (縮合の接頭語 `triazolo` か、`benzothiazine` のような語)
        let w = &b[j + 1..];
        let word_end = w.iter().position(|c| !c.is_ascii_lowercase()).unwrap_or(w.len());
        let ring = word_end >= 5
            && (w[..word_end].ends_with(b"o") && b.get(j + 1 + word_end) == Some(&b'[')
                || !after_hyphen && (w[..word_end].ends_with(b"o") || ["benz", "azin", "azol", "azep", "oxin", "thiin", "ine", "ole"].iter().any(|k| w[..word_end].windows(k.len()).any(|x| x == k.as_bytes()))));
        if ok && ring {
            b[i] = b'[';
            b[j] = b']';
        }
    }
    // 縮合記述子: 角括弧の中が数字・コンマ・プライム・ハイフン・コロン・1 文字ずつの英字だけ
    let mut i = 0;
    while i < len {
        if b[i] == b'[' {
            if let Some(off) = b[i + 1..].iter().position(|&c| c == b']') {
                let j = i + 1 + off;
                let inner = &b[i + 1..j];
                let ok = !inner.is_empty()
                    && inner.iter().all(|&c| c.is_ascii_digit() || b",'-:".contains(&c) || c.is_ascii_alphabetic())
                    // `[3,2,1-IJ]`, `[4,3-FG]`: 周辺の辺の文字は 3 つまで続く
                    && inner.windows(4).all(|w| !w.iter().all(|c| c.is_ascii_alphabetic()))
                    && inner.iter().any(|c| c.is_ascii_uppercase());
                // `4-[(hexahydropyrrolo[1,2-A]...)methyl]`: 外側の括弧なら中の記述子を見るため先へ飛ばない
                if ok {
                    for c in &mut b[i + 1..j] {
                        *c = c.to_ascii_lowercase();
                    }
                    i = j;
                }
            }
        }
        i += 1;
    }
    // `-YL`, `-YLIDENE`, `-ONE` など: 大文字だけの接尾語
    const SUFFIX_WORDS: &[&str] = &["ylidene", "ylidyne", "ylene", "yl", "ol", "one", "amine", "amide", "ium", "ide", "ate", "oate", "oic"];
    let mut i = 0;
    while i < len {
        if b[i].is_ascii_uppercase() && i > 0 && matches!(b[i - 1], b'-' | b')' | b']') {
            let mut j = i;
            while j < len && b[j].is_ascii_uppercase() {
                j += 1;
            }
            let word = String::from_utf8_lossy(&b[i..j]).to_ascii_lowercase();
            let lower_follows = j < len && b[j].is_ascii_lowercase();
            if j - i >= 2 && !lower_follows && SUFFIX_WORDS.contains(&word.as_str()) {
                for c in &mut b[i..j] {
                    *c = c.to_ascii_lowercase();
                }
            }
            i = j;
        } else {
            i += 1;
        }
    }
    // ロカントの文字 `3AR`, `3A(1H)`, `N~3A~`, `9AR,`: 数字 + 大文字 A-G + (R|S|区切り)
    for i in 1..len {
        if b[i - 1].is_ascii_digit() && matches!(b[i], b'A'..=b'D' | b'F' | b'G') {
            let before_ok = i < 2 || !b[i - 2].is_ascii_alphabetic();
            // 同位体 `(13C)`, `(18F)`, `(13C2)` はそのまま
            let mut k = i - 1;
            while k > 0 && b[k - 1].is_ascii_digit() {
                k -= 1;
            }
            // `(1-13C)`, `(2,3-13C2)`: ロカントの後ろ
            let mut open = k;
            if open > 0 && b[open - 1] == b'-' {
                open -= 1;
                while open > 0 && (b[open - 1].is_ascii_digit() || matches!(b[open - 1], b',' | b'\'')) {
                    open -= 1;
                }
            }
            let isotope = open > 0 && b[open - 1] == b'(' && b[i + 1..].iter().position(|&c| !c.is_ascii_digit()).is_some_and(|o| matches!(b[i + 1 + o], b')' | b','));
            let before_ok = before_ok && !isotope && !in_isotopes(&b, i);
            let next = b.get(i + 1).copied();
            let after_ok = match next {
                None => true,
                // `5H,5AH,6H-`: 指示水素の位置
                Some(b'H') => b.get(i + 2).is_some_and(|d| matches!(d, b',' | b'-' | b')')),
                Some(c) => matches!(c, b'R' | b'S' | b',' | b')' | b'(' | b'-' | b'~' | b'\'' | b' ') && !(matches!(c, b'R' | b'S') && b.get(i + 2).is_some_and(|d| d.is_ascii_alphabetic())),
            };
            if before_ok && after_ok {
                b[i] = b[i].to_ascii_lowercase();
            }
        }
    }
    // 小文字の N ロカント `n,n-dimethyl`, `n'-(...)`, `n,3-dimethyl`, `n-(2-hydroxyethyl)`:
    // `n-butyl` (ノルマル) と区別するため、`n,` `n'` `n-(` `n-[` の形、またはそれが名前のどこかにあるときの `n-` だけ
    {
        let boundary = |i: usize| i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b',' | b' ');
        let strong = |i: usize| {
            b[i] == b'n'
                && boundary(i)
                && match (b.get(i + 1), b.get(i + 2)) {
                    (Some(b','), Some(c)) => c.is_ascii_digit() || matches!(c, b'n' | b'N'),
                    (Some(b'\''), Some(c)) => matches!(c, b'-' | b',' | b'\''),
                    (Some(b'-'), Some(c)) => matches!(c, b'(' | b'['),
                    _ => false,
                }
        };
        let any_strong = (0..len).any(strong);
        let hits: Vec<usize> = if any_strong {
            (0..len)
                .filter(|&i| strong(i) || b[i] == b'n' && boundary(i) && b.get(i + 1) == Some(&b'-') && b.get(i + 2).is_some_and(|c| c.is_ascii_alphabetic()))
                .collect()
        } else {
            Vec::new()
        };
        for i in hits {
            b[i] = b'N';
        }
    }
    // `1h-indole`, `4(3h)-one`, `1h,2'h-`: 指示水素
    for i in 1..len {
        let mut d = i - 1;
        while d > 0 && b[d] == b'\'' {
            d -= 1;
        }
        if b[i] == b'h' && b[d].is_ascii_digit() && b.get(i + 1).is_none_or(|&c| matches!(c, b'-' | b')' | b',')) {
            let mut k = d;
            while k > 0 && b[k - 1].is_ascii_digit() {
                k -= 1;
            }
            if k == 0 || matches!(b[k - 1], b'-' | b'(' | b',' | b' ' | b'[') {
                b[i] = b'H';
            }
        }
    }
    // 小文字にされた二重結合の記述子 `(z)-`, `(2e,4z)-`, `(e)-N'-...`: e/z に別の意味はないので大文字に
    // (r/s は擬似不斉の記述子なので触らない)
    let mut i = 0;
    while i < len {
        if b[i] == b'(' && (i == 0 || matches!(b[i - 1], b'-' | b'[' | b'(' | b' ' | b'{')) {
            let mut j = i + 1;
            while j < len && (b[j].is_ascii_digit() || matches!(b[j], b'e' | b'z' | b'E' | b'Z' | b',' | b'\'' | b'a'..=b'd')) {
                j += 1;
            }
            let body = &b[i + 1..j];
            let has_ez = body.iter().any(|&c| c == b'e' || c == b'z');
            // 文字は e/z か、数字の後の a-d (`4ae`) だけ
            let letters_ok = body.iter().enumerate().all(|(k, &c)| !matches!(c, b'a'..=b'd') || k > 0 && body[k - 1].is_ascii_digit());
            if j < len && b[j] == b')' && j + 1 < len && b[j + 1] == b'-' && has_ez && letters_ok {
                for c in &mut b[i + 1..j] {
                    if *c == b'e' || *c == b'z' {
                        *c = c.to_ascii_uppercase();
                    }
                }
            }
            i = j.max(i + 1);
            continue;
        }
        i += 1;
    }
    n.text = String::from_utf8(b).unwrap_or_else(|_| n.text.clone());
    n
}

/// 綴りの異形を一つに揃える (`sulphate`, `carboxaldehyde`, `furan-2-carboxamido`, `2,6-xylyl`)。
fn spelling_variants(mut n: Normalized) -> Normalized {
    // (異形, 置き換え, 語の途中にあること, 語の頭にあること, 後ろに続いてはならない文字列)
    const TABLE: &[(&str, &str, bool, bool, &str)] = &[
        ("sulph", "sulf", false, false, ""),
        ("anilinium", "benzenaminium", false, false, ""),
        ("o-toluidin", "2-methylanilin", false, false, ""),
        ("m-toluidin", "3-methylanilin", false, false, ""),
        ("p-toluidin", "4-methylanilin", false, false, ""),
        // `di-o-tolyl`, `2,2'-Di-ortho-tolyl` (倍数の後の o-/m-/p-)
        ("ortho-tolyl", "o-tolyl", false, false, ""),
        ("meta-tolyl", "m-tolyl", false, false, ""),
        ("para-tolyl", "p-tolyl", false, false, ""),
        ("di-o-tolyl", "bis(2-methylphenyl)", false, false, ""),
        ("tri-o-tolyl", "tris(2-methylphenyl)", false, false, ""),
        ("di-m-tolyl", "bis(3-methylphenyl)", false, false, ""),
        ("tri-m-tolyl", "tris(3-methylphenyl)", false, false, ""),
        ("di-p-tolyl", "bis(4-methylphenyl)", false, false, ""),
        ("tri-p-tolyl", "tris(4-methylphenyl)", false, false, ""),
        // `2-p-phenetidino` (ロカントの後の基)
        ("-o-phenetidino", "-(2-ethoxyanilino)", false, false, ""),
        ("-m-phenetidino", "-(3-ethoxyanilino)", false, false, ""),
        ("-p-phenetidino", "-(4-ethoxyanilino)", false, false, ""),
        ("o-phenetidin", "2-ethoxyanilin", false, false, ""),
        ("m-phenetidin", "3-ethoxyanilin", false, false, ""),
        ("p-phenetidin", "4-ethoxyanilin", false, false, ""),
        // norbornane = bicyclo[2.2.1]heptane (CAS は 5-ene の番号)
        ("5-norbornen-2-yl", "bicyclo[2.2.1]hept-5-en-2-yl", false, false, ""),
        ("5-norbornene", "bicyclo[2.2.1]hept-5-ene", false, false, ""),
        // ロカントのない norbornanol/norbornanone は 2 位 (exo/endo もこの位置のこと; norcamphor)
        ("norbornanol", "bicyclo[2.2.1]heptan-2-ol", false, true, ""),
        ("norbornanone", "bicyclo[2.2.1]heptan-2-one", false, true, ""),
        ("norbornylamine", "bicyclo[2.2.1]heptan-2-amine", false, true, ""),
        ("norborn-5-en", "bicyclo[2.2.1]hept-5-en", false, false, ""),
        ("norborn-2-en", "bicyclo[2.2.1]hept-2-en", false, false, ""),
        ("norbornene", "bicyclo[2.2.1]hept-2-ene", false, false, ""),
        ("norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene", false, false, ""),
        ("norbornan", "bicyclo[2.2.1]heptan", false, false, ""),
        ("norbornyl", "bicyclo[2.2.1]heptyl", false, false, ""),
        ("nitrous amide", "nitrousamide", false, false, ""),
        // D/L のヒドロキシ酸
        ("l-lactic", "(S)-lactic", false, true, ""),
        ("d-lactic", "(R)-lactic", false, true, ""),
        ("l-lactate", "(S)-lactate", false, true, ""),
        ("d-lactate", "(R)-lactate", false, true, ""),
        ("l-malic", "(S)-malic", false, true, ""),
        ("d-malic", "(R)-malic", false, true, ""),
        ("l-malate", "(S)-malate", false, true, ""),
        ("d-malate", "(R)-malate", false, true, ""),
        ("l-tartaric", "(2R,3R)-tartaric", false, true, ""),
        ("d-tartaric", "(2S,3S)-tartaric", false, true, ""),
        ("l-tartrate", "(2R,3R)-tartrate", false, true, ""),
        ("d-tartrate", "(2S,3S)-tartrate", false, true, ""),
        ("dl-lactic", "lactic", false, true, ""),
        ("dl-lactate", "lactate", false, true, ""),
        ("dl-malic", "malic", false, true, ""),
        ("dl-malate", "malate", false, true, ""),
        ("dl-tartaric", "tartaric", false, true, ""),
        ("dl-tartrate", "tartrate", false, true, ""),
        ("l-(+)-tartaric", "(2R,3R)-tartaric", false, true, ""),
        ("d-(-)-tartaric", "(2S,3S)-tartaric", false, true, ""),
        ("l-(-)-malic", "(S)-malic", false, true, ""),
        ("d-(+)-malic", "(R)-malic", false, true, ""),
        ("l-(+)-lactic", "(S)-lactic", false, true, ""),
        ("d-(-)-lactic", "(R)-lactic", false, true, ""),
        ("meso-tartaric", "(2R,3S)-tartaric", false, true, ""),
        ("meso-tartrate", "(2R,3S)-tartrate", false, true, ""),
        // 位置付きの旧名のケトン (`6-methoxy-1-tetralone`, `2,7-dibromo-9-fluorenone`)
        ("alpha-tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("beta-tetralone", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        ("1-tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("2-tetralone", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        // `5-methoxybenzoxazolone` = 1,3-benzoxazol-2(3H)-one (`benzimidazolone` は PubChem では 2H-...-2-one のまま)
        // 慣用の置換基名: 2-thenyl = thiophen-2-ylmethyl, o-anisyl = 2-methoxyphenyl,
        // 1-anthraquinonyl = 9,10-dioxoanthracen-1-yl, 2-bornyl = 1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl
        ("2-thenyl", "(thiophen-2-ylmethyl)", false, true, ""),
        ("3-thenyl", "thenyl3", false, true, ""),
        ("di-o-anisyl", "bis(2-methoxyphenyl)", false, false, ""),
        ("di-m-anisyl", "bis(3-methoxyphenyl)", false, false, ""),
        ("di-p-anisyl", "bis(4-methoxyphenyl)", false, false, ""),
        ("o-anisyl", "(2-methoxyphenyl)", false, false, ""),
        ("m-anisyl", "(3-methoxyphenyl)", false, false, ""),
        ("p-anisyl", "(4-methoxyphenyl)", false, false, ""),
        ("1-anthraquinonyl", "(9,10-dioxoanthracen-1-yl)", false, true, ""),
        ("2-anthraquinonyl", "(9,10-dioxoanthracen-2-yl)", false, true, ""),
        ("2-bornyl", "(1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl)", false, false, ""),
        (")carbamamido", ")carbamoylamino", false, false, ""),
        // `1-benzothiopyran` は語幹にロカントを含むので λ を付けられない: thiochromene で読む
        ("1lambda6-benzothiopyran", "1lambda6-thiochromen", false, false, ""),
        ("1lambda4-benzothiopyran", "1lambda4-thiochromen", false, false, ""),
        ("1lambda4-benzopyran", "1lambda4-chromen", false, false, ""),
        ("2lambda4-benzopyran", "2lambda4-isochromen", false, false, ""),
        ("2lambda6-benzothiopyran", "2lambda6-isothiochromen", false, false, ""),
        ("2lambda4-benzothiopyran", "2lambda4-isothiochromen", false, false, ""),
        ("dideutero", "dideuterio", false, false, ""),
        ("trideutero", "trideuterio", false, false, ""),
        ("3-sulfolene", "2,5-dihydrothiophene 1,1-dioxide", false, true, ""),
        ("2-sulfolene", "2,3-dihydrothiophene 1,1-dioxide", false, true, ""),
        // フラノシル (N-グリコシド、ヌクレオシドの糖): oxolan-2-yl
        ("2-deoxy-beta-d-ribofuranosyl", "[(2R,4S,5R)-4-hydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        ("beta-d-ribofuranosyl", "[(2R,3R,4S,5R)-3,4-dihydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        ("beta-d-arabinofuranosyl", "[(2R,3S,4S,5R)-3,4-dihydroxy-5-(hydroxymethyl)oxolan-2-yl]", false, false, ""),
        // 単糖のグリコシル基 (O-グリコシド): 系統名の oxan-2-yl と CIP 記述子
        ("beta-d-glucopyranosyloxy", "[(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-glucopyranosyl)", "((2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-glucopyranosyloxy", "[(2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-glucopyranosyl)", "((2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-galactopyranosyloxy", "[(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-galactopyranosyl)", "((2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-galactopyranosyloxy", "[(2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-galactopyranosyl)", "((2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("alpha-d-mannopyranosyloxy", "[(2R,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-mannopyranosyl)", "((2R,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-mannopyranosyloxy", "[(2S,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy", false, false, ""),
        ("(beta-d-mannopyranosyl)", "((2S,3S,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl)", false, false, ""),
        ("beta-d-xylopyranosyloxy", "[(2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl]oxy", false, false, ""),
        ("(beta-d-xylopyranosyl)", "((2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl)", false, false, ""),
        ("alpha-d-xylopyranosyloxy", "[(2R,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl]oxy", false, false, ""),
        ("(alpha-d-xylopyranosyl)", "((2R,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl)", false, false, ""),
        ("2(3h)-benzoxazolone", "benzoxazol-2(3H)-one", false, false, ""),
        ("2(3h)-benzothiazolone", "benzothiazol-2(3H)-one", false, false, ""),
        ("2-benzoxazolone", "benzoxazol-2(3H)-one", false, false, ""),
        ("2-benzothiazolone", "benzothiazol-2(3H)-one", false, false, ""),
        ("2-benzimidazolinone", "benzimidazol-2(3H)-one", false, false, ""),
        ("benzoxazolone", "benzoxazol-2(3H)-one", false, false, "-"),
        ("benzothiazolone", "benzothiazol-2(3H)-one", false, false, "-"),
        (")dithio]", ")disulfanyl]", false, false, ""),
        (")dithio)", ")disulfanyl)", false, false, ""),
        // `(S)-(+)-2-butanol`: 記述子の後の旋光の符号は構造に関係しない
        (")-(+)-", ")-", false, false, ""),
        (")-(-)-", ")-", false, false, ""),
        // BINOL `1,1'-bi-2-naphthol` = 1,1'-binaphthalene-2,2'-diol
        ("bi-2-naphthol", "binaphthalene-2,2'-diol", false, false, ""),
        ("bi-2-naphthalenol", "binaphthalene-2,2'-diol", false, false, ""),
        ("-alpha]pyrimidin", "-a]pyrimidin", false, false, ""),
        ("-alpha]pyridin", "-a]pyridin", false, false, ""),
        ("'']bipyridin", "']bipyridin", false, false, ""),
        ("o-cresyl", "2-methylphenyl", false, false, ""),
        ("m-cresyl", "3-methylphenyl", false, false, ""),
        ("p-cresyl", "4-methylphenyl", false, false, ""),
        // CAS `5-(3,3-dimethyl-1-triazeno)` = 3,3-dimethyltriazen-1-yl
        ("-1-triazeno", "triazen-1-yl", false, false, ""),
        ("(1-triazeno)", "(triazen-1-yl)", false, false, ""),
        ("triaz-1-en-1-yl", "triazen-1-yl", false, false, ""),
        ("nedi-yl", "nediyl", false, false, ""),
        // CAS `3-phenyl-2-triazenyl` = 3-phenyltriaz-2-en-1-yl (ロカント 2 は二重結合のもの)
        ("-2-triazenyl", "triaz-2-en-1-yl", false, false, ""),
        ("-1-triazenyl", "triazen-1-yl", false, false, ""),
        // 縮合接頭語の位置番号を括弧なしで書いたもの `6-chloro-1,2,4-triazolo[4,3-b]pyridazine`
        ("1,2,4-triazolo[", "[1,2,4]triazolo[", false, false, ""),
        ("1,2,3-triazolo[", "[1,2,3]triazolo[", false, false, ""),
        ("1,2,4-triazino[", "[1,2,4]triazino[", false, false, ""),
        ("1,3,4-thiadiazolo[", "[1,3,4]thiadiazolo[", false, false, ""),
        ("1,3,4-oxadiazolo[", "[1,3,4]oxadiazolo[", false, false, ""),
        ("1,4-dithiino[", "[1,4]dithiino[", false, false, ""),
        ("1,3-benzodioxolo[", "[1,3]benzodioxolo[", false, false, ""),
        ("1,3-dioxolo[", "[1,3]dioxolo[", false, false, ""),
        // 文字化けしたプライム `1,1 inverted exclamation mark-biphenyl` (¡ の文字名)
        (" inverted exclamation marka", "'", false, false, ""),
        (" inverted exclamation mark", "'", false, false, ""),
        ("4(1h)-quinolone", "quinolin-4(1H)-one", false, false, ""),
        ("2(1h)-quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("1(2h)-isoquinolone", "isoquinolin-1(2H)-one", false, false, ""),
        ("4-quinolone", "quinolin-4(1H)-one", false, false, ""),
        ("2-quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("9-fluorenone", "fluorenone", false, false, ""),
        ("9-xanthone", "xanthone", false, false, ""),
        ("9-anthrone", "anthrone", false, false, ""),
        ("9-acridone", "acridone", false, false, ""),
        ("9(10h)-acridone", "acridone", false, false, ""),
        ("carboxaldehyde", "carbaldehyde", false, false, ""),
        ("carboxamido", "carbonylamino", true, false, ""),
        ("sulfonamido", "sulfonylamino", true, false, ""),
        // PubChem `2-(3-methylbutanamido)`, `hex-5-ynamido`, `methanesulfinamido`: 系統名のアミドの amido は acyl + amino
        ("anamido", "anoylamino", true, false, ""),
        ("enamido", "enoylamino", true, false, ""),
        ("ynamido", "ynoylamino", true, false, ""),
        ("sulfinamido", "sulfinylamino", true, false, ""),
        // `sodium dimethyldithiocarbamate` = carbamodithioate (di + thio の置換接頭語ではない)
        ("dithiocarbamate", "carbamodithioate", false, false, ""),
        ("dithiocarbamic acid", "carbamodithioic acid", false, false, ""),
        // `butanebis(thioic S-acid)`, `S,S-dimethyl butanebis(thioate)`: 2 つの -C(=O)S-
        ("bis(aminium)", "diaminium", false, false, ""),
        ("tris(aminium)", "triaminium", false, false, ""),
        ("tetrakis(aminium)", "tetraaminium", false, false, ""),
        ("bis(imidamidium)", "diimidamidium", false, false, ""),
        ("tris(imidamidium)", "triimidamidium", false, false, ""),
        ("bis(carboximidamidium)", "dicarboximidamidium", false, false, ""),
        ("tris(carboximidamidium)", "tricarboximidamidium", false, false, ""),
        ("bis(amidium)", "diamidium", false, false, ""),
        ("tris(amidium)", "triamidium", false, false, ""),
        ("bis(carboxamidium)", "dicarboxamidium", false, false, ""),
        ("tris(carboxamidium)", "tricarboxamidium", false, false, ""),
        ("bis(iminium)", "diiminium", false, false, ""),
        ("bis(ylium)", "diylium", false, false, ""),
        ("tris(ylium)", "triylium", false, false, ""),
        ("tetrakis(ylium)", "tetraylium", false, false, ""),
        ("hexakis(ylium)", "hexaylium", false, false, ""),
        ("bis(thioic s-acid)", "dithioic s-acid", false, false, ""),
        ("bis(thioic o-acid)", "dithioic o-acid", false, false, ""),
        ("bis(thioate)", "dithioate", false, false, ""),
        ("bis(thioamide)", "dithioamide", false, false, ""),
        // `ethanolamine` は 2-アミノエタノール (ethan-1-ol-1-amine ではない)。N の置換 (`N-methylethanolamine`) が
        // 使えるようにアミンを母体にする
        ("triethanolamine", "tris(2-hydroxyethyl)amine", false, false, ""),
        ("diethanolamine", "bis(2-hydroxyethyl)amine", false, false, ""),
        ("isopropanolamine", "2-hydroxypropylamine", false, true, ""),
        ("ethanolamine", "2-hydroxyethylamine", false, false, ""),
        ("propanolamine", "3-hydroxypropylamine", false, false, ""),
        ("picolinamido", "picolinoylamino", false, false, ""),
        ("isonicotinamido", "isonicotinoylamino", false, false, ""),
        ("nicotinamido", "nicotinoylamino", false, false, ""),
        ("pivalamido", "pivaloylamino", false, false, ""),
        // `phenylglyoxylyl chloride` = 2-oxo-2-phenylacetyl chloride
        ("glyoxalyl chloride", "oxoacetyl chloride", false, false, ""),
        ("glyoxylyl chloride", "oxoacetyl chloride", false, false, ""),
        ("glyoxalyl", "glyoxylyl", false, false, ""),
        ("alpha-naphthol", "naphthalen-1-ol", false, false, ""),
        ("beta-naphthol", "naphthalen-2-ol", false, false, ""),
        ("xylyl", "dimethylphenyl", false, false, "ene"),
        ("o-xylene", "1,2-dimethylbenzene", false, true, ""),
        ("m-xylene", "1,3-dimethylbenzene", false, true, ""),
        ("p-xylene", "1,4-dimethylbenzene", false, true, ""),
        // テルペンの母体: `p-menthane` (= menthane), CAS の古い形 `2-pinene` (= pin-2-ene), `alpha-pinene`
        ("p-menth", "menth", false, false, ""),
        ("spirostane", "spirostan", false, false, ""),
        // 位置のない `cyclopentadienyl` は C5H5 (cyclopenta-2,4-dien-1-yl)
        ("cyclopentadienyl", "cyclopenta-2,4-dien-1-yl", false, false, ""),
        ("card-20(22)-enolide", "cardenolide", false, false, ""),
        ("bufa-20,22-dienolide", "bufadienolide", false, false, ""),
        ("furostane", "furostan", false, false, ""),
        // 括弧のない `S(+)-`, `R(-)-` (語頭)
        ("s(+)-", "(S)-", false, true, ""),
        ("s(-)-", "(S)-", false, true, ""),
        ("r(+)-", "(R)-", false, true, ""),
        ("r(-)-", "(R)-", false, true, ""),
        ("alpha-pinene", "pin-2-ene", false, false, ""),
        ("beta-pinene", "pin-2(10)-ene", false, false, ""),
        ("2(10)-pinene", "pin-2(10)-ene", false, false, ""),
        ("2-pinene", "pin-2-ene", false, false, ""),
        ("3-carene", "car-3-ene", false, false, ""),
        ("2-carene", "car-2-ene", false, false, ""),
        ("2-bornene", "born-2-ene", false, false, ""),
        ("siloxy", "silyloxy", true, false, ""),
        ("thien-", "thiophen-", false, false, ""),
        ("pyrrolidone", "pyrrolidinone", false, false, ""),
        ("naphthol", "naphthalenol", false, false, ""),
        // CAS の連結基 `hexamethylenebis(`, `oxydimethylene`
        // (長いものを先に: `tetradecamethylenedi` を decamethylenedi と読まない)
        ("undecamethylenebis", "undecane-1,11-diylbis", false, false, ""),
        ("undecamethylenedi", "undecane-1,11-diyldi", false, false, ""),
        ("tridecamethylenebis", "tridecane-1,13-diylbis", false, false, ""),
        ("tridecamethylenedi", "tridecane-1,13-diyldi", false, false, ""),
        ("tetradecamethylenebis", "tetradecane-1,14-diylbis", false, false, ""),
        ("tetradecamethylenedi", "tetradecane-1,14-diyldi", false, false, ""),
        ("pentadecamethylenebis", "pentadecane-1,15-diylbis", false, false, ""),
        ("pentadecamethylenedi", "pentadecane-1,15-diyldi", false, false, ""),
        ("hexadecamethylenebis", "hexadecane-1,16-diylbis", false, false, ""),
        ("hexadecamethylenedi", "hexadecane-1,16-diyldi", false, false, ""),
        ("heptadecamethylenebis", "heptadecane-1,17-diylbis", false, false, ""),
        ("heptadecamethylenedi", "heptadecane-1,17-diyldi", false, false, ""),
        ("octadecamethylenebis", "octadecane-1,18-diylbis", false, false, ""),
        ("octadecamethylenedi", "octadecane-1,18-diyldi", false, false, ""),
        ("nonadecamethylenebis", "nonadecane-1,19-diylbis", false, false, ""),
        ("nonadecamethylenedi", "nonadecane-1,19-diyldi", false, false, ""),
        ("eicosamethylenebis", "icosane-1,20-diylbis", false, false, ""),
        ("eicosamethylenedi", "icosane-1,20-diyldi", false, false, ""),
        ("icosamethylenebis", "icosane-1,20-diylbis", false, false, ""),
        ("icosamethylenedi", "icosane-1,20-diyldi", false, false, ""),
        ("trimethylenebis", "propane-1,3-diylbis", false, false, ""),
        ("trimethylenedi", "propane-1,3-diyldi", false, false, ""),
        ("tetramethylenebis", "butane-1,4-diylbis", false, false, ""),
        ("tetramethylenedi", "butane-1,4-diyldi", false, false, ""),
        ("pentamethylenebis", "pentane-1,5-diylbis", false, false, ""),
        ("pentamethylenedi", "pentane-1,5-diyldi", false, false, ""),
        ("hexamethylenebis", "hexane-1,6-diylbis", false, false, ""),
        ("hexamethylenedi", "hexane-1,6-diyldi", false, false, ""),
        ("heptamethylenebis", "heptane-1,7-diylbis", false, false, ""),
        ("heptamethylenedi", "heptane-1,7-diyldi", false, false, ""),
        ("octamethylenebis", "octane-1,8-diylbis", false, false, ""),
        ("octamethylenedi", "octane-1,8-diyldi", false, false, ""),
        ("nonamethylenebis", "nonane-1,9-diylbis", false, false, ""),
        ("nonamethylenedi", "nonane-1,9-diyldi", false, false, ""),
        ("decamethylenebis", "decane-1,10-diylbis", false, false, ""),
        ("decamethylenedi", "decane-1,10-diyldi", false, false, ""),
        ("dodecamethylenebis", "dodecane-1,12-diylbis", false, false, ""),
        ("dodecamethylenedi", "dodecane-1,12-diyldi", false, false, ""),
        // 単独の `2-hydroxytrimethylene`, `oxy(2-hydroxytrimethylene)` も
        ("trimethylene glycol", "propane-1,3-diol", false, false, ""),
        ("tetramethylene glycol", "butane-1,4-diol", false, false, ""),
        ("hexamethylene glycol", "hexane-1,6-diol", false, false, ""),
        ("eicosamethylene", "icosane-1,20-diyl", false, false, "di"),
        ("icosamethylene", "icosane-1,20-diyl", false, false, "di"),
        ("nonadecamethylene", "nonadecane-1,19-diyl", false, false, "di"),
        ("octadecamethylene", "octadecane-1,18-diyl", false, false, "di"),
        ("heptadecamethylene", "heptadecane-1,17-diyl", false, false, "di"),
        ("hexadecamethylene", "hexadecane-1,16-diyl", false, false, "di"),
        ("pentadecamethylene", "pentadecane-1,15-diyl", false, false, "di"),
        ("tetradecamethylene", "tetradecane-1,14-diyl", false, false, "di"),
        ("tridecamethylene", "tridecane-1,13-diyl", false, false, "di"),
        ("dodecamethylene", "dodecane-1,12-diyl", false, false, "di"),
        ("undecamethylene", "undecane-1,11-diyl", false, false, "di"),
        ("decamethylene", "decane-1,10-diyl", false, false, "di"),
        ("nonamethylene", "nonane-1,9-diyl", false, false, "di"),
        ("octamethylene", "octane-1,8-diyl", false, false, "di"),
        ("heptamethylene", "heptane-1,7-diyl", false, false, "di"),
        ("hexamethylene", "hexane-1,6-diyl", false, false, "di"),
        ("pentamethylene", "pentane-1,5-diyl", false, false, "di"),
        ("tetramethylene", "butane-1,4-diyl", false, false, "di"),
        ("trimethylene", "propane-1,3-diyl", false, false, "di"),
        // CAS の三価・二価のつなぎの基
        // `(ethane-1,2-diyldinitrilo)tetraacetic acid`, `(ethylenedinitrilo)tetra…`
        ("diyldinitrilo", "diylbis(azanetriyl)", false, false, ""),
        ("ylenedinitrilo", "ylenebis(azanetriyl)", false, false, ""),
        ("nitrilotris", "azanetriyltris", false, false, ""),
        ("nitrilotri", "azanetriyltri", false, false, ""),
        ("phosphinidynetris", "phosphanetriyltris", false, false, ""),
        // 乗法の `2,2'-azobis(2-methylpropanenitrile)`, `4,4'-azodibenzoic acid` だけ (azo は単独では読まない)
        ("'-azobis", "'-diazene-1,2-diylbis", false, false, ""),
        ("'-azodi", "'-diazene-1,2-diyldi", false, false, ""),
        ("azobis", "diazene-1,2-diylbis", false, true, ""),
        // CAS の付加塩 `Benzamidine, m-chloro-, mononitrate` (塩基 + HNO3)
        ("mononitrate", "nitric acid", false, true, ""),
        ("monoxime", "oxime", false, true, ""),
        // `acetamidoxime`, `benzamidoxime` = amide oxime (N'-hydroxy...imidamide)
        ("amidoxime", "amide oxime", false, false, ""),
        ("monooxime", "oxime", false, true, ""),
        // CAS `2,2'-(phenylphosphinylidene)bis-` = P(=O) で 2 つをつなぐ
        ("phosphinylidene)bis", "phosphoryl)bis", false, false, ""),
        ("phosphinylidenebis", "phosphorylbis", false, false, ""),
        ("phosphinylidene)di", "phosphoryl)di", false, false, ""),
        ("phosphinidene)bis", "phosphanediyl)bis", false, false, ""),
        ("phosphinidenebis", "phosphanediylbis", false, false, ""),
        ("phosphinidene)di", "phosphanediyl)di", false, false, ""),
        ("methylidynetris", "methanetriyltris", false, false, ""),
        ("silylidynetris", "silanetriyltris", false, false, ""),
        ("(2-butynylene)", "(but-2-yne-1,4-diyl)", false, false, ""),
        ("(2-butenylene)", "(but-2-ene-1,4-diyl)", false, false, ""),
        ("2-butynylene", "but-2-yne-1,4-diyl", false, false, ""),
        ("2-butenylene", "but-2-ene-1,4-diyl", false, false, ""),
        ("oxydimethylene", "oxybis(methylene)", false, false, ""),
        ("oxydiethylene", "oxybis(ethylene)", false, false, ""),
        ("thiodimethylene", "thiobis(methylene)", false, false, ""),
        ("thiodiethylene", "thiobis(ethylene)", false, false, ""),
        ("iminodimethylene", "iminobis(methylene)", false, false, ""),
        ("iminodiethylene", "iminobis(ethylene)", false, false, ""),
        // `1,1'-bi(cyclohexyl)` → 1,1'-bi(cyclohexane)
        ("bi(cyclopropyl)", "bi(cyclopropane)", false, false, ""),
        ("bi(cyclobutyl)", "bi(cyclobutane)", false, false, ""),
        ("bi(cyclopentyl)", "bi(cyclopentane)", false, false, ""),
        ("bi(cyclohexyl)", "bi(cyclohexane)", false, false, ""),
        ("bi(cycloheptyl)", "bi(cycloheptane)", false, false, ""),
        ("bi(cyclooctyl)", "bi(cyclooctane)", false, false, ""),
        // PubChem の `1,1-dioxo-1lambda-thiolan-3-yl` (λ の数字が抜けている): スルホンの λ6
        ("1lambda-thi", "1lambda6-thi", false, false, ""),
        // PubChem の `...;molecular hydrogen` = H2
        ("molecular hydrogen", "dihydrogen", false, true, ""),
        ("trifluoroacetic acid salt", "trifluoroacetate", false, true, ""),
        ("hydrochloride salt", "hydrochloride", false, true, ""),
        // `2-furoic acid`, `2-thenoyl`: 慣用の酸を CAS の carboxylic 形に開く
        ("furoic acid", "furancarboxylic acid", false, false, ""),
        ("furoic anhydride", "furancarboxylic anhydride", false, false, ""),
        ("furoate", "furancarboxylate", false, false, ""),
        ("furoyl", "furancarbonyl", false, false, ""),
        ("thenoic acid", "thiophenecarboxylic acid", false, false, ""),
        ("thenoate", "thiophenecarboxylate", false, false, ""),
        ("thenoyl", "thiophenecarbonyl", false, false, ""),
        // リンの酸の酸塩化物 (CAS): `ethylphosphonic dichloride`, `diethylphosphinic chloride`
        ("phosphinic chloride", "phosphinoyl chloride", false, false, ""),
        ("phosphinothioic chloride", "phosphinothioyl chloride", false, false, ""),
        ("phosphinothioic bromide", "phosphinothioyl bromide", false, false, ""),
        ("phosphinoselenoic chloride", "phosphinoselenoyl chloride", false, false, ""),
        ("phosphonic dichloride", "phosphoryl dichloride", false, false, ""),
        ("phosphonic difluoride", "phosphoryl difluoride", false, false, ""),
        ("phosphonic dibromide", "phosphoryl dibromide", false, false, ""),
        ("phosphinic fluoride", "phosphinoyl fluoride", false, false, ""),
        ("phosphinic bromide", "phosphinoyl bromide", false, false, ""),
        ("phosphonothioic difluoride", "phosphorothioyl difluoride", false, false, ""),
        ("benzenecarbonothioyl", "benzenecarbothioyl", false, false, ""),
        ("phosphonothioic dichloride", "phosphorothioyl dichloride", false, false, ""),
        ("carbamimidic chloride", "carbamimidoyl chloride", false, false, ""),
        // 硫化カルボニル O=C=S
        ("carbonyl sulfide", "oxomethanethione", false, true, ""),
        // CAS の `phosphinyl` は H2P(=O)- (phosphinoyl)。PH2- は phosphanyl/phosphino
        ("phosphinyl", "phosphinoyl", false, false, "idene"),
        // `toluene-4-sulfonyl` (トルエンの番号でメチルが 1): 置換基のない toluene だけ (語頭)
        ("toluene-4-sulfon", "4-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-3-sulfon", "3-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-2-sulfon", "2-methylbenzene-1-sulfon", false, true, ""),
        ("toluene-4-sulfin", "4-methylbenzene-1-sulfin", false, true, ""),
        // `1-naphthoic acid`, `2-naphthamide`: CAS の naphthalenecarboxylic 形に開く
        // `1,8-naphthalic anhydride` は環状。PubChem: `4-aminonaphthalic anhydride` は 4-amino-1-naphthoic 酸の (非環状の) 無水物
        ("1,8-naphthalic", "naphthalene-1,8-dicarboxylic", false, true, ""),
        ("naphthalic", "naphthalene-1-carboxylic", false, false, ""),
        ("isovanillic", "3-hydroxy-4-methoxybenzoic", false, false, ""),
        ("vanillic", "4-hydroxy-3-methoxybenzoic", false, false, ""),
        ("isovanillate", "3-hydroxy-4-methoxybenzoate", false, false, ""),
        ("vanillate", "4-hydroxy-3-methoxybenzoate", false, false, ""),
        ("o-vanillin", "2-hydroxy-3-methoxybenzaldehyde", false, true, ""),
        ("isovanillin", "3-hydroxy-4-methoxybenzaldehyde", false, false, ""),
        ("vanillin", "4-hydroxy-3-methoxybenzaldehyde", false, false, ""),
        ("naphthoic", "naphthalenecarboxylic", false, false, ""),
        ("naphthoate", "naphthalenecarboxylate", false, false, ""),
        ("naphthoyl", "naphthalenecarbonyl", false, false, ""),
        ("naphthamido", "naphthalenecarbonylamino", false, false, ""),
        ("naphthamide", "naphthalenecarboxamide", false, false, ""),
        ("naphthonitrile", "naphthalenecarbonitrile", false, false, ""),
        ("naphthaldehyde", "naphthalenecarbaldehyde", false, false, ""),
        // 保持名 (置換接頭語が付くもの)
        ("9,10-anthraquinone", "anthracene-9,10-dione", false, false, ""),
        ("anthraquinone", "anthracene-9,10-dione", false, false, ""),
        ("1,4-naphthoquinone", "naphthalene-1,4-dione", false, false, ""),
        ("1,2-naphthoquinone", "naphthalene-1,2-dione", false, false, ""),
        ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("p-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("[1,2]benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("[1,4]benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("1,2-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("o-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("uracil", "pyrimidine-2,4(1H,3H)-dione", false, false, ""),
        ("thymine", "5-methylpyrimidine-2,4(1H,3H)-dione", false, false, ""),
        ("cytosine", "4-aminopyrimidin-2(1H)-one", false, false, ""),
        ("furfural", "furan-2-carbaldehyde", false, false, ""),
        ("naphthalimide", "1H-benzo[de]isoquinoline-1,3(2H)-dione", false, false, ""),
        ("caprolactam", "azepan-2-one", false, false, ""),
        ("phthalimido", "(1,3-dioxoisoindol-2-yl)", false, false, ""),
        ("phthalimide", "isoindole-1,3-dione", false, false, ""),
        ("mesitylene", "1,3,5-trimethylbenzene", false, true, ""),
        ("cresol", "methylphenol", false, false, ""),
        ("aldoxime", "aldehyde oxime", false, false, ""),
        ("benzooxazol", "benzoxazol", false, false, ""),
        ("ylazo)", "yldiazenyl)", false, false, ""),
        ("ylazo]", "yldiazenyl]", false, false, ""),
        ("ylazo-", "yldiazenyl-", false, false, ""),
    (")azo)", ")diazenyl)", false, false, ""),
    ("carbamic chloride", "carbamoyl chloride", false, false, ""),
    ("allene", "propadiene", true, false, ""),
    ("thiophenoxide", "benzenethiolate", false, false, ""),
    ("tert.-", "tert-", false, false, ""),
    ("sec.-", "sec-", false, false, ""),
    ("tert.", "tert-", false, false, ""),
    ("ditosylate", "bis(4-methylbenzenesulfonate)", false, false, ""),
    ("monohydriodide", "hydroiodide", false, false, ""),
    ("hydriodide", "hydroiodide", false, false, ""),
    ("tertbutyl", "tert-butyl", false, false, ""),
    ("tosylate", "4-methylbenzenesulfonate", false, false, ""),
    ("triflate", "trifluoromethanesulfonate", false, false, ""),
    ("bisulfate", "hydrogen sulfate", false, false, ""),
    ("valproate", "2-propylpentanoate", false, false, ""),
    // 慣用名の陰イオン (塩の語) など
    ("maleate", "(2Z)-but-2-enedioate", false, true, ""),
    ("fumarate", "(2E)-but-2-enedioate", false, true, ""),
    ("caffeate", "(2E)-3-(3,4-dihydroxyphenyl)prop-2-enoate", false, true, ""),
    ("ferulate", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoate", false, true, ""),
    ("citrate", "2-hydroxypropane-1,2,3-tricarboxylate", false, true, ""),
    ("stearate", "octadecanoate", false, true, ""),
    ("palmitate", "hexadecanoate", false, true, ""),
    ("laurate", "dodecanoate", false, true, ""),
    ("myristate", "tetradecanoate", false, true, ""),
        // 脂肪酸の慣用名 (酸・塩/エステル・アシル基・無水物)
        ("gamma-linolenic acid", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoic acid", false, false, ""),
        ("gamma-linolenic anhydride", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoic anhydride", false, false, ""),
        ("gamma-linolenate", "(6Z,9Z,12Z)-octadeca-6,9,12-trienoate", false, false, ""),
        ("gamma-linolenoyl", "((6Z,9Z,12Z)-octadeca-6,9,12-trienoyl)", false, false, ""),
        ("alpha-linolenic acid", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", false, false, ""),
        ("alpha-linolenic anhydride", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic anhydride", false, false, ""),
        ("alpha-linolenate", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoate", false, false, ""),
        ("alpha-linolenoyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trienoyl)", false, false, ""),
        ("linolenic acid", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic acid", false, false, ""),
        ("linolenic anhydride", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoic anhydride", false, false, ""),
        ("linolenate", "(9Z,12Z,15Z)-octadeca-9,12,15-trienoate", false, false, ""),
        ("linolenoyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trienoyl)", false, false, ""),
        ("linoleic acid", "(9Z,12Z)-octadeca-9,12-dienoic acid", false, false, ""),
        ("linoleic anhydride", "(9Z,12Z)-octadeca-9,12-dienoic anhydride", false, false, ""),
        ("linoleate", "(9Z,12Z)-octadeca-9,12-dienoate", false, false, ""),
        ("linoleoyl", "((9Z,12Z)-octadeca-9,12-dienoyl)", false, false, ""),
        ("arachidonic acid", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoic acid", false, false, ""),
        ("arachidonic anhydride", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoic anhydride", false, false, ""),
        ("arachidonate", "(5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoate", false, false, ""),
        ("arachidonoyl", "((5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoyl)", false, false, ""),
        ("erucic acid", "(13Z)-docos-13-enoic acid", false, false, ""),
        ("erucic anhydride", "(13Z)-docos-13-enoic anhydride", false, false, ""),
        ("erucate", "(13Z)-docos-13-enoate", false, false, ""),
        ("erucoyl", "((13Z)-docos-13-enoyl)", false, false, ""),
        ("elaidic acid", "(9E)-octadec-9-enoic acid", false, false, ""),
        ("elaidic anhydride", "(9E)-octadec-9-enoic anhydride", false, false, ""),
        ("elaidate", "(9E)-octadec-9-enoate", false, false, ""),
        ("elaidoyl", "((9E)-octadec-9-enoyl)", false, false, ""),
        ("palmitoleic acid", "(9Z)-hexadec-9-enoic acid", false, false, ""),
        ("palmitoleic anhydride", "(9Z)-hexadec-9-enoic anhydride", false, false, ""),
        ("palmitoleate", "(9Z)-hexadec-9-enoate", false, false, ""),
        ("palmitoleoyl", "((9Z)-hexadec-9-enoyl)", false, false, ""),
        ("nervonic acid", "(15Z)-tetracos-15-enoic acid", false, false, ""),
        ("nervonic anhydride", "(15Z)-tetracos-15-enoic anhydride", false, false, ""),
        ("nervonate", "(15Z)-tetracos-15-enoate", false, false, ""),
        ("nervonoyl", "((15Z)-tetracos-15-enoyl)", false, false, ""),
        ("ricinoleic acid", "(9Z,12R)-12-hydroxyoctadec-9-enoic acid", false, false, ""),
        ("ricinoleic anhydride", "(9Z,12R)-12-hydroxyoctadec-9-enoic anhydride", false, false, ""),
        ("ricinoleate", "(9Z,12R)-12-hydroxyoctadec-9-enoate", false, false, ""),
        ("ricinoleoyl", "((9Z,12R)-12-hydroxyoctadec-9-enoyl)", false, false, ""),
        ("margaric acid", "heptadecanoic acid", false, false, ""),
        ("margaric anhydride", "heptadecanoic anhydride", false, false, ""),
        ("margarate", "heptadecanoate", false, false, ""),
        ("margaroyl", "(heptadecanoyl)", false, false, ""),
        ("capric acid", "decanoic acid", false, false, ""),
        ("capric anhydride", "decanoic anhydride", false, false, ""),
        ("caprylic acid", "octanoic acid", false, false, ""),
        ("caprylic anhydride", "octanoic anhydride", false, false, ""),
        ("caproic acid", "hexanoic acid", false, false, ""),
        ("caproic anhydride", "hexanoic anhydride", false, false, ""),
        ("caprate", "decanoate", false, false, ""),
        ("caprylate", "octanoate", false, false, ""),
        ("caproate", "hexanoate", false, false, ""),
        ("erucyl", "((13Z)-docos-13-en-1-yl)", false, false, ""),
        ("erucamide", "(13Z)-docos-13-enamide", false, false, ""),
        ("glyoxylic acid", "oxoacetic acid", false, false, ""),
        ("glyoxylate", "oxoacetate", false, false, ""),
        ("phenylglyoxal", "oxo(phenyl)acetaldehyde", false, false, ""),
        ("glyoxal", "ethanedial", false, true, "i"),
        ("oleate", "(9Z)-octadec-9-enoate", false, true, ""),
    ("mesylate", "methanesulfonate", false, true, ""),
    ("besylate", "benzenesulfonate", false, true, ""),
    ("p-toluenesulfon", "4-methylbenzenesulfon", false, false, ""),
    ("aminoiminomethyl", "carbamimidoyl", false, false, ""),
    ("1,2-xylene", "1,2-dimethylbenzene", false, true, ""),
    ("1,3-xylene", "1,3-dimethylbenzene", false, true, ""),
    ("1,4-xylene", "1,4-dimethylbenzene", false, true, ""),
    ("1,4-benzodioxan-", "2,3-dihydro-1,4-benzodioxin-", false, false, ""),
    ("valproic acid", "2-propylpentanoic acid", false, false, ""),
    ("tfa salt", "trifluoroacetate", false, false, ""),
    // PubChem の電荷を書いた元素名の陰イオン `bis(oxygen(2-))`, `sulfur(2-)`
    ("bis(oxygen(2-))", "dioxide", false, true, ""),
    ("tris(oxygen(2-))", "trioxide", false, true, ""),
    ("tetrakis(oxygen(2-))", "tetraoxide", false, true, ""),
    ("oxygen(2-)", "oxide", false, true, ""),
    ("sulfur(2-)", "sulfide", false, true, ""),
    ("fluorine(1-)", "fluoride", false, true, ""),
    ("chlorine(1-)", "chloride", false, true, ""),
    ("bromine(1-)", "bromide", false, true, ""),
    ("iodine(1-)", "iodide", false, true, ""),
    ("[1,1-biphenyl]", "[1,1'-biphenyl]", false, false, ""),
    ("(1,1-biphenyl)", "(1,1'-biphenyl)", false, false, ""),
    ("thiophenolate", "benzenethiolate", false, false, ""),
    // `1-phenyl-1H-1lambda5-phosphindol-1-one`: phosphindole = benzo[b]phosphole (indole と同じ番号)
    ("benzo[b]phosphindol", "dibenzo[b,d]phosphol", false, false, ""),
    ("isophosphindol", "benzo[c]phosphol", false, false, ""),
    ("phosphindol", "benzo[b]phosphol", false, false, "iso"),
    (")azo]", ")diazenyl]", false, false, ""),
    ("]azo]", "]diazenyl]", false, false, ""),
    ("]azo)", "]diazenyl)", false, false, ""),
    ("]azo}", "]diazenyl}", false, false, ""),
    (")azo}", ")diazenyl}", false, false, ""),
        ("benzofurazan", "2,1,3-benzoxadiazole", false, true, ""),
        // `4-nitrobenzofurazan`
        ("benzofurazan", "-2,1,3-benzoxadiazole", true, false, ""),
        // `N-(4-phenyl-3-furazanyl)`
        ("3-furazanyl", "1,2,5-oxadiazol-3-yl", false, false, ""),
        ("4-furazanyl", "1,2,5-oxadiazol-4-yl", false, false, ""),
        ("furazanyl", "1,2,5-oxadiazolyl", false, false, ""),
        // CAS 旧名の略記・綴り
        ("carbamyl", "carbamoyl", false, false, ""),
        ("oicacid", "oic acid", false, false, ""),
        // ChemDiv 風: `2-(phenylazamethylene)` = 2-(phenylimino) (=N-R)、`(...ylidene)azamethyl` = (...ylidene)amino
        ("azamethylene", "imino", true, false, ""),
        ("ylidene]azamethyl", "ylidene]amino", true, false, ""),
        ("ylidene)azamethyl", "ylidene)amino", true, false, ""),
        ("ylidene}azamethyl", "ylidene}amino", true, false, ""),
        // ChemDiv 風の縮合名 `2H-benzo[3,4-d]1,3-dioxolen-5-yl` = 2H-1,3-benzodioxol-5-yl, `2-oxobenzo[d]azolin-3-ylidene` = 2-oxoindolin-3-ylidene
        ("benzo[3,4-d]1,3-dioxolen", "1,3-benzodioxol", false, false, ""),
        ("benzo[3,4-d]1,3-dioxolan", "1,3-benzodioxol", false, false, ""),
        ("benzo[d]1,3-dioxolen", "1,3-benzodioxol", false, false, ""),
        ("benzo[d]1,3-dioxolan", "1,3-benzodioxol", false, false, ""),
        ("benzo[d]azolin", "indolin", false, false, ""),
        // CAS/慣用のピリリウム陽イオン: `1-Benzopyrylium, 2-phenyl-` (= chromenylium, O+ が 1 位), `flavylium`,
        // `xanthylium` (9 位の炭素陽イオン = 10 位の oxonium の共鳴形)
        ("1-benzopyrylium", "chromenylium", false, false, ""),
        ("2-benzopyrylium", "isochromenylium", false, false, ""),
        ("benzopyrylium", "chromenylium", false, false, ""),
        ("flavylium", "2-phenylchromenylium", false, false, ""),
        ("xanthylium", "xanthen-10-ium", false, false, ""),
        // コリンのエステル: `succinylcholine` はコリン 2 つ (suxamethonium)、`phosphocholine` は O-ホスホノ
        ("succinylcholine", "succinyldicholine", false, true, ""),
        ("succinylbischoline", "succinyldicholine", false, true, ""),
        ("phosphorylcholine", "phosphonocholine", false, true, ""),
        ("phosphocholine", "phosphonocholine", false, true, ""),
        // ペプチドの `L-alpha-aspartyl` = `L-aspartyl` (OPSIN と同じ)
        ("alpha-aspartyl", "aspartyl", false, false, ""),
        ("alpha-glutamyl", "glutamyl", false, false, ""),
        ("α-aspartyl", "aspartyl", false, false, ""),
        ("α-glutamyl", "glutamyl", false, false, ""),
        // CAS の古い丸括弧 `(1)benzothieno(2,3-d)pyrimidine`
        ("(1)benzo", "[1]benzo", true, false, ""),
        ("(2)benzo", "[2]benzo", true, false, ""),
        // PubChem の `2-(benzothiazol-2-ylamino)-2-azavinyl` (-CH=N-), `1-azavinyl` (-N=CH-)
        ("2-azavinyl", "azavinyl", true, false, ""),
        ("1-azavinyl", "azavinyl1", true, false, ""),
        // `3-thioisocyanato-5-(trifluoromethyl)phenoxy` (PubChem, OPSIN): isothiocyanato (-N=C=S)
        ("thioisocyanato", "isothiocyanato", true, false, ""),
        ("pyrimid-2-yl", "pyrimidin-2-yl", false, false, ""),
        ("pyrimid-4-yl", "pyrimidin-4-yl", false, false, ""),
        ("pyrimid-5-yl", "pyrimidin-5-yl", false, false, ""),
        ("1yl", "1-yl", true, false, ""),
        ("2yl", "2-yl", true, false, ""),
        ("3yl", "3-yl", true, false, ""),
        ("4yl", "4-yl", true, false, ""),
        ("5yl", "5-yl", true, false, ""),
        // 業者の書き方 `tert-butyl-dimethyl-silanyloxy`, `biphenyl-4'-oxy`
        ("tert-butyl-dimethyl-silanyl", "(tert-butyldimethylsilyl)", false, false, ""),
        ("tert-butyl-diphenyl-silanyl", "(tert-butyldiphenylsilyl)", false, false, ""),
        ("triisopropyl-silanyl", "(triisopropylsilyl)", false, false, ""),
        ("trimethyl-silanyl", "(trimethylsilyl)", false, false, ""),
        ("biphenyl-4'-oxy", "biphenyl-4'-yloxy", false, false, ""),
        ("biphenyl-4-oxy", "biphenyl-4-yloxy", false, false, ""),
        ("biphenyl-3-oxy", "biphenyl-3-yloxy", false, false, ""),
        ("biphenyl-2-oxy", "biphenyl-2-yloxy", false, false, ""),
        ("-deutero", "-deuterio", false, false, ""),
        ("morpholyl", "morpholinyl", false, false, ""),
        ("methylsulfonamide", "methanesulfonamide", false, false, ""),
        ("acetamidine", "ethanimidamide", false, false, ""),
        ("acetamino", "acetamido", false, false, ""),
        ("arachidic acid", "icosanoic acid", false, false, ""),
        ("methoxylphenyl", "methoxyphenyl", false, false, ""),
        // `a-methylbenzyl`, `Phenethylamine, a-(bromomethyl)-`: 語頭の a- は alpha
        ("a,a,a-", "alpha,alpha,alpha-", false, true, ""),
        ("a,a-", "alpha,alpha-", false, true, ""),
        ("a-", "alpha-", false, true, ""),
        // `N-methylphosphoric triamide`: 接頭語の付いた 2 語の母体は 1 語に
        ("thiophosphoric triamide", "phosphorothioic-triamide", false, false, ""),
        ("phosphoric triamide", "phosphoramide", true, false, ""),
        ("phosphonic diamide", "phosphonic-diamide", false, false, ""),
        ("phosphorous triamide", "phosphorous-triamide", false, false, ""),
        ("sulfuric diamide", "sulfuric-diamide", false, false, ""),
        ("-2-imidodicarbonic diamide", "imidodicarbonic-diamide", false, false, ""),
        ("2-imidodicarbonic diamide", "imidodicarbonic-diamide", false, false, ""),
        ("sulfurous diamide", "sulfurous-diamide", false, false, ""),
        ("phosphonous diamide", "phosphonous-diamide", false, false, ""),
        ("phosphinous amide", "phosphinous-amide", false, false, ""),
        ("phosphonous dichloride", "phosphonous-dichloride", false, false, ""),
        ("phosphinous chloride", "phosphinous-chloride", false, false, ""),
        ("phosphoramidous dichloride", "phosphoramidous-dichloride", false, false, ""),
        ("phosphorodiamidous chloride", "phosphorodiamidous-chloride", false, false, ""),
        ("phosphonous dibromide", "phosphonous-dibromide", false, false, ""),
        ("phosphinous bromide", "phosphinous-bromide", false, false, ""),
        ("phosphoramidous dibromide", "phosphoramidous-dibromide", false, false, ""),
        ("phosphorodiamidous bromide", "phosphorodiamidous-bromide", false, false, ""),
        ("phosphonous difluoride", "phosphonous-difluoride", false, false, ""),
        ("phosphinous fluoride", "phosphinous-fluoride", false, false, ""),
        ("phosphoramidous difluoride", "phosphoramidous-difluoride", false, false, ""),
        ("phosphorodiamidous fluoride", "phosphorodiamidous-fluoride", false, false, ""),
        ("phosphonous diiodide", "phosphonous-diiodide", false, false, ""),
        ("phosphinous iodide", "phosphinous-iodide", false, false, ""),
        ("phosphoramidous diiodide", "phosphoramidous-diiodide", false, false, ""),
        ("phosphorodiamidous iodide", "phosphorodiamidous-iodide", false, false, ""),
        // `propane-1,3-diyl bis(dihydrogen phosphate)`
        ("yl bis(dihydrogen phosphate)", "yl didihydrogenphosphate", false, false, ""),
        ("ylene bis(dihydrogen phosphate)", "ylene didihydrogenphosphate", false, false, ""),
        ("yl tris(dihydrogen phosphate)", "yl tridihydrogenphosphate", false, false, ""),
        ("phosphinic amide", "phosphinic-amide", false, false, ""),
        // `1-triazene`, `triaz-1-ene` (CAS)
        ("-1-triazene", "triazene", false, false, ""),
        ("1-triazene", "triazene", false, true, ""),
        ("triaz-1-ene", "triazene", false, false, ""),
        // `2-oxocyclohexanepropiononitrile`
        ("propiononitrile", "propionitrile", false, false, ""),
        // `imidazole-2-carboxylicacid` (空白の抜け)
        ("carboxylicacid", "carboxylic acid", false, false, ""),
    ("sulfonicacid", "sulfonic acid", false, false, ""),
    ("phosphonicacid", "phosphonic acid", false, false, ""),
    ("sulfinicacid", "sulfinic acid", false, false, ""),
        ("bipyrid-", "bipyridin-", false, false, ""),
        ("spirobiindane", "spirobi[indane]", false, false, ""),
        ("-tertiary-butyl", "-tert-butyl", false, false, ""),
        ("tertiary-butyl", "tert-butyl", false, true, ""),
        // `imidazo[1,5-d]-as-triazin-4(3H)-one`
        ("]-as-triazin", "][1,2,4]triazin", false, false, ""),
        ("]-s-triazin", "][1,3,5]triazin", false, false, ""),
        // `Iron (III) Chloride`, `Lanthanum chloride, monohydrate`
        (" (i) ", "(i) ", true, false, ""),
        (" (ii) ", "(ii) ", true, false, ""),
        (" (iii) ", "(iii) ", true, false, ""),
        (" (iv) ", "(iv) ", true, false, ""),
        (" (v) ", "(v) ", true, false, ""),
        (" (vi) ", "(vi) ", true, false, ""),
        ("benzimidoyl", "benzenecarboximidoyl", false, false, ""),
        ("acetimidoyl", "ethanimidoyl", false, false, ""),
        ("hydrogensulfate", "hydrogen sulfate", false, false, ""),
        (")peroxide", ") peroxide", false, false, ""),
        ("benzonitrilium", "benzenecarbonitrilium", false, false, ""),
        ("camphor", "bornan-2-one", false, true, "s"),
        ("borneol", "bornan-2-ol", false, true, ""),
        ("o-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("1,2-benzoquinone", "cyclohexa-3,5-diene-1,2-dione", false, false, ""),
        ("p-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("benzoquinone", "cyclohexa-2,5-diene-1,4-dione", false, false, ""),
        ("azobenzol", "azobenzene", false, false, ""),
        ("styrol", "styrene", false, false, ""),
        ("isobenzothiophene", "2-benzothiophene", false, false, ""),
        // リグニンの単量体のアルコール (PubChem・OPSIN は E)
        ("coniferyl alcohol", "(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("sinapyl alcohol", "(E)-3-(4-hydroxy-3,5-dimethoxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("p-coumaryl alcohol", "(E)-3-(4-hydroxyphenyl)prop-2-en-1-ol", false, true, ""),
        ("coniferyl", "(E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-en-1-yl", false, true, ""),
        // `Cholesteryl-3-iodobenzyl ether`: ハイフンでつないだ 2 つ目の基は別の語
        ("cholesteryl-", "(3beta)-cholest-5-en-3-yl ", false, true, ""),
        ("3beta-cholesteryl", "(3beta)-cholest-5-en-3-yl", false, true, ""),
        ("cholesteryl", "(3beta)-cholest-5-en-3-yl", false, true, ""),
        // CAS の 2 価の基
        ("vinylene", "ethene-1,2-diyl", false, false, ""),
        ("silylene", "silanediyl", false, false, ""),
        ("cumenyl", "isopropylphenyl", false, false, ""),
        ("2-benzofuryl", "1-benzofuran-2-yl", false, false, ""),
        ("3-benzofuryl", "1-benzofuran-3-yl", false, false, ""),
        ("4-benzofuryl", "1-benzofuran-4-yl", false, false, ""),
        ("5-benzofuryl", "1-benzofuran-5-yl", false, false, ""),
        ("6-benzofuryl", "1-benzofuran-6-yl", false, false, ""),
        ("7-benzofuryl", "1-benzofuran-7-yl", false, false, ""),
        ("furazano[", "[1,2,5]oxadiazolo[", false, false, ""),
        // `2-butoxyethyl TMS ether`, `hydroxy tms ether`
        // 語頭の大文字のギリシャ文字 `Alpha-((diethylamino)methyl)phenethyl alcohol`
        ("alpha-", "alpha-", false, false, ""),
        ("alpha,alpha", "alpha,alpha", false, false, ""),
        ("beta-", "beta-", false, false, ""),
        ("gamma-", "gamma-", false, false, ""),
        ("omega-", "omega-", false, false, ""),
        ("quinazolyl", "quinazolinyl", false, false, ""),
        ("biphen-", "biphenyl-", false, false, ""),
        ("alpha)", "alpha)", false, false, ""),
        ("beta)", "beta)", false, false, ""),
        ("diselenobis", "diselanediylbis", false, false, ""),
        ("selenobis", "selanediylbis", false, false, ""),
        ("lambda*2*", "lambda2", false, false, ""),
        ("lambda*3*", "lambda3", false, false, ""),
        ("lambda*4*", "lambda4", false, false, ""),
        ("lambda*5*", "lambda5", false, false, ""),
        ("lambda*6*", "lambda6", false, false, ""),
        ("naphtyridin", "naphthyridin", false, false, ""),
        ("silanoxy", "silyloxy", false, false, ""),
        ("iso-propenyl", "isopropenyl", false, false, ""),
        ("thiodiglycolic acid", "2,2'-sulfanediyldiacetic acid", false, false, ""),
        ("thiodiglycolate", "2,2'-sulfanediyldiacetate", false, false, ""),
        ("diglycolic acid", "2,2'-oxydiacetic acid", false, false, ""),
        ("diglycolate", "2,2'-oxydiacetate", false, false, ""),
        ("ylideno)", "ylidene)", false, false, ""),
        ("phosphorothioic triamide", "phosphorothioic-triamide", false, false, ""),
        ("phosphoramidic dichloride", "phosphoramidic-dichloride", false, false, ""),
        ("phosphoramidic difluoride", "phosphoramidic-difluoride", false, false, ""),
        // NIST の `picolinyloxydimethylsilyl ether`: picolinyl は 3-ピリジルメチル (3-picolyl)
        ("picolinyloxy", "(pyridin-3-ylmethoxy)", false, false, ""),
        (", o-tert-butyldimethylsilyl ether", ", tert-butyldimethylsilyl ether", false, false, ""),
        (", o-trimethylsilyl ether", ", trimethylsilyl ether", false, false, ""),
        ("tetrabromobisphenol a", "3,3',5,5'-tetrabromobisphenol-a", false, false, ""),
        ("tetrachlorobisphenol a", "3,3',5,5'-tetrachlorobisphenol-a", false, false, ""),
        ("bisphenol af", "bisphenol-af", false, false, ""),
        ("bisphenol a", "bisphenol-a", false, false, ""),
        ("bisphenol f", "bisphenol-f", false, false, ""),
        ("bisphenol s", "bisphenol-s", false, false, ""),
        ("benzalacetophenone", "chalcone", false, false, ""),
        ("thianaphthene", "1-benzothiophene", false, false, ""),
        ("dibenzosuberane", "10,11-dihydro-5H-dibenzo[a,d][7]annulene", false, false, ""),
        ("dibenzosuberone", "10,11-dihydro-5H-dibenzo[a,d][7]annulen-5-one", false, false, ""),
        ("thexyl", "(2,3-dimethylbutan-2-yl)", false, false, ""),
        (" alcohol, tms derivative", " alcohol, trimethylsilyl ether", false, false, ""),
        (" alcohol, tbdms derivative", " alcohol, tert-butyldimethylsilyl ether", false, false, ""),
        (" tbdms ether", " tert-butyldimethylsilyl ether", false, false, ""),
        (", tbdms ether", ", tert-butyldimethylsilyl ether", false, false, ""),
        (" tbs ether", " tert-butyldimethylsilyl ether", false, false, ""),
        (" tms ether", " trimethylsilyl ether", false, false, ""),
        (" tms ester", " trimethylsilyl ester", false, false, ""),
        // チオアミドの保持名: `4-chlorothiobenzamide` を 4-(chlorothio)benzamide と読まない
        ("thioacetamide", "ethanethioamide", false, false, ""),
        ("thiobenzamide", "benzenecarbothioamide", false, false, ""),
        ("selenoacetamide", "ethaneselenoamide", false, false, ""),
        ("selenobenzamide", "benzenecarboselenoamide", false, false, ""),
        ("selenoformamide", "methaneselenoamide", false, false, ""),
        // 位置のない `chromenylium` (アントシアニジン) は 1-benzopyrylium (O+)
        ("isochromenylium", "isochromen-2-ylium", false, false, ""),
        ("chromenylium", "chromen-1-ylium", false, false, ""),
        // CAS の陽イオン接頭語 `(triethylammonio)`, `dimethylsulfonio`
        ("ammonio", "azaniumyl", false, false, ""),
        ("sulfonio", "sulfaniumyl", false, false, ""),
        ("phosphonio", "phosphaniumyl", false, false, ""),
        // CAS の陰イオン `, methylsulfate` (1 語)
        (" methylsulfate", " methyl sulfate", false, false, ""),
        (" ethylsulfate", " ethyl sulfate", false, false, ""),
        ("geraniol", "(2E)-3,7-dimethylocta-2,6-dien-1-ol", false, true, ""),
        ("nerol", "(2Z)-3,7-dimethylocta-2,6-dien-1-ol", false, true, "i"),
        (" 1,2-dicarboxylic", "-1,2-dicarboxylic", false, false, ""),
        (" 2,3-dicarboxylic", "-2,3-dicarboxylic", false, false, ""),
        (" 3,4-dicarboxylic", "-3,4-dicarboxylic", false, false, ""),
        // 縮合の基本成分の `piperazine` (`octahydro-1H-pyrido[1,2-a]piperazine`) は pyrazine (水素化は hydro で書いてある)
        ("-a]piperazin", "-a]pyrazin", false, false, ""),
        ("-b]piperazin", "-b]pyrazin", false, false, ""),
        ("pyrid-2-yl", "pyridin-2-yl", false, false, ""),
        ("pyrid-3-yl", "pyridin-3-yl", false, false, ""),
        ("pyrid-4-yl", "pyridin-4-yl", false, false, ""),
        ("]-as-triazine", "][1,2,4]triazine", false, false, ""),
        ("as-triazine", "1,2,4-triazine", false, false, ""),
        ("palmitoyl", "hexadecanoyl", false, false, ""),
        ("stearoyl", "octadecanoyl", false, false, ""),
        ("myristoyl", "tetradecanoyl", false, false, ""),
        ("lauroyl", "dodecanoyl", false, false, ""),
        ("oleoyl", "((9Z)-octadec-9-enoyl)", false, false, ""),
        ("1-phenylglycerol", "1-phenylpropane-1,2,3-triol", false, false, ""),
        ("anonitrile", "anenitrile", false, false, ""),
        ("dicarbomethoxy", "bis(methoxycarbonyl)", false, false, ""),
        ("dicarboethoxy", "bis(ethoxycarbonyl)", false, false, ""),
        ("carbomethoxy", "methoxycarbonyl", false, false, ""),
        ("carboethoxy", "ethoxycarbonyl", false, false, ""),
        ("p-toluoyl", "(4-methylbenzoyl)", false, false, ""),
        // PubChem, OPSIN: `toluyl` は tolyl
        ("p-toluyl", "(4-methylphenyl)", false, false, ""),
        // 縮合の母体 `benzocycloheptene` (1993 以前) = benzo[7]annulene (`dibenzo[a,d]cycloheptene` は fused_cycloalkene)
        ("benzocyclohepten", "benzo[7]annulen", false, false, ""),
        ("benzocycloocten", "benzo[8]annulen", false, false, ""),
        ("dibenzothienyl", "dibenzothiophenyl", false, false, ""),
        ("benzo[b]thienyl", "1-benzothiophenyl", false, false, ""),
        ("oxazolin-2-yl", "4,5-dihydro-1,3-oxazol-2-yl", false, false, ""),
        ("thiazolin-2-yl", "4,5-dihydro-1,3-thiazol-2-yl", false, false, ""),
        ("imidazolin-2-yl", "4,5-dihydro-1H-imidazol-2-yl", false, false, ""),
        ("-2-norpinyl", "bicyclo[3.1.1]heptan-2-yl", false, false, ""),
        ("-2-norpinanyl", "bicyclo[3.1.1]heptan-2-yl", false, false, ""),
        ("norpinan", "bicyclo[3.1.1]heptan", false, false, ""),
        // `2-oxo-3-bornyl` = 2-oxobornan-3-yl, `bornyl` = bornan-2-yl (立体は付けない)
        ("-3-bornyl", "bornan-3-yl", false, false, ""),
        ("-2-bornyl", "bornan-2-yl", false, false, ""),
        ("isobornyl", "bornan-2-yl", false, false, ""),
        ("bornyl", "bornan-2-yl", false, false, ""),
        ("m-toluyl", "(3-methylphenyl)", false, false, ""),
        ("o-toluyl", "(2-methylphenyl)", false, false, ""),
        ("p-anisoyl", "(4-methoxybenzoyl)", false, false, ""),
        ("m-anisoyl", "(3-methoxybenzoyl)", false, false, ""),
        ("o-anisoyl", "(2-methoxybenzoyl)", false, false, ""),
        ("anisoyl", "(4-methoxybenzoyl)", false, false, ""),
        // 位置のない anisyl は 4-methoxybenzyl (`Anisyl isovalerate`, `anisylidene`)。o-/m-/p- は上の行 (methoxyphenyl)
        ("anisyl", "(4-methoxyphenyl)methyl", false, false, ""),
        ("1-naphthoxy", "naphthalen-1-yloxy", false, false, ""),
        ("2-naphthoxy", "naphthalen-2-yloxy", false, false, ""),
        ("naphthoxy", "naphthalen-1-yloxy", false, false, ""),
        ("m-toluoyl", "(3-methylbenzoyl)", false, false, ""),
        ("o-toluoyl", "(2-methylbenzoyl)", false, false, ""),
        ("p-cumenyl", "(4-isopropylphenyl)", false, false, ""),
        ("(thymyloxy)", "(2-isopropyl-5-methylphenoxy)", false, false, ""),
        ("phosphorinane", "phosphinane", false, false, ""),
        ("phosphorine", "phosphinine", false, false, ""),
        ("phosphorin-", "phosphinin-", false, false, ""),
        ("phosphorin,", "phosphinine,", false, false, ""),
        ("arachidate", "icosanoate", false, false, ""),
        ("behenic acid", "docosanoic acid", false, false, ""),
        ("behenoyl", "docosanoyl", false, false, ""),
        ("arachidoyl", "icosanoyl", false, false, ""),
        ("lignoceroyl", "tetracosanoyl", false, false, ""),
        ("cerotoyl", "hexacosanoyl", false, false, ""),
        ("osbondoyl", "((4Z,7Z,10Z,13Z,16Z)-docosa-4,7,10,13,16-pentaenoyl)", false, false, ""),
        ("adrenoyl", "((7Z,10Z,13Z,16Z)-docosa-7,10,13,16-tetraenoyl)", false, false, ""),
        ("cervonoyl", "((4Z,7Z,10Z,13Z,16Z,19Z)-docosa-4,7,10,13,16,19-hexaenoyl)", false, false, ""),
        ("behenate", "docosanoate", false, false, ""),
        ("lignoceric acid", "tetracosanoic acid", false, false, ""),
        ("cerotic acid", "hexacosanoic acid", false, false, ""),
        // NIST `3-Fluorobenzoic acid, 2-biphenyl ester` = biphenyl-2-yl ester
        (", 2-biphenyl ", ", biphenyl-2-yl ", false, false, ""),
        (", 3-biphenyl ", ", biphenyl-3-yl ", false, false, ""),
        (", 4-biphenyl ", ", biphenyl-4-yl ", false, false, ""),
        // NIST `(2-Fluorophenyl) methanol, 3-methylbutyl ether`
        (") methanol, ", ")methanol, ", false, false, ""),
        ("yl methanol, ", "ylmethanol, ", false, false, ""),
        // `naphth-2-ylmethyl`, `tetrahydronaphth-2-yl`: naphthalen- の省略
        ("naphth-1-", "naphthalen-1-", false, false, ""),
        ("naphth-2-", "naphthalen-2-", false, false, ""),
        ("cholanoic acid", "cholan-24-oic acid", false, false, ""),
        ("cholanic acid", "cholan-24-oic acid", false, false, ""),
        // `1-naphthalene-methanol`: 接合名のハイフン
        ("ene-methanol", "enemethanol", false, false, ""),
        ("ene-ethanol", "eneethanol", false, false, ""),
        ("ine-methanol", "inemethanol", false, false, ""),
        // 環集合 `1,1':4',1''-terphenyl` の成分は benzene (`terbenzene` として組む)
        ("p-terphenyl", "1,1':4',1''-terbenzene", false, false, ""),
        ("m-terphenyl", "1,1':3',1''-terbenzene", false, false, ""),
        ("o-terphenyl", "1,1':2',1''-terbenzene", false, false, ""),
        ("-terphenyl", "-terbenzene", false, false, ""),
        ("-quaterphenyl", "-quaterbenzene", false, false, ""),
        ("-quinquephenyl", "-quinquebenzene", false, false, ""),
        ("-sexiphenyl", "-sexibenzene", false, false, ""),
        (" bishydrochloride", " dihydrochloride", false, false, ""),
        (" bis-hydrochloride", " dihydrochloride", false, false, ""),
        (" trishydrochloride", " trihydrochloride", false, false, ""),
        (" bishydrobromide", " dihydrobromide", false, false, ""),
        // `nonanophenone` = 1-phenylnonan-1-one (番号は鎖)
        ("tetradecanophenone", "1-phenyltetradecan-1-one", false, false, ""),
        ("pentadecanophenone", "1-phenylpentadecan-1-one", false, false, ""),
        ("heptadecanophenone", "1-phenylheptadecan-1-one", false, false, ""),
        ("hexadecanophenone", "1-phenylhexadecan-1-one", false, false, ""),
        ("octadecanophenone", "1-phenyloctadecan-1-one", false, false, ""),
        ("tridecanophenone", "1-phenyltridecan-1-one", false, false, ""),
        ("undecanophenone", "1-phenylundecan-1-one", false, false, ""),
        ("dodecanophenone", "1-phenyldodecan-1-one", false, false, ""),
        ("heptanophenone", "1-phenylheptan-1-one", false, false, ""),
        ("hexanophenone", "1-phenylhexan-1-one", false, false, ""),
        ("octanophenone", "1-phenyloctan-1-one", false, false, ""),
        ("nonanophenone", "1-phenylnonan-1-one", false, false, ""),
        ("decanophenone", "1-phenyldecan-1-one", false, false, ""),
        ("acenaphthoquinone", "acenaphthylene-1,2-dione", false, false, ""),
        ("norcarane", "bicyclo[4.1.0]heptane", false, false, ""),
        ("norpinane", "bicyclo[3.1.1]heptane", false, false, ""),
        ("arsabenzene", "arsinine", false, false, ""),
        ("benzylalcohol", "benzyl alcohol", false, false, ""),
        // オレイル系 (Z の立体ごと)
        ("dioleyl", "bis((9Z)-octadec-9-en-1-yl)", false, false, ""),
        ("linolenyl", "((9Z,12Z,15Z)-octadeca-9,12,15-trien-1-yl)", false, false, ""),
        ("linoleyl", "((9Z,12Z)-octadeca-9,12-dien-1-yl)", false, false, ""),
        ("elaidyl", "((9E)-octadec-9-en-1-yl)", false, false, ""),
        ("oleyl", "((9Z)-octadec-9-en-1-yl)", false, false, ""),
        ("isonicotinamidine", "pyridine-4-carboximidamide", false, false, ""),
        ("nicotinamidine", "pyridine-3-carboximidamide", false, false, ""),
        ("carboxamidine", "carboximidamide", false, false, ""),
        ("anamidine", "animidamide", false, false, ""),
        // 業者の `4-thiomethylphenyl` = 4-(methylthio)phenyl
        ("-thiomethylphenyl", "-(methylthio)phenyl", false, false, ""),
        ("-thiomethylbenzyl", "-(methylthio)benzyl", false, false, ""),
        // `2-propylthiophenyl` は 2-(propylthio)phenyl (チオフェンなら thienyl と書く)
        ("-methylthiophenyl", "-(methylthio)phenyl", false, false, ""),
        ("-ethylthiophenyl", "-(ethylthio)phenyl", false, false, ""),
        ("-propylthiophenyl", "-(propylthio)phenyl", false, false, ""),
        ("-butylthiophenyl", "-(butylthio)phenyl", false, false, ""),
        ("pyromellitic dianhydride", "benzene-1,2,4,5-tetracarboxylic dianhydride", false, false, ""),
        ("diphthalic anhydride", "diphthalic dianhydride", false, false, ""),
        ("methylsulfonate", "methanesulfonate", false, false, ""),
        ("aneethylamine", "aneethanamine", false, false, ""),
        ("eneethylamine", "eneethanamine", false, false, ""),
        ("acetimidoyl", "ethanimidoyl", false, false, ""),
        ("acenaphthenequinone", "acenaphthylene-1,2-dione", false, false, ""),
        ("2-furamide", "furan-2-carboxamide", false, false, ""),
        ("3-furamide", "furan-3-carboxamide", false, false, ""),
        ("carboxyl-", "carboxy-", false, false, ""),
        ("sulfonylfluoride", "sulfonyl fluoride", false, false, ""),
        ("sulfonylchloride", "sulfonyl chloride", false, false, ""),
        ("carbonylchloride", "carbonyl chloride", false, false, ""),
        ("carbonylfluoride", "carbonyl fluoride", false, false, ""),
        // `chloroacetic-trifluoroacetic anhydride` = 混合酸無水物
        ("ic-trifluoroacetic anhydride", "ic trifluoroacetic anhydride", false, false, ""),
        ("ic-acetic anhydride", "ic acetic anhydride", false, false, ""),
        ("ic-formic anhydride", "ic formic anhydride", false, false, ""),
        // 慣用のケトン (PubChem/OPSIN と同じ位置)
        ("isoquinolone", "isoquinolin-1(2H)-one", false, false, ""),
        ("quinolone", "quinolin-2(1H)-one", false, false, ""),
        ("tetralin-1-one", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("tetralin-2-one", "3,4-dihydronaphthalen-2(1H)-one", false, false, ""),
        ("sulfamyl", "sulfamoyl", false, false, ""),
        // thenyl は 2-thenyl (thiophen-2-ylmethyl)
        ("2-thenyl", "thenyl", false, false, ""),
        ("3-thenyl", "thenyl3", false, false, ""),
        ("carbobenzyloxy", "benzyloxycarbonyl", false, false, ""),
        ("carbobenzoxy", "benzyloxycarbonyl", false, false, ""),
        ("sulfonhydrazide", "sulfonohydrazide", false, false, ""),
        ("tiglate", "(2E)-2-methylbut-2-enoate", false, true, ""),
        ("tigloyl", "(2E)-2-methylbut-2-enoyl", false, true, ""),
        ("tetralone", "3,4-dihydronaphthalen-1(2H)-one", false, false, ""),
        ("tert-octyl", "(2,4,4-trimethylpentan-2-yl)", false, false, ""),
        ("2-pyridone", "pyridin-2(1H)-one", false, false, ""),
        ("4-pyridone", "pyridin-4(1H)-one", false, false, ""),
        ("benzanthrone", "7H-benz[de]anthracen-7-one", false, false, ""),
        ("farnesol", "3,7,11-trimethyldodeca-2,6,10-trien-1-ol", false, false, ""),
        ("cyclooct[", "cycloocta[", false, false, ""),
        ("cyclohept[", "cyclohepta[", false, false, ""),
        // 接合命名のアシルオキシ `cycloheptanepropionyloxy` (慣用のアシル名を系統名に)
        ("anepropionyloxy", "anepropanoyloxy", false, false, ""),
        ("aneacetyloxy", "aneethanoyloxy", false, false, ""),
        ("aneacetoxy", "aneethanoyloxy", false, false, ""),
        ("anebutyryloxy", "anebutanoyloxy", false, false, ""),
        ("enepropionyloxy", "enepropanoyloxy", false, false, ""),
        ("eneacetyloxy", "eneethanoyloxy", false, false, ""),
        ("eneacetoxy", "eneethanoyloxy", false, false, ""),
        ("enebutyryloxy", "enebutanoyloxy", false, false, ""),
        ("p-coumaric anhydride", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic anhydride", false, false, ""),
        ("sorbanilide", "(2E,4E)-N-phenylhexa-2,4-dienamide", false, false, ""),
        ("thio-glycolate", "sulfanylacetate", false, false, ""),
        ("thioglycolate", "sulfanylacetate", false, false, ""),
        ("thioglycolic acid", "sulfanylacetic acid", false, false, ""),
        // `tetrathiocyanato` は tetra(thio)cyanato ではない
        ("tetrathiocyanato", "tetrakis(thiocyanato)", false, false, ""),
        ("trithiocyanato", "tris(thiocyanato)", false, false, ""),
        ("dithiocyanato", "bis(thiocyanato)", false, false, ""),
        ("isopentenyl", "3-methylbut-3-en-1-yl", false, false, ""),
        ("trifluoacetyl", "trifluoroacetyl", false, false, ""),
        // CAS の陰イオンの電荷 `tetrafluoroborate(1-) (1:1)`
        ("tetrafluoroborate(1-)", "tetrafluoroborate", false, false, ""),
        ("hexafluorophosphate(1-)", "hexafluorophosphate", false, false, ""),
        ("hexafluoroantimonate(1-)", "hexafluoroantimonate", false, false, ""),
        ("hexafluoroarsenate(1-)", "hexafluoroarsenate", false, false, ""),
        ("perchlorate(1-)", "perchlorate", false, false, ""),
        // CAS の比の不明 `sulfate (1:?)`
        (" (1:?)", "", false, false, ""),
        ("pyrazyl", "pyrazinyl", false, false, ""),
        ("fiuoro", "fluoro", false, false, ""),
        ("perfluoris", "perfluorois", false, false, ""),
        ("sorbic acid", "(2E,4E)-hexa-2,4-dienoic acid", false, false, ""),
        ("sorbic anhydride", "(2E,4E)-hexa-2,4-dienoic anhydride", false, false, ""),
        ("sorbate", "(2E,4E)-hexa-2,4-dienoate", false, false, ""),
        ("p-coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("4-coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("coumaric acid", "(2E)-3-(4-hydroxyphenyl)prop-2-enoic acid", false, false, ""),
        ("cuminaldehyde", "4-(propan-2-yl)benzaldehyde", false, false, ""),
        ("cuminic acid", "4-(propan-2-yl)benzoic acid", false, false, ""),
        ("mandelanilide", "2-hydroxy-N,2-diphenylacetamide", false, false, ""),
        ("1-indanone", "2,3-dihydro-1H-inden-1-one", false, false, ""),
        ("2-indanone", "1,3-dihydro-2H-inden-2-one", false, false, ""),
        ("benzimidamide", "benzenecarboximidamide", false, false, ""),
        ("benzamidinium", "benzenecarboximidamidium", false, false, ""),
        ("acetamidinium", "ethanimidamidium", false, false, ""),
        ("benzamidium", "benzenecarboxamidium", false, false, ""),
        ("silylium", "silanylium", false, false, ""),
        ("germylium", "germanylium", false, false, ""),
        ("stannylium", "stannanylium", false, false, ""),
        ("plumbylium", "plumbanylium", false, false, ""),
        ("benzoylium", "benzenecarbonylium", false, false, ""),
        ("acetylium", "ethanoylium", false, false, ""),
        ("acetamidium", "ethanamidium", false, false, ""),
        (")ester", ") ester", false, false, ""),
        ("indanone", "2,3-dihydroinden-1-one", false, false, ""),
        // 2013 の保持名 tetraphene = benz[a]anthracene (番号も同じ)
        ("tetraphene", "benzo[a]anthracene", false, false, ""),
        ("furazane", "1,2,5-oxadiazole", false, false, ""),
        ("mesitol", "2,4,6-trimethylphenol", false, false, ""),
        ("sulfolane", "1lambda6-thiolane-1,1-dione", false, false, ""),
        ("furazan", "1,2,5-oxadiazole", false, false, ""),
        ("s-triazin", "1,3,5-triazin", false, true, ""),
        ("-s-triazin", "-1,3,5-triazin", false, false, ""),
        ("ine-1-oxide", "ine 1-oxide", false, false, ""),
        ("ine-n-oxide", "ine N-oxide", false, false, ""),
        ("ine-1,1'-dioxide", "ine 1,1'-dioxide", false, false, ""),
        ("peroxyacetic acid", "ethaneperoxoic acid", false, true, ""),
        ("peroxyformic acid", "methaneperoxoic acid", false, true, ""),
        ("peroxybenzoic acid", "benzenecarboperoxoic acid", false, false, ""),
        // `4-methoxypentoxy`: 接頭語は内側のアルキルに付くので alkyloxy に開く
        ("pentoxy", "pentyloxy", false, false, ""),
        ("hexoxy", "hexyloxy", false, false, ""),
        ("heptoxy", "heptyloxy", false, false, ""),
        ("octoxy", "octyloxy", false, false, ""),
        ("nonoxy", "nonyloxy", false, false, ""),
        ("decoxy", "decyloxy", false, false, ""),
        // PubChem は縮合位置の炭素を 8 と書く (IUPAC は 7a)
        ("hydropyrrolizin-8-", "hydropyrrolizin-7a-", false, false, ""),
        ("hydro-1h-pyrrolizin-8-", "hydro-1h-pyrrolizin-7a-", false, false, ""),
        ("benzoimidazol", "benzimidazol", false, false, ""),
        // `1H-1,3-benzimidazole`: 保持名に要らない複素原子のロカント
        ("1,3-benzimidazol", "benzimidazol", false, false, ""),
        ("benzoisoxazol", "1,2-benzisoxazol", false, true, ""),
        ("1,2-benzoisothiazol", "1,2-benzisothiazol", false, false, ""),
        ("1,2-benzoisoxazol", "1,2-benzisoxazol", false, false, ""),
        ("benzoisothiazol", "1,2-benzisothiazol", false, true, ""),
        ("benzisoxazol", "1,2-benzisoxazol", false, true, ""),
        ("benzisothiazol", "1,2-benzisothiazol", false, true, ""),
        ("bis-(", "bis(", false, false, ""),
        ("tris-(", "tris(", false, false, ""),
        ("bis-[", "bis[", false, false, ""),
        ("benzothioamide", "benzenecarbothioamide", false, true, ""),
        ("benzothiohydrazide", "benzenecarbothiohydrazide", false, true, ""),
        ("benzhydrazide", "benzohydrazide", false, false, ""),
        ("furohydrazide", "furancarbohydrazide", false, false, ""),
        ("benzeneselenoamide", "benzenecarboselenoamide", false, true, ""),
        ("benzeneperoxoic acid", "benzenecarboperoxoic acid", false, true, ""),
        ("piperidone", "piperidinone", false, false, ""),
        ("isatoic anhydride", "2H-3,1-benzoxazine-2,4(1H)-dione", false, false, ""),
        ("iso-propyl", "isopropyl", false, false, ""),
        ("iso-butyl", "isobutyl", false, false, ""),
        ("iso-pentyl", "isopentyl", false, false, ""),
        ("iso-propoxy", "isopropoxy", false, false, ""),
        ("iso-butoxy", "isobutoxy", false, false, ""),
        ("pivalyl", "pivaloyl", false, false, ""),
        ("triflyl", "(trifluoromethyl)sulfonyl", false, false, ""),
        ("alpha-naphthyl", "naphthalen-1-yl", false, false, ""),
        ("beta-naphthyl", "naphthalen-2-yl", false, false, ""),
        ("tetrahydrofurfuryl", "oxolan-2-ylmethyl", false, false, ""),
        ("nitryloxy", "nitrooxy", false, false, ""),
        ("iso-amyl", "isoamyl", false, false, ""),
        ("iso-octyl", "isooctyl", false, false, ""),
        // ピコリル = ピリジルメチル, ゲンチシル = 2,5-ジヒドロキシベンジル
        ("2-picolyl", "pyridin-2-ylmethyl", false, false, ""),
        ("3-picolyl", "pyridin-3-ylmethyl", false, false, ""),
        ("4-picolyl", "pyridin-4-ylmethyl", false, false, ""),
        ("gentisyl", "2,5-dihydroxybenzyl", false, true, ""),
        // `b-chlorovinyl`: 語頭の b- は beta
        ("b-", "beta-", false, true, ""),
        ("norbornadiene", "bicyclo[2.2.1]hepta-2,5-diene", false, false, ""),
        ("norbornene", "bicyclo[2.2.1]hept-2-ene", false, false, ""),
        ("norbornane", "bicyclo[2.2.1]heptane", false, false, ""),
        ("norbornyl", "bicyclo[2.2.1]heptyl", false, false, ""),
        // `pyrazole-3-carboxylic acid azide` (酸ハロゲン化物・アジドの古い書き方)
        ("carboxylic acid azide", "carbonyl azide", false, false, ""),
        ("carboxylic acid chloride", "carbonyl chloride", false, false, ""),
        ("carboxylic acid bromide", "carbonyl bromide", false, false, ""),
        ("carboxylic acid fluoride", "carbonyl fluoride", false, false, ""),
        ("sulfonic acid chloride", "sulfonyl chloride", false, false, ""),
        ("sulfonic acid fluoride", "sulfonyl fluoride", false, false, ""),
        ("oic acid chloride", "oyl chloride", false, false, ""),
        ("nicotinic acid chloride", "nicotinoyl chloride", false, false, ""),
        ("picolinic acid chloride", "picolinoyl chloride", false, false, ""),
        // `hexaphenylbenzene` は hexaphene-yl ではなく 6 個の phenyl
        ("pentaphenyl", "pentakis(phenyl)", false, false, "ene"),
        ("hexaphenyl", "hexakis(phenyl)", false, false, "ene"),
        ("heptaphenyl", "heptakis(phenyl)", false, false, " ether"),
        ("thiosalicyloyl", "2-sulfanylbenzoyl", false, false, ""),
        // CAS `5H-benzocycloheptene` = benzo[7]annulene (番号も同じ)
        ("benzocyclohepten", "benzo[7]annulen", false, false, ""),
        ("benzocycloocten", "benzo[8]annulen", false, false, ""),
        ("dimethylethyl)dioxy", "dimethylethyl)peroxy", false, false, ""),
        ("tert-butyldioxy", "tert-butylperoxy", false, false, ""),
        ("(biphenyloxy)", "(biphenyl-2-yloxy)", false, false, ""),
        ("(2-biphenyloxy)", "(biphenyl-2-yloxy)", false, false, ""),
        ("isobutyramido", "(2-methylpropanoyl)amino", false, false, ""),
        ("isovaleramido", "(3-methylbutanoyl)amino", false, false, ""),
        ("propionamido", "propanoylamino", false, false, ""),
        ("butyramido", "butanoylamino", false, false, ""),
        ("valeramido", "pentanoylamino", false, false, ""),
        ("methylnitrosamino", "[methyl(nitroso)amino]", false, false, ""),
        ("cyanimino", "cyanoimino", false, false, ""),
        ("pyrolidin", "pyrrolidin", false, false, ""),
        ("4-toluidin", "4-methylanilin", false, true, ""),
        ("3-toluidin", "3-methylanilin", false, true, ""),
        ("2-toluidin", "2-methylanilin", false, true, ""),
        ("oic acid azide", "oyl azide", false, false, ""),
        // CAS `Barbituric acid, 5-ethyl-5-phenyl-` (番号は同じ)。`thiobarbituric` は別
        ("barbituric acid", "pyrimidine-2,4,6(1H,3H,5H)-trione", false, true, ""),
        ("isethionic acid", "2-hydroxyethane-1-sulfonic acid", false, true, ""),
        ("isethionate", "2-hydroxyethane-1-sulfonate", false, true, ""),
        // CAS `Glutaric acid, monoamide, N-(2-methoxyphenyl)-, ethyl ester`: 二酸のモノアミドは -amic acid
        ("carbonic acid, monoamide, ", "carbamic acid, ", false, true, ""),
        ("oxalic acid, monoamide, ", "oxamic acid, ", false, true, ""),
        ("malonic acid, monoamide, ", "malonamic acid, ", false, true, ""),
        ("succinic acid, monoamide, ", "succinamic acid, ", false, true, ""),
        ("glutaric acid, monoamide, ", "glutaramic acid, ", false, true, ""),
        ("adipic acid, monoamide, ", "adipamic acid, ", false, true, ""),
        ("pimelic acid, monoamide, ", "pimelamic acid, ", false, true, ""),
        ("suberic acid, monoamide, ", "suberamic acid, ", false, true, ""),
        ("sebacic acid, monoamide, ", "sebacamic acid, ", false, true, ""),
        ("maleic acid, monoamide, ", "maleamic acid, ", false, true, ""),
        ("fumaric acid, monoamide, ", "fumaramic acid, ", false, true, ""),
        ("phthalic acid, monoamide, ", "phthalamic acid, ", false, true, ""),
        ("isophthalic acid, monoamide, ", "isophthalamic acid, ", false, true, ""),
        ("terephthalic acid, monoamide, ", "terephthalamic acid, ", false, true, ""),
    ];
    for &(from, to, inner, head, not_after) in TABLE {
        let t = n.text.clone();
        let lo = t.to_ascii_lowercase();
        // `4-(3-carbamoylpyridin-1-ium-1-yl)butanoic acid chloride`: 陽イオンがあれば酸と塩化物イオンの塩
        // (PubChem の書き方)。酸ハロゲン化物にしない
        if (from.contains("acid chloride") || from.contains("acid bromide")) && lo.contains("ium") {
            continue;
        }
        let mut pieces: Vec<Piece> = Vec::new();
        let mut last = 0;
        for (i, _) in lo.match_indices(from) {
            let prev = lo[..i].chars().next_back();
            let at_word_start = prev.is_none_or(|c| !c.is_ascii_alphanumeric() && c != '-' || c == ' ');
            if inner && prev.is_none_or(|c| matches!(c, ' ' | '(' | '[' | '{')) {
                continue;
            }
            // `5-O-toluoyl`, `3,5-di-O-toluoyl`: 大文字の O- は糖の O の位置 (o-toluoyl ではない)
            if from.starts_with("o-") && t.as_bytes()[i] == b'O' && i >= 2 && t.as_bytes()[i - 1] == b'-' && (t.as_bytes()[i - 2].is_ascii_digit() || lo[..i].ends_with("di-") || lo[..i].ends_with("tri-") || lo[..i].ends_with("tetra-")) {
                continue;
            }
            if head && !at_word_start {
                continue;
            }
            // `dibenzo[c,h]xanthylium`: 縮合名の xanthylium は 10 位が O ではない
            if from == "xanthylium" && matches!(prev, Some(']' | ')')) {
                let close = if prev == Some(']') { '[' } else { '(' };
                if let Some(o) = lo[..i - 1].rfind(close) {
                    let inner = &lo[o + 1..i - 1];
                    if inner.len() <= 24 && !inner.contains("yl") && !inner.contains('(') {
                        continue;
                    }
                }
            }
            if !not_after.is_empty() && lo[i + from.len()..].starts_with(not_after) {
                continue;
            }
            if i < last {
                continue;
            }
            // `N-benzyl-2-pyrimidin-2-ylthioacetamide` (PubChem): 2 位の ...ylthio (スルファニル) 基。チオアミドにしない
            if matches!(from, "thioacetamide" | "selenoacetamide") && yl_thio_at_2(&lo[..i]) {
                pieces.push(Piece::Src(last..i));
                pieces.push(Piece::Lit(if from == "thioacetamide" { "sulfanylacetamide" } else { "selanylacetamide" }, i));
                last = i + from.len();
                continue;
            }
            // `dipentoxyphosphoryl`, `dioctadecoxy`: 倍数の付いたものはそのまま (alkyloxy に開くと読めない)
            if to.ends_with("yloxy") && from != "siloxy" {
                let chunk_start = lo[..i].rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
                let chunk = &lo[chunk_start..i];
                const STEMS: &[&str] = &["", "un", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "icosa"];
                if ["di", "tri", "tetra", "bis", "tris"].iter().any(|m| chunk.strip_prefix(m).is_some_and(|r| STEMS.contains(&r))) {
                    continue;
                }
            }
            pieces.push(Piece::Src(last..i));
            pieces.push(Piece::Lit(to, i));
            last = i + from.len();
        }
        if !pieces.is_empty() {
            pieces.push(Piece::Src(last..t.len()));
            n = assemble(&n, &pieces);
        }
    }
    n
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

/// CAS の索引の版 `(9CI)`, `(8CI)` を落とす。
fn drop_cas_index(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let mut pieces = Vec::new();
    let mut last = 0;
    // `(9CI)`, `(7CI,8CI)`, `(8CI,9CI)`
    let b = t.as_bytes();
    let mut k = 0;
    while let Some(off) = t[k..].find('(') {
        let st = k + off;
        let mut q = st + 1;
        let mut n = 0;
        while q + 3 <= b.len() && b[q].is_ascii_digit() && &b[q + 1..q + 3] == b"CI" {
            n += 1;
            q += 3;
            if b.get(q) == Some(&b',') {
                q += 1;
            } else {
                break;
            }
        }
        if n > 0 && b.get(q) == Some(&b')') {
            let start = if st > 0 && b[st - 1] == b' ' { st - 1 } else { st };
            if start >= last {
                pieces.push(Piece::Src(last..start));
                last = q + 1;
            }
            k = q + 1;
        } else {
            k = st + 1;
        }
    }
    if pieces.is_empty() {
        return n;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
}

/// 倒置を戻した後の CAS の形: 後ろに置いた `(3R,4R)-rel-` を前へ、`hydrochloride (1:2)` を
/// `dihydrochloride` に、`...dimethylPropylamine` (頭の語) を `propan-1-amine` にする。
fn cas_after_uninvert(mut n: Normalized) -> Normalized {
    // `(3R,4R)-rel-3-methyl...` → `rel-(3R,4R)-3-methyl...`
    {
        let t = n.text.clone();
        if t.starts_with('(') {
            if let Some(c) = matching_close(&t) {
                for q in ["-rel-", "-rac-"] {
                    if t[c + 1..].starts_with(q) {
                        let pieces = [Piece::Lit(&q[1..], 0), Piece::Src(0..c + 2), Piece::Src(c + 1 + q.len()..t.len())];
                        n = assemble(&n, &pieces);
                        break;
                    }
                }
            }
        }
    }
    for (salt, mult) in [(" hydrochloride (1:2)", "di"), (" hydrochloride (1:3)", "tri"), (" hydrobromide (1:2)", "di")] {
        let t = n.text.clone();
        if let Some(k) = t.find(salt) {
            let word = &salt[1..salt.len() - 6];
            let pieces = [Piece::Src(0..k + 1), Piece::Lit(mult, k + 1), Piece::Lit(word, k + 1), Piece::Src(k + salt.len()..t.len())];
            n = assemble(&n, &pieces);
        }
    }
    for (head, to) in [("Methylamine", "methanamine"), ("Ethylamine", "ethanamine"), ("Propylamine", "propan-1-amine"), ("Butylamine", "butan-1-amine")] {
        let t = n.text.clone();
        if let Some(k) = t.find(head) {
            let end = k + head.len();
            let closed = t[end..].chars().next().is_none_or(|c| !c.is_ascii_alphanumeric());
            if k > 0 && closed {
                n = assemble(&n, &[Piece::Src(0..k), Piece::Lit(to, k), Piece::Src(end..t.len())]);
            }
        }
    }
    n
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

/// 置き換える (thiobenzamide)。`)thio-` と `-oxythio-` (`p-propoxythio-`) のときだけ。
fn cas_thioamide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find(", ") else { return n };
    let head = &t[..k];
    let hl = head.to_ascii_lowercase();
    if !head.bytes().all(|c| c.is_ascii_alphanumeric()) {
        return n;
    }
    let new_head: String = if hl == "benzamide" {
        "benzenecarbothioamide".into()
    } else if hl == "acetamide" {
        "ethanethioamide".into()
    } else if let Some(r) = hl.strip_suffix("carboxamide") {
        format!("{r}carbothioamide")
    } else if let Some(r) = hl.strip_suffix("anamide") {
        format!("{r}anethioamide")
    } else {
        return n;
    };
    let rest = &t[k + 2..];
    let end = rest.find(", ").unwrap_or(rest.len());
    let subs = &rest[..end];
    let Some(body) = subs.strip_suffix("thio-") else { return n };
    if !(body.ends_with(')') || body.ends_with("oxy")) || body.contains(' ') {
        return n;
    }
    let s0 = k + 2;
    let pieces = vec![
        Piece::Lit(&new_head, 0),
        Piece::Src(k..s0 + body.len()),
        Piece::Lit("-", s0 + body.len()),
        Piece::Src(s0 + subs.len()..t.len()),
    ];
    assemble(&n, &pieces)
}

fn uninvert(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts = split_top(&t, ", ");
    let mut pieces: Vec<Piece> = Vec::new();
    if parts.len() >= 2 {
        let head = parts[0].clone();
        let mut rest = &parts[1..];
        let mut subs: Option<std::ops::Range<usize>> = None;
        // `Bis(2-butyl) ether, (+/-)-`: 旋光の記号だけの部分は置換基でなく立体
        let rot = |x: &str| matches!(x, "(+)-" | "(-)-" | "(+/-)-" | "(+-)-" | "(+)/(-)-");
        // (`Tyrosine, D-`: L/D だけの部分も立体)
        let ld_only = |x: &str| matches!(x, "L-" | "D-" | "DL-");
        if t[rest[0].clone()].ends_with('-') && !t[rest[0].clone()].contains(' ') && !rot(&t[rest[0].clone()]) && !stereo_block(&t[rest[0].clone()]) && !ld_only(&t[rest[0].clone()]) {
            subs = Some(rest[0].clone());
            rest = &rest[1..];
        }
        let mut stereo = Vec::new();
        let mut esters = Vec::new();
        let mut salts = Vec::new();
        let mut mods = Vec::new();
        for r in rest {
            let x = &t[r.clone()];
            if let Some(e) = x.strip_suffix(" ester") {
                esters.push(r.start..r.start + e.len());
            } else if let Some(c) = x.strip_suffix(" salt") {
                salts.push(r.start..r.start + c.len());
            } else if x.ends_with('-') && !x.contains(' ') {
                stereo.push(r.clone());
            } else {
                mods.push(r.clone());
            }
        }
        // `beta-D-Fructofuranose, 6-(dihydrogen phosphate), disodium salt`: 位置付きのリン酸・硫酸エステルは
        // ここでは読まない (lib の parse_cas_locant_ester が読む。捨てて塩だけ読むと別物になる)
        if !salts.is_empty() && mods.iter().any(|m| {
            let x = t[m.clone()].to_ascii_lowercase();
            x.starts_with(|c: char| c.is_ascii_digit()) && (x.contains("phosphate") || x.contains("sulfate"))
        }) {
            return n;
        }
        // `Ethanethiol, 2-propylamino-, hydrogen sulfate (ester)` = R-S-SO3H (S-sulfo)、
        // `Ethanol, 2-...-, 1-(hydrogen sulfate)` = 2-...ethyl hydrogen sulfate
        if let [m] = mods.as_slice() {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            if matches!(x, "hydrogen sulfate (ester)" | "1-(hydrogen sulfate)" | "hydrogen sulfate") && stereo.is_empty() && esters.is_empty() && salts.is_empty() {
                if h.ends_with("thiol") && !h.contains(' ') {
                    pieces.push(Piece::Lit("S-sulfo-", head.start));
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.clone()));
                    }
                    pieces.push(Piece::Src(head.clone()));
                    return assemble(&n, &pieces);
                }
                if h.ends_with("anol") && !h.contains(' ') {
                    if let Some(sb) = &subs {
                        pieces.push(Piece::Src(sb.start..sb.end - 1));
                    }
                    pieces.push(Piece::Src(head.start..head.end - 2));
                    pieces.push(Piece::Lit("yl hydrogen sulfate", head.end));
                    return assemble(&n, &pieces);
                }
            }
        }
        // `1-tetradecanol, hydrogen sulfate, sodium salt`, `1-Naphthalenol, dihydrogen phosphate, disodium salt`,
        // `9-Octadecen-1-ol, hydrogen phosphate` (= ジエステル), `Cholestan-3-ol, dihydrogen phosphate`:
        // アルコールの OH のエステル → `1-tetradecanyl hydrogen sulfate sodium salt`
        if let [m] = mods.as_slice() {
            let x = t[m.clone()].to_ascii_lowercase();
            let h = t[head.clone()].to_ascii_lowercase();
            let acid = match x.trim_end_matches(" (ester)").trim_end_matches(" ester") {
                "hydrogen sulfate" => Some(("hydrogen sulfate", false)),
                "dihydrogen phosphate" => Some(("dihydrogen phosphate", false)),
                "hydrogen phosphate" => Some(("hydrogen phosphate", true)),
                _ => None,
            };
            // 1 価の金属・アンモニウムの塩だけ (2 価は酸 2 つ)
            let salt_ok = salts.len() <= 1
                && salts.iter().all(|r| {
                    let w = t[r.clone()].to_ascii_lowercase();
                    let w = w.trim_start_matches("mono").trim_start_matches("di");
                    matches!(w, "sodium" | "potassium" | "lithium" | "ammonium")
                });
            let yl_cut = if h == "phenol"
                || !h.contains(' ') && h.bytes().all(|c| c.is_ascii_alphanumeric() || b"-,()'".contains(&c)) && (h.ends_with("anol") || h.ends_with("enol") && !h.ends_with("phenol") || h.ends_with("-ol") || h.ends_with("thalenol")) {
                Some(head.end - 2)
            } else {
                None
            };
            if let (Some((aw, diester)), true, Some(cut), true) = (acid, salt_ok, yl_cut, stereo.is_empty() && esters.is_empty()) {
                if x.starts_with("hydrogen sulfate") && h.ends_with("thiol") {
                    return n;
                }
                if diester {
                    pieces.push(Piece::Lit("bis(", head.start));
                }
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                pieces.push(Piece::Src(head.start..cut));
                let tail = if diester { format!("yl) {aw}") } else { format!("yl {aw}") };
                pieces.push(Piece::Lit(&tail, head.end));
                let sw: String;
                if let Some(r) = salts.first() {
                    sw = format!(" {} salt", &t[r.clone()]);
                    pieces.push(Piece::Lit(&sw, r.start));
                    return assemble(&n, &pieces);
                }
                return assemble(&n, &pieces);
            }
        }
        // `Phenol, 2,6-dichloro-, 1-acetate`, `Ethanol, 2-chloro-, 1-benzoate`, `Benzenemethanol, 4-chloro-, 1-acetate`:
        // 位置付きの酸の陰イオン名はその OH のエステル → `2,6-dichlorophenyl acetate`
        // `Ethanol, ...-, 3,4,5-trimethoxybenzoate, dihydrochloride`:
        // 位置のない陰イオン名も (後ろの付加塩の語はそのまま残す)
        let salt_word = |x: &str| matches!(x.to_ascii_lowercase().as_str(), "hydrochloride" | "monohydrochloride" | "dihydrochloride" | "hydrobromide" | "monohydrobromide");
        let tail_salts = mods.iter().skip(1).all(|m| salt_word(&t[m.clone()]));
        if let Some(m) = mods.first().filter(|_| tail_salts) {
            let x = &t[m.clone()];
            let h = t[head.clone()].to_ascii_lowercase();
            // CAS `Ethanol, 2-...-, benzoate (ester)`, `..., methylcarbamate (ester)` も同じ (1 つの OH)
            let bare = |r: &str| !r.starts_with("di") && !r.starts_with("bis") && !r.starts_with("tri") && !r.contains(' ')
                // (`N-(7-chloro-4-quinolyl)anthranilate`: 酸の N の置換は可)
                && (!r.starts_with(|c: char| c.is_ascii_uppercase()) || r.starts_with("N-") || r.starts_with("N,N-"))
                // `2-acetate` は別の OH の位置。`3,4,5-trimethoxybenzoate` (複数のロカント + 置換基) は酸の側の置換
                && (!r.starts_with(|c: char| c.is_ascii_digit()) || r.split_once('-').is_some_and(|(l, _)| l.contains(',')));
            let (skip, acyl) = match x.strip_suffix(" (ester)") {
                Some(r) if bare(r) => (0, Some(r)),
                _ if x.starts_with("1-") => (2, x.strip_prefix("1-")),
                // `Benzenepropanol, ...-, alpha-acetate`: α 位 (= 1 位) の OH
                _ if x.starts_with("alpha-") && h.ends_with("anol") => (6, x.strip_prefix("alpha-")),
                // `Phenol, 4-butyl-, acetate`: CAS の索引名ではエステル (4-butylphenyl acetate)。PubChem の参照は
                // 混合物 (フェノール + 酢酸) とエステルがほぼ半々 (48:41) だが、命名の規則に従ってエステルにする
                _ if bare(x) && (h.ends_with("anol") || h == "phenol") && !salt_word(x) => (0, Some(x)),
                // ただしカルバマート・炭酸エステル・置換された酸 (`methylcarbamate`, `2-chloroethylcarbonate`,
                // `2,6-dimethylbenzoate`, `p-methoxybenzoate`) はエステル (PubChem)
                // (`diethylcarbamate` は 1 つのエステル)
                _ if h == "phenol"
                    && !x.contains(' ')
                    && (!x.starts_with("di") || ["dimethyl", "diethyl", "dipropyl", "diisopropyl", "dibutyl", "diallyl", "diphenyl"].iter().any(|d| x.strip_prefix(d) == Some("carbamate")))
                    && !x.starts_with("bis")
                    && !x.starts_with("tri")
                    && !x.contains("carboxylate")
                    && (x.ends_with("carbamate") || x.ends_with("carbonate") || x.contains('-'))
                    && !salt_word(x) =>
                {
                    (0, Some(x))
                }
                _ => (2, None),
            };
            let acyl_ok = acyl.is_some_and(|r| r.ends_with("ate") && r.len() > 4 && r.bytes().all(|c| c.is_ascii_alphanumeric() || b"(),-'".contains(&c)));
            let yl: Option<(usize, &str)> = if h == "phenol" {
                Some((0, "phenyl"))
            } else if h == "benzenemethanol" || h == "benzyl alcohol" {
                Some((0, "benzyl"))
            } else if h.ends_with("anol") && h.bytes().all(|c| c.is_ascii_lowercase()) {
                Some((h.len() - 4, "yl"))
            } else {
                None
            };
            if let (true, Some((keep, lit)), true, true) = (acyl_ok, yl, stereo.is_empty(), esters.is_empty() && salts.is_empty()) {
                if let Some(sb) = &subs {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                }
                if keep > 0 {
                    pieces.push(Piece::Src(head.start..head.start + keep));
                }
                pieces.push(Piece::Lit(lit, head.end));
                pieces.push(Piece::Lit(" ", m.start));
                pieces.push(Piece::Src(m.start + skip..m.start + skip + acyl.map_or(0, str::len)));
                for m2 in mods.iter().skip(1) {
                    pieces.push(Piece::Lit(" ", m2.start));
                    pieces.push(Piece::Src(m2.clone()));
                }
                return assemble(&n, &pieces);
            }
        }
        // NIST の誘導体名 `2-bromobenzyl alcohol, 3-methylbutyl ether`, `4-phenylphenol, acetate`,
        // `..., TMS`: 置換基を並べた ether に書き換える (ヒドロキシの H を置き換える)
        if subs.is_none() && stereo.is_empty() && esters.is_empty() && salts.is_empty() && !mods.is_empty() {
            let h_is_alcohol = t[head.clone()].ends_with(" alcohol");
            let deriv = |x: &str| -> Option<(usize, &'static str)> {
                if x.contains(' ') {
                    let r = x.strip_suffix(" ether")?;
                    return (!r.is_empty() && !r.contains(' ')).then_some((r.len(), ""));
                }
                // `2,5-difluorobenzyl alcohol, n-pentyl`: アルキルの語だけなら ether
                if h_is_alcohol && x.len() > 4 && x.ends_with("yl") && x.bytes().all(|c| c.is_ascii_lowercase() || c == b'-') && !x.ends_with("oyl") && !x.ends_with("carbonyl") {
                    return Some((x.len(), ""));
                }
                match x {
                    "TMS" | "TMS derivative" => return Some((0, "trimethylsilyl")),
                    "TBDMS" => return Some((0, "tert-butyldimethylsilyl")),
                    _ => {}
                }
                let r = x.strip_suffix("ate")?;
                (r.len() > 2 && r.chars().all(|c| c.is_ascii_alphanumeric() || "()-,'".contains(c))).then_some((r.len(), "yl"))
            };
            let ds: Vec<Option<(usize, &str)>> = mods.iter().map(|m| deriv(&t[m.clone()])).collect();
            if ds.iter().all(|d| d.is_some()) {
                let h = &t[head.clone()];
                let hend = if h.ends_with(" alcohol") { head.end - 8 } else { head.end };
                pieces.push(Piece::Src(head.start..hend));
                for (m, d) in mods.iter().zip(&ds) {
                    let (len, lit) = d.unwrap();
                    pieces.push(Piece::Lit(" ", m.start));
                    if len > 0 {
                        pieces.push(Piece::Src(m.start..m.start + len));
                    }
                    if !lit.is_empty() {
                        pieces.push(Piece::Lit(lit, m.start + len));
                    }
                }
                pieces.push(Piece::Lit(" ether", head.end));
                return assemble(&n, &pieces);
            }
        }
        let head_letter = t[head.clone()].starts_with(|c: char| c.is_ascii_alphabetic())
            && !["L-", "D-", "DL-"].iter().any(|x| t[head.clone()].starts_with(x));
        // `Benzylphenethylamine, N-methoxycarbonyl-`: 母体が置換基で始まるならハイフンを残す
        // (methoxycarbonylbenzyl とつながらないように)
        let head_is_prefixed = {
            let h = t[head.clone()].to_ascii_lowercase();
            ["benzyl", "phenethyl"].iter().any(|p| h.starts_with(p) && h.len() > p.len() + 7)
                && t[subs.clone().unwrap_or(0..0)].trim_end_matches('-').ends_with(|c: char| c.is_ascii_lowercase())
        };
        // `Glycine, N-acetyl-, L-` → N-acetyl-L-glycine: アミノ酸の L/D は母体の直前
        let is_ld = |r: &std::ops::Range<usize>| matches!(&t[r.clone()], "L-" | "D-" | "DL-");
        let front = |pieces: &mut Vec<Piece>| {
            for st in stereo.iter().filter(|r| !is_ld(r)) {
                pieces.push(Piece::Src(st.clone()));
            }
            let ld: Vec<_> = stereo.iter().filter(|r| is_ld(r)).collect();
            if let Some(sb) = &subs {
                if !ld.is_empty() {
                    pieces.push(Piece::Src(sb.clone()));
                } else if head_letter && !head_is_prefixed {
                    pieces.push(Piece::Src(sb.start..sb.end - 1));
                } else {
                    pieces.push(Piece::Src(sb.clone()));
                }
            }
            for st in ld {
                pieces.push(Piece::Src(st.clone()));
            }
        };
        if esters.is_empty() && !salts.is_empty() && acid_to_ate(&t, head.clone()).is_none() {
            // 酸でない母体 `Octanamide, N-hydroxy-, potassium salt` → `N-hydroxyOctanamide potassium salt`
            // (金属の塩は組み立ての後で最も酸性の H を除く)
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
            for sl in &salts {
                pieces.push(Piece::Lit(" ", sl.start));
                pieces.push(Piece::Src(sl.start..sl.end + 5));
            }
            return assemble(&n, &pieces);
        }
        if !esters.is_empty() || !salts.is_empty() {
            let Some((keep, ending)) = acid_to_ate(&t, head.clone()) else { return n };
            for (i, e) in esters.iter().chain(salts.iter()).enumerate() {
                if i > 0 {
                    pieces.push(Piece::Lit(" ", e.start));
                }
                pieces.push(Piece::Src(e.clone()));
            }
            // `Carbamic acid, dimethyl-, 1,2-phenylene ester`: 2 価・3 価のアルコールの基は酸の数を明示する
            // (`1,2-phenylene bis(dimethylcarbamate)`; `dimethylcarbamate` の di を倍数と読まない)
            let mult = match esters.as_slice() {
                [e] if salts.is_empty() && !t[e.clone()].contains(' ') => {
                    let w = t[e.clone()].to_ascii_lowercase();
                    if w.ends_with("triyl") {
                        Some("tris(")
                    } else if w.ends_with("diyl") || w.ends_with("ylene") {
                        Some("bis(")
                    } else {
                        None
                    }
                }
                _ => None,
            };
            pieces.push(Piece::Lit(" ", head.start));
            if let Some(m) = mult {
                pieces.push(Piece::Lit(m, head.start));
            }
            front(&mut pieces);
            pieces.push(Piece::Src(keep.clone()));
            pieces.push(Piece::Lit(ending, keep.end));
            if mult.is_some() {
                pieces.push(Piece::Lit(")", keep.end));
            }
        } else if let Some((sb, close_at)) = subs.clone().and_then(|sb| closed_mult(&t[sb.clone()]).map(|c| (sb.clone(), sb.start + c))) {
            // `Piperazine, 1,1'-methylenebis(4-phenyl)-` → 1,1'-methylenebis(4-phenylpiperazine)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            pieces.push(Piece::Src(sb.start..close_at));
            pieces.push(Piece::Src(head.clone()));
            pieces.push(Piece::Src(close_at..close_at + 1));
        } else if let Some(sb) = subs.clone().filter(|sb| {
            let x = &t[sb.clone()];
            ["bis-", "tris-", "tetrakis-"].iter().any(|m| x.ends_with(m)) || open_bracket(x)
        }) {
            // CAS の乗法 `Benzene, 1,1'-methylenebis-` → 1,1'-methylenebis(benzene);
            // `Benzamide, N,N'-(...)bis(4-chloro-` → ...bis(4-chlorobenzamide)
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if open_bracket(&t[sb.clone()]) {
                // 閉じる括弧は開いた括弧に合わせる (`6,6'-oxybis[2,3-diphenyl-`)
                let x = &t[sb.clone()];
                let mut depth = 0i32;
                let mut close = ")";
                for c in x.chars().rev() {
                    match c {
                        ')' | ']' | '}' => depth += 1,
                        '(' | '[' | '{' if depth == 0 => {
                            close = match c {
                                '[' => "]",
                                '{' => "}",
                                _ => ")",
                            };
                            break;
                        }
                        '(' | '[' | '{' => depth -= 1,
                        _ => {}
                    }
                }
                // `bis[trimethyl-` + Silane → bis[trimethylsilane] (語の末尾のハイフンは落とす)
                let xb = x.as_bytes();
                let drop_hy = head_letter && xb.len() >= 2 && xb[xb.len() - 1] == b'-' && xb[xb.len() - 2].is_ascii_lowercase();
                pieces.push(Piece::Src(sb.start..sb.end - usize::from(drop_hy)));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(close, head.end));
            } else {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit("(", head.start));
                pieces.push(Piece::Src(head.clone()));
                pieces.push(Piece::Lit(")", head.end));
            }
        } else if matches!(
            t[head.clone()].to_ascii_lowercase().as_str(),
            "ether" | "ketone" | "sulfide" | "disulfide" | "sulfone" | "sulfoxide" | "peroxide" | "selenide"
        ) && (subs.is_some() || !mods.is_empty())
        {
            // `Ether, bis(m-nitrobenzyl)-` → bis(m-nitrobenzyl) ether; `Ketone, methyl phenyl`
            for st in &stereo {
                pieces.push(Piece::Src(st.clone()));
            }
            if let Some(sb) = &subs {
                pieces.push(Piece::Src(sb.start..sb.end - 1));
                pieces.push(Piece::Lit(" ", sb.end));
            }
            for m in &mods {
                pieces.push(Piece::Src(m.clone()));
                pieces.push(Piece::Lit(" ", m.end));
            }
            pieces.push(Piece::Src(head.clone()));
            return assemble(&n, &pieces);
        } else if subs.is_some() || !stereo.is_empty() {
            front(&mut pieces);
            pieces.push(Piece::Src(head.clone()));
        } else if !mods.is_empty()
            && mods.iter().all(|m| {
                // `Pyridine, 1-oxide`, `1,2,3-Oxathiazin-4(3H)-one, 2,2-dioxide`: 置換基なしで N-オキシドだけ
                let x = t[m.clone()].to_ascii_lowercase();
                x.split_once('-').is_some_and(|(l, w)| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || c == b',' || c == b'\'') && matches!(w, "oxide" | "dioxide" | "trioxide" | "tetraoxide"))
            })
        {
            pieces.push(Piece::Src(head.clone()));
        } else {
            return n;
        }
        let hyd_mod = mods.len() == 1 && t[mods[0].clone()].ends_with("hydrazide");
        for m in mods {
            pieces.push(Piece::Lit(" ", m.start));
            pieces.push(Piece::Src(m));
        }
        let out = assemble(&n, &pieces);
        // `Glycine, N-methyl-, 2-(benzylidene)hydrazide`: 戻した名前をアミノ酸のヒドラジドに
        if hyd_mod && !out.text.contains(", ") {
            return uninvert(out);
        }
        return out;
    }
    // `5-ethylthiophene-2-carboxylic acid methyl ester`, `glycine ethyl ester hydrochloride`
    let salt_tail = [" hydrochloride", " hydrobromide", " monohydrochloride", " dihydrochloride", " tosylate", " p-toluenesulfonate", " trifluoroacetate"]
        .iter()
        .find(|s| t.ends_with(*s))
        .copied()
        .unwrap_or("");
    let body_end = t.len() - salt_tail.len();
    // `4-(...)butyric acid sodium salt` → sodium 4-(...)butyrate
    for cat in ["sodium", "potassium", "lithium", "disodium", "dipotassium", "calcium", "magnesium", "ammonium"] {
        let tail = format!(" {cat} salt");
        if let Some(body) = t.strip_suffix(tail.as_str()) {
            if body.ends_with(" acid") && !body[..body.len() - 5].contains(' ') {
                if let Some((keep, ending)) = acid_to_ate(&t, 0..body.len()) {
                    let cat_r = body.len() + 1..body.len() + 1 + cat.len();
                    pieces.push(Piece::Src(cat_r));
                    pieces.push(Piece::Lit(" ", 0));
                    pieces.push(Piece::Src(keep.clone()));
                    pieces.push(Piece::Lit(ending, keep.end));
                    return assemble(&n, &pieces);
                }
            }
        }
    }
    if t[..body_end].ends_with(" ester") {
        let ester_end = body_end - 6;
        let head = t.rfind(" acid ").map(|k| 0..k + 5).or_else(|| t.find(' ').map(|k| 0..k));
        if let Some(head) = head.filter(|h| h.end < ester_end) {
            let est = head.end + 1..ester_end;
            // 先頭の立体記述子 `(S)-Toluene-4-sulfonic acid pyrrolidin-3-yl ester` は全体の前に残す
            // (どちらの語の立体中心かは組み立てで決まる)
            // ロカントのない R/S 1 つだけ (`(2S,4R)-` は酸の側の番号、`(E)-` は酸の側の二重結合のことが多い)。
            // 酸の側で立体中心が見つからなかったときの読み直し (LEAD_STEREO_FRONT) でだけ
            let lead = if LEAD_STEREO_FRONT.with(|c| c.get()) && (t.starts_with("(S)-") || t.starts_with("(R)-")) { 4 } else { 0 };
            let head = lead..head.end;
            if let Some((keep, ending)) = acid_to_ate(&t, head) {
                if lead > 0 {
                    pieces.push(Piece::Src(0..lead));
                }
                pieces.push(Piece::Src(est));
                pieces.push(Piece::Lit(" ", 0));
                pieces.push(Piece::Src(keep.clone()));
                pieces.push(Piece::Lit(ending, keep.end));
                pieces.push(Piece::Src(body_end..t.len()));
                return assemble(&n, &pieces);
            }
        }
    }
    // `thiophene-2-carboxylic acid (2-p-tolyl-ethyl)-amide`, `benzoic acid cyclopropylamide`,
    // `propane-2-sulfonic acid phenylamide`: N 置換アミドに直す
    // `benzoic acid [benzylidene]-hydrazide`, `acetic acid 2-phenylhydrazide`: N'-置換ヒドラジド
    let hyd = t[..body_end].ends_with("hydrazide");
    if t[..body_end].ends_with("amide") || hyd {
        // `N-methylglycine 2-(benzylidene)hydrazide` → 1-(N-methylglycyl)-2-(benzylidene)hydrazine
        // (glycine の N と hydrazide の N を分けるためアシルにする)
        let aa = if hyd && !t[..body_end].contains(" acid ") {
            t.find(' ').filter(|&k| {
                let w = t[..k].to_ascii_lowercase();
                k < body_end && !t[k + 1..body_end].contains(' ') && ["glycine", "alanine", "valine", "leucine", "proline", "serine", "sarcosine"].iter().any(|a| w.ends_with(a))
            })
        } else {
            None
        };
        if let Some(k) = aa {
            let mut r0 = k + 1;
            if t[r0..].starts_with("2-") || t[r0..].starts_with("N'-") {
                r0 = t[r0..].find('-').map_or(r0, |x| r0 + x + 1);
            }
            let mut r1 = body_end - 9;
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            // 先頭の立体記述子 `(Z)-` は前に残す
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    if t[1..c].chars().all(|ch| ch.is_ascii_digit() || "RSEZrs,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            pieces.push(Piece::Lit("1-(", lead));
            pieces.push(Piece::Src(lead..k - 3));
            pieces.push(Piece::Lit("yl)", k - 3));
            if r1 > r0 {
                pieces.push(Piece::Lit("-2-(", r0));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit(")", r1));
            }
            pieces.push(Piece::Lit("hydrazine", body_end));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
        // `biphenyl-4-sulfonic acid-(4-hydroxybutyl)-methyl-amide`: acid の後の空白がハイフン
        if let Some(k) = t[..body_end].rfind(" acid ").or_else(|| t[..body_end].rfind(" acid-").filter(|&k| !hyd && t[k + 6..body_end].contains(|c: char| c.is_ascii_lowercase()))) {
            let stem = &t[..k];
            let lo = stem.to_ascii_lowercase();
            let (cut, ending) = if lo.ends_with("carboxylic") {
                if hyd { (k - 6, "ohydrazide") } else { (k - 4, "amide") }
            } else if lo.ends_with("sulfonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("oic") && !lo.ends_with("carbamic") {
                (k - 3, if hyd { "ohydrazide" } else { "amide" })
            } else if lo.ends_with("ic") && !lo.ends_with("carbamic") && !lo.ends_with("sulfamic") && !lo.ends_with("carbonic") {
                (k - 2, if hyd { "ohydrazide" } else { "amide" })
            } else {
                return n;
            };
            let mut r0 = k + 6;
            if hyd && t[r0..].starts_with("2-") {
                r0 += 2;
            }
            // `acetic acid N'-(3-chloro-2-methylphenyl)hydrazide`: N' は書き足すので落とす
            if hyd && t[r0..].starts_with("N'-") {
                r0 += 3;
            }
            let mut r1 = body_end - if hyd { 9 } else { 5 };
            if r1 > r0 && t.as_bytes()[r1 - 1] == b'-' {
                r1 -= 1;
            }
            let r = &t[r0..r1.max(r0)];
            if r.contains(' ') {
                return n;
            }
            // 先頭の立体記述子 `(2S,5R)-` の後に N-置換基を置く
            let mut lead = 0;
            if t.starts_with('(') {
                if let Some(c) = t.find(")-") {
                    let inner = &t[1..c];
                    if !inner.is_empty() && inner.chars().all(|ch| ch.is_ascii_digit() || "RSEZrsac,'* ".contains(ch)) {
                        lead = c + 2;
                    }
                }
            }
            pieces.push(Piece::Src(0..lead));
            // `acid (2-hydroxy-ethyl)-methyl-amide`, `acid isobutyl-[2-(...)ethyl]-amide`: 置換基 2 つ (N,N)
            let parts = amide_n_parts(r);
            if !hyd && parts.len() == 2 {
                for (a, b) in &parts {
                    let x = &r[*a..*b];
                    let wrapped = matches!(x.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(x) == Some(x.len() - 1);
                    pieces.push(Piece::Lit("N-", lead));
                    if !wrapped {
                        pieces.push(Piece::Lit("(", lead));
                    }
                    pieces.push(Piece::Src(r0 + a..r0 + b));
                    if !wrapped {
                        pieces.push(Piece::Lit(")", lead));
                    }
                    pieces.push(Piece::Lit("-", lead));
                }
            } else if !hyd && (r.starts_with("di") && !r.starts_with("diphenylmethyl") || r.starts_with("bis")) && !r[2..].contains('-') {
                // `acid dimethylamide`, `acid diethyl-amide` = N,N-
                pieces.push(Piece::Lit("N,N-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && ["N-", "N'-", "N,N-", "N',N'-", "N,N'-"].iter().any(|x| r.starts_with(x)) {
                // `quinoxaline-6-carboxylic acid N-methylhydrazide`: 自分のロカントを持つ
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if hyd && (r.contains("-N'-") || r.contains("-N-")) {
                // `benzoic acid N'-acetyl-N'-isopropyl-hydrazide`: 置換基の並びにロカントがある
                pieces.push(Piece::Lit("N'-", lead));
                pieces.push(Piece::Src(r0..r1));
                pieces.push(Piece::Lit("-", lead));
            } else if !r.is_empty() {
                let wrapped = matches!(r.as_bytes()[0], b'(' | b'[' | b'{') && matching_close(r) == Some(r.len() - 1);
                pieces.push(Piece::Lit(if hyd { "N'-" } else { "N-" }, lead));
                if !wrapped {
                    pieces.push(Piece::Lit("(", lead));
                }
                pieces.push(Piece::Src(r0..r1));
                if !wrapped {
                    pieces.push(Piece::Lit(")", lead));
                }
                pieces.push(Piece::Lit("-", lead));
            }
            pieces.push(Piece::Src(lead..cut));
            pieces.push(Piece::Lit(ending, cut));
            pieces.push(Piece::Src(body_end..t.len()));
            return assemble(&n, &pieces);
        }
    }
    n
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

/// CAS の重水素 `phenyl-2,3,4,5,6-d5`, `Propane-1,1,3,3-d4`, `methyl-d3`
/// → `(2,3,4,5,6-2H5)phenyl`, `(1,1,3,3-2H4)Propane`, `(2H3)methyl`。
fn cas_deuterium(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i] != b'd' || b[i - 1] != b'-' {
            continue;
        }
        let mut e = i + 1;
        while e < b.len() && b[e].is_ascii_digit() {
            e += 1;
        }
        // `pyrimidin-5,6-d2-2-amine`: 後ろに接尾語のロカント
        // `benzen-3,4,5,6-d4-amine`, `phen-3,5,6-d3-ol`: 語幹と接尾語の間 (ハイフンを外してつなぐ)
        // (`d-glucopyranose` の D 配置は除く: 数のある `-d4-` だけ)
        let joined_suffix = e > i + 1 && b.get(e) == Some(&b'-') && b.get(e + 1).is_some_and(|c| c.is_ascii_lowercase()) && b.get(e + 2).is_some_and(|c| c.is_ascii_lowercase());
        if !(e == b.len() || matches!(b[e], b')' | b']' | b',' | b' ') || b[e] == b'-' && b.get(e + 1).is_some_and(|c| c.is_ascii_digit()) || joined_suffix) {
            continue;
        }
        // `Difluoromethyl-d`, `1H-imidazole-4-d`: 数のない d は 1 つ
        let count = if e == i + 1 { "1" } else { &t[i + 1..e] };
        let j = i - 1;
        let mut k = j;
        while k > 0 && (b[k - 1].is_ascii_digit() || matches!(b[k - 1], b',' | b'\'')) {
            k -= 1;
        }
        let (locs, word_end) = if k < j && k > 0 && b[k - 1] == b'-' { (&t[k..j], k - 1) } else { ("", j) };
        // 数のない d はロカントがあるか名前の最後 (`Hexanal-d`) のときだけ (`alpha-d` の D 配置は除く)
        if e == i + 1 && locs.is_empty() && e != b.len() {
            continue;
        }
        let mut ws = word_end;
        while ws > 0 && b[ws - 1].is_ascii_alphabetic() {
            ws -= 1;
        }
        if ws == word_end || ws > 0 && !matches!(b[ws - 1], b'(' | b'[' | b' ' | b'-' | b')' | b']') {
            continue;
        }
        // `(aminomethyl-d2)`, `(hydroxymethyl-d2)`: 位置のない重水素は語の最後の基のもの (`amino(2H2)methyl`)
        if locs.is_empty() && !joined_suffix {
            let w = t[ws..word_end].to_ascii_lowercase();
            if let Some(end) = ["methyl", "ethyl", "propyl", "butyl", "phenyl", "benzyl"].iter().find(|e| w.len() > e.len() && w.ends_with(*e)) {
                let head = &w[..w.len() - end.len()];
                let mult = ["di", "tri", "tetra", "penta", "hexa", "bis", "tris", "iso", "sec-", "tert-", "neo", "cyclo", "n-", "t-", "s-", "iso-"].contains(&head) || head.ends_with("cyclo");
                // (接頭語の語尾で終わるときだけ: `amino`, `hydroxy`, `methoxy`, `chloro`)
                if !mult && (head.ends_with('o') || head.ends_with("oxy") || head.ends_with("yl")) && head.len() >= 3 {
                    ws = word_end - end.len();
                }
            }
        }
        // `thiazolo[5,4-c]pyridine-2,4,6-d3`, `imidazo[1,2-a]pyrazin-d4-6-amine`: 縮合名の括弧の前まで戻る
        // (括弧の中に入れない。`7-Bromo` の後ろには DEUT_SHIFT で動かす)
        while ws > 0 && b[ws - 1] == b']' {
            let Some(open) = t[..ws - 1].rfind('[') else { break };
            let mut w = open;
            while w > 0 && b[w - 1].is_ascii_alphabetic() {
                w -= 1;
            }
            if w == open {
                // `[1,2,4]triazolo[1,5-a]pyridine`: 語頭のロカントの括弧ごと
                if open == 0 || matches!(b[open - 1], b' ' | b'(' | b'-') {
                    ws = open;
                }
                break;
            }
            ws = w;
        }
        // `7-Bromo-1,6-naphthyridine-2,3,4,5,8-d5` → `7-Bromo-(2,3,4,5,8-2H5)-1,6-naphthyridine`: 母体の前のロカントの前に
        let mut lead_locs = false;
        // (語が接尾語なら除く: `pyrazol-1-yl-4,5-d2` は yl の重水素で、ロカント 1 は接尾語のもの)
        const SUFFIX_WORDS: &[&str] = &["yl", "ylidene", "ylium", "ol", "amine", "amin", "one", "thiol", "ium", "ide", "olate", "ylamine"];
        let suffix_word = SUFFIX_WORDS.iter().any(|w| t[ws..word_end].eq_ignore_ascii_case(w));
        if !locs.is_empty() && !suffix_word && ws > 1 && b[ws - 1] == b'-' && b[ws - 2].is_ascii_digit() {
            let mut q = ws - 1;
            while q > 0 && (b[q - 1].is_ascii_alphanumeric() && !b[q - 1].is_ascii_lowercase() || matches!(b[q - 1], b',' | b'\'' | b'a' | b'b')) {
                q -= 1;
            }
            // ロカントの前が接頭語 (`7-Bromo-`, `dimethyl-`, `)-`) のときだけ: `piperidine-1-carboxylate` の 1 は接尾語のもの
            let after_prefix = q >= 2 && b[q - 1] == b'-' && (b[q - 2] == b'o' || b[q - 2] == b')' || b[q - 2] == b']' || t[..q - 1].ends_with("yl"));
            if q == 0 || matches!(b[q - 1], b' ' | b'(' | b'[') || after_prefix {
                ws = q;
                lead_locs = true;
            }
        }
        if !locs.is_empty() && locs.split(',').count() != count.parse::<usize>().unwrap_or(0) {
            continue;
        }
        let lit = if locs.is_empty() { format!("(2H{count})") } else { format!("({locs}-2H{count})") };
        // `2-methoxypyridine-4,5-d2`: 母体は語の途中から (`2-methoxy(4,5-2H2)pyridine`)。読めなければ lib.rs が
        // 挿入位置を右へずらして読み直す
        let shift = DEUT_SHIFT.with(|c| c.get());
        let lit = if lead_locs && shift == 0 { format!("{lit}-") } else { lit };
        // (`chlorobenzene-d5` → `chloro(2H5)benzene`: 位置のない重水素も、先頭の置換基に付いて読めなければ同じ)
        let at = if shift == 0 || locs.is_empty() && !DEUT_SHIFT_BARE.with(|c| c.get()) { ws } else { ws + shift };
        if at >= word_end {
            DEUT_SHIFT.with(|c| c.set(usize::MAX));
            return n;
        }
        let tail = if joined_suffix { e + 1 } else { e };
        let pieces = [Piece::Src(0..at), Piece::Lit(&lit, at), Piece::Src(at..word_end), Piece::Src(tail..b.len())];
        return cas_deuterium(assemble(&n, &pieces));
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

/// CAS の縮合名 `pyrimido[5,4-e]-1,2,4-triazine` と `imidazo[5,1-f][1,2,4]-triazine` を
/// `pyrimido[5,4-e][1,2,4]triazine` にする (縮合記述子の後の基本成分の複素原子ロカント)。
fn cas_fusion_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 1..b.len() {
        if b[i - 1] != b']' {
            continue;
        }
        // 直前の `[...]` が縮合記述子 (`5,4-e`, `1,2-a`) または複素原子ロカント (`1,2,4`)
        let Some(o) = t[..i - 1].rfind('[') else { continue };
        let inner = &t[o + 1..i - 1];
        let fusion = inner.rsplit_once('-').is_some_and(|(l, r)| {
            !l.is_empty() && !r.is_empty() && l.bytes().all(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'' | b':')) && r.split(',').all(|x| (1..=2).contains(&x.len()) && x.bytes().all(|c| c.is_ascii_lowercase()))
        });
        let hetero = !inner.is_empty() && inner.bytes().all(|c| c.is_ascii_digit() || c == b',');
        if !fusion && !hetero {
            continue;
        }
        if b[i] == b'-' && fusion {
            // `]-1,2,4-triazin`
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == b',') {
                j += 1;
            }
            if j > i + 1 && b.get(j) == Some(&b'-') && b.get(j + 1).is_some_and(|c| c.is_ascii_lowercase()) {
                let pieces = [Piece::Src(0..i), Piece::Lit("[", i), Piece::Src(i + 1..j), Piece::Lit("]", j), Piece::Src(j + 1..b.len())];
                return cas_fusion_locants(assemble(&n, &pieces));
            }
        }
        if b[i] == b'-' && fusion && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `thieno[2,3-b]-pyridine`
            let pieces = [Piece::Src(0..i), Piece::Src(i + 1..b.len())];
            return cas_fusion_locants(assemble(&n, &pieces));
        }
        if b[i] == b'-' && hetero && o > 0 && b[o - 1] == b']' && b.get(i + 1).is_some_and(|c| c.is_ascii_lowercase()) {
            // `[5,1-f][1,2,4]-triazin`
            let pieces = [Piece::Src(0..i), Piece::Src(i + 1..b.len())];
            return cas_fusion_locants(assemble(&n, &pieces));
        }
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

/// CAS の見出し `Phenylacetamide, N-ethyl-N-(3-methylphenyl)-`: 元素のロカントの接頭語だけなら
/// phenyl は酢酸の 2 位 (`(3-methylphenyl)phenyl` と入れ子に読まない)。
/// 数字のロカント (`Phenylacetic acid, 4-chloro-`) は環のものなのでそのまま。
fn cas_phenylacet_heading(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(k) = t.find("Phenylacet") else { return n };
    if k == 0 {
        return n;
    }
    let head = &t[..k];
    let mut depth = 0;
    let mut digit = false;
    for c in head.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            c if depth == 0 && c.is_ascii_digit() => digit = true,
            _ => {}
        }
    }
    if digit || head.contains(' ') {
        return n;
    }
    let lit = if head.ends_with('-') { "2-p" } else { "-2-p" };
    assemble(&n, &[Piece::Src(0..k), Piece::Lit(lit, k), Piece::Src(k + 1..t.len())])
}

/// CAS の `Urea, 1-phenyl-2-thio-` (= `1-phenyl-2-thiourea`), `Pseudourea, 2-ethyl-2-thio-`:
/// 2 位 (C=O の O) を S にした urea は thiourea, pseudourea は isothiourea。
fn cas_thio_urea(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    for (from, to) in [("2-thiopseudourea", "isothiourea"), ("2-thiourea", "thiourea")] {
        if let Some(k) = lo.find(from) {
            if k > 0 && !matches!(t.as_bytes()[k - 1], b'-' | b' ' | b'(' | b'[') {
                continue;
            }
            // 前のハイフンも外す (`1-phenyl-2-thiourea` → `1-phenylthiourea`)
            let s0 = if k > 0 && t.as_bytes()[k - 1] == b'-' { k - 1 } else { k };
            return cas_thio_urea(assemble(&n, &[Piece::Src(0..s0), Piece::Lit(to, s0), Piece::Src(k + from.len()..t.len())]));
        }
    }
    // `1-ethyl-2-thio-1-(o-tolyl)urea` (CAS の倒置を戻したもの): 2-thio- が途中にある
    for (tail, to) in [("pseudourea", "isothiourea"), ("urea", "thiourea")] {
        if !lo.ends_with(tail) || lo.ends_with(&format!("thio{tail}")) {
            continue;
        }
        let e = t.len() - tail.len();
        let b = lo.as_bytes();
        let mut depth = 0i32;
        let mut hit = None;
        for i in 0..e {
            match b[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            if depth == 0 && lo[i..].starts_with("2-thio-") && (i == 0 || b[i - 1] == b'-') && i + 7 <= e {
                hit = Some(i);
                break;
            }
        }
        if let Some(i) = hit {
            return assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 7..e), Piece::Lit(to, e)]);
        }
    }
    n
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

/// CAS の `N-1-naphthalenyl-`, `N'-5-isoquinolinyl-` (元素のロカントの後の置換基が自分の
/// ロカントを持つ) を `N-(1-naphthalenyl)-` にする。
fn cas_element_locant_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut i = 0;
    while i + 4 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
        if !(lead && matches!(b[i], b'N' | b'O' | b'S')) {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j] == b'\'' {
            j += 1;
        }
        if b.get(j) != Some(&b'-') {
            i += 1;
            continue;
        }
        let k0 = j + 1;
        let mut k = k0;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k == k0 {
            i += 1;
            continue;
        }
        if k < b.len() && b[k].is_ascii_lowercase() && b.get(k + 1) == Some(&b'-') {
            k += 1;
        }
        if b.get(k) != Some(&b'-') {
            if b.get(k) == Some(&b',') {
                if let Some(w) = cas_yl_extent(b, k0) {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
            }
            i += 1;
            continue;
        }
        let w0 = k + 1;
        let mut w = w0;
        while w < b.len() && b[w].is_ascii_lowercase() {
            w += 1;
        }
        if w - w0 < 4 || !t[w0..w].ends_with("yl") || !matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 置換基がさらにロカントや括弧を含む `N-1-oxa-9-azaspiro[5.5]undec-5-yl-`,
            // `N-1,1'-bi(cyclopropyl)-1-yl-`: 括弧の外で最初の `yl` + 区切りまで
            match cas_yl_extent(b, k0) {
                Some(w) => {
                    let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
                    return cas_element_locant_yl(assemble(&n, &pieces));
                }
                None => {
                    i += 1;
                    continue;
                }
            }
        }
        let pieces = [Piece::Src(0..k0), Piece::Lit("(", k0), Piece::Src(k0..w), Piece::Lit(")", w), Piece::Src(w..b.len())];
        return cas_element_locant_yl(assemble(&n, &pieces));
    }
    n
}

/// `cas_element_locant_yl` の長い置換基の終わり (`yl` の次)。途中に別の元素ロカント
/// (`-N-`) や空白があれば None。
fn cas_yl_extent(b: &[u8], k0: usize) -> Option<usize> {
    let mut depth = 0i32;
    let mut w = k0;
    while w < b.len() {
        match b[w] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth < 0 {
                    return None;
                }
            }
            b' ' | b';' => return None,
            b'-' if depth == 0 && w > k0 && b.get(w + 1).is_some_and(|c| c.is_ascii_uppercase()) => return None,
            _ => {}
        }
        w += 1;
        if depth == 0 && w - k0 >= 6 && b[w - 2..w] == *b"yl" && matches!(b.get(w), Some(b'-' | b',' | b')' | b']')) {
            // 中身に英字の語と、少なくとも 1 つ内側のロカントか括弧
            let inner = &b[k0..w];
            let has_inner = inner.iter().skip_while(|c| c.is_ascii_digit() || matches!(c, b',' | b'\'')).any(|c| c.is_ascii_digit() || matches!(c, b'(' | b'['));
            return has_inner.then_some(w);
        }
    }
    None
}

/// アシル基の名前 (`alanyl`) から AA の行へ。
fn aa_yl(stem: &str) -> String {
    match stem {
        "glycin" => "glycyl".into(),
        "tryptophan" => "tryptophyl".into(),
        "tyrosin" => "tyrosyl".into(),
        "histidin" => "histidyl".into(),
        "methionin" => "methionyl".into(),
        "threonin" => "threonyl".into(),
        "prolin" => "prolyl".into(),
        "lysin" => "lysyl".into(),
        "ornithin" => "ornithyl".into(),
        "arginin" => "arginyl".into(),
        "citrullin" => "citrullyl".into(),
        "asparagin" | "glutamin" | "cystein" | "homocystein" => format!("{stem}yl"),
        // `L-aspartyl`, `L-glutamyl` = alpha (OPSIN と同じ)
        "aspart" | "glutam" | "gamma-glutam" | "beta-aspart" => format!("{stem}yl"),
        s if s.ends_with("in") => format!("{}yl", &s[..s.len() - 2]),
        _ => String::new(),
    }
}

/// 立体の `L-`/`D-`/`DL-` と残り。
fn aa_cfg(r: &str) -> (char, &str) {
    if let Some(x) = r.strip_prefix("DL-") {
        ('X', x)
    } else if let Some(x) = r.strip_prefix("L-") {
        ('L', x)
    } else if let Some(x) = r.strip_prefix("D-") {
        ('D', x)
    } else {
        (' ', r)
    }
}

fn aa_desc(cfg: char, row: &(&str, &str, &str)) -> String {
    let d = match cfg {
        'L' => row.1,
        'D' => row.2,
        _ => "",
    };
    if d.is_empty() { String::new() } else { format!("({d})-") }
}

/// `(2S)-...` のような CIP の記述子で始まるか
fn has_cip_head(r: &str) -> bool {
    r.starts_with('(') && r.find(")-").is_some_and(|e| e > 1 && r[1..e].chars().all(|c| c.is_ascii_digit() || "RSEZ,'".contains(c)))
}

/// アミノ酸の母体に続かないアシル基 `1-L-alanylpiperidine`, `N-(D-prolyl)...`: D/L を CIP の記述子に
/// (`1-[(2S)-alanyl]piperidine`)。ペプチド (`L-alanyl-L-alanine`) は `peptides` で済んでいる。
fn aminoacyl_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        if !lead || !(t[i..].starts_with("L-") || t[i..].starts_with("D-")) {
            i += 1;
            continue;
        }
        let (cfg, r) = aa_cfg(&t[i..]);
        let off = t.len() - r.len();
        let rl = &lc[off..];
        let hit = AA.iter().find_map(|row| {
            let y = aa_yl(row.0);
            (!y.is_empty() && rl.starts_with(&y)).then(|| (aa_desc(cfg, row), y))
        });
        let Some((d, y)) = hit else {
            i += 1;
            continue;
        };
        // アシル基の後に語の文字が続けば (`alanylglycine` などは peptides の担当) 括弧で閉じる
        let end = off + y.len();
        if d.is_empty() {
            i += 1;
            continue;
        }
        // `N-[N-acetyl-L-alanyl]glycine`, `N-[N-[(phenylmethoxy)carbonyl]-L-tyrosyl]`: 括弧の最後のアシル基なら
        // 記述子は括弧の頭に (`N-[(2S)-N-acetylalanyl]`)
        if matches!(b.get(end), Some(b')' | b']' | b'}')) && i > 0 && b[i - 1] == b'-' {
            let mut depth = 0i32;
            let mut bs = None;
            for k in (0..i).rev() {
                match b[k] {
                    b')' | b']' | b'}' => depth += 1,
                    b'(' | b'[' | b'{' if depth == 0 => {
                        bs = Some(k + 1);
                        break;
                    }
                    b'(' | b'[' | b'{' => depth -= 1,
                    b' ' | b';' if depth == 0 => break,
                    _ => {}
                }
            }
            if let Some(bs) = bs.filter(|&bs| bs < i - 1 && !t[bs..].starts_with('(') || bs < i - 1 && b[bs] == b'(' && !has_cip_head(&t[bs..])) {
                let head = &t[bs..i - 1];
                let glue = if head.ends_with(|c: char| c.is_ascii_digit() || c == '\'') { "-" } else { "" };
                // 入れ子 (`N-(1-(1-(...)-L-prolyl)-L-prolyl)`) は 1 つずつ直す
                let lit = format!("{d}{head}{glue}{}", &t[off..end]);
                let pieces = [Piece::Src(0..bs), Piece::Lit(&lit, bs), Piece::Src(end..t.len())];
                return aminoacyl_config(assemble(&n, &pieces));
            }
        }
        // `N-(4-chloro-D-phenylalanyl)`, `3-methyl-L-valyl`: 前の置換接頭語 1 つ (括弧の頭から) も中に入れる
        let mut st = i;
        let mut pre = String::new();
        if i >= 2 && b[i - 1] == b'-' {
            let ps = t[..i - 1].rfind(|c: char| !(c.is_ascii_alphanumeric() || c == ',' || c == '\'' || c == '-')).map_or(0, |k| k + 1);
            let chunk = &t[ps..i - 1];
            let head_ok = ps == 0 || matches!(b[ps - 1], b'(' | b'[' | b'{' | b' ');
            let shape = chunk.split_once('-').is_some_and(|(l, w)| {
                !l.is_empty()
                    && l.split(',').all(|x| x.chars().next().is_some_and(|c| c.is_ascii_digit()) && x.chars().all(|c| c.is_ascii_alphanumeric() || c == '\''))
                    && w.len() >= 4
                    && w.bytes().all(|c| c.is_ascii_lowercase())
                    && ["chloro", "fluoro", "bromo", "iodo", "methyl", "ethyl", "hydroxy", "nitro", "amino", "methoxy", "cyano"].iter().any(|x| w.ends_with(x))
            });
            if head_ok && shape {
                st = ps;
                pre = chunk.to_string();
            }
        }
        hits.push((st, end, format!("[{}{}{}]", d, pre, &t[off..end])));
        i = end;
    }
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

/// 3 文字略号のペプチド `H-Ser-Met-Val-Tyr-OH`, `H-DL-Val-DL-Leu-OH`, `H-Val-Arg-Lys-Gly-Tyr-NH2` を
/// `L-seryl-L-methionyl-L-valyl-L-tyrosine` にする (略号だけなら L、`DL-`・`xi` は立体なし)。
fn three_letter_peptide(n: Normalized) -> Normalized {
    // (三文字記号, アシル名, 母体名, キラルか)。`{c}` は L-/D-/DL- の位置
    const CODES: &[(&str, &str, &str, bool)] = &[
        ("Ala", "{c}alanyl", "{c}alanine", true),
        ("Arg", "{c}arginyl", "{c}arginine", true),
        ("Asn", "{c}asparaginyl", "{c}asparagine", true),
        ("Asp", "{c}aspartyl", "{c}aspartic acid", true),
        ("Cys", "{c}cysteinyl", "{c}cysteine", true),
        ("Gln", "{c}glutaminyl", "{c}glutamine", true),
        ("Glu", "{c}glutamyl", "{c}glutamic acid", true),
        ("Gly", "glycyl", "glycine", false),
        ("His", "{c}histidyl", "{c}histidine", true),
        ("Ile", "{c}isoleucyl", "{c}isoleucine", true),
        ("Leu", "{c}leucyl", "{c}leucine", true),
        ("Lys", "{c}lysyl", "{c}lysine", true),
        ("Met", "{c}methionyl", "{c}methionine", true),
        ("Phe", "{c}phenylalanyl", "{c}phenylalanine", true),
        ("Pro", "{c}prolyl", "{c}proline", true),
        ("Ser", "{c}seryl", "{c}serine", true),
        ("Thr", "{c}threonyl", "{c}threonine", true),
        ("Trp", "{c}tryptophyl", "{c}tryptophan", true),
        ("Tyr", "{c}tyrosyl", "{c}tyrosine", true),
        ("Val", "{c}valyl", "{c}valine", true),
        // 非標準の残基
        ("Nle", "{c}norleucyl", "{c}norleucine", true),
        ("Nva", "{c}norvalyl", "{c}norvaline", true),
        ("Orn", "{c}ornithyl", "{c}ornithine", true),
        ("Cit", "{c}citrullyl", "{c}citrulline", true),
        ("Cha", "3-cyclohexyl-{c}alanyl", "3-cyclohexyl-{c}alanine", true),
        ("Aib", "2-methylalanyl", "2-methylalanine", false),
        ("Sar", "sarcosyl", "sarcosine", false),
        ("Tle", "3-methyl-{c}valyl", "3-methyl-{c}valine", true),
        ("Nal", "3-(naphthalen-2-yl)-{c}alanyl", "3-(naphthalen-2-yl)-{c}alanine", true),
        ("2Nal", "3-(naphthalen-2-yl)-{c}alanyl", "3-(naphthalen-2-yl)-{c}alanine", true),
        ("1Nal", "3-(naphthalen-1-yl)-{c}alanyl", "3-(naphthalen-1-yl)-{c}alanine", true),
        ("2Thi", "3-(thiophen-2-yl)-{c}alanyl", "3-(thiophen-2-yl)-{c}alanine", true),
        ("3Pal", "3-(pyridin-3-yl)-{c}alanyl", "3-(pyridin-3-yl)-{c}alanine", true),
        ("Bpa", "4-benzoyl-{c}phenylalanyl", "4-benzoyl-{c}phenylalanine", true),
        ("betaAla", "beta-alanyl", "beta-alanine", false),
        ("bAla", "beta-alanyl", "beta-alanine", false),
        ("βAla", "beta-alanyl", "beta-alanine", false),
        ("gGlu", "{c}gamma-glutamyl", "", true),
        ("Pyr", "5-oxo-{c}prolyl", "", true),
        ("pGlu", "5-oxo-{c}prolyl", "", true),
        ("Glp", "5-oxo-{c}prolyl", "", true),
        // 側鎖の保護基 (`Ser(tBu)` は下で `Ser~tBu` にしてから引く)
        ("Ser~tBu", "O-tert-butyl-{c}seryl", "O-tert-butyl-{c}serine", true),
        ("Thr~tBu", "O-tert-butyl-{c}threonyl", "O-tert-butyl-{c}threonine", true),
        ("Tyr~tBu", "O-tert-butyl-{c}tyrosyl", "O-tert-butyl-{c}tyrosine", true),
        ("Ser~Bzl", "O-benzyl-{c}seryl", "O-benzyl-{c}serine", true),
        ("Thr~Bzl", "O-benzyl-{c}threonyl", "O-benzyl-{c}threonine", true),
        ("Tyr~Bzl", "O-benzyl-{c}tyrosyl", "O-benzyl-{c}tyrosine", true),
        ("Ser~Me", "O-methyl-{c}seryl", "O-methyl-{c}serine", true),
        ("Thr~Me", "O-methyl-{c}threonyl", "O-methyl-{c}threonine", true),
        ("Tyr~Me", "O-methyl-{c}tyrosyl", "O-methyl-{c}tyrosine", true),
        ("Cys~Trt", "S-trityl-{c}cysteinyl", "S-trityl-{c}cysteine", true),
        ("Cys~Bzl", "S-benzyl-{c}cysteinyl", "S-benzyl-{c}cysteine", true),
        ("Cys~Acm", "S-(acetamidomethyl)-{c}cysteinyl", "S-(acetamidomethyl)-{c}cysteine", true),
        ("Cys~Me", "S-methyl-{c}cysteinyl", "S-methyl-{c}cysteine", true),
        ("Cys~tBu", "S-tert-butyl-{c}cysteinyl", "S-tert-butyl-{c}cysteine", true),
        ("Ser~Ac", "O-acetyl-{c}seryl", "O-acetyl-{c}serine", true),
        ("Thr~Ac", "O-acetyl-{c}threonyl", "O-acetyl-{c}threonine", true),
        ("Tyr~Ac", "O-acetyl-{c}tyrosyl", "O-acetyl-{c}tyrosine", true),
        ("Cys~Ac", "S-acetyl-{c}cysteinyl", "S-acetyl-{c}cysteine", true),
        ("Lys~Boc", "N6-(tert-butoxycarbonyl)-{c}lysyl", "N6-(tert-butoxycarbonyl)-{c}lysine", true),
        ("Lys~Z", "N6-[(benzyloxy)carbonyl]-{c}lysyl", "N6-[(benzyloxy)carbonyl]-{c}lysine", true),
        ("Lys~Ac", "N6-acetyl-{c}lysyl", "N6-acetyl-{c}lysine", true),
        ("Lys~Fmoc", "N6-[(9H-fluoren-9-ylmethoxy)carbonyl]-{c}lysyl", "N6-[(9H-fluoren-9-ylmethoxy)carbonyl]-{c}lysine", true),
        ("Orn~Boc", "N5-(tert-butoxycarbonyl)-{c}ornithyl", "N5-(tert-butoxycarbonyl)-{c}ornithine", true),
        ("Orn~Z", "N5-[(benzyloxy)carbonyl]-{c}ornithyl", "N5-[(benzyloxy)carbonyl]-{c}ornithine", true),
    ];
    // 慣用名のない残基: (記号, N 末端のアシル, 他の残基が付いたアシル, 母体の語幹, 語尾の型, L の記述子, D の記述子)
    // `{I}` は前の残基のアシル (`(L-alanyl)`), `{J}` は括弧なし。語尾の型 0: -anoic acid, 1: -carboxylic acid, 2: -acetic acid
    const SYS: &[(&str, &str, &str, &str, u8, &str, &str)] = &[
        ("Abu", "2-aminobutanoyl", "2-[{I}amino]butanoyl", "2-[{I}amino]butan", 0, "(2S)-", "(2R)-"),
        ("hPhe", "2-amino-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutan", 0, "(2S)-", "(2R)-"),
        ("Hph", "2-amino-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutanoyl", "2-[{I}amino]-4-phenylbutan", 0, "(2S)-", "(2R)-"),
        ("Dab", "2,4-diaminobutanoyl", "4-amino-2-[{I}amino]butanoyl", "4-amino-2-[{I}amino]butan", 0, "(2S)-", "(2R)-"),
        ("Dap", "2,3-diaminopropanoyl", "3-amino-2-[{I}amino]propanoyl", "3-amino-2-[{I}amino]propan", 0, "(2S)-", "(2R)-"),
        ("Dpr", "2,3-diaminopropanoyl", "3-amino-2-[{I}amino]propanoyl", "3-amino-2-[{I}amino]propan", 0, "(2S)-", "(2R)-"),
        // penicillamine: L は CIP で R (3 位の S が順位を変える)
        ("Pen", "2-amino-3-methyl-3-sulfanylbutanoyl", "3-methyl-2-[{I}amino]-3-sulfanylbutanoyl", "3-methyl-2-[{I}amino]-3-sulfanylbutan", 0, "(2R)-", "(2S)-"),
        ("Phg", "2-amino-2-phenylacetyl", "2-[{I}amino]-2-phenylacetyl", "2-[{I}amino]-2-phenylacet", 2, "(2S)-", "(2R)-"),
        ("aThr", "2-amino-3-hydroxybutanoyl", "3-hydroxy-2-[{I}amino]butanoyl", "3-hydroxy-2-[{I}amino]butan", 0, "(2S,3S)-", "(2R,3R)-"),
        ("aIle", "2-amino-3-methylpentanoyl", "3-methyl-2-[{I}amino]pentanoyl", "3-methyl-2-[{I}amino]pentan", 0, "(2S,3R)-", "(2R,3S)-"),
        ("Ac3c", "1-aminocyclopropane-1-carbonyl", "1-[{I}amino]cyclopropane-1-carbonyl", "1-[{I}amino]cyclopropane-1-carbox", 1, "", ""),
        ("Ac4c", "1-aminocyclobutane-1-carbonyl", "1-[{I}amino]cyclobutane-1-carbonyl", "1-[{I}amino]cyclobutane-1-carbox", 1, "", ""),
        ("Ac5c", "1-aminocyclopentane-1-carbonyl", "1-[{I}amino]cyclopentane-1-carbonyl", "1-[{I}amino]cyclopentane-1-carbox", 1, "", ""),
        ("Ac6c", "1-aminocyclohexane-1-carbonyl", "1-[{I}amino]cyclohexane-1-carbonyl", "1-[{I}amino]cyclohexane-1-carbox", 1, "", ""),
        ("Hyp", "4-hydroxypyrrolidine-2-carbonyl", "1-[{J}]-4-hydroxypyrrolidine-2-carbonyl", "1-[{J}]-4-hydroxypyrrolidine-2-carbox", 1, "(2S,4R)-", ""),
    ];
    // N 末端の保護基
    const CAPS: &[(&str, &str, &str)] = &[
        ("H", "", ""),
        ("Ac", "N-acetyl-", "acetyl"),
        ("Boc", "N-(tert-butoxycarbonyl)-", "tert-butoxycarbonyl"),
        ("Z", "N-[(benzyloxy)carbonyl]-", "(benzyloxy)carbonyl"),
        ("Cbz", "N-[(benzyloxy)carbonyl]-", "(benzyloxy)carbonyl"),
        ("Fmoc", "N-[(9H-fluoren-9-ylmethoxy)carbonyl]-", "(9H-fluoren-9-ylmethoxy)carbonyl"),
        ("BOC", "N-(tert-butoxycarbonyl)-", "tert-butoxycarbonyl"),
        ("Suc", "N-(3-carboxypropanoyl)-", "3-carboxypropanoyl"),
        ("Bz", "N-benzoyl-", "benzoyl"),
        ("Tos", "N-(4-methylbenzenesulfonyl)-", "4-methylbenzenesulfonyl"),
        ("Ts", "N-(4-methylbenzenesulfonyl)-", "4-methylbenzenesulfonyl"),
        ("Trt", "N-trityl-", "trityl"),
        // `deamino-Cys` (N 末端の 3-sulfanylpropanoyl; 下で `deamino~Cys` にする)
        ("deamino~Cys", "N-(3-sulfanylpropanoyl)-", "3-sulfanylpropanoyl"),
    ];
    // C 末端: (記号, 前に付ける語, 母体の語尾の形)
    // 0 = 酸, 1 = アミド, 2 = エステル (`methyl ...ate`), 3 = N-メチルアミド, 4 = ヒドラジド
    const ENDS: &[(&str, &str, u8)] = &[
        ("OH", "", 0),
        ("NH2", "", 1),
        ("OMe", "methyl ", 2),
        ("OEt", "ethyl ", 2),
        ("OBzl", "benzyl ", 2),
        ("OBn", "benzyl ", 2),
        ("OtBu", "tert-butyl ", 2),
        ("OCH3", "methyl ", 2),
        ("NHMe", "N-methyl-", 3),
        ("NHEt", "N-ethyl-", 3),
        ("pNA", "N-(4-nitrophenyl)-", 3),
        ("AMC", "N-(4-methyl-2-oxo-2H-chromen-7-yl)-", 3),
        ("MNA", "N-(4-methoxynaphthalen-2-yl)-", 3),
        ("NHNH2", "", 4),
    ];
    // 塩・溶媒の後置 (`.TFA`, `-hydrochloride`, ` acetate`): 別の成分に
    const SALTS: &[(&str, &str)] = &[
        ("TFA", "2,2,2-trifluoroacetic acid"),
        ("HCl", "chlorane"),
        ("hydrochloride", "chlorane"),
        ("HBr", "bromane"),
        ("H2O", "oxidane"),
        ("acetate", "acetic acid"),
        ("AcOH", "acetic acid"),
        ("CH3CO2H", "acetic acid"),
    ];
    let full = n.text.clone();
    let mut salt = "";
    let mut t = full.clone();
    for &(k, v) in SALTS {
        for sep in ['.', '-', ' '] {
            if let Some(x) = full.strip_suffix(k).and_then(|x| x.strip_suffix(sep)) {
                if !x.contains([' ', '.']) {
                    t = x.to_string();
                    salt = v;
                }
            }
        }
    }
    // `N(Me)Phe`: N-メチルの残基 (括弧を外して印を付ける)
    let mut t = t.replace("N(Me)", "Nme");
    if let Some(r) = t.strip_prefix("deamino-Cys-") {
        t = format!("deamino~Cys-{r}");
    }
    // 環の置換基 `Phe(4-Cl)`, `Tyr(3,5-diI)`, `Trp(5-F)` → `Phe@4^Cl`, `Tyr@3%5^diI`
    for aa in ["Phe", "Tyr", "Trp"] {
        let open = format!("{aa}(");
        let mut from = 0;
        while let Some(off) = t[from..].find(&open) {
            let i = from + off;
            let st = i + open.len();
            let Some(cl) = t[st..].find(')') else { break };
            let inner = t[st..st + cl].to_string();
            let ok = inner.split_once('-').is_some_and(|(l, g)| {
                !l.is_empty() && l.split(',').all(|x| x.len() == 1 && x.as_bytes()[0].is_ascii_digit()) && !g.is_empty() && g.bytes().all(|c| c.is_ascii_alphanumeric())
            });
            if !ok {
                from = st;
                continue;
            }
            let enc = format!("{aa}@{}", inner.replace('-', "^").replace(',', "%"));
            t = format!("{}{}{}", &t[..i], enc, &t[st + cl + 1..]);
            from = i + enc.len();
        }
    }
    for (aa, pg) in [
        ("Ser", "tBu"), ("Thr", "tBu"), ("Tyr", "tBu"), ("Cys", "tBu"),
        ("Ser", "Bzl"), ("Thr", "Bzl"), ("Tyr", "Bzl"), ("Cys", "Bzl"),
        ("Ser", "Bn"), ("Thr", "Bn"), ("Tyr", "Bn"), ("Cys", "Bn"),
        ("Ser", "Me"), ("Thr", "Me"), ("Tyr", "Me"), ("Cys", "Me"),
        ("Ser", "Ac"), ("Thr", "Ac"), ("Tyr", "Ac"), ("Cys", "Ac"),
        ("Cys", "Trt"), ("Cys", "Acm"),
        ("Lys", "Boc"), ("Lys", "Z"), ("Lys", "Cbz"), ("Lys", "Ac"), ("Lys", "Fmoc"), ("Orn", "Boc"), ("Orn", "Z"), ("Orn", "Cbz"),
    ] {
        let pg2 = match pg {
            "Bn" => "Bzl",
            "Cbz" => "Z",
            x => x,
        };
        // PubChem は側鎖の基を `Lys(Cbz)(Cbz)` と 2 度書くことがある (1 つ)
        t = t.replace(&format!("{aa}({pg})({pg})"), &format!("{aa}({pg})"));
        t = t.replace(&format!("{aa}({pg})"), &format!("{aa}~{pg2}"));
    }
    if t.contains([' ', ',', '(', '[', '.']) || !t.contains('-') {
        return n;
    }
    let mut toks: Vec<&str> = t.split('-').collect();
    let mut cap = ("", "", "");
    if let Some(&c) = CAPS.iter().find(|c| c.0 == toks[0]) {
        cap = c;
        toks.remove(0);
    }
    let mut end = ("", "", 0u8);
    if let Some(&e) = toks.last().and_then(|l| ENDS.iter().find(|e| e.0 == *l)) {
        end = e;
        toks.pop();
    }
    let explicit = !cap.0.is_empty() || !end.0.is_empty();
    // 残基: 慣用名のもの (アシル名, 母体名) と、慣用名のないもの (SYS の行と記述子)
    enum Res {
        Trivial(String, String),
        Sys(&'static (&'static str, &'static str, &'static str, &'static str, u8, &'static str, &'static str), &'static str),
    }
    let mut res: Vec<Res> = Vec::new();
    let mut nme: Vec<bool> = Vec::new();
    let mut cfg = "L-";
    let mut set = false;
    for tok in toks {
        match tok {
            "D" | "L" | "DL" => {
                cfg = match tok {
                    "D" => "D-",
                    "L" => "L-",
                    _ => "DL-",
                };
                set = true;
            }
            _ => {
                let (me, tok) = match tok.strip_prefix("Nme") {
                    Some(x) if !x.is_empty() => (true, x),
                    _ => (false, tok),
                };
                nme.push(me);
                // `DVal`, `DAla` (D- を詰めたもの), `xiIle`
                let (c, code) = if let Some(x) = tok.strip_prefix("xi") {
                    ("DL-", x)
                } else if let Some(x) = tok.strip_prefix('D').filter(|x| x.len() >= 3 && x.starts_with(|c: char| c.is_ascii_uppercase())) {
                    ("D-", x)
                } else {
                    (cfg, tok)
                };
                if let Some(row) = SYS.iter().find(|r| r.0 == code) {
                    let d = match c {
                        "L-" => row.5,
                        "D-" => row.6,
                        _ => "",
                    };
                    // 記述子のない (アキラルな) 残基のほかは、D/L の記述子が要る
                    if d.is_empty() && c != "DL-" && !row.5.is_empty() {
                        return n;
                    }
                    res.push(Res::Sys(row, d));
                } else if let Some((aa, enc)) = code.split_once('@') {
                    // 環の置換基付きの Phe/Tyr/Trp
                    let Some((locs, grp)) = enc.split_once('^') else { return n };
                    let locs = locs.replace('%', ",");
                    let k = locs.split(',').count();
                    let (mult, g) = match k {
                        1 => ("", grp),
                        2 => ("di", grp.strip_prefix("di").unwrap_or(grp)),
                        3 => ("tri", grp.strip_prefix("tri").unwrap_or(grp)),
                        _ => return n,
                    };
                    let gname = match g {
                        "Cl" => "chloro",
                        "F" => "fluoro",
                        "Br" => "bromo",
                        "I" => "iodo",
                        "NO2" => "nitro",
                        "Me" => "methyl",
                        "OMe" => "methoxy",
                        "NH2" => "amino",
                        "CN" => "cyano",
                        "OH" => "hydroxy",
                        "CF3" => "(trifluoromethyl)",
                        "tBu" => "tert-butyl",
                        "Ph" => "phenyl",
                        "Et" => "ethyl",
                        _ => return n,
                    };
                    let mult = if gname.starts_with('(') && !mult.is_empty() { if k == 2 { "bis" } else { "tris" } } else { mult };
                    let stem = match aa {
                        "Phe" => ("phenylalanyl", "phenylalanine"),
                        "Tyr" => ("tyrosyl", "tyrosine"),
                        _ => ("tryptophyl", "tryptophan"),
                    };
                    let c = if c != "DL-" { c } else { "" };
                    res.push(Res::Trivial(format!("{locs}-{mult}{gname}-{c}{}", stem.0), format!("{locs}-{mult}{gname}-{c}{}", stem.1)));
                } else {
                    let Some(&(_, yl, parent, chiral)) = CODES.iter().find(|r| r.0 == code) else { return n };
                    // DL- は立体を書かない形と同じ (入れ子の中の `3-cyclohexyl-DL-alanyl` は読めない)
                    let c = if chiral && c != "DL-" { c } else { "" };
                    res.push(Res::Trivial(yl.replace("{c}", c), parent.replace("{c}", c)));
                }
                cfg = "L-";
                set = false;
            }
        }
    }
    // 記号だけの並び (`Val-Tyr-Val`, `His-Val`) は 2 残基以上 (どの語も略号のときだけここまで来る)
    // 1 残基は `Ac-Ala-NH2`, `H-Thr-OH` (保護基と末端の両方)、`Boc-Trp` (H 以外の保護基)
    let _ = explicit;
    let single_ok = res.len() == 1 && (!cap.0.is_empty() && !end.0.is_empty() || !cap.1.is_empty());
    if set || res.is_empty() || res.len() < 2 && !single_ok {
        return n;
    }
    // ヒドラジドの官能種類名では保護基の N が決まらない
    if end.2 == 4 && !cap.1.is_empty() {
        return n;
    }
    let any_nme = nme.iter().any(|&b| b);
    if any_nme && res.iter().zip(&nme).any(|(r, &m)| m && !matches!(r, Res::Trivial(y, _) if !y.contains("prolyl"))) {
        return n;
    }
    // N 末端にしか来ない残基 (pyroglutamyl, gamma-glutamyl は母体にしない)
    let last = res.len() - 1;
    if let Res::Trivial(_, p) = &res[last] {
        if p.is_empty() || p.ends_with(" acid") && end.2 != 0 {
            return n;
        }
    }
    if matches!(&res[0], Res::Trivial(y, _) if y.contains("oxo-") && !cap.1.is_empty()) {
        return n;
    }
    // 入れ子の N-アシル名を内側から組む: `N2-[N-[N-acetyl-L-alanyl]-L-prolyl]-L-alaninamide`
    // (`2-methylalanyl` のような接頭語付きの残基でも外側の N が決まる)
    let join = |loc: &str, inner: &str, word: &str| -> String {
        let sep = if word.starts_with(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '(') { "-" } else { "" };
        format!("{loc}[{inner}]{sep}{word}")
    };
    let n_loc = |word: &str, amide: bool| -> &'static str {
        if word.starts_with("N6-") || word.starts_with("N5-") {
            "N2-"
        } else if word.ends_with("prolyl") || word.ends_with("proline") || word.ends_with("prolinamide") || word.ends_with("prolinate") {
            "1-"
        } else if amide {
            "N2-"
        } else {
            "N-"
        }
    };
    // 慣用名のない残基のアシル: 前の残基 (なければ保護基) を {I}/{J} に
    let sys_acyl = |row: &(&str, &str, &str, &str, u8, &str, &str), d: &str, inner: Option<&str>| -> String {
        match inner {
            None => format!("{d}{}", row.1),
            Some(i) => format!("{d}{}", row.2.replace("{I}", &format!("({i})")).replace("{J}", i)),
        }
    };
    let amide = matches!(end.2, 1 | 3);
    let mut out = String::new();
    if end.2 == 2 {
        out.push_str(end.1);
    }
    let all_trivial = res.iter().all(|r| matches!(r, Res::Trivial(..)));
    let trivial_parent = |p: &str| -> String {
        match end.2 {
            0 => p.to_string(),
            1 => format!("{}amide", p.trim_end_matches('e')),
            3 => format!("{}{}amide", end.1, p.trim_end_matches('e')),
            2 => format!("{}ate", p.trim_end_matches('e')),
            _ => format!("{p} hydrazide"),
        }
    };
    // 接頭語付きの残基 (`2-methylalanyl`, `3-cyclohexyl-L-alanyl`, `beta-alanyl`) が 2 番目以降になければ平らな並び
    // (`N-acetyl-L-alanyl-L-prolyl-L-alaninamide`; 入れ子は後の peptides で作る)
    let plain = |y: &str| {
        let y = y.trim_start_matches("DL-").trim_start_matches("L-").trim_start_matches("D-");
        !y.contains(['-', '('])
    };
    let flat = !any_nme && all_trivial && end.2 != 3 && res[1..].iter().all(|r| matches!(r, Res::Trivial(y, _) if plain(y)));
    if flat {
        let Res::Trivial(_, p) = &res[last] else { return n };
        let parent = trivial_parent(p);
        if res.len() == 1 {
            out.push_str(&cap.1.replacen("N-", n_loc(&parent, amide), 1));
        } else {
            out.push_str(cap.1);
            for r in &res[..last] {
                if let Res::Trivial(y, _) = r {
                    out.push_str(y);
                    out.push('-');
                }
            }
        }
        out.push_str(&parent);
        if !salt.is_empty() {
            out = format!("{out}; {salt}");
        }
        return assemble(&n, &[Piece::Lit(&out, 0)]);
    }
    // 入れ子: 内側から
    let mut inner: Option<String> = (!cap.2.is_empty()).then(|| cap.2.to_string());
    // `N-methyl-N-[...]-L-phenylalanyl`
    let me_join = |loc: &str, inner: Option<&String>, word: &str, me: bool| -> String {
        match (inner, me) {
            (None, false) => word.to_string(),
            (None, true) => format!("{loc}methyl-{word}"),
            (Some(i), false) => join(loc, i, word),
            (Some(i), true) => format!("{loc}methyl-{}", join(loc, i, word)),
        }
    };
    for (k, r) in res[..last].iter().enumerate() {
        let acyl = match r {
            Res::Trivial(y, _) => me_join(n_loc(y, false), inner.as_ref(), y, nme[k]),
            Res::Sys(row, d) => sys_acyl(row, d, inner.as_deref()),
        };
        inner = Some(acyl);
    }
    match &res[last] {
        Res::Trivial(_, p) => {
            let parent = trivial_parent(p);
            out.push_str(&me_join(n_loc(&parent, amide), inner.as_ref(), &parent, nme[last]));
        }
        Res::Sys(row, d) => {
            let Some(i) = inner.as_deref() else { return n };
            if end.2 == 3 {
                return n;
            }
            let ending = match (row.4, end.2) {
                (0, 0) => "oic acid",
                (1, 0) => "ylic acid",
                (2, 0) => "ic acid",
                (_, 1) => "amide",
                (0 | 1, 2) => "ylate",
                (2, 2) => "ate",
                _ => "ohydrazide",
            };
            let ending = if row.4 == 0 && end.2 == 2 { "oate" } else { ending };
            let stem = row.3.replace("{I}", &format!("({i})")).replace("{J}", i);
            out.push_str(&format!("{d}{stem}{ending}"));
        }
    }
    if !salt.is_empty() {
        out = format!("{out}; {salt}");
    }
    assemble(&n, &[Piece::Lit(&out, 0)])
}

/// ペプチド `L-alanyl-L-alanine`, `glycylglycine` を入れ子の N-アシルに直す:
/// `(2S)-N-[(2S)-alanyl]alanine`。
fn peptides(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lc = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let mut i = 0;
    while i < b.len() {
        // `N-acetylalanyl-alanine` の alanyl のように接頭語に続くこともある
        // `N-(tert-butoxycarbonyl)glycyl-...` の閉じ括弧の後も
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ' | b')' | b']') || b[i - 1].is_ascii_lowercase();
        if !lead {
            i += 1;
            continue;
        }
        // 残基の並び
        let mut pos = i;
        let mut yls: Vec<(String, String)> = Vec::new(); // (記述子, アシル名)
        let mut parent: Option<(String, usize)> = None;
        // 残基と母体の間の側鎖の接頭語 (`O-benzyl-`) の範囲
        let mut mid: Option<(usize, usize)> = None;
        loop {
            let (cfg, r) = aa_cfg(&t[pos..]);
            let off = t.len() - r.len();
            let r = &lc[off..];
            let yl = AA.iter().find_map(|row| {
                let y = aa_yl(row.0);
                (!y.is_empty() && r.starts_with(&y)).then(|| (aa_desc(cfg, row), y))
            });
            if let Some((d, y)) = yl {
                let mut q = off + y.len();
                if t[q..].starts_with('-') {
                    q += 1;
                }
                yls.push((d, y));
                pos = q;
                continue;
            }
            let find_parent = |cfg: char, r: &str| {
                AA.iter().find_map(|row| {
                    let rr = r.strip_prefix(row.0)?;
                    let tail = ["ic acid", "ate", "amide", "e", ""].iter().find_map(|e| rr.strip_prefix(e))?;
                    tail.chars()
                        .next()
                        .is_none_or(|c| matches!(c, ' ' | ')' | ']' | '}' | ',' | ';'))
                        .then(|| (aa_desc(cfg, row), t.len() - tail.len()))
                })
            };
            if !yls.is_empty() {
                parent = find_parent(cfg, r);
                // `glycyl-O-benzyl-L-tyrosinate`, `alanyl-S-benzyl-L-cysteine`: 母体の側鎖の接頭語を挟む
                if parent.is_none() {
                    let el = t[pos..].bytes().take_while(|c| matches!(c, b'O' | b'S' | b'N')).count();
                    let dg = t[pos + el..].bytes().take_while(|c| c.is_ascii_digit()).count();
                    if el == 1 && t[pos + el + dg..].starts_with('-') {
                        let w0 = pos + el + dg + 1;
                        for (k, _) in t[w0..].match_indices('-') {
                            let word = &t[w0..w0 + k];
                            // `N-(4-nitrophenyl)-L-alaninamide`: 括弧で始まり釣り合って閉じた語も
                            let paren = word.starts_with(['(', '['])
                                && word.ends_with([')', ']'])
                                && word.bytes().fold(0i32, |d, c| match c {
                                    b'(' | b'[' | b'{' => d + 1,
                                    b')' | b']' | b'}' => d - 1,
                                    _ => d,
                                }) == 0;
                            if !paren && word.contains(['(', '[']) {
                                continue;
                            }
                            if word.is_empty() || !paren && !word.bytes().all(|c| c.is_ascii_lowercase() || c == b'-') {
                                break;
                            }
                            let q2 = w0 + k + 1;
                            let (cfg2, r2) = aa_cfg(&t[q2..]);
                            let off2 = t.len() - r2.len();
                            if let Some(pp) = find_parent(cfg2, &lc[off2..]) {
                                mid = Some((pos, q2));
                                parent = Some(pp);
                                pos = q2;
                                break;
                            }
                        }
                    }
                }
            }
            break;
        }
        let Some((pdesc, pend)) = parent else {
            i += 1;
            continue;
        };
        // 範囲の先頭: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut start = 0;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b';' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                _ => {}
            }
        }
        let parent_text = {
            let (_, r) = aa_cfg(&t[pos..pend]);
            r.to_string()
        };
        // CAS の転置 `Alanine, 3-phenyl-N-tryptophyl-` (= 3-phenyl-N-tryptophylAlanine): `N-` の前の接頭語は母体のもの
        let mut pre_start = start;
        let mut head = "";
        if i >= start + 3 && t[start..i].ends_with("-N-") && !t[start..i - 3].contains(['(', '[', ' ']) {
            head = &t[start..i - 2];
            pre_start = i - 2;
        }
        let mut r = pdesc + head;
        // 一番外の N は母体のもの: アミド (`glycyl-L-tyrosinamide`) では alpha の N は N2 (N はアミドの N)
        // prolinamide の環の N は 1 位
        let pl = parent_text.to_ascii_lowercase();
        let outer = if pl.ends_with("prolinamide") { "1-[" } else if pl.ends_with("amide") { "N2-[" } else { "N-[" };
        for (k, (d, _)) in yls.iter().skip(1).rev().enumerate() {
            r.push_str(if k == 0 { outer } else { "N-[" });
            r.push_str(d);
        }
        r.push_str(if yls.len() == 1 { outer } else { "N-[" });
        r.push_str(&yls[0].0);
        // `N-alanylglycine`: 先頭の N- は母体の N (外側の N-[ と同じ)
        if &t[pre_start..i] != "N-" {
            r.push_str(&t[pre_start..i]);
        }
        r.push_str(&yls[0].1);
        r.push(']');
        for (_, y) in yls.iter().skip(1) {
            r.push_str(y);
            r.push(']');
        }
        if let Some((m0, m1)) = mid {
            r.push('-');
            r.push_str(t[m0..m1].trim_end_matches('-'));
        }
        r.push_str(&parent_text);
        let pieces = [Piece::Src(0..start), Piece::Lit(&r, start), Piece::Src(pend..b.len())];
        return peptides(assemble(&n, &pieces));
    }
    n
}

/// アミノ酸の `L-`/`D-` (Fischer) を CIP の記述子に直し、その母体の範囲の先頭に置く:
/// `N-acetyl-L-leucine` → `(S)-N-acetylleucine`, `L-threonine` → `(2S,3R)-threonine`。
/// `DL-` は外す。
fn amino_acid_config(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut edits: Vec<(usize, usize, String)> = Vec::new(); // (挿入位置, 消す範囲の始め, 記述子)
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        let (cfg, len) = if t[i..].starts_with("DL-") {
            ('X', 3)
        } else if t[i..].starts_with("L-") {
            ('L', 2)
        } else if t[i..].starts_with("D-") {
            ('D', 2)
        } else {
            i += 1;
            continue;
        };
        if !lead {
            i += 1;
            continue;
        }
        let lc = t[i + len..].to_ascii_lowercase();
        let rest = lc.as_str();
        let hit = AA.iter().find_map(|&(stem, l, d)| {
            let r = rest.strip_prefix(stem)?;
            let tail = ["ic acid", "ate", "amide", "e", ""].iter().find_map(|e| r.strip_prefix(e))?;
            tail.chars().next().is_none_or(|c| matches!(c, ' ' | ')' | ']' | '}' | ',' | ';')).then_some(if cfg == 'L' { l } else { d })
        });
        let Some(desc) = hit else {
            i += 1;
            continue;
        };
        // 範囲の先頭: 閉じていない括弧の直後か語の先頭
        let mut depth = 0i32;
        let mut start = 0;
        for k in (0..i).rev() {
            match b[k] {
                b')' | b']' | b'}' => depth += 1,
                b'(' | b'[' | b'{' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                b'(' | b'[' | b'{' => depth -= 1,
                b' ' | b';' if depth == 0 => {
                    start = k + 1;
                    break;
                }
                _ => {}
            }
        }
        let desc = if cfg == 'X' || desc.is_empty() { String::new() } else { format!("({desc})-") };
        edits.push((start, i, desc));
        i += len;
    }
    if edits.is_empty() {
        return n;
    }
    // 同じ範囲に 2 つあれば (ペプチドの `L-alanyl-L-alanine` など) 記述子は付けない
    let mut pieces: Vec<Piece> = Vec::new();
    let mut last = 0;
    let starts: Vec<usize> = edits.iter().map(|e| e.0).collect();
    // 範囲の先頭にすでに立体の記述子 `(2S)-` があればそのまま
    let has_stereo = |s: usize| {
        let r = &t[s..];
        r.starts_with('(')
            && r.find(")-").is_some_and(|e| e > 1 && r[1..e].chars().all(|c| c.is_ascii_digit() || "RSEZ,'".contains(c)))
    };
    // `(4R)-4-hydroxy-L-proline` → `(2S,4R)-`: 範囲の先頭の記述子に α 炭素の分がなければ足す
    let merges: Vec<Option<String>> = edits
        .iter()
        .map(|(start, _, desc)| {
            let dup = starts.iter().filter(|&&s| s == *start).count() > 1;
            if desc.is_empty() || dup || !has_stereo(*start) || !desc.starts_with("(2") {
                return None;
            }
            let inner = &desc[1..desc.len() - 2];
            let e = t[*start..].find(")-")? + start;
            let stem = |x: &str| x.trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
            let have: Vec<String> = t[start + 1..e].split(',').map(stem).collect();
            inner.split(',').all(|x| !have.contains(&stem(x))).then(|| format!("{inner},"))
        })
        .collect();
    for (k, (start, at, desc)) in edits.iter().enumerate() {
        let dup = starts.iter().filter(|&&s| s == *start).count() > 1;
        let len = if t[*at..].starts_with("DL-") { 3 } else { 2 };
        if !desc.is_empty() && !dup && !has_stereo(*start) {
            pieces.push(Piece::Src(last..*start));
            pieces.push(Piece::Lit(desc, *start));
            last = *start;
        } else if let Some(lit) = &merges[k] {
            pieces.push(Piece::Src(last..start + 1));
            pieces.push(Piece::Lit(lit, start + 1));
            last = start + 1;
        }
        pieces.push(Piece::Src(last..*at));
        last = at + len;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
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

/// CAS の見出しの区切りの空白の抜け `Cholestan-6-one,3-hydroxy-, (3b,5a)-`: 語 (小文字 2 字) の後の
/// `,` + 数字は区切り (ロカントの並び `3,17` や `4a,8a` は数字の後)。後の部分がハイフンで終わるときだけ。
fn cas_comma_space(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    if !t.contains(", ") {
        return n;
    }
    let mut at = vec![];
    for i in 2..b.len().saturating_sub(1) {
        let depth: i32 = b[..i].iter().map(|&c| matches!(c, b'(' | b'[' | b'{') as i32 - matches!(c, b')' | b']' | b'}') as i32).sum();
        // `alpha,3,3-trimethyl` (CAS の鎖の位置) は区切りでない
        let word_start = t[..i].rfind(|c: char| !c.is_ascii_alphabetic()).map_or(0, |k| k + 1);
        let greek = matches!(&t[word_start..i], "alpha" | "beta" | "gamma" | "delta" | "epsilon" | "omega");
        if depth == 0 && !greek && b[i] == b',' && b[i - 1].is_ascii_lowercase() && b[i - 2].is_ascii_lowercase() && b[i + 1].is_ascii_digit() {
            // 次の区切りまでがハイフンで終わる部分 (置換基の部分)
            let rest = &t[i + 1..];
            let seg = rest.find(", ").map_or(rest, |e| &rest[..e]);
            if seg.ends_with('-') && !seg.contains(' ') {
                at.push(i + 1);
            }
        }
    }
    if at.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for &p in &at {
        pieces.push(Piece::Src(last..p));
        pieces.push(Piece::Lit(" ", p));
        last = p;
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

/// CAS の糖・ヌクレオシド `3',5'-bis-O-[(...)silyl]`, `2',3',5'-tri-O-acetyl`: 倍数の後の `O-` を
/// ロカントに付ける (`O3',O5'-bis[...]`)。
fn sugar_o_locants(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // `1,2:5,6-di-O-isopropylidene` → `O1,O2-isopropylidene-O5,O6-isopropylidene`: 対ごとに橋かけの基
    for i in 0..b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' '))) {
            continue;
        }
        let r = &t[i..];
        let Some(dash) = r.find("-di-O-").or_else(|| r.find("-Di-O-")).or_else(|| r.find("-bis-O-")) else { continue };
        let pairs: Vec<Vec<&str>> = r[..dash].split(':').map(|p| p.split(',').collect()).collect();
        if pairs.len() != 2 || !pairs.iter().all(|p| p.len() == 2 && p.iter().all(|l| !l.is_empty() && l.bytes().all(|c| c.is_ascii_digit()))) {
            continue;
        }
        let gst = i + dash + if r[dash..].starts_with("-di-") || r[dash..].starts_with("-Di-") { 6 } else { 7 };
        // 基の語: 括弧の外の次の `-` まで
        let mut d = 0i32;
        let mut ge = None;
        for (k, c) in t[gst..].char_indices() {
            match c {
                '(' | '[' | '{' => d += 1,
                ')' | ']' | '}' => d -= 1,
                '-' if d == 0 => {
                    ge = Some(gst + k);
                    break;
                }
                _ => {}
            }
        }
        let Some(ge) = ge else { continue };
        let g = &t[gst..ge];
        if !g.ends_with("ylidene") && !g.ends_with("ylidene)") {
            continue;
        }
        let lit = format!("O{},O{}-{g}-O{},O{}-{g}", pairs[0][0], pairs[0][1], pairs[1][0], pairs[1][1]);
        return sugar_o_locants(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(ge..t.len())]));
    }
    let mut pieces = vec![];
    let mut lits: Vec<(String, usize, usize)> = vec![]; // (文字列, 始め, 終わり)
    let mut i = 0;
    while i < b.len() {
        // ロカント列の始まり
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        if !lead || !b[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let mut q = i;
        let mut locs: Vec<&str> = vec![];
        loop {
            let st = q;
            while q < b.len() && b[q].is_ascii_digit() {
                q += 1;
            }
            let d = q;
            while q < b.len() && b[q] == b'\'' {
                q += 1;
            }
            // 単糖 (`2,3,4,6-tetra-O-acetyl`) はプライムなし
            if d == st {
                locs.clear();
                break;
            }
            locs.push(&t[st..q]);
            if b.get(q) == Some(&b',') {
                q += 1;
                continue;
            }
            break;
        }
        if locs.len() < 2 || b.get(q) != Some(&b'-') {
            i += 1;
            continue;
        }
        let rest = &t[q + 1..];
        // `2,3-O-isopropylidene`, `4,6-O-benzylidene`: 倍数のない 2 つの O の位置 = 2 つの O を橋かけする 1 つの基
        if locs.len() == 2 && rest.starts_with("O-") && !locs.iter().any(|l| l.contains('\'')) {
            let ls = format!("O{},O{}", locs[0], locs[1]);
            lits.push((ls, i, q + 2));
            i = q + 3;
            continue;
        }
        let Some(m) = ["di", "tri", "tetra", "bis", "tris", "tetrakis"].iter().find(|m| rest.starts_with(&format!("{m}-O-"))) else {
            i = q;
            continue;
        };
        let lits_s = format!("{}-{m}", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
        let end = q + 1 + m.len() + 3;
        // `bis-O-[...]`, `di-O-acetyl`: 括弧のない倍数は続けて書く
        lits.push((lits_s, i, end));
        i = end;
    }
    if lits.is_empty() {
        return n;
    }
    let mut last = 0;
    for (k, (_, st, en)) in lits.iter().enumerate() {
        pieces.push(Piece::Src(last..*st));
        pieces.push(Piece::Lit(&lits[k].0, *st));
        last = *en;
    }
    pieces.push(Piece::Src(last..b.len()));
    assemble(&n, &pieces)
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

/// CAS の `3,4-dihydro-1(2H)-quinolinyl` = `3,4-dihydro-2H-quinolin-1-yl` (付加水素付きの環の基)。
fn cas_added_h_yl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    // (ロカントの始め, 付加水素, 語幹の始め, 語幹の終わり, ロカント)
    let mut edits: Vec<(usize, String, usize, usize, String)> = vec![];
    let mut skip_to: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < b.len() {
        if !b[i].is_ascii_digit() || i > 0 && !matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ') {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_lowercase() && b.get(j + 1) == Some(&b'(') {
            j += 1;
        }
        let Some(rest) = t[j..].strip_prefix('(') else {
            i = j.max(i + 1);
            continue;
        };
        let Some(close) = rest.find(')') else { break };
        let h = &rest[..close];
        let hok = h.len() >= 2 && h.len() <= 4 && h.ends_with('H') && h[..h.len() - 1].bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase());
        let ws = j + 1 + close + 1;
        if !hok || b.get(ws) != Some(&b'-') {
            i = j + 1;
            continue;
        }
        let ws = ws + 1;
        let wl = t[ws..].bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let w = &t[ws..ws + wl];
        // `octahydro-1(2H)-quinolin-1-yl` → octahydro-2H-quinolin-1-yl;
        // `4-phenyl-1(2H)-phthalazinon-2-yl` → 4-phenyl-1-oxophthalazin-2(1H)-yl
        let after = &t[ws + wl..];
        let yl_loc = after.strip_prefix('-').and_then(|r| {
            let d = r.bytes().take_while(|c| c.is_ascii_digit()).count();
            (d > 0 && r[d..].starts_with("-yl") && !r[d + 3..].starts_with(|c: char| c.is_ascii_lowercase() && c != 'i' && c != 'a' && c != 'm' && c != 'o' && c != 's' && c != 'c')).then(|| &r[..d])
        });
        if let Some(m) = yl_loc {
            let loc = &t[i..j];
            if w.len() > 6 && ["in", "en", "ol"].iter().any(|e| w.ends_with(e)) && m == loc {
                edits.push((i, h.to_string() + "-", ws, ws + wl, String::new()));
                i = ws + wl;
                continue;
            }
            if w.len() > 8 && ["inon", "olon"].iter().any(|e| w.ends_with(e)) && m != loc && loc.bytes().all(|c| c.is_ascii_digit()) {
                let end = ws + wl + 1 + m.len() + 3;
                edits.push((i, format!("{loc}-oxo"), ws, ws + wl - 2, format!("-{m}({loc}H)-yl")));
                // e.3 からの残りは `-M-yl` の後ろから
                edits.last_mut().unwrap().3 = ws + wl - 2;
                skip_to.push((ws + wl - 2, end));
                i = end;
                continue;
            }
        }
        // `quinolinyl`, `naphthalenylcarbonyl`: 語幹は in/en/ol で終わり、その後ろが yl
        let cut = w.find("yl").filter(|&k| k >= 4 && ["in", "en", "ol"].iter().any(|e| w[..k].ends_with(e)) && !["carbon", "sulfon", "acet"].iter().any(|x| w[..k].contains(x)));
        let Some(k) = cut else {
            i = j + 1;
            continue;
        };
        edits.push((i, h.to_string() + "-", ws, ws + k, format!("-{}-", &t[i..j])));
        i = ws + k;
    }
    if edits.is_empty() {
        return n;
    }
    let mut pieces = vec![];
    let mut last = 0;
    for e in &edits {
        pieces.push(Piece::Src(last..e.0));
        pieces.push(Piece::Lit(&e.1, e.0));
        pieces.push(Piece::Src(e.2..e.3));
        pieces.push(Piece::Lit(&e.4, e.3));
        last = skip_to.iter().find(|s| s.0 == e.3).map_or(e.3, |s| s.1);
    }
    pieces.push(Piece::Src(last..b.len()));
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

/// `...-2(3H)-yliden]amine` (ドイツ語式の綴り) → ylidene。末尾の `hemihydrate`, `hemioxalate` → `hydrate (2:1)`,
/// `oxalate (2:1)`、`sesquihydrate` → `hydrate (2:3)`、`urethan` → `urethane`。
fn misc_spellings(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while let Some(off) = lo[i..].find("yliden") {
        let k = i + off + "yliden".len();
        if b.get(k).is_none_or(|c| !c.is_ascii_lowercase()) || lo[k..].starts_with("amin") {
            hits.push((k, k, "e".to_string()));
        }
        i = k;
    }
    if let Some(k) = lo.rfind(' ') {
        let w = &lo[k + 1..];
        if let Some(rest) = w.strip_prefix("hemi").filter(|r| r.len() > 3 && r.bytes().all(|c| c.is_ascii_lowercase())) {
            hits.push((k + 1, t.len(), format!("{rest} (2:1)")));
        } else if w == "sesquihydrate" {
            hits.push((k + 1, t.len(), "hydrate (2:3)".to_string()));
        } else if w == "urethan" {
            hits.push((t.len(), t.len(), "e".to_string()));
        }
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

/// `d-Allylglycine, N-...`, `l-valine`: 小文字の Fischer 記号 (アミノ酸の語幹が続くときだけ) を大文字に。
fn lowercase_fischer(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    let mut hits = vec![];
    let mut i = 0;
    while i + 2 < b.len() {
        let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b'{' | b' ');
        let len = if t[i..].starts_with("dl-") {
            3
        } else if t[i..].starts_with("d-") || t[i..].starts_with("l-") {
            2
        } else {
            0
        };
        if !lead || len == 0 {
            i += 1;
            continue;
        }
        let rest = t[i + len..].to_ascii_lowercase();
        if AA.iter().any(|row| rest.starts_with(row.0) && !row.2.is_empty()) {
            hits.push((i, i + len, t[i..i + len].to_ascii_uppercase()));
        }
        i += len;
    }
    if hits.is_empty() {
        return n;
    }
    replace_hits(n, &t, hits)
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

/// CAS `5-(3-heptanon-1-yl)` → `5-(3-oxoheptan-1-yl)`。
fn cas_alkanonyl(n: Normalized) -> Normalized {
    const STEMS: &[&str] = &["prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec"];
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let d = lo[i..].bytes().take_while(|c| c.is_ascii_digit()).count();
        let q = i + d;
        let Some(rest) = lo[q..].strip_prefix('-') else {
            i += 1;
            continue;
        };
        let Some(stem) = STEMS.iter().filter(|st| rest.starts_with(&format!("{st}anon-"))).max_by_key(|st| st.len()) else {
            i += 1;
            continue;
        };
        let r2 = &rest[stem.len() + 5..];
        let d2 = r2.bytes().take_while(|c| c.is_ascii_digit()).count();
        if d2 == 0 || !r2[d2..].starts_with("-yl") || r2[d2 + 3..].starts_with("idene") || r2[d2 + 3..].starts_with("ene") {
            i += 1;
            continue;
        }
        let end = q + 1 + stem.len() + 5 + d2 + 3;
        hits.push((i, end, format!("{}-oxo{}an-{}-yl", &lo[i..q], stem, &r2[..d2])));
        i = end;
    }
    replace_hits(n, &t, hits)
}

/// CAS の閉じていない乗法 `Ammonium, (2-butynylene)bis(triethyl-, dichloride`,
/// `Silane, 1,1'-(1,2-ethanediyl)bis(1,1-dichloro-1-methyl-`: 開いた bis( の中に母体を入れて閉じる
/// (`(2-butynylene)bis(triethylammonium) dichloride`)。後ろの語は対イオンだけ
fn cas_open_multiplied(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let parts: Vec<&str> = t.split(", ").collect();
    if parts.len() < 2 {
        return n;
    }
    let parent = parts[0];
    let subs = parts[1];
    if parent.is_empty() || !parent.bytes().all(|c| c.is_ascii_alphabetic()) || !subs.ends_with('-') {
        return n;
    }
    // 閉じていない括弧が 1 つで、その前が bis/tris
    let mut stack: Vec<usize> = Vec::new();
    for (k, c) in subs.char_indices() {
        match c {
            '(' | '[' => stack.push(k),
            ')' | ']' if stack.pop().is_none() => return n,
            _ => {}
        }
    }
    let [open] = stack.as_slice() else { return n };
    let lo = subs[..*open].to_ascii_lowercase();
    if !["bis", "tris", "tetrakis"].iter().any(|m| lo.ends_with(m)) {
        return n;
    }
    let rest = &parts[2..];
    let ion = |w: &str| {
        let w = w.trim().to_ascii_lowercase();
        let w = ["di-", "tri-", "tetra-", "di", "tri", "tetra"].iter().find_map(|m| w.strip_prefix(m)).unwrap_or(&w).to_string();
        w.ends_with("ide") || w.ends_with("ate") && !w.contains(' ')
    };
    if !rest.iter().all(|w| ion(w)) {
        return n;
    }
    let close = if subs.as_bytes()[*open] == b'(' { ")" } else { "]" };
    let mut out = format!("{}{}{}", &subs[..subs.len() - 1], parent.to_ascii_lowercase(), close);
    for w in rest {
        out.push(' ');
        out.push_str(w.trim());
    }
    // 写像は全体を 1 つの置き換えにする
    replace_hits(n, &t, vec![(0, t.len(), out)])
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

/// CAS `2,4-cyclopentadien-1-ylidenemethyl` → `cyclopenta-2,4-dien-1-ylidenemethyl` (前のロカントが
/// 外の基のものと読まれないように)。括弧に入っていない入れ子のときだけ要る。
fn cas_cycloalkenyl(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = lo.as_bytes();
    let mut hits: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if !(b[i].is_ascii_digit() && (i == 0 || matches!(b[i - 1], b'(' | b'[' | b'{' | b'-' | b' '))) {
            i += 1;
            continue;
        }
        let ll = lo[i..].bytes().take_while(|c| c.is_ascii_digit() || *c == b',').count();
        let locs = &lo[i..i + ll];
        let q = i + ll;
        let Some(rest) = lo[q..].strip_prefix("-cyclo") else {
            i += 1;
            continue;
        };
        let stem_len = rest.bytes().take_while(|c| c.is_ascii_lowercase()).count();
        let word = &rest[..stem_len];
        let n_locs = locs.split(',').filter(|x| !x.is_empty()).count();
        let found = [("trien", 3usize), ("dien", 2), ("en", 1)].iter().find_map(|(e, k)| word.strip_suffix(e).map(|st| (st, *e, *k)));
        let Some((stem, ending, k)) = found else {
            i += 1;
            continue;
        };
        // `cyclopentadien` = cyclopenta + dien
        let stem = if k > 1 { stem.strip_suffix('a').unwrap_or(stem) } else { stem };
        // 語の後は `-1-yl` / `-1-ylidene`
        let after = &rest[stem_len..];
        let yl_ok = after.strip_prefix('-').is_some_and(|x| {
            let d = x.bytes().take_while(|c| c.is_ascii_digit()).count();
            d > 0 && x[d..].starts_with("-yl")
        });
        if k != n_locs || !yl_ok || !matches!(stem, "prop" | "but" | "pent" | "hex" | "hept" | "oct" | "non" | "dec") {
            i += 1;
            continue;
        }
        let a = if k > 1 { "a" } else { "" };
        let end = q + 6 + stem_len;
        hits.push((i, end, format!("cyclo{stem}{a}-{locs}-{ending}")));
        i = end;
    }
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

/// CAS のスピロの成分に付いた付加水素 `spiro[benzofuran-2(3H),1'-cycloheptane]`,
/// `spiro[isobenzofuran-1(3H),9'-[9H]xanthen]-3-one`: 括弧の付加水素を名前の頭の指示水素 `3H-spiro[...]` にする。
fn cas_spiro_added_h(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let Some(i) = lo.find("spiro[") else { return n };
    if lo[..i].ends_with("di") || lo[..i].ends_with("tri") {
        return n;
    }
    let Some(c) = matching_close(&t[i + 5..]).map(|k| i + 5 + k) else { return n };
    let b = t.as_bytes();
    let mut ind: Vec<String> = vec![];
    let mut cuts: Vec<(usize, usize)> = vec![];
    let mut depth = 0;
    let mut comp = 0;
    let mut k = i + 6;
    while k < c {
        match b[k] {
            b'(' | b'[' | b'{' => {
                // `-2(3H)` / `-[9H]`: 中が `数字[英字]'*H`
                let close = matching_close(&t[k..]).map(|x| k + x);
                if let Some(e) = close {
                    let inner = &t[k + 1..e];
                    let h = inner.strip_suffix(['H', 'h']).is_some_and(|x| !x.is_empty() && x.starts_with(|ch: char| ch.is_ascii_digit()) && x.chars().all(|ch| ch.is_ascii_alphanumeric() || ch == '\''));
                    let after_loc = b[k] == b'(' && k > 0 && (b[k - 1].is_ascii_digit() || b[k - 1] == b'\'') && matches!(b.get(e + 1), Some(b',' | b']' | b'-'));
                    let lead = b[k] == b'[' && k > 0 && b[k - 1] == b'-' && b.get(e + 1).is_some_and(|ch| ch.is_ascii_lowercase());
                    if h && (after_loc || lead) {
                        if after_loc {
                            let mut hh = inner.to_string();
                            if comp > 0 && !hh.contains('\'') {
                                hh.insert(hh.len() - 1, '\'');
                            }
                            ind.push(hh);
                        }
                        cuts.push((k, e + 1));
                        k = e + 1;
                        continue;
                    }
                }
                depth += 1;
            }
            b')' | b']' | b'}' => depth -= 1,
            b',' if depth == 0 => comp += 1,
            _ => {}
        }
        k += 1;
    }
    if cuts.is_empty() {
        return n;
    }
    // 名前の頭 (spiro の前の hydro などを含む語の頭) に指示水素を置く
    let mut head = 0;
    let mut dep = 0i32;
    for (x, ch) in lo[..i].char_indices().rev() {
        match ch {
            ')' | ']' | '}' => dep += 1,
            '(' | '[' | '{' if dep == 0 => {
                head = x + 1;
                break;
            }
            '(' | '[' | '{' => dep -= 1,
            ' ' if dep == 0 => {
                head = x + 1;
                break;
            }
            _ => {}
        }
    }
    let lit = if ind.is_empty() { String::new() } else { format!("{}-", ind.join(",")) };
    let mut pieces: Vec<Piece> = vec![Piece::Src(0..head), Piece::Lit(&lit, head)];
    let mut last = head;
    for &(a, e) in &cuts {
        pieces.push(Piece::Src(last..a));
        last = e;
    }
    pieces.push(Piece::Src(last..t.len()));
    assemble(&n, &pieces)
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

/// フラボノイドの `luteolin 7-methyl ether`, `quercetin 3,4'-dimethyl ether`: O の位置の接頭語にする
/// (`O7-methylluteolin`, `O3,O4'-dimethylquercetin`)。
/// フラボノイドの配糖体の語 `Apigenin 7-methyl ether 4'-glucoside`, `Quercetin 3,7-diglucoside`,
/// `Myricetin 7-rhamnoside-3'-xyloside`: O-グリコシルの接頭語にする。糖は PubChem の既定
/// (β-D-gluco/galacto/xylopyranosyl, α-L-rhamnopyranosyl, β-D-glucopyranuronosyl) を系統名と CIP で書く。
fn flavonoid_glycoside_word(n: Normalized) -> Normalized {
    const SUGARS: [(&str, &str); 5] = [
        ("glucoside", "(2S,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("galactoside", "(2S,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl"),
        ("rhamnoside", "(2S,3R,4R,5R,6S)-3,4,5-trihydroxy-6-methyloxan-2-yl"),
        ("xyloside", "(2S,3R,4S,5R)-3,4,5-trihydroxyoxan-2-yl"),
        ("glucuronide", "(2S,3R,4S,5S,6S)-6-carboxy-3,4,5-trihydroxyoxan-2-yl"),
    ];
    let t = n.text.clone();
    let Some(sp) = t.rfind(' ') else { return n };
    let (base, word) = (&t[..sp], &t[sp + 1..]);
    let head = base.split(' ').next().unwrap_or("").to_ascii_lowercase();
    let rest = &base[head.len()..];
    // 母体は 1 語、続いてよいのは ` 7-methyl ether` だけ
    if !FLAVONOIDS.iter().any(|x| head.ends_with(x)) || !(rest.is_empty() || rest.ends_with(" ether") && rest.matches(' ').count() == 2) {
        return n;
    }
    let lw = word.to_ascii_lowercase();
    let mut pre = String::new();
    let mut q = 0usize;
    while q < lw.len() {
        // ロカント
        let st = q;
        while q < lw.len() && (lw.as_bytes()[q].is_ascii_digit() || matches!(lw.as_bytes()[q], b'\'' | b',')) {
            q += 1;
        }
        let locs: Vec<&str> = word[st..q].split(',').collect();
        if q == st || lw.as_bytes().get(q) != Some(&b'-') || !locs.iter().all(|l| !l.is_empty() && !l.starts_with('\'') && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit())) {
            return n;
        }
        q += 1;
        if lw[q..].starts_with("o-") {
            q += 2;
        }
        let mult = match locs.len() {
            1 => "",
            2 => "di",
            3 => "tri",
            _ => return n,
        };
        if !lw[q..].starts_with(mult) {
            return n;
        }
        q += mult.len();
        let Some(&(name, sys)) = SUGARS.iter().find(|(nm, _)| lw[q..].starts_with(nm)) else { return n };
        q += name.len();
        if q < lw.len() {
            if lw.as_bytes()[q] != b'-' {
                return n;
            }
            q += 1;
        }
        let ol = locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(",");
        let m = match locs.len() {
            1 => "",
            2 => "bis",
            _ => "tris",
        };
        pre.push_str(&format!("{ol}-{m}[{sys}]-"));
    }
    if pre.is_empty() {
        return n;
    }
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
    assemble(&n, &pieces)
}

const FLAVONOIDS: [&str; 14] = ["chrysin", "apigenin", "luteolin", "kaempferol", "quercetin", "myricetin", "galangin", "fisetin", "baicalein", "quercetagetin", "gossypetin", "morin", "genistein", "daidzein"];

fn flavonoid_ether_word(n: Normalized) -> Normalized {
    const FLAV: [&str; 14] = ["chrysin", "apigenin", "luteolin", "kaempferol", "quercetin", "myricetin", "galangin", "fisetin", "baicalein", "quercetagetin", "gossypetin", "morin", "genistein", "daidzein"];
    let t = n.text.clone();
    let Some(body) = t.strip_suffix(" ether") else { return n };
    let Some(sp) = body.rfind(' ') else { return n };
    let (base, word) = (&body[..sp], &body[sp + 1..]);
    let lc = base.to_ascii_lowercase();
    if base.contains(' ') || !FLAV.iter().any(|x| lc.ends_with(x)) {
        return n;
    }
    let Some((locs, alkyl)) = word.split_once('-') else { return n };
    let locs: Vec<&str> = locs.split(',').collect();
    if !locs.iter().all(|l| !l.is_empty() && l.trim_end_matches('\'').chars().all(|c| c.is_ascii_digit()) && !l.starts_with('\'')) {
        return n;
    }
    let mult = match locs.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        _ => return n,
    };
    let alkyl = alkyl.to_ascii_lowercase();
    let Some(r) = alkyl.strip_prefix(mult) else { return n };
    if !["methyl", "ethyl", "propyl", "butyl", "benzyl", "acetyl"].contains(&r) {
        return n;
    }
    let pre = format!("{}-{alkyl}-", locs.iter().map(|l| format!("O{l}")).collect::<Vec<_>>().join(","));
    let pieces = [Piece::Lit(&pre, 0), Piece::Src(0..sp)];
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

/// 単糖の語幹 (環形のテンプレートがあるもの)。ケトースは 2 位がアノマー炭素
const SUGAR_STEMS: &[(&str, bool)] = &[
    ("gluco", false), ("manno", false), ("galacto", false), ("allo", false), ("altro", false), ("gulo", false), ("ido", false),
    ("talo", false), ("ribo", false), ("arabino", false), ("xylo", false), ("lyxo", false), ("fuco", false), ("rhamno", false),
    ("quinovo", false), ("fructo", true),
    // 立体を書かない `hexopyranosyl`, `pentofuranosyl` (D-/L- なし)
    ("hexo", false), ("pento", false),
];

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

/// CAS `(1R-trans)-`, `[1S-cis]-`: 1 位の絶対配置 + 環の 2 つの中心の相対配置 → `(1R,trans)`
fn cas_abs_cis_trans(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let b = t.as_bytes();
    for i in 0..b.len() {
        if !matches!(b[i], b'(' | b'[') {
            continue;
        }
        let mut j = i + 1;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j == i + 1 || !matches!(b.get(j), Some(b'R' | b'S')) || b.get(j + 1) != Some(&b'-') {
            continue;
        }
        let r = &t[j + 2..];
        let close = if b[i] == b'(' { ')' } else { ']' };
        for w in ["trans", "cis"] {
            if r.starts_with(w) && r[w.len()..].starts_with(close) {
                let lit = format!("({},{w})", &t[i + 1..j + 1]);
                let e = j + 2 + w.len() + 1;
                return cas_abs_cis_trans(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(e..t.len())]));
            }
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

/// `estradiol 3-glucuronide`, `Morphine 3-O-beta-D-glucuronide`, `phenyl beta-D-glucopyranosiduronic acid`:
/// β-D-グルクロン酸の配糖体 (語のない立体は β-D、PubChem の既定)
fn glucuronide(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    // `R beta-D-glucopyranosiduronic acid` → `1-O-R-beta-D-glucopyranuronic acid`
    for (w, rep) in [
        ("beta-d-glucopyranosiduronic acid", "beta-D-glucopyranuronic acid"),
        ("alpha-d-glucopyranosiduronic acid", "alpha-D-glucopyranuronic acid"),
        ("beta-d-galactopyranosiduronic acid", "beta-D-galactopyranuronic acid"),
    ] {
        if let Some(k) = lo.find(w) {
            if k > 1 && matches!(lo.as_bytes()[k - 1], b' ' | b'-') && k + w.len() == lo.len() {
                let ag = &t[..k - 1];
                if !ag.contains(' ') && ag.to_ascii_lowercase().ends_with("yl") {
                    let ag_l = if ag.contains(['-', ',', '(', '[']) { format!("({ag})") } else { ag.to_string() };
                    let lit = format!("1-O-{ag_l}-{rep}");
                    return assemble(&n, &[Piece::Lit(&lit, 0)]);
                }
            }
        }
    }
    // `A 3-glucuronide`, `A 3-O-glucuronide`, `A 3-beta-D-glucuronide`, `A-3-glucuronide`
    if !lo.ends_with("glucuronide") {
        return n;
    }
    let cut = lo.len() - "glucuronide".len();
    let mut head = &lo[..cut];
    for p in ["beta-d-", "b-d-", "beta-", "o-"] {
        if let Some(h) = head.strip_suffix(p) {
            head = h;
        }
    }
    // `5beta-pregnan-3alpha-yl beta-D-glucuronide`, `...-YL-beta-D-glucuronide`: アルキルの語は 1-O-R
    if let Some(h1) = head.strip_suffix(' ').or_else(|| head.strip_suffix('-')).filter(|h| h.ends_with("yl") && !h.contains(' ')) {
        let ag = &t[..h1.len()];
        let ag_l = if ag.contains(['-', ',', '(', '[']) { format!("({ag})") } else { ag.to_string() };
        let lit = format!("1-O-{ag_l}-beta-D-glucopyranuronic acid");
        return assemble(&n, &[Piece::Lit(&lit, 0)]);
    }
    // 位置 `3-` / `3'-` / `17-` (前は空白かハイフン)
    let Some(h1) = head.strip_suffix('-') else { return n };
    let ls = h1.trim_end_matches(|c: char| c.is_ascii_digit() || c == '\'' || c == 'a' || c == 'b');
    let loc = &t[ls.len()..h1.len()];
    if loc.is_empty() || !loc.starts_with(|c: char| c.is_ascii_digit()) || !(ls.ends_with(' ') || ls.ends_with('-')) {
        return n;
    }
    let ag = &t[..ls.len() - 1];
    // (`Chenodeoxycholic acid 3-glucuronide`: 酸の名前の 2 語は可)
    if ag.is_empty() || ag.contains(' ') && !(ag.to_ascii_lowercase().ends_with(" acid") && ag.matches(' ').count() == 1) {
        return n;
    }
    let lit = format!("{loc}-O-(1-deoxy-beta-D-glucopyranuronos-1-yl){ag}");
    assemble(&n, &[Piece::Lit(&lit, 0)])
}

/// 糖の結合 `-(1->4)-` (`(1-4)`, `-(2->1)-` も) を `i` から読む: (終わりの位置, 受け手の位置番号)
fn glyco_linkage(t: &str, i: usize) -> Option<(usize, String)> {
    let b = t.as_bytes();
    let mut q = i;
    if b.get(q) == Some(&b'-') {
        q += 1;
    }
    if b.get(q) != Some(&b'(') {
        return None;
    }
    q += 1;
    let a0 = q;
    while q < b.len() && b[q].is_ascii_digit() {
        q += 1;
    }
    if q == a0 || q - a0 > 1 {
        return None;
    }
    if t[q..].starts_with("->") {
        q += 2;
    } else if b.get(q) == Some(&b'-') {
        q += 1;
    } else {
        return None;
    }
    let b0 = q;
    while q < b.len() && b[q].is_ascii_digit() {
        q += 1;
    }
    if q == b0 || q - b0 > 1 || b.get(q) != Some(&b')') {
        return None;
    }
    let loc = t[b0..q].to_string();
    q += 1;
    if b.get(q) == Some(&b'-') {
        q += 1;
    }
    Some((q, loc))
}

/// `beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranose`, `...-(1->6)-...-(1->4)-...oside`: 直鎖の糖の結合を
/// 右から `4-O-(beta-D-galactopyranosyl)-beta-D-glucopyranose` の入れ子にする (分岐 `[...]` は扱わない)
fn glyco_chain(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    let b = t.as_bytes();
    let is_link = |i: usize| lo[..i].ends_with("osyl") && glyco_linkage(&t, i).is_some();
    let Some(p1) = (4..b.len()).find(|&i| t.is_char_boundary(i) && is_link(i)) else { return n };
    // 最初の残基の始まり: 括弧の外の空白か、閉じていない括弧の直後か、頭
    let mut d = 0i32;
    let mut st = 0;
    for k in (0..p1).rev() {
        match b[k] {
            b')' | b']' | b'}' => d += 1,
            b'(' | b'[' | b'{' => {
                if d == 0 {
                    st = k + 1;
                    break;
                }
                d -= 1;
            }
            b' ' if d == 0 => {
                st = k + 1;
                break;
            }
            _ => {}
        }
    }
    // `Quercetin 3-galactosyl-(1->2)-rhamnoside`: アグリコンの位置 `3-`/`3-O-` は鎖の外に残す
    if st > 0 && b[st - 1] == b' ' {
        let mut k = st;
        while k < p1 && (b[k].is_ascii_digit() || b[k] == b'\'') {
            k += 1;
        }
        if k > st && b.get(k) == Some(&b'-') {
            k += 1;
            if t[k..].starts_with("O-") {
                k += 2;
            }
            st = k;
        }
    }
    let mut residues: Vec<(usize, usize)> = vec![(st, p1)];
    let mut locs: Vec<String> = vec![];
    let mut q = p1;
    let end;
    loop {
        let (e, loc) = glyco_linkage(&t, q).unwrap();
        locs.push(loc);
        // 次の残基: 括弧の外で次の結合か終わりまで
        let rs = e;
        let mut d = 0i32;
        let mut k = rs;
        let mut next = None;
        while k < b.len() {
            match b[k] {
                b'(' | b'{' => d += 1,
                b'[' | b']' if d == 0 => return n,
                b'[' => d += 1,
                b')' | b'}' | b']' => {
                    if d == 0 {
                        break;
                    }
                    d -= 1;
                }
                b' ' if d == 0 => break,
                _ => {}
            }
            if d == 0 && t.is_char_boundary(k) && k > rs && is_link(k) {
                next = Some(k);
                break;
            }
            k += 1;
        }
        match next {
            Some(nx) => {
                residues.push((rs, nx));
                q = nx;
            }
            None => {
                residues.push((rs, k));
                end = k;
                break;
            }
        }
    }
    if residues.iter().any(|&(a, z)| a >= z) {
        return n;
    }
    // 最後の残基も糖 (`...furanosyl-hydroxyproline` は糖でない母体)、受け手の位置が `4-thio` なら S の結合で別物
    let last = lo[residues[residues.len() - 1].0..residues[residues.len() - 1].1].to_string();
    if !["ose", "oside", "osyl", "osid", "uronic acid", "uronate", "onic acid"].iter().any(|x| last.ends_with(x)) {
        return n;
    }
    for (j, &(a, z)) in residues.iter().enumerate().skip(1) {
        if lo[a..z].contains(&format!("{}-thio", locs[j - 1])) {
            return n;
        }
    }
    // 立体も環も書いていない糖の語は PubChem の既定 (flavonoid_glycoside_word と同じ):
    // β-D-gluco/galacto/xylopyranosyl, α-L-rhamnopyranosyl
    let res_text = |a: usize, z: usize| -> String {
        let w = &t[a..z];
        let lw = w.to_ascii_lowercase();
        let lw = lw.strip_prefix("o-").unwrap_or(&lw);
        const DEF: &[(&str, &str)] = &[
            ("glucosyl", "beta-D-glucopyranosyl"),
            ("galactosyl", "beta-D-galactopyranosyl"),
            ("xylosyl", "beta-D-xylopyranosyl"),
            ("rhamnosyl", "alpha-L-rhamnopyranosyl"),
            ("glucoside", "beta-D-glucopyranoside"),
            ("galactoside", "beta-D-galactopyranoside"),
            ("xyloside", "beta-D-xylopyranoside"),
            ("rhamnoside", "alpha-L-rhamnopyranoside"),
        ];
        DEF.iter().find(|(k, _)| lw == *k).map_or_else(|| w.strip_prefix("O-").unwrap_or(w).to_string(), |(_, v)| v.to_string())
    };
    let mut acc = res_text(residues[0].0, residues[0].1);
    for (j, &(a, z)) in residues.iter().enumerate().skip(1) {
        acc = format!("{}-O-({acc})-{}", locs[j - 1], res_text(a, z));
    }
    glyco_chain(assemble(&n, &[Piece::Src(0..st), Piece::Lit(&acc, st), Piece::Src(end..t.len())]))
}

/// 単糖・配糖体を環形テンプレートの名前に:
/// - `alpha-D-glucopyranosyl` → `1-deoxy-alpha-D-glucopyranos-1-yl` (1 位の OH を外した所に付く; 立体はテンプレートのまま)
/// - `methyl beta-D-glucopyranoside` → `1-O-methyl-beta-D-glucopyranose`
/// - `D-glucose` → `D-glucopyranose`, `lactose` などの二糖
fn carbohydrates(n: Normalized) -> Normalized {
    let n = if n.text.contains("osyl-(") || n.text.contains("osyl(") { glyco_chain(n) } else { n };
    let n = glucuronide(n);
    let t = n.text.clone();
    let lo = t.to_ascii_lowercase();
    if lo.contains("pyranos") || lo.contains("furanos") {
        // `b-D-galactopyranosyl` → `beta-D-...`, `2-C-methyl` (C 上の置換 = H の置き換え) → `2-methyl`,
        // `pento-furanosyl` → `pentofuranosyl`
        let b = lo.as_bytes();
        for i in 0..b.len() {
            let lead = i == 0 || matches!(b[i - 1], b'-' | b'(' | b'[' | b' ' | b',');
            if lead && (lo[i..].starts_with("b-d-") || lo[i..].starts_with("b-l-") || lo[i..].starts_with("a-d-") || lo[i..].starts_with("a-l-")) {
                let w = if b[i] == b'b' { "beta" } else { "alpha" };
                return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Lit(w, i), Piece::Src(i + 1..t.len())]));
            }
            // `beta-Darabinofuranosyl` (ハイフン落ち) → `beta-D-arabinofuranosyl`
            if lo[i..].starts_with("a-d") || lo[i..].starts_with("a-l") {
                let r = &lo[i + 3..];
                if (lo[..i].ends_with("bet") || lo[..i].ends_with("alph")) && ["arabino", "ribo", "xylo", "lyxo", "gluco", "galacto", "manno", "erythro", "threo"].iter().any(|p| r.starts_with(p)) {
                    return carbohydrates(assemble(&n, &[Piece::Src(0..i + 3), Piece::Lit("-", i + 3), Piece::Src(i + 3..t.len())]));
                }
            }
            // `2,4-di-C-methyl` → `2,4-dimethyl`
            for m in ["di-c-", "tri-c-", "bis-c-"] {
                if i > 1 && b[i - 1] == b'-' && b[i - 2].is_ascii_digit() && lo[i..].starts_with(m) && lo[i + m.len()..].starts_with(|c: char| c.is_ascii_lowercase() || c == '(') {
                    let k = m.len() - 3;
                    return carbohydrates(assemble(&n, &[Piece::Src(0..i + k), Piece::Src(i + m.len()..t.len())]));
                }
            }
            if i > 0 && b[i - 1].is_ascii_digit() && lo[i..].starts_with("-c-") && lo[i + 3..].starts_with(|c: char| c.is_ascii_lowercase() || c == '(') {
                return carbohydrates(assemble(&n, &[Piece::Src(0..i + 1), Piece::Src(i + 3..t.len())]));
            }
        }
        // `9H-(2-C-methyl-beta-D-ribofuranosyl)adenine`: 指示水素の形の位置 = glycosyl の付く N
        for i in 1..b.len().saturating_sub(3) {
            if b[i - 1].is_ascii_digit() && lo[i..].starts_with("h-(") && (i < 2 || !b[i - 2].is_ascii_digit()) {
                let close = {
                    let mut d = 0;
                    let mut e = None;
                    for (k, c) in lo[i + 2..].char_indices() {
                        match c {
                            '(' | '[' => d += 1,
                            ')' | ']' => {
                                d -= 1;
                                if d == 0 {
                                    e = Some(i + 2 + k);
                                    break;
                                }
                            }
                            _ => {}
                        }
                    }
                    e
                };
                if let Some(e) = close {
                    if lo[i + 3..e].ends_with("osyl") || lo[i + 3..e].ends_with("os-1-yl") {
                        return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Src(i + 1..t.len())]));
                    }
                }
            }
        }
        for w in ["pento-furanos", "pento-pyranos", "hexo-pyranos", "hexo-furanos"] {
            if let Some(i) = lo.find(w) {
                let h = w.find('-').unwrap();
                return carbohydrates(assemble(&n, &[Piece::Src(0..i + h), Piece::Src(i + h + 1..t.len())]));
            }
        }
        // デオキシ糖の立体の接頭語 (2-Carb-9): 2-deoxy の `D-erythro-pento` = D-ribo、`D-arabino-hexo` = D-gluco など
        // deoxy の位置 (`2-deoxy`, `2,6-dideoxy`, `3-amino-2,3,6-trideoxy`)
        let mut dx: Vec<u32> = vec![];
        for (k, _) in lo.match_indices("deoxy") {
            let mut h = &lo[..k];
            for m in ["di", "tri", "tetra"] {
                if let Some(x) = h.strip_suffix(m) {
                    h = x;
                    break;
                }
            }
            let Some(h) = h.strip_suffix('-') else { continue };
            let st = h.rfind(|c: char| !(c.is_ascii_digit() || c == ',')).map_or(0, |i| i + 1);
            // (`13-deoxy` などの大きい位置はアグリコンのもの)
            if st > 0 && h.as_bytes()[st - 1].is_ascii_alphanumeric() {
                continue;
            }
            dx.extend(h[st..].split(',').filter_map(|x| x.parse::<u32>().ok()).filter(|&x| x <= 6));
        }
        let deoxy2 = dx.contains(&2);
        // 2,3-dideoxy: C3 に置換基 (`3-amino-2,3,6-trideoxy`) があれば立体中心のまま (C2 だけ外れる)
        let sub3 = ["3-amino", "3-acetamido", "3-azido", "3-fluoro", "3-c-methyl", "3-(dimethylamino)", "3-dimethylamino", "3-(methylamino)", "3-o-"].iter().any(|x| lo.contains(x)) || lo.contains("-3-(") && lo.contains("amino)") ;
        let dideoxy23 = deoxy2 && dx.contains(&3) && !sub3;
        // 3-deoxy だけ: 残る C2, C4 (, C5) の配置。erythro-pento (C2, C4 同じ側) = ribo、threo = arabino
        let deoxy3 = !deoxy2 && dx.contains(&3);
        const CFG: &[(&str, &str, u8)] = &[
            ("erythro-pento", "ribo", 1), ("threo-pento", "xylo", 1), ("glycero-pento", "ribo", 2),
            ("arabino-hexo", "gluco", 1), ("lyxo-hexo", "galacto", 1), ("ribo-hexo", "allo", 1), ("xylo-hexo", "gulo", 1),
            ("erythro-hexo", "gluco", 2), ("threo-hexo", "galacto", 2),
            ("erythro-pento", "ribo", 3), ("threo-pento", "arabino", 3),
            ("arabino-hexo", "manno", 3), ("ribo-hexo", "gluco", 3), ("xylo-hexo", "galacto", 3), ("lyxo-hexo", "talo", 3),
        ];
        for &(w, stem, need) in CFG {
            let ok = match need {
                1 => deoxy2,
                2 => dideoxy23,
                _ => deoxy3,
            };
            if !ok {
                continue;
            }
            for ring in ["pyranos", "furanos"] {
                let pat = format!("{w}{ring}");
                if let Some(i) = lo.find(&pat) {
                    if i >= 2 && (lo[..i].ends_with("d-") || lo[..i].ends_with("l-")) {
                        let lit = format!("{stem}{ring}");
                        return carbohydrates(assemble(&n, &[Piece::Src(0..i), Piece::Lit(&lit, i), Piece::Src(i + pat.len()..t.len())]));
                    }
                }
            }
        }
    }
    // 二糖の慣用名 (語全体)
    const DISACCH: &[(&str, &str)] = &[
        ("lactose", "4-O-beta-D-galactopyranosyl-D-glucopyranose"),
        ("maltose", "4-O-alpha-D-glucopyranosyl-D-glucopyranose"),
        ("cellobiose", "4-O-beta-D-glucopyranosyl-D-glucopyranose"),
        ("sucrose", "beta-D-fructofuranosyl alpha-D-glucopyranoside"),
        ("trehalose", "alpha-D-glucopyranosyl alpha-D-glucopyranoside"),
        ("d-glucosamine", "2-amino-2-deoxy-D-glucopyranose"),
        ("glucosamine", "2-amino-2-deoxy-D-glucopyranose"),
        ("n-acetyl-d-glucosamine", "2-acetamido-2-deoxy-D-glucopyranose"),
        ("n-acetylglucosamine", "2-acetamido-2-deoxy-D-glucopyranose"),
        ("d-galactosamine", "2-amino-2-deoxy-D-galactopyranose"),
        ("n-acetyl-d-galactosamine", "2-acetamido-2-deoxy-D-galactopyranose"),
        ("2-deoxy-d-ribose", "2-deoxy-D-ribopyranose"),
        ("d-glucuronic acid", "D-glucopyranuronic acid"),
        ("d-galacturonic acid", "D-galactopyranuronic acid"),
        ("d-mannosamine", "2-amino-2-deoxy-D-mannopyranose"),
        ("d-fructose", "D-fructopyranose"),
        ("lactulose", "4-O-beta-D-galactopyranosyl-beta-D-fructofuranose"),
        ("melibiose", "6-O-alpha-D-galactopyranosyl-D-glucopyranose"),
        ("isomaltose", "6-O-alpha-D-glucopyranosyl-D-glucopyranose"),
        ("raffinose", "beta-D-fructofuranosyl 6-O-alpha-D-galactopyranosyl-alpha-D-glucopyranoside"),
        // アルジトール・アルドン酸・アルダル酸 (鎖。CIP は PubChem の参照から)。xylitol, ribitol は
        // 3 位が擬似不斉 (r/s) で書き出せないので置かない
        ("d-glucitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("sorbitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("d-sorbitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("galactitol", "(2R,3S,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("dulcitol", "(2R,3S,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("mannitol", "(2R,3R,4R,5R)-hexane-1,2,3,4,5,6-hexol"),
        ("d-mannitol", "(2R,3R,4R,5R)-hexane-1,2,3,4,5,6-hexol"),
        ("l-iditol", "(2S,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("d-threitol", "(2R,3R)-butane-1,2,3,4-tetrol"),
        ("l-threitol", "(2S,3S)-butane-1,2,3,4-tetrol"),
        ("erythritol", "(2R,3S)-butane-1,2,3,4-tetrol"),
        ("meso-erythritol", "(2R,3S)-butane-1,2,3,4-tetrol"),
        ("l-rhamnitol", "(2S,3S,4S,5S)-hexane-1,2,3,4,5-pentol"),
        ("gluconic acid", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid"),
        ("d-gluconic acid", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid"),
        ("glucaric acid", "(2S,3S,4S,5R)-2,3,4,5-tetrahydroxyhexanedioic acid"),
        ("d-glucaric acid", "(2S,3S,4S,5R)-2,3,4,5-tetrahydroxyhexanedioic acid"),
        ("ascorbic acid", "(2R)-2-[(1S)-1,2-dihydroxyethyl]-3,4-dihydroxy-2H-furan-5-one"),
        ("l-ascorbic acid", "(2R)-2-[(1S)-1,2-dihydroxyethyl]-3,4-dihydroxy-2H-furan-5-one"),
    ];
    for &(w, rep) in DISACCH {
        if lo == w {
            return carbohydrates(assemble(&n, &[Piece::Lit(rep, 0)]));
        }
        for tail in [" hydrochloride", " monohydrate", " hydrate"] {
            if lo.strip_suffix(tail) == Some(w) {
                return carbohydrates(assemble(&n, &[Piece::Lit(rep, 0), Piece::Src(w.len()..t.len())]));
            }
        }
    }
    let b = lo.as_bytes();
    for &(stem, keto) in SUGAR_STEMS {
        let mut from = 0;
        while let Some(k) = lo[from..].find(stem).map(|k| k + from) {
            from = k + stem.len();
            // 直前は `D-`/`L-`。`hexo`/`pento` は立体なしでも (`2,6-dideoxyhexopyranosyl`, `(pentofuranosyl)`):
            // ただし配置の接頭語 (`erythro-pento`) が前にあるものは別
            let bare_stem = matches!(stem, "hexo" | "pento");
            let plen = if k >= 2 && (lo[..k].ends_with("d-") || lo[..k].ends_with("l-")) {
                2
            } else if bare_stem
                && (lo[k + stem.len()..].starts_with("pyranos") || lo[k + stem.len()..].starts_with("furanos"))
                && (!lo[..k].ends_with("o-") || lo[..k].ends_with("-o-"))
            {
                0
            } else {
                continue;
            };
            if bare_stem && plen == 2 {
                continue;
            }
            // 糖の語の前に続く `deoxy` (`2,6-dideoxyhexo...`) は別の接頭語にする
            let glue = if plen == 0 && k > 0 && (b[k - 1].is_ascii_alphabetic() || matches!(b[k - 1], b')' | b']')) { "-" } else { "" };
            let rest = &lo[k + stem.len()..];
            let pos = if keto { "2" } else { "1" };
            // glycosyl
            for ring in ["pyranosyl", "furanosyl"] {
                if rest.starts_with(ring) {
                    let e = k + stem.len() + ring.len();
                    // 置換基の始まり (`alpha-`/`beta-` を含む)
                    let mut st = k - plen;
                    for an in ["alpha-", "beta-"] {
                        if lo[..st].ends_with(an) {
                            st -= an.len();
                        }
                    }
                    // `...pyranosyl` → `...pyranos`
                    let core = &t[st..e - 2];
                    let next = b.get(e).copied();
                    let bare = matches!(next, None | Some(b' ' | b')' | b']' | b'}'));
                    let lit = if bare {
                        format!("{glue}{pos}-deoxy-{core}-{pos}-yl")
                    } else {
                        format!("{glue}({pos}-deoxy-{core}-{pos}-yl)")
                    };
                    return carbohydrates(assemble(&n, &[Piece::Src(0..st), Piece::Lit(&lit, st), Piece::Src(e..t.len())]));
                }
            }
            // `D-glucose` → `D-glucopyranose` (`alpha-D-glucose` も)
            if rest.starts_with("se") && !rest[2..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                let e = k + stem.len();
                return carbohydrates(assemble(&n, &[Piece::Src(0..e), Piece::Lit("pyranose", e), Piece::Src(e + 2..t.len())]));
            }
            // glycoside `methyl beta-D-glucopyranoside`
            for ring in ["pyranoside", "furanoside"] {
                if rest.starts_with(ring) && !rest[ring.len()..].starts_with(|c: char| c.is_ascii_alphanumeric()) {
                    // 前の語がアグリコン
                    let mut st = k - plen;
                    for an in ["alpha-", "beta-"] {
                        if lo[..st].ends_with(an) {
                            st -= an.len();
                        }
                    }
                    // 糖の接頭語 (`2,3,4,6-tetra-O-acetyl-`) は糖の語の頭から
                    let ws = lo[..st].rfind(' ');
                    let Some(ws) = ws else { continue };
                    let e = k + stem.len() + ring.len();
                    // `Quercetin 3-O-alpha-D-arabinopyranoside`, `Kaempferol 7-O-beta-D-glucopyranoside`:
                    // 糖の語がロカント (+ O-) で始まるならその位置の O-グリコシル → `3-O-(...pyranosyl)quercetin`
                    {
                        let w = &t[ws + 1..e];
                        let lw = w.as_bytes();
                        let mut q = 0;
                        while q < lw.len() && (lw[q].is_ascii_digit() || lw[q] == b'\'') {
                            q += 1;
                        }
                        let ag = &t[..ws];
                        if q > 0 && lw.get(q) == Some(&b'-') && !ag.contains(' ') && !ag.is_empty() && !ag.to_ascii_lowercase().ends_with("yl") && e == t.len() {
                            let loc = &w[..q];
                            let body = w[q + 1..].strip_prefix("O-").unwrap_or(&w[q + 1..]);
                            // `...pyranoside` → `...pyranosyl`
                            let gly = format!("{}yl", &body[..body.len() - 3]);
                            let lit = format!("{loc}-O-({gly})");
                            return carbohydrates(assemble(&n, &[Piece::Lit(&lit, 0), Piece::Src(0..ws)]));
                        }
                    }
                    let ag_st = lo[..ws].rfind(' ').map_or(0, |x| x + 1);
                    let ag = &t[ag_st..ws];
                    if ag.is_empty() || !ag.to_ascii_lowercase().ends_with("yl") {
                        continue;
                    }
                    // `...pyranoside` → `...pyranose`
                    let sugar = format!("{}e", &t[ws + 1..e - 3]);
                    let ag_l = if ag.contains(['-', ',', '(', '[', ' ']) { format!("({ag})") } else { ag.to_string() };
                    let lit = format!("{pos}-O-{ag_l}-{sugar}");
                    return carbohydrates(assemble(&n, &[Piece::Src(0..ag_st), Piece::Lit(&lit, ag_st), Piece::Src(e..t.len())]));
                }
            }
        }
    }
    n
}

/// 炭素数 n のアルカンの語幹 (`hexadec`, `icos`, `docos`)。
fn alkane_stem(n: u32) -> Option<&'static str> {
    const STEMS: &[&str] = &[
        "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec",
        "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "henicos", "docos", "tricos", "tetracos", "pentacos",
        "hexacos", "heptacos", "octacos", "nonacos", "triacont", "hentriacont", "dotriacont", "tritriacont", "tetratriacont",
        "pentatriacont", "hexatriacont", "heptatriacont", "octatriacont", "nonatriacont", "tetracont",
    ];
    STEMS.get(n as usize).copied().filter(|s| !s.is_empty())
}

/// LIPID MAPS の鎖 `18:1(9Z)` → アシル名 `[(9Z)-octadec-9-enoyl]` (alkyl なら `en-1-yl`)。
/// `0:0` は None (OH のまま)。`P-` は 1 位のビニルエーテル (1Z) を足す
fn lipid_chain(c: &str) -> Option<Option<String>> {
    if c == "0:0" {
        return Some(None);
    }
    let (kind, c) = if let Some(x) = c.strip_prefix("O-").or_else(|| c.strip_prefix("o-")) {
        (1, x)
    } else if let Some(x) = c.strip_prefix("P-") {
        (2, x)
    } else {
        (0, c)
    };
    let (head, dbs) = match c.find('(') {
        Some(k) => {
            let d = c[k + 1..].strip_suffix(')')?;
            (&c[..k], d.split(',').collect::<Vec<_>>())
        }
        None => (c, Vec::new()),
    };
    let (nc, nd) = head.split_once(':')?;
    let nc: u32 = nc.parse().ok()?;
    let nd: usize = nd.parse().ok()?;
    let mut dbs: Vec<(u32, char)> = dbs
        .iter()
        .map(|d| {
            let (l, e) = d.split_at(d.len().checked_sub(1)?);
            Some((l.parse().ok()?, e.chars().next().filter(|c| matches!(c, 'Z' | 'E'))?))
        })
        .collect::<Option<_>>()?;
    if dbs.len() != nd || nc < 2 {
        return None;
    }
    if kind == 2 {
        dbs.insert(0, (1, 'Z'));
    }
    let stem = alkane_stem(nc)?;
    let end = if kind == 0 { "oyl" } else { "yl" };
    if dbs.is_empty() {
        return Some(Some(if kind == 0 { format!("{stem}anoyl") } else { format!("{stem}yl") }));
    }
    let desc: Vec<String> = dbs.iter().map(|(l, e)| format!("{l}{e}")).collect();
    let locs: Vec<String> = dbs.iter().map(|(l, _)| l.to_string()).collect();
    let mult = match dbs.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        _ => return None,
    };
    let a = if dbs.len() > 1 { "a" } else { "" };
    let tail = if kind == 0 { format!("en{end}") } else { "en-1-yl".to_string() };
    Some(Some(format!("[({})-{stem}{a}-{}-{mult}{tail}]", desc.join(","), locs.join(","))))
}

/// LIPID MAPS の略記 `PC(16:0/18:1(9Z))`, `TG(16:0/18:1(9Z)/18:2(9Z,12Z))`, `DG(16:0/0:0/18:1(9Z))`
/// を `1-hexadecanoyl-2-[(9Z)-octadec-9-enoyl]-sn-glycero-3-phosphocholine` に。`/` は sn の位置が決まっている形
fn lipid_shorthand(n: Normalized) -> Normalized {
    let mut t = n.text.clone();
    // `TG(16:0/14:0/18:1(9Z))[iso6]`: 異性体の数の注記 (参照は書かれた並びのもの)
    if let Some(k) = t.rfind("[iso") {
        if t.ends_with(']') && t[k + 4..t.len() - 1].bytes().all(|c| c.is_ascii_digit()) {
            t.truncate(k);
        }
    }
    let Some(k) = t.find('(') else { return n };
    let head = match &t[..k] {
        "PC" => "sn-glycero-3-phosphocholine",
        "PE" => "sn-glycero-3-phosphoethanolamine",
        "PS" => "sn-glycero-3-phosphoserine",
        "PG" => "sn-glycero-3-phospho-(1'-sn-glycerol)",
        "PI" => "sn-glycero-3-phospho-(1'-myo-inositol)",
        "PA" => "sn-glycero-3-phosphate",
        "TG" | "DG" | "MG" => "sn-glycerol",
        _ => return n,
    };
    let Some(body) = t[k + 1..].strip_suffix(')') else { return n };
    // 鎖を `/` で分ける (括弧の中の , は鎖の中)
    let chains: Vec<&str> = body.split('/').collect();
    let want = if head == "sn-glycerol" { 3 } else { 2 };
    if chains.len() != want || body.contains('_') {
        return n;
    }
    let mut parts: Vec<String> = Vec::new();
    for (i, c) in chains.iter().enumerate() {
        let Some(acyl) = lipid_chain(c) else { return n };
        if let Some(a) = acyl {
            parts.push(format!("{}-{a}", i + 1));
        }
    }
    if parts.is_empty() {
        return n;
    }
    let out = format!("{}-{head}", parts.join("-"));
    assemble(&n, &[Piece::Lit(&out, 0)])
}

/// LIPID MAPS のスフィンゴイド塩基 `N-hexadecanoyl-15-methylhexadecasphing-4-enine`,
/// `N-(octadecanoyl)-4R-hydroxysphinganine-1-phosphocholine`, `1-O-beta-D-glucosyl-...`, `phytosphingosine`
/// を体系名 `(2S,3R,4E)-2-[(hexadecanoyl)amino]-15-methylhexadec-4-ene-1,3-diol` に (D-erythro)
fn sphingoid(n: Normalized) -> Normalized {
    let t = n.text.clone();
    let Some(si) = t.find("sphing") else { return n };
    if t.contains(' ') && !t.ends_with("sphingosine") {
        return n;
    }
    let (mut pre, q) = (&t[..si], &t[si..]);
    // 塩基の形と 1 位の頭部
    let (base, head) = {
        let (b, h) = match q.find("-1-phospho") {
            Some(k) => (&q[..k], &q[k + 3..]),
            None => (q, ""),
        };
        (b, h)
    };
    let head = match head {
        "" => "",
        "phosphocholine" => "2-(trimethylazaniumyl)ethyl phosphate",
        "phosphoethanolamine" => "2-aminoethyl hydrogen phosphate",
        _ => return n,
    };
    let mut h4 = false;
    if let Some(x) = pre.strip_suffix("phyto") {
        pre = x;
        h4 = true;
    }
    let mut dbl: Vec<(u32, char)> = Vec::new();
    let mut want_dbl = 0;
    match base {
        "sphinganine" => {}
        "sphing-4-enine" => dbl.push((4, 'E')),
        "sphingosine" => {
            if h4 {
            } else {
                dbl.push((4, 'E'));
            }
        }
        "sphingadienine" => want_dbl = 2,
        _ => return n,
    }
    if h4 && base != "sphingosine" {
        return n;
    }
    // 鎖長の語 (`hexadeca`) は塩基の直前
    const LEN: &[(&str, u32)] = &[
        ("tetradeca", 14), ("pentadeca", 15), ("hexadeca", 16), ("heptadeca", 17), ("octadeca", 18), ("nonadeca", 19),
        ("eicosa", 20), ("icosa", 20), ("heneicosa", 21), ("henicosa", 21), ("docosa", 22),
    ];
    let mut len = 18;
    if let Some(&(w, l)) = LEN.iter().find(|(w, _)| pre.ends_with(w)) {
        len = l;
        pre = &pre[..pre.len() - w.len()];
    }
    // 接頭語を前から読む
    let mut acyl: Option<String> = None;
    let mut gly: Option<String> = None;
    let mut methyl: Vec<u32> = Vec::new();
    let mut r = pre;
    while !r.is_empty() {
        if let Some(x) = r.strip_prefix("N-(") {
            let mut d = 1;
            let mut e = None;
            for (k, c) in x.char_indices() {
                match c {
                    '(' | '[' => d += 1,
                    ')' | ']' => {
                        d -= 1;
                        if d == 0 {
                            e = Some(k);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let Some(e) = e else { return n };
            acyl = Some(x[..e].to_string());
            r = x[e + 1..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("N-") {
            let e = x.find('-').unwrap_or(x.len());
            if !x[..e].ends_with("yl") {
                return n;
            }
            acyl = Some(x[..e].to_string());
            r = x[e..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("2-N-") {
            // `2-N-trifluoroacetyl-`
            r = &r[r.len() - x.len() - 2..];
        } else if let Some(x) = r.strip_prefix("1-O-(").or_else(|| r.strip_prefix("1-O-[")) {
            let Some(e) = x.find([')', ']']) else { return n };
            if x[..e].contains(['(', '[']) {
                return n;
            }
            gly = Some(x[..e].to_string());
            r = x[e + 1..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("1-O-").or_else(|| r.strip_prefix("1-").filter(|x| x.starts_with("beta-") || x.starts_with("alpha-"))) {
            // `beta-D-glucosyl-`
            let mut k = 0;
            for p in ["alpha-", "beta-"] {
                if x.starts_with(p) {
                    k = p.len();
                }
            }
            for p in ["D-", "L-"] {
                if x[k..].starts_with(p) {
                    k += p.len();
                }
            }
            let e = x[k..].find('-').map_or(x.len(), |e| k + e);
            let g = &x[..e];
            if !g.ends_with("yl") {
                return n;
            }
            gly = Some(g.to_string());
            r = x[e..].trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("4R-hydroxy").or_else(|| r.strip_prefix("4-hydroxy")) {
            h4 = true;
            r = x.trim_start_matches('-');
        } else if let Some(x) = r.strip_prefix("D-erythro-").or_else(|| r.strip_prefix("D-ribo-")).or_else(|| r.strip_prefix("(4R)-")) {
            r = x;
        } else {
            // `15-methyl`, `4E,6E-`
            let e = r.find('-').unwrap_or(r.len());
            let tok = &r[..e];
            if let Some(m) = tok.strip_suffix("methyl") {
                let Ok(l) = m.trim_end_matches('-').parse::<u32>() else { return n };
                methyl.push(l);
                r = r[e..].trim_start_matches('-');
                let _ = l;
                continue;
            }
            if e < r.len() && r[e + 1..].starts_with("methyl") {
                let Ok(l) = tok.parse::<u32>() else { return n };
                methyl.push(l);
                r = r[e + 1 + "methyl".len()..].trim_start_matches('-');
                continue;
            }
            let locs: Option<Vec<(u32, char)>> = tok
                .split(',')
                .map(|d| {
                    let c = d.chars().last()?;
                    matches!(c, 'E' | 'Z').then_some(())?;
                    Some((d[..d.len() - 1].parse().ok()?, c))
                })
                .collect();
            let Some(locs) = locs else { return n };
            dbl = locs;
            r = r[e..].trim_start_matches('-');
        }
    }
    if want_dbl > 0 && dbl.len() != want_dbl || h4 && !dbl.is_empty() {
        return n;
    }
    let Some(stem) = alkane_stem(len) else { return n };
    // 立体: D-erythro は (2S,3R)。4-OH があると 3 位の順位が変わって (2S,3S,4R)
    let mut desc = vec!["2S".to_string(), if h4 { "3S".into() } else { "3R".into() }];
    if h4 {
        desc.push("4R".into());
    }
    for (l, c) in &dbl {
        desc.push(format!("{l}{c}"));
    }
    let amino = match &acyl {
        Some(a) => format!("2-[({a})amino]"),
        None => "2-amino".to_string(),
    };
    let me = if methyl.is_empty() {
        String::new()
    } else {
        let l: Vec<String> = methyl.iter().map(|x| x.to_string()).collect();
        let m = ["", "", "di", "tri"].get(methyl.len()).copied().unwrap_or("");
        format!("{}-{m}methyl", l.join(","))
    };
    let chain = |yl: bool| -> String {
        if dbl.is_empty() {
            if yl { format!("{stem}an-1-yl") } else { format!("{stem}ane") }
        } else {
            let l: Vec<String> = dbl.iter().map(|x| x.0.to_string()).collect();
            let (a, m) = if dbl.len() == 2 { ("a", "di") } else { ("", "") };
            if yl { format!("{stem}{a}-{}-{m}en-1-yl", l.join(",")) } else { format!("{stem}{a}-{}-{m}ene", l.join(",")) }
        }
    };
    let pfx = |extra: &str| -> String {
        let mut v = vec![amino.clone()];
        if !extra.is_empty() {
            v.push(extra.to_string());
        }
        if !me.is_empty() {
            v.push(me.clone());
        }
        v.join("-")
    };
    let d = format!("({})", desc.join(","));
    let out = if !head.is_empty() {
        if gly.is_some() {
            return n;
        }
        let oh = if h4 { "3,4-dihydroxy" } else { "3-hydroxy" };
        format!("[{d}-{}{}] {head}", pfx(oh), chain(true))
    } else {
        let (gp, ohs): (String, Vec<&str>) = match &gly {
            Some(g) => {
                // `beta-D-glucosyl` → `beta-D-glucopyranosyl` (D がなければ D)
                let mut g = g.clone();
                for (a, b) in [("glucosyl", "glucopyranosyl"), ("galactosyl", "galactopyranosyl"), ("mannosyl", "mannopyranosyl")] {
                    if g.ends_with(a) {
                        g = format!("{}{b}", &g[..g.len() - a.len()]);
                    }
                }
                for an in ["alpha-", "beta-"] {
                    if let Some(rest) = g.strip_prefix(an) {
                        if !rest.starts_with("D-") && !rest.starts_with("L-") {
                            g = format!("{an}D-{rest}");
                        }
                    }
                }
                (format!("1-[({g})oxy]"), if h4 { vec!["3", "4"] } else { vec!["3"] })
            }
            None => (String::new(), if h4 { vec!["1", "3", "4"] } else { vec!["1", "3"] }),
        };
        let mult = ["", "", "di", "tri"][ohs.len()];
        let c = chain(false);
        let c = if ohs.len() == 1 { c.trim_end_matches('e').to_string() } else { c };
        format!("{d}-{}{}-{}-{mult}ol", pfx(&gp), c, ohs.join(","))
    };
    assemble(&n, &[Piece::Lit(&out, 0)])
}

/// LIPID MAPS の `1-X-2-Y-glycero-3-phosphocholine` (sn を書かない形) は sn の立体 (PubChem の参照も同じ)
fn lipid_sn(n: Normalized) -> Normalized {
    // `1-O-palmityl-2-O-acyl-sn-glycero-...`: glycerol の 1, 2, 3 は O の位置なので O は書かなくてよい
    if n.text.contains("sn-glycer") {
        let t = n.text.clone();
        for k in ["1-O-", "2-O-", "3-O-"] {
            if let Some(i) = t.find(k) {
                if i == 0 || matches!(t.as_bytes()[i - 1], b'-' | b'(' | b'[' | b',') {
                    let n2 = assemble(&n, &[Piece::Src(0..i + 2), Piece::Src(i + 4..t.len())]);
                    return lipid_sn(n2);
                }
            }
        }
    }
    let t = &n.text;
    let Some(i) = t.find("-glycero-3-phospho") else { return n };
    let before = &t[..i];
    if before.ends_with("sn") || before.ends_with("rac") || before.ends_with("Sn") {
        return n;
    }
    assemble(&n, &[Piece::Src(0..i + 1), Piece::Lit("sn-", i + 1), Piece::Src(i + 1..t.len())])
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
