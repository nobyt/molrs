//! SMILES/分子グラフ → 標準 InChI (`InChI=1S/…`) と InChIKey。
//!
//! IUPAC 公式 InChI (C 実装) とビット完全一致を目標とする。計画:
//! RUST_INCHI_PLAN.md。
//!
//! 対象: 骨格層 (式・接続 `c`・水素 `h`・電荷 `q`/`p`)、立体 (`b`/`t`/`m`/`s`)、
//! 同位体 (`i`)、InChIKey、可動電荷 (`(H3-,…)` の荷電可動 H 群)。
//!
//! InChIKey は標準 InChI 文字列の SHA-256 ハッシュ (base-26 符号化) なので、
//! 依存クレートゼロを保つため SHA-256 を自前実装している ([`sha256`])。

mod automorph;
mod isotope;
mod network;
pub(crate) mod preclean;
mod taut;
mod valence;
pub mod base26;
pub(crate) mod disconnect;
pub(crate) mod formula;
pub(crate) mod layers;
pub(crate) mod normalize;
pub mod number;
pub mod sha256;
pub(crate) mod stereo;

pub use base26::inchi_key_from_string;

use crate::graph::MoleculeGraph;

/// InChI 生成のエラー。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InchiError {
    /// 不正な SMILES ([`inchi_of`] 経由のみ)
    InvalidSmiles(String),
    /// v1 で未対応の構造クラス (実装の進行に応じて縮小)
    Unsupported(String),
}

impl std::fmt::Display for InchiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            InchiError::InvalidSmiles(s) => write!(f, "invalid SMILES: {s}"),
            InchiError::Unsupported(s) => write!(f, "InChI unsupported: {s}"),
        }
    }
}

impl std::error::Error for InchiError {}

/// 分子グラフの Hill 式層を返す (I2)。式のみが必要な場合の公開 API。
pub fn formula(g: &MoleculeGraph) -> String {
    formula::formula_layer(g, &normalize::normalize(g, g).groups)
}

/// 成分ごとの層文字列を `;` で連結する (I20)。
///
/// 連続する同一の非空文字列は `N*` で圧縮する (`c2*1-2;` = 同一成分 2 つ +
/// 空の成分 1 つ)。空文字列は圧縮せず `;` を並べる。全成分が空なら空文字列を
/// 返し、呼び出し側が層自体を省略する (`InChI=1S/Bi.3H` に c/h 層がないのは
/// このため)。
fn join_components(parts: &[String]) -> String {
    join_components_keyed(parts, None)
}

/// [`join_components`] の本体。`keys` が `Some` なら、文字列が一致しても
/// `keys[i] != keys[j]` の隣接成分は圧縮しない (I46)。
///
/// 実 InChI (`ichiprt3.c`) の `/h` 層 (`str_H_atoms`) は圧縮前に
/// `pINChI_Prev->nNumberOfAtoms == pINChI->nNumberOfAtoms` を要求してから
/// `nNum_H` 配列を `memcmp` する — **レンダリング後の文字列同士**ではなく
/// **成分の重原子数 + 生の H 数配列**で同一性を判定している。molrs は
/// レンダリング後の文字列だけを比較していたため、式も重原子数も違う
/// 2 成分 (末端 CH3 が 2 個・内部 CH2 が 2 個という部分だけが偶然同じ文字列
/// になる、例: ペンタン-3-オン `CCC(=O)CC` とブタン `CCCC`) を誤って `2*…`
/// に圧縮してしまっていた。`/c` (`str_Connections`) は `lenConnTable` の
/// 一致 (= 重原子数と等価) を要求してから接続表を `memcmp` するので、
/// 実質的に同じ制約を最初から満たしており today's fix の対象外
/// (エタン+アセチレンのように式が違っても接続表がたまたま一致すれば
/// 圧縮されるのは正しい実 InChI の挙動、詳細は RUST_INCHI_I29_PLAN.md I46 節)。
fn join_components_keyed(parts: &[String], keys: Option<&[usize]>) -> String {
    if parts.iter().all(|s| s.is_empty()) {
        return String::new();
    }
    let mut out = String::new();
    let mut i = 0;
    while i < parts.len() {
        let mut j = i + 1;
        while j < parts.len()
            && parts[j] == parts[i]
            && keys.is_none_or(|k| k[j] == k[i])
        {
            j += 1;
        }
        let count = j - i;
        if i > 0 {
            out.push(';');
        }
        if parts[i].is_empty() {
            // 空成分の連続: 区切りだけを並べる
            for _ in 1..count {
                out.push(';');
            }
        } else {
            if count > 1 {
                out.push_str(&count.to_string());
                out.push('*');
            }
            out.push_str(&parts[i]);
        }
        i = j;
    }
    out
}

/// 標準 InChI (`InChI=1S/…`) を生成する。
///
/// 電荷は q/p 層で中性化して扱う。金属結合は標準 InChI の規約どおり切断し
/// (I20、[`disconnect`])、多成分は `;` 区切りで直列化する。多中心の環互変異性の
/// 一部は未対応。
pub fn to_inchi(g: &MoleculeGraph) -> Result<String, InchiError> {
    let g = &*g.with_coordination_rings();
    let mut reference = crate::stereo::stereo_reference(g);
    // `[H]/[NH+]=C(/C)CC`: プロトンを外すと =NH になるが、もとの =NH2+ に向きはない
    let twin = |x: usize| {
        g.atoms[x].symbol == "N"
            && g.adjacency[x]
                .iter()
                .filter(|&&y| g.atoms[y].symbol == "H")
                .count()
                > 1
    };
    reference.bonds.retain(|&(a, b), _| !twin(a) && !twin(b));
    // 金属結合の切断 (標準 InChI は disconnected-metal 表現) → 電荷正規化
    let disconnected = disconnect::disconnect_metals(g);
    // 電荷正規化 (負の酸点を中性化・陽イオンを脱プロトン、残余 → q、移動 → p)
    let normalize::Normalized { graph, p, groups, stereo_bonds } = normalize::normalize(g, &disconnected);
    let g = &graph;
    // 他に結合先の重原子を持たない裸のプロトン (`[H+]`) は物質として
    // 数えず、丸ごと /p に繰り込む (I64: `[H+]` 単独は `InChI=1S/p+1`、
    // `[H+].[H-]` は `H` の式 + `/q-1/p+1` が実 InChI の出力)。
    let p = p + disconnect::bare_proton_charge(g);

    // 接続表・H まで一致する成分 (立体異性体の混合物) は立体で並べ (I129)、
    // それも同じなら同位体で並べる
    let tgroup = number::tautomer_group_members(g, &groups);
    let isotopes = isotope::Isotopes::new(&disconnected, g, &tgroup);
    let mut parts: Vec<_> = layers::build_components(g, &groups)
        .into_iter()
        .map(|c| {
            let main = stereo::stereo_layers(g, &c, &reference, &tgroup, &stereo_bonds, None);
            let iso = isotopes
                .as_ref()
                .map(|i| stereo::stereo_layers(g, &c, &reference, &tgroup, &stereo_bonds, Some(i)));
            (c, main, iso)
        })
        .collect();
    let charge_key = |c: &layers::Component| {
        let q: i32 = c.inv.iter().map(|&i| g.atoms[i].formal_charge as i32).sum();
        (q != 0, q)
    };
    parts.sort_by(|(a, sa, ia), (b, sb, ib)| {
        layers::compare_components(g, a, b)
            .then_with(|| sa.cmp_for_order(sb))
            .then_with(|| match (ia, ib) {
                (Some(ia), Some(ib)) => ia.cmp_for_order(ib),
                _ => std::cmp::Ordering::Equal,
            })
            // 最後に電荷: 中性が先、次に値の小さい順
            .then_with(|| charge_key(a).cmp(&charge_key(b)))
    });
    let mut comps = Vec::new();
    let mut stereo = Vec::new();
    let mut iso_stereo = Vec::new();
    for (c, main, iso) in parts {
        comps.push(c);
        stereo.push(main);
        iso_stereo.extend(iso);
    }
    // 重原子を含まない H だけの成分 (常に末尾)。c/立体層には何も寄与せず、
    // h 層だけ水素分子 `[H][H]` が `1H` を出す。q 層は通常空欄だが、`[H-]`
    // のように孤立 H 自体が電荷を持つ入力では例外的に寄与する。
    let h_sizes = disconnect::hydrogen_component_sizes(g);
    let h_charges = disconnect::hydrogen_component_charges(g);
    let pad = |mut v: Vec<String>| {
        v.resize(v.len() + h_sizes.len(), String::new());
        v
    };
    let pad_h = |mut v: Vec<String>| {
        v.extend(
            h_sizes
                .iter()
                .map(|&k| disconnect::hydrogen_component_h_layer(k)),
        );
        v
    };

    let formula = formula::formula_layer(g, &groups);
    let c = join_components(&pad(comps.iter().map(layers::connection_layer).collect()));
    // /h の N* 圧縮は文字列一致だけでなく成分の重原子数一致も要る (I46)。
    // 末尾の H のみ成分は骨格原子 1 個 (`HI` の `1H` と `H2` の `1H` は 1 つにまとまる)。
    let h_keys: Vec<usize> = comps
        .iter()
        .map(|c| c.inv.len())
        .chain(h_sizes.iter().map(|_| 1))
        .collect();
    let h = join_components_keyed(
        &pad_h(comps.iter().map(layers::hydrogen_layer).collect()),
        Some(&h_keys),
    );
    // /q は成分ごとの残余電荷 (中性成分は空欄)。H だけの成分は通常 0 のまま
    // 空欄 (`pad`) だが、`[H-]` 系の孤立 H だけは実際の電荷を出す。
    let fmt_q = |sum: i32| {
        if sum == 0 {
            String::new()
        } else {
            format!("{sum:+}")
        }
    };
    let q_parts: Vec<String> = comps
        .iter()
        .map(|comp| {
            let sum: i32 = comp
                .inv
                .iter()
                .map(|&a| g.atoms[a].formal_charge as i32)
                .sum();
            fmt_q(sum)
        })
        .chain(h_charges.iter().map(|&c| fmt_q(c)))
        .collect();
    let q = join_components(&q_parts);
    let b = join_components(&pad(stereo.iter().map(|x| x.b()).collect()));
    let t = join_components(&pad(stereo.iter().map(|x| x.t()).collect()));
    // /m は成分ごとの値を**区切り無しで連結**する (`;` でも、成分ごとに
    // `.` で区切るのでもない、I43)。立体中心の無い成分だけ `.` を
    // プレースホルダとして置く — 定義済みの値どうしは隣り合っても区切りを
    // 挟まない。例: 5 成分中 1〜5 番目が全て定義済みなら `/m01010`、末尾
    // 2 成分が未定義なら `/m11111..`、1 番目が未定義・2〜3 番目が定義済み
    // なら `/m.10` のようになる (以前は `join(".")` で定義済みどうしの間にも
    // 余計な `.` が挟まっていた)。
    let m_layer = |layers: &[stereo::StereoLayers]| -> String {
        if layers.iter().all(|x| x.m.is_none()) {
            return String::new();
        }
        let blanks = std::iter::repeat_n('.', h_sizes.len());
        layers.iter().map(|x| x.m.unwrap_or('.')).chain(blanks).collect()
    };
    let m = m_layer(&stereo);
    // /s は**構造全体で 1 個**であって成分ごとではない (コーパス 2,115 件すべて
    // `/s1`)。従来は成分ごとに並べて `/s1;` のようにしていた。
    let s_char = if stereo.iter().any(|x| x.m.is_some()) {
        "1"
    } else {
        ""
    };

    // 式が完全に空になるのは「入力全体が裸のプロトンだけ」のとき
    // (I64) — `InChI=1S/p+1` のように式区切りの `/` 自体を出さない。
    let mut out = if formula.is_empty() {
        "InChI=1S".to_string()
    } else {
        format!("InChI=1S/{formula}")
    };
    if !c.is_empty() {
        out.push_str("/c");
        out.push_str(&c);
    }
    if !h.is_empty() {
        out.push_str("/h");
        out.push_str(&h);
    }
    // 電荷層 (h の後、立体の前): /q 残余電荷、/p プロトン化
    if !q.is_empty() {
        out.push_str("/q");
        out.push_str(&q);
    }
    if p != 0 {
        out.push_str(&format!("/p{p:+}"));
    }
    // 立体層 (順序: b, t, m, s)
    if !b.is_empty() {
        out.push_str("/b");
        out.push_str(&b);
    }
    if !t.is_empty() {
        out.push_str("/t");
        out.push_str(&t);
    }
    if !m.is_empty() {
        out.push_str("/m");
        out.push_str(&m);
    }
    if !s_char.is_empty() {
        out.push_str("/s");
        out.push_str(s_char);
    }
    // 同位体層 (立体層の後、I37)。立体は主層と違うものだけを出す (I132)
    if let Some(isotopes) = &isotopes {
        // 立体は成分ごとに主層と比べる。同位体のない成分は空欄、主層と同じ成分は `m`
        // (続くときは `2m`)。違う成分が 1 つもなければ層ごと出さない。
        let labelled: Vec<bool> = iso_stereo.iter().map(|x| !x.isotopes().is_empty()).collect();
        let rows = |f: &dyn Fn(&stereo::StereoLayers) -> String| {
            let mut parts: Vec<String> = Vec::new();
            let (mut same, mut differs) = (0, false);
            for ((iso, main), &labelled) in iso_stereo.iter().zip(&stereo).zip(&labelled) {
                let (iso, main) = (f(iso), f(main));
                if labelled && !iso.is_empty() && iso == main {
                    same += 1;
                    if same > 1 {
                        parts.pop();
                    }
                    parts.push(if same > 1 { format!("{same}m") } else { "m".to_string() });
                    continue;
                }
                same = 0;
                let shown = if labelled || iso != main { iso } else { String::new() };
                differs |= !shown.is_empty();
                parts.push(shown);
            }
            if differs { join_components(&pad(parts)) } else { String::new() }
        };
        out.push_str("/i");
        let mut labels: Vec<String> = iso_stereo.iter().map(|x| isotopes.render(&x.isotopes())).collect();
        labels.extend(disconnect::hydrogen_component_isotopes(g));
        out.push_str(&join_components(&labels));
        let pairs = || iso_stereo.iter().map(|x| x.m).zip(stereo.iter().map(|x| x.m));
        let iso_m = if pairs().any(|(iso, main)| iso.is_some() && iso != main) {
            let shown = pairs().zip(&labelled).map(|((iso, main), &labelled)| {
                iso.filter(|_| labelled || iso != main).unwrap_or('.')
            });
            shown.chain(std::iter::repeat_n('.', h_sizes.len())).collect()
        } else {
            String::new()
        };
        let iso_s = if pairs().any(|(iso, main)| iso.is_some() && main.is_none()) { "1" } else { "" };
        for (tag, value) in [
            ('h', isotopes.exchangeable_h()),
            ('b', rows(&|x| x.b())),
            ('t', rows(&|x| x.t())),
            ('m', iso_m),
            ('s', iso_s.to_string()),
        ] {
            if !value.is_empty() {
                out.push('/');
                out.push(tag);
                out.push_str(&value);
            }
        }
    }
    Ok(out)
}

/// SMILES から標準 InChI を生成する便利関数。
pub fn inchi_of(smiles: &str) -> Result<String, InchiError> {
    let g = crate::graph::build_molecule_graph(smiles)
        .map_err(|e| InchiError::InvalidSmiles(e.to_string()))?;
    to_inchi(&g)
}

/// 分子グラフの InChIKey を生成する (I5、v1 範囲)。
pub fn to_inchi_key(g: &MoleculeGraph) -> Result<String, InchiError> {
    let inchi = to_inchi(g)?;
    Ok(inchi_key_from_string(&inchi))
}

/// SMILES から InChIKey を生成する便利関数。
pub fn inchi_key_of(smiles: &str) -> Result<String, InchiError> {
    let inchi = inchi_of(smiles)?;
    Ok(inchi_key_from_string(&inchi))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dative_bonds_to_metals_are_disconnected() {
        for (complex, parts) in [
            ("N->[Fe]", "N.[Fe]"),
            ("C1CN->[Cu]<-N1", "NCCN.[Cu]"),
            ("[Pt]<-n1ccccc1", "[Pt].n1ccccc1"),
            ("CC(C)=O->[Zn]", "CC(C)=O.[Zn]"),
        ] {
            assert_eq!(inchi_of(complex), inchi_of(parts), "{complex}");
        }
    }
    use crate::graph::build_molecule_graph;

    /// 電荷だけ違う成分の順は入力の順によらない。同位体差の基準は `eldata.c` の質量数
    /// 同位体の立体は成分ごとに主層と比べる: 同じなら `m`、同位体がなければ空欄。
    /// 期待値は公式プログラム (inchi-1) の出力。
    #[test]
    fn isotopic_stereo_is_abbreviated_per_component() {
        for (smiles, want) in [
            ("C[C@H](F)Cl.C[C@H](F)CCl.[2H][C@H](C)[C@H](F)Cl", "InChI=1S/2C3H6ClF.C2H4ClF/c1-3(5)2-4;1-2-3(4)5;1-2(3)4/h2*3H,2H2,1H3;2H,1H3/t2*3-;2-/m000/s1/i;2D;/t;2-,3+;/m.1."),
            ("C[C@H](F)Cl.[2H]C[C@H](F)Cl.[2H][C@H](C)[C@H](F)Cl", "InChI=1S/C3H6ClF.2C2H4ClF/c1-2-3(4)5;2*1-2(3)4/h3H,2H2,1H3;2*2H,1H3/t3-;2*2-/m000/s1/i2D;1D;/t2-,3+;m;/m10."),
            ("[2H]C[C@H](F)Cl.[2H]C[C@H](F)CCl.[2H]C[C@H](F)CCCl.C[C@H](F)CCCCl.C[C@H](F)CCCCCl.[2H][C@H](C)O", "InChI=1S/C6H12ClF.C5H10ClF.C4H8ClF.C3H6ClF.C2H4ClF.C2H6O/c1-6(8)4-2-3-5-7;1-5(7)3-2-4-6;1-4(6)2-3-5;1-3(5)2-4;1-2(3)4;1-2-3/h6H,2-5H2,1H3;5H,2-4H2,1H3;4H,2-3H2,1H3;3H,2H2,1H3;2H,1H3;3H,2H2,1H3/t6-;5-;4-;3-;2-;/m00000./s1/i;;3*1D;2D/t;;3m;2-/m..0001/s1"),
            ("[2H][C@H](C)[C@H](F)Cl.[2H]C[C@@H](F)Cl", "InChI=1S/C3H6ClF.C2H4ClF/c1-2-3(4)5;1-2(3)4/h3H,2H2,1H3;2H,1H3/t3-;2-/m01/s1/i2D;1D/t2-,3+;m/m11"),
            ("[2H][C@H](C)O.C/C=C/C", "InChI=1S/C4H8.C2H6O/c1-3-4-2;1-2-3/h3-4H,1-2H3;3H,2H2,1H3/b4-3+;/i;2D/t;2-/m.1/s1"),
            ("[2H]/C(C)=C(\\C)[2H].C/C=C/Cl", "InChI=1S/C4H8.C3H5Cl/c1-3-4-2;1-2-3-4/h3-4H,1-2H3;2-3H,1H3/b4-3+;3-2+/i3D,4D;"),
            ("[2H]/C=C/F.C/C=C/Cl", "InChI=1S/C3H5Cl.C2H3F/c1-2-3-4;1-2-3/h2-3H,1H3;2H,1H2/b3-2+;/i;1D/b;2-1+"),
            ("[2H]C([2H])([2H])[C@H](F)C.C[C@H](F)Cl", "InChI=1S/C3H7F.C2H4ClF/c1-3(2)4;1-2(3)4/h3H,1-2H3;2H,1H3/t;2-/m.0/s1/i1D3;/t3-;/m0./s1"),
            ("[2H]C([2H])([2H])[C@H](F)C.[2H]C[C@@H](F)Cl", "InChI=1S/C3H7F.C2H4ClF/c1-3(2)4;1-2(3)4/h3H,1-2H3;2H,1H3/t;2-/m.1/s1/i1D3;1D/t3-;m/m01/s1"),
            ("[2H]C([2H])([2H])[C@H](F)C.[2H]C[C@@H](F)Cl.[2H]C[C@H](F)Cl", "InChI=1S/C3H7F.2C2H4ClF/c1-3(2)4;2*1-2(3)4/h3H,1-2H3;2*2H,1H3/t;2*2-/m.10/s1/i1D3;2*1D/t3-;2m/m010/s1"),
            ("[2H][C@H](C)[C@@H](F)Cl.[2H]CO", "InChI=1S/C3H6ClF.CH4O/c1-2-3(4)5;1-2/h3H,2H2,1H3;2H,1H3/t3-;/m1./s1/i2D;1D/t2-,3-;"),
            ("[2H][C@@H](C)[C@@H](F)Cl.[2H]C[C@@H](F)Cl", "InChI=1S/C3H6ClF.C2H4ClF/c1-2-3(4)5;1-2(3)4/h3H,2H2,1H3;2H,1H3/t3-;2-/m11/s1/i2D;1D/t2-,3+;m/m01"),
            ("C[C@H](F)Cl.[2H][C@H](C)O.[2H][2H]", "InChI=1S/C2H4ClF.C2H6O.H2/c1-2(3)4;1-2-3;/h2H,1H3;3H,2H2,1H3;1H/t2-;;/m0../s1/i;2D;1+1D/t;2-;/m.1./s1"),
            ("[2H][C@H](C)O.[2H][C@H](C)O.[2H][C@@H](C)O.CO", "InChI=1S/3C2H6O.CH4O/c3*1-2-3;1-2/h3*3H,2H2,1H3;2H,1H3/i3*2D;/t3*2-;/m110./s1"),
        ] {
            assert_eq!(inchi_of(smiles).unwrap(), want, "{smiles}");
        }
    }

    /// 二重結合の候補と未定義の扱い。期待値は公式プログラムと RDKit の一致した出力。
    #[test]
    fn double_bond_candidates() {
        for (smiles, want) in [
            // アリル型の電荷は両端を区別しない
            ("C/C=C/[CH-]C", "InChI=1S/C5H9/c1-3-5-4-2/h3-5H,1-2H3/q-1/b5-3+"),
            ("C/C=C/[CH+]C", "InChI=1S/C5H9/c1-3-5-4-2/h3-5H,1-2H3/q+1/b5-3+"),
            // 金属を切り離した炭素の向きは決まらない
            ("C/C=C(/C)[Sn](C)(C)C", "InChI=1S/C4H7.3CH3.Sn/c1-3-4-2;;;;/h3H,1-2H3;3*1H3;"),
            ("C/C=C([Li])/C=C/C", "InChI=1S/C6H9.Li/c1-3-5-6-4-2;/h3-5H,1-2H3;/b5-3+,6-4?;"),
            // 未定義の環の二重結合と 4 位が互いを支える
            ("CC1CCC(=C/C=C/C)CC1", "InChI=1S/C11H18/c1-3-4-5-11-8-6-10(2)7-9-11/h3-5,10H,6-9H2,1-2H3/b4-3+,11-5?"),
            // NH が 4 つのポルフィリン: 大環は芳香族でなく、書かれた構成が残る
            (
                "Cc1cc2[nH]c1/C=c1/cc/c([nH]1)=C/c1ccc([nH]1)/C=c1/cc/c([nH]1)=C/2",
                "InChI=1S/C21H18N4/c1-13-8-20-11-18-5-4-16(23-18)9-14-2-3-15(22-14)10-17-6-7-19(24-17)12-21(13)25-20/h2-12,22-25H,1H3/b14-9?,15-10?,16-9-,17-10-,18-11-,19-12-,20-11?,21-12?",
            ),
        ] {
            assert_eq!(inchi_of(smiles).unwrap(), want, "{smiles}");
        }
    }

    #[test]
    fn component_charges_and_isotope_masses() {
        for (smiles, want) in [
            ("[Cu+2].[Cu+].[Cu]", "InChI=1S/3Cu/q;+1;+2"),
            ("[Fe+3].[Fe+2].[Fe-2].[Fe-].[Fe]", "InChI=1S/5Fe/q;-2;-1;+2;+3"),
            ("[CH3+].[CH3-]", "InChI=1S/2CH3/h2*1H3/q-1;+1"),
            ("[Sr+2].[Cr]([O-])([O-])(=O)=O", "InChI=1S/Cr.4O.Sr/q;;;2*-1;+2"),
            ("[O-][Cr](=O)(=O)[O-].[Sr+2]", "InChI=1S/Cr.4O.Sr/q;;;2*-1;+2"),
            ("[Cu+2].[63Cu].[Cu+]", "InChI=1S/3Cu/q;+1;+2/i1-1;;"),
            ("[63Cu+2].[Cu].[63Cu]", "InChI=1S/3Cu/q;+2;/i2*1-1;"),
            ("[79Br]CC", "InChI=1S/C2H5Br/c1-2-3/h2H2,1H3/i3-1"),
            ("[81Br]CC", "InChI=1S/C2H5Br/c1-2-3/h2H2,1H3/i3+1"),
            ("[80Se]", "InChI=1S/Se/i1+1"),
            ("[2H][2H].[HH].[3HH].[2HH]", "InChI=1S/4H2/h4*1H/i1+2;1+1D;1+1;"),
            ("[H-].[H].[HH].[Na+]", "InChI=1S/Na.H2.2H/h;1H;;/q+1;;;-1"),
            ("[2H+]", "InChI=1S/p+1/i/hD"),
            ("I.I.[HH]", "InChI=1S/2HI.H2/h3*1H"),
            ("C[C@H](F)CP([2H])C", "InChI=1S/C4H10FP/c1-4(5)3-6-2/h4,6H,3H2,1-2H3/t4-,6?/m0/s1/i6D"),
            ("[1H][1H]", "InChI=1S/H2/h1H/i1+0H"),
            ("C[2H].[2H][Sn]([2H])[H]", "InChI=1S/CH4.Sn.3H/h1H4;;;;/i1D;;2*1+1;"),
        ] {
            assert_eq!(inchi_of(smiles).unwrap(), want, "{smiles}");
        }
    }

    #[test]
    fn formula_public_api() {
        let g = build_molecule_graph("CC(=O)O").unwrap();
        assert_eq!(formula(&g), "C2H4O2");
    }

    fn inchi(smiles: &str) -> String {
        inchi_of(smiles).unwrap()
    }

    /// 標準 InChI は金属結合を切断する (I20)。等方開裂 (金属-C/H) では電荷が
    /// 付かず、異方開裂 (金属-ハロゲン) では `/q`+`/p` が現れる。
    #[test]
    fn metal_bonds_are_disconnected() {
        assert_eq!(inchi("C[Hg]C"), "InChI=1S/2CH3.Hg/h2*1H3;");
        assert_eq!(inchi("C[Sn](C)(C)C"), "InChI=1S/4CH3.Sn/h4*1H3;");
        assert_eq!(inchi("CC[Hg]CC"), "InChI=1S/2C2H5.Hg/c2*1-2;/h2*1H2,2H3;");
        assert_eq!(inchi("C[Hg]Cl"), "InChI=1S/CH3.ClH.Hg/h1H3;1H;/q;;+1/p-1");
        assert_eq!(
            inchi("CC[Hg]Br"),
            "InChI=1S/C2H5.BrH.Hg/c1-2;;/h1H2,2H3;1H;/q;;+1/p-1"
        );
    }

    /// 金属水素化物は金属-H も切れ、H が独立成分になる (c/h 層は空欄のまま)。
    #[test]
    fn metal_hydrides_split_off_bare_hydrogens() {
        assert_eq!(inchi("[BiH3]"), "InChI=1S/Bi.3H");
        assert_eq!(inchi("[SnH4]"), "InChI=1S/Sn.4H");
        assert_eq!(inchi("C[PbH3]"), "InChI=1S/CH3.Pb.3H/h1H3;;;;");
        assert_eq!(
            inchi("CC[SnH2]CC"),
            "InChI=1S/2C2H5.Sn.2H/c2*1-2;;;/h2*1H2,2H3;;;"
        );
    }

    /// 水素分子は「骨格原子 1 個 + 結合 H 1 個」の単一成分 (孤立 H とは別扱い)。
    #[test]
    fn dihydrogen_is_a_single_component() {
        assert_eq!(inchi("[H][H]"), "InChI=1S/H2/h1H");
    }

    /// 塩は成分ごとに層が `;` で区切られ、`/q` は成分ごと・`/p` は全体で 1 つ。
    #[test]
    fn salts_serialize_per_component() {
        assert_eq!(
            inchi("[Na+].CC(=O)[O-]"),
            "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1"
        );
        assert_eq!(
            inchi("[K+].[K+].[O-]C(=O)CCC(=O)[O-]"),
            "InChI=1S/C4H6O4.2K/c5-3(6)1-2-4(7)8;;/h1-2H2,(H,5,6)(H,7,8);;/q;2*+1/p-2"
        );
        assert_eq!(
            inchi("[NH4+].CC(=O)[O-]"),
            "InChI=1S/C2H4O2.H3N/c1-2(3)4;/h1H3,(H,3,4);1H3"
        );
    }

    /// 成分順序は「炭素数降順 → 重原子数降順 → H 数降順」(I29)。
    #[test]
    fn component_order_is_by_descending_carbon_then_size() {
        // 炭素数が主キー: C6H5 (6) が C2H4O2 (2) より先。重原子数は 6 < 4 では
        // ないので、旧規則 (重原子数昇順) では逆順になっていた。
        assert_eq!(
            inchi("CC(=O)O.C1=CC=C(C=C1)[Hg]"),
            "InChI=1S/C6H5.C2H4O2.Hg/c1-2-4-6-5-3-1;1-2(3)4;/h1-5H;1H3,(H,3,4);"
        );
        // 炭素数が並べば重原子数降順: C9H12O (10) → CO (2) → Fe (1)。
        assert!(
            inchi("C/C=C/C=C/C=C/C(=O)OC.[C-]#[O+].[C-]#[O+].[C-]#[O+].[Fe]")
                .starts_with("InChI=1S/C9H12O2.3CO.Fe/")
        );
    }

    /// I53: 硫酸ナトリウムの実 InChI は `2Na.H2O4S` (カチオン先頭)。旧規則
    /// (炭素数降順→重原子数降順) では `H2O4S.2Na` になり説明できなかったが、
    /// `ichimake.c::CompareHillFormulasNoH` 準拠のトークン単位比較
    /// (H を除いた式を要素ごとに比較、Na < O のため Na が先) で正しく
    /// 再現できる。旧テスト名は「既知の残差」だったが、これはもう残差では
    /// ない。
    #[test]
    fn monoatomic_cation_before_polyatomic_anion() {
        assert_eq!(
            inchi("[Na+].[Na+].[O-]S(=O)(=O)[O-]"),
            "InChI=1S/2Na.H2O4S/c;;1-5(2,3)4/h;;(H2,1,2,3,4)/q2*+1;/p-2"
        );
    }

    /// 非金属 (B/Si/As/Te) は切断されない — 金属表の境界の回帰テスト。
    #[test]
    fn metalloids_stay_connected() {
        assert_eq!(inchi("CC[AsH2]"), "InChI=1S/C2H7As/c1-2-3/h2-3H2,1H3");
        assert!(!inchi("Br[SiH2]C").contains('.'));
        assert!(!inchi("CB(O)O").contains('.'));
    }
}
