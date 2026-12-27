//! フィンガープリント間の類似度。
//!
//! 定義と、空ベクトルなど分母が 0 になる場合の値は RDKit `DataStructs` に合わせる。
//! ビット列では a, b を立っているビット数、c を共通ビット数とする。カウント
//! ベクトルでは a, b を出現回数の合計、c を特徴ごとの min の合計とする
//! (min-max 一般化)。
//!
//! ```
//! use molrs::fingerprint::{similarity, BitFingerprint};
//!
//! let a = BitFingerprint::from_on_bits(2048, [1, 5, 80, 1500]);
//! let b = BitFingerprint::from_on_bits(2048, [5, 80, 900]);
//! let t = similarity::tanimoto(&a, &b).unwrap();
//! assert!((t - 0.4).abs() < 1e-12); // 共通 2 / 和集合 5
//! let tv = similarity::tversky(&a, &b, 1.0, 1.0).unwrap();
//! assert!((t - tv).abs() < 1e-12); // α = β = 1 の Tversky は Tanimoto
//! ```

use super::vector::{BitFingerprint, CountFingerprint};
use super::FingerprintError;

/// 類似度計算に必要な集計値。
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Overlap {
    /// 1 つ目の大きさ
    pub a: f64,
    /// 2 つ目の大きさ
    pub b: f64,
    /// 共通部分の大きさ
    pub common: f64,
    /// ベクトルの長さ (off ビットを使う指標用)
    pub length: f64,
}

/// 類似度を計算できるフィンガープリント。
pub trait Fingerprint {
    /// 2 つの重なりを集計する。長さが違えばエラー。
    fn overlap(&self, other: &Self) -> Result<Overlap, FingerprintError>;
}

fn check_len(left: u64, right: u64) -> Result<(), FingerprintError> {
    if left == right {
        Ok(())
    } else {
        Err(FingerprintError::LengthMismatch { left, right })
    }
}

impl Fingerprint for BitFingerprint {
    fn overlap(&self, other: &Self) -> Result<Overlap, FingerprintError> {
        check_len(self.len() as u64, other.len() as u64)?;
        Ok(Overlap {
            a: self.count_ones() as f64,
            b: other.count_ones() as f64,
            common: self.common_ones(other) as f64,
            length: self.len() as f64,
        })
    }
}

impl Fingerprint for CountFingerprint {
    fn overlap(&self, other: &Self) -> Result<Overlap, FingerprintError> {
        check_len(self.len(), other.len())?;
        let (small, large) = if self.n_features() <= other.n_features() {
            (self, other)
        } else {
            (other, self)
        };
        let common: u64 = small
            .iter()
            .map(|(k, v)| u64::from(v.min(large.get(k))))
            .sum();
        Ok(Overlap {
            a: self.total() as f64,
            b: other.total() as f64,
            common: common as f64,
            length: self.len() as f64,
        })
    }
}

/// 類似度の種類。
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Metric {
    /// c / (a + b - c)。Jaccard 係数。
    Tanimoto,
    /// 2c / (a + b)
    Dice,
    /// c / √(ab)
    Cosine,
    /// c / (αa + βb + (1-α-β)c)。α, β は 0 以上。α ≠ β なら非対称で、
    /// α = 1, β = 0 は「1 つ目が 2 つ目に含まれる割合」になる。
    Tversky { alpha: f64, beta: f64 },
    /// c / (2a + 2b - 3c)
    Sokal,
    /// c / length
    Russel,
    /// c(a + b) / 2ab
    Kulczynski,
    /// (c(a + b) - ab) / ab。値域は [-1, 1]。
    McConnaughey,
    /// c / min(a, b)
    Asymmetric,
    /// c / max(a, b)
    BraunBlanquet,
    /// c / (a + b) + d / (2·length - a - b)。d は共通の off ビット数。
    /// ビット列用の指標で、カウントベクトルではエラーになりうる。
    RogotGoldberg,
    /// 一致するビット (on と off の両方) の割合。ビット列用。
    AllBit,
}

impl Metric {
    /// 集計値から類似度を計算する。
    fn evaluate(self, o: Overlap) -> f64 {
        let Overlap {
            a,
            b,
            common: c,
            length: l,
        } = o;
        let ratio = |num: f64, den: f64| if den > 0.0 { num / den } else { 0.0 };
        match self {
            Metric::Tanimoto => ratio(c, a + b - c),
            Metric::Dice => ratio(2.0 * c, a + b),
            Metric::Cosine => ratio(c, (a * b).sqrt()),
            Metric::Tversky { alpha, beta } => {
                if a == 0.0 || b == 0.0 {
                    return 0.0;
                }
                let den = alpha * a + beta * b + (1.0 - alpha - beta) * c;
                if den == 0.0 {
                    1.0
                } else {
                    c / den
                }
            }
            Metric::Sokal => ratio(c, 2.0 * a + 2.0 * b - 3.0 * c),
            Metric::Russel => ratio(c, l),
            Metric::Kulczynski => ratio(c * (a + b), 2.0 * a * b),
            Metric::McConnaughey => ratio(c * (a + b) - a * b, a * b),
            Metric::Asymmetric => ratio(c, a.min(b)),
            Metric::BraunBlanquet => ratio(c, a.max(b)),
            Metric::RogotGoldberg => {
                if a == 0.0 || b == 0.0 {
                    return 0.0;
                }
                let d = l - a - b + c;
                if c == l || d == l {
                    1.0
                } else {
                    ratio(c, a + b) + ratio(d, 2.0 * l - a - b)
                }
            }
            Metric::AllBit => ratio(l - (a + b - 2.0 * c), l),
        }
    }
}

/// 指定した指標で類似度を計算する。
pub fn similarity<F: Fingerprint>(a: &F, b: &F, metric: Metric) -> Result<f64, FingerprintError> {
    if let Metric::Tversky { alpha, beta } = metric {
        let valid = |x: f64| x.is_finite() && x >= 0.0;
        if !valid(alpha) || !valid(beta) {
            return Err(FingerprintError::InvalidOption(format!(
                "Tversky weights must be finite and non-negative: alpha={alpha}, beta={beta}"
            )));
        }
    }
    let o = a.overlap(b)?;
    if matches!(metric, Metric::RogotGoldberg | Metric::AllBit) && o.a.max(o.b) > o.length {
        return Err(FingerprintError::InvalidOption(format!(
            "{metric:?} is only defined for bit fingerprints"
        )));
    }
    Ok(metric.evaluate(o))
}

/// Tanimoto 係数。両方とも空なら 0。
pub fn tanimoto<F: Fingerprint>(a: &F, b: &F) -> Result<f64, FingerprintError> {
    similarity(a, b, Metric::Tanimoto)
}

/// Dice 係数。
pub fn dice<F: Fingerprint>(a: &F, b: &F) -> Result<f64, FingerprintError> {
    similarity(a, b, Metric::Dice)
}

/// コサイン類似度 (Ochiai 係数)。
pub fn cosine<F: Fingerprint>(a: &F, b: &F) -> Result<f64, FingerprintError> {
    similarity(a, b, Metric::Cosine)
}

/// Tversky 指数。`alpha` は `a` 固有の特徴、`beta` は `b` 固有の特徴への重み。
pub fn tversky<F: Fingerprint>(
    a: &F,
    b: &F,
    alpha: f64,
    beta: f64,
) -> Result<f64, FingerprintError> {
    similarity(a, b, Metric::Tversky { alpha, beta })
}

/// 1 対多の類似度。結果は `targets` と同順。
pub fn bulk_similarity<F: Fingerprint>(
    query: &F,
    targets: &[F],
    metric: Metric,
) -> Result<Vec<f64>, FingerprintError> {
    targets
        .iter()
        .map(|t| similarity(query, t, metric))
        .collect()
}

/// 類似度が `threshold` 以上の上位 `k` 件を (index, 類似度) で返す。
/// 類似度の降順、同点は index の昇順。
pub fn top_k<F: Fingerprint>(
    query: &F,
    targets: &[F],
    metric: Metric,
    k: usize,
    threshold: f64,
) -> Result<Vec<(usize, f64)>, FingerprintError> {
    let mut hits: Vec<(usize, f64)> = bulk_similarity(query, targets, metric)?
        .into_iter()
        .enumerate()
        .filter(|&(_, s)| s >= threshold)
        .collect();
    hits.sort_by(|x, y| y.1.total_cmp(&x.1).then(x.0.cmp(&y.0)));
    hits.truncate(k);
    Ok(hits)
}

/// 全対全の対称類似度行列の下三角 (対角を除く)。`result[i][j]` は j < i の値。
/// クラスタリングの入力用。非対称な指標では (i, j) の順で計算する。
pub fn similarity_matrix<F: Fingerprint>(
    fps: &[F],
    metric: Metric,
) -> Result<Vec<Vec<f64>>, FingerprintError> {
    (0..fps.len())
        .map(|i| bulk_similarity(&fps[i], &fps[..i], metric))
        .collect()
}

/// 実数ベクトル (ErG など) の Tanimoto 係数: x·y / (x·x + y·y - x·y)。
pub fn tanimoto_dense(x: &[f64], y: &[f64]) -> Result<f64, FingerprintError> {
    check_len(x.len() as u64, y.len() as u64)?;
    let dot = |p: &[f64], q: &[f64]| p.iter().zip(q).map(|(a, b)| a * b).sum::<f64>();
    let xy = dot(x, y);
    let den = dot(x, x) + dot(y, y) - xy;
    Ok(if den > 0.0 { xy / den } else { 0.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(on: &[usize]) -> BitFingerprint {
        BitFingerprint::from_on_bits(16, on.iter().copied())
    }

    #[test]
    fn bit_metrics() {
        // a = 4, b = 3, c = 2, length = 16
        let (x, y) = (bits(&[0, 1, 2, 3]), bits(&[2, 3, 4]));
        let check = |m: Metric, want: f64| {
            let got = similarity(&x, &y, m).unwrap();
            assert!((got - want).abs() < 1e-12, "{m:?}: {got} != {want}");
        };
        check(Metric::Tanimoto, 2.0 / 5.0);
        check(Metric::Dice, 4.0 / 7.0);
        check(Metric::Cosine, 2.0 / 12f64.sqrt());
        check(Metric::Sokal, 2.0 / 8.0);
        check(Metric::Russel, 2.0 / 16.0);
        check(Metric::Kulczynski, 14.0 / 24.0);
        check(Metric::McConnaughey, 2.0 / 12.0);
        check(Metric::Asymmetric, 2.0 / 3.0);
        check(Metric::BraunBlanquet, 2.0 / 4.0);
        check(Metric::RogotGoldberg, 2.0 / 7.0 + 11.0 / 25.0);
        check(Metric::AllBit, 13.0 / 16.0);
    }

    #[test]
    fn tversky_special_cases() {
        let (x, y) = (bits(&[0, 1, 2, 3]), bits(&[2, 3, 4]));
        let tv = |a, b| tversky(&x, &y, a, b).unwrap();
        assert!((tv(1.0, 1.0) - tanimoto(&x, &y).unwrap()).abs() < 1e-12);
        assert!((tv(0.5, 0.5) - dice(&x, &y).unwrap()).abs() < 1e-12);
        assert!((tv(1.0, 0.0) - 2.0 / 4.0).abs() < 1e-12); // x のうち y に含まれる割合
        assert!((tv(0.0, 1.0) - 2.0 / 3.0).abs() < 1e-12);
        assert!(tversky(&x, &y, -0.1, 1.0).is_err());
        assert!(tversky(&x, &y, f64::NAN, 1.0).is_err());
    }

    #[test]
    fn empty_and_mismatched() {
        let e = bits(&[]);
        assert_eq!(tanimoto(&e, &e).unwrap(), 0.0);
        assert_eq!(tversky(&e, &bits(&[1]), 0.3, 0.7).unwrap(), 0.0);
        assert_eq!(cosine(&e, &bits(&[1])).unwrap(), 0.0);
        assert!(tanimoto(&e, &BitFingerprint::new(32)).is_err());
    }

    #[test]
    fn count_metrics() {
        let mk = |v: &[(u64, u32)]| {
            let mut c = CountFingerprint::new(100);
            v.iter().for_each(|&(k, n)| c.add(k, n));
            c
        };
        let (x, y) = (mk(&[(1, 3), (2, 1)]), mk(&[(1, 1), (3, 2)]));
        assert!((tanimoto(&x, &y).unwrap() - 1.0 / 6.0).abs() < 1e-12);
        assert!((dice(&x, &y).unwrap() - 2.0 / 7.0).abs() < 1e-12);
        // off ビットを使う指標は、合計が長さを超えるカウントには定義されない
        let big = mk(&[(1, 200)]);
        assert!(similarity(&big, &x, Metric::AllBit).is_err());
    }

    #[test]
    fn ranking() {
        let q = bits(&[0, 1, 2, 3]);
        let db = [bits(&[0]), bits(&[0, 1, 2, 3]), bits(&[9]), bits(&[1])];
        let hits = top_k(&q, &db, Metric::Tanimoto, 3, 0.1).unwrap();
        assert_eq!(hits, [(1, 1.0), (0, 0.25), (3, 0.25)]);
        let m = similarity_matrix(&db, Metric::Tanimoto).unwrap();
        assert_eq!(m[1], [0.25]);
        assert_eq!(m[3].len(), 3);
    }

    #[test]
    fn dense() {
        let t = tanimoto_dense(&[1.0, 0.5], &[1.0, 0.0]).unwrap();
        assert!((t - 1.0 / 1.25).abs() < 1e-12);
        assert_eq!(tanimoto_dense(&[0.0], &[0.0]).unwrap(), 0.0);
    }
}
