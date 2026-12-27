//! フィンガープリントの入れ物: 固定長ビット列とスパースなカウントベクトル。

use std::collections::BTreeMap;

/// 固定長ビット列フィンガープリント。
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct BitFingerprint {
    n_bits: usize,
    words: Vec<u64>,
}

impl BitFingerprint {
    /// 全ビット 0 の `n_bits` 長フィンガープリント。
    pub fn new(n_bits: usize) -> Self {
        BitFingerprint {
            n_bits,
            words: vec![0; n_bits.div_ceil(64)],
        }
    }

    /// 立っているビット番号の列から作る。
    ///
    /// # Panics
    /// `n_bits` 以上の番号を含むとき。
    pub fn from_on_bits(n_bits: usize, bits: impl IntoIterator<Item = usize>) -> Self {
        let mut fp = Self::new(n_bits);
        for b in bits {
            fp.set(b);
        }
        fp
    }

    /// ビット長。
    pub fn len(&self) -> usize {
        self.n_bits
    }

    /// 1 つもビットが立っていないか。
    pub fn is_empty(&self) -> bool {
        self.words.iter().all(|&w| w == 0)
    }

    /// ビット `i` を立てる。
    ///
    /// # Panics
    /// `i >= len()` のとき。
    pub fn set(&mut self, i: usize) {
        assert!(i < self.n_bits, "bit {i} out of range {}", self.n_bits);
        self.words[i / 64] |= 1 << (i % 64);
    }

    /// ビット `i` が立っているか (範囲外は false)。
    pub fn get(&self, i: usize) -> bool {
        i < self.n_bits && self.words[i / 64] >> (i % 64) & 1 == 1
    }

    /// 立っているビットの数。
    pub fn count_ones(&self) -> usize {
        self.words.iter().map(|w| w.count_ones() as usize).sum()
    }

    /// 立っているビットの割合 (長さ 0 なら 0)。
    pub fn density(&self) -> f64 {
        if self.n_bits == 0 {
            0.0
        } else {
            self.count_ones() as f64 / self.n_bits as f64
        }
    }

    /// 立っているビット番号 (昇順)。
    pub fn on_bits(&self) -> impl Iterator<Item = usize> + '_ {
        self.words.iter().enumerate().flat_map(|(wi, &w)| {
            let mut rest = w;
            std::iter::from_fn(move || {
                if rest == 0 {
                    return None;
                }
                let bit = rest.trailing_zeros() as usize;
                rest &= rest - 1;
                Some(wi * 64 + bit)
            })
        })
    }

    /// 生のワード列 (ビット 0 が最初のワードの最下位)。
    pub fn as_words(&self) -> &[u64] {
        &self.words
    }

    /// 長さを `1/factor` に畳み込む (ビット i → i mod 新しい長さ)。
    ///
    /// # Panics
    /// `factor` が 0、または長さが `factor` で割り切れないとき。
    pub fn fold(&self, factor: usize) -> Self {
        assert!(
            factor > 0 && self.n_bits.is_multiple_of(factor),
            "length {} is not divisible by {factor}",
            self.n_bits
        );
        let n = self.n_bits / factor;
        Self::from_on_bits(n, self.on_bits().map(|b| b % n))
    }

    /// `self` のビットがすべて `other` にも立っているか
    /// (部分構造スクリーニング: クエリ ⊆ ターゲット)。長さが違えば false。
    pub fn is_subset_of(&self, other: &Self) -> bool {
        self.n_bits == other.n_bits
            && self
                .words
                .iter()
                .zip(&other.words)
                .all(|(a, b)| a & !b == 0)
    }

    /// 16 進文字列。バイト順はビット 0 が先頭バイトの最下位 (chemfp FPS 形式と同じ)。
    pub fn to_hex(&self) -> String {
        let mut s = String::with_capacity(self.n_bits.div_ceil(8) * 2);
        for i in 0..self.n_bits.div_ceil(8) {
            let byte = (self.words[i / 8] >> (8 * (i % 8))) as u8;
            s.push_str(&format!("{byte:02x}"));
        }
        s
    }

    /// [`to_hex`](Self::to_hex) の逆変換。桁数・文字・余剰ビットが不正なら None。
    pub fn from_hex(n_bits: usize, hex: &str) -> Option<Self> {
        let n_bytes = n_bits.div_ceil(8);
        if n_bytes.checked_mul(2) != Some(hex.len()) || !hex.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return None;
        }
        let mut fp = Self::new(n_bits);
        for i in 0..n_bytes {
            let byte = u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).ok()?;
            fp.words[i / 8] |= u64::from(byte) << (8 * (i % 8));
        }
        if !n_bits.is_multiple_of(64) && fp.words.last()? >> (n_bits % 64) != 0 {
            return None;
        }
        Some(fp)
    }

    /// 共通して立っているビットの数。
    pub(super) fn common_ones(&self, other: &Self) -> usize {
        self.words
            .iter()
            .zip(&other.words)
            .map(|(a, b)| (a & b).count_ones() as usize)
            .sum()
    }
}

/// スパースなカウントフィンガープリント (特徴 ID → 出現回数)。
///
/// `length` は特徴 ID 空間の大きさ。ハッシュを畳み込まない版では生成器ごとの
/// 最大値になる。長さの違うもの同士は比較できない。
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CountFingerprint {
    length: u64,
    counts: BTreeMap<u64, u32>,
}

impl CountFingerprint {
    /// 空のカウントベクトル。
    pub fn new(length: u64) -> Self {
        CountFingerprint {
            length,
            counts: BTreeMap::new(),
        }
    }

    /// 特徴 ID 空間の大きさ。
    pub fn len(&self) -> u64 {
        self.length
    }

    /// 特徴が 1 つもないか。
    pub fn is_empty(&self) -> bool {
        self.counts.is_empty()
    }

    /// 特徴 `id` を `n` 回分加える。
    ///
    /// # Panics
    /// `id >= len()` のとき。
    pub fn add(&mut self, id: u64, n: u32) {
        assert!(id < self.length, "id {id} out of range {}", self.length);
        if n > 0 {
            *self.counts.entry(id).or_insert(0) += n;
        }
    }

    /// 特徴 `id` の出現回数。
    pub fn get(&self, id: u64) -> u32 {
        self.counts.get(&id).copied().unwrap_or(0)
    }

    /// 非ゼロ要素 (ID 昇順)。
    pub fn iter(&self) -> impl Iterator<Item = (u64, u32)> + '_ {
        self.counts.iter().map(|(&k, &v)| (k, v))
    }

    /// 非ゼロ要素の数。
    pub fn n_features(&self) -> usize {
        self.counts.len()
    }

    /// 出現回数の合計。
    pub fn total(&self) -> u64 {
        self.counts.values().map(|&v| u64::from(v)).sum()
    }

    /// `n_bits` 長に畳み込んだビット列 (出現の有無だけを残す)。
    ///
    /// # Panics
    /// `n_bits` が 0 のとき。
    pub fn to_bits(&self, n_bits: usize) -> BitFingerprint {
        BitFingerprint::from_on_bits(
            n_bits,
            self.counts.keys().map(|&k| (k % n_bits as u64) as usize),
        )
    }

    /// カウントを保ったまま `length` に畳み込む。
    ///
    /// # Panics
    /// `length` が 0 のとき。
    pub fn fold(&self, length: u64) -> Self {
        let mut out = Self::new(length);
        for (k, v) in self.iter() {
            out.add(k % length, v);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bit_basics() {
        let fp = BitFingerprint::from_on_bits(130, [0, 63, 64, 129]);
        assert_eq!(fp.count_ones(), 4);
        assert_eq!(fp.on_bits().collect::<Vec<_>>(), [0, 63, 64, 129]);
        assert!(fp.get(129) && !fp.get(1) && !fp.get(1000));
        assert_eq!(
            fp.fold(2).on_bits().collect::<Vec<_>>(),
            [0, 63, 64] // 129 % 65 = 64
        );
        assert!(BitFingerprint::from_on_bits(130, [63]).is_subset_of(&fp));
        assert!(!BitFingerprint::from_on_bits(130, [62]).is_subset_of(&fp));
    }

    #[test]
    fn hex_round_trip() {
        let fp = BitFingerprint::from_on_bits(12, [0, 9]);
        assert_eq!(fp.to_hex(), "0102");
        assert_eq!(BitFingerprint::from_hex(12, "0102"), Some(fp));
        assert_eq!(BitFingerprint::from_hex(12, "0110"), None); // 範囲外のビット 12
        assert_eq!(BitFingerprint::from_hex(12, "01"), None);
        assert_eq!(BitFingerprint::from_hex(8, "+1"), None);
    }
}
