//! 語彙表を最初の 1 文字で引く索引。表の順番は変えない (読みの候補の順になるため)。

use std::sync::LazyLock;

use super::{AcidDef, GroupDef, SuffixDef, ACIDS, GROUPS, SUFFIXES};

/// 表の項目と、その綴りの 1 つ。
type Spelled<D> = (&'static D, &'static str);

/// 最初の文字 (小文字) ごとの項目。
struct ByFirst<T>(Vec<Vec<T>>);

impl<T> ByFirst<T> {
    fn new(items: impl Iterator<Item = (u8, T)>) -> Self {
        let mut v: Vec<Vec<T>> = (0..256).map(|_| Vec::new()).collect();
        for (b, x) in items {
            v[usize::from(b)].push(x);
        }
        ByFirst(v)
    }

    fn get(&self, b: Option<u8>) -> &[T] {
        b.map_or(&[], |b| &self.0[usize::from(b)])
    }
}

/// 最初の文字が `b` の置換基の名前。
pub fn groups(b: Option<u8>) -> &'static [Spelled<GroupDef>] {
    static IX: LazyLock<ByFirst<Spelled<GroupDef>>> = LazyLock::new(|| ByFirst::new(GROUPS.iter().flat_map(|d| d.names.iter().map(move |n| (n.as_bytes()[0], (d, *n))))));
    IX.get(b)
}

/// 最初の文字が `b` の接尾語の名前。
pub fn suffixes(b: Option<u8>) -> &'static [Spelled<SuffixDef>] {
    static IX: LazyLock<ByFirst<Spelled<SuffixDef>>> = LazyLock::new(|| ByFirst::new(SUFFIXES.iter().flat_map(|d| d.names.iter().map(move |n| (n.as_bytes()[0], (d, *n))))));
    IX.get(b)
}

/// どれかの綴りが `b` で始まる酸。
pub fn acids(b: Option<u8>) -> &'static [&'static AcidDef] {
    static IX: LazyLock<ByFirst<&'static AcidDef>> = LazyLock::new(|| {
        ByFirst::new(ACIDS.iter().flat_map(|d| {
            let mut first: Vec<u8> = d.forms().map(|(n, _)| n).chain(d.amide).chain([d.ic]).filter_map(|n| n.bytes().next()).collect();
            first.sort_unstable();
            first.dedup();
            first.into_iter().map(move |b| (b, d))
        }))
    });
    IX.get(b)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 索引を全部の文字で集めると、表の綴りが過不足なく出る。
    #[test]
    fn index_covers_the_tables() {
        let total = |f: &dyn Fn(u8) -> usize| (0..=255u8).map(f).sum::<usize>();
        assert_eq!(total(&|b| groups(Some(b)).len()), GROUPS.iter().map(|d| d.names.len()).sum());
        assert_eq!(total(&|b| suffixes(Some(b)).len()), SUFFIXES.iter().map(|d| d.names.len()).sum());
        for d in ACIDS {
            for n in d.forms().map(|(n, _)| n).chain([d.ic]).filter(|n| !n.is_empty()) {
                assert!(acids(n.bytes().next()).iter().any(|x| std::ptr::eq(*x, d)), "{n}");
            }
        }
        assert!(groups(None).is_empty());
    }
}
