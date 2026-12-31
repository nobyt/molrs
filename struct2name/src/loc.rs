//! ロカント (`3`, `4a`, `1'`)。

use std::cmp::Ordering;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Loc {
    pub n: u32,
    /// 縮合位置の文字 (`4a` の a, 内部原子の `9b1` のような続きも含む)。
    pub s: String,
    pub primes: u8,
}

impl Loc {
    pub fn num(n: usize) -> Loc {
        Loc { n: n as u32, s: String::new(), primes: 0 }
    }

    pub fn parse(t: &str) -> Option<Loc> {
        let body = t.replace('\'', "");
        let k = body.find(|c: char| !c.is_ascii_digit()).unwrap_or(body.len());
        Some(Loc { n: body[..k].parse().ok()?, s: body[k..].to_string(), primes: (t.len() - body.len()) as u8 })
    }

    pub fn primed(&self, p: u8) -> Loc {
        Loc { primes: self.primes + p, ..self.clone() }
    }
}

impl std::fmt::Display for Loc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // `4'a` (`4a'` ではない, P-14.3.5)
        let p = "'".repeat(self.primes as usize);
        // 縮合環の内部の炭素 `4^1` は `41` と書く
        match self.s.strip_prefix('^') {
            Some(d) => write!(f, "{}{d}{p}", self.n),
            None => write!(f, "{}{p}{}", self.n, self.s),
        }
    }
}

impl Ord for Loc {
    fn cmp(&self, o: &Loc) -> Ordering {
        (self.n, &self.s, self.primes).cmp(&(o.n, &o.s, o.primes))
    }
}

impl PartialOrd for Loc {
    fn partial_cmp(&self, o: &Loc) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

pub fn join(v: &[Loc]) -> String {
    v.iter().map(|l| l.to_string()).collect::<Vec<_>>().join(",")
}
