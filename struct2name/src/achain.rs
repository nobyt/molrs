//! 鎖の骨格置換命名 (P-15.4.3, P-51.4): 炭素の間にヘテロの単位が 4 つ以上ある鎖 (`2,5,8,11-tetraoxatridecane`)。

use super::*;

/// 鎖の端になれるヘテロ原子 (P-51.4.1.4)。
const END: &[&str] = &["P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb", "B"];

impl Namer<'_> {
    /// ヘテロ原子を含む鎖か。
    pub(super) fn is_achain(&self, p: &[usize]) -> bool {
        p.iter().any(|&a| !self.m.is_c(a))
    }

    /// 鎖の中に `oxo`, `imino` を付けて書けるアシル型の炭素 (`methyl 2,9,16-trioxo-3,10,17-triazatriacontan-30-oate`,
    /// P-51.4.1.3, P-65.6.3.3.4.3)。α-アミノ酸の残基 (ペプチド) は除く。
    fn a_acyl(&self, c: usize) -> bool {
        let m = self.m;
        let amine = |b: usize| m.is_c(b) && m.adj[b].iter().any(|x| m.el(x.0) == "N" && x.0 != c);
        self.chain_c(c) && m.acyl(c).is_some_and(|k| !m.in_ring(k.x) && m.atoms[k.x].q == 0 && !k.z.iter().any(|&b| amine(b)))
    }

    /// 鎖の中に書けるヘテロ原子。ペプチドの N と電荷のあるものは除く。
    fn a_atom(&self, a: usize) -> bool {
        let m = self.m;
        let near = |c: usize| m.is_acyl_c(c) && !self.a_acyl(c) || m.el(a) == "N" && !m.is_acyl_c(c) && m.is_c(c) && m.adj[c].iter().any(|x| x.0 != a && m.acyl(x.0).is_some());
        let peptide = m.el(a) == "N" && m.adj[a].iter().any(|x| m.is_acyl_c(x.0)) && m.adj[a].iter().any(|x| near(x.0));
        let kind = matches!(m.el(a), "O" | "S" | "Se" | "Te" | "N") || END.contains(&m.el(a));
        kind && !m.in_ring(a) && m.atoms[a].q == 0 && m.atoms[a].iso.is_none() && m.atoms[a].rs.is_none() && !peptide && if matches!(m.el(a), "S" | "Se" | "Te") {
            // `…-3-oxo-2,4-dioxa-3lambda4-thia…` (P-65.3)
            m.adj[a].iter().all(|x| x.1 == 1 || matches!(m.el(x.0), "O" | "S") && m.atoms[x.0].q == 0)
        } else {
            m.lambda(a).is_none() && m.adj[a].iter().all(|x| x.1 == 1)
        }
    }

    /// ヘテロの単位の数。`-SS-`, `-SOS-` は 1 つ、`-OSiH2O-` は 3 つ (P-51.4.1.1)。
    fn units(&self, p: &[usize]) -> usize {
        let m = self.m;
        p.split(|&a| m.is_c(a))
            .filter(|r| !r.is_empty())
            .map(|r| {
                let el: Vec<&str> = r.iter().map(|&a| m.el(a)).collect();
                let unit = |s: &[&str]| {
                    let same = s.iter().all(|e| *e == s[0]);
                    same || s.len() % 2 == 1 && s[0] != "O" && s.iter().enumerate().all(|(i, e)| *e == if i % 2 == 0 { s[0] } else { "O" })
                };
                // 名前のある単位への、いちばん少ない分け方 (`-Si-O-Si-Si-` は 2 つ)
                let mut least = vec![0; el.len() + 1];
                for i in 1..=el.len() {
                    least[i] = 1 + (0..i).filter(|&j| unit(&el[j..i])).map(|j| least[j]).min().unwrap_or(i - 1);
                }
                least[el.len()]
            })
            .sum()
    }

    /// 骨格置換命名を使う鎖のうち上位のもの (P-44.3)。`own`: 主特性基の原子 (鎖に入れない)、
    /// `also`: 鎖に入れてよい主特性基の付く炭素、`has`: 鎖の条件 (合わなければ None) と、鎖にある主特性基の数。
    pub(super) fn a_chains(&self, starts: &[usize], own: &HashSet<usize>, also: &HashSet<usize>, has: &dyn Fn(&[usize]) -> Option<usize>) -> Vec<Vec<usize>> {
        let m = self.m;
        if self.opt.full || m.atoms.len() > 250 || (0..m.atoms.len()).filter(|&a| !m.is_c(a) && self.a_atom(a)).count() < 4 {
            return vec![];
        }
        let ok = |v: usize| !own.contains(&v) && (also.contains(&v) && m.is_c(v) || m.is_c(v) && self.chain_c(v) && (!m.is_acyl_c(v) || self.a_acyl(v)) || self.a_atom(v));
        let end = |v: usize| m.is_c(v) || END.contains(&m.el(v));
        let mut out: Vec<Vec<usize>> = Vec::new();
        for &s in starts.iter().filter(|&&s| ok(s) && end(s)) {
            out.extend(self.chain_paths(s, &ok).into_iter().filter(|p| {
                let e = *p.last().unwrap();
                (s < e || starts.len() == 1) && end(e) && p.iter().any(|&a| m.is_c(a)) && self.units(p) >= 4 && has(p).is_some()
            }));
        }
        let k = |p: &Vec<usize>| {
            let mut el: Vec<usize> = p.iter().filter(|&&a| !m.is_c(a)).map(|&a| rings::a_rank(m.el(a))).collect();
            el.sort();
            let (u, d) = self.unsat(p);
            // ヘテロ原子の位置 (P-44.4.1 (e))
            let het: Vec<usize> = p.iter().copied().filter(|&a| !m.is_c(a)).collect();
            let het = self.chain_locs(p, &het)[0].clone();
            use std::cmp::Reverse as V;
            // 主特性基の数が先 (P-44.1.1)
            (V(has(p)), V(el.len()), V(p.len()), el, V(u), V(d), het, V(self.n_subs(p, own, None)))
        };
        let best = out.iter().map(k).min();
        out.retain(|p| Some(k(p)) == best);
        out
    }

    /// 置換基の付け根 `r` を含む鎖。
    pub(super) fn a_chains_at(&self, r: usize, from: usize) -> Vec<Vec<usize>> {
        let m = self.m;
        let side: Vec<usize> = std::iter::once(r).chain(m.branch(r, from)).filter(|&a| !m.in_ring(a)).collect();
        if side.iter().filter(|&&a| !m.is_c(a)).count() < 4 {
            return vec![];
        }
        self.a_chains(&side, &HashSet::from([from]), &HashSet::new(), &|p| p.contains(&r).then_some(0))
    }
}
