//! 字句レベルの道具: 大文字小文字を区別しない照合、ロカント、倍数、括弧。

use crate::ast::Locant;

pub struct Lexer<'a> {
    s: &'a str,
    lo: String,
}

pub const GREEK_LOCANTS: &[&str] = &["alpha", "beta", "gamma", "delta", "epsilon", "omega"];
const ELEMENT_LOCANTS: &[&str] = &["Se", "Si", "As", "Te", "Ge", "Sn", "N", "O", "S", "P", "B", "C"];

/// von Baeyer 記述子の読み: (主環と主橋, 副橋 (長さ, x, y), 原子数, 次の位置)。
pub type VbDesc = ([u32; 3], Vec<[u32; 3]>, u32, usize);

impl<'a> Lexer<'a> {
    pub fn new(s: &'a str) -> Lexer<'a> {
        Lexer { s, lo: s.to_ascii_lowercase() }
    }

    pub fn text(&self) -> &'a str {
        self.s
    }

    pub fn lo(&self, s: usize, e: usize) -> &str {
        self.lo.get(s..e).unwrap_or("")
    }

    pub fn raw(&self, s: usize, e: usize) -> &'a str {
        self.s.get(s..e).unwrap_or("")
    }

    /// 位置 p から小文字の綴り `lit` が続くか (大文字小文字を区別しない)。
    #[inline]
    pub fn at(&self, p: usize, lit: &str) -> bool {
        let (lo, lit) = (self.lo.as_bytes(), lit.as_bytes());
        // 辞書を順に調べるときは、ほとんどが最初の 1 文字で決まる
        match (lit.first(), lo.get(p)) {
            (Some(a), Some(b)) => a == b && lo[p..].starts_with(lit),
            (Some(_), None) => false,
            (None, _) => p <= lo.len(),
        }
    }

    /// 同位体の記述子 `(18F)`, `(2H3)`, `(13C2,15N)` と、その後ろの位置。後ろは英小文字の語。
    pub fn isotope_spec(&self, p: usize, end: usize) -> Option<(Vec<crate::ast::IsotopeSpec>, usize)> {
        let b = self.s.as_bytes();
        if p >= end || b.get(p) != Some(&b'(') {
            return None;
        }
        let close = p + 1 + b.get(p + 1..end.min(b.len()))?.iter().position(|&c| c == b')')?;
        let mut out = Vec::new();
        // `(2,3,4,5,6-2H5)`, `(2,3-13C2)`: 前にロカント
        let mut locs: Vec<String> = Vec::new();
        for tok in self.s[p + 1..close].split(',') {
            let (loc, item) = match tok.split_once('-') {
                Some((l, it)) => (Some(l), it),
                None => (None, tok),
            };
            // `(N-2H1)acetamide`, `(O-2H)acetic acid`
            let hetero = |x: &str| matches!(x.trim_end_matches(|c: char| c == '\'' || c.is_ascii_digit()), "N" | "O" | "S");
            let is_locant = |x: &str| hetero(x) || !x.is_empty() && x.trim_end_matches('\'').bytes().all(|c| c.is_ascii_digit() || c.is_ascii_lowercase()) && x.as_bytes()[0].is_ascii_digit();
            if loc.is_none() && is_locant(item) && !item.bytes().any(|c| c.is_ascii_uppercase() && !hetero(item)) {
                locs.push(item.to_string());
                continue;
            }
            if let Some(l) = loc {
                if !is_locant(l) {
                    return None;
                }
                locs.push(l.to_string());
            } else if !locs.is_empty() {
                return None;
            }
            let ib = item.as_bytes();
            let mut i = 0;
            while i < ib.len() && ib[i].is_ascii_digit() {
                i += 1;
            }
            if i == 0 || i >= ib.len() || !ib[i].is_ascii_uppercase() {
                return None;
            }
            let mass: u16 = item[..i].parse().ok()?;
            let mut j = i + 1;
            if j < ib.len() && ib[j].is_ascii_lowercase() {
                j += 1;
            }
            let el = &item[i..j];
            let count: u8 = if j == ib.len() { 1 } else { item[j..].parse().ok()? };
            if !matches!(el, "H" | "B" | "C" | "N" | "O" | "F" | "P" | "S" | "Cl" | "Br" | "I" | "Se" | "Si" | "Ga" | "Tc" | "In" | "Cu" | "Ge" | "As" | "Sn" | "Te" | "At") && crate::writers::cip::atomic_number(el) == 0 {
                return None;
            }
            // PubChem の `trideuterio(113C)methyl` = (1-13C): 質量数がありえなければ前の数字はロカント
            let plausible = |m: u16| {
                let r = match el {
                    "H" => 1..=3,
                    "B" => 8..=13,
                    "C" => 9..=17,
                    "N" => 12..=17,
                    "O" => 14..=20,
                    "F" => 17..=20,
                    "Si" => 22..=36,
                    "P" => 28..=35,
                    "S" => 31..=38,
                    "Cl" => 31..=43,
                    "Cu" => 60..=68,
                    "Ga" => 64..=74,
                    "Se" => 70..=84,
                    "Br" => 74..=84,
                    "Tc" => 93..=101,
                    "In" => 108..=117,
                    "Ge" => 64..=78,
                    "As" => 68..=79,
                    "Sn" => 108..=128,
                    "Te" => 114..=136,
                    "At" => 205..=219,
                    "I" => 117..=135,
                    // ほかの元素: 陽子数の 2 倍から 3 倍
                    _ => {
                        let z = crate::writers::cip::atomic_number(el) as u16;
                        2 * z..=3 * z
                    }
                };
                r.contains(&m)
            };
            let mut mass = mass;
            if !plausible(mass) && loc.is_none() {
                let k = (1..i).find(|&k| item[k..i].parse().ok().is_some_and(&plausible) && !item[k..].starts_with('0'))?;
                locs.push(item[..k].to_string());
                mass = item[k..i].parse().ok()?;
            }
            out.push((mass, el.to_string(), count, std::mem::take(&mut locs)));
        }
        if !locs.is_empty() {
            return None;
        }
        let q = close + 1;
        let b = self.lo.as_bytes();
        // `(5-14C)-1,3-dioxane`: 後ろのロカントの前のハイフン
        let hyphen = b.get(q) == Some(&b'-') && b.get(q + 1).is_some_and(|c| c.is_ascii_digit() || *c == b'[');
        // `(5-13C)[1,2,4]triazolo[4,3-a]pyridine`
        let locs = b.get(q) == Some(&b'[') && b.get(q + 1).is_some_and(|c| c.is_ascii_digit());
        if out.is_empty() || !(hyphen || locs || b.get(q).is_some_and(|c| c.is_ascii_lowercase())) || q >= end {
            return None;
        }
        Some((out, q))
    }

    pub fn byte(&self, p: usize) -> Option<u8> {
        self.s.as_bytes().get(p).copied()
    }

    pub fn lo_byte(&self, p: usize) -> Option<u8> {
        self.lo.as_bytes().get(p).copied()
    }

    pub fn trim(&self, mut s: usize, mut e: usize) -> (usize, usize) {
        while s < e && self.byte(s) == Some(b' ') {
            s += 1;
        }
        while e > s && self.byte(e - 1) == Some(b' ') {
            e -= 1;
        }
        (s, e)
    }

    /// 括弧の深さ 0 の `sep` で [s, e) を分ける。
    pub fn split_top(&self, s: usize, e: usize, sep: u8) -> Vec<(usize, usize)> {
        let b = self.s.as_bytes();
        let mut out = Vec::new();
        let mut depth = 0i32;
        let mut start = s;
        for (i, &c) in b.iter().enumerate().take(e).skip(s) {
            match c {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                c if c == sep && depth == 0 => {
                    if i > start {
                        out.push((start, i));
                    }
                    start = i + 1;
                }
                _ => {}
            }
        }
        if e > start {
            out.push((start, e));
        }
        out
    }

    /// p の開き括弧に対応する閉じ括弧の位置。
    pub fn match_bracket(&self, p: usize, end: usize) -> Option<usize> {
        let b = self.s.as_bytes();
        let open = *b.get(p)?;
        let close = match open {
            b'(' => b')',
            b'[' => b']',
            b'{' => b'}',
            _ => return None,
        };
        let mut depth = 0i32;
        for (i, &c) in b.iter().enumerate().take(end).skip(p) {
            if matches!(c, b'(' | b'[' | b'{') {
                depth += 1;
            } else if matches!(c, b')' | b']' | b'}') {
                depth -= 1;
                if depth == 0 {
                    return if c == close { Some(i) } else { None };
                }
            }
        }
        None
    }

    /// 倍数語の候補 (位置 p から始まるもの全部)。
    pub fn mults(&self, p: usize, table: &[(&str, u32)]) -> Vec<(u32, usize)> {
        let mut out: Vec<(u32, usize)> = table.iter().filter(|(n, _)| self.at(p, n)).map(|(n, m)| (*m, p + n.len())).collect();
        // 21 以上の倍数 (`henicosaoxa`, `triacontamethyl`) は鎖の語幹 + a
        if table.first() == Some(&("di", 2)) {
            // 最初の文字ごと
            static BIG: std::sync::OnceLock<Vec<Vec<(String, u32)>>> = std::sync::OnceLock::new();
            let big = BIG.get_or_init(|| {
                let mut v = vec![vec![]; 256];
                for n in 21..400 {
                    let w = format!("{}a", crate::lexicon::stem(n));
                    v[usize::from(w.as_bytes()[0])].push((w, n));
                }
                v
            });
            let big = self.lo_byte(p).map(|b| big[usize::from(b)].as_slice()).unwrap_or_default();
            out.extend(big.iter().filter(|(n, _)| self.at(p, n)).map(|(n, m)| (*m, p + n.len())));
        }
        out
    }

    fn is_delim(&self, p: usize) -> bool {
        match self.byte(p) {
            None => true,
            Some(c) => matches!(c, b',' | b'-' | b'(' | b')' | b'\'' | b'H' | b':' | b']'),
        }
    }

    /// ロカント 1 つ (`2`, `4a`, `2'`, `N`, `N1`, `Se`)。
    pub fn locant(&self, p: usize, end: usize) -> Option<(Locant, usize)> {
        let b = self.s.as_bytes();
        let mut q = p;
        if q < end && b[q].is_ascii_digit() {
            while q < end && b[q].is_ascii_digit() && q - p < 3 {
                q += 1;
            }
            if q < end && b[q].is_ascii_lowercase() && self.is_delim(q + 1) {
                q += 1;
            } else if q + 1 < end && (b[q].is_ascii_lowercase() || b[q] == b'^') && b[q + 1].is_ascii_digit() && self.is_delim(q + 2) {
                // 縮合環の内部の炭素 `3a1`, `4^1` (P-25.3.3.3)
                q += 2;
            }
        } else if let Some(g) = GREEK_LOCANTS.iter().find(|g| self.s.get(q..).is_some_and(|r| r.starts_with(**g))) {
            // CAS の鎖の位置 `alpha,alpha-dimethyl`, `beta-hydroxy`
            q += g.len();
            let mut r = q;
            while r < end && b[r] == b'\'' {
                r += 1;
            }
            if !matches!(self.byte(r), Some(b',' | b'-')) {
                return None;
            }
        } else {
            let el = ELEMENT_LOCANTS.iter().find(|e| self.s.get(q..).is_some_and(|r| r.starts_with(**e)))?;
            q += el.len();
            // `N'1` (1 位の hydrazide の N')
            let qp = q;
            while q < end && b[q] == b'\'' {
                q += 1;
            }
            if !(q > qp && q < end && b[q].is_ascii_digit()) {
                q = qp;
            }
            let q0 = q;
            while q < end && b[q].is_ascii_digit() {
                q += 1;
            }
            // `N3a` (縮合環の文字付きの位置)
            if q > q0 && q < end && b[q].is_ascii_lowercase() && matches!(b.get(q + 1), Some(b',' | b'-' | b'\'')) {
                q += 1;
            }
            let mut r = q;
            while r < end && b[r] == b'\'' {
                r += 1;
            }
            if !matches!(self.byte(r), Some(b',' | b'-' | b':' | b')')) {
                return None;
            }
        }
        while q < end && b[q] == b'\'' {
            q += 1;
        }
        // 複合ロカント `1(10)` (二重結合の相手が次の番号でないとき)
        if b.get(q) == Some(&b'(') && p < q && b[p].is_ascii_digit() {
            let mut r = q + 1;
            while r < end && b[r].is_ascii_digit() {
                r += 1;
            }
            if r > q + 1 && r < end && b[r].is_ascii_lowercase() {
                r += 1;
            }
            if r > q + 1 && b.get(r) == Some(&b')') {
                q = r + 1;
            }
        }
        let mut text = self.s[p..q].to_string();
        // PubChem の `2-N-ethyl`, `1-N,3-N-dimethyl` = N2, N1, N3
        if b[p].is_ascii_digit() && b.get(q) == Some(&b'-') {
            // CAS の糖・ヌクレオシド `2'-C-methyl` (炭素の上の置換基: ほかの位置の O-, N- と区別する)
            for el in ["N", "O", "S", "C"] {
                if el == "C" && !self.s[p..q].ends_with('\'') {
                    continue;
                }
                let mut e = q + 1 + el.len();
                if !self.s.get(q + 1..).is_some_and(|r| r.starts_with(el)) {
                    continue;
                }
                // `1-N',6-N'-bis(...)hexanedihydrazide` = N'1, N'6 (1 位の hydrazide の N')
                let e0 = e;
                while b.get(e) == Some(&b'\'') {
                    e += 1;
                }
                if matches!(b.get(e), Some(b',' | b'-')) {
                    text = format!("{el}{}{text}", "'".repeat(e - e0));
                    q = e;
                    break;
                }
            }
        }
        // λ 標記 `1lambda6`
        let mut lambda = None;
        if let Some((n, q2)) = self.lambda_at(q, end) {
            lambda = Some(n);
            q = q2;
        }
        Some((Locant { text, span: p..q, lambda }, q))
    }

    /// `lambda6` (正規化済み) を読む。
    pub fn lambda_at(&self, p: usize, end: usize) -> Option<(u8, usize)> {
        let b = self.s.as_bytes();
        if !self.s.get(p..end)?.starts_with("lambda") {
            return None;
        }
        let mut q = p + 6;
        let st = q;
        while q < end && b[q].is_ascii_digit() {
            q += 1;
        }
        if q == st {
            return None;
        }
        Some((self.s[st..q].parse().ok()?, q))
    }

    /// カンマ区切りのロカント列。
    pub fn locant_list(&self, p: usize, end: usize) -> Option<(Vec<Locant>, usize)> {
        let (l, mut q) = self.locant(p, end)?;
        let mut v = vec![l];
        while self.byte(q) == Some(b',') {
            let (l, q2) = self.locant(q + 1, end)?;
            v.push(l);
            q = q2;
        }
        // CAS の糖 `2',3'-O-(1-methylethylidene)`, `3',5'-bis-O-...`: 最後の O- は並び全体のもの
        if v.len() > 1 {
            let last = v.last().unwrap().text.clone();
            if last.strip_prefix('O').is_some_and(|r| r.ends_with('\'') && r.starts_with(|c: char| c.is_ascii_digit()))
                && v[..v.len() - 1].iter().all(|l| l.text.ends_with('\'') && l.text.starts_with(|c: char| c.is_ascii_digit()))
            {
                let n = v.len() - 1;
                for l in v.iter_mut().take(n) {
                    l.text = format!("O{}", l.text);
                }
            }
        }
        Some((v, q))
    }

    /// 環集合のロカント `1,1':4',1''` (`:` で区切った 2 つ組。1 つは `:` が要る)。並べて返す。
    pub fn assembly_lead(&self, p: usize, end: usize) -> Option<(Vec<Locant>, usize)> {
        let (mut v, mut q) = self.locant_list(p, end)?;
        if v.len() != 2 || self.byte(q) != Some(b':') {
            return None;
        }
        while self.byte(q) == Some(b':') {
            let (w, q2) = self.locant_list(q + 1, end)?;
            if w.len() != 2 {
                return None;
            }
            v.extend(w);
            q = q2;
        }
        Some((v, q))
    }

    /// 指示水素 `1H-`, `2H,4H-` (戻り値の位置は '-' を指す)。
    pub fn indicated_h(&self, p: usize, end: usize) -> Option<(Vec<Locant>, usize)> {
        let (v, q) = self.h_list(p, end)?;
        if self.byte(q) == Some(b'-') {
            Some((v, q))
        } else {
            None
        }
    }

    fn h_list(&self, p: usize, end: usize) -> Option<(Vec<Locant>, usize)> {
        let mut v = vec![];
        let mut q = p;
        loop {
            let (l, q1) = self.locant(q, end)?;
            if !l.text.as_bytes()[0].is_ascii_digit() || self.byte(q1) != Some(b'H') {
                return None;
            }
            v.push(l);
            q = q1 + 1;
            if self.byte(q) == Some(b',') {
                q += 1;
            } else {
                return Some((v, q));
            }
        }
    }

    /// 付加水素 `1H,3H` (括弧の中身全体)。
    pub fn added_h(&self, s: usize, e: usize) -> Option<Vec<Locant>> {
        let (mut v, q) = self.h_list(s, e)?;
        if q == e {
            for l in &mut v {
                if self.byte(l.span.end) == Some(b'H') {
                    l.span.end += 1;
                }
            }
            Some(v)
        } else {
            None
        }
    }

    /// `[2.2.1]` の数字 (p は '[')。戻り値の位置は ']' の次。
    /// von Baeyer 記述子 `[8.7.0.0^{3,8}.0^{12,16}]` (上付きは `03,8` と平らに書かれることも多い)。
    /// 副橋 `rings - 2` 個を持つ読みを、原子数の合計が `n` になるものに限って返す。
    pub fn vb_descriptor(&self, p: usize, end: usize, rings: usize) -> Vec<VbDesc> {
        let mut out = Vec::new();
        if self.byte(p) != Some(b'[') {
            return out;
        }
        let Some(close) = self.match_bracket(p, end) else { return out };
        const MARK: &str = "^{}()~<>*";
        let inner: String = self.s[p + 1..close].chars().filter(|c| !MARK.contains(*c)).collect();
        let items: Vec<&str> = inner.split('.').collect();
        // 上付きの印の位置 (`1^{3,95}`)。印があれば橋の長さとの境は決まっている
        let marks: Vec<Option<usize>> = self.s[p + 1..close].split('.').map(|x| x.find(|c| MARK.contains(c)).filter(|&k| k > 0)).collect();
        if items.len() != rings + 1 {
            return out;
        }
        let main: Option<Vec<u32>> = items[..3].iter().map(|x| x.parse().ok()).collect();
        let Some(main) = main else { return out };
        // 副橋ごとの読み (長さ, x, y)
        let mut alts: Vec<Vec<[u32; 3]>> = Vec::new();
        for (it, mark) in items[3..].iter().zip(&marks[3..]) {
            let mut v = Vec::new();
            let Some((pre, y)) = it.split_once(',') else { return out };
            let Ok(y) = y.parse::<u32>() else { return out };
            for k in 1..pre.len() {
                if mark.is_some_and(|m| m < pre.len() && m != k) {
                    continue;
                }
                let (l, x) = pre.split_at(k);
                if (l.len() > 1 && l.starts_with('0')) || x.starts_with('0') {
                    continue;
                }
                if let (Ok(l), Ok(x)) = (l.parse::<u32>(), x.parse::<u32>()) {
                    v.push([l, x, y]);
                }
            }
            if v.is_empty() {
                return out;
            }
            alts.push(v);
        }
        // 印のない上付きの読みの組が多すぎる
        if alts.iter().map(|v| v.len() as f64).product::<f64>() > 1e6 {
            return out;
        }
        let mut idx = vec![0usize; alts.len()];
        loop {
            let sec: Vec<[u32; 3]> = idx.iter().enumerate().map(|(i, &k)| alts[i][k]).collect();
            let n = main.iter().sum::<u32>() + sec.iter().map(|s| s[0]).sum::<u32>() + 2;
            if sec.iter().all(|s| s[1] >= 1 && s[2] >= 1 && s[1] <= n && s[2] <= n && s[1] != s[2]) {
                out.push(([main[0], main[1], main[2]], sec, n, close + 1));
            }
            let mut w = 0;
            loop {
                if w == idx.len() {
                    return out;
                }
                idx[w] += 1;
                if idx[w] < alts[w].len() {
                    break;
                }
                idx[w] = 0;
                w += 1;
            }
        }
    }

        /// 単環だけのポリスピロ `dispiro[4.2.4^8.2^5]` (上付きは `48`, `4~8~` とも書かれる)。
    /// 項ごとに (原子数, 戻るスピロ原子) を読み、スピロ原子がちょうど `k` 個になる読みを
    /// (項, 原子数の合計, ']' の次) で返す。
    pub fn polyspiro_descriptor(&self, p: usize, end: usize, k: u32) -> Vec<PolySpiroDesc> {
        let mut out = Vec::new();
        if self.byte(p) != Some(b'[') {
            return out;
        }
        let Some(close) = self.match_bracket(p, end) else { return out };
        let mut alts: Vec<Vec<(u32, Option<u32>)>> = Vec::new();
        for raw in self.s[p + 1..close].split('.') {
            let mut v = Vec::new();
            if let Some(m) = raw.find(['^', '~', '{', '(']) {
                let sup: String = raw[m..].chars().filter(|c| c.is_ascii_digit()).collect();
                match (raw[..m].parse::<u32>(), sup.parse::<u32>()) {
                    (Ok(l), Ok(x)) => v.push((l, Some(x))),
                    _ => return out,
                }
            } else {
                if raw.is_empty() || !raw.bytes().all(|b| b.is_ascii_digit()) {
                    return out;
                }
                if let Ok(l) = raw.parse::<u32>() {
                    v.push((l, None));
                }
                for s in 1..raw.len() {
                    let (l, x) = raw.split_at(s);
                    if (l.len() > 1 && l.starts_with('0')) || x.starts_with('0') {
                        continue;
                    }
                    if let (Ok(l), Ok(x)) = (l.parse::<u32>(), x.parse::<u32>()) {
                        v.push((l, Some(x)));
                    }
                }
            }
            alts.push(v);
        }
        if alts.iter().any(|a| a.is_empty()) || alts.len() < 2 * k as usize || alts.len() > 2 * k as usize + 1 {
            return out;
        }
        let mut idx = vec![0usize; alts.len()];
        loop {
            let items: Vec<(u32, Option<u32>)> = idx.iter().enumerate().map(|(i, &j)| alts[i][j]).collect();
            if let Some(n) = polyspiro_check(&items, k) {
                out.push((items, n, close + 1));
            }
            let mut w = 0;
            loop {
                if w == idx.len() {
                    return out;
                }
                idx[w] += 1;
                if idx[w] < alts[w].len() {
                    break;
                }
                idx[w] = 0;
                w += 1;
            }
        }
    }

    pub fn bracket_numbers(&self, p: usize, end: usize) -> Option<(Vec<u32>, usize)> {
        if self.byte(p) != Some(b'[') {
            return None;
        }
        let close = self.match_bracket(p, end)?;
        let inner = &self.s[p + 1..close];
        let nums: Option<Vec<u32>> = inner.split('.').map(|x| x.parse().ok()).collect();
        Some((nums?, close + 1))
    }
}

/// ポリスピロの読み (項, 原子数, ']' の次)。
pub type PolySpiroDesc = (Vec<(u32, Option<u32>)>, u32, usize);

/// ポリスピロの項を順にたどる: 原子を番号順に置き、上付きのない項の後には新しいスピロ原子、
/// 上付きの項の後はその番号のスピロ原子へ戻る。結合 (番号の組) と原子数を返す。
pub fn polyspiro_bonds(items: &[(u32, Option<u32>)], k: u32) -> Option<(Vec<(u32, u32)>, u32)> {
    let mut bonds: Vec<(u32, u32)> = Vec::new();
    let mut spiros: Vec<u32> = Vec::new();
    let mut next = 1u32;
    let mut cur: Option<u32> = None;
    let link = |bonds: &mut Vec<(u32, u32)>, a: u32, b: u32| -> bool {
        if a == b || bonds.iter().any(|&(x, y)| (x, y) == (a, b) || (x, y) == (b, a)) {
            return false;
        }
        bonds.push((a, b));
        true
    };
    for (i, &(l, sup)) in items.iter().enumerate() {
        for _ in 0..l {
            if let Some(c) = cur {
                link(&mut bonds, c, next);
            }
            cur = Some(next);
            next += 1;
        }
        let c = cur?;
        match sup {
            Some(x) => {
                if !spiros.contains(&x) || !link(&mut bonds, c, x) {
                    return None;
                }
                cur = Some(x);
            }
            None if i + 1 == items.len() => {
                // monospiro 形の最後の項: 最後のスピロ原子へ戻る
                let s = *spiros.last()?;
                if !link(&mut bonds, c, s) {
                    return None;
                }
            }
            None => {
                if spiros.len() as u32 == k {
                    return None;
                }
                link(&mut bonds, c, next);
                spiros.push(next);
                cur = Some(next);
                next += 1;
            }
        }
    }
    if spiros.len() as u32 != k || (items.last()?.1.is_none() && k > 1) {
        return None;
    }
    // 端の環を閉じる (1 と最初のスピロ原子)
    if !link(&mut bonds, 1, spiros[0]) {
        return None;
    }
    // 各スピロ原子は 4 本、その他は 2 本
    let n = next - 1;
    for a in 1..=n {
        let d = bonds.iter().filter(|&&(x, y)| x == a || y == a).count();
        if d != if spiros.contains(&a) { 4 } else { 2 } {
            return None;
        }
    }
    Some((bonds, n))
}

fn polyspiro_check(items: &[(u32, Option<u32>)], k: u32) -> Option<u32> {
    polyspiro_bonds(items, k).map(|(_, n)| n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn locants() {
        let lx = Lexer::new("4a,8a-dihydro");
        let (v, q) = lx.locant_list(0, 13).unwrap();
        assert_eq!(v.iter().map(|l| l.text.as_str()).collect::<Vec<_>>(), ["4a", "8a"]);
        assert_eq!(q, 5);
        let lx = Lexer::new("N,N'-dimethyl");
        let (v, _) = lx.locant_list(0, 13).unwrap();
        assert_eq!(v.iter().map(|l| l.text.as_str()).collect::<Vec<_>>(), ["N", "N'"]);
        // dispiro[4.2.4^8.2^5]: 上付きを平らに書いた `48`, `25` も同じ読みになる
        let lx = Lexer::new("[4.2.48.25]");
        let d = lx.polyspiro_descriptor(0, 11, 2);
        assert_eq!(d.len(), 1);
        assert_eq!(d[0].0, vec![(4, None), (2, None), (4, Some(8)), (2, Some(5))]);
        assert_eq!(d[0].1, 14);
        let lx = Lexer::new("2H,4H-pyran");
        assert_eq!(lx.indicated_h(0, 11).unwrap().0.len(), 2);
    }
}
