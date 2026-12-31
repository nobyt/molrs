//! CIP の規則 3〜5: 枝の違いが立体だけのときの順位付け。
//!
//! 規則 1a と 2 ([`Cip::rank_neighbors`]) で同順位の枝を、枝の中の二重結合 (規則 3)・
//! 立体中心の有無 (4a)・like/unlike の組 (4b)・r/s (4c)・R/S (5) の順で比べる。規則 5 で
//! 初めて決まる中心が擬似不斉で、記述子は小文字になる (トロピンの 3 位 `(1R,3r,5S)`)。
//!
//! 中心を根とする有向グラフを木として作り、枝の中の立体中心には、その木の中での順位による
//! 補助の記述子を付ける。`(1r,4r)-4-メチルシクロヘキサノール` では、4 位の補助の記述子が
//! 一方の枝で R、他方で S になる。

use std::cell::{Cell, RefCell};
use std::cmp::Ordering;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::rc::Rc;

use super::cip::{Cip, UNIT};

/// 木の節の数の上限 (縮合環では枝分かれが急に増える)。
const MAX_TREE: usize = 30_000;
/// 節どうしの比較の回数の上限。
const MAX_STEPS: usize = 1_200_000;

/// 立体中心の向き: SMILES に書いた隣の順 (None は H か孤立電子対) と、`@@` かどうか。
#[derive(Debug, Clone)]
pub struct Hand {
    pub order: Vec<Option<usize>>,
    pub cw: bool,
}

/// 規則 1a と 2 では端の順位が決まらない二重結合の形: 両端の原子と、それぞれの隣
/// (None は H)。`same`: 両端の 1 番目の隣が同じ側にある。
#[derive(Debug, Clone)]
pub struct Plane {
    pub ends: [(usize, Vec<Option<usize>>); 2],
    pub same: bool,
}

/// 順位の並び (上位から) と向きから R/S を決める。
pub fn label_of(hand: &Hand, ranked: &[Option<usize>]) -> Option<char> {
    let at: Vec<usize> = ranked.iter().map(|w| hand.order.iter().position(|o| o == w)).collect::<Option<_>>()?;
    let mut odd = false;
    for i in 0..at.len() {
        for j in i + 1..at.len() {
            odd ^= at[i] > at[j];
        }
    }
    Some(if hand.cw ^ odd { 'R' } else { 'S' })
}

struct Node {
    atom: usize,
    dup: bool,
    z: u32,
    mass: u32,
    parent: usize,
    children: Vec<usize>,
    /// 補助の記述子 (R S r s)
    label: Option<char>,
    /// 親との二重結合の E/Z
    ez: Option<char>,
    /// 親との二重結合が [`Plane`] で、E/Z はこの木の中の順位で決める
    open: bool,
    /// この節か子孫にあるもの: 同位体・E/Z・補助の記述子
    below: [bool; 3],
}

const NONE: usize = usize::MAX;

/// 規則 (この順に適用する)
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Rule {
    Number,
    Mass,
    DoubleBond,
    Chiral,
    Like,
    Pseudo,
    RoverS,
}

const RULES: [Rule; 7] = [Rule::Number, Rule::Mass, Rule::DoubleBond, Rule::Chiral, Rule::Like, Rule::Pseudo, Rule::RoverS];

/// 枝: (先頭の節, 来た側の節)
type Branch = (usize, usize);

/// 整数の鍵のための軽いハッシュ。
#[derive(Default)]
struct Mix(u64);

impl Hasher for Mix {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(u64::from(b));
        }
    }
    fn write_u64(&mut self, x: u64) {
        let h = (self.0.rotate_left(5) ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = h ^ h >> 32;
    }
}

/// 結果と、それを求めた時刻 ([`Tree::fresh`])
type Memo<T> = RefCell<HashMap<u64, (u32, T), BuildHasherDefault<Mix>>>;

struct Tree {
    nodes: Vec<Node>,
    /// 枝どうしの比較の結果
    memo: Memo<Ordering>,
    /// 枝の先頭の節の先の枝を、順位の順に並べたもの
    order: Memo<Rc<[Branch]>>,
    /// 枝の [`Tree::like_lists`]
    likes: Memo<Rc<Vec<Vec<u8>>>>,
    /// E/Z か補助の記述子を付けるごとに進む時計
    clock: u32,
    /// 節ごとの、その節か子孫に最後に付けた時刻: E/Z と、E/Z か補助の記述子
    touched: Vec<[u32; 2]>,
    steps: Cell<usize>,
}

impl Tree {
    fn build(cip: &Cip, center: usize, ez: &HashMap<(usize, usize), char>, planes: &HashMap<(usize, usize), Plane>) -> Option<Tree> {
        let new = |atom, dup, z, mass, parent| Node { atom, dup, z, mass, parent, children: vec![], label: None, ez: None, open: false, below: [false; 3] };
        let mut nodes = vec![new(center, false, cip.z(center), cip.mass(center), NONE)];
        let mut i = 0;
        while i < nodes.len() {
            if nodes[i].dup {
                i += 1;
                continue;
            }
            if nodes.len() > MAX_TREE {
                return None;
            }
            let atom = nodes[i].atom;
            let parent = nodes.get(nodes[i].parent).map(|p| p.atom);
            let mut path = vec![];
            let mut p = i;
            while p != NONE {
                path.push(nodes[p].atom);
                p = nodes[p].parent;
            }
            for &(m, o) in cip.neighbors(atom) {
                let extra = if cip.no_dup(atom, m) { 0 } else { o.saturating_sub(1) };
                let copies = usize::from(extra) + usize::from(Some(m) != parent);
                for k in 0..copies {
                    let copy = k > 0 || Some(m) == parent;
                    let dup = path.contains(&m) || copy;
                    let (z, mass) = if copy { cip.copy_of(atom, m) } else { (cip.z(m), cip.mass(m)) };
                    let mut n = new(m, dup, z, mass, i);
                    if !dup && o == 2 {
                        n.ez = ez.get(&(atom.min(m), atom.max(m))).copied();
                        n.open = planes.contains_key(&(atom.min(m), atom.max(m)));
                    }
                    nodes.push(n);
                    let id = nodes.len() - 1;
                    nodes[i].children.push(id);
                }
            }
            for _ in 0..cip.hydrogens(atom) {
                nodes.push(new(NONE, true, UNIT, 0, i));
                let id = nodes.len() - 1;
                nodes[i].children.push(id);
            }
            i += 1;
        }
        for i in (1..nodes.len()).rev() {
            nodes[i].below[0] |= nodes[i].mass > 0;
            nodes[i].below[1] |= nodes[i].ez.is_some();
            let (b, p) = (nodes[i].below, nodes[i].parent);
            for (k, &bk) in b.iter().enumerate() {
                nodes[p].below[k] |= bk;
            }
        }
        let touched = vec![[0; 2]; nodes.len()];
        Some(Tree { nodes, memo: RefCell::default(), order: RefCell::default(), likes: RefCell::default(), clock: 0, touched, steps: Cell::new(0) })
    }

    /// 補助の記述子を消して、別の向きで調べ直せるようにする。
    fn reset(&mut self) {
        let open = self.nodes.iter().any(|n| n.open);
        for n in &mut self.nodes {
            n.label = None;
            n.below[2] = false;
            if n.open {
                n.ez = None;
            }
            if open {
                n.below[1] = n.ez.is_some();
            }
        }
        if open {
            for i in (1..self.nodes.len()).rev() {
                let p = self.nodes[i].parent;
                self.nodes[p].below[1] |= self.nodes[i].below[1];
            }
        }
        // すべての節の記述子が消えたので、規則 3 (E/Z を付け直すとき) か 4a からの結果は使えない
        self.clock += 1;
        for t in &mut self.touched {
            *t = [if open { self.clock } else { t[0] }, self.clock];
        }
        self.steps.set(0);
    }

    /// 節 `n` に補助の記述子を付ける。
    fn set_label(&mut self, n: usize, label: char) {
        self.nodes[n].label = Some(label);
        let mut p = n;
        while p != NONE && !self.nodes[p].below[2] {
            self.nodes[p].below[2] = true;
            p = self.nodes[p].parent;
        }
        self.touch(n, 1);
    }

    /// 節 `n` に付けた E/Z (`from` = 0) か補助の記述子 (1) を、祖先に記す。
    fn touch(&mut self, n: usize, from: usize) {
        self.clock += 1;
        let mut p = n;
        while p != NONE {
            self.touched[p][from..].fill(self.clock);
            p = self.nodes[p].parent;
        }
    }

    /// 時刻 `at` の結果が、枝 `b` について今も正しいか。根から遠ざかる枝は子孫だけに、
    /// 根の側へ向かう枝は木全体によるものとする。
    fn fresh(&self, at: u32, b: Branch, rule: Rule) -> bool {
        let k = match rule {
            Rule::Number | Rule::Mass => return true,
            Rule::DoubleBond => 0,
            _ => 1,
        };
        self.touched[if self.nodes[b.0].parent == b.1 { b.0 } else { 0 }][k] <= at
    }

    /// 枝の番号。
    fn id(&self, (n, from): Branch) -> u64 {
        if self.nodes[n].parent == from { 2 * n as u64 } else { 2 * from as u64 + 1 }
    }

    /// 節 `n` と親の二重結合に E/Z を付ける。
    fn set_ez(&mut self, n: usize, ez: char) {
        self.nodes[n].ez = Some(ez);
        let mut p = n;
        while p != NONE && !self.nodes[p].below[1] {
            self.nodes[p].below[1] = true;
            p = self.nodes[p].parent;
        }
        self.touch(n, 0);
    }

    /// 節 `n` と親の二重結合の、この木の中での E/Z。
    fn geometry(&self, n: usize, plane: &Plane) -> Option<char> {
        let mut same = plane.same;
        for (atom, order) in &plane.ends {
            let node = if *atom == self.nodes[n].atom { n } else { self.nodes[n].parent };
            if order.len() > 1 {
                same ^= self.rank(node, order)?.0[0] != order[0];
            }
        }
        Some(if same { 'Z' } else { 'E' })
    }

    /// 枝の中に、規則 `rule` で比べるものが何もないか (根の側へ向かう枝は、木全体で見る)。
    fn nothing(&self, (n, from): Branch, rule: Rule) -> bool {
        let k = match rule {
            Rule::Number => return false,
            Rule::Mass => 0,
            Rule::DoubleBond => 1,
            _ => 2,
        };
        // 来た側との二重結合は、根の側へ向かうとき `from` が持つ (木全体に含まれる)
        !self.nodes[if self.nodes[n].parent == from { n } else { 0 }].below[k]
    }

    /// 枝の先頭の節から先の枝。
    fn next(&self, (n, from): Branch) -> Vec<Branch> {
        let node = &self.nodes[n];
        let up = (node.parent != NONE).then_some(node.parent);
        node.children.iter().copied().chain(up).filter(|&x| x != from).map(|x| (x, n)).collect()
    }

    /// 枝の先頭の節の、規則ごとの値。
    fn key(&self, (n, from): Branch, rule: Rule) -> u32 {
        let node = &self.nodes[n];
        match rule {
            Rule::Number => node.z,
            Rule::Mass => node.mass,
            // 来た側との二重結合
            Rule::DoubleBond => {
                let ez = if from == node.parent { node.ez } else { self.nodes[from].ez };
                ez.map_or(0, |c| if c == 'Z' { 2 } else { 1 })
            }
            Rule::Chiral => node.label.map_or(0, |c| if c.is_ascii_uppercase() { 2 } else { 1 }),
            Rule::Pseudo => node.label.map_or(0, |c| match c {
                'r' => 2,
                's' => 1,
                _ => 0,
            }),
            Rule::RoverS => node.label.map_or(0, |c| match c {
                'R' => 2,
                'S' => 1,
                _ => 0,
            }),
            Rule::Like => 0,
        }
    }

    /// `rule` までの規則をすべて使った比較 (Greater: x が上位)。
    fn compare(&self, x: Branch, y: Branch, upto: Rule) -> Ordering {
        RULES.iter().take_while(|&&r| r <= upto).map(|&r| self.compare_by(x, y, r)).find(|o| o.is_ne()).unwrap_or(Ordering::Equal)
    }

    fn sorted(&self, mut v: Vec<Branch>, upto: Rule) -> Vec<Branch> {
        v.sort_by(|&a, &b| self.compare(b, a, upto));
        v
    }

    /// 枝の先頭の節から先の枝を、順位の順に並べたもの。
    fn ranked(&self, b: Branch, upto: Rule) -> Rc<[Branch]> {
        let k = self.id(b) << 3 | upto as u64;
        if let Some((at, v)) = self.order.borrow().get(&k) {
            if self.fresh(*at, b, upto) {
                return v.clone();
            }
        }
        let v: Rc<[Branch]> = self.sorted(self.next(b), upto).into();
        if self.steps.get() <= MAX_STEPS {
            self.order.borrow_mut().insert(k, (self.clock, v.clone()));
        }
        v
    }

    /// 1 つの規則だけによる比較。球ごとに、上位の親から順に並べて比べる。
    fn compare_by(&self, x: Branch, y: Branch, rule: Rule) -> Ordering {
        if x == y || self.nothing(x, rule) && self.nothing(y, rule) {
            return Ordering::Equal;
        }
        let (i, j) = (self.id(x), self.id(y));
        let k = |i: u64, j: u64| i << 32 | j << 3 | rule as u64;
        if let Some(&(at, o)) = self.memo.borrow().get(&k(i, j)) {
            if self.fresh(at, x, rule) && self.fresh(at, y, rule) {
                return o;
            }
        }
        let o = if rule == Rule::Like { self.compare_like(x, y) } else { self.compare_keys(x, y, rule) };
        // 上限で打ち切った結果は残さない
        if self.steps.get() <= MAX_STEPS {
            let mut memo = self.memo.borrow_mut();
            memo.insert(k(i, j), (self.clock, o));
            memo.insert(k(j, i), (self.clock, o.reverse()));
        }
        o
    }

    fn compare_keys(&self, x: Branch, y: Branch, rule: Rule) -> Ordering {
        let (mut lx, mut ly) = (vec![x], vec![y]);
        let head = self.key(x, rule).cmp(&self.key(y, rule));
        if head.is_ne() {
            return head;
        }
        while !(lx.is_empty() && ly.is_empty()) {
            self.steps.set(self.steps.get() + lx.len() + ly.len());
            if self.steps.get() > MAX_STEPS {
                return Ordering::Equal;
            }
            let (mut nx, mut ny) = (vec![], vec![]);
            for i in 0..lx.len().max(ly.len()) {
                let expand = |l: &[Branch]| l.get(i).map(|&b| self.ranked(b, rule));
                let (gx, gy) = (expand(&lx), expand(&ly));
                let (gx, gy) = (gx.as_deref().unwrap_or_default(), gy.as_deref().unwrap_or_default());
                for j in 0..gx.len().max(gy.len()) {
                    let k = |g: &[Branch]| g.get(j).map_or(0, |&b| self.key(b, rule));
                    let o = k(gx).cmp(&k(gy));
                    if o.is_ne() {
                        return o;
                    }
                }
                nx.extend(gx);
                ny.extend(gy);
            }
            (lx, ly) = (nx, ny);
        }
        Ordering::Equal
    }

    /// 規則 4b: 最上位の記述子を基準に、like の組が先に現れるほうが上位。
    fn compare_like(&self, x: Branch, y: Branch) -> Ordering {
        let lists = |b: Branch| {
            let k = self.id(b);
            if let Some((at, v)) = self.likes.borrow().get(&k) {
                if self.fresh(*at, b, Rule::Like) {
                    return v.clone();
                }
            }
            let v = Rc::new(self.like_lists(b));
            if self.steps.get() <= MAX_STEPS {
                self.likes.borrow_mut().insert(k, (self.clock, v.clone()));
            }
            v
        };
        lists(x).cmp(&lists(y))
    }

    /// 枝の中の R/S を順位の順に並べ、基準と同じなら 1、違えば 0 とした列。基準の候補が
    /// 2 つ (同順位の R と S) あれば、それぞれの列を大きい順に返す。
    fn like_lists(&self, x: Branch) -> Vec<Vec<u8>> {
        // 球ごとの、同順位の組の列
        let mut groups: Vec<Vec<char>> = vec![];
        let mut level: Vec<Vec<Branch>> = vec![vec![x]];
        while !level.is_empty() {
            let mut next: Vec<Vec<Branch>> = vec![];
            for g in &level {
                groups.push(g.iter().filter_map(|b| self.nodes[b.0].label).filter(char::is_ascii_uppercase).collect());
                self.steps.set(self.steps.get() + g.len());
                if self.steps.get() > MAX_STEPS {
                    return vec![];
                }
                // 同順位の親の子は、合わせて並べる
                let kids = self.sorted(g.iter().flat_map(|&b| self.next(b)).collect(), Rule::Chiral);
                for b in kids {
                    match next.last_mut() {
                        Some(last) if !last.is_empty() && self.compare(last[0], b, Rule::Chiral).is_eq() && g.iter().any(|p| p.0 == last[0].1) => last.push(b),
                        _ => next.push(vec![b]),
                    }
                }
            }
            level = next;
        }
        groups.retain(|g| !g.is_empty());
        let Some(first) = groups.first() else { return vec![] };
        let r = first.iter().filter(|&&c| c == 'R').count();
        let refs: &[char] = match (2 * r).cmp(&first.len()) {
            Ordering::Greater => &['R'],
            Ordering::Less => &['S'],
            Ordering::Equal => &['R', 'S'],
        };
        let mut out: Vec<Vec<u8>> = refs
            .iter()
            .map(|&c| {
                groups
                    .iter()
                    .flat_map(|g| {
                        let like = g.iter().filter(|&&x| x == c).count();
                        (0..g.len()).map(move |i| u8::from(i < like))
                    })
                    .collect()
            })
            .collect();
        out.sort_unstable_by(|a, b| b.cmp(a));
        out
    }

    /// 節 `n` の隣 `order` の順位。全部が異なれば、上位からの並びと、規則 5 を使ったか。
    fn rank(&self, n: usize, order: &[Option<usize>]) -> Option<(Vec<Option<usize>>, bool)> {
        let around = self.next((n, NONE));
        let mut items: Vec<(Option<usize>, Option<Branch>)> = vec![];
        for &o in order {
            let b = around.iter().copied().find(|&(x, _)| match o {
                Some(a) => self.nodes[x].atom == a,
                None => self.nodes[x].atom == NONE,
            });
            // H のない None は孤立電子対 (最下位)
            if b.is_none() && o.is_some() {
                return None;
            }
            items.push((o, b));
        }
        let cmp = |a: &Option<Branch>, b: &Option<Branch>, upto: Rule| match (a, b) {
            (Some(a), Some(b)) => self.compare(*a, *b, upto),
            (a, b) => a.is_some().cmp(&b.is_some()),
        };
        items.sort_by(|a, b| cmp(&b.1, &a.1, Rule::RoverS));
        let ties = |upto| items.windows(2).filter(|w| cmp(&w[0].1, &w[1].1, upto).is_eq()).count();
        if ties(Rule::RoverS) > 0 || self.steps.get() > MAX_STEPS {
            return None;
        }
        // 規則 5 の順位は鏡像で逆になる。逆になる組が 2 つ (スピロ中心など) なら打ち消し合い、
        // 記述子は鏡像で変わる普通の R/S
        let pseudo = ties(Rule::Pseudo) % 2 == 1;
        Some((items.into_iter().map(|x| x.0).collect(), pseudo))
    }

    /// 根の隣が a, a, b, b (a > b) と 2 つずつ同順位のとき、その並び。
    fn equal_pairs(&self, order: &[Option<usize>]) -> Option<[usize; 4]> {
        let around = self.next((0, NONE));
        let mut v: Vec<Branch> = Vec::new();
        for o in order {
            v.push(around.iter().copied().find(|x| Some(self.nodes[x.0].atom) == *o)?);
        }
        v.sort_by(|a, b| self.compare(*b, *a, Rule::RoverS));
        let tie: Vec<bool> = v.windows(2).map(|w| self.compare(w[0], w[1], Rule::RoverS).is_eq()).collect();
        (tie == [true, false, true]).then(|| [0, 1, 2, 3].map(|i| self.nodes[v[i].0].atom))
    }
}

/// 立体中心の判定。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Centre {
    /// R S r s
    Label(char),
    /// 規則をすべて使っても同順位の枝が残る (立体中心ではない)
    Symmetric,
    /// 上限を超えたなどで決められない
    Unknown,
}

/// 1 つの成分の立体中心の判定器。向きを変えて何度も調べられるように、向きによらない
/// 部分 (有向グラフと、規則 1a〜3 の比較の結果) を中心ごとに残しておく。
pub struct Labeller<'a> {
    cip: &'a Cip<'a>,
    ez: HashMap<(usize, usize), char>,
    /// 規則 1a と 2 だけで決まる順位
    plain: RefCell<HashMap<usize, Option<Vec<Option<usize>>>>>,
    trees: RefCell<HashMap<usize, Option<Tree>>>,
    planes: HashMap<(usize, usize), Plane>,
}

impl<'a> Labeller<'a> {
    /// `ez`: 二重結合 (原子番号の小さい順の組) の E/Z。
    pub fn new(cip: &'a Cip<'a>, ez: HashMap<(usize, usize), char>) -> Labeller<'a> {
        Labeller { cip, ez, plain: RefCell::default(), trees: RefCell::default(), planes: HashMap::new() }
    }

    /// 端の順位が規則 1a と 2 で決まらない二重結合 (原子番号の小さい順の組) の形。
    /// ここにある結合の E/Z は、`ez` でなく木ごとの順位で決める。
    pub fn set_planes(&mut self, planes: HashMap<(usize, usize), Plane>) {
        for k in planes.keys() {
            self.ez.remove(k);
        }
        self.trees.borrow_mut().clear();
        self.planes = planes;
    }

    /// [`Labeller::set_planes`] をやめて、E/Z を `ez` に戻す。
    pub fn clear_planes(&mut self, ez: HashMap<(usize, usize), char>) {
        self.set_planes(HashMap::new());
        self.ez = ez;
    }

    /// 二重結合の形を裏返す。
    pub fn flip_plane(&mut self, k: (usize, usize)) {
        if let Some(p) = self.planes.get_mut(&k) {
            p.same ^= true;
        }
    }

    /// [`Labeller::set_planes`] の二重結合の E/Z。両端の順位が決まらなければ None。
    /// 規則 5 で決まるもの (seqCis・seqTrans) も Z・E とする。
    pub fn double_bond(&self, k: (usize, usize), hands: &HashMap<usize, Hand>) -> Option<char> {
        let plane = self.planes.get(&k)?;
        let mut same = plane.same;
        for (atom, order) in &plane.ends {
            if order.len() < 2 {
                continue;
            }
            let top = match self.cip.rank_neighbors(*atom, order) {
                Some(r) => r[0],
                None => {
                    let mut trees = self.trees.borrow_mut();
                    let t = trees.entry(*atom).or_insert_with(|| Tree::build(self.cip, *atom, &self.ez, &self.planes)).as_mut()?;
                    self.prepare(t, hands)?;
                    t.rank(0, order)?.0[0]
                }
            };
            same ^= top != order[0];
        }
        Some(if same { 'Z' } else { 'E' })
    }

    /// 遠い節から順に補助の記述子を付ける (木は幅優先なので番号の大きいほうが遠い)。
    fn prepare(&self, t: &mut Tree, hands: &HashMap<usize, Hand>) -> Option<()> {
        t.reset();
        for n in (1..t.nodes.len()).rev() {
            if t.nodes[n].dup {
                continue;
            }
            if t.nodes[n].open {
                let (a, b) = (t.nodes[n].atom, t.nodes[t.nodes[n].parent].atom);
                if let Some(z) = t.geometry(n, &self.planes[&(a.min(b), a.max(b))]) {
                    t.set_ez(n, z);
                }
            }
            let Some(h) = hands.get(&t.nodes[n].atom) else { continue };
            let Some((ranked, pseudo)) = t.rank(n, &h.order) else { continue };
            let label = label_of(h, &ranked)?;
            t.set_label(n, if pseudo { label.to_ascii_lowercase() } else { label });
        }
        Some(())
    }

    /// 規則 1a と 2 だけで決まる R/S (ほかの中心の向きによらない)。
    pub fn plain_label(&self, center: usize, hand: &Hand) -> Option<char> {
        let mut plain = self.plain.borrow_mut();
        let ranked = plain.entry(center).or_insert_with(|| self.cip.rank_neighbors(center, &hand.order));
        label_of(hand, ranked.as_ref()?)
    }

    /// 中心 `center` の R/S/r/s ([`Labeller::centre`])。
    pub fn label(&self, center: usize, hands: &HashMap<usize, Hand>) -> Option<char> {
        match self.centre(center, hands) {
            Centre::Label(c) => Some(c),
            _ => None,
        }
    }

    /// 中心 `center` の判定。規則 1a と 2 で決まらないとき、ほかの中心の向き `hands` と
    /// 二重結合の E/Z を使って規則 3〜5 で決める。
    pub fn centre(&self, center: usize, hands: &HashMap<usize, Hand>) -> Centre {
        let Some(hand) = hands.get(&center) else { return Centre::Unknown };
        if let Some(l) = self.plain_label(center, hand) {
            return Centre::Label(l);
        }
        let mut trees = self.trees.borrow_mut();
        let Some(t) = trees.entry(center).or_insert_with(|| Tree::build(self.cip, center, &self.ez, &self.planes)) else { return Centre::Unknown };
        if self.prepare(t, hands).is_none() {
            return Centre::Unknown;
        }
        match t.rank(0, &hand.order) {
            Some((ranked, pseudo)) => match label_of(hand, &ranked) {
                Some(c) => Centre::Label(if pseudo { c.to_ascii_lowercase() } else { c }),
                None => Centre::Unknown,
            },
            None if t.steps.get() > MAX_STEPS => Centre::Unknown,
            None => match t.equal_pairs(&hand.order).and_then(|r| self.cip.split_pairs(center, r)).and_then(|r| label_of(hand, &r)) {
                Some(c) => Centre::Label(c),
                None => Centre::Symmetric,
            },
        }
    }
}
