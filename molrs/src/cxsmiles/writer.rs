//! CXSMILES の書き出し ([`std::fmt::Display`])。

use std::fmt::{Display, Formatter, Result, Write};

use super::*;

impl Display for CxSmiles {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        let ext = self.ext.features();
        write_line(f, &self.smiles, &ext, self.name.as_deref())
    }
}

impl Display for CxSmarts {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        let mut ext = self.ext.features();
        let groups = self.r_groups.iter().map(|g| r_group(&g.label, &g.members));
        if !self.r_groups.is_empty() {
            ext.push(format!("RG:{}", join(groups, ",")));
        }
        write_line(f, &self.smarts, &ext, self.name.as_deref())
    }
}

/// `_R1={...},{...}`
fn r_group<T: Display>(label: &str, members: &[T]) -> String {
    let members = members.iter().map(|m| format!("{{{m}}}"));
    format!("{label}={}", join(members, ","))
}

fn write_line(f: &mut Formatter, skeleton: &str, ext: &[String], name: Option<&str>) -> Result {
    f.write_str(skeleton)?;
    if !ext.is_empty() {
        write!(f, " |{}|", ext.join(","))?;
    }
    match name {
        Some(name) => write!(f, " {name}"),
        None => Ok(()),
    }
}

/// 両端の `|` を除いた拡張部。
impl Display for CxExtension {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str(&self.features().join(","))
    }
}

/// ラベル欄 (`$...$`) で英数字のほかにエスケープしない文字 (仕様書の一覧)。
const LABEL: &str = "><\"!@#%()[]./\\?-+*^_~=,: ";
/// Sgroup と atomProp の欄で英数字のほかにエスケープしない文字 (仕様書の一覧)。
const FIELD: &str = "><\"!@#$%()[]./\\?-+*^_~= ";
/// atomProp のキー。仕様書では `.` もそのまま書くが、値との区切りと見分けがつかない
/// ので、これだけはエスケープする (読み手はどの文字の `&#n;` も解除する)。
const PROP_KEY: &str = "><\"!@#$%()[]/\\?-+*^_~= ";

fn escape(s: &str, plain: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        if c.is_ascii_alphanumeric() || plain.contains(c) {
            out.push(c);
        } else {
            let _ = write!(out, "&#{};", c as u32);
        }
    }
    out
}

fn join<T: Display>(items: impl IntoIterator<Item = T>, sep: &str) -> String {
    let v: Vec<String> = items.into_iter().map(|x| x.to_string()).collect();
    v.join(sep)
}

fn coord(v: f64) -> String {
    if v == 0.0 {
        String::new()
    } else {
        v.to_string()
    }
}

impl CxExtension {
    fn features(&self) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        let mut list = |key: &str, items: Vec<String>| {
            if !items.is_empty() {
                out.push(format!("{key}{}", items.join(",")));
            }
        };
        let labels = |v: &[String]| join(v.iter().map(|s| escape(s, LABEL)), ";");

        if !self.coords.is_empty() {
            let c = join(self.coords.iter().map(|c| join(c.map(coord), ",")), ";");
            list("", vec![format!("({c})")]);
        }
        if !self.atom_labels.is_empty() {
            list("", vec![format!("${}$", labels(&self.atom_labels))]);
        }
        if !self.atom_values.is_empty() {
            list("", vec![format!("$_AV:{}$", labels(&self.atom_values))]);
        }
        if !self.atom_props.is_empty() {
            let props = self.atom_props.iter().map(|p| {
                let key = escape(&p.key, PROP_KEY);
                format!("{}.{key}.{}", p.atom, escape(&p.value, FIELD))
            });
            list("atomProp:", vec![join(props, ":")]);
        }
        for r in &self.radicals {
            list(&format!("^{}:", r.kind), strings(&r.atoms));
        }
        list("LP:", strings(&self.bonded_lone_pairs));
        let lp = self.lone_pairs.iter().map(|(a, n)| format!("{a}:{n}"));
        list("lp:", lp.collect());
        let ab = |v: &[AtomBond]| v.iter().map(|x| format!("{}.{}", x.atom, x.bond)).collect();
        list("C:", ab(&self.coordinate_bonds));
        list("H:", ab(&self.hydrogen_bonds));
        match &self.relative_stereo {
            None => {}
            Some(RelativeStereo::Molecule) => list("", vec!["r".into()]),
            Some(RelativeStereo::Fragments(v)) => list("r:", strings(v)),
        }
        for g in &self.stereo_groups {
            let key = match g.kind {
                StereoGroupKind::Absolute => "a:".to_string(),
                StereoGroupKind::Or(n) => format!("o{n}:"),
                StereoGroupKind::And(n) => format!("&{n}:"),
            };
            list(&key, strings(&g.atoms));
        }
        // 元の並びを保つため、同じ種類が続く範囲ごとにまとめる
        for run in self.drawn_bonds.chunk_by(|a, b| a.kind == b.kind) {
            let key = match run[0].kind {
                DrawnBondKind::Wavy => "w:",
                DrawnBondKind::Up => "wU:",
                DrawnBondKind::Down => "wD:",
            };
            let item = |d: &DrawnBond| match d.bond {
                Some(b) => format!("{}.{b}", d.atom),
                None => d.atom.to_string(),
            };
            list(key, run.iter().map(item).collect());
        }
        for r in &self.ring_double_bonds {
            let key = match r.stereo {
                RingBondStereo::Cis => "c:",
                RingBondStereo::Trans => "t:",
                RingBondStereo::Unspecified => "ctu:",
            };
            list(key, strings(&r.bonds));
        }
        list(
            "f:",
            self.fragment_groups.iter().map(|g| join(g, ".")).collect(),
        );
        let indexed = |(i, v): (&usize, &Vec<usize>)| format!("{i}:{}", join(v, "."));
        for g in &self.sgroups {
            list("", vec![g.to_string()]);
        }
        let hierarchy = self.sgroup_hierarchy.iter().map(|(p, c)| indexed((p, c)));
        list("SgH:", hierarchy.collect());
        let m = self
            .multicenters
            .iter()
            .map(|m| indexed((&m.atom, &m.endpoints)));
        list("m:", m.collect());
        let ln = self.link_nodes.iter().map(|l| {
            let outer = l.outer.map_or(String::new(), |(a, b)| format!(".{a}.{b}"));
            format!("{}:{}.{}{outer}", l.atom, l.min, l.max)
        });
        list("LN:", ln.collect());
        let rg = self.r_groups.iter().map(|r| r_group(&r.label, &r.members));
        list("RG:", rg.collect());
        if !self.r_logic.is_empty() {
            let items = self.r_logic.iter().map(|l| {
                let h = if l.rest_h { "H" } else { "" };
                format!("{}:{};{h};{}", l.label, l.then, l.range)
            });
            list("", vec![format!("LOG={{{}}}", join(items, "."))]);
        }
        let lo = self.ligand_orders.iter().map(|(c, l)| indexed((c, l)));
        list("LO:", lo.collect());
        for p in &self.local_parities {
            list(if p.even { "@@:" } else { "@:" }, strings(&p.atoms));
        }
        for run in self.bicyclo_stereo.chunk_by(|a, b| a.side == b.side) {
            let key = match run[0].side {
                BicycloSide::HigherBridge => "THB:",
                BicycloSide::LowerBridge => "TLB:",
                BicycloSide::EitherBridge => "TEB:",
            };
            let item = |b: &BicycloStereo| {
                let [p, q] = &b.bridges;
                format!("{}:{}:{}:{}", b.ligand, b.atom, join(p, "."), join(q, "."))
            };
            list(key, run.iter().map(item).collect());
        }
        let counts = |v: &[(usize, QueryCount)]| {
            let item = |(a, c): &(usize, QueryCount)| match c {
                QueryCount::AsDrawn => format!("{a}:*"),
                QueryCount::Exactly(n) => format!("{a}:{n}"),
            };
            v.iter().map(item).collect()
        };
        list("rb:", counts(&self.ring_bond_counts));
        list("s:", counts(&self.substitution_counts));
        list("u:", strings(&self.unsaturated_atoms));
        for (kind, atoms) in &self.legacy_attachment_points {
            list(&format!("AP_{kind}:"), strings(atoms));
        }
        for u in &self.unknown {
            list("", vec![u.clone()]);
        }
        out
    }
}

fn strings(v: &[usize]) -> Vec<String> {
    v.iter().map(usize::to_string).collect()
}

impl Display for Sgroup {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        match self {
            Sgroup::Polymer(g) => write!(
                f,
                "Sg:{}:{}:{}:{}:{}:{}:{}",
                g.kind.keyword(),
                join(&g.atoms, ","),
                escape(&g.subscript, FIELD),
                escape(&g.superscript, FIELD),
                join(&g.head_bonds, ","),
                join(&g.tail_bonds, ","),
                brackets(&g.brackets),
            ),
            Sgroup::Data(g) => write!(
                f,
                "SgD:{}:{}:{}:{}:{}:{}:{}",
                join(&g.atoms, ","),
                escape(&g.name, FIELD),
                escape(&g.data, FIELD),
                escape(&g.query_op, FIELD),
                escape(&g.unit, FIELD),
                escape(&g.tag, FIELD),
                g.coords
                    .as_ref()
                    .map_or(String::new(), |s| format!("({s})")),
            ),
        }
    }
}

fn brackets(v: &[Bracket]) -> String {
    if v.is_empty() {
        return String::new();
    }
    let one = |b: &Bracket| {
        let double = if b.double { 'd' } else { 's' };
        let style = match b.style {
            BracketStyle::Braces => 'b',
            BracketStyle::Chevrons => 'c',
            BracketStyle::Round => 'r',
            BracketStyle::Square => 's',
        };
        let xy = join(b.corners.iter().flatten().map(|&v| coord(v)), ",");
        format!("{double},{style},{xy},")
    };
    format!("({})", join(v.iter().map(one), ";"))
}
