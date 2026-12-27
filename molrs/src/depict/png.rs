//! PNG 書き出し。
//!
//! SVG と同じ図形 ([`Drawing`]) を、白地に黒の 8 bit グレースケールで描く。
//! 図形は全て「黒い線か多角形」なので、画素ごとに輪郭までの距離から濃さを
//! 求め、重なりは濃い方を採る。外部クレートには依存しない (deflate も自前)。

use crate::graph::MoleculeGraph;

use super::glyph::{strokes, Stroke};
use super::label::{text_width, HALF_CAP};
use super::point2::Point2;
use super::style::PT_PER_INCH;
use super::svg::{draw, Drawing, Op};
use super::{Coords2D, DepictError, Style};

/// 画素数の上限 (およそ 1 億)。誤った解像度でメモリを使い切らないように。
const MAX_PIXELS: f64 = 1e8;

/// 2D 座標を PNG にする。`dpi` は解像度で、論文の線画なら 600 以上、画面用なら
/// 150–300 が目安。大きさは [`Style`] の寸法 (pt) のとおりになる。
pub fn to_png(
    g: &MoleculeGraph,
    c: &Coords2D,
    s: &Style,
    dpi: f64,
) -> Result<Vec<u8>, DepictError> {
    encode_png(&draw(g, c, s), s, dpi)
}

/// 図形を PNG にする。
pub(crate) fn encode_png(d: &Drawing, s: &Style, dpi: f64) -> Result<Vec<u8>, DepictError> {
    if !(dpi.is_finite() && dpi > 0.0) {
        return Err(DepictError::LayoutFailed(format!("invalid dpi: {dpi}")));
    }
    if !(d.width.is_finite() && d.height.is_finite() && d.width >= 0.0 && d.height >= 0.0) {
        return Err(DepictError::LayoutFailed(format!(
            "invalid drawing size: {} x {}",
            d.width, d.height
        )));
    }
    let scale = dpi / PT_PER_INCH;
    let w = (d.width * scale).ceil().max(1.0);
    let h = (d.height * scale).ceil().max(1.0);
    if !(w.is_finite() && h.is_finite()) || w * h > MAX_PIXELS {
        return Err(DepictError::LayoutFailed(format!(
            "image too large: {w} x {h} pixels at {dpi} dpi"
        )));
    }
    let mut canvas = Canvas::new(w as usize, h as usize);
    render(d, s, scale, &mut canvas);
    Ok(canvas.encode(dpi))
}

fn render(d: &Drawing, s: &Style, scale: f64, canvas: &mut Canvas) {
    for op in &d.ops {
        match op {
            Op::Line { p1, p2, width } => canvas.stroke(Stroke {
                a: *p1 * scale,
                b: *p2 * scale,
                width: width * scale,
                round: (true, true),
                clip: None,
            }),
            Op::Polygon(pts) => {
                let pts: Vec<Point2> = pts.iter().map(|&p| p * scale).collect();
                canvas.polygon(&pts);
            }
            Op::Path { pts, width } => {
                for w in pts.windows(2) {
                    canvas.stroke(Stroke {
                        a: w[0] * scale,
                        b: w[1] * scale,
                        width: width * scale,
                        round: (true, true),
                        clip: None,
                    });
                }
            }
            Op::Circle {
                center,
                radius,
                width,
            } => canvas.circle(*center * scale, radius * scale, width * scale),
            Op::Text { anchor, label } => {
                let fs = s.font_size_pt;
                for line in &label.lines {
                    let mut at = *anchor + line.origin;
                    for r in &line.runs {
                        let size = fs * r.rel_size;
                        let baseline = at.y + (r.dy_em + HALF_CAP * r.rel_size) * fs;
                        for c in r.text.chars() {
                            let p = Point2::new(at.x, baseline) * scale;
                            for st in strokes(c, p, size * scale) {
                                canvas.stroke(st);
                            }
                            at.x += text_width(c.encode_utf8(&mut [0; 4])) * size;
                        }
                    }
                }
            }
        }
    }
}

/// 画素ごとの黒さ (0 = 白、255 = 黒)。
struct Canvas {
    w: usize,
    h: usize,
    ink: Vec<u8>,
}

impl Canvas {
    fn new(w: usize, h: usize) -> Canvas {
        Canvas {
            w,
            h,
            ink: vec![0; w * h],
        }
    }

    /// `depth` (輪郭から内側への距離、画素) に応じて塗る。範囲は min..max。
    fn fill(&mut self, min: Point2, max: Point2, depth: impl Fn(Point2) -> f64) {
        let range = |lo: f64, hi: f64, n: usize| {
            let clamp = |v: f64| v.clamp(0.0, n as f64) as usize;
            clamp((lo - 1.0).floor())..clamp((hi + 1.0).ceil())
        };
        for y in range(min.y, max.y, self.h) {
            for x in range(min.x, max.x, self.w) {
                let v = depth(Point2::new(x as f64 + 0.5, y as f64 + 0.5));
                let v = ((v + 0.5).clamp(0.0, 1.0) * 255.0).round() as u8;
                let px = &mut self.ink[y * self.w + x];
                *px = (*px).max(v);
            }
        }
    }

    fn stroke(&mut self, s: Stroke) {
        // 1 画素より細い線は、その細さのぶん薄くするのでなく 1 画素で描く
        let half = (0.5 * s.width).max(0.5);
        let m = Point2::new(half, half);
        let min = Point2::new(s.a.x.min(s.b.x), s.a.y.min(s.b.y)) - m;
        let max = Point2::new(s.a.x.max(s.b.x), s.a.y.max(s.b.y)) + m;
        let len = s.a.distance(s.b);
        let u = (s.b - s.a).normalized().unwrap_or(Point2::new(1.0, 0.0));
        self.fill(min, max, |p| {
            let v = p - s.a;
            let (along, across) = (v.dot(u), u.cross(v).abs());
            let d = match (along < 0.0, along > len) {
                (true, _) if s.round.0 => half - v.norm(),
                (_, true) if s.round.1 => half - (p - s.b).norm(),
                _ => {
                    let mut d = half - across;
                    if !s.round.0 {
                        d = d.min(along);
                    }
                    if !s.round.1 {
                        d = d.min(len - along);
                    }
                    d
                }
            };
            s.clip
                .map_or(d, |(top, bottom)| d.min(p.y - top).min(bottom - p.y))
        });
    }

    /// 塗らない円。
    fn circle(&mut self, center: Point2, radius: f64, width: f64) {
        let half = (0.5 * width).max(0.5);
        let m = Point2::new(radius + half, radius + half);
        self.fill(center - m, center + m, |p| {
            half - (p.distance(center) - radius).abs()
        });
    }

    /// 凸多角形 (くさび)。
    fn polygon(&mut self, pts: &[Point2]) {
        let fold = |f: fn(f64, f64) -> f64, init: f64| {
            pts.iter().fold(Point2::new(init, init), |m, p| {
                Point2::new(f(m.x, p.x), f(m.y, p.y))
            })
        };
        let (min, max) = (fold(f64::min, f64::MAX), fold(f64::max, f64::MIN));
        let n = pts.len();
        let area: f64 = (0..n).map(|i| pts[i].cross(pts[(i + 1) % n])).sum();
        self.fill(min, max, |p| {
            (0..n)
                .filter_map(|i| {
                    let (a, b) = (pts[i], pts[(i + 1) % n]);
                    Some((b - a).normalized()?.cross(p - a) * area.signum())
                })
                .fold(f64::MAX, f64::min)
        });
    }

    fn encode(&self, dpi: f64) -> Vec<u8> {
        let mut raw = Vec::with_capacity((self.w + 1) * self.h);
        for row in self.ink.chunks(self.w) {
            raw.push(0); // フィルタなし
            raw.extend(row.iter().map(|v| 255 - v));
        }
        let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
        let mut header = Vec::new();
        header.extend((self.w as u32).to_be_bytes());
        header.extend((self.h as u32).to_be_bytes());
        header.extend([8, 0, 0, 0, 0]); // 8 bit グレースケール
        chunk(&mut out, b"IHDR", &header);
        let per_meter = ((dpi / 0.0254).round() as u32).to_be_bytes();
        let mut density = Vec::new();
        density.extend(per_meter);
        density.extend(per_meter);
        density.push(1);
        chunk(&mut out, b"pHYs", &density);
        chunk(&mut out, b"IDAT", &zlib(&raw, self.w + 1));
        chunk(&mut out, b"IEND", &[]);
        out
    }
}

fn chunk(out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]) {
    out.extend((data.len() as u32).to_be_bytes());
    let start = out.len();
    out.extend(kind);
    out.extend(data);
    let crc = crc32(&out[start..]);
    out.extend(crc.to_be_bytes());
}

fn crc32(data: &[u8]) -> u32 {
    let mut table = [0u32; 256];
    for (i, t) in table.iter_mut().enumerate() {
        *t = (0..8).fold(i as u32, |c, _| {
            (c >> 1) ^ if c & 1 == 1 { 0xEDB8_8320 } else { 0 }
        });
    }
    !data.iter().fold(!0, |c, &b| {
        table[((c ^ u32::from(b)) & 0xFF) as usize] ^ (c >> 8)
    })
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for part in data.chunks(5000) {
        for &x in part {
            a += u32::from(x);
            b += a;
        }
        a %= 65521;
        b %= 65521;
    }
    (b << 16) | a
}

/// 下位ビットから詰める出力。
#[derive(Default)]
struct Bits {
    out: Vec<u8>,
    acc: u32,
    n: u32,
}

impl Bits {
    fn put(&mut self, value: u32, len: u32) {
        self.acc |= value << self.n;
        self.n += len;
        while self.n >= 8 {
            self.out.push(self.acc as u8);
            self.acc >>= 8;
            self.n -= 8;
        }
    }

    /// 固定ハフマン符号 (上位ビットから書く)。
    fn symbol(&mut self, s: u32) {
        let (code, len) = match s {
            0..=143 => (0x30 + s, 8),
            144..=255 => (0x190 + s - 144, 9),
            256..=279 => (s - 256, 7),
            _ => (0xC0 + s - 280, 8),
        };
        self.put(code.reverse_bits() >> (32 - len), len);
    }

    /// `len` (3..=258) バイトを `dist` 前から写す。
    fn copy(&mut self, len: u32, dist: u32) {
        // 長さと距離の符号は、2 の冪ごとに 4 個 (距離は 2 個) に分かれている
        let l = len - 3;
        if len == 258 {
            self.symbol(285);
        } else if l < 8 {
            self.symbol(257 + l);
        } else {
            let extra = l.ilog2() - 2;
            self.symbol(257 + 4 * extra + (l >> extra));
            self.put(l & ((1 << extra) - 1), extra);
        }
        let d = dist - 1;
        let (code, extra) = if d < 4 {
            (d, 0)
        } else {
            let extra = d.ilog2() - 1;
            (2 * extra + (d >> extra), extra)
        };
        self.put(code.reverse_bits() >> 27, 5);
        self.put(d & ((1 << extra) - 1), extra);
    }
}

/// zlib 形式に圧縮する。線画は「白の続き」と「上の行と同じ」がほとんどなので、
/// 1 バイト前と 1 行前 (`stride`) からの写しだけを探す。
fn zlib(data: &[u8], stride: usize) -> Vec<u8> {
    let mut bits = Bits::default();
    bits.out.extend([0x78, 0x01]);
    bits.put(0b011, 3); // 最後のブロック、固定ハフマン
    let matched = |i: usize, dist: usize| -> usize {
        if dist == 0 || dist > i || dist > 32768 {
            return 0;
        }
        let max = (data.len() - i).min(258);
        (0..max)
            .take_while(|&k| data[i + k] == data[i + k - dist])
            .count()
    };
    let mut i = 0;
    while i < data.len() {
        let (near, above) = (matched(i, 1), matched(i, stride));
        let (len, dist) = if above > near {
            (above, stride)
        } else {
            (near, 1)
        };
        if len >= 3 {
            bits.copy(len as u32, dist as u32);
            i += len;
        } else {
            bits.symbol(u32::from(data[i]));
            i += 1;
        }
    }
    bits.symbol(256);
    bits.put(0, 7); // 端数を吐き出す
    let mut out = bits.out;
    out.extend(adler32(data).to_be_bytes());
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depict::{compute_coords_2d, LayoutParams};
    use crate::graph::build_molecule_graph;
    use std::io::Read;

    fn inflate(z: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        flate2::read::ZlibDecoder::new(z)
            .read_to_end(&mut out)
            .unwrap();
        out
    }

    /// 圧縮した結果を、別の実装で元に戻せる。全ての長さと距離の符号を通す。
    #[test]
    fn deflate_round_trip() {
        for stride in [1, 2, 3, 5, 9, 100, 257, 1000, 4097, 32768, 40000] {
            let mut data = vec![7u8; 3];
            let mut x = 12345u32;
            for run in 0..600usize {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                data.extend(std::iter::repeat_n((x >> 16) as u8, run % 300));
                data.extend((0..7).map(|k| (x >> k) as u8));
            }
            let block: Vec<u8> = (0..stride).map(|k| (k * k % 251) as u8).collect();
            for len in 1..5 {
                data.extend(&block);
                data.extend(&block[..stride / len]);
            }
            assert!(inflate(&zlib(&data, stride)) == data, "stride {stride}");
        }
        assert!(inflate(&zlib(&[], 1)).is_empty());
    }

    /// (幅, 高さ, 画素)。チャンクの長さと CRC も確かめる。
    fn decode(png: &[u8]) -> (usize, usize, Vec<u8>) {
        assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
        let int = |i: usize| u32::from_be_bytes(png[i..i + 4].try_into().unwrap());
        let (mut i, mut size, mut data) = (8, (0, 0), Vec::new());
        while i < png.len() {
            let n = int(i) as usize;
            assert_eq!(crc32(&png[i + 4..i + 8 + n]), int(i + 8 + n));
            match &png[i + 4..i + 8] {
                b"IHDR" => size = (int(i + 8) as usize, int(i + 12) as usize),
                b"IDAT" => data = inflate(&png[i + 8..i + 8 + n]),
                _ => {}
            }
            i += 12 + n;
        }
        let rows = data.chunks(size.0 + 1).flat_map(|r| r[1..].to_vec());
        (size.0, size.1, rows.collect())
    }

    fn png_of(smiles: &str, dpi: f64) -> Result<Vec<u8>, DepictError> {
        let g = build_molecule_graph(smiles).unwrap();
        let c = compute_coords_2d(&g, &LayoutParams::default()).unwrap();
        to_png(&g, &c, &Style::acs_1996(), dpi)
    }

    #[test]
    fn size_follows_the_resolution() {
        let (w1, h1, px) = decode(&png_of("CC(=O)Oc1ccccc1C(=O)O", 72.0).unwrap());
        let (w4, h4, _) = decode(&png_of("CC(=O)Oc1ccccc1C(=O)O", 288.0).unwrap());
        assert!(w4 > 4 * (w1 - 1) && w4 <= 4 * w1, "{w1} {w4}");
        assert!(h4 > 4 * (h1 - 1) && h4 <= 4 * h1, "{h1} {h4}");
        assert_eq!(px.len(), w1 * h1);
    }

    /// 余白は白、結合の上は黒。
    #[test]
    fn bonds_are_black_on_white() {
        let (w, h, px) = decode(&png_of("CC", 300.0).unwrap());
        let mid = h / 2;
        assert_eq!(px[0], 255);
        assert_eq!(px[w * h - 1], 255);
        // H3C–CH3 の結合は図の中央
        assert!((0..h).any(|y| y.abs_diff(mid) < h / 8 && px[y * w + w / 2] == 0));
    }

    #[test]
    fn bad_resolutions_are_errors() {
        for dpi in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e6] {
            assert!(png_of("CCO", dpi).is_err(), "{dpi}");
        }
    }
}
