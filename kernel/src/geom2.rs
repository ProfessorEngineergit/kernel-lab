//! 2D regions bounded by line segments and circular arcs, and booleans on them.
//!
//! The topology of a boolean comes from a robust polygon overlay (i_overlay) of the regions with
//! every circle replaced by the same regular N-gon (fixed angles in the region's frame), so
//! coincident circles give identical chords. The exact boundary is then rebuilt: each output edge
//! is traced back to the line or circle it came from, runs on one carrier become one segment, and
//! the vertices between carriers are recomputed as exact intersections (or input endpoints).

use i_overlay::core::fill_rule::FillRule;
use i_overlay::core::overlay_rule::OverlayRule;
use i_overlay::float::scale::FixedScaleFloatOverlay;
use std::f64::consts::TAU;

pub type P2 = [f64; 2];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Seg {
    Line { a: P2, b: P2 },
    /// Arc from a to b about c (radius r), counter-clockwise if ccw. a == b: a full circle.
    Arc { c: P2, r: f64, a: P2, b: P2, ccw: bool },
}

impl Seg {
    pub fn a(&self) -> P2 {
        match *self {
            Seg::Line { a, .. } | Seg::Arc { a, .. } => a,
        }
    }
    pub fn b(&self) -> P2 {
        match *self {
            Seg::Line { b, .. } | Seg::Arc { b, .. } => b,
        }
    }
    pub fn rev(&self) -> Seg {
        match *self {
            Seg::Line { a, b } => Seg::Line { a: b, b: a },
            Seg::Arc { c, r, a, b, ccw } => Seg::Arc { c, r, a: b, b: a, ccw: !ccw },
        }
    }
    pub fn is_arc(&self) -> bool { matches!(self, Seg::Arc { .. }) }
}

pub type Loop = Vec<Seg>;
/// Shapes, each an outer loop (counter-clockwise) followed by its holes (clockwise).
pub type Region = Vec<Vec<Loop>>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    Union,
    Intersect,
    Difference,
    Xor,
    /// Normalise the first operand (even-odd fill), ignoring the second.
    Subject,
}

pub const N: usize = 256;
const STEP: f64 = TAU / N as f64;

thread_local! {
    static TABLE: Vec<P2> = (0..N).map(|k| { let t = k as f64 * STEP; [t.cos(), t.sin()] }).collect();
}

fn sub2(a: P2, b: P2) -> P2 { [a[0] - b[0], a[1] - b[1]] }
fn dot2(a: P2, b: P2) -> f64 { a[0] * b[0] + a[1] * b[1] }
fn cross2(a: P2, b: P2) -> f64 { a[0] * b[1] - a[1] * b[0] }
fn dist2(a: P2, b: P2) -> f64 { dot2(sub2(a, b), sub2(a, b)).sqrt() }
fn ang(c: P2, p: P2) -> f64 { (p[1] - c[1]).atan2(p[0] - c[0]).rem_euclid(TAU) }

/// Angular sweep (0, 2π] of an arc.
pub fn sweep(c: P2, a: P2, b: P2, ccw: bool) -> f64 {
    if a == b {
        return TAU;
    }
    let (ta, tb) = (ang(c, a), ang(c, b));
    let s = if ccw { tb - ta } else { ta - tb }.rem_euclid(TAU);
    if s == 0.0 { TAU } else { s }
}

#[derive(Clone, Copy, Debug)]
enum Carrier {
    /// Point and unit direction.
    Line(P2, P2),
    Circle(P2, f64),
}

struct Ctx {
    tol: f64,
    carriers: Vec<Carrier>,
    /// Input polygon edges and their carrier.
    edges: Vec<(P2, P2, u32)>,
    /// True input vertices (segment endpoints).
    ends: Vec<P2>,
    max_r: f64,
}

impl Ctx {
    fn carrier(&mut self, c: Carrier) -> u32 {
        let tol = self.tol;
        for (i, k) in self.carriers.iter().enumerate() {
            let same = match (*k, c) {
                (Carrier::Line(p, d), Carrier::Line(q, e)) => cross2(d, e).abs() < 1e-11 && cross2(d, sub2(q, p)).abs() <= tol,
                (Carrier::Circle(p, r), Carrier::Circle(q, s)) => dist2(p, q) <= tol && (r - s).abs() <= tol,
                _ => false,
            };
            if same {
                return i as u32;
            }
        }
        self.carriers.push(c);
        (self.carriers.len() - 1) as u32
    }

    /// The point where the polygon of the circle (c, r) meets the ray from c through p.
    fn on_ngon(c: P2, r: f64, p: P2) -> (P2, usize, f64) {
        let t = ang(c, p);
        let k = ((t / STEP).floor() as usize).min(N - 1);
        TABLE.with(|tb| {
            let (u, v) = (tb[k], tb[(k + 1) % N]);
            let a = [c[0] + r * u[0], c[1] + r * u[1]];
            let b = [c[0] + r * v[0], c[1] + r * v[1]];
            // Intersect ray c + s·(p - c) with segment a-b.
            let d = sub2(p, c);
            let e = sub2(b, a);
            let den = cross2(d, e);
            let s = if den.abs() < 1e-300 { 0.0 } else { cross2(sub2(a, c), e) / den };
            let q = [c[0] + s * d[0], c[1] + s * d[1]];
            (if (t - k as f64 * STEP).abs() < 1e-14 { a } else { q }, k, t)
        })
    }

    /// Polygon of a loop; records its edges with their carriers.
    fn polygon(&mut self, l: &Loop) -> Vec<P2> {
        let mut pts: Vec<(P2, u32)> = Vec::new();
        for (si, s) in l.iter().enumerate() {
            self.ends.push(s.a());
            match *s {
                Seg::Line { a, b } => {
                    let d = sub2(b, a);
                    let len = dot2(d, d).sqrt();
                    if len == 0.0 {
                        continue;
                    }
                    let id = self.carrier(Carrier::Line(a, [d[0] / len, d[1] / len]));
                    // After an arc, start where the arc's polygon ends.
                    let start = match l[(si + l.len() - 1) % l.len()] {
                        Seg::Arc { c, r, .. } => Ctx::on_ngon(c, r, a).0,
                        _ => a,
                    };
                    pts.push((start, id));
                }
                Seg::Arc { c, r, a, b, ccw } => {
                    self.max_r = self.max_r.max(r);
                    let id = self.carrier(Carrier::Circle(c, r));
                    let sw = sweep(c, a, b, ccw);
                    let (pa, ka, ta) = Ctx::on_ngon(c, r, a);
                    pts.push((pa, id));
                    TABLE.with(|tb| {
                        if ccw {
                            let mut k = ka + 1;
                            loop {
                                let t = k as f64 * STEP;
                                if t >= ta + sw - 1e-12 {
                                    break;
                                }
                                let u = tb[k % N];
                                pts.push(([c[0] + r * u[0], c[1] + r * u[1]], id));
                                k += 1;
                            }
                        } else {
                            // Grid angles strictly below ta, down to ta - sw.
                            let mut k = if (ta - ka as f64 * STEP).abs() < 1e-14 { ka as i64 - 1 } else { ka as i64 };
                            loop {
                                let t = k as f64 * STEP;
                                if t <= ta - sw + 1e-12 {
                                    break;
                                }
                                let u = tb[k.rem_euclid(N as i64) as usize];
                                pts.push(([c[0] + r * u[0], c[1] + r * u[1]], id));
                                k -= 1;
                            }
                        }
                    });
                }
            }
        }
        // Each point starts an edge on its carrier... except the last point of an arc, whose edge
        // to the next segment's start lies on the arc too: an edge belongs to the carrier of its
        // start point.
        let n = pts.len();
        for i in 0..n {
            let (p, id) = pts[i];
            let q = pts[(i + 1) % n].0;
            if p != q {
                self.edges.push((p, q, id));
            }
        }
        pts.into_iter().map(|x| x.0).collect()
    }
}

/// A uniform grid over the input polygon edges, for tracing output edges back.
struct EdgeIndex {
    h: f64,
    cells: crate::fxhash::FxMap<(i64, i64), Vec<u32>>,
}

impl EdgeIndex {
    fn new(edges: &[(P2, P2, u32)], h: f64) -> EdgeIndex {
        let mut cells: crate::fxhash::FxMap<(i64, i64), Vec<u32>> = Default::default();
        for (i, &(p, q, _)) in edges.iter().enumerate() {
            let len = dist2(p, q);
            let n = (len / (0.5 * h)).ceil() as usize + 1;
            let mut last = (i64::MIN, i64::MIN);
            for s in 0..=n {
                let t = s as f64 / n as f64;
                let x = p[0] + (q[0] - p[0]) * t;
                let y = p[1] + (q[1] - p[1]) * t;
                let k = ((x / h).floor() as i64, (y / h).floor() as i64);
                if k != last {
                    let v = cells.entry(k).or_default();
                    if v.last() != Some(&(i as u32)) {
                        v.push(i as u32);
                    }
                    last = k;
                }
            }
        }
        EdgeIndex { h, cells }
    }
}

fn seg_dist(p: P2, a: P2, b: P2) -> f64 {
    let ab = sub2(b, a);
    let l2 = dot2(ab, ab);
    let t = if l2 == 0.0 { 0.0 } else { (dot2(sub2(p, a), ab) / l2).clamp(0.0, 1.0) };
    dist2(p, [a[0] + ab[0] * t, a[1] + ab[1] * t])
}

fn line_circle(p: P2, d: P2, c: P2, r: f64) -> Vec<P2> {
    // Foot of the perpendicular from c, then ± along d.
    let t0 = dot2(sub2(c, p), d);
    let f = [p[0] + d[0] * t0, p[1] + d[1] * t0];
    let h2 = r * r - dot2(sub2(c, f), sub2(c, f));
    if h2 <= 0.0 {
        return vec![f];
    }
    let h = h2.sqrt();
    vec![[f[0] + d[0] * h, f[1] + d[1] * h], [f[0] - d[0] * h, f[1] - d[1] * h]]
}

fn circle_circle(c1: P2, r1: f64, c2: P2, r2: f64) -> Vec<P2> {
    let d = sub2(c2, c1);
    let l = dot2(d, d).sqrt();
    if l == 0.0 {
        return vec![];
    }
    let a = (r1 * r1 - r2 * r2 + l * l) / (2.0 * l);
    let u = [d[0] / l, d[1] / l];
    let m = [c1[0] + u[0] * a, c1[1] + u[1] * a];
    let h2 = r1 * r1 - a * a;
    if h2 <= 0.0 {
        return vec![m];
    }
    let h = h2.sqrt();
    vec![[m[0] - u[1] * h, m[1] + u[0] * h], [m[0] + u[1] * h, m[1] - u[0] * h]]
}

fn on_carrier(k: Carrier, p: P2, tol: f64) -> bool {
    match k {
        Carrier::Line(q, d) => cross2(d, sub2(p, q)).abs() <= tol,
        Carrier::Circle(c, r) => (dist2(p, c) - r).abs() <= tol,
    }
}

impl Ctx {
    /// How far a circle's polygon lies inside it, at most.
    fn sagitta(r: f64) -> f64 { r * (1.0 - (STEP / 2.0).cos()) }

    /// The exact vertex between carriers i and j near the approximate point p. The polygons lie
    /// off their circles by the sagitta, so p lies off by that over the sine of the crossing.
    fn vertex(&self, i: u32, j: u32, p: P2) -> Result<P2, String> {
        let (a, b) = (self.carriers[i as usize], self.carriers[j as usize]);
        let base = 4.0 * Ctx::sagitta(self.max_r) + 1e3 * self.tol;
        // Input endpoints on both carriers win (they are exact by construction).
        let mut best: Option<(f64, P2)> = None;
        for &e in &self.ends {
            let d = dist2(e, p);
            if d <= base && on_carrier(a, e, 4.0 * self.tol) && on_carrier(b, e, 4.0 * self.tol) && best.map_or(true, |x| d < x.0) {
                best = Some((d, e));
            }
        }
        if let Some((_, e)) = best {
            return Ok(e);
        }
        let mut cands = match (a, b) {
            (Carrier::Line(p1, d1), Carrier::Line(p2, d2)) => {
                let den = cross2(d1, d2);
                if den.abs() < 1e-300 {
                    vec![]
                } else {
                    let t = cross2(sub2(p2, p1), d2) / den;
                    vec![[p1[0] + d1[0] * t, p1[1] + d1[1] * t]]
                }
            }
            (Carrier::Line(q, d), Carrier::Circle(c, r)) | (Carrier::Circle(c, r), Carrier::Line(q, d)) => line_circle(q, d, c, r),
            (Carrier::Circle(c1, r1), Carrier::Circle(c2, r2)) => circle_circle(c1, r1, c2, r2),
        };
        cands.sort_by(|x, y| dist2(*x, p).total_cmp(&dist2(*y, p)));
        let refuse = || Err(format!("2d: no exact vertex near {p:?}"));
        let Some(&x) = cands.first() else { return refuse() };
        let dir = |k: Carrier| match k {
            Carrier::Line(_, d) => d,
            Carrier::Circle(c, r) => [(x[1] - c[1]) / r, (c[0] - x[0]) / r],
        };
        let d = dist2(x, p);
        let clear = cands.get(1).map_or(true, |y| dist2(*y, p) > 2.0 * d);
        if d <= base || (clear && d <= base / cross2(dir(a), dir(b)).abs().max(1e-6)) { Ok(x) } else { refuse() }
    }

    /// Whether the polygons may decide wrongly which side of each other the curves pass: two
    /// carriers closer to touching than the polygons' error, or a corner that close to a circle.
    /// What touches exactly, or joins there in the input, is as good as the input.
    fn undecided(&self) -> bool {
        let near = |id: u32, t: P2, w: f64| self.edges.iter().any(|e| e.2 == id && seg_dist(t, e.0, e.1) <= w);
        let joined = |a: Carrier, b: Carrier, t: P2, w: f64| self.ends.iter().any(|&e| dist2(e, t) <= w && on_carrier(a, e, 4.0 * self.tol) && on_carrier(b, e, 4.0 * self.tol));
        for (i, &a) in self.carriers.iter().enumerate() {
            let Carrier::Circle(c, r) = a else { continue };
            let sag = Ctx::sagitta(r);
            for &e in &self.ends {
                let g = (dist2(e, c) - r).abs();
                if g > 4.0 * self.tol && g <= 2.0 * sag && near(i as u32, e, 3.0 * sag) {
                    return true;
                }
            }
            for (j, &b) in self.carriers.iter().enumerate() {
                // Gap at the point of closest approach, that point, and the radius that says how
                // fast the two part from there.
                let (g, t, rel, s) = match b {
                    Carrier::Line(q, d) => {
                        let h = cross2(d, sub2(c, q));
                        // The foot on the line, from the centre.
                        ((h.abs() - r).abs(), [c[0] + d[1] * h, c[1] - d[0] * h], r, sag)
                    }
                    Carrier::Circle(c2, r2) => {
                        if j <= i {
                            continue;
                        }
                        let v = sub2(c2, c);
                        let d = dot2(v, v).sqrt();
                        if d <= self.tol {
                            continue;
                        }
                        let s = sag + Ctx::sagitta(r2);
                        let (out, inn) = ((d - r - r2).abs(), (d - (r - r2).abs()).abs());
                        let u = [v[0] / d, v[1] / d];
                        if out <= inn {
                            (out, [c[0] + u[0] * r, c[1] + u[1] * r], r * r2 / (r + r2), s)
                        } else {
                            let k = if r >= r2 { r } else { -r };
                            (inn, [c[0] + u[0] * k, c[1] + u[1] * k], r * r2 / (r - r2).abs().max(self.tol), s)
                        }
                    }
                };
                if g <= 4.0 * self.tol || g > 2.0 * s {
                    continue;
                }
                let w = (2.0 * rel * (g + 2.0 * s)).sqrt().min(2.0 * r);
                if near(i as u32, t, w) && near(j as u32, t, w) && !joined(a, b, t, w) {
                    return true;
                }
            }
        }
        false
    }

    fn classify(&self, idx: &EdgeIndex, p: P2, q: P2) -> Option<u32> {
        let m = [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0];
        let d = sub2(q, p);
        let len = dot2(d, d).sqrt();
        let k = ((m[0] / idx.h).floor() as i64, (m[1] / idx.h).floor() as i64);
        let tol = 4.0 * self.tol;
        let mut best: Option<(f64, u32)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(v) = idx.cells.get(&(k.0 + dx, k.1 + dy)) {
                    for &e in v {
                        let (a, b, c) = self.edges[e as usize];
                        let dd = seg_dist(m, a, b);
                        if dd > tol {
                            continue;
                        }
                        if len > 1e3 * self.tol {
                            let e2 = sub2(b, a);
                            let l2 = dot2(e2, e2).sqrt();
                            if cross2(d, e2).abs() > 1e-6 * len * l2 {
                                continue;
                            }
                        }
                        if best.map_or(true, |x| dd < x.0) {
                            best = Some((dd, c));
                        }
                    }
                }
            }
        }
        best.map(|x| x.1)
    }

    /// Rebuilds one output contour as segments.
    fn contour(&self, idx: &EdgeIndex, pts: &[P2]) -> Result<Loop, String> {
        let n = pts.len();
        if n < 2 {
            return Ok(vec![]);
        }
        let mut car = Vec::with_capacity(n);
        for i in 0..n {
            let (p, q) = (pts[i], pts[(i + 1) % n]);
            match self.classify(idx, p, q) {
                Some(c) => car.push(c),
                None => return Err(format!("2d: cannot trace edge {p:?} -> {q:?}")),
            }
        }
        let start = (0..n).find(|&i| car[i] != car[(i + n - 1) % n]);
        let Some(start) = start else {
            // A single carrier: a full circle (or nothing).
            if let Carrier::Circle(c, r) = self.carriers[car[0] as usize] {
                let mut area = 0.0;
                for i in 0..n {
                    area += cross2(pts[i], pts[(i + 1) % n]);
                }
                let a = [c[0] + r, c[1]];
                return Ok(vec![Seg::Arc { c, r, a, b: a, ccw: area > 0.0 }]);
            }
            return Ok(vec![]);
        };
        // Runs of equal carrier, starting at `start`.
        let mut out = Vec::new();
        let mut i = start;
        let mut first_v: Option<P2> = None;
        let mut prev_v = self.vertex(car[(start + n - 1) % n], car[start], pts[start])?;
        loop {
            let c = car[i];
            let mut j = i;
            let mut count = 0;
            while car[j % n] == c && count < n {
                j += 1;
                count += 1;
            }
            let jn = j % n;
            let v = if jn == start { first_v.unwrap_or(prev_v) } else { self.vertex(c, car[jn], pts[jn])? };
            if first_v.is_none() {
                first_v = Some(prev_v);
            }
            let (a, b) = (prev_v, v);
            match self.carriers[c as usize] {
                Carrier::Line(..) => {
                    if dist2(a, b) > self.tol {
                        out.push(Seg::Line { a, b });
                    }
                }
                Carrier::Circle(cc, r) => {
                    let (p0, p1) = (pts[i % n], pts[(i + 1) % n]);
                    let ccw = cross2(sub2(p0, cc), sub2(p1, cc)) > 0.0;
                    if dist2(a, b) > self.tol || count > N / 2 {
                        out.push(Seg::Arc { c: cc, r, a, b, ccw });
                    }
                }
            }
            prev_v = v;
            i = jn;
            if i == start {
                break;
            }
        }
        Ok(out)
    }
}

fn bbox_size(regions: &[&Region]) -> f64 {
    let mut m: f64 = 0.0;
    for r in regions {
        for sh in r.iter() {
            for l in sh {
                for s in l {
                    for p in [s.a(), s.b()] {
                        m = m.max(p[0].abs()).max(p[1].abs());
                    }
                    if let Seg::Arc { c, r, .. } = s {
                        m = m.max(c[0].abs() + r).max(c[1].abs() + r);
                    }
                }
            }
        }
    }
    m
}

/// A disc on the inside of every straight outer edge cannot cross the
/// boundary. Existing bores and new tools must also be pairwise clear.
fn drill(a: &Region, b: &Region, tol: f64) -> Option<Region> {
    let [shape] = a.as_slice() else { return None };
    let (outer, _) = shape.split_first()?;
    if outer.len() < 3 { return None }
    let mut out = shape.clone();
    for tool in b {
        let [ring] = tool.as_slice() else { return None };
        let [Seg::Arc { c, r, a: start, b: end, ccw: true }] = ring.as_slice() else { return None };
        if start != end || !(*r > tol) { return None }
        for edge in outer {
            let &Seg::Line { a, b } = edge else { return None };
            if !(cross2(sub2(b, a), sub2(*c, a)) > (r + tol) * dist2(a, b)) { return None }
        }
        for hole in &out[1..] {
            let [Seg::Arc { c: q, r: s, a, b, ccw: false }] = hole.as_slice() else { return None };
            if a != b || !(dist2(*c, *q) > r + s + tol) { return None }
        }
        out.push(vec![Seg::Arc { c: *c, r: *r, a: *start, b: *start, ccw: false }]);
    }
    Some(vec![out])
}

/// a (rule) b.
pub fn boolean(a: &Region, b: &Region, rule: Rule) -> Result<Region, String> {
    match rule {
        // Regions are kept normalised, so these need no overlay.
        Rule::Union | Rule::Xor if b.is_empty() => return Ok(a.clone()),
        Rule::Union | Rule::Xor if a.is_empty() => return Ok(b.clone()),
        Rule::Intersect if a.is_empty() || b.is_empty() => return Ok(vec![]),
        Rule::Difference if a.is_empty() => return Ok(vec![]),
        Rule::Difference if b.is_empty() => return Ok(a.clone()),
        Rule::Subject if a.is_empty() => return Ok(vec![]),
        Rule::Subject => {
            if let Some(r) = circles_only(a) {
                return Ok(r);
            }
        }
        _ => {}
    }
    let size = bbox_size(&[a, b]).max(1e-9);
    if rule == Rule::Difference {
        if let Some(result) = drill(a, b, (1e-8 * size).max(5e-7)) {
            return Ok(result);
        }
    }
    let mut ctx = Ctx { tol: (1e-9 * size).max(5e-8), carriers: vec![], edges: vec![], ends: vec![], max_r: 0.0 };
    let pa: Vec<Vec<P2>> = a.iter().flatten().map(|l| ctx.polygon(l)).filter(|p| p.len() >= 2).collect();
    let pb: Vec<Vec<P2>> = if rule == Rule::Subject { vec![] } else { b.iter().flatten().map(|l| ctx.polygon(l)).filter(|p| p.len() >= 2).collect() };
    if rule != Rule::Subject && ctx.undecided() {
        return Err("2d: curves too close to touching".into());
    }
    let orule = match rule {
        Rule::Union => OverlayRule::Union,
        Rule::Intersect => OverlayRule::Intersect,
        Rule::Difference => OverlayRule::Difference,
        Rule::Xor => OverlayRule::Xor,
        Rule::Subject => OverlayRule::Subject,
    };
    // Regions are oriented (outer counter-clockwise, holes clockwise), so non-zero winding is
    // the union of several overlapping regions given at once; raw input is read even-odd.
    let fill = if rule == Rule::Subject { FillRule::EvenOdd } else { FillRule::NonZero };
    let shapes = pa.overlay_with_fixed_scale_as::<i64>(&pb, orule, fill, 1e8).map_err(|e| format!("2d overlay: {e:?}"))?;
    // Cells a few edges long: few candidates per query, few cells per edge.
    let total: f64 = ctx.edges.iter().map(|e| dist2(e.0, e.1)).sum();
    let h = (2.0 * total / ctx.edges.len().max(1) as f64).max(1e3 * ctx.tol);
    let idx = EdgeIndex::new(&ctx.edges, h);
    let mut out = Vec::with_capacity(shapes.len());
    for sh in &shapes {
        let mut loops = Vec::with_capacity(sh.len());
        for (k, c) in sh.iter().enumerate() {
            let l = ctx.contour(&idx, c)?;
            if l.is_empty() {
                if k == 0 {
                    break;
                }
                continue;
            }
            loops.push(l);
        }
        if !loops.is_empty() {
            out.push(loops);
        }
    }
    Ok(out)
}

/// Area of a loop (positive if counter-clockwise).
pub fn loop_area(l: &Loop) -> f64 {
    let mut a = 0.0;
    for s in l {
        let (p, q) = (s.a(), s.b());
        a += cross2(p, q) / 2.0;
        if let Seg::Arc { c, r, ccw, .. } = *s {
            // Circular segment between the chord and the arc.
            let sw = sweep(c, p, q, ccw);
            let seg = r * r * (sw - sw.sin()) / 2.0;
            a += if ccw { seg } else { -seg };
        }
    }
    a
}

/// Region from closed polygons (even-odd), e.g. a cross-section.
pub fn from_polygons(polys: &[Vec<P2>]) -> Result<Region, String> {
    let shape: Vec<Loop> = polys
        .iter()
        .map(|p| (0..p.len()).map(|i| Seg::Line { a: p[i], b: p[(i + 1) % p.len()] }).filter(|s| s.a() != s.b()).collect())
        .collect();
    boolean(&vec![shape], &vec![], Rule::Subject)
}

/// Even-odd normalisation of loops that are all full circles, none crossing another: nesting by
/// containment, no overlay.
fn circles_only(a: &Region) -> Option<Region> {
    let mut cs: Vec<(P2, f64)> = Vec::new();
    for l in a.iter().flatten() {
        let [Seg::Arc { c, r, a, b, .. }] = l.as_slice() else { return None };
        if a != b {
            return None;
        }
        cs.push((*c, *r));
    }
    for i in 0..cs.len() {
        for j in 0..i {
            let d = dist2(cs[i].0, cs[j].0);
            let (ri, rj) = (cs[i].1, cs[j].1);
            // Disjoint or strictly nested, with a clear margin; anything else needs the overlay.
            let margin = 1e-6 * (ri + rj);
            if !(d > ri + rj + margin || d + ri.min(rj) < ri.max(rj) - margin) {
                return None;
            }
        }
    }
    let inside = |i: usize, j: usize| dist2(cs[i].0, cs[j].0) + cs[i].1 < cs[j].1;
    let depth: Vec<usize> = (0..cs.len()).map(|i| (0..cs.len()).filter(|&j| j != i && inside(i, j)).count()).collect();
    let circle = |(c, r): (P2, f64), ccw: bool| {
        let p = [c[0] + r, c[1]];
        vec![Seg::Arc { c, r, a: p, b: p, ccw }]
    };
    let mut out = Vec::new();
    for i in 0..cs.len() {
        if depth[i] % 2 == 1 {
            continue;
        }
        let mut sh = vec![circle(cs[i], true)];
        for j in 0..cs.len() {
            if depth[j] == depth[i] + 1 && inside(j, i) {
                sh.push(circle(cs[j], false));
            }
        }
        out.push(sh);
    }
    Some(out)
}

/// Rounds (fillet) or bevels (chamfer, equal distances) the corners of a region at the given
/// vertices, where two line segments meet. Fails when a corner is not between two lines or when
/// neighbouring corners need more of a segment than it has (no valid result).
pub fn round_corners(r: &Region, corners: &[(P2, bool, f64)], tol: f64) -> Result<Region, String> {
    let mut used = vec![false; corners.len()];
    let mut out: Region = Vec::new();
    for sh in r {
        let mut new_sh = Vec::new();
        for l in sh {
            let n = l.len();
            // Per vertex i (start of segment i): the corner, its setback t, and the new pieces.
            let mut t = vec![0.0; n];
            let mut kind: Vec<Option<(bool, f64)>> = vec![None; n];
            for i in 0..n {
                let v = l[i].a();
                if let Some(k) = corners.iter().position(|c| dist2(c.0, v) <= tol) {
                    let (Seg::Line { a: p0, .. }, Seg::Line { b: p2, .. }) = (l[(i + n - 1) % n], l[i]) else {
                        return Err("fillet: corner next to a curve".into());
                    };
                    let u1 = { let d = sub2(v, p0); let m = dot2(d, d).sqrt(); [d[0] / m, d[1] / m] };
                    let u2 = { let d = sub2(p2, v); let m = dot2(d, d).sqrt(); [d[0] / m, d[1] / m] };
                    let turn = cross2(u1, u2);
                    if turn.abs() < 1e-12 {
                        return Err("fillet: no corner".into());
                    }
                    let phi = (-dot2(u1, u2)).clamp(-1.0, 1.0).acos(); // interior angle
                    let (fillet, size) = (corners[k].1, corners[k].2);
                    t[i] = if fillet { size / (phi / 2.0).tan() } else { size };
                    kind[i] = Some((fillet, size));
                    used[k] = true;
                }
            }
            if kind.iter().all(|k| k.is_none()) {
                new_sh.push(l.clone());
                continue;
            }
            let mut nl: Vec<Seg> = Vec::new();
            for i in 0..n {
                let Seg::Line { a, b } = l[i] else {
                    nl.push(l[i]);
                    continue;
                };
                let d = sub2(b, a);
                let m = dot2(d, d).sqrt();
                let u = [d[0] / m, d[1] / m];
                let (t0, t1) = (t[i], t[(i + 1) % n]);
                if t0 + t1 > m + tol {
                    return Err("fillet: too big for the faces it joins".into());
                }
                let p = [a[0] + u[0] * t0, a[1] + u[1] * t0];
                let q = [b[0] - u[0] * t1, b[1] - u[1] * t1];
                // Corner piece at the start of this segment (end of the previous one).
                if let Some((fillet, size)) = kind[i] {
                    let Seg::Line { a: pa, b: pb } = l[(i + n - 1) % n] else { unreachable!() };
                    let du = { let dd = sub2(pb, pa); let mm = dot2(dd, dd).sqrt(); [dd[0] / mm, dd[1] / mm] };
                    let s = [a[0] - du[0] * t0, a[1] - du[1] * t0];
                    if fillet {
                        let bis = { let bb = sub2(u, du); let mm = dot2(bb, bb).sqrt(); [bb[0] / mm, bb[1] / mm] };
                        let phi = (-dot2(du, u)).clamp(-1.0, 1.0).acos();
                        let dc = size / (phi / 2.0).sin();
                        let c = [a[0] + bis[0] * dc, a[1] + bis[1] * dc];
                        nl.push(Seg::Arc { c, r: size, a: s, b: p, ccw: cross2(du, u) > 0.0 });
                    } else {
                        nl.push(Seg::Line { a: s, b: p });
                    }
                }
                if t0 + t1 < m - tol {
                    nl.push(Seg::Line { a: p, b: q });
                }
            }
            // Snap consecutive ends together (setbacks meeting on a vanished segment).
            for i in 0..nl.len() {
                let j = (i + 1) % nl.len();
                let e = nl[i].b();
                match &mut nl[j] {
                    Seg::Line { a, .. } | Seg::Arc { a, .. } => *a = e,
                }
            }
            new_sh.push(nl);
        }
        out.push(new_sh);
    }
    if let Some(k) = used.iter().position(|u| !u) {
        return Err(format!("fillet: no corner at {:?}", corners[k].0));
    }
    // A valid result keeps its area under even-odd normalisation (no overlaps).
    let area: f64 = out.iter().flatten().map(loop_area).sum();
    let norm = boolean(&out, &vec![], Rule::Subject)?;
    let narea: f64 = norm.iter().flatten().map(loop_area).sum();
    if (area - narea).abs() > 1e-9 * area.abs().max(1.0) || norm.len() != out.len() {
        return Err("fillet: result overlaps itself".into());
    }
    // Keep the corner pieces as built (two rounds on one circle stay two faces).
    Ok(out)
}

/// Point in region (crossings of a ray towards +x; lines and arcs).
pub fn inside(r: &Region, p: P2) -> bool {
    let mut c = false;
    for g in r.iter().flatten().flatten() {
        match *g {
            Seg::Line { a, b } => {
                if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
                    c = !c;
                }
            }
            Seg::Arc { c: k, r, a, b, ccw } => {
                let dy = p[1] - k[1];
                if dy.abs() >= r {
                    continue;
                }
                let dx = (r * r - dy * dy).sqrt();
                let sw = sweep(k, a, b, ccw);
                for x in [k[0] - dx, k[0] + dx] {
                    if x <= p[0] {
                        continue;
                    }
                    let q = [x, p[1]];
                    let rel = if ccw { ang(k, q) - ang(k, a) } else { ang(k, a) - ang(k, q) }.rem_euclid(TAU);
                    // Half-open [a, b) along the arc; a full circle counts everywhere.
                    if a == b || rel < sw {
                        c = !c;
                    }
                }
            }
        }
    }
    c
}

fn unit2(a: P2) -> P2 {
    let m = dot2(a, a).sqrt();
    [a[0] / m, a[1] / m]
}

/// The region shrunk by t (erosion: points at least t inside), for loops of lines and arcs.
/// Convex corners stay sharp, concave corners become arcs of radius t, arcs change radius by t
/// (and vanish when it reaches zero). Fails when the result would overlap itself.
pub fn erode(r: &Region, t: f64) -> Result<Region, String> {
    // Offset piece of a segment: material is on the left, so inward is the left normal.
    #[derive(Clone, Copy)]
    enum Off {
        Line(P2, P2),
        Arc(P2, f64, bool),
        Gone,
    }
    let mut out: Region = Vec::new();
    for sh in r {
        let mut new_sh = Vec::new();
        for (li, l) in sh.iter().enumerate() {
            let offs: Vec<Off> = l
                .iter()
                .map(|g| match *g {
                    Seg::Line { a, b } => {
                        let d = unit2(sub2(b, a));
                        let nrm = [-d[1], d[0]];
                        Off::Line([a[0] + nrm[0] * t, a[1] + nrm[1] * t], d)
                    }
                    Seg::Arc { c, r, ccw, .. } => {
                        let nr = if ccw { r - t } else { r + t };
                        if nr <= 1e-12 * r { Off::Gone } else { Off::Arc(c, nr, ccw) }
                    }
                })
                .collect();
            if offs.len() == 1 {
                match offs[0] {
                    Off::Arc(c, nr, ccw) => {
                        let p = [c[0] + nr, c[1]];
                        new_sh.push(vec![Seg::Arc { c, r: nr, a: p, b: p, ccw }]);
                    }
                    _ => {
                        if li == 0 {
                            break;
                        }
                    }
                }
                continue;
            }
            let live: Vec<usize> = (0..l.len()).filter(|&i| !matches!(offs[i], Off::Gone)).collect();
            if live.len() < 2 {
                return Err("shell: loop vanishes".into());
            }
            // Joint between consecutive live pieces i -> j at original vertex v (end of i).
            let mut pts: Vec<(P2, Option<Seg>)> = Vec::new(); // (start of piece j, joint arc)
            for k in 0..live.len() {
                let (i, j) = (live[k], live[(k + 1) % live.len()]);
                let v = l[i].b();
                // Tangent directions at v.
                let dir_end = |g: &Seg| -> P2 {
                    match *g {
                        Seg::Line { a, b } => unit2(sub2(b, a)),
                        Seg::Arc { c, b, ccw, .. } => {
                            let rr = unit2(sub2(b, c));
                            if ccw { [-rr[1], rr[0]] } else { [rr[1], -rr[0]] }
                        }
                    }
                };
                let dir_start = |g: &Seg| -> P2 {
                    match *g {
                        Seg::Line { a, b } => unit2(sub2(b, a)),
                        Seg::Arc { c, a, ccw, .. } => {
                            let rr = unit2(sub2(a, c));
                            if ccw { [-rr[1], rr[0]] } else { [rr[1], -rr[0]] }
                        }
                    }
                };
                let (u1, u2) = (dir_end(&l[i]), dir_start(&l[j]));
                let turn = cross2(u1, u2);
                let adjacent = (i + 1) % l.len() == j;
                if adjacent && turn.abs() < 1e-9 && dot2(u1, u2) > 0.0 {
                    // Tangent joint: both offsets pass through v + t·(left normal).
                    let nrm = [-u1[1], u1[0]];
                    pts.push(([v[0] + nrm[0] * t, v[1] + nrm[1] * t], None));
                } else if adjacent && turn < 0.0 {
                    // Concave corner: an arc of radius t about v (clockwise, material outside).
                    let n1 = [-u1[1], u1[0]];
                    let n2 = [-u2[1], u2[0]];
                    let s = [v[0] + n1[0] * t, v[1] + n1[1] * t];
                    let e = [v[0] + n2[0] * t, v[1] + n2[1] * t];
                    pts.push((e, Some(Seg::Arc { c: v, r: t, a: s, b: e, ccw: false })));
                } else {
                    // Convex (or a vanished arc between): intersect the two offset curves.
                    let p = match (offs[i], offs[j]) {
                        (Off::Line(p1, d1), Off::Line(p2, d2)) => {
                            let den = cross2(d1, d2);
                            if den.abs() < 1e-12 {
                                return Err("shell: parallel offsets".into());
                            }
                            let s = cross2(sub2(p2, p1), d2) / den;
                            [p1[0] + d1[0] * s, p1[1] + d1[1] * s]
                        }
                        (Off::Line(p1, d1), Off::Arc(c, rr, _)) | (Off::Arc(c, rr, _), Off::Line(p1, d1)) => {
                            let cs = line_circle(p1, d1, c, rr);
                            let near = [v[0], v[1]];
                            cs.into_iter().min_by(|a, b| dist2(*a, near).total_cmp(&dist2(*b, near))).ok_or("shell: no joint")?
                        }
                        (Off::Arc(c1, r1, _), Off::Arc(c2, r2, _)) => {
                            let cs = circle_circle(c1, r1, c2, r2);
                            cs.into_iter().min_by(|a, b| dist2(*a, v).total_cmp(&dist2(*b, v))).ok_or("shell: no joint")?
                        }
                        _ => return Err("shell: joint".into()),
                    };
                    pts.push((p, None));
                }
            }
            // Pieces: live[k] runs from the joint before it to the joint after it.
            let mut nl = Vec::new();
            for k in 0..live.len() {
                let i = live[k];
                let start = pts[(k + live.len() - 1) % live.len()].0;
                let end = match pts[k].1 {
                    Some(Seg::Arc { a, .. }) => a,
                    _ => pts[k].0,
                };
                match offs[i] {
                    Off::Line(..) => {
                        if dist2(start, end) > 1e-12 {
                            nl.push(Seg::Line { a: start, b: end });
                        }
                    }
                    Off::Arc(c, rr, ccw) => nl.push(Seg::Arc { c, r: rr, a: start, b: end, ccw }),
                    Off::Gone => {}
                }
                if let Some(arc) = pts[k].1 {
                    nl.push(arc);
                }
            }
            new_sh.push(nl);
        }
        if !new_sh.is_empty() {
            out.push(new_sh);
        }
    }
    let area: f64 = out.iter().flatten().map(loop_area).sum();
    let norm = boolean(&out, &vec![], Rule::Subject)?;
    let narea: f64 = norm.iter().flatten().map(loop_area).sum();
    if (area - narea).abs() > 1e-9 * area.abs().max(1.0) || area <= 0.0 {
        return Err("shell: offset overlaps itself".into());
    }
    Ok(out)
}
