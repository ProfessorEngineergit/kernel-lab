//! An outline pushed along its normal with walls that lean: at the height h every piece has moved
//! by h tan(angle) towards the material (away from it for a negative angle). A line's wall is a
//! plane, an arc's a cone, the wall of an ellipse or cubic is straight in the height and runs
//! through the curve's parallel at the far end. Where pieces join smoothly, or two lines meet, the
//! corner moves on a straight line; elsewhere on the curve in which the two walls cut each other.

use super::build::*;
use super::check::{finish, Expect, OFF};
use super::seg::*;
use super::track::{spline, surface, taylor, Track, FIT};
use super::{Outline, Profile};
use crate::gbrep::GBrep;
use crate::geom::*;

const GONE: &str = "taper: a segment vanishes on the way";

/// A piece that moves to its left, in the plane with normal z.
struct Side<'a> {
    p: &'a Piece,
    z: P3,
}

struct At {
    /// Point and derivative of the curve, direction to the left, curvature to the left.
    p: P3,
    d: P3,
    m: P3,
    k: f64,
}

impl Side<'_> {
    fn at(&self, t: f64) -> At {
        let c = taylor(&self.p.c, t);
        let (d, dd) = (c[1], mul(c[2], 2.0));
        let l = len(d);
        At { p: c[0], d, m: mul(cross(self.z, d), 1.0 / l), k: dot(cross(d, dd), self.z) / (l * l * l) }
    }
}

/// Where a corner is at a shift s: the parameters on the piece before and the one behind, their
/// derivatives by s, and the point's place and derivative.
#[derive(Clone, Copy)]
struct Node {
    u: P2,
    du: P2,
    p: P3,
    dp: P3,
}

/// How a corner goes: straight, or through nodes at equal steps of the height.
enum Way {
    Straight(P3),
    Bent(Vec<Node>),
}

struct Corner<'a> {
    a: Side<'a>,
    b: Side<'a>,
    way: Way,
}

impl Corner<'_> {
    /// The cut of the two parallels at the shift s, from a guess.
    fn cut(&self, s: f64, mut u: P2) -> R<Node> {
        for _ in 0..30 {
            let (x, y) = (self.a.at(u[0]), self.b.at(u[1]));
            let (p, q) = (madd(x.p, x.m, s), madd(y.p, y.m, s));
            let (dx, dy) = (mul(x.d, 1.0 - s * x.k), mul(y.d, 1.0 - s * y.k));
            let z = self.a.z;
            let det = dot(cross(dx, dy), z);
            // Parallels that hardly cut each other have no sure corner.
            if !(det.abs() > 1e-3 * len(dx) * len(dy)) || !(1.0 - s * x.k > 0.0) || !(1.0 - s * y.k > 0.0) {
                return Err(GONE.into());
            }
            // dx a - dy b = w.
            let solve = |w: P3| [dot(cross(w, dy), z) / det, dot(cross(w, dx), z) / det];
            let e = solve(sub(q, p));
            if dist(p, q) <= 1e-13 * (1.0 + len(p)) || (len(dx) * e[0].abs()).max(len(dy) * e[1].abs()) < 1e-14 {
                let du = solve(sub(y.m, x.m));
                return Ok(Node { u, du, p: mul(add(p, q), 0.5), dp: madd(x.m, dx, du[0]) });
            }
            u = [u[0] + e[0], u[1] + e[1]];
        }
        Err("taper: a corner of the outline cannot be followed".into())
    }

    /// The corner at the share f of the whole shift s.
    fn at(&self, f: f64, s: f64) -> R<Node> {
        let ends = [self.a.p.t1, self.b.p.t0];
        match &self.way {
            Way::Straight(v) => {
                let p = madd(self.b.p.a(), *v, f * s);
                // On lines the parameter is the length along them.
                let on = |c: &Piece, t: f64| if let Curve::Line { p: o, d } = &c.c { dot(sub(p, *o), *d) } else { t };
                Ok(Node { u: [on(self.a.p, ends[0]), on(self.b.p, ends[1])], du: [0.0; 2], p, dp: *v })
            }
            Way::Bent(n) => {
                let x = f * (n.len() - 1) as f64;
                let k = (x as usize).min(n.len() - 2);
                let h = s / (n.len() - 1) as f64;
                self.cut(f * s, [0, 1].map(|i| cubic_at(n[k].u[i], n[k].du[i] * h, n[k + 1].u[i], n[k + 1].du[i] * h, x - k as f64)))
            }
        }
    }
}

/// The cubic with values and derivatives at 0 and 1.
fn cubic_at(a: f64, da: f64, b: f64, db: f64, x: f64) -> f64 {
    let y = 1.0 - x;
    a * y * y * y + 3.0 * (a + da / 3.0) * y * y * x + 3.0 * (b - db / 3.0) * y * x * x + b * x * x * x
}

/// The way of the corner where p ends and q starts, up to the shift s.
fn corner<'a>(p: &'a Piece, q: &'a Piece, z: P3, s: f64) -> R<Corner<'a>> {
    let mut c = Corner { a: Side { p, z }, b: Side { p: q, z }, way: Way::Straight([0.0; 3]) };
    let (x, y) = (c.a.at(p.t1), c.b.at(q.t0));
    let (sn, cs) = (dot(cross(x.m, y.m), z), dot(x.m, y.m));
    if s.abs() * sn.abs() <= 0.1 * TOL && cs > 0.0 {
        c.way = Way::Straight(unit(add(x.m, y.m)));
        return Ok(c);
    }
    if p.is_line() && q.is_line() && cs > -0.999 {
        // Moved by one unit off both lines.
        c.way = Way::Straight(mul(add(x.m, y.m), 1.0 / (1.0 + cs)));
        return Ok(c);
    }
    if !(sn.abs() > 1e-3) {
        return Err("taper: a corner of the outline is neither smooth nor sharp".into());
    }
    let mut n = 4;
    while n <= 512 {
        let h = s / n as f64;
        let mut v = vec![c.cut(0.0, [p.t1, q.t0])?];
        for k in 1..=n {
            let l = v[k - 1];
            v.push(c.cut(h * k as f64, [l.u[0] + h * l.du[0], l.u[1] + h * l.du[1]])?);
        }
        // Halfway between the nodes the cubics must be on the walls and on the corner's way.
        let mut off: f64 = 0.0;
        for k in 0..n {
            let (l, r) = (v[k], v[k + 1]);
            let mid = |a: f64, da: f64, b: f64, db: f64| cubic_at(a, da * h, b, db * h, 0.5);
            let u = [0, 1].map(|i| mid(l.u[i], l.du[i], r.u[i], r.du[i]));
            let w = c.cut(h * (k as f64 + 0.5), u)?;
            let p = [0, 1, 2].map(|i| mid(l.p[i], l.dp[i], r.p[i], r.dp[i]));
            off = off.max(dist(p, w.p)).max((u[0] - w.u[0]).abs() * len(c.a.at(u[0]).d)).max((u[1] - w.u[1]).abs() * len(c.b.at(u[1]).d));
        }
        if off <= FIT {
            c.way = Way::Bent(v);
            return Ok(c);
        }
        n *= 2;
    }
    Err("taper: a corner of the outline cannot be followed".into())
}

/// The profile pushed along its normal by the signed distance d, its walls leaning by `angle`
/// (radians) towards the material.
pub fn taper(p: &Profile, d: f64, angle: f64) -> Result<GBrep, String> {
    if !(d.abs() > 10.0 * TOL) {
        return Err("extrude: no height".into());
    }
    if !(angle.abs() < 1.5) {
        return Err("taper: the walls lie flat".into());
    }
    let o = Outline::new(p)?;
    let o = if d < 0.0 { o.flipped() } else { o };
    let (h, s) = (d.abs(), d.abs() * angle.tan());
    // Corners that close on the way, one after another as they do, and the outlines with them.
    let mut closing = Vec::new();
    let mut sharp = o;
    while let Some(c) = super::vanish::first(&sharp, s).filter(|_| !crate::budget::env_on!("BZK_NO_TAPER_CLOSING")) {
        // One that closes just at the end leaves no height for what is above it.
        if (s - c.at).abs() * h / s.abs() < 100.0 * TOL {
            return Err(GONE.into());
        }
        let next = c.sharp(&sharp);
        closing.push((c, std::mem::replace(&mut sharp, next)));
    }
    let (mut g, mut volume) = lifted(&sharp, h, s)?;
    if closing.is_empty() {
        return Ok(g);
    }
    for (c, o) in closing.iter().rev() {
        c.put(&mut g, o, h, s)?;
        volume += c.volume(o, h, s);
    }
    finish(g, Expect { volume: Some(volume), apart: false, off: OFF })
}

/// An outline lifted by h while its pieces move to their left by s, and the volume.
fn lifted(o: &Outline, h: f64, s: f64) -> R<(GBrep, f64)> {
    let z = o.ax.z;
    let mut corners = Vec::new();
    for l in o.loops() {
        let n = l.len();
        corners.push((0..n).map(|i| corner(&l[(i + n - 1) % n], &l[i], z, s)).collect::<R<Vec<_>>>()?);
    }
    // The section at a share of the height: per piece its range, and the area within.
    let ranges = |f: f64| -> R<Vec<Vec<P2>>> {
        let mut out = Vec::new();
        for (l, c) in o.loops().zip(&corners) {
            let n = l.len();
            let nodes = c.iter().map(|c| c.at(f, s)).collect::<R<Vec<_>>>()?;
            out.push((0..n).map(|j| [nodes[j].u[1], nodes[(j + 1) % n].u[0]]).collect::<Vec<_>>());
        }
        Ok(out)
    };
    let mut far: Vec<Vec<P2>> = Vec::new();
    // The widest range of every piece.
    let mut wide: Vec<Vec<P2>> = o.loops().map(|l| l.iter().map(|p| [p.t0, p.t1]).collect()).collect();
    for k in 1..=64 {
        far = ranges(k as f64 / 64.0)?;
        for (j, (l, w)) in o.loops().zip(&mut wide).enumerate() {
            for (i, (p, w)) in l.iter().zip(w).enumerate() {
                let r = far[j][i];
                let speed = len(taylor(&p.c, 0.5 * (r[0] + r[1]))[1]);
                if !((r[1] - r[0]) * speed > 100.0 * TOL) {
                    return Err(GONE.into());
                }
                *w = [w[0].min(r[0]), w[1].max(r[1])];
            }
        }
    }
    for (l, w) in o.loops().zip(&wide) {
        for (p, w) in l.iter().zip(w) {
            let side = Side { p, z };
            let n = if p.is_line() { 1 } else { 256 };
            if (0..=n).any(|k| !(1.0 - s * side.at(w[0] + (w[1] - w[0]) * k as f64 / n as f64).k > 0.02)) {
                return Err(GONE.into());
            }
        }
    }
    let mut volume = 0.0;
    for (x, w) in (0..2).flat_map(|k| GAUSS.map(|(x, w)| (0.5 * (k as f64 + x), 0.5 * w))) {
        let r = ranges(x)?;
        for (l, r) in o.loops().zip(&r) {
            for (p, r) in l.iter().zip(r) {
                volume += h * w * section(&Side { p, z }, *r, s * x, o.ax.o);
            }
        }
    }
    let up = mul(z, h);
    let mut shapes = Vec::new();
    let mut li = 0;
    for sh in &o.shapes {
        let mut strips = Vec::new();
        for l in sh {
            let (c, r, w) = (&corners[li], &far[li], &wide[li]);
            li += 1;
            let mut end = Vec::new();
            let mut walls = Vec::new();
            for j in 0..l.len() {
                let (e, wall) = lean(&Side { p: &l[j], z }, r[j], w[j], [&c[j], &c[(j + 1) % l.len()]], s, h)?;
                end.push(e);
                walls.push(Some(wall));
            }
            let rails = c.iter().map(|c| Ok(Rail::Way(way(c, s, h, up)?))).collect::<R<_>>()?;
            strips.push(Strip { sec: vec![l.clone(), end], rail: vec![rails], wall: vec![walls], ..Default::default() });
        }
        shapes.push(strips);
    }
    let ends: Vec<Vec<Piece>> = shapes.iter().flatten().map(|s: &Strip| s.sec[1].clone()).collect();
    apart(&ends)?;
    let start = Ax { o: o.ax.o, z: mul(z, -1.0), x: o.ax.x, y: mul(o.ax.y, -1.0) };
    let m = Motion { pt: &|p| add(p, up), dir: &|d| d };
    let g = assemble(&shapes, Some([start, o.ax.moved(&m)]))?;
    Ok((finish(g, Expect { volume: Some(volume), apart: false, off: OFF })?, volume))
}

/// Twice the area between the parallel of a piece and the point o, halved: its part of a section.
fn section(c: &Side, r: P2, s: f64, o: P3) -> f64 {
    let n = if c.p.is_line() { 1 } else { ((r[1] - r[0]) / 0.2).ceil().max(4.0) as usize };
    let h = (r[1] - r[0]) / n as f64;
    let mut a = 0.0;
    for k in 0..n {
        for (x, w) in GAUSS {
            let q = c.at(r[0] + h * (k as f64 + x));
            a += 0.5 * w * h * dot(cross(sub(madd(q.p, q.m, s), o), mul(q.d, 1.0 - s * q.k)), c.z);
        }
    }
    a
}

/// The edge a corner makes on its way up.
fn way(c: &Corner, s: f64, h: f64, up: P3) -> R<Piece> {
    let a = c.b.p.a();
    Ok(match &c.way {
        Way::Straight(v) => Piece::line(a, madd(add(a, up), *v, s)),
        Way::Bent(n) => {
            let m = n.len() - 1;
            let lift = |k: usize| madd(n[k].p, up, k as f64 / m as f64);
            // Along the height, whose share of the shift is s / h.
            let slope = |k: usize| add(mul(n[k].dp, s / h), mul(up, 1.0 / h));
            let step = h / (3 * m) as f64;
            let mut q = vec![lift(0)];
            for k in 0..m {
                q.extend([madd(lift(k), slope(k), step), madd(lift(k + 1), slope(k + 1), -step)]);
            }
            q.push(lift(m));
            let br: Vec<f64> = (0..=m).map(|k| h * k as f64 / m as f64).collect();
            // Knots of multiplicity two: the joints between the pieces are no poles.
            Piece { c: spline(super::track::knots(&br, 3, 2), q), t0: 0.0, t1: h }
        }
    })
}

/// The wall of a piece and its edge at the far end; `r` is the range there, `w` the widest.
fn lean(c: &Side, r: P2, w: P2, ends: [&Corner; 2], s: f64, h: f64) -> R<(Piece, Wall)> {
    let up = mul(c.z, h);
    let p = c.p;
    // The way of a corner on this wall: u is the piece's parameter, v grows by dv per height.
    let rail = |k: usize, dv: f64| -> PCurve {
        let c = ends[k];
        let i = 1 - k;
        match &c.way {
            Way::Straight(v) => iso_u([p.t0, p.t1][k], 0.0, dv * h / len(madd(up, *v, s))),
            Way::Bent(n) => {
                let m = n.len() - 1;
                let step = h / m as f64;
                let u = |k: usize| n[k].u[i];
                let du = |k: usize| n[k].du[i] * s / (3 * m) as f64;
                let mut q = vec![[u(0), 0.0]];
                for k in 0..m {
                    let x = k as f64;
                    q.push([u(k) + du(k), dv * step * (x + 1.0 / 3.0)]);
                    q.push([u(k + 1) - du(k + 1), dv * step * (x + 2.0 / 3.0)]);
                    q.push([u(k + 1), dv * step * (x + 1.0)]);
                }
                PCurve::Spline { knots: (0..=m).map(|k| step * k as f64).collect(), poles: q.into() }
            }
        }
    };
    let walls = |surf: Surface, dv: f64| Wall { surf, pcs: Some([iso_v(0.0, 1.0, 0.0), rail(1, dv), iso_v(0.0, 1.0, dv * h), rail(0, dv)]) };
    match &p.c {
        Curve::Line { p: o, d } => {
            let m = cross(c.z, *d);
            let at = |t: f64| add(madd(madd(*o, *d, t), m, s), up);
            let out = unit(sub(mul(c.z, s), mul(m, h)));
            Ok((Piece::line(at(r[0]), at(r[1])), plane(p.a(), out, *d)))
        }
        Curve::Circle { ax, r: rad } => {
            // Run counter-clockwise about z the arc gets smaller.
            let turn = dot(ax.z, c.z).signum();
            let end = Curve::Circle { ax: Ax { o: add(ax.o, up), ..*ax }, r: rad - turn * s };
            let half = -(s / h).atan();
            Ok((Piece { c: end, t0: r[0], t1: r[1] }, walls(Surface::Cone(*ax, *rad, half), turn / half.cos())))
        }
        _ => {
            let reach = s.abs();
            let tr = Track::along(&p.c, w[0], w[1], c.z, reach)?;
            let (low, top) = (tr.way([0.0; 3]), tr.way([0.0, s, h]));
            let row = |p: &Piece| -> Vec<P3> { match &p.c { Curve::Nurbs(n) => (0..n.pw.len()).map(|i| n.pole(i).0).collect(), _ => Vec::new() } };
            let rows = row(&low).into_iter().zip(row(&top)).map(|(a, b)| vec![a, b]).collect();
            let surf = surface(tr.knots(), Knots { deg: 1, k: vec![0.0, 0.0, h, h] }, rows);
            Ok((Piece { c: top.c, t0: r[0], t1: r[1] }, walls(surf, 1.0)))
        }
    }
}

/// Err when the far section's loops touch: as polygons, by more than these stray from the curves.
fn apart(loops: &[Vec<Piece>]) -> R<()> {
    let mut sag: f64 = 0.0;
    let mut out = Vec::new();
    for l in loops {
        let mut q: Vec<Piece> = Vec::new();
        for p in l {
            let n = if p.is_line() { 1 } else { 48 };
            let at = |k: usize| p.c.at(if k == n { p.t1 } else { p.t0 + (p.t1 - p.t0) * k as f64 / n as f64 });
            for k in 0..n {
                let s = Piece::line(at(k), at(k + 1));
                if n > 1 {
                    sag = sag.max(1.5 * dist(s.mid(), p.c.at(p.t0 + (p.t1 - p.t0) * (k as f64 + 0.5) / n as f64)));
                }
                q.push(s);
            }
        }
        out.push(q);
    }
    simple(&out, (2.0 * sag).max(10.0 * TOL)).map_err(|_| "taper: walls run into each other".into())
}
