//! Solids made from sketch outlines: extruded (straight or tapered), turned about an axis (with or
//! without a rise), carried along a path, and lofted through several outlines.
//!
//! Every one of them is a grid: the outline's pieces in one direction, the stations of the motion in
//! the other. The pieces at a station are edges, the ways of the corners between two stations are
//! edges, and each piece between two stations is a face (`build::Grid`). Where the motion makes a
//! plane, cylinder, cone, sphere, torus, extrusion or surface of revolution, the face is on that
//! surface exactly; otherwise on a spline whose distance from the true surface is bounded, and which
//! shares its boundary curves with its neighbours to the last bit.

mod blend;
mod build;
mod carry;
pub(crate) mod check;
mod face;
mod fit;
mod join;
mod loft;
mod lofted;
mod path;
pub(crate) mod seg;
pub(crate) use seg::{conic, conic_parts};
mod skin;
mod sweep;
mod taper;
mod track;
pub(crate) mod turn;
mod vanish;
mod whole;

use crate::gbrep::GBrep;
use crate::geom::*;
use seg::{Piece, R, TOL};

pub use carry::{sweep_with, SweepOptions};
pub use join::joined;
pub(crate) use join::{carved, sewn};
pub use loft::loft;
pub use lofted::{loft_with, LoftEnd, LoftOptions, LoftSection};
pub use path::{edge_path, Seg3};
pub(crate) use face::over_loop;
pub use face::{along_rim, extrude_face, round_tool};
pub use sweep::sweep;
pub use taper::taper;
pub use turn::{revolve, revolve_whole};

/// A segment of a sketch outline, in the sketch plane's coordinates.
#[derive(Clone, Debug)]
pub enum Seg2 {
    Line { a: P2, b: P2 },
    /// Through three points.
    Arc { a: P2, m: P2, b: P2 },
    Circle { c: P2, r: f64 },
    /// Cubic Bezier pieces: 3n + 1 poles.
    Spline { poles: Vec<P2> },
    /// The long axis as a vector, the short radius; `arc` is the start angle and the signed turn.
    Ellipse { c: P2, major: P2, minor: f64, arc: Option<(f64, f64)> },
}

/// A sketch: its frame and its loops (or, as a path, one chain).
#[derive(Clone, Debug)]
pub struct Profile {
    pub o: P3,
    pub n: P3,
    pub x: P3,
    pub loops: Vec<Vec<Seg2>>,
}

/// A profile's loops in space, checked: apart from each other and from themselves, outer loops
/// counter-clockwise about the frame's normal, holes clockwise.
#[derive(Clone, Debug)]
pub(crate) struct Outline {
    pub ax: Ax,
    /// Per separate region: the outer loop, then its holes.
    pub shapes: Vec<Vec<Vec<Piece>>>,
}

/// The pieces of one segment list, joined end to end (a piece given backwards is turned round).
pub(crate) fn chain(segs: &[Seg2], ax: &Ax) -> R<Vec<Piece>> {
    let pt = |p: P2| add(ax.o, add(mul(ax.x, p[0]), mul(ax.y, p[1])));
    let vc = |p: P2| add(mul(ax.x, p[0]), mul(ax.y, p[1]));
    let mut out: Vec<Piece> = Vec::new();
    let line = |a: P3, b: P3, out: &mut Vec<Piece>| {
        if dist(a, b) > TOL {
            out.push(Piece::line(a, b));
        }
    };
    let circle = |c: P3, r: f64| Curve::Circle { ax: Ax { o: c, ..*ax }, r };
    for s in segs {
        match s {
            Seg2::Line { a, b } => line(pt(*a), pt(*b), &mut out),
            Seg2::Arc { a, m, b } => {
                let (u, v) = ([m[0] - a[0], m[1] - a[1]], [b[0] - a[0], b[1] - a[1]]);
                let d = 2.0 * (u[0] * v[1] - u[1] * v[0]);
                let (uu, vv) = (u[0] * u[0] + u[1] * u[1], v[0] * v[0] + v[1] * v[1]);
                // The height of the arc over its chord below a tenth of the tolerance: a line.
                if !(d.abs() > 0.2 * TOL * vv.sqrt()) {
                    line(pt(*a), pt(*b), &mut out);
                    continue;
                }
                let o = [(v[1] * uu - u[1] * vv) / d, (u[0] * vv - v[0] * uu) / d];
                let r = (o[0] * o[0] + o[1] * o[1]).sqrt();
                let c = [a[0] + o[0], a[1] + o[1]];
                let ang = |p: &P2| (p[1] - c[1]).atan2(p[0] - c[0]);
                let (t0, t1) = if d > 0.0 { (ang(a), ang(b)) } else { (ang(b), ang(a)) };
                let p = Piece { c: circle(pt(c), r), t0, t1: t0 + (t1 - t0).rem_euclid(std::f64::consts::TAU) }.normal();
                out.push(if d > 0.0 { p } else { p.rev() });
            }
            Seg2::Circle { c, r } => {
                if !(*r > TOL) {
                    return Err("a circle without a radius".into());
                }
                out.push(Piece { c: circle(pt(*c), *r), t0: 0.0, t1: std::f64::consts::TAU });
            }
            Seg2::Spline { poles } => {
                if poles.len() < 4 || poles.len() % 3 != 1 {
                    return Err("a spline needs 3n + 1 poles".into());
                }
                for k in (0..poles.len() - 1).step_by(3) {
                    let q = [pt(poles[k]), pt(poles[k + 1]), pt(poles[k + 2]), pt(poles[k + 3])];
                    let chord = sub(q[3], q[0]);
                    let l = len(chord);
                    if q.iter().all(|p| dist(*p, q[0]) <= TOL) {
                        continue;
                    }
                    // Poles in a row and in order: a straight line.
                    let along: Vec<f64> = q.iter().map(|p| dot(sub(*p, q[0]), chord) / l).collect();
                    let off = q.iter().map(|p| len(cross(sub(*p, q[0]), chord)) / l).fold(0.0, f64::max);
                    if l > TOL && off < 0.01 * TOL && along.windows(2).all(|w| w[1] >= w[0]) {
                        line(q[0], q[3], &mut out);
                    } else {
                        out.push(Piece { c: seg::cubic(started(q)), t0: 0.0, t1: 1.0 });
                    }
                }
            }
            Seg2::Ellipse { c, major, minor, arc } => {
                let a = (major[0] * major[0] + major[1] * major[1]).sqrt();
                if !(a > TOL && *minor > TOL) {
                    return Err("an ellipse without a width".into());
                }
                let va = vc(*major);
                let (cv, s) = seg::conic(pt(*c), va, mul(cross(ax.z, va), minor / a))?;
                match arc {
                    None => out.push(Piece { c: cv, t0: 0.0, t1: std::f64::consts::TAU }),
                    Some((from, turn)) => {
                        if turn.abs() < 1e-12 || turn.abs() > std::f64::consts::TAU + 1e-12 {
                            return Err("an ellipse arc of no length or more than a turn".into());
                        }
                        let (t0, t1) = if *turn > 0.0 { (from - s, from + turn - s) } else { (from + turn - s, from - s) };
                        let p = Piece { c: cv, t0, t1 }.normal();
                        out.push(if *turn > 0.0 { p } else { p.rev() });
                    }
                }
            }
        }
    }
    if out.is_empty() {
        return Err("an outline without segments".into());
    }
    // One after the other; the first is turned when only its start meets the second.
    let near = |a: P3, b: P3| dist(a, b) <= 10.0 * TOL;
    for k in 1..out.len() {
        let (p, q) = (out[k - 1].b(), out[k - 1].a());
        let (a, b) = (out[k].a(), out[k].b());
        if near(p, a) {
            continue;
        }
        if near(p, b) {
            out[k] = out[k].rev();
        } else if k == 1 && (near(q, a) || near(q, b)) {
            out[0] = out[0].rev();
            if !near(q, a) {
                out[1] = out[1].rev();
            }
        } else {
            return Err("the outline's segments do not join".into());
        }
    }
    Ok(out)
}

impl Outline {
    pub fn new(p: &Profile) -> R<Outline> {
        let all = p.o.iter().chain(&p.n).chain(&p.x).all(|x| x.is_finite());
        if !all || !(len(p.n) > 0.0) || !(len(cross(p.n, p.x)) > 1e-9 * len(p.n) * len(p.x)) {
            return Err("a sketch without a plane".into());
        }
        let ax = Ax::new(p.o, p.n, Some(p.x));
        let mut loops: Vec<Vec<Piece>> = Vec::new();
        for l in &p.loops {
            let c = chain(l, &ax)?;
            if dist(c[c.len() - 1].b(), c[0].a()) > 10.0 * TOL {
                return Err("an open outline".into());
            }
            loops.push(c);
        }
        if loops.is_empty() {
            return Err("an empty sketch".into());
        }
        seg::simple(&loops, TOL)?;
        // A loop inside an even number of others is an outer one.
        let n = loops.len();
        let mut inside = vec![vec![false; n]; n];
        for i in 0..n {
            for j in 0..n {
                inside[i][j] = i != j && seg::winding(&loops[j], loops[i][0].mid(), ax.z)? != 0;
            }
        }
        let depth: Vec<usize> = inside.iter().map(|r| r.iter().filter(|&&x| x).count()).collect();
        let mut shapes: Vec<Vec<Vec<Piece>>> = Vec::new();
        for i in (0..n).filter(|&i| depth[i] % 2 == 0) {
            let mut sh = vec![oriented(&loops[i], &ax, true)];
            sh.extend((0..n).filter(|&j| inside[j][i] && depth[j] == depth[i] + 1).map(|j| oriented(&loops[j], &ax, false)));
            shapes.push(sh);
        }
        Ok(Outline { ax, shapes })
    }
    pub fn loops(&self) -> impl Iterator<Item = &Vec<Piece>> { self.shapes.iter().flatten() }
    pub fn pieces(&self) -> impl Iterator<Item = &Piece> { self.loops().flatten() }
    /// The same region seen from behind.
    pub fn flipped(&self) -> Outline {
        let ax = Ax { o: self.ax.o, z: mul(self.ax.z, -1.0), x: self.ax.x, y: mul(self.ax.y, -1.0) };
        Outline { ax, shapes: self.shapes.iter().map(|s| s.iter().map(|l| back(l)).collect()).collect() }
    }
    pub fn moved(&self, m: &Motion) -> Outline {
        Outline { ax: self.ax.moved(m), shapes: self.shapes.iter().map(|s| s.iter().map(|l| l.iter().map(|p| p.moved(m)).collect()).collect()).collect() }
    }
    /// Smallest and largest value of dot(d, point).
    pub fn extent(&self, d: P3) -> (f64, f64) {
        self.pieces().fold((f64::INFINITY, f64::NEG_INFINITY), |m, p| {
            let e = p.extent(d);
            (m.0.min(e[0].0), m.1.max(e[1].0))
        })
    }
    /// Area and first moments of all regions together, in the frame.
    pub fn moments(&self) -> [f64; 3] {
        self.shapes.iter().map(|s| seg::moments(s, &self.ax)).fold([0.0; 3], |a, b| [a[0] + b[0], a[1] + b[1], a[2] + b[2]])
    }
    pub fn centre(&self) -> P3 {
        let m = self.moments();
        add(self.ax.o, add(mul(self.ax.x, m[1] / m[0]), mul(self.ax.y, m[2] / m[0])))
    }
}

/// The poles of a cubic that sets off and arrives with some speed: a pole that sits on the end
/// beside it (an involute drawn from its base circle) goes a tolerance towards the next, which
/// moves the curve by less than half of that.
pub(crate) fn started(mut q: [P3; 4]) -> [P3; 4] {
    for (e, a, b, far) in [(0, 1, 2, 3), (3, 2, 1, 0)] {
        if dist(q[a], q[e]) < TOL {
            let to = if dist(q[b], q[e]) > 10.0 * TOL { q[b] } else { q[far] };
            q[a] = madd(q[e], unit(sub(to, q[e])), TOL);
        }
    }
    q
}

/// A loop run the other way round.
pub(crate) fn back(l: &[Piece]) -> Vec<Piece> { l.iter().rev().map(|p| p.rev()).collect() }

fn oriented(l: &[Piece], ax: &Ax, ccw: bool) -> Vec<Piece> {
    if (seg::moments(std::slice::from_ref(&l.to_vec()), ax)[0] > 0.0) == ccw { l.to_vec() } else { back(l) }
}

/// A profile pushed along its normal by a signed distance.
pub fn extrude(p: &Profile, d: f64) -> Result<GBrep, String> { extrude_whole(p, d, &[]) }

/// The same with one wall where the cubics of a spline run smoothly into each other: `inner` are
/// the points of the sketch where they may.
pub fn extrude_whole(p: &Profile, d: f64, inner: &[P2]) -> Result<GBrep, String> {
    if !(d.abs() > 10.0 * TOL) {
        return Err("extrude: no height".into());
    }
    let s = Outline::new(p)?;
    let inner = whole::places(&s.ax, inner);
    let s = whole::joined(s, &inner);
    sweep::straight(&s, mul(s.ax.z, d))
}
